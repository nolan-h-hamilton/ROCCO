import gzip
import importlib
import itertools
import json
import logging
import math
import os
import sys
from pathlib import Path

import anndata
import ccounts
import numpy as np
import pandas as pd
import pysam
import pytest
from scipy import sparse, stats
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from rocco import *

TEST_DIR = Path(__file__).resolve().parent
ROCCO_IMPL = importlib.import_module("rocco.rocco")
ROCCO_INFERENCE = importlib.import_module("rocco.inference")


@pytest.fixture
def test_setup():
    chromosomes = ["chr19", "chr21", "chrX"]
    chrom_ref_results = {
        "chr19": str(TEST_DIR / "ref_chr19.bed"),
        "chr21": str(TEST_DIR / "ref_chr21.bed"),
        "chrX": str(TEST_DIR / "ref_chrX.bed"),
    }
    matrices = np.load(TEST_DIR / "test_data.npz")
    intervals = np.load(TEST_DIR / "test_intervals.npz")
    return {
        "chromosomes": chromosomes,
        "chrom_ref_results": chrom_ref_results,
        "matrices": matrices,
        "intervals": intervals,
    }


def _bruteforce_penalized(scores, switch_costs, selection_penalty):
    scores = np.asarray(scores, dtype=float)
    switch_costs = np.asarray(switch_costs, dtype=float)
    selection_penalty = np.asarray(selection_penalty, dtype=float)
    n = len(scores)
    best_sol = None
    best_val = -np.inf
    best_count = None
    for bits in itertools.product([0, 1], repeat=n):
        sol = np.asarray(bits, dtype=np.uint8)
        if selection_penalty.ndim == 0:
            selected_penalty = float(selection_penalty) * np.sum(sol)
        else:
            selected_penalty = selection_penalty @ sol
        penalized = (
            scores @ sol
            - np.sum(switch_costs * np.abs(np.diff(sol)))
            - selected_penalty
        )
        if penalized > best_val or (
            np.isclose(penalized, best_val) and np.sum(sol) < best_count
        ):
            best_sol = sol
            best_val = float(penalized)
            best_count = int(np.sum(sol))
    return best_sol, best_val, best_count


def _write_paired_bam(
    bam_path: Path,
    chrom_sizes: dict[str, int],
    fragments_by_chrom: dict[str, list[tuple[int, int, int, int]]],
    *,
    read_len: int = 50,
    build_index: bool = True,
):
    """Write a coordinate-sorted paired-end BAM matching chrom_sizes.

    Each fragment entry is (start, frag_len, mapq, extra_flag).
    """
    header = {
        "HD": {"VN": "1.0", "SO": "coordinate"},
        "SQ": [
            {"SN": str(chrom), "LN": int(length)}
            for chrom, length in chrom_sizes.items()
        ],
    }
    chrom_to_tid = {chrom: idx for idx, chrom in enumerate(chrom_sizes)}
    unsorted_path = bam_path.with_name(f"{bam_path.stem}.unsorted.bam")
    read_idx = 0
    with pysam.AlignmentFile(unsorted_path, "wb", header=header) as bam_file:
        for chrom, fragments in fragments_by_chrom.items():
            tid = chrom_to_tid[chrom]
            chrom_len = int(chrom_sizes[chrom])
            for start, frag_len, mapq, extra_flag in fragments:
                fstart = max(0, int(start))
                flen = max(read_len, int(frag_len))
                if fstart + flen > chrom_len:
                    continue
                rlen = min(read_len, flen)
                mate_start = fstart + flen - rlen
                qname = f"frag_{read_idx}"
                read_idx += 1

                r1 = pysam.AlignedSegment()
                r1.query_name = qname
                r1.query_sequence = "A" * rlen
                r1.flag = 0x1 | 0x2 | 0x20 | 0x40 | int(extra_flag)
                r1.reference_id = tid
                r1.reference_start = fstart
                r1.mapping_quality = int(mapq)
                r1.cigar = ((0, rlen),)
                r1.next_reference_id = tid
                r1.next_reference_start = mate_start
                r1.template_length = flen
                r1.query_qualities = pysam.qualitystring_to_array("I" * rlen)
                bam_file.write(r1)

                r2 = pysam.AlignedSegment()
                r2.query_name = qname
                r2.query_sequence = "T" * rlen
                r2.flag = 0x1 | 0x2 | 0x10 | 0x80 | int(extra_flag)
                r2.reference_id = tid
                r2.reference_start = mate_start
                r2.mapping_quality = int(mapq)
                r2.cigar = ((0, rlen),)
                r2.next_reference_id = tid
                r2.next_reference_start = fstart
                r2.template_length = -flen
                r2.query_qualities = pysam.qualitystring_to_array("I" * rlen)
                bam_file.write(r2)

    pysam.sort("-o", str(bam_path), str(unsorted_path))
    os.remove(unsorted_path)
    if build_index:
        pysam.index(str(bam_path))


def _write_fragments_file(
    frag_gz_path: Path,
    records: list[tuple[str, int, int, str, int]],
    *,
    build_index: bool = True,
):
    plain_path = frag_gz_path.with_suffix("")
    sorted_records = sorted(records, key=lambda r: (r[0], r[1], r[2]))
    with plain_path.open("w", encoding="utf-8") as handle:
        for chrom, start, end, barcode, support in sorted_records:
            handle.write(f"{chrom}\t{int(start)}\t{int(end)}\t{barcode}\t{int(support)}\n")
    pysam.tabix_compress(str(plain_path), str(frag_gz_path), force=True)
    plain_path.unlink()
    if build_index:
        pysam.tabix_index(str(frag_gz_path), preset="bed", force=True)


def _write_h5ad_file(
    h5ad_path: Path,
    chrom_sizes: dict[str, int],
    bin_size_bp: int,
    matrix_by_chrom: dict[str, np.ndarray],
    obs_df: pd.DataFrame,
    *,
    use_csr: bool = True,
):
    var_rows = []
    blocks = []
    for chrom, length in chrom_sizes.items():
        if chrom not in matrix_by_chrom:
            continue
        starts = np.arange(0, int(length), int(bin_size_bp), dtype=np.int64)
        ends = np.minimum(starts + int(bin_size_bp), int(length))
        for start, end in zip(starts, ends):
            var_rows.append({"chrom": chrom, "start": int(start), "end": int(end)})
        blocks.append(np.asarray(matrix_by_chrom[chrom], dtype=np.int32))
    full_x = np.concatenate(blocks, axis=1)
    if use_csr:
        full_x = sparse.csr_matrix(full_x)
    var_df = pd.DataFrame(var_rows)
    var_df.index = [f"bin_{i}" for i in range(len(var_df))]
    adata = anndata.AnnData(X=full_x, obs=obs_df.copy(), var=var_df)
    adata.write_h5ad(h5ad_path)


def _load_bed_records(bed_file: str | Path) -> list[tuple[str, int, int]]:
    records = []
    with open(bed_file, "r", encoding="utf-8") as handle:
        for line in handle:
            line_ = line.strip()
            if line_ == "":
                continue
            chrom, start, end = line_.split("\t")[0:3]
            records.append((str(chrom), int(start), int(end)))
    return records


def _interval_jaccard(
    left_records: list[tuple[str, int, int]],
    right_records: list[tuple[str, int, int]],
) -> float:
    chroms = sorted(
        set(chrom for chrom, _, _ in left_records)
        | set(chrom for chrom, _, _ in right_records)
    )
    overlap_total = 0
    union_total = 0
    for chrom in chroms:
        left = sorted(
            [(start, end) for chrom_, start, end in left_records if chrom_ == chrom]
        )
        right = sorted(
            [(start, end) for chrom_, start, end in right_records if chrom_ == chrom]
        )
        i = 0
        j = 0
        while i < len(left) and j < len(right):
            start = max(left[i][0], right[j][0])
            end = min(left[i][1], right[j][1])
            if end > start:
                overlap_total += end - start
            if left[i][1] <= right[j][1]:
                i += 1
            else:
                j += 1
        chrom_union = sum(end - start for start, end in left) + sum(
            end - start for start, end in right
        )
        union_total += chrom_union
    union_total -= overlap_total
    if union_total <= 0:
        return 0.0
    return float(overlap_total) / float(union_total)


# ---------------------------------------------------------------------------
# 20 preserved pure DP / WLS / budget / BED / length-bin tests
# ---------------------------------------------------------------------------


@pytest.mark.correctness
def test_combine_chrom_results_no_names(test_setup, tmp_path):
    combined_outfile = combine_chrom_results(
        [str(x) for x in test_setup["chrom_ref_results"].values()],
        output_file=str(tmp_path / "test_combined.bed"),
    )
    assert os.path.exists(combined_outfile)
    expected_records = []
    for ref_file in test_setup["chrom_ref_results"].values():
        expected_records.extend(_load_bed_records(ref_file))
    combined_jaccard = round(
        _interval_jaccard(
            _load_bed_records(combined_outfile),
            expected_records,
        ),
        5,
    )
    assert combined_jaccard > 0.99


@pytest.mark.correctness
def test_score_loci_wls_log_scales_input():
    scores, details = score_loci_wls(
        np.array([[1.0, 3.0, 15.0]]),
        interval_bp=50,
        return_details=True,
    )
    assert details["input_scale"] == "log2p1"
    assert details["centeringMethod"] == "rollingMedian"
    assert np.allclose(details["mean"], np.array([-1.0, 0.0, 2.0]))
    assert details["centeringWindowBP"] == 24_000
    assert details["centeringWindowBins"] == 3
    expectedZ = details["mean"] / np.sqrt(
        details["standard_error"] ** 2 + details["bgSharedVar"]
    )
    assert np.allclose(scores, expectedZ)


@pytest.mark.correctness
def test_score_loci_wls_explicit_min_effect_shrinks_standardized_score():
    scores, details = score_loci_wls(
        np.array([[1.0, 3.0, 15.0]]),
        interval_bp=50,
        min_effect=0.5,
        return_details=True,
    )
    assert np.isclose(details["min_effect"], 0.5)
    expectedZ = (details["mean"] - 0.5) / np.sqrt(
        details["standard_error"] ** 2 + details["bgSharedVar"]
    )
    assert np.allclose(scores, expectedZ)


@pytest.mark.correctness
def test_gls_quasi_reml_downweights_noisy_and_dead_replicates():
    rng = np.random.default_rng(123)
    n = 8000
    signalVec = np.zeros(n, dtype=np.float64)
    for start in range(400, 7600, 400):
        signalVec[start : start + 40] = 4.0
    peakMask = signalVec > 2.0

    # noisy fourth replicate should receive tiny weight while peaks stay near true height
    noisyMat = np.vstack(
        [signalVec + rng.normal(0.0, 0.25, size=n) for _ in range(3)]
        + [signalVec + rng.normal(0.0, 1.5, size=n)]
    )
    _, noisyDetails = ROCCO_INFERENCE._score_centered_wls_matrix(noisyMat)
    assert not np.any(noisyDetails["dead_replicates"])
    assert noisyDetails["sample_weights"][3] < 0.05
    assert np.mean(noisyDetails["sample_weights"][:3]) > 0.30
    assert abs(float(np.mean(noisyDetails["mean"][peakMask])) - 4.0) < 0.15

    # flat all-zero replicate must be flagged dead rather than hijacking quasi-REML
    deadMat = np.vstack(
        [signalVec + rng.normal(0.0, 0.25, size=n) for _ in range(3)]
        + [np.zeros(n, dtype=np.float64)]
    )
    _, deadDetails = ROCCO_INFERENCE._score_centered_wls_matrix(deadMat)
    assert bool(deadDetails["dead_replicates"][3])
    assert deadDetails["sample_weights"][3] == 0.0
    assert abs(float(np.mean(deadDetails["mean"][peakMask])) - 4.0) < 0.15


@pytest.mark.correctness
def test_gls_disjoint_pair_shrinkage_concordance_se_and_tied_matrix():
    rng = np.random.default_rng(77)
    n = 12000
    baseVec = rng.normal(0.0, 0.2, size=n)
    homMat = baseVec[None, :] + rng.normal(0.0, 0.5, size=(6, n))
    _, homDetails = ROCCO_INFERENCE._score_centered_wls_matrix(homMat)
    assert float(np.mean(homDetails["shrinkage_weights"])) < 0.10

    thetaVec = np.exp(rng.normal(0.0, 0.9, size=n))
    hetMat = baseVec[None, :] + rng.normal(0.0, 0.5, size=(6, n)) * np.sqrt(thetaVec)[None, :]
    _, hetDetails = ROCCO_INFERENCE._score_centered_wls_matrix(hetMat)
    assert float(np.mean(hetDetails["shrinkage_weights"])) > 0.30
    _, hetDetailsLowDf = ROCCO_INFERENCE._score_centered_wls_matrix(hetMat, prior_df=2.0)
    assert float(np.mean(hetDetailsLowDf["shrinkage_weights"])) > 0.50

    # discordant locus (+6,+6,0,0) must have larger SE and lower score than concordant (+3,+3,+3,+3)
    discMat = rng.normal(0.0, 0.2, size=(4, 4000))
    discMat[:, 2000:2500] += rng.normal(0.0, 1.0, size=(4, 500))
    discMat[:, 1000:1010] = 3.0
    discMat[:2, 1100:1110] = 6.0
    discMat[2:, 1100:1110] = 0.0
    discScores, discDetails = ROCCO_INFERENCE._score_centered_wls_matrix(discMat)
    assert discDetails["standard_error"][1105] > discDetails["standard_error"][1005] * 2.0
    assert discScores[1005] > discScores[1105]
    _, discDetailsLowDf = ROCCO_INFERENCE._score_centered_wls_matrix(discMat, prior_df=2.0)
    assert discDetailsLowDf["standard_error"][1105] > discDetailsLowDf["standard_error"][1005] * 3.5

    # tied all-zero large matrix stays finite with positive SE and zero-centered scores
    tiedMat = np.zeros((3, 250000), dtype=np.float64)
    tiedScores, tiedDetails = ROCCO_INFERENCE._score_centered_wls_matrix(
        tiedMat,
        prior_df=10.0,
    )
    assert tiedScores.shape == (250000,)
    assert np.allclose(tiedDetails["mean"], 0.0)
    assert np.all(tiedDetails["standard_error"] > 0.0)
    assert np.allclose(tiedScores, 0.0)


@pytest.mark.correctness
@pytest.mark.parametrize(("n_loci", "interval_bp"), [(31, 50), (32, 100), (17, 100_000), (64, 50_000)])
def test_rolling_median_baseline_exact_parity_and_ties(n_loci, interval_bp):
    from numpy.lib.stride_tricks import sliding_window_view

    rng = np.random.default_rng(100 + n_loci)
    x = np.arange(n_loci, dtype=np.float64)
    values = np.vstack(
        (
            np.sin(x / 3.0),
            (x - 7.0) ** 2,
            rng.integers(0, 3, size=n_loci).astype(np.float64),
            np.zeros(n_loci, dtype=np.float64),
        )
    )
    window_bins = ROCCO_INFERENCE._resolve_centering_window_bins(n_loci, interval_bp)
    baseline = ROCCO_INFERENCE._rolling_median_baseline(values, window_bins)

    half = window_bins // 2
    rolling = np.median(sliding_window_view(values, window_bins, axis=1), axis=-1)
    expected = np.empty_like(values)
    expected[:, half : n_loci - half] = rolling
    if half > 0:
        expected[:, :half] = rolling[:, :1]
        expected[:, n_loci - half :] = rolling[:, -1:]

    assert np.allclose(baseline, expected, rtol=0.0, atol=1.0e-13)
    assert window_bins % 2 == 1
    assert window_bins <= n_loci

    # masked parity including an all-masked gap exceeding window_bins
    validMask = rng.random(n_loci) > 0.30
    if n_loci >= 30 and window_bins < n_loci:
        gapLen = min(window_bins + 2, n_loci // 2)
        validMask[n_loci // 4 : n_loci // 4 + gapLen] = False
    if not np.any(validMask):
        validMask[0] = True
    maskedBaseline = ROCCO_INFERENCE._rolling_median_baseline(
        values,
        window_bins,
        valid_mask=validMask,
    )
    expectedMasked = np.empty_like(values)
    for rowIdx in range(values.shape[0]):
        rowFallback = float(np.median(values[rowIdx, validMask]))
        rowMeds = np.empty(n_loci - window_bins + 1, dtype=np.float64)
        for start in range(n_loci - window_bins + 1):
            subMask = validMask[start : start + window_bins]
            rowMeds[start] = (
                float(np.median(values[rowIdx, start : start + window_bins][subMask]))
                if np.any(subMask)
                else rowFallback
            )
        expectedMasked[rowIdx, half : n_loci - half] = rowMeds
        if half > 0:
            expectedMasked[rowIdx, :half] = rowMeds[0]
            expectedMasked[rowIdx, n_loci - half :] = rowMeds[-1]
    assert np.allclose(maskedBaseline, expectedMasked, rtol=0.0, atol=1.0e-13)

    assert ROCCO_INFERENCE._resolve_centering_window_bins(30000, 50) == 481
    assert ROCCO_INFERENCE._resolve_centering_window_bins(20000, 100) == 241
    assert (
        ROCCO_INFERENCE._resolve_centering_window_bins(
            30000, 50, baseline_window_bp=500_000
        )
        == 10001
    )


@pytest.mark.correctness
def test_exact_dp_matches_bruteforce():
    rng = np.random.default_rng(7)
    scores = rng.normal(size=9)
    switch_costs = rng.uniform(0.2, 1.3, size=8)
    for selection_penalty in (-0.5, 0.0, 0.6, 1.4):
        sol, penalized_objective, selected_count = solve_penalized_chain(
            scores,
            switch_costs,
            selection_penalty,
        )
        brute_sol, brute_val, brute_count = _bruteforce_penalized(
            scores,
            switch_costs,
            selection_penalty,
        )
        assert np.array_equal(sol, brute_sol)
        assert np.isclose(penalized_objective, brute_val)
        assert selected_count == brute_count


@pytest.mark.correctness
def test_solve_chrom_exact_soft_budget_modes():
    scores = np.array([0.5, 1.5, 1.4, -0.2, 3.0, 2.8, -0.1, 0.1])
    cases = [
        (None, None, "unpenalized", 0.0, None),
        (0.0, None, "soft_selection_penalty", np.quantile(scores, 1.0), 0),
        (0.25, None, "soft_selection_penalty", np.quantile(scores, 0.75), 2),
        (1.0, None, "soft_selection_penalty", 0.0, 8),
        (np.array([0.0, 1.0]), 0.6, "manual_selection_penalty", 0.6, None),
    ]
    for (
        budget,
        selection_penalty,
        budget_mode,
        expected_penalty,
        expected_target_count,
    ) in cases:
        solution, objective, details = solve_chrom_exact(
            scores,
            budget=budget,
            gamma=1.0,
            selection_penalty=selection_penalty,
            return_details=True,
        )
        assert solution.dtype == np.uint8
        assert details["budget_mode"] == budget_mode
        assert details["selection_penalty"] == pytest.approx(expected_penalty)
        assert np.isclose(
            objective,
            objective_value(
                solution,
                scores,
                build_switch_costs(scores, gamma=1.0),
            ),
        )
        if budget is not None and selection_penalty is None:
            assert details["budget"] == pytest.approx(
                float(np.mean(np.atleast_1d(budget)))
            )
            assert details["budget_target_count"] == expected_target_count
        else:
            assert "budget" not in details


@pytest.mark.correctness
def test_gaussian_empirical_null_zero_wall_and_cpm_floor():
    # sig75 guards against mode zero-wall collapse without blowing up on discrete left-floor ties
    rng = np.random.default_rng(20260831)
    zeroWallVec = rng.normal(-0.5, 0.4, size=10_000)
    zeroWallVec[:4_000] = -0.5 + rng.normal(0.0, 0.02, size=4_000)
    _, wallScale, wallMeta = estimateGaussianEmpiricalNull(zeroWallVec)
    assert wallScale > 1.8 * wallMeta["nullScaleMedian"]
    assert wallScale == pytest.approx(wallMeta["nullScaleQ75"])

    cpmFloorVec = np.concatenate(
        [
            np.full(360, -4.0, dtype=np.float64),
            rng.normal(-0.65, 0.20, size=1_140),
            rng.uniform(0.5, 4.0, size=500),
        ]
    )
    _, cpmScale, cpmMeta = estimateGaussianEmpiricalNull(cpmFloorVec)
    assert cpmScale < 0.60
    assert cpmMeta["nullScaleQ75"] < 0.60


@pytest.mark.correctness
def test_sparse_zero_inflated_budget_continuity_and_reml_stability():
    rng = np.random.default_rng(20261205)
    n = 120_000
    depthsVec = np.array([3.0, 7.5, 4.4, 3.4], dtype=np.float64)
    scaleVec = 25.0 / depthsVec

    # construct sparse zero-inflated RPGC-like tracks with 2% true consensus peaks
    sparseMat = np.zeros((4, n), dtype=np.float64)
    peakMaskVec = np.zeros(n, dtype=bool)
    for start in range(500, n - 500, 1000):
        peakMaskVec[start : start + 20] = True
    peakIdxVec = np.flatnonzero(peakMaskVec)
    for r in range(4):
        bgPosVec = rng.integers(0, n - 3, size=int(0.03 * n * (depthsVec[r] / 4.0)))
        for off in range(3):
            np.add.at(sparseMat[r], bgPosVec + off, scaleVec[r] / 3.0)
        pkPosVec = rng.choice(peakIdxVec, size=int(0.08 * n * (depthsVec[r] / 4.0)))
        for off in range(3):
            np.add.at(sparseMat[r], np.minimum(pkPosVec + off, n - 1), scaleVec[r] / 3.0)

    # deepest replicate must not collapse to dead GLS weight from all-zero strata
    _, glsDetails = score_loci_wls(sparseMat, interval_bp=50, return_details=True)
    assert not np.any(glsDetails["dead_replicates"])
    assert float(glsDetails["sample_weights"][1]) > 0.02
    assert float(np.max(glsDetails["sample_scales"]) / np.min(glsDetails["sample_scales"])) < 10.0

    # adding one dense 300 kb cluster (> 500 kb / 2 median half-window) must not create a discontinuous sLowVec cliff on replicateNullSds
    budBase, metaBase = estimateDawidSkeneBudget(
        sparseMat,
        stepBP=50,
        scaleBP=3600.0,
        bgReplicateVar=glsDetails["bgReplicateVarVec"],
        sampleScales=glsDetails["sample_scales"],
        deadReplicates=glsDetails["dead_replicates"],
        returnDetails=True,
    )
    clusterMat = sparseMat.copy()
    clusterMat[:, 20_000:26_000] += 6.0
    clusterMat[:, 20_000:26_000:10] = 0.0
    budCluster, metaCluster = estimateDawidSkeneBudget(
        clusterMat,
        stepBP=50,
        scaleBP=3600.0,
        bgReplicateVar=glsDetails["bgReplicateVarVec"],
        sampleScales=glsDetails["sample_scales"],
        deadReplicates=glsDetails["dead_replicates"],
        returnDetails=True,
    )
    assert 0.01 <= budBase <= 0.04
    assert max(metaBase["thresholdP0"]) < 0.05
    assert np.allclose(
        metaBase["replicateNullSds"],
        metaCluster["replicateNullSds"],
        rtol=0.15,
    )
    assert abs(budCluster - budBase) < 0.005

    # zero-background consensus peaks must not be suppressed by sSparseVec
    zeroBgMat = np.zeros((4, 60_000), dtype=np.float64)
    for start in range(1000, 59_000, 2000):
        zeroBgMat[:, start : start + 40] = rng.uniform(5.0, 12.0, size=(4, 40))
    zeroBgBud = estimateDawidSkeneBudget(zeroBgMat, stepBP=50, scaleBP=3600.0)
    assert 0.015 <= zeroBgBud <= 0.035

    # unsmoothed sparse cut-site tracks (scaleBP < 2600 -> smoothBins == 1) must not over-threshold narrow peaks
    atacMat = np.zeros((4, 80_000), dtype=np.float64)
    for r in range(4):
        atacMat[r] = rng.poisson(0.20, size=80_000).astype(np.float64) * 5.0
    for start in range(400, 79_600, 1000):
        atacMat[:, start : start + 10] += rng.poisson(2.5, size=(4, 10)).astype(np.float64) * 5.0
    atacBud, atacMeta = estimateDawidSkeneBudget(
        atacMat, stepBP=50, scaleBP=1800.0, returnDetails=True
    )
    assert atacMeta["smoothBins"] == 1
    assert 0.006 <= atacBud <= 0.018
    assert max(atacMeta["thresholdP0"]) < 0.04


@pytest.mark.correctness
def test_small_end_to_end_subset(test_setup, tmp_path):
    chrom = "chr21"
    subMat = test_setup["matrices"][chrom][:, :5000]
    scores, details = score_loci_wls(
        subMat,
        interval_bp=50,
        return_details=True,
    )
    assert scores.shape == (5000,)
    budget_fraction, budget_meta = estimateDawidSkeneBudget(
        subMat,
        stepBP=50,
        scaleBP=2000.0,
        returnDetails=True,
    )
    assert 0.0025 <= budget_fraction <= 0.25
    assert budget_meta["budgetMethod"] == "dawid_skene_binomial"
    assert budget_meta["numValidLoci"] == 5000
    assert np.all(np.isfinite(scores)) and np.any(scores > 2.0)

    solution, objective, solve_details = solve_chrom_exact(
        scores,
        budget=0.02,
        gamma=1.0,
        return_details=True,
    )
    assert solve_details["budget_mode"] == "soft_selection_penalty"
    assert solve_details["budget"] == pytest.approx(0.02)
    chrom_outfile = chrom_solution_to_bed(
        chrom,
        test_setup["intervals"][chrom][:5000],
        solution,
        ID="subset",
        output_dir=tmp_path,
    )
    assert os.path.exists(chrom_outfile)
    assert np.isfinite(objective)


# ---------------------------------------------------------------------------
# constants, config, exports, ccounts adapter, H1/H2/C3/C4, and CLI
# ---------------------------------------------------------------------------


@pytest.mark.correctness
def test_constants_ccounts_assemblies_and_blacklists(tmp_path):
    assert set(DEFAULT_EFFECTIVE_GENOME_SIZES) == set(ccounts.assemblyChromosomeSizes)
    hg38_sizes = resolveGenomeSizes(genomeName="hg38")
    assert hg38_sizes["chr21"] == 46_709_983

    hg38_bl = resolveBlacklistRanges(genomeName="hg38", chromSizes=hg38_sizes)
    assert "chr21" in hg38_bl and len(hg38_bl["chr21"]) > 0

    # 5 size-only assemblies cleanly return empty blacklist dict
    for assembly in ("danRer11", "rn6", "rn7", "rn8", "sacCer2"):
        sizes = resolveGenomeSizes(genomeName=assembly)
        assert len(sizes) > 0
        assert resolveBlacklistRanges(genomeName=assembly, chromSizes=sizes) == {}

    # custom gzipped BED3 override clamped to chromSizes and merged
    bl_gz = tmp_path / "custom.blacklist.bed.gz"
    with gzip.open(bl_gz, "wt", encoding="utf-8") as handle:
        handle.write("# comment\n")
        handle.write("chr1\t100\t250\n")
        handle.write("chr1\t200\t400\n")
        handle.write("chr1\t900\t5000\n")
        handle.write("chrMissing\t0\t100\n")
    custom_bl = resolveBlacklistRanges(
        blacklistFile=bl_gz,
        chromSizes={"chr1": 1000},
    )
    assert custom_bl == {"chr1": ((100, 400), (900, 1000))}
    assert (
        resolveBlacklistRanges(
            genomeName="hg38", useBlacklist=False, chromSizes=hg38_sizes
        )
        == {}
    )
    assert (
        resolveEffectiveGenomeSizeBP(
            chromSizes={"chr1": 1000, "chrX": 500},
            blacklistRanges=custom_bl,
            excludeForNorm=("chrX",),
        )
        == 600
    )


@pytest.mark.correctness
def test_h1_resolution_invariant_1x_rpgc_and_multipliers(tmp_path):
    chrom_len = 200_000
    chrom_sizes = {"chr1": chrom_len}
    sizes_file = tmp_path / "h1.sizes"
    sizes_file.write_text(f"chr1\t{chrom_len}\n", encoding="utf-8")

    # uniform paired-end fragments every 100 bp (length 200 bp) across chr1
    frags = [(pos, 200, 60, 0) for pos in range(0, chrom_len - 200, 100)]
    bam_paths = []
    for rep in range(3):
        bam_path = tmp_path / f"pe_uniform_{rep}.bam"
        _write_paired_bam(bam_path, chrom_sizes, {"chr1": frags})
        bam_paths.append(str(bam_path))

    for step_bp in (50, 100):
        cfg = resolveConfig(
            {
                "genomeParams": {
                    "chromSizesFile": str(sizes_file),
                    "useBlacklist": False,
                    "excludeForNorm": [],
                    "effectiveGenomeSizeBP": chrom_len,
                },
                "inputParams": {"bamFiles": bam_paths},
                "countingParams": {
                    "intervalSizeBP": step_bp,
                    "normMethod": "RPGC",
                    "countMode": "conservedFractionalOverlap",
                    "bamInputMode": "auto",
                },
            }
        )
        with openCcountsReader(cfg) as reader:
            norm, _ = buildNormalization(reader, cfg, chrom_sizes, {})
            track = readChromosomeTrack(
                reader,
                norm,
                "chr1",
                chrom_sizes,
                {},
                retainRawCounts=True,
            )
            assert track is not None
            # interior mean RPGC converges to 1x at both 50 bp and 100 bp
            interior = track["normMatrix"][0, 10:-10]
            assert np.mean(interior) == pytest.approx(1.0, rel=0.03)
            # verify normalization multipliers match normMatrix / rawMatrix
            nz = track["rawMatrix"][0] > 0
            ratio = track["normMatrix"][0, nz] / track["rawMatrix"][0, nz]
            assert np.allclose(ratio, track["sampleMultipliers"][0], rtol=1.0e-5)


@pytest.mark.correctness
def test_h2_blacklist_masking_post_budget_guard_override_and_opt_out(tmp_path):
    # use hg38 chr21 length and a real ccounts hg38 chr21 blacklist interval
    chr21_len = int(ccounts.assemblyChromosomeSizes["hg38"]["chr21"])
    bl_start, bl_end = ccounts.assemblyBlacklistRanges["hg38"]["chr21"][0]
    bl_mid = (bl_start + bl_end) // 2
    # place active window around bl_mid + 500 kb of clean euchromatin nearby
    region_start = max(0, (bl_start - 100_000) // 100 * 100)
    region_end = min(chr21_len, (bl_end + 400_000) // 100 * 100)
    peak_center = ((bl_end + 150_000) // 100) * 100

    rng = np.random.default_rng(123)
    bam_paths = []
    for rep in range(3):
        frags = []
        # uniform background across [region_start, region_end)
        for pos in range(region_start, region_end - 200, 200):
            n_bg = int(rng.poisson(2.0))
            for _ in range(n_bg):
                jitter = int(rng.integers(0, 150))
                frags.append((pos + jitter, 150, 60, 0))
        # strong true peak outside blacklist
        for _ in range(180):
            s = int(peak_center + rng.normal(0.0, 120.0)) - 75
            frags.append((s, 150, 60, 0))
        # massive 10x artifact spike inside ccounts hg38 blacklist
        for _ in range(400):
            s = int(bl_mid + rng.normal(0.0, 120.0)) - 75
            frags.append((s, 150, 60, 0))
        bam_path = tmp_path / f"rep{rep}.bam"
        _write_paired_bam(bam_path, {"chr21": chr21_len}, {"chr21": frags})
        bam_paths.append(str(bam_path))

    base_cfg = {
        "genomeParams": {
            "name": "hg38",
            "chromosomes": ["chr21"],
            "effectiveGenomeSizeBP": region_end - region_start,
        },
        "inputParams": {"bamFiles": bam_paths},
        "countingParams": {"intervalSizeBP": 100, "normMethod": "RPGC"},
        "peakParams": {
            "peakMode": "narrow",
            "lengthScaleOptions": {"blockCount": 64},
        },
    }

    # default assembly blacklist blocks the artifact spike while recovering the true peak
    out_default = tmp_path / "default_bl.bed"
    res_default = run_rocco(
        {**base_cfg, "outputParams": {"outputFile": str(out_default)}}
    )
    default_peaks = _load_bed_records(res_default["outputFile"])
    assert any(s <= peak_center < e for _, s, e in default_peaks)
    assert not any(
        min(e, bl_end) > max(s, bl_start) for _, s, e in default_peaks
    )

    # opt-out (useBlacklist: false) recovers the planted blacklist spike
    out_nobl = tmp_path / "no_bl.bed"
    no_bl_cfg = {
        **base_cfg,
        "genomeParams": {**base_cfg["genomeParams"], "useBlacklist": False},
        "outputParams": {"outputFile": str(out_nobl)},
    }
    res_nobl = run_rocco(no_bl_cfg)
    nobl_peaks = _load_bed_records(res_nobl["outputFile"])
    assert any(min(e, bl_end) > max(s, bl_start) for _, s, e in nobl_peaks)

    # custom blacklistFile masks the true peak instead
    custom_bl_file = tmp_path / "custom_bl.bed"
    custom_bl_file.write_text(
        f"chr21\t{peak_center - 1000}\t{peak_center + 1000}\n", encoding="utf-8"
    )
    out_custom = tmp_path / "custom_bl.bed"
    custom_cfg = {
        **base_cfg,
        "genomeParams": {
            **base_cfg["genomeParams"],
            "blacklistFile": str(custom_bl_file),
        },
        "outputParams": {"outputFile": str(out_custom)},
    }
    res_custom = run_rocco(custom_cfg)
    custom_peaks = _load_bed_records(res_custom["outputFile"])
    assert not any(
        min(e, peak_center + 1000) > max(s, peak_center - 1000)
        for _, s, e in custom_peaks
    )


@pytest.mark.correctness
def test_c4_zero_summit_phase_shift_at_50bp_and_100bp(tmp_path):
    chrom_len = 200_000
    chrom_sizes = {"chr1": chrom_len}
    sizes_file = tmp_path / "c4.sizes"
    sizes_file.write_text(f"chr1\t{chrom_len}\n", encoding="utf-8")
    # 8 planted summits spanning both blocks (~3-4% chromosome occupancy)
    planted_summits = [
        20_050,
        40_050,
        65_050,
        85_050,
        115_050,
        135_050,
        160_050,
        180_050,
    ]

    rng = np.random.default_rng(314)
    bam_paths = []
    for rep in range(3):
        frags = []
        for pos in range(0, chrom_len - 200, 200):
            for _ in range(int(rng.poisson(1.5))):
                frags.append((pos + int(rng.integers(0, 150)), 150, 60, 0))
        for center in planted_summits:
            for _ in range(450):
                # symmetric paired-end fragments centered directly on center
                c_draw = int(round(center + rng.normal(0.0, 120.0)))
                frags.append((c_draw - 75, 150, 60, 0))
        bam_path = tmp_path / f"impulse_{rep}.bam"
        _write_paired_bam(bam_path, chrom_sizes, {"chr1": frags})
        bam_paths.append(str(bam_path))

    for step_bp in (100, 50):
        out_bed = tmp_path / f"c4_{step_bp}.bed"
        res = run_rocco(
            {
                "genomeParams": {
                    "chromSizesFile": str(sizes_file),
                    "useBlacklist": False,
                    "excludeForNorm": [],
                },
                "inputParams": {"bamFiles": bam_paths},
                "countingParams": {
                    "intervalSizeBP": step_bp,
                    "normMethod": "RPGC",
                    "countMode": "conservedFractionalOverlap",
                    "bamInputMode": "auto",
                },
                "peakParams": {
                    "peakMode": "narrow",
                    "lengthScaleOptions": {"blockCount": 64},
                },
                "outputParams": {"outputFile": str(out_bed)},
            }
        )
        np_rows = Path(res["narrowPeakFile"]).read_text(encoding="utf-8").splitlines()
        offsets = []
        for center in planted_summits:
            matched = [
                int(r.split("\t")[1]) + int(r.split("\t")[9])
                for r in np_rows
                if int(r.split("\t")[1]) <= center < int(r.split("\t")[2])
            ]
            assert len(matched) == 1
            offsets.append(matched[0] - center)
        # zero systematic rightward boxcar shift (within half-bin quantization)
        assert abs(float(np.median(offsets))) <= step_bp / 2.0


@pytest.mark.correctness
def test_fragments_format_read_support_rpgc_and_cpm(tmp_path):
    chrom_len = 160_000
    sizes_file = tmp_path / "frags.sizes"
    sizes_file.write_text(f"chr1\t{chrom_len}\n", encoding="utf-8")

    rng = np.random.default_rng(202)
    frag_paths = []
    for rep in range(3):
        records = []
        for pos in range(0, chrom_len - 200, 200):
            for _ in range(int(rng.poisson(1.5))):
                s = pos + int(rng.integers(0, 140))
                records.append(("chr1", s, s + 150, "BC1", 1))
        # planted peak with read support == 5 per fragment
        for _ in range(150):
            s = int(80_000 + rng.normal(0.0, 120.0)) - 75
            records.append(("chr1", s, s + 150, "BC1", 5))
        path = tmp_path / f"rep{rep}.fragments.bed.gz"
        _write_fragments_file(path, records)
        frag_paths.append(str(path))

    # verify fragmentsUseReadSupport=True boosts GLS peak enrichment vs False
    sig_by_support = {}
    for use_support in (False, True):
        out_bed = tmp_path / f"frags_support_{use_support}.bed"
        res = run_rocco(
            {
                "genomeParams": {
                    "chromSizesFile": str(sizes_file),
                    "useBlacklist": False,
                    "excludeForNorm": [],
                },
                "inputParams": {"files": frag_paths},
                "countingParams": {
                    "intervalSizeBP": 100,
                    "normMethod": "RPGC",
                    "fragmentsUseReadSupport": use_support,
                },
                "peakParams": {
                    "peakMode": "narrow",
                    "lengthScaleOptions": {"blockCount": 64},
                },
                "outputParams": {"outputFile": str(out_bed)},
            }
        )
        peaks = _load_bed_records(res["outputFile"])
        assert any(s <= 80_000 < e for _, s, e in peaks)
        np_rows = [ln.split("\t") for ln in Path(res["narrowPeakFile"]).read_text(encoding="utf-8").splitlines() if ln.strip()]
        matched_sigs = [float(r[6]) for r in np_rows if int(r[1]) <= 80_000 < int(r[2])]
        assert matched_sigs
        sig_by_support[use_support] = max(matched_sigs)

    assert sig_by_support[True] > sig_by_support[False] + 0.5


@pytest.mark.correctness
def test_h5ad_cells_selectgroups_pseudobulks_and_missing_contig_guard(tmp_path):
    chrom_len = 120_000
    bin_size = 100
    n_bins = chrom_len // bin_size
    sizes_file = tmp_path / "h5.sizes"
    sizes_file.write_text(f"chr1\t{chrom_len}\nchr2\t{chrom_len}\n", encoding="utf-8")

    rng = np.random.default_rng(606)
    cell_paths = []
    pb_paths = []
    t_peak_bins = (200, 400, 800, 1000)
    b_peak_bins = (600,)
    bin_idx = np.arange(n_bins, dtype=np.float64)
    for rep in range(3):
        # 6 cells: 3 in group T (peaks at t_peak_bins), 3 in group B (peak at b_peak_bins)
        # sparse scATAC-like background (0-2 counts/bin) with crisp group-specific peaks
        mat = rng.poisson(0.25, size=(6, n_bins)).astype(np.int32)
        for center in t_peak_bins:
            bump = np.rint(60.0 * np.exp(-0.5 * ((bin_idx - center) / 3.5) ** 2)).astype(
                np.int32
            )
            mat[0:3] += bump[None, :]
        for center in b_peak_bins:
            bump = np.rint(60.0 * np.exp(-0.5 * ((bin_idx - center) / 3.5) ** 2)).astype(
                np.int32
            )
            mat[3:6] += bump[None, :]
        obs = pd.DataFrame(
            {"cellType": ["T", "T", "T", "B", "B", "B"]},
            index=[f"c{rep}_{i}" for i in range(6)],
        )
        # omit chr2 from var to test missing-contig H5AD guard
        cell_path = tmp_path / f"cells_{rep}.h5ad"
        _write_h5ad_file(
            cell_path,
            {"chr1": chrom_len, "chr2": chrom_len},
            bin_size,
            {"chr1": mat},
            obs,
            use_csr=True,
        )
        cell_paths.append(str(cell_path))

        pb_mat = mat[0:3].sum(axis=0, keepdims=True).astype(np.int32)
        pb_obs = pd.DataFrame({"cellType": ["T"]}, index=[f"pb_{rep}"])
        pb_path = tmp_path / f"pb_{rep}.h5ad"
        _write_h5ad_file(
            pb_path,
            {"chr1": chrom_len},
            bin_size,
            {"chr1": pb_mat},
            pb_obs,
            use_csr=False,
        )
        pb_paths.append(str(pb_path))

    # cells mode + selectGroups=["T"] + missing chr2 skipped cleanly + default CPM
    out_cells = tmp_path / "h5_cells.bed"
    res_cells = run_rocco(
        {
            "genomeParams": {
                "chromSizesFile": str(sizes_file),
                "chromosomes": ["chr1", "chr2"],
                "useBlacklist": False,
                "excludeForNorm": [],
            },
            "inputParams": {
                "samples": [
                    {"name": "r0", "path": cell_paths[0], "matrixRows": "cells"},
                    {"name": "r1", "path": cell_paths[1], "matrixRows": "cells"},
                    {"name": "r2", "path": cell_paths[2], "matrixRows": "cells"},
                ]
            },
            "countingParams": {
                "intervalSizeBP": bin_size,
                "cellMetadata": {"groupColumn": "cellType"},
                "selectGroups": ["T"],
            },
            "peakParams": {
                "peakMode": "narrow",
                "minLengthBP": 300,
                "lengthScaleOptions": {"blockCount": 64},
            },
            "outputParams": {"outputFile": str(out_cells)},
        }
    )
    assert res_cells["chromosomes"] == ["chr1"]
    assert res_cells["normalization"]["method"] == "CPM"
    cell_peaks = _load_bed_records(res_cells["outputFile"])
    assert any(s <= 40_000 < e for _, s, e in cell_peaks)
    assert not any(s <= 60_000 < e for _, s, e in cell_peaks)

    # pseudobulks mode
    out_pb = tmp_path / "h5_pb.bed"
    res_pb = run_rocco(
        {
            "genomeParams": {
                "chromSizesFile": str(sizes_file),
                "chromosomes": ["chr1"],
                "useBlacklist": False,
                "excludeForNorm": [],
            },
            "inputParams": {
                "samples": [
                    {"name": "p0", "path": pb_paths[0], "matrixRows": "pseudobulks"},
                    {"name": "p1", "path": pb_paths[1], "matrixRows": "pseudobulks"},
                    {"name": "p2", "path": pb_paths[2], "matrixRows": "pseudobulks"},
                ]
            },
            "countingParams": {"intervalSizeBP": bin_size, "normMethod": "CPM"},
            "peakParams": {
                "peakMode": "narrow",
                "minLengthBP": 300,
                "lengthScaleOptions": {"blockCount": 64},
            },
            "outputParams": {"outputFile": str(out_pb)},
        }
    )
    pb_peaks = _load_bed_records(res_pb["outputFile"])
    assert any(s <= 40_000 < e for _, s, e in pb_peaks)


def _write_single_end_bam(
    bam_path: Path,
    chrom_sizes: dict[str, int],
    reads_by_chrom: dict[str, list[tuple[int, bool, int, str | None]]],
    *,
    read_len: int = 50,
    barcode_tag: str = "CB",
):
    header = {
        "HD": {"VN": "1.0", "SO": "coordinate"},
        "SQ": [
            {"SN": str(chrom), "LN": int(length)}
            for chrom, length in chrom_sizes.items()
        ],
    }
    chrom_to_tid = {chrom: idx for idx, chrom in enumerate(chrom_sizes)}
    unsorted_path = bam_path.with_name(f"{bam_path.stem}.unsorted.bam")
    read_idx = 0
    with pysam.AlignmentFile(unsorted_path, "wb", header=header) as bam_file:
        for chrom, reads in reads_by_chrom.items():
            tid = chrom_to_tid[chrom]
            chrom_len = int(chrom_sizes[chrom])
            for start, is_rev, mapq, barcode in reads:
                if start < 0 or start + read_len > chrom_len:
                    continue
                seg = pysam.AlignedSegment()
                seg.query_name = f"se_{read_idx}"
                read_idx += 1
                seg.query_sequence = "A" * read_len
                seg.flag = 0x10 if is_rev else 0
                seg.reference_id = tid
                seg.reference_start = int(start)
                seg.mapping_quality = int(mapq)
                seg.cigar = ((0, read_len),)
                seg.query_qualities = pysam.qualitystring_to_array("I" * read_len)
                if barcode is not None:
                    seg.set_tag(barcode_tag, str(barcode))
                bam_file.write(seg)
    pysam.sort("-o", str(bam_path), str(unsorted_path))
    unsorted_path.unlink()
    pysam.index(str(bam_path))


@pytest.mark.correctness
def test_single_end_infer_fragment_length_and_per_sample_extensions(tmp_path):
    chrom_len = 160_000
    chrom_sizes = {"chr1": chrom_len}
    sizes_file = tmp_path / "se.sizes"
    sizes_file.write_text(f"chr1\t{chrom_len}\n", encoding="utf-8")

    rng = np.random.default_rng(808)
    summits = [20_000, 40_000, 60_000, 80_000, 100_000, 120_000, 140_000]
    se_bams = []
    for rep in range(3):
        reads = []
        for pos in range(0, chrom_len - 250, 200):
            for _ in range(int(rng.poisson(1.5))):
                p = pos + int(rng.integers(0, 140))
                reads.append((p, False, 60, None))
                reads.append((p + 150, True, 60, None))
        for center in summits:
            for _ in range(350):
                c = int(center + rng.normal(0.0, 90.0))
                reads.append((c - 100, False, 60, None))
                reads.append((c + 50, True, 60, None))
        bam_path = tmp_path / f"se_{rep}.bam"
        _write_single_end_bam(bam_path, chrom_sizes, {"chr1": reads})
        se_bams.append(str(bam_path))

    # inferFragmentLength=True infers ~200 bp and recovers planted peaks
    infer_cfg = resolveConfig(
        {
            "genomeParams": {
                "chromSizesFile": str(sizes_file),
                "useBlacklist": False,
                "excludeForNorm": [],
            },
            "inputParams": {"bamFiles": se_bams},
            "countingParams": {
                "intervalSizeBP": 100,
                "normMethod": "RPGC",
                "bamInputMode": "reads",
                "inferFragmentLength": True,
            },
            "peakParams": {
                "peakMode": "narrow",
                "lengthScaleOptions": {"blockCount": 64},
            },
            "outputParams": {"outputFile": str(tmp_path / "se_infer.bed")},
        }
    )
    with openCcountsReader(infer_cfg) as reader:
        for sid in reader.sampleIDs:
            info = reader.getSourceInfo(sid)
            assert info["inferenceStatus"] == "inferred"
            assert 150 <= int(info["fragmentLengthBP"]) <= 250

    res_infer = run_rocco(infer_cfg)
    peaks_infer = _load_bed_records(res_infer["outputFile"])
    assert sum(any(s <= c < e for _, s, e in peaks_infer) for c in summits) >= 6

    # per-sample extendFrom5pBP list propagates distinct extensions to each BAM
    ext_cfg = resolveConfig(
        {
            "genomeParams": {
                "chromSizesFile": str(sizes_file),
                "useBlacklist": False,
                "excludeForNorm": [],
            },
            "inputParams": {"bamFiles": se_bams},
            "countingParams": {
                "intervalSizeBP": 100,
                "normMethod": "RPGC",
                "bamInputMode": "reads",
                "extendFrom5pBP": [150, 180, 220],
            },
            "outputParams": {"outputFile": str(tmp_path / "se_ext.bed")},
        }
    )
    specs = buildSourceSpecs(ext_cfg)
    assert [spec.countOptions.extendFrom5pBP for spec in specs] == [150, 180, 220]


@pytest.mark.correctness
def test_single_cell_external_metadata_allowlist_groupmap_and_zero_cell_error(tmp_path):
    chrom_len = 160_000
    chrom_sizes = {"chr1": chrom_len}
    sizes_file = tmp_path / "sc.sizes"
    sizes_file.write_text(f"chr1\t{chrom_len}\n", encoding="utf-8")

    rng = np.random.default_rng(909)
    t_centers = [20_000, 40_000, 60_000, 100_000, 120_000, 140_000]
    b_center = 80_000
    bam_paths = []
    for rep in range(3):
        bc_t = f"BC_T_{rep}"
        bc_b = f"BC_B_{rep}"
        reads = []
        for pos in range(0, chrom_len - 200, 200):
            for _ in range(int(rng.poisson(1.0))):
                p = pos + int(rng.integers(0, 140))
                reads.append((p, False, 60, bc_t))
                reads.append((p, False, 60, bc_b))
        for center in t_centers:
            for _ in range(300):
                c = int(center + rng.normal(0.0, 100.0))
                reads.append((c - 25, False, 60, bc_t))
        for _ in range(400):
            c = int(b_center + rng.normal(0.0, 100.0))
            reads.append((c - 25, False, 60, bc_b))
        bp = tmp_path / f"sc_{rep}.bam"
        _write_single_end_bam(bp, chrom_sizes, {"chr1": reads})
        bam_paths.append(str(bp))

    meta_tsv = tmp_path / "meta.tsv"
    meta_tsv.write_text(
        "bc\tsmp\tgrp\n"
        "BC_T_0\tdonor0\tT\n"
        "BC_B_0\tdonor0\tB\n"
        "BC_T_1\tdonor1\tT\n"
        "BC_B_1\tdonor1\tB\n"
        "BC_T_2\tdonor2\tT\n"
        "BC_B_2\tdonor2\tB\n",
        encoding="utf-8",
    )
    res_meta = run_rocco(
        {
            "genomeParams": {
                "chromSizesFile": str(sizes_file),
                "useBlacklist": False,
                "excludeForNorm": [],
            },
            "inputParams": {
                "samples": [
                    {"name": "s0", "path": bam_paths[0], "metadataSample": "donor0"},
                    {"name": "s1", "path": bam_paths[1], "metadataSample": "donor1"},
                    {"name": "s2", "path": bam_paths[2], "metadataSample": "donor2"},
                ]
            },
            "countingParams": {
                "intervalSizeBP": 100,
                "normMethod": "RPGC",
                "bamInputMode": "reads",
                "extendFrom5pBP": 150,
                "cellMetadata": {
                    "path": str(meta_tsv),
                    "barcodeColumn": "bc",
                    "sampleColumn": "smp",
                    "groupColumn": "grp",
                },
                "selectGroups": ["T"],
            },
            "peakParams": {
                "peakMode": "narrow",
                "lengthScaleOptions": {"blockCount": 64},
            },
            "outputParams": {"outputFile": str(tmp_path / "sc_meta.bed")},
        }
    )
    meta_peaks = _load_bed_records(res_meta["outputFile"])
    assert sum(any(s <= c < e for _, s, e in meta_peaks) for c in t_centers) >= 5
    assert not any(s <= b_center < e for _, s, e in meta_peaks)

    # barcodeAllowListFile + barcodeGroupMapFile selection across replicates on BAM
    allow_file = tmp_path / "allow.txt"
    allow_file.write_text(
        "BC_T_0\nBC_B_0\nBC_T_1\nBC_B_1\nBC_T_2\nBC_B_2\n", encoding="utf-8"
    )
    gmap_file = tmp_path / "gmap.tsv"
    gmap_file.write_text(
        "BC_T_0\tT\nBC_B_0\tB\nBC_T_1\tT\nBC_B_1\tB\nBC_T_2\tT\nBC_B_2\tB\n",
        encoding="utf-8",
    )
    res_gmap = run_rocco(
        {
            "genomeParams": {
                "chromSizesFile": str(sizes_file),
                "useBlacklist": False,
                "excludeForNorm": [],
            },
            "inputParams": {
                "samples": [
                    {
                        "name": f"s{rep}",
                        "path": bam_paths[rep],
                        "barcodeAllowListFile": str(allow_file),
                        "barcodeGroupMapFile": str(gmap_file),
                        "selectGroups": ["T"],
                    }
                    for rep in range(3)
                ]
            },
            "countingParams": {
                "intervalSizeBP": 100,
                "normMethod": "RPGC",
                "bamInputMode": "reads",
                "extendFrom5pBP": 150,
            },
            "peakParams": {
                "lengthScaleOptions": {"blockCount": 64},
            },
            "outputParams": {"outputFile": str(tmp_path / "sc_gmap.bed")},
        }
    )
    gmap_peaks = _load_bed_records(res_gmap["outputFile"])
    assert sum(any(s <= c < e for _, s, e in gmap_peaks) for c in t_centers) >= 5
    assert not any(s <= b_center < e for _, s, e in gmap_peaks)

    # zero matched cells raises a descriptive ValueError naming the sample
    with pytest.raises(ValueError, match="matched 0 cells"):
        run_rocco(
            {
                "genomeParams": {
                    "chromSizesFile": str(sizes_file),
                    "useBlacklist": False,
                    "excludeForNorm": [],
                },
                "inputParams": {
                    "samples": [
                        {"name": "s0", "path": bam_paths[0], "metadataSample": "donor0"},
                        {"name": "s1", "path": bam_paths[1], "metadataSample": "donor1"},
                        {"name": "s2", "path": bam_paths[2], "metadataSample": "donor2"},
                    ]
                },
                "countingParams": {
                    "intervalSizeBP": 100,
                    "normMethod": "CPM",
                    "cellMetadata": {
                        "path": str(meta_tsv),
                        "barcodeColumn": "bc",
                        "sampleColumn": "smp",
                        "groupColumn": "grp",
                    },
                    "selectGroups": ["NO_SUCH_GROUP"],
                },
                "outputParams": {"outputFile": str(tmp_path / "zero.bed")},
            }
        )


@pytest.mark.correctness
def test_mixed_bam_and_fragments_pipeline(tmp_path):
    chrom_len = 160_000
    chrom_sizes = {"chr1": chrom_len}
    sizes_file = tmp_path / "mixed.sizes"
    sizes_file.write_text(f"chr1\t{chrom_len}\n", encoding="utf-8")

    rng = np.random.default_rng(1010)
    centers = [20_000, 45_000, 70_000, 95_000, 120_000, 140_000]
    bam_frags = [[], []]
    frag_recs = []
    for pos in range(0, chrom_len - 200, 200):
        for rIdx in range(2):
            for _ in range(int(rng.poisson(1.5))):
                p = pos + int(rng.integers(0, 140))
                bam_frags[rIdx].append((p, 150, 60, 0))
        for _ in range(int(rng.poisson(1.5))):
            p = pos + int(rng.integers(0, 140))
            frag_recs.append(("chr1", p, p + 150, "BC1", 1))
    for center in centers:
        for rIdx in range(2):
            for _ in range(300):
                s = int(center + rng.normal(0.0, 100.0)) - 75
                bam_frags[rIdx].append((s, 150, 60, 0))
        for _ in range(300):
            s = int(center + rng.normal(0.0, 100.0)) - 75
            frag_recs.append(("chr1", max(0, s), max(150, s + 150), "BC1", 3))

    bam_path0 = tmp_path / "m_bam0.bam"
    bam_path1 = tmp_path / "m_bam1.bam"
    frag_path = tmp_path / "m_frag.fragments.bed.gz"
    _write_paired_bam(bam_path0, chrom_sizes, {"chr1": bam_frags[0]})
    _write_paired_bam(bam_path1, chrom_sizes, {"chr1": bam_frags[1]})
    _write_fragments_file(frag_path, frag_recs)

    res = run_rocco(
        {
            "genomeParams": {
                "chromSizesFile": str(sizes_file),
                "useBlacklist": False,
                "excludeForNorm": [],
            },
            "inputParams": {
                "samples": [
                    {"name": "b0", "path": str(bam_path0)},
                    {"name": "b1", "path": str(bam_path1)},
                    {"name": "f0", "path": str(frag_path)},
                ]
            },
            "countingParams": {
                "intervalSizeBP": 100,
                "normMethod": "RPGC",
                "minMappingQuality": 30,
                "fragmentsUseReadSupport": True,
            },
            "peakParams": {
                "peakMode": "narrow",
                "lengthScaleOptions": {"blockCount": 64},
            },
            "outputParams": {"outputFile": str(tmp_path / "mixed.bed")},
        }
    )
    peaks = _load_bed_records(res["outputFile"])
    assert sum(any(s <= c < e for _, s, e in peaks) for c in centers) >= 5
    # fragments sample honors read support == 3 while BAM sample stays support-free
    mixed_cfg = resolveConfig(
        {
            "genomeParams": {"chromSizesFile": str(sizes_file), "useBlacklist": False, "excludeForNorm": []},
            "inputParams": {"samples": [{"name": "b0", "path": str(bam_path0)}, {"name": "b1", "path": str(bam_path1)}, {"name": "f0", "path": str(frag_path)}]},
            "countingParams": {"intervalSizeBP": 100, "normMethod": "NONE", "minMappingQuality": 30, "fragmentsUseReadSupport": True},
            "outputParams": {"outputFile": str(tmp_path / "mixed.bed")},
        }
    )
    with openCcountsReader(mixed_cfg, chromSizes=mixed_cfg.genomeParams.chromSizes) as rdr:
        trk = readChromosomeTrack(rdr, None, "chr1", mixed_cfg.genomeParams.chromSizes, {})
        assert trk is not None
        assert float(trk["normMatrix"][2].max()) > 2.0 * float(trk["normMatrix"][0].max())


@pytest.mark.correctness
def test_dawid_skene_multi_chrom_density_calibration_and_pure_null_zero_calls(tmp_path):
    rng = np.random.default_rng(20261205)
    stepBP = 100
    nBins = 4_000
    chromLen = nBins * stepBP
    chromSizes = {
        "chrSparse": chromLen,
        "chrDense1": chromLen,
        "chrDense2": chromLen,
        "chrNull": chromLen,
    }
    sizesFile = tmp_path / "multi_chrom.sizes"
    sizesFile.write_text(
        "".join(f"{c}\t{sz}\n" for c, sz in chromSizes.items()),
        encoding="utf-8",
    )

    sparseCenters = (800, 2_000, 3_200)
    denseCenters = tuple(range(300, 3_900, 360))
    idxVec = np.arange(nBins, dtype=np.float64)
    h5Paths = []
    for rep in range(3):
        sparseVec = rng.poisson(0.6, size=nBins).astype(np.float64)
        for center in sparseCenters:
            sparseVec += 80.0 * np.exp(-0.5 * ((idxVec - center) / 4.5) ** 2)

        denseVecs = {}
        for chrom in ("chrDense1", "chrDense2"):
            vec = rng.poisson(0.6, size=nBins).astype(np.float64)
            for center in denseCenters:
                vec += 80.0 * np.exp(-0.5 * ((idxVec - center) / 4.5) ** 2)
            denseVecs[chrom] = vec

        nullVec = rng.poisson(0.6, size=nBins).astype(np.float64)
        obs = pd.DataFrame({"cellType": ["T"]}, index=[f"pb_{rep}"])
        h5Path = tmp_path / f"multi_{rep}.h5ad"
        _write_h5ad_file(
            h5Path,
            chromSizes,
            stepBP,
            {
                "chrSparse": np.rint(sparseVec)[None, :],
                "chrDense1": np.rint(denseVecs["chrDense1"])[None, :],
                "chrDense2": np.rint(denseVecs["chrDense2"])[None, :],
                "chrNull": np.rint(nullVec)[None, :],
            },
            obs,
            use_csr=False,
        )
        h5Paths.append(str(h5Path))

    cfg = resolveConfig(
        {
            "genomeParams": {
                "chromSizesFile": str(sizesFile),
                "useBlacklist": False,
                "excludeForNorm": [],
            },
            "inputParams": {
                "samples": [
                    {"name": f"r{i}", "path": p, "matrixRows": "pseudobulks"}
                    for i, p in enumerate(h5Paths)
                ]
            },
            "countingParams": {"intervalSizeBP": stepBP, "normMethod": "CPM"},
            "peakParams": {
                "gamma": 1.0,
                "lengthScaleBP": 1000,
            },
            "outputParams": {"outputFile": str(tmp_path / "multi_out.bed")},
        }
    )

    chromCache, _ = ROCCO_IMPL._build_chrom_cache(cfg)
    chromBudgets, _ = ROCCO_IMPL._resolve_budgets(chromCache, cfg)

    nullBudget = chromBudgets["chrNull"]["resolvedBudgetFraction"]
    sparseBudget = chromBudgets["chrSparse"]["resolvedBudgetFraction"]
    denseBudget1 = chromBudgets["chrDense1"]["resolvedBudgetFraction"]
    denseBudget2 = chromBudgets["chrDense2"]["resolvedBudgetFraction"]
    assert float(np.median(chromCache["chrNull"]["budgetMetadata"]["thresholdBudgets"])) == 0.0
    assert nullBudget == pytest.approx(0.0025)
    assert nullBudget < sparseBudget < denseBudget1
    assert sparseBudget < denseBudget2

    out = run_rocco(cfg)
    records = _load_bed_records(Path(out["outputFile"]))
    nullCalls = [r for r in records if r[0] == "chrNull"]
    sparseBp = sum(e - s for c, s, e in records if c == "chrSparse")
    denseBp1 = sum(e - s for c, s, e in records if c == "chrDense1")
    denseBp2 = sum(e - s for c, s, e in records if c == "chrDense2")
    assert nullCalls == []
    assert 0 < sparseBp < denseBp1
    assert sparseBp < denseBp2
    assert (
        sum(
            any(c == "chrSparse" and s <= ctr * stepBP < e for c, s, e in records)
            for ctr in sparseCenters
        )
        == len(sparseCenters)
    )
    assert (
        sum(
            any(c == "chrDense1" and s <= ctr * stepBP < e for c, s, e in records)
            for ctr in denseCenters
        )
        >= len(denseCenters) - 1
    )

    # all-zero tracks complete cleanly with zero calls
    zeroSizes = tmp_path / "zero.sizes"
    zeroSizes.write_text("chr1\t40000\n", encoding="utf-8")
    zeroH5s = []
    for rep in range(3):
        zeroH5 = tmp_path / f"zero_{rep}.h5ad"
        obs = pd.DataFrame({"cellType": ["T"]}, index=[f"z_{rep}"])
        _write_h5ad_file(
            zeroH5,
            {"chr1": 40_000},
            stepBP,
            {"chr1": np.zeros((1, 400), dtype=np.int32)},
            obs,
            use_csr=False,
        )
        zeroH5s.append(str(zeroH5))
    zeroCfg = resolveConfig(
        {
            "genomeParams": {"chromSizesFile": str(zeroSizes), "useBlacklist": False},
            "inputParams": {
                "samples": [
                    {"name": f"z{i}", "path": p, "matrixRows": "pseudobulks"}
                    for i, p in enumerate(zeroH5s)
                ]
            },
            "countingParams": {"intervalSizeBP": stepBP, "normMethod": "NONE"},
            "peakParams": {"lengthScaleBP": 1000},
            "outputParams": {"outputFile": str(tmp_path / "zero_out.bed")},
        }
    )
    zeroOut = run_rocco(zeroCfg)
    assert _load_bed_records(Path(zeroOut["outputFile"])) == []


@pytest.mark.correctness
def test_ccounts_length_scale_tracks_narrow_vs_broad_features_and_override(
    tmp_path, monkeypatch
):
    chromLen = 300_000
    sizesFile = tmp_path / "ls.sizes"
    sizesFile.write_text(f"chr1\t{chromLen}\n", encoding="utf-8")
    rng = np.random.default_rng(20261204)

    def _makeBams(prefix: str, peakSigmaBP: float) -> list[str]:
        bamPaths = []
        for rep in range(3):
            frags = []
            for pos in range(0, chromLen - 200, 200):
                for _ in range(int(rng.poisson(1.0))):
                    frags.append((pos + int(rng.integers(0, 150)), 150, 60, 0))
            for center in range(25_000, chromLen - 25_000, 30_000):
                for _ in range(360):
                    start = int(
                        np.clip(
                            center + rng.normal(0.0, peakSigmaBP) - 75.0,
                            0,
                            chromLen - 160,
                        )
                    )
                    frags.append((start, 150, 60, 0))
            bamPath = tmp_path / f"{prefix}_{rep}.bam"
            _write_paired_bam(bamPath, {"chr1": chromLen}, {"chr1": frags})
            bamPaths.append(str(bamPath))
        return bamPaths

    narrowBams = _makeBams("narrow", 140.0)
    broadBams = _makeBams("broad", 2600.0)

    def _baseConfig(bamPaths: list[str], outName: str, peakExtra: dict) -> dict:
        return {
            "genomeParams": {
                "chromSizesFile": str(sizesFile),
                "useBlacklist": False,
                "excludeForNorm": [],
            },
            "inputParams": {"bamFiles": bamPaths},
            "countingParams": {"intervalSizeBP": 100, "normMethod": "RPGC"},
            "peakParams": {"peakMode": "both", **peakExtra},
            "outputParams": {"outputFile": str(tmp_path / outName)},
        }

    narrowRes = run_rocco(
        _baseConfig(narrowBams, "narrow.bed", {"lengthScaleOptions": {"blockCount": 64}})
    )
    broadRes = run_rocco(
        _baseConfig(broadBams, "broad.bed", {"lengthScaleOptions": {"blockCount": 64}})
    )
    narrowLS = narrowRes["lengthScale"]
    broadLS = broadRes["lengthScale"]
    assert narrowLS["status"] == "estimated" and not narrowLS["usedFallback"]
    assert broadLS["status"] == "estimated" and not broadLS["usedFallback"]
    assert narrowLS["method"] == "dob"
    assert broadLS["scaleBP"] > 2.5 * narrowLS["scaleBP"]
    assert broadLS["workingSpanIntervals"] > narrowLS["workingSpanIntervals"]
    if narrowLS["CIStatus"] == "ok":
        assert narrowLS["CILowerBP"] <= narrowLS["scaleBP"] <= narrowLS["CIUpperBP"]

    # music method is forwarded through lengthScaleOptions via --set overrides
    musicCfg = resolveConfig(
        _baseConfig(narrowBams, "music.bed", {}),
        overrides=[
            "peakParams.lengthScaleOptions.method=music",
            "peakParams.lengthScaleOptions.blockCount=24",
        ],
    )
    musicRes = run_rocco(musicCfg)
    assert musicRes["lengthScale"]["method"] == "music"
    assert musicRes["lengthScale"]["status"] == "estimated"

    # explicit lengthScaleBP bypasses ccounts estimation and feeds Dawid-Skene smoothing scaleBP
    seenScales = []
    realBudgetSummary = ROCCO_IMPL.summarizeChromosomeNullScale

    def spyBudgetSummary(trackMatrix, *args, **kwargs):
        seenScales.append(float(kwargs["scaleBP"]))
        return realBudgetSummary(trackMatrix, *args, **kwargs)

    def failEstimate(*args, **kwargs):
        raise AssertionError("Reader.estimateLengthScale should not run when lengthScaleBP is set")

    monkeypatch.setattr(ROCCO_IMPL, "summarizeChromosomeNullScale", spyBudgetSummary)
    monkeypatch.setattr(ccounts.Reader, "estimateLengthScale", failEstimate)

    overrideCfg = resolveConfig(
        _baseConfig(narrowBams, "override.bed", {}),
        overrides=["peakParams.lengthScaleBP=2450"],
    )
    overrideRes = run_rocco(overrideCfg)
    overrideLS = overrideRes["lengthScale"]
    assert overrideLS["status"] == "provided"
    assert overrideLS["method"] == "provided"
    assert overrideLS["scaleBP"] == pytest.approx(2450.0)
    assert overrideLS["workingSpanIntervals"] == 25
    assert seenScales == [2450.0]

    # reject invalid lengthScaleBP values and unknown lengthScaleOptions fields
    for badVal in (0, -500, True, "wide"):
        with pytest.raises(ValueError):
            resolveConfig(_baseConfig(narrowBams, "bad_ls.bed", {"lengthScaleBP": badVal}))
    with pytest.raises(ValueError):
        resolveConfig(
            _baseConfig(narrowBams, "bad_opt.bed", {"lengthScaleOptions": {"unknownOpt": 1}})
        )


@pytest.mark.correctness
def test_ccounts_length_scale_h5ad_bin_guard_and_hg38_targeted_bam(tmp_path):
    # h5ad inputs ignore incompatible binSizeBP overrides and keep the reader grid width
    chromLen = 120_000
    stepBP = 100
    nBins = chromLen // stepBP
    sizesFile = tmp_path / "h5_ls.sizes"
    sizesFile.write_text(f"chr1\t{chromLen}\nchr2\t{chromLen}\n", encoding="utf-8")

    rng = np.random.default_rng(7070)
    idxVec = np.arange(nBins, dtype=np.float64)
    h5Samples = []
    for rep in range(3):
        mat = rng.poisson(0.3, size=(4, nBins)).astype(np.int32)
        for center in (200, 450, 750, 1000):
            bumpVec = np.rint(50.0 * np.exp(-0.5 * ((idxVec - center) / 3.5) ** 2)).astype(
                np.int32
            )
            mat += bumpVec[None, :]
        h5Path = tmp_path / f"cells_{rep}.h5ad"
        _write_h5ad_file(
            h5Path,
            {"chr1": chromLen, "chr2": chromLen},
            stepBP,
            {"chr1": mat},
            pd.DataFrame(index=[f"cell_{rep}_{i}" for i in range(4)]),
        )
        h5Samples.append({"name": f"s{rep}", "path": str(h5Path)})

    h5Cfg = resolveConfig(
        {
            "genomeParams": {"chromSizesFile": str(sizesFile), "useBlacklist": False},
            "inputParams": {"samples": h5Samples},
            "countingParams": {"intervalSizeBP": stepBP, "normMethod": "CPM"},
            "peakParams": {
                "lengthScaleOptions": {"binSizeBP": 250, "blockCount": 32},
            },
            "outputParams": {"outputFile": str(tmp_path / "h5_ls.bed")},
        }
    )
    h5Res = run_rocco(h5Cfg)
    assert h5Res["lengthScale"]["status"] == "estimated"
    assert not h5Res["lengthScale"]["usedFallback"]
    assert h5Res["lengthScale"]["binSizeBP"] == stepBP
    assert h5Res["lengthScale"]["scaleBP"] > 0.0

    # targeted hg38 chr21-only BAM estimates length scale without touching absent contigs
    chr21Len = int(ccounts.assemblyChromosomeSizes["hg38"]["chr21"])
    blStart, blEnd = ccounts.assemblyBlacklistRanges["hg38"]["chr21"][0]
    regionStart = max(0, (blStart - 100_000) // 100 * 100)
    regionEnd = min(chr21Len, (blEnd + 400_000) // 100 * 100)
    peakCenter = ((blEnd + 150_000) // 100) * 100
    bamPaths = []
    for rep in range(3):
        frags = []
        for pos in range(regionStart, regionEnd - 200, 200):
            for _ in range(int(rng.poisson(2.0))):
                frags.append((pos + int(rng.integers(0, 150)), 150, 60, 0))
        for _ in range(240):
            frags.append((int(peakCenter + rng.normal(0.0, 140.0)) - 75, 150, 60, 0))
        bamPath = tmp_path / f"chr21_only_{rep}.bam"
        _write_paired_bam(bamPath, {"chr21": chr21Len}, {"chr21": frags})
        bamPaths.append(str(bamPath))

    hg38Cfg = resolveConfig(
        {
            "genomeParams": {
                "name": "hg38",
                "chromosomes": ["chr21"],
                "effectiveGenomeSizeBP": regionEnd - regionStart,
            },
            "inputParams": {"bamFiles": bamPaths},
            "countingParams": {"intervalSizeBP": 100, "normMethod": "RPGC"},
            "peakParams": {"lengthScaleOptions": {"blockCount": 48}},
            "outputParams": {"outputFile": str(tmp_path / "hg38_ls.bed")},
        }
    )
    hg38Res = run_rocco(hg38Cfg)
    assert hg38Res["lengthScale"]["status"] == "estimated"
    assert not hg38Res["lengthScale"]["usedFallback"]
    assert hg38Res["lengthScale"]["scaleBP"] > 0.0
    assert hg38Res["lengthScale"]["workingSpanIntervals"] >= 1


@pytest.mark.correctness
def test_cython_subsampled_pass2_and_folded_blocks_parity():
    rng = np.random.default_rng(202612061)

    # exact parity between subsampled pass 2 and full pass 2 whenever nValid <= maxSubsample (stride == 1)
    for applyLog, sparse in ((True, False), (True, True), (False, False)):
        n = 16_000
        if applyLog and not sparse:
            mat = rng.poisson(2.0, size=(4, n)).astype(np.float64) + rng.uniform(0.0, 0.25, size=(4, n))
            for start in range(200, n - 200, 500):
                mat[:, start : start + 25] += rng.poisson(14.0, size=(4, 25))
        elif applyLog and sparse:
            mat = np.zeros((4, n), dtype=np.float64)
            for rep in range(4):
                nz = rng.random(n) < 0.14
                mat[rep, nz] = rng.exponential(1.2, size=int(np.count_nonzero(nz)))
            for start in range(300, n - 300, 600):
                mat[:, start : start + 20] += rng.gamma(4.0, 2.5, size=(4, 20))
        else:
            mat = rng.normal(-0.4, 0.5, size=(4, n))
            for start in range(200, n - 200, 500):
                mat[:, start : start + 25] += 3.8

        exactBud, exactMeta = estimateDawidSkeneBudget(
            mat,
            stepBP=50,
            scaleBP=2500.0,
            applyLog2p1=applyLog,
            returnDetails=True,
        )
        summ = summarizeChromosomeNullScale(
            mat,
            stepBP=50,
            scaleBP=2500.0,
            applyLog2p1=applyLog,
            maxSubsample=200_000,
        )
        fin = finalizeChromosomeBudgets({"chr1": summ})["chr1"]
        assert fin["ebModerationApplied"] is False
        assert fin["budgetFraction"] == pytest.approx(exactBud, abs=1.0e-6)
        assert fin["thresholdBudgets"] == pytest.approx(exactMeta["thresholdBudgets"], abs=1.0e-6)
        assert fin["replicateNullSds"] == pytest.approx(exactMeta["replicateNullSds"], rel=1.0e-12)

    # strided subsampling (stride > 1) stays close to full-resolution pass 2
    nLong = 80_000
    longMat = rng.poisson(2.0, size=(4, nLong)).astype(np.float64) + rng.uniform(0.0, 0.2, size=(4, nLong))
    for start in range(200, nLong - 200, 500):
        longMat[:, start : start + 25] += rng.poisson(15.0, size=(4, 25))
    exactLong = estimateDawidSkeneBudget(longMat, stepBP=50, scaleBP=2000.0)
    summLong = summarizeChromosomeNullScale(
        longMat,
        stepBP=50,
        scaleBP=2000.0,
        maxSubsample=10_000,
    )
    assert summLong["smoothedSubMat"].dtype == np.float32
    assert summLong["smoothedSubMat"].shape[0] == 4
    assert 9_000 <= summLong["smoothedSubMat"].shape[1] <= 12_000
    subLong = finalizeChromosomeBudgets({"chr1": summLong})["chr1"]["budgetFraction"]
    assert abs(subLong - exactLong) < 0.008

    # folded 8-block SE separates uniform from block-heterogeneous background noise
    nBlk = 32_000
    unifMat = rng.normal(0.0, 1.0, size=(4, nBlk))
    hetMat = np.empty((4, nBlk), dtype=np.float64)
    blockLen = nBlk // 8
    for b in range(8):
        sd = 0.55 if (b % 2 == 0) else 2.1
        hetMat[:, b * blockLen : (b + 1) * blockLen] = rng.normal(0.0, sd, size=(4, blockLen))
    unifSumm = summarizeChromosomeNullScale(unifMat, stepBP=50, scaleBP=1500.0, applyLog2p1=False)
    hetSumm = summarizeChromosomeNullScale(hetMat, stepBP=50, scaleBP=1500.0, applyLog2p1=False)
    unifBlkSe = float(np.sqrt(np.mean(unifSumm["blockSeVec"] ** 2)))
    hetBlkSe = float(np.sqrt(np.mean(hetSumm["blockSeVec"] ** 2)))
    assert unifBlkSe < 0.03
    assert hetBlkSe > 0.15
    assert hetBlkSe > 5.0 * unifBlkSe

    # direct Cython validation guards on fitDawidSkeneFromSubsampledC and nBlocks
    goodSubMat = np.zeros((3, 64), dtype=np.float32)
    goodThreshMat = np.ones((2, 3), dtype=np.float64)
    for badArgs in (
        (np.zeros((2, 64), dtype=np.float32), np.ones((2, 2)), 64, 64, 2, 1, 1),
        (goodSubMat, np.ones((2, 2)), 64, 64, 3, 1, 1),
        (goodSubMat, goodThreshMat, 0, 0, 3, 1, 1),
        (goodSubMat, goodThreshMat, 64, 70, 3, 1, 1),
        (goodSubMat, goodThreshMat, 64, 64, 2, 1, 1),
        (np.array([[np.nan] * 64, [0.0] * 64, [0.0] * 64], dtype=np.float32), goodThreshMat, 64, 64, 3, 1, 1),
    ):
        with pytest.raises(ValueError):
            ROCCO_INFERENCE._budget.fitDawidSkeneFromSubsampledC(*badArgs)
    with pytest.raises(ValueError):
        ROCCO_INFERENCE._budget.summarizeDawidSkeneNullC(
            np.ones((3, 100)), None, np.arange(3, dtype=np.int64), 50, 2000.0, 1, 20000, nBlocks=-1
        )
    with pytest.raises(ValueError):
        summarizeChromosomeNullScale(np.ones((3, 100)), nBlocks=1)
    with pytest.raises(ValueError):
        summarizeChromosomeNullScale(np.ones((3, 100)), maxSubsample=512)


@pytest.mark.correctness
def test_heavy_tail_quadrature_matches_numerical_integration_across_regimes():
    from scipy import integrate, stats

    cases = (
        (0.08, 0.04, 0.05),
        (0.0, 0.05, 1.0e-4),
        (0.02, 0.05, 1.0e-4),
        (0.50, 0.02, 1.0e-4),
        (0.40, 0.03, 0.02),
        (0.10, 0.002, 0.50),
        (1.50, 0.01, 0.005),
    )
    for dVal, seVal, tau in cases:
        est = ROCCO_INFERENCE._studentTPriorPosteriorMean(dVal, seVal, tau, priorDf=1.0)
        pts = sorted(
            {
                -1.0e5 * tau,
                -50.0 * tau,
                0.0,
                50.0 * tau,
                1.0e5 * tau,
                dVal - 12.0 * seVal,
                dVal,
                dVal + 12.0 * seVal,
            }
        )
        den = sum(
            integrate.quad(
                lambda x: stats.norm.pdf(dVal, x, seVal) * stats.t.pdf(x, 1.0, 0.0, tau),
                a,
                b,
                limit=200,
            )[0]
            for a, b in zip(pts[:-1], pts[1:])
        )
        num = sum(
            integrate.quad(
                lambda x: x * stats.norm.pdf(dVal, x, seVal) * stats.t.pdf(x, 1.0, 0.0, tau),
                a,
                b,
                limit=200,
            )[0]
            for a, b in zip(pts[:-1], pts[1:])
        )
        exact = num / den
        assert est == pytest.approx(exact, abs=1.0e-5)

    # null zero-shift vector drives tau to grid floor while high-dispersion vector recovers large tau
    tauNull = ROCCO_INFERENCE._fitHeavyTailPriorScale(
        np.zeros(12, dtype=np.float64), np.full(12, 0.05, dtype=np.float64), priorDf=1.0
    )
    tauSpread = ROCCO_INFERENCE._fitHeavyTailPriorScale(
        np.linspace(-0.35, 0.35, 12, dtype=np.float64),
        np.full(12, 0.01, dtype=np.float64),
        priorDf=1.0,
    )
    assert tauNull <= 1.0e-3
    assert 0.12 <= tauSpread <= 0.40


@pytest.mark.correctness
def test_heavy_tail_eb_null_scale_moderation_shrinkage_outliers_and_invariance():
    import warnings

    rng = np.random.default_rng(202612062)
    nBins = 24_000
    summaries = {}
    for i in range(8):
        mat = rng.normal(0.0, 1.0, size=(4, nBins))
        for start in range(200, nBins - 200, 600):
            mat[:, start : start + 24] += 5.5
        summaries[f"chrBase{i}"] = summarizeChromosomeNullScale(
            mat, stepBP=50, scaleBP=1500.0, applyLog2p1=False
        )

    # noisy single-replicate scale inflation produces large repSE and shrinks strongly toward genome-wide baseline
    noisyMat = rng.normal(0.0, 1.0, size=(4, nBins))
    noisyMat[0] *= 3.5
    for start in range(200, nBins - 200, 600):
        noisyMat[:, start : start + 24] += 5.5
    summaries["chrNoisyRep"] = summarizeChromosomeNullScale(
        noisyMat, stepBP=50, scaleBP=1500.0, applyLog2p1=False
    )

    # consistent whole-chromosome background shift across all replicates and blocks has tiny combSE and survives Cauchy prior
    shiftMat = rng.normal(0.0, 1.85, size=(4, nBins))
    for start in range(200, nBins - 200, 600):
        shiftMat[:, start : start + 24] += 10.0
    summaries["chrRealShift"] = summarizeChromosomeNullScale(
        shiftMat, stepBP=50, scaleBP=1500.0, applyLog2p1=False
    )

    ebFit = moderateChromosomeNullScales(summaries)
    assert ebFit["moderationApplied"] is True
    noisyRes = ebFit["perChrom"]["chrNoisyRep"]
    shiftRes = ebFit["perChrom"]["chrRealShift"]
    assert noisyRes["repSE"] > 0.15
    assert abs(noisyRes["dHat"]) < 0.35 * abs(noisyRes["dBar"])
    assert shiftRes["combSE"] < 0.04
    assert shiftRes["dBar"] > 0.50
    assert shiftRes["dHat"] > 0.80 * shiftRes["dBar"]

    baseBudgets = finalizeChromosomeBudgets(summaries)

    # degenerate zero, constant, and tiny-valid contigs stay zero and leave active chromosomes bit-for-bit identical
    withDeg = dict(summaries)
    withDeg["chrZero"] = summarizeChromosomeNullScale(
        np.zeros((4, 8000)), stepBP=50, scaleBP=1500.0, applyLog2p1=False
    )
    withDeg["chrConst"] = summarizeChromosomeNullScale(
        np.full((4, 8000), 2.5), stepBP=50, scaleBP=1500.0, applyLog2p1=False
    )
    tinyMask = np.zeros(200, dtype=bool)
    tinyMask[:8] = True
    withDeg["chrTiny"] = summarizeChromosomeNullScale(
        np.ones((4, 200)), stepBP=50, scaleBP=1500.0, validMask=tinyMask, applyLog2p1=False
    )
    degBudgets = finalizeChromosomeBudgets(withDeg)
    for chrom in summaries:
        assert degBudgets[chrom]["budgetFraction"] == baseBudgets[chrom]["budgetFraction"]
        assert degBudgets[chrom]["ebNullScaleTau"] == baseBudgets[chrom]["ebNullScaleTau"]
        assert degBudgets[chrom]["replicateNullSds"] == baseBudgets[chrom]["replicateNullSds"]
    for degChrom in ("chrZero", "chrConst", "chrTiny"):
        assert degBudgets[degChrom]["budgetFraction"] == 0.0

    # heterogeneous dead replicates plus a globally dead replicate emit no nanmedian RuntimeWarning
    deadSummaries = {}
    for i, chrom in enumerate(("chrA", "chrB", "chrC", "chrD")):
        mat = rng.poisson(1.5, size=(5, 20_000)).astype(np.float64) + rng.uniform(0.0, 0.2, size=(5, 20_000))
        for start in range(200, 19_500, 500 + 150 * i):
            mat[:, start : start + 25] += rng.poisson(14.0, size=(5, 25))
        deadVec = np.zeros(5, dtype=bool)
        # rep 4 is dead on every chromosome while rep 0 is dead only on chrA
        mat[4, :] = 0.0
        deadVec[4] = True
        if i == 0:
            mat[0, :] = 0.0
            deadVec[0] = True
        deadSummaries[chrom] = summarizeChromosomeNullScale(
            mat, stepBP=50, scaleBP=2000.0, deadReplicates=deadVec
        )
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        deadOut = finalizeChromosomeBudgets(deadSummaries)
    runtimeWarns = [w for w in caught if issubclass(w.category, RuntimeWarning)]
    assert runtimeWarns == []
    assert deadOut["chrA"]["numActiveReplicates"] == 3
    assert deadOut["chrB"]["numActiveReplicates"] == 4
    assert deadOut["chrA"]["budgetFraction"] > deadOut["chrD"]["budgetFraction"]

    for badDf in (0.0, -1.0, np.nan, True):
        with pytest.raises(ValueError):
            moderateChromosomeNullScales(summaries, priorDf=badDf)
        with pytest.raises(ValueError):
            finalizeChromosomeBudgets(summaries, priorDf=badDf)


@pytest.mark.correctness
def test_run_rocco_multi_chrom_eb_budget_and_low_memory(tmp_path):
    rng = np.random.default_rng(202612063)
    chromSizes = {
        "chrLow": 120_000,
        "chrMid": 120_000,
        "chrHigh": 120_000,
        "chrEmpty": 120_000,
    }
    sizesFile = tmp_path / "eb_multi.sizes"
    sizesFile.write_text(
        "".join(f"{c}\t{sz}\n" for c, sz in chromSizes.items()),
        encoding="utf-8",
    )

    centersByChrom = {
        "chrLow": (35_000, 85_000),
        "chrMid": (20_000, 45_000, 70_000, 95_000),
        "chrHigh": (15_000, 30_000, 45_000, 60_000, 75_000, 90_000, 105_000),
        "chrEmpty": (),
    }
    bamPaths = []
    for rep in range(3):
        fragsByChrom = {}
        for chrom, centers in centersByChrom.items():
            if chrom == "chrEmpty":
                fragsByChrom[chrom] = []
                continue
            frags = []
            for pos in range(0, 119_800, 200):
                for _ in range(int(rng.poisson(1.4))):
                    frags.append((pos + int(rng.integers(0, 140)), 150, 60, 0))
            for center in centers:
                for _ in range(320):
                    frags.append((int(center + rng.normal(0.0, 120.0)) - 75, 150, 60, 0))
            fragsByChrom[chrom] = frags
        bp = tmp_path / f"eb_{rep}.bam"
        _write_paired_bam(bp, chromSizes, fragsByChrom)
        bamPaths.append(str(bp))

    budgetsByMem = {}
    callsByMem = {}
    for lowMem in (False, True):
        cfg = resolveConfig(
            {
                "genomeParams": {
                    "chromSizesFile": str(sizesFile),
                    "useBlacklist": False,
                    "excludeForNorm": [],
                },
                "inputParams": {"bamFiles": bamPaths},
                "countingParams": {
                    "intervalSizeBP": 100,
                    "normMethod": "RPGC",
                    "lowMemory": lowMem,
                },
                "peakParams": {"lengthScaleBP": 1000},
                "outputParams": {"outputFile": str(tmp_path / f"eb_out_{lowMem}.bed")},
            }
        )
        chromCache, _ = ROCCO_IMPL._build_chrom_cache(cfg)
        chromBudgets, _ = ROCCO_IMPL._resolve_budgets(chromCache, cfg)
        budgetsByMem[lowMem] = chromBudgets
        res = run_rocco(cfg)
        callsByMem[lowMem] = _load_bed_records(Path(res["outputFile"]))

    for lowMem, cb in budgetsByMem.items():
        assert "chrEmpty" not in cb or cb["chrEmpty"]["budgetFraction"] == 0.0
        for chrom in ("chrLow", "chrMid", "chrHigh"):
            bm = cb[chrom]
            assert bm["ebModerationApplied"] is True
            assert np.isfinite(bm["ebNullScaleTau"]) and bm["ebNullScaleTau"] >= 0.0
            assert np.isfinite(bm["ebBlockSe"]) and np.isfinite(bm["ebCombinedSe"])
            assert len(bm["rawReplicateNullSds"]) == 3
        assert (
            cb["chrLow"]["budgetFraction"]
            < cb["chrMid"]["budgetFraction"]
            < cb["chrHigh"]["budgetFraction"]
        )

    for chrom in ("chrLow", "chrMid", "chrHigh"):
        assert budgetsByMem[True][chrom]["budgetFraction"] == pytest.approx(
            budgetsByMem[False][chrom]["budgetFraction"],
            abs=1.0e-3,
        )
    assert len(callsByMem[True]) == len(callsByMem[False]) and len(callsByMem[False]) >= 10


def _make_control_bams(tmp_path: Path, seed: int, includeMedium: bool = False):
    chromSizes = {"chr1": 80_000}
    sizesPath = tmp_path / f"ctrl_{seed}.sizes"
    sizesPath.write_text("chr1\t80000\n", encoding="utf-8")
    rng = np.random.default_rng(seed)
    tBams, cBams = [], []
    # rep0 treatment deeper than ctrl0 and rep1 ctrl deeper than treat1 to test fixControl
    for idx, (nT, nC) in enumerate(((2600, 1400), (1400, 2600), (2000, 2000))):
        tParts = [rng.integers(500, 79_000, size=nT), rng.integers(20_000, 21_200, size=int(nT * 0.25)), rng.integers(55_000, 56_200, size=int(nT * 0.32))]
        if includeMedium:
            tParts.append(rng.integers(38_000, 39_200, size=int(nT * 0.14)))
        cParts = [rng.integers(500, 79_000, size=nC), rng.integers(20_000, 21_200, size=int(nC * 0.25))]
        tp, cp = tmp_path / f"t_{seed}_{idx}.bam", tmp_path / f"c_{seed}_{idx}.bam"
        _write_paired_bam(tp, chromSizes, {"chr1": [(int(p), 150, 40, 0) for p in np.concatenate(tParts)]})
        _write_paired_bam(cp, chromSizes, {"chr1": [(int(p), 150, 40, 0) for p in np.concatenate(cParts)]})
        tBams.append(str(tp))
        cBams.append(str(cp))
    return sizesPath, tBams, cBams


@pytest.mark.correctness
def test_w5_control_inputs_normalization_and_artifact_suppression(tmp_path, monkeypatch):
    sizesPath, tBams, cBams = _make_control_bams(tmp_path, 202612075)
    baseCfg = {
        "genomeParams": {"chromSizesFile": str(sizesPath), "useBlacklist": False, "excludeForNorm": []},
        "inputParams": {"bamFiles": tBams},
        "countingParams": {"intervalSizeBP": 100, "normMethod": "RPGC", "threads": 1},
        "peakParams": {"lengthScaleBP": 1200, "peakMode": None, "budget": 0.04},
        "outputParams": {"outputFile": str(tmp_path / "no_ctrl.bed"), "writeSensitivity": False},
    }
    # reject invalid control count, verify broadcast opens 4 specs, and verify extendFrom5pBP mapping
    with pytest.raises(ValueError, match="control sources"):
        resolveConfig({**baseCfg, "inputParams": {"bamFiles": tBams, "bamFilesControl": cBams[:2]}})
    bcastCfg = resolveConfig({
        **baseCfg, "inputParams": {"bamFiles": tBams, "bamFilesControl": [cBams[0]]},
        "countingParams": {**baseCfg["countingParams"], "bamInputMode": "reads", "extendFrom5pBP": [180, 190, 200]},
    })
    assert len(bcastCfg.inputParams.controlSamples) == 3 and len(bcastCfg.inputParams.uniqueControlSamples) == 1 and len(buildSourceSpecs(bcastCfg)) == 4
    roleCfg = resolveConfig({
        **baseCfg,
        "inputParams": {"samples": [{"path": p, "role": "treatment"} for p in tBams] + [{"path": p, "role": "control"} for p in cBams]},
        "countingParams": {**baseCfg["countingParams"], "bamInputMode": "reads", "extendFrom5pBP": [180] * 6},
    })
    assert len(buildSourceSpecs(roleCfg)) == 6
    with pytest.raises(ValueError, match="extendFrom5pBP"):
        resolveConfig({**baseCfg, "inputParams": {"bamFiles": tBams, "bamFilesControl": cBams}, "countingParams": {**baseCfg["countingParams"], "bamInputMode": "reads", "extendFrom5pBP": [180, 190]}})

    # verify all normMethods with controls and fixControl semantics
    for method in ("RPGC", "CPM", "RPKM", "SF", "NONE"):
        for fixCtrl in (False, True):
            mCfg = resolveConfig({
                **baseCfg, "inputParams": {"bamFiles": tBams, "bamFilesControl": cBams},
                "countingParams": {"intervalSizeBP": 100, "normMethod": method, "fixControl": fixCtrl, "pseudocount": 1.5, "threads": 1},
            })
            with openCcountsReader(mCfg, chromSizes=mCfg.genomeParams.chromSizes) as rdr:
                pNorm, pMeta = buildNormalization(rdr, mCfg, mCfg.genomeParams.chromSizes, {})
                assert pMeta["controlsPresent"] is True and pNorm.pseudocount == pytest.approx(1.5)
                if method != "NONE":
                    pFactors = pMeta["pairFactors"]
                    if fixCtrl:
                        assert all(fc == pytest.approx(1.0) for _, fc in pFactors) and pFactors[0][0] < 1.0 and pFactors[1][0] == pytest.approx(1.0)
                    else:
                        assert pFactors[0][0] < 1.0 and pFactors[0][1] == pytest.approx(1.0) and pFactors[1][0] == pytest.approx(1.0) and pFactors[1][1] < 1.0
                trk = readChromosomeTrack(rdr, pNorm, "chr1", mCfg.genomeParams.chromSizes, {})
                assert trk is not None and trk["controlsApplied"] is True and trk["normMatrix"].shape[0] == 3 and float(np.min(trk["normMatrix"])) < 0.0

    # length-scale estimation uses treatment IDs only while controls suppress shared artifact peaks
    seenLSIds: list[tuple[str, ...]] = []
    realLS = ccounts.Reader.estimateLengthScale

    def _spyLS(self, *args, **kwargs):
        if kwargs.get("sampleIDs") is not None:
            seenLSIds.append(tuple(kwargs["sampleIDs"]))
        return realLS(self, *args, **kwargs)

    monkeypatch.setattr(ccounts.Reader, "estimateLengthScale", _spyLS)
    resNoCtrl = run_rocco(baseCfg)
    resCtrl = run_rocco({**baseCfg, "inputParams": {"bamFiles": tBams, "bamFilesControl": cBams}, "peakParams": {"lengthScaleBP": None, "peakMode": None, "budget": 0.04}, "outputParams": {"outputFile": str(tmp_path / "with_ctrl.bed"), "writeSensitivity": False}})
    resBcast = run_rocco({**baseCfg, "inputParams": {"bamFiles": tBams, "bamFilesControl": [cBams[0]]}, "outputParams": {"outputFile": str(tmp_path / "bcast_ctrl.bed"), "writeSensitivity": False}})
    assert seenLSIds and all(len(ids) == 3 and all("c_" not in s for s in ids) for ids in seenLSIds)
    _ov = lambda p, lo, hi: any(int(ln.split("\t")[1]) < hi and int(ln.split("\t")[2]) > lo for ln in Path(p).read_text(encoding="utf-8").splitlines() if ln.strip())
    assert _ov(resNoCtrl["outputFile"], 20_000, 21_500) and _ov(resNoCtrl["outputFile"], 55_000, 56_500)
    assert (not _ov(resCtrl["outputFile"], 20_000, 21_500)) and _ov(resCtrl["outputFile"], 55_000, 56_500)
    assert (not _ov(resBcast["outputFile"], 20_000, 21_500)) and _ov(resBcast["outputFile"], 55_000, 56_500)


@pytest.mark.correctness
def test_budget_mode_proportional_and_flat(tmp_path, monkeypatch):
    # flat mode applies explicit budget * scaleChromBudgets uniformly across all chromosomes
    chromCache = {
        c: {
            "budgetMetadata": {
                "budgetFraction": rawBud,
                "validFraction": valFrac,
                "numLoci": 1000,
                "numValidLoci": int(round(1000 * valFrac)),
            }
        }
        for c, (rawBud, valFrac) in {
            "chrZero": (0.0, 0.8),
            "chrLow": (0.02, 0.75),
            "chrHigh": (0.12, 1.0),
            "chrUnmap": (0.05, 0.0),
        }.items()
    }
    flatBuds, flatMeta = ROCCO_IMPL._resolve_budgets(
        chromCache,
        {"budget": 0.05, "budgetMode": "flat", "scaleChromBudgets": 1.2, "selectionPenalty": None},
    )
    assert flatMeta["budgetMode"] == "flat"
    assert flatMeta["uniformExplicitBudget"] is True
    assert flatMeta["budgetRescale"] == pytest.approx(1.0)
    assert flatMeta["genomeWideMappableBudgetFraction"] == pytest.approx(0.06)
    for chrom, valFrac in (("chrZero", 0.8), ("chrLow", 0.75), ("chrHigh", 1.0), ("chrUnmap", 0.0)):
        assert flatBuds[chrom]["resolvedMappableBudgetFraction"] == pytest.approx(0.06)
        assert flatBuds[chrom]["resolvedBudgetFraction"] == pytest.approx(0.06 * valFrac)

    propBuds, propMeta = ROCCO_IMPL._resolve_budgets(
        chromCache,
        {"budget": 0.05, "budgetMode": "proportional", "scaleChromBudgets": 1.0, "selectionPenalty": None},
    )
    assert propMeta["budgetMode"] == "proportional"
    assert propMeta["uniformExplicitBudget"] is False
    assert propBuds["chrZero"]["resolvedMappableBudgetFraction"] == 0.0
    assert propBuds["chrHigh"]["resolvedMappableBudgetFraction"] > propBuds["chrLow"]["resolvedMappableBudgetFraction"]

    # config validation rejects flat mode without explicit budget and unknown mode values
    sizesPath, tBams, _ = _make_control_bams(tmp_path, 20261209)
    baseCfg = {
        "genomeParams": {"chromSizesFile": str(sizesPath), "useBlacklist": False, "excludeForNorm": []},
        "inputParams": {"bamFiles": tBams},
        "countingParams": {"intervalSizeBP": 100, "normMethod": "RPGC", "threads": 1},
        "peakParams": {"lengthScaleBP": 1200, "peakMode": None},
        "outputParams": {"outputFile": str(tmp_path / "bm.bed"), "writeSensitivity": False},
    }
    with pytest.raises(ValueError, match="budgetMode"):
        resolveConfig({**baseCfg, "peakParams": {**baseCfg["peakParams"], "budgetMode": "flat"}})
    with pytest.raises(ValueError, match="budgetMode"):
        resolveConfig({**baseCfg, "peakParams": {**baseCfg["peakParams"], "budget": 0.05, "budgetMode": "equal"}})

    # verify --set override parses case-insensitive flat mode together with explicit budget
    parsedCfg = resolveConfig(
        baseCfg,
        overrides=["peakParams.budget=0.05", "peakParams.budgetMode=FLAT"],
    )
    assert parsedCfg.peakParams.budget == pytest.approx(0.05)
    assert parsedCfg.peakParams.budgetMode == "flat"

    # end-to-end 2-chromosome run applies identical flat mappable budget on peak-rich vs peak-poor contigs
    twoChromSizes = {"chrRich": 80_000, "chrPoor": 80_000}
    twoSizesFile = tmp_path / "two_chrom.sizes"
    twoSizesFile.write_text("chrRich\t80000\nchrPoor\t80000\n", encoding="utf-8")
    rng = np.random.default_rng(202612091)
    twoBams = []
    for rep in range(3):
        fragsByC = {"chrRich": [], "chrPoor": []}
        for c in ("chrRich", "chrPoor"):
            for s in rng.integers(0, 79_800, size=120):
                fragsByC[c].append((int(s), 150, 60, 0))
        # plant 8 strong peaks on chrRich and 1 peak on chrPoor
        for pStart in range(8_000, 72_000, 8_000):
            for _ in range(30):
                fragsByC["chrRich"].append((int(pStart + rng.integers(0, 400)), 150, 60, 0))
        for _ in range(30):
            fragsByC["chrPoor"].append((int(35_000 + rng.integers(0, 400)), 150, 60, 0))
        bp = tmp_path / f"two_{rep}.bam"
        _write_paired_bam(bp, twoChromSizes, fragsByC)
        twoBams.append(str(bp))

    capturedBuds: dict[str, dict[str, float]] = {}
    origSolve = ROCCO_IMPL._solve_cached_chromosomes

    def _spySolve(chrom_cache, chrom_budgets, resolvedConfig, run_id, output_dir=None):
        mode = resolvedConfig.peakParams.budgetMode
        capturedBuds[mode] = {
            c: float(chrom_budgets[c]["resolvedMappableBudgetFraction"])
            for c in chrom_budgets
        }
        return origSolve(chrom_cache, chrom_budgets, resolvedConfig, run_id, output_dir=output_dir)

    monkeypatch.setattr(ROCCO_IMPL, "_solve_cached_chromosomes", _spySolve)

    for mode in ("proportional", "flat"):
        outBed = tmp_path / f"two_{mode}.bed"
        res = run_rocco({
            "genomeParams": {"chromSizesFile": str(twoSizesFile), "useBlacklist": False, "excludeForNorm": []},
            "inputParams": {"bamFiles": twoBams},
            "countingParams": {"intervalSizeBP": 100, "normMethod": "RPGC", "threads": 1},
            "peakParams": {"lengthScaleBP": 1200, "budget": 0.05, "budgetMode": mode, "peakMode": None},
            "outputParams": {"outputFile": str(outBed), "writeSensitivity": mode == "flat"},
        })
        if mode == "flat":
            sensLines = Path(res["sensitivityFile"]).read_text(encoding="utf-8").splitlines()
            assert len(sensLines) > 5
            gwRows = [ln.split("\t") for ln in sensLines[1:] if ln.startswith("GENOME_WIDE\t")]
            assert all(float(r[5]) == pytest.approx(5.0, abs=1.0e-4) for r in gwRows)

    assert capturedBuds["proportional"]["chrRich"] > capturedBuds["proportional"]["chrPoor"]
    assert capturedBuds["flat"]["chrRich"] == pytest.approx(0.05)
    assert capturedBuds["flat"]["chrPoor"] == pytest.approx(0.05)


def _assertValidBed12GappedPeakRow(row: list[str]) -> None:
    assert len(row) == 15
    start = int(row[1])
    end = int(row[2])
    span = end - start
    assert 0 <= start < end
    assert 0 <= int(row[4]) <= 1000
    thickStart = int(row[6])
    thickEnd = int(row[7])
    assert start <= thickStart <= thickEnd <= end
    blockCount = int(row[9])
    blockSizes = [int(x) for x in row[10].split(",")]
    blockStarts = [int(x) for x in row[11].split(",")]
    assert blockCount >= 1
    assert len(blockSizes) == blockCount and len(blockStarts) == blockCount
    assert all(sz >= 1 for sz in blockSizes)
    assert blockStarts[0] == 0
    assert blockStarts[-1] + blockSizes[-1] == span
    for i in range(blockCount - 1):
        assert blockStarts[i] + blockSizes[i] <= blockStarts[i + 1]


@pytest.mark.correctness
def test_tier0_gapped_peak_bed12_anchors_and_edge_cases(tmp_path):
    scoredParent = tmp_path / "parents.narrowPeak"
    outGapped = tmp_path / "out.gappedPeak"
    # cover interior single block, flush-left, flush-right, flush-both, touching/overlapping blocks, and 1-2 bp spans
    rows = [
        ("chr8", 11059300, 11060400, "interior_single", "481", ".", "1.0496", "1.6676", "1.6537", "-1"),
        ("chr8", 1000, 2000, "flush_left", "600", ".", "1.5000", "2.0000", "1.8000", "-1"),
        ("chr8", 3000, 4000, "flush_right", "600", ".", "1.5000", "2.0000", "1.8000", "-1"),
        ("chr8", 5000, 6000, "flush_both", "600", ".", "1.5000", "2.0000", "1.8000", "-1"),
        ("chr8", 7000, 8000, "overlap_unsorted", "600", ".", "1.5000", "2.0000", "1.8000", "-1"),
        ("chr8", 9000, 9001, "span_1bp", "600", ".", "1.5000", "2.0000", "1.8000", "-1"),
        ("chr8", 9100, 9102, "span_2bp", "600", ".", "1.5000", "2.0000", "1.8000", "-1"),
        ("chr8", 9200, 9204, "touching_anchors", "600", ".", "1.5000", "2.0000", "1.8000", "-1"),
    ]
    scoredParent.write_text(
        "\n".join("\t".join(map(str, r)) for r in rows) + "\n",
        encoding="utf-8",
    )
    blockMap = {
        ("chr8", 11059300, 11060400): [(11060100, 11060300)],
        ("chr8", 1000, 2000): [(1000, 1300)],
        ("chr8", 3000, 4000): [(3700, 4000)],
        ("chr8", 5000, 6000): [(5000, 5300), (5700, 6000)],
        ("chr8", 7000, 8000): [(7500, 7700), (7200, 7550)],
        ("chr8", 9000, 9001): [(9000, 9001)],
        ("chr8", 9100, 9102): [(9101, 9102)],
        ("chr8", 9200, 9204): [(9201, 9203)],
    }

    written = ROCCO_IMPL._write_gapped_peak_file(
        str(scoredParent),
        str(outGapped),
        blockMap,
        min_peak_score=0.1,
    )
    assert written == len(rows)
    outRows = [ln.split("\t") for ln in outGapped.read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert len(outRows) == len(rows)
    for r in outRows:
        _assertValidBed12GappedPeakRow(r)

    byName = {r[3]: r for r in outRows}
    # interior single strong block gets 1 bp thin anchors at 0 and span-1 while thickStart/End track the strong core
    assert byName["interior_single"][6:8] == ["11060100", "11060300"]
    assert byName["interior_single"][9:12] == ["3", "1,200,1", "0,800,1099"]
    assert byName["flush_left"][9:12] == ["2", "300,1", "0,999"]
    assert byName["flush_right"][9:12] == ["2", "1,300", "0,700"]
    assert byName["flush_both"][9:12] == ["2", "300,300", "0,700"]
    # unsorted overlapping blocks merge into one thick core [7200, 7700) flanked by 1 bp anchors
    assert byName["overlap_unsorted"][6:8] == ["7200", "7700"]
    assert byName["overlap_unsorted"][9:12] == ["3", "1,500,1", "0,200,999"]
    assert byName["span_1bp"][9:12] == ["1", "1", "0"]
    assert byName["span_2bp"][6:8] == ["9101", "9102"]
    assert byName["span_2bp"][9:12] == ["2", "1,1", "0,1"]
    assert byName["touching_anchors"][6:8] == ["9201", "9203"]
    assert byName["touching_anchors"][9:12] == ["3", "1,2,1", "0,1,3"]


@pytest.mark.correctness
def test_tier0_gls_prior_df_shrinkage_ceiling_guards_small_se():
    rng = np.random.default_rng(202612081)
    n = 12_000
    # extreme heavy-tailed locus variance where unconstrained varTheta / varR exceeds unity
    thetaVec = np.exp(rng.normal(0.0, 2.2, size=n))
    zMat = rng.normal(0.0, 0.5, size=(4, n)) * np.sqrt(thetaVec)[None, :]
    # inject an exact concordant locus (zero sample dispersion across replicates)
    zMat[:, 100] = 2.0

    _, detDefault = ROCCO_INFERENCE._score_centered_wls_matrix(zMat, prior_df=10.0)
    wMax4 = 3.0 / (3.0 + 10.0)
    assert float(np.max(detDefault["shrinkage_weights"])) <= wMax4 + 1e-12
    assert float(np.max(detDefault["shrinkage_weights"])) == pytest.approx(wMax4, abs=1e-6)
    # concordant locus SE shrinks less under larger prior_df=10 than under prior_df=1
    _, detSmallDf = ROCCO_INFERENCE._score_centered_wls_matrix(zMat, prior_df=1.0)
    wMaxSmall = 3.0 / (3.0 + 1.0)
    assert float(np.max(detSmallDf["shrinkage_weights"])) <= wMaxSmall + 1e-12
    assert float(np.max(detSmallDf["shrinkage_weights"])) == pytest.approx(wMaxSmall, abs=1e-6)
    assert float(detDefault["standard_error"][100]) > float(detSmallDf["standard_error"][100])
    assert float(detDefault["standard_error"][100]) > 0.0


@pytest.mark.correctness
def test_student_t_probit_math_precision_and_limits():
    import math
    from scipy import special as sp_special, stats
    from rocco import _gls

    # verify pure-Cython Student-t probit-z matches SciPy across df and z regimes
    dfGrid = (1.0, 5.0, 12.0, 100.0, 1.0e4, 1.0e6, 1.0e8, float("inf"))
    zGrid = (-20.0, -5.0, -1.7, -0.5, 0.0, 0.5, 1.7, 5.0, 20.0)
    for nu in dfGrid:
        prevVal = -np.inf
        for zVal in zGrid:
            got = _gls._evalStudentTProbit(zVal, nu)
            assert math.isfinite(got)
            assert got > prevVal
            prevVal = got
            # odd symmetry around zero
            assert _gls._evalStudentTProbit(-zVal, nu) == pytest.approx(-got, abs=1e-13)
            refLogSf = float(stats.t.logsf(abs(zVal), df=nu))
            if math.isfinite(refLogSf) and refLogSf > -650.0:
                ref = (
                    math.copysign(-float(sp_special.ndtri_exp(refLogSf)), zVal)
                    if zVal != 0.0
                    else 0.0
                )
                assert got == pytest.approx(ref, rel=1e-10, abs=1e-12)

    # extreme tail values where SciPy Student-t logsf underflows or t^2 overflows float64 stay finite
    for nu in (12.0, 1.0e4, 1.0e8, 1.0e11, float("inf")):
        p100 = _gls._evalStudentTProbit(100.0, nu)
        p1000 = _gls._evalStudentTProbit(1000.0, nu)
        p1e5 = _gls._evalStudentTProbit(1.0e5, nu)
        assert math.isfinite(p100) and math.isfinite(p1000) and math.isfinite(p1e5)
        assert 0.0 < p100 < p1000 < p1e5
    for nu in (2.0, 12.0, 1.0e4):
        p140 = _gls._evalStudentTProbit(1.0e140, nu)
        p150 = _gls._evalStudentTProbit(1.0e150, nu)
        p200 = _gls._evalStudentTProbit(1.0e200, nu)
        assert all(math.isfinite(v) for v in (p140, p150, p200))
        assert 0.0 < p140 < p150 < p200
        assert _gls._evalStudentTProbit(1.0001e150, nu) == pytest.approx(p150, rel=1e-4)

    # preserve signed infinity and NaN without 0 * inf or inf - inf corruption
    for nu in (2.0, 12.0, 1.0e6, float("inf")):
        assert _gls._evalStudentTProbit(float("inf"), nu) == float("inf")
        assert _gls._evalStudentTProbit(float("-inf"), nu) == float("-inf")
        assert math.isnan(_gls._evalStudentTProbit(float("nan"), nu))


@pytest.mark.correctness
def test_gls_score_modes_exact_formulas_and_shared_bg_var():
    import math
    from scipy import special as sp_special, stats
    from rocco import _gls

    rng = np.random.default_rng(20261210)
    m, n = 5, 12_000
    trueTauBg = 0.30
    trueRepSd = 0.25

    sharedBgVec = rng.normal(0.0, trueTauBg, size=n)
    peakMaskVec = np.zeros(n, dtype=bool)
    peakMaskVec[500:1100] = True
    signalVec = np.where(peakMaskVec, 2.5, 0.0)
    # inject locus-to-locus variance heterogeneity so disjoint-pair shrinkage w_s > 0
    thetaVec = np.exp(rng.normal(0.0, 0.6, size=n))
    zMat = (
        sharedBgVec[None, :]
        + signalVec[None, :]
        + rng.normal(0.0, trueRepSd, size=(m, n)) * np.sqrt(thetaVec)[None, :]
    )

    outByMode = {}
    for mode in ("wald", "student"):
        outByMode[mode] = _gls.scoreCenteredGls(zMat, priorDf=10.0, minEffect=0.2, scoreMode=mode)

    detW = outByMode["wald"]
    muVec = detW["mean"]
    seVec = detW["standard_error"]
    tauBgSq = float(detW["bgSharedVar"])
    stratumDfVec = detW["stratumDf"]

    # estimated shared background SD recovers injected tau_bg
    assert 0.22 < math.sqrt(tauBgSq) < 0.38

    # all modes share identical GLS mean, SE, and tauBgSq
    for mode, out in outByMode.items():
        assert out["scoreMode"] == mode
        assert np.allclose(out["mean"], muVec)
        assert np.allclose(out["standard_error"], seVec)
        assert float(out["bgSharedVar"]) == pytest.approx(tauBgSq, abs=1e-15)
        assert np.all(np.isfinite(out["scores"]))

    # verify exact Random-Effects GLS Wald z identity
    expectedWaldVec = (muVec - 0.2) / np.sqrt(seVec * seVec + tauBgSq)
    assert np.allclose(outByMode["wald"]["scores"], expectedWaldVec, rtol=1e-12, atol=1e-12)

    # verify Student-t probit-z preserves sign of (mu - minEffect) and compresses finite-df tails
    probitVec = outByMode["student"]["scores"]
    posMask = (muVec - 0.2) > 1e-6
    negMask = (muVec - 0.2) < -1e-6
    assert np.all(probitVec[posMask] > 0.0) and np.all(probitVec[negMask] < 0.0)
    assert np.any(np.isfinite(stratumDfVec))
    farPosMask = expectedWaldVec > 3.0
    assert np.all(probitVec[farPosMask] <= expectedWaldVec[farPosMask] + 1e-12)

    # verify exact per-locus Welch-Satterthwaite probit-z on m=3 constant stratum df = 12
    z3Mat = zMat[:3, :2000].copy()
    w3 = _gls.scoreCenteredGls(z3Mat, priorDf=10.0, minEffect=0.1, scoreMode="wald")
    p3 = _gls.scoreCenteredGls(z3Mat, priorDf=10.0, minEffect=0.1, scoreMode="student")
    assert np.allclose(w3["stratumDf"], 12.0, rtol=1e-12)
    tau3Sq = float(w3["bgSharedVar"])
    se3SqVec = w3["standard_error"] ** 2
    nuEff3Vec = 12.0 * (1.0 + tau3Sq / se3SqVec) ** 2
    z3Vec = w3["scores"]
    refLogSf3Vec = stats.t.logsf(np.abs(z3Vec), df=nuEff3Vec)
    refProbit3Vec = np.where(z3Vec == 0.0, 0.0, np.sign(z3Vec) * (-sp_special.ndtri_exp(refLogSf3Vec)))
    assert np.allclose(p3["scores"], refProbit3Vec, rtol=1e-9, atol=1e-10)

    # pure independent noise without shared background drives tauBgSq near zero
    zIndepMat = rng.normal(0.0, trueRepSd, size=(m, n))
    indepOut = _gls.scoreCenteredGls(zIndepMat, scoreMode="wald")
    assert math.sqrt(float(indepOut["bgSharedVar"])) < 0.06


@pytest.mark.correctness
def test_gls_score_modes_edge_cases_single_rep_constant_short_and_gaussian_limit():
    from rocco import _gls

    rng = np.random.default_rng(20261211)

    # single-replicate fallback: infinite df Gaussian limit matches Wald z
    rowMat = rng.normal(0.0, 0.4, size=(1, 2000))
    rowMat[0, 300:340] += 3.0
    w1 = _gls.scoreCenteredGls(rowMat, scoreMode="wald")
    p1 = _gls.scoreCenteredGls(rowMat, scoreMode="student")
    assert np.isinf(w1["stratumDf"][0])
    assert np.allclose(p1["scores"], w1["scores"], rtol=1e-12, atol=1e-12)

    # constant zero matrix stays identically zero and finite across all modes
    zeroMat = np.zeros((4, 256), dtype=np.float64)
    for mode in ("wald", "student"):
        outZero = _gls.scoreCenteredGls(zeroMat, scoreMode=mode)
        assert float(outZero["bgSharedVar"]) == 0.0
        assert np.all(outZero["scores"] == 0.0)

    # very short track (n = 8) stays finite across all modes
    shortMat = rng.normal(0.0, 0.3, size=(3, 8))
    for mode in ("wald", "student"):
        outShort = _gls.scoreCenteredGls(shortMat, scoreMode=mode)
        assert outShort["scores"].shape == (8,)
        assert np.all(np.isfinite(outShort["scores"]))

    # homoscedastic m=5 matrix with nStrata=1 triggers w_s == 0 (infinite df) unconditionally
    homoMat = rng.normal(0.0, 0.3, size=(5, 4000))
    outHomoW = _gls.scoreCenteredGls(homoMat, nStrata=1, scoreMode="wald")
    outHomoP = _gls.scoreCenteredGls(homoMat, nStrata=1, scoreMode="student")
    assert np.all(np.isinf(outHomoW["stratumDf"]))
    assert np.allclose(outHomoP["scores"], outHomoW["scores"], rtol=1e-12, atol=1e-12)

    # m=2 replicates with shared background recovers tau_bg and fallback stratumDf = 1 + priorDf
    shared2Vec = rng.normal(0.0, 0.25, size=10_000)
    z2Mat = shared2Vec[None, :] + rng.normal(0.0, 0.20, size=(2, 10_000))
    z2Mat[:, 500:700] += 3.0
    out2W = _gls.scoreCenteredGls(z2Mat, priorDf=10.0, scoreMode="wald")
    assert np.allclose(out2W["stratumDf"], 11.0, rtol=1e-12)
    assert 0.18 < np.sqrt(float(out2W["bgSharedVar"])) < 0.34

    # sparse 75%-zero track recovers positive tau_bg without denominator collapse under baselineFloor
    nSparse = 20_000
    sparseMat = np.zeros((4, nSparse), dtype=np.float64)
    activeBgMask = rng.random(nSparse) < 0.25
    sharedRateVec = np.where(activeBgMask, rng.gamma(2.0, 0.8, size=nSparse), 0.0)
    for j in range(4):
        sparseMat[j] = rng.poisson(sharedRateVec)
    for pStart in range(1000, nSparse - 1000, 1500):
        sparseMat[:, pStart : pStart + 30] += rng.poisson(15.0, size=(4, 30))
    for bf in (None, 1.0):
        scW, detW = score_loci_wls(
            sparseMat,
            interval_bp=100,
            baseline_window_bp=30_000,
            baselineFloor=bf,
            return_details=True,
            scoreMode="wald",
        )
        scP = score_loci_wls(
            sparseMat,
            interval_bp=100,
            baseline_window_bp=30_000,
            baselineFloor=bf,
            scoreMode="student",
        )
        assert float(detW["bgSharedVar"]) > 0.02
        assert float(np.min(scW)) > -10.0
        assert float(np.min(scP)) > -10.0

    # empty and detached sparse-peak tracks keep tau_bg at zero without broad-peak leakage
    emptyVec = np.empty(0, dtype=np.float64)
    assert _gls._estimateBgSharedVar(emptyVec, emptyVec) == (0.0, 0.0)
    mu95Vec = np.concatenate([np.full(19_000, -1.0), rng.normal(3.0, 0.5, 1000)])
    se95Vec = np.full(20_000, 0.05)
    tau95Sq, _ = _gls._estimateBgSharedVar(mu95Vec, se95Vec)
    assert tau95Sq == 0.0
    mu75Vec = np.concatenate([np.full(15_000, -1.0), rng.normal(2.5, 0.5, 5_000)])
    tau75Sq, _ = _gls._estimateBgSharedVar(mu75Vec, np.full(20_000, 0.15))
    assert tau75Sq == 0.0
    bgMixVec = np.concatenate(
        [np.full(12_000, -1.0), np.maximum(-0.99, rng.normal(-0.6, 0.25, 2_000))]
    )
    muMixVec = np.concatenate([bgMixVec, rng.normal(3.0, 0.5, 6_000)])
    tauMixSq, _ = _gls._estimateBgSharedVar(muMixVec, np.full(20_000, 0.10))
    trueMixTau = float(np.sqrt(max(0.0, float(np.var(bgMixVec)) - 0.01)))
    assert abs(float(np.sqrt(tauMixSq)) - trueMixTau) < 0.04

    # invalid scoreMode raises ValueError at every API boundary
    with pytest.raises(ValueError, match="scoreMode"):
        _gls.scoreCenteredGls(shortMat, scoreMode="invalidMode")
    with pytest.raises(ValueError, match="scoreMode"):
        score_loci_wls(np.abs(shortMat), interval_bp=100, scoreMode="invalidMode")


@pytest.mark.correctness
def test_peak_scoring_mode_consistency_summits_and_standalone_parity(tmp_path):
    from rocco import _gls

    rng = np.random.default_rng(20261213)
    m, n, stepBP = 3, 4000, 100
    # plant shared background plus heterogeneous peaks so student compresses tails vs wald
    sharedBgVec = rng.normal(0.0, 0.25, size=n)
    zMat = sharedBgVec[None, :] + rng.normal(0.0, 0.20, size=(m, n))
    peakSpecs = [(500, 510, 1.5), (1500, 1510, 2.5), (2500, 2520, 3.5)]
    for i0, i1, amp in peakSpecs:
        zMat[:, i0:i1] += amp

    outWald = _gls.scoreCenteredGls(zMat, priorDf=4.0, minEffect=0.0, scoreMode="wald")
    outProbit = _gls.scoreCenteredGls(zMat, priorDf=4.0, minEffect=0.0, scoreMode="student")
    outMinEff = _gls.scoreCenteredGls(zMat, priorDf=4.0, minEffect=0.8, scoreMode="student")
    intervalsVec = np.arange(n, dtype=np.int64) * stepBP
    peakRecs = [("chr1", i0 * stepBP, i1 * stepBP) for i0, i1, _ in peakSpecs]

    def _makeTrack(glsOut):
        return {
            "chr1": {
                "intervals": intervalsVec,
                "binSizeBP": stepBP,
                "endBP": n * stepBP,
                "scores": glsOut["scores"],
                "effectMean": glsOut["mean"],
                "mappableMask": np.ones(n, dtype=bool),
            }
        }

    wSig, wBed6, wP, wQ = score_peaks_from_gls(
        peakRecs, _makeTrack(outWald), outputFile=tmp_path / "wald.narrowPeak", workingSpanBP=1000.0
    )
    pSig, pBed6, pP, pQ = score_peaks_from_gls(
        peakRecs, _makeTrack(outProbit), outputFile=tmp_path / "probit.narrowPeak", workingSpanBP=1000.0
    )
    eSig, _, eP, _ = score_peaks_from_gls(
        peakRecs, _makeTrack(outMinEff), outputFile=tmp_path / "mineff.narrowPeak", workingSpanBP=1000.0
    )

    # signalValue and UCSC score stay invariant across scoreMode and minEffect while p/q honor mode
    assert np.allclose(wSig, pSig, rtol=1e-12, atol=1e-12)
    assert np.allclose(wSig, eSig, rtol=1e-12, atol=1e-12)
    assert np.array_equal(wBed6, pBed6)
    assert np.all(pP > wP)
    assert np.all(pQ > wQ)
    assert np.all(eP > pP)

    # verify exact analytical Stouffer tail match for both narrow (nEff=1) and multi-span peaks
    for idx, (i0, i1, _) in enumerate(peakSpecs):
        width = (i1 - i0) * stepBP
        nEff = max(1.0, float(width) / 1000.0)
        zExpected = float(np.mean(outProbit["scores"][i0:i1])) * np.sqrt(nEff)
        assert pP[idx] == pytest.approx(float(stats.norm.sf(zExpected)), rel=1e-12)

    # closed-chromatin desert floor bins must not inflate open-chromatin peak significance
    desertScoresVec = np.full(n, -4.0, dtype=np.float64)
    desertScoresVec[500:510] = outProbit["scores"][500:510]
    desertMeanVec = np.full(n, -1.0, dtype=np.float64)
    desertMeanVec[500:510] = outProbit["mean"][500:510]
    _, _, dP, _ = score_peaks_from_gls(
        [peakRecs[0]],
        {
            "chr1": {
                "intervals": intervalsVec,
                "binSizeBP": stepBP,
                "endBP": n * stepBP,
                "scores": desertScoresVec,
                "effectMean": desertMeanVec,
                "mappableMask": np.ones(n, dtype=bool),
            }
        },
        outputFile=tmp_path / "desert.narrowPeak",
        workingSpanBP=1000.0,
    )
    assert dP[0] == pytest.approx(pP[0], rel=1e-12)

    # summit picks argmax(scores) over a noisier bin with larger effectMean
    summitScoresVec = np.full(20, 1.0, dtype=np.float64)
    summitMeanVec = np.full(20, 1.0, dtype=np.float64)
    summitMeanVec[3], summitScoresVec[3] = 4.5, 2.0
    summitMeanVec[7], summitScoresVec[7] = 3.2, 6.5
    summitOut = tmp_path / "summit.narrowPeak"
    score_peaks_from_gls(
        [("chr1", 0, 2000)],
        {
            "chr1": {
                "intervals": np.arange(20, dtype=np.int64) * 100,
                "binSizeBP": 100,
                "endBP": 2000,
                "scores": summitScoresVec,
                "effectMean": summitMeanVec,
            }
        },
        outputFile=summitOut,
        workingSpanBP=1000.0,
    )
    summitRow = summitOut.read_text(encoding="utf-8").strip().split("\t")
    assert int(summitRow[9]) == 750

    # end-to-end run_rocco vs standalone score_peaks exact parity (treatment-only and with controls)
    sizesPath, tBams, cBams = _make_control_bams(tmp_path, 20261213, includeMedium=True)
    for tag, ctrlList in (("noctrl", None), ("ctrl", cBams)):
        for mode in ("student", "wald"):
            outBed = tmp_path / f"parity_{tag}_{mode}.bed"
            cfg = {
                "genomeParams": {
                    "chromSizesFile": str(sizesPath),
                    "useBlacklist": False,
                    "excludeForNorm": [],
                },
                "inputParams": (
                    {"bamFiles": tBams}
                    if ctrlList is None
                    else {"bamFiles": tBams, "bamFilesControl": ctrlList}
                ),
                "countingParams": {"intervalSizeBP": 100, "normMethod": "RPGC", "threads": 1},
                "peakParams": {
                    "lengthScaleBP": 1200,
                    "peakMode": "narrow",
                    "scoreMode": mode,
                    "budget": 0.05,
                    "minPeakScore": 0.0,
                },
                "outputParams": {"outputFile": str(outBed), "writeSensitivity": False},
            }
            res = run_rocco(cfg)
            standaloneOut = tmp_path / f"standalone_{tag}_{mode}.narrowPeak"
            standaloneCounts = tmp_path / f"standalone_{tag}_{mode}.counts.tsv"
            score_peaks(
                tBams,
                res["outputFile"],
                controlSources=ctrlList,
                outputFile=standaloneOut,
                countMatrixFile=standaloneCounts,
                chromSizesFile=sizesPath,
                useBlacklist=False,
                excludeForNorm=[],
                normMethod="RPGC",
                stepBP=100,
                threads=1,
                scoreMode=mode,
                lengthScaleBP=1200,
            )
            roccoRows = [
                ln.split("\t")
                for ln in Path(res["narrowPeakFile"]).read_text(encoding="utf-8").splitlines()
                if ln.strip()
            ]
            standaloneRows = [
                ln.split("\t")
                for ln in standaloneOut.read_text(encoding="utf-8").splitlines()
                if ln.strip()
            ]
            assert len(roccoRows) > 0 and len(roccoRows) == len(standaloneRows)
            for rRow, sRow in zip(roccoRows, standaloneRows):
                assert rRow[:4] == sRow[:4]
                assert int(rRow[4]) == int(sRow[4])
                assert float(rRow[6]) == pytest.approx(float(sRow[6]), abs=1e-4)
                assert float(rRow[7]) == pytest.approx(float(sRow[7]), abs=1e-4)
                assert float(rRow[8]) == pytest.approx(float(sRow[8]), abs=1e-4)
                assert int(rRow[9]) == int(sRow[9])
            countsDf = pd.read_csv(standaloneCounts, sep="\t", index_col=0)
            assert countsDf.shape == (len(roccoRows), len(tBams))


def test_d1_stratified_reml_recovery_under_heteroscedasticity_and_peak_anomaly():
    rng = np.random.default_rng(20261210)
    m, n = 4, 12_000
    trueGammaVec = np.array([0.6, 0.9, 1.3, 1.4], dtype=np.float64)
    trueGammaVec /= np.exp(np.mean(np.log(trueGammaVec)))
    baseSignalVec = np.full(n, 0.5, dtype=np.float64)
    # peak regime creates 150x separable intensity-dependent variance across loci
    peakMaskVec = np.zeros(n, dtype=bool)
    for pStart in range(200, n - 200, 480):
        baseSignalVec[pStart : pStart + 24] = 8.0
        peakMaskVec[pStart : pStart + 24] = True
    fScaleVec = np.where(peakMaskVec, 1.5, 0.01)
    sepCenteredMat = rng.normal(0.0, 1.0, size=(m, n)) * np.sqrt(
        trueGammaVec[:, None] * fScaleVec[None, :]
    )
    sepDataMat = np.maximum(2.0 + baseSignalVec[None, :] + sepCenteredMat, 0.0)
    _, resSep = score_loci_wls(
        sepDataMat,
        interval_bp=50,
        prior_df=10.0,
        baseline_window_bp=None,
        applyLog2p1=False,
        return_details=True,
        returnAux=True,
    )
    scalesSepVec = np.asarray(resSep["sample_scales"], dtype=np.float64)
    assert float(np.max(np.abs(np.log(scalesSepVec / trueGammaVec)))) < 0.06

    # 8x non-separable peak anomaly on rep 0 must not corrupt global replicate weights
    anomMat = sepDataMat.copy()
    anomMat[0, peakMaskVec] += rng.normal(0.0, np.sqrt(8.0 * 1.5), size=int(np.count_nonzero(peakMaskVec)))
    _, resAnom = score_loci_wls(
        anomMat,
        interval_bp=50,
        prior_df=10.0,
        baseline_window_bp=None,
        applyLog2p1=False,
        return_details=True,
    )
    assert float(resAnom["sample_scales"][0]) < 1.5
    assert float(resAnom["sample_weights"][0]) > 0.15

    # m=2 active replicates bypass REML and return equal unit scales
    _, resPair = score_loci_wls(
        sepDataMat[:2],
        interval_bp=50,
        baseline_window_bp=None,
        applyLog2p1=False,
        return_details=True,
    )
    assert np.allclose(resPair["sample_scales"], [1.0, 1.0], atol=1e-12)


def test_bypassed_budget_short_circuit_and_sensitivity_axes(tmp_path, monkeypatch):
    sizesPath, tBams, _ = _make_control_bams(tmp_path, 20261214)
    callCounts = {"cal": 0, "agg": 0, "summ": 0, "fin": 0, "probe": 0}
    origCal = ROCCO_IMPL.summarizeCalibrationBlock
    origAgg = ROCCO_IMPL.aggregateBlockPrior
    origSumm = ROCCO_IMPL.summarizeChromosomeNullScale
    origFin = ROCCO_IMPL.finalizeChromosomeBudgets
    origProbe = ROCCO_IMPL.finalizeProbeWindowBudgets

    def _spy(key, fn):
        def _wrapped(*args, **kwargs):
            callCounts[key] += 1
            return fn(*args, **kwargs)
        return _wrapped

    monkeypatch.setattr(ROCCO_IMPL, "summarizeCalibrationBlock", _spy("cal", origCal))
    monkeypatch.setattr(ROCCO_IMPL, "aggregateBlockPrior", _spy("agg", origAgg))
    monkeypatch.setattr(ROCCO_IMPL, "summarizeChromosomeNullScale", _spy("summ", origSumm))
    monkeypatch.setattr(ROCCO_IMPL, "finalizeChromosomeBudgets", _spy("fin", origFin))
    monkeypatch.setattr(ROCCO_IMPL, "finalizeProbeWindowBudgets", _spy("probe", origProbe))

    seenWlsFloors: list[float | None] = []
    realWls = ROCCO_IMPL.score_loci_wls

    def _spyWls(*args, **kwargs):
        seenWlsFloors.append(kwargs.get("baselineFloor"))
        return realWls(*args, **kwargs)

    monkeypatch.setattr(ROCCO_IMPL, "score_loci_wls", _spyWls)

    for tag, extraPeak in (
        ("flat", {"budget": 0.05, "budgetMode": "flat"}),
        ("pen", {"selectionPenalty": 1.2}),
    ):
        callCounts.update({k: 0 for k in callCounts})
        seenWlsFloors.clear()
        outBed = tmp_path / f"bypassed_{tag}.bed"
        cfg = {
            "genomeParams": {"chromSizesFile": str(sizesPath), "useBlacklist": False, "excludeForNorm": []},
            "inputParams": {"bamFiles": tBams},
            "countingParams": {"intervalSizeBP": 100, "normMethod": "CPM", "threads": 1},
            "peakParams": {**extraPeak, "lengthScaleBP": 1200, "peakMode": None},
            "outputParams": {
                "outputFile": str(outBed),
                "writeSensitivity": True,
            },
        }
        res = run_rocco(cfg)
        assert callCounts == {"cal": 0, "agg": 0, "summ": 0, "fin": 0, "probe": 0}
        assert len(seenWlsFloors) == 1 and seenWlsFloors[0] is not None and seenWlsFloors[0] > 0.0
        sensDf = pd.read_csv(res["sensitivityFile"], sep="\t")
        assert set(sensDf["axis"].astype(str)) == {"gamma"}
        defRows = sensDf[sensDf["isDefault"].astype(str).str.lower() == "true"]
        assert np.allclose(defRows["jaccardVsDefault"].astype(float), 1.0)


def test_cauchy_eb_no_double_counting_and_zero_blocks():
    rng = np.random.default_rng(20261215)
    m, n, stepBP = 4, 6000, 50
    summariesZeroBlk = {}
    summariesWithBlk = {}
    lastMat = None
    for cIdx in range(5):
        rawMat = np.maximum(0.4 + 0.35 * rng.standard_normal((m, n)), 0.0)
        for pos in range(250, n - 250, 400):
            rawMat[:, pos : pos + 8] += 14.0
        lastMat = rawMat
        _, det = score_loci_wls(
            rawMat, interval_bp=stepBP, baseline_window_bp=15_000, applyLog2p1=True, return_details=True
        )
        kw = dict(
            stepBP=stepBP,
            scaleBP=1500.0,
            baselineWindowBP=15_000,
            sampleScales=det["sample_scales"],
            deadReplicates=det["dead_replicates"],
            bgReplicateVar=det["bgReplicateVarVec"],
            bgSharedVar=det["bgSharedVar"],
            glsMean=det["mean_unfloored"],
            glsStandardError=det["standard_error"],
        )
        s0 = summarizeChromosomeNullScale(rawMat, nBlocks=0, **kw)
        s8 = summarizeChromosomeNullScale(rawMat, nBlocks=8, **kw)
        assert np.allclose(s0["blockSeVec"], 0.0)
        summariesZeroBlk[f"chr{cIdx + 1}"] = s0
        summariesWithBlk[f"chr{cIdx + 1}"] = s8

    with pytest.raises(ValueError):
        summarizeChromosomeNullScale(lastMat, stepBP=stepBP, scaleBP=1500.0, nBlocks=1)

    # for >= 4 active chromosomes moderateChromosomeNullScales zeroes blockSE and matches nBlocks=0 SE
    modFromZero = moderateChromosomeNullScales(summariesZeroBlk, priorDf=1.0)
    modFromEight = moderateChromosomeNullScales(summariesWithBlk, priorDf=1.0)
    for cname in summariesZeroBlk:
        p0 = modFromZero["perChrom"][cname]
        p8 = modFromEight["perChrom"][cname]
        assert p8["blockSE"] == 0.0
        assert p8["repSE"] == pytest.approx(p8["combSE"], rel=1e-12)
        assert p0["effSE"] == pytest.approx(p8["effSE"], rel=1e-12)
        assert p0["dHat"] == pytest.approx(p8["dHat"], rel=1e-12)

    # homogeneous autosomes (sigma_auto_bio=0) subtract medCombSq while ploidy outlier escapes shrinkage
    synthSums = {}
    sigTrueVec = np.array([0.40, 0.48, 0.56, 0.64], dtype=np.float64)
    for cIdx in range(8):
        noiseVec = rng.normal(0.0, 0.03, size=4)
        shift = 0.80 if cIdx == 7 else 0.0
        synthSums[f"chr{cIdx + 1}"] = {
            "numReplicates": 4,
            "numValidLoci": 5000,
            "hasVariation": 1,
            "activeIdxVec": np.arange(4, dtype=np.int64),
            "sigOutVec": sigTrueVec * np.exp(noiseVec + shift),
            "blockSeVec": np.full(4, 0.04, dtype=np.float64),
        }
    ebSynth = moderateChromosomeNullScales(synthSums, priorDf=1.0)
    assert ebSynth["autosomalDispersion"] < 0.04
    outRec = ebSynth["perChrom"]["chr8"]
    assert outRec["dHat"] > 0.75 * outRec["dBar"]


@pytest.mark.correctness
def test_gls_composite_score_formula_weights_threshold_mask_and_desert_cliff():
    from rocco import _gls

    rng = np.random.default_rng(20261222)
    m, n = 4, 4000
    rawMat = np.maximum(0.0, rng.normal(1.2, 0.35, size=(m, n)))
    for pos in range(300, n - 300, 450):
        rawMat[:, pos : pos + 10] += 8.0
    validMask = np.ones(n, dtype=bool)
    validMask[1200:1240] = False

    weights = (1.5, 0.75, 1.25)
    tau = 0.25
    scComp, detComp = score_loci_wls(
        rawMat,
        interval_bp=50,
        baseline_window_bp=15_000,
        valid_mask=validMask,
        baselineFloor=0.8,
        return_details=True,
        scoreMode="composite",
        compositeWeights=weights,
        compositeThreshold=tau,
    )
    scProbit, _ = score_loci_wls(
        rawMat,
        interval_bp=50,
        baseline_window_bp=15_000,
        valid_mask=validMask,
        baselineFloor=0.8,
        return_details=True,
        scoreMode="student",
    )

    # verify exact formula against Eq 2 with g1=mean, g2=standard_error, rectified valid g3
    g1 = detComp["mean"]
    g2 = detComp["standard_error"]
    ref = np.maximum(g1, 0.0)
    adjValid = validMask[:-1] & validMask[1:]
    dAdj = np.where(adjValid, np.abs(ref[1:] - ref[:-1]), 0.0)
    dLeft = np.r_[0.0, dAdj]
    dRight = np.r_[dAdj, 0.0]
    g3 = np.where(validMask, np.maximum(dLeft, dRight) / (ref + 1.0), 0.0)
    expected = np.where(g1 >= tau, np.maximum(0.0, weights[0] * g1 - weights[1] * g2 + weights[2] * g3), 0.0)
    assert np.allclose(scComp, expected, rtol=1e-12, atol=1e-12)
    assert np.all(scComp >= 0.0)
    assert np.allclose(detComp["statScores"], scProbit, rtol=1e-12, atol=1e-12)

    # raising compositeThreshold monotonically increases sparsity
    scHighTau = score_loci_wls(
        rawMat,
        interval_bp=50,
        baseline_window_bp=15_000,
        valid_mask=validMask,
        baselineFloor=0.8,
        scoreMode="composite",
        compositeWeights=weights,
        compositeThreshold=1.5,
    )
    assert int(np.count_nonzero(scHighTau > 0.0)) < int(np.count_nonzero(scComp > 0.0))
    assert np.all(scHighTau[detComp["mean"] < 1.5] == 0.0)

    # negative desert neighbors must not generate spurious boundary spikes in g3
    zCliffMat = np.zeros((3, 600), dtype=np.float64)
    zCliffMat[:, :300] = -3.0
    zCliffMat[:, 300:] = 0.05 + rng.normal(0.0, 0.01, size=(3, 300))
    outCliff = _gls.scoreCenteredGls(
        zCliffMat,
        scoreMode="composite",
        compositeWeights=(1.0, 0.0, 1.0),
        compositeThreshold=0.0,
    )
    assert float(outCliff["scores"][300]) < 0.15

    # single-replicate and single-locus tracks stay finite and follow the same formula
    outSingle = _gls.scoreCenteredGls(
        detComp["centered_matrix"][:1, :64].copy(),
        scoreMode="composite",
    )
    assert np.all(np.isfinite(outSingle["scores"])) and np.all(outSingle["scores"] >= 0.0)
    outOneBin = _gls.scoreCenteredGls(
        np.array([[1.2], [1.3], [1.1]], dtype=np.float64),
        scoreMode="composite",
    )
    assert outOneBin["scores"].shape == (1,) and np.all(np.isfinite(outOneBin["scores"]))

    # invalid composite arguments raise ValueError
    with pytest.raises(ValueError, match="compositeWeights"):
        score_loci_wls(rawMat, interval_bp=50, scoreMode="composite", compositeWeights=(1.0, 1.0))
    with pytest.raises(ValueError, match="compositeWeights"):
        score_loci_wls(rawMat, interval_bp=50, scoreMode="composite", compositeWeights=(1.0, -0.5, 1.0))
    with pytest.raises(ValueError, match="compositeThreshold"):
        score_loci_wls(rawMat, interval_bp=50, scoreMode="composite", compositeThreshold=-0.1)


@pytest.mark.correctness
def test_run_rocco_and_score_peaks_composite_and_prob_modes(tmp_path):
    chromSizes = {"chr1": 150_000}
    sizesPath = tmp_path / "chrom.sizes"
    sizesPath.write_text("chr1\t150000\n", encoding="utf-8")

    bamPaths: list[str] = []
    for rep in range(3):
        repRng = np.random.default_rng(202612240 + rep)
        reads: list[tuple[int, bool, int, str | None]] = []
        for pos in repRng.integers(0, 149_900, size=2200):
            reads.append((int(pos), bool(repRng.integers(0, 2)), 60, None))
        for pStart in range(10_000, 140_000, 15_000):
            for _ in range(70):
                reads.append((int(repRng.integers(pStart, pStart + 500)), bool(repRng.integers(0, 2)), 60, None))
            for _ in range(70):
                reads.append((int(repRng.integers(pStart + 800, pStart + 1300)), bool(repRng.integers(0, 2)), 60, None))
            for _ in range(45):
                reads.append((int(repRng.integers(pStart, pStart + 1300)), bool(repRng.integers(0, 2)), 60, None))
        bamPath = tmp_path / f"mode_rep{rep}.bam"
        _write_single_end_bam(bamPath, chromSizes, {"chr1": reads})
        bamPaths.append(str(bamPath))

    baseCfg = {
        "genomeParams": {"chromSizesFile": str(sizesPath), "useBlacklist": False, "excludeForNorm": []},
        "inputParams": {"bamFiles": bamPaths},
        "countingParams": {"intervalSizeBP": 100, "normMethod": "RPGC", "threads": 1},
        "peakParams": {"lengthScaleBP": 1200, "peakMode": "both", "gamma": 1.0},
        "outputParams": {"outputPrefix": str(tmp_path / "m_base"), "writeSensitivity": True},
    }

    cases = [
        (
            "composite",
            [
                "peakParams.scoreMode=composite",
                "peakParams.scoreCompositeWeights=[1.0, 0.75, 1.0]",
                "peakParams.scoreCompositeThreshold=0.1",
            ],
        ),
        (
            "prob_budget",
            [
                "peakParams.scoreMode=prob",
                "peakParams.scoreProbThreshold=0.5",
            ],
        ),
        (
            "prob_pen",
            [
                "peakParams.scoreMode=prob",
                "peakParams.scoreProbThreshold=0.5",
                "peakParams.selectionPenalty=0.5",
            ],
        ),
    ]
    for tag, overrides in cases:
        resMem = run_rocco(
            resolveConfig(
                applyConfigOverrides(
                    baseCfg,
                    [*overrides, f"outputParams.outputPrefix={tmp_path / f'run_{tag}_mem'}"],
                )
            )
        )
        resLow = run_rocco(
            resolveConfig(
                applyConfigOverrides(
                    baseCfg,
                    [
                        *overrides,
                        "countingParams.lowMemory=true",
                        f"outputParams.outputPrefix={tmp_path / f'run_{tag}_low'}",
                    ],
                )
            )
        )
        bedText = Path(resMem["outputFile"]).read_text(encoding="utf-8")
        npText = Path(resMem["narrowPeakFile"]).read_text(encoding="utf-8")
        gpText = Path(resMem["gappedPeakFile"]).read_text(encoding="utf-8")
        assert bedText == Path(resLow["outputFile"]).read_text(encoding="utf-8")
        assert npText == Path(resLow["narrowPeakFile"]).read_text(encoding="utf-8")
        assert gpText == Path(resLow["gappedPeakFile"]).read_text(encoding="utf-8")
        bedLines = [ln for ln in bedText.splitlines() if ln.strip()]
        npLines = [ln for ln in npText.splitlines() if ln.strip()]
        gpLines = [ln for ln in gpText.splitlines() if ln.strip()]
        assert len(bedLines) >= 8
        assert len(npLines) >= 8
        assert len(gpLines) >= 1
        # verify narrowPeak p-values use calibrated Z-scores (planted peaks are strongly significant)
        negLog10Ps = [float(ln.split("\t")[7]) for ln in npLines]
        assert float(np.median(negLog10Ps)) > 3.0
        for row in gpLines:
            _assertValidBed12GappedPeakRow(row.split("\t"))
        sensLines = Path(resMem["sensitivityFile"]).read_text(encoding="utf-8").splitlines()
        hdr = sensLines[0].split("\t")
        defIdx, jacIdx = hdr.index("isDefault"), hdr.index("jaccardVsDefault")
        defRows = [ln.split("\t") for ln in sensLines[1:] if ln.strip() and ln.split("\t")[defIdx] == "true"]
        assert len(defRows) >= 1
        assert all(float(r[jacIdx]) == pytest.approx(1.0, abs=1e-9) for r in defRows)

    # verify standalone score_peaks supports composite and prob with calibrated p-values
    peakBed = tmp_path / "planted.bed"
    peakBed.write_text(
        "\n".join(f"chr1\t{p}\t{p + 500}\tp{idx}" for idx, p in enumerate(range(10_000, 140_000, 15_000))) + "\n",
        encoding="utf-8",
    )
    for mode, kw in (
        ("composite", {"compositeWeights": (1.0, 1.0, 1.0), "compositeThreshold": 0.0}),
        ("prob", {"probThreshold": 0.5}),
    ):
        sigVec, _, pVec, qVec = score_peaks(
            bamPaths,
            peakBed,
            outputFile=tmp_path / f"standalone_{mode}.narrowPeak",
            chromSizesFile=sizesPath,
            useBlacklist=False,
            stepBP=100,
            threads=1,
            lengthScaleBP=1200,
            scoreMode=mode,
            **kw,
        )
        assert np.all(sigVec > 0.5)
        assert np.all(pVec < 1.0e-3)
        assert np.all(qVec < 1.0e-3)


@pytest.mark.correctness
def test_low_amplitude_cpm_scale_prob_and_student_end_to_end(tmp_path):
    chromSizes = {"chr1": 150_000}
    sizesPath = tmp_path / "chrom.sizes"
    sizesPath.write_text("chr1\t150000\n", encoding="utf-8")

    bamPaths: list[str] = []
    for rep in range(3):
        repRng = np.random.default_rng(202612990 + rep)
        reads: list[tuple[int, bool, int, str | None]] = [
            (int(pos), bool(repRng.integers(0, 2)), 60, None)
            for pos in repRng.integers(0, 149_900, size=1500)
        ]
        for pStart in range(10_000, 140_000, 15_000):
            for _ in range(40):
                reads.append((int(repRng.integers(pStart, pStart + 500)), bool(repRng.integers(0, 2)), 60, None))
            for _ in range(40):
                reads.append((int(repRng.integers(pStart + 800, pStart + 1300)), bool(repRng.integers(0, 2)), 60, None))
            for _ in range(35):
                reads.append((int(repRng.integers(pStart, pStart + 1300)), bool(repRng.integers(0, 2)), 60, None))
        bamPath = tmp_path / f"lowamp_rep{rep}.bam"
        _write_single_end_bam(bamPath, chromSizes, {"chr1": reads})
        bamPaths.append(str(bamPath))

    # low amplitude peaks are called and kept in narrow and broad outputs across score modes
    for mode in ("prob", "student"):
        cfg = resolveConfig(
            {
                "genomeParams": {
                    "chromSizesFile": str(sizesPath),
                    "useBlacklist": False,
                    "excludeForNorm": [],
                },
                "inputParams": {"bamFiles": bamPaths},
                "countingParams": {
                    "intervalSizeBP": 100,
                    "normMethod": "RPGC",
                    "scaleFactor": 0.01,
                    "threads": 1,
                },
                "peakParams": {
                    "lengthScaleBP": 1200,
                    "peakMode": "both",
                    "gamma": 1.0,
                    "scoreMode": mode,
                },
                "outputParams": {
                    "outputPrefix": str(tmp_path / f"lowamp_{mode}"),
                    "writeSensitivity": False,
                },
            }
        )
        res = run_rocco(cfg)
        bedRows = [ln.split("\t") for ln in Path(res["outputFile"]).read_text(encoding="utf-8").splitlines() if ln.strip()]
        npRows = [ln.split("\t") for ln in Path(res["narrowPeakFile"]).read_text(encoding="utf-8").splitlines() if ln.strip()]
        gpRows = [ln.split("\t") for ln in Path(res["gappedPeakFile"]).read_text(encoding="utf-8").splitlines() if ln.strip()]
        bedBp = sum(int(r[2]) - int(r[1]) for r in bedRows)
        assert 5_000 <= bedBp <= 25_000
        assert len(npRows) == len(bedRows) >= 9
        assert len(gpRows) >= 8
        npSigsVec = np.asarray([float(r[6]) for r in npRows], dtype=np.float64)
        gpSigsVec = np.asarray([float(r[12]) for r in gpRows], dtype=np.float64)
        assert np.all((npSigsVec > 0.01) & (npSigsVec < 0.1))
        assert np.all((gpSigsVec > 0.01) & (gpSigsVec < 0.1))
        for row in gpRows:
            _assertValidBed12GappedPeakRow(row)


@pytest.mark.correctness
def test_prob_broad_parent_probit_penalty_and_gap_cutoff():
    # paired-control and dense background tracks keep broad calls above the 0.5 null center
    rng = np.random.default_rng(202612993)
    nBins = 20_000
    sharedVec = np.zeros(nBins, dtype=np.float64)
    for i in range(1, nBins):
        sharedVec[i] = 0.7 * sharedVec[i - 1] + math.sqrt(1.0 - 0.7**2) * float(rng.normal(0.0, 0.2))
    ctrlMat = sharedVec[None, :] + rng.normal(0.0, 0.35, size=(4, nBins))
    for s in range(500, nBins - 500, 1000):
        ctrlMat[:, s : s + 6] += 2.5

    gpCovByMode: dict[str, float] = {}
    for mode in ("student", "prob"):
        scVec, _ = score_loci_wls(
            ctrlMat, interval_bp=100, baseline_window_bp=15_000,
            applyLog2p1=False, baselineFloor=None, scoreMode=mode, return_details=True,
        )
        cd: dict[str, object] = {
            "scores": scVec,
            "intervals": np.arange(0, nBins * 100, 100, dtype=np.int64),
            "endBP": nBins * 100,
            "intervalBP": 100,
            "gamma": 1.0,
            "dpGamma": 1.0,
            "scoreMode": mode,
            "scoreProbThreshold": 0.0,
            "mappableMask": np.ones(nBins, dtype=bool),
            "lengthScale": {"scaleBP": 1500.0},
        }
        solVec, _, meta = ROCCO_IMPL._solveChromWithMode(scVec, cd, budget=0.03, gamma=1.0, selectionPenalty=None)
        cd["solution"] = solVec
        cd["solveMetadata"] = {"selectionPenalty": meta["selection_penalty"]}
        recs, _ = ROCCO_IMPL._build_broad_parent_records(
            {"chr1": cd},
            {"chr1": {"resolvedBudgetFraction": 0.03}},
            {"broadMaxGapBP": None, "minLengthBP": None},
        )
        broadSolVec = np.asarray(cd["broadSolution"], dtype=np.uint8)
        gpCovByMode[mode] = float(sum(e - s for _, s, e in recs)) / float(nBins * 100)
        if mode == "prob":
            strongPen = float(meta["selection_penalty"])
            zStrong = float(stats.norm.ppf(min(strongPen, 1.0 - 1.0e-12)))
            zWeakDef = ROCCO_IMPL._DEFAULT_BROAD_WEAK_Z
            expectedWeak = float(stats.norm.cdf(min(zStrong, max(0.5 * zStrong, 0.5 * zWeakDef), zWeakDef)))
            assert cd["broadSolveMetadata"]["selectionPenalty"] == pytest.approx(expectedWeak, rel=1e-9)
            assert expectedWeak > 0.5
            assert float(np.mean(broadSolVec > 0)) < 0.15
    assert gpCovByMode["prob"] <= gpCovByMode["student"] + 0.01

    # broad gap join threshold uses probit objective-gain scaling in prob mode
    intervalsVec = np.arange(0, 2000, 100, dtype=np.int64)
    strongSolVec = np.zeros(20, dtype=np.uint8)
    strongSolVec[2:5] = 1
    strongSolVec[8:11] = 1
    strongPen = float(stats.norm.cdf(2.0))
    gapCut = float(stats.norm.cdf(1.0 - (4.0 * 0.2) / 1.5))
    peakCfg = {"broadMaxGapBP": 1000}

    def _runProbBroad(gapVal: float, penVal: float = strongPen):
        scVec = np.full(20, 0.20, dtype=np.float64)
        scVec[2:5] = 0.995
        scVec[8:11] = 0.995
        scVec[5:8] = gapVal
        cache = {
            "chr1": {
                "scores": scVec,
                "intervals": intervalsVec,
                "endBP": 2000,
                "intervalBP": 100,
                "gamma": 0.2,
                "scoreMode": "prob",
                "scoreProbThreshold": 0.0,
                "solution": strongSolVec.copy(),
                "solveMetadata": {"selectionPenalty": penVal},
            }
        }
        recs, blocks = ROCCO_IMPL._build_broad_parent_records(
            cache, {"chr1": {"resolvedBudgetFraction": 0.05}}, peakCfg
        )
        return recs, blocks, cache["chr1"]["broadSolveMetadata"]

    hiRecs, hiBlocks, _ = _runProbBroad(gapCut + 0.05)
    loRecs, loBlocks, _ = _runProbBroad(gapCut - 0.05)
    assert len(hiRecs) == 1 and len(hiBlocks[hiRecs[0]]) == 2
    assert len(loRecs) == 2 and all(len(loBlocks[p]) == 1 for p in loRecs)

    # penalties at or below 0.5 are not reduced further in prob broad mode
    _, _, metaAtHalf = _runProbBroad(0.20, penVal=0.5)
    _, _, metaBelowHalf = _runProbBroad(0.20, penVal=0.3)
    assert metaAtHalf["selectionPenalty"] == pytest.approx(0.5)
    assert metaBelowHalf["selectionPenalty"] == pytest.approx(0.3)


@pytest.mark.correctness
def test_input_file_globs(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    dataDir = tmp_path / "data"
    dataDir.mkdir()
    for idx in (2, 0, 1):
        (dataDir / f"rep{idx}.bam").touch()
        (tmp_path / f"ctrl{idx}.bam").touch()
    (dataDir / "rep[2].bam").touch()
    configPath = dataDir / "run.yaml"
    configPath.write_text(
        "genomeParams: {name: hg38}\n"
        'inputParams: {bamFiles: ["rep[2].bam", "rep[01].bam"]}\n',
        encoding="utf-8",
    )
    inputs = resolveConfig(
        configPath, overrides=['inputParams.bamFilesControl=["ctrl2.bam", "ctrl[01].bam"]']
    ).inputParams
    assert [s.name for s in inputs.samples] == ["rep[2]", "rep0", "rep1"]
    assert [s.name for s in inputs.controlSamples] == ["ctrl2", "ctrl0", "ctrl1"]

    config = {
        "genomeParams": {"name": "hg38"},
        "inputParams": {"samples": [{"name": "A", "path": "rep[0].bam"}, "rep1.bam", "rep2.bam"]},
    }
    samples = resolveConfig(config, baseDir=dataDir).inputParams.samples
    assert samples[0].name == "A" and samples[0].path == str(dataDir / "rep0.bam")
    config["inputParams"]["samples"][0]["path"] = "rep?.bam"
    with pytest.raises(ValueError, match="expanded to 3 paths"):
        resolveConfig(config, baseDir=dataDir)


@pytest.mark.correctness
def test_experiment_name_output_filenames_and_precedence(tmp_path, monkeypatch):
    cfgDir = tmp_path / "cfg"
    cwdDir = tmp_path / "cwd"
    cfgDir.mkdir()
    cwdDir.mkdir()

    sizesFile = cfgDir / "tiny.sizes"
    sizesFile.write_text("chr1\t20000\n", encoding="utf-8")
    rng = np.random.default_rng(202612091)
    bamNames = []
    for rep in range(3):
        frags = [(int(s), 150, 60, 0) for s in rng.integers(0, 19_800, size=60)]
        for _ in range(25):
            frags.append((int(8_000 + rng.integers(0, 400)), 150, 60, 0))
        bamName = f"exp_{rep}.bam"
        _write_paired_bam(cfgDir / bamName, {"chr1": 20_000}, {"chr1": frags})
        bamNames.append(bamName)

    yamlPath = cfgDir / "exp.yaml"
    yamlPath.write_text(
        yaml.safe_dump(
            {
                "experimentName": "atac_demo",
                "genomeParams": {
                    "chromSizesFile": "tiny.sizes",
                    "useBlacklist": False,
                    "excludeForNorm": [],
                },
                "inputParams": {"bamFiles": bamNames},
                "countingParams": {"intervalSizeBP": 100, "normMethod": "RPGC", "threads": 1},
                "peakParams": {"lengthScaleBP": 1200, "budget": 0.08},
            }
        ),
        encoding="utf-8",
    )

    monkeypatch.chdir(cwdDir)
    res = run_rocco(yamlPath)
    expectedStem = str((cwdDir / "atac_demo_peaks").resolve())
    assert res["outputFile"] == f"{expectedStem}.bed"
    assert res["narrowPeakFile"] == f"{expectedStem}.narrowPeak"
    assert res["gappedPeakFile"] == f"{expectedStem}.gappedPeak"
    assert res["sensitivityFile"] == f"{expectedStem}.sensitivity.tsv"
    for key in ("outputFile", "narrowPeakFile", "gappedPeakFile", "sensitivityFile"):
        assert Path(res[key]).is_file()

    # verify --set experimentName drives all output filenames through main()
    ROCCO_IMPL.main(["--config", str(yamlPath), "--set", "experimentName=cli_exp"])
    cliStem = cwdDir / "cli_exp_peaks"
    for suffix in (".bed", ".narrowPeak", ".gappedPeak", ".sensitivity.tsv"):
        assert Path(f"{cliStem}{suffix}").is_file()

    # sanitize spaces, punctuation, and path separators while keeping experimentName intact for logs
    cfgSpaces = resolveConfig(
        yamlPath,
        overrides=["experimentName=H3K4me3 / T-cell (rep 1)"],
    )
    assert cfgSpaces.experimentName == "H3K4me3 / T-cell (rep 1)"
    assert cfgSpaces.outputParams.outputPrefix is None
    assert cfgSpaces.outputParams.outputFile == str(
        (cwdDir / "H3K4me3_T-cell_rep_1_peaks.bed").resolve()
    )

    cfgTraverse = resolveConfig(yamlPath, overrides=["experimentName=../escape/run"])
    assert Path(cfgTraverse.outputParams.outputFile).parent == cwdDir.resolve()
    assert cfgTraverse.outputParams.outputFile == str(
        (cwdDir / "escape_run_peaks.bed").resolve()
    )

    # reject non-alphanumeric experimentName only when deriving default output filenames
    with pytest.raises(ValueError, match="alphanumeric"):
        resolveConfig(yamlPath, overrides=["experimentName=///"])
    cfgExplicitWithPunct = resolveConfig(
        yamlPath,
        overrides=["experimentName=///", "outputParams.outputPrefix=explicit_pref"],
    )
    assert cfgExplicitWithPunct.outputParams.outputFile == str(
        (cwdDir / "explicit_pref.bed").resolve()
    )

    # explicit outputPrefix / outputFile take precedence, and null resets fall back to experimentName
    yamlWithOutputs = cfgDir / "exp_with_outputs.yaml"
    yamlWithOutputs.write_text(
        yaml.safe_dump(
            {
                "experimentName": "named_run",
                "genomeParams": {"chromSizesFile": "tiny.sizes", "useBlacklist": False},
                "inputParams": {"bamFiles": bamNames},
                "outputParams": {"outputFile": "explicit.bed", "outputPrefix": "explicit_pref"},
            }
        ),
        encoding="utf-8",
    )
    cfgExplicit = resolveConfig(yamlWithOutputs)
    assert cfgExplicit.outputParams.outputFile == str((cfgDir / "explicit.bed").resolve())
    assert cfgExplicit.outputParams.outputPrefix == str((cfgDir / "explicit_pref").resolve())

    cfgResetFile = resolveConfig(yamlWithOutputs, overrides=["outputParams.outputFile=null"])
    assert cfgResetFile.outputParams.outputFile == str((cfgDir / "explicit_pref.bed").resolve())

    cfgResetBoth = resolveConfig(
        yamlWithOutputs,
        overrides=["outputParams.outputFile=null", "outputParams.outputPrefix=null"],
    )
    assert cfgResetBoth.outputParams.outputPrefix is None
    assert cfgResetBoth.outputParams.outputFile == str(
        (cwdDir / "named_run_peaks.bed").resolve()
    )

    with pytest.raises(ValueError, match="outputParams.outputFile"):
        resolveConfig(yamlPath, overrides=['outputParams.outputFile=""'])

    # explicit baseDir controls where experimentName-derived defaults resolve
    altDir = tmp_path / "alt_base"
    altDir.mkdir()
    cfgAltBase = resolveConfig(
        {
            "experimentName": "alt_exp",
            "genomeParams": {"chromSizesFile": str(sizesFile), "useBlacklist": False},
            "inputParams": {"bamFiles": [str(cfgDir / b) for b in bamNames]},
        },
        baseDir=altDir,
    )
    assert cfgAltBase.outputParams.outputFile == str((altDir / "alt_exp_peaks.bed").resolve())


@pytest.mark.correctness
def test_baseline_window_tile_floor_warning_and_metadata(tmp_path, caplog):
    import logging

    # verify lower-bound floor detection across boundary cases
    below = ROCCO_INFERENCE._resolveBaselineWindowDetails(2000.0, scaleMultiplier=4.0, stepBP=100)
    exact = ROCCO_INFERENCE._resolveBaselineWindowDetails(2500.0, scaleMultiplier=6.0, stepBP=100)
    above = ROCCO_INFERENCE._resolveBaselineWindowDetails(3000.0, scaleMultiplier=8.0, stepBP=100)
    largeStep = ROCCO_INFERENCE._resolveBaselineWindowDetails(3000.0, scaleMultiplier=6.0, stepBP=8000)

    assert below["windowBP"] == 15_000 and below["rawWindowBP"] == 8_000 and below["hitTileFloor"] is True
    assert exact["windowBP"] == 15_000 and exact["rawWindowBP"] == 15_000 and exact["hitTileFloor"] is False
    assert above["windowBP"] == 24_000 and above["hitTileFloor"] is False
    assert largeStep["tileFloorBP"] == 24_000 and largeStep["windowBP"] == 24_000 and largeStep["hitTileFloor"] is True

    # verify run_rocco logs warning and sets lower-bound fields
    sizesPath, tBams, _ = _make_control_bams(tmp_path, 20261231)
    caplog.set_level(logging.WARNING, logger="rocco")
    caplog.clear()
    resFloored = run_rocco(
        {
            "genomeParams": {"chromSizesFile": str(sizesPath), "useBlacklist": False, "excludeForNorm": []},
            "inputParams": {"bamFiles": tBams},
            "countingParams": {"intervalSizeBP": 100, "normMethod": "RPGC", "threads": 1},
            "peakParams": {"lengthScaleBP": 2000, "scaleMultiplier": 2.0, "peakMode": None},
            "outputParams": {"outputFile": str(tmp_path / "floored.bed"), "writeSensitivity": False},
        }
    )
    assert resFloored["lengthScale"]["hitTileFloor"] is True
    assert resFloored["lengthScale"]["baselineWindowBP"] == 15_000
    assert resFloored["lengthScale"]["rawBaselineWindowBP"] == 4_000
    assert any("hitTileFloor=true" in rec.message for rec in caplog.records)

    caplog.clear()
    resUnfloored = run_rocco(
        {
            "genomeParams": {"chromSizesFile": str(sizesPath), "useBlacklist": False, "excludeForNorm": []},
            "inputParams": {"bamFiles": tBams},
            "countingParams": {"intervalSizeBP": 100, "normMethod": "RPGC", "threads": 1},
            "peakParams": {"lengthScaleBP": 2500, "scaleMultiplier": 8.0, "peakMode": None},
            "outputParams": {"outputFile": str(tmp_path / "unfloored.bed"), "writeSensitivity": False},
        }
    )
    assert resUnfloored["lengthScale"]["hitTileFloor"] is False
    assert resUnfloored["lengthScale"]["baselineWindowBP"] == 20_000
    assert not any("hitTileFloor=true" in rec.message for rec in caplog.records)


@pytest.mark.correctness
def test_dawid_skene_continuous_tile_interpolation_eliminates_block_step():
    rng = np.random.default_rng(20261232)
    m, n, stepBP = 5, 24_000, 100
    xGrid = np.linspace(0.0, 24.0 * np.pi, n)
    # add slow regional variation across 20-35 kb odd-block boundaries
    wave = 0.75 * np.sin(xGrid) + 0.45 * np.cos(0.45 * xGrid)
    mat = np.maximum(0.0, 1.8 + wave[None, :] + rng.normal(0.0, 0.35, size=(m, n)))
    for start in range(150, n - 150, 380):
        mat[:, start : start + 12] += 4.5

    probeWins = (27_000, 27_400, 27_600, 28_000)
    summ = summarizeChromosomeNullScale(
        mat,
        stepBP=stepBP,
        scaleBP=2750.0,
        baselineWindowBP=27_500,
        applyLog2p1=True,
        probeWindowsBP=probeWins,
    )
    assert summ["smoothTileWindow"] == pytest.approx(5.5, abs=1.0e-12)
    for wBP in probeWins:
        assert summ["probeSummaries"][wBP]["smoothTileWindow"] == pytest.approx(wBP / 5000.0, abs=1.0e-12)

    budgets = []
    for wBP in probeWins:
        bVal, _ = estimateDawidSkeneBudget(
            mat,
            stepBP=stepBP,
            scaleBP=2750.0,
            baselineWindowBP=wBP,
            applyLog2p1=True,
            returnDetails=True,
        )
        budgets.append(bVal)
    # verify smooth budget transition across 27500 bp step
    assert abs(budgets[2] - budgets[1]) < 0.0025

    # verify same-grid adjustment removes coarse-grid jump near primary window
    summCoarseProbe = summarizeChromosomeNullScale(
        mat,
        stepBP=stepBP,
        scaleBP=2750.0,
        baselineWindowBP=27_500,
        applyLog2p1=True,
        maxSubsample=24_000,
        probeMaxSubsample=4_000,
        probeWindowsBP=(27_400, 27_500, 27_600),
    )
    probeBuds = ROCCO_INFERENCE.finalizeProbeWindowBudgets(
        {"chr1": summCoarseProbe},
        (27_400, 27_500, 27_600),
        primaryWindowBP=27_500,
    )
    bLow = probeBuds[27_400]["chr1"]["budgetFraction"]
    bMid = probeBuds[27_500]["chr1"]["budgetFraction"]
    bHigh = probeBuds[27_600]["chr1"]["budgetFraction"]
    assert abs(bLow - bMid) < 0.0025 and abs(bHigh - bMid) < 0.0025

    # verify short chromosome bounds smoothly to maxOddTiles
    shortMat = mat[:, :800]
    shortSumm = summarizeChromosomeNullScale(
        shortMat,
        stepBP=stepBP,
        scaleBP=2750.0,
        baselineWindowBP=500_000,
        applyLog2p1=True,
    )
    assert shortSumm["smoothTileWindow"] == pytest.approx(15.0, abs=1.0e-12)

    # verify zero-boundary identity and [0, 1] thresholdBudgets
    refEntry = {
        "budgetFraction": 0.005,
        "pooledBudgetFraction": 0.005,
        "thresholdBudgets": [0.008, 0.0004, 0.0],
        "sharedBackgroundSd": 0.1,
        "replicateNullSds": [0.3, 0.3],
        "sharedBackgroundIcc": 0.2,
    }
    primaryZero = {
        **refEntry,
        "budgetFraction": 0.0,
        "pooledBudgetFraction": 0.0,
        "thresholdBudgets": [0.0005, 0.0, 0.0],
    }
    calZero = ROCCO_INFERENCE._scaleProbeBudgetToRef(
        dict(refEntry), refEntry, primaryZero, minBudget=0.001, maxBudget=0.25
    )
    assert calZero["budgetFraction"] == pytest.approx(0.0, abs=1.0e-12)
    assert calZero["thresholdBudgets"] == pytest.approx([0.0005, 0.0, 0.0], abs=1.0e-12)

    calUnclipped = ROCCO_INFERENCE._scaleProbeBudgetToRef(
        dict(refEntry), refEntry, dict(refEntry), minBudget=0.001, maxBudget=0.25
    )
    assert calUnclipped["thresholdBudgets"] == pytest.approx([0.008, 0.0004, 0.0], abs=1.0e-12)

    refZero = {**refEntry, "budgetFraction": 0.0, "pooledBudgetFraction": 0.0, "thresholdBudgets": [0.0, 0.0, 0.0]}
    calFromZeroRef = ROCCO_INFERENCE._scaleProbeBudgetToRef(
        dict(refZero), refZero, refEntry, minBudget=0.001, maxBudget=0.25
    )
    assert calFromZeroRef["budgetFraction"] == pytest.approx(0.005, abs=1.0e-12)
    assert calFromZeroRef["thresholdBudgets"] == pytest.approx([0.008, 0.0004, 0.0], abs=1.0e-12)


@pytest.mark.correctness
def test_chrom_level_rho_bg_alignment_and_small_panel_fallback():
    rng = np.random.default_rng(20261233)
    m, n, stepBP = 5, 10_000, 100
    sharedBg = rng.normal(0.0, 0.28, size=n)

    def _makeSumm(sharedScale: float, nBins: int) -> dict:
        sh = rng.normal(0.0, sharedScale, size=nBins)
        mat = np.maximum(0.0, 2.0 + sh[None, :] + rng.normal(0.0, 0.32, size=(m, nBins)))
        for start in range(150, nBins - 150, 420):
            mat[:, start : start + 10] += 5.0
        _, det = score_loci_wls(mat, interval_bp=stepBP, baseline_window_bp=20_000, return_details=True)
        return summarizeChromosomeNullScale(
            mat,
            stepBP=stepBP,
            scaleBP=2000.0,
            baselineWindowBP=20_000,
            sampleScales=det["sample_scales"],
            deadReplicates=det["dead_replicates"],
            bgReplicateVar=det["bgReplicateVarVec"],
            bgSharedVar=det["bgSharedVar"],
            glsMean=det["mean_unfloored"],
            glsStandardError=det["standard_error"],
            nBlocks=0,
            probeWindowsBP=(20_000, 21_000),
        )

    autoSums = {f"chr{i}": _makeSumm(0.30, n) for i in range(1, 6)}
    # include sex chromosome with lower ICC outside normChroms
    allSums = {**autoSums, "chrX": _makeSumm(0.05, n)}
    noisyPrior = {
        "valid": True,
        "gwLogSigVec": np.log(np.median([s["sigOutVec"] for s in autoSums.values()], axis=0)),
        "blockDispersion": 0.05,
        "sharedBackgroundIcc": 0.02,
    }

    # verify >= 4 active autosomes use chromosome weighted median over blockPrior
    finMulti = finalizeChromosomeBudgets(
        allSums,
        blockPrior=noisyPrior,
        normChroms=tuple(autoSums.keys()),
    )
    autoIccs = [autoSums[c]["sharedBackgroundIcc"] for c in autoSums]
    expectedAutoIcc = float(np.median(autoIccs))
    assert finMulti["chr1"]["sharedBackgroundIccSource"] == "chrom_autosomal_median"
    assert finMulti["chr1"]["sharedBackgroundIcc"] == pytest.approx(expectedAutoIcc, abs=1.0e-6)
    assert finMulti["chr1"]["sharedBackgroundIcc"] > 0.20

    # verify sensitivity windows stay close to primary chromosome ICC
    probeOut = ROCCO_INFERENCE.finalizeProbeWindowBudgets(
        allSums,
        (20_000, 21_000),
        primaryBlockPrior=noisyPrior,
        primaryWindowBP=20_000,
        normChroms=tuple(autoSums.keys()),
    )
    assert abs(probeOut[21_000]["chr1"]["sharedBackgroundIcc"] - finMulti["chr1"]["sharedBackgroundIcc"]) < 0.05

    # verify < 4 active chromosomes default to blockPrior
    smallSums = {"chr1": autoSums["chr1"], "chr2": autoSums["chr2"]}
    finSmall = finalizeChromosomeBudgets(smallSums, blockPrior=noisyPrior)
    assert finSmall["chr1"]["sharedBackgroundIccSource"] == "block_prior"
    assert finSmall["chr1"]["sharedBackgroundIcc"] == pytest.approx(0.02, abs=1.0e-12)

    # verify weighted median omits zero-weight entries
    assert ROCCO_INFERENCE._weightedMedian(
        np.array([1.0, 2.0, 3.0]), np.array([1.0, 0.0, 1.0])
    ) == pytest.approx(2.0, abs=1.0e-12)


@pytest.mark.correctness
def test_minority_unmappable_zero_atom_preserves_gls_null_scale_and_eb_shift():
    rng = np.random.default_rng(20261234)
    m, n, stepBP = 6, 30_000, 100
    multVec = np.full(m, 0.75, dtype=np.float64)

    def _makeChrom(zeroGapFrac: float = 0.0, depthMult: float = 1.0) -> np.ndarray:
        rawCounts = rng.poisson(2.2 * depthMult, size=(m, n)).astype(np.float64)
        for start in range(400, n - 400, 750):
            rawCounts[:, start : start + 12] += rng.poisson(18.0 * depthMult, size=(m, 12))
        mat = rawCounts * multVec[:, None]
        if zeroGapFrac > 0.0:
            # add short < 50 kb zero runs for acrocentric short-arm gaps
            nZeroBins = int(round(zeroGapFrac * n))
            pos = 500
            placed = 0
            while placed < nZeroBins and pos + 150 < n:
                runLen = min(150, nZeroBins - placed)
                mat[:, pos : pos + runLen] = 0.0
                placed += runLen
                pos += runLen + 8
        return mat

    cleanMat = _makeChrom(zeroGapFrac=0.0)
    acroMat = _makeChrom(zeroGapFrac=0.09)
    # create lower-variance chromosome across all active sites
    shiftedMat = 0.45 * _makeChrom(zeroGapFrac=0.0)

    _, detClean = score_loci_wls(
        cleanMat, interval_bp=stepBP, baseline_window_bp=20_000,
        sampleMultipliers=multVec, useShotNoise=True, return_details=True,
    )
    _, detAcro = score_loci_wls(
        acroMat, interval_bp=stepBP, baseline_window_bp=20_000,
        sampleMultipliers=multVec, useShotNoise=True, return_details=True,
    )
    # verify short zero runs keep background variance stable at x = 0
    cleanBgSd = float(np.median(detClean["bgReplicateVarVec"])) ** 0.5
    acroBgSd = float(np.median(detAcro["bgReplicateVarVec"])) ** 0.5
    assert abs(acroBgSd - cleanBgSd) / cleanBgSd < 0.12

    # verify EB keeps acrocentric chromosome near autosomal level while preserving depth offset
    summaries = {}
    for idx in range(5):
        cMat = _makeChrom(zeroGapFrac=0.0)
        _, detC = score_loci_wls(
            cMat, interval_bp=stepBP, baseline_window_bp=20_000,
            sampleMultipliers=multVec, useShotNoise=True, return_details=True,
        )
        summaries[f"chrAuto{idx}"] = summarizeChromosomeNullScale(
            cMat, stepBP=stepBP, scaleBP=2800.0, baselineWindowBP=20_000,
            sampleScales=detC["sample_scales"], deadReplicates=detC["dead_replicates"],
            bgReplicateVar=detC["bgReplicateVarVec"], bgSharedVar=detC["bgSharedVar"],
            glsMean=detC["mean_unfloored"], glsStandardError=detC["standard_error"],
            nBlocks=0,
        )
    summaries["chrAcro"] = summarizeChromosomeNullScale(
        acroMat, stepBP=stepBP, scaleBP=2800.0, baselineWindowBP=20_000,
        sampleScales=detAcro["sample_scales"], deadReplicates=detAcro["dead_replicates"],
        bgReplicateVar=detAcro["bgReplicateVarVec"], bgSharedVar=detAcro["bgSharedVar"],
        glsMean=detAcro["mean_unfloored"], glsStandardError=detAcro["standard_error"],
        nBlocks=0,
    )
    _, detShift = score_loci_wls(
        shiftedMat, interval_bp=stepBP, baseline_window_bp=20_000,
        sampleMultipliers=multVec, useShotNoise=True, return_details=True,
    )
    summaries["chrShifted"] = summarizeChromosomeNullScale(
        shiftedMat, stepBP=stepBP, scaleBP=2800.0, baselineWindowBP=20_000,
        sampleScales=detShift["sample_scales"], deadReplicates=detShift["dead_replicates"],
        bgReplicateVar=detShift["bgReplicateVarVec"], bgSharedVar=detShift["bgSharedVar"],
        glsMean=detShift["mean_unfloored"], glsStandardError=detShift["standard_error"],
        nBlocks=0,
    )
    eb = moderateChromosomeNullScales(summaries)
    assert abs(eb["perChrom"]["chrAcro"]["dBar"]) < 0.12
    assert eb["perChrom"]["chrShifted"]["dBar"] < -0.20


@pytest.mark.correctness
def test_adaptive_flat_zero_run_filter_sparse_immunity_and_large_dead_locus_recovery():
    rng = np.random.default_rng(20261235)
    stepBP = 100

    # verify 45% short < 50 kb zero gaps still recover unbiased background SD
    m6, n6 = 6, 40_000
    mult6 = np.full(m6, 0.75, dtype=np.float64)
    rawClean = rng.poisson(2.2, size=(m6, n6)).astype(np.float64)
    for start in range(400, n6 - 400, 750):
        rawClean[:, start : start + 12] += rng.poisson(18.0, size=(m6, 12))
    rawHeavy = rawClean.copy()
    pos, placed, targetZero = 200, 0, int(0.45 * n6)
    while placed < targetZero and pos + 150 < n6:
        runLen = min(150, targetZero - placed)
        rawHeavy[:, pos : pos + runLen] = 0.0
        placed += runLen
        pos += runLen + 8
    _, detClean = score_loci_wls(
        rawClean * mult6[:, None],
        interval_bp=stepBP,
        baseline_window_bp=20_000,
        sampleMultipliers=mult6,
        useShotNoise=True,
        return_details=True,
    )
    _, detHeavy = score_loci_wls(
        rawHeavy * mult6[:, None],
        interval_bp=stepBP,
        baseline_window_bp=20_000,
        sampleMultipliers=mult6,
        useShotNoise=True,
        return_details=True,
    )
    bgClean = float(np.median(detClean["bgReplicateVarVec"])) ** 0.5
    bgHeavy = float(np.median(detHeavy["bgReplicateVarVec"])) ** 0.5
    assert abs(bgHeavy - bgClean) / bgClean < 0.10

    # verify single random Poisson zeros in sparse rows stay intact
    mult3 = np.array([0.9, 1.0, 1.1], dtype=np.float64)
    nSp = 40_000
    bgSds = []
    sigMeds = []
    for lam in (0.80, 0.355, 0.350):
        rawSp = rng.poisson(lam, size=(3, nSp)).astype(np.float64)
        for start in range(400, nSp - 400, 1000):
            rawSp[:, start : start + 10] += rng.poisson(12.0, size=(3, 10))
        matSp = rawSp * mult3[:, None]
        _, detSp = score_loci_wls(
            matSp,
            interval_bp=stepBP,
            baseline_window_bp=20_000,
            sampleMultipliers=mult3,
            useShotNoise=True,
            return_details=True,
            returnCurveDetails=True,
        )
        # check zero single-bin random zeros omitted from GLS fit
        assert detSp["subIdxVec"].size == nSp
        bgSds.append(float(np.median(detSp["bgReplicateVarVec"])) ** 0.5)
        summSp = summarizeChromosomeNullScale(
            matSp,
            stepBP=stepBP,
            scaleBP=2500.0,
            baselineWindowBP=20_000,
            sampleScales=detSp["sample_scales"],
            deadReplicates=detSp["dead_replicates"],
            bgReplicateVar=detSp["bgReplicateVarVec"],
            bgSharedVar=detSp["bgSharedVar"],
            glsMean=detSp["mean_unfloored"],
            glsStandardError=detSp["standard_error"],
            nBlocks=0,
        )
        sigMeds.append(float(np.median(summSp["sigOutVec"])))
    # verify no upward variance bias and smooth continuity across low lambda
    assert bgSds[0] < 0.72
    assert abs(sigMeds[1] - sigMeds[2]) / sigMeds[2] < 0.05

    # verify dense m = 2 equal-multiplier rows keep non-zero count ties
    raw2 = rng.poisson(2.5, size=(2, 20_000)).astype(np.float64)
    for start in range(400, 19_600, 1000):
        raw2[:, start : start + 10] += rng.poisson(15.0, size=(2, 10))
    _, det2 = score_loci_wls(
        raw2,
        interval_bp=stepBP,
        baseline_window_bp=20_000,
        sampleMultipliers=np.ones(2, dtype=np.float64),
        useShotNoise=True,
        return_details=True,
        returnCurveDetails=True,
    )
    assert det2["subIdxVec"].size == 20_000


@pytest.mark.correctness
def test_cOrderStats_select_median_quantiles_and_adversarial_inputs():
    from rocco import _cOrderStats

    rng = np.random.default_rng(20261212)

    def makeAntiMed3(n):
        arr = np.empty(n, dtype=np.float64)
        half = n // 2
        idx = np.arange(half, dtype=np.float64)
        arr[0 : 2 * half : 2] = idx + 1.0
        arr[1 : 2 * half : 2] = half + idx + 1.0
        if (n & 1) == 1:
            arr[n - 1] = float(n)
        for i in range(half):
            j = half + (i // 2)
            arr[i], arr[j] = arr[j], arr[i]
        return arr

    # cover insertion (<=16), med3 (17-63), ninther (64-600), and Floyd-Rivest (>600)
    for n in (1, 2, 3, 5, 15, 16, 17, 63, 64, 65, 599, 600, 601, 2048):
        patterns = [
            rng.normal(loc=3.0, scale=10.0, size=n),
            np.arange(n, dtype=np.float64),
            np.arange(n, 0, -1, dtype=np.float64),
            np.full(n, 4.25, dtype=np.float64),
            np.where(rng.random(n) < 0.90, 0.0, rng.integers(1, 6, size=n).astype(np.float64)),
            makeAntiMed3(n),
        ]
        # include a clustered-band input that forces slow Floyd-Rivest shrinkage into BFPRT
        if n >= 601:
            adv = np.arange(n, dtype=np.float64) + 1.0e9
            mid = n // 2
            band = min(200, n // 4)
            adv[mid - band : mid + band] = np.arange(2 * band, dtype=np.float64)
            patterns.append(adv)

        for arr in patterns:
            sortedArr = np.sort(arr)
            ranks = range(n) if n <= 17 else (0, 1, n // 4, n // 2, n - 2, n - 1)
            for rank in ranks:
                val, partVec = _cOrderStats.selectNth1d(arr, rank)
                assert val == sortedArr[rank]
                assert partVec[rank] == sortedArr[rank]
                if rank > 0:
                    assert np.all(partVec[:rank] <= val)
                if rank + 1 < n:
                    assert np.all(partVec[rank + 1 :] >= val)

            med = _cOrderStats.median1d(arr)
            refMed = float(np.median(arr))
            assert med == pytest.approx(refMed, rel=1.0e-13, abs=1.0e-13)

            for p in (0.0, 0.1, 0.125, 0.5, 0.7, 0.9, 1.0):
                qVal = _cOrderStats.quantile1d(arr, p)
                refQ = float(np.quantile(arr, p))
                assert qVal == pytest.approx(refQ, rel=1.0e-12, abs=1.0e-12)
                pVal = _cOrderStats.percentile1d(arr, p * 100.0)
                assert pVal == pytest.approx(refQ, rel=1.0e-12, abs=1.0e-12)

            # sorted multi-quantile (17 strata edges) and >64 unsorted quantiles with ties
            sortedProbs = np.linspace(0.0, 1.0, 17)
            gotSorted = _cOrderStats.quantiles1d(arr, sortedProbs)
            refSorted = np.quantile(arr, sortedProbs)
            assert np.allclose(gotSorted, refSorted, rtol=1.0e-12, atol=1.0e-12)

            unsortedProbs = rng.uniform(0.0, 1.0, size=80)
            unsortedProbs[0] = 1.0
            unsortedProbs[1] = 0.0
            unsortedProbs[2:6] = 0.5
            gotUnsorted = _cOrderStats.quantiles1d(arr, unsortedProbs)
            refUnsorted = np.quantile(arr, unsortedProbs)
            assert np.allclose(gotUnsorted, refUnsorted, rtol=1.0e-12, atol=1.0e-12)

    assert _cOrderStats.quantiles1d(np.array([1.0, 2.0]), np.empty(0, dtype=np.float64)).size == 0
    assert _cOrderStats.median1d(np.array([1.0e308, 1.0e308])) == 1.0e308
    assert _cOrderStats.median1d(np.array([-1.0e308, 1.0e308])) == 0.0

    # check exact division by 100 on integer percentile boundaries
    stepArr = np.zeros(101, dtype=np.float64)
    stepArr[58:] = 1.0e15
    assert _cOrderStats.percentile1d(stepArr, 57.0) == 0.0
    for pctInt in range(0, 101):
        arrJump = np.zeros(101, dtype=np.float64)
        if pctInt + 1 < 101:
            arrJump[pctInt + 1 :] = 1.0e15
        assert _cOrderStats.percentile1d(arrJump, float(pctInt)) == float(np.percentile(arrJump, float(pctInt)))

    # check subnormal midpoint without double rounding and mixed signed zeros
    ulp1 = float(np.nextafter(0.0, 1.0))
    ulp2 = float(np.nextafter(ulp1, 1.0))
    ulp3 = float(np.nextafter(ulp2, 1.0))
    assert _cOrderStats.median1d(np.array([ulp2, ulp3], dtype=np.float64)) == float(
        np.median(np.array([ulp2, ulp3], dtype=np.float64))
    )
    assert _cOrderStats.median1d(np.array([-0.0, 0.0, -ulp1, ulp1], dtype=np.float64)) == 0.0

    # check extreme quantile spacing with >64 duplicates
    extProbs = np.concatenate(
        [
            np.array([0.0, 1.0e-15, 1.0e-15, 0.5, 0.5, 1.0 - 1.0e-15, 1.0]),
            rng.uniform(0.0, 1.0, size=80),
        ]
    )
    rng.shuffle(extProbs)
    bigVec = rng.normal(size=2000)
    assert np.allclose(
        _cOrderStats.quantiles1d(bigVec, extProbs),
        np.quantile(bigVec, extProbs),
        rtol=1.0e-12,
        atol=1.0e-12,
    )

    with pytest.raises(ValueError):
        _cOrderStats.selectNth1d(np.array([1.0, 2.0]), 2)
    with pytest.raises(ValueError):
        _cOrderStats.selectNth1d(np.array([1.0, 2.0]), -1)
    with pytest.raises(ValueError):
        _cOrderStats.median1d(np.empty(0, dtype=np.float64))
    with pytest.raises(ValueError):
        _cOrderStats.quantile1d(np.array([1.0, 2.0]), 1.1)
    with pytest.raises(ValueError):
        _cOrderStats.percentile1d(np.array([1.0, 2.0]), -0.5)
    with pytest.raises(ValueError):
        _cOrderStats.quantiles1d(np.array([1.0, 2.0]), np.array([0.2, 1.5]))


@pytest.mark.correctness
def test_cOrderStats_moving_median_modes_masks_and_gls_strata_parity():
    from rocco import _chain_dp, _gls, _cOrderStats

    rng = np.random.default_rng(20261213)
    for n in (1, 2, 3, 5, 16, 45):
        vals = np.where(rng.random(n) < 0.35, 0.0, rng.normal(size=n))
        mask = rng.random(n) > 0.30
        if n >= 16:
            mask[4:10] = False
        valsWithNan = vals.copy()
        valsWithNan[~mask] = np.nan
        validTot = int(np.count_nonzero(mask))
        rowFallback = float(np.median(vals[mask])) if validTot > 0 else 0.0

        for w in (1, 3, 5, 11):
            half = w // 2
            # padvalue unmasked
            gotPad = _cOrderStats.rollingMedian1d(vals, w, endMode="padvalue")
            refPad = np.empty(n, dtype=np.float64)
            for i in range(n):
                idx = np.clip(np.arange(i - half, i + half + 1), 0, n - 1)
                refPad[i] = float(np.median(vals[idx]))
            assert np.allclose(gotPad, refPad, rtol=0.0, atol=1.0e-13)

            # padvalue masked with NaN in excluded bins
            gotPadMask = _cOrderStats.rollingMedian1d(
                valsWithNan, w, validMask=mask, endMode="padvalue"
            )
            refPadMask = np.empty(n, dtype=np.float64)
            for i in range(n):
                idx = np.clip(np.arange(i - half, i + half + 1), 0, n - 1)
                sub = vals[idx][mask[idx]]
                refPadMask[i] = (
                    0.0 if validTot == 0 else (float(np.median(sub)) if sub.size > 0 else rowFallback)
                )
            assert np.allclose(gotPadMask, refPadMask, rtol=0.0, atol=1.0e-13)

            if w <= n:
                gotExt = _cOrderStats.rollingMedian1d(
                    valsWithNan, w, validMask=mask, endMode="edge_extend"
                )
                got2d = _cOrderStats.rolling_median_baseline(
                    valsWithNan[None, :], w, valid_mask=mask
                )
                gotCompat = _chain_dp.rolling_median_baseline(
                    valsWithNan[None, :], w, valid_mask=mask
                )
                assert np.allclose(got2d[0], gotExt, rtol=0.0, atol=1.0e-13)
                assert np.allclose(gotCompat[0], gotExt, rtol=0.0, atol=1.0e-13)

    # all-masked track produces zero background
    allFalse = np.zeros(11, dtype=bool)
    nanRow = np.full((2, 11), np.nan, dtype=np.float64)
    assert np.all(_cOrderStats.rolling_median_baseline(nanRow, 5, valid_mask=allFalse) == 0.0)

    with pytest.raises(ValueError):
        _cOrderStats.rollingMedian1d(np.ones(5), 4, endMode="padvalue")
    with pytest.raises(ValueError):
        _cOrderStats.rollingMedian1d(np.ones(5), 7, endMode="edge_extend")
    with pytest.raises(ValueError):
        _cOrderStats.rollingMedian1d(np.ones(5), 3, endMode="unknown")

    # reject non-finite values on unmasked bins
    validNan = np.array([1.0, 2.0, np.nan, 4.0, 5.0], dtype=np.float64)
    allTrue = np.ones(5, dtype=bool)
    with pytest.raises(ValueError):
        _cOrderStats.rollingMedian1d(validNan, 3, validMask=allTrue, endMode="edge_extend")
    with pytest.raises(ValueError):
        _cOrderStats.rolling_median_baseline(validNan[None, :], 3, valid_mask=allTrue)
    validInf = np.array([1.0, np.inf, 3.0, 4.0, 5.0], dtype=np.float64)
    with pytest.raises(ValueError):
        _cOrderStats.rollingMedian1d(validInf, 3, validMask=allTrue, endMode="padvalue")

    # check _assignIntensityStrata and _estimateBgSharedVar validation
    with pytest.raises(ValueError):
        _gls._assignIntensityStrata(np.array([np.nan, 1.0, 2.0, 3.0]))
    with pytest.raises(ValueError):
        _gls._estimateBgSharedVar(np.arange(10, dtype=np.float64), np.arange(3, dtype=np.float64))
    with pytest.raises(ValueError):
        _gls._estimateBgSharedVar(np.array([np.nan, 1.0, 2.0]), np.array([0.1, 0.2, 0.3]))

    # check _assignIntensityStrata parity with NumPy quantiles and medians
    for xSub in (
        rng.normal(size=5000),
        rng.normal(size=400)[::2],
        np.where(rng.random(5000) < 0.7, 0.0, rng.exponential(2.0, size=5000)),
        np.full(200, 1.5, dtype=np.float64),
        np.array([3.25], dtype=np.float64),
    ):
        innerVec, stSubVec, centersVec, k = _gls._assignIntensityStrata(xSub, nStrata=16)
        qsVec = np.linspace(0.0, 1.0, 17)
        refEdges = np.unique(np.quantile(xSub, qsVec))
        if refEdges.size < 3:
            assert k == 1
            assert innerVec.size == 0
            assert np.all(stSubVec == 0)
            assert centersVec[0] == pytest.approx(float(np.median(xSub)), abs=1.0e-13)
        else:
            refInner = refEdges[1:-1]
            refSt = np.digitize(xSub, refInner, right=False)
            refK = refInner.size + 1
            refCenters = np.array(
                [
                    float(np.median(xSub[refSt == s]))
                    if np.any(refSt == s)
                    else float(0.5 * (refEdges[s] + refEdges[s + 1]))
                    for s in range(refK)
                ],
                dtype=np.float64,
            )
            refCenters = np.maximum.accumulate(refCenters)
            assert k == refK
            assert np.allclose(innerVec, refInner, rtol=1.0e-12, atol=1.0e-12)
            assert np.array_equal(stSubVec, refSt)
            assert np.allclose(centersVec, refCenters, rtol=1.0e-12, atol=1.0e-12)


@pytest.mark.correctness
def test_causal_dead_locus_detector_sparse_wide_fragments_and_narrow_runs():
    from rocco import _gls

    rng = np.random.default_rng(20261213)

    # verify 0% false dead-locus masking on clean sparse broad-domain tracks
    for m in (4, 8, 16):
        n = 24_000
        rawMat = rng.poisson(0.005, size=(m, n)).astype(np.float64)
        for start in range(0, n - 40, 100):
            rawMat[:, start : start + 35] += rng.poisson(2.5, size=(m, 35))
        yMat = np.log2(rawMat + 1.0)
        baseMat = np.zeros_like(yMat)
        deadMask = _gls.detectDeadLociC(yMat - baseMat, baselinesMat=baseMat, stepBP=50)
        assert not np.any(deadMask)

    # verify 0% false masking on zero-background tracks with 50-bin peaks
    for m in (2, 4):
        n = 24_000
        rawZero = np.zeros((m, n), dtype=np.float64)
        for start in range(500, n - 50, 1000):
            rawZero[:, start : start + 50] = 3.0 + rng.exponential(1.0, size=(m, 50))
        _, detZero = score_loci_wls(rawZero, interval_bp=50, return_details=True)
        assert not np.any(detZero["deadLocusMask"])

    # verify wide fragments stay clean without dead runs and recover 15 kb dead loci
    for fragWidth in (3, 6):
        n = 32_000
        m = 4
        rawWide = np.zeros((m, n), dtype=np.float64)
        for r in range(m):
            starts = rng.poisson(0.10, size=n)
            cs = np.cumsum(np.concatenate([[0], starts]))
            rawWide[r] = cs[1:] - np.concatenate(
                [np.zeros(fragWidth - 1, dtype=cs.dtype), cs[:-fragWidth]]
            )
        yWide = np.log2(rawWide + 1.0)
        baseWide = np.zeros_like(yWide)
        deadClean = _gls.detectDeadLociC(yWide - baseWide, baselinesMat=baseWide, stepBP=50)
        assert not np.any(deadClean)

        rawWideDead = rawWide.copy()
        truthDead = np.zeros(n, dtype=bool)
        for k in range(25):
            st = (k + 1) * (n // 26) - 150
            en = min(n, st + 300)
            truthDead[st:en] = True
            rawWideDead[:, st:en] = 0.0
        yWideDead = np.log2(rawWideDead + 1.0)
        deadWide = _gls.detectDeadLociC(yWideDead - baseWide, baselinesMat=baseWide, stepBP=50)
        assert float(np.mean(deadWide[truthDead])) >= 0.99
        assert float(np.mean(deadWide[~truthDead])) < 0.01

    # verify narrow 5 kb dead runs recover unbiased variance when z < 0 inside run
    nNar = 32_000
    rawNarClean = rng.poisson(2.2, size=(6, nNar)).astype(np.float64)
    rawNarDead = rawNarClean.copy()
    truthNar = np.zeros(nNar, dtype=bool)
    for st in range(3000, nNar - 3000, 3500):
        truthNar[st : st + 100] = True
        rawNarDead[:, st : st + 100] = 0.0
    _, detNarClean = score_loci_wls(
        rawNarClean, interval_bp=50, baseline_window_bp=25_000, return_details=True
    )
    _, detNarDead = score_loci_wls(
        rawNarDead, interval_bp=50, baseline_window_bp=25_000, return_details=True
    )
    assert float(np.mean(detNarDead["deadLocusMask"][truthNar])) == 1.0
    assert float(np.mean(detNarDead["deadLocusMask"][~truthNar])) == 0.0
    sdNarClean = float(np.median(detNarClean["bgReplicateVarVec"])) ** 0.5
    sdNarDead = float(np.median(detNarDead["bgReplicateVarVec"])) ** 0.5
    assert abs(sdNarDead - sdNarClean) / sdNarClean < 0.05
    assert detNarDead["bgSharedVar"] < 0.03

    # verify correlated domain tracks stay clean at coarse bin widths
    for stepBP in (100, 250):
        nDom = 24_000
        stateVec = np.zeros(nDom, dtype=bool)
        for t in range(1, nDom):
            stateVec[t] = (rng.random() < 0.90) if stateVec[t - 1] else (rng.random() < 0.10)
        rawDom = np.zeros((5, nDom), dtype=np.float64)
        rawDom[:, stateVec] = rng.poisson(3.0, size=(5, int(np.count_nonzero(stateVec))))
        rawDom[:, ~stateVec] = rng.poisson(0.05, size=(5, int(np.count_nonzero(~stateVec))))
        _, detDom = score_loci_wls(rawDom, interval_bp=stepBP, return_details=True)
        assert float(np.mean(detDom["deadLocusMask"])) < 0.01

    # verify continuity across lambda = ln 2 with 45% dead loci
    nCont = 24_000
    truthCont = np.zeros(nCont, dtype=bool)
    for k in range(9):
        truthCont[k * 2500 + 400 : k * 2500 + 1600] = True
    bgSdList = []
    for lam in (0.65, 0.69, 0.70, 0.75):
        rawCont = rng.poisson(lam, size=(6, nCont)).astype(np.float64)
        rawCont[:, truthCont] = 0.0
        _, detCont = score_loci_wls(rawCont, interval_bp=50, return_details=True)
        assert float(np.mean(detCont["deadLocusMask"][truthCont])) >= 0.99
        assert float(np.mean(detCont["deadLocusMask"][~truthCont])) < 0.005
        bgSdList.append(float(np.median(detCont["bgReplicateVarVec"])) ** 0.5)
    assert abs(bgSdList[2] - bgSdList[1]) / bgSdList[1] < 0.12

    # verify paired signed ratios stay clean on sparse tracks and mark true dead loci
    nPair = 24_000
    tMat = rng.poisson(0.15, size=(5, nPair)).astype(np.float64)
    cMat = rng.poisson(0.15, size=(5, nPair)).astype(np.float64)
    for st in range(400, nPair - 400, 900):
        tMat[:, st : st + 20] += rng.poisson(4.0, size=(5, 20))
    ratioClean = np.log2((tMat + 1.0) / (cMat + 1.0))
    _, detPairClean = score_loci_wls(
        ratioClean, interval_bp=50, applyLog2p1=False, return_details=True
    )
    assert float(np.mean(detPairClean["deadLocusMask"])) < 0.005
    tDead = tMat.copy()
    cDead = cMat.copy()
    truthPair = np.zeros(nPair, dtype=bool)
    for st in range(2400, nPair - 2400, 4800):
        truthPair[st : st + 1000] = True
        tDead[:, st : st + 1000] = 0.0
        cDead[:, st : st + 1000] = 0.0
    ratioDead = np.log2((tDead + 1.0) / (cDead + 1.0))
    _, detPairDead = score_loci_wls(
        ratioDead, interval_bp=50, applyLog2p1=False, return_details=True
    )
    assert float(np.mean(detPairDead["deadLocusMask"][truthPair])) >= 0.99
    assert float(np.mean(detPairDead["deadLocusMask"][~truthPair])) < 0.01

    # verify dead replicates do not alter dead-locus mask
    rawActive = rng.poisson(1.2, size=(3, 24_000)).astype(np.float64)
    rawActive[:, 4000:4400] = 0.0
    rawActive[:, 14000:14500] = 0.0
    rawWithDead = np.vstack([rawActive, np.zeros((1, 24_000), dtype=np.float64)])
    _, detActive = score_loci_wls(rawActive, interval_bp=50, return_details=True)
    _, detWithDead = score_loci_wls(rawWithDead, interval_bp=50, return_details=True)
    assert bool(detWithDead["dead_replicates"][3])
    assert np.array_equal(detActive["deadLocusMask"], detWithDead["deadLocusMask"])


@pytest.mark.correctness
def test_dead_locus_budget_streaming_parity_and_sparse_smoothed_invariance():
    from rocco import _budget

    rng = np.random.default_rng(20261214)

    # verify two-pass row-wise _budget dead-locus mask matches 2D GLS mask with valid gaps
    n = 30_000
    rawGap = rng.poisson(0.8, size=(5, n)).astype(np.float64)
    rawGap[:, 4000:4500] = 0.0
    rawGap[:, 14000:14800] = 0.0
    validMask = np.ones(n, dtype=bool)
    validMask[9000:9100] = False
    _, detGap = score_loci_wls(
        rawGap, interval_bp=50, valid_mask=validMask, baseline_window_bp=25_000, return_details=True
    )
    nullStream = _budget.summarizeDawidSkeneNullC(
        rawGap,
        validMask,
        np.arange(5, dtype=np.int64),
        50,
        50.0,
        1,
        25_000,
        maxSubsample=100_000,
        nBlocks=0,
        returnSubsampled=0,
        deadLocusMaskVec=None,
        computeDeadLociIfMissing=1,
        maskDeadLociInTiling=1,
    )
    assert np.array_equal(
        detGap["deadLocusMask"][validMask],
        nullStream["deadLocusDilatedEvalValidMask"],
    )

    # verify direct summarizeChromosomeNullScale stays invariant on 45% dead loci
    rawNorm = np.clip(rng.normal(3.0, 0.8, size=(6, 36_000)), 0.0, None)
    rawNormDead = rawNorm.copy()
    for k in range(8):
        st = k * 4200 + 800
        rawNormDead[:, st : st + 2000] = 0.0
    for scaleBP in (50.0, 5000.0):
        summClean = summarizeChromosomeNullScale(
            rawNorm, stepBP=50, scaleBP=scaleBP, scaleMultiplier=1.0, nBlocks=0
        )
        summDead = summarizeChromosomeNullScale(
            rawNormDead, stepBP=50, scaleBP=scaleBP, scaleMultiplier=1.0, nBlocks=0
        )
        sdRat = float(np.median(summDead["sigOutVec"] / summClean["sigOutVec"]))
        assert abs(sdRat - 1.0) < 0.08

    # verify GLS + sparse smoothed tracks omit dead loci from tieFrac and sSparse
    rawSp = rng.poisson(0.15, size=(6, 36_000)).astype(np.float64)
    rawSpDead = rawSp.copy()
    for k in range(5):
        st = k * 6500 + 1000
        rawSpDead[:, st : st + 2000] = 0.0
    _, detSpClean = score_loci_wls(rawSp, interval_bp=50, return_details=True)
    _, detSpDead = score_loci_wls(rawSpDead, interval_bp=50, return_details=True)
    summSpClean = summarizeChromosomeNullScale(
        rawSp,
        stepBP=50,
        scaleBP=5000.0,
        scaleMultiplier=1.0,
        nBlocks=0,
        sampleScales=detSpClean["sample_scales"],
        deadReplicates=detSpClean["dead_replicates"],
        bgReplicateVar=detSpClean["bgReplicateVarVec"],
        bgSharedVar=detSpClean["bgSharedVar"],
        glsMean=detSpClean["mean_unfloored"],
        glsStandardError=detSpClean["standard_error"],
        deadLocusMask=detSpClean["deadLocusMask"],
    )
    summSpDead = summarizeChromosomeNullScale(
        rawSpDead,
        stepBP=50,
        scaleBP=5000.0,
        scaleMultiplier=1.0,
        nBlocks=0,
        sampleScales=detSpDead["sample_scales"],
        deadReplicates=detSpDead["dead_replicates"],
        bgReplicateVar=detSpDead["bgReplicateVarVec"],
        bgSharedVar=detSpDead["bgSharedVar"],
        glsMean=detSpDead["mean_unfloored"],
        glsStandardError=detSpDead["standard_error"],
        deadLocusMask=detSpDead["deadLocusMask"],
    )
    assert summSpClean["smoothBins"] > 1
    spRat = float(np.median(summSpDead["sigOutVec"] / summSpClean["sigOutVec"]))
    assert abs(spRat - 1.0) < 0.10


@pytest.mark.correctness
def test_sc_params_schema_aliases_and_ignore_warn_precedence(tmp_path, caplog):
    sizesFile = tmp_path / "sc.sizes"
    sizesFile.write_text("chr1\t200000\n", encoding="utf-8")
    cfgDir = tmp_path / "cfgdir"
    cfgDir.mkdir()
    yamlMeta = cfgDir / "meta.tsv"
    yamlMeta.write_text("barcode\tdonor\tct\nBC1\td0\tT\n", encoding="utf-8")
    cwdMeta = tmp_path / "override_meta.tsv"
    cwdMeta.write_text("barcode\tdonor\tct\nBC1\td0\tT\n", encoding="utf-8")

    # verify Consenrich format alias, scParams precedence warnings, and ignore-and-warn behavior
    yamlPath = cfgDir / "sc_run.yaml"
    yamlPath.write_text(
        yaml.safe_dump(
            {
                "experimentName": "sc_alias_demo",
                "genomeParams": {"chromSizesFile": str(sizesFile), "useBlacklist": False},
                "inputParams": {
                    "samples": [
                        {
                            "name": "d0",
                            "path": str(tmp_path / "d0.bed.gz"),
                            "format": "FRAGMENTS",
                            "selectGroups": ["Legacy"],
                        },
                        {
                            "name": "d1",
                            "path": str(tmp_path / "d1.bed.gz"),
                            "sourceKind": "FRAGMENTS",
                            "format": "BAM",
                        },
                        {
                            "name": "d2",
                            "path": str(tmp_path / "d2.bed.gz"),
                            "format": "FRAGMENTS",
                        },
                    ]
                },
                "countingParams": {
                    "normMethod": "CPM",
                    "countMode": "coverage",
                    "barcodeTag": "XC",
                    "fragmentsUseReadSupport": False,
                    "selectGroups": ["Legacy"],
                    "cellMetadata": {
                        "path": str(cwdMeta),
                        "barcodeColumn": "barcode",
                        "sampleColumn": "donor",
                        "groupColumn": "ct",
                    },
                },
                "scParams": {
                    "barcodeTag": "CB",
                    "defaultCountMode": "center",
                    "fragmentsUseReadSupport": True,
                    "cellMetadata": {
                        "path": "meta.tsv",
                        "barcodeColumn": "barcode",
                        "sampleColumn": "donor",
                        "groupColumn": "ct",
                    },
                    "fits": [{"name": "T_cells", "selectGroups": ["T"]}],
                    "includeGroups": ["T"],
                },
                "outputParams": {"outputFile": str(tmp_path / "ignored.bed")},
            }
        ),
        encoding="utf-8",
    )

    with caplog.at_level(logging.WARNING, logger="rocco.config"):
        cfg = resolveConfig(yamlPath)

    assert all(sample.sourceKind == "FRAGMENTS" for sample in cfg.inputParams.samples)
    assert cfg.scParams.barcodeTag == "CB"
    assert cfg.countingParams.barcodeTag == "CB"
    assert cfg.scParams.defaultCountMode == "center"
    assert cfg.scParams.fragmentsUseReadSupport is True
    assert cfg.countingParams.fragmentsUseReadSupport is True
    assert cfg.scParams.cellMetadata["path"] == str(yamlMeta.resolve())
    assert cfg.countingParams.selectGroups is None
    assert cfg.scParams.includeGroups is None
    assert cfg.scParams.hasMultiFits is True
    assert cfg.outputParams.outputPrefix.endswith("sc_alias_demo")
    warnText = "\n".join(caplog.messages)
    assert "format" in warnText
    assert "countingParams.barcodeTag" in warnText
    assert "countingParams.cellMetadata" in warnText
    assert "countingParams.selectGroups" in warnText
    assert "outputParams.outputFile" in warnText
    assert "includeGroups" in warnText

    # verify --set scParams.cellMetadata.path resolves against cwd and mixed BAM+FRAGMENTS countMode dispatch
    prevCwd = os.getcwd()
    try:
        os.chdir(tmp_path)
        overrideCfg = resolveConfig(
            yamlPath,
            overrides=["scParams.cellMetadata.path=override_meta.tsv"],
        )
    finally:
        os.chdir(prevCwd)
    assert overrideCfg.scParams.cellMetadata["path"] == str(cwdMeta.resolve())

    mixedCfg = resolveConfig(
        {
            "genomeParams": {"chromSizesFile": str(sizesFile), "useBlacklist": False},
            "inputParams": {
                "samples": [
                    {"name": "b0", "path": str(tmp_path / "b0.bam")},
                    {"name": "b1", "path": str(tmp_path / "b1.bam")},
                    {"name": "f0", "path": str(tmp_path / "f0.bed.gz")},
                ]
            },
            "countingParams": {"normMethod": "CPM", "countMode": "ffp"},
            "scParams": {"defaultCountMode": "center"},
        }
    )
    specs = {spec.sampleID: spec for spec in buildSourceSpecs(mixedCfg)}
    assert specs["b0"].countOptions.countMode == "ffp"
    assert specs["f0"].countOptions.countMode == "center"

    # verify structural validation errors for malformed fits and missing group metadata
    baseValid = {
        "genomeParams": {"chromSizesFile": str(sizesFile), "useBlacklist": False},
        "inputParams": {
            "samples": [
                {"name": "d0", "path": str(tmp_path / "d0.bed.gz")},
                {"name": "d1", "path": str(tmp_path / "d1.bed.gz")},
                {"name": "d2", "path": str(tmp_path / "d2.bed.gz")},
            ]
        },
        "scParams": {
            "cellMetadata": {
                "path": str(yamlMeta),
                "barcodeColumn": "barcode",
                "sampleColumn": "donor",
                "groupColumn": "ct",
            },
        },
    }
    with pytest.raises(ValueError, match="Duplicate fit name"):
        resolveConfig(
            {
                **baseValid,
                "scParams": {
                    **baseValid["scParams"],
                    "fits": [
                        {"name": "B_cells", "selectGroups": ["A"]},
                        {"name": "b_cells", "selectGroups": ["B"]},
                    ],
                },
            }
        )
    with pytest.raises(ValueError, match="Fit names must use"):
        resolveConfig(
            {
                **baseValid,
                "scParams": {
                    **baseValid["scParams"],
                    "fits": [{"name": "bad/name", "selectGroups": ["A"]}],
                },
            }
        )
    with pytest.raises(ValueError, match="requires `cellMetadata.groupColumn`"):
        resolveConfig(
            {
                "genomeParams": {"chromSizesFile": str(sizesFile), "useBlacklist": False},
                "inputParams": baseValid["inputParams"],
                "scParams": {"fits": "auto"},
            }
        )


@pytest.mark.correctness
def test_sc_multi_fit_fragments_screening_and_zero_rescan(tmp_path, monkeypatch):
    chromLen = 160_000
    sizesFile = tmp_path / "multi_fit.sizes"
    sizesFile.write_text(f"chr1\t{chromLen}\n", encoding="utf-8")

    rng = np.random.default_rng(20261213)
    immCenters = [20_000, 50_000, 80_000]
    matCenters = [35_000, 65_000, 110_000]
    plaCenters = [95_000, 125_000, 145_000]

    metaRows = ["barcode\tdonor_lot\tct2"]
    for idx in range(4):
        donor = f"donor{idx}"
        records: list[tuple[str, int, int, str, int]] = []
        bcImm = f"IMM_{idx}"
        bcMat1 = f"MAT1_{idx}"
        bcMat2 = f"MAT2_{idx}"
        bcPla = f"PLA_{idx}"
        bcRare = f"RARE_{idx}"

        metaRows.append(f"{bcImm}\t{donor}\tImmature B cells")
        # omit donor3 from Mature B metadata to test pass-1 screening
        if idx < 3:
            metaRows.append(f"{bcMat1}\t{donor}\tMature B cells1")
            metaRows.append(f"{bcMat2}\t{donor}\tMature B cells2")
        # keep donor3 in Plasma metadata with zero fragments to test pass-2 screening
        metaRows.append(f"{bcPla}\t{donor}\tPlasma cells")
        # keep only 2 donors for Rare_Pop to test m >= 3 fit skipping
        if idx < 2:
            metaRows.append(f"{bcRare}\t{donor}\tRare Pop")

        for center in immCenters:
            for _ in range(180):
                s = int(center + rng.normal(0.0, 100.0)) - 75
                records.append(("chr1", max(0, s), min(chromLen, s + 150), bcImm, 1))
        for bgPos in range(500, chromLen - 500, 250):
            records.append(("chr1", bgPos, bgPos + 150, bcImm, 1))

        if idx < 3:
            for center in matCenters:
                for bc in (bcMat1, bcMat2):
                    for _ in range(100):
                        s = int(center + rng.normal(0.0, 100.0)) - 75
                        records.append(("chr1", max(0, s), min(chromLen, s + 150), bc, 1))
            for bgPos in range(500, chromLen - 500, 250):
                records.append(("chr1", bgPos, bgPos + 150, bcMat1, 1))

        if idx < 3:
            for center in plaCenters:
                for _ in range(180):
                    s = int(center + rng.normal(0.0, 100.0)) - 75
                    records.append(("chr1", max(0, s), min(chromLen, s + 150), bcPla, 1))
            for bgPos in range(500, chromLen - 500, 250):
                records.append(("chr1", bgPos, bgPos + 150, bcPla, 1))

        if idx < 2:
            for bgPos in range(1000, chromLen - 1000, 500):
                records.append(("chr1", bgPos, bgPos + 150, bcRare, 1))

        _write_fragments_file(tmp_path / f"{donor}.bed.gz", records)

    metaTsv = tmp_path / "bmmc_meta.tsv"
    metaTsv.write_text("\n".join(metaRows) + "\n", encoding="utf-8")

    # track libraryTotals invocations to verify pass-1 short-circuit and zero rescan
    totalsCalls: list[tuple[str, ...]] = []
    origLibraryTotals = ccounts.Reader.libraryTotals

    def _spyLibraryTotals(self, *, chromosomes, sampleIDs=None):
        totalsCalls.append(tuple(sampleIDs) if sampleIDs is not None else tuple(self.sampleIDs))
        return origLibraryTotals(self, chromosomes=chromosomes, sampleIDs=sampleIDs)

    monkeypatch.setattr(ccounts.Reader, "libraryTotals", _spyLibraryTotals)

    outPrefix = tmp_path / "flat_out" / "bmmc_H3K4me3"
    result = run_rocco(
        {
            "experimentName": "bmmc_H3K4me3",
            "genomeParams": {
                "chromSizesFile": str(sizesFile),
                "useBlacklist": False,
                "excludeForNorm": [],
            },
            "inputParams": {"files": [str(tmp_path / "donor*.bed.gz")]},
            "countingParams": {"intervalSizeBP": 100, "normMethod": "RPGC", "threads": 1},
            "scParams": {
                "cellMetadata": {
                    "path": str(metaTsv),
                    "barcodeColumn": "barcode",
                    "sampleColumn": "donor_lot",
                    "groupColumn": "ct2",
                },
                "fits": [
                    {"name": "Immature_B", "selectGroups": ["Immature B cells"]},
                    {
                        "name": "Mature_B",
                        "selectGroups": ["Mature B cells1", "Mature B cells2"],
                    },
                    {"name": "Plasma", "selectGroups": ["Plasma cells"]},
                    {"name": "Rare_Pop", "selectGroups": ["Rare Pop"]},
                ],
            },
            "peakParams": {"budget": 0.06, "lengthScaleBP": 500},
            "outputParams": {"outputPrefix": str(outPrefix)},
        }
    )

    summaryPath = Path(result["summaryFile"])
    assert summaryPath == Path(f"{outPrefix}_singleCellFits.json")
    assert summaryPath.is_file()
    manifest = json.loads(summaryPath.read_text(encoding="utf-8"))
    byFit = {entry["fit"]: entry for entry in manifest}

    assert byFit["Immature_B"]["status"] == "completed"
    assert byFit["Immature_B"]["retainedDonors"] == ["donor0", "donor1", "donor2", "donor3"]
    assert byFit["Immature_B"]["omittedDonors"] == []

    assert byFit["Mature_B"]["status"] == "completed"
    assert byFit["Mature_B"]["retainedDonors"] == ["donor0", "donor1", "donor2"]
    assert byFit["Mature_B"]["omittedDonors"] == [
        {"donor": "donor3", "reason": "empty cell selection"}
    ]
    assert byFit["Mature_B"]["cellCounts"]["donor0"] == 2
    assert byFit["Mature_B"]["cellCounts"]["donor3"] == 0

    assert byFit["Plasma"]["status"] == "completed"
    assert byFit["Plasma"]["retainedDonors"] == ["donor0", "donor1", "donor2"]
    assert byFit["Plasma"]["omittedDonors"] == [
        {"donor": "donor3", "reason": "zero usable events"}
    ]

    assert byFit["Rare_Pop"]["status"] == "skipped"
    assert byFit["Rare_Pop"]["retainedDonors"] == ["donor0", "donor1"]
    assert "fewer than 3 retained donors" in byFit["Rare_Pop"]["reason"]

    # 3 completed fits each call libraryTotals once and Rare_Pop short-circuits before pass 2
    assert len(totalsCalls) == 3

    # confirm flat layout with no nested fit subdirectories and cell-type-specific peak recovery
    outDir = outPrefix.parent
    assert not any(child.is_dir() for child in outDir.iterdir())
    for fitName, targetCenters, otherCenters in (
        ("Immature_B", immCenters, matCenters + plaCenters),
        ("Mature_B", matCenters, immCenters + plaCenters),
        ("Plasma", plaCenters, immCenters + matCenters),
    ):
        bedPath = Path(f"{outPrefix}_{fitName}.bed")
        assert bedPath.is_file()
        assert Path(f"{outPrefix}_{fitName}.narrowPeak").is_file()
        assert Path(f"{outPrefix}_{fitName}.sensitivity.tsv").is_file()
        peaks = _load_bed_records(bedPath)
        assert sum(any(s <= c < e for _, s, e in peaks) for c in targetCenters) == len(
            targetCenters
        )
        assert not any(any(s <= c < e for _, s, e in peaks) for c in otherCenters)


@pytest.mark.correctness
def test_sc_auto_fits_h5ad_and_pseudobulks_screening(tmp_path):
    chromLen = 120_000
    binSize = 100
    nBins = chromLen // binSize
    sizesFile = tmp_path / "h5_auto.sizes"
    sizesFile.write_text(f"chr1\t{chromLen}\n", encoding="utf-8")

    rng = np.random.default_rng(7711)
    binIdx = np.arange(nBins, dtype=np.float64)
    peaksA = [200, 500, 800]
    peaksB = [350, 650, 950]

    h5CellPaths: list[Path] = []
    h5PbPaths: list[Path] = []
    for idx in range(4):
        rows = []
        obsRecords = []
        # include punctuation/case collisions to test fit name formatting
        for gIdx, (groupLabel, centers) in enumerate(
            (
                ("CD4+ T/naive", peaksA),
                ("CD4_T_naive", peaksB),
                ("Drop Me", [100]),
            )
        ):
            for cIdx in range(2):
                vec = rng.poisson(0.5, size=nBins).astype(np.float64)
                for center in centers:
                    vec += np.rint(
                        45.0 * np.exp(-0.5 * ((binIdx - center) / 3.0) ** 2)
                    )
                rows.append(vec.astype(np.int32))
                obsRecords.append({"cellType": groupLabel, "barcode": f"CELL_{gIdx}_{idx}_{cIdx}"})
        obsDf = pd.DataFrame(obsRecords).set_index("barcode")
        cellPath = tmp_path / f"donor{idx}_cells.h5ad"
        _write_h5ad_file(cellPath, {"chr1": chromLen}, binSize, {"chr1": np.vstack(rows)}, obsDf)
        h5CellPaths.append(cellPath)

        # pseudobulk H5AD: donor3 lacks group "B" to verify empty selectedBarcodes pass-1 screening
        pbRows = []
        pbObs = []
        for grp, centers in (("A", peaksA), ("B", peaksB)):
            if idx == 3 and grp == "B":
                continue
            vec = rng.poisson(1.0, size=nBins).astype(np.float64)
            for center in centers:
                vec += np.rint(60.0 * np.exp(-0.5 * ((binIdx - center) / 3.0) ** 2))
            pbRows.append(vec.astype(np.int32))
            pbObs.append({"grp": grp, "rowId": f"{grp}_{idx}"})
        pbPath = tmp_path / f"donor{idx}_pb.h5ad"
        _write_h5ad_file(
            pbPath,
            {"chr1": chromLen},
            binSize,
            {"chr1": np.vstack(pbRows)},
            pd.DataFrame(pbObs).set_index("rowId"),
        )
        h5PbPaths.append(pbPath)

    autoPrefix = tmp_path / "h5_auto"
    autoRes = run_rocco(
        {
            "experimentName": "h5_auto",
            "genomeParams": {
                "chromSizesFile": str(sizesFile),
                "useBlacklist": False,
                "excludeForNorm": [],
            },
            "inputParams": {
                "samples": [
                    {"name": f"d{i}", "path": str(h5CellPaths[i])} for i in range(4)
                ]
            },
            "countingParams": {"intervalSizeBP": binSize, "threads": 1},
            "scParams": {
                "cellMetadata": {"groupColumn": "cellType"},
                "fits": "auto",
                "excludeGroups": ["Drop Me"],
            },
            "peakParams": {"budget": 0.06, "lengthScaleBP": 400, "peakMode": None},
            "outputParams": {"outputPrefix": str(autoPrefix), "writeSensitivity": False},
        }
    )
    fitEntries = autoRes["fits"]
    assert [entry["selectGroups"] for entry in fitEntries] == [
        ["CD4+ T/naive"],
        ["CD4_T_naive"],
    ]
    assert [entry["fit"] for entry in fitEntries] == ["CD4_T_naive", "CD4_T_naive_2"]
    assert all(entry["status"] == "completed" for entry in fitEntries)
    assert all(entry["normalization"]["method"] == "CPM" for entry in fitEntries)

    # verify pseudobulk empty-selection screening (selectedCellCount is None, selectedBarcodes empty)
    pbPrefix = tmp_path / "h5_pb"
    pbRes = run_rocco(
        {
            "experimentName": "h5_pb",
            "genomeParams": {
                "chromSizesFile": str(sizesFile),
                "useBlacklist": False,
                "excludeForNorm": [],
            },
            "inputParams": {
                "samples": [
                    {
                        "name": f"d{i}",
                        "path": str(h5PbPaths[i]),
                        "matrixRows": "pseudobulks",
                    }
                    for i in range(4)
                ]
            },
            "countingParams": {"intervalSizeBP": binSize, "threads": 1},
            "scParams": {
                "cellMetadata": {"groupColumn": "grp"},
                "fits": "auto",
                "includeGroups": ["B", "MissingGroup"],
            },
            "peakParams": {"budget": 0.06, "lengthScaleBP": 400, "peakMode": None},
            "outputParams": {"outputPrefix": str(pbPrefix), "writeSensitivity": False},
        }
    )
    assert len(pbRes["fits"]) == 1
    bFit = pbRes["fits"][0]
    assert bFit["fit"] == "B"
    assert bFit["status"] == "completed"
    assert bFit["retainedDonors"] == ["d0", "d1", "d2"]
    assert bFit["omittedDonors"] == [{"donor": "d3", "reason": "empty cell selection"}]


@pytest.mark.correctness
def test_sc_multi_fit_controls_extend_slicing_and_failure_manifest(tmp_path, monkeypatch):
    chromLen = 120_000
    sizesFile = tmp_path / "bam_ctrl.sizes"
    sizesFile.write_text(f"chr1\t{chromLen}\n", encoding="utf-8")

    rng = np.random.default_rng(4242)
    centers = [25_000, 60_000, 95_000]
    treatBams: list[Path] = []
    metaRows = ["bc\tsample\tgrp"]

    for idx in range(4):
        reads: list[tuple[int, bool, int, str | None]] = []
        bcA = f"A_{idx}"
        # drop donor2 from group A to exercise per-sample extendFrom5pBP slicing
        if idx != 2:
            metaRows.append(f"{bcA}\td{idx}\tGrpA")
        for center in centers:
            for _ in range(140):
                pos = int(center + rng.normal(0.0, 90.0)) - 80
                reads.append((max(0, pos), False, 60, bcA))
        for pos in range(500, chromLen - 500, 200):
            reads.append((pos, False, 60, bcA))
        bamPath = tmp_path / f"treat_{idx}.bam"
        _write_single_end_bam(bamPath, {"chr1": chromLen}, {"chr1": reads})
        treatBams.append(bamPath)

    ctrlReads = [(pos, False, 60, "CTRL_BC") for pos in range(500, chromLen - 500, 200)]
    metaRows.append("CTRL_BC\tctrl0\tGrpA")
    ctrlBam = tmp_path / "ctrl0.bam"
    _write_single_end_bam(ctrlBam, {"chr1": chromLen}, {"chr1": ctrlReads})

    metaTsv = tmp_path / "bam_meta.tsv"
    metaTsv.write_text("\n".join(metaRows) + "\n", encoding="utf-8")

    outPrefix = tmp_path / "bam_ctrl_multi"
    res = run_rocco(
        {
            "experimentName": "bam_ctrl_multi",
            "genomeParams": {
                "chromSizesFile": str(sizesFile),
                "useBlacklist": False,
                "excludeForNorm": [],
            },
            "inputParams": {
                "samples": [
                    *({"name": f"d{i}", "path": str(treatBams[i])} for i in range(4)),
                    {"name": "ctrl0", "path": str(ctrlBam), "role": "control"},
                ]
            },
            "countingParams": {
                "intervalSizeBP": 100,
                "normMethod": "CPM",
                "bamInputMode": "reads",
                "extendFrom5pBP": [160, 170, 180, 190],
                "threads": 1,
            },
            "scParams": {
                "cellMetadata": {
                    "path": str(metaTsv),
                    "barcodeColumn": "bc",
                    "sampleColumn": "sample",
                    "groupColumn": "grp",
                },
                "fits": [{"name": "GrpA", "selectGroups": ["GrpA"]}],
            },
            "peakParams": {"budget": 0.06, "lengthScaleBP": 400, "peakMode": None},
            "outputParams": {"outputPrefix": str(outPrefix), "writeSensitivity": False},
        }
    )
    fitA = res["fits"][0]
    assert fitA["status"] == "completed"
    assert fitA["retainedDonors"] == ["d0", "d1", "d3"]
    assert fitA["omittedDonors"] == [{"donor": "d2", "reason": "empty cell selection"}]
    peaks = _load_bed_records(fitA["outputFile"])
    assert sum(any(s <= c < e for _, s, e in peaks) for c in centers) == len(centers)

    # verify failed fit flushes status="failed" and error message to singleCellFits.json
    def _boom(*args, **kwargs):
        raise RuntimeError("injected fit failure")

    monkeypatch.setattr(ROCCO_IMPL, "_run_single_rocco", _boom)
    failPrefix = tmp_path / "bam_fail"
    with pytest.raises(RuntimeError, match="injected fit failure"):
        run_rocco(
            {
                "experimentName": "bam_fail",
                "genomeParams": {
                    "chromSizesFile": str(sizesFile),
                    "useBlacklist": False,
                    "excludeForNorm": [],
                },
                "inputParams": {
                    "samples": [
                        *({"name": f"d{i}", "path": str(treatBams[i])} for i in range(4)),
                        {"name": "ctrl0", "path": str(ctrlBam), "role": "control"},
                    ]
                },
                "countingParams": {"intervalSizeBP": 100, "normMethod": "CPM", "threads": 1},
                "scParams": {
                    "cellMetadata": {
                        "path": str(metaTsv),
                        "barcodeColumn": "bc",
                        "sampleColumn": "sample",
                        "groupColumn": "grp",
                    },
                    "fits": [{"name": "GrpA", "selectGroups": ["GrpA"]}],
                },
                "outputParams": {"outputPrefix": str(failPrefix), "writeSensitivity": False},
            }
        )
    failManifest = json.loads(
        Path(f"{failPrefix}_singleCellFits.json").read_text(encoding="utf-8")
    )
    assert failManifest[0]["status"] == "failed"
    assert "injected fit failure" in failManifest[0]["error"]


@pytest.mark.correctness
def test_sparse_block_prior_pools_log_divisor_and_sparse_scale():
    import warnings
    from rocco.inference import (
        aggregateBlockPrior,
        resolveCalibrationLogDivisor,
        summarizeCalibrationBlock,
    )

    rng = np.random.default_rng(20261236)
    m, stepBP, scaleBP, winBP = 4, 100, 3500.0, 28_000
    nBlocks, blockBins, trimBins = 48, 1120, 140
    nFull = nBlocks * blockBins

    # build sparse RPGC-scaled matrix with q10(pos) > 2 and consensus peaks
    rawCountsMat = rng.poisson(0.012, size=(m, nFull)).astype(np.float64)
    for pos in range(250, nFull - 250, 900):
        rawCountsMat[:, pos : pos + 8] += rng.poisson(2.4, size=(m, 8))
    rpgcScaleVec = np.array([26.0, 22.0, 38.0, 20.0], dtype=np.float64)
    fullMat = rawCountsMat * rpgcScaleVec[:, None]

    calBlocks = [
        {
            "normMatrix": fullMat[:, b * blockBins : (b + 1) * blockBins],
            "validMask": np.ones(blockBins, dtype=bool),
            "interiorStart": trimBins,
            "interiorEnd": blockBins - trimBins,
            "controlsApplied": False,
        }
        for b in range(nBlocks)
    ]
    pooledLogDiv = resolveCalibrationLogDivisor(calBlocks)
    assert pooledLogDiv > 15.0

    # globally dead replicate on a dense track must not trigger logDivisor > 1
    denseMat = np.maximum(0.5, rng.normal(12.0, 1.2, size=(m, 8 * blockBins)))
    denseMat[3, :] = 0.0
    denseBlocks = [
        {
            "normMatrix": denseMat[:, b * blockBins : (b + 1) * blockBins],
            "validMask": np.ones(blockBins, dtype=bool),
            "interiorStart": trimBins,
            "interiorEnd": blockBins - trimBins,
            "controlsApplied": False,
        }
        for b in range(8)
    ]
    assert resolveCalibrationLogDivisor(denseBlocks) == pytest.approx(1.0, abs=1.0e-12)

    # compare full-chromosome null scales against pooled 4w calibration blocks
    _, detFull = score_loci_wls(
        fullMat,
        interval_bp=stepBP,
        baseline_window_bp=winBP,
        applyLog2p1=True,
        sampleMultipliers=rpgcScaleVec,
        useShotNoise=True,
        return_details=True,
    )
    summFull = summarizeChromosomeNullScale(
        fullMat,
        stepBP=stepBP,
        scaleBP=scaleBP,
        baselineWindowBP=winBP,
        applyLog2p1=True,
        sampleScales=detFull["sample_scales"],
        deadReplicates=detFull["dead_replicates"],
        bgReplicateVar=detFull["bgReplicateVarVec"],
        bgSharedVar=detFull["bgSharedVar"],
        glsMean=detFull["mean_unfloored"],
        glsStandardError=detFull["standard_error"],
        nBlocks=0,
        deadLocusMask=detFull["deadLocusMask"],
    )
    assert abs(pooledLogDiv - summFull["logDivisor"]) / summFull["logDivisor"] < 0.15

    blkSums = [
        summarizeCalibrationBlock(
            blk["normMatrix"],
            stepBP=stepBP,
            scaleBP=scaleBP,
            baselineWindowBP=winBP,
            validMask=blk["validMask"],
            interiorStart=blk["interiorStart"],
            interiorEnd=blk["interiorEnd"],
            applyLog2p1=True,
            sampleMultipliers=rpgcScaleVec,
            useShotNoise=True,
            logDivisor=pooledLogDiv,
        )
        for blk in calBlocks
    ]
    bp = aggregateBlockPrior(blkSums)
    assert bp["valid"] is True
    assert bp["logDivisor"] == pytest.approx(pooledLogDiv, rel=1.0e-12)
    gwSdsVec = np.asarray(bp["gwNullSds"], dtype=np.float64)
    assert float(np.max(np.abs(gwSdsVec - summFull["sigOutVec"]) / summFull["sigOutVec"])) < 0.20
    assert float(bp["sharedBackgroundIcc"]) < 0.05

    # locally and globally dead replicates stay finite without RuntimeWarning
    deadBlkSums = []
    for bIdx, blk in enumerate(calBlocks):
        blkMat = blk["normMatrix"].copy()
        blkMat[3, :] = 0.0
        if bIdx < 10:
            blkMat[0, :] = 0.0
        deadBlkSums.append(
            summarizeCalibrationBlock(
                blkMat,
                stepBP=stepBP,
                scaleBP=scaleBP,
                baselineWindowBP=winBP,
                validMask=blk["validMask"],
                interiorStart=blk["interiorStart"],
                interiorEnd=blk["interiorEnd"],
                applyLog2p1=True,
                sampleMultipliers=rpgcScaleVec,
                useShotNoise=True,
                logDivisor=pooledLogDiv,
            )
        )
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        bpDead = aggregateBlockPrior(deadBlkSums)
    assert [w for w in caught if issubclass(w.category, RuntimeWarning)] == []
    assert bpDead["valid"] is True and np.isnan(bpDead["gwLogSigVec"][3])
    assert np.all(np.asarray(bpDead["gwNullSds"][:3], dtype=np.float64) > 0.10)

    # dense continuous tracks match legacy sigOutVec aggregation
    denseSums = [
        summarizeCalibrationBlock(
            np.maximum(0.0, rng.normal(4.0, 0.55, size=(m, blockBins))),
            stepBP=stepBP,
            scaleBP=1500.0,
            baselineWindowBP=winBP,
            interiorStart=trimBins,
            interiorEnd=blockBins - trimBins,
            logDivisor=1.0,
        )
        for _ in range(8)
    ]
    legacyDenseSums = [{k: v for k, v in st.items() if k != "hurdleStats"} for st in denseSums]
    bpDense = aggregateBlockPrior(denseSums)
    bpLegacy = aggregateBlockPrior(legacyDenseSums)
    assert np.allclose(bpDense["gwLogSigVec"], bpLegacy["gwLogSigVec"], atol=1.0e-12)
    assert bpDense["blockDispersion"] == pytest.approx(bpLegacy["blockDispersion"], abs=1.0e-12)


@pytest.mark.correctness
def test_r3_gw_null_scale_baseline_shared_log_divisor_and_subset_invariance(tmp_path, monkeypatch):
    rng = np.random.default_rng(20261237)
    m, stepBP = 4, 100

    def _makeChromSumm(scaleMult: float, nBins: int) -> dict:
        mat = np.maximum(0.0, 2.5 + rng.normal(0.0, 0.45 * scaleMult, size=(m, nBins)))
        for pos in range(150, nBins - 150, 420):
            mat[:, pos : pos + 10] += 5.5 * scaleMult
        _, det = score_loci_wls(mat, interval_bp=stepBP, baseline_window_bp=20_000, return_details=True)
        return summarizeChromosomeNullScale(
            mat,
            stepBP=stepBP,
            scaleBP=2000.0,
            baselineWindowBP=20_000,
            sampleScales=det["sample_scales"],
            deadReplicates=det["dead_replicates"],
            bgReplicateVar=det["bgReplicateVarVec"],
            bgSharedVar=det["bgSharedVar"],
            glsMean=det["mean_unfloored"],
            glsStandardError=det["standard_error"],
            nBlocks=4,
            probeWindowsBP=(20_000, 22_000),
        )

    autoSums = {f"chr{i}": _makeChromSumm(1.0, 12_000 - 800 * i) for i in range(1, 6)}
    allSums = {**autoSums, "chrX": _makeChromSumm(0.45, 9_000)}
    corruptedPrior = {
        "valid": True,
        "gwLogSigVec": np.full(m, np.log(1.0e-3), dtype=np.float64),
        "blockDispersion": 0.0,
        "sharedBackgroundIcc": 0.98,
    }

    # >= 4 active chromosomes ignore blockPrior and preserve chrX shift
    finMulti = finalizeChromosomeBudgets(
        allSums, blockPrior=corruptedPrior, normChroms=tuple(autoSums.keys())
    )
    assert finMulti["chr1"]["ebUsedBlockPrior"] is False
    assert min(finMulti["chr1"]["replicateNullSds"]) > 0.15
    assert finMulti["chr1"]["sharedBackgroundIccSource"] == "chrom_autosomal_median"
    assert finMulti["chrX"]["ebLogNullShiftPost"] < -0.30

    probeMulti = ROCCO_INFERENCE.finalizeProbeWindowBudgets(
        allSums,
        (20_000, 22_000),
        primaryBlockPrior=corruptedPrior,
        primaryWindowBP=20_000,
        normChroms=tuple(autoSums.keys()),
    )
    assert min(probeMulti[22_000]["chr1"]["replicateNullSds"]) > 0.15

    # < 4 active chromosomes retain blockPrior
    healthyLogVec = np.log(np.median([s["sigOutVec"] for s in autoSums.values()], axis=0)) + 0.12
    healthyPrior = {
        "valid": True,
        "gwLogSigVec": healthyLogVec,
        "blockDispersion": 0.07,
        "sharedBackgroundIcc": 0.11,
    }
    for kChroms in (1, 3):
        subSums = {f"chr{i}": autoSums[f"chr{i}"] for i in range(1, kChroms + 1)}
        finSub = finalizeChromosomeBudgets(subSums, blockPrior=healthyPrior)
        assert finSub["chr1"]["ebUsedBlockPrior"] is True
        assert finSub["chr1"]["sharedBackgroundIccSource"] == "block_prior"

    # end-to-end sparse BAM check: shared logDivisor, subset parity, and CPM scan count
    chromSizes = {f"chr{i}": 240_000 for i in range(1, 6)}
    sizesFile = tmp_path / "sparse_rpgc.sizes"
    sizesFile.write_text("".join(f"{c}\t{sz}\n" for c, sz in chromSizes.items()), encoding="utf-8")
    bamPaths = []
    for rep in range(4):
        fragsByChrom = {}
        for chrom, cLen in chromSizes.items():
            frags = [(int(pos), 150, 60, 0) for pos in rng.integers(500, cLen - 500, size=30)]
            for center in range(25_000, cLen - 20_000, 30_000):
                for _ in range(int(rng.poisson(6)) + 3):
                    frags.append((int(center + rng.normal(0.0, 90.0)) - 75, 150, 60, 0))
            fragsByChrom[chrom] = frags
        bpPath = tmp_path / f"sp_{rep}.bam"
        _write_paired_bam(bpPath, chromSizes, fragsByChrom)
        bamPaths.append(str(bpPath))

    baseCfg = {
        "genomeParams": {
            "chromSizesFile": str(sizesFile),
            "useBlacklist": False,
            "excludeForNorm": [],
            "effectiveGenomeSizeBP": 100_000_000,
        },
        "inputParams": {"bamFiles": bamPaths},
        "countingParams": {"intervalSizeBP": 100, "normMethod": "RPGC", "threads": 1},
        "peakParams": {"lengthScaleBP": 2000, "peakMode": None},
    }
    resFull = run_rocco(
        {
            **baseCfg,
            "outputParams": {"outputFile": str(tmp_path / "sp_full.bed"), "writeSensitivity": True},
        }
    )
    resSub = run_rocco(
        {
            **baseCfg,
            "genomeParams": {**baseCfg["genomeParams"], "chromosomes": ["chr1"]},
            "outputParams": {"outputFile": str(tmp_path / "sp_chr1.bed"), "writeSensitivity": True},
        }
    )
    assert resFull["blockPrior"]["logDivisor"] > 2.0 and min(resFull["blockPrior"]["gwNullSds"]) > 0.10
    assert resSub["blockPrior"]["logDivisor"] > 2.0 and min(resSub["blockPrior"]["gwNullSds"]) > 0.10

    def _chr1DefaultRow(sensPath):
        df = pd.read_csv(sensPath, sep="\t")
        return df[
            (df["chrom"] == "chr1")
            & (df["axis"] == "baselineWindowBP")
            & (df["isDefault"].astype(str).str.lower() == "true")
        ].iloc[0]

    rFull = _chr1DefaultRow(resFull["sensitivityFile"])
    rSub = _chr1DefaultRow(resSub["sensitivityFile"])
    assert float(rFull["shBgToNull"]) < 0.50 and float(rSub["shBgToNull"]) < 0.50
    assert abs(float(rFull["budgetPct"]) - float(rSub["budgetPct"])) < 1.5

    # verify shared logDivisor forwarding and 2-pass (lowMemory=True) vs 1-pass (False) CPM scans
    seenLogDivs: list[float | None] = []
    sampleCalls = 0
    origSumm = ROCCO_IMPL.summarizeChromosomeNullScale
    origSample = ROCCO_IMPL.sampleCalibrationBlocks

    def _spySumm(*args, **kwargs):
        seenLogDivs.append(kwargs.get("logDivisor"))
        return origSumm(*args, **kwargs)

    def _spySample(*args, **kwargs):
        nonlocal sampleCalls
        sampleCalls += 1
        return origSample(*args, **kwargs)

    monkeypatch.setattr(ROCCO_IMPL, "summarizeChromosomeNullScale", _spySumm)
    monkeypatch.setattr(ROCCO_IMPL, "sampleCalibrationBlocks", _spySample)

    for lowMem, expectedScans in ((True, 2), (False, 1)):
        sampleCalls = 0
        seenLogDivs.clear()
        cpmRes = run_rocco(
            {
                **baseCfg,
                "countingParams": {
                    "intervalSizeBP": 100,
                    "normMethod": "CPM",
                    "lowMemory": lowMem,
                    "threads": 1,
                },
                "outputParams": {
                    "outputFile": str(tmp_path / f"cpm_{lowMem}.bed"),
                    "writeSensitivity": False,
                },
            }
        )
        assert sampleCalls == expectedScans
        bpDiv = float(cpmRes["blockPrior"]["logDivisor"])
        assert bpDiv > 2.0 and len(seenLogDivs) == 5
        assert all(ld == pytest.approx(bpDiv, rel=1.0e-12) for ld in seenLogDivs)





