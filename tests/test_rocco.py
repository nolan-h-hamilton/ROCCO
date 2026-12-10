import gzip
import importlib
import itertools
import math
import os
import subprocess
import sys
from pathlib import Path

import anndata
import ccounts
import numpy as np
import pandas as pd
import pysam
import pytest
from scipy import signal, sparse, stats
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import rocco as rocco_module
from rocco import *

TEST_DIR = Path(__file__).resolve().parent
ROCCO_CONFIG = importlib.import_module("rocco.config")
ROCCO_CONSTANTS = importlib.import_module("rocco.constants")
ROCCO_IMPL = importlib.import_module("rocco.rocco")
ROCCO_INFERENCE = importlib.import_module("rocco.inference")
ROCCO_READTRACKS = importlib.import_module("rocco.readtracks")
ROCCO_SCORES = importlib.import_module("rocco.scores")
ROCCO_VERSION = importlib.import_module("rocco._version").__version__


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
    assert details["centeringWindowBP"] == 30_000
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
def test_score_loci_wls_returns_centered_matrix():
    scores, details = score_loci_wls(
        np.array([[1.0, 3.0, 7.0], [1.2, 2.8, 6.5]]),
        interval_bp=50,
        return_details=True,
    )
    assert scores.dtype == np.float64
    assert details["centered_matrix"].dtype == np.float64
    assert np.all(np.isfinite(details["centered_matrix"]))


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
def test_masked_baseline_gap_invariance():
    sigMat = np.ones((2, 1000), dtype=np.float64)
    validMask = np.ones(1000, dtype=bool)
    validMask[400:600] = False
    sigMat[:, 400:600] = 0.0
    maskedBaseline = ROCCO_INFERENCE._rolling_median_baseline(
        sigMat,
        window_bins=101,
        valid_mask=validMask,
    )
    assert np.allclose(maskedBaseline, 1.0, atol=1.0e-12)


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

    assert ROCCO_INFERENCE._resolve_centering_window_bins(30000, 50) == 601
    assert ROCCO_INFERENCE._resolve_centering_window_bins(20000, 100) == 301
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
def test_dawid_skene_budget_cython_parity_invariants_and_edge_cases():
    from scipy import ndimage, special, stats

    def _pyRefDawidSkene(
        normMat,
        validMask,
        stepBP,
        scaleBP,
        applyLog2p1=True,
        sampleScales=None,
        deadReplicates=None,
        bgReplicateVar=None,
        bgSharedVar=None,
        glsMean=None,
        glsStandardError=None,
        zThresholds=(1.75, 2.25, 2.75),
    ):
        m, n = normMat.shape
        if deadReplicates is not None:
            liveIdxVec = np.flatnonzero(~np.asarray(deadReplicates, dtype=bool))
            activeIdxVec = liveIdxVec if liveIdxVec.size >= 3 else np.arange(m, dtype=np.int64)
        else:
            activeIdxVec = np.arange(m, dtype=np.int64)
        mAct = int(activeIdxVec.size)
        if sampleScales is not None:
            rawScalesVec = np.asarray(sampleScales, dtype=np.float64)[activeIdxVec]
            scalesActVec = np.maximum(np.where(np.isfinite(rawScalesVec), rawScalesVec, 1.0), 0.05)
        else:
            scalesActVec = np.ones(mAct, dtype=np.float64)

        subMat = normMat[activeIdxVec]
        logDivisor = 1.0
        if applyLog2p1:
            validIdxVec = np.flatnonzero(validMask)
            probeStride = max(1, (mAct * int(validIdxVec.size)) // 200_000)
            probeMat = subMat[:, validIdxVec[::probeStride]]
            posValsVec = probeMat[probeMat > 0.0]
            if float(np.mean(probeMat <= 0.0)) >= 0.05 and posValsVec.size >= 32:
                q10Val = float(np.quantile(posValsVec, 0.10))
                if q10Val > 2.0:
                    logDivisor = q10Val
        logMat = (
            np.log2((np.maximum(subMat, 0.0) / logDivisor) + 1.0)
            if applyLog2p1
            else subMat.astype(np.float64, copy=True)
        )
        baselineWindowBP = ROCCO_INFERENCE._resolveBaselineWindowBP(scaleBP, stepBP=stepBP)
        tileBins = max(1, int(5_000 // max(stepBP, 1)))
        nTiles = max(1, (n + tileBins - 1) // tileBins)
        minTileValid = min(16, max(1, (tileBins + 1) // 2))
        tileCentersVec = (np.arange(nTiles, dtype=np.float64) + 0.5) * float(tileBins)
        idxGrid = np.arange(n, dtype=np.float64)
        targetTiles = max(1, int(np.floor((float(baselineWindowBP) / float(tileBins * stepBP)) + 0.5)))
        if (targetTiles % 2) == 0:
            targetTiles += 1
        win = min(targetTiles, nTiles if (nTiles % 2 == 1) else max(1, nTiles - 1))
        outMat = np.empty_like(logMat)
        for a in range(mAct):
            row = logMat[a]
            tileVals = np.full(nTiles, np.nan, dtype=np.float64)
            for t in range(nTiles):
                i0 = t * tileBins
                i1 = min(n, i0 + tileBins)
                mSub = validMask[i0:i1]
                if np.count_nonzero(mSub) >= minTileValid:
                    tileVals[t] = float(np.median(row[i0:i1][mSub]))
            fin = np.isfinite(tileVals)
            if not np.any(fin):
                outMat[a] = row - float(np.median(row[validMask]))
                continue
            interpT = np.interp(
                np.arange(nTiles, dtype=np.float64),
                np.arange(nTiles, dtype=np.float64)[fin],
                tileVals[fin],
            )
            smoothT = (
                ndimage.median_filter(interpT, size=win, mode="nearest")
                if win >= 3
                else interpT
            )
            outMat[a] = row - np.interp(idxGrid, tileCentersVec, smoothT)
        dMat = outMat[:, validMask]
        nValid = int(dMat.shape[1])
        smoothBins = (
            1
            if scaleBP < 2600.0
            else int(np.clip(round((scaleBP / 12.0) / float(stepBP)), 1, 7))
        )
        smoothBins = min(smoothBins, nValid)
        if smoothBins > 1:
            dMat = ndimage.uniform_filter1d(dMat, size=smoothBins, axis=1, mode="nearest")

        stride = max(1, nValid // 200_000)
        dSubMat = dMat[:, ::stride]
        meanSmSubVec = np.mean(dSubMat, axis=0)
        empCrossVarSubVec = np.var(dSubMat, axis=0, ddof=1)
        medsVec = np.median(dMat, axis=1)

        useGlsMean = glsMean is not None and glsStandardError is not None and logDivisor == 1.0
        useGlsAnchors = (logDivisor == 1.0) and (bgReplicateVar is not None)
        if useGlsMean and useGlsAnchors:
            gmValid = np.asarray(glsMean, dtype=np.float64)[validMask]
            if smoothBins > 1:
                gmValid = ndimage.uniform_filter1d(gmValid, size=smoothBins, mode="nearest")
            bgTrackSubVec = gmValid[::stride]
            seSubVec = np.asarray(glsStandardError, dtype=np.float64)[validMask][::stride]
        else:
            bgTrackSubVec = meanSmSubVec
            seSubVec = None

        bgMaskSubVec = bgTrackSubVec <= float(np.quantile(bgTrackSubVec, 0.70))
        chi2Med = float(stats.chi2.ppf(0.5, mAct - 1) / float(mAct - 1))
        rawMedCross = (
            float(np.median(empCrossVarSubVec[bgMaskSubVec]))
            if np.any(bgMaskSubVec)
            else float(np.median(empCrossVarSubVec))
        )
        medCrossSm = rawMedCross / max(chi2Med, 1.0e-6)

        if bgReplicateVar is not None and logDivisor == 1.0:
            bgRepActVec = np.maximum(
                np.asarray(bgReplicateVar, dtype=np.float64)[activeIdxVec], 1.0e-5
            )
            if smoothBins <= 1:
                alphaL = 1.0
            else:
                meanUnsm = float(np.mean(bgRepActVec))
                alphaL = (
                    float(np.clip(medCrossSm / meanUnsm, 1.0 / float(smoothBins), 1.0))
                    if (meanUnsm > 1.0e-12 and medCrossSm > 0.0)
                    else 1.0 / float(smoothBins)
                )
            repVarGlsVec = bgRepActVec * alphaL
        else:
            alphaL = 1.0
            repVarGlsVec = scalesActVec * medCrossSm

        if useGlsMean and seSubVec is not None and bgReplicateVar is not None:
            seBg = seSubVec[bgMaskSubVec] if np.any(bgMaskSubVec) else seSubVec
            avgRepVar = float(np.median(seBg * seBg)) * alphaL
        else:
            avgRepVar = float(np.mean(repVarGlsVec)) / float(mAct)

        if bgSharedVar is not None and smoothBins == 1 and useGlsAnchors:
            tauBgSq = max(0.0, float(bgSharedVar))
        else:
            medSeArg = float(np.sqrt(avgRepVar)) if avgRepVar > 0.0 else 0.0
            _, _, nullMeta = estimateGaussianEmpiricalNull(
                bgTrackSubVec, maxFitLoci=None, medSe=medSeArg
            )
            bgSigAvg = float(nullMeta["rawNullScale"])
            tauBgSq = max(0.0, bgSigAvg * bgSigAvg - avgRepVar)
        zSortedVec = np.sort(np.asarray(zThresholds, dtype=np.float64))
        soloTailZ = float(np.median(zSortedVec))
        tailAlpha = float(stats.norm.sf(soloTailZ))
        posSubMat = dSubMat > (medsVec[:, None] + 1.0e-12)
        posCountSubVec = np.sum(posSubMat, axis=0)
        soloMaskVec = posCountSubVec == 1
        sigOutVec = np.empty(mAct, dtype=np.float64)
        for a in range(mAct):
            row = dMat[a]
            q125 = float(np.quantile(row, 0.125))
            sLow = (
                float((medsVec[a] - q125) / stats.norm.ppf(0.875))
                if (nValid >= 32 and medsVec[a] > q125)
                else 0.0
            )
            tieFrac = float(np.mean(np.abs(row - medsVec[a]) <= 1.0e-12))
            zeroWeight = float(min(1.0, 2.0 * tieFrac))
            posFrac = float(np.mean(posSubMat[a]))
            if zeroWeight > 0.0 and posFrac > tailAlpha:
                soloValsVec = dSubMat[a, soloMaskVec & posSubMat[a]] - medsVec[a]
                if soloValsVec.size >= 32:
                    qSolo = 1.0 - (tailAlpha / posFrac)
                    sSparse = zeroWeight * float(np.quantile(soloValsVec, qSolo) / soloTailZ)
                else:
                    sSparse = 0.0
            else:
                sSparse = 0.0
            canonicalSd = float(np.sqrt(repVarGlsVec[a] + tauBgSq)) if useGlsAnchors else sLow
            sparseGuard = sSparse if tieFrac > 0.0 else 0.0
            sigOutVec[a] = max(canonicalSd, sparseGuard, 1.0e-3)

        medNullSd = float(np.median(sigOutVec))
        rhoBg = float(np.clip((np.sqrt(tauBgSq) / medNullSd) ** 2, 0.0, 1.0)) if medNullSd > 1.0e-12 else 0.0
        zEffVec = zSortedVec * float(np.sqrt(1.0 + rhoBg))
        threshMat = medsVec[None, :] + zEffVec[:, None] * sigOutVec[None, :]
        kGrid = np.arange(mAct + 1, dtype=np.float64)
        logCombVec = (
            special.gammaln(mAct + 1)
            - special.gammaln(kGrid + 1)
            - special.gammaln(mAct - kGrid + 1)
        )
        ests = []
        for zi in range(zSortedVec.size):
            kCountsVec = np.sum(dMat > threshMat[zi, :, None], axis=0)
            histVec = np.bincount(kCountsVec, minlength=mAct + 1).astype(np.float64)
            nTot = max(float(np.sum(histVec)), 1.0)
            pObs = float(np.dot(kGrid, histVec) / (float(mAct) * nTot))
            if pObs <= 1.0e-7 or pObs >= 1.0 - 1.0e-7:
                ests.append(0.0)
                continue
            p0 = float(np.clip(pObs * 0.60, 0.001, 0.45))
            p1 = float(np.clip(max(0.75, pObs * 3.0), p0 + 0.25, 0.995))
            pi1 = float(np.clip(pObs, 0.005, 0.15))
            for _ in range(80):
                lp0 = logCombVec + kGrid * np.log(p0) + (mAct - kGrid) * np.log(1.0 - p0)
                lp1 = logCombVec + kGrid * np.log(p1) + (mAct - kGrid) * np.log(1.0 - p1)
                a0 = np.log(max(1.0 - pi1, 1.0e-6)) + lp0
                a1 = np.log(max(pi1, 1.0e-6)) + lp1
                mx = np.maximum(a0, a1)
                w0, w1 = np.exp(a0 - mx), np.exp(a1 - mx)
                r1 = w1 / (w0 + w1)
                r0 = 1.0 - r1
                s0 = max(float(np.dot(histVec, r0)), 1.0e-9)
                s1 = max(float(np.dot(histVec, r1)), 1.0e-9)
                pi1 = float(np.clip(s1 / nTot, 1.0e-6, 0.45))
                p0 = float(np.clip(np.dot(histVec * r0, kGrid) / (float(mAct) * s0), 1.0e-4, 0.45))
                p1 = float(
                    np.clip(
                        np.dot(histVec * r1, kGrid) / (float(mAct) * s1),
                        max(p0 + 0.25, 0.45),
                        0.998,
                    )
                )
            pObsC = float(np.clip(pObs, 1.0e-6, 1.0 - 1.0e-6))
            lpSingle = logCombVec + kGrid * np.log(pObsC) + (mAct - kGrid) * np.log(1.0 - pObsC)
            lp0 = logCombVec + kGrid * np.log(p0) + (mAct - kGrid) * np.log(1.0 - p0)
            lp1 = logCombVec + kGrid * np.log(p1) + (mAct - kGrid) * np.log(1.0 - p1)
            llMix = float(
                np.dot(
                    histVec,
                    np.logaddexp(
                        np.log(max(1.0 - pi1, 1.0e-6)) + lp0,
                        np.log(max(pi1, 1.0e-6)) + lp1,
                    ),
                )
            )
            llOne = float(np.dot(histVec, lpSingle))
            llGain = (llMix - llOne) / nTot
            ests.append(0.0 if (llGain < 5.0e-4 or (p1 - p0) < 0.25) else pi1)
        if not any(np.any(np.abs(dMat[a] - dMat[a, 0]) > 1.0e-12) for a in range(mAct)):
            return 0.0
        return float(np.clip(np.median(ests), 0.0025, 0.25))

    rng = np.random.default_rng(20261206)

    # exact numerical parity vs scipy/numpy reference across narrow, broad, zero-inflated, prescored, GLS, and f32/strided
    for m, n, stepBP, scaleBP, applyLog, zeroInfl, expSmooth in (
        (3, 18_000, 50, 2100.0, True, False, 1),
        (4, 18_000, 50, 6200.0, True, False, 7),
        (5, 16_000, 100, 4200.0, True, False, 4),
        (4, 20_000, 50, 1800.0, True, True, 1),
        (4, 16_000, 100, 3500.0, False, False, 3),
        (3, 4_000, 500, 5000.0, True, False, 1),
    ):
        if applyLog:
            mat = rng.poisson(0.25 if zeroInfl else 1.5, size=(m, n)).astype(np.float64)
            if not zeroInfl:
                mat += rng.uniform(0.0, 0.3, size=(m, n))
            for start in range(400, n - 400, 900):
                mat[:, start : start + 36] += rng.poisson(12.0, size=(m, 36))
        else:
            mat = rng.normal(-0.8, 0.3, size=(m, n))
            for start in range(400, n - 400, 900):
                mat[:, start : start + 36] += 4.0
        mask = np.ones(n, dtype=bool)
        mask[:250] = False
        mask[n // 2 : n // 2 + 800] = False

        refBudget = _pyRefDawidSkene(mat, mask, stepBP, scaleBP, applyLog2p1=applyLog)
        cyBudget, cyMeta = estimateDawidSkeneBudget(
            mat,
            stepBP=stepBP,
            scaleBP=scaleBP,
            validMask=mask,
            applyLog2p1=applyLog,
            returnDetails=True,
        )
        cyBudget32 = estimateDawidSkeneBudget(
            mat.astype(np.float32),
            stepBP=stepBP,
            scaleBP=scaleBP,
            validMask=mask,
            applyLog2p1=applyLog,
        )
        # strided non-contiguous view must match contiguous array
        stridedBudget = estimateDawidSkeneBudget(
            mat[:, ::2],
            stepBP=stepBP,
            scaleBP=scaleBP,
            validMask=mask[::2],
            applyLog2p1=applyLog,
        )
        contigSubBudget = estimateDawidSkeneBudget(
            np.ascontiguousarray(mat[:, ::2]),
            stepBP=stepBP,
            scaleBP=scaleBP,
            validMask=mask[::2],
            applyLog2p1=applyLog,
        )
        assert cyBudget == pytest.approx(refBudget, abs=1.0e-10)
        assert cyBudget32 == pytest.approx(refBudget, abs=1.0e-3)
        assert stridedBudget == pytest.approx(contigSubBudget, abs=1.0e-12)
        assert cyMeta["smoothBins"] == expSmooth
        assert cyMeta["budgetMethod"] == "dawid_skene_binomial"

        if applyLog:
            winBP = ROCCO_INFERENCE._resolveBaselineWindowBP(scaleBP, stepBP=stepBP)
            _, glsMeta = score_loci_wls(
                mat,
                interval_bp=stepBP,
                valid_mask=mask,
                baseline_window_bp=winBP,
                return_details=True,
            )
            refGlsBudget = _pyRefDawidSkene(
                mat,
                mask,
                stepBP,
                scaleBP,
                applyLog2p1=True,
                sampleScales=glsMeta["sample_scales"],
                deadReplicates=glsMeta["dead_replicates"],
                bgReplicateVar=glsMeta["bgReplicateVarVec"],
                bgSharedVar=glsMeta["bgSharedVar"],
                glsMean=glsMeta["mean_unfloored"],
                glsStandardError=glsMeta["standard_error"],
            )
            cyGlsBudget = estimateDawidSkeneBudget(
                mat,
                stepBP=stepBP,
                scaleBP=scaleBP,
                baselineWindowBP=winBP,
                validMask=mask,
                applyLog2p1=True,
                sampleScales=glsMeta["sample_scales"],
                deadReplicates=glsMeta["dead_replicates"],
                bgReplicateVar=glsMeta["bgReplicateVarVec"],
                bgSharedVar=glsMeta["bgSharedVar"],
                glsMean=glsMeta["mean_unfloored"],
                glsStandardError=glsMeta["standard_error"],
            )
            assert cyGlsBudget == pytest.approx(refGlsBudget, abs=1.0e-10)

    # dose-response calibration (0%, 2%, 8%, 15%) under a 750 kb GC/CNV wave (above 500 kb median window)
    nBins = 30_000
    waveVec = np.exp(0.35 * np.sin(2.0 * np.pi * np.arange(nBins) / 15_000.0))
    doses = (0.0, 0.02, 0.08, 0.15)
    estByDose = []
    for dose in doses:
        mat = rng.poisson(1.4 * waveVec[None, :], size=(4, nBins)).astype(np.float64)
        mat += rng.uniform(0.0, 0.25, size=(4, nBins))
        if dose > 0.0:
            nPeakBins = int(round(dose * nBins))
            # inject 25-bin peaks spread across track
            nPeaks = max(1, nPeakBins // 25)
            starts = np.linspace(150, nBins - 200, nPeaks, dtype=int)
            for s in starts:
                mat[:, s : s + 25] += rng.poisson(14.0, size=(4, 25))
        est = estimateDawidSkeneBudget(mat, stepBP=50, scaleBP=2000.0)
        estByDose.append(est)
    assert estByDose[0] == pytest.approx(0.0025)
    assert estByDose[0] < estByDose[1] < estByDose[2] < estByDose[3]
    for dose, est in zip(doses[1:], estByDose[1:]):
        assert dose / 1.5 <= est <= dose * 1.5

    # mesoscale 25 kb shared genomic background must not trigger fixed-quantile pinning
    nShared = 40_000
    gFieldVec = ndimage.gaussian_filter1d(rng.normal(0.0, 1.0, size=nShared), sigma=125.0, mode="reflect")
    gFieldVec = (gFieldVec - np.mean(gFieldVec)) / max(float(np.std(gFieldVec)), 1.0e-6)
    sharedRateVec = 1.6 * np.exp(0.32 * gFieldVec)
    sharedNullMat = rng.poisson(sharedRateVec[None, :], size=(4, nShared)).astype(np.float64)
    _, sharedNullGls = score_loci_wls(sharedNullMat, interval_bp=50, return_details=True)
    sharedNullEst, sharedNullMeta = estimateDawidSkeneBudget(
        sharedNullMat,
        stepBP=50,
        scaleBP=2000.0,
        bgReplicateVar=sharedNullGls["bgReplicateVarVec"],
        sampleScales=sharedNullGls["sample_scales"],
        deadReplicates=sharedNullGls["dead_replicates"],
        returnDetails=True,
    )
    assert sharedNullEst <= 0.015
    assert sharedNullMeta["sharedBackgroundSd"] > 0.05

    sharedPeakMat = sharedNullMat.copy()
    for s in np.linspace(200, nShared - 250, 32, dtype=int):
        sharedPeakMat[:, s : s + 25] += rng.poisson(14.0, size=(4, 25))
    _, sharedPeakGls = score_loci_wls(sharedPeakMat, interval_bp=50, return_details=True)
    sharedPeakEst = estimateDawidSkeneBudget(
        sharedPeakMat,
        stepBP=50,
        scaleBP=2000.0,
        bgReplicateVar=sharedPeakGls["bgReplicateVarVec"],
        sampleScales=sharedPeakGls["sample_scales"],
        deadReplicates=sharedPeakGls["dead_replicates"],
    )
    assert 0.01 <= sharedPeakEst <= 0.045

    # high-multiplier sparse CPM/RPKM tracks match unit-count occupancy without zero-cliff inflation
    cpmBaseMat = rng.poisson(0.75, size=(3, 12_000)).astype(np.float64)
    cpmNullEst, cpmNullMeta = estimateDawidSkeneBudget(
        cpmBaseMat * 140.0, stepBP=100, scaleBP=1200.0, returnDetails=True
    )
    assert cpmNullEst == pytest.approx(0.0025)
    assert float(np.median(cpmNullMeta["thresholdBudgets"])) == 0.0
    cpmPeakMat = cpmBaseMat.copy()
    for start in range(200, 11_600, 400):
        cpmPeakMat[:, start : start + 24] += rng.poisson(40.0, size=(3, 24))
    unitBud = estimateDawidSkeneBudget(cpmPeakMat, stepBP=100, scaleBP=1200.0)
    scaledCpmBud, scaledCpmMeta = estimateDawidSkeneBudget(
        cpmPeakMat * 140.0, stepBP=100, scaleBP=1200.0, returnDetails=True
    )
    assert scaledCpmMeta["logDivisor"] == pytest.approx(140.0, rel=1.0e-6)
    assert scaledCpmBud == pytest.approx(unitBud, abs=1.0e-10)

    # broad 30 kb Polycomb-like domains (10% occupancy, 3x enrichment) preserved by 500 kb median filter
    broadMat = rng.poisson(1.5, size=(4, 40_000)).astype(np.float64) + rng.uniform(
        0.0, 0.2, size=(4, 40_000)
    )
    for start in (2_000, 9_000, 16_000, 23_000, 30_000, 36_000):
        broadMat[:, start : start + 600] += rng.poisson(3.0, size=(4, 600))
    broadEst, broadMeta = estimateDawidSkeneBudget(
        broadMat, stepBP=50, scaleBP=9_000.0, returnDetails=True
    )
    assert broadMeta["smoothBins"] == 7
    assert 0.06 <= broadEst <= 0.13

    # single-replicate artifacts fail the consensus mixture gate and floor to minBudget
    artMat = rng.poisson(1.5, size=(4, 25_000)).astype(np.float64) + rng.uniform(0.0, 0.2, size=(4, 25_000))
    artMat[0, :2500] += 30.0
    artEst, artMeta = estimateDawidSkeneBudget(
        artMat, stepBP=50, scaleBP=2000.0, returnDetails=True
    )
    assert float(np.median(artMeta["thresholdBudgets"])) == 0.0
    assert artEst == pytest.approx(0.0025)

    # dead all-zero replicate in 4-rep cohort recovers true 5% consensus occupancy standalone and via GLS metadata
    deadMat = rng.poisson(1.5, size=(4, 20_000)).astype(np.float64) + rng.uniform(0.0, 0.2, size=(4, 20_000))
    for s in range(200, 19_800, 500):
        deadMat[:3, s : s + 25] += rng.poisson(15.0, size=(3, 25))
    deadMat[3, :] = 0.0
    deadEst = estimateDawidSkeneBudget(deadMat, stepBP=50, scaleBP=2000.0)
    assert 0.03 <= deadEst <= 0.08
    _, deadGls = score_loci_wls(deadMat, interval_bp=50, return_details=True)
    assert bool(deadGls["dead_replicates"][3])
    deadGlsEst, deadGlsMeta = estimateDawidSkeneBudget(
        deadMat,
        stepBP=50,
        scaleBP=2000.0,
        bgReplicateVar=deadGls["bgReplicateVarVec"],
        sampleScales=deadGls["sample_scales"],
        deadReplicates=deadGls["dead_replicates"],
        returnDetails=True,
    )
    assert deadGlsMeta["numActiveReplicates"] == 3
    assert 0.03 <= deadGlsEst <= 0.08

    # 3-replicate cohort with one dead replicate keeps all 3 replicates and handles infinite GLS scale
    dead3Mat = deadMat[[0, 1, 3], :]
    _, dead3Gls = score_loci_wls(dead3Mat, interval_bp=50, return_details=True)
    dead3Est, dead3Meta = estimateDawidSkeneBudget(
        dead3Mat,
        stepBP=50,
        scaleBP=2000.0,
        bgReplicateVar=dead3Gls["bgReplicateVarVec"],
        sampleScales=dead3Gls["sample_scales"],
        deadReplicates=dead3Gls["dead_replicates"],
        returnDetails=True,
    )
    assert dead3Meta["numActiveReplicates"] == 3
    assert np.isfinite(dead3Est) and 0.02 <= dead3Est <= 0.09

    # degenerate zero/constant/short-valid tracks stay zero
    for degMat in (
        np.zeros((3, 4000)),
        np.full((3, 4000), 3.0),
        np.repeat(np.array([[0.0], [2.0], [5.0]]), 4000, axis=1),
    ):
        assert estimateDawidSkeneBudget(degMat, stepBP=50, scaleBP=2000.0) == 0.0
    tinyMask = np.zeros(200, dtype=bool)
    tinyMask[:10] = True
    assert estimateDawidSkeneBudget(np.ones((3, 200)), validMask=tinyMask) == 0.0
    tinyNanMat = np.ones((3, 200), dtype=np.float64)
    tinyNanMat[1, 4] = np.nan
    with pytest.raises(ValueError, match="non-finite"):
        estimateDawidSkeneBudget(tinyNanMat, validMask=tinyMask)

    # large scaleBP clamps cleanly in double precision and m > 255 uses the int32 counter path
    _, hugeScaleMeta = estimateDawidSkeneBudget(
        deadMat, stepBP=50, scaleBP=1.0e15, returnDetails=True
    )
    assert hugeScaleMeta["smoothBins"] == 7
    wideMat = rng.poisson(1.5, size=(260, 2000)).astype(np.float32)
    wideMat[:, 200:300] += 15.0
    wideEst = estimateDawidSkeneBudget(wideMat, stepBP=50, scaleBP=2000.0)
    assert 0.03 <= wideEst <= 0.08

    nanMasked = rng.normal(0.0, 1.0, size=(3, 2000))
    nanMask = np.ones(2000, dtype=bool)
    nanMask[100:120] = False
    nanMasked[0, 100:120] = np.nan
    maskedVal = estimateDawidSkeneBudget(nanMasked, validMask=nanMask, applyLog2p1=False)
    assert np.isfinite(maskedVal) and 0.0025 <= maskedVal <= 0.25
    nanUnmasked = nanMasked.copy()
    nanUnmasked[0, 500] = np.nan
    with pytest.raises(ValueError, match="non-finite"):
        estimateDawidSkeneBudget(nanUnmasked, validMask=nanMask, applyLog2p1=False)

    # input validation guards on wrapper and direct Cython entry points
    with pytest.raises(ValueError, match="at least 3"):
        estimateDawidSkeneBudget(np.ones((2, 100)))
    for badKw in (
        {"stepBP": 0},
        {"scaleBP": 0.0},
        {"scaleBP": np.nan},
        {"zThresholds": ()},
        {"zThresholds": (0.0, 2.0)},
        {"zThresholds": (1.75, np.nan)},
        {"minBudget": -0.01},
        {"maxBudget": 0.0},
        {"minBudget": 0.30, "maxBudget": 0.25},
        {"validMask": np.ones(50, dtype=bool)},
        {"sampleScales": np.ones(2, dtype=np.float64)},
        {"sampleScales": np.array([1.0, 0.0, 1.0], dtype=np.float64)},
        {"sampleScales": np.array([1.0, np.inf, 1.0], dtype=np.float64)},
        {"deadReplicates": np.zeros(2, dtype=bool)},
    ):
        with pytest.raises(ValueError):
            estimateDawidSkeneBudget(np.ones((3, 100)), **badKw)
    act3Vec = np.arange(3, dtype=np.int64)
    soloAlpha = float(stats.norm.sf(2.25))
    for badSumArgs in (
        (np.ones((3, 100)), None, act3Vec, 0, 2000.0, 1, 20000, 2.25, soloAlpha),
        (np.ones((3, 100)), None, act3Vec, 50, -1.0, 1, 20000, 2.25, soloAlpha),
        (np.ones((3, 100)), None, np.array([0, 1], dtype=np.int64), 50, 2000.0, 1, 20000, 2.25, soloAlpha),
        (np.ones((3, 100)), None, np.array([0, 1, 5], dtype=np.int64), 50, 2000.0, 1, 20000, 2.25, soloAlpha),
        (np.ones((3, 100)), None, act3Vec, 50, 2000.0, 1, 0, 2.25, soloAlpha),
    ):
        with pytest.raises(ValueError):
            ROCCO_INFERENCE._budget.summarizeDawidSkeneNullC(*badSumArgs)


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
# updated ROCCO_IMPL-internal tests (budget resolution and YAML schema)
# ---------------------------------------------------------------------------


@pytest.mark.correctness
def test_resolve_budgets_scaling_explicit_override_and_zero_preservation():
    chrom_cache = {
        chrom: {
            "budgetMetadata": {
                "budgetMethod": "dawid_skene_binomial",
                "budgetFraction": frac,
                "validFraction": vfrac,
                "numLoci": 2000,
                "numValidLoci": int(round(2000 * vfrac)),
            }
        }
        for chrom, (frac, vfrac) in {
            "chr1": (0.0, 1.0),
            "chr2": (0.02, 0.75),
            "chr3": (0.12, 0.90),
            "chr4": (0.40, 1.0),
        }.items()
    }
    budgets, meta = ROCCO_IMPL._resolve_budgets(
        chrom_cache,
        {
            "budget": None,
            "scaleChromBudgets": 1.5,
            "selectionPenalty": None,
        },
    )
    assert meta["budgetMethod"] == "dawid_skene_binomial"
    # exact zero stays zero while scaled positive values clamp to [minBudget, maxBudget] and scale by validFraction
    assert budgets["chr1"]["resolvedMappableBudgetFraction"] == 0.0
    assert budgets["chr1"]["resolvedBudgetFraction"] == 0.0
    assert budgets["chr2"]["resolvedMappableBudgetFraction"] == pytest.approx(0.03)
    assert budgets["chr2"]["resolvedBudgetFraction"] == pytest.approx(0.03 * 0.75)
    assert budgets["chr4"]["resolvedMappableBudgetFraction"] == pytest.approx(0.25)
    activeChroms = [
        c for c in chrom_cache if chrom_cache[c]["budgetMetadata"]["budgetFraction"] > 0.0
    ]
    activeWeights = [chrom_cache[c]["budgetMetadata"]["numValidLoci"] for c in activeChroms]
    assert meta["genomeWideMappableBudgetFraction"] == pytest.approx(
        float(
            np.average(
                [budgets[c]["resolvedMappableBudgetFraction"] for c in activeChroms],
                weights=activeWeights,
            )
        )
    )

    # down-scaling floors positive chromosomes at minBudget while keeping exact zero at zero
    budgetsDown, _ = ROCCO_IMPL._resolve_budgets(
        chrom_cache, {"budget": None, "scaleChromBudgets": 0.05, "selectionPenalty": None}
    )
    assert budgetsDown["chr1"]["resolvedMappableBudgetFraction"] == 0.0
    assert budgetsDown["chr2"]["resolvedMappableBudgetFraction"] == pytest.approx(0.0025)
    assert budgetsDown["chr2"]["resolvedBudgetFraction"] == pytest.approx(0.0025 * 0.75)

    # explicit budget rescales proportionally over active contigs without auto bounds
    targetBudget = 0.04
    budgetsExp, metaExp = ROCCO_IMPL._resolve_budgets(
        chrom_cache,
        {
            "budget": targetBudget,
            "scaleChromBudgets": 1.0,
            "selectionPenalty": None,
        },
    )
    weightedMean = float(
        np.average(
            [budgetsExp[c]["resolvedMappableBudgetFraction"] for c in activeChroms],
            weights=activeWeights,
        )
    )
    assert weightedMean == pytest.approx(targetBudget, rel=1.0e-5)
    assert budgetsExp["chr1"]["resolvedMappableBudgetFraction"] == 0.0
    assert metaExp["genomeWideMappableBudgetFraction"] == pytest.approx(targetBudget, rel=1.0e-5)
    assert (
        ROCCO_IMPL._resolve_budgets(
            chrom_cache, {"budget": 0.001, "scaleChromBudgets": 1.0, "selectionPenalty": None}
        )[0]["chr2"]["resolvedMappableBudgetFraction"]
        < 0.0025
    )
    assert (
        ROCCO_IMPL._resolve_budgets(
            chrom_cache, {"budget": 0.35, "scaleChromBudgets": 1.0, "selectionPenalty": None}
        )[0]["chr4"]["resolvedMappableBudgetFraction"]
        > 0.25
    )

    # explicit budget on all-zero Dawid-Skene cohort applies target uniformly
    zeroCache = {
        c: {
            "budgetMetadata": {
                "budgetFraction": 0.0,
                "validFraction": 0.8,
                "numLoci": 1000,
                "numValidLoci": 800,
            }
        }
        for c in ("chr1", "chr2")
    }
    zeroExp, _ = ROCCO_IMPL._resolve_budgets(
        zeroCache,
        {"budget": 0.05, "scaleChromBudgets": 1.0, "selectionPenalty": None},
    )
    for c in zeroCache:
        assert zeroExp[c]["resolvedMappableBudgetFraction"] == pytest.approx(0.05)
        assert zeroExp[c]["resolvedBudgetFraction"] == pytest.approx(0.04)

    # mappableMask governs DP budget scaling even when staggered prescored NaNs reduce validFraction
    staggeredCache = {
        "chr1": {
            "mappableMask": np.ones(1000, dtype=bool),
            "budgetMetadata": {
                "budgetFraction": 0.0,
                "validFraction": 0.0,
                "numLoci": 1000,
                "numValidLoci": 0,
            },
        }
    }
    staggeredBudgets, _ = ROCCO_IMPL._resolve_budgets(
        staggeredCache,
        {"budget": 0.05, "scaleChromBudgets": 1.0, "selectionPenalty": None},
    )
    assert staggeredBudgets["chr1"]["resolvedMappableBudgetFraction"] == pytest.approx(0.05)
    assert staggeredBudgets["chr1"]["resolvedBudgetFraction"] == pytest.approx(0.05)


@pytest.mark.correctness
def test_solve_cached_chromosome_passes_scalar_budget_and_blacklist_floor(
    monkeypatch, tmp_path
):
    captured = {}

    def fake_solve_chrom_exact(
        scores,
        budget=None,
        gamma=0.25,
        selection_penalty=None,
        return_details=False,
    ):
        captured["scores"] = np.asarray(scores, dtype=float).copy()
        captured["budget"] = budget
        captured["gamma"] = gamma
        captured["selection_penalty"] = selection_penalty
        captured["return_details"] = return_details
        return (
            np.array([1, 0, 1, 0], dtype=np.uint8),
            12.0,
            {
                "budget_mode": "soft_selection_penalty",
                "selection_penalty": 1.5,
                "selected_count": 2,
            },
        )

    def fake_chrom_solution_to_bed(*args, **kwargs):
        captured["bed_args"] = args
        return str(tmp_path / "chr1.bed")

    monkeypatch.setattr(ROCCO_IMPL, "solve_chrom_exact", fake_solve_chrom_exact)
    monkeypatch.setattr(
        ROCCO_IMPL,
        "chrom_solution_to_bed",
        fake_chrom_solution_to_bed,
    )

    orig_scores = np.array([0.0, 1.0, 2.0, 3.0], dtype=np.float64)
    ROCCO_IMPL._CHROM_SOLVE_PROCESS_STATE = {
        "chrom_cache": {
            "chr1": {
                "scores": orig_scores,
                "intervals": np.array([0, 50, 100, 150], dtype=np.int64),
                "blacklistMask": np.array([False, True, False, False], dtype=bool),
                "gamma": 2.0,
            }
        },
        "chrom_budgets": {
            "chr1": {
                "resolvedBudgetFraction": 0.15,
            }
        },
        "selection_penalty": None,
        "min_length_bp": None,
        "run_id": "test",
        "output_dir": str(tmp_path),
    }
    try:
        chrom, objective, meta, solution, outfile = ROCCO_IMPL._solve_cached_chromosome(
            "chr1"
        )
    finally:
        ROCCO_IMPL._CHROM_SOLVE_PROCESS_STATE = None

    assert chrom == "chr1"
    assert objective == pytest.approx(12.0)
    assert meta["budget_mode"] == "soft_selection_penalty"
    assert np.array_equal(solution, np.array([1, 0, 1, 0], dtype=np.uint8))
    assert outfile == str(tmp_path / "chr1.bed")
    assert captured["scores"][1] == pytest.approx(-1.0e6)
    assert orig_scores[1] == pytest.approx(1.0)
    assert captured["budget"] == pytest.approx(0.15)
    assert captured["gamma"] == pytest.approx(2.0)
    assert captured["selection_penalty"] is None
    assert captured["return_details"] is True


@pytest.mark.correctness
def test_broad_parent_merging_uses_working_span_and_masks_blacklist(monkeypatch):
    intervals = 50 * np.arange(8, dtype=np.int64)
    weak_solution = np.array([1, 1, 0, 0, 0, 0, 1, 1], dtype=np.uint8)
    captured_weak_scores = []
    captured_penalties = []

    def fake_solve_chrom_exact(scores, *args, **kwargs):
        captured_weak_scores.append(np.asarray(scores, dtype=np.float64).copy())
        captured_penalties.append(kwargs.get("selection_penalty"))
        return (
            weak_solution,
            0.0,
            {
                "budget_mode": "manual_selection_penalty",
                "selection_penalty": float(kwargs.get("selection_penalty") or 0.0),
                "selected_count": 4,
            },
        )

    monkeypatch.setattr(ROCCO_IMPL, "solve_chrom_exact", fake_solve_chrom_exact)

    # blacklisted bin in the gap floors weak_scores to -1e6 and blocks merging
    chrom_cache_bl = {
        "chr1": {
            "solution": np.array([1, 0, 0, 0, 0, 0, 1, 0], dtype=np.uint8),
            "intervals": intervals,
            "scores": np.ones(8),
            "blacklistMask": np.array(
                [False, False, True, False, False, False, False, False], dtype=bool
            ),
            "gamma": 1.0,
            "intervalBP": 50,
            "solveMetadata": {"selectionPenalty": 2.4},
            "lengthScale": {"workingSpanIntervals": 3, "scaleBP": 300.0},
        }
    }
    records_bl, block_map_bl = ROCCO_IMPL._build_broad_parent_records(
        chrom_cache_bl,
        {"chr1": {"resolvedBudgetFraction": 0.05}},
        {
            "broadMaxGapBP": None,
            "broadMinPeakBP": 1,
        },
    )
    assert captured_weak_scores[0][2] == pytest.approx(-1.0e6)
    assert captured_penalties[0] == pytest.approx(1.2)
    assert records_bl == [("chr1", 0, 100), ("chr1", 300, 400)]
    assert block_map_bl[("chr1", 0, 100)] == [(0, 50)]
    assert block_map_bl[("chr1", 300, 400)] == [(300, 350)]

    # unenriched negative gap blocks merging while weakly positive gap within cap merges
    chrom_cache_neg = {
        "chr1": {
            "solution": np.array([1, 0, 0, 0, 0, 0, 1, 0], dtype=np.uint8),
            "intervals": intervals,
            "scores": np.array([2.0, 1.5, -0.5, -0.4, -0.4, -0.5, 2.0, 1.5]),
            "gamma": 1.0,
            "intervalBP": 50,
            "solveMetadata": {"selectionPenalty": 1.0},
            "lengthScale": {"scaleBP": 400.0},
        }
    }
    records_neg, _ = ROCCO_IMPL._build_broad_parent_records(
        chrom_cache_neg,
        {"chr1": {"resolvedBudgetFraction": 0.05}},
        {"broadMaxGapBP": None, "broadMinPeakBP": 1},
    )
    assert records_neg == [("chr1", 0, 100), ("chr1", 300, 400)]

    chrom_cache_pos = {
        "chr1": {
            "solution": np.array([1, 0, 0, 0, 0, 0, 1, 0], dtype=np.uint8),
            "intervals": intervals,
            "scores": np.array([2.0, 1.5, 0.5, 0.4, 0.4, 0.5, 2.0, 1.5]),
            "gamma": 1.0,
            "intervalBP": 50,
            "solveMetadata": {"selectionPenalty": 1.0},
            "lengthScale": {"scaleBP": 400.0},
        }
    }
    records_pos, block_map_pos = ROCCO_IMPL._build_broad_parent_records(
        chrom_cache_pos,
        {"chr1": {"resolvedBudgetFraction": 0.05}},
        {"broadMaxGapBP": None, "broadMinPeakBP": 1},
    )
    assert records_pos == [("chr1", 0, 400)]
    assert block_map_pos[("chr1", 0, 400)] == [(0, 50), (300, 350)]

    # auto broadMaxGapBP caps at 5000 bp even when scaleBP is much larger
    wide_intervals = 1000 * np.arange(10, dtype=np.int64)
    wide_weak = np.array([1, 1, 0, 0, 0, 0, 0, 0, 1, 1], dtype=np.uint8)
    monkeypatch.setattr(
        ROCCO_IMPL,
        "solve_chrom_exact",
        lambda scores, *a, **kw: (
            wide_weak,
            0.0,
            {
                "budget_mode": "manual_selection_penalty",
                "selection_penalty": 0.0,
                "selected_count": 4,
            },
        ),
    )
    chrom_cache_cap = {
        "chr1": {
            "solution": np.array([1, 0, 0, 0, 0, 0, 0, 0, 1, 0], dtype=np.uint8),
            "intervals": wide_intervals,
            "scores": np.full(10, 1.0),
            "gamma": 1.0,
            "intervalBP": 1000,
            "solveMetadata": {"selectionPenalty": 0.0},
            "lengthScale": {"scaleBP": 15000.0},
        }
    }
    records_cap, _ = ROCCO_IMPL._build_broad_parent_records(
        chrom_cache_cap,
        {"chr1": {"resolvedBudgetFraction": 0.05}},
        {"broadMaxGapBP": None, "broadMinPeakBP": 1},
    )
    assert records_cap == [("chr1", 0, 2000), ("chr1", 8000, 10000)]


# ---------------------------------------------------------------------------
# constants, config, exports, ccounts adapter, H1/H2/C3/C4, and CLI
# ---------------------------------------------------------------------------


@pytest.mark.correctness
def test_package_all_exports_resolve():
    assert rocco_module.__version__ == "1.15.0b0"
    for name in rocco_module.__all__:
        assert getattr(rocco_module, name) is not None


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
def test_config_yaml_overrides_path_resolution_and_validation(tmp_path, monkeypatch):
    cfg_dir = tmp_path / "cfg"
    cwd_dir = tmp_path / "cwd"
    cfg_dir.mkdir()
    cwd_dir.mkdir()
    sizes_file = cfg_dir / "toy.sizes"
    sizes_file.write_text("chr1\t10000\nchr2\t10000\n", encoding="utf-8")
    bl_cwd = cwd_dir / "override.bed"
    bl_cwd.write_text("chr1\t0\t500\n", encoding="utf-8")
    yaml_path = cfg_dir / "run.yaml"
    yaml_path.write_text(
        yaml.safe_dump(
            {
                "experimentName": "demo",
                "genomeParams": {
                    "chromSizesFile": "toy.sizes",
                    "chromosomes": "chr1, chr2",
                },
                "inputParams": {
                    "bamFiles": ["a.bam", "b.bam", "c.bam"],
                },
                "countingParams": {
                    "intervalSizeBP": 100,
                    "extendFrom5pBP": [150, 180, 200],
                },
                "peakParams": {
                    "peakMode": "both",
                },
                "outputParams": {
                    "outputFile": "out.bed",
                },
            }
        ),
        encoding="utf-8",
    )

    monkeypatch.chdir(cwd_dir)
    cfg = resolveConfig(
        yaml_path,
        overrides=[
            "countingParams.intervalSizeBP=50",
            "countingParams.intervalSizeBP=100",
            "genomeParams.chromosomes=chr1",
            "genomeParams.blacklistFile=override.bed",
            "outputParams.outputFile=cli_out.bed",
        ],
    )
    # rightmost --set wins while YAML paths resolve from cfg_dir and --set paths resolve from cwd
    assert cfg.countingParams.intervalSizeBP == 100
    assert cfg.genomeParams.chromosomes == ("chr1",)
    assert cfg.genomeParams.chromSizesFile == str(sizes_file.resolve())
    assert cfg.genomeParams.blacklistFile == str(bl_cwd.resolve())
    assert cfg.inputParams.samples[0].path == str((cfg_dir / "a.bam").resolve())
    assert cfg.outputParams.outputFile == str((cwd_dir / "cli_out.bed").resolve())
    assert cfg.countingParams.extendFrom5pBP == (150, 180, 200)
    assert cfg.peakParams.scorePriorDF == pytest.approx(10.0)

    # require at least 3 replicates across bamFiles, files, and samples
    for badInputs in (
        {"bamFiles": ["a.bam"]},
        {"bamFiles": ["a.bam", "b.bam"]},
        {"files": ["a.h5ad", "b.h5ad"]},
    ):
        with pytest.raises(ValueError, match="at least 3"):
            resolveConfig(
                {
                    "genomeParams": {"chromSizesFile": str(sizes_file)},
                    "inputParams": badInputs,
                }
            )

    # unknown keys, whole-section replacement, list indexing, bool numerics, unknown contigs
    with pytest.raises(ValueError, match="Unknown"):
        loadConfig({"unknownSection": {"a": 1}})
    with pytest.raises(ValueError, match="Unknown"):
        applyConfigOverrides({}, ["peakParams.notARealKey=1"])
    with pytest.raises(ValueError, match="Unknown"):
        applyConfigOverrides({}, ["genomeParams={name: hg38}"])
    with pytest.raises(ValueError, match="Unknown"):
        applyConfigOverrides({}, ["inputParams.samples[0].name=foo"])
    for bad_override in (
        "countingParams.intervalSizeBP=true",
        "peakParams.gamma=false",
        "peakParams.scorePriorDF=true",
        "genomeParams.effectiveGenomeSizeBP=true",
        "genomeParams.chromosomes=chrDoesNotExist",
        "countingParams.normMethod=BPM",
        "countingParams.extendFrom5pBP=[150]",
        "countingParams.inferFragmentLength=true",
        "countingParams.bamInputMode=fragments",
    ):
        with pytest.raises(ValueError):
            resolveConfig(yaml_path, overrides=[bad_override])


@pytest.mark.correctness
def test_config_source_kind_invariants_and_build_source_specs(tmp_path):
    sizes_file = tmp_path / "toy.sizes"
    sizes_file.write_text("chr1\t10000\n", encoding="utf-8")

    # reject RPGC on H5AD and non-mass countMode
    with pytest.raises(ValueError, match="RPGC"):
        resolveConfig(
            {
                "genomeParams": {"chromSizesFile": str(sizes_file)},
                "inputParams": {
                    "files": [
                        str(tmp_path / "a.h5ad"),
                        str(tmp_path / "b.h5ad"),
                        str(tmp_path / "c.h5ad"),
                    ]
                },
                "countingParams": {"normMethod": "RPGC"},
            }
        )
    with pytest.raises(ValueError, match="RPGC"):
        resolveConfig(
            {
                "genomeParams": {"chromSizesFile": str(sizes_file)},
                "inputParams": {
                    "files": [
                        str(tmp_path / "a.bam"),
                        str(tmp_path / "b.bam"),
                        str(tmp_path / "c.bam"),
                    ]
                },
                "countingParams": {"normMethod": "RPGC", "countMode": "center"},
            }
        )

    # reject BAM-only overrides and ffp for FRAGMENTS inputs
    for bad_counting in (
        {"minMappingQuality": 30},
        {"flagExclude": 0},
        {"bamInputMode": "reads"},
        {"countMode": "ffp", "normMethod": "CPM"},
        {"extendFrom5pBP": 150},
        {"inferFragmentLength": True},
    ):
        with pytest.raises(ValueError):
            resolveConfig(
                {
                    "genomeParams": {"chromSizesFile": str(sizes_file)},
                    "inputParams": {
                        "files": [
                            str(tmp_path / "a.fragments.tsv.gz"),
                            str(tmp_path / "b.fragments.tsv.gz"),
                            str(tmp_path / "c.fragments.tsv.gz"),
                        ]
                    },
                    "countingParams": bad_counting,
                }
            )

    # reject BEDGRAPH file paths and explicit sourceKind: BEDGRAPH
    for badInputParams in (
        {"files": [str(tmp_path / f"{x}.bedgraph") for x in ("a", "b", "c")]},
        {"files": [str(tmp_path / f"{x}.bdg.gz") for x in ("a", "b", "c")]},
        {
            "sourceKind": "BEDGRAPH",
            "files": [str(tmp_path / f"{x}.dat") for x in ("a", "b", "c")],
        },
    ):
        with pytest.raises(ValueError, match="BEDGRAPH"):
            resolveConfig(
                {
                    "genomeParams": {"chromSizesFile": str(sizes_file)},
                    "inputParams": badInputParams,
                }
            )

    # mixed BAM + FRAGMENTS keeps fragmentsUseReadSupport=False on BAM and translates selection keys
    meta_file = tmp_path / "meta.tsv"
    meta_file.write_text("barcode\tsample\tgroup\nBC1\ts1\tT\n", encoding="utf-8")
    mixed_cfg = resolveConfig(
        {
            "genomeParams": {"chromSizesFile": str(sizes_file)},
            "inputParams": {
                "samples": [
                    {
                        "name": "s1",
                        "path": str(tmp_path / "s1.bam"),
                        "selectGroups": ["T"],
                        "selectedBarcodes": ["BC1"],
                    },
                    {
                        "name": "s2",
                        "path": str(tmp_path / "s2.fragments.tsv.gz"),
                        "metadataSample": "donor2",
                    },
                    {
                        "name": "s3",
                        "path": str(tmp_path / "s3.bam"),
                        "selectGroups": ["T"],
                    },
                ]
            },
            "countingParams": {
                "fragmentsUseReadSupport": True,
                "cellMetadata": {
                    "path": str(meta_file),
                    "barcodeColumn": "barcode",
                    "sampleColumn": "sample",
                    "groupColumn": "group",
                },
            },
        }
    )
    specs = buildSourceSpecs(mixed_cfg)
    assert specs[0].sourceKind == "BAM"
    assert specs[0].countOptions.fragmentsUseReadSupport is False
    assert specs[0].selection["groups"] == ("T",)
    assert specs[0].selection["barcodes"] == ("BC1",)
    assert specs[0].selection["sampleValue"] == "s1"
    assert specs[1].sourceKind == "FRAGMENTS"
    assert specs[1].countOptions.fragmentsUseReadSupport is True
    assert specs[1].selection["sampleValue"] == "donor2"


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
def test_c3_scoring_parity_missing_contig_calibration_bh_qvalue_and_guards(tmp_path):
    chrom_len = 500_000
    chrom_sizes = {"chr1": chrom_len}
    sizes_file = tmp_path / "c3.sizes"
    sizes_file.write_text(f"chr1\t{chrom_len}\n", encoding="utf-8")

    # pure-null BAM lacking chrX/Y/M with 30% PCR duplicates (0x400) + 15% MAPQ=15 reads
    rng = np.random.default_rng(77)
    bam_paths = []
    for rep in range(2):
        frags = []
        n_total = 15_000
        starts = rng.integers(0, chrom_len - 200, size=n_total)
        for idx, start in enumerate(starts):
            u = idx / n_total
            if u < 0.30:
                frags.append((int(start), 150, 60, 0x400))
            elif u < 0.45:
                frags.append((int(start), 150, 15, 0))
            else:
                frags.append((int(start), 150, 60, 0))
        bam_path = tmp_path / f"unfiltered_null_{rep}.bam"
        _write_paired_bam(bam_path, chrom_sizes, {"chr1": frags})
        bam_paths.append(str(bam_path))

    # 200 null query intervals of 2 widths to test calibrated FPR, distinct SeedSequence, and BH qValue
    peak_file = tmp_path / "null_queries.bed"
    query_lines = []
    for idx in range(200):
        start = 500 + idx * 2400
        width = 400 if idx % 2 == 0 else 800
        query_lines.append(f"chr1\t{start}\t{start + width}\n")
    peak_file.write_text("".join(query_lines), encoding="utf-8")

    scored_out = tmp_path / "scored.narrowPeak"
    counts_out = tmp_path / "counts.tsv"
    sig_vals, bed6_scores, pvals, qvals = score_peaks(
        bam_paths,
        peak_file,
        outputFile=scored_out,
        countMatrixFile=counts_out,
        chromSizesFile=sizes_file,
        excludeForNorm=("chrX", "chrY", "chrM"),
        stepBP=100,
    )
    assert sig_vals.shape == (200,)
    assert bed6_scores.shape == (200,)
    # calibrated null FPR stays controlled (previously ~77% in v1)
    fpr = float(np.mean(pvals <= 0.05))
    assert fpr <= 0.08
    assert np.all(np.isfinite(qvals)) and np.all((qvals >= 0.0) & (qvals <= 1.0))

    rows = scored_out.read_text(encoding="utf-8").splitlines()
    assert len(rows) == 200
    for row in rows:
        cols = row.split("\t")
        assert len(cols) == 10
        assert cols[8] != "-1"
        assert np.isfinite(float(cols[8]))

    # raw_count_matrix with unaligned coordinates and stepBP=None uses safe gcd floor (>= 50)
    unaligned_peaks = tmp_path / "unaligned.bed"
    unaligned_peaks.write_text("chr1\t101\t253\nchr1\t1003\t1407\n", encoding="utf-8")
    raw_out = tmp_path / "raw_unaligned.tsv"
    raw_count_matrix(
        bam_paths,
        unaligned_peaks,
        raw_out,
        chromSizesFile=sizes_file,
        stepBP=None,
    )
    raw_df = pd.read_csv(raw_out, sep="\t", index_col=0)
    assert raw_df.shape == (2, 2)

    # q99 <= 0 guard in score_peaks_from_gls when all signals and scores are zero
    zero_out = tmp_path / "zero.narrowPeak"
    zero_track = {
        "chr1": {
            "intervals": np.arange(0, 1000, 100, dtype=np.int64),
            "binSizeBP": 100,
            "endBP": 1000,
            "scores": np.zeros(10, dtype=np.float64),
            "effectMean": np.zeros(10, dtype=np.float64),
            "blacklistMask": np.zeros(10, dtype=bool),
        }
    }
    z_sig, z_bed6, z_p, z_q = score_peaks_from_gls(
        [("chr1", 100, 300), ("chr1", 500, 700)],
        zero_track,
        outputFile=zero_out,
    )
    assert np.all(z_sig == 0.0)
    assert np.all(z_bed6 == 250)
    assert np.all(np.isfinite(z_p)) and np.all(np.isfinite(z_q))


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
def test_pipeline_bam_linear_input_defaults_both_peak_modes_and_low_memory(
    tmp_path, monkeypatch
):
    chrom_len = 160_000
    chrom_sizes = {"chr1": chrom_len}
    sizes_file = tmp_path / "bam_pipe.sizes"
    sizes_file.write_text(f"chr1\t{chrom_len}\n", encoding="utf-8")

    rng = np.random.default_rng(99)
    bam_paths = []
    for rep in range(3):
        frags = []
        for pos in range(0, chrom_len - 200, 200):
            for _ in range(int(rng.poisson(1.5))):
                frags.append((pos + int(rng.integers(0, 150)), 150, 60, 0))
        # two enriched domains per block for both narrowPeak and gappedPeak
        for domain_center in (30_000, 55_000, 105_000, 130_000):
            for _ in range(400):
                s = int(domain_center + rng.normal(0.0, 550.0)) - 75
                s = max(0, min(chrom_len - 151, s))
                frags.append((s, 150, 60, 0))
        bam_path = tmp_path / f"pipe_{rep}.bam"
        _write_paired_bam(bam_path, chrom_sizes, {"chr1": frags})
        bam_paths.append(str(bam_path))

    captured_wls = []
    real_wls = ROCCO_IMPL.score_loci_wls

    def spy_wls(matrix, **kwargs):
        captured_wls.append((np.asarray(matrix).copy(), dict(kwargs)))
        return real_wls(matrix, **kwargs)

    monkeypatch.setattr(ROCCO_IMPL, "score_loci_wls", spy_wls)

    for low_mem in (False, True):
        out_bed = tmp_path / f"pipe_lowmem_{low_mem}.bed"
        res = run_rocco(
            {
                "genomeParams": {
                    "chromSizesFile": str(sizes_file),
                    "useBlacklist": False,
                    "excludeForNorm": [],
                },
                "inputParams": {"bamFiles": bam_paths},
                "countingParams": {
                    "intervalSizeBP": 100,
                    "normMethod": "RPGC",
                    "lowMemory": low_mem,
                },
                "peakParams": {
                    "peakMode": "both",
                    "lengthScaleOptions": {"blockCount": 64},
                    "broadMinPeakBP": 500,
                },
                "outputParams": {"outputFile": str(out_bed)},
            }
        )
        assert Path(res["outputFile"]).is_file()
        assert Path(res["narrowPeakFile"]).is_file()
        assert Path(res["gappedPeakFile"]).is_file()
        assert "countsFile" not in res and "broadCountsFile" not in res
        assert not out_bed.with_suffix(".counts.tsv").exists()
        assert not out_bed.with_suffix(".broad.counts.tsv").exists()
        np_rows = Path(res["narrowPeakFile"]).read_text(encoding="utf-8").splitlines()
        assert len(np_rows) >= 2
        assert all(len(row.split("\t")) == 10 and row.split("\t")[8] != "-1" for row in np_rows)
        gp_rows = Path(res["gappedPeakFile"]).read_text(encoding="utf-8").splitlines()
        assert len(gp_rows) >= 1
        assert all(len(row.split("\t")) == 15 and row.split("\t")[14] != "-1" for row in gp_rows)
        for row in gp_rows:
            _assertValidBed12GappedPeakRow(row.split("\t"))

    # verify linear non-negative matrix (max >> log2(1 + max)) and mappable mask passed to GLS
    mat0, kw0 = captured_wls[0]
    assert np.min(mat0) >= 0.0
    assert float(np.max(mat0)) > 8.0
    assert kw0["valid_mask"] is not None
    assert kw0["valid_mask"].shape == (mat0.shape[1],)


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


@pytest.mark.correctness
def test_strict_cli_flags_exit_codes_and_end_to_end_run(tmp_path):
    # --version
    res_ver = subprocess.run(
        [sys.executable, "-m", "rocco.rocco", "--version"],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    assert res_ver.returncode == 0
    assert res_ver.stdout.strip() == f"rocco {ROCCO_VERSION}"

    # --help exposes strict flags only
    res_help = subprocess.run(
        [sys.executable, "-m", "rocco.rocco", "--help"],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    assert res_help.returncode == 0
    for flag in ("--config", "--set", "--verbose", "--version"):
        assert flag in res_help.stdout

    # no --config exits 1
    res_no_cfg = subprocess.run(
        [sys.executable, "-m", "rocco.rocco"],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    assert res_no_cfg.returncode == 1

    # nonexistent --config exits 1
    res_missing = subprocess.run(
        [sys.executable, "-m", "rocco.rocco", "--config", str(tmp_path / "nope.yaml")],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    assert res_missing.returncode == 1

    # --set without --config exits 2
    res_set_only = subprocess.run(
        [sys.executable, "-m", "rocco.rocco", "--set", "genomeParams.name=hg38"],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    assert res_set_only.returncode == 2

    # unrecognized argument exits 2
    res_unrec = subprocess.run(
        [sys.executable, "-m", "rocco.rocco", "--unrecognized_arg"],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    assert res_unrec.returncode == 2

    # end-to-end CLI invocation with --config and --set override
    chrom_len = 80_000
    sizes_file = tmp_path / "cli.sizes"
    sizes_file.write_text(f"chr1\t{chrom_len}\n", encoding="utf-8")
    rng = np.random.default_rng(707)
    bam_names = []
    for rep in range(3):
        frags = []
        for pos in range(0, chrom_len - 200, 200):
            for _ in range(int(rng.poisson(1.2))):
                frags.append((pos + int(rng.integers(0, 140)), 150, 60, 0))
        for center in (20_000, 30_500, 55_000):
            for _ in range(280):
                frags.append((int(center + rng.normal(0.0, 160.0)) - 75, 150, 60, 0))
        bam_file = tmp_path / f"cli_{rep}.bam"
        _write_paired_bam(bam_file, {"chr1": chrom_len}, {"chr1": frags})
        bam_names.append(bam_file.name)

    out_bed = tmp_path / "cli_peaks.bed"
    cfg_file = tmp_path / "cli.yaml"
    cfg_file.write_text(
        yaml.safe_dump(
            {
                "genomeParams": {
                    "chromSizesFile": "cli.sizes",
                    "useBlacklist": False,
                    "excludeForNorm": [],
                },
                "inputParams": {"bamFiles": bam_names},
                "countingParams": {"intervalSizeBP": 100, "normMethod": "RPGC"},
                "peakParams": {
                    "lengthScaleOptions": {"blockCount": 64},
                },
                "outputParams": {"outputFile": "unused.bed"},
            }
        ),
        encoding="utf-8",
    )

    res_bad_override = subprocess.run(
        [
            sys.executable,
            "-m",
            "rocco.rocco",
            "--config",
            str(cfg_file),
            "--set",
            "peakParams.badKey=1",
        ],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    assert res_bad_override.returncode == 2

    res_run = subprocess.run(
        [
            sys.executable,
            "-m",
            "rocco.rocco",
            "--config",
            str(cfg_file),
            "--set",
            f"outputParams.outputFile={out_bed}",
            "--set",
            "peakParams.gamma=0.5",
        ],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    assert res_run.returncode == 0, res_run.stderr
    cli_peaks = _load_bed_records(out_bed)
    assert any(s <= 30_500 < e for _, s, e in cli_peaks)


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
def test_config_null_mapping_overrides_source_guards_and_bdg_detection(
    tmp_path, monkeypatch
):
    cfg_dir = tmp_path / "cfg"
    cwd_dir = tmp_path / "cwd"
    cfg_dir.mkdir()
    cwd_dir.mkdir()
    sizes = cfg_dir / "toy.sizes"
    sizes.write_text("chr1\t10000\n", encoding="utf-8")

    # yaml null cellMetadata overridden via dotted subfield --set resolves against cwd
    yaml_path = cfg_dir / "null_meta.yaml"
    yaml_path.write_text(
        yaml.safe_dump(
            {
                "genomeParams": {"chromSizesFile": "toy.sizes"},
                "inputParams": {"bamFiles": ["a.bam", "b.bam", "c.bam"]},
                "countingParams": {"cellMetadata": None},
            }
        ),
        encoding="utf-8",
    )
    monkeypatch.chdir(cwd_dir)
    raw_loaded = loadConfig(yaml_path)
    overridden = applyConfigOverrides(
        raw_loaded,
        [
            "countingParams.cellMetadata.path=meta.tsv",
            "countingParams.cellMetadata.groupColumn=cell_type",
        ],
    )
    assert overridden["countingParams"]["cellMetadata"] == {
        "path": str((cwd_dir / "meta.tsv").resolve()),
        "groupColumn": "cell_type",
    }
    reset_then_set = applyConfigOverrides(
        overridden,
        [
            "countingParams.cellMetadata=null",
            "countingParams.cellMetadata.groupColumn=cluster",
        ],
    )
    assert reset_then_set["countingParams"]["cellMetadata"] == {
        "groupColumn": "cluster"
    }

    # fragmentsUseReadSupport=True requires at least one FRAGMENTS sample
    bamThree = [str(tmp_path / f"{x}.bam") for x in ("a", "b", "c")]
    with pytest.raises(ValueError, match="fragmentsUseReadSupport"):
        resolveConfig(
            {
                "genomeParams": {"chromSizesFile": str(sizes)},
                "inputParams": {"bamFiles": bamThree},
                "countingParams": {"fragmentsUseReadSupport": True},
            }
        )

    # reject BAM-only and countMode overrides on H5AD inputs
    threeH5 = [str(tmp_path / f"{x}.h5ad") for x in ("a", "b", "c")]
    for bad_counting in (
        {"flagExclude": 0},
        {"minMappingQuality": 30},
        {"bamInputMode": "reads"},
        {"inferFragmentLength": True},
        {"countMode": "center"},
    ):
        with pytest.raises(ValueError):
            resolveConfig(
                {
                    "genomeParams": {"chromSizesFile": str(sizes)},
                    "inputParams": {"files": threeH5},
                    "countingParams": bad_counting,
                }
            )

    # chrX-only chromSizes falls back when excludeForNorm is omitted but rejects explicit empty norm territory
    xsizes = tmp_path / "chrx.sizes"
    xsizes.write_text("chrX\t10000\n", encoding="utf-8")
    x_cfg = resolveConfig(
        {
            "genomeParams": {"chromSizesFile": str(xsizes)},
            "inputParams": {"bamFiles": bamThree},
        }
    )
    assert x_cfg.genomeParams.normalizationChromosomes == ("chrX",)
    with pytest.raises(ValueError, match="normalization chromosomes"):
        resolveConfig(
            {
                "genomeParams": {
                    "chromSizesFile": str(xsizes),
                    "excludeForNorm": ["chrX"],
                },
                "inputParams": {"bamFiles": bamThree},
            }
        )

    # exit cleanly without traceback on directory --config or malformed YAML
    res_dir = subprocess.run(
        [sys.executable, "-m", "rocco.rocco", "--config", str(tmp_path)],
        capture_output=True,
        text=True,
    )
    assert res_dir.returncode == 1 and "Traceback" not in res_dir.stderr
    bad_yaml = tmp_path / "broken.yaml"
    bad_yaml.write_text("genomeParams: [unclosed\n", encoding="utf-8")
    res_bad_yaml = subprocess.run(
        [sys.executable, "-m", "rocco.rocco", "--config", str(bad_yaml)],
        capture_output=True,
        text=True,
    )
    assert res_bad_yaml.returncode == 2 and "Traceback" not in res_bad_yaml.stderr


@pytest.mark.correctness
def test_sf_rpkm_scale_factor_and_chunked_read_parity(tmp_path, monkeypatch):
    # non-grid-multiple chrom length with sparse prefix on chr1 simulating an acrocentric p-arm
    chrom_sizes = {"chr1": 160_037, "chr2": 100_000}
    sizes_file = tmp_path / "sf.sizes"
    sizes_file.write_text("chr1\t160037\nchr2\t100000\n", encoding="utf-8")
    bl_file = tmp_path / "sf_bl.bed"
    bl_file.write_text("chr1\t0\t50000\n", encoding="utf-8")

    # sample 1 has 2x depth of sample 0 across chr1 tail and chr2
    frags_s0_c1 = [(pos, 150, 60, 0) for pos in range(60_000, 159_800, 100)]
    frags_s0_c1.append((159_880, 150, 60, 0))
    frags_s0_c2 = [(pos, 150, 60, 0) for pos in range(10_000, 99_800, 100)]
    frags_s1_c1 = frags_s0_c1 + [(pos + 25, 150, 60, 0) for pos in range(60_000, 159_800, 100)]
    frags_s1_c2 = frags_s0_c2 + [(pos + 25, 150, 60, 0) for pos in range(10_000, 99_800, 100)]

    bam0 = tmp_path / "s0.bam"
    bam1 = tmp_path / "s1.bam"
    bam2 = tmp_path / "s2.bam"
    _write_paired_bam(bam0, chrom_sizes, {"chr1": frags_s0_c1, "chr2": frags_s0_c2})
    _write_paired_bam(bam1, chrom_sizes, {"chr1": frags_s1_c1, "chr2": frags_s1_c2})
    _write_paired_bam(bam2, chrom_sizes, {"chr1": frags_s0_c1, "chr2": frags_s0_c2})

    for norm_method in ("SF", "RPKM", "RPGC", "CPM", "NONE"):
        cfg = resolveConfig(
            {
                "genomeParams": {
                    "chromSizesFile": str(sizes_file),
                    "blacklistFile": str(bl_file),
                    "excludeForNorm": [],
                },
                "inputParams": {"bamFiles": [str(bam0), str(bam1), str(bam2)]},
                "countingParams": {
                    "intervalSizeBP": 100,
                    "normMethod": norm_method,
                    "scaleFactor": 2.5,
                },
            }
        )
        with openCcountsReader(cfg) as reader:
            norm, meta = buildNormalization(
                reader, cfg, cfg.genomeParams.chromSizes, cfg.genomeParams.blacklistRanges
            )
            scale = 2.5 if norm is None else 1.0
            direct = readChromosomeTrack(
                reader,
                norm,
                "chr1",
                cfg.genomeParams.chromSizes,
                cfg.genomeParams.blacklistRanges,
                scaleFactor=scale,
                retainRawCounts=True,
            )
            assert direct is not None
            for row_idx in range(3):
                nz = direct["rawMatrix"][row_idx] > 0
                assert np.allclose(
                    direct["normMatrix"][row_idx, nz] / direct["rawMatrix"][row_idx, nz],
                    direct["sampleMultipliers"][row_idx],
                    rtol=1.0e-5,
                )
            if norm_method == "SF":
                # sample 0 multiplier is ~2x sample 1 multiplier
                ratio = meta["sourceFactors"][0] / meta["sourceFactors"][1]
                assert ratio == pytest.approx(2.0, rel=0.05)

            if norm_method == "RPGC":
                # chunked read path matches direct readRegion bit-for-bit on non-zero startBP + partial end bin
                monkeypatch.setattr(ROCCO_READTRACKS, "_MAX_DIRECT_READ_BINS", 300)
                chunked = readChromosomeTrack(
                    reader,
                    norm,
                    "chr1",
                    cfg.genomeParams.chromSizes,
                    cfg.genomeParams.blacklistRanges,
                    scaleFactor=scale,
                    retainRawCounts=True,
                )
                assert chunked is not None
                assert np.array_equal(direct["intervals"], chunked["intervals"])
                assert np.array_equal(direct["normMatrix"], chunked["normMatrix"])
                assert np.array_equal(direct["rawMatrix"], chunked["rawMatrix"])
                assert np.allclose(direct["sampleMultipliers"], chunked["sampleMultipliers"])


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
def test_all_blacklisted_chrom_skip_single_bin_width_and_blank_slurm_env(
    tmp_path, monkeypatch
):
    chrom_sizes = {"chr1": 100_000, "chr2": 160_000}
    sizes_file = tmp_path / "blskip.sizes"
    sizes_file.write_text("chr1\t100000\nchr2\t160000\n", encoding="utf-8")
    bl_file = tmp_path / "chr1_all_bl.bed"
    bl_file.write_text("chr1\t0\t100000\n", encoding="utf-8")

    rng = np.random.default_rng(1111)
    c2_centers = [20_000, 50_000, 80_000, 110_000, 140_000]
    bam_paths = []
    for rep in range(3):
        c1_frags = [(pos, 150, 60, 0) for pos in range(1000, 99_000, 500)]
        c2_frags = []
        for pos in range(0, 159_800, 200):
            for _ in range(int(rng.poisson(1.5))):
                c2_frags.append((pos + int(rng.integers(0, 140)), 150, 60, 0))
        for center in c2_centers:
            for _ in range(300):
                s = int(center + rng.normal(0.0, 140.0)) - 75
                c2_frags.append((s, 150, 60, 0))
        bp = tmp_path / f"blskip_{rep}.bam"
        _write_paired_bam(bp, chrom_sizes, {"chr1": c1_frags, "chr2": c2_frags})
        bam_paths.append(str(bp))

    res = run_rocco(
        {
            "genomeParams": {
                "chromSizesFile": str(sizes_file),
                "blacklistFile": str(bl_file),
                "excludeForNorm": [],
            },
            "inputParams": {"bamFiles": bam_paths},
            "countingParams": {"intervalSizeBP": 100, "normMethod": "RPGC"},
            "peakParams": {
                "peakMode": "narrow",
                "lengthScaleOptions": {"blockCount": 64},
            },
            "outputParams": {"outputFile": str(tmp_path / "blskip.bed")},
        }
    )
    assert res["chromosomes"] == ["chr2"]
    peaks = _load_bed_records(res["outputFile"])
    assert all(chrom == "chr2" for chrom, _, _ in peaks)
    assert sum(any(s <= c < e for _, s, e in peaks) for c in c2_centers) >= 4

    # single-bin chromosome uses step_bp rather than collapsing to 1 bp width
    one_bed = chrom_solution_to_bed(
        "chr1",
        np.array([5000], dtype=np.int64),
        np.array([1], dtype=np.uint8),
        output_dir=tmp_path,
        chrom_end_bp=5100,
        step_bp=100,
    )
    assert _load_bed_records(one_bed) == [("chr1", 5000, 5100)]
    one_runs = ROCCO_IMPL._solution_runs(
        np.array([1], dtype=np.uint8),
        np.array([5000], dtype=np.int64),
        chrom_end_bp=5100,
        step_bp=100,
    )
    assert one_runs == [(0, 1, 5000, 5100)]

    # blank SLURM_CPUS_PER_TASK is ignored rather than raising ValueError
    monkeypatch.setenv("SLURM_CPUS_PER_TASK", "")
    spec = ccounts.SourceSpec(path=bam_paths[0], sourceKind="BAM", sampleID="s0")
    assert ROCCO_READTRACKS._automaticThreadCount([spec]) >= 1


@pytest.mark.correctness
def test_standalone_score_peaks_guards_and_unmasked_span_sampling(tmp_path):
    chrom_len = 20_000
    sizes_file = tmp_path / "sp.sizes"
    sizes_file.write_text(f"chr1\t{chrom_len}\n", encoding="utf-8")

    # reject BEDGRAPH SourceSpec in _coerceSourceSpecs
    bg_spec = ccounts.SourceSpec(
        path=str(tmp_path / "a.bedgraph"), sourceKind="BEDGRAPH", sampleID="bg"
    )
    with pytest.raises(ValueError, match="BEDGRAPH"):
        ROCCO_SCORES._coerceSourceSpecs([bg_spec])

    # center countMode defaults standalone score_peaks normMethod to CPM and rejects explicit RPGC
    bam_path = tmp_path / "sp.bam"
    frags = [(pos, 150, 60, 0) for pos in range(100, chrom_len - 200, 100)]
    _write_paired_bam(bam_path, {"chr1": chrom_len}, {"chr1": frags})
    peak_bed = tmp_path / "sp_peaks.bed"
    peak_bed.write_text("chr1\t2000\t2500\nchr1\t8000\t8500\n", encoding="utf-8")

    sig, _, pvals, qvals = score_peaks(
        [str(bam_path)],
        peak_bed,
        outputFile=tmp_path / "center.narrowPeak",
        countOptions=ccounts.CountOptions(countMode="center"),
        chromSizesFile=sizes_file,
        useBlacklist=False,
        excludeForNorm=[],
        stepBP=100,
    )
    assert sig.shape == (2,) and np.all(np.isfinite(pvals)) and np.all(np.isfinite(qvals))
    with pytest.raises(ValueError, match="RPGC"):
        score_peaks(
            [str(bam_path)],
            peak_bed,
            outputFile=tmp_path / "bad_rpgc.narrowPeak",
            countOptions=ccounts.CountOptions(countMode="center"),
            chromSizesFile=sizes_file,
            normMethod="RPGC",
            useBlacklist=False,
            excludeForNorm=[],
            stepBP=100,
        )

    # score_peaks_from_gls masks blacklisted and unmappable bins from peak signal, significance, and summit
    n_bins = 200
    scoresVec = np.full(n_bins, 2.0, dtype=np.float64)
    meanVec = np.full(n_bins, 1.5, dtype=np.float64)
    scoresVec[43] = 4.0
    meanVec[43] = 2.0
    bl_mask = np.zeros(n_bins, dtype=bool)
    bl_mask[45:48] = True
    # place extreme sentinel values strictly inside blacklisted bins overlapping the peak
    scoresVec[bl_mask] = 1.0e4
    meanVec[bl_mask] = 1.0e4
    maskedOut = tmp_path / "masked_gls.narrowPeak"
    mSig, _, mP, _ = score_peaks_from_gls(
        [("chr1", 4000, 5000)],
        {
            "chr1": {
                "intervals": np.arange(n_bins, dtype=np.int64) * 100,
                "binSizeBP": 100,
                "endBP": n_bins * 100,
                "scores": scoresVec,
                "effectMean": meanVec,
                "blacklistMask": bl_mask,
            }
        },
        outputFile=maskedOut,
        workingSpanBP=1000.0,
    )
    mRow = maskedOut.read_text(encoding="utf-8").strip().split("\t")
    expectedMeanZ = (6.0 * 2.0 + 4.0) / 7.0
    assert mSig[0] == pytest.approx((6.0 * 1.5 + 2.0) / 7.0, rel=1e-12)
    assert mP[0] == pytest.approx(float(stats.norm.sf(expectedMeanZ)), rel=1e-12)
    assert int(mRow[9]) == 350


@pytest.mark.correctness
def test_low_memory_spool_cleanup_on_exception(tmp_path, monkeypatch):
    chrom_len = 80_000
    sizes_file = tmp_path / "lm_err.sizes"
    sizes_file.write_text(f"chr1\t{chrom_len}\n", encoding="utf-8")
    rng = np.random.default_rng(1212)
    bam_paths = []
    for rep in range(3):
        frags = []
        for pos in range(0, chrom_len - 200, 200):
            for _ in range(int(rng.poisson(1.5))):
                frags.append((pos + int(rng.integers(0, 140)), 150, 60, 0))
        for center in (20_000, 40_000, 60_000):
            for _ in range(300):
                frags.append((int(center + rng.normal(0.0, 90.0)) - 75, 150, 60, 0))
        bam_path = tmp_path / f"lm_{rep}.bam"
        _write_paired_bam(bam_path, {"chr1": chrom_len}, {"chr1": frags})
        bam_paths.append(str(bam_path))

    seen_spool_paths = []
    real_build = ROCCO_IMPL._build_chrom_cache

    def spy_build(*args, **kwargs):
        cache, norm_meta = real_build(*args, **kwargs)
        for data in cache.values():
            assert "rawPrefixSpoolPath" not in data and "prefixMat" not in data
            assert "standardErrorSpoolPath" not in data and "standardError" not in data
            if "effectMeanSpoolPath" in data:
                seen_spool_paths.append(Path(data["effectMeanSpoolPath"]))
        return cache, norm_meta

    def boom(*args, **kwargs):
        raise RuntimeError("injected scoring failure")

    monkeypatch.setattr(ROCCO_IMPL, "_build_chrom_cache", spy_build)
    monkeypatch.setattr(ROCCO_SCORES, "score_peaks_from_gls", boom)

    with pytest.raises(RuntimeError, match="injected scoring failure"):
        run_rocco(
            {
                "genomeParams": {
                    "chromSizesFile": str(sizes_file),
                    "useBlacklist": False,
                    "excludeForNorm": [],
                },
                "inputParams": {"bamFiles": bam_paths},
                "countingParams": {
                    "intervalSizeBP": 100,
                    "normMethod": "RPGC",
                    "lowMemory": True,
                },
                "peakParams": {
                    "peakMode": "narrow",
                    "lengthScaleOptions": {"blockCount": 64},
                },
                "outputParams": {"outputFile": str(tmp_path / "lm_err.bed")},
            }
        )
    assert len(seen_spool_paths) == 1
    assert all(not p.exists() for p in seen_spool_paths)
    assert not seen_spool_paths[0].parent.exists()


@pytest.mark.correctness
def test_c1_valid_mask_mappable_budget_scaling_and_long_zero_mask():
    rng = np.random.default_rng(2026)
    n_euch = 4000
    n_gap = 6000
    euch_mat = rng.poisson(1.5, size=(4, n_euch)).astype(np.float64) + rng.uniform(
        0.0, 0.25, size=(4, n_euch)
    )
    for start in range(200, n_euch - 200, 400):
        euch_mat[:, start : start + 25] += rng.poisson(14.0, size=(4, 25))

    # centromere gap at 0 must leave masked mappable budget invariant
    full_mat = np.concatenate(
        [np.zeros((4, n_gap), dtype=np.float64), euch_mat], axis=1
    )
    valid_mask = np.concatenate(
        [np.zeros(n_gap, dtype=bool), np.ones(n_euch, dtype=bool)]
    )

    bud_clean, _ = estimateDawidSkeneBudget(
        euch_mat,
        stepBP=100,
        scaleBP=2000.0,
        returnDetails=True,
    )
    bud_masked, meta_masked = estimateDawidSkeneBudget(
        full_mat,
        stepBP=100,
        scaleBP=2000.0,
        validMask=valid_mask,
        returnDetails=True,
    )
    assert bud_masked == pytest.approx(bud_clean, abs=1.0e-3)
    assert meta_masked["validFraction"] == pytest.approx(n_euch / (n_euch + n_gap))

    # _resolve_budgets converts mappable budget to full-grid DP budget via validFraction
    chrom_cache = {
        "chr1": {
            "budgetMetadata": {
                "budgetFraction": 0.05,
                "validFraction": 0.6,
                "numLoci": 1000,
                "numValidLoci": 600,
            }
        }
    }
    chrom_budgets, _ = ROCCO_IMPL._resolve_budgets(
        chrom_cache,
        {
            "budget": None,
            "scaleChromBudgets": 1.0,
            "selectionPenalty": None,
        },
    )
    assert chrom_budgets["chr1"]["resolvedMappableBudgetFraction"] == pytest.approx(0.05)
    assert chrom_budgets["chr1"]["resolvedBudgetFraction"] == pytest.approx(0.05 * 0.6)

    # _long_all_zero_mask flags only contiguous all-zero runs >= minBins
    mat = np.ones((2, 30), dtype=np.float64)
    mat[:, 2:10] = 0.0
    mat[:, 15:18] = 0.0
    mat[0, 20:28] = 0.0
    zero_mask = ROCCO_IMPL._long_all_zero_mask(mat, minBins=5)
    assert np.all(zero_mask[2:10])
    assert not np.any(zero_mask[:2])
    assert not np.any(zero_mask[10:])


@pytest.mark.correctness
def test_c2_gamma_scales_inversely_with_interval_size_bp(tmp_path):
    chrom_len = 80_000
    sizes_file = tmp_path / "c2.sizes"
    sizes_file.write_text(f"chr1\t{chrom_len}\n", encoding="utf-8")
    rng = np.random.default_rng(3030)
    bam_paths = []
    centers = (18_000, 40_000, 62_000)
    for rep in range(3):
        frags = []
        for pos in range(0, chrom_len - 200, 200):
            for _ in range(int(rng.poisson(1.2))):
                frags.append((pos + int(rng.integers(0, 140)), 150, 60, 0))
        for center in centers:
            for _ in range(300):
                frags.append((int(center + rng.normal(0.0, 220.0)) - 75, 150, 60, 0))
        bam_path = tmp_path / f"c2_{rep}.bam"
        _write_paired_bam(bam_path, {"chr1": chrom_len}, {"chr1": frags})
        bam_paths.append(str(bam_path))

    widths_by_step = {}
    peaks_by_step = {}
    for step_bp, expected_gamma in ((50, 2.0), (100, 1.0), (200, 0.5)):
        cfg = resolveConfig(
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
                },
                "peakParams": {
                    "gamma": 1.0,
                    "lengthScaleBP": 1000,
                },
                "outputParams": {"outputFile": str(tmp_path / f"peaks_{step_bp}.bed")},
            }
        )
        cache, _ = ROCCO_IMPL._build_chrom_cache(cfg)
        assert cache["chr1"]["gamma"] == pytest.approx(1.0)
        assert cache["chr1"]["dpGamma"] == pytest.approx(expected_gamma)

        out = run_rocco(cfg)
        records = _load_bed_records(Path(out["outputFile"]))
        peaks_by_step[step_bp] = len(records)
        widths_by_step[step_bp] = float(np.median([e - s for _, s, e in records]))

    assert peaks_by_step[50] == peaks_by_step[100] == len(centers)
    assert abs(widths_by_step[50] - widths_by_step[100]) <= 300.0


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
def test_length_scale_runs_before_track_loop_without_retaining_norm_matrices(
    tmp_path, monkeypatch
):
    chromSizes = {"chr1": 120_000, "chr2": 120_000}
    sizesFile = tmp_path / "stream.sizes"
    sizesFile.write_text("chr1\t120000\nchr2\t120000\n", encoding="utf-8")

    rng = np.random.default_rng(4242)
    bamPaths = []
    for rep in range(3):
        fragsByChrom = {}
        for chrom, centers in (
            ("chr1", (25_000, 60_000, 95_000)),
            ("chr2", (20_000, 40_000, 60_000, 80_000, 100_000)),
        ):
            frags = []
            for pos in range(0, 119_800, 200):
                for _ in range(int(rng.poisson(1.5))):
                    frags.append((pos + int(rng.integers(0, 140)), 150, 60, 0))
            for center in centers:
                for _ in range(320):
                    s = int(center + rng.normal(0.0, 120.0)) - 75
                    frags.append((s, 150, 60, 0))
            fragsByChrom[chrom] = frags
        bp = tmp_path / f"stream_{rep}.bam"
        _write_paired_bam(bp, chromSizes, fragsByChrom)
        bamPaths.append(str(bp))

    realLS = ROCCO_IMPL.estimateLengthScale
    realRead = ROCCO_IMPL.readChromosomeTrack
    realSummary = ROCCO_IMPL.summarizeChromosomeNullScale
    realFinalize = ROCCO_IMPL.finalizeChromosomeBudgets

    for lowMem, expectedDtype in ((False, np.float64), (True, np.float32)):
        events = []
        seenDtypes = []

        def spyLS(*args, **kwargs):
            events.append("estimateLengthScale")
            return realLS(*args, **kwargs)

        def spyRead(reader, norm, chrom, *args, **kwargs):
            events.append(f"read:{chrom}")
            return realRead(reader, norm, chrom, *args, **kwargs)

        def spySummary(trackMatrix, *args, **kwargs):
            events.append("budgetSummary")
            seenDtypes.append(np.asarray(trackMatrix).dtype)
            return realSummary(trackMatrix, *args, **kwargs)

        def spyFinalize(*args, **kwargs):
            events.append("budgetFinalize")
            return realFinalize(*args, **kwargs)

        monkeypatch.setattr(ROCCO_IMPL, "estimateLengthScale", spyLS)
        monkeypatch.setattr(ROCCO_IMPL, "readChromosomeTrack", spyRead)
        monkeypatch.setattr(ROCCO_IMPL, "summarizeChromosomeNullScale", spySummary)
        monkeypatch.setattr(ROCCO_IMPL, "finalizeChromosomeBudgets", spyFinalize)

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
                "peakParams": {"lengthScaleOptions": {"blockCount": 48}},
                "outputParams": {"outputFile": str(tmp_path / f"stream_{lowMem}.bed")},
            }
        )
        chromCache, _ = ROCCO_IMPL._build_chrom_cache(cfg)
        assert events == [
            "estimateLengthScale",
            "read:chr1",
            "budgetSummary",
            "read:chr2",
            "budgetSummary",
            "budgetFinalize",
        ]
        assert seenDtypes == [expectedDtype, expectedDtype]
        for chrom in ("chr1", "chr2"):
            assert "normMatrix" not in chromCache[chrom]
            assert "rawMatrix" not in chromCache[chrom]
            assert chromCache[chrom]["budgetMetadata"]["budgetFraction"] > 0.0
        assert (
            chromCache["chr2"]["budgetMetadata"]["budgetFraction"]
            > chromCache["chr1"]["budgetMetadata"]["budgetFraction"]
        )

    # pre-loop length scale falls back to excludeForNorm contigs when primary contigs lack unmasked reads
    monkeypatch.undo()
    fbSizes = tmp_path / "fb.sizes"
    fbSizes.write_text("chr1\t120000\nchrX\t120000\n", encoding="utf-8")
    fbBl = tmp_path / "fb_bl.bed"
    fbBl.write_text("chr1\t10000\t20000\n", encoding="utf-8")

    emptyPrimaryBams = []
    maskedPrimaryBams = []
    for rep in range(3):
        fragsX = []
        for pos in range(0, 119_800, 200):
            for _ in range(int(rng.poisson(1.5))):
                fragsX.append((pos + int(rng.integers(0, 140)), 150, 60, 0))
        for center in (25_000, 60_000, 95_000):
            for _ in range(300):
                fragsX.append((int(center + rng.normal(0.0, 120.0)) - 75, 150, 60, 0))
        frags1Masked = [(pos, 150, 60, 0) for pos in range(10_500, 19_000, 300)]

        ep = tmp_path / f"fb_empty_{rep}.bam"
        _write_paired_bam(ep, {"chr1": 120_000, "chrX": 120_000}, {"chr1": [], "chrX": fragsX})
        emptyPrimaryBams.append(str(ep))

        mp = tmp_path / f"fb_masked_{rep}.bam"
        _write_paired_bam(
            mp,
            {"chr1": 120_000, "chrX": 120_000},
            {"chr1": frags1Masked, "chrX": fragsX},
        )
        maskedPrimaryBams.append(str(mp))

    resEmpty = run_rocco(
        {
            "genomeParams": {
                "chromSizesFile": str(fbSizes),
                "useBlacklist": False,
                "excludeForNorm": ["chrX"],
            },
            "inputParams": {"bamFiles": emptyPrimaryBams},
            "countingParams": {"intervalSizeBP": 100, "normMethod": "NONE"},
            "peakParams": {"lengthScaleOptions": {"blockCount": 48}},
            "outputParams": {"outputFile": str(tmp_path / "fb_empty.bed")},
        }
    )
    assert resEmpty["lengthScale"]["status"] == "estimated"
    assert not resEmpty["lengthScale"]["usedFallback"]
    assert resEmpty["chromosomes"] == ["chrX"]

    resMasked = run_rocco(
        {
            "genomeParams": {
                "chromSizesFile": str(fbSizes),
                "blacklistFile": str(fbBl),
                "excludeForNorm": ["chrX"],
            },
            "inputParams": {"bamFiles": maskedPrimaryBams},
            "countingParams": {"intervalSizeBP": 100, "normMethod": "RPGC"},
            "peakParams": {"lengthScaleOptions": {"blockCount": 48}},
            "outputParams": {"outputFile": str(tmp_path / "fb_masked.bed")},
        }
    )
    assert resMasked["lengthScale"]["status"] == "estimated"
    assert not resMasked["lengthScale"]["usedFallback"]
    assert resMasked["chromosomes"] == ["chrX"]


@pytest.mark.correctness
def test_cython_subsampled_pass2_and_folded_spatial_blocks_parity():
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
    assert abs(subLong - exactLong) < 0.006

    # folded 8-block spatial SE separates spatially uniform from block-heterogeneous background noise
    nSp = 32_000
    unifMat = rng.normal(0.0, 1.0, size=(4, nSp))
    hetMat = np.empty((4, nSp), dtype=np.float64)
    blockLen = nSp // 8
    for b in range(8):
        sd = 0.55 if (b % 2 == 0) else 2.1
        hetMat[:, b * blockLen : (b + 1) * blockLen] = rng.normal(0.0, sd, size=(4, blockLen))
    unifSumm = summarizeChromosomeNullScale(unifMat, stepBP=50, scaleBP=1500.0, applyLog2p1=False)
    hetSumm = summarizeChromosomeNullScale(hetMat, stepBP=50, scaleBP=1500.0, applyLog2p1=False)
    unifSpSe = float(np.sqrt(np.mean(unifSumm["spatialSeVec"] ** 2)))
    hetSpSe = float(np.sqrt(np.mean(hetSumm["spatialSeVec"] ** 2)))
    assert unifSpSe < 0.03
    assert hetSpSe > 0.15
    assert hetSpSe > 5.0 * unifSpSe

    # direct Cython validation guards on fitDawidSkeneFromSubsampledC and nSpatialBlocks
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
            np.ones((3, 100)), None, np.arange(3, dtype=np.int64), 50, 2000.0, 1, 20000, 2.25, 0.0122, nSpatialBlocks=-1
        )
    with pytest.raises(ValueError):
        summarizeChromosomeNullScale(np.ones((3, 100)), nSpatialBlocks=1)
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
            assert np.isfinite(bm["ebSpatialSe"]) and np.isfinite(bm["ebCombinedSe"])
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


@pytest.mark.correctness
def test_centralized_checking_zero_copy_finiteness_and_gls_high_m_overflow(tmp_path):
    checking = importlib.import_module("rocco._checking")
    cChecking = importlib.import_module("rocco._cChecking")

    # preserve matching ndarray and memmap buffers without copying
    mmPath = tmp_path / "buf.npy"
    np.save(mmPath, np.arange(24, dtype=np.float32).reshape(4, 6), allow_pickle=False)
    mmMat = np.load(mmPath, mmap_mode="r", allow_pickle=False)
    assert checking.check2dMatrix(mmMat, "mm", dtype=np.float32, contiguous=True, requireFinite=True) is mmMat
    vecF64 = np.linspace(0.0, 1.0, 12, dtype=np.float64)
    assert checking.check1dArray(vecF64, "v", dtype=np.float64, contiguous=True, requireFinite=True) is vecF64
    maskVec = np.ones(12, dtype=bool)
    assert checking.checkBoolMask(maskVec, 12, "m") is maskVec

    # finiteness dispatch catches nan/inf across f64/f32 and respects masks
    badF32Mat = np.zeros((3, 8), dtype=np.float32)
    badF32Mat[1, 5] = np.nan
    assert not cChecking.allFinite2dF32(badF32Mat)
    with pytest.raises(ValueError, match="non-finite"):
        checking.checkArrayFinite(badF32Mat, "badF32")
    colMaskVec = np.ones(8, dtype=bool)
    colMaskVec[5] = False
    checking.checkArrayFinite(badF32Mat, "badF32", mask=colMaskVec)
    with pytest.raises(ValueError):
        checking.checkUniformIntervals(np.array([0, 100, 250], dtype=np.int64))
    with pytest.raises(RuntimeError):
        checking.checkNativeExtension(None, "rocco._missing")

    # _budget validates masked finiteness even on < 16 valid loci while ignoring masked nans
    smallMat = np.zeros((3, 12), dtype=np.float32)
    smallMat[2, 3] = np.nan
    smallMaskVec = np.ones(12, dtype=bool)
    with pytest.raises(ValueError, match="non-finite"):
        ROCCO_INFERENCE._budget.summarizeDawidSkeneNullC(
            smallMat, smallMaskVec, np.arange(3, dtype=np.int64), 50, 1000.0, 1, 15000, 2.25, 0.0122
        )
    smallMaskVec[3] = False
    resSmall = ROCCO_INFERENCE._budget.summarizeDawidSkeneNullC(
        smallMat, smallMaskVec, np.arange(3, dtype=np.int64), 50, 1000.0, 1, 15000, 2.25, 0.0122
    )
    assert resSmall["numValidLoci"] == 11

    # m = 220 exceeds INT32_MAX for m*(m-1)*(m-2)*(m-3) and must not overflow disjoint-pair shrinkage
    rng = np.random.default_rng(20261207)
    highMMat = rng.normal(0.0, 0.5, size=(220, 256))
    highMMat *= rng.lognormal(0.0, 0.25, size=(1, 256))
    glsRes = ROCCO_INFERENCE._gls.scoreCenteredGls(highMMat, nStrata=4)
    wStrataVec = np.asarray(glsRes["shrinkage_weights"], dtype=np.float64)
    assert np.all(np.isfinite(wStrataVec))
    assert np.all((wStrataVec >= 0.0) & (wStrataVec <= 1.0))
    assert np.any(wStrataVec > 0.0)
    assert np.all(np.isfinite(glsRes["scores"]))


@pytest.mark.correctness
def test_w3_scale_window_gls_null_eb_icc_and_subset_invariant_block_prior(tmp_path):
    # baseline window adapts freely above 3*tileBP without an arbitrary [30 kb, 300 kb] clamp
    assert ROCCO_INFERENCE._resolveBaselineWindowBP(1000.0, 10.0, stepBP=100) == 15_000
    assert ROCCO_INFERENCE._resolveBaselineWindowBP(50_000.0, 10.0, stepBP=100) == 500_000
    assert ROCCO_INFERENCE._resolveBaselineWindowBP(1000.0, 10.0, stepBP=10_000) == 30_000
    assert ROCCO_INFERENCE._resolveBaselineWindowBP(2500.0, 12.0, stepBP=100) == 30_000

    # empirical background score lag-ACF separates AR(1) from iid noise and calibrates peak Z-scores
    rng = np.random.default_rng(202612071)
    nBins = 16_000
    iidMat = rng.normal(0.0, 1.0, size=(4, nBins))
    iidGls = ROCCO_INFERENCE._gls.scoreCenteredGls(iidMat, stepBP=50)
    assert iidGls["bgScoreAnchorCount"] >= 32
    assert abs(float(iidGls["bgScoreAutocorrVec"][0])) < 0.05
    arMat = np.empty((4, nBins), dtype=np.float64)
    arMat[:, 0] = rng.normal(0.0, 1.0, size=4)
    for t in range(1, nBins):
        arMat[:, t] = 0.70 * arMat[:, t - 1] + np.sqrt(1.0 - 0.70 ** 2) * rng.normal(0.0, 1.0, size=4)
    arGls = ROCCO_INFERENCE._gls.scoreCenteredGls(arMat, stepBP=50)
    assert arGls["bgScoreAnchorCount"] >= 32
    assert 0.60 <= float(arGls["bgScoreAutocorrVec"][0]) <= 0.76

    # chi2 de-biasing + GLS anchoring keep rho_bg near zero on pure iid noise and recover correlated occupancy
    _, iidMeta = estimateDawidSkeneBudget(
        iidMat, stepBP=50, scaleBP=2000.0, applyLog2p1=False, returnDetails=True
    )
    assert iidMeta["sharedBackgroundIcc"] < 0.02
    assert iidMeta["effectiveZThresholds"] == pytest.approx(
        tuple(z * np.sqrt(1.0 + iidMeta["sharedBackgroundIcc"]) for z in iidMeta["zThresholds"]),
        rel=1.0e-12,
    )
    sharedVec = rng.normal(0.0, np.sqrt(0.75), size=nBins)
    corrNullMat = sharedVec[None, :] + rng.normal(0.0, np.sqrt(0.25), size=(4, nBins))
    corrPeakMat = corrNullMat.copy()
    for start in range(200, nBins - 200, 500):
        corrPeakMat[:, start : start + 25] += 5.5
    corrNullBud, corrNullMeta = estimateDawidSkeneBudget(
        corrNullMat, stepBP=50, scaleBP=2000.0, applyLog2p1=False, returnDetails=True
    )
    corrPeakBud, corrPeakMeta = estimateDawidSkeneBudget(
        corrPeakMat, stepBP=50, scaleBP=2000.0, applyLog2p1=False, returnDetails=True
    )
    assert 0.55 <= corrNullMeta["sharedBackgroundIcc"] <= 0.85
    assert corrNullBud <= 0.01
    assert 0.03 <= corrPeakBud <= 0.08
    assert corrPeakMeta["effectiveZThresholds"][1] > corrPeakMeta["zThresholds"][1] * 1.2

    # dispersion-inflated Cauchy EB pools moderate autosomal spread while preserving a 3x ploidy outlier
    autoSummaries = {}
    for idx, mult in enumerate((0.88, 0.92, 0.96, 1.00, 1.04, 1.08, 1.12, 1.16)):
        mat = rng.normal(0.0, mult, size=(4, 12_000))
        for start in range(200, 11_600, 500):
            mat[:, start : start + 25] += 5.5 * mult
        autoSummaries[f"chrA{idx}"] = summarizeChromosomeNullScale(
            mat, stepBP=50, scaleBP=1500.0, applyLog2p1=False
        )
    autoFit = moderateChromosomeNullScales(autoSummaries)
    autoBudgets = finalizeChromosomeBudgets(autoSummaries)
    assert autoFit["tauPrior"] <= 0.02
    for c in autoSummaries:
        assert abs(autoFit["perChrom"][c]["dHat"]) <= 0.25 * max(abs(autoFit["perChrom"][c]["dBar"]), 1.0e-3)
        if autoFit["tauPrior"] == 0.0:
            assert autoBudgets[c]["pooledBudgetFraction"] == autoBudgets[c]["budgetFraction"]
    withOutlier = dict(autoSummaries)
    outMat = rng.normal(0.0, 3.0, size=(4, 12_000))
    for start in range(200, 11_600, 500):
        outMat[:, start : start + 25] += 18.0
    withOutlier["chrPloidy"] = summarizeChromosomeNullScale(
        outMat, stepBP=50, scaleBP=1500.0, applyLog2p1=False
    )
    outFit = moderateChromosomeNullScales(withOutlier)
    assert outFit["perChrom"]["chrPloidy"]["dHat"] > 0.85 * outFit["perChrom"]["chrPloidy"]["dBar"]
    assert abs(outFit["perChrom"]["chrA0"]["dHat"]) < 0.35 * abs(outFit["perChrom"]["chrA0"]["dBar"])

    # deterministic 4w block prior yields identical genome-wide center and matched budgets on a 2-chrom subset
    chromSizes = {f"chr{i}": 120_000 for i in range(1, 7)}
    sizesPath = tmp_path / "subset_inv.sizes"
    sizesPath.write_text("".join(f"{c}\t{sz}\n" for c, sz in chromSizes.items()), encoding="utf-8")
    obsDf = pd.DataFrame({"sample": ["s0", "s1", "s2"]}, index=["c0", "c1", "c2"])
    matByChrom = {}
    for cIdx, chrom in enumerate(chromSizes):
        mat = rng.poisson(2.0 + 0.1 * cIdx, size=(3, 1200))
        for start in range(100, 1100, 160 - 15 * cIdx):
            mat[:, start : start + 10] += rng.poisson(24.0, size=(3, 10))
        matByChrom[chrom] = mat
    h5adPath = tmp_path / "subset_inv.h5ad"
    _write_h5ad_file(h5adPath, chromSizes, 100, matByChrom, obsDf)
    baseCfg = {
        "genomeParams": {"chromSizesFile": str(sizesPath), "useBlacklist": False, "excludeForNorm": []},
        "inputParams": {"samples": [{"name": s, "path": str(h5adPath), "sourceKind": "H5AD", "metadataSample": s} for s in ("s0", "s1", "s2")]},
        "countingParams": {"intervalSizeBP": 100, "normMethod": "CPM", "cellMetadata": {"sampleColumn": "sample"}},
        "peakParams": {"lengthScaleBP": 1000, "scaleMultiplier": 15.0},
        "outputParams": {"outputFile": str(tmp_path / "full.bed")},
    }
    fullCache, _ = ROCCO_IMPL._build_chrom_cache(resolveConfig(baseCfg))
    subCache, _ = ROCCO_IMPL._build_chrom_cache(resolveConfig({
        **baseCfg,
        "genomeParams": {**baseCfg["genomeParams"], "chromosomes": ["chr1", "chr6"]},
        "outputParams": {"outputFile": str(tmp_path / "sub.bed")},
    }))
    assert fullCache["chr1"]["blockPrior"]["valid"] is True
    assert np.allclose(fullCache["chr1"]["blockPrior"]["gwLogSigVec"], subCache["chr1"]["blockPrior"]["gwLogSigVec"], rtol=0.0, atol=1.0e-12)
    assert fullCache["chr1"]["blockPrior"]["sharedBackgroundIcc"] == pytest.approx(subCache["chr1"]["blockPrior"]["sharedBackgroundIcc"], abs=1.0e-12)
    for chrom in ("chr1", "chr6"):
        assert subCache[chrom]["budgetMetadata"]["budgetFraction"] == pytest.approx(fullCache[chrom]["budgetMetadata"]["budgetFraction"], abs=0.006)


@pytest.mark.correctness
def test_w4_probe_window_parity_sensitivity_tsv_and_diagnostic_warnings(tmp_path, caplog):
    import logging

    rng = np.random.default_rng(202612072)
    nBins = 10_000
    waveVec = np.exp(0.35 * np.sin(2.0 * np.pi * np.arange(nBins) / 3000.0))
    mat = rng.poisson(2.0 * waveVec[None, :], size=(4, nBins)).astype(np.float64) + rng.uniform(0.0, 0.2, size=(4, nBins))
    for start in range(150, nBins - 150, 400):
        mat[:, start : start + 20] += rng.poisson(15.0, size=(4, 20))
    probes = (30_000, 100_000, 250_000, 500_000)

    # shifted b_0 - b_w probe summaries match direct standalone summaries at each window
    primSum = summarizeChromosomeNullScale(mat, stepBP=100, scaleBP=2000.0, baselineWindowBP=30_000, probeWindowsBP=probes, probeMaxSubsample=50_000)
    probeBuds = ROCCO_INFERENCE.finalizeProbeWindowBudgets({"chr1": primSum}, probes)
    for wBP in (100_000, 500_000):
        dirSum = summarizeChromosomeNullScale(mat, stepBP=100, scaleBP=2000.0, baselineWindowBP=wBP)
        dirBud = finalizeChromosomeBudgets({"chr1": dirSum})["chr1"]
        assert np.allclose(primSum["probeSummaries"][wBP]["sigOutVec"], dirSum["sigOutVec"], rtol=1.0e-5, atol=1.0e-5)
        assert probeBuds[wBP]["chr1"]["budgetFraction"] == pytest.approx(dirBud["budgetFraction"], abs=1.0e-5)

    # 4-axis sensitivity TSV schema, GENOME_WIDE-first ordering, and writeSensitivity=False toggle
    chromSizes = {"chr1": 120_000, "chr2": 120_000}
    sizesPath = tmp_path / "w4.sizes"
    sizesPath.write_text("chr1\t120000\nchr2\t120000\n", encoding="utf-8")
    obsDf = pd.DataFrame({"sample": ["s0", "s1", "s2"]}, index=["c0", "c1", "c2"])
    matByChrom = {}
    for idx, c in enumerate(chromSizes):
        cMat = rng.poisson(2.0, size=(3, 1200))
        for start in range(100, 1100, 140 - 20 * idx):
            cMat[:, start : start + 10] += rng.poisson(22.0, size=(3, 10))
        matByChrom[c] = cMat
    h5Path = tmp_path / "w4.h5ad"
    _write_h5ad_file(h5Path, chromSizes, 100, matByChrom, obsDf)
    cfgDict = {
        "genomeParams": {"chromSizesFile": str(sizesPath), "useBlacklist": False, "excludeForNorm": []},
        "inputParams": {"samples": [{"name": s, "path": str(h5Path), "sourceKind": "H5AD", "metadataSample": s} for s in ("s0", "s1", "s2")]},
        "countingParams": {"intervalSizeBP": 100, "normMethod": "CPM", "cellMetadata": {"sampleColumn": "sample"}},
        "peakParams": {"lengthScaleBP": 1500, "peakMode": None},
        "outputParams": {"outputFile": str(tmp_path / "w4_out.bed")},
    }
    res = run_rocco(cfgDict)
    sensPath = Path(res["sensitivityFile"])
    assert sensPath.is_file()
    lines = [ln.split("\t") for ln in sensPath.read_text(encoding="utf-8").strip().splitlines()]
    assert tuple(lines[0]) == ROCCO_IMPL._SENSITIVITY_COLUMNS and len(lines[0]) == 12
    dataRows = lines[1:]
    gwIdx = [i for i, r in enumerate(dataRows) if r[0] == "GENOME_WIDE"]
    chromIdx = [i for i, r in enumerate(dataRows) if r[0] != "GENOME_WIDE"]
    assert gwIdx and chromIdx and max(gwIdx) < min(chromIdx)
    assert {r[1] for r in dataRows if r[0] == "GENOME_WIDE"} == {"baselineWindowBP", "gamma", "budgetThreshold", "lengthScaleCI"}
    assert all(float(r[11]) == pytest.approx(1.0, abs=1.0e-6) for r in dataRows if r[4] == "true")
    resOff = run_rocco({**cfgDict, "outputParams": {"outputFile": str(tmp_path / "w4_off.bed"), "writeSensitivity": False}})
    assert "sensitivityFile" not in resOff and not (tmp_path / "w4_off.sensitivity.tsv").exists()

    # runtime diagnostic warnings cover fallback, grid-limit, shared-bg dominance, and rank inversion
    with caplog.at_level(logging.WARNING, logger="rocco.rocco"):
        caplog.clear()
        ROCCO_IMPL._logLengthScaleSummary(
            {"method": "dob", "status": "fallback", "usedFallback": True, "fallbackReason": "low_signal",
             "scaleBP": 3000.0, "CILowerBP": None, "CIUpperBP": None, "workingSpanBP": 5000.0,
             "workingSpanIntervals": 50, "sampleResults": [{"sampleID": "s0", "scaleBP": 3000.0, "upperGridLimited": True}]},
            30_000, resolveConfig(cfgDict).peakParams,
        )
        fakeBuds = {f"chr{i}": {"budgetFraction": 0.02 + 0.01 * i, "unmoderatedBudgetFraction": 0.05 - 0.01 * i, "sharedBackgroundIcc": 0.65} for i in range(4)}
        ROCCO_IMPL._logBudgetDiagnosticWarnings({f"chr{i}": {} for i in range(4)}, fakeBuds, blockPrior={"valid": True, "sharedBackgroundIcc": 0.65}, sensitivityPath=str(sensPath))
    warnText = "\n".join(rec.message for rec in caplog.records)
    assert all(msg in warnText for msg in ("fell back", "grid limit", "Shared background variance dominates", "invert chromosome budget ranks"))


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
def test_w6_direct_gls_peak_scoring_and_control_adjusted_peaks(tmp_path):
    rng = np.random.default_rng(202612076)
    nBins, stepBP = 4000, 100
    seVec = np.full(nBins, 0.25, dtype=np.float64)
    meanVec = rng.normal(0.0, 0.25, size=nBins)
    # plant weak, medium, strong, and extreme peaks with an off-center summit in the strong peak
    meanVec[500:510], meanVec[1500:1510], meanVec[2500:2510], meanVec[2507], meanVec[3500:3510] = 0.8, 2.0, 3.5, 5.0, 15.0
    scoresVec = meanVec / seVec
    tracks = {"chr1": {"intervals": np.arange(nBins, dtype=np.int64) * stepBP, "binSizeBP": stepBP, "endBP": nBins * stepBP, "scores": scoresVec, "effectMean": meanVec, "mappableMask": np.ones(nBins, dtype=bool)}}
    emptyOut = tmp_path / "empty.narrowPeak"
    eSig, _, eP, _ = ROCCO_SCORES.score_peaks_from_gls([], tracks, outputFile=emptyOut)
    assert emptyOut.read_text(encoding="utf-8") == "" and eSig.size == 0 and eP.size == 0

    npOut = tmp_path / "gls.narrowPeak"
    peakRecs = [("chr1", 50_000, 51_000), ("chr1", 150_000, 151_000), ("chr1", 250_000, 251_000), ("chr1", 350_000, 351_000)]
    sigVec, scoreVec, pVec, qVec = ROCCO_SCORES.score_peaks_from_gls(peakRecs, tracks, outputFile=npOut, workingSpanBP=1000.0)
    rows = [ln.split("\t") for ln in npOut.read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert len(rows) == 4 and all(len(r) == 10 for r in rows)
    assert sigVec[0] < sigVec[1] < sigVec[2] < sigVec[3] and pVec[0] > pVec[1] > pVec[2] >= pVec[3]
    assert np.all(qVec >= pVec - 1.0e-12) and np.all((scoreVec >= 0) & (scoreVec <= 1000))
    # extreme peak stays finite without underflow and strong summit tracks bin 2507 center (750 bp)
    assert all(np.isfinite(float(r[7])) and np.isfinite(float(r[8])) and float(r[7]) >= float(r[8]) >= 0.0 for r in rows)
    assert float(rows[3][7]) > float(rows[2][7]) > float(rows[1][7]) > float(rows[0][7]) and int(rows[2][9]) == 750

    # end-to-end narrowPeak + gappedPeak with controls omits count-matrix TSVs and reflects control subtraction
    sizesPath, tBams, cBams = _make_control_bams(tmp_path, 202612076, includeMedium=True)
    outBed = tmp_path / "w6_ctrl.bed"
    res = run_rocco({
        "genomeParams": {"chromSizesFile": str(sizesPath), "useBlacklist": False, "excludeForNorm": []},
        "inputParams": {"bamFiles": tBams, "bamFilesControl": cBams},
        "countingParams": {"intervalSizeBP": 100, "normMethod": "RPGC", "threads": 1},
        "peakParams": {"lengthScaleBP": 1200, "peakMode": "both", "budget": 0.05, "broadMinPeakBP": 400},
        "outputParams": {"outputFile": str(outBed), "writeSensitivity": False},
    })
    assert "countsFile" not in res and "broadCountsFile" not in res
    assert not outBed.with_suffix(".counts.tsv").exists() and not outBed.with_suffix(".broad.counts.tsv").exists()
    npRows = [ln.split("\t") for ln in Path(res["narrowPeakFile"]).read_text(encoding="utf-8").splitlines() if ln.strip()]
    gpRows = [ln.split("\t") for ln in Path(res["gappedPeakFile"]).read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert npRows and all(len(r) == 10 and 0 <= int(r[9]) < int(r[2]) - int(r[1]) for r in npRows)
    assert gpRows and all(len(r) == 15 and int(r[9]) >= 1 for r in gpRows)
    for r in gpRows:
        _assertValidBed12GappedPeakRow(r)
    assert not any(int(r[1]) < 21_500 and int(r[2]) > 19_800 for r in npRows)
    medSig = max(float(r[6]) for r in npRows if int(r[1]) < 39_500 and int(r[2]) > 37_800)
    hiSig = max(float(r[6]) for r in npRows if int(r[1]) < 56_500 and int(r[2]) > 54_800)
    assert hiSig > medSig > 0.1


@pytest.mark.correctness
def test_baseline_floor_desert_suppression_and_pipeline_wiring(tmp_path, monkeypatch):
    rng = np.random.default_rng(20261208)
    nBins, stepBP = 6000, 100
    # first half is closed zero-baseline desert with weak shared bumps (x = 1) and second half is open euchromatin
    mat = np.zeros((4, nBins), dtype=np.float64)
    for start in range(100, 2800, 40):
        mat[:, start : start + 8] = 1.0 + rng.uniform(0.0, 0.15, size=(4, 8))
    mat[:, 3000:] = 2.5 + rng.exponential(0.5, size=(4, 3000))
    for start in range(3200, 5800, 250):
        mat[:, start : start + 12] += rng.gamma(6.0, 2.5, size=(4, 12))

    scUnfl, detUnfl = score_loci_wls(
        mat, interval_bp=stepBP, baseline_window_bp=30_000, return_details=True
    )
    scFloor, detFloor = score_loci_wls(
        mat, interval_bp=stepBP, baseline_window_bp=30_000, return_details=True, baselineFloor=1.0
    )
    bumpMask = np.zeros(nBins, dtype=bool)
    for start in range(100, 2800, 40):
        bumpMask[start : start + 8] = True
    # post-GLS wmean_max collapses zero-cliff desert bumps relative to unfloored while keeping centering unchanged
    assert float(np.median(scUnfl[bumpMask])) > 4.0
    assert float(np.median(scFloor[bumpMask])) < 0.75
    assert float(np.median(scFloor[bumpMask])) < 0.15 * float(np.median(scUnfl[bumpMask]))
    assert float(np.median(detFloor["mean"][bumpMask])) < 0.08
    assert np.allclose(
        detFloor["centered_matrix"][:, 3300:5700],
        detUnfl["centered_matrix"][:, 3300:5700],
        atol=1.0e-12,
    )
    for badFloor in (-0.5, float("nan"), float("inf"), True):
        with pytest.raises((ValueError, TypeError)):
            score_loci_wls(mat, interval_bp=stepBP, baselineFloor=badFloor)
        with pytest.raises((ValueError, TypeError)):
            estimateDawidSkeneBudget(mat, stepBP=stepBP, baselineFloor=badFloor)

    # budget pass 1 + subsampled EM matches pass 2 exactly for both narrow (smoothBins=1) and broad (smoothBins>1)
    desertMat = np.zeros((4, 10_000), dtype=np.float64)
    for start in range(50, 9900, 35):
        desertMat[:, start : start + 7] = 0.85 + rng.uniform(0.0, 0.1, size=(4, 7))
    for start in range(200, 9800, 400):
        desertMat[:, start : start + 8] += 14.0 + rng.uniform(0.0, 2.0, size=(4, 8))

    for scaleBP in (1500.0, 6000.0):
        unflBud = estimateDawidSkeneBudget(
            desertMat, stepBP=stepBP, scaleBP=scaleBP, baselineWindowBP=30_000
        )
        exactBud, exactMeta = estimateDawidSkeneBudget(
            desertMat,
            stepBP=stepBP,
            scaleBP=scaleBP,
            baselineWindowBP=30_000,
            baselineFloor=1.0,
            returnDetails=True,
        )
        summ = summarizeChromosomeNullScale(
            desertMat,
            stepBP=stepBP,
            scaleBP=scaleBP,
            baselineWindowBP=30_000,
            baselineFloor=1.0,
            maxSubsample=200_000,
            probeWindowsBP=(20_000, 30_000, 60_000),
        )
        fin = finalizeChromosomeBudgets({"chr1": summ})["chr1"]
        assert exactMeta["baselineFloor"] == pytest.approx(1.0)
        assert fin["budgetFraction"] == pytest.approx(exactBud, abs=1.0e-6)
        assert fin["thresholdBudgets"] == pytest.approx(exactMeta["thresholdBudgets"], abs=1.0e-6)
        assert fin["replicateNullSds"] == pytest.approx(exactMeta["replicateNullSds"], rel=1.0e-12)
        # floor collapses inflated desert bump occupancy toward the true ~2% peak fraction
        assert unflBud > 0.12
        assert exactBud < 0.05

        probeBuds = ROCCO_INFERENCE.finalizeProbeWindowBudgets(
            {"chr1": summ}, (20_000, 30_000, 60_000), primaryWindowBP=30_000
        )
        assert probeBuds[30_000]["chr1"]["budgetFraction"] == pytest.approx(exactBud, abs=1.0e-6)
        assert all(probeBuds[w]["chr1"]["budgetFraction"] < 0.05 for w in (20_000, 60_000))

    # unfloored GLS anchors remain invariant under post-GLS baselineFloor=1
    _, detUnflCheck = score_loci_wls(
        mat,
        interval_bp=stepBP,
        baseline_window_bp=30_000,
        return_details=True,
        baselineFloor=None,
    )
    assert np.allclose(detFloor["mean_unfloored"], detUnflCheck["mean_unfloored"], rtol=1.0e-12)
    assert np.allclose(detFloor["bgReplicateVarVec"], detUnflCheck["bgReplicateVarVec"], rtol=1.0e-12)
    assert detFloor["bgSharedVar"] == pytest.approx(detUnflCheck["bgSharedVar"], rel=1.0e-12)
    summWithGls = summarizeChromosomeNullScale(
        mat,
        stepBP=stepBP,
        scaleBP=2000.0,
        baselineWindowBP=30_000,
        sampleScales=detFloor["sample_scales"],
        deadReplicates=detFloor["dead_replicates"],
        bgReplicateVar=detFloor["bgReplicateVarVec"],
        bgSharedVar=detFloor["bgSharedVar"],
        glsMean=detFloor["mean_unfloored"],
        glsStandardError=detFloor["standard_error"],
        baselineFloor=1.0,
    )
    summWithUnflGls = summarizeChromosomeNullScale(
        mat,
        stepBP=stepBP,
        scaleBP=2000.0,
        baselineWindowBP=30_000,
        sampleScales=detUnflCheck["sample_scales"],
        deadReplicates=detUnflCheck["dead_replicates"],
        bgReplicateVar=detUnflCheck["bgReplicateVarVec"],
        bgSharedVar=detUnflCheck["bgSharedVar"],
        glsMean=detUnflCheck["mean_unfloored"],
        glsStandardError=detUnflCheck["standard_error"],
        baselineFloor=1.0,
    )
    assert np.allclose(summWithGls["sigOutVec"], summWithUnflGls["sigOutVec"], rtol=1.0e-12)

    # sparse high-multiplier track rescales baselineFloor by invLogDivisor so true peaks survive
    sparseMat = np.zeros((4, 8000), dtype=np.float64)
    for rep in range(4):
        nz = rng.random(8000) < 0.03
        sparseMat[rep, nz] = 12.0 + rng.exponential(2.0, size=int(np.count_nonzero(nz)))
    for start in range(200, 7800, 350):
        sparseMat[:, start : start + 10] += 60.0 + rng.uniform(0.0, 10.0, size=(4, 10))
    spBud, spMeta = estimateDawidSkeneBudget(
        sparseMat, stepBP=stepBP, scaleBP=1500.0, baselineFloor=1.0, returnDetails=True
    )
    assert spMeta["logDivisor"] > 2.0
    assert 0.01 < spBud < 0.08

    # end-to-end run_rocco resolves RPGC scaleFactor, CPM calibration-block mean, and None with controls
    sizesPath, tBams, cBams = _make_control_bams(tmp_path, 20261208)
    seenWlsFloors: list[float | None] = []
    seenBudFloors: list[float | None] = []
    realWls = ROCCO_IMPL.score_loci_wls
    realSumm = ROCCO_IMPL.summarizeChromosomeNullScale

    def _spyWls(*args, **kwargs):
        seenWlsFloors.append(kwargs.get("baselineFloor"))
        return realWls(*args, **kwargs)

    def _spySumm(*args, **kwargs):
        seenBudFloors.append(kwargs.get("baselineFloor"))
        return realSumm(*args, **kwargs)

    monkeypatch.setattr(ROCCO_IMPL, "score_loci_wls", _spyWls)
    monkeypatch.setattr(ROCCO_IMPL, "summarizeChromosomeNullScale", _spySumm)

    baseCfg = {
        "genomeParams": {"chromSizesFile": str(sizesPath), "useBlacklist": False, "excludeForNorm": []},
        "inputParams": {"bamFiles": tBams},
        "countingParams": {"intervalSizeBP": 100, "normMethod": "RPGC", "scaleFactor": 2.5, "threads": 1},
        "peakParams": {"lengthScaleBP": 1200, "peakMode": None},
        "outputParams": {"outputFile": str(tmp_path / "bf_rpgc.bed"), "writeSensitivity": False},
    }
    run_rocco(baseCfg)
    assert seenWlsFloors == [pytest.approx(2.5)] and seenBudFloors == [pytest.approx(2.5)]

    seenWlsFloors.clear()
    seenBudFloors.clear()
    run_rocco({
        **baseCfg,
        "countingParams": {"intervalSizeBP": 100, "normMethod": "CPM", "threads": 1},
        "outputParams": {"outputFile": str(tmp_path / "bf_cpm.bed"), "writeSensitivity": False},
    })
    assert len(seenWlsFloors) == 1 and seenWlsFloors[0] is not None and seenWlsFloors[0] > 0.0
    assert seenBudFloors == seenWlsFloors

    seenWlsFloors.clear()
    seenBudFloors.clear()
    run_rocco({
        **baseCfg,
        "inputParams": {"bamFiles": tBams, "bamFilesControl": cBams},
        "outputParams": {"outputFile": str(tmp_path / "bf_ctrl.bed"), "writeSensitivity": False},
    })
    assert seenWlsFloors == [None] and seenBudFloors == [None]


@pytest.mark.correctness
def test_calibration_block_baseline_floor_alignment_and_eb_unbiasedness(tmp_path, monkeypatch):
    rng = np.random.default_rng(20261214)
    nBins, stepBP, scaleBP, wBP = 6000, 100, 3000.0, 30_000

    # alternating desert and euchromatin chunks separate Path-1 GLS anchors from Path-3 null scales
    mat = np.zeros((4, nBins), dtype=np.float64)
    for chunkStart in range(0, nBins, 400):
        dEnd = chunkStart + 160
        for r in range(4):
            nz = rng.random(160) < 0.25
            mat[r, chunkStart:dEnd] = np.where(nz, rng.exponential(0.25, size=160), 0.0)
        eStart = dEnd
        eEnd = min(nBins, chunkStart + 400)
        sharedVec = np.exp(rng.normal(0.0, 0.15, size=eEnd - eStart))
        for r in range(4):
            mat[r, eStart:eEnd] = rng.gamma(2.5, 0.7 * sharedVec)
        mat[:, eStart + 80 : eStart + 92] += rng.gamma(6.0, 2.0, size=(4, 12))

    # full-track summarizeCalibrationBlock matches summarizeChromosomeNullScale and keeps GLS anchors unfloored
    blkFloor = ROCCO_INFERENCE.summarizeCalibrationBlock(
        mat,
        stepBP=stepBP,
        scaleBP=scaleBP,
        baselineWindowBP=wBP,
        baselineFloor=1.0,
    )
    _, detFloor = score_loci_wls(
        mat,
        interval_bp=stepBP,
        baseline_window_bp=wBP,
        return_details=True,
        baselineFloor=1.0,
    )
    chrFloor = summarizeChromosomeNullScale(
        mat,
        stepBP=stepBP,
        scaleBP=scaleBP,
        baselineWindowBP=wBP,
        sampleScales=detFloor["sample_scales"],
        deadReplicates=detFloor["dead_replicates"],
        bgReplicateVar=detFloor["bgReplicateVarVec"],
        bgSharedVar=detFloor["bgSharedVar"],
        glsMean=detFloor["mean_unfloored"],
        glsStandardError=detFloor["standard_error"],
        baselineFloor=1.0,
    )
    assert blkFloor["valid"] is True
    assert blkFloor["baselineFloor"] == pytest.approx(1.0)
    assert np.allclose(blkFloor["sigOutVec"], chrFloor["sigOutVec"], rtol=1.0e-12, atol=1.0e-12)
    assert blkFloor["sharedBackgroundSd"] == pytest.approx(chrFloor["sharedBackgroundSd"], rel=1.0e-12, abs=1.0e-12)
    assert blkFloor["sharedBackgroundIcc"] == pytest.approx(chrFloor["sharedBackgroundIcc"], rel=1.0e-12, abs=1.0e-12)

    # interior-trimmed slice with partial validMask matches direct score_loci_wls plus _summarizeNullScaleCore
    iStart, iEnd = 400, 5600
    validMaskVec = np.ones(nBins, dtype=bool)
    validMaskVec[1000:1150] = False
    validMaskVec[4200:4320] = False
    interiorMaskVec = np.zeros(nBins, dtype=bool)
    interiorMaskVec[iStart:iEnd] = True
    evalMaskVec = validMaskVec & interiorMaskVec
    blkTrim = ROCCO_INFERENCE.summarizeCalibrationBlock(
        mat,
        stepBP=stepBP,
        scaleBP=scaleBP,
        baselineWindowBP=wBP,
        validMask=validMaskVec,
        interiorStart=iStart,
        interiorEnd=iEnd,
        baselineFloor=1.0,
    )
    _, detTrim = score_loci_wls(
        mat,
        interval_bp=stepBP,
        valid_mask=validMaskVec,
        eval_mask=evalMaskVec,
        baseline_window_bp=wBP,
        return_details=True,
        baselineFloor=1.0,
    )
    coreTrim = ROCCO_INFERENCE._summarizeNullScaleCore(
        mat,
        stepBP=stepBP,
        scaleBP=scaleBP,
        scaleMultiplier=ROCCO_INFERENCE._DEFAULT_SCALE_MULTIPLIER,
        baselineWindowBP=wBP,
        validMask=validMaskVec,
        applyLog2p1=True,
        zThresholds=ROCCO_INFERENCE._DEFAULT_DAWID_SKENE_Z_THRESHOLDS,
        sampleScales=detTrim["sample_scales"],
        deadReplicates=detTrim["dead_replicates"],
        bgReplicateVar=detTrim["bgReplicateVarVec"],
        bgSharedVar=detTrim["bgSharedVar"],
        glsMean=detTrim["mean_unfloored"],
        glsStandardError=detTrim["standard_error"],
        minBudget=ROCCO_INFERENCE._DEFAULT_MIN_BUDGET,
        maxBudget=ROCCO_INFERENCE._DEFAULT_MAX_BUDGET,
        minLogLikGain=ROCCO_INFERENCE._DEFAULT_MIN_LOG_LIK_GAIN,
        minClassSeparation=ROCCO_INFERENCE._DEFAULT_MIN_CLASS_SEPARATION,
        nSpatialBlocks=0,
        maxSubsample=ROCCO_INFERENCE._DEFAULT_BUDGET_SUBSAMPLE,
        returnSubsampled=False,
        interiorStart=iStart,
        interiorEnd=iEnd,
        baselineFloor=1.0,
    )
    assert np.allclose(blkTrim["sigOutVec"], coreTrim["sigOutVec"], rtol=1.0e-12, atol=1.0e-12)
    assert blkTrim["sharedBackgroundIcc"] == pytest.approx(coreTrim["sharedBackgroundIcc"], rel=1.0e-12, abs=1.0e-12)

    # unfloored summarizeCalibrationBlock keeps GLS null anchors active and aligns with floored summary under D3
    blkUnfl = ROCCO_INFERENCE.summarizeCalibrationBlock(
        mat,
        stepBP=stepBP,
        scaleBP=scaleBP,
        baselineWindowBP=wBP,
        baselineFloor=None,
    )
    _, detUnfl = score_loci_wls(
        mat,
        interval_bp=stepBP,
        baseline_window_bp=wBP,
        return_details=True,
        baselineFloor=None,
    )
    chrUnfl = summarizeChromosomeNullScale(
        mat,
        stepBP=stepBP,
        scaleBP=scaleBP,
        baselineWindowBP=wBP,
        sampleScales=detUnfl["sample_scales"],
        deadReplicates=detUnfl["dead_replicates"],
        bgReplicateVar=detUnfl["bgReplicateVarVec"],
        bgSharedVar=detUnfl["bgSharedVar"],
        glsMean=detUnfl["mean_unfloored"],
        glsStandardError=detUnfl["standard_error"],
        baselineFloor=None,
    )
    assert np.allclose(blkUnfl["sigOutVec"], chrUnfl["sigOutVec"], rtol=1.0e-12, atol=1.0e-12)
    assert np.allclose(blkFloor["sigOutVec"], blkUnfl["sigOutVec"], rtol=1.0e-12, atol=1.0e-12)

    # reject invalid baselineFloor values both on full tracks and before the short-interior early return
    for badFloor in (-0.5, float("nan"), float("inf"), True):
        with pytest.raises((ValueError, TypeError)):
            ROCCO_INFERENCE.summarizeCalibrationBlock(
                mat, stepBP=stepBP, scaleBP=scaleBP, baselineWindowBP=wBP, baselineFloor=badFloor
            )
        with pytest.raises((ValueError, TypeError)):
            ROCCO_INFERENCE.summarizeCalibrationBlock(
                mat,
                stepBP=stepBP,
                scaleBP=scaleBP,
                baselineWindowBP=wBP,
                interiorStart=0,
                interiorEnd=10,
                baselineFloor=badFloor,
            )
    blkSigned = ROCCO_INFERENCE.summarizeCalibrationBlock(
        np.log2(mat + 1.0) - 1.0,
        stepBP=stepBP,
        scaleBP=scaleBP,
        baselineWindowBP=wBP,
        applyLog2p1=False,
        baselineFloor=-0.5,
    )
    assert blkSigned["valid"] is True and blkSigned["baselineFloor"] == pytest.approx(-0.5)

    # end-to-end run_rocco wires resolved baselineFloor into summarizeCalibrationBlock across all norm modes
    sizesPath, tBams, cBams = _make_control_bams(tmp_path, 20261214)
    seenCalFloors: list[float | None] = []
    seenWlsFloors: list[float | None] = []
    seenBudFloors: list[float | None] = []
    sampleCalls = 0
    realCal = ROCCO_IMPL.summarizeCalibrationBlock
    realWls = ROCCO_IMPL.score_loci_wls
    realSumm = ROCCO_IMPL.summarizeChromosomeNullScale
    realSample = ROCCO_IMPL.sampleCalibrationBlocks

    def _spyCal(*args, **kwargs):
        seenCalFloors.append(kwargs.get("baselineFloor"))
        return realCal(*args, **kwargs)

    def _spyWls(*args, **kwargs):
        seenWlsFloors.append(kwargs.get("baselineFloor"))
        return realWls(*args, **kwargs)

    def _spySumm(*args, **kwargs):
        seenBudFloors.append(kwargs.get("baselineFloor"))
        return realSumm(*args, **kwargs)

    def _spySample(*args, **kwargs):
        nonlocal sampleCalls
        sampleCalls += 1
        return realSample(*args, **kwargs)

    monkeypatch.setattr(ROCCO_IMPL, "summarizeCalibrationBlock", _spyCal)
    monkeypatch.setattr(ROCCO_IMPL, "score_loci_wls", _spyWls)
    monkeypatch.setattr(ROCCO_IMPL, "summarizeChromosomeNullScale", _spySumm)
    monkeypatch.setattr(ROCCO_IMPL, "sampleCalibrationBlocks", _spySample)

    baseCfg = {
        "genomeParams": {"chromSizesFile": str(sizesPath), "useBlacklist": False, "excludeForNorm": []},
        "inputParams": {"bamFiles": tBams},
        "countingParams": {"intervalSizeBP": 100, "normMethod": "RPGC", "scaleFactor": 2.5, "threads": 1},
        "peakParams": {"lengthScaleBP": 1200, "peakMode": None},
        "outputParams": {"outputFile": str(tmp_path / "cal_rpgc.bed"), "writeSensitivity": False},
    }
    run_rocco(baseCfg)
    assert sampleCalls == 1
    assert len(seenCalFloors) >= 1 and all(f == pytest.approx(2.5) for f in seenCalFloors)
    assert seenWlsFloors == [pytest.approx(2.5)] and seenBudFloors == [pytest.approx(2.5)]

    cpmPriorsByMem = {}
    cpmFloorByMem = {}
    for lowMem in (False, True):
        seenCalFloors.clear()
        seenWlsFloors.clear()
        seenBudFloors.clear()
        sampleCalls = 0
        cpmCfg = resolveConfig({
            **baseCfg,
            "countingParams": {"intervalSizeBP": 100, "normMethod": "CPM", "threads": 1, "lowMemory": lowMem},
            "outputParams": {"outputFile": str(tmp_path / f"cal_cpm_{lowMem}.bed"), "writeSensitivity": False},
        })
        cache, _ = ROCCO_IMPL._build_chrom_cache(cpmCfg)
        assert sampleCalls == (2 if lowMem else 1)
        assert len(seenWlsFloors) == 1 and seenWlsFloors[0] is not None and seenWlsFloors[0] > 0.0
        assert len(seenCalFloors) >= 1 and all(f == pytest.approx(seenWlsFloors[0]) for f in seenCalFloors)
        assert seenBudFloors == seenWlsFloors
        cpmFloorByMem[lowMem] = float(seenWlsFloors[0])
        cpmPriorsByMem[lowMem] = np.asarray(cache["chr1"]["blockPrior"]["gwNullSds"], dtype=np.float64)
    assert cpmFloorByMem[True] == pytest.approx(cpmFloorByMem[False], rel=1.0e-5)
    assert np.allclose(cpmPriorsByMem[True], cpmPriorsByMem[False], rtol=1.0e-4, atol=1.0e-5)

    seenCalFloors.clear()
    seenWlsFloors.clear()
    seenBudFloors.clear()
    sampleCalls = 0
    run_rocco({
        **baseCfg,
        "inputParams": {"bamFiles": tBams, "bamFilesControl": cBams},
        "outputParams": {"outputFile": str(tmp_path / "cal_ctrl.bed"), "writeSensitivity": False},
    })
    assert sampleCalls == 1
    assert len(seenCalFloors) >= 1 and all(f is None for f in seenCalFloors)
    assert seenWlsFloors == [None] and seenBudFloors == [None]

    # empty calibration blocks under control-free CPM fall back cleanly to baselineFloor=None without a second scan
    def _emptySample(*args, **kwargs):
        nonlocal sampleCalls
        sampleCalls += 1
        return iter(())

    monkeypatch.setattr(ROCCO_IMPL, "sampleCalibrationBlocks", _emptySample)
    for lowMem in (False, True):
        seenCalFloors.clear()
        seenWlsFloors.clear()
        seenBudFloors.clear()
        sampleCalls = 0
        emptyCache, _ = ROCCO_IMPL._build_chrom_cache(
            resolveConfig({
                **baseCfg,
                "countingParams": {"intervalSizeBP": 100, "normMethod": "CPM", "threads": 1, "lowMemory": lowMem},
                "outputParams": {"outputFile": str(tmp_path / f"cal_empty_{lowMem}.bed"), "writeSensitivity": False},
            })
        )
        assert sampleCalls == 1
        assert seenCalFloors == [] and seenWlsFloors == [None] and seenBudFloors == [None]
        assert emptyCache["chr1"]["blockPrior"]["valid"] is False

    # multi-chromosome control-free desert plus euchromatin cohort aligns gwNullSds with sigOutVec without inflating sigmaAuto
    monkeypatch.undo()
    nChroms, nChromBins = 6, 8000
    chromSummaries: dict[str, dict] = {}
    alignedBlocks: list[dict] = []
    unalignedBlocks: list[dict] = []
    for cIdx in range(nChroms):
        cMat = np.zeros((4, nChromBins), dtype=np.float64)
        for chunkStart in range(0, nChromBins, 400):
            dEnd = chunkStart + 160
            for r in range(4):
                nz = rng.random(160) < 0.25
                cMat[r, chunkStart:dEnd] = np.where(nz, rng.exponential(0.25, size=160), 0.0)
            eStart = dEnd
            eEnd = min(nChromBins, chunkStart + 400)
            sharedVec = np.exp(rng.normal(0.0, 0.15, size=eEnd - eStart))
            for r in range(4):
                cMat[r, eStart:eEnd] = rng.gamma(2.5, 0.7 * sharedVec)
            cMat[:, eStart + 80 : eStart + 92] += rng.gamma(6.0, 2.0, size=(4, 12))

        _, cDet = score_loci_wls(
            cMat, interval_bp=stepBP, baseline_window_bp=wBP, return_details=True, baselineFloor=1.0
        )
        chromSummaries[f"chr{cIdx + 1}"] = summarizeChromosomeNullScale(
            cMat,
            stepBP=stepBP,
            scaleBP=scaleBP,
            baselineWindowBP=wBP,
            sampleScales=cDet["sample_scales"],
            deadReplicates=cDet["dead_replicates"],
            bgReplicateVar=cDet["bgReplicateVarVec"],
            bgSharedVar=cDet["bgSharedVar"],
            glsMean=cDet["mean_unfloored"],
            glsStandardError=cDet["standard_error"],
            baselineFloor=1.0,
        )
        for bStart in range(0, nChromBins - 2400 + 1, 1200):
            blkMat = cMat[:, bStart : bStart + 2400]
            alignedBlocks.append(
                ROCCO_INFERENCE.summarizeCalibrationBlock(
                    blkMat,
                    stepBP=stepBP,
                    scaleBP=scaleBP,
                    baselineWindowBP=wBP,
                    interiorStart=200,
                    interiorEnd=2200,
                    baselineFloor=1.0,
                )
            )
            unalignedBlocks.append(
                ROCCO_INFERENCE.summarizeCalibrationBlock(
                    blkMat,
                    stepBP=stepBP,
                    scaleBP=scaleBP,
                    baselineWindowBP=wBP,
                    interiorStart=200,
                    interiorEnd=2200,
                    baselineFloor=None,
                )
            )

    alignedPrior = ROCCO_INFERENCE.aggregateBlockPrior(alignedBlocks)
    unalignedPrior = ROCCO_INFERENCE.aggregateBlockPrior(unalignedBlocks)
    ebAligned = moderateChromosomeNullScales(chromSummaries, blockPrior=alignedPrior)
    ebUnaligned = moderateChromosomeNullScales(chromSummaries, blockPrior=unalignedPrior)

    chromMedSigVec = np.median(
        np.vstack([chromSummaries[c]["sigOutVec"] for c in chromSummaries]), axis=0
    )
    chromMedIcc = float(
        np.median([chromSummaries[c]["sharedBackgroundIcc"] for c in chromSummaries])
    )
    assert alignedPrior["valid"] is True
    assert np.allclose(alignedPrior["gwNullSds"], chromMedSigVec, rtol=0.05)
    assert alignedPrior["sharedBackgroundIcc"] == pytest.approx(chromMedIcc, abs=0.05)
    assert all(abs(ebAligned["perChrom"][c]["dBar"]) < 0.05 for c in chromSummaries)
    assert ebAligned["autosomalDispersion"] < 0.05
    assert np.allclose(unalignedPrior["gwNullSds"], chromMedSigVec, rtol=0.05)
    assert ebUnaligned["autosomalDispersion"] < 0.05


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


@pytest.mark.correctness
def test_output_prefix_consistency_and_explicit_output_file_override(tmp_path):
    sizesFile = tmp_path / "tiny.sizes"
    sizesFile.write_text("chr1\t20000\n", encoding="utf-8")
    rng = np.random.default_rng(202612071)
    bams = []
    for rep in range(3):
        frags = [(int(s), 150, 60, 0) for s in rng.integers(0, 19_800, size=60)]
        for _ in range(25):
            frags.append((int(8_000 + rng.integers(0, 400)), 150, 60, 0))
        bp = tmp_path / f"pref_{rep}.bam"
        _write_paired_bam(bp, {"chr1": 20_000}, {"chr1": frags})
        bams.append(str(bp))

    prefixPath = tmp_path / "demo_out"
    baseCfg = {
        "genomeParams": {"chromSizesFile": str(sizesFile), "useBlacklist": False, "excludeForNorm": []},
        "inputParams": {"bamFiles": bams},
        "countingParams": {"intervalSizeBP": 100, "normMethod": "RPGC", "threads": 1},
        "peakParams": {"lengthScaleBP": 1200, "budget": 0.08, "broadMinPeakBP": 300},
        "outputParams": {"outputPrefix": str(prefixPath)},
    }
    res = run_rocco(baseCfg)
    assert res["outputFile"] == f"{prefixPath}.bed"
    assert res["narrowPeakFile"] == f"{prefixPath}.narrowPeak"
    assert res["gappedPeakFile"] == f"{prefixPath}.gappedPeak"
    assert res["sensitivityFile"] == f"{prefixPath}.sensitivity.tsv"
    for key in ("outputFile", "narrowPeakFile", "gappedPeakFile", "sensitivityFile"):
        assert Path(res[key]).is_file()

    # explicit outputFile overrides only the BED path while outputPrefix governs derived outputs
    explicitBed = tmp_path / "custom_bed.bed"
    cfgBoth = resolveConfig(
        {**baseCfg, "outputParams": {"outputFile": str(explicitBed), "outputPrefix": str(tmp_path / "alt_pref")}}
    )
    assert cfgBoth.outputParams.outputFile == str(explicitBed.resolve())
    assert cfgBoth.outputParams.outputPrefix == str((tmp_path / "alt_pref").resolve())

    # explicit scoreMinEffect without peakMode avoids broad-mode collision while explicit both still raises
    cfgEff = resolveConfig({**baseCfg, "peakParams": {"lengthScaleBP": 1200, "scoreMinEffect": 0.25}})
    assert cfgEff.peakParams.peakMode == "narrow"
    with pytest.raises(ValueError, match="Broad peak mode requires z-score optimization"):
        resolveConfig({**baseCfg, "peakParams": {"lengthScaleBP": 1200, "scoreMinEffect": 0.25, "peakMode": "both"}})


@pytest.mark.correctness
def test_uncached_chrom_single_pass_parity_and_concise_info_logging(tmp_path, caplog):
    import logging

    # verify two-pointer broad block mapping handles strong runs bridging two broad parents
    chromCacheBridge = {
        "chr1": {
            "intervals": np.arange(0, 600, 100, dtype=np.int64),
            "solution": np.array([1, 1, 1, 1, 1, 0], dtype=np.uint8),
            "scores": np.array([2.0, 2.0, -5.0, 2.0, 2.0, -5.0], dtype=np.float64),
            "gamma": 0.1,
            "intervalBP": 100,
            "endBP": 600,
            "solveMetadata": {"selectionPenalty": 0.0},
            "lengthScale": {"scaleBP": 100.0},
        }
    }
    bridgeRecs, bridgeBlocks = ROCCO_IMPL._build_broad_parent_records(
        chromCacheBridge,
        {"chr1": {"resolvedBudgetFraction": 0.5}},
        {"broadMaxGapBP": 50, "broadMinPeakBP": 100},
    )
    assert bridgeRecs == [("chr1", 0, 200), ("chr1", 300, 500)]
    assert bridgeBlocks[("chr1", 0, 200)] == [(0, 200)]
    assert bridgeBlocks[("chr1", 300, 500)] == [(300, 500)]

    # run 2 chroms with chrX excluded from norm so chrX takes the uncached single-pass trim path
    sizes = {"chr1": 40_000, "chrX": 40_000}
    sizesFile = tmp_path / "two_uncached.sizes"
    sizesFile.write_text("chr1\t40000\nchrX\t40000\n", encoding="utf-8")
    rng = np.random.default_rng(202612072)
    bams = []
    for rep in range(3):
        fragsByC = {}
        for c in ("chr1", "chrX"):
            frags = [(int(s), 150, 60, 0) for s in rng.integers(5_000, 35_000, size=80)]
            for _ in range(30):
                frags.append((int(18_000 + rng.integers(0, 400)), 150, 60, 0))
            fragsByC[c] = frags
        bp = tmp_path / f"unc_{rep}.bam"
        _write_paired_bam(bp, sizes, fragsByC)
        bams.append(str(bp))

    cfgDict = {
        "genomeParams": {"chromSizesFile": str(sizesFile), "useBlacklist": False, "excludeForNorm": ["chrX"]},
        "inputParams": {"bamFiles": bams},
        "countingParams": {"intervalSizeBP": 100, "normMethod": "RPGC", "threads": 1},
        "peakParams": {"lengthScaleBP": 1200, "budget": 0.05, "broadMinPeakBP": 300},
        "outputParams": {"outputPrefix": str(tmp_path / "log_check")},
    }
    with caplog.at_level(logging.INFO, logger="rocco"):
        caplog.clear()
        res = run_rocco(cfgDict)
    infoMsgs = [r.getMessage() for r in caplog.records if r.levelno == logging.INFO]
    assert 8 <= len(infoMsgs) <= 20
    assert not any("Reading chromosome track:" in m for m in infoMsgs)
    assert not any("Dawid-Skene budget estimate:" in m for m in infoMsgs)
    assert not any("rocco_broad_scored_" in m for m in infoMsgs)
    assert any(m.startswith("Final narrowPeak output:") for m in infoMsgs)
    assert any(m.startswith("Final gappedPeak output:") for m in infoMsgs)

    # verify chrX track read via uncached single-pass matches explicit cached chromRange read
    resolved = resolveConfig(cfgDict)
    with ROCCO_READTRACKS.openCcountsReader(resolved, chromSizes=resolved.genomeParams.chromSizes) as rUncached, \
         ROCCO_READTRACKS.openCcountsReader(resolved, chromSizes=resolved.genomeParams.chromSizes) as rCached:
        normUnc, _ = ROCCO_READTRACKS.buildNormalization(rUncached, resolved, resolved.genomeParams.chromSizes, {})
        normCac, _ = ROCCO_READTRACKS.buildNormalization(rCached, resolved, resolved.genomeParams.chromSizes, {})
        for sid in rCached.sampleIDs:
            rCached.chromRange(sid, "chrX")
        trUnc = ROCCO_READTRACKS.readChromosomeTrack(rUncached, normUnc, "chrX", resolved.genomeParams.chromSizes, {})
        trCac = ROCCO_READTRACKS.readChromosomeTrack(rCached, normCac, "chrX", resolved.genomeParams.chromSizes, {})
    assert trUnc is not None and trCac is not None
    assert trUnc["startBP"] == trCac["startBP"]
    assert trUnc["endBP"] == trCac["endBP"]
    np.testing.assert_array_equal(trUnc["intervals"], trCac["intervals"])
    np.testing.assert_allclose(trUnc["normMatrix"], trCac["normMatrix"], rtol=0.0, atol=1e-12)
    assert Path(res["outputFile"]).is_file()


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
def test_tier0_hygiene_config_dp_pooling_minlength_sensitivity_and_probes(tmp_path, monkeypatch):
    sizesFile = tmp_path / "hygiene.sizes"
    sizesFile.write_text("chr1\t20000\nchrX\t20000\n", encoding="utf-8")
    bams = []
    rng = np.random.default_rng(202612079)
    for rep in range(3):
        frags = {
            "chr1": [(int(s), 150, 60, 0) for s in rng.integers(1_000, 19_000, size=60)],
            "chrX": [(int(s), 150, 60, 0) for s in rng.integers(1_000, 19_000, size=60)],
        }
        bp = tmp_path / f"hyg_{rep}.bam"
        _write_paired_bam(bp, {"chr1": 20_000, "chrX": 20_000}, frags)
        bams.append(str(bp))

    baseCfg = {
        "genomeParams": {"chromSizesFile": str(sizesFile), "useBlacklist": False, "excludeForNorm": ["chrX"]},
        "inputParams": {"bamFiles": bams},
        "countingParams": {"intervalSizeBP": 50, "normMethod": "RPGC", "threads": 1},
        "peakParams": {"lengthScaleBP": 1200},
        "outputParams": {"outputPrefix": str(tmp_path / "hyg_out")},
    }

    # negative peakParams selectionPenalty is rejected
    with pytest.raises(ValueError, match="selectionPenalty"):
        resolveConfig({**baseCfg, "peakParams": {**baseCfg["peakParams"], "selectionPenalty": -0.1}})

    # solve_chrom_exact handles empty scores cleanly when budget is None while rejecting empty with budget
    emptySol, emptyObj, emptyMeta = solve_chrom_exact(
        np.empty(0, dtype=np.float64),
        budget=None,
        gamma=0.5,
        selection_penalty=0.25,
        return_details=True,
    )
    assert emptySol.shape == (0,) and emptySol.dtype == np.uint8
    assert emptyObj == 0.0 and emptyMeta["selected_count"] == 0 and emptyMeta["selected_fraction"] == 0.0
    with pytest.raises(ValueError, match="at least one score"):
        solve_chrom_exact(np.empty(0, dtype=np.float64), budget=0.05)

    # minLengthBP filters strong runs before broad seeding and programmatic negative strongPen stays <= strongPen
    capturedWeakPens: list[float] = []
    realSolve = ROCCO_IMPL.solve_chrom_exact

    def _spySolve(scores, **kwargs):
        capturedWeakPens.append(float(kwargs.get("selection_penalty", 0.0)))
        return realSolve(scores, **kwargs)

    monkeypatch.setattr(ROCCO_IMPL, "solve_chrom_exact", _spySolve)
    # bin 1 is a 100 bp strong peak (< 300 bp) while bins 6-8 form a 300 bp strong peak (>= 300 bp)
    solVec = np.array([0, 1, 0, 0, 0, 0, 1, 1, 1, 0], dtype=np.uint8)
    zVec = np.array([-1.0, 3.0, 2.0, -1.0, -1.0, 2.0, 3.0, 3.0, 3.0, 2.0], dtype=np.float64)
    broadCache = {
        "chr1": {
            "intervals": np.arange(10, dtype=np.int64) * 100,
            "endBP": 1000,
            "intervalBP": 100,
            "solution": solVec,
            "scores": zVec,
            "blacklistMask": np.zeros(10, dtype=bool),
            "gamma": 0.1,
            "solveMetadata": {"selectionPenalty": -0.4},
            "lengthScale": {"scaleBP": 100.0},
        }
    }
    recs, bmap = ROCCO_IMPL._build_broad_parent_records(
        broadCache,
        {"chr1": {"resolvedBudgetFraction": 0.2}},
        {"broadMaxGapBP": 100, "broadMinPeakBP": 100, "minLengthBP": 300},
    )
    assert capturedWeakPens == [-0.4]
    assert recs == [("chr1", 500, 1000)]
    assert bmap[("chr1", 500, 1000)] == [(600, 900)]
    monkeypatch.undo()

    # sensitivity TSV gamma axis logs bin-scaled dpGamma (incorporating 100 / intervalBP)
    resFixed = run_rocco(
        {
            **baseCfg,
            "peakParams": {"lengthScaleBP": 1200, "gamma": 0.5, "budget": 0.05, "peakMode": None},
            "outputParams": {"outputPrefix": str(tmp_path / "sens_gamma_fixed"), "writeSensitivity": True},
        }
    )
    fixedRows = [
        ln.split("\t")
        for ln in Path(resFixed["sensitivityFile"]).read_text(encoding="utf-8").splitlines()[1:]
        if ln.strip()
    ]
    gwFixedGamma = {r[2]: float(r[3]) for r in fixedRows if r[0] == "GENOME_WIDE" and r[1] == "gamma"}
    assert gwFixedGamma["1x"] == pytest.approx(1.0, abs=1e-6)
    assert gwFixedGamma["0.5x"] == pytest.approx(0.5, abs=1e-6)
    assert gwFixedGamma["2x"] == pytest.approx(2.0, abs=1e-6)

    # probeSubView smoothed floor deficit matches standalone summarizeChromosomeNullScale when smoothBins > 1
    rngP = np.random.default_rng(202612080)
    nBins = 8_000
    # baseline wave crosses baselineFloor so the floor clamp transitions across smoothBins > 1
    waveVec = 0.6 + 1.4 * (0.5 + 0.5 * np.sin(2.0 * np.pi * np.arange(nBins) / 1600.0))
    probeMat = rngP.poisson(waveVec[None, :], size=(4, nBins)).astype(np.float64) + rngP.uniform(0.0, 0.15, size=(4, nBins))
    for st in range(200, nBins - 200, 500):
        probeMat[:, st : st + 25] += rngP.poisson(10.0, size=(4, 25))
    probeWins = (25_000, 100_000, 250_000)
    primFloorSum = summarizeChromosomeNullScale(
        probeMat,
        stepBP=100,
        scaleBP=20_000.0,
        baselineWindowBP=25_000,
        baselineFloor=1.5,
        probeWindowsBP=probeWins,
        probeMaxSubsample=50_000,
    )
    assert primFloorSum["smoothBins"] > 1
    # primary probe window must match smoothedSubMat bit-for-bit on floored smoothed exceedances
    primProbe = primFloorSum["probeSummaries"][25_000]
    np.testing.assert_allclose(
        primProbe["smoothedSubMat"],
        primFloorSum["smoothedSubMat"],
        rtol=0.0,
        atol=1e-6,
    )
    # non-primary probe window budget matches direct standalone summary with baselineFloor
    probeFloorBuds = ROCCO_INFERENCE.finalizeProbeWindowBudgets({"chr1": primFloorSum}, probeWins)
    dirFloorSum = summarizeChromosomeNullScale(
        probeMat,
        stepBP=100,
        scaleBP=20_000.0,
        baselineWindowBP=100_000,
        baselineFloor=1.5,
    )
    dirFloorBud = finalizeChromosomeBudgets({"chr1": dirFloorSum})["chr1"]
    assert probeFloorBuds[100_000]["chr1"]["budgetFraction"] == pytest.approx(
        dirFloorBud["budgetFraction"], abs=0.005
    )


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
def test_zero_centered_scores_ds_null_gate_and_broad_gap_cutoff(tmp_path):
    # zero-centered GLS preserves weak-enrichment peaks (0 < Z < 1/2)
    rng = np.random.default_rng(20261209)
    nBins, stepBP = 4000, 100
    bgMat = rng.normal(3.0, 0.25, size=(4, nBins))
    peakMaskVec = np.zeros(nBins, dtype=bool)
    for start in range(250, 3750, 350):
        peakMaskVec[start : start + 15] = True
        bgMat[:, start : start + 15] += 1.2 + rng.normal(0.0, 0.15, size=(4, 15))
    scoresVec, details = score_loci_wls(
        np.maximum(bgMat, 0.0),
        interval_bp=stepBP,
        baseline_window_bp=30_000,
        return_details=True,
        scoreMode="student",
    )
    assert abs(float(np.median(scoresVec[~peakMaskVec]))) < 0.20
    peakMedZ = float(np.median(scoresVec[peakMaskVec]))
    assert peakMedZ > 2.5
    solVec, _ = solve_chrom_exact(scoresVec, budget=0.05, gamma=0.5)
    tp = int(np.count_nonzero((solVec > 0) & peakMaskVec))
    fp = int(np.count_nonzero((solVec > 0) & ~peakMaskVec))
    assert tp / int(np.count_nonzero(peakMaskVec)) > 0.80
    assert tp / max(tp + fp, 1) > 0.90

    # zero-signal Dawid-Skene gate zeroes auto-budget contigs with median(thresholdBudgets) <= 0
    nullChromBud = {"resolvedBudgetFraction": 0.005, "thresholdBudgets": [0.0, 0.0, 0.01]}
    activeChromBud = {"resolvedBudgetFraction": 0.03, "thresholdBudgets": [0.0, 0.02, 0.04]}
    assert ROCCO_IMPL._effectiveSolveBudget(nullChromBud, explicitBudget=None) == 0.0
    assert ROCCO_IMPL._effectiveSolveBudget(nullChromBud, explicitBudget=0.05) == pytest.approx(0.005)
    assert ROCCO_IMPL._effectiveSolveBudget(activeChromBud, explicitBudget=None) == pytest.approx(0.03)

    # broad gap-merge threshold scales with half of weakPenalty on zero-centered scores
    intervalsVec = np.arange(0, 2000, 100, dtype=np.int64)
    strongSolVec = np.zeros(20, dtype=np.uint8)
    strongSolVec[2:5] = 1
    strongSolVec[8:11] = 1
    baseBroadScoresVec = np.zeros(20, dtype=np.float64)
    baseBroadScoresVec[2:5] = 2.5
    baseBroadScoresVec[8:11] = 2.5
    peakCfg = {"broadMaxGapBP": 1000, "broadMinPeakBP": 200}

    hiGapScoresVec = baseBroadScoresVec.copy()
    hiGapScoresVec[5:8] = 0.32
    loGapScoresVec = baseBroadScoresVec.copy()
    loGapScoresVec[5:8] = 0.12

    def _runBroad(scVec: np.ndarray):
        cache = {
            "chr1": {
                "scores": scVec,
                "intervals": intervalsVec,
                "endBP": 2000,
                "intervalBP": 100,
                "gamma": 0.5,
                "solution": strongSolVec.copy(),
                "solveMetadata": {"selectionPenalty": 1.0},
            }
        }
        return ROCCO_IMPL._build_broad_parent_records(
            cache, {"chr1": {"resolvedBudgetFraction": 0.05}}, peakCfg
        )

    hiParents, hiBlocks = _runBroad(hiGapScoresVec)
    loParents, loBlocks = _runBroad(loGapScoresVec)
    assert len(hiParents) == 1 and len(hiBlocks[hiParents[0]]) == 2
    assert len(loParents) == 2 and all(len(loBlocks[p]) == 1 for p in loParents)

    # end-to-end two-contig BAM run gates chrNull to zero calls and preserves unit default Jaccard
    chromSizes = {"chrActive": 200_000, "chrNull": 200_000}
    sizesPath = tmp_path / "two_contig.sizes"
    sizesPath.write_text(
        "\n".join(f"{c}\t{n}" for c, n in chromSizes.items()) + "\n",
        encoding="utf-8",
    )
    bamPaths: list[str] = []
    for rep in range(3):
        repRng = np.random.default_rng(202612090 + rep)
        activeReads: list[tuple[int, bool, int, str | None]] = []
        nullReads: list[tuple[int, bool, int, str | None]] = []
        for pos in repRng.integers(0, 199_900, size=2400):
            activeReads.append((int(pos), bool(repRng.integers(0, 2)), 60, None))
        for pos in repRng.integers(0, 199_900, size=2400):
            nullReads.append((int(pos), bool(repRng.integers(0, 2)), 60, None))
        for pStart in range(10_000, 190_000, 15_000):
            for _ in range(70):
                pos = int(repRng.integers(pStart, pStart + 500))
                activeReads.append((pos, bool(repRng.integers(0, 2)), 60, None))
            for _ in range(70):
                pos = int(repRng.integers(pStart + 800, pStart + 1300))
                activeReads.append((pos, bool(repRng.integers(0, 2)), 60, None))
            for _ in range(45):
                pos = int(repRng.integers(pStart, pStart + 1300))
                activeReads.append((pos, bool(repRng.integers(0, 2)), 60, None))
        bamPath = tmp_path / f"rep{rep}.bam"
        _write_single_end_bam(
            bamPath,
            chromSizes,
            {"chrActive": activeReads, "chrNull": nullReads},
        )
        bamPaths.append(str(bamPath))

    outPrefix = tmp_path / "zero_centered_e2e"
    res = run_rocco(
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
                "threads": 1,
            },
            "peakParams": {"lengthScaleBP": 1200, "peakMode": "both"},
            "outputParams": {
                "outputPrefix": str(outPrefix),
                "writeSensitivity": True,
            },
        }
    )
    bedRows = [
        ln.split("\t")
        for ln in Path(res["outputFile"]).read_text(encoding="utf-8").splitlines()
        if ln.strip()
    ]
    activeBed = [r for r in bedRows if r[0] == "chrActive"]
    nullBed = [r for r in bedRows if r[0] == "chrNull"]
    assert len(activeBed) >= 8
    assert len(nullBed) == 0

    gpRows = [
        ln.split("\t")
        for ln in Path(res["gappedPeakFile"]).read_text(encoding="utf-8").splitlines()
        if ln.strip()
    ]
    assert len([r for r in gpRows if r[0] == "chrActive"]) >= 1
    assert len([r for r in gpRows if r[0] == "chrNull"]) == 0
    for r in gpRows:
        pStart, pEnd = int(r[1]), int(r[2])
        nBlk = int(r[9])
        blkSizes = [int(x) for x in r[10].rstrip(",").split(",") if x]
        blkStarts = [int(x) for x in r[11].rstrip(",").split(",") if x]
        assert len(blkSizes) == nBlk and len(blkStarts) == nBlk
        assert blkStarts[0] == 0
        assert pStart + blkStarts[-1] + blkSizes[-1] == pEnd

    sensLines = Path(res["sensitivityFile"]).read_text(encoding="utf-8").splitlines()
    hdr = sensLines[0].split("\t")
    defIdx, jacIdx, pkIdx = hdr.index("isDefault"), hdr.index("jaccardVsDefault"), hdr.index("peakCount")
    defaultRows = [ln.split("\t") for ln in sensLines[1:] if ln.strip() and ln.split("\t")[defIdx] == "true"]
    assert len(defaultRows) >= 4
    assert all(float(r[jacIdx]) == pytest.approx(1.0, abs=1e-9) for r in defaultRows)
    nullDefRows = [r for r in defaultRows if r[0] == "chrNull"]
    assert len(nullDefRows) >= 1 and all(int(r[pkIdx]) == 0 for r in nullDefRows)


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
def test_config_and_end_to_end_run_rocco_gls_score_modes(tmp_path):
    chromSizes = {"chr1": 150_000}
    sizesPath = tmp_path / "chrom.sizes"
    sizesPath.write_text("chr1\t150000\n", encoding="utf-8")

    bamPaths: list[str] = []
    for rep in range(3):
        repRng = np.random.default_rng(202612120 + rep)
        reads: list[tuple[int, bool, int, str | None]] = []
        for pos in repRng.integers(0, 149_900, size=2200):
            reads.append((int(pos), bool(repRng.integers(0, 2)), 60, None))
        for pStart in range(10_000, 140_000, 15_000):
            for _ in range(70):
                pos = int(repRng.integers(pStart, pStart + 500))
                reads.append((pos, bool(repRng.integers(0, 2)), 60, None))
            for _ in range(70):
                pos = int(repRng.integers(pStart + 800, pStart + 1300))
                reads.append((pos, bool(repRng.integers(0, 2)), 60, None))
            for _ in range(45):
                pos = int(repRng.integers(pStart, pStart + 1300))
                reads.append((pos, bool(repRng.integers(0, 2)), 60, None))
        bamPath = tmp_path / f"gls_rep{rep}.bam"
        _write_single_end_bam(bamPath, chromSizes, {"chr1": reads})
        bamPaths.append(str(bamPath))

    baseCfg = {
        "genomeParams": {
            "chromSizesFile": str(sizesPath),
            "useBlacklist": False,
            "excludeForNorm": [],
        },
        "inputParams": {"bamFiles": bamPaths},
        "countingParams": {"intervalSizeBP": 100, "normMethod": "RPGC", "threads": 1},
        "peakParams": {
            "lengthScaleBP": 1200,
            "peakMode": "both",
            "gamma": 1.0,
        },
        "outputParams": {
            "outputPrefix": str(tmp_path / "e2e_base"),
            "writeSensitivity": True,
        },
    }

    # verify invalid scoreMode fails cleanly and explicit null resolves to a valid mode
    with pytest.raises(ValueError, match="scoreMode"):
        resolveConfig(applyConfigOverrides(baseCfg, ["peakParams.scoreMode=bogus"]))
    nullModeCfg = resolveConfig(applyConfigOverrides(baseCfg, ["peakParams.scoreMode=null"]))
    assert nullModeCfg.peakParams.scoreMode in {"wald", "student"}

    for mode in ("wald", "student"):
        overridden = applyConfigOverrides(
            baseCfg,
            [
                f"peakParams.scoreMode={mode}",
                f"outputParams.outputPrefix={tmp_path / f'e2e_{mode}'}",
            ],
        )
        resolved = resolveConfig(overridden)
        assert resolved.peakParams.scoreMode == mode
        res = run_rocco(resolved)
        bedLines = [
            ln
            for ln in Path(res["outputFile"]).read_text(encoding="utf-8").splitlines()
            if ln.strip()
        ]
        npLines = [
            ln
            for ln in Path(res["narrowPeakFile"]).read_text(encoding="utf-8").splitlines()
            if ln.strip()
        ]
        gpLines = [
            ln
            for ln in Path(res["gappedPeakFile"]).read_text(encoding="utf-8").splitlines()
            if ln.strip()
        ]
        # baselineFloor RPGC tracks preserve planted peaks and broad parents
        assert len(bedLines) >= 8
        assert len(npLines) >= 8
        assert len(gpLines) >= 1
        for row in gpLines:
            _assertValidBed12GappedPeakRow(row.split("\t"))
        sensLines = Path(res["sensitivityFile"]).read_text(encoding="utf-8").splitlines()
        hdr = sensLines[0].split("\t")
        defIdx, jacIdx = hdr.index("isDefault"), hdr.index("jaccardVsDefault")
        defRows = [
            ln.split("\t")
            for ln in sensLines[1:]
            if ln.strip() and ln.split("\t")[defIdx] == "true"
        ]
        assert len(defRows) >= 4
        assert all(float(r[jacIdx]) == pytest.approx(1.0, abs=1e-9) for r in defRows)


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


def test_d2_pooled_damped_variance_curve_and_shot_noise_floor():
    rng = np.random.default_rng(20261211)
    m, n = 4, 14_000
    multVec = np.array([0.25, 0.75, 1.5, 4.0], dtype=np.float64)
    baseRateVec = 4.0 + 0.5 * np.sin(np.arange(n, dtype=np.float64) / 200.0)
    sigMaskVec = np.zeros(n, dtype=bool)
    for pos in range(200, n - 200, 350):
        baseRateVec[pos : pos + 16] += 45.0
        sigMaskVec[pos : pos + 16] = True
    lamMat = baseRateVec[None, :] / multVec[:, None]
    countsMat = rng.poisson(lamMat)
    dataMat = countsMat.astype(np.float64) * multVec[:, None]

    _, det = score_loci_wls(
        dataMat,
        interval_bp=50,
        baseline_window_bp=None,
        applyLog2p1=True,
        sampleMultipliers=multVec,
        return_details=True,
        returnCurveDetails=True,
        returnAux=True,
    )
    for key in (
        "smLogVMat",
        "centersVec",
        "innerVec",
        "alphaHat",
        "gammaBioVec",
        "activeIdxVec",
        "stSubVec",
        "subIdxVec",
        "xSubVec",
        "stratumIdx",
        "sigmaLocMat",
    ):
        assert key in det
    smLogVMat = np.asarray(det["smLogVMat"], dtype=np.float64)
    centersVec = np.asarray(det["centersVec"], dtype=np.float64)
    assert smLogVMat.shape[0] == m and smLogVMat.shape[1] == centersVec.size
    assert float(det["alphaHat"]) > 0.0
    assert np.all(np.asarray(det["gammaBioVec"], dtype=np.float64) >= 0.0)
    assert np.all(np.diff(centersVec) > 0.0)
    assert np.isfinite(det["standard_error"]).all() and np.all(det["standard_error"] > 0.0)
    # under log2(Y+1) Poisson shot noise, bright peaks have smaller variance than low-count background
    assert float(np.median(det["sigmaLocMat"][:, sigMaskVec])) < float(
        np.median(det["sigmaLocMat"][:, ~sigMaskVec])
    )
    # shallow high-multiplier replicate has larger per-locus SD than deep replicate
    assert float(np.median(det["sigmaLocMat"][-1])) > float(np.median(det["sigmaLocMat"][0]))

    # non-separable m=5 replicate-specific peak spike calibrates peak SE via damped local weights
    m5, n5 = 5, 14_000
    xPeakTrue = np.full(n5, 0.5, dtype=np.float64)
    grid5Vec = np.arange(n5, dtype=np.float64)
    pkMask5 = np.zeros(n5, dtype=bool)
    for pos in range(200, n5 - 200, 350):
        xPeakTrue[pos - 20 : pos + 21] += 6.0 * np.exp(-0.5 * ((grid5Vec[pos - 20 : pos + 21] - pos) / 6.0) ** 2)
        pkMask5[pos - 5 : pos + 6] = True
    pkFrac5 = np.clip((xPeakTrue - 0.5) / 6.0, 0.0, 1.0)
    var5Mat = np.broadcast_to((0.05 + 0.15 * pkFrac5 ** 2)[None, :], (m5, n5)).copy()
    var5Mat[0] *= 1.0 + 15.0 * pkFrac5 ** 2
    z5Mat = xPeakTrue[None, :] + rng.normal(0.0, 1.0, size=(m5, n5)) * np.sqrt(var5Mat)
    _, det5 = score_loci_wls(
        z5Mat,
        interval_bp=50,
        baseline_window_bp=None,
        applyLog2p1=False,
        return_details=True,
        returnAux=True,
    )
    empSdPeak = float(np.std(det5["mean"][pkMask5] - xPeakTrue[pkMask5], ddof=1))
    medSePeak = float(np.median(det5["standard_error"][pkMask5]))
    assert 0.70 <= empSdPeak / medSePeak <= 1.45
    assert float(np.median(det5["sigmaLocMat"][0, pkMask5])) > 1.8 * float(
        np.median(det5["sigmaLocMat"][1, pkMask5])
    )

    # signed log2 ratio mode with applyLog2p1=False ignores sampleMultipliers cleanly
    signedMat = np.log2(dataMat + 1.0) - np.log2(4.0 + 1.0)
    scNoMult, detNoMult = score_loci_wls(
        signedMat,
        interval_bp=50,
        baseline_window_bp=None,
        applyLog2p1=False,
        sampleMultipliers=None,
        return_details=True,
        returnCurveDetails=True,
    )
    scWithMult, detWithMult = score_loci_wls(
        signedMat,
        interval_bp=50,
        baseline_window_bp=None,
        applyLog2p1=False,
        sampleMultipliers=multVec,
        return_details=True,
        returnCurveDetails=True,
    )
    assert float(detWithMult["alphaHat"]) == 0.0
    assert np.allclose(scNoMult, scWithMult, rtol=1e-12, atol=1e-12)
    assert "smLogVMat" in detNoMult

    # default path omits opt-in curve and aux payloads
    _, detDefault = score_loci_wls(
        dataMat,
        interval_bp=50,
        baseline_window_bp=None,
        applyLog2p1=True,
        sampleMultipliers=multVec,
        return_details=True,
    )
    assert "smLogVMat" not in detDefault and "sigmaLocMat" not in detDefault

    # sparse-closed heterogeneous-depth cohort preserves gammaBioVec order and top-stratum log-variance
    nSp, thetaSp = 30_000, 20.0
    sMultSp = np.array([0.25, 0.67, 1.50, 4.00], dtype=np.float64)
    arLatent = np.empty(nSp, dtype=np.float64)
    arLatent[0] = rng.normal(0.0, 0.25)
    arEps = rng.normal(0.0, 0.25 * np.sqrt(1.0 - 0.35 ** 2), size=nSp - 1)
    for idx in range(1, nSp):
        arLatent[idx] = 0.35 * arLatent[idx - 1] + arEps[idx - 1]
    rateSp = 4.5 * np.exp(arLatent - 0.5 * (0.25 ** 2))
    rateSp[: int(0.60 * nSp)] *= 0.08
    gridSp = np.arange(nSp, dtype=np.float64)
    for pos in range(150, nSp - 100, 450):
        lo, hi = max(0, pos - 12), min(nSp, pos + 13)
        rateSp[lo:hi] += 40.0 * np.exp(-0.5 * ((gridSp[lo:hi] - pos) / 3.5) ** 2)
    lamSpMat = rateSp[None, :] / sMultSp[:, None]
    dataSpMat = rng.poisson(rng.gamma(thetaSp, lamSpMat / thetaSp)).astype(np.float64) * sMultSp[:, None]
    mcSpMat = np.empty((24, 4, nSp), dtype=np.float64)
    for rIdx in range(24):
        mcSpMat[rIdx] = np.log2(
            rng.poisson(rng.gamma(thetaSp, lamSpMat / thetaSp)).astype(np.float64) * sMultSp[:, None] + 1.0
        )
    varTrueSpMat = np.maximum(np.var(mcSpMat, axis=0, ddof=1), 1.0e-10)

    _, detSp = score_loci_wls(
        dataSpMat,
        interval_bp=100,
        baseline_window_bp=30_000,
        applyLog2p1=True,
        sampleMultipliers=sMultSp,
        return_details=True,
        returnCurveDetails=True,
    )
    gammaBioSp = np.asarray(detSp["gammaBioVec"], dtype=np.float64)
    assert np.all(np.diff(gammaBioSp) > 0.0)
    smLogVSp = np.asarray(detSp["smLogVMat"], dtype=np.float64)
    stSubSp = np.asarray(detSp["stSubVec"], dtype=np.int64)
    subIdxSp = np.asarray(detSp["subIdxVec"], dtype=np.int64)
    xSubSp = np.asarray(detSp["xSubVec"], dtype=np.float64)
    actIdxSp = np.asarray(detSp["activeIdxVec"], dtype=np.int64)
    alphaSp = float(detSp["alphaHat"])
    lSpMat = np.log2(dataSpMat + 1.0)
    bSpMat = ROCCO_INFERENCE._rolling_median_baseline(lSpMat, window_bins=int(detSp["centeringWindowBins"]))
    lHatSpMat = bSpMat[actIdxSp][:, subIdxSp] + xSubSp[None, :]
    kGrid = np.arange(85, dtype=np.float64)
    lgammaGrid = np.array([math.lgamma(int(ki) + 1) for ki in kGrid], dtype=np.float64)
    tSubSpMat = np.zeros_like(lHatSpMat)
    for aIdx in range(actIdxSp.size):
        sVal = float(sMultSp[actIdxSp[aIdx]])
        lkRow = np.log2(sVal * kGrid + 1.0)
        lhRow = lHatSpMat[aIdx]
        posMask = lhRow > 0.0
        yhRow = np.where(posMask, np.exp2(lhRow) - 1.0, 0.0)
        lamRow = np.where(posMask, yhRow / sVal, 0.0)
        hiMask = posMask & (lamRow >= 28.0)
        loMask = posMask & (lamRow < 28.0)
        if np.any(hiMask):
            tSubSpMat[aIdx, hiMask] = (sVal * yhRow[hiMask]) / (
                (math.log(2.0) ** 2) * (yhRow[hiMask] + 1.0) ** 2
            )
        if np.any(loMask):
            lamLo = lamRow[loMask][:, None]
            pmfMat = np.exp(-lamLo + kGrid[None, :] * np.log(np.maximum(lamLo, 1.0e-300)) - lgammaGrid[None, :])
            dMat = lkRow[None, :] - lhRow[loMask][:, None]
            tSubSpMat[aIdx, loMask] = np.maximum(
                np.sum(pmfMat * dMat * dMat, axis=1) - np.sum(pmfMat * dMat, axis=1) ** 2, 0.0
            )
    topErrs = []
    for sIdx in range(max(0, smLogVSp.shape[1] - 2), smLogVSp.shape[1]):
        mStr = stSubSp == sIdx
        if np.any(mStr):
            vTrueS = np.mean(varTrueSpMat[actIdxSp][:, subIdxSp[mStr]], axis=1)
            vPredS = np.maximum(
                np.exp(smLogVSp[:, sIdx]) + alphaSp * np.mean(tSubSpMat[:, mStr], axis=1),
                1.0e-8 if alphaSp > 0.0 else 1.0e-5,
            )
            topErrs.extend((np.log(vPredS) - np.log(vTrueS)).tolist())
    assert float(np.sqrt(np.mean(np.square(topErrs)))) <= 0.25


def test_d3_post_gls_wmean_max_and_unfloored_tau_bg_invariance():
    rng = np.random.default_rng(20261212)
    m, n, stepBP = 4, 8000, 50
    rawMat = np.maximum(0.25 + 0.15 * rng.standard_normal((m, n)), 0.0)
    # plant sub-floor desert bumps below floor and true peaks
    subBumpMask = np.zeros(n, dtype=bool)
    for pos in range(200, 3600, 400):
        rawMat[:, pos : pos + 8] = 0.75 + rng.uniform(0.0, 0.10, size=(m, 8))
        subBumpMask[pos : pos + 8] = True
    for pos in range(4000, 7700, 450):
        rawMat[:, pos : pos + 8] += 18.0 + rng.uniform(0.0, 2.0, size=(m, 8))

    dets = {}
    scoresByFloor = {}
    sums = {}
    for floorVal in (0.5, 1.0, 2.0):
        sc, det = score_loci_wls(
            rawMat,
            interval_bp=stepBP,
            baseline_window_bp=15_000,
            applyLog2p1=True,
            baselineFloor=floorVal,
            return_details=True,
        )
        scoresByFloor[floorVal] = sc
        dets[floorVal] = det
        sums[floorVal] = summarizeChromosomeNullScale(
            rawMat,
            stepBP=stepBP,
            scaleBP=1500.0,
            baselineWindowBP=15_000,
            sampleScales=det["sample_scales"],
            deadReplicates=det["dead_replicates"],
            bgReplicateVar=det["bgReplicateVarVec"],
            bgSharedVar=det["bgSharedVar"],
            glsMean=det["mean_unfloored"],
            glsStandardError=det["standard_error"],
            baselineFloor=floorVal,
        )

    # unfloored background parameters and mean stay strictly invariant to baselineFloor
    for fOther in (1.0, 2.0):
        assert np.allclose(
            dets[0.5]["mean_unfloored"], dets[fOther]["mean_unfloored"], rtol=1e-12, atol=1e-12
        )
        assert float(dets[0.5]["bgSharedVar"]) == pytest.approx(float(dets[fOther]["bgSharedVar"]), rel=1e-12)
        assert np.allclose(
            dets[0.5]["bgReplicateVarVec"], dets[fOther]["bgReplicateVarVec"], rtol=1e-12, atol=1e-12
        )
        assert np.allclose(sums[0.5]["sigOutVec"], sums[fOther]["sigOutVec"], rtol=1e-12, atol=1e-12)

    # post-GLS floor suppresses sub-floor desert bumps below zero while peaks remain strongly positive
    assert float(np.median(scoresByFloor[1.0][subBumpMask])) < 0.0
    assert float(np.median(scoresByFloor[0.5][subBumpMask])) > 0.5
    assert np.all(dets[2.0]["mean"] <= dets[0.5]["mean"] + 1e-12)
    assert np.all(dets[2.0]["mean"] <= dets[2.0]["mean_unfloored"] + 1e-12)
    peakSlice = slice(4002, 4006)
    assert float(np.median(dets[2.0]["mean"][peakSlice])) > 2.5
    assert float(np.median(scoresByFloor[2.0][peakSlice])) > 3.0


def test_d4_bg_score_hac_null_calibration_and_fallback(tmp_path):
    rng = np.random.default_rng(20261213)
    stepBP, n = 50, 24_000
    acfByRho = {}
    for rho in (0.0, 0.45, 0.85):
        eps = rng.standard_normal((3, n)) * np.sqrt(1.0 - rho * rho)
        arMat = np.empty((3, n), dtype=np.float64)
        arMat[:, 0] = rng.standard_normal(3)
        for idx in range(1, n):
            arMat[:, idx] = rho * arMat[:, idx - 1] + eps[:, idx]
        # signed log-ratio mode with applyLog2p1=False across m=3 replicates
        sc, det = score_loci_wls(
            arMat,
            interval_bp=stepBP,
            baseline_window_bp=None,
            applyLog2p1=False,
            return_details=True,
        )
        acfVec = np.asarray(det["bgScoreAutocorrVec"], dtype=np.float64)
        assert int(det["bgScoreAnchorCount"]) >= 1000
        acfByRho[rho] = float(acfVec[0])

        if rho == 0.85:
            peaks = [("chr1", i * 4000, i * 4000 + 2000) for i in range(1, 250)]
            intervalsVec = np.arange(n, dtype=np.int64) * stepBP
            trackHac = {
                "intervals": intervalsVec,
                "binSizeBP": stepBP,
                "scores": sc,
                "effectMean": det["mean"],
                "step_bp": stepBP,
                "chrom_len": n * stepBP,
                "bgScoreAutocorrVec": acfVec,
                "bgScoreAnchorCount": int(det["bgScoreAnchorCount"]),
            }
            trackIndep = {
                "intervals": intervalsVec,
                "binSizeBP": stepBP,
                "scores": sc,
                "effectMean": det["mean"],
                "step_bp": stepBP,
                "chrom_len": n * stepBP,
                "bgScoreAutocorrVec": np.zeros_like(acfVec),
                "bgScoreAnchorCount": int(det["bgScoreAnchorCount"]),
            }
            _, _, pHac, _ = ROCCO_SCORES.score_peaks_from_gls(
                peaks,
                {"chr1": trackHac},
                outputFile=tmp_path / "hac.narrowPeak",
                workingSpanBP=1000,
            )
            _, _, pIndep, _ = ROCCO_SCORES.score_peaks_from_gls(
                peaks,
                {"chr1": trackIndep},
                outputFile=tmp_path / "indep.narrowPeak",
                workingSpanBP=1000,
            )
            zHac = stats.norm.isf(np.clip(pHac, 1e-300, 1.0 - 1e-15))
            zIndep = stats.norm.isf(np.clip(pIndep, 1e-300, 1.0 - 1e-15))
            assert float(np.var(zIndep)) > 2.5 * float(np.var(zHac))
            assert 0.70 <= float(np.var(zHac)) <= 1.35
            assert float(np.mean(pHac < 0.01)) <= 0.025

            # bgScoreAnchorCount < 32 falls back identically to omitted autocorrelation vector
            trackLowAnc = {
                "intervals": intervalsVec,
                "binSizeBP": stepBP,
                "scores": sc,
                "effectMean": det["mean"],
                "step_bp": stepBP,
                "chrom_len": n * stepBP,
                "bgScoreAutocorrVec": acfVec,
                "bgScoreAnchorCount": 20,
            }
            trackNoAcf = {
                "intervals": intervalsVec,
                "binSizeBP": stepBP,
                "scores": sc,
                "effectMean": det["mean"],
                "step_bp": stepBP,
                "chrom_len": n * stepBP,
            }
            _, _, pLow, _ = ROCCO_SCORES.score_peaks_from_gls(
                peaks[:20],
                {"chr1": trackLowAnc},
                outputFile=tmp_path / "low_anc.narrowPeak",
                workingSpanBP=500,
            )
            _, _, pNo, _ = ROCCO_SCORES.score_peaks_from_gls(
                peaks[:20],
                {"chr1": trackNoAcf},
                outputFile=tmp_path / "no_acf.narrowPeak",
                workingSpanBP=500,
            )
            assert np.allclose(pLow, pNo, rtol=1e-12, atol=1e-12)

    assert abs(acfByRho[0.0]) < 0.05
    assert acfByRho[0.0] < acfByRho[0.45] < acfByRho[0.85]

    # full AR(1) null grid across stepBP, rho, and m keeps FPR bounded and Var(Z_peak) calibrated
    nGrid, wBins = 16_000, 16
    gridPeakPath = tmp_path / "grid.narrowPeak"
    for mRep in (2, 3):
        for stepGridBP in (25, 50, 200):
            for rhoGrid in (0.0, 0.45, 0.75, 0.85):
                zChunks = []
                pChunks = []
                scaleInnovation = np.sqrt(1.0 - rhoGrid * rhoGrid)
                for _ in range(4):
                    shVec = np.empty(nGrid, dtype=np.float64)
                    shVec[0] = rng.normal(0.0, 0.35)
                    epsShVec = rng.normal(0.0, 0.35 * scaleInnovation, size=nGrid - 1)
                    for idx in range(1, nGrid):
                        shVec[idx] = rhoGrid * shVec[idx - 1] + epsShVec[idx - 1]
                    gridMat = np.empty((mRep, nGrid), dtype=np.float64)
                    for repIdx in range(mRep):
                        repErrVec = np.empty(nGrid, dtype=np.float64)
                        repErrVec[0] = rng.normal(0.0, 0.45)
                        epsRepVec = rng.normal(0.0, 0.45 * scaleInnovation, size=nGrid - 1)
                        for idx in range(1, nGrid):
                            repErrVec[idx] = rhoGrid * repErrVec[idx - 1] + epsRepVec[idx - 1]
                        gridMat[repIdx] = shVec + repErrVec
                    glsGrid = ROCCO_INFERENCE._gls.scoreCenteredGls(
                        gridMat, stepBP=stepGridBP, applyLog2p1=False
                    )
                    startsVec = np.linspace(100, nGrid - 100 - wBins, 250, dtype=int)
                    gridPeaks = [
                        ("chr1", int(sPos * stepGridBP), int((sPos + wBins) * stepGridBP), f"p{pIdx}")
                        for pIdx, sPos in enumerate(startsVec)
                    ]
                    _, _, pGrid, _ = ROCCO_SCORES.score_peaks_from_gls(
                        gridPeaks,
                        {
                            "chr1": {
                                "intervals": np.arange(nGrid, dtype=np.int64) * stepGridBP,
                                "binSizeBP": stepGridBP,
                                "endBP": nGrid * stepGridBP,
                                "scores": glsGrid["scores"],
                                "effectMean": glsGrid["mean"],
                                "bgScoreAutocorrVec": glsGrid["bgScoreAutocorrVec"],
                                "bgScoreAnchorCount": glsGrid["bgScoreAnchorCount"],
                            }
                        },
                        outputFile=gridPeakPath,
                    )
                    zChunks.append(stats.norm.isf(np.clip(pGrid, 1e-300, 1.0 - 1e-15)))
                    pChunks.append(pGrid)
                zAllVec = np.concatenate(zChunks)
                pAllVec = np.concatenate(pChunks)
                assert 0.70 <= float(np.var(zAllVec)) <= 1.35
                assert float(np.mean(pAllVec < 0.01)) <= 0.025

    # large-n background ACF and anchor count stay strictly invariant under post-GLS baselineFloor
    nBig = 120_000
    bigMat = rng.normal(0.0, 0.5, size=(3, nBig))
    bigBaseMat = np.full((3, nBig), 0.2, dtype=np.float64)
    bigNoFloor = ROCCO_INFERENCE._gls.scoreCenteredGls(bigMat, stepBP=50, applyLog2p1=False)
    bigWithFloor = ROCCO_INFERENCE._gls.scoreCenteredGls(
        bigMat,
        stepBP=50,
        applyLog2p1=False,
        baselinesMat=bigBaseMat,
        effFloor=1.5,
        applyPostFloor=True,
    )
    assert int(bigNoFloor["bgScoreAnchorCount"]) == int(bigWithFloor["bgScoreAnchorCount"])
    assert np.allclose(
        bigNoFloor["bgScoreAutocorrVec"],
        bigWithFloor["bgScoreAutocorrVec"],
        rtol=0.0,
        atol=1e-12,
    )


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


def test_cauchy_eb_no_double_counting_and_zero_spatial_blocks():
    rng = np.random.default_rng(20261215)
    m, n, stepBP = 4, 6000, 50
    summariesZeroSp = {}
    summariesWithSp = {}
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
        s0 = summarizeChromosomeNullScale(rawMat, nSpatialBlocks=0, **kw)
        s8 = summarizeChromosomeNullScale(rawMat, nSpatialBlocks=8, **kw)
        assert np.allclose(s0["spatialSeVec"], 0.0)
        summariesZeroSp[f"chr{cIdx + 1}"] = s0
        summariesWithSp[f"chr{cIdx + 1}"] = s8

    with pytest.raises(ValueError):
        summarizeChromosomeNullScale(lastMat, stepBP=stepBP, scaleBP=1500.0, nSpatialBlocks=1)

    # for >= 4 active chromosomes moderateChromosomeNullScales zeroes spSE and matches nSpatialBlocks=0 SE
    modFromZero = moderateChromosomeNullScales(summariesZeroSp, priorDf=1.0)
    modFromEight = moderateChromosomeNullScales(summariesWithSp, priorDf=1.0)
    for cname in summariesZeroSp:
        p0 = modFromZero["perChrom"][cname]
        p8 = modFromEight["perChrom"][cname]
        assert p8["spSE"] == 0.0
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
            "spatialSeVec": np.full(4, 0.04, dtype=np.float64),
        }
    ebSynth = moderateChromosomeNullScales(synthSums, priorDf=1.0)
    assert ebSynth["autosomalDispersion"] < 0.04
    outRec = ebSynth["perChrom"]["chr8"]
    assert outRec["dHat"] > 0.75 * outRec["dBar"]


def test_config_collinear_budget_and_selection_penalty_warnings(caplog):
    with caplog.at_level("WARNING", logger="rocco.config"):
        ROCCO_CONFIG.resolveConfig(
            {
                "genomeParams": {"name": "hg38", "useBlacklist": False},
                "inputParams": {"bamFiles": ["a.bam", "b.bam", "c.bam"]},
                "peakParams": {"budget": 0.03, "scaleChromBudgets": 1.5, "selectionPenalty": 0.2},
            }
        )
        ROCCO_CONFIG.resolveConfig(
            {
                "genomeParams": {"name": "hg38", "useBlacklist": False},
                "inputParams": {"bamFiles": ["a.bam", "b.bam", "c.bam"]},
                "peakParams": {"budget": 0.03, "scaleChromBudgets": 1.5},
            }
        )
    warnText = " ".join(rec.getMessage() for rec in caplog.records)
    assert "selectionPenalty" in warnText
    assert "scaleChromBudgets" in warnText


@pytest.mark.correctness
def test_score_shot_noise_toggle_disables_shot_noise_and_matches_no_multipliers(tmp_path):
    from rocco import _gls

    rng = np.random.default_rng(20261221)
    m, n = 4, 16_000
    multVec = np.array([0.25, 0.5, 1.5, 4.0], dtype=np.float64)
    # sparse Poisson counts scaled by unequal multipliers induce clear shot noise
    lamBase = np.where(rng.random(n) < 0.20, 1.2, 0.08)
    for pos in range(400, n - 400, 600):
        lamBase[pos : pos + 12] += 12.0
    rawMat = np.empty((m, n), dtype=np.float64)
    for j in range(m):
        rawMat[j] = rng.poisson(lamBase / multVec[j]).astype(np.float64) * multVec[j]

    scOn, detOn = score_loci_wls(
        rawMat,
        interval_bp=50,
        baseline_window_bp=15_000,
        return_details=True,
        applyLog2p1=True,
        sampleMultipliers=multVec,
        useShotNoise=True,
        returnCurveDetails=True,
    )
    scOff, detOff = score_loci_wls(
        rawMat,
        interval_bp=50,
        baseline_window_bp=15_000,
        return_details=True,
        applyLog2p1=True,
        sampleMultipliers=multVec,
        useShotNoise=False,
        returnCurveDetails=True,
    )
    scNone, detNone = score_loci_wls(
        rawMat,
        interval_bp=50,
        baseline_window_bp=15_000,
        return_details=True,
        applyLog2p1=True,
        sampleMultipliers=None,
        useShotNoise=True,
        returnCurveDetails=True,
    )

    assert detOn["useShotNoise"] is True
    assert float(detOn["alphaHat"]) > 0.0
    assert detOff["useShotNoise"] is False
    assert float(detOff["alphaHat"]) == 0.0
    assert np.array_equal(scOff, scNone)
    assert np.array_equal(detOff["mean"], detNone["mean"])
    assert np.array_equal(detOff["standard_error"], detNone["standard_error"])
    assert np.array_equal(detOff["smLogVMat"], detNone["smLogVMat"])
    assert np.array_equal(detOff["gammaBioVec"], detNone["gammaBioVec"])
    assert not np.allclose(scOn, scOff)

    # verify scoreShotNoise=false wires through _build_chrom_cache and score_peaks
    chromSizes = {"chr1": 120_000}
    sizesPath = tmp_path / "chrom.sizes"
    sizesPath.write_text("chr1\t120000\n", encoding="utf-8")
    bamPaths: list[str] = []
    for rep in range(3):
        repRng = np.random.default_rng(202612210 + rep)
        reads: list[tuple[int, bool, int, str | None]] = []
        for pos in repRng.integers(0, 119_900, size=1500):
            reads.append((int(pos), bool(repRng.integers(0, 2)), 60, None))
        for pStart in range(10_000, 110_000, 15_000):
            for _ in range(60):
                reads.append((int(repRng.integers(pStart, pStart + 400)), False, 60, None))
        bamPath = tmp_path / f"sn_rep{rep}.bam"
        _write_single_end_bam(bamPath, chromSizes, {"chr1": reads})
        bamPaths.append(str(bamPath))

    cfgOff = resolveConfig(
        applyConfigOverrides(
            {
                "genomeParams": {"chromSizesFile": str(sizesPath), "useBlacklist": False, "excludeForNorm": []},
                "inputParams": {"bamFiles": bamPaths},
                "countingParams": {"intervalSizeBP": 100, "normMethod": "RPGC", "threads": 1},
                "peakParams": {"lengthScaleBP": 1000, "peakMode": "narrow"},
                "outputParams": {"outputPrefix": str(tmp_path / "sn_off"), "writeSensitivity": False},
            },
            ["peakParams.scoreShotNoise=false"],
        )
    )
    cacheOff, _ = ROCCO_IMPL._build_chrom_cache(cfgOff)
    assert cacheOff["chr1"]["scoreShotNoise"] is False
    peakBed = tmp_path / "sn_peaks.bed"
    peakBed.write_text("chr1\t10000\t10400\tp1\nchr1\t25000\t25400\tp2\n", encoding="utf-8")
    sigVec, _, pVec, qVec = score_peaks(
        bamPaths,
        peakBed,
        outputFile=tmp_path / "sn_scored.narrowPeak",
        chromSizesFile=sizesPath,
        useBlacklist=False,
        stepBP=100,
        threads=1,
        lengthScaleBP=1000,
        useShotNoise=False,
    )
    assert np.all(np.isfinite(sigVec)) and np.all(sigVec > 0.0)
    assert np.all(pVec < 1.0e-3) and np.all(qVec < 1.0e-3)
    # direct Cython call with useShotNoise=False ignores sampleMultipliers cleanly
    outDirect = _gls.scoreCenteredGls(
        detOn["centered_matrix"],
        sampleMultipliers=multVec,
        useShotNoise=False,
        returnCurveDetails=True,
    )
    assert outDirect["useShotNoise"] is False
    assert float(outDirect["alphaHat"]) == 0.0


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
def test_prob_score_exact_student_t_cdf_tails_thresholds_and_dp_guards():
    from rocco import _gls

    # verify exact Student-t CDF helper across finite df, Gaussian limit, and extreme tails
    for nu in (2.5, 12.0, 1.0e5, 1.0e13, float("inf")):
        for z in (-30.0, -5.0, -0.75, 0.0, 0.75, 5.0, 30.0):
            got = _gls._evalStudentTCdf(z, nu)
            ref = float(stats.norm.cdf(z)) if (not np.isfinite(nu) or nu >= 1.0e12) else float(stats.t.cdf(z, df=nu))
            assert got == pytest.approx(ref, rel=1e-11, abs=1e-13)
            probitVal = _gls._evalStudentTProbit(z, nu)
            assert got == pytest.approx(float(stats.norm.cdf(probitVal)), rel=1e-10, abs=1e-12)

    rng = np.random.default_rng(20261223)
    m, n = 3, 6000
    sharedBg = rng.normal(0.0, 0.20, size=n)
    zMat = sharedBg[None, :] + rng.normal(0.0, 0.25, size=(m, n))
    zMat[:, 1000:1040] += 2.2

    outP0 = _gls.scoreCenteredGls(zMat, priorDf=6.0, scoreMode="prob", probThreshold=0.0, returnAux=True)
    outP05 = _gls.scoreCenteredGls(zMat, priorDf=6.0, scoreMode="prob", probThreshold=0.5, returnAux=True)
    outP15 = _gls.scoreCenteredGls(zMat, priorDf=6.0, scoreMode="prob", probThreshold=1.5, returnAux=True)
    outProbit05 = _gls.scoreCenteredGls(zMat, priorDf=6.0, minEffect=0.5, scoreMode="student")

    assert np.all((outP05["scores"] >= 0.0) & (outP05["scores"] <= 1.0))
    assert np.allclose(outP05["statScores"], outProbit05["scores"], rtol=1e-12, atol=1e-12)
    assert np.allclose(outP05["scores"], stats.norm.cdf(outProbit05["scores"]), rtol=1e-10, atol=1e-12)
    assert np.all(outP0["scores"] >= outP05["scores"] - 1e-15)
    assert np.all(outP05["scores"] >= outP15["scores"] - 1e-15)

    # single-replicate Gaussian limit matches normal CDF of standardized excess
    out1 = _gls.scoreCenteredGls(zMat[:1, :1000].copy(), scoreMode="prob", probThreshold=0.5)
    denom1 = np.sqrt(out1["standard_error"] ** 2 + float(out1["bgSharedVar"]))
    assert np.allclose(out1["scores"], stats.norm.cdf((out1["mean"] - 0.5) / denom1), rtol=1e-12, atol=1e-12)

    # ceiling-saturation guard recovers peaks even when saturated unit plateau exceeds budget
    nSat = 20_000
    satMat = np.maximum(0.0, rng.normal(1.0, 0.2, size=(10, nSat)))
    truthMask = np.zeros(nSat, dtype=bool)
    for k in range(100):
        s = 200 + k * 190
        truthMask[s : s + 10] = True
        satMat[:, s : s + 10] += 12.0
    pSat, _ = score_loci_wls(
        satMat, interval_bp=50, baseline_window_bp=15_000, return_details=True,
        scoreMode="prob", probThreshold=0.5,
    )
    assert float(np.mean(pSat >= 1.0 - 1e-12)) > 0.03
    solSat, _, metaSat = ROCCO_IMPL._solveChromWithMode(
        pSat,
        {"scoreMode": "prob", "mappableMask": np.ones(nSat, dtype=bool)},
        budget=0.03,
        gamma=2.0,
        selectionPenalty=None,
    )
    assert float(np.count_nonzero((solSat > 0) & truthMask) / np.count_nonzero(truthMask)) == 1.0
    assert int(np.count_nonzero((solSat > 0) & (~truthMask))) == 0
    assert metaSat["selection_penalty"] == pytest.approx(0.95)

    # low-lambda prob guard prevents bridging wide zero-signal gaps between separate peaks
    lowLamP = np.zeros(400, dtype=np.float64)
    lowLamP[50:60] = 0.95
    lowLamP[120:130] = 0.95
    solLowLam, _, metaLowLam = ROCCO_IMPL._solveChromWithMode(
        lowLamP,
        {"scoreMode": "prob", "mappableMask": np.ones(400, dtype=bool)},
        budget=None,
        gamma=1.0,
        selectionPenalty=0.02,
    )
    assert metaLowLam["effective_gamma"] <= 0.02 + 1.0e-9
    assert int(np.count_nonzero(solLowLam[60:120])) == 0
    assert int(np.count_nonzero(solLowLam[50:60])) == 10
    assert int(np.count_nonzero(solLowLam[120:130])) == 10

    # very small and boundary penalties keep transition cost proportional with no wide zero gap span
    nTiny = 20_000
    tinyGapVec = np.zeros(nTiny, dtype=np.float64)
    tinyGapVec[500:510] = 1.0e-5
    tinyGapVec[15_000:15_010] = 1.0e-5
    tinyMetaDict = {"scoreMode": "prob", "mappableMask": np.ones(nTiny, dtype=bool)}
    solTiny, _, metaTiny = ROCCO_IMPL._solveChromWithMode(
        tinyGapVec, tinyMetaDict, budget=None, gamma=1.0, selectionPenalty=1.0e-11,
    )
    assert metaTiny["effective_gamma"] == pytest.approx(1.0e-11, rel=1e-12, abs=0.0)
    assert int(np.count_nonzero(solTiny[510:15_000])) == 0
    assert int(np.count_nonzero(solTiny[500:510])) == 10
    assert int(np.count_nonzero(solTiny[15_000:15_010])) == 10

    solZeroPen, _, metaZeroPen = ROCCO_IMPL._solveChromWithMode(
        tinyGapVec, tinyMetaDict, budget=None, gamma=1.0, selectionPenalty=0.0,
    )
    assert metaZeroPen["effective_gamma"] == 0.0
    assert int(np.count_nonzero(solZeroPen[510:15_000])) == 0
    assert int(np.count_nonzero(solZeroPen[500:510])) == 10
    assert int(np.count_nonzero(solZeroPen[15_000:15_010])) == 10

    unitPeakVec = np.zeros(400, dtype=np.float64)
    unitPeakVec[50:60] = 1.0
    unitMetaDict = {"scoreMode": "prob", "mappableMask": np.ones(400, dtype=bool)}
    solAtOne, _, metaAtOne = ROCCO_IMPL._solveChromWithMode(
        unitPeakVec, unitMetaDict, budget=None, gamma=1.0, selectionPenalty=1.0,
    )
    assert metaAtOne["effective_gamma"] == 0.0
    assert int(np.count_nonzero(solAtOne)) == 0
    solNearOne, _, metaNearOne = ROCCO_IMPL._solveChromWithMode(
        unitPeakVec, unitMetaDict, budget=None, gamma=1.0, selectionPenalty=1.0 - 1.0e-9,
    )
    assert metaNearOne["effective_gamma"] == pytest.approx(0.5e-9, rel=1e-5)
    assert int(np.count_nonzero(solNearOne[50:60])) == 10
    assert int(np.count_nonzero(solNearOne)) == 10

    # small amplitude tracks score cleanly at zero threshold and stay bounded under a large explicit threshold
    cpmRng = np.random.default_rng(202612991)
    nCpm = 10_000
    countsMat = cpmRng.poisson(0.15, size=(4, nCpm)).astype(np.float64)
    cpmTruthMask = np.zeros(nCpm, dtype=bool)
    for k in range(25):
        s = 200 + k * 390
        cpmTruthMask[s : s + 8] = True
        countsMat[:, s : s + 8] += cpmRng.poisson(10.0, size=(4, 8))
    cpmMat = countsMat * 0.02
    pCpmDefVec, cpmDefDet = score_loci_wls(
        cpmMat, interval_bp=100, baseline_window_bp=15_000,
        baselineFloor=0.02, scoreMode="prob", return_details=True,
    )
    assert np.allclose(pCpmDefVec, stats.norm.cdf(cpmDefDet["statScores"]), rtol=1e-10, atol=1e-12)
    solCpmDef, _, _ = ROCCO_IMPL._solveChromWithMode(
        pCpmDefVec, {"scoreMode": "prob", "mappableMask": np.ones(nCpm, dtype=bool)},
        budget=0.025, gamma=1.0, selectionPenalty=None,
    )
    assert float(np.count_nonzero((solCpmDef > 0) & cpmTruthMask) / np.count_nonzero(cpmTruthMask)) >= 0.95
    assert float(np.mean(solCpmDef > 0)) < 0.05

    pCpmHighVec, _ = score_loci_wls(
        cpmMat, interval_bp=100, baseline_window_bp=15_000,
        baselineFloor=0.02, scoreMode="prob", probThreshold=0.5, return_details=True,
    )
    solCpmHigh, _, metaCpmHigh = ROCCO_IMPL._solveChromWithMode(
        pCpmHighVec, {"scoreMode": "prob", "mappableMask": np.ones(nCpm, dtype=bool)},
        budget=0.025, gamma=1.0, selectionPenalty=None,
    )
    assert metaCpmHigh["selection_penalty"] < 1.0e-6
    assert metaCpmHigh["effective_gamma"] <= metaCpmHigh["selection_penalty"] + 1.0e-18
    assert float(np.count_nonzero((solCpmHigh > 0) & cpmTruthMask) / np.count_nonzero(cpmTruthMask)) >= 0.95
    assert float(np.mean(solCpmHigh > 0)) < 0.05

    # tied background scores under large manual budgets stay separate across zero and positive thresholds
    nFlat = 20_000
    flatZVec = np.full(nFlat, -1.42, dtype=np.float64)
    flatTruthMask = np.zeros(nFlat, dtype=bool)
    for s in range(500, nFlat - 500, 1000):
        flatZVec[s : s + 20] = 4.0
        flatTruthMask[s : s + 20] = True
    flatPVec = stats.norm.cdf(flatZVec)
    flatMaskVec = np.ones(nFlat, dtype=bool)
    solFlatTau0, _, metaFlatTau0 = ROCCO_IMPL._solveChromWithMode(
        flatPVec,
        {"scoreMode": "prob", "scoreProbThreshold": 0.0, "mappableMask": flatMaskVec},
        budget=0.05, gamma=1.0, selectionPenalty=None,
    )
    assert metaFlatTau0["selection_penalty"] == pytest.approx(0.5)
    assert np.array_equal(solFlatTau0 > 0, flatTruthMask)

    solAllLow, _, _ = ROCCO_IMPL._solveChromWithMode(
        np.full(2000, 0.08, dtype=np.float64),
        {"scoreMode": "prob", "scoreProbThreshold": 0.0, "mappableMask": np.ones(2000, dtype=bool)},
        budget=0.05, gamma=1.0, selectionPenalty=None,
    )
    assert int(np.count_nonzero(solAllLow)) == 0

    flatPTau05Vec = stats.norm.cdf(flatZVec - 1.08)
    solFlatTau05, _, metaFlatTau05 = ROCCO_IMPL._solveChromWithMode(
        flatPTau05Vec,
        {"scoreMode": "prob", "scoreProbThreshold": 0.5, "mappableMask": flatMaskVec},
        budget=0.05, gamma=1.0, selectionPenalty=None,
    )
    assert metaFlatTau05["selection_penalty"] > float(flatPTau05Vec[0])
    assert np.array_equal(solFlatTau05 > 0, flatTruthMask)

    # sparse GLS track with very small tied background probability avoids whole-chromosome collapse
    sparseRng = np.random.default_rng(202612992)
    sparseMat = np.zeros((3, nFlat), dtype=np.float64)
    sparseTruthMask = np.zeros(nFlat, dtype=bool)
    for s in range(500, nFlat - 500, 1000):
        sparseMat[:, s : s + 15] = np.maximum(0.0, sparseRng.normal(6.0, 2.5, size=(3, 15)))
        sparseTruthMask[s : s + 15] = True
    noiseIdxVec = sparseRng.choice(nFlat, size=200, replace=False)
    sparseMat[:, noiseIdxVec] = np.maximum(0.0, sparseRng.normal(1.0, 0.8, size=(3, 200)))
    pSparseVec, _ = score_loci_wls(
        sparseMat, interval_bp=100, baseline_window_bp=15_000,
        baselineFloor=1.0, scoreMode="prob", return_details=True,
    )
    for threshMeta in ({"scoreProbThreshold": 0.0}, {}):
        solSparse, _, metaSparse = ROCCO_IMPL._solveChromWithMode(
            pSparseVec,
            {"scoreMode": "prob", "mappableMask": flatMaskVec, **threshMeta},
            budget=0.05, gamma=1.0, selectionPenalty=None,
        )
        assert metaSparse["selection_penalty"] > float(np.median(pSparseVec))
        assert float(np.mean(solSparse > 0)) < 0.05
        assert float(np.count_nonzero((solSparse > 0) & sparseTruthMask) / np.count_nonzero(sparseTruthMask)) >= 0.90

    # pure-null shared-background plus single-replicate spikes calls zero bins under Bayes penalty
    nullBg = rng.normal(0.0, 0.35, size=15_000)
    nullMat = np.maximum(0.0, 1.5 + nullBg[None, :] + rng.normal(0.0, 0.25, size=(3, 15_000)))
    for k in range(25):
        nullMat[0, 300 + k * 550 : 308 + k * 550] += 10.0
    pNull, _ = score_loci_wls(
        nullMat, interval_bp=50, baseline_window_bp=15_000, return_details=True,
        scoreMode="prob", probThreshold=0.5,
    )
    solNull, _, _ = ROCCO_IMPL._solveChromWithMode(
        pNull,
        {"scoreMode": "prob", "mappableMask": np.ones(15_000, dtype=bool)},
        budget=None,
        gamma=2.0,
        selectionPenalty=0.5,
    )
    assert int(np.count_nonzero(solNull)) == 0

    # composite zero-gap bridging guard avoids merging across 0 background when budget > frac(S > 0)
    sparseS = np.zeros(2000, dtype=np.float64)
    sparseS[200:215] = 2.5
    sparseS[1400:1415] = 2.5
    solComp, _, metaComp = ROCCO_IMPL._solveChromWithMode(
        sparseS,
        {"scoreMode": "composite", "scoreCompositeWeights": (1.0, 1.0, 1.0), "mappableMask": np.ones(2000, dtype=bool)},
        budget=0.05,
        gamma=2.0,
        selectionPenalty=None,
    )
    assert metaComp["selection_penalty"] > 0.0
    assert int(np.count_nonzero(solComp[215:1400])) == 0
    assert int(np.count_nonzero(solComp[200:215])) == 15
    assert int(np.count_nonzero(solComp[1400:1415])) == 15

    with pytest.raises(ValueError, match="probThreshold"):
        score_loci_wls(nullMat, interval_bp=50, scoreMode="prob", probThreshold=-0.1)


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
            {"broadMaxGapBP": None, "broadMinPeakBP": 1000, "minLengthBP": None},
        )
        broadSolVec = np.asarray(cd["broadSolution"], dtype=np.uint8)
        gpCovByMode[mode] = float(sum(e - s for _, s, e in recs)) / float(nBins * 100)
        if mode == "prob":
            strongPen = float(meta["selection_penalty"])
            expectedWeak = float(stats.norm.cdf(0.5 * stats.norm.ppf(strongPen)))
            assert cd["broadSolveMetadata"]["selectionPenalty"] == pytest.approx(expectedWeak, rel=1e-9)
            assert expectedWeak > 0.5
            assert float(np.mean(broadSolVec > 0)) < 0.15
    assert gpCovByMode["prob"] <= gpCovByMode["student"] + 0.01

    # broad gap join threshold uses normal quantile scaling in prob mode
    intervalsVec = np.arange(0, 2000, 100, dtype=np.int64)
    strongSolVec = np.zeros(20, dtype=np.uint8)
    strongSolVec[2:5] = 1
    strongSolVec[8:11] = 1
    strongPen = float(stats.norm.cdf(2.0))
    gapCut = float(stats.norm.cdf(0.5))
    peakCfg = {"broadMaxGapBP": 1000, "broadMinPeakBP": 200}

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


def test_config_score_mode_option_mismatch_warnings_and_validation(caplog):
    base = {
        "genomeParams": {"name": "hg38", "useBlacklist": False},
        "inputParams": {"bamFiles": ["a.bam", "b.bam", "c.bam"]},
    }
    with caplog.at_level("WARNING", logger="rocco.config"):
        ROCCO_CONFIG.resolveConfig({**base, "peakParams": {"scoreMode": "student", "scoreProbThreshold": 0.75}})
        ROCCO_CONFIG.resolveConfig({**base, "peakParams": {"scoreMode": "prob", "scoreCompositeWeights": [1.0, 0.5, 1.0]}})
        ROCCO_CONFIG.resolveConfig({**base, "peakParams": {"scoreMode": "prob", "scoreMinEffect": 0.5, "peakMode": "narrow"}})
    warnText = " ".join(rec.getMessage() for rec in caplog.records)
    assert "scoreProbThreshold" in warnText
    assert "scoreCompositeWeights" in warnText
    assert "scoreMinEffect" in warnText

    with pytest.raises(ValueError, match="scoreCompositeWeights"):
        ROCCO_CONFIG.resolveConfig({**base, "peakParams": {"scoreMode": "composite", "scoreCompositeWeights": [1.0, 1.0]}})
    with pytest.raises(ValueError, match="scoreCompositeWeights"):
        ROCCO_CONFIG.resolveConfig({**base, "peakParams": {"scoreMode": "composite", "scoreCompositeWeights": [1.0, -1.0, 1.0]}})
    with pytest.raises(ValueError, match="scoreCompositeThreshold"):
        ROCCO_CONFIG.resolveConfig({**base, "peakParams": {"scoreMode": "composite", "scoreCompositeThreshold": -0.2}})
    with pytest.raises(ValueError, match="scoreProbThreshold"):
        ROCCO_CONFIG.resolveConfig({**base, "peakParams": {"scoreMode": "prob", "scoreProbThreshold": -0.2}})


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
                "peakParams": {"lengthScaleBP": 1200, "budget": 0.08, "broadMinPeakBP": 300},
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
def test_gls_balanced_split_half_shrinkage_invariants_parity_and_large_m():
    from rocco import _gls

    # verify split counts, uniqueness, scale invariance, balance, and pairwise separation
    expectedRows = {
        2: 0,
        3: 0,
        4: 3,
        5: 10,
        6: 10,
        7: 8,
        8: 8,
        9: 8,
        10: 8,
        16: 8,
        18: 8,
        19: 8,
        20: 8,
        32: 8,
        34: 8,
        48: 8,
        64: 8,
        192: 8,
    }
    minSymDistTargets = {
        18: 6,
        19: 6,
        20: 8,
        32: 16,
        34: 16,
        64: 32,
        192: 96,
    }
    for mAct, expR in expectedRows.items():
        wVec = np.geomspace(0.2, 2.0, mAct)
        wVec /= wVec.sum()
        splitMat = _gls._buildBalancedSplits(wVec, 8)
        assert splitMat.dtype == np.int32
        assert splitMat.flags["C_CONTIGUOUS"]
        if expR == 0:
            assert splitMat.shape == (0, 0)
            continue
        mA = mAct // 2
        assert splitMat.shape == (expR, mA)
        # unnormalized positive weights must produce identical splits
        assert np.array_equal(splitMat, _gls._buildBalancedSplits(wVec * 100.0, 8))
        seenParts = set()
        maskMat = np.zeros((expR, mAct), dtype=np.uint8)
        for r in range(expR):
            row = splitMat[r].tolist()
            assert len(set(row)) == mA
            assert all(0 <= idx < mAct for idx in row)
            maskMat[r, row] = 1
            part = frozenset(row)
            canon = (
                part
                if (mAct % 2 == 1 or 0 in part)
                else frozenset(range(mAct)) - part
            )
            seenParts.add(canon)
            if mAct >= 10:
                wA = float(wVec[row].sum())
                assert 0.45 <= wA <= 0.55
        assert len(seenParts) == expR
        if mAct in minSymDistTargets:
            minSymDist = min(
                min(
                    int(np.count_nonzero(maskMat[i] != maskMat[j])),
                    mAct - int(np.count_nonzero(maskMat[i] != maskMat[j])),
                )
                for i in range(expR)
                for j in range(i + 1, expR)
            )
            assert minSymDist >= minSymDistTargets[mAct]

    # degenerate weights and large nSplits requests stay well-defined
    assert _gls._buildBalancedSplits(np.zeros(7, dtype=np.float64), 8).shape == (8, 3)
    assert _gls._buildBalancedSplits(np.full(8, np.nan, dtype=np.float64), 8).shape == (8, 4)
    assert _gls._buildBalancedSplits(np.full(7, 1.0 / 7.0, dtype=np.float64), 24).shape == (24, 3)

    # verify exact numerical agreement with a 2-pass split-half reference in NumPy and permutation invariance
    rng = np.random.default_rng(20261209)
    for useShotNoise in (False, True):
        for m in (4, 5, 6, 7, 8, 12, 18, 20, 24):
            n = 3200
            scalesVec = np.geomspace(0.4, 2.0, m)
            thetaVec = np.exp(rng.normal(0.0, 0.30, size=n))
            zMat = np.ascontiguousarray(
                rng.normal(0.0, 0.3, size=(1, n))
                + rng.normal(0.0, 0.4, size=(m, n)) * scalesVec[:, None] * np.sqrt(thetaVec)[None, :],
                dtype=np.float64,
            )
            baseMat = np.ascontiguousarray(rng.uniform(0.1, 1.0, size=(m, n)), dtype=np.float64)
            sMultVec = np.ascontiguousarray(np.geomspace(0.3, 1.8, m), dtype=np.float64)
            det = _gls.scoreCenteredGls(
                zMat,
                priorDf=10.0,
                nStrata=6,
                useShotNoise=useShotNoise,
                baselinesMat=baseMat if useShotNoise else None,
                sampleMultipliers=sMultVec if useShotNoise else None,
                applyLog2p1=True,
                returnCurveDetails=True,
            )

            # build an independent 2-pass reference in NumPy from the same step 1-2 outputs
            actIdxVec = det["activeIdxVec"]
            subIdxVec = det["subIdxVec"]
            stSubVec = det["stSubVec"]
            xSubVec = det["xSubVec"]
            centersVec = det["centersVec"]
            smLogVMat = det["smLogVMat"]
            alphaHat = float(det["alphaHat"])
            mAct = int(actIdxVec.size)
            k = int(centersVec.size)
            invGVec = 1.0 / det["sample_scales"][actIdxVec]
            wActVec = det["sample_weights"][actIdxVec]
            invGLevVec = invGVec * np.maximum(1.0 - wActVec, 1.0e-3)
            halfAIdxMat = _gls._buildBalancedSplits(wActVec, 8)
            vFloor = 1.0e-8 if (useShotNoise and alphaHat > 0.0) else 1.0e-5
            zSubMat = zMat[actIdxVec][:, subIdxVec]
            vSubMat = np.empty((mAct, subIdxVec.size), dtype=np.float64)
            for a in range(mAct):
                vAVec = np.exp(np.interp(xSubVec, centersVec, smLogVMat[a]))
                if useShotNoise and alphaHat > 0.0:
                    sM = float(sMultVec[actIdxVec[a]])
                    lkVec = np.log2(sM * np.arange(85, dtype=np.float64) + 1.0)
                    lHatVec = baseMat[actIdxVec[a], subIdxVec] + xSubVec
                    yHatVec = np.exp(lHatVec * np.log(2.0)) - 1.0
                    for t in range(subIdxVec.size):
                        lh = float(lHatVec[t])
                        yh = float(yHatVec[t])
                        if lh <= 0.0 or yh <= 0.0:
                            continue
                        lam = yh / sM
                        if lam >= 28.0:
                            vAVec[t] += alphaHat * (sM * yh) / ((np.log(2.0) ** 2) * (yh + 1.0) ** 2)
                        else:
                            p = np.exp(-lam)
                            m1 = 0.0
                            m2 = 0.0
                            for kc in range(85):
                                d = float(lkVec[kc]) - lh
                                m1 += p * d
                                m2 += p * d * d
                                if kc > lam and p < 1.0e-13:
                                    break
                                p *= lam / (kc + 1.0)
                            vAVec[t] += alphaHat * max(0.0, m2 - m1 * m1)
                vSubMat[a] = np.maximum(vAVec, vFloor)

            diffMat = zSubMat - xSubVec[None, :]
            rVec = np.sum(invGVec[:, None] * (diffMat ** 2), axis=0) / np.maximum(
                np.sum(invGLevVec[:, None] * vSubMat, axis=0), 1.0e-8
            )
            wRefVec = np.zeros(k, dtype=np.float64)
            wMax = (mAct - 1.0) / ((mAct - 1.0) + 10.0)
            for s in range(k):
                maskVec = stSubVec == s
                if int(maskVec.sum()) < 32:
                    continue
                varR = float(np.var(rVec[maskVec], ddof=1))
                if varR <= 1.0e-10:
                    continue
                covVals = []
                for r in range(halfAIdxMat.shape[0]):
                    idxAVec = halfAIdxMat[r]
                    idxBVec = np.array(
                        [a for a in range(mAct) if a not in set(idxAVec.tolist())],
                        dtype=np.int64,
                    )
                    cAVec = invGVec[idxAVec]
                    wAVec = cAVec / cAVec.sum()
                    levAVec = cAVec * (1.0 - wAVec)
                    eFloorA = max(0.5 * float(levAVec.sum()) * 1.0e-8, 1.0e-15)
                    muAVec = np.sum(wAVec[:, None] * zSubMat[idxAVec][:, maskVec], axis=0)
                    rAVec = np.sum(
                        cAVec[:, None] * ((zSubMat[idxAVec][:, maskVec] - muAVec[None, :]) ** 2),
                        axis=0,
                    ) / np.maximum(np.sum(levAVec[:, None] * vSubMat[idxAVec][:, maskVec], axis=0), eFloorA)
                    cBVec = invGVec[idxBVec]
                    wBVec = cBVec / cBVec.sum()
                    levBVec = cBVec * (1.0 - wBVec)
                    eFloorB = max(0.5 * float(levBVec.sum()) * 1.0e-8, 1.0e-15)
                    muBVec = np.sum(wBVec[:, None] * zSubMat[idxBVec][:, maskVec], axis=0)
                    rBVec = np.sum(
                        cBVec[:, None] * ((zSubMat[idxBVec][:, maskVec] - muBVec[None, :]) ** 2),
                        axis=0,
                    ) / np.maximum(np.sum(levBVec[:, None] * vSubMat[idxBVec][:, maskVec], axis=0), eFloorB)
                    covVals.append(float(np.cov(rAVec, rBVec, ddof=1)[0, 1]))
                varTheta = float(np.mean(covVals))
                if varTheta > 0.0:
                    wRefVec[s] = min(wMax, varTheta / varR)
            assert np.allclose(det["shrinkage_weights"], wRefVec, rtol=1.0e-12, atol=1.0e-12)

            # row-order permutation invariance
            permVec = rng.permutation(m)
            detPerm = _gls.scoreCenteredGls(
                np.ascontiguousarray(zMat[permVec]),
                priorDf=10.0,
                nStrata=6,
                useShotNoise=useShotNoise,
                baselinesMat=np.ascontiguousarray(baseMat[permVec]) if useShotNoise else None,
                sampleMultipliers=np.ascontiguousarray(sMultVec[permVec]) if useShotNoise else None,
                applyLog2p1=True,
            )
            assert np.allclose(detPerm["shrinkage_weights"], det["shrinkage_weights"], rtol=1.0e-12, atol=1.0e-12)
            assert np.allclose(detPerm["scores"], det["scores"], rtol=1.0e-10, atol=1.0e-10)

    # dropping a dead replicate leaves mAct = 5 and uses all 10 splits
    rngDead = np.random.default_rng(20261210)
    zDeadMat = np.vstack(
        [
            rngDead.normal(0.0, 0.5, size=(5, 2500))
            * np.sqrt(np.exp(rngDead.normal(0.0, 0.7, size=2500)))[None, :],
            np.zeros((1, 2500), dtype=np.float64),
        ]
    )
    detDead = _gls.scoreCenteredGls(np.ascontiguousarray(zDeadMat), nStrata=4)
    assert bool(detDead["dead_replicates"][5])
    assert np.all(np.isfinite(detDead["shrinkage_weights"]))
    assert float(np.mean(detDead["shrinkage_weights"])) > 0.25

    # large-m null dispersion is not inflated by excess subset variance
    rngNull = np.random.default_rng(20261211)
    zNullLargeMat = np.ascontiguousarray(
        rngNull.normal(0.0, 1.0, size=(64, 4000)) * np.geomspace(0.3, 3.0, 64)[:, None],
        dtype=np.float64,
    )
    detNullLarge = _gls.scoreCenteredGls(zNullLargeMat, nStrata=4, useShotNoise=False)
    assert float(np.max(detNullLarge["shrinkage_weights"])) < 0.10
