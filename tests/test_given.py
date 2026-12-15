"""Tests for given signal/sigma track loading, scoring, EB budgets, and end-to-end ROCCO runs."""

from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np
import pyBigWig
import pysam
import pytest
import yaml

import rocco
from rocco.config import applyConfigOverrides, resolveConfig
from rocco.given import (
    GivenTrackReader,
    detectGivenTrackFormat,
    estimateGivenBgSharedVar,
    estimateGivenTrackBudgets,
    scoreGivenLoci,
    summarizeGivenBudgetTrack,
)
from rocco.rocco import main as rocco_main
from rocco.rocco import run_rocco


def _write_bedgraph(
    path: Path,
    records: list[tuple[str, int, int, float]],
    *,
    gzipped: bool = False,
    tabix: bool = False,
    header: str | None = None,
) -> Path:
    sorted_recs = sorted(records, key=lambda r: (r[0], int(r[1]), int(r[2])))
    if tabix:
        plain = path.with_suffix("")
        with plain.open("w", encoding="utf-8") as handle:
            if header:
                handle.write(header + "\n")
            for chrom, start, end, val in sorted_recs:
                handle.write(f"{chrom}\t{int(start)}\t{int(end)}\t{val}\n")
        pysam.tabix_compress(str(plain), str(path), force=True)
        plain.unlink()
        pysam.tabix_index(str(path), preset="bed", force=True)
        return path

    opener = gzip.open if gzipped else open
    with opener(path, "wt", encoding="utf-8") as handle:
        if header:
            handle.write(header + "\n")
        for chrom, start, end, val in sorted_recs:
            handle.write(f"{chrom}\t{int(start)}\t{int(end)}\t{val}\n")
    return path


def _write_bigwig(
    path: Path,
    chrom_sizes: dict[str, int],
    records_by_chrom: dict[str, list[tuple[int, int, float]]],
) -> Path:
    bw = pyBigWig.open(str(path), "w")
    try:
        bw.addHeader([(str(c), int(sz)) for c, sz in chrom_sizes.items()])
        for chrom, recs in records_by_chrom.items():
            if not recs:
                continue
            recs_sorted = sorted(recs, key=lambda r: (int(r[0]), int(r[1])))
            starts = [int(s) for s, _, _ in recs_sorted]
            ends = [int(e) for _, e, _ in recs_sorted]
            vals = [float(v) for _, _, v in recs_sorted]
            bw.addEntries([str(chrom)] * len(recs_sorted), starts, ends=ends, values=vals)
    finally:
        bw.close()
    return path


def _write_chrom_sizes(path: Path, chrom_sizes: dict[str, int]) -> Path:
    with path.open("w", encoding="utf-8") as handle:
        for chrom, sz in chrom_sizes.items():
            handle.write(f"{chrom}\t{int(sz)}\n")
    return path


def _load_bed3(path: Path) -> list[tuple[str, int, int]]:
    out: list[tuple[str, int, int]] = []
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            s = line.strip()
            if not s:
                continue
            parts = s.split("\t")
            out.append((parts[0], int(parts[1]), int(parts[2])))
    return out


def _interval_jaccard(
    left: list[tuple[str, int, int]],
    right: list[tuple[str, int, int]],
) -> float:
    chroms = sorted({c for c, _, _ in left} | {c for c, _, _ in right})
    inter = 0
    union = 0
    for chrom in chroms:
        a = sorted([(s, e) for c, s, e in left if c == chrom])
        b = sorted([(s, e) for c, s, e in right if c == chrom])
        i = j = 0
        while i < len(a) and j < len(b):
            s = max(a[i][0], b[j][0])
            e = min(a[i][1], b[j][1])
            if e > s:
                inter += e - s
            if a[i][1] <= b[j][1]:
                i += 1
            else:
                j += 1
        union += sum(e - s for s, e in a) + sum(e - s for s, e in b)
    union -= inter
    return float(inter) / float(union) if union > 0 else 1.0


def _plant_synthetic_tracks(
    rng: np.random.Generator,
    chrom_sizes: dict[str, int],
    step_bp: int,
    peak_specs: dict[str, list[tuple[int, int, float]]],
    *,
    sigma_scale: float = 1.0,
    extra_bg_var: float = 0.0,
    drift_amp: float = 0.0,
    constant_offset: float = 0.0,
    ar_rho: float = 0.0,
    unit_scale: float = 1.0,
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
    sig_by_chrom: dict[str, np.ndarray] = {}
    sd_by_chrom: dict[str, np.ndarray] = {}
    for chrom, length in chrom_sizes.items():
        n_bins = (length + step_bp - 1) // step_bp
        given_sd = rng.uniform(0.6, 1.4, size=n_bins) * unit_scale
        true_sd = np.sqrt(
            (given_sd / sigma_scale) ** 2 + extra_bg_var * (unit_scale * unit_scale)
        )
        eps = rng.normal(0.0, 1.0, size=n_bins)
        if ar_rho > 0.0:
            # stationary AR(1) background with unit marginal variance
            innov_sd = float(np.sqrt(max(1.0 - ar_rho * ar_rho, 1.0e-8)))
            ar = np.empty(n_bins, dtype=np.float64)
            ar[0] = eps[0]
            for i in range(1, n_bins):
                ar[i] = ar_rho * ar[i - 1] + innov_sd * eps[i]
            eps = ar
        pos = np.arange(n_bins, dtype=np.float64) * float(step_bp)
        baseline = constant_offset * unit_scale
        if drift_amp != 0.0:
            baseline = baseline + drift_amp * unit_scale * np.sin(
                2.0 * np.pi * pos / max(float(length), 1.0)
            )
        signal = baseline + eps * true_sd
        for p_start, p_end, snr in peak_specs.get(chrom, ()):
            i0 = max(0, p_start // step_bp)
            i1 = min(n_bins, (p_end + step_bp - 1) // step_bp)
            signal[i0:i1] += snr * true_sd[i0:i1]
        sig_by_chrom[chrom] = signal
        sd_by_chrom[chrom] = given_sd
    return sig_by_chrom, sd_by_chrom


# ---------------------------------------------------------------------------
# Reader tests (BigWig, bedGraph, bedGraph.gz, tabix bedGraph.bgz)
# ---------------------------------------------------------------------------


@pytest.mark.correctness
def test_given_track_reader_consistency_across_formats_and_rebinning(tmp_path):
    chrom_sizes = {"chr1": 1050, "chr2": 400}
    # include signed signal, sub-bin intervals, multi-bin span, gap, and partial trailing bin
    sig_recs_c1 = [
        (100, 150, -2.0),
        (150, 200, 4.0),  # bin [100,200) mean = 1.0
        (200, 500, 3.5),  # spans 3 bins [200,300), [300,400), [400,500)
        (600, 700, 2.0),  # gap at [500,600)
        (1000, 1050, 5.0),  # partial final bin
    ]
    sd_recs_c1 = [
        (100, 150, 1.0),
        (150, 200, 3.0),  # RMS = sqrt((1 + 9)/2) = sqrt(5)
        (200, 500, 0.5),
        (600, 700, 0.0),  # zero sigma -> masked invalid
        (1000, 1050, 1.25),
    ]
    all_sig_bg = [("chr1", s, e, v) for s, e, v in sig_recs_c1]
    all_sd_bg = [("chr1", s, e, v) for s, e, v in sd_recs_c1]

    sig_bg = _write_bedgraph(
        tmp_path / "sig.bedGraph",
        all_sig_bg,
        header="track type=bedGraph name=sig",
    )
    sd_bg = _write_bedgraph(tmp_path / "sd.bedGraph", all_sd_bg)
    sig_gz = _write_bedgraph(tmp_path / "sig.bedGraph.gz", all_sig_bg, gzipped=True)
    sd_gz = _write_bedgraph(tmp_path / "sd.bedGraph.gz", all_sd_bg, gzipped=True)
    sig_tbx = _write_bedgraph(tmp_path / "sig.bg.bgz", all_sig_bg, tabix=True)
    sd_tbx = _write_bedgraph(tmp_path / "sd.bg.bgz", all_sd_bg, tabix=True)
    sig_bw = _write_bigwig(tmp_path / "sig.bw", chrom_sizes, {"chr1": sig_recs_c1})
    sd_bw = _write_bigwig(tmp_path / "sd.bw", chrom_sizes, {"chr1": sd_recs_c1})

    outputs = []
    for sig_p, sd_p in [
        (sig_bg, sd_bg),
        (sig_gz, sd_gz),
        (sig_tbx, sd_tbx),
        (sig_bw, sd_bw),
    ]:
        with GivenTrackReader(
            sig_p,
            sd_p,
            chromosomes=["chr1", "chr2"],
            chromSizes=chrom_sizes,
            binSizeBP=100,
        ) as reader:
            t1 = reader.readChromosome("chr1", 1050, blacklistRanges=[(300, 400)])
            t2 = reader.readChromosome("chr2", 400)
        assert t1 is not None
        assert t2 is None
        outputs.append(t1)

    ref = outputs[0]
    assert ref["startBP"] == 100
    assert ref["endBP"] == 1050
    expected_intervals = np.arange(100, 1100, 100, dtype=np.int64)
    assert np.array_equal(ref["intervals"], expected_intervals)
    # bin 0=[100,200): valid, mean=1.0, rms=sqrt(5)
    assert ref["mappableMask"][0]
    assert np.isclose(ref["signalVec"][0], 1.0, atol=1e-5)
    assert np.isclose(ref["sigmaVec"][0], np.sqrt(5.0), atol=1e-5)
    # bin 2=[300,400): blacklisted -> unmappable
    assert ref["blacklistMask"][2]
    assert not ref["mappableMask"][2]
    # bin 4=[500,600) uncovered and bin 5=[600,700) zero sigma -> unmappable
    assert not ref["mappableMask"][4]
    assert not ref["mappableMask"][5]
    # final partial bin 9=[1000,1050): valid
    assert ref["mappableMask"][9]
    assert np.isclose(ref["signalVec"][9], 5.0, atol=1e-5)
    assert np.isclose(ref["sigmaVec"][9], 1.25, atol=1e-5)

    for other in outputs[1:]:
        assert np.array_equal(other["intervals"], ref["intervals"])
        assert np.array_equal(other["mappableMask"], ref["mappableMask"])
        np.testing.assert_array_equal(other["signalVec"], ref["signalVec"])
        np.testing.assert_array_equal(other["sigmaVec"], ref["sigmaVec"])


@pytest.mark.correctness
def testGivenBedGraphPartialCoverage(tmp_path):
    signal = tmp_path / "signal.bg"
    signal.write_text(
        "chr1 -3 1 -0.1\nchr1 1 10 0.2\n"
        "chr1 100 120 1\nchr1 120 121 nan\n"
        "chr1 200 300 2\nchr1 240 255 9\n"
    )
    sigma = tmp_path / "sigma.bg"
    sigma.write_text("chr1\t0\t1\t0.1\nchr1\t1\t10\t0.2\nchr1\t100\t300\t1\n")
    indexed = pysam.tabix_index(str(sigma), preset="bed", csi=True)
    with GivenTrackReader(
        signal, indexed, chromosomes=["chr1"], chromSizes={"chr1": 255}, binSizeBP=100
    ) as reader:
        track = reader.readChromosome("chr1", 255)

    mean = (-0.1 + 9 * 0.2) / 10
    rms = np.sqrt((0.1 * 0.1 + 9 * (0.2 * 0.2)) / 10)
    np.testing.assert_array_equal(track["validDataMask"], [True, False, True])
    np.testing.assert_array_equal(track["signalVec"], [mean, 0.0, (55 * 2 + 15 * 9) / 70])
    np.testing.assert_array_equal(track["sigmaVec"], [rms, 1.0, 1.0])


@pytest.mark.correctness
def test_given_track_reader_rejects_negative_sigma_and_bad_format(tmp_path):
    with pytest.raises(ValueError, match="Unsupported track format"):
        detectGivenTrackFormat("signal.bam")

    sig_bg = _write_bedgraph(tmp_path / "sig.bedGraph", [("chr1", 0, 100, 1.0)])
    bad_sd_bg = _write_bedgraph(
        tmp_path / "sd.bedGraph", [("chr1", 0, 100, -0.5)], header="# sigma"
    )
    with pytest.raises(ValueError, match=r"Negative sigma value \(-0\.5\) at row 2"):
        with GivenTrackReader(
            sig_bg,
            bad_sd_bg,
            chromosomes=["chr1"],
            chromSizes={"chr1": 200},
            binSizeBP=100,
        ) as reader:
            reader.readChromosome("chr1", 200)

    bad_sd_bw = _write_bigwig(
        tmp_path / "sd.bw", {"chr1": 200}, {"chr1": [(0, 100, -0.25)]}
    )
    sig_bw = _write_bigwig(tmp_path / "sig.bw", {"chr1": 200}, {"chr1": [(0, 100, 1.0)]})
    with pytest.raises(ValueError, match="Negative sigma"):
        with GivenTrackReader(
            sig_bw,
            bad_sd_bw,
            chromosomes=["chr1"],
            chromSizes={"chr1": 200},
            binSizeBP=100,
        ) as reader:
            reader.readChromosome("chr1", 200)


# ---------------------------------------------------------------------------
# Choice 1 (tau_bg^2) and locus scoring tests
# ---------------------------------------------------------------------------


@pytest.mark.correctness
def test_empirical_bg_shared_var_heteroscedastic_accuracy_and_scale_equivariance():
    rng = np.random.default_rng(2026)
    n = 40_000
    # strongly heteroscedastic sigma spanning 10x
    sigma_vec = rng.choice([0.2, 0.5, 1.5, 2.0], size=n)
    peaks = rng.random(n) < 0.05

    # true tau_bg^2 = 0.0 -> empirical estimate should stay near 0 even with 10x heteroscedasticity
    y_cal = rng.normal(0.0, sigma_vec) + np.where(peaks, 4.5 * sigma_vec, 0.0)
    tau_zero = estimateGivenBgSharedVar(y_cal, sigma_vec)
    assert tau_zero < 0.05

    # true tau_bg^2 = 0.64 (sd = 0.8) -> empirical estimate recovers ~0.64
    true_tau_sq = 0.64
    y_over = rng.normal(0.0, np.sqrt(sigma_vec**2 + true_tau_sq)) + np.where(
        peaks, 5.0 * np.sqrt(sigma_vec**2 + true_tau_sq), 0.0
    )
    tau_est = estimateGivenBgSharedVar(y_over, sigma_vec)
    assert 0.50 < tau_est < 0.80

    # exact scale equivariance under (c * y, c * sigma) -> c^2 * tau_est
    for c in (1.0e-4, 1.0e4):
        tau_scaled = estimateGivenBgSharedVar(c * y_over, c * sigma_vec)
        assert np.isclose(tau_scaled, (c * c) * tau_est, rtol=1.0e-6)


@pytest.mark.correctness
def test_score_given_loci_detrend_bg_var_modes_and_scale_invariance():
    rng = np.random.default_rng(17)
    n = 6_000
    step_bp = 100
    pos = np.arange(n, dtype=np.float64) * step_bp
    sigma_vec = rng.uniform(0.4, 1.2, size=n)
    drift = 8.0 + 3.0 * np.sin(2.0 * np.pi * pos / (n * step_bp))
    peak_mask = np.zeros(n, dtype=bool)
    peak_mask[1500:1530] = True
    peak_mask[3500:3530] = True
    signal_vec = drift + rng.normal(0.0, sigma_vec) + np.where(peak_mask, 6.0 * sigma_vec, 0.0)

    # detrend=True removes constant offset and slow drift while preserving sigma scale
    scores_det, det_meta = scoreGivenLoci(
        signal_vec,
        sigma_vec,
        intervalBP=step_bp,
        baselineWindowBP=24_000,
        detrend=True,
        bgSharedVar=0.0,
        returnDetails=True,
    )
    bg_mask = ~peak_mask
    assert abs(float(np.median(scores_det[bg_mask]))) < 0.15
    assert float(np.mean(scores_det[peak_mask])) > 4.5
    assert det_meta["centeringMethod"] == "rollingMedian"
    assert det_meta["bgSharedVar"] == 0.0

    # detrend=False preserves exact signal / sqrt(sigma^2 + tau_bg^2)
    centered_sig = signal_vec - drift
    fixed_tau = 0.25
    scores_nodet, nodet_meta = scoreGivenLoci(
        centered_sig,
        sigma_vec,
        intervalBP=step_bp,
        detrend=False,
        bgSharedVar=fixed_tau,
        minEffect=0.5,
        returnDetails=True,
    )
    expected_z = (centered_sig - 0.5) / np.sqrt(sigma_vec**2 + fixed_tau)
    assert np.allclose(scores_nodet, expected_z)
    assert nodet_meta["centeringMethod"] == "none"
    assert np.isclose(nodet_meta["bgSharedVar"], fixed_tau)

    # prob and composite modes expose statScores and match closed-form transforms
    prob_scores, prob_meta = scoreGivenLoci(
        centered_sig,
        sigma_vec,
        intervalBP=step_bp,
        detrend=False,
        bgSharedVar=0.0,
        scoreMode="prob",
        probThreshold=0.25,
        returnDetails=True,
    )
    assert np.all((prob_scores >= 0.0) & (prob_scores <= 1.0))
    assert "statScores" in prob_meta
    assert np.allclose(prob_meta["statScores"], (centered_sig - 0.25) / sigma_vec)

    comp_scores, comp_meta = scoreGivenLoci(
        centered_sig,
        sigma_vec,
        intervalBP=step_bp,
        detrend=False,
        bgSharedVar=0.0,
        scoreMode="composite",
        compositeWeights=(1.0, 0.5, 0.25),
        compositeThreshold=0.1,
        returnDetails=True,
    )
    assert np.all(comp_scores >= 0.0)
    assert "statScores" in comp_meta
    assert np.all(comp_scores[centered_sig < 0.1] == 0.0)

    # exact scale invariance under (c * signal, c * sigma) with empirical bgSharedVar
    s1, d1 = scoreGivenLoci(
        signal_vec,
        sigma_vec,
        intervalBP=step_bp,
        baselineWindowBP=24_000,
        detrend=True,
        bgSharedVar="empirical",
        returnDetails=True,
    )
    s2, d2 = scoreGivenLoci(
        1.0e-4 * signal_vec,
        1.0e-4 * sigma_vec,
        intervalBP=step_bp,
        baselineWindowBP=24_000,
        detrend=True,
        bgSharedVar="empirical",
        returnDetails=True,
    )
    assert np.allclose(s1, s2, atol=1.0e-6, rtol=1.0e-5)
    assert np.isclose(d2["bgSharedVar"], 1.0e-8 * d1["bgSharedVar"], rtol=1.0e-5, atol=1.0e-14)
    assert np.allclose(d1["bgScoreAutocorrVec"], d2["bgScoreAutocorrVec"], atol=1.0e-6)

    # non-finite entries and zero sigma are masked cleanly; negative sigma raises
    sig_nan = centered_sig.copy()
    sd_zero = sigma_vec.copy()
    sig_nan[10] = np.nan
    sd_zero[20] = 0.0
    s_masked, d_masked = scoreGivenLoci(
        sig_nan, sd_zero, intervalBP=step_bp, detrend=False, returnDetails=True
    )
    assert np.all(np.isfinite(s_masked))
    assert not d_masked["validMask"][10]
    assert not d_masked["validMask"][20]

    sd_neg = sigma_vec.copy()
    sd_neg[5] = -0.1
    with pytest.raises(ValueError, match="non-negative"):
        scoreGivenLoci(centered_sig, sd_neg, intervalBP=step_bp, detrend=False)


# ---------------------------------------------------------------------------
# Choice 2, Option A (1D ashr half-normal EB occupancy) tests
# ---------------------------------------------------------------------------


@pytest.mark.correctness
def test_estimate_given_track_budgets_multichrom_null_outliers_and_invariance():
    rng = np.random.default_rng(314)
    n = 30_000

    def _make_summary(true_frac: float, snr: float = 4.5, neg_frac: float = 0.0, outlier: bool = False):
        sd = rng.uniform(0.5, 1.5, size=n)
        u = rng.random(n)
        y = rng.normal(0.0, sd)
        y = np.where(u < true_frac, y + snr * sd, y)
        if neg_frac > 0.0:
            y = np.where((u >= true_frac) & (u < true_frac + neg_frac), y - snr * sd, y)
        if outlier:
            y[0] = 1.0e8
        return summarizeGivenBudgetTrack(
            y, sd, intervalBP=100, detrend=False, bgSharedVar=0.0
        )

    summaries = {
        "chrHigh": _make_summary(0.10, outlier=True),
        "chrMid": _make_summary(0.03),
        "chrLow": _make_summary(0.006),
        "chrTwoSided": _make_summary(0.04, neg_frac=0.05),
        "chrNull": _make_summary(0.0),
        "chrConst": summarizeGivenBudgetTrack(
            np.zeros(n), np.ones(n), intervalBP=100, detrend=False
        ),
    }
    res = estimateGivenTrackBudgets(summaries)

    assert res["chrHigh"]["budgetMethod"] == "ash_half_normal_eb"
    assert 0.075 <= res["chrHigh"]["budgetFraction"] <= 0.135
    assert 0.020 <= res["chrMid"]["budgetFraction"] <= 0.045
    assert 0.003 <= res["chrLow"]["budgetFraction"] <= 0.012
    assert 0.028 <= res["chrTwoSided"]["budgetFraction"] <= 0.058
    # pure null and constant chromosomes must remain strictly 0.0
    assert res["chrNull"]["budgetFraction"] == 0.0
    assert res["chrConst"]["budgetFraction"] == 0.0
    # chromosome ranking preserved
    assert (
        res["chrHigh"]["budgetFraction"]
        > res["chrMid"]["budgetFraction"]
        > res["chrLow"]["budgetFraction"]
        > res["chrNull"]["budgetFraction"]
    )
    # lfdr threshold sweep is monotone non-decreasing (lfdr<0.25 <= lfdr<0.5 <= lfdr<0.75)
    t_buds = res["chrMid"]["thresholdBudgets"]
    assert len(t_buds) == 3
    assert t_buds[0] <= t_buds[1] <= t_buds[2]

    # exact scale invariance of joint EB fit across 8 orders of magnitude
    scaled_summaries = {
        c: {
            **st,
            "ySubVec": 1.0e-4 * np.asarray(st["ySubVec"], dtype=np.float64),
            "effSdSubVec": 1.0e-4 * np.asarray(st["effSdSubVec"], dtype=np.float64),
        }
        for c, st in summaries.items()
        if c != "chrHigh"  # exclude fixed absolute 1e8 outlier from scaling test
    }
    ref_no_out = estimateGivenTrackBudgets(
        {c: st for c, st in summaries.items() if c != "chrHigh"}
    )
    res_scaled = estimateGivenTrackBudgets(scaled_summaries)
    for c in scaled_summaries:
        assert np.isclose(
            res_scaled[c]["budgetFraction"],
            ref_no_out[c]["budgetFraction"],
            atol=1.0e-6,
            rtol=1.0e-5,
        )


# ---------------------------------------------------------------------------
# Config validation tests
# ---------------------------------------------------------------------------


@pytest.mark.correctness
def test_given_track_config_validation_and_overrides(tmp_path):
    sizes_file = _write_chrom_sizes(tmp_path / "sizes.tsv", {"chr1": 10_000})
    sig_file = tmp_path / "sig.bedGraph"
    sd_file = tmp_path / "sd.bedGraph"
    sig_file.write_text("chr1\t0\t100\t1.0\n", encoding="utf-8")
    sd_file.write_text("chr1\t0\t100\t0.5\n", encoding="utf-8")

    base_cfg = {
        "genomeParams": {"chromSizesFile": str(sizes_file), "useBlacklist": False},
        "inputParams": {
            "signalTrack": str(sig_file),
            "sigmaTrack": str(sd_file),
        },
        "countingParams": {"intervalSizeBP": 100},
        "peakParams": {"lengthScaleBP": 1000},
        "outputParams": {"outputFile": str(tmp_path / "out.bed")},
    }
    resolved = resolveConfig(base_cfg)
    assert resolved.inputParams.hasGivenTracks
    assert resolved.countingParams.intervalSizeBP == 100
    assert resolved.countingParams.normMethod == "NONE"
    assert resolved.peakParams.scoreBgSharedVar == 0.0
    assert resolved.peakParams.signalDetrend is True
    assert resolved.peakParams.minPeakScore == 0.0

    # missing intervalSizeBP rejected (and accepted via --set override)
    no_bin = {k: v for k, v in base_cfg.items() if k != "countingParams"}
    with pytest.raises(ValueError, match="intervalSizeBP"):
        resolveConfig(no_bin)
    with pytest.raises(ValueError, match="intervalSizeBP"):
        resolveConfig({**base_cfg, "countingParams": {"intervalSizeBP": None}})
    res_set_bin = resolveConfig(no_bin, overrides=["countingParams.intervalSizeBP=50"])
    assert res_set_bin.countingParams.intervalSizeBP == 50

    # missing lengthScaleBP rejected
    no_ls = {**base_cfg, "peakParams": {}}
    with pytest.raises(ValueError, match="lengthScaleBP"):
        resolveConfig(no_ls)

    # missing one of signalTrack / sigmaTrack rejected
    with pytest.raises(ValueError, match="provided together"):
        resolveConfig({**base_cfg, "inputParams": {"signalTrack": str(sig_file)}})

    # combining given tracks with raw files rejected
    with pytest.raises(ValueError, match="Cannot combine"):
        resolveConfig(
            {
                **base_cfg,
                "inputParams": {
                    "signalTrack": str(sig_file),
                    "sigmaTrack": str(sd_file),
                    "files": ["a.bam", "b.bam", "c.bam"],
                },
            }
        )

    # non-NONE normalization rejected
    with pytest.raises(ValueError, match="Library normalization"):
        resolveConfig(
            {**base_cfg, "countingParams": {"intervalSizeBP": 100, "normMethod": "RPGC"}}
        )

    # scaleFactor != 1 rejected
    with pytest.raises(ValueError, match="scaleFactor"):
        resolveConfig(
            {**base_cfg, "countingParams": {"intervalSizeBP": 100, "scaleFactor": 2.0}}
        )

    # invalid scoreBgSharedVar rejected (string, negative, bool)
    for bad_bg in ("auto", -0.1, True):
        with pytest.raises(ValueError):
            resolveConfig(
                {
                    **base_cfg,
                    "peakParams": {"lengthScaleBP": 1000, "scoreBgSharedVar": bad_bg},
                }
            )

    # empirical and fixed positive constant accepted via --set overrides
    cfg_emp = resolveConfig(
        base_cfg,
        overrides=[
            "peakParams.scoreBgSharedVar=empirical",
            "peakParams.signalDetrend=false",
        ],
    )
    assert cfg_emp.peakParams.scoreBgSharedVar == "empirical"
    assert cfg_emp.peakParams.signalDetrend is False

    cfg_const = resolveConfig(
        base_cfg, overrides=["peakParams.scoreBgSharedVar=0.25"]
    )
    assert np.isclose(cfg_const.peakParams.scoreBgSharedVar, 0.25)

    # raw mode rejects given-only options
    raw_cfg = {
        "genomeParams": {"chromSizesFile": str(sizes_file), "useBlacklist": False},
        "inputParams": {"files": ["r1.bam", "r2.bam", "r3.bam"]},
        "peakParams": {"scoreBgSharedVar": "empirical"},
    }
    with pytest.raises(ValueError, match="scoreBgSharedVar"):
        resolveConfig(raw_cfg)
    with pytest.raises(ValueError, match="signalDetrend"):
        resolveConfig(
            {**raw_cfg, "peakParams": {"signalDetrend": False}}
        )

    # relative paths in YAML resolve against YAML directory while --set resolves from cwd
    sub_dir = tmp_path / "yaml_dir"
    sub_dir.mkdir()
    rel_sig = sub_dir / "rel_sig.bw"
    rel_sd = sub_dir / "rel_sd.bw"
    rel_sig.write_bytes(b"")
    rel_sd.write_bytes(b"")
    yaml_path = sub_dir / "cfg.yaml"
    yaml_path.write_text(
        yaml.safe_dump(
            {
                "genomeParams": {"chromSizesFile": str(sizes_file), "useBlacklist": False},
                "inputParams": {
                    "signalTrack": "rel_sig.bw",
                    "sigmaTrack": "rel_sd.bw",
                },
                "countingParams": {"intervalSizeBP": 50},
                "peakParams": {"lengthScaleBP": 1500},
            }
        ),
        encoding="utf-8",
    )
    res_yaml = resolveConfig(yaml_path)
    assert Path(res_yaml.inputParams.signalTrack) == rel_sig.resolve()
    assert Path(res_yaml.inputParams.sigmaTrack) == rel_sd.resolve()
    overridden = applyConfigOverrides(
        {"inputParams": {"signalTrack": str(rel_sig), "sigmaTrack": str(rel_sd)}},
        ["inputParams.signalTrack=override.bw"],
    )
    assert Path(overridden["inputParams"]["signalTrack"]) == (Path.cwd() / "override.bw").resolve()


# ---------------------------------------------------------------------------
# End-to-end run_rocco tests (BigWig, bedGraph, budget modes, Choice 1, CLI)
# ---------------------------------------------------------------------------


@pytest.mark.correctness
def test_run_rocco_given_tracks_end_to_end_bigwig_and_bedgraph(tmp_path):
    rng = np.random.default_rng(77)
    step_bp = 100
    chrom_sizes = {"chr1": 600_000, "chr2": 400_000, "chrNull": 300_000}
    peaks_c1 = [(40_000 + k * 50_000, 40_000 + k * 50_000 + 2_500, 5.5) for k in range(10)]
    peaks_c2 = [(60_000 + k * 90_000, 60_000 + k * 90_000 + 2_500, 5.5) for k in range(3)]
    peak_specs = {"chr1": peaks_c1, "chr2": peaks_c2, "chrNull": []}
    true_bed = [
        (c, s, e) for c, plist in peak_specs.items() for (s, e, _) in plist
    ]

    sig_map, sd_map = _plant_synthetic_tracks(
        rng,
        chrom_sizes,
        step_bp,
        peak_specs,
        drift_amp=2.5,
        constant_offset=10.0,
        ar_rho=0.5,
    )
    sizes_file = _write_chrom_sizes(tmp_path / "sizes.tsv", chrom_sizes)

    bw_sig_recs: dict[str, list[tuple[int, int, float]]] = {}
    bw_sd_recs: dict[str, list[tuple[int, int, float]]] = {}
    bg_sig_recs: list[tuple[str, int, int, float]] = []
    bg_sd_recs: list[tuple[str, int, int, float]] = []
    for chrom, sig_vec in sig_map.items():
        sd_vec = sd_map[chrom]
        starts = np.arange(sig_vec.size, dtype=np.int64) * step_bp
        ends = np.minimum(starts + step_bp, chrom_sizes[chrom])
        bw_sig_recs[chrom] = [
            (int(s), int(e), float(v)) for s, e, v in zip(starts, ends, sig_vec)
        ]
        bw_sd_recs[chrom] = [
            (int(s), int(e), float(v)) for s, e, v in zip(starts, ends, sd_vec)
        ]
        bg_sig_recs.extend((chrom, s, e, v) for s, e, v in bw_sig_recs[chrom])
        bg_sd_recs.extend((chrom, s, e, v) for s, e, v in bw_sd_recs[chrom])

    sig_bw = _write_bigwig(tmp_path / "signal.bw", chrom_sizes, bw_sig_recs)
    sd_bw = _write_bigwig(tmp_path / "sigma.bw", chrom_sizes, bw_sd_recs)
    sig_bg = _write_bedgraph(tmp_path / "signal.bedGraph.gz", bg_sig_recs, gzipped=True)
    sd_bg = _write_bedgraph(tmp_path / "sigma.bedGraph.gz", bg_sd_recs, gzipped=True)

    out_bw = run_rocco(
        {
            "experimentName": "given_bw",
            "genomeParams": {"chromSizesFile": str(sizes_file), "useBlacklist": False},
            "inputParams": {"signalTrack": str(sig_bw), "sigmaTrack": str(sd_bw)},
            "countingParams": {"intervalSizeBP": step_bp},
            "peakParams": {"lengthScaleBP": 2500, "peakMode": "both"},
            "outputParams": {"outputPrefix": str(tmp_path / "bw_run")},
        }
    )
    called_bw = _load_bed3(Path(out_bw["outputFile"]))
    assert _interval_jaccard(called_bw, true_bed) > 0.85
    # pure null chromosome calls zero peaks
    assert all(c != "chrNull" for c, _, _ in called_bw)
    assert Path(out_bw["narrowPeakFile"]).is_file()
    assert Path(out_bw["broadPeakFile"]).is_file()
    assert Path(out_bw["gappedPeakFile"]).is_file()
    sens_path = Path(out_bw["sensitivityFile"])
    assert sens_path.is_file()
    sens_text = sens_path.read_text(encoding="utf-8")
    assert "baselineWindowBP" in sens_text
    assert "gamma" in sens_text
    assert "lfdr<0.5" in sens_text
    assert out_bw["normalization"]["method"] == "NONE"

    # check narrowPeak summits and HAC significance
    np_lines = [
        ln.strip().split("\t")
        for ln in Path(out_bw["narrowPeakFile"]).read_text(encoding="utf-8").splitlines()
        if ln.strip()
    ]
    assert len(np_lines) == len(called_bw)
    for row in np_lines:
        start, end = int(row[1]), int(row[2])
        summit_off = int(row[9])
        assert 0 <= summit_off < (end - start)
        assert float(row[7]) > 2.0  # -log10(p) > 2

    # bedGraph.gz + lowMemory=True matches BigWig output closely
    out_bg = run_rocco(
        {
            "experimentName": "given_bg",
            "genomeParams": {"chromSizesFile": str(sizes_file), "useBlacklist": False},
            "inputParams": {"signalTrack": str(sig_bg), "sigmaTrack": str(sd_bg)},
            "countingParams": {"intervalSizeBP": step_bp, "lowMemory": True},
            "peakParams": {"lengthScaleBP": 2500, "peakMode": "both"},
            "outputParams": {"outputPrefix": str(tmp_path / "bg_run")},
        }
    )
    called_bg = _load_bed3(Path(out_bg["outputFile"]))
    assert _interval_jaccard(called_bw, called_bg) > 0.99


@pytest.mark.correctness
def test_run_rocco_given_tracks_empirical_bg_var_rescues_underdispersed_sigma(
    tmp_path, caplog
):
    rng = np.random.default_rng(101)
    step_bp = 100
    chrom_sizes = {"chr1": 500_000, "chrNull": 400_000}
    peaks_c1 = [(40_000 + k * 60_000, 40_000 + k * 60_000 + 2_000, 6.0) for k in range(6)]
    peak_specs = {"chr1": peaks_c1, "chrNull": []}
    true_bed = [("chr1", s, e) for s, e, _ in peaks_c1]

    # omitted additive shared background variance tau_bg^2 = 4.0 on top of technical sigma
    sig_map, sd_map = _plant_synthetic_tracks(
        rng, chrom_sizes, step_bp, peak_specs, extra_bg_var=4.0
    )
    sizes_file = _write_chrom_sizes(tmp_path / "sizes.tsv", chrom_sizes)
    sig_bg = _write_bedgraph(
        tmp_path / "sig.bedGraph",
        [
            (c, i * step_bp, (i + 1) * step_bp, float(v))
            for c, arr in sig_map.items()
            for i, v in enumerate(arr)
        ],
    )
    sd_bg = _write_bedgraph(
        tmp_path / "sd.bedGraph",
        [
            (c, i * step_bp, (i + 1) * step_bp, float(v))
            for c, arr in sd_map.items()
            for i, v in enumerate(arr)
        ],
    )

    with caplog.at_level("WARNING", logger="rocco.rocco"):
        out_fixed = run_rocco(
            {
                "genomeParams": {"chromSizesFile": str(sizes_file), "useBlacklist": False},
                "inputParams": {"signalTrack": str(sig_bg), "sigmaTrack": str(sd_bg)},
                "countingParams": {"intervalSizeBP": step_bp},
                "peakParams": {
                    "lengthScaleBP": 2000,
                    "signalDetrend": False,
                    "scoreBgSharedVar": 0.0,
                    "peakMode": "narrow",
                },
                "outputParams": {"outputPrefix": str(tmp_path / "fixed0")},
            }
        )
    assert any("underdispersed" in rec.message for rec in caplog.records)

    out_emp = run_rocco(
        {
            "genomeParams": {"chromSizesFile": str(sizes_file), "useBlacklist": False},
            "inputParams": {"signalTrack": str(sig_bg), "sigmaTrack": str(sd_bg)},
            "countingParams": {"intervalSizeBP": step_bp},
            "peakParams": {
                "lengthScaleBP": 2000,
                "signalDetrend": False,
                "scoreBgSharedVar": "empirical",
                "peakMode": "narrow",
            },
            "outputParams": {"outputPrefix": str(tmp_path / "emp")},
        }
    )
    called_fixed = _load_bed3(Path(out_fixed["outputFile"]))
    called_emp = _load_bed3(Path(out_emp["outputFile"]))
    # fixed tau_bg=0 overcalls badly under omitted background variance while empirical rescues recovery
    j_fixed = _interval_jaccard(called_fixed, true_bed)
    j_emp = _interval_jaccard(called_emp, true_bed)
    assert j_emp > 0.85
    assert j_emp > j_fixed + 0.30
    assert all(c != "chrNull" for c, _, _ in called_emp)

    # undetrended run skips invariant baselineWindowBP axis in sensitivity TSV
    sens_lines = Path(out_emp["sensitivityFile"]).read_text(encoding="utf-8").splitlines()
    axes = {ln.split("\t")[1] for ln in sens_lines[1:] if ln.strip()}
    assert "baselineWindowBP" not in axes
    assert "gamma" in axes
    assert "budgetThreshold" in axes


@pytest.mark.correctness
def test_run_rocco_given_tracks_budget_modes_small_units_and_cli(tmp_path):
    rng = np.random.default_rng(202)
    step_bp = 100
    chrom_sizes = {"chr1": 300_000, "chr2": 300_000}
    peak_specs = {
        "chr1": [(50_000, 52_000, 6.0), (150_000, 152_000, 6.0), (220_000, 222_000, 6.0)],
        "chr2": [(100_000, 102_000, 6.0)],
    }
    true_bed = [(c, s, e) for c, pl in peak_specs.items() for s, e, _ in pl]
    # tiny user units (~1e-3) to verify minPeakScore=0.0 default does not drop peaks
    sig_map, sd_map = _plant_synthetic_tracks(
        rng, chrom_sizes, step_bp, peak_specs, unit_scale=1.0e-3
    )
    sizes_file = _write_chrom_sizes(tmp_path / "sizes.tsv", chrom_sizes)
    sig_bg = _write_bedgraph(
        tmp_path / "sig.bedGraph",
        [
            (c, i * step_bp, (i + 1) * step_bp, float(v))
            for c, arr in sig_map.items()
            for i, v in enumerate(arr)
        ],
    )
    sd_bg = _write_bedgraph(
        tmp_path / "sd.bedGraph",
        [
            (c, i * step_bp, (i + 1) * step_bp, float(v))
            for c, arr in sd_map.items()
            for i, v in enumerate(arr)
        ],
    )

    # explicit selectionPenalty + small units
    out_pen = run_rocco(
        {
            "genomeParams": {"chromSizesFile": str(sizes_file), "useBlacklist": False},
            "inputParams": {"signalTrack": str(sig_bg), "sigmaTrack": str(sd_bg)},
            "countingParams": {"intervalSizeBP": step_bp},
            "peakParams": {
                "lengthScaleBP": 2000,
                "signalDetrend": False,
                "selectionPenalty": 3.0,
                "peakMode": "narrow",
            },
            "outputParams": {"outputPrefix": str(tmp_path / "pen_run")},
        }
    )
    called_pen = _load_bed3(Path(out_pen["outputFile"]))
    np_pen = _load_bed3(Path(out_pen["narrowPeakFile"]))
    assert _interval_jaccard(called_pen, true_bed) > 0.85
    assert len(np_pen) == len(called_pen)

    # explicit flat budget
    out_flat = run_rocco(
        {
            "genomeParams": {"chromSizesFile": str(sizes_file), "useBlacklist": False},
            "inputParams": {"signalTrack": str(sig_bg), "sigmaTrack": str(sd_bg)},
            "countingParams": {"intervalSizeBP": step_bp},
            "peakParams": {
                "lengthScaleBP": 2000,
                "signalDetrend": False,
                "budget": 0.02,
                "budgetMode": "flat",
                "peakMode": "narrow",
            },
            "outputParams": {"outputPrefix": str(tmp_path / "flat_run")},
        }
    )
    assert Path(out_flat["narrowPeakFile"]).is_file()
    assert len(_load_bed3(Path(out_flat["outputFile"]))) >= 4

    # explicit proportional budget via CLI main()
    yaml_cfg = tmp_path / "cli_run.yaml"
    yaml_cfg.write_text(
        yaml.safe_dump(
            {
                "genomeParams": {"chromSizesFile": str(sizes_file), "useBlacklist": False},
                "inputParams": {"signalTrack": str(sig_bg), "sigmaTrack": str(sd_bg)},
                "countingParams": {"intervalSizeBP": step_bp},
                "peakParams": {
                    "lengthScaleBP": 2000,
                    "budget": 0.015,
                    "budgetMode": "proportional",
                    "peakMode": "narrow",
                },
                "outputParams": {"outputPrefix": str(tmp_path / "cli_out")},
            }
        ),
        encoding="utf-8",
    )
    rocco_main(["--config", str(yaml_cfg), "--set", "peakParams.signalDetrend=false"])
    cli_called = _load_bed3(tmp_path / "cli_out.bed")
    assert _interval_jaccard(cli_called, true_bed) > 0.75


@pytest.mark.correctness
def test_given_reader_uncovered_signal_idempotent_read_and_multichunk(tmp_path, monkeypatch):
    import rocco.given as rg

    chrom_sizes = {"chr1": 1050}
    # signal has an uncovered gap [200, 300) where sigma is covered and positive
    sig_recs = [(0, 200, 10.0), (300, 1050, 10.0)]
    sd_recs = [(0, 1050, 1.0)]
    sig_bg = _write_bedgraph(
        tmp_path / "sig_gap.bedGraph", [("chr1", s, e, v) for s, e, v in sig_recs]
    )
    sd_bg = _write_bedgraph(
        tmp_path / "sd_gap.bedGraph", [("chr1", s, e, v) for s, e, v in sd_recs]
    )
    sig_bw = _write_bigwig(tmp_path / "sig_gap.bw", chrom_sizes, {"chr1": sig_recs})
    sd_bw = _write_bigwig(tmp_path / "sd_gap.bw", chrom_sizes, {"chr1": sd_recs})

    with GivenTrackReader(
        sig_bg, sd_bg, chromosomes=["chr1"], chromSizes=chrom_sizes, binSizeBP=100
    ) as reader:
        t_bg_first = reader.readChromosome("chr1", 1050)
        t_bg_second = reader.readChromosome("chr1", 1050)
        t_bg_release = reader.readChromosome("chr1", 1050, release=True)
        t_bg_after = reader.readChromosome("chr1", 1050)
    with GivenTrackReader(
        sig_bw, sd_bw, chromosomes=["chr1"], chromSizes=chrom_sizes, binSizeBP=100
    ) as reader:
        t_bw_single = reader.readChromosome("chr1", 1050)
    monkeypatch.setattr(rg, "_BIGWIG_CHUNK_BP", 350)
    with GivenTrackReader(
        sig_bw, sd_bw, chromosomes=["chr1"], chromSizes=chrom_sizes, binSizeBP=100
    ) as reader:
        t_bw_multi = reader.readChromosome("chr1", 1050)

    assert t_bg_first is not None and t_bg_second is not None and t_bg_release is not None
    assert t_bg_after is None
    assert t_bw_single is not None and t_bw_multi is not None
    # uncovered signal bin [200, 300) must be masked identically in bedGraph and BigWig
    assert not t_bg_first["mappableMask"][2]
    assert np.array_equal(t_bg_first["mappableMask"], t_bw_single["mappableMask"])
    assert np.allclose(t_bg_first["signalVec"], t_bw_single["signalVec"])
    assert np.array_equal(t_bg_first["signalVec"], t_bg_second["signalVec"])
    assert np.array_equal(t_bw_single["mappableMask"], t_bw_multi["mappableMask"])
    assert np.allclose(t_bw_single["signalVec"], t_bw_multi["signalVec"])


@pytest.mark.correctness
def test_given_two_sided_bg_var_min_effect_null_scale_short_nulls_and_tiny_units():
    rng = np.random.default_rng(404)

    # two-sided differential contrast should not inflate empirical tau_bg^2
    for true_tau_sq in (0.0, 1.0):
        sd = rng.uniform(0.4, 1.6, size=40_000)
        tot = np.sqrt(sd * sd + true_tau_sq)
        y = rng.normal(0.0, tot)
        u = rng.random(40_000)
        y = np.where(u < 0.05, y + 5.0 * tot, y)
        y = np.where((u >= 0.05) & (u < 0.15), y - 5.0 * tot, y)
        est = estimateGivenBgSharedVar(y, sd)
        assert abs(est - true_tau_sq) < 0.18

    # heteroscedastic sigma + minEffect > 0 must keep bgNullScale calibrated near 1.0
    sd_h = rng.uniform(0.2, 2.0, size=20_000)
    y_h = rng.normal(0.0, sd_h)
    y_h[5000:5030] += 8.0 * sd_h[5000:5030]
    _, det_zero = scoreGivenLoci(
        y_h, sd_h, 100, detrend=False, scoreMode="wald", minEffect=0.0, returnDetails=True
    )
    _, det_shift = scoreGivenLoci(
        y_h, sd_h, 100, detrend=False, scoreMode="wald", minEffect=2.0, returnDetails=True
    )
    assert np.isclose(det_shift["bgNullScale"], det_zero["bgNullScale"], atol=1.0e-6)
    assert 0.90 < det_shift["bgNullScale"] < 1.05

    # exact scale invariance even below 1e-12
    s_ref, d_ref = scoreGivenLoci(
        y_h, sd_h, 100, detrend=False, bgSharedVar="empirical", returnDetails=True
    )
    b_ref = estimateGivenTrackBudgets(
        {"chr1": summarizeGivenBudgetTrack(y_h, sd_h, detrend=False, bgSharedVar="empirical")}
    )["chr1"]["budgetFraction"]
    s_tiny, d_tiny = scoreGivenLoci(
        1.0e-18 * y_h,
        1.0e-18 * sd_h,
        100,
        detrend=False,
        bgSharedVar="empirical",
        returnDetails=True,
    )
    b_tiny = estimateGivenTrackBudgets(
        {
            "chr1": summarizeGivenBudgetTrack(
                1.0e-18 * y_h, 1.0e-18 * sd_h, detrend=False, bgSharedVar="empirical"
            )
        }
    )["chr1"]["budgetFraction"]
    assert np.allclose(s_tiny, s_ref, rtol=1.0e-6, atol=1.0e-6)
    assert np.isclose(d_tiny["bgNullScale"], d_ref["bgNullScale"], atol=1.0e-6)
    assert np.isclose(b_tiny, b_ref, rtol=1.0e-6, atol=1.0e-6)

    # short pure-null contigs stay zeroed while HDR scale grid covers extreme SNR
    sd_act = rng.uniform(0.5, 1.5, size=20_000)
    y_act = rng.normal(0.0, sd_act)
    y_act[:600] += 5.0 * sd_act[:600]
    short_null_summs = {"chrAct": summarizeGivenBudgetTrack(y_act, sd_act, detrend=False)}
    for idx in range(10):
        sd_n = rng.uniform(0.5, 1.5, size=1_000)
        y_n = rng.normal(0.0, sd_n)
        short_null_summs[f"chrNull{idx}"] = summarizeGivenBudgetTrack(y_n, sd_n, detrend=False)
    eb_short = estimateGivenTrackBudgets(short_null_summs)
    for idx in range(10):
        assert eb_short[f"chrNull{idx}"]["budgetFraction"] == 0.0

    y_hdr = rng.normal(0.0, 1.0, size=10_000)
    y_hdr[:400] += 1.0e5
    eb_hdr = estimateGivenTrackBudgets(
        {"chrHDR": summarizeGivenBudgetTrack(y_hdr, np.ones(10_000), detrend=False)}
    )["chrHDR"]
    assert max(eb_hdr["ashGridScales"]) >= 1.0e5
    assert 0.03 <= eb_hdr["budgetFraction"] <= 0.05


@pytest.mark.correctness
def test_run_rocco_given_composite_prob_scale_invariance_and_warnings(tmp_path, caplog):
    rng = np.random.default_rng(505)
    step_bp = 100
    chrom_sizes = {"chr1": 400_000, "chrNull": 300_000}
    peaks_c1 = [(50_000 + k * 50_000, 50_000 + k * 50_000 + 2_000, 6.0) for k in range(6)]
    peak_specs = {"chr1": peaks_c1, "chrNull": []}
    true_bed = [("chr1", s, e) for s, e, _ in peaks_c1]
    base_sig, base_sd = _plant_synthetic_tracks(rng, chrom_sizes, step_bp, peak_specs)
    sizes_file = _write_chrom_sizes(tmp_path / "sizes.tsv", chrom_sizes)

    # composite and prob modes stay scale-invariant across 1e-3, 1.0, and 1e3 in peakMode="both"
    for mode in ("composite", "prob"):
        beds_by_scale = {}
        broads_by_scale = {}
        for scale in (1.0e-3, 1.0, 1.0e3):
            sig_p = _write_bedgraph(
                tmp_path / f"sig_{mode}_{scale:g}.bedGraph",
                [
                    (c, i * step_bp, (i + 1) * step_bp, float(v * scale))
                    for c, arr in base_sig.items()
                    for i, v in enumerate(arr)
                ],
            )
            sd_p = _write_bedgraph(
                tmp_path / f"sd_{mode}_{scale:g}.bedGraph",
                [
                    (c, i * step_bp, (i + 1) * step_bp, float(v * scale))
                    for c, arr in base_sd.items()
                    for i, v in enumerate(arr)
                ],
            )
            out = run_rocco(
                {
                    "genomeParams": {"chromSizesFile": str(sizes_file), "useBlacklist": False},
                    "inputParams": {"signalTrack": str(sig_p), "sigmaTrack": str(sd_p)},
                    "countingParams": {"intervalSizeBP": step_bp},
                    "peakParams": {
                        "lengthScaleBP": 2000,
                        "signalDetrend": False,
                        "scoreMode": mode,
                        "peakMode": "both",
                    },
                    "outputParams": {"outputPrefix": str(tmp_path / f"run_{mode}_{scale:g}")},
                }
            )
            called = _load_bed3(Path(out["outputFile"]))
            broad = _load_bed3(Path(out["broadPeakFile"]))
            assert _interval_jaccard(called, true_bed) > 0.85
            assert all(c != "chrNull" for c, _, _ in called)
            beds_by_scale[scale] = called
            broads_by_scale[scale] = broad
        assert beds_by_scale[1.0e-3] == beds_by_scale[1.0] == beds_by_scale[1.0e3]
        assert broads_by_scale[1.0e-3] == broads_by_scale[1.0] == broads_by_scale[1.0e3]

    # pre-shrunk track with scoreBgSharedVar=empirical warns on conservative sigma and skips tile-floor warning
    shrunk_sig = rng.normal(0.0, 0.45, size=2_000)
    shrunk_sig[500:520] += 5.0
    shrunk_sizes = _write_chrom_sizes(tmp_path / "shrunk_sizes.tsv", {"chr1": 200_000})
    shrunk_sig_p = _write_bedgraph(
        tmp_path / "shrunk_sig.bedGraph",
        [("chr1", i * step_bp, (i + 1) * step_bp, float(v)) for i, v in enumerate(shrunk_sig)],
    )
    shrunk_sd_p = _write_bedgraph(
        tmp_path / "shrunk_sd.bedGraph",
        [("chr1", i * step_bp, (i + 1) * step_bp, 1.0) for i in range(2_000)],
    )
    caplog.clear()
    with caplog.at_level("WARNING", logger="rocco.rocco"):
        res_shrunk = run_rocco(
            {
                "genomeParams": {"chromSizesFile": str(shrunk_sizes), "useBlacklist": False},
                "inputParams": {"signalTrack": str(shrunk_sig_p), "sigmaTrack": str(shrunk_sd_p)},
                "countingParams": {"intervalSizeBP": step_bp},
                "peakParams": {
                    "lengthScaleBP": 500,
                    "signalDetrend": False,
                    "scoreBgSharedVar": "empirical",
                    "peakMode": "narrow",
                },
                "outputParams": {"outputPrefix": str(tmp_path / "shrunk_emp")},
            }
        )
    warn_msgs = [rec.message for rec in caplog.records]
    assert any("conservative" in msg for msg in warn_msgs)
    assert not any("hitTileFloor" in msg for msg in warn_msgs)
    assert res_shrunk["lengthScale"]["baselineWindowBP"] == 0
    assert not res_shrunk["lengthScale"]["hitTileFloor"]
