r"""
ROCCO: Inference
==================================================================================

Functions for scoring loci and estimating chromosome-specific peak budgets.
"""

from __future__ import annotations

from collections.abc import Sequence
import logging
from typing import Any, Dict, Tuple

import numpy as np
from scipy import stats

from . import _budget, _gls

logger = logging.getLogger(__name__)
_CENTERING_WINDOW_BP = 1_250_000
_TINY = float(np.finfo(np.float64).tiny)
_DEFAULT_DAWID_SKENE_Z_THRESHOLDS: tuple[float, ...] = (1.75, 2.25, 2.75)


def _robust_scale(values: np.ndarray, floor: float = 1.0e-6) -> float:
    values_ = np.asarray(values, dtype=np.float64)
    if values_.size == 0:
        return float(floor)
    mad = np.median(np.abs(values_ - np.median(values_)))
    return float(max(mad * 1.4826, floor))


def _resolve_centering_window_bins(n_loci: int, interval_bp: int) -> int:
    n_loci_ = int(n_loci)
    interval_bp_ = int(interval_bp)
    if n_loci_ <= 0:
        raise ValueError("`chrom_matrix` must contain at least one locus")
    if interval_bp_ <= 0:
        raise ValueError("`interval_bp` must be positive")
    target_bins = int(np.floor((_CENTERING_WINDOW_BP / float(interval_bp_)) + 0.5))
    target_bins = max(1, target_bins)
    if (target_bins % 2) == 0:
        target_bins += 1
    if target_bins > n_loci_:
        target_bins = n_loci_ if (n_loci_ % 2) == 1 else n_loci_ - 1
    return int(max(1, target_bins))


def _savgol_order_zero_baseline(
    values: np.ndarray,
    window_bins: int,
    valid_mask: np.ndarray | None = None,
) -> np.ndarray:
    matrix = np.asarray(values, dtype=np.float64)
    if matrix.ndim != 2:
        raise ValueError("`values` must be two-dimensional")
    n_loci = int(matrix.shape[1])
    window_bins_ = int(window_bins)
    if window_bins_ <= 0 or window_bins_ > n_loci or (window_bins_ % 2) == 0:
        raise ValueError("`window_bins` must be an odd value within the track length")

    if valid_mask is None:
        prefix_sums = np.empty((matrix.shape[0], n_loci + 1), dtype=np.float64)
        prefix_sums[:, 0] = 0.0
        np.cumsum(matrix, axis=1, out=prefix_sums[:, 1:])
        rolling_means = (
            prefix_sums[:, window_bins_:] - prefix_sums[:, : n_loci - window_bins_ + 1]
        ) / float(window_bins_)
    else:
        mask_vec = np.asarray(valid_mask, dtype=bool)
        if mask_vec.shape != (n_loci,):
            raise ValueError("`valid_mask` must have length matching locus count")
        if not np.any(mask_vec):
            return np.zeros_like(matrix, dtype=np.float64)
        valid_f = mask_vec.astype(np.float64)
        prefix_sums = np.empty((matrix.shape[0], n_loci + 1), dtype=np.float64)
        prefix_sums[:, 0] = 0.0
        np.cumsum(matrix * valid_f[None, :], axis=1, out=prefix_sums[:, 1:])
        count_prefix = np.empty(n_loci + 1, dtype=np.float64)
        count_prefix[0] = 0.0
        np.cumsum(valid_f, out=count_prefix[1:])
        win_sum = prefix_sums[:, window_bins_:] - prefix_sums[:, : n_loci - window_bins_ + 1]
        win_cnt = count_prefix[window_bins_:] - count_prefix[: n_loci - window_bins_ + 1]
        global_mean = np.mean(matrix[:, mask_vec], axis=1, keepdims=True)
        rolling_means = np.where(
            win_cnt[None, :] >= 1.0,
            win_sum / np.maximum(win_cnt[None, :], 1.0),
            global_mean,
        )

    half_window = window_bins_ // 2
    baseline = np.empty_like(matrix, dtype=np.float64)
    baseline[:, half_window : n_loci - half_window] = rolling_means
    if half_window > 0:
        baseline[:, :half_window] = rolling_means[:, :1]
        baseline[:, n_loci - half_window :] = rolling_means[:, -1:]
    return baseline


def _score_centered_wls_matrix(
    centered_matrix: np.ndarray,
    lower_bound_z: float = 0.5,
    prior_df: float = 10.0,
    min_effect: float | None = None,
    valid_mask: np.ndarray | None = None,
) -> tuple[np.ndarray, Dict[str, np.ndarray | float]]:
    centered = np.asarray(centered_matrix, dtype=np.float64)
    if centered.ndim != 2:
        raise ValueError("`centered_matrix` must be two-dimensional")
    if centered.shape[0] == 0 or centered.shape[1] == 0:
        raise ValueError("`centered_matrix` must be non-empty")
    min_effect_val = float(0.0 if min_effect is None else max(min_effect, 0.0))

    # single-group (X = 1) quasi-REML + intensity-stratified + disjoint-pair GLS in Cython
    core = _gls.scoreCenteredGls(
        centered,
        validMaskVec=valid_mask,
        lowerBoundZ=float(lower_bound_z),
        priorDf=float(prior_df),
        minEffect=min_effect_val,
    )
    scores = np.asarray(core["scores"], dtype=np.float64)
    mean = np.asarray(core["mean"], dtype=np.float64)
    se = np.asarray(core["standard_error"], dtype=np.float64)
    prior_var = np.asarray(core["prior_variance"], dtype=np.float64)
    mod_var = np.asarray(core["moderated_variance"], dtype=np.float64)
    z_scores = np.asarray(core["z_scores"], dtype=np.float64)
    details: Dict[str, np.ndarray | float] = {
        "mean": mean,
        "prior_variance": prior_var,
        "moderated_variance": mod_var,
        "standard_error": se,
        "z_scores": z_scores,
        "min_effect": min_effect_val,
        "sample_scales": np.asarray(core["sample_scales"], dtype=np.float64),
        "sample_weights": np.asarray(core["sample_weights"], dtype=np.float64),
        "shrinkage_weights": np.asarray(core["shrinkage_weights"], dtype=np.float64),
        "dead_replicates": np.asarray(core["dead_replicates"], dtype=bool),
    }

    if (
        not np.all(np.isfinite(scores))
        or not np.all(np.isfinite(mean))
        or not np.all(np.isfinite(prior_var))
        or not np.all(np.isfinite(mod_var))
        or not np.all(np.isfinite(se))
        or not np.all(np.isfinite(z_scores))
    ):
        raise ValueError("GLS scoring produced non-finite values")
    return scores, details


def score_loci_wls(
    chrom_matrix: np.ndarray,
    interval_bp: int,
    lower_bound_z: float = 0.5,
    prior_df: float = 10.0,
    min_effect: float | None = None,
    valid_mask: np.ndarray | None = None,
    return_details: bool = False,
) -> np.ndarray | Tuple[np.ndarray, Dict[str, Any]]:
    r"""Score loci with single-group moderated GLS on baseline-corrected log2 signal."""
    matrix = np.asarray(chrom_matrix, dtype=np.float64)
    if matrix.ndim != 2:
        raise ValueError("`chrom_matrix` must be two-dimensional")
    if matrix.shape[0] == 0 or matrix.shape[1] == 0:
        raise ValueError("`chrom_matrix` must be non-empty")
    if np.any(~np.isfinite(matrix)):
        raise ValueError("`chrom_matrix` contains non-finite values")

    window_bins = _resolve_centering_window_bins(matrix.shape[1], interval_bp)
    matrix = np.log2(np.clip(matrix, 0.0, None) + 1.0)
    baselines = _savgol_order_zero_baseline(
        matrix,
        window_bins=window_bins,
        valid_mask=valid_mask,
    )
    centered = matrix - baselines
    del matrix
    del baselines
    scores, core_details = _score_centered_wls_matrix(
        centered,
        lower_bound_z=lower_bound_z,
        prior_df=prior_df,
        min_effect=min_effect,
        valid_mask=valid_mask,
    )
    if not return_details:
        return scores.astype(np.float64)

    details = {
        "input_scale": "log2p1",
        "centeringMethod": "savgolOrder0",
        "centeringWindowBP": int(_CENTERING_WINDOW_BP),
        "centeringWindowBins": int(window_bins),
        "mean": np.asarray(core_details["mean"], dtype=np.float64),
        "prior_variance": np.asarray(core_details["prior_variance"], dtype=np.float64),
        "moderated_variance": np.asarray(
            core_details["moderated_variance"], dtype=np.float64
        ),
        "standard_error": np.asarray(core_details["standard_error"], dtype=np.float64),
        "z_scores": np.asarray(core_details["z_scores"], dtype=np.float64),
        "min_effect": float(core_details["min_effect"]),
        "sample_scales": np.asarray(core_details["sample_scales"], dtype=np.float64),
        "sample_weights": np.asarray(core_details["sample_weights"], dtype=np.float64),
        "shrinkage_weights": np.asarray(
            core_details["shrinkage_weights"], dtype=np.float64
        ),
        "dead_replicates": np.asarray(core_details["dead_replicates"], dtype=bool),
        "centered_matrix": centered,
    }
    return scores.astype(np.float64), details


def _standardize_wls_z_scores(
    z_scores: np.ndarray,
) -> tuple[np.ndarray, float]:
    z_scores_ = np.asarray(z_scores, dtype=np.float64)
    if z_scores_.ndim != 1:
        raise ValueError("`z_scores` must be one-dimensional")
    finite = np.isfinite(z_scores_)
    if not np.any(finite):
        raise ValueError("`z_scores` must contain at least one finite value")
    z_scores_finite = z_scores_[finite]
    negative = z_scores_finite[z_scores_finite <= 0.0]
    null_scale = (
        _robust_scale(np.concatenate((negative, -negative)))
        if negative.size > 0
        else _robust_scale(z_scores_finite)
    )
    standardized = np.zeros_like(z_scores_, dtype=np.float64)
    # standardize by empirical null scale from negative residuals so exceedances are one-sided
    standardized[finite] = z_scores_[finite] / max(null_scale, 1.0e-6)
    return standardized, float(null_scale)


def candidate_mask_from_wls(
    z_scores: np.ndarray,
    tail_z: float = 2.0,
    min_signal: float = 0.0,
) -> np.ndarray:
    r"""Turn WLS z-scores into a one-sided exceedance mask.

    ROCCO first estimates a robust null width from the non-positive side,
    rescales the z-scores by that width, and then marks loci with
    :math:`\tilde z_j > z_0`.
    """
    z_scores_ = np.asarray(z_scores, dtype=np.float64)
    standardized, _ = _standardize_wls_z_scores(z_scores_)
    mask = standardized > float(tail_z)
    if min_signal > 0:
        mask &= z_scores_ > float(min_signal)
    return mask


def _halfSampleMode(sortedValues: np.ndarray) -> float:
    values = np.asarray(sortedValues, dtype=np.float64)
    size = int(values.size)
    if size == 0:
        raise ValueError("`sortedValues` must be non-empty")
    if size == 1:
        return float(values[0])
    if size == 2:
        return float(np.mean(values))
    if size == 3:
        leftWidth = float(values[1] - values[0])
        rightWidth = float(values[2] - values[1])
        if leftWidth <= rightWidth:
            return float(np.mean(values[:2]))
        return float(np.mean(values[1:]))

    window = int(np.ceil(size / 2.0))
    bestStart = 0
    bestWidth = float(values[window - 1] - values[0])
    for start in range(1, size - window + 1):
        width = float(values[start + window - 1] - values[start])
        if width < bestWidth:
            bestWidth = width
            bestStart = start
    return _halfSampleMode(values[bestStart : bestStart + window])


def _estimateStationaryNull(scoreTrack: np.ndarray) -> tuple[float, float]:
    scores = np.asarray(scoreTrack, dtype=np.float64)
    bulkCutoff = float(
        np.quantile(
            scores,
            0.60,
            method="interpolated_inverted_cdf",
        )
    )
    lowerBulk = scores[scores <= bulkCutoff]
    lowerBulk = np.sort(lowerBulk)
    nullCenter = _halfSampleMode(lowerBulk)
    bulkResiduals = lowerBulk - nullCenter
    bulkMAD = 1.4826 * float(
        np.median(np.abs(bulkResiduals - np.median(bulkResiduals)))
    )
    bulkIQR = float(stats.iqr(bulkResiduals, rng=(25, 75))) / 1.349
    bulkSD = float(np.std(bulkResiduals, ddof=1))
    centerScale = float(max(bulkMAD, bulkIQR, bulkSD, 1.0e-6))

    for _ in range(20):
        standardized = (scores - nullCenter) / (3.0 * centerScale)
        centerMask = np.abs(standardized) < 1.0
        if np.count_nonzero(centerMask) < 8:
            raise ValueError("Stationary null center requires eight central residuals")
        centerWeights = (1.0 - standardized[centerMask] ** 2) ** 2
        nextCenter = float(
            np.dot(centerWeights, scores[centerMask]) / np.sum(centerWeights)
        )
        if abs(nextCenter - nullCenter) <= 1.0e-10 * max(centerScale, 1.0):
            nullCenter = nextCenter
            break
        nullCenter = nextCenter

    lowerMagnitudes = nullCenter - scores[scores < nullCenter]
    if lowerMagnitudes.size < 8:
        raise ValueError("Stationary null estimation requires eight lower residuals")
    nullScale = float(np.median(lowerMagnitudes) / stats.norm.ppf(0.75))
    if nullScale <= _TINY:
        raise ValueError("Stationary lower-residual scale must be positive")
    return float(nullCenter), float(nullScale)


def estimateGaussianEmpiricalNull(
    scoreTrack: np.ndarray,
    *,
    maxFitLoci: int | None = 500_000,
) -> tuple[float, float, dict[str, Any]]:
    """Estimate central-bulk Gaussian empirical null location, scale, and null fraction.

    Used by auto-gamma scaling and Gaussian-FDR thresholding to fit a common
    empirical null around the lower mode of a score track, guarding against
    zero-wall tie collapse with a 75th-percentile lower-residual scale bound.
    """
    scoreVec = np.asarray(scoreTrack, dtype=np.float64)
    if scoreVec.ndim != 1 or scoreVec.size == 0:
        raise ValueError("`scoreTrack` must be a non-empty one-dimensional array")
    finiteVec = scoreVec[np.isfinite(scoreVec)]
    if finiteVec.size == 0:
        raise ValueError("`scoreTrack` must contain at least one finite value")

    if maxFitLoci is not None:
        if (
            isinstance(maxFitLoci, (bool, np.bool_))
            or not isinstance(maxFitLoci, (int, np.integer))
            or int(maxFitLoci) <= 0
        ):
            raise ValueError("`maxFitLoci` must be a positive integer")
        stride = max(1, int(finiteVec.size // max(int(maxFitLoci), 1024)))
        fitVec = np.ascontiguousarray(finiteVec[::stride], dtype=np.float64)
    else:
        fitVec = np.ascontiguousarray(finiteVec, dtype=np.float64)
    nFit = int(fitVec.size)

    try:
        nullCenter, nullScaleMed = _estimateStationaryNull(fitVec)
        lowerMaskVec = fitVec < nullCenter
        # exclude discrete left-boundary floor ties and detached far-left spikes from q75 scale
        minVal = float(np.min(fitVec))
        if float(np.mean(fitVec <= minVal + 1.0e-9)) >= 0.05:
            lowerMaskVec = lowerMaskVec & (fitVec > minVal + 1.0e-9)
        lowerMagVec = nullCenter - fitVec[lowerMaskVec]
        coreLowerVec = lowerMagVec[lowerMagVec <= 6.0 * max(nullScaleMed, 1.0e-6)]
        if coreLowerVec.size >= 8:
            lowerMagVec = coreLowerVec
        # guard against zero-wall ties collapsing median lower scale while staying outlier-resistant
        sig75 = (
            float(np.quantile(lowerMagVec, 0.75) / stats.norm.ppf(0.875))
            if lowerMagVec.size >= 8
            else float(nullScaleMed)
        )
        nullScale = float(max(nullScaleMed, sig75, _TINY))
    except ValueError:
        # fallback for constant or hard-floor tracks with fewer than eight lower residuals
        bulkCutoff = float(
            np.quantile(fitVec, 0.60, method="interpolated_inverted_cdf")
        )
        lowerBulkVec = np.sort(fitVec[fitVec <= bulkCutoff])
        nullCenter = (
            float(_halfSampleMode(lowerBulkVec))
            if lowerBulkVec.size > 0
            else float(np.median(fitVec))
        )
        lowerMagVec = nullCenter - fitVec[fitVec < nullCenter]
        if lowerMagVec.size > 0:
            nullScaleMed = float(
                max(np.median(lowerMagVec) / stats.norm.ppf(0.75), 1.0e-6)
            )
            sig75 = float(
                max(np.quantile(lowerMagVec, 0.75) / stats.norm.ppf(0.875), 1.0e-6)
            )
        else:
            nullScaleMed = 1.0e-6
            sig75 = 1.0e-6
        nullScale = float(max(nullScaleMed, sig75, 1.0e-6))

    pi0 = float(np.clip(2.0 * float(np.mean(fitVec <= nullCenter)), 0.25, 1.0))
    details: dict[str, Any] = {
        "nullCenter": float(nullCenter),
        "nullScale": float(nullScale),
        "nullScaleMedian": float(nullScaleMed),
        "nullScaleQ75": float(sig75),
        "pi0": float(pi0),
        "numFitLoci": int(nFit),
    }
    return float(nullCenter), float(nullScale), details


def estimateGaussianEmpiricalNullFdrThreshold(
    zScoresVec: np.ndarray,
    *,
    fdrAlpha: float = 0.05,
    minThresholdZ: float = 0.25,
    maxGridPoints: int = 512,
    maxFitLoci: int = 500_000,
) -> tuple[float, dict[str, Any]]:
    """Estimate a direct right-tail Z-score threshold via central-bulk Gaussian empirical null and Storey-BH FDR.

    Fits the null center and spread from the central bulk around the lower mode,
    computes the conservative null proportion pi0 and right-tail Gaussian FDP on a
    threshold grid, and returns the smallest threshold >= minThresholdZ meeting fdrAlpha.
    """
    zVec = np.asarray(zScoresVec, dtype=np.float64)
    if zVec.ndim != 1 or zVec.size == 0:
        raise ValueError("`zScoresVec` must be a non-empty one-dimensional array")
    finiteVec = zVec[np.isfinite(zVec)]
    if finiteVec.size < 64:
        raise ValueError("`zScoresVec` requires at least 64 finite values")
    alphaVal = float(fdrAlpha)
    if not np.isfinite(alphaVal) or not (0.0 < alphaVal < 1.0):
        raise ValueError("`fdrAlpha` must lie strictly between 0 and 1")
    minZVal = float(minThresholdZ)
    if not np.isfinite(minZVal):
        raise ValueError("`minThresholdZ` must be finite")

    stride = max(1, int(finiteVec.size // max(int(maxFitLoci), 1024)))
    fitVec = np.ascontiguousarray(finiteVec[::stride], dtype=np.float64)
    nFit = int(fitVec.size)

    nullCenter, nullScale, nullMeta = estimateGaussianEmpiricalNull(
        fitVec,
        maxFitLoci=None,
    )
    nullScaleMed = float(nullMeta["nullScaleMedian"])
    sig75 = float(nullMeta["nullScaleQ75"])
    pi0 = float(nullMeta["pi0"])

    sortedVec = np.sort(fitVec)
    hiVal = float(np.quantile(sortedVec, 0.9999))
    lowVal = float(max(minZVal, nullCenter + nullScale))
    minSupport = float(max(1.0e-4, 5.0 / float(nFit)))

    noCalls = False
    estTail = 0.0
    estFdp = 1.0
    if hiVal <= lowVal:
        thresholdZ = float(sortedVec[-1] + 1.0)
        noCalls = True
    else:
        gridVec = np.linspace(lowVal, hiVal, max(64, int(maxGridPoints)))
        obsTailVec = (float(nFit) - np.searchsorted(sortedVec, gridVec, side="right")) / float(nFit)
        nullTailVec = pi0 * stats.norm.sf((gridVec - nullCenter) / nullScale)
        fdpVec = np.where(
            obsTailVec > 0.0,
            nullTailVec / np.maximum(obsTailVec, 1.0e-12),
            1.0,
        )
        okIdxVec = np.flatnonzero((fdpVec <= alphaVal) & (obsTailVec >= minSupport))
        if okIdxVec.size == 0:
            thresholdZ = float(sortedVec[-1] + 1.0)
            noCalls = True
        else:
            bestIdx = int(okIdxVec[0])
            thresholdZ = float(gridVec[bestIdx])
            estTail = float(obsTailVec[bestIdx])
            estFdp = float(fdpVec[bestIdx])

    details: dict[str, Any] = {
        "thresholdMethod": "gauss_fdr",
        "nullCenter": float(nullCenter),
        "nullScale": float(nullScale),
        "nullScaleMedian": float(nullScaleMed),
        "nullScaleQ75": float(sig75),
        "pi0": float(pi0),
        "fdrAlpha": float(alphaVal),
        "minThresholdZ": float(minZVal),
        "thresholdZ": float(thresholdZ),
        "estimatedTailFraction": float(estTail),
        "estimatedFdp": float(estFdp),
        "noCalls": bool(noCalls),
        "numFitLoci": int(nFit),
    }
    return thresholdZ, details


def estimateDawidSkeneBudget(
    trackMatrix: np.ndarray,
    *,
    stepBP: int = 50,
    scaleBP: float = 3000.0,
    validMask: np.ndarray | None = None,
    applyLog2p1: bool = True,
    zThresholds: Sequence[float] = _DEFAULT_DAWID_SKENE_Z_THRESHOLDS,
    priorVariance: np.ndarray | None = None,
    sampleScales: np.ndarray | None = None,
    deadReplicates: np.ndarray | None = None,
    maxBudget: float = 0.50,
    minLogLikGain: float = 5.0e-4,
    minClassSeparation: float = 0.25,
    returnDetails: bool = False,
) -> float | tuple[float, dict[str, Any]]:
    """Estimate chromosome peak occupancy via variance-anchored Dawid-Skene Binomial EM.

    Used during per-chromosome track loading to calibrate the DP selection budget without
    retaining replicate matrices across chromosomes. Combines per-replicate GLS variance
    with shared genomic background variance from the lower bulk of the replicate-averaged
    detrended track to set amplitude thresholds med_a + z * sigma_a, then fits the two-class
    Binomial mixture P(K = k) = (1 - pi1) Binom(m, p0) + pi1 Binom(m, p1) over active replicates.
    """
    arrMat = np.asarray(trackMatrix)
    if arrMat.ndim != 2:
        raise ValueError("`trackMatrix` must be two-dimensional")
    m = int(arrMat.shape[0])
    n = int(arrMat.shape[1])
    if m < 3:
        raise ValueError("Dawid-Skene budget estimation requires at least 3 replicates")
    if n == 0:
        raise ValueError("`trackMatrix` must be non-empty")

    if isinstance(stepBP, (bool, np.bool_)) or not isinstance(stepBP, (int, np.integer)):
        raise ValueError("`stepBP` must be a positive integer")
    stepBPVal = int(stepBP)
    if stepBPVal <= 0:
        raise ValueError("`stepBP` must be a positive integer")

    if isinstance(scaleBP, (bool, np.bool_)) or not isinstance(
        scaleBP, (int, float, np.integer, np.floating)
    ):
        raise ValueError("`scaleBP` must be a positive finite number")
    scaleBPVal = float(scaleBP)
    if not np.isfinite(scaleBPVal) or scaleBPVal <= 0.0:
        raise ValueError("`scaleBP` must be a positive finite number")

    if not isinstance(applyLog2p1, (bool, np.bool_)):
        raise ValueError("`applyLog2p1` must be boolean")
    if not isinstance(returnDetails, (bool, np.bool_)):
        raise ValueError("`returnDetails` must be boolean")

    zVec = np.asarray(zThresholds, dtype=np.float64)
    if zVec.ndim != 1 or zVec.size == 0 or np.any(~np.isfinite(zVec)):
        raise ValueError("`zThresholds` must be a non-empty sequence of finite positive numbers")
    if np.any(zVec <= 0.0):
        raise ValueError("`zThresholds` entries must be strictly positive")
    zSortedVec = np.sort(zVec)
    nZ = int(zSortedVec.size)

    maxBudgetVal = float(maxBudget)
    if not np.isfinite(maxBudgetVal) or not (0.0 < maxBudgetVal <= 1.0):
        raise ValueError("`maxBudget` must lie in (0, 1]")
    minGainVal = float(minLogLikGain)
    if not np.isfinite(minGainVal) or minGainVal < 0.0:
        raise ValueError("`minLogLikGain` must be finite and non-negative")
    minSepVal = float(minClassSeparation)
    if not np.isfinite(minSepVal) or not (0.0 <= minSepVal < 1.0):
        raise ValueError("`minClassSeparation` must lie in [0, 1)")

    maskArg: np.ndarray | None = None
    if validMask is not None:
        maskArg = np.asarray(validMask, dtype=bool)
        if maskArg.shape != (n,):
            raise ValueError("`validMask` must have length matching locus count")

    deadMaskVec: np.ndarray | None = None
    if deadReplicates is not None:
        deadMaskVec = np.asarray(deadReplicates, dtype=bool)
        if deadMaskVec.shape != (m,):
            raise ValueError("`deadReplicates` must have length matching replicate count")
        liveIdxVec = np.flatnonzero(~deadMaskVec).astype(np.int64, copy=False)
        activeIdxVec = liveIdxVec if liveIdxVec.size >= 3 else np.arange(m, dtype=np.int64)
    else:
        activeIdxVec = np.arange(m, dtype=np.int64)
    mAct = int(activeIdxVec.size)

    if sampleScales is not None:
        scaleFullVec = np.asarray(sampleScales, dtype=np.float64)
        if scaleFullVec.shape != (m,):
            raise ValueError("`sampleScales` must have length matching replicate count")
        if np.any(np.isnan(scaleFullVec)) or np.any(scaleFullVec <= 0.0):
            raise ValueError("`sampleScales` must be positive")
        if deadMaskVec is None:
            if not np.all(np.isfinite(scaleFullVec)):
                raise ValueError("`sampleScales` must be finite and positive")
            scalesActVec = np.maximum(scaleFullVec[activeIdxVec], 0.05)
        else:
            # dead replicates carry infinite GLS scales while live replicates must stay finite and positive
            liveScalesVec = scaleFullVec[~deadMaskVec]
            if liveScalesVec.size > 0 and not np.all(np.isfinite(liveScalesVec)):
                raise ValueError("`sampleScales` must be finite and positive on active replicates")
            rawActScalesVec = scaleFullVec[activeIdxVec]
            safeActScalesVec = np.where(np.isfinite(rawActScalesVec), rawActScalesVec, 1.0)
            scalesActVec = np.maximum(safeActScalesVec, 0.05)
    else:
        scalesActVec = np.ones(mAct, dtype=np.float64)

    priorVarVec: np.ndarray | None = None
    if priorVariance is not None:
        priorVarVec = np.asarray(priorVariance, dtype=np.float64)
        if priorVarVec.shape != (n,):
            raise ValueError("`priorVariance` must have length matching locus count")
        pvCheckVec = priorVarVec if maskArg is None else priorVarVec[maskArg]
        if pvCheckVec.size > 0 and (np.any(~np.isfinite(pvCheckVec)) or np.any(pvCheckVec < 0.0)):
            raise ValueError("`priorVariance` must be finite and non-negative on valid loci")

    nullSummary = _budget.summarizeDawidSkeneNullC(
        arrMat,
        maskArg,
        activeIdxVec,
        stepBPVal,
        scaleBPVal,
        1 if bool(applyLog2p1) else 0,
    )
    nValid = int(nullSummary["numValidLoci"])
    smoothBins = int(nullSummary["smoothBins"])
    logDivisor = float(nullSummary["logDivisor"])

    if nValid < 16:
        if not bool(returnDetails):
            return 0.0
        zeroList = [0.0] * nZ
        return 0.0, {
            "budgetMethod": "dawid_skene_binomial",
            "budgetFraction": 0.0,
            "validFraction": float(nValid / n),
            "numLoci": int(n),
            "numValidLoci": int(nValid),
            "numReplicates": int(m),
            "numActiveReplicates": int(mAct),
            "stepBP": int(stepBPVal),
            "scaleBP": float(scaleBPVal),
            "smoothBins": int(smoothBins),
            "applyLog2p1": bool(applyLog2p1),
            "logDivisor": float(logDivisor),
            "zThresholds": tuple(float(z) for z in zSortedVec),
            "thresholdBudgets": zeroList,
            "thresholdPi1": list(zeroList),
            "thresholdP0": list(zeroList),
            "thresholdP1": list(zeroList),
            "thresholdLogLikGain": list(zeroList),
            "sharedBackgroundSd": 0.0,
            "replicateNullSds": [0.0] * mAct,
        }

    stride = int(nullSummary["stride"])
    meanSmSubVec = np.asarray(nullSummary["meanSmSubVec"], dtype=np.float64)
    empCrossVarSubVec = np.asarray(nullSummary["empCrossVarSubVec"], dtype=np.float64)
    medsVec = np.asarray(nullSummary["medsVec"], dtype=np.float64)
    sLowVec = np.asarray(nullSummary["sLowVec"], dtype=np.float64)
    sTrimVec = np.asarray(nullSummary["sTrimVec"], dtype=np.float64)
    sSparseVec = np.asarray(nullSummary["sSparseVec"], dtype=np.float64)

    # anchor per-replicate exceedance bars to GLS variance plus shared genomic background variance
    _, bulkSig, _ = estimateGaussianEmpiricalNull(meanSmSubVec, maxFitLoci=None)
    q75Mean = float(np.quantile(meanSmSubVec, 0.75))
    lowMeanVec = meanSmSubVec[meanSmSubVec <= q75Mean]
    lowSdMean = float(np.std(lowMeanVec)) * 1.40 if lowMeanVec.size > 16 else float(bulkSig)
    bgSigAvg = float(max(float(bulkSig), lowSdMean, 1.0e-4))

    bgMaskSubVec = meanSmSubVec <= float(np.quantile(meanSmSubVec, 0.70))
    if priorVarVec is not None and logDivisor == 1.0:
        pvValidVec = priorVarVec if maskArg is None else priorVarVec[maskArg]
        pvSubVec = pvValidVec[::stride]
        medPriorVar = (
            float(np.median(pvSubVec[bgMaskSubVec]))
            if np.any(bgMaskSubVec)
            else float(np.median(pvSubVec))
        )
        smFactor = (
            1.0 / float(np.sqrt(float(smoothBins)))
            if (smoothBins > 1 and nValid > 100)
            else 1.0
        )
        repVarGlsVec = scalesActVec * medPriorVar * smFactor
    else:
        # standalone or rescaled tracks measure smoothed replicate variance directly from pass 1
        medPriorVar = (
            float(np.median(empCrossVarSubVec[bgMaskSubVec]))
            if np.any(bgMaskSubVec)
            else float(np.median(empCrossVarSubVec))
        )
        repVarGlsVec = scalesActVec * medPriorVar

    avgRepVarGls = float(np.mean(repVarGlsVec)) / float(mAct)
    tauBgSq = float(max(0.0, bgSigAvg * bgSigAvg - avgRepVarGls))
    glsTotSdVec = np.sqrt(repVarGlsVec + tauBgSq)
    sigOutVec = np.maximum.reduce(
        [glsTotSdVec, sLowVec, sTrimVec, sSparseVec, np.full(mAct, 1.0e-3, dtype=np.float64)]
    )
    threshMat = medsVec[None, :] + zSortedVec[:, None] * sigOutVec[None, :]

    core = _budget.fitDawidSkeneThresholdsC(
        arrMat,
        maskArg,
        activeIdxVec,
        threshMat,
        stepBPVal,
        scaleBPVal,
        1 if bool(applyLog2p1) else 0,
        logDivisor=logDivisor,
        maxBudget=maxBudgetVal,
        minLogLikGain=minGainVal,
        minClassSeparation=minSepVal,
    )
    budgetFraction = float(core["budgetFraction"])
    if not bool(returnDetails):
        return budgetFraction

    details: dict[str, Any] = {
        "budgetMethod": "dawid_skene_binomial",
        "budgetFraction": budgetFraction,
        "validFraction": float(core["validFraction"]),
        "numLoci": int(core["numLoci"]),
        "numValidLoci": int(core["numValidLoci"]),
        "numReplicates": int(core["numReplicates"]),
        "numActiveReplicates": int(core["numActiveReplicates"]),
        "stepBP": int(stepBPVal),
        "scaleBP": float(scaleBPVal),
        "smoothBins": int(core["smoothBins"]),
        "applyLog2p1": bool(applyLog2p1),
        "logDivisor": float(logDivisor),
        "zThresholds": tuple(float(z) for z in zSortedVec),
        "thresholdBudgets": list(core["thresholdBudgets"]),
        "thresholdPi1": list(core["thresholdPi1"]),
        "thresholdP0": list(core["thresholdP0"]),
        "thresholdP1": list(core["thresholdP1"]),
        "thresholdLogLikGain": list(core["thresholdLogLikGain"]),
        "sharedBackgroundSd": float(np.sqrt(tauBgSq)),
        "replicateNullSds": [float(s) for s in sigOutVec],
    }
    return budgetFraction, details
