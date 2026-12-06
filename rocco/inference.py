r"""
ROCCO: Inference
==================================================================================

Functions for scoring loci and estimating chromosome-specific peak budgets.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
import logging
import math
from typing import Any, Dict, Tuple

import numpy as np
from scipy import stats

from . import _budget, _chain_dp, _gls

logger = logging.getLogger(__name__)
_CENTERING_WINDOW_BP = 500_000
_TINY = float(np.finfo(np.float64).tiny)
_DEFAULT_DAWID_SKENE_Z_THRESHOLDS: tuple[float, ...] = (1.75, 2.25, 2.75)
_DEFAULT_MIN_BUDGET: float = 0.0025
_DEFAULT_MAX_BUDGET: float = 0.25
_DEFAULT_SPATIAL_BLOCKS: int = 8
_DEFAULT_EB_PRIOR_DF: float = 1.0
_DEFAULT_BUDGET_SUBSAMPLE: int = 200_000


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


def _rolling_median_baseline(
    values: np.ndarray,
    window_bins: int,
    valid_mask: np.ndarray | None = None,
) -> np.ndarray:
    """Compute a masked sliding-window median baseline via the C dual-heap filter."""
    return np.asarray(
        _chain_dp.rolling_median_baseline(
            values,
            int(window_bins),
            valid_mask=valid_mask,
        ),
        dtype=np.float64,
    )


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
    baselines = _rolling_median_baseline(
        matrix,
        window_bins=window_bins,
        valid_mask=valid_mask,
    )
    matrix -= baselines
    del baselines
    centered = matrix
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
        "centeringMethod": "rollingMedian",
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

    Used by auto-gamma scaling and Dawid-Skene background calibration to fit a common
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


def _validateDawidSkeneInputs(
    trackMatrix: np.ndarray,
    *,
    stepBP: int,
    scaleBP: float,
    validMask: np.ndarray | None,
    applyLog2p1: bool,
    zThresholds: Sequence[float],
    priorVariance: np.ndarray | None,
    sampleScales: np.ndarray | None,
    deadReplicates: np.ndarray | None,
    minBudget: float,
    maxBudget: float,
    minLogLikGain: float,
    minClassSeparation: float,
) -> dict[str, Any]:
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

    zVec = np.asarray(zThresholds, dtype=np.float64)
    if zVec.ndim != 1 or zVec.size == 0 or np.any(~np.isfinite(zVec)):
        raise ValueError("`zThresholds` must be a non-empty sequence of finite positive numbers")
    if np.any(zVec <= 0.0):
        raise ValueError("`zThresholds` entries must be strictly positive")
    zSortedVec = np.sort(zVec)

    minBudgetVal = float(minBudget)
    if not np.isfinite(minBudgetVal) or not (0.0 <= minBudgetVal <= 1.0):
        raise ValueError("`minBudget` must lie in [0, 1]")
    maxBudgetVal = float(maxBudget)
    if not np.isfinite(maxBudgetVal) or not (0.0 < maxBudgetVal <= 1.0):
        raise ValueError("`maxBudget` must lie in (0, 1]")
    if minBudgetVal > maxBudgetVal:
        raise ValueError("`minBudget` must not exceed `maxBudget`")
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

    return {
        "arrMat": arrMat,
        "m": m,
        "n": n,
        "mAct": mAct,
        "stepBPVal": stepBPVal,
        "scaleBPVal": scaleBPVal,
        "applyLog2p1": bool(applyLog2p1),
        "zSortedVec": zSortedVec,
        "minBudgetVal": minBudgetVal,
        "maxBudgetVal": maxBudgetVal,
        "minGainVal": minGainVal,
        "minSepVal": minSepVal,
        "maskArg": maskArg,
        "activeIdxVec": activeIdxVec,
        "scalesActVec": scalesActVec,
        "priorVarVec": priorVarVec,
    }


def _calibrateNullScalesFromSummary(
    meanSmSubVec: np.ndarray,
    empCrossVarSubVec: np.ndarray,
    pvSubVec: np.ndarray | None,
    scalesActVec: np.ndarray,
    sLowVec: np.ndarray,
    sTrimVec: np.ndarray,
    sSparseVec: np.ndarray,
    *,
    smoothBins: int,
    nValid: int,
    logDivisor: float,
) -> tuple[np.ndarray, float]:
    mAct = int(scalesActVec.size)
    # anchor per-replicate exceedance bars to GLS variance plus shared genomic background variance
    _, bulkSig, _ = estimateGaussianEmpiricalNull(meanSmSubVec, maxFitLoci=None)
    q75Mean = float(np.quantile(meanSmSubVec, 0.75))
    lowMeanVec = meanSmSubVec[meanSmSubVec <= q75Mean]
    lowSdMean = float(np.std(lowMeanVec)) * 1.40 if lowMeanVec.size > 16 else float(bulkSig)
    bgSigAvg = float(max(float(bulkSig), lowSdMean, 1.0e-4))

    bgMaskSubVec = meanSmSubVec <= float(np.quantile(meanSmSubVec, 0.70))
    if pvSubVec is not None and logDivisor == 1.0:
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
    return sigOutVec, float(np.sqrt(tauBgSq))


_PRIOR_SINH_GRID_VEC = np.sinh(np.linspace(-10.0, 10.0, 225, dtype=np.float64))
_LIK_GAUSS_GRID_VEC = np.linspace(-8.5, 8.5, 129, dtype=np.float64)


def _fitHeavyTailPriorScale(
    dVec: np.ndarray,
    seVec: np.ndarray,
    *,
    priorDf: float = _DEFAULT_EB_PRIOR_DF,
) -> float:
    if dVec.size < 2:
        return 0.0
    dArrVec = np.asarray(dVec, dtype=np.float64)
    seSafeVec = np.maximum(np.asarray(seVec, dtype=np.float64), 1.0e-4)
    madScale = max(1.4826 * float(np.median(np.abs(dArrVec))), 1.0e-3)
    tauHi = max(madScale * 5.0, float(np.max(np.abs(dArrVec))) * 2.0, 0.5)
    tauGridVec = np.geomspace(max(madScale * 0.02, 1.0e-4), tauHi, 60)

    # union of prior-scaled sinh grid around 0 and Gaussian grid around d resolves both modes across all tau/se ratios
    likGridMat = dArrVec[:, None] + seSafeVec[:, None] * _LIK_GAUSS_GRID_VEC[None, :]
    logNormConstVec = -0.5 * np.log(2.0 * math.pi * (seSafeVec ** 2))
    logTBase = (
        math.lgamma(0.5 * (priorDf + 1.0))
        - math.lgamma(0.5 * priorDf)
        - 0.5 * math.log(priorDf * math.pi)
    )
    halfNuPlus1 = 0.5 * (priorDf + 1.0)
    invPriorDf = 1.0 / priorDf

    bestTau = madScale
    bestLogLik = -np.inf
    for tau in tauGridVec:
        tauVal = float(tau)
        priorGridMat = np.broadcast_to(
            tauVal * _PRIOR_SINH_GRID_VEC[None, :],
            (dArrVec.size, _PRIOR_SINH_GRID_VEC.size),
        )
        gridMat = np.sort(np.concatenate([priorGridMat, likGridMat], axis=1), axis=1)
        logNMat = (
            logNormConstVec[:, None]
            - 0.5 * ((dArrVec[:, None] - gridMat) / seSafeVec[:, None]) ** 2
        )
        scaledMat = gridMat / tauVal
        logTMat = (logTBase - math.log(tauVal)) - halfNuPlus1 * np.log1p(
            (scaledMat * scaledMat) * invPriorDf
        )
        logIntMat = logNMat + logTMat
        maxVec = np.max(logIntMat, axis=1)
        fMat = np.exp(logIntMat - maxVec[:, None])
        dxMat = np.diff(gridMat, axis=1)
        intVec = np.sum(0.5 * (fMat[:, :-1] + fMat[:, 1:]) * dxMat, axis=1)
        ll = float(np.sum(maxVec + np.log(np.maximum(intVec, 1.0e-300))))
        if ll > bestLogLik:
            bestLogLik = ll
            bestTau = tauVal
    return float(bestTau)


def _studentTPriorPosteriorMean(
    dVal: float,
    seVal: float,
    tau: float,
    *,
    priorDf: float = _DEFAULT_EB_PRIOR_DF,
) -> float:
    if tau <= 1.0e-12:
        return 0.0
    if seVal <= 1.0e-12:
        return float(dVal)
    gridVec = np.sort(
        np.concatenate([tau * _PRIOR_SINH_GRID_VEC, dVal + seVal * _LIK_GAUSS_GRID_VEC])
    )
    logLikVec = -0.5 * ((dVal - gridVec) / seVal) ** 2
    scaledVec = gridVec / tau
    logPriorVec = -0.5 * (priorDf + 1.0) * np.log1p((scaledVec * scaledVec) / priorDf)
    logPostVec = logLikVec + logPriorVec
    logPostVec -= float(np.max(logPostVec))
    fVec = np.exp(logPostVec)
    dxVec = np.diff(gridVec)
    den = float(np.sum(0.5 * (fVec[:-1] + fVec[1:]) * dxVec))
    if den <= 0.0:
        return 0.0
    num = float(np.sum(0.5 * (fVec[:-1] * gridVec[:-1] + fVec[1:] * gridVec[1:]) * dxVec))
    return float(num / den)


def summarizeChromosomeNullScale(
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
    minBudget: float = _DEFAULT_MIN_BUDGET,
    maxBudget: float = _DEFAULT_MAX_BUDGET,
    minLogLikGain: float = 5.0e-4,
    minClassSeparation: float = 0.25,
    nSpatialBlocks: int = _DEFAULT_SPATIAL_BLOCKS,
    maxSubsample: int = _DEFAULT_BUDGET_SUBSAMPLE,
) -> dict[str, Any]:
    """Run pass 1 of Dawid-Skene budget estimation."""
    cfg = _validateDawidSkeneInputs(
        trackMatrix,
        stepBP=stepBP,
        scaleBP=scaleBP,
        validMask=validMask,
        applyLog2p1=applyLog2p1,
        zThresholds=zThresholds,
        priorVariance=priorVariance,
        sampleScales=sampleScales,
        deadReplicates=deadReplicates,
        minBudget=minBudget,
        maxBudget=maxBudget,
        minLogLikGain=minLogLikGain,
        minClassSeparation=minClassSeparation,
    )
    if isinstance(nSpatialBlocks, (bool, np.bool_)) or not isinstance(
        nSpatialBlocks, (int, np.integer)
    ):
        raise ValueError("`nSpatialBlocks` must be an integer >= 2")
    nBlocks = int(nSpatialBlocks)
    if nBlocks < 2:
        raise ValueError("`nSpatialBlocks` must be at least 2")
    if isinstance(maxSubsample, (bool, np.bool_)) or not isinstance(
        maxSubsample, (int, np.integer)
    ):
        raise ValueError("`maxSubsample` must be an integer >= 1024")
    maxSubVal = int(maxSubsample)
    if maxSubVal < 1024:
        raise ValueError("`maxSubsample` must be at least 1024")

    nullSummary = _budget.summarizeDawidSkeneNullC(
        cfg["arrMat"],
        cfg["maskArg"],
        cfg["activeIdxVec"],
        cfg["stepBPVal"],
        cfg["scaleBPVal"],
        1 if cfg["applyLog2p1"] else 0,
        maxSubsample=maxSubVal,
        nSpatialBlocks=nBlocks,
        returnSubsampled=1,
    )
    nValid = int(nullSummary["numValidLoci"])
    smoothBins = int(nullSummary["smoothBins"])
    logDivisor = float(nullSummary["logDivisor"])
    hasVariation = int(nullSummary["hasVariation"])
    mAct = int(cfg["mAct"])

    baseOut: dict[str, Any] = {
        "numLoci": int(cfg["n"]),
        "numValidLoci": int(nValid),
        "numReplicates": int(cfg["m"]),
        "numActiveReplicates": int(mAct),
        "activeIdxVec": cfg["activeIdxVec"],
        "stepBP": int(cfg["stepBPVal"]),
        "scaleBP": float(cfg["scaleBPVal"]),
        "smoothBins": int(smoothBins),
        "applyLog2p1": bool(cfg["applyLog2p1"]),
        "logDivisor": float(logDivisor),
        "hasVariation": int(hasVariation),
        "zThresholds": cfg["zSortedVec"],
        "minBudget": float(cfg["minBudgetVal"]),
        "maxBudget": float(cfg["maxBudgetVal"]),
        "minLogLikGain": float(cfg["minGainVal"]),
        "minClassSeparation": float(cfg["minSepVal"]),
        "smoothedSubMat": np.asarray(nullSummary["smoothedSubMat"], dtype=np.float32),
    }

    if nValid < 16:
        zerosVec = np.zeros(mAct, dtype=np.float64)
        baseOut.update(
            {
                "medsVec": zerosVec,
                "sigOutVec": zerosVec,
                "spatialSeVec": zerosVec,
                "sharedBackgroundSd": 0.0,
            }
        )
        return baseOut

    stride = int(nullSummary["stride"])
    meanSmSubVec = np.asarray(nullSummary["meanSmSubVec"], dtype=np.float64)
    empCrossVarSubVec = np.asarray(nullSummary["empCrossVarSubVec"], dtype=np.float64)
    medsVec = np.asarray(nullSummary["medsVec"], dtype=np.float64)
    sLowVec = np.asarray(nullSummary["sLowVec"], dtype=np.float64)
    sTrimVec = np.asarray(nullSummary["sTrimVec"], dtype=np.float64)
    sSparseVec = np.asarray(nullSummary["sSparseVec"], dtype=np.float64)

    priorVarVec = cfg["priorVarVec"]
    pvSubVec: np.ndarray | None = None
    if priorVarVec is not None and logDivisor == 1.0:
        pvValidVec = priorVarVec if cfg["maskArg"] is None else priorVarVec[cfg["maskArg"]]
        pvSubVec = pvValidVec[::stride]

    sigOutVec, sharedBgSd = _calibrateNullScalesFromSummary(
        meanSmSubVec,
        empCrossVarSubVec,
        pvSubVec,
        cfg["scalesActVec"],
        sLowVec,
        sTrimVec,
        sSparseVec,
        smoothBins=smoothBins,
        nValid=nValid,
        logDivisor=logDivisor,
    )

    # assemble per-block null SDs
    blockSubEdgesVec = np.asarray(nullSummary["blockSubEdgesVec"], dtype=np.int64)
    blockSLowMat = np.asarray(nullSummary["blockSLowMat"], dtype=np.float64)
    blockSTrimMat = np.asarray(nullSummary["blockSTrimMat"], dtype=np.float64)
    blockSSparseMat = np.asarray(nullSummary["blockSSparseMat"], dtype=np.float64)
    blockLogList = []
    for b in range(nBlocks):
        bValidLen = ((b + 1) * nValid // nBlocks) - (b * nValid // nBlocks)
        bSubStart = int(blockSubEdgesVec[b])
        bSubEnd = int(blockSubEdgesVec[b + 1])
        if bValidLen < 64 or (bSubEnd - bSubStart) < 32:
            continue
        bPvSubVec = pvSubVec[bSubStart:bSubEnd] if pvSubVec is not None else None
        bSigVec, _ = _calibrateNullScalesFromSummary(
            meanSmSubVec[bSubStart:bSubEnd],
            empCrossVarSubVec[bSubStart:bSubEnd],
            bPvSubVec,
            cfg["scalesActVec"],
            blockSLowMat[b],
            blockSTrimMat[b],
            blockSSparseMat[b],
            smoothBins=smoothBins,
            nValid=bValidLen,
            logDivisor=logDivisor,
        )
        if np.all(bSigVec > 0.0):
            blockLogList.append(np.log(np.maximum(bSigVec, 1.0e-6)))

    if len(blockLogList) >= 2:
        blockLogMat = np.vstack(blockLogList)
        spatialSeVec = np.std(blockLogMat, axis=0, ddof=1) / math.sqrt(float(blockLogMat.shape[0]))
    else:
        spatialSeVec = np.full(mAct, 0.15, dtype=np.float64)

    baseOut.update(
        {
            "medsVec": medsVec,
            "sigOutVec": sigOutVec,
            "spatialSeVec": spatialSeVec,
            "sharedBackgroundSd": float(sharedBgSd),
        }
    )
    return baseOut


def moderateChromosomeNullScales(
    chromSummaries: Mapping[str, Mapping[str, Any]],
    *,
    priorDf: float = _DEFAULT_EB_PRIOR_DF,
) -> dict[str, Any]:
    r"""Moderate per-chromosome log null SDs toward a genome-wide replicate baseline.

    For each active chromosome :math:`c`, let :math:`\bar{d}_c` be its mean log-scale
    deviation from the genome-wide per-replicate median and fit the hierarchical model:

    .. math::

       \bar{d}_c \mid \delta_c \sim \mathcal{N}(\delta_c, s_c^2), \qquad
       \delta_c \sim t_\nu(0, \tau^2),

    where :math:`\nu = \text{priorDf}` (default Cauchy, :math:`\nu = 1`),
    :math:`\tau` is estimated by marginal maximum likelihood, and

    .. math::

       s_c = \sqrt{\mathrm{SE}_{\mathrm{sp}, c}^2 + \mathrm{SE}_{\mathrm{rep}, c}^2}

    combines the spatial block SE and replicate-disagreement SE. Moderated null scales
    apply the shift :math:`\hat{\delta}_c = \mathbb{E}[\delta_c \mid \bar{d}_c]` to the
    genome-wide log replicate baseline.
    """
    if isinstance(priorDf, (bool, np.bool_)) or not isinstance(
        priorDf, (int, float, np.integer, np.floating)
    ):
        raise ValueError("`priorDf` must be a positive finite number")
    priorDfVal = float(priorDf)
    if not np.isfinite(priorDfVal) or priorDfVal <= 0.0:
        raise ValueError("`priorDf` must be a positive finite number")

    chromKeys = list(chromSummaries.keys())
    nC = len(chromKeys)
    if nC == 0:
        return {"tauPrior": 0.0, "moderationApplied": False, "perChrom": {}}

    mFull = max(int(chromSummaries[c]["numReplicates"]) for c in chromKeys)
    logSigMat = np.full((nC, mFull), np.nan, dtype=np.float64)
    spSeMat = np.full((nC, mFull), np.nan, dtype=np.float64)
    activeChromMaskVec = np.zeros(nC, dtype=bool)

    for idx, c in enumerate(chromKeys):
        st = chromSummaries[c]
        if int(st["numValidLoci"]) < 16 or int(st["hasVariation"]) == 0:
            continue
        actIdxVec = np.asarray(st["activeIdxVec"], dtype=np.int64)
        sigVec = np.asarray(st["sigOutVec"], dtype=np.float64)
        spVec = np.asarray(st["spatialSeVec"], dtype=np.float64)
        if actIdxVec.size < 3 or np.any(sigVec <= 0.0):
            continue
        logSigMat[idx, actIdxVec] = np.log(sigVec)
        spSeMat[idx, actIdxVec] = spVec
        activeChromMaskVec[idx] = True

    activeChromIdxVec = np.flatnonzero(activeChromMaskVec)
    if activeChromIdxVec.size < 2:
        return {
            "tauPrior": 0.0,
            "moderationApplied": False,
            "perChrom": {
                c: {
                    "sigModeratedVec": np.asarray(chromSummaries[c]["sigOutVec"], dtype=np.float64),
                    "dBar": 0.0,
                    "repSE": 0.0,
                    "spSE": 0.0,
                    "combSE": 0.0,
                    "dHat": 0.0,
                }
                for c in chromKeys
            },
        }

    # coordinate-wise robust median tolerates dead replicates on individual or all chromosomes
    activeLogMat = logSigMat[activeChromIdxVec, :]
    hasObsColVec = np.any(np.isfinite(activeLogMat), axis=0)
    gwLogSigVec = np.full(mFull, np.nan, dtype=np.float64)
    if np.any(hasObsColVec):
        gwLogSigVec[hasObsColVec] = np.nanmedian(activeLogMat[:, hasObsColVec], axis=0)
    dMat = logSigMat - gwLogSigVec[None, :]

    dBarVec = np.zeros(nC, dtype=np.float64)
    repSeVec = np.zeros(nC, dtype=np.float64)
    spSeChromVec = np.zeros(nC, dtype=np.float64)
    combSeVec = np.zeros(nC, dtype=np.float64)

    for idx in activeChromIdxVec:
        rowDVec = dMat[idx, :]
        finMaskVec = np.isfinite(rowDVec)
        nFin = int(np.count_nonzero(finMaskVec))
        dFinVec = rowDVec[finMaskVec]
        spFinVec = spSeMat[idx, finMaskVec]
        dBarVec[idx] = float(np.mean(dFinVec))
        repSeVec[idx] = (
            float(np.std(dFinVec, ddof=1) / math.sqrt(float(nFin)))
            if nFin >= 2
            else 0.15
        )
        spSeChromVec[idx] = float(np.sqrt(np.mean(spFinVec ** 2)))
        combSeVec[idx] = float(math.hypot(spSeChromVec[idx], repSeVec[idx]))

    tauPrior = _fitHeavyTailPriorScale(
        dBarVec[activeChromIdxVec],
        np.maximum(combSeVec[activeChromIdxVec], 1.0e-4),
        priorDf=priorDfVal,
    )

    perChromOut: dict[str, dict[str, Any]] = {}
    for idx, c in enumerate(chromKeys):
        st = chromSummaries[c]
        rawSigVec = np.asarray(st["sigOutVec"], dtype=np.float64)
        if not activeChromMaskVec[idx]:
            perChromOut[c] = {
                "sigModeratedVec": rawSigVec,
                "dBar": 0.0,
                "repSE": 0.0,
                "spSE": 0.0,
                "combSE": 0.0,
                "dHat": 0.0,
            }
            continue
        actIdxVec = np.asarray(st["activeIdxVec"], dtype=np.int64)
        dHat = _studentTPriorPosteriorMean(
            float(dBarVec[idx]),
            max(float(combSeVec[idx]), 1.0e-4),
            tauPrior,
            priorDf=priorDfVal,
        )
        rawLogVec = np.log(np.maximum(rawSigVec, 1.0e-6))
        gwActVec = gwLogSigVec[actIdxVec]
        baseVec = np.where(np.isfinite(gwActVec), gwActVec, rawLogVec)
        sigModeratedVec = np.maximum(np.exp(baseVec + dHat), 1.0e-3)
        perChromOut[c] = {
            "sigModeratedVec": sigModeratedVec,
            "dBar": float(dBarVec[idx]),
            "repSE": float(repSeVec[idx]),
            "spSE": float(spSeChromVec[idx]),
            "combSE": float(combSeVec[idx]),
            "dHat": float(dHat),
        }

    return {
        "tauPrior": float(tauPrior),
        "moderationApplied": True,
        "perChrom": perChromOut,
    }


def finalizeChromosomeBudgets(
    chromSummaries: Mapping[str, Mapping[str, Any]],
    *,
    priorDf: float = _DEFAULT_EB_PRIOR_DF,
) -> dict[str, dict[str, Any]]:
    """Finalize per-chromosome Dawid-Skene budgets from pass-1 summaries with Cauchy EB null scales.

    Moderates chromosome null SDs across active chromosomes via `moderateChromosomeNullScales`
    and runs pass-2 Binomial EM directly on each chromosome's cached subsampled detrended matrix.
    """
    ebFit = moderateChromosomeNullScales(chromSummaries, priorDf=priorDf)
    tauPrior = float(ebFit["tauPrior"])
    moderationApplied = bool(ebFit["moderationApplied"])
    outByChrom: dict[str, dict[str, Any]] = {}

    for chrom, st in chromSummaries.items():
        zSortedVec = np.asarray(st["zThresholds"], dtype=np.float64)
        nZ = int(zSortedVec.size)
        nLoci = int(st["numLoci"])
        nValid = int(st["numValidLoci"])
        ebC = ebFit["perChrom"][chrom]
        sigModVec = np.asarray(ebC["sigModeratedVec"], dtype=np.float64)
        rawSigVec = np.asarray(st["sigOutVec"], dtype=np.float64)

        if nValid < 16:
            zeroList = [0.0] * nZ
            outByChrom[chrom] = {
                "budgetMethod": "dawid_skene_binomial",
                "budgetFraction": 0.0,
                "validFraction": float(nValid / nLoci) if nLoci > 0 else 0.0,
                "numLoci": nLoci,
                "numValidLoci": nValid,
                "numReplicates": int(st["numReplicates"]),
                "numActiveReplicates": int(st["numActiveReplicates"]),
                "stepBP": int(st["stepBP"]),
                "scaleBP": float(st["scaleBP"]),
                "smoothBins": int(st["smoothBins"]),
                "applyLog2p1": bool(st["applyLog2p1"]),
                "logDivisor": float(st["logDivisor"]),
                "zThresholds": tuple(float(z) for z in zSortedVec),
                "thresholdBudgets": zeroList,
                "thresholdPi1": list(zeroList),
                "thresholdP0": list(zeroList),
                "thresholdP1": list(zeroList),
                "thresholdLogLikGain": list(zeroList),
                "sharedBackgroundSd": 0.0,
                "replicateNullSds": [0.0] * int(st["numActiveReplicates"]),
                "rawReplicateNullSds": [0.0] * int(st["numActiveReplicates"]),
                "ebModerationApplied": moderationApplied,
                "ebNullScaleTau": tauPrior,
                "ebLogNullShiftRaw": 0.0,
                "ebLogNullShiftPost": 0.0,
                "ebSpatialSe": 0.0,
                "ebReplicateSe": 0.0,
                "ebCombinedSe": 0.0,
            }
            continue

        medsVec = np.asarray(st["medsVec"], dtype=np.float64)
        threshMat = medsVec[None, :] + zSortedVec[:, None] * sigModVec[None, :]
        core = _budget.fitDawidSkeneFromSubsampledC(
            st["smoothedSubMat"],
            threshMat,
            nLoci,
            nValid,
            int(st["numReplicates"]),
            int(st["smoothBins"]),
            int(st["hasVariation"]),
            minBudget=float(st["minBudget"]),
            maxBudget=float(st["maxBudget"]),
            minLogLikGain=float(st["minLogLikGain"]),
            minClassSeparation=float(st["minClassSeparation"]),
        )
        outByChrom[chrom] = {
            "budgetMethod": "dawid_skene_binomial",
            "budgetFraction": float(core["budgetFraction"]),
            "validFraction": float(core["validFraction"]),
            "numLoci": int(core["numLoci"]),
            "numValidLoci": int(core["numValidLoci"]),
            "numReplicates": int(core["numReplicates"]),
            "numActiveReplicates": int(core["numActiveReplicates"]),
            "stepBP": int(st["stepBP"]),
            "scaleBP": float(st["scaleBP"]),
            "smoothBins": int(core["smoothBins"]),
            "applyLog2p1": bool(st["applyLog2p1"]),
            "logDivisor": float(st["logDivisor"]),
            "zThresholds": tuple(float(z) for z in zSortedVec),
            "thresholdBudgets": list(core["thresholdBudgets"]),
            "thresholdPi1": list(core["thresholdPi1"]),
            "thresholdP0": list(core["thresholdP0"]),
            "thresholdP1": list(core["thresholdP1"]),
            "thresholdLogLikGain": list(core["thresholdLogLikGain"]),
            "sharedBackgroundSd": float(st["sharedBackgroundSd"]),
            "replicateNullSds": [float(s) for s in sigModVec],
            "rawReplicateNullSds": [float(s) for s in rawSigVec],
            "ebModerationApplied": moderationApplied,
            "ebNullScaleTau": tauPrior,
            "ebLogNullShiftRaw": float(ebC["dBar"]),
            "ebLogNullShiftPost": float(ebC["dHat"]),
            "ebSpatialSe": float(ebC["spSE"]),
            "ebReplicateSe": float(ebC["repSE"]),
            "ebCombinedSe": float(ebC["combSE"]),
        }

    return outByChrom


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
    minBudget: float = _DEFAULT_MIN_BUDGET,
    maxBudget: float = _DEFAULT_MAX_BUDGET,
    minLogLikGain: float = 5.0e-4,
    minClassSeparation: float = 0.25,
    returnDetails: bool = False,
) -> float | tuple[float, dict[str, Any]]:
    """Estimate chromosome peak occupancy via variance-anchored Dawid-Skene Binomial EM.

    Used for single-chromosome calibration of the DP selection budget. Combines per-replicate
    GLS variance with shared genomic background variance from the lower bulk of the
    replicate-averaged detrended track to set amplitude thresholds med_a + z * sigma_a, then
    fits the two-class Binomial mixture P(K = k) = (1 - pi1) Binom(m, p0) + pi1 Binom(m, p1)
    over active replicates. Non-degenerate estimates are bounded to [minBudget, maxBudget],
    while empty, constant, or all-zero tracks return 0.0.
    """
    if not isinstance(returnDetails, (bool, np.bool_)):
        raise ValueError("`returnDetails` must be boolean")

    cfg = _validateDawidSkeneInputs(
        trackMatrix,
        stepBP=stepBP,
        scaleBP=scaleBP,
        validMask=validMask,
        applyLog2p1=applyLog2p1,
        zThresholds=zThresholds,
        priorVariance=priorVariance,
        sampleScales=sampleScales,
        deadReplicates=deadReplicates,
        minBudget=minBudget,
        maxBudget=maxBudget,
        minLogLikGain=minLogLikGain,
        minClassSeparation=minClassSeparation,
    )
    zSortedVec = cfg["zSortedVec"]
    nZ = int(zSortedVec.size)

    nullSummary = _budget.summarizeDawidSkeneNullC(
        cfg["arrMat"],
        cfg["maskArg"],
        cfg["activeIdxVec"],
        cfg["stepBPVal"],
        cfg["scaleBPVal"],
        1 if cfg["applyLog2p1"] else 0,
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
            "validFraction": float(nValid / cfg["n"]),
            "numLoci": int(cfg["n"]),
            "numValidLoci": int(nValid),
            "numReplicates": int(cfg["m"]),
            "numActiveReplicates": int(cfg["mAct"]),
            "stepBP": int(cfg["stepBPVal"]),
            "scaleBP": float(cfg["scaleBPVal"]),
            "smoothBins": int(smoothBins),
            "applyLog2p1": bool(cfg["applyLog2p1"]),
            "logDivisor": float(logDivisor),
            "zThresholds": tuple(float(z) for z in zSortedVec),
            "thresholdBudgets": zeroList,
            "thresholdPi1": list(zeroList),
            "thresholdP0": list(zeroList),
            "thresholdP1": list(zeroList),
            "thresholdLogLikGain": list(zeroList),
            "sharedBackgroundSd": 0.0,
            "replicateNullSds": [0.0] * int(cfg["mAct"]),
        }

    stride = int(nullSummary["stride"])
    meanSmSubVec = np.asarray(nullSummary["meanSmSubVec"], dtype=np.float64)
    empCrossVarSubVec = np.asarray(nullSummary["empCrossVarSubVec"], dtype=np.float64)
    medsVec = np.asarray(nullSummary["medsVec"], dtype=np.float64)
    sLowVec = np.asarray(nullSummary["sLowVec"], dtype=np.float64)
    sTrimVec = np.asarray(nullSummary["sTrimVec"], dtype=np.float64)
    sSparseVec = np.asarray(nullSummary["sSparseVec"], dtype=np.float64)

    priorVarVec = cfg["priorVarVec"]
    pvSubVec: np.ndarray | None = None
    if priorVarVec is not None and logDivisor == 1.0:
        pvValidVec = priorVarVec if cfg["maskArg"] is None else priorVarVec[cfg["maskArg"]]
        pvSubVec = pvValidVec[::stride]

    sigOutVec, sharedBgSd = _calibrateNullScalesFromSummary(
        meanSmSubVec,
        empCrossVarSubVec,
        pvSubVec,
        cfg["scalesActVec"],
        sLowVec,
        sTrimVec,
        sSparseVec,
        smoothBins=smoothBins,
        nValid=nValid,
        logDivisor=logDivisor,
    )
    threshMat = medsVec[None, :] + zSortedVec[:, None] * sigOutVec[None, :]

    core = _budget.fitDawidSkeneThresholdsC(
        cfg["arrMat"],
        cfg["maskArg"],
        cfg["activeIdxVec"],
        threshMat,
        cfg["stepBPVal"],
        cfg["scaleBPVal"],
        1 if cfg["applyLog2p1"] else 0,
        logDivisor=logDivisor,
        minBudget=cfg["minBudgetVal"],
        maxBudget=cfg["maxBudgetVal"],
        minLogLikGain=cfg["minGainVal"],
        minClassSeparation=cfg["minSepVal"],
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
        "stepBP": int(cfg["stepBPVal"]),
        "scaleBP": float(cfg["scaleBPVal"]),
        "smoothBins": int(core["smoothBins"]),
        "applyLog2p1": bool(cfg["applyLog2p1"]),
        "logDivisor": float(logDivisor),
        "zThresholds": tuple(float(z) for z in zSortedVec),
        "thresholdBudgets": list(core["thresholdBudgets"]),
        "thresholdPi1": list(core["thresholdPi1"]),
        "thresholdP0": list(core["thresholdP0"]),
        "thresholdP1": list(core["thresholdP1"]),
        "thresholdLogLikGain": list(core["thresholdLogLikGain"]),
        "sharedBackgroundSd": float(sharedBgSd),
        "replicateNullSds": [float(s) for s in sigOutVec],
    }
    return budgetFraction, details
