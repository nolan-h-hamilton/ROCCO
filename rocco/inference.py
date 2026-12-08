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
from ._checking import (
    check1dArray,
    check2dMatrix,
    checkArrayFinite,
    checkBool,
    checkBoolMask,
    checkChoice,
    checkFloat,
    checkInt,
    checkOrderedBounds,
    checkUnitInterval,
)
from .constants import (
    _DEFAULT_BUDGET_SUBSAMPLE,
    _DEFAULT_DAWID_SKENE_Z_THRESHOLDS,
    _DEFAULT_EB_PRIOR_DF,
    _DEFAULT_MAX_BUDGET,
    _DEFAULT_MIN_BUDGET,
    _DEFAULT_MIN_CLASS_SEPARATION,
    _DEFAULT_MIN_LOG_LIK_GAIN,
    _DEFAULT_PROBE_MAX_SUBSAMPLE,
    _DEFAULT_SCALE_MULTIPLIER,
    _DEFAULT_SCORE_MODE,
    _DEFAULT_SPATIAL_BLOCKS,
    _DEFAULT_TILE_BP,
    _FALLBACK_LENGTH_SCALE_BP,
    _MAD_TO_SD,
    _NORM_PPF_75,
    _NORM_PPF_875,
    _SENSITIVITY_WINDOW_LADDER_BP,
    _TRUNC_NORM_SD_SCALE_75,
    _VALID_SCORE_MODES,
)

logger = logging.getLogger(__name__)
_TINY = float(np.finfo(np.float64).tiny)


def _robust_scale(values: np.ndarray, floor: float = 1.0e-6) -> float:
    values_ = np.asarray(values, dtype=np.float64)
    if values_.size == 0:
        return float(floor)
    mad = np.median(np.abs(values_ - np.median(values_)))
    return float(max(mad * _MAD_TO_SD, floor))


def _resolveBaselineWindowBP(
    scaleBP: float,
    scaleMultiplier: float = _DEFAULT_SCALE_MULTIPLIER,
    stepBP: int = 50,
) -> int:
    """Resolve the local detrending window w = max(3 * tileBP, round(scaleMultiplier * scaleBP))."""
    scaleBPVal = checkFloat(scaleBP, "scaleBP", minVal=0.0, minStrict=True)
    multVal = checkFloat(scaleMultiplier, "scaleMultiplier", minVal=0.0, minStrict=True)
    stepBPVal = checkInt(stepBP, "stepBP", minVal=1)
    tileBP = max(_DEFAULT_TILE_BP, stepBPVal)
    return int(max(3 * tileBP, int(round(multVal * scaleBPVal))))


def resolveSensitivityWindowsBP(
    chosenWindowBP: int,
    *,
    lengthScaleMeta: Mapping[str, Any] | None = None,
    scaleMultiplier: float = _DEFAULT_SCALE_MULTIPLIER,
    stepBP: int = 50,
) -> dict[str, Any]:
    """Plan deduplicated baseline-window and length-scale CI probe windows for sensitivity reporting."""
    chosenBP = checkInt(chosenWindowBP, "chosenWindowBP", minVal=1)
    multVal = checkFloat(scaleMultiplier, "scaleMultiplier", minVal=0.0, minStrict=True)
    stepBPVal = checkInt(stepBP, "stepBP", minVal=1)

    ladder = tuple(sorted({*_SENSITIVITY_WINDOW_LADDER_BP, chosenBP}))
    ciEntries: list[dict[str, Any]] = []
    scalePointBP: float | None = None
    if isinstance(lengthScaleMeta, Mapping):
        rawPoint = lengthScaleMeta.get("scaleBP")
        if rawPoint is not None and np.isfinite(float(rawPoint)) and float(rawPoint) > 0.0:
            scalePointBP = float(rawPoint)
        rawLo = lengthScaleMeta.get("CILowerBP")
        rawHi = lengthScaleMeta.get("CIUpperBP")
        if (
            rawLo is not None
            and rawHi is not None
            and np.isfinite(float(rawLo))
            and np.isfinite(float(rawHi))
            and float(rawLo) > 0.0
            and float(rawHi) > 0.0
        ):
            loScale = float(rawLo)
            hiScale = float(rawHi)
            ciEntries.append(
                {
                    "setting": "CILower",
                    "scaleBP": loScale,
                    "windowBP": _resolveBaselineWindowBP(
                        loScale, multVal, stepBP=stepBPVal
                    ),
                    "isDefault": False,
                }
            )
            ciEntries.append(
                {
                    "setting": "point",
                    "scaleBP": scalePointBP if scalePointBP is not None else float(chosenBP) / multVal,
                    "windowBP": chosenBP,
                    "isDefault": True,
                }
            )
            ciEntries.append(
                {
                    "setting": "CIUpper",
                    "scaleBP": hiScale,
                    "windowBP": _resolveBaselineWindowBP(
                        hiScale, multVal, stepBP=stepBPVal
                    ),
                    "isDefault": False,
                }
            )
    if not ciEntries:
        ciEntries.append(
            {
                "setting": "point",
                "scaleBP": scalePointBP if scalePointBP is not None else float(chosenBP) / multVal,
                "windowBP": chosenBP,
                "isDefault": True,
            }
        )

    allProbeWindows = tuple(
        sorted({*ladder, *(int(entry["windowBP"]) for entry in ciEntries)})
    )
    return {
        "chosenWindowBP": chosenBP,
        "baselineWindowsBP": ladder,
        "lengthScaleCI": tuple(ciEntries),
        "allProbeWindowsBP": allProbeWindows,
    }


def _resolve_centering_window_bins(
    n_loci: int,
    interval_bp: int,
    baseline_window_bp: int | None = None,
) -> int:
    n_loci_ = checkInt(n_loci, "n_loci", minVal=1)
    interval_bp_ = checkInt(interval_bp, "interval_bp", minVal=1)
    windowBP = (
        checkInt(baseline_window_bp, "baseline_window_bp", minVal=1)
        if baseline_window_bp is not None
        else _resolveBaselineWindowBP(
            _FALLBACK_LENGTH_SCALE_BP,
            _DEFAULT_SCALE_MULTIPLIER,
            stepBP=interval_bp_,
        )
    )
    target_bins = int(np.floor((windowBP / float(interval_bp_)) + 0.5))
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
    prior_df: float = 10.0,
    min_effect: float | None = None,
    valid_mask: np.ndarray | None = None,
    scoreMode: str = _DEFAULT_SCORE_MODE,
) -> tuple[np.ndarray, Dict[str, np.ndarray | float | str]]:
    centered = check2dMatrix(
        centered_matrix,
        "centered_matrix",
        dtype=np.float64,
        allowEmpty=False,
    )
    min_effect_val = float(0.0 if min_effect is None else max(min_effect, 0.0))
    scoreModeVal = str(checkChoice(scoreMode, "scoreMode", _VALID_SCORE_MODES))

    # single-group (X = 1) quasi-REML + intensity-stratified + disjoint-pair GLS in Cython
    core = _gls.scoreCenteredGls(
        centered,
        validMaskVec=valid_mask,
        priorDf=float(prior_df),
        minEffect=min_effect_val,
        scoreMode=scoreModeVal,
    )
    scores = np.asarray(core["scores"], dtype=np.float64)
    mean = np.asarray(core["mean"], dtype=np.float64)
    se = np.asarray(core["standard_error"], dtype=np.float64)
    prior_var = np.asarray(core["prior_variance"], dtype=np.float64)
    mod_var = np.asarray(core["moderated_variance"], dtype=np.float64)
    bgRepVarVec = np.asarray(core["bgReplicateVarVec"], dtype=np.float64)
    bgAutocorrVec = np.asarray(core["bgResidualAutocorrVec"], dtype=np.float64)
    stratumDfVec = np.asarray(core["stratumDf"], dtype=np.float64)
    bgSharedVar = float(core["bgSharedVar"])
    details: Dict[str, np.ndarray | float | str] = {
        "mean": mean,
        "prior_variance": prior_var,
        "moderated_variance": mod_var,
        "standard_error": se,
        "z_scores": scores,
        "min_effect": min_effect_val,
        "scoreMode": scoreModeVal,
        "bgSharedVar": bgSharedVar,
        "stratumDf": stratumDfVec,
        "sample_scales": np.asarray(core["sample_scales"], dtype=np.float64),
        "sample_weights": np.asarray(core["sample_weights"], dtype=np.float64),
        "shrinkage_weights": np.asarray(core["shrinkage_weights"], dtype=np.float64),
        "dead_replicates": np.asarray(core["dead_replicates"], dtype=bool),
        "bgReplicateVarVec": bgRepVarVec,
        "bgResidualAutocorrVec": bgAutocorrVec,
    }

    for outName, outArr in (
        ("scores", scores),
        ("mean", mean),
        ("prior_variance", prior_var),
        ("moderated_variance", mod_var),
        ("standard_error", se),
        ("bgResidualAutocorrVec", bgAutocorrVec),
    ):
        checkArrayFinite(outArr, outName)
    return scores, details


def score_loci_wls(
    chrom_matrix: np.ndarray,
    interval_bp: int,
    prior_df: float = 10.0,
    min_effect: float | None = None,
    valid_mask: np.ndarray | None = None,
    return_details: bool = False,
    baseline_window_bp: int | None = None,
    eval_mask: np.ndarray | None = None,
    applyLog2p1: bool = True,
    baselineFloor: float | None = None,
    scoreMode: str = _DEFAULT_SCORE_MODE,
) -> np.ndarray | Tuple[np.ndarray, Dict[str, Any]]:
    r"""Score loci with single-group moderated GLS on baseline-corrected log2 signal."""
    matrix = check2dMatrix(
        chrom_matrix,
        "chrom_matrix",
        dtype=np.float64,
        allowEmpty=False,
        requireFinite=True,
    )
    intervalBPVal = checkInt(interval_bp, "interval_bp", minVal=1)
    applyLog2p1Val = checkBool(applyLog2p1, "applyLog2p1")
    scoreModeVal = str(checkChoice(scoreMode, "scoreMode", _VALID_SCORE_MODES))
    baselineFloorVal: float | None = None
    if baselineFloor is not None:
        baselineFloorVal = checkFloat(
            baselineFloor,
            "baselineFloor",
            minVal=0.0 if applyLog2p1Val else None,
        )
    resolvedWindowBP = (
        checkInt(baseline_window_bp, "baseline_window_bp", minVal=1)
        if baseline_window_bp is not None
        else _resolveBaselineWindowBP(
            _FALLBACK_LENGTH_SCALE_BP,
            _DEFAULT_SCALE_MULTIPLIER,
            stepBP=intervalBPVal,
        )
    )
    validMaskArr = checkBoolMask(
        valid_mask,
        expectedLen=int(matrix.shape[1]),
        name="valid_mask",
        allowNone=True,
    )
    evalMaskArr = checkBoolMask(
        eval_mask,
        expectedLen=int(matrix.shape[1]),
        name="eval_mask",
        allowNone=True,
    )
    if validMaskArr is not None and evalMaskArr is not None:
        glsMaskArr: np.ndarray | None = validMaskArr & evalMaskArr
    elif evalMaskArr is not None:
        glsMaskArr = evalMaskArr
    else:
        glsMaskArr = validMaskArr

    window_bins = _resolve_centering_window_bins(
        matrix.shape[1],
        intervalBPVal,
        baseline_window_bp=resolvedWindowBP,
    )
    if applyLog2p1Val:
        matrix = np.log2(np.clip(matrix, 0.0, None) + 1.0)
        inputScaleLabel = "log2p1"
    else:
        # copy signed log2 enrichment ratios before in-place baseline subtraction
        matrix = np.array(matrix, dtype=np.float64, copy=True)
        inputScaleLabel = "log2Ratio"
    baselines = _rolling_median_baseline(
        matrix,
        window_bins=window_bins,
        valid_mask=validMaskArr,
    )
    if baselineFloorVal is not None:
        effFloor = (
            math.log2(max(baselineFloorVal, 0.0) + 1.0)
            if applyLog2p1Val
            else baselineFloorVal
        )
        np.maximum(baselines, effFloor, out=baselines)
    matrix -= baselines
    del baselines
    centered = matrix
    scores, core_details = _score_centered_wls_matrix(
        centered,
        prior_df=prior_df,
        min_effect=min_effect,
        valid_mask=glsMaskArr,
        scoreMode=scoreModeVal,
    )
    scoresVec = np.asarray(scores, dtype=np.float64)
    if not return_details:
        return scoresVec

    details = {
        "input_scale": inputScaleLabel,
        "centeringMethod": "rollingMedian",
        "centeringWindowBP": int(resolvedWindowBP),
        "centeringWindowBins": int(window_bins),
        "baselineFloor": baselineFloorVal,
        "scoreMode": scoreModeVal,
        "bgSharedVar": float(core_details["bgSharedVar"]),
        "stratumDf": np.asarray(core_details["stratumDf"], dtype=np.float64),
        "mean": np.asarray(core_details["mean"], dtype=np.float64),
        "prior_variance": np.asarray(core_details["prior_variance"], dtype=np.float64),
        "moderated_variance": np.asarray(
            core_details["moderated_variance"], dtype=np.float64
        ),
        "standard_error": np.asarray(core_details["standard_error"], dtype=np.float64),
        "z_scores": scoresVec,
        "min_effect": float(core_details["min_effect"]),
        "sample_scales": np.asarray(core_details["sample_scales"], dtype=np.float64),
        "sample_weights": np.asarray(core_details["sample_weights"], dtype=np.float64),
        "shrinkage_weights": np.asarray(
            core_details["shrinkage_weights"], dtype=np.float64
        ),
        "dead_replicates": np.asarray(core_details["dead_replicates"], dtype=bool),
        "bgReplicateVarVec": np.asarray(
            core_details["bgReplicateVarVec"], dtype=np.float64
        ),
        "bgResidualAutocorrVec": np.asarray(
            core_details["bgResidualAutocorrVec"], dtype=np.float64
        ),
        "centered_matrix": centered,
    }
    return scoresVec, details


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
    bulkMAD = _MAD_TO_SD * float(
        np.median(np.abs(bulkResiduals - np.median(bulkResiduals)))
    )
    bulkIQR = float(stats.iqr(bulkResiduals, rng=(25, 75))) / (2.0 * _NORM_PPF_75)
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
    nullScale = float(np.median(lowerMagnitudes) / _NORM_PPF_75)
    if nullScale <= _TINY:
        raise ValueError("Stationary lower-residual scale must be positive")
    return float(nullCenter), float(nullScale)


def estimateGaussianEmpiricalNull(
    scoreTrack: np.ndarray,
    *,
    maxFitLoci: int | None = 500_000,
) -> tuple[float, float, dict[str, Any]]:
    """Estimate central-bulk Gaussian empirical null location, scale, and null fraction.

    Used by Dawid-Skene background calibration to fit a common empirical null
    around the lower mode of a score track, guarding against zero-wall tie
    collapse with a 75th-percentile lower-residual scale bound.
    """
    scoreVec = check1dArray(scoreTrack, "scoreTrack", dtype=np.float64, allowEmpty=False)
    finiteVec = scoreVec[np.isfinite(scoreVec)]
    if finiteVec.size == 0:
        raise ValueError("`scoreTrack` must contain at least one finite value")

    if maxFitLoci is not None:
        maxFitVal = checkInt(maxFitLoci, "maxFitLoci", minVal=1)
        stride = max(1, int(finiteVec.size // max(maxFitVal, 1024)))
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
            float(np.quantile(lowerMagVec, 0.75) / _NORM_PPF_875)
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
            nullScaleMed = float(max(np.median(lowerMagVec) / _NORM_PPF_75, 1.0e-6))
            sig75 = float(
                max(np.quantile(lowerMagVec, 0.75) / _NORM_PPF_875, 1.0e-6)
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


def _bartlettSmoothingFactor(
    smoothBins: int,
    autocorrVec: np.ndarray | None = None,
) -> float:
    """Compute exact Bartlett variance factor alpha_L for a length-L boxcar average."""
    nBins = checkInt(smoothBins, "smoothBins", minVal=1)
    if nBins <= 1:
        return 1.0
    lagSum = 0.0
    if autocorrVec is not None and autocorrVec.size > 0:
        nLags = min(nBins - 1, int(autocorrVec.size))
        for lag in range(1, nLags + 1):
            rhoLag = float(autocorrVec[lag - 1])
            if np.isfinite(rhoLag):
                lagSum += (1.0 - float(lag) / float(nBins)) * rhoLag
    alpha = (1.0 + 2.0 * lagSum) / float(nBins)
    return float(np.clip(alpha, 1.0 / (4.0 * float(nBins)), 1.0))


def _validateDawidSkeneInputs(
    trackMatrix: np.ndarray,
    *,
    stepBP: int,
    scaleBP: float,
    scaleMultiplier: float,
    baselineWindowBP: int | None,
    validMask: np.ndarray | None,
    applyLog2p1: bool,
    zThresholds: Sequence[float],
    priorVariance: np.ndarray | None,
    sampleScales: np.ndarray | None,
    deadReplicates: np.ndarray | None,
    bgReplicateVar: np.ndarray | None,
    bgResidualAutocorr: np.ndarray | None,
    glsMean: np.ndarray | None,
    glsStandardError: np.ndarray | None,
    minBudget: float,
    maxBudget: float,
    minLogLikGain: float,
    minClassSeparation: float,
    baselineFloor: float | None = None,
) -> dict[str, Any]:
    arrMat = check2dMatrix(
        trackMatrix,
        "trackMatrix",
        dtype=None,
        allowEmpty=False,
        minRows=3,
    )
    m = int(arrMat.shape[0])
    n = int(arrMat.shape[1])

    stepBPVal = checkInt(stepBP, "stepBP", minVal=1)
    scaleBPVal = checkFloat(scaleBP, "scaleBP", minVal=0.0, minStrict=True)
    scaleMultVal = checkFloat(
        scaleMultiplier, "scaleMultiplier", minVal=0.0, minStrict=True
    )
    resolvedBaselineBP = (
        checkInt(baselineWindowBP, "baselineWindowBP", minVal=1)
        if baselineWindowBP is not None
        else _resolveBaselineWindowBP(scaleBPVal, scaleMultVal, stepBP=stepBPVal)
    )
    applyLog2p1Val = checkBool(applyLog2p1, "applyLog2p1")
    baselineFloorVal: float | None = None
    if baselineFloor is not None:
        baselineFloorVal = checkFloat(
            baselineFloor,
            "baselineFloor",
            minVal=0.0 if applyLog2p1Val else None,
        )

    zVec = check1dArray(
        zThresholds,
        "zThresholds",
        dtype=np.float64,
        allowEmpty=False,
        requireFinite=True,
    )
    if np.any(zVec <= 0.0):
        raise ValueError("`zThresholds` entries must be strictly positive")
    zSortedVec = np.sort(zVec)
    soloTailZ = float(np.median(zSortedVec))
    soloTailAlpha = float(stats.norm.sf(soloTailZ))

    minBudgetVal = checkUnitInterval(
        minBudget, "minBudget", includeZero=True, includeOne=True
    )
    maxBudgetVal = checkUnitInterval(
        maxBudget, "maxBudget", includeZero=False, includeOne=True
    )
    checkOrderedBounds(minBudgetVal, maxBudgetVal, "minBudget", "maxBudget")
    minGainVal = checkFloat(minLogLikGain, "minLogLikGain", minVal=0.0)
    minSepVal = checkUnitInterval(
        minClassSeparation,
        "minClassSeparation",
        includeZero=True,
        includeOne=False,
    )

    maskArg = checkBoolMask(validMask, expectedLen=n, name="validMask", allowNone=True)
    deadMaskVec = checkBoolMask(
        deadReplicates,
        expectedLen=m,
        name="deadReplicates",
        allowNone=True,
    )
    if deadMaskVec is not None:
        liveIdxVec = np.flatnonzero(~deadMaskVec).astype(np.int64, copy=False)
        activeIdxVec = (
            liveIdxVec if liveIdxVec.size >= 3 else np.arange(m, dtype=np.int64)
        )
    else:
        activeIdxVec = np.arange(m, dtype=np.int64)
    mAct = int(activeIdxVec.size)

    if sampleScales is not None:
        scaleFullVec = check1dArray(
            sampleScales,
            "sampleScales",
            dtype=np.float64,
            expectedLen=m,
        )
        if np.any(np.isnan(scaleFullVec)) or np.any(scaleFullVec <= 0.0):
            raise ValueError("`sampleScales` must be positive")
        if deadMaskVec is None:
            checkArrayFinite(scaleFullVec, "sampleScales")
            scalesActVec = np.maximum(scaleFullVec[activeIdxVec], 0.05)
        else:
            # dead replicates carry infinite GLS scales while live replicates must stay finite and positive
            liveScalesVec = scaleFullVec[~deadMaskVec]
            if liveScalesVec.size > 0:
                checkArrayFinite(liveScalesVec, "sampleScales")
            rawActScalesVec = scaleFullVec[activeIdxVec]
            safeActScalesVec = np.where(
                np.isfinite(rawActScalesVec), rawActScalesVec, 1.0
            )
            scalesActVec = np.maximum(safeActScalesVec, 0.05)
    else:
        scalesActVec = np.ones(mAct, dtype=np.float64)

    bgRepVarActVec: np.ndarray | None = None
    if bgReplicateVar is not None:
        bgVarFullVec = check1dArray(
            bgReplicateVar,
            "bgReplicateVar",
            dtype=np.float64,
            expectedLen=m,
        )
        if np.any(np.isnan(bgVarFullVec)) or np.any(bgVarFullVec <= 0.0):
            raise ValueError("`bgReplicateVar` must be positive")
        if deadMaskVec is None:
            checkArrayFinite(bgVarFullVec, "bgReplicateVar")
            bgRepVarActVec = np.maximum(bgVarFullVec[activeIdxVec], 1.0e-5)
        else:
            liveBgVarVec = bgVarFullVec[~deadMaskVec]
            if liveBgVarVec.size > 0:
                checkArrayFinite(liveBgVarVec, "bgReplicateVar")
            rawActBgVarVec = bgVarFullVec[activeIdxVec]
            if np.all(np.isfinite(rawActBgVarVec)):
                bgRepVarActVec = np.maximum(rawActBgVarVec, 1.0e-5)

    bgAutocorrVec: np.ndarray | None = None
    if bgResidualAutocorr is not None:
        bgAutocorrVec = check1dArray(
            bgResidualAutocorr,
            "bgResidualAutocorr",
            dtype=np.float64,
            allowEmpty=True,
            requireFinite=True,
        )

    glsMeanVec: np.ndarray | None = None
    if glsMean is not None:
        glsMeanVec = check1dArray(
            glsMean,
            "glsMean",
            dtype=np.float64,
            expectedLen=n,
        )
        checkArrayFinite(glsMeanVec, "glsMean", mask=maskArg)

    glsSeVec: np.ndarray | None = None
    if glsStandardError is not None:
        glsSeVec = check1dArray(
            glsStandardError,
            "glsStandardError",
            dtype=np.float64,
            expectedLen=n,
        )
        checkArrayFinite(glsSeVec, "glsStandardError", mask=maskArg)
        seCheckVec = glsSeVec if maskArg is None else glsSeVec[maskArg]
        if seCheckVec.size > 0 and np.any(seCheckVec < 0.0):
            raise ValueError("`glsStandardError` must be non-negative on valid loci")

    priorVarVec: np.ndarray | None = None
    if priorVariance is not None:
        priorVarVec = check1dArray(
            priorVariance,
            "priorVariance",
            dtype=np.float64,
            expectedLen=n,
        )
        checkArrayFinite(priorVarVec, "priorVariance", mask=maskArg)
        pvCheckVec = priorVarVec if maskArg is None else priorVarVec[maskArg]
        if pvCheckVec.size > 0 and np.any(pvCheckVec < 0.0):
            raise ValueError("`priorVariance` must be non-negative on valid loci")

    return {
        "arrMat": arrMat,
        "m": m,
        "n": n,
        "mAct": mAct,
        "stepBPVal": stepBPVal,
        "scaleBPVal": scaleBPVal,
        "scaleMultVal": scaleMultVal,
        "baselineWindowBP": resolvedBaselineBP,
        "applyLog2p1": applyLog2p1Val,
        "baselineFloor": baselineFloorVal,
        "zSortedVec": zSortedVec,
        "soloTailZ": soloTailZ,
        "soloTailAlpha": soloTailAlpha,
        "minBudgetVal": minBudgetVal,
        "maxBudgetVal": maxBudgetVal,
        "minGainVal": minGainVal,
        "minSepVal": minSepVal,
        "maskArg": maskArg,
        "activeIdxVec": activeIdxVec,
        "scalesActVec": scalesActVec,
        "priorVarVec": priorVarVec,
        "bgRepVarActVec": bgRepVarActVec,
        "bgAutocorrVec": bgAutocorrVec,
        "glsMeanVec": glsMeanVec,
        "glsSeVec": glsSeVec,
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
    bgRepVarActVec: np.ndarray | None = None,
    bgAutocorrVec: np.ndarray | None = None,
    glsMeanSmSubVec: np.ndarray | None = None,
    glsSeSubVec: np.ndarray | None = None,
) -> tuple[np.ndarray, float, float]:
    mAct = int(scalesActVec.size)
    alphaL = _bartlettSmoothingFactor(smoothBins, bgAutocorrVec)
    useGlsMean = (
        glsMeanSmSubVec is not None
        and glsSeSubVec is not None
        and logDivisor == 1.0
    )
    bgTrackSubVec = glsMeanSmSubVec if useGlsMean else meanSmSubVec

    # anchor per-replicate exceedance bars to GLS variance plus shared genomic background variance
    _, bulkSig, _ = estimateGaussianEmpiricalNull(bgTrackSubVec, maxFitLoci=None)
    q75Mean = float(np.quantile(bgTrackSubVec, 0.75))
    lowMeanVec = bgTrackSubVec[bgTrackSubVec <= q75Mean]
    lowSdMean = (
        float(np.std(lowMeanVec)) * _TRUNC_NORM_SD_SCALE_75
        if lowMeanVec.size > 16
        else float(bulkSig)
    )
    bgSigAvg = float(max(float(bulkSig), lowSdMean, 1.0e-4))
    bgMaskSubVec = bgTrackSubVec <= float(np.quantile(bgTrackSubVec, 0.70))

    if bgRepVarActVec is not None and logDivisor == 1.0:
        repVarGlsVec = bgRepVarActVec * alphaL
    elif pvSubVec is not None and logDivisor == 1.0:
        medPriorVar = (
            float(np.median(pvSubVec[bgMaskSubVec]))
            if np.any(bgMaskSubVec)
            else float(np.median(pvSubVec))
        )
        repVarGlsVec = scalesActVec * medPriorVar * alphaL
    else:
        # standalone or rescaled tracks measure smoothed replicate variance directly from pass 1
        # de-bias median chi2_(m-1)/(m-1) empirical cross-replicate variance
        chi2MedFactor = float(stats.chi2.ppf(0.5, mAct - 1) / float(mAct - 1))
        rawMedCrossVar = (
            float(np.median(empCrossVarSubVec[bgMaskSubVec]))
            if np.any(bgMaskSubVec)
            else float(np.median(empCrossVarSubVec))
        )
        medPriorVar = rawMedCrossVar / max(chi2MedFactor, 1.0e-6)
        repVarGlsVec = scalesActVec * medPriorVar

    if useGlsMean and glsSeSubVec is not None:
        seBgVec = glsSeSubVec[bgMaskSubVec] if np.any(bgMaskSubVec) else glsSeSubVec
        medSeSq = float(np.median(seBgVec * seBgVec))
        avgRepVarGls = medSeSq * alphaL
    else:
        avgRepVarGls = float(np.mean(repVarGlsVec)) / float(mAct)

    tauBgSq = float(max(0.0, bgSigAvg * bgSigAvg - avgRepVarGls))
    glsTotSdVec = np.sqrt(repVarGlsVec + tauBgSq)
    sigOutVec = np.maximum.reduce(
        [
            glsTotSdVec,
            sLowVec,
            sTrimVec,
            sSparseVec,
            np.full(mAct, 1.0e-3, dtype=np.float64),
        ]
    )
    sharedBgSd = float(math.sqrt(tauBgSq))
    medNullSd = float(np.median(sigOutVec))
    sharedBgIcc = (
        float(np.clip((sharedBgSd / medNullSd) ** 2, 0.0, 1.0))
        if medNullSd > 1.0e-12
        else 0.0
    )
    return sigOutVec, sharedBgSd, sharedBgIcc


_PRIOR_SINH_GRID_VEC = np.sinh(np.linspace(-10.0, 10.0, 225, dtype=np.float64))
_LIK_GAUSS_GRID_VEC = np.linspace(-8.5, 8.5, 129, dtype=np.float64)


def _fitHeavyTailPriorScale(
    dVec: np.ndarray,
    seVec: np.ndarray,
    *,
    priorDf: float = _DEFAULT_EB_PRIOR_DF,
    allowSingle: bool = False,
) -> float:
    minObs = 1 if allowSingle else 2
    if dVec.size < minObs:
        return 0.0
    dArrVec = np.asarray(dVec, dtype=np.float64)
    seSafeVec = np.maximum(np.asarray(seVec, dtype=np.float64), 1.0e-4)
    madScale = max(_MAD_TO_SD * float(np.median(np.abs(dArrVec))), 1.0e-3)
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

    # evaluate analytical point-mass log-likelihood at tau = 0 before positive grid
    bestTau = 0.0
    bestLogLik = float(
        np.sum(logNormConstVec - 0.5 * ((dArrVec / seSafeVec) ** 2))
    )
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


def _extractSubsampledGlsVectors(
    cfg: Mapping[str, Any],
    *,
    evalStart: int,
    evalEnd: int,
    stride: int,
    smoothBins: int,
    logDivisor: float,
) -> tuple[np.ndarray | None, np.ndarray | None, np.ndarray | None]:
    if logDivisor != 1.0:
        return None, None, None
    maskArg = cfg["maskArg"]
    evalMask = None if maskArg is None else maskArg[evalStart:evalEnd]

    def _compact(arrVec: np.ndarray | None) -> np.ndarray | None:
        if arrVec is None:
            return None
        segVec = arrVec[evalStart:evalEnd]
        return segVec if evalMask is None else segVec[evalMask]

    pvValidVec = _compact(cfg["priorVarVec"])
    pvSubVec = pvValidVec[::stride] if pvValidVec is not None else None

    glsMeanValidVec = _compact(cfg["glsMeanVec"])
    glsSeValidVec = _compact(cfg["glsSeVec"])
    if glsMeanValidVec is not None and glsSeValidVec is not None:
        if smoothBins > 1 and glsMeanValidVec.size > 0:
            glsMeanSmVec = _budget.uniformFilter1dNearestC(glsMeanValidVec, smoothBins)
        else:
            glsMeanSmVec = glsMeanValidVec
        glsMeanSmSubVec: np.ndarray | None = glsMeanSmVec[::stride]
        glsSeSubVec: np.ndarray | None = glsSeValidVec[::stride]
    else:
        glsMeanSmSubVec = None
        glsSeSubVec = None
    return pvSubVec, glsMeanSmSubVec, glsSeSubVec


def _summarizeNullScaleCore(
    trackMatrix: np.ndarray,
    *,
    stepBP: int,
    scaleBP: float,
    scaleMultiplier: float,
    baselineWindowBP: int | None,
    validMask: np.ndarray | None,
    applyLog2p1: bool,
    zThresholds: Sequence[float],
    priorVariance: np.ndarray | None,
    sampleScales: np.ndarray | None,
    deadReplicates: np.ndarray | None,
    bgReplicateVar: np.ndarray | None,
    bgResidualAutocorr: np.ndarray | None,
    glsMean: np.ndarray | None,
    glsStandardError: np.ndarray | None,
    minBudget: float,
    maxBudget: float,
    minLogLikGain: float,
    minClassSeparation: float,
    nSpatialBlocks: int,
    maxSubsample: int,
    returnSubsampled: bool,
    interiorStart: int = 0,
    interiorEnd: int | None = None,
    probeWindowsBP: Sequence[int] | None = None,
    probeMaxSubsample: int = _DEFAULT_PROBE_MAX_SUBSAMPLE,
    baselineFloor: float | None = None,
) -> dict[str, Any]:
    cfg = _validateDawidSkeneInputs(
        trackMatrix,
        stepBP=stepBP,
        scaleBP=scaleBP,
        scaleMultiplier=scaleMultiplier,
        baselineWindowBP=baselineWindowBP,
        validMask=validMask,
        applyLog2p1=applyLog2p1,
        zThresholds=zThresholds,
        priorVariance=priorVariance,
        sampleScales=sampleScales,
        deadReplicates=deadReplicates,
        bgReplicateVar=bgReplicateVar,
        bgResidualAutocorr=bgResidualAutocorr,
        glsMean=glsMean,
        glsStandardError=glsStandardError,
        minBudget=minBudget,
        maxBudget=maxBudget,
        minLogLikGain=minLogLikGain,
        minClassSeparation=minClassSeparation,
        baselineFloor=baselineFloor,
    )
    nLoci = int(cfg["n"])
    evalStart = checkInt(interiorStart, "interiorStart", minVal=0, maxVal=nLoci)
    evalEnd = (
        nLoci
        if interiorEnd is None
        else checkInt(interiorEnd, "interiorEnd", minVal=evalStart, maxVal=nLoci)
    )
    maxSubVal = checkInt(maxSubsample, "maxSubsample", minVal=1024)
    probeMaxSubVal = checkInt(probeMaxSubsample, "probeMaxSubsample", minVal=1024)
    probeWinTuple: tuple[int, ...] | None = None
    if probeWindowsBP is not None:
        probeWinTuple = tuple(
            dict.fromkeys(
                checkInt(wVal, "probeWindowsBP", minVal=1) for wVal in probeWindowsBP
            )
        )

    baselineFloorVal = cfg["baselineFloor"]
    nullSummary = _budget.summarizeDawidSkeneNullC(
        cfg["arrMat"],
        cfg["maskArg"],
        cfg["activeIdxVec"],
        cfg["stepBPVal"],
        cfg["scaleBPVal"],
        1 if cfg["applyLog2p1"] else 0,
        cfg["baselineWindowBP"],
        cfg["soloTailZ"],
        cfg["soloTailAlpha"],
        maxSubsample=maxSubVal,
        nSpatialBlocks=nSpatialBlocks,
        returnSubsampled=1 if returnSubsampled else 0,
        interiorStart=evalStart,
        interiorEnd=evalEnd,
        probeWindowsBP=probeWinTuple if probeWinTuple else None,
        probeMaxSubsample=probeMaxSubVal,
        applyBaselineFloor=1 if baselineFloorVal is not None else 0,
        baselineFloor=0.0 if baselineFloorVal is None else float(baselineFloorVal),
    )
    nValid = int(nullSummary["numValidLoci"])
    smoothBins = int(nullSummary["smoothBins"])
    logDivisor = float(nullSummary["logDivisor"])
    hasVariation = int(nullSummary["hasVariation"])
    mAct = int(cfg["mAct"])

    baseOut: dict[str, Any] = {
        "numLoci": int(evalEnd - evalStart),
        "numValidLoci": int(nValid),
        "numReplicates": int(cfg["m"]),
        "numActiveReplicates": int(mAct),
        "activeIdxVec": cfg["activeIdxVec"],
        "stepBP": int(cfg["stepBPVal"]),
        "scaleBP": float(cfg["scaleBPVal"]),
        "baselineWindowBP": int(cfg["baselineWindowBP"]),
        "smoothBins": int(smoothBins),
        "smoothTileWindow": int(nullSummary.get("smoothTileWindow", 0)),
        "applyLog2p1": bool(cfg["applyLog2p1"]),
        "baselineFloor": baselineFloorVal,
        "logDivisor": float(logDivisor),
        "hasVariation": int(hasVariation),
        "zThresholds": cfg["zSortedVec"],
        "minBudget": float(cfg["minBudgetVal"]),
        "maxBudget": float(cfg["maxBudgetVal"]),
        "minLogLikGain": float(cfg["minGainVal"]),
        "minClassSeparation": float(cfg["minSepVal"]),
    }
    if returnSubsampled:
        baseOut["smoothedSubMat"] = np.asarray(
            nullSummary["smoothedSubMat"], dtype=np.float32
        )

    if nValid < 16:
        zerosVec = np.zeros(mAct, dtype=np.float64)
        baseOut.update(
            {
                "medsVec": zerosVec,
                "sigOutVec": zerosVec,
                "spatialSeVec": zerosVec,
                "sharedBackgroundSd": 0.0,
                "sharedBackgroundIcc": 0.0,
            }
        )
        if probeWinTuple:
            baseOut["probeSummaries"] = {
                int(wVal): {
                    **baseOut,
                    "baselineWindowBP": int(wVal),
                    "smoothedSubMat": np.empty((mAct, 0), dtype=np.float32),
                }
                for wVal in probeWinTuple
            }
        return baseOut

    stride = int(nullSummary["stride"])
    meanSmSubVec = np.asarray(nullSummary["meanSmSubVec"], dtype=np.float64)
    empCrossVarSubVec = np.asarray(nullSummary["empCrossVarSubVec"], dtype=np.float64)
    medsVec = np.asarray(nullSummary["medsVec"], dtype=np.float64)
    sLowVec = np.asarray(nullSummary["sLowVec"], dtype=np.float64)
    sTrimVec = np.asarray(nullSummary["sTrimVec"], dtype=np.float64)
    sSparseVec = np.asarray(nullSummary["sSparseVec"], dtype=np.float64)

    # keep null-scale calibration on unfloored residuals when a baseline floor shifts GLS tracks
    useGlsNullAnchors = baselineFloorVal is None
    if useGlsNullAnchors:
        pvSubVec, glsMeanSmSubVec, glsSeSubVec = _extractSubsampledGlsVectors(
            cfg,
            evalStart=evalStart,
            evalEnd=evalEnd,
            stride=stride,
            smoothBins=smoothBins,
            logDivisor=logDivisor,
        )
        bgRepVarCalibVec = cfg["bgRepVarActVec"]
    else:
        pvSubVec = None
        glsMeanSmSubVec = None
        glsSeSubVec = None
        bgRepVarCalibVec = None

    sigOutVec, sharedBgSd, sharedBgIcc = _calibrateNullScalesFromSummary(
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
        bgRepVarActVec=bgRepVarCalibVec,
        bgAutocorrVec=cfg["bgAutocorrVec"],
        glsMeanSmSubVec=glsMeanSmSubVec,
        glsSeSubVec=glsSeSubVec,
    )

    if nSpatialBlocks >= 2:
        # assemble per-block null SDs
        blockSubEdgesVec = np.asarray(nullSummary["blockSubEdgesVec"], dtype=np.int64)
        blockSLowMat = np.asarray(nullSummary["blockSLowMat"], dtype=np.float64)
        blockSTrimMat = np.asarray(nullSummary["blockSTrimMat"], dtype=np.float64)
        blockSSparseMat = np.asarray(nullSummary["blockSSparseMat"], dtype=np.float64)
        blockLogList = []
        for b in range(nSpatialBlocks):
            bValidLen = ((b + 1) * nValid // nSpatialBlocks) - (
                b * nValid // nSpatialBlocks
            )
            bSubStart = int(blockSubEdgesVec[b])
            bSubEnd = int(blockSubEdgesVec[b + 1])
            if bValidLen < 64 or (bSubEnd - bSubStart) < 32:
                continue
            bPvSubVec = pvSubVec[bSubStart:bSubEnd] if pvSubVec is not None else None
            bGlsMeanVec = (
                glsMeanSmSubVec[bSubStart:bSubEnd]
                if glsMeanSmSubVec is not None
                else None
            )
            bGlsSeVec = (
                glsSeSubVec[bSubStart:bSubEnd] if glsSeSubVec is not None else None
            )
            bSigVec, _, _ = _calibrateNullScalesFromSummary(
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
                bgRepVarActVec=bgRepVarCalibVec,
                bgAutocorrVec=cfg["bgAutocorrVec"],
                glsMeanSmSubVec=bGlsMeanVec,
                glsSeSubVec=bGlsSeVec,
            )
            if np.all(bSigVec > 0.0):
                blockLogList.append(np.log(np.maximum(bSigVec, 1.0e-6)))

        if len(blockLogList) >= 2:
            blockLogMat = np.vstack(blockLogList)
            spatialSeVec = np.std(blockLogMat, axis=0, ddof=1) / math.sqrt(
                float(blockLogMat.shape[0])
            )
        else:
            spatialSeVec = np.full(mAct, 0.15, dtype=np.float64)
    else:
        spatialSeVec = np.zeros(mAct, dtype=np.float64)

    baseOut.update(
        {
            "medsVec": medsVec,
            "sigOutVec": sigOutVec,
            "spatialSeVec": spatialSeVec,
            "sharedBackgroundSd": float(sharedBgSd),
            "sharedBackgroundIcc": float(sharedBgIcc),
        }
    )

    rawProbes = nullSummary.get("probeSummaries")
    if rawProbes:
        primaryTileWin = int(nullSummary.get("smoothTileWindow", 0))
        probeOutByWin: dict[int, dict[str, Any]] = {}
        for wKey, pSum in rawProbes.items():
            wInt = int(wKey)
            pTileWin = int(pSum.get("smoothTileWindow", 0))
            sameEffectiveWindow = (wInt == int(cfg["baselineWindowBP"])) or (
                primaryTileWin > 0 and pTileWin == primaryTileWin
            )
            if sameEffectiveWindow and returnSubsampled:
                probeOutByWin[wInt] = {
                    **{k: v for k, v in baseOut.items() if k != "probeSummaries"},
                    "baselineWindowBP": wInt,
                }
                continue
            pStride = int(pSum["stride"])
            pPvSubVec: np.ndarray | None = None
            if useGlsNullAnchors and cfg["priorVarVec"] is not None and logDivisor == 1.0:
                pMask = None if cfg["maskArg"] is None else cfg["maskArg"][evalStart:evalEnd]
                pSeg = cfg["priorVarVec"][evalStart:evalEnd]
                pPvSubVec = (pSeg if pMask is None else pSeg[pMask])[::pStride]
            # use probe window's shifted mean track to capture window-dependent shared background
            pSigVec, pShBgSd, pShBgIcc = _calibrateNullScalesFromSummary(
                np.asarray(pSum["meanSmSubVec"], dtype=np.float64),
                np.asarray(pSum["empCrossVarSubVec"], dtype=np.float64),
                pPvSubVec,
                cfg["scalesActVec"],
                np.asarray(pSum["sLowVec"], dtype=np.float64),
                np.asarray(pSum["sTrimVec"], dtype=np.float64),
                np.asarray(pSum["sSparseVec"], dtype=np.float64),
                smoothBins=int(pSum["smoothBins"]),
                nValid=int(pSum["numValidLoci"]),
                logDivisor=float(pSum["logDivisor"]),
                bgRepVarActVec=bgRepVarCalibVec,
                bgAutocorrVec=cfg["bgAutocorrVec"],
            )
            probeOutByWin[wInt] = {
                "numLoci": int(evalEnd - evalStart),
                "numValidLoci": int(pSum["numValidLoci"]),
                "numReplicates": int(cfg["m"]),
                "numActiveReplicates": int(mAct),
                "activeIdxVec": cfg["activeIdxVec"],
                "stepBP": int(cfg["stepBPVal"]),
                "scaleBP": float(cfg["scaleBPVal"]),
                "baselineWindowBP": wInt,
                "smoothBins": int(pSum["smoothBins"]),
                "smoothTileWindow": pTileWin,
                "applyLog2p1": bool(cfg["applyLog2p1"]),
                "baselineFloor": baselineFloorVal,
                "logDivisor": float(pSum["logDivisor"]),
                "hasVariation": int(pSum["hasVariation"]),
                "zThresholds": cfg["zSortedVec"],
                "minBudget": float(cfg["minBudgetVal"]),
                "maxBudget": float(cfg["maxBudgetVal"]),
                "minLogLikGain": float(cfg["minGainVal"]),
                "minClassSeparation": float(cfg["minSepVal"]),
                "smoothedSubMat": np.asarray(pSum["smoothedSubMat"], dtype=np.float32),
                "medsVec": np.asarray(pSum["medsVec"], dtype=np.float64),
                "sigOutVec": pSigVec,
                "spatialSeVec": spatialSeVec,
                "sharedBackgroundSd": float(pShBgSd),
                "sharedBackgroundIcc": float(pShBgIcc),
            }
        baseOut["probeSummaries"] = probeOutByWin
    return baseOut


def summarizeChromosomeNullScale(
    trackMatrix: np.ndarray,
    *,
    stepBP: int = 50,
    scaleBP: float = _FALLBACK_LENGTH_SCALE_BP,
    scaleMultiplier: float = _DEFAULT_SCALE_MULTIPLIER,
    baselineWindowBP: int | None = None,
    validMask: np.ndarray | None = None,
    applyLog2p1: bool = True,
    zThresholds: Sequence[float] = _DEFAULT_DAWID_SKENE_Z_THRESHOLDS,
    priorVariance: np.ndarray | None = None,
    sampleScales: np.ndarray | None = None,
    deadReplicates: np.ndarray | None = None,
    bgReplicateVar: np.ndarray | None = None,
    bgResidualAutocorr: np.ndarray | None = None,
    glsMean: np.ndarray | None = None,
    glsStandardError: np.ndarray | None = None,
    minBudget: float = _DEFAULT_MIN_BUDGET,
    maxBudget: float = _DEFAULT_MAX_BUDGET,
    minLogLikGain: float = _DEFAULT_MIN_LOG_LIK_GAIN,
    minClassSeparation: float = _DEFAULT_MIN_CLASS_SEPARATION,
    nSpatialBlocks: int = _DEFAULT_SPATIAL_BLOCKS,
    maxSubsample: int = _DEFAULT_BUDGET_SUBSAMPLE,
    probeWindowsBP: Sequence[int] | None = None,
    probeMaxSubsample: int = _DEFAULT_PROBE_MAX_SUBSAMPLE,
    baselineFloor: float | None = None,
) -> dict[str, Any]:
    """Run pass 1 of Dawid-Skene budget estimation."""
    nBlocks = checkInt(nSpatialBlocks, "nSpatialBlocks", minVal=2)
    return _summarizeNullScaleCore(
        trackMatrix,
        stepBP=stepBP,
        scaleBP=scaleBP,
        scaleMultiplier=scaleMultiplier,
        baselineWindowBP=baselineWindowBP,
        validMask=validMask,
        applyLog2p1=applyLog2p1,
        zThresholds=zThresholds,
        priorVariance=priorVariance,
        sampleScales=sampleScales,
        deadReplicates=deadReplicates,
        bgReplicateVar=bgReplicateVar,
        bgResidualAutocorr=bgResidualAutocorr,
        glsMean=glsMean,
        glsStandardError=glsStandardError,
        minBudget=minBudget,
        maxBudget=maxBudget,
        minLogLikGain=minLogLikGain,
        minClassSeparation=minClassSeparation,
        nSpatialBlocks=nBlocks,
        maxSubsample=maxSubsample,
        returnSubsampled=True,
        probeWindowsBP=probeWindowsBP,
        probeMaxSubsample=probeMaxSubsample,
        baselineFloor=baselineFloor,
    )


def summarizeCalibrationBlock(
    trackMatrix: np.ndarray,
    *,
    stepBP: int,
    scaleBP: float,
    baselineWindowBP: int,
    validMask: np.ndarray | None = None,
    interiorStart: int = 0,
    interiorEnd: int | None = None,
    priorDf: float = 10.0,
    minEffect: float | None = None,
    applyLog2p1: bool = True,
    zThresholds: Sequence[float] = _DEFAULT_DAWID_SKENE_Z_THRESHOLDS,
    scoreMode: str = _DEFAULT_SCORE_MODE,
    baselineFloor: float | None = None,
) -> dict[str, Any]:
    """Run the GLS and null-scale estimator on the edge-free interior of a 4w calibration block."""
    arrMat = check2dMatrix(
        trackMatrix,
        "trackMatrix",
        dtype=None,
        allowEmpty=False,
        minRows=3,
    )
    m = int(arrMat.shape[0])
    nBlock = int(arrMat.shape[1])
    iStart = checkInt(interiorStart, "interiorStart", minVal=0, maxVal=nBlock)
    iEnd = (
        nBlock
        if interiorEnd is None
        else checkInt(interiorEnd, "interiorEnd", minVal=iStart, maxVal=nBlock)
    )
    validMaskArr = checkBoolMask(
        validMask,
        expectedLen=nBlock,
        name="validMask",
        allowNone=True,
    )
    applyLog2p1Val = checkBool(applyLog2p1, "applyLog2p1")
    baselineFloorVal: float | None = None
    if baselineFloor is not None:
        baselineFloorVal = checkFloat(
            baselineFloor,
            "baselineFloor",
            minVal=0.0 if applyLog2p1Val else None,
        )
    interiorMask = np.zeros(nBlock, dtype=bool)
    interiorMask[iStart:iEnd] = True
    evalMask = interiorMask if validMaskArr is None else (validMaskArr & interiorMask)
    nEvalValid = int(np.count_nonzero(evalMask))
    if nEvalValid < 16:
        return {
            "valid": False,
            "numReplicates": m,
            "numActiveReplicates": m,
            "activeIdxVec": np.arange(m, dtype=np.int64),
            "numValidLoci": nEvalValid,
            "baselineWindowBP": int(baselineWindowBP),
            "baselineFloor": baselineFloorVal,
            "sigOutVec": np.zeros(m, dtype=np.float64),
            "sharedBackgroundSd": 0.0,
            "sharedBackgroundIcc": 0.0,
            "hasVariation": 0,
        }

    # detrend across the full 4w block and fit GLS strictly on the edge-free interior
    _, scoreDetails = score_loci_wls(
        arrMat,
        interval_bp=stepBP,
        prior_df=priorDf,
        min_effect=minEffect,
        valid_mask=validMaskArr,
        eval_mask=evalMask,
        baseline_window_bp=baselineWindowBP,
        return_details=True,
        applyLog2p1=applyLog2p1Val,
        baselineFloor=baselineFloorVal,
        scoreMode=scoreMode,
    )
    summary = _summarizeNullScaleCore(
        arrMat,
        stepBP=stepBP,
        scaleBP=scaleBP,
        scaleMultiplier=_DEFAULT_SCALE_MULTIPLIER,
        baselineWindowBP=baselineWindowBP,
        validMask=validMaskArr,
        applyLog2p1=applyLog2p1Val,
        zThresholds=zThresholds,
        priorVariance=scoreDetails["prior_variance"],
        sampleScales=scoreDetails["sample_scales"],
        deadReplicates=scoreDetails["dead_replicates"],
        bgReplicateVar=scoreDetails["bgReplicateVarVec"],
        bgResidualAutocorr=scoreDetails["bgResidualAutocorrVec"],
        glsMean=scoreDetails["mean"],
        glsStandardError=scoreDetails["standard_error"],
        minBudget=_DEFAULT_MIN_BUDGET,
        maxBudget=_DEFAULT_MAX_BUDGET,
        minLogLikGain=_DEFAULT_MIN_LOG_LIK_GAIN,
        minClassSeparation=_DEFAULT_MIN_CLASS_SEPARATION,
        nSpatialBlocks=0,
        maxSubsample=_DEFAULT_BUDGET_SUBSAMPLE,
        returnSubsampled=False,
        interiorStart=iStart,
        interiorEnd=iEnd,
        baselineFloor=baselineFloorVal,
    )
    sigOutVec = np.asarray(summary["sigOutVec"], dtype=np.float64)
    activeIdxVec = np.asarray(summary["activeIdxVec"], dtype=np.int64)
    isValid = (
        int(summary["numValidLoci"]) >= 16
        and int(summary["hasVariation"]) != 0
        and activeIdxVec.size >= 3
        and bool(np.all(np.isfinite(sigOutVec) & (sigOutVec > 0.0)))
    )
    return {
        "valid": bool(isValid),
        "numReplicates": int(summary["numReplicates"]),
        "numActiveReplicates": int(summary["numActiveReplicates"]),
        "activeIdxVec": activeIdxVec,
        "numValidLoci": int(summary["numValidLoci"]),
        "baselineWindowBP": int(summary["baselineWindowBP"]),
        "baselineFloor": summary["baselineFloor"],
        "smoothBins": int(summary["smoothBins"]),
        "sigOutVec": sigOutVec,
        "sharedBackgroundSd": float(summary["sharedBackgroundSd"]),
        "sharedBackgroundIcc": float(summary["sharedBackgroundIcc"]),
        "hasVariation": int(summary["hasVariation"]),
    }


def aggregateBlockPrior(
    blockSummaries: Sequence[Mapping[str, Any]],
) -> dict[str, Any]:
    """Aggregate 4w calibration blocks into genome-wide null center, dispersion, and shared ICC."""
    validBlocks = [
        st
        for st in blockSummaries
        if bool(st.get("valid", False))
        and int(st.get("numValidLoci", 0)) >= 16
        and int(st.get("hasVariation", 0)) != 0
        and np.asarray(st["activeIdxVec"], dtype=np.int64).size >= 3
        and bool(np.all(np.asarray(st["sigOutVec"], dtype=np.float64) > 0.0))
    ]
    nTotal = len(blockSummaries)
    nValid = len(validBlocks)
    if nValid == 0:
        return {
            "valid": False,
            "numBlocks": int(nTotal),
            "numValidBlocks": 0,
            "gwLogSigVec": None,
            "gwNullSds": [],
            "blockDispersion": 0.0,
            "sharedBackgroundIcc": None,
            "sharedBackgroundSdMedian": 0.0,
            "baselineWindowBP": (
                int(blockSummaries[0]["baselineWindowBP"])
                if nTotal > 0 and "baselineWindowBP" in blockSummaries[0]
                else None
            ),
        }

    mFull = max(int(st["numReplicates"]) for st in validBlocks)
    logSigMat = np.full((nValid, mFull), np.nan, dtype=np.float64)
    iccVec = np.empty(nValid, dtype=np.float64)
    shBgSdVec = np.empty(nValid, dtype=np.float64)
    for bIdx, st in enumerate(validBlocks):
        actIdxVec = np.asarray(st["activeIdxVec"], dtype=np.int64)
        sigVec = np.asarray(st["sigOutVec"], dtype=np.float64)
        logSigMat[bIdx, actIdxVec] = np.log(sigVec)
        iccVec[bIdx] = float(st.get("sharedBackgroundIcc", 0.0))
        shBgSdVec[bIdx] = float(st.get("sharedBackgroundSd", 0.0))

    hasObsColVec = np.any(np.isfinite(logSigMat), axis=0)
    gwLogSigVec = np.full(mFull, np.nan, dtype=np.float64)
    if np.any(hasObsColVec):
        gwLogSigVec[hasObsColVec] = np.nanmedian(logSigMat[:, hasObsColVec], axis=0)

    diffMat = logSigMat - gwLogSigVec[None, :]
    blockDevVec = np.nanmean(diffMat, axis=1)
    finiteDevVec = blockDevVec[np.isfinite(blockDevVec)]
    blockDispersion = (
        float(_MAD_TO_SD * np.median(np.abs(finiteDevVec)))
        if finiteDevVec.size >= 2
        else 0.0
    )
    sharedBgIcc = float(np.clip(np.median(iccVec), 0.0, 1.0))

    return {
        "valid": True,
        "numBlocks": int(nTotal),
        "numValidBlocks": int(nValid),
        "gwLogSigVec": gwLogSigVec,
        "gwNullSds": [
            float(math.exp(x)) if np.isfinite(x) else float("nan")
            for x in gwLogSigVec
        ],
        "blockDispersion": float(blockDispersion),
        "sharedBackgroundIcc": float(sharedBgIcc),
        "sharedBackgroundSdMedian": float(np.median(shBgSdVec)),
        "baselineWindowBP": int(validBlocks[0]["baselineWindowBP"]),
    }


def moderateChromosomeNullScales(
    chromSummaries: Mapping[str, Mapping[str, Any]],
    *,
    priorDf: float = _DEFAULT_EB_PRIOR_DF,
    blockPrior: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    r"""Moderate per-chromosome log null SDs toward a genome-wide replicate baseline.

    For each active chromosome :math:`c`, let :math:`\bar{d}_c` be its mean log-scale
    deviation from the genome-wide replicate baseline (from 4w calibration blocks when
    provided, or the cross-chromosome median otherwise) and fit the hierarchical model:

    .. math::

       \bar{d}_c \mid \delta_c \sim \mathcal{N}(\delta_c, s_{\mathrm{eff}, c}^2), \qquad
       \delta_c \sim t_\nu(0, \tau^2),

    where :math:`\nu = \text{priorDf}` (default Cauchy, :math:`\nu = 1`),
    :math:`\tau` is estimated by marginal maximum likelihood, and

    .. math::

       s_{\mathrm{eff}, c} = \sqrt{\mathrm{SE}_{\mathrm{sp}, c}^2 + \mathrm{SE}_{\mathrm{rep}, c}^2 + \hat{\sigma}_{\mathrm{auto}}^2}

    combines sampling SE with autosomal biological dispersion. Moderated null scales
    apply the shift :math:`\hat{\delta}_c = \mathbb{E}[\delta_c \mid \bar{d}_c]` to the
    genome-wide log replicate baseline.
    """
    priorDfVal = checkFloat(priorDf, "priorDf", minVal=0.0, minStrict=True)

    chromKeys = list(chromSummaries.keys())
    nC = len(chromKeys)
    if nC == 0:
        return {
            "tauPrior": 0.0,
            "autosomalDispersion": 0.0,
            "moderationApplied": False,
            "usedBlockPrior": False,
            "perChrom": {},
        }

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

    hasBlockPrior = (
        blockPrior is not None
        and bool(blockPrior.get("valid", False))
        and blockPrior.get("gwLogSigVec") is not None
    )
    gwLogSigVec = np.full(mFull, np.nan, dtype=np.float64)
    blockDispersion = 0.0
    if hasBlockPrior and blockPrior is not None:
        priorVec = np.asarray(blockPrior["gwLogSigVec"], dtype=np.float64)
        if priorVec.ndim == 1 and priorVec.size == mFull and np.any(np.isfinite(priorVec)):
            gwLogSigVec[:] = priorVec
            blockDispersion = max(0.0, float(blockPrior.get("blockDispersion", 0.0)))
        else:
            hasBlockPrior = False

    minActiveChroms = 1 if hasBlockPrior else 2
    if activeChromIdxVec.size < minActiveChroms:
        return {
            "tauPrior": 0.0,
            "autosomalDispersion": float(blockDispersion),
            "moderationApplied": False,
            "usedBlockPrior": bool(hasBlockPrior),
            "perChrom": {
                c: {
                    "sigModeratedVec": np.asarray(
                        chromSummaries[c]["sigOutVec"], dtype=np.float64
                    ),
                    "sigPooledVec": np.asarray(
                        chromSummaries[c]["sigOutVec"], dtype=np.float64
                    ),
                    "dBar": 0.0,
                    "repSE": 0.0,
                    "spSE": 0.0,
                    "combSE": 0.0,
                    "effSE": 0.0,
                    "dHat": 0.0,
                }
                for c in chromKeys
            },
        }

    # coordinate-wise robust median tolerates dead replicates on individual or all chromosomes
    activeLogMat = logSigMat[activeChromIdxVec, :]
    missingPriorColVec = ~np.isfinite(gwLogSigVec)
    if np.any(missingPriorColVec):
        hasObsColVec = np.any(np.isfinite(activeLogMat[:, missingPriorColVec]), axis=0)
        fillColsVec = np.flatnonzero(missingPriorColVec)[hasObsColVec]
        if fillColsVec.size > 0:
            gwLogSigVec[fillColsVec] = np.nanmedian(activeLogMat[:, fillColsVec], axis=0)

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

    # absorb typical diploid autosomal spread into observation SE so autosomes pool while ploidy outliers survive
    if activeChromIdxVec.size >= 4:
        sigmaAuto = float(
            _MAD_TO_SD * np.median(np.abs(dBarVec[activeChromIdxVec]))
        )
    elif hasBlockPrior:
        sigmaAuto = float(blockDispersion)
    else:
        sigmaAuto = 0.0

    effSeVec = np.hypot(combSeVec, sigmaAuto)
    tauPrior = _fitHeavyTailPriorScale(
        dBarVec[activeChromIdxVec],
        np.maximum(effSeVec[activeChromIdxVec], 1.0e-4),
        priorDf=priorDfVal,
        allowSingle=hasBlockPrior,
    )

    perChromOut: dict[str, dict[str, Any]] = {}
    for idx, c in enumerate(chromKeys):
        st = chromSummaries[c]
        rawSigVec = np.asarray(st["sigOutVec"], dtype=np.float64)
        if not activeChromMaskVec[idx]:
            perChromOut[c] = {
                "sigModeratedVec": rawSigVec,
                "sigPooledVec": rawSigVec,
                "dBar": 0.0,
                "repSE": 0.0,
                "spSE": 0.0,
                "combSE": 0.0,
                "effSE": 0.0,
                "dHat": 0.0,
            }
            continue
        actIdxVec = np.asarray(st["activeIdxVec"], dtype=np.int64)
        dHat = _studentTPriorPosteriorMean(
            float(dBarVec[idx]),
            max(float(effSeVec[idx]), 1.0e-4),
            tauPrior,
            priorDf=priorDfVal,
        )
        rawLogVec = np.log(np.maximum(rawSigVec, 1.0e-6))
        gwActVec = gwLogSigVec[actIdxVec]
        baseVec = np.where(np.isfinite(gwActVec), gwActVec, rawLogVec)
        sigPooledVec = np.maximum(np.exp(baseVec), 1.0e-3)
        sigModeratedVec = np.maximum(np.exp(baseVec + dHat), 1.0e-3)
        perChromOut[c] = {
            "sigModeratedVec": sigModeratedVec,
            "sigPooledVec": sigPooledVec,
            "dBar": float(dBarVec[idx]),
            "repSE": float(repSeVec[idx]),
            "spSE": float(spSeChromVec[idx]),
            "combSE": float(combSeVec[idx]),
            "effSE": float(effSeVec[idx]),
            "dHat": float(dHat),
        }

    return {
        "tauPrior": float(tauPrior),
        "autosomalDispersion": float(sigmaAuto),
        "moderationApplied": True,
        "usedBlockPrior": bool(hasBlockPrior),
        "perChrom": perChromOut,
    }


def finalizeChromosomeBudgets(
    chromSummaries: Mapping[str, Mapping[str, Any]],
    *,
    priorDf: float = _DEFAULT_EB_PRIOR_DF,
    blockPrior: Mapping[str, Any] | None = None,
) -> dict[str, dict[str, Any]]:
    """Finalize per-chromosome Dawid-Skene budgets from pass-1 summaries with Cauchy EB null scales.

    Moderates chromosome null SDs across active chromosomes via `moderateChromosomeNullScales`,
    applies the closed-form shared-background ICC threshold shift z_eff = z * sqrt(1 + rho_bg),
    and runs pass-2 Binomial EM directly on each chromosome's cached subsampled detrended matrix.
    """
    ebFit = moderateChromosomeNullScales(
        chromSummaries,
        priorDf=priorDf,
        blockPrior=blockPrior,
    )
    tauPrior = float(ebFit["tauPrior"])
    sigmaAuto = float(ebFit["autosomalDispersion"])
    moderationApplied = bool(ebFit["moderationApplied"])
    usedBlockPrior = bool(ebFit["usedBlockPrior"])

    if (
        blockPrior is not None
        and bool(blockPrior.get("valid", False))
        and blockPrior.get("sharedBackgroundIcc") is not None
    ):
        rhoBg = float(np.clip(float(blockPrior["sharedBackgroundIcc"]), 0.0, 1.0))
    else:
        activeIccs = [
            float(st.get("sharedBackgroundIcc", 0.0))
            for st in chromSummaries.values()
            if int(st["numValidLoci"]) >= 16 and int(st["hasVariation"]) != 0
        ]
        rhoBg = (
            float(np.clip(np.median(activeIccs), 0.0, 1.0))
            if activeIccs
            else 0.0
        )
    iccShiftScale = math.sqrt(1.0 + rhoBg)

    outByChrom: dict[str, dict[str, Any]] = {}
    for chrom, st in chromSummaries.items():
        zSortedVec = np.asarray(st["zThresholds"], dtype=np.float64)
        zEffVec = zSortedVec * iccShiftScale
        nZ = int(zSortedVec.size)
        nLoci = int(st["numLoci"])
        nValid = int(st["numValidLoci"])
        ebC = ebFit["perChrom"][chrom]
        sigModVec = np.asarray(ebC["sigModeratedVec"], dtype=np.float64)
        sigPooledVec = np.asarray(ebC["sigPooledVec"], dtype=np.float64)
        rawSigVec = np.asarray(st["sigOutVec"], dtype=np.float64)
        baselineWindowBP = int(
            st.get(
                "baselineWindowBP",
                _resolveBaselineWindowBP(
                    float(st["scaleBP"]),
                    _DEFAULT_SCALE_MULTIPLIER,
                    stepBP=int(st["stepBP"]),
                ),
            )
        )

        if nValid < 16:
            zeroList = [0.0] * nZ
            outByChrom[chrom] = {
                "budgetMethod": "dawid_skene_binomial",
                "budgetFraction": 0.0,
                "pooledBudgetFraction": 0.0,
                "unmoderatedBudgetFraction": 0.0,
                "validFraction": float(nValid / nLoci) if nLoci > 0 else 0.0,
                "numLoci": nLoci,
                "numValidLoci": nValid,
                "numReplicates": int(st["numReplicates"]),
                "numActiveReplicates": int(st["numActiveReplicates"]),
                "stepBP": int(st["stepBP"]),
                "scaleBP": float(st["scaleBP"]),
                "baselineWindowBP": baselineWindowBP,
                "smoothBins": int(st["smoothBins"]),
                "applyLog2p1": bool(st["applyLog2p1"]),
                "baselineFloor": st.get("baselineFloor"),
                "logDivisor": float(st["logDivisor"]),
                "zThresholds": tuple(float(z) for z in zSortedVec),
                "effectiveZThresholds": tuple(float(z) for z in zEffVec),
                "thresholdBudgets": zeroList,
                "pooledThresholdBudgets": list(zeroList),
                "thresholdPi1": list(zeroList),
                "thresholdP0": list(zeroList),
                "thresholdP1": list(zeroList),
                "thresholdLogLikGain": list(zeroList),
                "sharedBackgroundSd": 0.0,
                "sharedBackgroundIcc": float(rhoBg),
                "replicateNullSds": [0.0] * int(st["numActiveReplicates"]),
                "rawReplicateNullSds": [0.0] * int(st["numActiveReplicates"]),
                "ebModerationApplied": moderationApplied,
                "ebUsedBlockPrior": usedBlockPrior,
                "ebNullScaleTau": tauPrior,
                "ebAutosomalDispersion": sigmaAuto,
                "ebLogNullShiftRaw": 0.0,
                "ebLogNullShiftPost": 0.0,
                "ebSpatialSe": 0.0,
                "ebReplicateSe": 0.0,
                "ebCombinedSe": 0.0,
                "ebEffectiveSe": 0.0,
            }
            continue

        medsVec = np.asarray(st["medsVec"], dtype=np.float64)
        if st.get("baselineFloor") is not None:
            medsVec = np.maximum(medsVec, 0.0)
        threshMat = medsVec[None, :] + zEffVec[:, None] * sigModVec[None, :]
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
        if np.allclose(sigPooledVec, sigModVec, rtol=0.0, atol=1.0e-12):
            pooledBudgetFraction = float(core["budgetFraction"])
            pooledThresholdBudgets = list(core["thresholdBudgets"])
        else:
            pooledThreshMat = (
                medsVec[None, :] + zEffVec[:, None] * sigPooledVec[None, :]
            )
            pooledCore = _budget.fitDawidSkeneFromSubsampledC(
                st["smoothedSubMat"],
                pooledThreshMat,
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
            pooledBudgetFraction = float(pooledCore["budgetFraction"])
            pooledThresholdBudgets = list(pooledCore["thresholdBudgets"])

        if np.allclose(rawSigVec, sigModVec, rtol=0.0, atol=1.0e-12):
            unmoderatedBudgetFraction = float(core["budgetFraction"])
        elif np.allclose(rawSigVec, sigPooledVec, rtol=0.0, atol=1.0e-12):
            unmoderatedBudgetFraction = float(pooledBudgetFraction)
        else:
            rawThreshMat = medsVec[None, :] + zEffVec[:, None] * rawSigVec[None, :]
            rawCore = _budget.fitDawidSkeneFromSubsampledC(
                st["smoothedSubMat"],
                rawThreshMat,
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
            unmoderatedBudgetFraction = float(rawCore["budgetFraction"])

        outByChrom[chrom] = {
            "budgetMethod": "dawid_skene_binomial",
            "budgetFraction": float(core["budgetFraction"]),
            "pooledBudgetFraction": pooledBudgetFraction,
            "unmoderatedBudgetFraction": unmoderatedBudgetFraction,
            "validFraction": float(core["validFraction"]),
            "numLoci": int(core["numLoci"]),
            "numValidLoci": int(core["numValidLoci"]),
            "numReplicates": int(core["numReplicates"]),
            "numActiveReplicates": int(core["numActiveReplicates"]),
            "stepBP": int(st["stepBP"]),
            "scaleBP": float(st["scaleBP"]),
            "baselineWindowBP": baselineWindowBP,
            "smoothBins": int(core["smoothBins"]),
            "applyLog2p1": bool(st["applyLog2p1"]),
            "baselineFloor": st.get("baselineFloor"),
            "logDivisor": float(st["logDivisor"]),
            "zThresholds": tuple(float(z) for z in zSortedVec),
            "effectiveZThresholds": tuple(float(z) for z in zEffVec),
            "thresholdBudgets": list(core["thresholdBudgets"]),
            "pooledThresholdBudgets": pooledThresholdBudgets,
            "thresholdPi1": list(core["thresholdPi1"]),
            "thresholdP0": list(core["thresholdP0"]),
            "thresholdP1": list(core["thresholdP1"]),
            "thresholdLogLikGain": list(core["thresholdLogLikGain"]),
            "sharedBackgroundSd": float(st["sharedBackgroundSd"]),
            "sharedBackgroundIcc": float(rhoBg),
            "replicateNullSds": [float(s) for s in sigModVec],
            "rawReplicateNullSds": [float(s) for s in rawSigVec],
            "ebModerationApplied": moderationApplied,
            "ebUsedBlockPrior": usedBlockPrior,
            "ebNullScaleTau": tauPrior,
            "ebAutosomalDispersion": sigmaAuto,
            "ebLogNullShiftRaw": float(ebC["dBar"]),
            "ebLogNullShiftPost": float(ebC["dHat"]),
            "ebSpatialSe": float(ebC["spSE"]),
            "ebReplicateSe": float(ebC["repSE"]),
            "ebCombinedSe": float(ebC["combSE"]),
            "ebEffectiveSe": float(ebC["effSE"]),
        }

    return outByChrom


def finalizeProbeWindowBudgets(
    chromSummaries: Mapping[str, Mapping[str, Any]],
    probeWindowsBP: Sequence[int],
    *,
    priorDf: float = _DEFAULT_EB_PRIOR_DF,
    primaryBlockPrior: Mapping[str, Any] | None = None,
    primaryWindowBP: int | None = None,
) -> dict[int, dict[str, dict[str, Any]]]:
    """Run Dawid-Skene budget finalization across chromosomes for each probed baseline window."""
    outByWindow: dict[int, dict[str, dict[str, Any]]] = {}
    for rawWin in probeWindowsBP:
        wVal = checkInt(rawWin, "probeWindowsBP", minVal=1)
        if wVal in outByWindow:
            continue
        perChromProbe: dict[str, Mapping[str, Any]] = {}
        for chrom, st in chromSummaries.items():
            probes = st.get("probeSummaries")
            if isinstance(probes, Mapping) and wVal in probes:
                perChromProbe[chrom] = probes[wVal]
            elif int(st.get("baselineWindowBP", -1)) == wVal:
                perChromProbe[chrom] = st
        if not perChromProbe:
            continue
        hasValidPrior = (
            primaryBlockPrior is not None
            and bool(primaryBlockPrior.get("valid", False))
        )
        sameEffectiveTiles = all(
            int(perChromProbe[c].get("smoothTileWindow", -1)) > 0
            and int(perChromProbe[c].get("smoothTileWindow", -1))
            == int(chromSummaries[c].get("smoothTileWindow", -2))
            for c in perChromProbe
        )
        if hasValidPrior and (
            (primaryWindowBP is not None and wVal == int(primaryWindowBP))
            or sameEffectiveTiles
        ):
            bpArg: Mapping[str, Any] | None = primaryBlockPrior
        elif hasValidPrior and primaryBlockPrior is not None:
            # shift genome-wide block prior by empirical per-replicate probe-vs-primary log-scale ratio
            baseGwLogVec = np.asarray(primaryBlockPrior["gwLogSigVec"], dtype=np.float64)
            mPrior = int(baseGwLogVec.size)
            shiftMat = np.full((len(perChromProbe), mPrior), np.nan, dtype=np.float64)
            probeIccs: list[float] = []
            for rowIdx, chrom in enumerate(perChromProbe):
                pSt = perChromProbe[chrom]
                bSt = chromSummaries[chrom]
                pSig = np.asarray(pSt["sigOutVec"], dtype=np.float64)
                bSig = np.asarray(bSt["sigOutVec"], dtype=np.float64)
                actIdx = np.asarray(pSt["activeIdxVec"], dtype=np.int64)
                validCols = (
                    (actIdx >= 0)
                    & (actIdx < mPrior)
                    & np.isfinite(pSig)
                    & np.isfinite(bSig)
                    & (pSig > 1.0e-12)
                    & (bSig > 1.0e-12)
                )
                if np.any(validCols):
                    shiftMat[rowIdx, actIdx[validCols]] = np.log(pSig[validCols]) - np.log(
                        bSig[validCols]
                    )
                iccVal = float(pSt.get("sharedBackgroundIcc", 0.0))
                if np.isfinite(iccVal) and iccVal >= 0.0:
                    probeIccs.append(iccVal)
            deltaLogVec = np.zeros(mPrior, dtype=np.float64)
            for colIdx in range(mPrior):
                colVals = shiftMat[:, colIdx]
                finVals = colVals[np.isfinite(colVals)]
                if finVals.size > 0:
                    deltaLogVec[colIdx] = float(np.median(finVals))
            shiftedGwLogVec = baseGwLogVec + deltaLogVec
            bpArg = {
                **primaryBlockPrior,
                "gwLogSigVec": shiftedGwLogVec,
                "gwNullSds": np.exp(shiftedGwLogVec).tolist(),
                "sharedBackgroundIcc": (
                    float(np.median(probeIccs))
                    if probeIccs
                    else float(primaryBlockPrior.get("sharedBackgroundIcc", 0.0))
                ),
            }
        else:
            bpArg = None
        outByWindow[wVal] = finalizeChromosomeBudgets(
            perChromProbe,
            priorDf=priorDf,
            blockPrior=bpArg,
        )
    return outByWindow


def estimateDawidSkeneBudget(
    trackMatrix: np.ndarray,
    *,
    stepBP: int = 50,
    scaleBP: float = _FALLBACK_LENGTH_SCALE_BP,
    scaleMultiplier: float = _DEFAULT_SCALE_MULTIPLIER,
    baselineWindowBP: int | None = None,
    validMask: np.ndarray | None = None,
    applyLog2p1: bool = True,
    zThresholds: Sequence[float] = _DEFAULT_DAWID_SKENE_Z_THRESHOLDS,
    priorVariance: np.ndarray | None = None,
    sampleScales: np.ndarray | None = None,
    deadReplicates: np.ndarray | None = None,
    bgReplicateVar: np.ndarray | None = None,
    bgResidualAutocorr: np.ndarray | None = None,
    glsMean: np.ndarray | None = None,
    glsStandardError: np.ndarray | None = None,
    minBudget: float = _DEFAULT_MIN_BUDGET,
    maxBudget: float = _DEFAULT_MAX_BUDGET,
    minLogLikGain: float = _DEFAULT_MIN_LOG_LIK_GAIN,
    minClassSeparation: float = _DEFAULT_MIN_CLASS_SEPARATION,
    returnDetails: bool = False,
    baselineFloor: float | None = None,
) -> float | tuple[float, dict[str, Any]]:
    """Estimate chromosome peak occupancy via variance-anchored Dawid-Skene Binomial EM.

    Used for single-chromosome calibration of the DP selection budget. Combines per-replicate
    GLS variance with shared genomic background variance from the lower bulk of the
    detrended signal to set ICC-adjusted thresholds med_a + z * sqrt(1 + rho_bg) * sigma_a,
    then fits the two-class Binomial mixture P(K = k) = (1 - pi1) Binom(m, p0) + pi1 Binom(m, p1)
    over active replicates. Non-degenerate estimates are bounded to [minBudget, maxBudget],
    while empty, constant, or all-zero tracks return 0.0.
    """
    returnDetailsVal = checkBool(returnDetails, "returnDetails")

    cfg = _validateDawidSkeneInputs(
        trackMatrix,
        stepBP=stepBP,
        scaleBP=scaleBP,
        scaleMultiplier=scaleMultiplier,
        baselineWindowBP=baselineWindowBP,
        validMask=validMask,
        applyLog2p1=applyLog2p1,
        zThresholds=zThresholds,
        priorVariance=priorVariance,
        sampleScales=sampleScales,
        deadReplicates=deadReplicates,
        bgReplicateVar=bgReplicateVar,
        bgResidualAutocorr=bgResidualAutocorr,
        glsMean=glsMean,
        glsStandardError=glsStandardError,
        minBudget=minBudget,
        maxBudget=maxBudget,
        minLogLikGain=minLogLikGain,
        minClassSeparation=minClassSeparation,
        baselineFloor=baselineFloor,
    )
    zSortedVec = cfg["zSortedVec"]
    nZ = int(zSortedVec.size)
    baselineFloorVal = cfg["baselineFloor"]

    nullSummary = _budget.summarizeDawidSkeneNullC(
        cfg["arrMat"],
        cfg["maskArg"],
        cfg["activeIdxVec"],
        cfg["stepBPVal"],
        cfg["scaleBPVal"],
        1 if cfg["applyLog2p1"] else 0,
        cfg["baselineWindowBP"],
        cfg["soloTailZ"],
        cfg["soloTailAlpha"],
        applyBaselineFloor=1 if baselineFloorVal is not None else 0,
        baselineFloor=0.0 if baselineFloorVal is None else float(baselineFloorVal),
    )
    nValid = int(nullSummary["numValidLoci"])
    smoothBins = int(nullSummary["smoothBins"])
    logDivisor = float(nullSummary["logDivisor"])

    if nValid < 16:
        if not returnDetailsVal:
            return 0.0
        zeroList = [0.0] * nZ
        return 0.0, {
            "budgetMethod": "dawid_skene_binomial",
            "budgetFraction": 0.0,
            "pooledBudgetFraction": 0.0,
            "validFraction": float(nValid / cfg["n"]),
            "numLoci": int(cfg["n"]),
            "numValidLoci": int(nValid),
            "numReplicates": int(cfg["m"]),
            "numActiveReplicates": int(cfg["mAct"]),
            "stepBP": int(cfg["stepBPVal"]),
            "scaleBP": float(cfg["scaleBPVal"]),
            "baselineWindowBP": int(cfg["baselineWindowBP"]),
            "smoothBins": int(smoothBins),
            "applyLog2p1": bool(cfg["applyLog2p1"]),
            "baselineFloor": baselineFloorVal,
            "logDivisor": float(logDivisor),
            "zThresholds": tuple(float(z) for z in zSortedVec),
            "effectiveZThresholds": tuple(float(z) for z in zSortedVec),
            "thresholdBudgets": zeroList,
            "pooledThresholdBudgets": list(zeroList),
            "thresholdPi1": list(zeroList),
            "thresholdP0": list(zeroList),
            "thresholdP1": list(zeroList),
            "thresholdLogLikGain": list(zeroList),
            "sharedBackgroundSd": 0.0,
            "sharedBackgroundIcc": 0.0,
            "replicateNullSds": [0.0] * int(cfg["mAct"]),
        }

    stride = int(nullSummary["stride"])
    meanSmSubVec = np.asarray(nullSummary["meanSmSubVec"], dtype=np.float64)
    empCrossVarSubVec = np.asarray(nullSummary["empCrossVarSubVec"], dtype=np.float64)
    medsVec = np.asarray(nullSummary["medsVec"], dtype=np.float64)
    sLowVec = np.asarray(nullSummary["sLowVec"], dtype=np.float64)
    sTrimVec = np.asarray(nullSummary["sTrimVec"], dtype=np.float64)
    sSparseVec = np.asarray(nullSummary["sSparseVec"], dtype=np.float64)

    # keep null-scale calibration on unfloored residuals when a baseline floor shifts GLS tracks
    if baselineFloorVal is None:
        pvSubVec, glsMeanSmSubVec, glsSeSubVec = _extractSubsampledGlsVectors(
            cfg,
            evalStart=0,
            evalEnd=int(cfg["n"]),
            stride=stride,
            smoothBins=smoothBins,
            logDivisor=logDivisor,
        )
        bgRepVarCalibVec = cfg["bgRepVarActVec"]
    else:
        pvSubVec = None
        glsMeanSmSubVec = None
        glsSeSubVec = None
        bgRepVarCalibVec = None

    sigOutVec, sharedBgSd, sharedBgIcc = _calibrateNullScalesFromSummary(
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
        bgRepVarActVec=bgRepVarCalibVec,
        bgAutocorrVec=cfg["bgAutocorrVec"],
        glsMeanSmSubVec=glsMeanSmSubVec,
        glsSeSubVec=glsSeSubVec,
    )
    zEffVec = zSortedVec * math.sqrt(1.0 + sharedBgIcc)
    if baselineFloorVal is not None:
        medsVec = np.maximum(medsVec, 0.0)
    threshMat = medsVec[None, :] + zEffVec[:, None] * sigOutVec[None, :]

    core = _budget.fitDawidSkeneThresholdsC(
        cfg["arrMat"],
        cfg["maskArg"],
        cfg["activeIdxVec"],
        threshMat,
        cfg["stepBPVal"],
        cfg["scaleBPVal"],
        1 if cfg["applyLog2p1"] else 0,
        cfg["baselineWindowBP"],
        logDivisor=logDivisor,
        minBudget=cfg["minBudgetVal"],
        maxBudget=cfg["maxBudgetVal"],
        minLogLikGain=cfg["minGainVal"],
        minClassSeparation=cfg["minSepVal"],
        applyBaselineFloor=1 if baselineFloorVal is not None else 0,
        baselineFloor=0.0 if baselineFloorVal is None else float(baselineFloorVal),
    )
    budgetFraction = float(core["budgetFraction"])
    if not returnDetailsVal:
        return budgetFraction

    details: dict[str, Any] = {
        "budgetMethod": "dawid_skene_binomial",
        "budgetFraction": budgetFraction,
        "pooledBudgetFraction": budgetFraction,
        "validFraction": float(core["validFraction"]),
        "numLoci": int(core["numLoci"]),
        "numValidLoci": int(core["numValidLoci"]),
        "numReplicates": int(core["numReplicates"]),
        "numActiveReplicates": int(core["numActiveReplicates"]),
        "stepBP": int(cfg["stepBPVal"]),
        "scaleBP": float(cfg["scaleBPVal"]),
        "baselineWindowBP": int(cfg["baselineWindowBP"]),
        "smoothBins": int(core["smoothBins"]),
        "applyLog2p1": bool(cfg["applyLog2p1"]),
        "baselineFloor": baselineFloorVal,
        "logDivisor": float(logDivisor),
        "zThresholds": tuple(float(z) for z in zSortedVec),
        "effectiveZThresholds": tuple(float(z) for z in zEffVec),
        "thresholdBudgets": list(core["thresholdBudgets"]),
        "pooledThresholdBudgets": list(core["thresholdBudgets"]),
        "thresholdPi1": list(core["thresholdPi1"]),
        "thresholdP0": list(core["thresholdP0"]),
        "thresholdP1": list(core["thresholdP1"]),
        "thresholdLogLikGain": list(core["thresholdLogLikGain"]),
        "sharedBackgroundSd": float(sharedBgSd),
        "sharedBackgroundIcc": float(sharedBgIcc),
        "replicateNullSds": [float(s) for s in sigOutVec],
    }
    return budgetFraction, details
