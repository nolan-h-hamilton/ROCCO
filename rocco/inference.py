r"""
ROCCO: Inference
==================================================================================

Functions for scoring loci and estimating chromosome-specific peak budgets.
"""

from __future__ import annotations

from collections.abc import Callable, Iterable, Mapping, Sequence
import logging
import math
from typing import Any, Dict, Tuple

import numpy as np
from scipy import stats

from . import _budget, _cOrderStats, _gls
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
    _DEFAULT_PRIOR_BLOCK_COUNT,
    _DEFAULT_PROBE_MAX_SUBSAMPLE,
    _DEFAULT_SCALE_MULTIPLIER,
    _DEFAULT_SCORE_COMPOSITE_THRESHOLD,
    _DEFAULT_SCORE_COMPOSITE_WEIGHTS,
    _DEFAULT_SCORE_MODE,
    _DEFAULT_SCORE_PROB_THRESHOLD,
    _DEFAULT_SCORE_SHOT_NOISE,
    _DEFAULT_NULL_BLOCKS,
    _DEFAULT_TILE_BP,
    _FALLBACK_LENGTH_SCALE_BP,
    _MAD_TO_SD,
    _NORM_PPF_75,
    _NORM_PPF_875,
    _NULL_MODE_QUANTILE,
    _SENSITIVITY_WINDOW_LADDER_BP,
    _VALID_SCORE_MODES,
)

logger = logging.getLogger(__name__)


def _resolveBaselineWindowDetails(
    scaleBP: float,
    scaleMultiplier: float = _DEFAULT_SCALE_MULTIPLIER,
    stepBP: int = 50,
) -> dict[str, Any]:
    """Resolve the local smoothing window and lower-bound status."""
    scaleBPVal = checkFloat(scaleBP, "scaleBP", minVal=0.0, minStrict=True)
    multVal = checkFloat(scaleMultiplier, "scaleMultiplier", minVal=0.0, minStrict=True)
    stepBPVal = checkInt(stepBP, "stepBP", minVal=1)
    tileBP = max(_DEFAULT_TILE_BP, stepBPVal)
    tileFloorBP = int(3 * tileBP)
    rawWindowBP = int(round(multVal * scaleBPVal))
    windowBP = int(max(tileFloorBP, rawWindowBP))
    return {
        "windowBP": windowBP,
        "rawWindowBP": rawWindowBP,
        "tileFloorBP": tileFloorBP,
        "hitTileFloor": bool(rawWindowBP < tileFloorBP),
    }


def _resolveBaselineWindowBP(
    scaleBP: float,
    scaleMultiplier: float = _DEFAULT_SCALE_MULTIPLIER,
    stepBP: int = 50,
) -> int:
    """Resolve the local detrending window w = max(3 * tileBP, round(scaleMultiplier * scaleBP))."""
    return int(
        _resolveBaselineWindowDetails(
            scaleBP,
            scaleMultiplier=scaleMultiplier,
            stepBP=stepBP,
        )["windowBP"]
    )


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
        if (
            rawPoint is not None
            and np.isfinite(float(rawPoint))
            and float(rawPoint) > 0.0
        ):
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
                    "scaleBP": scalePointBP
                    if scalePointBP is not None
                    else float(chosenBP) / multVal,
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
                "scaleBP": scalePointBP
                if scalePointBP is not None
                else float(chosenBP) / multVal,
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
    return int(target_bins)


def _rolling_median_baseline(
    values: np.ndarray,
    window_bins: int,
    valid_mask: np.ndarray | None = None,
) -> np.ndarray:
    """Compute a masked sliding-window median baseline via the C dual-heap filter."""
    return np.asarray(
        _cOrderStats.rolling_median_baseline(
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
    *,
    stepBP: int = 50,
    sampleMultipliers: np.ndarray | None = None,
    applyLog2p1: bool = True,
    baselinesMat: np.ndarray | None = None,
    effFloor: float = 0.0,
    applyPostFloor: bool = False,
    useShotNoise: bool = _DEFAULT_SCORE_SHOT_NOISE,
    compositeWeights: Sequence[float] = _DEFAULT_SCORE_COMPOSITE_WEIGHTS,
    compositeThreshold: float = _DEFAULT_SCORE_COMPOSITE_THRESHOLD,
    probThreshold: float = _DEFAULT_SCORE_PROB_THRESHOLD,
    returnCurveDetails: bool = False,
    returnAux: bool = False,
    acfMaxLagBP: float | None = None,
) -> tuple[np.ndarray, Dict[str, Any]]:
    centered = check2dMatrix(
        centered_matrix,
        "centered_matrix",
        dtype=np.float64,
        allowEmpty=False,
    )
    min_effect_val = float(0.0 if min_effect is None else max(min_effect, 0.0))
    scoreModeVal = str(checkChoice(scoreMode, "scoreMode", _VALID_SCORE_MODES))
    useShotNoiseVal = checkBool(useShotNoise, "useShotNoise")
    compWeightsArr = check1dArray(
        compositeWeights,
        "compositeWeights",
        dtype=np.float64,
        expectedLen=3,
        requireFinite=True,
    )
    if np.any(compWeightsArr < 0.0):
        raise ValueError("`compositeWeights` entries must be non-negative")
    compThreshVal = checkFloat(compositeThreshold, "compositeThreshold", minVal=0.0)
    probThreshVal = checkFloat(probThreshold, "probThreshold", minVal=0.0)
    acfMaxLagBPVal = (
        None
        if acfMaxLagBP is None
        else checkFloat(acfMaxLagBP, "acfMaxLagBP", minVal=0.0, minStrict=True)
    )

    # single-group (X = 1) quasi-REML + intensity-stratified + split-half GLS in Cython
    core = _gls.scoreCenteredGls(
        centered,
        validMaskVec=valid_mask,
        priorDf=float(prior_df),
        minEffect=min_effect_val,
        stepBP=int(stepBP),
        scoreMode=scoreModeVal,
        sampleMultipliers=sampleMultipliers,
        applyLog2p1=bool(applyLog2p1),
        baselinesMat=baselinesMat,
        effFloor=float(effFloor),
        applyPostFloor=bool(applyPostFloor),
        useShotNoise=useShotNoiseVal,
        compositeWeights=compWeightsArr,
        compositeThreshold=compThreshVal,
        probThreshold=probThreshVal,
        returnCurveDetails=bool(returnCurveDetails),
        returnAux=bool(returnAux),
        acfMaxLagBP=acfMaxLagBPVal,
    )
    scores = np.asarray(core["scores"], dtype=np.float64)
    mean = np.asarray(core["mean"], dtype=np.float64)
    meanUnfloored = np.asarray(core["mean_unfloored"], dtype=np.float64)
    se = np.asarray(core["standard_error"], dtype=np.float64)
    bgRepVarVec = np.asarray(core["bgReplicateVarVec"], dtype=np.float64)
    bgScoreAutocorrVec = np.asarray(core["bgScoreAutocorrVec"], dtype=np.float64)
    bgScoreAnchorCount = int(core["bgScoreAnchorCount"])
    bgNullCenter = checkFloat(core["bgNullCenter"], "bgNullCenter")
    bgNullScale = checkFloat(core["bgNullScale"], "bgNullScale", minVal=0.0)
    stratumDfVec = np.asarray(core["stratumDf"], dtype=np.float64)
    bgSharedVar = float(core["bgSharedVar"])
    details: Dict[str, Any] = {
        "mean": mean,
        "mean_unfloored": meanUnfloored,
        "standard_error": se,
        "min_effect": min_effect_val,
        "scoreMode": scoreModeVal,
        "useShotNoise": bool(core["useShotNoise"]),
        "bgSharedVar": bgSharedVar,
        "stratumDf": stratumDfVec,
        "sample_scales": np.asarray(core["sample_scales"], dtype=np.float64),
        "sample_weights": np.asarray(core["sample_weights"], dtype=np.float64),
        "shrinkage_weights": np.asarray(core["shrinkage_weights"], dtype=np.float64),
        "dead_replicates": np.asarray(core["dead_replicates"], dtype=bool),
        "bgReplicateVarVec": bgRepVarVec,
        "bgScoreAutocorrVec": bgScoreAutocorrVec,
        "bgScoreAnchorCount": bgScoreAnchorCount,
        "bgNullCenter": bgNullCenter,
        "bgNullScale": bgNullScale,
        "deadLocusMask": np.asarray(core["deadLocusMask"], dtype=bool),
    }
    if "statScores" in core:
        statScores = np.asarray(core["statScores"], dtype=np.float64)
        checkArrayFinite(statScores, "statScores")
        details["statScores"] = statScores
    if returnCurveDetails:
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
        ):
            if key in core:
                details[key] = core[key]
    if returnAux:
        for key in ("stratumIdx", "sigmaLocMat", "activeIdxVec"):
            if key in core:
                details[key] = core[key]

    for outName, outArr in (
        ("scores", scores),
        ("mean", mean),
        ("mean_unfloored", meanUnfloored),
        ("standard_error", se),
        ("bgScoreAutocorrVec", bgScoreAutocorrVec),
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
    sampleMultipliers: np.ndarray | Sequence[float] | None = None,
    useShotNoise: bool = _DEFAULT_SCORE_SHOT_NOISE,
    compositeWeights: Sequence[float] = _DEFAULT_SCORE_COMPOSITE_WEIGHTS,
    compositeThreshold: float = _DEFAULT_SCORE_COMPOSITE_THRESHOLD,
    probThreshold: float = _DEFAULT_SCORE_PROB_THRESHOLD,
    returnCurveDetails: bool = False,
    returnAux: bool = False,
    acfMaxLagBP: float | None = None,
    logDivisor: float | None = None,
) -> np.ndarray | Tuple[np.ndarray, Dict[str, Any]]:
    r"""Score loci with single-group moderated GLS on unfloored centered log2 signal.

    1. Transforms non-negative raw tracks via ``log2(x / D + 1)`` when ``applyLog2p1=True``
       (with divisor ``D = logDivisor`` or ``1.0``).
    2. Subtracts rolling-median baselines without pre-flooring so nuisance estimation
       and ``bgSharedVar`` run strictly unfloored (with optional shot-noise floor when
       ``useShotNoise=True``).
    3. Forwards ``baselines`` and ``effFloor`` so ``scoreCenteredGls`` applies the
       post-GLS ``wmean_max`` offset onto ``mean`` and emits locus scores under
       ``scoreMode`` (``student``, ``wald``, ``composite``, or ``prob``).
    """
    matrix = check2dMatrix(
        chrom_matrix,
        "chrom_matrix",
        dtype=np.float64,
        allowEmpty=False,
        requireFinite=True,
    )
    intervalBPVal = checkInt(interval_bp, "interval_bp", minVal=1)
    applyLog2p1Val = checkBool(applyLog2p1, "applyLog2p1")
    useShotNoiseVal = checkBool(useShotNoise, "useShotNoise")
    scoreModeVal = str(checkChoice(scoreMode, "scoreMode", _VALID_SCORE_MODES))
    compWeightsArr = check1dArray(
        compositeWeights,
        "compositeWeights",
        dtype=np.float64,
        expectedLen=3,
        requireFinite=True,
    )
    if np.any(compWeightsArr < 0.0):
        raise ValueError("`compositeWeights` entries must be non-negative")
    compThreshVal = checkFloat(compositeThreshold, "compositeThreshold", minVal=0.0)
    probThreshVal = checkFloat(probThreshold, "probThreshold", minVal=0.0)
    baselineFloorVal: float | None = None
    if baselineFloor is not None:
        baselineFloorVal = checkFloat(
            baselineFloor,
            "baselineFloor",
            minVal=0.0 if applyLog2p1Val else None,
        )
    multVec: np.ndarray | None = None
    if useShotNoiseVal and applyLog2p1Val and sampleMultipliers is not None:
        multVec = check1dArray(
            sampleMultipliers,
            "sampleMultipliers",
            dtype=np.float64,
            expectedLen=int(matrix.shape[0]),
            requireFinite=True,
        )
        if np.any(multVec <= 0.0):
            raise ValueError("`sampleMultipliers` entries must be positive")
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
        effLogDiv = 1.0
        if logDivisor is not None:
            effLogDiv = checkFloat(logDivisor, "logDivisor", minVal=1.0)
        if effLogDiv != 1.0:
            invLogDiv = 1.0 / effLogDiv
            matrix = np.log2(np.clip(matrix, 0.0, None) * invLogDiv + 1.0)
            if multVec is not None:
                multVec = multVec * invLogDiv
        else:
            matrix = np.log2(np.clip(matrix, 0.0, None) + 1.0)
        inputScaleLabel = "log2p1"
    else:
        effLogDiv = 1.0
        # copy signed log2 enrichment ratios before baseline subtraction
        matrix = np.array(matrix, dtype=np.float64, copy=True)
        inputScaleLabel = "log2Ratio"
    baselines = _rolling_median_baseline(
        matrix,
        window_bins=window_bins,
        valid_mask=validMaskArr,
    )
    effFloorVal = (
        (
            math.log2(baselineFloorVal / effLogDiv + 1.0)
            if applyLog2p1Val
            else baselineFloorVal
        )
        if baselineFloorVal is not None
        else 0.0
    )
    matrix -= baselines
    centered = matrix
    scores, core_details = _score_centered_wls_matrix(
        centered,
        prior_df=prior_df,
        min_effect=min_effect,
        valid_mask=glsMaskArr,
        scoreMode=scoreModeVal,
        stepBP=intervalBPVal,
        sampleMultipliers=multVec,
        applyLog2p1=applyLog2p1Val,
        baselinesMat=baselines,
        effFloor=effFloorVal,
        applyPostFloor=(baselineFloorVal is not None),
        useShotNoise=useShotNoiseVal,
        compositeWeights=compWeightsArr,
        compositeThreshold=compThreshVal,
        probThreshold=probThreshVal,
        returnCurveDetails=returnCurveDetails,
        returnAux=returnAux,
        acfMaxLagBP=acfMaxLagBP,
    )
    del baselines
    scoresVec = np.asarray(scores, dtype=np.float64)
    if not return_details:
        return scoresVec

    details: dict[str, Any] = {
        "input_scale": inputScaleLabel,
        "centeringMethod": "rollingMedian",
        "centeringWindowBP": int(resolvedWindowBP),
        "centeringWindowBins": int(window_bins),
        "baselineFloor": baselineFloorVal,
        "scoreMode": scoreModeVal,
        "useShotNoise": bool(core_details["useShotNoise"]),
        "bgSharedVar": float(core_details["bgSharedVar"]),
        "stratumDf": np.asarray(core_details["stratumDf"], dtype=np.float64),
        "mean": np.asarray(core_details["mean"], dtype=np.float64),
        "mean_unfloored": np.asarray(core_details["mean_unfloored"], dtype=np.float64),
        "standard_error": np.asarray(core_details["standard_error"], dtype=np.float64),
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
        "bgScoreAutocorrVec": np.asarray(
            core_details["bgScoreAutocorrVec"], dtype=np.float64
        ),
        "bgScoreAnchorCount": int(core_details["bgScoreAnchorCount"]),
        "bgNullCenter": float(core_details["bgNullCenter"]),
        "bgNullScale": float(core_details["bgNullScale"]),
        "deadLocusMask": np.asarray(core_details["deadLocusMask"], dtype=bool),
        "centered_matrix": centered,
    }
    if "statScores" in core_details:
        details["statScores"] = np.asarray(core_details["statScores"], dtype=np.float64)
    if returnCurveDetails:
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
        ):
            if key in core_details:
                details[key] = core_details[key]
    if returnAux:
        for key in ("stratumIdx", "sigmaLocMat", "activeIdxVec"):
            if key in core_details:
                details[key] = core_details[key]
    return scoresVec, details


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


def estimateGaussianEmpiricalNull(
    scoreTrack: np.ndarray,
    *,
    maxFitLoci: int | None = 500_000,
    medSe: float = 0.0,
) -> tuple[float, float, dict[str, Any]]:
    """Estimate empirical null mean, scale, and pi0

    Used by both GLS background variance estimation and Dawid-Skene budgets

    * Estimate the null mean as the mode of the lower ``_NULL_MODE_QUANTILE`` proportion
    * Estimate the null SD as MAD in the lower prop
    * Estimate zero proportion as the fraction of scores below the null mean
    """
    scoreVec = check1dArray(
        scoreTrack, "scoreTrack", dtype=np.float64, allowEmpty=False
    )
    medSeVal = checkFloat(medSe, "medSe", minVal=0.0)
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

    if nFit < 2 or float(np.ptp(fitVec)) <= 1.0e-12:
        nullCenter = float(fitVec[0])
        rawScale = 0.0
        nullScaleMed = 1.0e-6
        sig75 = 1.0e-6
        nullScale = 1.0e-6
        pi0 = float(np.clip(2.0 * float(np.mean(fitVec <= nullCenter)), 0.25, 1.0))
        return (
            nullCenter,
            nullScale,
            {
                "nullCenter": nullCenter,
                "nullScale": nullScale,
                "rawNullScale": rawScale,
                "nullScaleMedian": nullScaleMed,
                "nullScaleQ75": sig75,
                "pi0": pi0,
                "numFitLoci": nFit,
            },
        )

    # lower-mode initialization prevents peak tails from pulling the biweight center upward
    bulkCutoff = float(
        np.quantile(fitVec, _NULL_MODE_QUANTILE, method="interpolated_inverted_cdf")
    )
    lowerBulkVec = np.sort(fitVec[fitVec <= bulkCutoff])
    nullCenter = (
        float(_halfSampleMode(lowerBulkVec))
        if lowerBulkVec.size > 0
        else float(np.median(fitVec))
    )
    bulkResidVec = (
        lowerBulkVec - nullCenter if lowerBulkVec.size > 0 else (fitVec - nullCenter)
    )
    bulkMAD = float(
        _MAD_TO_SD * np.median(np.abs(bulkResidVec - np.median(bulkResidVec)))
    )
    q75B, q25B = np.quantile(bulkResidVec, [0.75, 0.25])
    bulkIQR = float((q75B - q25B) / (2.0 * _NORM_PPF_75))
    bulkSD = float(np.std(bulkResidVec, ddof=1)) if bulkResidVec.size >= 2 else 0.0
    centerScale = float(max(bulkMAD, bulkIQR, bulkSD, 1.0e-6))

    for _ in range(20):
        stdVec = (fitVec - nullCenter) / (3.0 * centerScale)
        centerMaskVec = np.abs(stdVec) < 1.0
        if int(np.count_nonzero(centerMaskVec)) < 8:
            break
        wVec = (1.0 - stdVec[centerMaskVec] ** 2) ** 2
        wSum = float(np.sum(wVec))
        if wSum <= 0.0:
            break
        nextCenter = float(np.dot(wVec, fitVec[centerMaskVec]) / wSum)
        if abs(nextCenter - nullCenter) <= 1.0e-10 * max(centerScale, 1.0):
            nullCenter = nextCenter
            break
        nullCenter = nextCenter

    q05 = float(np.quantile(fitVec, 0.05))
    floorAtomFrac = float(np.mean(np.abs(fitVec - q05) <= 1.0e-7))
    hasFloorAtom = floorAtomFrac >= 0.05
    contLowerFrac = (
        float(np.mean((fitVec < nullCenter) & (fitVec > q05 + 1.0e-7)))
        if hasFloorAtom
        else 1.0
    )

    if hasFloorAtom and (nullCenter <= q05 + 1.0e-7 or contLowerFrac < 0.02):
        # discrete floor atom branch bounds sparse background spread and rejects detached peaks
        aboveVec = fitVec[fitVec > q05 + 1.0e-7] - q05
        if aboveVec.size < 8 or float(np.quantile(aboveVec, 0.05)) > max(
            6.0 * medSeVal, 1.0
        ):
            rawScale = 0.0
        else:
            qCut = max(0.75, min(0.90, floorAtomFrac + 0.15))
            sparseBgVec = fitVec[fitVec <= float(np.quantile(fitVec, qCut))]
            sparseAboveVec = sparseBgVec[sparseBgVec > q05 + 1.0e-7] - q05
            if sparseAboveVec.size >= 8:
                nonFloorAnchor = float(np.quantile(sparseAboveVec, 0.25))
                capDelta = max(4.0 * nonFloorAnchor, 6.0 * medSeVal, 1.0)
                sparseBgVec = sparseBgVec[sparseBgVec <= q05 + capDelta]
            rawScale = float(np.std(sparseBgVec)) if sparseBgVec.size >= 8 else 0.0
        nullScale = float(max(rawScale, 1.0e-6))
        nullScaleMed = nullScale
        sig75 = nullScale
    else:
        lowerMaskVec = fitVec < nullCenter
        if hasFloorAtom:
            lowerMaskVec = lowerMaskVec & (fitVec > q05 + 1.0e-7)
        lowerMagVec = nullCenter - fitVec[lowerMaskVec]
        if lowerMagVec.size >= 8:
            nullScaleMed = float(np.median(lowerMagVec) / _NORM_PPF_75)
            coreLowerVec = lowerMagVec[lowerMagVec <= 6.0 * max(nullScaleMed, 1.0e-6)]
            if coreLowerVec.size >= 8:
                lowerMagVec = coreLowerVec
            sig75 = float(np.quantile(lowerMagVec, 0.75) / _NORM_PPF_875)
            rawScale = float(max(nullScaleMed, sig75, 0.0))
        elif lowerMagVec.size > 0:
            nullScaleMed = float(np.median(lowerMagVec) / _NORM_PPF_75)
            sig75 = float(np.quantile(lowerMagVec, 0.75) / _NORM_PPF_875)
            rawScale = float(max(nullScaleMed, sig75, 0.0))
        else:
            nullScaleMed = 0.0
            sig75 = 0.0
            rawScale = 0.0
        nullScale = float(max(rawScale, 1.0e-6))

    pi0 = float(np.clip(2.0 * float(np.mean(fitVec <= nullCenter)), 0.25, 1.0))
    details: dict[str, Any] = {
        "nullCenter": float(nullCenter),
        "nullScale": float(nullScale),
        "rawNullScale": float(rawScale),
        "nullScaleMedian": float(nullScaleMed),
        "nullScaleQ75": float(sig75),
        "pi0": float(pi0),
        "numFitLoci": int(nFit),
    }
    return float(nullCenter), float(nullScale), details


def computeAutoBaselineFloor(
    *,
    hasControls: bool,
    normMethod: str | None,
    scaleFactor: float,
    iterBlocksFn: Callable[[], Iterable[Mapping[str, Any]]] | None = None,
    cacheBlocks: bool = False,
    onBlock: Callable[[Mapping[str, Any]], None] | None = None,
) -> tuple[float | None, str, list[dict[str, Any]], int]:
    """Resolve automatic post-GLS baselineFloor across control, RPGC, and CPM modes.

    1. Returns ``None`` when matched controls are supplied.
    2. Returns ``scaleFactor`` directly under RPGC normalization.
    3. Streams calibration blocks under CPM/RPKM/SF to compute the non-boundary
       raw mean, optionally calling ``onBlock`` or caching blocks.
    """
    if hasControls:
        return None, "disabled_controls", [], 0
    if str(normMethod or "").upper() == "RPGC":
        return float(scaleFactor), "rpgc_scale_factor", [], 0
    if iterBlocksFn is None:
        return None, "unavailable", [], 0

    blockRawSum = 0.0
    blockRawCount = 0
    nSampledBlocks = 0
    cachedBlocks: list[dict[str, Any]] = []
    for calBlock in iterBlocksFn():
        nSampledBlocks += 1
        if onBlock is not None:
            onBlock(calBlock)
        if not bool(calBlock.get("controlsApplied", False)):
            blkStart = int(calBlock["interiorStart"])
            blkEnd = int(calBlock["interiorEnd"])
            blkValidMask = np.asarray(calBlock["validMask"], dtype=bool)[
                blkStart:blkEnd
            ]
            if np.any(blkValidMask):
                blkSliceMat = calBlock["normMatrix"][:, blkStart:blkEnd][
                    :, blkValidMask
                ]
                blockRawSum += float(np.sum(blkSliceMat, dtype=np.float64))
                blockRawCount += int(blkSliceMat.size)
        if cacheBlocks:
            cachedBlocks.append(dict(calBlock))

    meanRawVal = blockRawSum / float(blockRawCount) if blockRawCount > 0 else 0.0
    if math.isfinite(meanRawVal) and meanRawVal > 0.0:
        return (
            float(meanRawVal),
            "calibration_blocks_mean",
            cachedBlocks,
            nSampledBlocks,
        )
    return None, "unavailable", cachedBlocks, nSampledBlocks


def computeUnifiedLogDivisor(
    sampleMultipliers: np.ndarray | Sequence[float] | None,
    *,
    baselineFloor: float | None = None,
    deadReplicates: np.ndarray | Sequence[bool] | None = None,
) -> float:
    """Compute a smooth scale-equivariant log2 divisor from multipliers and floor."""
    fVal = (
        float(max(baselineFloor, 0.0))
        if (baselineFloor is not None and math.isfinite(float(baselineFloor)))
        else 0.0
    )
    dFloor = max(1.0, fVal)
    if sampleMultipliers is None:
        return float(dFloor)
    multVec = np.asarray(sampleMultipliers, dtype=np.float64).ravel()
    finMask = np.isfinite(multVec) & (multVec > 0.0)
    if deadReplicates is not None:
        deadArr = np.asarray(deadReplicates, dtype=bool).ravel()
        if deadArr.size == multVec.size:
            liveMask = finMask & (~deadArr)
            if int(np.count_nonzero(liveMask)) >= 3:
                finMask = liveMask
    if not np.any(finMask):
        return float(dFloor)
    sMed = float(np.median(multVec[finMask]))
    if not math.isfinite(sMed) or sMed <= 0.0:
        return float(dFloor)
    return float(max(dFloor, sMed))


class _LogDivisorAccumulator:
    """Resolve one scale-equivariant log2 divisor across calibration blocks."""

    def __init__(
        self,
        maxSubsample: int = _DEFAULT_BUDGET_SUBSAMPLE,
        *,
        baselineFloor: float | None = None,
    ) -> None:
        checkInt(maxSubsample, "maxSubsample", minVal=1024)
        self._baselineFloor = baselineFloor
        self._sampleMultipliers: np.ndarray | None = None
        self._rowLive: list[bool] = []
        self._rowPrevPos: list[int] = []
        self._rowRetZero: list[int] = []
        self._rowPosParts: list[list[np.ndarray]] = []
        self.numBlocks = 0

    def setBaselineFloor(self, baselineFloor: float | None) -> None:
        """Store the baseline floor used when computing the divisor."""
        self._baselineFloor = baselineFloor

    def update(self, calBlock: Mapping[str, Any]) -> None:
        """Record replicate multipliers and live-row indicators from one block."""
        if bool(calBlock.get("controlsApplied", False)):
            return
        arrMat = np.asarray(calBlock["normMatrix"])
        if arrMat.ndim != 2 or arrMat.shape[0] == 0 or arrMat.shape[1] == 0:
            return
        mBlock, nBlock = int(arrMat.shape[0]), int(arrMat.shape[1])
        iStart = max(0, min(nBlock, int(calBlock.get("interiorStart", 0))))
        iEnd = max(iStart, min(nBlock, int(calBlock.get("interiorEnd", nBlock))))
        if iEnd <= iStart:
            return
        if (
            self._sampleMultipliers is None
            and calBlock.get("sampleMultipliers") is not None
        ):
            self._sampleMultipliers = np.asarray(
                calBlock["sampleMultipliers"], dtype=np.float64
            ).copy()
        while len(self._rowLive) < mBlock:
            self._rowLive.append(False)
            self._rowPrevPos.append(0)
            self._rowRetZero.append(0)
            self._rowPosParts.append([])
        subMat = arrMat[:, iStart:iEnd]
        validMask = calBlock.get("validMask")
        if validMask is not None:
            vmArr = checkBoolMask(validMask, expectedLen=nBlock, name="validMask")
            assert vmArr is not None
            validColsVec = np.flatnonzero(vmArr[iStart:iEnd])
            if validColsVec.size == 0:
                return
            subMat = subMat[:, validColsVec]
        for rowIdx in range(mBlock):
            rowArr = np.asarray(subMat[rowIdx], dtype=np.float64)
            finRow = rowArr[np.isfinite(rowArr)]
            posRow = finRow[finRow > 0.0]
            if posRow.size > 0:
                self._rowLive[rowIdx] = True
                if self._sampleMultipliers is None:
                    self._rowPosParts[rowIdx].append(posRow)
            if self._sampleMultipliers is None and finRow.size > 4:
                prevMask = finRow[:-4] > 0.0
                nPrev = int(np.count_nonzero(prevMask))
                if nPrev > 0:
                    self._rowPrevPos[rowIdx] += nPrev
                    self._rowRetZero[rowIdx] += int(
                        np.count_nonzero(finRow[4:][prevMask] <= 0.0)
                    )
        self.numBlocks += 1

    def resolve(self) -> float:
        """Return the resolved log2 divisor for live replicates."""
        if self._sampleMultipliers is not None:
            deadVec = (
                np.asarray([not live for live in self._rowLive], dtype=bool)
                if len(self._rowLive) == self._sampleMultipliers.size
                else None
            )
            return computeUnifiedLogDivisor(
                self._sampleMultipliers,
                baselineFloor=self._baselineFloor,
                deadReplicates=deadVec,
            )
        fVal = (
            float(max(self._baselineFloor, 0.0))
            if (
                self._baselineFloor is not None
                and math.isfinite(float(self._baselineFloor))
            )
            else 0.0
        )
        dFloor = max(1.0, fVal)
        repDivs: list[float] = []
        for idx, live in enumerate(self._rowLive):
            if not live or not self._rowPosParts[idx] or self._rowPrevPos[idx] <= 0:
                continue
            nRet = self._rowRetZero[idx]
            if nRet <= 0:
                repDivs.append(1.0)
                continue
            p0Val = min(float(nRet) / float(self._rowPrevPos[idx]), 1.0 - 1.0e-9)
            pi1Val = (-p0Val * math.log(p0Val)) / (1.0 - p0Val)
            posVec = np.concatenate(self._rowPosParts[idx])
            qStep = float(np.quantile(posVec, 0.25 * pi1Val))
            repDivs.append(
                max(1.0, pi1Val * qStep)
                if (math.isfinite(qStep) and qStep > 0.0)
                else 1.0
            )
        if repDivs:
            return float(max(dFloor, float(np.median(repDivs))))
        return float(dFloor)


def resolveCalibrationLogDivisor(
    blocks: Iterable[Mapping[str, Any]],
    *,
    maxSubsample: int = _DEFAULT_BUDGET_SUBSAMPLE,
    baselineFloor: float | None = None,
) -> float:
    """Resolve one log2 divisor across calibration blocks."""
    acc = _LogDivisorAccumulator(
        maxSubsample=maxSubsample,
        baselineFloor=baselineFloor,
    )
    for calBlock in blocks:
        acc.update(calBlock)
    return acc.resolve()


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
    sampleScales: np.ndarray | None,
    deadReplicates: np.ndarray | None,
    bgReplicateVar: np.ndarray | None,
    bgSharedVar: float | None,
    glsMean: np.ndarray | None,
    glsStandardError: np.ndarray | None,
    minBudget: float,
    maxBudget: float,
    minLogLikGain: float,
    minClassSeparation: float,
    baselineFloor: float | None = None,
    deadLocusMask: np.ndarray | None = None,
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
    deadLocusMaskArg = checkBoolMask(
        deadLocusMask, expectedLen=n, name="deadLocusMask", allowNone=True
    )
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
            checkArrayFinite(liveBgVarVec, "bgReplicateVar")
            rawActBgVarVec = bgVarFullVec[activeIdxVec]
            if np.all(np.isfinite(rawActBgVarVec)):
                bgRepVarActVec = np.maximum(rawActBgVarVec, 1.0e-5)

    bgSharedVarVal: float | None = None
    if bgSharedVar is not None:
        bgSharedVarVal = checkFloat(bgSharedVar, "bgSharedVar", minVal=0.0)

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
        if np.any(seCheckVec < 0.0):
            raise ValueError("`glsStandardError` must be non-negative on valid loci")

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
        "minBudgetVal": minBudgetVal,
        "maxBudgetVal": maxBudgetVal,
        "minGainVal": minGainVal,
        "minSepVal": minSepVal,
        "maskArg": maskArg,
        "deadLocusMaskArg": deadLocusMaskArg,
        "activeIdxVec": activeIdxVec,
        "scalesActVec": scalesActVec,
        "bgRepVarActVec": bgRepVarActVec,
        "bgSharedVar": bgSharedVarVal,
        "glsMeanVec": glsMeanVec,
        "glsSeVec": glsSeVec,
    }


def _estimateWlsRepVar(rMat: np.ndarray) -> np.ndarray:
    """Estimate per-replicate noise variance via leverage-adjusted WLS on background loci."""
    mAct, nSub = int(rMat.shape[0]), int(rMat.shape[1])
    if mAct < 2 or nSub < 2:
        return np.zeros(mAct, dtype=np.float64)
    repMedVec = np.median(rMat, axis=0)
    bgMaskVec = repMedVec <= float(np.median(repMedVec))
    rBgMat = rMat[:, bgMaskVec] if int(np.count_nonzero(bgMaskVec)) >= 16 else rMat
    wVec = np.full(mAct, 1.0 / float(mAct), dtype=np.float64)
    vVec = np.zeros(mAct, dtype=np.float64)
    for _ in range(12):
        muVec = wVec @ rBgMat
        e2Vec = np.var(rBgMat - muVec[None, :], axis=1)
        if float(np.max(e2Vec)) <= 1.0e-18:
            return np.zeros(mAct, dtype=np.float64)
        vVec = np.maximum(e2Vec / np.maximum(1.0 - wVec, 1.0e-3), 1.0e-12)
        invVVec = 1.0 / vVec
        wVec = invVVec / float(np.sum(invVVec))
    return vVec


def _computeHurdleSufficientStats(
    rMat: np.ndarray,
    medsVec: np.ndarray,
    maxBudget: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compute additive leave-one-out background moments (N, N+, S1, S2) per replicate."""
    mAct, nSub = int(rMat.shape[0]), int(rMat.shape[1])
    nTotVec = np.zeros(mAct, dtype=np.float64)
    nPosVec = np.zeros(mAct, dtype=np.float64)
    s1Vec = np.zeros(mAct, dtype=np.float64)
    s2Vec = np.zeros(mAct, dtype=np.float64)
    if mAct < 2 or nSub < 2:
        return nTotVec, nPosVec, s1Vec, s2Vec
    qCut = float(np.clip(1.0 - maxBudget, 0.5, 0.99))
    for j in range(mAct):
        others = [k for k in range(mAct) if k != j]
        medO = np.median(rMat[others], axis=0)
        maskJ = medO <= float(np.quantile(medO, qCut))
        if int(np.count_nonzero(maskJ)) < 16:
            maskJ = np.ones(nSub, dtype=bool)
        excVec = rMat[j, maskJ] - float(medsVec[j])
        posVec = excVec[excVec > 1.0e-12]
        nTotVec[j] = float(excVec.size)
        nPosVec[j] = float(posVec.size)
        if posVec.size > 0:
            s1Vec[j] = float(np.sum(posVec))
            s2Vec[j] = float(np.sum(posVec * posVec))
    return nTotVec, nPosVec, s1Vec, s2Vec


def _hurdleSdFromStats(
    nTotVec: np.ndarray,
    nPosVec: np.ndarray,
    s1Vec: np.ndarray,
    s2Vec: np.ndarray,
    soloTailZ: float,
) -> np.ndarray:
    """Map hurdle moments to equivalent normal scales"""
    mAct = int(nTotVec.size)
    outVec = np.zeros(mAct, dtype=np.float64)
    alpha0 = float(stats.norm.sf(soloTailZ))
    if soloTailZ <= 0.0 or alpha0 <= 0.0:
        return outVec
    for j in range(mAct):
        nTot = float(nTotVec[j])
        nPos = float(nPosVec[j])
        if nTot <= 0.0 or nPos < 2.0:
            continue
        pPos = nPos / nTot
        if pPos <= alpha0:
            continue
        muPos = float(s1Vec[j]) / nPos
        if not math.isfinite(muPos) or muPos <= 0.0:
            continue
        varPos = max(float(s2Vec[j]) / nPos - muPos * muPos, 0.0)
        if varPos <= 1.0e-12 * muPos * muPos:
            qVal = muPos
        else:
            kShape = (muPos * muPos) / varPos
            thetaScale = varPos / muPos
            qVal = float(stats.gamma.isf(alpha0 / pPos, a=kShape, scale=thetaScale))
        if math.isfinite(qVal) and qVal > 0.0:
            outVec[j] = qVal / soloTailZ
    return outVec


def _calibrateNullScalesFromSummary(
    meanSmSubVec: np.ndarray,
    unflooredSubMat: np.ndarray,
    *,
    soloTailZ: float,
    maxBudget: float,
    medsVec: np.ndarray | None = None,
    deadLocusSubMaskVec: np.ndarray | None = None,
) -> tuple[
    np.ndarray,
    float,
    float,
    np.ndarray,
    tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray],
]:
    rFitMat = np.asarray(unflooredSubMat, dtype=np.float64)
    mAct = int(rFitMat.shape[0])
    bgTrackFitVec = meanSmSubVec
    if (
        deadLocusSubMaskVec is not None
        and deadLocusSubMaskVec.size == meanSmSubVec.size
        and np.any(deadLocusSubMaskVec)
    ):
        infoSubMaskVec = ~deadLocusSubMaskVec
        nInfoSub = int(np.count_nonzero(infoSubMaskVec))
        if nInfoSub >= 128 and nInfoSub < meanSmSubVec.size:
            bgTrackFitVec = meanSmSubVec[infoSubMaskVec]
            if rFitMat.shape[1] == meanSmSubVec.size:
                rFitMat = rFitMat[:, infoSubMaskVec]

    if rFitMat.shape[1] >= 16:
        repVarVec = _estimateWlsRepVar(rFitMat)
    else:
        repVarVec = np.zeros(mAct, dtype=np.float64)

    avgRepVar = float(np.mean(repVarVec)) / float(mAct) if mAct > 0 else 0.0
    medSeArg = math.sqrt(avgRepVar) if avgRepVar > 0.0 else 0.0
    _, _, nullMeta = estimateGaussianEmpiricalNull(
        bgTrackFitVec,
        maxFitLoci=None,
        medSe=medSeArg,
    )
    bgSigAvg = float(nullMeta["rawNullScale"])
    tauBgSq = float(max(0.0, bgSigAvg * bgSigAvg - avgRepVar))

    wlsTotSdVec = np.sqrt(repVarVec + tauBgSq)
    if rFitMat.shape[1] >= 16:
        useMedsVec = (
            np.asarray(medsVec, dtype=np.float64)
            if medsVec is not None and int(np.asarray(medsVec).size) == mAct
            else np.median(rFitMat, axis=1)
        )
        hurdleStats = _computeHurdleSufficientStats(rFitMat, useMedsVec, maxBudget)
        hurdleSdVec = _hurdleSdFromStats(*hurdleStats, soloTailZ)
    else:
        zerosVec = np.zeros(mAct, dtype=np.float64)
        hurdleStats = (zerosVec, zerosVec.copy(), zerosVec.copy(), zerosVec.copy())
        hurdleSdVec = zerosVec

    sigOutVec = np.maximum(np.maximum(wlsTotSdVec, hurdleSdVec), 1.0e-6)
    sharedBgSd = float(math.sqrt(tauBgSq))
    medNullSd = float(np.median(sigOutVec))
    sharedBgIcc = (
        float(np.clip((sharedBgSd / medNullSd) ** 2, 0.0, 1.0))
        if medNullSd > 1.0e-12
        else 0.0
    )
    return sigOutVec, sharedBgSd, sharedBgIcc, wlsTotSdVec, hurdleStats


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
    logNormConstVec = -0.5 * np.log(2.0 * math.pi * (seSafeVec**2))
    logTBase = (
        math.lgamma(0.5 * (priorDf + 1.0))
        - math.lgamma(0.5 * priorDf)
        - 0.5 * math.log(priorDf * math.pi)
    )
    halfNuPlus1 = 0.5 * (priorDf + 1.0)
    invPriorDf = 1.0 / priorDf

    # evaluate analytical point-mass log-likelihood at tau = 0 before positive grid
    bestTau = 0.0
    bestLogLik = float(np.sum(logNormConstVec - 0.5 * ((dArrVec / seSafeVec) ** 2)))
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
    num = float(
        np.sum(0.5 * (fVec[:-1] * gridVec[:-1] + fVec[1:] * gridVec[1:]) * dxVec)
    )
    return float(num / den)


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
    sampleScales: np.ndarray | None,
    deadReplicates: np.ndarray | None,
    bgReplicateVar: np.ndarray | None,
    bgSharedVar: float | None,
    glsMean: np.ndarray | None,
    glsStandardError: np.ndarray | None,
    minBudget: float,
    maxBudget: float,
    minLogLikGain: float,
    minClassSeparation: float,
    nBlocks: int,
    maxSubsample: int,
    returnSubsampled: bool,
    interiorStart: int = 0,
    interiorEnd: int | None = None,
    probeWindowsBP: Sequence[int] | None = None,
    probeMaxSubsample: int = _DEFAULT_PROBE_MAX_SUBSAMPLE,
    baselineFloor: float | None = None,
    deadLocusMask: np.ndarray | None = None,
    logDivisor: float | None = None,
    returnHurdleStats: bool = False,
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
        sampleScales=sampleScales,
        deadReplicates=deadReplicates,
        bgReplicateVar=bgReplicateVar,
        bgSharedVar=bgSharedVar,
        glsMean=glsMean,
        glsStandardError=glsStandardError,
        minBudget=minBudget,
        maxBudget=maxBudget,
        minLogLikGain=minLogLikGain,
        minClassSeparation=minClassSeparation,
        baselineFloor=baselineFloor,
        deadLocusMask=deadLocusMask,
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
    cProbeWinTuple: tuple[int, ...] | None = None
    primaryWinBP = int(cfg["baselineWindowBP"])
    if probeWindowsBP is not None:
        probeWinTuple = tuple(
            dict.fromkeys(
                checkInt(wVal, "probeWindowsBP", minVal=1) for wVal in probeWindowsBP
            )
        )
        if probeWinTuple:
            cProbeWinTuple = (
                probeWinTuple
                if primaryWinBP in probeWinTuple
                else probeWinTuple + (primaryWinBP,)
            )

    baselineFloorVal = cfg["baselineFloor"]
    logDivisorVal: float | None = None
    if logDivisor is not None:
        logDivisorVal = checkFloat(logDivisor, "logDivisor", minVal=1.0)
    returnHurdleStatsVal = checkBool(returnHurdleStats, "returnHurdleStats")
    nullSummary = _budget.summarizeDawidSkeneNullC(
        cfg["arrMat"],
        cfg["maskArg"],
        cfg["activeIdxVec"],
        cfg["stepBPVal"],
        cfg["scaleBPVal"],
        1 if cfg["applyLog2p1"] else 0,
        cfg["baselineWindowBP"],
        maxSubsample=maxSubVal,
        nBlocks=nBlocks,
        returnSubsampled=1 if returnSubsampled else 0,
        interiorStart=evalStart,
        interiorEnd=evalEnd,
        probeWindowsBP=cProbeWinTuple if cProbeWinTuple else None,
        probeMaxSubsample=probeMaxSubVal,
        applyBaselineFloor=1 if baselineFloorVal is not None else 0,
        baselineFloor=0.0 if baselineFloorVal is None else float(baselineFloorVal),
        deadLocusMaskVec=cfg["deadLocusMaskArg"],
        computeDeadLociIfMissing=1,
        maskDeadLociInTiling=0 if cfg["bgRepVarActVec"] is not None else 1,
        logDivisorOverride=0.0 if logDivisorVal is None else float(logDivisorVal),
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
        "smoothTileWindow": float(nullSummary.get("smoothTileWindow", 0.0)),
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
                "blockSeVec": zerosVec,
                "sharedBackgroundSd": 0.0,
                "sharedBackgroundIcc": 0.0,
            }
        )
        if returnHurdleStatsVal:
            baseOut.update(
                {
                    "canonicalSdVec": zerosVec,
                    "hurdleStats": (
                        zerosVec.copy(),
                        zerosVec.copy(),
                        zerosVec.copy(),
                        zerosVec.copy(),
                    ),
                    "soloTailZ": float(cfg["soloTailZ"]),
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
    medsVec = np.asarray(nullSummary["medsVec"], dtype=np.float64)
    unflooredSubMat = np.asarray(nullSummary["unflooredSubMat"], dtype=np.float32)

    deadLocusDilEvalVec = nullSummary.get("deadLocusDilatedEvalValidMask")
    deadLocusSubVec = (
        deadLocusDilEvalVec[::stride] if deadLocusDilEvalVec is not None else None
    )

    sigOutVec, sharedBgSd, sharedBgIcc, canonicalSdVec, hurdleStats = (
        _calibrateNullScalesFromSummary(
            meanSmSubVec,
            unflooredSubMat,
            soloTailZ=float(cfg["soloTailZ"]),
            maxBudget=float(cfg["maxBudgetVal"]),
            medsVec=medsVec,
            deadLocusSubMaskVec=deadLocusSubVec,
        )
    )

    if nBlocks >= 2:
        # assemble per-block null SDs
        blockSubEdgesVec = np.asarray(nullSummary["blockSubEdgesVec"], dtype=np.int64)
        blockLogList = []
        for b in range(nBlocks):
            bValidLen = ((b + 1) * nValid // nBlocks) - (b * nValid // nBlocks)
            bSubStart = int(blockSubEdgesVec[b])
            bSubEnd = int(blockSubEdgesVec[b + 1])
            if bValidLen < 64 or (bSubEnd - bSubStart) < 32:
                continue
            bDeadLocusSubVec = (
                deadLocusSubVec[bSubStart:bSubEnd]
                if deadLocusSubVec is not None
                else None
            )
            bSigVec, _, _, _, _ = _calibrateNullScalesFromSummary(
                meanSmSubVec[bSubStart:bSubEnd],
                unflooredSubMat[:, bSubStart:bSubEnd],
                soloTailZ=float(cfg["soloTailZ"]),
                maxBudget=float(cfg["maxBudgetVal"]),
                medsVec=None,
                deadLocusSubMaskVec=bDeadLocusSubVec,
            )
            if np.all(bSigVec > 0.0):
                blockLogList.append(np.log(np.maximum(bSigVec, 1.0e-6)))

        if len(blockLogList) >= 2:
            blockLogMat = np.vstack(blockLogList)
            blockSeVec = np.std(blockLogMat, axis=0, ddof=1) / math.sqrt(
                float(blockLogMat.shape[0])
            )
        else:
            blockSeVec = np.full(mAct, 0.15, dtype=np.float64)
    else:
        blockSeVec = np.zeros(mAct, dtype=np.float64)

    baseOut.update(
        {
            "medsVec": medsVec,
            "sigOutVec": sigOutVec,
            "blockSeVec": blockSeVec,
            "sharedBackgroundSd": float(sharedBgSd),
            "sharedBackgroundIcc": float(sharedBgIcc),
        }
    )
    if returnHurdleStatsVal:
        baseOut.update(
            {
                "canonicalSdVec": canonicalSdVec,
                "hurdleStats": hurdleStats,
                "soloTailZ": float(cfg["soloTailZ"]),
            }
        )

    rawProbes = nullSummary.get("probeSummaries")
    if rawProbes and probeWinTuple:
        primaryTileWin = float(nullSummary.get("smoothTileWindow", 0.0))
        requestedProbeSet = frozenset(probeWinTuple)

        def _buildProbeSummaryEntry(
            wIntVal: int, pSumDict: Mapping[str, Any]
        ) -> dict[str, Any]:
            pStride = int(pSumDict.get("stride", 1))
            pDeadLocusSubVec = (
                deadLocusDilEvalVec[::pStride]
                if deadLocusDilEvalVec is not None and pStride >= 1
                else None
            )
            pSigVec, pShBgSd, pShBgIcc, _, _ = _calibrateNullScalesFromSummary(
                np.asarray(pSumDict["meanSmSubVec"], dtype=np.float64),
                np.asarray(pSumDict["unflooredSubMat"], dtype=np.float32),
                soloTailZ=float(cfg["soloTailZ"]),
                maxBudget=float(cfg["maxBudgetVal"]),
                medsVec=np.asarray(pSumDict["medsVec"], dtype=np.float64),
                deadLocusSubMaskVec=pDeadLocusSubVec,
            )
            return {
                "numLoci": int(evalEnd - evalStart),
                "numValidLoci": int(pSumDict["numValidLoci"]),
                "numReplicates": int(cfg["m"]),
                "numActiveReplicates": int(mAct),
                "activeIdxVec": cfg["activeIdxVec"],
                "stepBP": int(cfg["stepBPVal"]),
                "scaleBP": float(cfg["scaleBPVal"]),
                "baselineWindowBP": wIntVal,
                "smoothBins": int(pSumDict["smoothBins"]),
                "smoothTileWindow": float(pSumDict.get("smoothTileWindow", 0.0)),
                "applyLog2p1": bool(cfg["applyLog2p1"]),
                "baselineFloor": baselineFloorVal,
                "logDivisor": float(pSumDict["logDivisor"]),
                "hasVariation": int(pSumDict["hasVariation"]),
                "zThresholds": cfg["zSortedVec"],
                "minBudget": float(cfg["minBudgetVal"]),
                "maxBudget": float(cfg["maxBudgetVal"]),
                "minLogLikGain": float(cfg["minGainVal"]),
                "minClassSeparation": float(cfg["minSepVal"]),
                "smoothedSubMat": np.asarray(
                    pSumDict["smoothedSubMat"], dtype=np.float32
                ),
                "medsVec": np.asarray(pSumDict["medsVec"], dtype=np.float64),
                "sigOutVec": pSigVec,
                "blockSeVec": blockSeVec,
                "sharedBackgroundSd": float(pShBgSd),
                "sharedBackgroundIcc": float(pShBgIcc),
            }

        # store primary window on coarse grid to cancel grid and GLS offsets
        if primaryWinBP in rawProbes:
            baseOut["primaryProbeRef"] = _buildProbeSummaryEntry(
                primaryWinBP, rawProbes[primaryWinBP]
            )

        probeOutByWin: dict[int, dict[str, Any]] = {}
        for wKey, pSum in rawProbes.items():
            wInt = int(wKey)
            if wInt not in requestedProbeSet:
                continue
            pTileWin = float(pSum.get("smoothTileWindow", 0.0))
            sameEffectiveWindow = (wInt == primaryWinBP) or (
                primaryTileWin > 0.0 and abs(pTileWin - primaryTileWin) <= 1.0e-12
            )
            if sameEffectiveWindow and returnSubsampled:
                probeOutByWin[wInt] = {
                    **{
                        k: v
                        for k, v in baseOut.items()
                        if k not in ("probeSummaries", "primaryProbeRef")
                    },
                    "baselineWindowBP": wInt,
                }
                continue
            probeOutByWin[wInt] = _buildProbeSummaryEntry(wInt, pSum)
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
    sampleScales: np.ndarray | None = None,
    deadReplicates: np.ndarray | None = None,
    bgReplicateVar: np.ndarray | None = None,
    bgSharedVar: float | None = None,
    glsMean: np.ndarray | None = None,
    glsStandardError: np.ndarray | None = None,
    minBudget: float = _DEFAULT_MIN_BUDGET,
    maxBudget: float = _DEFAULT_MAX_BUDGET,
    minLogLikGain: float = _DEFAULT_MIN_LOG_LIK_GAIN,
    minClassSeparation: float = _DEFAULT_MIN_CLASS_SEPARATION,
    nBlocks: int = _DEFAULT_NULL_BLOCKS,
    maxSubsample: int = _DEFAULT_BUDGET_SUBSAMPLE,
    probeWindowsBP: Sequence[int] | None = None,
    probeMaxSubsample: int = _DEFAULT_PROBE_MAX_SUBSAMPLE,
    baselineFloor: float | None = None,
    deadLocusMask: np.ndarray | None = None,
    logDivisor: float | None = None,
) -> dict[str, Any]:
    """Run pass 1 of Dawid-Skene budget estimation."""
    nBlocksVal = checkInt(nBlocks, "nBlocks", minVal=0)
    if nBlocksVal == 1:
        raise ValueError("`nBlocks` must be 0 or >= 2")
    return _summarizeNullScaleCore(
        trackMatrix,
        stepBP=stepBP,
        scaleBP=scaleBP,
        scaleMultiplier=scaleMultiplier,
        baselineWindowBP=baselineWindowBP,
        validMask=validMask,
        applyLog2p1=applyLog2p1,
        zThresholds=zThresholds,
        sampleScales=sampleScales,
        deadReplicates=deadReplicates,
        bgReplicateVar=bgReplicateVar,
        bgSharedVar=bgSharedVar,
        glsMean=glsMean,
        glsStandardError=glsStandardError,
        minBudget=minBudget,
        maxBudget=maxBudget,
        minLogLikGain=minLogLikGain,
        minClassSeparation=minClassSeparation,
        nBlocks=nBlocksVal,
        maxSubsample=maxSubsample,
        returnSubsampled=True,
        probeWindowsBP=probeWindowsBP,
        probeMaxSubsample=probeMaxSubsample,
        baselineFloor=baselineFloor,
        deadLocusMask=deadLocusMask,
        logDivisor=logDivisor,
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
    sampleMultipliers: np.ndarray | Sequence[float] | None = None,
    useShotNoise: bool = _DEFAULT_SCORE_SHOT_NOISE,
    logDivisor: float | None = None,
) -> dict[str, Any]:
    """Run GLS and null-scale estimation on the non-boundary region of a 4w calibration block."""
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
    logDivisorVal: float | None = None
    if logDivisor is not None:
        logDivisorVal = checkFloat(logDivisor, "logDivisor", minVal=1.0)
    interiorMask = np.zeros(nBlock, dtype=bool)
    interiorMask[iStart:iEnd] = True
    evalMask = interiorMask if validMaskArr is None else (validMaskArr & interiorMask)
    nEvalValid = int(np.count_nonzero(evalMask))
    if nEvalValid < 16:
        effLogDiv = (
            1.0
            if (not applyLog2p1Val or logDivisorVal is None)
            else float(logDivisorVal)
        )
        return {
            "valid": False,
            "numReplicates": m,
            "numActiveReplicates": m,
            "activeIdxVec": np.arange(m, dtype=np.int64),
            "numValidLoci": nEvalValid,
            "baselineWindowBP": int(baselineWindowBP),
            "baselineFloor": baselineFloorVal,
            "logDivisor": effLogDiv,
            "smoothBins": 1,
            "sigOutVec": np.zeros(m, dtype=np.float64),
            "sharedBackgroundSd": 0.0,
            "sharedBackgroundIcc": 0.0,
            "hasVariation": 0,
        }

    # detrend across the full 4w block and fit GLS on the non-boundary region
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
        sampleMultipliers=sampleMultipliers if applyLog2p1Val else None,
        useShotNoise=useShotNoise,
        logDivisor=logDivisorVal if applyLog2p1Val else None,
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
        sampleScales=scoreDetails["sample_scales"],
        deadReplicates=scoreDetails["dead_replicates"],
        bgReplicateVar=scoreDetails["bgReplicateVarVec"],
        bgSharedVar=scoreDetails["bgSharedVar"],
        glsMean=scoreDetails["mean_unfloored"],
        glsStandardError=scoreDetails["standard_error"],
        minBudget=_DEFAULT_MIN_BUDGET,
        maxBudget=_DEFAULT_MAX_BUDGET,
        minLogLikGain=_DEFAULT_MIN_LOG_LIK_GAIN,
        minClassSeparation=_DEFAULT_MIN_CLASS_SEPARATION,
        nBlocks=0,
        maxSubsample=_DEFAULT_BUDGET_SUBSAMPLE,
        returnSubsampled=False,
        interiorStart=iStart,
        interiorEnd=iEnd,
        baselineFloor=baselineFloorVal,
        deadLocusMask=scoreDetails["deadLocusMask"],
        logDivisor=logDivisorVal,
        returnHurdleStats=True,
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
        "deadReplicates": np.asarray(scoreDetails["dead_replicates"], dtype=bool),
        "numValidLoci": int(summary["numValidLoci"]),
        "baselineWindowBP": int(summary["baselineWindowBP"]),
        "baselineFloor": summary["baselineFloor"],
        "logDivisor": float(summary["logDivisor"]),
        "smoothBins": int(summary["smoothBins"]),
        "sigOutVec": sigOutVec,
        "canonicalSdVec": np.asarray(summary["canonicalSdVec"], dtype=np.float64),
        "hurdleStats": summary["hurdleStats"],
        "soloTailZ": float(summary["soloTailZ"]),
        "sharedBackgroundSd": float(summary["sharedBackgroundSd"]),
        "sharedBackgroundIcc": float(summary["sharedBackgroundIcc"]),
        "hasVariation": int(summary["hasVariation"]),
    }


def aggregateBlockPrior(
    blockSummaries: Sequence[Mapping[str, Any]],
) -> dict[str, Any]:
    """Combine 4w calibration blocks into genome-wide null scales, dispersion, and shared ICC."""
    validBlocks = []
    for st in blockSummaries:
        if (
            not bool(st.get("valid", False))
            or int(st.get("numValidLoci", 0)) < 16
            or int(st.get("hasVariation", 0)) == 0
        ):
            continue
        actIdxVec = np.asarray(st["activeIdxVec"], dtype=np.int64)
        sigVec = np.asarray(st["sigOutVec"], dtype=np.float64)
        rawLogDiv = float(st.get("logDivisor", 1.0))
        if (
            actIdxVec.size < 3
            or sigVec.size != actIdxVec.size
            or not bool(np.all(np.isfinite(sigVec) & (sigVec > 0.0)))
            or not math.isfinite(rawLogDiv)
            or rawLogDiv < 1.0
        ):
            continue
        validBlocks.append(st)

    nTotal = len(blockSummaries)
    baseWindowBP = (
        int(blockSummaries[0]["baselineWindowBP"])
        if nTotal > 0 and "baselineWindowBP" in blockSummaries[0]
        else None
    )
    if not validBlocks:
        return {
            "valid": False,
            "numBlocks": int(nTotal),
            "numValidBlocks": 0,
            "gwLogSigVec": None,
            "gwNullSds": [],
            "blockDispersion": 0.0,
            "sharedBackgroundIcc": None,
            "sharedBackgroundSdMedian": 0.0,
            "logDivisor": 1.0,
            "baselineWindowBP": baseWindowBP,
        }

    logDivVec = np.asarray(
        [float(st.get("logDivisor", 1.0)) for st in validBlocks], dtype=np.float64
    )
    priorLogDivisor = float(np.median(logDivVec))
    mFull = max(int(st["numReplicates"]) for st in validBlocks)

    nValid = len(validBlocks)
    logSigMat = np.full((nValid, mFull), np.nan, dtype=np.float64)
    dispLogMat = np.full((nValid, mFull), np.nan, dtype=np.float64)
    iccVec = np.empty(nValid, dtype=np.float64)
    shBgSdVec = np.empty(nValid, dtype=np.float64)

    # sum additive hurdle moments across live replicates
    hurdleBlocks = [st for st in validBlocks if "hurdleStats" in st]
    hurdlePoolSdVec = np.zeros(mFull, dtype=np.float64)
    if hurdleBlocks:
        soloTailZ = float(
            hurdleBlocks[0].get(
                "soloTailZ", np.median(_DEFAULT_DAWID_SKENE_Z_THRESHOLDS)
            )
        )
        totN = np.zeros(mFull, dtype=np.float64)
        totP = np.zeros(mFull, dtype=np.float64)
        totS1 = np.zeros(mFull, dtype=np.float64)
        totS2 = np.zeros(mFull, dtype=np.float64)
        for st in hurdleBlocks:
            actIdxVec = np.asarray(st["activeIdxVec"], dtype=np.int64)
            deadMask = st.get("deadReplicates")
            livePos = (
                np.flatnonzero(~np.asarray(deadMask, dtype=bool)[actIdxVec])
                if deadMask is not None
                else np.arange(actIdxVec.size, dtype=np.int64)
            )
            liveReps = actIdxVec[livePos]
            hN, hP, hS1, hS2 = st["hurdleStats"]
            totN[liveReps] += np.asarray(hN, dtype=np.float64)[livePos]
            totP[liveReps] += np.asarray(hP, dtype=np.float64)[livePos]
            totS1[liveReps] += np.asarray(hS1, dtype=np.float64)[livePos]
            totS2[liveReps] += np.asarray(hS2, dtype=np.float64)[livePos]
        hurdlePoolSdVec = _hurdleSdFromStats(totN, totP, totS1, totS2, soloTailZ)

    for bIdx, st in enumerate(validBlocks):
        actIdxVec = np.asarray(st["activeIdxVec"], dtype=np.int64)
        shBgSd = float(st.get("sharedBackgroundSd", 0.0))
        shBgSdVec[bIdx] = shBgSd
        sigVec = np.asarray(st["sigOutVec"], dtype=np.float64)
        deadMask = st.get("deadReplicates")
        liveMask = (
            ~np.asarray(deadMask, dtype=bool)[actIdxVec]
            if deadMask is not None
            else np.ones(actIdxVec.size, dtype=bool)
        )
        if "hurdleStats" in st:
            canVec = np.asarray(st.get("canonicalSdVec", sigVec), dtype=np.float64)
            effSigVec = np.maximum(
                np.maximum(canVec, hurdlePoolSdVec[actIdxVec]), 1.0e-6
            )
            logSigMat[bIdx, actIdxVec[liveMask]] = np.log(effSigVec[liveMask])
            dispLogMat[bIdx, actIdxVec[liveMask]] = np.log(
                np.maximum(sigVec[liveMask], 1.0e-6)
            )
            medNullSd = float(
                np.median(effSigVec[liveMask] if np.any(liveMask) else effSigVec)
            )
            iccVec[bIdx] = (
                float(np.clip((shBgSd / medNullSd) ** 2, 0.0, 1.0))
                if medNullSd > 1.0e-12
                else 0.0
            )
        else:
            logVec = np.log(np.maximum(sigVec, 1.0e-6))
            logSigMat[bIdx, actIdxVec[liveMask]] = logVec[liveMask]
            dispLogMat[bIdx, actIdxVec[liveMask]] = logVec[liveMask]
            iccVec[bIdx] = float(st.get("sharedBackgroundIcc", 0.0))

    hasObsColVec = np.any(np.isfinite(logSigMat), axis=0)
    if not np.any(hasObsColVec):
        return {
            "valid": False,
            "numBlocks": int(nTotal),
            "numValidBlocks": 0,
            "gwLogSigVec": None,
            "gwNullSds": [],
            "blockDispersion": 0.0,
            "sharedBackgroundIcc": None,
            "sharedBackgroundSdMedian": 0.0,
            "logDivisor": float(priorLogDivisor),
            "baselineWindowBP": int(validBlocks[0]["baselineWindowBP"]),
        }

    gwLogSigVec = np.full(mFull, np.nan, dtype=np.float64)
    gwLogSigVec[hasObsColVec] = np.nanmedian(logSigMat[:, hasObsColVec], axis=0)

    diffMat = dispLogMat - gwLogSigVec[None, :]
    hasRowObsVec = np.any(np.isfinite(diffMat), axis=1)
    blockDevVec = (
        np.nanmean(diffMat[hasRowObsVec], axis=1)
        if np.any(hasRowObsVec)
        else np.empty(0)
    )
    blockDispersion = (
        float(_MAD_TO_SD * np.median(np.abs(blockDevVec)))
        if blockDevVec.size >= 2
        else 0.0
    )
    sharedBgIcc = float(np.clip(np.median(iccVec), 0.0, 1.0))

    return {
        "valid": True,
        "numBlocks": int(nTotal),
        "numValidBlocks": int(nValid),
        "gwLogSigVec": gwLogSigVec,
        "gwNullSds": [
            float(math.exp(x)) if np.isfinite(x) else float("nan") for x in gwLogSigVec
        ],
        "blockDispersion": float(blockDispersion),
        "sharedBackgroundIcc": float(sharedBgIcc),
        "sharedBackgroundSdMedian": float(np.median(shBgSdVec)),
        "logDivisor": float(priorLogDivisor),
        "baselineWindowBP": int(validBlocks[0]["baselineWindowBP"]),
    }


def _weightedMedian(valuesVec: np.ndarray, weightsVec: np.ndarray) -> float:
    """Compute the weighted median of finite values with non-negative weights."""
    valsArr = np.asarray(valuesVec, dtype=np.float64)
    wArr = np.asarray(weightsVec, dtype=np.float64)
    if valsArr.size == 0:
        return 0.0

    # keep finite entries with strictly positive weights
    finMask = np.isfinite(valsArr) & np.isfinite(wArr)
    posMask = finMask & (wArr > 0.0)
    if np.any(posMask):
        valsArr = valsArr[posMask]
        wArr = wArr[posMask]
    elif np.any(finMask):
        return float(np.median(valsArr[finMask]))
    else:
        return 0.0
    if valsArr.size == 1:
        return float(valsArr[0])
    wSum = float(np.sum(wArr))
    if not math.isfinite(wSum) or wSum <= 0.0:
        return float(np.median(valsArr))

    orderVec = np.argsort(valsArr, kind="mergesort")
    sValsVec = valsArr[orderVec]
    sWVec = wArr[orderVec]
    cumVec = np.cumsum(sWVec) / wSum
    idx = int(np.searchsorted(cumVec, 0.5, side="left"))
    if idx >= sValsVec.size:
        idx = int(sValsVec.size - 1)
    if abs(float(cumVec[idx]) - 0.5) <= 1.0e-12 and idx + 1 < sValsVec.size:
        return float(0.5 * (sValsVec[idx] + sValsVec[idx + 1]))
    return float(sValsVec[idx])


def moderateChromosomeNullScales(
    chromSummaries: Mapping[str, Mapping[str, Any]],
    *,
    priorDf: float = _DEFAULT_EB_PRIOR_DF,
    blockPrior: Mapping[str, Any] | None = None,
    normChroms: Sequence[str] | None = None,
) -> dict[str, Any]:
    r"""Moderate per-chromosome log null SDs toward a genome-wide replicate baseline.

    For each active chromosome :math:`c`, let :math:`\bar{d}_c` be its mean log-scale
    deviation from the genome-wide replicate baseline and fit the hierarchical model:

    .. math::

       \bar{d}_c \mid \delta_c \sim \mathcal{N}(\delta_c, s_{\mathrm{eff}, c}^2), \qquad
       \delta_c \sim t_\nu(0, \tau^2),

    where :math:`\nu = \text{priorDf}` (default Cauchy, :math:`\nu = 1`),
    :math:`\tau` is estimated by marginal maximum likelihood, and

    .. math::

       s_{\mathrm{eff}, c} = \sqrt{\mathrm{SE}_{\mathrm{sp}, c}^2 + \mathrm{SE}_{\mathrm{rep}, c}^2 + \hat{\sigma}_{\mathrm{auto}}^2}

    combines sampling SE with autosomal dispersion. When at least four active
    chromosomes are available, the genome-wide log replicate baseline and
    :math:`\hat{\sigma}_{\mathrm{auto}}` are estimated from the chromosome summaries
    (using ``normChroms`` when at least four are active); with fewer than four
    active chromosomes, ``blockPrior`` supplies the prior baseline and dispersion.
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

    normSet = frozenset(normChroms) if normChroms else None
    mFull = max(int(chromSummaries[c]["numReplicates"]) for c in chromKeys)
    logSigMat = np.full((nC, mFull), np.nan, dtype=np.float64)
    blockSeMat = np.full((nC, mFull), np.nan, dtype=np.float64)
    validWeightsVec = np.zeros(nC, dtype=np.float64)
    activeChromMaskVec = np.zeros(nC, dtype=bool)
    activeNormMaskVec = np.zeros(nC, dtype=bool)

    for idx, c in enumerate(chromKeys):
        st = chromSummaries[c]
        nValidC = int(st["numValidLoci"])
        if nValidC < 16 or int(st["hasVariation"]) == 0:
            continue
        actIdxVec = np.asarray(st["activeIdxVec"], dtype=np.int64)
        sigVec = np.asarray(st["sigOutVec"], dtype=np.float64)
        blockSeVec = np.asarray(st["blockSeVec"], dtype=np.float64)
        if (
            actIdxVec.size < 3
            or sigVec.ndim != 1
            or sigVec.size != actIdxVec.size
            or not bool(np.all(np.isfinite(sigVec) & (sigVec > 0.0)))
        ):
            continue
        blockSeCleanVec = np.where(
            np.isfinite(blockSeVec) & (blockSeVec >= 0.0), blockSeVec, 0.0
        )
        logSigMat[idx, actIdxVec] = np.log(sigVec)
        blockSeMat[idx, actIdxVec] = blockSeCleanVec
        validWeightsVec[idx] = float(nValidC)
        activeChromMaskVec[idx] = True
        if normSet is not None and c in normSet:
            activeNormMaskVec[idx] = True

    activeChromIdxVec = np.flatnonzero(activeChromMaskVec)
    activeNormIdxVec = np.flatnonzero(activeNormMaskVec)

    hasValidBlockPrior = (
        blockPrior is not None
        and bool(blockPrior.get("valid", False))
        and blockPrior.get("gwLogSigVec") is not None
    )
    priorVec: np.ndarray | None = None
    blockDispersion = 0.0
    if hasValidBlockPrior and blockPrior is not None:
        candPriorVec = np.asarray(blockPrior["gwLogSigVec"], dtype=np.float64)
        if (
            candPriorVec.ndim == 1
            and candPriorVec.size == mFull
            and np.any(np.isfinite(candPriorVec))
        ):
            priorVec = candPriorVec
            rawDisp = float(blockPrior.get("blockDispersion", 0.0))
            blockDispersion = max(0.0, rawDisp) if math.isfinite(rawDisp) else 0.0
        else:
            hasValidBlockPrior = False

    # use chromosome-level baseline for >= 4 active chromosomes
    useBlockPrior = hasValidBlockPrior and (activeChromIdxVec.size < 4)

    minActiveChroms = 1 if useBlockPrior else 2
    if activeChromIdxVec.size < minActiveChroms:
        return {
            "tauPrior": 0.0,
            "autosomalDispersion": float(blockDispersion) if useBlockPrior else 0.0,
            "moderationApplied": False,
            "usedBlockPrior": bool(useBlockPrior),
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
                    "blockSE": 0.0,
                    "combSE": 0.0,
                    "effSE": 0.0,
                    "dHat": 0.0,
                }
                for c in chromKeys
            },
        }

    gwLogSigVec = np.full(mFull, np.nan, dtype=np.float64)
    if useBlockPrior and priorVec is not None:
        gwLogSigVec[:] = priorVec

    # fill missing baseline entries using weighted medians over reference chromosomes
    refChromIdxVec = (
        activeNormIdxVec if activeNormIdxVec.size >= 4 else activeChromIdxVec
    )

    def _fillMissingBaseline(idxVec: np.ndarray) -> None:
        missingColsVec = np.flatnonzero(~np.isfinite(gwLogSigVec))
        if missingColsVec.size == 0 or idxVec.size == 0:
            return
        subLogMat = logSigMat[idxVec, :]
        subWVec = validWeightsVec[idxVec]
        for colIdx in missingColsVec:
            colValsVec = subLogMat[:, colIdx]
            finMaskVec = np.isfinite(colValsVec)
            if np.any(finMaskVec):
                gwLogSigVec[colIdx] = _weightedMedian(
                    colValsVec[finMaskVec], subWVec[finMaskVec]
                )

    _fillMissingBaseline(refChromIdxVec)
    if refChromIdxVec.size != activeChromIdxVec.size:
        _fillMissingBaseline(activeChromIdxVec)

    dMat = logSigMat - gwLogSigVec[None, :]
    dBarVec = np.zeros(nC, dtype=np.float64)
    repSeVec = np.zeros(nC, dtype=np.float64)
    blockSeChromVec = np.zeros(nC, dtype=np.float64)
    combSeVec = np.zeros(nC, dtype=np.float64)

    for idx in activeChromIdxVec:
        rowDVec = dMat[idx, :]
        finMaskVec = np.isfinite(rowDVec)
        nFin = int(np.count_nonzero(finMaskVec))
        dFinVec = rowDVec[finMaskVec]
        blockSeFinVec = blockSeMat[idx, finMaskVec]
        dBarVec[idx] = float(np.mean(dFinVec))
        repSeVec[idx] = (
            float(np.std(dFinVec, ddof=1) / math.sqrt(float(nFin)))
            if nFin >= 2
            else 0.15
        )
        blockSeChromVec[idx] = float(np.sqrt(np.mean(blockSeFinVec**2)))
        combSeVec[idx] = float(math.hypot(blockSeChromVec[idx], repSeVec[idx]))

    # subtract median sampling SE^2 so autosomal dispersion is not double-counted
    if activeChromIdxVec.size >= 4:
        blockSeChromVec[activeChromIdxVec] = 0.0
        combSeVec[activeChromIdxVec] = repSeVec[activeChromIdxVec]
        sigmaAutoTot = float(_MAD_TO_SD * np.median(np.abs(dBarVec[refChromIdxVec])))
        medCombSq = float(np.median(combSeVec[refChromIdxVec] ** 2))
        sigmaAuto = math.sqrt(max(0.0, sigmaAutoTot * sigmaAutoTot - medCombSq))
    elif useBlockPrior:
        sigmaAuto = float(blockDispersion)
    else:
        sigmaAuto = 0.0

    effSeVec = np.hypot(combSeVec, sigmaAuto)
    tauPrior = _fitHeavyTailPriorScale(
        dBarVec[activeChromIdxVec],
        np.maximum(effSeVec[activeChromIdxVec], 1.0e-4),
        priorDf=priorDfVal,
        allowSingle=useBlockPrior,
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
                "blockSE": 0.0,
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
        sigPooledVec = np.maximum(np.exp(baseVec), 1.0e-6)
        sigModeratedVec = np.maximum(np.exp(baseVec + dHat), 1.0e-6)
        perChromOut[c] = {
            "sigModeratedVec": sigModeratedVec,
            "sigPooledVec": sigPooledVec,
            "dBar": float(dBarVec[idx]),
            "repSE": float(repSeVec[idx]),
            "blockSE": float(blockSeChromVec[idx]),
            "combSE": float(combSeVec[idx]),
            "effSE": float(effSeVec[idx]),
            "dHat": float(dHat),
        }

    return {
        "tauPrior": float(tauPrior),
        "autosomalDispersion": float(sigmaAuto),
        "moderationApplied": True,
        "usedBlockPrior": bool(useBlockPrior),
        "perChrom": perChromOut,
    }


def _resolveSharedBackgroundIcc(
    chromSummaries: Mapping[str, Mapping[str, Any]],
    *,
    blockPrior: Mapping[str, Any] | None = None,
    normChroms: Sequence[str] | None = None,
) -> tuple[float, str]:
    """Select shared background ICC from active chromosome summaries or block prior."""
    normSet = frozenset(normChroms) if normChroms else None
    activeAll: list[tuple[str, float, float]] = []
    activeNorm: list[tuple[str, float, float]] = []

    # collect active chromosomes with finite non-negative ICC
    for chrom, st in chromSummaries.items():
        nValid = int(st.get("numValidLoci", 0))
        if nValid < 16 or int(st.get("hasVariation", 0)) == 0:
            continue
        iccVal = float(st.get("sharedBackgroundIcc", 0.0))
        if not math.isfinite(iccVal) or iccVal < 0.0:
            continue
        rec = (str(chrom), iccVal, float(nValid))
        activeAll.append(rec)
        if normSet is not None and chrom in normSet:
            activeNorm.append(rec)

    # use weighted median over >= 4 active normalization chromosomes
    chosenRecs = activeNorm if len(activeNorm) >= 4 else activeAll
    if len(chosenRecs) >= 4:
        iccVec = np.asarray([r[1] for r in chosenRecs], dtype=np.float64)
        wVec = np.asarray([r[2] for r in chosenRecs], dtype=np.float64)
        sourceLabel = (
            "chrom_autosomal_median" if len(activeNorm) >= 4 else "chrom_median"
        )
        return float(np.clip(_weightedMedian(iccVec, wVec), 0.0, 1.0)), sourceLabel

    # fall back to block prior for small panels (< 4 chromosomes)
    if (
        blockPrior is not None
        and bool(blockPrior.get("valid", False))
        and blockPrior.get("sharedBackgroundIcc") is not None
    ):
        return float(
            np.clip(float(blockPrior["sharedBackgroundIcc"]), 0.0, 1.0)
        ), "block_prior"

    if activeAll:
        iccVec = np.asarray([r[1] for r in activeAll], dtype=np.float64)
        wVec = np.asarray([r[2] for r in activeAll], dtype=np.float64)
        return float(np.clip(_weightedMedian(iccVec, wVec), 0.0, 1.0)), "chrom_median"
    return 0.0, "none"


def finalizeChromosomeBudgets(
    chromSummaries: Mapping[str, Mapping[str, Any]],
    *,
    priorDf: float = _DEFAULT_EB_PRIOR_DF,
    blockPrior: Mapping[str, Any] | None = None,
    includeUnmoderated: bool = True,
    normChroms: Sequence[str] | None = None,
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
        normChroms=normChroms,
    )
    tauPrior = float(ebFit["tauPrior"])
    sigmaAuto = float(ebFit["autosomalDispersion"])
    moderationApplied = bool(ebFit["moderationApplied"])
    usedBlockPrior = bool(ebFit["usedBlockPrior"])

    rhoBg, rhoBgSource = _resolveSharedBackgroundIcc(
        chromSummaries,
        blockPrior=blockPrior,
        normChroms=normChroms,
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
                "sharedBackgroundIccSource": rhoBgSource,
                "replicateNullSds": [0.0] * int(st["numActiveReplicates"]),
                "rawReplicateNullSds": [0.0] * int(st["numActiveReplicates"]),
                "ebModerationApplied": moderationApplied,
                "ebUsedBlockPrior": usedBlockPrior,
                "ebNullScaleTau": tauPrior,
                "ebAutosomalDispersion": sigmaAuto,
                "ebLogNullShiftRaw": 0.0,
                "ebLogNullShiftPost": 0.0,
                "ebBlockSe": 0.0,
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

        if not includeUnmoderated:
            unmoderatedBudgetFraction = float(core["budgetFraction"])
        elif np.allclose(rawSigVec, sigModVec, rtol=0.0, atol=1.0e-12):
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
            "sharedBackgroundIccSource": rhoBgSource,
            "replicateNullSds": [float(s) for s in sigModVec],
            "rawReplicateNullSds": [float(s) for s in rawSigVec],
            "ebModerationApplied": moderationApplied,
            "ebUsedBlockPrior": usedBlockPrior,
            "ebNullScaleTau": tauPrior,
            "ebAutosomalDispersion": sigmaAuto,
            "ebLogNullShiftRaw": float(ebC["dBar"]),
            "ebLogNullShiftPost": float(ebC["dHat"]),
            "ebBlockSe": float(ebC["blockSE"]),
            "ebReplicateSe": float(ebC["repSE"]),
            "ebCombinedSe": float(ebC["combSE"]),
            "ebEffectiveSe": float(ebC["effSE"]),
        }

    return outByChrom


def _shiftBlockPriorForProbe(
    primaryBlockPrior: Mapping[str, Any],
    probePerChrom: Mapping[str, Mapping[str, Any]],
    refPerChrom: Mapping[str, Mapping[str, Any]],
) -> dict[str, Any]:
    """Offset full-genome block prior by median window-to-reference log-scale and ICC differences."""
    baseGwLogVec = np.asarray(primaryBlockPrior["gwLogSigVec"], dtype=np.float64)
    mPrior = int(baseGwLogVec.size)
    shiftMat = np.full((len(probePerChrom), mPrior), np.nan, dtype=np.float64)
    probeIccs: list[float] = []
    refIccs: list[float] = []

    # collect log(sig_w / sig_ref) and ICC across chromosomes
    for rowIdx, chrom in enumerate(probePerChrom):
        pSt = probePerChrom[chrom]
        bSt = refPerChrom[chrom]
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
        pIccVal = float(pSt.get("sharedBackgroundIcc", 0.0))
        bIccVal = float(bSt.get("sharedBackgroundIcc", 0.0))
        if (
            np.isfinite(pIccVal)
            and pIccVal >= 0.0
            and np.isfinite(bIccVal)
            and bIccVal >= 0.0
        ):
            probeIccs.append(pIccVal)
            refIccs.append(bIccVal)

    # offset prior log scales by column medians
    deltaLogVec = np.zeros(mPrior, dtype=np.float64)
    for colIdx in range(mPrior):
        colVals = shiftMat[:, colIdx]
        finVals = colVals[np.isfinite(colVals)]
        if finVals.size > 0:
            deltaLogVec[colIdx] = float(np.median(finVals))
    shiftedGwLogVec = baseGwLogVec + deltaLogVec

    # offset prior ICC by median window-to-reference difference
    primaryPriorIcc = float(primaryBlockPrior.get("sharedBackgroundIcc", 0.0))
    if probeIccs and refIccs:
        shiftedIcc = float(
            np.clip(
                primaryPriorIcc
                + (float(np.median(probeIccs)) - float(np.median(refIccs))),
                0.0,
                1.0,
            )
        )
    else:
        shiftedIcc = primaryPriorIcc
    return {
        **primaryBlockPrior,
        "gwLogSigVec": shiftedGwLogVec,
        "gwNullSds": np.exp(shiftedGwLogVec).tolist(),
        "sharedBackgroundIcc": shiftedIcc,
    }


def _scaleProbeBudgetToRef(
    rawEntry: Mapping[str, Any],
    refEntry: Mapping[str, Any],
    primaryEntry: Mapping[str, Any],
    *,
    minBudget: float,
    maxBudget: float,
) -> dict[str, Any]:
    """Scale window budget outputs against the same-grid primary reference."""
    out = dict(rawEntry)

    def _calRatio(
        rVal: float,
        refVal: float,
        pVal: float,
        low: float,
        high: float,
    ) -> float:
        if refVal > 1.0e-9 and pVal > 1.0e-9:
            if rVal <= 0.0:
                return 0.0
            return float(np.clip(pVal * (rVal / refVal), low, high))
        # use additive offset at zero bounds so raw == ref gives primary
        return float(np.clip(pVal + (rVal - refVal), low, high))

    refBud = float(refEntry.get("budgetFraction", 0.0))
    pBud = float(primaryEntry.get("budgetFraction", 0.0))
    rBud = float(rawEntry.get("budgetFraction", 0.0))
    out["budgetFraction"] = _calRatio(
        rBud, refBud, pBud, minBudget if pBud > 1.0e-9 else 0.0, maxBudget
    )

    refPool = float(refEntry.get("pooledBudgetFraction", refBud))
    pPool = float(primaryEntry.get("pooledBudgetFraction", pBud))
    rPool = float(rawEntry.get("pooledBudgetFraction", rBud))
    out["pooledBudgetFraction"] = _calRatio(
        rPool, refPool, pPool, minBudget if pPool > 1.0e-9 else 0.0, maxBudget
    )

    refTBuds = refEntry.get("thresholdBudgets")
    pTBuds = primaryEntry.get("thresholdBudgets")
    rTBuds = rawEntry.get("thresholdBudgets")
    if (
        isinstance(refTBuds, Sequence)
        and isinstance(pTBuds, Sequence)
        and isinstance(rTBuds, Sequence)
        and len(refTBuds) == len(pTBuds) == len(rTBuds)
    ):
        # keep [0, 1] thresholdBudgets range as in finalizeChromosomeBudgets
        out["thresholdBudgets"] = [
            _calRatio(float(rVal), float(refVal), float(pVal), 0.0, 1.0)
            for refVal, pVal, rVal in zip(refTBuds, pTBuds, rTBuds)
        ]

    # scale shared background SD, replicate SDs, and ICC
    refShSd = float(refEntry.get("sharedBackgroundSd", 0.0))
    pShSd = float(primaryEntry.get("sharedBackgroundSd", 0.0))
    rShSd = float(rawEntry.get("sharedBackgroundSd", 0.0))
    if refShSd > 1.0e-12 and pShSd > 0.0 and rShSd >= 0.0:
        out["sharedBackgroundSd"] = float(max(0.0, pShSd * (rShSd / refShSd)))
    else:
        out["sharedBackgroundSd"] = float(max(0.0, pShSd + (rShSd - refShSd)))

    refSds = refEntry.get("replicateNullSds")
    pSds = primaryEntry.get("replicateNullSds")
    rSds = rawEntry.get("replicateNullSds")
    if (
        isinstance(refSds, Sequence)
        and isinstance(pSds, Sequence)
        and isinstance(rSds, Sequence)
        and len(refSds) == len(pSds) == len(rSds)
    ):
        calSds: list[float] = []
        for refS, pS, rS in zip(refSds, pSds, rSds):
            af, pf, rf = float(refS), float(pS), float(rS)
            if af > 1.0e-12 and pf > 0.0 and rf > 0.0:
                calSds.append(float(max(1.0e-6, pf * (rf / af))))
            else:
                calSds.append(float(max(0.0, pf + (rf - af))))
        out["replicateNullSds"] = calSds

    refIcc = float(refEntry.get("sharedBackgroundIcc", 0.0))
    pIcc = float(primaryEntry.get("sharedBackgroundIcc", 0.0))
    rIcc = float(rawEntry.get("sharedBackgroundIcc", 0.0))
    out["sharedBackgroundIcc"] = float(np.clip(pIcc + (rIcc - refIcc), 0.0, 1.0))
    return out


def finalizeProbeWindowBudgets(
    chromSummaries: Mapping[str, Mapping[str, Any]],
    probeWindowsBP: Sequence[int],
    *,
    priorDf: float = _DEFAULT_EB_PRIOR_DF,
    primaryBlockPrior: Mapping[str, Any] | None = None,
    primaryWindowBP: int | None = None,
    normChroms: Sequence[str] | None = None,
) -> dict[int, dict[str, dict[str, Any]]]:
    """Run Dawid-Skene budget finalization across chromosomes for each probed baseline window."""
    hasValidPrior = primaryBlockPrior is not None and bool(
        primaryBlockPrior.get("valid", False)
    )
    primaryFinalCache: dict[str, dict[str, Any]] | None = None
    refFinalCache: dict[str, dict[str, Any]] | None = None
    refBuilt = False

    # compute primary and coarse-grid reference budgets once
    def _getPrimaryAndRef() -> tuple[
        dict[str, dict[str, Any]], dict[str, dict[str, Any]] | None
    ]:
        nonlocal primaryFinalCache, refFinalCache, refBuilt
        if primaryFinalCache is None:
            primaryFinalCache = finalizeChromosomeBudgets(
                chromSummaries,
                priorDf=priorDf,
                blockPrior=primaryBlockPrior if hasValidPrior else None,
                includeUnmoderated=False,
                normChroms=normChroms,
            )
        if not refBuilt:
            refBuilt = True
            refPerChrom = {
                c: st["primaryProbeRef"]
                for c, st in chromSummaries.items()
                if "primaryProbeRef" in st
            }
            if refPerChrom:
                refBp = (
                    _shiftBlockPriorForProbe(
                        primaryBlockPrior, refPerChrom, chromSummaries
                    )
                    if (hasValidPrior and primaryBlockPrior is not None)
                    else None
                )
                refFinalCache = finalizeChromosomeBudgets(
                    refPerChrom,
                    priorDf=priorDf,
                    blockPrior=refBp,
                    includeUnmoderated=False,
                    normChroms=normChroms,
                )
        return primaryFinalCache, refFinalCache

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
        sameEffectiveTiles = all(
            float(perChromProbe[c].get("smoothTileWindow", -1.0)) > 0.0
            and abs(
                float(perChromProbe[c].get("smoothTileWindow", -1.0))
                - float(chromSummaries[c].get("smoothTileWindow", -2.0))
            )
            <= 1.0e-12
            for c in perChromProbe
        )
        isPrimaryWindow = (
            primaryWindowBP is not None and wVal == int(primaryWindowBP)
        ) or sameEffectiveTiles
        if isPrimaryWindow:
            bpArg: Mapping[str, Any] | None = (
                primaryBlockPrior if hasValidPrior else None
            )
            outByWindow[wVal] = finalizeChromosomeBudgets(
                perChromProbe,
                priorDf=priorDf,
                blockPrior=bpArg,
                includeUnmoderated=False,
                normChroms=normChroms,
            )
            continue

        bpArg = (
            _shiftBlockPriorForProbe(primaryBlockPrior, perChromProbe, chromSummaries)
            if (hasValidPrior and primaryBlockPrior is not None)
            else None
        )
        rawOut = finalizeChromosomeBudgets(
            perChromProbe,
            priorDf=priorDf,
            blockPrior=bpArg,
            includeUnmoderated=False,
            normChroms=normChroms,
        )
        primaryFinal, refFinal = _getPrimaryAndRef()
        if refFinal is None:
            outByWindow[wVal] = rawOut
            continue

        # scale sensitivity budgets against same-grid reference to cancel grid and GLS offsets
        calOut: dict[str, dict[str, Any]] = {}
        for chrom, rawEntry in rawOut.items():
            if chrom in refFinal and chrom in primaryFinal:
                stC = chromSummaries[chrom]
                calOut[chrom] = _scaleProbeBudgetToRef(
                    rawEntry,
                    refFinal[chrom],
                    primaryFinal[chrom],
                    minBudget=float(stC.get("minBudget", _DEFAULT_MIN_BUDGET)),
                    maxBudget=float(stC.get("maxBudget", _DEFAULT_MAX_BUDGET)),
                )
            else:
                calOut[chrom] = rawEntry
        outByWindow[wVal] = calOut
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
    sampleScales: np.ndarray | None = None,
    deadReplicates: np.ndarray | None = None,
    bgReplicateVar: np.ndarray | None = None,
    bgSharedVar: float | None = None,
    glsMean: np.ndarray | None = None,
    glsStandardError: np.ndarray | None = None,
    minBudget: float = _DEFAULT_MIN_BUDGET,
    maxBudget: float = _DEFAULT_MAX_BUDGET,
    minLogLikGain: float = _DEFAULT_MIN_LOG_LIK_GAIN,
    minClassSeparation: float = _DEFAULT_MIN_CLASS_SEPARATION,
    returnDetails: bool = False,
    baselineFloor: float | None = None,
    deadLocusMask: np.ndarray | None = None,
) -> float | tuple[float, dict[str, Any]]:
    """Estimate chromosome peak occupancy via variance-anchored Dawid-Skene Binomial EM.

    Routes through ``summarizeChromosomeNullScale(nBlocks=0)`` and
    ``fitDawidSkeneFromSubsampledC`` to fit the two-class Binomial mixture
    ``P(K = k) = (1 - pi1) Binom(m, p0) + pi1 Binom(m, p1)`` over active replicates.
    Non-degenerate estimates are bounded to ``[minBudget, maxBudget]``, while empty,
    constant, or all-zero tracks return ``0.0``.
    """
    returnDetailsVal = checkBool(returnDetails, "returnDetails")
    summ = summarizeChromosomeNullScale(
        trackMatrix,
        stepBP=stepBP,
        scaleBP=scaleBP,
        scaleMultiplier=scaleMultiplier,
        baselineWindowBP=baselineWindowBP,
        validMask=validMask,
        applyLog2p1=applyLog2p1,
        zThresholds=zThresholds,
        sampleScales=sampleScales,
        deadReplicates=deadReplicates,
        bgReplicateVar=bgReplicateVar,
        bgSharedVar=bgSharedVar,
        glsMean=glsMean,
        glsStandardError=glsStandardError,
        minBudget=minBudget,
        maxBudget=maxBudget,
        minLogLikGain=minLogLikGain,
        minClassSeparation=minClassSeparation,
        nBlocks=0,
        maxSubsample=_DEFAULT_BUDGET_SUBSAMPLE,
        baselineFloor=baselineFloor,
        deadLocusMask=deadLocusMask,
    )
    zSortedVec = np.asarray(summ["zThresholds"], dtype=np.float64)
    nZ = int(zSortedVec.size)
    nLoci = int(summ["numLoci"])
    nValid = int(summ["numValidLoci"])
    smoothBins = int(summ["smoothBins"])
    logDivisor = float(summ["logDivisor"])
    baselineFloorVal = summ["baselineFloor"]

    if nValid < 16:
        if not returnDetailsVal:
            return 0.0
        zeroList = [0.0] * nZ
        return 0.0, {
            "budgetMethod": "dawid_skene_binomial",
            "budgetFraction": 0.0,
            "pooledBudgetFraction": 0.0,
            "validFraction": float(nValid / nLoci) if nLoci > 0 else 0.0,
            "numLoci": nLoci,
            "numValidLoci": nValid,
            "numReplicates": int(summ["numReplicates"]),
            "numActiveReplicates": int(summ["numActiveReplicates"]),
            "stepBP": int(summ["stepBP"]),
            "scaleBP": float(summ["scaleBP"]),
            "baselineWindowBP": int(summ["baselineWindowBP"]),
            "smoothBins": smoothBins,
            "applyLog2p1": bool(summ["applyLog2p1"]),
            "baselineFloor": baselineFloorVal,
            "logDivisor": logDivisor,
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
            "replicateNullSds": [0.0] * int(summ["numActiveReplicates"]),
        }

    sharedBgIcc = float(summ["sharedBackgroundIcc"])
    sharedBgSd = float(summ["sharedBackgroundSd"])
    sigOutVec = np.asarray(summ["sigOutVec"], dtype=np.float64)
    medsVec = np.asarray(summ["medsVec"], dtype=np.float64)
    if baselineFloorVal is not None:
        medsVec = np.maximum(medsVec, 0.0)
    zEffVec = zSortedVec * math.sqrt(1.0 + sharedBgIcc)
    threshMat = medsVec[None, :] + zEffVec[:, None] * sigOutVec[None, :]

    core = _budget.fitDawidSkeneFromSubsampledC(
        summ["smoothedSubMat"],
        threshMat,
        nLoci,
        nValid,
        int(summ["numReplicates"]),
        smoothBins,
        int(summ["hasVariation"]),
        minBudget=float(summ["minBudget"]),
        maxBudget=float(summ["maxBudget"]),
        minLogLikGain=float(summ["minLogLikGain"]),
        minClassSeparation=float(summ["minClassSeparation"]),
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
        "stepBP": int(summ["stepBP"]),
        "scaleBP": float(summ["scaleBP"]),
        "baselineWindowBP": int(summ["baselineWindowBP"]),
        "smoothBins": int(core["smoothBins"]),
        "applyLog2p1": bool(summ["applyLog2p1"]),
        "baselineFloor": baselineFloorVal,
        "logDivisor": logDivisor,
        "zThresholds": tuple(float(z) for z in zSortedVec),
        "effectiveZThresholds": tuple(float(z) for z in zEffVec),
        "thresholdBudgets": list(core["thresholdBudgets"]),
        "pooledThresholdBudgets": list(core["thresholdBudgets"]),
        "thresholdPi1": list(core["thresholdPi1"]),
        "thresholdP0": list(core["thresholdP0"]),
        "thresholdP1": list(core["thresholdP1"]),
        "thresholdLogLikGain": list(core["thresholdLogLikGain"]),
        "sharedBackgroundSd": sharedBgSd,
        "sharedBackgroundIcc": sharedBgIcc,
        "replicateNullSds": [float(s) for s in sigOutVec],
    }
    return budgetFraction, details
