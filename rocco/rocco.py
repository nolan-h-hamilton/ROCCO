#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
==========================================================================
ROCCO: [R]obust [O]pen [C]hromatin Detection via [C]onvex [O]ptimization
==========================================================================

ROCCO consensus peak caller and YAML-driven CLI.
"""

from __future__ import annotations

import argparse
from collections.abc import Mapping, Sequence
from contextlib import nullcontext
import logging
import math
import os
from pathlib import Path
from pprint import pformat
import sys
import tempfile
from typing import Any
import uuid

import numpy as np
from scipy import stats

from rocco._checking import (
    check2dMatrix,
    checkArrayFinite,
    checkChoice,
    checkExistingFile,
    checkFloat,
    checkSameLength,
    checkUniformIntervals,
    checkUnitInterval,
)
from rocco._version import __version__
from rocco.config import (
    PeakConfig,
    RoccoConfig,
    applyConfigOverrides,
    loadConfig,
    resolveConfig,
)
from rocco.constants import (
    _COMPOSITE_DP_GAMMA_SCALE,
    _DEFAULT_BROAD_MAX_GAP_CAP_BP,
    _DEFAULT_BROAD_PARENT_GAMMA_MULTIPLIER,
    _DEFAULT_BROAD_UNSEEDED_QVALUE,
    _DEFAULT_BROAD_WEAK_Z,
    _DEFAULT_BUDGET_SUBSAMPLE,
    _DEFAULT_MAX_BUDGET,
    _DEFAULT_MIN_BUDGET,
    _DEFAULT_PRIOR_BLOCK_COUNT,
    _DEFAULT_PROBE_MAX_SUBSAMPLE,
    _DEFAULT_SCORE_COMPOSITE_WEIGHTS,
    _DEFAULT_NULL_BLOCKS,
    _FALLBACK_LENGTH_SCALE_BP,
    _FALLBACK_WORKING_SPAN_BP,
    _LONG_ZERO_WINDOW_BP,
    _PROB_DP_EXCESS_REF,
    _SENSITIVITY_GAMMA_FACTORS,
    _SHARED_BG_DOMINANCE_ICC,
    _UNMAPPABLE_SCORE_FLOOR,
)
from rocco.dp import resolveDpGamma, solve_chrom_exact
from rocco.given import (
    GivenTrackReader,
    estimateGivenTrackBudgets,
    finalizeGivenProbeWindowBudgets,
    scoreGivenLoci,
    summarizeGivenBudgetTrack,
)
from rocco.inference import (
    _LogDivisorAccumulator,
    _resolveBaselineWindowDetails,
    aggregateBlockPrior,
    computeAutoBaselineFloor,
    computeUnifiedLogDivisor,
    finalizeChromosomeBudgets,
    finalizeProbeWindowBudgets,
    resolveSensitivityWindowsBP,
    score_loci_wls,
    summarizeCalibrationBlock,
    summarizeChromosomeNullScale,
)
from rocco.readtracks import (
    _longTrueRunMask,
    _normalizationSampleMultipliers,
    _providedLengthScaleSummary,
    buildNormalization,
    estimateLengthScale,
    longAllZeroMask,
    openCcountsReader,
    readChromosomeTrack,
    sampleCalibrationBlocks,
)
import rocco.scores as posthoc_scores
from rocco.singlecell import executeSingleCellFits


logger = logging.getLogger(__name__)
_CHROM_SOLVE_PROCESS_STATE: dict[str, Any] | None = None
_CLI_HELP_HINT = "Run `rocco --help` for usage."


def _read_bed_records(
    bed_file: str,
) -> tuple[list[tuple[str, int, int]], bool]:
    records: list[tuple[str, int, int]] = []
    saw_extra_columns = False
    with open(bed_file, "r", encoding="utf-8") as handle:
        for line_num, line in enumerate(handle, start=1):
            line_ = line.strip()
            if line_ == "":
                continue
            fields = line_.split("\t")
            if len(fields) < 3:
                raise ValueError(
                    f"BED row {line_num} in {bed_file} has fewer than 3 columns."
                )
            if len(fields) > 3:
                saw_extra_columns = True
            records.append((str(fields[0]), int(fields[1]), int(fields[2])))
    return records, saw_extra_columns


def _merge_bed_records(
    records: list[tuple[str, int, int]],
    min_length_bp: int | None = None,
) -> list[tuple[str, int, int]]:
    if len(records) == 0:
        return []
    merged: list[list[str | int]] = []
    for chrom, start, end in sorted(records, key=lambda x: (x[0], x[1], x[2])):
        if len(merged) == 0:
            merged.append([chrom, int(start), int(end)])
            continue
        prev = merged[-1]
        if chrom == prev[0] and int(start) <= int(prev[2]):
            prev[2] = max(int(prev[2]), int(end))
            continue
        merged.append([chrom, int(start), int(end)])
    return [
        (str(chrom), int(start), int(end))
        for chrom, start, end in merged
        if min_length_bp is None or (int(end) - int(start)) >= int(min_length_bp)
    ]


def _write_bed_records(
    records: list[tuple[str, int, int]],
    output_file: str,
    name_features: bool = False,
) -> str:
    Path(output_file).parent.mkdir(parents=True, exist_ok=True)
    with open(output_file, "w", encoding="utf-8") as handle:
        for chrom, start, end in records:
            if name_features:
                feature_name = f"{chrom}_{start}_{end}"
                handle.write(f"{chrom}\t{start}\t{end}\t{feature_name}\n")
            else:
                handle.write(f"{chrom}\t{start}\t{end}\n")
    return output_file


def chrom_solution_to_bed(
    chromosome: str,
    intervals: np.ndarray,
    solution: np.ndarray,
    ID: str | None = None,
    check_gaps_intervals: bool = True,
    min_length_bp: int | None = None,
    output_dir: str | Path | None = None,
    chrom_end_bp: int | None = None,
    step_bp: int | None = None,
) -> str:
    """Convert the ROCCO-generated vector of decision variables for a given chromosome to a BED file."""
    checkSameLength(intervals, solution, "intervals", "solution")

    if check_gaps_intervals:
        _, inferredStep = checkUniformIntervals(intervals, "intervals", allowEmpty=True)
    else:
        inferredStep = int(intervals[1] - intervals[0]) if len(intervals) > 1 else None
    if step_bp is not None:
        step_ = int(step_bp)
    else:
        step_ = inferredStep if inferredStep is not None else 1
    filename = (
        f"rocco_{chromosome}.bed" if ID is None else f"rocco_{ID}_{chromosome}.bed"
    )
    output_file = (
        str(Path(output_dir) / filename) if output_dir is not None else filename
    )

    # solutions should be binary here, keep a 1/2 cutoff so tied or float-valued solutions behave sensibly
    selected_records: list[tuple[str, int, int]] = []
    for i in range(len(intervals)):
        if solution[i] > 0.50:
            start_bp = int(intervals[i])
            end_bp = start_bp + step_
            if chrom_end_bp is not None:
                end_bp = min(end_bp, int(chrom_end_bp))
            if end_bp > start_bp:
                selected_records.append((str(chromosome), start_bp, end_bp))
    merged_records = _merge_bed_records(
        selected_records,
        min_length_bp=min_length_bp,
    )
    return _write_bed_records(merged_records, output_file)


def combine_chrom_results(
    chrom_bed_files: list[str],
    output_file: str,
    name_features: bool = False,
) -> str:
    """Combine the results from individual chromosome solutions into a single BED file after running ROCCO on each chromosome."""
    printed_colct_msg = False

    if os.path.exists(output_file):
        logger.debug("Removing existing output file: %s", output_file)
        try:
            os.remove(output_file)
        except OSError:
            logger.debug("Could not remove existing output file: %s", output_file)
    combined_records: list[tuple[str, int, int]] = []
    for chrom_bed_file in chrom_bed_files:
        checkExistingFile(chrom_bed_file, "Chromosome BED file")
        chrom_records, saw_extra_columns = _read_bed_records(chrom_bed_file)
        if saw_extra_columns and not printed_colct_msg:
            logger.info(
                "More than 3 columns detected in the input BED files; extra columns will be ignored"
            )
            printed_colct_msg = True
        combined_records.extend(chrom_records)
    merged_records = _merge_bed_records(combined_records)
    return _write_bed_records(
        merged_records,
        output_file,
        name_features=name_features,
    )


def cscores_quantiles(
    chrom_scores: np.ndarray,
    quantiles: np.ndarray | None = None,
    add_newlines: bool = True,
) -> str:
    """Return a formatted string of quantiles for a locus-score array."""
    if quantiles is None:
        quantiles = np.array(
            [0.0, 0.01, 0.05, 0.25, 0.50, 0.75, 0.95, 0.975, 0.99, 1.0]
        )
    formatted = pformat(
        {
            f"Quantile={q}": round(
                float(np.quantile(chrom_scores, q=q, method="higher")), 4
            )
            for q in quantiles
        }
    )
    if add_newlines:
        return f"\n{formatted}\n"
    return formatted


_long_all_zero_mask = longAllZeroMask


def _budget_value(chrom_budget: Mapping[str, Any]) -> float:
    return float(chrom_budget["resolvedBudgetFraction"])


def _applyUnmappableFloor(
    scores: np.ndarray,
    chromData: Mapping[str, Any],
) -> np.ndarray:
    """Floor unmappable or blacklisted bins to `_UNMAPPABLE_SCORE_FLOOR` before DP solving."""
    mappableMask = chromData.get("mappableMask")
    if mappableMask is not None:
        floorMask = ~np.asarray(mappableMask, dtype=bool)
    else:
        blacklistMask = chromData.get("blacklistMask")
        floorMask = (
            np.asarray(blacklistMask, dtype=bool) if blacklistMask is not None else None
        )
    if floorMask is not None and np.any(floorMask):
        floored = np.array(scores, dtype=np.float64, copy=True)
        floored[floorMask] = _UNMAPPABLE_SCORE_FLOOR
        return floored
    return np.asarray(scores, dtype=np.float64)


def _logLengthScaleSummary(
    lengthScaleMeta: Mapping[str, Any],
    baselineWindowBP: int,
    peakCfg: PeakConfig,
) -> None:
    """Emit length-scale, baseline-window, and fallback/grid-limit diagnostic messages."""
    scaleBP = float(lengthScaleMeta["scaleBP"])
    ciLo = lengthScaleMeta.get("CILowerBP")
    ciHi = lengthScaleMeta.get("CIUpperBP")
    ciText = (
        f"({float(ciLo):.1f}, {float(ciHi):.1f})"
        if (ciLo is not None and ciHi is not None)
        else "None"
    )
    sampleResults = lengthScaleMeta.get("sampleResults") or ()
    sampleScales = [
        float(entry["scaleBP"])
        for entry in sampleResults
        if entry.get("scaleBP") is not None and np.isfinite(float(entry["scaleBP"]))
    ]
    spreadText = (
        f", sampleSpread=({min(sampleScales):.1f}...{max(sampleScales):.1f} bp)"
        if len(sampleScales) >= 2
        else ""
    )
    logger.info(
        "Length scale (%s, status=%s): scaleBP=%.1f, 95%% CI=%s%s, workingSpanBP=%.1f (%d bins) -> baselineWindowBP=%d bp (scaleMultiplier=%.2f)",
        lengthScaleMeta["method"],
        lengthScaleMeta["status"],
        scaleBP,
        ciText,
        spreadText,
        float(lengthScaleMeta["workingSpanBP"]),
        int(lengthScaleMeta["workingSpanIntervals"]),
        int(baselineWindowBP),
        float(peakCfg.scaleMultiplier),
    )
    # log warning when scaleMultiplier * scaleBP reaches 3 * tileBP floor
    if bool(lengthScaleMeta.get("hitTileFloor", False)):
        logger.warning(
            "Requested baseline window %d bp (scaleMultiplier=%.2f * scaleBP=%.1f bp) is below the 3 * tileBP lower bound (%d bp); using baselineWindowBP=%d bp (hitTileFloor=true)",
            int(lengthScaleMeta.get("rawBaselineWindowBP", baselineWindowBP)),
            float(peakCfg.scaleMultiplier),
            scaleBP,
            int(lengthScaleMeta.get("tileFloorBP", baselineWindowBP)),
            int(baselineWindowBP),
        )
    if bool(lengthScaleMeta.get("usedFallback", False)):
        logger.warning(
            "Length-scale estimation fell back to %.1f bp (reason=%s); override via peakParams.lengthScaleBP, peakParams.scaleMultiplier, or peakParams.lengthScaleOptions",
            scaleBP,
            lengthScaleMeta.get("fallbackReason", "unknown"),
        )
    lowerLimited = [
        str(entry.get("sampleID", "?"))
        for entry in sampleResults
        if bool(entry.get("lowerGridLimited", False))
    ]
    upperLimited = [
        str(entry.get("sampleID", "?"))
        for entry in sampleResults
        if bool(entry.get("upperGridLimited", False))
    ]
    if lowerLimited or upperLimited:
        logger.warning(
            "Length-scale grid limit hit (lower=%s, upper=%s); adjust peakParams.lengthScaleOptions, peakParams.lengthScaleBP, or peakParams.scaleMultiplier if needed",
            lowerLimited or "none",
            upperLimited or "none",
        )


def _logBudgetDiagnosticWarnings(
    chromCache: Mapping[str, Mapping[str, Any]],
    chromBudgets: Mapping[str, Mapping[str, Any]],
    *,
    blockPrior: Mapping[str, Any] | None = None,
    sensitivityPath: str | None = None,
) -> None:
    """Warn on shared-background variance dominance or active-vs-unmoderated chromosome rank inversion."""
    hintSuffix = (
        f" Inspect {sensitivityPath} or override peakParams.budget, peakParams.scaleChromBudgets, peakParams.scaleMultiplier, or peakParams.lengthScaleBP."
        if sensitivityPath
        else " Override peakParams.budget, peakParams.scaleChromBudgets, peakParams.scaleMultiplier, or peakParams.lengthScaleBP if needed."
    )
    rhoBg: float | None = None
    iccs = [
        float(bm["sharedBackgroundIcc"])
        for bm in chromBudgets.values()
        if float(bm.get("budgetFraction", 0.0)) > 0.0
        and bm.get("sharedBackgroundIcc") is not None
    ]
    if iccs:
        rhoBg = float(np.median(iccs))
    elif (
        blockPrior is not None
        and bool(blockPrior.get("valid", False))
        and blockPrior.get("sharedBackgroundIcc") is not None
    ):
        rhoBg = float(blockPrior["sharedBackgroundIcc"])

    if rhoBg is not None and rhoBg > _SHARED_BG_DOMINANCE_ICC:
        logger.warning(
            "Shared background variance dominates noise (rho_bg=%.3f, shBg/medNull=%.3f > %.3f).%s",
            rhoBg,
            math.sqrt(rhoBg),
            math.sqrt(_SHARED_BG_DOMINANCE_ICC),
            hintSuffix,
        )

    # check given sigma calibration against empirical background z-score spread
    givenCalEntries = [
        (float(cd["bgNullScale"]), str(cd.get("bgSharedVarMode", "fixed")))
        for cd in chromCache.values()
        if cd.get("scoringMethod") == "given"
        and int(cd.get("bgScoreSampleCount", 0)) >= 32
        and math.isfinite(float(cd.get("bgNullScale", 1.0)))
        and float(cd.get("bgNullScale", 1.0)) > 0.0
    ]
    if givenCalEntries:
        medBgNullScale = float(np.median([val for val, _ in givenCalEntries]))
        anyFixedMode = any(mode == "fixed" for _, mode in givenCalEntries)
        if medBgNullScale > 1.35:
            if anyFixedMode:
                logger.warning(
                    "Given sigma appears underdispersed relative to background spread (median z null SD=%.2f); "
                    "consider `peakParams.scoreBgSharedVar: empirical` or explicit `peakParams.budget`/`selectionPenalty`.%s",
                    medBgNullScale,
                    hintSuffix,
                )
            else:
                logger.warning(
                    "Given sigma remains underdispersed after empirical background variance estimation "
                    "(median z null SD=%.2f), suggesting multiplicative or non-Gaussian miscalibration; "
                    "consider explicit `peakParams.budget`/`selectionPenalty`.%s",
                    medBgNullScale,
                    hintSuffix,
                )
        elif medBgNullScale < 0.65:
            logger.warning(
                "Given sigma appears conservative relative to background spread (median z null SD=%.2f), "
                "which can occur for pre-shrunk posterior tracks and attenuate automatic occupancy estimates.%s",
                medBgNullScale,
                hintSuffix,
            )

    modBuds: list[float] = []
    rawBuds: list[float] = []
    for chrom in chromCache:
        bm = chromBudgets.get(chrom)
        if bm is None:
            continue
        modVal = float(bm.get("budgetFraction", 0.0))
        rawVal = float(bm.get("unmoderatedBudgetFraction", modVal))
        if modVal > 0.0 and rawVal > 0.0:
            modBuds.append(modVal)
            rawBuds.append(rawVal)
    if len(modBuds) >= 4:
        modVec = np.asarray(modBuds, dtype=np.float64)
        rawVec = np.asarray(rawBuds, dtype=np.float64)
        if float(np.std(modVec)) > 1.0e-12 and float(np.std(rawVec)) > 1.0e-12:
            corrR = float(np.corrcoef(modVec, rawVec)[0, 1])
            if np.isfinite(corrR) and corrR < 0.0:
                logger.warning(
                    "Unmoderated per-chromosome null scales would invert chromosome budget ranks relative to EB-moderated budgets (Pearson r=%.3f across %d chromosomes).%s",
                    corrR,
                    len(modBuds),
                    hintSuffix,
                )


def _effectiveSolveBudget(
    chromBudget: Mapping[str, Any],
    *,
    explicitBudget: float | None = None,
) -> float:
    """Return chromosome DP budget, zeroing auto-budget contigs with no Dawid-Skene signal."""
    if explicitBudget is None:
        threshBuds = chromBudget.get("thresholdBudgets")
        if (
            threshBuds
            and float(np.median(np.asarray(threshBuds, dtype=np.float64))) <= 0.0
        ):
            return 0.0
    return _budget_value(chromBudget)


def _solveChromWithMode(
    solveScores: np.ndarray,
    chromData: Mapping[str, Any],
    *,
    budget: float | None,
    gamma: float,
    selectionPenalty: float | None,
) -> tuple[np.ndarray, float, dict[str, Any]]:
    """Solve one chromosome DP, matching transition scale and guards to ``scoreMode``.

    1. For unit-calibrated Z-score modes (``student``, ``wald``), delegates
       directly to ``solve_chrom_exact`` with unchanged parameters.
    2. For ``prob`` scores in ``[0, 1]``, enforces the ``0.5`` null floor at zero
       threshold, guards ceiling saturation and flat score ties under budget
       quantiles, and scales ``gamma`` by ``min(1 - lambda, 2 * (lambda - pFloor)) / 2``.
    3. For ``composite`` scores on the ``log2`` scale, guards zero-gap bridging
       and scales ``gamma`` structurally by ``0.33 * max(c1, c3)``.
    """
    scoreMode = str(chromData.get("scoreMode", "student"))
    if scoreMode not in ("prob", "composite") or solveScores.size == 0:
        return solve_chrom_exact(
            solveScores,
            budget=budget,
            gamma=gamma,
            selection_penalty=selectionPenalty,
            return_details=True,
        )

    budgetVal: float | None = None
    targetCount: int | None = None
    pFloor = 0.0
    if selectionPenalty is not None:
        lam = float(selectionPenalty)
        budgetModeLabel = "manual_selection_penalty"
    elif budget is not None:
        budgetVal = checkUnitInterval(
            float(budget),
            "budget",
            includeZero=True,
            includeOne=True,
        )
        targetCount = int(np.floor(solveScores.size * budgetVal))
        budgetModeLabel = "soft_selection_penalty"
        if budgetVal <= 0.0:
            lam = (
                1.0 + 1.0e-6
                if scoreMode == "prob"
                else float(np.max(solveScores)) + 1.0
            )
        elif budgetVal >= 1.0:
            lam = 0.0
        else:
            qVal = float(1.0 - budgetVal)
            lam = float(max(0.0, np.quantile(solveScores, qVal)))
            if scoreMode == "prob":
                rawProbThresh = chromData.get("scoreProbThreshold")
                if rawProbThresh is not None and float(rawProbThresh) == 0.0:
                    # keep penalty at or above the 0.5 null center under zero threshold
                    lam = max(lam, 0.5)
                if lam >= 1.0 - 1.0e-6:
                    # cap saturated [0, 1] ceiling quantiles so peaks retain positive headroom
                    lam = 0.95
                else:
                    # lift penalty above tied background scores so background gaps incur positive loss
                    mMask = chromData.get("mappableMask")
                    mapScoresVec = (
                        solveScores[np.asarray(mMask, dtype=bool)]
                        if mMask is not None
                        else solveScores[solveScores >= 0.0]
                    )
                    if mapScoresVec.size > 0:
                        tol = 1.0e-12 * lam if lam > 0.0 else 0.0
                        tieFrac = float(
                            np.count_nonzero(np.abs(mapScoresVec - lam) <= tol)
                        ) / float(mapScoresVec.size)
                        if tieFrac >= 0.01 or lam <= 0.0:
                            aboveVec = mapScoresVec[mapScoresVec > lam + tol]
                            if aboveVec.size > 0:
                                pFloor = lam
                                qLift = float(np.quantile(aboveVec, 0.05))
                                if qLift <= pFloor + tol:
                                    qLift = float(np.max(aboveVec))
                                lam = 0.5 * (pFloor + qLift)
                            else:
                                lam = 1.0 + 1.0e-6
            elif scoreMode == "composite" and lam <= 0.0:
                # enforce a small positive penalty so zero-floored gaps are not bridged
                mMask = chromData.get("mappableMask")
                posMask = (
                    (solveScores > 0.0) & np.asarray(mMask, dtype=bool)
                    if mMask is not None
                    else (solveScores > 0.0)
                )
                posVals = solveScores[posMask]
                lam = (
                    0.5 * float(np.quantile(posVals, 0.05))
                    if posVals.size > 0
                    else 1.0e-6
                )
    else:
        lam = 0.0
        budgetModeLabel = "unpenalized"

    if scoreMode == "prob":
        # bound transition cost by upper margin (1 - lam) and gap loss (2 * (lam - pFloor))
        headroom = min(max(1.0 - lam, 0.0), max(2.0 * (lam - pFloor), 0.0))
        effGamma = float(gamma) * (headroom / _PROB_DP_EXCESS_REF)
    else:
        compWeights = chromData.get(
            "scoreCompositeWeights",
            _DEFAULT_SCORE_COMPOSITE_WEIGHTS,
        )
        cScale = max(float(compWeights[0]), float(compWeights[2]))
        if cScale <= 0.0:
            cScale = 1.0
        rawScoreScale = chromData.get("compositeScoreScale", 1.0)
        scoreScale = float(rawScoreScale) if rawScoreScale is not None else 1.0
        if not math.isfinite(scoreScale) or scoreScale <= 0.0:
            scoreScale = 1.0
        effGamma = float(gamma) * _COMPOSITE_DP_GAMMA_SCALE * cScale * scoreScale

    sol, obj, meta = solve_chrom_exact(
        solveScores,
        budget=None,
        gamma=effGamma,
        selection_penalty=lam,
        return_details=True,
    )
    meta["budget_mode"] = budgetModeLabel
    meta["effective_gamma"] = float(effGamma)
    if budgetVal is not None and selectionPenalty is None:
        meta["budget"] = float(budgetVal)
        meta["budget_target_count"] = int(targetCount or 0)
    return sol, float(obj), meta


def _solve_cached_chromosome(chrom_: str) -> tuple[str, float, dict, np.ndarray, str]:
    state = _CHROM_SOLVE_PROCESS_STATE
    if state is None:
        raise RuntimeError("Chromosome solve state is not initialized")
    chrom_data = state["chrom_cache"][chrom_]
    raw_scores = np.asarray(chrom_data["scores"], dtype=np.float64)
    checkArrayFinite(raw_scores, f"{chrom_}.scores")
    chrom_gamma = checkFloat(
        chrom_data.get("dpGamma", chrom_data["gamma"]),
        f"{chrom_}.dpGamma",
        minVal=0.0,
    )
    # apply unmappable exclusion floor before chain DP solve
    solve_scores = _applyUnmappableFloor(raw_scores, chrom_data)

    chrom_budget_val: float | None = None
    if state["selection_penalty"] is None:
        chrom_budget_val = checkUnitInterval(
            _effectiveSolveBudget(
                state["chrom_budgets"][chrom_],
                explicitBudget=state.get("explicit_budget"),
            ),
            f"{chrom_}.budget",
            includeZero=True,
            includeOne=True,
        )
    chrom_sol, chrom_obj, chrom_meta = _solveChromWithMode(
        solve_scores,
        chrom_data,
        budget=chrom_budget_val,
        gamma=chrom_gamma,
        selectionPenalty=state["selection_penalty"],
    )
    chrom_outfile = chrom_solution_to_bed(
        chrom_,
        chrom_data["intervals"],
        chrom_sol,
        state["run_id"],
        check_gaps_intervals=True,
        min_length_bp=state["min_length_bp"],
        output_dir=state.get("output_dir"),
        chrom_end_bp=chrom_data.get("endBP"),
        step_bp=chrom_data.get("intervalBP"),
    )
    return chrom_, float(chrom_obj), chrom_meta, chrom_sol, chrom_outfile


def _formatNormSummary(normMeta: Mapping[str, Any]) -> str:
    method = str(normMeta.get("method", "NONE"))
    parts: list[str] = []
    usedChroms = normMeta.get("usedChromosomes")
    if usedChroms:
        parts.append(f"{len(usedChroms)} chroms")
    egs = normMeta.get("effectiveGenomeSizeBP")
    if egs is not None:
        parts.append(f"effectiveGenomeSize={int(egs):,} bp")
    factors = normMeta.get("sourceFactors")
    if factors:
        parts.append("factors=[" + ", ".join(f"{float(v):.2f}" for v in factors) + "]")
    elif normMeta.get("pairFactors"):
        parts.append(f"{len(normMeta['pairFactors'])} treatment/control pairs")
    return f"{method} ({', '.join(parts)})" if parts else method


def _build_given_chrom_cache(
    config: RoccoConfig,
    *,
    prefixSpoolDir: str | None = None,
) -> tuple[dict[str, dict[str, Any]], dict[str, Any]]:
    genomeCfg = config.genomeParams
    inputCfg = config.inputParams
    countingCfg = config.countingParams
    peakCfg = config.peakParams
    assert inputCfg.signalTrack is not None and inputCfg.sigmaTrack is not None
    assert peakCfg.lengthScaleBP is not None

    chrom_cache: dict[str, dict[str, Any]] = {}
    intervalSizeBP = int(countingCfg.intervalSizeBP)
    lowMemory = bool(countingCfg.lowMemory)
    retainGlsForPeaks = peakCfg.peakMode is not None
    detrend = bool(peakCfg.signalDetrend)
    bgSharedVarSpec = (
        0.0 if peakCfg.scoreBgSharedVar is None else peakCfg.scoreBgSharedVar
    )

    normMeta: dict[str, Any] = {
        "method": "NONE",
        "usedChromosomes": list(genomeCfg.chromosomes),
    }
    lengthScaleMeta = _providedLengthScaleSummary(
        int(peakCfg.lengthScaleBP),
        intervalBP=intervalSizeBP,
        sampleCount=1,
    )
    if detrend:
        windowDetails = _resolveBaselineWindowDetails(
            float(lengthScaleMeta["scaleBP"]),
            peakCfg.scaleMultiplier,
            stepBP=intervalSizeBP,
        )
        baselineWindowBP = int(windowDetails["windowBP"])
        lengthScaleMeta = {
            **lengthScaleMeta,
            "baselineWindowBP": baselineWindowBP,
            "rawBaselineWindowBP": int(windowDetails["rawWindowBP"]),
            "tileFloorBP": int(windowDetails["tileFloorBP"]),
            "hitTileFloor": bool(windowDetails["hitTileFloor"]),
        }
        _logLengthScaleSummary(lengthScaleMeta, baselineWindowBP, peakCfg)
    else:
        baselineWindowBP = 0
        lengthScaleMeta = {
            **lengthScaleMeta,
            "baselineWindowBP": 0,
            "rawBaselineWindowBP": 0,
            "tileFloorBP": 0,
            "hitTileFloor": False,
        }
        logger.info(
            "Length scale (provided, status=provided): scaleBP=%.1f, workingSpanBP=%.1f (%d bins) | signalDetrend=False",
            float(lengthScaleMeta["scaleBP"]),
            float(lengthScaleMeta["workingSpanBP"]),
            int(lengthScaleMeta["workingSpanIntervals"]),
        )

    bypassBudgetCalibration = (peakCfg.selectionPenalty is not None) or (
        str(peakCfg.budgetMode).lower() == "flat"
    )
    sensitivityPlan = (
        resolveSensitivityWindowsBP(
            baselineWindowBP,
            lengthScaleMeta=lengthScaleMeta,
            scaleMultiplier=peakCfg.scaleMultiplier,
            stepBP=intervalSizeBP,
        )
        if (
            detrend
            and config.outputParams.writeSensitivity
            and not bypassBudgetCalibration
        )
        else None
    )
    blockPrior = {
        "valid": False,
        "numBlocks": 0,
        "numValidBlocks": 0,
        "gwLogSigVec": None,
        "gwNullSds": [],
        "blockDispersion": 0.0,
        "sharedBackgroundIcc": None,
        "sharedBackgroundSdMedian": 0.0,
        "logDivisor": 1.0,
        "baselineWindowBP": baselineWindowBP if detrend else None,
    }

    nChromsCfg = max(1, len(genomeCfg.chromosomes))
    perChromBudgetCap = min(
        _DEFAULT_BUDGET_SUBSAMPLE,
        max(25_000, 600_000 // nChromsCfg),
    )
    if lowMemory:
        perChromBudgetCap = min(
            perChromBudgetCap,
            max(16_384, 250_000 // nChromsCfg),
        )
    probeSubCap = min(_DEFAULT_PROBE_MAX_SUBSAMPLE, perChromBudgetCap)

    budgetSummaries: dict[str, dict[str, Any]] = {}
    with GivenTrackReader(
        inputCfg.signalTrack,
        inputCfg.sigmaTrack,
        chromosomes=genomeCfg.chromosomes,
        chromSizes=genomeCfg.chromSizes,
        binSizeBP=intervalSizeBP,
    ) as givenReader:
        for chromIndex, chrom in enumerate(genomeCfg.chromosomes):
            logger.debug("Reading given signal/sigma track: %s", chrom)
            track = givenReader.readChromosome(
                chrom,
                genomeCfg.chromSizes[chrom],
                blacklistRanges=genomeCfg.blacklistRanges.get(chrom),
                release=True,
            )
            if track is None:
                logger.warning(
                    "Skipping chromosome %s: no valid signal/sigma bins found", chrom
                )
                continue

            chromIntervals = np.asarray(track["intervals"], dtype=np.int64)
            signalVec = np.asarray(track["signalVec"], dtype=np.float64)
            sigmaVec = np.asarray(track["sigmaVec"], dtype=np.float64)
            blacklistMask = np.asarray(track["blacklistMask"], dtype=bool)
            mappableMask = np.asarray(track["mappableMask"], dtype=bool)
            intervalBP = int(track["binSizeBP"])
            endBP = int(track["endBP"])

            chromScores, scoreDetails = scoreGivenLoci(
                signalVec,
                sigmaVec,
                intervalBP=intervalBP,
                validMask=mappableMask,
                baselineWindowBP=baselineWindowBP if detrend else None,
                detrend=detrend,
                bgSharedVar=bgSharedVarSpec,
                scoreMode=peakCfg.scoreMode,
                minEffect=peakCfg.scoreMinEffect,
                compositeWeights=peakCfg.scoreCompositeWeights,
                compositeThreshold=peakCfg.scoreCompositeThreshold,
                probThreshold=peakCfg.scoreProbThreshold,
                acfMaxLagBP=float(lengthScaleMeta["workingSpanBP"]),
                returnDetails=True,
            )

            if not bypassBudgetCalibration:
                budgetSummaries[chrom] = summarizeGivenBudgetTrack(
                    signalVec,
                    sigmaVec,
                    validMask=mappableMask,
                    intervalBP=intervalBP,
                    baselineWindowBP=baselineWindowBP if detrend else None,
                    detrend=detrend,
                    bgSharedVar=bgSharedVarSpec,
                    detrendedMeanVec=scoreDetails["mean_unfloored"],
                    effSdVec=scoreDetails["effectiveStandardError"],
                    bgSharedVarVal=float(scoreDetails["bgSharedVar"]),
                    maxSubsample=perChromBudgetCap,
                    probeWindowsBP=(
                        sensitivityPlan["allProbeWindowsBP"]
                        if (detrend and sensitivityPlan is not None)
                        else None
                    ),
                    probeMaxSubsample=probeSubCap,
                )

            dpGamma = resolveDpGamma(peakCfg.gamma, intervalBP)
            cacheEntry: dict[str, Any] = {
                "intervals": chromIntervals,
                "scores": chromScores,
                "blacklistMask": blacklistMask,
                "mappableMask": mappableMask,
                "gamma": float(peakCfg.gamma),
                "dpGamma": float(dpGamma),
                "intervalBP": int(intervalBP),
                "endBP": int(endBP),
                "numLoci": int(chromScores.shape[0]),
                "sampleMultipliers": np.ones(1, dtype=np.float64),
                "signalPreparation": (
                    "givenSignalRollingMedian" if detrend else "givenSignalDirect"
                ),
                "scoringMethod": "given",
                "scoreMode": str(peakCfg.scoreMode),
                "compositeScoreScale": float(scoreDetails["compositeScoreScale"]),
                "scoreShotNoise": False,
                "scoreCompositeWeights": tuple(peakCfg.scoreCompositeWeights),
                "scoreCompositeThreshold": float(peakCfg.scoreCompositeThreshold),
                "scoreProbThreshold": float(peakCfg.scoreProbThreshold),
                "bgSharedVar": float(scoreDetails["bgSharedVar"]),
                "bgSharedVarMode": str(scoreDetails["bgSharedVarMode"]),
                "bgScoreAutocorrVec": np.asarray(
                    scoreDetails["bgScoreAutocorrVec"], dtype=np.float64
                ),
                "bgScoreSampleCount": int(scoreDetails["bgScoreSampleCount"]),
                "bgNullCenter": float(scoreDetails["bgNullCenter"]),
                "bgNullScale": float(scoreDetails["bgNullScale"]),
                "centeringMethod": str(scoreDetails["centeringMethod"]),
                "centeringWindowBP": int(scoreDetails["centeringWindowBP"]),
                "centeringWindowBins": int(scoreDetails["centeringWindowBins"]),
                "baselineFloor": None,
            }
            if bypassBudgetCalibration:
                nMapLoci = int(np.count_nonzero(mappableMask))
                mappableFrac = (
                    float(nMapLoci / mappableMask.size)
                    if mappableMask.size > 0
                    else 1.0
                )
                cacheEntry["budgetMetadata"] = {
                    "budgetMethod": (
                        "manual_selection_penalty"
                        if peakCfg.selectionPenalty is not None
                        else "explicit_flat"
                    ),
                    "budgetFraction": 0.0,
                    "pooledBudgetFraction": 0.0,
                    "unmoderatedBudgetFraction": 0.0,
                    "validFraction": mappableFrac,
                    "numLoci": int(chromScores.shape[0]),
                    "numValidLoci": nMapLoci,
                    "baselineWindowBP": int(baselineWindowBP if detrend else 0),
                    "bypassed": True,
                }

            if retainGlsForPeaks:
                effectMeanVec = np.asarray(
                    scoreDetails.get("mean", chromScores),
                    dtype=np.float32,
                )
                statScoresRaw = scoreDetails.get("statScores")
                if lowMemory and prefixSpoolDir is not None:
                    meanPath = os.path.join(
                        prefixSpoolDir, f"effect_mean_{chromIndex}.npy"
                    )
                    np.save(meanPath, effectMeanVec, allow_pickle=False)
                    cacheEntry["effectMeanSpoolPath"] = meanPath
                    if statScoresRaw is not None:
                        statPath = os.path.join(
                            prefixSpoolDir, f"stat_scores_{chromIndex}.npy"
                        )
                        np.save(
                            statPath,
                            np.asarray(statScoresRaw, dtype=np.float32),
                            allow_pickle=False,
                        )
                        cacheEntry["statScoresSpoolPath"] = statPath
                else:
                    cacheEntry["effectMean"] = effectMeanVec
                    if statScoresRaw is not None:
                        cacheEntry["statScores"] = np.asarray(
                            statScoresRaw, dtype=np.float32
                        )

            chrom_cache[chrom] = cacheEntry
            if logger.isEnabledFor(logging.DEBUG):
                logger.debug(
                    "%s given-track scores:%s", chrom, cscores_quantiles(chromScores)
                )

    if len(chrom_cache) == 0:
        raise ValueError("No chromosome tracks were available for inference")

    probeBudgetsByWindow: dict[int, dict[str, dict[str, Any]]] = {}
    if budgetSummaries:
        budgetMetaByChrom = estimateGivenTrackBudgets(budgetSummaries)
        for chrom, bMeta in budgetMetaByChrom.items():
            chrom_cache[chrom]["budgetMetadata"] = bMeta
        if detrend and sensitivityPlan is not None:
            probeBudgetsByWindow = finalizeGivenProbeWindowBudgets(
                budgetSummaries,
                sensitivityPlan["allProbeWindowsBP"],
                primaryWindowBP=baselineWindowBP,
                primaryBudgets=budgetMetaByChrom,
            )
        budgetSummaries.clear()

    for chrom, data in chrom_cache.items():
        data["lengthScale"] = lengthScaleMeta
        data["blockPrior"] = blockPrior
        data["sensitivityPlan"] = sensitivityPlan
        data["probeBudgetsByWindow"] = probeBudgetsByWindow
        if not bypassBudgetCalibration:
            logger.debug(
                "%s EB occupancy budget estimate: %s", chrom, data["budgetMetadata"]
            )

    totalBins = sum(int(data["intervals"].size) for data in chrom_cache.values())
    chromBudFracs = [
        float(data["budgetMetadata"]["budgetFraction"])
        for data in chrom_cache.values()
        if isinstance(data.get("budgetMetadata"), Mapping)
        and "budgetFraction" in data["budgetMetadata"]
    ]
    if chromBudFracs and not bypassBudgetCalibration:
        logger.info(
            "Scored %d chromosomes (%s bins, %d bp): EB occupancy budget range %.2f%%...%.2f%%",
            len(chrom_cache),
            f"{totalBins:,}",
            intervalSizeBP,
            100.0 * min(chromBudFracs),
            100.0 * max(chromBudFracs),
        )
    else:
        logger.info(
            "Scored %d chromosomes (%s bins, %d bp)",
            len(chrom_cache),
            f"{totalBins:,}",
            intervalSizeBP,
        )

    return chrom_cache, normMeta


def _build_chrom_cache(
    config: RoccoConfig,
    *,
    prefixSpoolDir: str | None = None,
    reader: Any | None = None,
    precomputedTotals: Any | None = None,
) -> tuple[dict[str, dict[str, Any]], dict[str, Any]]:
    if config.inputParams.hasGivenTracks:
        return _build_given_chrom_cache(config, prefixSpoolDir=prefixSpoolDir)
    genomeCfg = config.genomeParams
    inputCfg = config.inputParams
    countingCfg = config.countingParams
    peakCfg = config.peakParams

    chrom_cache: dict[str, dict[str, Any]] = {}
    lowMemory = bool(countingCfg.lowMemory)
    retainGlsForPeaks = peakCfg.peakMode is not None
    activeSampleIDs = tuple(sample.name for sample in inputCfg.samples) + tuple(
        sample.name for sample in inputCfg.uniqueControlSamples
    )
    readerCtx = (
        nullcontext(reader)
        if reader is not None
        else openCcountsReader(config, chromSizes=genomeCfg.chromSizes)
    )

    with readerCtx as activeReader:
        normalization, normMeta = buildNormalization(
            activeReader,
            config,
            genomeCfg.chromSizes,
            genomeCfg.blacklistRanges,
            precomputedTotals=precomputedTotals,
        )
        logger.info("Normalization: %s", _formatNormSummary(normMeta))
        logger.debug("Normalization metadata: %s", normMeta)
        readScaleFactor = (
            float(countingCfg.scaleFactor) if normalization is None else 1.0
        )

        # estimate length scale ahead of the track loop so count tracks run Dawid-Skene inline
        lengthScaleMeta = estimateLengthScale(
            activeReader,
            config,
            genomeCfg.chromSizes,
            genomeCfg.blacklistRanges,
        )
        # compute smoothing window and record 3 * tileBP floor status
        windowDetails = _resolveBaselineWindowDetails(
            float(lengthScaleMeta["scaleBP"]),
            peakCfg.scaleMultiplier,
            stepBP=int(activeReader.grid.binSizeBP),
        )
        baselineWindowBP = int(windowDetails["windowBP"])
        lengthScaleMeta = {
            **lengthScaleMeta,
            "baselineWindowBP": baselineWindowBP,
            "rawBaselineWindowBP": int(windowDetails["rawWindowBP"]),
            "tileFloorBP": int(windowDetails["tileFloorBP"]),
            "hitTileFloor": bool(windowDetails["hitTileFloor"]),
        }
        _logLengthScaleSummary(lengthScaleMeta, baselineWindowBP, peakCfg)
        bypassBudgetCalibration = (peakCfg.selectionPenalty is not None) or (
            str(peakCfg.budgetMode).lower() == "flat"
        )
        sensitivityPlan = (
            resolveSensitivityWindowsBP(
                baselineWindowBP,
                lengthScaleMeta=lengthScaleMeta,
                scaleMultiplier=peakCfg.scaleMultiplier,
                stepBP=int(activeReader.grid.binSizeBP),
            )
            if (config.outputParams.writeSensitivity and not bypassBudgetCalibration)
            else None
        )

        # floor control-free local baselines post-GLS to prevent closed-chromatin desert bump leakage
        def _iterCalibrationBlocks():
            return sampleCalibrationBlocks(
                activeReader,
                normalization,
                config,
                baselineWindowBP,
                chromSizes=genomeCfg.chromSizes,
                blacklistRanges=genomeCfg.blacklistRanges,
                scaleFactor=readScaleFactor,
                nBlocks=_DEFAULT_PRIOR_BLOCK_COUNT,
                lowMemory=lowMemory,
            )

        logDivAcc = (
            _LogDivisorAccumulator()
            if (
                len(inputCfg.samples) >= 3
                and not bypassBudgetCalibration
                and not inputCfg.hasControls
            )
            else None
        )
        baselineFloor, baselineFloorSource, cachedBlocks, nSampledBlocks = (
            computeAutoBaselineFloor(
                hasControls=inputCfg.hasControls,
                normMethod=normMeta.get("method"),
                scaleFactor=float(countingCfg.scaleFactor),
                iterBlocksFn=(
                    _iterCalibrationBlocks if len(inputCfg.samples) >= 3 else None
                ),
                cacheBlocks=(not lowMemory) and (not bypassBudgetCalibration),
                onBlock=logDivAcc.update if logDivAcc is not None else None,
            )
        )
        if logDivAcc is not None:
            logDivAcc.setBaselineFloor(baselineFloor)

        blockSummaries: list[dict[str, Any]] = []
        chromLogDivisor: float | None = None
        if len(inputCfg.samples) >= 3 and not bypassBudgetCalibration:

            def _summarizeCalBlock(calBlock: Mapping[str, Any]) -> dict[str, Any]:
                blockControlsApplied = bool(calBlock.get("controlsApplied", False))
                return summarizeCalibrationBlock(
                    calBlock["normMatrix"],
                    stepBP=int(calBlock["binSizeBP"]),
                    scaleBP=float(lengthScaleMeta["scaleBP"]),
                    baselineWindowBP=baselineWindowBP,
                    validMask=calBlock["validMask"],
                    interiorStart=int(calBlock["interiorStart"]),
                    interiorEnd=int(calBlock["interiorEnd"]),
                    priorDf=peakCfg.scorePriorDF,
                    minEffect=peakCfg.scoreMinEffect,
                    applyLog2p1=not blockControlsApplied,
                    baselineFloor=None if blockControlsApplied else baselineFloor,
                    scoreMode=peakCfg.scoreMode,
                    sampleMultipliers=(
                        None
                        if blockControlsApplied
                        else calBlock.get("sampleMultipliers")
                    ),
                    useShotNoise=peakCfg.scoreShotNoise,
                    logDivisor=None if blockControlsApplied else chromLogDivisor,
                )

            needBlocks = (
                bool(cachedBlocks)
                or baselineFloorSource in ("disabled_controls", "rpgc_scale_factor")
                or (lowMemory and nSampledBlocks > 0)
            )
            if needBlocks:
                if not cachedBlocks and not lowMemory and not inputCfg.hasControls:
                    cachedBlocks = list(_iterCalibrationBlocks())
                if logDivAcc is not None:
                    if logDivAcc.numBlocks == 0:
                        for calBlock in cachedBlocks or _iterCalibrationBlocks():
                            logDivAcc.update(calBlock)
                    if logDivAcc.numBlocks > 0:
                        chromLogDivisor = logDivAcc.resolve()
                if cachedBlocks:
                    for blkIdx in range(len(cachedBlocks)):
                        calBlock = cachedBlocks[blkIdx]
                        cachedBlocks[blkIdx] = None
                        blockSummaries.append(_summarizeCalBlock(calBlock))
                    cachedBlocks.clear()
                else:
                    for calBlock in _iterCalibrationBlocks():
                        blockSummaries.append(_summarizeCalBlock(calBlock))

        if chromLogDivisor is None and not inputCfg.hasControls:
            normMultipliersVec = _normalizationSampleMultipliers(
                normalization,
                int(activeReader.grid.binSizeBP),
                len(inputCfg.samples),
                scaleFactor=readScaleFactor,
            )
            chromLogDivisor = computeUnifiedLogDivisor(
                normMultipliersVec,
                baselineFloor=baselineFloor,
            )

        if baselineFloor is not None:
            effFloorDiv = (
                float(chromLogDivisor) if chromLogDivisor is not None else 1.0
            )
            logger.info(
                "Genome-wide baseline floor: %.4g (%s, log2p1=%.4f)",
                baselineFloor,
                baselineFloorSource,
                math.log2(max(baselineFloor, 0.0) / effFloorDiv + 1.0),
            )
        if bypassBudgetCalibration:
            blockPrior = {
                "valid": False,
                "numBlocks": 0,
                "numValidBlocks": 0,
                "gwLogSigVec": None,
                "gwNullSds": [],
                "blockDispersion": 0.0,
                "sharedBackgroundIcc": None,
                "sharedBackgroundSdMedian": 0.0,
                "logDivisor": (
                    float(chromLogDivisor) if chromLogDivisor is not None else 1.0
                ),
                "baselineWindowBP": None,
            }
        else:
            blockPrior = aggregateBlockPrior(blockSummaries)
        if blockPrior["valid"]:
            logger.info(
                "Genome-wide 4w block prior (w=%d bp, %d/%d valid blocks, logDiv=%.3g): blockDisp=%.4f, rhoBg=%.4f, gwNullSds=%s",
                baselineWindowBP,
                int(blockPrior["numValidBlocks"]),
                int(blockPrior["numBlocks"]),
                float(blockPrior.get("logDivisor", 1.0)),
                float(blockPrior["blockDispersion"]),
                float(blockPrior["sharedBackgroundIcc"]),
                [round(x, 4) for x in blockPrior["gwNullSds"]],
            )

        budgetSummaries: dict[str, dict[str, Any]] = {}
        nActiveBudgetChroms = 0
        budgetMaxSubsample = _DEFAULT_BUDGET_SUBSAMPLE
        if lowMemory:
            # cap cached subsampled tracks near 128 MB across chromosomes while keeping 200k for small cohorts
            perChromSub = 32_000_000 // max(
                1, len(genomeCfg.chromosomes) * len(inputCfg.samples)
            )
            budgetMaxSubsample = max(
                32_768, min(_DEFAULT_BUDGET_SUBSAMPLE, perChromSub)
            )

        for chromIndex, chrom in enumerate(genomeCfg.chromosomes):
            logger.debug("Reading chromosome track: %s", chrom)
            track = readChromosomeTrack(
                activeReader,
                normalization,
                chrom,
                genomeCfg.chromSizes,
                genomeCfg.blacklistRanges,
                scaleFactor=readScaleFactor,
                lowMemory=lowMemory,
                retainRawCounts=False,
                sampleIDs=activeSampleIDs,
            )
            if track is None:
                logger.warning("Skipping chromosome %s: no data found", chrom)
                continue

            chromIntervals = np.asarray(track["intervals"], dtype=np.int64)
            normMat = np.asarray(track["normMatrix"])
            blacklistMask = np.asarray(track["blacklistMask"], dtype=bool)
            intervalBP = int(track["binSizeBP"])
            endBP = int(track["endBP"])
            logger.debug("Chromosome %s matrix: %s", chrom, normMat.shape)

            normMat = check2dMatrix(
                track["normMatrix"],
                f"{chrom}.normMatrix",
                dtype=None,
                exactRows=len(inputCfg.samples),
                exactCols=int(chromIntervals.size),
                requireFinite=True,
            )
            if intervalBP <= 0:
                raise ValueError(f"{chrom} bin width must be positive")
            controlsApplied = bool(track.get("controlsApplied", False))
            if controlsApplied:
                # keep signed control-adjusted log2 ratios and mask long zeros from raw treatment counts
                signalMat = normMat
                longZeroMask = _longTrueRunMask(
                    np.asarray(track["treatmentAllZeroMask"], dtype=bool),
                    max(1, _LONG_ZERO_WINDOW_BP // intervalBP),
                )
            else:
                # floor at zero in place to avoid a copy
                if normMat.flags.writeable:
                    np.maximum(normMat, 0.0, out=normMat)
                    signalMat = normMat
                else:
                    signalMat = np.maximum(normMat, 0.0)
                longZeroMask = _long_all_zero_mask(
                    signalMat,
                    max(1, _LONG_ZERO_WINDOW_BP // intervalBP),
                )
            applyLog2p1 = not controlsApplied
            chromBaselineFloor = None if controlsApplied else baselineFloor
            mappableMask = (~blacklistMask) & (~longZeroMask)
            effChromLogDiv = None if controlsApplied else chromLogDivisor
            chromScores, scoreDetails = score_loci_wls(
                signalMat,
                interval_bp=intervalBP,
                prior_df=peakCfg.scorePriorDF,
                min_effect=peakCfg.scoreMinEffect,
                valid_mask=mappableMask,
                baseline_window_bp=baselineWindowBP,
                return_details=True,
                applyLog2p1=applyLog2p1,
                baselineFloor=chromBaselineFloor,
                scoreMode=peakCfg.scoreMode,
                sampleMultipliers=(
                    track.get("sampleMultipliers") if applyLog2p1 else None
                ),
                useShotNoise=peakCfg.scoreShotNoise,
                compositeWeights=peakCfg.scoreCompositeWeights,
                compositeThreshold=peakCfg.scoreCompositeThreshold,
                probThreshold=peakCfg.scoreProbThreshold,
                acfMaxLagBP=float(lengthScaleMeta["workingSpanBP"]),
                logDivisor=effChromLogDiv,
            )
            scoreDetails.pop("centered_matrix", None)
            if not bypassBudgetCalibration:
                chromSumm = summarizeChromosomeNullScale(
                    signalMat,
                    stepBP=intervalBP,
                    scaleBP=float(lengthScaleMeta["scaleBP"]),
                    scaleMultiplier=peakCfg.scaleMultiplier,
                    baselineWindowBP=baselineWindowBP,
                    validMask=mappableMask,
                    applyLog2p1=applyLog2p1,
                    sampleScales=scoreDetails["sample_scales"],
                    deadReplicates=scoreDetails["dead_replicates"],
                    bgReplicateVar=scoreDetails["bgReplicateVarVec"],
                    bgSharedVar=scoreDetails["bgSharedVar"],
                    glsMean=scoreDetails["mean_unfloored"],
                    glsStandardError=scoreDetails["standard_error"],
                    nBlocks=(0 if nActiveBudgetChroms >= 4 else _DEFAULT_NULL_BLOCKS),
                    maxSubsample=budgetMaxSubsample,
                    probeWindowsBP=(
                        sensitivityPlan["allProbeWindowsBP"]
                        if sensitivityPlan is not None
                        else None
                    ),
                    probeMaxSubsample=min(
                        _DEFAULT_PROBE_MAX_SUBSAMPLE, budgetMaxSubsample
                    ),
                    baselineFloor=chromBaselineFloor,
                    deadLocusMask=scoreDetails["deadLocusMask"],
                    logDivisor=None if controlsApplied else chromLogDivisor,
                )
                budgetSummaries[chrom] = chromSumm
                if (
                    int(chromSumm["numValidLoci"]) >= 16
                    and int(chromSumm["hasVariation"]) != 0
                ):
                    nActiveBudgetChroms += 1
            signalMat = None
            prepMeta = {
                "signalPreparation": (
                    "controlLog2RatioRollingMedian"
                    if controlsApplied
                    else "log2p1RollingMedian"
                ),
                "scoringMethod": "GLS",
                "scoreMode": str(peakCfg.scoreMode),
                "scoreShotNoise": bool(peakCfg.scoreShotNoise),
                "scoreCompositeWeights": tuple(peakCfg.scoreCompositeWeights),
                "scoreCompositeThreshold": float(peakCfg.scoreCompositeThreshold),
                "scoreProbThreshold": float(peakCfg.scoreProbThreshold),
                "bgSharedVar": float(scoreDetails["bgSharedVar"]),
                "bgScoreAutocorrVec": np.asarray(
                    scoreDetails["bgScoreAutocorrVec"], dtype=np.float64
                ),
                "bgScoreAnchorCount": int(scoreDetails["bgScoreAnchorCount"]),
                "bgNullCenter": float(scoreDetails["bgNullCenter"]),
                "bgNullScale": float(scoreDetails["bgNullScale"]),
                "centeringMethod": scoreDetails["centeringMethod"],
                "centeringWindowBP": int(scoreDetails["centeringWindowBP"]),
                "centeringWindowBins": int(scoreDetails["centeringWindowBins"]),
                "baselineFloor": chromBaselineFloor,
            }

            dpGamma = resolveDpGamma(peakCfg.gamma, intervalBP)
            cacheEntry: dict[str, Any] = {
                "intervals": chromIntervals,
                "scores": chromScores,
                "blacklistMask": blacklistMask,
                "mappableMask": mappableMask,
                "gamma": float(peakCfg.gamma),
                "dpGamma": float(dpGamma),
                "intervalBP": int(intervalBP),
                "endBP": int(endBP),
                "numLoci": int(chromScores.shape[0]),
                "sampleMultipliers": np.asarray(
                    track["sampleMultipliers"], dtype=np.float64
                ),
                **prepMeta,
            }
            if bypassBudgetCalibration:
                nMapLoci = int(np.count_nonzero(mappableMask))
                mappableFrac = (
                    float(nMapLoci / mappableMask.size)
                    if mappableMask.size > 0
                    else 1.0
                )
                cacheEntry["budgetMetadata"] = {
                    "budgetMethod": (
                        "manual_selection_penalty"
                        if peakCfg.selectionPenalty is not None
                        else "explicit_flat"
                    ),
                    "budgetFraction": 0.0,
                    "pooledBudgetFraction": 0.0,
                    "unmoderatedBudgetFraction": 0.0,
                    "validFraction": mappableFrac,
                    "numLoci": int(chromScores.shape[0]),
                    "numValidLoci": nMapLoci,
                    "baselineWindowBP": int(baselineWindowBP),
                    "bypassed": True,
                }

            if retainGlsForPeaks:
                effectMeanVec = np.asarray(
                    scoreDetails.get("mean", chromScores),
                    dtype=np.float32,
                )
                statScoresRaw = scoreDetails.get("statScores")
                if lowMemory and prefixSpoolDir is not None:
                    meanPath = os.path.join(
                        prefixSpoolDir, f"effect_mean_{chromIndex}.npy"
                    )
                    np.save(meanPath, effectMeanVec, allow_pickle=False)
                    cacheEntry["effectMeanSpoolPath"] = meanPath
                    if statScoresRaw is not None:
                        statPath = os.path.join(
                            prefixSpoolDir, f"stat_scores_{chromIndex}.npy"
                        )
                        np.save(
                            statPath,
                            np.asarray(statScoresRaw, dtype=np.float32),
                            allow_pickle=False,
                        )
                        cacheEntry["statScoresSpoolPath"] = statPath
                else:
                    cacheEntry["effectMean"] = effectMeanVec
                    if statScoresRaw is not None:
                        cacheEntry["statScores"] = np.asarray(
                            statScoresRaw, dtype=np.float32
                        )

            chrom_cache[chrom] = cacheEntry
            if logger.isEnabledFor(logging.DEBUG):
                logger.debug("%s GLS scores:%s", chrom, cscores_quantiles(chromScores))
            # release per-chromosome track buffers before reading the next chromosome
            track = None
            normMat = None
            scoreDetails = None

        if len(chrom_cache) == 0:
            raise ValueError("No chromosome matrices were available for inference")

        intervalBPs = {int(data["intervalBP"]) for data in chrom_cache.values()}
        if len(intervalBPs) != 1:
            raise ValueError(
                "Length-scale estimation requires one bin width across chromosomes"
            )

        probeBudgetsByWindow: dict[int, dict[str, dict[str, Any]]] = {}
        normUsedChroms = normMeta.get("usedChromosomes")
        if budgetSummaries:
            budgetMetaByChrom = finalizeChromosomeBudgets(
                budgetSummaries,
                blockPrior=blockPrior,
                normChroms=normUsedChroms,
            )
            for chrom, bMeta in budgetMetaByChrom.items():
                chrom_cache[chrom]["budgetMetadata"] = bMeta
            if sensitivityPlan is not None:
                probeBudgetsByWindow = finalizeProbeWindowBudgets(
                    budgetSummaries,
                    sensitivityPlan["allProbeWindowsBP"],
                    primaryBlockPrior=blockPrior,
                    primaryWindowBP=baselineWindowBP,
                    normChroms=normUsedChroms,
                )
            budgetSummaries.clear()

    for chrom, data in chrom_cache.items():
        data["lengthScale"] = lengthScaleMeta
        data["blockPrior"] = blockPrior
        data["sensitivityPlan"] = sensitivityPlan
        data["probeBudgetsByWindow"] = probeBudgetsByWindow
        if not bypassBudgetCalibration:
            logger.debug(
                "%s Dawid-Skene budget estimate: %s", chrom, data["budgetMetadata"]
            )

    totalBins = sum(int(data["intervals"].size) for data in chrom_cache.values())
    stepBP = int(next(iter(chrom_cache.values()))["intervalBP"])
    chromBudFracs = [
        float(data["budgetMetadata"]["budgetFraction"])
        for data in chrom_cache.values()
        if isinstance(data.get("budgetMetadata"), Mapping)
        and "budgetFraction" in data["budgetMetadata"]
    ]
    if chromBudFracs and not bypassBudgetCalibration:
        logger.info(
            "Scored %d chromosomes (%s bins, %d bp): Dawid-Skene budget range %.2f%%...%.2f%%",
            len(chrom_cache),
            f"{totalBins:,}",
            stepBP,
            100.0 * min(chromBudFracs),
            100.0 * max(chromBudFracs),
        )
    else:
        logger.info(
            "Scored %d chromosomes (%s bins, %d bp)",
            len(chrom_cache),
            f"{totalBins:,}",
            stepBP,
        )

    return chrom_cache, normMeta


def _extractPeakConfig(
    configOrPeak: RoccoConfig | PeakConfig | Mapping[str, Any],
) -> Mapping[str, Any]:
    if isinstance(configOrPeak, RoccoConfig):
        cfg = configOrPeak.peakParams
    elif isinstance(configOrPeak, PeakConfig):
        cfg = configOrPeak
    elif isinstance(configOrPeak, Mapping):
        if "peakParams" in configOrPeak and isinstance(
            configOrPeak["peakParams"], PeakConfig
        ):
            cfg = configOrPeak["peakParams"]
        else:
            return configOrPeak
    else:
        raise TypeError("Expected RoccoConfig, PeakConfig, or mapping")

    return {
        "budget": cfg.budget,
        "budgetMode": cfg.budgetMode,
        "scaleChromBudgets": cfg.scaleChromBudgets,
        "gamma": cfg.gamma,
        "scoreMode": cfg.scoreMode,
        "scoreShotNoise": cfg.scoreShotNoise,
        "scoreCompositeWeights": cfg.scoreCompositeWeights,
        "scoreCompositeThreshold": cfg.scoreCompositeThreshold,
        "scoreProbThreshold": cfg.scoreProbThreshold,
        "selectionPenalty": cfg.selectionPenalty,
        "minLengthBP": cfg.minLengthBP,
        "broadMaxGapBP": cfg.broadMaxGapBP,
        "broadUnseededQValue": cfg.broadUnseededQValue,
        "broadWeakZ": cfg.broadWeakZ,
    }


def _resolve_budgets(
    chrom_cache: dict[str, dict[str, Any]],
    peak_config: RoccoConfig | PeakConfig | Mapping[str, Any],
) -> tuple[dict[str, dict[str, Any]], dict[str, Any]]:
    cfg = _extractPeakConfig(peak_config)
    manual_selection_penalty = cfg.get("selectionPenalty") is not None

    chromKeys = list(chrom_cache.keys())
    rawBudgetsVec = np.asarray(
        [float(chrom_cache[c]["budgetMetadata"]["budgetFraction"]) for c in chromKeys],
        dtype=np.float64,
    )
    # align budget scaling and weights with the DP unmasked mappable territory
    mappableFracVec = np.empty(len(chromKeys), dtype=np.float64)
    weightVec = np.empty(len(chromKeys), dtype=np.float64)
    for idx, chrom in enumerate(chromKeys):
        mMask = chrom_cache[chrom].get("mappableMask")
        if mMask is not None:
            mMaskVec = np.asarray(mMask, dtype=bool)
            nMappable = int(np.count_nonzero(mMaskVec))
            mappableFracVec[idx] = (
                float(nMappable / mMaskVec.size) if mMaskVec.size > 0 else 1.0
            )
            weightVec[idx] = float(nMappable)
        else:
            bMeta = chrom_cache[chrom]["budgetMetadata"]
            mappableFracVec[idx] = float(bMeta.get("validFraction", 1.0))
            weightVec[idx] = float(bMeta.get("numValidLoci", bMeta.get("numLoci", 1)))
    # exclude degenerate zero-budget contigs from genome-wide weighted means and explicit rescaling
    activeMaskVec = rawBudgetsVec > 0.0
    activeWeightVec = np.where(activeMaskVec, weightVec, 0.0)
    activeWeightSum = float(np.sum(activeWeightVec))
    if np.any(activeMaskVec):
        rawWeightedMean = (
            float(np.average(rawBudgetsVec, weights=activeWeightVec))
            if activeWeightSum > 0.0
            else float(np.mean(rawBudgetsVec[activeMaskVec]))
        )
    else:
        rawWeightedMean = 0.0

    explicitBudget = cfg.get("budget")
    rawBudgetMode = cfg.get("budgetMode", "proportional")
    budgetMode = checkChoice(
        "proportional" if rawBudgetMode is None else rawBudgetMode,
        "budgetMode",
        ("proportional", "flat"),
        lowercase=True,
    )
    if budgetMode == "flat" and explicitBudget is None and not manual_selection_penalty:
        raise ValueError("`budgetMode='flat'` requires an explicit `budget`")
    scale_chrom = float(cfg.get("scaleChromBudgets", 1.0))
    useUniformExplicit = False
    if (
        not manual_selection_penalty
        and explicitBudget is not None
        and rawBudgetsVec.size > 0
    ):
        if budgetMode == "flat" or rawWeightedMean <= 1.0e-12:
            rescale = 1.0
            useUniformExplicit = True
        else:
            rescale = float(explicitBudget) / rawWeightedMean
        minCap = 0.0
        maxCap = 1.0
    else:
        rescale = 1.0
        minCap = _DEFAULT_MIN_BUDGET
        maxCap = _DEFAULT_MAX_BUDGET

    chrom_budgets = {}
    resolvedMappableVec = np.empty(len(chromKeys), dtype=np.float64)
    for idx, chrom in enumerate(chromKeys):
        budget_metadata = dict(chrom_cache[chrom]["budgetMetadata"])
        mappableFrac = float(mappableFracVec[idx])
        if useUniformExplicit:
            mappableBudget = min(
                max(float(explicitBudget) * scale_chrom, minCap), maxCap
            )
        else:
            rawBudget = float(rawBudgetsVec[idx])
            if rawBudget <= 0.0:
                mappableBudget = 0.0
            else:
                mappableBudget = min(
                    max(rawBudget * rescale * scale_chrom, minCap),
                    maxCap,
                )
        resolvedMappableVec[idx] = mappableBudget
        budget_metadata["resolvedMappableBudgetFraction"] = float(mappableBudget)
        budget_metadata["resolvedBudgetFraction"] = float(mappableBudget * mappableFrac)
        chrom_budgets[chrom] = budget_metadata

    if useUniformExplicit:
        weightArg = weightVec if float(np.sum(weightVec)) > 0.0 else None
        resolvedWeightedMean = (
            float(np.average(resolvedMappableVec, weights=weightArg))
            if resolvedMappableVec.size > 0
            else 0.0
        )
    elif np.any(activeMaskVec):
        resolvedWeightedMean = (
            float(np.average(resolvedMappableVec, weights=activeWeightVec))
            if activeWeightSum > 0.0
            else float(np.mean(resolvedMappableVec[activeMaskVec]))
        )
    else:
        resolvedWeightedMean = 0.0
    firstAutoBudgetMethod = next(
        (
            str(
                chrom_cache[c]["budgetMetadata"].get(
                    "budgetMethod", "dawid_skene_binomial"
                )
            )
            for c in chromKeys
            if isinstance(chrom_cache[c].get("budgetMetadata"), Mapping)
        ),
        "dawid_skene_binomial",
    )
    resolution_metadata = {
        "budgetMethod": (
            "manual_selection_penalty"
            if manual_selection_penalty
            else (
                "explicit_flat"
                if (budgetMode == "flat" and useUniformExplicit)
                else firstAutoBudgetMethod
            )
        ),
        "budgetMode": str(budgetMode),
        "uniformExplicitBudget": bool(useUniformExplicit),
        "manualSelectionPenalty": bool(manual_selection_penalty),
        "budgetRescale": float(rescale),
        "scaleChromBudgets": float(scale_chrom),
        "genomeWideMappableBudgetFraction": float(resolvedWeightedMean),
    }
    # copy lower-bound window status into summary output
    firstEntry = next(iter(chrom_cache.values()), None)
    firstLengthScale = (
        firstEntry.get("lengthScale") if isinstance(firstEntry, Mapping) else None
    )
    resolution_metadata["hitTileFloor"] = bool(
        isinstance(firstLengthScale, Mapping)
        and firstLengthScale.get("hitTileFloor", False)
    )
    if isinstance(firstLengthScale, Mapping) and "baselineWindowBP" in firstLengthScale:
        resolution_metadata["baselineWindowBP"] = int(
            firstLengthScale["baselineWindowBP"]
        )
    refGammaVal = (
        firstEntry.get("gamma")
        if isinstance(firstEntry, Mapping) and "gamma" in firstEntry
        else cfg.get("gamma")
    )
    dpGammaVal = firstEntry.get("dpGamma") if isinstance(firstEntry, Mapping) else None
    if (
        refGammaVal is not None
        and dpGammaVal is not None
        and abs(float(dpGammaVal) - float(refGammaVal)) > 1.0e-9
    ):
        gammaSuffix = (
            f", gamma={round(float(refGammaVal), 6):g}"
            f" (dpGamma={round(float(dpGammaVal), 6):g})"
        )
    elif refGammaVal is not None:
        gammaSuffix = f", gamma={round(float(refGammaVal), 6):g}"
    else:
        gammaSuffix = ""
    logger.info(
        "Resolved budgets (%s, mode=%s): genome-wide mappable=%.2f%%%s",
        resolution_metadata["budgetMethod"],
        resolution_metadata["budgetMode"],
        100.0 * float(resolvedWeightedMean),
        gammaSuffix,
    )
    logger.debug("Resolved chromosome budgets: %s", resolution_metadata)
    return chrom_budgets, resolution_metadata


def _solve_cached_chromosomes(
    chrom_cache: dict[str, dict[str, Any]],
    chrom_budgets: dict[str, dict[str, Any]],
    config: RoccoConfig,
    run_id: str,
    *,
    output_dir: str | Path | None = None,
) -> list[str]:
    peakCfg = config.peakParams
    tmp_chrom_bed_files: list[str] = []
    for chrom_, chrom_data in chrom_cache.items():
        chrom_budget = chrom_budgets[chrom_]
        chrom_gamma = chrom_data.get("dpGamma", chrom_data["gamma"])
        logger.debug(
            "%s: budget=%s dpGamma=%s",
            chrom_,
            round(
                _effectiveSolveBudget(chrom_budget, explicitBudget=peakCfg.budget),
                6,
            ),
            round(chrom_gamma, 6),
        )

    global _CHROM_SOLVE_PROCESS_STATE
    _CHROM_SOLVE_PROCESS_STATE = {
        "chrom_cache": chrom_cache,
        "chrom_budgets": chrom_budgets,
        "explicit_budget": peakCfg.budget,
        "selection_penalty": peakCfg.selectionPenalty,
        "min_length_bp": peakCfg.minLengthBP,
        "run_id": run_id,
        "output_dir": output_dir,
    }
    try:
        solve_results = [_solve_cached_chromosome(chrom_) for chrom_ in chrom_cache]
    finally:
        _CHROM_SOLVE_PROCESS_STATE = None

    totalSelected = 0
    totalBins = 0
    penalties: list[float] = []
    for chrom_, chrom_obj, chrom_meta, chrom_solution, chrom_outfile in solve_results:
        chrom_cache[chrom_]["solution"] = np.asarray(chrom_solution, dtype=np.uint8)
        chrom_cache[chrom_]["solveMetadata"] = {
            "peakMode": peakCfg.peakMode,
            "scoreMode": str(peakCfg.scoreMode),
            "minimumPeakScore": float(peakCfg.minPeakScore),
            "gamma": float(chrom_cache[chrom_]["gamma"]),
            "dpGamma": float(
                chrom_cache[chrom_].get("dpGamma", chrom_cache[chrom_]["gamma"])
            ),
            "budgetMode": str(chrom_meta["budget_mode"]),
            "budgetFraction": _effectiveSolveBudget(
                chrom_budgets[chrom_],
                explicitBudget=peakCfg.budget,
            ),
            "selectedCount": int(chrom_meta["selected_count"]),
            "selectedFraction": float(chrom_meta["selected_fraction"]),
            "selectionPenalty": float(chrom_meta["selection_penalty"]),
        }
        totalSelected += int(chrom_meta["selected_count"])
        totalBins += int(chrom_cache[chrom_]["intervals"].size)
        penalties.append(float(chrom_meta["selection_penalty"]))
        logger.debug(
            "%s solve: selected=%s (%.6f), selection_penalty=%.6f, objective=%.4f",
            chrom_,
            chrom_meta["selected_count"],
            chrom_meta["selected_fraction"],
            chrom_meta["selection_penalty"],
            chrom_obj,
        )
        tmp_chrom_bed_files.append(chrom_outfile)
    selPct = 100.0 * float(totalSelected) / float(max(totalBins, 1))
    medPen = float(np.median(penalties)) if penalties else 0.0
    logger.info(
        "Solved %d chromosomes: %s / %s bins selected (%.2f%%), median penalty=%.4f",
        len(solve_results),
        f"{totalSelected:,}",
        f"{totalBins:,}",
        selPct,
        medPen,
    )
    return tmp_chrom_bed_files


def _output_prefix_root(final_output: str) -> str:
    output_root, output_ext = os.path.splitext(final_output)
    if output_ext == ".bed":
        return output_root
    return final_output


def _filter_scored_peak_file_by_signal(
    peak_file: str,
    min_peak_score: float,
) -> int:
    kept_lines: list[str] = []
    with open(peak_file, "r", encoding="utf-8") as handle:
        for line_num, line in enumerate(handle, start=1):
            line_ = line.rstrip("\n")
            if line_.strip() == "":
                continue
            fields = line_.split("\t")
            if len(fields) < 7:
                raise ValueError(
                    f"Scored peak row {line_num} in {peak_file} has fewer than 7 columns."
                )
            if float(fields[6]) >= float(min_peak_score):
                kept_lines.append(line_)
    with open(peak_file, "w", encoding="utf-8") as handle:
        for line_ in kept_lines:
            handle.write(f"{line_}\n")
    return int(len(kept_lines))


def _solution_runs(
    solution: np.ndarray,
    intervals: np.ndarray,
    chrom_end_bp: int | None = None,
    step_bp: int | None = None,
) -> list[tuple[int, int, int, int]]:
    intervals_ = np.asarray(intervals, dtype=np.int64)
    solution_ = np.asarray(solution)
    usable = int(min(solution_.shape[0], intervals_.shape[0]))
    if usable <= 0:
        return []
    if step_bp is not None:
        resolved_step_bp = int(step_bp)
    elif usable == 1:
        resolved_step_bp = 1
    else:
        interval_diffs = np.diff(intervals_[:usable])
        positive_diffs = interval_diffs[interval_diffs > 0]
        if positive_diffs.size == 0:
            raise ValueError("Intervals must contain increasing bin starts")
        resolved_step_bp = int(np.median(positive_diffs))
    selected = np.asarray(solution_[:usable] > 0.5, dtype=np.int8)
    if not np.any(selected):
        return []
    padded = np.zeros(usable + 2, dtype=np.int8)
    padded[1 : usable + 1] = selected
    edges = np.diff(padded)
    starts = np.flatnonzero(edges == 1)
    stops = np.flatnonzero(edges == -1)
    runs: list[tuple[int, int, int, int]] = []
    for start_idx, stop_idx in zip(starts, stops):
        run_start = int(intervals_[start_idx])
        run_end = int(intervals_[stop_idx - 1] + resolved_step_bp)
        if chrom_end_bp is not None:
            run_end = min(run_end, int(chrom_end_bp))
        if run_end > run_start:
            runs.append((int(start_idx), int(stop_idx), run_start, run_end))
    return runs


def _build_broad_parent_records(
    chrom_cache: dict[str, dict[str, Any]],
    chrom_budgets: dict[str, dict[str, Any]],
    peak_config: RoccoConfig | PeakConfig | Mapping[str, Any],
) -> tuple[
    list[tuple[str, int, int]],
    dict[tuple[str, int, int], list[tuple[int, int]]],
]:
    cfg = _extractPeakConfig(peak_config)
    allowUnseeded = (
        cfg.get("broadUnseededQValue", _DEFAULT_BROAD_UNSEEDED_QVALUE) is not None
    )
    rawZWeak = cfg.get("broadWeakZ")
    zWeak = float(_DEFAULT_BROAD_WEAK_Z if rawZWeak is None else rawZWeak)
    pWeak = float(stats.norm.cdf(zWeak))
    records: list[tuple[str, int, int]] = []
    block_map: dict[tuple[str, int, int], list[tuple[int, int]]] = {}
    for chrom_, chrom_data in chrom_cache.items():
        chrom_end_bp = chrom_data.get("endBP")
        chrom_step_bp = chrom_data.get("intervalBP")
        strong_runs = _solution_runs(
            chrom_data["solution"],
            chrom_data["intervals"],
            chrom_end_bp=chrom_end_bp,
            step_bp=chrom_step_bp,
        )
        min_length_bp = cfg.get("minLengthBP")
        if min_length_bp is not None:
            min_len_int = int(min_length_bp)
            strong_runs = [
                run for run in strong_runs if (int(run[3]) - int(run[2])) >= min_len_int
            ]
        if len(strong_runs) == 0 and not allowUnseeded:
            continue
        raw_scores = chrom_data.get("scores")
        if raw_scores is None:
            raise ValueError("Broad peak mode requires stored scores")
        # apply unmappable score floor before broad DP and gap join
        weak_scores = _applyUnmappableFloor(
            np.asarray(raw_scores, dtype=np.float64),
            chrom_data,
        )

        scoreMode = str(chrom_data.get("scoreMode", "student"))
        solveMeta = chrom_data.get("solveMetadata") or {}
        zeroBudgetPass1 = (
            str(solveMeta.get("budgetMode", "")) == "soft_selection_penalty"
            and float(solveMeta.get("budgetFraction", 1.0)) <= 0.0
        )
        if scoreMode == "prob":
            nullWeakPen = pWeak
        elif scoreMode == "composite":
            mMaskVec = weak_scores > 0.5 * _UNMAPPABLE_SCORE_FLOOR
            mMaskRaw = chrom_data.get("mappableMask")
            if mMaskRaw is not None:
                mMaskVec = mMaskVec & np.asarray(mMaskRaw, dtype=bool)
            statScoresVec = posthoc_scores._loadGlsTrackArray(
                chrom_data, "statScores", "statScoresSpoolPath"
            )
            bgMaskVec = (
                mMaskVec & (statScoresVec <= 2.5)
                if (
                    statScoresVec is not None and statScoresVec.size == weak_scores.size
                )
                else mMaskVec
            )
            bgValsVec = (
                weak_scores[bgMaskVec] if np.any(bgMaskVec) else weak_scores[mMaskVec]
            )
            qAll = float(np.quantile(bgValsVec, pWeak)) if bgValsVec.size > 0 else 0.0
            bgPosVec = bgValsVec[bgValsVec > 0.0]
            if bgPosVec.size > 0:
                # compute tail quantile over positive vals so sparse chromosomes stay continuous
                qPos = float(np.clip(2.0 * pWeak - 1.0, 0.0, 1.0))
                nullWeakPen = max(qAll, float(np.quantile(bgPosVec, qPos)))
            elif qAll > 0.0:
                nullWeakPen = qAll
            else:
                posValsVec = weak_scores[mMaskVec & (weak_scores > 0.0)]
                nullWeakPen = (
                    0.5 * float(np.quantile(posValsVec, 0.05))
                    if posValsVec.size > 0
                    else 1.0e-6
                )
        else:
            nullWeakPen = zWeak

        if zeroBudgetPass1 or "selectionPenalty" not in solveMeta:
            weakPenalty = nullWeakPen
        else:
            strongPen = float(solveMeta["selectionPenalty"])
            if strongPen <= 0.0:
                weakPenalty = strongPen
            elif scoreMode == "prob":
                if 0.5 < strongPen < 1.0:
                    zStrong = float(stats.norm.ppf(min(strongPen, 1.0 - 1.0e-12)))
                    zRelaxed = min(zStrong, max(0.5 * zStrong, 0.5 * zWeak), zWeak)
                    weakPenalty = float(stats.norm.cdf(zRelaxed))
                else:
                    weakPenalty = min(strongPen, nullWeakPen)
            else:
                weakPenalty = min(
                    strongPen,
                    max(0.5 * strongPen, 0.5 * nullWeakPen),
                    nullWeakPen,
                )

        interval_bp = int(max(1, chrom_data["intervalBP"]))
        lengthScale = chrom_data.get("lengthScale", {})
        rawScaleBP = lengthScale.get("scaleBP")
        scaleBPVal = (
            float(rawScaleBP)
            if (
                rawScaleBP is not None
                and np.isfinite(float(rawScaleBP))
                and float(rawScaleBP) > 0.0
            )
            else float(_FALLBACK_LENGTH_SCALE_BP)
        )
        baseGamma = float(chrom_data.get("dpGamma", chrom_data["gamma"]))
        broadGammaMult = float(
            np.clip(
                math.sqrt(
                    max(scaleBPVal, float(_FALLBACK_LENGTH_SCALE_BP))
                    / float(_FALLBACK_LENGTH_SCALE_BP)
                ),
                1.0,
                3.0,
            )
        )
        gammaBroad = baseGamma * broadGammaMult

        weak_solution, _, weak_meta = _solveChromWithMode(
            weak_scores,
            chrom_data,
            budget=None,
            gamma=gammaBroad,
            selectionPenalty=weakPenalty,
        )
        effGammaBroad = float(weak_meta.get("effective_gamma", gammaBroad))
        chrom_data["broadSolution"] = weak_solution.astype(np.uint8, copy=False)
        chrom_data["broadSolveMetadata"] = {
            "budgetMode": str(weak_meta["budget_mode"]),
            "selectionPenalty": float(weak_meta.get("selection_penalty", weakPenalty)),
            "selectedCount": int(weak_meta["selected_count"]),
            "budgetFraction": (
                _budget_value(chrom_budgets[chrom_]) if chrom_ in chrom_budgets else 0.0
            ),
            "effectiveGamma": effGammaBroad,
        }

        # combine pass 2 weak support with retained pass 1 strong runs
        support_solution = np.asarray(weak_solution, dtype=np.uint8) > 0
        for sStartIdx, sStopIdx, _, _ in strong_runs:
            support_solution[sStartIdx:sStopIdx] = True
        support_runs = _solution_runs(
            support_solution,
            chrom_data["intervals"],
            chrom_end_bp=chrom_end_bp,
            step_bp=chrom_step_bp,
        )
        if len(support_runs) == 0:
            continue

        if cfg.get("broadMaxGapBP") is None:
            estBp = int(round(scaleBPVal))
            max_gap_bp = int(np.clip(estBp, interval_bp, _DEFAULT_BROAD_MAX_GAP_CAP_BP))
        else:
            max_gap_bp = int(cfg["broadMaxGapBP"])

        mergeBoundaryCost = _DEFAULT_BROAD_PARENT_GAMMA_MULTIPLIER * (
            gammaBroad if scoreMode == "prob" else effGammaBroad
        )
        mergePenalty = (
            float(stats.norm.ppf(np.clip(weakPenalty, 1.0e-12, 1.0 - 1.0e-12)))
            if scoreMode == "prob"
            else weakPenalty
        )
        merged: list[list[int]] = []
        for run_start_idx, run_stop_idx, run_start, run_end in support_runs:
            shouldMerge = False
            if len(merged) > 0 and int(run_start) - int(merged[-1][1]) <= max_gap_bp:
                gapSliceVec = weak_scores[int(merged[-1][3]) : int(run_start_idx)]
                if gapSliceVec.size == 0:
                    shouldMerge = True
                else:
                    # evaluate prob gap bins on the probit z scale while preserving the unmappable floor
                    if scoreMode == "prob":
                        unmapGapMask = gapSliceVec <= 0.5 * _UNMAPPABLE_SCORE_FLOOR
                        gapEvalVec = np.where(
                            unmapGapMask,
                            _UNMAPPABLE_SCORE_FLOOR,
                            stats.norm.ppf(
                                np.clip(gapSliceVec, 1.0e-12, 1.0 - 1.0e-12)
                            ),
                        )
                    else:
                        gapEvalVec = gapSliceVec
                    # join across gap when asymmetric objective gain exceeds zero
                    gapExcessVec = gapEvalVec - mergePenalty
                    gapScore = float(
                        np.sum(
                            np.where(
                                gapExcessVec >= 0.0,
                                gapExcessVec,
                                0.5 * gapExcessVec,
                            )
                        )
                    )
                    shouldMerge = (gapScore + 2.0 * mergeBoundaryCost) > 0.0
            if shouldMerge:
                merged[-1][1] = max(int(merged[-1][1]), int(run_end))
                merged[-1][3] = max(int(merged[-1][3]), int(run_stop_idx))
            else:
                merged.append(
                    [
                        int(run_start),
                        int(run_end),
                        int(run_start_idx),
                        int(run_stop_idx),
                    ]
                )

        # two-pointer sweep over sorted strong_runs to collect overlapping blocks in linear time
        nStrong = len(strong_runs)
        sIdx = 0
        for parent_start, parent_end, pStartIdx, pStopIdx in merged:
            while sIdx < nStrong and strong_runs[sIdx][3] <= parent_start:
                sIdx += 1
            blocks = []
            k = sIdx
            while k < nStrong and strong_runs[k][2] < parent_end:
                block_start = int(max(strong_runs[k][2], parent_start))
                block_end = int(min(strong_runs[k][3], parent_end))
                if block_end > block_start:
                    blocks.append((block_start, block_end))
                k += 1
            if len(blocks) == 0:
                if not allowUnseeded:
                    continue
                if min_length_bp is not None and (
                    int(parent_end) - int(parent_start) < int(min_length_bp)
                ):
                    continue
                parentSliceVec = weak_scores[int(pStartIdx) : int(pStopIdx)]
                # require domains without strong runs to reach the null weak threshold
                if (
                    parentSliceVec.size == 0
                    or float(np.mean(parentSliceVec)) < nullWeakPen
                ):
                    continue
            key = (chrom_, int(parent_start), int(parent_end))
            records.append(key)
            block_map[key] = blocks
    return records, block_map


def _formatGappedPeakBlocks(
    start: int,
    end: int,
    blocks: Sequence[tuple[int, int]],
) -> tuple[int, int, list[tuple[int, int]]]:
    """Normalize strong sub-peak blocks and pad 1 bp BED12 boundary anchors when broad wings extend past them."""
    clipped: list[tuple[int, int]] = []
    for blockStart, blockEnd in blocks:
        bs = max(int(blockStart), start)
        be = min(int(blockEnd), end)
        if be > bs:
            clipped.append((bs, be))
    clipped.sort()

    strongBlocks: list[tuple[int, int]] = []
    for bs, be in clipped:
        if strongBlocks and bs <= strongBlocks[-1][1]:
            strongBlocks[-1] = (strongBlocks[-1][0], max(strongBlocks[-1][1], be))
        else:
            strongBlocks.append((bs, be))

    if not strongBlocks:
        bed12Blocks = (
            [(start, end)] if end - start <= 1 else [(start, start + 1), (end - 1, end)]
        )
        return start, start, bed12Blocks

    thickStart = strongBlocks[0][0]
    thickEnd = strongBlocks[-1][1]
    bed12Blocks = list(strongBlocks)
    # pad 1 bp boundary anchors so blockStarts[0]==0 and last block reaches end per UCSC/BEDv1
    if bed12Blocks[0][0] > start:
        bed12Blocks.insert(0, (start, start + 1))
    if bed12Blocks[-1][1] < end:
        bed12Blocks.append((end - 1, end))
    return thickStart, thickEnd, bed12Blocks


def _write_gapped_peak_file(
    scored_parent_file: str,
    output_file: str,
    block_map: dict[tuple[str, int, int], list[tuple[int, int]]],
    min_peak_score: float,
    *,
    qvals_vec: np.ndarray | None = None,
    broad_unseeded_qvalue: float | None = None,
    broad_output_file: str | None = None,
) -> int:
    written = 0
    broad_dst = (
        open(broad_output_file, "w", encoding="utf-8")
        if broad_output_file is not None
        else None
    )
    try:
        with (
            open(scored_parent_file, "r", encoding="utf-8") as src,
            open(
                output_file,
                "w",
                encoding="utf-8",
            ) as dst,
        ):
            row_idx = 0
            for line_num, line in enumerate(src, start=1):
                line_ = line.strip()
                if line_ == "":
                    continue
                fields = line_.split("\t")
                if len(fields) < 9:
                    raise ValueError(
                        f"Scored broad row {line_num} in {scored_parent_file} has fewer than 9 columns."
                    )
                cur_idx = row_idx
                row_idx += 1
                chrom = str(fields[0])
                start = int(fields[1])
                end = int(fields[2])
                signal_value = float(fields[6])
                if signal_value < float(min_peak_score):
                    continue
                blocks = block_map[(chrom, start, end)]
                has_strong_anchor = len(blocks) > 0
                if not has_strong_anchor:
                    if broad_unseeded_qvalue is None:
                        continue
                    q_gw = (
                        float(qvals_vec[cur_idx])
                        if qvals_vec is not None and cur_idx < int(qvals_vec.size)
                        else 10.0 ** (-float(fields[8]))
                    )
                    if not (q_gw <= float(broad_unseeded_qvalue)):
                        continue
                thick_start, thick_end, bed12_blocks = _formatGappedPeakBlocks(
                    start,
                    end,
                    blocks,
                )
                block_sizes = ",".join(
                    str(int(block_end) - int(block_start))
                    for block_start, block_end in bed12_blocks
                )
                block_starts = ",".join(
                    str(int(block_start) - start) for block_start, _ in bed12_blocks
                )
                dst.write(
                    "\t".join(
                        [
                            chrom,
                            str(start),
                            str(end),
                            str(fields[3]),
                            str(fields[4]),
                            str(fields[5]),
                            str(thick_start),
                            str(thick_end),
                            "0",
                            str(len(bed12_blocks)),
                            block_sizes,
                            block_starts,
                            str(fields[6]),
                            str(fields[7]),
                            str(fields[8]),
                        ]
                    )
                    + "\n"
                )
                if broad_dst is not None:
                    broad_dst.write("\t".join(fields[:9]) + "\n")
                written += 1
    finally:
        if broad_dst is not None:
            broad_dst.close()
    return int(written)


def _generate_peak_mode_outputs(
    config: RoccoConfig,
    final_output: str,
    chrom_cache: dict[str, dict[str, Any]],
    chrom_budgets: dict[str, dict[str, Any]],
) -> dict[str, str | None]:
    outputs: dict[str, str | None] = {
        "narrowPeakFile": None,
        "gappedPeakFile": None,
        "broadPeakFile": None,
    }
    peakCfg = config.peakParams
    peak_mode = peakCfg.peakMode
    if peak_mode is None:
        return outputs

    output_root = (
        config.outputParams.outputPrefix
        if config.outputParams.outputPrefix is not None
        else _output_prefix_root(final_output)
    )
    Path(output_root).parent.mkdir(parents=True, exist_ok=True)

    firstTrack = next(iter(chrom_cache.values()))
    lengthScaleMeta = firstTrack.get("lengthScale") or {}
    workingSpanBP = float(
        lengthScaleMeta.get("workingSpanBP", _FALLBACK_WORKING_SPAN_BP)
    )

    if peak_mode in {"narrow", "both"}:
        narrowpeak_filepath = f"{output_root}.narrowPeak"
        posthoc_scores.score_peaks_from_gls(
            final_output,
            chrom_cache,
            outputFile=narrowpeak_filepath,
            workingSpanBP=workingSpanBP,
            computeSummits=True,
        )
        kept_count = _filter_scored_peak_file_by_signal(
            narrowpeak_filepath,
            float(peakCfg.minPeakScore),
        )
        logger.info(
            "Final narrowPeak output: %s (%s peaks)",
            narrowpeak_filepath,
            kept_count,
        )
        outputs["narrowPeakFile"] = narrowpeak_filepath

    if peak_mode in {"broad", "both"}:
        broad_records, block_map = _build_broad_parent_records(
            chrom_cache,
            chrom_budgets,
            peakCfg,
        )
        gappedpeak_filepath = f"{output_root}.gappedPeak"
        broadpeak_filepath = f"{output_root}.broadPeak"
        if len(broad_records) == 0:
            open(gappedpeak_filepath, "w", encoding="utf-8").close()
            open(broadpeak_filepath, "w", encoding="utf-8").close()
            logger.info("Final gappedPeak output: %s (0 peaks)", gappedpeak_filepath)
            outputs["gappedPeakFile"] = gappedpeak_filepath
            outputs["broadPeakFile"] = broadpeak_filepath
            return outputs

        scored_parent_file = None
        try:
            fd, scored_parent_file = tempfile.mkstemp(
                prefix="rocco_broad_scored_",
                suffix=".narrowPeak",
            )
            os.close(fd)
            scanMinWidthBP = float(
                peakCfg.minLengthBP
                if peakCfg.minLengthBP is not None
                else max(1, int(firstTrack["intervalBP"]))
            )
            _, _, _, broadQValsVec = posthoc_scores.score_peaks_from_gls(
                broad_records,
                chrom_cache,
                outputFile=scored_parent_file,
                workingSpanBP=workingSpanBP,
                computeSummits=False,
                scanMinWidthBP=scanMinWidthBP,
            )
            kept_count = _write_gapped_peak_file(
                scored_parent_file,
                gappedpeak_filepath,
                block_map,
                float(peakCfg.minPeakScore),
                qvals_vec=broadQValsVec,
                broad_unseeded_qvalue=peakCfg.broadUnseededQValue,
                broad_output_file=broadpeak_filepath,
            )
            logger.info(
                "Final gappedPeak output: %s (%s peaks)",
                gappedpeak_filepath,
                kept_count,
            )
            outputs["gappedPeakFile"] = gappedpeak_filepath
            outputs["broadPeakFile"] = broadpeak_filepath
        finally:
            if scored_parent_file is not None and os.path.exists(scored_parent_file):
                try:
                    os.remove(scored_parent_file)
                except OSError as exc:
                    logger.info(
                        "Could not remove broad peak temp file %s: %s",
                        scored_parent_file,
                        exc,
                    )

    return outputs


_SENSITIVITY_COLUMNS: tuple[str, ...] = (
    "chrom",
    "axis",
    "setting",
    "value",
    "isDefault",
    "budgetPct",
    "pooledBudgetPct",
    "shBgToNull",
    "selectedPct",
    "peakCount",
    "medianWidthBP",
    "jaccardVsDefault",
)


def _formatWindowLabel(windowBP: int) -> str:
    if (int(windowBP) % 1000) == 0:
        return f"{int(windowBP) // 1000}kb"
    return f"{float(windowBP) / 1000.0:.1f}kb"


def _shBgToNullRatio(budgetMeta: Mapping[str, Any]) -> float:
    if "sharedBackgroundToSigmaRatio" in budgetMeta:
        ratioVal = float(budgetMeta.get("sharedBackgroundToSigmaRatio", 0.0))
        return ratioVal if math.isfinite(ratioVal) and ratioVal >= 0.0 else 0.0
    nullSds = budgetMeta.get("replicateNullSds") or ()
    if not nullSds:
        return 0.0
    medNull = float(np.median(np.asarray(nullSds, dtype=np.float64)))
    if medNull <= 1.0e-12:
        return 0.0
    return float(float(budgetMeta.get("sharedBackgroundSd", 0.0)) / medNull)


def _write_sensitivity_tsv(
    config: RoccoConfig,
    final_output: str,
    chrom_cache: Mapping[str, Mapping[str, Any]],
    chrom_budgets: Mapping[str, Mapping[str, Any]],
    resolution_meta: Mapping[str, Any],
) -> str | None:
    """Write the 4-axis sensitivity summary TSV alongside the main BED output."""
    if not config.outputParams.writeSensitivity or not chrom_cache:
        return None

    peakCfg = config.peakParams
    outputRoot = (
        config.outputParams.outputPrefix
        if config.outputParams.outputPrefix is not None
        else _output_prefix_root(final_output)
    )
    sensitivityPath = f"{outputRoot}.sensitivity.tsv"

    manualPen = peakCfg.selectionPenalty is not None
    skipInvariantAxes = manualPen or (str(peakCfg.budgetMode).lower() == "flat")

    chromKeys = list(chrom_cache.keys())
    firstEntry = chrom_cache[chromKeys[0]]
    isUndetrendedGiven = firstEntry.get("scoringMethod") == "given" and not bool(
        peakCfg.signalDetrend
    )
    sensitivityPlan = firstEntry.get("sensitivityPlan")
    probeBudgetsByWindow = firstEntry.get("probeBudgetsByWindow") or {}
    fallbackWindowBP = int(
        round(_FALLBACK_LENGTH_SCALE_BP * float(peakCfg.scaleMultiplier))
    )
    if skipInvariantAxes or isUndetrendedGiven:
        chosenWindowBP = int(
            chrom_budgets[chromKeys[0]].get("baselineWindowBP", fallbackWindowBP)
        )
    else:
        if sensitivityPlan is None:
            chosenBP = int(
                chrom_budgets[chromKeys[0]].get("baselineWindowBP", fallbackWindowBP)
            )
            sensitivityPlan = resolveSensitivityWindowsBP(
                chosenBP,
                lengthScaleMeta=firstEntry.get("lengthScale"),
                scaleMultiplier=peakCfg.scaleMultiplier,
                stepBP=int(firstEntry.get("intervalBP", 100)),
            )
        chosenWindowBP = int(sensitivityPlan["chosenWindowBP"])

    uniformExplicit = bool(resolution_meta.get("uniformExplicitBudget", False))
    rescale = float(resolution_meta.get("budgetRescale", 1.0))
    scaleChrom = float(
        resolution_meta.get("scaleChromBudgets", peakCfg.scaleChromBudgets)
    )
    minCap = (
        0.0 if (not manualPen and peakCfg.budget is not None) else _DEFAULT_MIN_BUDGET
    )
    maxCap = (
        1.0 if (not manualPen and peakCfg.budget is not None) else _DEFAULT_MAX_BUDGET
    )
    minLenBP = peakCfg.minLengthBP

    flooredScoresByChrom: dict[str, np.ndarray] = {}
    defaultSolByChrom: dict[str, np.ndarray] = {}
    mappableBinsByChrom: dict[str, int] = {}
    mappableFracByChrom: dict[str, float] = {}
    for chrom in chromKeys:
        cd = chrom_cache[chrom]
        flooredScoresByChrom[chrom] = _applyUnmappableFloor(
            np.asarray(cd["scores"], dtype=np.float64), cd
        )
        defaultSolByChrom[chrom] = np.asarray(cd["solution"], dtype=np.uint8) > 0
        mMask = cd.get("mappableMask")
        if mMask is not None:
            mMaskArr = np.asarray(mMask, dtype=bool)
            nMap = int(np.count_nonzero(mMaskArr))
            mappableBinsByChrom[chrom] = nMap
            mappableFracByChrom[chrom] = (
                float(nMap / mMaskArr.size) if mMaskArr.size > 0 else 1.0
            )
        else:
            nTot = int(defaultSolByChrom[chrom].size)
            mappableBinsByChrom[chrom] = nTot
            mappableFracByChrom[chrom] = 1.0

    def _summarizeSol(
        chrom: str, solBoolVec: np.ndarray
    ) -> tuple[int, list[int], int, int]:
        cd = chrom_cache[chrom]
        defBoolVec = defaultSolByChrom[chrom]
        selCount = int(np.count_nonzero(solBoolVec))
        inter = int(np.count_nonzero(solBoolVec & defBoolVec))
        union = int(np.count_nonzero(solBoolVec | defBoolVec))
        runs = _solution_runs(
            solBoolVec,
            cd["intervals"],
            chrom_end_bp=cd.get("endBP"),
            step_bp=cd.get("intervalBP"),
        )
        widths = [
            int(e - s)
            for _, _, s, e in runs
            if minLenBP is None or int(e - s) >= int(minLenBP)
        ]
        return selCount, widths, inter, union

    dpGammaByChrom: dict[str, float] = {
        chrom: float(chrom_cache[chrom].get("dpGamma", chrom_cache[chrom]["gamma"]))
        for chrom in chromKeys
    }
    solveCache: dict[
        tuple[str, float | None, float], tuple[int, list[int], int, int]
    ] = {}
    defaultStatsByChrom: dict[str, tuple[int, list[int], int, int]] = {}
    for chrom in chromKeys:
        defKey = (
            chrom,
            None
            if manualPen
            else round(
                _effectiveSolveBudget(
                    chrom_budgets[chrom],
                    explicitBudget=peakCfg.budget,
                ),
                9,
            ),
            round(dpGammaByChrom[chrom], 9),
        )
        statsTuple = _summarizeSol(chrom, defaultSolByChrom[chrom])
        defaultStatsByChrom[chrom] = statsTuple
        solveCache[defKey] = statsTuple

    def _solveSetting(
        chrom: str,
        budgetForDP: float | None,
        gammaVal: float,
    ) -> tuple[int, list[int], int, int]:
        key = (
            chrom,
            None if manualPen else round(float(budgetForDP or 0.0), 9),
            round(float(gammaVal), 9),
        )
        cached = solveCache.get(key)
        if cached is not None:
            return cached
        solVec, _, _ = _solveChromWithMode(
            flooredScoresByChrom[chrom],
            chrom_cache[chrom],
            budget=None if manualPen else float(budgetForDP or 0.0),
            gamma=float(gammaVal),
            selectionPenalty=peakCfg.selectionPenalty,
        )
        res = _summarizeSol(chrom, np.asarray(solVec, dtype=np.uint8) > 0)
        solveCache[key] = res
        return res

    def _mapToDPBudget(rawMapBud: float, chrom: str) -> tuple[float, float]:
        if uniformExplicit and peakCfg.budget is not None:
            resolvedMap = min(max(float(peakCfg.budget) * scaleChrom, minCap), maxCap)
            return float(resolvedMap), float(resolvedMap * mappableFracByChrom[chrom])
        if rawMapBud <= 0.0:
            return 0.0, 0.0
        resolvedMap = min(max(rawMapBud * rescale * scaleChrom, minCap), maxCap)
        return float(resolvedMap), float(resolvedMap * mappableFracByChrom[chrom])

    def _evaluateAxisSetting(
        axis: str,
        setting: str,
        value: float | int,
        isDefault: bool,
        *,
        perChromMeta: Mapping[str, tuple[float, float, float, float | None, float]],
    ) -> tuple[dict[str, Any], dict[str, dict[str, Any]]]:
        chromRows: dict[str, dict[str, Any]] = {}
        activeWeights: list[float] = []
        activeBuds: list[float] = []
        activePooled: list[float] = []
        activeShBg: list[float] = []
        totSel = 0
        totMap = 0
        totInter = 0
        totUnion = 0
        allWidths: list[int] = []

        for chrom in chromKeys:
            mapBud, pooledMapBud, shBgRatio, dpBud, gammaVal = perChromMeta[chrom]
            nMap = mappableBinsByChrom[chrom]
            if isDefault:
                selCount, widths, inter, union = defaultStatsByChrom[chrom]
            else:
                selCount, widths, inter, union = _solveSetting(chrom, dpBud, gammaVal)
            totSel += selCount
            totMap += nMap
            totInter += inter
            totUnion += union
            allWidths.extend(widths)
            if mapBud > 0.0 and nMap > 0:
                activeWeights.append(float(nMap))
                activeBuds.append(mapBud)
                activePooled.append(pooledMapBud)
                activeShBg.append(shBgRatio)
            chromRows[chrom] = {
                "chrom": chrom,
                "axis": axis,
                "setting": setting,
                "value": value,
                "isDefault": isDefault,
                "budgetPct": 100.0 * mapBud,
                "pooledBudgetPct": 100.0 * pooledMapBud,
                "shBgToNull": shBgRatio,
                "selectedPct": (100.0 * selCount / nMap) if nMap > 0 else 0.0,
                "peakCount": len(widths),
                "medianWidthBP": float(np.median(widths)) if widths else 0.0,
                "jaccardVsDefault": (float(inter / union) if union > 0 else 1.0),
            }

        if activeWeights:
            wArr = np.asarray(activeWeights, dtype=np.float64)
            gwBud = float(np.average(activeBuds, weights=wArr))
            gwPooled = float(np.average(activePooled, weights=wArr))
            gwShBg = float(np.average(activeShBg, weights=wArr))
        else:
            gwBud = 0.0
            gwPooled = 0.0
            gwShBg = 0.0
        gwRow = {
            "chrom": "GENOME_WIDE",
            "axis": axis,
            "setting": setting,
            "value": value,
            "isDefault": isDefault,
            "budgetPct": 100.0 * gwBud,
            "pooledBudgetPct": 100.0 * gwPooled,
            "shBgToNull": gwShBg,
            "selectedPct": (100.0 * totSel / totMap) if totMap > 0 else 0.0,
            "peakCount": len(allWidths),
            "medianWidthBP": float(np.median(allWidths)) if allWidths else 0.0,
            "jaccardVsDefault": (float(totInter / totUnion) if totUnion > 0 else 1.0),
        }
        return gwRow, chromRows

    def _windowSettingMeta(
        windowBP: int, isDef: bool
    ) -> dict[str, tuple[float, float, float, float | None, float]]:
        winBuds = probeBudgetsByWindow.get(int(windowBP))
        metaMap: dict[str, tuple[float, float, float, float | None, float]] = {}
        for chrom in chromKeys:
            gammaVal = dpGammaByChrom[chrom]
            if isDef or winBuds is None or chrom not in winBuds:
                bm = chrom_budgets[chrom]
                resMap = float(bm["resolvedMappableBudgetFraction"])
                rawPooled = float(bm.get("pooledBudgetFraction", bm["budgetFraction"]))
                resPooled, _ = _mapToDPBudget(rawPooled, chrom)
                metaMap[chrom] = (
                    resMap,
                    resPooled,
                    _shBgToNullRatio(bm),
                    _effectiveSolveBudget(bm, explicitBudget=peakCfg.budget),
                    gammaVal,
                )
            else:
                bm = winBuds[chrom]
                resMap, dpBud = _mapToDPBudget(float(bm["budgetFraction"]), chrom)
                if peakCfg.budget is None:
                    tBuds = bm.get("thresholdBudgets")
                    if (
                        tBuds
                        and float(np.median(np.asarray(tBuds, dtype=np.float64))) <= 0.0
                    ):
                        dpBud = 0.0
                resPooled, _ = _mapToDPBudget(
                    float(bm.get("pooledBudgetFraction", bm["budgetFraction"])), chrom
                )
                metaMap[chrom] = (
                    resMap,
                    resPooled,
                    _shBgToNullRatio(bm),
                    dpBud,
                    gammaVal,
                )
        return metaMap

    gwRows: list[dict[str, Any]] = []
    perChromRowsByChrom: dict[str, list[dict[str, Any]]] = {c: [] for c in chromKeys}

    def _recordSetting(
        axis: str,
        setting: str,
        value: float | int,
        isDefault: bool,
        metaMap: Mapping[str, tuple[float, float, float, float | None, float]],
    ) -> None:
        gwRow, chromRows = _evaluateAxisSetting(
            axis, setting, value, isDefault, perChromMeta=metaMap
        )
        gwRows.append(gwRow)
        for chrom in chromKeys:
            perChromRowsByChrom[chrom].append(chromRows[chrom])

    if not skipInvariantAxes and not isUndetrendedGiven:
        assert sensitivityPlan is not None
        # axis 1: baselineWindowBP ladder deduplicated with chosen window
        for wBP in sensitivityPlan["baselineWindowsBP"]:
            wInt = int(wBP)
            isDef = wInt == chosenWindowBP
            _recordSetting(
                "baselineWindowBP",
                _formatWindowLabel(wInt),
                wInt,
                isDef,
                _windowSettingMeta(wInt, isDef),
            )

    # axis 2: gamma transition penalty across configured multipliers
    defaultWindowMeta = _windowSettingMeta(chosenWindowBP, True)
    baseDpGamma = dpGammaByChrom[chromKeys[0]]
    for factor in _SENSITIVITY_GAMMA_FACTORS:
        isDef = abs(float(factor) - 1.0) <= 1.0e-12
        gammaMeta = {
            chrom: (
                defaultWindowMeta[chrom][0],
                defaultWindowMeta[chrom][1],
                defaultWindowMeta[chrom][2],
                defaultWindowMeta[chrom][3],
                dpGammaByChrom[chrom] * float(factor),
            )
            for chrom in chromKeys
        }
        _recordSetting(
            "gamma",
            f"{float(factor):g}x",
            round(baseDpGamma * float(factor), 6),
            isDef,
            gammaMeta,
        )

    if not skipInvariantAxes:
        # axis 3: Dawid-Skene z-threshold or EB lfdr-threshold sweep
        firstBm = chrom_budgets[chromKeys[0]]
        zThresholds = tuple(firstBm.get("zThresholds") or ())
        lfdrThresholds = tuple(firstBm.get("lfdrThresholds") or ())
        sweepThresholds = zThresholds if zThresholds else lfdrThresholds
        sweepLabelPrefix = "z=" if zThresholds else "lfdr<"
        defaultThreshIdx = len(sweepThresholds) // 2
        for zIdx, zVal in enumerate(sweepThresholds):
            isDef = zIdx == defaultThreshIdx
            zMeta: dict[str, tuple[float, float, float, float | None, float]] = {}
            for chrom in chromKeys:
                bm = chrom_budgets[chrom]
                gammaVal = dpGammaByChrom[chrom]
                if isDef:
                    zMeta[chrom] = defaultWindowMeta[chrom]
                else:
                    tBuds = bm.get("thresholdBudgets") or ()
                    pBuds = bm.get("pooledThresholdBudgets") or tBuds
                    rawZBud = float(tBuds[zIdx]) if zIdx < len(tBuds) else 0.0
                    rawZPooled = float(pBuds[zIdx]) if zIdx < len(pBuds) else rawZBud
                    zeroSignalZ = peakCfg.budget is None and rawZBud <= 0.0
                    # mirror pass-2 floor/cap behavior on non-degenerate chromosomes
                    if float(bm.get("budgetFraction", 0.0)) > 0.0:
                        rawZBud = min(
                            max(rawZBud, _DEFAULT_MIN_BUDGET), _DEFAULT_MAX_BUDGET
                        )
                        rawZPooled = min(
                            max(rawZPooled, _DEFAULT_MIN_BUDGET), _DEFAULT_MAX_BUDGET
                        )
                    else:
                        rawZBud = 0.0
                        rawZPooled = 0.0
                    resMap, dpBud = _mapToDPBudget(rawZBud, chrom)
                    if zeroSignalZ:
                        dpBud = 0.0
                    resPooled, _ = _mapToDPBudget(rawZPooled, chrom)
                    zMeta[chrom] = (
                        resMap,
                        resPooled,
                        _shBgToNullRatio(bm),
                        dpBud,
                        gammaVal,
                    )
            _recordSetting(
                "budgetThreshold",
                f"{sweepLabelPrefix}{float(zVal):g}",
                float(zVal),
                isDef,
                zMeta,
            )

        if not isUndetrendedGiven:
            # axis 4: lengthScaleCI mapped through _resolveBaselineWindowBP
            assert sensitivityPlan is not None
            for ciEntry in sensitivityPlan["lengthScaleCI"]:
                ciWinBP = int(ciEntry["windowBP"])
                isDef = bool(ciEntry["isDefault"])
                _recordSetting(
                    "lengthScaleCI",
                    str(ciEntry["setting"]),
                    round(float(ciEntry["scaleBP"]), 2),
                    isDef,
                    _windowSettingMeta(ciWinBP, isDef),
                )

    def _formatRow(row: Mapping[str, Any]) -> str:
        valRaw = row["value"]
        valStr = str(valRaw) if isinstance(valRaw, int) else f"{float(valRaw):g}"
        return "\t".join(
            [
                str(row["chrom"]),
                str(row["axis"]),
                str(row["setting"]),
                valStr,
                "true" if bool(row["isDefault"]) else "false",
                f"{float(row['budgetPct']):.4f}",
                f"{float(row['pooledBudgetPct']):.4f}",
                f"{float(row['shBgToNull']):.4f}",
                f"{float(row['selectedPct']):.4f}",
                str(int(row["peakCount"])),
                f"{float(row['medianWidthBP']):.1f}",
                f"{float(row['jaccardVsDefault']):.4f}",
            ]
        )

    Path(sensitivityPath).parent.mkdir(parents=True, exist_ok=True)
    with open(sensitivityPath, "w", encoding="utf-8") as handle:
        handle.write("\t".join(_SENSITIVITY_COLUMNS) + "\n")
        for row in gwRows:
            handle.write(_formatRow(row) + "\n")
        for chrom in chromKeys:
            for row in perChromRowsByChrom[chrom]:
                handle.write(_formatRow(row) + "\n")

    axisOrder: list[str] = []
    axisJaccards: dict[str, list[float]] = {}
    for row in gwRows:
        axisName = str(row["axis"])
        if axisName not in axisJaccards:
            axisOrder.append(axisName)
            axisJaccards[axisName] = []
        if not bool(row["isDefault"]):
            axisJaccards[axisName].append(float(row["jaccardVsDefault"]))
    compactPieces = []
    for axisName in axisOrder:
        vals = axisJaccards[axisName]
        if vals:
            compactPieces.append(f"{axisName} J={min(vals):.3f}...{max(vals):.3f}")
    logger.info(
        "Sensitivity summary (%s): %s",
        sensitivityPath,
        " | ".join(compactPieces) if compactPieces else "written",
    )
    if logger.isEnabledFor(logging.DEBUG):
        bannerPieces = [
            f"{r['axis']}:{r['setting']}=bud:{r['budgetPct']:.2f}%/sel:{r['selectedPct']:.2f}%/J:{r['jaccardVsDefault']:.3f}"
            for r in gwRows
        ]
        logger.debug("Sensitivity details: %s", " | ".join(bannerPieces))
    return sensitivityPath


def _run_single_rocco(
    resolvedConfig: RoccoConfig,
    *,
    reader: Any | None = None,
    precomputedTotals: Any | None = None,
) -> dict[str, Any]:
    run_id = str(int(uuid.uuid4().hex[:5], base=16))
    chromList = list(resolvedConfig.genomeParams.chromosomes)
    chromLabel = (
        chromList[0] if len(chromList) == 1 else f"{chromList[0]}...{chromList[-1]}"
    )
    if resolvedConfig.inputParams.hasGivenTracks:
        logger.info(
            "ROCCO %s | run=%s (%s) | given signal/sigma tracks, %d chroms (%s), step=%d bp, lengthScale=%d bp, detrend=%s, bgSharedVar=%s, peakMode=%s",
            __version__,
            run_id,
            resolvedConfig.experimentName,
            len(chromList),
            chromLabel,
            int(resolvedConfig.countingParams.intervalSizeBP),
            int(resolvedConfig.peakParams.lengthScaleBP or 0),
            bool(resolvedConfig.peakParams.signalDetrend),
            resolvedConfig.peakParams.scoreBgSharedVar,
            resolvedConfig.peakParams.peakMode,
        )
        logger.debug(
            "Given inputs: signal=%s, sigma=%s",
            resolvedConfig.inputParams.signalTrack,
            resolvedConfig.inputParams.sigmaTrack,
        )
    else:
        logger.info(
            "ROCCO %s | run=%s (%s) | %d samples, %d chroms (%s), step=%d bp, peakMode=%s",
            __version__,
            run_id,
            resolvedConfig.experimentName,
            len(resolvedConfig.inputParams.samples),
            len(chromList),
            chromLabel,
            int(resolvedConfig.countingParams.intervalSizeBP),
            resolvedConfig.peakParams.peakMode,
        )
        logger.debug(
            "Inputs: %s",
            [sample.path for sample in resolvedConfig.inputParams.samples],
        )
    if resolvedConfig.inputParams.hasControls:
        logger.info(
            "Controls: %d (unique=%d, fixControl=%s, pseudocount=%.3g)",
            len(resolvedConfig.inputParams.controlSamples),
            len(resolvedConfig.inputParams.uniqueControlSamples),
            bool(resolvedConfig.countingParams.fixControl),
            float(resolvedConfig.countingParams.pseudocount),
        )
        logger.debug(
            "Control paths: %s",
            [sample.path for sample in resolvedConfig.inputParams.controlSamples],
        )
    logger.debug("Chromosomes: %s", chromList)

    with tempfile.TemporaryDirectory(prefix="rocco_run_") as runTempDir:
        chrom_cache, normMeta = _build_chrom_cache(
            resolvedConfig,
            prefixSpoolDir=runTempDir,
            reader=reader,
            precomputedTotals=precomputedTotals,
        )
        chrom_budgets, resolutionMeta = _resolve_budgets(chrom_cache, resolvedConfig)
        tmp_chrom_bed_files = _solve_cached_chromosomes(
            chrom_cache,
            chrom_budgets,
            resolvedConfig,
            run_id,
            output_dir=runTempDir,
        )
        logger.debug("Combining chromosome solutions")
        final_output = combine_chrom_results(
            tmp_chrom_bed_files,
            resolvedConfig.outputParams.outputFile,
            name_features=False,
        )
        if os.path.exists(final_output):
            with open(final_output, "r", encoding="utf-8") as bedHandle:
                bedCount = sum(1 for line in bedHandle if line.strip())
            logger.info("Final BED output: %s (%d peaks)", final_output, bedCount)

        peakOutputs = _generate_peak_mode_outputs(
            resolvedConfig,
            final_output,
            chrom_cache,
            chrom_budgets,
        )
        sensitivityFile = _write_sensitivity_tsv(
            resolvedConfig,
            final_output,
            chrom_cache,
            chrom_budgets,
            resolutionMeta,
        )
        if sensitivityFile is not None:
            peakOutputs["sensitivityFile"] = sensitivityFile

    firstCache = next(iter(chrom_cache.values()))
    lengthScaleMeta = firstCache.get("lengthScale")
    blockPriorMeta = firstCache.get("blockPrior")
    _logBudgetDiagnosticWarnings(
        chrom_cache,
        chrom_budgets,
        blockPrior=blockPriorMeta,
        sensitivityPath=sensitivityFile,
    )
    return {
        "outputFile": final_output,
        **peakOutputs,
        "chromosomes": list(chrom_cache.keys()),
        "normalization": normMeta,
        "lengthScale": lengthScaleMeta,
        "blockPrior": blockPriorMeta,
    }


def run_rocco(
    config: RoccoConfig | str | Path | Mapping[str, Any],
    overrides: Sequence[str] | None = None,
) -> dict[str, Any]:
    """Run consensus peak calling from a YAML configuration across one or more fits."""
    resolvedConfig = resolveConfig(config, overrides=overrides)
    if resolvedConfig.scParams.hasMultiFits:
        return executeSingleCellFits(resolvedConfig, _run_single_rocco)
    return _run_single_rocco(resolvedConfig)


class _CLIArgumentParser(argparse.ArgumentParser):
    def error(self, message: str) -> None:
        super().error(f"{message}\n  * {_CLI_HELP_HINT}")


def _build_arg_parser() -> argparse.ArgumentParser:
    parser = _CLIArgumentParser(
        prog="rocco",
        description="ROCCO Consensus Peak Calling CLI",
        allow_abbrev=False,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "CLI examples:\n"
            "  rocco --config run.yaml\n"
            "  rocco --config run.yaml --set countingParams.intervalSizeBP=50\n"
            "  rocco --config run.yaml --set 'genomeParams.chromosomes=[chr21, chr22]'\n\n"
            "- Override values use the same YAML syntax as --config: numbers, booleans, strings, lists, mappings, null.\n"
            "- If a config key is repeated in --set, the rightmost instance is used.\n"
            "- List indexing and whole-section replacement are unsupported.\n"
            "- Relative paths in --set resolve from the current working directory."
        ),
    )
    parser.add_argument(
        "--config",
        type=str,
        default=None,
        dest="config",
        help="Path to a ROCCO YAML configuration file.",
    )
    parser.add_argument(
        "--set",
        action="append",
        default=[],
        dest="configOverrides",
        metavar="KEY=VALUE",
        help="Override a YAML configuration setting. Repeat for multiple settings. Requires --config.",
    )
    parser.add_argument(
        "--verbose",
        action="store_true",
        default=False,
        help="Enable verbose debug logging for rocco and ccounts.",
    )
    parser.add_argument(
        "--version",
        action="version",
        version=f"rocco {__version__}",
    )
    return parser


def _configure_logging(verbose: bool) -> None:
    level = logging.DEBUG if verbose else logging.INFO
    logFormat = (
        "%(asctime)s - %(name)s.%(funcName)s - %(levelname)s - %(message)s"
        if verbose
        else "%(asctime)s [%(levelname)s] %(message)s"
    )
    logging.basicConfig(
        level=level,
        format=logFormat,
        force=True,
    )
    logging.getLogger("rocco").setLevel(level)
    logging.getLogger("ccounts").setLevel(logging.DEBUG if verbose else logging.WARNING)


def main(argv: Sequence[str] | None = None) -> None:
    """Entry point for the `rocco` command-line interface."""
    parser = _build_arg_parser()
    args = parser.parse_args(argv)

    if args.configOverrides and not args.config:
        parser.error("--set requires --config")

    _configure_logging(bool(args.verbose))

    if not args.config:
        sys.stderr.write(
            f"No config file provided; run with `--config <path_to_config.yaml>`.\n{_CLI_HELP_HINT}\n"
        )
        sys.exit(1)

    if not os.path.isfile(args.config):
        sys.stderr.write(
            f"Config file {args.config} does not exist.\n{_CLI_HELP_HINT}\n"
        )
        sys.exit(1)

    try:
        rawConfig = loadConfig(args.config)
        if args.configOverrides:
            rawConfig = applyConfigOverrides(rawConfig, args.configOverrides)
        resolvedConfig = resolveConfig(rawConfig)
    except (TypeError, ValueError) as exc:
        parser.error(str(exc))

    run_rocco(resolvedConfig)


if __name__ == "__main__":
    main()
