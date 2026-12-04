#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""ROCCO consensus peak calling pipeline and YAML-driven CLI."""

from __future__ import annotations

import argparse
from collections.abc import Mapping, Sequence
import logging
import os
from pathlib import Path
from pprint import pformat
import sys
import tempfile
from typing import Any
import uuid

import numpy as np
import scipy.stats as stats

from rocco._version import __version__
from rocco.config import (
    PeakConfig,
    RoccoConfig,
    applyConfigOverrides,
    loadConfig,
    resolveConfig,
)
from rocco.dp import solve_chrom_exact
from rocco.inference import (
    estimateGaussianEmpiricalNull,
    estimateGaussianEmpiricalNullFdrThreshold,
    estimateStationaryBootstrapBudget,
    estimate_empirical_bayes_budgets,
    score_loci_wls,
)
from rocco.readtracks import (
    buildNormalization,
    estimateLengthScale,
    estimateLengthScaleFromTracks,
    openCcountsReader,
    readChromosomeTrack,
)
import rocco.scores as posthoc_scores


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
    """Convert a per-chromosome binary DP solution vector into a merged BED file."""
    if len(intervals) != len(solution):
        raise ValueError(
            f"Intervals and solution must have the same length at the pre-merge stage: {len(intervals)} != {len(solution)}"
        )

    if check_gaps_intervals:
        if len(set(np.diff(intervals))) > 1:
            raise ValueError(
                f"Intervals must be contiguous: {set(np.diff(intervals))}"
            )
    if step_bp is not None:
        step_ = int(step_bp)
    else:
        step_ = int(intervals[1] - intervals[0]) if len(intervals) > 1 else 1
    filename = (
        f"rocco_{chromosome}.bed" if ID is None else f"rocco_{ID}_{chromosome}.bed"
    )
    output_file = (
        str(Path(output_dir) / filename) if output_dir is not None else filename
    )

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
    """Merge individual chromosome BED outputs into a single sorted BED file."""
    printed_colct_msg = False

    if os.path.exists(output_file):
        logger.info("Removing existing output file: %s", output_file)
        try:
            os.remove(output_file)
        except OSError:
            logger.info("Could not remove existing output file: %s", output_file)
    combined_records: list[tuple[str, int, int]] = []
    for chrom_bed_file in chrom_bed_files:
        if not os.path.exists(chrom_bed_file):
            raise FileNotFoundError(f"File does not exist: {chrom_bed_file}")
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


def score_central_tendency_chrom(
    chrom_matrix: np.ndarray,
    method: str = "quantile",
    quantile: float = 0.50,
    tprop: float = 0.05,
    power: float = 1.0,
) -> np.ndarray:
    """Compute a column-wise location summary across pre-scored tracks."""
    chromMat = np.asarray(chrom_matrix, dtype=float)
    if chromMat.ndim != 2:
        raise ValueError("`chrom_matrix` must be a 2D array.")
    if chromMat.shape[0] == 1:
        return np.power(chromMat[0, :], power)

    centralVec = None
    if method == "quantile":
        if not 0.0 <= quantile <= 1.0:
            logger.warning("`quantile` must be in [0, 1]; using median instead")
            quantile = 0.50
        if quantile == 0.50:
            centralVec = np.nanmedian(chromMat, axis=0)
        else:
            centralVec = np.nanquantile(
                chromMat,
                quantile,
                axis=0,
                method="nearest",
            )
    elif method == "tmean":
        lowerVec = np.quantile(chromMat, tprop, axis=0, method="nearest")
        upperVec = np.quantile(chromMat, 1.0 - tprop, axis=0, method="nearest")
        centralVec = np.array(
            [
                stats.tmean(
                    chromMat[:, idx],
                    limits=(lowerVec[idx], upperVec[idx]),
                    inclusive=(True, True),
                )
                for idx in range(chromMat.shape[1])
            ],
            dtype=float,
        )
    elif method == "mean":
        centralVec = np.mean(chromMat, axis=0)

    if centralVec is None:
        raise ValueError(f"Central tendency method not recognized: {method}")

    return np.power(centralVec, power)


def cscores_quantiles(
    chrom_scores: np.ndarray,
    quantiles: np.ndarray | None = None,
    add_newlines: bool = True,
) -> str:
    """Return a formatted summary string of locus-score quantiles."""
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


def _long_all_zero_mask(normMat: np.ndarray, minBins: int) -> np.ndarray:
    allZeroVec = np.all(normMat <= 0.0, axis=0)
    nBins = int(allZeroVec.size)
    maskVec = np.zeros(nBins, dtype=bool)
    if nBins == 0 or not np.any(allZeroVec):
        return maskVec
    paddedVec = np.empty(nBins + 2, dtype=np.int8)
    paddedVec[0] = 0
    paddedVec[1 : nBins + 1] = allZeroVec
    paddedVec[nBins + 1] = 0
    edgesVec = np.diff(paddedVec)
    startsVec = np.flatnonzero(edgesVec == 1)
    endsVec = np.flatnonzero(edgesVec == -1)
    minRun = max(1, int(minBins))
    for startIdx, endIdx in zip(startsVec, endsVec):
        if int(endIdx - startIdx) >= minRun:
            maskVec[int(startIdx) : int(endIdx)] = True
    return maskVec


def _make_null_blocks(num_loci: int, num_blocks: int) -> list[tuple[int, int]]:
    numLoci = int(num_loci)
    numBlocks = int(num_blocks)
    if numLoci <= 0:
        raise ValueError("`num_loci` must be positive")
    if numBlocks <= 0:
        raise ValueError("`num_null_blocks` must be positive")
    blockCount = int(min(numBlocks, numLoci))
    edgesVec = np.linspace(0, numLoci, blockCount + 1, dtype=np.int64)
    return [
        (int(edgesVec[idx]), int(edgesVec[idx + 1]))
        for idx in range(blockCount)
        if int(edgesVec[idx + 1]) > int(edgesVec[idx])
    ]


def _budget_block_record(
    blockID: int,
    startIndex: int,
    stopIndex: int,
    chromIntervals: np.ndarray,
    intervalBP: int,
    budgetMetadata: dict[str, Any],
) -> dict[str, Any]:
    return {
        "blockID": int(blockID),
        "startIndex": int(startIndex),
        "stopIndex": int(stopIndex),
        "startBP": int(chromIntervals[int(startIndex)]),
        "stopBP": int(chromIntervals[int(stopIndex) - 1] + int(intervalBP)),
        **budgetMetadata,
    }


def _budget_value(chrom_budget: Mapping[str, Any]) -> float:
    return float(chrom_budget["posteriorBudgetFraction"])


def _solver_budget_blocks(chrom_budget: Mapping[str, Any]) -> np.ndarray:
    return np.asarray(
        [
            (
                block["startIndex"],
                block["stopIndex"],
                block["posteriorBudgetFraction"],
            )
            for block in chrom_budget["budgetBlocks"]
        ],
        dtype=np.float64,
    )


def _compute_narrowpeak_summit_offsets(
    peaks: str | Path | Sequence[tuple[str, int, int]],
    chrom_cache: Mapping[str, Mapping[str, Any]],
) -> dict[str, int]:
    """Compute narrowPeak summit offsets from WLS effectMean bin centers in memory."""
    if isinstance(peaks, (str, Path)):
        records, _ = _read_bed_records(str(peaks))
    else:
        records = [(str(c), int(s), int(e)) for c, s, e in peaks]

    loadedMeans: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    offsets: dict[str, int] = {}
    for chrom, start, end in records:
        peakName = f"{chrom}_{start}_{end}"
        summitOffset = -1
        chromData = chrom_cache.get(chrom, {})
        peakLength = int(end) - int(start)
        if peakLength > 0:
            if chrom not in loadedMeans:
                effectMean = chromData.get("effectMean")
                effectMeanPath = chromData.get("effectMeanSpoolPath")
                intervals = chromData.get("intervals")
                if effectMean is None and effectMeanPath is not None:
                    effectMean = np.load(effectMeanPath, mmap_mode="r", allow_pickle=False)
                if effectMean is not None and intervals is not None:
                    startsVec = np.asarray(intervals, dtype=np.int64)
                    meanVec = np.asarray(effectMean, dtype=np.float64)
                    step = int(
                        chromData.get(
                            "intervalBP",
                            int(startsVec[1] - startsVec[0]) if startsVec.size > 1 else 1,
                        )
                    )
                    endBP = int(
                        chromData.get(
                            "endBP",
                            int(startsVec[-1] + step) if startsVec.size > 0 else 0,
                        )
                    )
                    binEndsVec = np.minimum(startsVec + step, endBP)
                    centersVec = (startsVec + binEndsVec) // 2
                    loadedMeans[chrom] = (startsVec, centersVec, meanVec)

            if chrom in loadedMeans:
                startsVec, centersVec, meanVec = loadedMeans[chrom]
                left = int(np.searchsorted(startsVec, int(start), side="left"))
                right = int(np.searchsorted(startsVec, int(end), side="left"))
                if right > left:
                    localMeanVec = meanVec[left:right]
                    if np.any(np.isfinite(localMeanVec)):
                        localIdx = int(np.nanargmax(localMeanVec))
                        summitBP = int(centersVec[left + localIdx])
                        summitOffset = int(
                            np.clip(summitBP - int(start), 0, max(peakLength - 1, 0))
                        )
        offsets[peakName] = summitOffset
    return offsets


def _solve_cached_chromosome(chrom_: str) -> tuple[str, float, dict, np.ndarray, str]:
    state = _CHROM_SOLVE_PROCESS_STATE
    if state is None:
        raise RuntimeError("Chromosome solve state is not initialized")
    chrom_data = state["chrom_cache"][chrom_]
    chrom_gamma = chrom_data["gamma"]
    raw_scores = np.asarray(chrom_data["scores"], dtype=np.float64)
    if not np.all(np.isfinite(raw_scores)):
        raise ValueError(f"{chrom_} scores contain non-finite values")
    try:
        chrom_gamma = float(chrom_gamma)
    except (TypeError, ValueError) as exc:
        raise ValueError(
            f"{chrom_} gamma could not be read as a finite number"
        ) from exc
    if not np.isfinite(chrom_gamma) or chrom_gamma < 0.0:
        raise ValueError(f"{chrom_} gamma must be finite and non-negative")

    # apply post-budget exclusion floor only after estimateStationaryBootstrapBudget
    solve_scores = raw_scores
    mappable_mask = chrom_data.get("mappableMask")
    if mappable_mask is not None:
        floor_mask = ~np.asarray(mappable_mask, dtype=bool)
    else:
        blacklist_mask = chrom_data.get("blacklistMask")
        floor_mask = (
            np.asarray(blacklist_mask, dtype=bool)
            if blacklist_mask is not None
            else None
        )
    if floor_mask is not None and np.any(floor_mask):
        solve_scores = raw_scores.copy()
        solve_scores[floor_mask] = -1.0e6

    chrom_budget_blocks = None
    if state["selection_penalty"] is None:
        chrom_budget_blocks = _solver_budget_blocks(state["chrom_budgets"][chrom_])
        if np.any(~np.isfinite(chrom_budget_blocks[:, 2])) or np.any(
            chrom_budget_blocks[:, 2] < 0.0
        ):
            raise ValueError(f"{chrom_} block budgets must be finite and non-negative")
    chrom_sol, chrom_obj, chrom_meta = solve_chrom_exact(
        solve_scores,
        budget=None,
        budget_blocks=chrom_budget_blocks,
        gamma=chrom_gamma,
        selection_penalty=state["selection_penalty"],
        return_details=True,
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


def _build_chrom_cache(
    config: RoccoConfig,
    *,
    prefixSpoolDir: str | None = None,
) -> tuple[dict[str, dict[str, Any]], dict[str, Any]]:
    genomeCfg = config.genomeParams
    inputCfg = config.inputParams
    countingCfg = config.countingParams
    peakCfg = config.peakParams

    chrom_cache: dict[str, dict[str, Any]] = {}
    lowMemory = bool(countingCfg.lowMemory)
    retainRawForPeaks = (
        inputCfg.trackRole == "counts" and peakCfg.peakMode is not None
    )
    retainSummitMean = (
        inputCfg.trackRole == "counts" and peakCfg.peakMode in {"narrow", "both"}
    )

    with openCcountsReader(config, chromSizes=genomeCfg.chromSizes) as reader:
        normalization, normMeta = buildNormalization(
            reader,
            config,
            genomeCfg.chromSizes,
            genomeCfg.blacklistRanges,
        )
        logger.info("Normalization: %s", normMeta)
        readScaleFactor = (
            float(countingCfg.scaleFactor) if normalization is None else 1.0
        )
        coveredRanges: dict[str, tuple[int, int]] = {}
        prescoredTracks: dict[str, tuple[np.ndarray, np.ndarray]] = {}

        for chromIndex, chrom in enumerate(genomeCfg.chromosomes):
            logger.info("Reading chromosome track: %s", chrom)
            track = readChromosomeTrack(
                reader,
                normalization,
                chrom,
                genomeCfg.chromSizes,
                genomeCfg.blacklistRanges,
                scaleFactor=readScaleFactor,
                lowMemory=lowMemory,
                retainRawCounts=retainRawForPeaks,
            )
            if track is None:
                logger.warning("Skipping chromosome %s: no data found", chrom)
                continue

            chromIntervals = np.asarray(track["intervals"], dtype=np.int64)
            normMat = np.asarray(track["normMatrix"])
            blacklistMask = np.asarray(track["blacklistMask"], dtype=bool)
            intervalBP = int(track["binSizeBP"])
            startBP = int(track["startBP"])
            endBP = int(track["endBP"])
            logger.info("Chromosome %s matrix: %s", chrom, normMat.shape)

            if normMat.ndim != 2 or normMat.shape[0] != len(inputCfg.samples):
                raise ValueError(f"{chrom} matrix rows must match input tracks")
            if normMat.shape[1] != chromIntervals.size:
                raise ValueError(f"{chrom} matrix and coordinates do not align")
            if intervalBP <= 0:
                raise ValueError(f"{chrom} bin width must be positive")

            if inputCfg.trackRole == "prescored":
                if np.any(np.isinf(normMat)):
                    raise ValueError(f"{chrom} BEDGRAPH matrix contains infinite values")
                if normMat.shape[0] > 1:
                    logger.warning(
                        "Multiple BEDGRAPH tracks for %s; region scores use column median while length-scale estimation retains all rows",
                        chrom,
                    )
                chromScores = np.asarray(
                    score_central_tendency_chrom(
                        normMat,
                        method="quantile",
                        quantile=0.50,
                        power=1.0,
                    ),
                    dtype=np.float64,
                )
                if not np.all(np.isfinite(chromScores)):
                    raise ValueError(
                        f"{chrom} has loci with no finite BEDGRAPH score"
                    )
                scoreDetails: dict[str, Any] = {
                    "mean": chromScores.astype(np.float64, copy=False),
                }
                if peakCfg.lengthScaleBP is None:
                    prescoredTracks[chrom] = (normMat, blacklistMask)
                prepMeta = {
                    "signalPreparation": "asProvided",
                    "scoringMethod": (
                        "direct" if normMat.shape[0] == 1 else "directMedian"
                    ),
                }
                mappableMask = ~blacklistMask
            else:
                if not np.all(np.isfinite(normMat)):
                    raise ValueError(f"{chrom} count matrix contains non-finite values")
                # pass linear non-negative normMatrix because score_loci_wls applies log2(1 + x)
                linearMat = np.maximum(normMat, 0.0)
                longZeroMask = _long_all_zero_mask(
                    linearMat,
                    max(1, 50_000 // intervalBP),
                )
                mappableMask = (~blacklistMask) & (~longZeroMask)
                chromScores, scoreDetails = score_loci_wls(
                    linearMat,
                    interval_bp=intervalBP,
                    lower_bound_z=peakCfg.scoreLowerBoundZ,
                    prior_df=peakCfg.scorePriorDF,
                    min_effect=peakCfg.scoreMinEffect,
                    valid_mask=mappableMask,
                    return_details=True,
                )
                if not np.all(np.isfinite(chromScores)):
                    raise ValueError(f"{chrom} scores contain non-finite values")
                scoreDetails.pop("centered_matrix", None)
                prepMeta = {
                    "signalPreparation": "log2p1SavgolOrder0",
                    "scoringMethod": "GLS",
                    "centeringMethod": scoreDetails["centeringMethod"],
                    "centeringWindowBP": int(scoreDetails["centeringWindowBP"]),
                    "centeringWindowBins": int(scoreDetails["centeringWindowBins"]),
                }

            coveredRanges[chrom] = (startBP, endBP)
            effectiveGamma = float(peakCfg.gamma) * (
                100.0 / float(max(int(intervalBP), 1))
            )
            cacheEntry: dict[str, Any] = {
                "intervals": chromIntervals,
                "scores": chromScores,
                "zScores": scoreDetails.get("z_scores"),
                "blacklistMask": blacklistMask,
                "mappableMask": mappableMask,
                "configuredGamma": float(peakCfg.gamma),
                "gammaMode": str(peakCfg.gammaMode),
                "gamma": effectiveGamma,
                "intervalBP": int(intervalBP),
                "endBP": int(endBP),
                "numLoci": int(chromScores.shape[0]),
                "sampleMultipliers": np.asarray(
                    track["sampleMultipliers"], dtype=np.float64
                ),
                **prepMeta,
            }

            if retainSummitMean:
                effectMeanVec = np.asarray(
                    scoreDetails.get("mean", chromScores),
                    dtype=np.float32,
                )
                if lowMemory and prefixSpoolDir is not None:
                    meanPath = os.path.join(
                        prefixSpoolDir, f"effect_mean_{chromIndex}.npy"
                    )
                    np.save(meanPath, effectMeanVec, allow_pickle=False)
                    cacheEntry["effectMeanSpoolPath"] = meanPath
                else:
                    cacheEntry["effectMean"] = effectMeanVec

            if retainRawForPeaks and track["rawMatrix"] is not None:
                prefixMat = posthoc_scores.buildPrefixSum(track["rawMatrix"])
                if lowMemory and prefixSpoolDir is not None:
                    prefixPath = os.path.join(
                        prefixSpoolDir, f"prefix_{chromIndex}.npy"
                    )
                    np.save(prefixPath, prefixMat, allow_pickle=False)
                    cacheEntry["rawPrefixSpoolPath"] = prefixPath
                else:
                    cacheEntry["prefixMat"] = prefixMat

            chrom_cache[chrom] = cacheEntry
            scoreLabel = (
                "direct input scores"
                if inputCfg.trackRole == "prescored"
                else "WLS scores"
            )
            logger.info(
                "%s %s:%s", chrom, scoreLabel, cscores_quantiles(chromScores)
            )

        if len(chrom_cache) == 0:
            raise ValueError("No chromosome matrices were available for inference")

        intervalBPs = {int(data["intervalBP"]) for data in chrom_cache.values()}
        if len(intervalBPs) != 1:
            raise ValueError(
                "Length-scale estimation requires one bin width across chromosomes"
            )
        scaleStepBP = int(next(iter(intervalBPs)))

        if inputCfg.trackRole == "prescored":
            lengthScaleMeta = estimateLengthScaleFromTracks(
                prescoredTracks,
                binSizeBP=scaleStepBP,
                sampleIDs=tuple(reader.sampleIDs),
                config=config,
            )
            prescoredTracks.clear()
        else:
            lengthScaleMeta = estimateLengthScale(
                reader,
                config,
                genomeCfg.chromSizes,
                genomeCfg.blacklistRanges,
                chromosomes=list(chrom_cache.keys()),
                coveredRanges=coveredRanges,
            )

    logger.info(
        "Length scale (%s, status=%s): scaleBP=%.1f, CI=(%s, %s), workingSpanBP=%.1f (%d bins)",
        lengthScaleMeta["method"],
        lengthScaleMeta["status"],
        float(lengthScaleMeta["scaleBP"]),
        (
            f"{lengthScaleMeta['CILowerBP']:.1f}"
            if lengthScaleMeta["CILowerBP"] is not None
            else "None"
        ),
        (
            f"{lengthScaleMeta['CIUpperBP']:.1f}"
            if lengthScaleMeta["CIUpperBP"] is not None
            else "None"
        ),
        float(lengthScaleMeta["workingSpanBP"]),
        int(lengthScaleMeta["workingSpanIntervals"]),
    )

    workingSpan = int(lengthScaleMeta["workingSpanIntervals"])
    if workingSpan <= 0:
        raise ValueError("Length-scale working span must be positive")

    numNullBlocks = int(peakCfg.numNullBlocks)
    blockCount = sum(
        len(_make_null_blocks(data["scores"].shape[0], numNullBlocks))
        for data in chrom_cache.values()
    )
    blockSeedSeqs = np.random.SeedSequence(int(peakCfg.budgetBootstrapSeed)).spawn(
        blockCount
    )
    blockSeeds = iter(
        int(seq.generate_state(1, dtype=np.uint64)[0]) for seq in blockSeedSeqs
    )

    useGaussFdr = (
        peakCfg.thresholdMode == "gauss_fdr"
        and peakCfg.budget is None
        and peakCfg.selectionPenalty is None
    )
    pooledNullCenter: float | None = None
    pooledNullScale: float | None = None
    pooledNullMeta: dict[str, Any] | None = None
    needPooledNull = (not useGaussFdr) or (peakCfg.gammaMode == "auto")
    if needPooledNull:
        # pool mappable scores genome-wide so sparse chromosomes share one empirical null
        pooledScoresVec = _poolMappableScores(
            chrom_cache,
            scoreKey="scores",
            maxLoci=500_000,
        )
        pooledNullCenter, pooledNullScale, pooledNullMeta = (
            estimateGaussianEmpiricalNull(
                pooledScoresVec,
                maxFitLoci=None,
            )
        )
        logger.info(
            "Pooled Gaussian empirical null (%s): %s",
            "budget" if not useGaussFdr else "auto_gamma",
            pooledNullMeta,
        )
    if peakCfg.gammaMode == "auto":
        # scale DP transition penalty by empirical null SD so gamma is dimensionless across assays
        gammaNullScale = (
            float(pooledNullScale)
            if pooledNullScale is not None
            and np.isfinite(pooledNullScale)
            and pooledNullScale > 0.0
            else 1.0
        )
        for data in chrom_cache.values():
            intervalBP = int(data["intervalBP"])
            data["gamma"] = (
                float(peakCfg.gamma)
                * (100.0 / float(max(intervalBP, 1)))
                * gammaNullScale
            )
            data["gammaNullScale"] = gammaNullScale
        sampleData = next(iter(chrom_cache.values()))
        logger.info(
            "Auto gamma scaling: gamma=%.4f, sig0=%.4f, intervalBP=%d -> effectiveGamma=%.4f",
            float(peakCfg.gamma),
            gammaNullScale,
            int(sampleData["intervalBP"]),
            float(sampleData["gamma"]),
        )
    # estimate budgets on mappable loci before any -1e6 DP floor
    for chrom, data in chrom_cache.items():
        chromScores = data["scores"]
        chromMappableMask = data.get("mappableMask")
        intervalBP = int(data["intervalBP"])
        if useGaussFdr:
            nLoci = int(chromScores.shape[0])
            nValid = (
                int(np.count_nonzero(chromMappableMask))
                if chromMappableMask is not None
                else nLoci
            )
            validFrac = float(nValid / nLoci) if nLoci > 0 else 1.0
            stubBlock = _budget_block_record(
                0,
                0,
                nLoci,
                np.asarray(data["intervals"], dtype=np.int64),
                intervalBP,
                {
                    "budgetFraction": 0.0,
                    "validFraction": validFrac,
                    "effectiveCount": 0.0,
                    "effectiveTotalCount": float(max(nValid, 1)),
                    "numLoci": nLoci,
                    "numValidLoci": nValid,
                },
            )
            data.update(
                {
                    "budgetMetadata": {
                        "budgetFraction": 0.0,
                        "effectiveCount": 0.0,
                        "effectiveTotalCount": float(max(nValid, 1)),
                        "requestedBudgetBlockCount": 1,
                        "budgetBlocks": [stubBlock],
                    },
                    "lengthScale": lengthScaleMeta,
                }
            )
            continue
        budgetBlocks: list[dict[str, Any]] = []
        blockSlices = _make_null_blocks(chromScores.shape[0], numNullBlocks)
        chromIntervals = np.asarray(data["intervals"], dtype=np.int64)
        for blockID, (startIdx, stopIdx) in enumerate(blockSlices):
            blockScores = chromScores[startIdx:stopIdx]
            blockValidMask = (
                chromMappableMask[startIdx:stopIdx]
                if chromMappableMask is not None
                else None
            )
            _, blockMeta = estimateStationaryBootstrapBudget(
                blockScores,
                workingSpan,
                stepBP=intervalBP,
                thresholdZ=float(peakCfg.budgetThresholdZ),
                numBootstrap=int(peakCfg.budgetBootstrapDraws),
                randomSeed=next(blockSeeds),
                useLocalBootstrapRadius=bool(peakCfg.localBootstrapRadius),
                validMask=blockValidMask,
                minThreshold=0.0,
                nullCenter=pooledNullCenter,
                nullScale=pooledNullScale,
                returnDetails=True,
            )
            budgetBlocks.append(
                _budget_block_record(
                    blockID,
                    startIdx,
                    stopIdx,
                    chromIntervals,
                    intervalBP,
                    blockMeta,
                )
            )
        if len(budgetBlocks) > 1:
            # share chromosome median tau so empty low-tau blocks do not outweigh signal blocks
            blockTaus = [
                float(block["autocorrelationTime"])
                for block in budgetBlocks
                if np.isfinite(float(block.get("autocorrelationTime", 1.0)))
                and float(block.get("autocorrelationTime", 1.0)) > 0.0
            ]
            chromMedianTau = max(
                float(np.median(blockTaus)) if len(blockTaus) > 0 else 1.0,
                1.0,
            )
            for block in budgetBlocks:
                block["blockAutocorrelationTime"] = float(
                    block.get("autocorrelationTime", chromMedianTau)
                )
                block["autocorrelationTime"] = chromMedianTau
                validLoci = float(block.get("numValidLoci", block["numLoci"]))
                sharedTotal = float(max(validLoci / chromMedianTau, 1.0))
                block["effectiveTotalCount"] = sharedTotal
                block["effectiveCount"] = float(
                    block["budgetFraction"] * sharedTotal
                )
        effTotal = float(
            sum(float(block["effectiveTotalCount"]) for block in budgetBlocks)
        )
        effCount = float(
            sum(float(block["effectiveCount"]) for block in budgetBlocks)
        )
        budgetMeta = {
            "budgetFraction": effCount / effTotal,
            "effectiveCount": effCount,
            "effectiveTotalCount": effTotal,
            "requestedBudgetBlockCount": int(numNullBlocks),
            "pooledNull": pooledNullMeta,
            "budgetBlocks": budgetBlocks,
        }
        logger.info("%s stationary budget estimate: %s", chrom, budgetMeta)
        data.update(
            {
                "budgetMetadata": budgetMeta,
                "lengthScale": lengthScaleMeta,
            }
        )

    return chrom_cache, normMeta


def _poolMappableScores(
    chromCache: Mapping[str, Mapping[str, Any]],
    scoreKey: str = "scores",
    *,
    maxLoci: int = 500_000,
) -> np.ndarray:
    """Pool mappable chromosome scores with uniform striding up to `maxLoci`."""
    totalMappable = 0
    totalAll = 0
    for chromData in chromCache.values():
        arrVec = chromData[scoreKey]
        totalAll += int(arrVec.size)
        mMask = chromData.get("mappableMask")
        totalMappable += (
            int(np.count_nonzero(mMask)) if mMask is not None else int(arrVec.size)
        )
    useMappable = totalMappable >= 64
    targetCount = totalMappable if useMappable else totalAll
    stride = max(1, targetCount // max(int(maxLoci), 1024))
    pooledPieces: list[np.ndarray] = []
    for chromData in chromCache.values():
        arrVec = np.asarray(chromData[scoreKey], dtype=np.float64)
        mMask = chromData.get("mappableMask")
        selectedVec = (
            arrVec[np.asarray(mMask, dtype=bool)]
            if useMappable and mMask is not None
            else arrVec
        )
        if selectedVec.size > 0:
            pooledPieces.append(selectedVec[::stride])
    if not pooledPieces:
        return np.empty(0, dtype=np.float64)
    return np.ascontiguousarray(np.concatenate(pooledPieces), dtype=np.float64)


def _extractPeakConfig(configOrPeak: RoccoConfig | PeakConfig | Mapping[str, Any]) -> Mapping[str, Any]:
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
        "thresholdMode": cfg.thresholdMode,
        "fdrAlpha": cfg.fdrAlpha,
        "scaleChromBudgets": cfg.scaleChromBudgets,
        "budgetPosteriorQuantile": cfg.budgetPosteriorQuantile,
        "gamma": cfg.gamma,
        "gammaMode": cfg.gammaMode,
        "selectionPenalty": cfg.selectionPenalty,
        "scoreLowerBoundZ": cfg.scoreLowerBoundZ,
        "broadScoreLowerBoundZ": cfg.broadScoreLowerBoundZ,
        "broadMaxGapBP": cfg.broadMaxGapBP,
        "broadMinPeakBP": cfg.broadMinPeakBP,
    }


def _resolve_budgets(
    chrom_cache: dict[str, dict[str, Any]],
    peak_config: RoccoConfig | PeakConfig | Mapping[str, Any],
) -> tuple[dict[str, dict[str, Any]], dict[str, Any]]:
    cfg = _extractPeakConfig(peak_config)
    manual_selection_penalty = cfg.get("selectionPenalty") is not None
    if (
        cfg.get("thresholdMode") == "gauss_fdr"
        and not manual_selection_penalty
        and cfg.get("budget") is None
    ):
        # pool mappable z-scores (or direct scores for prescored inputs) for one genome-wide FDR bar
        hasZScores = all(
            chrom_data.get("zScores") is not None for chrom_data in chrom_cache.values()
        )
        scoreKey = "zScores" if hasZScores else "scores"
        pooledZVec = _poolMappableScores(
            chrom_cache,
            scoreKey=scoreKey,
            maxLoci=500_000,
        )
        scoreLowerZ = float(cfg.get("scoreLowerBoundZ", 0.5)) if hasZScores else 0.0
        minThreshZ = float(cfg.get("broadScoreLowerBoundZ", 0.25)) if hasZScores else 0.0
        tauZ, fdrMeta = estimateGaussianEmpiricalNullFdrThreshold(
            pooledZVec,
            fdrAlpha=float(cfg.get("fdrAlpha", 0.05)),
            minThresholdZ=minThreshZ,
        )
        resolvedPen = float(tauZ - scoreLowerZ)
        chrom_budgets: dict[str, dict[str, Any]] = {}
        for chrom, chrom_data in chrom_cache.items():
            arr = np.asarray(chrom_data[scoreKey], dtype=np.float64)
            mMask = chrom_data.get("mappableMask")
            arrMap = arr[np.asarray(mMask, dtype=bool)] if mMask is not None else arr
            tailFrac = float(np.mean(arrMap > tauZ)) if arrMap.size > 0 else 0.0
            validFrac = float(arrMap.size / arr.size) if arr.size > 0 else 1.0
            budget_metadata = dict(chrom_data["budgetMetadata"])
            for block in budget_metadata["budgetBlocks"]:
                block["posteriorMappableBudgetFraction"] = tailFrac
                block["posteriorBudgetFraction"] = tailFrac * validFrac
            budget_metadata["posteriorBudgetFraction"] = tailFrac * validFrac
            budget_metadata["resolvedSelectionPenalty"] = resolvedPen
            budget_metadata["resolvedThresholdZ"] = float(tauZ)
            chrom_budgets[chrom] = budget_metadata
        resolution_metadata = {
            **fdrMeta,
            "resolvedSelectionPenalty": resolvedPen,
            "manualSelectionPenalty": False,
        }
        logger.info("Gaussian empirical-null FDR threshold: %s", resolution_metadata)
        return chrom_budgets, resolution_metadata
    allBlocks = [
        block
        for chrom_data in chrom_cache.values()
        for block in chrom_data["budgetMetadata"]["budgetBlocks"]
    ]
    useSharedTau = len(allBlocks) > 1 and all(
        "autocorrelationTime" in block
        and "numValidLoci" in block
        and "budgetFraction" in block
        for block in allBlocks
    )
    pooledMedianTau = 1.0
    if useSharedTau:
        # pool across chromosomes with shared median tau to prevent empty chroms dominating EB prior
        tauValues = [
            float(block["autocorrelationTime"])
            for block in allBlocks
            if np.isfinite(float(block["autocorrelationTime"]))
            and float(block["autocorrelationTime"]) > 0.0
        ]
        if len(tauValues) > 0:
            pooledMedianTau = max(float(np.median(tauValues)), 1.0)
        else:
            useSharedTau = False

    budget_unit_counts: dict[str, float] = {}
    budget_unit_totals: dict[str, float] = {}
    for chrom, chrom_data in chrom_cache.items():
        for block in chrom_data["budgetMetadata"]["budgetBlocks"]:
            unit_key = f"{chrom}:{int(block['blockID'])}"
            if useSharedTau:
                sharedTotal = float(
                    max(float(block["numValidLoci"]) / pooledMedianTau, 1.0)
                )
                budget_unit_totals[unit_key] = sharedTotal
                budget_unit_counts[unit_key] = float(
                    float(block["budgetFraction"]) * sharedTotal
                )
            else:
                budget_unit_counts[unit_key] = float(block["effectiveCount"])
                budget_unit_totals[unit_key] = float(block["effectiveTotalCount"])

    unit_budgets, resolution_metadata = estimate_empirical_bayes_budgets(
        budget_unit_counts,
        budget_unit_totals,
        posterior_quantile=float(cfg["budgetPosteriorQuantile"]),
    )
    manual_selection_penalty = cfg.get("selectionPenalty") is not None
    if (
        not manual_selection_penalty
        and cfg.get("budget") is not None
        and len(unit_budgets) > 0
    ):
        # rescale posterior quantiles directly so explicit budget matches the weighted posterior mean
        unitKeys = list(unit_budgets)
        unitWeightVec = np.asarray(
            [float(budget_unit_totals[unitKey]) for unitKey in unitKeys],
            dtype=np.float64,
        )
        weightArg = unitWeightVec if float(np.sum(unitWeightVec)) > 0.0 else None
        weightedPost = float(
            np.average(
                [float(unit_budgets[unitKey]) for unitKey in unitKeys],
                weights=weightArg,
            )
        )
        rescale = float(cfg["budget"]) / max(weightedPost, 1.0e-9)
    else:
        rescale = 1.0
    scale_chrom = float(cfg.get("scaleChromBudgets", 1.0))
    unit_budgets = {
        unit_key: min(max(unit_budgets[unit_key] * rescale * scale_chrom, 0.001), 0.25)
        for unit_key in unit_budgets
    }
    chrom_budgets: dict[str, dict[str, Any]] = {}
    for chrom, chrom_data in chrom_cache.items():
        budget_metadata = chrom_data["budgetMetadata"]
        blocks = budget_metadata["budgetBlocks"]
        for block in blocks:
            unit_key = f"{chrom}:{int(block['blockID'])}"
            postMappable = float(unit_budgets[unit_key])
            validFrac = float(block.get("validFraction", 1.0))
            block["posteriorMappableBudgetFraction"] = postMappable
            block["posteriorBudgetFraction"] = postMappable * validFrac
        budget_metadata["posteriorBudgetFraction"] = float(
            np.average(
                [block["posteriorBudgetFraction"] for block in blocks],
                weights=[block["numLoci"] for block in blocks],
            )
        )
        chrom_budgets[chrom] = budget_metadata
    resolution_metadata = dict(resolution_metadata)
    resolution_metadata["manualSelectionPenalty"] = bool(manual_selection_penalty)
    resolution_metadata["budgetRescale"] = float(rescale)
    resolution_metadata["pooledBudgetBlockCount"] = int(len(budget_unit_counts))
    logger.info("Empirical-Bayes budget prior: %s", resolution_metadata)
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
        chrom_gamma = chrom_data["gamma"]
        logger.info(
            "%s: budget=%s gamma=%s",
            chrom_,
            round(_budget_value(chrom_budget), 6),
            round(chrom_gamma, 6),
        )

    effectiveSelectionPenalty = peakCfg.selectionPenalty
    if effectiveSelectionPenalty is None and len(chrom_budgets) > 0:
        firstBudget = next(iter(chrom_budgets.values()))
        if "resolvedSelectionPenalty" in firstBudget:
            effectiveSelectionPenalty = float(firstBudget["resolvedSelectionPenalty"])

    global _CHROM_SOLVE_PROCESS_STATE
    _CHROM_SOLVE_PROCESS_STATE = {
        "chrom_cache": chrom_cache,
        "chrom_budgets": chrom_budgets,
        "selection_penalty": effectiveSelectionPenalty,
        "min_length_bp": peakCfg.minLengthBP,
        "run_id": run_id,
        "output_dir": output_dir,
    }
    try:
        solve_results = [_solve_cached_chromosome(chrom_) for chrom_ in chrom_cache]
    finally:
        _CHROM_SOLVE_PROCESS_STATE = None

    for chrom_, chrom_obj, chrom_meta, chrom_solution, chrom_outfile in solve_results:
        chrom_cache[chrom_]["solution"] = np.asarray(chrom_solution, dtype=np.uint8)
        chrom_cache[chrom_]["solveMetadata"] = {
            "peakMode": peakCfg.peakMode,
            "scoreLowerBoundZ": float(peakCfg.scoreLowerBoundZ),
            "broadScoreLowerBoundZ": float(peakCfg.broadScoreLowerBoundZ),
            "minimumPeakScore": float(peakCfg.minPeakScore),
            "configuredGamma": float(
                chrom_cache[chrom_].get("configuredGamma", chrom_cache[chrom_]["gamma"])
            ),
            "gamma": float(chrom_cache[chrom_]["gamma"]),
            "budgetMode": str(chrom_meta["budget_mode"]),
            "softBudgetPenalty": float(chrom_meta["soft_budget_penalty"]),
            "posteriorBudgetFraction": _budget_value(chrom_budgets[chrom_]),
            "selectedCount": int(chrom_meta["selected_count"]),
            "selectedFraction": float(chrom_meta["selected_fraction"]),
            "selectionPenalty": float(chrom_meta["selection_penalty"]),
        }
        if "budget_block_count" in chrom_meta:
            for block, block_penalty in zip(
                chrom_budgets[chrom_]["budgetBlocks"],
                chrom_meta["budget_block_penalties"],
            ):
                block["selectionPenalty"] = float(block_penalty)
        logger.info(
            "%s solve: selected=%s (%.6f), selection_penalty=%.6f, objective=%.4f",
            chrom_,
            chrom_meta["selected_count"],
            chrom_meta["selected_fraction"],
            chrom_meta["selection_penalty"],
            chrom_obj,
        )
        tmp_chrom_bed_files.append(chrom_outfile)
    return tmp_chrom_bed_files


def _peak_sidecar_root(final_output: str) -> str:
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
        if len(strong_runs) == 0:
            continue
        z_scores = chrom_data.get("zScores")
        if z_scores is None:
            raise ValueError("Broad peak mode requires stored z-scores")
        weak_scores = np.asarray(z_scores, dtype=np.float64) - float(
            cfg["broadScoreLowerBoundZ"]
        )
        # apply -1e6 floor on unmappable bins before broad DP
        mappable_mask = chrom_data.get("mappableMask")
        if mappable_mask is not None:
            floor_mask = ~np.asarray(mappable_mask, dtype=bool)
        else:
            blacklist_mask = chrom_data.get("blacklistMask")
            floor_mask = (
                np.asarray(blacklist_mask, dtype=bool)
                if blacklist_mask is not None
                else None
            )
        if floor_mask is not None and np.any(floor_mask):
            weak_scores = weak_scores.copy()
            weak_scores[floor_mask] = -1.0e6

        strongPen = float(
            chrom_data.get("solveMetadata", {}).get("selectionPenalty", 0.0)
        )
        if cfg.get("thresholdMode") == "gauss_fdr" and "resolvedThresholdZ" in chrom_budgets.get(chrom_, {}):
            # place broad threshold halfway between broadScoreLowerBoundZ and strong GaussFDR tauZ
            tauStrongZ = float(chrom_budgets[chrom_]["resolvedThresholdZ"])
            weakPenalty = 0.5 * max(tauStrongZ - float(cfg["broadScoreLowerBoundZ"]), 0.0)
        else:
            weakPenalty = 0.5 * max(strongPen, 0.0)
        weak_solution, _, weak_meta = solve_chrom_exact(
            weak_scores,
            budget=None,
            gamma=float(chrom_data["gamma"]),
            selection_penalty=weakPenalty,
            return_details=True,
        )
        chrom_data["broadSolution"] = weak_solution.astype(np.uint8, copy=False)
        chrom_data["broadSolveMetadata"] = {
            "budgetMode": str(weak_meta["budget_mode"]),
            "softBudgetPenalty": float(weak_meta["soft_budget_penalty"]),
            "selectionPenalty": float(weak_meta.get("selection_penalty", weakPenalty)),
            "selectedCount": int(weak_meta["selected_count"]),
            "posteriorBudgetFraction": _budget_value(chrom_budgets[chrom_]),
        }
        weak_runs = _solution_runs(
            weak_solution,
            chrom_data["intervals"],
            chrom_end_bp=chrom_end_bp,
            step_bp=chrom_step_bp,
        )
        if len(weak_runs) == 0:
            continue

        strong_starts = np.asarray([run[2] for run in strong_runs], dtype=np.int64)
        strong_ends = np.asarray([run[3] for run in strong_runs], dtype=np.int64)
        prefix_strong_ends = np.maximum.accumulate(strong_ends)
        candidate_runs = []
        for run in weak_runs:
            _, _, run_start, run_end = run
            strong_idx = int(np.searchsorted(strong_starts, run_end, side="left") - 1)
            if strong_idx >= 0 and int(prefix_strong_ends[strong_idx]) > int(run_start):
                candidate_runs.append(run)
        if len(candidate_runs) == 0:
            continue

        interval_bp = int(max(1, chrom_data["intervalBP"]))
        if cfg.get("broadMaxGapBP") is None:
            lengthScale = chrom_data.get("lengthScale", {})
            rawScaleBP = lengthScale.get("scaleBP")
            estBp = int(round(float(rawScaleBP if rawScaleBP is not None else 3000.0)))
            max_gap_bp = int(np.clip(estBp, interval_bp, 5000))
        else:
            max_gap_bp = int(cfg["broadMaxGapBP"])
        merged: list[list[int]] = []
        for run_start_idx, run_stop_idx, run_start, run_end in candidate_runs:
            shouldMerge = False
            if len(merged) > 0 and int(run_start) - int(merged[-1][1]) <= max_gap_bp:
                prevStopIdx = int(merged[-1][2])
                if int(run_start_idx) <= prevStopIdx:
                    shouldMerge = True
                else:
                    # merge across gap only when intervening weak scores remain non-negative
                    gapSliceVec = weak_scores[prevStopIdx : int(run_start_idx)]
                    shouldMerge = (
                        gapSliceVec.size == 0 or float(np.mean(gapSliceVec)) >= 0.0
                    )
            if shouldMerge:
                merged[-1][1] = max(int(merged[-1][1]), int(run_end))
                merged[-1][2] = max(int(merged[-1][2]), int(run_stop_idx))
            else:
                merged.append([int(run_start), int(run_end), int(run_stop_idx)])

        broad_min_bp = int(cfg["broadMinPeakBP"])
        for parent_start, parent_end, _ in merged:
            if int(parent_end) - int(parent_start) < broad_min_bp:
                continue
            blocks = []
            for _, _, strong_start, strong_end in strong_runs:
                block_start = int(max(strong_start, parent_start))
                block_end = int(min(strong_end, parent_end))
                if block_end > block_start:
                    blocks.append((block_start, block_end))
            if len(blocks) == 0:
                continue
            key = (chrom_, int(parent_start), int(parent_end))
            records.append(key)
            block_map[key] = blocks
    return records, block_map


def _write_gapped_peak_file(
    scored_parent_file: str,
    output_file: str,
    block_map: dict[tuple[str, int, int], list[tuple[int, int]]],
    min_peak_score: float,
) -> int:
    written = 0
    with open(scored_parent_file, "r", encoding="utf-8") as src, open(
        output_file,
        "w",
        encoding="utf-8",
    ) as dst:
        for line_num, line in enumerate(src, start=1):
            line_ = line.strip()
            if line_ == "":
                continue
            fields = line_.split("\t")
            if len(fields) < 9:
                raise ValueError(
                    f"Scored broad row {line_num} in {scored_parent_file} has fewer than 9 columns."
                )
            chrom = str(fields[0])
            start = int(fields[1])
            end = int(fields[2])
            signal_value = float(fields[6])
            if signal_value < float(min_peak_score):
                continue
            blocks = block_map[(chrom, start, end)]
            block_sizes = ",".join(
                str(int(block_end) - int(block_start))
                for block_start, block_end in blocks
            )
            block_starts = ",".join(
                str(int(block_start) - start) for block_start, _ in blocks
            )
            thick_start = int(blocks[0][0])
            thick_end = int(blocks[-1][1])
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
                        str(len(blocks)),
                        block_sizes,
                        block_starts,
                        str(fields[6]),
                        str(fields[7]),
                        str(fields[8]),
                    ]
                )
                + "\n"
            )
            written += 1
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
        "countsFile": None,
        "broadCountsFile": None,
    }
    peakCfg = config.peakParams
    peak_mode = peakCfg.peakMode
    if peak_mode is None:
        return outputs
    if config.inputParams.trackRole != "counts":
        raise ValueError(
            "Peak sidecars require count inputs (BAM, FRAGMENTS, H5AD), not BEDGRAPH"
        )

    sidecar_root = (
        config.outputParams.peakSidecarPrefix
        if config.outputParams.peakSidecarPrefix is not None
        else _peak_sidecar_root(final_output)
    )
    Path(sidecar_root).parent.mkdir(parents=True, exist_ok=True)

    sampleIDs = [sample.name for sample in config.inputParams.samples]
    firstTrack = next(iter(chrom_cache.values()))
    sampleMultipliers = np.asarray(firstTrack["sampleMultipliers"], dtype=np.float64)

    if peak_mode in {"narrow", "both"}:
        summitOffsets = _compute_narrowpeak_summit_offsets(final_output, chrom_cache)
        narrowpeak_filepath = f"{sidecar_root}.narrowPeak"
        counts_filepath = f"{sidecar_root}.counts.tsv"
        posthoc_scores.score_peaks_from_tracks(
            final_output,
            chrom_cache,
            sampleIDs,
            sampleMultipliers,
            outputFile=narrowpeak_filepath,
            countMatrixFile=counts_filepath,
            summitOffsets=summitOffsets,
            excludeForNorm=config.genomeParams.excludeForNorm,
            ecdfSamples=int(peakCfg.ecdfSamples),
            seed=int(peakCfg.ecdfSeed),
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
        outputs["countsFile"] = counts_filepath

    if peak_mode in {"broad", "both"}:
        broad_records, block_map = _build_broad_parent_records(
            chrom_cache,
            chrom_budgets,
            peakCfg,
        )
        gappedpeak_filepath = f"{sidecar_root}.gappedPeak"
        broad_counts_filepath = f"{sidecar_root}.broad.counts.tsv"
        if len(broad_records) == 0:
            open(gappedpeak_filepath, "w", encoding="utf-8").close()
            logger.info("Final gappedPeak output: %s (0 peaks)", gappedpeak_filepath)
            outputs["gappedPeakFile"] = gappedpeak_filepath
            return outputs

        scored_parent_file = None
        try:
            fd, scored_parent_file = tempfile.mkstemp(
                prefix="rocco_broad_scored_",
                suffix=".narrowPeak",
            )
            os.close(fd)
            posthoc_scores.score_peaks_from_tracks(
                broad_records,
                chrom_cache,
                sampleIDs,
                sampleMultipliers,
                outputFile=scored_parent_file,
                countMatrixFile=broad_counts_filepath,
                excludeForNorm=config.genomeParams.excludeForNorm,
                ecdfSamples=int(peakCfg.ecdfSamples),
                seed=int(peakCfg.ecdfSeed),
            )
            kept_count = _write_gapped_peak_file(
                scored_parent_file,
                gappedpeak_filepath,
                block_map,
                float(peakCfg.minPeakScore),
            )
            logger.info(
                "Final gappedPeak output: %s (%s peaks)",
                gappedpeak_filepath,
                kept_count,
            )
            outputs["gappedPeakFile"] = gappedpeak_filepath
            outputs["broadCountsFile"] = broad_counts_filepath
        finally:
            if scored_parent_file is not None and os.path.exists(scored_parent_file):
                try:
                    os.remove(scored_parent_file)
                except OSError as exc:
                    logger.info(
                        "Could not remove broad sidecar temp file %s: %s",
                        scored_parent_file,
                        exc,
                    )

    return outputs


def run_rocco(
    config: RoccoConfig | str | Path | Mapping[str, Any],
    overrides: Sequence[str] | None = None,
) -> dict[str, Any]:
    """Execute the full ROCCO consensus peak calling pipeline from a YAML config."""
    resolvedConfig = resolveConfig(config, overrides=overrides)
    run_id = str(int(uuid.uuid4().hex[:5], base=16))
    logger.info("ROCCO run ID: %s (%s)", run_id, resolvedConfig.experimentName)
    logger.info(
        "Inputs (%s): %s",
        resolvedConfig.inputParams.trackRole,
        [sample.path for sample in resolvedConfig.inputParams.samples],
    )
    logger.info("Chromosomes: %s", list(resolvedConfig.genomeParams.chromosomes))

    with tempfile.TemporaryDirectory(prefix="rocco_run_") as runTempDir:
        chrom_cache, normMeta = _build_chrom_cache(
            resolvedConfig,
            prefixSpoolDir=runTempDir,
        )
        chrom_budgets, _ = _resolve_budgets(chrom_cache, resolvedConfig)
        tmp_chrom_bed_files = _solve_cached_chromosomes(
            chrom_cache,
            chrom_budgets,
            resolvedConfig,
            run_id,
            output_dir=runTempDir,
        )
        logger.info("Combining chromosome solutions")
        final_output = combine_chrom_results(
            tmp_chrom_bed_files,
            resolvedConfig.outputParams.outputFile,
            name_features=False,
        )
        if os.path.exists(final_output):
            logger.info("Final BED output: %s", final_output)

        sidecarOutputs = _generate_peak_mode_outputs(
            resolvedConfig,
            final_output,
            chrom_cache,
            chrom_budgets,
        )

    lengthScaleMeta = next(iter(chrom_cache.values())).get("lengthScale")
    return {
        "outputFile": final_output,
        **sidecarOutputs,
        "chromosomes": list(chrom_cache.keys()),
        "normalization": normMeta,
        "lengthScale": lengthScaleMeta,
    }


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
    logging.basicConfig(
        level=level,
        format="%(asctime)s - %(name)s.%(funcName)s - %(levelname)s - %(message)s",
        force=True,
    )
    logging.getLogger("rocco").setLevel(level)
    logging.getLogger("ccounts").setLevel(level)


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
