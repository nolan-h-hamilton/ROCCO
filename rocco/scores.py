"""
ROCCO: Scores
==================================================================================

Compute peak statistics directly from cached GLS tracks or standalone count files.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
import logging
import math
from pathlib import Path
from typing import Any

import ccounts
import numpy as np
from scipy import stats

from ._checking import (
    check1dArray,
    check2dMatrix,
    checkBoolMask,
    checkChoice,
    checkExistingFile,
    checkInt,
    checkLibraryTotals,
)
from .config import _VALID_SOURCE_KINDS, _defaultSampleName, _detectSourceKind
from .constants import (
    _FALLBACK_WORKING_SPAN_BP,
    resolveBlacklistRanges,
    resolveEffectiveGenomeSizeBP,
    resolveGenomeSizes,
)
from .inference import estimateGaussianEmpiricalNull
from .readtracks import _scaleNormalization, openSourceSpecsReader, readChromosomeTrack


logger = logging.getLogger(__name__)


class EmpiricalNull:
    """Tiny helper for a finite-sample empirical null.

    We keep the implementation simple on purpose. The right-tail survival gets a
    plus-one correction so the largest observed statistic never receives a zero
    p-value just because we drew a finite number of background regions.
    """

    def __init__(self, values: np.ndarray):
        valuesVec = np.sort(
            check1dArray(values, "values", dtype=np.float64, allowEmpty=False)
        )
        self.values = valuesVec
        self.size = int(valuesVec.size)

    def survival(self, x: float | np.ndarray) -> float | np.ndarray:
        xArr = np.asarray(x, dtype=np.float64)
        idxArr = np.searchsorted(self.values, xArr, side="left")
        survArr = (self.size - idxArr + 1.0) / (self.size + 1.0)
        if xArr.ndim == 0:
            return float(survArr)
        return survArr


def _peak_signal_stat(
    vals: np.ndarray,
    length: int,
    row_scale: float = 1000.0,
    pc: float = 1.0,
    percentile: float = 75.0,
) -> float:
    """Use the same transformed statistic for signal and empirical-null scoring."""
    lengthBP = max(int(length), 1)
    valsVec = np.asarray(vals, dtype=np.float64)
    transformedVec = np.log2(
        np.maximum(
            valsVec * (float(row_scale) / float(lengthBP)) + float(pc),
            float(pc),
        )
    )
    return float(np.percentile(transformedVec, percentile))


def _assign_length_bins(
    lengths: np.ndarray,
    max_bins: int = 24,
    min_bin_width_bp: int = 100,
) -> tuple[np.ndarray, np.ndarray]:
    """Group peak lengths into log-spaced representative width bins for ECDF fitting."""
    lengthsVec = np.maximum(
        check1dArray(lengths, "lengths", dtype=np.int64, allowEmpty=False),
        1,
    )

    uniqLengthsVec = np.unique(lengthsVec)
    spanBP = int(uniqLengthsVec[-1] - uniqLengthsVec[0])
    widthLimitedMaxBins = 1
    if spanBP >= int(min_bin_width_bp):
        widthLimitedMaxBins = max(1, spanBP // int(min_bin_width_bp))
    effectiveMaxBins = max(1, min(int(max_bins), int(widthLimitedMaxBins)))
    if uniqLengthsVec.size <= effectiveMaxBins:
        return (
            lengthsVec.astype(np.int64, copy=False),
            uniqLengthsVec.astype(np.int64, copy=False),
        )

    logEdgesVec = np.linspace(
        np.log(float(uniqLengthsVec[0])),
        np.log(float(uniqLengthsVec[-1])),
        num=int(effectiveMaxBins) + 1,
    )
    binIdsVec = np.digitize(
        np.log(uniqLengthsVec.astype(np.float64)),
        logEdgesVec[1:-1],
        right=False,
    )

    lengthToBin: dict[int, int] = {}
    representatives: list[int] = []
    for binId in np.unique(binIdsVec):
        membersVec = uniqLengthsVec[binIdsVec == binId]
        rep = max(int(np.median(membersVec)), 1)
        representatives.append(rep)
        for length in membersVec:
            lengthToBin[int(length)] = rep

    binnedVec = np.asarray(
        [lengthToBin[int(length)] for length in lengthsVec],
        dtype=np.int64,
    )
    return binnedVec, np.asarray(sorted(set(representatives)), dtype=np.int64)


def buildPrefixSum(rawMat: np.ndarray) -> np.ndarray:
    """Compute float64 cumulative count prefix sums with a leading zero column."""
    # must be f64
    raw = check2dMatrix(rawMat, "rawMat", dtype=np.float64, allowEmpty=True)
    prefixMat = np.empty((raw.shape[0], raw.shape[1] + 1), dtype=np.float64)
    prefixMat[:, 0] = 0.0
    np.cumsum(raw, axis=1, out=prefixMat[:, 1:])
    return prefixMat


def _parsePeakRecords(
    peaks: str | Path | Sequence[tuple[Any, ...]],
    minColumns: int = 3,
) -> tuple[list[str], np.ndarray, np.ndarray, list[str]]:
    chroms: list[str] = []
    starts: list[int] = []
    ends: list[int] = []
    names: list[str] = []

    if isinstance(peaks, (str, Path)):
        peakPath = Path(peaks)
        with peakPath.open("r", encoding="utf-8") as handle:
            for lineNum, line in enumerate(handle, start=1):
                stripped = line.strip()
                if not stripped:
                    continue
                fields = stripped.split("\t")
                if len(fields) < int(max(3, minColumns)):
                    raise ValueError(
                        f"Peak file row {lineNum} has fewer than {max(3, minColumns)} columns"
                    )
                chrom = str(fields[0])
                start = int(fields[1])
                end = int(fields[2])
                name = (
                    str(fields[3])
                    if len(fields) >= 4 and fields[3].strip()
                    else f"{chrom}_{start}_{end}"
                )
                chroms.append(chrom)
                starts.append(start)
                ends.append(end)
                names.append(name)
    else:
        for idx, record in enumerate(peaks):
            if len(record) < 3:
                raise ValueError(f"Peak record {idx} has fewer than 3 fields")
            chrom = str(record[0])
            start = int(record[1])
            end = int(record[2])
            name = (
                str(record[3])
                if len(record) >= 4 and record[3] is not None and str(record[3]).strip()
                else f"{chrom}_{start}_{end}"
            )
            chroms.append(chrom)
            starts.append(start)
            ends.append(end)
            names.append(name)

    return (
        chroms,
        np.asarray(starts, dtype=np.int64),
        np.asarray(ends, dtype=np.int64),
        names,
    )


def _loadSummitOffsetsFile(summitOffsetsFile: str | Path) -> dict[str, int]:
    offsets: dict[str, int] = {}
    with Path(summitOffsetsFile).open("r", encoding="utf-8") as handle:
        for lineNum, line in enumerate(handle, start=1):
            stripped = line.strip()
            if not stripped:
                continue
            fields = stripped.split("\t")
            if len(fields) < 2:
                raise ValueError(
                    f"Summit offset row {lineNum} in {summitOffsetsFile} has fewer than 2 columns"
                )
            offsets[str(fields[0])] = int(fields[1])
    return offsets


def _formatCountValue(value: float) -> str:
    val = float(value)
    if abs(val - round(val)) < 1.0e-6:
        return str(int(round(val)))
    return f"{val:.4f}"


def _writeCountMatrixTSV(
    outputFile: str | Path,
    peakNames: Sequence[str],
    sampleIDs: Sequence[str],
    rawCountsMat: np.ndarray,
) -> str:
    outPath = Path(outputFile)
    header = "peak_name\t" + "\t".join(str(sid) for sid in sampleIDs)
    with outPath.open("w", encoding="utf-8") as handle:
        handle.write(header + "\n")
        for idx, peakName in enumerate(peakNames):
            vals = "\t".join(_formatCountValue(v) for v in rawCountsMat[idx])
            handle.write(f"{peakName}\t{vals}\n")
    return str(outPath)


def _resolveTrackPrefix(track: Mapping[str, Any]) -> np.ndarray:
    prefixMat = track.get("prefixMat")
    if prefixMat is not None:
        return np.asarray(prefixMat, dtype=np.float64)
    spoolPath = track.get("rawPrefixSpoolPath")
    if spoolPath is not None:
        return np.load(spoolPath, mmap_mode="r", allow_pickle=False)
    rawMat = track.get("rawMatrix")
    if rawMat is not None:
        return buildPrefixSum(rawMat)
    raise ValueError(
        "Chromosome track must contain `prefixMat`, `rawPrefixSpoolPath`, or `rawMatrix`"
    )


def _resolveTrackBinSize(track: Mapping[str, Any], intervalsVec: np.ndarray) -> int:
    if track.get("binSizeBP") is not None:
        return int(track["binSizeBP"])
    if track.get("intervalBP") is not None:
        return int(track["intervalBP"])
    if intervalsVec.size > 1:
        return int(intervalsVec[1] - intervalsVec[0])
    raise ValueError("Cannot infer binSizeBP for single-bin track without `binSizeBP`")


def _extractTrackMetadata(
    chromTracks: Mapping[str, Mapping[str, Any]],
) -> dict[str, dict[str, Any]]:
    resolved: dict[str, dict[str, Any]] = {}
    for chrom, track in chromTracks.items():
        intervalsVec = np.asarray(track["intervals"], dtype=np.int64)
        nBins = int(intervalsVec.size)
        if nBins == 0:
            continue
        step = _resolveTrackBinSize(track, intervalsVec)
        origin = int(intervalsVec[0])
        endBP = int(track.get("endBP", origin + nBins * step))
        prefixMat = _resolveTrackPrefix(track)
        if prefixMat.shape[1] != nBins + 1:
            raise ValueError(
                f"Prefix sum width ({prefixMat.shape[1]}) does not match nBins + 1 ({nBins + 1}) for {chrom}"
            )
        blMaskVec = checkBoolMask(
            track.get("blacklistMask"),
            expectedLen=nBins,
            name=f"blacklistMask[{chrom}]",
            allowNone=True,
        )
        mappableMaskVec = checkBoolMask(
            track.get("mappableMask"),
            expectedLen=nBins,
            name=f"mappableMask[{chrom}]",
            allowNone=True,
        )
        if mappableMaskVec is not None:
            validMaskVec = (
                mappableMaskVec & (~blMaskVec)
                if blMaskVec is not None
                else mappableMaskVec
            )
        elif blMaskVec is not None:
            validMaskVec = ~blMaskVec
        else:
            validMaskVec = np.ones(nBins, dtype=bool)
        # restrict null sampling to full-width bins when chromosome length is not a multiple of step
        hasPartialEnd = (endBP - origin) < (nBins * step)
        nFullBins = nBins - 1 if (hasPartialEnd and nBins > 1) else nBins

        # precompute sums for each gapless part of the chrom
        paddedVec = np.empty(nFullBins + 2, dtype=np.int8)
        paddedVec[0] = 0
        paddedVec[1 : nFullBins + 1] = validMaskVec[:nFullBins]
        paddedVec[nFullBins + 1] = 0
        edgesVec = np.diff(paddedVec)
        runStartsVec = np.flatnonzero(edgesVec == 1).astype(np.int64, copy=False)
        runEndsVec = np.flatnonzero(edgesVec == -1).astype(np.int64, copy=False)

        budgetMeta = track.get("budgetMetadata")
        budgetDegenerate = (
            isinstance(budgetMeta, Mapping)
            and "budgetFraction" in budgetMeta
            and float(budgetMeta["budgetFraction"]) <= 0.0
        )
        hasUnmaskedMass = bool(
            runStartsVec.size > 0
            and np.any(
                (
                    np.asarray(prefixMat[:, runEndsVec], dtype=np.float64)
                    - np.asarray(prefixMat[:, runStartsVec], dtype=np.float64)
                )
                > 0.0
            )
        )
        isDegenerate = bool(budgetDegenerate or not hasUnmaskedMass)

        resolved[str(chrom)] = {
            "origin": origin,
            "endBP": endBP,
            "step": step,
            "nBins": nBins,
            "nFullBins": nFullBins,
            "prefixMat": prefixMat,
            "runStartsVec": runStartsVec,
            "runEndsVec": runEndsVec,
            "isDegenerate": isDegenerate,
        }
    return resolved


def _fitEmpiricalNullsFromTracks(
    ecdfLengthsVec: np.ndarray,
    trackMeta: Mapping[str, Mapping[str, Any]],
    scalingVec: np.ndarray,
    *,
    excludeForNorm: Sequence[str],
    ecdfSamples: int,
    rowScale: float,
    pc: float,
    seed: int,
) -> dict[int, EmpiricalNull]:
    analyzedChroms = list(trackMeta.keys())
    if not analyzedChroms:
        raise ValueError("No analyzed chromosome tracks available for ECDF null sampling")

    excludeSet = set(excludeForNorm or ())
    nullChroms = [c for c in analyzedChroms if c not in excludeSet]
    if not nullChroms:
        nullChroms = analyzedChroms
    nonDegeneratePrimary = [
        c for c in nullChroms if not bool(trackMeta[c].get("isDegenerate", False))
    ]
    if nonDegeneratePrimary:
        nullChroms = nonDegeneratePrimary
    else:
        nonDegenerateAll = [
            c
            for c in analyzedChroms
            if not bool(trackMeta[c].get("isDegenerate", False))
        ]
        if nonDegenerateAll:
            nullChroms = nonDegenerateAll

    binSeedSeqs = np.random.SeedSequence(int(seed)).spawn(int(ecdfLengthsVec.size))
    ecdfDict: dict[int, EmpiricalNull] = {}
    nSamplesTotal = int(max(1, ecdfSamples))

    for lengthBP, seedSeq in zip(ecdfLengthsVec, binSeedSeqs):
        rng = np.random.default_rng(seedSeq)
        targetLen = int(max(1, lengthBP))

        eligible: list[tuple[str, np.ndarray, np.ndarray, int, int, int]] = []
        for chrom in nullChroms:
            meta = trackMeta[chrom]
            step = int(meta["step"])
            nFull = int(meta["nFullBins"])
            nBinsL = max(1, (targetLen + step - 1) // step)
            if nBinsL > nFull:
                continue
            runStartsVec = meta["runStartsVec"]
            runEndsVec = meta["runEndsVec"]
            if runStartsVec.size == 0:
                continue
            countsVec = runEndsVec - runStartsVec - nBinsL + 1
            keepMask = countsVec > 0
            if not np.any(keepMask):
                continue
            keptStartsVec = runStartsVec[keepMask]
            keptCountsVec = countsVec[keepMask]
            cumStartsVec = np.empty(keptCountsVec.size + 1, dtype=np.int64)
            cumStartsVec[0] = 0
            np.cumsum(keptCountsVec, out=cumStartsVec[1:])
            totalValid = int(cumStartsVec[-1])
            eligible.append(
                (chrom, keptStartsVec, cumStartsVec, totalValid, nBinsL, nBinsL * step)
            )

        if not eligible:
            for chrom in nullChroms:
                meta = trackMeta[chrom]
                step = int(meta["step"])
                nFull = int(meta["nFullBins"])
                nBinsL = min(nFull, max(1, (targetLen + step - 1) // step))
                totalValid = nFull - nBinsL + 1
                if totalValid > 0:
                    eligible.append(
                        (
                            chrom,
                            np.array([0], dtype=np.int64),
                            np.array([0, totalValid], dtype=np.int64),
                            int(totalValid),
                            nBinsL,
                            nBinsL * step,
                        )
                    )

        if not eligible:
            raise ValueError(
                f"Could not construct empirical null windows for length {targetLen}"
            )

        weightsVec = np.asarray(
            [item[3] for item in eligible],
            dtype=np.float64,
        )
        weightsVec /= float(np.sum(weightsVec))
        chromChoicesVec = rng.choice(
            len(eligible),
            size=nSamplesTotal,
            replace=True,
            p=weightsVec,
        )
        drawCountsVec = np.bincount(chromChoicesVec, minlength=len(eligible))

        nullChunks: list[np.ndarray] = []
        for chromIdx, drawCount in enumerate(drawCountsVec):
            count = int(drawCount)
            if count <= 0:
                continue
            chrom, keptStartsVec, cumStartsVec, totalValid, nBinsL, windowBP = eligible[
                chromIdx
            ]
            prefixMat = trackMeta[chrom]["prefixMat"]
            ranksVec = rng.integers(0, totalValid, size=count)
            runIdxVec = np.searchsorted(cumStartsVec[1:], ranksVec, side="right")
            chosenPosVec = keptStartsVec[runIdxVec] + (ranksVec - cumStartsVec[runIdxVec])
            # constant-time vectorized subtraction across all samples and sampled starts
            winRawMat = np.maximum(
                0.0,
                np.asarray(prefixMat[:, chosenPosVec + nBinsL], dtype=np.float64)
                - np.asarray(prefixMat[:, chosenPosVec], dtype=np.float64),
            )
            winScaledMat = winRawMat * scalingVec[:, None]
            winTransMat = np.log2(
                np.maximum(
                    winScaledMat * (float(rowScale) / float(windowBP)) + float(pc),
                    float(pc),
                )
            )
            nullChunks.append(np.percentile(winTransMat, 75.0, axis=0))

        ecdfDict[targetLen] = EmpiricalNull(np.concatenate(nullChunks))

    return ecdfDict


def score_peaks_from_tracks(
    peaks: str | Path | Sequence[tuple[Any, ...]],
    chromTracks: Mapping[str, Mapping[str, Any]],
    sampleIDs: Sequence[str],
    sampleScalingConstants: Sequence[float] | np.ndarray,
    *,
    outputFile: str | Path = "scored_peaks.narrowPeak",
    countMatrixFile: str | Path | None = None,
    summitOffsets: Mapping[str, int] | None = None,
    summitOffsetsFile: str | Path | None = None,
    excludeForNorm: Sequence[str] = ("chrX", "chrY", "chrM"),
    rowScale: float = 1000.0,
    ucscBase: int = 250,
    pc: float = 1.0,
    ecdfSamples: int = 2000,
    ecdfMaxLengthBins: int = 24,
    seed: int = 42,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Score peak intervals in O(1) using pass-1 ccounts prefix sums and empirical-null ECDFs."""
    chroms, startsVec, endsVec, peakNames = _parsePeakRecords(peaks, minColumns=3)
    nPeaks = len(peakNames)
    nSamples = len(sampleIDs)
    scalingVec = check1dArray(
        sampleScalingConstants,
        "sampleScalingConstants",
        dtype=np.float64,
        allowEmpty=(nSamples == 0),
        expectedLen=nSamples,
    )

    if nPeaks == 0:
        if countMatrixFile is not None:
            _writeCountMatrixTSV(
                countMatrixFile,
                [],
                sampleIDs,
                np.empty((0, nSamples), dtype=np.float64),
            )
        Path(outputFile).write_text("", encoding="utf-8")
        return (
            np.empty(0, dtype=np.float64),
            np.empty(0, dtype=np.int64),
            np.empty(0, dtype=np.float64),
            np.empty(0, dtype=np.float64),
        )

    trackMeta = _extractTrackMetadata(chromTracks)
    rawCountsMat = np.zeros((nPeaks, nSamples), dtype=np.float64)
    lengthsVec = np.maximum(endsVec - startsVec, 1)
    collectedSpanVec = lengthsVec.copy()

    peaksByChrom: dict[str, list[int]] = {}
    for idx, chrom in enumerate(chroms):
        if chrom in trackMeta:
            peaksByChrom.setdefault(chrom, []).append(idx)

    for chrom, idxList in peaksByChrom.items():
        meta = trackMeta[chrom]
        origin = int(meta["origin"])
        endBP = int(meta["endBP"])
        step = int(meta["step"])
        nBins = int(meta["nBins"])
        idxArr = np.asarray(idxList, dtype=np.int64)
        cStartsVec = startsVec[idxArr]
        cEndsVec = endsVec[idxArr]
        inBounds = (cEndsVec > origin) & (cStartsVec < origin + nBins * step)
        if not np.any(inBounds):
            continue
        validIdx = idxArr[inBounds]
        vStartsVec = cStartsVec[inBounds]
        vEndsVec = cEndsVec[inBounds]
        i0Vec = np.clip((vStartsVec - origin) // step, 0, nBins - 1)
        i1Vec = np.maximum(
            i0Vec + 1,
            np.minimum(nBins, (vEndsVec - origin + step - 1) // step),
        )
        prefixMat = meta["prefixMat"]
        rawCountsMat[validIdx, :] = np.maximum(
            0.0,
            np.asarray(prefixMat[:, i1Vec], dtype=np.float64)
            - np.asarray(prefixMat[:, i0Vec], dtype=np.float64),
        ).T
        spanStartVec = origin + i0Vec * step
        spanEndVec = np.minimum(endBP, origin + i1Vec * step)
        collectedSpanVec[validIdx] = np.maximum(1, spanEndVec - spanStartVec)

    if countMatrixFile is not None:
        _writeCountMatrixTSV(countMatrixFile, peakNames, sampleIDs, rawCountsMat)

    # signal value for a peak is the 75th percentile of normalized log2 length-scaled counts
    scaledMat = rawCountsMat * scalingVec[None, :]
    transformedMat = np.log2(
        np.maximum(
            scaledMat * (float(rowScale) / collectedSpanVec[:, None]) + float(pc),
            float(pc),
        )
    )
    sigValsVec = np.percentile(transformedMat, 75.0, axis=1)

    binnedLengthsVec, ecdfLengthsVec = _assign_length_bins(
        collectedSpanVec,
        max_bins=ecdfMaxLengthBins,
    )
    logger.info(
        "Using %d ECDF length bins (%d draws/bin) for %d peaks across %d analyzed chromosomes",
        int(ecdfLengthsVec.size),
        int(ecdfSamples),
        int(nPeaks),
        len(trackMeta),
    )
    # get empirical cdf for each length bin
    ecdfDict = _fitEmpiricalNullsFromTracks(
        ecdfLengthsVec,
        trackMeta,
        scalingVec,
        excludeForNorm=excludeForNorm,
        ecdfSamples=ecdfSamples,
        rowScale=rowScale,
        pc=pc,
        seed=seed,
    )

    # p-value for a peak is the proportion of randomly selected length-binned regions exceeding its signal
    pvalsVec = np.empty(nPeaks, dtype=np.float64)
    for lengthBin in ecdfLengthsVec:
        mask = binnedLengthsVec == int(lengthBin)
        pvalsVec[mask] = ecdfDict[int(lengthBin)].survival(sigValsVec[mask])

    qvalsVec = stats.false_discovery_control(
        np.clip(pvalsVec, 0.0, 1.0),
        method="bh",
    )

    resolvedOffsets: dict[str, int] = {}
    if summitOffsetsFile is not None:
        resolvedOffsets.update(_loadSummitOffsetsFile(summitOffsetsFile))
    if summitOffsets is not None:
        resolvedOffsets.update({str(k): int(v) for k, v in summitOffsets.items()})

    # scale signal values and p-values according to narrowPeak convention
    q99 = float(np.quantile(sigValsVec, q=0.99))
    if not np.isfinite(q99) or q99 <= 0.0:
        bed6ScoresVec = np.full(nPeaks, int(ucscBase), dtype=np.int64)
    else:
        scaledUCSC = float(ucscBase) + (sigValsVec / q99) * float(1000 - int(ucscBase))
        bed6ScoresVec = np.clip(np.asarray(scaledUCSC, dtype=np.int64), 0, 1000)

    pvalsOutVec = np.round(-np.log10(np.clip(pvalsVec, 0.0, 1.0) + 1.0e-10), 4)
    qvalsOutVec = np.round(-np.log10(np.clip(qvalsVec, 0.0, 1.0) + 1.0e-10), 4)
    sigValsOutVec = np.round(sigValsVec, 4)

    outPath = Path(outputFile)
    with outPath.open("w", encoding="utf-8") as handle:
        for idx in range(nPeaks):
            peakName = peakNames[idx]
            offset = int(resolvedOffsets.get(peakName, -1))
            if offset >= 0:
                offset = int(np.clip(offset, 0, max(int(lengthsVec[idx]) - 1, 0)))
            handle.write(
                f"{chroms[idx]}\t{int(startsVec[idx])}\t{int(endsVec[idx])}\t"
                f"{peakName}\t{int(bed6ScoresVec[idx])}\t.\t"
                f"{sigValsOutVec[idx]}\t{pvalsOutVec[idx]}\t{qvalsOutVec[idx]}\t{offset}\n"
            )
    logger.info("Scored narrowPeak output written to %s", outPath)
    return sigValsVec, bed6ScoresVec, pvalsVec, qvalsVec


def _coerceSourceSpecs(
    sources: str | Path | Sequence[str | Path | ccounts.SourceSpec],
    countOptions: ccounts.CountOptions | None = None,
) -> list[ccounts.SourceSpec]:
    if isinstance(sources, (str, Path)):
        listPath = checkExistingFile(sources, "Source list file")
        entries: list[str | Path | ccounts.SourceSpec] = [
            line.strip()
            for line in listPath.read_text(encoding="utf-8").splitlines()
            if line.strip()
        ]
    else:
        entries = list(sources)

    if not entries:
        raise ValueError("At least one input source is required")

    specs: list[ccounts.SourceSpec] = []
    usedIDs: set[str] = set()
    for entry in entries:
        if isinstance(entry, ccounts.SourceSpec):
            if entry.sourceKind not in _VALID_SOURCE_KINDS:
                raise ValueError(
                    f"Unsupported sourceKind {entry.sourceKind!r} for {entry.path!r}; "
                    f"expected one of {sorted(_VALID_SOURCE_KINDS)}"
                )
            if entry.sampleID in usedIDs:
                raise ValueError(f"Duplicate sampleID {entry.sampleID!r}")
            usedIDs.add(entry.sampleID)
            specs.append(entry)
            continue
        pathStr = str(entry)
        sourceKind = _detectSourceKind(pathStr)
        baseID = _defaultSampleName(pathStr)
        sampleID = baseID
        suffixIdx = 1
        while sampleID in usedIDs:
            sampleID = f"{baseID}_{suffixIdx}"
            suffixIdx += 1
        usedIDs.add(sampleID)

        if sourceKind == "H5AD":
            specOptions = None
        elif sourceKind == "FRAGMENTS":
            if countOptions is None:
                specOptions = ccounts.CountOptions()
            else:
                specOptions = ccounts.CountOptions(
                    countMode=countOptions.countMode,
                    fragmentsUseReadSupport=countOptions.fragmentsUseReadSupport,
                )
        else:
            if countOptions is None:
                specOptions = ccounts.CountOptions()
            else:
                specOptions = ccounts.CountOptions(
                    countMode=countOptions.countMode,
                    bamInputMode=countOptions.bamInputMode,
                    flagExclude=countOptions.flagExclude,
                    minMappingQuality=countOptions.minMappingQuality,
                    minTemplateLengthBP=countOptions.minTemplateLengthBP,
                    maxTemplateLengthBP=countOptions.maxTemplateLengthBP,
                    shiftForward5p=countOptions.shiftForward5p,
                    shiftReverse5p=countOptions.shiftReverse5p,
                    extendFrom5pBP=countOptions.extendFrom5pBP,
                    inferFragmentLength=countOptions.inferFragmentLength,
                    fragmentsUseReadSupport=False,
                )
        specs.append(
            ccounts.SourceSpec(
                path=pathStr,
                sourceKind=sourceKind,
                sampleID=sampleID,
                countOptions=specOptions,
            )
        )
    return specs


def _resolveStandaloneStepBP(
    startsVec: np.ndarray,
    endsVec: np.ndarray,
    stepBP: int | None,
) -> int:
    if stepBP is not None:
        return checkInt(stepBP, "stepBP", minVal=1)
    if startsVec.size == 0:
        return 50
    coords = np.concatenate((startsVec, endsVec, np.maximum(endsVec - startsVec, 1)))
    inferred = int(np.gcd.reduce(coords))
    # guard against gcd=1 memory blowups on unaligned coordinates
    if inferred < 10:
        return 50
    return inferred


def raw_count_matrix(
    sources: str | Path | Sequence[str | Path | ccounts.SourceSpec],
    peakFile: str | Path,
    outputFile: str | Path,
    *,
    countOptions: ccounts.CountOptions | None = None,
    genomeName: str | None = None,
    chromSizes: Mapping[str, int] | None = None,
    chromSizesFile: str | Path | None = None,
    blacklistRanges: Mapping[str, Sequence[tuple[int, int]]] | None = None,
    stepBP: int | None = 50,
    threads: int | str = "auto",
    bedColumns: int = 3,
) -> str:
    """Generate a raw count matrix from input sources and a ROCCO output peak file.

    Preserves the supplied sample order in the TSV header and expects BED3+
    intervals (use `bedColumns` if additional columns must be validated).
    """
    specs = _coerceSourceSpecs(sources, countOptions=countOptions)
    chroms, startsVec, endsVec, peakNames = _parsePeakRecords(
        peakFile, minColumns=bedColumns
    )
    if len(peakNames) == 0:
        raise ValueError("Peak file does not contain any intervals")

    resolvedSizes = (
        dict(chromSizes)
        if chromSizes is not None
        else resolveGenomeSizes(genomeName=genomeName, chromSizesFile=chromSizesFile)
    )
    resolvedStepBP = _resolveStandaloneStepBP(startsVec, endsVec, stepBP)
    peakChroms = list(dict.fromkeys(c for c in chroms if c in resolvedSizes))

    sampleIDs = [spec.sampleID for spec in specs]
    nPeaks = len(peakNames)
    nSamples = len(sampleIDs)
    rawCountsMat = np.zeros((nPeaks, nSamples), dtype=np.float64)

    with openSourceSpecsReader(
        specs,
        resolvedSizes,
        binSizeBP=resolvedStepBP,
        threads=threads,
        dtype="float64",
    ) as reader:
        trackMeta: dict[str, dict[str, Any]] = {}
        for chrom in peakChroms:
            track = readChromosomeTrack(
                reader,
                None,
                chrom,
                resolvedSizes,
                blacklistRanges=blacklistRanges,
                retainRawCounts=True,
            )
            if track is None:
                continue
            trackMeta[chrom] = {
                "origin": int(track["intervals"][0]),
                "step": int(track["binSizeBP"]),
                "nBins": int(track["intervals"].size),
                "prefixMat": buildPrefixSum(track["rawMatrix"]),
            }

    for idx in range(nPeaks):
        meta = trackMeta.get(chroms[idx])
        if meta is None:
            continue
        start = int(startsVec[idx])
        end = int(endsVec[idx])
        origin = int(meta["origin"])
        step = int(meta["step"])
        nBins = int(meta["nBins"])
        if end <= origin or start >= origin + nBins * step:
            continue
        i0 = max(0, min(nBins - 1, (start - origin) // step))
        i1 = max(i0 + 1, min(nBins, (end - origin + step - 1) // step))
        prefixMat = meta["prefixMat"]
        rawCountsMat[idx, :] = np.maximum(
            0.0,
            prefixMat[:, i1] - prefixMat[:, i0],
        )

    return _writeCountMatrixTSV(outputFile, peakNames, sampleIDs, rawCountsMat)


def score_peaks(
    sources: str | Path | Sequence[str | Path | ccounts.SourceSpec],
    peakFile: str | Path,
    *,
    outputFile: str | Path = "scored_peaks.narrowPeak",
    countMatrixFile: str | Path | None = None,
    countOptions: ccounts.CountOptions | None = None,
    genomeName: str | None = None,
    chromSizes: Mapping[str, int] | None = None,
    chromSizesFile: str | Path | None = None,
    blacklistRanges: Mapping[str, Sequence[tuple[int, int]]] | None = None,
    blacklistFile: str | Path | None = None,
    useBlacklist: bool = True,
    chroms: Sequence[str] | None = None,
    excludeForNorm: Sequence[str] = ("chrX", "chrY", "chrM"),
    normMethod: str | None = None,
    effectiveGenomeSizeBP: int | float | None = None,
    scaleFactor: float = 1.0,
    stepBP: int | None = 50,
    threads: int | str = "auto",
    rowScale: float = 1000.0,
    ucscBase: int = 250,
    pc: float = 1.0,
    ecdfSamples: int = 2000,
    ecdfMaxLengthBins: int = 24,
    seed: int = 42,
    summitOffsets: Mapping[str, int] | None = None,
    summitOffsetsFile: str | Path | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Score ROCCO peaks and write narrowPeak-like output.

    The signal column is a robust high quantile of log2-transformed,
    length-scaled counts. The p-values come from an empirical null built on
    that exact same statistic. Lengths are grouped into nearby bins first, so
    we do not waste time fitting a separate ECDF for every exact width.
    """
    specs = _coerceSourceSpecs(sources, countOptions=countOptions)
    peakChromList, startsVec, endsVec, peakNames = _parsePeakRecords(
        peakFile, minColumns=3
    )
    resolvedSizes = (
        dict(chromSizes)
        if chromSizes is not None
        else resolveGenomeSizes(genomeName=genomeName, chromSizesFile=chromSizesFile)
    )
    resolvedBlacklist = (
        {
            str(k): tuple((int(s), int(e)) for s, e in v)
            for k, v in blacklistRanges.items()
        }
        if blacklistRanges is not None
        else resolveBlacklistRanges(
            genomeName=genomeName,
            blacklistFile=blacklistFile,
            useBlacklist=useBlacklist,
            chromSizes=resolvedSizes,
        )
    )

    if len(peakNames) == 0:
        return score_peaks_from_tracks(
            [],
            {},
            [spec.sampleID for spec in specs],
            np.ones(len(specs), dtype=np.float64),
            outputFile=outputFile,
            countMatrixFile=countMatrixFile,
        )

    resolvedStepBP = _resolveStandaloneStepBP(startsVec, endsVec, stepBP)
    rpgcModes = {"conservedFractionalOverlap", "coverage"}
    rpgcEligible = all(
        spec.sourceKind in {"BAM", "FRAGMENTS"}
        and (spec.countOptions is None or spec.countOptions.countMode in rpgcModes)
        for spec in specs
    )
    resolvedNormMethod = (
        ("RPGC" if rpgcEligible else "CPM")
        if normMethod is None
        else checkChoice(
            normMethod,
            "normMethod",
            {"RPGC", "CPM", "RPKM", "NONE"},
            uppercase=True,
        )
    )
    assert resolvedNormMethod is not None
    if resolvedNormMethod == "RPGC" and not rpgcEligible:
        raise ValueError(
            "RPGC normalization requires BAM or FRAGMENTS sources with countMode in "
            "['conservedFractionalOverlap', 'coverage']; use CPM or RPKM"
        )

    analyzedChroms = (
        list(dict.fromkeys(str(c) for c in chroms if str(c) in resolvedSizes))
        if chroms is not None
        else list(dict.fromkeys(c for c in peakChromList if c in resolvedSizes))
    )
    if not analyzedChroms:
        raise ValueError("No peak or requested chromosomes were found in chromSizes")

    if (
        chromSizes is None
        and chromSizesFile is None
        and genomeName is not None
        and genomeName in ccounts.standardChromosomes
    ):
        baseNormChroms = list(
            dict.fromkeys(
                [
                    *(
                        c
                        for c in ccounts.standardChromosomes[genomeName]
                        if c in resolvedSizes
                    ),
                    *analyzedChroms,
                ]
            )
        )
    else:
        baseNormChroms = list(resolvedSizes.keys())
    excludeSet = set(excludeForNorm or ())
    normChroms = [c for c in baseNormChroms if c not in excludeSet]
    if not normChroms:
        normChroms = list(analyzedChroms)

    with openSourceSpecsReader(
        specs,
        resolvedSizes,
        binSizeBP=resolvedStepBP,
        threads=threads,
        dtype="float64",
    ) as reader:
        normalization: ccounts.Normalization | None = None
        if resolvedNormMethod != "NONE":
            territory = reader.commonFeatureTerritory(chromosomes=normChroms)
            usedNormChroms = tuple(territory["usedChromosomes"])
            if not usedNormChroms:
                raise ValueError(
                    "No shared normalization chromosomes are present across sources"
                )
            totals = reader.libraryTotals(chromosomes=usedNormChroms)
            checkLibraryTotals(totals, normMethod=resolvedNormMethod)
            if resolvedNormMethod == "RPGC":
                egsBP = resolveEffectiveGenomeSizeBP(
                    genomeName=genomeName,
                    effectiveGenomeSizeBP=effectiveGenomeSizeBP,
                    chromSizes={c: resolvedSizes[c] for c in usedNormChroms},
                    blacklistRanges=resolvedBlacklist,
                    excludeForNorm=excludeForNorm,
                )
                normalization = ccounts.Normalization.fromTotals(
                    totals,
                    method="RPGC",
                    effectiveGenomeSizeBP=egsBP,
                    effectiveGenomeSizeChromosomes=usedNormChroms,
                )
            else:
                normalization = ccounts.Normalization.fromTotals(
                    totals,
                    method=resolvedNormMethod,
                )
            normalization = _scaleNormalization(normalization, scaleFactor)

        chromTracks: dict[str, dict[str, Any]] = {}
        sampleScalingVec: np.ndarray | None = None
        for chrom in analyzedChroms:
            track = readChromosomeTrack(
                reader,
                normalization,
                chrom,
                resolvedSizes,
                blacklistRanges=resolvedBlacklist,
                scaleFactor=float(scaleFactor) if normalization is None else 1.0,
                retainRawCounts=True,
            )
            if track is None:
                continue
            chromTracks[chrom] = {
                "intervals": track["intervals"],
                "binSizeBP": track["binSizeBP"],
                "endBP": track["endBP"],
                "prefixMat": buildPrefixSum(track["rawMatrix"]),
                "blacklistMask": track["blacklistMask"],
            }
            if sampleScalingVec is None:
                sampleScalingVec = np.asarray(
                    track["sampleMultipliers"], dtype=np.float64
                )

    if not chromTracks or sampleScalingVec is None:
        raise ValueError("No chromosome tracks contained data for standalone peak scoring")

    return score_peaks_from_tracks(
        peakFile,
        chromTracks,
        [spec.sampleID for spec in specs],
        sampleScalingVec,
        outputFile=outputFile,
        countMatrixFile=countMatrixFile,
        summitOffsets=summitOffsets,
        summitOffsetsFile=summitOffsetsFile,
        excludeForNorm=excludeForNorm,
        rowScale=rowScale,
        ucscBase=ucscBase,
        pc=pc,
        ecdfSamples=ecdfSamples,
        ecdfMaxLengthBins=ecdfMaxLengthBins,
        seed=seed,
    )


def _loadGlsTrackArray(
    track: Mapping[str, Any],
    memKey: str,
    spoolKey: str,
) -> np.ndarray | None:
    arr = track.get(memKey)
    if arr is not None:
        return np.asarray(arr, dtype=np.float64)
    spoolPath = track.get(spoolKey)
    if spoolPath is not None:
        return np.asarray(np.load(spoolPath, mmap_mode="r", allow_pickle=False), dtype=np.float64)
    return None


def _bhAdjustLogPValues(logPVec: np.ndarray) -> np.ndarray:
    """Compute Benjamini-Hochberg adjusted log q-values directly in log space without underflow."""
    n = int(logPVec.size)
    if n == 0:
        return np.empty(0, dtype=np.float64)
    order = np.argsort(logPVec, kind="mergesort")
    sortedLogP = logPVec[order]
    ranks = np.arange(1, n + 1, dtype=np.float64)
    adjLog = sortedLogP + math.log(float(n)) - np.log(ranks)
    # enforce monotone non-decreasing q-values via reverse cumulative minimum
    cumMinLog = np.minimum.accumulate(adjLog[::-1])[::-1]
    sortedLogQ = np.minimum(0.0, cumMinLog)
    logQVec = np.empty(n, dtype=np.float64)
    logQVec[order] = sortedLogQ
    return logQVec


def score_peaks_from_gls(
    peaks: str | Path | Sequence[tuple[Any, ...]],
    chromTracks: Mapping[str, Mapping[str, Any]],
    *,
    outputFile: str | Path,
    workingSpanBP: float | None = None,
    computeSummits: bool = True,
    summitOffsets: Mapping[str, int] | None = None,
    excludeForNorm: Sequence[str] = ("chrX", "chrY", "chrM"),
    ucscBase: int = 250,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Score called peak intervals directly from cached per-bin GLS effectMean and standardError.

    Calibrates the genome-wide empirical null of moderated GLS test statistics
    t_i = effectMean_i / standardError_i once via `estimateGaussianEmpiricalNull`,
    computes autocorrelation-adjusted one-sided peak p-values scaled by effective
    independent spans sqrt(max(1, width / workingSpanBP)), applies exact log-space
    Benjamini-Hochberg FDR, and writes a 10-column narrowPeak file.
    """
    chroms, startsVec, endsVec, peakNames = _parsePeakRecords(peaks, minColumns=3)
    nPeaks = len(peakNames)
    outPath = Path(outputFile)
    if nPeaks == 0:
        outPath.write_text("", encoding="utf-8")
        return (
            np.empty(0, dtype=np.float64),
            np.empty(0, dtype=np.int64),
            np.empty(0, dtype=np.float64),
            np.empty(0, dtype=np.float64),
        )

    glsMeta: dict[str, dict[str, Any]] = {}
    for chrom, track in chromTracks.items():
        intervalsVec = np.asarray(track["intervals"], dtype=np.int64)
        nBins = int(intervalsVec.size)
        if nBins == 0:
            continue
        step = _resolveTrackBinSize(track, intervalsVec)
        origin = int(intervalsVec[0])
        endBP = int(track.get("endBP", origin + nBins * step))
        binEndsVec = np.minimum(intervalsVec + step, endBP)
        centersVec = (intervalsVec + binEndsVec) // 2

        effectMeanVec = _loadGlsTrackArray(track, "effectMean", "effectMeanSpoolPath")
        seVec = _loadGlsTrackArray(track, "standardError", "standardErrorSpoolPath")
        scoresRaw = track.get("scores")
        scoresVec = (
            None if scoresRaw is None else np.asarray(scoresRaw, dtype=np.float64)
        )
        if effectMeanVec is not None and seVec is not None:
            tStatVec = effectMeanVec / np.maximum(seVec, 1.0e-6)
        elif effectMeanVec is not None:
            tStatVec = effectMeanVec
        elif scoresVec is not None:
            tStatVec = scoresVec
        else:
            raise ValueError(
                f"Chromosome track {chrom!r} must provide GLS `effectMean`/`standardError` or `scores`"
            )

        blMaskVec = checkBoolMask(
            track.get("blacklistMask"),
            expectedLen=nBins,
            name=f"blacklistMask[{chrom}]",
            allowNone=True,
        )
        mappableMaskVec = checkBoolMask(
            track.get("mappableMask"),
            expectedLen=nBins,
            name=f"mappableMask[{chrom}]",
            allowNone=True,
        )
        if mappableMaskVec is not None:
            validMaskVec = (
                mappableMaskVec & (~blMaskVec)
                if blMaskVec is not None
                else mappableMaskVec
            )
        elif blMaskVec is not None:
            validMaskVec = ~blMaskVec
        else:
            validMaskVec = np.ones(nBins, dtype=bool)

        budgetMeta = track.get("budgetMetadata")
        isDegenerate = bool(
            isinstance(budgetMeta, Mapping)
            and "budgetFraction" in budgetMeta
            and float(budgetMeta["budgetFraction"]) <= 0.0
        )
        glsMeta[str(chrom)] = {
            "startsVec": intervalsVec,
            "centersVec": centersVec,
            "origin": origin,
            "endBP": endBP,
            "step": step,
            "nBins": nBins,
            "effectMeanVec": effectMeanVec,
            "scoresVec": scoresVec,
            "tStatVec": tStatVec,
            "validMaskVec": validMaskVec,
            "isDegenerate": isDegenerate,
        }

    # calibrate genome-wide empirical null on mappable moderated GLS statistics t_i = mu_i / se_i
    excludeSet = set(excludeForNorm or ())
    activeChroms = [c for c, m in glsMeta.items() if not m["isDegenerate"]]
    if not activeChroms:
        activeChroms = list(glsMeta.keys())
    nonExcludedChroms = [c for c in activeChroms if c not in excludeSet]
    nonExclCount = sum(
        int(np.count_nonzero(glsMeta[c]["validMaskVec"])) for c in nonExcludedChroms
    )
    poolChroms = nonExcludedChroms if nonExclCount >= 64 else activeChroms
    totalMappable = sum(
        int(np.count_nonzero(glsMeta[c]["validMaskVec"])) for c in poolChroms
    )
    useMappable = totalMappable >= 64
    targetCount = totalMappable if useMappable else sum(
        int(glsMeta[c]["nBins"]) for c in poolChroms
    )
    stride = max(1, targetCount // 500_000)
    pooledPieces: list[np.ndarray] = []
    for chrom in poolChroms:
        meta = glsMeta[chrom]
        tVec = meta["tStatVec"]
        selVec = tVec[meta["validMaskVec"]] if useMappable else tVec
        selVec = selVec[np.isfinite(selVec)]
        if selVec.size > 0:
            pooledPieces.append(selVec[::stride])
    pooledTVec = (
        np.ascontiguousarray(np.concatenate(pooledPieces), dtype=np.float64)
        if pooledPieces
        else np.empty(0, dtype=np.float64)
    )
    if pooledTVec.size >= 16 and float(np.ptp(pooledTVec)) > 1.0e-12:
        mu0Raw, sig0Raw, nullMeta = estimateGaussianEmpiricalNull(
            pooledTVec,
            maxFitLoci=None,
        )
        mu0 = float(mu0Raw) if np.isfinite(mu0Raw) else 0.0
        sig0 = float(sig0Raw) if (np.isfinite(sig0Raw) and sig0Raw > 1.0e-6) else 1.0
        logger.debug(
            "GLS peak empirical null (%d pooled loci): mu0=%.4f, sig0=%.4f (%s)",
            int(pooledTVec.size),
            mu0,
            sig0,
            nullMeta.get("method", "empirical"),
        )
    else:
        mu0 = 0.0
        sig0 = 1.0

    resolvedSpanBP = (
        float(workingSpanBP)
        if workingSpanBP is not None and np.isfinite(float(workingSpanBP)) and float(workingSpanBP) > 0.0
        else float(_FALLBACK_WORKING_SPAN_BP)
    )
    resolvedOffsets = (
        {str(k): int(v) for k, v in summitOffsets.items()}
        if summitOffsets is not None
        else {}
    )

    lengthsVec = np.maximum(endsVec - startsVec, 1)
    sigValsVec = np.zeros(nPeaks, dtype=np.float64)
    zPeakVec = np.zeros(nPeaks, dtype=np.float64)
    offsetsVec = np.full(nPeaks, -1, dtype=np.int64)

    for idx in range(nPeaks):
        chrom = chroms[idx]
        start = int(startsVec[idx])
        end = int(endsVec[idx])
        width = int(lengthsVec[idx])
        peakName = peakNames[idx]
        meta = glsMeta.get(chrom)
        if meta is None:
            continue
        startsArr = meta["startsVec"]
        origin = int(meta["origin"])
        step = int(meta["step"])
        nBins = int(meta["nBins"])
        if end <= origin or start >= origin + nBins * step:
            continue
        i0 = int(np.searchsorted(startsArr, start, side="left"))
        i1 = int(np.searchsorted(startsArr, end, side="left"))
        if i1 <= i0:
            i0 = max(0, min(nBins - 1, (start - origin) // step))
            i1 = min(nBins, i0 + 1)

        localTVec = meta["tStatVec"][i0:i1]
        finiteTVec = localTVec[np.isfinite(localTVec)]
        if finiteTVec.size > 0:
            stdMeanT = float(np.mean((finiteTVec - mu0) / sig0))
            spanEffBP = max(resolvedSpanBP, float(step))
            nEffSpans = max(1.0, float(width) / spanEffBP)
            zPeakVec[idx] = stdMeanT * math.sqrt(nEffSpans)

        meanSource = meta["effectMeanVec"]
        localMean = None if meanSource is None else meanSource[i0:i1]
        if localMean is not None and np.any(np.isfinite(localMean)):
            sigValsVec[idx] = max(0.0, float(np.nanmean(localMean)))
        elif meta["scoresVec"] is not None:
            localScores = meta["scoresVec"][i0:i1]
            if np.any(np.isfinite(localScores)):
                sigValsVec[idx] = max(0.0, float(np.nanmean(localScores)))

        if computeSummits:
            if peakName in resolvedOffsets:
                offsetsVec[idx] = int(
                    np.clip(resolvedOffsets[peakName], 0, max(width - 1, 0))
                )
            else:
                summitArr = (
                    localMean
                    if (localMean is not None and np.any(np.isfinite(localMean)))
                    else (
                        meta["scoresVec"][i0:i1]
                        if meta["scoresVec"] is not None
                        else None
                    )
                )
                if summitArr is not None and np.any(np.isfinite(summitArr)):
                    localIdx = int(np.nanargmax(summitArr))
                    summitBP = int(meta["centersVec"][i0 + localIdx])
                    offsetsVec[idx] = int(
                        np.clip(summitBP - start, 0, max(width - 1, 0))
                    )

    logPVec = np.asarray(stats.norm.logsf(zPeakVec), dtype=np.float64)
    logQVec = _bhAdjustLogPValues(logPVec)
    invLn10 = 1.0 / math.log(10.0)
    negLog10PVec = np.round(np.clip(-logPVec * invLn10, 0.0, 9999.0), 4)
    negLog10QVec = np.round(np.clip(-logQVec * invLn10, 0.0, 9999.0), 4)
    pvalsVec = np.clip(np.exp(np.maximum(logPVec, -745.0)), 0.0, 1.0)
    qvalsVec = np.clip(np.exp(np.maximum(logQVec, -745.0)), 0.0, 1.0)

    q99 = float(np.quantile(sigValsVec, q=0.99))
    if not np.isfinite(q99) or q99 <= 0.0:
        bed6ScoresVec = np.full(nPeaks, int(ucscBase), dtype=np.int64)
    else:
        scaledUCSC = float(ucscBase) + (sigValsVec / q99) * float(1000 - int(ucscBase))
        bed6ScoresVec = np.clip(np.asarray(scaledUCSC, dtype=np.int64), 0, 1000)
    sigValsOutVec = np.round(sigValsVec, 4)

    with outPath.open("w", encoding="utf-8") as handle:
        for idx in range(nPeaks):
            handle.write(
                f"{chroms[idx]}\t{int(startsVec[idx])}\t{int(endsVec[idx])}\t"
                f"{peakNames[idx]}\t{int(bed6ScoresVec[idx])}\t.\t"
                f"{sigValsOutVec[idx]}\t{negLog10PVec[idx]}\t{negLog10QVec[idx]}\t"
                f"{int(offsetsVec[idx])}\n"
            )
    logger.debug("GLS-scored narrowPeak output written to %s (%d peaks)", outPath, nPeaks)
    return sigValsVec, bed6ScoresVec, pvalsVec, qvalsVec


__all__ = [
    "EmpiricalNull",
    "_assign_length_bins",
    "_peak_signal_stat",
    "buildPrefixSum",
    "raw_count_matrix",
    "score_peaks",
    "score_peaks_from_gls",
    "score_peaks_from_tracks",
]
