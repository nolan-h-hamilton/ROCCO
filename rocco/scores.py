"""Grid-native peak counting, empirical-null p-values, and BH FDR q-values via ccounts."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
import logging
from pathlib import Path
from typing import Any

import ccounts
import numpy as np
from scipy import stats

from .config import _defaultSampleName, _detectSourceKind
from .constants import (
    resolveBlacklistRanges,
    resolveEffectiveGenomeSizeBP,
    resolveGenomeSizes,
)
from .readtracks import openSourceSpecsReader, readChromosomeTrack


logger = logging.getLogger(__name__)


class EmpiricalNull:
    """Finite-sample empirical null distribution with plus-one right-tail survival."""

    def __init__(self, values: np.ndarray):
        valuesVec = np.sort(np.asarray(values, dtype=np.float64))
        if valuesVec.ndim != 1 or valuesVec.size == 0:
            raise ValueError("`values` must be a non-empty one-dimensional array")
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
    """Compute the log2 length-scaled signal quantile used for peaks and null draws."""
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
    lengthsVec = np.maximum(np.asarray(lengths, dtype=np.int64), 1)
    if lengthsVec.ndim != 1 or lengthsVec.size == 0:
        raise ValueError("`lengths` must be a non-empty one-dimensional array")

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
    raw = np.asarray(rawMat, dtype=np.float64)
    if raw.ndim != 2:
        raise ValueError("`rawMat` must be two-dimensional")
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
        mappableMaskRaw = track.get("mappableMask")
        blMaskRaw = track.get("blacklistMask")
        if blMaskRaw is not None:
            blMaskVec = np.asarray(blMaskRaw, dtype=bool)
            if blMaskVec.shape != (nBins,):
                raise ValueError(
                    f"blacklistMask length ({blMaskVec.size}) does not match nBins ({nBins}) for {chrom}"
                )
        else:
            blMaskVec = None
        if mappableMaskRaw is not None:
            validMaskVec = np.asarray(mappableMaskRaw, dtype=bool)
            if validMaskVec.shape != (nBins,):
                raise ValueError(
                    f"mappableMask length ({validMaskVec.size}) does not match nBins ({nBins}) for {chrom}"
                )
            if blMaskVec is not None:
                validMaskVec = validMaskVec & (~blMaskVec)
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
    scalingVec = np.asarray(sampleScalingConstants, dtype=np.float64)
    if scalingVec.shape != (nSamples,):
        raise ValueError(
            f"`sampleScalingConstants` length ({scalingVec.size}) must match sample count ({nSamples})"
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
        listPath = Path(sources)
        if not listPath.is_file():
            raise FileNotFoundError(f"Source list file not found: {listPath}")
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
            if entry.sourceKind == "BEDGRAPH":
                raise ValueError(
                    f"BEDGRAPH input {entry.path!r} is pre-scored and cannot be scored via count matrices"
                )
            if entry.sampleID in usedIDs:
                raise ValueError(f"Duplicate sampleID {entry.sampleID!r}")
            usedIDs.add(entry.sampleID)
            specs.append(entry)
            continue
        pathStr = str(entry)
        sourceKind = _detectSourceKind(pathStr)
        if sourceKind == "BEDGRAPH":
            raise ValueError(
                f"BEDGRAPH input {pathStr!r} is pre-scored and cannot be scored via count matrices"
            )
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
        step = int(stepBP)
        if step <= 0:
            raise ValueError("`stepBP` must be a positive integer")
        return step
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
    """Count conserved reads or fragments over peak intervals using ccounts prefix sums."""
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
    """Standalone ccounts-backed peak scoring using identical filters for peaks and null ECDF."""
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
        else str(normMethod).strip().upper()
    )
    if resolvedNormMethod not in {"RPGC", "CPM", "RPKM", "NONE"}:
        raise ValueError(
            f"Unsupported `normMethod` {normMethod!r}; expected RPGC, CPM, RPKM, or NONE"
        )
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
            for sampleID, record in totals.records.items():
                if record.get("selectedCellCount") == 0:
                    raise ValueError(
                        f"Sample {sampleID!r} matched 0 cells after applying barcode/group selection"
                    )
                eventMass = record.get("eventMass")
                if (
                    eventMass is None
                    or not np.isfinite(float(eventMass))
                    or float(eventMass) <= 0.0
                ):
                    raise ValueError(
                        f"Sample {sampleID!r} has zero post-filter count mass over normalization chromosomes"
                    )
                if resolvedNormMethod == "RPGC" and record.get("countMode") == "coverage":
                    spanBP = record.get("spanBP")
                    if (
                        spanBP is None
                        or not np.isfinite(float(spanBP))
                        or float(spanBP) <= 0.0
                    ):
                        raise ValueError(
                            f"Sample {sampleID!r} has zero coverage span over normalization chromosomes"
                        )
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
            if float(scaleFactor) != 1.0:
                normalization = ccounts.Normalization(
                    normalization.sampleIDs,
                    normalization.sourceFactors * float(scaleFactor),
                    normalization.widthRules,
                    normalization.units,
                    normalization.grid,
                    normalization.method,
                    normalization.records,
                )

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


__all__ = [
    "EmpiricalNull",
    "_assign_length_bins",
    "_peak_signal_stat",
    "buildPrefixSum",
    "raw_count_matrix",
    "score_peaks",
    "score_peaks_from_tracks",
]
