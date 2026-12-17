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
    checkBool,
    checkBoolMask,
    checkChoice,
    checkExistingFile,
    checkFloat,
    checkInt,
)
from .config import _VALID_SOURCE_KINDS, _defaultSampleName, _detectSourceKind
from .constants import (
    _DEFAULT_PRIOR_BLOCK_COUNT,
    _DEFAULT_SCALE_MULTIPLIER,
    _DEFAULT_SCORE_COMPOSITE_THRESHOLD,
    _DEFAULT_SCORE_COMPOSITE_WEIGHTS,
    _DEFAULT_SCORE_MODE,
    _DEFAULT_SCORE_PROB_THRESHOLD,
    _DEFAULT_SCORE_SHOT_NOISE,
    _FALLBACK_WORKING_SPAN_BP,
    _LONG_ZERO_WINDOW_BP,
    _VALID_SCORE_MODES,
    resolveBlacklistRanges,
    resolveEffectiveGenomeSizeBP,
    resolveGenomeSizes,
)
from .inference import (
    _resolveBaselineWindowDetails,
    computeAutoBaselineFloor,
    computeUnifiedLogDivisor,
    score_loci_wls,
)
from .readtracks import (
    _buildNormalizationFromParams,
    _estimateLengthScaleFromParams,
    _longTrueRunMask,
    _normalizationSampleMultipliers,
    _sampleCalibrationBlocksFromParams,
    longAllZeroMask,
    openSourceSpecsReader,
    readChromosomeTrack,
)


logger = logging.getLogger(__name__)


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


def _resolveTrackBinSize(track: Mapping[str, Any], intervalsVec: np.ndarray) -> int:
    if track.get("binSizeBP") is not None:
        return int(track["binSizeBP"])
    if track.get("intervalBP") is not None:
        return int(track["intervalBP"])
    if intervalsVec.size > 1:
        return int(intervalsVec[1] - intervalsVec[0])
    raise ValueError("Cannot infer binSizeBP for single-bin track without `binSizeBP`")


def _coerceSourceSpecs(
    sources: str | Path | Sequence[str | Path | ccounts.SourceSpec],
    countOptions: ccounts.CountOptions | None = None,
    *,
    idPrefix: str = "",
    reservedIDs: set[str] | None = None,
    deduplicatePaths: bool = False,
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
    usedIDs: set[str] = set(reservedIDs) if reservedIDs is not None else set()
    seenByPath: dict[str, ccounts.SourceSpec] = {}
    for entry in entries:
        if isinstance(entry, ccounts.SourceSpec):
            if entry.sourceKind not in _VALID_SOURCE_KINDS:
                raise ValueError(
                    f"Unsupported sourceKind {entry.sourceKind!r} for {entry.path!r}; "
                    f"expected one of {sorted(_VALID_SOURCE_KINDS)}"
                )
            if deduplicatePaths and entry.path in seenByPath:
                specs.append(seenByPath[entry.path])
                continue
            if entry.sampleID in usedIDs:
                raise ValueError(f"Duplicate sampleID {entry.sampleID!r}")
            usedIDs.add(entry.sampleID)
            seenByPath[entry.path] = entry
            specs.append(entry)
            continue
        pathStr = str(entry)
        if deduplicatePaths and pathStr in seenByPath:
            specs.append(seenByPath[pathStr])
            continue
        sourceKind = _detectSourceKind(pathStr)
        baseID = f"{idPrefix}{_defaultSampleName(pathStr)}"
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
        spec = ccounts.SourceSpec(
            path=pathStr,
            sourceKind=sourceKind,
            sampleID=sampleID,
            countOptions=specOptions,
        )
        seenByPath[pathStr] = spec
        specs.append(spec)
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
        return np.asarray(
            np.load(spoolPath, mmap_mode="r", allow_pickle=False),
            dtype=np.float64,
        )
    return None


def _bhAdjustLogPValues(
    logPVec: np.ndarray,
    totalTests: int | None = None,
) -> np.ndarray:
    """Compute Benjamini-Hochberg adjusted log q-values in log space."""
    n = int(logPVec.size)
    if n == 0:
        return np.empty(0, dtype=np.float64)
    mTests = max(n, int(totalTests)) if totalTests is not None else n
    order = np.argsort(logPVec, kind="mergesort")
    sortedLogP = logPVec[order]
    ranks = np.arange(1, n + 1, dtype=np.float64)
    adjLog = sortedLogP + math.log(float(mTests)) - np.log(ranks)
    # enforce monotone non-decreasing q-values via reverse cumulative minimum
    cumMinLog = np.minimum.accumulate(adjLog[::-1])[::-1]
    sortedLogQ = np.minimum(0.0, cumMinLog)
    logQVec = np.empty(n, dtype=np.float64)
    logQVec[order] = sortedLogQ
    return logQVec


def _resolveBgSampleCount(track: Mapping[str, Any]) -> int | None:
    rawCount = track.get("bgScoreSampleCount")
    if rawCount is not None:
        return int(rawCount)
    for key, val in track.items():
        if (
            isinstance(key, str)
            and key.startswith("bgScore")
            and key.endswith("Count")
            and val is not None
        ):
            return int(val)
    return None


def score_peaks_from_gls(
    peaks: str | Path | Sequence[tuple[Any, ...]],
    chromTracks: Mapping[str, Mapping[str, Any]],
    *,
    outputFile: str | Path,
    workingSpanBP: float | None = None,
    computeSummits: bool = True,
    summitOffsets: Mapping[str, int] | None = None,
    summitOffsetsFile: str | Path | None = None,
    ucscBase: int = 250,
    totalTests: int | None = None,
    scanMinWidthBP: float | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Score peak intervals directly from per-bin GLS locus scores.

    Aggregates per-bin GLS scores across mappable bins in each peak using:
    1. Bartlett/Newey-West HAC effective sample size ``N / tau_eff(N)`` from the
       chromosome background score lag-ACF ``bgScoreAutocorrVec`` when
       ``bgScoreAnchorCount >= 32``.
    2. Fallback Stouffer span scaling ``max(1, effWidth / max(workingSpanBP, step))``
       when ``bgScoreAutocorrVec`` is absent or ``bgScoreAnchorCount < 32``.
    3. Conservative empirical-null centering and scaling from ``bgNullCenter``
       and ``bgNullScale`` when supplied, and optional genome-wide ``M_eff``
       BH adjustment when ``totalTests`` or ``scanMinWidthBP`` is set.

    Evaluates one-sided normal tails and Benjamini-Hochberg q-values, reports
    consensus log2 ``effectMean`` as ``signalValue``, places summits at
    ``argmax(scores)``, and writes a 10-column narrowPeak file.

    See ref: Shumway and Stoffer (2017), Eq. (1.35), p. 27, and Eq. (A.39), p. 481 (variance of the sample mean)
    """
    totalTestsVal = (
        None if totalTests is None else checkInt(totalTests, "totalTests", minVal=1)
    )
    scanMinWidthBPVal = (
        None
        if scanMinWidthBP is None
        else checkFloat(scanMinWidthBP, "scanMinWidthBP", minVal=0.0, minStrict=True)
    )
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

        scoresRaw = track.get("scores")
        if scoresRaw is None:
            raise ValueError(f"Chromosome track {chrom!r} must provide GLS `scores`")
        scoresVec = check1dArray(
            scoresRaw,
            f"scores[{chrom}]",
            dtype=np.float64,
            expectedLen=nBins,
        )
        statScoresVec = _loadGlsTrackArray(track, "statScores", "statScoresSpoolPath")
        if statScoresVec is not None:
            statScoresVec = check1dArray(
                statScoresVec,
                f"statScores[{chrom}]",
                dtype=np.float64,
                expectedLen=nBins,
            )
        # use calibrated Z-scores for HAC p-values and tie-free prob summits
        zScoresVec = statScoresVec if statScoresVec is not None else scoresVec
        summitSourceVec = (
            statScoresVec
            if (statScoresVec is not None and str(track.get("scoreMode", "")) == "prob")
            else scoresVec
        )
        effectMeanVec = _loadGlsTrackArray(track, "effectMean", "effectMeanSpoolPath")
        if effectMeanVec is not None:
            effectMeanVec = check1dArray(
                effectMeanVec,
                f"effectMean[{chrom}]",
                dtype=np.float64,
                expectedLen=nBins,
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

        rawAcf = track.get("bgScoreAutocorrVec")
        rawBgCount = _resolveBgSampleCount(track)
        bgCount = int(rawBgCount) if rawBgCount is not None else 0
        rawNullCenter = track.get("bgNullCenter")
        rawNullScale = track.get("bgNullScale")
        nullCenter = 0.0
        nullScale = 1.0
        if rawBgCount is None or bgCount >= 32:
            if rawNullCenter is not None:
                mu0 = float(rawNullCenter)
                if math.isfinite(mu0):
                    # bound to one-sided limits so sparse or low-signal tracks cannot inflate z
                    nullCenter = max(0.0, mu0)
            if rawNullScale is not None:
                sig0 = float(rawNullScale)
                if math.isfinite(sig0) and sig0 > 0.0:
                    nullScale = max(1.0, sig0)
        acfPrefixVec: np.ndarray | None = None
        lagAcfPrefixVec: np.ndarray | None = None
        sumTaperRho = 0.0
        if rawAcf is not None and bgCount >= 32:
            acfVec = check1dArray(
                rawAcf,
                f"bgScoreAutocorrVec[{chrom}]",
                dtype=np.float64,
                allowEmpty=True,
            )
            if acfVec.size > 0:
                if not np.all(np.isfinite(acfVec)):
                    acfVec = np.where(np.isfinite(acfVec), acfVec, 0.0)
                dMax = int(acfVec.size)
                lagsVec = np.arange(1, dMax + 1, dtype=np.float64)
                # compute lag cumulative sums for single-taper Bartlett HAC bandwidth min(n, dMax + 1)
                acfPrefixVec = np.empty(dMax + 1, dtype=np.float64)
                acfPrefixVec[0] = 0.0
                np.cumsum(acfVec, out=acfPrefixVec[1:])
                lagAcfPrefixVec = np.empty(dMax + 1, dtype=np.float64)
                lagAcfPrefixVec[0] = 0.0
                np.cumsum(lagsVec * acfVec, out=lagAcfPrefixVec[1:])
                sumTaperRho = float(
                    acfPrefixVec[dMax] - lagAcfPrefixVec[dMax] / float(dMax + 1)
                )

        mappableBPVal = float(int(np.count_nonzero(validMaskVec)) * step)
        if endBP > origin:
            mappableBPVal = min(mappableBPVal, float(endBP - origin))
        glsMeta[str(chrom)] = {
            "startsVec": intervalsVec,
            "centersVec": centersVec,
            "origin": origin,
            "endBP": endBP,
            "step": step,
            "nBins": nBins,
            "effectMeanVec": effectMeanVec,
            "scoresVec": scoresVec,
            "zScoresVec": zScoresVec,
            "summitSourceVec": summitSourceVec,
            "validMaskVec": validMaskVec,
            "mappableBP": mappableBPVal,
            "nullCenter": nullCenter,
            "nullScale": nullScale,
            "acfPrefixVec": acfPrefixVec,
            "lagAcfPrefixVec": lagAcfPrefixVec,
            "sumTaperRho": sumTaperRho,
        }

    resolvedSpanBP = (
        float(workingSpanBP)
        if workingSpanBP is not None
        and np.isfinite(float(workingSpanBP))
        and float(workingSpanBP) > 0.0
        else float(_FALLBACK_WORKING_SPAN_BP)
    )
    resolvedOffsets: dict[str, int] = {}
    if summitOffsetsFile is not None:
        resolvedOffsets.update(_loadSummitOffsetsFile(summitOffsetsFile))
    if summitOffsets is not None:
        resolvedOffsets.update({str(k): int(v) for k, v in summitOffsets.items()})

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

        localMaskVec = meta["validMaskVec"][i0:i1]
        hasMappable = bool(np.any(localMaskVec))
        localScoresVec = meta["zScoresVec"][i0:i1]
        selScoresVec = localScoresVec[localMaskVec] if hasMappable else localScoresVec
        finiteScoresVec = selScoresVec[np.isfinite(selScoresVec)]
        if finiteScoresVec.size > 0:
            meanZ = (
                float(np.mean(finiteScoresVec)) - float(meta["nullCenter"])
            ) / float(meta["nullScale"])
            nBinsPeak = int(finiteScoresVec.size)
            acfPrefixVec = meta["acfPrefixVec"]
            if acfPrefixVec is not None:
                if nBinsPeak <= 1:
                    nEff = 1.0
                else:
                    dMax = int(acfPrefixVec.size - 1)
                    if nBinsPeak >= dMax + 1:
                        tauRaw = 1.0 + 2.0 * float(meta["sumTaperRho"])
                    else:
                        nLags = nBinsPeak - 1
                        lagAcfPrefixVec = meta["lagAcfPrefixVec"]
                        tauRaw = 1.0 + 2.0 * (
                            float(acfPrefixVec[nLags])
                            - float(lagAcfPrefixVec[nLags]) / float(nBinsPeak)
                        )
                    tauEff = float(np.clip(tauRaw, 1.0, float(nBinsPeak)))
                    nEff = max(1.0, float(nBinsPeak) / tauEff)
                zPeakVec[idx] = meanZ * math.sqrt(nEff)
            else:
                if hasMappable:
                    effWidth = max(
                        1.0,
                        float(min(width, int(np.count_nonzero(localMaskVec)) * step)),
                    )
                else:
                    effWidth = float(width)
                spanEffBP = max(resolvedSpanBP, float(step))
                nEffSpans = max(1.0, effWidth / spanEffBP)
                zPeakVec[idx] = meanZ * math.sqrt(nEffSpans)

        meanSource = meta["effectMeanVec"]
        if meanSource is not None:
            localMeanVec = meanSource[i0:i1]
            selMeanVec = localMeanVec[localMaskVec] if hasMappable else localMeanVec
            if np.any(np.isfinite(selMeanVec)):
                sigValsVec[idx] = max(0.0, float(np.nanmean(selMeanVec)))
        elif finiteScoresVec.size > 0:
            sigValsVec[idx] = max(0.0, float(np.mean(finiteScoresVec)))

        if computeSummits:
            if peakName in resolvedOffsets:
                offsetsVec[idx] = int(
                    np.clip(resolvedOffsets[peakName], 0, max(width - 1, 0))
                )
            else:
                localSummitVec = meta["summitSourceVec"][i0:i1]
                summitScoresVec = (
                    np.where(localMaskVec, localSummitVec, np.nan)
                    if hasMappable
                    else localSummitVec
                )
                if np.any(np.isfinite(summitScoresVec)):
                    localIdx = int(np.nanargmax(summitScoresVec))
                    summitBP = int(meta["centersVec"][i0 + localIdx])
                    offsetsVec[idx] = int(
                        np.clip(summitBP - start, 0, max(width - 1, 0))
                    )

    resolvedTotalTests: int | None = totalTestsVal
    if resolvedTotalTests is None and scanMinWidthBPVal is not None:
        mEffSum = 0.0
        for meta in glsMeta.values():
            mappableBP = float(meta["mappableBP"])
            if mappableBP <= 0.0:
                continue
            stepVal = float(meta["step"])
            if meta["acfPrefixVec"] is not None:
                tauGenome = max(1.0, 1.0 + 2.0 * float(meta["sumTaperRho"]))
                effSpanBP = max(scanMinWidthBPVal, tauGenome * stepVal)
            else:
                effSpanBP = max(scanMinWidthBPVal, resolvedSpanBP, stepVal)
            mEffSum += mappableBP / effSpanBP
        resolvedTotalTests = max(nPeaks, int(math.ceil(mEffSum)))

    logPVec = np.asarray(stats.norm.logsf(zPeakVec), dtype=np.float64)
    logQVec = _bhAdjustLogPValues(logPVec, totalTests=resolvedTotalTests)
    invLn10 = 1.0 / math.log(10.0)
    negLog10PVec = np.round(np.clip(-logPVec * invLn10, 0.0, 9999.0), 4) + 0.0
    negLog10QVec = np.round(np.clip(-logQVec * invLn10, 0.0, 9999.0), 4) + 0.0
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
    logger.debug(
        "GLS-scored narrowPeak output written to %s (%d peaks)", outPath, nPeaks
    )
    return sigValsVec, bed6ScoresVec, pvalsVec, qvalsVec


def score_peaks(
    sources: str | Path | Sequence[str | Path | ccounts.SourceSpec],
    peakFile: str | Path,
    *,
    controlSources: str
    | Path
    | Sequence[str | Path | ccounts.SourceSpec]
    | None = None,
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
    fixControl: bool = False,
    pseudocount: float = 1.0,
    stepBP: int | None = 100,
    threads: int | str = "auto",
    scoreMode: str = _DEFAULT_SCORE_MODE,
    priorDf: float = 10.0,
    minEffect: float | None = None,
    useShotNoise: bool = _DEFAULT_SCORE_SHOT_NOISE,
    compositeWeights: Sequence[float] = _DEFAULT_SCORE_COMPOSITE_WEIGHTS,
    compositeThreshold: float = _DEFAULT_SCORE_COMPOSITE_THRESHOLD,
    probThreshold: float = _DEFAULT_SCORE_PROB_THRESHOLD,
    lengthScaleBP: int | None = None,
    scaleMultiplier: float = _DEFAULT_SCALE_MULTIPLIER,
    baselineWindowBP: int | None = None,
    workingSpanBP: float | None = None,
    baselineFloor: float | str | None = "auto",
    ucscBase: int = 250,
    computeSummits: bool = True,
    summitOffsets: Mapping[str, int] | None = None,
    summitOffsetsFile: str | Path | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Score peak intervals from raw sources using the ROCCO GLS statistical engine.

    Normalizes tracks (with optional broadcast or replicate-matched controls),
    estimates feature length scale and baseline window, scores loci via
    `score_loci_wls` under `scoreMode`, and delegates interval significance and
    summit calling to `score_peaks_from_gls`.
    """
    scoreModeVal = str(checkChoice(scoreMode, "scoreMode", _VALID_SCORE_MODES))
    priorDfVal = checkFloat(priorDf, "priorDf", minVal=0.0, minStrict=True)
    minEffectVal = (
        None if minEffect is None else checkFloat(minEffect, "minEffect", minVal=0.0)
    )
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
    scaleFactorVal = checkFloat(scaleFactor, "scaleFactor", minVal=0.0, minStrict=True)
    fixControlVal = checkBool(fixControl, "fixControl")
    pseudocountVal = checkFloat(pseudocount, "pseudocount", minVal=0.0, minStrict=True)
    scaleMultVal = checkFloat(
        scaleMultiplier, "scaleMultiplier", minVal=0.0, minStrict=True
    )
    explicitLengthScaleBP = (
        None
        if lengthScaleBP is None
        else checkInt(lengthScaleBP, "lengthScaleBP", minVal=1)
    )
    explicitBaselineWindowBP = (
        None
        if baselineWindowBP is None
        else checkInt(baselineWindowBP, "baselineWindowBP", minVal=1)
    )
    explicitWorkingSpanBP = (
        None
        if workingSpanBP is None
        else checkFloat(workingSpanBP, "workingSpanBP", minVal=0.0, minStrict=True)
    )

    treatSpecs = _coerceSourceSpecs(sources, countOptions=countOptions)
    treatmentIDs = tuple(spec.sampleID for spec in treatSpecs)

    controlSpecs: list[ccounts.SourceSpec] = []
    uniqueControlSpecs: list[ccounts.SourceSpec] = []
    if controlSources is not None:
        rawCtrlSpecs = _coerceSourceSpecs(
            controlSources,
            countOptions=countOptions,
            idPrefix="ctrl_",
            reservedIDs=set(treatmentIDs),
            deduplicatePaths=True,
        )
        if len(rawCtrlSpecs) == 1 and len(treatSpecs) > 1:
            controlSpecs = [rawCtrlSpecs[0]] * len(treatSpecs)
        elif len(rawCtrlSpecs) == len(treatSpecs):
            controlSpecs = rawCtrlSpecs
        else:
            raise ValueError(
                "`controlSources` must supply either 1 broadcast control or one control per treatment source"
            )
        seenCtrlIDs: set[str] = set()
        for spec in controlSpecs:
            if spec.sampleID not in seenCtrlIDs:
                seenCtrlIDs.add(spec.sampleID)
                uniqueControlSpecs.append(spec)
    controlIDs = tuple(spec.sampleID for spec in controlSpecs)
    hasControls = len(controlIDs) > 0
    allReaderSpecs = [*treatSpecs, *uniqueControlSpecs]

    if isinstance(baselineFloor, str):
        if baselineFloor.strip().lower() != "auto":
            raise ValueError("`baselineFloor` string value must be 'auto'")
        autoBaselineFloor = True
        explicitBaselineFloor: float | None = None
    elif baselineFloor is None:
        autoBaselineFloor = False
        explicitBaselineFloor = None
    else:
        autoBaselineFloor = False
        explicitBaselineFloor = checkFloat(
            baselineFloor,
            "baselineFloor",
            minVal=0.0 if not hasControls else None,
        )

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
        if countMatrixFile is not None:
            _writeCountMatrixTSV(
                countMatrixFile,
                [],
                treatmentIDs,
                np.empty((0, len(treatmentIDs)), dtype=np.float64),
            )
        return score_peaks_from_gls(
            [],
            {},
            outputFile=outputFile,
            workingSpanBP=explicitWorkingSpanBP,
            computeSummits=computeSummits,
            summitOffsets=summitOffsets,
            summitOffsetsFile=summitOffsetsFile,
            ucscBase=ucscBase,
        )

    resolvedStepBP = _resolveStandaloneStepBP(startsVec, endsVec, stepBP)
    rpgcModes = {"conservedFractionalOverlap", "coverage"}
    rpgcEligible = all(
        spec.sourceKind in {"BAM", "FRAGMENTS"}
        and (spec.countOptions is None or spec.countOptions.countMode in rpgcModes)
        for spec in allReaderSpecs
    )
    resolvedNormMethod = (
        ("RPGC" if rpgcEligible else "CPM")
        if normMethod is None
        else checkChoice(
            normMethod,
            "normMethod",
            {"RPGC", "CPM", "RPKM", "SF", "NONE"},
            uppercase=True,
        )
    )
    assert resolvedNormMethod is not None
    if resolvedNormMethod == "RPGC" and not rpgcEligible:
        raise ValueError(
            "RPGC normalization requires BAM or FRAGMENTS sources with countMode in "
            "['conservedFractionalOverlap', 'coverage']; use CPM, RPKM, or SF"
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

    nPeaks = len(peakNames)
    nSamples = len(treatmentIDs)
    rawCountsMat = (
        np.zeros((nPeaks, nSamples), dtype=np.float64)
        if countMatrixFile is not None
        else None
    )
    peaksByChrom: dict[str, list[int]] = {}
    if rawCountsMat is not None:
        for idx, chrom in enumerate(peakChromList):
            peaksByChrom.setdefault(chrom, []).append(idx)

    with openSourceSpecsReader(
        allReaderSpecs,
        resolvedSizes,
        binSizeBP=resolvedStepBP,
        threads=threads,
        dtype="float64",
    ) as reader:
        egsBP: int | None = None
        if resolvedNormMethod == "RPGC":
            territory = reader.commonFeatureTerritory(chromosomes=normChroms)
            usedNormChroms = tuple(territory["usedChromosomes"])
            if not usedNormChroms:
                raise ValueError(
                    "No shared normalization chromosomes are present across sources"
                )
            egsBP = resolveEffectiveGenomeSizeBP(
                genomeName=genomeName,
                effectiveGenomeSizeBP=effectiveGenomeSizeBP,
                chromSizes={c: resolvedSizes[c] for c in usedNormChroms},
                blacklistRanges=resolvedBlacklist,
                excludeForNorm=excludeForNorm,
            )

        normalization, normMeta = _buildNormalizationFromParams(
            reader,
            normMethod=resolvedNormMethod,
            scaleFactor=scaleFactorVal,
            treatmentIDs=treatmentIDs,
            controlIDs=controlIDs,
            normChroms=normChroms,
            chromSizes=resolvedSizes,
            blacklistRanges=resolvedBlacklist,
            effectiveGenomeSizeBP=egsBP,
            fixControl=fixControlVal,
            pseudocount=pseudocountVal,
        )
        readScaleFactor = scaleFactorVal if normalization is None else 1.0

        lengthScaleMeta: dict[str, Any] | None = None
        if explicitBaselineWindowBP is None or explicitWorkingSpanBP is None:
            lengthScaleMeta = _estimateLengthScaleFromParams(
                reader,
                treatmentIDs=treatmentIDs,
                hasH5AD=any(spec.sourceKind == "H5AD" for spec in treatSpecs),
                configChromosomes=analyzedChroms,
                excludeForNorm=excludeForNorm,
                lengthScaleBP=explicitLengthScaleBP,
                blacklistRanges=resolvedBlacklist,
            )
        # compute smoothing window and log warning on 3 * tileBP floor
        if explicitBaselineWindowBP is not None:
            resolvedBaselineWindowBP = explicitBaselineWindowBP
        else:
            windowDetails = _resolveBaselineWindowDetails(
                float(lengthScaleMeta["scaleBP"]),
                scaleMultVal,
                stepBP=int(reader.grid.binSizeBP),
            )
            resolvedBaselineWindowBP = int(windowDetails["windowBP"])
            lengthScaleMeta = {
                **lengthScaleMeta,
                "baselineWindowBP": resolvedBaselineWindowBP,
                "rawBaselineWindowBP": int(windowDetails["rawWindowBP"]),
                "tileFloorBP": int(windowDetails["tileFloorBP"]),
                "hitTileFloor": bool(windowDetails["hitTileFloor"]),
            }
            if bool(windowDetails["hitTileFloor"]):
                logger.warning(
                    "Requested baseline window %d bp (scaleMultiplier=%.2f * scaleBP=%.1f bp) is below the 3 * tileBP lower bound (%d bp); using baselineWindowBP=%d bp (hitTileFloor=true)",
                    int(windowDetails["rawWindowBP"]),
                    float(scaleMultVal),
                    float(lengthScaleMeta["scaleBP"]),
                    int(windowDetails["tileFloorBP"]),
                    int(resolvedBaselineWindowBP),
                )
        resolvedWorkingSpanBP = (
            explicitWorkingSpanBP
            if explicitWorkingSpanBP is not None
            else float(lengthScaleMeta["workingSpanBP"])
        )

        # match run_rocco baselineFloor policy when auto is selected
        if autoBaselineFloor:
            resolvedBaselineFloor, _, _, _ = computeAutoBaselineFloor(
                hasControls=hasControls,
                normMethod=normMeta.get("method"),
                scaleFactor=scaleFactorVal,
                iterBlocksFn=(
                    (
                        lambda: _sampleCalibrationBlocksFromParams(
                            reader,
                            normalization,
                            resolvedBaselineWindowBP,
                            normChroms=normChroms,
                            fallbackChroms=analyzedChroms,
                            chromSizes=resolvedSizes,
                            blacklistRanges=resolvedBlacklist,
                            scaleFactor=readScaleFactor,
                            nBlocks=_DEFAULT_PRIOR_BLOCK_COUNT,
                        )
                    )
                    if len(treatSpecs) >= 3
                    else None
                ),
                cacheBlocks=False,
            )
        else:
            resolvedBaselineFloor = explicitBaselineFloor

        chromLogDivisor: float | None = None
        if not hasControls:
            normMultipliersVec = _normalizationSampleMultipliers(
                normalization,
                int(reader.grid.binSizeBP),
                len(treatmentIDs),
                scaleFactor=readScaleFactor,
            )
            chromLogDivisor = computeUnifiedLogDivisor(
                normMultipliersVec,
                baselineFloor=resolvedBaselineFloor,
            )

        glsTracks: dict[str, dict[str, Any]] = {}
        for chrom in analyzedChroms:
            track = readChromosomeTrack(
                reader,
                normalization,
                chrom,
                resolvedSizes,
                blacklistRanges=resolvedBlacklist,
                scaleFactor=readScaleFactor,
                retainRawCounts=(rawCountsMat is not None),
            )
            if track is None:
                continue

            chromIntervals = np.asarray(track["intervals"], dtype=np.int64)
            intervalBP = int(track["binSizeBP"])
            endBP = int(track["endBP"])
            nBins = int(chromIntervals.size)
            if rawCountsMat is not None and chrom in peaksByChrom and nBins > 0:
                prefixMat = buildPrefixSum(track["rawMatrix"])
                origin = int(chromIntervals[0])
                for idx in peaksByChrom[chrom]:
                    start = int(startsVec[idx])
                    end = int(endsVec[idx])
                    if end <= origin or start >= origin + nBins * intervalBP:
                        continue
                    i0 = max(0, min(nBins - 1, (start - origin) // intervalBP))
                    i1 = max(
                        i0 + 1,
                        min(nBins, (end - origin + intervalBP - 1) // intervalBP),
                    )
                    rawCountsMat[idx, :] = np.maximum(
                        0.0,
                        prefixMat[:, i1] - prefixMat[:, i0],
                    )
                track.pop("rawMatrix", None)

            normMat = np.asarray(track["normMatrix"])
            blacklistMask = np.asarray(track["blacklistMask"], dtype=bool)
            controlsApplied = bool(track.get("controlsApplied", False))
            if controlsApplied:
                signalMat = normMat
                longZeroMask = _longTrueRunMask(
                    np.asarray(track["treatmentAllZeroMask"], dtype=bool),
                    max(1, _LONG_ZERO_WINDOW_BP // intervalBP),
                )
            else:
                if normMat.flags.writeable:
                    np.maximum(normMat, 0.0, out=normMat)
                    signalMat = normMat
                else:
                    signalMat = np.maximum(normMat, 0.0)
                longZeroMask = longAllZeroMask(
                    signalMat,
                    max(1, _LONG_ZERO_WINDOW_BP // intervalBP),
                )
            mappableMask = (~blacklistMask) & (~longZeroMask)
            applyLog2p1Val = not controlsApplied
            chromScores, scoreDetails = score_loci_wls(
                signalMat,
                interval_bp=intervalBP,
                prior_df=priorDfVal,
                min_effect=minEffectVal,
                valid_mask=mappableMask,
                baseline_window_bp=resolvedBaselineWindowBP,
                return_details=True,
                applyLog2p1=applyLog2p1Val,
                baselineFloor=None if controlsApplied else resolvedBaselineFloor,
                scoreMode=scoreModeVal,
                sampleMultipliers=(
                    track.get("sampleMultipliers") if applyLog2p1Val else None
                ),
                useShotNoise=useShotNoiseVal,
                compositeWeights=compWeightsArr,
                compositeThreshold=compThreshVal,
                probThreshold=probThreshVal,
                acfMaxLagBP=resolvedWorkingSpanBP,
                logDivisor=None if controlsApplied else chromLogDivisor,
            )
            glsEntry: dict[str, Any] = {
                "intervals": chromIntervals,
                "binSizeBP": intervalBP,
                "endBP": endBP,
                "scores": chromScores,
                "effectMean": np.asarray(scoreDetails["mean"], dtype=np.float32),
                "blacklistMask": blacklistMask,
                "mappableMask": mappableMask,
                "scoreMode": scoreModeVal,
                "bgSharedVar": float(scoreDetails["bgSharedVar"]),
                "bgScoreAutocorrVec": np.asarray(
                    scoreDetails["bgScoreAutocorrVec"], dtype=np.float64
                ),
                "bgScoreAnchorCount": int(scoreDetails["bgScoreAnchorCount"]),
                "bgNullCenter": float(scoreDetails["bgNullCenter"]),
                "bgNullScale": float(scoreDetails["bgNullScale"]),
            }
            if "statScores" in scoreDetails:
                glsEntry["statScores"] = np.asarray(
                    scoreDetails["statScores"], dtype=np.float32
                )
            glsTracks[chrom] = glsEntry

    if not glsTracks:
        raise ValueError(
            "No chromosome tracks contained data for standalone peak scoring"
        )

    if countMatrixFile is not None and rawCountsMat is not None:
        _writeCountMatrixTSV(countMatrixFile, peakNames, treatmentIDs, rawCountsMat)

    return score_peaks_from_gls(
        peakFile,
        glsTracks,
        outputFile=outputFile,
        workingSpanBP=resolvedWorkingSpanBP,
        computeSummits=computeSummits,
        summitOffsets=summitOffsets,
        summitOffsetsFile=summitOffsetsFile,
        ucscBase=ucscBase,
    )


__all__ = [
    "buildPrefixSum",
    "raw_count_matrix",
    "score_peaks",
    "score_peaks_from_gls",
]
