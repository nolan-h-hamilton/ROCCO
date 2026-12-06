"""ccounts adapter for track reading, library normalization, length-scale estimation, and blacklist masking."""

from __future__ import annotations

from collections.abc import Iterator, Mapping, Sequence
from contextlib import ExitStack, contextmanager
from dataclasses import replace
import logging
import math
import os
from pathlib import Path
import tempfile
from typing import Any

import ccounts
import numpy as np

from .config import RoccoConfig, SampleConfig


logger = logging.getLogger(__name__)

_MAX_DIRECT_READ_BINS = 500_000
_SF_TARGET_ELIGIBLE_BINS = 10_000
_SF_MIN_REF_DIST = 10
_FALLBACK_LENGTH_SCALE_BP = 3000.0
_FALLBACK_WORKING_SPAN_BP = 5000.0
_CCOUNTS_DEFAULT_LENGTH_SCALE_BIN_BP = 150
_DEFAULT_SCALE_START_BP = 500
_MAX_CI_SCALE_MULTIPLIER = 4.0
_PRESCORED_QUANT_LEVELS = 100_000.0


def _resolveBamExtensions(
    samples: Sequence[SampleConfig],
    configured: int | tuple[int, ...] | None,
) -> dict[str, int | None]:
    bamSamples = [sample for sample in samples if sample.sourceKind == "BAM"]
    if configured is None or isinstance(configured, int):
        return {sample.name: configured for sample in bamSamples}
    if len(configured) != len(bamSamples):
        raise ValueError(
            f"extendFrom5pBP length ({len(configured)}) must match BAM sample count ({len(bamSamples)})"
        )
    return {sample.name: int(ext) for sample, ext in zip(bamSamples, configured)}


def _buildSelectionSpec(
    sample: SampleConfig,
    sharedMetadata: Mapping[str, str] | None,
    sharedGroups: tuple[str, ...] | None,
) -> dict[str, Any] | None:
    if sample.sourceKind == "BEDGRAPH":
        return None
    metadata = sample.cellMetadata if sample.cellMetadata is not None else sharedMetadata
    selection: dict[str, Any] = dict(metadata or {})
    if metadata is not None and metadata.get("sampleColumn") is not None:
        sampleValue = (
            sample.metadataSample if sample.metadataSample is not None else sample.name
        )
        if not isinstance(sampleValue, str) or not sampleValue:
            raise ValueError(
                "A metadata sampleColumn requires a non-empty sample name or metadataSample"
            )
        selection["sampleValue"] = sampleValue

    groups = sample.selectGroups if sample.selectGroups is not None else sharedGroups
    if groups is not None:
        selection["groups"] = tuple(groups)
    if sample.selectedBarcodes is not None:
        selection["barcodes"] = tuple(sample.selectedBarcodes)
    if sample.barcodeAllowListFile is not None:
        selection["barcodeAllowListFile"] = sample.barcodeAllowListFile
    if sample.barcodeGroupMapFile is not None:
        selection["barcodeGroupMapFile"] = sample.barcodeGroupMapFile

    cleaned = {key: val for key, val in selection.items() if val is not None}
    return cleaned or None


def buildSourceSpecs(config: RoccoConfig) -> list[ccounts.SourceSpec]:
    """Construct validated ccounts.SourceSpec objects from a resolved RoccoConfig."""
    counting = config.countingParams
    samples = config.inputParams.samples
    bamExtensions = _resolveBamExtensions(samples, counting.extendFrom5pBP)

    specs: list[ccounts.SourceSpec] = []
    for sample in samples:
        selection = _buildSelectionSpec(
            sample,
            counting.cellMetadata,
            counting.selectGroups,
        )
        options: ccounts.CountOptions | None = None
        if sample.sourceKind == "BAM":
            # force fragmentsUseReadSupport=False on BAM even in mixed BAM+FRAGMENTS runs
            options = ccounts.CountOptions(
                countMode=sample.countMode or counting.countMode,
                bamInputMode=sample.bamInputMode or counting.bamInputMode,
                flagExclude=counting.flagExclude,
                minMappingQuality=counting.minMappingQuality,
                minTemplateLengthBP=counting.minTemplateLengthBP,
                maxTemplateLengthBP=counting.maxTemplateLengthBP,
                shiftForward5p=counting.shiftForward5p,
                shiftReverse5p=counting.shiftReverse5p,
                extendFrom5pBP=bamExtensions.get(sample.name),
                inferFragmentLength=counting.inferFragmentLength,
                fragmentsUseReadSupport=False,
            )
        elif sample.sourceKind == "FRAGMENTS":
            fragSupport = (
                sample.fragmentsUseReadSupport
                if sample.fragmentsUseReadSupport is not None
                else counting.fragmentsUseReadSupport
            )
            options = ccounts.CountOptions(
                countMode=sample.countMode or counting.countMode,
                fragmentsUseReadSupport=bool(fragSupport),
            )

        specs.append(
            ccounts.SourceSpec(
                path=sample.path,
                sourceKind=sample.sourceKind,
                sampleID=sample.name,
                countOptions=options,
                selection=selection,
                barcodeTag=sample.barcodeTag or counting.barcodeTag,
                matrixRows=sample.matrixRows,
            )
        )
    return specs


def _automaticThreadCount(specs: Sequence[ccounts.SourceSpec]) -> int:
    handleCount = sum(spec.sourceKind != "H5AD" for spec in specs)
    if handleCount == 0:
        return 1
    handleCount += int(any(spec.sourceKind == "BAM" for spec in specs))

    try:
        if hasattr(os, "process_cpu_count"):
            cpuBudget = os.process_cpu_count()
        elif hasattr(os, "sched_getaffinity"):
            cpuBudget = len(os.sched_getaffinity(0))
        else:
            cpuBudget = os.cpu_count()
    except OSError:
        cpuBudget = None

    slurmAllocation = os.environ.get("SLURM_CPUS_PER_TASK")
    if slurmAllocation is not None and slurmAllocation.strip():
        try:
            slurmCPUs = int(slurmAllocation.strip())
        except ValueError as exc:
            raise ValueError("SLURM_CPUS_PER_TASK must be a positive integer") from exc
        if slurmCPUs < 1:
            raise ValueError("SLURM_CPUS_PER_TASK must be a positive integer")
        cpuBudget = min(cpuBudget, slurmCPUs) if cpuBudget else slurmCPUs

    # reserve calling thread and one htslib I/O thread per open handle
    return max(1, min(4, ((cpuBudget or 1) - 1) // handleCount - 1))


def _prepareSourceSpecForReader(
    spec: ccounts.SourceSpec,
    indexSlot: int,
    tempDirPath: Path,
    threads: int,
) -> ccounts.SourceSpec:
    sourcePath = Path(spec.path)
    if not sourcePath.is_file():
        raise FileNotFoundError(f"Input file not found: {spec.path}")

    if spec.sourceKind == "BAM":
        indexCandidates = (
            Path(spec.path + ".bai"),
            sourcePath.with_suffix(".bai"),
            Path(spec.path + ".csi"),
            sourcePath.with_suffix(".csi"),
        )
        if not any(candidate.is_file() for candidate in indexCandidates):
            logger.info("Building BAM index for %s", spec.path)
            ccounts.prepareIndex(spec.path, "BAM", threads=threads)
        return spec

    if spec.sourceKind == "FRAGMENTS":
        indexCandidates = (
            Path(spec.path + ".tbi"),
            Path(spec.path + ".csi"),
        )
        if not any(candidate.is_file() for candidate in indexCandidates):
            logger.info("Building tabix index for %s", spec.path)
            ccounts.prepareIndex(spec.path, "FRAGMENTS", threads=threads)
        return spec

    if spec.sourceKind == "BEDGRAPH":
        if Path(spec.path + ".tbi").is_file() or Path(spec.path + ".csi").is_file():
            return spec
        siblingBgz = spec.path + ".bgz"
        if Path(siblingBgz).is_file() and (
            Path(siblingBgz + ".tbi").is_file() or Path(siblingBgz + ".csi").is_file()
        ):
            return replace(spec, path=siblingBgz)
        # route unindexed bedgraph or unindexed bgz through a temp target to avoid OutputExistsError
        tempTarget = str(tempDirPath / f"bedgraph_{indexSlot}.bgz")
        logger.info("Indexing BEDGRAPH %s -> %s", spec.path, tempTarget)
        ccounts.prepareIndex(
            spec.path,
            "BEDGRAPH",
            targetPath=tempTarget,
            threads=threads,
        )
        return replace(spec, path=tempTarget)

    return spec


@contextmanager
def openSourceSpecsReader(
    specs: Sequence[ccounts.SourceSpec],
    chromSizes: Mapping[str, int],
    *,
    binSizeBP: int = 100,
    threads: int | str = "auto",
    dtype: str = "float64",
) -> Iterator[ccounts.Reader]:
    """Open a ccounts.Reader for explicit SourceSpecs with automatic index preparation."""
    specList = list(specs)
    if not specList:
        raise ValueError("At least one SourceSpec is required")
    grid = ccounts.GridSpec(dict(chromSizes), binSizeBP=int(binSizeBP))
    resolvedThreads = (
        _automaticThreadCount(specList)
        if threads == "auto"
        else int(threads)
    )
    with ExitStack() as stack:
        tempDirPath = Path(
            stack.enter_context(
                tempfile.TemporaryDirectory(prefix="rocco_ccounts_idx_")
            )
        )
        preparedSpecs = [
            _prepareSourceSpecForReader(spec, idx, tempDirPath, resolvedThreads)
            for idx, spec in enumerate(specList)
        ]
        reader = stack.enter_context(
            ccounts.openSources(
                preparedSpecs,
                grid,
                threads=resolvedThreads,
                dtype=dtype,
            )
        )
        yield reader


@contextmanager
def openCcountsReader(
    config: RoccoConfig,
    chromSizes: Mapping[str, int] | None = None,
) -> Iterator[ccounts.Reader]:
    """Open a ccounts.Reader for a validated RoccoConfig and clean up temp indices on exit."""
    resolvedChromSizes = (
        dict(chromSizes)
        if chromSizes is not None
        else dict(config.genomeParams.chromSizes)
    )
    specs = buildSourceSpecs(config)
    dtype = "float32" if config.countingParams.lowMemory else "float64"
    with openSourceSpecsReader(
        specs,
        resolvedChromSizes,
        binSizeBP=config.countingParams.intervalSizeBP,
        threads=config.countingParams.threads,
        dtype=dtype,
    ) as reader:
        yield reader


def _buildBlacklistMask(
    intervalsVec: np.ndarray,
    binSizeBP: int,
    chromLen: int,
    chromBlacklist: Sequence[tuple[int, int]] | None,
) -> np.ndarray:
    nBins = int(intervalsVec.size)
    maskVec = np.zeros(nBins, dtype=bool)
    if nBins == 0 or not chromBlacklist:
        return maskVec

    origin = int(intervalsVec[0])
    step = int(binSizeBP)
    for startRaw, endRaw in chromBlacklist:
        start = max(0, int(startRaw))
        end = min(int(chromLen), int(endRaw))
        if end <= start:
            continue
        k0 = max(0, min(nBins, (start - origin) // step))
        k1 = max(0, min(nBins, (end - origin + step - 1) // step))
        if k1 > k0:
            maskVec[k0:k1] = True
    return maskVec


def _scaleNormalization(
    normalization: ccounts.Normalization,
    scaleFactor: float,
) -> ccounts.Normalization:
    scale = float(scaleFactor)
    if scale == 1.0:
        return normalization
    return ccounts.Normalization(
        normalization.sampleIDs,
        normalization.sourceFactors * scale,
        normalization.widthRules,
        normalization.units,
        normalization.grid,
        normalization.method,
        normalization.records,
    )


def _estimateSizeFactorNormalization(
    reader: ccounts.Reader,
    usedChroms: Sequence[str],
    chromSizes: Mapping[str, int],
    blacklistRanges: Mapping[str, Sequence[tuple[int, int]]] | None,
    scaleFactor: float,
) -> tuple[ccounts.Normalization, dict[str, Any]]:
    binSizeBP = int(reader.grid.binSizeBP)
    chunkStepBP = _MAX_DIRECT_READ_BINS * binSizeBP
    collectedBlocks: list[np.ndarray] = []
    collectedEligible = 0

    for chrom in usedChroms:
        if collectedEligible >= _SF_TARGET_ELIGIBLE_BINS:
            break
        chromLen = int(chromSizes[chrom])
        ranges: list[tuple[int, int]] = []
        for sampleID in reader.sampleIDs:
            try:
                start, end = reader.chromRange(sampleID, chrom)
            except ccounts.exceptions.SourceError:
                continue
            if end > start:
                ranges.append((int(start), int(end)))
        if not ranges:
            continue
        startBP = (min(s for s, _ in ranges) // binSizeBP) * binSizeBP
        endBP = min(
            chromLen,
            ((max(e for _, e in ranges) + binSizeBP - 1) // binSizeBP) * binSizeBP,
        )
        if endBP <= startBP:
            continue

        # thin non-blacklisted >= 1 bins in true genomic bin coordinates across chunks
        nextValidGlobalBin = 0
        chromBlacklist = (blacklistRanges or {}).get(chrom, ())
        for chunkStart in range(startBP, endBP, chunkStepBP):
            chunkEnd = min(endBP, chunkStart + chunkStepBP)
            block = reader.readRegion(chrom, chunkStart, chunkEnd)
            nChunkBins = int(block.values.shape[1])
            intervalsVec = chunkStart + np.arange(nChunkBins, dtype=np.int64) * binSizeBP
            blMask = _buildBlacklistMask(
                intervalsVec,
                binSizeBP,
                chromLen,
                chromBlacklist,
            )
            valsMat = np.asarray(block.values, dtype=np.float64)
            eligibleLocalVec = np.flatnonzero((~blMask) & np.all(valsMat >= 1.0, axis=0))
            if eligibleLocalVec.size == 0:
                continue

            chunkOffset = (chunkStart - startBP) // binSizeBP
            selectedLocal: list[int] = []
            for localIdx in eligibleLocalVec.tolist():
                globalIdx = chunkOffset + localIdx
                if globalIdx >= nextValidGlobalBin:
                    selectedLocal.append(localIdx)
                    nextValidGlobalBin = globalIdx + _SF_MIN_REF_DIST
            if not selectedLocal:
                continue

            collectedBlocks.append(valsMat[:, selectedLocal])
            collectedEligible += len(selectedLocal)
            if collectedEligible >= _SF_TARGET_ELIGIBLE_BINS:
                break

    if not collectedBlocks:
        raise ValueError(
            "No non-blacklisted bins with >= 1.0 count across all samples were available for SF normalization"
        )
    sampleMat = np.concatenate(collectedBlocks, axis=1)
    if sampleMat.shape[1] > _SF_TARGET_ELIGIBLE_BINS:
        sampleMat = sampleMat[:, :_SF_TARGET_ELIGIBLE_BINS]
    # columns are already spaced by _SF_MIN_REF_DIST in genomic coordinates
    factorsVec = ccounts.estimateSizeFactors(sampleMat, minRefDist=1)
    norm = ccounts.Normalization.fromFactors(
        reader.sampleIDs,
        factorsVec * float(scaleFactor),
    )
    meta = {
        "method": "SF",
        "usedChromosomes": tuple(usedChroms),
        "scaleFactor": float(scaleFactor),
        "sampledBins": int(sampleMat.shape[1]),
        "sourceFactors": norm.sourceFactors.tolist(),
    }
    return norm, meta


def buildNormalization(
    reader: ccounts.Reader,
    config: RoccoConfig,
    chromSizes: Mapping[str, int],
    blacklistRanges: Mapping[str, Sequence[tuple[int, int]]] | None = None,
) -> tuple[ccounts.Normalization | None, dict[str, Any]]:
    """Build a ccounts.Normalization object over the shared normalization territory."""
    counting = config.countingParams
    normMethod = counting.normMethod
    scaleFactor = float(counting.scaleFactor)

    if config.inputParams.trackRole == "prescored" or normMethod == "NONE":
        return None, {
            "method": "NONE",
            "scaleFactor": scaleFactor,
            "usedChromosomes": (),
        }

    normChroms = list(config.genomeParams.normalizationChromosomes)
    if not normChroms:
        raise ValueError(
            "No normalization chromosomes remain after applying `genomeParams.excludeForNorm`"
        )
    territory = reader.commonFeatureTerritory(chromosomes=normChroms)
    usedChroms = tuple(territory["usedChromosomes"])
    if not usedChroms:
        raise ValueError(
            "No normalization chromosomes are shared by the input sources and requested territory"
        )
    if set(usedChroms) != set(normChroms):
        logger.info(
            "Normalization territory restricted to shared contigs: used=%d of %d requested",
            len(usedChroms),
            len(normChroms),
        )

    if normMethod == "SF":
        return _estimateSizeFactorNormalization(
            reader,
            usedChroms,
            chromSizes,
            blacklistRanges,
            scaleFactor,
        )

    totals = reader.libraryTotals(chromosomes=usedChroms)
    for sampleID, record in totals.records.items():
        if record.get("selectedCellCount") == 0:
            raise ValueError(
                f"Sample {sampleID!r} matched 0 cells after applying barcode/group selection"
            )
        eventMass = record.get("eventMass")
        if eventMass is None or not np.isfinite(float(eventMass)) or float(eventMass) <= 0.0:
            raise ValueError(
                f"Sample {sampleID!r} has zero post-filter count mass over normalization chromosomes"
            )
        if normMethod == "RPGC" and record.get("countMode") == "coverage":
            spanBP = record.get("spanBP")
            if spanBP is None or not np.isfinite(float(spanBP)) or float(spanBP) <= 0.0:
                raise ValueError(
                    f"Sample {sampleID!r} has zero coverage span over normalization chromosomes"
                )
    if normMethod == "RPGC":
        egsBP = int(config.genomeParams.effectiveGenomeSizeBP)
        norm = ccounts.Normalization.fromTotals(
            totals,
            method="RPGC",
            effectiveGenomeSizeBP=egsBP,
            effectiveGenomeSizeChromosomes=usedChroms,
        )
    else:
        norm = ccounts.Normalization.fromTotals(totals, method=normMethod)

    norm = _scaleNormalization(norm, scaleFactor)
    meta = {
        "method": normMethod,
        "usedChromosomes": usedChroms,
        "scaleFactor": scaleFactor,
        "effectiveGenomeSizeBP": (
            int(config.genomeParams.effectiveGenomeSizeBP)
            if normMethod == "RPGC"
            else None
        ),
        "sourceFactors": norm.sourceFactors.tolist(),
    }
    return norm, meta


def readChromosomeTrack(
    reader: ccounts.Reader,
    normalization: ccounts.Normalization | None,
    chrom: str,
    chromSizes: Mapping[str, int],
    blacklistRanges: Mapping[str, Sequence[tuple[int, int]]] | None = None,
    *,
    scaleFactor: float = 1.0,
    lowMemory: bool = False,
    retainRawCounts: bool = False,
) -> dict[str, Any] | None:
    """Read, normalize, and blacklist-mask one chromosome track from a ccounts.Reader."""
    if chrom not in chromSizes or chrom not in reader.grid.chromosomeSizes:
        logger.warning("Skipping %s: chromosome not in grid", chrom)
        return None

    # guard against missing H5AD var contigs or absent BAM contigs before calling chromRange
    territory = reader.commonFeatureTerritory(chromosomes=[chrom])
    if chrom not in territory["usedChromosomes"]:
        logger.warning(
            "Skipping %s: absent from one or more input sources", chrom
        )
        return None

    chromLen = int(chromSizes[chrom])
    binSizeBP = int(reader.grid.binSizeBP)
    validRanges: list[tuple[int, int]] = []
    for sampleID in reader.sampleIDs:
        try:
            start, end = reader.chromRange(sampleID, chrom)
        except ccounts.exceptions.SourceError:
            logger.warning(
                "Skipping %s: source %s has no feature range", chrom, sampleID
            )
            return None
        if int(end) > int(start):
            validRanges.append((int(start), int(end)))

    if not validRanges:
        logger.warning("Skipping %s: no data found in any input source", chrom)
        return None

    rawStart = min(s for s, _ in validRanges)
    rawEnd = max(e for _, e in validRanges)
    startBP = (rawStart // binSizeBP) * binSizeBP
    endBP = min(chromLen, ((rawEnd + binSizeBP - 1) // binSizeBP) * binSizeBP)
    if endBP <= startBP:
        logger.warning("Skipping %s: snapped interval is empty", chrom)
        return None

    nBins = (endBP - startBP + binSizeBP - 1) // binSizeBP
    nSamples = len(reader.sampleIDs)
    normDtype = np.float32 if lowMemory else np.float64
    rawDtype = np.float32
    scale = float(scaleFactor)

    if nBins <= _MAX_DIRECT_READ_BINS:
        block = reader.readRegion(chrom, startBP, endBP)
        rawMat = block.values.astype(rawDtype, copy=True) if retainRawCounts else None
        if normalization is not None:
            appliedMat = normalization.apply(block)
            normMat = appliedMat.astype(normDtype, copy=False)
            sampleMultipliersVec = np.asarray(
                [
                    normalization.multipliers(block, sampleID=sampleID)
                    for sampleID in reader.sampleIDs
                ],
                dtype=np.float64,
            )
        else:
            normMat = block.values.astype(normDtype, copy=True)
            if scale != 1.0:
                normMat *= normDtype(scale)
            sampleMultipliersVec = np.full(nSamples, scale, dtype=np.float64)
    else:
        normMat = np.empty((nSamples, nBins), dtype=normDtype)
        rawMat = (
            np.empty((nSamples, nBins), dtype=rawDtype) if retainRawCounts else None
        )
        sampleMultipliersVec = None
        chunkStepBP = _MAX_DIRECT_READ_BINS * binSizeBP
        for chunkStart in range(startBP, endBP, chunkStepBP):
            chunkEnd = min(endBP, chunkStart + chunkStepBP)
            block = reader.readRegion(chrom, chunkStart, chunkEnd)
            dstStart = (chunkStart - startBP) // binSizeBP
            dstEnd = dstStart + int(block.values.shape[1])

            if rawMat is not None:
                rawMat[:, dstStart:dstEnd] = block.values.astype(
                    rawDtype, copy=False
                )
            if normalization is not None:
                appliedMat = normalization.apply(block)
                normMat[:, dstStart:dstEnd] = appliedMat.astype(
                    normDtype, copy=False
                )
                if sampleMultipliersVec is None:
                    sampleMultipliersVec = np.asarray(
                        [
                            normalization.multipliers(block, sampleID=sampleID)
                            for sampleID in reader.sampleIDs
                        ],
                        dtype=np.float64,
                    )
            else:
                sliceMat = block.values.astype(normDtype, copy=True)
                if scale != 1.0:
                    sliceMat *= normDtype(scale)
                normMat[:, dstStart:dstEnd] = sliceMat
                if sampleMultipliersVec is None:
                    sampleMultipliersVec = np.full(nSamples, scale, dtype=np.float64)
        if sampleMultipliersVec is None:
            return None

    intervalsVec = startBP + np.arange(nBins, dtype=np.int64) * binSizeBP
    blacklistMaskVec = _buildBlacklistMask(
        intervalsVec,
        binSizeBP,
        chromLen,
        (blacklistRanges or {}).get(chrom, ()),
    )
    if np.all(blacklistMaskVec):
        logger.warning(
            "Skipping %s: all %d bins are masked by blacklist",
            chrom,
            nBins,
        )
        return None
    if np.any(blacklistMaskVec):
        normMat[:, blacklistMaskVec] = 0.0
        if rawMat is not None:
            rawMat[:, blacklistMaskVec] = 0.0

    return {
        "intervals": intervalsVec,
        "normMatrix": normMat,
        "rawMatrix": rawMat,
        "sampleMultipliers": sampleMultipliersVec,
        "blacklistMask": blacklistMaskVec,
        "binSizeBP": binSizeBP,
        "startBP": startBP,
        "endBP": endBP,
    }


def _mergeExclusionIntervals(
    intervals: Sequence[tuple[int, int]],
    chromLen: int,
) -> list[tuple[int, int]]:
    clamped: list[tuple[int, int]] = []
    limit = int(chromLen)
    for startRaw, endRaw in intervals:
        start = max(0, int(startRaw))
        end = min(limit, int(endRaw))
        if end > start:
            clamped.append((start, end))
    if not clamped:
        return []
    clamped.sort()
    merged: list[tuple[int, int]] = []
    for start, end in clamped:
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    return merged


def _unmaskedSpans(
    chromLen: int,
    exclusions: Sequence[tuple[int, int]],
) -> list[tuple[int, int]]:
    spans: list[tuple[int, int]] = []
    cursor = 0
    limit = int(chromLen)
    for left, right in exclusions:
        if left > cursor:
            spans.append((cursor, int(left)))
        if right > cursor:
            cursor = int(right)
    if limit > cursor:
        spans.append((cursor, limit))
    return spans


def _matchedCcountsAssembly(chromSizes: Mapping[str, int]) -> str | None:
    matches = [
        assembly
        for assembly, sizes in ccounts.assemblyChromosomeSizes.items()
        if all(
            sizes.get(chrom) == int(length)
            for chrom, length in chromSizes.items()
        )
    ]
    return matches[0] if len(matches) == 1 else None


def _minimumLengthScaleBlockBP(
    method: str,
    binSizeBP: int,
    scaleStartBP: int | None,
) -> int:
    step = int(binSizeBP)
    if method == "dob":
        lowerBP = max(4 * step, 0 if scaleStartBP is None else int(scaleStartBP))
        minBins = (lowerBP + step - 1) // step
        if minBins % 2 == 1:
            minBins += 1
        return 3 * minBins * step
    lowerBP = max(3 * step, 0 if scaleStartBP is None else int(scaleStartBP))
    minBins = (lowerBP + step - 1) // step
    if minBins % 2 == 0:
        minBins += 1
    return max(minBins * step, lowerBP)


def _resolveLengthScaleGrid(
    method: str,
    binSizeBP: int,
    requestedBlockWidthBP: int,
    maxUnmaskedSpanBP: int,
    scaleStartBP: int | None = _DEFAULT_SCALE_START_BP,
) -> tuple[int, int | None, int] | None:
    step = int(binSizeBP)
    maxUsableBP = (int(maxUnmaskedSpanBP) // step) * step
    if maxUsableBP <= 0:
        return None

    effScaleStartBP: int | None = scaleStartBP
    minBlockBP = _minimumLengthScaleBlockBP(method, step, effScaleStartBP)
    if maxUsableBP < minBlockBP and effScaleStartBP is not None:
        effScaleStartBP = None
        minBlockBP = _minimumLengthScaleBlockBP(method, step, None)
    if maxUsableBP < minBlockBP:
        return None

    reqSnappedBP = max(minBlockBP, (int(requestedBlockWidthBP) // step) * step)
    if reqSnappedBP <= maxUsableBP:
        blockWidthBP = reqSnappedBP
    elif maxUsableBP >= 2 * minBlockBP:
        # halve short-chrom block width so multiple block starts remain eligible for IJ CIs
        blockWidthBP = max(minBlockBP, ((maxUsableBP // 2) // step) * step)
    else:
        blockWidthBP = maxUsableBP

    if effScaleStartBP is not None and effScaleStartBP > blockWidthBP:
        effScaleStartBP = None
        minBlockBP = _minimumLengthScaleBlockBP(method, step, None)
        if blockWidthBP < minBlockBP:
            return None
    return int(blockWidthBP), effScaleStartBP, int(minBlockBP)


def _compactSampleLengthScale(sampleResult: Mapping[str, Any]) -> dict[str, Any]:
    keepKeys = (
        "sampleID",
        "status",
        "scaleBP",
        "logScale",
        "logSE",
        "CILowerBP",
        "CIUpperBP",
        "CIStatus",
        "totalEvents",
        "analyzedBP",
        "meanEventsPerBin",
        "positiveScaleCount",
        "activeBlockCount",
        "logSD",
        "q25BP",
        "q50BP",
        "q75BP",
        "q90BP",
        "peakWidthBP",
        "excessCV2",
        "signalZScore",
        "coveredBP",
        "coveredFraction",
        "supportedBinCount",
        "supportedBlockCount",
        "lowerGridLimited",
        "upperGridLimited",
        "upperGridFraction",
    )
    return {key: sampleResult[key] for key in keepKeys if key in sampleResult}


def _summarizeCcountsLengthScale(
    rawResult: Mapping[str, Any] | None,
    *,
    intervalBP: int,
    method: str,
    blockWidthBP: int,
    binSizeBP: int,
    sampleCount: int,
    fallbackReason: str | None = None,
) -> dict[str, Any]:
    step = max(int(intervalBP), 1)
    if rawResult is not None:
        rawScale = rawResult.get("scaleBP")
        status = str(rawResult.get("status", "fallback"))
        hasValidScale = (
            status == "estimated"
            and rawScale is not None
            and np.isfinite(float(rawScale))
            and float(rawScale) > 0.0
        )
    else:
        rawScale = None
        status = "fallback"
        hasValidScale = False

    if hasValidScale and rawResult is not None:
        usedFallback = False
        reason = None
        scaleBP = float(rawScale)
        ciLower = rawResult.get("CILowerBP")
        ciUpper = rawResult.get("CIUpperBP")
        if (
            ciUpper is not None
            and np.isfinite(float(ciUpper))
            and float(ciUpper) > 0.0
        ):
            # cap noise-inflated IJ upper bounds while keeping tight signal CIs intact
            maxCapBP = max(
                scaleBP,
                min(float(blockWidthBP), _MAX_CI_SCALE_MULTIPLIER * scaleBP),
            )
            workingSpanBP = float(max(scaleBP, min(float(ciUpper), maxCapBP)))
        else:
            workingSpanBP = scaleBP
        workingSpanBP = float(max(float(step), workingSpanBP))
        workingSpanIntervals = max(1, int(math.ceil(workingSpanBP / float(step))))
        settings = rawResult.get("settings") or {}
        sampledBlocks = int(settings.get("sampledBlockCount", 0))
        resolvedBlockWidthBP = int(settings.get("blockWidthBP", blockWidthBP))
        resolvedBinSizeBP = int(settings.get("binSizeBP", binSizeBP))
        sampleSummaries = [
            _compactSampleLengthScale(entry)
            for entry in rawResult.get("sampleResults", ())
        ]
        return {
            "method": str(settings.get("method", method)),
            "status": status,
            "usedFallback": usedFallback,
            "fallbackReason": reason,
            "scaleBP": scaleBP,
            "rawScaleBP": scaleBP,
            "logScale": (
                None
                if rawResult.get("logScale") is None
                else float(rawResult["logScale"])
            ),
            "logSE": (
                None if rawResult.get("logSE") is None else float(rawResult["logSE"])
            ),
            "CILowerBP": None if ciLower is None else float(ciLower),
            "CIUpperBP": None if ciUpper is None else float(ciUpper),
            "CIStatus": rawResult.get("CIStatus"),
            "workingSpanBP": workingSpanBP,
            "workingSpanIntervals": workingSpanIntervals,
            "sampledBlockCount": sampledBlocks,
            "blockWidthBP": resolvedBlockWidthBP,
            "binSizeBP": resolvedBinSizeBP,
            "sampleCount": int(rawResult.get("sampleCount", sampleCount)),
            "definedSampleCount": int(rawResult.get("definedSampleCount", 0)),
            "runtimeSeconds": float(rawResult.get("runtimeSeconds", 0.0)),
            "sampleResults": sampleSummaries,
        }

    reason = fallbackReason if fallbackReason is not None else status
    workingSpanBP = float(max(float(step), _FALLBACK_WORKING_SPAN_BP))
    workingSpanIntervals = max(1, int(math.ceil(workingSpanBP / float(step))))
    settings = (rawResult.get("settings") or {}) if rawResult is not None else {}
    sampleSummaries = (
        [_compactSampleLengthScale(entry) for entry in rawResult.get("sampleResults", ())]
        if rawResult is not None
        else []
    )
    return {
        "method": str(settings.get("method", method)),
        "status": status,
        "usedFallback": True,
        "fallbackReason": str(reason),
        "scaleBP": float(_FALLBACK_LENGTH_SCALE_BP),
        "rawScaleBP": None,
        "logScale": None,
        "logSE": None,
        "CILowerBP": None,
        "CIUpperBP": None,
        "CIStatus": rawResult.get("CIStatus") if rawResult is not None else None,
        "workingSpanBP": workingSpanBP,
        "workingSpanIntervals": workingSpanIntervals,
        "sampledBlockCount": int(settings.get("sampledBlockCount", 0)),
        "blockWidthBP": int(settings.get("blockWidthBP", blockWidthBP)),
        "binSizeBP": int(settings.get("binSizeBP", binSizeBP)),
        "sampleCount": int(
            rawResult.get("sampleCount", sampleCount)
            if rawResult is not None
            else sampleCount
        ),
        "definedSampleCount": int(
            rawResult.get("definedSampleCount", 0) if rawResult is not None else 0
        ),
        "runtimeSeconds": float(
            rawResult.get("runtimeSeconds", 0.0) if rawResult is not None else 0.0
        ),
        "sampleResults": sampleSummaries,
    }


def _providedLengthScaleSummary(
    lengthScaleBP: int,
    *,
    intervalBP: int,
    sampleCount: int,
) -> dict[str, Any]:
    step = max(int(intervalBP), 1)
    scaleBP = float(int(lengthScaleBP))
    workingSpanBP = float(max(float(step), scaleBP))
    workingSpanIntervals = max(1, int(math.ceil(workingSpanBP / float(step))))
    return {
        "method": "provided",
        "status": "provided",
        "usedFallback": False,
        "fallbackReason": None,
        "scaleBP": scaleBP,
        "rawScaleBP": scaleBP,
        "logScale": float(math.log(scaleBP)),
        "logSE": None,
        "CILowerBP": None,
        "CIUpperBP": None,
        "CIStatus": None,
        "workingSpanBP": workingSpanBP,
        "workingSpanIntervals": workingSpanIntervals,
        "sampledBlockCount": 0,
        "blockWidthBP": 0,
        "binSizeBP": step,
        "sampleCount": int(sampleCount),
        "definedSampleCount": int(sampleCount),
        "runtimeSeconds": 0.0,
        "sampleResults": [],
    }


def _buildLengthScaleOptions(
    baseOptions: Mapping[str, Any],
    *,
    binSizeBP: int | None,
    effectiveBinSizeBP: int,
    blockCount: int,
    blockWidthBP: int,
    scaleStartBP: int | None,
) -> ccounts.LengthScaleOptions:
    optDict = dict(baseOptions)
    optDict["binSizeBP"] = binSizeBP
    optDict["blockCount"] = max(1, int(blockCount))
    optDict["blockWidthBP"] = int(blockWidthBP)
    optDict["scaleStartBP"] = scaleStartBP
    if (
        optDict.get("scaleEndBP") is not None
        and scaleStartBP is not None
        and int(optDict["scaleEndBP"]) < int(scaleStartBP)
    ):
        optDict["scaleEndBP"] = int(blockWidthBP)
    if optDict.get("method") == "music" and optDict.get("backgroundWindowBP") is not None:
        optDict["backgroundWindowBP"] = max(
            int(optDict["backgroundWindowBP"]),
            int(effectiveBinSizeBP),
        )
    return ccounts.LengthScaleOptions(**optDict)


def _coveredRangeFullyBlacklisted(
    startBP: int,
    endBP: int,
    binSizeBP: int,
    chromLen: int,
    chromBlacklist: Sequence[tuple[int, int]] | None,
) -> bool:
    if not chromBlacklist or endBP <= startBP:
        return False
    nBins = (endBP - startBP + binSizeBP - 1) // binSizeBP
    if nBins <= 0:
        return True
    snapped: list[tuple[int, int]] = []
    for startRaw, endRaw in chromBlacklist:
        start = max(0, int(startRaw))
        end = min(int(chromLen), int(endRaw))
        if end <= start:
            continue
        k0 = max(0, min(nBins, (start - startBP) // binSizeBP))
        k1 = max(0, min(nBins, (end - startBP + binSizeBP - 1) // binSizeBP))
        if k1 > k0:
            snapped.append((k0, k1))
    merged = _mergeExclusionIntervals(snapped, nBins)
    return len(merged) == 1 and merged[0][0] == 0 and merged[0][1] >= nBins


def estimateLengthScale(
    reader: ccounts.Reader,
    config: RoccoConfig,
    chromSizes: Mapping[str, int] | None = None,
    blacklistRanges: Mapping[str, Sequence[tuple[int, int]]] | None = None,
    *,
    chromosomes: Sequence[str] | None = None,
    coveredRanges: Mapping[str, tuple[int, int]] | None = None,
) -> dict[str, Any]:
    """Estimate feature length scale and dependence span from count inputs via ccounts."""
    peakCfg = config.peakParams
    intervalBP = int(reader.grid.binSizeBP)
    nSamples = len(reader.sampleIDs)

    if peakCfg.lengthScaleBP is not None:
        return _providedLengthScaleSummary(
            peakCfg.lengthScaleBP,
            intervalBP=intervalBP,
            sampleCount=nSamples,
        )

    baseOptions = dict(peakCfg.lengthScaleOptions)
    method = str(baseOptions["method"])
    requestedBlockCount = int(baseOptions["blockCount"])
    requestedBlockWidthBP = int(baseOptions["blockWidthBP"])
    configuredScaleStartBP = baseOptions.get("scaleStartBP")

    if chromosomes is None:
        territory = reader.commonFeatureTerritory(
            chromosomes=list(config.genomeParams.chromosomes)
        )
        candidateChroms = [
            chrom
            for chrom in territory["usedChromosomes"]
            if chrom in reader.grid.chromosomeSizes
        ]
    else:
        candidateChroms = [
            chrom for chrom in chromosomes if chrom in reader.grid.chromosomeSizes
        ]

    if not candidateChroms:
        return _summarizeCcountsLengthScale(
            None,
            intervalBP=intervalBP,
            method=method,
            blockWidthBP=requestedBlockWidthBP,
            binSizeBP=intervalBP,
            sampleCount=nSamples,
            fallbackReason="no_shared_chromosomes",
        )

    hasH5AD = any(sample.sourceKind == "H5AD" for sample in config.inputParams.samples)
    hasBinnedSource = any(
        sample.sourceKind in {"H5AD", "BEDGRAPH"}
        for sample in config.inputParams.samples
    )
    configuredBinSizeBP = baseOptions.get("binSizeBP")
    if hasH5AD and configuredBinSizeBP not in (None, intervalBP):
        logger.warning(
            "H5AD counts cannot be rebinned; using intervalSizeBP=%d instead of lengthScaleOptions.binSizeBP=%d",
            intervalBP,
            int(configuredBinSizeBP),
        )
        explicitBinSizeBP: int | None = intervalBP
        effectiveBinSizeBP = intervalBP
    elif hasBinnedSource:
        explicitBinSizeBP = intervalBP if configuredBinSizeBP is None else int(configuredBinSizeBP)
        effectiveBinSizeBP = explicitBinSizeBP
    elif configuredBinSizeBP is not None:
        explicitBinSizeBP = int(configuredBinSizeBP)
        effectiveBinSizeBP = explicitBinSizeBP
    else:
        explicitBinSizeBP = None
        effectiveBinSizeBP = _CCOUNTS_DEFAULT_LENGTH_SCALE_BIN_BP

    def _resolveCoveredForChroms(
        chromList: Sequence[str],
    ) -> dict[str, tuple[int, int]]:
        out: dict[str, tuple[int, int]] = {}
        for chrom in chromList:
            chromLen = int(reader.grid.chromosomeSizes[chrom])
            if coveredRanges is not None and chrom in coveredRanges:
                startBP, endBP = coveredRanges[chrom]
                startBP = max(0, min(chromLen, int(startBP)))
                endBP = max(0, min(chromLen, int(endBP)))
            else:
                ranges: list[tuple[int, int]] = []
                missingSample = False
                for sampleID in reader.sampleIDs:
                    try:
                        startRaw, endRaw = reader.chromRange(sampleID, chrom)
                    except ccounts.exceptions.SourceError:
                        missingSample = True
                        break
                    if int(endRaw) > int(startRaw):
                        ranges.append((int(startRaw), int(endRaw)))
                if missingSample or not ranges:
                    continue
                startBP = (min(s for s, _ in ranges) // intervalBP) * intervalBP
                endBP = min(
                    chromLen,
                    ((max(e for _, e in ranges) + intervalBP - 1) // intervalBP)
                    * intervalBP,
                )
            if endBP <= startBP:
                continue
            blEntries = blacklistRanges.get(chrom) if blacklistRanges else None
            if _coveredRangeFullyBlacklisted(
                startBP, endBP, intervalBP, chromLen, blEntries
            ):
                continue
            out[chrom] = (startBP, endBP)
        return out

    # check non-excluded contigs for usable unmasked coverage before falling back to excludeForNorm
    excludeForNorm = set(config.genomeParams.excludeForNorm)
    primaryChroms = [c for c in candidateChroms if c not in excludeForNorm]
    fallbackChroms = [c for c in candidateChroms if c in excludeForNorm]
    resolvedCovered = _resolveCoveredForChroms(primaryChroms)
    if not resolvedCovered and fallbackChroms:
        resolvedCovered = _resolveCoveredForChroms(fallbackChroms)

    if not resolvedCovered:
        return _summarizeCcountsLengthScale(
            None,
            intervalBP=intervalBP,
            method=method,
            blockWidthBP=requestedBlockWidthBP,
            binSizeBP=effectiveBinSizeBP,
            sampleCount=nSamples,
            fallbackReason="no_covered_regions",
        )

    matchedAssembly = _matchedCcountsAssembly(reader.grid.chromosomeSizes)
    assemblyBL = (
        ccounts.assemblyBlacklistRanges.get(matchedAssembly, {})
        if matchedAssembly is not None
        else {}
    )

    excludeRanges: dict[str, list[tuple[int, int]]] = {}
    spansByChrom: dict[str, list[tuple[int, int]]] = {}
    for chrom, chromLenRaw in reader.grid.chromosomeSizes.items():
        chromLen = int(chromLenRaw)
        if chrom not in resolvedCovered:
            excludeRanges[chrom] = [(0, chromLen)]
            continue
        startBP, endBP = resolvedCovered[chrom]
        rawIntervals: list[tuple[int, int]] = []
        if startBP > 0:
            rawIntervals.append((0, startBP))
        if blacklistRanges and chrom in blacklistRanges:
            rawIntervals.extend(blacklistRanges[chrom])
        if endBP < chromLen:
            rawIntervals.append((endBP, chromLen))
        merged = _mergeExclusionIntervals(rawIntervals, chromLen)
        if merged:
            excludeRanges[chrom] = merged

        # include built-in assembly blacklist when estimating available span width
        effectiveExcl = _mergeExclusionIntervals(
            [*merged, *assemblyBL.get(chrom, ())],
            chromLen,
        )
        spans = _unmaskedSpans(chromLen, effectiveExcl)
        if spans:
            spansByChrom[chrom] = spans

    maxUnmaskedSpanBP = max(
        (end - start for spans in spansByChrom.values() for start, end in spans),
        default=0,
    )
    gridChoice = _resolveLengthScaleGrid(
        method,
        effectiveBinSizeBP,
        requestedBlockWidthBP,
        maxUnmaskedSpanBP,
        scaleStartBP=configuredScaleStartBP,
    )
    if (
        gridChoice is None
        and not hasBinnedSource
        and configuredBinSizeBP is None
        and intervalBP < effectiveBinSizeBP
    ):
        explicitBinSizeBP = intervalBP
        effectiveBinSizeBP = intervalBP
        gridChoice = _resolveLengthScaleGrid(
            method,
            effectiveBinSizeBP,
            requestedBlockWidthBP,
            maxUnmaskedSpanBP,
            scaleStartBP=configuredScaleStartBP,
        )

    if gridChoice is None:
        return _summarizeCcountsLengthScale(
            None,
            intervalBP=intervalBP,
            method=method,
            blockWidthBP=requestedBlockWidthBP,
            binSizeBP=effectiveBinSizeBP,
            sampleCount=nSamples,
            fallbackReason="insufficient_unmasked_span",
        )

    blockWidthBP, scaleStartBP, minBlockBP = gridChoice

    def _eligibleStartCount(widthBP: int) -> int:
        total = 0
        for spans in spansByChrom.values():
            for spanStart, spanEnd in spans:
                first = (spanStart + effectiveBinSizeBP - 1) // effectiveBinSizeBP
                stop = (spanEnd - widthBP) // effectiveBinSizeBP + 1
                if stop > first:
                    total += stop - first
        return total

    while True:
        eligibleStarts = _eligibleStartCount(blockWidthBP)
        effectiveBlockCount = (
            min(requestedBlockCount, eligibleStarts)
            if eligibleStarts > 0
            else requestedBlockCount
        )
        options = _buildLengthScaleOptions(
            baseOptions,
            binSizeBP=explicitBinSizeBP,
            effectiveBinSizeBP=effectiveBinSizeBP,
            blockCount=effectiveBlockCount,
            blockWidthBP=blockWidthBP,
            scaleStartBP=scaleStartBP,
        )
        try:
            rawResult = reader.estimateLengthScale(
                options=options,
                excludeRanges=excludeRanges,
            )
            return _summarizeCcountsLengthScale(
                rawResult,
                intervalBP=intervalBP,
                method=method,
                blockWidthBP=blockWidthBP,
                binSizeBP=effectiveBinSizeBP,
                sampleCount=nSamples,
            )
        except ccounts.exceptions.EstimateError:
            # built-in assembly gaps can split spans below blockWidthBP on targeted inputs
            nextWidthBP = ((blockWidthBP // 2) // effectiveBinSizeBP) * effectiveBinSizeBP
            if nextWidthBP < minBlockBP and scaleStartBP is not None:
                scaleStartBP = None
                minBlockBP = _minimumLengthScaleBlockBP(
                    method, effectiveBinSizeBP, None
                )
            if nextWidthBP < minBlockBP and blockWidthBP > minBlockBP:
                nextWidthBP = minBlockBP
            if nextWidthBP < minBlockBP or nextWidthBP >= blockWidthBP:
                logger.warning(
                    "ccounts length-scale estimation lacked eligible blocks; using fallback"
                )
                return _summarizeCcountsLengthScale(
                    None,
                    intervalBP=intervalBP,
                    method=method,
                    blockWidthBP=blockWidthBP,
                    binSizeBP=effectiveBinSizeBP,
                    sampleCount=nSamples,
                    fallbackReason="insufficient_eligible_blocks",
                )
            blockWidthBP = nextWidthBP
            if scaleStartBP is not None and scaleStartBP > blockWidthBP:
                scaleStartBP = None
                minBlockBP = _minimumLengthScaleBlockBP(
                    method, effectiveBinSizeBP, None
                )
        except (ccounts.exceptions.CountError, ccounts.exceptions.InputError) as exc:
            logger.warning(
                "ccounts length-scale estimation failed (%s); using fallback",
                exc,
            )
            return _summarizeCcountsLengthScale(
                None,
                intervalBP=intervalBP,
                method=method,
                blockWidthBP=blockWidthBP,
                binSizeBP=effectiveBinSizeBP,
                sampleCount=nSamples,
                fallbackReason=type(exc).__name__,
            )


def estimateLengthScaleFromTracks(
    chromTracks: Mapping[str, tuple[np.ndarray, np.ndarray]],
    *,
    binSizeBP: int,
    sampleIDs: Sequence[str],
    config: RoccoConfig,
) -> dict[str, Any]:
    """Estimate feature length scale and dependence span from prescored tracks via ccounts."""
    peakCfg = config.peakParams
    step = max(int(binSizeBP), 1)
    sampleTuple = tuple(str(sid) for sid in sampleIDs)
    nSamples = len(sampleTuple)

    if peakCfg.lengthScaleBP is not None:
        return _providedLengthScaleSummary(
            peakCfg.lengthScaleBP,
            intervalBP=step,
            sampleCount=nSamples,
        )

    baseOptions = dict(peakCfg.lengthScaleOptions)
    method = str(baseOptions["method"])
    requestedBlockCount = int(baseOptions["blockCount"])
    requestedBlockWidthBP = int(baseOptions["blockWidthBP"])
    configuredScaleStartBP = baseOptions.get("scaleStartBP")
    randomSeed = int(baseOptions["randomSeed"])
    if baseOptions.get("binSizeBP") not in (None, step):
        logger.warning(
            "Prescored BEDGRAPH tracks cannot be rebinned; using intervalSizeBP=%d instead of lengthScaleOptions.binSizeBP=%d",
            step,
            int(baseOptions["binSizeBP"]),
        )

    excludeForNorm = set(config.genomeParams.excludeForNorm)
    primaryChroms = [c for c in chromTracks if c not in excludeForNorm]
    fallbackChroms = [c for c in chromTracks if c in excludeForNorm]

    if (not primaryChroms and not fallbackChroms) or nSamples == 0:
        return _summarizeCcountsLengthScale(
            None,
            intervalBP=step,
            method=method,
            blockWidthBP=requestedBlockWidthBP,
            binSizeBP=step,
            sampleCount=nSamples,
            fallbackReason="no_tracks",
        )

    def _collectTrackRuns(
        chromList: Sequence[str],
    ) -> tuple[
        dict[str, list[tuple[int, int]]],
        int,
        np.ndarray,
        np.ndarray,
        np.ndarray,
    ]:
        collectedRuns: dict[str, list[tuple[int, int]]] = {}
        localMaxRun = 0
        minVec = np.full(nSamples, np.inf, dtype=np.float64)
        maxVec = np.full(nSamples, -np.inf, dtype=np.float64)
        allIntVec = np.ones(nSamples, dtype=bool)
        for chrom in chromList:
            trackMat, blMaskVec = chromTracks[chrom]
            if trackMat.ndim != 2 or trackMat.shape[0] != nSamples:
                raise ValueError(
                    f"Track matrix for {chrom!r} must have shape ({nSamples}, nBins)"
                )
            nBins = int(trackMat.shape[1])
            if nBins == 0:
                continue
            validVec = (~np.asarray(blMaskVec, dtype=bool)) & np.all(
                np.isfinite(trackMat), axis=0
            )
            if not np.any(validVec):
                continue

            validMat = np.asarray(trackMat[:, validVec], dtype=np.float64)
            rowMinVec = np.min(validMat, axis=1)
            rowMaxVec = np.max(validMat, axis=1)
            # skip constant or all-zero contigs so flat tracks do not dilute block sampling or affine bounds
            if not np.any((rowMaxVec - rowMinVec) > 1.0e-12):
                continue

            paddedVec = np.empty(nBins + 2, dtype=np.int8)
            paddedVec[0] = 0
            paddedVec[1 : nBins + 1] = validVec
            paddedVec[nBins + 1] = 0
            edgesVec = np.diff(paddedVec)
            runStartsVec = np.flatnonzero(edgesVec == 1)
            runEndsVec = np.flatnonzero(edgesVec == -1)
            runs = [(int(s), int(e)) for s, e in zip(runStartsVec, runEndsVec) if e > s]
            if not runs:
                continue
            collectedRuns[chrom] = runs
            localMaxRun = max(localMaxRun, max(e - s for s, e in runs))

            minVec = np.minimum(minVec, rowMinVec)
            maxVec = np.maximum(maxVec, rowMaxVec)
            allIntVec &= (minVec >= 0.0) & np.all(
                validMat == np.rint(validMat), axis=1
            )
        return collectedRuns, localMaxRun, minVec, maxVec, allIntVec

    runsByChrom, maxRunBins, sampleMinVec, sampleMaxVec, sampleAllIntVec = (
        _collectTrackRuns(primaryChroms)
    )
    if not runsByChrom and fallbackChroms:
        runsByChrom, maxRunBins, sampleMinVec, sampleMaxVec, sampleAllIntVec = (
            _collectTrackRuns(fallbackChroms)
        )

    gridChoice = _resolveLengthScaleGrid(
        method,
        step,
        requestedBlockWidthBP,
        maxRunBins * step,
        scaleStartBP=configuredScaleStartBP,
    )
    if gridChoice is None:
        return _summarizeCcountsLengthScale(
            None,
            intervalBP=step,
            method=method,
            blockWidthBP=requestedBlockWidthBP,
            binSizeBP=step,
            sampleCount=nSamples,
            fallbackReason="insufficient_unmasked_span",
        )

    blockWidthBP, scaleStartBP, _ = gridChoice
    blockBins = blockWidthBP // step

    startRanges: list[tuple[str, int]] = []
    rangeEnds: list[int] = []
    eligibleCount = 0
    for chrom, runs in runsByChrom.items():
        for runStart, runEnd in runs:
            spanStarts = runEnd - runStart - blockBins + 1
            if spanStarts > 0:
                startRanges.append((chrom, runStart))
                eligibleCount += spanStarts
                rangeEnds.append(eligibleCount)

    if eligibleCount <= 0:
        return _summarizeCcountsLengthScale(
            None,
            intervalBP=step,
            method=method,
            blockWidthBP=blockWidthBP,
            binSizeBP=step,
            sampleCount=nSamples,
            fallbackReason="insufficient_eligible_blocks",
        )

    nSelected = min(requestedBlockCount, eligibleCount)
    rng = np.random.default_rng(randomSeed)
    ranksVec = np.sort(rng.choice(eligibleCount, nSelected, replace=False))
    rangeEndsVec = np.asarray(rangeEnds, dtype=np.int64)
    rangeIdxVec = np.searchsorted(rangeEndsVec, ranksVec, side="right")

    # global per-sample affine map keeps DoB cross-energy and IJ CIs invariant
    maxQuantLevel = min(_PRESCORED_QUANT_LEVELS, float(2**50) / float(max(blockBins, 1)))
    useDirectIntVec = sampleAllIntVec & (sampleMaxVec * float(blockBins) <= float(2**51))
    scaleVec = np.zeros(nSamples, dtype=np.float64)
    for sampleIdx in range(nSamples):
        if useDirectIntVec[sampleIdx]:
            continue
        span = float(sampleMaxVec[sampleIdx] - sampleMinVec[sampleIdx])
        if np.isfinite(span) and span > 0.0:
            scaleVec[sampleIdx] = maxQuantLevel / span

    blocksArr = np.zeros((nSelected, nSamples, blockBins), dtype=np.int64)
    for blockIdx, (rankVal, rIdx) in enumerate(zip(ranksVec.tolist(), rangeIdxVec.tolist())):
        chrom, runStart = startRanges[rIdx]
        prevEnd = rangeEnds[rIdx - 1] if rIdx > 0 else 0
        startBin = runStart + (rankVal - prevEnd)
        trackMat = chromTracks[chrom][0]
        sliceMat = np.asarray(
            trackMat[:, startBin : startBin + blockBins], dtype=np.float64
        )
        for sampleIdx in range(nSamples):
            if useDirectIntVec[sampleIdx]:
                blocksArr[blockIdx, sampleIdx] = np.rint(sliceMat[sampleIdx]).astype(
                    np.int64
                )
            elif scaleVec[sampleIdx] > 0.0:
                blocksArr[blockIdx, sampleIdx] = np.rint(
                    (sliceMat[sampleIdx] - sampleMinVec[sampleIdx]) * scaleVec[sampleIdx]
                ).astype(np.int64)

    options = _buildLengthScaleOptions(
        baseOptions,
        binSizeBP=step,
        effectiveBinSizeBP=step,
        blockCount=nSelected,
        blockWidthBP=blockWidthBP,
        scaleStartBP=scaleStartBP,
    )
    try:
        rawResult = ccounts.estimateLengthScaleCounts(
            blocksArr,
            step,
            sampleIDs=sampleTuple,
            options=options,
        )
    except (
        ccounts.exceptions.EstimateError,
        ccounts.exceptions.CountError,
        ccounts.exceptions.InputError,
    ) as exc:
        logger.warning(
            "ccounts length-scale estimation on prescored tracks failed (%s); using fallback",
            exc,
        )
        return _summarizeCcountsLengthScale(
            None,
            intervalBP=step,
            method=method,
            blockWidthBP=blockWidthBP,
            binSizeBP=step,
            sampleCount=nSamples,
            fallbackReason=type(exc).__name__,
        )
    return _summarizeCcountsLengthScale(
        rawResult,
        intervalBP=step,
        method=method,
        blockWidthBP=blockWidthBP,
        binSizeBP=step,
        sampleCount=nSamples,
    )


__all__ = [
    "buildNormalization",
    "buildSourceSpecs",
    "estimateLengthScale",
    "estimateLengthScaleFromTracks",
    "openCcountsReader",
    "openSourceSpecsReader",
    "readChromosomeTrack",
]
