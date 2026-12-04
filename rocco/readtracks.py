"""ccounts adapter for track reading, library normalization, and blacklist masking."""

from __future__ import annotations

from collections.abc import Iterator, Mapping, Sequence
from contextlib import ExitStack, contextmanager
from dataclasses import replace
import logging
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
    # paired-end or fragment-length inspection can open an additional BAM handle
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


__all__ = [
    "buildNormalization",
    "buildSourceSpecs",
    "openCcountsReader",
    "openSourceSpecsReader",
    "readChromosomeTrack",
]
