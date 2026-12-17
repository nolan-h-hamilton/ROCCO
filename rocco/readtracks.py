"""
ROCCO: Readtracks
==================================================================================

Functions for calculating normalized count tracks, pairwise control-adjusted
log2 enrichment tracks, length-scale estimates, and blacklist masks via `ccounts`.
"""

from __future__ import annotations

from collections.abc import Iterator, Mapping, Sequence
from contextlib import contextmanager
from dataclasses import dataclass
import logging
import math
import os
from pathlib import Path
from typing import Any

import ccounts
import numpy as np

from ._checking import checkExistingFile, checkInt, checkLibraryTotals
from .config import RoccoConfig, SampleConfig, resolveBamExtensions
from .constants import (
    _DEFAULT_PRIOR_BLOCK_COUNT,
    _DEFAULT_PRIOR_BLOCK_FACTOR,
    _FALLBACK_LENGTH_SCALE_BP,
    _FALLBACK_WORKING_SPAN_BP,
    _LONG_ZERO_WINDOW_BP,
)


logger = logging.getLogger(__name__)

_MAX_DIRECT_READ_BINS = 500_000
_SF_TARGET_ELIGIBLE_BINS = 10_000
_SF_MIN_REF_DIST = 10
_CCOUNTS_DEFAULT_LENGTH_SCALE_BIN_BP = 150
_DEFAULT_SCALE_START_BP = 500
_MAX_CI_SCALE_MULTIPLIER = 4.0

_resolveBamExtensions = resolveBamExtensions


@dataclass(frozen=True)
class PairedNormalization:
    """Pairwise treatment-control scaling and log-ratio transform configuration."""

    treatmentIDs: tuple[str, ...]
    controlIDs: tuple[str, ...]
    pairNormalizations: tuple[ccounts.Normalization, ...] | None
    pseudocount: float = 1.0
    scaleFactor: float = 1.0
    fixControl: bool = False
    method: str = "RPGC"


def _buildSelectionSpec(
    sample: SampleConfig,
    sharedMetadata: Mapping[str, str] | None,
    sharedGroups: tuple[str, ...] | None,
) -> dict[str, Any] | None:
    metadata = (
        sample.cellMetadata if sample.cellMetadata is not None else sharedMetadata
    )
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
    scCfg = config.scParams
    inputCfg = config.inputParams
    allUniqueSamples = inputCfg.samples + inputCfg.uniqueControlSamples
    bamExtensions = _resolveBamExtensions(
        inputCfg.samples,
        counting.extendFrom5pBP,
        controlSamples=inputCfg.controlSamples,
    )
    sharedMeta = (
        scCfg.cellMetadata if scCfg.cellMetadata is not None else counting.cellMetadata
    )
    defaultBarcodeTag = scCfg.barcodeTag or counting.barcodeTag
    defaultFragMode = scCfg.defaultCountMode or counting.countMode
    defaultFragSupport = (
        scCfg.fragmentsUseReadSupport
        if scCfg.fragmentsUseReadSupport
        else counting.fragmentsUseReadSupport
    )

    specs: list[ccounts.SourceSpec] = []
    for sample in allUniqueSamples:
        selection = _buildSelectionSpec(
            sample,
            sharedMeta,
            counting.selectGroups,
        )
        options: ccounts.CountOptions | None = None
        if sample.sourceKind == "BAM":
            # never infer fragment length directly from flat input controls
            inferLen = (
                counting.inferFragmentLength if sample.role == "treatment" else False
            )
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
                inferFragmentLength=inferLen,
                fragmentsUseReadSupport=False,
            )
        elif sample.sourceKind == "FRAGMENTS":
            fragSupport = (
                sample.fragmentsUseReadSupport
                if sample.fragmentsUseReadSupport is not None
                else defaultFragSupport
            )
            options = ccounts.CountOptions(
                countMode=sample.countMode or defaultFragMode,
                fragmentsUseReadSupport=bool(fragSupport),
            )

        specs.append(
            ccounts.SourceSpec(
                path=sample.path,
                sourceKind=sample.sourceKind,
                sampleID=sample.name,
                countOptions=options,
                selection=selection,
                barcodeTag=sample.barcodeTag or defaultBarcodeTag,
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
    threads: int,
) -> ccounts.SourceSpec:
    sourcePath = checkExistingFile(spec.path, "Input file")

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
        _automaticThreadCount(specList) if threads == "auto" else int(threads)
    )
    preparedSpecs = [
        _prepareSourceSpecForReader(spec, resolvedThreads) for spec in specList
    ]
    with ccounts.openSources(
        preparedSpecs,
        grid,
        threads=resolvedThreads,
        dtype=dtype,
    ) as reader:
        yield reader


@contextmanager
def openCcountsReader(
    config: RoccoConfig,
    chromSizes: Mapping[str, int] | None = None,
) -> Iterator[ccounts.Reader]:
    """Open a ccounts.Reader for a validated RoccoConfig."""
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
        if config.inputParams.hasControls and config.countingParams.inferFragmentLength:
            # copy inferred fragment length from paired treatment BAMs onto control BAMs
            for ctrl in config.inputParams.uniqueControlSamples:
                if ctrl.sourceKind != "BAM":
                    continue
                ctrlInfo = reader.getSourceInfo(ctrl.name)
                ctrlOpts = ctrlInfo.get("countOptions")
                if (
                    ctrlOpts is None
                    or ctrlOpts.bamInputMode == "fragments"
                    or ctrlOpts.extendFrom5pBP is not None
                ):
                    continue
                pairedTreatIDs = [
                    treat.name
                    for treat, pairedCtrl in zip(
                        config.inputParams.samples,
                        config.inputParams.controlSamples,
                    )
                    if pairedCtrl.name == ctrl.name and treat.sourceKind == "BAM"
                ]
                inferredLengths: list[int] = []
                for treatID in pairedTreatIDs:
                    treatInfo = reader.getSourceInfo(treatID)
                    if treatInfo.get("selectedCellCount") == 0:
                        continue
                    treatOpts = treatInfo.get("countOptions")
                    extVal = treatOpts.extendFrom5pBP if treatOpts is not None else None
                    if extVal is None:
                        extVal = reader.estimateFragmentLength(treatID)
                    if extVal is not None and int(extVal) > 0:
                        inferredLengths.append(int(extVal))
                if inferredLengths:
                    ctrlExtBP = int(
                        round(sum(inferredLengths) / float(len(inferredLengths)))
                    )
                    reader.setReadExtension(ctrl.name, ctrlExtBP)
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
    *,
    sampleIDs: Sequence[str] | None = None,
) -> tuple[ccounts.Normalization, dict[str, Any]]:
    activeIDs = tuple(sampleIDs) if sampleIDs is not None else tuple(reader.sampleIDs)
    binSizeBP = int(reader.grid.binSizeBP)
    chunkStepBP = _MAX_DIRECT_READ_BINS * binSizeBP
    collectedBlocks: list[np.ndarray] = []
    collectedEligible = 0

    for chrom in usedChroms:
        if collectedEligible >= _SF_TARGET_ELIGIBLE_BINS:
            break
        chromLen = int(chromSizes[chrom])
        ranges: list[tuple[int, int]] = []
        for sampleID in activeIDs:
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
            block = reader.readRegion(chrom, chunkStart, chunkEnd, sampleIDs=activeIDs)
            nChunkBins = int(block.values.shape[1])
            intervalsVec = (
                chunkStart + np.arange(nChunkBins, dtype=np.int64) * binSizeBP
            )
            blMask = _buildBlacklistMask(
                intervalsVec,
                binSizeBP,
                chromLen,
                chromBlacklist,
            )
            valsMat = np.asarray(block.values, dtype=np.float64)
            eligibleLocalVec = np.flatnonzero(
                (~blMask) & np.all(valsMat >= 1.0, axis=0)
            )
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
        activeIDs,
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


def _buildNormalizationFromParams(
    reader: ccounts.Reader,
    *,
    normMethod: str,
    scaleFactor: float,
    treatmentIDs: tuple[str, ...],
    controlIDs: tuple[str, ...],
    normChroms: Sequence[str],
    chromSizes: Mapping[str, int],
    blacklistRanges: Mapping[str, Sequence[tuple[int, int]]] | None = None,
    effectiveGenomeSizeBP: int | None = None,
    fixControl: bool = False,
    pseudocount: float = 1.0,
    precomputedTotals: ccounts.LibraryTotals | None = None,
) -> tuple[ccounts.Normalization | PairedNormalization | None, dict[str, Any]]:
    """Build a ccounts.Normalization (or PairedNormalization when controls exist) from explicit parameters."""
    hasControls = len(controlIDs) > 0
    activeIDs = tuple(dict.fromkeys((*treatmentIDs, *controlIDs)))
    scaleVal = float(scaleFactor)
    fixCtrlVal = bool(fixControl)
    pcVal = float(pseudocount)

    if normMethod == "NONE":
        if hasControls:
            pairedNorm = PairedNormalization(
                treatmentIDs=treatmentIDs,
                controlIDs=controlIDs,
                pairNormalizations=None,
                pseudocount=pcVal,
                scaleFactor=scaleVal,
                fixControl=fixCtrlVal,
                method="NONE",
            )
            return pairedNorm, {
                "method": "NONE",
                "scaleFactor": scaleVal,
                "usedChromosomes": (),
                "controlsPresent": True,
                "fixControl": fixCtrlVal,
                "pseudocount": pcVal,
            }
        return None, {
            "method": "NONE",
            "scaleFactor": scaleVal,
            "usedChromosomes": (),
        }

    normChromList = list(normChroms)
    if not normChromList:
        raise ValueError(
            "No normalization chromosomes remain after applying `genomeParams.excludeForNorm`"
        )
    territory = reader.commonFeatureTerritory(
        chromosomes=normChromList,
        sampleIDs=activeIDs,
    )
    usedChroms = tuple(territory["usedChromosomes"])
    if not usedChroms:
        raise ValueError(
            "No normalization chromosomes are shared by the input sources and requested territory"
        )
    if set(usedChroms) != set(normChromList):
        logger.info(
            "Normalization territory restricted to shared contigs: used=%d of %d requested",
            len(usedChroms),
            len(normChromList),
        )

    if normMethod == "SF":
        if hasControls:
            jointSfNorm, sfMeta = _estimateSizeFactorNormalization(
                reader,
                usedChroms,
                chromSizes,
                blacklistRanges,
                1.0,
                sampleIDs=activeIDs,
            )
            factorByID = {
                sid: float(val)
                for sid, val in zip(jointSfNorm.sampleIDs, jointSfNorm.sourceFactors)
            }
            pairNorms: list[ccounts.Normalization] = []
            for treatID, ctrlID in zip(treatmentIDs, controlIDs):
                aVal = factorByID[treatID]
                bVal = factorByID[ctrlID]
                if fixCtrlVal:
                    fTreat = 1.0 if aVal >= bVal else aVal / bVal
                    fCtrl = 1.0
                else:
                    denom = max(aVal, bVal)
                    fTreat = aVal / denom
                    fCtrl = bVal / denom
                pairNorms.append(
                    ccounts.Normalization.fromFactors(
                        (treatID, ctrlID),
                        (fTreat * scaleVal, fCtrl * scaleVal),
                    )
                )
            pairedNorm = PairedNormalization(
                treatmentIDs=treatmentIDs,
                controlIDs=controlIDs,
                pairNormalizations=tuple(pairNorms),
                pseudocount=pcVal,
                scaleFactor=scaleVal,
                fixControl=fixCtrlVal,
                method="SF",
            )
            meta = {
                **sfMeta,
                "scaleFactor": scaleVal,
                "controlsPresent": True,
                "fixControl": fixCtrlVal,
                "pseudocount": pcVal,
                "pairFactors": [p.sourceFactors.tolist() for p in pairNorms],
            }
            return pairedNorm, meta
        return _estimateSizeFactorNormalization(
            reader,
            usedChroms,
            chromSizes,
            blacklistRanges,
            scaleVal,
            sampleIDs=activeIDs,
        )

    if (
        precomputedTotals is not None
        and set(precomputedTotals.chromosomes) == set(usedChroms)
        and set(precomputedTotals.sampleIDs) >= set(activeIDs)
    ):
        totals = (
            precomputedTotals
            if tuple(precomputedTotals.sampleIDs) == activeIDs
            else precomputedTotals.forSources(activeIDs)
        )
    else:
        totals = reader.libraryTotals(chromosomes=usedChroms, sampleIDs=activeIDs)
    checkLibraryTotals(totals, normMethod=normMethod)
    if normMethod == "RPGC":
        if effectiveGenomeSizeBP is None:
            raise ValueError("RPGC normalization requires `effectiveGenomeSizeBP`")
        egsBP = int(effectiveGenomeSizeBP)
        jointNorm = ccounts.Normalization.fromTotals(
            totals,
            method="RPGC",
            effectiveGenomeSizeBP=egsBP,
            effectiveGenomeSizeChromosomes=usedChroms,
        )
    else:
        jointNorm = ccounts.Normalization.fromTotals(totals, method=normMethod)

    if hasControls:
        pairNormsTuple = tuple(
            _scaleNormalization(
                jointNorm.forPair(
                    treatID,
                    ctrlID,
                    fixReference=fixCtrlVal,
                ),
                scaleVal,
            )
            for treatID, ctrlID in zip(treatmentIDs, controlIDs)
        )
        pairedNorm = PairedNormalization(
            treatmentIDs=treatmentIDs,
            controlIDs=controlIDs,
            pairNormalizations=pairNormsTuple,
            pseudocount=pcVal,
            scaleFactor=scaleVal,
            fixControl=fixCtrlVal,
            method=normMethod,
        )
        meta = {
            "method": normMethod,
            "usedChromosomes": usedChroms,
            "scaleFactor": scaleVal,
            "effectiveGenomeSizeBP": (
                int(effectiveGenomeSizeBP)
                if normMethod == "RPGC" and effectiveGenomeSizeBP is not None
                else None
            ),
            "controlsPresent": True,
            "fixControl": fixCtrlVal,
            "pseudocount": pcVal,
            "sourceFactors": jointNorm.sourceFactors.tolist(),
            "pairFactors": [p.sourceFactors.tolist() for p in pairNormsTuple],
        }
        return pairedNorm, meta

    norm = _scaleNormalization(jointNorm, scaleVal)
    meta = {
        "method": normMethod,
        "usedChromosomes": usedChroms,
        "scaleFactor": scaleVal,
        "effectiveGenomeSizeBP": (
            int(effectiveGenomeSizeBP)
            if normMethod == "RPGC" and effectiveGenomeSizeBP is not None
            else None
        ),
        "sourceFactors": norm.sourceFactors.tolist(),
    }
    return norm, meta


def buildNormalization(
    reader: ccounts.Reader,
    config: RoccoConfig,
    chromSizes: Mapping[str, int],
    blacklistRanges: Mapping[str, Sequence[tuple[int, int]]] | None = None,
    *,
    precomputedTotals: ccounts.LibraryTotals | None = None,
) -> tuple[ccounts.Normalization | PairedNormalization | None, dict[str, Any]]:
    """Build a ccounts.Normalization (or PairedNormalization when controls exist) over the shared normalization territory."""
    counting = config.countingParams
    inputCfg = config.inputParams
    return _buildNormalizationFromParams(
        reader,
        normMethod=counting.normMethod,
        scaleFactor=float(counting.scaleFactor),
        treatmentIDs=tuple(sample.name for sample in inputCfg.samples),
        controlIDs=tuple(sample.name for sample in inputCfg.controlSamples),
        normChroms=config.genomeParams.normalizationChromosomes,
        chromSizes=chromSizes,
        blacklistRanges=blacklistRanges,
        effectiveGenomeSizeBP=config.genomeParams.effectiveGenomeSizeBP,
        fixControl=bool(counting.fixControl),
        pseudocount=float(counting.pseudocount),
        precomputedTotals=precomputedTotals,
    )


def _normalizationSampleMultipliers(
    normalization: ccounts.Normalization | PairedNormalization | None,
    binSizeBP: int,
    nSamples: int,
    *,
    scaleFactor: float = 1.0,
) -> np.ndarray | None:
    if isinstance(normalization, PairedNormalization):
        return None
    if normalization is None:
        return np.full(int(nSamples), float(scaleFactor), dtype=np.float64)
    return np.asarray(
        np.where(
            np.asarray(normalization.widthRules, dtype=bool),
            normalization.sourceFactors / float(binSizeBP),
            normalization.sourceFactors,
        ),
        dtype=np.float64,
    )


def _longTrueRunMask(flagVec: np.ndarray, minBins: int) -> np.ndarray:
    """Flag contiguous True runs of length at least `minBins`."""
    boolVec = np.asarray(flagVec, dtype=bool)
    nBins = int(boolVec.size)
    maskVec = np.zeros(nBins, dtype=bool)
    if nBins == 0 or not np.any(boolVec):
        return maskVec
    paddedVec = np.empty(nBins + 2, dtype=np.int8)
    paddedVec[0] = 0
    paddedVec[1 : nBins + 1] = boolVec
    paddedVec[nBins + 1] = 0
    edgesVec = np.diff(paddedVec)
    startsVec = np.flatnonzero(edgesVec == 1)
    endsVec = np.flatnonzero(edgesVec == -1)
    minRun = max(1, int(minBins))
    for startIdx, endIdx in zip(startsVec, endsVec):
        if int(endIdx - startIdx) >= minRun:
            maskVec[int(startIdx) : int(endIdx)] = True
    return maskVec


def longAllZeroMask(normMat: np.ndarray, minBins: int) -> np.ndarray:
    """Flag contiguous all-zero runs of length at least `minBins` across all samples."""
    return _longTrueRunMask(np.all(normMat <= 0.0, axis=0), minBins)


def _readNormalizedRegion(
    reader: ccounts.Reader,
    normalization: ccounts.Normalization | PairedNormalization | None,
    chrom: str,
    startBP: int,
    endBP: int,
    chromLen: int,
    chromBlacklist: Sequence[tuple[int, int]] | None,
    *,
    scaleFactor: float = 1.0,
    lowMemory: bool = False,
    retainRawCounts: bool = False,
    trimUncovered: bool = False,
    sampleIDs: Sequence[str] | None = None,
) -> dict[str, Any] | None:
    binSizeBP = int(reader.grid.binSizeBP)
    nBins = (endBP - startBP + binSizeBP - 1) // binSizeBP
    if nBins <= 0:
        return None
    normDtype = np.float32 if lowMemory else np.float64
    rawDtype = np.float32
    scale = float(scaleFactor)
    anyNonZeroVec = np.zeros(nBins, dtype=bool) if trimUncovered else None

    if isinstance(normalization, PairedNormalization):
        nTreat = len(normalization.treatmentIDs)
        pairedReadIDs = tuple(
            dict.fromkeys((*normalization.treatmentIDs, *normalization.controlIDs))
        )
        idToRow = {sid: idx for idx, sid in enumerate(pairedReadIDs)}
        treatRows = [idToRow[sid] for sid in normalization.treatmentIDs]
        ctrlRows = [idToRow[sid] for sid in normalization.controlIDs]
        normMat = np.empty((nTreat, nBins), dtype=normDtype)
        treatmentAllZeroVec = np.empty(nBins, dtype=bool)
        rawMat = np.empty((nTreat, nBins), dtype=rawDtype) if retainRawCounts else None
        sampleMultipliersVec: np.ndarray | None = None
        pairScale = float(normalization.scaleFactor)
        pseudocount = float(normalization.pseudocount)

        def _processPairedBlock(
            block: ccounts.CountBlock,
            dstStart: int,
            dstEnd: int,
        ) -> None:
            nonlocal sampleMultipliersVec
            if anyNonZeroVec is not None:
                anyNonZeroVec[dstStart:dstEnd] = np.any(block.values > 0.0, axis=0)
            treatRawSlice = block.values[treatRows]
            treatmentAllZeroVec[dstStart:dstEnd] = np.all(treatRawSlice <= 0.0, axis=0)
            if rawMat is not None:
                rawMat[:, dstStart:dstEnd] = treatRawSlice.astype(rawDtype, copy=False)
            mults: list[float] | None = [] if sampleMultipliersVec is None else None
            for pairIdx, (treatID, _ctrlID) in enumerate(
                zip(normalization.treatmentIDs, normalization.controlIDs)
            ):
                if normalization.pairNormalizations is not None:
                    pairNorm = normalization.pairNormalizations[pairIdx]
                    pairVals = pairNorm.apply(block)
                    scaledTreat, scaledCtrl = pairVals[0], pairVals[1]
                    if mults is not None:
                        mults.append(
                            float(pairNorm.multipliers(block, sampleID=treatID))
                        )
                else:
                    scaledTreat = np.asarray(
                        block.values[treatRows[pairIdx]], dtype=normDtype
                    )
                    scaledCtrl = np.asarray(
                        block.values[ctrlRows[pairIdx]], dtype=normDtype
                    )
                    if pairScale != 1.0:
                        scaledTreat = scaledTreat * normDtype(pairScale)
                        scaledCtrl = scaledCtrl * normDtype(pairScale)
                    if mults is not None:
                        mults.append(pairScale)
                logRatio = ccounts.logTransform(
                    scaledTreat,
                    reference=scaledCtrl,
                    pseudocount=pseudocount,
                )
                normMat[pairIdx, dstStart:dstEnd] = logRatio.astype(
                    normDtype, copy=False
                )
            if mults is not None:
                sampleMultipliersVec = np.asarray(mults, dtype=np.float64)

        if nBins <= _MAX_DIRECT_READ_BINS:
            block = reader.readRegion(chrom, startBP, endBP, sampleIDs=pairedReadIDs)
            _processPairedBlock(block, 0, int(block.values.shape[1]))
        else:
            chunkStepBP = _MAX_DIRECT_READ_BINS * binSizeBP
            for chunkStart in range(startBP, endBP, chunkStepBP):
                chunkEnd = min(endBP, chunkStart + chunkStepBP)
                block = reader.readRegion(
                    chrom, chunkStart, chunkEnd, sampleIDs=pairedReadIDs
                )
                dstStart = (chunkStart - startBP) // binSizeBP
                dstEnd = dstStart + int(block.values.shape[1])
                _processPairedBlock(block, dstStart, dstEnd)
        if sampleMultipliersVec is None:
            return None

        if anyNonZeroVec is not None:
            if not np.any(anyNonZeroVec):
                return None
            firstBin = int(np.argmax(anyNonZeroVec))
            lastBin = int(nBins - np.argmax(anyNonZeroVec[::-1]))
            normMat = np.ascontiguousarray(normMat[:, firstBin:lastBin])
            treatmentAllZeroVec = np.ascontiguousarray(
                treatmentAllZeroVec[firstBin:lastBin]
            )
            if rawMat is not None:
                rawMat = np.ascontiguousarray(rawMat[:, firstBin:lastBin])
            startBP = startBP + firstBin * binSizeBP
            nBins = lastBin - firstBin
            endBP = min(chromLen, startBP + nBins * binSizeBP)

        intervalsVec = startBP + np.arange(nBins, dtype=np.int64) * binSizeBP
        blacklistMaskVec = _buildBlacklistMask(
            intervalsVec,
            binSizeBP,
            chromLen,
            chromBlacklist,
        )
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
            "treatmentAllZeroMask": treatmentAllZeroVec,
            "controlsApplied": True,
            "binSizeBP": binSizeBP,
            "startBP": startBP,
            "endBP": endBP,
        }

    activeIDs = (
        tuple(sampleIDs)
        if sampleIDs is not None
        else (
            tuple(normalization.sampleIDs)
            if normalization is not None
            else tuple(reader.sampleIDs)
        )
    )
    nSamples = len(activeIDs)
    if nBins <= _MAX_DIRECT_READ_BINS:
        block = reader.readRegion(chrom, startBP, endBP, sampleIDs=activeIDs)
        if anyNonZeroVec is not None:
            anyNonZeroVec[:] = np.any(block.values > 0.0, axis=0)
        rawMat = block.values.astype(rawDtype, copy=True) if retainRawCounts else None
        if normalization is not None:
            appliedMat = normalization.apply(block)
            normMat = appliedMat.astype(normDtype, copy=False)
            sampleMultipliersVec = np.asarray(
                [
                    normalization.multipliers(block, sampleID=sampleID)
                    for sampleID in activeIDs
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
            block = reader.readRegion(chrom, chunkStart, chunkEnd, sampleIDs=activeIDs)
            dstStart = (chunkStart - startBP) // binSizeBP
            dstEnd = dstStart + int(block.values.shape[1])
            if anyNonZeroVec is not None:
                anyNonZeroVec[dstStart:dstEnd] = np.any(block.values > 0.0, axis=0)

            if rawMat is not None:
                rawMat[:, dstStart:dstEnd] = block.values.astype(rawDtype, copy=False)
            if normalization is not None:
                appliedMat = normalization.apply(block)
                normMat[:, dstStart:dstEnd] = appliedMat.astype(normDtype, copy=False)
                if sampleMultipliersVec is None:
                    sampleMultipliersVec = np.asarray(
                        [
                            normalization.multipliers(block, sampleID=sampleID)
                            for sampleID in activeIDs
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

    if anyNonZeroVec is not None:
        if not np.any(anyNonZeroVec):
            return None
        firstBin = int(np.argmax(anyNonZeroVec))
        lastBin = int(nBins - np.argmax(anyNonZeroVec[::-1]))
        normMat = np.ascontiguousarray(normMat[:, firstBin:lastBin])
        if rawMat is not None:
            rawMat = np.ascontiguousarray(rawMat[:, firstBin:lastBin])
        startBP = startBP + firstBin * binSizeBP
        nBins = lastBin - firstBin
        endBP = min(chromLen, startBP + nBins * binSizeBP)

    intervalsVec = startBP + np.arange(nBins, dtype=np.int64) * binSizeBP
    blacklistMaskVec = _buildBlacklistMask(
        intervalsVec,
        binSizeBP,
        chromLen,
        chromBlacklist,
    )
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
        "treatmentAllZeroMask": None,
        "controlsApplied": False,
        "binSizeBP": binSizeBP,
        "startBP": startBP,
        "endBP": endBP,
    }


def readChromosomeTrack(
    reader: ccounts.Reader,
    normalization: ccounts.Normalization | PairedNormalization | None,
    chrom: str,
    chromSizes: Mapping[str, int],
    blacklistRanges: Mapping[str, Sequence[tuple[int, int]]] | None = None,
    *,
    scaleFactor: float = 1.0,
    lowMemory: bool = False,
    retainRawCounts: bool = False,
    sampleIDs: Sequence[str] | None = None,
) -> dict[str, Any] | None:
    """Read, normalize, and blacklist-mask one chromosome track from a ccounts.Reader."""
    if chrom not in chromSizes or chrom not in reader.grid.chromosomeSizes:
        logger.warning("Skipping %s: chromosome not in grid", chrom)
        return None

    if sampleIDs is not None:
        activeIDs = tuple(sampleIDs)
    elif isinstance(normalization, PairedNormalization):
        activeIDs = tuple(
            dict.fromkeys((*normalization.treatmentIDs, *normalization.controlIDs))
        )
    elif normalization is not None:
        activeIDs = tuple(normalization.sampleIDs)
    else:
        activeIDs = tuple(reader.sampleIDs)

    # guard against missing H5AD var contigs or absent BAM contigs before calling chromRange
    territory = reader.commonFeatureTerritory(
        chromosomes=[chrom],
        sampleIDs=activeIDs,
    )
    if chrom not in territory["usedChromosomes"]:
        logger.warning("Skipping %s: absent from one or more input sources", chrom)
        return None

    chromLen = int(chromSizes[chrom])
    binSizeBP = int(reader.grid.binSizeBP)
    allRangesCached = all(
        reader.hasCachedChromRange(sampleID, chrom) for sampleID in activeIDs
    )

    if allRangesCached:
        validRanges: list[tuple[int, int]] = []
        for sampleID in activeIDs:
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

        region = _readNormalizedRegion(
            reader,
            normalization,
            chrom,
            startBP,
            endBP,
            chromLen,
            (blacklistRanges or {}).get(chrom, ()),
            scaleFactor=scaleFactor,
            lowMemory=lowMemory,
            retainRawCounts=retainRawCounts,
            sampleIDs=activeIDs,
        )
    else:
        # read uncached chromosomes in one pass and trim leading/trailing empty bins
        region = _readNormalizedRegion(
            reader,
            normalization,
            chrom,
            0,
            chromLen,
            chromLen,
            (blacklistRanges or {}).get(chrom, ()),
            scaleFactor=scaleFactor,
            lowMemory=lowMemory,
            retainRawCounts=retainRawCounts,
            trimUncovered=True,
            sampleIDs=activeIDs,
        )
        if region is None:
            logger.warning("Skipping %s: no data found in any input source", chrom)
            return None
    if region is None:
        return None
    if np.all(region["blacklistMask"]):
        logger.warning(
            "Skipping %s: all %d bins are masked by blacklist",
            chrom,
            int(region["intervals"].size),
        )
        return None
    return region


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
        if all(sizes.get(chrom) == int(length) for chrom, length in chromSizes.items())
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
        if ciUpper is not None and np.isfinite(float(ciUpper)) and float(ciUpper) > 0.0:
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
        [
            _compactSampleLengthScale(entry)
            for entry in rawResult.get("sampleResults", ())
        ]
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
    if (
        optDict.get("method") == "music"
        and optDict.get("backgroundWindowBP") is not None
    ):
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


def _estimateLengthScaleFromParams(
    reader: ccounts.Reader,
    *,
    treatmentIDs: Sequence[str],
    hasH5AD: bool,
    configChromosomes: Sequence[str],
    excludeForNorm: Sequence[str],
    lengthScaleBP: int | None = None,
    lengthScaleOptions: Mapping[str, Any] | None = None,
    blacklistRanges: Mapping[str, Sequence[tuple[int, int]]] | None = None,
    chromosomes: Sequence[str] | None = None,
    coveredRanges: Mapping[str, tuple[int, int]] | None = None,
) -> dict[str, Any]:
    """Estimate feature length scale and dependence span from treatment count inputs via ccounts."""
    intervalBP = int(reader.grid.binSizeBP)
    # estimate length scale strictly on treatment sources so flat input controls cannot dilute it
    resolvedTreatIDs = tuple(
        sid for sid in treatmentIDs if sid in reader.sampleIDs
    ) or tuple(reader.sampleIDs)
    nSamples = len(resolvedTreatIDs)

    if lengthScaleBP is not None:
        return _providedLengthScaleSummary(
            lengthScaleBP,
            intervalBP=intervalBP,
            sampleCount=nSamples,
        )

    if lengthScaleOptions is None:
        from dataclasses import asdict

        baseOptions = asdict(ccounts.LengthScaleOptions())
    else:
        baseOptions = dict(lengthScaleOptions)
    method = str(baseOptions["method"])
    requestedBlockCount = int(baseOptions["blockCount"])
    requestedBlockWidthBP = int(baseOptions["blockWidthBP"])
    configuredScaleStartBP = baseOptions.get("scaleStartBP")

    if chromosomes is None:
        territory = reader.commonFeatureTerritory(
            chromosomes=list(configChromosomes),
            sampleIDs=resolvedTreatIDs,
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

    configuredBinSizeBP = baseOptions.get("binSizeBP")
    if hasH5AD and configuredBinSizeBP not in (None, intervalBP):
        logger.warning(
            "H5AD counts cannot be rebinned; using intervalSizeBP=%d instead of lengthScaleOptions.binSizeBP=%d",
            intervalBP,
            int(configuredBinSizeBP),
        )
        explicitBinSizeBP: int | None = intervalBP
        effectiveBinSizeBP = intervalBP
    elif hasH5AD:
        explicitBinSizeBP = intervalBP
        effectiveBinSizeBP = intervalBP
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
                for sampleID in resolvedTreatIDs:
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
    excludeSet = set(excludeForNorm)
    primaryChroms = [c for c in candidateChroms if c not in excludeSet]
    fallbackChroms = [c for c in candidateChroms if c in excludeSet]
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
        and not hasH5AD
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
                sampleIDs=resolvedTreatIDs,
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
            nextWidthBP = (
                (blockWidthBP // 2) // effectiveBinSizeBP
            ) * effectiveBinSizeBP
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


def estimateLengthScale(
    reader: ccounts.Reader,
    config: RoccoConfig,
    chromSizes: Mapping[str, int] | None = None,
    blacklistRanges: Mapping[str, Sequence[tuple[int, int]]] | None = None,
    *,
    chromosomes: Sequence[str] | None = None,
    coveredRanges: Mapping[str, tuple[int, int]] | None = None,
) -> dict[str, Any]:
    """Estimate feature length scale and dependence span from treatment count inputs via ccounts."""
    peakCfg = config.peakParams
    return _estimateLengthScaleFromParams(
        reader,
        treatmentIDs=tuple(sample.name for sample in config.inputParams.samples),
        hasH5AD=any(
            sample.sourceKind == "H5AD" for sample in config.inputParams.samples
        ),
        configChromosomes=config.genomeParams.chromosomes,
        excludeForNorm=config.genomeParams.excludeForNorm,
        lengthScaleBP=peakCfg.lengthScaleBP,
        lengthScaleOptions=peakCfg.lengthScaleOptions,
        blacklistRanges=blacklistRanges,
        chromosomes=chromosomes,
        coveredRanges=coveredRanges,
    )


def _sampleCalibrationBlocksFromParams(
    reader: ccounts.Reader,
    normalization: ccounts.Normalization | PairedNormalization | None,
    baselineWindowBP: int,
    *,
    normChroms: Sequence[str],
    fallbackChroms: Sequence[str],
    chromSizes: Mapping[str, int],
    blacklistRanges: Mapping[str, Sequence[tuple[int, int]]] | None = None,
    scaleFactor: float = 1.0,
    nBlocks: int = _DEFAULT_PRIOR_BLOCK_COUNT,
    lowMemory: bool = False,
    sampleIDs: Sequence[str] | None = None,
) -> Iterator[dict[str, Any]]:
    """Yield deterministic stratified 4w calibration blocks across normalization chromosomes."""
    baselineBP = checkInt(baselineWindowBP, "baselineWindowBP", minVal=1)
    nBlocksVal = checkInt(nBlocks, "nBlocks", minVal=1)
    if sampleIDs is not None:
        activeIDs = tuple(sampleIDs)
    elif isinstance(normalization, PairedNormalization):
        activeIDs = tuple(
            dict.fromkeys((*normalization.treatmentIDs, *normalization.controlIDs))
        )
    elif normalization is not None:
        activeIDs = tuple(normalization.sampleIDs)
    else:
        activeIDs = tuple(reader.sampleIDs)
    sizes = dict(chromSizes)
    blRanges = blacklistRanges
    binSizeBP = int(reader.grid.binSizeBP)
    blockWidthBP = max(
        binSizeBP,
        int(round((_DEFAULT_PRIOR_BLOCK_FACTOR * baselineBP) / float(binSizeBP)))
        * binSizeBP,
    )
    trimHalfBins = int(round((0.5 * baselineBP) / float(binSizeBP)))
    minLongZeroBins = max(1, _LONG_ZERO_WINDOW_BP // binSizeBP)

    def _resolveSpans(
        chromCandidates: Sequence[str],
    ) -> tuple[dict[str, tuple[int, int]], dict[str, list[tuple[int, int]]]]:
        inGrid = [
            c
            for c in chromCandidates
            if c in sizes and c in reader.grid.chromosomeSizes
        ]
        if not inGrid:
            return {}, {}
        territory = reader.commonFeatureTerritory(
            chromosomes=inGrid,
            sampleIDs=activeIDs,
        )
        usedChroms = [c for c in territory["usedChromosomes"] if c in sizes]
        covered: dict[str, tuple[int, int]] = {}
        spansMap: dict[str, list[tuple[int, int]]] = {}
        for chrom in usedChroms:
            chromLen = int(sizes[chrom])
            ranges: list[tuple[int, int]] = []
            missingSample = False
            for sampleID in activeIDs:
                try:
                    startRaw, endRaw = reader.chromRange(sampleID, chrom)
                except ccounts.exceptions.SourceError:
                    missingSample = True
                    break
                if int(endRaw) > int(startRaw):
                    ranges.append((int(startRaw), int(endRaw)))
            if missingSample or not ranges:
                continue
            startBP = (min(s for s, _ in ranges) // binSizeBP) * binSizeBP
            endBP = min(
                chromLen,
                ((max(e for _, e in ranges) + binSizeBP - 1) // binSizeBP) * binSizeBP,
            )
            if endBP - startBP < 16 * binSizeBP:
                continue
            rawExcl: list[tuple[int, int]] = []
            if startBP > 0:
                rawExcl.append((0, startBP))
            if blRanges and chrom in blRanges:
                rawExcl.extend(blRanges[chrom])
            if endBP < chromLen:
                rawExcl.append((endBP, chromLen))
            mergedExcl = _mergeExclusionIntervals(rawExcl, chromLen)
            snappedSpans: list[tuple[int, int]] = []
            for sRaw, eRaw in _unmaskedSpans(chromLen, mergedExcl):
                sSnap = ((int(sRaw) + binSizeBP - 1) // binSizeBP) * binSizeBP
                eSnap = (int(eRaw) // binSizeBP) * binSizeBP
                if eSnap - sSnap >= 16 * binSizeBP:
                    snappedSpans.append((sSnap, eSnap))
            if snappedSpans:
                covered[chrom] = (startBP, endBP)
                spansMap[chrom] = snappedSpans
        return covered, spansMap

    coveredByChrom, spansByChrom = _resolveSpans(normChroms)
    if not spansByChrom:
        coveredByChrom, spansByChrom = _resolveSpans(fallbackChroms)
    if not spansByChrom:
        return

    def _loadBlock(
        chrom: str,
        bStart: int,
        bEnd: int,
        trimLeft: int,
        trimRight: int,
        requireDenseValid: bool,
    ) -> dict[str, Any] | None:
        region = _readNormalizedRegion(
            reader,
            normalization,
            chrom,
            bStart,
            bEnd,
            int(sizes[chrom]),
            (blRanges or {}).get(chrom, ()),
            scaleFactor=scaleFactor,
            lowMemory=lowMemory,
            retainRawCounts=False,
            sampleIDs=activeIDs,
        )
        if region is None or np.all(region["blacklistMask"]):
            return None
        controlsApplied = bool(region.get("controlsApplied", False))
        normMat = np.asarray(region["normMatrix"])
        if controlsApplied:
            # preserve signed log2 ratios and derive long-zero mask strictly from raw treatment counts
            signalMat = normMat
            treatZeroVec = np.asarray(region["treatmentAllZeroMask"], dtype=bool)
            longZeroMask = _longTrueRunMask(treatZeroVec, minLongZeroBins)
        else:
            if normMat.flags.writeable:
                np.maximum(normMat, 0.0, out=normMat)
                signalMat = normMat
            else:
                signalMat = np.maximum(normMat, 0.0)
            treatZeroVec = None
            longZeroMask = longAllZeroMask(signalMat, minLongZeroBins)
        validMask = (~np.asarray(region["blacklistMask"], dtype=bool)) & (~longZeroMask)
        nBins = int(signalMat.shape[1])
        iStart = max(0, int(trimLeft))
        iEnd = min(nBins, nBins - max(0, int(trimRight)))
        if iEnd - iStart < 16:
            iStart = 0
            iEnd = nBins
        interiorValidMask = validMask[iStart:iEnd]
        nInteriorValid = int(np.count_nonzero(interiorValidMask))
        if nInteriorValid < 16:
            return None
        if requireDenseValid:
            if nInteriorValid < max(16, (iEnd - iStart) // 2):
                return None
            if controlsApplied and treatZeroVec is not None:
                if not bool(np.any(~treatZeroVec[iStart:iEnd][interiorValidMask])):
                    return None
            elif not bool(
                np.any(signalMat[:, iStart:iEnd][:, interiorValidMask] > 0.0)
            ):
                return None
        return {
            "chrom": chrom,
            "startBP": int(bStart),
            "endBP": int(bEnd),
            "binSizeBP": int(binSizeBP),
            "normMatrix": signalMat,
            "validMask": validMask,
            "interiorStart": int(iStart),
            "interiorEnd": int(iEnd),
            "controlsApplied": controlsApplied,
            "sampleMultipliers": np.asarray(
                region["sampleMultipliers"], dtype=np.float64
            ),
        }

    totalMappableBP = sum(e - s for spans in spansByChrom.values() for s, e in spans)
    if totalMappableBP <= nBlocksVal * blockWidthBP:
        # small-genome fallback evaluates all covered normalization chromosomes directly
        interiorStepBP = max(binSizeBP, blockWidthBP - 2 * trimHalfBins * binSizeBP)
        for chrom, (covStartBP, covEndBP) in coveredByChrom.items():
            if covEndBP - covStartBP <= blockWidthBP:
                blk = _loadBlock(chrom, covStartBP, covEndBP, 0, 0, False)
                if blk is not None:
                    yield blk
                continue
            starts: list[int] = []
            pos = covStartBP
            while pos + blockWidthBP < covEndBP:
                starts.append(pos)
                pos += interiorStepBP
            lastStart = max(covStartBP, covEndBP - blockWidthBP)
            if not starts or starts[-1] != lastStart:
                starts.append(lastStart)
            for bStart in starts:
                bEnd = min(covEndBP, bStart + blockWidthBP)
                trimL = trimHalfBins if bStart > covStartBP else 0
                trimR = trimHalfBins if bEnd < covEndBP else 0
                blk = _loadBlock(chrom, bStart, bEnd, trimL, trimR, False)
                if blk is not None:
                    yield blk
        return

    eligibleSpans = [
        (chrom, s, e)
        for chrom, spans in spansByChrom.items()
        for s, e in spans
        if (e - s) >= blockWidthBP
    ]
    if not eligibleSpans:
        allSpans = [
            (chrom, s, e) for chrom, spans in spansByChrom.items() for s, e in spans
        ]
        stride = max(1, len(allSpans) // nBlocksVal)
        for chrom, s, e in allSpans[::stride][:nBlocksVal]:
            blk = _loadBlock(chrom, s, e, 0, 0, False)
            if blk is not None:
                yield blk
        return

    cumEnds: list[int] = []
    running = 0
    for _, s, e in eligibleSpans:
        running += e - s
        cumEnds.append(running)
    totalEligBP = running
    usedKeys: set[tuple[str, int, int]] = set()
    shiftSteps = (0, 1, -1, 2, -2, 3, -3, 4, -4)

    for bIdx in range(nBlocksVal):
        targetBP = (bIdx + 0.5) * (float(totalEligBP) / float(nBlocksVal))
        lo = 0
        hi = len(cumEnds) - 1
        while lo < hi:
            mid = (lo + hi) >> 1
            if cumEnds[mid] <= targetBP:
                lo = mid + 1
            else:
                hi = mid
        chrom, spanStart, spanEnd = eligibleSpans[lo]
        cumStart = 0 if lo == 0 else cumEnds[lo - 1]
        centerBP = float(spanStart) + (targetBP - float(cumStart))
        baseStart = (
            int(round((centerBP - 0.5 * blockWidthBP) / float(binSizeBP))) * binSizeBP
        )
        maxStart = spanEnd - blockWidthBP
        baseStart = max(spanStart, min(maxStart, baseStart))
        covStartBP, covEndBP = coveredByChrom[chrom]

        for shift in shiftSteps:
            candStart = max(spanStart, min(maxStart, baseStart + shift * blockWidthBP))
            candEnd = candStart + blockWidthBP
            key = (chrom, candStart, candEnd)
            if key in usedKeys:
                continue
            trimL = trimHalfBins if candStart > covStartBP else 0
            trimR = trimHalfBins if candEnd < covEndBP else 0
            blk = _loadBlock(chrom, candStart, candEnd, trimL, trimR, True)
            if blk is not None:
                usedKeys.add(key)
                yield blk
                break


def sampleCalibrationBlocks(
    reader: ccounts.Reader,
    normalization: ccounts.Normalization | PairedNormalization | None,
    config: RoccoConfig,
    baselineWindowBP: int,
    *,
    chromSizes: Mapping[str, int] | None = None,
    blacklistRanges: Mapping[str, Sequence[tuple[int, int]]] | None = None,
    scaleFactor: float = 1.0,
    nBlocks: int = _DEFAULT_PRIOR_BLOCK_COUNT,
    lowMemory: bool = False,
) -> Iterator[dict[str, Any]]:
    """Yield deterministic stratified 4w calibration blocks across normalization chromosomes."""
    activeIDs = tuple(sample.name for sample in config.inputParams.samples) + tuple(
        sample.name for sample in config.inputParams.uniqueControlSamples
    )
    return _sampleCalibrationBlocksFromParams(
        reader,
        normalization,
        baselineWindowBP,
        normChroms=config.genomeParams.normalizationChromosomes,
        fallbackChroms=config.genomeParams.chromosomes,
        chromSizes=(
            dict(chromSizes)
            if chromSizes is not None
            else dict(config.genomeParams.chromSizes)
        ),
        blacklistRanges=(
            blacklistRanges
            if blacklistRanges is not None
            else config.genomeParams.blacklistRanges
        ),
        scaleFactor=scaleFactor,
        nBlocks=nBlocks,
        lowMemory=lowMemory,
        sampleIDs=activeIDs,
    )


__all__ = [
    "PairedNormalization",
    "_longTrueRunMask",
    "buildNormalization",
    "buildSourceSpecs",
    "estimateLengthScale",
    "longAllZeroMask",
    "openCcountsReader",
    "openSourceSpecsReader",
    "readChromosomeTrack",
    "sampleCalibrationBlocks",
]
