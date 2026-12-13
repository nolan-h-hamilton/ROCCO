"""Single-cell metadata checking, group discovery, and multi-fit execution."""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, replace
import json
import logging
from pathlib import Path
import re
from typing import TYPE_CHECKING, Any

import ccounts
import numpy as np


if TYPE_CHECKING:
    from .config import InputConfig, OutputConfig, RoccoConfig, SampleConfig


logger = logging.getLogger(__name__)

_SC_DEFAULT_BARCODE_TAG: str = "CB"
_SC_DEFAULT_COUNT_MODE: str = "conservedFractionalOverlap"
_SC_DEFAULT_FRAGMENTS_USE_READ_SUPPORT: bool = False
_VALID_SC_COUNT_MODES: frozenset[str] = frozenset(
    {"coverage", "fiveprime", "center", "conservedFractionalOverlap"}
)
_FIT_NAME_RE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_-]*")
_MIN_RETAINED_DONORS: int = 3


@dataclass(frozen=True)
class SingleCellFitConfig:
    """Named group selection for one single-cell fit."""

    name: str
    selectGroups: tuple[str, ...]


@dataclass(frozen=True)
class SingleCellConfig:
    """Checked single-cell settings and optional multi-fit specification."""

    barcodeTag: str = _SC_DEFAULT_BARCODE_TAG
    defaultCountMode: str = _SC_DEFAULT_COUNT_MODE
    fragmentsUseReadSupport: bool = _SC_DEFAULT_FRAGMENTS_USE_READ_SUPPORT
    cellMetadata: dict[str, str] | None = None
    fits: tuple[SingleCellFitConfig, ...] | None = None
    autoFits: bool = False
    includeGroups: tuple[str, ...] | None = None
    excludeGroups: tuple[str, ...] = ()

    @property
    def hasMultiFits(self) -> bool:
        return bool(self.autoFits or self.fits is not None)


def parseExactGroupList(
    value: Any,
    name: str,
    *,
    allowNone: bool = True,
) -> tuple[str, ...] | None:
    """Parse a list of exact group labels without splitting on commas."""
    if value is None:
        return None if allowNone else ()
    if not isinstance(value, (list, tuple)):
        raise ValueError(f"`{name}` must be a list of non-empty strings")
    cleaned: list[str] = []
    for item in value:
        if not isinstance(item, str) or not item:
            raise ValueError(f"`{name}` entries must be non-empty strings")
        cleaned.append(item)
    return tuple(dict.fromkeys(cleaned))


def parseFitSpecs(
    rawFits: Any,
) -> tuple[tuple[SingleCellFitConfig, ...] | None, bool]:
    """Check `scParams.fits` as None, `'auto'`, or a list of named fits."""
    if rawFits is None:
        return None, False
    if isinstance(rawFits, str):
        if rawFits.strip().lower() == "auto":
            return None, True
        raise ValueError(
            "`scParams.fits` must be `'auto'` or a non-empty list of fit mappings"
        )
    if not isinstance(rawFits, list) or not rawFits:
        raise ValueError(
            "`scParams.fits` must be `'auto'` or a non-empty list of fit mappings"
        )

    parsed: list[SingleCellFitConfig] = []
    seenNames: set[str] = set()
    for fit in rawFits:
        if not isinstance(fit, Mapping) or set(fit) != {"name", "selectGroups"}:
            raise ValueError("Each fit requires `name` and `selectGroups`")
        name = fit["name"]
        if not isinstance(name, str) or _FIT_NAME_RE.fullmatch(name) is None:
            raise ValueError(
                "Fit names must use letters, digits, underscores, or hyphens"
            )
        folded = name.casefold()
        if folded in seenNames:
            raise ValueError(f"Duplicate fit name: {name}")
        seenNames.add(folded)

        groups = fit["selectGroups"]
        if (
            not isinstance(groups, list)
            or not groups
            or any(not isinstance(group, str) or not group for group in groups)
        ):
            raise ValueError(f"Fit `{name}` requires a non-empty `selectGroups` list")
        if len(set(groups)) != len(groups):
            raise ValueError(f"Fit `{name}` contains duplicate group names")
        parsed.append(SingleCellFitConfig(name=name, selectGroups=tuple(groups)))
    return tuple(parsed), False


def formatFitName(groupLabel: str, usedCasefolded: set[str]) -> str:
    """Convert a group label into a unique safe filename."""
    base = re.sub(r"[^A-Za-z0-9_-]+", "_", groupLabel).strip("_-")
    if not base or not base[0].isalnum():
        base = f"fit_{base}" if base else "fit"
    candidate = base
    suffix = 2
    while candidate.casefold() in usedCasefolded:
        candidate = f"{base}_{suffix}"
        suffix += 1
    usedCasefolded.add(candidate.casefold())
    return candidate


def _selectionMetadataForDiscovery(
    sample: SampleConfig,
    sharedMetadata: Mapping[str, str] | None,
) -> tuple[dict[str, Any], str | None]:
    query: dict[str, Any] = {}
    if sample.barcodeGroupMapFile is not None:
        query["barcodeGroupMapFile"] = sample.barcodeGroupMapFile
    else:
        meta = sample.cellMetadata if sample.cellMetadata is not None else sharedMetadata
        if meta:
            query.update(meta)
        # supply H5AD path when obs columns are read without external metadata path
        if sample.sourceKind == "H5AD" and query.get("path") is None:
            query["path"] = sample.path

    if sample.barcodeAllowListFile is not None:
        query["barcodeAllowListFile"] = sample.barcodeAllowListFile
    if sample.selectedBarcodes is not None:
        query["barcodes"] = tuple(sample.selectedBarcodes)

    sampleVal: str | None = None
    if query.get("sampleColumn") is not None:
        sampleVal = (
            sample.metadataSample if sample.metadataSample is not None else sample.name
        )
    return query, sampleVal


def discoverAutoFits(config: RoccoConfig) -> tuple[SingleCellFitConfig, ...]:
    """Discover per-group fits from treatment metadata under `scParams.fits: auto`."""
    scCfg = config.scParams
    discovered: set[str] = set()
    for sample in config.inputParams.samples:
        queryMeta, sampleVal = _selectionMetadataForDiscovery(
            sample, scCfg.cellMetadata
        )
        groupMap = ccounts.selectionGroups(queryMeta, sampleValue=sampleVal)
        for groupName, barcodes in groupMap.items():
            if barcodes:
                discovered.add(str(groupName))

    orderedGroups = sorted(discovered)
    if scCfg.includeGroups is not None:
        missing = [group for group in scCfg.includeGroups if group not in discovered]
        if missing:
            logger.warning(
                "Requested `scParams.includeGroups` absent from metadata: %s",
                missing,
            )
        orderedGroups = [group for group in scCfg.includeGroups if group in discovered]
    if scCfg.excludeGroups:
        excludeSet = set(scCfg.excludeGroups)
        orderedGroups = [group for group in orderedGroups if group not in excludeSet]

    usedNames: set[str] = set()
    return tuple(
        SingleCellFitConfig(
            name=formatFitName(group, usedNames),
            selectGroups=(group,),
        )
        for group in orderedGroups
    )


def _sliceBamExtensionsForRetained(
    inputCfg: InputConfig,
    retainedIndices: Sequence[int],
    configuredExtend: int | tuple[int, ...] | None,
) -> int | tuple[int, ...] | None:
    if configuredExtend is None or isinstance(configuredExtend, int):
        return configuredExtend
    from .config import resolveBamExtensions

    extMap = resolveBamExtensions(
        inputCfg.samples,
        configuredExtend,
        controlSamples=inputCfg.controlSamples,
    )
    keptTreat = tuple(inputCfg.samples[idx] for idx in retainedIndices)
    keptCtrl = (
        tuple(inputCfg.controlSamples[idx] for idx in retainedIndices)
        if inputCfg.hasControls
        else ()
    )
    keptTreatBams = [sample for sample in keptTreat if sample.sourceKind == "BAM"]
    seenCtrl: set[str] = set()
    keptUniqueCtrlBams: list[SampleConfig] = []
    for sample in keptCtrl:
        if sample.name not in seenCtrl:
            seenCtrl.add(sample.name)
            if sample.sourceKind == "BAM":
                keptUniqueCtrlBams.append(sample)

    allKeptBams = keptTreatBams + keptUniqueCtrlBams
    if not allKeptBams:
        return None
    if all(extMap.get(sample.name) is not None for sample in allKeptBams):
        return tuple(int(extMap[sample.name]) for sample in allKeptBams)
    if keptTreatBams and all(
        extMap.get(sample.name) is not None for sample in keptTreatBams
    ):
        return tuple(int(extMap[sample.name]) for sample in keptTreatBams)
    return None


def _jsonDefault(obj: Any) -> Any:
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.floating):
        return float(obj)
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, Path):
        return str(obj)
    if isinstance(obj, (set, frozenset)):
        return sorted(obj)
    raise TypeError(f"Object of type {type(obj).__name__} is not JSON serializable")


def _writeFitsSummary(summaryPath: Path, summaries: Sequence[Mapping[str, Any]]) -> None:
    summaryPath.parent.mkdir(parents=True, exist_ok=True)
    summaryPath.write_text(
        json.dumps(list(summaries), indent=2, default=_jsonDefault) + "\n",
        encoding="utf-8",
    )


def _isEmptySelection(info: Mapping[str, Any]) -> bool:
    if info.get("selectedCellCount") == 0:
        return True
    return (
        info.get("sourceKind") == "H5AD"
        and info.get("selectedBarcodes") is not None
        and not info.get("selectedBarcodes")
    )


def executeSingleCellFits(
    config: RoccoConfig,
    runSingleFitFn: Callable[..., dict[str, Any]],
) -> dict[str, Any]:
    """Run two-pass donor screening and consensus peak calling across `scParams.fits`."""
    from .config import OutputConfig
    from .readtracks import openCcountsReader

    scCfg = config.scParams
    fitSpecs = scCfg.fits if scCfg.fits is not None else discoverAutoFits(config)
    multiFitPrefix = config.outputParams.outputPrefix
    if not multiFitPrefix:
        raise ValueError("Multi-fit execution requires a resolved output prefix")
    summaryPath = Path(f"{multiFitPrefix}_singleCellFits.json")
    summaryPath.parent.mkdir(parents=True, exist_ok=True)

    summaries: list[dict[str, Any]] = []
    if not fitSpecs:
        logger.warning(
            "No single-cell fits were discovered; writing empty manifest %s",
            summaryPath,
        )
        _writeFitsSummary(summaryPath, summaries)
        return {
            "experimentName": config.experimentName,
            "summaryFile": str(summaryPath),
            "fits": summaries,
        }

    baseTreatments = config.inputParams.samples
    baseControls = config.inputParams.controlSamples
    hasControls = config.inputParams.hasControls
    normMethod = config.countingParams.normMethod
    useNormChroms = normMethod in ("RPGC", "CPM", "RPKM")

    for fit in fitSpecs:
        fitTreatments = tuple(
            replace(sample, selectGroups=fit.selectGroups) for sample in baseTreatments
        )
        if hasControls:
            ctrlByName = {
                sample.name: replace(sample, selectGroups=fit.selectGroups)
                for sample in config.inputParams.uniqueControlSamples
            }
            fitControls = tuple(ctrlByName[sample.name] for sample in baseControls)
        else:
            fitControls = ()

        fitPrefix = f"{multiFitPrefix}_{fit.name}"
        fitOutput = OutputConfig(
            outputFile=f"{fitPrefix}.bed",
            outputPrefix=fitPrefix,
            writeSensitivity=config.outputParams.writeSensitivity,
        )
        fitSc = replace(
            scCfg,
            fits=None,
            autoFits=False,
            includeGroups=None,
            excludeGroups=(),
        )
        fitConfig = replace(
            config,
            inputParams=replace(
                config.inputParams,
                samples=fitTreatments,
                controlSamples=fitControls,
            ),
            countingParams=replace(config.countingParams, selectGroups=None),
            outputParams=fitOutput,
            scParams=fitSc,
        )

        summary: dict[str, Any] = {
            "fit": fit.name,
            "selectGroups": list(fit.selectGroups),
            "retainedDonors": [],
            "omittedDonors": [],
            "cellCounts": {},
            "controlCellCounts": {},
            "outputPrefix": fitPrefix,
            "outputFile": None,
            "narrowPeakFile": None,
            "gappedPeakFile": None,
            "broadPeakFile": None,
            "sensitivityFile": None,
            "status": "skipped",
        }
        summaries.append(summary)

        try:
            with openCcountsReader(
                fitConfig, chromSizes=fitConfig.genomeParams.chromSizes
            ) as reader:
                infos = reader.sourceInfo
                omissionReasons: dict[int, str] = {}
                candidates: list[int] = []

                # pass 1: omit donors with empty cell selection
                for idx, treat in enumerate(fitTreatments):
                    summary["cellCounts"][treat.name] = infos[treat.name][
                        "selectedCellCount"
                    ]
                    pairKeys = (
                        (treat.name, fitControls[idx].name)
                        if hasControls
                        else (treat.name,)
                    )
                    if any(_isEmptySelection(infos[key]) for key in pairKeys):
                        omissionReasons[idx] = "empty cell selection"
                    else:
                        candidates.append(idx)

                for ctrl in fitConfig.inputParams.uniqueControlSamples:
                    summary["controlCellCounts"][ctrl.name] = infos[ctrl.name][
                        "selectedCellCount"
                    ]

                if len(candidates) < _MIN_RETAINED_DONORS:
                    summary["retainedDonors"] = [
                        fitTreatments[idx].name for idx in candidates
                    ]
                    summary["omittedDonors"] = [
                        {
                            "donor": fitTreatments[idx].name,
                            "reason": omissionReasons[idx],
                        }
                        for idx in range(len(fitTreatments))
                        if idx in omissionReasons
                    ]
                    summary["reason"] = (
                        "zero donors"
                        if not candidates
                        else f"fewer than {_MIN_RETAINED_DONORS} retained donors ({len(candidates)})"
                    )
                    logger.warning(
                        "Skipping fit %s: %s", fit.name, summary["reason"]
                    )
                    continue

                # pass 2: omit donors with zero events on shared chromosomes
                candTreatIDs = tuple(fitTreatments[idx].name for idx in candidates)
                candCtrlIDs = (
                    tuple(dict.fromkeys(fitControls[idx].name for idx in candidates))
                    if hasControls
                    else ()
                )
                candidateIDs = candTreatIDs + candCtrlIDs
                screenBaseChroms = (
                    fitConfig.genomeParams.normalizationChromosomes
                    if useNormChroms
                    else fitConfig.genomeParams.chromosomes
                )
                territory = reader.commonFeatureTerritory(
                    chromosomes=list(screenBaseChroms),
                    sampleIDs=candidateIDs,
                )
                screenChroms = tuple(territory["usedChromosomes"])
                if not screenChroms:
                    summary["retainedDonors"] = [
                        fitTreatments[idx].name for idx in candidates
                    ]
                    summary["omittedDonors"] = [
                        {
                            "donor": fitTreatments[idx].name,
                            "reason": omissionReasons[idx],
                        }
                        for idx in range(len(fitTreatments))
                        if idx in omissionReasons
                    ]
                    summary["reason"] = "no shared chromosomes"
                    logger.warning(
                        "Skipping fit %s: %s", fit.name, summary["reason"]
                    )
                    continue

                screeningTotals = reader.libraryTotals(
                    chromosomes=screenChroms,
                    sampleIDs=candidateIDs,
                )
                retained: list[int] = []
                for idx in candidates:
                    pairKeys = (
                        (fitTreatments[idx].name, fitControls[idx].name)
                        if hasControls
                        else (fitTreatments[idx].name,)
                    )
                    if any(
                        screeningTotals.records[key]["eventMass"] <= 0
                        for key in pairKeys
                    ):
                        omissionReasons[idx] = "zero usable events"
                    else:
                        retained.append(idx)

                summary["retainedDonors"] = [
                    fitTreatments[idx].name for idx in retained
                ]
                summary["omittedDonors"] = [
                    {
                        "donor": fitTreatments[idx].name,
                        "reason": omissionReasons[idx],
                    }
                    for idx in range(len(fitTreatments))
                    if idx in omissionReasons
                ]
                if len(retained) < _MIN_RETAINED_DONORS:
                    summary["reason"] = (
                        "zero donors"
                        if not retained
                        else f"fewer than {_MIN_RETAINED_DONORS} retained donors ({len(retained)})"
                    )
                    logger.warning(
                        "Skipping fit %s: %s", fit.name, summary["reason"]
                    )
                    continue

                keptTreatments = tuple(fitTreatments[idx] for idx in retained)
                keptControls = (
                    tuple(fitControls[idx] for idx in retained)
                    if hasControls
                    else ()
                )
                keptInput = replace(
                    fitConfig.inputParams,
                    samples=keptTreatments,
                    controlSamples=keptControls,
                )
                slicedExtend = _sliceBamExtensionsForRetained(
                    fitConfig.inputParams,
                    retained,
                    fitConfig.countingParams.extendFrom5pBP,
                )
                keptConfig = replace(
                    fitConfig,
                    inputParams=keptInput,
                    countingParams=replace(
                        fitConfig.countingParams,
                        extendFrom5pBP=slicedExtend,
                    ),
                )
                retainedIDs = tuple(sample.name for sample in keptTreatments) + tuple(
                    sample.name for sample in keptInput.uniqueControlSamples
                )
                precomputedTotals = (
                    screeningTotals.forSources(retainedIDs) if useNormChroms else None
                )

                logger.info(
                    "Running fit %s (%d/%d donors retained): groups=%s",
                    fit.name,
                    len(retained),
                    len(fitTreatments),
                    list(fit.selectGroups),
                )
                result = runSingleFitFn(
                    keptConfig,
                    reader=reader,
                    precomputedTotals=precomputedTotals,
                )
                summary["outputFile"] = result.get("outputFile")
                summary["narrowPeakFile"] = result.get("narrowPeakFile")
                summary["gappedPeakFile"] = result.get("gappedPeakFile")
                summary["broadPeakFile"] = result.get("broadPeakFile")
                summary["sensitivityFile"] = result.get("sensitivityFile")
                summary["chromosomes"] = result.get("chromosomes")
                summary["normalization"] = result.get("normalization")
                summary["lengthScale"] = result.get("lengthScale")
                summary["status"] = "completed"
        except Exception as exc:
            summary["status"] = "failed"
            summary["error"] = str(exc)
            _writeFitsSummary(summaryPath, summaries)
            raise

    _writeFitsSummary(summaryPath, summaries)
    return {
        "experimentName": config.experimentName,
        "summaryFile": str(summaryPath),
        "fits": summaries,
    }


__all__ = [
    "SingleCellConfig",
    "SingleCellFitConfig",
    "discoverAutoFits",
    "executeSingleCellFits",
    "formatFitName",
    "parseExactGroupList",
    "parseFitSpecs",
]
