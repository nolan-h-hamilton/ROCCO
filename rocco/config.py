"""YAML configuration loader, --set override parser, and schema validation."""

from __future__ import annotations

from collections.abc import Iterator, Mapping, Sequence
from copy import deepcopy
from dataclasses import asdict, dataclass, field, fields
import glob  # for yaml configs
import logging
import os
from pathlib import Path
import re
from typing import Any

import ccounts
import yaml

from ._checking import (
    checkBool,
    checkChoice,
    checkExistingFile,
    checkFloat,
    checkInt,
    checkOrderedBounds,
    checkStr,
    checkUnitInterval,
)
from .constants import (
    _DEFAULT_BROAD_UNSEEDED_QVALUE,
    _DEFAULT_BROAD_WEAK_Z,
    _DEFAULT_GAMMA,
    _DEFAULT_MIN_PEAK_SCORE,
    _DEFAULT_SCALE_MULTIPLIER,
    _DEFAULT_SCORE_COMPOSITE_THRESHOLD,
    _DEFAULT_SCORE_COMPOSITE_WEIGHTS,
    _DEFAULT_SCORE_MODE,
    _DEFAULT_SCORE_PROB_THRESHOLD,
    _DEFAULT_SCORE_SHOT_NOISE,
    _VALID_SCORE_MODES,
    resolveBlacklistRanges,
    resolveEffectiveGenomeSizeBP,
    resolveGenomeSizes,
)
from .singlecell import (
    _SC_DEFAULT_BARCODE_TAG,
    _SC_DEFAULT_COUNT_MODE,
    _SC_DEFAULT_FRAGMENTS_USE_READ_SUPPORT,
    _VALID_SC_COUNT_MODES,
    SingleCellConfig,
    SingleCellFitConfig,
    parseExactGroupList,
    parseFitSpecs,
)


logger = logging.getLogger(__name__)

_VALID_SOURCE_KINDS: frozenset[str] = frozenset({"BAM", "FRAGMENTS", "H5AD"})
_VALID_SAMPLE_ROLES: frozenset[str] = frozenset({"treatment", "control"})
_VALID_COUNT_MODES: frozenset[str] = frozenset(ccounts.countModes)
_RPGC_COUNT_MODES: frozenset[str] = frozenset(
    {"conservedFractionalOverlap", "coverage"}
)
_VALID_BAM_INPUT_MODES: frozenset[str] = frozenset(
    {"auto", "reads", "read1", "fragments"}
)
_VALID_NORM_METHODS: frozenset[str] = frozenset({"RPGC", "CPM", "RPKM", "SF", "NONE"})
_VALID_PEAK_MODES: frozenset[str] = frozenset({"narrow", "broad", "both"})
_VALID_BUDGET_MODES: frozenset[str] = frozenset({"proportional", "flat"})
_VALID_MATRIX_ROWS: frozenset[str] = frozenset({"cells", "pseudobulks"})

_CELL_METADATA_KEYS: frozenset[str] = frozenset(
    {"path", "barcodeColumn", "sampleColumn", "groupColumn"}
)
_SAMPLE_DICT_KEYS: frozenset[str] = frozenset(
    {
        "name",
        "path",
        "sourceKind",
        "format",
        "role",
        "countMode",
        "bamInputMode",
        "fragmentsUseReadSupport",
        "barcodeTag",
        "matrixRows",
        "cellMetadata",
        "metadataSample",
        "selectGroups",
        "selectedBarcodes",
        "barcodeAllowListFile",
        "barcodeGroupMapFile",
    }
)

_configOverrideMappings: frozenset[str] = frozenset(
    {
        "countingParams.cellMetadata",
        "scParams.cellMetadata",
        "peakParams.lengthScaleOptions",
    }
)

_LENGTH_SCALE_OPTION_KEYS: frozenset[str] = frozenset(
    f"peakParams.lengthScaleOptions.{field.name}"
    for field in fields(ccounts.LengthScaleOptions)
)

_configOverrideKeys: frozenset[str] = (
    frozenset(
        {
            "experimentName",
            "genomeParams.name",
            "genomeParams.chromSizesFile",
            "genomeParams.blacklistFile",
            "genomeParams.useBlacklist",
            "genomeParams.chromosomes",
            "genomeParams.excludeChroms",
            "genomeParams.excludeForNorm",
            "genomeParams.effectiveGenomeSizeBP",
            "inputParams.files",
            "inputParams.bamFiles",
            "inputParams.bamFilesControl",
            "inputParams.samples",
            "inputParams.sourceKind",
            "inputParams.signalTrack",
            "inputParams.sigmaTrack",
            "countingParams.intervalSizeBP",
            "countingParams.normMethod",
            "countingParams.scaleFactor",
            "countingParams.fixControl",
            "countingParams.pseudocount",
            "countingParams.countMode",
            "countingParams.bamInputMode",
            "countingParams.flagExclude",
            "countingParams.minMappingQuality",
            "countingParams.minTemplateLengthBP",
            "countingParams.maxTemplateLengthBP",
            "countingParams.shiftForward5p",
            "countingParams.shiftReverse5p",
            "countingParams.extendFrom5pBP",
            "countingParams.inferFragmentLength",
            "countingParams.fragmentsUseReadSupport",
            "countingParams.barcodeTag",
            "countingParams.cellMetadata.path",
            "countingParams.cellMetadata.barcodeColumn",
            "countingParams.cellMetadata.sampleColumn",
            "countingParams.cellMetadata.groupColumn",
            "countingParams.selectGroups",
            "countingParams.threads",
            "countingParams.lowMemory",
            "scParams.barcodeTag",
            "scParams.defaultCountMode",
            "scParams.fragmentsUseReadSupport",
            "scParams.cellMetadata.path",
            "scParams.cellMetadata.barcodeColumn",
            "scParams.cellMetadata.sampleColumn",
            "scParams.cellMetadata.groupColumn",
            "scParams.fits",
            "scParams.includeGroups",
            "scParams.excludeGroups",
            "peakParams.budget",
            "peakParams.budgetMode",
            "peakParams.scaleChromBudgets",
            "peakParams.gamma",
            "peakParams.selectionPenalty",
            "peakParams.scoreMode",
            "peakParams.scorePriorDF",
            "peakParams.scoreMinEffect",
            "peakParams.scoreShotNoise",
            "peakParams.scoreBgSharedVar",
            "peakParams.signalDetrend",
            "peakParams.scoreCompositeWeights",
            "peakParams.scoreCompositeThreshold",
            "peakParams.scoreProbThreshold",
            "peakParams.minLengthBP",
            "peakParams.peakMode",
            "peakParams.minPeakScore",
            "peakParams.broadMaxGapBP",
            "peakParams.broadUnseededQValue",
            "peakParams.broadWeakZ",
            "peakParams.lengthScaleBP",
            "peakParams.scaleMultiplier",
            "outputParams.outputFile",
            "outputParams.outputPrefix",
            "outputParams.writeSensitivity",
        }
    )
    | _configOverrideMappings
    | _LENGTH_SCALE_OPTION_KEYS
)

_SCALAR_PATH_KEYS: frozenset[str] = frozenset(
    {
        "genomeParams.chromSizesFile",
        "genomeParams.blacklistFile",
        "inputParams.signalTrack",
        "inputParams.sigmaTrack",
        "countingParams.cellMetadata.path",
        "scParams.cellMetadata.path",
        "outputParams.outputFile",
        "outputParams.outputPrefix",
    }
)

_GIVEN_TRACK_SUFFIXES: tuple[str, ...] = (
    ".bw",
    ".bigwig",
    ".bedgraph",
    ".bg",
    ".bdg",
    ".bedgraph.gz",
    ".bg.gz",
    ".bdg.gz",
    ".bedgraph.bgz",
    ".bg.bgz",
    ".bdg.bgz",
)


@dataclass(frozen=True)
class SampleConfig:
    """Validated per-sample input descriptor."""

    name: str
    path: str
    sourceKind: str
    countMode: str | None = None
    bamInputMode: str | None = None
    fragmentsUseReadSupport: bool | None = None
    barcodeTag: str | None = None
    matrixRows: str = "cells"
    cellMetadata: dict[str, str] | None = None
    metadataSample: str | None = None
    selectGroups: tuple[str, ...] | None = None
    selectedBarcodes: tuple[str, ...] | None = None
    barcodeAllowListFile: str | None = None
    barcodeGroupMapFile: str | None = None
    role: str = "treatment"


@dataclass(frozen=True)
class GenomeConfig:
    """Validated genome territory, sizes, and blacklist configuration."""

    name: str | None
    chromSizesFile: str | None
    blacklistFile: str | None
    useBlacklist: bool
    chromosomes: tuple[str, ...]
    excludeChroms: tuple[str, ...]
    excludeForNorm: tuple[str, ...]
    effectiveGenomeSizeBP: int
    chromSizes: dict[str, int]
    blacklistRanges: dict[str, tuple[tuple[int, int], ...]]
    normalizationChromosomes: tuple[str, ...]


@dataclass(frozen=True)
class InputConfig:
    """Validated input sample collection or paired given signal and sigma tracks."""

    samples: tuple[SampleConfig, ...]
    sourceKind: str | None
    controlSamples: tuple[SampleConfig, ...] = ()
    signalTrack: str | None = None
    sigmaTrack: str | None = None

    @property
    def hasControls(self) -> bool:
        return len(self.controlSamples) > 0

    @property
    def hasGivenTracks(self) -> bool:
        return self.signalTrack is not None and self.sigmaTrack is not None

    @property
    def uniqueControlSamples(self) -> tuple[SampleConfig, ...]:
        seen: set[str] = set()
        unique: list[SampleConfig] = []
        for sample in self.controlSamples:
            if sample.name not in seen:
                seen.add(sample.name)
                unique.append(sample)
        return tuple(unique)


@dataclass(frozen=True)
class CountingConfig:
    """Validated ccounts bin-counting, normalization, and single-cell settings."""

    intervalSizeBP: int
    normMethod: str
    scaleFactor: float
    countMode: str
    bamInputMode: str
    flagExclude: int
    minMappingQuality: int
    minTemplateLengthBP: int
    maxTemplateLengthBP: int | None
    shiftForward5p: int
    shiftReverse5p: int
    extendFrom5pBP: int | tuple[int, ...] | None
    inferFragmentLength: bool
    fragmentsUseReadSupport: bool
    barcodeTag: str
    cellMetadata: dict[str, str] | None
    selectGroups: tuple[str, ...] | None
    threads: int | str
    lowMemory: bool
    fixControl: bool = False
    pseudocount: float = 1.0


@dataclass(frozen=True)
class PeakConfig:
    """Validated inference, DP segmentation, and GLS peak settings."""

    budget: float | None
    budgetMode: str
    scaleChromBudgets: float
    gamma: float
    selectionPenalty: float | None
    scorePriorDF: float
    scoreMinEffect: float | None
    minLengthBP: int | None
    peakMode: str | None
    minPeakScore: float
    broadMaxGapBP: int | None
    lengthScaleBP: int | None
    scaleMultiplier: float
    lengthScaleOptions: dict[str, Any]
    scoreMode: str = _DEFAULT_SCORE_MODE
    scoreShotNoise: bool = _DEFAULT_SCORE_SHOT_NOISE
    scoreCompositeWeights: tuple[float, float, float] = _DEFAULT_SCORE_COMPOSITE_WEIGHTS
    scoreCompositeThreshold: float = _DEFAULT_SCORE_COMPOSITE_THRESHOLD
    scoreProbThreshold: float = _DEFAULT_SCORE_PROB_THRESHOLD
    broadUnseededQValue: float | None = _DEFAULT_BROAD_UNSEEDED_QVALUE
    broadWeakZ: float = _DEFAULT_BROAD_WEAK_Z
    signalDetrend: bool = True
    scoreBgSharedVar: float | str | None = None


@dataclass(frozen=True)
class OutputConfig:
    """Validated output BED and prefix settings."""

    outputFile: str
    outputPrefix: str | None = None
    writeSensitivity: bool = True


@dataclass(frozen=True)
class RoccoConfig(Mapping[str, Any]):
    """Complete validated ROCCO configuration."""

    experimentName: str
    genomeParams: GenomeConfig
    inputParams: InputConfig
    countingParams: CountingConfig
    peakParams: PeakConfig
    outputParams: OutputConfig
    scParams: SingleCellConfig = field(default_factory=SingleCellConfig)

    _FIELDS = (
        "experimentName",
        "genomeParams",
        "inputParams",
        "countingParams",
        "peakParams",
        "outputParams",
        "scParams",
    )

    def __getitem__(self, key: str) -> Any:
        if key in self._FIELDS:
            return getattr(self, key)
        raise KeyError(key)

    def __iter__(self) -> Iterator[str]:
        return iter(self._FIELDS)

    def __len__(self) -> int:
        return len(self._FIELDS)


def _checkBarcodeTag(value: Any, name: str) -> str:
    if (
        not isinstance(value, str)
        or len(value) != 2
        or not value.isascii()
        or not value.isalnum()
    ):
        raise ValueError(f"`{name}` must be a 2-character ASCII alphanumeric BAM tag")
    return value


def _parseCommaSafeStrList(
    value: Any,
    name: str,
    *,
    allowNone: bool = True,
) -> tuple[str, ...] | None:
    if value is None:
        return None if allowNone else ()
    tokens: list[str] = []
    if isinstance(value, str):
        rawItems = [value]
    elif isinstance(value, (list, tuple)):
        rawItems = list(value)
    else:
        raise ValueError(
            f"`{name}` must be a list of strings or comma-separated string"
        )

    for item in rawItems:
        if not isinstance(item, str):
            raise ValueError(
                f"`{name}` entries must be strings, got {type(item).__name__}"
            )
        for part in item.split(","):
            stripped = part.strip()
            if stripped:
                tokens.append(stripped)
    return tuple(dict.fromkeys(tokens))


def _resolveRelativePath(pathValue: Any, baseDir: Path) -> Any:
    if pathValue is None or not isinstance(pathValue, str):
        return pathValue
    stripped = pathValue.strip()
    if not stripped:
        return pathValue
    expanded = os.path.expanduser(stripped)
    if os.path.isabs(expanded):
        return os.path.normpath(expanded)
    return os.path.abspath(os.path.join(str(baseDir), expanded))


def _resolvePathsInSampleEntry(entry: Any, baseDir: Path) -> Any:
    if isinstance(entry, str):
        return _resolveRelativePath(entry, baseDir)
    if not isinstance(entry, Mapping):
        return entry
    updated = dict(entry)
    for key in ("path", "barcodeAllowListFile", "barcodeGroupMapFile"):
        if key in updated:
            updated[key] = _resolveRelativePath(updated[key], baseDir)
    if isinstance(updated.get("cellMetadata"), Mapping):
        meta = dict(updated["cellMetadata"])
        if "path" in meta:
            meta["path"] = _resolveRelativePath(meta["path"], baseDir)
        updated["cellMetadata"] = meta
    return updated


def _resolveConfigPathsInPlace(configData: dict[str, Any], baseDir: Path) -> None:
    # resolve flat dotted path keys first
    for key in _SCALAR_PATH_KEYS:
        if key in configData:
            configData[key] = _resolveRelativePath(configData[key], baseDir)
    for metaKey in ("countingParams.cellMetadata", "scParams.cellMetadata"):
        if isinstance(configData.get(metaKey), Mapping):
            meta = dict(configData[metaKey])
            if "path" in meta:
                meta["path"] = _resolveRelativePath(meta["path"], baseDir)
            configData[metaKey] = meta
    for listKey in (
        "inputParams.files",
        "inputParams.bamFiles",
        "inputParams.bamFilesControl",
    ):
        if isinstance(configData.get(listKey), list):
            configData[listKey] = [
                _resolveRelativePath(p, baseDir) for p in configData[listKey]
            ]
    if isinstance(configData.get("inputParams.samples"), list):
        configData["inputParams.samples"] = [
            _resolvePathsInSampleEntry(item, baseDir)
            for item in configData["inputParams.samples"]
        ]

    # resolve nested section path keys
    genomeSection = configData.get("genomeParams")
    if isinstance(genomeSection, dict):
        for field in ("chromSizesFile", "blacklistFile"):
            if field in genomeSection:
                genomeSection[field] = _resolveRelativePath(
                    genomeSection[field], baseDir
                )

    inputSection = configData.get("inputParams")
    if isinstance(inputSection, dict):
        for pathField in ("signalTrack", "sigmaTrack"):
            if pathField in inputSection:
                inputSection[pathField] = _resolveRelativePath(
                    inputSection[pathField], baseDir
                )
        for listField in ("files", "bamFiles", "bamFilesControl"):
            if isinstance(inputSection.get(listField), list):
                inputSection[listField] = [
                    _resolveRelativePath(p, baseDir) for p in inputSection[listField]
                ]
        if isinstance(inputSection.get("samples"), list):
            inputSection["samples"] = [
                _resolvePathsInSampleEntry(item, baseDir)
                for item in inputSection["samples"]
            ]

    for sectionKey in ("countingParams", "scParams"):
        metaSection = configData.get(sectionKey)
        if isinstance(metaSection, dict) and isinstance(
            metaSection.get("cellMetadata"), dict
        ):
            if "path" in metaSection["cellMetadata"]:
                metaSection["cellMetadata"]["path"] = _resolveRelativePath(
                    metaSection["cellMetadata"]["path"], baseDir
                )

    outputSection = configData.get("outputParams")
    if isinstance(outputSection, dict):
        for field in ("outputFile", "outputPrefix"):
            if field in outputSection:
                outputSection[field] = _resolveRelativePath(
                    outputSection[field], baseDir
                )


def _validateConfigKeys(configData: Mapping[str, Any]) -> None:
    pending: list[tuple[str, Mapping[str, Any]]] = [("", configData)]
    while pending:
        prefix, section = pending.pop()
        for name, value in section.items():
            if not isinstance(name, str):
                raise ValueError(f"Unknown configuration key {name!r}")
            key = f"{prefix}.{name}" if prefix else name
            if key in _configOverrideKeys:
                if key in _configOverrideMappings and isinstance(value, Mapping):
                    pending.append((key, value))
                elif key not in _configOverrideMappings and isinstance(value, Mapping):
                    raise ValueError(
                        f"Configuration key {key!r} does not accept a mapping"
                    )
            elif (isinstance(value, Mapping) or value is None) and any(
                known.startswith(f"{key}.") for known in _configOverrideKeys
            ):
                if isinstance(value, Mapping):
                    pending.append((key, value))
            else:
                raise ValueError(f"Unknown configuration key {key!r}")


def loadConfig(
    configSource: str | Path | Mapping[str, Any],
) -> dict[str, Any]:
    """Load and key-validate a YAML configuration file or mapping.

    Relative paths present in a YAML file are resolved against the config file
    directory so subsequent --set overrides can resolve relative to cwd.
    """
    configDir: Path | None = None
    if isinstance(configSource, Mapping):
        configData = deepcopy(dict(configSource))
    elif isinstance(configSource, (str, Path)):
        configPath = checkExistingFile(configSource, "Configuration file")
        configDir = configPath.resolve().parent
        with configPath.open("r", encoding="utf-8") as handle:
            try:
                loaded = yaml.safe_load(handle)
            except yaml.YAMLError as exc:
                raise ValueError(f"Invalid YAML in {configPath}: {exc}") from exc
        configData = {} if loaded is None else loaded
    else:
        raise TypeError("`configSource` must be a path or a mapping")

    if not isinstance(configData, Mapping):
        raise TypeError("Top-level YAML configuration must be a mapping")
    configData = deepcopy(dict(configData))
    _validateConfigKeys(configData)
    if configDir is not None:
        _resolveConfigPathsInPlace(configData, configDir)
    return configData


def applyConfigOverrides(
    configData: Mapping[str, Any],
    assignments: Sequence[str],
) -> dict[str, Any]:
    """Apply repeatable CLI --set KEY=VALUE overrides with rightmost-wins semantics."""
    result = deepcopy(dict(configData))
    cwd = Path.cwd()
    for assignment in assignments:
        if not isinstance(assignment, str):
            raise ValueError(f"Config override must be a string: {assignment!r}")
        key, separator, valueText = assignment.partition("=")
        if not separator or not key or not valueText or valueText.isspace():
            raise ValueError(f"Config override must use KEY=VALUE: {assignment!r}")
        if key not in _configOverrideKeys:
            raise ValueError(f"Unknown config override key {key!r}")
        try:
            value = yaml.safe_load(valueText)
        except yaml.YAMLError as error:
            raise ValueError(f"Invalid YAML value for {key!r}: {error}") from error
        if isinstance(value, Mapping):
            if key not in _configOverrideMappings:
                raise ValueError(f"Config override {key!r} does not accept a mapping")
            for field in value:
                if f"{key}.{field}" not in _configOverrideKeys:
                    raise ValueError(
                        f"Unknown config override key {key + '.' + str(field)!r}"
                    )
            value = dict(value)
            if (
                key in {"countingParams.cellMetadata", "scParams.cellMetadata"}
                and "path" in value
            ):
                value["path"] = _resolveRelativePath(value["path"], cwd)
        elif key in _SCALAR_PATH_KEYS:
            value = _resolveRelativePath(value, cwd)
        elif key in {
            "inputParams.files",
            "inputParams.bamFiles",
            "inputParams.bamFilesControl",
        } and isinstance(value, list):
            value = [_resolveRelativePath(item, cwd) for item in value]
        elif key == "inputParams.samples" and isinstance(value, list):
            value = [_resolvePathsInSampleEntry(item, cwd) for item in value]

        if key in _configOverrideMappings:
            for existingKey in tuple(result):
                if isinstance(existingKey, str) and existingKey.startswith(key + "."):
                    del result[existingKey]

        parts = key.split(".")
        if len(parts) == 1:
            result[key] = value
            continue
        if result.get(parts[0]) is None:
            result[parts[0]] = {}
        result.setdefault(parts[0], {})
        for prefixSize in range(1, len(parts) + 1):
            prefixKey = ".".join(parts[:prefixSize])
            if prefixKey not in result:
                continue
            if prefixSize == len(parts):
                result[prefixKey] = value
                continue
            if result[prefixKey] is None:
                result[prefixKey] = {}
            parent = result[prefixKey]
            for field in parts[prefixSize:-1]:
                if not isinstance(parent, dict):
                    raise ValueError(f"Cannot descend into a non-mapping for {key!r}")
                if parent.get(field) is None:
                    parent[field] = {}
                parent = parent[field]
            if not isinstance(parent, dict):
                raise ValueError(f"Cannot descend into a non-mapping for {key!r}")
            parent[parts[-1]] = value
    return result


def _cfgGet(
    configMap: Mapping[str, Any],
    dottedKey: str,
    defaultVal: Any = None,
) -> Any:
    if dottedKey in configMap:
        return configMap[dottedKey]
    currentVal: Any = configMap
    for keyPart in dottedKey.split("."):
        if isinstance(currentVal, Mapping) and keyPart in currentVal:
            currentVal = currentVal[keyPart]
        else:
            return defaultVal
    return currentVal


def _cfgHas(configMap: Mapping[str, Any], dottedKey: str) -> bool:
    if dottedKey in configMap:
        return True
    currentVal: Any = configMap
    for keyPart in dottedKey.split("."):
        if isinstance(currentVal, Mapping) and keyPart in currentVal:
            currentVal = currentVal[keyPart]
        else:
            return False
    return True


def _detectSourceKind(path: str) -> str:
    lower = Path(path).name.lower()
    if lower.endswith(".bam"):
        return "BAM"
    if lower.endswith(".h5ad"):
        return "H5AD"
    if lower.endswith(
        (
            ".fragments.tsv.gz",
            ".fragments.tsv.bgz",
            ".fragments.bed.gz",
            ".fragments.bed.bgz",
            ".tsv.gz",
            ".tsv.bgz",
            ".bed.gz",
            ".bed.bgz",
        )
    ):
        return "FRAGMENTS"
    if lower.endswith(
        (
            ".bedgraph",
            ".bg",
            ".bdg",
            ".bedgraph.gz",
            ".bg.gz",
            ".bdg.gz",
            ".bedgraph.bgz",
            ".bg.bgz",
            ".bdg.bgz",
        )
    ):
        raise ValueError(
            f"BEDGRAPH inputs are not supported ({path!r}); supported formats are BAM, FRAGMENTS, and H5AD"
        )
    raise ValueError(
        f"Could not infer sourceKind from {path!r}; supported formats are "
        "BAM, FRAGMENTS, and H5AD (set sourceKind explicitly to override)"
    )


def _normalizeSourceKind(value: Any, name: str) -> str | None:
    if value is None:
        return None
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"`{name}` must be a string in {sorted(_VALID_SOURCE_KINDS)}")
    kind = value.strip().upper()
    if kind == "BEDGRAPH":
        raise ValueError(
            f"BEDGRAPH inputs are not supported for `{name}`; expected one of {sorted(_VALID_SOURCE_KINDS)}"
        )
    if kind not in _VALID_SOURCE_KINDS:
        raise ValueError(
            f"Unsupported `{name}` {value!r}; expected one of {sorted(_VALID_SOURCE_KINDS)}"
        )
    return kind


def _defaultSampleName(path: str) -> str:
    name = Path(path).name
    for suffix in (
        ".fragments.tsv.gz",
        ".fragments.tsv.bgz",
        ".fragments.bed.gz",
        ".fragments.bed.bgz",
        ".tsv.gz",
        ".tsv.bgz",
        ".bed.gz",
        ".bed.bgz",
        ".gz",
        ".bam",
        ".h5ad",
    ):
        if name.lower().endswith(suffix) and len(name) > len(suffix):
            return name[: -len(suffix)]
    return Path(name).stem or name


def _validateCellMetadata(
    value: Any,
    name: str,
    baseDir: Path,
) -> dict[str, str] | None:
    if value is None:
        return None
    if not isinstance(value, Mapping):
        raise ValueError(f"`{name}` must be a mapping")
    unknown = set(value) - _CELL_METADATA_KEYS
    if unknown:
        raise ValueError(f"Unknown keys in `{name}`: {sorted(unknown)}")
    cleaned: dict[str, str] = {}
    for field in ("path", "barcodeColumn", "sampleColumn", "groupColumn"):
        raw = value.get(field)
        if raw is None:
            continue
        parsed = checkStr(raw, f"{name}.{field}")
        if parsed is not None:
            cleaned[field] = (
                _resolveRelativePath(parsed, baseDir) if field == "path" else parsed
            )
    return cleaned or None


def resolveBamExtensions(
    samples: Sequence[SampleConfig],
    configured: int | Sequence[int] | None,
    *,
    controlSamples: Sequence[SampleConfig] = (),
) -> dict[str, int | None]:
    """Map BAM sample names to configured 5' read extension lengths."""
    treatBams = [sample for sample in samples if sample.sourceKind == "BAM"]
    seenCtrl: set[str] = set()
    uniqueCtrlBams: list[SampleConfig] = []
    for sample in controlSamples:
        if sample.name not in seenCtrl:
            seenCtrl.add(sample.name)
            if sample.sourceKind == "BAM":
                uniqueCtrlBams.append(sample)
    allUniqueBams = treatBams + uniqueCtrlBams

    if configured is None or isinstance(configured, int):
        return {sample.name: configured for sample in allUniqueBams}

    if len(configured) == len(allUniqueBams):
        return {sample.name: int(ext) for sample, ext in zip(allUniqueBams, configured)}

    if uniqueCtrlBams and len(configured) == len(treatBams):
        extMap: dict[str, int | None] = {
            sample.name: int(ext) for sample, ext in zip(treatBams, configured)
        }
        # pair control BAMs with their matched treatment extensions (mean if a broadcast control spans differing values)
        for ctrl in uniqueCtrlBams:
            pairedExts = [
                int(extMap[treat.name])
                for treat, pairedCtrl in zip(samples, controlSamples)
                if pairedCtrl.name == ctrl.name
                and treat.name in extMap
                and extMap[treat.name] is not None
            ]
            extMap[ctrl.name] = (
                int(round(sum(pairedExts) / float(len(pairedExts))))
                if pairedExts
                else None
            )
        return extMap

    if uniqueCtrlBams:
        raise ValueError(
            f"extendFrom5pBP length ({len(configured)}) must match treatment BAM count "
            f"({len(treatBams)}) or total unique BAM count ({len(allUniqueBams)})"
        )
    raise ValueError(
        f"extendFrom5pBP length ({len(configured)}) must match BAM sample count ({len(treatBams)})"
    )


def _checkGivenTrackPath(rawPath: Any, name: str, baseDir: Path) -> str:
    parsed = checkStr(rawPath, name)
    resolved = _resolveRelativePath(parsed, baseDir)
    lower = Path(resolved).name.lower()
    if not lower.endswith(_GIVEN_TRACK_SUFFIXES):
        raise ValueError(
            f"Unsupported track format for `{name}` ({parsed!r}); "
            "expected BigWig (.bw, .bigWig) or bedGraph (.bedGraph, .bg, .bdg[.gz|.bgz])"
        )
    return str(resolved)


def _expandWildCards(path: str, baseDir: Path) -> list[str]:
    path = _resolveRelativePath(path, baseDir)
    if ("*" in path or "?" in path or "[" in path) and not os.path.isfile(path):
        return sorted(glob.glob(path)) or [path]
    return [path]


def _parseSamples(
    configMap: Mapping[str, Any],
    baseDir: Path,
) -> InputConfig:
    globalSourceKind = _normalizeSourceKind(
        _cfgGet(configMap, "inputParams.sourceKind", None),
        "inputParams.sourceKind",
    )
    hasFiles = _cfgHas(configMap, "inputParams.files") and (
        _cfgGet(configMap, "inputParams.files") is not None
    )
    hasBamFiles = _cfgHas(configMap, "inputParams.bamFiles") and (
        _cfgGet(configMap, "inputParams.bamFiles") is not None
    )
    hasSamples = _cfgHas(configMap, "inputParams.samples") and (
        _cfgGet(configMap, "inputParams.samples") is not None
    )
    hasSignalTrack = _cfgHas(configMap, "inputParams.signalTrack") and (
        _cfgGet(configMap, "inputParams.signalTrack") is not None
    )
    hasSigmaTrack = _cfgHas(configMap, "inputParams.sigmaTrack") and (
        _cfgGet(configMap, "inputParams.sigmaTrack") is not None
    )
    hasGivenTracks = hasSignalTrack or hasSigmaTrack
    rawControlFiles = _cfgGet(configMap, "inputParams.bamFilesControl", None)
    if rawControlFiles is not None:
        if not isinstance(rawControlFiles, list):
            raise ValueError(
                "`inputParams.bamFilesControl` must be a list of file paths"
            )
        for idx, item in enumerate(rawControlFiles):
            if not isinstance(item, str) or not item.strip():
                raise ValueError(
                    f"`inputParams.bamFilesControl[{idx}]` must be a non-empty path string"
                )
    hasBamFilesControl = bool(rawControlFiles)

    if hasGivenTracks:
        if hasFiles or hasBamFiles or hasSamples or hasBamFilesControl:
            raise ValueError(
                "Cannot combine `inputParams.signalTrack`/`sigmaTrack` with "
                "`samples`, `files`, `bamFiles`, or `bamFilesControl`"
            )
        if not (hasSignalTrack and hasSigmaTrack):
            raise ValueError(
                "Both `inputParams.signalTrack` and `inputParams.sigmaTrack` must be provided together"
            )
        if globalSourceKind is not None:
            raise ValueError(
                "`inputParams.sourceKind` cannot be set with `inputParams.signalTrack`/`sigmaTrack`"
            )
        signalPath = _checkGivenTrackPath(
            _cfgGet(configMap, "inputParams.signalTrack"),
            "inputParams.signalTrack",
            baseDir,
        )
        sigmaPath = _checkGivenTrackPath(
            _cfgGet(configMap, "inputParams.sigmaTrack"),
            "inputParams.sigmaTrack",
            baseDir,
        )
        return InputConfig(
            samples=(),
            sourceKind=None,
            controlSamples=(),
            signalTrack=signalPath,
            sigmaTrack=sigmaPath,
        )

    presentCount = int(hasFiles) + int(hasBamFiles) + int(hasSamples)
    if presentCount == 0:
        raise ValueError(
            "inputParams must define one of `samples`, `files`, `bamFiles`, "
            "or the pair `signalTrack` and `sigmaTrack`"
        )
    if presentCount > 1:
        raise ValueError(
            "inputParams must specify only one of `samples`, `files`, or `bamFiles`"
        )
    if hasSamples and hasBamFilesControl:
        raise ValueError(
            "Cannot combine `inputParams.samples` with `inputParams.bamFilesControl`; "
            "specify `role: control` entries inside `inputParams.samples` instead"
        )

    rawEntries: list[tuple[Any, str, str]] = []
    if hasSamples:
        rawSamples = _cfgGet(configMap, "inputParams.samples")
        if not isinstance(rawSamples, list) or len(rawSamples) == 0:
            raise ValueError("`inputParams.samples` must be a non-empty list")
        for idx, entry in enumerate(rawSamples):
            rawEntries.append((entry, "treatment", f"inputParams.samples[{idx}]"))
    else:
        keyName = "inputParams.files" if hasFiles else "inputParams.bamFiles"
        rawFiles = _cfgGet(configMap, keyName)
        if not isinstance(rawFiles, list) or len(rawFiles) == 0:
            raise ValueError(f"`{keyName}` must be a non-empty list of file paths")
        for idx, item in enumerate(rawFiles):
            if not isinstance(item, str) or not item.strip():
                raise ValueError(f"`{keyName}[{idx}]` must be a non-empty path string")
            for path in _expandWildCards(item, baseDir):
                rawEntries.append((path, "treatment", f"{keyName}[{idx}]"))
        if hasBamFilesControl and rawControlFiles is not None:
            for idx, item in enumerate(rawControlFiles):
                for path in _expandWildCards(item, baseDir):
                    rawEntries.append(
                        (path, "control", f"inputParams.bamFilesControl[{idx}]")
                    )

    treatmentSamples: list[SampleConfig] = []
    rawControlSamples: list[SampleConfig] = []
    usedNames: set[str] = set()
    anonControlByKey: dict[tuple[str, str], SampleConfig] = {}

    for entry, defaultRole, entryLabel in rawEntries:
        isAnonPathControl = False
        if isinstance(entry, str):
            pathStr = checkStr(entry, entryLabel)
            entryMap: Mapping[str, Any] = {}
            isAnonPathControl = defaultRole == "control"
        elif isinstance(entry, Mapping):
            unknown = set(entry) - _SAMPLE_DICT_KEYS
            if unknown:
                raise ValueError(f"Unknown keys in `{entryLabel}`: {sorted(unknown)}")
            pathStr = checkStr(entry.get("path"), f"{entryLabel}.path")
            entryMap = entry
        else:
            raise ValueError(f"`{entryLabel}` must be a path string or sample mapping")

        if hasSamples:
            paths = _expandWildCards(pathStr, baseDir)
            if len(paths) != 1:
                raise ValueError(
                    f"`{entryLabel}` expanded to {len(paths)} paths. Use one entry per source."
                )
            pathStr = paths[0]

        roleRaw = checkChoice(
            entryMap.get("role", defaultRole),
            f"{entryLabel}.role",
            _VALID_SAMPLE_ROLES,
        )
        assert roleRaw is not None

        sampleKind = _normalizeSourceKind(
            entryMap.get("sourceKind"),
            f"{entryLabel}.sourceKind",
        )
        formatKind = _normalizeSourceKind(
            entryMap.get("format"),
            f"{entryLabel}.format",
        )
        if (
            sampleKind is not None
            and formatKind is not None
            and sampleKind != formatKind
        ):
            logger.warning(
                "`%s.format` (%s) is ignored because `%s.sourceKind` (%s) is also set",
                entryLabel,
                formatKind,
                entryLabel,
                sampleKind,
            )
        if sampleKind is None:
            sampleKind = formatKind or globalSourceKind or _detectSourceKind(pathStr)

        if isAnonPathControl and (pathStr, sampleKind) in anonControlByKey:
            # reuse identical control file descriptor so shared paths open once in ccounts
            rawControlSamples.append(anonControlByKey[(pathStr, sampleKind)])
            continue

        explicitName = checkStr(
            entryMap.get("name"),
            f"{entryLabel}.name",
            allowNone=True,
        )
        if explicitName is not None:
            if explicitName in usedNames:
                raise ValueError(f"Duplicate sample name {explicitName!r}")
            sampleName = explicitName
        else:
            baseName = _defaultSampleName(pathStr)
            sampleName = baseName
            if sampleName in usedNames and roleRaw == "control":
                sampleName = f"{baseName}_control"
            suffixIdx = 1
            while sampleName in usedNames:
                sampleName = f"{baseName}_{suffixIdx}"
                suffixIdx += 1
        usedNames.add(sampleName)

        countMode = checkChoice(
            entryMap.get("countMode"),
            f"{entryLabel}.countMode",
            _VALID_COUNT_MODES,
            allowNone=True,
        )
        bamInputMode = checkChoice(
            entryMap.get("bamInputMode"),
            f"{entryLabel}.bamInputMode",
            _VALID_BAM_INPUT_MODES,
            allowNone=True,
        )

        fragSupportRaw = entryMap.get("fragmentsUseReadSupport")
        fragSupport = (
            None
            if fragSupportRaw is None
            else checkBool(
                fragSupportRaw,
                f"{entryLabel}.fragmentsUseReadSupport",
            )
        )

        barcodeTagRaw = entryMap.get("barcodeTag")
        barcodeTag = (
            None
            if barcodeTagRaw is None
            else _checkBarcodeTag(barcodeTagRaw, f"{entryLabel}.barcodeTag")
        )

        matrixRowsRaw = checkChoice(
            entryMap.get("matrixRows", "cells"),
            f"{entryLabel}.matrixRows",
            _VALID_MATRIX_ROWS,
        )
        assert matrixRowsRaw is not None
        if sampleKind != "H5AD" and matrixRowsRaw != "cells":
            raise ValueError(
                f"`matrixRows={matrixRowsRaw!r}` is only supported for H5AD samples"
            )

        if sampleKind == "H5AD":
            if countMode is not None:
                raise ValueError(
                    f"`countMode` cannot be set on {sampleKind} sample {sampleName!r}"
                )
            if bamInputMode is not None:
                raise ValueError(
                    f"`bamInputMode` cannot be set on {sampleKind} sample {sampleName!r}"
                )
            if fragSupport is not None:
                raise ValueError(
                    f"`fragmentsUseReadSupport` cannot be set on {sampleKind} sample {sampleName!r}"
                )
        elif sampleKind == "BAM" and fragSupport is True:
            raise ValueError(
                f"`fragmentsUseReadSupport=true` is not valid for BAM sample {sampleName!r}"
            )
        elif sampleKind == "FRAGMENTS" and bamInputMode is not None:
            raise ValueError(
                f"`bamInputMode` cannot be set on FRAGMENTS sample {sampleName!r}"
            )

        cellMetadata = _validateCellMetadata(
            entryMap.get("cellMetadata"),
            f"{entryLabel}.cellMetadata",
            baseDir,
        )
        metadataSample = checkStr(
            entryMap.get("metadataSample"),
            f"{entryLabel}.metadataSample",
            allowNone=True,
        )
        selectGroups = _parseCommaSafeStrList(
            entryMap.get("selectGroups"),
            f"{entryLabel}.selectGroups",
            allowNone=True,
        )
        rawBarcodes = entryMap.get("selectedBarcodes")
        selectedBarcodes: tuple[str, ...] | None = None
        if rawBarcodes is not None:
            if not isinstance(rawBarcodes, (list, tuple)) or len(rawBarcodes) == 0:
                raise ValueError(
                    f"`{entryLabel}.selectedBarcodes` must be a non-empty list of strings"
                )
            cleanedBarcodes: list[str] = []
            for bc in rawBarcodes:
                if not isinstance(bc, str) or not bc.strip():
                    raise ValueError(
                        f"`{entryLabel}.selectedBarcodes` entries must be non-empty strings"
                    )
                cleanedBarcodes.append(bc.strip())
            if len(set(cleanedBarcodes)) != len(cleanedBarcodes):
                raise ValueError(
                    f"`{entryLabel}.selectedBarcodes` contains duplicate barcodes"
                )
            selectedBarcodes = tuple(cleanedBarcodes)

        allowListRaw = checkStr(
            entryMap.get("barcodeAllowListFile"),
            f"{entryLabel}.barcodeAllowListFile",
            allowNone=True,
        )
        allowListFile = (
            None
            if allowListRaw is None
            else _resolveRelativePath(allowListRaw, baseDir)
        )
        groupMapRaw = checkStr(
            entryMap.get("barcodeGroupMapFile"),
            f"{entryLabel}.barcodeGroupMapFile",
            allowNone=True,
        )
        groupMapFile = (
            None if groupMapRaw is None else _resolveRelativePath(groupMapRaw, baseDir)
        )

        sampleObj = SampleConfig(
            name=sampleName,
            path=pathStr,
            sourceKind=sampleKind,
            countMode=countMode,
            bamInputMode=bamInputMode,
            fragmentsUseReadSupport=fragSupport,
            barcodeTag=barcodeTag,
            matrixRows=matrixRowsRaw,
            cellMetadata=cellMetadata,
            metadataSample=metadataSample,
            selectGroups=selectGroups,
            selectedBarcodes=selectedBarcodes,
            barcodeAllowListFile=allowListFile,
            barcodeGroupMapFile=groupMapFile,
            role=roleRaw,
        )
        if roleRaw == "control":
            rawControlSamples.append(sampleObj)
            if isAnonPathControl:
                anonControlByKey[(pathStr, sampleKind)] = sampleObj
        else:
            treatmentSamples.append(sampleObj)

    if len(treatmentSamples) < 3:
        raise ValueError(
            f"ROCCO requires at least 3 replicates/samples, got {len(treatmentSamples)}"
        )

    if len(rawControlSamples) not in (0, 1, len(treatmentSamples)):
        raise ValueError(
            f"Number of control sources ({len(rawControlSamples)}) must be 0, 1, "
            f"or equal to the number of treatment sources ({len(treatmentSamples)})"
        )
    if len(rawControlSamples) == 1:
        logger.info(
            "Only one control provided: broadcasting %s across all %d treatment samples",
            rawControlSamples[0].path,
            len(treatmentSamples),
        )
        controlSamples: tuple[SampleConfig, ...] = (rawControlSamples[0],) * len(
            treatmentSamples
        )
    else:
        controlSamples = tuple(rawControlSamples)

    return InputConfig(
        samples=tuple(treatmentSamples),
        sourceKind=globalSourceKind,
        controlSamples=controlSamples,
    )


def _parseGenomeConfig(
    configMap: Mapping[str, Any],
    baseDir: Path,
) -> GenomeConfig:
    genomeName = checkStr(
        _cfgGet(configMap, "genomeParams.name", None),
        "genomeParams.name",
        allowNone=True,
    )
    chromSizesFileRaw = checkStr(
        _cfgGet(configMap, "genomeParams.chromSizesFile", None),
        "genomeParams.chromSizesFile",
        allowNone=True,
    )
    chromSizesFile = (
        None
        if chromSizesFileRaw is None
        else _resolveRelativePath(chromSizesFileRaw, baseDir)
    )
    blacklistFileRaw = checkStr(
        _cfgGet(configMap, "genomeParams.blacklistFile", None),
        "genomeParams.blacklistFile",
        allowNone=True,
    )
    blacklistFile = (
        None
        if blacklistFileRaw is None
        else _resolveRelativePath(blacklistFileRaw, baseDir)
    )
    useBlacklist = checkBool(
        _cfgGet(configMap, "genomeParams.useBlacklist", True),
        "genomeParams.useBlacklist",
    )

    chromSizes = resolveGenomeSizes(
        genomeName=genomeName,
        chromSizesFile=chromSizesFile,
    )
    blacklistRanges = resolveBlacklistRanges(
        genomeName=genomeName,
        blacklistFile=blacklistFile,
        useBlacklist=useBlacklist,
        chromSizes=chromSizes,
    )

    requestedChroms = _parseCommaSafeStrList(
        _cfgGet(configMap, "genomeParams.chromosomes", None),
        "genomeParams.chromosomes",
        allowNone=True,
    )
    excludeChroms = (
        _parseCommaSafeStrList(
            _cfgGet(configMap, "genomeParams.excludeChroms", []),
            "genomeParams.excludeChroms",
            allowNone=False,
        )
        or ()
    )

    explicitExcludeForNorm = _cfgHas(configMap, "genomeParams.excludeForNorm") and (
        _cfgGet(configMap, "genomeParams.excludeForNorm") is not None
    )
    if explicitExcludeForNorm:
        excludeForNorm = (
            _parseCommaSafeStrList(
                _cfgGet(configMap, "genomeParams.excludeForNorm"),
                "genomeParams.excludeForNorm",
                allowNone=False,
            )
            or ()
        )
    else:
        excludeForNorm = ("chrX", "chrY", "chrM")

    if requestedChroms:
        unknownChroms = [c for c in requestedChroms if c not in chromSizes]
        if unknownChroms:
            raise ValueError(
                f"Unrecognized chromosomes in `genomeParams.chromosomes`: {unknownChroms}"
            )
        baseChroms = list(requestedChroms)
    elif chromSizesFile is not None:
        baseChroms = list(chromSizes.keys())
    elif genomeName is not None and genomeName in ccounts.standardChromosomes:
        baseChroms = [
            c for c in ccounts.standardChromosomes[genomeName] if c in chromSizes
        ]
    else:
        baseChroms = list(chromSizes.keys())

    excludeSet = set(excludeChroms)
    chromosomes = tuple(c for c in baseChroms if c not in excludeSet)
    if not chromosomes:
        raise ValueError(
            "No chromosomes remain after applying `genomeParams.excludeChroms`"
        )

    # restrict built-in assemblies to canonical contigs plus analyzed contigs for libraryTotals
    if chromSizesFile is not None:
        baseNormChroms = list(chromSizes.keys())
    elif genomeName is not None and genomeName in ccounts.standardChromosomes:
        baseNormChroms = list(
            dict.fromkeys(
                [
                    *(
                        c
                        for c in ccounts.standardChromosomes[genomeName]
                        if c in chromSizes
                    ),
                    *chromosomes,
                ]
            )
        )
    else:
        baseNormChroms = list(chromSizes.keys())

    excludeNormSet = set(excludeForNorm)
    normalizationChromosomes = tuple(
        c for c in baseNormChroms if c not in excludeNormSet
    )
    if not normalizationChromosomes and not explicitExcludeForNorm:
        normalizationChromosomes = tuple(baseNormChroms)

    explicitEGS = _cfgGet(configMap, "genomeParams.effectiveGenomeSizeBP", None)
    effectiveGenomeSizeBP = resolveEffectiveGenomeSizeBP(
        genomeName=genomeName,
        effectiveGenomeSizeBP=explicitEGS,
        chromSizes=chromSizes,
        blacklistRanges=blacklistRanges,
        excludeForNorm=excludeForNorm,
    )

    return GenomeConfig(
        name=genomeName,
        chromSizesFile=chromSizesFile,
        blacklistFile=blacklistFile,
        useBlacklist=useBlacklist,
        chromosomes=chromosomes,
        excludeChroms=excludeChroms,
        excludeForNorm=excludeForNorm,
        effectiveGenomeSizeBP=effectiveGenomeSizeBP,
        chromSizes=chromSizes,
        blacklistRanges=blacklistRanges,
        normalizationChromosomes=normalizationChromosomes,
    )


def _collectCellMetadataRaw(
    configMap: Mapping[str, Any],
    section: str,
) -> tuple[bool, Any]:
    prefix = f"{section}.cellMetadata"
    hasRoot = _cfgHas(configMap, prefix)
    rootVal = _cfgGet(configMap, prefix, None) if hasRoot else None
    dottedSubkeys = {
        fieldName: _cfgGet(configMap, f"{prefix}.{fieldName}")
        for fieldName in _CELL_METADATA_KEYS
        if _cfgHas(configMap, f"{prefix}.{fieldName}")
    }
    if not hasRoot and not dottedSubkeys:
        return False, None
    if rootVal is not None and not isinstance(rootVal, Mapping):
        return True, rootVal
    merged: dict[str, Any] = dict(rootVal or {})
    merged.update(dottedSubkeys)
    return True, (merged or None)


def _parseCountingAndSingleCellConfig(
    configMap: Mapping[str, Any],
    inputCfg: InputConfig,
    baseDir: Path,
) -> tuple[CountingConfig, SingleCellConfig]:
    hasIntervalSizeBP = _cfgHas(configMap, "countingParams.intervalSizeBP") and (
        _cfgGet(configMap, "countingParams.intervalSizeBP") is not None
    )
    if inputCfg.hasGivenTracks and not hasIntervalSizeBP:
        raise ValueError(
            "`countingParams.intervalSizeBP` is required when using "
            "`inputParams.signalTrack` and `inputParams.sigmaTrack`"
        )
    intervalSizeBP = checkInt(
        _cfgGet(configMap, "countingParams.intervalSizeBP", 100),
        "countingParams.intervalSizeBP",
        minVal=1,
    )

    allUniqueSamples = inputCfg.samples + inputCfg.uniqueControlSamples
    hasH5AD = any(sample.sourceKind == "H5AD" for sample in allUniqueSamples)
    hasBAM = any(sample.sourceKind == "BAM" for sample in allUniqueSamples)
    hasFragments = any(sample.sourceKind == "FRAGMENTS" for sample in allUniqueSamples)

    rawNorm = _cfgGet(configMap, "countingParams.normMethod", None)
    if inputCfg.hasGivenTracks:
        if rawNorm is None:
            normMethod = "NONE"
        else:
            parsedNorm = checkChoice(
                rawNorm,
                "countingParams.normMethod",
                _VALID_NORM_METHODS,
                uppercase=True,
            )
            if parsedNorm != "NONE":
                raise ValueError(
                    "Library normalization (`countingParams.normMethod`) is not supported "
                    f"for given signal/sigma tracks; got {parsedNorm!r}, expected 'NONE'"
                )
            normMethod = parsedNorm
    elif rawNorm is None:
        normMethod = "CPM" if hasH5AD else "RPGC"
    else:
        parsedNorm = checkChoice(
            rawNorm,
            "countingParams.normMethod",
            _VALID_NORM_METHODS,
            uppercase=True,
        )
        assert parsedNorm is not None
        normMethod = parsedNorm

    scaleFactor = checkFloat(
        _cfgGet(configMap, "countingParams.scaleFactor", 1.0),
        "countingParams.scaleFactor",
        minVal=0.0,
        minStrict=True,
    )
    fixControl = checkBool(
        _cfgGet(configMap, "countingParams.fixControl", False),
        "countingParams.fixControl",
    )
    pseudocount = checkFloat(
        _cfgGet(configMap, "countingParams.pseudocount", 1.0),
        "countingParams.pseudocount",
        minVal=0.0,
        minStrict=True,
    )

    hasCountMode = _cfgHas(configMap, "countingParams.countMode") and (
        _cfgGet(configMap, "countingParams.countMode") is not None
    )
    countMode = checkChoice(
        _cfgGet(configMap, "countingParams.countMode", _SC_DEFAULT_COUNT_MODE),
        "countingParams.countMode",
        _VALID_COUNT_MODES,
    )
    assert countMode is not None

    hasScDefaultCountMode = _cfgHas(configMap, "scParams.defaultCountMode") and (
        _cfgGet(configMap, "scParams.defaultCountMode") is not None
    )
    if hasScDefaultCountMode:
        scDefaultCountMode = checkChoice(
            _cfgGet(configMap, "scParams.defaultCountMode"),
            "scParams.defaultCountMode",
            _VALID_SC_COUNT_MODES,
        )
        assert scDefaultCountMode is not None
        if not hasFragments:
            logger.warning(
                "`scParams.defaultCountMode=%r` is ignored without FRAGMENTS inputs",
                scDefaultCountMode,
            )
        elif not hasBAM and hasCountMode and countMode != scDefaultCountMode:
            logger.warning(
                "`countingParams.countMode=%r` is ignored for FRAGMENTS inputs because `scParams.defaultCountMode=%r` is set",
                countMode,
                scDefaultCountMode,
            )
    else:
        scDefaultCountMode = (
            countMode if countMode in _VALID_SC_COUNT_MODES else _SC_DEFAULT_COUNT_MODE
        )

    bamInputMode = checkChoice(
        _cfgGet(configMap, "countingParams.bamInputMode", "auto"),
        "countingParams.bamInputMode",
        _VALID_BAM_INPUT_MODES,
    )
    assert bamInputMode is not None

    flagExclude = checkInt(
        _cfgGet(configMap, "countingParams.flagExclude", 3844),
        "countingParams.flagExclude",
        minVal=0,
        maxVal=65535,
    )
    minMappingQuality = checkInt(
        _cfgGet(configMap, "countingParams.minMappingQuality", 20),
        "countingParams.minMappingQuality",
        minVal=0,
        maxVal=255,
    )
    minTemplateLengthBP = checkInt(
        _cfgGet(configMap, "countingParams.minTemplateLengthBP", 0),
        "countingParams.minTemplateLengthBP",
        minVal=-1,
    )
    rawMaxTemplate = _cfgGet(configMap, "countingParams.maxTemplateLengthBP", None)
    maxTemplateLengthBP: int | None = None
    if rawMaxTemplate is not None:
        maxTemplateLengthBP = checkInt(
            rawMaxTemplate,
            "countingParams.maxTemplateLengthBP",
            minVal=1,
        )
        checkOrderedBounds(
            minTemplateLengthBP,
            maxTemplateLengthBP,
            "countingParams.minTemplateLengthBP",
            "countingParams.maxTemplateLengthBP",
        )

    shiftForward5p = checkInt(
        _cfgGet(configMap, "countingParams.shiftForward5p", 0),
        "countingParams.shiftForward5p",
    )
    shiftReverse5p = checkInt(
        _cfgGet(configMap, "countingParams.shiftReverse5p", 0),
        "countingParams.shiftReverse5p",
    )

    rawExtend = _cfgGet(configMap, "countingParams.extendFrom5pBP", None)
    extendFrom5pBP: int | tuple[int, ...] | None = None
    if rawExtend is not None:
        if isinstance(rawExtend, (list, tuple)):
            extendFrom5pBP = tuple(
                checkInt(
                    item,
                    f"countingParams.extendFrom5pBP[{idx}]",
                    minVal=1,
                )
                for idx, item in enumerate(rawExtend)
            )
        else:
            extendFrom5pBP = checkInt(
                rawExtend,
                "countingParams.extendFrom5pBP",
                minVal=1,
            )
    resolvedBamExtMap = (
        resolveBamExtensions(
            inputCfg.samples,
            extendFrom5pBP,
            controlSamples=inputCfg.controlSamples,
        )
        if hasBAM
        else {}
    )

    inferFragmentLength = checkBool(
        _cfgGet(configMap, "countingParams.inferFragmentLength", False),
        "countingParams.inferFragmentLength",
    )

    hasScReadSupport = _cfgHas(configMap, "scParams.fragmentsUseReadSupport")
    hasCountReadSupport = _cfgHas(configMap, "countingParams.fragmentsUseReadSupport")
    if hasScReadSupport:
        fragmentsUseReadSupport = checkBool(
            _cfgGet(
                configMap,
                "scParams.fragmentsUseReadSupport",
                _SC_DEFAULT_FRAGMENTS_USE_READ_SUPPORT,
            ),
            "scParams.fragmentsUseReadSupport",
        )
        if hasCountReadSupport:
            countReadSupport = checkBool(
                _cfgGet(
                    configMap,
                    "countingParams.fragmentsUseReadSupport",
                    _SC_DEFAULT_FRAGMENTS_USE_READ_SUPPORT,
                ),
                "countingParams.fragmentsUseReadSupport",
            )
            if countReadSupport != fragmentsUseReadSupport:
                logger.warning(
                    "`countingParams.fragmentsUseReadSupport` is ignored because `scParams.fragmentsUseReadSupport` is set"
                )
    else:
        fragmentsUseReadSupport = checkBool(
            _cfgGet(
                configMap,
                "countingParams.fragmentsUseReadSupport",
                _SC_DEFAULT_FRAGMENTS_USE_READ_SUPPORT,
            ),
            "countingParams.fragmentsUseReadSupport",
        )

    hasScBarcodeTag = _cfgHas(configMap, "scParams.barcodeTag")
    hasCountBarcodeTag = _cfgHas(configMap, "countingParams.barcodeTag")
    if hasScBarcodeTag:
        barcodeTag = _checkBarcodeTag(
            _cfgGet(configMap, "scParams.barcodeTag", _SC_DEFAULT_BARCODE_TAG),
            "scParams.barcodeTag",
        )
        if hasCountBarcodeTag:
            countBarcodeTag = _checkBarcodeTag(
                _cfgGet(
                    configMap, "countingParams.barcodeTag", _SC_DEFAULT_BARCODE_TAG
                ),
                "countingParams.barcodeTag",
            )
            if countBarcodeTag != barcodeTag:
                logger.warning(
                    "`countingParams.barcodeTag` (%s) is ignored because `scParams.barcodeTag` (%s) is set",
                    countBarcodeTag,
                    barcodeTag,
                )
    else:
        barcodeTag = _checkBarcodeTag(
            _cfgGet(configMap, "countingParams.barcodeTag", _SC_DEFAULT_BARCODE_TAG),
            "countingParams.barcodeTag",
        )

    hasScMeta, rawScMeta = _collectCellMetadataRaw(configMap, "scParams")
    hasCountMeta, rawCountMeta = _collectCellMetadataRaw(configMap, "countingParams")
    scMeta = (
        _validateCellMetadata(rawScMeta, "scParams.cellMetadata", baseDir)
        if hasScMeta
        else None
    )
    countMeta = (
        _validateCellMetadata(rawCountMeta, "countingParams.cellMetadata", baseDir)
        if hasCountMeta
        else None
    )
    if scMeta is not None and countMeta is not None and scMeta != countMeta:
        logger.warning(
            "`countingParams.cellMetadata` is ignored because `scParams.cellMetadata` is set"
        )
    cellMetadata = scMeta if scMeta is not None else countMeta

    fits, autoFits = parseFitSpecs(_cfgGet(configMap, "scParams.fits", None))
    rawIncludeGroups = parseExactGroupList(
        _cfgGet(configMap, "scParams.includeGroups", None),
        "scParams.includeGroups",
        allowNone=True,
    )
    rawExcludeGroups = (
        parseExactGroupList(
            _cfgGet(configMap, "scParams.excludeGroups", None),
            "scParams.excludeGroups",
            allowNone=False,
        )
        or ()
    )
    if (rawIncludeGroups is not None or rawExcludeGroups) and not autoFits:
        logger.warning(
            "`scParams.includeGroups` / `scParams.excludeGroups` are ignored unless `scParams.fits='auto'`"
        )
        includeGroups: tuple[str, ...] | None = None
        excludeGroups: tuple[str, ...] = ()
    else:
        includeGroups = rawIncludeGroups
        excludeGroups = rawExcludeGroups

    hasMultiFits = bool(autoFits or fits is not None)
    selectGroups = _parseCommaSafeStrList(
        _cfgGet(configMap, "countingParams.selectGroups", None),
        "countingParams.selectGroups",
        allowNone=True,
    )
    if hasMultiFits:
        if selectGroups is not None:
            logger.warning(
                "`countingParams.selectGroups` is ignored because `scParams.fits` is set"
            )
            selectGroups = None
        if any(sample.selectGroups is not None for sample in allUniqueSamples):
            logger.warning(
                "Per-sample `selectGroups` entries are ignored because `scParams.fits` is set"
            )

    rawThreads = _cfgGet(configMap, "countingParams.threads", "auto")
    if isinstance(rawThreads, str):
        if rawThreads.strip() != "auto":
            raise ValueError(
                '`countingParams.threads` must be a positive integer (1...65535) or "auto"'
            )
        threads: int | str = "auto"
    else:
        threads = checkInt(
            rawThreads,
            "countingParams.threads",
            minVal=1,
            maxVal=65535,
        )

    lowMemory = checkBool(
        _cfgGet(configMap, "countingParams.lowMemory", False),
        "countingParams.lowMemory",
    )

    def _effectiveCountMode(sample: SampleConfig) -> str:
        if sample.countMode is not None:
            return sample.countMode
        if sample.sourceKind == "FRAGMENTS":
            return scDefaultCountMode if hasScDefaultCountMode else countMode
        return countMode

    if normMethod == "RPGC":
        if hasH5AD:
            raise ValueError(
                "RPGC normalization is not supported for H5AD inputs; use `CPM` or `RPKM`"
            )
        for sample in allUniqueSamples:
            effectiveMode = _effectiveCountMode(sample)
            if effectiveMode not in _RPGC_COUNT_MODES:
                raise ValueError(
                    f"RPGC normalization requires countMode in {sorted(_RPGC_COUNT_MODES)}, "
                    f"got {effectiveMode!r} for sample {sample.name!r}; use `CPM` or `RPKM`"
                )

    if inferFragmentLength and extendFrom5pBP is not None:
        raise ValueError(
            "`countingParams.inferFragmentLength` cannot be combined with `extendFrom5pBP`"
        )

    if hasBAM:
        for sample in allUniqueSamples:
            if sample.sourceKind != "BAM":
                continue
            effectiveBamMode = sample.bamInputMode or bamInputMode
            sampleExtend = resolvedBamExtMap.get(sample.name)
            if effectiveBamMode == "fragments" and (
                sampleExtend is not None or inferFragmentLength
            ):
                raise ValueError(
                    f"`bamInputMode='fragments'` cannot be combined with `extendFrom5pBP` "
                    f"or `inferFragmentLength` for BAM sample {sample.name!r}"
                )

    if fragmentsUseReadSupport and not hasFragments:
        logger.warning(
            "`fragmentsUseReadSupport=true` is ignored without FRAGMENTS inputs"
        )
        fragmentsUseReadSupport = False

    if hasFragments:
        for sample in allUniqueSamples:
            if sample.sourceKind != "FRAGMENTS":
                continue
            effectiveMode = _effectiveCountMode(sample)
            if effectiveMode == "ffp":
                raise ValueError(
                    f"`countMode='ffp'` is BAM-only and cannot be used for FRAGMENTS sample {sample.name!r}"
                )

    if not hasBAM:
        bamOnlyViolations: list[str] = []
        if bamInputMode != "auto":
            bamOnlyViolations.append("bamInputMode")
        if flagExclude != 3844:
            bamOnlyViolations.append("flagExclude")
        if minMappingQuality != 20:
            bamOnlyViolations.append("minMappingQuality")
        if minTemplateLengthBP != 0:
            bamOnlyViolations.append("minTemplateLengthBP")
        if maxTemplateLengthBP is not None:
            bamOnlyViolations.append("maxTemplateLengthBP")
        if shiftForward5p != 0:
            bamOnlyViolations.append("shiftForward5p")
        if shiftReverse5p != 0:
            bamOnlyViolations.append("shiftReverse5p")
        if extendFrom5pBP is not None:
            bamOnlyViolations.append("extendFrom5pBP")
        if inferFragmentLength:
            bamOnlyViolations.append("inferFragmentLength")
        if bamOnlyViolations:
            raise ValueError(
                f"BAM-only counting options cannot be overridden without BAM inputs: "
                f"{bamOnlyViolations}"
            )

    if not hasBAM and not hasFragments and countMode != _SC_DEFAULT_COUNT_MODE:
        raise ValueError(
            f"`countingParams.countMode={countMode!r}` applies only to BAM or FRAGMENTS inputs"
        )

    if inputCfg.hasGivenTracks:
        givenViolations: list[str] = []
        if abs(scaleFactor - 1.0) > 1.0e-12:
            givenViolations.append("countingParams.scaleFactor")
        if fixControl:
            givenViolations.append("countingParams.fixControl")
        if (
            _cfgHas(configMap, "countingParams.pseudocount")
            and _cfgGet(configMap, "countingParams.pseudocount") is not None
        ):
            givenViolations.append("countingParams.pseudocount")
        if hasCountMode:
            givenViolations.append("countingParams.countMode")
        if hasScDefaultCountMode:
            givenViolations.append("scParams.defaultCountMode")
        if hasMultiFits:
            givenViolations.append("scParams.fits")
        if cellMetadata is not None:
            givenViolations.append("cellMetadata")
        if selectGroups is not None:
            givenViolations.append("countingParams.selectGroups")
        if hasScReadSupport or hasCountReadSupport:
            givenViolations.append("fragmentsUseReadSupport")
        if hasScBarcodeTag or hasCountBarcodeTag:
            givenViolations.append("barcodeTag")
        if givenViolations:
            raise ValueError(
                "Count-mode and single-cell options cannot be used with given "
                f"signal/sigma tracks: {givenViolations}"
            )

    for sample in allUniqueSamples:
        effectiveMeta = sample.cellMetadata or cellMetadata
        effectiveGroups = (
            None
            if hasMultiFits
            else (
                sample.selectGroups if sample.selectGroups is not None else selectGroups
            )
        )
        if effectiveMeta is not None:
            metaPath = effectiveMeta.get("path")
            if metaPath is not None and sample.barcodeGroupMapFile is not None:
                raise ValueError(
                    f"Sample {sample.name!r} cannot combine `cellMetadata.path` and `barcodeGroupMapFile`"
                )
            if (
                metaPath is None
                and sample.sourceKind != "H5AD"
                and any(
                    effectiveMeta.get(k) is not None
                    for k in ("barcodeColumn", "sampleColumn", "groupColumn")
                )
            ):
                raise ValueError(
                    f"`cellMetadata.path` is required for {sample.sourceKind} sample {sample.name!r}"
                )
        if hasMultiFits or effectiveGroups is not None:
            hasGroupColumn = (
                effectiveMeta is not None
                and effectiveMeta.get("groupColumn") is not None
            )
            if not hasGroupColumn and sample.barcodeGroupMapFile is None:
                sourceLabel = "`scParams.fits`" if hasMultiFits else "`selectGroups`"
                raise ValueError(
                    f"{sourceLabel} for sample {sample.name!r} requires "
                    "`cellMetadata.groupColumn` or `barcodeGroupMapFile`"
                )

    countingCfg = CountingConfig(
        intervalSizeBP=intervalSizeBP,
        normMethod=normMethod,
        scaleFactor=scaleFactor,
        countMode=countMode,
        bamInputMode=bamInputMode,
        flagExclude=flagExclude,
        minMappingQuality=minMappingQuality,
        minTemplateLengthBP=minTemplateLengthBP,
        maxTemplateLengthBP=maxTemplateLengthBP,
        shiftForward5p=shiftForward5p,
        shiftReverse5p=shiftReverse5p,
        extendFrom5pBP=extendFrom5pBP,
        inferFragmentLength=inferFragmentLength,
        fragmentsUseReadSupport=fragmentsUseReadSupport,
        barcodeTag=barcodeTag,
        cellMetadata=cellMetadata,
        selectGroups=selectGroups,
        threads=threads,
        lowMemory=lowMemory,
        fixControl=fixControl,
        pseudocount=pseudocount,
    )
    scCfg = SingleCellConfig(
        barcodeTag=barcodeTag,
        defaultCountMode=scDefaultCountMode,
        fragmentsUseReadSupport=fragmentsUseReadSupport,
        cellMetadata=cellMetadata,
        fits=fits,
        autoFits=autoFits,
        includeGroups=includeGroups,
        excludeGroups=excludeGroups,
    )
    return countingCfg, scCfg


def _parsePeakConfig(
    configMap: Mapping[str, Any],
    *,
    hasGivenTracks: bool = False,
) -> PeakConfig:
    rawBudget = _cfgGet(configMap, "peakParams.budget", None)
    budget = (
        None
        if rawBudget is None
        else checkUnitInterval(
            rawBudget,
            "peakParams.budget",
            includeZero=False,
            includeOne=True,
        )
    )
    rawBudgetMode = _cfgGet(configMap, "peakParams.budgetMode", None)
    budgetMode = (
        "proportional"
        if rawBudgetMode is None
        else checkChoice(
            rawBudgetMode,
            "peakParams.budgetMode",
            _VALID_BUDGET_MODES,
            lowercase=True,
        )
    )
    assert budgetMode is not None
    if budgetMode == "flat" and budget is None:
        raise ValueError(
            "`peakParams.budgetMode='flat'` requires `peakParams.budget` to be set"
        )
    scaleChromBudgets = checkFloat(
        _cfgGet(configMap, "peakParams.scaleChromBudgets", 1.0),
        "peakParams.scaleChromBudgets",
        minVal=0.0,
        minStrict=True,
    )
    rawGamma = _cfgGet(configMap, "peakParams.gamma", None)
    gamma = (
        _DEFAULT_GAMMA
        if rawGamma is None
        else checkFloat(rawGamma, "peakParams.gamma", minVal=0.0)
    )
    rawSelectionPenalty = _cfgGet(configMap, "peakParams.selectionPenalty", None)
    selectionPenalty = (
        None
        if rawSelectionPenalty is None
        else checkFloat(
            rawSelectionPenalty,
            "peakParams.selectionPenalty",
            minVal=0.0,
        )
    )
    if selectionPenalty is not None and (
        budget is not None
        or budgetMode != "proportional"
        or abs(scaleChromBudgets - 1.0) > 1.0e-12
    ):
        logger.warning(
            "`peakParams.selectionPenalty` is set and overrides `peakParams.budget`, "
            "`peakParams.budgetMode`, and `peakParams.scaleChromBudgets` during DP segmentation"
        )
    elif budget is not None and abs(scaleChromBudgets - 1.0) > 1.0e-12:
        logger.warning(
            "`peakParams.budget` and non-default `peakParams.scaleChromBudgets` are collinear "
            "and act through their product `budget * scaleChromBudgets`"
        )
    rawScoreMode = _cfgGet(configMap, "peakParams.scoreMode", None)
    scoreMode = (
        _DEFAULT_SCORE_MODE
        if rawScoreMode is None
        else str(
            checkChoice(
                rawScoreMode,
                "peakParams.scoreMode",
                _VALID_SCORE_MODES,
            )
        )
    )
    scorePriorDF = checkFloat(
        _cfgGet(configMap, "peakParams.scorePriorDF", 10.0),
        "peakParams.scorePriorDF",
        minVal=0.0,
        minStrict=True,
    )
    rawScoreMinEffect = _cfgGet(configMap, "peakParams.scoreMinEffect", None)
    scoreMinEffect = (
        None
        if rawScoreMinEffect is None
        else checkFloat(
            rawScoreMinEffect,
            "peakParams.scoreMinEffect",
            minVal=0.0,
        )
    )
    scoreShotNoise = checkBool(
        _cfgGet(configMap, "peakParams.scoreShotNoise", _DEFAULT_SCORE_SHOT_NOISE),
        "peakParams.scoreShotNoise",
    )
    hasCompWeights = _cfgHas(configMap, "peakParams.scoreCompositeWeights")
    rawCompWeights = _cfgGet(
        configMap,
        "peakParams.scoreCompositeWeights",
        _DEFAULT_SCORE_COMPOSITE_WEIGHTS,
    )
    if rawCompWeights is None:
        scoreCompositeWeights = _DEFAULT_SCORE_COMPOSITE_WEIGHTS
    elif isinstance(rawCompWeights, (list, tuple)) and len(rawCompWeights) == 3:
        scoreCompositeWeights = (
            checkFloat(
                rawCompWeights[0],
                "peakParams.scoreCompositeWeights[0]",
                minVal=0.0,
            ),
            checkFloat(
                rawCompWeights[1],
                "peakParams.scoreCompositeWeights[1]",
                minVal=0.0,
            ),
            checkFloat(
                rawCompWeights[2],
                "peakParams.scoreCompositeWeights[2]",
                minVal=0.0,
            ),
        )
    else:
        raise ValueError(
            "`peakParams.scoreCompositeWeights` must be a 3-element sequence [c1, c2, c3] of non-negative numbers"
        )
    hasCompThresh = _cfgHas(configMap, "peakParams.scoreCompositeThreshold")
    rawCompThresh = _cfgGet(
        configMap,
        "peakParams.scoreCompositeThreshold",
        _DEFAULT_SCORE_COMPOSITE_THRESHOLD,
    )
    scoreCompositeThreshold = (
        _DEFAULT_SCORE_COMPOSITE_THRESHOLD
        if rawCompThresh is None
        else checkFloat(
            rawCompThresh,
            "peakParams.scoreCompositeThreshold",
            minVal=0.0,
        )
    )
    hasProbThresh = _cfgHas(configMap, "peakParams.scoreProbThreshold")
    rawProbThresh = _cfgGet(
        configMap,
        "peakParams.scoreProbThreshold",
        _DEFAULT_SCORE_PROB_THRESHOLD,
    )
    scoreProbThreshold = (
        _DEFAULT_SCORE_PROB_THRESHOLD
        if rawProbThresh is None
        else checkFloat(
            rawProbThresh,
            "peakParams.scoreProbThreshold",
            minVal=0.0,
        )
    )
    if (hasCompWeights or hasCompThresh) and scoreMode != "composite":
        logger.warning(
            "`peakParams.scoreCompositeWeights` / `peakParams.scoreCompositeThreshold` "
            "are ignored unless `peakParams.scoreMode='composite'`"
        )
    if hasProbThresh and scoreMode != "prob":
        logger.warning(
            "`peakParams.scoreProbThreshold` is ignored unless `peakParams.scoreMode='prob'`"
        )
    if scoreMinEffect is not None and scoreMode in {"composite", "prob"}:
        logger.warning(
            "`peakParams.scoreMinEffect` applies to `student` / `wald` modes; "
            "use `peakParams.scoreCompositeThreshold` or `peakParams.scoreProbThreshold` for `%s`",
            scoreMode,
        )
    rawMinLengthBP = _cfgGet(configMap, "peakParams.minLengthBP", None)
    minLengthBP = (
        None
        if rawMinLengthBP is None
        else checkInt(rawMinLengthBP, "peakParams.minLengthBP", minVal=1)
    )

    hasPeakMode = _cfgHas(configMap, "peakParams.peakMode")
    defaultPeakMode = "both" if scoreMinEffect is None else "narrow"
    peakMode = checkChoice(
        _cfgGet(configMap, "peakParams.peakMode", defaultPeakMode)
        if hasPeakMode
        else defaultPeakMode,
        "peakParams.peakMode",
        _VALID_PEAK_MODES,
        allowNone=True,
    )
    if peakMode in {"broad", "both"}:
        if scoreMinEffect is not None:
            raise ValueError(
                "Broad peak mode requires z-score optimization (`scoreMinEffect: null`)"
            )

    defaultMinPeakScore = 0.0 if hasGivenTracks else _DEFAULT_MIN_PEAK_SCORE
    rawMinPeakScore = _cfgGet(configMap, "peakParams.minPeakScore", None)
    minPeakScore = checkFloat(
        defaultMinPeakScore if rawMinPeakScore is None else rawMinPeakScore,
        "peakParams.minPeakScore",
        minVal=0.0,
    )
    rawSignalDetrend = _cfgGet(configMap, "peakParams.signalDetrend", None)
    signalDetrend = (
        True
        if rawSignalDetrend is None
        else checkBool(rawSignalDetrend, "peakParams.signalDetrend")
    )
    if not hasGivenTracks and not signalDetrend:
        raise ValueError(
            "`peakParams.signalDetrend=false` applies only to given signal/sigma tracks"
        )

    rawScoreBgSharedVar = _cfgGet(configMap, "peakParams.scoreBgSharedVar", None)
    scoreBgSharedVar: float | str | None
    if not hasGivenTracks:
        if rawScoreBgSharedVar is not None:
            raise ValueError(
                "`peakParams.scoreBgSharedVar` applies only to given signal/sigma tracks"
            )
        scoreBgSharedVar = None
    elif rawScoreBgSharedVar is None:
        scoreBgSharedVar = 0.0
    elif isinstance(rawScoreBgSharedVar, str):
        bgModeStr = rawScoreBgSharedVar.strip().lower()
        if bgModeStr != "empirical":
            raise ValueError(
                "`peakParams.scoreBgSharedVar` must be `'empirical'` or a finite non-negative number"
            )
        scoreBgSharedVar = "empirical"
    else:
        scoreBgSharedVar = checkFloat(
            rawScoreBgSharedVar,
            "peakParams.scoreBgSharedVar",
            minVal=0.0,
        )

    rawBroadMaxGapBP = _cfgGet(configMap, "peakParams.broadMaxGapBP", None)
    broadMaxGapBP = (
        None
        if rawBroadMaxGapBP is None
        else checkInt(rawBroadMaxGapBP, "peakParams.broadMaxGapBP", minVal=1)
    )
    rawBroadUnseededQ = _cfgGet(
        configMap,
        "peakParams.broadUnseededQValue",
        _DEFAULT_BROAD_UNSEEDED_QVALUE,
    )
    broadUnseededQValue = (
        None
        if rawBroadUnseededQ is None
        else checkUnitInterval(
            rawBroadUnseededQ,
            "peakParams.broadUnseededQValue",
            includeZero=False,
            includeOne=True,
        )
    )
    rawBroadWeakZ = _cfgGet(configMap, "peakParams.broadWeakZ", None)
    broadWeakZ = (
        _DEFAULT_BROAD_WEAK_Z
        if rawBroadWeakZ is None
        else checkFloat(
            rawBroadWeakZ,
            "peakParams.broadWeakZ",
            minVal=0.0,
            minStrict=True,
        )
    )
    rawLengthScaleBP = _cfgGet(configMap, "peakParams.lengthScaleBP", None)
    lengthScaleBP = (
        None
        if rawLengthScaleBP is None
        else checkInt(rawLengthScaleBP, "peakParams.lengthScaleBP", minVal=1)
    )
    if hasGivenTracks and lengthScaleBP is None:
        raise ValueError(
            "`peakParams.lengthScaleBP` is required when using "
            "`inputParams.signalTrack` and `inputParams.sigmaTrack`"
        )
    scaleMultiplier = checkFloat(
        _cfgGet(configMap, "peakParams.scaleMultiplier", _DEFAULT_SCALE_MULTIPLIER),
        "peakParams.scaleMultiplier",
        minVal=0.0,
        minStrict=True,
    )
    rawLengthScaleOptions = _cfgGet(configMap, "peakParams.lengthScaleOptions", {})
    if rawLengthScaleOptions is None:
        lengthScaleOptionValues: dict[str, Any] = {}
    elif isinstance(rawLengthScaleOptions, Mapping):
        lengthScaleOptionValues = dict(rawLengthScaleOptions)
    else:
        raise ValueError("`peakParams.lengthScaleOptions` must be a mapping or null")
    validOptionNames = {field.name for field in fields(ccounts.LengthScaleOptions)}
    unknownOptionKeys = sorted(set(lengthScaleOptionValues) - validOptionNames)
    if unknownOptionKeys:
        raise ValueError(
            f"Unknown `peakParams.lengthScaleOptions` keys: {unknownOptionKeys}"
        )
    for optionName in validOptionNames:
        dottedKey = f"peakParams.lengthScaleOptions.{optionName}"
        if _cfgHas(configMap, dottedKey):
            lengthScaleOptionValues[optionName] = _cfgGet(configMap, dottedKey)
    if hasGivenTracks and lengthScaleOptionValues:
        logger.warning(
            "`peakParams.lengthScaleOptions` is ignored for given signal/sigma tracks "
            "because `peakParams.lengthScaleBP` is provided"
        )
    if hasGivenTracks:
        if (
            _cfgHas(configMap, "peakParams.scorePriorDF")
            and _cfgGet(configMap, "peakParams.scorePriorDF") is not None
        ):
            logger.warning(
                "`peakParams.scorePriorDF` is ignored for given signal/sigma tracks"
            )
        if (
            _cfgHas(configMap, "peakParams.scoreShotNoise")
            and _cfgGet(configMap, "peakParams.scoreShotNoise") is not None
        ):
            logger.warning(
                "`peakParams.scoreShotNoise` is ignored for given signal/sigma tracks"
            )
    rawLengthScaleBinSize = lengthScaleOptionValues.get("binSizeBP")
    if rawLengthScaleBinSize is not None:
        lengthScaleOptionValues["binSizeBP"] = checkInt(
            rawLengthScaleBinSize,
            "peakParams.lengthScaleOptions.binSizeBP",
            minVal=1,
        )
    lengthScaleOptions = asdict(ccounts.LengthScaleOptions(**lengthScaleOptionValues))

    return PeakConfig(
        budget=budget,
        budgetMode=budgetMode,
        scaleChromBudgets=scaleChromBudgets,
        gamma=gamma,
        selectionPenalty=selectionPenalty,
        scorePriorDF=scorePriorDF,
        scoreMinEffect=scoreMinEffect,
        minLengthBP=minLengthBP,
        peakMode=peakMode,
        minPeakScore=minPeakScore,
        broadMaxGapBP=broadMaxGapBP,
        lengthScaleBP=lengthScaleBP,
        scaleMultiplier=scaleMultiplier,
        lengthScaleOptions=lengthScaleOptions,
        scoreMode=scoreMode,
        scoreShotNoise=scoreShotNoise,
        scoreCompositeWeights=scoreCompositeWeights,
        scoreCompositeThreshold=scoreCompositeThreshold,
        scoreProbThreshold=scoreProbThreshold,
        broadUnseededQValue=broadUnseededQValue,
        broadWeakZ=broadWeakZ,
        signalDetrend=signalDetrend,
        scoreBgSharedVar=scoreBgSharedVar,
    )


def _safeExperimentName(experimentName: str) -> str:
    # collapse whitespace and unsafe path characters so derived filenames stay one component
    safeName = re.sub(r"[^A-Za-z0-9._-]+", "_", experimentName).strip("._-")
    if not safeName:
        raise ValueError(
            "`experimentName` must contain at least one alphanumeric character "
            "to derive default output filenames; set `outputParams.outputPrefix` "
            "or `outputParams.outputFile` explicitly"
        )
    return safeName


def _experimentOutputStem(experimentName: str) -> str:
    return f"{_safeExperimentName(experimentName)}_peaks"


def _parseOutputConfig(
    configMap: Mapping[str, Any],
    baseDir: Path,
    *,
    experimentName: str = "rocco",
    hasMultiFits: bool = False,
) -> OutputConfig:
    prefixRaw = checkStr(
        _cfgGet(configMap, "outputParams.outputPrefix", None),
        "outputParams.outputPrefix",
        allowNone=True,
    )
    outputPrefix = (
        None if prefixRaw is None else _resolveRelativePath(prefixRaw, baseDir)
    )

    hasOutputFile = _cfgHas(configMap, "outputParams.outputFile")
    rawOutputFileVal = (
        _cfgGet(configMap, "outputParams.outputFile", None) if hasOutputFile else None
    )
    outputFileRaw = checkStr(
        rawOutputFileVal,
        "outputParams.outputFile",
        allowNone=True,
    )
    if hasMultiFits:
        if outputPrefix is None:
            outputPrefix = _resolveRelativePath(
                _safeExperimentName(experimentName), baseDir
            )
        if outputFileRaw is not None:
            logger.warning(
                "`outputParams.outputFile` is ignored when `scParams.fits` is set; using prefix %s",
                outputPrefix,
            )
        outputFile = f"{outputPrefix}.bed"
    elif outputFileRaw is not None:
        outputFile = _resolveRelativePath(outputFileRaw, baseDir)
    elif outputPrefix is not None:
        outputFile = f"{outputPrefix}.bed"
    else:
        defaultStem = _experimentOutputStem(experimentName)
        outputFile = _resolveRelativePath(f"{defaultStem}.bed", baseDir)

    writeSensitivity = checkBool(
        _cfgGet(configMap, "outputParams.writeSensitivity", True),
        "outputParams.writeSensitivity",
    )
    return OutputConfig(
        outputFile=outputFile,
        outputPrefix=outputPrefix,
        writeSensitivity=writeSensitivity,
    )


def resolveConfig(
    configSource: str | Path | Mapping[str, Any] | RoccoConfig,
    overrides: Sequence[str] | None = None,
    *,
    baseDir: str | Path | None = None,
) -> RoccoConfig:
    """Load, override, and validate a complete ROCCO configuration."""
    if isinstance(configSource, RoccoConfig):
        if overrides:
            raise ValueError(
                "Cannot apply `--set` overrides to an already-resolved RoccoConfig"
            )
        return configSource

    rawConfig = loadConfig(configSource)
    if overrides:
        rawConfig = applyConfigOverrides(rawConfig, overrides)

    resolvedBaseDir = Path(baseDir).resolve() if baseDir is not None else Path.cwd()
    experimentName = (
        checkStr(
            _cfgGet(rawConfig, "experimentName", "rocco"),
            "experimentName",
            allowNone=True,
        )
        or "rocco"
    )
    genomeParams = _parseGenomeConfig(rawConfig, resolvedBaseDir)
    inputParams = _parseSamples(rawConfig, resolvedBaseDir)
    countingParams, scParams = _parseCountingAndSingleCellConfig(
        rawConfig, inputParams, resolvedBaseDir
    )
    if (
        countingParams.normMethod != "NONE"
        and not genomeParams.normalizationChromosomes
    ):
        raise ValueError(
            "No normalization chromosomes remain after applying `genomeParams.excludeForNorm`"
        )
    peakParams = _parsePeakConfig(
        rawConfig,
        hasGivenTracks=inputParams.hasGivenTracks,
    )
    outputParams = _parseOutputConfig(
        rawConfig,
        resolvedBaseDir,
        experimentName=experimentName,
        hasMultiFits=scParams.hasMultiFits,
    )

    return RoccoConfig(
        experimentName=experimentName,
        genomeParams=genomeParams,
        inputParams=inputParams,
        countingParams=countingParams,
        peakParams=peakParams,
        outputParams=outputParams,
        scParams=scParams,
    )


__all__ = [
    "CountingConfig",
    "GenomeConfig",
    "InputConfig",
    "OutputConfig",
    "PeakConfig",
    "RoccoConfig",
    "SampleConfig",
    "SingleCellConfig",
    "SingleCellFitConfig",
    "_configOverrideKeys",
    "_configOverrideMappings",
    "applyConfigOverrides",
    "loadConfig",
    "resolveBamExtensions",
    "resolveConfig",
]
