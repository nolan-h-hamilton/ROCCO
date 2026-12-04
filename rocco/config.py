"""YAML configuration loader, --set override parser, and schema validation."""

from __future__ import annotations

from collections.abc import Iterator, Mapping, Sequence
from copy import deepcopy
from dataclasses import asdict, dataclass, fields
import os
from pathlib import Path
from typing import Any

import ccounts
import numpy as np
import yaml

from .constants import (
    resolveBlacklistRanges,
    resolveEffectiveGenomeSizeBP,
    resolveGenomeSizes,
)


_VALID_SOURCE_KINDS: frozenset[str] = frozenset(ccounts.sourceKinds)
_COUNT_SOURCE_KINDS: frozenset[str] = frozenset({"BAM", "FRAGMENTS", "H5AD"})
_VALID_COUNT_MODES: frozenset[str] = frozenset(ccounts.countModes)
_RPGC_COUNT_MODES: frozenset[str] = frozenset(
    {"conservedFractionalOverlap", "coverage"}
)
_VALID_BAM_INPUT_MODES: frozenset[str] = frozenset(
    {"auto", "reads", "read1", "fragments"}
)
_VALID_NORM_METHODS: frozenset[str] = frozenset(
    {"RPGC", "CPM", "RPKM", "SF", "NONE"}
)
_VALID_PEAK_MODES: frozenset[str] = frozenset({"narrow", "broad", "both"})
_VALID_MATRIX_ROWS: frozenset[str] = frozenset({"cells", "pseudobulks"})

_CELL_METADATA_KEYS: frozenset[str] = frozenset(
    {"path", "barcodeColumn", "sampleColumn", "groupColumn"}
)
_SAMPLE_DICT_KEYS: frozenset[str] = frozenset(
    {
        "name",
        "path",
        "sourceKind",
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
    {"countingParams.cellMetadata", "peakParams.lengthScaleOptions"}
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
            "inputParams.samples",
            "inputParams.sourceKind",
            "countingParams.intervalSizeBP",
            "countingParams.normMethod",
            "countingParams.scaleFactor",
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
            "peakParams.budget",
            "peakParams.thresholdMode",
            "peakParams.fdrAlpha",
            "peakParams.budgetBootstrapDraws",
            "peakParams.budgetThresholdZ",
            "peakParams.budgetBootstrapSeed",
            "peakParams.localBootstrapRadius",
            "peakParams.numNullBlocks",
            "peakParams.scaleChromBudgets",
            "peakParams.budgetPosteriorQuantile",
            "peakParams.gamma",
            "peakParams.gammaMode",
            "peakParams.selectionPenalty",
            "peakParams.scoreLowerBoundZ",
            "peakParams.broadScoreLowerBoundZ",
            "peakParams.scorePriorDF",
            "peakParams.scoreMinEffect",
            "peakParams.minLengthBP",
            "peakParams.peakMode",
            "peakParams.minPeakScore",
            "peakParams.broadMaxGapBP",
            "peakParams.broadMinPeakBP",
            "peakParams.lengthScaleBP",
            "peakParams.ecdfSamples",
            "peakParams.ecdfSeed",
            "outputParams.outputFile",
            "outputParams.peakSidecarPrefix",
        }
    )
    | _configOverrideMappings
    | _LENGTH_SCALE_OPTION_KEYS
)

_SCALAR_PATH_KEYS: frozenset[str] = frozenset(
    {
        "genomeParams.chromSizesFile",
        "genomeParams.blacklistFile",
        "countingParams.cellMetadata.path",
        "outputParams.outputFile",
        "outputParams.peakSidecarPrefix",
    }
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
    """Validated input sample collection and track role."""

    samples: tuple[SampleConfig, ...]
    sourceKind: str | None
    trackRole: str  # "counts" or "prescored"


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


@dataclass(frozen=True)
class PeakConfig:
    """Validated inference, DP segmentation, and empirical-null peak settings."""

    budget: float | None
    thresholdMode: str
    fdrAlpha: float
    budgetBootstrapDraws: int
    budgetThresholdZ: float
    budgetBootstrapSeed: int
    localBootstrapRadius: bool
    numNullBlocks: int
    scaleChromBudgets: float
    budgetPosteriorQuantile: float
    gamma: float
    gammaMode: str
    selectionPenalty: float | None
    scoreLowerBoundZ: float
    broadScoreLowerBoundZ: float
    scorePriorDF: float
    scoreMinEffect: float | None
    minLengthBP: int | None
    peakMode: str | None
    minPeakScore: float
    broadMaxGapBP: int | None
    broadMinPeakBP: int
    lengthScaleBP: int | None
    lengthScaleOptions: dict[str, Any]
    ecdfSamples: int
    ecdfSeed: int


@dataclass(frozen=True)
class OutputConfig:
    """Validated output BED and sidecar prefix settings."""

    outputFile: str
    peakSidecarPrefix: str | None


@dataclass(frozen=True)
class RoccoConfig(Mapping[str, Any]):
    """Complete validated 5-section ROCCO configuration."""

    experimentName: str
    genomeParams: GenomeConfig
    inputParams: InputConfig
    countingParams: CountingConfig
    peakParams: PeakConfig
    outputParams: OutputConfig

    _FIELDS = (
        "experimentName",
        "genomeParams",
        "inputParams",
        "countingParams",
        "peakParams",
        "outputParams",
    )

    def __getitem__(self, key: str) -> Any:
        if key in self._FIELDS:
            return getattr(self, key)
        raise KeyError(key)

    def __iter__(self) -> Iterator[str]:
        return iter(self._FIELDS)

    def __len__(self) -> int:
        return len(self._FIELDS)


def _isBool(value: Any) -> bool:
    return isinstance(value, (bool, np.bool_))


def _checkBool(value: Any, name: str) -> bool:
    if not isinstance(value, bool):
        raise ValueError(f"`{name}` must be a boolean")
    return value


def _checkInt(
    value: Any,
    name: str,
    *,
    minVal: int | None = None,
    maxVal: int | None = None,
) -> int:
    if _isBool(value) or not isinstance(value, (int, np.integer)):
        raise ValueError(f"`{name}` must be an integer")
    intVal = int(value)
    if minVal is not None and intVal < minVal:
        raise ValueError(f"`{name}` must be >= {minVal}, got {intVal}")
    if maxVal is not None and intVal > maxVal:
        raise ValueError(f"`{name}` must be <= {maxVal}, got {intVal}")
    return intVal


def _checkFloat(
    value: Any,
    name: str,
    *,
    minVal: float | None = None,
    minStrict: bool = False,
    maxVal: float | None = None,
    maxStrict: bool = False,
) -> float:
    if _isBool(value) or not isinstance(value, (int, float, np.integer, np.floating)):
        raise ValueError(f"`{name}` must be a finite number")
    floatVal = float(value)
    if not np.isfinite(floatVal):
        raise ValueError(f"`{name}` must be finite")
    if minVal is not None:
        if minStrict and not (floatVal > minVal):
            raise ValueError(f"`{name}` must be > {minVal}, got {floatVal}")
        if not minStrict and not (floatVal >= minVal):
            raise ValueError(f"`{name}` must be >= {minVal}, got {floatVal}")
    if maxVal is not None:
        if maxStrict and not (floatVal < maxVal):
            raise ValueError(f"`{name}` must be < {maxVal}, got {floatVal}")
        if not maxStrict and not (floatVal <= maxVal):
            raise ValueError(f"`{name}` must be <= {maxVal}, got {floatVal}")
    return floatVal


def _checkOptionalStr(value: Any, name: str) -> str | None:
    if value is None:
        return None
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"`{name}` must be a non-empty string")
    return value.strip()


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
        raise ValueError(f"`{name}` must be a list of strings or comma-separated string")

    for item in rawItems:
        if not isinstance(item, str):
            raise ValueError(f"`{name}` entries must be strings, got {type(item).__name__}")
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
    if isinstance(configData.get("countingParams.cellMetadata"), Mapping):
        meta = dict(configData["countingParams.cellMetadata"])
        if "path" in meta:
            meta["path"] = _resolveRelativePath(meta["path"], baseDir)
        configData["countingParams.cellMetadata"] = meta
    for listKey in ("inputParams.files", "inputParams.bamFiles"):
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
                genomeSection[field] = _resolveRelativePath(genomeSection[field], baseDir)

    inputSection = configData.get("inputParams")
    if isinstance(inputSection, dict):
        for listField in ("files", "bamFiles"):
            if isinstance(inputSection.get(listField), list):
                inputSection[listField] = [
                    _resolveRelativePath(p, baseDir) for p in inputSection[listField]
                ]
        if isinstance(inputSection.get("samples"), list):
            inputSection["samples"] = [
                _resolvePathsInSampleEntry(item, baseDir)
                for item in inputSection["samples"]
            ]

    countingSection = configData.get("countingParams")
    if isinstance(countingSection, dict) and isinstance(
        countingSection.get("cellMetadata"), dict
    ):
        if "path" in countingSection["cellMetadata"]:
            countingSection["cellMetadata"]["path"] = _resolveRelativePath(
                countingSection["cellMetadata"]["path"], baseDir
            )

    outputSection = configData.get("outputParams")
    if isinstance(outputSection, dict):
        for field in ("outputFile", "peakSidecarPrefix"):
            if field in outputSection:
                outputSection[field] = _resolveRelativePath(outputSection[field], baseDir)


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
                    raise ValueError(f"Configuration key {key!r} does not accept a mapping")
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
        configPath = Path(configSource)
        if not configPath.is_file():
            raise FileNotFoundError(f"Configuration file not found: {configPath}")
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
            if key == "countingParams.cellMetadata" and "path" in value:
                value["path"] = _resolveRelativePath(value["path"], cwd)
        elif key in _SCALAR_PATH_KEYS:
            value = _resolveRelativePath(value, cwd)
        elif key in {"inputParams.files", "inputParams.bamFiles"} and isinstance(
            value, list
        ):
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
        return "BEDGRAPH"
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
    if lower.endswith(".bgz"):
        return "BEDGRAPH"
    raise ValueError(
        f"Could not infer sourceKind from {path!r}; supported formats are "
        "BAM, FRAGMENTS, BEDGRAPH, and H5AD (set sourceKind explicitly to override)"
    )


def _normalizeSourceKind(value: Any, name: str) -> str | None:
    if value is None:
        return None
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"`{name}` must be a string in {sorted(_VALID_SOURCE_KINDS)}")
    kind = value.strip().upper()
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
        ".bedgraph.gz",
        ".bedgraph.bgz",
        ".bedgraph",
        ".bdg.gz",
        ".bdg.bgz",
        ".bdg",
        ".bg.gz",
        ".bg.bgz",
        ".bg",
        ".tsv.gz",
        ".tsv.bgz",
        ".bed.gz",
        ".bed.bgz",
        ".bgz",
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
        parsed = _checkOptionalStr(raw, f"{name}.{field}")
        if parsed is not None:
            cleaned[field] = (
                _resolveRelativePath(parsed, baseDir) if field == "path" else parsed
            )
    return cleaned or None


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

    presentCount = int(hasFiles) + int(hasBamFiles) + int(hasSamples)
    if presentCount == 0:
        raise ValueError(
            "inputParams must define one of `samples`, `files`, or `bamFiles`"
        )
    if presentCount > 1:
        raise ValueError(
            "inputParams must specify only one of `samples`, `files`, or `bamFiles`"
        )

    rawEntries: list[Any]
    if hasSamples:
        rawSamples = _cfgGet(configMap, "inputParams.samples")
        if not isinstance(rawSamples, list) or len(rawSamples) == 0:
            raise ValueError("`inputParams.samples` must be a non-empty list")
        rawEntries = rawSamples
    else:
        keyName = "inputParams.files" if hasFiles else "inputParams.bamFiles"
        rawFiles = _cfgGet(configMap, keyName)
        if not isinstance(rawFiles, list) or len(rawFiles) == 0:
            raise ValueError(f"`{keyName}` must be a non-empty list of file paths")
        for idx, item in enumerate(rawFiles):
            if not isinstance(item, str) or not item.strip():
                raise ValueError(f"`{keyName}[{idx}]` must be a non-empty path string")
        rawEntries = rawFiles

    parsedSamples: list[SampleConfig] = []
    usedNames: set[str] = set()
    for idx, entry in enumerate(rawEntries):
        if isinstance(entry, str):
            pathStr = _resolveRelativePath(
                _checkOptionalStr(entry, f"inputParams[{idx}]"), baseDir
            )
            entryMap: Mapping[str, Any] = {"path": pathStr}
        elif isinstance(entry, Mapping):
            unknown = set(entry) - _SAMPLE_DICT_KEYS
            if unknown:
                raise ValueError(
                    f"Unknown keys in `inputParams.samples[{idx}]`: {sorted(unknown)}"
                )
            rawPath = _checkOptionalStr(
                entry.get("path"), f"inputParams.samples[{idx}].path"
            )
            if rawPath is None:
                raise ValueError(f"`inputParams.samples[{idx}].path` is required")
            entryMap = entry
            pathStr = _resolveRelativePath(rawPath, baseDir)
        else:
            raise ValueError(
                f"`inputParams.samples[{idx}]` must be a path string or sample mapping"
            )

        sampleKind = _normalizeSourceKind(
            entryMap.get("sourceKind"),
            f"inputParams.samples[{idx}].sourceKind",
        )
        if sampleKind is None:
            sampleKind = globalSourceKind or _detectSourceKind(pathStr)

        explicitName = _checkOptionalStr(
            entryMap.get("name"), f"inputParams.samples[{idx}].name"
        )
        if explicitName is not None:
            if explicitName in usedNames:
                raise ValueError(f"Duplicate sample name {explicitName!r}")
            sampleName = explicitName
        else:
            baseName = _defaultSampleName(pathStr)
            sampleName = baseName
            suffixIdx = 1
            while sampleName in usedNames:
                sampleName = f"{baseName}_{suffixIdx}"
                suffixIdx += 1
        usedNames.add(sampleName)

        countMode = _checkOptionalStr(
            entryMap.get("countMode"), f"inputParams.samples[{idx}].countMode"
        )
        if countMode is not None and countMode not in _VALID_COUNT_MODES:
            raise ValueError(
                f"Invalid `countMode` {countMode!r} for sample {sampleName!r}; "
                f"expected one of {sorted(_VALID_COUNT_MODES)}"
            )

        bamInputMode = _checkOptionalStr(
            entryMap.get("bamInputMode"), f"inputParams.samples[{idx}].bamInputMode"
        )
        if bamInputMode is not None and bamInputMode not in _VALID_BAM_INPUT_MODES:
            raise ValueError(
                f"Invalid `bamInputMode` {bamInputMode!r} for sample {sampleName!r}; "
                f"expected one of {sorted(_VALID_BAM_INPUT_MODES)}"
            )

        fragSupportRaw = entryMap.get("fragmentsUseReadSupport")
        fragSupport = (
            None
            if fragSupportRaw is None
            else _checkBool(
                fragSupportRaw,
                f"inputParams.samples[{idx}].fragmentsUseReadSupport",
            )
        )

        barcodeTagRaw = entryMap.get("barcodeTag")
        barcodeTag = (
            None
            if barcodeTagRaw is None
            else _checkBarcodeTag(
                barcodeTagRaw, f"inputParams.samples[{idx}].barcodeTag"
            )
        )

        matrixRowsRaw = entryMap.get("matrixRows", "cells")
        if not isinstance(matrixRowsRaw, str) or matrixRowsRaw not in _VALID_MATRIX_ROWS:
            raise ValueError(
                f"`inputParams.samples[{idx}].matrixRows` must be one of {sorted(_VALID_MATRIX_ROWS)}"
            )
        if sampleKind != "H5AD" and matrixRowsRaw != "cells":
            raise ValueError(
                f"`matrixRows={matrixRowsRaw!r}` is only supported for H5AD samples"
            )

        if sampleKind in {"H5AD", "BEDGRAPH"}:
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
            f"inputParams.samples[{idx}].cellMetadata",
            baseDir,
        )
        metadataSample = _checkOptionalStr(
            entryMap.get("metadataSample"),
            f"inputParams.samples[{idx}].metadataSample",
        )
        selectGroups = _parseCommaSafeStrList(
            entryMap.get("selectGroups"),
            f"inputParams.samples[{idx}].selectGroups",
            allowNone=True,
        )
        rawBarcodes = entryMap.get("selectedBarcodes")
        selectedBarcodes: tuple[str, ...] | None = None
        if rawBarcodes is not None:
            if not isinstance(rawBarcodes, (list, tuple)) or len(rawBarcodes) == 0:
                raise ValueError(
                    f"`inputParams.samples[{idx}].selectedBarcodes` must be a non-empty list of strings"
                )
            cleanedBarcodes: list[str] = []
            for bc in rawBarcodes:
                if not isinstance(bc, str) or not bc.strip():
                    raise ValueError(
                        f"`inputParams.samples[{idx}].selectedBarcodes` entries must be non-empty strings"
                    )
                cleanedBarcodes.append(bc.strip())
            if len(set(cleanedBarcodes)) != len(cleanedBarcodes):
                raise ValueError(
                    f"`inputParams.samples[{idx}].selectedBarcodes` contains duplicate barcodes"
                )
            selectedBarcodes = tuple(cleanedBarcodes)

        allowListRaw = _checkOptionalStr(
            entryMap.get("barcodeAllowListFile"),
            f"inputParams.samples[{idx}].barcodeAllowListFile",
        )
        allowListFile = (
            None if allowListRaw is None else _resolveRelativePath(allowListRaw, baseDir)
        )
        groupMapRaw = _checkOptionalStr(
            entryMap.get("barcodeGroupMapFile"),
            f"inputParams.samples[{idx}].barcodeGroupMapFile",
        )
        groupMapFile = (
            None if groupMapRaw is None else _resolveRelativePath(groupMapRaw, baseDir)
        )

        parsedSamples.append(
            SampleConfig(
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
            )
        )

    kinds = {sample.sourceKind for sample in parsedSamples}
    if "BEDGRAPH" in kinds and len(kinds) > 1:
        raise ValueError(
            "Cannot mix pre-scored BEDGRAPH inputs with count inputs (BAM, FRAGMENTS, H5AD)"
        )
    trackRole = "prescored" if kinds == {"BEDGRAPH"} else "counts"
    return InputConfig(
        samples=tuple(parsedSamples),
        sourceKind=globalSourceKind,
        trackRole=trackRole,
    )


def _parseGenomeConfig(
    configMap: Mapping[str, Any],
    baseDir: Path,
) -> GenomeConfig:
    genomeName = _checkOptionalStr(
        _cfgGet(configMap, "genomeParams.name", None), "genomeParams.name"
    )
    chromSizesFileRaw = _checkOptionalStr(
        _cfgGet(configMap, "genomeParams.chromSizesFile", None),
        "genomeParams.chromSizesFile",
    )
    chromSizesFile = (
        None
        if chromSizesFileRaw is None
        else _resolveRelativePath(chromSizesFileRaw, baseDir)
    )
    blacklistFileRaw = _checkOptionalStr(
        _cfgGet(configMap, "genomeParams.blacklistFile", None),
        "genomeParams.blacklistFile",
    )
    blacklistFile = (
        None
        if blacklistFileRaw is None
        else _resolveRelativePath(blacklistFileRaw, baseDir)
    )
    useBlacklist = _checkBool(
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
                    *(c for c in ccounts.standardChromosomes[genomeName] if c in chromSizes),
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


def _parseCountingConfig(
    configMap: Mapping[str, Any],
    inputCfg: InputConfig,
    baseDir: Path,
) -> CountingConfig:
    intervalSizeBP = _checkInt(
        _cfgGet(configMap, "countingParams.intervalSizeBP", 100),
        "countingParams.intervalSizeBP",
        minVal=1,
    )

    hasH5AD = any(sample.sourceKind == "H5AD" for sample in inputCfg.samples)
    hasBAM = any(sample.sourceKind == "BAM" for sample in inputCfg.samples)
    hasFragments = any(sample.sourceKind == "FRAGMENTS" for sample in inputCfg.samples)
    bamCount = sum(sample.sourceKind == "BAM" for sample in inputCfg.samples)

    rawNorm = _cfgGet(configMap, "countingParams.normMethod", None)
    if rawNorm is None:
        if inputCfg.trackRole == "prescored":
            normMethod = "NONE"
        elif hasH5AD:
            normMethod = "CPM"
        else:
            normMethod = "RPGC"
    else:
        if not isinstance(rawNorm, str) or not rawNorm.strip():
            raise ValueError(
                f"`countingParams.normMethod` must be one of {sorted(_VALID_NORM_METHODS)}"
            )
        normMethod = rawNorm.strip().upper()
        if normMethod not in _VALID_NORM_METHODS:
            raise ValueError(
                f"Unsupported `countingParams.normMethod` {rawNorm!r}; "
                f"expected one of {sorted(_VALID_NORM_METHODS)}"
            )

    scaleFactor = _checkFloat(
        _cfgGet(configMap, "countingParams.scaleFactor", 1.0),
        "countingParams.scaleFactor",
        minVal=0.0,
        minStrict=True,
    )

    countMode = _checkOptionalStr(
        _cfgGet(configMap, "countingParams.countMode", "conservedFractionalOverlap"),
        "countingParams.countMode",
    )
    if countMode not in _VALID_COUNT_MODES:
        raise ValueError(
            f"Unsupported `countingParams.countMode` {countMode!r}; "
            f"expected one of {sorted(_VALID_COUNT_MODES)}"
        )

    bamInputMode = _checkOptionalStr(
        _cfgGet(configMap, "countingParams.bamInputMode", "auto"),
        "countingParams.bamInputMode",
    )
    if bamInputMode not in _VALID_BAM_INPUT_MODES:
        raise ValueError(
            f"Unsupported `countingParams.bamInputMode` {bamInputMode!r}; "
            f"expected one of {sorted(_VALID_BAM_INPUT_MODES)}"
        )

    flagExclude = _checkInt(
        _cfgGet(configMap, "countingParams.flagExclude", 3844),
        "countingParams.flagExclude",
        minVal=0,
        maxVal=65535,
    )
    minMappingQuality = _checkInt(
        _cfgGet(configMap, "countingParams.minMappingQuality", 20),
        "countingParams.minMappingQuality",
        minVal=0,
        maxVal=255,
    )
    minTemplateLengthBP = _checkInt(
        _cfgGet(configMap, "countingParams.minTemplateLengthBP", 0),
        "countingParams.minTemplateLengthBP",
        minVal=-1,
    )
    rawMaxTemplate = _cfgGet(configMap, "countingParams.maxTemplateLengthBP", None)
    maxTemplateLengthBP: int | None = None
    if rawMaxTemplate is not None:
        maxTemplateLengthBP = _checkInt(
            rawMaxTemplate,
            "countingParams.maxTemplateLengthBP",
            minVal=1,
        )
        if maxTemplateLengthBP < minTemplateLengthBP:
            raise ValueError(
                "`countingParams.maxTemplateLengthBP` cannot be smaller than `minTemplateLengthBP`"
            )

    shiftForward5p = _checkInt(
        _cfgGet(configMap, "countingParams.shiftForward5p", 0),
        "countingParams.shiftForward5p",
    )
    shiftReverse5p = _checkInt(
        _cfgGet(configMap, "countingParams.shiftReverse5p", 0),
        "countingParams.shiftReverse5p",
    )

    rawExtend = _cfgGet(configMap, "countingParams.extendFrom5pBP", None)
    extendFrom5pBP: int | tuple[int, ...] | None = None
    if rawExtend is not None:
        if isinstance(rawExtend, (list, tuple)):
            if len(rawExtend) != bamCount:
                raise ValueError(
                    f"`countingParams.extendFrom5pBP` list length ({len(rawExtend)}) "
                    f"must match BAM sample count ({bamCount})"
                )
            extendFrom5pBP = tuple(
                _checkInt(
                    item,
                    f"countingParams.extendFrom5pBP[{idx}]",
                    minVal=1,
                )
                for idx, item in enumerate(rawExtend)
            )
        else:
            extendFrom5pBP = _checkInt(
                rawExtend,
                "countingParams.extendFrom5pBP",
                minVal=1,
            )

    inferFragmentLength = _checkBool(
        _cfgGet(configMap, "countingParams.inferFragmentLength", False),
        "countingParams.inferFragmentLength",
    )
    fragmentsUseReadSupport = _checkBool(
        _cfgGet(configMap, "countingParams.fragmentsUseReadSupport", False),
        "countingParams.fragmentsUseReadSupport",
    )
    barcodeTag = _checkBarcodeTag(
        _cfgGet(configMap, "countingParams.barcodeTag", "CB"),
        "countingParams.barcodeTag",
    )
    cellMetadata = _validateCellMetadata(
        _cfgGet(configMap, "countingParams.cellMetadata", None),
        "countingParams.cellMetadata",
        baseDir,
    )
    selectGroups = _parseCommaSafeStrList(
        _cfgGet(configMap, "countingParams.selectGroups", None),
        "countingParams.selectGroups",
        allowNone=True,
    )

    rawThreads = _cfgGet(configMap, "countingParams.threads", "auto")
    if isinstance(rawThreads, str):
        if rawThreads.strip() != "auto":
            raise ValueError(
                '`countingParams.threads` must be a positive integer (1..65535) or "auto"'
            )
        threads: int | str = "auto"
    else:
        threads = _checkInt(
            rawThreads,
            "countingParams.threads",
            minVal=1,
            maxVal=65535,
        )

    lowMemory = _checkBool(
        _cfgGet(configMap, "countingParams.lowMemory", False),
        "countingParams.lowMemory",
    )

    if inputCfg.trackRole == "prescored":
        if normMethod != "NONE":
            raise ValueError(
                "BEDGRAPH tracks are pre-scored and require `countingParams.normMethod: NONE`"
            )
        if cellMetadata is not None or selectGroups is not None:
            raise ValueError("Cell selection options cannot be used with BEDGRAPH inputs")
        for sample in inputCfg.samples:
            if (
                sample.cellMetadata is not None
                or sample.selectGroups is not None
                or sample.selectedBarcodes is not None
                or sample.barcodeAllowListFile is not None
                or sample.barcodeGroupMapFile is not None
            ):
                raise ValueError(
                    f"Cell selection options cannot be used with BEDGRAPH sample {sample.name!r}"
                )
    else:
        if normMethod == "SF" and len(inputCfg.samples) < 2:
            raise ValueError("`countingParams.normMethod: SF` requires at least 2 samples")
        if normMethod == "RPGC":
            if hasH5AD:
                raise ValueError(
                    "RPGC normalization is not supported for H5AD inputs; use `CPM` or `RPKM`"
                )
            for sample in inputCfg.samples:
                effectiveMode = sample.countMode or countMode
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
        bamIndex = 0
        for sample in inputCfg.samples:
            if sample.sourceKind != "BAM":
                continue
            effectiveBamMode = sample.bamInputMode or bamInputMode
            sampleExtend = (
                extendFrom5pBP[bamIndex]
                if isinstance(extendFrom5pBP, tuple)
                else extendFrom5pBP
            )
            bamIndex += 1
            if effectiveBamMode == "fragments" and (
                sampleExtend is not None or inferFragmentLength
            ):
                raise ValueError(
                    f"`bamInputMode='fragments'` cannot be combined with `extendFrom5pBP` "
                    f"or `inferFragmentLength` for BAM sample {sample.name!r}"
                )

    if fragmentsUseReadSupport and not hasFragments:
        raise ValueError(
            "`countingParams.fragmentsUseReadSupport=true` requires at least one FRAGMENTS sample"
        )

    if hasFragments:
        for sample in inputCfg.samples:
            if sample.sourceKind != "FRAGMENTS":
                continue
            effectiveMode = sample.countMode or countMode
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

    if not hasBAM and not hasFragments and countMode != "conservedFractionalOverlap":
        raise ValueError(
            f"`countingParams.countMode={countMode!r}` applies only to BAM or FRAGMENTS inputs"
        )

    for sample in inputCfg.samples:
        if sample.sourceKind == "BEDGRAPH":
            continue
        effectiveMeta = sample.cellMetadata or cellMetadata
        effectiveGroups = (
            sample.selectGroups if sample.selectGroups is not None else selectGroups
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
        if effectiveGroups is not None:
            hasGroupColumn = (
                effectiveMeta is not None and effectiveMeta.get("groupColumn") is not None
            )
            if not hasGroupColumn and sample.barcodeGroupMapFile is None:
                raise ValueError(
                    f"`selectGroups` for sample {sample.name!r} requires "
                    "`cellMetadata.groupColumn` or `barcodeGroupMapFile`"
                )

    return CountingConfig(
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
    )


def _parsePeakConfig(
    configMap: Mapping[str, Any],
    inputCfg: InputConfig,
) -> PeakConfig:
    rawBudget = _cfgGet(configMap, "peakParams.budget", None)
    budget = (
        None
        if rawBudget is None
        else _checkFloat(
            rawBudget,
            "peakParams.budget",
            minVal=0.0,
            minStrict=True,
            maxVal=1.0,
            maxStrict=False,
        )
    )
    rawThresholdMode = _cfgGet(configMap, "peakParams.thresholdMode", "budget")
    if not isinstance(rawThresholdMode, str) or rawThresholdMode not in {
        "budget",
        "gauss_fdr",
    }:
        raise ValueError(
            "peakParams.thresholdMode must be 'budget' or 'gauss_fdr'"
        )
    thresholdMode = str(rawThresholdMode)
    fdrAlpha = _checkFloat(
        _cfgGet(configMap, "peakParams.fdrAlpha", 0.05),
        "peakParams.fdrAlpha",
        minVal=0.0,
        minStrict=True,
        maxVal=1.0,
        maxStrict=True,
    )
    budgetBootstrapDraws = _checkInt(
        _cfgGet(configMap, "peakParams.budgetBootstrapDraws", 64),
        "peakParams.budgetBootstrapDraws",
        minVal=8,
    )
    budgetThresholdZ = _checkFloat(
        _cfgGet(configMap, "peakParams.budgetThresholdZ", 2.0),
        "peakParams.budgetThresholdZ",
        minVal=0.0,
    )
    budgetBootstrapSeed = _checkInt(
        _cfgGet(configMap, "peakParams.budgetBootstrapSeed", 42),
        "peakParams.budgetBootstrapSeed",
        minVal=0,
    )
    localBootstrapRadius = _checkBool(
        _cfgGet(configMap, "peakParams.localBootstrapRadius", True),
        "peakParams.localBootstrapRadius",
    )
    numNullBlocks = _checkInt(
        _cfgGet(configMap, "peakParams.numNullBlocks", 1),
        "peakParams.numNullBlocks",
        minVal=1,
    )
    scaleChromBudgets = _checkFloat(
        _cfgGet(configMap, "peakParams.scaleChromBudgets", 1.0),
        "peakParams.scaleChromBudgets",
        minVal=0.0,
        minStrict=True,
    )
    budgetPosteriorQuantile = _checkFloat(
        _cfgGet(configMap, "peakParams.budgetPosteriorQuantile", 0.1),
        "peakParams.budgetPosteriorQuantile",
        minVal=0.0,
        minStrict=True,
        maxVal=1.0,
        maxStrict=True,
    )
    rawGammaMode = _cfgGet(configMap, "peakParams.gammaMode", None)
    rawGamma = _cfgGet(configMap, "peakParams.gamma", None)
    if isinstance(rawGamma, str) and rawGamma.strip().lower() == "auto":
        if rawGammaMode is not None and (
            not isinstance(rawGammaMode, str)
            or rawGammaMode.strip().lower() != "auto"
        ):
            raise ValueError(
                "`peakParams.gamma='auto'` conflicts with `peakParams.gammaMode`"
            )
        gammaMode = "auto"
        gamma = 1.0
    else:
        if rawGammaMode is None:
            gammaMode = "fixed"
        elif isinstance(rawGammaMode, str) and rawGammaMode.strip().lower() in {
            "fixed",
            "auto",
        }:
            gammaMode = rawGammaMode.strip().lower()
        else:
            raise ValueError("`peakParams.gammaMode` must be 'fixed' or 'auto'")
        if rawGamma is None:
            gamma = 1.0 if gammaMode == "auto" else 0.5
        else:
            gamma = _checkFloat(rawGamma, "peakParams.gamma", minVal=0.0)
    rawSelectionPenalty = _cfgGet(configMap, "peakParams.selectionPenalty", None)
    selectionPenalty = (
        None
        if rawSelectionPenalty is None
        else _checkFloat(rawSelectionPenalty, "peakParams.selectionPenalty")
    )
    scoreLowerBoundZ = _checkFloat(
        _cfgGet(configMap, "peakParams.scoreLowerBoundZ", 0.5),
        "peakParams.scoreLowerBoundZ",
        minVal=0.0,
    )
    broadScoreLowerBoundZ = _checkFloat(
        _cfgGet(configMap, "peakParams.broadScoreLowerBoundZ", 0.25),
        "peakParams.broadScoreLowerBoundZ",
        minVal=0.0,
    )
    scorePriorDF = _checkFloat(
        _cfgGet(configMap, "peakParams.scorePriorDF", 10.0),
        "peakParams.scorePriorDF",
        minVal=0.0,
        minStrict=True,
    )
    rawScoreMinEffect = _cfgGet(configMap, "peakParams.scoreMinEffect", None)
    scoreMinEffect = (
        None
        if rawScoreMinEffect is None
        else _checkFloat(
            rawScoreMinEffect,
            "peakParams.scoreMinEffect",
            minVal=0.0,
        )
    )
    rawMinLengthBP = _cfgGet(configMap, "peakParams.minLengthBP", None)
    minLengthBP = (
        None
        if rawMinLengthBP is None
        else _checkInt(rawMinLengthBP, "peakParams.minLengthBP", minVal=1)
    )

    peakMode = _checkOptionalStr(
        _cfgGet(configMap, "peakParams.peakMode", None),
        "peakParams.peakMode",
    )
    if peakMode is not None:
        if peakMode not in _VALID_PEAK_MODES:
            raise ValueError(
                f"Unsupported `peakParams.peakMode` {peakMode!r}; "
                f"expected one of {sorted(_VALID_PEAK_MODES)}"
            )
        if inputCfg.trackRole == "prescored":
            raise ValueError(
                "`peakParams.peakMode` sidecars require count inputs (BAM, FRAGMENTS, H5AD), not BEDGRAPH"
            )
    if peakMode in {"broad", "both"}:
        if broadScoreLowerBoundZ > scoreLowerBoundZ:
            raise ValueError(
                "`peakParams.broadScoreLowerBoundZ` cannot exceed `peakParams.scoreLowerBoundZ`"
            )
        if scoreMinEffect is not None:
            raise ValueError("Broad peak mode requires z-score optimization (`scoreMinEffect: null`)")

    minPeakScore = _checkFloat(
        _cfgGet(configMap, "peakParams.minPeakScore", 0.1),
        "peakParams.minPeakScore",
        minVal=0.0,
    )
    rawBroadMaxGapBP = _cfgGet(configMap, "peakParams.broadMaxGapBP", None)
    broadMaxGapBP = (
        None
        if rawBroadMaxGapBP is None
        else _checkInt(rawBroadMaxGapBP, "peakParams.broadMaxGapBP", minVal=1)
    )
    broadMinPeakBP = _checkInt(
        _cfgGet(configMap, "peakParams.broadMinPeakBP", 1000),
        "peakParams.broadMinPeakBP",
        minVal=1,
    )
    rawLengthScaleBP = _cfgGet(configMap, "peakParams.lengthScaleBP", None)
    lengthScaleBP = (
        None
        if rawLengthScaleBP is None
        else _checkInt(rawLengthScaleBP, "peakParams.lengthScaleBP", minVal=1)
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
    rawLengthScaleBinSize = lengthScaleOptionValues.get("binSizeBP")
    if rawLengthScaleBinSize is not None:
        lengthScaleOptionValues["binSizeBP"] = _checkInt(
            rawLengthScaleBinSize,
            "peakParams.lengthScaleOptions.binSizeBP",
            minVal=1,
        )
    lengthScaleOptions = asdict(ccounts.LengthScaleOptions(**lengthScaleOptionValues))
    ecdfSamples = _checkInt(
        _cfgGet(configMap, "peakParams.ecdfSamples", 2000),
        "peakParams.ecdfSamples",
        minVal=1,
    )
    ecdfSeed = _checkInt(
        _cfgGet(configMap, "peakParams.ecdfSeed", 42),
        "peakParams.ecdfSeed",
        minVal=0,
    )

    return PeakConfig(
        budget=budget,
        thresholdMode=thresholdMode,
        fdrAlpha=fdrAlpha,
        budgetBootstrapDraws=budgetBootstrapDraws,
        budgetThresholdZ=budgetThresholdZ,
        budgetBootstrapSeed=budgetBootstrapSeed,
        localBootstrapRadius=localBootstrapRadius,
        numNullBlocks=numNullBlocks,
        scaleChromBudgets=scaleChromBudgets,
        budgetPosteriorQuantile=budgetPosteriorQuantile,
        gamma=gamma,
        gammaMode=gammaMode,
        selectionPenalty=selectionPenalty,
        scoreLowerBoundZ=scoreLowerBoundZ,
        broadScoreLowerBoundZ=broadScoreLowerBoundZ,
        scorePriorDF=scorePriorDF,
        scoreMinEffect=scoreMinEffect,
        minLengthBP=minLengthBP,
        peakMode=peakMode,
        minPeakScore=minPeakScore,
        broadMaxGapBP=broadMaxGapBP,
        broadMinPeakBP=broadMinPeakBP,
        lengthScaleBP=lengthScaleBP,
        lengthScaleOptions=lengthScaleOptions,
        ecdfSamples=ecdfSamples,
        ecdfSeed=ecdfSeed,
    )


def _parseOutputConfig(
    configMap: Mapping[str, Any],
    baseDir: Path,
) -> OutputConfig:
    outputFileRaw = _checkOptionalStr(
        _cfgGet(configMap, "outputParams.outputFile", "rocco_peaks.bed"),
        "outputParams.outputFile",
    )
    if outputFileRaw is None:
        raise ValueError("`outputParams.outputFile` must be a non-empty path")
    outputFile = _resolveRelativePath(outputFileRaw, baseDir)

    prefixRaw = _checkOptionalStr(
        _cfgGet(configMap, "outputParams.peakSidecarPrefix", None),
        "outputParams.peakSidecarPrefix",
    )
    peakSidecarPrefix = (
        None if prefixRaw is None else _resolveRelativePath(prefixRaw, baseDir)
    )
    return OutputConfig(
        outputFile=outputFile,
        peakSidecarPrefix=peakSidecarPrefix,
    )


def resolveConfig(
    configSource: str | Path | Mapping[str, Any] | RoccoConfig,
    overrides: Sequence[str] | None = None,
    *,
    baseDir: str | Path | None = None,
) -> RoccoConfig:
    """Load, override, and validate a complete 5-section ROCCO configuration."""
    if isinstance(configSource, RoccoConfig):
        if overrides:
            raise ValueError("Cannot apply `--set` overrides to an already-resolved RoccoConfig")
        return configSource

    rawConfig = loadConfig(configSource)
    if overrides:
        rawConfig = applyConfigOverrides(rawConfig, overrides)

    resolvedBaseDir = Path(baseDir).resolve() if baseDir is not None else Path.cwd()
    experimentName = (
        _checkOptionalStr(
            _cfgGet(rawConfig, "experimentName", "rocco"), "experimentName"
        )
        or "rocco"
    )
    genomeParams = _parseGenomeConfig(rawConfig, resolvedBaseDir)
    inputParams = _parseSamples(rawConfig, resolvedBaseDir)
    countingParams = _parseCountingConfig(rawConfig, inputParams, resolvedBaseDir)
    if (
        inputParams.trackRole == "counts"
        and countingParams.normMethod != "NONE"
        and not genomeParams.normalizationChromosomes
    ):
        raise ValueError(
            "No normalization chromosomes remain after applying `genomeParams.excludeForNorm`"
        )
    peakParams = _parsePeakConfig(rawConfig, inputParams)
    outputParams = _parseOutputConfig(rawConfig, resolvedBaseDir)

    return RoccoConfig(
        experimentName=experimentName,
        genomeParams=genomeParams,
        inputParams=inputParams,
        countingParams=countingParams,
        peakParams=peakParams,
        outputParams=outputParams,
    )


__all__ = [
    "CountingConfig",
    "GenomeConfig",
    "InputConfig",
    "OutputConfig",
    "PeakConfig",
    "RoccoConfig",
    "SampleConfig",
    "_configOverrideKeys",
    "_configOverrideMappings",
    "applyConfigOverrides",
    "loadConfig",
    "resolveConfig",
]
