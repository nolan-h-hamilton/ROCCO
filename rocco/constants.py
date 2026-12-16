"""
ROCCO: Constants
====================

Default effective genome sizes, blacklists, and chromosome size helpers backed
by `ccounts`, along with shared calibration and sensitivity constants.

Universally optimal parameters/default values cannot be established for all datasets.
When possible, users may find improved results by tuning the configuration options
to their specific data.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
import gzip
import math
from pathlib import Path

import ccounts
import numpy as np
from scipy import stats

from ._checking import checkBool, checkExistingFile, checkFloat


def rightTruncNormalSdScale(q: float) -> float:
    """Compute exact SD inflation factor for a right-truncated standard normal at quantile q."""
    qVal = checkFloat(q, "q", minVal=0.0, minStrict=True, maxVal=1.0, maxStrict=True)
    zq = float(stats.norm.ppf(qVal))
    lam = float(stats.norm.pdf(zq) / qVal)
    varTrunc = 1.0 - zq * lam - lam * lam
    return float(1.0 / math.sqrt(max(varTrunc, 1.0e-12)))


_DEFAULT_GAMMA: float = 1.0 # peakParams.gamma
_GAMMA_REFERENCE_BIN_BP: int = 100
_DEFAULT_SCALE_MULTIPLIER: float = 8.0 # peakParams.scaleMultiplier
_DEFAULT_SCORE_MODE: str = "student" # peakParams.scoreMode
_VALID_SCORE_MODES: frozenset[str] = frozenset(
    {"wald", "student", "composite", "prob"}
)
_DEFAULT_SCORE_SHOT_NOISE: bool = True # peakParams.scoreShotNoise
_DEFAULT_SCORE_COMPOSITE_WEIGHTS: tuple[float, float, float] = (1.0, 1.0, 1.0) # peakParams.scoreCompositeWeights
_DEFAULT_SCORE_COMPOSITE_THRESHOLD: float = 0.0 # peakParams.scoreCompositeThreshold
_DEFAULT_SCORE_PROB_THRESHOLD: float = 0.0 # peakParams.scoreProbThreshold
_DEFAULT_MIN_PEAK_SCORE: float = 0.01 # peakParams.minPeakScore
_DEFAULT_BROAD_UNSEEDED_QVALUE: float = 0.01 # peakParams.broadUnseededQValue
_DEFAULT_BROAD_WEAK_Z: float = float(stats.norm.ppf(0.90)) # peakParams.broadWeakZ
_DEFAULT_BROAD_PARENT_GAMMA_MULTIPLIER: float = 2.0 # this scales the parent gamma, not absolute
_DEFAULT_BROAD_MAX_GAP_CAP_BP: int = 20_000
_DEFAULT_ACF_MAX_LAG_BP: int = 25_000
_PROB_DP_EXCESS_REF: float = 2.0
_COMPOSITE_DP_GAMMA_SCALE: float = 0.33
_DEFAULT_TILE_BP: int = 5000
_DEFAULT_MIN_BUDGET: float = 0.0025
_DEFAULT_MAX_BUDGET: float = 0.25
_DEFAULT_MIN_LOG_LIK_GAIN: float = 5.0e-4
_DEFAULT_MIN_CLASS_SEPARATION: float = 0.25
_DEFAULT_DAWID_SKENE_Z_THRESHOLDS: tuple[float, ...] = (1.75, 2.25, 2.75)
_DEFAULT_NULL_BLOCKS: int = 8
_DEFAULT_EB_PRIOR_DF: float = 1.0
_DEFAULT_BUDGET_SUBSAMPLE: int = 200_000
_DEFAULT_PROBE_MAX_SUBSAMPLE: int = 50_000
_DEFAULT_PRIOR_BLOCK_COUNT: int = 64
_DEFAULT_PRIOR_BLOCK_FACTOR: int = 4
_DEFAULT_MAX_SMOOTH_BINS: int = 7
_SENSITIVITY_WINDOW_LADDER_BP: tuple[int, ...] = (30_000, 100_000, 250_000, 500_000)
_SENSITIVITY_GAMMA_FACTORS: tuple[float, ...] = (0.5, 1.0, 2.0)
_UNMAPPABLE_SCORE_FLOOR: float = -1.0e6
_SHARED_BG_DOMINANCE_ICC: float = 0.5
_FALLBACK_LENGTH_SCALE_BP: float = 3000.0
_FALLBACK_WORKING_SPAN_BP: float = 5000.0
_LONG_ZERO_WINDOW_BP: int = 50_000
_NULL_MODE_QUANTILE: float = 0.60
_NORM_PPF_75: float = float(stats.norm.ppf(0.75))
_NORM_PPF_875: float = float(stats.norm.ppf(0.875))
_MAD_TO_SD: float = float(1.0 / _NORM_PPF_75)
_TRUNC_NORM_SD_SCALE_75: float = rightTruncNormalSdScale(0.75)
_TRUNC_NORM_SD_SCALE_80: float = rightTruncNormalSdScale(0.80)


DEFAULT_EFFECTIVE_GENOME_SIZES: dict[str, int] = {
    "hg38": 2_700_000_000,
    "hg19": 2_700_000_000,
    "hs1": 2_900_000_000,
    "mm10": 1_870_000_000,
    "mm39": 1_870_000_000,
    "dm6": 145_000_000,
    "dm3": 130_000_000,
    "ce10": 97_000_000,
    "ce11": 97_000_000,
    "sacCer2": 12_000_000,
    "sacCer3": 12_000_000,
    "rn6": 2_400_000_000,
    "rn7": 2_400_000_000,
    "rn8": 2_400_000_000,
    "danRer11": 1_350_000_000,
}


def _mergeIntervals(intervals: list[tuple[int, int]]) -> tuple[tuple[int, int], ...]:
    if not intervals:
        return ()
    intervals.sort()
    merged: list[tuple[int, int]] = []
    for start, end in intervals:
        if not merged or start > merged[-1][1]:
            merged.append((start, end))
        else:
            prevStart, prevEnd = merged[-1]
            merged[-1] = (prevStart, max(prevEnd, end))
    return tuple(merged)


def _isGzipFile(path: Path) -> bool:
    if path.suffix.lower() in {".gz", ".bgz"}:
        return True
    with path.open("rb") as handle:
        return handle.read(2) == b"\x1f\x8b"


def resolveGenomeSizes(
    genomeName: str | None = None,
    chromSizesFile: str | Path | None = None,
) -> dict[str, int]:
    """Resolve chromosome lengths from a TSV file or a built-in ccounts assembly."""
    if chromSizesFile is not None:
        sizesPath = checkExistingFile(chromSizesFile, "Chromosome sizes file")
        return dict(ccounts.readChromSizes(str(sizesPath)))

    if genomeName is not None:
        if genomeName not in ccounts.assemblyChromosomeSizes:
            supported = ", ".join(sorted(ccounts.assemblyChromosomeSizes))
            raise ValueError(
                f"Unknown genome assembly {genomeName!r}; supported assemblies: {supported}"
            )
        return dict(ccounts.assemblyChromosomeSizes[genomeName])

    raise ValueError(
        "Either genomeParams.name or genomeParams.chromSizesFile must be provided"
    )


def resolveBlacklistRanges(
    genomeName: str | None = None,
    blacklistFile: str | Path | None = None,
    useBlacklist: bool = True,
    chromSizes: Mapping[str, int] | None = None,
) -> dict[str, tuple[tuple[int, int], ...]]:
    """Resolve merged per-chromosome blacklist intervals clamped to chromosome lengths."""
    if not checkBool(useBlacklist, "useBlacklist"):
        return {}

    rawByChrom: dict[str, list[tuple[int, int]]] = {}
    if blacklistFile is not None:
        bedPath = checkExistingFile(blacklistFile, "Blacklist BED file")
        opener = gzip.open if _isGzipFile(bedPath) else open
        with opener(bedPath, "rt", encoding="utf-8") as handle:
            for lineNum, line in enumerate(handle, start=1):
                stripped = line.strip()
                if not stripped or stripped.startswith("#"):
                    continue
                parts = stripped.split()
                if parts[0] in {"track", "browser"} and (
                    chromSizes is None or parts[0] not in chromSizes
                ):
                    continue
                if len(parts) < 3:
                    raise ValueError(
                        f"Blacklist BED row {lineNum} in {bedPath} has fewer than 3 columns"
                    )
                chrom = str(parts[0])
                try:
                    start = int(parts[1])
                    end = int(parts[2])
                except ValueError as exc:
                    raise ValueError(
                        f"Blacklist BED row {lineNum} in {bedPath} has invalid coordinates"
                    ) from exc
                if chromSizes is not None:
                    if chrom not in chromSizes:
                        continue
                    chromLen = int(chromSizes[chrom])
                    start = max(0, start)
                    end = min(chromLen, end)
                else:
                    start = max(0, start)
                if end <= start:
                    continue
                rawByChrom.setdefault(chrom, []).append((start, end))
    elif genomeName is not None and genomeName in ccounts.assemblyBlacklistRanges:
        for chrom, ranges in ccounts.assemblyBlacklistRanges[genomeName].items():
            if chromSizes is not None and chrom not in chromSizes:
                continue
            chromLen = int(chromSizes[chrom]) if chromSizes is not None else None
            entries: list[tuple[int, int]] = []
            for startRaw, endRaw in ranges:
                start = max(0, int(startRaw))
                end = int(endRaw) if chromLen is None else min(chromLen, int(endRaw))
                if end > start:
                    entries.append((start, end))
            if entries:
                rawByChrom[str(chrom)] = entries
    else:
        return {}

    return {
        chrom: _mergeIntervals(intervals)
        for chrom, intervals in rawByChrom.items()
        if intervals
    }


def resolveEffectiveGenomeSizeBP(
    genomeName: str | None = None,
    effectiveGenomeSizeBP: int | float | None = None,
    chromSizes: Mapping[str, int] | None = None,
    blacklistRanges: Mapping[str, Sequence[tuple[int, int]]] | None = None,
    excludeForNorm: Sequence[str] | None = None,
) -> int:
    """Resolve effective genome size in base pairs for RPGC normalization."""
    if effectiveGenomeSizeBP is not None:
        val = checkFloat(
            effectiveGenomeSizeBP,
            "effectiveGenomeSizeBP",
            minVal=0.0,
            minStrict=True,
        )
        return int(round(val))

    if genomeName is not None and genomeName in DEFAULT_EFFECTIVE_GENOME_SIZES:
        return int(DEFAULT_EFFECTIVE_GENOME_SIZES[genomeName])

    if chromSizes:
        excluded = set(excludeForNorm or ())
        selectedChroms = [c for c in chromSizes if c not in excluded]
        if not selectedChroms:
            selectedChroms = list(chromSizes)
        totalBP = 0
        for chrom in selectedChroms:
            chromLen = int(chromSizes[chrom])
            maskedBP = 0
            if blacklistRanges and chrom in blacklistRanges:
                clamped = [
                    (max(0, int(s)), min(chromLen, int(e)))
                    for s, e in blacklistRanges[chrom]
                    if min(chromLen, int(e)) > max(0, int(s))
                ]
                for s, e in _mergeIntervals(clamped):
                    maskedBP += e - s
            totalBP += max(0, chromLen - maskedBP)
        if totalBP <= 0:
            raise ValueError(
                "Computed effectiveGenomeSizeBP from chromosome sizes and blacklist is not positive"
            )
        return int(totalBP)

    raise ValueError(
        "Cannot determine effectiveGenomeSizeBP without an explicit value, supported genomeName, or chromSizes"
    )


__all__ = [
    "DEFAULT_EFFECTIVE_GENOME_SIZES",
    "resolveBlacklistRanges",
    "resolveEffectiveGenomeSizeBP",
    "resolveGenomeSizes",
    "rightTruncNormalSdScale",
]
