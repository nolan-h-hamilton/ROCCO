"""Assembly sizes, blacklists, and effective genome size helpers backed by ccounts."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
import gzip
from pathlib import Path

import ccounts
import numpy as np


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
        sizesPath = Path(chromSizesFile)
        if not sizesPath.is_file():
            raise FileNotFoundError(f"Chromosome sizes file not found: {sizesPath}")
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
    if isinstance(useBlacklist, bool) and not useBlacklist:
        return {}
    if not isinstance(useBlacklist, bool):
        raise ValueError("`useBlacklist` must be a boolean")

    rawByChrom: dict[str, list[tuple[int, int]]] = {}
    if blacklistFile is not None:
        bedPath = Path(blacklistFile)
        if not bedPath.is_file():
            raise FileNotFoundError(f"Blacklist BED file not found: {bedPath}")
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
        if isinstance(effectiveGenomeSizeBP, (bool, np.bool_)):
            raise ValueError("`effectiveGenomeSizeBP` must be a positive number, not a boolean")
        if not isinstance(effectiveGenomeSizeBP, (int, float, np.integer, np.floating)):
            raise ValueError("`effectiveGenomeSizeBP` must be a positive number")
        val = float(effectiveGenomeSizeBP)
        if not np.isfinite(val) or val <= 0.0:
            raise ValueError("`effectiveGenomeSizeBP` must be finite and positive")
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
]
