"""Given signal and uncertainty track loading, scoring, and Empirical Bayes occupancy estimation."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
import gzip
import logging
import math
from pathlib import Path
from typing import Any

import numpy as np
from scipy import special

from . import _gls
from ._checking import (
    check1dArray,
    checkArrayFinite,
    checkBool,
    checkBoolMask,
    checkChoice,
    checkExistingFile,
    checkFloat,
    checkInt,
    checkOrderedBounds,
    checkSameLength,
    checkUnitInterval,
)
from .constants import (
    _DEFAULT_BUDGET_SUBSAMPLE,
    _DEFAULT_MAX_BUDGET,
    _DEFAULT_MIN_BUDGET,
    _DEFAULT_MIN_LOG_LIK_GAIN,
    _DEFAULT_PROBE_MAX_SUBSAMPLE,
    _DEFAULT_SCALE_MULTIPLIER,
    _DEFAULT_SCORE_COMPOSITE_THRESHOLD,
    _DEFAULT_SCORE_COMPOSITE_WEIGHTS,
    _DEFAULT_SCORE_MODE,
    _DEFAULT_SCORE_PROB_THRESHOLD,
    _FALLBACK_LENGTH_SCALE_BP,
    _NORM_PPF_75,
    _VALID_SCORE_MODES,
)
from .inference import (
    _resolve_centering_window_bins,
    _resolveBaselineWindowBP,
    _rolling_median_baseline,
    estimateGaussianEmpiricalNull,
)
from .readtracks import _buildBlacklistMask


logger = logging.getLogger(__name__)

_BIGWIG_SUFFIXES: tuple[str, ...] = (".bw", ".bigwig")
_BEDGRAPH_SUFFIXES: tuple[str, ...] = (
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
_BIGWIG_CHUNK_BP: int = 10_000_000
_DEFAULT_LFDR_THRESHOLDS: tuple[float, float, float] = (0.25, 0.5, 0.75)
_DEFAULT_ASH_OMEGA_MIN_MULT: float = 0.5
_DEFAULT_MIN_TOTAL_LOG_LIK_GAIN: float = 8.0
_MAX_ASH_GRID_SIZE: int = 32
_LOWER_TAIL_TRIM_SIGMA: float = 3.5
_TRUNC_HALF_NORM_MEDIAN: float = float(
    special.ndtri(0.25 + 0.5 * float(special.ndtr(_LOWER_TAIL_TRIM_SIGMA)))
)
_LOG_TWO: float = math.log(2.0)
_SQRT_TWO: float = math.sqrt(2.0)
_INV_SQRT_TWO: float = 1.0 / _SQRT_TWO


def detectGivenTrackFormat(path: str | Path) -> str:
    """Return ``BIGWIG`` or ``BEDGRAPH`` from the filename extension."""
    lower = Path(path).name.lower()
    if lower.endswith(_BIGWIG_SUFFIXES):
        return "BIGWIG"
    if lower.endswith(_BEDGRAPH_SUFFIXES):
        return "BEDGRAPH"
    raise ValueError(
        f"Unsupported track format for {str(path)!r}; expected BigWig "
        f"({', '.join(_BIGWIG_SUFFIXES)}) or bedGraph ({', '.join(_BEDGRAPH_SUFFIXES[:3])}[.gz|.bgz])"
    )


def _isGzipFile(path: Path) -> bool:
    if path.suffix.lower() in {".gz", ".bgz"}:
        return True
    with path.open("rb") as handle:
        return handle.read(2) == b"\x1f\x8b"


def _findTabixIndex(path: Path) -> Path | None:
    for suffix in (".tbi", ".csi"):
        cand = Path(str(path) + suffix)
        if cand.is_file():
            return cand
    return None


def _parseBedGraphLine(
    line: str,
    lineNum: int,
    fileLabel: str,
    *,
    knownChroms: Mapping[str, int] | None = None,
) -> tuple[str, int, int, float] | None:
    stripped = line.strip()
    if not stripped or stripped.startswith("#"):
        return None
    parts = stripped.split()
    if parts[0] in {"track", "browser"} and (
        knownChroms is None or parts[0] not in knownChroms
    ):
        return None
    if len(parts) < 4:
        raise ValueError(
            f"bedGraph row {lineNum} in {fileLabel} has fewer than 4 columns"
        )
    try:
        start = int(parts[1])
        end = int(parts[2])
        val = float(parts[3])
    except ValueError as exc:
        raise ValueError(
            f"bedGraph row {lineNum} in {fileLabel} has invalid interval or numeric value"
        ) from exc
    return str(parts[0]), start, end, val


def _addBedGraphInterval(
    sumVec: np.ndarray,
    covVec: np.ndarray,
    invalidVec: np.ndarray,
    startRaw: int,
    endRaw: int,
    val: float,
    chromLen: int,
    binSizeBP: int,
    *,
    isSigma: bool,
    fileLabel: str,
    lineNum: int,
) -> None:
    start = max(0, startRaw)
    end = min(chromLen, endRaw)
    if end <= start:
        return
    if isSigma and math.isfinite(val) and val < 0.0:
        raise ValueError(
            f"Negative sigma value ({val:g}) at row {lineNum} in {fileLabel}"
        )
    kLow = start // binSizeBP
    kHigh = (end - 1) // binSizeBP
    if not math.isfinite(val):
        invalidVec[kLow : kHigh + 1] = True
        return
    term = val * val if isSigma else val
    if kLow == kHigh:
        ov = float(end - start)
        sumVec[kLow] += ov * term
        covVec[kLow] += ov
        return
    firstOv = float((kLow + 1) * binSizeBP - start)
    lastOv = float(end - kHigh * binSizeBP)
    sumVec[kLow] += firstOv * term
    covVec[kLow] += firstOv
    sumVec[kHigh] += lastOv * term
    covVec[kHigh] += lastOv
    if kHigh > kLow + 1:
        stepF = float(binSizeBP)
        sumVec[kLow + 1 : kHigh] += stepF * term
        covVec[kLow + 1 : kHigh] += stepF


def _finalizeBinnedTrack(
    sumVec: np.ndarray,
    covVec: np.ndarray,
    invalidVec: np.ndarray,
    *,
    isSigma: bool,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    coveredVec = (covVec > 0.0) & (~invalidVec)
    outVec = np.zeros(sumVec.size, dtype=np.float64)
    if np.any(coveredVec):
        meanVec = sumVec[coveredVec] / covVec[coveredVec]
        if isSigma:
            outVec[coveredVec] = np.sqrt(np.maximum(meanVec, 0.0))
        else:
            outVec[coveredVec] = meanVec
    return outVec, coveredVec, invalidVec


def _loadBedGraphChromsStreaming(
    path: Path,
    chromSizes: Mapping[str, int],
    requestedChroms: Sequence[str],
    binSizeBP: int,
    *,
    isSigma: bool,
) -> dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]]:
    reqSet = set(requestedChroms)
    buffers: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray, int]] = {}
    opener = gzip.open if _isGzipFile(path) else open
    fileLabel = str(path)
    with opener(path, "rt", encoding="utf-8") as handle:
        for lineNum, line in enumerate(handle, start=1):
            parsed = _parseBedGraphLine(
                line, lineNum, fileLabel, knownChroms=chromSizes
            )
            if parsed is None:
                continue
            chrom, startRaw, endRaw, val = parsed
            if chrom not in reqSet:
                continue
            buf = buffers.get(chrom)
            if buf is None:
                chromLen = int(chromSizes[chrom])
                nBins = (chromLen + binSizeBP - 1) // binSizeBP
                if nBins <= 0:
                    continue
                buf = (
                    np.zeros(nBins, dtype=np.float64),
                    np.zeros(nBins, dtype=np.float64),
                    np.zeros(nBins, dtype=bool),
                    chromLen,
                )
                buffers[chrom] = buf
            _addBedGraphInterval(
                buf[0],
                buf[1],
                buf[2],
                startRaw,
                endRaw,
                val,
                buf[3],
                binSizeBP,
                isSigma=isSigma,
                fileLabel=fileLabel,
                lineNum=lineNum,
            )
    return {
        chrom: _finalizeBinnedTrack(sumVec, covVec, invVec, isSigma=isSigma)
        for chrom, (sumVec, covVec, invVec, _) in buffers.items()
    }


def _readBedGraphChromTabix(
    tabixHandle: Any,
    chrom: str,
    chromLen: int,
    binSizeBP: int,
    *,
    isSigma: bool,
    fileLabel: str,
) -> tuple[np.ndarray, np.ndarray, np.ndarray] | None:
    if chrom not in tabixHandle.contigs:
        return None
    nBins = (chromLen + binSizeBP - 1) // binSizeBP
    if nBins <= 0:
        return None
    sumVec = np.zeros(nBins, dtype=np.float64)
    covVec = np.zeros(nBins, dtype=np.float64)
    invVec = np.zeros(nBins, dtype=bool)
    sawAny = False
    for lineNum, line in enumerate(tabixHandle.fetch(chrom, 0, chromLen), start=1):
        parsed = _parseBedGraphLine(line, lineNum, fileLabel)
        if parsed is None:
            continue
        _, startRaw, endRaw, val = parsed
        sawAny = True
        _addBedGraphInterval(
            sumVec,
            covVec,
            invVec,
            startRaw,
            endRaw,
            val,
            chromLen,
            binSizeBP,
            isSigma=isSigma,
            fileLabel=fileLabel,
            lineNum=lineNum,
        )
    if not sawAny:
        return None
    return _finalizeBinnedTrack(sumVec, covVec, invVec, isSigma=isSigma)


def _readBigWigChrom(
    bwHandle: Any,
    chrom: str,
    chromLen: int,
    binSizeBP: int,
    *,
    isSigma: bool,
    fileLabel: str,
) -> tuple[np.ndarray, np.ndarray, np.ndarray] | None:
    bwChroms = bwHandle.chroms()
    if chrom not in bwChroms:
        return None
    bwLen = int(bwChroms[chrom])
    if bwLen != chromLen:
        logger.debug(
            "%s length mismatch in %s (%d vs configured %d); reading common span",
            chrom,
            fileLabel,
            bwLen,
            chromLen,
        )
    effLen = min(chromLen, bwLen)
    nBins = (chromLen + binSizeBP - 1) // binSizeBP
    if effLen <= 0 or nBins <= 0:
        return None

    outVec = np.zeros(nBins, dtype=np.float64)
    coveredVec = np.zeros(nBins, dtype=bool)
    invalidVec = np.zeros(nBins, dtype=bool)
    chunkBP = max(binSizeBP, (_BIGWIG_CHUNK_BP // binSizeBP) * binSizeBP)

    for chunkStart in range(0, effLen, chunkBP):
        chunkEnd = min(effLen, chunkStart + chunkBP)
        rawVec = np.asarray(
            bwHandle.values(chrom, chunkStart, chunkEnd, numpy=True),
            dtype=np.float64,
        )
        chunkLen = int(rawVec.size)
        if chunkLen == 0:
            continue
        nFullBins = chunkLen // binSizeBP
        remLen = chunkLen - nFullBins * binSizeBP
        dstBin0 = chunkStart // binSizeBP

        if nFullBins > 0:
            blockMat = rawVec[: nFullBins * binSizeBP].reshape(nFullBins, binSizeBP)
            finMat = np.isfinite(blockMat)
            infMaskVec = np.any(np.isinf(blockMat), axis=1)
            if isSigma and np.any(finMat & (blockMat < 0.0)):
                raise ValueError(
                    f"Negative sigma value encountered on {chrom} in {fileLabel}"
                )
            cntVec = np.sum(finMat, axis=1)
            validBinVec = (cntVec > 0) & (~infMaskVec)
            invalidVec[dstBin0 : dstBin0 + nFullBins] = infMaskVec
            coveredVec[dstBin0 : dstBin0 + nFullBins] = validBinVec
            if np.any(validBinVec):
                if isSigma:
                    numVec = np.sum(np.where(finMat, blockMat * blockMat, 0.0), axis=1)
                    outVec[dstBin0 : dstBin0 + nFullBins][validBinVec] = np.sqrt(
                        np.maximum(numVec[validBinVec] / cntVec[validBinVec], 0.0)
                    )
                else:
                    numVec = np.sum(np.where(finMat, blockMat, 0.0), axis=1)
                    outVec[dstBin0 : dstBin0 + nFullBins][validBinVec] = (
                        numVec[validBinVec] / cntVec[validBinVec]
                    )

        if remLen > 0:
            tailVec = rawVec[nFullBins * binSizeBP :]
            finTailVec = np.isfinite(tailVec)
            dstTailBin = dstBin0 + nFullBins
            if isSigma and np.any(finTailVec & (tailVec < 0.0)):
                raise ValueError(
                    f"Negative sigma value encountered on {chrom} in {fileLabel}"
                )
            if np.any(np.isinf(tailVec)):
                invalidVec[dstTailBin] = True
            elif np.any(finTailVec):
                coveredVec[dstTailBin] = True
                vals = tailVec[finTailVec]
                if isSigma:
                    outVec[dstTailBin] = float(
                        math.sqrt(max(float(np.mean(vals * vals)), 0.0))
                    )
                else:
                    outVec[dstTailBin] = float(np.mean(vals))

    if not np.any(coveredVec):
        return None
    return outVec, coveredVec, invalidVec


class GivenTrackReader:
    """Context manager reading paired signal and sigma genomic tracks onto a uniform grid."""

    def __init__(
        self,
        signalPath: str | Path,
        sigmaPath: str | Path,
        *,
        chromosomes: Sequence[str],
        chromSizes: Mapping[str, int],
        binSizeBP: int,
    ) -> None:
        self.signalPath = checkExistingFile(signalPath, "Signal track file")
        self.sigmaPath = checkExistingFile(sigmaPath, "Sigma track file")
        self.signalFormat = detectGivenTrackFormat(self.signalPath)
        self.sigmaFormat = detectGivenTrackFormat(self.sigmaPath)
        self.chromosomes = tuple(str(c) for c in chromosomes)
        self.chromSizes = {str(k): int(v) for k, v in chromSizes.items()}
        self.binSizeBP = checkInt(binSizeBP, "binSizeBP", minVal=1)
        self._signalHandle: Any = None
        self._sigmaHandle: Any = None
        self._signalCache: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] | None = None
        self._sigmaCache: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] | None = None

    def _openSingleSource(
        self,
        path: Path,
        fmt: str,
        *,
        isSigma: bool,
    ) -> tuple[Any, dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] | None]:
        if fmt == "BIGWIG":
            try:
                import pyBigWig
            except ImportError as exc:
                raise ImportError(
                    "Reading BigWig tracks requires `pyBigWig` (install via `pip install pyBigWig`)"
                ) from exc
            return pyBigWig.open(str(path)), None

        if _findTabixIndex(path) is not None:
            try:
                import pysam
            except ImportError:
                pysam = None
            if pysam is not None:
                return pysam.TabixFile(str(path)), None

        cache = _loadBedGraphChromsStreaming(
            path,
            self.chromSizes,
            self.chromosomes,
            self.binSizeBP,
            isSigma=isSigma,
        )
        return None, cache

    def __enter__(self) -> GivenTrackReader:
        try:
            self._signalHandle, self._signalCache = self._openSingleSource(
                self.signalPath, self.signalFormat, isSigma=False
            )
            self._sigmaHandle, self._sigmaCache = self._openSingleSource(
                self.sigmaPath, self.sigmaFormat, isSigma=True
            )
        except Exception:
            self.close()
            raise
        return self

    def close(self) -> None:
        """Close open track handles and clear cached bedGraph arrays."""
        for handle in (self._signalHandle, self._sigmaHandle):
            if handle is not None:
                try:
                    handle.close()
                except Exception:
                    pass
        self._signalHandle = None
        self._sigmaHandle = None
        self._signalCache = None
        self._sigmaCache = None

    def __exit__(self, excType: Any, excVal: Any, excTb: Any) -> None:
        self.close()

    def _fetchTrackChrom(
        self,
        chrom: str,
        chromLen: int,
        *,
        isSigma: bool,
        release: bool = False,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray] | None:
        fmt = self.sigmaFormat if isSigma else self.signalFormat
        path = self.sigmaPath if isSigma else self.signalPath
        handle = self._sigmaHandle if isSigma else self._signalHandle
        cache = self._sigmaCache if isSigma else self._signalCache
        if fmt == "BIGWIG":
            return _readBigWigChrom(
                handle,
                chrom,
                chromLen,
                self.binSizeBP,
                isSigma=isSigma,
                fileLabel=str(path),
            )
        if handle is not None:
            return _readBedGraphChromTabix(
                handle,
                chrom,
                chromLen,
                self.binSizeBP,
                isSigma=isSigma,
                fileLabel=str(path),
            )
        if cache is not None:
            return cache.pop(chrom, None) if release else cache.get(chrom)
        return None

    def readChromosome(
        self,
        chrom: str,
        chromLen: int,
        blacklistRanges: Sequence[tuple[int, int]] | None = None,
        *,
        release: bool = False,
    ) -> dict[str, Any] | None:
        """Read, align, bound, and blacklist-mask one chromosome pair of signal and sigma tracks."""
        chromLenVal = checkInt(chromLen, "chromLen", minVal=1)
        sigRes = self._fetchTrackChrom(
            chrom, chromLenVal, isSigma=False, release=release
        )
        sdRes = self._fetchTrackChrom(
            chrom, chromLenVal, isSigma=True, release=release
        )
        if sigRes is None or sdRes is None:
            return None

        sigVec, sigCovVec, sigInvVec = sigRes
        sdVec, sdCovVec, sdInvVec = sdRes
        nBinsFull = int(sdVec.size)
        if nBinsFull == 0 or sigVec.size != nBinsFull:
            return None

        # require covered finite signal and covered positive finite sigma uniformly across formats
        validDataVec = (
            sigCovVec & (~sigInvVec) & sdCovVec & (~sdInvVec) & (sdVec > 0.0)
        )
        if not np.any(validDataVec):
            return None

        # drop empty start and end bins onto aligned grid bounds
        firstBin = int(np.argmax(validDataVec))
        lastBin = int(nBinsFull - np.argmax(validDataVec[::-1]))
        sigTrimVec = np.ascontiguousarray(sigVec[firstBin:lastBin], dtype=np.float64)
        sdTrimVec = np.ascontiguousarray(sdVec[firstBin:lastBin], dtype=np.float64)
        validTrimVec = np.ascontiguousarray(validDataVec[firstBin:lastBin], dtype=bool)
        nBins = int(lastBin - firstBin)
        startBP = int(firstBin * self.binSizeBP)
        endBP = int(min(chromLenVal, startBP + nBins * self.binSizeBP))
        intervalsVec = startBP + np.arange(nBins, dtype=np.int64) * self.binSizeBP

        blacklistMaskVec = _buildBlacklistMask(
            intervalsVec,
            self.binSizeBP,
            chromLenVal,
            blacklistRanges,
        )
        mappableMaskVec = (~blacklistMaskVec) & validTrimVec
        if not np.any(mappableMaskVec):
            return None

        # fill masked entries with finite placeholder values
        if not np.all(mappableMaskVec):
            sigTrimVec = np.where(mappableMaskVec, sigTrimVec, 0.0)
            sdTrimVec = np.where(mappableMaskVec, sdTrimVec, 1.0)

        return {
            "intervals": intervalsVec,
            "signalVec": sigTrimVec,
            "sigmaVec": sdTrimVec,
            "blacklistMask": blacklistMaskVec,
            "validDataMask": validTrimVec,
            "mappableMask": mappableMaskVec,
            "binSizeBP": int(self.binSizeBP),
            "startBP": startBP,
            "endBP": endBP,
        }


def estimateGivenBgSharedVar(
    signalVec: np.ndarray,
    sigmaVec: np.ndarray,
    validMask: np.ndarray | None = None,
    *,
    maxFitLoci: int = _DEFAULT_BUDGET_SUBSAMPLE,
) -> float:
    """Estimate residual background variance tau_bg^2 matching lower-tail null spread to unit scale.

    Finds ``tau_bg^2 >= 0`` such that the robust lower-tail scale of
    ``(mu_0 - y_i) / sqrt(sigma_i^2 + tau_bg^2)`` equals ``1.0`` across valid loci
    below the empirical null mode ``mu_0``. Reduces to ``max(0, s_bg^2 - sigma^2)``
    when ``sigma_i`` is constant and remains exact under heteroscedastic ``sigma_i``.
    """
    yArrVec = check1dArray(signalVec, "signalVec", dtype=np.float64, allowEmpty=True)
    sArrVec = check1dArray(sigmaVec, "sigmaVec", dtype=np.float64, allowEmpty=True)
    checkSameLength(yArrVec, sArrVec, "signalVec", "sigmaVec")
    maxFitVal = checkInt(maxFitLoci, "maxFitLoci", minVal=32)

    if np.any(np.isfinite(sArrVec) & (sArrVec < 0.0)):
        raise ValueError("`sigmaVec` must be non-negative")

    maskVec = checkBoolMask(
        validMask, expectedLen=int(yArrVec.size), name="validMask", allowNone=True
    )
    finMaskVec = np.isfinite(yArrVec) & np.isfinite(sArrVec) & (sArrVec > 0.0)
    if maskVec is not None:
        finMaskVec = finMaskVec & maskVec
    nValid = int(np.count_nonzero(finMaskVec))
    if nValid < 32:
        return 0.0

    yValidVec = yArrVec[finMaskVec]
    sValidVec = sArrVec[finMaskVec]
    stride = max(1, nValid // maxFitVal)
    ySubVec = np.ascontiguousarray(yValidVec[::stride], dtype=np.float64)
    sSubVec = np.ascontiguousarray(sValidVec[::stride], dtype=np.float64)

    if float(np.ptp(ySubVec)) <= 0.0:
        return 0.0

    # normalize by median sigma so empirical null tolerances are scale invariant
    scaleRef = float(np.median(sSubVec))
    if not math.isfinite(scaleRef) or scaleRef <= 0.0:
        return 0.0
    yScaledVec = ySubVec / scaleRef
    sScaledVec = sSubVec / scaleRef

    mu0, _, nullMeta = estimateGaussianEmpiricalNull(
        yScaledVec, maxFitLoci=None, medSe=1.0
    )
    if float(nullMeta["rawNullScale"]) <= 1.0e-12:
        return 0.0

    lowerMaskVec = yScaledVec < mu0
    if int(np.count_nonzero(lowerMaskVec)) < 16:
        return 0.0
    dVec = mu0 - yScaledVec[lowerMaskVec]
    sSqVec = sScaledVec[lowerMaskVec] ** 2

    def _lowerTailScale(tauSq: float) -> float:
        mVec = dVec / np.sqrt(sSqVec + tauSq)
        sEst = float(np.median(mVec) / _NORM_PPF_75)
        for _ in range(3):
            coreVec = mVec[mVec <= _LOWER_TAIL_TRIM_SIGMA * max(sEst, 1.0e-12)]
            if coreVec.size < 8:
                break
            sEst = float(np.median(coreVec) / _TRUNC_HALF_NORM_MEDIAN)
        return sEst

    if _lowerTailScale(0.0) <= 1.0:
        return 0.0

    # bound root tau^2 > 0 where lower-tail scale crosses 1 and bisect
    low = 0.0
    medDScale = float(np.median(dVec) / _NORM_PPF_75)
    high = max(4.0 * medDScale * medDScale, 4.0 * float(np.median(sSqVec)), 1.0)
    while _lowerTailScale(high) > 1.0 and high < 1.0e14:
        high *= 4.0
    if _lowerTailScale(high) > 1.0:
        return float(high * scaleRef * scaleRef)

    for _ in range(40):
        mid = 0.5 * (low + high)
        if _lowerTailScale(mid) > 1.0:
            low = mid
        else:
            high = mid
    return float(0.5 * (low + high) * scaleRef * scaleRef)


def _applyCompositeScore1d(
    meanVec: np.ndarray,
    effSdVec: np.ndarray,
    validMaskVec: np.ndarray,
    compWeights: np.ndarray,
    compThresh: float,
    *,
    scaleRef: float = 1.0,
) -> np.ndarray:
    n = int(meanVec.size)
    c1, c2, c3 = float(compWeights[0]), float(compWeights[1]), float(compWeights[2])
    outVec = np.zeros(n, dtype=np.float64)
    if n == 0:
        return outVec
    activeMask = meanVec >= compThresh
    if not np.any(activeMask):
        return outVec

    g3Vec = np.zeros(n, dtype=np.float64)
    if c3 > 0.0 and n > 1:
        sRef = float(scaleRef) if (math.isfinite(scaleRef) and scaleRef > 0.0) else 1.0
        g1PosVec = np.maximum(meanVec, 0.0)
        dLeftVec = np.zeros(n, dtype=np.float64)
        dRightVec = np.zeros(n, dtype=np.float64)
        leftValid = validMaskVec[1:] & validMaskVec[:-1]
        dLeftVec[1:] = np.where(leftValid, np.abs(g1PosVec[1:] - g1PosVec[:-1]), 0.0)
        dRightVec[:-1] = np.where(leftValid, np.abs(g1PosVec[:-1] - g1PosVec[1:]), 0.0)
        maxDiffVec = np.maximum(dLeftVec, dRightVec)
        # scale jump term by noise reference so composite score stays linear in track units
        g3Vec = np.where(validMaskVec, (sRef * maxDiffVec) / (g1PosVec + sRef), 0.0)

    rawVec = c1 * meanVec - c2 * effSdVec + c3 * g3Vec
    outVec = np.where(activeMask, np.maximum(rawVec, 0.0), 0.0)
    return outVec


def _resolveBgSharedVarSpec(
    bgSharedVar: float | str | None,
) -> tuple[str, float]:
    if bgSharedVar is None:
        return "fixed", 0.0
    if isinstance(bgSharedVar, str):
        norm = bgSharedVar.strip().lower()
        if norm == "empirical":
            return "empirical", 0.0
        raise ValueError(
            "`bgSharedVar` must be `'empirical'` or a finite non-negative number"
        )
    val = checkFloat(bgSharedVar, "bgSharedVar", minVal=0.0)
    return "fixed", float(val)


def scoreGivenLoci(
    signalVec: np.ndarray,
    sigmaVec: np.ndarray,
    intervalBP: int,
    *,
    validMask: np.ndarray | None = None,
    baselineWindowBP: int | None = None,
    detrend: bool = True,
    bgSharedVar: float | str = 0.0,
    scoreMode: str = _DEFAULT_SCORE_MODE,
    minEffect: float | None = None,
    compositeWeights: Sequence[float] = _DEFAULT_SCORE_COMPOSITE_WEIGHTS,
    compositeThreshold: float = _DEFAULT_SCORE_COMPOSITE_THRESHOLD,
    probThreshold: float = _DEFAULT_SCORE_PROB_THRESHOLD,
    acfMaxLagBP: float | None = None,
    returnDetails: bool = False,
) -> np.ndarray | tuple[np.ndarray, dict[str, Any]]:
    """Score one chromosome from given point-estimate ``signalVec`` and SD ``sigmaVec``.

    1. Masks non-finite entries and non-positive ``sigmaVec`` while rejecting negative ``sigmaVec``.
    2. Applies optional additive rolling-median baseline subtraction over ``baselineWindowBP``
       when ``detrend=True``, preserving the units and scale of ``sigmaVec``.
    3. Adds fixed or empirically estimated residual background variance ``tau_bg^2`` in
       ``sqrt(sigma_i^2 + tau_bg^2)``, computes locus scores under ``scoreMode``, and
       estimates background lag autocorrelation for peak significance scoring.
    """
    sigArrVec = check1dArray(signalVec, "signalVec", dtype=np.float64, allowEmpty=False)
    sdArrVec = check1dArray(sigmaVec, "sigmaVec", dtype=np.float64, allowEmpty=False)
    checkSameLength(sigArrVec, sdArrVec, "signalVec", "sigmaVec")
    intervalBPVal = checkInt(intervalBP, "intervalBP", minVal=1)
    detrendVal = checkBool(detrend, "detrend")
    scoreModeVal = str(checkChoice(scoreMode, "scoreMode", _VALID_SCORE_MODES))
    bgMode, fixedTauBgSq = _resolveBgSharedVarSpec(bgSharedVar)

    if np.any(np.isfinite(sdArrVec) & (sdArrVec < 0.0)):
        raise ValueError("`sigmaVec` entries must be non-negative")

    minEffVal = (
        0.0
        if minEffect is None
        else checkFloat(minEffect, "minEffect", minVal=0.0)
    )
    compWeightsVec = check1dArray(
        compositeWeights,
        "compositeWeights",
        dtype=np.float64,
        expectedLen=3,
        requireFinite=True,
    )
    if np.any(compWeightsVec < 0.0):
        raise ValueError("`compositeWeights` entries must be non-negative")
    compThreshVal = checkFloat(compositeThreshold, "compositeThreshold", minVal=0.0)
    probThreshVal = checkFloat(probThreshold, "probThreshold", minVal=0.0)
    acfMaxLagVal = (
        None
        if acfMaxLagBP is None
        else checkFloat(acfMaxLagBP, "acfMaxLagBP", minVal=0.0, minStrict=True)
    )

    n = int(sigArrVec.size)
    userMaskVec = checkBoolMask(
        validMask, expectedLen=n, name="validMask", allowNone=True
    )
    effValidMaskVec = (
        np.isfinite(sigArrVec) & np.isfinite(sdArrVec) & (sdArrVec > 0.0)
    )
    if userMaskVec is not None:
        effValidMaskVec = effValidMaskVec & userMaskVec

    workSigVec = np.where(effValidMaskVec, sigArrVec, 0.0)
    workSdVec = np.where(effValidMaskVec, sdArrVec, 1.0)

    resolvedWindowBP = (
        checkInt(baselineWindowBP, "baselineWindowBP", minVal=1)
        if baselineWindowBP is not None
        else _resolveBaselineWindowBP(
            _FALLBACK_LENGTH_SCALE_BP,
            _DEFAULT_SCALE_MULTIPLIER,
            stepBP=intervalBPVal,
        )
    )

    if detrendVal and np.any(effValidMaskVec):
        windowBins = _resolve_centering_window_bins(
            n, intervalBPVal, baseline_window_bp=resolvedWindowBP
        )
        baselineVec = _rolling_median_baseline(
            workSigVec[None, :],
            window_bins=windowBins,
            valid_mask=effValidMaskVec,
        )[0]
        meanVec = np.ascontiguousarray(workSigVec - baselineVec, dtype=np.float64)
        centeringMethod = "rollingMedian"
    else:
        windowBins = 0
        meanVec = np.ascontiguousarray(workSigVec, dtype=np.float64)
        centeringMethod = "none"

    if bgMode == "empirical":
        tauBgSq = estimateGivenBgSharedVar(
            meanVec,
            workSdVec,
            validMask=effValidMaskVec,
        )
    else:
        tauBgSq = fixedTauBgSq

    effSdVec = np.sqrt(workSdVec * workSdVec + tauBgSq)
    denomVec = np.maximum(effSdVec, 1.0e-300)
    validEffSdVec = effSdVec[effValidMaskVec]
    medEffSd = float(np.median(validEffSdVec)) if validEffSdVec.size > 0 else 1.0
    compScaleRef = medEffSd if (math.isfinite(medEffSd) and medEffSd > 0.0) else 1.0

    isNonZMode = scoreModeVal in {"composite", "prob"}
    statMinEff = (
        probThreshVal
        if scoreModeVal == "prob"
        else (0.0 if scoreModeVal == "composite" else minEffVal)
    )
    statScoresVec = np.ascontiguousarray(
        (meanVec - statMinEff) / denomVec, dtype=np.float64
    )
    if scoreModeVal == "prob":
        scoresVec = np.ascontiguousarray(
            special.ndtr(statScoresVec), dtype=np.float64
        )
    elif scoreModeVal == "composite":
        scoresVec = np.ascontiguousarray(
            _applyCompositeScore1d(
                meanVec,
                effSdVec,
                effValidMaskVec,
                compWeightsVec,
                compThreshVal,
                scaleRef=compScaleRef,
            ),
            dtype=np.float64,
        )
    else:
        scoresVec = statScoresVec

    # zero masked loci so later stages see clean finite values
    if not np.all(effValidMaskVec):
        meanVec = np.where(effValidMaskVec, meanVec, 0.0)
        statScoresVec = np.where(effValidMaskVec, statScoresVec, 0.0)
        scoresVec = np.where(effValidMaskVec, scoresVec, 0.0)

    # evaluate background ACF and null scale on mean / effSd without threshold shift
    acRecompute = statMinEff > 0.0
    if acRecompute and compScaleRef != 1.0:
        acMeanVec = np.ascontiguousarray(meanVec / compScaleRef, dtype=np.float64)
        acSdVec = np.ascontiguousarray(workSdVec / compScaleRef, dtype=np.float64)
        acTauBgSq = float(tauBgSq / (compScaleRef * compScaleRef))
    else:
        acMeanVec = meanVec
        acSdVec = workSdVec
        acTauBgSq = float(tauBgSq)
    acMeta = _gls.estimateBgScoreAutocorrC(
        acMeanVec,
        acSdVec,
        statScoresVec,
        validMaskVec=effValidMaskVec,
        tauBgSq=acTauBgSq,
        minEffect=0.0,
        stepBP=intervalBPVal,
        acfMaxLagBP=acfMaxLagVal,
        recomputeScores=acRecompute,
    )

    checkArrayFinite(scoresVec, "scores")
    if not returnDetails:
        return scoresVec

    validSdVec = workSdVec[effValidMaskVec]
    medSigmaSq = float(np.median(validSdVec * validSdVec)) if validSdVec.size > 0 else 0.0
    sharedBgIcc = (
        float(tauBgSq / (medSigmaSq + tauBgSq))
        if (medSigmaSq + tauBgSq) > 0.0 and tauBgSq > 0.0
        else 0.0
    )
    details: dict[str, Any] = {
        "input_scale": "given",
        "centeringMethod": centeringMethod,
        "centeringWindowBP": int(resolvedWindowBP if detrendVal else 0),
        "centeringWindowBins": int(windowBins),
        "baselineFloor": None,
        "scoreMode": scoreModeVal,
        "compositeScoreScale": float(compScaleRef),
        "useShotNoise": False,
        "bgSharedVar": float(tauBgSq),
        "bgSharedVarMode": bgMode,
        "sharedBackgroundIcc": float(sharedBgIcc),
        "medianSigma": float(math.sqrt(medSigmaSq)) if medSigmaSq > 0.0 else 0.0,
        "mean": meanVec,
        "mean_unfloored": meanVec,
        "standard_error": workSdVec,
        "effectiveStandardError": effSdVec,
        "min_effect": float(minEffVal),
        "bgScoreAutocorrVec": np.asarray(acMeta["bgScoreAutocorrVec"], dtype=np.float64),
        "bgScoreSampleCount": int(acMeta["bgScoreSampleCount"]),
        "bgNullCenter": float(acMeta["bgNullCenter"]),
        "bgNullScale": float(acMeta["bgNullScale"]),
        "validMask": effValidMaskVec,
    }
    if isNonZMode:
        details["statScores"] = statScoresVec
    return scoresVec, details


def summarizeGivenBudgetTrack(
    signalVec: np.ndarray,
    sigmaVec: np.ndarray,
    *,
    validMask: np.ndarray | None = None,
    intervalBP: int = 100,
    baselineWindowBP: int | None = None,
    detrend: bool = True,
    bgSharedVar: float | str = 0.0,
    detrendedMeanVec: np.ndarray | None = None,
    effSdVec: np.ndarray | None = None,
    bgSharedVarVal: float | None = None,
    maxSubsample: int = _DEFAULT_BUDGET_SUBSAMPLE,
    probeWindowsBP: Sequence[int] | None = None,
    probeMaxSubsample: int = _DEFAULT_PROBE_MAX_SUBSAMPLE,
) -> dict[str, Any]:
    """Extract subsampled valid signal and effective SD vectors for joint EB budget estimation."""
    sigArrVec = check1dArray(signalVec, "signalVec", dtype=np.float64, allowEmpty=False)
    sdArrVec = check1dArray(sigmaVec, "sigmaVec", dtype=np.float64, allowEmpty=False)
    checkSameLength(sigArrVec, sdArrVec, "signalVec", "sigmaVec")
    intervalBPVal = checkInt(intervalBP, "intervalBP", minVal=1)
    detrendVal = checkBool(detrend, "detrend")
    maxSubVal = checkInt(maxSubsample, "maxSubsample", minVal=1024)
    probeMaxSubVal = checkInt(probeMaxSubsample, "probeMaxSubsample", minVal=1024)
    bgMode, fixedTauBgSq = _resolveBgSharedVarSpec(bgSharedVar)

    if np.any(np.isfinite(sdArrVec) & (sdArrVec < 0.0)):
        raise ValueError("`sigmaVec` entries must be non-negative")

    n = int(sigArrVec.size)
    userMaskVec = checkBoolMask(
        validMask, expectedLen=n, name="validMask", allowNone=True
    )
    effMaskVec = np.isfinite(sigArrVec) & np.isfinite(sdArrVec) & (sdArrVec > 0.0)
    if userMaskVec is not None:
        effMaskVec = effMaskVec & userMaskVec
    nValid = int(np.count_nonzero(effMaskVec))

    resolvedWindowBP = (
        checkInt(baselineWindowBP, "baselineWindowBP", minVal=1)
        if baselineWindowBP is not None
        else _resolveBaselineWindowBP(
            _FALLBACK_LENGTH_SCALE_BP,
            _DEFAULT_SCALE_MULTIPLIER,
            stepBP=intervalBPVal,
        )
    )

    if nValid == 0:
        return {
            "numLoci": n,
            "numValidLoci": 0,
            "baselineWindowBP": int(resolvedWindowBP if detrendVal else 0),
            "detrend": detrendVal,
            "bgSharedVar": 0.0,
            "bgSharedVarMode": bgMode,
            "medianSigma": 0.0,
            "sharedBackgroundSd": 0.0,
            "sharedBackgroundIcc": 0.0,
            "hasVariation": 0,
            "ySubVec": np.empty(0, dtype=np.float64),
            "effSdSubVec": np.empty(0, dtype=np.float64),
            "probeSummaries": {},
        }

    workSigVec = np.where(effMaskVec, sigArrVec, 0.0)
    workSdVec = np.where(effMaskVec, sdArrVec, 1.0)

    if detrendedMeanVec is not None:
        meanFullVec = check1dArray(
            detrendedMeanVec,
            "detrendedMeanVec",
            dtype=np.float64,
            expectedLen=n,
            requireFinite=True,
        )
    elif detrendVal:
        winBins = _resolve_centering_window_bins(
            n, intervalBPVal, baseline_window_bp=resolvedWindowBP
        )
        baseVec = _rolling_median_baseline(
            workSigVec[None, :], window_bins=winBins, valid_mask=effMaskVec
        )[0]
        meanFullVec = workSigVec - baseVec
    else:
        meanFullVec = workSigVec

    if bgSharedVarVal is not None:
        tauBgSq = checkFloat(bgSharedVarVal, "bgSharedVarVal", minVal=0.0)
    elif bgMode == "empirical":
        tauBgSq = estimateGivenBgSharedVar(meanFullVec, workSdVec, validMask=effMaskVec)
    else:
        tauBgSq = fixedTauBgSq

    if effSdVec is not None:
        effSdFullVec = check1dArray(
            effSdVec,
            "effSdVec",
            dtype=np.float64,
            expectedLen=n,
            requireFinite=True,
        )
    else:
        effSdFullVec = np.sqrt(workSdVec * workSdVec + tauBgSq)

    validIdxVec = np.flatnonzero(effMaskVec)
    stride = max(1, nValid // maxSubVal)
    subIdxVec = validIdxVec[::stride]
    ySubVec = np.ascontiguousarray(meanFullVec[subIdxVec], dtype=np.float64)
    effSdSubVec = np.ascontiguousarray(effSdFullVec[subIdxVec], dtype=np.float64)
    rawSdSubVec = workSdVec[subIdxVec]
    medSigma = float(np.median(rawSdSubVec))
    varFloor = 1.0e-12 * medSigma if medSigma > 0.0 else 1.0e-12
    hasVar = int(float(np.ptp(ySubVec)) > varFloor)
    medSigmaSq = medSigma * medSigma
    shBgIcc = (
        float(tauBgSq / (medSigmaSq + tauBgSq))
        if (medSigmaSq + tauBgSq) > 0.0 and tauBgSq > 0.0
        else 0.0
    )

    probeOut: dict[int, dict[str, Any]] = {}
    if detrendVal and probeWindowsBP:
        probeStride = max(1, nValid // probeMaxSubVal)
        pIdxVec = validIdxVec[::probeStride]
        pRawSdVec = np.ascontiguousarray(workSdVec[pIdxVec], dtype=np.float64)
        pMedSig = float(np.median(pRawSdVec))
        pMedSigSq = pMedSig * pMedSig
        pVarFloor = 1.0e-12 * pMedSig if pMedSig > 0.0 else 1.0e-12
        for rawWin in probeWindowsBP:
            wInt = checkInt(rawWin, "probeWindowsBP", minVal=1)
            if wInt in probeOut:
                continue
            if wInt == resolvedWindowBP:
                probeOut[wInt] = {
                    "numLoci": n,
                    "numValidLoci": nValid,
                    "baselineWindowBP": wInt,
                    "detrend": True,
                    "bgSharedVar": float(tauBgSq),
                    "bgSharedVarMode": bgMode,
                    "medianSigma": medSigma,
                    "sharedBackgroundSd": float(math.sqrt(tauBgSq)),
                    "sharedBackgroundIcc": float(shBgIcc),
                    "hasVariation": hasVar,
                    "ySubVec": ySubVec,
                    "effSdSubVec": effSdSubVec,
                }
                continue
            pWinBins = _resolve_centering_window_bins(
                n, intervalBPVal, baseline_window_bp=wInt
            )
            pBaseVec = _rolling_median_baseline(
                workSigVec[None, :], window_bins=pWinBins, valid_mask=effMaskVec
            )[0]
            pMeanFullVec = workSigVec - pBaseVec
            pTauBgSq = (
                estimateGivenBgSharedVar(pMeanFullVec, workSdVec, validMask=effMaskVec)
                if bgMode == "empirical"
                else fixedTauBgSq
            )
            pYSubVec = np.ascontiguousarray(pMeanFullVec[pIdxVec], dtype=np.float64)
            pEffSdVec = np.sqrt(pRawSdVec * pRawSdVec + pTauBgSq)
            pHasVar = int(float(np.ptp(pYSubVec)) > pVarFloor)
            pIcc = (
                float(pTauBgSq / (pMedSigSq + pTauBgSq))
                if (pMedSigSq + pTauBgSq) > 0.0 and pTauBgSq > 0.0
                else 0.0
            )
            probeOut[wInt] = {
                "numLoci": n,
                "numValidLoci": nValid,
                "baselineWindowBP": wInt,
                "detrend": True,
                "bgSharedVar": float(pTauBgSq),
                "bgSharedVarMode": bgMode,
                "medianSigma": pMedSig,
                "sharedBackgroundSd": float(math.sqrt(pTauBgSq)),
                "sharedBackgroundIcc": float(pIcc),
                "hasVariation": pHasVar,
                "ySubVec": pYSubVec,
                "effSdSubVec": pEffSdVec,
            }

    return {
        "numLoci": n,
        "numValidLoci": nValid,
        "baselineWindowBP": int(resolvedWindowBP if detrendVal else 0),
        "detrend": detrendVal,
        "bgSharedVar": float(tauBgSq),
        "bgSharedVarMode": bgMode,
        "medianSigma": medSigma,
        "sharedBackgroundSd": float(math.sqrt(tauBgSq)),
        "sharedBackgroundIcc": float(shBgIcc),
        "hasVariation": hasVar,
        "ySubVec": ySubVec,
        "effSdSubVec": effSdSubVec,
        "probeSummaries": probeOut,
    }


def _halfNormalLogLikRatioMat(
    yVec: np.ndarray,
    sVec: np.ndarray,
    omegaVec: np.ndarray,
) -> np.ndarray:
    """Compute log(f_k(y; s) / f_0(y; s)) for half-normal components without cancellation."""
    yCol = yVec[:, None]
    sCol = np.maximum(sVec[:, None], 1.0e-300)
    wRow = omegaVec[None, :]
    sSq = sCol * sCol
    wSq = wRow * wRow
    vMat = sSq + wSq
    # bound standardized argument to prevent overflow in u^2
    uMat = np.clip((wRow * yCol) / (sCol * np.sqrt(vMat)), -1.0e6, 1.0e6)
    logScaleMat = -0.5 * np.log1p(wSq / sSq)
    outMat = np.empty_like(uMat)

    negMask = uMat <= 0.0
    if np.any(negMask):
        # rewrite 1/2 * u^2 + log(Phi(u)) = -log(2) + log(erfcx(-u / sqrt(2)))
        erfcxVals = np.maximum(special.erfcx(-uMat[negMask] * _INV_SQRT_TWO), 1.0e-300)
        outMat[negMask] = logScaleMat[negMask] + np.log(erfcxVals)

    posMask = ~negMask
    if np.any(posMask):
        uPos = uMat[posMask]
        outMat[posMask] = (
            _LOG_TWO + logScaleMat[posMask] + 0.5 * (uPos * uPos) + special.log_ndtr(uPos)
        )
    return outMat


def _buildHalfNormalScaleGrid(
    yList: Sequence[np.ndarray],
    sList: Sequence[np.ndarray],
    *,
    omegaMinMult: float,
) -> np.ndarray:
    allS = np.concatenate(sList)
    allY = np.concatenate(yList)
    sMed = float(np.median(allS))
    omegaMin = max(1.0e-300, float(omegaMinMult) * sMed)

    posMask = allY > 0.0
    if np.any(posMask):
        posExcessVec = np.sqrt(
            np.maximum(allY[posMask] ** 2 - allS[posMask] ** 2, 0.0)
        )
        qHigh = float(np.quantile(posExcessVec, 0.999))
        omegaMax = max(4.0 * omegaMin, 1.5 * qHigh)
    else:
        omegaMax = 4.0 * omegaMin

    if omegaMax <= omegaMin * (1.0 + 1.0e-9):
        omegaMax = 4.0 * omegaMin
    nGridRaw = int(math.ceil(math.log(omegaMax / omegaMin) / (0.5 * _LOG_TWO))) + 1
    if nGridRaw > _MAX_ASH_GRID_SIZE:
        return np.geomspace(omegaMin, omegaMax, _MAX_ASH_GRID_SIZE, dtype=np.float64)
    nGrid = max(4, nGridRaw)
    return omegaMin * (_SQRT_TWO ** np.arange(nGrid, dtype=np.float64))


def _zeroGivenBudgetEntry(
    summary: Mapping[str, Any],
    *,
    omegaVec: np.ndarray,
    wVec: np.ndarray,
) -> dict[str, Any]:
    nLoci = int(summary.get("numLoci", 0))
    nValid = int(summary.get("numValidLoci", 0))
    medSig = float(summary.get("medianSigma", 0.0))
    shBgSd = float(summary.get("sharedBackgroundSd", 0.0))
    return {
        "budgetMethod": "ash_half_normal_eb",
        "budgetFraction": 0.0,
        "pooledBudgetFraction": 0.0,
        "unmoderatedBudgetFraction": 0.0,
        "validFraction": float(nValid / nLoci) if nLoci > 0 else 0.0,
        "numLoci": nLoci,
        "numValidLoci": nValid,
        "baselineWindowBP": int(summary.get("baselineWindowBP", 0)),
        "detrend": bool(summary.get("detrend", True)),
        "bgSharedVar": float(summary.get("bgSharedVar", 0.0)),
        "bgSharedVarMode": str(summary.get("bgSharedVarMode", "fixed")),
        "sharedBackgroundSd": shBgSd,
        "sharedBackgroundIcc": float(summary.get("sharedBackgroundIcc", 0.0)),
        "sharedBackgroundToSigmaRatio": (shBgSd / medSig) if medSig > 0.0 else 0.0,
        "medianSigma": medSig,
        "ashPi1": 0.0,
        "ashPosteriorOccupancy": 0.0,
        "ashLogLikGain": 0.0,
        "ashGridScales": omegaVec.tolist(),
        "ashGridWeights": wVec.tolist(),
        "lfdrThresholds": _DEFAULT_LFDR_THRESHOLDS,
        "thresholdBudgets": [0.0] * len(_DEFAULT_LFDR_THRESHOLDS),
        "pooledThresholdBudgets": [0.0] * len(_DEFAULT_LFDR_THRESHOLDS),
    }


def estimateGivenTrackBudgets(
    chromSummaries: Mapping[str, Mapping[str, Any]],
    *,
    minBudget: float = _DEFAULT_MIN_BUDGET,
    maxBudget: float = _DEFAULT_MAX_BUDGET,
    minLogLikGain: float = _DEFAULT_MIN_LOG_LIK_GAIN,
    omegaMinMult: float = _DEFAULT_ASH_OMEGA_MIN_MULT,
    maxIter: int = 150,
    tol: float = 1.0e-7,
) -> dict[str, dict[str, Any]]:
    """Estimate per-chromosome occupancy via a 1D half-normal Empirical Bayes scale mixture.

    Fits the joint model across active chromosomes with shared non-null shape ``w`` and
    chromosome-specific prior weights ``pi_{1,c}``:

    .. math::

       y_{c,i} \\mid s_{c,i} \\sim (1 - \\pi_{1,c}) \\mathcal{N}(0, s_{c,i}^2)
       + \\pi_{1,c} \\sum_{k=1}^{K} w_k \\left(\\mathcal{N}_+(0, \\omega_k^2) * \\mathcal{N}(0, s_{c,i}^2)\\right)

    and derives each chromosome's budget fraction from its Bayes posterior inclusion
    occupancy ``mean(lfdr_{c,i} < 0.5)``, checked against ``minLogLikGain`` and bounded
    to ``[minBudget, maxBudget]`` when non-null signal is supported.
    """
    minBudgetVal = checkUnitInterval(
        minBudget, "minBudget", includeZero=True, includeOne=True
    )
    maxBudgetVal = checkUnitInterval(
        maxBudget, "maxBudget", includeZero=False, includeOne=True
    )
    checkOrderedBounds(minBudgetVal, maxBudgetVal, "minBudget", "maxBudget")
    minGainVal = checkFloat(minLogLikGain, "minLogLikGain", minVal=0.0)
    omegaMultVal = checkFloat(omegaMinMult, "omegaMinMult", minVal=0.0, minStrict=True)
    maxIterVal = checkInt(maxIter, "maxIter", minVal=1)
    tolVal = checkFloat(tol, "tol", minVal=0.0, minStrict=True)

    chromKeys = list(chromSummaries.keys())
    if not chromKeys:
        return {}

    activeChroms: list[str] = []
    yList: list[np.ndarray] = []
    sList: list[np.ndarray] = []
    alphaList: list[float] = []

    for chrom in chromKeys:
        st = chromSummaries[chrom]
        nValid = int(st.get("numValidLoci", 0))
        hasVar = int(st.get("hasVariation", 0))
        ySubVec = np.asarray(st.get("ySubVec", ()), dtype=np.float64)
        sSubVec = np.asarray(st.get("effSdSubVec", ()), dtype=np.float64)
        if (
            nValid < 16
            or hasVar == 0
            or ySubVec.size < 16
            or sSubVec.size != ySubVec.size
            or not np.all(np.isfinite(ySubVec))
            or not np.all(np.isfinite(sSubVec) & (sSubVec > 0.0))
        ):
            continue
        activeChroms.append(chrom)
        yList.append(ySubVec)
        sList.append(sSubVec)
        alphaList.append(float(nValid) / float(ySubVec.size))

    if not activeChroms:
        emptyGrid = np.empty(0, dtype=np.float64)
        return {
            chrom: _zeroGivenBudgetEntry(
                chromSummaries[chrom], omegaVec=emptyGrid, wVec=emptyGrid
            )
            for chrom in chromKeys
        }

    omegaVec = _buildHalfNormalScaleGrid(yList, sList, omegaMinMult=omegaMultVal)
    nChrom = len(activeChroms)
    kGrid = int(omegaVec.size)
    llrMats = [
        _halfNormalLogLikRatioMat(yVec, sVec, omegaVec)
        for yVec, sVec in zip(yList, sList)
    ]
    # store row-scaled likelihood ratios so EM steps reduce to matrix-vector products
    rowMaxList: list[np.ndarray] = []
    b0List: list[np.ndarray] = []
    bMatList: list[np.ndarray] = []
    for llrMat in llrMats:
        rowMaxVec = np.maximum(0.0, np.max(llrMat, axis=1))
        rowMaxList.append(rowMaxVec)
        b0List.append(np.ascontiguousarray(np.exp(-rowMaxVec), dtype=np.float64))
        bMatList.append(
            np.ascontiguousarray(
                np.exp(llrMat - rowMaxVec[:, None]), dtype=np.float64
            )
        )

    def _emStep(
        piVec: np.ndarray, wVec: np.ndarray
    ) -> tuple[float, np.ndarray, np.ndarray]:
        totLL = 0.0
        wSumVec = np.zeros(kGrid, dtype=np.float64)
        piNewVec = np.empty(nChrom, dtype=np.float64)
        logWVec: np.ndarray | None = None

        for cIdx in range(nChrom):
            pVal = float(np.clip(piVec[cIdx], 1.0e-12, 1.0 - 1.0e-12))
            b0Vec = b0List[cIdx]
            bMat = bMatList[cIdx]
            rowMaxVec = rowMaxList[cIdx]
            a0Vec = (1.0 - pVal) * b0Vec
            aAltVec = pVal * (bMat @ wVec)
            denomVec = a0Vec + aAltVec
            if float(np.min(denomVec)) > 1.0e-250:
                llSum = float(np.sum(rowMaxVec + np.log(denomVec)))
                invDenomVec = 1.0 / denomVec
                piNewVec[cIdx] = float(np.mean(aAltVec * invDenomVec))
                wSumVec += (alphaList[cIdx] * pVal) * (wVec * (bMat.T @ invDenomVec))
            else:
                if logWVec is None:
                    logWVec = np.log(np.maximum(wVec, 1.0e-300))
                llrMat = llrMats[cIdx]
                logA0 = math.log(1.0 - pVal)
                logAkMat = math.log(pVal) + logWVec[None, :] + llrMat
                maxVec = np.maximum(logA0, np.max(logAkMat, axis=1))
                a0FbVec = np.exp(logA0 - maxVec)
                akMat = np.exp(logAkMat - maxVec[:, None])
                denFbVec = a0FbVec + np.sum(akMat, axis=1)
                llSum = float(np.sum(maxVec + np.log(denFbVec)))
                piNewVec[cIdx] = float(np.mean(1.0 - a0FbVec / denFbVec))
                wSumVec += alphaList[cIdx] * np.sum(akMat / denFbVec[:, None], axis=0)
            totLL += alphaList[cIdx] * llSum

        wTot = float(np.sum(wSumVec))
        wNewVec = wSumVec / wTot if wTot > 0.0 else np.full(kGrid, 1.0 / float(kGrid))
        return totLL, piNewVec, wNewVec

    def _evalTotalLL(piVec: np.ndarray, wVec: np.ndarray) -> float:
        totLL = 0.0
        logWVec: np.ndarray | None = None
        for cIdx in range(nChrom):
            pVal = float(np.clip(piVec[cIdx], 1.0e-12, 1.0 - 1.0e-12))
            denomVec = (1.0 - pVal) * b0List[cIdx] + pVal * (bMatList[cIdx] @ wVec)
            if float(np.min(denomVec)) > 1.0e-250:
                totLL += alphaList[cIdx] * float(
                    np.sum(rowMaxList[cIdx] + np.log(denomVec))
                )
            else:
                if logWVec is None:
                    logWVec = np.log(np.maximum(wVec, 1.0e-300))
                llrMat = llrMats[cIdx]
                logA0 = math.log(1.0 - pVal)
                logAkMat = math.log(pVal) + logWVec[None, :] + llrMat
                maxVec = np.maximum(logA0, np.max(logAkMat, axis=1))
                denFbVec = np.exp(logA0 - maxVec) + np.sum(
                    np.exp(logAkMat - maxVec[:, None]), axis=1
                )
                totLL += alphaList[cIdx] * float(np.sum(maxVec + np.log(denFbVec)))
        return totLL

    # run SQUAREM EM with monotone check
    piCurVec = np.full(nChrom, 0.05, dtype=np.float64)
    wCurVec = np.full(kGrid, 1.0 / float(kGrid), dtype=np.float64)
    prevLL: float | None = None

    for _ in range(maxIterVal):
        _, pi1Vec, w1Vec = _emStep(piCurVec, wCurVec)
        _, pi2Vec, w2Vec = _emStep(pi1Vec, w1Vec)
        ll2 = _evalTotalLL(pi2Vec, w2Vec)
        rPiVec = pi1Vec - piCurVec
        vPiVec = (pi2Vec - pi1Vec) - rPiVec
        rWVec = w1Vec - wCurVec
        vWVec = (w2Vec - w1Vec) - rWVec
        rSq = float(np.dot(rPiVec, rPiVec) + np.dot(rWVec, rWVec))
        vSq = float(np.dot(vPiVec, vPiVec) + np.dot(vWVec, vWVec))

        acceptedProp = False
        if vSq > 1.0e-24 and rSq > 1.0e-24:
            step = -min(max(math.sqrt(rSq / vSq), 1.0), 25.0)
            piPropVec = np.clip(
                piCurVec - 2.0 * step * rPiVec + (step * step) * vPiVec,
                1.0e-12,
                1.0 - 1.0e-12,
            )
            wPropVec = np.maximum(
                wCurVec - 2.0 * step * rWVec + (step * step) * vWVec,
                0.0,
            )
            wPropSum = float(np.sum(wPropVec))
            if wPropSum > 0.0:
                wPropVec /= wPropSum
                llProp, piStabVec, wStabVec = _emStep(piPropVec, wPropVec)
                if math.isfinite(llProp) and llProp >= ll2:
                    piCurVec = piStabVec
                    wCurVec = wStabVec
                    llCur = _evalTotalLL(piCurVec, wCurVec)
                    acceptedProp = True
        if not acceptedProp:
            piCurVec = pi2Vec
            wCurVec = w2Vec
            llCur = ll2

        if prevLL is not None and abs(llCur - prevLL) <= tolVal * (abs(prevLL) + 1.0):
            break
        prevLL = llCur

    # compute final per-chromosome lfdr occupancies and log-likelihood gains
    logWFinalVec = np.log(np.maximum(wCurVec, 1.0e-300))
    outByChrom: dict[str, dict[str, Any]] = {}
    activeIndexMap = {chrom: idx for idx, chrom in enumerate(activeChroms)}

    for chrom in chromKeys:
        st = chromSummaries[chrom]
        cIdx = activeIndexMap.get(chrom)
        if cIdx is None:
            outByChrom[chrom] = _zeroGivenBudgetEntry(
                st, omegaVec=omegaVec, wVec=wCurVec
            )
            continue

        llrMat = llrMats[cIdx]
        nSub = int(llrMat.shape[0])
        pVal = float(np.clip(piCurVec[cIdx], 1.0e-12, 1.0 - 1.0e-12))
        logA0 = math.log(1.0 - pVal)
        logAkMat = math.log(pVal) + logWFinalVec[None, :] + llrMat
        maxVec = np.maximum(logA0, np.max(logAkMat, axis=1))
        a0Vec = np.exp(logA0 - maxVec)
        akMat = np.exp(logAkMat - maxVec[:, None])
        denomVec = a0Vec + np.sum(akMat, axis=1)
        llGain = float(np.mean(maxVec + np.log(denomVec)))
        lfdrVec = a0Vec / denomVec
        pi1Final = float(np.mean(1.0 - lfdrVec))
        threshBuds = [
            float(np.mean(lfdrVec < cutoff)) for cutoff in _DEFAULT_LFDR_THRESHOLDS
        ]
        postOcc = threshBuds[1]

        # require both per-locus and total log-likelihood gain on short tracks
        effMinGain = (
            max(minGainVal, _DEFAULT_MIN_TOTAL_LOG_LIK_GAIN / float(nSub))
            if minGainVal > 0.0
            else 0.0
        )
        if not math.isfinite(llGain) or llGain < effMinGain or postOcc <= 0.0:
            budgetFrac = 0.0
            threshBudsOut = [0.0] * len(_DEFAULT_LFDR_THRESHOLDS)
            pi1Out = 0.0 if llGain < effMinGain else pi1Final
            postOccOut = 0.0
        else:
            budgetFrac = float(np.clip(postOcc, minBudgetVal, maxBudgetVal))
            threshBudsOut = threshBuds
            pi1Out = pi1Final
            postOccOut = postOcc

        nLoci = int(st.get("numLoci", 0))
        nValid = int(st.get("numValidLoci", 0))
        medSig = float(st.get("medianSigma", 0.0))
        shBgSd = float(st.get("sharedBackgroundSd", 0.0))
        outByChrom[chrom] = {
            "budgetMethod": "ash_half_normal_eb",
            "budgetFraction": budgetFrac,
            "pooledBudgetFraction": budgetFrac,
            "unmoderatedBudgetFraction": budgetFrac,
            "validFraction": float(nValid / nLoci) if nLoci > 0 else 0.0,
            "numLoci": nLoci,
            "numValidLoci": nValid,
            "baselineWindowBP": int(st.get("baselineWindowBP", 0)),
            "detrend": bool(st.get("detrend", True)),
            "bgSharedVar": float(st.get("bgSharedVar", 0.0)),
            "bgSharedVarMode": str(st.get("bgSharedVarMode", "fixed")),
            "sharedBackgroundSd": shBgSd,
            "sharedBackgroundIcc": float(st.get("sharedBackgroundIcc", 0.0)),
            "sharedBackgroundToSigmaRatio": (
                shBgSd / medSig if medSig > 0.0 else 0.0
            ),
            "medianSigma": medSig,
            "ashPi1": float(pi1Out),
            "ashPosteriorOccupancy": float(postOccOut),
            "ashLogLikGain": float(max(llGain, 0.0)) if math.isfinite(llGain) else 0.0,
            "ashGridScales": omegaVec.tolist(),
            "ashGridWeights": wCurVec.tolist(),
            "lfdrThresholds": _DEFAULT_LFDR_THRESHOLDS,
            "thresholdBudgets": threshBudsOut,
            "pooledThresholdBudgets": list(threshBudsOut),
        }

    return outByChrom


def finalizeGivenProbeWindowBudgets(
    chromSummaries: Mapping[str, Mapping[str, Any]],
    probeWindowsBP: Sequence[int],
    *,
    primaryWindowBP: int | None = None,
    primaryBudgets: Mapping[str, Mapping[str, Any]] | None = None,
) -> dict[int, dict[str, dict[str, Any]]]:
    """Run joint EB budget estimation across chromosomes for each probed baseline window."""
    outByWindow: dict[int, dict[str, dict[str, Any]]] = {}
    for rawWin in probeWindowsBP:
        wVal = checkInt(rawWin, "probeWindowsBP", minVal=1)
        if wVal in outByWindow:
            continue
        if (
            primaryWindowBP is not None
            and wVal == int(primaryWindowBP)
            and primaryBudgets is not None
        ):
            outByWindow[wVal] = {c: dict(m) for c, m in primaryBudgets.items()}
            continue
        perChromProbe: dict[str, Mapping[str, Any]] = {}
        for chrom, st in chromSummaries.items():
            probes = st.get("probeSummaries")
            if isinstance(probes, Mapping) and wVal in probes:
                perChromProbe[chrom] = probes[wVal]
            elif int(st.get("baselineWindowBP", -1)) == wVal:
                perChromProbe[chrom] = st
        if perChromProbe:
            outByWindow[wVal] = estimateGivenTrackBudgets(perChromProbe)
    return outByWindow


__all__ = [
    "GivenTrackReader",
    "detectGivenTrackFormat",
    "estimateGivenBgSharedVar",
    "estimateGivenTrackBudgets",
    "finalizeGivenProbeWindowBudgets",
    "scoreGivenLoci",
    "summarizeGivenBudgetTrack",
]
