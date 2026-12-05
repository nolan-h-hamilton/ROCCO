# cython: language_level=3
# cython: boundscheck=False
# cython: wraparound=False
# cython: cdivision=True
# cython: initializedcheck=False

"""Variance-anchored Dawid-Skene two-class Binomial budget estimation."""

from libc.math cimport exp, floor, isfinite, log, log1p, log2, rint, sqrt

import numpy as np

cdef double _NORM_PPF_875 = 1.1503493803760079


cdef inline double _logAddExpC(double a, double b) noexcept nogil:
    if a >= b:
        return a + log1p(exp(b - a))
    return b + log1p(exp(a - b))


cdef void _quickselectC(
    double *bufPtr,
    Py_ssize_t loInit,
    Py_ssize_t hiInit,
    Py_ssize_t kTarget,
) noexcept nogil:

    # iterative 3-way partition avoids worst-case O(n^2)
    cdef Py_ssize_t lo = loInit
    cdef Py_ssize_t hi = hiInit
    cdef Py_ssize_t mid, lt, gt, idx
    cdef double a, b, c, pivot, tmp

    while lo < hi:
        mid = lo + ((hi - lo) >> 1)
        a = bufPtr[lo]
        b = bufPtr[mid]
        c = bufPtr[hi]
        if a < b:
            if b < c:
                pivot = b
            elif a < c:
                pivot = c
            else:
                pivot = a
        else:
            if a < c:
                pivot = a
            elif b < c:
                pivot = c
            else:
                pivot = b

        lt = lo
        gt = hi
        idx = lo
        while idx <= gt:
            if bufPtr[idx] < pivot:
                tmp = bufPtr[lt]
                bufPtr[lt] = bufPtr[idx]
                bufPtr[idx] = tmp
                lt += 1
                idx += 1
            elif bufPtr[idx] > pivot:
                tmp = bufPtr[idx]
                bufPtr[idx] = bufPtr[gt]
                bufPtr[gt] = tmp
                gt -= 1
            else:
                idx += 1

        if kTarget < lt:
            hi = lt - 1
        elif kTarget > gt:
            lo = gt + 1
        else:
            return


cdef double _medianInPlaceC(double *bufPtr, Py_ssize_t n) noexcept nogil:
    cdef Py_ssize_t mid, i
    cdef double leftMax, val

    if n <= 0:
        return 0.0
    if n == 1:
        return bufPtr[0]
    mid = n >> 1
    _quickselectC(bufPtr, 0, n - 1, mid)
    if (n & 1) == 1:
        return bufPtr[mid]
    leftMax = bufPtr[0]
    for i in range(1, mid):
        val = bufPtr[i]
        if val > leftMax:
            leftMax = val
    return 0.5 * leftMax + 0.5 * bufPtr[mid]


cdef void _sortedQuantilesInPlaceC(
    double *bufPtr,
    Py_ssize_t n,
    const double *qPtr,
    int nQ,
    double *outPtr,
) noexcept nogil:
    # incremental selection reuses upper partitions across sorted quantiles q_0 <= q_1 <= q_{k-1}
    cdef int qi
    cdef Py_ssize_t lo, hi, prevLo = -1, i
    cdef int hasPrevVHi = 0
    cdef double h, frac, vLo, vHi, prevVHi = 0.0, val

    if n <= 0:
        for qi in range(nQ):
            outPtr[qi] = 0.0
        return
    if n == 1:
        for qi in range(nQ):
            outPtr[qi] = bufPtr[0]
        return

    for qi in range(nQ):
        h = qPtr[qi] * <double>(n - 1)
        lo = <Py_ssize_t>floor(h)
        if lo < 0:
            lo = 0
        elif lo >= n - 1:
            lo = n - 1
        frac = h - <double>lo
        hi = lo + 1 if (frac > 0.0 and lo < n - 1) else lo

        if lo > prevLo:
            _quickselectC(bufPtr, prevLo + 1, n - 1, lo)
            prevLo = lo
            hasPrevVHi = 0

        vLo = bufPtr[lo]
        if hi == lo:
            outPtr[qi] = vLo
        else:
            if not hasPrevVHi:
                vHi = bufPtr[lo + 1]
                for i in range(lo + 2, n):
                    val = bufPtr[i]
                    if val < vHi:
                        vHi = val
                prevVHi = vHi
                hasPrevVHi = 1
            else:
                vHi = prevVHi
            outPtr[qi] = vLo + frac * (vHi - vLo)


cdef void _rollingMedianNearestC(
    const double *inPtr,
    double *outPtr,
    Py_ssize_t n,
    int win,
    double *winBufPtr,
) noexcept nogil:
    cdef int half = win >> 1
    cdef int d
    cdef Py_ssize_t i, idx

    for i in range(n):
        for d in range(-half, half + 1):
            idx = i + d
            if idx < 0:
                idx = 0
            elif idx >= n:
                idx = n - 1
            winBufPtr[d + half] = inPtr[idx]
        _quickselectC(winBufPtr, 0, win - 1, half)
        outPtr[i] = winBufPtr[half]


cdef void _uniformFilter1dNearestC(
    const double *srcPtr,
    double *dstPtr,
    Py_ssize_t n,
    int smoothBins,
) noexcept nogil:
    # direct <= 7-bin sum avoids prefix-sum cancellation while matching scipy nearest mode
    cdef int left = smoothBins >> 1
    cdef int right = smoothBins - 1 - left
    cdef int d
    cdef Py_ssize_t i, idx, innerEnd
    cdef double invSize = 1.0 / <double>smoothBins
    cdef double acc

    if smoothBins <= 1 or n <= 0:
        for i in range(n):
            dstPtr[i] = srcPtr[i]
        return

    innerEnd = n - right
    if innerEnd < left:
        for i in range(n):
            acc = 0.0
            for d in range(-left, right + 1):
                idx = i + d
                if idx < 0:
                    idx = 0
                elif idx >= n:
                    idx = n - 1
                acc += srcPtr[idx]
            dstPtr[i] = acc * invSize
        return

    for i in range(left):
        acc = 0.0
        for d in range(-left, right + 1):
            idx = i + d
            if idx < 0:
                idx = 0
            elif idx >= n:
                idx = n - 1
            acc += srcPtr[idx]
        dstPtr[i] = acc * invSize

    for i in range(left, innerEnd):
        acc = 0.0
        for d in range(-left, right + 1):
            acc += srcPtr[i + d]
        dstPtr[i] = acc * invSize

    for i in range(innerEnd, n):
        acc = 0.0
        for d in range(-left, right + 1):
            idx = i + d
            if idx < 0:
                idx = 0
            elif idx >= n:
                idx = n - 1
            acc += srcPtr[idx]
        dstPtr[i] = acc * invSize


cdef int _loadRowF64C(
    const double[:, :] matView,
    const unsigned char *validMaskPtr,
    int rowIdx,
    int applyLog2p1,
    double invLogDivisor,
    double *rowOutPtr,
) noexcept nogil:
    cdef Py_ssize_t i, n = matView.shape[1]
    cdef double val

    for i in range(n):
        if validMaskPtr[i] == 0:
            rowOutPtr[i] = 0.0
            continue
        val = matView[rowIdx, i]
        if not isfinite(val):
            return -1
        if applyLog2p1:
            rowOutPtr[i] = log2(((val if val > 0.0 else 0.0) * invLogDivisor) + 1.0)
        else:
            rowOutPtr[i] = val
    return 0


cdef int _loadRowF32C(
    const float[:, :] matView,
    const unsigned char *validMaskPtr,
    int rowIdx,
    int applyLog2p1,
    double invLogDivisor,
    double *rowOutPtr,
) noexcept nogil:
    cdef Py_ssize_t i, n = matView.shape[1]
    cdef double val

    for i in range(n):
        if validMaskPtr[i] == 0:
            rowOutPtr[i] = 0.0
            continue
        val = <double>matView[rowIdx, i]
        if not isfinite(val):
            return -1
        if applyLog2p1:
            rowOutPtr[i] = log2(((val if val > 0.0 else 0.0) * invLogDivisor) + 1.0)
        else:
            rowOutPtr[i] = val
    return 0


cdef void _tileMedianCenterRowC(
    double *rowPtr,
    const unsigned char *validMaskPtr,
    Py_ssize_t n,
    Py_ssize_t nValid,
    int tileBins,
    Py_ssize_t nTiles,
    int minTileValid,
    double *tileBufPtr,
    double *tileValsPtr,
    unsigned char *tileFinPtr,
    double *interpPtr,
    double *smoothPtr,
    double *winBufPtr,
    double *scratchPtr,
) noexcept nogil:
    cdef Py_ssize_t t, i0, i1, i, u, cnt, nFin = 0, firstFin = -1, lastFin = -1
    cdef Py_ssize_t prevFin, span, k, t0
    cdef int win
    cdef double globMed, v0, v1, invSpan, invTileBins, pos, frac, baseVal, val

    # pass 1 computes peak-immune per-tile medians on mappable bins
    for t in range(nTiles):
        i0 = t * tileBins
        i1 = i0 + tileBins
        if i1 > n:
            i1 = n
        cnt = 0
        for i in range(i0, i1):
            if validMaskPtr[i] != 0:
                tileBufPtr[cnt] = rowPtr[i]
                cnt += 1
        if cnt >= minTileValid:
            tileValsPtr[t] = _medianInPlaceC(tileBufPtr, cnt)
            tileFinPtr[t] = 1
            if firstFin < 0:
                firstFin = t
            lastFin = t
            nFin += 1
        else:
            tileValsPtr[t] = 0.0
            tileFinPtr[t] = 0

    if nFin == 0:
        u = 0
        for i in range(n):
            if validMaskPtr[i] != 0:
                val = rowPtr[i]
                scratchPtr[u] = val
                rowPtr[u] = val
                u += 1
        globMed = _medianInPlaceC(scratchPtr, nValid)
        for u in range(nValid):
            rowPtr[u] -= globMed
        return

    # pass 2 linearly interpolates missing tiles with constant edge clamping
    for t in range(firstFin):
        interpPtr[t] = tileValsPtr[firstFin]
    prevFin = firstFin
    interpPtr[firstFin] = tileValsPtr[firstFin]
    for t in range(firstFin + 1, lastFin + 1):
        if tileFinPtr[t] != 0:
            interpPtr[t] = tileValsPtr[t]
            span = t - prevFin
            if span > 1:
                v0 = tileValsPtr[prevFin]
                v1 = tileValsPtr[t]
                invSpan = 1.0 / <double>span
                for k in range(1, span):
                    interpPtr[prevFin + k] = v0 + (v1 - v0) * (<double>k * invSpan)
            prevFin = t
    for t in range(lastFin + 1, nTiles):
        interpPtr[t] = tileValsPtr[lastFin]

    win = <int>(nTiles if (nTiles & 1) == 1 else (nTiles - 1 if nTiles > 1 else 1))
    if win > 41:
        win = 41
    if win >= 3:
        _rollingMedianNearestC(interpPtr, smoothPtr, nTiles, win, winBufPtr)
    else:
        for t in range(nTiles):
            smoothPtr[t] = interpPtr[t]

    # pass 3 interpolates tile-center baseline and compacts centered values in place (u <= i)
    invTileBins = 1.0 / <double>tileBins
    u = 0
    for i in range(n):
        if validMaskPtr[i] == 0:
            continue
        if nTiles <= 1:
            baseVal = smoothPtr[0]
        else:
            pos = (<double>i) * invTileBins - 0.5
            if pos <= 0.0:
                baseVal = smoothPtr[0]
            elif pos >= <double>(nTiles - 1):
                baseVal = smoothPtr[nTiles - 1]
            else:
                t0 = <Py_ssize_t>floor(pos)
                frac = pos - <double>t0
                baseVal = smoothPtr[t0] + frac * (smoothPtr[t0 + 1] - smoothPtr[t0])
        rowPtr[u] = rowPtr[i] - baseVal
        u += 1


cdef void _fitBinom2EMC(
    const double *histPtr,
    const double *logCombPtr,
    int m,
    int nIter,
    double *pi1Out,
    double *p0Out,
    double *p1Out,
    double *llGainOut,
) noexcept nogil:
    cdef int k, it
    cdef double nTot = 0.0, kSum = 0.0, pObs, p0, p1, pi1
    cdef double logP0, logQ0, logP1, logQ1, logPi0, logPi1
    cdef double lp0, lp1, a0, a1, mx, w0, w1, r1, r0
    cdef double s0, s1, k0Sum, k1Sum, p1Floor, pObsC, logPObs, logQObs, lpSingle
    cdef double llMix = 0.0, llOne = 0.0

    for k in range(m + 1):
        nTot += histPtr[k]
        kSum += <double>k * histPtr[k]
    if nTot <= 0.0:
        pi1Out[0] = 0.0
        p0Out[0] = 0.0
        p1Out[0] = 0.0
        llGainOut[0] = 0.0
        return

    pObs = kSum / (<double>m * nTot)
    if pObs <= 1.0e-7 or pObs >= 1.0 - 1.0e-7:
        pi1Out[0] = 0.0
        p0Out[0] = pObs
        p1Out[0] = pObs
        llGainOut[0] = 0.0
        return

    p0 = pObs * 0.60
    if p0 < 0.001:
        p0 = 0.001
    elif p0 > 0.45:
        p0 = 0.45

    p1 = 0.75 if (pObs * 3.0) < 0.75 else (pObs * 3.0)
    if p1 < p0 + 0.25:
        p1 = p0 + 0.25
    if p1 > 0.995:
        p1 = 0.995

    pi1 = pObs
    if pi1 < 0.005:
        pi1 = 0.005
    elif pi1 > 0.15:
        pi1 = 0.15

    # closed-form EM over the (m + 1)-bin cross-replicate exceedance histogram
    for it in range(nIter):
        logP0 = log(p0)
        logQ0 = log(1.0 - p0)
        logP1 = log(p1)
        logQ1 = log(1.0 - p1)
        logPi0 = log(1.0 - pi1 if (1.0 - pi1) > 1.0e-6 else 1.0e-6)
        logPi1 = log(pi1 if pi1 > 1.0e-6 else 1.0e-6)

        s0 = 0.0
        s1 = 0.0
        k0Sum = 0.0
        k1Sum = 0.0
        for k in range(m + 1):
            lp0 = logCombPtr[k] + <double>k * logP0 + <double>(m - k) * logQ0
            lp1 = logCombPtr[k] + <double>k * logP1 + <double>(m - k) * logQ1
            a0 = logPi0 + lp0
            a1 = logPi1 + lp1
            mx = a0 if a0 >= a1 else a1
            w0 = exp(a0 - mx)
            w1 = exp(a1 - mx)
            r1 = w1 / (w0 + w1)
            r0 = 1.0 - r1
            s0 += histPtr[k] * r0
            s1 += histPtr[k] * r1
            k0Sum += histPtr[k] * r0 * <double>k
            k1Sum += histPtr[k] * r1 * <double>k

        if s0 < 1.0e-9:
            s0 = 1.0e-9
        if s1 < 1.0e-9:
            s1 = 1.0e-9

        pi1 = s1 / nTot
        if pi1 < 1.0e-6:
            pi1 = 1.0e-6
        elif pi1 > 0.45:
            pi1 = 0.45

        p0 = k0Sum / (<double>m * s0)
        if p0 < 1.0e-4:
            p0 = 1.0e-4
        elif p0 > 0.45:
            p0 = 0.45

        p1Floor = p0 + 0.25 if (p0 + 0.25) > 0.45 else 0.45
        p1 = k1Sum / (<double>m * s1)
        if p1 < p1Floor:
            p1 = p1Floor
        elif p1 > 0.998:
            p1 = 0.998

    pObsC = pObs
    if pObsC < 1.0e-6:
        pObsC = 1.0e-6
    elif pObsC > 1.0 - 1.0e-6:
        pObsC = 1.0 - 1.0e-6
    logPObs = log(pObsC)
    logQObs = log(1.0 - pObsC)
    logP0 = log(p0)
    logQ0 = log(1.0 - p0)
    logP1 = log(p1)
    logQ1 = log(1.0 - p1)
    logPi0 = log(1.0 - pi1 if (1.0 - pi1) > 1.0e-6 else 1.0e-6)
    logPi1 = log(pi1 if pi1 > 1.0e-6 else 1.0e-6)

    for k in range(m + 1):
        lpSingle = logCombPtr[k] + <double>k * logPObs + <double>(m - k) * logQObs
        lp0 = logCombPtr[k] + <double>k * logP0 + <double>(m - k) * logQ0
        lp1 = logCombPtr[k] + <double>k * logP1 + <double>(m - k) * logQ1
        llMix += histPtr[k] * _logAddExpC(logPi0 + lp0, logPi1 + lp1)
        llOne += histPtr[k] * lpSingle

    pi1Out[0] = pi1
    p0Out[0] = p0
    p1Out[0] = p1
    llGainOut[0] = (llMix - llOne) / nTot


cdef int _resolveSmoothBinsC(double scaleBP, int stepBP, Py_ssize_t nValid) noexcept nogil:
    cdef int smoothBins = 1
    cdef double rawSmooth

    if scaleBP >= 2600.0:
        rawSmooth = rint((scaleBP / 12.0) / <double>stepBP)
        # clamp in double precision before int cast to avoid overflow on large scaleBP
        if rawSmooth < 1.0:
            smoothBins = 1
        elif rawSmooth > 7.0:
            smoothBins = 7
        else:
            smoothBins = <int>rawSmooth
    if nValid > 0 and smoothBins > nValid:
        smoothBins = <int>nValid
    return smoothBins


def summarizeDawidSkeneNullC(
    trackMat,
    validMaskVec,
    activeIdxVec,
    int stepBP,
    double scaleBP,
    int applyLog2p1,
    Py_ssize_t maxSubsample=200000,
):
    r"""Collect per-replicate lower-bulk scales and strided mean/variance summaries in O(n) mem
    """
    arrMat = np.asarray(trackMat)
    if arrMat.ndim != 2:
        raise ValueError("`trackMat` must be two-dimensional")
    cdef int m = <int>arrMat.shape[0]
    cdef Py_ssize_t n = arrMat.shape[1]
    if m < 3:
        raise ValueError("Dawid-Skene budget estimation requires at least 3 replicates")
    if n <= 0:
        raise ValueError("`trackMat` must be non-empty")
    if stepBP <= 0:
        raise ValueError("`stepBP` must be a positive integer")
    if not isfinite(scaleBP) or scaleBP <= 0.0:
        raise ValueError("`scaleBP` must be a positive finite number")
    if maxSubsample < 1024:
        maxSubsample = 1024

    actArr = np.ascontiguousarray(activeIdxVec, dtype=np.int64)
    if actArr.ndim != 1 or actArr.shape[0] < 3:
        raise ValueError("`activeIdxVec` must contain at least 3 replicate indices")
    cdef int mAct = <int>actArr.shape[0]
    if np.any((actArr < 0) | (actArr >= m)):
        raise ValueError("`activeIdxVec` entries out of bounds")

    cdef int isFloat32 = 1 if arrMat.dtype == np.float32 else 0
    if not isFloat32 and arrMat.dtype != np.float64:
        arrMat = np.asarray(arrMat, dtype=np.float64)

    if validMaskVec is None:
        validU8Vec = np.ones(n, dtype=np.uint8)
    else:
        vMask = np.asarray(validMaskVec, dtype=bool)
        if vMask.shape != (n,):
            raise ValueError("`validMaskVec` must have length matching locus count")
        validU8Vec = np.ascontiguousarray(vMask, dtype=np.uint8)
    cdef Py_ssize_t nValid = <Py_ssize_t>np.count_nonzero(validU8Vec)
    cdef int smoothBins = _resolveSmoothBinsC(scaleBP, stepBP, nValid)

    cdef unsigned char[::1] validU8View = validU8Vec
    cdef long long[::1] actView = actArr
    cdef const float[:, :] matF32View = None
    cdef const double[:, :] matF64View = None
    if isFloat32:
        matF32View = arrMat
    else:
        matF64View = arrMat

    cdef int a, j, status = 0
    cdef Py_ssize_t i, u, t, p, nSub, stride, probeStride, nProbe, nextU, nChecked, nZero, nPos
    cdef double logDivisor = 1.0, invLogDivisor = 1.0, val = 0.0
    cdef double q10Arr[1]
    cdef double q10Out[1]
    cdef long long[::1] probeIdxView = None
    cdef double[::1] posBufView = None
    q10Arr[0] = 0.10

    if nValid < 16:
        if nValid > 0:
            with nogil:
                for a in range(mAct):
                    j = <int>actView[a]
                    for i in range(n):
                        if validU8View[i] != 0:
                            if isFloat32:
                                if not isfinite(<double>matF32View[j, i]):
                                    status = -1
                                    break
                            else:
                                if not isfinite(matF64View[j, i]):
                                    status = -1
                                    break
                    if status != 0:
                        break
            if status != 0:
                raise ValueError("`trackMat` contains non-finite values on valid loci")
        return {
            "smoothBins": int(smoothBins),
            "numValidLoci": int(nValid),
            "stride": 1,
            "logDivisor": 1.0,
            "meanSmSubVec": np.empty(0, dtype=np.float64),
            "empCrossVarSubVec": np.empty(0, dtype=np.float64),
            "medsVec": np.zeros(mAct, dtype=np.float64),
            "sLowVec": np.zeros(mAct, dtype=np.float64),
            "sTrimVec": np.zeros(mAct, dtype=np.float64),
        }

    # rescale high-multiplier sparse tracks (such as CPM or RPKM) by their 10th-percentile positive value
    if applyLog2p1:
        probeStride = (<Py_ssize_t>mAct * nValid) // maxSubsample
        if probeStride < 1:
            probeStride = 1
        nProbe = (nValid + probeStride - 1) // probeStride
        probeIdxVec = np.empty(nProbe, dtype=np.int64)
        posBufVec = np.empty(<Py_ssize_t>mAct * nProbe, dtype=np.float64)
        probeIdxView = probeIdxVec
        posBufView = posBufVec
        nChecked = 0
        nZero = 0
        nPos = 0
        with nogil:
            u = 0
            nextU = 0
            p = 0
            for i in range(n):
                if validU8View[i] != 0:
                    if u == nextU:
                        probeIdxView[p] = i
                        p += 1
                        nextU += probeStride
                    u += 1
            for a in range(mAct):
                j = <int>actView[a]
                for p in range(nProbe):
                    i = <Py_ssize_t>probeIdxView[p]
                    if isFloat32:
                        val = <double>matF32View[j, i]
                    else:
                        val = matF64View[j, i]
                    if not isfinite(val):
                        status = -1
                        break
                    nChecked += 1
                    if val <= 0.0:
                        nZero += 1
                    else:
                        posBufView[nPos] = val
                        nPos += 1
                if status != 0:
                    break
            if status == 0 and nChecked > 0 and (<double>nZero / <double>nChecked) >= 0.05 and nPos >= 32:
                _sortedQuantilesInPlaceC(&posBufView[0], nPos, q10Arr, 1, q10Out)
                if q10Out[0] > 2.0:
                    logDivisor = q10Out[0]
                    invLogDivisor = 1.0 / logDivisor
        if status != 0:
            raise ValueError("`trackMat` contains non-finite values on valid loci")

    stride = nValid // maxSubsample
    if stride < 1:
        stride = 1
    nSub = (nValid + stride - 1) // stride

    cdef int tileBins = 5000 // stepBP if stepBP <= 5000 else 1
    cdef Py_ssize_t nTiles = (n + tileBins - 1) // tileBins
    if nTiles < 1:
        nTiles = 1
    cdef int halfTile = (tileBins + 1) >> 1
    cdef int minTileValid = 16 if halfTile >= 16 else (halfTile if halfTile >= 1 else 1)

    rowVec = np.empty(n, dtype=np.float64)
    scratchVec = np.empty(nValid, dtype=np.float64)
    tileBufVec = np.empty(tileBins, dtype=np.float64)
    tileValsVec = np.empty(nTiles, dtype=np.float64)
    tileFinVec = np.empty(nTiles, dtype=np.uint8)
    interpVec = np.empty(nTiles, dtype=np.float64)
    smoothVec = np.empty(nTiles, dtype=np.float64)
    winBufVec = np.empty(41, dtype=np.float64)

    meanSmSubVec = np.zeros(nSub, dtype=np.float64)
    empCrossVarSubVec = np.zeros(nSub, dtype=np.float64)
    medsVec = np.zeros(mAct, dtype=np.float64)
    sLowVec = np.zeros(mAct, dtype=np.float64)
    sTrimVec = np.zeros(mAct, dtype=np.float64)

    cdef double[::1] rowView = rowVec
    cdef double[::1] scratchView = scratchVec
    cdef double[::1] tileBufView = tileBufVec
    cdef double[::1] tileValsView = tileValsVec
    cdef unsigned char[::1] tileFinView = tileFinVec
    cdef double[::1] interpView = interpVec
    cdef double[::1] smoothView = smoothVec
    cdef double[::1] winBufView = winBufVec
    cdef double[::1] meanSubView = meanSmSubVec
    cdef double[::1] empVarSubView = empCrossVarSubVec
    cdef double[::1] medsView = medsVec
    cdef double[::1] sLowView = sLowVec
    cdef double[::1] sTrimView = sTrimVec

    cdef double qPair[2]
    cdef double qPairOut[2]
    cdef double q75Arr[1]
    cdef double q75Out[1]
    cdef double medVal, q80Val, meanLow, diff, sumSqLow, invA1, invDof, delta, varT
    cdef Py_ssize_t nNeg, nLow

    qPair[0] = 0.50
    qPair[1] = 0.80
    q75Arr[0] = 0.75

    # pass 1 streams active replicates row-by-row for medians, lower-bulk SDs, and strided mean/variance
    with nogil:
        for a in range(mAct):
            j = <int>actView[a]
            if isFloat32:
                status = _loadRowF32C(matF32View, &validU8View[0], j, applyLog2p1, invLogDivisor, &rowView[0])
            else:
                status = _loadRowF64C(matF64View, &validU8View[0], j, applyLog2p1, invLogDivisor, &rowView[0])
            if status != 0:
                break

            _tileMedianCenterRowC(
                &rowView[0], &validU8View[0], n, nValid,
                tileBins, nTiles, minTileValid,
                &tileBufView[0], &tileValsView[0], &tileFinView[0],
                &interpView[0], &smoothView[0], &winBufView[0],
                &scratchView[0],
            )

            if smoothBins > 1:
                _uniformFilter1dNearestC(&rowView[0], &scratchView[0], nValid, smoothBins)
                for u in range(nValid):
                    rowView[u] = scratchView[u]
            else:
                for u in range(nValid):
                    scratchView[u] = rowView[u]

            # online mean and variance recurrence avoids cancellation across strided loci
            invA1 = 1.0 / <double>(a + 1)
            t = 0
            u = 0
            while u < nValid:
                val = rowView[u]
                delta = val - meanSubView[t]
                meanSubView[t] += delta * invA1
                empVarSubView[t] += delta * (val - meanSubView[t])
                t += 1
                u += stride

            _sortedQuantilesInPlaceC(&scratchView[0], nValid, qPair, 2, qPairOut)
            medVal = qPairOut[0]
            q80Val = qPairOut[1]
            medsView[a] = medVal

            # lower-half q75 scale around median guards against right-tail peak contamination
            nNeg = 0
            for u in range(nValid):
                val = rowView[u]
                if val < medVal:
                    scratchView[nNeg] = medVal - val
                    nNeg += 1
            if nNeg >= 32:
                _sortedQuantilesInPlaceC(&scratchView[0], nNeg, q75Arr, 1, q75Out)
                sLowView[a] = q75Out[0] / _NORM_PPF_875
            else:
                sLowView[a] = 0.0

            # two-pass population SD over lower 80% stays strictly positive on zero-inflated tracks
            nLow = 0
            meanLow = 0.0
            for u in range(nValid):
                val = rowView[u]
                if val <= q80Val:
                    meanLow += val
                    nLow += 1
            if nLow >= 32:
                meanLow /= <double>nLow
                sumSqLow = 0.0
                for u in range(nValid):
                    val = rowView[u]
                    if val <= q80Val:
                        diff = val - meanLow
                        sumSqLow += diff * diff
                sTrimView[a] = 1.35 * sqrt(sumSqLow / <double>nLow)
            else:
                sTrimView[a] = 0.0

        if status == 0:
            invDof = 1.0 / <double>(mAct - 1)
            for t in range(nSub):
                varT = empVarSubView[t] * invDof
                empVarSubView[t] = varT if varT > 0.0 else 0.0

    if status != 0:
        raise ValueError("`trackMat` contains non-finite values on valid loci")

    return {
        "smoothBins": int(smoothBins),
        "numValidLoci": int(nValid),
        "stride": int(stride),
        "logDivisor": float(logDivisor),
        "meanSmSubVec": meanSmSubVec,
        "empCrossVarSubVec": empCrossVarSubVec,
        "medsVec": medsVec,
        "sLowVec": sLowVec,
        "sTrimVec": sTrimVec,
    }


def fitDawidSkeneThresholdsC(
    trackMat,
    validMaskVec,
    activeIdxVec,
    threshMat,
    int stepBP,
    double scaleBP,
    int applyLog2p1,
    double logDivisor=1.0,
    double maxBudget=0.50,
    double minLogLikGain=5.0e-4,
    double minClassSeparation=0.25,
):
    """Count cross-replicate threshold exceedances and fit two-class Binomial EM per threshold row.

    Used as pass 2 of variance-anchored Dawid-Skene budget estimation after pass 1 and the
    empirical-null calibration produce the (nThresholds, mActive) exceedance bar matrix.
    """
    arrMat = np.asarray(trackMat)
    if arrMat.ndim != 2:
        raise ValueError("`trackMat` must be two-dimensional")
    cdef int m = <int>arrMat.shape[0]
    cdef Py_ssize_t n = arrMat.shape[1]
    if m < 3:
        raise ValueError("Dawid-Skene budget estimation requires at least 3 replicates")
    if n <= 0:
        raise ValueError("`trackMat` must be non-empty")
    if stepBP <= 0:
        raise ValueError("`stepBP` must be a positive integer")
    if not isfinite(scaleBP) or scaleBP <= 0.0:
        raise ValueError("`scaleBP` must be a positive finite number")
    if not isfinite(logDivisor) or logDivisor <= 0.0:
        raise ValueError("`logDivisor` must be a positive finite number")
    cdef double invLogDivisor = 1.0 / logDivisor
    if not isfinite(maxBudget) or not (0.0 < maxBudget <= 1.0):
        raise ValueError("`maxBudget` must lie in (0, 1]")
    if not isfinite(minLogLikGain) or minLogLikGain < 0.0:
        raise ValueError("`minLogLikGain` must be finite and non-negative")
    if not isfinite(minClassSeparation) or not (0.0 <= minClassSeparation < 1.0):
        raise ValueError("`minClassSeparation` must lie in [0, 1)")

    actArr = np.ascontiguousarray(activeIdxVec, dtype=np.int64)
    if actArr.ndim != 1 or actArr.shape[0] < 3:
        raise ValueError("`activeIdxVec` must contain at least 3 replicate indices")
    cdef int mAct = <int>actArr.shape[0]
    if np.any((actArr < 0) | (actArr >= m)):
        raise ValueError("`activeIdxVec` entries out of bounds")

    threshArr = np.ascontiguousarray(threshMat, dtype=np.float64)
    if threshArr.ndim != 2 or threshArr.shape[0] == 0 or threshArr.shape[1] != mAct:
        raise ValueError("`threshMat` must have shape (nThresholds, mActive)")
    if np.any(~np.isfinite(threshArr)):
        raise ValueError("`threshMat` must contain finite threshold values")
    cdef int nZ = <int>threshArr.shape[0]

    cdef int isFloat32 = 1 if arrMat.dtype == np.float32 else 0
    if not isFloat32 and arrMat.dtype != np.float64:
        arrMat = np.asarray(arrMat, dtype=np.float64)

    if validMaskVec is None:
        validU8Vec = np.ones(n, dtype=np.uint8)
    else:
        vMask = np.asarray(validMaskVec, dtype=bool)
        if vMask.shape != (n,):
            raise ValueError("`validMaskVec` must have length matching locus count")
        validU8Vec = np.ascontiguousarray(vMask, dtype=np.uint8)
    cdef Py_ssize_t nValid = <Py_ssize_t>np.count_nonzero(validU8Vec)
    cdef int smoothBins = _resolveSmoothBinsC(scaleBP, stepBP, nValid)

    estVec = np.zeros(nZ, dtype=np.float64)
    pi1Vec = np.zeros(nZ, dtype=np.float64)
    p0Vec = np.zeros(nZ, dtype=np.float64)
    p1Vec = np.zeros(nZ, dtype=np.float64)
    llGainVec = np.zeros(nZ, dtype=np.float64)

    cdef unsigned char[::1] validU8View = validU8Vec
    cdef long long[::1] actView = actArr
    cdef double[:, ::1] threshView = threshArr
    cdef const float[:, :] matF32View = None
    cdef const double[:, :] matF64View = None
    if isFloat32:
        matF32View = arrMat
    else:
        matF64View = arrMat

    cdef int a, j, zi, k, status = 0
    cdef Py_ssize_t i, u

    if nValid < 16:
        if nValid > 0:
            with nogil:
                for a in range(mAct):
                    j = <int>actView[a]
                    for i in range(n):
                        if validU8View[i] != 0:
                            if isFloat32:
                                if not isfinite(<double>matF32View[j, i]):
                                    status = -1
                                    break
                            else:
                                if not isfinite(matF64View[j, i]):
                                    status = -1
                                    break
                    if status != 0:
                        break
            if status != 0:
                raise ValueError("`trackMat` contains non-finite values on valid loci")
        return {
            "budgetFraction": 0.0,
            "validFraction": <double>nValid / <double>n,
            "numLoci": int(n),
            "numValidLoci": int(nValid),
            "numReplicates": int(m),
            "numActiveReplicates": int(mAct),
            "smoothBins": int(smoothBins),
            "thresholdBudgets": estVec.tolist(),
            "thresholdPi1": pi1Vec.tolist(),
            "thresholdP0": p0Vec.tolist(),
            "thresholdP1": p1Vec.tolist(),
            "thresholdLogLikGain": llGainVec.tolist(),
        }

    cdef int tileBins = 5000 // stepBP if stepBP <= 5000 else 1
    cdef Py_ssize_t nTiles = (n + tileBins - 1) // tileBins
    if nTiles < 1:
        nTiles = 1
    cdef int halfTile = (tileBins + 1) >> 1
    cdef int minTileValid = 16 if halfTile >= 16 else (halfTile if halfTile >= 1 else 1)
    cdef int useU8Counts = 1 if mAct <= 255 else 0

    rowVec = np.empty(n, dtype=np.float64)
    scratchVec = np.empty(nValid, dtype=np.float64)
    tileBufVec = np.empty(tileBins, dtype=np.float64)
    tileValsVec = np.empty(nTiles, dtype=np.float64)
    tileFinVec = np.empty(nTiles, dtype=np.uint8)
    interpVec = np.empty(nTiles, dtype=np.float64)
    smoothVec = np.empty(nTiles, dtype=np.float64)
    winBufVec = np.empty(41, dtype=np.float64)
    histVec = np.empty(mAct + 1, dtype=np.float64)
    logFactVec = np.empty(mAct + 1, dtype=np.float64)
    logCombVec = np.empty(mAct + 1, dtype=np.float64)
    estCopyVec = np.empty(nZ, dtype=np.float64)

    cdef double[::1] rowView = rowVec
    cdef double[::1] scratchView = scratchVec
    cdef double[::1] tileBufView = tileBufVec
    cdef double[::1] tileValsView = tileValsVec
    cdef unsigned char[::1] tileFinView = tileFinVec
    cdef double[::1] interpView = interpVec
    cdef double[::1] smoothView = smoothVec
    cdef double[::1] winBufView = winBufVec
    cdef unsigned char[:, ::1] kCountsU8View = None
    cdef int[:, ::1] kCountsI32View = None
    if useU8Counts:
        kCountsMat = np.zeros((nZ, nValid), dtype=np.uint8)
        kCountsU8View = kCountsMat
    else:
        kCountsMat = np.zeros((nZ, nValid), dtype=np.int32)
        kCountsI32View = kCountsMat
    cdef double[::1] histView = histVec
    cdef double[::1] logFactView = logFactVec
    cdef double[::1] logCombView = logCombVec
    cdef double[::1] estView = estVec
    cdef double[::1] pi1View = pi1Vec
    cdef double[::1] p0View = p0Vec
    cdef double[::1] p1View = p1Vec
    cdef double[::1] llGainView = llGainVec
    cdef double[::1] estCopyView = estCopyVec

    cdef double pi1Hat, p0Hat, p1Hat, llGain, threshVal, medBudget

    # pass 2 streams active replicates row-by-row to accumulate threshold exceedances in O(n) memory
    with nogil:
        for a in range(mAct):
            j = <int>actView[a]
            if isFloat32:
                status = _loadRowF32C(matF32View, &validU8View[0], j, applyLog2p1, invLogDivisor, &rowView[0])
            else:
                status = _loadRowF64C(matF64View, &validU8View[0], j, applyLog2p1, invLogDivisor, &rowView[0])
            if status != 0:
                break

            _tileMedianCenterRowC(
                &rowView[0], &validU8View[0], n, nValid,
                tileBins, nTiles, minTileValid,
                &tileBufView[0], &tileValsView[0], &tileFinView[0],
                &interpView[0], &smoothView[0], &winBufView[0],
                &scratchView[0],
            )

            if smoothBins > 1:
                _uniformFilter1dNearestC(&rowView[0], &scratchView[0], nValid, smoothBins)
                for u in range(nValid):
                    rowView[u] = scratchView[u]

            if useU8Counts:
                for zi in range(nZ):
                    threshVal = threshView[zi, a]
                    for u in range(nValid):
                        if rowView[u] > threshVal:
                            kCountsU8View[zi, u] += 1
            else:
                for zi in range(nZ):
                    threshVal = threshView[zi, a]
                    for u in range(nValid):
                        if rowView[u] > threshVal:
                            kCountsI32View[zi, u] += 1

        if status == 0:
            logFactView[0] = 0.0
            for k in range(1, mAct + 1):
                logFactView[k] = logFactView[k - 1] + log(<double>k)
            for k in range(mAct + 1):
                logCombView[k] = logFactView[mAct] - logFactView[k] - logFactView[mAct - k]

            for zi in range(nZ):
                for k in range(mAct + 1):
                    histView[k] = 0.0
                if useU8Counts:
                    for u in range(nValid):
                        histView[kCountsU8View[zi, u]] += 1.0
                else:
                    for u in range(nValid):
                        histView[kCountsI32View[zi, u]] += 1.0
                _fitBinom2EMC(
                    &histView[0], &logCombView[0], mAct, 80,
                    &pi1Hat, &p0Hat, &p1Hat, &llGain,
                )
                pi1View[zi] = pi1Hat
                p0View[zi] = p0Hat
                p1View[zi] = p1Hat
                llGainView[zi] = llGain
                if llGain < minLogLikGain or (p1Hat - p0Hat) < minClassSeparation:
                    estView[zi] = 0.0
                else:
                    estView[zi] = pi1Hat
                estCopyView[zi] = estView[zi]

            medBudget = _medianInPlaceC(&estCopyView[0], nZ)
            if medBudget < 0.0:
                medBudget = 0.0
            elif medBudget > maxBudget:
                medBudget = maxBudget

    if status != 0:
        raise ValueError("`trackMat` contains non-finite values on valid loci")

    return {
        "budgetFraction": float(medBudget),
        "validFraction": float(<double>nValid / <double>n),
        "numLoci": int(n),
        "numValidLoci": int(nValid),
        "numReplicates": int(m),
        "numActiveReplicates": int(mAct),
        "smoothBins": int(smoothBins),
        "thresholdBudgets": estVec.tolist(),
        "thresholdPi1": pi1Vec.tolist(),
        "thresholdP0": p0Vec.tolist(),
        "thresholdP1": p1Vec.tolist(),
        "thresholdLogLikGain": llGainVec.tolist(),
    }
