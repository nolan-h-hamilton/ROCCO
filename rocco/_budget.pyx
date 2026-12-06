# cython: language_level=3
# cython: boundscheck=False
# cython: wraparound=False
# cython: cdivision=True
# cython: initializedcheck=False

r"""These routines implement the variance-aware budget estimator"""

from libc.math cimport exp, fabs, floor, isfinite, log, log1p, log2, rint, sqrt

import numpy as np

cdef double _NORM_PPF_875 = 1.1503493803760079
cdef double _SOLO_TAIL_Z = 2.25
cdef double _SOLO_TAIL_ALPHA = 0.0122244726550447
cdef int _TILE_BASELINE_WINDOW_BP = 500000


cdef inline double _logAddExpC(double logA, double logB) noexcept nogil:
    if logA >= logB:
        return logA + log1p(exp(logB - logA))
    return logB + log1p(exp(logA - logB))


cdef void _quickselectC(
    double *bufPtr,
    Py_ssize_t lowInit,
    Py_ssize_t highInit,
    Py_ssize_t targetRank,
) noexcept nogil:

    # iterative 3-way partition avoids worst-case O(n^2)
    cdef Py_ssize_t lowIdx = lowInit
    cdef Py_ssize_t highIdx = highInit
    cdef Py_ssize_t midIdx, lessIdx, greaterIdx, scanIdx
    cdef double lowVal, midVal, highVal, pivotVal, swapVal

    # choose pivot using median-of-three
    while lowIdx < highIdx:
        midIdx = lowIdx + ((highIdx - lowIdx) >> 1)
        lowVal = bufPtr[lowIdx]
        midVal = bufPtr[midIdx]
        highVal = bufPtr[highIdx]
        if lowVal < midVal:
            if midVal < highVal:
                pivotVal = midVal
            elif lowVal < highVal:
                pivotVal = highVal
            else:
                pivotVal = lowVal
        else:
            if lowVal < highVal:
                pivotVal = lowVal
            elif midVal < highVal:
                pivotVal = highVal
            else:
                pivotVal = midVal

        lessIdx = lowIdx
        greaterIdx = highIdx
        scanIdx = lowIdx

        # partition around pivot, swapping elements as needed
        while scanIdx <= greaterIdx:
            if bufPtr[scanIdx] < pivotVal:
                swapVal = bufPtr[lessIdx]
                bufPtr[lessIdx] = bufPtr[scanIdx]
                bufPtr[scanIdx] = swapVal
                lessIdx += 1
                scanIdx += 1
            elif bufPtr[scanIdx] > pivotVal:
                swapVal = bufPtr[scanIdx]
                bufPtr[scanIdx] = bufPtr[greaterIdx]
                bufPtr[greaterIdx] = swapVal
                greaterIdx -= 1
            else:
                scanIdx += 1

        if targetRank < lessIdx:
            highIdx = lessIdx - 1
        elif targetRank > greaterIdx:
            lowIdx = greaterIdx + 1
        else:
            return


cdef double _medianInPlaceC(double *bufPtr, Py_ssize_t n) noexcept nogil:
    cdef Py_ssize_t midIdx, idx
    cdef double leftMaxVal, curVal

    if n <= 0:
        return 0.0
    if n == 1:
        return bufPtr[0]
    midIdx = n >> 1
    _quickselectC(bufPtr, 0, n - 1, midIdx)
    if (n & 1) == 1:
        return bufPtr[midIdx]
    leftMaxVal = bufPtr[0]
    for idx in range(1, midIdx):
        curVal = bufPtr[idx]
        if curVal > leftMaxVal:
            leftMaxVal = curVal
    return 0.5 * leftMaxVal + 0.5 * bufPtr[midIdx]


cdef void _sortedQuantilesInPlaceC(
    double *bufPtr,
    Py_ssize_t n,
    const double *quantilesPtr,
    int numQuantiles,
    double *outPtr,
) noexcept nogil:
    # incremental selection reuses upper partitions across
    # ... sorted quantiles q_0 <= q_1 <= q_{k-1}
    cdef int quantileIdx
    cdef Py_ssize_t lowIdx, highIdx, prevLowIdx = -1, scanIdx
    cdef int hasPrevHighVal = 0
    cdef double targetIdx, interpFrac, lowVal, highVal, prevHighVal = 0.0, curVal

    if n <= 0:
        for quantileIdx in range(numQuantiles):
            outPtr[quantileIdx] = 0.0
        return
    if n == 1:
        for quantileIdx in range(numQuantiles):
            outPtr[quantileIdx] = bufPtr[0]
        return

    for quantileIdx in range(numQuantiles):

        targetIdx = quantilesPtr[quantileIdx] * <double>(n - 1)
        lowIdx = <Py_ssize_t>floor(targetIdx)

        if lowIdx < 0:
            lowIdx = 0
        elif lowIdx >= n - 1:
            lowIdx = n - 1
        interpFrac = targetIdx - <double>lowIdx
        highIdx = lowIdx + 1 if (interpFrac > 0.0 and lowIdx < n - 1) else lowIdx

        if lowIdx > prevLowIdx:
            _quickselectC(bufPtr, prevLowIdx + 1, n - 1, lowIdx)
            prevLowIdx = lowIdx
            hasPrevHighVal = 0

        lowVal = bufPtr[lowIdx]
        if highIdx == lowIdx:
            outPtr[quantileIdx] = lowVal
        else:
            if not hasPrevHighVal:
                highVal = bufPtr[lowIdx + 1]
                for scanIdx in range(lowIdx + 2, n):
                    curVal = bufPtr[scanIdx]
                    if curVal < highVal:
                        highVal = curVal
                prevHighVal = highVal
                hasPrevHighVal = 1
            else:
                highVal = prevHighVal
            outPtr[quantileIdx] = lowVal + interpFrac * (highVal - lowVal)


cdef void _rollingMedianNearestC(
    const double *srcPtr,
    double *outPtr,
    Py_ssize_t n,
    int windowSize,
    double *windowBufPtr,
) noexcept nogil:
    cdef int halfWindow = windowSize >> 1
    cdef int offset
    cdef Py_ssize_t idx, srcIdx

    for idx in range(n):
        for offset in range(-halfWindow, halfWindow + 1):
            srcIdx = idx + offset
            if srcIdx < 0:
                srcIdx = 0
            elif srcIdx >= n:
                srcIdx = n - 1
            windowBufPtr[offset + halfWindow] = srcPtr[srcIdx]
        _quickselectC(windowBufPtr, 0, windowSize - 1, halfWindow)
        outPtr[idx] = windowBufPtr[halfWindow]


cdef void _uniformFilter1dNearestC(
    const double *srcPtr,
    double *dstPtr,
    Py_ssize_t n,
    int smoothBins,
) noexcept nogil:
    # direct <= 7-bin sum avoids prefix-sum cancellation while matching scipy nearest mode
    cdef int leftRadius = smoothBins >> 1
    cdef int rightRadius = smoothBins - 1 - leftRadius
    cdef int offset
    cdef Py_ssize_t idx, srcIdx, interiorEndIdx
    cdef double invWindowSize = 1.0 / <double>smoothBins
    cdef double windowSum

    if smoothBins <= 1 or n <= 0:
        for idx in range(n):
            dstPtr[idx] = srcPtr[idx]
        return

    interiorEndIdx = n - rightRadius
    if interiorEndIdx < leftRadius:
        for idx in range(n):
            windowSum = 0.0
            for offset in range(-leftRadius, rightRadius + 1):
                srcIdx = idx + offset
                if srcIdx < 0:
                    srcIdx = 0
                elif srcIdx >= n:
                    srcIdx = n - 1
                windowSum += srcPtr[srcIdx]
            dstPtr[idx] = windowSum * invWindowSize
        return

    for idx in range(leftRadius):
        windowSum = 0.0
        for offset in range(-leftRadius, rightRadius + 1):
            srcIdx = idx + offset
            if srcIdx < 0:
                srcIdx = 0
            elif srcIdx >= n:
                srcIdx = n - 1
            windowSum += srcPtr[srcIdx]
        dstPtr[idx] = windowSum * invWindowSize

    for idx in range(leftRadius, interiorEndIdx):
        windowSum = 0.0
        for offset in range(-leftRadius, rightRadius + 1):
            windowSum += srcPtr[idx + offset]
        dstPtr[idx] = windowSum * invWindowSize

    for idx in range(interiorEndIdx, n):
        windowSum = 0.0
        for offset in range(-leftRadius, rightRadius + 1):
            srcIdx = idx + offset
            if srcIdx < 0:
                srcIdx = 0
            elif srcIdx >= n:
                srcIdx = n - 1
            windowSum += srcPtr[srcIdx]
        dstPtr[idx] = windowSum * invWindowSize


cdef int _loadRowF64C(
    const double[:, :] matView,
    const unsigned char *validMaskPtr,
    int rowIdx,
    int applyLog2p1,
    double invLogDivisor,
    double *rowOutPtr,
) noexcept nogil:
    cdef Py_ssize_t locusIdx, numLoci = matView.shape[1]
    cdef double rawVal

    for locusIdx in range(numLoci):
        if validMaskPtr[locusIdx] == 0:
            rowOutPtr[locusIdx] = 0.0
            continue
        rawVal = matView[rowIdx, locusIdx]
        if not isfinite(rawVal):
            return -1
        if applyLog2p1:
            rowOutPtr[locusIdx] = log2(((rawVal if rawVal > 0.0 else 0.0) * invLogDivisor) + 1.0)
        else:
            rowOutPtr[locusIdx] = rawVal
    return 0


cdef int _loadRowF32C(
    const float[:, :] matView,
    const unsigned char *validMaskPtr,
    int rowIdx,
    int applyLog2p1,
    double invLogDivisor,
    double *rowOutPtr,
) noexcept nogil:
    cdef Py_ssize_t locusIdx, numLoci = matView.shape[1]
    cdef double rawVal

    for locusIdx in range(numLoci):
        if validMaskPtr[locusIdx] == 0:
            rowOutPtr[locusIdx] = 0.0
            continue
        rawVal = <double>matView[rowIdx, locusIdx]
        if not isfinite(rawVal):
            return -1
        if applyLog2p1:
            rowOutPtr[locusIdx] = log2(((rawVal if rawVal > 0.0 else 0.0) * invLogDivisor) + 1.0)
        else:
            rowOutPtr[locusIdx] = rawVal
    return 0


cdef int _resolveTileSmoothWindowC(
    int tileBins,
    int stepBP,
    Py_ssize_t numTiles,) noexcept nogil:
    r"""Set the smoothing radius in tiles"""
    cdef double tileBP = <double>tileBins * <double>stepBP
    cdef double rawTiles
    cdef int targetTiles

    if numTiles <= 1:
        return 1
    if tileBP < 1.0:
        tileBP = 1.0
    rawTiles = floor((<double>_TILE_BASELINE_WINDOW_BP / tileBP) + 0.5)
    targetTiles = 1 if rawTiles < 1.0 else <int>rawTiles
    if (targetTiles & 1) == 0:
        targetTiles += 1
    if targetTiles > numTiles:
        targetTiles = <int>(numTiles if (numTiles & 1) == 1 else numTiles - 1)
    if targetTiles < 1:
        targetTiles = 1
    return targetTiles


cdef void _tileMedianCenterRowC(
    double *rowPtr,
    const unsigned char *validMaskPtr,
    Py_ssize_t numLoci,
    Py_ssize_t numValidLoci,
    int tileBins,
    Py_ssize_t numTiles,
    int minValidPerTile,
    int smoothTileWindow,
    double *tileBufPtr,
    double *tileValsPtr,
    unsigned char *tileValidPtr,
    double *interpTilesPtr,
    double *smoothTilesPtr,
    double *windowBufPtr,
    double *scratchPtr,) noexcept nogil:
    r"""Center each tile by its median"""
    cdef Py_ssize_t tileIdx, tileStartIdx, tileEndIdx, locusIdx, validIdx
    cdef Py_ssize_t tileValidCount, numValidTiles = 0
    cdef Py_ssize_t firstValidTileIdx = -1, lastValidTileIdx = -1
    cdef Py_ssize_t prevValidTileIdx, tileSpan, stepIdx, leftTileIdx
    cdef double globalMedian, prevTileVal, currTileVal, invTileSpan
    cdef double invTileBins, tilePos, tileFrac, baselineVal, binVal

    # pass 1 computes peak-immune per-tile medians on mappable bins
    for tileIdx in range(numTiles):
        tileStartIdx = tileIdx * tileBins
        tileEndIdx = tileStartIdx + tileBins
        if tileEndIdx > numLoci:
            tileEndIdx = numLoci
        tileValidCount = 0
        for locusIdx in range(tileStartIdx, tileEndIdx):
            if validMaskPtr[locusIdx] != 0:
                tileBufPtr[tileValidCount] = rowPtr[locusIdx]
                tileValidCount += 1
        if tileValidCount >= minValidPerTile:
            tileValsPtr[tileIdx] = _medianInPlaceC(tileBufPtr, tileValidCount)
            tileValidPtr[tileIdx] = 1
            if firstValidTileIdx < 0:
                firstValidTileIdx = tileIdx
            lastValidTileIdx = tileIdx
            numValidTiles += 1
        else:
            tileValsPtr[tileIdx] = 0.0
            tileValidPtr[tileIdx] = 0

    if numValidTiles == 0:
        validIdx = 0
        for locusIdx in range(numLoci):
            if validMaskPtr[locusIdx] != 0:
                binVal = rowPtr[locusIdx]
                scratchPtr[validIdx] = binVal
                rowPtr[validIdx] = binVal
                validIdx += 1
        globalMedian = _medianInPlaceC(scratchPtr, numValidLoci)
        for validIdx in range(numValidLoci):
            rowPtr[validIdx] -= globalMedian
        return

    # pass 2 linearly interpolates missing tiles with constant edge clamping

    # fill missing tiles at start and end
    for tileIdx in range(firstValidTileIdx):
        interpTilesPtr[tileIdx] = tileValsPtr[firstValidTileIdx]
    prevValidTileIdx = firstValidTileIdx
    interpTilesPtr[firstValidTileIdx] = tileValsPtr[firstValidTileIdx]
    for tileIdx in range(firstValidTileIdx + 1, lastValidTileIdx + 1):
        if tileValidPtr[tileIdx] != 0:
            interpTilesPtr[tileIdx] = tileValsPtr[tileIdx]
            tileSpan = tileIdx - prevValidTileIdx
            if tileSpan > 1:
                prevTileVal = tileValsPtr[prevValidTileIdx]
                currTileVal = tileValsPtr[tileIdx]
                invTileSpan = 1.0 / <double>tileSpan
                for stepIdx in range(1, tileSpan):
                    interpTilesPtr[prevValidTileIdx + stepIdx] = (
                        prevTileVal + (currTileVal - prevTileVal) * (<double>stepIdx * invTileSpan)
                    )
            prevValidTileIdx = tileIdx
    for tileIdx in range(lastValidTileIdx + 1, numTiles):
        interpTilesPtr[tileIdx] = tileValsPtr[lastValidTileIdx]

    if smoothTileWindow >= 3:
        _rollingMedianNearestC(interpTilesPtr, smoothTilesPtr, numTiles, smoothTileWindow, windowBufPtr)
    else:
        for tileIdx in range(numTiles):
            smoothTilesPtr[tileIdx] = interpTilesPtr[tileIdx]

    # pass 3 interpolates tile-center baseline and compacts centered values in place (validIdx <= locusIdx)
    invTileBins = 1.0 / <double>tileBins
    validIdx = 0
    for locusIdx in range(numLoci):
        if validMaskPtr[locusIdx] == 0:
            continue
        if numTiles <= 1:
            baselineVal = smoothTilesPtr[0]
        else:
            tilePos = (<double>locusIdx) * invTileBins - 0.5
            if tilePos <= 0.0:
                baselineVal = smoothTilesPtr[0]
            elif tilePos >= <double>(numTiles - 1):
                baselineVal = smoothTilesPtr[numTiles - 1]
            else:
                leftTileIdx = <Py_ssize_t>floor(tilePos)
                tileFrac = tilePos - <double>leftTileIdx
                baselineVal = (
                    smoothTilesPtr[leftTileIdx]
                    + tileFrac * (smoothTilesPtr[leftTileIdx + 1] - smoothTilesPtr[leftTileIdx])
                )
        rowPtr[validIdx] = rowPtr[locusIdx] - baselineVal
        validIdx += 1


cdef void _fitBinom2EMC(
    const double *countHistPtr,
    const double *logCombPtr,
    int numReplicates,
    int numIters,
    double *pi1Out,
    double *p0Out,
    double *p1Out,
    double *logLikGainOut,) noexcept nogil:
    r"""Estimate the budget/occupancy params with mixture of binomials

    Separates background vs. enriched loci from the cross-replicate exceedance
    distribution :math:`n_k = \text{countHistPtr}[k]` for
    :math:`k \in \{0, \dots, m\}` (:math:`m = \text{numReplicates}`):

    .. math::

       P(K = k)
       = (1 - \pi_1)\,\mathsf{Binom}(k; m, p_0)
       + \pi_1\,\mathsf{Binom}(k; m, p_1),

    where:

    * :math:`\pi_1 \in [10^{-6}, 0.45]` is the estimated fraction of enriched (peak) loci,
    * :math:`p_0 \in [10^{-4}, 0.45]` and :math:`p_1 \in [\max(p_0 + 0.25, 0.45), 0.998]` are the per-replicate hit probabilities for background vs. peak loci
    """
    cdef int k, iterIdx
    cdef double totalLoci = 0.0, totalExceedances = 0.0, obsRate, p0, p1, pi1
    cdef double logP0, logOneMinusP0, logP1, logOneMinusP1, logPi0, logPi1
    cdef double logProb0, logProb1, logJoint0, logJoint1, maxLogJoint
    cdef double weight0, weight1, resp1, resp0
    cdef double respSum0, respSum1, exceedSum0, exceedSum1, p1Floor
    cdef double clampedObsRate, logObsRate, logOneMinusObs, logProbSingle
    cdef double logLikMix = 0.0, logLikSingle = 0.0

    for k in range(numReplicates + 1):
        totalLoci += countHistPtr[k]
        totalExceedances += <double>k * countHistPtr[k]
    if totalLoci <= 0.0:
        pi1Out[0] = 0.0
        p0Out[0] = 0.0
        p1Out[0] = 0.0
        logLikGainOut[0] = 0.0
        return

    obsRate = totalExceedances / (<double>numReplicates * totalLoci)
    if obsRate <= 1.0e-7 or obsRate >= 1.0 - 1.0e-7:
        pi1Out[0] = 0.0
        p0Out[0] = obsRate
        p1Out[0] = obsRate
        logLikGainOut[0] = 0.0
        return

    p0 = obsRate * 0.60
    if p0 < 0.001:
        p0 = 0.001
    elif p0 > 0.45:
        p0 = 0.45

    p1 = 0.75 if (obsRate * 3.0) < 0.75 else (obsRate * 3.0)
    if p1 < p0 + 0.25:
        p1 = p0 + 0.25
    if p1 > 0.995:
        p1 = 0.995

    pi1 = obsRate
    if pi1 < 0.005:
        pi1 = 0.005
    elif pi1 > 0.15:
        pi1 = 0.15

    # closed-form EM over the (numReplicates + 1)-bin cross-replicate exceedance histogram
    for iterIdx in range(numIters):
        # E-step: compute class responsibilities and accumulate weighted counts
        logP0 = log(p0)
        logOneMinusP0 = log(1.0 - p0)
        logP1 = log(p1)
        logOneMinusP1 = log(1.0 - p1)
        logPi0 = log(1.0 - pi1 if (1.0 - pi1) > 1.0e-6 else 1.0e-6)
        logPi1 = log(pi1 if pi1 > 1.0e-6 else 1.0e-6)

        respSum0 = 0.0
        respSum1 = 0.0
        exceedSum0 = 0.0
        exceedSum1 = 0.0
        for k in range(numReplicates + 1):
            logProb0 = logCombPtr[k] + <double>k * logP0 + <double>(numReplicates - k) * logOneMinusP0
            logProb1 = logCombPtr[k] + <double>k * logP1 + <double>(numReplicates - k) * logOneMinusP1
            logJoint0 = logPi0 + logProb0
            logJoint1 = logPi1 + logProb1
            maxLogJoint = logJoint0 if logJoint0 >= logJoint1 else logJoint1
            weight0 = exp(logJoint0 - maxLogJoint)
            weight1 = exp(logJoint1 - maxLogJoint)
            resp1 = weight1 / (weight0 + weight1)
            resp0 = 1.0 - resp1
            respSum0 += countHistPtr[k] * resp0
            respSum1 += countHistPtr[k] * resp1
            exceedSum0 += countHistPtr[k] * resp0 * <double>k
            exceedSum1 += countHistPtr[k] * resp1 * <double>k

        # M step: update pi1, p0, p1 with separation and boundary clamps
        if respSum0 < 1.0e-9:
            respSum0 = 1.0e-9
        if respSum1 < 1.0e-9:
            respSum1 = 1.0e-9

        pi1 = respSum1 / totalLoci
        if pi1 < 1.0e-6:
            pi1 = 1.0e-6
        elif pi1 > 0.45:
            pi1 = 0.45

        p0 = exceedSum0 / (<double>numReplicates * respSum0)
        if p0 < 1.0e-4:
            p0 = 1.0e-4
        elif p0 > 0.45:
            p0 = 0.45

        p1Floor = p0 + 0.25 if (p0 + 0.25) > 0.45 else 0.45
        p1 = exceedSum1 / (<double>numReplicates * respSum1)
        if p1 < p1Floor:
            p1 = p1Floor
        elif p1 > 0.998:
            p1 = 0.998

    clampedObsRate = obsRate
    if clampedObsRate < 1.0e-6:
        clampedObsRate = 1.0e-6
    elif clampedObsRate > 1.0 - 1.0e-6:
        clampedObsRate = 1.0 - 1.0e-6
    logObsRate = log(clampedObsRate)
    logOneMinusObs = log(1.0 - clampedObsRate)
    logP0 = log(p0)
    logOneMinusP0 = log(1.0 - p0)
    logP1 = log(p1)
    logOneMinusP1 = log(1.0 - p1)
    logPi0 = log(1.0 - pi1 if (1.0 - pi1) > 1.0e-6 else 1.0e-6)
    logPi1 = log(pi1 if pi1 > 1.0e-6 else 1.0e-6)

    for k in range(numReplicates + 1):
        logProbSingle = (
            logCombPtr[k] + <double>k * logObsRate + <double>(numReplicates - k) * logOneMinusObs
        )
        logProb0 = logCombPtr[k] + <double>k * logP0 + <double>(numReplicates - k) * logOneMinusP0
        logProb1 = logCombPtr[k] + <double>k * logP1 + <double>(numReplicates - k) * logOneMinusP1
        logLikMix += countHistPtr[k] * _logAddExpC(logPi0 + logProb0, logPi1 + logProb1)
        logLikSingle += countHistPtr[k] * logProbSingle

    pi1Out[0] = pi1
    p0Out[0] = p0
    p1Out[0] = p1
    logLikGainOut[0] = (logLikMix - logLikSingle) / totalLoci


cdef int _resolveSmoothBinsC(double scaleBP, int stepBP, Py_ssize_t numValidLoci) noexcept nogil:
    cdef int smoothBins = 1
    cdef double rawSmoothBins

    if scaleBP >= 2600.0:
        rawSmoothBins = rint((scaleBP / 12.0) / <double>stepBP)
        # clamp in double precision before int cast to avoid overflow on large scaleBP
        if rawSmoothBins < 1.0:
            smoothBins = 1
        elif rawSmoothBins > 7.0:
            smoothBins = 7
        else:
            smoothBins = <int>rawSmoothBins
    if numValidLoci > 0 and smoothBins > numValidLoci:
        smoothBins = <int>numValidLoci
    return smoothBins


cdef tuple _prepareBudgetInputs(
    trackMat,
    validMaskVec,
    activeIdxVec,
    int stepBP,
    double scaleBP,
):
    signalMat = np.asarray(trackMat)
    if signalMat.ndim != 2:
        raise ValueError("`trackMat` must be two-dimensional")
    cdef int numReplicates = <int>signalMat.shape[0]
    cdef Py_ssize_t numLoci = signalMat.shape[1]
    if numReplicates < 3:
        raise ValueError("Dawid-Skene budget estimation requires at least 3 replicates")
    if numLoci <= 0:
        raise ValueError("`trackMat` must be non-empty")
    if stepBP <= 0:
        raise ValueError("`stepBP` must be a positive integer")
    if not isfinite(scaleBP) or scaleBP <= 0.0:
        raise ValueError("`scaleBP` must be a positive finite number")

    activeIdxArr = np.ascontiguousarray(activeIdxVec, dtype=np.int64)
    if activeIdxArr.ndim != 1 or activeIdxArr.shape[0] < 3:
        raise ValueError("`activeIdxVec` must contain at least 3 replicate indices")
    cdef int numActiveReps = <int>activeIdxArr.shape[0]
    if np.any((activeIdxArr < 0) | (activeIdxArr >= numReplicates)):
        raise ValueError("`activeIdxVec` entries out of bounds")

    cdef int isFloat32 = 1 if signalMat.dtype == np.float32 else 0
    if not isFloat32 and signalMat.dtype != np.float64:
        signalMat = np.asarray(signalMat, dtype=np.float64)

    if validMaskVec is None:
        validMaskU8Vec = np.ones(numLoci, dtype=np.uint8)
    else:
        validBoolVec = np.asarray(validMaskVec, dtype=bool)
        if validBoolVec.shape != (numLoci,):
            raise ValueError("`validMaskVec` must have length matching locus count")
        validMaskU8Vec = np.ascontiguousarray(validBoolVec, dtype=np.uint8)
    cdef Py_ssize_t numValidLoci = <Py_ssize_t>np.count_nonzero(validMaskU8Vec)
    cdef int smoothBins = _resolveSmoothBinsC(scaleBP, stepBP, numValidLoci)
    return (
        signalMat,
        activeIdxArr,
        validMaskU8Vec,
        isFloat32,
        numReplicates,
        numLoci,
        numActiveReps,
        numValidLoci,
        smoothBins,
    )


def summarizeDawidSkeneNullC(
    trackMat,
    validMaskVec,
    activeIdxVec,
    int stepBP,
    double scaleBP,
    int applyLog2p1,
    Py_ssize_t maxSubsample=200000,
    int nSpatialBlocks=0,
    int returnSubsampled=0,
):
    r"""Collect per-replicate lower-bulk scales, optional spatial-block scales, and strided summaries in O(n) memory."""
    cdef int isFloat32, numReplicates, numActiveReps, smoothBins
    cdef Py_ssize_t numLoci, numValidLoci
    (
        signalMat,
        activeIdxArr,
        validMaskU8Vec,
        isFloat32,
        numReplicates,
        numLoci,
        numActiveReps,
        numValidLoci,
        smoothBins,
    ) = _prepareBudgetInputs(trackMat, validMaskVec, activeIdxVec, stepBP, scaleBP)
    if maxSubsample < 1024:
        maxSubsample = 1024
    if nSpatialBlocks < 0:
        raise ValueError("`nSpatialBlocks` must be non-negative")
    cdef int numBlocks = nSpatialBlocks if nSpatialBlocks >= 2 else 0

    cdef unsigned char[::1] validMaskU8View = validMaskU8Vec
    cdef long long[::1] activeIdxView = activeIdxArr
    cdef const float[:, :] trackF32View = None
    cdef const double[:, :] trackF64View = None
    if isFloat32:
        trackF32View = signalMat
    else:
        trackF64View = signalMat

    cdef int activePos, repIdx, blockIdx, status = 0, hasVariation = 0
    cdef Py_ssize_t locusIdx, validIdx, subIdx, probePos
    cdef Py_ssize_t numSubLoci, stride, probeStride, numProbeLoci, nextProbeValidIdx
    cdef Py_ssize_t numCheckedVals, numZeroVals, numPosVals
    cdef double logDivisor = 1.0, invLogDivisor = 1.0, curVal = 0.0, firstVal = 0.0
    cdef double q10ProbArr[1]
    cdef double q10ValArr[1]
    cdef long long[::1] probeIdxView = None
    cdef double[::1] posValsBufView = None
    q10ProbArr[0] = 0.10

    if numValidLoci < 16:
        if numValidLoci > 0:
            with nogil:
                for activePos in range(numActiveReps):
                    repIdx = <int>activeIdxView[activePos]
                    for locusIdx in range(numLoci):
                        if validMaskU8View[locusIdx] != 0:
                            if isFloat32:
                                if not isfinite(<double>trackF32View[repIdx, locusIdx]):
                                    status = -1
                                    break
                            else:
                                if not isfinite(trackF64View[repIdx, locusIdx]):
                                    status = -1
                                    break
                    if status != 0:
                        break
            if status != 0:
                raise ValueError("`trackMat` contains non-finite values on valid loci")
        outEmpty = {
            "smoothBins": int(smoothBins),
            "numValidLoci": int(numValidLoci),
            "stride": 1,
            "logDivisor": 1.0,
            "hasVariation": 0,
            "meanSmSubVec": np.empty(0, dtype=np.float64),
            "empCrossVarSubVec": np.empty(0, dtype=np.float64),
            "medsVec": np.zeros(numActiveReps, dtype=np.float64),
            "sLowVec": np.zeros(numActiveReps, dtype=np.float64),
            "sTrimVec": np.zeros(numActiveReps, dtype=np.float64),
            "sSparseVec": np.zeros(numActiveReps, dtype=np.float64),
        }
        if returnSubsampled != 0:
            outEmpty["smoothedSubMat"] = np.empty((numActiveReps, 0), dtype=np.float32)
        if numBlocks > 0:
            outEmpty["blockSubEdgesVec"] = np.zeros(numBlocks + 1, dtype=np.int64)
            outEmpty["blockSLowMat"] = np.zeros((numBlocks, numActiveReps), dtype=np.float64)
            outEmpty["blockSTrimMat"] = np.zeros((numBlocks, numActiveReps), dtype=np.float64)
            outEmpty["blockSSparseMat"] = np.zeros((numBlocks, numActiveReps), dtype=np.float64)
        return outEmpty

    # rescale high-multiplier sparse tracks (such as CPM or RPKM) by their 10th-percentile positive value
    if applyLog2p1:
        probeStride = (<Py_ssize_t>numActiveReps * numValidLoci) // maxSubsample
        if probeStride < 1:
            probeStride = 1
        numProbeLoci = (numValidLoci + probeStride - 1) // probeStride
        probeIdxVec = np.empty(numProbeLoci, dtype=np.int64)
        posValsBufVec = np.empty(<Py_ssize_t>numActiveReps * numProbeLoci, dtype=np.float64)
        probeIdxView = probeIdxVec
        posValsBufView = posValsBufVec
        numCheckedVals = 0
        numZeroVals = 0
        numPosVals = 0
        with nogil:
            validIdx = 0
            nextProbeValidIdx = 0
            probePos = 0
            for locusIdx in range(numLoci):
                if validMaskU8View[locusIdx] != 0:
                    if validIdx == nextProbeValidIdx:
                        probeIdxView[probePos] = locusIdx
                        probePos += 1
                        nextProbeValidIdx += probeStride
                    validIdx += 1
            for activePos in range(numActiveReps):
                repIdx = <int>activeIdxView[activePos]
                for probePos in range(numProbeLoci):
                    locusIdx = <Py_ssize_t>probeIdxView[probePos]
                    if isFloat32:
                        curVal = <double>trackF32View[repIdx, locusIdx]
                    else:
                        curVal = trackF64View[repIdx, locusIdx]
                    if not isfinite(curVal):
                        status = -1
                        break
                    numCheckedVals += 1
                    if curVal <= 0.0:
                        numZeroVals += 1
                    else:
                        posValsBufView[numPosVals] = curVal
                        numPosVals += 1
                if status != 0:
                    break
            if (
                status == 0
                and (<double>numZeroVals / <double>numCheckedVals) >= 0.05
                and numPosVals >= 32
            ):
                _sortedQuantilesInPlaceC(&posValsBufView[0], numPosVals, q10ProbArr, 1, q10ValArr)
                if q10ValArr[0] > 2.0:
                    logDivisor = q10ValArr[0]
                    invLogDivisor = 1.0 / logDivisor
        if status != 0:
            raise ValueError("`trackMat` contains non-finite values on valid loci")

    stride = numValidLoci // maxSubsample
    if stride < 1:
        stride = 1
    numSubLoci = (numValidLoci + stride - 1) // stride

    cdef int tileBins = 5000 // stepBP if stepBP <= 5000 else 1
    cdef Py_ssize_t numTiles = (numLoci + tileBins - 1) // tileBins
    cdef int halfTileBins = (tileBins + 1) >> 1
    cdef int minValidPerTile = 16 if halfTileBins >= 16 else halfTileBins
    cdef int smoothTileWindow = _resolveTileSmoothWindowC(tileBins, stepBP, numTiles)

    rowVec = np.empty(numLoci, dtype=np.float64)
    scratchVec = np.empty(numValidLoci, dtype=np.float64)
    tileBufVec = np.empty(tileBins, dtype=np.float64)
    tileValsVec = np.empty(numTiles, dtype=np.float64)
    tileValidVec = np.empty(numTiles, dtype=np.uint8)
    interpTilesVec = np.empty(numTiles, dtype=np.float64)
    smoothTilesVec = np.empty(numTiles, dtype=np.float64)
    windowBufVec = np.empty(smoothTileWindow, dtype=np.float64)

    meanSmSubVec = np.zeros(numSubLoci, dtype=np.float64)
    empCrossVarSubVec = np.zeros(numSubLoci, dtype=np.float64)
    medsVec = np.zeros(numActiveReps, dtype=np.float64)
    sLowVec = np.zeros(numActiveReps, dtype=np.float64)
    sTrimVec = np.zeros(numActiveReps, dtype=np.float64)
    sSparseVec = np.zeros(numActiveReps, dtype=np.float64)
    tieFracVec = np.zeros(numActiveReps, dtype=np.float64)
    posFracVec = np.zeros(numActiveReps, dtype=np.float64)
    posCountSubVec = np.zeros(numSubLoci, dtype=np.int32)
    soloRepSubVec = np.full(numSubLoci, -1, dtype=np.int32)
    soloValSubVec = np.zeros(numSubLoci, dtype=np.float64)

    cdef float[:, ::1] smoothedSubView = None
    if returnSubsampled != 0:
        smoothedSubMat = np.empty((numActiveReps, numSubLoci), dtype=np.float32)
        smoothedSubView = smoothedSubMat
    else:
        smoothedSubMat = None

    cdef long long[::1] blockSubEdgesView = None
    cdef double[:, ::1] blockSLowView = None
    cdef double[:, ::1] blockSTrimView = None
    cdef double[:, ::1] blockSSparseView = None
    cdef double[:, ::1] blockTieFracView = None
    cdef double[:, ::1] blockPosFracView = None
    if numBlocks > 0:
        blockSubEdgesVec = np.zeros(numBlocks + 1, dtype=np.int64)
        blockSLowMat = np.zeros((numBlocks, numActiveReps), dtype=np.float64)
        blockSTrimMat = np.zeros((numBlocks, numActiveReps), dtype=np.float64)
        blockSSparseMat = np.zeros((numBlocks, numActiveReps), dtype=np.float64)
        blockTieFracMat = np.zeros((numBlocks, numActiveReps), dtype=np.float64)
        blockPosFracMat = np.zeros((numBlocks, numActiveReps), dtype=np.float64)
        blockSubEdgesView = blockSubEdgesVec
        blockSLowView = blockSLowMat
        blockSTrimView = blockSTrimMat
        blockSSparseView = blockSSparseMat
        blockTieFracView = blockTieFracMat
        blockPosFracView = blockPosFracMat
        for blockIdx in range(numBlocks + 1):
            blockSubEdgesView[blockIdx] = (
                (<Py_ssize_t>blockIdx * numValidLoci // numBlocks) + stride - 1
            ) // stride
            if blockSubEdgesView[blockIdx] > numSubLoci:
                blockSubEdgesView[blockIdx] = numSubLoci
    else:
        blockSubEdgesVec = None
        blockSLowMat = None
        blockSTrimMat = None
        blockSSparseMat = None

    cdef double[::1] rowView = rowVec
    cdef double[::1] scratchView = scratchVec
    cdef double[::1] tileBufView = tileBufVec
    cdef double[::1] tileValsView = tileValsVec
    cdef unsigned char[::1] tileValidView = tileValidVec
    cdef double[::1] interpTilesView = interpTilesVec
    cdef double[::1] smoothTilesView = smoothTilesVec
    cdef double[::1] windowBufView = windowBufVec
    cdef double[::1] meanSmSubView = meanSmSubVec
    cdef double[::1] empCrossVarSubView = empCrossVarSubVec
    cdef double[::1] medsView = medsVec
    cdef double[::1] sLowView = sLowVec
    cdef double[::1] sTrimView = sTrimVec
    cdef double[::1] sSparseView = sSparseVec
    cdef double[::1] tieFracView = tieFracVec
    cdef double[::1] posFracView = posFracVec
    cdef int[::1] posCountSubView = posCountSubVec
    cdef int[::1] soloRepSubView = soloRepSubVec
    cdef double[::1] soloValSubView = soloValSubVec

    cdef double bulkQuantileProbsArr[3]
    cdef double bulkQuantileValsArr[3]
    cdef double soloQuantileProbArr[1]
    cdef double soloQuantileValArr[1]
    cdef double q125Val, medianVal, q80Val, lowerBulkMean, centeredDiff, lowerBulkSumSq
    cdef double invSampleCount, invActiveDof, welfordDelta, crossVarVal, zeroWeight, posFrac
    cdef double bQ125Val, bMedianVal, bQ80Val, bLowerMean, bLowerSumSq
    cdef Py_ssize_t numLowerBulk, tieCount, repPosCount, numSoloVals
    cdef Py_ssize_t bStart, bEnd, bLen, bSubStart, bSubEnd, bSubLen, bNumLower, bTieCount, bPosCount

    bulkQuantileProbsArr[0] = 0.125
    bulkQuantileProbsArr[1] = 0.50
    bulkQuantileProbsArr[2] = 0.80

    # pass 1 streams active replicates row-by-row for medians, lower-bulk SDs, and strided mean/variance
    with nogil:
        for activePos in range(numActiveReps):
            repIdx = <int>activeIdxView[activePos]
            if isFloat32:
                status = _loadRowF32C(trackF32View, &validMaskU8View[0], repIdx, applyLog2p1, invLogDivisor, &rowView[0])
            else:
                status = _loadRowF64C(trackF64View, &validMaskU8View[0], repIdx, applyLog2p1, invLogDivisor, &rowView[0])
            if status != 0:
                break

            _tileMedianCenterRowC(
                &rowView[0], &validMaskU8View[0], numLoci, numValidLoci,
                tileBins, numTiles, minValidPerTile, smoothTileWindow,
                &tileBufView[0], &tileValsView[0], &tileValidView[0],
                &interpTilesView[0], &smoothTilesView[0], &windowBufView[0],
                &scratchView[0],
            )

            if smoothBins > 1:
                _uniformFilter1dNearestC(&rowView[0], &scratchView[0], numValidLoci, smoothBins)
                for validIdx in range(numValidLoci):
                    rowView[validIdx] = scratchView[validIdx]
            else:
                for validIdx in range(numValidLoci):
                    scratchView[validIdx] = rowView[validIdx]

            # check full-resolution variation before strided caching so degenerate tracks stay zero
            if hasVariation == 0:
                firstVal = rowView[0]
                for validIdx in range(1, numValidLoci):
                    if fabs(rowView[validIdx] - firstVal) > 1.0e-12:
                        hasVariation = 1
                        break

            # online mean and variance recurrence avoids cancellation across strided loci
            invSampleCount = 1.0 / <double>(activePos + 1)
            subIdx = 0
            validIdx = 0
            while validIdx < numValidLoci:
                curVal = rowView[validIdx]
                if returnSubsampled != 0:
                    smoothedSubView[activePos, subIdx] = <float>curVal
                welfordDelta = curVal - meanSmSubView[subIdx]
                meanSmSubView[subIdx] += welfordDelta * invSampleCount
                empCrossVarSubView[subIdx] += welfordDelta * (curVal - meanSmSubView[subIdx])
                subIdx += 1
                validIdx += stride

            _sortedQuantilesInPlaceC(&scratchView[0], numValidLoci, bulkQuantileProbsArr, 3, bulkQuantileValsArr)
            q125Val = bulkQuantileValsArr[0]
            medianVal = bulkQuantileValsArr[1]
            q80Val = bulkQuantileValsArr[2]
            medsView[activePos] = medianVal

            # lower-half q75 distance around median equals median - q125 without a strict-< cliff on zero-inflated tracks
            if numValidLoci >= 32 and medianVal > q125Val:
                sLowView[activePos] = (medianVal - q125Val) / _NORM_PPF_875
            else:
                sLowView[activePos] = 0.0

            # record unreplicated positive excursions on strided loci to calibrate sparse noise tail
            repPosCount = 0
            subIdx = 0
            validIdx = 0
            while validIdx < numValidLoci:
                curVal = rowView[validIdx]
                if curVal > medianVal + 1.0e-12:
                    repPosCount += 1
                    if posCountSubView[subIdx] == 0:
                        soloRepSubView[subIdx] = activePos
                        soloValSubView[subIdx] = curVal - medianVal
                    posCountSubView[subIdx] += 1
                subIdx += 1
                validIdx += stride
            posFracView[activePos] = <double>repPosCount / <double>numSubLoci

            # two-pass population SD over lower 80% plus exact median-tie fraction for sparse tracks
            numLowerBulk = 0
            tieCount = 0
            lowerBulkMean = 0.0
            for validIdx in range(numValidLoci):
                curVal = rowView[validIdx]
                if fabs(curVal - medianVal) <= 1.0e-12:
                    tieCount += 1
                if curVal <= q80Val:
                    lowerBulkMean += curVal
                    numLowerBulk += 1

            tieFracView[activePos] = <double>tieCount / <double>numValidLoci
            if numLowerBulk >= 32:
                lowerBulkMean /= <double>numLowerBulk
                lowerBulkSumSq = 0.0
                for validIdx in range(numValidLoci):
                    curVal = rowView[validIdx]
                    if curVal <= q80Val:
                        centeredDiff = curVal - lowerBulkMean
                        lowerBulkSumSq += centeredDiff * centeredDiff
                sTrimView[activePos] = 1.35 * sqrt(lowerBulkSumSq / <double>numLowerBulk)
            else:
                # skip
                sTrimView[activePos] = 0.0

            # compute per-block lower-bulk scales directly from detrended rowView without extra track passes
            if numBlocks > 0:
                for blockIdx in range(numBlocks):
                    bStart = (<Py_ssize_t>blockIdx * numValidLoci) // numBlocks
                    bEnd = (<Py_ssize_t>(blockIdx + 1) * numValidLoci) // numBlocks
                    bLen = bEnd - bStart
                    if bLen < 64:
                        blockSLowView[blockIdx, activePos] = 0.0
                        blockSTrimView[blockIdx, activePos] = 0.0
                        blockTieFracView[blockIdx, activePos] = 0.0
                        blockPosFracView[blockIdx, activePos] = 0.0
                        continue
                    for validIdx in range(bLen):
                        scratchView[validIdx] = rowView[bStart + validIdx]
                    _sortedQuantilesInPlaceC(&scratchView[0], bLen, bulkQuantileProbsArr, 3, bulkQuantileValsArr)
                    bQ125Val = bulkQuantileValsArr[0]
                    bMedianVal = bulkQuantileValsArr[1]
                    bQ80Val = bulkQuantileValsArr[2]
                    if bMedianVal > bQ125Val:
                        blockSLowView[blockIdx, activePos] = (bMedianVal - bQ125Val) / _NORM_PPF_875
                    else:
                        blockSLowView[blockIdx, activePos] = 0.0

                    bNumLower = 0
                    bTieCount = 0
                    bLowerMean = 0.0
                    for validIdx in range(bStart, bEnd):
                        curVal = rowView[validIdx]
                        if fabs(curVal - bMedianVal) <= 1.0e-12:
                            bTieCount += 1
                        if curVal <= bQ80Val:
                            bLowerMean += curVal
                            bNumLower += 1
                    blockTieFracView[blockIdx, activePos] = <double>bTieCount / <double>bLen
                    if bNumLower >= 32:
                        bLowerMean /= <double>bNumLower
                        bLowerSumSq = 0.0
                        for validIdx in range(bStart, bEnd):
                            curVal = rowView[validIdx]
                            if curVal <= bQ80Val:
                                centeredDiff = curVal - bLowerMean
                                bLowerSumSq += centeredDiff * centeredDiff
                        blockSTrimView[blockIdx, activePos] = 1.35 * sqrt(bLowerSumSq / <double>bNumLower)
                    else:
                        blockSTrimView[blockIdx, activePos] = 0.0

                    bSubStart = blockSubEdgesView[blockIdx]
                    bSubEnd = blockSubEdgesView[blockIdx + 1]
                    bSubLen = bSubEnd - bSubStart
                    if bSubLen > 0:
                        bPosCount = 0
                        for subIdx in range(bSubStart, bSubEnd):
                            if rowView[subIdx * stride] > medianVal + 1.0e-12:
                                bPosCount += 1
                        blockPosFracView[blockIdx, activePos] = <double>bPosCount / <double>bSubLen
                    else:
                        blockPosFracView[blockIdx, activePos] = 0.0

        if status == 0:
            invActiveDof = 1.0 / <double>(numActiveReps - 1)
            for subIdx in range(numSubLoci):
                crossVarVal = empCrossVarSubView[subIdx] * invActiveDof
                empCrossVarSubView[subIdx] = crossVarVal if crossVarVal > 0.0 else 0.0

            # quantile-match strictly unreplicated (posCount == 1) excursions to the anchor Gaussian tail
            # scaled by min(1, 2 * tieFrac), the fraction of the lower half occupied by median ties
            for activePos in range(numActiveReps):
                zeroWeight = 2.0 * tieFracView[activePos]
                if zeroWeight <= 0.0:
                    sSparseView[activePos] = 0.0
                else:
                    if zeroWeight > 1.0:
                        zeroWeight = 1.0
                    posFrac = posFracView[activePos]
                    if posFrac <= _SOLO_TAIL_ALPHA:
                        sSparseView[activePos] = 0.0
                    else:
                        soloQuantileProbArr[0] = 1.0 - (_SOLO_TAIL_ALPHA / posFrac)
                        numSoloVals = 0
                        for subIdx in range(numSubLoci):
                            if posCountSubView[subIdx] == 1 and soloRepSubView[subIdx] == activePos:
                                scratchView[numSoloVals] = soloValSubView[subIdx]
                                numSoloVals += 1
                        if numSoloVals >= 32:
                            _sortedQuantilesInPlaceC(
                                &scratchView[0], numSoloVals, soloQuantileProbArr, 1, soloQuantileValArr
                            )
                            sSparseView[activePos] = zeroWeight * (soloQuantileValArr[0] / _SOLO_TAIL_Z)
                        else:
                            sSparseView[activePos] = 0.0

                if numBlocks > 0:
                    for blockIdx in range(numBlocks):
                        zeroWeight = 2.0 * blockTieFracView[blockIdx, activePos]
                        if zeroWeight <= 0.0:
                            blockSSparseView[blockIdx, activePos] = 0.0
                            continue
                        if zeroWeight > 1.0:
                            zeroWeight = 1.0
                        posFrac = blockPosFracView[blockIdx, activePos]
                        if posFrac <= _SOLO_TAIL_ALPHA:
                            blockSSparseView[blockIdx, activePos] = 0.0
                            continue
                        soloQuantileProbArr[0] = 1.0 - (_SOLO_TAIL_ALPHA / posFrac)
                        bSubStart = blockSubEdgesView[blockIdx]
                        bSubEnd = blockSubEdgesView[blockIdx + 1]
                        numSoloVals = 0
                        for subIdx in range(bSubStart, bSubEnd):
                            if posCountSubView[subIdx] == 1 and soloRepSubView[subIdx] == activePos:
                                scratchView[numSoloVals] = soloValSubView[subIdx]
                                numSoloVals += 1
                        if numSoloVals >= 16:
                            _sortedQuantilesInPlaceC(
                                &scratchView[0], numSoloVals, soloQuantileProbArr, 1, soloQuantileValArr
                            )
                            blockSSparseView[blockIdx, activePos] = (
                                zeroWeight * (soloQuantileValArr[0] / _SOLO_TAIL_Z)
                            )
                        else:
                            blockSSparseView[blockIdx, activePos] = 0.0

    if status != 0:
        raise ValueError("`trackMat` contains non-finite values on valid loci")

    outDict = {
        "smoothBins": int(smoothBins),
        "numValidLoci": int(numValidLoci),
        "stride": int(stride),
        "logDivisor": float(logDivisor),
        "hasVariation": int(hasVariation),
        "meanSmSubVec": meanSmSubVec,
        "empCrossVarSubVec": empCrossVarSubVec,
        "medsVec": medsVec,
        "sLowVec": sLowVec,
        "sTrimVec": sTrimVec,
        "sSparseVec": sSparseVec,
    }
    if returnSubsampled != 0:
        outDict["smoothedSubMat"] = smoothedSubMat
    if numBlocks > 0:
        outDict["blockSubEdgesVec"] = blockSubEdgesVec
        outDict["blockSLowMat"] = blockSLowMat
        outDict["blockSTrimMat"] = blockSTrimMat
        outDict["blockSSparseMat"] = blockSSparseMat
    return outDict


def fitDawidSkeneThresholdsC(
    trackMat,
    validMaskVec,
    activeIdxVec,
    threshMat,
    int stepBP,
    double scaleBP,
    int applyLog2p1,
    double logDivisor=1.0,
    double minBudget=0.0025,
    double maxBudget=0.25,
    double minLogLikGain=5.0e-4,
    double minClassSeparation=0.25,
):
    """Count cross-replicate threshold exceedances and fit two-class Binomial EM per threshold row.

    Used as pass 2 of variance-anchored Dawid-Skene budget estimation after pass 1 and the
    empirical-null calibration produce the (nThresholds, mActive) exceedance bar matrix.
    Non-degenerate tracks are clamped to [minBudget, maxBudget], while empty, constant, or
    all-zero tracks return 0.0.
    """
    cdef int isFloat32, numReplicates, numActiveReps, smoothBins
    cdef Py_ssize_t numLoci, numValidLoci
    (
        signalMat,
        activeIdxArr,
        validMaskU8Vec,
        isFloat32,
        numReplicates,
        numLoci,
        numActiveReps,
        numValidLoci,
        smoothBins,
    ) = _prepareBudgetInputs(trackMat, validMaskVec, activeIdxVec, stepBP, scaleBP)
    if not isfinite(logDivisor) or logDivisor <= 0.0:
        raise ValueError("`logDivisor` must be a positive finite number")

    if not isfinite(minBudget) or minBudget < 0.0 or minBudget > 1.0:
        raise ValueError("`minBudget` must lie in [0, 1]")

    if not isfinite(maxBudget) or maxBudget <= 0.0 or maxBudget > 1.0:
        raise ValueError("`maxBudget` must lie in (0, 1]")

    if minBudget > maxBudget:
        raise ValueError("`minBudget` must not exceed `maxBudget`")

    cdef double invLogDivisor = 1.0 / logDivisor
    threshArrMat = np.ascontiguousarray(threshMat, dtype=np.float64)
    if threshArrMat.ndim != 2 or threshArrMat.shape[0] == 0 or threshArrMat.shape[1] != numActiveReps:
        raise ValueError("`threshMat` must have shape (nThresholds, mActive)")
    if np.any(~np.isfinite(threshArrMat)):
        raise ValueError("`threshMat` must contain finite threshold values")
    cdef int numThresholds = <int>threshArrMat.shape[0]

    thresholdBudgetVec = np.zeros(numThresholds, dtype=np.float64)
    thresholdPi1Vec = np.zeros(numThresholds, dtype=np.float64)
    thresholdP0Vec = np.zeros(numThresholds, dtype=np.float64)
    thresholdP1Vec = np.zeros(numThresholds, dtype=np.float64)
    thresholdLogLikGainVec = np.zeros(numThresholds, dtype=np.float64)

    if numValidLoci < 16:
        return {
            "budgetFraction": 0.0,
            "validFraction": <double>numValidLoci / <double>numLoci,
            "numLoci": int(numLoci),
            "numValidLoci": int(numValidLoci),
            "numReplicates": int(numReplicates),
            "numActiveReplicates": int(numActiveReps),
            "smoothBins": int(smoothBins),
            "thresholdBudgets": thresholdBudgetVec.tolist(),
            "thresholdPi1": thresholdPi1Vec.tolist(),
            "thresholdP0": thresholdP0Vec.tolist(),
            "thresholdP1": thresholdP1Vec.tolist(),
            "thresholdLogLikGain": thresholdLogLikGainVec.tolist(),
        }

    cdef unsigned char[::1] validMaskU8View = validMaskU8Vec
    cdef long long[::1] activeIdxView = activeIdxArr
    cdef double[:, ::1] threshView = threshArrMat
    cdef const float[:, :] trackF32View = None
    cdef const double[:, :] trackF64View = None
    if isFloat32:
        trackF32View = signalMat
    else:
        trackF64View = signalMat

    cdef int activePos, repIdx, threshIdx, k, status = 0, hasVariation = 0
    cdef Py_ssize_t validIdx

    cdef int tileBins = 5000 // stepBP if stepBP <= 5000 else 1
    cdef Py_ssize_t numTiles = (numLoci + tileBins - 1) // tileBins
    cdef int halfTileBins = (tileBins + 1) >> 1
    cdef int minValidPerTile = 16 if halfTileBins >= 16 else halfTileBins
    cdef int smoothTileWindow = _resolveTileSmoothWindowC(tileBins, stepBP, numTiles)
    cdef int useU8Counts = 1 if numActiveReps <= 255 else 0

    rowVec = np.empty(numLoci, dtype=np.float64)
    scratchVec = np.empty(numValidLoci, dtype=np.float64)
    tileBufVec = np.empty(tileBins, dtype=np.float64)
    tileValsVec = np.empty(numTiles, dtype=np.float64)
    tileValidVec = np.empty(numTiles, dtype=np.uint8)
    interpTilesVec = np.empty(numTiles, dtype=np.float64)
    smoothTilesVec = np.empty(numTiles, dtype=np.float64)
    windowBufVec = np.empty(smoothTileWindow, dtype=np.float64)
    countHistVec = np.empty(numActiveReps + 1, dtype=np.float64)
    logFactVec = np.empty(numActiveReps + 1, dtype=np.float64)
    logCombVec = np.empty(numActiveReps + 1, dtype=np.float64)
    budgetSortBufVec = np.empty(numThresholds, dtype=np.float64)

    cdef double[::1] rowView = rowVec
    cdef double[::1] scratchView = scratchVec
    cdef double[::1] tileBufView = tileBufVec
    cdef double[::1] tileValsView = tileValsVec
    cdef unsigned char[::1] tileValidView = tileValidVec
    cdef double[::1] interpTilesView = interpTilesVec
    cdef double[::1] smoothTilesView = smoothTilesVec
    cdef double[::1] windowBufView = windowBufVec
    cdef unsigned char[:, ::1] exceedCountsU8View = None
    cdef int[:, ::1] exceedCountsI32View = None
    if useU8Counts:
        exceedCountsMat = np.zeros((numThresholds, numValidLoci), dtype=np.uint8)
        exceedCountsU8View = exceedCountsMat
    else:
        exceedCountsMat = np.zeros((numThresholds, numValidLoci), dtype=np.int32)
        exceedCountsI32View = exceedCountsMat
    cdef double[::1] countHistView = countHistVec
    cdef double[::1] logFactView = logFactVec
    cdef double[::1] logCombView = logCombVec
    cdef double[::1] thresholdBudgetView = thresholdBudgetVec
    cdef double[::1] thresholdPi1View = thresholdPi1Vec
    cdef double[::1] thresholdP0View = thresholdP0Vec
    cdef double[::1] thresholdP1View = thresholdP1Vec
    cdef double[::1] thresholdLogLikGainView = thresholdLogLikGainVec
    cdef double[::1] budgetSortBufView = budgetSortBufVec

    cdef double pi1Hat, p0Hat, p1Hat, logLikGain, threshVal, medianBudget, firstVal

    # pass 2 streams active replicates row-by-row to accumulate threshold exceedances in O(n) memory
    with nogil:
        for activePos in range(numActiveReps):
            repIdx = <int>activeIdxView[activePos]
            if isFloat32:
                status = _loadRowF32C(trackF32View, &validMaskU8View[0], repIdx, applyLog2p1, invLogDivisor, &rowView[0])
            else:
                status = _loadRowF64C(trackF64View, &validMaskU8View[0], repIdx, applyLog2p1, invLogDivisor, &rowView[0])
            if status != 0:
                break

            _tileMedianCenterRowC(
                &rowView[0], &validMaskU8View[0], numLoci, numValidLoci,
                tileBins, numTiles, minValidPerTile, smoothTileWindow,
                &tileBufView[0], &tileValsView[0], &tileValidView[0],
                &interpTilesView[0], &smoothTilesView[0], &windowBufView[0],
                &scratchView[0],
            )

            if smoothBins > 1:
                _uniformFilter1dNearestC(&rowView[0], &scratchView[0], numValidLoci, smoothBins)
                for validIdx in range(numValidLoci):
                    rowView[validIdx] = scratchView[validIdx]

            # distinguish non-degenerate tracks from constant or all-zero tracks before flooring
            if hasVariation == 0:
                firstVal = rowView[0]
                for validIdx in range(1, numValidLoci):
                    if fabs(rowView[validIdx] - firstVal) > 1.0e-12:
                        hasVariation = 1
                        break

            if useU8Counts:
                for threshIdx in range(numThresholds):
                    threshVal = threshView[threshIdx, activePos]
                    for validIdx in range(numValidLoci):
                        if rowView[validIdx] > threshVal:
                            exceedCountsU8View[threshIdx, validIdx] += 1
            else:
                for threshIdx in range(numThresholds):
                    threshVal = threshView[threshIdx, activePos]
                    for validIdx in range(numValidLoci):
                        if rowView[validIdx] > threshVal:
                            exceedCountsI32View[threshIdx, validIdx] += 1

        if status == 0:
            logFactView[0] = 0.0
            for k in range(1, numActiveReps + 1):
                logFactView[k] = logFactView[k - 1] + log(<double>k)
            for k in range(numActiveReps + 1):
                logCombView[k] = logFactView[numActiveReps] - logFactView[k] - logFactView[numActiveReps - k]

            for threshIdx in range(numThresholds):
                for k in range(numActiveReps + 1):
                    countHistView[k] = 0.0
                if useU8Counts:
                    for validIdx in range(numValidLoci):
                        countHistView[exceedCountsU8View[threshIdx, validIdx]] += 1.0
                else:
                    for validIdx in range(numValidLoci):
                        countHistView[exceedCountsI32View[threshIdx, validIdx]] += 1.0
                _fitBinom2EMC(
                    &countHistView[0], &logCombView[0], numActiveReps, 80,
                    &pi1Hat, &p0Hat, &p1Hat, &logLikGain,
                )
                thresholdPi1View[threshIdx] = pi1Hat
                thresholdP0View[threshIdx] = p0Hat
                thresholdP1View[threshIdx] = p1Hat
                thresholdLogLikGainView[threshIdx] = logLikGain
                if logLikGain < minLogLikGain or (p1Hat - p0Hat) < minClassSeparation:
                    thresholdBudgetView[threshIdx] = 0.0
                else:
                    thresholdBudgetView[threshIdx] = pi1Hat
                budgetSortBufView[threshIdx] = thresholdBudgetView[threshIdx]

            medianBudget = _medianInPlaceC(&budgetSortBufView[0], numThresholds)
            if hasVariation == 0:
                medianBudget = 0.0
            else:
                if medianBudget < minBudget:
                    medianBudget = minBudget
                if medianBudget > maxBudget:
                    medianBudget = maxBudget

    if status != 0:
        raise ValueError("`trackMat` contains non-finite values on valid loci")

    return {
        "budgetFraction": float(medianBudget),
        "validFraction": float(<double>numValidLoci / <double>numLoci),
        "numLoci": int(numLoci),
        "numValidLoci": int(numValidLoci),
        "numReplicates": int(numReplicates),
        "numActiveReplicates": int(numActiveReps),
        "smoothBins": int(smoothBins),
        "thresholdBudgets": thresholdBudgetVec.tolist(),
        "thresholdPi1": thresholdPi1Vec.tolist(),
        "thresholdP0": thresholdP0Vec.tolist(),
        "thresholdP1": thresholdP1Vec.tolist(),
        "thresholdLogLikGain": thresholdLogLikGainVec.tolist(),
    }


def fitDawidSkeneFromSubsampledC(
    smoothedSubMat,
    threshMat,
    Py_ssize_t numLoci,
    Py_ssize_t numValidLoci,
    int numReplicates,
    int smoothBins,
    int hasVariation,
    double minBudget=0.0025,
    double maxBudget=0.25,
    double minLogLikGain=5.0e-4,
    double minClassSeparation=0.25,
):
    """Fit the two-class binomial mix. EM directly on detrended and smoothed subsampled tracks.

    Used by multi-chromosome budget estimation after cross-chrom empirical Bayes
    moderation on null scale.
    """
    subArrMat = np.ascontiguousarray(smoothedSubMat, dtype=np.float32)
    if subArrMat.ndim != 2:
        raise ValueError("`smoothedSubMat` must be two-dimensional")
    cdef int numActiveReps = <int>subArrMat.shape[0]
    cdef Py_ssize_t numSubLoci = subArrMat.shape[1]
    if numActiveReps < 3:
        raise ValueError("Dawid-Skene budget estimation requires at least 3 active replicates")
    if numLoci <= 0:
        raise ValueError("`numLoci` must be positive")
    if numValidLoci < 0 or numValidLoci > numLoci:
        raise ValueError("`numValidLoci` must lie in [0, numLoci]")
    if numReplicates < numActiveReps:
        raise ValueError("`numReplicates` must be at least `numActiveReplicates`")
    if not isfinite(minBudget) or minBudget < 0.0 or minBudget > 1.0:
        raise ValueError("`minBudget` must lie in [0, 1]")
    if not isfinite(maxBudget) or maxBudget <= 0.0 or maxBudget > 1.0:
        raise ValueError("`maxBudget` must lie in (0, 1]")
    if minBudget > maxBudget:
        raise ValueError("`minBudget` must not exceed `maxBudget`")
    if not isfinite(minLogLikGain) or minLogLikGain < 0.0:
        raise ValueError("`minLogLikGain` must be finite and non-negative")
    if not isfinite(minClassSeparation) or minClassSeparation < 0.0 or minClassSeparation >= 1.0:
        raise ValueError("`minClassSeparation` must lie in [0, 1)")
    if numSubLoci > 0 and np.any(~np.isfinite(subArrMat)):
        raise ValueError("`smoothedSubMat` contains non-finite values")

    threshArrMat = np.ascontiguousarray(threshMat, dtype=np.float64)
    if threshArrMat.ndim != 2 or threshArrMat.shape[0] == 0 or threshArrMat.shape[1] != numActiveReps:
        raise ValueError("`threshMat` must have shape (nThresholds, mActive)")
    if np.any(~np.isfinite(threshArrMat)):
        raise ValueError("`threshMat` must contain finite threshold values")
    cdef int numThresholds = <int>threshArrMat.shape[0]

    thresholdBudgetVec = np.zeros(numThresholds, dtype=np.float64)
    thresholdPi1Vec = np.zeros(numThresholds, dtype=np.float64)
    thresholdP0Vec = np.zeros(numThresholds, dtype=np.float64)
    thresholdP1Vec = np.zeros(numThresholds, dtype=np.float64)
    thresholdLogLikGainVec = np.zeros(numThresholds, dtype=np.float64)

    if numValidLoci < 16 or numSubLoci == 0:
        return {
            "budgetFraction": 0.0,
            "validFraction": float(<double>numValidLoci / <double>numLoci),
            "numLoci": int(numLoci),
            "numValidLoci": int(numValidLoci),
            "numReplicates": int(numReplicates),
            "numActiveReplicates": int(numActiveReps),
            "smoothBins": int(smoothBins),
            "thresholdBudgets": thresholdBudgetVec.tolist(),
            "thresholdPi1": thresholdPi1Vec.tolist(),
            "thresholdP0": thresholdP0Vec.tolist(),
            "thresholdP1": thresholdP1Vec.tolist(),
            "thresholdLogLikGain": thresholdLogLikGainVec.tolist(),
        }

    cdef const float[:, ::1] subView = subArrMat
    cdef double[:, ::1] threshView = threshArrMat
    cdef int useU8Counts = 1 if numActiveReps <= 255 else 0
    cdef unsigned char[:, ::1] exceedCountsU8View = None
    cdef int[:, ::1] exceedCountsI32View = None
    if useU8Counts:
        exceedCountsMat = np.zeros((numThresholds, numSubLoci), dtype=np.uint8)
        exceedCountsU8View = exceedCountsMat
    else:
        exceedCountsMat = np.zeros((numThresholds, numSubLoci), dtype=np.int32)
        exceedCountsI32View = exceedCountsMat

    countHistVec = np.empty(numActiveReps + 1, dtype=np.float64)
    logFactVec = np.empty(numActiveReps + 1, dtype=np.float64)
    logCombVec = np.empty(numActiveReps + 1, dtype=np.float64)
    budgetSortBufVec = np.empty(numThresholds, dtype=np.float64)

    cdef double[::1] countHistView = countHistVec
    cdef double[::1] logFactView = logFactVec
    cdef double[::1] logCombView = logCombVec
    cdef double[::1] thresholdBudgetView = thresholdBudgetVec
    cdef double[::1] thresholdPi1View = thresholdPi1Vec
    cdef double[::1] thresholdP0View = thresholdP0Vec
    cdef double[::1] thresholdP1View = thresholdP1Vec
    cdef double[::1] thresholdLogLikGainView = thresholdLogLikGainVec
    cdef double[::1] budgetSortBufView = budgetSortBufVec

    cdef int activePos, threshIdx, k
    cdef Py_ssize_t subIdx
    cdef double pi1Hat, p0Hat, p1Hat, logLikGain, threshVal, medianBudget

    with nogil:
        for activePos in range(numActiveReps):
            if useU8Counts:
                for threshIdx in range(numThresholds):
                    threshVal = threshView[threshIdx, activePos]
                    for subIdx in range(numSubLoci):
                        if <double>subView[activePos, subIdx] > threshVal:
                            exceedCountsU8View[threshIdx, subIdx] += 1
            else:
                for threshIdx in range(numThresholds):
                    threshVal = threshView[threshIdx, activePos]
                    for subIdx in range(numSubLoci):
                        if <double>subView[activePos, subIdx] > threshVal:
                            exceedCountsI32View[threshIdx, subIdx] += 1

        logFactView[0] = 0.0
        for k in range(1, numActiveReps + 1):
            logFactView[k] = logFactView[k - 1] + log(<double>k)
        for k in range(numActiveReps + 1):
            logCombView[k] = logFactView[numActiveReps] - logFactView[k] - logFactView[numActiveReps - k]

        for threshIdx in range(numThresholds):
            for k in range(numActiveReps + 1):
                countHistView[k] = 0.0
            if useU8Counts:
                for subIdx in range(numSubLoci):
                    countHistView[exceedCountsU8View[threshIdx, subIdx]] += 1.0
            else:
                for subIdx in range(numSubLoci):
                    countHistView[exceedCountsI32View[threshIdx, subIdx]] += 1.0
            _fitBinom2EMC(
                &countHistView[0], &logCombView[0], numActiveReps, 80,
                &pi1Hat, &p0Hat, &p1Hat, &logLikGain,
            )
            thresholdPi1View[threshIdx] = pi1Hat
            thresholdP0View[threshIdx] = p0Hat
            thresholdP1View[threshIdx] = p1Hat
            thresholdLogLikGainView[threshIdx] = logLikGain
            if logLikGain < minLogLikGain or (p1Hat - p0Hat) < minClassSeparation:
                thresholdBudgetView[threshIdx] = 0.0
            else:
                thresholdBudgetView[threshIdx] = pi1Hat
            budgetSortBufView[threshIdx] = thresholdBudgetView[threshIdx]

        medianBudget = _medianInPlaceC(&budgetSortBufView[0], numThresholds)
        if hasVariation == 0:
            medianBudget = 0.0
        else:
            if medianBudget < minBudget:
                medianBudget = minBudget
            if medianBudget > maxBudget:
                medianBudget = maxBudget

    return {
        "budgetFraction": float(medianBudget),
        "validFraction": float(<double>numValidLoci / <double>numLoci),
        "numLoci": int(numLoci),
        "numValidLoci": int(numValidLoci),
        "numReplicates": int(numReplicates),
        "numActiveReplicates": int(numActiveReps),
        "smoothBins": int(smoothBins),
        "thresholdBudgets": thresholdBudgetVec.tolist(),
        "thresholdPi1": thresholdPi1Vec.tolist(),
        "thresholdP0": thresholdP0Vec.tolist(),
        "thresholdP1": thresholdP1Vec.tolist(),
        "thresholdLogLikGain": thresholdLogLikGainVec.tolist(),
    }
