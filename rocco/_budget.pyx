# cython: language_level=3
# cython: boundscheck=False
# cython: wraparound=False
# cython: cdivision=True
# cython: initializedcheck=False

r"""These routines implement the variance-aware budget estimator"""

from libc.math cimport exp, fabs, floor, isfinite, log, log1p, log2, rint, sqrt
from libc.stddef cimport size_t
from libc.stdint cimport int64_t, uint8_t

import numpy as np

from ._cChecking cimport (
    checkBudgetParamsC,
    checkContig1dF64C,
    checkContig2dF32C,
    checkFiniteF64C,
    checkIndexVec1dC,
    checkMaskedRowsFiniteC,
    checkNonNegFiniteF64C,
    checkNonNegIntC,
    checkPosFiniteF64C,
    checkPosIntC,
    checkThresholdMatC,
    checkTrackMat2dC,
    checkUnitIntervalF64C,
    checkValidMaskU8C,
    countNonZeroU8C,
)
from ._cOrderStats cimport (
    MOVMED_PADVALUE,
    MovMedianWork,
    medianInPlace,
    movMedian1d,
    movMedianAlloc,
    movMedianFree,
    quantileInPlace,
    quantilesSortedInPlace,
)
from ._cDeadLoci cimport (
    DeadLociWork,
    deadLociAlloc,
    deadLociFinalize,
    deadLociFree,
    deadLociPass1Row,
    deadLociPass2Row,
    deadLociPreparePass2,
    dilateBoolMask,
)
from .constants import (
    _DEFAULT_BUDGET_SUBSAMPLE,
    _DEFAULT_MAX_BUDGET,
    _DEFAULT_MAX_SMOOTH_BINS,
    _DEFAULT_MIN_BUDGET,
    _DEFAULT_MIN_CLASS_SEPARATION,
    _DEFAULT_MIN_LOG_LIK_GAIN,
    _DEFAULT_PROBE_MAX_SUBSAMPLE,
    _DEFAULT_TILE_BP,
    _NORM_PPF_875,
)

cdef double _NORM_PPF_875_C = float(_NORM_PPF_875)
cdef int _DEFAULT_TILE_BP_C = int(_DEFAULT_TILE_BP)
cdef int _DEFAULT_MAX_SMOOTH_BINS_C = int(_DEFAULT_MAX_SMOOTH_BINS)


cdef inline double _logAddExpC(double logA, double logB) noexcept nogil:
    if logA >= logB:
        return logA + log1p(exp(logB - logA))
    return logB + log1p(exp(logA - logB))


cdef void _uniformFilter1dNearestC(
    const double *srcPtr,
    double *dstPtr,
    Py_ssize_t n,
    int smoothBins,
) noexcept nogil:
    """Apply a moving average to ``srcPtr``, repeating array ends."""
    cdef int leftRadius = smoothBins >> 1
    cdef int rightRadius = smoothBins - 1 - leftRadius
    cdef int offset
    cdef Py_ssize_t idx, srcIdx, nonEdgeEndIdx
    cdef double invWindowSize = 1.0 / <double>smoothBins
    cdef double windowSum

    if smoothBins <= 1 or n <= 0:
        for idx in range(n):
            dstPtr[idx] = srcPtr[idx]
        return

    # sum directly on small windows to avoid cancellation
    nonEdgeEndIdx = n - rightRadius
    if nonEdgeEndIdx < leftRadius:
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

    for idx in range(leftRadius, nonEdgeEndIdx):
        windowSum = 0.0
        for offset in range(-leftRadius, rightRadius + 1):
            windowSum += srcPtr[idx + offset]
        dstPtr[idx] = windowSum * invWindowSize

    for idx in range(nonEdgeEndIdx, n):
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
    """Copy row ``rowIdx`` into ``rowOutPtr``, applying log2(x + 1) if requested."""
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
    """Copy row ``rowIdx`` into ``rowOutPtr``, applying log2(x + 1) if requested."""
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


def uniformFilter1dNearestC(valuesVec, int smoothBins):
    """Smooth a 1D float64 vector with a moving average, repeating array ends."""
    srcVec = checkContig1dF64C(valuesVec, "valuesVec", allowEmpty=True, requireFinite=True)
    checkPosIntC(smoothBins, "smoothBins")
    cdef Py_ssize_t n = srcVec.shape[0]
    if n == 0 or smoothBins <= 1:
        return srcVec.copy()
    dstVec = np.empty(n, dtype=np.float64)
    cdef const double[::1] srcView = srcVec
    cdef double[::1] dstView = dstVec
    with nogil:
        _uniformFilter1dNearestC(&srcView[0], &dstView[0], n, smoothBins)
    return dstVec


cdef void _windowBPToTileBracketC(
    int tileBins,
    int stepBP,
    Py_ssize_t numTiles,
    Py_ssize_t windowBP,
    int *lowOut,
    int *highOut,
    double *alphaOut,
) noexcept nogil:
    """Find odd tile widths ``kLow <= target <= kHigh`` and weight ``alpha``."""
    cdef double tileBP = <double>tileBins * <double>stepBP
    cdef double targetTiles
    cdef int maxOddTiles, kLow, kHigh

    # check for quick return
    if numTiles <= 1:
        lowOut[0] = 1
        highOut[0] = 1
        alphaOut[0] = 0.0
        return
    if tileBP < 1.0:
        tileBP = 1.0
    maxOddTiles = <int>(numTiles if (numTiles & 1) == 1 else numTiles - 1)
    targetTiles = <double>windowBP / tileBP
    if targetTiles <= 1.0:
        lowOut[0] = 1
        highOut[0] = 1
        alphaOut[0] = 0.0
        return
    if targetTiles >= <double>maxOddTiles:
        lowOut[0] = maxOddTiles
        highOut[0] = maxOddTiles
        alphaOut[0] = 0.0
        return

    # find kLow <= targetTiles <= kHigh
    kLow = 2 * (<int>floor(0.5 * (targetTiles - 1.0))) + 1
    if kLow < 1:
        kLow = 1
    kHigh = kLow + 2
    if kHigh > maxOddTiles:
        kHigh = maxOddTiles
    lowOut[0] = kLow
    highOut[0] = kHigh

    # compute weight alpha in [0, 1]
    if kHigh > kLow:
        alphaOut[0] = (targetTiles - <double>kLow) / <double>(kHigh - kLow)
        if alphaOut[0] < 0.0:
            alphaOut[0] = 0.0
        elif alphaOut[0] > 1.0:
            alphaOut[0] = 1.0
    else:
        alphaOut[0] = 0.0


cdef void _smoothTilesInterpC(
    const double *interpTilesPtr,
    double *outSmoothPtr,
    double *auxSmoothPtr,
    Py_ssize_t numTiles,
    int kLow,
    int kHigh,
    double alpha,
    MovMedianWork *movMedWork,
) noexcept nogil:
    """Smooth tile medians by interpolating odd widths ``kLow`` and ``kHigh``."""
    cdef Py_ssize_t tileIdx
    cdef double lowVal, highVal

    if kLow >= 3:
        movMedian1d(
            interpTilesPtr,
            NULL,
            <size_t>numTiles,
            <size_t>kLow,
            MOVMED_PADVALUE,
            outSmoothPtr,
            movMedWork,
        )
    else:
        for tileIdx in range(numTiles):
            outSmoothPtr[tileIdx] = interpTilesPtr[tileIdx]

    # update out <- low + alpha * (high - low)
    if alpha > 1.0e-12 and kHigh > kLow:
        movMedian1d(
            interpTilesPtr,
            NULL,
            <size_t>numTiles,
            <size_t>kHigh,
            MOVMED_PADVALUE,
            auxSmoothPtr,
            movMedWork,
        )
        for tileIdx in range(numTiles):
            lowVal = outSmoothPtr[tileIdx]
            highVal = auxSmoothPtr[tileIdx]
            outSmoothPtr[tileIdx] = lowVal + alpha * (highVal - lowVal)


cdef inline double _interpTileCenterC(
    const double *tilesPtr,
    Py_ssize_t numTiles,
    double invTileBins,
    Py_ssize_t locusIdx,
) noexcept nogil:
    """Linearly interpolate a tile baseline at ``locusIdx``."""
    cdef double tilePos, tileFrac
    cdef Py_ssize_t leftTileIdx

    if numTiles <= 1:
        return tilesPtr[0]
    tilePos = (<double>locusIdx) * invTileBins - 0.5
    if tilePos <= 0.0:
        return tilesPtr[0]
    if tilePos >= <double>(numTiles - 1):
        return tilesPtr[numTiles - 1]
    leftTileIdx = <Py_ssize_t>floor(tilePos)
    tileFrac = tilePos - <double>leftTileIdx
    return tilesPtr[leftTileIdx] + tileFrac * (tilesPtr[leftTileIdx + 1] - tilesPtr[leftTileIdx])


cdef void _fillFloorDeficitC(
    const double *tilesPtr,
    Py_ssize_t numTiles,
    double invTileBins,
    const unsigned char *validMaskPtr,
    Py_ssize_t evalStart,
    Py_ssize_t evalEnd,
    double effBaselineFloor,
    double *outDeficitPtr) noexcept nogil:
    r"""Pack per-locus baseline floor deficits max(0, floor - b_u) over valid loci

    This avoids redetrending and resmoothing the full row.
    """
    cdef Py_ssize_t validIdx = 0
    cdef Py_ssize_t locusIdx
    cdef double baseVal

    for locusIdx in range(evalStart, evalEnd):
        if validMaskPtr[locusIdx] != 0:
            baseVal = _interpTileCenterC(tilesPtr, numTiles, invTileBins, locusIdx)
            outDeficitPtr[validIdx] = effBaselineFloor - baseVal if baseVal < effBaselineFloor else 0.0
            validIdx += 1


cdef inline double _boxcarMeanAtC(
    const double *valsPtr,
    Py_ssize_t n,
    Py_ssize_t centerIdx,
    int leftRadius,
    int rightRadius,
    double invWidth,
) noexcept nogil:
    """Average values in a window around ``centerIdx``, repeating array ends."""
    cdef double acc = 0.0
    cdef int offset
    cdef Py_ssize_t nbrIdx

    for offset in range(-leftRadius, rightRadius + 1):
        nbrIdx = centerIdx + offset
        if nbrIdx < 0:
            nbrIdx = 0
        elif nbrIdx >= n:
            nbrIdx = n - 1
        acc += valsPtr[nbrIdx]
    return acc * invWidth


cdef int _tileMedianCenterRowC(
    double *rowPtr,
    const unsigned char *validMaskPtr,
    Py_ssize_t numLoci,
    Py_ssize_t interiorStart,
    Py_ssize_t interiorEnd,
    Py_ssize_t numEvalValid,
    int tileBins,
    Py_ssize_t numTiles,
    int minValidPerTile,
    int smoothTileLow,
    int smoothTileHigh,
    double smoothTileAlpha,
    double *tileBufPtr,
    double *tileValsPtr,
    unsigned char *tileValidPtr,
    double *interpTilesPtr,
    double *smoothTilesPtr,
    double *auxSmoothTilesPtr,
    MovMedianWork *movMedWork,
    double *scratchPtr,
    int applyBaselineFloor=0,
    double baselineFloor=0.0,
    double *fallbackBaselineOut=NULL,
    const unsigned char *tileMaskPtr=NULL,
) noexcept nogil:
    """Center a track by its tile-median baseline."""
    cdef Py_ssize_t tileIdx, tileStartIdx, tileEndIdx, locusIdx, validIdx, medCount
    cdef Py_ssize_t tileValidCount, numValidTiles = 0
    cdef Py_ssize_t firstValidTileIdx = -1, lastValidTileIdx = -1
    cdef Py_ssize_t prevValidTileIdx, tileSpan, stepIdx
    cdef double globalMedian, prevTileVal, currTileVal, invTileSpan
    cdef double invTileBins, baselineVal, binVal
    cdef const unsigned char *effTileMaskPtr = (
        tileMaskPtr if tileMaskPtr != NULL else validMaskPtr
    )

    # pass 1: compute tile medians on valid bins
    for tileIdx in range(numTiles):
        tileStartIdx = tileIdx * tileBins
        tileEndIdx = tileStartIdx + tileBins
        if tileEndIdx > numLoci:
            tileEndIdx = numLoci
        tileValidCount = 0
        for locusIdx in range(tileStartIdx, tileEndIdx):
            if effTileMaskPtr[locusIdx] != 0:
                tileBufPtr[tileValidCount] = rowPtr[locusIdx]
                tileValidCount += 1
        if tileValidCount >= minValidPerTile:
            tileValsPtr[tileIdx] = medianInPlace(tileBufPtr, <size_t>tileValidCount)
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
        medCount = 0
        for locusIdx in range(interiorStart, interiorEnd):
            if validMaskPtr[locusIdx] != 0:
                binVal = rowPtr[locusIdx]
                if effTileMaskPtr[locusIdx] != 0:
                    scratchPtr[medCount] = binVal
                    medCount += 1
                rowPtr[validIdx] = binVal
                validIdx += 1
        if medCount == 0:
            for validIdx in range(numEvalValid):
                scratchPtr[validIdx] = rowPtr[validIdx]
            medCount = numEvalValid
        globalMedian = medianInPlace(scratchPtr, <size_t>medCount)
        if fallbackBaselineOut != NULL:
            fallbackBaselineOut[0] = globalMedian
        baselineVal = globalMedian
        if applyBaselineFloor != 0 and baselineVal < baselineFloor:
            baselineVal = baselineFloor
        for validIdx in range(numEvalValid):
            rowPtr[validIdx] -= baselineVal
        return 0

    # pass 2: interpolate missing tiles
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

    _smoothTilesInterpC(
        interpTilesPtr,
        smoothTilesPtr,
        auxSmoothTilesPtr,
        numTiles,
        smoothTileLow,
        smoothTileHigh,
        smoothTileAlpha,
        movMedWork,
    )

    # pass 3: subtract baseline at valid loci into rowPtr(0:numEvalValid-1)
    invTileBins = 1.0 / <double>tileBins
    validIdx = 0
    for locusIdx in range(interiorStart, interiorEnd):
        if validMaskPtr[locusIdx] == 0:
            continue
        baselineVal = _interpTileCenterC(smoothTilesPtr, numTiles, invTileBins, locusIdx)
        if applyBaselineFloor != 0 and baselineVal < baselineFloor:
            baselineVal = baselineFloor
        rowPtr[validIdx] = rowPtr[locusIdx] - baselineVal
        validIdx += 1
    return 1


cdef void _summarizeRowLowerBulkC(
    const double *valsPtr,
    Py_ssize_t n,
    double *scratchPtr,
    double *medianOut,
    double *sLowOut,
    double *tieFracOut,
    const uint8_t *omitMaskPtr=NULL,
    Py_ssize_t *tieCountOut=NULL,
    Py_ssize_t *tieDenomOut=NULL,
) noexcept nogil:
    """Estimate the median, lower-tail scale, and median tie fraction of ``valsPtr``."""
    cdef double qProbsArr[2]
    cdef double qValsArr[2]
    cdef double q125Val, medVal, curVal
    cdef Py_ssize_t i, tieCount, nKeep = 0
    cdef bint useMask = omitMaskPtr != NULL

    if n <= 0:
        medianOut[0] = 0.0
        sLowOut[0] = 0.0
        tieFracOut[0] = 0.0
        if tieCountOut != NULL:
            tieCountOut[0] = 0
        if tieDenomOut != NULL:
            tieDenomOut[0] = 0
        return

    if useMask:
        for i in range(n):
            if omitMaskPtr[i] == 0:
                scratchPtr[nKeep] = valsPtr[i]
                nKeep += 1
        if nKeep < 32:
            useMask = False
    if not useMask:
        for i in range(n):
            scratchPtr[i] = valsPtr[i]
        nKeep = n

    qProbsArr[0] = 0.125
    qProbsArr[1] = 0.50
    quantilesSortedInPlace(scratchPtr, <size_t>nKeep, qProbsArr, 2, qValsArr)
    q125Val = qValsArr[0]
    medVal = qValsArr[1]
    medianOut[0] = medVal

    # estimate lower-tail scale from median - q125
    if nKeep >= 32 and medVal > q125Val:
        sLowOut[0] = (medVal - q125Val) / _NORM_PPF_875_C
    else:
        sLowOut[0] = 0.0

    tieCount = 0
    if useMask:
        for i in range(n):
            if omitMaskPtr[i] == 0:
                curVal = valsPtr[i]
                if fabs(curVal - medVal) <= 1.0e-12:
                    tieCount += 1
    else:
        for i in range(n):
            curVal = valsPtr[i]
            if fabs(curVal - medVal) <= 1.0e-12:
                tieCount += 1
    tieFracOut[0] = <double>tieCount / <double>nKeep
    if tieCountOut != NULL:
        tieCountOut[0] = tieCount
    if tieDenomOut != NULL:
        tieDenomOut[0] = nKeep


cdef double _computeSparseScaleC(
    double tieFrac,
    double posFrac,
    double soloTailZ,
    double soloTailAlpha,
    const int *posCountPtr,
    const int *soloRepPtr,
    const double *soloValPtr,
    Py_ssize_t subStart,
    Py_ssize_t subEnd,
    int activePos,
    Py_ssize_t minSoloCount,
    double *scratchPtr,
) noexcept nogil:
    """Estimate a sparse noise scale from single-replicate positive residuals."""
    cdef double zeroWeight = 2.0 * tieFrac
    cdef double qProb, qVal
    cdef Py_ssize_t subIdx, numSoloVals = 0

    if zeroWeight <= 0.0 or posFrac <= soloTailAlpha:
        return 0.0
    if zeroWeight > 1.0:
        zeroWeight = 1.0
    for subIdx in range(subStart, subEnd):
        if posCountPtr[subIdx] == 1 and soloRepPtr[subIdx] == activePos:
            scratchPtr[numSoloVals] = soloValPtr[subIdx]
            numSoloVals += 1
    if numSoloVals < minSoloCount:
        return 0.0
    # match single-replicate tail quantile to Gaussian tail scaled by min(1, 2 * tieFrac)
    qProb = 1.0 - (soloTailAlpha / posFrac)
    qVal = quantileInPlace(scratchPtr, <size_t>numSoloVals, qProb)
    return zeroWeight * (qVal / soloTailZ)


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
    cdef double boundedObsRate, logObsRate, logOneMinusObs, logProbSingle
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

    # run EM on histogram countHistPtr(0:numReplicates)
    for iterIdx in range(numIters):
        # e-step: compute weights and sum counts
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

        # m-step: update pi1, p0, p1 within bounds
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

    boundedObsRate = obsRate
    if boundedObsRate < 1.0e-6:
        boundedObsRate = 1.0e-6
    elif boundedObsRate > 1.0 - 1.0e-6:
        boundedObsRate = 1.0 - 1.0e-6
    logObsRate = log(boundedObsRate)
    logOneMinusObs = log(1.0 - boundedObsRate)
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
    """Compute the moving-average width in bins from ``scaleBP``."""
    cdef int smoothBins = 1
    cdef double rawSmoothBins

    if scaleBP >= 2600.0:
        rawSmoothBins = rint((scaleBP / 12.0) / <double>stepBP)
        # bound in double precision before int cast
        if rawSmoothBins < 1.0:
            smoothBins = 1
        elif rawSmoothBins > <double>_DEFAULT_MAX_SMOOTH_BINS_C:
            smoothBins = _DEFAULT_MAX_SMOOTH_BINS_C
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
    """Check inputs and compute track dimensions and smoothing width."""
    cdef int isFloat32
    signalMat, isFloat32 = checkTrackMat2dC(
        trackMat,
        "trackMat",
        minRows=3,
        allowEmptyCols=False,
    )
    cdef int numReplicates = <int>signalMat.shape[0]
    cdef Py_ssize_t numLoci = signalMat.shape[1]
    checkPosIntC(stepBP, "stepBP")
    checkPosFiniteF64C(scaleBP, "scaleBP")

    activeIdxArr = checkIndexVec1dC(activeIdxVec, "activeIdxVec", numReplicates, minLen=3)
    cdef int numActiveReps = <int>activeIdxArr.shape[0]
    cdef Py_ssize_t numValidLoci
    validMaskU8Vec, numValidLoci = checkValidMaskU8C(
        validMaskVec,
        numLoci,
        "validMaskVec",
        materializeIfNone=True,
    )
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
    Py_ssize_t baselineWindowBP,
    double soloTailZ,
    double soloTailAlpha,
    Py_ssize_t maxSubsample=_DEFAULT_BUDGET_SUBSAMPLE,
    int nSpatialBlocks=0,
    int returnSubsampled=0,
    Py_ssize_t interiorStart=0,
    Py_ssize_t interiorEnd=-1,
    probeWindowsBP=None,
    Py_ssize_t probeMaxSubsample=_DEFAULT_PROBE_MAX_SUBSAMPLE,
    int applyBaselineFloor=0,
    double baselineFloor=0.0,
    deadLocusMaskVec=None,
    int computeDeadLociIfMissing=0,
    int maskDeadLociInTiling=0,
    double logDivisorOverride=0.0,
    int returnSparseStats=0,
):
    r"""Collect per-replicate lower-bulk scales, optional spatial-block scales, and optional probe-window summaries in O(n) memory."""
    cdef int isFloat32, numReplicates, numActiveReps, smoothBins
    cdef Py_ssize_t numLoci, numValidLoci, evalStart, evalEnd, numEvalValid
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
    checkPosIntC(baselineWindowBP, "baselineWindowBP")
    checkPosFiniteF64C(soloTailZ, "soloTailZ")
    checkUnitIntervalF64C(soloTailAlpha, "soloTailAlpha", False, False)
    checkFiniteF64C(logDivisorOverride, "logDivisorOverride")
    if logDivisorOverride != 0.0 and logDivisorOverride < 1.0:
        raise ValueError("`logDivisorOverride` must be 0.0 (auto) or >= 1.0")
    if applyBaselineFloor != 0:
        if applyLog2p1 != 0:
            checkNonNegFiniteF64C(baselineFloor, "baselineFloor")
        else:
            checkFiniteF64C(baselineFloor, "baselineFloor")
    if maxSubsample < 1024:
        maxSubsample = 1024
    if probeMaxSubsample < 1024:
        probeMaxSubsample = 1024
    checkNonNegIntC(nSpatialBlocks, "nSpatialBlocks")
    if nSpatialBlocks == 1:
        raise ValueError("`nSpatialBlocks` must be 0 or >= 2")
    cdef int numBlocks = nSpatialBlocks

    probeWinList = []
    if probeWindowsBP is not None:
        seenProbes = set()
        for rawWin in probeWindowsBP:
            if isinstance(rawWin, bool):
                raise ValueError("`probeWindowsBP` entries must be positive integers")
            winVal = int(rawWin)
            checkPosIntC(winVal, "probeWindowsBP")
            if winVal not in seenProbes:
                seenProbes.add(winVal)
                probeWinList.append(winVal)
    cdef int numProbes = <int>len(probeWinList)

    evalStart = interiorStart
    evalEnd = numLoci if interiorEnd < 0 else interiorEnd
    if evalStart < 0 or evalEnd > numLoci or evalStart > evalEnd:
        raise ValueError("`interiorStart` and `interiorEnd` must satisfy 0 <= start <= end <= numLoci")

    deadLocusInU8Vec, _ = checkValidMaskU8C(
        deadLocusMaskVec,
        numLoci,
        "deadLocusMaskVec",
        materializeIfNone=False,
    )
    cdef unsigned char[::1] deadLocusInU8View = None
    if deadLocusInU8Vec is not None:
        deadLocusInU8View = deadLocusInU8Vec

    cdef unsigned char[::1] validMaskU8View = validMaskU8Vec
    cdef long long[::1] activeIdxView = activeIdxArr
    cdef const float[:, :] trackF32View = None
    cdef const double[:, :] trackF64View = None
    if isFloat32:
        trackF32View = signalMat
    else:
        trackF64View = signalMat

    if evalStart == 0 and evalEnd == numLoci:
        numEvalValid = numValidLoci
    elif evalEnd > evalStart:
        with nogil:
            numEvalValid = countNonZeroU8C(&validMaskU8View[evalStart], evalEnd - evalStart)
    else:
        numEvalValid = 0
    smoothBins = _resolveSmoothBinsC(scaleBP, stepBP, numEvalValid)

    cdef int activePos, repIdx, blockIdx, probeIdx, status = 0, hasVariation = 0, hasValidTiles = 0
    cdef Py_ssize_t locusIdx, validIdx, subIdx, probePos, tileIdx
    cdef Py_ssize_t numSubLoci, stride, probeStride, numProbeLoci, nextProbeValidIdx
    cdef Py_ssize_t probeSubStride = 1, numProbeSubLoci = 0
    cdef Py_ssize_t numCheckedVals, numZeroVals, numPosVals
    cdef double logDivisor = 1.0, invLogDivisor = 1.0, curVal = 0.0, firstVal = 0.0
    cdef double q10Val = 0.0
    cdef long long[::1] probeIdxView = None
    cdef double[::1] posValsBufView = None

    if applyLog2p1 and logDivisorOverride >= 1.0:
        logDivisor = logDivisorOverride
        invLogDivisor = 1.0 / logDivisor

    if numEvalValid < 16:
        if numValidLoci > 0:
            checkMaskedRowsFiniteC(
                signalMat,
                isFloat32,
                activeIdxArr,
                validMaskU8Vec,
                "trackMat",
            )
        outEmpty = {
            "smoothBins": int(smoothBins),
            "numValidLoci": int(numEvalValid),
            "baselineWindowBP": int(baselineWindowBP),
            "stride": 1,
            "logDivisor": float(logDivisor),
            "hasVariation": 0,
            "meanSmSubVec": np.empty(0, dtype=np.float64),
            "empCrossVarSubVec": np.empty(0, dtype=np.float64),
            "medsVec": np.zeros(numActiveReps, dtype=np.float64),
            "sLowVec": np.zeros(numActiveReps, dtype=np.float64),
            "sSparseVec": np.zeros(numActiveReps, dtype=np.float64),
            "tieFracVec": np.zeros(numActiveReps, dtype=np.float64),
            "deadLocusDilatedEvalValidMask": None,
        }
        if returnSparseStats != 0:
            outEmpty["tieCountVec"] = np.zeros(numActiveReps, dtype=np.int64)
            outEmpty["tieDenomVec"] = np.zeros(numActiveReps, dtype=np.int64)
            outEmpty["posCountVec"] = np.zeros(numActiveReps, dtype=np.int64)
            outEmpty["posDenomVec"] = np.zeros(numActiveReps, dtype=np.int64)
            outEmpty["soloValsByRep"] = tuple(
                np.empty(0, dtype=np.float64) for _ in range(numActiveReps)
            )
        if returnSubsampled != 0:
            outEmpty["smoothedSubMat"] = np.empty((numActiveReps, 0), dtype=np.float32)
        if numBlocks > 0:
            outEmpty["blockSubEdgesVec"] = np.zeros(numBlocks + 1, dtype=np.int64)
            outEmpty["blockSLowMat"] = np.zeros((numBlocks, numActiveReps), dtype=np.float64)
            outEmpty["blockSSparseMat"] = np.zeros((numBlocks, numActiveReps), dtype=np.float64)
            outEmpty["blockTieFracMat"] = np.zeros((numBlocks, numActiveReps), dtype=np.float64)
        if numProbes > 0:
            outEmpty["probeSummaries"] = {
                int(wVal): {
                    "baselineWindowBP": int(wVal),
                    "smoothBins": int(smoothBins),
                    "numValidLoci": int(numEvalValid),
                    "stride": 1,
                    "logDivisor": float(logDivisor),
                    "hasVariation": 0,
                    "meanSmSubVec": np.empty(0, dtype=np.float64),
                    "empCrossVarSubVec": np.empty(0, dtype=np.float64),
                    "medsVec": np.zeros(numActiveReps, dtype=np.float64),
                    "sLowVec": np.zeros(numActiveReps, dtype=np.float64),
                    "sSparseVec": np.zeros(numActiveReps, dtype=np.float64),
                    "tieFracVec": np.zeros(numActiveReps, dtype=np.float64),
                    "smoothedSubMat": np.empty((numActiveReps, 0), dtype=np.float32),
                }
                for wVal in probeWinList
            }
        return outEmpty

    # rescale sparse tracks by 10th-percentile positive value unless fixed
    if applyLog2p1 and logDivisorOverride == 0.0:
        probeStride = (<Py_ssize_t>numActiveReps * numEvalValid) // maxSubsample
        if probeStride < 1:
            probeStride = 1
        numProbeLoci = (numEvalValid + probeStride - 1) // probeStride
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
            for locusIdx in range(evalStart, evalEnd):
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
                q10Val = quantileInPlace(&posValsBufView[0], <size_t>numPosVals, 0.10)
                if q10Val > 2.0:
                    logDivisor = q10Val
                    invLogDivisor = 1.0 / logDivisor
        if status != 0:
            raise ValueError("`trackMat` contains non-finite values on valid loci")

    stride = numEvalValid // maxSubsample
    if stride < 1:
        stride = 1
    numSubLoci = (numEvalValid + stride - 1) // stride

    cdef double effBaselineFloor = 0.0
    if applyBaselineFloor != 0:
        if applyLog2p1 != 0:
            effBaselineFloor = log2((baselineFloor if baselineFloor > 0.0 else 0.0) * invLogDivisor + 1.0)
        else:
            effBaselineFloor = baselineFloor

    cdef long long[::1] subLocusIdxView = None
    cdef Py_ssize_t nextSubValidIdx
    if returnSubsampled != 0 and applyBaselineFloor != 0 and smoothBins <= 1:
        subLocusIdxVec = np.empty(numSubLoci, dtype=np.int64)
        subLocusIdxView = subLocusIdxVec
        with nogil:
            validIdx = 0
            nextSubValidIdx = 0
            subIdx = 0
            for locusIdx in range(evalStart, evalEnd):
                if validMaskU8View[locusIdx] != 0:
                    if validIdx == nextSubValidIdx:
                        subLocusIdxView[subIdx] = locusIdx
                        subIdx += 1
                        nextSubValidIdx += stride
                    validIdx += 1

    cdef int tileBins = _DEFAULT_TILE_BP_C // stepBP if stepBP <= _DEFAULT_TILE_BP_C else 1
    cdef Py_ssize_t numTiles = (numLoci + tileBins - 1) // tileBins
    cdef int halfTileBins = (tileBins + 1) >> 1
    cdef int minValidPerTile = 16 if halfTileBins >= 16 else halfTileBins
    # compute block width kLow + alpha * (kHigh - kLow)
    cdef int smoothTileLow = 1, smoothTileHigh = 1, maxTileWindow = 1
    cdef double smoothTileAlpha = 0.0, smoothEffTiles = 1.0
    _windowBPToTileBracketC(
        tileBins, stepBP, numTiles, baselineWindowBP,
        &smoothTileLow, &smoothTileHigh, &smoothTileAlpha,
    )
    smoothEffTiles = <double>smoothTileLow + smoothTileAlpha * <double>(smoothTileHigh - smoothTileLow)
    maxTileWindow = smoothTileHigh if (smoothTileAlpha > 1.0e-12 and smoothTileHigh > smoothTileLow) else smoothTileLow
    cdef int probeKLow = 1, probeKHigh = 1, probeNeededWin = 1
    cdef double probeAlpha = 0.0, probeEffTiles = 1.0

    cdef int[::1] probeTileLowView = None
    cdef int[::1] probeTileHighView = None
    cdef double[::1] probeTileAlphaView = None
    cdef double[::1] probeEffTilesView = None
    cdef long long[::1] probeLocusIdxView = None
    cdef long long[::1] probeValidPosView = None
    cdef float[:, :, ::1] probeSubView = None
    cdef double[:, ::1] probeMeanSubView = None
    cdef double[:, ::1] probeCrossVarSubView = None
    cdef double[:, ::1] probeMedsView = None
    cdef double[:, ::1] probeSLowView = None
    cdef double[:, ::1] probeSSparseView = None
    cdef double[:, ::1] probeTieFracView = None
    cdef double[:, ::1] probePosFracView = None
    cdef int[:, ::1] probePosCountSubView = None
    cdef int[:, ::1] probeSoloRepSubView = None
    cdef double[:, ::1] probeSoloValSubView = None
    cdef double[::1] probeSmoothTilesView = None
    cdef double[::1] probeDeltaTilesView = None
    cdef double[::1] probeRowTmpView = None
    if numProbes > 0:
        probeTileLowVec = np.empty(numProbes, dtype=np.int32)
        probeTileHighVec = np.empty(numProbes, dtype=np.int32)
        probeTileAlphaVec = np.empty(numProbes, dtype=np.float64)
        probeEffTilesVec = np.empty(numProbes, dtype=np.float64)
        probeTileLowView = probeTileLowVec
        probeTileHighView = probeTileHighVec
        probeTileAlphaView = probeTileAlphaVec
        probeEffTilesView = probeEffTilesVec
        # compute probe widths and maximum workspace size
        for probeIdx in range(numProbes):
            _windowBPToTileBracketC(
                tileBins, stepBP, numTiles, <Py_ssize_t>probeWinList[probeIdx],
                &probeKLow, &probeKHigh, &probeAlpha,
            )
            probeTileLowView[probeIdx] = probeKLow
            probeTileHighView[probeIdx] = probeKHigh
            probeTileAlphaView[probeIdx] = probeAlpha
            probeEffTilesView[probeIdx] = <double>probeKLow + probeAlpha * <double>(probeKHigh - probeKLow)
            probeNeededWin = probeKHigh if (probeAlpha > 1.0e-12 and probeKHigh > probeKLow) else probeKLow
            if probeNeededWin > maxTileWindow:
                maxTileWindow = probeNeededWin
        probeSubStride = numEvalValid // probeMaxSubsample
        if probeSubStride < 1:
            probeSubStride = 1
        numProbeSubLoci = (numEvalValid + probeSubStride - 1) // probeSubStride
        probeLocusIdxVec = np.empty(numProbeSubLoci, dtype=np.int64)
        probeValidPosVec = np.empty(numProbeSubLoci, dtype=np.int64)
        probeSubArr = np.empty((numProbes, numActiveReps, numProbeSubLoci), dtype=np.float32)
        probeMeanSubMat = np.zeros((numProbes, numProbeSubLoci), dtype=np.float64)
        probeCrossVarSubMat = np.zeros((numProbes, numProbeSubLoci), dtype=np.float64)
        probeMedsMat = np.zeros((numProbes, numActiveReps), dtype=np.float64)
        probeSLowMat = np.zeros((numProbes, numActiveReps), dtype=np.float64)
        probeSSparseMat = np.zeros((numProbes, numActiveReps), dtype=np.float64)
        probeTieFracMat = np.zeros((numProbes, numActiveReps), dtype=np.float64)
        probePosFracMat = np.zeros((numProbes, numActiveReps), dtype=np.float64)
        probePosCountSubMat = np.zeros((numProbes, numProbeSubLoci), dtype=np.int32)
        probeSoloRepSubMat = np.full((numProbes, numProbeSubLoci), -1, dtype=np.int32)
        probeSoloValSubMat = np.zeros((numProbes, numProbeSubLoci), dtype=np.float64)
        probeSmoothTilesVec = np.empty(numTiles, dtype=np.float64)
        probeDeltaTilesVec = np.empty(numTiles, dtype=np.float64)
        probeRowTmpVec = np.empty(numProbeSubLoci, dtype=np.float64)

        probeLocusIdxView = probeLocusIdxVec
        probeValidPosView = probeValidPosVec
        probeSubView = probeSubArr
        probeMeanSubView = probeMeanSubMat
        probeCrossVarSubView = probeCrossVarSubMat
        probeMedsView = probeMedsMat
        probeSLowView = probeSLowMat
        probeSSparseView = probeSSparseMat
        probeTieFracView = probeTieFracMat
        probePosFracView = probePosFracMat
        probePosCountSubView = probePosCountSubMat
        probeSoloRepSubView = probeSoloRepSubMat
        probeSoloValSubView = probeSoloValSubMat
        probeSmoothTilesView = probeSmoothTilesVec
        probeDeltaTilesView = probeDeltaTilesVec
        probeRowTmpView = probeRowTmpVec

        # map sampled valid indices for probe windows
        with nogil:
            validIdx = 0
            nextProbeValidIdx = 0
            probePos = 0
            for locusIdx in range(evalStart, evalEnd):
                if validMaskU8View[locusIdx] != 0:
                    if validIdx == nextProbeValidIdx:
                        probeLocusIdxView[probePos] = locusIdx
                        probeValidPosView[probePos] = validIdx
                        probePos += 1
                        nextProbeValidIdx += probeSubStride
                    validIdx += 1

    rowVec = np.empty(numLoci, dtype=np.float64)
    scratchVec = np.empty(numEvalValid, dtype=np.float64)
    tileBufVec = np.empty(tileBins, dtype=np.float64)
    tileValsVec = np.empty(numTiles, dtype=np.float64)
    tileValidVec = np.empty(numTiles, dtype=np.uint8)
    interpTilesVec = np.empty(numTiles, dtype=np.float64)
    smoothTilesVec = np.empty(numTiles, dtype=np.float64)
    auxSmoothTilesVec = np.empty(numTiles, dtype=np.float64)

    meanSmSubVec = np.zeros(numSubLoci, dtype=np.float64)
    empCrossVarSubVec = np.zeros(numSubLoci, dtype=np.float64)
    medsVec = np.zeros(numActiveReps, dtype=np.float64)
    sLowVec = np.zeros(numActiveReps, dtype=np.float64)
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

    cdef long long[::1] tieCountView = None
    cdef long long[::1] tieDenomView = None
    cdef long long[::1] posCountView = None
    cdef long long[::1] posDenomView = None
    if returnSparseStats != 0:
        tieCountVec = np.zeros(numActiveReps, dtype=np.int64)
        tieDenomVec = np.zeros(numActiveReps, dtype=np.int64)
        posCountVec = np.zeros(numActiveReps, dtype=np.int64)
        posDenomVec = np.zeros(numActiveReps, dtype=np.int64)
        tieCountView = tieCountVec
        tieDenomView = tieDenomVec
        posCountView = posCountVec
        posDenomView = posDenomVec
    else:
        tieCountVec = None
        tieDenomVec = None
        posCountVec = None
        posDenomVec = None

    cdef long long[::1] blockSubEdgesView = None
    cdef double[:, ::1] blockSLowView = None
    cdef double[:, ::1] blockSSparseView = None
    cdef double[:, ::1] blockTieFracView = None
    cdef double[:, ::1] blockPosFracView = None
    if numBlocks > 0:
        blockSubEdgesVec = np.zeros(numBlocks + 1, dtype=np.int64)
        blockSLowMat = np.zeros((numBlocks, numActiveReps), dtype=np.float64)
        blockSSparseMat = np.zeros((numBlocks, numActiveReps), dtype=np.float64)
        blockTieFracMat = np.zeros((numBlocks, numActiveReps), dtype=np.float64)
        blockPosFracMat = np.zeros((numBlocks, numActiveReps), dtype=np.float64)
        blockSubEdgesView = blockSubEdgesVec
        blockSLowView = blockSLowMat
        blockSSparseView = blockSSparseMat
        blockTieFracView = blockTieFracMat
        blockPosFracView = blockPosFracMat
        for blockIdx in range(numBlocks + 1):
            blockSubEdgesView[blockIdx] = (
                (<Py_ssize_t>blockIdx * numEvalValid // numBlocks) + stride - 1
            ) // stride
            if blockSubEdgesView[blockIdx] > numSubLoci:
                blockSubEdgesView[blockIdx] = numSubLoci
    else:
        blockSubEdgesVec = None
        blockSLowMat = None
        blockSSparseMat = None
        blockTieFracMat = None

    cdef double[::1] rowView = rowVec
    cdef double[::1] scratchView = scratchVec
    cdef double[::1] tileBufView = tileBufVec
    cdef double[::1] tileValsView = tileValsVec
    cdef unsigned char[::1] tileValidView = tileValidVec
    cdef double[::1] interpTilesView = interpTilesVec
    cdef double[::1] smoothTilesView = smoothTilesVec
    cdef double[::1] auxSmoothTilesView = auxSmoothTilesVec
    cdef double[::1] meanSmSubView = meanSmSubVec
    cdef double[::1] empCrossVarSubView = empCrossVarSubVec
    cdef double[::1] medsView = medsVec
    cdef double[::1] sLowView = sLowVec
    cdef double[::1] sSparseView = sSparseVec
    cdef double[::1] tieFracView = tieFracVec
    cdef double[::1] posFracView = posFracVec
    cdef int[::1] posCountSubView = posCountSubVec
    cdef int[::1] soloRepSubView = soloRepSubVec
    cdef double[::1] soloValSubView = soloValSubVec

    cdef double medianVal, sLowVal, tieFracVal
    cdef double bMedianVal, bSLowVal, bTieFracVal
    cdef double pMedianVal, pSLowVal, pTieFracVal
    cdef double invSampleCount, invActiveDof, welfordDelta, crossVarVal, deltaVal
    cdef double invTileBins = 1.0 / <double>tileBins
    cdef double fallbackBaseline = 0.0, baseVal = 0.0, shiftVal = 0.0
    cdef int smoothLeftRadius = smoothBins >> 1
    cdef int smoothRightRadius = smoothBins - 1 - smoothLeftRadius
    cdef double invSmoothBins = 1.0 / <double>smoothBins if smoothBins > 1 else 1.0
    cdef Py_ssize_t repPosCount, pRepPosCount, repDenom, bDenom, pDenom
    cdef Py_ssize_t tieCountVal = 0, tieDenomVal = 0, repSoloCount = 0, writeIdx = 0
    cdef Py_ssize_t bStart, bEnd, bLen, bSubStart, bSubEnd, bSubLen, bPosCount
    cdef int64_t nDeadLoci = 0
    cdef int prepStatus = 0, effectiveMaskTiling = 0, repPos = -1
    cdef DeadLociWork *dlWork = NULL
    cdef long long[::1] evalValidIdxView = None
    cdef uint8_t[::1] deadLocusEvalValidView = None
    cdef uint8_t[::1] deadLocusDilView = None
    cdef uint8_t[::1] dlUYRowView = None
    cdef uint8_t[::1] dlAuxRowView = None
    cdef unsigned char[::1] tileMaskU8View = None
    cdef uint8_t[::1] probeOmitView = None
    cdef const unsigned char *tileMaskPtr = NULL
    cdef const uint8_t *omitFullPtr = NULL
    cdef const uint8_t *probeOmitPtr = NULL
    cdef MovMedianWork *movMedWork = movMedianAlloc(<size_t>maxTileWindow)
    if movMedWork == NULL:
        raise MemoryError("Failed to allocate moving-median workspace")

    deadLocusDilU8Vec = None
    try:
        # pass 0: collect or detect dead-locus mask over valid loci
        if deadLocusInU8Vec is not None:
            deadLocusEvalValidU8Vec = np.zeros(numEvalValid, dtype=np.uint8)
            deadLocusEvalValidView = deadLocusEvalValidU8Vec
            with nogil:
                validIdx = 0
                for locusIdx in range(evalStart, evalEnd):
                    if validMaskU8View[locusIdx] != 0:
                        if deadLocusInU8View[locusIdx] != 0:
                            deadLocusEvalValidView[validIdx] = 1
                            nDeadLoci += 1
                        validIdx += 1
        elif computeDeadLociIfMissing != 0 and numActiveReps >= 2 and numEvalValid >= 256:
            evalValidIdxVec = np.empty(numEvalValid, dtype=np.int64)
            deadLocusEvalValidU8Vec = np.zeros(numEvalValid, dtype=np.uint8)
            dlUYRowVec = np.empty(numEvalValid, dtype=np.uint8)
            dlAuxRowVec = np.empty(numEvalValid, dtype=np.uint8)
            evalValidIdxView = evalValidIdxVec
            deadLocusEvalValidView = deadLocusEvalValidU8Vec
            dlUYRowView = dlUYRowVec
            dlAuxRowView = dlAuxRowVec
            with nogil:
                validIdx = 0
                for locusIdx in range(evalStart, evalEnd):
                    if validMaskU8View[locusIdx] != 0:
                        evalValidIdxView[validIdx] = locusIdx
                        validIdx += 1
                dlWork = deadLociAlloc(
                    <const int64_t *>&evalValidIdxView[0],
                    <int64_t>numEvalValid,
                    numActiveReps,
                    stepBP,
                    1,
                )
            if dlWork == NULL:
                raise MemoryError("Failed to allocate dead-locus workspace")
            try:
                with nogil:
                    for activePos in range(numActiveReps):
                        repIdx = <int>activeIdxView[activePos]
                        if isFloat32:
                            status = _loadRowF32C(trackF32View, &validMaskU8View[0], repIdx, applyLog2p1, invLogDivisor, &rowView[0])
                        else:
                            status = _loadRowF64C(trackF64View, &validMaskU8View[0], repIdx, applyLog2p1, invLogDivisor, &rowView[0])
                        if status != 0:
                            break
                        for validIdx in range(numEvalValid):
                            dlUYRowView[validIdx] = 1 if fabs(rowView[<Py_ssize_t>evalValidIdxView[validIdx]]) <= 1.0e-8 else 0
                        _tileMedianCenterRowC(
                            &rowView[0], &validMaskU8View[0], numLoci, evalStart, evalEnd, numEvalValid,
                            tileBins, numTiles, minValidPerTile, smoothTileLow, smoothTileHigh, smoothTileAlpha,
                            &tileBufView[0], &tileValsView[0], &tileValidView[0],
                            &interpTilesView[0], &smoothTilesView[0], &auxSmoothTilesView[0],
                            movMedWork, &scratchView[0],
                            0, 0.0, NULL, NULL,
                        )
                        for validIdx in range(numEvalValid):
                            dlAuxRowView[validIdx] = 1 if fabs(rowView[validIdx]) <= 1.0e-8 else 0
                        deadLociPass1Row(dlWork, &dlUYRowView[0], &dlAuxRowView[0])
                    if status == 0:
                        prepStatus = deadLociPreparePass2(dlWork)
                        if prepStatus > 0:
                            for activePos in range(numActiveReps):
                                repIdx = <int>activeIdxView[activePos]
                                if isFloat32:
                                    status = _loadRowF32C(trackF32View, &validMaskU8View[0], repIdx, applyLog2p1, invLogDivisor, &rowView[0])
                                else:
                                    status = _loadRowF64C(trackF64View, &validMaskU8View[0], repIdx, applyLog2p1, invLogDivisor, &rowView[0])
                                if status != 0:
                                    break
                                for validIdx in range(numEvalValid):
                                    dlUYRowView[validIdx] = 1 if fabs(rowView[<Py_ssize_t>evalValidIdxView[validIdx]]) <= 1.0e-8 else 0
                                _tileMedianCenterRowC(
                                    &rowView[0], &validMaskU8View[0], numLoci, evalStart, evalEnd, numEvalValid,
                                    tileBins, numTiles, minValidPerTile, smoothTileLow, smoothTileHigh, smoothTileAlpha,
                                    &tileBufView[0], &tileValsView[0], &tileValidView[0],
                                    &interpTilesView[0], &smoothTilesView[0], &auxSmoothTilesView[0],
                                    movMedWork, &scratchView[0],
                                    0, 0.0, NULL, NULL,
                                )
                                for validIdx in range(numEvalValid):
                                    dlAuxRowView[validIdx] = 1 if rowView[validIdx] < -1.0e-8 else 0
                                deadLociPass2Row(dlWork, activePos, &dlUYRowView[0], &dlAuxRowView[0])
                            if status == 0:
                                nDeadLoci = deadLociFinalize(dlWork, &deadLocusEvalValidView[0])
            finally:
                deadLociFree(dlWork)
                dlWork = NULL
            if status != 0:
                raise ValueError("`trackMat` contains non-finite values on valid loci")
            if prepStatus < 0:
                raise MemoryError("Failed to allocate dead-locus pass-2 work arrays")

        if nDeadLoci > 0:
            deadLocusDilU8Vec = np.empty(numEvalValid, dtype=np.uint8)
            deadLocusDilView = deadLocusDilU8Vec
            with nogil:
                dilateBoolMask(
                    &deadLocusEvalValidView[0],
                    &deadLocusDilView[0],
                    <int64_t>numEvalValid,
                    smoothLeftRadius,
                    smoothRightRadius,
                )
            omitFullPtr = &deadLocusDilView[0]
            if numProbes > 0:
                probeOmitU8Vec = np.empty(numProbeSubLoci, dtype=np.uint8)
                probeOmitView = probeOmitU8Vec
                with nogil:
                    for probePos in range(numProbeSubLoci):
                        probeOmitView[probePos] = deadLocusDilView[<Py_ssize_t>probeValidPosView[probePos]]
                probeOmitPtr = &probeOmitView[0]
            effectiveMaskTiling = 1 if (maskDeadLociInTiling != 0 or logDivisor != 1.0) else 0
            if effectiveMaskTiling != 0:
                tileMaskU8Vec = np.array(validMaskU8Vec, dtype=np.uint8, copy=True)
                tileMaskU8View = tileMaskU8Vec
                with nogil:
                    validIdx = 0
                    for locusIdx in range(evalStart, evalEnd):
                        if validMaskU8View[locusIdx] != 0:
                            if deadLocusEvalValidView[validIdx] != 0:
                                tileMaskU8View[locusIdx] = 0
                            validIdx += 1
                tileMaskPtr = &tileMaskU8View[0]

        # pass 1: compute replicate medians, scales, and sampled moments
        with nogil:
            for activePos in range(numActiveReps):
                repIdx = <int>activeIdxView[activePos]
                if isFloat32:
                    status = _loadRowF32C(trackF32View, &validMaskU8View[0], repIdx, applyLog2p1, invLogDivisor, &rowView[0])
                else:
                    status = _loadRowF64C(trackF64View, &validMaskU8View[0], repIdx, applyLog2p1, invLogDivisor, &rowView[0])
                if status != 0:
                    break

                fallbackBaseline = 0.0
                hasValidTiles = _tileMedianCenterRowC(
                    &rowView[0], &validMaskU8View[0], numLoci, evalStart, evalEnd, numEvalValid,
                    tileBins, numTiles, minValidPerTile, smoothTileLow, smoothTileHigh, smoothTileAlpha,
                    &tileBufView[0], &tileValsView[0], &tileValidView[0],
                    &interpTilesView[0], &smoothTilesView[0], &auxSmoothTilesView[0],
                    movMedWork, &scratchView[0],
                    0, 0.0, &fallbackBaseline, tileMaskPtr,
                )

                if smoothBins > 1:
                    _uniformFilter1dNearestC(&rowView[0], &scratchView[0], numEvalValid, smoothBins)
                    for validIdx in range(numEvalValid):
                        rowView[validIdx] = scratchView[validIdx]

                # check variation across all valid loci
                if hasVariation == 0:
                    firstVal = rowView[0]
                    for validIdx in range(1, numEvalValid):
                        if fabs(rowView[validIdx] - firstVal) > 1.0e-12:
                            hasVariation = 1
                            break

                # store floor differences in scratchView for moving-average shifts
                if returnSubsampled != 0 and applyBaselineFloor != 0 and hasValidTiles != 0 and smoothBins > 1:
                    _fillFloorDeficitC(
                        &smoothTilesView[0], numTiles, invTileBins, &validMaskU8View[0],
                        evalStart, evalEnd, effBaselineFloor, &scratchView[0],
                    )

                # update sampled mean and variance via Welford recurrence
                invSampleCount = 1.0 / <double>(activePos + 1)
                subIdx = 0
                validIdx = 0
                while validIdx < numEvalValid:
                    curVal = rowView[validIdx]
                    if returnSubsampled != 0:
                        if applyBaselineFloor != 0:
                            if hasValidTiles == 0:
                                shiftVal = effBaselineFloor - fallbackBaseline if fallbackBaseline < effBaselineFloor else 0.0
                            elif smoothBins > 1:
                                shiftVal = _boxcarMeanAtC(
                                    &scratchView[0], numEvalValid, validIdx,
                                    smoothLeftRadius, smoothRightRadius, invSmoothBins,
                                )
                            else:
                                baseVal = _interpTileCenterC(
                                    &smoothTilesView[0],
                                    numTiles,
                                    invTileBins,
                                    <Py_ssize_t>subLocusIdxView[subIdx],
                                )
                                shiftVal = effBaselineFloor - baseVal if baseVal < effBaselineFloor else 0.0
                            smoothedSubView[activePos, subIdx] = <float>(curVal - shiftVal)
                        else:
                            smoothedSubView[activePos, subIdx] = <float>curVal
                    welfordDelta = curVal - meanSmSubView[subIdx]
                    meanSmSubView[subIdx] += welfordDelta * invSampleCount
                    empCrossVarSubView[subIdx] += welfordDelta * (curVal - meanSmSubView[subIdx])
                    subIdx += 1
                    validIdx += stride

                _summarizeRowLowerBulkC(
                    &rowView[0], numEvalValid, &scratchView[0],
                    &medianVal, &sLowVal, &tieFracVal, omitFullPtr,
                    &tieCountVal, &tieDenomVal,
                )
                medsView[activePos] = medianVal
                sLowView[activePos] = sLowVal
                tieFracView[activePos] = tieFracVal
                if returnSparseStats != 0:
                    tieCountView[activePos] = tieCountVal
                    tieDenomView[activePos] = tieDenomVal

                # record single-replicate positive residuals for sparse scale
                repPosCount = 0
                repDenom = 0
                subIdx = 0
                validIdx = 0
                while validIdx < numEvalValid:
                    if omitFullPtr == NULL or omitFullPtr[validIdx] == 0:
                        repDenom += 1
                        curVal = rowView[validIdx]
                        if curVal > medianVal + 1.0e-12:
                            repPosCount += 1
                            if posCountSubView[subIdx] == 0:
                                soloRepSubView[subIdx] = activePos
                                soloValSubView[subIdx] = curVal - medianVal
                            posCountSubView[subIdx] += 1
                    subIdx += 1
                    validIdx += stride
                posFracView[activePos] = (
                    <double>repPosCount / <double>repDenom if repDenom > 0 else 0.0
                )
                if returnSparseStats != 0:
                    posCountView[activePos] = repPosCount
                    posDenomView[activePos] = repDenom

                # compute spatial-block scales from centered rowView
                if numBlocks > 0:
                    for blockIdx in range(numBlocks):
                        bStart = (<Py_ssize_t>blockIdx * numEvalValid) // numBlocks
                        bEnd = (<Py_ssize_t>(blockIdx + 1) * numEvalValid) // numBlocks
                        bLen = bEnd - bStart
                        if bLen < 64:
                            blockSLowView[blockIdx, activePos] = 0.0
                            blockTieFracView[blockIdx, activePos] = 0.0
                            blockPosFracView[blockIdx, activePos] = 0.0
                            continue
                        _summarizeRowLowerBulkC(
                            &rowView[bStart], bLen, &scratchView[0],
                            &bMedianVal, &bSLowVal, &bTieFracVal,
                            omitFullPtr + bStart if omitFullPtr != NULL else NULL,
                        )
                        blockSLowView[blockIdx, activePos] = bSLowVal
                        blockTieFracView[blockIdx, activePos] = bTieFracVal

                        bSubStart = blockSubEdgesView[blockIdx]
                        bSubEnd = blockSubEdgesView[blockIdx + 1]
                        bSubLen = bSubEnd - bSubStart
                        if bSubLen > 0:
                            bPosCount = 0
                            bDenom = 0
                            for subIdx in range(bSubStart, bSubEnd):
                                validIdx = subIdx * stride
                                if omitFullPtr == NULL or omitFullPtr[validIdx] == 0:
                                    bDenom += 1
                                    if rowView[validIdx] > medianVal + 1.0e-12:
                                        bPosCount += 1
                            blockPosFracView[blockIdx, activePos] = (
                                <double>bPosCount / <double>bDenom if bDenom > 0 else 0.0
                            )
                        else:
                            blockPosFracView[blockIdx, activePos] = 0.0

                # shift centered track by b_0 - b_w for each probe window
                if numProbes > 0:
                    for probeIdx in range(numProbes):
                        probeKLow = probeTileLowView[probeIdx]
                        probeKHigh = probeTileHighView[probeIdx]
                        probeAlpha = probeTileAlphaView[probeIdx]
                        probeEffTiles = probeEffTilesView[probeIdx]
                        if hasValidTiles == 0 or fabs(probeEffTiles - smoothEffTiles) <= 1.0e-12:
                            if applyBaselineFloor != 0 and hasValidTiles != 0 and smoothBins > 1:
                                _fillFloorDeficitC(
                                    &smoothTilesView[0], numTiles, invTileBins, &validMaskU8View[0],
                                    evalStart, evalEnd, effBaselineFloor, &scratchView[0],
                                )
                            for probePos in range(numProbeSubLoci):
                                curVal = rowView[<Py_ssize_t>probeValidPosView[probePos]]
                                probeRowTmpView[probePos] = curVal
                                if applyBaselineFloor != 0:
                                    if hasValidTiles == 0:
                                        shiftVal = effBaselineFloor - fallbackBaseline if fallbackBaseline < effBaselineFloor else 0.0
                                    elif smoothBins > 1:
                                        shiftVal = _boxcarMeanAtC(
                                            &scratchView[0], numEvalValid, <Py_ssize_t>probeValidPosView[probePos],
                                            smoothLeftRadius, smoothRightRadius, invSmoothBins,
                                        )
                                    else:
                                        baseVal = _interpTileCenterC(
                                            &smoothTilesView[0],
                                            numTiles,
                                            invTileBins,
                                            <Py_ssize_t>probeLocusIdxView[probePos],
                                        )
                                        shiftVal = effBaselineFloor - baseVal if baseVal < effBaselineFloor else 0.0
                                    probeSubView[probeIdx, activePos, probePos] = <float>(curVal - shiftVal)
                                else:
                                    probeSubView[probeIdx, activePos, probePos] = <float>curVal
                                welfordDelta = curVal - probeMeanSubView[probeIdx, probePos]
                                probeMeanSubView[probeIdx, probePos] += welfordDelta * invSampleCount
                                probeCrossVarSubView[probeIdx, probePos] += (
                                    welfordDelta * (curVal - probeMeanSubView[probeIdx, probePos])
                                )
                        else:
                            # compute probe baseline b_w and delta = b_0 - b_w
                            _smoothTilesInterpC(
                                &interpTilesView[0],
                                &probeSmoothTilesView[0],
                                &auxSmoothTilesView[0],
                                numTiles,
                                probeKLow,
                                probeKHigh,
                                probeAlpha,
                                movMedWork,
                            )
                            for tileIdx in range(numTiles):
                                probeDeltaTilesView[tileIdx] = smoothTilesView[tileIdx] - probeSmoothTilesView[tileIdx]
                            if applyBaselineFloor != 0 and smoothBins > 1:
                                _fillFloorDeficitC(
                                    &probeSmoothTilesView[0], numTiles, invTileBins, &validMaskU8View[0],
                                    evalStart, evalEnd, effBaselineFloor, &scratchView[0],
                                )
                            for probePos in range(numProbeSubLoci):
                                deltaVal = _interpTileCenterC(
                                    &probeDeltaTilesView[0],
                                    numTiles,
                                    invTileBins,
                                    <Py_ssize_t>probeLocusIdxView[probePos],
                                )
                                curVal = rowView[<Py_ssize_t>probeValidPosView[probePos]] + deltaVal
                                probeRowTmpView[probePos] = curVal
                                if applyBaselineFloor != 0:
                                    if smoothBins > 1:
                                        shiftVal = _boxcarMeanAtC(
                                            &scratchView[0], numEvalValid, <Py_ssize_t>probeValidPosView[probePos],
                                            smoothLeftRadius, smoothRightRadius, invSmoothBins,
                                        )
                                    else:
                                        baseVal = _interpTileCenterC(
                                            &probeSmoothTilesView[0],
                                            numTiles,
                                            invTileBins,
                                            <Py_ssize_t>probeLocusIdxView[probePos],
                                        )
                                        shiftVal = effBaselineFloor - baseVal if baseVal < effBaselineFloor else 0.0
                                    probeSubView[probeIdx, activePos, probePos] = <float>(curVal - shiftVal)
                                else:
                                    probeSubView[probeIdx, activePos, probePos] = <float>curVal
                                welfordDelta = curVal - probeMeanSubView[probeIdx, probePos]
                                probeMeanSubView[probeIdx, probePos] += welfordDelta * invSampleCount
                                probeCrossVarSubView[probeIdx, probePos] += (
                                    welfordDelta * (curVal - probeMeanSubView[probeIdx, probePos])
                                )

                        _summarizeRowLowerBulkC(
                            &probeRowTmpView[0], numProbeSubLoci, &scratchView[0],
                            &pMedianVal, &pSLowVal, &pTieFracVal, probeOmitPtr,
                        )
                        probeMedsView[probeIdx, activePos] = pMedianVal
                        probeSLowView[probeIdx, activePos] = pSLowVal
                        probeTieFracView[probeIdx, activePos] = pTieFracVal

                        pRepPosCount = 0
                        pDenom = 0
                        for probePos in range(numProbeSubLoci):
                            if probeOmitPtr == NULL or probeOmitPtr[probePos] == 0:
                                pDenom += 1
                                curVal = probeRowTmpView[probePos]
                                if curVal > pMedianVal + 1.0e-12:
                                    pRepPosCount += 1
                                    if probePosCountSubView[probeIdx, probePos] == 0:
                                        probeSoloRepSubView[probeIdx, probePos] = activePos
                                        probeSoloValSubView[probeIdx, probePos] = curVal - pMedianVal
                                    probePosCountSubView[probeIdx, probePos] += 1
                        probePosFracView[probeIdx, activePos] = (
                            <double>pRepPosCount / <double>pDenom if pDenom > 0 else 0.0
                        )

            if status == 0:
                invActiveDof = 1.0 / <double>(numActiveReps - 1)
                for subIdx in range(numSubLoci):
                    crossVarVal = empCrossVarSubView[subIdx] * invActiveDof
                    empCrossVarSubView[subIdx] = crossVarVal if crossVarVal > 0.0 else 0.0
                if numProbes > 0:
                    for probeIdx in range(numProbes):
                        for probePos in range(numProbeSubLoci):
                            crossVarVal = probeCrossVarSubView[probeIdx, probePos] * invActiveDof
                            probeCrossVarSubView[probeIdx, probePos] = crossVarVal if crossVarVal > 0.0 else 0.0

                for activePos in range(numActiveReps):
                    sSparseView[activePos] = _computeSparseScaleC(
                        tieFracView[activePos],
                        posFracView[activePos],
                        soloTailZ,
                        soloTailAlpha,
                        &posCountSubView[0],
                        &soloRepSubView[0],
                        &soloValSubView[0],
                        0,
                        numSubLoci,
                        activePos,
                        32,
                        &scratchView[0],
                    )
                    if numBlocks > 0:
                        for blockIdx in range(numBlocks):
                            blockSSparseView[blockIdx, activePos] = _computeSparseScaleC(
                                blockTieFracView[blockIdx, activePos],
                                blockPosFracView[blockIdx, activePos],
                                soloTailZ,
                                soloTailAlpha,
                                &posCountSubView[0],
                                &soloRepSubView[0],
                                &soloValSubView[0],
                                blockSubEdgesView[blockIdx],
                                blockSubEdgesView[blockIdx + 1],
                                activePos,
                                16,
                                &scratchView[0],
                            )
                    if numProbes > 0:
                        for probeIdx in range(numProbes):
                            probeSSparseView[probeIdx, activePos] = _computeSparseScaleC(
                                probeTieFracView[probeIdx, activePos],
                                probePosFracView[probeIdx, activePos],
                                soloTailZ,
                                soloTailAlpha,
                                &probePosCountSubView[probeIdx, 0],
                                &probeSoloRepSubView[probeIdx, 0],
                                &probeSoloValSubView[probeIdx, 0],
                                0,
                                numProbeSubLoci,
                                activePos,
                                32,
                                &scratchView[0],
                            )
    finally:
        movMedianFree(movMedWork)
    if status != 0:
        raise ValueError("`trackMat` contains non-finite values on valid loci")

    outDict = {
        "smoothBins": int(smoothBins),
        "smoothTileWindow": float(smoothEffTiles),
        "numValidLoci": int(numEvalValid),
        "baselineWindowBP": int(baselineWindowBP),
        "stride": int(stride),
        "logDivisor": float(logDivisor),
        "hasVariation": int(hasVariation),
        "meanSmSubVec": meanSmSubVec,
        "empCrossVarSubVec": empCrossVarSubVec,
        "medsVec": medsVec,
        "sLowVec": sLowVec,
        "sSparseVec": sSparseVec,
        "tieFracVec": tieFracVec,
        "deadLocusDilatedEvalValidMask": (
            np.asarray(deadLocusDilU8Vec, dtype=bool) if deadLocusDilU8Vec is not None else None
        ),
    }
    cdef long long[::1] soloCountsView = None
    cdef double[::1] repSoloView = None
    if returnSparseStats != 0:
        # collect single-replicate positive residuals for block pooling
        soloCountsVec = np.zeros(numActiveReps, dtype=np.int64)
        soloCountsView = soloCountsVec
        with nogil:
            for subIdx in range(numSubLoci):
                if posCountSubView[subIdx] == 1:
                    repPos = soloRepSubView[subIdx]
                    if 0 <= repPos < numActiveReps:
                        soloCountsView[repPos] += 1
        soloValsList = []
        for activePos in range(numActiveReps):
            repSoloCount = soloCountsView[activePos]
            if repSoloCount > 0:
                repSoloVec = np.empty(repSoloCount, dtype=np.float64)
                repSoloView = repSoloVec
                with nogil:
                    writeIdx = 0
                    for subIdx in range(numSubLoci):
                        if posCountSubView[subIdx] == 1 and soloRepSubView[subIdx] == activePos:
                            repSoloView[writeIdx] = soloValSubView[subIdx]
                            writeIdx += 1
                soloValsList.append(repSoloVec)
            else:
                soloValsList.append(np.empty(0, dtype=np.float64))
        outDict["tieCountVec"] = tieCountVec
        outDict["tieDenomVec"] = tieDenomVec
        outDict["posCountVec"] = posCountVec
        outDict["posDenomVec"] = posDenomVec
        outDict["soloValsByRep"] = tuple(soloValsList)
    if returnSubsampled != 0:
        outDict["smoothedSubMat"] = smoothedSubMat
    if numBlocks > 0:
        outDict["blockSubEdgesVec"] = blockSubEdgesVec
        outDict["blockSLowMat"] = blockSLowMat
        outDict["blockSSparseMat"] = blockSSparseMat
        outDict["blockTieFracMat"] = blockTieFracMat
    if numProbes > 0:
        outDict["probeSummaries"] = {
            int(probeWinList[probeIdx]): {
                "baselineWindowBP": int(probeWinList[probeIdx]),
                "smoothBins": int(smoothBins),
                "smoothTileWindow": float(probeEffTilesVec[probeIdx]),
                "numValidLoci": int(numEvalValid),
                "stride": int(probeSubStride),
                "logDivisor": float(logDivisor),
                "hasVariation": int(hasVariation),
                "meanSmSubVec": np.ascontiguousarray(probeMeanSubMat[probeIdx], dtype=np.float64),
                "empCrossVarSubVec": np.ascontiguousarray(probeCrossVarSubMat[probeIdx], dtype=np.float64),
                "medsVec": np.ascontiguousarray(probeMedsMat[probeIdx], dtype=np.float64),
                "sLowVec": np.ascontiguousarray(probeSLowMat[probeIdx], dtype=np.float64),
                "sSparseVec": np.ascontiguousarray(probeSSparseMat[probeIdx], dtype=np.float64),
                "tieFracVec": np.ascontiguousarray(probeTieFracMat[probeIdx], dtype=np.float64),
                "smoothedSubMat": np.ascontiguousarray(probeSubArr[probeIdx], dtype=np.float32),
            }
            for probeIdx in range(numProbes)
        }
    return outDict


def fitDawidSkeneFromSubsampledC(
    smoothedSubMat,
    threshMat,
    Py_ssize_t numLoci,
    Py_ssize_t numValidLoci,
    int numReplicates,
    int smoothBins,
    int hasVariation,
    double minBudget=_DEFAULT_MIN_BUDGET,
    double maxBudget=_DEFAULT_MAX_BUDGET,
    double minLogLikGain=_DEFAULT_MIN_LOG_LIK_GAIN,
    double minClassSeparation=_DEFAULT_MIN_CLASS_SEPARATION,
):
    """Fit the two-class binomial mix. EM directly on detrended and smoothed subsampled tracks.

    Used by multi-chromosome budget estimation after cross-chrom empirical Bayes
    moderation on null scale.
    """
    subArrMat = checkContig2dF32C(
        smoothedSubMat,
        "smoothedSubMat",
        allowEmpty=True,
        requireFinite=True,
    )
    cdef int numActiveReps = <int>subArrMat.shape[0]
    cdef Py_ssize_t numSubLoci = subArrMat.shape[1]
    if numActiveReps < 3:
        raise ValueError("Dawid-Skene budget estimation requires at least 3 active replicates")
    checkPosIntC(numLoci, "numLoci")
    if numValidLoci < 0 or numValidLoci > numLoci:
        raise ValueError("`numValidLoci` must lie in [0, numLoci]")
    if numReplicates < numActiveReps:
        raise ValueError("`numReplicates` must be at least `numActiveReplicates`")
    checkBudgetParamsC(minBudget, maxBudget, minLogLikGain, minClassSeparation)

    threshArrMat = checkThresholdMatC(threshMat, numActiveReps, "threshMat")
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

        medianBudget = medianInPlace(&budgetSortBufView[0], <size_t>numThresholds)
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
