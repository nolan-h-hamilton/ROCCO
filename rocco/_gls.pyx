# cython: language_level=3
# cython: boundscheck=False
# cython: wraparound=False
# cython: cdivision=True
# cython: initializedcheck=False

"""Single-group (X = 1) distribution-free moderated variance estimation and GLS."""

from libc.math cimport erfc, exp, fabs, isfinite, lgamma, log, log1p, sqrt

import numpy as np

from ._cChecking cimport (
    checkContig2dF64C,
    checkFiniteF64C,
    checkNonNegIntC,
    checkPosFiniteF64C,
    checkPosIntC,
    checkValidMaskU8C,
)
from .constants import (
    _DEFAULT_MAX_SMOOTH_BINS,
    _DEFAULT_SCORE_MODE,
    _MAD_TO_SD,
    _NORM_PPF_75,
    _NORM_PPF_875,
    _VALID_SCORE_MODES,
)

cdef int _SCORE_MODE_STABILIZED = 0
cdef int _SCORE_MODE_WALD = 1
cdef int _SCORE_MODE_STUDENT_T_PROBIT = 2

cdef double _LOG_2 = 0.6931471805599453
cdef double _LOG_SQRT_PI = 0.5723649429247001
cdef double _LOG_SQRT_2PI = 0.9189385332046727
cdef double _SQRT_2PI = 2.5066282746310002
cdef double _SQRT_HALF = 0.7071067811865476
cdef double _PI = 3.141592653589793
cdef double _FOUR_PI = 12.566370614359172


cdef inline double _betalnHalfC(double a) noexcept nogil:
    cdef double invA, invA2
    # use Stirling series for large a to avoid lgamma(a) - lgamma(a + 1/2) cancellation
    if a >= 100.0:
        invA = 1.0 / a
        invA2 = invA * invA
        return (
            _LOG_SQRT_PI
            - 0.5 * log(a)
            + invA * (
                0.125
                + invA2 * (
                    -1.0 / 192.0
                    + invA2 * (1.0 / 640.0 - invA2 * (17.0 / 14336.0))
                )
            )
        )
    return lgamma(a) + _LOG_SQRT_PI - lgamma(a + 0.5)


cdef inline double _betacfC(double a, double b, double x) noexcept nogil:
    cdef double qab = a + b
    cdef double qap = a + 1.0
    cdef double qam = a - 1.0
    cdef double c = 1.0
    cdef double d = 1.0 - qab * x / qap
    cdef double h, aa, delta, m2
    cdef int m
    if fabs(d) < 1.0e-30:
        d = 1.0e-30
    d = 1.0 / d
    h = d
    for m in range(1, 300):
        m2 = <double>(2 * m)
        aa = <double>m * (b - <double>m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if fabs(d) < 1.0e-30:
            d = 1.0e-30
        c = 1.0 + aa / c
        if fabs(c) < 1.0e-30:
            c = 1.0e-30
        d = 1.0 / d
        h *= d * c
        aa = -(a + <double>m) * (qab + <double>m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if fabs(d) < 1.0e-30:
            d = 1.0e-30
        c = 1.0 + aa / c
        if fabs(c) < 1.0e-30:
            c = 1.0e-30
        d = 1.0 / d
        delta = d * c
        h *= delta
        if fabs(delta - 1.0) < 1.0e-14:
            break
    return h


cdef inline void _normLogSfAndMillsC(
    double z,
    double *logSfOut,
    double *millsOut,
) noexcept nogil:
    cdef double sf, logSf, cf
    cdef int k
    if z <= 25.0:
        sf = 0.5 * erfc(z * _SQRT_HALF)
        logSf = log(sf)
        logSfOut[0] = logSf
        millsOut[0] = exp(logSf + 0.5 * z * z + _LOG_SQRT_2PI)
        return
    # evaluate Laplace continued fraction for Mills ratio R(z) = Phi(-z) / phi(z) without underflow
    cf = 0.0
    for k in range(30, 0, -1):
        cf = <double>k / (z + cf)
    millsOut[0] = 1.0 / (z + cf)
    logSfOut[0] = -0.5 * z * z - _LOG_SQRT_2PI + log(millsOut[0])


cdef inline double _negNdtriExpC(double logP) noexcept nogil:
    cdef double p, u, w, z, zNew, logSf, mills, fVal, fpVal, ratio, denom, step
    cdef int it
    if logP >= -_LOG_2:
        return 0.0
    if logP > -2.5:
        p = exp(logP)
        u = 0.5 - p
        z = _SQRT_2PI * u * (1.0 + (_PI / 6.0) * u * u)
        if z < 1.0e-12:
            z = 1.0e-12
    else:
        w = -2.0 * logP - log(-_FOUR_PI * logP)
        z = sqrt(w) if w > 1.0 else 1.0

    # refine z solving log Phi(-z) = logP via Halley steps with exact Mills derivatives
    for it in range(12):
        _normLogSfAndMillsC(z, &logSf, &mills)
        fVal = logSf - logP
        fpVal = -1.0 / mills
        ratio = (1.0 / mills) - z
        denom = fpVal * (1.0 - 0.5 * fVal * ratio)
        if fabs(denom) < 1.0e-30:
            break
        step = fVal / denom
        zNew = z - step
        if zNew < 0.0:
            zNew = 0.5 * z
        if fabs(zNew - z) <= 1.0e-14 * (zNew if zNew > 1.0 else 1.0):
            return zNew
        z = zNew
    return z


cdef inline double _studentTProbitC(double zVal, double nuEff) noexcept nogil:
    cdef double sign, t, t2, a, u, x, omx, bln, cf, logSf, logIb, ib, invNu
    if not isfinite(zVal):
        return zVal
    if zVal == 0.0:
        return 0.0
    if nuEff <= 0.0 or nuEff >= 1.0e12 or not isfinite(nuEff):
        return zVal
    sign = 1.0 if zVal > 0.0 else -1.0
    t = fabs(zVal)
    # bypass t^2 overflow past 1e150 using exact leading-order survival log-asymptotic
    if t > 1.0e150:
        a = 0.5 * nuEff
        bln = _betalnHalfC(a)
        logSf = -_LOG_2 - a * (2.0 * log(t) - log(nuEff)) - log(a) - bln
        return sign * _negNdtriExpC(logSf)
    t2 = t * t
    u = t2 / nuEff
    # use Cornish-Fisher expansion in the large-df Gaussian regime where CF converges slowly
    if nuEff >= 1.0e5 and u <= 1.0e-4:
        invNu = 1.0 / nuEff
        return sign * (
            t
            - t * (t2 + 1.0) * (0.25 * invNu)
            + t * (13.0 * t2 * t2 + 8.0 * t2 + 3.0) * (invNu * invNu / 96.0)
        )

    a = 0.5 * nuEff
    x = 1.0 / (1.0 + u)
    bln = _betalnHalfC(a)
    if u >= 1.5 / (a + 1.0):
        cf = _betacfC(a, 0.5, x)
        logSf = (
            -_LOG_2
            - (a + 0.5) * log1p(u)
            + 0.5 * log(u)
            - log(a)
            - bln
            + log(cf)
        )
    else:
        # reflect incomplete beta near the center so 1 - x stays in the fast CF region
        omx = u / (1.0 + u)
        cf = _betacfC(0.5, a, omx)
        logIb = 0.5 * log(omx) - a * log1p(u) + _LOG_2 - bln + log(cf)
        ib = exp(logIb)
        if ib >= 1.0:
            ib = 1.0 - 1.0e-16
        logSf = -_LOG_2 + log1p(-ib)
    return sign * _negNdtriExpC(logSf)


def _evalStudentTProbit(double zVal, double nuEff) -> float:
    return _studentTProbitC(zVal, nuEff)


cdef inline int _bisectRightC(
    const double[::1] arrVec,
    int length,
    double val,
) noexcept nogil:
    cdef int lo = 0, hi = length, mid
    while lo < hi:
        mid = (lo + hi) >> 1
        if arrVec[mid] <= val:
            lo = mid + 1
        else:
            hi = mid
    return lo


cdef inline void _interpBracketC(
    const double[::1] centersVec,
    int k,
    double xVal,
    int *leftOut,
    int *rightOut,
    double *fracOut,
) noexcept nogil:
    r"""Helper to find the bracket around xVal in centersVec"""
    cdef int rightIdx
    cdef double x0, x1, span
    if k <= 1 or xVal <= centersVec[0]:
        leftOut[0] = 0
        rightOut[0] = 0
        fracOut[0] = 0.0
        return
    if xVal >= centersVec[k - 1]:
        leftOut[0] = k - 1
        rightOut[0] = k - 1
        fracOut[0] = 0.0
        return
    rightIdx = _bisectRightC(centersVec, k, xVal)
    if rightIdx < 1:
        rightIdx = 1
    elif rightIdx >= k:
        rightIdx = k - 1
    leftOut[0] = rightIdx - 1
    rightOut[0] = rightIdx
    x0 = centersVec[rightIdx - 1]
    x1 = centersVec[rightIdx]
    span = x1 - x0
    if span > 0.0:
        fracOut[0] = (xVal - x0) / span
        if fracOut[0] < 0.0:
            fracOut[0] = 0.0
        elif fracOut[0] > 1.0:
            fracOut[0] = 1.0
    else:
        fracOut[0] = 0.0


cdef inline double _smallMedianC(double[::1] bufVec, int m) noexcept nogil:
    cdef int j, k
    cdef double val
    for j in range(1, m):
        val = bufVec[j]
        k = j - 1
        while k >= 0 and bufVec[k] > val:
            bufVec[k + 1] = bufVec[k]
            k -= 1
        bufVec[k + 1] = val
    if (m & 1) == 1:
        return bufVec[m >> 1]
    return 0.5 * (bufVec[(m >> 1) - 1] + bufVec[m >> 1])


cdef void _detectDeadReplicatesC(
    const double[:, ::1] zMat,
    const long long[::1] subIdxVec,
    double[::1] meanVec,
    double[::1] stdVec,
    double[::1] ySqVec,
    double[::1] dotVec,
    double[::1] otherSqVec,
    double[::1] looCorrVec,
    double[::1] sortBufVec,
    unsigned char[::1] deadMaskVec,
) noexcept nogil:
    cdef int m = <int>zMat.shape[0]
    cdef Py_ssize_t nSub = subIdxVec.shape[0]
    cdef int j, activeCount = 0
    cdef Py_ssize_t t, idx
    cdef double totY, yVal, otherVal, denom, medStd, medCorr, flatFloor, invOther

    for j in range(m):
        deadMaskVec[j] = 0
        meanVec[j] = 0.0
        ySqVec[j] = 0.0
        dotVec[j] = 0.0
        otherSqVec[j] = 0.0
        looCorrVec[j] = 0.0
    if m < 3 or nSub < 2:
        return

    for t in range(nSub):
        idx = subIdxVec[t]
        for j in range(m):
            meanVec[j] += zMat[j, idx]
    for j in range(m):
        meanVec[j] /= <double>nSub

    # sample std and leave-one-out correlation in one O(m * nSub) pass
    invOther = 1.0 / <double>(m - 1)
    for t in range(nSub):
        idx = subIdxVec[t]
        totY = 0.0
        for j in range(m):
            totY += zMat[j, idx] - meanVec[j]
        for j in range(m):
            yVal = zMat[j, idx] - meanVec[j]
            otherVal = (totY - yVal) * invOther
            ySqVec[j] += yVal * yVal
            dotVec[j] += yVal * otherVal
            otherSqVec[j] += otherVal * otherVal

    for j in range(m):
        stdVec[j] = sqrt(ySqVec[j] / <double>nSub)
        denom = sqrt(ySqVec[j] * otherSqVec[j])
        looCorrVec[j] = dotVec[j] / denom if denom > 1.0e-12 * <double>nSub else 0.0
        sortBufVec[j] = stdVec[j]

    medStd = _smallMedianC(sortBufVec, m)
    if medStd <= 1.0e-6:
        return

    for j in range(m):
        sortBufVec[j] = looCorrVec[j]
    medCorr = _smallMedianC(sortBufVec, m)
    flatFloor = 1.0e-3 * medStd
    if flatFloor < 1.0e-4:
        flatFloor = 1.0e-4

    for j in range(m):
        if stdVec[j] <= flatFloor:
            deadMaskVec[j] = 1
        elif stdVec[j] < 0.1 * medStd and looCorrVec[j] <= 0.05 and medCorr > 0.10:
            deadMaskVec[j] = 1
        else:
            activeCount += 1

    # never drop below two active replicates
    if activeCount < 2:
        for j in range(m):
            deadMaskVec[j] = 0


cdef void _weightedSubMeanC(
    const double[:, ::1] zMat,
    const long long[::1] activeIdxVec,
    const long long[::1] subIdxVec,
    const double[::1] wActVec,
    double[::1] xSubOutVec,
) noexcept nogil:
    cdef int mAct = <int>activeIdxVec.shape[0]
    cdef Py_ssize_t nSub = subIdxVec.shape[0]
    cdef int a
    cdef Py_ssize_t t, idx
    cdef double acc

    for t in range(nSub):
        idx = subIdxVec[t]
        acc = 0.0
        for a in range(mAct):
            acc += wActVec[a] * zMat[activeIdxVec[a], idx]
        xSubOutVec[t] = acc


cdef void _quasiRemlScalesC(
    const double[:, ::1] zMat,
    const long long[::1] activeIdxVec,
    const long long[::1] subIdxVec,
    double[::1] e2SumVec,
    double[::1] invGVec,
    double[::1] gammaNewVec,
    double[::1] gammaActVec,
    double[::1] wActVec,
    int maxIter,
    double tol,
) noexcept nogil:
    r"""Perform quasi-REML sample-scale estimation"""
    cdef int mAct = <int>activeIdxVec.shape[0]
    cdef Py_ssize_t nSub = subIdxVec.shape[0]
    cdef int a, it
    cdef Py_ssize_t t, idx
    cdef double invGSum, xVal, diff, e2Val, qVal, qSum, qBar, lev
    cdef double logMean, geoScale, relDiff, maxDiff, val

    if mAct <= 2 or nSub <= 0:
        for a in range(mAct):
            gammaActVec[a] = 1.0
            wActVec[a] = 1.0 / <double>mAct
        return

    for a in range(mAct):
        gammaActVec[a] = 1.0

    # variance-weighted leverage-corrected quasi-REML
    # fixed point for single-group

    for it in range(maxIter):
        invGSum = 0.0
        for a in range(mAct):
            invGVec[a] = 1.0 / gammaActVec[a]
            invGSum += invGVec[a]
        for a in range(mAct):
            wActVec[a] = invGVec[a] / invGSum

        qSum = 0.0
        for a in range(mAct):
            # track sum of squared errors
            e2SumVec[a] = 0.0

        for t in range(nSub):
            idx = subIdxVec[t]
            xVal = 0.0
            # compute weighted mean for this sub
            for a in range(mAct):
                xVal += wActVec[a] * zMat[activeIdxVec[a], idx]

            # compute deviations from mean
            qVal = 0.0
            for a in range(mAct):
                diff = zMat[activeIdxVec[a], idx] - xVal
                e2Val = diff * diff
                e2SumVec[a] += e2Val
                qVal += invGVec[a] * e2Val
            qSum += qVal

        qBar = qSum / <double>(mAct - 1)
        if qBar <= 1.0e-30 * <double>nSub or not isfinite(qBar):
            break

        logMean = 0.0
        for a in range(mAct):
            val = e2SumVec[a] / qBar

            # adjust for leverage
            lev = 1.0 - wActVec[a]
            if lev < 1.0e-3:
                lev = 1.0e-3
            val = val / lev

            if val < 1.0e-4:
                val = 1.0e-4

            gammaNewVec[a] = val
            logMean += log(val)

        geoScale = exp(logMean / <double>mAct)
        logMean = 0.0
        for a in range(mAct):
            val = gammaNewVec[a] / geoScale
            if val < 0.02:
                val = 0.02
            elif val > 50.0:
                val = 50.0
            gammaNewVec[a] = val
            logMean += log(val)

        # rescale to unit geometric mean
        geoScale = exp(logMean / <double>mAct) 
        maxDiff = 0.0
        for a in range(mAct):
            val = gammaNewVec[a] / geoScale
            relDiff = fabs(log(val) - log(gammaActVec[a]))
            if relDiff > maxDiff:
                maxDiff = relDiff
            gammaActVec[a] = val

        # check convergence
        if maxDiff < tol:
            break

    # final weights
    invGSum = 0.0
    for a in range(mAct):
        invGVec[a] = 1.0 / gammaActVec[a]
        invGSum += invGVec[a]
    for a in range(mAct):
        wActVec[a] = invGVec[a] / invGSum


cdef void _fitStratumLogVarC(
    const double[:, ::1] zMat,
    const long long[::1] activeIdxVec,
    const long long[::1] subIdxVec,
    const long long[::1] stSubVec,
    int k,
    const double[::1] wActVec,
    double[::1] countsVec,
    double[:, ::1] e2SumMat,
    double[::1] e2TotVec,
    double[::1] rawLogVec,
    double[:, ::1] smLogVMat,
) noexcept nogil:
    cdef int mAct = <int>activeIdxVec.shape[0]
    cdef Py_ssize_t nSub = subIdxVec.shape[0]
    cdef int a, s
    cdef Py_ssize_t t, idx
    cdef double xVal, diff, e2Val, lev, vVal

    for s in range(k):
        countsVec[s] = 0.0
        for a in range(mAct):
            e2SumMat[a, s] = 0.0
    for a in range(mAct):
        e2TotVec[a] = 0.0

    for t in range(nSub):
        idx = subIdxVec[t]
        s = <int>stSubVec[t]
        countsVec[s] += 1.0
        xVal = 0.0
        for a in range(mAct):
            xVal += wActVec[a] * zMat[activeIdxVec[a], idx]
        for a in range(mAct):
            diff = zMat[activeIdxVec[a], idx] - xVal
            e2Val = diff * diff
            e2SumMat[a, s] += e2Val
            e2TotVec[a] += e2Val

    # leverage-corrected log variance per sample and stratum with 3-point smoothing
    for a in range(mAct):
        lev = 1.0 - wActVec[a]
        if lev < 1.0e-3:
            lev = 1.0e-3
        for s in range(k):
            vVal = (e2SumMat[a, s] / countsVec[s]) / lev if countsVec[s] >= 8.0 else (e2TotVec[a] / <double>nSub) / lev
            if vVal < 1.0e-5:
                vVal = 1.0e-5
            rawLogVec[s] = log(vVal)

        if k < 3:
            for s in range(k):
                smLogVMat[a, s] = rawLogVec[s]
        else:
            smLogVMat[a, 0] = 0.75 * rawLogVec[0] + 0.25 * rawLogVec[1]
            for s in range(1, k - 1):
                smLogVMat[a, s] = 0.25 * rawLogVec[s - 1] + 0.50 * rawLogVec[s] + 0.25 * rawLogVec[s + 1]
            smLogVMat[a, k - 1] = 0.25 * rawLogVec[k - 2] + 0.75 * rawLogVec[k - 1]


cdef void _disjointPairShrinkageC(
    const double[:, ::1] zMat,
    const long long[::1] activeIdxVec,
    const long long[::1] subIdxVec,
    const long long[::1] stSubVec,
    const double[::1] centersVec,
    const double[:, ::1] smLogVMat,
    const double[::1] invGVec,
    const double[::1] invGLevVec,
    const double[::1] wActVec,
    int k,
    double fallbackDf,
    double[::1] countsVec,
    double[::1] vLocVec,
    double[::1] rMeanVec,
    double[::1] rVarSumVec,
    double[:, ::1] dabMeanMat,
    double[::1] rowSumVec,
    double[::1] covSumVec,
    double[::1] wStrataVec,
) noexcept nogil:
    cdef int mAct = <int>activeIdxVec.shape[0]
    cdef Py_ssize_t nSub = subIdxVec.shape[0]
    cdef int a, b, s, pIdx, nPairs, leftIdx, rightIdx
    cdef Py_ssize_t t, idx
    cdef double xVal, frac, logV, vVal, diff, qVal, eqVal, rDiff
    cdef double za, zb, denom, dabC, sTot, sqSum, rowSq, dof, varR, varTheta, nDisj, wVal
    cdef double d0Floor, wMax

    if mAct < 4:
        wVal = <double>(mAct - 1) / (<double>(mAct - 1) + (fallbackDf if fallbackDf > 1.0e-6 else 1.0e-6))
        for s in range(k):
            wStrataVec[s] = wVal
        return

    nPairs = (mAct * (mAct - 1)) >> 1
    nDisj = (<double>mAct * <double>(mAct - 1) * <double>(mAct - 2) * <double>(mAct - 3)) * 0.125

    for s in range(k):
        countsVec[s] = 0.0
        rMeanVec[s] = 0.0
        rVarSumVec[s] = 0.0
        covSumVec[s] = 0.0
        for pIdx in range(nPairs):
            dabMeanMat[pIdx, s] = 0.0

    # pass 1 accumulates within-stratum means of r_i and D_{ab,i} in L1-sized tables
    for t in range(nSub):
        idx = subIdxVec[t]
        s = <int>stSubVec[t]
        countsVec[s] += 1.0
        xVal = 0.0
        for a in range(mAct):
            xVal += wActVec[a] * zMat[activeIdxVec[a], idx]
        _interpBracketC(centersVec, k, xVal, &leftIdx, &rightIdx, &frac)

        qVal = 0.0
        eqVal = 0.0
        for a in range(mAct):
            logV = smLogVMat[a, leftIdx] + frac * (smLogVMat[a, rightIdx] - smLogVMat[a, leftIdx])
            vVal = exp(logV)
            if vVal < 1.0e-5:
                vVal = 1.0e-5
            vLocVec[a] = vVal
            diff = zMat[activeIdxVec[a], idx] - xVal
            qVal += invGVec[a] * diff * diff
            eqVal += invGLevVec[a] * vVal
        rMeanVec[s] += qVal / (eqVal if eqVal > 1.0e-8 else 1.0e-8)

        pIdx = 0
        for a in range(mAct):
            za = zMat[activeIdxVec[a], idx]
            for b in range(a + 1, mAct):
                zb = zMat[activeIdxVec[b], idx]
                denom = vLocVec[a] + vLocVec[b]
                dabMeanMat[pIdx, s] += ((za - zb) * (za - zb)) / (denom if denom > 1.0e-8 else 1.0e-8)
                pIdx += 1

    for s in range(k):
        if countsVec[s] > 0.0:
            rMeanVec[s] /= countsVec[s]
            for pIdx in range(nPairs):
                dabMeanMat[pIdx, s] /= countsVec[s]

    # pass 2 evaluates exact O(m^2) inclusion-exclusion sum over all disjoint pairs:
    # 2 * sum_{disjoint} D_ab * D_cd = S^2 - sum_a R_a^2 + sum_{a<b} D_ab^2
    for t in range(nSub):
        idx = subIdxVec[t]
        s = <int>stSubVec[t]

        xVal = 0.0
        for a in range(mAct):
            xVal += wActVec[a] * zMat[activeIdxVec[a], idx]

        # interpolate variance at xVal
        _interpBracketC(centersVec, k, xVal, &leftIdx, &rightIdx, &frac)

        qVal = 0.0
        eqVal = 0.0
        for a in range(mAct):
            # interpolate log variance
            logV = smLogVMat[a, leftIdx] + frac * (smLogVMat[a, rightIdx] - smLogVMat[a, leftIdx])
            vVal = exp(logV)
            if vVal < 1.0e-5:
                vVal = 1.0e-5
            vLocVec[a] = vVal
            diff = zMat[activeIdxVec[a], idx] - xVal
            qVal += invGVec[a] * diff * diff
            eqVal += invGLevVec[a] * vVal
        rDiff = (qVal / (eqVal if eqVal > 1.0e-8 else 1.0e-8)) - rMeanVec[s]
        rVarSumVec[s] += rDiff * rDiff

        for a in range(mAct):
            rowSumVec[a] = 0.0
        sTot = 0.0
        sqSum = 0.0
        pIdx = 0
        for a in range(mAct):
            za = zMat[activeIdxVec[a], idx]
            for b in range(a + 1, mAct):
                zb = zMat[activeIdxVec[b], idx]
                denom = vLocVec[a] + vLocVec[b]
                dabC = (((za - zb) * (za - zb)) / (denom if denom > 1.0e-8 else 1.0e-8)) - dabMeanMat[pIdx, s]
                sTot += dabC
                rowSumVec[a] += dabC
                rowSumVec[b] += dabC
                sqSum += dabC * dabC
                pIdx += 1

        rowSq = 0.0
        for a in range(mAct):
            rowSq += rowSumVec[a] * rowSumVec[a]
        covSumVec[s] += (sTot * sTot) - rowSq + sqSum

    d0Floor = 2.0 if fallbackDf >= 2.0 else (fallbackDf if fallbackDf > 1.0e-6 else 1.0e-6)
    wMax = <double>(mAct - 1) / (<double>(mAct - 1) + d0Floor)

    for s in range(k):
        wStrataVec[s] = 0.0
        if countsVec[s] >= 32.0:
            dof = countsVec[s] - 1.0
            varR = rVarSumVec[s] / dof
            if varR > 1.0e-10:
                varTheta = covSumVec[s] / (2.0 * dof * nDisj)
                if varTheta > 0.0:
                    wVal = varTheta / varR
                    # enforce minimum prior df so concordant bins cannot collapse SE
                    wStrataVec[s] = wMax if wVal > wMax else wVal


cdef void _fusedGlsScorePassC(
    const double[:, ::1] zMat,
    const long long[::1] activeIdxVec,
    const double[::1] innerVec,
    const double[::1] centersVec,
    const double[:, ::1] smLogVMat,
    const double[::1] invGVec,
    const double[::1] invGLevVec,
    const double[::1] wActVec,
    const double[::1] wStrataVec,
    double[::1] vLocVec,
    double minEff,
    int writeStabilized,
    int *stratumIdxPtr,
    double[::1] meanVec,
    double[::1] seVec,
    double[::1] priorVarVec,
    double[::1] modVarVec,
    double[::1] scoresVec,
) noexcept nogil:
    cdef int mAct = <int>activeIdxVec.shape[0]
    cdef Py_ssize_t n = zMat.shape[1]
    cdef int k = <int>centersVec.shape[0]
    cdef int nInner = <int>innerVec.shape[0]
    cdef int a, s, leftIdx, rightIdx
    cdef Py_ssize_t i
    cdef double xVal, frac, logV, vVal, diff, qVal, eqVal, rVal, wLoc, theta
    cdef double sig2, prec, precSum, precZ, priorPrecSum, muVal, seVal

    # single fused pass over loci avoids all intermediate (m, n) matrix allocations
    for i in range(n):
        xVal = 0.0
        for a in range(mAct):
            xVal += wActVec[a] * zMat[activeIdxVec[a], i]

        _interpBracketC(centersVec, k, xVal, &leftIdx, &rightIdx, &frac)
        s = _bisectRightC(innerVec, nInner, xVal) if nInner > 0 else 0

        qVal = 0.0
        eqVal = 0.0
        for a in range(mAct):
            logV = smLogVMat[a, leftIdx] + frac * (smLogVMat[a, rightIdx] - smLogVMat[a, leftIdx])
            vVal = exp(logV)
            if vVal < 1.0e-5:
                vVal = 1.0e-5
            vLocVec[a] = vVal
            diff = zMat[activeIdxVec[a], i] - xVal
            qVal += invGVec[a] * diff * diff
            eqVal += invGLevVec[a] * vVal

        rVal = qVal / (eqVal if eqVal > 1.0e-8 else 1.0e-8)
        wLoc = wStrataVec[s]
        theta = (1.0 - wLoc) + wLoc * rVal
        if theta < 1.0e-3:
            theta = 1.0e-3

        precSum = 0.0
        precZ = 0.0
        priorPrecSum = 0.0
        for a in range(mAct):
            vVal = vLocVec[a]
            priorPrecSum += 1.0 / vVal
            sig2 = theta * vVal
            if sig2 < 1.0e-5:
                sig2 = 1.0e-5
            prec = 1.0 / sig2
            precSum += prec
            precZ += prec * zMat[activeIdxVec[a], i]

        if precSum < 1.0e-8:
            precSum = 1.0e-8
        if priorPrecSum < 1.0e-8:
            priorPrecSum = 1.0e-8
        muVal = precZ / precSum
        seVal = sqrt(1.0 / precSum)

        meanVec[i] = muVal
        seVec[i] = seVal
        priorVarVec[i] = <double>mAct / priorPrecSum
        modVarVec[i] = <double>mAct / precSum
        if stratumIdxPtr != NULL:
            stratumIdxPtr[i] = s
        if writeStabilized != 0:
            scoresVec[i] = (muVal - minEff) / (seVal + 1.0)


cdef void _applyGlsScoreTransformC(
    const double[::1] meanVec,
    const double[::1] seVec,
    const int *stratumIdxPtr,
    const double[::1] stratumDfVec,
    double tauBgSq,
    double minEff,
    int scoreModeCode,
    double[::1] scoresVec,
) noexcept nogil:
    cdef Py_ssize_t n = meanVec.shape[0]
    cdef Py_ssize_t i
    cdef int s
    cdef double diff, seVal, seSq, denom, zVal, nuS, ratio, scaleFactor, nuEff

    for i in range(n):
        diff = meanVec[i] - minEff
        seVal = seVec[i]
        seSq = seVal * seVal
        denom = sqrt(seSq + tauBgSq)
        zVal = diff / (denom if denom > 1.0e-12 else 1.0e-12)
        if scoreModeCode == _SCORE_MODE_WALD:
            scoresVec[i] = zVal
            continue

        # compute Welch-Satterthwaite effective df combining finite-df SE^2 with chromosome-wide tauBgSq
        s = stratumIdxPtr[i] if stratumIdxPtr != NULL else 0
        nuS = stratumDfVec[s]
        if nuS <= 0.0 or not isfinite(nuS):
            nuEff = -1.0
        else:
            ratio = tauBgSq / (seSq if seSq > 1.0e-15 else 1.0e-15)
            if ratio >= 1.0e6:
                nuEff = -1.0
            else:
                scaleFactor = 1.0 + ratio
                nuEff = nuS * scaleFactor * scaleFactor
                if nuEff >= 1.0e12 or not isfinite(nuEff):
                    nuEff = -1.0

        scoresVec[i] = _studentTProbitC(zVal, nuEff)


cdef void _singleReplicateScoreC(
    const double[::1] rowVec,
    const long long[::1] validIdxVec,
    double q90,
    double minEff,
    double[::1] meanVec,
    double[::1] seVec,
    double[::1] priorVarVec,
    double[::1] modVarVec,
    double[::1] scoresVec,
) noexcept nogil:
    cdef Py_ssize_t n = rowVec.shape[0]
    cdef Py_ssize_t nValid = validIdxVec.shape[0]
    cdef Py_ssize_t t, i, i0, i1, bgCount = 0
    cdef double bgDiffSq = 0.0, meanVal = 0.0, varSum = 0.0, diff, s0Sq, sigma1, invDenom, zVal

    # first-difference variance over contiguous mappable background pairs below sample Q90
    for t in range(nValid - 1):
        i0 = validIdxVec[t]
        i1 = validIdxVec[t + 1]
        if i1 == i0 + 1 and rowVec[i0] <= q90 and rowVec[i1] <= q90:
            diff = rowVec[i1] - rowVec[i0]
            bgDiffSq += diff * diff
            bgCount += 1

    if bgCount >= 32:
        s0Sq = 0.5 * (bgDiffSq / <double>bgCount)
    else:
        for t in range(nValid):
            meanVal += rowVec[validIdxVec[t]]
        meanVal /= <double>(nValid if nValid > 0 else 1)
        for t in range(nValid):
            diff = rowVec[validIdxVec[t]] - meanVal
            varSum += diff * diff
        s0Sq = varSum / <double>(nValid if nValid > 0 else 1)

    if s0Sq < 1.0e-4 or not isfinite(s0Sq):
        s0Sq = 1.0e-4
    sigma1 = sqrt(s0Sq)
    invDenom = 1.0 / (sigma1 + 1.0)

    for i in range(n):
        zVal = (rowVec[i] - minEff) * invDenom
        meanVec[i] = rowVec[i]
        seVec[i] = sigma1
        priorVarVec[i] = s0Sq
        modVarVec[i] = s0Sq
        scoresVec[i] = zVal


cdef void _bgResidualAutocorrC(
    const double[:, ::1] zMat,
    const long long[::1] activeIdxVec,
    const unsigned char *validMaskPtr,
    const double[::1] meanVec,
    const double[::1] bgVarActVec,
    double bgCut,
    int maxLag,
    Py_ssize_t maxPairs,
    double[::1] invSdVec,
    double[::1] rMeanVec,
    double[::1] sxxVec,
    double[::1] syyVec,
    double[::1] sxyVec,
    double[::1] pairCntVec,
    double[::1] rhoOutVec,
) noexcept nogil:
    cdef int mAct = <int>activeIdxVec.shape[0]
    cdef Py_ssize_t n = zMat.shape[1]
    cdef Py_ssize_t lagStride, i, j, bgAnchors = 0
    cdef int a, h
    cdef double vVal, rx, ry, denom, rhoVal

    for h in range(maxLag):
        rhoOutVec[h] = 0.0
        sxxVec[h] = 0.0
        syyVec[h] = 0.0
        sxyVec[h] = 0.0
        pairCntVec[h] = 0.0
    if mAct < 2 or n < 4 or maxLag <= 0:
        return

    for a in range(mAct):
        vVal = bgVarActVec[a]
        invSdVec[a] = 1.0 / sqrt(vVal if vVal > 1.0e-8 else 1.0e-8)
        rMeanVec[a] = 0.0

    lagStride = n // maxPairs if n > maxPairs else 1
    if lagStride < 1:
        lagStride = 1

    # pass 1 estimates standardized background residual mean per replicate on sampled anchors
    i = 0
    while i < n:
        if (validMaskPtr == NULL or validMaskPtr[i] != 0) and meanVec[i] <= bgCut:
            for a in range(mAct):
                rMeanVec[a] += (zMat[activeIdxVec[a], i] - meanVec[i]) * invSdVec[a]
            bgAnchors += 1
        i += lagStride

    if bgAnchors < 32:
        return
    for a in range(mAct):
        rMeanVec[a] /= <double>bgAnchors

    # pass 2 accumulates lag-h residual correlation on contiguous valid background pairs (i, i + h)
    i = 0
    while i < n:
        if (validMaskPtr == NULL or validMaskPtr[i] != 0) and meanVec[i] <= bgCut:
            for h in range(1, maxLag + 1):
                j = i + h
                if j >= n:
                    break
                if (validMaskPtr != NULL and validMaskPtr[j] == 0) or meanVec[j] > bgCut:
                    continue
                pairCntVec[h - 1] += 1.0
                for a in range(mAct):
                    rx = (zMat[activeIdxVec[a], i] - meanVec[i]) * invSdVec[a] - rMeanVec[a]
                    ry = (zMat[activeIdxVec[a], j] - meanVec[j]) * invSdVec[a] - rMeanVec[a]
                    sxxVec[h - 1] += rx * rx
                    syyVec[h - 1] += ry * ry
                    sxyVec[h - 1] += rx * ry
        i += lagStride

    for h in range(maxLag):
        if pairCntVec[h] >= 32.0:
            denom = sqrt(sxxVec[h] * syyVec[h])
            if denom > 1.0e-12:
                rhoVal = sxyVec[h] / denom
                if rhoVal < -1.0:
                    rhoVal = -1.0
                elif rhoVal > 1.0:
                    rhoVal = 1.0
                rhoOutVec[h] = rhoVal


def _assignIntensityStrata(xSubVec: np.ndarray, int nStrata = 16):
    qsVec = np.linspace(0.0, 1.0, nStrata + 1)
    edgesVec = np.unique(np.quantile(xSubVec, qsVec))
    if edgesVec.size < 3:
        return (
            np.empty(0, dtype=np.float64),
            np.zeros(xSubVec.size, dtype=np.int64),
            np.array([float(np.median(xSubVec))], dtype=np.float64),
            1,
        )

    innerVec = np.ascontiguousarray(edgesVec[1 : edgesVec.size - 1], dtype=np.float64)
    stSubVec = np.ascontiguousarray(np.digitize(xSubVec, innerVec, right=False), dtype=np.int64)
    k = int(innerVec.size + 1)
    centersVec = np.empty(k, dtype=np.float64)
    for s in range(k):
        mask = stSubVec == s
        centersVec[s] = float(np.median(xSubVec[mask])) if np.any(mask) else float(0.5 * (edgesVec[s] + edgesVec[s + 1]))
    centersVec = np.ascontiguousarray(np.maximum.accumulate(centersVec), dtype=np.float64)
    return innerVec, stSubVec, centersVec, k


def _halfSampleModeVec(sortedVec: np.ndarray) -> float:
    cdef Py_ssize_t size = sortedVec.shape[0]
    if size == 0:
        return 0.0
    if size == 1:
        return float(sortedVec[0])
    if size == 2:
        return float(0.5 * (sortedVec[0] + sortedVec[1]))
    if size == 3:
        if float(sortedVec[1] - sortedVec[0]) <= float(sortedVec[2] - sortedVec[1]):
            return float(0.5 * (sortedVec[0] + sortedVec[1]))
        return float(0.5 * (sortedVec[1] + sortedVec[2]))
    window = int((size + 1) // 2)
    widthsVec = sortedVec[window - 1 :] - sortedVec[: size - window + 1]
    bestStart = int(np.argmin(widthsVec))
    return _halfSampleModeVec(sortedVec[bestStart : bestStart + window])


def _estimateBgSharedVar(muSubVec: np.ndarray, seSubVec: np.ndarray):
    """Estimate chromosome-wide shared background variance tau_bg^2 from subsampled GLS means."""
    if muSubVec.size == 0:
        return 0.0, 0.0
    bgCut = float(np.quantile(muSubVec, 0.70))
    bgMaskVec = muSubVec <= bgCut
    seBgVec = seSubVec[bgMaskVec] if np.any(bgMaskVec) else seSubVec
    medSeSq = float(np.median(seBgVec * seBgVec)) if seBgVec.size > 0 else 0.0

    if muSubVec.size < 2 or float(np.ptp(muSubVec)) <= 1.0e-12:
        return 0.0, bgCut

    # lower-mode empirical null scale avoids peak-tail inflation even on broad marks
    bulkCutoff = float(
        np.quantile(muSubVec, 0.60, method="interpolated_inverted_cdf")
    )
    lowerBulkVec = np.sort(muSubVec[muSubVec <= bulkCutoff])
    nullCenter = (
        _halfSampleModeVec(lowerBulkVec)
        if lowerBulkVec.size > 0
        else float(np.median(muSubVec))
    )
    bulkResidVec = lowerBulkVec - nullCenter if lowerBulkVec.size > 0 else (muSubVec - nullCenter)
    bulkMad = float(_MAD_TO_SD * np.median(np.abs(bulkResidVec - np.median(bulkResidVec))))
    q75B, q25B = np.quantile(bulkResidVec, [0.75, 0.25])
    bulkIqr = float((q75B - q25B) / (2.0 * _NORM_PPF_75))
    bulkSd = float(np.std(bulkResidVec, ddof=1)) if bulkResidVec.size >= 2 else 0.0
    centerScale = float(max(bulkMad, bulkIqr, bulkSd, 1.0e-6))

    for _ in range(20):
        stdVec = (muSubVec - nullCenter) / (3.0 * centerScale)
        centerMaskVec = np.abs(stdVec) < 1.0
        if int(np.count_nonzero(centerMaskVec)) < 8:
            break
        wVec = (1.0 - stdVec[centerMaskVec] ** 2) ** 2
        wSum = float(np.sum(wVec))
        if wSum <= 0.0:
            break
        nextCenter = float(np.dot(wVec, muSubVec[centerMaskVec]) / wSum)
        if abs(nextCenter - nullCenter) <= 1.0e-10 * max(centerScale, 1.0):
            nullCenter = nextCenter
            break
        nullCenter = nextCenter

    q05 = float(np.quantile(muSubVec, 0.05))
    floorAtomFrac = float(np.mean(np.abs(muSubVec - q05) <= 1.0e-7))
    hasFloorAtom = floorAtomFrac >= 0.05

    # detect sparse/zero-inflated tracks whose mode collapsed onto the discrete floor atom
    contLowerFrac = (
        float(np.mean((muSubVec < nullCenter) & (muSubVec > q05 + 1.0e-7)))
        if hasFloorAtom
        else 1.0
    )
    if hasFloorAtom and (nullCenter <= q05 + 1.0e-7 or contLowerFrac < 0.02):
        aboveVec = muSubVec[muSubVec > q05 + 1.0e-7] - q05
        if aboveVec.size < 8:
            return 0.0, bgCut
        medSe = sqrt(medSeSq) if medSeSq > 0.0 else 0.0
        # reject detached peak modes separated from the discrete floor atom
        if float(np.quantile(aboveVec, 0.05)) > max(6.0 * medSe, 1.0):
            return 0.0, bgCut
        qCut = max(0.75, min(0.90, floorAtomFrac + 0.15))
        sparseBgVec = muSubVec[muSubVec <= float(np.quantile(muSubVec, qCut))]
        # trim far right-tail peak leakage above contiguous non-floor background
        sparseAboveVec = sparseBgVec[sparseBgVec > q05 + 1.0e-7] - q05
        if sparseAboveVec.size >= 8:
            nonFloorAnchor = float(np.quantile(sparseAboveVec, 0.25))
            capDelta = max(4.0 * nonFloorAnchor, 6.0 * medSe, 1.0)
            sparseBgVec = sparseBgVec[sparseBgVec <= q05 + capDelta]
        bgScale = float(np.std(sparseBgVec)) if sparseBgVec.size >= 8 else 0.0
        tauBgSq = float(max(0.0, bgScale * bgScale - medSeSq))
        return tauBgSq, bgCut

    lowerMagVec = nullCenter - muSubVec[muSubVec < nullCenter]
    if lowerMagVec.size >= 8:
        nullScaleMed = float(np.median(lowerMagVec) / _NORM_PPF_75)
        coreLowerVec = lowerMagVec[lowerMagVec <= 6.0 * max(nullScaleMed, 1.0e-6)]
        if coreLowerVec.size >= 8:
            lowerMagVec = coreLowerVec
        sig75 = float(np.quantile(lowerMagVec, 0.75) / _NORM_PPF_875)
        bgScale = float(max(nullScaleMed, sig75, 0.0))
    elif lowerMagVec.size > 0:
        nullScaleMed = float(np.median(lowerMagVec) / _NORM_PPF_75)
        sig75 = float(np.quantile(lowerMagVec, 0.75) / _NORM_PPF_875)
        bgScale = float(max(nullScaleMed, sig75, 0.0))
    else:
        bgScale = 0.0

    tauBgSq = float(max(0.0, bgScale * bgScale - medSeSq))
    return tauBgSq, bgCut


def _resolveScoreModeCode(scoreMode) -> tuple[str, int]:
    if not isinstance(scoreMode, str) or scoreMode not in _VALID_SCORE_MODES:
        raise ValueError(
            f"Unsupported `scoreMode` {scoreMode!r}; expected one of {sorted(_VALID_SCORE_MODES)}"
        )
    if scoreMode == "stabilized":
        return scoreMode, _SCORE_MODE_STABILIZED
    if scoreMode == "wald":
        return scoreMode, _SCORE_MODE_WALD
    return scoreMode, _SCORE_MODE_STUDENT_T_PROBIT


def scoreCenteredGls(
    centeredMat,
    validMaskVec=None,
    double priorDf=10.0,
    double minEffect=0.0,
    int nStrata=16,
    int maxFitLoci=200000,
    int maxLag=_DEFAULT_MAX_SMOOTH_BINS - 1,
    scoreMode=_DEFAULT_SCORE_MODE,
):
    r"""Primary per-chromosome scoring routine for centered replicate tracks.

    Performs moderated GLS over replicates :math:`z_{j,i}` to produce
    zero-centered per-locus consensus scores passed to peak calling and significance calibration.

    * **Replicate scales:** estimate relative
      variance scales :math:`\gamma_j` by
      leverage-corrected quasi-REML, constrain (:math:`\prod_j \gamma_j = 1`)
    * **Variance trends:** stratify loci by weighted mean intensity and fit
      smoothed per-replicate variance curves, :math:`v_{j, i}`
    * **Variance moderation:** estimate per-stratum shrinkage weights
      :math:`w_s` and stratum degrees of freedom :math:`\nu_s = (m_{\text{act}} - 1) / w_s`
    * **GLS locus scoring:** compute moderated variances, consensus means
      :math:`\hat{\mu}_i`, standard errors :math:`\mathrm{se}_i`, shared background
      variance :math:`\hat{\tau}_{\text{bg}}^2 = \max(0, \widehat{\mathrm{Var}}_{\text{bg}}(\hat{\mu}) - \operatorname{med}_{\text{bg}}(\mathrm{se}_i^2))`,
      and per-locus scores according to ``scoreMode``:

      - ``"stabilized"``: :math:`S_i = (\hat{\mu}_i - \delta_{\min}) / (\mathrm{se}_i + 1)`
      - ``"wald"``: :math:`z_i^{\text{GLS}} = (\hat{\mu}_i - \delta_{\min}) / \sqrt{\mathrm{se}_i^2 + \hat{\tau}_{\text{bg}}^2}`
      - ``"studentTProbit"``: :math:`z_i^{\text{probit}} = \Phi^{-1}(F_{t_{\nu_{\text{eff},i}}}(z_i^{\text{GLS}}))`

      where :math:`\nu_{\text{eff},i} = \nu_s (1 + \hat{\tau}_{\text{bg}}^2 / \mathrm{se}_i^2)^2`
      and :math:`\delta_{\min} = \max(\text{minEffect}, 0)`.

    """
    zMat = checkContig2dF64C(
        centeredMat,
        "centeredMat",
        allowEmpty=False,
        requireFinite=True,
    )
    cdef int m = <int>zMat.shape[0]
    cdef Py_ssize_t n = zMat.shape[1]
    checkPosFiniteF64C(priorDf, "priorDf")
    checkFiniteF64C(minEffect, "minEffect")
    checkPosIntC(nStrata, "nStrata")
    checkPosIntC(maxFitLoci, "maxFitLoci")
    checkNonNegIntC(maxLag, "maxLag")
    scoreModeName, scoreModeCodeVal = _resolveScoreModeCode(scoreMode)
    cdef int scoreModeCode = <int>scoreModeCodeVal

    cdef double minEff = minEffect if minEffect > 0.0 else 0.0
    cdef Py_ssize_t nMaskValid
    maskU8Vec, nMaskValid = checkValidMaskU8C(
        validMaskVec,
        n,
        "validMaskVec",
        materializeIfNone=False,
    )
    if maskU8Vec is not None:
        validIdxVec = (
            np.ascontiguousarray(np.flatnonzero(maskU8Vec), dtype=np.int64)
            if nMaskValid >= 128
            else np.arange(n, dtype=np.int64)
        )
    else:
        validIdxVec = np.arange(n, dtype=np.int64)

    meanVec = np.empty(n, dtype=np.float64)
    seVec = np.empty(n, dtype=np.float64)
    priorVarVec = np.empty(n, dtype=np.float64)
    modVarVec = np.empty(n, dtype=np.float64)
    scoresVec = np.empty(n, dtype=np.float64)

    cdef double[:, ::1] zView = zMat
    cdef long long[::1] validIdxView = validIdxVec
    cdef double[::1] meanView = meanVec
    cdef double[::1] seView = seVec
    cdef double[::1] priorVarView = priorVarVec
    cdef double[::1] modVarView = modVarVec
    cdef double[::1] scoresView = scoresVec

    cdef Py_ssize_t nValid = validIdxVec.shape[0]
    cdef Py_ssize_t stride = nValid // maxFitLoci if nValid > maxFitLoci else 1
    subIdxVec = np.ascontiguousarray(validIdxVec[::stride], dtype=np.int64)
    cdef long long[::1] subIdxView = subIdxVec

    cdef double q90, tauBgSq = 0.0, bgCut = 0.0
    cdef double[::1] stratumDfView
    cdef int[::1] stratumIdxView
    cdef int *stratumIdxPtr = NULL

    # single-replicate fallback skips cross-replicate variance modeling
    if m == 1:
        q90 = float(np.quantile(zMat[0, validIdxVec], 0.90))
        with nogil:
            _singleReplicateScoreC(
                zView[0], validIdxView, q90, minEff,
                meanView, seView, priorVarView, modVarView, scoresView,
            )
        stratumDfVec = np.array([np.inf], dtype=np.float64)
        tauBgSq, _ = _estimateBgSharedVar(meanVec[subIdxVec], seVec[subIdxVec])
        if scoreModeCode != _SCORE_MODE_STABILIZED:
            stratumDfView = stratumDfVec
            with nogil:
                _applyGlsScoreTransformC(
                    meanView,
                    seView,
                    NULL,
                    stratumDfView,
                    tauBgSq,
                    minEff,
                    scoreModeCode,
                    scoresView,
                )
        return {
            "scores": scoresVec,
            "mean": meanVec,
            "standard_error": seVec,
            "prior_variance": priorVarVec,
            "moderated_variance": modVarVec,
            "z_scores": scoresVec,
            "sample_scales": np.ones(1, dtype=np.float64),
            "sample_weights": np.ones(1, dtype=np.float64),
            "shrinkage_weights": np.zeros(1, dtype=np.float64),
            "stratumDf": stratumDfVec,
            "bgSharedVar": float(tauBgSq),
            "scoreMode": scoreModeName,
            "dead_replicates": np.zeros(1, dtype=bool),
            "bgReplicateVarVec": np.array([float(priorVarVec[0])], dtype=np.float64),
            "bgResidualAutocorrVec": np.zeros(maxLag, dtype=np.float64),
        }

    # step 1a: drop degenerate replicates
    deadU8Vec = np.zeros(m, dtype=np.uint8)
    cdef unsigned char[::1] deadU8View = deadU8Vec
    cdef double[::1] dMeanView = np.empty(m, dtype=np.float64)
    cdef double[::1] dStdView = np.empty(m, dtype=np.float64)
    cdef double[::1] dYSqView = np.empty(m, dtype=np.float64)
    cdef double[::1] dDotView = np.empty(m, dtype=np.float64)
    cdef double[::1] dOtherView = np.empty(m, dtype=np.float64)
    cdef double[::1] dCorrView = np.empty(m, dtype=np.float64)
    cdef double[::1] dSortView = np.empty(m, dtype=np.float64)
    with nogil:
        _detectDeadReplicatesC(
            zView, subIdxView, dMeanView, dStdView, dYSqView,
            dDotView, dOtherView, dCorrView, dSortView, deadU8View,
        )

    deadMaskArr = deadU8Vec.astype(bool)
    activeIdxVec = np.ascontiguousarray(np.flatnonzero(~deadMaskArr), dtype=np.int64)
    cdef long long[::1] activeIdxView = activeIdxVec
    cdef int mAct = <int>activeIdxVec.shape[0]

    gammaActVec = np.ones(mAct, dtype=np.float64)
    wActVec = np.full(mAct, 1.0 / float(mAct), dtype=np.float64)
    cdef double[::1] gammaActView = gammaActVec
    cdef double[::1] wActView = wActVec
    cdef double[::1] invGView = np.empty(mAct, dtype=np.float64)
    cdef double[::1] invGLevView = np.empty(mAct, dtype=np.float64)
    cdef double[::1] gammaNewView = np.empty(mAct, dtype=np.float64)
    cdef double[::1] vLocView = np.empty(mAct, dtype=np.float64)
    cdef double[::1] e2TotView = np.empty(mAct, dtype=np.float64)
    cdef double[::1] rowSumView = np.empty(mAct, dtype=np.float64)

    cdef int k, kCap = max(nStrata, 1)
    cdef double[::1] countsView = np.empty(kCap, dtype=np.float64)
    cdef double[::1] rawLogView = np.empty(kCap, dtype=np.float64)
    cdef double[:, ::1] e2SumView = np.empty((mAct, kCap), dtype=np.float64)

    # step 1b: estimate relative replicate scales gamma_j and weights w_j via quasi-REML
    with nogil:
        _quasiRemlScalesC(
            zView, activeIdxView, subIdxView,
            e2TotView, invGView, gammaNewView, gammaActView, wActView, 25, 1.0e-5,
        )

    # step 2a: stratify subsampled loci by weighted mean intensity
    xSubVec = np.empty(subIdxVec.shape[0], dtype=np.float64)
    cdef double[::1] xSubView = xSubVec
    with nogil:
        _weightedSubMeanC(zView, activeIdxView, subIdxView, wActView, xSubView)
    innerVec, stSubVec, centersVec, k = _assignIntensityStrata(xSubVec, nStrata=nStrata)
    cdef long long[::1] stSubView = stSubVec

    # step 2b: shrinkage target: fit smoothed per-replicate log-variance curves v_{j,i} across strata
    smLogVMat = np.empty((mAct, k), dtype=np.float64)
    cdef double[:, ::1] smLogVView = smLogVMat
    with nogil:
        _fitStratumLogVarC(
            zView, activeIdxView, subIdxView, stSubView, k,
            wActView, countsView, e2SumView, e2TotView, rawLogView, smLogVView,
        )

    cdef int a, s
    cdef double lev
    for a in range(mAct):
        invGView[a] = 1.0 / gammaActView[a]
        lev = 1.0 - wActView[a]
        invGLevView[a] = invGView[a] * (lev if lev > 1.0e-3 else 1.0e-3)

    # step 3: estimate per-stratum shrinkage weights w_s via `disjointPairShrinkage()`
    wStrataVec = np.zeros(k, dtype=np.float64)
    cdef double[::1] wStrataView = wStrataVec
    cdef double[::1] centersView = centersVec
    cdef double[::1] innerView = innerVec
    cdef int nPairs = max((mAct * (mAct - 1)) >> 1, 1)
    cdef double[:, ::1] dabMeanView = np.empty((nPairs, k), dtype=np.float64)
    cdef double[::1] rMeanView = np.empty(k, dtype=np.float64)
    cdef double[::1] rVarSumView = np.empty(k, dtype=np.float64)
    cdef double[::1] covSumView = np.empty(k, dtype=np.float64)
    with nogil:
        _disjointPairShrinkageC(
            zView, activeIdxView, subIdxView, stSubView, centersView, smLogVView,
            invGView, invGLevView, wActView, k, priorDf,
            countsView, vLocView, rMeanView, rVarSumView, dabMeanView, rowSumView, covSumView,
            wStrataView,
        )

    stratumDfVec = np.empty(k, dtype=np.float64)
    for s in range(k):
        stratumDfVec[s] = (
            float(mAct - 1) / float(wStrataVec[s])
            if float(wStrataVec[s]) > 1.0e-12
            else np.inf
        )

    needStratumIdx = scoreModeCode == _SCORE_MODE_STUDENT_T_PROBIT
    if needStratumIdx:
        stratumIdxVec = np.empty(n, dtype=np.int32)
        stratumIdxView = stratumIdxVec
        stratumIdxPtr = &stratumIdxView[0]
    else:
        stratumIdxPtr = NULL

    # step 4: single-pass GLS scoring for moderated variances, means, SEs, and scores
    cdef int writeStabilized = 1 if scoreModeCode == _SCORE_MODE_STABILIZED else 0
    with nogil:
        _fusedGlsScorePassC(
            zView, activeIdxView, innerView, centersView, smLogVView,
            invGView, invGLevView, wActView, wStrataView, vLocView,
            minEff, writeStabilized, stratumIdxPtr,
            meanView, seView, priorVarView, modVarView, scoresView,
        )

    # step 4b: estimate shared background variance and apply random-effects / Student-t scoring
    tauBgSq, bgCut = _estimateBgSharedVar(meanVec[subIdxVec], seVec[subIdxVec])
    if scoreModeCode != _SCORE_MODE_STABILIZED:
        stratumDfView = stratumDfVec
        with nogil:
            _applyGlsScoreTransformC(
                meanView,
                seView,
                stratumIdxPtr,
                stratumDfView,
                tauBgSq,
                minEff,
                scoreModeCode,
                scoresView,
            )

    # step 5a: evaluate smoothed per-replicate variance curves at background x = 0
    bgVarActVec = np.empty(mAct, dtype=np.float64)
    cdef double[::1] bgVarActView = bgVarActVec
    cdef int bgLeftIdx = 0, bgRightIdx = 0
    cdef double bgFrac = 0.0, bgLogV, bgVVal
    with nogil:
        _interpBracketC(centersView, k, 0.0, &bgLeftIdx, &bgRightIdx, &bgFrac)
        for a in range(mAct):
            bgLogV = smLogVView[a, bgLeftIdx] + bgFrac * (
                smLogVView[a, bgRightIdx] - smLogVView[a, bgLeftIdx]
            )
            bgVVal = exp(bgLogV)
            bgVarActView[a] = bgVVal if bgVVal > 1.0e-5 else 1.0e-5

    bgAutocorrVec = np.zeros(maxLag, dtype=np.float64)
    cdef double[::1] bgAutocorrView
    cdef double[::1] acInvSdView
    cdef double[::1] acRMeanView
    cdef double[::1] acSxxView
    cdef double[::1] acSyyView
    cdef double[::1] acSxyView
    cdef double[::1] acPairCntView
    cdef const unsigned char[::1] maskU8View
    cdef const unsigned char *maskPtr = NULL

    # step 5b: estimate background residual autocorrelation on loci below Q70
    if maxLag > 0:
        if maskU8Vec is not None and nMaskValid >= 128:
            maskU8View = maskU8Vec
            maskPtr = &maskU8View[0]
        bgAutocorrView = bgAutocorrVec
        acInvSdView = np.empty(mAct, dtype=np.float64)
        acRMeanView = np.empty(mAct, dtype=np.float64)
        acSxxView = np.empty(maxLag, dtype=np.float64)
        acSyyView = np.empty(maxLag, dtype=np.float64)
        acSxyView = np.empty(maxLag, dtype=np.float64)
        acPairCntView = np.empty(maxLag, dtype=np.float64)
        with nogil:
            _bgResidualAutocorrC(
                zView, activeIdxView, maskPtr, meanView, bgVarActView,
                bgCut, maxLag, maxFitLoci,
                acInvSdView, acRMeanView, acSxxView, acSyyView, acSxyView,
                acPairCntView, bgAutocorrView,
            )

    gammaFullVec = np.full(m, np.inf, dtype=np.float64)
    wFullVec = np.zeros(m, dtype=np.float64)
    bgVarFullVec = np.full(m, np.inf, dtype=np.float64)
    gammaFullVec[activeIdxVec] = gammaActVec
    wFullVec[activeIdxVec] = wActVec
    bgVarFullVec[activeIdxVec] = bgVarActVec

    return {
        "scores": scoresVec,
        "mean": meanVec,
        "standard_error": seVec,
        "prior_variance": priorVarVec,
        "moderated_variance": modVarVec,
        "z_scores": scoresVec,
        "sample_scales": gammaFullVec,
        "sample_weights": wFullVec,
        "shrinkage_weights": wStrataVec,
        "stratumDf": stratumDfVec,
        "bgSharedVar": float(tauBgSq),
        "scoreMode": scoreModeName,
        "dead_replicates": deadMaskArr,
        "bgReplicateVarVec": bgVarFullVec,
        "bgResidualAutocorrVec": bgAutocorrVec,
    }
