# cython: language_level=3
# cython: boundscheck=False
# cython: wraparound=False
# cython: cdivision=True
# cython: initializedcheck=False

"""Distribution-free moderated variance and plug-in GLS signal estimation"""

from libc.math cimport erfc, exp, expm1, fabs, isfinite, lgamma, log, log1p, sqrt
from libc.stddef cimport size_t
from libc.stdint cimport int64_t, uint8_t
from libc.string cimport memcpy

import itertools
import numpy as np

from ._cChecking cimport (
    checkContig1dF64C,
    checkContig2dF64C,
    checkFiniteF64C,
    checkNonNegFiniteF64C,
    checkPosFiniteF64C,
    checkPosIntC,
    checkValidMaskU8C,
)
from ._cOrderStats cimport (
    medianFromSorted,
    medianInPlace,
    quantileInPlace,
    quantilesSortedInPlace,
)
from ._cDeadLoci cimport DEAD_LOCI_MIN_VALID, detectDeadLoci2d
from .constants import (
    _DEFAULT_ACF_MAX_LAG_BP,
    _DEFAULT_SCORE_COMPOSITE_THRESHOLD,
    _DEFAULT_SCORE_COMPOSITE_WEIGHTS,
    _DEFAULT_SCORE_MODE,
    _DEFAULT_SCORE_PROB_THRESHOLD,
    _DEFAULT_SCORE_SHOT_NOISE,
    _VALID_SCORE_MODES,
)

cdef int _SCORE_MODE_WALD = 0
cdef int _SCORE_MODE_STUDENT = 1
cdef int _SCORE_MODE_COMPOSITE = 2
cdef int _SCORE_MODE_PROB = 3

cdef double _LOG_2 = 0.6931471805599453
cdef double _LOG_SQRT_PI = 0.5723649429247001
cdef double _LOG_SQRT_2PI = 0.9189385332046727
cdef double _SQRT_2PI = 2.5066282746310002
cdef double _SQRT_HALF = 0.7071067811865476
cdef double _PI = 3.141592653589793
cdef double _FOUR_PI = 12.566370614359172

# min biological variance fraction retained after shot-noise subtraction
cdef double _MIN_BIO_VAR_FRAC = 0.05

# max (vRaw / vBio)^2 log-variance scale at _MIN_BIO_VAR_FRAC
cdef double _MAX_BIO_LOGVAR_SCALE_SQ = (1.0 / _MIN_BIO_VAR_FRAC) * (1.0 / _MIN_BIO_VAR_FRAC)

# min biological variance fraction to include a cell in curve fits
cdef double _MIN_BIO_ELIGIBLE_FRAC = 0.10

# min stratum count for log-variance estimation
cdef double _MIN_LOGVAR_STRATUM_COUNT = 8.0

# lower stratum fraction used for shot-noise slope fit
cdef double _SHOT_NOISE_STRATUM_FRAC = 0.75

# max fraction of median(vRaw / tBar) for alphaHat
cdef double _SHOT_NOISE_ALPHA_CAP_FRAC = 0.85

# symmetric bounds on normalized replicate variance scales
cdef double _MAX_REPLICATE_SCALE = 50.0
cdef double _MIN_REPLICATE_SCALE = 1.0 / _MAX_REPLICATE_SCALE


cdef inline double _betalnHalfC(double a) noexcept nogil:
    """Compute log B(a, 1/2).

    See ref: Abramowitz and Stegun (1964), Eqs. 6.1.40 and 6.2.2, pp. 257–258 (log-gamma expansion and beta identity)
    """
    cdef double invA, invA2
    # use Stirling series for large a to avoid cancellation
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
    """Evaluate the continued fraction for the incomplete beta function.

    See ref: Abramowitz and Stegun, 1964: Eq. 26.5.8 (Incomplete beta continued fraction)
    """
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
    """Compute log Phi(-z) and the Mills ratio Phi(-z) / phi(z) for z >= 0.

    See ref: Abramowitz and Stegun, 1964: Eq. 26.2.14 (Normal tail continued fraction)
    """
    cdef double sf, logSf, cf
    cdef int k
    if z <= 25.0:
        sf = 0.5 * erfc(z * _SQRT_HALF)
        logSf = log(sf)
        logSfOut[0] = logSf
        millsOut[0] = exp(logSf + 0.5 * z * z + _LOG_SQRT_2PI)
        return
    # evaluate Laplace continued fraction for R(z) = Phi(-z) / phi(z)
    cf = 0.0
    for k in range(30, 0, -1):
        cf = <double>k / (z + cf)
    millsOut[0] = 1.0 / (z + cf)
    logSfOut[0] = -0.5 * z * z - _LOG_SQRT_2PI + log(millsOut[0])


cdef inline double _negNdtriExpC(double logP) noexcept nogil:
    """Invert log Phi(-z) = logP for z >= 0.

    See ref: Press et al., 2007: Eq. 9.4.10 (Halley's method)
    """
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

    # refine z solving log Phi(-z) = logP via Halley steps
    for it in range(12):
        _normLogSfAndMillsC(z, &logSf, &mills)
        fVal = logSf - logP
        fpVal = -1.0 / mills
        ratio = (1.0 / mills) - z
        # halley: f' - f f'' / (2 f'), ratio = f'' / f'
        denom = fpVal - 0.5 * fVal * ratio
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


cdef inline double _studentTAbsLogSfC(double t, double nuEff) noexcept nogil:
    """Compute the log upper-tail probability of Student's t distribution for t >= 0.

    See ref: Abramowitz and Stegun, 1964: Eq. 26.7.1 (Student's t probability integral)
    """
    cdef double t2, a, u, x, omx, bln, cf, logIb, ib
    if t > 1.0e150:
        a = 0.5 * nuEff
        bln = _betalnHalfC(a)
        return -_LOG_2 - a * (2.0 * log(t) - log(nuEff)) - log(a) - bln
    t2 = t * t
    u = t2 / nuEff
    a = 0.5 * nuEff
    x = 1.0 / (1.0 + u)
    bln = _betalnHalfC(a)
    if u >= 1.5 / (a + 1.0):
        cf = _betacfC(a, 0.5, x)
        return (
            -_LOG_2
            - (a + 0.5) * log1p(u)
            + 0.5 * log(u)
            - log(a)
            - bln
            + log(cf)
        )
    # reflect incomplete beta so 1 - x stays in fast CF region
    omx = u / (1.0 + u)
    cf = _betacfC(0.5, a, omx)
    logIb = 0.5 * log(omx) - a * log1p(u) + _LOG_2 - bln + log(cf)
    ib = exp(logIb)
    if ib >= 1.0:
        ib = 1.0 - 1.0e-16
    return -_LOG_2 + log1p(-ib)


cdef inline double _studentTProbitC(double zVal, double nuEff) noexcept nogil:
    """Map a Student's t statistic to a normal z-score.

    See ref: Abramowitz and Stegun (1964), Eq. 26.7.5, p. 949 (second-order series reversion from t to z)
    """
    cdef double sign, t, t2, u, invNu, logSf
    if not isfinite(zVal):
        return zVal
    if zVal == 0.0:
        return 0.0
    if nuEff <= 0.0 or nuEff >= 1.0e12 or not isfinite(nuEff):
        return zVal
    sign = 1.0 if zVal > 0.0 else -1.0
    t = fabs(zVal)
    # use Cornish-Fisher expansion for large df
    if t <= 1.0e150 and nuEff >= 1.0e5:
        t2 = t * t
        u = t2 / nuEff
        if u <= 1.0e-4:
            invNu = 1.0 / nuEff
            return sign * (
                t
                - t * (t2 + 1.0) * (0.25 * invNu)
                + t * (13.0 * t2 * t2 + 8.0 * t2 + 3.0) * (invNu * invNu / 96.0)
            )
    logSf = _studentTAbsLogSfC(t, nuEff)
    return sign * _negNdtriExpC(logSf)


cdef inline double _studentTCdfC(double zVal, double nuEff) noexcept nogil:
    """Compute the CDF of Student's t distribution.

    See ref: Abramowitz and Stegun (1964), Eq. 26.7.5, p. 949 (second-order series reversion from t to z)
    """
    cdef double sign, t, t2, u, invNu, zEq, logSf, pVal
    if not isfinite(zVal):
        if zVal > 0.0:
            return 1.0
        if zVal < 0.0:
            return 0.0
        return zVal
    if zVal == 0.0:
        return 0.5
    if nuEff <= 0.0 or nuEff >= 1.0e12 or not isfinite(nuEff):
        return 0.5 * erfc(-zVal * _SQRT_HALF)
    sign = 1.0 if zVal > 0.0 else -1.0
    t = fabs(zVal)
    if t <= 1.0e150 and nuEff >= 1.0e5:
        t2 = t * t
        u = t2 / nuEff
        if u <= 1.0e-4:
            invNu = 1.0 / nuEff
            zEq = sign * (
                t
                - t * (t2 + 1.0) * (0.25 * invNu)
                + t * (13.0 * t2 * t2 + 8.0 * t2 + 3.0) * (invNu * invNu / 96.0)
            )
            return 0.5 * erfc(-zEq * _SQRT_HALF)
    logSf = _studentTAbsLogSfC(t, nuEff)
    # use -expm1(logSf) on upper tail near 1
    pVal = -expm1(logSf) if zVal > 0.0 else exp(logSf)
    if pVal < 0.0:
        return 0.0
    if pVal > 1.0:
        return 1.0
    return pVal


def _evalStudentTProbit(double zVal, double nuEff) -> float:
    return _studentTProbitC(zVal, nuEff)


def _evalStudentTCdf(double zVal, double nuEff) -> float:
    return _studentTCdfC(zVal, nuEff)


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
    """Flag flat or uncorrelated replicates in ``deadMaskVec``."""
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

    # compute sample SD and leave-one-out correlation in one pass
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

    medStd = medianInPlace(&sortBufVec[0], <size_t>m)
    if medStd <= 1.0e-6:
        return

    for j in range(m):
        sortBufVec[j] = looCorrVec[j]
    medCorr = medianInPlace(&sortBufVec[0], <size_t>m)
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
    """Compute weighted replicate means at indices in ``subIdxVec``."""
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


cdef void _quasiRemlScalesStratifiedC(
    const double[:, ::1] zMat,
    const long long[::1] activeIdxVec,
    const long long[::1] subIdxVec,
    const long long[::1] stSubVec,
    int k,
    double[::1] countsVec,
    long long[::1] infoPosVec,
    double[:, ::1] e2SumMat,
    double[::1] qSumVec,
    double[::1] ratioSumVec,
    double[::1] invGVec,
    double[::1] gammaNewVec,
    double[::1] gammaActVec,
    double[::1] wActVec,
    int maxIter,
    double tol,
) noexcept nogil:
    """Estimate relative replicate scales via stratified quasi-REML.

    See ref: McCullagh and Nelder, 1989: Section 10.5.2 (Adjustment for degrees of freedom)
    See ref: Ritchie et al. (2006), Eq. (5) (arrayWeights variance model), doi:10.1186/1471-2105-7-261
    """
    cdef int mAct = <int>activeIdxVec.shape[0]
    cdef Py_ssize_t nSub = subIdxVec.shape[0]
    cdef Py_ssize_t nInfo = 0, u, t, idx
    cdef int a, s, it
    cdef double invGSum, xVal, diff, e2Val, qVal, qBarS, omegaS, omegaUsed
    cdef double lev, logMean, geoScale, relDiff, maxDiff, val, zMin, zMax, zVal, minCnt

    if mAct <= 2 or nSub <= 0 or k <= 0:
        for a in range(mAct):
            gammaActVec[a] = 1.0
            wActVec[a] = 1.0 / <double>mAct
        return

    for a in range(mAct):
        gammaActVec[a] = 1.0

    # count and sum over the same informative loci
    for s in range(k):
        countsVec[s] = 0.0
    for t in range(nSub):
        idx = subIdxVec[t]
        zMin = zMat[activeIdxVec[0], idx]
        zMax = zMin
        for a in range(1, mAct):
            zVal = zMat[activeIdxVec[a], idx]
            if zVal < zMin:
                zMin = zVal
            elif zVal > zMax:
                zMax = zVal
        if zMax - zMin > 1.0e-8:
            s = <int>stSubVec[t]
            countsVec[s] += 1.0
            infoPosVec[nInfo] = t
            nInfo += 1

    if nInfo == 0:
        for a in range(mAct):
            gammaActVec[a] = 1.0
            wActVec[a] = 1.0 / <double>mAct
        return

    minCnt = 16.0
    omegaUsed = 0.0
    for s in range(k):
        if countsVec[s] >= minCnt:
            omegaUsed += 1.0
    if omegaUsed <= 0.0:
        minCnt = 1.0

    for it in range(maxIter):
        invGSum = 0.0
        for a in range(mAct):
            invGVec[a] = 1.0 / gammaActVec[a]
            invGSum += invGVec[a]
        for a in range(mAct):
            wActVec[a] = invGVec[a] / invGSum

        for s in range(k):
            qSumVec[s] = 0.0
            for a in range(mAct):
                e2SumMat[a, s] = 0.0

        for u in range(nInfo):
            t = infoPosVec[u]
            idx = subIdxVec[t]
            s = <int>stSubVec[t]
            xVal = 0.0
            for a in range(mAct):
                xVal += wActVec[a] * zMat[activeIdxVec[a], idx]
            qVal = 0.0
            for a in range(mAct):
                diff = zMat[activeIdxVec[a], idx] - xVal
                e2Val = diff * diff
                e2SumMat[a, s] += e2Val
                qVal += invGVec[a] * e2Val
            qSumVec[s] += qVal

        # sum across strata with weights omega_s = |s|_info
        for a in range(mAct):
            ratioSumVec[a] = 0.0
        omegaUsed = 0.0
        for s in range(k):
            if countsVec[s] < minCnt:
                continue
            qBarS = qSumVec[s] / (countsVec[s] * <double>(mAct - 1))
            if qBarS <= 1.0e-30 or not isfinite(qBarS):
                continue
            omegaS = countsVec[s]
            omegaUsed += omegaS
            for a in range(mAct):
                ratioSumVec[a] += omegaS * ((e2SumMat[a, s] / countsVec[s]) / qBarS)
        if omegaUsed <= 0.0:
            break

        logMean = 0.0
        for a in range(mAct):
            lev = 1.0 - wActVec[a]
            if lev < 1.0e-3:
                lev = 1.0e-3
            val = (ratioSumVec[a] / omegaUsed) / lev
            if val < 1.0e-4:
                val = 1.0e-4
            gammaNewVec[a] = val
            logMean += log(val)

        # normalize geometric mean to 1 and bound replicate scales
        geoScale = exp(logMean / <double>mAct)
        logMean = 0.0
        for a in range(mAct):
            val = gammaNewVec[a] / geoScale
            if val < _MIN_REPLICATE_SCALE:
                val = _MIN_REPLICATE_SCALE
            elif val > _MAX_REPLICATE_SCALE:
                val = _MAX_REPLICATE_SCALE
            gammaNewVec[a] = val
            logMean += log(val)

        geoScale = exp(logMean / <double>mAct)
        maxDiff = 0.0
        for a in range(mAct):
            val = gammaNewVec[a] / geoScale
            relDiff = fabs(log(val) - log(gammaActVec[a]))
            if relDiff > maxDiff:
                maxDiff = relDiff
            gammaActVec[a] = val

        if maxDiff < tol:
            break

    invGSum = 0.0
    for a in range(mAct):
        invGVec[a] = 1.0 / gammaActVec[a]
        invGSum += invGVec[a]
    for a in range(mAct):
        wActVec[a] = invGVec[a] / invGSum


cdef inline double _shotNoiseVarC(
    double lHat,
    double sMult,
    const double *lkRow,
) noexcept nogil:
    cdef double yHat, lam, p, m1, m2, d, v
    cdef int kCount
    if lHat <= 0.0 or sMult <= 0.0:
        return 0.0
    yHat = exp(lHat * _LOG_2) - 1.0
    if yHat <= 0.0:
        return 0.0
    lam = yHat / sMult
    # switch to first-order delta approximation above lambda = 28 where error is under 5%
    if lam >= 28.0:
        return (sMult * yHat) / ((_LOG_2 * _LOG_2) * (yHat + 1.0) * (yHat + 1.0))
    p = exp(-lam)
    m1 = 0.0
    m2 = 0.0
    for kCount in range(85):
        d = lkRow[kCount] - lHat
        m1 += p * d
        m2 += p * d * d
        if <double>kCount > lam and p < 1.0e-13:
            break
        p *= lam / <double>(kCount + 1)
    v = m2 - m1 * m1
    return v if v > 0.0 else 0.0


cdef void _fitStratumLogVarPooledC(
    const double[:, ::1] zMat,
    const long long[::1] activeIdxVec,
    const long long[::1] subIdxVec,
    const long long[::1] stSubVec,
    const double[::1] xSubVec,
    int k,
    const double[::1] gammaActVec,
    const double[::1] wActVec,
    int useShotNoise,
    const double[:, ::1] baselinesMat,
    const double[::1] sMultVec,
    const double[:, ::1] lkTableMat,
    double[::1] countsVec,
    unsigned char[::1] validG0Vec,
    double[:, ::1] wLocMat,
    double[:, ::1] diffSumMat,
    double[:, ::1] diffBarMat,
    double[:, ::1] e2SumMat,
    double[:, ::1] e4SumMat,
    double[::1] e2TotVec,
    double[:, ::1] tBarMat,
    double[:, ::1] vRawMat,
    double[:, ::1] vBioMat,
    double[:, ::1] varLogMat,
    double[:, ::1] pMat,
    double[:, ::1] varDRawMat,
    double[:, ::1] dRawMat,
    double[:, ::1] dSmMat,
    double[:, ::1] varDSmMat,
    double[::1] g0RawVec,
    double[::1] g0SmVec,
    double[::1] g0TmpVec,
    double[::1] logGVec,
    double[::1] wTildeVec,
    double[::1] gammaBioVec,
    double[::1] alphaBufVec,
    double[:, ::1] smLogVMat,
    double *alphaOutPtr,
) noexcept nogil:
    """Fit log-variance curves across strata for each replicate."""
    cdef int mAct = <int>activeIdxVec.shape[0]
    cdef Py_ssize_t nSub = subIdxVec.shape[0]
    cdef int a, s, r, sLowMax, nValid, nAlphaCells, leftIdx, rightIdx, nIter = 6
    cdef int nAboveFloor, nQualifying, okBioScales
    cdef Py_ssize_t t, idx
    cdef double xLoc, xGlob, diff, dCent, e2Val, lev, meanE2, meanE2Plain, varE2, relVar, relMin
    cdef double lambdaS, wNew, vRaw, vFloor, lHat, tVal, alphaHat, alphaCap, globVar, floorMinRaw
    cdef double tMean, vMean, numSlope, denSlope, dt, dv, logGSum, geoScale, ratio, scaleSq
    cdef double pSumS, pSumA, logGMean, wCellSum, sumW2Var, vdVal, uCell, numTau, denTauSum, denTau
    cdef double tauDeltaSq, deltaHat, invV, invVSum, vTot, vBioFloor, maxDw, dw

    vFloor = 1.0e-5
    for s in range(k):
        validG0Vec[s] = 0
        for a in range(mAct):
            wLocMat[a, s] = wActVec[a]
            tBarMat[a, s] = 0.0
            diffBarMat[a, s] = 0.0
    for a in range(mAct):
        gammaBioVec[a] = gammaActVec[a]
    alphaHat = 0.0

    # damp local-GLS weights to remove (1 - w_a) leverage bias
    for r in range(nIter):
        for s in range(k):
            countsVec[s] = 0.0
            for a in range(mAct):
                diffSumMat[a, s] = 0.0
                e2SumMat[a, s] = 0.0
                e4SumMat[a, s] = 0.0
        for a in range(mAct):
            e2TotVec[a] = 0.0

        # pass 1: compute stratum counts, residual means, and shot-noise means
        for t in range(nSub):
            idx = subIdxVec[t]
            s = <int>stSubVec[t]
            countsVec[s] += 1.0
            xLoc = 0.0
            for a in range(mAct):
                xLoc += wLocMat[a, s] * zMat[activeIdxVec[a], idx]
            for a in range(mAct):
                diff = zMat[activeIdxVec[a], idx] - xLoc
                diffSumMat[a, s] += diff
                e2TotVec[a] += diff * diff
            if useShotNoise != 0 and r == 0:
                xGlob = xSubVec[t]
                for a in range(mAct):
                    lHat = baselinesMat[activeIdxVec[a], idx] + xGlob
                    tVal = _shotNoiseVarC(lHat, sMultVec[activeIdxVec[a]], &lkTableMat[a, 0])
                    tBarMat[a, s] += tVal

        for s in range(k):
            if countsVec[s] >= _MIN_LOGVAR_STRATUM_COUNT:
                for a in range(mAct):
                    diffBarMat[a, s] = diffSumMat[a, s] / countsVec[s]
            else:
                for a in range(mAct):
                    diffBarMat[a, s] = 0.0
            if useShotNoise != 0 and r == 0 and countsVec[s] > 0.0:
                for a in range(mAct):
                    tBarMat[a, s] /= countsVec[s]

        # pass 2: sum centered second and fourth moments per stratum
        for t in range(nSub):
            idx = subIdxVec[t]
            s = <int>stSubVec[t]
            if countsVec[s] < _MIN_LOGVAR_STRATUM_COUNT:
                continue
            xLoc = 0.0
            for a in range(mAct):
                xLoc += wLocMat[a, s] * zMat[activeIdxVec[a], idx]
            for a in range(mAct):
                dCent = (zMat[activeIdxVec[a], idx] - xLoc) - diffBarMat[a, s]
                e2Val = dCent * dCent
                e2SumMat[a, s] += e2Val
                e4SumMat[a, s] += e2Val * e2Val

        maxDw = 0.0
        for s in range(k):
            if countsVec[s] >= _MIN_LOGVAR_STRATUM_COUNT:
                invVSum = 0.0
                for a in range(mAct):
                    lev = 1.0 - wLocMat[a, s]
                    if lev < 1.0e-3:
                        lev = 1.0e-3
                    meanE2 = e2SumMat[a, s] / (countsVec[s] - 1.0)
                    meanE2Plain = e2SumMat[a, s] / countsVec[s]
                    vRaw = meanE2 / lev
                    varE2 = (e4SumMat[a, s] / countsVec[s]) - (meanE2Plain * meanE2Plain)
                    if varE2 < 0.0:
                        varE2 = 0.0
                    if meanE2Plain > 1.0e-12:
                        relVar = varE2 / (countsVec[s] * meanE2Plain * meanE2Plain)
                    else:
                        relVar = 2.0 / countsVec[s]
                    relMin = 2.0 / (countsVec[s] - 1.0 if countsVec[s] > 1.0 else 1.0)
                    if relVar < relMin:
                        relVar = relMin
                    elif relVar > 20.0 / countsVec[s]:
                        relVar = 20.0 / countsVec[s]
                    varLogMat[a, s] = relVar
                    vRawMat[a, s] = vRaw if vRaw > vFloor else vFloor
                    invVSum += 1.0 / vRawMat[a, s]
                lambdaS = countsVec[s] / (countsVec[s] + 64.0)
                for a in range(mAct):
                    invV = (1.0 / vRawMat[a, s]) / invVSum
                    wNew = lambdaS * invV + (1.0 - lambdaS) * wActVec[a]
                    dw = fabs(wNew - wLocMat[a, s])
                    if dw > maxDw:
                        maxDw = dw
                    wLocMat[a, s] = wNew
            else:
                for a in range(mAct):
                    lev = 1.0 - wActVec[a]
                    if lev < 1.0e-3:
                        lev = 1.0e-3
                    vRaw = (e2TotVec[a] / <double>nSub) / lev if nSub > 0 else vFloor
                    varLogMat[a, s] = 1.0e6
                    vRawMat[a, s] = vRaw if vRaw > vFloor else vFloor

        if maxDw < 1.0e-4:
            break

    # exclude zero-tied cells using variance-scaled threshold
    if nSub > 0:
        for a in range(mAct):
            lev = 1.0 - wActVec[a]
            if lev < 1.0e-3:
                lev = 1.0e-3
            logGVec[a] = (e2TotVec[a] / <double>nSub) / lev
        globVar = medianInPlace(&logGVec[0], <size_t>mAct)
    else:
        globVar = 0.0
    floorMinRaw = 0.01 * globVar
    if floorMinRaw < 1.0e-5:
        floorMinRaw = 1.0e-5

    # FFR: We fit the shot-noise _slope_ on lower strata
    # ... This is discretionary and based on empirical observation,
    # ... but before changing it, note that observed variance
    # ... in upper strata may be due to biological variation more than
    # ... shot noise
    if useShotNoise != 0:
        sLowMax = <int>(_SHOT_NOISE_STRATUM_FRAC * <double>k)
        if sLowMax >= k:
            sLowMax = k - 1
        numSlope = 0.0
        denSlope = 0.0
        nAlphaCells = 0

        # sum centered slope terms and ratio bounds
        for s in range(sLowMax + 1):
            if countsVec[s] < _MIN_LOGVAR_STRATUM_COUNT:
                continue
            tMean = 0.0
            vMean = 0.0
            for a in range(mAct):
                tMean += tBarMat[a, s]
                vMean += vRawMat[a, s]
                if tBarMat[a, s] > 1.0e-6:
                    alphaBufVec[nAlphaCells] = vRawMat[a, s] / tBarMat[a, s]
                    nAlphaCells += 1
            tMean /= <double>mAct
            vMean /= <double>mAct
            for a in range(mAct):
                dt = tBarMat[a, s] - tMean
                dv = vRawMat[a, s] - vMean
                numSlope += countsVec[s] * dt * dv
                denSlope += countsVec[s] * dt * dt
        if denSlope > 1.0e-8 * <double>nAlphaCells and nAlphaCells > 0:
            # bound alpha <= vRaw / tBar via median so single low cells do not force zero
            # retain >= 15% of vRaw in half of cells, above 5% floor and 10% threshold
            alphaCap = _SHOT_NOISE_ALPHA_CAP_FRAC * medianInPlace(&alphaBufVec[0], <size_t>nAlphaCells)
            alphaHat = numSlope / denSlope
            if alphaHat < 0.0:
                alphaHat = 0.0
            elif alphaHat > alphaCap:
                alphaHat = alphaCap
        else:
            alphaHat = 0.0

        for s in range(k):
            for a in range(mAct):
                vBioFloor = _MIN_BIO_VAR_FRAC * vRawMat[a, s]
                if vBioFloor < 1.0e-8:
                    vBioFloor = 1.0e-8
                vTot = vRawMat[a, s] - alphaHat * tBarMat[a, s]
                vBioMat[a, s] = vTot if vTot > vBioFloor else vBioFloor
                if countsVec[s] >= _MIN_LOGVAR_STRATUM_COUNT and alphaHat > 0.0:
                    ratio = vRawMat[a, s] / vBioMat[a, s]
                    scaleSq = ratio * ratio
                    if scaleSq > _MAX_BIO_LOGVAR_SCALE_SQ:
                        scaleSq = _MAX_BIO_LOGVAR_SCALE_SQ
                    varLogMat[a, s] *= scaleSq

        # estimate replicate scales gammaBioVec
        if alphaHat > 0.0:
            nQualifying = 0
            for s in range(k):
                nAboveFloor = 0
                for a in range(mAct):
                    if (
                        countsVec[s] >= _MIN_LOGVAR_STRATUM_COUNT
                        and vRawMat[a, s] > floorMinRaw
                        and vBioMat[a, s] > _MIN_BIO_ELIGIBLE_FRAC * vRawMat[a, s]
                    ):
                        pMat[a, s] = 1.0 / (varLogMat[a, s] if varLogMat[a, s] > 1.0e-8 else 1.0e-8)
                        nAboveFloor += 1
                    else:
                        pMat[a, s] = 0.0
                if nAboveFloor < 2:
                    for a in range(mAct):
                        pMat[a, s] = 0.0
                else:
                    nQualifying += 1

            okBioScales = 1 if nQualifying > 0 else 0
            if okBioScales != 0:
                for a in range(mAct):
                    pSumA = 0.0
                    for s in range(k):
                        pSumA += pMat[a, s]
                    if pSumA <= 0.0:
                        okBioScales = 0
                        break

            # fit two-way WLS g0_s + log(gamma_a) via block coordinate descent
            if okBioScales != 0:
                for a in range(mAct):
                    logGVec[a] = log(gammaActVec[a])
                for r in range(6):
                    for s in range(k):
                        pSumS = 0.0
                        g0TmpVec[s] = 0.0
                        for a in range(mAct):
                            pSumS += pMat[a, s]
                        if pSumS > 0.0:
                            for a in range(mAct):
                                # sum_a p_{a,s} (log v_{bio,a,s} - log gamma_a)
                                g0TmpVec[s] += pMat[a, s] * (log(vBioMat[a, s]) - logGVec[a])
                            g0TmpVec[s] /= pSumS
                    logGMean = 0.0
                    for a in range(mAct):
                        pSumA = 0.0
                        vTot = 0.0
                        for s in range(k):
                            if pMat[a, s] > 0.0:
                                pSumA += pMat[a, s]
                                vTot += pMat[a, s] * (log(vBioMat[a, s]) - g0TmpVec[s])
                        logGVec[a] = vTot / pSumA
                        logGMean += logGVec[a]
                    logGMean /= <double>mAct
                    for a in range(mAct):
                        logGVec[a] -= logGMean

                logGSum = 0.0
                for a in range(mAct):
                    vTot = exp(logGVec[a])
                    if vTot < _MIN_REPLICATE_SCALE:
                        vTot = _MIN_REPLICATE_SCALE
                    elif vTot > _MAX_REPLICATE_SCALE:
                        vTot = _MAX_REPLICATE_SCALE
                    gammaBioVec[a] = vTot
                    logGSum += log(vTot)
                geoScale = exp(logGSum / <double>mAct)
                for a in range(mAct):
                    gammaBioVec[a] /= geoScale
            else:
                for a in range(mAct):
                    gammaBioVec[a] = gammaActVec[a]
        else:
            for a in range(mAct):
                gammaBioVec[a] = gammaActVec[a]
    else:
        alphaHat = 0.0
        for s in range(k):
            for a in range(mAct):
                vBioMat[a, s] = vRawMat[a, s]
        for a in range(mAct):
            gammaBioVec[a] = gammaActVec[a]

    # pool log-variance curve g0 across cells above floor
    nValid = 0
    for s in range(k):
        if countsVec[s] >= _MIN_LOGVAR_STRATUM_COUNT:
            wCellSum = 0.0
            for a in range(mAct):
                if vRawMat[a, s] > floorMinRaw and vBioMat[a, s] > _MIN_BIO_ELIGIBLE_FRAC * vRawMat[a, s]:
                    wTildeVec[a] = 1.0 / (varLogMat[a, s] if varLogMat[a, s] > 1.0e-8 else 1.0e-8)
                    wCellSum += wTildeVec[a]
                else:
                    wTildeVec[a] = 0.0
            if wCellSum > 0.0:
                validG0Vec[s] = 1
                nValid += 1
                vTot = 0.0
                sumW2Var = 0.0
                for a in range(mAct):
                    wTildeVec[a] /= wCellSum
                    vTot += wTildeVec[a] * (log(vBioMat[a, s]) - log(gammaBioVec[a]))
                    sumW2Var += wTildeVec[a] * wTildeVec[a] * varLogMat[a, s]
                g0RawVec[s] = vTot
                for a in range(mAct):
                    vdVal = (1.0 - 2.0 * wTildeVec[a]) * varLogMat[a, s] + sumW2Var
                    varDRawMat[a, s] = vdVal if vdVal > 0.0 else 0.0
            else:
                # keep zero-atom strata at vFloor
                nAboveFloor = 0
                if countsVec[s] >= 0.35 * <double>nSub:
                    for a in range(mAct):
                        if vBioMat[a, s] > _MIN_BIO_ELIGIBLE_FRAC * vRawMat[a, s]:
                            nAboveFloor += 1
                if nAboveFloor >= 2:
                    validG0Vec[s] = 2
                    nValid += 1
                    vTot = 0.0
                    for a in range(mAct):
                        if vBioMat[a, s] > _MIN_BIO_ELIGIBLE_FRAC * vRawMat[a, s]:
                            vTot += log(vBioMat[a, s]) - log(gammaBioVec[a])
                        varDRawMat[a, s] = 0.0
                    g0RawVec[s] = vTot / <double>nAboveFloor
                else:
                    validG0Vec[s] = 0
                    g0RawVec[s] = 0.0
                    for a in range(mAct):
                        varDRawMat[a, s] = 0.0
        else:
            validG0Vec[s] = 0
            g0RawVec[s] = 0.0
            for a in range(mAct):
                varDRawMat[a, s] = 0.0

    # fill empty strata from the nearest stratum
    if nValid > 0 and nValid < k:
        for s in range(k):
            if validG0Vec[s] != 0:
                continue
            leftIdx = s - 1
            while leftIdx >= 0 and validG0Vec[leftIdx] == 0:
                leftIdx -= 1
            rightIdx = s + 1
            while rightIdx < k and validG0Vec[rightIdx] == 0:
                rightIdx += 1
            if leftIdx >= 0 and rightIdx < k:
                # copy nearest valid variance and tBarMat
                if (s - leftIdx) <= (rightIdx - s):
                    g0RawVec[s] = g0RawVec[leftIdx]
                    if useShotNoise != 0 and countsVec[s] < _MIN_LOGVAR_STRATUM_COUNT:
                        for a in range(mAct):
                            tBarMat[a, s] = tBarMat[a, leftIdx]
                else:
                    g0RawVec[s] = g0RawVec[rightIdx]
                    if useShotNoise != 0 and countsVec[s] < _MIN_LOGVAR_STRATUM_COUNT:
                        for a in range(mAct):
                            tBarMat[a, s] = tBarMat[a, rightIdx]
            elif leftIdx >= 0:
                g0RawVec[s] = g0RawVec[leftIdx]
                if useShotNoise != 0 and countsVec[s] < _MIN_LOGVAR_STRATUM_COUNT:
                    for a in range(mAct):
                        tBarMat[a, s] = tBarMat[a, leftIdx]
            elif rightIdx < k:
                g0RawVec[s] = g0RawVec[rightIdx]
                if useShotNoise != 0 and countsVec[s] < _MIN_LOGVAR_STRATUM_COUNT:
                    for a in range(mAct):
                        tBarMat[a, s] = tBarMat[a, rightIdx]
    elif nValid == 0:
        for s in range(k):
            vTot = 0.0
            for a in range(mAct):
                vTot += log(vBioMat[a, s]) - log(gammaBioVec[a])
            g0RawVec[s] = vTot / <double>mAct

    if k < 3:
        for s in range(k):
            g0SmVec[s] = g0RawVec[s]
    else:
        g0SmVec[0] = 0.75 * g0RawVec[0] + 0.25 * g0RawVec[1]
        for s in range(1, k - 1):
            g0SmVec[s] = 0.25 * g0RawVec[s - 1] + 0.50 * g0RawVec[s] + 0.25 * g0RawVec[s + 1]
        g0SmVec[k - 1] = 0.25 * g0RawVec[k - 2] + 0.75 * g0RawVec[k - 1]

    # smooth replicate deviations and update their variances
    for a in range(mAct):
        for s in range(k):
            if validG0Vec[s] == 1 and vRawMat[a, s] > floorMinRaw:
                dRawMat[a, s] = (log(vBioMat[a, s]) - log(gammaBioVec[a])) - g0RawVec[s]
            else:
                dRawMat[a, s] = 0.0

        if k < 3:
            for s in range(k):
                dSmMat[a, s] = dRawMat[a, s]
                varDSmMat[a, s] = varDRawMat[a, s]
        else:
            dSmMat[a, 0] = 0.75 * dRawMat[a, 0] + 0.25 * dRawMat[a, 1]
            varDSmMat[a, 0] = 0.5625 * varDRawMat[a, 0] + 0.0625 * varDRawMat[a, 1]
            for s in range(1, k - 1):
                dSmMat[a, s] = 0.25 * dRawMat[a, s - 1] + 0.50 * dRawMat[a, s] + 0.25 * dRawMat[a, s + 1]
                varDSmMat[a, s] = (
                    0.0625 * varDRawMat[a, s - 1] + 0.25 * varDRawMat[a, s] + 0.0625 * varDRawMat[a, s + 1]
                )
            dSmMat[a, k - 1] = 0.25 * dRawMat[a, k - 2] + 0.75 * dRawMat[a, k - 1]
            varDSmMat[a, k - 1] = 0.0625 * varDRawMat[a, k - 2] + 0.5625 * varDRawMat[a, k - 1]

    # compute EB dispersion over valid non-zero strata
    numTau = 0.0
    denTauSum = 0.0
    for s in range(k):
        if validG0Vec[s] != 1:
            continue
        for a in range(mAct):
            uCell = 1.0 / (varDSmMat[a, s] + 0.02)
            numTau += uCell * (dSmMat[a, s] * dSmMat[a, s] - varDSmMat[a, s])
            denTauSum += uCell
    if mAct >= 3 and denTauSum > 0.0:
        denTau = (<double>(mAct - 1) / <double>mAct) * denTauSum
        tauDeltaSq = numTau / denTau if denTau > 0.0 else 0.0
        if tauDeltaSq < 0.0:
            tauDeltaSq = 0.0
    else:
        tauDeltaSq = 0.0

    for s in range(k):
        for a in range(mAct):
            if validG0Vec[s] == 1 and tauDeltaSq > 0.0 and (tauDeltaSq + varDSmMat[a, s]) > 0.0:
                deltaHat = (tauDeltaSq / (tauDeltaSq + varDSmMat[a, s])) * dSmMat[a, s]
            else:
                deltaHat = 0.0
            smLogVMat[a, s] = log(gammaBioVec[a]) + g0SmVec[s] + deltaHat

    alphaOutPtr[0] = alphaHat


cdef void _splitHalfShrinkageC(
    const double[:, ::1] zMat,
    const long long[::1] activeIdxVec,
    const long long[::1] subIdxVec,
    const long long[::1] stSubVec,
    const double[::1] xSubVec,
    const double[::1] centersVec,
    const double[:, ::1] smLogVMat,
    const double[::1] invGVec,
    const double[::1] invGLevVec,
    const int[:, ::1] halfAIdxMat,
    const int[:, ::1] halfBIdxMat,
    int nSplits,
    int k,
    double fallbackDf,
    int useShotNoise,
    double alphaHat,
    const double[:, ::1] baselinesMat,
    const double[::1] sMultVec,
    const double[:, ::1] lkTableMat,
    double[::1] countsVec,
    double[::1] vLocVec,
    double[::1] invSAVec,
    double[::1] invSBVec,
    double[::1] eFloorAVec,
    double[::1] eFloorBVec,
    double[:, ::1] levAMat,
    double[:, ::1] levBMat,
    double[::1] d1Vec,
    double[::1] d2Vec,
    double[::1] rMeanVec,
    double[::1] rVarSumVec,
    double[:, ::1] meanAMat,
    double[:, ::1] meanBMat,
    double[:, ::1] covAccMat,
    double[::1] wStrataVec,
) noexcept nogil:
    r"""Choose how much each locus adjusts its variance estimate from its own replicates.

    At each locus, ``_fusedGlsScorePassC`` combines the observed variance ratio ``r``
    with the stratum curve via ``(1 - w) + w * r``. The weight ``w`` should be high
    when true noise differences between loci are large, and low when ``r`` varies
    mostly from replicate sampling noise.

    For each stratum, this routine estimates ``w`` as follows:

    1. Compute the full variance ratio ``r`` across active replicates and its
       variance across loci in the stratum.
    2. Split the replicates into two disjoint groups across ``nSplits`` partitions
       and compute separate variance ratios ``rA`` and ``rB`` on each group.
    3. Estimate the true locus-level variance component from the mean covariance
       between ``rA`` and ``rB``, since disjoint groups share the same locus noise
       while their replicate sampling errors are independent.
    4. Set ``w`` to that covariance divided by ``Var(r)``, bounded in
       ``[0, (mAct - 1) / (mAct - 1 + fallbackDf)]`` (using that upper bound
       directly when ``mAct < 4``).
    """
    cdef int mAct = <int>activeIdxVec.shape[0]
    cdef int mA = <int>halfAIdxMat.shape[1]
    cdef int mB = <int>halfBIdxMat.shape[1]
    cdef Py_ssize_t nSub = subIdxVec.shape[0]
    cdef int a, r, j, s, leftIdx, rightIdx
    cdef Py_ssize_t t, idx
    cdef double xVal, frac, logV, vVal, diff, cVal, d1Val, d2Val
    cdef double qVal, eqVal, rVal, dR, cnt, invCnt
    cdef double sCA, sCB, levVal, levSumA, levSumB, eFloorA, eFloorB
    cdef double sD1A, sD2A, sD1B, sD2B
    cdef double invSA, invSB, qA, eA, rA, qB, eB, rB, dA, dB
    cdef double dof, varR, covSumS, varTheta, wVal, d0Floor, wMax, vFloor, lHat, tVal

    vFloor = 1.0e-8 if (useShotNoise != 0 and alphaHat > 0.0) else 1.0e-5

    if mAct < 4 or nSplits < 1 or mA < 2 or mB < 2 or (mA + mB) != mAct:
        wVal = <double>(mAct - 1) / (<double>(mAct - 1) + (fallbackDf if fallbackDf > 1.0e-6 else 1.0e-6))
        for s in range(k):
            wStrataVec[s] = wVal
        return

    # compute half precision sums, leverage c_a * (1 - c_a / S), and floors
    for r in range(nSplits):
        sCA = 0.0
        for j in range(mA):
            sCA += invGVec[halfAIdxMat[r, j]]
        invSA = 1.0 / (sCA if sCA > 1.0e-12 else 1.0e-12)
        invSAVec[r] = invSA

        sCB = 0.0
        for j in range(mB):
            sCB += invGVec[halfBIdxMat[r, j]]
        invSB = 1.0 / (sCB if sCB > 1.0e-12 else 1.0e-12)
        invSBVec[r] = invSB

        levSumA = 0.0
        for j in range(mA):
            cVal = invGVec[halfAIdxMat[r, j]]
            levVal = cVal * (1.0 - cVal * invSA)
            if levVal < 0.0:
                levVal = 0.0
            levAMat[r, j] = levVal
            levSumA += levVal
        # scale floor by L_A / 2 for invG scale invariance
        eFloorA = 0.5 * levSumA * 1.0e-8
        eFloorAVec[r] = eFloorA if eFloorA > 1.0e-15 else 1.0e-15

        levSumB = 0.0
        for j in range(mB):
            cVal = invGVec[halfBIdxMat[r, j]]
            levVal = cVal * (1.0 - cVal * invSB)
            if levVal < 0.0:
                levVal = 0.0
            levBMat[r, j] = levVal
            levSumB += levVal
        eFloorB = 0.5 * levSumB * 1.0e-8
        eFloorBVec[r] = eFloorB if eFloorB > 1.0e-15 else 1.0e-15

    for s in range(k):
        countsVec[s] = 0.0
        rMeanVec[s] = 0.0
        rVarSumVec[s] = 0.0
        for r in range(nSplits):
            meanAMat[s, r] = 0.0
            meanBMat[s, r] = 0.0
            covAccMat[s, r] = 0.0

    # update Var(r_i | s) and Cov(r_{A,i}, r_{B,i} | s) via Welford pass
    for t in range(nSub):
        idx = subIdxVec[t]
        s = <int>stSubVec[t]
        countsVec[s] += 1.0
        cnt = countsVec[s]
        invCnt = 1.0 / cnt
        xVal = xSubVec[t]
        _interpBracketC(centersVec, k, xVal, &leftIdx, &rightIdx, &frac)

        qVal = 0.0
        eqVal = 0.0
        for a in range(mAct):
            logV = smLogVMat[a, leftIdx] + frac * (smLogVMat[a, rightIdx] - smLogVMat[a, leftIdx])
            vVal = exp(logV)
            if useShotNoise != 0 and alphaHat > 0.0:
                lHat = baselinesMat[activeIdxVec[a], idx] + xVal
                tVal = _shotNoiseVarC(lHat, sMultVec[activeIdxVec[a]], &lkTableMat[a, 0])
                vVal += alphaHat * tVal
            if vVal < vFloor:
                vVal = vFloor
            vLocVec[a] = vVal
            diff = zMat[activeIdxVec[a], idx] - xVal
            cVal = invGVec[a]
            d1Val = cVal * diff
            d2Val = d1Val * diff
            qVal += d2Val
            eqVal += invGLevVec[a] * vVal
            d1Vec[a] = d1Val
            d2Vec[a] = d2Val

        rVal = qVal / (eqVal if eqVal > 1.0e-8 else 1.0e-8)
        dR = rVal - rMeanVec[s]
        rMeanVec[s] += dR * invCnt
        rVarSumVec[s] += dR * (rVal - rMeanVec[s])

        # sum each half directly to avoid cancellation
        for r in range(nSplits):
            sD1A = 0.0
            sD2A = 0.0
            eA = 0.0
            for j in range(mA):
                a = halfAIdxMat[r, j]
                sD1A += d1Vec[a]
                sD2A += d2Vec[a]
                eA += levAMat[r, j] * vLocVec[a]

            sD1B = 0.0
            sD2B = 0.0
            eB = 0.0
            for j in range(mB):
                a = halfBIdxMat[r, j]
                sD1B += d1Vec[a]
                sD2B += d2Vec[a]
                eB += levBMat[r, j] * vLocVec[a]

            invSA = invSAVec[r]
            invSB = invSBVec[r]
            qA = sD2A - (sD1A * sD1A) * invSA
            if qA < 0.0:
                qA = 0.0
            eFloorA = eFloorAVec[r]
            rA = qA / (eA if eA > eFloorA else eFloorA)

            qB = sD2B - (sD1B * sD1B) * invSB
            if qB < 0.0:
                qB = 0.0
            eFloorB = eFloorBVec[r]
            rB = qB / (eB if eB > eFloorB else eFloorB)

            dA = rA - meanAMat[s, r]
            meanAMat[s, r] += dA * invCnt
            dB = rB - meanBMat[s, r]
            meanBMat[s, r] += dB * invCnt
            covAccMat[s, r] += dA * (rB - meanBMat[s, r])

    d0Floor = fallbackDf if fallbackDf > 1.0e-6 else 1.0e-6
    wMax = <double>(mAct - 1) / (<double>(mAct - 1) + d0Floor)

    for s in range(k):
        wStrataVec[s] = 0.0
        if countsVec[s] >= 32.0:
            dof = countsVec[s] - 1.0
            varR = rVarSumVec[s] / dof
            if varR > 1.0e-10:
                covSumS = 0.0
                for r in range(nSplits):
                    covSumS += covAccMat[s, r]
                varTheta = covSumS / (<double>nSplits * dof)
                if varTheta > 0.0:
                    wVal = varTheta / varR
                    # keep minimum prior df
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
    int useShotNoise,
    double alphaHat,
    const double[:, ::1] baselinesMat,
    const double[::1] sMultVec,
    const double[:, ::1] lkTableMat,
    double[::1] vLocVec,
    int *stratumIdxPtr,
    double[::1] meanVec,
    double[::1] seVec,
    int hasPostFloor,
    double effFloor,
    double[::1] meanPostVec,
    int hasSigmaLoc,
    double[:, ::1] sigmaLocMat,
) noexcept nogil:
    """Compute GLS means and standard errors at each locus.

    See ref: Dunn and Smyth (2018), Sections 2.5.2 and 2.5.4, Eqs. (2.19) and (2.20), pp. 44 and 47
    """
    cdef int mAct = <int>activeIdxVec.shape[0]
    cdef Py_ssize_t n = zMat.shape[1]
    cdef int k = <int>centersVec.shape[0]
    cdef int nInner = <int>innerVec.shape[0]
    cdef int a, s, leftIdx, rightIdx
    cdef Py_ssize_t i
    cdef double xVal, frac, logV, vVal, diff, qVal, eqVal, rVal, wLoc, theta
    cdef double sig2, prec, precSum, precZ, precDeficit, deficitVal, muVal, seVal
    cdef double vFloor, lHat, tVal

    vFloor = 1.0e-8 if (useShotNoise != 0 and alphaHat > 0.0) else 1.0e-5

    # score loci in one pass without (m, n) scratch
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
            if useShotNoise != 0 and alphaHat > 0.0:
                lHat = baselinesMat[activeIdxVec[a], i] + xVal
                tVal = _shotNoiseVarC(lHat, sMultVec[activeIdxVec[a]], &lkTableMat[a, 0])
                vVal += alphaHat * tVal
            if vVal < vFloor:
                vVal = vFloor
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
        precDeficit = 0.0
        for a in range(mAct):
            vVal = vLocVec[a]
            sig2 = theta * vVal
            if sig2 < vFloor:
                sig2 = vFloor
            if hasSigmaLoc != 0:
                sigmaLocMat[a, i] = sqrt(sig2)
            prec = 1.0 / sig2
            precSum += prec
            precZ += prec * zMat[activeIdxVec[a], i]
            if hasPostFloor != 0:
                deficitVal = effFloor - baselinesMat[activeIdxVec[a], i]
                if deficitVal > 0.0:
                    precDeficit += prec * deficitVal

        if precSum < 1.0e-8:
            precSum = 1.0e-8
        muVal = precZ / precSum
        seVal = sqrt(1.0 / precSum)

        meanVec[i] = muVal
        if hasPostFloor != 0:
            meanPostVec[i] = muVal - (precDeficit / precSum)
        seVec[i] = seVal
        if stratumIdxPtr != NULL:
            stratumIdxPtr[i] = s


cdef inline double _evalEffDfC(
    Py_ssize_t i,
    double seSq,
    const int *stratumIdxPtr,
    const double[::1] stratumDfVec,
    double tauBgSq,
) noexcept nogil:
    """Compute Welch-Satterthwaite effective degrees of freedom at locus ``i``.

    See ref: Casella and Berger, 2002: Example 7.2.3 (Satterthwaite approximation)
    """
    cdef int s = stratumIdxPtr[i] if stratumIdxPtr != NULL else 0
    cdef double nuS = stratumDfVec[s]
    cdef double ratio, scaleFactor, nuEff
    if nuS <= 0.0 or not isfinite(nuS):
        return -1.0
    ratio = tauBgSq / (seSq if seSq > 1.0e-15 else 1.0e-15)
    if ratio >= 1.0e6:
        return -1.0
    scaleFactor = 1.0 + ratio
    nuEff = nuS * scaleFactor * scaleFactor
    if nuEff >= 1.0e12 or not isfinite(nuEff):
        return -1.0
    return nuEff


cdef inline double _evalUnflooredScoreScalarC(
    Py_ssize_t i,
    const double[::1] meanUnflVec,
    const double[::1] seVec,
    const int *stratumIdxPtr,
    const double[::1] stratumDfVec,
    double tauBgSq,
    double minEff,
    int scoreModeCode,
) noexcept nogil:
    """Evaluate the Wald or Student-t z-score at locus ``i``."""
    cdef double diff, seVal, seSq, denom, zVal, nuEff

    diff = meanUnflVec[i] - minEff
    seVal = seVec[i]
    seSq = seVal * seVal
    denom = sqrt(seSq + tauBgSq)
    zVal = diff / (denom if denom > 1.0e-12 else 1.0e-12)
    if scoreModeCode == _SCORE_MODE_WALD:
        return zVal

    # compute Welch-Satterthwaite effective df from SE^2 and tauBgSq
    nuEff = _evalEffDfC(i, seSq, stratumIdxPtr, stratumDfVec, tauBgSq)
    return _studentTProbitC(zVal, nuEff)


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
    """Evaluate Wald or Student-t z-scores across all loci."""
    cdef Py_ssize_t n = meanVec.shape[0]
    cdef Py_ssize_t i

    for i in range(n):
        scoresVec[i] = _evalUnflooredScoreScalarC(
            i, meanVec, seVec, stratumIdxPtr, stratumDfVec, tauBgSq, minEff, scoreModeCode
        )


cdef void _applyGlsProbabilityScoreC(
    const double[::1] meanVec,
    const double[::1] seVec,
    const int *stratumIdxPtr,
    const double[::1] stratumDfVec,
    double tauBgSq,
    double probThresh,
    double[::1] scoresVec,
) noexcept nogil:
    """Compute tail probabilities above ``probThresh`` across all loci."""
    cdef Py_ssize_t n = meanVec.shape[0]
    cdef Py_ssize_t i
    cdef double diff, seVal, seSq, denom, tVal, nuEff

    for i in range(n):
        diff = meanVec[i] - probThresh
        seVal = seVec[i]
        seSq = seVal * seVal
        denom = sqrt(seSq + tauBgSq)
        tVal = diff / (denom if denom > 1.0e-12 else 1.0e-12)
        nuEff = _evalEffDfC(i, seSq, stratumIdxPtr, stratumDfVec, tauBgSq)
        scoresVec[i] = _studentTCdfC(tVal, nuEff)


cdef void _applyGlsCompositeScoreC(
    const double[::1] meanVec,
    const double[::1] seVec,
    const unsigned char *validMaskPtr,
    double c1,
    double c2,
    double c3,
    double tau,
    double[::1] scoresVec,
) noexcept nogil:
    """Compute composite scores combining mean, standard error, and local jumps."""
    cdef Py_ssize_t n = meanVec.shape[0]
    cdef Py_ssize_t i
    cdef double g1, g1Pos, g2, g3, dLeft, dRight, maxDiff, adjVal, val

    for i in range(n):
        g1 = meanVec[i]
        if g1 < tau:
            scoresVec[i] = 0.0
            continue
        g2 = seVec[i]
        g3 = 0.0
        if c3 > 0.0 and n > 1 and (validMaskPtr == NULL or validMaskPtr[i] != 0):
            g1Pos = g1 if g1 > 0.0 else 0.0
            dLeft = 0.0
            dRight = 0.0
            # floor adjacent means at 0 to avoid negative boundary jumps
            if i > 0 and (validMaskPtr == NULL or validMaskPtr[i - 1] != 0):
                adjVal = meanVec[i - 1]
                if adjVal < 0.0:
                    adjVal = 0.0
                dLeft = fabs(g1Pos - adjVal)
            if i + 1 < n and (validMaskPtr == NULL or validMaskPtr[i + 1] != 0):
                adjVal = meanVec[i + 1]
                if adjVal < 0.0:
                    adjVal = 0.0
                dRight = fabs(g1Pos - adjVal)
            maxDiff = dLeft if dLeft >= dRight else dRight
            g3 = maxDiff / (g1Pos + 1.0)
        val = c1 * g1 - c2 * g2 + c3 * g3
        scoresVec[i] = val if val > 0.0 else 0.0


cdef void _singleReplicateScoreC(
    const double[::1] rowVec,
    const long long[::1] validIdxVec,
    double q90,
    double[::1] meanVec,
    double[::1] seVec,
) noexcept nogil:
    """Estimate mean and constant standard error for a single-replicate track.
    """
    cdef Py_ssize_t n = rowVec.shape[0]
    cdef Py_ssize_t nValid = validIdxVec.shape[0]
    cdef Py_ssize_t t, i, i0, i1, bgCount = 0
    cdef double bgDiffSq = 0.0, meanVal = 0.0, varSum = 0.0, diff, s0Sq, sigma1

    # compute first-difference variance on background pairs below Q90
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

    for i in range(n):
        meanVec[i] = rowVec[i]
        seVec[i] = sigma1


cdef void _singleReplicatePostFloorC(
    const double[::1] meanVec,
    const double[:, ::1] baselinesMat,
    double effFloor,
    double[::1] meanPostVec,
) noexcept nogil:
    """Subtract the baseline-floor difference from single-replicate means."""
    cdef Py_ssize_t n = meanVec.shape[0]
    cdef Py_ssize_t i
    cdef double deficitVal

    for i in range(n):
        deficitVal = effFloor - baselinesMat[0, i]
        if deficitVal > 0.0:
            meanPostVec[i] = meanVec[i] - deficitVal
        else:
            meanPostVec[i] = meanVec[i]


cdef void _evalUnflooredScoreSubC(
    const long long[::1] idxVec,
    const double[::1] meanUnflVec,
    const double[::1] seVec,
    const int *stratumIdxPtr,
    const double[::1] stratumDfVec,
    double tauBgSq,
    double minEff,
    int scoreModeCode,
    double[::1] outVec,
) noexcept nogil:
    """Evaluate z-scores at indices in ``idxVec``."""
    cdef Py_ssize_t mLen = idxVec.shape[0]
    cdef Py_ssize_t t
    for t in range(mLen):
        outVec[t] = _evalUnflooredScoreScalarC(
            idxVec[t],
            meanUnflVec,
            seVec,
            stratumIdxPtr,
            stratumDfVec,
            tauBgSq,
            minEff,
            scoreModeCode,
        )


def _estimateBgScoreCut(scoreSubVec: np.ndarray) -> float:
    finVec = scoreSubVec[np.isfinite(scoreSubVec)]
    if finVec.size < 32:
        return 2.5
    from .inference import estimateGaussianEmpiricalNull

    nc, _, nullMeta = estimateGaussianEmpiricalNull(finVec, maxFitLoci=None)
    rawScale = float(nullMeta["rawNullScale"])
    effScale = rawScale if rawScale > 0.25 else 0.25
    return float(nc + 2.5 * effScale)


cdef void _bgScoreAutocorrC(
    const unsigned char *validMaskPtr,
    const long long[::1] validIdxVec,
    const double[::1] meanUnflVec,
    const double[::1] scoresVec,
    const double[::1] seVec,
    const int *stratumIdxPtr,
    const double[::1] stratumDfVec,
    double tauBgSq,
    double minEff,
    int scoreModeCode,
    int hasPostFloor,
    double bgCut,
    int dMax,
    Py_ssize_t maxPairs,
    double[::1] sxxVec,
    double[::1] syyVec,
    double[::1] sxyVec,
    double[::1] pairCntVec,
    double[::1] rhoOutVec,
    Py_ssize_t *anchorCountOutPtr,
    double *nullCenterOutPtr,
    double *nullScaleOutPtr,
) noexcept nogil:
    """Estimate lag autocorrelations, mean, and SD on background scores."""
    cdef Py_ssize_t n = meanUnflVec.shape[0]
    cdef Py_ssize_t nValid = validIdxVec.shape[0]
    cdef Py_ssize_t lagStride, t, i, j, bgAnchors = 0
    cdef int h
    cdef double sSum = 0.0, sVarSum = 0.0, sMean, sVar, sStd, si, sj, sx, sy, denom, rhoVal

    for h in range(dMax):
        rhoOutVec[h] = 0.0
        sxxVec[h] = 0.0
        syyVec[h] = 0.0
        sxyVec[h] = 0.0
        pairCntVec[h] = 0.0
    anchorCountOutPtr[0] = 0
    nullCenterOutPtr[0] = 0.0
    nullScaleOutPtr[0] = 1.0
    if n < 4 or nValid < 4 or dMax <= 0:
        return

    # step over valid indices to keep background coverage
    lagStride = nValid // maxPairs if nValid > maxPairs else 1
    if lagStride < 1:
        lagStride = 1

    # pass 1: estimate mean background score over sampled valid sites <= bgCut
    t = 0
    while t < nValid:
        i = validIdxVec[t]
        si = (
            scoresVec[i]
            if hasPostFloor == 0
            else _evalUnflooredScoreScalarC(
                i, meanUnflVec, seVec, stratumIdxPtr, stratumDfVec, tauBgSq, minEff, scoreModeCode
            )
        )
        if isfinite(si) and si <= bgCut:
            sSum += si
            bgAnchors += 1
        t += lagStride

    anchorCountOutPtr[0] = bgAnchors
    if bgAnchors < 32:
        return
    sMean = sSum / <double>bgAnchors

    # pass 2: sum variance and lag-h ACF over background pairs <= bgCut
    t = 0
    while t < nValid:
        i = validIdxVec[t]
        si = (
            scoresVec[i]
            if hasPostFloor == 0
            else _evalUnflooredScoreScalarC(
                i, meanUnflVec, seVec, stratumIdxPtr, stratumDfVec, tauBgSq, minEff, scoreModeCode
            )
        )
        if not isfinite(si) or si > bgCut:
            t += lagStride
            continue
        sx = si - sMean
        sVarSum += sx * sx
        for h in range(1, dMax + 1):
            j = i + h
            if j >= n:
                break
            if validMaskPtr != NULL and validMaskPtr[j] == 0:
                continue
            sj = (
                scoresVec[j]
                if hasPostFloor == 0
                else _evalUnflooredScoreScalarC(
                    j, meanUnflVec, seVec, stratumIdxPtr, stratumDfVec, tauBgSq, minEff, scoreModeCode
                )
            )
            if not isfinite(sj) or sj > bgCut:
                continue
            sy = sj - sMean
            pairCntVec[h - 1] += 1.0
            sxxVec[h - 1] += sx * sx
            syyVec[h - 1] += sy * sy
            sxyVec[h - 1] += sx * sy
        t += lagStride

    # compute background mean and SD from pass sums
    sVar = sVarSum / <double>(bgAnchors - 1)
    if isfinite(sVar) and sVar > 0.0:
        sStd = sqrt(sVar)
        nullCenterOutPtr[0] = sMean if isfinite(sMean) else 0.0
        nullScaleOutPtr[0] = sStd
    else:
        nullCenterOutPtr[0] = sMean if isfinite(sMean) else 0.0
        nullScaleOutPtr[0] = 0.0

    for h in range(dMax):
        if pairCntVec[h] >= 32.0:
            denom = sqrt(sxxVec[h] * syyVec[h])
            if denom > 1.0e-12:
                rhoVal = sxyVec[h] / denom
                if rhoVal < -1.0:
                    rhoVal = -1.0
                elif rhoVal > 1.0:
                    rhoVal = 1.0
                rhoOutVec[h] = rhoVal


def _buildBalancedSplits(wActVec: np.ndarray, int nSplits=8):
    """Partition replicates into balanced pairs of groups across ``nSplits`` splits.

    * For ``mAct`` in ``{4, 5, 6}``, lists all unique splits
      (3 for ``mAct = 4``, 10 for ``mAct = 5`` and ``mAct = 6``)
    * For ``mAct = 7``, selects ``nSplits`` splits of sizes 3 and 4 by max-min
      separation
    * For ``mAct >= 8``, pairs adjacent replicates by weight and selects
      ``nSplits`` assignments by max-min separation
    """
    cdef int mAct = <int>wActVec.shape[0]
    if mAct < 4 or nSplits < 1:
        return np.empty((0, 0), dtype=np.int32)

    wArr = np.asarray(wActVec, dtype=np.float64)
    wSum = float(np.sum(wArr))
    if np.isfinite(wSum) and wSum > 0.0 and np.all(np.isfinite(wArr)):
        wNormVec = wArr / wSum
    else:
        wNormVec = np.full(mAct, 1.0 / float(mAct), dtype=np.float64)

    orderVec = np.argsort(wNormVec, kind="mergesort")
    wSortedVec = wNormVec[orderVec]
    cdef int mA = mAct // 2

    if mAct == 4:
        # all 3 unordered 2-versus-2 splits
        combMat = np.array(((0, 1), (0, 2), (0, 3)), dtype=np.int32)
        return np.ascontiguousarray(orderVec[combMat], dtype=np.int32)
    if mAct == 5:
        # all 10 unique 2-versus-3 splits
        combMat = np.array(list(itertools.combinations(range(5), 2)), dtype=np.int32)
        return np.ascontiguousarray(orderVec[combMat], dtype=np.int32)
    if mAct == 6:
        # all 10 unordered 3-versus-3 splits
        combMat = np.array(
            [c for c in itertools.combinations(range(6), 3) if c[0] == 0],
            dtype=np.int32,
        )
        return np.ascontiguousarray(orderVec[combMat], dtype=np.int32)
    if mAct == 7:
        # select nSplits 3-versus-4 splits by greedy max-min distance
        combMat = np.array(list(itertools.combinations(range(7), 3)), dtype=np.int32)
        wAVec = wSortedVec[combMat].sum(axis=1)
        imbalVec = np.abs(wAVec - 0.5)
        rankVec = np.argsort(imbalVec, kind="mergesort")
        combMat = combMat[rankVec]
        imbalVec = imbalVec[rankVec]
        bestImbal = float(imbalVec[0])
        poolMaskVec = imbalVec <= bestImbal + 0.15
        minPool = min(max(16, 2 * nSplits), int(combMat.shape[0]))
        if int(poolMaskVec.sum()) < minPool:
            poolIdxVec = np.arange(minPool, dtype=np.int32)
        else:
            poolIdxVec = np.flatnonzero(poolMaskVec)
        poolCombMat = combMat[poolIdxVec]
        poolImbalVec = imbalVec[poolIdxVec]
        nPool = int(poolCombMat.shape[0])
        maskMat = np.zeros((nPool, 7), dtype=np.uint8)
        maskMat[np.arange(nPool)[:, None], poolCombMat] = 1
        targetR = min(nSplits, nPool)
        lastIdx = 0
        selIdxList = [lastIdx]
        chosenVec = np.zeros(nPool, dtype=bool)
        chosenVec[lastIdx] = True
        minDistVec = np.full(nPool, 7, dtype=np.int32)
        for _ in range(1, targetR):
            dVec = np.count_nonzero(maskMat != maskMat[lastIdx][None, :], axis=1)
            symDistVec = np.minimum(dVec, 7 - dVec)
            np.minimum(minDistVec, symDistVec, out=minDistVec)
            minDistVec[chosenVec] = -1
            bestD = int(minDistVec.max())
            tieIdxVec = np.flatnonzero(minDistVec == bestD)
            bestIdx = int(tieIdxVec[int(np.argmin(poolImbalVec[tieIdxVec]))])
            chosenVec[bestIdx] = True
            selIdxList.append(bestIdx)
            lastIdx = bestIdx
        return np.ascontiguousarray(orderVec[poolCombMat[selIdxList]], dtype=np.int32)

    # pair sorted replicates and put orderVec[0] in half B when odd
    startOff = mAct - 2 * mA
    isOdd = startOff == 1
    pairLowVec = orderVec[startOff::2]
    pairHighVec = orderVec[startOff + 1 :: 2]
    wLowVec = wNormVec[pairLowVec]
    wDiffVec = wNormVec[pairHighVec] - wLowVec
    wLowSum = float(wLowVec.sum())

    # enumerate pair assignments for mA <= 10 and build Walsh-Hadamard vectors for larger mA
    if mA <= 10:
        nAll = 1 << (mA - 1)
        maskVec = np.arange(nAll, dtype=np.int32)
        candMat = np.zeros((nAll, mA), dtype=np.uint8)
        for p in range(mA - 1):
            candMat[:, p + 1] = (maskVec >> p) & 1
        onesVec = candMat.sum(axis=1, dtype=np.int32)
        balMaskVec = np.abs(2 * onesVec - mA) <= 2
        if int(balMaskVec.sum()) >= nSplits:
            candMat = candMat[balMaskVec]
    else:
        nBits = (mA - 1).bit_length()
        maxWalsh = min(1 << nBits, max(256, 16 * nSplits))
        pVec = np.arange(mA, dtype=np.int32)
        maskVec = np.arange(1, maxWalsh, dtype=np.int32)
        andMat = maskVec[:, None] & pVec[None, :]
        walshMat = np.zeros((maskVec.size, mA), dtype=np.uint8)
        for b in range(nBits):
            walshMat ^= ((andMat >> b) & 1).astype(np.uint8)
        onesVec = walshMat.sum(axis=1, dtype=np.int32)
        candMat = walshMat[np.abs(2 * onesVec - mA) <= 2]
        candTarget = max(128, 8 * nSplits)
        if candMat.shape[0] > candTarget:
            candMat = candMat[:candTarget]
        if candMat.shape[0] < nSplits:
            rng = np.random.default_rng(20260401 + mAct)
            seenKeys = {candMat[i].tobytes() for i in range(candMat.shape[0])}
            targetOnes = mA // 2
            poolIdxVec = np.arange(1, mA)
            extraList = []
            for _ in range(max(256, 20 * nSplits)):
                patVec = np.zeros(mA, dtype=np.uint8)
                onesPosVec = rng.choice(
                    poolIdxVec,
                    size=min(targetOnes, poolIdxVec.size),
                    replace=False,
                )
                patVec[onesPosVec] = 1
                key = patVec.tobytes()
                if key not in seenKeys:
                    seenKeys.add(key)
                    extraList.append(patVec)
                    if len(seenKeys) >= candTarget:
                        break
            if extraList:
                extraMat = np.asarray(extraList, dtype=np.uint8)
                candMat = np.vstack((candMat, extraMat)) if candMat.shape[0] > 0 else extraMat

    nCand = int(candMat.shape[0])
    wA0Vec = wLowSum + candMat @ wDiffVec
    imbal0Vec = np.abs(wA0Vec - 0.5)
    if isOdd:
        wA1Vec = wLowSum + (1.0 - candMat) @ wDiffVec
        imbal1Vec = np.abs(wA1Vec - 0.5)
        flipVec = imbal1Vec < imbal0Vec
        imbalVec = np.where(flipVec, imbal1Vec, imbal0Vec)
    else:
        flipVec = np.zeros(nCand, dtype=bool)
        imbalVec = imbal0Vec

    altVec = (np.arange(mA, dtype=np.uint8) & 1)
    altMatchesVec = np.flatnonzero(np.all(candMat == altVec[None, :], axis=1))
    firstIdx = int(altMatchesVec[0]) if altMatchesVec.size > 0 else 0

    # select splits by max-min distance, breaking ties by weight balance
    targetR = min(nSplits, nCand)
    lastIdx = firstIdx
    selIdxList = [lastIdx]
    chosenVec = np.zeros(nCand, dtype=bool)
    chosenVec[lastIdx] = True
    minDistVec = np.full(nCand, mA, dtype=np.int32)
    for _ in range(1, targetR):
        dVec = np.count_nonzero(candMat != candMat[lastIdx][None, :], axis=1)
        symDistVec = np.minimum(dVec, mA - dVec)
        np.minimum(minDistVec, symDistVec, out=minDistVec)
        minDistVec[chosenVec] = -1
        bestD = int(minDistVec.max())
        tieIdxVec = np.flatnonzero(minDistVec == bestD)
        bestIdx = int(tieIdxVec[int(np.argmin(imbalVec[tieIdxVec]))])
        chosenVec[bestIdx] = True
        selIdxList.append(bestIdx)
        lastIdx = bestIdx

    selPatMat = candMat[selIdxList].copy()
    if isOdd:
        selFlipVec = flipVec[selIdxList]
        selPatMat[selFlipVec] = 1 - selPatMat[selFlipVec]
    outMat = np.where(selPatMat == 0, pairLowVec[None, :], pairHighVec[None, :])
    return np.ascontiguousarray(outMat, dtype=np.int32)


def _assignIntensityStrata(xSubVec: np.ndarray, int nStrata = 16):
    xArrVec = checkContig1dF64C(xSubVec, "xSubVec", allowEmpty=True, requireFinite=True)
    cdef Py_ssize_t nSub = xArrVec.shape[0]
    if nSub == 0:
        return (
            np.empty(0, dtype=np.float64),
            np.zeros(0, dtype=np.int64),
            np.array([np.nan], dtype=np.float64),
            1,
        )
    if nStrata < 1:
        nStrata = 1

    cdef int nProbs = nStrata + 1
    qsVec = np.empty(nProbs, dtype=np.float64)
    rawEdgesVec = np.empty(nProbs, dtype=np.float64)
    scratchVec = np.empty(nSub, dtype=np.float64)

    cdef const double[::1] xView = xArrVec
    cdef double[::1] qsView = qsVec
    cdef double[::1] rawEdgesView = rawEdgesVec
    cdef double[::1] scratchView = scratchVec
    cdef int j, nUnique = 0, k, nInner, s
    cdef Py_ssize_t t
    cdef double singleMed = 0.0

    with nogil:
        for j in range(nStrata):
            qsView[j] = <double>j / <double>nStrata
        qsView[nStrata] = 1.0
        memcpy(&scratchView[0], &xView[0], <size_t>nSub * sizeof(double))
        quantilesSortedInPlace(
            &scratchView[0],
            <size_t>nSub,
            &qsView[0],
            <size_t>nProbs,
            &rawEdgesView[0],
        )
        # remove repeated quantile edges in place
        nUnique = 1
        for j in range(1, nProbs):
            if rawEdgesView[j] != rawEdgesView[nUnique - 1]:
                rawEdgesView[nUnique] = rawEdgesView[j]
                nUnique += 1
        if nUnique < 3:
            singleMed = medianInPlace(&scratchView[0], <size_t>nSub)

    if nUnique < 3:
        return (
            np.empty(0, dtype=np.float64),
            np.zeros(nSub, dtype=np.int64),
            np.array([singleMed], dtype=np.float64),
            1,
        )

    nInner = nUnique - 2
    k = nUnique - 1
    innerVec = np.empty(nInner, dtype=np.float64)
    stSubVec = np.empty(nSub, dtype=np.int64)
    centersVec = np.empty(k, dtype=np.float64)
    countsVec = np.zeros(k, dtype=np.int64)
    offsetsVec = np.empty(k, dtype=np.int64)
    cursorVec = np.empty(k, dtype=np.int64)

    cdef double[::1] innerView = innerVec
    cdef long long[::1] stSubView = stSubVec
    cdef double[::1] centersView = centersVec
    cdef long long[::1] countsView = countsVec
    cdef long long[::1] offsetsView = offsetsVec
    cdef long long[::1] cursorView = cursorVec
    cdef Py_ssize_t runningOff = 0, dstIdx

    with nogil:
        for j in range(nInner):
            innerView[j] = rawEdgesView[j + 1]
        for t in range(nSub):
            s = _bisectRightC(innerView, nInner, xView[t])
            stSubView[t] = s
            countsView[s] += 1
        # group xView by stratum inside scratchView
        for s in range(k):
            offsetsView[s] = runningOff
            cursorView[s] = runningOff
            runningOff += <Py_ssize_t>countsView[s]
        for t in range(nSub):
            s = <int>stSubView[t]
            dstIdx = <Py_ssize_t>cursorView[s]
            scratchView[dstIdx] = xView[t]
            cursorView[s] = dstIdx + 1
        for s in range(k):
            if countsView[s] > 0:
                centersView[s] = medianInPlace(
                    &scratchView[<Py_ssize_t>offsetsView[s]],
                    <size_t>countsView[s],
                )
            else:
                centersView[s] = medianFromSorted(&rawEdgesView[s], 2)
            if s > 0 and centersView[s] < centersView[s - 1]:
                centersView[s] = centersView[s - 1]

    return innerVec, stSubVec, centersVec, int(k)


def _estimateBgSharedVar(muSubVec: np.ndarray, seSubVec: np.ndarray):
    """Estimate background variance ``tau_bg^2`` shared across sampled GLS means."""
    muArrVec = checkContig1dF64C(muSubVec, "muSubVec", allowEmpty=True, requireFinite=True)
    seArrVec = checkContig1dF64C(seSubVec, "seSubVec", allowEmpty=True, requireFinite=True)
    cdef Py_ssize_t nSub = muArrVec.shape[0]
    if seArrVec.shape[0] != nSub:
        raise ValueError("`muSubVec` and `seSubVec` must have equal length")
    if nSub == 0:
        return 0.0, 0.0

    scratchVec = np.empty(nSub, dtype=np.float64)
    cdef const double[::1] muView = muArrVec
    cdef const double[::1] seView = seArrVec
    cdef double[::1] scratchView = scratchVec
    cdef Py_ssize_t t, bgCount = 0
    cdef double bgCut = 0.0, medSeSq = 0.0, muMin, muMax, muVal, seVal

    with nogil:
        memcpy(&scratchView[0], &muView[0], <size_t>nSub * sizeof(double))
        bgCut = quantileInPlace(&scratchView[0], <size_t>nSub, 0.70)
        muMin = muView[0]
        muMax = muView[0]
        for t in range(nSub):
            muVal = muView[t]
            if muVal < muMin:
                muMin = muVal
            elif muVal > muMax:
                muMax = muVal
            if muVal <= bgCut:
                seVal = seView[t]
                scratchView[bgCount] = seVal * seVal
                bgCount += 1
        if bgCount == 0:
            for t in range(nSub):
                seVal = seView[t]
                scratchView[t] = seVal * seVal
            bgCount = nSub
        medSeSq = medianInPlace(&scratchView[0], <size_t>bgCount) if bgCount > 0 else 0.0

    if nSub < 2 or (muMax - muMin) <= 1.0e-12:
        return 0.0, float(bgCut)

    from .inference import estimateGaussianEmpiricalNull

    medSe = sqrt(medSeSq) if medSeSq > 0.0 else 0.0
    _, _, nullMeta = estimateGaussianEmpiricalNull(
        muArrVec,
        maxFitLoci=None,
        medSe=medSe,
    )
    bgScale = float(nullMeta["rawNullScale"])
    tauBgSq = float(max(0.0, bgScale * bgScale - medSeSq))
    return tauBgSq, float(bgCut)


def _resolveScoreModeCode(scoreMode) -> tuple[str, int]:
    if not isinstance(scoreMode, str) or scoreMode not in _VALID_SCORE_MODES:
        raise ValueError(
            f"Unsupported `scoreMode` {scoreMode!r}; expected one of {sorted(_VALID_SCORE_MODES)}"
        )
    if scoreMode == "wald":
        return scoreMode, _SCORE_MODE_WALD
    if scoreMode == "composite":
        return scoreMode, _SCORE_MODE_COMPOSITE
    if scoreMode == "prob":
        return scoreMode, _SCORE_MODE_PROB
    return scoreMode, _SCORE_MODE_STUDENT


def _resolveCompositeWeights(compositeWeights) -> tuple[float, float, float]:
    wArr = checkContig1dF64C(
        compositeWeights,
        "compositeWeights",
        allowEmpty=False,
        requireFinite=True,
    )
    if wArr.shape[0] != 3:
        raise ValueError("`compositeWeights` must contain exactly 3 weights (c1, c2, c3)")
    c1 = float(wArr[0])
    c2 = float(wArr[1])
    c3 = float(wArr[2])
    checkNonNegFiniteF64C(c1, "compositeWeights[0]")
    checkNonNegFiniteF64C(c2, "compositeWeights[1]")
    checkNonNegFiniteF64C(c3, "compositeWeights[2]")
    return c1, c2, c3


def scoreCenteredGls(
    centeredMat,
    validMaskVec=None,
    double priorDf=10.0,
    double minEffect=0.0,
    int nStrata=16,
    int maxFitLoci=200000,
    int stepBP=50,
    scoreMode=_DEFAULT_SCORE_MODE,
    sampleMultipliers=None,
    bint applyLog2p1=True,
    baselinesMat=None,
    double effFloor=0.0,
    bint applyPostFloor=False,
    bint useShotNoise=_DEFAULT_SCORE_SHOT_NOISE,
    compositeWeights=_DEFAULT_SCORE_COMPOSITE_WEIGHTS,
    double compositeThreshold=_DEFAULT_SCORE_COMPOSITE_THRESHOLD,
    double probThreshold=_DEFAULT_SCORE_PROB_THRESHOLD,
    bint returnCurveDetails=False,
    bint returnAux=False,
    acfMaxLagBP=None,
):
    r"""Score centered replicate tracks along a chromosome using GLS.

    Combines replicate tracks :math:`z_{j,i}` into scores at each locus for peak
    calling and significance testing:

    * **Replicate scales:** estimate variance scales :math:`\gamma_j` with unit
      geometric mean across strata
    * **Variance curves:** fit log-variance curves :math:`\hat{g}_0(s) + \hat{\delta}_{a,s}`
      across strata, adding a Poisson shot-noise term :math:`\hat{\alpha} T_{j,i}`
      when ``useShotNoise=True``
    * **Variance weights:** estimate weights :math:`w_s` and degrees of freedom
      :math:`\nu_s = (m_{\text{act}} - 1) / w_s` in each stratum
    * **Locus scoring:** compute GLS means, standard errors, shared background
      variance :math:`\hat{\tau}_{\text{bg}}^2`, scores under ``scoreMode``, and
      lag autocorrelation :math:`\hat{\rho}_s(d)` of background scores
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
    checkPosIntC(stepBP, "stepBP")
    checkFiniteF64C(effFloor, "effFloor")
    checkNonNegFiniteF64C(compositeThreshold, "compositeThreshold")
    checkNonNegFiniteF64C(probThreshold, "probThreshold")
    cdef double compTau = compositeThreshold
    cdef double probThresh = probThreshold
    c1Val, c2Val, c3Val = _resolveCompositeWeights(compositeWeights)
    cdef double compC1 = float(c1Val)
    cdef double compC2 = float(c2Val)
    cdef double compC3 = float(c3Val)
    scoreModeName, scoreModeCodeVal = _resolveScoreModeCode(scoreMode)
    cdef int scoreModeCode = <int>scoreModeCodeVal
    cdef bint isNonZMode = (
        scoreModeCode == _SCORE_MODE_COMPOSITE
        or scoreModeCode == _SCORE_MODE_PROB
    )
    cdef int statModeCode = (
        _SCORE_MODE_STUDENT if isNonZMode else scoreModeCode
    )

    cdef int maxLagCapBP = <int>_DEFAULT_ACF_MAX_LAG_BP
    cdef int maxLagBP = 4000
    cdef double acfLagVal
    if acfMaxLagBP is not None:
        if isinstance(acfMaxLagBP, (bool, np.bool_)):
            raise ValueError("`acfMaxLagBP` must be a finite positive number")
        acfLagVal = float(acfMaxLagBP)
        checkPosFiniteF64C(acfLagVal, "acfMaxLagBP")
        if acfLagVal > <double>maxLagCapBP:
            maxLagBP = maxLagCapBP
        elif acfLagVal > 4000.0:
            maxLagBP = <int>(acfLagVal + 0.5)
    cdef int dMax = maxLagBP // stepBP
    if dMax < 24:
        dMax = 24
    elif dMax > 500:
        dMax = 500

    cdef double minEff = minEffect if minEffect > 0.0 else 0.0
    cdef double statMinEff = (
        probThresh
        if scoreModeCode == _SCORE_MODE_PROB
        else (0.0 if scoreModeCode == _SCORE_MODE_COMPOSITE else minEff)
    )
    cdef double acMinEff = 0.0 if isNonZMode else minEff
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

    cdef bint hasPostFloor = (baselinesMat is not None) and (applyPostFloor or effFloor > 0.0)
    cdef bint hasBaseMat = (baselinesMat is not None) and (m >= 2 or hasPostFloor)
    if hasBaseMat:
        baseArr = checkContig2dF64C(
            baselinesMat,
            "baselinesMat",
            allowEmpty=False,
            requireFinite=True,
        )
        if baseArr.shape[0] != m or baseArr.shape[1] != n:
            raise ValueError("`baselinesMat` shape must match `centeredMat`")
    else:
        baseArr = np.empty((1, 1), dtype=np.float64)

    if useShotNoise and applyLog2p1 and sampleMultipliers is not None:
        sMultArr = checkContig1dF64C(
            sampleMultipliers,
            "sampleMultipliers",
            allowEmpty=False,
            requireFinite=True,
        )
        if sMultArr.shape[0] != m:
            raise ValueError("`sampleMultipliers` length must match `centeredMat.shape[0]`")
        if np.any(sMultArr <= 0.0):
            raise ValueError("`sampleMultipliers` entries must be positive")
    else:
        sMultArr = np.empty(1, dtype=np.float64)

    cdef double[:, ::1] baseView = baseArr
    cdef double[::1] sMultView = sMultArr

    meanVec = np.empty(n, dtype=np.float64)
    seVec = np.empty(n, dtype=np.float64)
    scoresVec = np.empty(n, dtype=np.float64)

    cdef double[:, ::1] zView = zMat
    cdef long long[::1] validIdxView = validIdxVec
    cdef double[::1] meanView = meanVec
    cdef double[::1] seView = seVec
    cdef double[::1] scoresView = scoresVec
    cdef double[::1] statScoresView
    if isNonZMode:
        statScoresVec = np.empty(n, dtype=np.float64)
        statScoresView = statScoresVec
    else:
        statScoresVec = scoresVec
        statScoresView = scoresView
    cdef double[::1] meanPostView
    if hasPostFloor:
        meanPostVec = np.empty(n, dtype=np.float64)
        meanPostView = meanPostVec
    else:
        meanPostVec = meanVec
        meanPostView = meanView

    cdef Py_ssize_t nValid = validIdxVec.shape[0]
    cdef Py_ssize_t stride = nValid // maxFitLoci if nValid > maxFitLoci else 1
    subIdxVec = np.ascontiguousarray(validIdxVec[::stride], dtype=np.int64)
    cdef long long[::1] subIdxView = subIdxVec

    cdef double q90, tauBgSq = 0.0, bgScoreCut = 2.5
    cdef double[::1] stratumDfView
    cdef int[::1] stratumIdxView
    cdef int *stratumIdxPtr = NULL
    cdef const unsigned char[::1] maskU8View
    cdef const unsigned char *maskPtr = NULL
    cdef const unsigned char *rawMaskPtr = NULL
    if maskU8Vec is not None:
        maskU8View = maskU8Vec
        rawMaskPtr = &maskU8View[0]
        if nMaskValid >= 128:
            maskPtr = rawMaskPtr

    bgAutocorrVec = np.zeros(dMax, dtype=np.float64)
    cdef double[::1] bgAutocorrView = bgAutocorrVec
    cdef double[::1] acSxxView = np.empty(dMax, dtype=np.float64)
    cdef double[::1] acSyyView = np.empty(dMax, dtype=np.float64)
    cdef double[::1] acSxyView = np.empty(dMax, dtype=np.float64)
    cdef double[::1] acPairCntView = np.empty(dMax, dtype=np.float64)
    cdef Py_ssize_t bgAnchorCount = 0
    cdef double bgNullCenter = 0.0, bgNullScale = 1.0
    cdef Py_ssize_t acMaxPairs = (
        maxFitLoci if maxFitLoci < 50000 else 50000
    )
    cdef Py_ssize_t acCutStride = nValid // acMaxPairs if nValid > acMaxPairs else 1
    acCutIdxVec = (
        subIdxVec
        if acCutStride == stride
        else np.ascontiguousarray(validIdxVec[::acCutStride], dtype=np.int64)
    )
    cdef long long[::1] acCutIdxView = acCutIdxVec
    cdef double[::1] acScoreSubView
    cdef bint acRecompute = hasPostFloor or (
        scoreModeCode == _SCORE_MODE_PROB and statMinEff > 0.0
    )
    # bound sampled pairs by lag work
    cdef Py_ssize_t acPairBudget = 2000000 if acRecompute else 10000000
    cdef Py_ssize_t acLagFloor = 4096 if acRecompute else 8192
    cdef Py_ssize_t acLagPairs = acPairBudget // dMax
    if acLagPairs < acLagFloor:
        acLagPairs = acLagFloor
    if acLagPairs > acMaxPairs:
        acLagPairs = acMaxPairs

    cdef double[::1] singleScratchView
    cdef Py_ssize_t singleT, nSubSingle
    cdef double singleCenterMed = 0.0

    # use single-replicate scoring path
    if m == 1:
        singleScratchVec = np.empty(nValid, dtype=np.float64)
        singleScratchView = singleScratchVec
        with nogil:
            for singleT in range(nValid):
                singleScratchView[singleT] = zView[0, validIdxView[singleT]]
            q90 = quantileInPlace(&singleScratchView[0], <size_t>nValid, 0.90)
            _singleReplicateScoreC(zView[0], validIdxView, q90, meanView, seView)
            if hasPostFloor:
                _singleReplicatePostFloorC(meanView, baseView, effFloor, meanPostView)
        stratumDfVec = np.array([np.inf], dtype=np.float64)
        tauBgSq, _ = _estimateBgSharedVar(meanVec[subIdxVec], seVec[subIdxVec])
        stratumDfView = stratumDfVec
        with nogil:
            _applyGlsScoreTransformC(
                meanPostView,
                seView,
                NULL,
                stratumDfView,
                tauBgSq,
                statMinEff,
                statModeCode,
                statScoresView,
            )
            if scoreModeCode == _SCORE_MODE_COMPOSITE:
                _applyGlsCompositeScoreC(
                    meanPostView,
                    seView,
                    rawMaskPtr,
                    compC1,
                    compC2,
                    compC3,
                    compTau,
                    scoresView,
                )
            elif scoreModeCode == _SCORE_MODE_PROB:
                _applyGlsProbabilityScoreC(
                    meanPostView,
                    seView,
                    NULL,
                    stratumDfView,
                    tauBgSq,
                    probThresh,
                    scoresView,
                )
        if acRecompute:
            acScoreSubVec = np.empty(acCutIdxVec.shape[0], dtype=np.float64)
            acScoreSubView = acScoreSubVec
            with nogil:
                _evalUnflooredScoreSubC(
                    acCutIdxView,
                    meanView,
                    seView,
                    NULL,
                    stratumDfView,
                    tauBgSq,
                    acMinEff,
                    statModeCode,
                    acScoreSubView,
                )
            bgScoreCut = _estimateBgScoreCut(acScoreSubVec)
        else:
            bgScoreCut = _estimateBgScoreCut(statScoresVec[acCutIdxVec])
        with nogil:
            _bgScoreAutocorrC(
                maskPtr,
                validIdxView,
                meanView,
                statScoresView,
                seView,
                NULL,
                stratumDfView,
                tauBgSq,
                acMinEff,
                statModeCode,
                1 if acRecompute else 0,
                bgScoreCut,
                dMax,
                acLagPairs,
                acSxxView,
                acSyyView,
                acSxyView,
                acPairCntView,
                bgAutocorrView,
                &bgAnchorCount,
                &bgNullCenter,
                &bgNullScale,
            )
        outSingle = {
            "scores": scoresVec,
            "mean": meanPostVec,
            "mean_unfloored": meanVec,
            "standard_error": seVec,
            "sample_scales": np.ones(1, dtype=np.float64),
            "sample_weights": np.ones(1, dtype=np.float64),
            "shrinkage_weights": np.zeros(1, dtype=np.float64),
            "stratumDf": stratumDfVec,
            "bgSharedVar": float(tauBgSq),
            "scoreMode": scoreModeName,
            "useShotNoise": False,
            "dead_replicates": np.zeros(1, dtype=bool),
            "bgReplicateVarVec": np.array([float(seVec[0] * seVec[0])], dtype=np.float64),
            "bgScoreAutocorrVec": bgAutocorrVec,
            "bgScoreAnchorCount": int(bgAnchorCount),
            "bgNullCenter": float(bgNullCenter),
            "bgNullScale": float(bgNullScale),
            "deadLocusMask": np.zeros(n, dtype=bool),
        }
        if isNonZMode:
            outSingle["statScores"] = statScoresVec
        if returnCurveDetails:
            nSubSingle = subIdxVec.shape[0]
            with nogil:
                for singleT in range(nSubSingle):
                    singleScratchView[singleT] = meanView[subIdxView[singleT]]
                singleCenterMed = medianInPlace(&singleScratchView[0], <size_t>nSubSingle)
            outSingle["smLogVMat"] = np.array(
                [[float(np.log(max(float(seVec[0] * seVec[0]), 1.0e-5)))]],
                dtype=np.float64,
            )
            outSingle["centersVec"] = np.array(
                [singleCenterMed],
                dtype=np.float64,
            )
            outSingle["innerVec"] = np.empty(0, dtype=np.float64)
            outSingle["alphaHat"] = 0.0
            outSingle["gammaBioVec"] = np.ones(1, dtype=np.float64)
            outSingle["activeIdxVec"] = np.zeros(1, dtype=np.int64)
            outSingle["stSubVec"] = np.zeros(subIdxVec.shape[0], dtype=np.int64)
            outSingle["subIdxVec"] = subIdxVec
            outSingle["xSubVec"] = np.ascontiguousarray(meanVec[subIdxVec], dtype=np.float64)
        if returnAux:
            outSingle["stratumIdx"] = np.zeros(n, dtype=np.int32)
            outSingle["sigmaLocMat"] = np.ascontiguousarray(seVec[None, :], dtype=np.float64)
            outSingle["activeIdxVec"] = np.zeros(1, dtype=np.int64)
        return outSingle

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
    cdef int useShotNoiseFlag = (
        1
        if (
            useShotNoise
            and applyLog2p1
            and sampleMultipliers is not None
            and baselinesMat is not None
            and mAct >= 2
        )
        else 0
    )
    cdef double alphaHat = 0.0

    gammaActVec = np.ones(mAct, dtype=np.float64)
    wActVec = np.full(mAct, 1.0 / float(mAct), dtype=np.float64)
    cdef double[::1] gammaActView = gammaActVec
    cdef double[::1] wActView = wActVec
    cdef double[::1] invGView = np.empty(mAct, dtype=np.float64)
    cdef double[::1] invGLevView = np.empty(mAct, dtype=np.float64)
    cdef double[::1] gammaNewView = np.empty(mAct, dtype=np.float64)
    cdef double[::1] vLocView = np.empty(mAct, dtype=np.float64)
    cdef double[::1] e2TotView = np.empty(mAct, dtype=np.float64)

    cdef int k, kCap = max(nStrata, 1)
    cdef double[::1] countsView = np.empty(kCap, dtype=np.float64)
    cdef long long[::1] infoBufView = np.empty(max(subIdxVec.shape[0], 1), dtype=np.int64)
    cdef uint8_t[::1] deadLocusValidView
    cdef int64_t nDeadLoci = 0
    cdef Py_ssize_t nSubTotal = subIdxVec.shape[0], nInfoSub = 0, sPos, vPos
    cdef const double *basePtr = &baseView[0, 0] if hasBaseMat else NULL
    cdef bint canDetectDeadLoci = (
        mAct >= 2
        and nValid >= DEAD_LOCI_MIN_VALID
        and (maskU8Vec is None or nMaskValid >= DEAD_LOCI_MIN_VALID)
    )
    deadLocusValidU8Vec = np.zeros(max(nValid, 1), dtype=np.uint8)
    deadLocusValidView = deadLocusValidU8Vec
    if canDetectDeadLoci and nSubTotal > 0:
        with nogil:
            nDeadLoci = detectDeadLoci2d(
                &zView[0, 0],
                basePtr,
                <const int64_t *>&activeIdxView[0],
                mAct,
                <int64_t>n,
                <const int64_t *>&validIdxView[0],
                <int64_t>nValid,
                stepBP,
                &deadLocusValidView[0],
            )
        if nDeadLoci < 0:
            raise MemoryError("Failed to allocate dead-locus workspace")
        if nDeadLoci > 0:
            with nogil:
                vPos = 0
                for sPos in range(nSubTotal):
                    if deadLocusValidView[vPos] == 0:
                        infoBufView[nInfoSub] = validIdxView[vPos]
                        nInfoSub += 1
                    vPos += stride

    # omit dead loci before variance fitting
    if nDeadLoci > 0 and nInfoSub >= 128 and nInfoSub < nSubTotal:
        fitSubIdxVec = np.ascontiguousarray(np.asarray(infoBufView[:nInfoSub], dtype=np.int64))
    else:
        fitSubIdxVec = subIdxVec
    deadLocusMaskVec = np.zeros(n, dtype=bool)
    cdef unsigned char[::1] deadLocusMaskView = deadLocusMaskVec.view(np.uint8)
    if nDeadLoci > 0:
        with nogil:
            for vPos in range(nValid):
                if deadLocusValidView[vPos] != 0:
                    deadLocusMaskView[validIdxView[vPos]] = 1
    cdef long long[::1] fitSubIdxView = fitSubIdxVec
    cdef long long[::1] infoPosView = np.empty(max(fitSubIdxVec.shape[0], 1), dtype=np.int64)
    cdef double[:, ::1] e2SumView = np.empty((mAct, kCap), dtype=np.float64)
    cdef double[::1] qSumView = np.empty(kCap, dtype=np.float64)
    cdef double[::1] ratioSumView = np.empty(mAct, dtype=np.float64)

    # step 2a: stratify loci on unweighted mean x0
    xSubVec = np.empty(fitSubIdxVec.shape[0], dtype=np.float64)
    cdef double[::1] xSubView = xSubVec
    with nogil:
        _weightedSubMeanC(zView, activeIdxView, fitSubIdxView, wActView, xSubView)
    innerVec, stSubVec, centersVec, k = _assignIntensityStrata(xSubVec, nStrata=nStrata)
    cdef long long[::1] stSubView = stSubVec

    # step 1b: stratified quasi-REML on informative loci
    if mAct > 2 and fitSubIdxVec.shape[0] > 0 and k > 0:
        with nogil:
            _quasiRemlScalesStratifiedC(
                zView, activeIdxView, fitSubIdxView, stSubView, k,
                countsView, infoPosView, e2SumView, qSumView, ratioSumView,
                invGView, gammaNewView, gammaActView, wActView, 25, 1.0e-5,
            )
        # update intensity strata under step 1b weights
        with nogil:
            _weightedSubMeanC(zView, activeIdxView, fitSubIdxView, wActView, xSubView)
        innerVec, stSubVec, centersVec, k = _assignIntensityStrata(xSubVec, nStrata=nStrata)
        stSubView = stSubVec

    # step 2b: fit pooled and EB log-variance curves
    cdef int a, s, kCount
    cdef double sMultA, lev
    cdef double[:, ::1] lkTableView
    if useShotNoiseFlag != 0:
        lkTableMat = np.empty((mAct, 85), dtype=np.float64)
        lkTableView = lkTableMat
        for a in range(mAct):
            sMultA = sMultView[activeIdxView[a]]
            for kCount in range(85):
                lkTableView[a, kCount] = log(sMultA * <double>kCount + 1.0) / _LOG_2
    else:
        lkTableView = np.empty((1, 1), dtype=np.float64)

    smLogVMat = np.empty((mAct, k), dtype=np.float64)
    cdef double[:, ::1] smLogVView = smLogVMat
    cdef double[:, ::1] tBarView = np.zeros((mAct, kCap), dtype=np.float64)
    gammaBioVec = np.array(gammaActVec, dtype=np.float64, copy=True)
    cdef double[::1] gammaBioView = gammaBioVec
    cdef unsigned char[::1] validG0View = np.empty(kCap, dtype=np.uint8)
    cdef double[:, ::1] wLocView = np.empty((mAct, kCap), dtype=np.float64)
    cdef double[:, ::1] diffSumView = np.empty((mAct, kCap), dtype=np.float64)
    cdef double[:, ::1] diffBarView = np.empty((mAct, kCap), dtype=np.float64)
    cdef double[:, ::1] e4SumView = np.empty((mAct, kCap), dtype=np.float64)
    cdef double[:, ::1] vRawView = np.empty((mAct, kCap), dtype=np.float64)
    cdef double[:, ::1] vBioView = np.empty((mAct, kCap), dtype=np.float64)
    cdef double[:, ::1] varLogView = np.empty((mAct, kCap), dtype=np.float64)
    cdef double[:, ::1] pMatView = np.empty((mAct, kCap), dtype=np.float64)
    cdef double[:, ::1] varDRawView = np.empty((mAct, kCap), dtype=np.float64)
    cdef double[:, ::1] dRawView = np.empty((mAct, kCap), dtype=np.float64)
    cdef double[:, ::1] dSmView = np.empty((mAct, kCap), dtype=np.float64)
    cdef double[:, ::1] varDSmView = np.empty((mAct, kCap), dtype=np.float64)
    cdef double[::1] g0RawView = np.empty(kCap, dtype=np.float64)
    cdef double[::1] g0SmView = np.empty(kCap, dtype=np.float64)
    cdef double[::1] g0TmpView = np.empty(kCap, dtype=np.float64)
    cdef double[::1] logGView = np.empty(mAct, dtype=np.float64)
    cdef double[::1] wTildeView = np.empty(mAct, dtype=np.float64)
    cdef double[::1] alphaBufView = np.empty(mAct * kCap, dtype=np.float64)
    with nogil:
        _fitStratumLogVarPooledC(
            zView, activeIdxView, fitSubIdxView, stSubView, xSubView, k,
            gammaActView, wActView, useShotNoiseFlag, baseView, sMultView, lkTableView,
            countsView, validG0View, wLocView, diffSumView, diffBarView,
            e2SumView, e4SumView, e2TotView, tBarView,
            vRawView, vBioView, varLogView, pMatView, varDRawView, dRawView, dSmView,
            varDSmView, g0RawView, g0SmView, g0TmpView, logGView, wTildeView,
            gammaBioView, alphaBufView, smLogVView, &alphaHat,
        )

    for a in range(mAct):
        invGView[a] = 1.0 / gammaActView[a]
        lev = 1.0 - wActView[a]
        invGLevView[a] = invGView[a] * (lev if lev > 1.0e-3 else 1.0e-3)

    # step 3: estimate shrinkage weights w_s via split-half covariance
    wStrataVec = np.zeros(k, dtype=np.float64)
    cdef double[::1] wStrataView = wStrataVec
    cdef double[::1] centersView = centersVec
    cdef double[::1] innerView = innerVec
    cdef int nSplits = 0
    cdef int mAAlloc = 1, mBAlloc = 1
    if mAct >= 4:
        halfAIdxMat = _buildBalancedSplits(wActVec, 8)
        nSplits = <int>halfAIdxMat.shape[0]
        mAAlloc = <int>halfAIdxMat.shape[1]
        mBAlloc = mAct - mAAlloc
        splitMaskMat = np.ones((nSplits, mAct), dtype=bool)
        splitMaskMat[np.arange(nSplits)[:, None], halfAIdxMat] = False
        halfBIdxMat = np.ascontiguousarray(
            np.broadcast_to(np.arange(mAct, dtype=np.int32), (nSplits, mAct))[splitMaskMat].reshape(
                nSplits, mBAlloc
            ),
            dtype=np.int32,
        )
    else:
        halfAIdxMat = np.empty((1, 1), dtype=np.int32)
        halfBIdxMat = np.empty((1, 1), dtype=np.int32)
    cdef int[:, ::1] halfAIdxView = halfAIdxMat
    cdef int[:, ::1] halfBIdxView = halfBIdxMat
    cdef int nSplitsAlloc = nSplits if nSplits > 0 else 1
    cdef double[::1] invSAView = np.empty(nSplitsAlloc, dtype=np.float64)
    cdef double[::1] invSBView = np.empty(nSplitsAlloc, dtype=np.float64)
    cdef double[::1] eFloorAView = np.empty(nSplitsAlloc, dtype=np.float64)
    cdef double[::1] eFloorBView = np.empty(nSplitsAlloc, dtype=np.float64)
    cdef double[:, ::1] levAView = np.empty((nSplitsAlloc, mAAlloc), dtype=np.float64)
    cdef double[:, ::1] levBView = np.empty((nSplitsAlloc, mBAlloc), dtype=np.float64)
    cdef double[::1] d1View = np.empty(mAct, dtype=np.float64)
    cdef double[::1] d2View = np.empty(mAct, dtype=np.float64)
    cdef double[::1] rMeanView = np.empty(k, dtype=np.float64)
    cdef double[::1] rVarSumView = np.empty(k, dtype=np.float64)
    cdef double[:, ::1] meanAView = np.empty((k, nSplitsAlloc), dtype=np.float64)
    cdef double[:, ::1] meanBView = np.empty((k, nSplitsAlloc), dtype=np.float64)
    cdef double[:, ::1] covAccView = np.empty((k, nSplitsAlloc), dtype=np.float64)
    with nogil:
        _splitHalfShrinkageC(
            zView, activeIdxView, fitSubIdxView, stSubView, xSubView, centersView, smLogVView,
            invGView, invGLevView, halfAIdxView, halfBIdxView, nSplits, k, priorDf,
            useShotNoiseFlag, alphaHat, baseView, sMultView, lkTableView, countsView,
            vLocView, invSAView, invSBView, eFloorAView, eFloorBView, levAView, levBView,
            d1View, d2View, rMeanView, rVarSumView, meanAView, meanBView, covAccView,
            wStrataView,
        )

    stratumDfVec = np.empty(k, dtype=np.float64)
    for s in range(k):
        stratumDfVec[s] = (
            float(mAct - 1) / float(wStrataVec[s])
            if float(wStrataVec[s]) > 1.0e-12
            else np.inf
        )

    needStratumIdx = (statModeCode == _SCORE_MODE_STUDENT) or returnAux
    if needStratumIdx:
        stratumIdxVec = np.empty(n, dtype=np.int32)
        stratumIdxView = stratumIdxVec
        stratumIdxPtr = &stratumIdxView[0]
    else:
        stratumIdxPtr = NULL

    cdef double[:, ::1] sigmaLocView = np.empty((1, 1), dtype=np.float64)
    if returnAux:
        sigmaLocMat = np.empty((mAct, n), dtype=np.float64)
        sigmaLocView = sigmaLocMat
    else:
        sigmaLocMat = None

    # step 4: compute GLS means, SEs, and optional floor offset
    with nogil:
        _fusedGlsScorePassC(
            zView, activeIdxView, innerView, centersView, smLogVView,
            invGView, invGLevView, wActView, wStrataView, useShotNoiseFlag, alphaHat,
            baseView, sMultView, lkTableView, vLocView, stratumIdxPtr, meanView, seView,
            1 if hasPostFloor else 0, effFloor, meanPostView,
            1 if returnAux else 0, sigmaLocView,
        )

    # step 4b: estimate tauBgSq on unfloored means and score loci
    tauBgSq, _ = _estimateBgSharedVar(meanVec[fitSubIdxVec], seVec[fitSubIdxVec])
    stratumDfView = stratumDfVec
    with nogil:
        _applyGlsScoreTransformC(
            meanPostView,
            seView,
            stratumIdxPtr,
            stratumDfView,
            tauBgSq,
            statMinEff,
            statModeCode,
            statScoresView,
        )
        if scoreModeCode == _SCORE_MODE_COMPOSITE:
            _applyGlsCompositeScoreC(
                meanPostView,
                seView,
                rawMaskPtr,
                compC1,
                compC2,
                compC3,
                compTau,
                scoresView,
            )
        elif scoreModeCode == _SCORE_MODE_PROB:
            _applyGlsProbabilityScoreC(
                meanPostView,
                seView,
                stratumIdxPtr,
                stratumDfView,
                tauBgSq,
                probThresh,
                scoresView,
            )

    # step 5a: evaluate background replicate variance at x = 0
    bgVarActVec = np.empty(mAct, dtype=np.float64)
    cdef double[::1] bgVarActView = bgVarActVec
    cdef int bgLeftIdx = 0, bgRightIdx = 0
    cdef double bgFrac = 0.0, bgLogV, bgVVal, bgTVal, bgVFloor
    bgVFloor = 1.0e-8 if (useShotNoiseFlag != 0 and alphaHat > 0.0) else 1.0e-5
    with nogil:
        _interpBracketC(centersView, k, 0.0, &bgLeftIdx, &bgRightIdx, &bgFrac)
        for a in range(mAct):
            bgLogV = smLogVView[a, bgLeftIdx] + bgFrac * (
                smLogVView[a, bgRightIdx] - smLogVView[a, bgLeftIdx]
            )
            bgVVal = exp(bgLogV)
            if useShotNoiseFlag != 0 and alphaHat > 0.0:
                bgTVal = tBarView[a, bgLeftIdx] + bgFrac * (
                    tBarView[a, bgRightIdx] - tBarView[a, bgLeftIdx]
                )
                bgVVal += alphaHat * bgTVal
            bgVarActView[a] = bgVVal if bgVVal > bgVFloor else bgVFloor

    # step 5b: compute background score ACF for scores <= bgScoreCut
    if acRecompute:
        acScoreSubVec = np.empty(acCutIdxVec.shape[0], dtype=np.float64)
        acScoreSubView = acScoreSubVec
        with nogil:
            _evalUnflooredScoreSubC(
                acCutIdxView,
                meanView,
                seView,
                stratumIdxPtr,
                stratumDfView,
                tauBgSq,
                acMinEff,
                statModeCode,
                acScoreSubView,
            )
        bgScoreCut = _estimateBgScoreCut(acScoreSubVec)
    else:
        bgScoreCut = _estimateBgScoreCut(statScoresVec[acCutIdxVec])
    with nogil:
        _bgScoreAutocorrC(
            maskPtr,
            validIdxView,
            meanView,
            statScoresView,
            seView,
            stratumIdxPtr,
            stratumDfView,
            tauBgSq,
            acMinEff,
            statModeCode,
            1 if acRecompute else 0,
            bgScoreCut,
            dMax,
            acLagPairs,
            acSxxView,
            acSyyView,
            acSxyView,
            acPairCntView,
            bgAutocorrView,
            &bgAnchorCount,
            &bgNullCenter,
            &bgNullScale,
        )

    gammaFullVec = np.full(m, np.inf, dtype=np.float64)
    wFullVec = np.zeros(m, dtype=np.float64)
    bgVarFullVec = np.full(m, np.inf, dtype=np.float64)
    gammaFullVec[activeIdxVec] = gammaActVec
    wFullVec[activeIdxVec] = wActVec
    bgVarFullVec[activeIdxVec] = bgVarActVec

    outDict = {
        "scores": scoresVec,
        "mean": meanPostVec,
        "mean_unfloored": meanVec,
        "standard_error": seVec,
        "sample_scales": gammaFullVec,
        "sample_weights": wFullVec,
        "shrinkage_weights": wStrataVec,
        "stratumDf": stratumDfVec,
        "bgSharedVar": float(tauBgSq),
        "scoreMode": scoreModeName,
        "useShotNoise": bool(useShotNoiseFlag != 0),
        "dead_replicates": deadMaskArr,
        "bgReplicateVarVec": bgVarFullVec,
        "bgScoreAutocorrVec": bgAutocorrVec,
        "bgScoreAnchorCount": int(bgAnchorCount),
        "bgNullCenter": float(bgNullCenter),
        "bgNullScale": float(bgNullScale),
        "deadLocusMask": deadLocusMaskVec,
    }
    if isNonZMode:
        outDict["statScores"] = statScoresVec
    if returnCurveDetails:
        outDict["smLogVMat"] = smLogVMat
        outDict["centersVec"] = centersVec
        outDict["innerVec"] = innerVec
        outDict["alphaHat"] = float(alphaHat)
        outDict["gammaBioVec"] = gammaBioVec
        outDict["activeIdxVec"] = activeIdxVec
        outDict["stSubVec"] = stSubVec
        outDict["subIdxVec"] = fitSubIdxVec
        outDict["xSubVec"] = xSubVec
    if returnAux:
        outDict["stratumIdx"] = stratumIdxVec
        outDict["sigmaLocMat"] = sigmaLocMat
        outDict["activeIdxVec"] = activeIdxVec
    return outDict


def detectDeadLociC(
    centeredMat,
    validMaskVec=None,
    baselinesMat=None,
    activeIdxVec=None,
    int stepBP=50,
):
    """Detect runs of dead loci across replicates in a centered matrix."""
    zMat = checkContig2dF64C(
        centeredMat,
        "centeredMat",
        allowEmpty=True,
        requireFinite=True,
    )
    checkPosIntC(stepBP, "stepBP")
    cdef int m = <int>zMat.shape[0]
    cdef Py_ssize_t n = zMat.shape[1]
    if n == 0 or m < 2:
        return np.zeros(n, dtype=bool)

    maskU8Vec, nMaskValid = checkValidMaskU8C(
        validMaskVec,
        n,
        "validMaskVec",
        materializeIfNone=False,
    )
    if maskU8Vec is not None:
        if nMaskValid < DEAD_LOCI_MIN_VALID:
            return np.zeros(n, dtype=bool)
        validIdxVec = np.ascontiguousarray(np.flatnonzero(maskU8Vec), dtype=np.int64)
    else:
        if n < DEAD_LOCI_MIN_VALID:
            return np.zeros(n, dtype=bool)
        validIdxVec = np.arange(n, dtype=np.int64)

    if activeIdxVec is None:
        actArr = np.arange(m, dtype=np.int64)
    else:
        actArr = np.ascontiguousarray(activeIdxVec, dtype=np.int64)
        if actArr.ndim != 1 or actArr.shape[0] < 2:
            return np.zeros(n, dtype=bool)
        if int(np.min(actArr)) < 0 or int(np.max(actArr)) >= m:
            raise ValueError("`activeIdxVec` entries out of bounds")

    cdef bint hasBase = baselinesMat is not None
    if hasBase:
        baseArr = checkContig2dF64C(
            baselinesMat,
            "baselinesMat",
            allowEmpty=False,
            requireFinite=True,
        )
        if baseArr.shape[0] != m or baseArr.shape[1] != n:
            raise ValueError("`baselinesMat` shape must match `centeredMat`")
    else:
        baseArr = np.empty((1, 1), dtype=np.float64)

    cdef Py_ssize_t nValid = validIdxVec.shape[0]
    cdef int mAct = <int>actArr.shape[0]
    cdef double[:, ::1] zView = zMat
    cdef double[:, ::1] baseView = baseArr
    cdef long long[::1] actView = actArr
    cdef long long[::1] validIdxView = validIdxVec
    cdef const double *basePtr = &baseView[0, 0] if hasBase else NULL
    deadLocusValidVec = np.zeros(nValid, dtype=np.uint8)
    cdef uint8_t[::1] deadLocusValidView = deadLocusValidVec
    cdef int64_t nDeadLoci = 0
    with nogil:
        nDeadLoci = detectDeadLoci2d(
            &zView[0, 0],
            basePtr,
            <const int64_t *>&actView[0],
            mAct,
            <int64_t>n,
            <const int64_t *>&validIdxView[0],
            <int64_t>nValid,
            stepBP,
            &deadLocusValidView[0],
        )
    if nDeadLoci < 0:
        raise MemoryError("Failed to allocate dead-locus workspace")
    deadLocusMaskVec = np.zeros(n, dtype=bool)
    cdef unsigned char[::1] outView = deadLocusMaskVec.view(np.uint8)
    cdef Py_ssize_t vPos
    if nDeadLoci > 0:
        with nogil:
            for vPos in range(nValid):
                if deadLocusValidView[vPos] != 0:
                    outView[validIdxView[vPos]] = 1
    return deadLocusMaskVec


def estimateBgScoreAutocorrC(
    meanVec,
    seVec,
    scoresVec,
    validMaskVec=None,
    double tauBgSq=0.0,
    double minEffect=0.0,
    int stepBP=50,
    int maxFitLoci=200000,
    acfMaxLagBP=None,
    bint recomputeScores=False,
):
    """Estimate lag autocorrelation, center, and scale of background scores on a track."""
    meanArrVec = checkContig1dF64C(
        meanVec, "meanVec", allowEmpty=True, requireFinite=True
    )
    seArrVec = checkContig1dF64C(
        seVec, "seVec", allowEmpty=True, requireFinite=True
    )
    scoreArrVec = checkContig1dF64C(
        scoresVec, "scoresVec", allowEmpty=True, requireFinite=True
    )
    cdef Py_ssize_t n = meanArrVec.shape[0]
    if seArrVec.shape[0] != n or scoreArrVec.shape[0] != n:
        raise ValueError("`meanVec`, `seVec`, and `scoresVec` must have equal length")
    checkNonNegFiniteF64C(tauBgSq, "tauBgSq")
    checkFiniteF64C(minEffect, "minEffect")
    checkPosIntC(stepBP, "stepBP")
    checkPosIntC(maxFitLoci, "maxFitLoci")

    cdef int maxLagCapBP = <int>_DEFAULT_ACF_MAX_LAG_BP
    cdef int maxLagBP = 4000
    cdef double acfLagVal
    if acfMaxLagBP is not None:
        if isinstance(acfMaxLagBP, (bool, np.bool_)):
            raise ValueError("`acfMaxLagBP` must be a finite positive number")
        acfLagVal = float(acfMaxLagBP)
        checkPosFiniteF64C(acfLagVal, "acfMaxLagBP")
        if acfLagVal > <double>maxLagCapBP:
            maxLagBP = maxLagCapBP
        elif acfLagVal > 4000.0:
            maxLagBP = <int>(acfLagVal + 0.5)
    cdef int dMax = maxLagBP // stepBP
    if dMax < 24:
        dMax = 24
    elif dMax > 500:
        dMax = 500

    bgAutocorrVec = np.zeros(dMax, dtype=np.float64)
    if n < 4:
        return {
            "bgScoreAutocorrVec": bgAutocorrVec,
            "bgScoreSampleCount": 0,
            "bgNullCenter": 0.0,
            "bgNullScale": 1.0,
        }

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
            if nMaskValid >= 32
            else np.empty(0, dtype=np.int64)
        )
    else:
        validIdxVec = np.arange(n, dtype=np.int64)

    cdef Py_ssize_t nValid = validIdxVec.shape[0]
    if nValid < 32:
        return {
            "bgScoreAutocorrVec": bgAutocorrVec,
            "bgScoreSampleCount": 0,
            "bgNullCenter": 0.0,
            "bgNullScale": 1.0,
        }

    cdef const unsigned char[::1] maskU8View
    cdef const unsigned char *maskPtr = NULL
    if maskU8Vec is not None:
        maskU8View = maskU8Vec
        maskPtr = &maskU8View[0]

    cdef Py_ssize_t acMaxPairs = maxFitLoci if maxFitLoci < 50000 else 50000
    cdef Py_ssize_t acCutStride = nValid // acMaxPairs if nValid > acMaxPairs else 1
    acCutIdxVec = np.ascontiguousarray(validIdxVec[::acCutStride], dtype=np.int64)

    cdef double acMinEff = minEffect if minEffect > 0.0 else 0.0
    cdef Py_ssize_t acPairBudget = 2000000 if recomputeScores else 10000000
    cdef Py_ssize_t acLagFloor = 4096 if recomputeScores else 8192
    cdef Py_ssize_t acLagPairs = acPairBudget // dMax
    if acLagPairs < acLagFloor:
        acLagPairs = acLagFloor
    if acLagPairs > acMaxPairs:
        acLagPairs = acMaxPairs

    cdef double[::1] meanView = meanArrVec
    cdef double[::1] seView = seArrVec
    cdef double[::1] scoreView = scoreArrVec
    cdef long long[::1] validIdxView = validIdxVec
    cdef long long[::1] acCutIdxView = acCutIdxVec
    stratumDfVec = np.array([np.inf], dtype=np.float64)
    cdef double[::1] stratumDfView = stratumDfVec
    cdef double[::1] acScoreSubView
    cdef double bgScoreCut = 2.5

    if recomputeScores:
        acScoreSubVec = np.empty(acCutIdxVec.shape[0], dtype=np.float64)
        acScoreSubView = acScoreSubVec
        with nogil:
            _evalUnflooredScoreSubC(
                acCutIdxView,
                meanView,
                seView,
                NULL,
                stratumDfView,
                tauBgSq,
                acMinEff,
                _SCORE_MODE_WALD,
                acScoreSubView,
            )
        bgScoreCut = _estimateBgScoreCut(acScoreSubVec)
    else:
        bgScoreCut = _estimateBgScoreCut(scoreArrVec[acCutIdxVec])

    cdef double[::1] bgAutocorrView = bgAutocorrVec
    cdef double[::1] acSxxView = np.empty(dMax, dtype=np.float64)
    cdef double[::1] acSyyView = np.empty(dMax, dtype=np.float64)
    cdef double[::1] acSxyView = np.empty(dMax, dtype=np.float64)
    cdef double[::1] acPairCntView = np.empty(dMax, dtype=np.float64)
    cdef Py_ssize_t bgSampleCount = 0
    cdef double bgNullCenter = 0.0, bgNullScale = 1.0

    with nogil:
        _bgScoreAutocorrC(
            maskPtr,
            validIdxView,
            meanView,
            scoreView,
            seView,
            NULL,
            stratumDfView,
            tauBgSq,
            acMinEff,
            _SCORE_MODE_WALD,
            1 if recomputeScores else 0,
            bgScoreCut,
            dMax,
            acLagPairs,
            acSxxView,
            acSyyView,
            acSxyView,
            acPairCntView,
            bgAutocorrView,
            &bgSampleCount,
            &bgNullCenter,
            &bgNullScale,
        )

    return {
        "bgScoreAutocorrVec": bgAutocorrVec,
        "bgScoreSampleCount": int(bgSampleCount),
        "bgNullCenter": float(bgNullCenter),
        "bgNullScale": float(bgNullScale),
    }
