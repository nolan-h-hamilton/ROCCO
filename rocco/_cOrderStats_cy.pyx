# cython: language_level=3
# cython: boundscheck=False
# cython: wraparound=False
# cython: cdivision=True
# cython: initializedcheck=False

"""Cython interface for shared C order statistics and moving medians"""

from libc.math cimport isfinite
from libc.stddef cimport size_t
from libc.stdint cimport uint8_t

import numpy as np

from ._cChecking cimport (
    checkContig1dF64C,
    checkContig2dF64C,
    checkFiniteF64C,
    checkUnitIntervalF64C,
    checkValidMaskU8C,
)
from ._cOrderStats cimport (
    MOVMED_EDGE_EXTEND,
    MOVMED_PADVALUE,
    MovMedianEndMode,
    ORDER_STATS_ERR_NOMEM,
    ORDER_STATS_OK,
    medianInPlace,
    movMedian1d,
    percentileInPlace,
    quantileInPlace,
    quantilesInPlace,
    rollingMedianBaseline,
    selectNthInPlace,
)


def selectNth1d(values, Py_ssize_t targetRank):
    """Select the order statistic at `targetRank` on a copy of a 1D vector."""
    srcVec = checkContig1dF64C(values, "values", allowEmpty=False, requireFinite=True)
    cdef Py_ssize_t n = srcVec.shape[0]
    if targetRank < 0 or targetRank >= n:
        raise ValueError("`targetRank` must satisfy 0 <= targetRank < len(values)")

    bufVec = np.array(srcVec, dtype=np.float64, copy=True)
    cdef double[::1] bufView = bufVec
    cdef int status
    with nogil:
        status = selectNthInPlace(&bufView[0], <size_t>n, <size_t>targetRank)
    if status != ORDER_STATS_OK:
        raise ValueError("Bad arguments passed to `selectNthInPlace`")
    return float(bufVec[targetRank]), bufVec


def median1d(values) -> float:
    """Compute the median of a 1D vector."""
    srcVec = checkContig1dF64C(values, "values", allowEmpty=False, requireFinite=True)
    bufVec = np.array(srcVec, dtype=np.float64, copy=True)
    cdef double[::1] bufView = bufVec
    cdef Py_ssize_t n = bufVec.shape[0]
    cdef double medVal
    with nogil:
        medVal = medianInPlace(&bufView[0], <size_t>n)
    return float(medVal)


def quantile1d(values, double prob) -> float:
    """Compute an R-7 quantile of a 1D vector."""
    srcVec = checkContig1dF64C(values, "values", allowEmpty=False, requireFinite=True)
    checkUnitIntervalF64C(prob, "prob", True, True)
    bufVec = np.array(srcVec, dtype=np.float64, copy=True)
    cdef double[::1] bufView = bufVec
    cdef Py_ssize_t n = bufVec.shape[0]
    cdef double qVal
    with nogil:
        qVal = quantileInPlace(&bufView[0], <size_t>n, prob)
    return float(qVal)


def percentile1d(values, double pct) -> float:
    """Compute an R-7 percentile in [0, 100] of a 1D vector."""
    srcVec = checkContig1dF64C(values, "values", allowEmpty=False, requireFinite=True)
    checkFiniteF64C(pct, "pct")
    if pct < 0.0 or pct > 100.0:
        raise ValueError("`pct` must lie in [0, 100]")
    bufVec = np.array(srcVec, dtype=np.float64, copy=True)
    cdef double[::1] bufView = bufVec
    cdef Py_ssize_t n = bufVec.shape[0]
    cdef double pVal
    with nogil:
        pVal = percentileInPlace(&bufView[0], <size_t>n, pct)
    return float(pVal)


def quantiles1d(values, probs):
    """Compute multiple R-7 quantiles of a 1D vector in a single selection pass."""
    srcVec = checkContig1dF64C(values, "values", allowEmpty=False, requireFinite=True)
    probsVec = checkContig1dF64C(probs, "probs", allowEmpty=True, requireFinite=True)
    cdef Py_ssize_t n = srcVec.shape[0]
    cdef Py_ssize_t numProbs = probsVec.shape[0]
    if numProbs == 0:
        return np.empty(0, dtype=np.float64)

    bufVec = np.array(srcVec, dtype=np.float64, copy=True)
    outVec = np.empty(numProbs, dtype=np.float64)
    cdef double[::1] bufView = bufVec
    cdef const double[::1] probsView = probsVec
    cdef double[::1] outView = outVec
    cdef int status
    with nogil:
        status = quantilesInPlace(
            &bufView[0],
            <size_t>n,
            &probsView[0],
            <size_t>numProbs,
            &outView[0],
        )
    if status == ORDER_STATS_ERR_NOMEM:
        raise MemoryError("Failed to allocate quantile workspace")
    if status != ORDER_STATS_OK:
        raise ValueError("`probs` entries must lie in [0, 1]")
    return outVec


def rollingMedian1d(values, Py_ssize_t windowBins, validMask=None, str endMode="padvalue"):
    """Compute a 1D moving median with the given boundary mode."""
    srcVec = checkContig1dF64C(
        values,
        "values",
        allowEmpty=False,
        requireFinite=(validMask is None),
    )
    cdef Py_ssize_t n = srcVec.shape[0]
    cdef MovMedianEndMode modeCode
    if endMode == "padvalue":
        modeCode = MOVMED_PADVALUE
    elif endMode == "edge_extend":
        modeCode = MOVMED_EDGE_EXTEND
    else:
        raise ValueError("`endMode` must be 'padvalue' or 'edge_extend'")

    if windowBins <= 0 or (windowBins % 2) == 0:
        raise ValueError("`windowBins` must be a positive odd integer")
    if modeCode == MOVMED_EDGE_EXTEND and windowBins > n:
        raise ValueError("`windowBins` must not exceed the vector length for edge_extend")

    cdef const uint8_t[::1] maskView
    cdef const uint8_t *maskPtr = NULL
    cdef const double[::1] srcView = srcVec
    cdef Py_ssize_t i
    cdef int validFinite = 1
    maskU8, _ = checkValidMaskU8C(validMask, n, "validMask", materializeIfNone=False)
    if maskU8 is not None:
        maskView = maskU8
        maskPtr = &maskView[0]
        # check that valid entries are finite
        with nogil:
            for i in range(n):
                if maskPtr[i] != 0 and not isfinite(srcView[i]):
                    validFinite = 0
                    break
        if validFinite == 0:
            raise ValueError("`values` contains non-finite values on valid loci")

    outVec = np.empty(n, dtype=np.float64)
    cdef double[::1] outView = outVec
    cdef int status
    with nogil:
        status = movMedian1d(
            &srcView[0],
            maskPtr,
            <size_t>n,
            <size_t>windowBins,
            modeCode,
            &outView[0],
            NULL,
        )
    if status == ORDER_STATS_ERR_NOMEM:
        raise MemoryError("Failed to allocate moving-median workspace")
    if status != ORDER_STATS_OK:
        raise ValueError("Bad arguments passed to `movMedian1d`")
    return outVec


def rolling_median_baseline(values, Py_ssize_t window_bins, valid_mask=None):
    """Compute a moving-median background for each row of a 2D matrix."""
    valuesMat = checkContig2dF64C(
        values,
        "values",
        allowEmpty=False,
        requireFinite=(valid_mask is None),
    )
    cdef Py_ssize_t m = valuesMat.shape[0]
    cdef Py_ssize_t n = valuesMat.shape[1]
    if window_bins <= 0 or window_bins > n or (window_bins % 2) == 0:
        raise ValueError("`window_bins` must be an odd value within the track length")

    cdef const uint8_t[::1] maskView
    cdef const uint8_t *maskPtr = NULL
    cdef const double[:, ::1] valuesView = valuesMat
    cdef Py_ssize_t r, c
    cdef int validFinite = 1
    maskU8, _ = checkValidMaskU8C(valid_mask, n, "valid_mask", materializeIfNone=False)
    if maskU8 is not None:
        maskView = maskU8
        maskPtr = &maskView[0]
        # check that valid entries are finite across rows
        with nogil:
            for r in range(m):
                for c in range(n):
                    if maskPtr[c] != 0 and not isfinite(valuesView[r, c]):
                        validFinite = 0
                        break
                if validFinite == 0:
                    break
        if validFinite == 0:
            raise ValueError("`values` contains non-finite values on valid loci")

    baselineMat = np.empty((m, n), dtype=np.float64)
    cdef double[:, ::1] baselineView = baselineMat
    cdef int status

    with nogil:
        status = rollingMedianBaseline(
            &valuesView[0, 0],
            maskPtr,
            <size_t>m,
            <size_t>n,
            <size_t>window_bins,
            &baselineView[0, 0],
        )

    if status == ORDER_STATS_ERR_NOMEM:
        raise MemoryError("Failed to allocate rolling median workspace")
    if status != ORDER_STATS_OK:
        raise ValueError("Bad arguments passed to `rollingMedianBaseline`")

    return baselineMat
