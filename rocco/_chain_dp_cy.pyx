# cython: language_level=3
# cython: boundscheck=False
# cython: wraparound=False
# cython: cdivision=True
# cython: initializedcheck=False

from libc.stddef cimport size_t
from libc.stdint cimport int64_t, uint8_t

import numpy as np

from ._cChecking cimport (
    checkContig1dF64C,
    checkContig2dF64C,
    checkFiniteF64C,
    checkValidMaskU8C,
)

# cython binding for ROCCO-ILP solver in _chain_dp.c
cdef extern from "_chain_dp.h":
    cdef enum ChainDpStatus:
        CHAIN_DP_OK = 0
        CHAIN_DP_ERR_ARG = -1
        CHAIN_DP_ERR_NOMEM = -2

    int solvePenalizedChain(
        const double *scoresVec,
        const double *switchCostsVec,
        size_t n,
        double selectionPenalty,
        uint8_t *solutionVec,
        double *bestValOut,
        int64_t *bestCountOut,
    ) noexcept nogil

    int rollingMedianBaseline(
        const double *valuesMat,
        const uint8_t *validMaskVec,
        size_t m,
        size_t n,
        size_t windowBins,
        double *baselineMat,
    ) noexcept nogil


def solve_penalized_chain(scores, switch_costs, double selection_penalty):
    """Wrap _chain_dp solver and return solution."""
    checkFiniteF64C(selection_penalty, "selection_penalty")
    scoresVec = checkContig1dF64C(scores, "scores", allowEmpty=False, requireFinite=True)
    cdef Py_ssize_t n = scoresVec.shape[0]

    switchCostsVec = checkContig1dF64C(
        switch_costs,
        "switch_costs",
        allowEmpty=(n <= 1),
        requireFinite=True,
    )
    if n > 1 and switchCostsVec.shape[0] != n - 1:
        raise ValueError("`switch_costs` must have length len(scores) - 1")

    solutionVec = np.empty(n, dtype=np.uint8)

    cdef const double[::1] scoresView = scoresVec
    cdef const double[::1] switchCostsView = switchCostsVec
    cdef uint8_t[::1] solutionView = solutionVec
    cdef const double *switchCostsPtr = &switchCostsView[0] if n > 1 else NULL
    cdef double bestVal = 0.0
    cdef int64_t bestCount = 0
    cdef int status

    with nogil:
        status = solvePenalizedChain(
            &scoresView[0],
            switchCostsPtr,
            <size_t>n,
            selection_penalty,
            &solutionView[0],
            &bestVal,
            &bestCount,
        )

    if status == CHAIN_DP_ERR_NOMEM:
        raise MemoryError("Failed to allocate chain DP backpointer buffers")
    if status != CHAIN_DP_OK:
        raise ValueError("Invalid arguments passed to `solvePenalizedChain`")

    return solutionVec, float(bestVal), int(bestCount)


def rolling_median_baseline(values, Py_ssize_t window_bins, valid_mask=None):
    """Compute a masked sliding-window median baseline for a 2D replicate matrix."""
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
    maskU8, _ = checkValidMaskU8C(valid_mask, n, "valid_mask", materializeIfNone=False)
    if maskU8 is not None:
        maskView = maskU8
        maskPtr = &maskView[0]

    baselineMat = np.empty((m, n), dtype=np.float64)
    cdef const double[:, ::1] valuesView = valuesMat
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

    if status == CHAIN_DP_ERR_NOMEM:
        raise MemoryError("Failed to allocate rolling median workspace")
    if status != CHAIN_DP_OK:
        raise ValueError("Invalid arguments passed to `rollingMedianBaseline`")

    return baselineMat
