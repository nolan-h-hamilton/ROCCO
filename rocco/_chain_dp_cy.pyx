# cython: language_level=3
# cython: boundscheck=False
# cython: wraparound=False
# cython: cdivision=True
# cython: initializedcheck=False

from libc.stddef cimport size_t
from libc.stdint cimport int64_t, uint8_t

import numpy as np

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


def solve_penalized_chain(scores, switch_costs, double selection_penalty):
    """Wrap _chain_dp solver and return solution."""
    scoresVec = np.ascontiguousarray(scores, dtype=np.float64)
    if scoresVec.ndim != 1:
        raise ValueError("`scores` must be one-dimensional")
    cdef Py_ssize_t n = scoresVec.shape[0]
    if n <= 0:
        raise ValueError("`scores` cannot be empty")

    switchCostsVec = np.ascontiguousarray(switch_costs, dtype=np.float64)
    if switchCostsVec.ndim != 1:
        raise ValueError("`switch_costs` must be one-dimensional")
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
