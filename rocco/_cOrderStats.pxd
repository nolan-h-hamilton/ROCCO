# cython: language_level=3

"""Cython declarations for shared C order-statistic routines"""

from libc.stddef cimport size_t
from libc.stdint cimport uint8_t

cdef extern from "_cOrderStats.h":
    ctypedef enum OrderStatsStatus:
        ORDER_STATS_OK = 0
        ORDER_STATS_ERR_ARG = -1
        ORDER_STATS_ERR_NOMEM = -2

    ctypedef enum MovMedianEndMode:
        MOVMED_PADVALUE = 0
        MOVMED_EDGE_EXTEND = 1

    ctypedef struct MovMedianWork:
        pass

    int selectNthInPlace(
        double *bufVec,
        size_t n,
        size_t targetRank,
    ) noexcept nogil

    double medianFromSorted(
        const double *sortedVec,
        size_t n,
    ) noexcept nogil

    double medianInPlace(
        double *bufVec,
        size_t n,
    ) noexcept nogil

    double medianMasked(
        const double *srcVec,
        const uint8_t *validMaskVec,
        size_t n,
        double *scratchVec,
    ) noexcept nogil

    double quantileFromSorted(
        const double *sortedVec,
        size_t n,
        double prob,
    ) noexcept nogil

    double quantileInPlace(
        double *bufVec,
        size_t n,
        double prob,
    ) noexcept nogil

    double percentileInPlace(
        double *bufVec,
        size_t n,
        double pct,
    ) noexcept nogil

    int quantilesSortedInPlace(
        double *bufVec,
        size_t n,
        const double *probsVec,
        size_t numProbs,
        double *outVec,
    ) noexcept nogil

    int quantilesInPlace(
        double *bufVec,
        size_t n,
        const double *probsVec,
        size_t numProbs,
        double *outVec,
    ) noexcept nogil

    MovMedianWork *movMedianAlloc(size_t maxWindow) noexcept nogil
    void movMedianFree(MovMedianWork *work) noexcept nogil

    int movMedian1d(
        const double *srcVec,
        const uint8_t *validMaskVec,
        size_t n,
        size_t windowBins,
        MovMedianEndMode endMode,
        double *outVec,
        MovMedianWork *work,
    ) noexcept nogil

    int rollingMedianBaseline(
        const double *valuesMat,
        const uint8_t *validMaskVec,
        size_t m,
        size_t n,
        size_t windowBins,
        double *baselineMat,
    ) noexcept nogil
