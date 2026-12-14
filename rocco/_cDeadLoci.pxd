# cython: language_level=3

"""Cython declarations for shared C dead-locus detection routines"""

from libc.stdint cimport int64_t, uint8_t

cdef extern from "_cDeadLoci.h":
    enum:
        DEAD_LOCI_MIN_VALID

    ctypedef enum DeadLociStatus:
        DEAD_LOCI_OK = 0
        DEAD_LOCI_ERR_ARG = -1
        DEAD_LOCI_ERR_NOMEM = -2

    ctypedef struct DeadLociWork:
        pass

    DeadLociWork *deadLociAlloc(
        const int64_t *validIdxVec,
        int64_t nValid,
        int mAct,
        int stepBP,
        int hasY,
    ) noexcept nogil

    void deadLociFree(DeadLociWork *work) noexcept nogil

    void deadLociPass1Row(
        DeadLociWork *work,
        const uint8_t *uYRow,
        const uint8_t *zZeroRow,
    ) noexcept nogil

    int deadLociPreparePass2(DeadLociWork *work) noexcept nogil

    void deadLociPass2Row(
        DeadLociWork *work,
        int repPos,
        const uint8_t *uYRow,
    ) noexcept nogil

    int64_t deadLociFinalize(
        DeadLociWork *work,
        uint8_t *deadLocusOutVec,
    ) noexcept nogil

    int64_t detectDeadLoci2d(
        const double *zMat,
        const double *baseMat,
        const int64_t *activeIdxVec,
        int mAct,
        int64_t nCols,
        const int64_t *validIdxVec,
        int64_t nValid,
        int stepBP,
        uint8_t *deadLocusOutVec,
    ) noexcept nogil

    void dilateBoolMask(
        const uint8_t *srcMaskVec,
        uint8_t *dstMaskVec,
        int64_t n,
        int leftRadius,
        int rightRadius,
    ) noexcept nogil
