# cython: language_level=3

"""Cython declarations for centralized nogil scans and boundary validators."""


cdef int allFinitePtrF64C(const double *ptr, Py_ssize_t n) noexcept nogil
cdef int allFinitePtrF32C(const float *ptr, Py_ssize_t n) noexcept nogil
cdef int allFiniteStrided2dF64C(const double[:, :] matView) noexcept nogil
cdef int allFiniteStrided2dF32C(const float[:, :] matView) noexcept nogil
cdef int indicesInBoundsC(const long long *ptr, Py_ssize_t n, Py_ssize_t upperBound) noexcept nogil
cdef Py_ssize_t countNonZeroU8C(const unsigned char *ptr, Py_ssize_t n) noexcept nogil
cdef int maskedRowsFiniteF64C(
    const double[:, :] matView,
    const long long *activeIdxPtr,
    int numActive,
    const unsigned char *validMaskPtr,
) noexcept nogil
cdef int maskedRowsFiniteF32C(
    const float[:, :] matView,
    const long long *activeIdxPtr,
    int numActive,
    const unsigned char *validMaskPtr,
) noexcept nogil

cdef int checkPosIntC(Py_ssize_t val, str name) except -1
cdef int checkNonNegIntC(Py_ssize_t val, str name) except -1
cdef int checkFiniteF64C(double val, str name) except -1
cdef int checkPosFiniteF64C(double val, str name) except -1
cdef int checkNonNegFiniteF64C(double val, str name) except -1
cdef int checkUnitIntervalF64C(
    double val,
    str name,
    bint includeZero=*,
    bint includeOne=*,
) except -1

cdef object checkContig1dF64C(
    object arr,
    str name,
    bint allowEmpty=*,
    bint requireFinite=*,
)
cdef object checkContig2dF64C(
    object arr,
    str name,
    bint allowEmpty=*,
    bint requireFinite=*,
)
cdef object checkContig2dF32C(
    object arr,
    str name,
    bint allowEmpty=*,
    bint requireFinite=*,
)
cdef tuple checkTrackMat2dC(
    object trackMat,
    str name,
    int minRows=*,
    bint allowEmptyCols=*,
)
cdef object checkIndexVec1dC(
    object idxVec,
    str name,
    Py_ssize_t upperBound,
    Py_ssize_t minLen=*,
)
cdef tuple checkValidMaskU8C(
    object validMaskVec,
    Py_ssize_t expectedLen,
    str name,
    bint materializeIfNone=*,
)
cdef int checkMaskedRowsFiniteC(
    object signalMat,
    int isFloat32,
    object activeIdxArr,
    object validMaskU8Vec,
    str name,
) except -1
cdef object checkThresholdMatC(
    object threshMat,
    int numActiveReps,
    str name,
)
cdef int checkBudgetParamsC(
    double minBudget,
    double maxBudget,
    double minLogLikGain,
    double minClassSeparation,
) except -1
