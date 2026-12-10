# cython: language_level=3
# cython: boundscheck=False
# cython: wraparound=False
# cython: cdivision=True
# cython: initializedcheck=False

"""Centralized nogil array scans and Cython boundary validators."""

from libc.math cimport isfinite

import numpy as np


cdef int allFinitePtrF64C(const double *ptr, Py_ssize_t n) noexcept nogil:
    cdef Py_ssize_t i
    for i in range(n):
        if not isfinite(ptr[i]):
            return 0
    return 1


cdef int allFinitePtrF32C(const float *ptr, Py_ssize_t n) noexcept nogil:
    cdef Py_ssize_t i
    for i in range(n):
        if not isfinite(<double>ptr[i]):
            return 0
    return 1


cdef int allFiniteStrided2dF64C(const double[:, :] matView) noexcept nogil:
    cdef Py_ssize_t m = matView.shape[0]
    cdef Py_ssize_t n = matView.shape[1]
    cdef Py_ssize_t i, j
    for i in range(m):
        for j in range(n):
            if not isfinite(matView[i, j]):
                return 0
    return 1


cdef int allFiniteStrided2dF32C(const float[:, :] matView) noexcept nogil:
    cdef Py_ssize_t m = matView.shape[0]
    cdef Py_ssize_t n = matView.shape[1]
    cdef Py_ssize_t i, j
    for i in range(m):
        for j in range(n):
            if not isfinite(<double>matView[i, j]):
                return 0
    return 1


cdef int indicesInBoundsC(
    const long long *ptr,
    Py_ssize_t n,
    Py_ssize_t upperBound,
) noexcept nogil:
    cdef Py_ssize_t i
    cdef long long idxVal
    for i in range(n):
        idxVal = ptr[i]
        if idxVal < 0 or idxVal >= upperBound:
            return 0
    return 1


cdef Py_ssize_t countNonZeroU8C(const unsigned char *ptr, Py_ssize_t n) noexcept nogil:
    cdef Py_ssize_t i, count = 0
    for i in range(n):
        if ptr[i] != 0:
            count += 1
    return count


cdef int maskedRowsFiniteF64C(
    const double[:, :] matView,
    const long long *activeIdxPtr,
    int numActive,
    const unsigned char *validMaskPtr,
) noexcept nogil:
    cdef Py_ssize_t n = matView.shape[1]
    cdef int a, rowIdx
    cdef Py_ssize_t j
    for a in range(numActive):
        rowIdx = <int>activeIdxPtr[a]
        if validMaskPtr == NULL:
            for j in range(n):
                if not isfinite(matView[rowIdx, j]):
                    return 0
        else:
            for j in range(n):
                if validMaskPtr[j] != 0 and not isfinite(matView[rowIdx, j]):
                    return 0
    return 1


cdef int maskedRowsFiniteF32C(
    const float[:, :] matView,
    const long long *activeIdxPtr,
    int numActive,
    const unsigned char *validMaskPtr,
) noexcept nogil:
    cdef Py_ssize_t n = matView.shape[1]
    cdef int a, rowIdx
    cdef Py_ssize_t j
    for a in range(numActive):
        rowIdx = <int>activeIdxPtr[a]
        if validMaskPtr == NULL:
            for j in range(n):
                if not isfinite(<double>matView[rowIdx, j]):
                    return 0
        else:
            for j in range(n):
                if validMaskPtr[j] != 0 and not isfinite(<double>matView[rowIdx, j]):
                    return 0
    return 1


cdef int checkPosIntC(Py_ssize_t val, str name) except -1:
    if val <= 0:
        raise ValueError(f"`{name}` must be a positive integer")
    return 0


cdef int checkNonNegIntC(Py_ssize_t val, str name) except -1:
    if val < 0:
        raise ValueError(f"`{name}` must be non-negative")
    return 0


cdef int checkFiniteF64C(double val, str name) except -1:
    if not isfinite(val):
        raise ValueError(f"`{name}` must be finite")
    return 0


cdef int checkPosFiniteF64C(double val, str name) except -1:
    if not isfinite(val) or val <= 0.0:
        raise ValueError(f"`{name}` must be a positive finite number")
    return 0


cdef int checkNonNegFiniteF64C(double val, str name) except -1:
    if not isfinite(val) or val < 0.0:
        raise ValueError(f"`{name}` must be finite and non-negative")
    return 0


cdef int checkUnitIntervalF64C(
    double val,
    str name,
    bint includeZero=True,
    bint includeOne=True,
) except -1:
    if not isfinite(val):
        raise ValueError(f"`{name}` must be finite")
    if includeZero:
        if val < 0.0:
            raise ValueError(f"`{name}` must lie in [0, 1]")
    else:
        if val <= 0.0:
            raise ValueError(f"`{name}` must lie in (0, 1]")
    if includeOne:
        if val > 1.0:
            raise ValueError(f"`{name}` must lie in [0, 1]")
    else:
        if val >= 1.0:
            raise ValueError(f"`{name}` must lie in [0, 1)")
    return 0


cdef inline object _preserveContigC(object arr, object targetDtype):
    if isinstance(arr, np.ndarray) and arr.dtype == targetDtype and arr.flags.c_contiguous:
        return arr
    return np.ascontiguousarray(arr, dtype=targetDtype)


cdef object checkContig1dF64C(
    object arr,
    str name,
    bint allowEmpty=False,
    bint requireFinite=True,
):
    arrVec = _preserveContigC(arr, np.dtype(np.float64))
    if arrVec.ndim != 1:
        raise ValueError(f"`{name}` must be one-dimensional")
    cdef Py_ssize_t n = arrVec.shape[0]
    if not allowEmpty and n <= 0:
        raise ValueError(f"`{name}` cannot be empty")
    cdef const double[::1] view
    cdef int ok = 1
    if requireFinite and n > 0:
        view = arrVec
        with nogil:
            ok = allFinitePtrF64C(&view[0], n)
        if not ok:
            raise ValueError(f"`{name}` contains non-finite values")
    return arrVec


cdef object checkContig2dF64C(
    object arr,
    str name,
    bint allowEmpty=False,
    bint requireFinite=True,
):
    arrMat = _preserveContigC(arr, np.dtype(np.float64))
    if arrMat.ndim != 2:
        raise ValueError(f"`{name}` must be two-dimensional")
    cdef Py_ssize_t m = arrMat.shape[0]
    cdef Py_ssize_t n = arrMat.shape[1]
    if not allowEmpty and (m <= 0 or n <= 0):
        raise ValueError(f"`{name}` must be non-empty")
    cdef const double[:, ::1] view
    cdef int ok = 1
    if requireFinite and m > 0 and n > 0:
        view = arrMat
        with nogil:
            ok = allFinitePtrF64C(&view[0, 0], m * n)
        if not ok:
            raise ValueError(f"`{name}` contains non-finite values")
    return arrMat


cdef object checkContig2dF32C(
    object arr,
    str name,
    bint allowEmpty=False,
    bint requireFinite=True,
):
    arrMat = _preserveContigC(arr, np.dtype(np.float32))
    if arrMat.ndim != 2:
        raise ValueError(f"`{name}` must be two-dimensional")
    cdef Py_ssize_t m = arrMat.shape[0]
    cdef Py_ssize_t n = arrMat.shape[1]
    if not allowEmpty and (m <= 0 or n <= 0):
        raise ValueError(f"`{name}` must be non-empty")
    cdef const float[:, ::1] view
    cdef int ok = 1
    if requireFinite and m > 0 and n > 0:
        view = arrMat
        with nogil:
            ok = allFinitePtrF32C(&view[0, 0], m * n)
        if not ok:
            raise ValueError(f"`{name}` contains non-finite values")
    return arrMat


cdef tuple checkTrackMat2dC(
    object trackMat,
    str name,
    int minRows=1,
    bint allowEmptyCols=False,
):
    signalMat = trackMat if isinstance(trackMat, np.ndarray) else np.asarray(trackMat)
    if signalMat.ndim != 2:
        raise ValueError(f"`{name}` must be two-dimensional")
    cdef Py_ssize_t m = signalMat.shape[0]
    cdef Py_ssize_t n = signalMat.shape[1]
    if m < minRows:
        raise ValueError(f"`{name}` must have at least {minRows} rows")
    if not allowEmptyCols and n <= 0:
        raise ValueError(f"`{name}` must be non-empty")
    cdef int isFloat32 = 1 if signalMat.dtype == np.float32 else 0
    if not isFloat32 and signalMat.dtype != np.float64:
        signalMat = np.asarray(signalMat, dtype=np.float64)
    return signalMat, isFloat32


cdef object checkIndexVec1dC(
    object idxVec,
    str name,
    Py_ssize_t upperBound,
    Py_ssize_t minLen=1,
):
    idxArr = _preserveContigC(idxVec, np.dtype(np.int64))
    if idxArr.ndim != 1 or idxArr.shape[0] < minLen:
        raise ValueError(f"`{name}` must contain at least {minLen} indices")
    cdef Py_ssize_t n = idxArr.shape[0]
    cdef const long long[::1] view
    cdef int ok = 1
    if n > 0:
        view = idxArr
        with nogil:
            ok = indicesInBoundsC(&view[0], n, upperBound)
        if not ok:
            raise ValueError(f"`{name}` entries out of bounds")
    return idxArr


cdef tuple checkValidMaskU8C(
    object validMaskVec,
    Py_ssize_t expectedLen,
    str name,
    bint materializeIfNone=False,
):
    if validMaskVec is None:
        if materializeIfNone:
            return np.ones(expectedLen, dtype=np.uint8), expectedLen
        return None, expectedLen
    # preserve contiguous bool buffers via zero-copy uint8 view
    if isinstance(validMaskVec, np.ndarray) and validMaskVec.dtype == np.bool_:
        maskBoolVec = validMaskVec
    else:
        maskBoolVec = np.asarray(validMaskVec, dtype=bool)
    if maskBoolVec.ndim != 1 or maskBoolVec.shape[0] != expectedLen:
        raise ValueError(f"`{name}` must have length matching locus count")
    if maskBoolVec.flags.c_contiguous:
        maskU8Vec = maskBoolVec.view(np.uint8)
    else:
        maskU8Vec = np.ascontiguousarray(maskBoolVec, dtype=np.uint8)
    cdef const unsigned char[::1] maskView
    cdef Py_ssize_t numValid = 0
    if expectedLen > 0:
        maskView = maskU8Vec
        with nogil:
            numValid = countNonZeroU8C(&maskView[0], expectedLen)
    return maskU8Vec, numValid


cdef int checkMaskedRowsFiniteC(
    object signalMat,
    int isFloat32,
    object activeIdxArr,
    object validMaskU8Vec,
    str name,
) except -1:
    cdef const long long[::1] activeView
    cdef const unsigned char[::1] maskView
    cdef const unsigned char *maskPtr = NULL
    cdef int numActive = <int>activeIdxArr.shape[0]
    cdef Py_ssize_t n = signalMat.shape[1]
    cdef const float[:, :] f32View
    cdef const double[:, :] f64View
    cdef int ok = 1

    if numActive <= 0 or n <= 0:
        return 0
    activeView = activeIdxArr
    if validMaskU8Vec is not None:
        maskView = validMaskU8Vec
        maskPtr = &maskView[0]
    if isFloat32:
        f32View = signalMat
        with nogil:
            ok = maskedRowsFiniteF32C(f32View, &activeView[0], numActive, maskPtr)
    else:
        f64View = signalMat
        with nogil:
            ok = maskedRowsFiniteF64C(f64View, &activeView[0], numActive, maskPtr)
    if not ok:
        raise ValueError(f"`{name}` contains non-finite values on valid loci")
    return 0


cdef object checkThresholdMatC(
    object threshMat,
    int numActiveReps,
    str name,
):
    threshArrMat = _preserveContigC(threshMat, np.dtype(np.float64))
    if threshArrMat.ndim != 2 or threshArrMat.shape[0] <= 0 or threshArrMat.shape[1] != numActiveReps:
        raise ValueError(f"`{name}` must have shape (nThresholds, mActive)")
    cdef const double[:, ::1] view = threshArrMat
    cdef Py_ssize_t total = threshArrMat.shape[0] * threshArrMat.shape[1]
    cdef int ok = 1
    with nogil:
        ok = allFinitePtrF64C(&view[0, 0], total)
    if not ok:
        raise ValueError(f"`{name}` must contain finite threshold values")
    return threshArrMat


cdef int checkBudgetParamsC(
    double minBudget,
    double maxBudget,
    double minLogLikGain,
    double minClassSeparation,
) except -1:
    checkUnitIntervalF64C(minBudget, "minBudget", True, True)
    checkUnitIntervalF64C(maxBudget, "maxBudget", False, True)
    if minBudget > maxBudget:
        raise ValueError("`minBudget` must not exceed `maxBudget`")
    checkNonNegFiniteF64C(minLogLikGain, "minLogLikGain")
    checkUnitIntervalF64C(minClassSeparation, "minClassSeparation", True, False)
    return 0


def allFinite1dF64(const double[::1] vec) -> bool:
    """Return True if all entries of a contiguous 1D float64 vector are finite."""
    cdef Py_ssize_t n = vec.shape[0]
    cdef int ok = 1
    if n > 0:
        with nogil:
            ok = allFinitePtrF64C(&vec[0], n)
    return bool(ok)


def allFinite2dF64(const double[:, ::1] mat) -> bool:
    """Return True if all entries of a contiguous 2D float64 matrix are finite."""
    cdef Py_ssize_t total = mat.shape[0] * mat.shape[1]
    cdef int ok = 1
    if total > 0:
        with nogil:
            ok = allFinitePtrF64C(&mat[0, 0], total)
    return bool(ok)


def allFinite1dF32(const float[::1] vec) -> bool:
    """Return True if all entries of a contiguous 1D float32 vector are finite."""
    cdef Py_ssize_t n = vec.shape[0]
    cdef int ok = 1
    if n > 0:
        with nogil:
            ok = allFinitePtrF32C(&vec[0], n)
    return bool(ok)


def allFinite2dF32(const float[:, ::1] mat) -> bool:
    """Return True if all entries of a contiguous 2D float32 matrix are finite."""
    cdef Py_ssize_t total = mat.shape[0] * mat.shape[1]
    cdef int ok = 1
    if total > 0:
        with nogil:
            ok = allFinitePtrF32C(&mat[0, 0], total)
    return bool(ok)
