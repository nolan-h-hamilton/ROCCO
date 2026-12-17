"""Centralized scalar, path, array, and library-totals validation helpers."""

from __future__ import annotations

from collections.abc import Collection, Sized
from pathlib import Path
from typing import Any

import numpy as np

try:
    from . import _cChecking
except ImportError:
    _cChecking = None


def isBool(value: Any) -> bool:
    """Return True for Python or NumPy boolean values."""
    return isinstance(value, (bool, np.bool_))


def checkBool(value: Any, name: str) -> bool:
    """Validate that `value` is a boolean and return a Python bool."""
    if not isBool(value):
        raise ValueError(f"`{name}` must be a boolean")
    return bool(value)


def checkInt(
    value: Any,
    name: str,
    *,
    minVal: int | None = None,
    maxVal: int | None = None,
) -> int:
    """Validate an integer scalar with optional inclusive bounds."""
    if isBool(value) or not isinstance(value, (int, np.integer)):
        raise ValueError(f"`{name}` must be an integer")
    intVal = int(value)
    if minVal is not None and intVal < minVal:
        raise ValueError(f"`{name}` must be >= {minVal}, got {intVal}")
    if maxVal is not None and intVal > maxVal:
        raise ValueError(f"`{name}` must be <= {maxVal}, got {intVal}")
    return intVal


def checkFloat(
    value: Any,
    name: str,
    *,
    minVal: float | None = None,
    minStrict: bool = False,
    maxVal: float | None = None,
    maxStrict: bool = False,
) -> float:
    """Validate a finite numeric scalar with optional inclusive or strict bounds."""
    if isBool(value) or not isinstance(value, (int, float, np.integer, np.floating)):
        raise ValueError(f"`{name}` must be a finite number")
    floatVal = float(value)
    if not np.isfinite(floatVal):
        raise ValueError(f"`{name}` must be finite")
    if minVal is not None:
        if minStrict and not (floatVal > minVal):
            raise ValueError(f"`{name}` must be > {minVal}, got {floatVal}")
        if not minStrict and not (floatVal >= minVal):
            raise ValueError(f"`{name}` must be >= {minVal}, got {floatVal}")
    if maxVal is not None:
        if maxStrict and not (floatVal < maxVal):
            raise ValueError(f"`{name}` must be < {maxVal}, got {floatVal}")
        if not maxStrict and not (floatVal <= maxVal):
            raise ValueError(f"`{name}` must be <= {maxVal}, got {floatVal}")
    return floatVal


def checkUnitInterval(
    value: Any,
    name: str,
    *,
    includeZero: bool = True,
    includeOne: bool = True,
) -> float:
    """Validate a finite scalar in the unit interval with configurable endpoints."""
    return checkFloat(
        value,
        name,
        minVal=0.0,
        minStrict=not includeZero,
        maxVal=1.0,
        maxStrict=not includeOne,
    )


def checkOrderedBounds(
    lowVal: float,
    highVal: float,
    lowName: str,
    highName: str,
    *,
    strict: bool = False,
) -> tuple[float, float]:
    """Verify that `lowVal` does not exceed `highVal`."""
    if strict:
        if not (lowVal < highVal):
            raise ValueError(
                f"`{lowName}` ({lowVal}) must be < `{highName}` ({highVal})"
            )
    else:
        if not (lowVal <= highVal):
            raise ValueError(
                f"`{lowName}` ({lowVal}) must not exceed `{highName}` ({highVal})"
            )
    return lowVal, highVal


def checkStr(
    value: Any,
    name: str,
    *,
    allowNone: bool = False,
    strip: bool = True,
) -> str | None:
    """Validate a non-empty string, optionally permitting None."""
    if value is None:
        if allowNone:
            return None
        raise ValueError(f"`{name}` must be a non-empty string")
    if not isinstance(value, str):
        raise ValueError(f"`{name}` must be a non-empty string")
    text = value.strip() if strip else value
    if not text:
        raise ValueError(f"`{name}` must be a non-empty string")
    return text


def checkChoice(
    value: Any,
    name: str,
    choices: Collection[str],
    *,
    uppercase: bool = False,
    lowercase: bool = False,
    allowNone: bool = False,
) -> str | None:
    """Validate a string against an allowed set of choices."""
    parsed = checkStr(value, name, allowNone=allowNone, strip=True)
    if parsed is None:
        return None
    if uppercase:
        parsed = parsed.upper()
    elif lowercase:
        parsed = parsed.lower()
    if parsed not in choices:
        raise ValueError(
            f"Unsupported `{name}` {value!r}; expected one of {sorted(choices)}"
        )
    return parsed


def checkExistingFile(path: str | Path, name: str) -> Path:
    """Validate that `path` points to an existing regular file."""
    filePath = Path(path)
    if not filePath.is_file():
        raise FileNotFoundError(f"{name} not found: {filePath}")
    return filePath


def _asPreservedArray(
    values: Any,
    dtype: Any,
    contiguous: bool,
) -> np.ndarray:
    if dtype is None:
        arr = values if isinstance(values, np.ndarray) else np.asarray(values)
        if contiguous and not arr.flags.c_contiguous:
            return np.ascontiguousarray(arr)
        return arr
    targetDtype = np.dtype(dtype)
    if isinstance(values, np.ndarray) and values.dtype == targetDtype:
        if not contiguous or values.flags.c_contiguous:
            return values
        return np.ascontiguousarray(values)
    if contiguous:
        return np.ascontiguousarray(values, dtype=targetDtype)
    return np.asarray(values, dtype=targetDtype)


def checkArrayFinite(
    arr: np.ndarray,
    name: str,
    *,
    mask: np.ndarray | None = None,
) -> np.ndarray:
    """Check that all entries (or masked entries) of an array are finite without copying."""
    arrObj = arr if isinstance(arr, np.ndarray) else np.asarray(arr)
    if arrObj.size == 0:
        return arrObj
    if np.issubdtype(arrObj.dtype, np.integer) or arrObj.dtype == np.bool_:
        return arrObj

    if mask is None:
        if _cChecking is not None and arrObj.flags.c_contiguous:
            if arrObj.dtype == np.float64:
                if arrObj.ndim == 1:
                    isFinite = _cChecking.allFinite1dF64(arrObj)
                elif arrObj.ndim == 2:
                    isFinite = _cChecking.allFinite2dF64(arrObj)
                else:
                    isFinite = bool(np.all(np.isfinite(arrObj)))
            elif arrObj.dtype == np.float32:
                if arrObj.ndim == 1:
                    isFinite = _cChecking.allFinite1dF32(arrObj)
                elif arrObj.ndim == 2:
                    isFinite = _cChecking.allFinite2dF32(arrObj)
                else:
                    isFinite = bool(np.all(np.isfinite(arrObj)))
            else:
                isFinite = bool(np.all(np.isfinite(arrObj)))
        else:
            isFinite = bool(np.all(np.isfinite(arrObj)))
    else:
        maskVec = checkBoolMask(mask, expectedLen=int(arrObj.shape[-1]), name="mask")
        maskedView = arrObj[..., maskVec]
        isFinite = (
            True if maskedView.size == 0 else bool(np.all(np.isfinite(maskedView)))
        )

    if not isFinite:
        raise ValueError(f"`{name}` contains non-finite values")
    return arrObj


def check1dArray(
    values: Any,
    name: str,
    *,
    dtype: Any = np.float64,
    contiguous: bool = False,
    allowEmpty: bool = False,
    requireFinite: bool = False,
    expectedLen: int | None = None,
    minLen: int | None = None,
) -> np.ndarray:
    """Validate and coerce a 1D array while preserving matching ndarray/memmap buffers."""
    arrVec = _asPreservedArray(values, dtype, contiguous)
    if arrVec.ndim != 1:
        raise ValueError(f"`{name}` must be one-dimensional")
    if not allowEmpty and arrVec.size == 0:
        raise ValueError(f"`{name}` must be non-empty")
    if expectedLen is not None and arrVec.shape[0] != expectedLen:
        raise ValueError(
            f"`{name}` length ({arrVec.shape[0]}) must equal {expectedLen}"
        )
    if minLen is not None and arrVec.shape[0] < minLen:
        raise ValueError(
            f"`{name}` length ({arrVec.shape[0]}) must be at least {minLen}"
        )
    if requireFinite:
        checkArrayFinite(arrVec, name)
    return arrVec


def check2dMatrix(
    values: Any,
    name: str,
    *,
    dtype: Any = np.float64,
    contiguous: bool = False,
    allowEmpty: bool = False,
    minRows: int | None = None,
    exactRows: int | None = None,
    minCols: int | None = None,
    exactCols: int | None = None,
    requireFinite: bool = False,
) -> np.ndarray:
    """Validate and coerce a 2D matrix while preserving matching ndarray/memmap buffers."""
    arrMat = _asPreservedArray(values, dtype, contiguous)
    if arrMat.ndim != 2:
        raise ValueError(f"`{name}` must be two-dimensional")
    nRows, nCols = int(arrMat.shape[0]), int(arrMat.shape[1])
    if not allowEmpty and (nRows == 0 or nCols == 0):
        raise ValueError(f"`{name}` must be non-empty")
    if exactRows is not None and nRows != exactRows:
        raise ValueError(f"`{name}` row count ({nRows}) must equal {exactRows}")
    if minRows is not None and nRows < minRows:
        raise ValueError(f"`{name}` row count ({nRows}) must be at least {minRows}")
    if exactCols is not None and nCols != exactCols:
        raise ValueError(f"`{name}` column count ({nCols}) must equal {exactCols}")
    if minCols is not None and nCols < minCols:
        raise ValueError(f"`{name}` column count ({nCols}) must be at least {minCols}")
    if requireFinite:
        checkArrayFinite(arrMat, name)
    return arrMat


def checkBoolMask(
    mask: Any,
    expectedLen: int,
    name: str,
    *,
    allowNone: bool = False,
) -> np.ndarray | None:
    """Validate a 1D boolean mask matching `expectedLen` without copying contiguous bool buffers."""
    if mask is None:
        if allowNone:
            return None
        raise ValueError(f"`{name}` cannot be None")
    maskVec = _asPreservedArray(mask, np.bool_, contiguous=False)
    if maskVec.ndim != 1 or maskVec.shape[0] != expectedLen:
        raise ValueError(
            f"`{name}` length ({maskVec.size}) must match expected length ({expectedLen})"
        )
    return maskVec


def checkSameLength(
    left: Sized,
    right: Sized,
    leftName: str,
    rightName: str,
) -> int:
    """Verify that two sized sequences have equal length and return that length."""
    leftLen = len(left)
    rightLen = len(right)
    if leftLen != rightLen:
        raise ValueError(
            f"`{leftName}` ({leftLen}) and `{rightName}` ({rightLen}) must have the same length"
        )
    return leftLen


def checkUniformIntervals(
    intervals: Any,
    name: str = "intervals",
    *,
    allowEmpty: bool = False,
) -> tuple[np.ndarray, int | None]:
    """Validate a 1D int64 coordinate array with uniform positive bin spacing."""
    intervalsVec = check1dArray(
        intervals,
        name,
        dtype=np.int64,
        contiguous=False,
        allowEmpty=allowEmpty,
    )
    if intervalsVec.size <= 1:
        return intervalsVec, None
    diffsVec = np.diff(intervalsVec)
    step = int(diffsVec[0])
    if step <= 0 or not bool(np.all(diffsVec == step)):
        raise ValueError(f"`{name}` must be uniformly spaced with positive step")
    return intervalsVec, step


def checkLibraryTotals(totals: Any, *, normMethod: str) -> None:
    """Validate post-filter cell counts, event mass, and coverage span in ccounts LibraryTotals."""
    for sampleID, record in totals.records.items():
        if record.get("selectedCellCount") == 0:
            raise ValueError(
                f"Sample {sampleID!r} matched 0 cells after applying barcode/group selection"
            )
        eventMass = record.get("eventMass")
        if (
            eventMass is None
            or not np.isfinite(float(eventMass))
            or float(eventMass) <= 0.0
        ):
            raise ValueError(
                f"Sample {sampleID!r} has zero post-filter count mass over normalization chromosomes"
            )
        if normMethod == "RPGC" and record.get("countMode") == "coverage":
            spanBP = record.get("spanBP")
            if spanBP is None or not np.isfinite(float(spanBP)) or float(spanBP) <= 0.0:
                raise ValueError(
                    f"Sample {sampleID!r} has zero coverage span over normalization chromosomes"
                )


def checkNativeExtension(extModule: Any, name: str) -> Any:
    """Raise RuntimeError if an optional native extension module failed to import."""
    if extModule is None:
        raise RuntimeError(
            f"Native extension `{name}` is not built or could not be imported"
        )
    return extModule


__all__ = [
    "check1dArray",
    "check2dMatrix",
    "checkArrayFinite",
    "checkBool",
    "checkBoolMask",
    "checkChoice",
    "checkExistingFile",
    "checkFloat",
    "checkInt",
    "checkLibraryTotals",
    "checkNativeExtension",
    "checkOrderedBounds",
    "checkSameLength",
    "checkStr",
    "checkUniformIntervals",
    "checkUnitInterval",
    "isBool",
]
