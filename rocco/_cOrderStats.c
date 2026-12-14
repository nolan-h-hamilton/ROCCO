/**
 * @file _cOrderStats.c
 * @brief Order statistics, medians, R-7 quantiles, and dual-heap moving medians
 *
 * Implements:
 * - Introselect combining Floyd-Rivest (1975) sampling, median-of-three or
 *   Tukey ninther pivoting, Bentley-McIlroy three-way partitioning, and
 *   Blum-Floyd-Pratt-Rivest-Tarjan (1973) deterministic median-of-five selection
 * - Exact medians and R-7 linearly interpolated quantiles (single and
 *   divide-and-conquer multi-select)
 * - Indexed 4-ary dual-heap moving-window medians analogous to
 *   Hardle-Steiger (1995) and GSL moving-median accumulators
 */

#include "_cOrderStats.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define INSERTION_CUTOFF 16U
#define NINTHER_CUTOFF 64U
#define FLOYD_RIVEST_CUTOFF 600U
#define INTROSELECT_BAD_LIMIT 6
#define STACK_QUANTILE_CAP 64U

struct MovMedianWork {
    size_t maxWindow;         /* maximum supported window width */
    size_t heapCap;           /* capacity of each 4-ary heap */
    unsigned char *heapBuf;   /* single packed allocation for heap arrays */
    double *lowValVec;        /* lower max-heap values */
    double *highValVec;       /* upper min-heap values */
    uint32_t *lowSlotVec;     /* ring position for lower heap */
    uint32_t *highSlotVec;    /* ring position for upper heap */
    uint32_t *heapPosVec;     /* heap index for each ring position */
    uint8_t *heapSideVec;     /* 0 = absent, 1 = lower, 2 = upper */
    size_t lowSize;           /* active elements in lower max-heap */
    size_t highSize;          /* active elements in upper min-heap */
    double *fallbackBufVec;   /* scratch vector for empty-window median */
    size_t fallbackCap;       /* capacity of fallbackBufVec */
};

static inline void _exchangeF64(double *aPtr, double *bPtr)
{
    const double tmpVal = *aPtr;
    *aPtr = *bPtr;
    *bPtr = tmpVal;
}

static inline double _med3F64(double a, double b, double c)
{
    if (a < b)
    {
        if (b < c)
        {
            return b;
        }
        if (a < c)
        {
            return c;
        }
        return a;
    }
    if (a < c)
    {
        return a;
    }
    if (b < c)
    {
        return c;
    }
    return b;
}

static inline double _midpointF64(double lowVal, double highVal)
{
    const double halfMax = 0.5 * DBL_MAX;

    if (lowVal == highVal)
    {
        return lowVal;
    }

    /* avoid overflow near DBL_MAX and double rounding on subnormals */
    if (fabs(lowVal) <= halfMax && fabs(highVal) <= halfMax)
    {
        return 0.5 * (lowVal + highVal);
    }
    return 0.5 * lowVal + 0.5 * highVal;
}

static inline double _lerpF64(double lowVal, double highVal, double frac)
{
    double diff = 0.0;

    if (lowVal == highVal || frac <= 0.0)
    {
        return lowVal;
    }
    if (frac >= 1.0)
    {
        return highVal;
    }

    /* interpolate from closer endpoint to preserve monotonicity and avoid overflow */
    diff = highVal - lowVal;
    if (!isfinite(diff))
    {
        return (1.0 - frac) * lowVal + frac * highVal;
    }
    if (frac < 0.5)
    {
        return lowVal + frac * diff;
    }
    return highVal - (1.0 - frac) * diff;
}

static inline int _findFirstNan(const double *bufVec, size_t n, double *nanOut)
{
    size_t i = 0U;

    for (i = 0U; i < n; i++)
    {
        if (isnan(bufVec[i]))
        {
            *nanOut = bufVec[i];
            return 1;
        }
    }
    return 0;
}

static size_t _partitionNansToEnd(double *bufVec, size_t n)
{
    size_t writeIdx = 0U;
    size_t i = 0U;

    /* search until first NaN */
    while (i < n && !isnan(bufVec[i]))
    {
        i += 1U;
    }
    if (i == n)
    {
        return n;
    }

    /* move non-NaN entries to bufVec(0:writeIdx-1) */
    writeIdx = i;
    for (i = writeIdx + 1U; i < n; i++)
    {
        if (!isnan(bufVec[i]))
        {
            const double tmpVal = bufVec[writeIdx];
            bufVec[writeIdx] = bufVec[i];
            bufVec[i] = tmpVal;
            writeIdx += 1U;
        }
    }
    return writeIdx;
}

static void _insertionSortRange(double *bufVec, size_t lowIdx, size_t highIdx)
{
    size_t i = 0U;

    for (i = lowIdx + 1U; i <= highIdx; i++)
    {
        const double keyVal = bufVec[i];
        size_t j = i;

        while (j > lowIdx && bufVec[j - 1U] > keyVal)
        {
            bufVec[j] = bufVec[j - 1U];
            j -= 1U;
        }
        bufVec[j] = keyVal;
    }
}

static inline double _nintherPivot(
    const double *bufVec,
    size_t lowIdx,
    size_t highIdx)
{
    /* compute median of three 3-point medians (Tukey ninther) */
    const size_t span = highIdx - lowIdx;
    const size_t step = span >> 3;
    const size_t midIdx = lowIdx + (span >> 1);
    const double m0 = _med3F64(
        bufVec[lowIdx], bufVec[lowIdx + step], bufVec[lowIdx + 2U * step]);
    const double m1 = _med3F64(
        bufVec[midIdx - step], bufVec[midIdx], bufVec[midIdx + step]);
    const double m2 = _med3F64(
        bufVec[highIdx - 2U * step], bufVec[highIdx - step], bufVec[highIdx]);

    return _med3F64(m0, m1, m2);
}

static void _selectRange(
    double *bufVec,
    size_t lowIdx,
    size_t highIdx,
    size_t targetRank,
    int badStepBudget,
    int useDeterministic);

static double _bfprtPivot(double *bufVec, size_t lowIdx, size_t highIdx)
{
    const size_t len = highIdx - lowIdx + 1U;
    size_t numGroups = 0U;
    size_t gStart = lowIdx;
    size_t medIdx = 0U;

    if (len <= 5U)
    {
        _insertionSortRange(bufVec, lowIdx, highIdx);
        return bufVec[lowIdx + (len >> 1)];
    }

    /* place median of each five-element block at bufVec(lowIdx:lowIdx+numGroups-1) */
    while (gStart <= highIdx)
    {
        size_t gEnd = gStart + 4U;
        size_t gMed = 0U;

        if (gEnd > highIdx)
        {
            gEnd = highIdx;
        }
        _insertionSortRange(bufVec, gStart, gEnd);
        gMed = gStart + ((gEnd - gStart) >> 1);
        _exchangeF64(&bufVec[lowIdx + numGroups], &bufVec[gMed]);
        numGroups += 1U;
        if (gEnd == highIdx)
        {
            break;
        }
        gStart = gEnd + 1U;
    }

    /* select median of five-element medians (BFPRT 1973) */
    medIdx = lowIdx + (numGroups >> 1);
    _selectRange(bufVec, lowIdx, lowIdx + numGroups - 1U, medIdx, 0, 1);
    return bufVec[medIdx];
}

static void _selectRange(
    double *bufVec,
    size_t lowIdx,
    size_t highIdx,
    size_t targetRank,
    int badStepBudget,
    int useDeterministic)
{
    while (lowIdx < highIdx)
    {
        const size_t len = highIdx - lowIdx + 1U;
        double pivotVal = 0.0;
        size_t lt = lowIdx;
        size_t i = lowIdx;
        size_t gt = highIdx + 1U;

        /* sort small slices directly */
        if (len <= INSERTION_CUTOFF)
        {
            _insertionSortRange(bufVec, lowIdx, highIdx);
            return;
        }

        if (useDeterministic != 0)
        {
            pivotVal = _bfprtPivot(bufVec, lowIdx, highIdx);
        }
        else if (len > FLOYD_RIVEST_CUTOFF)
        {
            /* select sample pivot via Floyd-Rivest (1975) */
            const double nD = (double)len;
            const double iD = (double)(targetRank - lowIdx);
            const double z = log(nD);
            const double s = 0.5 * exp((2.0 / 3.0) * z);
            double sign = 1.0;
            double sd = 0.0;
            double rawLow = 0.0;
            double rawHigh = 0.0;
            size_t sampleLow = lowIdx;
            size_t sampleHigh = highIdx;

            if (iD - 0.5 * nD < 0.0)
            {
                sign = -1.0;
            }
            sd = 0.5 * sqrt(z * s * (nD - s) / nD) * sign;
            rawLow = (double)targetRank - (iD * s / nD) + sd;
            rawHigh = (double)targetRank + ((nD - iD) * s / nD) + sd;

            if (rawLow >= (double)highIdx)
            {
                sampleLow = highIdx;
            }
            else if (rawLow > (double)lowIdx)
            {
                sampleLow = (size_t)floor(rawLow);
            }
            if (rawHigh <= (double)lowIdx)
            {
                sampleHigh = lowIdx;
            }
            else if (rawHigh < (double)highIdx)
            {
                sampleHigh = (size_t)floor(rawHigh);
            }
            if (sampleLow > targetRank)
            {
                sampleLow = targetRank;
            }
            if (sampleHigh < targetRank)
            {
                sampleHigh = targetRank;
            }
            if (sampleLow < sampleHigh && sampleHigh - sampleLow + 1U < len)
            {
                _selectRange(
                    bufVec, sampleLow, sampleHigh, targetRank,
                    INTROSELECT_BAD_LIMIT, 0);
            }
            pivotVal = bufVec[targetRank];
        }
        else if (len >= NINTHER_CUTOFF)
        {
            pivotVal = _nintherPivot(bufVec, lowIdx, highIdx);
        }
        else
        {
            const size_t midIdx = lowIdx + ((highIdx - lowIdx) >> 1);
            pivotVal = _med3F64(bufVec[lowIdx], bufVec[midIdx], bufVec[highIdx]);
        }

        /* three-way partition [lowIdx:lt-1] < pivot == [lt:gt-1] < [gt:highIdx] */
        while (i < gt)
        {
            const double curVal = bufVec[i];
            if (curVal < pivotVal)
            {
                bufVec[i] = bufVec[lt];
                bufVec[lt] = curVal;
                lt += 1U;
                i += 1U;
            }
            else if (curVal > pivotVal)
            {
                gt -= 1U;
                bufVec[i] = bufVec[gt];
                bufVec[gt] = curVal;
            }
            else
            {
                i += 1U;
            }
        }

        if (targetRank < lt)
        {
            highIdx = lt - 1U;
        }
        else if (targetRank >= gt)
        {
            lowIdx = gt;
        }
        else
        {
            return;
        }

        /* switch to median-of-five after slow reduction (Musser 1997) */
        if (useDeterministic == 0)
        {
            const size_t newLen = highIdx - lowIdx + 1U;
            if (newLen > len - (len >> 2))
            {
                badStepBudget -= 1;
                if (badStepBudget <= 0)
                {
                    useDeterministic = 1;
                }
            }
        }
    }
}

int selectNthInPlace(double *bufVec, size_t n, size_t targetRank)
{
    size_t validCount = 0U;

    if (bufVec == NULL || n == 0U || targetRank >= n)
    {
        return ORDER_STATS_ERR_ARG;
    }
    if (n > 1U)
    {
        validCount = _partitionNansToEnd(bufVec, n);
        if (targetRank < validCount && validCount > 1U)
        {
            _selectRange(
                bufVec, 0U, validCount - 1U, targetRank, INTROSELECT_BAD_LIMIT, 0);
        }
    }
    return ORDER_STATS_OK;
}

double medianFromSorted(const double *sortedVec, size_t n)
{
    size_t midIdx = 0U;

    if (sortedVec == NULL || n == 0U)
    {
        return 0.0;
    }
    if (isnan(sortedVec[0]))
    {
        return sortedVec[0];
    }
    if (isnan(sortedVec[n - 1U]))
    {
        return sortedVec[n - 1U];
    }
    midIdx = n >> 1;
    if ((n & 1U) == 1U)
    {
        return sortedVec[midIdx];
    }
    return _midpointF64(sortedVec[midIdx - 1U], sortedVec[midIdx]);
}

double medianInPlace(double *bufVec, size_t n)
{
    size_t midIdx = 0U;
    size_t i = 0U;
    double leftMax = 0.0;
    double nanVal = 0.0;

    if (bufVec == NULL || n == 0U)
    {
        return 0.0;
    }
    if (_findFirstNan(bufVec, n, &nanVal) != 0)
    {
        return nanVal;
    }
    if (n == 1U)
    {
        return bufVec[0];
    }
    if (n == 2U)
    {
        return _midpointF64(bufVec[0], bufVec[1]);
    }
    if (n <= INSERTION_CUTOFF)
    {
        _insertionSortRange(bufVec, 0U, n - 1U);
        return medianFromSorted(bufVec, n);
    }

    midIdx = n >> 1;
    _selectRange(bufVec, 0U, n - 1U, midIdx, INTROSELECT_BAD_LIMIT, 0);
    if ((n & 1U) == 1U)
    {
        return bufVec[midIdx];
    }

    /* find max of bufVec(0:midIdx-1) for even n */
    leftMax = bufVec[0];
    for (i = 1U; i < midIdx; i++)
    {
        if (bufVec[i] > leftMax)
        {
            leftMax = bufVec[i];
        }
    }
    return _midpointF64(leftMax, bufVec[midIdx]);
}

double medianMasked(
    const double *srcVec,
    const uint8_t *validMaskVec,
    size_t n,
    double *scratchVec)
{
    size_t validCount = 0U;
    size_t i = 0U;

    if (srcVec == NULL || scratchVec == NULL || n == 0U)
    {
        return 0.0;
    }
    if (validMaskVec == NULL)
    {
        memcpy(scratchVec, srcVec, n * sizeof(double));
        validCount = n;
    }
    else
    {
        for (i = 0U; i < n; i++)
        {
            if (validMaskVec[i] != 0U)
            {
                scratchVec[validCount] = srcVec[i];
                validCount += 1U;
            }
        }
    }
    return medianInPlace(scratchVec, validCount);
}

static inline void _quantileIndex(
    double prob,
    size_t n,
    size_t *lowOut,
    double *fracOut)
{
    double target = 0.0;
    size_t low = 0U;

    if (prob <= 0.0 || n <= 1U)
    {
        *lowOut = 0U;
        *fracOut = 0.0;
        return;
    }
    if (prob >= 1.0)
    {
        *lowOut = n - 1U;
        *fracOut = 0.0;
        return;
    }
    target = prob * (double)(n - 1U);
    low = (size_t)floor(target);
    if (low >= n - 1U)
    {
        *lowOut = n - 1U;
        *fracOut = 0.0;
        return;
    }
    *lowOut = low;
    *fracOut = target - (double)low;
}

double quantileFromSorted(const double *sortedVec, size_t n, double prob)
{
    size_t low = 0U;
    double frac = 0.0;

    if (sortedVec == NULL || n == 0U)
    {
        return 0.0;
    }
    if (isnan(prob))
    {
        return prob;
    }
    if (isnan(sortedVec[0]))
    {
        return sortedVec[0];
    }
    if (isnan(sortedVec[n - 1U]))
    {
        return sortedVec[n - 1U];
    }
    if (n == 1U)
    {
        return sortedVec[0];
    }
    _quantileIndex(prob, n, &low, &frac);
    if (frac <= 0.0 || low + 1U >= n)
    {
        return sortedVec[low];
    }
    return _lerpF64(sortedVec[low], sortedVec[low + 1U], frac);
}

double quantileInPlace(double *bufVec, size_t n, double prob)
{
    size_t low = 0U;
    size_t i = 0U;
    double frac = 0.0;
    double extVal = 0.0;
    double nanVal = 0.0;

    if (bufVec == NULL || n == 0U)
    {
        return 0.0;
    }
    if (isnan(prob))
    {
        return prob;
    }
    if (_findFirstNan(bufVec, n, &nanVal) != 0)
    {
        return nanVal;
    }
    if (n == 1U)
    {
        return bufVec[0];
    }

    /* find extreme quantiles directly for p <= 0 or p >= 1 */
    if (prob <= 0.0)
    {
        extVal = bufVec[0];
        for (i = 1U; i < n; i++)
        {
            if (bufVec[i] < extVal)
            {
                extVal = bufVec[i];
            }
        }
        return extVal;
    }
    if (prob >= 1.0)
    {
        extVal = bufVec[0];
        for (i = 1U; i < n; i++)
        {
            if (bufVec[i] > extVal)
            {
                extVal = bufVec[i];
            }
        }
        return extVal;
    }
    if (prob == 0.5)
    {
        return medianInPlace(bufVec, n);
    }
    if (n <= INSERTION_CUTOFF)
    {
        _insertionSortRange(bufVec, 0U, n - 1U);
        return quantileFromSorted(bufVec, n, prob);
    }

    _quantileIndex(prob, n, &low, &frac);
    _selectRange(bufVec, 0U, n - 1U, low, INTROSELECT_BAD_LIMIT, 0);
    if (frac <= 0.0 || low + 1U >= n)
    {
        return bufVec[low];
    }

    /* find min of bufVec(low+1:n-1) for upper interpolation point */
    extVal = bufVec[low + 1U];
    for (i = low + 2U; i < n; i++)
    {
        if (bufVec[i] < extVal)
        {
            extVal = bufVec[i];
        }
    }
    return _lerpF64(bufVec[low], extVal, frac);
}

double percentileInPlace(double *bufVec, size_t n, double pct)
{
    /* divide by 100 to match quantile scale */
    return quantileInPlace(bufVec, n, pct / 100.0);
}

static void _multiQuantileSortedRecurse(
    double *bufVec,
    size_t arrLow,
    size_t arrHigh,
    size_t n,
    const double *probsVec,
    size_t qStart,
    size_t qEnd,
    double *outVec)
{
    const size_t qMid = qStart + ((qEnd - qStart) >> 1);
    size_t midLow = 0U;
    double midFrac = 0.0;
    size_t groupStart = qMid;
    size_t groupEnd = qMid + 1U;
    size_t lastLow = 0U;
    double lastFrac = 0.0;
    double lowVal = 0.0;
    double highVal = 0.0;
    size_t j = 0U;

    if (qStart >= qEnd)
    {
        return;
    }

    _quantileIndex(probsVec[qMid], n, &midLow, &midFrac);

    /* group queries sharing rank midLow */
    while (groupStart > qStart)
    {
        size_t candLow = 0U;
        double candFrac = 0.0;
        _quantileIndex(probsVec[groupStart - 1U], n, &candLow, &candFrac);
        if (candLow != midLow)
        {
            break;
        }
        groupStart -= 1U;
    }
    while (groupEnd < qEnd)
    {
        size_t candLow = 0U;
        double candFrac = 0.0;
        _quantileIndex(probsVec[groupEnd], n, &candLow, &candFrac);
        if (candLow != midLow)
        {
            break;
        }
        groupEnd += 1U;
    }

    /* partition bufVec(arrLow:arrHigh) at midLow and find upper element */
    if (arrLow < arrHigh)
    {
        _selectRange(bufVec, arrLow, arrHigh, midLow, INTROSELECT_BAD_LIMIT, 0);
    }
    lowVal = bufVec[midLow];

    _quantileIndex(probsVec[groupEnd - 1U], n, &lastLow, &lastFrac);
    if (lastFrac > 0.0 && midLow + 1U < n)
    {
        if (midLow < arrHigh)
        {
            size_t scanIdx = 0U;
            highVal = bufVec[midLow + 1U];
            for (scanIdx = midLow + 2U; scanIdx <= arrHigh; scanIdx++)
            {
                if (bufVec[scanIdx] < highVal)
                {
                    highVal = bufVec[scanIdx];
                }
            }
        }
        else
        {
            /* bufVec[midLow + 1] already fixed by parent call */
            highVal = bufVec[midLow + 1U];
        }
    }

    for (j = groupStart; j < groupEnd; j++)
    {
        size_t jLow = 0U;
        double jFrac = 0.0;
        _quantileIndex(probsVec[j], n, &jLow, &jFrac);
        if (jFrac > 0.0 && midLow + 1U < n)
        {
            outVec[j] = _lerpF64(lowVal, highVal, jFrac);
        }
        else
        {
            outVec[j] = lowVal;
        }
    }

    /* solve left and right index ranges */
    if (groupStart > qStart)
    {
        _multiQuantileSortedRecurse(
            bufVec, arrLow, midLow - 1U, n, probsVec, qStart, groupStart, outVec);
    }
    if (groupEnd < qEnd)
    {
        _multiQuantileSortedRecurse(
            bufVec, midLow + 1U, arrHigh, n, probsVec, groupEnd, qEnd, outVec);
    }
}

int quantilesSortedInPlace(
    double *bufVec,
    size_t n,
    const double *probsVec,
    size_t numProbs,
    double *outVec)
{
    size_t j = 0U;
    double nanVal = 0.0;

    if (numProbs == 0U)
    {
        return ORDER_STATS_OK;
    }
    if (probsVec == NULL || outVec == NULL || (n > 0U && bufVec == NULL))
    {
        return ORDER_STATS_ERR_ARG;
    }

    for (j = 0U; j < numProbs; j++)
    {
        const double p = probsVec[j];
        if (!isfinite(p) || p < 0.0 || p > 1.0)
        {
            return ORDER_STATS_ERR_ARG;
        }
        if (j > 0U && p < probsVec[j - 1U])
        {
            return ORDER_STATS_ERR_ARG;
        }
    }

    if (n == 0U)
    {
        for (j = 0U; j < numProbs; j++)
        {
            outVec[j] = 0.0;
        }
        return ORDER_STATS_OK;
    }
    if (_findFirstNan(bufVec, n, &nanVal) != 0)
    {
        for (j = 0U; j < numProbs; j++)
        {
            outVec[j] = nanVal;
        }
        return ORDER_STATS_OK;
    }
    if (n == 1U)
    {
        for (j = 0U; j < numProbs; j++)
        {
            outVec[j] = bufVec[0];
        }
        return ORDER_STATS_OK;
    }
    if (numProbs == 1U)
    {
        outVec[0] = quantileInPlace(bufVec, n, probsVec[0]);
        return ORDER_STATS_OK;
    }
    if (n <= INSERTION_CUTOFF)
    {
        _insertionSortRange(bufVec, 0U, n - 1U);
        for (j = 0U; j < numProbs; j++)
        {
            outVec[j] = quantileFromSorted(bufVec, n, probsVec[j]);
        }
        return ORDER_STATS_OK;
    }

    _multiQuantileSortedRecurse(bufVec, 0U, n - 1U, n, probsVec, 0U, numProbs, outVec);
    return ORDER_STATS_OK;
}

static void _heapSiftDownPairs(
    double *keysVec,
    size_t *idxVec,
    size_t startIdx,
    size_t heapLen)
{
    const double keyVal = keysVec[startIdx];
    const size_t idxVal = idxVec[startIdx];
    size_t pos = startIdx;

    for (;;)
    {
        size_t child = (pos << 1) + 1U;

        if (child >= heapLen)
        {
            break;
        }
        if (child + 1U < heapLen && keysVec[child + 1U] > keysVec[child])
        {
            child += 1U;
        }
        if (keysVec[child] <= keyVal)
        {
            break;
        }
        keysVec[pos] = keysVec[child];
        idxVec[pos] = idxVec[child];
        pos = child;
    }
    keysVec[pos] = keyVal;
    idxVec[pos] = idxVal;
}

static void _sortProbPairs(double *keysVec, size_t *idxVec, size_t count)
{
    size_t i = 0U;

    if (count <= 1U)
    {
        return;
    }

    /* build binary max-heap over (keysVec, idxVec) */
    for (i = count >> 1; i > 0U; i--)
    {
        _heapSiftDownPairs(keysVec, idxVec, i - 1U, count);
    }

    /* extract sorted keys in place */
    for (i = count - 1U; i > 0U; i--)
    {
        const double topKey = keysVec[0];
        const size_t topIdx = idxVec[0];
        keysVec[0] = keysVec[i];
        idxVec[0] = idxVec[i];
        keysVec[i] = topKey;
        idxVec[i] = topIdx;
        _heapSiftDownPairs(keysVec, idxVec, 0U, i);
    }
}

int quantilesInPlace(
    double *bufVec,
    size_t n,
    const double *probsVec,
    size_t numProbs,
    double *outVec)
{
    int isSorted = 1;
    size_t j = 0U;
    double nanVal = 0.0;
    double stackProbs[STACK_QUANTILE_CAP];
    double stackVals[STACK_QUANTILE_CAP];
    size_t stackIdx[STACK_QUANTILE_CAP];
    double *sortedProbsVec = stackProbs;
    double *sortedValsVec = stackVals;
    size_t *orderIdxVec = stackIdx;
    unsigned char *heapMem = NULL;
    int status = ORDER_STATS_OK;

    if (numProbs == 0U)
    {
        return ORDER_STATS_OK;
    }
    if (probsVec == NULL || outVec == NULL || (n > 0U && bufVec == NULL))
    {
        return ORDER_STATS_ERR_ARG;
    }

    for (j = 0U; j < numProbs; j++)
    {
        const double p = probsVec[j];
        if (!isfinite(p) || p < 0.0 || p > 1.0)
        {
            return ORDER_STATS_ERR_ARG;
        }
        if (j > 0U && p < probsVec[j - 1U])
        {
            isSorted = 0;
        }
    }

    if (n == 0U)
    {
        for (j = 0U; j < numProbs; j++)
        {
            outVec[j] = 0.0;
        }
        return ORDER_STATS_OK;
    }
    if (_findFirstNan(bufVec, n, &nanVal) != 0)
    {
        for (j = 0U; j < numProbs; j++)
        {
            outVec[j] = nanVal;
        }
        return ORDER_STATS_OK;
    }

    /* avoid allocation when probabilities are already sorted */
    if (isSorted != 0)
    {
        return quantilesSortedInPlace(bufVec, n, probsVec, numProbs, outVec);
    }

    /* allocate scratch arrays when numProbs exceeds stack cap */
    if (numProbs > STACK_QUANTILE_CAP)
    {
        size_t dblBytes = 0U;
        size_t idxBytes = 0U;

        if (numProbs > SIZE_MAX / (2U * sizeof(double)) ||
            numProbs > SIZE_MAX / sizeof(size_t))
        {
            return ORDER_STATS_ERR_NOMEM;
        }
        dblBytes = 2U * numProbs * sizeof(double);
        idxBytes = numProbs * sizeof(size_t);
        if (dblBytes > SIZE_MAX - idxBytes)
        {
            return ORDER_STATS_ERR_NOMEM;
        }
        heapMem = (unsigned char *)malloc(dblBytes + idxBytes);
        if (heapMem == NULL)
        {
            return ORDER_STATS_ERR_NOMEM;
        }
        sortedProbsVec = (double *)heapMem;
        sortedValsVec = sortedProbsVec + numProbs;
        orderIdxVec = (size_t *)(heapMem + dblBytes);
    }

    for (j = 0U; j < numProbs; j++)
    {
        sortedProbsVec[j] = probsVec[j];
        orderIdxVec[j] = j;
    }
    _sortProbPairs(sortedProbsVec, orderIdxVec, numProbs);

    status = quantilesSortedInPlace(
        bufVec, n, sortedProbsVec, numProbs, sortedValsVec);
    if (status == ORDER_STATS_OK)
    {
        /* return values in original probability order */
        for (j = 0U; j < numProbs; j++)
        {
            outVec[orderIdxVec[j]] = sortedValsVec[j];
        }
    }

    free(heapMem);
    return status;
}

static inline void _lowSiftUp(MovMedianWork *w, size_t pos)
{
    const double val = w->lowValVec[pos];
    const uint32_t slot = w->lowSlotVec[pos];

    while (pos > 0U)
    {
        const size_t parent = (pos - 1U) >> 2;
        if (!(val > w->lowValVec[parent]))
        {
            break;
        }
        w->lowValVec[pos] = w->lowValVec[parent];
        w->lowSlotVec[pos] = w->lowSlotVec[parent];
        w->heapPosVec[w->lowSlotVec[pos]] = (uint32_t)pos;
        pos = parent;
    }
    w->lowValVec[pos] = val;
    w->lowSlotVec[pos] = slot;
    w->heapPosVec[slot] = (uint32_t)pos;
}

static inline void _lowSiftDown(MovMedianWork *w, size_t pos)
{
    const double val = w->lowValVec[pos];
    const uint32_t slot = w->lowSlotVec[pos];
    const size_t size = w->lowSize;

    for (;;)
    {
        const size_t first = (pos << 2) + 1U;
        size_t best = first;
        double bestVal = 0.0;

        if (first >= size)
        {
            break;
        }
        bestVal = w->lowValVec[first];
        if (first + 1U < size && w->lowValVec[first + 1U] > bestVal)
        {
            best = first + 1U;
            bestVal = w->lowValVec[best];
        }
        if (first + 2U < size && w->lowValVec[first + 2U] > bestVal)
        {
            best = first + 2U;
            bestVal = w->lowValVec[best];
        }
        if (first + 3U < size && w->lowValVec[first + 3U] > bestVal)
        {
            best = first + 3U;
            bestVal = w->lowValVec[best];
        }
        if (!(bestVal > val))
        {
            break;
        }
        w->lowValVec[pos] = bestVal;
        w->lowSlotVec[pos] = w->lowSlotVec[best];
        w->heapPosVec[w->lowSlotVec[pos]] = (uint32_t)pos;
        pos = best;
    }
    w->lowValVec[pos] = val;
    w->lowSlotVec[pos] = slot;
    w->heapPosVec[slot] = (uint32_t)pos;
}

static inline void _highSiftUp(MovMedianWork *w, size_t pos)
{
    const double val = w->highValVec[pos];
    const uint32_t slot = w->highSlotVec[pos];

    while (pos > 0U)
    {
        const size_t parent = (pos - 1U) >> 2;
        if (!(val < w->highValVec[parent]))
        {
            break;
        }
        w->highValVec[pos] = w->highValVec[parent];
        w->highSlotVec[pos] = w->highSlotVec[parent];
        w->heapPosVec[w->highSlotVec[pos]] = (uint32_t)pos;
        pos = parent;
    }
    w->highValVec[pos] = val;
    w->highSlotVec[pos] = slot;
    w->heapPosVec[slot] = (uint32_t)pos;
}

static inline void _highSiftDown(MovMedianWork *w, size_t pos)
{
    const double val = w->highValVec[pos];
    const uint32_t slot = w->highSlotVec[pos];
    const size_t size = w->highSize;

    for (;;)
    {
        const size_t first = (pos << 2) + 1U;
        size_t best = first;
        double bestVal = 0.0;

        if (first >= size)
        {
            break;
        }
        bestVal = w->highValVec[first];
        if (first + 1U < size && w->highValVec[first + 1U] < bestVal)
        {
            best = first + 1U;
            bestVal = w->highValVec[best];
        }
        if (first + 2U < size && w->highValVec[first + 2U] < bestVal)
        {
            best = first + 2U;
            bestVal = w->highValVec[best];
        }
        if (first + 3U < size && w->highValVec[first + 3U] < bestVal)
        {
            best = first + 3U;
            bestVal = w->highValVec[best];
        }
        if (!(bestVal < val))
        {
            break;
        }
        w->highValVec[pos] = bestVal;
        w->highSlotVec[pos] = w->highSlotVec[best];
        w->heapPosVec[w->highSlotVec[pos]] = (uint32_t)pos;
        pos = best;
    }
    w->highValVec[pos] = val;
    w->highSlotVec[pos] = slot;
    w->heapPosVec[slot] = (uint32_t)pos;
}

static inline void _dualHeapRebalance(MovMedianWork *w)
{
    /* maintain lowSize == highSize or lowSize == highSize + 1 */
    if (w->lowSize > w->highSize + 1U)
    {
        const double topVal = w->lowValVec[0];
        const uint32_t topSlot = w->lowSlotVec[0];
        const size_t dstPos = w->highSize;

        w->lowSize -= 1U;
        if (w->lowSize > 0U)
        {
            w->lowValVec[0] = w->lowValVec[w->lowSize];
            w->lowSlotVec[0] = w->lowSlotVec[w->lowSize];
            w->heapPosVec[w->lowSlotVec[0]] = 0U;
            _lowSiftDown(w, 0U);
        }

        w->highValVec[dstPos] = topVal;
        w->highSlotVec[dstPos] = topSlot;
        w->heapSideVec[topSlot] = 2U;
        w->heapPosVec[topSlot] = (uint32_t)dstPos;
        w->highSize = dstPos + 1U;
        _highSiftUp(w, dstPos);
    }
    else if (w->highSize > w->lowSize)
    {
        const double topVal = w->highValVec[0];
        const uint32_t topSlot = w->highSlotVec[0];
        const size_t dstPos = w->lowSize;

        w->highSize -= 1U;
        if (w->highSize > 0U)
        {
            w->highValVec[0] = w->highValVec[w->highSize];
            w->highSlotVec[0] = w->highSlotVec[w->highSize];
            w->heapPosVec[w->highSlotVec[0]] = 0U;
            _highSiftDown(w, 0U);
        }

        w->lowValVec[dstPos] = topVal;
        w->lowSlotVec[dstPos] = topSlot;
        w->heapSideVec[topSlot] = 1U;
        w->heapPosVec[topSlot] = (uint32_t)dstPos;
        w->lowSize = dstPos + 1U;
        _lowSiftUp(w, dstPos);
    }
}

static inline void _dualHeapInsert(
    MovMedianWork *w,
    uint32_t slot,
    double val)
{
    /* place val in lower max-heap or upper min-heap */
    if (w->lowSize == 0U || val <= w->lowValVec[0])
    {
        const size_t dstPos = w->lowSize;
        w->lowValVec[dstPos] = val;
        w->lowSlotVec[dstPos] = slot;
        w->heapSideVec[slot] = 1U;
        w->heapPosVec[slot] = (uint32_t)dstPos;
        w->lowSize = dstPos + 1U;
        _lowSiftUp(w, dstPos);
    }
    else
    {
        const size_t dstPos = w->highSize;
        w->highValVec[dstPos] = val;
        w->highSlotVec[dstPos] = slot;
        w->heapSideVec[slot] = 2U;
        w->heapPosVec[slot] = (uint32_t)dstPos;
        w->highSize = dstPos + 1U;
        _highSiftUp(w, dstPos);
    }
    _dualHeapRebalance(w);
}

static inline void _dualHeapRemove(MovMedianWork *w, uint32_t slot)
{
    const uint8_t side = w->heapSideVec[slot];
    const size_t pos = (size_t)w->heapPosVec[slot];

    /* replace removed node with last leaf and preserve heap order */
    w->heapSideVec[slot] = 0U;
    if (side == 1U)
    {
        w->lowSize -= 1U;
        if (pos < w->lowSize)
        {
            const double oldVal = w->lowValVec[pos];
            const double moveVal = w->lowValVec[w->lowSize];
            const uint32_t moveSlot = w->lowSlotVec[w->lowSize];

            w->lowValVec[pos] = moveVal;
            w->lowSlotVec[pos] = moveSlot;
            w->heapPosVec[moveSlot] = (uint32_t)pos;
            if (moveVal > oldVal)
            {
                _lowSiftUp(w, pos);
            }
            else if (moveVal < oldVal)
            {
                _lowSiftDown(w, pos);
            }
        }
    }
    else if (side == 2U)
    {
        w->highSize -= 1U;
        if (pos < w->highSize)
        {
            const double oldVal = w->highValVec[pos];
            const double moveVal = w->highValVec[w->highSize];
            const uint32_t moveSlot = w->highSlotVec[w->highSize];

            w->highValVec[pos] = moveVal;
            w->highSlotVec[pos] = moveSlot;
            w->heapPosVec[moveSlot] = (uint32_t)pos;
            if (moveVal < oldVal)
            {
                _highSiftUp(w, pos);
            }
            else if (moveVal > oldVal)
            {
                _highSiftDown(w, pos);
            }
        }
    }
    _dualHeapRebalance(w);
}

static inline void _dualHeapReplace(
    MovMedianWork *w,
    uint32_t slot,
    double newVal)
{
    const uint8_t side = w->heapSideVec[slot];
    const size_t pos = (size_t)w->heapPosVec[slot];

    /* update in place and skip equal values in O(1) */
    if (side == 1U)
    {
        const double oldVal = w->lowValVec[pos];
        if (newVal == oldVal)
        {
            return;
        }
        if (w->highSize == 0U || newVal <= w->highValVec[0])
        {
            w->lowValVec[pos] = newVal;
            if (newVal > oldVal)
            {
                _lowSiftUp(w, pos);
            }
            else
            {
                _lowSiftDown(w, pos);
            }
        }
        else
        {
            /* exchange with upper root to keep heap sizes fixed */
            const double topVal = w->highValVec[0];
            const uint32_t topSlot = w->highSlotVec[0];

            w->lowValVec[pos] = topVal;
            w->lowSlotVec[pos] = topSlot;
            w->heapSideVec[topSlot] = 1U;
            w->heapPosVec[topSlot] = (uint32_t)pos;
            _lowSiftUp(w, pos);

            w->highValVec[0] = newVal;
            w->highSlotVec[0] = slot;
            w->heapSideVec[slot] = 2U;
            w->heapPosVec[slot] = 0U;
            _highSiftDown(w, 0U);
        }
    }
    else if (side == 2U)
    {
        const double oldVal = w->highValVec[pos];
        if (newVal == oldVal)
        {
            return;
        }
        if (w->lowSize == 0U || newVal >= w->lowValVec[0])
        {
            w->highValVec[pos] = newVal;
            if (newVal < oldVal)
            {
                _highSiftUp(w, pos);
            }
            else
            {
                _highSiftDown(w, pos);
            }
        }
        else
        {
            /* exchange with lower root to keep heap sizes fixed */
            const double topVal = w->lowValVec[0];
            const uint32_t topSlot = w->lowSlotVec[0];

            w->highValVec[pos] = topVal;
            w->highSlotVec[pos] = topSlot;
            w->heapSideVec[topSlot] = 2U;
            w->heapPosVec[topSlot] = (uint32_t)pos;
            _highSiftUp(w, pos);

            w->lowValVec[0] = newVal;
            w->lowSlotVec[0] = slot;
            w->heapSideVec[slot] = 1U;
            w->heapPosVec[slot] = 0U;
            _lowSiftDown(w, 0U);
        }
    }
}

static int _ensureFallbackBuf(MovMedianWork *w, size_t n)
{
    double *newBuf = NULL;

    if (w->fallbackCap >= n)
    {
        return ORDER_STATS_OK;
    }
    if (n > SIZE_MAX / sizeof(double))
    {
        return ORDER_STATS_ERR_NOMEM;
    }
    newBuf = (double *)malloc(n * sizeof(double));
    if (newBuf == NULL)
    {
        return ORDER_STATS_ERR_NOMEM;
    }
    free(w->fallbackBufVec);
    w->fallbackBufVec = newBuf;
    w->fallbackCap = n;
    return ORDER_STATS_OK;
}

static inline double _dualHeapMedian(
    MovMedianWork *w,
    const double *srcVec,
    const uint8_t *validMaskVec,
    size_t n,
    int *hasFallbackPtr,
    double *fallbackValPtr,
    int *oomPtr)
{
    if (w->lowSize > 0U)
    {
        if (w->lowSize > w->highSize)
        {
            return w->lowValVec[0];
        }
        return _midpointF64(w->lowValVec[0], w->highValVec[0]);
    }
    if (*hasFallbackPtr == 0)
    {
        if (_ensureFallbackBuf(w, n) != ORDER_STATS_OK)
        {
            *oomPtr = 1;
            return 0.0;
        }
        *fallbackValPtr = medianMasked(srcVec, validMaskVec, n, w->fallbackBufVec);
        *hasFallbackPtr = 1;
    }
    return *fallbackValPtr;
}

MovMedianWork *movMedianAlloc(size_t maxWindow)
{
    MovMedianWork *work = NULL;
    size_t halfWindow = 0U;
    size_t heapCap = 0U;
    size_t doubleBytes = 0U;
    size_t u32Bytes = 0U;
    size_t totalBytes = 0U;

    if (maxWindow == 0U || maxWindow > (size_t)(UINT32_MAX / 4U))
    {
        return NULL;
    }

    work = (MovMedianWork *)calloc(1U, sizeof(MovMedianWork));
    if (work == NULL)
    {
        return NULL;
    }
    work->maxWindow = maxWindow;

    if (maxWindow == 1U)
    {
        return work;
    }

    halfWindow = maxWindow >> 1;
    heapCap = halfWindow + 2U;

    /* lay out heap arrays by alignment (8, 4, 1) */
    if (heapCap > SIZE_MAX / (2U * sizeof(double)) ||
        (2U * heapCap + maxWindow) > SIZE_MAX / sizeof(uint32_t))
    {
        free(work);
        return NULL;
    }
    doubleBytes = 2U * heapCap * sizeof(double);
    u32Bytes = (2U * heapCap + maxWindow) * sizeof(uint32_t);
    if (doubleBytes > SIZE_MAX - u32Bytes ||
        doubleBytes + u32Bytes > SIZE_MAX - maxWindow)
    {
        free(work);
        return NULL;
    }
    totalBytes = doubleBytes + u32Bytes + maxWindow;

    work->heapBuf = (unsigned char *)malloc(totalBytes);
    if (work->heapBuf == NULL)
    {
        free(work);
        return NULL;
    }

    work->heapCap = heapCap;
    work->lowValVec = (double *)work->heapBuf;
    work->highValVec = work->lowValVec + heapCap;
    work->lowSlotVec = (uint32_t *)(work->heapBuf + doubleBytes);
    work->highSlotVec = work->lowSlotVec + heapCap;
    work->heapPosVec = work->highSlotVec + heapCap;
    work->heapSideVec = work->heapBuf + doubleBytes + u32Bytes;
    return work;
}

void movMedianFree(MovMedianWork *work)
{
    if (work == NULL)
    {
        return;
    }
    free(work->heapBuf);
    free(work->fallbackBufVec);
    free(work);
}

static int _movMedian1dWithWork(
    const double *srcVec,
    const uint8_t *validMaskVec,
    size_t n,
    size_t windowBins,
    MovMedianEndMode endMode,
    double *outVec,
    MovMedianWork *w)
{
    size_t halfWindow = windowBins >> 1;
    size_t i = 0U;
    int hasFallback = 0;
    int oom = 0;
    double fallbackVal = 0.0;
    double curMed = 0.0;
    uint32_t slot = 0U;

    /* O(n) path for windowBins == 3 */
    if (validMaskVec == NULL && windowBins == 3U)
    {
        if (endMode == MOVMED_PADVALUE)
        {
            if (n == 1U)
            {
                outVec[0] = srcVec[0];
                return ORDER_STATS_OK;
            }
            outVec[0] = srcVec[0];
            for (i = 1U; i + 1U < n; i++)
            {
                outVec[i] = _med3F64(srcVec[i - 1U], srcVec[i], srcVec[i + 1U]);
            }
            outVec[n - 1U] = srcVec[n - 1U];
            return ORDER_STATS_OK;
        }
        /* edge-extend path for n > 3 */
        outVec[0] = _med3F64(srcVec[0], srcVec[1], srcVec[2]);
        for (i = 1U; i + 1U < n; i++)
        {
            outVec[i] = _med3F64(srcVec[i - 1U], srcVec[i], srcVec[i + 1U]);
        }
        outVec[n - 1U] = outVec[n - 2U];
        return ORDER_STATS_OK;
    }

    w->lowSize = 0U;
    w->highSize = 0U;
    memset(w->heapSideVec, 0, windowBins * sizeof(uint8_t));

    if (endMode == MOVMED_EDGE_EXTEND)
    {
        size_t pos = 0U;

        /* initialize dual heap on [0, windowBins) */
        if (validMaskVec == NULL)
        {
            for (i = 0U; i < windowBins; i++)
            {
                _dualHeapInsert(w, (uint32_t)i, srcVec[i]);
            }
        }
        else
        {
            for (i = 0U; i < windowBins; i++)
            {
                if (validMaskVec[i] != 0U)
                {
                    _dualHeapInsert(w, (uint32_t)i, srcVec[i]);
                }
            }
        }

        curMed = _dualHeapMedian(
            w, srcVec, validMaskVec, n, &hasFallback, &fallbackVal, &oom);
        if (oom != 0)
        {
            return ORDER_STATS_ERR_NOMEM;
        }
        for (i = 0U; i <= halfWindow; i++)
        {
            outVec[i] = curMed;
        }

        /* advance window [pos - windowBins + 1, pos] */
        slot = 0U;
        if (validMaskVec == NULL)
        {
            for (pos = windowBins; pos < n; pos++)
            {
                _dualHeapReplace(w, slot, srcVec[pos]);
                curMed = w->lowValVec[0];
                outVec[pos - halfWindow] = curMed;
                slot += 1U;
                if ((size_t)slot == windowBins)
                {
                    slot = 0U;
                }
            }
        }
        else
        {
            for (pos = windowBins; pos < n; pos++)
            {
                const int outValid = (w->heapSideVec[slot] != 0U);
                const int inValid = (validMaskVec[pos] != 0U);

                if (outValid && inValid)
                {
                    _dualHeapReplace(w, slot, srcVec[pos]);
                }
                else if (outValid)
                {
                    _dualHeapRemove(w, slot);
                }
                else if (inValid)
                {
                    _dualHeapInsert(w, slot, srcVec[pos]);
                }

                curMed = _dualHeapMedian(
                    w, srcVec, validMaskVec, n, &hasFallback, &fallbackVal, &oom);
                if (oom != 0)
                {
                    return ORDER_STATS_ERR_NOMEM;
                }
                outVec[pos - halfWindow] = curMed;
                slot += 1U;
                if ((size_t)slot == windowBins)
                {
                    slot = 0U;
                }
            }
        }

        /* repeat last window median to right edge */
        for (i = n - halfWindow; i < n; i++)
        {
            outVec[i] = curMed;
        }
        return ORDER_STATS_OK;
    }

    /* initialize PADVALUE dual heap at i = 0 */
    for (i = 0U; i < windowBins; i++)
    {
        size_t srcIdx = 0U;
        if (i > halfWindow)
        {
            if (i - halfWindow < n)
            {
                srcIdx = i - halfWindow;
            }
            else
            {
                srcIdx = n - 1U;
            }
        }
        if (validMaskVec == NULL || validMaskVec[srcIdx] != 0U)
        {
            _dualHeapInsert(w, (uint32_t)i, srcVec[srcIdx]);
        }
    }

    curMed = _dualHeapMedian(
        w, srcVec, validMaskVec, n, &hasFallback, &fallbackVal, &oom);
    if (oom != 0)
    {
        return ORDER_STATS_ERR_NOMEM;
    }
    outVec[0] = curMed;

    /* advance ring array across i = 1:n-1 */
    slot = 0U;
    if (validMaskVec == NULL)
    {
        for (i = 1U; i < n; i++)
        {
            size_t inIdx = n - 1U;
            if (halfWindow < n && i < n - halfWindow)
            {
                inIdx = i + halfWindow;
            }
            _dualHeapReplace(w, slot, srcVec[inIdx]);
            outVec[i] = w->lowValVec[0];
            slot += 1U;
            if ((size_t)slot == windowBins)
            {
                slot = 0U;
            }
        }
    }
    else
    {
        for (i = 1U; i < n; i++)
        {
            size_t inIdx = n - 1U;
            int outValid = 0;
            int inValid = 0;

            if (halfWindow < n && i < n - halfWindow)
            {
                inIdx = i + halfWindow;
            }
            outValid = (w->heapSideVec[slot] != 0U);
            inValid = (validMaskVec[inIdx] != 0U);

            if (outValid && inValid)
            {
                _dualHeapReplace(w, slot, srcVec[inIdx]);
            }
            else if (outValid)
            {
                _dualHeapRemove(w, slot);
            }
            else if (inValid)
            {
                _dualHeapInsert(w, slot, srcVec[inIdx]);
            }

            curMed = _dualHeapMedian(
                w, srcVec, validMaskVec, n, &hasFallback, &fallbackVal, &oom);
            if (oom != 0)
            {
                return ORDER_STATS_ERR_NOMEM;
            }
            outVec[i] = curMed;
            slot += 1U;
            if ((size_t)slot == windowBins)
            {
                slot = 0U;
            }
        }
    }
    return ORDER_STATS_OK;
}

static int _movMedian1dDispatch(
    const double *srcVec,
    const uint8_t *validMaskVec,
    size_t n,
    size_t windowBins,
    MovMedianEndMode endMode,
    double *outVec,
    MovMedianWork *work)
{
    size_t i = 0U;
    MovMedianWork *localWork = NULL;
    MovMedianWork *useWork = work;
    int status = ORDER_STATS_OK;

    /* special case single-element input */
    if (n == 1U)
    {
        outVec[0] = srcVec[0];
        return ORDER_STATS_OK;
    }

    /* special case single-bin window */
    if (windowBins == 1U)
    {
        int hasFallback = 0;
        double fallbackVal = 0.0;
        double *scratchVec = NULL;

        if (validMaskVec == NULL)
        {
            memcpy(outVec, srcVec, n * sizeof(double));
            return ORDER_STATS_OK;
        }
        for (i = 0U; i < n; i++)
        {
            if (validMaskVec[i] != 0U)
            {
                outVec[i] = srcVec[i];
            }
            else
            {
                if (hasFallback == 0)
                {
                    if (work != NULL)
                    {
                        if (_ensureFallbackBuf(work, n) != ORDER_STATS_OK)
                        {
                            return ORDER_STATS_ERR_NOMEM;
                        }
                        fallbackVal = medianMasked(
                            srcVec, validMaskVec, n, work->fallbackBufVec);
                    }
                    else
                    {
                        scratchVec = (double *)malloc(n * sizeof(double));
                        if (scratchVec == NULL)
                        {
                            return ORDER_STATS_ERR_NOMEM;
                        }
                        fallbackVal = medianMasked(
                            srcVec, validMaskVec, n, scratchVec);
                        free(scratchVec);
                        scratchVec = NULL;
                    }
                    hasFallback = 1;
                }
                outVec[i] = fallbackVal;
            }
        }
        return ORDER_STATS_OK;
    }

    /* full-row EDGE_EXTEND reduces to one O(n) masked median */
    if (endMode == MOVMED_EDGE_EXTEND && windowBins == n)
    {
        double rowMed = 0.0;

        if (work != NULL)
        {
            if (_ensureFallbackBuf(work, n) != ORDER_STATS_OK)
            {
                return ORDER_STATS_ERR_NOMEM;
            }
            rowMed = medianMasked(srcVec, validMaskVec, n, work->fallbackBufVec);
        }
        else
        {
            double *scratchVec = (double *)malloc(n * sizeof(double));
            if (scratchVec == NULL)
            {
                return ORDER_STATS_ERR_NOMEM;
            }
            rowMed = medianMasked(srcVec, validMaskVec, n, scratchVec);
            free(scratchVec);
        }
        for (i = 0U; i < n; i++)
        {
            outVec[i] = rowMed;
        }
        return ORDER_STATS_OK;
    }

    if (validMaskVec == NULL && windowBins == 3U)
    {
        return _movMedian1dWithWork(
            srcVec, NULL, n, 3U, endMode, outVec, NULL);
    }

    if (work != NULL)
    {
        if (work->maxWindow < windowBins)
        {
            return ORDER_STATS_ERR_ARG;
        }
    }
    else
    {
        localWork = movMedianAlloc(windowBins);
        if (localWork == NULL)
        {
            return ORDER_STATS_ERR_NOMEM;
        }
        useWork = localWork;
    }

    status = _movMedian1dWithWork(
        srcVec, validMaskVec, n, windowBins, endMode, outVec, useWork);
    movMedianFree(localWork);
    return status;
}

int movMedian1d(
    const double *srcVec,
    const uint8_t *validMaskVec,
    size_t n,
    size_t windowBins,
    MovMedianEndMode endMode,
    double *outVec,
    MovMedianWork *work)
{
    size_t i = 0U;

    if (srcVec == NULL || outVec == NULL || srcVec == outVec || n == 0U)
    {
        return ORDER_STATS_ERR_ARG;
    }
    if (windowBins == 0U || (windowBins & 1U) == 0U)
    {
        return ORDER_STATS_ERR_ARG;
    }
    if (endMode != MOVMED_PADVALUE && endMode != MOVMED_EDGE_EXTEND)
    {
        return ORDER_STATS_ERR_ARG;
    }
    if (endMode == MOVMED_EDGE_EXTEND && windowBins > n)
    {
        return ORDER_STATS_ERR_ARG;
    }
    if (work != NULL && work->maxWindow < windowBins)
    {
        return ORDER_STATS_ERR_ARG;
    }
    if (n > SIZE_MAX / sizeof(double))
    {
        return ORDER_STATS_ERR_NOMEM;
    }

    /* reject NaN in valid entries and check if all masked */
    if (validMaskVec != NULL)
    {
        size_t validCount = 0U;
        for (i = 0U; i < n; i++)
        {
            if (validMaskVec[i] != 0U)
            {
                if (isnan(srcVec[i]))
                {
                    return ORDER_STATS_ERR_ARG;
                }
                validCount += 1U;
            }
        }
        if (validCount == 0U)
        {
            memset(outVec, 0, n * sizeof(double));
            return ORDER_STATS_OK;
        }
    }
    else
    {
        for (i = 0U; i < n; i++)
        {
            if (isnan(srcVec[i]))
            {
                return ORDER_STATS_ERR_ARG;
            }
        }
    }

    return _movMedian1dDispatch(
        srcVec, validMaskVec, n, windowBins, endMode, outVec, work);
}

int rollingMedianBaseline(
    const double *valuesMat,
    const uint8_t *validMaskVec,
    size_t m,
    size_t n,
    size_t windowBins,
    double *baselineMat)
{
    size_t rowIdx = 0U;
    size_t i = 0U;
    size_t workWindow = windowBins;
    MovMedianWork *work = NULL;
    int status = ORDER_STATS_OK;

    if (m == 0U || n == 0U || valuesMat == NULL || baselineMat == NULL ||
        valuesMat == baselineMat)
    {
        return ORDER_STATS_ERR_ARG;
    }
    if (windowBins == 0U || windowBins > n || (windowBins & 1U) == 0U)
    {
        return ORDER_STATS_ERR_ARG;
    }
    if (n > SIZE_MAX / sizeof(double) || m > SIZE_MAX / (n * sizeof(double)))
    {
        return ORDER_STATS_ERR_NOMEM;
    }

    /* reject NaN in valid entries and check if all masked */
    if (validMaskVec != NULL)
    {
        size_t validCount = 0U;
        for (i = 0U; i < n; i++)
        {
            if (validMaskVec[i] != 0U)
            {
                validCount += 1U;
            }
        }
        if (validCount == 0U)
        {
            memset(baselineMat, 0, m * n * sizeof(double));
            return ORDER_STATS_OK;
        }
        for (rowIdx = 0U; rowIdx < m; rowIdx++)
        {
            const double *rowVec = valuesMat + rowIdx * n;
            for (i = 0U; i < n; i++)
            {
                if (validMaskVec[i] != 0U && isnan(rowVec[i]))
                {
                    return ORDER_STATS_ERR_ARG;
                }
            }
        }
    }
    else
    {
        const size_t total = m * n;
        for (i = 0U; i < total; i++)
        {
            if (isnan(valuesMat[i]))
            {
                return ORDER_STATS_ERR_ARG;
            }
        }
    }

    if (windowBins == 1U && validMaskVec == NULL)
    {
        memcpy(baselineMat, valuesMat, m * n * sizeof(double));
        return ORDER_STATS_OK;
    }

    /* share one workspace across all m rows */
    if (windowBins == n || (windowBins == 3U && validMaskVec == NULL))
    {
        workWindow = 1U;
    }
    work = movMedianAlloc(workWindow);
    if (work == NULL)
    {
        return ORDER_STATS_ERR_NOMEM;
    }

    for (rowIdx = 0U; rowIdx < m; rowIdx++)
    {
        const double *rowVec = valuesMat + rowIdx * n;
        double *outRowVec = baselineMat + rowIdx * n;
        status = _movMedian1dDispatch(
            rowVec,
            validMaskVec,
            n,
            windowBins,
            MOVMED_EDGE_EXTEND,
            outRowVec,
            work);
        if (status != ORDER_STATS_OK)
        {
            break;
        }
    }

    movMedianFree(work);
    return status;
}
