/**
 * @file _chain_dp.c
 * @brief Solve a variant of the ROCCO-ILP as a binary chain using a two-state DP
 *
 */

#include "_chain_dp.h"

#include <stdlib.h>
#include <string.h>

/**
 * @brief Solve the ROCCO-ILP as a dynamic program
 *
 * @param[in]  scores        Per-locus enrichment scores of length @p n.
 * @param[in]  switchCosts   Adjacent boundary transition penalties of
 *                              length @p n - 1 (may be @c NULL when @p n == 1).
 * @param[in]  n                Number of total loci in the chain / contig
 * @param[in]  selectionCosts   Per-locus 'selection penalty' incurred by
 *                              choosing the active state 1.
 * @param[out] solutionVec      output array of length @p n that gets filled with
 *                              the optimal solution `{0, 1}^n`.
 * @param[out] bestValOut       Optional pointer receiving the
 *                              objective value (may be @c NULL).
 * @param[out] bestCountOut     Optional pointer receiving the number of selected
 *                              loci in @p solutionVec (may be @c NULL).
 *
 * @retval CHAIN_DP_OK        Solved successfully.
 * @retval CHAIN_DP_ERR_ARG   @p n == 0 or a required pointer is @c NULL.
 * @retval CHAIN_DP_ERR_NOMEM Backpointer allocation failed.
 */
int solvePenalizedChain(
    const double *scores,
    const double *switchCosts,
    size_t n,
    double selectionCosts,
    uint8_t *solutionVec,
    double *bestValOut,
    int64_t *bestCountOut)
{
    uint8_t *backtrackBuf = NULL;
    uint8_t *bt0Vec = NULL;
    uint8_t *bt1Vec = NULL;
    double prev0Val = 0.0;
    double prev1Val = 0.0;
    int64_t prev0Count = 0;
    int64_t prev1Count = 1;
    double bestVal = 0.0;
    int64_t bestCount = 0;
    int state = 0;
    size_t i = 0;

    if (n == 0U || scores == NULL || solutionVec == NULL)
    {
        return CHAIN_DP_ERR_ARG;
    }
    if (n > 1U && switchCosts == NULL)
    {
        return CHAIN_DP_ERR_ARG;
    }

    prev0Val = 0.0;
    prev0Count = 0;
    prev1Val = scores[0] - selectionCosts;
    prev1Count = 1;

    /* trivial case n == 1 */
    if (n == 1U)
    {
        if (prev1Val > prev0Val)
        {
            bestVal = prev1Val;
            bestCount = 1;
            solutionVec[0] = 1U;
        }
        else
        {
            bestVal = prev0Val;
            bestCount = 0;
            solutionVec[0] = 0U;
        }
        if (bestValOut != NULL)
        {
            *bestValOut = bestVal;
        }
        if (bestCountOut != NULL)
        {
            *bestCountOut = bestCount;
        }
        return CHAIN_DP_OK;
    }

    if (n > SIZE_MAX / 2U)
    {
        return CHAIN_DP_ERR_NOMEM;
    }

    backtrackBuf = (uint8_t *)malloc(2U * n * sizeof(uint8_t));
    if (backtrackBuf == NULL)
    {
        return CHAIN_DP_ERR_NOMEM;
    }

    /*
     * [STATE0 backtracking vec | STATE1 backtracking vec]
     * bt0Vec: [0, n):  backtrack for state 0
     * bt1Vec: [n, 2n): backtrack for state 1
     */
    bt0Vec = backtrackBuf;
    bt1Vec = backtrackBuf + n;

    /*
     * Fill DP table according to:
     *   V_i(0) = max(V_{i-1}(0), V_{i-1}(1) - c_{i-1})
     *   V_i(1) = max(V_{i-1}(1), V_{i-1}(0) - c_{i-1}) + (s_i - lambda)
     * 
     * Backtracking arrays get:
     *   bt0Vec[i] = argmax_{u in {0, 1}} (V_{i-1}(u) - c_{i-1} * |0 - u|)
     *   bt1Vec[i] = argmax_{u in {0, 1}} (V_{i-1}(u) - c_{i-1} * |1 - u|)
     *   (ties break toward smaller count or staying)
     */
    for (i = 1U; i < n; ++i)
    {
        const double switchCost = switchCosts[i - 1U];
        const double stay0Val = prev0Val;
        const int64_t stay0Count = prev0Count;
        const double switch0Val = prev1Val - switchCost;
        const int64_t switch0Count = prev1Count;
        double new0Val = 0.0;
        int64_t new0Count = 0;

        const double stay1Val = prev1Val + scores[i] - selectionCosts;
        const int64_t stay1Count = prev1Count + 1;
        const double switch1Val =
            prev0Val - switchCost + scores[i] - selectionCosts;
        const int64_t switch1Count = prev0Count + 1;
        double new1Val = 0.0;
        int64_t new1Count = 0;

        /*
         * Switch if strictly higher value or on an
         * ... exact value tie with a smaller count
         */
        if (switch0Val > stay0Val ||
            (switch0Val == stay0Val && switch0Count < stay0Count))
        {
            new0Val = switch0Val;
            new0Count = switch0Count;
            bt0Vec[i] = 1U;
        }
        else
        {
            new0Val = stay0Val;
            new0Count = stay0Count;
            bt0Vec[i] = 0U;
        }

        if (switch1Val > stay1Val ||
            (switch1Val == stay1Val && switch1Count < stay1Count))
        {
            new1Val = switch1Val;
            new1Count = switch1Count;
            bt1Vec[i] = 0U; // switched from 0
        }
        else
        {
            new1Val = stay1Val;
            new1Count = stay1Count;
            bt1Vec[i] = 1U; // stayed in 1
        }

        prev0Val = new0Val;
        prev0Count = new0Count;
        prev1Val = new1Val;
        prev1Count = new1Count;
    }

    if (prev1Val > prev0Val ||
        (prev1Val == prev0Val && prev1Count < prev0Count))
    {
        bestVal = prev1Val;
        bestCount = prev1Count;
        state = 1;
    }
    else
    {
        bestVal = prev0Val;
        bestCount = prev0Count;
        state = 0;
    }

    solutionVec[n - 1U] = (uint8_t)state;

    for (i = n - 1U; i > 0U; --i)
    {
        state = (state == 0) ? (int)bt0Vec[i] : (int)bt1Vec[i];
        solutionVec[i - 1U] = (uint8_t)state;
    }

    free(backtrackBuf);

    if (bestValOut != NULL)
    {
        *bestValOut = bestVal;
    }
    if (bestCountOut != NULL)
    {
        *bestCountOut = bestCount;
    }

    return CHAIN_DP_OK;
}

typedef struct {
    double *lowValVec;
    double *highValVec;
    uint32_t *lowSlotVec;
    uint32_t *highSlotVec;
    uint32_t *heapPosVec;
    uint8_t *heapSideVec;
    size_t lowSize;
    size_t highSize;
} DualHeapState;

static void _quickselect3WayC(
    double *bufVec,
    size_t n,
    size_t targetRank)
{
    ptrdiff_t lowIdx = 0;
    ptrdiff_t highIdx = (ptrdiff_t)n - 1;
    const ptrdiff_t rank = (ptrdiff_t)targetRank;

    /* iterative 3-way Dutch National Flag partition stays O(n) on heavy ties */
    while (lowIdx < highIdx)
    {
        const ptrdiff_t midIdx = lowIdx + ((highIdx - lowIdx) >> 1);
        const double lowVal = bufVec[lowIdx];
        const double midVal = bufVec[midIdx];
        const double highVal = bufVec[highIdx];
        double pivotVal = midVal;
        ptrdiff_t lessIdx = lowIdx;
        ptrdiff_t greaterIdx = highIdx;
        ptrdiff_t scanIdx = lowIdx;

        if (lowVal < midVal)
        {
            if (midVal < highVal)
            {
                pivotVal = midVal;
            }
            else if (lowVal < highVal)
            {
                pivotVal = highVal;
            }
            else
            {
                pivotVal = lowVal;
            }
        }
        else
        {
            if (lowVal < highVal)
            {
                pivotVal = lowVal;
            }
            else if (midVal < highVal)
            {
                pivotVal = highVal;
            }
            else
            {
                pivotVal = midVal;
            }
        }

        while (scanIdx <= greaterIdx)
        {
            const double curVal = bufVec[scanIdx];
            if (curVal < pivotVal)
            {
                bufVec[scanIdx] = bufVec[lessIdx];
                bufVec[lessIdx] = curVal;
                lessIdx += 1;
                scanIdx += 1;
            }
            else if (curVal > pivotVal)
            {
                bufVec[scanIdx] = bufVec[greaterIdx];
                bufVec[greaterIdx] = curVal;
                greaterIdx -= 1;
            }
            else
            {
                scanIdx += 1;
            }
        }

        if (rank < lessIdx)
        {
            highIdx = lessIdx - 1;
        }
        else if (rank > greaterIdx)
        {
            lowIdx = greaterIdx + 1;
        }
        else
        {
            return;
        }
    }
}

static double _exactMedianValidC(
    const double *rowVec,
    const uint8_t *validMaskVec,
    size_t n,
    double *scratchVec)
{
    size_t validCount = 0U;
    size_t i = 0U;
    size_t midIdx = 0U;
    double loVal = 0.0;
    double hiVal = 0.0;

    if (validMaskVec == NULL)
    {
        memcpy(scratchVec, rowVec, n * sizeof(double));
        validCount = n;
    }
    else
    {
        for (i = 0U; i < n; ++i)
        {
            if (validMaskVec[i] != 0U)
            {
                scratchVec[validCount] = rowVec[i];
                validCount += 1U;
            }
        }
    }

    if (validCount == 0U)
    {
        return 0.0;
    }
    if (validCount == 1U)
    {
        return scratchVec[0];
    }

    midIdx = validCount >> 1;
    if ((validCount & 1U) == 1U)
    {
        _quickselect3WayC(scratchVec, validCount, midIdx);
        return scratchVec[midIdx];
    }

    _quickselect3WayC(scratchVec, validCount, midIdx - 1U);
    loVal = scratchVec[midIdx - 1U];
    hiVal = scratchVec[midIdx];
    for (i = midIdx + 1U; i < validCount; ++i)
    {
        if (scratchVec[i] < hiVal)
        {
            hiVal = scratchVec[i];
        }
    }
    return 0.5 * (loVal + hiVal);
}

static inline void _lowSiftUp(DualHeapState *h, size_t pos)
{
    const double val = h->lowValVec[pos];
    const uint32_t slot = h->lowSlotVec[pos];

    while (pos > 0U)
    {
        const size_t parent = (pos - 1U) >> 2;
        if (h->lowValVec[parent] >= val)
        {
            break;
        }
        h->lowValVec[pos] = h->lowValVec[parent];
        h->lowSlotVec[pos] = h->lowSlotVec[parent];
        h->heapPosVec[h->lowSlotVec[pos]] = (uint32_t)pos;
        pos = parent;
    }
    h->lowValVec[pos] = val;
    h->lowSlotVec[pos] = slot;
    h->heapPosVec[slot] = (uint32_t)pos;
}

static inline void _lowSiftDown(DualHeapState *h, size_t pos)
{
    const double val = h->lowValVec[pos];
    const uint32_t slot = h->lowSlotVec[pos];
    const size_t size = h->lowSize;

    for (;;)
    {
        const size_t first = (pos << 2) + 1U;
        size_t best = first;
        double bestVal = 0.0;

        if (first >= size)
        {
            break;
        }
        bestVal = h->lowValVec[first];
        if (first + 1U < size && h->lowValVec[first + 1U] > bestVal)
        {
            best = first + 1U;
            bestVal = h->lowValVec[best];
        }
        if (first + 2U < size && h->lowValVec[first + 2U] > bestVal)
        {
            best = first + 2U;
            bestVal = h->lowValVec[best];
        }
        if (first + 3U < size && h->lowValVec[first + 3U] > bestVal)
        {
            best = first + 3U;
            bestVal = h->lowValVec[best];
        }
        if (bestVal <= val)
        {
            break;
        }
        h->lowValVec[pos] = bestVal;
        h->lowSlotVec[pos] = h->lowSlotVec[best];
        h->heapPosVec[h->lowSlotVec[pos]] = (uint32_t)pos;
        pos = best;
    }
    h->lowValVec[pos] = val;
    h->lowSlotVec[pos] = slot;
    h->heapPosVec[slot] = (uint32_t)pos;
}

static inline void _highSiftUp(DualHeapState *h, size_t pos)
{
    const double val = h->highValVec[pos];
    const uint32_t slot = h->highSlotVec[pos];

    while (pos > 0U)
    {
        const size_t parent = (pos - 1U) >> 2;
        if (h->highValVec[parent] <= val)
        {
            break;
        }
        h->highValVec[pos] = h->highValVec[parent];
        h->highSlotVec[pos] = h->highSlotVec[parent];
        h->heapPosVec[h->highSlotVec[pos]] = (uint32_t)pos;
        pos = parent;
    }
    h->highValVec[pos] = val;
    h->highSlotVec[pos] = slot;
    h->heapPosVec[slot] = (uint32_t)pos;
}

static inline void _highSiftDown(DualHeapState *h, size_t pos)
{
    const double val = h->highValVec[pos];
    const uint32_t slot = h->highSlotVec[pos];
    const size_t size = h->highSize;

    for (;;)
    {
        const size_t first = (pos << 2) + 1U;
        size_t best = first;
        double bestVal = 0.0;

        if (first >= size)
        {
            break;
        }
        bestVal = h->highValVec[first];
        if (first + 1U < size && h->highValVec[first + 1U] < bestVal)
        {
            best = first + 1U;
            bestVal = h->highValVec[best];
        }
        if (first + 2U < size && h->highValVec[first + 2U] < bestVal)
        {
            best = first + 2U;
            bestVal = h->highValVec[best];
        }
        if (first + 3U < size && h->highValVec[first + 3U] < bestVal)
        {
            best = first + 3U;
            bestVal = h->highValVec[best];
        }
        if (bestVal >= val)
        {
            break;
        }
        h->highValVec[pos] = bestVal;
        h->highSlotVec[pos] = h->highSlotVec[best];
        h->heapPosVec[h->highSlotVec[pos]] = (uint32_t)pos;
        pos = best;
    }
    h->highValVec[pos] = val;
    h->highSlotVec[pos] = slot;
    h->heapPosVec[slot] = (uint32_t)pos;
}

static inline void _dualHeapRebalance(DualHeapState *h)
{
    if (h->lowSize > h->highSize + 1U)
    {
        const double topVal = h->lowValVec[0];
        const uint32_t topSlot = h->lowSlotVec[0];
        const size_t dstPos = h->highSize;

        h->lowSize -= 1U;
        if (h->lowSize > 0U)
        {
            h->lowValVec[0] = h->lowValVec[h->lowSize];
            h->lowSlotVec[0] = h->lowSlotVec[h->lowSize];
            h->heapPosVec[h->lowSlotVec[0]] = 0U;
            _lowSiftDown(h, 0U);
        }

        h->highValVec[dstPos] = topVal;
        h->highSlotVec[dstPos] = topSlot;
        h->heapSideVec[topSlot] = 2U;
        h->heapPosVec[topSlot] = (uint32_t)dstPos;
        h->highSize = dstPos + 1U;
        _highSiftUp(h, dstPos);
    }
    else if (h->highSize > h->lowSize)
    {
        const double topVal = h->highValVec[0];
        const uint32_t topSlot = h->highSlotVec[0];
        const size_t dstPos = h->lowSize;

        h->highSize -= 1U;
        if (h->highSize > 0U)
        {
            h->highValVec[0] = h->highValVec[h->highSize];
            h->highSlotVec[0] = h->highSlotVec[h->highSize];
            h->heapPosVec[h->highSlotVec[0]] = 0U;
            _highSiftDown(h, 0U);
        }

        h->lowValVec[dstPos] = topVal;
        h->lowSlotVec[dstPos] = topSlot;
        h->heapSideVec[topSlot] = 1U;
        h->heapPosVec[topSlot] = (uint32_t)dstPos;
        h->lowSize = dstPos + 1U;
        _lowSiftUp(h, dstPos);
    }
}

static inline void _dualHeapInsert(
    DualHeapState *h,
    uint32_t slot,
    double val)
{
    if (h->lowSize == 0U || val <= h->lowValVec[0])
    {
        const size_t dstPos = h->lowSize;
        h->lowValVec[dstPos] = val;
        h->lowSlotVec[dstPos] = slot;
        h->heapSideVec[slot] = 1U;
        h->heapPosVec[slot] = (uint32_t)dstPos;
        h->lowSize = dstPos + 1U;
        _lowSiftUp(h, dstPos);
    }
    else
    {
        const size_t dstPos = h->highSize;
        h->highValVec[dstPos] = val;
        h->highSlotVec[dstPos] = slot;
        h->heapSideVec[slot] = 2U;
        h->heapPosVec[slot] = (uint32_t)dstPos;
        h->highSize = dstPos + 1U;
        _highSiftUp(h, dstPos);
    }
    _dualHeapRebalance(h);
}

static inline void _dualHeapRemove(DualHeapState *h, uint32_t slot)
{
    const uint8_t side = h->heapSideVec[slot];
    const size_t pos = (size_t)h->heapPosVec[slot];

    h->heapSideVec[slot] = 0U;
    if (side == 1U)
    {
        h->lowSize -= 1U;
        if (pos < h->lowSize)
        {
            const double oldVal = h->lowValVec[pos];
            const double moveVal = h->lowValVec[h->lowSize];
            const uint32_t moveSlot = h->lowSlotVec[h->lowSize];

            h->lowValVec[pos] = moveVal;
            h->lowSlotVec[pos] = moveSlot;
            h->heapPosVec[moveSlot] = (uint32_t)pos;
            if (moveVal > oldVal)
            {
                _lowSiftUp(h, pos);
            }
            else if (moveVal < oldVal)
            {
                _lowSiftDown(h, pos);
            }
        }
    }
    else if (side == 2U)
    {
        h->highSize -= 1U;
        if (pos < h->highSize)
        {
            const double oldVal = h->highValVec[pos];
            const double moveVal = h->highValVec[h->highSize];
            const uint32_t moveSlot = h->highSlotVec[h->highSize];

            h->highValVec[pos] = moveVal;
            h->highSlotVec[pos] = moveSlot;
            h->heapPosVec[moveSlot] = (uint32_t)pos;
            if (moveVal < oldVal)
            {
                _highSiftUp(h, pos);
            }
            else if (moveVal > oldVal)
            {
                _highSiftDown(h, pos);
            }
        }
    }
    _dualHeapRebalance(h);
}

static inline void _dualHeapReplace(
    DualHeapState *h,
    uint32_t slot,
    double newVal)
{
    const uint8_t side = h->heapSideVec[slot];
    const size_t pos = (size_t)h->heapPosVec[slot];

    /* in-place replacement avoids delete+rebalance and skips identical ties in O(1) */
    if (side == 1U)
    {
        const double oldVal = h->lowValVec[pos];
        if (newVal == oldVal)
        {
            return;
        }
        if (h->highSize == 0U || newVal <= h->highValVec[0])
        {
            h->lowValVec[pos] = newVal;
            if (newVal > oldVal)
            {
                _lowSiftUp(h, pos);
            }
            else
            {
                _lowSiftDown(h, pos);
            }
        }
        else
        {
            /* swap with high root so both heap sizes stay unchanged */
            const double topVal = h->highValVec[0];
            const uint32_t topSlot = h->highSlotVec[0];

            h->lowValVec[pos] = topVal;
            h->lowSlotVec[pos] = topSlot;
            h->heapSideVec[topSlot] = 1U;
            h->heapPosVec[topSlot] = (uint32_t)pos;
            _lowSiftUp(h, pos);

            h->highValVec[0] = newVal;
            h->highSlotVec[0] = slot;
            h->heapSideVec[slot] = 2U;
            h->heapPosVec[slot] = 0U;
            _highSiftDown(h, 0U);
        }
    }
    else if (side == 2U)
    {
        const double oldVal = h->highValVec[pos];
        if (newVal == oldVal)
        {
            return;
        }
        if (h->lowSize == 0U || newVal >= h->lowValVec[0])
        {
            h->highValVec[pos] = newVal;
            if (newVal < oldVal)
            {
                _highSiftUp(h, pos);
            }
            else
            {
                _highSiftDown(h, pos);
            }
        }
        else
        {
            /* swap with low root so both heap sizes stay unchanged */
            const double topVal = h->lowValVec[0];
            const uint32_t topSlot = h->lowSlotVec[0];

            h->highValVec[pos] = topVal;
            h->highSlotVec[pos] = topSlot;
            h->heapSideVec[topSlot] = 2U;
            h->heapPosVec[topSlot] = (uint32_t)pos;
            _highSiftUp(h, pos);

            h->lowValVec[0] = newVal;
            h->lowSlotVec[0] = slot;
            h->heapSideVec[slot] = 1U;
            h->heapPosVec[slot] = 0U;
            _lowSiftDown(h, 0U);
        }
    }
}

static inline double _dualHeapMedian(
    const DualHeapState *h,
    const double *rowVec,
    const uint8_t *validMaskVec,
    size_t n,
    double **fallbackBufPtr,
    int *hasFallbackPtr,
    double *fallbackValPtr,
    int *oomPtr)
{
    if (h->lowSize > 0U)
    {
        if (h->lowSize > h->highSize)
        {
            return h->lowValVec[0];
        }
        return 0.5 * (h->lowValVec[0] + h->highValVec[0]);
    }
    if (!(*hasFallbackPtr))
    {
        if (*fallbackBufPtr == NULL)
        {
            *fallbackBufPtr = (double *)malloc(n * sizeof(double));
            if (*fallbackBufPtr == NULL)
            {
                *oomPtr = 1;
                return 0.0;
            }
        }
        *fallbackValPtr = _exactMedianValidC(rowVec, validMaskVec, n, *fallbackBufPtr);
        *hasFallbackPtr = 1;
    }
    return *fallbackValPtr;
}

/**
 * @brief Compute a masked sliding-window median baseline for a 2D signal matrix.
 */
int rollingMedianBaseline(
    const double *valuesMat,
    const uint8_t *validMaskVec,
    size_t m,
    size_t n,
    size_t windowBins,
    double *baselineMat)
{
    size_t validCount = n;
    size_t halfWindow = 0U;
    size_t heapCap = 0U;
    size_t doubleBytes = 0U;
    size_t u32Bytes = 0U;
    size_t totalBytes = 0U;
    unsigned char *heapBuf = NULL;
    double *fallbackBuf = NULL;
    DualHeapState h;
    size_t rowIdx = 0U;
    size_t i = 0U;

    if (m == 0U || n == 0U || valuesMat == NULL || baselineMat == NULL ||
        valuesMat == baselineMat)
    {
        return CHAIN_DP_ERR_ARG;
    }
    if (windowBins == 0U || windowBins > n || (windowBins & 1U) == 0U)
    {
        return CHAIN_DP_ERR_ARG;
    }
    if (n > SIZE_MAX / sizeof(double) || m > SIZE_MAX / (n * sizeof(double)))
    {
        return CHAIN_DP_ERR_NOMEM;
    }

    if (validMaskVec != NULL)
    {
        validCount = 0U;
        for (i = 0U; i < n; ++i)
        {
            if (validMaskVec[i] != 0U)
            {
                validCount += 1U;
            }
        }
        if (validCount == 0U)
        {
            memset(baselineMat, 0, m * n * sizeof(double));
            return CHAIN_DP_OK;
        }
    }

    /* trivial single-bin window copies valid loci and fills masked loci with row median */
    if (windowBins == 1U)
    {
        if (validMaskVec == NULL)
        {
            memcpy(baselineMat, valuesMat, m * n * sizeof(double));
            return CHAIN_DP_OK;
        }
        for (rowIdx = 0U; rowIdx < m; ++rowIdx)
        {
            const double *rowVec = valuesMat + rowIdx * n;
            double *outRowVec = baselineMat + rowIdx * n;
            int hasFallback = 0;
            double fallbackVal = 0.0;

            for (i = 0U; i < n; ++i)
            {
                if (validMaskVec[i] != 0U)
                {
                    outRowVec[i] = rowVec[i];
                }
                else
                {
                    if (!hasFallback)
                    {
                        if (fallbackBuf == NULL)
                        {
                            fallbackBuf = (double *)malloc(n * sizeof(double));
                            if (fallbackBuf == NULL)
                            {
                                return CHAIN_DP_ERR_NOMEM;
                            }
                        }
                        fallbackVal = _exactMedianValidC(
                            rowVec, validMaskVec, n, fallbackBuf);
                        hasFallback = 1;
                    }
                    outRowVec[i] = fallbackVal;
                }
            }
        }
        free(fallbackBuf);
        return CHAIN_DP_OK;
    }

    /* full-row window reduces to one O(n) 3-way quickselect per row */
    if (windowBins == n)
    {
        fallbackBuf = (double *)malloc(n * sizeof(double));
        if (fallbackBuf == NULL)
        {
            return CHAIN_DP_ERR_NOMEM;
        }
        for (rowIdx = 0U; rowIdx < m; ++rowIdx)
        {
            const double *rowVec = valuesMat + rowIdx * n;
            double *outRowVec = baselineMat + rowIdx * n;
            const double rowMed = _exactMedianValidC(
                rowVec, validMaskVec, n, fallbackBuf);
            for (i = 0U; i < n; ++i)
            {
                outRowVec[i] = rowMed;
            }
        }
        free(fallbackBuf);
        return CHAIN_DP_OK;
    }

    if (windowBins > (size_t)(UINT32_MAX / 4U))
    {
        return CHAIN_DP_ERR_NOMEM;
    }

    halfWindow = windowBins >> 1;
    heapCap = halfWindow + 2U;

    /*
     * packed dual-heap workspace (ordered by descending alignment):
     *   [lowValVec: heapCap*8 | highValVec: heapCap*8 |
     *    lowSlotVec: heapCap*4 | highSlotVec: heapCap*4 |
     *    heapPosVec: windowBins*4 | heapSideVec: windowBins*1]
     */
    if (heapCap > SIZE_MAX / (2U * sizeof(double)) ||
        (2U * heapCap + windowBins) > SIZE_MAX / sizeof(uint32_t))
    {
        return CHAIN_DP_ERR_NOMEM;
    }
    doubleBytes = 2U * heapCap * sizeof(double);
    u32Bytes = (2U * heapCap + windowBins) * sizeof(uint32_t);
    if (doubleBytes > SIZE_MAX - u32Bytes ||
        doubleBytes + u32Bytes > SIZE_MAX - windowBins)
    {
        return CHAIN_DP_ERR_NOMEM;
    }
    totalBytes = doubleBytes + u32Bytes + windowBins;

    heapBuf = (unsigned char *)malloc(totalBytes);
    if (heapBuf == NULL)
    {
        return CHAIN_DP_ERR_NOMEM;
    }

    h.lowValVec = (double *)heapBuf;
    h.highValVec = h.lowValVec + heapCap;
    h.lowSlotVec = (uint32_t *)(heapBuf + doubleBytes);
    h.highSlotVec = h.lowSlotVec + heapCap;
    h.heapPosVec = h.highSlotVec + heapCap;
    h.heapSideVec = heapBuf + doubleBytes + u32Bytes;

    for (rowIdx = 0U; rowIdx < m; ++rowIdx)
    {
        const double *rowVec = valuesMat + rowIdx * n;
        double *outRowVec = baselineMat + rowIdx * n;
        int hasFallback = 0;
        int oom = 0;
        double fallbackVal = 0.0;
        double curMed = 0.0;
        uint32_t slot = 0U;
        size_t pos = 0U;

        h.lowSize = 0U;
        h.highSize = 0U;
        memset(h.heapSideVec, 0, windowBins * sizeof(uint8_t));

        /* seed dual heap on initial window [0, windowBins) */
        if (validMaskVec == NULL)
        {
            for (i = 0U; i < windowBins; ++i)
            {
                _dualHeapInsert(&h, (uint32_t)i, rowVec[i]);
            }
        }
        else
        {
            for (i = 0U; i < windowBins; ++i)
            {
                if (validMaskVec[i] != 0U)
                {
                    _dualHeapInsert(&h, (uint32_t)i, rowVec[i]);
                }
            }
        }

        curMed = _dualHeapMedian(
            &h, rowVec, validMaskVec, n,
            &fallbackBuf, &hasFallback, &fallbackVal, &oom);
        if (oom)
        {
            free(heapBuf);
            free(fallbackBuf);
            return CHAIN_DP_ERR_NOMEM;
        }
        for (i = 0U; i <= halfWindow; ++i)
        {
            outRowVec[i] = curMed;
        }

        /* slide window [pos - windowBins + 1, pos] writing center pos - halfWindow */
        slot = 0U;
        if (validMaskVec == NULL)
        {
            for (pos = windowBins; pos < n; ++pos)
            {
                _dualHeapReplace(&h, slot, rowVec[pos]);
                curMed = h.lowValVec[0];
                outRowVec[pos - halfWindow] = curMed;
                slot += 1U;
                if ((size_t)slot == windowBins)
                {
                    slot = 0U;
                }
            }
        }
        else
        {
            for (pos = windowBins; pos < n; ++pos)
            {
                const int outValid = (validMaskVec[pos - windowBins] != 0U);
                const int inValid = (validMaskVec[pos] != 0U);

                if (outValid && inValid)
                {
                    _dualHeapReplace(&h, slot, rowVec[pos]);
                }
                else if (outValid)
                {
                    _dualHeapRemove(&h, slot);
                }
                else if (inValid)
                {
                    _dualHeapInsert(&h, slot, rowVec[pos]);
                }

                curMed = _dualHeapMedian(
                    &h, rowVec, validMaskVec, n,
                    &fallbackBuf, &hasFallback, &fallbackVal, &oom);
                if (oom)
                {
                    free(heapBuf);
                    free(fallbackBuf);
                    return CHAIN_DP_ERR_NOMEM;
                }
                outRowVec[pos - halfWindow] = curMed;
                slot += 1U;
                if ((size_t)slot == windowBins)
                {
                    slot = 0U;
                }
            }
        }

        for (i = n - halfWindow; i < n; ++i)
        {
            outRowVec[i] = curMed;
        }
    }

    free(heapBuf);
    free(fallbackBuf);
    return CHAIN_DP_OK;
}
