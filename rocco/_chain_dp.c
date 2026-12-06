/**
 * @file _chain_dp.c
 * @brief Solve a variant of the ROCCO-ILP as a binary chain using a two-state DP
 *
 */

#include "_chain_dp.h"

#include <stdlib.h>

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
