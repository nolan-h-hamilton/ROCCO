/**
 * @file _chain_dp.c
 * @brief Solve the constrained optimization problem as a dynamic program for one chromosome
 */

#include "_chain_dp.h"

#include <stdlib.h>

/**
 * @brief Solve the constrained optimization problem as a dynamic program for one chromosome
 *
 * See related problems or the 'fused lasso'
 *
 *     - Johnson (2013, JCGS, doi:10.1080/10618600.2012.681238) and
 *     - Madrid Padilla et al. (2017, JMLR 18)
 *
 * @param[in]  scores           locus scores (length @p n)
 * @param[in]  switchCosts      boundary penalties (length @p n - 1, may be @c NULL when @p n == 1)
 * @param[in]  n                Number of loci
 * @param[in]  selectionCosts   direct penalty on selecting a locus
 * @param[out] solutionVec      Output array of length @p n for the final binary solution
 * @param[out] bestValOut       Optional output for objective value (may be @c NULL)
 * @param[out] bestCountOut     Optional output for count of selected loci
 *                              in @p solutionVec (may be @c NULL)
 *
 * @retval CHAIN_DP_OK        Solved successfully
 * @retval CHAIN_DP_ERR_ARG   @p n == 0 or a required pointer is @c NULL
 * @retval CHAIN_DP_ERR_NOMEM Workspace allocation failed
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

    /* split backtracking workspace for states 0 and 1 */
    bt0Vec = backtrackBuf;
    bt1Vec = backtrackBuf + n;

    /* evaluate V_i(0) and V_i(1) forward along i = 1:n-1 */
    for (i = 1U; i < n; i++)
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

        /* prefer strictly higher value or smaller count on ties */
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
            bt1Vec[i] = 0U;
        }
        else
        {
            new1Val = stay1Val;
            new1Count = stay1Count;
            bt1Vec[i] = 1U;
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

    for (i = n - 1U; i > 0U; i--)
    {
        if (state == 0)
        {
            state = (int)bt0Vec[i];
        }
        else
        {
            state = (int)bt1Vec[i];
        }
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
