/**
 * @file _chain_dp.h
 * @brief Plain C interface for the penalized binary chain dynamic program
 */

#ifndef CHAIN_DP_H
#define CHAIN_DP_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Status codes returned by ::solvePenalizedChain
 */
typedef enum {
    CHAIN_DP_OK = 0,          /**< solved successfully */
    CHAIN_DP_ERR_ARG = -1,    /**< bad argument or empty input */
    CHAIN_DP_ERR_NOMEM = -2   /**< workspace allocation failed */
} ChainDpStatus;

/**
 * @brief Solve the penalized binary chain problem for one chromosome
 *
 * Converts per-locus scores and boundary transition costs
 * into an exact binary indicator vector by solving
 *
 * @code
 * max_{z in {0, 1}^n}
 *   sum_{i = 0}^{n - 1} (scoresVec[i] - selectionPenalty) * z[i]
 *   - sum_{i = 1}^{n - 1} switchCostsVec[i - 1] * |z[i] - z[i - 1]|
 * @endcode
 *
 * Objective ties resolve toward fewer selected loci
 * (`sum_{i = 0}^{n - 1} z[i]`), and remaining ties favor staying in the
 * current state
 *
 * @param[in]  scoresVec        Per-locus scores of length @p n
 * @param[in]  switchCostsVec   Boundary transition penalties of
 *                              length @p n - 1 (may be @c NULL when @p n == 1)
 * @param[in]  n                Number of loci (must be >= 1)
 * @param[in]  selectionPenalty Selection penalty subtracted from
 *                              each active locus score
 * @param[out] solutionVec      Output array of length @p n
 *                              receiving the optimal binary calls in `{0, 1}`
 * @param[out] bestValOut       Optional output for the optimal
 *                              objective value (may be @c NULL)
 * @param[out] bestCountOut     Optional output for the count of selected loci
 *                              in @p solutionVec (may be @c NULL)
 *
 * @retval CHAIN_DP_OK        Optimal binary sequence written to @p solutionVec
 * @retval CHAIN_DP_ERR_ARG   @p n == 0 or a required address is @c NULL
 * @retval CHAIN_DP_ERR_NOMEM Temporary workspace allocation failed
 */
int solvePenalizedChain(
    const double *scoresVec,
    const double *switchCostsVec,
    size_t n,
    double selectionPenalty,
    uint8_t *solutionVec,
    double *bestValOut,
    int64_t *bestCountOut);

#ifdef __cplusplus
}
#endif

#endif
