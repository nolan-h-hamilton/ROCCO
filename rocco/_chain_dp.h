/**
 * @file _chain_dp.h
 * @brief Plain C interface for the penalized binary chain dynamic program.
 */

#ifndef ROCCO_CHAIN_DP_H
#define ROCCO_CHAIN_DP_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Status codes returned by ::solvePenalizedChain.
 */
typedef enum {
    CHAIN_DP_OK = 0,          /**< solved successfully */
    CHAIN_DP_ERR_ARG = -1,    /**< invalid argument or empty input */
    CHAIN_DP_ERR_NOMEM = -2   /**< backpointer buffer allocation failed */
} ChainDpStatus;

/**
 * @brief Solve the penalized binary chain problem for one chromosome.
 *
 * Used by ROCCO's chromosome-level peak calling step to convert per-locus
 * enrichment scores and adjacent boundary transition costs into an exact
 * binary peak indicator vector. Solves
 *
 * @code
 * max_{z in {0, 1}^n}
 *   sum_{i = 0}^{n - 1} (scoresVec[i] - selectionPenalty) * z[i]
 *   - sum_{i = 1}^{n - 1} switchCostsVec[i - 1] * |z[i] - z[i - 1]|
 * @endcode
 *
 * Exact objective ties are broken toward fewer selected loci
 * (`sum_{i = 0}^{n - 1} z[i]`), and remaining ties favor staying in the
 * current state.
 *
 * @param[in]  scoresVec        Per-locus enrichment scores of length @p n.
 * @param[in]  switchCostsVec   Adjacent boundary transition penalties of
 *                              length @p n - 1 (may be @c NULL when @p n == 1).
 * @param[in]  n                Number of genomic loci (must be >= 1).
 * @param[in]  selectionPenalty Per-locus selection penalty subtracted from
 *                              each active locus score.
 * @param[out] solutionVec      Caller-allocated output array of length @p n
 *                              receiving the optimal binary calls in `{0, 1}`.
 * @param[out] bestValOut       Optional output for the optimal penalized
 *                              objective value (may be @c NULL).
 * @param[out] bestCountOut     Optional output for the count of selected loci
 *                              in @p solutionVec (may be @c NULL).
 *
 * @retval CHAIN_DP_OK        Optimal binary sequence written to @p solutionVec.
 * @retval CHAIN_DP_ERR_ARG   @p n == 0 or a required pointer is @c NULL.
 * @retval CHAIN_DP_ERR_NOMEM Temporary backpointer allocation failed.
 */
int solvePenalizedChain(
    const double *scoresVec,
    const double *switchCostsVec,
    size_t n,
    double selectionPenalty,
    uint8_t *solutionVec,
    double *bestValOut,
    int64_t *bestCountOut);

/**
 * @brief Compute a masked sliding-window median baseline for a 2D signal matrix.
 *
 * @param[in]  valuesMat     Row-major input matrix of shape (@p m, @p n).
 * @param[in]  validMaskVec  Optional mask of length @p n (nonzero = valid,
 *                           0 = excluded, @c NULL = all loci valid).
 * @param[in]  m             Number of rows / replicates (must be >= 1).
 * @param[in]  n             Number of columns / loci (must be >= 1).
 * @param[in]  windowBins    Odd window width in bins (1 <= @p windowBins <= @p n).
 * @param[out] baselineMat   Caller-allocated row-major output matrix of shape
 *                           (@p m, @p n); must not alias @p valuesMat.
 *
 * @retval CHAIN_DP_OK        Baseline written to @p baselineMat.
 * @retval CHAIN_DP_ERR_ARG   Invalid dimensions, parity, or aliased/NULL pointers.
 * @retval CHAIN_DP_ERR_NOMEM Working buffer allocation failed.
 */
int rollingMedianBaseline(
    const double *valuesMat,
    const uint8_t *validMaskVec,
    size_t m,
    size_t n,
    size_t windowBins,
    double *baselineMat);

#ifdef __cplusplus
}
#endif

#endif /* ROCCO_CHAIN_DP_H */
