/**
 * @file _cOrderStats.h
 * @brief Plain C routines for order statistics, medians, quantiles, and moving medians
 */

#ifndef C_ORDER_STATS_H
#define C_ORDER_STATS_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#ifndef ORDER_STATS_API
#if defined(__GNUC__) || defined(__clang__)
#define ORDER_STATS_API __attribute__((visibility("hidden")))
#else
#define ORDER_STATS_API
#endif
#endif

/**
 * @brief Status codes returned by order-statistic routines
 */
typedef enum {
    ORDER_STATS_OK = 0,         /**< completed without error */
    ORDER_STATS_ERR_ARG = -1,   /**< bad argument or empty input */
    ORDER_STATS_ERR_NOMEM = -2  /**< workspace allocation failed */
} OrderStatsStatus;

/**
 * @brief Boundary modes for 1D moving-window medians
 */
typedef enum {
    MOVMED_PADVALUE = 0,    /**< repeat endpoint values outside [0, n - 1] */
    MOVMED_EDGE_EXTEND = 1  /**< extend first and last window medians to ends */
} MovMedianEndMode;

/**
 * @brief Shared dual-heap workspace for moving medians
 */
typedef struct MovMedianWork MovMedianWork;

/**
 * @brief Select the order statistic at @p targetRank in place
 *
 * Uses Floyd-Rivest selection on large slices, median-of-three or
 * Tukey ninther pivoting on medium slices, three-way partitioning for ties,
 * insertion sort on small slices, and median-of-five introselect
 * guaranteeing O(n) worst-case time in O(1) heap space
 * Any NaN entries are placed after all non-NaN entries in @p bufVec
 *
 * On output, with @c m denoting the number of non-NaN entries:
 * - bufVec[i] <= bufVec[targetRank] for 0 <= i < targetRank < m
 * - bufVec[j] >= bufVec[targetRank] for targetRank < j < m
 * - bufVec[k] is NaN for m <= k < n
 *
 * @param[in,out] bufVec      Input array of length @p n, permuted in place
 * @param[in]     n           Array length (must be >= 1)
 * @param[in]     targetRank  Zero-based rank to place (0 <= @p targetRank < @p n)
 *
 * @retval ORDER_STATS_OK       Element at @p targetRank placed
 * @retval ORDER_STATS_ERR_ARG  NULL address, @p n == 0, or @p targetRank >= @p n
 */
ORDER_STATS_API int selectNthInPlace(
    double *bufVec,
    size_t n,
    size_t targetRank);

/**
 * @brief Compute the median of a sorted vector
 *
 * @param[in] sortedVec  Sorted array of length @p n
 * @param[in] n          Array length
 *
 * @return Median value, NaN if endpoint is NaN, or 0.0 when @p n == 0 or @p sortedVec is NULL
 */
ORDER_STATS_API double medianFromSorted(
    const double *sortedVec,
    size_t n);

/**
 * @brief Compute the median of a vector in place
 *
 * @param[in,out] bufVec  Array of length @p n, permuted in place
 * @param[in]     n       Array length
 *
 * @return Median value, NaN if any entry is NaN, or 0.0 when @p n == 0 or @p bufVec is NULL
 */
ORDER_STATS_API double medianInPlace(
    double *bufVec,
    size_t n);

/**
 * @brief Compute the median over valid entries of a vector
 *
 * @param[in]  srcVec        Input array of length @p n
 * @param[in]  validMaskVec  Optional mask of length @p n (nonzero = valid, NULL = all valid)
 * @param[in]  n             Array length
 * @param[out] scratchVec    Caller work array of length at least @p n
 *
 * @return Median over valid entries, NaN if any valid entry is NaN, or 0.0 when none are valid
 */
ORDER_STATS_API double medianMasked(
    const double *srcVec,
    const uint8_t *validMaskVec,
    size_t n,
    double *scratchVec);

/**
 * @brief Compute an R-7 quantile from sorted data
 *
 * Evaluates index = prob * (n - 1), low = floor(index), delta = index - low,
 * and interpolates between sortedVec[low] and sortedVec[low + 1]
 *
 * @param[in] sortedVec  Sorted array of length @p n
 * @param[in] n          Array length
 * @param[in] prob       Probability in [0, 1]
 *
 * @return Quantile value, NaN if @p prob or data endpoint is NaN, or 0.0 when empty
 */
ORDER_STATS_API double quantileFromSorted(
    const double *sortedVec,
    size_t n,
    double prob);

/**
 * @brief Compute an R-7 quantile from a vector in place
 *
 * @param[in,out] bufVec  Array of length @p n, permuted in place
 * @param[in]     n       Array length
 * @param[in]     prob    Probability in [0, 1]
 *
 * @return Quantile value, NaN if @p prob or any entry is NaN, or 0.0 when empty
 */
ORDER_STATS_API double quantileInPlace(
    double *bufVec,
    size_t n,
    double prob);

/**
 * @brief Compute an R-7 percentile in [0, 100] in place
 *
 * @param[in,out] bufVec  Array of length @p n, permuted in place
 * @param[in]     n       Array length
 * @param[in]     pct     Percentile value in [0, 100]
 *
 * @return Percentile value, NaN if @p pct or any entry is NaN, or 0.0 when empty
 */
ORDER_STATS_API double percentileInPlace(
    double *bufVec,
    size_t n,
    double pct);

/**
 * @brief Compute multiple sorted R-7 quantiles in place via divide-and-conquer selection
 *
 * Uses recursive midpoint splitting over sorted probabilities
 * 0 <= probsVec[0] <= ... <= probsVec[numProbs - 1] <= 1 in O(n log(numProbs))
 * time and O(log(numProbs)) stack space with no heap allocation
 *
 * @param[in,out] bufVec    Array of length @p n, permuted in place
 * @param[in]     n         Array length
 * @param[in]     probsVec  Sorted probabilities of length @p numProbs in [0, 1]
 * @param[in]     numProbs  Number of requested quantiles
 * @param[out]    outVec    Output array of length @p numProbs
 *
 * @retval ORDER_STATS_OK       Quantiles written to @p outVec
 * @retval ORDER_STATS_ERR_ARG  NULL address, non-sorted probabilities, or value outside [0, 1]
 */
ORDER_STATS_API int quantilesSortedInPlace(
    double *bufVec,
    size_t n,
    const double *probsVec,
    size_t numProbs,
    double *outVec);

/**
 * @brief Compute multiple arbitrary-order R-7 quantiles in place
 *
 * Calls ::quantilesSortedInPlace directly with zero allocation when
 * @p probsVec is already nondecreasing, and otherwise sorts a small index
 * permutation before selection
 *
 * @param[in,out] bufVec    Array of length @p n, permuted in place
 * @param[in]     n         Array length
 * @param[in]     probsVec  Probabilities of length @p numProbs in [0, 1]
 * @param[in]     numProbs  Number of requested quantiles
 * @param[out]    outVec    Output array of length @p numProbs
 *
 * @retval ORDER_STATS_OK         Quantiles written to @p outVec
 * @retval ORDER_STATS_ERR_ARG    Bad argument or probability outside [0, 1]
 * @retval ORDER_STATS_ERR_NOMEM  Temporary permutation allocation failed
 */
ORDER_STATS_API int quantilesInPlace(
    double *bufVec,
    size_t n,
    const double *probsVec,
    size_t numProbs,
    double *outVec);

/**
 * @brief Allocate a shared moving-window median workspace
 *
 * @param[in] maxWindow  Maximum window width supported (must be >= 1)
 *
 * @return Allocated workspace, or NULL on bad size or allocation failure
 */
ORDER_STATS_API MovMedianWork *movMedianAlloc(size_t maxWindow);

/**
 * @brief Free a moving-window median workspace created by ::movMedianAlloc
 *
 * @param[in] work  Workspace address (NULL is ignored)
 */
ORDER_STATS_API void movMedianFree(MovMedianWork *work);

/**
 * @brief Compute a 1D moving-window median using an indexed double heap
 *
 * Maintains a lower max-heap and upper min-heap coupled to a ring array
 * (analogous to Hardle-Steiger and GSL moving-median accumulators), giving
 * O(n log w) time with O(1) tie skips and O(n) fast paths for window widths 1 and 3
 *
 * @param[in]     srcVec        Input array of length @p n (valid entries must not be NaN)
 * @param[in]     validMaskVec  Optional mask of length @p n (nonzero = valid, NULL = all valid)
 * @param[in]     n             Array length (must be >= 1)
 * @param[in]     windowBins    Odd window width (>= 1, and <= @p n for EDGE_EXTEND)
 * @param[in]     endMode       Boundary mode
 * @param[out]    outVec        Output array of length @p n that does not overlap @p srcVec
 * @param[in,out] work          Optional shared workspace from ::movMedianAlloc, or NULL
 *
 * @retval ORDER_STATS_OK         Series written to @p outVec
 * @retval ORDER_STATS_ERR_ARG    Bad arguments, NaN valid entry, even width, or workspace too small
 * @retval ORDER_STATS_ERR_NOMEM  Workspace allocation failed
 */
ORDER_STATS_API int movMedian1d(
    const double *srcVec,
    const uint8_t *validMaskVec,
    size_t n,
    size_t windowBins,
    MovMedianEndMode endMode,
    double *outVec,
    MovMedianWork *work);

/**
 * @brief Compute a masked moving-window median background for a 2D signal matrix
 *
 * Applies ::movMedian1d with @c MOVMED_EDGE_EXTEND to each row of
 * @p valuesMat while sharing a single allocated workspace across all rows
 *
 * @param[in]  valuesMat     Row-major input matrix of shape (@p m, @p n)
 * @param[in]  validMaskVec  Optional mask of length @p n (nonzero = valid, NULL = all valid)
 * @param[in]  m             Number of rows (must be >= 1)
 * @param[in]  n             Number of columns (must be >= 1)
 * @param[in]  windowBins    Odd window width (1 <= @p windowBins <= @p n)
 * @param[out] baselineMat   Row-major output matrix of shape (@p m, @p n) that does not overlap @p valuesMat
 *
 * @retval ORDER_STATS_OK         Background written to @p baselineMat
 * @retval ORDER_STATS_ERR_ARG    Bad dimensions, NaN valid entry, even width, or overlapping/NULL arrays
 * @retval ORDER_STATS_ERR_NOMEM  Workspace allocation failed
 */
ORDER_STATS_API int rollingMedianBaseline(
    const double *valuesMat,
    const uint8_t *validMaskVec,
    size_t m,
    size_t n,
    size_t windowBins,
    double *baselineMat);

#ifdef __cplusplus
}
#endif

#endif
