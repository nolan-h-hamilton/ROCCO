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

typedef enum {
    ORDER_STATS_OK = 0,
    ORDER_STATS_ERR_ARG = -1,
    ORDER_STATS_ERR_NOMEM = -2
} OrderStatsStatus;

typedef enum {
    MOVMED_PADVALUE = 0,
    MOVMED_EDGE_EXTEND = 1
} MovMedianEndMode;

typedef struct MovMedianWork MovMedianWork;

ORDER_STATS_API int selectNthInPlace(
    double *bufVec,
    size_t n,
    size_t targetRank);

ORDER_STATS_API double medianFromSorted(
    const double *sortedVec,
    size_t n);

ORDER_STATS_API double medianInPlace(
    double *bufVec,
    size_t n);

ORDER_STATS_API double medianMasked(
    const double *srcVec,
    const uint8_t *validMaskVec,
    size_t n,
    double *scratchVec);

ORDER_STATS_API double quantileFromSorted(
    const double *sortedVec,
    size_t n,
    double prob);

ORDER_STATS_API double quantileInPlace(
    double *bufVec,
    size_t n,
    double prob);

ORDER_STATS_API double percentileInPlace(
    double *bufVec,
    size_t n,
    double pct);

ORDER_STATS_API int quantilesSortedInPlace(
    double *bufVec,
    size_t n,
    const double *probsVec,
    size_t numProbs,
    double *outVec);

ORDER_STATS_API int quantilesInPlace(
    double *bufVec,
    size_t n,
    const double *probsVec,
    size_t numProbs,
    double *outVec);

ORDER_STATS_API MovMedianWork *movMedianAlloc(size_t maxWindow);

ORDER_STATS_API void movMedianFree(MovMedianWork *work);

ORDER_STATS_API int movMedian1d(
    const double *srcVec,
    const uint8_t *validMaskVec,
    size_t n,
    size_t windowBins,
    MovMedianEndMode endMode,
    double *outVec,
    MovMedianWork *work);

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
