#ifndef CHAIN_DP_H
#define CHAIN_DP_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    CHAIN_DP_OK = 0,
    CHAIN_DP_ERR_ARG = -1,
    CHAIN_DP_ERR_NOMEM = -2
} ChainDpStatus;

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
