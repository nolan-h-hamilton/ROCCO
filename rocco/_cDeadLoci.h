#ifndef C_DEAD_LOCI_H
#define C_DEAD_LOCI_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#ifndef DEAD_LOCI_API
#if defined(__GNUC__) || defined(__clang__)
#define DEAD_LOCI_API __attribute__((visibility("hidden")))
#else
#define DEAD_LOCI_API
#endif
#endif

#define DEAD_LOCI_MIN_VALID 256

typedef enum {
    DEAD_LOCI_OK = 0,
    DEAD_LOCI_ERR_ARG = -1,
    DEAD_LOCI_ERR_NOMEM = -2
} DeadLociStatus;

typedef struct DeadLociWork DeadLociWork;

DEAD_LOCI_API DeadLociWork *deadLociAlloc(
    const int64_t *validIdxVec,
    int64_t nValid,
    int mAct,
    int stepBP,
    int hasY);

DEAD_LOCI_API void deadLociFree(DeadLociWork *work);

DEAD_LOCI_API void deadLociPass1Row(
    DeadLociWork *work,
    const uint8_t *uYRow,
    const uint8_t *zZeroRow);

DEAD_LOCI_API int deadLociPreparePass2(DeadLociWork *work);

DEAD_LOCI_API void deadLociPass2Row(
    DeadLociWork *work,
    int repPos,
    const uint8_t *uYRow);

DEAD_LOCI_API int64_t deadLociFinalize(
    DeadLociWork *work,
    uint8_t *deadLocusOutVec);

DEAD_LOCI_API int64_t detectDeadLoci2d(
    const double *zMat,
    const double *baseMat,
    const int64_t *activeIdxVec,
    int mAct,
    int64_t nCols,
    const int64_t *validIdxVec,
    int64_t nValid,
    int stepBP,
    uint8_t *deadLocusOutVec);

DEAD_LOCI_API void dilateBoolMask(
    const uint8_t *srcMaskVec,
    uint8_t *dstMaskVec,
    int64_t n,
    int leftRadius,
    int rightRadius);

#ifdef __cplusplus
}
#endif

#endif
