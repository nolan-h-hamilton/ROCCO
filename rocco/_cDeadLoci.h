/**
 * @file _cDeadLoci.h
 * @brief Plain C routines for causal multi-replicate dead-locus detection
 */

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

/**
 * @brief Status codes returned by dead-locus routines
 */
typedef enum {
    DEAD_LOCI_OK = 0,         /**< completed without error */
    DEAD_LOCI_ERR_ARG = -1,   /**< bad argument */
    DEAD_LOCI_ERR_NOMEM = -2  /**< workspace allocation failed */
} DeadLociStatus;

/**
 * @brief Workspace for two-pass row-wise dead-locus detection
 */
typedef struct DeadLociWork DeadLociWork;

/**
 * @brief Allocate and initialize a dead-locus detection workspace
 *
 * @param[in] validIdxVec  Sorted valid genomic indices of length @p nValid
 * @param[in] nValid       Number of valid loci
 * @param[in] mAct         Number of active replicates
 * @param[in] stepBP       Genomic bin width in base pairs
 * @param[in] hasY         Nonzero when uncentered signal @c y is supplied
 *
 * @return Allocated workspace, or NULL on allocation failure
 */
DEAD_LOCI_API DeadLociWork *deadLociAlloc(
    const int64_t *validIdxVec,
    int64_t nValid,
    int mAct,
    int stepBP,
    int hasY);

/**
 * @brief Free a dead-locus workspace
 */
DEAD_LOCI_API void deadLociFree(DeadLociWork *work);

/**
 * @brief Sum pass-1 zero indicators for one active replicate
 *
 * @param[in,out] work      Initialized workspace
 * @param[in]     uYRow     Uncentered zero mask (0 or 1) of length @c nValid
 * @param[in]     zZeroRow  Centered zero mask (0 or 1) of length @c nValid, or NULL when @c hasY == 0
 */
DEAD_LOCI_API void deadLociPass1Row(
    DeadLociWork *work,
    const uint8_t *uYRow,
    const uint8_t *zZeroRow);

/**
 * @brief Prepare pass-2 statistics and check whether pass 2 is required
 *
 * @param[in,out] work  Workspace after all @c mAct pass-1 rows
 *
 * @retval 1  Pass 2 is required
 * @retval 0  Early exit with all-zero dead-locus mask
 * @retval DEAD_LOCI_ERR_NOMEM  Allocation failed for pass-2 work arrays
 */
DEAD_LOCI_API int deadLociPreparePass2(DeadLociWork *work);

/**
 * @brief Sum pass-2 transition counts for replicate @p repPos
 *
 * @param[in,out] work     Prepared workspace
 * @param[in]     repPos   Active replicate index in @c [0, mAct - 1]
 * @param[in]     uYRow    Uncentered zero mask (0 or 1) of length @c nValid
 * @param[in]     zNegRow  Indicator for @c z < -1e-8 (0 or 1) of length @c nValid
 */
DEAD_LOCI_API void deadLociPass2Row(
    DeadLociWork *work,
    int repPos,
    const uint8_t *uYRow,
    const uint8_t *zNegRow);

/**
 * @brief Compute causal independent and geometric run bounds and write @p deadLocusOutVec
 *
 * @param[in,out] work             Workspace after pass 2 (or early exit)
 * @param[out]    deadLocusOutVec  Output mask (0 or 1) of length @c nValid
 *
 * @return Number of flagged dead loci, or 0 when fewer than 128 non-dead loci remain
 */
DEAD_LOCI_API int64_t deadLociFinalize(
    DeadLociWork *work,
    uint8_t *deadLocusOutVec);

/**
 * @brief Detect dead loci on a 2D centered matrix with optional baseline matrix
 *
 * @param[in]  zMat             Row-major centered matrix (@c m x @p nCols)
 * @param[in]  baseMat          Optional row-major baseline matrix (@c m x @p nCols), or NULL
 * @param[in]  activeIdxVec     Active replicate row indices of length @p mAct
 * @param[in]  mAct             Number of active replicates
 * @param[in]  nCols            Number of columns in @p zMat
 * @param[in]  validIdxVec      Sorted valid column indices of length @p nValid
 * @param[in]  nValid           Number of valid loci
 * @param[in]  stepBP           Genomic bin width in base pairs
 * @param[out] deadLocusOutVec  Output mask (0 or 1) of length @p nValid
 *
 * @return Number of flagged dead loci, or negative status code on allocation failure
 */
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

/**
 * @brief Dilate a binary mask by boxcar window radii @p leftRadius and @p rightRadius
 *
 * Flags index @c i whenever any @c j in @c [i - leftRadius, i + rightRadius] is nonzero
 *
 * @param[in]  srcMaskVec   Input mask (0 or 1) of length @p n
 * @param[out] dstMaskVec   Output dilated mask (0 or 1) of length @p n
 * @param[in]  n            Mask length
 * @param[in]  leftRadius   Left window radius (>= 0)
 * @param[in]  rightRadius  Right window radius (>= 0)
 */
DEAD_LOCI_API void dilateBoolMask(
    const uint8_t *srcMaskVec,
    uint8_t *dstMaskVec,
    int64_t n,
    int leftRadius,
    int rightRadius);

#ifdef __cplusplus
}
#endif

#endif /* C_DEAD_LOCI_H */
