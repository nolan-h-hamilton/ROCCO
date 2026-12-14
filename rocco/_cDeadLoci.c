#include "_cDeadLoci.h"
#include "_cOrderStats.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#define DL_ZERO_TOL 1.0e-8   /**< zero signal tolerance */
#define DL_ALPHA 1.0e-3      /**< target expected false run count for L_indep */
#define DL_EPS_TAIL 0.005    /**< upper bound on expected tail bin fraction for L_blk */
#define DL_POT_QUANTILE 0.90 /**< peaks-over-threshold quantile per block */
#define DL_POT_MIN_EXC 8     /**< minimum excess runs for upper-tail geometric fit */
#define DL_CAP_MULT 4        /**< upper bounds multiplier on L_indep */
#define DL_MIN_KEEP 128      /**< minimum remaining loci required to keep output */
#define DL_NUM_BLOCKS 8      /**< number of blocks partitioning valid loci */
#define DL_BISECT_ITERS 45   /**< bisection steps in @c fitTruncGeomQ */

struct DeadLociWork {
    int64_t nValid;
    int mAct;
    int stepBP;
    int hasY;
    int needPass2;
    int64_t blkEdges[DL_NUM_BLOCKS + 1];

    int32_t *kYVec;
    uint8_t *allZVec;
    uint8_t *adjVec;
    double *cAVec;
    double *sAVec;
};

static inline double boundUnit(double x, double low, double high) {
    if (x < low) {
        return low;
    }
    if (x > high) {
        return high;
    }
    return x;
}

static int cmpInt64Asc(const void *a, const void *b) {
    int64_t va = *(const int64_t *)a;
    int64_t vb = *(const int64_t *)b;
    return (va > vb) - (va < vb);
}

static double fitTruncGeomQ(double sMean, int64_t mTrunc) {
    double maxMean, lowQ, highQ, midQ, qPow, denom, val;
    int it;

    if (mTrunc <= 1 || sMean <= 1.0 + 1.0e-12) {
        return 0.0;
    }
    maxMean = 0.5 * (double)(mTrunc + 1);
    if (sMean >= maxMean - 1.0e-12) {
        return 0.999999;
    }
    lowQ = 0.0;
    highQ = 1.0 - 1.0e-9;
    for (it = 0; it < DL_BISECT_ITERS; it++) {
        midQ = 0.5 * (lowQ + highQ);
        qPow = pow(midQ, (double)mTrunc);
        denom = 1.0 - qPow;
        if (denom < 1.0e-15) {
            denom = 1.0e-15;
        }
        val = (1.0 / (1.0 - midQ)) - ((double)mTrunc * qPow) / denom;
        if (val < sMean) {
            lowQ = midQ;
        } else {
            highQ = midQ;
        }
    }
    return 0.5 * (lowQ + highQ);
}

static double wilsonUcb(double sEff, double cEff, double zSq, double zVal) {
    double pHat = sEff / cEff;
    double rad = sEff * (1.0 - pHat) + 0.25 * zSq;
    if (rad < 0.0) {
        rad = 0.0;
    }
    return (sEff + 0.5 * zSq + zVal * sqrt(rad)) / (cEff + zSq);
}

static double blockPotRunBound(
    int64_t *runsVec,
    int64_t nRuns,
    int64_t blockBins,
    int64_t nV,
    int64_t cCap) {
    int64_t i, totBins = 0, u, excStart, nExc, excBins = 0, mExc;
    int64_t lowL, highL, midL, cumBins;
    double qPos, frac, qVal, excSum = 0.0, sMean, qPot, qEff;
    double denom, r0, qOver, tailVal, epsBins;

    if (blockBins <= 0 || nRuns <= 0 || cCap < 2) {
        return 1.0;
    }
    for (i = 0; i < nRuns; i++) {
        totBins += runsVec[i];
    }
    epsBins = DL_EPS_TAIL * (double)blockBins;
    if ((double)totBins <= epsBins) {
        return 1.0;
    }

    qsort(runsVec, (size_t)nRuns, sizeof(int64_t), cmpInt64Asc);

    /* compute quantile threshold for peaks-over-threshold excess fit */
    qPos = DL_POT_QUANTILE * (double)(nRuns - 1);
    i = (int64_t)floor(qPos);
    frac = qPos - (double)i;
    if (i >= nRuns - 1) {
        qVal = (double)runsVec[nRuns - 1];
    } else {
        qVal = (double)runsVec[i] + frac * (double)(runsVec[i + 1] - runsVec[i]);
    }
    u = (int64_t)floor(qVal);
    if (u < 0) {
        u = 0;
    }
    if (u >= cCap - 1) {
        u = cCap - 2;
    }

    excStart = 0;
    while (excStart < nRuns && runsVec[excStart] <= u) {
        excStart += 1;
    }
    nExc = nRuns - excStart;
    if (nExc < DL_POT_MIN_EXC) {
        u = 0;
        excStart = 0;
        nExc = nRuns;
    }
    mExc = cCap - u;
    if (mExc < 2 || nExc <= 0) {
        return 1.0;
    }

    for (i = excStart; i < nRuns; i++) {
        excBins += runsVec[i];
        excSum += (double)(runsVec[i] - u);
    }

    /* find exact empirical bound when excess bins lie within eps */
    if ((double)excBins <= epsBins) {
        cumBins = 0;
        for (i = nRuns - 1; i >= 0; i--) {
            cumBins += runsVec[i];
            if ((double)cumBins > epsBins) {
                return (double)(runsVec[i] + 1);
            }
        }
        return 1.0;
    }

    /* fit right-truncated geometric on (u, cCap] with 2-SE upper bound */
    sMean = excSum / (double)nExc;
    qPot = fitTruncGeomQ(sMean, mExc);
    qEff = boundUnit(qPot + 2.0 * (1.0 - qPot) / sqrt((double)nExc), 0.0, 1.0 - 1.0e-6);
    if (qEff <= 1.0e-9) {
        return (double)(u + 1);
    }

    denom = 1.0 - pow(qEff, (double)mExc);
    if (denom < 1.0e-6) {
        denom = 1.0e-6;
    }
    r0 = (double)nExc / ((double)blockBins * denom);
    qOver = qEff / (1.0 - qEff);

    /* solve smallest L >= u + 1 with expected tail bin fraction <= eps */
    lowL = u + 1;
    highL = nV + 1;
    while (lowL < highL) {
        midL = lowL + ((highL - lowL) >> 1);
        tailVal = r0 * pow(qEff, (double)(midL - (u + 1))) * ((double)midL + qOver);
        if (tailVal <= DL_EPS_TAIL) {
            highL = midL;
        } else {
            lowL = midL + 1;
        }
    }
    return (double)lowL;
}

DEAD_LOCI_API DeadLociWork *deadLociAlloc(
    const int64_t *validIdxVec,
    int64_t nValid,
    int mAct,
    int stepBP,
    int hasY) {
    DeadLociWork *work;
    int64_t t;
    int b;

    if (nValid <= 0 || mAct < 1 || stepBP < 1) {
        return NULL;
    }
    work = (DeadLociWork *)calloc(1, sizeof(DeadLociWork));
    if (work == NULL) {
        return NULL;
    }
    work->nValid = nValid;
    work->mAct = mAct;
    work->stepBP = stepBP;
    work->hasY = (hasY != 0);

    work->kYVec = (int32_t *)calloc((size_t)nValid, sizeof(int32_t));
    work->allZVec = (uint8_t *)malloc((size_t)nValid * sizeof(uint8_t));
    work->adjVec = (uint8_t *)calloc((size_t)nValid, sizeof(uint8_t));
    work->cAVec = (double *)calloc((size_t)mAct, sizeof(double));
    work->sAVec = (double *)calloc((size_t)mAct, sizeof(double));
    if (work->kYVec == NULL || work->allZVec == NULL || work->adjVec == NULL ||
        work->cAVec == NULL || work->sAVec == NULL) {
        deadLociFree(work);
        return NULL;
    }

    memset(work->allZVec, 1, (size_t)nValid);
    if (validIdxVec != NULL) {
        for (t = 1; t < nValid; t++) {
            work->adjVec[t] = (uint8_t)((validIdxVec[t] - validIdxVec[t - 1]) == 1);
        }
    } else {
        for (t = 1; t < nValid; t++) {
            work->adjVec[t] = 1;
        }
    }
    for (b = 0; b <= DL_NUM_BLOCKS; b++) {
        work->blkEdges[b] = ((int64_t)b * nValid) / DL_NUM_BLOCKS;
    }
    return work;
}

DEAD_LOCI_API void deadLociFree(DeadLociWork *work) {
    if (work == NULL) {
        return;
    }
    free(work->kYVec);
    free(work->allZVec);
    free(work->adjVec);
    free(work->cAVec);
    free(work->sAVec);
    free(work);
}

DEAD_LOCI_API void deadLociPass1Row(
    DeadLociWork *work,
    const uint8_t *uYRow,
    const uint8_t *zZeroRow) {
    int64_t t, nV;
    int32_t *kY;
    uint8_t *allZ;

    if (work == NULL || uYRow == NULL) {
        return;
    }
    nV = work->nValid;
    kY = work->kYVec;
    allZ = work->allZVec;
    if (work->hasY && zZeroRow != NULL) {
        for (t = 0; t < nV; t++) {
            kY[t] += (int32_t)(uYRow[t] != 0);
            allZ[t] = (uint8_t)(allZ[t] & (uint8_t)(zZeroRow[t] != 0));
        }
    } else {
        for (t = 0; t < nV; t++) {
            uint8_t zBit = (uint8_t)(uYRow[t] != 0);
            kY[t] += (int32_t)zBit;
            allZ[t] = (uint8_t)(allZ[t] & zBit);
        }
    }
}

DEAD_LOCI_API int deadLociPreparePass2(DeadLociWork *work) {
    int64_t t, nV, nAllY = 0, nPart = 0;
    int mAct;
    const int32_t *kY;

    if (work == NULL) {
        return DEAD_LOCI_ERR_ARG;
    }
    nV = work->nValid;
    mAct = work->mAct;
    if (mAct < 2 || nV < DEAD_LOCI_MIN_VALID) {
        work->needPass2 = 0;
        return 0;
    }

    kY = work->kYVec;
    for (t = 0; t < nV; t++) {
        int32_t k = kY[t];
        if (k == mAct) {
            nAllY += 1;
        } else if (k > 0) {
            nPart += 1;
        }
    }
    if (nAllY == 0 || nAllY == nV || nPart == 0) {
        work->needPass2 = 0;
        return 0;
    }
    work->needPass2 = 1;
    return 1;
}

DEAD_LOCI_API void deadLociPass2Row(
    DeadLociWork *work,
    int repPos,
    const uint8_t *uYRow) {
    int64_t t, nV;
    int mAct;
    double cA = 0.0, sA = 0.0;
    const int32_t *kY;
    const uint8_t *adj;

    if (work == NULL || !work->needPass2 || uYRow == NULL ||
        repPos < 0 || repPos >= work->mAct) {
        return;
    }
    nV = work->nValid;
    mAct = work->mAct;
    kY = work->kYVec;
    adj = work->adjVec;

    /* sum causal Markov transitions at partially-zero loci */
    for (t = 0; t < nV - 1; t++) {
        if (adj[t + 1] != 0 && kY[t] > 0 && kY[t] < mAct && uYRow[t] != 0) {
            cA += 1.0;
            if (uYRow[t + 1] != 0) {
                sA += 1.0;
            }
        }
    }
    work->cAVec[repPos] = cA;
    work->sAVec[repPos] = sA;
}

DEAD_LOCI_API int64_t deadLociFinalize(
    DeadLociWork *work,
    uint8_t *deadLocusOutVec) {
    int64_t nV, t, sIdx, eIdx, runLen, lIndep, lBlk, baseMinBins, narrowMinBins;
    int64_t minRunZ, minRunY, cCap, nDeadLoci = 0;
    int64_t blkCounts[DL_NUM_BLOCKS], blkOffsets[DL_NUM_BLOCKS], blkCursor[DL_NUM_BLOCKS];
    int64_t totCapRuns = 0;
    int64_t *runBufVec = NULL;
    int a, b, mAct;
    double zVal, zSq, qUcb, logQ = 0.0, qIndep, numVal, ratio;
    double lBlks[DL_NUM_BLOCKS];
    const int32_t *kY;
    const uint8_t *allZ;
    const uint8_t *adj;

    if (work == NULL || deadLocusOutVec == NULL) {
        return 0;
    }
    nV = work->nValid;
    memset(deadLocusOutVec, 0, (size_t)nV);
    if (!work->needPass2) {
        return 0;
    }

    mAct = work->mAct;
    kY = work->kYVec;
    allZ = work->allZVec;
    adj = work->adjVec;

    /* compute causal independent Markov bound L_indep with Jeffreys prior */
    zVal = 2.0 / sqrt((double)mAct);
    zSq = zVal * zVal;
    for (a = 0; a < mAct; a++) {
        qUcb = wilsonUcb(work->sAVec[a] + 0.5, work->cAVec[a] + 1.0, zSq, zVal);
        logQ += log(boundUnit(qUcb, 1.0e-9, 1.0 - 1.0e-9));
    }
    qIndep = exp(logQ);
    if (-logQ < 1.0e-12) {
        lIndep = nV + 1;
    } else {
        numVal = (double)nV * (1.0 - qIndep);
        if (numVal < 1.0) {
            numVal = 1.0;
        }
        ratio = log(numVal / DL_ALPHA) / (-logQ);
        if (ratio >= (double)nV) {
            lIndep = nV + 1;
        } else {
            lIndep = 1 + (int64_t)ceil(ratio);
        }
    }

    /* set physical minimum run floors and upper bound cCap */
    baseMinBins = (500 + work->stepBP - 1) / work->stepBP;
    if (baseMinBins < 5) {
        baseMinBins = 5;
    }
    narrowMinBins = (5000 + work->stepBP - 1) / work->stepBP;
    if (narrowMinBins < baseMinBins) {
        narrowMinBins = baseMinBins;
    }
    if (lIndep > nV / DL_CAP_MULT) {
        cCap = nV;
    } else {
        cCap = DL_CAP_MULT * lIndep;
    }
    if (cCap < narrowMinBins - 1) {
        cCap = narrowMinBins - 1;
    }

    /* count allZ runs within [1, cCap] per block */
    for (b = 0; b < DL_NUM_BLOCKS; b++) {
        blkCounts[b] = 0;
    }
    t = 0;
    while (t < nV) {
        if (allZ[t] == 0) {
            t += 1;
            continue;
        }
        sIdx = t;
        t += 1;
        while (t < nV && allZ[t] != 0 && adj[t] != 0) {
            t += 1;
        }
        eIdx = t;
        runLen = eIdx - sIdx;
        if (runLen <= cCap) {
            b = (int)((((sIdx + eIdx) / 2) * DL_NUM_BLOCKS) / nV);
            if (b >= DL_NUM_BLOCKS) {
                b = DL_NUM_BLOCKS - 1;
            }
            blkCounts[b] += 1;
            totCapRuns += 1;
        }
    }

    /* collect runs per block and compute median block tail bound L_blk */
    if (totCapRuns == 0) {
        lBlk = 1;
    } else {
        runBufVec = (int64_t *)malloc((size_t)totCapRuns * sizeof(int64_t));
        if (runBufVec == NULL) {
            return 0;
        }
        int64_t off = 0;
        for (b = 0; b < DL_NUM_BLOCKS; b++) {
            blkOffsets[b] = off;
            blkCursor[b] = off;
            off += blkCounts[b];
        }
        t = 0;
        while (t < nV) {
            if (allZ[t] == 0) {
                t += 1;
                continue;
            }
            sIdx = t;
            t += 1;
            while (t < nV && allZ[t] != 0 && adj[t] != 0) {
                t += 1;
            }
            eIdx = t;
            runLen = eIdx - sIdx;
            if (runLen <= cCap) {
                b = (int)((((sIdx + eIdx) / 2) * DL_NUM_BLOCKS) / nV);
                if (b >= DL_NUM_BLOCKS) {
                    b = DL_NUM_BLOCKS - 1;
                }
                runBufVec[blkCursor[b]++] = runLen;
            }
        }
        for (b = 0; b < DL_NUM_BLOCKS; b++) {
            int64_t bLen = work->blkEdges[b + 1] - work->blkEdges[b];
            lBlks[b] = blockPotRunBound(
                runBufVec + blkOffsets[b], blkCounts[b], bLen, nV, cCap);
        }
        free(runBufVec);
        lBlk = (int64_t)ceil(medianInPlace(lBlks, DL_NUM_BLOCKS));
    }

    /* flag maximal adjacent allZ and allY dead-locus runs */
    minRunZ = baseMinBins;
    if (lIndep > minRunZ) {
        minRunZ = lIndep;
    }
    if (lBlk > minRunZ) {
        minRunZ = lBlk;
    }
    minRunY = narrowMinBins;
    if (lIndep > minRunY) {
        minRunY = lIndep;
    }
    if (lBlk > minRunY) {
        minRunY = lBlk;
    }

    t = 0;
    while (t < nV) {
        if (allZ[t] == 0) {
            t += 1;
            continue;
        }
        sIdx = t;
        t += 1;
        while (t < nV && allZ[t] != 0 && adj[t] != 0) {
            t += 1;
        }
        if ((t - sIdx) >= minRunZ) {
            memset(deadLocusOutVec + sIdx, 1, (size_t)(t - sIdx));
        }
    }
    if (work->hasY) {
        t = 0;
        while (t < nV) {
            if (kY[t] != mAct) {
                t += 1;
                continue;
            }
            sIdx = t;
            t += 1;
            while (t < nV && kY[t] == mAct && adj[t] != 0) {
                t += 1;
            }
            if ((t - sIdx) >= minRunY) {
                memset(deadLocusOutVec + sIdx, 1, (size_t)(t - sIdx));
            }
        }
    }

    for (t = 0; t < nV; t++) {
        nDeadLoci += (int64_t)(deadLocusOutVec[t] != 0);
    }
    if ((nV - nDeadLoci) < DL_MIN_KEEP) {
        memset(deadLocusOutVec, 0, (size_t)nV);
        return 0;
    }
    return nDeadLoci;
}

DEAD_LOCI_API int64_t detectDeadLoci2d(
    const double *zMat,
    const double *baseMat,
    const int64_t *activeIdxVec,
    int mAct,
    int64_t nCols,
    const int64_t *validIdxVec,
    int64_t nValid,
    int stepBP,
    uint8_t *deadLocusOutVec) {
    DeadLociWork *work = NULL;
    uint8_t *uYRow = NULL;
    uint8_t *auxRow = NULL;
    int a, hasY, prepStatus;
    int64_t t, colIdx, nDeadLoci = 0;
    const double *zRowPtr;
    const double *baseRowPtr;
    double zVal, yVal;

    if (deadLocusOutVec == NULL || nValid <= 0) {
        return 0;
    }
    memset(deadLocusOutVec, 0, (size_t)nValid);
    if (zMat == NULL || activeIdxVec == NULL || validIdxVec == NULL ||
        mAct < 2 || nValid < DEAD_LOCI_MIN_VALID || stepBP < 1) {
        return 0;
    }

    hasY = (baseMat != NULL);
    work = deadLociAlloc(validIdxVec, nValid, mAct, stepBP, hasY);
    uYRow = (uint8_t *)malloc((size_t)nValid * sizeof(uint8_t));
    auxRow = (uint8_t *)malloc((size_t)nValid * sizeof(uint8_t));
    if (work == NULL || uYRow == NULL || auxRow == NULL) {
        free(uYRow);
        free(auxRow);
        deadLociFree(work);
        return DEAD_LOCI_ERR_NOMEM;
    }

    for (a = 0; a < mAct; a++) {
        zRowPtr = zMat + activeIdxVec[a] * nCols;
        if (hasY) {
            baseRowPtr = baseMat + activeIdxVec[a] * nCols;
            for (t = 0; t < nValid; t++) {
                colIdx = validIdxVec[t];
                zVal = zRowPtr[colIdx];
                yVal = zVal + baseRowPtr[colIdx];
                uYRow[t] = (uint8_t)(fabs(yVal) <= DL_ZERO_TOL);
                auxRow[t] = (uint8_t)(fabs(zVal) <= DL_ZERO_TOL);
            }
            deadLociPass1Row(work, uYRow, auxRow);
        } else {
            for (t = 0; t < nValid; t++) {
                zVal = zRowPtr[validIdxVec[t]];
                uYRow[t] = (uint8_t)(fabs(zVal) <= DL_ZERO_TOL);
            }
            deadLociPass1Row(work, uYRow, NULL);
        }
    }

    prepStatus = deadLociPreparePass2(work);
    if (prepStatus < 0) {
        free(uYRow);
        free(auxRow);
        deadLociFree(work);
        return prepStatus;
    }
    if (prepStatus > 0) {
        for (a = 0; a < mAct; a++) {
            zRowPtr = zMat + activeIdxVec[a] * nCols;
            if (hasY) {
                baseRowPtr = baseMat + activeIdxVec[a] * nCols;
                for (t = 0; t < nValid; t++) {
                    colIdx = validIdxVec[t];
                    yVal = zRowPtr[colIdx] + baseRowPtr[colIdx];
                    uYRow[t] = (uint8_t)(fabs(yVal) <= DL_ZERO_TOL);
                }
            } else {
                for (t = 0; t < nValid; t++) {
                    uYRow[t] = (uint8_t)(fabs(zRowPtr[validIdxVec[t]]) <= DL_ZERO_TOL);
                }
            }
            deadLociPass2Row(work, a, uYRow);
        }
        nDeadLoci = deadLociFinalize(work, deadLocusOutVec);
    }

    free(uYRow);
    free(auxRow);
    deadLociFree(work);
    return nDeadLoci;
}

DEAD_LOCI_API void dilateBoolMask(
    const uint8_t *srcMaskVec,
    uint8_t *dstMaskVec,
    int64_t n,
    int leftRadius,
    int rightRadius) {
    int64_t i, winStart, winEnd, runningSum = 0;
    int64_t nextEnd, prevStart;

    if (srcMaskVec == NULL || dstMaskVec == NULL || n <= 0) {
        return;
    }
    if (leftRadius < 0) {
        leftRadius = 0;
    }
    if (rightRadius < 0) {
        rightRadius = 0;
    }
    if (leftRadius == 0 && rightRadius == 0) {
        if (srcMaskVec != dstMaskVec) {
            memcpy(dstMaskVec, srcMaskVec, (size_t)n);
        }
        return;
    }

    winStart = 0;
    winEnd = (int64_t)rightRadius;
    if (winEnd >= n) {
        winEnd = n - 1;
    }
    for (i = winStart; i <= winEnd; i++) {
        runningSum += (int64_t)(srcMaskVec[i] != 0);
    }
    for (i = 0; i < n; i++) {
        dstMaskVec[i] = (uint8_t)(runningSum > 0);
        nextEnd = i + 1 + (int64_t)rightRadius;
        if (nextEnd < n) {
            runningSum += (int64_t)(srcMaskVec[nextEnd] != 0);
        }
        prevStart = i - (int64_t)leftRadius;
        if (prevStart >= 0) {
            runningSum -= (int64_t)(srcMaskVec[prevStart] != 0);
        }
    }
}
