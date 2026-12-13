/**
 * @file _cDeadLoci.c
 * @brief Plain C implementation of causal multi-replicate dead-locus detection
 */

#include "_cDeadLoci.h"
#include "_cOrderStats.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#define DL_ZERO_TOL 1.0e-8    /**< tolerance for zero signal and negative centered values */
#define DL_ALPHA 1.0e-3       /**< target expected false-positive run count for L_indep */
#define DL_EPS_TAIL 0.005     /**< upper bound on expected tail bin fraction for L_blk */
#define DL_Q_CAP 0.98         /**< maximum fitted geometric parameter q in L_blk */
#define DL_MIN_VALID 256      /**< minimum valid loci required for dead-locus detection */
#define DL_MIN_KEEP 128       /**< minimum non-dead loci required to retain output */
#define DL_NUM_BLOCKS 8       /**< number of spatial blocks partitioning valid loci */
#define DL_POOL_B_SHIFT 3     /**< bin offset after a pool B segment for transition counts */
#define DL_POOL_B_MAX_EXC 16  /**< maximum length in bins of a pool B nonzero segment */
#define DL_BISECT_ITERS 45    /**< bisection iterations in @c fitTruncGeomQ */

struct DeadLociWork {
    int64_t nValid;
    int mAct;
    int stepBP;
    int hasY;
    int needPass2;
    int64_t nNonAllY;
    int64_t blkEdges[DL_NUM_BLOCKS + 1];
    double blkSp[DL_NUM_BLOCKS];
    int cleanBlks[DL_NUM_BLOCKS / 2];
    double wB;

    int32_t *kYVec;
    uint8_t *allZVec;
    uint8_t *adjVec;
    double *cAVec;
    double *sAVec;
    double *cBVec;
    double *sBVec;
    double *negRepNzVec;

    int64_t *breakPrefixVec;
    int64_t *zStartsVec;
    int64_t *zEndsVec;
    double *longScratchVec;
    int64_t *tPosBufVec;
};

static inline double clipUnit(double x, double low, double high) {
    if (x < low) {
        return low;
    }
    if (x > high) {
        return high;
    }
    return x;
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
    for (it = 0; it < DL_BISECT_ITERS; ++it) {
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

DEAD_LOCI_API DeadLociWork *deadLociAlloc(
    const int64_t *validIdxVec,
    int64_t nValid,
    int mAct,
    int stepBP,
    int hasY) {
    DeadLociWork *work;
    int64_t t;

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
    work->hasY = hasY ? 1 : 0;

    work->kYVec = (int32_t *)calloc((size_t)nValid, sizeof(int32_t));
    work->allZVec = (uint8_t *)malloc((size_t)nValid * sizeof(uint8_t));
    work->adjVec = (uint8_t *)malloc((size_t)nValid * sizeof(uint8_t));
    work->cAVec = (double *)calloc((size_t)mAct, sizeof(double));
    work->sAVec = (double *)calloc((size_t)mAct, sizeof(double));
    work->cBVec = (double *)calloc((size_t)mAct, sizeof(double));
    work->sBVec = (double *)calloc((size_t)mAct, sizeof(double));
    work->negRepNzVec = (double *)calloc((size_t)mAct, sizeof(double));

    if (work->kYVec == NULL || work->allZVec == NULL || work->adjVec == NULL ||
        work->cAVec == NULL || work->sAVec == NULL || work->cBVec == NULL ||
        work->sBVec == NULL || work->negRepNzVec == NULL) {
        deadLociFree(work);
        return NULL;
    }

    memset(work->allZVec, 1, (size_t)nValid);
    work->adjVec[0] = 0;
    if (validIdxVec != NULL) {
        for (t = 1; t < nValid; ++t) {
            work->adjVec[t] = (validIdxVec[t] == validIdxVec[t - 1] + 1) ? 1 : 0;
        }
    } else {
        for (t = 1; t < nValid; ++t) {
            work->adjVec[t] = 1;
        }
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
    free(work->cBVec);
    free(work->sBVec);
    free(work->negRepNzVec);
    free(work->breakPrefixVec);
    free(work->zStartsVec);
    free(work->zEndsVec);
    free(work->longScratchVec);
    free(work->tPosBufVec);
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
        for (t = 0; t < nV; ++t) {
            kY[t] += (int32_t)(uYRow[t] != 0);
            allZ[t] &= (uint8_t)((uYRow[t] != 0) && (zZeroRow[t] != 0));
        }
    } else {
        for (t = 0; t < nV; ++t) {
            uint8_t zBit = (uint8_t)(uYRow[t] != 0);
            kY[t] += (int32_t)zBit;
            allZ[t] &= zBit;
        }
    }
}

DEAD_LOCI_API int deadLociPreparePass2(DeadLociWork *work) {
    int64_t t, nV, allYCount = 0, allZCount = 0, blkCount, blkLen, maxRuns;
    int b, i, j, keyIdx, order[DL_NUM_BLOCKS];
    double spCopy[DL_NUM_BLOCKS], pi0;
    const int32_t *kY;
    const uint8_t *allZ;

    if (work == NULL) {
        return DEAD_LOCI_ERR_ARG;
    }
    nV = work->nValid;
    work->needPass2 = 0;
    if (work->mAct < 2 || nV < DL_MIN_VALID) {
        return 0;
    }

    kY = work->kYVec;
    allZ = work->allZVec;
    for (t = 0; t < nV; ++t) {
        if (kY[t] == work->mAct) {
            allYCount += 1;
        }
        if (allZ[t] != 0) {
            allZCount += 1;
        }
    }
    if ((allYCount == 0 && allZCount == 0) || allYCount == nV) {
        return 0;
    }
    work->nNonAllY = nV - allYCount;

    /* partition into 8 blocks and compute median sparsity pi0 */
    for (b = 0; b <= DL_NUM_BLOCKS; ++b) {
        work->blkEdges[b] = ((int64_t)b * nV) / DL_NUM_BLOCKS;
    }
    for (b = 0; b < DL_NUM_BLOCKS; ++b) {
        blkCount = 0;
        for (t = work->blkEdges[b]; t < work->blkEdges[b + 1]; ++t) {
            if (kY[t] == work->mAct) {
                blkCount += 1;
            }
        }
        blkLen = work->blkEdges[b + 1] - work->blkEdges[b];
        work->blkSp[b] = (blkLen > 0) ? ((double)blkCount / (double)blkLen) : 0.0;
        spCopy[b] = work->blkSp[b];
        order[b] = b;
    }
    pi0 = medianInPlace(spCopy, DL_NUM_BLOCKS);
    work->wB = clipUnit((pi0 - 0.08) / 0.12, 0.0, 1.0);

    /* select 4 blocks with lowest sparsity */
    for (i = 1; i < DL_NUM_BLOCKS; ++i) {
        keyIdx = order[i];
        j = i - 1;
        while (j >= 0 && work->blkSp[order[j]] > work->blkSp[keyIdx]) {
            order[j + 1] = order[j];
            j -= 1;
        }
        order[j + 1] = keyIdx;
    }
    for (b = 0; b < DL_NUM_BLOCKS / 2; ++b) {
        work->cleanBlks[b] = order[b];
    }

    /* allocate pool B work arrays only when wB > 0 */
    if (work->wB > 0.0) {
        maxRuns = (nV + 1) / 2 + 1;
        work->breakPrefixVec = (int64_t *)malloc((size_t)(nV + 1) * sizeof(int64_t));
        work->zStartsVec = (int64_t *)malloc((size_t)maxRuns * sizeof(int64_t));
        work->zEndsVec = (int64_t *)malloc((size_t)maxRuns * sizeof(int64_t));
        work->longScratchVec = (double *)malloc((size_t)maxRuns * sizeof(double));
        work->tPosBufVec = (int64_t *)malloc((size_t)maxRuns * sizeof(int64_t));
        if (work->breakPrefixVec == NULL || work->zStartsVec == NULL ||
            work->zEndsVec == NULL || work->longScratchVec == NULL ||
            work->tPosBufVec == NULL) {
            return DEAD_LOCI_ERR_NOMEM;
        }
        work->breakPrefixVec[0] = 0;
        for (t = 0; t < nV; ++t) {
            work->breakPrefixVec[t + 1] = work->breakPrefixVec[t] + (int64_t)(work->adjVec[t] == 0);
        }
    }

    work->needPass2 = 1;
    return 1;
}

DEAD_LOCI_API void deadLociPass2Row(
    DeadLociWork *work,
    int repPos,
    const uint8_t *uYRow,
    const uint8_t *zNegRow) {
    int64_t t, nV, negCnt = 0, nRuns = 0, nLong = 0, nTPos = 0;
    int64_t kPad, runIdx, rS, rE, p, tPos, prevLen, curLen;
    int mAct, b, otherAll;
    double cA = 0.0, sA = 0.0, cB = 0.0, sB = 0.0;
    double medLong, diffLong, capL, cleanMed, wVal;
    double blkC[DL_NUM_BLOCKS], cleanCounts[DL_NUM_BLOCKS / 2], blkWt[DL_NUM_BLOCKS];
    const int32_t *kY;
    const uint8_t *adj;

    if (work == NULL || !work->needPass2 || repPos < 0 || repPos >= work->mAct ||
        uYRow == NULL || zNegRow == NULL) {
        return;
    }
    nV = work->nValid;
    mAct = work->mAct;
    kY = work->kYVec;
    adj = work->adjVec;

    /* sum negative fraction on non-all-zero loci and causal pool A */
    if (kY[0] < mAct && zNegRow[0] != 0) {
        negCnt += 1;
    }
    for (t = 1; t < nV; ++t) {
        if (kY[t] < mAct && zNegRow[t] != 0) {
            negCnt += 1;
        }
        if (adj[t] != 0 && kY[t - 1] > 0 && kY[t - 1] < mAct && uYRow[t - 1] != 0) {
            cA += 1.0;
            if (uYRow[t] != 0) {
                sA += 1.0;
            }
        }
    }
    work->negRepNzVec[repPos] = (work->nNonAllY > 0) ? ((double)negCnt / (double)work->nNonAllY) : 0.0;
    work->cAVec[repPos] = cA;
    work->sAVec[repPos] = sA;

    if (work->wB <= 0.0) {
        work->cBVec[repPos] = 0.0;
        work->sBVec[repPos] = 0.0;
        return;
    }

    /* extract leave-one-out kOther == mAct - 1 runs for pool B */
    kPad = (10 + (mAct - 1) - 1) / (mAct - 1);
    if (kPad < 4) {
        kPad = 4;
    }
    t = 0;
    while (t < nV) {
        if ((kY[t] - (int32_t)(uYRow[t] != 0)) == (mAct - 1)) {
            rS = t;
            t += 1;
            while (t < nV && (kY[t] - (int32_t)(uYRow[t] != 0)) == (mAct - 1)) {
                t += 1;
            }
            work->zStartsVec[nRuns] = rS;
            work->zEndsVec[nRuns] = t;
            curLen = t - rS;
            if (curLen >= kPad) {
                work->longScratchVec[nLong] = (double)curLen;
                nLong += 1;
            }
            nRuns += 1;
        } else {
            t += 1;
        }
    }
    if (nLong == 0) {
        work->cBVec[repPos] = 0.0;
        work->sBVec[repPos] = 0.0;
        return;
    }
    medLong = medianInPlace(work->longScratchVec, (size_t)nLong);
    diffLong = medLong - (double)kPad;
    capL = (double)kPad + 4.0 * (diffLong > 1.0 ? diffLong : 1.0);

    for (b = 0; b < DL_NUM_BLOCKS; ++b) {
        blkC[b] = 0.0;
    }
    for (runIdx = 1; runIdx < nRuns; ++runIdx) {
        prevLen = work->zEndsVec[runIdx - 1] - work->zStartsVec[runIdx - 1];
        curLen = work->zEndsVec[runIdx] - work->zStartsVec[runIdx];
        if (prevLen < kPad || curLen < kPad || (double)curLen > capL) {
            continue;
        }
        rS = work->zEndsVec[runIdx - 1];
        rE = work->zStartsVec[runIdx];
        if (rE <= rS || (rE - rS) > DL_POOL_B_MAX_EXC || (rE + DL_POOL_B_SHIFT) >= nV) {
            continue;
        }
        if ((work->breakPrefixVec[rE + DL_POOL_B_SHIFT + 1] -
             work->breakPrefixVec[rS - kPad + 1]) != 0) {
            continue;
        }
        if (kY[rS] != (mAct - 1) || kY[rE - 1] != (mAct - 1)) {
            continue;
        }
        if (mAct > 2) {
            otherAll = 1;
            for (p = rS; p < rE; ++p) {
                if ((kY[p] - (int32_t)(uYRow[p] != 0)) < (mAct - 2)) {
                    otherAll = 0;
                    break;
                }
            }
            if (!otherAll) {
                continue;
            }
        }
        if (uYRow[rE + DL_POOL_B_SHIFT - 1] == 0) {
            continue;
        }
        tPos = rE + DL_POOL_B_SHIFT;
        work->tPosBufVec[nTPos] = tPos;
        nTPos += 1;
        b = (int)((tPos * DL_NUM_BLOCKS) / nV);
        if (b >= DL_NUM_BLOCKS) {
            b = DL_NUM_BLOCKS - 1;
        }
        blkC[b] += 1.0;
    }

    if (nTPos > 0) {
        for (b = 0; b < DL_NUM_BLOCKS / 2; ++b) {
            cleanCounts[b] = blkC[work->cleanBlks[b]];
        }
        cleanMed = medianInPlace(cleanCounts, DL_NUM_BLOCKS / 2);
        for (b = 0; b < DL_NUM_BLOCKS; ++b) {
            double den = blkC[b] > 1.0 ? blkC[b] : 1.0;
            wVal = (2.0 * cleanMed + 2.0) / den;
            blkWt[b] = wVal < 1.0 ? wVal : 1.0;
        }
        for (runIdx = 0; runIdx < nTPos; ++runIdx) {
            tPos = work->tPosBufVec[runIdx];
            b = (int)((tPos * DL_NUM_BLOCKS) / nV);
            if (b >= DL_NUM_BLOCKS) {
                b = DL_NUM_BLOCKS - 1;
            }
            wVal = blkWt[b];
            cB += wVal;
            if (uYRow[tPos] != 0) {
                sB += wVal;
            }
        }
    }
    work->cBVec[repPos] = cB;
    work->sBVec[repPos] = sB;
}

DEAD_LOCI_API int64_t deadLociFinalize(
    DeadLociWork *work,
    uint8_t *deadLocusOutVec) {
    int64_t nV, t, sIdx, eIdx, runLen, lIndep, lBlk, baseMinBins, narrowMinBins;
    int64_t minRunZ, minRunY, l0, halfSpan, cTrunc, mTrunc, halfCut;
    int64_t bLen, lowL, highL, midL, nDeadLoci = 0;
    int a, b, mAct;
    double zVal, zSq, pPrior, kappaA, cEffA, sEffA, pHatA, qUcbA;
    double priorWt, cEffB, sEffB, qUcbB, logQA = 0.0, logQB = 0.0, meanCB = 0.0;
    double wC, logQ, qIndep, numVal, ratio;
    double blkSum[DL_NUM_BLOCKS], blkLow[DL_NUM_BLOCKS], blkHigh[DL_NUM_BLOCKS];
    double lBlks[DL_NUM_BLOCKS];
    double nSh, sMean, qRaw, zMono, fracLow, wGeo, qEff, denom, r0, tailVal;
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

    /* compute causal independent run bound L_indep */
    zVal = 2.0 / sqrt((double)mAct);
    zSq = zVal * zVal;
    for (a = 0; a < mAct; ++a) {
        pPrior = clipUnit((0.35 - work->negRepNzVec[a]) / 0.15, 0.0, 1.0);
        kappaA = 2.0 + 14.0 * pPrior;
        cEffA = work->cAVec[a] + kappaA;
        sEffA = work->sAVec[a] + kappaA * pPrior;
        pHatA = sEffA / cEffA;
        qUcbA = wilsonUcb(sEffA, cEffA, zSq, zVal);
        logQA += log(clipUnit(qUcbA, 1.0e-9, 1.0 - 1.0e-9));

        if (work->wB > 0.0) {
            meanCB += work->cBVec[a];
            priorWt = 0.5 + 1.5 / (1.0 + work->cBVec[a]);
            cEffB = work->cBVec[a] + priorWt;
            sEffB = work->sBVec[a] + priorWt * pHatA;
            qUcbB = wilsonUcb(sEffB, cEffB, zSq, zVal);
            logQB += log(clipUnit(qUcbB, 1.0e-9, 1.0 - 1.0e-9));
        }
    }
    if (work->wB > 0.0) {
        meanCB /= (double)mAct;
        wC = clipUnit((meanCB - 1.0) / 4.0, 0.0, 1.0);
        logQ = logQA + (work->wB * wC) * (logQB > logQA ? (logQB - logQA) : 0.0);
    } else {
        logQ = logQA;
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

    /* compute 8-block right-truncated geometric bound L_blk on allZ runs */
    l0 = (300 + work->stepBP - 1) / work->stepBP;
    if (l0 < 2) {
        l0 = 2;
    }
    halfSpan = ((5000 / work->stepBP) - l0) / 2;
    if (halfSpan < 4) {
        halfSpan = 4;
    }
    mTrunc = 2 * halfSpan;
    cTrunc = l0 + mTrunc;
    halfCut = l0 + halfSpan;
    for (b = 0; b < DL_NUM_BLOCKS; ++b) {
        blkSum[b] = 0.0;
        blkLow[b] = 0.0;
        blkHigh[b] = 0.0;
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
        if (runLen >= l0 && runLen < cTrunc) {
            int64_t midPos = (sIdx + eIdx) / 2;
            b = (int)((midPos * DL_NUM_BLOCKS) / nV);
            if (b >= DL_NUM_BLOCKS) {
                b = DL_NUM_BLOCKS - 1;
            }
            blkSum[b] += (double)(runLen - (l0 - 1));
            if (runLen < halfCut) {
                blkLow[b] += 1.0;
            } else {
                blkHigh[b] += 1.0;
            }
        }
    }

    for (b = 0; b < DL_NUM_BLOCKS; ++b) {
        bLen = work->blkEdges[b + 1] - work->blkEdges[b];
        if (bLen < 1) {
            bLen = 1;
        }
        nSh = blkLow[b] + blkHigh[b];
        sMean = (blkSum[b] + 0.5) / (nSh + 0.5);
        qRaw = fitTruncGeomQ(sMean, mTrunc);
        zMono = (blkHigh[b] - blkLow[b]) / sqrt(nSh > 1.0 ? nSh : 1.0);
        fracLow = (blkLow[b] + 0.25) / (nSh + 0.5);
        wGeo = clipUnit((3.0 - zMono) / 1.5, 0.0, 1.0) *
               clipUnit((fracLow - 0.15) / 0.20, 0.0, 1.0);
        qEff = wGeo * (qRaw < DL_Q_CAP ? qRaw : DL_Q_CAP);
        if (qEff <= 1.0e-9 || nSh <= 0.0) {
            lBlks[b] = (double)l0;
            continue;
        }
        denom = 1.0 - pow(qEff, (double)mTrunc);
        if (denom < 1.0e-6) {
            denom = 1.0e-6;
        }
        r0 = nSh / ((double)bLen * denom);
        lowL = l0;
        highL = nV + 1;
        while (lowL < highL) {
            midL = lowL + ((highL - lowL) >> 1);
            tailVal = r0 * pow(qEff, (double)(midL - l0)) *
                      ((double)midL + qEff / (1.0 - qEff));
            if (tailVal <= DL_EPS_TAIL) {
                highL = midL;
            } else {
                lowL = midL + 1;
            }
        }
        lBlks[b] = (double)lowL;
    }
    lBlk = (int64_t)ceil(medianInPlace(lBlks, DL_NUM_BLOCKS));

    /* mark maximal adjacent allZ and allY dead-locus runs */
    baseMinBins = (500 + work->stepBP - 1) / work->stepBP;
    if (baseMinBins < 5) {
        baseMinBins = 5;
    }
    narrowMinBins = (5000 + work->stepBP - 1) / work->stepBP;
    if (narrowMinBins < baseMinBins) {
        narrowMinBins = baseMinBins;
    }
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

    for (t = 0; t < nV; ++t) {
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
        mAct < 2 || nValid < DL_MIN_VALID || stepBP < 1) {
        return 0;
    }

    hasY = (baseMat != NULL) ? 1 : 0;
    work = deadLociAlloc(validIdxVec, nValid, mAct, stepBP, hasY);
    uYRow = (uint8_t *)malloc((size_t)nValid * sizeof(uint8_t));
    auxRow = (uint8_t *)malloc((size_t)nValid * sizeof(uint8_t));
    if (work == NULL || uYRow == NULL || auxRow == NULL) {
        free(uYRow);
        free(auxRow);
        deadLociFree(work);
        return DEAD_LOCI_ERR_NOMEM;
    }

    /* pass 1: build kY and allZ across active rows */
    for (a = 0; a < mAct; ++a) {
        zRowPtr = zMat + activeIdxVec[a] * nCols;
        if (hasY) {
            baseRowPtr = baseMat + activeIdxVec[a] * nCols;
            for (t = 0; t < nValid; ++t) {
                colIdx = validIdxVec[t];
                zVal = zRowPtr[colIdx];
                yVal = zVal + baseRowPtr[colIdx];
                uYRow[t] = (fabs(yVal) <= DL_ZERO_TOL) ? 1 : 0;
                auxRow[t] = (fabs(zVal) <= DL_ZERO_TOL) ? 1 : 0;
            }
            deadLociPass1Row(work, uYRow, auxRow);
        } else {
            for (t = 0; t < nValid; ++t) {
                zVal = zRowPtr[validIdxVec[t]];
                uYRow[t] = (fabs(zVal) <= DL_ZERO_TOL) ? 1 : 0;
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

    /* pass 2: collect negative fraction and transition pools */
    if (prepStatus > 0) {
        for (a = 0; a < mAct; ++a) {
            zRowPtr = zMat + activeIdxVec[a] * nCols;
            if (hasY) {
                baseRowPtr = baseMat + activeIdxVec[a] * nCols;
                for (t = 0; t < nValid; ++t) {
                    colIdx = validIdxVec[t];
                    zVal = zRowPtr[colIdx];
                    yVal = zVal + baseRowPtr[colIdx];
                    uYRow[t] = (fabs(yVal) <= DL_ZERO_TOL) ? 1 : 0;
                    auxRow[t] = (zVal < -DL_ZERO_TOL) ? 1 : 0;
                }
            } else {
                for (t = 0; t < nValid; ++t) {
                    zVal = zRowPtr[validIdxVec[t]];
                    uYRow[t] = (fabs(zVal) <= DL_ZERO_TOL) ? 1 : 0;
                    auxRow[t] = (zVal < -DL_ZERO_TOL) ? 1 : 0;
                }
            }
            deadLociPass2Row(work, a, uYRow, auxRow);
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
    int64_t i, j, initEnd, remIdx, addIdx, winSum = 0;

    if (srcMaskVec == NULL || dstMaskVec == NULL || n <= 0) {
        return;
    }
    if (leftRadius <= 0 && rightRadius <= 0) {
        for (i = 0; i < n; ++i) {
            dstMaskVec[i] = (srcMaskVec[i] != 0) ? 1 : 0;
        }
        return;
    }
    if (leftRadius < 0) {
        leftRadius = 0;
    }
    if (rightRadius < 0) {
        rightRadius = 0;
    }
    initEnd = (int64_t)rightRadius;
    if (initEnd >= n) {
        initEnd = n - 1;
    }
    for (j = 0; j <= initEnd; ++j) {
        winSum += (int64_t)(srcMaskVec[j] != 0);
    }
    for (i = 0; i < n; ++i) {
        dstMaskVec[i] = (winSum > 0) ? 1 : 0;
        remIdx = i - (int64_t)leftRadius;
        if (remIdx >= 0) {
            winSum -= (int64_t)(srcMaskVec[remIdx] != 0);
        }
        addIdx = i + (int64_t)rightRadius + 1;
        if (addIdx < n) {
            winSum += (int64_t)(srcMaskVec[addIdx] != 0);
        }
    }
}
