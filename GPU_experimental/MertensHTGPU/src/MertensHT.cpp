#include "MertensHT.h"
#include "IntegerMath.h"
#include "Factorization.h"
#include "SumByLin.h"
#include "../../../MertensHT/src/HTArithmetic.h"
#include "SegmentedMertensSieve.h"
#include "MertensHurst.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <omp.h>
#include <sys/time.h>
#include <vector>

#ifdef USE_GPU
#include "gpu_engine.h"
#include <thread>
#endif

// ============================================================================
// Timing helpers
// ============================================================================

static inline void getDayTime(timeval& t) { gettimeofday(&t, NULL); }

static inline double getDuration(timeval& start, timeval& end) {
    return (Int64)(end.tv_sec) - (Int64)(start.tv_sec)
         + (end.tv_usec - start.tv_usec) / 1000000.0;
}

#define START_PROFILE() do { if (profile) getDayTime(tStart); } while(0)
#define END_PROFILE(t)  do { if (profile) { \
    getDayTime(tEnd); (t) += getDuration(tStart, tEnd); } } while(0)

namespace {

// ============================================================================
// BruteDoubleSum — direct O(mn) evaluation of the double sum
// ============================================================================

// The inner sum iterates a pre-compacted list of the nonzero mu(n) values
// (nzN[i] = n, nzG[i] = mu(n), built once per ddSum call). Among general
// integers ~39% have mu(n) = 0, and the same n-range is reused by every
// m-chunk, so compaction removes ~39% of the divisions — the loop's entire
// cost — with no per-term branch. (Contrast with MertensHurst's S2, where
// the mod-6 iteration already excludes most zeros and a branch would lose.)
static Int128 bruteDoubleSum(
    Int128 m0, Int128 m1, const Int8* f,
    const long* nzN, const Int8* nzG, long nnz,
    Int128 x
) {
    Int128 S = 0;

    for (Int128 m = m0; m < m1; m++) {
        long fm = f[m - m0];
        if (!fm) continue;
        Int128 xm = x / m;

        if (xm <= (Int128)__LONG_MAX__) {
            long lxm = (long)xm;
            Int128 Sm = 0;
            for (long i = 0; i < nnz; i++)
                Sm += (long)nzG[i] * (lxm / nzN[i]);
            S += (Int128)fm * Sm;
        } else {
            Int128 Sm = 0;
            for (long i = 0; i < nnz; i++)
                Sm += (Int128)nzG[i] * (xm / nzN[i]);
            S += fm * Sm;
        }
    }
    return S;
}

// Build the compact (n, mu(n)) list for bruteDoubleSum.
static void compactMu(const Int8* g, long lo, long len,
                      std::vector<long>& nzN, std::vector<Int8>& nzG) {
    nzN.reserve(len);
    nzG.reserve(len);
    for (long t = 0; t < len; t++) {
        if (g[t]) {
            nzN.push_back(lo + t);
            nzG.push_back(g[t]);
        }
    }
}

// ============================================================================
// DoubleSum — tiled evaluation via SumByLin
// ============================================================================

template <bool EnableWide>
static Int128 doubleSum(
    Int128 m0, Int128 m1, Int128 n0, Int128 n1,
    long a, long b, Int8* mux, Int8* muy, Int128 x
) {
    Int128 S = 0;
    for (Int128 mlow = m0; mlow < m1; mlow += 2 * a) {
        Int128 mhigh = mlow + 2 * a;
        if (mhigh > m1) mhigh = m1;
        Int128 mcirc = (mlow + mhigh) / 2;
        Int128 mdelt = (mhigh - mlow) / 2;
        for (Int128 nlow = n0; nlow < n1; nlow += 2 * b) {
            Int128 nhigh = nlow + 2 * b;
            if (nhigh > n1) nhigh = n1;
            Int128 ncirc = (nlow + nhigh) / 2;
            Int128 ndelt = (nhigh - nlow) / 2;
            S += sumByLin<EnableWide>(mux + (mcirc - m0), muy + (ncirc - n0),
                                      x, mcirc, ncirc, mdelt, ndelt);
        }
    }
    return S;
}

// ============================================================================
// Mu sieving helpers (using SegmentedMobiusSieveCore from ../clean)
// ============================================================================

static void sieveMu(Int8* out, Int128 lo, Int128 hi) {
    long len = (long)(hi - lo + 1);
    int32_t sqrtHi = (int32_t)isqrtLong((long)hi);
    int32_t primeBound = sqrtHi > (int32_t)SegmentedMobiusSieveCore::MIN_PRIMES_BOUND
                       ? sqrtHi : (int32_t)SegmentedMobiusSieveCore::MIN_PRIMES_BOUND;
    auto primes = SegmentedMobiusSieveCore::primesUpTo(primeBound);
    SegmentedMobiusSieveCore sieve(len);
    sieve.sieve((int64_t)lo, (int64_t)hi, primes);
    for (long i = 0; i < len; i++)
        out[i] = sieve[i];
}

// ============================================================================
// DDSum — double-sum dispatch with parallelism
// ============================================================================

template <bool EnableWide>
static Int128 ddSum(
    Int128 A, Int128 Ap, Int128 B, Int128 Bp,
    Int128 x, Int128 D, int flag, long a, long b
) {
    long lenA = (long)(Ap - A);
    long lenB = (long)(Bp - B);
    std::vector<Int8> muABuf(lenA);
    Int8* muA = muABuf.data();

    sieveMu(muA, A, Ap - 1);

    std::vector<Int8> muBBuf;
    Int8* muB;
    if (A == B && Ap == Bp) {
        muB = muA;
    } else {
        muBBuf.resize(lenB);
        muB = muBBuf.data();
        sieveMu(muB, B, Bp - 1);
    }

    Int128 S = 0;
    long lA = (long)A, lAp = (long)Ap, lB = (long)B, lBp = (long)Bp, lD = (long)D;

    // Compact the nonzero mu(n) once; shared by all m-chunks below.
    std::vector<long> nzN;
    std::vector<Int8> nzG;
    if (!flag)
        compactMu(muB, lB, lenB, nzN, nzG);

#ifdef USE_GPU
    // GPU bruteDoubleSum (MHT_GPU_BRUTE / OVERLAP). Per-m 64/128 split, exactly
    // as MertensHurst's S2 and HT's own brute do: x/m decreases with m, so route
    // the majority with x/m < cap to the GPU (passing the precomputed quotient),
    // and keep the few small-m tasks (x/m >= cap) on the CPU's 64/128-bit path.
    // cap = 2^60 is the float divider's exact range; the n-values must be < 2^32.
    if (!flag && (gpu::useBrute() || gpu::useOverlap()) && gpu::numDevices() > 0
        && lBp <= (1L << 32)) {
        static const Int128 kGpuDivCap = []{
            const char* e = std::getenv("MHT_GPU_DIVCAP");   // test override (bits)
            return e ? ((Int128)1 << atoi(e)) : ((Int128)1 << 60);
        }();
        long nnz = (long)nzN.size();
        const long mGpuLo = (long)std::clamp(x / kGpuDivCap + 1, A, Ap);

        // Small-m tail (x/m >= cap): CPU's existing per-m 64/128-bit brute.
        if (mGpuLo > lA)
            S += bruteDoubleSum(lA, mGpuLo, muA, nzN.data(), nzG.data(), nnz, x);

        // 64-bit-eligible majority: GPU. CPU precomputes lxm = floor(x/m).
        long gpuCount = lAp - mGpuLo;
        if (gpuCount > 0) {
            std::vector<uint64_t> lxm(gpuCount);
            for (long i = 0; i < gpuCount; i++)
                lxm[i] = (uint64_t)(x / (Int128)(mGpuLo + i));
            std::vector<uint32_t> nzN32(nnz);
            for (long i = 0; i < nnz; i++) nzN32[i] = (uint32_t)nzN[i];
            std::vector<int64_t> part(gpuCount);
            gpu::bruteMap((const signed char*)(muA + (mGpuLo - lA)), lxm.data(),
                          gpuCount, nzN32.data(), (const signed char*)nzG.data(),
                          nnz, part.data());
            for (long i = 0; i < gpuCount; i++) S += (Int128)part[i];
        }
        return S;
    }
#endif

#pragma omp parallel reduction(+:S)
    {
        if (flag) {
            long lm0, ln0;
#pragma omp for collapse(2) schedule(dynamic)
            for (lm0 = lA; lm0 < lAp; lm0 += lD)
                for (ln0 = lB; ln0 < lBp; ln0 += lD) {
                    Int128 m1v = lm0 + lD < lAp ? lm0 + lD : lAp;
                    Int128 n1v = ln0 + lD < lBp ? ln0 + lD : lBp;
                    S += doubleSum<EnableWide>(lm0, m1v, ln0, n1v, a, b,
                                               muA + (lm0 - lA), muB + (ln0 - lB), x);
                }
        } else {
            long lm0;
#pragma omp for schedule(dynamic)
            for (lm0 = lA; lm0 < lAp; lm0 += lD) {
                Int128 m1v = lm0 + lD < lAp ? lm0 + lD : lAp;
                S += bruteDoubleSum(lm0, m1v, muA + (lm0 - lA),
                                    nzN.data(), nzG.data(), (long)nzN.size(), x);
            }
        }
    }

    return S;
}

// Serial version of ddSum for use within outer-level parallelism
template <bool EnableWide>
static Int128 ddSumSerial(
    Int128 A, Int128 Ap, Int128 B, Int128 Bp,
    Int128 x, Int128 D, int flag, long a, long b
) {
    long lenA = (long)(Ap - A);
    long lenB = (long)(Bp - B);
    std::vector<Int8> muABuf(lenA);
    Int8* muA = muABuf.data();

    sieveMu(muA, A, Ap - 1);

    std::vector<Int8> muBBuf;
    Int8* muB;
    if (A == B && Ap == Bp) {
        muB = muA;
    } else {
        muBBuf.resize(lenB);
        muB = muBBuf.data();
        sieveMu(muB, B, Bp - 1);
    }

    Int128 S = 0;
    Int128 m0, m1, n0, n1;

    if (flag) {
        for (m0 = A; m0 < Ap; m0 += D)
            for (n0 = B; n0 < Bp; n0 += D) {
                m1 = m0 + D < Ap ? m0 + D : Ap;
                n1 = n0 + D < Bp ? n0 + D : Bp;
                S += doubleSum<EnableWide>(m0, m1, n0, n1, a, b,
                                           muA + (long)(m0 - A), muB + (long)(n0 - B), x);
            }
    } else {
        std::vector<long> nzN;
        std::vector<Int8> nzG;
        compactMu(muB, (long)B, lenB, nzN, nzG);

        for (m0 = A; m0 < Ap; m0 += D) {
            m1 = m0 + D < Ap ? m0 + D : Ap;
            S += bruteDoubleSum(m0, m1, muA + (long)(m0 - A),
                                nzN.data(), nzG.data(), (long)nzN.size(), x);
        }
    }

    return S;
}

// ============================================================================
// LargeFree — Loop 1: double sums over squarefree pairs
// ============================================================================

template <bool EnableWide>
static Int128 largeFreeImpl(Int128 x, Int128 v, bool profile, long C, long D) {
    timeval tStart, tEnd;
    // Phase 1: enumerate work items serially
    std::vector<LFWorkItem> dsumItems, bruteItems;
    largeFreeTiles(x, v, C, D, dsumItems, bruteItems);

    long nds = (long)dsumItems.size();
    long nbr = (long)bruteItems.size();
    if (profile)
        printf("  LargeFree: %ld DoubleSum + %ld brute items\n", nds, nbr);

    // Phase 2a: many small DoubleSum items (outer parallelism, each runs serial)
    double tDsum = 0, tBrute = 0;
    START_PROFILE();
    Int128 S = 0;
#pragma omp parallel reduction(+:S)
    {
#pragma omp for schedule(dynamic)
        for (long i = 0; i < nds; i++) {
            const LFWorkItem& w = dsumItems[i];
            Int128 T = ddSumSerial<EnableWide>(w.A, w.Ap, w.B, w.Bp, x, w.Delta, w.flag, w.a, w.b);
            S += T * w.multiplier;
        }
    }
    END_PROFILE(tDsum);

    // Phase 2b: few large brute items (internal parallelism)
    START_PROFILE();
    for (long i = 0; i < nbr; i++) {
        const LFWorkItem& w = bruteItems[i];
        Int128 T = ddSum<EnableWide>(w.A, w.Ap, w.B, w.Bp, x, w.Delta, w.flag, w.a, w.b);
        S += T * w.multiplier;
    }
    END_PROFILE(tBrute);

    if (profile) {
        printf("  LargeFree breakdown:\n");
        printf("        DoubleSum: %10.6f  %6.2f%%\n", tDsum, 100.0 * tDsum / (tDsum + tBrute));
        printf("            Brute: %10.6f  %6.2f%%\n", tBrute, 100.0 * tBrute / (tDsum + tBrute));
    }

    return S;
}

static Int128 largeFree(Int128 x, Int128 v, bool profile, long C, long D) {
    if (htWideArithmeticEnabled(x, v))
        return largeFreeImpl<true>(x, v, profile, C, D);
    return largeFreeImpl<false>(x, v, profile, C, D);
}

// ============================================================================
// BruteM — direct sieve of M(u)
// ============================================================================

static Int128 bruteM(Int128 x) {
    // Hurst needs a full stencil strictly below its initial split.
    if (x >= 100000000 && UInt64(MertensHurstDefaultNuRatio() * isqrt128(x)) >
                          SegmentedMobiusSieveCore::STENCIL_PERIOD)
        return (Int128)MertensHurst((UInt128)x);

    return (Int128)MertensSieve((UInt64)x);
}

// ============================================================================
// SArr — build cumulative array of FacToSumMu values
// ============================================================================

// Profile accumulators
static double sarrFactblock = 0, sarrFacToSum = 0, sarrOffset = 0;

// S holds TASK-LOCAL Int64 prefix sums; the global Int128 value of entry idx
// is offset[idx / (Delta+1)] + S[idx], reconstructed by the consumer. Folding
// the offset into the ~sqrt(x) lookups avoids a full fixup sweep over all
// bigDelta entries. Int64 is safe task-locally (|FacToSumMu| <= 2^omega(r)
// over Delta+1 entries); only the global offsets need Int128. offset[] has
// ntasks+1 entries: offset[ntasks] seeds the next sArr call.
static void sArr(
    long* S, short* isprime, Int128 x, Int128 r0,
    long Delta, long bigDelta, Int128 S0,
    PrimFact* fun, ulong* sqfprod, Int128* offset,
    int ntasks, bool profile
) {
    timeval tStart, tEnd;

    // Pre-allocate per-thread tabla buffers for fillFactBlock
    int nthreads = omp_get_max_threads();
    ulong** threadTabla = new ulong*[nthreads];
    for (int t = 0; t < nthreads; t++) {
        threadTabla[t] = (ulong*)malloc((Delta + 1) * sizeof(ulong));
        if (!threadTabla[t]) {
            std::fprintf(stderr, "largeNonFree: threadTabla allocation failed\n");
            std::abort();
        }
    }

    START_PROFILE();
#pragma omp parallel for schedule(dynamic)
    for (long j = 0; j < ntasks; j++)
        fillFactBlock(fun + j * (Delta + 1), sqfprod + j * (Delta + 1),
                      isprime, r0 + j * (Delta + 1), Delta + 1,
                      threadTabla[omp_get_thread_num()]);
    END_PROFILE(sarrFactblock);

    // The next multiple in the quotient correction can reach x + r.
    const bool use64 = (uI)x + r0 + bigDelta - 1 <= UINT64_MAX;
    ulong lx = use64 ? (ulong)x : 0;

    START_PROFILE();
#ifdef USE_GPU
    // GPU offload (MHT_GPU_FACSUM): compute every FacToSumMu value on the GPU,
    // then form the per-task prefix sums on the CPU (cheap). 64-bit only.
    if (use64 && gpu::useFacsum() && !gpu::useOverlap() && gpu::numDevices() > 0) {
        // Output buffer: a shared (zero-copy) buffer when available, else heap.
        static int64_t* gpuVal = nullptr;
        static long gpuValCap = 0;
        static bool gpuValShared = false;
        if (gpuValCap < bigDelta) {
            if (gpuVal) { if (gpuValShared) gpu::sharedFree(gpuVal); else free(gpuVal); }
            gpuVal = (int64_t*)gpu::sharedAlloc(bigDelta * sizeof(int64_t));
            gpuValShared = (gpuVal != nullptr);
            if (!gpuVal) gpuVal = (int64_t*)malloc(bigDelta * sizeof(int64_t));
            gpuValCap = bigDelta;
        }
        gpu::facsumMap(fun, (const uint64_t*)sqfprod, (uint64_t)lx, r0, bigDelta,
                       gpuVal);
#pragma omp parallel for schedule(static)
        for (long j = 0; j < ntasks; j++) {
            long base = j * (Delta + 1);
            long s = 0;
            for (long t = 0; t <= Delta; t++) { s += (long)gpuVal[base + t]; S[base + t] = s; }
        }
    } else
#endif
#pragma omp parallel for schedule(dynamic)
    for (long j = 0; j < ntasks; j++) {
        long r1 = r0 + j * (Delta + 1);
        long Si = 0;

        // Seed quotient predictor
        long qPrev = use64 ? (long)(lx / (ulong)r1) : (long)(x / r1);
        Si += FacToSumMu(fun[r1 - r0], qPrev, sqfprod[r1 - r0]);
        S[r1 - r0] = Si;

        long qCur, qEst;
        if (r1 + 1 <= r1 + Delta) {
            qCur = use64 ? (long)(lx / (ulong)(r1 + 1)) : (long)(x / (r1 + 1));
            Si += FacToSumMu(fun[r1 + 1 - r0], qCur, sqfprod[r1 + 1 - r0]);
            S[r1 + 1 - r0] = Si;
        }

        if (use64) {
            for (long r = r1 + 2; r <= r1 + Delta; r++) {
                qEst = 2 * qCur - qPrev;
                ulong mul = (ulong)qEst * (ulong)r;
                if (__builtin_expect(mul <= lx, 1)) {
                    if (__builtin_expect(mul + (ulong)r <= lx, 0))
                        do { qEst++; mul += (ulong)r; } while (mul + (ulong)r <= lx);
                } else {
                    do { qEst--; mul -= (ulong)r; } while (mul > lx);
                }
                qPrev = qCur;
                qCur = qEst;
                Si += FacToSumMu(fun[r - r0], qEst, sqfprod[r - r0]);
                S[r - r0] = Si;
            }
        } else {
            for (long r = r1 + 2; r <= r1 + Delta; r++) {
                qEst = 2 * qCur - qPrev;
                Int128 mul = (Int128)qEst * r;
                if (__builtin_expect(mul <= x, 1)) {
                    if (__builtin_expect(mul + r <= x, 0))
                        do { qEst++; mul += r; } while (mul + r <= x);
                } else {
                    do { qEst--; mul -= r; } while (mul > x);
                }
                qPrev = qCur;
                qCur = qEst;
                Si += FacToSumMu(fun[r - r0], qEst, sqfprod[r - r0]);
                S[r - r0] = Si;
            }
        }
    }
    END_PROFILE(sarrFacToSum);

    START_PROFILE();
    offset[0] = S0;
    for (long j = 1; j < ntasks; j++)
        offset[j] = offset[j - 1] + S[j * (Delta + 1) - 1];
    offset[ntasks] = offset[ntasks - 1] + S[bigDelta - 1];
    END_PROFILE(sarrOffset);

    for (int t = 0; t < nthreads; t++)
        free(threadTabla[t]);
    delete[] threadTabla;
}

// ============================================================================
// LargeNonFree (pipelined) — GPU FacToSumMu(block k) overlapped with CPU
// fillFactBlock(block k+1). Selected by MHT_GPU_PIPELINE; equivalent in value
// to largeNonFree() below (validate: same M(x)). 64-bit only.
// ============================================================================
#ifdef USE_GPU
static Int128 largeNonFreePipelined(Int128 x, long v, long u, int ntasks, bool profile, Int64 sarrCapBytes) {
    timeval tStart, tEnd;
    double tSieve = 0, tFill = 0, tGpu = 0;

    long n0 = u + 1;
    long r0 = (long)(x / (u + 1)) + 1;
    long Delta = isqrt128(iMax((Int128)u, x / v)) + 1;
    long bigDelta = ntasks * (Delta + 1);
    {
        long maxBigDelta = (long)(sarrCapBytes / 32);
        if (bigDelta > maxBigDelta) {
            bigDelta = maxBigDelta;
            ntasks = (int)(bigDelta / (Delta + 1));
            if (ntasks < 1) ntasks = 1;
            bigDelta = (long)ntasks * (Delta + 1);
        }
    }
    long safeDelta = isqrt128(iMax((Int128)u, x / v + bigDelta)) + 1;

    short* isprime = (short*)calloc(safeDelta + 1, sizeof(short));
    Int8* mup = (Int8*)malloc((Delta + 1) * sizeof(Int8));
    long* S = (long*)malloc(bigDelta * sizeof(long));
    PrimFact* sarrFun = (PrimFact*)malloc(bigDelta * sizeof(PrimFact));
    ulong* sarrSqfprod = (ulong*)malloc(bigDelta * sizeof(ulong));
    Int128* sarrOff = (Int128*)malloc((ntasks + 1) * sizeof(Int128));
    int64_t* val = (int64_t*)malloc(bigDelta * sizeof(int64_t));
    if (!isprime || !mup || !S || !sarrFun || !sarrSqfprod || !sarrOff || !val) {
        std::fprintf(stderr, "largeNonFreePipelined: allocation failed\n");
        std::abort();
    }

    fillIsPrime(isprime, safeDelta + 1);
    initFactStencil(isprime);

    int nthreads = omp_get_max_threads();
    ulong** threadTabla = new ulong*[nthreads];
    for (int t = 0; t < nthreads; t++)
        threadTabla[t] = (ulong*)malloc((Delta + 1) * sizeof(ulong));

    ulong lx = (ulong)x;  // caller guarantees use64

    auto fillBlock = [&](long rr0) {
#pragma omp parallel for schedule(dynamic)
        for (long j = 0; j < ntasks; j++)
            fillFactBlock(sarrFun + j * (Delta + 1), sarrSqfprod + j * (Delta + 1),
                          isprime, rr0 + j * (Delta + 1), Delta + 1,
                          threadTabla[omp_get_thread_num()]);
    };
    // val[] (from the GPU) -> per-task prefix sums S[] + global offsets.
    auto finishBlock = [&](Int128 S0) {
#pragma omp parallel for schedule(static)
        for (long j = 0; j < ntasks; j++) {
            long base = j * (Delta + 1);
            long s = 0;
            for (long t = 0; t <= Delta; t++) { s += (long)val[base + t]; S[base + t] = s; }
        }
        sarrOff[0] = S0;
        for (long j = 1; j < ntasks; j++)
            sarrOff[j] = sarrOff[j - 1] + S[j * (Delta + 1) - 1];
        sarrOff[ntasks] = sarrOff[ntasks - 1] + S[bigDelta - 1];
    };

    Int128 Sum = 0, sig = 0;
    long curR0 = r0;
    Int128 S0chain = 1;

    ulong lxLnf = lx;
    long qCur = (long)(lxLnf / (ulong)u);
    long qPrev = (long)(lxLnf / (ulong)(u + 1));
    long qEst;
    long n = u;

    if (profile) getDayTime(tStart);
    fillBlock(curR0);                                   // block 0 (CPU)
    if (profile) { getDayTime(tEnd); tFill += getDuration(tStart, tEnd); }

    bool more = true;
    while (more) {
        // Launch current block's FacToSumMu on the GPU (copies sarrFun/sqf).
        if (profile) getDayTime(tStart);
        gpu::facsumDispatch(sarrFun, (const uint64_t*)sarrSqfprod, lx, curR0, bigDelta);
        if (profile) { getDayTime(tEnd); tGpu += getDuration(tStart, tEnd); }

        long nThreshCur = (long)(x / ((Int128)curR0 + bigDelta));
        bool needNext = (nThreshCur > v);

        // Overlap: CPU fills the next block while the GPU computes this one.
        if (needNext) {
            if (profile) getDayTime(tStart);
            fillBlock(curR0 + bigDelta);
            if (profile) { getDayTime(tEnd); tFill += getDuration(tStart, tEnd); }
        }

        if (profile) getDayTime(tStart);
        gpu::facsumWait(val);
        if (profile) { getDayTime(tEnd); tGpu += getDuration(tStart, tEnd); }
        finishBlock(S0chain);
        S0chain = sarrOff[ntasks];

        // Consume this block's n-range: n down to nThreshCur (or v on last block).
        long blockLow = needNext ? nThreshCur : v;
        for (; n > blockLow; n--) {
            if (n < n0) {
                n0 = n0 - (Delta + 1);
                if (n0 < 1) n0 = 1;
                if (profile) getDayTime(tStart);
                fillMuBlock(mup, isprime, n0, Delta + 1);
                if (profile) { getDayTime(tEnd); tSieve += getDuration(tStart, tEnd); }
            }

            qEst = 2 * qCur - qPrev;
            ulong mul = (ulong)qEst * (ulong)n;
            if (__builtin_expect(mul <= lxLnf, 1)) {
                if (__builtin_expect(mul + (ulong)n <= lxLnf, 0))
                    do { qEst++; mul += (ulong)n; } while (mul + (ulong)n <= lxLnf);
            } else {
                do { qEst--; mul -= (ulong)n; } while (mul > lxLnf);
            }
            qPrev = qCur;
            qCur = qEst;

            Int8 muN = mup[n - n0];
            if (muN) {
                long xn = qEst;
                Int128 mu_quot = muN * (xn / n);
                sig += mu_quot;
                const long idx = xn - curR0;
                Sum += muN * mu_quot
                     + 2 * muN * (-sig + (sarrOff[idx / (Delta + 1)] + (Int128)S[idx]));
            }
        }

        if (!needNext) more = false;
        else          curR0 += bigDelta;   // next block already filled into sarrFun
    }

    if (profile) {
        printf("  LargeNonFree (pipelined) breakdown:\n");
        printf("        fillFactBlock(CPU): %10.6f\n", tFill);
        printf("        FacToSumMu(GPU+wait): %10.6f\n", tGpu);
        printf("        fillMuBlock: %10.6f\n", tSieve);
        printf("        (fill/GPU overlap, so wall < sum)\n");
    }

    for (int t = 0; t < nthreads; t++) free(threadTabla[t]);
    delete[] threadTabla;
    free(val); free(sarrFun); free(sarrSqfprod); free(sarrOff);
    free(isprime); free(mup); free(S);
    return Sum;
}
#endif // USE_GPU

// ============================================================================
// LargeNonFree — Loop 2: factorized partial sums
// ============================================================================

static Int128 largeNonFree(Int128 x, long v, long u, int ntasks, bool profile, Int64 sarrCapBytes) {
#ifdef USE_GPU
    // 64-bit only (the GPU FacToSumMu path); fall back to CPU otherwise.
    if (gpu::usePipeline() && !gpu::useOverlap() && gpu::numDevices() > 0
        && (uI)x + u <= UINT64_MAX)
        return largeNonFreePipelined(x, v, u, ntasks, profile, sarrCapBytes);
#endif
    timeval tStart, tEnd;
    double tSieve = 0, tSarr = 0;

    long n0 = u + 1;
    long r0 = (long)(x / (u + 1)) + 1;
    long Delta = isqrt128(iMax((Int128)u, x / v)) + 1;
    long bigDelta = ntasks * (Delta + 1);
    // Cap bigDelta so SArr working arrays stay under sarrCapBytes (default 12 GB).
    // S(8B) + fun(16B) + sqfprod(8B) = 32 bytes per entry.
    // When capped, reduce ntasks so sArr's j*Delta indexing stays in bounds.
    {
        long maxBigDelta = (long)(sarrCapBytes / 32);
        if (bigDelta > maxBigDelta) {
            bigDelta = maxBigDelta;
            ntasks = (int)(bigDelta / (Delta + 1));
            if (ntasks < 1) ntasks = 1;
            bigDelta = (long)ntasks * (Delta + 1);
        }
    }
    long safeDelta = isqrt128(iMax((Int128)u, x / v + bigDelta)) + 1;

    short* isprime = (short*)calloc(safeDelta + 1, sizeof(short));
    Int8* mup = (Int8*)malloc((Delta + 1) * sizeof(Int8));
    long* S = (long*)malloc(bigDelta * sizeof(long));

    // For the GPU FacToSumMu path, allocate fun/sqfprod as engine-owned shared
    // buffers (zero-copy on a single unified GPU); otherwise plain heap.
    bool sarrShared = false;
    PrimFact* sarrFun = nullptr;
    ulong* sarrSqfprod = nullptr;
#ifdef USE_GPU
    if (gpu::useFacsum() && !gpu::useOverlap() && ((uI)x <= (uI)(ulong)-1) && gpu::numDevices() > 0) {
        sarrFun = (PrimFact*)gpu::sharedAlloc(bigDelta * sizeof(PrimFact));
        sarrSqfprod = (ulong*)gpu::sharedAlloc(bigDelta * sizeof(ulong));
        sarrShared = (sarrFun && sarrSqfprod);
        if (!sarrShared) {
            if (sarrFun) { gpu::sharedFree(sarrFun); sarrFun = nullptr; }
            if (sarrSqfprod) { gpu::sharedFree(sarrSqfprod); sarrSqfprod = nullptr; }
        }
    }
#endif
    if (!sarrFun)     sarrFun     = (PrimFact*)malloc(bigDelta * sizeof(PrimFact));
    if (!sarrSqfprod) sarrSqfprod = (ulong*)malloc(bigDelta * sizeof(ulong));
    Int128* sarrOff = (Int128*)malloc((ntasks + 1) * sizeof(Int128));

    if (!isprime || !mup || !S || !sarrFun || !sarrSqfprod || !sarrOff) {
        std::fprintf(stderr, "largeNonFree: allocation failed\n");
        std::abort();
    }

    fillIsPrime(isprime, safeDelta + 1);
    initFactStencil(isprime);

    START_PROFILE();
    sArr(S, isprime, x, r0, Delta, bigDelta, 1, sarrFun, sarrSqfprod, sarrOff, ntasks, profile);
    END_PROFILE(tSarr);

    Int128 Sum = 0, sig = 0;

    {
        long nThresh = (long)(x / ((Int128)r0 + bigDelta));
        Int8 muN;

        // Quotient predictor for x/n (n decreasing)
        const bool use64 = (uI)x + u <= UINT64_MAX;
        ulong lxLnf = use64 ? (ulong)x : 0;
        long qCur  = use64 ? (long)(lxLnf / (ulong)u) : (long)(x / u);
        long qPrev = use64 ? (long)(lxLnf / (ulong)(u + 1)) : (long)(x / (u + 1));
        long qEst;

        for (long n = u; n > v; n--) {
            if (n < n0) {
                n0 = n0 - (Delta + 1);
                if (n0 < 1) n0 = 1;
                START_PROFILE();
                fillMuBlock(mup, isprime, n0, Delta + 1);
                END_PROFILE(tSieve);
            }

            while (n <= nThresh) {
                r0 += bigDelta;
                START_PROFILE();
                sArr(S, isprime, x, r0, Delta, bigDelta, sarrOff[ntasks],
                     sarrFun, sarrSqfprod, sarrOff, ntasks, profile);
                END_PROFILE(tSarr);
                nThresh = (long)(x / ((Int128)r0 + bigDelta));
            }

            // Predict floor(x/n)
            qEst = 2 * qCur - qPrev;
            if (use64) {
                ulong mul = (ulong)qEst * (ulong)n;
                if (__builtin_expect(mul <= lxLnf, 1)) {
                    if (__builtin_expect(mul + (ulong)n <= lxLnf, 0))
                        do { qEst++; mul += (ulong)n; } while (mul + (ulong)n <= lxLnf);
                } else {
                    do { qEst--; mul -= (ulong)n; } while (mul > lxLnf);
                }
            } else {
                Int128 mul = (Int128)qEst * n;
                if (__builtin_expect(mul <= x, 1)) {
                    if (__builtin_expect(mul + n <= x, 0))
                        do { qEst++; mul += n; } while (mul + n <= x);
                } else {
                    do { qEst--; mul -= n; } while (mul > x);
                }
            }
            qPrev = qCur;
            qCur = qEst;

            muN = mup[n - n0];
            if (muN) {
                long xn = qEst;
                Int128 mu_quot = muN * (xn / n);
                sig += mu_quot;
                // Global S value = per-task offset + task-local Int64 prefix
                const long idx = xn - r0;
                Sum += muN * mu_quot
                     + 2 * muN * (-sig + (sarrOff[idx / (Delta + 1)] + (Int128)S[idx]));
            }
        }
    }

    if (profile) {
        double tTotal = tSieve + tSarr;
        printf("  LargeNonFree breakdown:\n");
        printf("        fillMuBlock: %10.6f  %6.2f%%\n", tSieve, tTotal > 0 ? 100.0 * tSieve / tTotal : 0);
        printf("               SArr: %10.6f  %6.2f%%\n", tSarr, tTotal > 0 ? 100.0 * tSarr / tTotal : 0);
        double tSarrTotal = sarrFactblock + sarrFacToSum + sarrOffset;
        printf("    SArr breakdown:\n");
        printf("      fillFactBlock: %10.6f  %6.2f%%\n", sarrFactblock, tSarrTotal > 0 ? 100.0 * sarrFactblock / tSarrTotal : 0);
        printf("        FacToSumMu : %10.6f  %6.2f%%\n", sarrFacToSum, tSarrTotal > 0 ? 100.0 * sarrFacToSum / tSarrTotal : 0);
        printf("            offset : %10.6f  %6.2f%%\n", sarrOffset, tSarrTotal > 0 ? 100.0 * sarrOffset / tSarrTotal : 0);
        sarrFactblock = sarrFacToSum = sarrOffset = 0;
    }

#ifdef USE_GPU
    if (sarrShared) { gpu::sharedFree(sarrFun); gpu::sharedFree(sarrSqfprod); }
    else            { free(sarrFun); free(sarrSqfprod); }
#else
    free(sarrFun); free(sarrSqfprod);
#endif
    free(sarrOff);
    free(isprime); free(mup); free(S);
    return Sum;
}

} // anonymous namespace

// ============================================================================
// Public entry point
// ============================================================================

Int64 MertensHT(Int128 x, bool profile, double vdiv, Int64 paramC, Int64 paramD, Int64 ntasksMul, Int64 sarrCapBytes) {
    timeval t0, t1, t2, t3;

    int ntasks;
#pragma omp parallel
    {
        if (omp_get_thread_num() == 0)
            ntasks = omp_get_num_threads();
    }
    ntasks *= ntasksMul;

    long u = isqrt128(x);

    // v ~ x^{2/5} / vdiv: fifth root, then square. v is a tuning knob, so the
    // small difference from an exact floor((x^2)^{1/5}) does not matter.
    long t = i5rtLong(x);
    long v = (long)(t * t / vdiv);

    if (profile) {
        printf("v = %ld, u = %ld (vdiv=%.2f, C=%lld, D=%lld, ntasks=%d)\n",
               v, u, vdiv, (long long)paramC, (long long)paramD, ntasks);
    }

#ifdef USE_GPU
    // Overlap mode: LargeFree and LargeNonFree are independent, so run LargeFree
    // (which offloads its brute double-sums to the GPU) on a helper thread while
    // LargeNonFree drives the CPU. The GPU brute work is hidden under the CPU
    // bottleneck — additive capacity, so it wins even when the GPU is slower
    // per-op. Standalone mode: don't combine with FACSUM/PIPELINE (both would
    // drive the GPU from two threads).
    if (gpu::useOverlap() && gpu::numDevices() > 0 && ((uI)x <= (uI)(ulong)-1)) {
        getDayTime(t0);
        Int128 Bu = bruteM(u);
        getDayTime(t1);

        Int128 LF = 0, LNF = 0;
        std::thread lfThread([&] { LF = largeFree(x, v, false, paramC, paramD); });
        LNF = largeNonFree(x, v, u, ntasks, false, sarrCapBytes);
        lfThread.join();
        getDayTime(t3);

        if (profile) {
            printf("------------- Profile (OVERLAP) --------------\n");
            printf("              BruteM: %10.6f\n", getDuration(t0, t1));
            printf("  LargeFree(GPU) || LargeNonFree(CPU): %10.6f\n", getDuration(t1, t3));
            printf("               Total: %10.6f\n", getDuration(t0, t3));
            printf("----------------------------------------------\n");
        }
        return (Int64)(2 * Bu - LNF - LF);
    }
#endif

    getDayTime(t0);
    Int128 Bu = bruteM(u);
    getDayTime(t1);

    Int128 LF = largeFree(x, v, profile, paramC, paramD);
    getDayTime(t2);

    Int128 LNF = largeNonFree(x, v, u, ntasks, profile, sarrCapBytes);
    getDayTime(t3);

    if (profile) {
        double tBruteM       = getDuration(t0, t1);
        double tLargeFree    = getDuration(t1, t2);
        double tLargeNonFree = getDuration(t2, t3);
        double tTotal        = getDuration(t0, t3);

        printf("------------- Profile --------------\n");
        printf("       BruteM: %10.6f  %6.2f%%\n", tBruteM, 100.0 * tBruteM / tTotal);
        printf("    LargeFree: %10.6f  %6.2f%%\n", tLargeFree, 100.0 * tLargeFree / tTotal);
        printf(" LargeNonFree: %10.6f  %6.2f%%\n", tLargeNonFree, 100.0 * tLargeNonFree / tTotal);
        printf("------------------------------------\n");
        printf("        Total: %10.6f\n", tTotal);
        printf("------------------------------------\n");
    }

    return (Int64)(2 * Bu - LNF - LF);
}
