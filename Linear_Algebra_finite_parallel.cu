// =====================================================================================================
//  Diagonalization over F_p: the Spectral algorithm and three baselines
//
//    matrix_diagonalize_spectral(A, R, &times)            Spectral algorithm of the paper
//    matrix_diagonalize_baseline(A, R, use_gpu, &times)   standard Hessenberg-Krylov pipeline
//    matrix_diagonalize_kg(A, R, use_gpu, &times)         Keller-Gehrig: Krylov with matrix products
//    matrix_diagonalize_bkg(A, R, use_gpu, &times)        block Keller-Gehrig: block Krylov, block companion form
//    A: n x n (vector<vector<long long>>); R (BlFlatOut): S as one flat row-major uint32 buffer and the eigenvalues lam,
//    S^{-1} A S = diag(lam).
//    main(): self-tests, then EX_BASELINE (all methods on identical matrices) for each prime
//
//  All methods use the same primitives (exact modular products on INT8 tensor cores with the cheapest
//  scheme for the prime, blocked row reduction with tensor-core trailing updates, blocked Hessenberg-Krylov
//  pipeline, Keller-Gehrig, AVX-512/AVX2 CPU kernels)
//  and the same rule for what runs on the GPU (g_bl_policy); matrices stay on the GPU between operations.
//  Requires CUDA 12 and oneTBB; cuBLAS for the tensor-core products (set BL_USE_TENSOR_GEMM to 0
//  to build without cuBLAS, products then use the CUDA-core kernel).
// =====================================================================================================
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstdarg>
#include <chrono>
#include <random>
#include <string>
#include <vector>
#include <unordered_set>
#include <map>
#include <algorithm>
#include <numeric>
#include <atomic>
#include <mutex>
#include <thread>
#include <functional>
#include <memory>
#include <limits>
#include <stdexcept>
#include <exception>
#include <iterator>
#include <type_traits>
#include <cstring>
#include <cmath>
#include <climits>
#ifdef _MSC_VER
#include <intrin.h>
#endif
#ifdef _WIN32
#include <direct.h>
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>                  // LoadLibrary / GetProcAddress for NVML (experiment harness: GPU state)
#else
#include <sys/stat.h>
#include <dlfcn.h>
#endif

#include <cuda_runtime.h>
#ifndef BL_USE_TENSOR_GEMM
#define BL_USE_TENSOR_GEMM 1
#endif
#if BL_USE_TENSOR_GEMM
#include <cublas_v2.h>
#ifdef _MSC_VER
#pragma comment(lib, "cublas.lib")
#endif
#endif

#include <tbb/parallel_for.h>
#include <tbb/blocked_range.h>
#include <tbb/task_group.h>
#include <tbb/global_control.h>
#include <tbb/task_arena.h>

using namespace std;

long long MOD = 653659;                               // prime below 2^31, set in main
unsigned long long MOD_magic = (~0ULL) / 653659ULL;   // floor((2^64 - 1) / MOD), used by the kernels below

// =====================================================================================================
//  Random numbers (the test-matrix generator is in the experiment section)
// =====================================================================================================

// Each thread has its own generator, seeded from the clock; get_rand_reseed makes the calling thread's sequence
// reproducible (the experiment's --seed), get_rand_reseed(0) returns it to a clock seed.
inline mt19937& get_rand_engine() {
    static std::atomic<int> seed_counter{ 1 };
    thread_local mt19937 rng(
        (unsigned)(std::chrono::steady_clock::now().time_since_epoch().count() +
            (seed_counter.fetch_add(1, std::memory_order_relaxed) * 19937))
    );
    return rng;
}

inline long long get_rand(long long mod) {
    uniform_int_distribution<long long> dist(0, mod - 1);
    return dist(get_rand_engine());
}

inline void get_rand_reseed(unsigned long long seed) {
    if (seed == 0) seed = (unsigned long long)std::chrono::steady_clock::now().time_since_epoch().count();
    std::seed_seq sq{ (unsigned)seed, (unsigned)(seed >> 32) };
    get_rand_engine().seed(sq);
}


// =====================================================================================================
//  Modular arithmetic shared by host and device code (p < 2^31, residues stored as 32-bit values)
// =====================================================================================================
__host__ __device__ inline unsigned long long bl_mulhi64(unsigned long long a, unsigned long long b) {
#ifdef __CUDA_ARCH__
    return __umul64hi(a, b);
#else
    return __umulh(a, b);
#endif
}

// v mod p for any 64-bit v (magic = floor((2^64-1)/p)); one correction step is always enough.
__host__ __device__ inline unsigned long long bl_red64(unsigned long long v, unsigned long long p, unsigned long long magic) {
    const unsigned long long q = bl_mulhi64(v, magic);
    const unsigned long long r = v - q * p;
    return r >= p ? r - p : r;
}

// a^{-1} mod p for 0 < a < p (p prime): binary extended Euclid, no divisions (fast on the GPU too).
__host__ __device__ inline unsigned bl_inv_mod(unsigned a, unsigned p) {
    if (p == 2u) return 1u;
    unsigned u = a, v = p, x1 = 1u, x2 = 0u;
    while (u != 1u && v != 1u) {
        while (!(u & 1u)) { u >>= 1; x1 = (x1 & 1u) ? (x1 + p) >> 1 : x1 >> 1; }
        while (!(v & 1u)) { v >>= 1; x2 = (x2 & 1u) ? (x2 + p) >> 1 : x2 >> 1; }
        if (u >= v) { u -= v; x1 = x1 >= x2 ? x1 - x2 : x1 + p - x2; }
        else { v -= u; x2 = x2 >= x1 ? x2 - x1 : x2 + p - x1; }
    }
    return u == 1u ? x1 : x2;
}

// Number of 7-bit limbs for entries in [0, p): ceil(bitlen(p-1) / 7), at least 1.
__host__ __device__ inline int bl_limb_count(unsigned long long p) {
    int bits = 0;
    for (unsigned long long v = p - 1; v; v >>= 1) ++bits;
    return bits ? (bits + 6) / 7 : 1;
}


// =====================================================================================================
//  CPU kernels for arithmetic mod p (p < 2^31): AVX-512, AVX2 or scalar code, chosen at run time.
//    axpy    dst = src + a x                    row operations (eliminations, polynomial division)
//    vmulm   dst = x * y                         elementwise, y given in Montgomery form
//    dot     sum_j a_j b_j                       matrix-vector products
//    vecmat  out (=, +=, -=) sum_t c_t X[t,:]    row combinations (recurrences, back-substitution)
//    gemm    C (=, +=, -=) A B                   packed register-blocked micro-kernel
//  Products of residues are summed in 64-bit lanes and folded, v -> (v >> 32) (2^32 mod p) + (v mod 2^32),
//  before they can overflow; lanes are reduced with two Montgomery steps (R = 2^32). Exact for all p < 2^31.
//  Results are identical for every instruction set (the self-tests compare them).
// =====================================================================================================
#if !defined(__CUDA_ARCH__) && (defined(__x86_64__) || defined(_M_X64))
#define BL_X86 1
#include <immintrin.h>
#if defined(_MSC_VER) && !defined(__clang__)
#define BL_TGT_AVX2
#define BL_TGT_AVX512
#else
#define BL_TGT_AVX2 __attribute__((target("avx2")))
#define BL_TGT_AVX512 __attribute__((target("avx512f,avx512bw,avx512dq,avx512vl,avx2")))
#endif
#else
#define BL_X86 0
#endif

namespace BL {

    typedef unsigned int u32;
    typedef unsigned long long u64;

    enum { SIMD_SCALAR = 0, SIMD_AVX2 = 1, SIMD_AVX512 = 2 };

    inline int simd_detect() {
#if BL_X86
#if defined(_MSC_VER) && !defined(__clang__)
        int r[4];
        __cpuid(r, 0);
        const int maxleaf = r[0];
        __cpuidex(r, 1, 0);
        if (!((r[2] >> 27) & 1) || !((r[2] >> 28) & 1) || maxleaf < 7) return SIMD_SCALAR;   // OSXSAVE, AVX
        const unsigned long long xcr0 = _xgetbv(0);
        if ((xcr0 & 6) != 6) return SIMD_SCALAR;
        __cpuidex(r, 7, 0);
        const bool avx2 = (r[1] >> 5) & 1;
        const bool avx512 = ((r[1] >> 16) & 1) && ((r[1] >> 17) & 1) && ((r[1] >> 30) & 1) && ((r[1] >> 31) & 1);
        if (avx512 && (xcr0 & 0xE6) == 0xE6) return SIMD_AVX512;
        return avx2 ? SIMD_AVX2 : SIMD_SCALAR;
#else
        __builtin_cpu_init();
        if (__builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw") && __builtin_cpu_supports("avx512dq") &&
            __builtin_cpu_supports("avx512vl")) return SIMD_AVX512;
        return __builtin_cpu_supports("avx2") ? SIMD_AVX2 : SIMD_SCALAR;
#endif
#else
        return SIMD_SCALAR;
#endif
    }

    static std::atomic<int> g_simd_level{ -1 };   // -1 = detect on first use; the self-tests may lower it
    inline int simd_level() {
        int l = g_simd_level.load(std::memory_order_relaxed);
        if (l < 0) { l = simd_detect(); g_simd_level.store(l); }
        return l;
    }
    inline const char* simd_name(int l) { return l == SIMD_AVX512 ? "AVX-512" : l == SIMD_AVX2 ? "AVX2" : "scalar"; }

    // Constants of the CPU kernels for one prime p.
    struct ModC {
        u32 p = 2, pinv = 0, r2 = 0, c32 = 0;   // pinv = -p^{-1} mod 2^32, r2 = 2^64 mod p, c32 = 2^32 mod p
        u64 magic = 0, fold_k = 1;              // fold_k = products per 64-bit lane between two folds
        bool odd = false;                       // the vector kernels need an odd p (Montgomery)
        ModC() {}
        explicit ModC(u64 mod) {
            p = (u32)mod;
            magic = ~0ULL / mod;
            odd = (mod & 1ULL) != 0;
            c32 = (u32)((1ULL << 32) % mod);
            r2 = (u32)(((u64)c32 * c32) % mod);
            if (odd) {
                u32 inv = 1u;
                for (int i = 0; i < 5; ++i) inv *= 2u - p * inv;
                pinv = 0u - inv;
            }
            const u64 sq = (mod - 1) * (mod - 1);
            const u64 room = ~0ULL - ((mod + 1) << 32);
            fold_k = sq ? room / sq : (1ULL << 20);
            if (fold_k > (1ULL << 20)) fold_k = 1ULL << 20;
            if (fold_k < 1) fold_k = 1;
        }
        inline u64 red(u64 v) const { return bl_red64(v, p, magic); }
        inline u32 mont(u32 a) const { return odd ? (u32)red((u64)a << 32) : a; }   // a R mod p (p = 2: a)
        inline int level() const { return odd ? simd_level() : SIMD_SCALAR; }
    };

    // ---------------------------------------------------------------- scalar reference code
    inline void axpy_scalar(const ModC& M, u32* dst, const u32* src, const u32* x, u32 a, int len) {
        for (int j = 0; j < len; ++j) dst[j] = (u32)M.red((src ? (u64)src[j] : 0ULL) + (u64)a * x[j]);
    }
    inline u32 dot_scalar(const ModC& M, const u32* a, const u32* b, int len) {
        u64 s = 0, cnt = 0;
        for (int j = 0; j < len; ++j) {
            s += (u64)a[j] * b[j];
            if (++cnt == M.fold_k) { s = (s >> 32) * M.c32 + (s & 0xffffffffULL); cnt = 0; }
        }
        return (u32)M.red(s);
    }
    inline u32 combine_scalar(const ModC& M, u32 c, u32 r, int mode) {
        if (mode == 0) return r;
        if (mode == 1) { const u32 s = c + r; return s >= M.p ? s - M.p : s; }
        return c >= r ? c - r : c + M.p - r;
    }

#if BL_X86
    // ---------------------------------------------------------------- AVX-512
    struct K512 { __m512i p, pinv, r2, c32, lo32; };
    BL_TGT_AVX512 static inline K512 k512(const ModC& M) {
        K512 k;
        k.p = _mm512_set1_epi32((int)M.p);
        k.pinv = _mm512_set1_epi32((int)M.pinv);
        k.r2 = _mm512_set1_epi32((int)M.r2);
        k.c32 = _mm512_set1_epi32((int)M.c32);
        k.lo32 = _mm512_set1_epi64(0xffffffffLL);
        return k;
    }
    BL_TGT_AVX512 static inline __m512i fold512(__m512i v, const K512& k) {
        return _mm512_add_epi64(_mm512_mul_epu32(_mm512_srli_epi64(v, 32), k.c32), _mm512_and_si512(v, k.lo32));
    }
    // v < p 2^32 in each 64-bit lane -> v 2^-32 mod p in [0, p) (low 32 bits, high bits zero)
    BL_TGT_AVX512 static inline __m512i redc512(__m512i v, const K512& k) {
        const __m512i m = _mm512_mul_epu32(v, k.pinv);
        const __m512i u = _mm512_srli_epi64(_mm512_add_epi64(v, _mm512_mul_epu32(m, k.p)), 32);
        return _mm512_min_epu32(u, _mm512_sub_epi32(u, k.p));
    }
    BL_TGT_AVX512 static inline __m512i reduce512(__m512i v, const K512& k) {      // any lanes -> [0, p)
        const __m512i t = redc512(fold512(v, k), k);
        return redc512(_mm512_mul_epu32(t, k.r2), k);
    }
    BL_TGT_AVX512 static inline __m512i combine512(__m512i c, __m512i r, int mode, const K512& k) {
        if (mode == 0) return r;
        if (mode == 1) { const __m512i s = _mm512_add_epi32(c, r); return _mm512_min_epu32(s, _mm512_sub_epi32(s, k.p)); }
        const __m512i s = _mm512_sub_epi32(c, r);
        return _mm512_min_epu32(s, _mm512_add_epi32(s, k.p));
    }
    // x a for 16 residues x (a in Montgomery form, broadcast): result in [0, p) as 16 u32
    BL_TGT_AVX512 static inline __m512i mulm512(__m512i x, __m512i am, const K512& k) {
        const __m512i te = _mm512_mul_epu32(x, am), to = _mm512_mul_epu32(_mm512_srli_epi64(x, 32), _mm512_srli_epi64(am, 32));
        const __m512i me = _mm512_mul_epu32(te, k.pinv), mo = _mm512_mul_epu32(to, k.pinv);
        const __m512i ue = _mm512_srli_epi64(_mm512_add_epi64(te, _mm512_mul_epu32(me, k.p)), 32);
        const __m512i uo = _mm512_add_epi64(to, _mm512_mul_epu32(mo, k.p));
        const __m512i u = _mm512_mask_blend_epi32((__mmask16)0xAAAA, ue, uo);
        return _mm512_min_epu32(u, _mm512_sub_epi32(u, k.p));
    }

    BL_TGT_AVX512 static void axpy512(const ModC& M, u32* dst, const u32* src, const u32* x, u32 a, int len) {
        const K512 k = k512(M);
        const __m512i am = _mm512_set1_epi32((int)M.mont(a));
        int j = 0;
        for (; j + 16 <= len; j += 16) {
            __m512i s = mulm512(_mm512_loadu_si512((const void*)(x + j)), am, k);
            if (src) s = combine512(_mm512_loadu_si512((const void*)(src + j)), s, 1, k);
            _mm512_storeu_si512((void*)(dst + j), s);
        }
        if (j < len) {
            const __mmask16 mk = (__mmask16)((1u << (len - j)) - 1u);
            __m512i s = mulm512(_mm512_maskz_loadu_epi32(mk, x + j), am, k);
            if (src) s = combine512(_mm512_maskz_loadu_epi32(mk, src + j), s, 1, k);
            _mm512_mask_storeu_epi32(dst + j, mk, s);
        }
    }
    BL_TGT_AVX512 static void vmulm512(const ModC& M, u32* dst, const u32* x, const u32* ym, int len) {
        const K512 k = k512(M);
        int j = 0;
        for (; j + 16 <= len; j += 16)
            _mm512_storeu_si512((void*)(dst + j), mulm512(_mm512_loadu_si512((const void*)(x + j)), _mm512_loadu_si512((const void*)(ym + j)), k));
        if (j < len) {
            const __mmask16 mk = (__mmask16)((1u << (len - j)) - 1u);
            _mm512_mask_storeu_epi32(dst + j, mk, mulm512(_mm512_maskz_loadu_epi32(mk, x + j), _mm512_maskz_loadu_epi32(mk, ym + j), k));
        }
    }
    BL_TGT_AVX512 static u32 dot512(const ModC& M, const u32* a, const u32* b, int len) {
        const K512 k = k512(M);
        __m512i e = _mm512_setzero_si512(), o = _mm512_setzero_si512();
        u64 cnt = 0;
        int j = 0;
        for (; j + 16 <= len; j += 16) {
            const __m512i av = _mm512_loadu_si512((const void*)(a + j)), bv = _mm512_loadu_si512((const void*)(b + j));
            e = _mm512_add_epi64(e, _mm512_mul_epu32(av, bv));
            o = _mm512_add_epi64(o, _mm512_mul_epu32(_mm512_srli_epi64(av, 32), _mm512_srli_epi64(bv, 32)));
            if (++cnt == M.fold_k) { e = fold512(e, k); o = fold512(o, k); cnt = 0; }
        }
        if (j < len) {
            const __mmask16 mk = (__mmask16)((1u << (len - j)) - 1u);
            const __m512i av = _mm512_maskz_loadu_epi32(mk, a + j), bv = _mm512_maskz_loadu_epi32(mk, b + j);
            e = _mm512_add_epi64(e, _mm512_mul_epu32(av, bv));
            o = _mm512_add_epi64(o, _mm512_mul_epu32(_mm512_srli_epi64(av, 32), _mm512_srli_epi64(bv, 32)));
        }
        const __m512i r = _mm512_add_epi64(reduce512(e, k), reduce512(o, k));   // 8 lanes < 2p
        alignas(64) u64 l[8];
        _mm512_store_si512((void*)l, r);
        u64 s = 0;
        for (int i = 0; i < 8; ++i) s += l[i];
        return (u32)M.red(s);
    }
    // out[c] (mode) sum_t coef[t] X[t ldx + c],  c < ncols
    BL_TGT_AVX512 static void vecmat512(const ModC& M, int nt, const u32* coef, const u32* X, size_t ldx, int ncols, u32* out, int mode) {
        const K512 k = k512(M);
        for (int c = 0; c < ncols; c += 32) {
            const int w0 = std::min(16, ncols - c), w1 = std::min(16, std::max(0, ncols - c - 16));
            const __mmask16 m0 = (__mmask16)(w0 == 16 ? 0xFFFFu : (1u << w0) - 1u), m1 = (__mmask16)(w1 == 16 ? 0xFFFFu : (1u << w1) - 1u);
            __m512i e0 = _mm512_setzero_si512(), o0 = e0, e1 = e0, o1 = e0;
            u64 cnt = 0;
            for (int t = 0; t < nt; ++t) {
                const __m512i av = _mm512_set1_epi32((int)coef[t]);
                const u32* xr = X + (size_t)t * ldx + c;
                const __m512i x0 = _mm512_maskz_loadu_epi32(m0, xr), x1 = _mm512_maskz_loadu_epi32(m1, xr + 16);
                e0 = _mm512_add_epi64(e0, _mm512_mul_epu32(av, x0));
                o0 = _mm512_add_epi64(o0, _mm512_mul_epu32(av, _mm512_srli_epi64(x0, 32)));
                e1 = _mm512_add_epi64(e1, _mm512_mul_epu32(av, x1));
                o1 = _mm512_add_epi64(o1, _mm512_mul_epu32(av, _mm512_srli_epi64(x1, 32)));
                if (++cnt == M.fold_k) { e0 = fold512(e0, k); o0 = fold512(o0, k); e1 = fold512(e1, k); o1 = fold512(o1, k); cnt = 0; }
            }
            const __m512i r0 = _mm512_or_si512(reduce512(e0, k), _mm512_slli_epi64(reduce512(o0, k), 32));
            const __m512i r1 = _mm512_or_si512(reduce512(e1, k), _mm512_slli_epi64(reduce512(o1, k), 32));
            _mm512_mask_storeu_epi32(out + c, m0, combine512(_mm512_maskz_loadu_epi32(m0, out + c), r0, mode, k));
            if (w1 > 0) _mm512_mask_storeu_epi32(out + c + 16, m1, combine512(_mm512_maskz_loadu_epi32(m1, out + c + 16), r1, mode, k));
        }
    }
    // Micro-kernel: C[mr x nr] (mode) Ap (8 x kc, k-major) * Bp (kc x 16, k-major); mr <= 8, nr <= 16.
#define BL_MK512_ROW(r) { const __m512i av = _mm512_set1_epi32((int)a[r]); \
    e##r = _mm512_add_epi64(e##r, _mm512_mul_epu32(av, b)); o##r = _mm512_add_epi64(o##r, _mm512_mul_epu32(av, bo)); }
#define BL_MK512_FOLD(r) { e##r = fold512(e##r, k); o##r = fold512(o##r, k); }
#define BL_MK512_OUT(r) if (r < mr) { const __m512i res = _mm512_or_si512(reduce512(e##r, k), _mm512_slli_epi64(reduce512(o##r, k), 32)); \
    u32* cr = C + (size_t)(r) * ldc; _mm512_mask_storeu_epi32(cr, mk, combine512(_mm512_maskz_loadu_epi32(mk, cr), res, mode, k)); }
    BL_TGT_AVX512 static void mk512(const ModC& M, int kc, const u32* Ap, const u32* Bp, u32* C, size_t ldc, int mr, int nr, int mode) {
        const K512 k = k512(M);
        __m512i e0 = _mm512_setzero_si512(), e1 = e0, e2 = e0, e3 = e0, e4 = e0, e5 = e0, e6 = e0, e7 = e0;
        __m512i o0 = e0, o1 = e0, o2 = e0, o3 = e0, o4 = e0, o5 = e0, o6 = e0, o7 = e0;
        int kk = 0;
        while (kk < kc) {
            const int stop = (int)std::min<u64>((u64)kc, (u64)kk + M.fold_k);
            for (; kk < stop; ++kk) {
                const __m512i b = _mm512_loadu_si512((const void*)(Bp + (size_t)kk * 16)), bo = _mm512_srli_epi64(b, 32);
                const u32* a = Ap + (size_t)kk * 8;
                BL_MK512_ROW(0) BL_MK512_ROW(1) BL_MK512_ROW(2) BL_MK512_ROW(3)
                    BL_MK512_ROW(4) BL_MK512_ROW(5) BL_MK512_ROW(6) BL_MK512_ROW(7)
            }
            if (kk < kc) { BL_MK512_FOLD(0) BL_MK512_FOLD(1) BL_MK512_FOLD(2) BL_MK512_FOLD(3) BL_MK512_FOLD(4) BL_MK512_FOLD(5) BL_MK512_FOLD(6) BL_MK512_FOLD(7) }
        }
        const __mmask16 mk = (__mmask16)(nr >= 16 ? 0xFFFFu : (1u << nr) - 1u);
        BL_MK512_OUT(0) BL_MK512_OUT(1) BL_MK512_OUT(2) BL_MK512_OUT(3) BL_MK512_OUT(4) BL_MK512_OUT(5) BL_MK512_OUT(6) BL_MK512_OUT(7)
    }

    // ---------------------------------------------------------------- AVX2
    struct K256 { __m256i p, pinv, r2, c32, lo32; };
    BL_TGT_AVX2 static inline K256 k256(const ModC& M) {
        K256 k;
        k.p = _mm256_set1_epi32((int)M.p);
        k.pinv = _mm256_set1_epi32((int)M.pinv);
        k.r2 = _mm256_set1_epi32((int)M.r2);
        k.c32 = _mm256_set1_epi32((int)M.c32);
        k.lo32 = _mm256_set1_epi64x(0xffffffffLL);
        return k;
    }
    BL_TGT_AVX2 static inline __m256i fold256(__m256i v, const K256& k) {
        return _mm256_add_epi64(_mm256_mul_epu32(_mm256_srli_epi64(v, 32), k.c32), _mm256_and_si256(v, k.lo32));
    }
    BL_TGT_AVX2 static inline __m256i redc256(__m256i v, const K256& k) {
        const __m256i m = _mm256_mul_epu32(v, k.pinv);
        const __m256i u = _mm256_srli_epi64(_mm256_add_epi64(v, _mm256_mul_epu32(m, k.p)), 32);
        return _mm256_min_epu32(u, _mm256_sub_epi32(u, k.p));
    }
    BL_TGT_AVX2 static inline __m256i reduce256(__m256i v, const K256& k) {
        const __m256i t = redc256(fold256(v, k), k);
        return redc256(_mm256_mul_epu32(t, k.r2), k);
    }
    BL_TGT_AVX2 static inline __m256i combine256(__m256i c, __m256i r, int mode, const K256& k) {
        if (mode == 0) return r;
        if (mode == 1) { const __m256i s = _mm256_add_epi32(c, r); return _mm256_min_epu32(s, _mm256_sub_epi32(s, k.p)); }
        const __m256i s = _mm256_sub_epi32(c, r);
        return _mm256_min_epu32(s, _mm256_add_epi32(s, k.p));
    }
    BL_TGT_AVX2 static inline __m256i mulm256(__m256i x, __m256i am, const K256& k) {
        const __m256i te = _mm256_mul_epu32(x, am), to = _mm256_mul_epu32(_mm256_srli_epi64(x, 32), _mm256_srli_epi64(am, 32));
        const __m256i me = _mm256_mul_epu32(te, k.pinv), mo = _mm256_mul_epu32(to, k.pinv);
        const __m256i ue = _mm256_srli_epi64(_mm256_add_epi64(te, _mm256_mul_epu32(me, k.p)), 32);
        const __m256i uo = _mm256_add_epi64(to, _mm256_mul_epu32(mo, k.p));
        const __m256i u = _mm256_blend_epi32(ue, uo, 0xAA);
        return _mm256_min_epu32(u, _mm256_sub_epi32(u, k.p));
    }
    BL_TGT_AVX2 static inline __m256i mask256(int w) {          // first w of 8 lanes active
        const __m256i idx = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
        return _mm256_cmpgt_epi32(_mm256_set1_epi32(w), idx);
    }
    BL_TGT_AVX2 static void axpy256(const ModC& M, u32* dst, const u32* src, const u32* x, u32 a, int len) {
        const K256 k = k256(M);
        const __m256i am = _mm256_set1_epi32((int)M.mont(a));
        int j = 0;
        for (; j + 8 <= len; j += 8) {
            __m256i s = mulm256(_mm256_loadu_si256((const __m256i*)(x + j)), am, k);
            if (src) s = combine256(_mm256_loadu_si256((const __m256i*)(src + j)), s, 1, k);
            _mm256_storeu_si256((__m256i*)(dst + j), s);
        }
        if (j < len) {
            const __m256i mk = mask256(len - j);
            __m256i s = mulm256(_mm256_maskload_epi32((const int*)(x + j), mk), am, k);
            if (src) s = combine256(_mm256_maskload_epi32((const int*)(src + j), mk), s, 1, k);
            _mm256_maskstore_epi32((int*)(dst + j), mk, s);
        }
    }
    BL_TGT_AVX2 static void vmulm256(const ModC& M, u32* dst, const u32* x, const u32* ym, int len) {
        const K256 k = k256(M);
        int j = 0;
        for (; j + 8 <= len; j += 8)
            _mm256_storeu_si256((__m256i*)(dst + j), mulm256(_mm256_loadu_si256((const __m256i*)(x + j)), _mm256_loadu_si256((const __m256i*)(ym + j)), k));
        if (j < len) {
            const __m256i mk = mask256(len - j);
            _mm256_maskstore_epi32((int*)(dst + j), mk, mulm256(_mm256_maskload_epi32((const int*)(x + j), mk), _mm256_maskload_epi32((const int*)(ym + j), mk), k));
        }
    }
    BL_TGT_AVX2 static u32 dot256(const ModC& M, const u32* a, const u32* b, int len) {
        const K256 k = k256(M);
        __m256i e = _mm256_setzero_si256(), o = _mm256_setzero_si256();
        u64 cnt = 0;
        int j = 0;
        for (; j + 8 <= len; j += 8) {
            const __m256i av = _mm256_loadu_si256((const __m256i*)(a + j)), bv = _mm256_loadu_si256((const __m256i*)(b + j));
            e = _mm256_add_epi64(e, _mm256_mul_epu32(av, bv));
            o = _mm256_add_epi64(o, _mm256_mul_epu32(_mm256_srli_epi64(av, 32), _mm256_srli_epi64(bv, 32)));
            if (++cnt == M.fold_k) { e = fold256(e, k); o = fold256(o, k); cnt = 0; }
        }
        const __m256i r = _mm256_add_epi64(reduce256(e, k), reduce256(o, k));
        alignas(32) u64 l[4];
        _mm256_store_si256((__m256i*)l, r);
        u64 s = l[0] + l[1] + l[2] + l[3];
        for (; j < len; ++j) s += M.red((u64)a[j] * b[j]);
        return (u32)M.red(s);
    }
    BL_TGT_AVX2 static void vecmat256(const ModC& M, int nt, const u32* coef, const u32* X, size_t ldx, int ncols, u32* out, int mode) {
        const K256 k = k256(M);
        for (int c = 0; c < ncols; c += 16) {
            const int w0 = std::min(8, ncols - c), w1 = std::min(8, std::max(0, ncols - c - 8));
            const __m256i m0 = mask256(w0), m1 = mask256(w1);
            __m256i e0 = _mm256_setzero_si256(), o0 = e0, e1 = e0, o1 = e0;
            u64 cnt = 0;
            for (int t = 0; t < nt; ++t) {
                const __m256i av = _mm256_set1_epi32((int)coef[t]);
                const u32* xr = X + (size_t)t * ldx + c;
                const __m256i x0 = _mm256_maskload_epi32((const int*)xr, m0), x1 = _mm256_maskload_epi32((const int*)(xr + 8), m1);
                e0 = _mm256_add_epi64(e0, _mm256_mul_epu32(av, x0));
                o0 = _mm256_add_epi64(o0, _mm256_mul_epu32(av, _mm256_srli_epi64(x0, 32)));
                e1 = _mm256_add_epi64(e1, _mm256_mul_epu32(av, x1));
                o1 = _mm256_add_epi64(o1, _mm256_mul_epu32(av, _mm256_srli_epi64(x1, 32)));
                if (++cnt == M.fold_k) { e0 = fold256(e0, k); o0 = fold256(o0, k); e1 = fold256(e1, k); o1 = fold256(o1, k); cnt = 0; }
            }
            const __m256i r0 = _mm256_or_si256(reduce256(e0, k), _mm256_slli_epi64(reduce256(o0, k), 32));
            const __m256i r1 = _mm256_or_si256(reduce256(e1, k), _mm256_slli_epi64(reduce256(o1, k), 32));
            _mm256_maskstore_epi32((int*)(out + c), m0, combine256(_mm256_maskload_epi32((const int*)(out + c), m0), r0, mode, k));
            if (w1 > 0) _mm256_maskstore_epi32((int*)(out + c + 8), m1, combine256(_mm256_maskload_epi32((const int*)(out + c + 8), m1), r1, mode, k));
        }
    }
#define BL_MK256_ROW(r) { const __m256i av = _mm256_set1_epi32((int)a[r]); \
    e##r = _mm256_add_epi64(e##r, _mm256_mul_epu32(av, b)); o##r = _mm256_add_epi64(o##r, _mm256_mul_epu32(av, bo)); }
#define BL_MK256_FOLD(r) { e##r = fold256(e##r, k); o##r = fold256(o##r, k); }
#define BL_MK256_OUT(r) if (r < mr) { const __m256i res = _mm256_or_si256(reduce256(e##r, k), _mm256_slli_epi64(reduce256(o##r, k), 32)); \
    int* cr = (int*)(C + (size_t)(r) * ldc); _mm256_maskstore_epi32(cr, mk, combine256(_mm256_maskload_epi32(cr, mk), res, mode, k)); }
    // Micro-kernel: C[mr x nr] (mode) Ap (6 x kc) * Bp (kc x 8); mr <= 6, nr <= 8.
    BL_TGT_AVX2 static void mk256(const ModC& M, int kc, const u32* Ap, const u32* Bp, u32* C, size_t ldc, int mr, int nr, int mode) {
        const K256 k = k256(M);
        __m256i e0 = _mm256_setzero_si256(), e1 = e0, e2 = e0, e3 = e0, e4 = e0, e5 = e0;
        __m256i o0 = e0, o1 = e0, o2 = e0, o3 = e0, o4 = e0, o5 = e0;
        int kk = 0;
        while (kk < kc) {
            const int stop = (int)std::min<u64>((u64)kc, (u64)kk + M.fold_k);
            for (; kk < stop; ++kk) {
                const __m256i b = _mm256_loadu_si256((const __m256i*)(Bp + (size_t)kk * 8)), bo = _mm256_srli_epi64(b, 32);
                const u32* a = Ap + (size_t)kk * 6;
                BL_MK256_ROW(0) BL_MK256_ROW(1) BL_MK256_ROW(2) BL_MK256_ROW(3) BL_MK256_ROW(4) BL_MK256_ROW(5)
            }
            if (kk < kc) { BL_MK256_FOLD(0) BL_MK256_FOLD(1) BL_MK256_FOLD(2) BL_MK256_FOLD(3) BL_MK256_FOLD(4) BL_MK256_FOLD(5) }
        }
        const __m256i mk = mask256(nr);
        BL_MK256_OUT(0) BL_MK256_OUT(1) BL_MK256_OUT(2) BL_MK256_OUT(3) BL_MK256_OUT(4) BL_MK256_OUT(5)
    }
#endif // BL_X86

    // ---------------------------------------------------------------- scratch buffers
    // Scratch memory that concurrent and nested calls share safely: every call takes its own buffer.
    struct ScratchPool {
        std::mutex m;
        std::vector<std::vector<u32>*> free_list;
        std::vector<u32>* get(size_t n) {
            std::vector<u32>* v = nullptr;
            {
                std::lock_guard<std::mutex> lk(m);
                size_t best = free_list.size();
                for (size_t i = 0; i < free_list.size(); ++i)
                    if (best == free_list.size() || free_list[i]->size() > free_list[best]->size()) best = i;
                if (best < free_list.size()) { v = free_list[best]; free_list.erase(free_list.begin() + (long)best); }
            }
            if (!v) v = new std::vector<u32>();
            if (v->size() < n) v->resize(n);
            return v;
        }
        void put(std::vector<u32>* v) { std::lock_guard<std::mutex> lk(m); free_list.push_back(v); }
        ~ScratchPool() { for (auto* v : free_list) delete v; }
    };
    inline ScratchPool& scratch_pool() { static ScratchPool p; return p; }
    struct Scratch {
        std::vector<u32>* v;
        explicit Scratch(size_t n) : v(scratch_pool().get(n)) {}
        ~Scratch() { scratch_pool().put(v); }
        Scratch(const Scratch&) = delete;
        Scratch& operator=(const Scratch&) = delete;
        u32* data() { return v->data(); }
    };

    // ---------------------------------------------------------------- dispatch
    // dst[j] = src[j] + a x[j] mod p (src may be null = 0; dst may alias src or x)
    inline void axpy(const ModC& M, u32* dst, const u32* src, const u32* x, u32 a, int len) {
        if (len <= 0) return;
        if (len < 16) { axpy_scalar(M, dst, src, x, a, len); return; }
#if BL_X86
        const int l = M.level();
        if (l == SIMD_AVX512) { axpy512(M, dst, src, x, a, len); return; }
        if (l == SIMD_AVX2) { axpy256(M, dst, src, x, a, len); return; }
#endif
        axpy_scalar(M, dst, src, x, a, len);
    }
    // dst[j] = x[j] y[j] mod p with ym[j] = y[j] 2^32 mod p
    inline void vmulm(const ModC& M, u32* dst, const u32* x, const u32* ym, int len) {
        if (len <= 0) return;
#if BL_X86
        const int l = M.level();
        if (l == SIMD_AVX512) { vmulm512(M, dst, x, ym, len); return; }
        if (l == SIMD_AVX2) { vmulm256(M, dst, x, ym, len); return; }
#endif
        for (int j = 0; j < len; ++j) {          // y = ym R^{-1}: x ym R^{-1} by one Montgomery step on 64 bits
            const u64 t = (u64)x[j] * ym[j];
            if (M.odd) {
                const u32 m = (u32)t * M.pinv;
                u64 u = (t + (u64)m * M.p) >> 32;
                dst[j] = (u32)(u >= M.p ? u - M.p : u);
            }
            else dst[j] = (u32)M.red(t);         // p = 2: R = 0 mod 2 is not invertible, ym holds y itself
        }
    }
    inline u32 dot(const ModC& M, const u32* a, const u32* b, int len) {
        if (len <= 0) return 0u;
        if (len < 24) return dot_scalar(M, a, b, len);           // short: the vector setup costs more
#if BL_X86
        const int l = M.level();
        if (l == SIMD_AVX512) return dot512(M, a, b, len);
        if (l == SIMD_AVX2) return dot256(M, a, b, len);
#endif
        return dot_scalar(M, a, b, len);
    }
    // out[c] (mode 0: =, 1: +=, 2: -=) sum_{t < nt} coef[t] X[t ldx + c], c < ncols
    inline void vecmat(const ModC& M, int nt, const u32* coef, const u32* X, size_t ldx, int ncols, u32* out, int mode) {
        if (ncols <= 0) return;
        if (nt <= 0) { if (mode == 0) std::fill(out, out + ncols, 0u); return; }
#if BL_X86
        const int l = M.level();
        if (l == SIMD_AVX512) { vecmat512(M, nt, coef, X, ldx, ncols, out, mode); return; }
        if (l == SIMD_AVX2) { vecmat256(M, nt, coef, X, ldx, ncols, out, mode); return; }
#endif
        u64 acc[64];
        for (int c0 = 0; c0 < ncols; c0 += 64) {
            const int w = std::min(64, ncols - c0);
            std::fill(acc, acc + w, 0ULL);
            u64 cnt = 0;
            for (int t = 0; t < nt; ++t) {
                const u64 a = coef[t];
                const u32* xr = X + (size_t)t * ldx + c0;
                for (int c = 0; c < w; ++c) acc[c] += a * xr[c];
                if (++cnt == M.fold_k) { for (int c = 0; c < w; ++c) acc[c] = (acc[c] >> 32) * M.c32 + (acc[c] & 0xffffffffULL); cnt = 0; }
            }
            for (int c = 0; c < w; ++c) out[c0 + c] = combine_scalar(M, out[c0 + c], (u32)M.red(acc[c]), mode);
        }
    }

    // Scalar product kernel: tiles of 16 rows x 1024 columns with 64-bit accumulators.
    inline void gemm_scalar(const ModC& M, int m, int k, int n, const u32* A, size_t lda, const u32* B, size_t ldb,
        u32* C, size_t ldc, int mode) {
        const int RB = 16, CW = 1024;
        const int nrb = (m + RB - 1) / RB, ncb = (n + CW - 1) / CW;
        auto tile = [&](int t, std::vector<u64>& acc) {
            const int r0 = (t / ncb) * RB, r1 = std::min(m, r0 + RB);
            const int c0 = (t % ncb) * CW, w = std::min(n, c0 + CW) - c0;
            std::fill(acc.begin(), acc.begin() + (size_t)(r1 - r0) * w, 0ULL);
            u64 cnt = 0;
            for (int j = 0; j < k; ++j) {
                const u32* bj = B + (size_t)j * ldb + c0;
                for (int r = r0; r < r1; ++r) {
                    const u64 a = A[(size_t)r * lda + j];
                    if (!a) continue;
                    u64* ar = &acc[(size_t)(r - r0) * w];
                    for (int c = 0; c < w; ++c) ar[c] += a * bj[c];
                }
                if (++cnt == M.fold_k) {
                    for (size_t q = 0; q < (size_t)(r1 - r0) * w; ++q) acc[q] = (acc[q] >> 32) * M.c32 + (acc[q] & 0xffffffffULL);
                    cnt = 0;
                }
            }
            for (int r = r0; r < r1; ++r) {
                const u64* ar = &acc[(size_t)(r - r0) * w];
                u32* cr = C + (size_t)r * ldc + c0;
                for (int c = 0; c < w; ++c) cr[c] = combine_scalar(M, cr[c], (u32)M.red(ar[c]), mode);
            }
            };
        const int nt = nrb * ncb;
        if (nt == 1 || (double)m * k * n < 2e6) {
            std::vector<u64> acc((size_t)RB * std::min(n, CW));
            for (int t = 0; t < nt; ++t) tile(t, acc);
            return;
        }
        tbb::parallel_for(tbb::blocked_range<int>(0, nt, 1), [&](const tbb::blocked_range<int>& br) {
            std::vector<u64> acc((size_t)RB * std::min(n, CW));
            for (int t = br.begin(); t != br.end(); ++t) tile(t, acc);
            });
    }

    // C (m x n) (mode 0: =, 1: +=, 2: -=) A (m x k) B (k x n) mod p; row-major with leading dimensions.
    // B is packed once into k-major panels of NR columns; tasks are tiles of MC rows x NCT columns, each packs
    // its rows of A per depth block of KC and runs the micro-kernel over its panels (C tile stays in cache).
    inline void gemm(const ModC& M, int m, int k, int n, const u32* A, size_t lda, const u32* B, size_t ldb,
        u32* C, size_t ldc, int mode) {
        if (m <= 0 || n <= 0) return;
        if (k <= 0) {
            if (mode == 0) for (int r = 0; r < m; ++r) std::fill(C + (size_t)r * ldc, C + (size_t)r * ldc + n, 0u);
            return;
        }
        const int lvl = M.level();
        if (lvl == SIMD_SCALAR) { gemm_scalar(M, m, k, n, A, lda, B, ldb, C, ldc, mode); return; }
#if BL_X86
        const int MR = lvl == SIMD_AVX512 ? 8 : 6, NR = lvl == SIMD_AVX512 ? 16 : 8;
        const int KC = 256, MC = MR * 16, NCT = NR * 64;
        const int nkb = (k + KC - 1) / KC, npan = (n + NR - 1) / NR;
        const size_t panel = (size_t)KC * NR;                                 // one packed panel of one depth block
        Scratch packB((size_t)nkb * npan * panel);
        u32* PB = packB.data();
        const bool par = (double)m * k * n >= 4e6;
        auto pack_b = [&](int idx) {                                           // idx = kb * npan + panel
            const int kb = idx / npan, pj = idx % npan;
            const int k0 = kb * KC, kc = std::min(KC, k - k0), c0 = pj * NR, w = std::min(NR, n - c0);
            u32* dst = PB + (size_t)idx * panel;
            for (int kk = 0; kk < kc; ++kk) {
                const u32* src = B + (size_t)(k0 + kk) * ldb + c0;
                u32* d = dst + (size_t)kk * NR;
                int c = 0;
                for (; c < w; ++c) d[c] = src[c];
                for (; c < NR; ++c) d[c] = 0u;
            }
            };
        if (par) tbb::parallel_for(tbb::blocked_range<int>(0, nkb * npan, 4), [&](const tbb::blocked_range<int>& r) { for (int i = r.begin(); i != r.end(); ++i) pack_b(i); });
        else for (int i = 0; i < nkb * npan; ++i) pack_b(i);
        const int nrt = (m + MC - 1) / MC, nct = (n + NCT - 1) / NCT;
        auto task = [&](int t) {
            const int r0 = (t / nct) * MC, r1 = std::min(m, r0 + MC);
            const int p0 = (t % nct) * (NCT / NR), p1 = std::min(npan, p0 + NCT / NR);
            thread_local std::vector<u32> packA;
            if (packA.size() < (size_t)MC * KC) packA.resize((size_t)MC * KC);
            u32* PA = packA.data();
            const int nmr = (r1 - r0 + MR - 1) / MR;
            for (int kb = 0; kb < nkb; ++kb) {
                const int k0 = kb * KC, kc = std::min(KC, k - k0);
                for (int ip = 0; ip < nmr; ++ip) {                             // A rows as MR-row panels, k-major
                    u32* d = PA + (size_t)ip * MR * KC;
                    for (int i = 0; i < MR; ++i) {
                        const int r = r0 + ip * MR + i;
                        if (r < r1) { const u32* src = A + (size_t)r * lda + k0; for (int kk = 0; kk < kc; ++kk) d[(size_t)kk * MR + i] = src[kk]; }
                        else for (int kk = 0; kk < kc; ++kk) d[(size_t)kk * MR + i] = 0u;
                    }
                }
                const int md = kb == 0 ? mode : (mode == 2 ? 2 : 1);
                for (int pj = p0; pj < p1; ++pj) {
                    const u32* bp = PB + ((size_t)kb * npan + pj) * panel;
                    const int c0 = pj * NR, nr = std::min(NR, n - c0);
                    for (int ip = 0; ip < nmr; ++ip) {
                        const int rr = r0 + ip * MR, mr = std::min(MR, r1 - rr);
                        u32* cp = C + (size_t)rr * ldc + c0;
                        if (lvl == SIMD_AVX512) mk512(M, kc, PA + (size_t)ip * MR * KC, bp, cp, ldc, mr, nr, md);
                        else mk256(M, kc, PA + (size_t)ip * MR * KC, bp, cp, ldc, mr, nr, md);
                    }
                }
            }
            };
        if (par && nrt * nct > 1) tbb::parallel_for(tbb::blocked_range<int>(0, nrt * nct, 1), [&](const tbb::blocked_range<int>& r) { for (int t = r.begin(); t != r.end(); ++t) task(t); });
        else for (int t = 0; t < nrt * nct; ++t) task(t);
#endif
    }

} // namespace BL


// ---- CPU side: field arithmetic and the CPU versions of all primitives (shared by both methods) ----

namespace BL {

    typedef std::vector<u32> Poly;   // coefficients low -> high, no leading zeros; zero polynomial = empty

    struct Field {
        u64 p, magic, sub63;
        ModC M;                      // constants of the SIMD kernels
        explicit Field(u64 mod) : p(mod), magic(~0ULL / mod), sub63(((1ULL << 63) / mod)* mod), M(mod) {}
        inline u64 red(u64 v) const { return bl_red64(v, p, magic); }
        inline u64 mul(u64 a, u64 b) const { return red(a * b); }
        inline u64 add(u64 a, u64 b) const { const u64 s = a + b; return s >= p ? s - p : s; }
        inline u64 sub(u64 a, u64 b) const { return a >= b ? a - b : a + p - b; }
        inline u64 neg(u64 a) const { return a ? p - a : 0; }
        // s < 2^63 and prod < 2^62 (p < 2^31)  ->  result < 2^63
        inline u64 acc(u64 s, u64 prod) const { s += prod; return s >= (1ULL << 63) ? s - sub63 : s; }
        u64 inv(u64 a) const {
            a %= p;
            if (a == 0) throw std::invalid_argument("attempted to invert 0 mod p");
            return bl_inv_mod((u32)a, (u32)p);
        }
        u64 pw(u64 a, u64 e) const {
            u64 r = 1 % p;
            a %= p;
            for (; e; e >>= 1, a = mul(a, a)) if (e & 1) r = mul(r, a);
            return r;
        }
    };

    template <class Fn>
    inline void pfor(int lo, int hi, int grain, const Fn& fn) {
        if (hi <= lo) return;
        if (hi - lo <= grain) { for (int i = lo; i < hi; ++i) fn(i); return; }
        tbb::parallel_for(tbb::blocked_range<int>(lo, hi, grain), [&](const tbb::blocked_range<int>& r) {
            for (int i = r.begin(); i != r.end(); ++i) fn(i);
            });
    }

    // C (m x n) = A (m x k) B (k x n) mod p, row-major (contiguous).
    inline void matmul_rect_cpu(const Field& F, int m, int k, int n, const u32* A, const u32* B, u32* C) {
        gemm(F.M, m, k, n, A, (size_t)k, B, (size_t)n, C, (size_t)n, 0);
    }

    inline void transpose_rect(int rows, int cols, const u32* A, u32* B) {   // B (cols x rows) = A^T
        const int TB = 64;
        const int nb = (rows + TB - 1) / TB;
        pfor(0, nb, 1, [&](int bi) {
            const int i0 = bi * TB, i1 = std::min(rows, i0 + TB);
            for (int j0 = 0; j0 < cols; j0 += TB) {
                const int j1 = std::min(cols, j0 + TB);
                for (int i = i0; i < i1; ++i)
                    for (int j = j0; j < j1; ++j) B[(size_t)j * rows + i] = A[(size_t)i * cols + j];
            }
            });
    }

    // out = X^e (v x v), left-to-right binary exponentiation (same product sequence as the GPU version).
    // Sliding-window exponentiation chain for e >= 1 with window w: start at X^(2 start + 1), then steps -1 = square,
    // k >= 0 = multiply by X^(2k + 1). products counts squarings, multiplications and (w > 1) the 2^(w-1) products that
    // build X^2 and the odd powers X^3, ..., X^(2^w - 1).
    struct BlPowChain {
        int w = 1, start = 0, products = 0;
        std::vector<int> steps;
    };
    inline BlPowChain bl_pow_chain(u64 e, int w) {
        BlPowChain C;
        C.w = w;
        int i = 63;
        while (!((e >> i) & 1ULL)) --i;
        bool first = true;
        while (i >= 0) {
            if (!((e >> i) & 1ULL)) { C.steps.push_back(-1); --i; continue; }
            int j = std::max(i - w + 1, 0);                  // window bits i..j, ending with a 1
            while (!((e >> j) & 1ULL)) ++j;
            const int val = (int)((e >> j) & ((1ULL << (i - j + 1)) - 1));
            if (first) { C.start = val >> 1; first = false; }
            else {
                for (int t = 0; t <= i - j; ++t) C.steps.push_back(-1);
                C.steps.push_back(val >> 1);
            }
            i = j - 1;
        }
        C.products = (int)C.steps.size() + (w > 1 ? (1 << (w - 1)) : 0);
        return C;
    }
    inline BlPowChain bl_pow_best(u64 e, int wmax) {                  // fewest products, narrowest window on ties
        BlPowChain best = bl_pow_chain(e, 1);
        for (int w = 2; w <= wmax; ++w) {
            BlPowChain c = bl_pow_chain(e, w);
            if (c.products < best.products) best = std::move(c);
        }
        return best;
    }

    // ---- Addition chains for matrix powers ----
    // Value 0 is X (exponent 1); product k makes value k+1 = value op[k].first times value op[k].second (the exponents
    // add). res is the value that is X^e; after prune() it is the last value (or 0 for e = 1).
    struct BlAddChain {
        std::vector<u64> ex{ 1 };
        std::vector<std::pair<int, int>> op;
        int res = 0;
        int products() const { return (int)op.size(); }
        int add(int a, int b) { op.emplace_back(a, b); ex.push_back(ex[(size_t)a] + ex[(size_t)b]); return (int)ex.size() - 1; }
        void prune() {                                          // drop the products res does not depend on
            std::vector<char> need(ex.size(), 0);
            need[(size_t)res] = 1;
            for (int v = res; v >= 1; --v)
                if (need[(size_t)v]) { need[(size_t)op[(size_t)v - 1].first] = 1; need[(size_t)op[(size_t)v - 1].second] = 1; }
            std::vector<int> map(ex.size(), -1);
            BlAddChain C;
            map[0] = 0;
            for (int v = 1; v <= res; ++v)
                if (need[(size_t)v]) map[(size_t)v] = C.add(map[(size_t)op[(size_t)v - 1].first], map[(size_t)op[(size_t)v - 1].second]);
            C.res = map[(size_t)res];
            *this = std::move(C);
        }
    };

    // The sliding-window chain of bl_pow_chain, without its second X^2 when it starts at X (a squaring follows).
    inline BlAddChain bl_chain_window(u64 e, int w) {
        const BlPowChain P = bl_pow_chain(e, w);
        BlAddChain C;
        std::vector<int> odd{ 0 };                               // odd[k]: X^(2k+1)
        int x2 = -1;
        if (w > 1) {
            x2 = C.add(0, 0);
            for (int k = 1; k < (1 << (w - 1)); ++k) odd.push_back(C.add(odd.back(), x2));
        }
        int acc = odd[(size_t)P.start];
        size_t i = 0;
        if (x2 >= 0 && P.start == 0 && !P.steps.empty() && P.steps[0] < 0) { acc = x2; i = 1; }
        for (; i < P.steps.size(); ++i) acc = P.steps[i] < 0 ? C.add(acc, acc) : C.add(acc, odd[(size_t)P.steps[i]]);
        C.res = acc;
        C.prune();
        return C;
    }

    // Shortest ascending addition chain from 1 that contains every target (at most 16 targets), by iterative deepening;
    // empty if the search needs more than node_limit nodes.
    inline std::vector<u64> bl_addseq(std::vector<u64> tg, long long node_limit) {
        std::sort(tg.begin(), tg.end());
        tg.erase(std::unique(tg.begin(), tg.end()), tg.end());
        if (!tg.empty() && tg[0] == 1) tg.erase(tg.begin());
        if (tg.empty()) return { 1 };
        if (tg.size() > 16) return {};
        const u64 mx = tg.back();
        std::vector<u64> ch{ 1 };
        long long nodes = 0;
        std::function<bool(int, unsigned)> dfs = [&](int depth, unsigned need) -> bool {
            if (++nodes > node_limit) return false;
            if (!need) return true;
            if (depth == 0) return false;
            int left = 0, hi = -1;
            for (int t = 0; t < (int)tg.size(); ++t) if (need >> t & 1u) { ++left; hi = t; }
            if (left > depth) return false;
            const u64 top = ch.back();
            if (depth < 64 && (top << depth) < tg[(size_t)hi]) return false;
            std::vector<u64> cand;
            for (size_t a = 0; a < ch.size(); ++a)
                for (size_t b = a; b < ch.size(); ++b) {
                    const u64 s = ch[a] + ch[b];
                    if (s > top && s <= mx) cand.push_back(s);
                }
            std::sort(cand.begin(), cand.end(), std::greater<u64>());
            cand.erase(std::unique(cand.begin(), cand.end()), cand.end());
            for (u64 s : cand) {
                unsigned nn = need;
                for (int t = 0; t < (int)tg.size(); ++t) if (tg[(size_t)t] == s) nn &= ~(1u << t);
                ch.push_back(s);
                if (dfs(depth - 1, nn)) return true;
                ch.pop_back();
                if (nodes > node_limit) return false;
            }
            return false;
        };
        int lb = 0;
        while ((1ULL << lb) < mx) ++lb;
        lb = std::max(lb, (int)tg.size());
        for (int d = lb; d <= lb + 12; ++d) {
            ch.assign(1, 1);
            if (dfs(d, (1u << tg.size()) - 1u)) return ch;
            if (nodes > node_limit) return {};
        }
        return {};
    }

    // Windowed main loop for e over a set of values `seq` (ascending, from 1): it starts at a value of seq that is a
    // prefix of e's bits, then squares once per remaining bit and multiplies by X^t for a window t (an odd value of seq)
    // at the window's last bit; the plan with the fewest products (dynamic programming over the bit positions).
    struct BlWinPlan {
        int cost = -1;                                           // products of the main loop (-1: none)
        u64 start = 0;
        std::vector<std::pair<int, u64>> steps;                  // (squarings, then a product by X^t; t = 0: none)
        std::vector<u64> used() const {                          // the start and the window values
            std::vector<u64> u{ start };
            for (const auto& s : steps) if (s.second) u.push_back(s.second);
            std::sort(u.begin(), u.end());
            u.erase(std::unique(u.begin(), u.end()), u.end());
            return u;
        }
    };
    inline BlWinPlan bl_win_plan(u64 e, const std::vector<u64>& seq) {
        int L = 0;
        while (L < 64 && (e >> L)) ++L;
        int wmax = 0;
        for (u64 t : seq) { int b = 0; while (b < 64 && (t >> b)) ++b; wmax = std::max(wmax, b); }
        auto in = [&](u64 t) { return std::binary_search(seq.begin(), seq.end(), t); };
        const int INF = INT_MAX / 2;
        std::vector<int> dp((size_t)L + 1, INF), from((size_t)L + 1, -1);
        std::vector<u64> wv((size_t)L + 1, 0);                   // window value that reached i (0: a squaring; start: from = -1)
        for (int i = 1; i <= L && i <= wmax; ++i)
            if (in(e >> (L - i))) { dp[(size_t)i] = 0; wv[(size_t)i] = e >> (L - i); }
        for (int i = 1; i <= L; ++i) {
            if (dp[(size_t)i] >= INF) continue;
            if (i < L && !((e >> (L - i - 1)) & 1ULL) && dp[(size_t)i] + 1 < dp[(size_t)i + 1]) {
                dp[(size_t)i + 1] = dp[(size_t)i] + 1; from[(size_t)i + 1] = i; wv[(size_t)i + 1] = 0;
            }
            for (int j = i + 1; j <= L && j - i <= wmax; ++j) {
                const u64 t = (e >> (L - j)) & ((1ULL << (j - i)) - 1ULL);
                if (!(t & 1ULL) || !in(t)) continue;
                const int c = dp[(size_t)i] + (j - i) + 1;
                if (c < dp[(size_t)j]) { dp[(size_t)j] = c; from[(size_t)j] = i; wv[(size_t)j] = t; }
            }
        }
        BlWinPlan P;
        if (L == 0 || dp[(size_t)L] >= INF) return P;
        P.cost = dp[(size_t)L];
        int i = L;
        for (; from[(size_t)i] >= 0; i = from[(size_t)i])
            P.steps.emplace_back(wv[(size_t)i] ? i - from[(size_t)i] : 1, wv[(size_t)i]);
        P.start = wv[(size_t)i];
        std::reverse(P.steps.begin(), P.steps.end());
        return P;
    }
    // The chain of a plan over an addition sequence seq (each value after 1 a sum of two earlier ones).
    inline BlAddChain bl_chain_from(const std::vector<u64>& seq, const BlWinPlan& P) {
        BlAddChain C;
        C.res = -1;
        if (P.cost < 0) return C;
        std::map<u64, int> idx;
        idx[1] = 0;
        for (size_t i = 1; i < seq.size(); ++i) {
            bool ok = false;
            for (size_t a = 0; a < i && !ok; ++a)
                for (size_t b = a; b < i; ++b)
                    if (seq[a] + seq[b] == seq[i]) { idx[seq[i]] = C.add(idx[seq[a]], idx[seq[b]]); ok = true; break; }
            if (!ok) return C;
        }
        int acc = idx.at(P.start);
        for (const auto& s : P.steps) {
            for (int q = 0; q < s.first; ++q) acc = C.add(acc, acc);
            if (s.second) acc = C.add(acc, idx.at(s.second));
        }
        C.res = acc;
        C.prune();
        return C;
    }

    // Buffers a chain needs besides X and the output, run with policy pol: the output holds values that die before the
    // last product (pol 1: any such value when it is free; pol 2: only at an even number of products before the last;
    // pol 0: never). on(k, dst, a, b) is called per product with slots: -1 X, 0 the output, s >= 1 a buffer.
    template <class Fn>
    inline int bl_chain_schedule(const BlAddChain& C, int pol, Fn&& on) {
        const int P = C.products();
        std::vector<int> last(C.ex.size(), -1), slot(C.ex.size(), -2), freel;
        for (int k = 0; k < P; ++k) { last[(size_t)C.op[(size_t)k].first] = k; last[(size_t)C.op[(size_t)k].second] = k; }
        slot[0] = -1;
        int used = 0, out_holder = -1;
        for (int k = 0; k < P; ++k) {
            const int o = k + 1, a = C.op[(size_t)k].first, b = C.op[(size_t)k].second;
            int d;
            if (o == C.res) d = 0;
            else if (pol && out_holder < 0 && last[(size_t)o] < P - 1 && (pol == 1 || (P - 1 - k) % 2 == 0)) { d = 0; out_holder = o; }
            else if (!freel.empty()) { d = freel.back(); freel.pop_back(); }
            else d = ++used;
            slot[(size_t)o] = d;
            on(k, d, slot[(size_t)a], slot[(size_t)b]);
            for (int x : { a, b }) {
                if (x == 0 || last[(size_t)x] != k || slot[(size_t)x] == -2) continue;
                if (slot[(size_t)x] == 0) out_holder = -1;
                else freel.push_back(slot[(size_t)x]);
                slot[(size_t)x] = -2;
            }
        }
        return used;
    }

    // Candidate chains for X^e, sorted by products (then buffers): sliding windows w = 1..5 and windowed chains over the
    // shortest addition sequence of their window values (table of odd values below 2^w, w <= 7, pruned greedily; deep:
    // a longer search for the sequences, for large matrices). Cached per exponent.
    struct BlChainCand { BlAddChain C; int buffers = 0, pol = 0; };
    inline const std::vector<BlChainCand>& bl_chain_candidates(u64 e, bool deep) {
        static std::mutex mtx;
        static std::map<std::pair<u64, bool>, std::vector<BlChainCand>> cache;
        {
            std::lock_guard<std::mutex> lk(mtx);
            auto it = cache.find({ e, deep });
            if (it != cache.end()) return it->second;
        }
        std::vector<BlChainCand> cs;
        auto push = [&](BlAddChain&& C) {
            if (C.res < 0 || C.ex[(size_t)C.res] != e) return;
            BlChainCand c;
            c.buffers = INT_MAX;
            for (int pol = 0; pol < 3; ++pol) {
                const int b = bl_chain_schedule(C, pol, [](int, int, int, int) {});
                if (b < c.buffers) { c.buffers = b; c.pol = pol; }
            }
            c.C = std::move(C);
            cs.push_back(std::move(c));
        };
        for (int w = 1; w <= 5; ++w) push(bl_chain_window(e, w));
        if (e >= 4) {
            auto seq_chain = [&](const std::vector<u64>& win, std::vector<u64>& seq) -> BlAddChain {
                BlAddChain C;
                C.res = -1;
                const BlWinPlan P = bl_win_plan(e, win);         // windows from `win`, then the shortest sequence of
                if (P.cost < 0) return C;                        // the values used and the best plan over all of it
                const std::vector<u64> U = P.used();
                if (U.size() > 12) return C;
                seq = bl_addseq(U, deep ? 200000 : 20000);
                if (seq.empty()) return C;
                return bl_chain_from(seq, bl_win_plan(e, seq));
            };
            for (int w = 2; w <= 7; ++w) {
                std::vector<u64> allowed, seq;
                for (u64 t = 1; t < (1ULL << w); t += 2) allowed.push_back(t);
                for (int round = 0; round < 64; ++round) {
                    BlAddChain C = seq_chain(allowed, seq);
                    if (C.res < 0) break;
                    const int tot = C.products();
                    const std::vector<u64> U = bl_win_plan(e, allowed).used();
                    push(std::move(C));
                    int best = INT_MAX;                          // drop the window value whose removal gives the
                    u64 drop = 0;                                // shortest chain; stop when none is as short
                    for (u64 u : U) {
                        if (u == 1) continue;
                        std::vector<u64> al, s2;
                        for (u64 t : allowed) if (t != u) al.push_back(t);
                        const BlAddChain C2 = seq_chain(al, s2);
                        if (C2.res >= 0 && C2.products() < best) { best = C2.products(); drop = u; }
                    }
                    if (!drop || best > tot) break;
                    allowed.erase(std::find(allowed.begin(), allowed.end(), drop));
                }
            }
        }
        std::sort(cs.begin(), cs.end(), [](const BlChainCand& x, const BlChainCand& y) {
            return x.C.products() != y.C.products() ? x.C.products() < y.C.products() : x.buffers < y.buffers; });
        std::lock_guard<std::mutex> lk(mtx);
        return cache.emplace(std::make_pair(e, deep), std::move(cs)).first->second;
    }
    // The chain with the fewest products that needs at most `buffers` buffers (else the one that needs the fewest).
    inline const BlChainCand& bl_chain_pick(u64 e, int buffers, bool deep) {
        const std::vector<BlChainCand>& cs = bl_chain_candidates(e, deep);
        const BlChainCand* low = &cs.front();
        for (const BlChainCand& c : cs) {
            if (c.buffers <= buffers) return c;
            if (c.buffers < low->buffers) low = &c;
        }
        return *low;
    }

    inline void matpow_cpu(const Field& F, int v, const u32* X, u64 e, u32* out) {
        const size_t nn = (size_t)v * v;
        if (e == 0) {
            std::fill(out, out + nn, 0u);
            for (int i = 0; i < v; ++i) out[(size_t)i * v + i] = 1u;
            return;
        }
        const BlPowChain C = bl_pow_best(e, 4);
        std::vector<std::vector<u32>> odd((size_t)1 << (C.w - 1));
        odd[0].assign(X, X + nn);
        if (C.w > 1) {
            std::vector<u32> X2(nn);
            matmul_rect_cpu(F, v, v, v, X, X, X2.data());
            for (size_t k = 1; k < odd.size(); ++k) {
                odd[k].resize(nn);
                matmul_rect_cpu(F, v, v, v, odd[k - 1].data(), X2.data(), odd[k].data());
            }
        }
        std::vector<u32> R(odd[(size_t)C.start]), T(nn);
        for (int s : C.steps) {
            matmul_rect_cpu(F, v, v, v, R.data(), s < 0 ? R.data() : odd[(size_t)s].data(), T.data());
            R.swap(T);
        }
        std::copy(R.begin(), R.end(), out);
    }

    // In-place reduced row echelon form (Gauss-Jordan, first nonzero row as pivot), row updates with the SIMD
    // kernels. Rows 0..rank-1 become the nonzero RREF rows, the others zero; pc[t] = pivot column of row t.
    inline int rref_cpu(const Field& F, int rows, int cols, u32* M, std::vector<int>& pc) {
        pc.clear();
        std::vector<u32> prow((size_t)std::max(cols, 1));
        int rho = 0;
        for (int c = 0; c < cols && rho < rows; ++c) {
            int piv = -1;
            for (int r = rho; r < rows; ++r) if (M[(size_t)r * cols + c]) { piv = r; break; }
            if (piv < 0) continue;
            u32* Mp = M + (size_t)rho * cols;
            if (piv != rho) std::swap_ranges(Mp, Mp + cols, M + (size_t)piv * cols);
            const u32 inv = (u32)F.inv(Mp[c]);
            axpy(F.M, Mp + c, nullptr, Mp + c, inv, cols - c);
            std::copy(Mp + c, Mp + cols, prow.begin() + c);
            const int grain = std::max(1, 32768 / std::max(1, cols - c));
            pfor(0, rows, grain, [&](int r) {
                if (r == rho) return;
                u32* Mr = M + (size_t)r * cols;
                const u32 mr = Mr[c];
                if (!mr) return;
                axpy(F.M, Mr + c + 1, Mr + c + 1, prow.data() + c + 1, (u32)(F.p - mr), cols - c - 1);
                Mr[c] = 0u;
                });
            pc.push_back(c);
            ++rho;
        }
        return rho;
    }

    // ------------------------------------------------------------------------------------------
    // Hessenberg reduction H = Q^{-1} A Q by Gauss similarity transforms, blocked (as LAPACK's dgehrd, with
    // elementary instead of Householder transforms). Step k: pivot = first nonzero of column k at or below row
    // k+1 (rows/columns k+1 and pivot swapped), multipliers m_i = a_i / a_{k+1} (i > k+1),
    // A <- L^{-1} A L with L = I + m e_{k+1}^T, Q <- Q P L.
    // Panels of BL_HESS_PANEL steps keep the transforms as L = I + V E^T (E = unit columns k0+1..k0+nb) and
    // Y = A V; inside a panel only the current column is formed,
    //    a = L^{-1} (A[:,k] + Y[:,j-1]),  L^{-1} x = x - V T (E^T x),  T = (I + E^T V)^{-1},
    // and one matrix-vector product Y[:,j] = A m_j is needed per step. After the panel the trailing columns
    // get one rank-nb update  A[:, kend:] <- A - V (T E^T A)[:, kend:]  and column kend gets Y'[:, nb-1].
    // The arithmetic is exact, so the result equals the unblocked algorithm bit for bit (and the GPU version).
    // ------------------------------------------------------------------------------------------
    static const int BL_HESS_PANEL = 64;

    // CPU memory traffic: the current column is captured during the previous step's row pass, the finished
    // panel columns are written back row by row at the end of the panel, and Q is accumulated transposed
    // (its updates are rows of Q^T), so no step walks a column of an n x n matrix (except pivot swaps).
    inline void hessenberg_cpu(const Field& F, int n, u32* H, u32* Q) {
        const ModC& M = F.M;
        std::vector<int> perm((size_t)n);
        std::vector<u32> QT((size_t)n * n, 0u);
        for (int i = 0; i < n; ++i) { QT[(size_t)i * n + i] = 1u; perm[(size_t)i] = i; }
        if (n < 3) { std::copy(QT.begin(), QT.end(), Q); return; }
        const int b = BL_HESS_PANEL;
        std::vector<u32> VT((size_t)b * n), YT((size_t)b * n), Tm((size_t)b * b), a((size_t)n), nxt((size_t)n), w((size_t)b),
            yl((size_t)n), pcols((size_t)n * b), Wt, Vr;
        for (int k0 = 0; k0 + 2 < n; k0 += b) {
            const int nb = std::min(b, n - 2 - k0);
            std::fill(VT.begin(), VT.begin() + (size_t)nb * n, 0u);
            std::fill(Tm.begin(), Tm.end(), 0u);
            pfor(0, n, 2048, [&](int i) { nxt[(size_t)i] = H[(size_t)i * n + k0]; });
            for (int j = 0; j < nb; ++j) {
                const int k = k0 + j;
                a.swap(nxt);                                                   // current column k (captured)
                if (j > 0) {
                    axpy(M, a.data(), a.data(), &YT[(size_t)(j - 1) * n], 1u, n);
                    for (int s2 = 0; s2 < j; ++s2) {                            // w = T E^T a
                        u64 acc = 0;
                        for (int l = 0; l <= s2; ++l) acc += F.mul(Tm[(size_t)s2 * b + l], a[(size_t)(k0 + 1 + l)]);
                        w[(size_t)s2] = (u32)F.red(acc);
                    }
                    vecmat(M, j, w.data(), VT.data(), (size_t)n, n, a.data(), 2);   // a -= V w
                }
                int piv = -1;
                for (int i = k + 1; i < n; ++i) if (a[(size_t)i]) { piv = i; break; }
                if (piv > k + 1) {
                    std::swap_ranges(H + (size_t)(k + 1) * n, H + (size_t)(k + 2) * n, H + (size_t)piv * n);
                    for (int r = 0; r < n; ++r) std::swap(H[(size_t)r * n + k + 1], H[(size_t)r * n + piv]);
                    std::swap_ranges(QT.begin() + (size_t)(k + 1) * n, QT.begin() + (size_t)(k + 2) * n, QT.begin() + (size_t)piv * n);
                    std::swap(a[(size_t)k + 1], a[(size_t)piv]);
                    for (int l = 0; l < j; ++l) {
                        std::swap(VT[(size_t)l * n + k + 1], VT[(size_t)l * n + piv]);
                        std::swap(YT[(size_t)l * n + k + 1], YT[(size_t)l * n + piv]);
                    }
                    std::swap(perm[(size_t)k + 1], perm[(size_t)piv]);
                }
                bool any = false;
                if (piv >= 0) for (int i = k + 2; i < n && !any; ++i) any = a[(size_t)i] != 0u;
                u32* vj = &VT[(size_t)j * n];
                u32* yj = &YT[(size_t)j * n];
                if (any) {
                    const u32 inv = (u32)F.inv(a[(size_t)k + 1]);
                    axpy(M, vj + k + 2, nullptr, a.data() + k + 2, inv, n - k - 2);
                }
                for (int i = 0; i < n; ++i) pcols[(size_t)i * b + j] = (i <= k + 1) ? a[(size_t)i] : 0u;   // final column k
                const int len = n - k - 2;
                if (any) {                                                     // Y[:, j] = A m_j, and column k+1 for the next step
                    pfor(0, n, std::max(1, 65536 / std::max(len, 1)), [&](int i) {
                        const u32* hr = H + (size_t)i * n + k + 1;
                        nxt[(size_t)i] = hr[0];
                        yj[i] = dot(M, hr + 1, vj + k + 2, len);
                        });
                    u32* qr = &QT[(size_t)(k + 1) * n];
                    for (int i = k + 2; i < n; ++i)
                        if (vj[i]) { u32& q = qr[perm[(size_t)i]]; q = (u32)F.add(q, vj[i]); }
                }
                else {
                    std::fill(yj, yj + n, 0u);
                    pfor(0, n, 2048, [&](int i) { nxt[(size_t)i] = H[(size_t)i * n + k + 1]; });
                }
                for (int l = 0; l < j; ++l) {                                    // row j of T = (I + E^T V)^{-1}
                    u64 acc = 0;
                    for (int s2 = l; s2 < j; ++s2) acc += F.mul(VT[(size_t)s2 * n + k + 1], Tm[(size_t)s2 * b + l]);
                    Tm[(size_t)j * b + l] = (u32)F.neg(F.red(acc));
                }
                Tm[(size_t)j * b + j] = 1u;
            }
            pfor(0, n, 256, [&](int i) { std::copy(&pcols[(size_t)i * b], &pcols[(size_t)i * b] + nb, H + (size_t)i * n + k0); });
            const int kend = k0 + nb, wc = n - kend;
            if (wc <= 0) continue;
            Wt.resize((size_t)nb * wc);                                          // W = T E^T A[:, kend:]
            gemm(M, nb, nb, wc, Tm.data(), (size_t)b, H + (size_t)(k0 + 1) * n + kend, (size_t)n, Wt.data(), (size_t)wc, 0);
            for (int s2 = 0; s2 < nb; ++s2) {                                    // Y'[:, nb-1] = y - V T E^T y
                u64 acc = 0;
                for (int l = 0; l <= s2; ++l) acc += F.mul(Tm[(size_t)s2 * b + l], YT[(size_t)(nb - 1) * n + k0 + 1 + l]);
                w[(size_t)s2] = (u32)F.red(acc);
            }
            std::copy(YT.begin() + (size_t)(nb - 1) * n, YT.begin() + (size_t)nb * n, yl.begin());
            vecmat(M, nb, w.data(), VT.data(), (size_t)n, n, yl.data(), 2);
            const int rows = n - k0 - 2;                                         // V is zero above row k0+2
            Vr.resize((size_t)rows * nb);
            pfor(0, rows, 256, [&](int r) { for (int l = 0; l < nb; ++l) Vr[(size_t)r * nb + l] = VT[(size_t)l * n + k0 + 2 + r]; });
            gemm(M, rows, nb, wc, Vr.data(), (size_t)nb, Wt.data(), (size_t)wc, H + (size_t)(k0 + 2) * n + kend, (size_t)n, 2);
            pfor(0, n, 2048, [&](int i) { u32& h = H[(size_t)i * n + kend]; h = (u32)F.add(h, yl[(size_t)i]); });
        }
        transpose_rect(n, n, QT.data(), Q);
    }

    // Unreduced diagonal blocks of an upper Hessenberg matrix: [b0[j], b1[j]), split at zero subdiagonals.
    inline void hess_blocks(int n, const u32* sub, std::vector<int>& b0, std::vector<int>& b1) {   // sub[i] = H[i][i-1]
        b0.clear(); b1.clear();
        int s = 0;
        for (int i = 1; i <= n; ++i)
            if (i == n || sub[i] == 0u) { b0.push_back(s); b1.push_back(i); s = i; }
    }

    // ------------------------------------------------------------------------------------------
    // Characteristic polynomial of an unreduced Hessenberg block (h = the block, size m, h(k,k-1) != 0).
    // Scaled recurrence (no prefix products): Q_0 = 1,
    //    R_k = x Q_{k-1} - sum_{i<k} h(i,k-1) Q_i,   Q_k = R_k / h(k,k-1)  (k < m),   det(xI - h) = s R_m,
    // s = prod h(k,k-1). Blocked over k (BL_CP_BLOCK): the contributions of all earlier Q_i are one product
    // G = Hc^T Q (tensor cores on the GPU); the steps inside a block run per coefficient chunk with a halo of
    // one coefficient per step (x Q_{k-1} shifts by one), so chunks never wait for each other.
    // ------------------------------------------------------------------------------------------
    static const int BL_CP_BLOCK = 64;
    static const int BL_CP_CHUNK = 512;

    inline Poly charpoly_block_cpu(const Field& F, const u32* H, size_t ldh, int b0, int m) {
        const ModC& M = F.M;
        auto h = [&](int i, int j) -> u32 { return H[(size_t)(b0 + i) * ldh + (size_t)(b0 + j)]; };
        if (m == 1) return Poly{ (u32)F.neg(h(0, 0)), 1u };
        std::vector<u32> hinv((size_t)m + 1, 0u);
        u64 s = 1;
        for (int k = 1; k < m; ++k) { hinv[(size_t)k] = (u32)F.inv(h(k, k - 1)); s = F.mul(s, h(k, k - 1)); }
        const int bs = BL_CP_BLOCK, CH = BL_CP_CHUNK;
        const size_t ldq = (size_t)m + 1;
        std::vector<u32> Qm((size_t)m * ldq, 0u), HcT, G, hc;
        Qm[0] = 1u;
        Poly out((size_t)m + 1, 0u);
        for (int k0 = 1; k0 <= m; k0 += bs) {
            const int k1 = std::min(m + 1, k0 + bs), nb = k1 - k0;
            HcT.resize((size_t)nb * k0);                                          // HcT[t][i] = h(i, k0+t-1)
            for (int t = 0; t < nb; ++t) for (int i = 0; i < k0; ++i) HcT[(size_t)t * k0 + i] = h(i, k0 + t - 1);
            G.resize((size_t)nb * k0);
            gemm(M, nb, k0, k0, HcT.data(), (size_t)k0, Qm.data(), ldq, G.data(), (size_t)k0, 0);
            hc.assign((size_t)nb * nb, 0u);                                       // hc[t][i] = h(k0+i, k0+t-1), i < t
            for (int t = 0; t < nb; ++t) for (int i = 0; i < t; ++i) hc[(size_t)t * nb + i] = h(k0 + i, k0 + t - 1);
            const int nch = (k1 + CH - 1) / CH;
            auto task = [&](int ch) {
                const int c0 = ch * CH, c1 = std::min(k1, c0 + CH), base = std::max(0, c0 - (nb - 1)), W = c1 - base;
                std::vector<u32> Ql((size_t)nb * W, 0u);
                for (int t = 0; t < nb; ++t) {
                    const int k = k0 + t, L = std::max(0, c0 - (nb - 1 - t)), len = c1 - L;
                    u32* o = &Ql[(size_t)t * W + (L - base)];
                    for (int c = L; c < c1; ++c) {                                    // x Q_{k-1}
                        u32 v = 0u;
                        if (c >= 1) v = (t == 0) ? Qm[(size_t)(k0 - 1) * ldq + (size_t)(c - 1)] : Ql[(size_t)(t - 1) * W + (c - 1 - base)];
                        o[c - L] = v;
                    }
                    const int cg = std::min(c1, k0);                                  // - (earlier Q_i part)
                    if (L < cg) axpy(M, o, o, &G[(size_t)t * k0 + L], (u32)(F.p - 1), cg - L);
                    if (t > 0) vecmat(M, t, &hc[(size_t)t * nb], &Ql[(size_t)(L - base)], (size_t)W, len, o, 2);
                    axpy(M, o, nullptr, o, (k < m) ? hinv[(size_t)k] : (u32)s, len);
                    if (k < m) std::copy(&Ql[(size_t)t * W + (c0 - base)], &Ql[(size_t)t * W + (c1 - base)], &Qm[(size_t)k * ldq + c0]);
                    else std::copy(&Ql[(size_t)t * W + (c0 - base)], &Ql[(size_t)t * W + (c1 - base)], &out[(size_t)c0]);
                }
                };
            pfor(0, nch, 1, task);
        }
        return out;
    }

    // ------------------------------------------------------------------------------------------
    // Eigenvectors of an upper Hessenberg matrix H with unreduced diagonal blocks [b0[j], b1[j]), all of them
    // diagonalizable (true when H is). Column c of X is the eigenvector for lam[c] that is zero below block
    // seed[c] (its "seed"); columns must be ordered by seed block, descending. Blocks are processed from the
    // bottom; in block j the unknowns are
    //    S columns (seed j):    homogeneous back-substitution, x_{b1-1} = 1 (an eigenvector of the block),
    //    P columns (seed > j):  particular solution with x_{b1-1} = 0 and the right-hand side from below,
    //                           then x += t x_h(lam) so that the block's top row holds (t from its residual),
    //    E columns:             x_h(lam) for eigenvalues of P columns that are not eigenvalues of the block.
    // Back-substitution: row i gives x_{i-1} = -(sum_{j>=i} (H - lam I)_{ij} x_j) / h_{i,i-1}; rows are
    // processed in sub-blocks of BL_EV_BLOCK from the bottom, the coupling to all rows below a sub-block is
    // one product H[S, below] X[below, :] and the steps inside a sub-block run column-parallel.
    // ------------------------------------------------------------------------------------------
    static const int BL_EV_BLOCK = 64;

    struct EigCols {                    // columns of one block's back-substitution (see hess_eigvecs_cpu)
        int np = 0, ns = 0;             // X columns [0, np) = P, [np, np+ns) = S
        std::vector<u32> lam;           // eigenvalue of every X column in [0, np+ns)
        std::vector<u32> lamE;          // eigenvalues of the E columns
        std::vector<int> pe;            // for each P column: S column (>= 0) or -1-(E column) holding x_h(lam)
    };

    inline EigCols eig_cols_for_block(const std::vector<u32>& lam, const std::vector<int>& seed, int j) {
        EigCols E;
        const int nc = (int)lam.size();
        while (E.np < nc && seed[(size_t)E.np] > j) ++E.np;
        while (E.np + E.ns < nc && seed[(size_t)(E.np + E.ns)] == j) ++E.ns;
        E.lam.assign(lam.begin(), lam.begin() + E.np + E.ns);
        std::vector<std::pair<u32, int>> sl;
        for (int c = E.np; c < E.np + E.ns; ++c) sl.push_back({ lam[(size_t)c], c });
        std::sort(sl.begin(), sl.end());
        E.pe.assign((size_t)E.np, 0);
        std::vector<std::pair<u32, int>> el;
        for (int c = 0; c < E.np; ++c) {
            const u32 l = lam[(size_t)c];
            auto it = std::lower_bound(sl.begin(), sl.end(), std::make_pair(l, -1));
            if (it != sl.end() && it->first == l) { E.pe[(size_t)c] = it->second; continue; }
            auto ie = std::lower_bound(el.begin(), el.end(), std::make_pair(l, -1));
            int e;
            if (ie != el.end() && ie->first == l) e = ie->second;
            else { e = (int)E.lamE.size(); E.lamE.push_back(l); el.insert(ie, { l, e }); }
            E.pe[(size_t)c] = -1 - e;
        }
        return E;
    }

    // One sub-block [s0, s1) of the back-substitution for columns [c0, c1) of X (ld = ldx), block top bt:
    // T = H[s0:s1, s1:n] X[s1:n, cols] is given (ldt); res receives the top-row residual when s0 == bt.
    inline void ev_sub_cpu(const Field& F, int n, const u32* H, int s0, int s1, int bt, const u32* hinvn,
        u32* X, size_t ldx, int c0, int c1, const u32* lamM, const u32* T, size_t ldt, u32* res) {
        const ModC& M = F.M;
        const int w = c1 - c0;
        std::vector<u32> acc((size_t)w), tmp((size_t)w);
        for (int i = s1 - 1; i >= s0; --i) {
            std::copy(T + (size_t)(i - s0) * ldt + c0, T + (size_t)(i - s0) * ldt + c1, acc.begin());
            vecmat(M, s1 - i, H + (size_t)i * n + i, X + (size_t)i * ldx + c0, ldx, w, acc.data(), 1);
            vmulm(M, tmp.data(), X + (size_t)i * ldx + c0, lamM + c0, w);
            axpy(M, acc.data(), acc.data(), tmp.data(), (u32)(F.p - 1), w);
            if (i > bt) axpy(M, X + (size_t)(i - 1) * ldx + c0, nullptr, acc.data(), hinvn[i], w);
            else std::copy(acc.begin(), acc.end(), res + c0);
        }
    }

    // Back-substitution of rows [r0, r1) of block [bt, bb) for all columns of X (ncols, ld ldx).
    inline void ev_rows_cpu(const Field& F, int n, const u32* H, int bt, int bb, const u32* hinvn, u32* X, size_t ldx,
        int ncols, int rlo, const u32* lamM, u32* res) {
        if (ncols <= 0) return;
        const int bs = BL_EV_BLOCK;
        std::vector<u32> T;
        for (int s1 = bb; s1 > bt; s1 -= bs) {
            const int s0 = std::max(bt, s1 - bs), h = s1 - s0, below = rlo - s1;
            T.assign((size_t)h * ncols, 0u);
            if (below > 0) gemm(F.M, h, below, ncols, H + (size_t)s0 * n + s1, (size_t)n, X + (size_t)s1 * ldx, ldx, T.data(), (size_t)ncols, 0);
            const int CW = 256, nch = (ncols + CW - 1) / CW;
            pfor(0, nch, 1, [&](int ch) {
                ev_sub_cpu(F, n, H, s0, s1, bt, hinvn, X, ldx, ch * CW, std::min(ncols, ch * CW + CW), lamM, T.data(), (size_t)ncols, res);
                });
        }
    }

    inline void hess_eigvecs_cpu(const Field& F, int n, const u32* H, const std::vector<int>& b0, const std::vector<int>& b1,
        const std::vector<u32>& lam, const std::vector<int>& seed, u32* X) {
        const int nc = (int)lam.size();
        std::fill(X, X + (size_t)n * nc, 0u);
        std::vector<u32> hinvn((size_t)n, 0u);                                  // -1 / h(i, i-1)
        for (int i = 1; i < n; ++i) { const u32 hv = H[(size_t)i * n + i - 1]; if (hv) hinvn[(size_t)i] = (u32)F.neg(F.inv(hv)); }
        std::vector<u32> lamM((size_t)nc);
        for (int c = 0; c < nc; ++c) lamM[(size_t)c] = F.M.mont(lam[(size_t)c]);
        std::vector<u32> res((size_t)nc), XE, resE, lamEM;
        for (int j = (int)b0.size() - 1; j >= 0; --j) {
            const int bt = b0[(size_t)j], bb = b1[(size_t)j];
            const EigCols E = eig_cols_for_block(lam, seed, j);
            const int na = E.np + E.ns, ne = (int)E.lamE.size();
            for (int c = E.np; c < na; ++c) X[(size_t)(bb - 1) * nc + c] = 1u;   // seeds (P columns: 0)
            std::fill(res.begin(), res.end(), 0u);
            ev_rows_cpu(F, n, H, bt, bb, hinvn.data(), X, (size_t)nc, na, n, lamM.data(), res.data());
            if (ne > 0) {                                                        // x_h for the E eigenvalues
                XE.assign((size_t)n * ne, 0u);
                resE.assign((size_t)ne, 0u);
                lamEM.resize((size_t)ne);
                for (int e = 0; e < ne; ++e) { lamEM[(size_t)e] = F.M.mont(E.lamE[(size_t)e]); XE[(size_t)(bb - 1) * ne + e] = 1u; }
                ev_rows_cpu(F, n, H, bt, bb, hinvn.data(), XE.data(), (size_t)ne, ne, bb, lamEM.data(), resE.data());
            }
            for (int c = E.np; c < na; ++c)
                if (res[(size_t)c]) throw std::runtime_error("eigenvalue of a Hessenberg block has no eigenvector (not diagonalizable over F_p)");
            std::vector<u32> tc((size_t)E.np, 0u);                               // x += t x_h on the block's rows
            for (int c = 0; c < E.np; ++c) {
                const int pe = E.pe[(size_t)c];
                if (pe >= 0) {
                    if (res[(size_t)c]) throw std::runtime_error("inconsistent eigenvector equations (not diagonalizable over F_p)");
                    continue;
                }
                const u32 rh = resE[(size_t)(-1 - pe)];
                if (!rh) throw std::logic_error("Hessenberg eigenvectors: homogeneous residual is zero for a non-eigenvalue");
                tc[(size_t)c] = (u32)F.neg(F.mul(res[(size_t)c], F.inv(rh)));
            }
            pfor(bt, bb, 16, [&](int i) {
                u32* xr = X + (size_t)i * nc;
                for (int c = 0; c < E.np; ++c) {
                    const int pe = E.pe[(size_t)c];
                    if (pe >= 0 || !tc[(size_t)c]) continue;
                    xr[c] = (u32)F.add(xr[c], F.mul(tc[(size_t)c], XE[(size_t)i * ne + (size_t)(-1 - pe)]));
                }
                });
        }
    }

} // namespace BL


// ---- Polynomials over F_p and eigenvalues (roots of the characteristic polynomials of Hessenberg blocks) ----
// Classical arithmetic on the SIMD kernels: every product coefficient is one vector dot product (coefficients
// in parallel), division and gcd use the vector axpy. Classical arithmetic is used at every degree (no FFT
// products); in the paper's experiments the degrees reach n = 16000.

namespace BL {

    inline void ptrim(Poly& a) { while (!a.empty() && a.back() == 0u) a.pop_back(); }
    inline int pdeg(const Poly& a) { return (int)a.size() - 1; }

    inline Poly pmonic(const Field& F, Poly a) {
        ptrim(a);
        if (!a.empty() && a.back() != 1u) {
            const u32 li = (u32)F.inv(a.back());
            axpy(F.M, a.data(), nullptr, a.data(), li, (int)a.size());
        }
        return a;
    }

    // c = a b (coefficient k = dot of a with the reversed b, coefficients in parallel)
    inline Poly pmul(const Field& F, const Poly& a, const Poly& b) {
        if (a.empty() || b.empty()) return Poly();
        const int la = (int)a.size(), lb = (int)b.size(), nc = la + lb - 1;
        const Poly rb(b.rbegin(), b.rend());
        Poly c((size_t)nc);
        auto coef = [&](int k) {
            const int i0 = std::max(0, k - (lb - 1)), i1 = std::min(k, la - 1);
            c[(size_t)k] = dot(F.M, &a[(size_t)i0], &rb[(size_t)(lb - 1 - k + i0)], i1 - i0 + 1);
            };
        if ((long long)la * lb <= 131072) { for (int k = 0; k < nc; ++k) coef(k); }
        else pfor(0, nc, 16, coef);
        ptrim(c);
        return c;
    }

    inline Poly psqr(const Field& F, const Poly& a) {
        if (a.empty()) return Poly();
        const int na = (int)a.size(), nc = 2 * na - 1;
        Poly c((size_t)nc);
        const Poly ar(a.rbegin(), a.rend());                       // a_{k-i} = ar_{na-1-k+i}
        auto coef = [&](int k) {
            const int i0 = std::max(0, k - (na - 1));
            const int i1 = (k >= 1) ? (k - 1) / 2 : -1;          // pairs i < k-i
            u64 v = (i1 >= i0) ? dot(F.M, &a[(size_t)i0], &ar[(size_t)(na - 1 - k + i0)], i1 - i0 + 1) : 0ULL;
            v = F.add(v, v);
            if ((k & 1) == 0) v = F.add(v, F.mul(a[(size_t)k / 2], a[(size_t)k / 2]));
            c[(size_t)k] = (u32)v;
            };
        if ((long long)na * na <= 131072) { for (int k = 0; k < nc; ++k) coef(k); }
        else pfor(0, nc, 16, coef);
        ptrim(c);
        return c;
    }

    // a = q b + r with deg r < deg b. Returns r; writes q if requested. Classical, vector axpy per quotient term.
    inline Poly pdivrem(const Field& F, Poly a, const Poly& b, Poly* q) {
        ptrim(a);
        const int db = pdeg(b);
        if (db < 0) throw std::invalid_argument("polynomial division by zero");
        if (pdeg(a) < db) { if (q) q->clear(); return a; }
        const u64 linv = F.inv(b.back());
        const int da = pdeg(a);
        if (q) q->assign((size_t)(da - db + 1), 0u);
        for (int i = da; i >= db; --i) {
            u64 c = a[(size_t)i];
            if (!c) continue;
            c = F.mul(c, linv);
            if (q) (*q)[(size_t)(i - db)] = (u32)c;
            u32* ai = &a[(size_t)(i - db)];
            axpy(F.M, ai, ai, b.data(), (u32)(F.p - c), db);
            a[(size_t)i] = 0u;
        }
        a.resize((size_t)db);
        ptrim(a);
        if (q) ptrim(*q);
        return a;
    }

    inline Poly pgcd(const Field& F, Poly a, Poly b) {      // monic gcd
        ptrim(a); ptrim(b);
        while (!b.empty()) {
            Poly r = pdivrem(F, a, b, nullptr);
            a.swap(b);
            b.swap(r);
        }
        return pmonic(F, a);
    }

    // Arithmetic modulo a fixed monic g of degree d >= 2, with Barrett-style division by the precomputed
    // ginv = rev(g)^{-1} mod x^{d-1}; the dots of large products run in parallel.
    struct PolyMod {
        const Field& F;
        Poly g, ginv;
        int d;
        PolyMod(const Field& F_, const Poly& g_) : F(F_), g(g_), d(pdeg(g_)) {
            const int L = d - 1;
            ginv.assign((size_t)std::max(L, 0), 0u);
            if (L > 0) {
                ginv[0] = 1u;
                for (int j = 1; j < L; ++j)                      // ginv_j = -sum_{u<j} g_{d-j+u} ginv_u
                    ginv[(size_t)j] = (u32)F.neg(dot(F.M, &ginv[0], &g[(size_t)(d - j)], j));
            }
        }
        Poly reduce(Poly c) const {                              // c mod g, deg c <= 2d-2
            ptrim(c);
            const int N = pdeg(c);
            if (N < d) return c;
            if (N > 2 * d - 2) return pdivrem(F, c, g, nullptr);
            const int qlen = N - d + 1;                          // quotient has qlen <= d-1 coefficients
            Poly qrev((size_t)qlen);
            auto qc = [&](int j) {                               // qrev_j = sum_{u<=j} ginv_u c_{N-j+u}
                qrev[(size_t)j] = dot(F.M, &ginv[0], &c[(size_t)(N - j)], j + 1);
                };
            if ((long long)qlen * qlen <= 131072) { for (int j = 0; j < qlen; ++j) qc(j); }
            else pfor(0, qlen, 16, qc);
            Poly r((size_t)d);
            auto rc = [&](int t) {                               // r_t = c_t - sum_{i<=i1} q_i g_{t-i}, q_i = qrev_{qlen-1-i}
                const int i1 = std::min(t, qlen - 1);
                const u64 s = dot(F.M, &qrev[(size_t)(qlen - 1 - i1)], &g[(size_t)(t - i1)], i1 + 1);
                r[(size_t)t] = (u32)F.sub(c[(size_t)t], s);
                };
            if ((long long)d * qlen <= 131072) { for (int t = 0; t < d; ++t) rc(t); }
            else pfor(0, d, 16, rc);
            ptrim(r);
            return r;
        }
        Poly sqrmod(const Poly& a) const { return reduce(psqr(F, a)); }
        Poly mul_xpa(const Poly& a, u64 alpha) const {           // (x + alpha) * a mod g
            if (a.empty()) return Poly();
            Poly c(a.size() + 1, 0u);
            for (size_t i = 0; i < a.size(); ++i) c[i + 1] = a[i];
            if (alpha) axpy(F.M, c.data(), c.data(), a.data(), (u32)alpha, (int)a.size());
            ptrim(c);
            if (pdeg(c) == d) {
                const u32 nl = (u32)F.neg(c[(size_t)d]);
                axpy(F.M, c.data(), c.data(), g.data(), nl, d);
                c.resize((size_t)d);
                ptrim(c);
            }
            return c;
        }
        Poly powmod_xpa(u64 alpha, u64 e) const {                // (x + alpha)^e mod g
            Poly res;
            bool started = false;
            for (int bit = 63; bit >= 0; --bit) {
                if (started) res = sqrmod(res);
                if ((e >> bit) & 1ULL) {
                    if (!started) { res = Poly{ (u32)alpha, 1u }; started = true; }
                    else res = mul_xpa(res, alpha);
                }
            }
            if (!started) res = Poly{ 1u };
            return res;
        }
    };

    // gcd(f, x^d - mu), computed as gcd(f, (x^d mod f) - mu): the distinct roots of f that are d-th roots of mu
    // (Hessenberg-Krylov branch of the Spectral algorithm; x^d - mu is square-free because d | p-1).
    inline Poly filtered_linear_part(const Field& F, const Poly& f, u64 d, u64 mu) {
        const Poly fm = pmonic(F, f);
        if (pdeg(fm) <= 0) return Poly{ 1u };
        if (pdeg(fm) == 1) {                                      // single root: test it directly
            const u64 r = F.neg(fm[0]);
            return F.pw(r, d) == mu % F.p ? fm : Poly{ 1u };
        }
        const PolyMod M(F, fm);
        Poly r = M.powmod_xpa(0, d);
        if (r.empty()) r.push_back(0u);
        r[0] = (u32)F.sub(r[0], mu);
        ptrim(r);
        return pgcd(F, fm, r);
    }

    // ---- Cantor-Zassenhaus for small degrees (d <= BL_SMALL_DEG) on fixed-size arrays: the recursion ends in
    // thousands of such factors, where heap allocation and vector setup would dominate.
    static const int BL_SMALL_DEG = 16;

    // out (degree < d) = a b mod g; a, b of degree < d, g monic of degree d.
    inline void small_mulmod(const Field& F, const u32* a, const u32* b, const u32* g, int d, u32* out) {
        u64 pr[2 * BL_SMALL_DEG];
        for (int k = 0; k <= 2 * d - 2; ++k) {
            u64 acc = 0;
            const int i0 = std::max(0, k - (d - 1)), i1 = std::min(k, d - 1);
            for (int i = i0; i <= i1; ++i) acc = F.acc(acc, (u64)a[i] * b[k - i]);
            pr[k] = F.red(acc);
        }
        for (int k = 2 * d - 2; k >= d; --k) {                  // x^k = x^(k-d) (x^d) = -x^(k-d) sum g_j x^j
            const u64 c = pr[k];
            if (!c) continue;
            const u64 nc = F.p - c;
            for (int j = 0; j < d; ++j) pr[k - d + j] = F.red(pr[k - d + j] + nc * g[j]);
        }
        for (int k = 0; k < d; ++k) out[k] = (u32)pr[k];
    }

    // Monic gcd of the small polynomials a (degree da) and b (degree db); result in r, returns its degree.
    inline int small_gcd(const Field& F, u32* a, int da, u32* b, int db, u32* r) {
        while (db >= 0 && b[db] == 0u) --db;
        while (db >= 0) {
            const u64 li = F.inv(b[db]);
            while (da >= db) {                                   // a <- a mod b
                const u64 c = F.mul(a[da], li);
                if (c) { const u64 nc = F.p - c; for (int j = 0; j <= db; ++j) a[da - db + j] = (u32)F.red(a[da - db + j] + nc * b[j]); }
                --da;
                while (da >= 0 && a[da] == 0u) --da;
            }
            std::swap(a, b);
            std::swap(da, db);
        }
        if (da < 0) return -1;
        const u64 li = F.inv(a[da]);
        for (int j = 0; j <= da; ++j) r[j] = (u32)F.mul(a[j], li);
        return da;
    }

    inline void small_roots(const Field& F, const u32* g, int d, std::vector<u32>& out) {
        if (d <= 0) return;
        if (d == 1) { out.push_back((u32)F.neg(g[0])); return; }
        const u64 e = (F.p - 1) / 2;
        for (int attempt = 0; attempt < 256; ++attempt) {
            const u32 alpha = (u32)get_rand((long long)F.p);
            u32 base[BL_SMALL_DEG], h[BL_SMALL_DEG], t[BL_SMALL_DEG];
            std::fill(base, base + d, 0u);
            base[0] = alpha;
            base[1] = 1u;                                         // d >= 2: x + alpha is already reduced
            std::fill(h, h + d, 0u);
            h[0] = 1u;
            for (int bit = 63; bit >= 0; --bit) {
                small_mulmod(F, h, h, g, d, t);
                std::copy(t, t + d, h);
                if ((e >> bit) & 1ULL) { small_mulmod(F, h, base, g, d, t); std::copy(t, t + d, h); }
            }
            h[0] = (u32)F.sub(h[0], 1u);
            u32 ga[BL_SMALL_DEG + 1], hb[BL_SMALL_DEG + 1], r[BL_SMALL_DEG + 1];
            std::copy(g, g + d + 1, ga);
            std::copy(h, h + d, hb);
            const int k = small_gcd(F, ga, d, hb, d - 1, r);
            if (k <= 0 || k >= d) continue;
            u32 q[BL_SMALL_DEG + 1], rem[BL_SMALL_DEG + 1];      // g / r (exact)
            std::copy(g, g + d + 1, rem);
            for (int i = d; i >= k; --i) {
                const u64 c = rem[i];
                q[i - k] = (u32)c;
                if (c) { const u64 nc = F.p - c; for (int j = 0; j <= k; ++j) rem[i - k + j] = (u32)F.red(rem[i - k + j] + nc * r[j]); }
            }
            small_roots(F, r, k, out);
            small_roots(F, q, d - k, out);
            return;
        }
        throw std::runtime_error("root splitting failed (characteristic polynomial does not split into linear factors over F_p?)");
    }

    // Roots of a monic g that splits into distinct linear factors (Cantor-Zassenhaus; independent factors are
    // split in parallel). A g that does not split this way either throws or yields repeated roots.
    inline void cz_roots(const Field& F, const Poly& g, std::vector<u32>& out, std::mutex& mtx) {
        const int d = pdeg(g);
        if (d <= 0) return;
        if (d <= BL_SMALL_DEG && F.p >= 1024) {
            std::vector<u32> local;
            const Poly gm = pmonic(F, g);
            small_roots(F, gm.data(), d, local);
            std::lock_guard<std::mutex> lk(mtx);
            out.insert(out.end(), local.begin(), local.end());
            return;
        }
        if (d == 1) {
            const u64 r = F.neg(F.mul(g[0], F.inv(g[1])));
            std::lock_guard<std::mutex> lk(mtx);
            out.push_back((u32)r);
            return;
        }
        if (F.p < 1024) {                                        // tiny field: evaluate everywhere
            std::vector<u32> local;
            for (u64 x = 0; x < F.p; ++x) {
                u64 v = 0;
                for (int i = d; i >= 0; --i) v = F.add(F.mul(v, x), g[(size_t)i]);
                if (!v) local.push_back((u32)x);
            }
            std::lock_guard<std::mutex> lk(mtx);
            out.insert(out.end(), local.begin(), local.end());
            return;
        }
        const PolyMod M(F, g);
        const u64 e = (F.p - 1) / 2;
        for (int attempt = 0; attempt < 256; ++attempt) {
            const u64 alpha = (u64)get_rand((long long)F.p);
            Poly h = M.powmod_xpa(alpha, e);                     // (x+alpha)^((p-1)/2) mod g
            if (h.empty()) h.push_back(0u);
            h[0] = (u32)F.sub(h[0], 1u);
            ptrim(h);
            const Poly dd = pgcd(F, g, h);
            const int k = pdeg(dd);
            if (k > 0 && k < d) {
                Poly q;
                pdivrem(F, g, dd, &q);
                q = pmonic(F, q);
                if (d >= 96) {
                    tbb::task_group tg;
                    tg.run([&] { cz_roots(F, dd, out, mtx); });
                    std::exception_ptr ep;
                    try { cz_roots(F, q, out, mtx); }
                    catch (...) { ep = std::current_exception(); }
                    tg.wait();
                    if (ep) std::rethrow_exception(ep);
                }
                else {
                    cz_roots(F, dd, out, mtx);
                    cz_roots(F, q, out, mtx);
                }
                return;
            }
        }
        throw std::runtime_error("root splitting failed (characteristic polynomial does not split into linear factors over F_p?)");
    }

    inline u32 peval(const Field& F, const Poly& f, u64 x) {     // Horner
        u64 v = 0;
        for (int i = pdeg(f); i >= 0; --i) v = F.red(v * x + f[(size_t)i]);
        return (u32)v;
    }

    // Eigenvalues of the unreduced Hessenberg blocks from their characteristic polynomials fs[j] (monic).
    // A diagonalizable matrix has diagonalizable blocks, and an unreduced block has one eigenvector per
    // eigenvalue, so every fs[j] is a product of distinct linear factors. Roots found in earlier blocks are
    // tested first (Horner); only the remaining factor is split. filt_d > 0: only eigenvalues lambda with
    // lambda^filt_d = mu are accepted (gcd with x^filt_d - mu, the Spectral algorithm's Hessenberg-Krylov filter).
    // roots[j] receives the eigenvalues of block j (ascending); throws if a block is not of that form.
    inline void block_eigenvalues(const Field& F, const std::vector<Poly>& fs, u64 filt_d, u64 mu,
        std::vector<std::vector<u32>>& roots) {
        roots.assign(fs.size(), std::vector<u32>());
        std::vector<u32> known;
        for (size_t j = 0; j < fs.size(); ++j) {
            const Poly& f = fs[j];
            const int m = pdeg(f);
            std::vector<u32>& R = roots[j];
            if (!known.empty()) {
                std::vector<char> hit(known.size(), 0);
                pfor(0, (int)known.size(), 64, [&](int i) { hit[(size_t)i] = peval(F, f, known[(size_t)i]) == 0u; });
                for (size_t i = 0; i < known.size(); ++i) if (hit[i]) R.push_back(known[i]);
            }
            if ((int)R.size() < m) {
                Poly h = f;
                for (u32 l : R) {                                    // divide out the known roots
                    Poly q;
                    const Poly rem = pdivrem(F, h, Poly{ (u32)F.neg(l), 1u }, &q);
                    if (!rem.empty()) throw std::logic_error("block_eigenvalues: known root does not divide");
                    h.swap(q);
                }
                h = pmonic(F, h);
                Poly g = filt_d ? filtered_linear_part(F, h, filt_d, mu) : h;
                if (pdeg(g) != pdeg(h))
                    throw std::runtime_error("characteristic polynomial of a Hessenberg block has roots outside the expected set (matrix not diagonalizable over F_p)");
                std::vector<u32> nr;
                std::mutex mtx;
                cz_roots(F, g, nr, mtx);
                std::sort(nr.begin(), nr.end());
                nr.erase(std::unique(nr.begin(), nr.end()), nr.end());
                for (u32 l : nr) if (std::binary_search(R.begin(), R.end(), l) || std::binary_search(known.begin(), known.end(), l))
                    throw std::runtime_error("repeated eigenvalue inside an unreduced Hessenberg block (matrix not diagonalizable)");
                R.insert(R.end(), nr.begin(), nr.end());
                std::vector<u32> merged;
                std::merge(known.begin(), known.end(), nr.begin(), nr.end(), std::back_inserter(merged));
                known.swap(merged);
            }
            std::sort(R.begin(), R.end());
            R.erase(std::unique(R.begin(), R.end()), R.end());
            if ((int)R.size() != m)
                throw std::runtime_error("characteristic polynomial of a Hessenberg block does not split into distinct linear factors (matrix not diagonalizable over F_p)");
        }
    }

} // namespace BL


// =====================================================================================================
//  GPU primitives shared by the baseline and the Spectral algorithm. Every function works on device
//  pointers (row-major, explicit leading dimensions) on the calling thread's stream and throws
//  std::runtime_error on a CUDA error; the Engine (bl_engine.inc) adds residency, policy and CPU fallback.
// =====================================================================================================
struct bl_cuda_error : std::runtime_error {             // CUDA / cuBLAS failure (the caller falls back to the CPU)
    explicit bl_cuda_error(const std::string& s) : std::runtime_error(s) {}
};
struct bl_oom_error : bl_cuda_error {                   // device allocation failed (a smaller workspace may work)
    explicit bl_oom_error(const std::string& s) : bl_cuda_error(s) {}
};
#define BL_CUDA_CHECK(call)                                                                        \
    do {                                                                                           \
        cudaError_t bl_err_ = (call);                                                              \
        if (bl_err_ != cudaSuccess)                                                                \
            throw bl_cuda_error(std::string(#call) + ": " + cudaGetErrorString(bl_err_));         \
    } while (0)

#ifndef BL_DYN_SMEM
#define BL_DYN_SMEM(T, name) extern __shared__ unsigned long long bl_dsm_raw[]; T* name = reinterpret_cast<T*>(bl_dsm_raw)
#endif

// Smallest sizes for which a primitive runs on the GPU; below them the CPU is faster (launch overhead).
// One policy for both methods, so the baseline and the Spectral algorithm make the same choices.
struct BlGpuPolicy {
    int gemm = 128;    // products with m*k*n >= gemm^3, and powers of matrices with n >= gemm
    int rref = 512;    // eliminations with rows*cols >= rref^2
    int hess = 1000;   // Hessenberg-Krylov pipelines (reduction, characteristic polynomial, eigenvectors) with n >= hess
};
static BlGpuPolicy g_bl_policy;

// Result of every method matrix_diagonalize_*(A, R, ...): S as one flat row-major n x n buffer of residues (uint32: every
// entry is < p < 2^31, as on the GPU) and the eigenvalues lam, S^{-1} A S = diag(lam).
struct BlFlatOut {
    int n = 0;
    std::unique_ptr<unsigned[]> S;
    std::vector<unsigned> lam;
    unsigned s(size_t i, size_t j) const { return S[i * (size_t)n + j]; }
    void clear() { n = 0; S.reset(); std::vector<unsigned>().swap(lam); }
};
static double g_bl_out_secs = 0;          // time of the last output step (any method)

// Cleared by the self-tests when a GPU primitive does not reproduce the CPU result exactly
// (that primitive then runs on the CPU for both methods).
static bool g_bl_gpu_gemm_ok = true;      // modular matrix product / power
static bool g_bl_gpu_rref_ok = true;      // reduced row echelon form
static bool g_bl_gpu_hk_ok = true;        // Hessenberg reduction, characteristic polynomial, eigenvectors
static bool g_bl_gpu_ops_ok = true;       // gathers, scatters, elementwise operations
static std::atomic<int> g_bl_tensor_mode{ -1 };   // INT8 tensor-core GEMM: -1 not probed, 0 off, 1 NN, 2 TN layout
static std::mutex g_bl_tensor_mtx;
static int g_bl_probe_n = 1024;           // size of the product that times the two tensor-core layouts

typedef unsigned long long bl_u64;

// One CUDA stream (and cuBLAS handle) per host thread, created on first use and kept for the whole run.
struct BlGpuCtx {
    cudaStream_t s = nullptr;
#if BL_USE_TENSOR_GEMM
    cublasHandle_t h = nullptr;
#endif
    bool ok = false;
};
inline BlGpuCtx& bl_gpu_ctx() {
    static std::once_flag pool_once;
    std::call_once(pool_once, [] {        // keep freed device memory in the stream-ordered pool for reuse
        int dev = 0;
        cudaMemPool_t pool;
        if (cudaGetDevice(&dev) == cudaSuccess && cudaDeviceGetDefaultMemPool(&pool, dev) == cudaSuccess) {
            unsigned long long threshold = ~0ULL;
            cudaMemPoolSetAttribute(pool, cudaMemPoolAttrReleaseThreshold, &threshold);
        }
        cudaGetLastError();
        });
    thread_local BlGpuCtx ctx;
    thread_local bool tried = false;
    if (!tried) {
        tried = true;
        if (cudaStreamCreateWithFlags(&ctx.s, cudaStreamNonBlocking) == cudaSuccess) {
            ctx.ok = true;
#if BL_USE_TENSOR_GEMM
            if (cublasCreate(&ctx.h) == CUBLAS_STATUS_SUCCESS) cublasSetStream(ctx.h, ctx.s);
            else ctx.h = nullptr;
#endif
        }
        else {
            cudaGetLastError();
            ctx.s = nullptr;
        }
    }
    return ctx;
}

// Waits for all streams and returns the unused memory of the stream-ordered pool to the device.
inline void bl_pool_trim() {
    cudaDeviceSynchronize();
    int dev = 0;
    cudaMemPool_t pool;
    if (cudaGetDevice(&dev) == cudaSuccess && cudaDeviceGetDefaultMemPool(&pool, dev) == cudaSuccess) cudaMemPoolTrimTo(pool, 0);
    cudaGetLastError();
}

// Peak memory the pool reserved since the last call (bytes; 0 if unknown), and the peak is reset. On Windows the driver
// may back device allocations with system memory when device memory runs out (instead of failing), which slows every
// kernel down without an error; a peak above the device memory left to this process is the sign of that.
inline unsigned long long bl_pool_peak_reset() {
    int dev = 0;
    cudaMemPool_t pool;
    unsigned long long hi = 0, zero = 0;
    if (cudaGetDevice(&dev) == cudaSuccess && cudaDeviceGetDefaultMemPool(&pool, dev) == cudaSuccess) {
        if (cudaMemPoolGetAttribute(pool, cudaMemPoolAttrReservedMemHigh, &hi) != cudaSuccess) hi = 0;
        cudaMemPoolSetAttribute(pool, cudaMemPoolAttrReservedMemHigh, &zero);
    }
    cudaGetLastError();
    return hi;
}

// Stream-ordered device buffer, freed on the stream of the thread that releases it. Every GPU operation
// synchronizes its stream before returning, so a buffer may be used and freed by any thread afterwards.
struct BlDevMem {
    void* ptr = nullptr;
    size_t bytes = 0;
    BlDevMem() {}
    BlDevMem(const BlDevMem&) = delete;
    BlDevMem& operator=(const BlDevMem&) = delete;
    BlDevMem(BlDevMem&& o) noexcept : ptr(o.ptr), bytes(o.bytes) { o.ptr = nullptr; o.bytes = 0; }
    BlDevMem& operator=(BlDevMem&& o) noexcept {
        if (this != &o) { release(); ptr = o.ptr; bytes = o.bytes; o.ptr = nullptr; o.bytes = 0; }
        return *this;
    }
    void alloc(size_t b) {
        release();
        BlGpuCtx& g = bl_gpu_ctx();
        if (!g.ok) throw bl_cuda_error("no CUDA stream");
        cudaError_t e = cudaMallocAsync(&ptr, b ? b : 16, g.s);
        if (e == cudaErrorMemoryAllocation) {           // return memory cached by the pool to the device, retry once
            cudaGetLastError();
            ptr = nullptr;
            bl_pool_trim();
            e = cudaMallocAsync(&ptr, b ? b : 16, g.s);
        }
        if (e != cudaSuccess) {
            ptr = nullptr;
            cudaGetLastError();
            const std::string what = "cudaMallocAsync(" + std::to_string(b) + " bytes): " + cudaGetErrorString(e);
            if (e == cudaErrorMemoryAllocation) throw bl_oom_error(what);
            throw bl_cuda_error(what);
        }
        bytes = b;
    }
    void release() {
        if (ptr) { cudaFreeAsync(ptr, bl_gpu_ctx().s); ptr = nullptr; bytes = 0; }
    }
    ~BlDevMem() { release(); }
    unsigned int* u() const { return (unsigned int*)ptr; }
    int* i() const { return (int*)ptr; }
};

inline void bl_sync(BlGpuCtx& g) {
    BL_CUDA_CHECK(cudaGetLastError());
    BL_CUDA_CHECK(cudaStreamSynchronize(g.s));
}

inline int bl_grid(size_t total, int threads) {
    const size_t g = (total + (size_t)threads - 1) / (size_t)threads;
    return (int)std::max<size_t>(1, std::min<size_t>(g, (size_t)1 << 20));
}

// Page-locked staging buffer of the calling thread (input and output conversions of the large matrices).
inline unsigned char* bl_pinned(size_t bytes) {
    struct Buf { unsigned char* p = nullptr; size_t cap = 0; ~Buf() { if (p) cudaFreeHost(p); } };
    thread_local Buf b;
    if (bytes > b.cap) {
        if (b.p) cudaFreeHost(b.p);
        b.p = nullptr;
        b.cap = 0;
        size_t cap = (size_t)1 << 20;
        while (cap < bytes) cap <<= 1;
        if (cudaMallocHost((void**)&b.p, cap) != cudaSuccess) { cudaGetLastError(); b.p = nullptr; return nullptr; }
        b.cap = cap;
    }
    return b.p;
}

__host__ __device__ inline unsigned long long bl_mix64(unsigned long long z);   // splitmix64 (test matrices, random blocks)
__host__ __device__ inline int bl_imin(int a, int b) { return a < b ? a : b; }
__host__ __device__ inline int bl_imax(int a, int b) { return a > b ? a : b; }
__device__ inline unsigned bl_dadd(unsigned a, unsigned b, unsigned long long p) { const unsigned long long s = (unsigned long long)a + b; return (unsigned)(s >= p ? s - p : s); }
__device__ inline unsigned bl_dsub(unsigned a, unsigned b, unsigned long long p) { return a >= b ? a - b : (unsigned)(a + p - b); }
__device__ inline unsigned bl_dcomb(unsigned c, unsigned r, int mode, unsigned long long p) {
    return mode == 0 ? r : (mode == 1 ? bl_dadd(c, r, p) : bl_dsub(c, r, p));
}

// =====================================================================================================
//  Elementwise kernels and data movement
// =====================================================================================================
__global__ void bl_set_kernel(unsigned* X, int rows, int cols, size_t ld, unsigned v) {
    const size_t total = (size_t)rows * cols;
    for (size_t o = (size_t)blockIdx.x * blockDim.x + threadIdx.x; o < total; o += (size_t)gridDim.x * blockDim.x)
        X[(o / (size_t)cols) * ld + o % (size_t)cols] = v;
}
// M[i][i] += v for i < count
__global__ void bl_add_diag_kernel(unsigned* M, size_t ld, int count, unsigned v, unsigned long long p) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < count) M[(size_t)i * ld + i] = bl_dadd(M[(size_t)i * ld + i], v, p);
}
// M[rows[t]][c0 + t] += v for t < count
__global__ void bl_add_at_kernel(unsigned* M, size_t ld, const int* rows, int c0, int count, unsigned v, unsigned long long p) {
    const int t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t < count) { unsigned* e = &M[(size_t)rows[t] * ld + c0 + t]; *e = bl_dadd(*e, v, p); }
}
// out[a][b] = (neg ? -1 : 1) M[ri ? ri[a] : r0 + a][ci ? ci[b] : c0 + b]
__global__ void bl_gather_kernel(const unsigned* M, size_t ldm, const int* ri, int r0, const int* ci, int c0,
    unsigned* out, size_t ldo, int nr, int nc, int neg, unsigned long long p) {
    const size_t total = (size_t)nr * nc;
    for (size_t o = (size_t)blockIdx.x * blockDim.x + threadIdx.x; o < total; o += (size_t)gridDim.x * blockDim.x) {
        const int a = (int)(o / (size_t)nc), b = (int)(o % (size_t)nc);
        const unsigned v = M[(size_t)(ri ? ri[a] : r0 + a) * ldm + (size_t)(ci ? ci[b] : c0 + b)];
        out[(size_t)a * ldo + b] = (neg && v) ? (unsigned)(p - v) : v;
    }
}
// out (cols x rows, ld = rows) = M^T (M rows x cols, ld = ldm); 32 x 32 tiles through shared memory, block 32 x 8.
__global__ void bl_transpose_kernel(const unsigned* M, size_t ldm, int rows, int cols, unsigned* out) {
    __shared__ unsigned tile[32][33];
    const int bx = blockIdx.x * 32;
    for (long long by = (long long)blockIdx.y * 32; by < rows; by += (long long)gridDim.y * 32) {   // row tiles beyond the grid limit
        for (int k = threadIdx.y; k < 32; k += 8) {
            const long long i = by + k;
            const int j = bx + threadIdx.x;
            if (i < rows && j < cols) tile[k][threadIdx.x] = M[(size_t)i * ldm + j];
        }
        __syncthreads();
        for (int k = threadIdx.y; k < 32; k += 8) {
            const int j = bx + k;
            const long long i = by + threadIdx.x;
            if (j < cols && i < rows) out[(size_t)j * rows + (size_t)i] = tile[threadIdx.x][k];
        }
        __syncthreads();
    }
}
// dst[ri[a]][b] = (neg ? -1 : 1) src[a][b]
__global__ void bl_scatter_rows_kernel(unsigned* dst, size_t ldd, const int* ri, const unsigned* src, size_t lds,
    int nr, int nc, int neg, unsigned long long p) {
    const size_t total = (size_t)nr * nc;
    for (size_t o = (size_t)blockIdx.x * blockDim.x + threadIdx.x; o < total; o += (size_t)gridDim.x * blockDim.x) {
        const int a = (int)(o / (size_t)nc), b = (int)(o % (size_t)nc);
        const unsigned v = src[(size_t)a * lds + b];
        dst[(size_t)ri[a] * ldd + b] = (neg && v) ? (unsigned)(p - v) : v;
    }
}

// flag[0] = 1 if M (rows x cols) is not c I with c = M[0][0]; flag[1] = c
__global__ void bl_scalar_check_kernel(const unsigned* M, int rows, int cols, int* flag) {
    const unsigned c = M[0];
    const size_t total = (size_t)rows * cols;
    for (size_t o = (size_t)blockIdx.x * blockDim.x + threadIdx.x; o < total; o += (size_t)gridDim.x * blockDim.x) {
        const size_t i = o / (size_t)cols, j = o % (size_t)cols;
        if (M[o] != (i == j ? c : 0u)) flag[0] = 1;
    }
    if (blockIdx.x == 0 && threadIdx.x == 0) flag[1] = (int)c;
}
// Every column: the first nonzero row r becomes 1 (column scaled by its inverse); piv[c] = r (-1: zero column)
__global__ void bl_norm_cols_kernel(unsigned* Z, int rows, int cols, size_t ld, int* piv, unsigned long long p, unsigned long long magic) {
    const int c = blockIdx.x * blockDim.x + threadIdx.x;
    if (c >= cols) return;
    int r = 0;
    while (r < rows && Z[(size_t)r * ld + c] == 0u) ++r;
    piv[c] = r < rows ? r : -1;
    if (r >= rows) return;
    const unsigned long long inv = bl_inv_mod(Z[(size_t)r * ld + c], (unsigned)p);
    for (int i = r; i < rows; ++i) {
        unsigned* e = &Z[(size_t)i * ld + c];
        *e = (unsigned)bl_red64((unsigned long long) * e * inv, p, magic);
    }
}

inline void bl_dev_set(BlGpuCtx& g, unsigned* X, int rows, int cols, size_t ld, unsigned v) {
    if (rows <= 0 || cols <= 0) return;
    if (v == 0u && ld == (size_t)cols) { BL_CUDA_CHECK(cudaMemsetAsync(X, 0, (size_t)rows * cols * 4, g.s)); return; }
    bl_set_kernel << <bl_grid((size_t)rows * cols, 256), 256, 0, g.s >> > (X, rows, cols, ld, v);
    BL_CUDA_CHECK(cudaGetLastError());
}
// Copy of a rows x cols block between device buffers with leading dimensions.
inline void bl_dev_copy2d(BlGpuCtx& g, unsigned* dst, size_t ldd, const unsigned* src, size_t lds, int rows, int cols) {
    if (rows <= 0 || cols <= 0) return;
    BL_CUDA_CHECK(cudaMemcpy2DAsync(dst, ldd * 4, src, lds * 4, (size_t)cols * 4, (size_t)rows, cudaMemcpyDeviceToDevice, g.s));
}
inline void bl_upload_idx(BlGpuCtx& g, BlDevMem& d, const std::vector<int>& v) {
    d.alloc(std::max<size_t>(v.size(), 1) * sizeof(int));
    if (!v.empty()) BL_CUDA_CHECK(cudaMemcpyAsync(d.ptr, v.data(), v.size() * sizeof(int), cudaMemcpyHostToDevice, g.s));
}

// =====================================================================================================
//  Modular matrix product C (=, +=, -=) A B mod p (row-major, leading dimensions, entries < p < 2^31)
//    Tensor cores: the exact integer product is assembled from INT8 GEMMs (cuBLAS, int32 accumulation) by the
//    exact plan with the fewest GEMMs for (p, k): 7-bit limbs (L^2 GEMMs), Karatsuba on balanced 7-bit digits
//    (L(L+1)/2) or residues modulo 8-bit moduli with an explicit CRT (one GEMM per modulus). The output is
//    computed in tiles whose planes fit a workspace budget. Short inner dimensions (k <= BL_CC_MAX_K) and the
//    fallback use a CUDA-core kernel.
// =====================================================================================================
#define BL_CC_MAX_K 64

// CUDA-core product: 64 x 64 output tiles, 256 threads with 4 x 4 outputs each (rows ty + 16 i, columns tx + 16 j),
// inner dimension in steps of 16 through shared memory. The 64-bit accumulators stay below 2^63 by subtracting
// sub63 = floor(2^63 / p) p after every product, or (LAZY) after every 16 products when 16 (p-1)^2 + p <= 2^63
// (p < 2^29.5). A is row-major (lda) or, with at != 0, stored transposed (A(i,t) = A[t lda + i]); B row t is
// B[(brow ? brow[t] : t) ldb ...]; inner length q, or *dq if dq is set.
template <bool LAZY>
__global__ void __launch_bounds__(256) bl_gemm_cc_kernel(int m, int q, const int* dq, int n, const unsigned* A, size_t lda, int at,
    const unsigned* B, size_t ldb, const int* brow, unsigned* C, size_t ldc, int mode,
    unsigned long long p, unsigned long long magic, unsigned long long sub63) {
    __shared__ unsigned sA[64][17];
    __shared__ unsigned sB[16][65];
    const int tid = threadIdx.x, tx = tid & 15, ty = tid >> 4;
    const int r0 = blockIdx.y * 64, cb = blockIdx.x * 64;
    const int qq = dq ? *dq : q;
    unsigned long long acc[4][4];
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) acc[i][j] = 0ULL;
    for (int t0 = 0; t0 < qq; t0 += 16) {
        for (int l = 0; l < 4; ++l) {
            const int e = tid + 256 * l;
            if (at) { const int t = e >> 6, r = e & 63; sA[r][t] = (r0 + r < m && t0 + t < qq) ? A[(size_t)(t0 + t) * lda + r0 + r] : 0u; }
            else { const int r = e >> 4, t = e & 15; sA[r][t] = (r0 + r < m && t0 + t < qq) ? A[(size_t)(r0 + r) * lda + t0 + t] : 0u; }
            const int tb = e >> 6, c = e & 63;
            sB[tb][c] = (t0 + tb < qq && cb + c < n) ? B[(size_t)(brow ? brow[t0 + tb] : t0 + tb) * ldb + cb + c] : 0u;
        }
        __syncthreads();
        for (int t = 0; t < 16; ++t) {
            unsigned a[4], b[4];
            for (int i = 0; i < 4; ++i) a[i] = sA[ty + 16 * i][t];
            for (int j = 0; j < 4; ++j) b[j] = sB[t][tx + 16 * j];
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j) {
                    acc[i][j] += (unsigned long long)a[i] * b[j];
                    if (!LAZY && acc[i][j] >= (1ULL << 63)) acc[i][j] -= sub63;
                }
        }
        if (LAZY)
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j)
                    if (acc[i][j] >= (1ULL << 63)) acc[i][j] -= sub63;
        __syncthreads();
    }
    for (int i = 0; i < 4; ++i) {
        const int r = r0 + ty + 16 * i;
        if (r >= m) continue;
        for (int j = 0; j < 4; ++j) {
            const int c = cb + tx + 16 * j;
            if (c < n) {
                unsigned* e = C + (size_t)r * ldc + c;
                *e = bl_dcomb(*e, (unsigned)bl_red64(acc[i][j], p, magic), mode, p);
            }
        }
    }
}

inline void bl_gemm_cc(BlGpuCtx& g, int m, int q, const int* dq, int n, const unsigned* A, size_t lda, int at,
    const unsigned* B, size_t ldb, const int* brow, unsigned* C, size_t ldc, int mode, unsigned long long p, unsigned long long magic) {
    if (m <= 0 || n <= 0) return;
    const unsigned long long sub63 = ((1ULL << 63) / p) * p, pm1 = p - 1;
    const bool lazy = pm1 * pm1 <= ((1ULL << 63) - p) / 16;
    const long long band = 65535LL * 64;                         // rows per launch (gridDim.y <= 65535)
    for (long long r0 = 0; r0 < m; r0 += band) {
        const int mr = (int)std::min<long long>(band, m - r0);
        const unsigned* Ar = at ? A + r0 : A + (size_t)r0 * lda;
        unsigned* Cr = C + (size_t)r0 * ldc;
        const dim3 grid((unsigned)((n + 63) / 64), (unsigned)((mr + 63) / 64));
        if (lazy)
            bl_gemm_cc_kernel<true> << <grid, 256, 0, g.s >> > (mr, q, dq, n, Ar, lda, at, B, ldb, brow, Cr, ldc, mode, p, magic, sub63);
        else
            bl_gemm_cc_kernel<false> << <grid, 256, 0, g.s >> > (mr, q, dq, n, Ar, lda, at, B, ldb, brow, Cr, ldc, mode, p, magic, sub63);
        BL_CUDA_CHECK(cudaGetLastError());
    }
}

inline int bl_round16(int x) { return (x + 15) & ~15; }

// ---------------------------------------------------------------------------------------------------
//  Exact int8 schemes. A plan says how one modular product is assembled from int8 x int8 -> int32 GEMMs.
//  Karatsuba and multi-modular use the representative x - p for entries x > (p-1)/2, which halves the
//  magnitudes; the plan with the fewest GEMMs for (p, k) is used.
// ---------------------------------------------------------------------------------------------------
#define BL_MAXP 16                                // most int8 planes per operand / int32 planes per output
enum { BL_SCH_LIMB = 0, BL_SCH_KARA = 1, BL_SCH_CRT = 2, BL_SCH_COUNT = 3 };
static const char* const bl_scheme_names[BL_SCH_COUNT] = { "7-bit limbs", "Karatsuba", "multi-modular" };
static std::atomic<int> g_bl_scheme_mask{ 7 };    // schemes in use (bit s); the exactness probe clears failing ones
static std::atomic<int> g_bl_scheme_force{ -1 };  // self-tests: this scheme whenever it is exact
static size_t g_bl_gemm_ws = (size_t)3 << 30;     // most device memory one product may use for its planes (bytes)

struct BlGemmPlan {
    int scheme = -1;                      // -1: no exact plan for this inner dimension
    int L = 0;                            // limbs, balanced digits or moduli
    int nin = 0, nout = 0, ngemm = 0;     // int8 planes per operand, int32 output planes, GEMMs per output tile
    int kmax = 0;                         // largest padded inner dimension for which the plan is exact
    unsigned long long p = 0, h = 0;      // h = (p-1)/2
    unsigned long long koff = 0;          // Karatsuba: multiple of p above every |coefficient|
    unsigned long long Mneg = 0;          // multi-modular: (p - M mod p) mod p, M = product of the moduli
    unsigned long long w[BL_MAXP] = {};        // weights 2^(7s) mod p
    unsigned long long mmagic[BL_MAXP] = {};   // floor((2^64-1) / m_i)
    unsigned mm32[BL_MAXP] = {};               // floor((2^32-1) / m_i)
    unsigned long long W[BL_MAXP] = {};        // u_i (M/m_i) mod p, u_i = (M/m_i)^{-1} mod m_i
    unsigned long long F[BL_MAXP] = {};        // round(u_i 2^40 / m_i)
    unsigned m[BL_MAXP] = {}, pm[BL_MAXP] = {}, c31[BL_MAXP] = {};   // moduli, p mod m_i, 2^31 mod m_i
    int pi[BL_MAXP] = {}, pj[BL_MAXP] = {};         // Karatsuba: digit pair (i, j) of sum plane L + q
    int pa[BL_MAXP] = {}, pb[BL_MAXP] = {};         // Karatsuba: the same pair by plane index (pa[L + q] = pi[q])
};

// Pairwise coprime moduli up to 256, largest first: 256, 255, 253, 251, 247, 241, 239, 233, ...
inline const std::vector<unsigned>& bl_crt_moduli() {
    static const std::vector<unsigned> mods = [] {
        std::vector<unsigned> v;
        for (unsigned m = 256; m >= 129 && v.size() < (size_t)BL_MAXP; --m) {
            bool ok = true;
            for (unsigned q : v) {
                unsigned a = m, b = q;
                while (b) { const unsigned t = a % b; a = b; b = t; }
                ok = ok && a == 1u;
            }
            if (ok) v.push_back(m);
        }
        return v;
        }();
    return mods;
}

inline unsigned long long bl_inv_any(unsigned long long a, unsigned long long m) {   // a^{-1} mod m, gcd(a, m) = 1
    long long t = 0, nt = 1, r = (long long)m, nr = (long long)(a % m);
    while (nr) {
        const long long q = r / nr, x = t - q * nt, y = r - q * nr;
        t = nt; nt = x; r = nr; nr = y;
    }
    return (unsigned long long)(t < 0 ? t + (long long)m : t);
}

inline int bl_kara_digits(unsigned long long p) {           // balanced digits in [-64, 63] for |x| <= (p-1)/2
    const unsigned long long h = (p - 1) / 2;
    int L = 1;
    for (unsigned long long cap = 63; cap < h; cap = cap * 128 + 63) ++L;
    return L;
}

// Plan of scheme s for entries mod p and padded inner dimension kp; scheme = -1 if s is not exact for kp.
//   limbs      digits (x >> 7s) & 127; L^2 GEMMs accumulated per diagonal       exact if L kp 127^2 < 2^31
//   Karatsuba  balanced digits d_s; GEMMs d_i d_i and (d_i + d_j)(d_i + d_j)      exact if g kp 2^14 < 2^31
//              (pair sums fit int8), sums with the same i + j accumulated (g of them); L(L+1)/2 GEMMs
//   multi-mod  balanced residues mod t moduli, one GEMM each, explicit CRT        exact if kp 2^14 < 2^31 and
//              back to mod p (rounding term in 40-bit fixed point)                prod m_i > 2 kp ((p-1)/2)^2
inline BlGemmPlan bl_plan_for(int s, unsigned long long p, int kp) {
    BlGemmPlan P;
    const unsigned long long I31 = 2147483647ULL;
    P.p = p;
    P.h = (p - 1) / 2;
    auto weights = [&](int count) {
        unsigned long long w = 1 % p;
        for (int u = 0; u < count; ++u) { P.w[u] = w; w = w * 128 % p; }
        };
    if (s == BL_SCH_LIMB) {
        const int L = bl_limb_count(p);
        const unsigned long long kmax = (I31 / (16129ULL * (unsigned long long)L)) & ~15ULL;
        if (2 * L - 1 > BL_MAXP || (unsigned long long)kp > kmax) return P;
        P.L = L; P.nin = L; P.nout = 2 * L - 1; P.ngemm = L * L;
        P.kmax = (int)std::min<unsigned long long>(kmax, 1ULL << 30);
        weights(P.nout);
    }
    else if (s == BL_SCH_KARA) {
        const int L = bl_kara_digits(p), npair = L * (L - 1) / 2, gmax = L / 2;
        const unsigned long long kq = gmax ? I31 / (16384ULL * (unsigned long long)gmax) : I31;
        const unsigned long long kmax = std::min(I31 / 4096ULL, kq) & ~15ULL;
        if (L + npair > BL_MAXP || 2 * L - 1 > BL_MAXP || (unsigned long long)kp > kmax) return P;
        P.L = L; P.nin = L + npair; P.nout = L + (L >= 2 ? 2 * L - 3 : 0); P.ngemm = L + npair;
        P.kmax = (int)std::min<unsigned long long>(kmax, 1ULL << 30);
        int q = 0;
        for (int i = 0; i < L; ++i)
            for (int j = i + 1; j < L; ++j) { P.pi[q] = i; P.pj[q] = j; P.pa[L + q] = i; P.pb[L + q] = j; ++q; }
        weights(2 * L - 1);
        P.koff = p * ((1ULL << 40) / p + 1);     // every coefficient is below 2^37 in magnitude
    }
    else {
        const std::vector<unsigned>& mods = bl_crt_moduli();
        if (kp > 131056) return P;
        const double hb = std::log2((double)(P.h ? P.h : 1)), need = 1.0 + std::log2((double)kp) + 2.0 * hb + 0.01;
        double have = 0;
        int t = 0;
        while (t < (int)mods.size() && have < need) have += std::log2((double)mods[(size_t)t++]);
        if (have < need) return P;
        P.L = t; P.nin = t; P.nout = t; P.ngemm = t;
        P.kmax = (int)std::min(131056.0, std::floor(std::exp2(have - 0.01 - 1.0 - 2.0 * hb) / 16.0) * 16.0);
        unsigned long long Mp = 1 % p;
        for (int i = 0; i < t; ++i) Mp = Mp * mods[(size_t)i] % p;
        P.Mneg = (p - Mp) % p;
        for (int i = 0; i < t; ++i) {
            const unsigned mi = mods[(size_t)i];
            unsigned long long Mi_p = 1 % p, Mi_m = 1 % mi;
            for (int j = 0; j < t; ++j)
                if (j != i) { Mi_p = Mi_p * mods[(size_t)j] % p; Mi_m = Mi_m * (mods[(size_t)j] % mi) % mi; }
            const unsigned long long u = bl_inv_any(Mi_m, mi);
            P.m[i] = mi;
            P.mmagic[i] = ~0ULL / mi;
            P.mm32[i] = 0xFFFFFFFFu / mi;
            P.pm[i] = (unsigned)(p % mi);
            P.c31[i] = (unsigned)((1ULL << 31) % mi);
            P.W[i] = u % p * Mi_p % p;
            P.F[i] = ((u << 40) + mi / 2) / mi;
        }
    }
    P.scheme = s;
    return P;
}

// The exact plan with the fewest GEMMs (then fewest output planes) among the schemes in use.
inline BlGemmPlan bl_gemm_plan(unsigned long long p, int kp) {
    const int mask = g_bl_scheme_mask.load(), force = g_bl_scheme_force.load();
    BlGemmPlan best;
    for (int s = 0; s < BL_SCH_COUNT; ++s) {
        if (!((mask >> s) & 1)) continue;
        const BlGemmPlan c = bl_plan_for(s, p, kp);
        if (c.scheme < 0) continue;
        if (s == force) return c;
        if (best.scheme < 0 || c.ngemm < best.ngemm || (c.ngemm == best.ngemm && c.nout < best.nout)) best = c;
    }
    return best;
}

// Short description of the plan used for k x k products, e.g. "Karatsuba, 6 int8 GEMMs".
inline std::string bl_plan_text(unsigned long long p, int k) {
    const BlGemmPlan P = bl_gemm_plan(p, bl_round16(std::max(k, 1)));
    if (P.scheme < 0) return "no exact int8 plan";
    return std::string(bl_scheme_names[P.scheme]) + ", " + std::to_string(P.ngemm) + " int8 GEMMs";
}

#if BL_USE_TENSOR_GEMM
// The kernels below are instantiated per scheme S (the Karatsuba combine also per digit count), and their loops
// over planes run to compile-time bounds (BL_MAXP / BL_KARA_MAXL with guards, or the digit count), so per-entry
// digits, packed plane words and product planes stay in registers.
#define BL_KARA_MAXL 5                            // L + L(L-1)/2 <= BL_MAXP

// Digit `idx` (< BL_KARA_MAXL) of d without dynamic register indexing.
__device__ inline int bl_sel_digit(const int (&d)[BL_KARA_MAXL], int idx) {
    int v = 0;
#pragma unroll
    for (int t = 0; t < BL_KARA_MAXL; ++t) if (t == idx) v = d[t];
    return v;
}

// int8 planes of one entry v (0 <= v < p): w[s] |= (byte of plane s) << sh for s < P.nin.
template <int S>
__device__ inline void bl_split_entry(const BlGemmPlan& P, unsigned v, unsigned (&w)[BL_MAXP], int sh) {
    if (S == BL_SCH_LIMB) {
#pragma unroll
        for (int s = 0; s < BL_MAXP; ++s) if (s < P.L) w[s] |= ((v >> (7 * s)) & 127u) << sh;
        return;
    }
    const bool neg = v > P.h;
    if (S == BL_SCH_KARA) {
        int x = neg ? (int)((long long)v - (long long)P.p) : (int)v;   // |x| <= (p-1)/2 < 2^30
        int d[BL_KARA_MAXL];
#pragma unroll
        for (int s = 0; s < BL_KARA_MAXL; ++s) {
            int t = x & 127;
            if (t >= 64) t -= 128;
            d[s] = t;
            x = (x - t) >> 7;                                          // exact: x - t is a multiple of 128
        }
#pragma unroll
        for (int s = 0; s < BL_MAXP; ++s) {
            if (s >= P.nin) break;
            const int val = s < P.L ? bl_sel_digit(d, s) : bl_sel_digit(d, P.pa[s]) + bl_sel_digit(d, P.pb[s]);
            w[s] |= ((unsigned)val & 255u) << sh;
        }
        return;
    }
#pragma unroll
    for (int s = 0; s < BL_MAXP; ++s) {
        if (s >= P.L) break;
        const unsigned mi = P.m[s];
        unsigned r = v - __umulhi(v, P.mm32[s]) * mi;                  // v mod m_i: the estimate is at most 2 short
        if (r >= mi) r -= mi;
        if (r >= mi) r -= mi;
        if (neg) r = r >= P.pm[s] ? r - P.pm[s] : r + mi - P.pm[s];
        w[s] |= ((unsigned)(r >= (mi + 1) / 2 ? (int)r - (int)mi : (int)r) & 255u) << sh;
    }
}

// Karatsuba with KL (= P.L) digits: the coefficient of 128^s is the square plane d_{s/2} (s even) plus the pair-sum
// plane L+s-1 (planes L..3L-4 hold sum_{i<j, i+j=s} (d_i+d_j)(e_i+e_j)) minus the square planes d_i, d_j of those pairs.
// Every plane is read once and every index is a compile-time constant, so nothing leaves the registers.
template <int KL>
__device__ inline unsigned bl_kara_combine_entry(const BlGemmPlan& P, const int* c, size_t plane, unsigned long long magic) {
    constexpr int NO = KL < 1 ? 1 : KL + (KL >= 2 ? 2 * KL - 3 : 0);   // KL = 0: never called (other schemes)
    const unsigned long long p = P.p;
    int v[NO];
#pragma unroll
    for (int u = 0; u < NO; ++u) v[u] = c[(size_t)u * plane];
    unsigned long long acc = 0;
#pragma unroll
    for (int s = 0; s < 2 * KL - 1; ++s) {
        long long cf = 0;
        if (!(s & 1)) cf += v[s >> 1];
        if (s >= 1 && s <= 2 * KL - 3) cf += v[KL + s - 1];
#pragma unroll
        for (int i = 0; i < KL; ++i) {
            const int j = s - i;
            if (i < j && j < KL) cf -= (long long)v[i] + v[j];
        }
        acc = bl_red64(acc + bl_red64((unsigned long long)(cf + (long long)P.koff), p, magic) * P.w[s], p, magic);
    }
    return (unsigned)acc;
}

// The product entry mod p from its int32 planes c[u * plane] (limb and multi-modular schemes; Karatsuba above).
template <int S>
__device__ inline unsigned bl_combine_entry(const BlGemmPlan& P, const int* c, size_t plane, unsigned long long magic) {
    const unsigned long long p = P.p;
    unsigned long long acc = 0;
    if (S == BL_SCH_LIMB) {
#pragma unroll
        for (int u = 0; u < BL_MAXP; ++u) {
            if (u >= P.nout) break;
            acc = bl_red64(acc + (unsigned long long)(unsigned)c[(size_t)u * plane] * P.w[u], p, magic);
        }
        return (unsigned)acc;
    }
    unsigned long long k40 = 0;                      // y = sum r_i u_i M/m_i - M round(sum r_i u_i / m_i)
#pragma unroll
    for (int i = 0; i < BL_MAXP; ++i) {
        if (i >= P.L) break;
        const unsigned mi = P.m[i];
        unsigned r = (unsigned)bl_red64((unsigned long long)((long long)c[(size_t)i * plane] + 2147483648LL), mi, P.mmagic[i]);
        r = r >= P.c31[i] ? r - P.c31[i] : r + mi - P.c31[i];
        acc += (unsigned long long)r * P.W[i];
        k40 += (unsigned long long)r * P.F[i];
    }
    return (unsigned)bl_red64(acc + ((k40 + (1ULL << 39)) >> 40) * P.Mneg, p, magic);
}

// int8 planes of a rows x cols block of X (leading dimension ldx), zero padded to prows x pcols (multiples of 16),
// stored row-major or (transposed != 0) as the pcols x prows transpose; plane s starts at out + s * plane.
// Each thread forms 4 consecutive bytes of every plane (one 32-bit store per plane); in the transposed layout tiles
// of 64 x 32 entries pass through shared memory (grid: column tiles x row tiles), so reads and writes are coalesced.
template <int S>
__global__ void __launch_bounds__(256) bl_split_kernel(const unsigned* X, int rows, int cols, size_t ldx, int prows, int pcols,
    int transposed, BlGemmPlan P, signed char* out, size_t plane) {
    __shared__ unsigned tile[64][33];
    const int tid = threadIdx.x;
    const size_t pw = plane >> 2;
    if (!transposed) {
        const size_t g4 = (size_t)(pcols >> 2), total = (size_t)prows * g4;
        for (size_t o = (size_t)blockIdx.x * blockDim.x + tid; o < total; o += (size_t)gridDim.x * blockDim.x) {
            const int i = (int)(o / g4), j = (int)(o % g4) << 2;
            unsigned w[BL_MAXP];
#pragma unroll
            for (int s = 0; s < BL_MAXP; ++s) w[s] = 0u;
#pragma unroll
            for (int t = 0; t < 4; ++t)
                bl_split_entry<S>(P, (i < rows && j + t < cols) ? X[(size_t)i * ldx + j + t] : 0u, w, 8 * t);
            unsigned* dst = (unsigned*)(out + (size_t)i * pcols + j);
#pragma unroll
            for (int s = 0; s < BL_MAXP; ++s) if (s < P.nin) dst[(size_t)s * pw] = w[s];
        }
        return;
    }
    const int tx = tid & 31, ty = tid >> 5;
    for (int i0 = blockIdx.y * 64; i0 < prows; i0 += gridDim.y * 64)
        for (int j0 = blockIdx.x * 32; j0 < pcols; j0 += gridDim.x * 32) {
            for (int r = ty; r < 64; r += 8) {
                const int i = i0 + r, j = j0 + tx;
                tile[r][tx] = (i < rows && j < cols) ? X[(size_t)i * ldx + j] : 0u;
            }
            __syncthreads();
            for (int it = tid; it < 512; it += 256) {            // 32 output rows (columns j) x 16 groups of 4 rows i
                const int jj = it >> 4, gi = (it & 15) << 2;
                if (j0 + jj >= pcols || i0 + gi >= prows) continue;
                unsigned w[BL_MAXP];
#pragma unroll
                for (int s = 0; s < BL_MAXP; ++s) w[s] = 0u;
#pragma unroll
                for (int t = 0; t < 4; ++t) bl_split_entry<S>(P, tile[gi + t][jj], w, 8 * t);
                unsigned* o = (unsigned*)(out + (size_t)(j0 + jj) * prows + i0 + gi);
#pragma unroll
                for (int s = 0; s < BL_MAXP; ++s) if (s < P.nin) o[(size_t)s * pw] = w[s];
            }
            __syncthreads();
        }
}

// C (m x n, ldc) (mode) the product assembled from the int32 planes Cu (row-major, ld = ldcu, plane stride).
// KL: the Karatsuba digit count when S == BL_SCH_KARA (then P.L == KL), else 0.
template <int S, int KL>
__global__ void __launch_bounds__(256) bl_combine_kernel(const int* Cu, size_t plane, int m, int n, int ldcu, BlGemmPlan P,
    unsigned* C, size_t ldc, int mode, unsigned long long magic) {
    const size_t total = (size_t)m * n;
    for (size_t o = (size_t)blockIdx.x * blockDim.x + threadIdx.x; o < total; o += (size_t)gridDim.x * blockDim.x) {
        const int i = (int)(o / (size_t)n), j = (int)(o % (size_t)n);
        unsigned* e = C + (size_t)i * ldc + j;
        const int* c = Cu + (size_t)i * ldcu + j;
        unsigned r;
        if (S == BL_SCH_KARA) r = bl_kara_combine_entry<KL>(P, c, plane, magic);
        else r = bl_combine_entry<S>(P, c, plane, magic);
        *e = bl_dcomb(*e, r, mode, P.p);
    }
}

// Launchers: the kernel instance of the plan's scheme.
inline void bl_split_launch(dim3 grid, int threads, cudaStream_t s, const unsigned* X, int rows, int cols, size_t ldx, int prows,
    int pcols, int transposed, const BlGemmPlan& P, signed char* out, size_t plane) {
    if (P.scheme == BL_SCH_LIMB) bl_split_kernel<BL_SCH_LIMB> << <grid, threads, 0, s >> > (X, rows, cols, ldx, prows, pcols, transposed, P, out, plane);
    else if (P.scheme == BL_SCH_KARA) bl_split_kernel<BL_SCH_KARA> << <grid, threads, 0, s >> > (X, rows, cols, ldx, prows, pcols, transposed, P, out, plane);
    else bl_split_kernel<BL_SCH_CRT> << <grid, threads, 0, s >> > (X, rows, cols, ldx, prows, pcols, transposed, P, out, plane);
}
inline void bl_combine_launch(dim3 grid, int threads, cudaStream_t s, const int* Cu, size_t plane, int m, int n, int ldcu,
    const BlGemmPlan& P, unsigned* C, size_t ldc, int mode, unsigned long long magic) {
    if (P.scheme == BL_SCH_LIMB) bl_combine_kernel<BL_SCH_LIMB, 0> << <grid, threads, 0, s >> > (Cu, plane, m, n, ldcu, P, C, ldc, mode, magic);
    else if (P.scheme == BL_SCH_KARA) {
        switch (P.L) {
        case 1: bl_combine_kernel<BL_SCH_KARA, 1> << <grid, threads, 0, s >> > (Cu, plane, m, n, ldcu, P, C, ldc, mode, magic); break;
        case 2: bl_combine_kernel<BL_SCH_KARA, 2> << <grid, threads, 0, s >> > (Cu, plane, m, n, ldcu, P, C, ldc, mode, magic); break;
        case 3: bl_combine_kernel<BL_SCH_KARA, 3> << <grid, threads, 0, s >> > (Cu, plane, m, n, ldcu, P, C, ldc, mode, magic); break;
        case 4: bl_combine_kernel<BL_SCH_KARA, 4> << <grid, threads, 0, s >> > (Cu, plane, m, n, ldcu, P, C, ldc, mode, magic); break;
        default: bl_combine_kernel<BL_SCH_KARA, 5> << <grid, threads, 0, s >> > (Cu, plane, m, n, ldcu, P, C, ldc, mode, magic); break;
        }
    }
    else bl_combine_kernel<BL_SCH_CRT, 0> << <grid, threads, 0, s >> > (Cu, plane, m, n, ldcu, P, C, ldc, mode, magic);
}


// One int8 GEMM of planes: Cu (mp x np, row-major) = As (mp x kp) * Bs + beta * Cu.
// Row-major C = A B is column-major C^T = B^T A^T. Layout 1: Bs is kp x np row-major (op N);
// layout 2: Bs is stored transposed, np x kp row-major (op T).
inline cublasStatus_t bl_cublas_i8(cublasHandle_t h, int mode, int mp, int kp, int np,
    const signed char* As, const signed char* Bs, int* Cu, int beta) {
    const int alpha = 1;
    if (mode == 1)
        return cublasGemmEx(h, CUBLAS_OP_N, CUBLAS_OP_N, np, mp, kp, &alpha, Bs, CUDA_R_8I, np, As, CUDA_R_8I, kp,
            &beta, Cu, CUDA_R_32I, np, CUBLAS_COMPUTE_32I, CUBLAS_GEMM_DEFAULT);
    return cublasGemmEx(h, CUBLAS_OP_T, CUBLAS_OP_N, np, mp, kp, &alpha, Bs, CUDA_R_8I, kp, As, CUDA_R_8I, kp,
        &beta, Cu, CUDA_R_32I, np, CUBLAS_COMPUTE_32I, CUBLAS_GEMM_DEFAULT);
}

// The int8 GEMMs of one output tile (mp x np) under plan P.
inline void bl_tile_gemms(BlGpuCtx& g, int tmode, const BlGemmPlan& P, int mp, int kp, int np,
    const signed char* As, size_t planeA, const signed char* Bs, size_t planeB, int* Cu, size_t planeC) {
    auto one = [&](int a, int b, int c, int beta) {
        const cublasStatus_t st = bl_cublas_i8(g.h, tmode, mp, kp, np, As + (size_t)a * planeA, Bs + (size_t)b * planeB,
            Cu + (size_t)c * planeC, beta);
        if (st != CUBLAS_STATUS_SUCCESS) throw bl_cuda_error("cublasGemmEx (int8) returned status " + std::to_string((int)st));
        };
    if (P.scheme == BL_SCH_LIMB) {                    // diagonal u accumulates the limb products s + t = u
        for (int u = 0; u < P.nout; ++u)
            for (int s = std::max(0, u - (P.L - 1)), beta = 0; s <= std::min(u, P.L - 1); ++s, beta = 1) one(s, u - s, u, beta);
    }
    else if (P.scheme == BL_SCH_KARA) {               // squares d_i d_i, then the pair sums grouped by i + j
        for (int i = 0; i < P.L; ++i) one(i, i, i, 0);
        for (int s = 1; s <= 2 * P.L - 3; ++s)
            for (int q = 0, beta = 0; q < P.nin - P.L; ++q)
                if (P.pi[q] + P.pj[q] == s) { one(P.L + q, P.L + q, P.L + s - 1, beta); beta = 1; }
    }
    else
        for (int i = 0; i < P.L; ++i) one(i, i, i, 0);
}
#endif

// Device memory available now: free memory plus memory cached (unused) by the stream-ordered pool.
inline size_t bl_dev_available() {
    size_t fr = 0, tot = 0;
    if (cudaMemGetInfo(&fr, &tot) != cudaSuccess) { cudaGetLastError(); return (size_t)8 << 30; }
    int dev = 0;
    cudaMemPool_t pool;
    unsigned long long res = 0, used = 0;
    if (cudaGetDevice(&dev) == cudaSuccess && cudaDeviceGetDefaultMemPool(&pool, dev) == cudaSuccess) {
        if (cudaMemPoolGetAttribute(pool, cudaMemPoolAttrReservedMemCurrent, &res) != cudaSuccess) res = 0;
        if (cudaMemPoolGetAttribute(pool, cudaMemPoolAttrUsedMemCurrent, &used) != cudaSuccess) used = res;
    }
    cudaGetLastError();
    return fr + (size_t)(res > used ? res - used : 0);
}

// Device memory a product may use for its planes now: g_bl_gemm_ws, at most half of what is available.
// t_bl_ws_override > 0 (a thread with the device to itself, e.g. the Spectral matrix power): that much, as available.
static thread_local size_t t_bl_ws_override = 0;
inline size_t bl_gemm_budget() {
    const size_t av = bl_dev_available();
    const size_t def = std::min(g_bl_gemm_ws, av / 2), keep = (size_t)256 << 20;
    return t_bl_ws_override ? std::max(def, std::min(t_bl_ws_override, av > keep ? av - keep : (size_t)0)) : def;
}

// Output tiles mb x nb (multiples of 16) whose int8 and int32 planes fit in budget bytes; false if 16 x 16 does not fit.
// Full columns are kept when B's planes take at most half of the budget (B is then split once).
inline bool bl_gemm_tiles(const BlGemmPlan& P, int m, int kp, int n, size_t budget, int& mb, int& nb) {
    const size_t mp = (size_t)bl_round16(m), np = (size_t)bl_round16(n);
    const size_t in = (size_t)P.nin * (size_t)kp, out = (size_t)P.nout * 4;
    if (in * (mp + np) + out * mp * np <= budget) { mb = (int)mp; nb = (int)np; return true; }
    size_t nbs = np;
    if (in * np > budget / 2) nbs = std::max<size_t>(16, ((budget / 2) / in) & ~(size_t)15);
    const size_t fixed = in * nbs;
    if (fixed >= budget) return false;
    const size_t mbs = ((budget - fixed) / (in + out * nbs)) & ~(size_t)15;
    if (mbs < 16) return false;
    mb = (int)std::min(mbs, mp);
    nb = (int)std::min(nbs, np);
    return true;
}

#if BL_USE_TENSOR_GEMM
// C (mode) A B with plan P, tile by tile within budget bytes of planes. False if no tiling fits (nothing written).
inline bool bl_gemm_tensor_dev(BlGpuCtx& g, int tmode, const BlGemmPlan& P, int m, int k, int n,
    const unsigned* dA, size_t lda, const unsigned* dB, size_t ldb, unsigned* dC, size_t ldc, int mode,
    unsigned long long magic, size_t budget) {
    const int kp = bl_round16(k);
    int mb = 0, nb = 0;
    if (!bl_gemm_tiles(P, m, kp, n, budget, mb, nb)) return false;
    const size_t planeA = (size_t)mb * kp, planeB = (size_t)kp * nb, planeC = (size_t)mb * nb;
    BlDevMem dAs, dBs, dCu;
    dAs.alloc(planeA * P.nin);
    dBs.alloc(planeB * P.nin);
    dCu.alloc(planeC * P.nout * sizeof(int));
    signed char* As = (signed char*)dAs.ptr;
    signed char* Bs = (signed char*)dBs.ptr;
    int* Cu = (int*)dCu.ptr;
    const int T = 256;
    for (int c0 = 0; c0 < n; c0 += nb) {
        const int nw = std::min(nb, n - c0), nbp = bl_round16(nw);
        const dim3 gB = tmode == 2 ? dim3((unsigned)((nbp + 31) / 32), (unsigned)std::min((kp + 63) / 64, 65535)) : dim3((unsigned)bl_grid((size_t)kp * (nbp / 4), T));
        bl_split_launch(gB, T, g.s, dB + c0, k, nw, ldb, kp, nbp, tmode == 2 ? 1 : 0, P, Bs, planeB);
        BL_CUDA_CHECK(cudaGetLastError());
        for (int r0 = 0; r0 < m; r0 += mb) {
            const int mw = std::min(mb, m - r0), mbp = bl_round16(mw);
            bl_split_launch(dim3((unsigned)bl_grid((size_t)mbp * (kp / 4), T)), T, g.s, dA + (size_t)r0 * lda, mw, k, lda, mbp, kp, 0, P, As, planeA);
            BL_CUDA_CHECK(cudaGetLastError());
            bl_tile_gemms(g, tmode, P, mbp, kp, nbp, As, planeA, Bs, planeB, Cu, planeC);
            bl_combine_launch(dim3((unsigned)bl_grid((size_t)mw * nw, T)), T, g.s, Cu, planeC, mw, nw, nbp, P, dC + (size_t)r0 * ldc + c0, ldc, mode, magic);
            BL_CUDA_CHECK(cudaGetLastError());
        }
    }
    return true;
}

// Exactness check of one layout against a CPU product, for every scheme, two primes, extreme entries, padded
// sizes and a tiny budget (many partial tiles).
inline bool bl_tensor_layout_exact(BlGpuCtx& g, int tmode) {
    const unsigned long long primes[2] = { 2147483647ULL, 131071ULL };
    const int m = 37, k = 70, n = 53;
    for (unsigned long long p : primes) {
        const unsigned long long magic = ~0ULL / p, h = (p - 1) / 2;
        std::vector<unsigned> A((size_t)m * k), B((size_t)k * n), C((size_t)m * n), R((size_t)m * n);
        unsigned long long x = 88172645463325252ULL;
        for (auto& v : A) { x ^= x << 13; x ^= x >> 7; x ^= x << 17; v = (unsigned)(x % p); }
        for (auto& v : B) { x ^= x << 13; x ^= x >> 7; x ^= x << 17; v = (unsigned)(x % p); }
        const unsigned ext[4] = { (unsigned)(p - 1), (unsigned)h, (unsigned)(h + 1), 0u };
        for (int i = 0; i < 40; ++i) { A[(size_t)i * 7 % A.size()] = ext[i % 4]; B[(size_t)i * 11 % B.size()] = ext[(i + 1) % 4]; }
        for (int i = 0; i < k; ++i) { A[(size_t)i] = (unsigned)h; B[(size_t)i * n] = (unsigned)h; }     // largest |dot|
        for (int i = 0; i < m; ++i)
            for (int j = 0; j < n; ++j) {
                unsigned long long s = 0;
                for (int t = 0; t < k; ++t)
                    s = bl_red64(s + bl_red64((unsigned long long)A[(size_t)i * k + t] * B[(size_t)t * n + j], p, magic), p, magic);
                R[(size_t)i * n + j] = (unsigned)s;
            }
        try {
            BlDevMem dA, dB, dC;
            dA.alloc(A.size() * 4);
            dB.alloc(B.size() * 4);
            dC.alloc(C.size() * 4);
            BL_CUDA_CHECK(cudaMemcpyAsync(dA.ptr, A.data(), A.size() * 4, cudaMemcpyHostToDevice, g.s));
            BL_CUDA_CHECK(cudaMemcpyAsync(dB.ptr, B.data(), B.size() * 4, cudaMemcpyHostToDevice, g.s));
            for (int s = 0; s < BL_SCH_COUNT; ++s) {
                const BlGemmPlan P = bl_plan_for(s, p, bl_round16(k));
                if (P.scheme < 0) continue;
                for (int tiny = 0; tiny < 2; ++tiny) {
                    const size_t budget = tiny ? (size_t)P.nin * bl_round16(k) * 32 + (size_t)P.nout * 4 * 256 : ((size_t)1 << 30);
                    if (!bl_gemm_tensor_dev(g, tmode, P, m, k, n, dA.u(), (size_t)k, dB.u(), (size_t)n, dC.u(), (size_t)n, 0, magic, budget))
                        return false;
                    BL_CUDA_CHECK(cudaMemcpyAsync(C.data(), dC.ptr, C.size() * 4, cudaMemcpyDeviceToHost, g.s));
                    BL_CUDA_CHECK(cudaStreamSynchronize(g.s));
                    if (C != R) return false;
                }
            }
        }
        catch (const std::exception&) {
            cudaStreamSynchronize(g.s);
            cudaGetLastError();
            return false;
        }
    }
    return true;
}

// Seconds for one g_bl_probe_n^3 product in the given layout (second of two runs), or a large value on error.
inline double bl_tensor_layout_time(BlGpuCtx& g, int tmode) {
    const int n = g_bl_probe_n;
    const unsigned long long p = 653659ULL, magic = ~0ULL / p;
    std::vector<unsigned> A((size_t)n * n);
    for (size_t i = 0; i < A.size(); ++i) A[i] = (unsigned)((i * 2654435761ULL) % p);
    try {
        BlDevMem dA, dC;
        dA.alloc(A.size() * 4);
        dC.alloc(A.size() * 4);
        BL_CUDA_CHECK(cudaMemcpyAsync(dA.ptr, A.data(), A.size() * 4, cudaMemcpyHostToDevice, g.s));
        const BlGemmPlan P = bl_gemm_plan(p, bl_round16(n));
        double t = 1e30;
        for (int run = 0; run < 2; ++run) {
            BL_CUDA_CHECK(cudaStreamSynchronize(g.s));
            const auto t0 = std::chrono::steady_clock::now();
            if (!bl_gemm_tensor_dev(g, tmode, P, n, n, n, dA.u(), (size_t)n, dA.u(), (size_t)n, dC.u(), (size_t)n, 0, magic, bl_gemm_budget()))
                return 1e30;
            BL_CUDA_CHECK(cudaStreamSynchronize(g.s));
            t = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        }
        return t;
    }
    catch (const std::exception&) {
        cudaStreamSynchronize(g.s);
        cudaGetLastError();
        return 1e30;
    }
}
#endif

// Chooses the INT8 tensor-core layout once: both cuBLAS layouts are checked for exact results against the CPU
// (every scheme), and if both are exact the faster one is kept. Sets g_bl_tensor_mode (0 = CUDA-core kernel).
inline void bl_tensor_probe() {
    std::lock_guard<std::mutex> lk(g_bl_tensor_mtx);
    if (g_bl_tensor_mode.load() >= 0) return;
    int mode_found = 0;
#if BL_USE_TENSOR_GEMM
    BlGpuCtx& g = bl_gpu_ctx();
    if (g.ok && g.h) {
        const bool tn = bl_tensor_layout_exact(g, 2), nn = bl_tensor_layout_exact(g, 1);
        if (tn && nn) mode_found = (bl_tensor_layout_time(g, 1) < bl_tensor_layout_time(g, 2)) ? 1 : 2;
        else mode_found = tn ? 2 : (nn ? 1 : 0);
    }
    if (mode_found) printf("[GPU GEMM] INT8 tensor cores via cuBLAS (exact limb / Karatsuba / multi-modular plans, layout %s)\n", mode_found == 1 ? "NN" : "TN");
    else printf("[GPU GEMM] INT8 tensor-core path unavailable or inexact -> CUDA-core kernel\n");
#else
    (void)g_bl_probe_n;
    printf("[GPU GEMM] built without cuBLAS (BL_USE_TENSOR_GEMM 0) -> CUDA-core kernel\n");
#endif
    g_bl_tensor_mode.store(mode_found);
}

#if BL_USE_TENSOR_GEMM
// Tensor-core product: the inner dimension is split into chunks when no plan is exact for all of it, and the tiles
// shrink when the workspace cannot be allocated. False if not even the first chunk can run (nothing written).
inline bool bl_gemm_tensor(BlGpuCtx& g, int tm, int m, int k, int n, const unsigned* dA, size_t lda, const unsigned* dB,
    size_t ldb, unsigned* dC, size_t ldc, int mode, unsigned long long p, unsigned long long magic) {
    int kc = k;
    while (kc > 16 && bl_gemm_plan(p, bl_round16(kc)).scheme < 0) kc = bl_round16(kc / 2);
    for (int k0 = 0; k0 < k; k0 += kc) {
        const int kw = std::min(kc, k - k0), md = k0 == 0 ? mode : (mode == 2 ? 2 : 1);
        const BlGemmPlan P = bl_gemm_plan(p, bl_round16(kw));
        bool done = false;
        if (P.scheme >= 0) {
            size_t budget = bl_gemm_budget();
            for (int attempt = 0; !done; ++attempt) {
                try {
                    done = bl_gemm_tensor_dev(g, tm, P, m, kw, n, dA + k0, lda, dB + (size_t)k0 * ldb, ldb, dC, ldc, md, magic, budget);
                    if (!done) break;
                }
                catch (const bl_oom_error&) {             // planes not allocated, C untouched: smaller tiles
                    if (attempt >= 3) throw;
                    budget /= 4;
                }
            }
        }
        if (!done) {
            if (k0 == 0) return false;
            bl_gemm_cc(g, m, kw, nullptr, n, dA + k0, lda, 0, dB + (size_t)k0 * ldb, ldb, nullptr, dC, ldc, md, p, magic);
        }
    }
    return true;
}
#endif

// Many products Y X_i with the same left factor Y (m x k) and thin right factors X_i (k x nc): Y's int8 planes are made
// once and every product only splits X_i (the same plans, kernels and exactness as bl_gemm_tensor_dev with one tile).
// ok = false (use bl_gemm_dev) without tensor cores, without one exact plan for all of k, or if the planes do not fit.
// Only for a thread that has the device to itself (the planes may take up to 60% of the available memory).
struct BlPresplit {
    BlDevMem As, Bs, Cu;
    BlGemmPlan P;
    int m = 0, k = 0, kp = 0, nc = 0, tm = 0;
    bool ok = false;
};
inline bool bl_presplit_make(BlGpuCtx& g, BlPresplit& S, int m, int k, const unsigned* dA, size_t lda, int nc, unsigned long long p) {
    S.ok = false;
#if BL_USE_TENSOR_GEMM
    if (m <= 0 || nc <= 0 || k <= BL_CC_MAX_K) return false;
    if (g_bl_tensor_mode.load() < 0) bl_tensor_probe();
    const int tm = g_bl_tensor_mode.load();
    if (tm <= 0 || !g.h) return false;
    const int kp = bl_round16(k), mp = bl_round16(m), np = bl_round16(nc);
    const BlGemmPlan P = bl_gemm_plan(p, kp);
    if (P.scheme < 0) return false;
    const size_t need = (size_t)P.nin * kp * ((size_t)mp + np) + (size_t)P.nout * 4 * (size_t)mp * np;
    const size_t av = bl_dev_available(), keep = (size_t)3 << 29;          // the planes stay for many products: up to
    if (need > std::max(bl_gemm_budget(), std::min(av > keep ? av - keep : (size_t)0, av / 10 * 6))) return false;   // 60% of
    // the available memory, 1.5 GiB left
    size_t fr = 0, tot = 0;                                                // (cached pool blocks are smaller: give
    if (need > bl_gemm_budget() && cudaMemGetInfo(&fr, &tot) == cudaSuccess && need > fr) bl_pool_trim();   // them back)
    cudaGetLastError();
    try {
        S.As.alloc((size_t)P.nin * mp * kp);
        S.Bs.alloc((size_t)P.nin * kp * np);
        S.Cu.alloc((size_t)P.nout * mp * np * sizeof(int));
    }
    catch (const bl_oom_error&) { S.As.release(); S.Bs.release(); S.Cu.release(); return false; }
    bl_split_launch(dim3((unsigned)bl_grid((size_t)mp * (kp / 4), 256)), 256, g.s, dA, m, k, lda, mp, kp, 0, P, (signed char*)S.As.ptr, (size_t)mp * kp);
    BL_CUDA_CHECK(cudaGetLastError());
    S.P = P; S.m = m; S.k = k; S.kp = kp; S.nc = nc; S.tm = tm;
    S.ok = true;
#else
    (void)g; (void)m; (void)k; (void)dA; (void)lda; (void)nc; (void)p;
#endif
    return S.ok;
}
// C (m x nc, ldc) = Y X (X: k x nc, ldx) with the planes of Y from bl_presplit_make.
inline void bl_presplit_mul(BlGpuCtx& g, BlPresplit& S, const unsigned* dX, size_t ldx, unsigned* dC, size_t ldc, unsigned long long magic) {
#if BL_USE_TENSOR_GEMM
    const int mp = bl_round16(S.m), np = bl_round16(S.nc), kp = S.kp, T = 256;
    const size_t planeA = (size_t)mp * kp, planeB = (size_t)kp * np, planeC = (size_t)mp * np;
    const dim3 gB = S.tm == 2 ? dim3((unsigned)((np + 31) / 32), (unsigned)std::min((kp + 63) / 64, 65535)) : dim3((unsigned)bl_grid((size_t)kp * (np / 4), T));
    bl_split_launch(gB, T, g.s, dX, S.k, S.nc, ldx, kp, np, S.tm == 2 ? 1 : 0, S.P, (signed char*)S.Bs.ptr, planeB);
    BL_CUDA_CHECK(cudaGetLastError());
    bl_tile_gemms(g, S.tm, S.P, mp, kp, np, (const signed char*)S.As.ptr, planeA, (const signed char*)S.Bs.ptr, planeB, (int*)S.Cu.ptr, planeC);
    bl_combine_launch(dim3((unsigned)bl_grid((size_t)S.m * S.nc, T)), T, g.s, (const int*)S.Cu.ptr, planeC, S.m, S.nc, np, S.P, dC, ldc, 0, magic);
    BL_CUDA_CHECK(cudaGetLastError());
#else
    (void)g; (void)S; (void)dX; (void)ldx; (void)dC; (void)ldc; (void)magic;
#endif
}

// C (m x n) (mode 0 =, 1 +=, 2 -=) A (m x k) B (k x n) mod p on device buffers with leading dimensions.
inline void bl_gemm_dev(BlGpuCtx& g, int m, int k, int n, const unsigned* dA, size_t lda, const unsigned* dB, size_t ldb,
    unsigned* dC, size_t ldc, int mode, unsigned long long p, unsigned long long magic) {
    if (m <= 0 || n <= 0) return;
    if (k <= 0) { if (mode == 0) bl_dev_set(g, dC, m, n, ldc, 0u); return; }
    if (k > BL_CC_MAX_K) {
        if (g_bl_tensor_mode.load() < 0) bl_tensor_probe();
#if BL_USE_TENSOR_GEMM
        const int tm = g_bl_tensor_mode.load();
        if (tm > 0 && g.h && bl_gemm_tensor(g, tm, m, k, n, dA, lda, dB, ldb, dC, ldc, mode, p, magic)) return;
#endif
    }
    bl_gemm_cc(g, m, k, nullptr, n, dA, lda, 0, dB, ldb, nullptr, dC, ldc, mode, p, magic);
}

// =====================================================================================================
//  Matrix power X^e mod p (v x v, device in and out) by an addition chain (BL::bl_chain_pick): the chain with the fewest
//  products whose working matrices fit. exclusive (one thread uses the device, e.g. the whole-matrix power of the
//  Spectral algorithm): as many as fit next to one product's planes (g_bl_gemm_ws, which the products then get);
//  otherwise (threads in parallel) at most as many as the sliding window bl_pow_best(e, w) used, w the widest window
//  whose 2^(w-1) + 2 matrices take at most half of the available memory. The output holds intermediate values too.
//  Returns the products. g_bl_pow_room >= 0 (self-tests): that room.
// =====================================================================================================
static int g_bl_pow_room = -1;
inline int bl_matpow_dev(BlGpuCtx& g, int v, const unsigned* dX, unsigned long long e, unsigned* dOut,
    unsigned long long p, unsigned long long magic, bool exclusive = false) {
    if (v <= 0) return 0;
    const size_t vv = (size_t)v, bytes = vv * vv * 4;
    if (e == 0) {
        bl_dev_set(g, dOut, v, v, vv, 0u);
        bl_add_diag_kernel << <bl_grid(vv, 256), 256, 0, g.s >> > (dOut, vv, v, 1u % (unsigned)p, p);
        BL_CUDA_CHECK(cudaGetLastError());
        return 0;
    }
    const size_t avail = bl_dev_available();
    int room;
    if (exclusive) {
        const size_t reserve = g_bl_gemm_ws + ((size_t)256 << 20);
        room = avail > reserve ? (int)std::min<size_t>((avail - reserve) / bytes, 64) : 0;
    }
    else {
        int wmax = 1;
        for (int w = 2; w <= 4; ++w)
            if ((size_t)((1 << (w - 1)) + 2) * bytes <= avail / 2) wmax = w;
        room = std::min(1 << (wmax - 1), (1 << (BL::bl_pow_best(e, wmax).w - 1)) + 1);   // at most the matrices that window needs
    }
    if (g_bl_pow_room >= 0) room = g_bl_pow_room;
    struct Ws {
        size_t old = t_bl_ws_override;
        bool on;
        explicit Ws(bool o) : on(o) { if (on) t_bl_ws_override = g_bl_gemm_ws; }
        ~Ws() { if (on) t_bl_ws_override = old; }
    } ws(exclusive);
    auto run = [&](const BL::BlChainCand& c) {
        if (c.C.res == 0) { BL_CUDA_CHECK(cudaMemcpyAsync(dOut, dX, bytes, cudaMemcpyDeviceToDevice, g.s)); return; }
        std::vector<BlDevMem> buf((size_t)c.buffers + 1);
        auto at = [&](int sl) -> unsigned* {
            if (sl < 0) return const_cast<unsigned*>(dX);
            if (sl == 0) return dOut;
            if (!buf[(size_t)sl].ptr) buf[(size_t)sl].alloc(bytes);
            return buf[(size_t)sl].u();
        };
        BL::bl_chain_schedule(c.C, c.pol, [&](int, int d, int x, int y) {
            unsigned* dd = at(d);
            bl_gemm_dev(g, v, v, v, at(x), vv, at(y), vv, dd, vv, 0, p, magic);
        });
        BL_CUDA_CHECK(cudaStreamSynchronize(g.s));                      // before the buffers are released
    };
    const BL::BlChainCand& c = BL::bl_chain_pick(e, room, v >= 4096);
    try { run(c); return c.C.products(); }
    catch (const bl_oom_error&) {                                      // fewer working matrices (the output is rewritten)
        const BL::BlChainCand& low = BL::bl_chain_pick(e, 1, v >= 4096);
        if (low.buffers >= c.buffers) throw;
        cudaGetLastError();
        run(low);
        return low.C.products();
    }
}

// =====================================================================================================
//  Reduced row echelon form, blocked Gauss-Jordan with logical pivoting (pivot rows are marked, not moved).
//  Per panel of BL_RP columns:
//    1. one block finds the panel's pivots: the non-pivot rows are scanned in order, BL_RC at a time; each is
//       reduced against the basis found so far (kept normalized and fully reduced, with a tracker Mt of
//       the original rows), and a row that stays nonzero adds a pivot. Result: pivot columns J (the column
//       rank profile), pivot rows P and Rinv = T[P, J]^{-1};
//    2. W = Rinv T[P, c0:],  U = E_P - T[:, J],  T[:, c0:] += U W   (one product for the whole matrix).
//  About 6 launches per panel instead of two per pivot. The result equals the CPU version exactly (the
//  reduced row echelon form is unique). Inside the panel kernel the dot products accumulate lazily in 64 bits
//  (one reduction per entry) and the eliminations multiply by each factor with Shoup's precomputed quotient.
// =====================================================================================================
#define BL_RP 64
#define BL_RC 16

__device__ inline unsigned bl_dmulsub(unsigned a, unsigned f, unsigned b, unsigned long long p, unsigned long long magic) {   // a - f b
    return bl_dsub(a, (unsigned)bl_red64((unsigned long long)f * b, p, magic), p);
}

// Shoup's multiplication by a factor f used many times (p < 2^31): fp = floor(f 2^32 / p) once per factor, then
// f b mod p = f b - floor(b fp / 2^32) p (mod 2^32), off by at most p: 32-bit multiplies only.
__device__ inline unsigned bl_shoup_pre(unsigned f, unsigned long long p) { return (unsigned)(((unsigned long long)f << 32) / p); }
__device__ inline unsigned bl_shoup_mulsub(unsigned a, unsigned f, unsigned fp, unsigned b, unsigned p) {   // a - f b
    unsigned r = f * b - __umulhi(b, fp) * p;
    r = r >= p ? r - p : r;
    return a >= r ? a - r : a + p - r;
}

// st = { rank, q (pivots of this panel), any-left flag }
__global__ void __launch_bounds__(512) bl_rref_panel_kernel(const unsigned* M, int rows, int cols, int c0, int pw, const int* ispiv, int* st,
    int* P, int* J, unsigned* Rinv, unsigned long long p, unsigned long long magic) {
    BL_DYN_SMEM(unsigned, sm);
    unsigned (*Bs)[BL_RP + 1] = (unsigned (*)[BL_RP + 1])sm;                                   // basis rows
    unsigned (*Mt)[BL_RP + 1] = (unsigned (*)[BL_RP + 1])(sm + BL_RP * (BL_RP + 1));           // basis trackers
    unsigned (*Cc)[BL_RP + 1] = (unsigned (*)[BL_RP + 1])(sm + 2 * BL_RP * (BL_RP + 1));       // candidates
    unsigned (*Ct)[BL_RP + 1] = (unsigned (*)[BL_RP + 1])(sm + 2 * BL_RP * (BL_RP + 1) + BL_RC * (BL_RP + 1));
    __shared__ int s_crow[BL_RC], s_piv[BL_RP], s_prow[BL_RP], s_ord[BL_RP];
    __shared__ unsigned s_fb[BL_RP], s_fc[BL_RC], s_fbp[BL_RP], s_fcp[BL_RC];   // factors and their Shoup quotients
    __shared__ int s_q, s_nc, s_scan, s_pcol;
    __shared__ unsigned s_inv;
    const int tid = threadIdx.x, NT = blockDim.x;
    const unsigned long long sub63 = ((1ULL << 63) / p) * p;
    for (int e = tid; e < BL_RP * (BL_RP + 1); e += NT) { (&Bs[0][0])[e] = 0u; (&Mt[0][0])[e] = 0u; }
    if (tid == 0) { s_q = 0; s_scan = 0; }
    __syncthreads();
    for (;;) {
        if (tid < 32) {                                    // next BL_RC non-pivot rows from s_scan on
            int nc = 0, r = s_scan;
            while (r < rows && nc < BL_RC) {
                const int rr = r + tid;
                const bool cand = rr < rows && !ispiv[rr];
                const unsigned bal = __ballot_sync(0xffffffffu, cand);
                const int before = __popc(bal & ((1u << tid) - 1u));
                if (cand && nc + before < BL_RC) s_crow[nc + before] = rr;
                const int take = __popc(bal);
                if (nc + take > BL_RC) {
                    unsigned b = bal;
                    int last = 0;
                    for (int i = 0; i < BL_RC - nc; ++i) { last = __ffs(b) - 1; b &= b - 1u; }
                    r += last + 1;
                    nc = BL_RC;
                }
                else { nc += take; r += 32; }
            }
            if (tid == 0) { s_nc = nc; s_scan = r < rows ? r : rows; }
        }
        __syncthreads();
        const int nc = s_nc;
        if (nc == 0) break;
        for (int e = tid; e < BL_RC * BL_RP; e += NT) {
            const int r = e / BL_RP, c = e % BL_RP;
            Cc[r][c] = (r < nc && c < pw) ? M[(size_t)s_crow[r] * cols + c0 + c] : 0u;
            Ct[r][c] = 0u;
        }
        __syncthreads();
        const int q0 = s_q;
        if (q0 > 0) {                                      // reduce the candidates against the basis
            for (int e = tid; e < nc * q0; e += NT) { const int r = e / q0, t = e % q0; Ct[r][t] = Cc[r][s_piv[t]]; }
            __syncthreads();
            unsigned nv[(BL_RC * BL_RP + 255) / 256], nt[(BL_RC * BL_RP + 255) / 256];
            for (int i = 0; i * NT + tid < nc * BL_RP && i < (BL_RC * BL_RP + 255) / 256; ++i) {
                const int e = i * NT + tid, r = e / BL_RP, c = e % BL_RP;
                unsigned long long a = 0, b = 0;                   // lazy: kept below 2^63 by subtracting sub63
                for (int t = 0; t < q0; ++t) {
                    a += (unsigned long long)Ct[r][t] * Bs[t][c];
                    if (a >= (1ULL << 63)) a -= sub63;
                    if (c < q0) { b += (unsigned long long)Ct[r][t] * Mt[t][c]; if (b >= (1ULL << 63)) b -= sub63; }
                }
                nv[i] = bl_dsub(Cc[r][c], (unsigned)bl_red64(a, p, magic), p);
                nt[i] = c < q0 ? bl_dsub(0u, (unsigned)bl_red64(b, p, magic), p) : 0u;
            }
            __syncthreads();
            for (int i = 0; i * NT + tid < nc * BL_RP && i < (BL_RC * BL_RP + 255) / 256; ++i) {
                const int e = i * NT + tid, r = e / BL_RP, c = e % BL_RP;
                Cc[r][c] = nv[i];
                Ct[r][c] = nt[i];
            }
            __syncthreads();
        }
        bool full = false;
        for (int r = 0; r < nc; ++r) {
            if (tid < 32) {                                // pivot column of candidate r
                const bool z0 = tid < pw && Cc[r][tid] != 0u, z1 = tid + 32 < pw && Cc[r][tid + 32] != 0u;
                const unsigned b0 = __ballot_sync(0xffffffffu, z0), b1 = __ballot_sync(0xffffffffu, z1);
                if (tid == 0) s_pcol = b0 ? __ffs(b0) - 1 : (b1 ? 32 + __ffs(b1) - 1 : -1);
            }
            __syncthreads();
            const int pc = s_pcol;
            if (pc < 0) continue;
            if (tid == 0) s_inv = bl_inv_mod(Cc[r][pc], (unsigned)p);
            __syncthreads();
            const unsigned long long inv = s_inv;
            const int qn = s_q;
            for (int c = tid; c < BL_RP; c += NT) {        // candidate r becomes basis row qn (normalized)
                Bs[qn][c] = (unsigned)bl_red64((unsigned long long)Cc[r][c] * inv, p, magic);
                Mt[qn][c] = c < qn ? (unsigned)bl_red64((unsigned long long)Ct[r][c] * inv, p, magic) : (c == qn ? (unsigned)inv : 0u);
            }
            if (tid == 0) { s_piv[qn] = pc; s_prow[qn] = s_crow[r]; }
            __syncthreads();
            for (int t = tid; t < qn; t += NT) { const unsigned f = Bs[t][pc]; s_fb[t] = f; s_fbp[t] = bl_shoup_pre(f, p); }
            for (int r2 = tid; r2 < nc; r2 += NT) { const unsigned f = r2 > r ? Cc[r2][pc] : 0u; s_fc[r2] = f; s_fcp[r2] = bl_shoup_pre(f, p); }
            __syncthreads();
            const unsigned p32 = (unsigned)p;
            for (int e = tid; e < (qn + nc) * BL_RP; e += NT) {   // eliminate column pc everywhere else
                const int c = e % BL_RP;
                if (e < qn * BL_RP) {
                    const int t = e / BL_RP;
                    const unsigned f = s_fb[t], fp = s_fbp[t];
                    if (f) { Bs[t][c] = bl_shoup_mulsub(Bs[t][c], f, fp, Bs[qn][c], p32); Mt[t][c] = bl_shoup_mulsub(Mt[t][c], f, fp, Mt[qn][c], p32); }
                }
                else {
                    const int r2 = (e - qn * BL_RP) / BL_RP;
                    const unsigned f = s_fc[r2], fp = s_fcp[r2];
                    if (f) { Cc[r2][c] = bl_shoup_mulsub(Cc[r2][c], f, fp, Bs[qn][c], p32); Ct[r2][c] = bl_shoup_mulsub(Ct[r2][c], f, fp, Mt[qn][c], p32); }
                }
            }
            __syncthreads();
            if (tid == 0) s_q = qn + 1;
            __syncthreads();
            if (qn + 1 == pw) { full = true; break; }
        }
        if (full) break;
    }
    const int q = s_q;
    if (tid == 0) {                                        // slots ordered by pivot column
        for (int t = 0; t < q; ++t) s_ord[t] = t;
        for (int a = 1; a < q; ++a) { const int x = s_ord[a]; int b = a - 1; while (b >= 0 && s_piv[s_ord[b]] > s_piv[x]) { s_ord[b + 1] = s_ord[b]; --b; } s_ord[b + 1] = x; }
        st[1] = q;
    }
    __syncthreads();
    for (int t = tid; t < q; t += NT) { P[t] = s_prow[s_ord[t]]; J[t] = s_piv[s_ord[t]]; }
    for (int e = tid; e < BL_RP * BL_RP; e += NT) {
        const int a = e / BL_RP, b = e % BL_RP;
        Rinv[e] = (a < q && b < q) ? Mt[s_ord[a]][s_ord[b]] : 0u;
    }
}

// U[i][t] = [P[t] == i] - M[i][c0 + J[t]]  (t < q), 0 for t >= q   (U row-major with leading dimension ldu)
__global__ void bl_rref_u_kernel(const unsigned* M, int rows, int cols, int c0, const int* st, const int* P, const int* J,
    unsigned* U, size_t ldu, unsigned long long p) {
    const int q = st[1];
    const size_t total = (size_t)rows * BL_RP;
    for (size_t o = (size_t)blockIdx.x * blockDim.x + threadIdx.x; o < total; o += (size_t)gridDim.x * blockDim.x) {
        const int i = (int)(o / BL_RP), t = (int)(o % BL_RP);
        unsigned v = 0u;
        if (t < q) {
            const unsigned x = M[(size_t)i * cols + c0 + J[t]];
            v = x ? (unsigned)(p - x) : 0u;
            if (P[t] == i) v = bl_dadd(v, 1u, p);
        }
        U[(size_t)i * ldu + t] = v;
    }
}

__global__ void bl_rref_state_kernel(int* st, int c0, const int* P, const int* J, int* ispiv, int* pivrow, int* pcol) {
    const int q = st[1], rank = st[0];
    for (int t = threadIdx.x; t < q; t += blockDim.x) {
        ispiv[P[t]] = 1;
        pivrow[rank + t] = P[t];
        pcol[rank + t] = c0 + J[t];
    }
    __syncthreads();
    if (threadIdx.x == 0) st[0] = rank + q;
}

// flag = 1 if a row that is not a pivot row has a nonzero entry in columns >= cs (else no pivot is left).
__global__ void bl_any_left_kernel(const unsigned* M, int rows, int cols, int cs, const int* ispiv, int* flag) {
    const size_t w = (size_t)(cols - cs), total = (size_t)rows * w;
    for (size_t o = (size_t)blockIdx.x * blockDim.x + threadIdx.x; o < total; o += (size_t)gridDim.x * blockDim.x) {
        if (*(volatile int*)flag) return;
        const size_t r = o / w;
        if (!ispiv[r] && M[r * (size_t)cols + cs + o % w]) *flag = 1;
    }
}

// In-place RREF of the rows x cols device matrix M. Rows 0..rank-1 become the nonzero RREF rows, the others
// zero; pc[t] = pivot column of row t. Returns the rank.
// The transformation T of a device row reduction (T M = reduced M), panel by panel: T = ... (I + U_2 R_2 E_P2^T)
// (I + U_1 R_1 E_P1^T), so it can be applied to more columns later (bl_rref_replay_dev).
// Blocked by g_bl_rref_sp panels: the panels of a super-panel update only its own columns (CUDA-core kernel, inner
// dimension 64); the columns after it get all those updates at once, M[:, s1:] += U_all W_all with
// W_i = R_i (M[P_i, s1:] + sum_{j<i} U_j[P_i, :] W_j)  (small recurrence), one product of inner dimension up to
// 64 g_bl_rref_sp on the tensor cores. Same pivots, same result as panel by panel.
struct BlRrefRec {
    std::vector<int> q;                   // pivots of each recorded panel
    std::vector<BlDevMem> U, R, P;        // per panel: U (rows x BL_RP), Rinv (BL_RP x BL_RP), pivot rows (BL_RP)
};

static int g_bl_rref_sp = 8;              // panels per super-panel (1: the trailing columns are updated after every panel)

// The trailing columns [s1, cols) after the np panels of a super-panel: U_all (rows x BL_RP np, ld ldu), R_all (np blocks
// of BL_RP x BL_RP) and P_all (np blocks of BL_RP pivot rows; entries past a panel's pivots are any valid row: the
// matching rows and columns of R and U are zero).
inline void bl_rref_trailing(BlGpuCtx& g, int rows, int cols, unsigned* dM, int s1, int np, const unsigned* dUall, size_t ldu,
    const unsigned* dRall, const int* dPall, unsigned long long p, unsigned long long magic) {
    const int wt = cols - s1, kk = BL_RP * np, T = 256;
    if (wt <= 0 || np <= 0) return;
    const cudaStream_t s = g.s;
    BlDevMem dG, dWt, dL;
    dG.alloc((size_t)kk * wt * 4);
    dWt.alloc((size_t)kk * wt * 4);
    bl_gather_kernel << <bl_grid((size_t)kk * wt, T), T, 0, s >> > (dM, (size_t)cols, dPall, 0, nullptr, s1, dG.u(), (size_t)wt, kk, wt, 0, p);
    BL_CUDA_CHECK(cudaGetLastError());
    if (np > 1) {
        dL.alloc((size_t)kk * kk * 4);                    // L = U_all[P_all, :]
        bl_gather_kernel << <bl_grid((size_t)kk * kk, T), T, 0, s >> > (dUall, ldu, dPall, 0, nullptr, 0, dL.u(), (size_t)kk, kk, kk, 0, p);
        BL_CUDA_CHECK(cudaGetLastError());
    }
    for (int i = 0; i < np; ++i) {
        unsigned* Gi = dG.u() + (size_t)i * BL_RP * wt;
        if (i > 0)                                       // G_i += L[P_i rows, panels < i] W_(<i)
            bl_gemm_dev(g, BL_RP, BL_RP * i, wt, dL.u() + (size_t)i * BL_RP * kk, (size_t)kk, dWt.u(), (size_t)wt, Gi, (size_t)wt, 1, p, magic);
        bl_gemm_cc(g, BL_RP, BL_RP, nullptr, wt, dRall + (size_t)i * BL_RP * BL_RP, BL_RP, 0, Gi, (size_t)wt, nullptr,
            dWt.u() + (size_t)i * BL_RP * wt, (size_t)wt, 0, p, magic);
    }
    bl_gemm_dev(g, rows, kk, wt, dUall, ldu, dWt.u(), (size_t)wt, dM + s1, (size_t)cols, 1, p, magic);
}

// rec: records the transformation; prow: pivot row (original index) of each pivot, in pivot column order; touched: set
// once M is being changed (a CUDA error after that leaves M partly reduced, not row-equivalent to the input).
inline int bl_rref_dev(BlGpuCtx& g, int rows, int cols, unsigned* dM, std::vector<int>& pc,
    unsigned long long p, unsigned long long magic, BlRrefRec* rec = nullptr, std::vector<int>* prow = nullptr,
    bool* touched = nullptr) {
    pc.clear();
    if (prow) prow->clear();
    if (rows <= 0 || cols <= 0) return 0;
    const cudaStream_t s = g.s;
    const int T = 256, mn = std::min(rows, cols);
    const int sp = std::max(1, g_bl_rref_sp), spw = BL_RP * sp;
    BlDevMem dst, dis, dpiv, dpc, dP, dJ, dR, dW, dU, dRall, dPall;
    dst.alloc(4 * sizeof(int));
    dis.alloc((size_t)rows * sizeof(int));
    dpiv.alloc((size_t)mn * sizeof(int));
    dpc.alloc((size_t)mn * sizeof(int));
    dP.alloc(BL_RP * sizeof(int));
    dJ.alloc(BL_RP * sizeof(int));
    dR.alloc(BL_RP * BL_RP * 4);
    dW.alloc((size_t)BL_RP * std::min(cols, spw) * 4);
    dU.alloc((size_t)rows * spw * 4);                     // U of the panels of the current super-panel, side by side
    dRall.alloc((size_t)sp * BL_RP * BL_RP * 4);
    dPall.alloc((size_t)sp * BL_RP * sizeof(int));
    int* st = dst.i();
    BL_CUDA_CHECK(cudaMemsetAsync(st, 0, 4 * sizeof(int), s));
    BL_CUDA_CHECK(cudaMemsetAsync(dis.ptr, 0, (size_t)rows * sizeof(int), s));
    BL_CUDA_CHECK(cudaMemsetAsync(dP.ptr, 0, BL_RP * sizeof(int), s));
    const size_t smem = (size_t)(2 * BL_RP + 2 * BL_RC) * (BL_RP + 1) * 4;
    int hst[4] = { 0, 0, 0, 0 };
    bool stop = false;
    if (touched) *touched = true;
    for (int s0 = 0; s0 < cols && !stop; s0 += spw) {
        const int s1 = std::min(cols, s0 + spw);
        int np = 0, found = 0;
        bool deficient = false;
        for (int c0 = s0; c0 < s1; c0 += BL_RP) {
            const int pw = std::min(BL_RP, cols - c0), w = s1 - c0;
            unsigned* Ui = dU.u() + (size_t)np * BL_RP;
            bl_rref_panel_kernel << <1, 512, smem, s >> > (dM, rows, cols, c0, pw, dis.i(), st, dP.i(), dJ.i(), dR.u(), p, magic);
            bl_gemm_cc(g, BL_RP, BL_RP, st + 1, w, dR.u(), BL_RP, 0, dM + c0, (size_t)cols, dP.i(), dW.u(), (size_t)w, 0, p, magic);
            bl_rref_u_kernel << <bl_grid((size_t)rows * BL_RP, T), T, 0, s >> > (dM, rows, cols, c0, st, dP.i(), dJ.i(), Ui, (size_t)spw, p);
            bl_gemm_cc(g, rows, BL_RP, st + 1, w, Ui, (size_t)spw, 0, dW.u(), (size_t)w, nullptr, dM + c0, (size_t)cols, 1, p, magic);
            bl_rref_state_kernel << <1, 64, 0, s >> > (st, c0, dP.i(), dJ.i(), dis.i(), dpiv.i(), dpc.i());
            if (s1 < cols) {                               // kept for the trailing update of this super-panel
                BL_CUDA_CHECK(cudaMemcpyAsync(dRall.u() + (size_t)np * BL_RP * BL_RP, dR.ptr, (size_t)BL_RP * BL_RP * 4, cudaMemcpyDeviceToDevice, s));
                BL_CUDA_CHECK(cudaMemcpyAsync(dPall.i() + (size_t)np * BL_RP, dP.ptr, BL_RP * sizeof(int), cudaMemcpyDeviceToDevice, s));
            }
            BL_CUDA_CHECK(cudaMemcpyAsync(hst, st, sizeof(hst), cudaMemcpyDeviceToHost, s));
            bl_sync(g);
            ++np;
            found += hst[1];
            if (rec && hst[1] > 0) {                       // this panel's transformation
                rec->q.push_back(hst[1]);
                rec->U.emplace_back(); rec->R.emplace_back(); rec->P.emplace_back();
                rec->U.back().alloc((size_t)rows * BL_RP * 4);
                rec->R.back().alloc((size_t)BL_RP * BL_RP * 4);
                rec->P.back().alloc((size_t)BL_RP * sizeof(int));
                BL_CUDA_CHECK(cudaMemcpy2DAsync(rec->U.back().ptr, (size_t)BL_RP * 4, Ui, (size_t)spw * 4, (size_t)BL_RP * 4, (size_t)rows,
                    cudaMemcpyDeviceToDevice, s));
                BL_CUDA_CHECK(cudaMemcpyAsync(rec->R.back().ptr, dR.ptr, (size_t)BL_RP * BL_RP * 4, cudaMemcpyDeviceToDevice, s));
                BL_CUDA_CHECK(cudaMemcpyAsync(rec->P.back().ptr, dP.ptr, (size_t)BL_RP * sizeof(int), cudaMemcpyDeviceToDevice, s));
            }
            if (hst[1] < pw) deficient = true;
            if (hst[0] >= rows) { stop = true; break; }
        }
        if (found > 0 && s1 < cols)
            bl_rref_trailing(g, rows, cols, dM, s1, np, dU.u(), (size_t)spw, dRall.u(), dPall.i(), p, magic);
        if (!stop && deficient && s1 < cols) {             // rank deficiency seen: stop if nothing is left
            BL_CUDA_CHECK(cudaMemsetAsync(st + 2, 0, sizeof(int), s));
            bl_any_left_kernel << <bl_grid((size_t)rows * (cols - s1), T), T, 0, s >> > (dM, rows, cols, s1, dis.i(), st + 2);
            BL_CUDA_CHECK(cudaMemcpyAsync(hst, st, sizeof(hst), cudaMemcpyDeviceToHost, s));
            bl_sync(g);
            if (!hst[2]) stop = true;
        }
    }
    const int rank = hst[0];
    std::vector<int> pcv((size_t)rank);
    if (rank > 0) {
        BlDevMem dRows;
        dRows.alloc((size_t)rank * cols * 4);
        bl_gather_kernel << <bl_grid((size_t)rank * cols, T), T, 0, s >> > (dM, (size_t)cols, dpiv.i(), 0, nullptr, 0, dRows.u(), (size_t)cols, rank, cols, 0, p);
        BL_CUDA_CHECK(cudaGetLastError());
        BL_CUDA_CHECK(cudaMemcpyAsync(dM, dRows.ptr, (size_t)rank * cols * 4, cudaMemcpyDeviceToDevice, s));
        BL_CUDA_CHECK(cudaMemcpyAsync(pcv.data(), dpc.ptr, (size_t)rank * sizeof(int), cudaMemcpyDeviceToHost, s));
        if (prow) {
            prow->resize((size_t)rank);
            BL_CUDA_CHECK(cudaMemcpyAsync(prow->data(), dpiv.ptr, (size_t)rank * sizeof(int), cudaMemcpyDeviceToHost, s));
        }
    }
    if (rank < rows) BL_CUDA_CHECK(cudaMemsetAsync(dM + (size_t)rank * cols, 0, (size_t)(rows - rank) * cols * 4, s));
    bl_sync(g);
    pc.swap(pcv);
    return rank;
}

// X (rows x q2, leading dimension ldx) <- T X for the recorded transformation T of a reduction with the same rows.
inline void bl_rref_replay_dev(BlGpuCtx& g, const BlRrefRec& rec, int rows, unsigned* dX, int q2, size_t ldx,
    unsigned long long p, unsigned long long magic) {
    if (q2 <= 0 || rows <= 0 || rec.q.empty()) return;
    BlDevMem dW;
    dW.alloc((size_t)BL_RP * q2 * 4);
    for (size_t i = 0; i < rec.q.size(); ++i) {           // W = Rinv X[P, :], then X += U W
        bl_gemm_cc(g, BL_RP, rec.q[i], nullptr, q2, rec.R[i].u(), BL_RP, 0, dX, ldx, rec.P[i].i(), dW.u(), (size_t)q2, 0, p, magic);
        bl_gemm_cc(g, rows, rec.q[i], nullptr, q2, rec.U[i].u(), BL_RP, 0, dW.u(), (size_t)q2, nullptr, dX, ldx, 1, p, magic);
    }
}

// =====================================================================================================
//  Hessenberg reduction H = Q^{-1} A Q on the GPU, blocked as hessenberg_cpu (same pivots, same result), with
//  panels of BL_HESS_GPANEL steps. As in LAPACK's dlahr2, rows 0..k0 of the panel's Y = A V are not needed for
//  the pivots and are formed after the panel by one product, so the per-step matrix-vector products (the
//  memory-bound part of the reduction) only read rows k0+1..n-1 of the trailing columns. Per step j (column
//  k = k0 + j), two kernels over the rows k0+1..n-1:
//    bl_hess_col_kernel   current column a = A[:,k] + Y[:,j-1] - V T E^T (A[:,k] + Y[:,j-1]) (all blocks; each
//                         block forms the small vector T E^T (..) itself), first nonzero below row k and the
//                         number of nonzeros there; the last block to finish then does the pivot step: swap of
//                         rows/columns k+1 and piv, 1 / a_{k+1}, row j of T (bl_hess_piv_block)
//    bl_hess_gemv_kernel  Y[:, j] = A m_j with m_j = a / a_{k+1} formed on the fly (warp per row), and per row the
//                         multiplier into V and Q and the final entry of column k
//  The final panel columns are kept in a buffer until the end of the panel (the deferred product still needs
//  the original columns). Per panel: Y[0:k0+1, :] = A[0:k0+1, k0+2:] V, the final panel columns,
//  W = T E^T A[:, kend:], the correction of column kend and the rank-nb update A[k0+2:, kend:] -= V W
//  (products through bl_gemm_dev: tensor cores when the inner dimension is above BL_CC_MAX_K).
// =====================================================================================================
#define BL_HESS_GPANEL 64

// st: [0] pivot found and a nonzero below it (the step eliminates), [1] 1 / a_{k+1}, [2] first row > k with
// a != 0 (n: none), [3] number of rows > k with a != 0, [4] blocks of bl_hess_col_kernel finished.
__device__ void bl_hess_piv_block(unsigned* H, int n, int k0, int j, int b, unsigned* VT, unsigned* YT, unsigned* Tm,
    unsigned* Q, int* perm, volatile unsigned* a, int* st, unsigned long long p);

__global__ void __launch_bounds__(256) bl_hess_col_kernel(unsigned* H, int n, int k0, int j, int b, unsigned* VT, unsigned* YT,
    unsigned* Tm, unsigned* Q, int* perm, unsigned* a, int* st, unsigned long long p, unsigned long long magic, unsigned long long sub63) {
    __shared__ unsigned e[BL_HESS_GPANEL], w[BL_HESS_GPANEL];
    __shared__ bool s_last;
    const int tid = threadIdx.x, NT = blockDim.x, k = k0 + j;
    if (j > 0) {                                             // w = T E^T (A[:,k] + Y[:,j-1])
        for (int s = tid; s < j; s += NT)
            e[s] = bl_dadd(H[(size_t)(k0 + 1 + s) * n + k], YT[(size_t)(j - 1) * n + k0 + 1 + s], p);
        __syncthreads();
        for (int s = tid; s < j; s += NT) {
            unsigned long long acc = 0;
            for (int l = 0; l <= s; ++l) {
                acc += (unsigned long long)Tm[(size_t)s * b + l] * e[l];
                if (acc >= (1ULL << 63)) acc -= sub63;
            }
            w[s] = (unsigned)bl_red64(acc, p, magic);
        }
        __syncthreads();
    }
    const int i = k0 + 1 + blockIdx.x * NT + tid;
    bool nz = false;
    if (i < n) {
        unsigned v = H[(size_t)i * n + k];
        if (j > 0) {
            v = bl_dadd(v, YT[(size_t)(j - 1) * n + i], p);
            unsigned long long acc = 0;
            for (int l = 0; l < j; ++l) {
                acc += (unsigned long long)VT[(size_t)l * n + i] * w[l];
                if (acc >= (1ULL << 63)) acc -= sub63;
            }
            v = bl_dsub(v, (unsigned)bl_red64(acc, p, magic), p);
        }
        a[i] = v;
        nz = i > k && v != 0u;
    }
    const unsigned bal = __ballot_sync(0xffffffffu, nz);     // rows of a warp are consecutive
    if ((tid & 31) == 0 && bal) { atomicMin(&st[2], i + __ffs(bal) - 1); atomicAdd(&st[3], __popc(bal)); }
    __syncthreads();
    if (tid == 0) {                                          // the last block to finish runs the pivot step
        __threadfence();
        s_last = atomicAdd(&st[4], 1) == (int)gridDim.x - 1;
    }
    __syncthreads();
    if (s_last) {
        __threadfence();
        bl_hess_piv_block(H, n, k0, j, b, VT, YT, Tm, Q, perm, a, st, p);
    }
}

// The pivot step, run by one whole block once every block of bl_hess_col_kernel has stored its part of a and its
// atomics (a is read through volatile: it was written by other blocks).
__device__ void bl_hess_piv_block(unsigned* H, int n, int k0, int j, int b, unsigned* VT, unsigned* YT, unsigned* Tm,
    unsigned* Q, int* perm, volatile unsigned* a, int* st, unsigned long long p) {
    __shared__ int s_piv, s_cnt;
    const int tid = threadIdx.x, NT = blockDim.x, k = k0 + j;
    if (tid == 0) { s_piv = atomicAdd(&st[2], 0); s_cnt = atomicAdd(&st[3], 0); }
    __syncthreads();
    const int piv = s_piv;
    if (piv < n && piv != k + 1) {
        for (int c = tid; c < n; c += NT) {
            const unsigned t = H[(size_t)(k + 1) * n + c];
            H[(size_t)(k + 1) * n + c] = H[(size_t)piv * n + c];
            H[(size_t)piv * n + c] = t;
        }
        __syncthreads();
        for (int r = tid; r < n; r += NT) {
            unsigned t = H[(size_t)r * n + k + 1]; H[(size_t)r * n + k + 1] = H[(size_t)r * n + piv]; H[(size_t)r * n + piv] = t;
            t = Q[(size_t)r * n + k + 1]; Q[(size_t)r * n + k + 1] = Q[(size_t)r * n + piv]; Q[(size_t)r * n + piv] = t;
        }
        for (int l = tid; l < j; l += NT) {
            unsigned t = VT[(size_t)l * n + k + 1]; VT[(size_t)l * n + k + 1] = VT[(size_t)l * n + piv]; VT[(size_t)l * n + piv] = t;
            t = YT[(size_t)l * n + k + 1]; YT[(size_t)l * n + k + 1] = YT[(size_t)l * n + piv]; YT[(size_t)l * n + piv] = t;
        }
        if (tid == 0) {
            const unsigned t = a[k + 1]; a[k + 1] = a[piv]; a[piv] = t;
            const int tp = perm[k + 1]; perm[k + 1] = perm[piv]; perm[piv] = tp;
        }
    }
    __syncthreads();
    if (tid == 0) {
        const int any = (piv < n && s_cnt >= 2) ? 1 : 0;     // after the swap: a nonzero below row k+1
        st[0] = any;
        st[1] = any ? (int)bl_inv_mod(a[k + 1], (unsigned)p) : 0;
        st[2] = n;
        st[3] = 0;
        st[4] = 0;
        Tm[(size_t)j * b + j] = 1u;
    }
    const unsigned long long magic = ~0ULL / p;
    for (int l = tid; l < j; l += NT) {                     // row j of T = (I + E^T V)^{-1}
        unsigned long long acc = 0;
        for (int s = l; s < j; ++s) acc = bl_red64(acc + (unsigned long long)VT[(size_t)s * n + k + 1] * Tm[(size_t)s * b + l], p, magic);
        Tm[(size_t)j * b + l] = acc ? (unsigned)(p - acc) : 0u;
    }
}

// Rows k0+1..n-1, one warp per row: Y[row, j] = (1 / a_{k+1}) sum_{c >= k+2} H[row][c] a[c]  (= A m_j); lane 0 also
// stores m_j[row] = a[row] / a_{k+1} (row > k+1) in VT and adds it to Q[perm[row]][k+1], and the final entry of
// column k in PT[j][row]. With st[0] == 0 the step eliminates nothing: Y[:, j] = 0, m_j = 0.
__global__ void __launch_bounds__(256) bl_hess_gemv_kernel(const unsigned* H, int n, int k0, int j, const unsigned* a, unsigned* VT,
    unsigned* YT, unsigned* PT, unsigned* Q, const int* perm, const int* st, unsigned long long p, unsigned long long magic,
    unsigned long long sub63) {
    const int row = k0 + 1 + (int)(((unsigned long long)blockIdx.x * blockDim.x + threadIdx.x) >> 5);
    const int lane = (int)(threadIdx.x & 31u), k = k0 + j;
    if (row >= n) return;                                    // whole warp leaves together
    const unsigned ai = a[row];
    if (!st[0]) {
        if (lane == 0) { YT[(size_t)j * n + row] = 0u; PT[(size_t)j * n + row] = row <= k + 1 ? ai : 0u; }
        return;
    }
    const unsigned* hr = H + (size_t)row * n;
    unsigned long long acc = 0;
    int c = k + 2 + lane;
    for (; c + 96 < n; c += 128) {
        acc += (unsigned long long)hr[c] * a[c];
        if (acc >= (1ULL << 63)) acc -= sub63;
        acc += (unsigned long long)hr[c + 32] * a[c + 32];
        if (acc >= (1ULL << 63)) acc -= sub63;
        acc += (unsigned long long)hr[c + 64] * a[c + 64];
        if (acc >= (1ULL << 63)) acc -= sub63;
        acc += (unsigned long long)hr[c + 96] * a[c + 96];
        if (acc >= (1ULL << 63)) acc -= sub63;
    }
    for (; c < n; c += 32) {
        acc += (unsigned long long)hr[c] * a[c];
        if (acc >= (1ULL << 63)) acc -= sub63;
    }
    unsigned long long s = bl_red64(acc, p, magic);         // < p: the 32-lane sum stays < 2^36
    for (int off = 16; off > 0; off >>= 1) s += __shfl_down_sync(0xffffffffu, s, off);
    if (lane == 0) {
        const unsigned long long inv = (unsigned)st[1];
        YT[(size_t)j * n + row] = (unsigned)bl_red64(bl_red64(s, p, magic) * inv, p, magic);
        PT[(size_t)j * n + row] = row <= k + 1 ? ai : 0u;
        if (row > k + 1 && ai) {
            const unsigned m = (unsigned)bl_red64((unsigned long long)ai * inv, p, magic);
            VT[(size_t)j * n + row] = m;
            unsigned* qe = &Q[(size_t)perm[row] * n + k + 1];
            *qe = bl_dadd(*qe, m, p);
        }
    }
}

// Vr[r][l] = VT[l][r0 + r]  (r < rows, l < nb): V as a row-major rows x nb matrix
__global__ void bl_hess_vr_kernel(const unsigned* VT, int n, int r0, int rows, int nb, unsigned* Vr) {
    const size_t total = (size_t)rows * nb;
    for (size_t o = (size_t)blockIdx.x * blockDim.x + threadIdx.x; o < total; o += (size_t)gridDim.x * blockDim.x) {
        const int r = (int)(o / (size_t)nb), l = (int)(o % (size_t)nb);
        Vr[o] = VT[(size_t)l * n + r0 + r];
    }
}

// Rows 0..k0 of the panel from Yt = Y[0:k0+1, :] (ld nb): final panel column l is A[:, k0+l] + Y[:, l-1] (l >= 1),
// and Y[:, nb-1] goes to YT for the correction of column kend.
__global__ void bl_hess_top_kernel(const unsigned* H, int n, int k0, int nb, const unsigned* Yt, unsigned* PT, unsigned* YT, unsigned long long p) {
    const size_t total = (size_t)(k0 + 1) * nb;
    for (size_t o = (size_t)blockIdx.x * blockDim.x + threadIdx.x; o < total; o += (size_t)gridDim.x * blockDim.x) {
        const int i = (int)(o / (size_t)nb), l = (int)(o % (size_t)nb);
        const unsigned h = H[(size_t)i * n + k0 + l];
        PT[(size_t)l * n + i] = l > 0 ? bl_dadd(h, Yt[o - 1], p) : h;
        if (l == nb - 1) YT[(size_t)(nb - 1) * n + i] = Yt[o];
    }
}

// H[i][k0 + l] = PT[l][i] for all rows i, l < nb
__global__ void bl_hess_put_kernel(unsigned* H, int n, int k0, int nb, const unsigned* PT) {
    const size_t total = (size_t)n * nb;
    for (size_t o = (size_t)blockIdx.x * blockDim.x + threadIdx.x; o < total; o += (size_t)gridDim.x * blockDim.x) {
        const int i = (int)(o / (size_t)nb), l = (int)(o % (size_t)nb);
        H[(size_t)i * n + k0 + l] = PT[(size_t)l * n + i];
    }
}

// Column kend += Y'[:, nb-1] = y - V T (E^T y),  y = YT[nb-1]
__global__ void __launch_bounds__(1024) bl_hess_yl_kernel(unsigned* H, int n, int k0, int nb, int b, const unsigned* VT, const unsigned* YT,
    const unsigned* Tm, int kend, unsigned long long p, unsigned long long magic) {
    __shared__ unsigned u[BL_HESS_GPANEL];
    const int tid = threadIdx.x, NT = blockDim.x;
    const unsigned* y = YT + (size_t)(nb - 1) * n;
    for (int s = tid; s < nb; s += NT) {
        unsigned long long acc = 0;
        for (int l = 0; l <= s; ++l) acc = bl_red64(acc + (unsigned long long)Tm[(size_t)s * b + l] * y[k0 + 1 + l], p, magic);
        u[s] = (unsigned)acc;
    }
    __syncthreads();
    const unsigned long long sub63 = ((1ULL << 63) / p) * p;
    for (int i = tid; i < n; i += NT) {
        unsigned long long acc = 0;
        for (int l = 0; l < nb; ++l) {
            acc += (unsigned long long)VT[(size_t)l * n + i] * u[l];
            if (acc >= (1ULL << 63)) acc -= sub63;
        }
        unsigned* e = &H[(size_t)i * n + kend];
        *e = bl_dadd(*e, bl_dsub(y[i], (unsigned)bl_red64(acc, p, magic), p), p);
    }
}

__global__ void bl_identity_perm_kernel(unsigned* Q, int* perm, int n) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) { Q[(size_t)i * n + i] = 1u; perm[i] = i; }
}

// H (device, n x n) is reduced in place; Q (device, n x n) receives the transformation.
inline void bl_hessenberg_dev(BlGpuCtx& g, int n, unsigned* dH, unsigned* dQ, unsigned long long p, unsigned long long magic) {
    const cudaStream_t s = g.s;
    const size_t nn = (size_t)n * n;
    BL_CUDA_CHECK(cudaMemsetAsync(dQ, 0, nn * 4, s));
    BlDevMem dperm, dVT, dYT, dPT, dTm, da, dst, dW, dVr, dYt;
    dperm.alloc((size_t)n * sizeof(int));
    bl_identity_perm_kernel << <bl_grid((size_t)n, 256), 256, 0, s >> > (dQ, dperm.i(), n);
    BL_CUDA_CHECK(cudaGetLastError());
    if (n < 3) return;
    const int b = BL_HESS_GPANEL, T = 256;
    dVT.alloc((size_t)b * n * 4);
    dYT.alloc((size_t)b * n * 4);
    dPT.alloc((size_t)b * n * 4);
    dTm.alloc((size_t)b * b * 4);
    da.alloc((size_t)n * 4);
    dst.alloc(5 * sizeof(int));
    dW.alloc((size_t)b * n * 4);
    dVr.alloc((size_t)b * n * 4);
    dYt.alloc((size_t)b * n * 4);
    const int st0[5] = { 0, 0, n, 0, 0 };
    BL_CUDA_CHECK(cudaMemcpyAsync(dst.ptr, st0, sizeof(st0), cudaMemcpyHostToDevice, s));
    const unsigned long long sub63 = ((1ULL << 63) / p) * p;
    for (int k0 = 0; k0 + 2 < n; k0 += b) {
        const int nb = std::min(b, n - 2 - k0), rows = n - k0 - 1;     // rows k0+1..n-1 are formed step by step
        const int gC = (rows + T - 1) / T, gW = bl_grid((size_t)rows * 32, T);
        BL_CUDA_CHECK(cudaMemsetAsync(dTm.ptr, 0, (size_t)b * b * 4, s));
        BL_CUDA_CHECK(cudaMemsetAsync(dVT.ptr, 0, (size_t)nb * n * 4, s));
        for (int j = 0; j < nb; ++j) {
            bl_hess_col_kernel << <gC, T, 0, s >> > (dH, n, k0, j, b, dVT.u(), dYT.u(), dTm.u(), dQ, dperm.i(), da.u(), dst.i(), p, magic, sub63);
            bl_hess_gemv_kernel << <gW, T, 0, s >> > (dH, n, k0, j, da.u(), dVT.u(), dYT.u(), dPT.u(), dQ, dperm.i(), dst.i(), p, magic, sub63);
            if ((j & 15) == 15) BL_CUDA_CHECK(cudaGetLastError());
        }
        const int kend = k0 + nb, wc = n - kend, vr = n - k0 - 2;      // V is zero above row k0+2
        bl_hess_vr_kernel << <bl_grid((size_t)vr * nb, T), T, 0, s >> > (dVT.u(), n, k0 + 2, vr, nb, dVr.u());
        bl_gemm_dev(g, k0 + 1, vr, nb, dH + k0 + 2, (size_t)n, dVr.u(), (size_t)nb, dYt.u(), (size_t)nb, 0, p, magic);   // Y[0:k0+1, :]
        bl_hess_top_kernel << <bl_grid((size_t)(k0 + 1) * nb, T), T, 0, s >> > (dH, n, k0, nb, dYt.u(), dPT.u(), dYT.u(), p);
        bl_hess_put_kernel << <bl_grid((size_t)n * nb, T), T, 0, s >> > (dH, n, k0, nb, dPT.u());
        bl_gemm_dev(g, nb, nb, wc, dTm.u(), (size_t)b, dH + (size_t)(k0 + 1) * n + kend, (size_t)n, dW.u(), (size_t)wc, 0, p, magic);
        bl_hess_yl_kernel << <1, 1024, 0, s >> > (dH, n, k0, nb, b, dVT.u(), dYT.u(), dTm.u(), kend, p, magic);
        bl_gemm_dev(g, vr, nb, wc, dVr.u(), (size_t)nb, dW.u(), (size_t)wc, dH + (size_t)(k0 + 2) * n + kend, (size_t)n, 2, p, magic);
    }
    BL_CUDA_CHECK(cudaGetLastError());
}

// =====================================================================================================
//  Characteristic polynomial of an unreduced Hessenberg block on the GPU (as charpoly_block_cpu):
//  per block of 64 steps, G = Hc^T Q (tensor cores) and one halo kernel for the steps (chunks of BL_CP_GCH
//  coefficients plus a halo of one coefficient per step, steps separated by __syncthreads). The product is taken
//  on two levels: once per super-block of BL_CP_GSUPER steps for all rows of Q before it, then per block for the
//  rows inside the super-block, so the large operand Q is read n / BL_CP_GSUPER times instead of n / 64.
// =====================================================================================================
#define BL_CP_GCH 96
#define BL_CP_GSUPER 256

// HcT[t][i - i0] = H[b0+i][b0+kc+t-1]  (t < nb, i0 <= i < i1)
__global__ void bl_cp_hct_kernel(const unsigned* H, size_t ldh, int b0, int i0, int i1, int kc, int nb, unsigned* HcT) {
    const int w = i1 - i0;
    const size_t total = (size_t)nb * w;
    for (size_t o = (size_t)blockIdx.x * blockDim.x + threadIdx.x; o < total; o += (size_t)gridDim.x * blockDim.x) {
        const int i = i0 + (int)(o % (size_t)w), t = (int)(o / (size_t)w);
        HcT[o] = H[(size_t)(b0 + i) * ldh + (size_t)(b0 + kc + t - 1)];
    }
}

__global__ void __launch_bounds__(192) bl_cp_halo_kernel(const unsigned* H, size_t ldh, int b0, int k0, int nb, int m, unsigned* Qm, size_t ldq,
    const unsigned* G, int ldg, const unsigned* hinv, unsigned s, unsigned* out,
    unsigned long long p, unsigned long long magic, unsigned long long sub63) {
    BL_DYN_SMEM(unsigned, Ql);
    const int k1 = k0 + nb, c0 = blockIdx.x * BL_CP_GCH, c1 = bl_imin(k1, c0 + BL_CP_GCH);
    const int base = bl_imax(0, c0 - (nb - 1)), W = c1 - base;
    const int tid = threadIdx.x, NT = blockDim.x;
    for (int e = tid; e < nb * W; e += NT) Ql[e] = 0u;
    __syncthreads();
    for (int t = 0; t < nb; ++t) {
        const int k = k0 + t, L = bl_imax(0, c0 - (nb - 1 - t));
        const unsigned long long sc = (k < m) ? hinv[k] : s;
        const unsigned* hcol = H + (size_t)(b0 + k0) * ldh + (size_t)(b0 + k - 1);   // h(k0+i, k-1) = hcol[i ldh]
        for (int c = L + tid; c < c1; c += NT) {
            unsigned v = 0u;
            if (c >= 1) v = (t == 0) ? Qm[(size_t)(k0 - 1) * ldq + (size_t)(c - 1)] : Ql[(t - 1) * W + (c - 1 - base)];
            if (c < k0) v = bl_dsub(v, G[(size_t)t * ldg + c], p);
            unsigned long long acc = 0;
            for (int i = 0; i < t; ++i) {
                acc += (unsigned long long)hcol[(size_t)i * ldh] * Ql[i * W + (c - base)];
                if (acc >= (1ULL << 63)) acc -= sub63;
            }
            v = bl_dsub(v, (unsigned)bl_red64(acc, p, magic), p);
            v = (unsigned)bl_red64((unsigned long long)v * sc, p, magic);
            Ql[t * W + (c - base)] = v;
            if (c >= c0) { if (k < m) Qm[(size_t)k * ldq + c] = v; else out[c] = v; }
        }
        __syncthreads();
    }
}

// Monic characteristic polynomial of the block H[b0..b0+m) of the device matrix H (ld ldh); hinv[k] =
// 1/h(k,k-1) (k = 1..m-1), s = prod h(k,k-1), both from the host.
inline void bl_charpoly_dev(BlGpuCtx& g, const unsigned* dH, size_t ldh, int b0, int m, const std::vector<unsigned>& hinv,
    unsigned s, std::vector<unsigned>& out, unsigned long long p, unsigned long long magic) {
    const cudaStream_t st = g.s;
    const int bs = 64, ss = BL_CP_GSUPER;
    const size_t ldq = (size_t)m + 1;
    BlDevMem dQ, dG, dHc, dhinv, dout;
    dQ.alloc((size_t)m * ldq * 4);
    dG.alloc((size_t)ss * m * 4);
    dHc.alloc((size_t)ss * m * 4);
    dhinv.alloc(((size_t)m + 1) * 4);
    dout.alloc(((size_t)m + 1) * 4);
    BL_CUDA_CHECK(cudaMemsetAsync(dQ.ptr, 0, (size_t)m * ldq * 4, st));
    BL_CUDA_CHECK(cudaMemcpyAsync(dhinv.ptr, hinv.data(), ((size_t)m + 1) * 4, cudaMemcpyHostToDevice, st));
    const unsigned one = 1u;
    BL_CUDA_CHECK(cudaMemcpyAsync(dQ.ptr, &one, 4, cudaMemcpyHostToDevice, st));
    const unsigned long long sub63 = ((1ULL << 63) / p) * p;
    for (int K0 = 1; K0 <= m; K0 += ss) {
        // super-block of steps [K0, K1): coupling to the rows Q[0:K0) (Q[i][c] = 0 for c > i, so gw columns cover
        // every sub-block of it)
        const int K1 = std::min(m + 1, K0 + ss), ns = K1 - K0, gw = K1 - 1;
        bl_cp_hct_kernel << <bl_grid((size_t)ns * K0, 256), 256, 0, st >> > (dH, ldh, b0, 0, K0, K0, ns, dHc.u());
        bl_gemm_dev(g, ns, K0, gw, dHc.u(), (size_t)K0, dQ.u(), ldq, dG.u(), (size_t)gw, 0, p, magic);
        for (int k0 = K0; k0 < K1; k0 += bs) {
            const int k1 = std::min(K1, k0 + bs), nb = k1 - k0, inner = k0 - K0;
            unsigned* Gs = dG.u() + (size_t)(k0 - K0) * gw;
            if (inner > 0) {                                   // coupling to the rows Q[K0:k0) of this super-block
                bl_cp_hct_kernel << <bl_grid((size_t)nb * inner, 256), 256, 0, st >> > (dH, ldh, b0, K0, k0, k0, nb, dHc.u());
                bl_gemm_dev(g, nb, inner, k0, dHc.u(), (size_t)inner, dQ.u() + (size_t)K0 * ldq, ldq, Gs, (size_t)gw, 1, p, magic);
            }
            const int nch = (k1 + BL_CP_GCH - 1) / BL_CP_GCH;
            const int threads = ((BL_CP_GCH + nb - 1) + 31) / 32 * 32;
            const size_t smem = (size_t)nb * (BL_CP_GCH + nb - 1) * 4;
            bl_cp_halo_kernel << <nch, threads, smem, st >> > (dH, ldh, b0, k0, nb, m, dQ.u(), ldq, Gs, gw, dhinv.u(), s, dout.u(), p, magic, sub63);
            BL_CUDA_CHECK(cudaGetLastError());
        }
    }
    out.resize((size_t)m + 1);
    BL_CUDA_CHECK(cudaMemcpyAsync(out.data(), dout.ptr, ((size_t)m + 1) * 4, cudaMemcpyDeviceToHost, st));
    bl_sync(g);
}

// =====================================================================================================
//  Eigenvectors of a Hessenberg matrix on the GPU (as hess_eigvecs_cpu), blocked back-substitution on two levels:
//  per super-block of BL_EV_GSUPER rows one product (tensor cores) for the coupling to all rows below it, then per
//  sub-block of BL_EV_GBLOCK rows a small product for the coupling to the rows below it inside the super-block and
//  one kernel (one thread per column) for the steps inside the sub-block. The two levels keep the number of passes
//  over the solved rows (the large operand of the coupling products) at n / BL_EV_GSUPER.
// =====================================================================================================
#define BL_EV_GBLOCK 64
#define BL_EV_GSUPER 256

__global__ void __launch_bounds__(128) bl_ev_sub_kernel(const unsigned* H, int n, int s0, int s1, int bt, const unsigned* hinvn, unsigned* X, size_t ldx,
    int ncols, const unsigned* lam, const unsigned* T, size_t ldt, unsigned* res,
    unsigned long long p, unsigned long long magic, unsigned long long sub63) {
    __shared__ unsigned sh[BL_EV_GBLOCK][BL_EV_GBLOCK + 1];
    __shared__ unsigned shi[BL_EV_GBLOCK];
    const int h = s1 - s0, tid = threadIdx.x;
    for (int e = tid; e < h * h; e += blockDim.x) sh[e / h][e % h] = H[(size_t)(s0 + e / h) * n + (size_t)(s0 + e % h)];
    for (int e = tid; e < h; e += blockDim.x) shi[e] = hinvn[s0 + e];
    __syncthreads();
    const int c = blockIdx.x * blockDim.x + tid;
    if (c >= ncols) return;
    const unsigned long long lc = lam[c];
    for (int i = s1 - 1; i >= s0; --i) {
        const int a = i - s0;
        unsigned long long acc = T[(size_t)a * ldt + c];
        for (int jj = i; jj < s1; ++jj) {
            acc += (unsigned long long)sh[a][jj - s0] * X[(size_t)jj * ldx + c];
            if (acc >= (1ULL << 63)) acc -= sub63;
        }
        unsigned v = (unsigned)bl_red64(acc, p, magic);
        v = bl_dsub(v, (unsigned)bl_red64(lc * X[(size_t)i * ldx + c], p, magic), p);
        if (i > bt) X[(size_t)(i - 1) * ldx + c] = (unsigned)bl_red64((unsigned long long)v * shi[a], p, magic);
        else res[c] = v;
    }
}

// X[i][c] += tc[c] XE[i][-1-pe[c]] for rows [bt, bb) and P columns with pe[c] < 0
__global__ void bl_ev_comb_kernel(unsigned* X, size_t ldx, const unsigned* XE, size_t lde, int bt, int bb, int np,
    const unsigned* tc, const int* pe, unsigned long long p, unsigned long long magic) {
    const size_t total = (size_t)(bb - bt) * np;
    for (size_t o = (size_t)blockIdx.x * blockDim.x + threadIdx.x; o < total; o += (size_t)gridDim.x * blockDim.x) {
        const int i = bt + (int)(o / (size_t)np), c = (int)(o % (size_t)np);
        if (pe[c] >= 0 || !tc[c]) continue;
        unsigned* e = &X[(size_t)i * ldx + c];
        *e = bl_dadd(*e, (unsigned)bl_red64((unsigned long long)tc[c] * XE[(size_t)i * lde + (size_t)(-1 - pe[c])], p, magic), p);
    }
}

// Back-substitution of block [bt, bb) for the first ncols columns of X (ld ldx); rows below rlo are zero.
inline void bl_ev_rows_dev(BlGpuCtx& g, const unsigned* dH, int n, int bt, int bb, const unsigned* dhinvn, unsigned* dX, size_t ldx,
    int ncols, int rlo, const unsigned* dlam, unsigned* dres, unsigned long long p, unsigned long long magic) {
    if (ncols <= 0) return;
    const int bs = BL_EV_GBLOCK, ss = BL_EV_GSUPER;
    BlDevMem dT;
    dT.alloc((size_t)ss * ncols * 4);
    const unsigned long long sub63 = ((1ULL << 63) / p) * p;
    for (int S1 = bb; S1 > bt; S1 -= ss) {
        const int S0 = std::max(bt, S1 - ss), hs = S1 - S0, below = rlo - S1;
        if (below > 0) bl_gemm_dev(g, hs, below, ncols, dH + (size_t)S0 * n + S1, (size_t)n, dX + (size_t)S1 * ldx, ldx, dT.u(), (size_t)ncols, 0, p, magic);
        else bl_dev_set(g, dT.u(), hs, ncols, (size_t)ncols, 0u);
        for (int s1 = S1; s1 > S0; s1 -= bs) {
            const int s0 = std::max(S0, s1 - bs), h = s1 - s0, inner = S1 - s1;
            unsigned* Ts = dT.u() + (size_t)(s0 - S0) * ncols;
            if (inner > 0) bl_gemm_dev(g, h, inner, ncols, dH + (size_t)s0 * n + s1, (size_t)n, dX + (size_t)s1 * ldx, ldx, Ts, (size_t)ncols, 1, p, magic);
            bl_ev_sub_kernel << <(ncols + 127) / 128, 128, 0, g.s >> > (dH, n, s0, s1, bt, dhinvn, dX, ldx, ncols, dlam, Ts, (size_t)ncols, dres, p, magic, sub63);
            BL_CUDA_CHECK(cudaGetLastError());
        }
    }
}

// Same contract as hess_eigvecs_cpu (Field-free: p, magic), H and X on the device.
inline void bl_eigvecs_dev(BlGpuCtx& g, int n, const unsigned* dH, const std::vector<unsigned>& hinvn,
    const std::vector<int>& b0, const std::vector<int>& b1, const std::vector<unsigned>& lam, const std::vector<int>& seed,
    unsigned* dX, unsigned long long p, unsigned long long magic) {
    using namespace BL;
    const cudaStream_t s = g.s;
    const int nc = (int)lam.size();
    BL_CUDA_CHECK(cudaMemsetAsync(dX, 0, (size_t)n * nc * 4, s));
    BlDevMem dhinvn, dlam, dres;
    dhinvn.alloc((size_t)n * 4);
    dlam.alloc((size_t)std::max(nc, 1) * 4);
    dres.alloc((size_t)std::max(nc, 1) * 4);
    BL_CUDA_CHECK(cudaMemcpyAsync(dhinvn.ptr, hinvn.data(), (size_t)n * 4, cudaMemcpyHostToDevice, s));
    if (nc) BL_CUDA_CHECK(cudaMemcpyAsync(dlam.ptr, lam.data(), (size_t)nc * 4, cudaMemcpyHostToDevice, s));
    const Field F(p);
    std::vector<unsigned> res((size_t)nc), resE;
    for (int j = (int)b0.size() - 1; j >= 0; --j) {
        const int bt = b0[(size_t)j], bb = b1[(size_t)j];
        const EigCols E = eig_cols_for_block(lam, seed, j);
        const int na = E.np + E.ns, ne = (int)E.lamE.size();
        if (E.ns > 0) bl_dev_set(g, dX + (size_t)(bb - 1) * nc + E.np, 1, E.ns, (size_t)nc, 1u);
        bl_ev_rows_dev(g, dH, n, bt, bb, dhinvn.u(), dX, (size_t)nc, na, n, dlam.u(), dres.u(), p, magic);
        BlDevMem dXE, dlamE, dresE;
        if (ne > 0) {
            dXE.alloc((size_t)n * ne * 4);
            dlamE.alloc((size_t)ne * 4);
            dresE.alloc((size_t)ne * 4);
            BL_CUDA_CHECK(cudaMemsetAsync(dXE.ptr, 0, (size_t)n * ne * 4, s));
            bl_dev_set(g, dXE.u() + (size_t)(bb - 1) * ne, 1, ne, (size_t)ne, 1u);
            BL_CUDA_CHECK(cudaMemcpyAsync(dlamE.ptr, E.lamE.data(), (size_t)ne * 4, cudaMemcpyHostToDevice, s));
            bl_ev_rows_dev(g, dH, n, bt, bb, dhinvn.u(), dXE.u(), (size_t)ne, ne, bb, dlamE.u(), dresE.u(), p, magic);
            resE.resize((size_t)ne);
            BL_CUDA_CHECK(cudaMemcpyAsync(resE.data(), dresE.ptr, (size_t)ne * 4, cudaMemcpyDeviceToHost, s));
        }
        if (na) BL_CUDA_CHECK(cudaMemcpyAsync(res.data(), dres.ptr, (size_t)na * 4, cudaMemcpyDeviceToHost, s));
        bl_sync(g);
        for (int c = E.np; c < na; ++c)
            if (res[(size_t)c]) throw std::runtime_error("eigenvalue of a Hessenberg block has no eigenvector (not diagonalizable over F_p)");
        std::vector<unsigned> tc((size_t)E.np, 0u);
        bool anyt = false;
        for (int c = 0; c < E.np; ++c) {
            const int pe = E.pe[(size_t)c];
            if (pe >= 0) {
                if (res[(size_t)c]) throw std::runtime_error("inconsistent eigenvector equations (not diagonalizable over F_p)");
                continue;
            }
            const unsigned rh = resE[(size_t)(-1 - pe)];
            if (!rh) throw std::logic_error("Hessenberg eigenvectors: homogeneous residual is zero for a non-eigenvalue");
            tc[(size_t)c] = (unsigned)F.neg(F.mul(res[(size_t)c], F.inv(rh)));
            anyt = anyt || tc[(size_t)c];
        }
        if (anyt) {
            BlDevMem dtc, dpe;
            dtc.alloc((size_t)E.np * 4);
            bl_upload_idx(g, dpe, E.pe);
            BL_CUDA_CHECK(cudaMemcpyAsync(dtc.ptr, tc.data(), (size_t)E.np * 4, cudaMemcpyHostToDevice, s));
            bl_ev_comb_kernel << <bl_grid((size_t)(bb - bt) * E.np, 256), 256, 0, s >> > (dX, (size_t)nc, dXE.u(), (size_t)ne, bt, bb, E.np, dtc.u(), dpe.i(), p, magic);
            BL_CUDA_CHECK(cudaGetLastError());
            bl_sync(g);
        }
    }
    bl_sync(g);
}

inline std::string bl_gpu_name() {
    int dev = 0;
    cudaDeviceProp prop;
    if (cudaGetDevice(&dev) != cudaSuccess || cudaGetDeviceProperties(&prop, dev) != cudaSuccess) {
        cudaGetLastError();
        return "no CUDA device";
    }
    return std::string(prop.name);
}


// =====================================================================================================
//  Matrices with lazy host/device residency, and the Engine through which both methods run every primitive:
//  on the GPU when allowed and the size reaches g_bl_policy, otherwise (or after a CUDA error) on the CPU.
//  A matrix lives where it was produced; it is copied only when an operation on the other side needs it,
//  so chains of GPU operations never touch the host.
// =====================================================================================================
namespace BL {

    inline std::mutex& mat_transfer_mutex() { static std::mutex m; return m; }   // residency changes of shared inputs

    struct Mat {
        int r = 0, c = 0;
        mutable std::vector<u32> h;         // host copy (valid if hv)
        mutable BlDevMem d;                 // device copy, row-major with ld = c (valid if dv)
        mutable std::atomic<bool> hv{ false }, dv{ false };
        Mat() {}
        Mat(Mat&& o) noexcept : r(o.r), c(o.c), h(std::move(o.h)), d(std::move(o.d)), hv(o.hv.load()), dv(o.dv.load()) {
            o.r = o.c = 0; o.hv = false; o.dv = false;
        }
        Mat& operator=(Mat&& o) noexcept {
            if (this != &o) {
                r = o.r; c = o.c; h = std::move(o.h); d = std::move(o.d); hv = o.hv.load(); dv = o.dv.load();
                o.r = o.c = 0; o.hv = false; o.dv = false;
            }
            return *this;
        }
        Mat(const Mat&) = delete;
        Mat& operator=(const Mat&) = delete;
        size_t size() const { return (size_t)r * c; }
        bool empty() const { return r == 0 || c == 0; }
        static Mat host(int rows, int cols, bool zero = true) {
            Mat m;
            m.r = rows; m.c = cols;
            m.h.resize(m.size());
            if (zero) std::fill(m.h.begin(), m.h.end(), 0u);
            m.hv = true;
            return m;
        }
        static Mat device(int rows, int cols) {             // uninitialized
            Mat m;
            m.r = rows; m.c = cols;
            m.d.alloc(std::max<size_t>(m.size(), 1) * 4);
            m.dv = true;
            return m;
        }
        static Mat from(int rows, int cols, std::vector<u32>&& v) {
            Mat m;
            m.r = rows; m.c = cols;
            m.h.swap(v);
            m.hv = true;
            return m;
        }
        const u32* hp() const {                              // host data (downloads if needed)
            if (hv) return h.data();
            std::lock_guard<std::mutex> lk(mat_transfer_mutex());
            if (!hv) {
                h.resize(size());
                if (size()) {
                    BlGpuCtx& g = bl_gpu_ctx();
                    BL_CUDA_CHECK(cudaMemcpyAsync(h.data(), d.ptr, size() * 4, cudaMemcpyDeviceToHost, g.s));
                    bl_sync(g);
                }
                hv = true;
            }
            return h.data();
        }
        u32* hw() { hp(); dv = false; return h.data(); }     // host data to be modified
        const u32* dp() const {                              // device data (uploads if needed)
            if (dv) return d.u();
            std::lock_guard<std::mutex> lk(mat_transfer_mutex());
            if (!dv) {
                d.alloc(std::max<size_t>(size(), 1) * 4);
                if (size()) {
                    BlGpuCtx& g = bl_gpu_ctx();
                    BL_CUDA_CHECK(cudaMemcpyAsync(d.ptr, h.data(), size() * 4, cudaMemcpyHostToDevice, g.s));
                    bl_sync(g);
                }
                dv = true;
            }
            return d.u();
        }
        u32* dw() { dp(); hv = false; return d.u(); }        // device data to be modified

    };

    // Row or column selection: a list of indices or the range [lo, lo + n).
    struct Idx {
        const std::vector<int>* v = nullptr;
        int lo = 0, n = 0;
        static Idx range(int lo_, int n_) { Idx x; x.lo = lo_; x.n = n_; return x; }
        static Idx list(const std::vector<int>& l) { Idx x; x.v = &l; x.n = (int)l.size(); return x; }
        int size() const { return n; }
        int at(int i) const { return v ? (*v)[(size_t)i] : lo + i; }
    };

    inline void bl_gpu_fail(const char* what, const std::exception& e) {
        fprintf(stderr, "[GPU] %s failed: %s -> CPU fallback\n", what, e.what());
        BlGpuCtx& g = bl_gpu_ctx();
        if (g.s) cudaStreamSynchronize(g.s);
        cudaGetLastError();
    }

    struct Engine {
        const Field& F;
        const bool gpu;
        std::atomic<int> n_gpu{ 0 }, n_cpu{ 0 };
        Engine(const Field& F_, bool gpu_) : F(F_), gpu(gpu_&& bl_gpu_ctx().ok) {}

        bool want_gemm(double m, double k, double n) const {
            const double s = (double)g_bl_policy.gemm;
            return gpu && g_bl_gpu_gemm_ok && k > 0 && m * k * n >= s * s * s;
        }
        bool want_rref(double r, double c) const { return gpu && g_bl_gpu_rref_ok && r * c >= (double)g_bl_policy.rref * g_bl_policy.rref; }
        bool want_hk(int v) const { return gpu && g_bl_gpu_hk_ok && v >= 3 && v >= g_bl_policy.hess; }
        bool want_data(const Mat& M) const { return gpu && g_bl_gpu_ops_ok && M.dv; }   // data operations run where the data is

        // Runs fg on the GPU if wanted; on a CUDA error (or if not wanted) runs fc on the CPU.
        template <class FG, class FC>
        void run(bool want, const char* what, FG fg, FC fc) {
            if (want) {
                try { fg(); ++n_gpu; return; }
                catch (const bl_cuda_error& e) { bl_gpu_fail(what, e); }
            }
            ++n_cpu;
            fc();
        }

        Mat zeros(int rows, int cols, bool on_device) {
            if (on_device && gpu && g_bl_gpu_ops_ok) {
                try {
                    Mat m = Mat::device(rows, cols);
                    bl_dev_set(bl_gpu_ctx(), m.d.u(), rows, cols, (size_t)cols, 0u);
                    bl_sync(bl_gpu_ctx());
                    return m;
                }
                catch (const bl_cuda_error& e) { bl_gpu_fail("allocation", e); }
            }
            return Mat::host(rows, cols, true);
        }
        Mat clone(const Mat& M) {
            Mat out;
            run(want_data(M), "copy", [&] {
                BlGpuCtx& g = bl_gpu_ctx();
                out = Mat::device(M.r, M.c);
                if (M.size()) BL_CUDA_CHECK(cudaMemcpyAsync(out.d.ptr, M.dp(), M.size() * 4, cudaMemcpyDeviceToDevice, g.s));
                bl_sync(g);
                }, [&] { out = Mat::host(M.r, M.c, false); if (M.size()) std::copy(M.hp(), M.hp() + M.size(), out.h.begin()); });
            return out;
        }

        // C = A B (mode 0, C created) or C +-= A B (mode 1 / 2, C must exist)
        void mul(const Mat& A, const Mat& B, Mat& C, int mode = 0) {
            const int m = A.r, k = A.c, n = B.c;
            if (A.c != B.r) throw std::logic_error("Engine::mul: inner dimensions differ");
            if (mode != 0 && (C.r != m || C.c != n)) throw std::logic_error("Engine::mul: output shape");
            run(want_gemm(m, k, n), "matrix product", [&] {
                BlGpuCtx& g = bl_gpu_ctx();
                if (mode == 0) C = Mat::device(m, n);
                u32* dc = C.dw();
                bl_gemm_dev(g, m, k, n, A.dp(), (size_t)k, B.dp(), (size_t)n, dc, (size_t)n, mode, F.p, F.magic);
                bl_sync(g);
                }, [&] {
                    if (mode == 0) C = Mat::host(m, n, false);
                    u32* hc = C.hw();
                    gemm(F.M, m, k, n, A.hp(), (size_t)k, B.hp(), (size_t)n, hc, (size_t)n, mode);
                    });
        }
        Mat mul(const Mat& A, const Mat& B) { Mat C; mul(A, B, C, 0); return C; }

        // C[:, c0 .. c0 + B.c) = A B  (C exists, row-major with leading dimension C.c); runs where C is.
        void mul_into(const Mat& A, const Mat& B, Mat& C, int c0) {
            const int m = A.r, k = A.c, n = B.c;
            if (A.c != B.r || C.r != m || c0 < 0 || c0 + n > C.c) throw std::logic_error("Engine::mul_into: shapes");
            if (m == 0 || n == 0) return;
            run(gpu && g_bl_gpu_gemm_ok && C.dv && k > 0, "matrix product", [&] {
                BlGpuCtx& g = bl_gpu_ctx();
                bl_gemm_dev(g, m, k, n, A.dp(), (size_t)k, B.dp(), (size_t)n, C.dw() + c0, (size_t)C.c, 0, F.p, F.magic);
                bl_sync(g);
                }, [&] { gemm(F.M, m, k, n, A.hp(), (size_t)k, B.hp(), (size_t)n, C.hw() + c0, (size_t)C.c, 0); });
        }

        // out = X^e; returns the products (exclusive: see bl_matpow_dev).
        int pow(const Mat& X, u64 e, Mat& out, bool exclusive = false) {
            const int v = X.r;
            int prods = 0;
            run(gpu && g_bl_gpu_gemm_ok && e >= 2 && v >= g_bl_policy.gemm, "matrix power", [&] {
                BlGpuCtx& g = bl_gpu_ctx();
                out = Mat::device(v, v);
                prods = bl_matpow_dev(g, v, X.dp(), e, out.d.u(), F.p, F.magic, exclusive);
                bl_sync(g);
                }, [&] {
                    out = Mat::host(v, v, false);
                    matpow_cpu(F, v, X.hp(), e, out.h.data());
                    prods = e > 1 ? bl_pow_best(e, 4).products : 0;
                    });
            return prods;
        }

        // In place, returns the rank. A CUDA error once the device copy is being reduced leaves it partly reduced (not
        // row-equivalent to M): the CPU then reduces the host copy if there is one (still M: dw() leaves it as it was);
        // if there is none, the error is passed on (the caller starts again from its own data).
        int rref(Mat& M, std::vector<int>& pc) {
            if (want_rref(M.r, M.c)) {
                const bool host = M.hv;
                bool touched = false;
                try {
                    BlGpuCtx& g = bl_gpu_ctx();
                    const int rank = bl_rref_dev(g, M.r, M.c, M.dw(), pc, F.p, F.magic, nullptr, nullptr, &touched);
                    ++n_gpu;
                    return rank;
                }
                catch (const bl_cuda_error& e) {
                    if (touched && !host) throw;
                    bl_gpu_fail("row reduction", e);
                    if (touched) { M.hv = true; M.dv = false; }
                }
            }
            ++n_cpu;
            return rref_cpu(F, M.r, M.c, M.hw(), pc);
        }

        // out[a][b] = (neg ? -1 : 1) M[ri(a)][ci(b)]
        Mat gather(const Mat& M, const Idx& ri, const Idx& ci, bool neg = false) {
            const int nr = ri.size(), nc = ci.size();
            Mat out;
            run(want_data(M) && (size_t)nr * nc > 0, "gather", [&] {
                BlGpuCtx& g = bl_gpu_ctx();
                BlDevMem dri, dci;
                if (ri.v) bl_upload_idx(g, dri, *ri.v);
                if (ci.v) bl_upload_idx(g, dci, *ci.v);
                out = Mat::device(nr, nc);
                bl_gather_kernel << <bl_grid((size_t)nr * nc, 256), 256, 0, g.s >> > (M.dp(), (size_t)M.c, ri.v ? dri.i() : nullptr, ri.lo,
                    ci.v ? dci.i() : nullptr, ci.lo, out.d.u(), (size_t)nc, nr, nc, neg ? 1 : 0, F.p);
                bl_sync(g);
                }, [&] {
                    out = Mat::host(nr, nc, false);
                    const u32* src = M.hp();
                    u32* dst = out.h.data();
                    pfor(0, nr, std::max(1, 65536 / std::max(nc, 1)), [&](int a) {
                        const u32* row = src + (size_t)ri.at(a) * M.c;
                        u32* o = dst + (size_t)a * nc;
                        if (ci.v) for (int b = 0; b < nc; ++b) o[b] = row[(*ci.v)[(size_t)b]];
                        else std::copy(row + ci.lo, row + ci.lo + nc, o);
                        if (neg) for (int b = 0; b < nc; ++b) o[b] = (u32)F.neg(o[b]);
                        });
                    });
                return out;
        }

        Mat transpose(const Mat& M) {                        // M^T
            Mat out;
            run(want_data(M) && M.size() > 0, "transpose", [&] {
                BlGpuCtx& g = bl_gpu_ctx();
                out = Mat::device(M.c, M.r);
                bl_transpose_kernel << <dim3((unsigned)((M.c + 31) / 32), (unsigned)std::min((M.r + 31) / 32, 65535)), dim3(32, 8), 0, g.s >> > (M.dp(), (size_t)M.c, M.r, M.c, out.d.u());
                BL_CUDA_CHECK(cudaGetLastError());
                bl_sync(g);
                }, [&] {
                    out = Mat::host(M.c, M.r, false);
                    const u32* s = M.hp();
                    u32* d = out.h.data();
                    pfor(0, M.c, 16, [&](int j) { for (int i = 0; i < M.r; ++i) d[(size_t)j * M.r + i] = s[(size_t)i * M.c + j]; });
                    });
            return out;
        }

        void add_diag(Mat& M, u32 v) {                       // M[i][i] += v
            const int cnt = std::min(M.r, M.c);
            run(want_data(M) && cnt > 0, "diagonal update", [&] {
                BlGpuCtx& g = bl_gpu_ctx();
                bl_add_diag_kernel << <bl_grid((size_t)cnt, 256), 256, 0, g.s >> > (M.dw(), (size_t)M.c, cnt, v, F.p);
                bl_sync(g);
                }, [&] { u32* h = M.hw(); for (int i = 0; i < cnt; ++i) h[(size_t)i * M.c + i] = (u32)F.add(h[(size_t)i * M.c + i], v); });
        }

        void add_at(Mat& M, const std::vector<int>& rows, int c0, u32 v) {   // M[rows[t]][c0 + t] += v
            const int cnt = (int)rows.size();
            if (cnt == 0) return;
            run(want_data(M), "update", [&] {
                BlGpuCtx& g = bl_gpu_ctx();
                BlDevMem dr;
                bl_upload_idx(g, dr, rows);
                bl_add_at_kernel << <bl_grid((size_t)cnt, 256), 256, 0, g.s >> > (M.dw(), (size_t)M.c, dr.i(), c0, cnt, v, F.p);
                bl_sync(g);
                }, [&] {
                    u32* h = M.hw();
                    for (int t = 0; t < cnt; ++t) { u32& e = h[(size_t)rows[(size_t)t] * M.c + c0 + t]; e = (u32)F.add(e, v); }
                    });
        }

        void scatter_rows(Mat& dst, const std::vector<int>& rows, const Mat& src, bool neg) {   // dst[rows[a]] = +-src[a]
            const int nr = (int)rows.size(), nc = src.c;
            if (nr == 0 || nc == 0) return;
            run(gpu && g_bl_gpu_ops_ok && dst.dv, "scatter", [&] {
                BlGpuCtx& g = bl_gpu_ctx();
                BlDevMem dr;
                bl_upload_idx(g, dr, rows);
                bl_scatter_rows_kernel << <bl_grid((size_t)nr * nc, 256), 256, 0, g.s >> > (dst.dw(), (size_t)dst.c, dr.i(), src.dp(), (size_t)src.c, nr, nc, neg ? 1 : 0, F.p);
                bl_sync(g);
                }, [&] {
                    u32* d = dst.hw();
                    const u32* s = src.hp();
                    pfor(0, nr, 64, [&](int a) {
                        u32* o = d + (size_t)rows[(size_t)a] * dst.c;
                        const u32* in = s + (size_t)a * nc;
                        for (int b = 0; b < nc; ++b) o[b] = neg ? (u32)F.neg(in[b]) : in[b];
                        });
                    });
        }

        void copy_cols(Mat& dst, int c0, const Mat& src) {   // dst[:, c0 .. c0+src.c) = src
            if (src.empty()) return;
            run(gpu && g_bl_gpu_ops_ok && dst.dv, "copy", [&] {
                BlGpuCtx& g = bl_gpu_ctx();
                bl_dev_copy2d(g, dst.dw() + c0, (size_t)dst.c, src.dp(), (size_t)src.c, src.r, src.c);
                bl_sync(g);
                }, [&] {
                    u32* d = dst.hw();
                    const u32* s = src.hp();
                    for (int i = 0; i < src.r; ++i) std::copy(s + (size_t)i * src.c, s + (size_t)(i + 1) * src.c, d + (size_t)i * dst.c + c0);
                    });
        }

        bool is_scalar(const Mat& M, u32& val) {             // M = val I ?
            bool scalar = true;
            val = 0;
            if (M.empty()) return true;
            if (M.r != M.c) return false;
            run(want_data(M), "scalar check", [&] {
                BlGpuCtx& g = bl_gpu_ctx();
                BlDevMem df;
                df.alloc(2 * sizeof(int));
                BL_CUDA_CHECK(cudaMemsetAsync(df.ptr, 0, 2 * sizeof(int), g.s));
                bl_scalar_check_kernel << <bl_grid(M.size(), 256), 256, 0, g.s >> > (M.dp(), M.r, M.c, df.i());
                int hf[2] = { 0, 0 };
                BL_CUDA_CHECK(cudaMemcpyAsync(hf, df.ptr, sizeof(hf), cudaMemcpyDeviceToHost, g.s));
                bl_sync(g);
                scalar = hf[0] == 0;
                val = (u32)hf[1];
                }, [&] {
                    const u32* X = M.hp();
                    const u32 c = X[0];
                    val = c;
                    for (int i = 0; i < M.r && scalar; ++i) {
                        const u32* r = X + (size_t)i * M.c;
                        for (int j = 0; j < M.c; ++j) if (r[j] != (i == j ? c : 0u)) { scalar = false; break; }
                    }
                    });
                return scalar;
        }

        // Columns scaled so that their first nonzero entry is 1; piv[c] = that row (eigenvector bases of the
        // Hessenberg-Krylov branch with simple eigenvalues).
        void norm_cols(Mat& Z, std::vector<int>& piv) {
            piv.assign((size_t)Z.c, -1);
            run(want_data(Z), "column normalization", [&] {
                BlGpuCtx& g = bl_gpu_ctx();
                BlDevMem dp;
                dp.alloc((size_t)std::max(Z.c, 1) * sizeof(int));
                bl_norm_cols_kernel << <(Z.c + 127) / 128, 128, 0, g.s >> > (Z.dw(), Z.r, Z.c, (size_t)Z.c, dp.i(), F.p, F.magic);
                BL_CUDA_CHECK(cudaMemcpyAsync(piv.data(), dp.ptr, (size_t)Z.c * sizeof(int), cudaMemcpyDeviceToHost, g.s));
                bl_sync(g);
                }, [&] {
                    u32* z = Z.hw();
                    pfor(0, Z.c, 16, [&](int c) {
                        int r = 0;
                        while (r < Z.r && z[(size_t)r * Z.c + c] == 0u) ++r;
                        if (r >= Z.r) return;
                        piv[(size_t)c] = r;
                        const u64 inv = F.inv(z[(size_t)r * Z.c + c]);
                        for (int i = r; i < Z.r; ++i) z[(size_t)i * Z.c + c] = (u32)F.mul(z[(size_t)i * Z.c + c], inv);
                        });
                    });
        }
    };

    inline std::vector<int> complement(int n, const std::vector<int>& pc) {      // sorted complement of pc in 0..n-1
        std::vector<char> used((size_t)n, 0);
        for (int c : pc) used[(size_t)c] = 1;
        std::vector<int> fc;
        fc.reserve((size_t)(n - (int)pc.size()));
        for (int j = 0; j < n; ++j) if (!used[(size_t)j]) fc.push_back(j);
        return fc;
    }

    // ---- input and output of the large matrices (page-locked staging for the upload) ----
    // Square input matrix as a Mat of residues, on the device if `device` (and possible), else on the host.
    inline Mat load_input(Engine& E, const vector<vector<long long>>& A, bool device) {
        const int n = (int)A.size();
        const u64 p = E.F.p;
        auto conv = [&](u32* dst) {
            pfor(0, n, 8, [&](int i) {
                const long long* src = A[(size_t)i].data();
                u32* d = dst + (size_t)i * n;
                for (int j = 0; j < n; ++j) {
                    long long v = src[j];
                    if (v < 0 || v >= (long long)p) { v %= (long long)p; if (v < 0) v += (long long)p; }
                    d[j] = (u32)v;
                }
                });
            };
        if (device && E.gpu && g_bl_gpu_ops_ok) {
            try {
                BlGpuCtx& g = bl_gpu_ctx();
                const size_t bytes = (size_t)n * n * 4;
                u32* pin = (u32*)bl_pinned(bytes);
                if (pin) {
                    conv(pin);
                    Mat m = Mat::device(n, n);
                    BL_CUDA_CHECK(cudaMemcpyAsync(m.d.ptr, pin, bytes, cudaMemcpyHostToDevice, g.s));
                    bl_sync(g);
                    return m;
                }
            }
            catch (const bl_cuda_error& e) { bl_gpu_fail("input upload", e); }
        }
        Mat m = Mat::host(n, n, false);
        conv(m.h.data());
        return m;
    }

    // The result of every method: S = M (n x n; on the device: one copy into R.S), lam the eigenvalues.
    // g_bl_out_secs: the time of this step.
    inline void emit_output(BlFlatOut& R, int n, const Mat& M, const std::vector<u32>& lam) {
        const auto t0 = std::chrono::steady_clock::now();
        if (M.r != n || M.c != n) throw std::logic_error("output: S is not n x n");
        R.n = n;
        R.lam = lam;
        R.lam.resize((size_t)n, 0u);
        R.S.reset(new unsigned[std::max<size_t>(M.size(), 1)]);
        bool done = false;
        if (!M.hv && M.dv) {
            try {
                BlGpuCtx& g = bl_gpu_ctx();
                BL_CUDA_CHECK(cudaMemcpyAsync(R.S.get(), M.d.ptr, M.size() * 4, cudaMemcpyDeviceToHost, g.s));
                bl_sync(g);
                done = true;
            }
            catch (const bl_cuda_error& e) { bl_gpu_fail("output download", e); }
        }
        if (!done) {
            const u32* src = M.hp();
            pfor(0, n, 8, [&](int i) { std::copy(src + (size_t)i * n, src + (size_t)(i + 1) * n, R.S.get() + (size_t)i * n); });
        }
        g_bl_out_secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    }
    // ------------------------------------------------------------------------------------------
    // Hessenberg-Krylov eigen-decomposition of a diagonalizable v x v matrix C, used unchanged by the baseline
    // (all eigenvalues) and by the Hessenberg-Krylov branch of the Spectral algorithm:
    //   H = Q^{-1} C Q (blocked Gauss reduction); unreduced blocks of H; characteristic polynomial of every block
    //   (blocked recurrence); eigenvalues block by block (filter gcd(f, x^filt_d - mu) if filt_d > 0, Cantor-
    //   Zassenhaus); eigenvectors of H for all eigenvalues at once (blocked back-substitution); Z = Q Y.
    // Columns of Z are grouped by eigenvalue, ascending. On the GPU (v >= g_bl_policy.hess) the matrices stay
    // on the device; only the subdiagonal of H, the polynomials and the eigenvalues cross to the host.
    // ------------------------------------------------------------------------------------------
    struct HkResult {
        std::vector<u32> roots;     // distinct eigenvalues, ascending
        std::vector<int> mult;      // multiplicity (= eigenspace dimension) of each
        std::vector<int> offs;      // eigenvalue i owns the columns offs[i] .. offs[i+1]-1 of Z
        Mat Z;                      // v x v
        bool gpu = false;           // the pipeline ran on the GPU
        double t_hess = 0, t_charpoly = 0, t_roots = 0, t_eigvec = 0, t_backtf = 0;
    };

    static const int BL_CP_GPU_MIN = 256;    // blocks of at least this size get their characteristic polynomial on the GPU

    // Eigenvalues -> columns: work order (by seed block, descending) for the back-substitution, and the output
    // order (by eigenvalue ascending, then seed descending). Fills R.roots/mult/offs; returns perm[work] = output column.
    inline std::vector<int> hk_columns(const std::vector<std::vector<u32>>& roots, std::vector<u32>& lam, std::vector<int>& seed, HkResult& R) {
        lam.clear(); seed.clear();
        for (int j = (int)roots.size() - 1; j >= 0; --j)
            for (u32 l : roots[(size_t)j]) { lam.push_back(l); seed.push_back(j); }
        const int nc = (int)lam.size();
        std::vector<int> ord((size_t)nc);
        std::iota(ord.begin(), ord.end(), 0);
        std::stable_sort(ord.begin(), ord.end(), [&](int a, int b) { return lam[(size_t)a] < lam[(size_t)b]; });
        std::vector<int> perm((size_t)nc);
        R.roots.clear(); R.mult.clear(); R.offs.assign(1, 0);
        for (int o = 0; o < nc; ++o) {
            perm[(size_t)ord[(size_t)o]] = o;
            const u32 l = lam[(size_t)ord[(size_t)o]];
            if (R.roots.empty() || R.roots.back() != l) { R.roots.push_back(l); R.mult.push_back(0); R.offs.push_back(R.offs.back()); }
            ++R.mult.back();
            ++R.offs.back();
        }
        return perm;
    }

    inline bool is_identity_perm(const std::vector<int>& p) {
        for (size_t i = 0; i < p.size(); ++i) if (p[i] != (int)i) return false;
        return true;
    }

    inline void hk_eigen_cpu(Engine& E, const Mat& C, u64 filt_d, u64 mu, HkResult& R) {
        typedef std::chrono::steady_clock clk;
        auto secs = [](clk::time_point a, clk::time_point b) { return std::chrono::duration<double>(b - a).count(); };
        const Field& F = E.F;
        const int v = C.r;
        const clk::time_point t0 = clk::now();
        std::vector<u32> H(C.hp(), C.hp() + C.size()), Q((size_t)v * v);
        hessenberg_cpu(F, v, H.data(), Q.data());
        const clk::time_point t1 = clk::now();
        std::vector<u32> sub((size_t)v, 0u);
        for (int i = 1; i < v; ++i) sub[(size_t)i] = H[(size_t)i * v + i - 1];
        std::vector<int> b0, b1;
        hess_blocks(v, sub.data(), b0, b1);
        std::vector<Poly> fs(b0.size());
        pfor(0, (int)b0.size(), 1, [&](int j) { fs[(size_t)j] = charpoly_block_cpu(F, H.data(), (size_t)v, b0[(size_t)j], b1[(size_t)j] - b0[(size_t)j]); });
        const clk::time_point t2 = clk::now();
        std::vector<std::vector<u32>> roots;
        block_eigenvalues(F, fs, filt_d, mu, roots);
        std::vector<u32> lam;
        std::vector<int> seed;
        const std::vector<int> perm = hk_columns(roots, lam, seed, R);
        const clk::time_point t3 = clk::now();
        std::vector<u32> X((size_t)v * v);
        hess_eigvecs_cpu(F, v, H.data(), b0, b1, lam, seed, X.data());
        if (!is_identity_perm(perm)) {
            std::vector<u32> Y((size_t)v * v);
            pfor(0, v, 16, [&](int i) { for (int c = 0; c < v; ++c) Y[(size_t)i * v + perm[(size_t)c]] = X[(size_t)i * v + c]; });
            X.swap(Y);
        }
        const clk::time_point t4 = clk::now();
        Mat Qm = Mat::from(v, v, std::move(Q)), Xm = Mat::from(v, v, std::move(X));
        E.mul(Qm, Xm, R.Z, 0);
        const clk::time_point t5 = clk::now();
        R.gpu = false;
        R.t_hess = secs(t0, t1); R.t_charpoly = secs(t1, t2); R.t_roots = secs(t2, t3); R.t_eigvec = secs(t3, t4); R.t_backtf = secs(t4, t5);
    }

    inline void hk_eigen_gpu(Engine& E, const Mat& C, u64 filt_d, u64 mu, HkResult& R) {
        typedef std::chrono::steady_clock clk;
        auto secs = [](clk::time_point a, clk::time_point b) { return std::chrono::duration<double>(b - a).count(); };
        const Field& F = E.F;
        BlGpuCtx& g = bl_gpu_ctx();
        const int v = C.r;
        const size_t vv = (size_t)v;
        const clk::time_point t0 = clk::now();
        Mat H = Mat::device(v, v), Q = Mat::device(v, v);
        BL_CUDA_CHECK(cudaMemcpyAsync(H.d.ptr, C.dp(), vv * vv * 4, cudaMemcpyDeviceToDevice, g.s));
        bl_hessenberg_dev(g, v, H.d.u(), Q.d.u(), F.p, F.magic);
        std::vector<u32> sub((size_t)v, 0u);                     // subdiagonal H[i][i-1]
        if (v > 1) BL_CUDA_CHECK(cudaMemcpy2DAsync(sub.data() + 1, 4, H.d.u() + vv, (vv + 1) * 4, 4, vv - 1, cudaMemcpyDeviceToHost, g.s));
        bl_sync(g);
        const clk::time_point t1 = clk::now();
        std::vector<int> b0, b1;
        hess_blocks(v, sub.data(), b0, b1);
        std::vector<Poly> fs(b0.size());
        std::vector<int> small;
        for (size_t j = 0; j < b0.size(); ++j) {
            const int m = b1[j] - b0[j];
            if (m < BL_CP_GPU_MIN) { small.push_back((int)j); continue; }
            std::vector<u32> hinv((size_t)m + 1, 0u);
            u64 s = 1;
            for (int k = 1; k < m; ++k) { const u32 h = sub[(size_t)(b0[j] + k)]; hinv[(size_t)k] = (u32)F.inv(h); s = F.mul(s, h); }
            bl_charpoly_dev(g, H.d.u(), vv, b0[j], m, hinv, (u32)s, fs[j], F.p, F.magic);
        }
        if (!small.empty()) {                                    // small blocks on the CPU (copied out one by one)
            std::vector<std::vector<u32>> hb(small.size());
            for (size_t a = 0; a < small.size(); ++a) {
                const int j = small[a], m = b1[(size_t)j] - b0[(size_t)j];
                hb[a].resize((size_t)m * m);
                BL_CUDA_CHECK(cudaMemcpy2DAsync(hb[a].data(), (size_t)m * 4, H.d.u() + (size_t)b0[(size_t)j] * vv + b0[(size_t)j], vv * 4,
                    (size_t)m * 4, (size_t)m, cudaMemcpyDeviceToHost, g.s));
            }
            bl_sync(g);
            pfor(0, (int)small.size(), 1, [&](int a) {
                const int j = small[(size_t)a], m = b1[(size_t)j] - b0[(size_t)j];
                fs[(size_t)j] = charpoly_block_cpu(F, hb[(size_t)a].data(), (size_t)m, 0, m);
                });
        }
        const clk::time_point t2 = clk::now();
        std::vector<std::vector<u32>> roots;
        block_eigenvalues(F, fs, filt_d, mu, roots);
        std::vector<u32> lam;
        std::vector<int> seed;
        const std::vector<int> perm = hk_columns(roots, lam, seed, R);
        const clk::time_point t3 = clk::now();
        std::vector<u32> hinvn((size_t)v, 0u);
        for (int i = 1; i < v; ++i) if (sub[(size_t)i]) hinvn[(size_t)i] = (u32)F.neg(F.inv(sub[(size_t)i]));
        Mat X = Mat::device(v, v);
        bl_eigvecs_dev(g, v, H.d.u(), hinvn, b0, b1, lam, seed, X.d.u(), F.p, F.magic);
        if (!is_identity_perm(perm)) {                           // to the output column order
            std::vector<int> inv((size_t)v);
            for (int c = 0; c < v; ++c) inv[(size_t)perm[(size_t)c]] = c;
            BlDevMem dci;
            bl_upload_idx(g, dci, inv);
            Mat Y = Mat::device(v, v);
            bl_gather_kernel << <bl_grid(vv * vv, 256), 256, 0, g.s >> > (X.d.u(), vv, nullptr, 0, dci.i(), 0, Y.d.u(), vv, v, v, 0, F.p);
            bl_sync(g);
            X = std::move(Y);
        }
        const clk::time_point t4 = clk::now();
        R.Z = Mat::device(v, v);
        bl_gemm_dev(g, v, v, v, Q.d.u(), vv, X.d.u(), vv, R.Z.d.u(), vv, 0, F.p, F.magic);
        bl_sync(g);
        const clk::time_point t5 = clk::now();
        R.gpu = true;
        R.t_hess = secs(t0, t1); R.t_charpoly = secs(t1, t2); R.t_roots = secs(t2, t3); R.t_eigvec = secs(t3, t4); R.t_backtf = secs(t4, t5);
    }

    inline void hk_eigen(Engine& E, const Mat& C, u64 filt_d, u64 mu, HkResult& R) {
        if (E.want_hk(C.r)) {
            try { hk_eigen_gpu(E, C, filt_d, mu, R); ++E.n_gpu; return; }
            catch (const bl_cuda_error& e) { bl_gpu_fail("Hessenberg-Krylov pipeline", e); }
        }
        ++E.n_cpu;
        hk_eigen_cpu(E, C, filt_d, mu, R);
    }

} // namespace BL

// =====================================================================================================
//  BASELINE  --  matrix_diagonalize_baseline(A, R, use_gpu, &times):  S^{-1} A S = diag(lam) by the standard
//  Hessenberg-Krylov pipeline (hk_eigen):
//    1. Hessenberg reduction   H = Q^{-1} A Q   (blocked)                          GPU from g_bl_policy.hess, else CPU
//    2. Characteristic polynomials of the unreduced blocks (blocked recurrence)   GPU (tensor cores) / CPU
//    3. Eigenvalues block by block (Cantor-Zassenhaus, SIMD polynomial arithmetic) CPU
//    4. Eigenvectors of H, all eigenvalues at once (blocked back-substitution)    GPU (tensor cores) / CPU
//    5. Back-transform   S = Q Y                                                    GPU (tensor cores) / CPU
//  use_gpu = false: everything on the CPU (all TBB threads, SIMD kernels). On a CUDA error the CPU is used.
// =====================================================================================================
struct BaselineTimes {
    double hess = 0, charpoly = 0, roots = 0, eigvec = 0, backtf = 0, total = 0;
    bool gpu_hess = false, gpu_backtf = false;   // false = that phase ran on the CPU
    int distinct = 0;                            // number of distinct eigenvalues
};

inline void matrix_diagonalize_baseline(const vector<vector<long long>>& A, BlFlatOut& Out, bool use_gpu, BaselineTimes* times = nullptr) {
    using namespace BL;
    typedef std::chrono::steady_clock clk;
    auto secs = [](clk::time_point a, clk::time_point b) { return std::chrono::duration<double>(b - a).count(); };

    BaselineTimes tloc;
    BaselineTimes& T = times ? *times : tloc;
    T = BaselineTimes();
    const int n = (int)A.size();
    Out.clear();
    if (n == 0) return;
    for (int i = 0; i < n; ++i)
        if ((int)A[(size_t)i].size() != n) throw std::invalid_argument("Baseline: matrix is not square");
    if (MOD < 2 || MOD >= (1LL << 31)) throw std::invalid_argument("Baseline: MOD must be a prime below 2^31");

    const Field F((u64)MOD);
    Engine E(F, use_gpu);
    const clk::time_point t0 = clk::now();
    const Mat M = load_input(E, A, E.want_hk(n));
    const clk::time_point t1 = clk::now();
    HkResult R;
    hk_eigen(E, M, 0, 0, R);
    const clk::time_point t2 = clk::now();

    std::vector<u32> lam((size_t)n, 0u);
    for (size_t i = 0; i + 1 < R.offs.size(); ++i)
        for (int s = R.offs[i]; s < R.offs[i + 1]; ++s) lam[(size_t)s] = R.roots[i];
    emit_output(Out, n, R.Z, lam);
    const clk::time_point t3 = clk::now();

    T.hess = secs(t0, t1) + R.t_hess;
    T.charpoly = R.t_charpoly;
    T.roots = R.t_roots;
    T.eigvec = R.t_eigvec;
    T.backtf = R.t_backtf + secs(t2, t3);
    T.total = secs(t0, t3);
    T.gpu_hess = R.gpu;
    T.gpu_backtf = R.gpu || E.want_gemm(n, n, n);
    T.distinct = (int)R.roots.size();
}


// =====================================================================================================
//  KELLER-GEHRIG BASELINE  --  matrix_diagonalize_kg(A, R, use_gpu, &times)
//  Krylov with matrix products (Keller-Gehrig 1985): K = [v, Av, ..., A^n v] by doubling, the columns so far
//  multiplied by A, A^2, A^4, ... (ceil(log2(n+1)) - 1 squarings); one row reduction of K gives the minimal
//  polynomial mu of v; its roots lambda_i; the eigenvectors X = K Q at once (column i of Q = coefficients of
//  mu(x) / (x - lambda_i)), in the original coordinates (no back-transformation).
//  Repeated eigenvalues (or v without a component in some eigenspace) leave a Krylov space smaller than F^n:
//  the recorded row reduction, replayed on A, gives the induced matrix A' on the quotient F^n / span K and
//  the coordinates needed to lift its eigenvectors; A' is solved the same way. When the Krylov space has
//  less than half the dimension (eigenvalues of high multiplicity), the eigenspaces come from a block of
//  random vectors and the spectral projectors mu(A) / ((A - lambda_i) mu'(lambda_i)) instead (kg_block_level; one
//  elimination per eigenvalue, on the CPU in parallel, or one after the other on the GPU for a wide block).
//  Every product runs through the same Engine (tensor-core GEMM, CPU fallback) as the other methods; on the GPU
//  the r x r coefficient matrices (Lagrange Q, Vandermonde Vd) are formed on the device, and the products over
//  the block of vectors are single products on a reshaped view of its Krylov matrix.
// =====================================================================================================
struct KgTimes {
    double krylov = 0, minpoly = 0, roots = 0, eigvec = 0, quotient = 0, total = 0;
    int levels = 0;             // Krylov solves (1: the Krylov space of one vector was everything)
    int block_levels = 0;       // projector levels: eigenspaces from spectral projectors applied to a block of vectors
                                // (eigenvalues of high multiplicity; block Keller-Gehrig: quotients with the eigenvalues
                                // known, see BL::kg_level)
    int block_misses = 0;       // projector blocks not used (not exact: mu(A) V != 0, or a block of fewer than 64
                                // vectors too large for the device memory): the level was done otherwise
    int wide = 0;               // projector levels whose block of at least BL_KG_WIDE vectors was eliminated on the GPU
    int chunked = 0;            // projector levels whose block was taken in chunks (it did not fit whole in the device
                                // memory)
    int squarings = 0;          // matrix squarings of the doublings
    int distinct = 0;           // distinct eigenvalues
    bool gpu = false;           // the top-level solve ran on the GPU
    int block = 0;              // block Keller-Gehrig: block size s of the top level (0: classic, one vector)
    int redraws = 0;            // block Keller-Gehrig: random blocks that were not generic and were drawn again
    int all_points = 0;         // block Keller-Gehrig: levels with det P at every point of F_p (r >= p, or
                                // p <= g_bkg_all_points r when the p matrices P(x) and the powers of the points,
                                // p (s^2 + D + 1) words, take at most 4 n^2)
    int fallbacks = 0;          // block Keller-Gehrig: levels done by the classic method (block size 1, or BL_BKG_TRIES
                                // non-generic blocks in a row)
};
typedef KgTimes BkgTimes;       // block Keller-Gehrig: same phases, "minpoly" = characteristic polynomial of the block form

// out (rows x cols): out[a][j] = splitmix64(s0 + a ld + j0 + j) mod p (BL::kg_random_cols: columns j0.. of a block
// with ld columns, as BL::kg_mix64 on the CPU)
__global__ void bl_kg_random_kernel(unsigned* out, int rows, int cols, size_t ld, int j0, unsigned long long s0,
    unsigned long long p) {
    const size_t total = (size_t)rows * cols;
    for (size_t o = (size_t)blockIdx.x * blockDim.x + threadIdx.x; o < total; o += (size_t)gridDim.x * blockDim.x) {
        const size_t a = o / (size_t)cols, j = o % (size_t)cols;
        unsigned long long z = s0 + a * ld + (size_t)j0 + j + 0x9E3779B97F4A7C15ULL;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        out[o] = (unsigned)((z ^ (z >> 31)) % p);
    }
}

// flag[0] = 1 if one of the count words of M is not zero
__global__ void bl_nonzero_kernel(const unsigned* M, size_t count, int* flag) {
    for (size_t o = (size_t)blockIdx.x * blockDim.x + threadIdx.x; o < count; o += (size_t)gridDim.x * blockDim.x)
        if (M[o]) { flag[0] = 1; return; }
}

// Q (r x r) on the device as BL::kg_lagrange: column i = coefficients of mu(x) / (x - lam_i), times dinv_i if
// dinv; one thread per column (the recurrence runs down the rows, writes coalesced across columns).
__global__ void bl_kg_lagrange_kernel(const unsigned* mu, const unsigned* lam, const unsigned* dinv, int r, unsigned* Q,
    unsigned long long p, unsigned long long magic) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= r) return;
    const unsigned long long l = lam[i], d = dinv ? dinv[i] : 1ULL;
    unsigned long long b = 1;
    for (int t = r; t >= 1; --t) {                            // b_(t-1) = a_t + lam b_t, b_(r-1) = 1
        if (t < r) { b = bl_red64(mu[t] + bl_red64(l * b, p, magic), p, magic); }
        Q[(size_t)(t - 1) * r + i] = (unsigned)(dinv ? bl_red64(b * d, p, magic) : b);
    }
}

// V (rows x cols) on the device: V[i][t] = dinv_i lam_i^t (dinv null: 1); as BL::kg_vander for rows = cols. One warp
// per row (rows beyond the grid by a stride loop), lane l starts at t = l and steps by lam_i^32.
__global__ void bl_kg_vander_kernel(const unsigned* lam, const unsigned* dinv, int rows, int cols, unsigned* V,
    unsigned long long p, unsigned long long magic) {
    const int lane = (int)(threadIdx.x & 31u);
    const long long warps = (long long)gridDim.x * (blockDim.x >> 5);
    for (long long i = (long long)(((unsigned long long)blockIdx.x * blockDim.x + threadIdx.x) >> 5); i < rows; i += warps) {
        const unsigned long long l = lam[i];
        unsigned long long x = dinv ? dinv[i] : 1ULL, st = 1;    // x = dinv lam^lane, st = lam^32
        for (int u = 0; u < 32; ++u) { if (u < lane) x = bl_red64(x * l, p, magic); st = bl_red64(st * l, p, magic); }
        for (int t = lane; t < cols; t += 32) { V[(size_t)i * cols + t] = (unsigned)x; x = bl_red64(x * st, p, magic); }
    }
}

// ---- Block Keller-Gehrig kernels (see the section comment before BL::bkg_level) ----
#define BL_BKG_SMAX 64                                         // largest block size (an s x s matrix in shared memory per thread block;
                                                               // 128 would make each of the s^3 eliminations 8x larger)

// Batched elimination of count s x s matrices (matrix b at M + b s^2, row-major), one thread block per matrix.
// mode 0: det[b] (forward elimination with row swaps). mode 1: reduced row echelon form, then a basis of the null
// space written over the matrix (row v = null vector v: 1 at its free column, minus the RREF column at the pivots),
// nul[b] = its dimension.
__global__ void __launch_bounds__(256) bl_bkg_elim_kernel(unsigned* M, int s, int count, int mode, unsigned* det, int* nul,
    unsigned long long p, unsigned long long magic) {
    BL_DYN_SMEM(unsigned, am);                               // s x (s + 1)
    __shared__ unsigned s_f[BL_BKG_SMAX];
    __shared__ int s_pc[BL_BKG_SMAX], s_row[BL_BKG_SMAX], s_free[BL_BKG_SMAX];
    __shared__ int s_piv, s_rank, s_odd;
    __shared__ unsigned s_inv;
    __shared__ unsigned long long s_det;
    const int b = blockIdx.x, tid = threadIdx.x, NT = blockDim.x;
    if (b >= count) return;
    unsigned* m = M + (size_t)b * s * s;
    for (int e = tid; e < s * s; e += NT) am[(e / s) * (s + 1) + (e % s)] = m[e];
    if (tid == 0) { s_rank = 0; s_odd = 0; s_det = 1; }
    __syncthreads();
    for (int c = 0; c < s; ++c) {
        const int rk = s_rank;
        if (tid < 32) {                                        // pivot: first nonzero at or below row rk
            int found = -1;
            for (int r0 = rk; r0 < s; r0 += 32) {
                const int r = r0 + tid;
                const unsigned bal = __ballot_sync(0xffffffffu, r < s && am[(r) * (s + 1) + (c)] != 0u);
                if (bal) { found = r0 + __ffs(bal) - 1; break; }
            }
            if (tid == 0) s_piv = found;
        }
        __syncthreads();
        const int pr = s_piv;
        if (pr >= 0) {
            if (pr != rk)
                for (int j = c + tid; j < s; j += NT) { const unsigned t = am[(pr) * (s + 1) + (j)]; am[(pr) * (s + 1) + (j)] = am[(rk) * (s + 1) + (j)]; am[(rk) * (s + 1) + (j)] = t; }
            __syncthreads();
            if (tid == 0) {
                const unsigned v = am[(rk) * (s + 1) + (c)];
                s_det = bl_red64(s_det * v, p, magic);
                if (pr != rk) s_odd ^= 1;
                s_inv = bl_inv_mod(v, (unsigned)p);
                s_pc[rk] = c;
            }
            __syncthreads();
            const unsigned long long inv = s_inv;
            if (mode == 0) {
                for (int r = rk + 1 + tid; r < s; r += NT) s_f[r] = (unsigned)bl_red64((unsigned long long)am[(r) * (s + 1) + (c)] * inv, p, magic);
                __syncthreads();
                const int w = s - c - 1, h = s - rk - 1;
                for (int e = tid; e < w * h; e += NT) {
                    const int r = rk + 1 + e / w, j = c + 1 + e % w;
                    const unsigned f = s_f[r];
                    if (f) am[(r) * (s + 1) + (j)] = bl_dmulsub(am[(r) * (s + 1) + (j)], f, am[(rk) * (s + 1) + (j)], p, magic);
                }
            }
            else {
                for (int j = c + tid; j < s; j += NT) am[(rk) * (s + 1) + (j)] = (unsigned)bl_red64((unsigned long long)am[(rk) * (s + 1) + (j)] * inv, p, magic);
                __syncthreads();
                for (int r = tid; r < s; r += NT) s_f[r] = r == rk ? 0u : am[(r) * (s + 1) + (c)];
                __syncthreads();
                const int w = s - c;
                for (int e = tid; e < s * w; e += NT) {
                    const int r = e / w, j = c + e % w;
                    const unsigned f = s_f[r];
                    if (f) am[(r) * (s + 1) + (j)] = bl_dmulsub(am[(r) * (s + 1) + (j)], f, am[(rk) * (s + 1) + (j)], p, magic);
                }
            }
            if (tid == 0) s_rank = rk + 1;
        }
        __syncthreads();
    }
    const int R = s_rank;
    if (mode == 0) {
        if (tid == 0) det[b] = R < s ? 0u : (s_odd ? (unsigned)(p - s_det) : (unsigned)s_det);
        return;
    }
    for (int j = tid; j < s; j += NT) s_row[j] = -1;
    __syncthreads();
    for (int t = tid; t < R; t += NT) s_row[s_pc[t]] = t;
    __syncthreads();
    if (tid == 0) {
        int q = 0;
        for (int j = 0; j < s; ++j) if (s_row[j] < 0) s_free[q++] = j;
        nul[b] = q;
    }
    __syncthreads();
    for (int e = tid; e < (s - R) * s; e += NT) {
        const int q = e / s, j = e % s, f = s_free[q];
        unsigned v = 0u;
        if (j == f) v = 1u;
        else if (s_row[j] >= 0) { const unsigned x = am[s_row[j] * (s + 1) + f]; v = x ? (unsigned)(p - x) : 0u; }
        m[(size_t)q * s + j] = v;
    }
}

// U (s x ncol): column off[i] + v = null vector v of matrix i of Nb (v < nul[i]); lamc[off[i] + v] = lam[i].
__global__ void bl_bkg_nullgather_kernel(const unsigned* Nb, int s, int count, const int* nul, const int* off, const unsigned* lam,
    unsigned* U, int ncol, unsigned* lamc) {
    const size_t o = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (o >= (size_t)count * s * s) return;
    const int i = (int)(o / ((size_t)s * s)), v = (int)(o / s % s), j = (int)(o % s);
    if (v >= nul[i]) return;
    const int col = off[i] + v;
    U[(size_t)j * ncol + col] = Nb[o];
    if (j == 0) lamc[col] = lam[i];
}

// In place, for each column q (eigenvalue lamc[q]): row t s + i (t = 0..D) holds p_t[i], the coefficients of
// P(x) u_q; rows t < D become those of P(x) u_q / (x - lamc[q]):  b_(D-1) = p_D,  b_(t-1) = p_t + lam b_t.
__global__ void bl_bkg_wrec_kernel(unsigned* Pb, int D, int s, int ncol, const unsigned* lamc, unsigned long long p, unsigned long long magic) {
    const size_t o = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (o >= (size_t)s * ncol) return;
    const int i = (int)(o / ncol), q = (int)(o % ncol);
    const unsigned long long l = lamc[q];
    unsigned long long b = 0;
    unsigned nxt = Pb[((size_t)D * s + i) * ncol + q];
    for (int t = D; t >= 1; --t) {
        const unsigned cur = nxt;
        unsigned* e = Pb + ((size_t)(t - 1) * s + i) * ncol + q;
        nxt = *e;
        b = bl_dadd(cur, (unsigned)bl_red64(l * b, p, magic), p);
        *e = (unsigned)b;
    }
}

namespace BL {

    struct KgCtx {
        Engine& E;
        const Field& F;
        KgTimes& T;
        u64 seed = 0;               // nonzero: random vectors from a deterministic stream (KG inside the Spectral algorithm,
        u64 ctr = 0;                // so that its CPU and GPU runs give the same result); 0: get_rand
        bool block = false;         // block Keller-Gehrig levels (bkg_level; the classic level only after BL_BKG_TRIES
                                    // non-generic random blocks)
    };

    inline u64 kg_mix64(u64 z) {                                 // splitmix64 finalizer
        z += 0x9E3779B97F4A7C15ULL;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    }

    typedef std::chrono::steady_clock kg_clk;
    inline double kg_since(kg_clk::time_point a) { return std::chrono::duration<double>(kg_clk::now() - a).count(); }

    inline u32* kg_buf(Mat& M, bool dev) { return dev ? M.dw() : M.hw(); }
    inline const u32* kg_cbuf(const Mat& M, bool dev) { return dev ? M.dp() : M.hp(); }
    inline Mat kg_new(int r, int c, bool dev) { return dev ? Mat::device(r, c) : Mat::host(r, c, false); }

    // C (m x n, ldc) (mode) A (m x k, lda) B (k x n, ldb), on the GPU (dev) or the CPU.
    inline void kg_gemm(KgCtx& C, bool dev, int m, int k, int n, const u32* A, size_t lda, const u32* B, size_t ldb,
        u32* Cp, size_t ldc, int mode) {
        if (m <= 0 || n <= 0) return;
        if (dev) {
            BlGpuCtx& g = bl_gpu_ctx();
            bl_gemm_dev(g, m, k, n, A, lda, B, ldb, Cp, ldc, mode, C.F.p, C.F.magic);
            bl_sync(g);
        }
        else gemm(C.F.M, m, k, n, A, lda, B, ldb, Cp, ldc, mode);
    }

    // The start s0 of a counter-based random stream (values kg_mix64(s0 + i) mod p): from the deterministic stream
    // when seeded, else from get_rand.
    inline u64 kg_stream(KgCtx& C) {
        if (C.seed) return kg_mix64(C.seed ^ (++C.ctr * 0xD1B54A32D192ED03ULL));
        return ((u64)get_rand(1LL << 32) << 32) | (u64)get_rand(1LL << 32);
    }

    inline Mat kg_random(KgCtx& C, int r, int c) {
        std::vector<u32> v((size_t)r * c);
        if (C.seed) {
            const u64 s = kg_stream(C);
            for (size_t i = 0; i < v.size(); ++i) v[i] = (u32)(kg_mix64(s + i) % C.F.p);
        }
        else for (auto& x : v) x = (u32)get_rand((long long)C.F.p);
        return Mat::from(r, c, std::move(v));
    }

    // Columns j0 .. j0+c-1 (n x c) of the n x s random block with entries kg_mix64(s0 + a s + j) mod p: any chunk of
    // columns is that part of the whole block, on the CPU and on the GPU alike (drawn in parallel; seeded, the whole
    // block is kg_random's for the same stream).
    inline Mat kg_random_cols(bool dev, const Field& F, u64 s0, int n, int s, int j0, int c) {
        if (dev) {
            Mat V = Mat::device(n, c);
            BlGpuCtx& g = bl_gpu_ctx();
            bl_kg_random_kernel << <bl_grid((size_t)n * c, 256), 256, 0, g.s >> > (V.d.u(), n, c, (size_t)s, j0, s0, F.p);
            BL_CUDA_CHECK(cudaGetLastError());
            bl_sync(g);
            return V;
        }
        std::vector<u32> v((size_t)n * c);
        pfor(0, n, 64, [&](int a) {
            const u64 b = s0 + (u64)a * (u64)s + (u64)j0;
            u32* va = v.data() + (size_t)a * c;
            for (int j = 0; j < c; ++j) va[j] = (u32)(kg_mix64(b + (u64)j) % F.p);
            });
        return Mat::from(n, c, std::move(v));
    }

    // true if the matrix R has a nonzero entry (on the GPU, R is not downloaded)
    inline bool kg_nonzero(bool dev, const Mat& R) {
        if (R.empty()) return false;
        if (dev) {
            BlGpuCtx& g = bl_gpu_ctx();
            BlDevMem df;
            df.alloc(sizeof(int));
            BL_CUDA_CHECK(cudaMemsetAsync(df.ptr, 0, sizeof(int), g.s));
            bl_nonzero_kernel << <bl_grid(R.size(), 256), 256, 0, g.s >> > (R.dp(), R.size(), df.i());
            BL_CUDA_CHECK(cudaGetLastError());
            int hf = 0;
            BL_CUDA_CHECK(cudaMemcpyAsync(&hf, df.ptr, sizeof(int), cudaMemcpyDeviceToHost, g.s));
            bl_sync(g);
            return hf != 0;
        }
        const u32* rp = R.hp();
        std::atomic<bool> nz{ false };
        pfor(0, R.r, 256, [&](int a) {
            if (nz.load(std::memory_order_relaxed)) return;
            const u32* ra = rp + (size_t)a * R.c;
            for (int j = 0; j < R.c; ++j)
                if (ra[j]) { nz.store(true, std::memory_order_relaxed); return; }
            });
        return nz.load();
    }

    static const int BL_KG_WIDE = 512;                           // a block of at least this many vectors: thin Krylov
                                                                 // products (kg_krylov), eliminations on the GPU one
                                                                 // eigenvalue after the other (kg_block_eigvecs)
    static int g_kg_test_wide = 0;                               // self-test only: if > 0, the block width from which
                                                                 // those eliminations run on the GPU (to test the path
                                                                 // on smaller matrices)
    static int g_kg_test_chunk = 0;                              // self-test only: if > 0, blocks of projector levels on
                                                                 // the GPU are taken in chunks of this many vectors (as
                                                                 // when a block does not fit whole in the device memory)

    // [V, A V, ..., A^(L-1) V] (n x L s, block t = A^t V) by doubling: columns [w, 2w) = A^(w/s) * columns [0, w).
    // The doubling's products do the same work as the L - 1 thin products A (A^t V) and its ceil(log2 L) - 1
    // squarings come on top; they pay off by making the products wide. For L <= 4 (at most one squaring) or a wide
    // block (s >= BL_KG_WIDE: each thin product is wide already) the thin products are taken instead.
    inline Mat kg_krylov(KgCtx& C, bool dev, const Mat& A, const Mat& V, int L) {
        const int n = A.r, s = V.c, cols = L * s;
        Mat K = kg_new(n, cols, dev);
        u32* k = kg_buf(K, dev);
        const u32* v = kg_cbuf(V, dev);
        if (dev) {
            BlGpuCtx& g = bl_gpu_ctx();
            bl_dev_copy2d(g, k, (size_t)cols, v, (size_t)s, n, s);
            bl_sync(g);
        }
        else
            for (int i = 0; i < n; ++i) std::copy(v + (size_t)i * s, v + (size_t)i * s + s, k + (size_t)i * cols);
        const bool thin = L <= 4 || s >= BL_KG_WIDE;
        Mat P;                                                   // A^(w/s), squared after each doubling
        for (int w = s; w < cols;) {
            const int c = thin ? s : std::min(w, cols - w);
            kg_gemm(C, dev, n, n, c, kg_cbuf(P.empty() ? A : P, dev), (size_t)n, thin ? k + (w - s) : k, (size_t)cols, k + w,
                (size_t)cols, 0);
            w += c;
            if (!thin && w < cols) {
                Mat Q2;
                C.E.mul(P.empty() ? A : P, P.empty() ? A : P, Q2, 0);
                P = std::move(Q2);
                ++C.T.squarings;
            }
        }
        return K;
    }

    // Row reduction of a basis matrix B (n x b, columns independent up to the first dependent one), with pivots
    // only in its own columns: rank r, pivot row of column t (t < r), the other rows (quotient coordinates), and
    // the reduced column `ccol` (coordinates of that column in columns 0..r-1; -1: none, -2: column r).
    // With quotient: also the transformation T applied to A[:, crow]: A' = (T A)[crow, crow] (the matrix induced
    // on F^n / span B in the coordinates crow) and H = (T A)[prow, crow] (coordinates in the basis).
    struct KgReduced {
        int r = 0;
        std::vector<int> prow, crow;
        std::vector<u32> coord;
        Mat Aq, H;
    };

    inline void kg_reduce_cpu(KgCtx& C, const Mat& B, int ccol, const Mat& A, bool quotient, KgReduced& out) {
        const Field& F = C.F;
        const int n = B.r, b = B.c, w = b + (quotient ? n : 0);
        std::vector<u32> M((size_t)n * w);
        const u32* bp = B.hp();
        const u32* ap = quotient ? A.hp() : nullptr;
        pfor(0, n, 64, [&](int i) {
            std::copy(bp + (size_t)i * b, bp + (size_t)i * b + b, M.begin() + (std::ptrdiff_t)((size_t)i * w));
            if (quotient) std::copy(ap + (size_t)i * n, ap + (size_t)i * n + n, M.begin() + (std::ptrdiff_t)((size_t)i * w + b));
            });
        std::vector<char> ispiv((size_t)n, 0);
        std::vector<u32> prowv((size_t)w);
        out.prow.clear();
        for (int c = 0; c < b; ++c) {                            // Gauss-Jordan, rows stay in place
            int piv = -1;
            for (int r = 0; r < n; ++r)
                if (!ispiv[(size_t)r] && M[(size_t)r * w + c]) { piv = r; break; }
            if (piv < 0) continue;
            if (c != (int)out.prow.size()) throw std::logic_error("KG: basis columns are not independent up to the rank");
            u32* Mp = M.data() + (size_t)piv * w;
            axpy(F.M, Mp + c, nullptr, Mp + c, (u32)F.inv(Mp[c]), w - c);
            std::copy(Mp + c, Mp + w, prowv.begin() + c);
            pfor(0, n, std::max(1, 32768 / std::max(1, w - c)), [&](int r) {
                if (r == piv) return;
                u32* Mr = M.data() + (size_t)r * w;
                const u32 mr = Mr[c];
                if (!mr) return;
                axpy(F.M, Mr + c + 1, Mr + c + 1, prowv.data() + c + 1, (u32)(F.p - mr), w - c - 1);
                Mr[c] = 0u;
                });
            ispiv[(size_t)piv] = 1;
            out.prow.push_back(piv);
        }
        out.r = (int)out.prow.size();
        if (ccol == -2) ccol = out.r < b ? out.r : -1;
        out.coord.clear();
        if (ccol >= 0)
            for (int t = 0; t < out.r; ++t) out.coord.push_back(M[(size_t)out.prow[(size_t)t] * w + ccol]);
        out.crow.clear();
        for (int i = 0; i < n; ++i) if (!ispiv[(size_t)i]) out.crow.push_back(i);
        const int q = (int)out.crow.size();
        if (quotient && q > 0) {
            out.Aq = Mat::host(q, q, false);
            out.H = Mat::host(out.r, q, false);
            pfor(0, q, 16, [&](int a) {
                for (int c2 = 0; c2 < q; ++c2) out.Aq.h[(size_t)a * q + c2] = M[(size_t)out.crow[(size_t)a] * w + b + out.crow[(size_t)c2]];
                });
            pfor(0, out.r, 16, [&](int t) {
                for (int c2 = 0; c2 < q; ++c2) out.H.h[(size_t)t * q + c2] = M[(size_t)out.prow[(size_t)t] * w + b + out.crow[(size_t)c2]];
                });
        }
    }

    // Quotient data of a recorded device reduction: the record replayed on A[:, crow].
    inline void kg_quotient_dev(KgCtx& C, const Mat& A, const BlRrefRec& rec, KgReduced& out) {
        const int n = A.r, q = (int)out.crow.size();
        if (q == 0) return;
        BlGpuCtx& g = bl_gpu_ctx();
        Mat X = C.E.gather(A, Idx::range(0, n), Idx::list(out.crow));
        bl_rref_replay_dev(g, rec, n, X.dw(), q, (size_t)q, C.F.p, C.F.magic);
        bl_sync(g);
        out.Aq = C.E.gather(X, Idx::list(out.crow), Idx::range(0, q));
        out.H = C.E.gather(X, Idx::list(out.prow), Idx::range(0, q));
    }

    // Device version: the reduction of B (consumed) is recorded; the quotient part is the record replayed on A[:, crow].
    inline void kg_reduce_dev(KgCtx& C, Mat& B, int ccol, const Mat& A, bool quotient, KgReduced& out, BlRrefRec& rec) {
        const Field& F = C.F;
        BlGpuCtx& g = bl_gpu_ctx();
        const int n = B.r, b = B.c;
        std::vector<int> pc;
        rec = BlRrefRec();
        out.r = bl_rref_dev(g, n, b, B.dw(), pc, F.p, F.magic, &rec, &out.prow);
        for (int t = 0; t < out.r; ++t)
            if (pc[(size_t)t] != t) throw std::logic_error("KG: basis columns are not independent up to the rank");
        if (ccol == -2) ccol = out.r < b ? out.r : -1;
        out.coord.assign(ccol >= 0 ? (size_t)out.r : 0, 0u);
        if (ccol >= 0 && out.r > 0) {
            BL_CUDA_CHECK(cudaMemcpy2DAsync(out.coord.data(), 4, B.d.u() + ccol, (size_t)b * 4, 4, (size_t)out.r, cudaMemcpyDeviceToHost, g.s));
            bl_sync(g);
        }
        out.crow = complement(n, out.prow);
        if (quotient) kg_quotient_dev(C, A, rec, out);
    }

    // mu = x^r + sum_{t<r} a_t x^t (mu[r] = 1). Q (r x r): column i = coefficients of mu(x) / (x - lam_i),
    // optionally divided by mu'(lam_i) (then Q gives the spectral projectors' coefficients).
    inline std::vector<u32> kg_lagrange(const Field& F, const std::vector<u32>& mu, const std::vector<u32>& lam, const std::vector<u32>* dinv) {
        const int r = (int)lam.size();
        std::vector<u32> Q((size_t)r * r);
        pfor(0, (r + 63) / 64, 1, [&](int blk) {                 // 64 columns at a time, rows written contiguously
            const int i0 = blk * 64, i1 = std::min(r, i0 + 64);
            u64 b[64];
            for (int i = i0; i < i1; ++i) b[i - i0] = 1;
            for (int t = r; t >= 1; --t) {                       // b_(t-1) = a_t + lam b_t, b_(r-1) = 1
                u32* row = Q.data() + (size_t)(t - 1) * r;
                for (int i = i0; i < i1; ++i) {
                    if (t < r) b[i - i0] = F.add(mu[(size_t)t], F.mul(lam[(size_t)i], b[i - i0]));
                    row[i] = (u32)(dinv ? F.mul(b[i - i0], (*dinv)[(size_t)i]) : b[i - i0]);
                }
            }
            });
        return Q;
    }

    // 1 / mu'(lam_i) for the distinct roots lam of mu.
    inline std::vector<u32> kg_dinv(const Field& F, const std::vector<u32>& mu, const std::vector<u32>& lam) {
        const int r = (int)lam.size();
        std::vector<u32> d((size_t)r);
        pfor(0, r, 64, [&](int i) {
            u64 v = 0;
            for (int t = r; t >= 1; --t) v = F.add(F.mul(v, lam[(size_t)i]), F.mul((u64)t % F.p, mu[(size_t)t]));
            if (!v) throw std::runtime_error("KG: repeated root of the minimal polynomial (A not diagonalizable over F_p?)");
            d[(size_t)i] = (u32)F.inv(v);
            });
        return d;
    }

    // Vd (r x r) = diag(1/mu'(lam_i)) [lam_i^t]: Krylov coordinates -> eigenvector coordinates (inverse of Q).
    inline std::vector<u32> kg_vander(const Field& F, const std::vector<u32>& lam, const std::vector<u32>& dinv) {
        const int r = (int)lam.size();
        std::vector<u32> V((size_t)r * r);
        pfor(0, r, 16, [&](int i) {
            u64 x = dinv[(size_t)i];
            u32* row = V.data() + (size_t)i * r;
            for (int t = 0; t < r; ++t) { row[t] = (u32)x; x = F.mul(x, lam[(size_t)i]); }
            });
        return V;
    }

    // kg_lagrange / kg_vander as a matrix, formed on the GPU if dev (no r x r host array and upload), else on the CPU.
    inline Mat kg_lagrange_mat(KgCtx& C, bool dev, const std::vector<u32>& mu, const std::vector<u32>& lam, const std::vector<u32>* dinv) {
        const int r = (int)lam.size();
        if (!dev) return Mat::from(r, r, kg_lagrange(C.F, mu, lam, dinv));
        BlGpuCtx& g = bl_gpu_ctx();
        BlDevMem dmu, dl, dd;
        dmu.alloc(mu.size() * 4);
        dl.alloc((size_t)r * 4);
        BL_CUDA_CHECK(cudaMemcpyAsync(dmu.ptr, mu.data(), mu.size() * 4, cudaMemcpyHostToDevice, g.s));
        BL_CUDA_CHECK(cudaMemcpyAsync(dl.ptr, lam.data(), (size_t)r * 4, cudaMemcpyHostToDevice, g.s));
        if (dinv) {
            dd.alloc((size_t)r * 4);
            BL_CUDA_CHECK(cudaMemcpyAsync(dd.ptr, dinv->data(), (size_t)r * 4, cudaMemcpyHostToDevice, g.s));
        }
        Mat Q = Mat::device(r, r);
        bl_kg_lagrange_kernel << <(r + 255) / 256, 256, 0, g.s >> > (dmu.u(), dl.u(), dinv ? dd.u() : nullptr, r, Q.dw(), C.F.p, C.F.magic);
        BL_CUDA_CHECK(cudaGetLastError());
        bl_sync(g);
        return Q;
    }

    inline Mat kg_vander_mat(KgCtx& C, bool dev, const std::vector<u32>& lam, const std::vector<u32>& dinv) {
        const int r = (int)lam.size();
        if (!dev) return Mat::from(r, r, kg_vander(C.F, lam, dinv));
        BlGpuCtx& g = bl_gpu_ctx();
        BlDevMem dl, dd;
        dl.alloc((size_t)r * 4);
        dd.alloc((size_t)r * 4);
        BL_CUDA_CHECK(cudaMemcpyAsync(dl.ptr, lam.data(), (size_t)r * 4, cudaMemcpyHostToDevice, g.s));
        BL_CUDA_CHECK(cudaMemcpyAsync(dd.ptr, dinv.data(), (size_t)r * 4, cudaMemcpyHostToDevice, g.s));
        Mat V = Mat::device(r, r);
        bl_kg_vander_kernel << <bl_grid((size_t)r * 32, 256), 256, 0, g.s >> > (dl.u(), dd.u(), r, r, V.dw(), C.F.p, C.F.magic);
        BL_CUDA_CHECK(cudaGetLastError());
        bl_sync(g);
        return V;
    }

    inline Mat kg_concat(bool dev, const Mat& L, const Mat& R) {         // [L | R]
        const int n = L.r, a = L.c, b = R.c;
        Mat S = kg_new(n, a + b, dev);
        if (dev) {
            BlGpuCtx& g = bl_gpu_ctx();
            u32* s = S.dw();
            bl_dev_copy2d(g, s, (size_t)(a + b), L.dp(), (size_t)a, n, a);
            bl_dev_copy2d(g, s + a, (size_t)(a + b), R.dp(), (size_t)b, n, b);
            bl_sync(g);
        }
        else {
            const u32* l = L.hp();
            const u32* r = R.hp();
            u32* s = S.hw();
            pfor(0, n, 64, [&](int i) {
                std::copy(l + (size_t)i * a, l + (size_t)i * a + a, s + (size_t)i * (a + b));
                std::copy(r + (size_t)i * b, r + (size_t)i * b + b, s + (size_t)i * (a + b) + a);
                });
        }
        return S;
    }

    // Eigenvectors of A for the quotient's eigenpairs (Sq, lq): x = E_crow s' + Bas b' with Bas (n x r) eigenvectors
    // for lb, b'_i = -beta_i / (lb_i - lq_j), beta = eigen-coordinates of (A - lq_j) E_crow s' = [Vd] H s'.
    inline Mat kg_lift(KgCtx& C, bool dev, const Mat& Bas, const std::vector<u32>& lb, const KgReduced& red, const Mat* Vd,
        const Mat& Sq, const std::vector<u32>& lq) {
        const Field& F = C.F;
        const int n = Bas.r, r = Bas.c, q = Sq.r;
        Mat beta = kg_new(r, q, dev);
        kg_gemm(C, dev, r, q, q, kg_cbuf(red.H, dev), (size_t)q, kg_cbuf(Sq, dev), (size_t)q, kg_buf(beta, dev), (size_t)q, 0);
        if (Vd) {
            Mat b2 = kg_new(r, q, dev);
            kg_gemm(C, dev, r, r, q, kg_cbuf(*Vd, dev), (size_t)r, kg_cbuf(beta, dev), (size_t)q, kg_buf(b2, dev), (size_t)q, 0);
            beta = std::move(b2);
        }
        std::vector<u32> bh(beta.hp(), beta.hp() + (size_t)r * q);
        pfor(0, r, 8, [&](int i) {                               // one inversion per row (batch inversion)
            u32* row = bh.data() + (size_t)i * q;
            std::vector<u64> den((size_t)q), pre((size_t)q + 1);
            pre[0] = 1;
            for (int j = 0; j < q; ++j) {
                den[(size_t)j] = lb[(size_t)i] == lq[(size_t)j] ? 1 : F.sub(lb[(size_t)i], lq[(size_t)j]);
                pre[(size_t)j + 1] = F.mul(pre[(size_t)j], den[(size_t)j]);
            }
            u64 inv = F.inv(pre[(size_t)q]);
            for (int j = q - 1; j >= 0; --j) {
                const u64 dj = F.mul(inv, pre[(size_t)j]);       // 1 / den[j]
                inv = F.mul(inv, den[(size_t)j]);
                if (lb[(size_t)i] == lq[(size_t)j]) {
                    if (row[j]) throw std::runtime_error("KG: inconsistent lift (A not diagonalizable over F_p?)");
                    continue;
                }
                row[j] = (u32)F.neg(F.mul(row[j], dj));
            }
            });
        const Mat bp = Mat::from(r, q, std::move(bh));
        Mat Xe = C.E.zeros(n, q, dev);
        C.E.scatter_rows(Xe, red.crow, Sq, false);
        kg_gemm(C, dev, n, r, q, kg_cbuf(Bas, dev), (size_t)r, kg_cbuf(bp, dev), (size_t)q, kg_buf(Xe, dev), (size_t)q, 1);
        return Xe;
    }

    // known: the distinct eigenvalues of A are almost always among these (checked), see kg_level.
    inline void kg_solve(KgCtx& C, const Mat& A, Mat& S, std::vector<u32>& lam, const std::vector<u32>* known = nullptr);

    // Solve the quotient left by the eigenvector basis Bas (eigenvalues lb) and append its lifted eigenvectors
    // (known: see kg_solve).
    inline void kg_deflate(KgCtx& C, bool dev, const Mat& Bas, const std::vector<u32>& lb, const KgReduced& red, const Mat* Vd,
        Mat& S, std::vector<u32>& lam, const std::vector<u32>* known = nullptr) {
        kg_clk::time_point t0 = kg_clk::now();
        Mat Sq;
        std::vector<u32> lq;
        kg_solve(C, red.Aq, Sq, lq, known);
        t0 = kg_clk::now();
        const Mat Xe = kg_lift(C, dev, Bas, lb, red, Vd, Sq, lq);
        S = kg_concat(dev, Bas, Xe);
        lam = lb;
        lam.insert(lam.end(), lq.begin(), lq.end());
        C.T.quotient += kg_since(t0);
    }

    // Eigenspaces from a block of s random vectors: E_i v_j = sum_t P[t][i] A^t v_j for the roots lam_i of mu
    // (degree r), then a basis of span{E_i v_j : j < s} for each i, into W (n x w). The projectors are exact only
    // if mu(A) V = 0 (v may have missed an eigenspace that the block has): false if not (nothing produced).
    // Each basis is one elimination of an n x s matrix: on the CPU in parallel over the roots, or for a wide block
    // (s >= BL_KG_WIDE: few eigenvalues of high multiplicity, little parallelism over the roots) one after the
    // other on the GPU. Both give the same columns (the column rank profile).
    // Device memory, in words: (2 r + 3) n s with the whole block at once (V, its Krylov matrix KV and the copy KVp,
    // n x (r+1) s each; later less: KVp and Y = [E_i v_j], n x r s, then Y and W, at most n x r s). If that does not
    // fit, the block is taken in chunks of c vectors after Y: r n s + (2 r + 3) n c, with the same values (the block
    // is a counter-based stream, kg_random_cols). If no chunk of 64 vectors fits: a block of fewer than 64 vectors
    // (n < 36 r: many eigenvalues of low multiplicity) is not used, false, and the caller solves the level otherwise
    // (the classic level and its quotient capture all r eigenvalues at a time, so few levels follow; its Krylov matrix
    // of r + 1 blocks would cost far more on the CPU); a wider block is taken on the CPU (few eigenvalues of high
    // multiplicity: without it, many levels would follow).
    inline bool kg_block_eigvecs(KgCtx& C, bool dev, const Mat& A, const std::vector<u32>& mu, const std::vector<u32>& lam,
        const std::vector<u32>& dinv, Mat& W, std::vector<u32>& lw) {
        const Field& F = C.F;
        const int n = A.r, r = (int)lam.size(), r1 = r + 1;
        const double ratio = (double)n / r;
        const int s = std::min(n, (int)std::ceil(ratio + 4.0 * std::sqrt(ratio)) + 4);
        int c = s;                                               // vectors per chunk
        if (dev) {
            const double avail = 0.8 * (double)bl_dev_available() / 4.0, ns = (double)n * s;
            if (g_kg_test_chunk > 0 && g_kg_test_chunk < s) c = g_kg_test_chunk;
            else if ((2.0 * r + 3.0) * ns > avail) {             // (else the driver may back it with system memory)
                const double cmax = std::floor((avail - r * ns) / ((2.0 * r + 3.0) * n));
                if (2.0 * r * ns > avail || cmax < 64) {
                    if (s < 64) return false;                    // not used (see above)
                    fprintf(stderr, "[GPU] projector level: its %d x %d block does not fit in the device memory -> CPU\n", n, s);
                    return kg_block_eigvecs(C, false, A, mu, lam, dinv, W, lw);
                }
                const int k = (int)std::ceil((double)s / cmax);  // chunks, of equal size
                c = (s + k - 1) / k;
            }
        }
        const u64 s0 = kg_stream(C);
        const Mat mv = Mat::from(r1, 1, std::vector<u32>(mu.begin(), mu.end()));
        Mat Pm, Y;                                               // Y: column j r + i = E_i v_j; (n s) x r
        if (c < s) { Y = kg_new(n, s * r, dev); ++C.T.chunked; }
        kg_clk::time_point t0;
        for (int j0 = 0; j0 < s; j0 += c) {                      // the vectors j0 .. j0 + cw - 1
            const int cw = std::min(c, s - j0);
            t0 = kg_clk::now();
            Mat KVp;
            {
                const Mat V = kg_random_cols(dev, F, s0, n, s, j0, cw);
                const Mat KV = kg_krylov(C, dev, A, V, r1);      // column t cw + j = A^t v_(j0+j), t <= r
                C.T.krylov += kg_since(t0);
                t0 = kg_clk::now();
                std::vector<int> perm((size_t)r1 * cw);          // column j r1 + t of KVp = column t cw + j of KV
                for (int j = 0; j < cw; ++j)
                    for (int t = 0; t < r1; ++t) perm[(size_t)j * r1 + t] = t * cw + j;
                KVp = C.E.gather(KV, Idx::range(0, n), Idx::list(perm));
            }
            // KVp row-major is the (n cw) x r1 matrix whose row a cw + j is [A^t v_(j0+j)]_a (t <= r): both products
            // below are one product each on that view
            {                                                    // mu(A) v_j = sum_t mu_t A^t v_j must vanish
                Mat R = kg_new(n, cw, dev);                      // (n cw) x 1
                kg_gemm(C, dev, n * cw, r1, 1, kg_cbuf(KVp, dev), (size_t)r1, kg_cbuf(mv, dev), 1, kg_buf(R, dev), 1, 0);
                if (kg_nonzero(dev, R)) { C.T.eigvec += kg_since(t0); return false; }
            }
            if (Pm.empty()) Pm = kg_lagrange_mat(C, dev, mu, lam, &dinv);
            if (c == s) {
                Y = kg_new(n, s * r, dev);
                kg_gemm(C, dev, n * s, r, r, kg_cbuf(KVp, dev), (size_t)r1, kg_cbuf(Pm, dev), (size_t)r, kg_buf(Y, dev), (size_t)r, 0);
            }
            else {                                               // E_i v_j into the columns j0 r .. (j0 + cw) r - 1 of Y
                Mat Yc = kg_new(n, cw * r, dev);
                kg_gemm(C, dev, n * cw, r, r, kg_cbuf(KVp, dev), (size_t)r1, kg_cbuf(Pm, dev), (size_t)r, kg_buf(Yc, dev), (size_t)r, 0);
                BlGpuCtx& g = bl_gpu_ctx();
                bl_dev_copy2d(g, Y.dw() + (size_t)j0 * r, (size_t)s * r, Yc.dp(), (size_t)cw * r, n, cw * r);
                bl_sync(g);
            }
            C.T.eigvec += kg_since(t0);
        }
        t0 = kg_clk::now();
        std::vector<std::vector<int>> pcs((size_t)r);            // per root: the independent columns j of E_i V
        const bool wide = dev && s >= (g_kg_test_wide > 0 ? g_kg_test_wide : BL_KG_WIDE) && C.E.want_rref(n, s);
        const u32* y = nullptr;
        if (wide) {
            BlGpuCtx& g = bl_gpu_ctx();
            std::vector<int> cols((size_t)s);
            for (int i = 0; i < r; ++i) {
                for (int j = 0; j < s; ++j) cols[(size_t)j] = j * r + i;
                Mat Z = C.E.gather(Y, Idx::range(0, n), Idx::list(cols));
                bl_rref_dev(g, n, s, Z.dw(), pcs[(size_t)i], F.p, F.magic);
            }
            ++C.T.wide;
        }
        else {
            y = Y.hp();
            pfor(0, r, 1, [&](int i) {
                std::vector<u32> Z((size_t)n * s);
                for (int a = 0; a < n; ++a)
                    for (int j = 0; j < s; ++j) Z[(size_t)a * s + j] = y[(size_t)a * s * r + (size_t)j * r + i];
                rref_cpu(F, n, s, Z.data(), pcs[(size_t)i]);
                });
        }
        std::vector<int> c0((size_t)r + 1, 0);                   // first column of root i in W
        for (int i = 0; i < r; ++i) c0[(size_t)i + 1] = c0[(size_t)i] + (int)pcs[(size_t)i].size();
        const int w = c0[(size_t)r];
        if (wide) {                                              // W[:, c0_i + q] = Y[:, pc_i[q] r + i]
            std::vector<int> wc((size_t)w);
            for (int i = 0; i < r; ++i)
                for (size_t q = 0; q < pcs[(size_t)i].size(); ++q) wc[(size_t)c0[(size_t)i] + q] = pcs[(size_t)i][q] * r + i;
            W = C.E.gather(Y, Idx::range(0, n), Idx::list(wc));
        }
        else {
            std::vector<u32> Wh((size_t)n * w);
            pfor(0, n, 64, [&](int a) {                          // W[a][c0_i + q] = (E_i v_{pc_i[q]})[a]
                const u32* ya = y + (size_t)a * s * r;
                u32* wa = Wh.data() + (size_t)a * w;
                for (int i = 0; i < r; ++i)
                    for (size_t q = 0; q < pcs[(size_t)i].size(); ++q) wa[c0[(size_t)i] + (int)q] = ya[(size_t)pcs[(size_t)i][q] * r + i];
                });
            W = Mat::from(n, w, std::move(Wh));
        }
        lw.clear();
        for (int i = 0; i < r; ++i) lw.insert(lw.end(), pcs[(size_t)i].size(), lam[(size_t)i]);
        C.T.eigvec += kg_since(t0);
        return true;
    }

    // Eigenspaces from a block of vectors (kg_block_eigvecs, for the roots lv of mu; dinv = kg_dinv(mu, lv)) and, for
    // any rest, the quotient of what they span: true if done (a projector level); false (nothing produced, a miss) if
    // the block was not exact or did not fit.
    inline bool kg_block_level(KgCtx& C, bool dev, const Mat& A, const std::vector<u32>& mu, const std::vector<u32>& lv,
        const std::vector<u32>& dinv, Mat& S, std::vector<u32>& lam) {
        const int n = A.r;
        Mat W;
        std::vector<u32> lw;
        if (!kg_block_eigvecs(C, dev, A, mu, lv, dinv, W, lw) || W.c == 0) { ++C.T.block_misses; return false; }
        ++C.T.block_levels;
        if (W.c == n) { S = std::move(W); lam = std::move(lw); return true; }
        const kg_clk::time_point t0 = kg_clk::now();
        KgReduced rw;
        if (dev && C.E.want_rref(n, W.c)) { Mat Wc = C.E.clone(W); BlRrefRec rec; kg_reduce_dev(C, Wc, -1, A, true, rw, rec); }
        else kg_reduce_cpu(C, W, -1, A, true, rw);
        C.T.quotient += kg_since(t0);
        kg_deflate(C, dev, W, lw, rw, nullptr, S, lam);
        return true;
    }

    // =================================================================================================
    //  BLOCK KELLER-GEHRIG  --  matrix_diagonalize_bkg(A, R, use_gpu, &times)
    //  Keller-Gehrig with a block of s random vectors V (block Krylov; Keller-Gehrig 1985, Pernet-Storjohann 2007;
    //  maximal Krylov bases as in Neiger-Pernet-Villard 2024):
    //   1. K = [V, AV, ..., A^m V] by doubling, m = min(ceil(n/s), p): ceil(log2(m+1)) - 1 squarings instead of
    //      ceil(log2(n+1)) - 1 for one vector (m <= p: the minimal polynomial of a matrix that is diagonalizable over
    //      F_p divides x^p - x, so no A^t v_j with t > p is needed; m <= 3: thin products, no squaring, see kg_krylov);
    //   2. one row reduction of K: its column rank profile is a staircase, A^t v_j independent exactly for t < d_j,
    //      so the pivot columns are a maximal Krylov basis (dimension r = sum d_j) and the first dependent column of
    //      each v_j gives  A^(d_j) v_j = sum_(t < d_i) A^t v_i c_(t,i,j).  In this basis A is a block (shifted)
    //      companion matrix, described by the s x s polynomial matrix P(x) = diag(x^(d_j)) - [sum_t c_(t,i,j) x^t]
    //      (row i of degree d_i, leading row coefficients I): det P = characteristic polynomial of A on span K;
    //   3. its distinct roots lambda. For r >= p, interpolating det P (monic of degree r: r points) would take every
    //      point of F_p or more than F_p has, and none is needed: the roots are elements of F_p, so det P(x) is
    //      evaluated at every x in F_p (one product with a power matrix, a batch of p s x s determinants) and its zeros
    //      are the roots - no interpolation, no root finding. (Evaluation points in an extension field F_(p^k) with
    //      p^k > r would also allow interpolation, at r + 1 > p determinants over F_(p^k) followed by root extraction:
    //      strictly more work.) The same path is taken for r < p <= g_bkg_all_points r (default 4) when the p matrices
    //      P(x) and the powers of the points (p (s^2 + D + 1) words, D the largest d_j) take at most 4 n^2 words,
    //      where the p determinants cost less than interpolation and root finding
    //      (RTX 5080: 10-25% less total time in the five such cells of the paper's experiments). Otherwise det P is
    //      computed by evaluation at
    //      the points 0..r-1 and interpolation, and the roots of its square-free part come from the shared root finder;
    //   4. for each root a basis u of ker P(lambda) (a batch of s x s eliminations); with w(x) = P(x) u / (x - lambda),
    //      x = sum_t A^t V w_t is an eigenvector (A - lambda) x = "P(A) V u" = 0, so X = K W, one product;
    //      sum dim ker P(lambda) = r for a diagonalizable A (checked);
    //   5. r < n (an eigenvalue of multiplicity above s; rarely a block whose part in an eigenspace has lower rank):
    //      the quotient by span X is solved and lifted. Its eigenvalues are then almost always among the q whose
    //      kernel has dimension s (an eigenvalue whose part of V has lower rank stays too, likely only in a tiny field
    //      with a multiplicity close to s). Usually one more block level takes the quotient whole; when it could not
    //      (q s' < n - r, s' the block size of the quotient: multiplicities far above s, as in small fields, where p s
    //      can be far below n), its eigenspaces come instead from a block of about (n - r)/q + 4 sqrt((n - r)/q) random
    //      vectors and the projectors for these q eigenvalues (as the classic method for high multiplicity, without its
    //      Krylov space of one vector: kg_level with known eigenvalues), so that a level is not needed for every s
    //      dimensions of each eigenspace.
    //  Cost: (log2(n/s) + 2) n^3 products + one n x (n+s) elimination + O(n s^3 + s n^2) for the block form, versus
    //  (log2 n + 2) n^3 for one vector. Block size s: the power of two with 4 s^2 >= n (about sqrt(n)/2), at most
    //  BL_BKG_SMAX; the work outside the products, O(n s^3 + s n^2), then stays O(n^2.5).
    //  Las Vegas: the result is always checked to be complete. A random block that is not generic (V = 0, or a vector
    //  without its dependent column in K: an unbalanced staircase, probability of order 1/p) is drawn again, up to
    //  BL_BKG_TRIES blocks per level (KgTimes::redraws); only if all of them fail is the level done by the classic
    //  method (KgTimes::fallbacks), a safety net for tiny fields. No level needs the classic method otherwise. A
    //  projector level (5.) is used only if mu(A) V = 0 for its block (checked); if not, block levels follow.
    // =================================================================================================
    static int g_bkg_s = 0;                                      // block size; 0: the rule above
    static double g_bkg_all_points = 4.0;                        // det P at every point of F_p when p <= this * r and
                                                                 // p (s^2 + D + 1) <= 4 n^2 (always when r >= p, see 3.)
    static const int BL_BKG_TRIES = 8;                           // random blocks per level before the classic method
    static std::atomic<int> g_bkg_test_nongeneric{ 0 };         // self-test only: the next k random blocks count as
                                                                 // not generic (redraws and the classic level, tested)
    static std::atomic<int> g_bkg_test_inexact{ 0 };            // self-test only: the next k projector blocks for known
                                                                 // eigenvalues count as not exact (block levels follow)

    inline int bkg_block_size(int n) {
        if (g_bkg_s > 0) return std::min(g_bkg_s, BL_BKG_SMAX);
        int s = 2;
        while (s < BL_BKG_SMAX && 4.0 * s * s < (double)n) s *= 2;
        return s;
    }

    // prod_(lo <= k < hi) (x - k)
    inline Poly bkg_prod_linear(const Field& F, int lo, int hi) {
        if (hi - lo <= 64) {
            Poly a{ 1u };
            for (int k = lo; k < hi; ++k) {
                Poly c(a.size() + 1, 0u);
                const u64 nk = F.neg((u64)k % F.p);
                for (size_t i = 0; i < a.size(); ++i) {
                    c[i + 1] = (u32)F.add(c[i + 1], a[i]);
                    c[i] = (u32)F.add(c[i], F.mul(a[i], nk));
                }
                a.swap(c);
            }
            return a;
        }
        const int mid = lo + (hi - lo) / 2;
        Poly L, R;
        if (hi - lo >= 2048) {
            tbb::task_group tg;
            tg.run([&] { L = bkg_prod_linear(F, lo, mid); });
            R = bkg_prod_linear(F, mid, hi);
            tg.wait();
        }
        else { L = bkg_prod_linear(F, lo, mid); R = bkg_prod_linear(F, mid, hi); }
        return pmul(F, L, R);
    }

    // The monic f of degree r = |y| with f(k) = y_k, k = 0..r-1 (r <= p): f = x^r + q, q by Lagrange interpolation,
    // q = sum_k w_k M(x) / (x - k), M = prod (x - k), w_k = (y_k - k^r) / M'(k), M'(k) = (-1)^(r-1-k) k! (r-1-k)!.
    inline Poly bkg_interp_monic(const Field& F, const std::vector<u32>& y) {
        const int r = (int)y.size();
        const Poly M = bkg_prod_linear(F, 0, r);                 // r + 1 coefficients, M[r] = 1
        std::vector<u64> fact((size_t)r, 1), w((size_t)r);
        for (int k = 1; k < r; ++k) fact[(size_t)k] = F.mul(fact[(size_t)k - 1], (u64)k);
        pfor(0, r, 256, [&](int k) {
            u64 d = F.mul(fact[(size_t)k], fact[(size_t)(r - 1 - k)]);
            if ((r - 1 - k) & 1) d = F.neg(d);
            w[(size_t)k] = F.mul(F.sub(y[(size_t)k], F.pw((u64)k, (u64)r)), F.inv(d));
            });
        const int nch = std::max(1, std::min(64, r / 64));
        std::vector<std::vector<u64>> acc((size_t)nch, std::vector<u64>((size_t)r, 0));
        pfor(0, nch, 1, [&](int ch) {
            u64* a = acc[(size_t)ch].data();
            for (int k = (int)((long long)r * ch / nch); k < (int)((long long)r * (ch + 1) / nch); ++k) {
                const u64 wk = w[(size_t)k];
                if (!wk) continue;
                u64 c = 1;                                       // c_(r-1) = 1, c_(t-1) = M_t + k c_t
                for (int t = r - 1; t >= 0; --t) {
                    a[t] = F.red(a[t] + wk * c);
                    if (t > 0) c = F.red(M[(size_t)t] + (u64)k * c);
                }
            }
            });
        Poly f((size_t)r + 1);
        f[(size_t)r] = 1u;
        pfor(0, r, 1024, [&](int t) {
            u64 v = 0;
            for (int ch = 0; ch < nch; ++ch) v = F.add(v, acc[(size_t)ch][(size_t)t]);
            f[(size_t)t] = (u32)v;
            });
        return f;
    }

    // Square-free part f / gcd(f, f') of a monic f of degree < p.
    inline Poly bkg_squarefree(const Field& F, const Poly& f) {
        const int d = pdeg(f);
        if (d <= 1) return f;
        Poly df((size_t)d);
        for (int t = 1; t <= d; ++t) df[(size_t)t - 1] = (u32)F.mul((u64)t % F.p, f[(size_t)t]);
        ptrim(df);
        const Poly g = pgcd(F, f, df);
        if (pdeg(g) <= 0) return f;
        Poly q;
        pdivrem(F, f, g, &q);
        return pmonic(F, q);
    }

    // out (|x| x cols): out[k][t] = x_k^t.
    inline Mat bkg_powers(KgCtx& C, bool dev, const std::vector<u32>& x, int cols) {
        const int rows = (int)x.size();
        if (!dev) {
            Mat V = Mat::host(rows, cols, false);
            pfor(0, rows, 64, [&](int k) {
                u64 v = 1;
                for (int t = 0; t < cols; ++t) { V.h[(size_t)k * cols + t] = (u32)v; v = C.F.mul(v, x[(size_t)k]); }
                });
            return V;
        }
        BlGpuCtx& g = bl_gpu_ctx();
        BlDevMem dx;
        dx.alloc((size_t)std::max(rows, 1) * 4);
        BL_CUDA_CHECK(cudaMemcpyAsync(dx.ptr, x.data(), (size_t)rows * 4, cudaMemcpyHostToDevice, g.s));
        Mat V = Mat::device(rows, cols);
        bl_kg_vander_kernel << <bl_grid((size_t)rows * 32, 256), 256, 0, g.s >> > (dx.u(), nullptr, rows, cols, V.dw(), C.F.p, C.F.magic);
        BL_CUDA_CHECK(cudaGetLastError());
        bl_sync(g);
        return V;
    }

    // P(x_k) for every point (|x| x s^2, row k = the s x s matrix row-major) from Pc ((D+1) x s^2, row t = P_t).
    inline Mat bkg_eval(KgCtx& C, bool dev, const std::vector<u32>& x, const Mat& Pc, int D, int s) {
        const int np = (int)x.size(), ss = s * s;
        const Mat Vx = bkg_powers(C, dev, x, D + 1);
        Mat out = kg_new(np, ss, dev);
        kg_gemm(C, dev, np, D + 1, ss, kg_cbuf(Vx, dev), (size_t)D + 1, kg_cbuf(Pc, dev), (size_t)ss, kg_buf(out, dev), (size_t)ss, 0);
        return out;
    }

    // CPU version of bl_bkg_elim_kernel for one matrix.
    inline void bkg_elim_host(const Field& F, u32* m, int s, int mode, u32& det, int& nul) {
        std::vector<int> pcs;
        u64 dt = 1;
        bool odd = false;
        int rk = 0;
        for (int c = 0; c < s && rk < s; ++c) {
            int pr = -1;
            for (int r = rk; r < s; ++r) if (m[(size_t)r * s + c]) { pr = r; break; }
            if (pr < 0) continue;
            if (pr != rk) { std::swap_ranges(m + (size_t)pr * s, m + (size_t)pr * s + s, m + (size_t)rk * s); odd = !odd; }
            u32* Mk = m + (size_t)rk * s;
            dt = F.mul(dt, Mk[c]);
            const u64 inv = F.inv(Mk[c]);
            if (mode == 0) {
                for (int r = rk + 1; r < s; ++r) {
                    u32* Mr = m + (size_t)r * s;
                    const u64 f = F.mul(Mr[c], inv);
                    if (f) for (int j = c + 1; j < s; ++j) Mr[j] = (u32)F.sub(Mr[j], F.mul(f, Mk[j]));
                }
            }
            else {
                for (int j = c; j < s; ++j) Mk[j] = (u32)F.mul(Mk[j], inv);
                for (int r = 0; r < s; ++r) {
                    if (r == rk) continue;
                    u32* Mr = m + (size_t)r * s;
                    const u64 f = Mr[c];
                    if (f) for (int j = c; j < s; ++j) Mr[j] = (u32)F.sub(Mr[j], F.mul(f, Mk[j]));
                }
            }
            pcs.push_back(c);
            ++rk;
        }
        if (mode == 0) { det = rk < s ? 0u : (u32)(odd ? F.neg(dt) : dt); return; }
        std::vector<int> row((size_t)s, -1);
        for (int t = 0; t < rk; ++t) row[(size_t)pcs[(size_t)t]] = t;
        std::vector<u32> R(m, m + (size_t)s * s);
        int q = 0;
        for (int f = 0; f < s; ++f) {
            if (row[(size_t)f] >= 0) continue;
            u32* v = m + (size_t)q * s;
            for (int j = 0; j < s; ++j)
                v[j] = j == f ? 1u : (row[(size_t)j] >= 0 ? (u32)F.neg(R[(size_t)row[(size_t)j] * s + f]) : 0u);
            ++q;
        }
        nul = q;
    }

    // Batched eliminations of the s x s matrices (rows of P): mode 0 determinants, mode 1 null space bases over the matrices.
    inline void bkg_elim(KgCtx& C, bool dev, Mat& P, int s, int mode, std::vector<u32>& det, std::vector<int>& nul) {
        const int cnt = P.r;
        det.assign((size_t)cnt, 0u);
        nul.assign((size_t)cnt, 0);
        if (cnt == 0) return;
        if (dev) {
            BlGpuCtx& g = bl_gpu_ctx();
            BlDevMem dd, dn;
            dd.alloc((size_t)cnt * 4);
            dn.alloc((size_t)cnt * sizeof(int));
            const size_t smem = (size_t)s * (s + 1) * 4;
            // The kernel's dynamic shared-memory limit is one setting per kernel, shared by all host threads (levels run
            // concurrently): it is only ever raised, under a lock, so that a concurrent launch with a larger s never
            // finds it lowered (that gave "invalid argument" and a CPU fallback of the level).
            {
                static std::mutex mu;
                static size_t set = 0;
                std::lock_guard<std::mutex> lock(mu);
                if (smem > set) {
                    BL_CUDA_CHECK(cudaFuncSetAttribute(bl_bkg_elim_kernel, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)smem));
                    set = smem;
                }
            }
            bl_bkg_elim_kernel << <cnt, 256, smem, g.s >> > (P.dw(), s, cnt, mode, dd.u(), dn.i(), C.F.p, C.F.magic);
            BL_CUDA_CHECK(cudaGetLastError());
            if (mode == 0) BL_CUDA_CHECK(cudaMemcpyAsync(det.data(), dd.ptr, (size_t)cnt * 4, cudaMemcpyDeviceToHost, g.s));
            else BL_CUDA_CHECK(cudaMemcpyAsync(nul.data(), dn.ptr, (size_t)cnt * sizeof(int), cudaMemcpyDeviceToHost, g.s));
            bl_sync(g);
            return;
        }
        u32* h = P.hw();
        pfor(0, cnt, 4, [&](int b) { bkg_elim_host(C.F, h + (size_t)b * s * s, s, mode, det[(size_t)b], nul[(size_t)b]); });
    }

    // One block level (s >= 2); false: the random block was not generic (nothing produced, the caller draws a new one).
    inline bool bkg_level(KgCtx& C, bool dev, const Mat& A, Mat& S, std::vector<u32>& lam) {
        const Field& F = C.F;
        const int n = A.r;
        const int s = std::min(bkg_block_size(n), n);
        const int L = (int)std::min<u64>((u64)((n + s - 1) / s), F.p) + 1, cols = L * s;
        // 1. block Krylov matrix
        kg_clk::time_point t0 = kg_clk::now();
        Mat K;
        {
            const Mat V = kg_random(C, n, s);
            if (g_bkg_test_nongeneric.load(std::memory_order_relaxed) > 0 && g_bkg_test_nongeneric.fetch_sub(1) > 0) return false;
            K = kg_krylov(C, dev, A, V, L);
        }
        C.T.krylov += kg_since(t0);
        // 2. rank profile and the dependent columns' coordinates: the block companion form P(x)
        t0 = kg_clk::now();
        std::vector<int> pc;
        std::vector<u32> coef;                                   // r x s: coordinates of A^(d_j) v_j
        std::vector<int> d((size_t)s, 0), cj((size_t)s);
        int r = 0;
        {
            Mat R = C.E.clone(K);
            if (dev && R.dv && C.E.want_rref(n, cols)) {
                BlGpuCtx& g = bl_gpu_ctx();
                r = bl_rref_dev(g, n, cols, R.dw(), pc, F.p, F.magic);
            }
            else r = rref_cpu(F, n, cols, R.hw(), pc);
            if (r == 0) return false;
            for (int k = 0; k < r; ++k) {                        // staircase: column t s + i is a pivot iff t < d_i
                const int t = pc[(size_t)k] / s, i = pc[(size_t)k] % s;
                if (t != d[(size_t)i]) return false;
                ++d[(size_t)i];
            }
            for (int i = 0; i < s; ++i) {
                if (d[(size_t)i] >= L) return false;             // no dependent column of v_i in K
                cj[(size_t)i] = d[(size_t)i] * s + i;
            }
            const Mat Cf = C.E.gather(R, Idx::range(0, r), Idx::list(cj));
            coef.assign(Cf.hp(), Cf.hp() + (size_t)r * s);
        }
        const int Dm = *std::max_element(d.begin(), d.end()), ss = s * s;
        Mat Pc = Mat::host(Dm + 1, ss, true);                    // row t = P_t (s x s, row-major)
        for (int k = 0; k < r; ++k) {
            const int t = pc[(size_t)k] / s, i = pc[(size_t)k] % s;
            for (int j = 0; j < s; ++j) Pc.h[(size_t)t * ss + (size_t)i * s + j] = (u32)F.neg(coef[(size_t)k * s + j]);
        }
        for (int j = 0; j < s; ++j) {
            u32& e = Pc.h[(size_t)d[(size_t)j] * ss + (size_t)j * s + j];
            e = (u32)F.add(e, 1u);
        }
        // 3. distinct eigenvalues: the roots of det P (all in F_p for a diagonalizable A)
        std::vector<u32> lv;
        const bool all_points = (u64)r >= F.p ||                 // the p matrices P(x) and the powers of the points
            ((double)F.p <= g_bkg_all_points * (double)r &&      // (p (s^2 + Dm + 1) words): at most 4 n^2 words
                (double)F.p * ((double)s * s + Dm + 1) <= 4.0 * (double)n * (double)n);
        {
            std::vector<u32> pts((size_t)(all_points ? F.p : (u64)r));   // all of F_p, or 0..r-1 (r < p)
            std::iota(pts.begin(), pts.end(), 0u);
            Mat Pv = bkg_eval(C, dev, pts, Pc, Dm, s);
            std::vector<u32> det;
            std::vector<int> nul;
            bkg_elim(C, dev, Pv, s, 0, det, nul);
            if (all_points) {                                    // the zeros of det P on F_p, ascending
                ++C.T.all_points;
                C.T.minpoly += kg_since(t0);
                t0 = kg_clk::now();
                for (size_t x = 0; x < det.size(); ++x) if (det[x] == 0u) lv.push_back((u32)x);
            }
            else {
                const Poly f = bkg_interp_monic(F, det);
                C.T.minpoly += kg_since(t0);
                t0 = kg_clk::now();
                std::vector<std::vector<u32>> roots;
                block_eigenvalues(F, std::vector<Poly>{ bkg_squarefree(F, f) }, 0, 0, roots);
                lv = std::move(roots[0]);
            }
        }
        const int rd = (int)lv.size();
        C.T.roots += kg_since(t0);
        // 4. eigenvectors X = K W, column = sum_t A^t V w_t, w = P(x) u / (x - lambda), u in ker P(lambda)
        t0 = kg_clk::now();
        Mat Nb = bkg_eval(C, dev, lv, Pc, Dm, s);
        std::vector<u32> unused;
        std::vector<int> nul;
        bkg_elim(C, dev, Nb, s, 1, unused, nul);
        std::vector<int> off((size_t)rd + 1, 0);
        for (int i = 0; i < rd; ++i) off[(size_t)i + 1] = off[(size_t)i] + nul[(size_t)i];
        const int ncol = off[(size_t)rd];
        if (ncol != r) throw std::runtime_error("block KG: eigenspaces do not span the Krylov space (A not diagonalizable over F_p?)");
        std::vector<u32> lw((size_t)ncol);
        for (int i = 0; i < rd; ++i) std::fill(lw.begin() + off[(size_t)i], lw.begin() + off[(size_t)i + 1], lv[(size_t)i]);
        Mat U = kg_new(s, ncol, dev);
        BlDevMem dlam;
        if (dev) {
            BlGpuCtx& g = bl_gpu_ctx();
            BlDevMem dn, doff, dl;
            dn.alloc((size_t)rd * sizeof(int));
            doff.alloc((size_t)rd * sizeof(int));
            dl.alloc((size_t)rd * 4);
            dlam.alloc((size_t)ncol * 4);
            BL_CUDA_CHECK(cudaMemcpyAsync(dn.ptr, nul.data(), (size_t)rd * sizeof(int), cudaMemcpyHostToDevice, g.s));
            BL_CUDA_CHECK(cudaMemcpyAsync(doff.ptr, off.data(), (size_t)rd * sizeof(int), cudaMemcpyHostToDevice, g.s));
            BL_CUDA_CHECK(cudaMemcpyAsync(dl.ptr, lv.data(), (size_t)rd * 4, cudaMemcpyHostToDevice, g.s));
            bl_bkg_nullgather_kernel << <bl_grid((size_t)rd * ss, 256), 256, 0, g.s >> > (Nb.dp(), s, rd, dn.i(), doff.i(), dl.u(), U.dw(), ncol, dlam.u());
            BL_CUDA_CHECK(cudaGetLastError());
            bl_sync(g);
        }
        else {
            const u32* nb = Nb.hp();
            u32* u = U.hw();
            for (int i = 0; i < rd; ++i)
                for (int v = 0; v < nul[(size_t)i]; ++v)
                    for (int j = 0; j < s; ++j) u[(size_t)j * ncol + off[(size_t)i] + v] = nb[((size_t)i * s + v) * s + j];
        }
        Nb = Mat();
        Mat Pb = kg_new((Dm + 1) * s, ncol, dev);                // rows t s + i: P_t u (Pc row-major is (D+1) s x s)
        kg_gemm(C, dev, (Dm + 1) * s, s, ncol, kg_cbuf(Pc, dev), (size_t)s, kg_cbuf(U, dev), (size_t)ncol, kg_buf(Pb, dev), (size_t)ncol, 0);
        U = Mat();
        if (dev) {
            BlGpuCtx& g = bl_gpu_ctx();
            bl_bkg_wrec_kernel << <bl_grid((size_t)s * ncol, 256), 256, 0, g.s >> > (Pb.dw(), Dm, s, ncol, dlam.u(), F.p, F.magic);
            BL_CUDA_CHECK(cudaGetLastError());
            bl_sync(g);
        }
        else {
            u32* pb = Pb.hw();
            pfor(0, s, 1, [&](int i) {
                for (int q = 0; q < ncol; ++q) {
                    const u64 l = lw[(size_t)q];
                    u64 b = 0;
                    u32 nxt = pb[((size_t)Dm * s + i) * ncol + q];
                    for (int t = Dm; t >= 1; --t) {      // p_(t-1) is read before b_(t-1) replaces it
                        const u32 cur = nxt;
                        u32* e = pb + ((size_t)(t - 1) * s + i) * ncol + q;
                        nxt = *e;
                        b = F.add(cur, F.mul(l, b));
                        *e = (u32)b;
                    }
                }
                });
        }
        Mat X = kg_new(n, ncol, dev);
        kg_gemm(C, dev, n, Dm * s, ncol, kg_cbuf(K, dev), (size_t)cols, kg_cbuf(Pb, dev), (size_t)ncol, kg_buf(X, dev), (size_t)ncol, 0);
        Pb = Mat();
        K = Mat();
        C.T.eigvec += kg_since(t0);
        if (ncol == n) { S = std::move(X); lam = std::move(lw); return true; }
        // 5. quotient by span X (an eigenvector basis: its coordinates are eigen-coordinates); its eigenvalues are almost
        //    always among the sat with dim ker P(lambda) = s. If one more block level could not take it whole, kg_level
        //    takes its eigenspaces from a block of vectors (see 5. in the section comment; checked there).
        t0 = kg_clk::now();
        KgReduced rw;
        if (dev && C.E.want_rref(n, ncol)) { Mat Xc = C.E.clone(X); BlRrefRec rec; kg_reduce_dev(C, Xc, -1, A, true, rw, rec); }
        else kg_reduce_cpu(C, X, -1, A, true, rw);
        C.T.quotient += kg_since(t0);
        std::vector<u32> sat;
        for (int i = 0; i < rd; ++i) if (nul[(size_t)i] == s) sat.push_back(lv[(size_t)i]);
        const int nq = n - ncol;
        const bool known = sat.size() >= 2 && (u64)sat.size() * (u64)std::min(bkg_block_size(nq), nq) < (u64)nq;
        kg_deflate(C, dev, X, lw, rw, nullptr, S, lam, known ? &sat : nullptr);
        return true;
    }

    // One level of the eigen-decomposition (all matrices on the GPU if dev, else on the CPU). Block Keller-Gehrig
    // with known (the quotient of a block level, its eigenvalues among *known, which one more block level could not
    // take whole): the eigenspaces from a block of vectors first, with mu = prod (x - lambda) (no Krylov space for
    // the eigenvalues); if that block is not exact (an eigenvalue missing from *known) or does not fit, block levels.
    inline void kg_level(KgCtx& C, bool dev, const Mat& A, Mat& S, std::vector<u32>& lam, const std::vector<u32>* known) {
        const Field& F = C.F;
        const int n = A.r;
        lam.clear();
        if (C.block) {
            const int s = std::min(bkg_block_size(n), n);
            if (known && known->size() >= 2) {
                std::vector<u32> mu{ 1u };                       // prod (x - lambda), coefficients from x^0
                for (u32 l : *known) {
                    std::vector<u32> c(mu.size() + 1, 0u);
                    for (size_t t = 0; t < mu.size(); ++t) {
                        c[t + 1] = (u32)F.add(c[t + 1], mu[t]);
                        c[t] = (u32)F.sub(c[t], F.mul(l, mu[t]));
                    }
                    mu.swap(c);
                }
                if (g_bkg_test_inexact.load(std::memory_order_relaxed) > 0 && g_bkg_test_inexact.fetch_sub(1) > 0)
                    ++C.T.block_misses;                          // self-test: as if this block were not exact
                else if (kg_block_level(C, dev, A, mu, *known, kg_dinv(F, mu, *known), S, lam)) return;
            }
            if (s >= 2)
                for (int a = 0; a < BL_BKG_TRIES; ++a) {         // Las Vegas: a non-generic random block is drawn again
                    if (bkg_level(C, dev, A, S, lam)) return;
                    if (a + 1 < BL_BKG_TRIES) ++C.T.redraws;
                }
            ++C.T.fallbacks;                                     // block size 1, or BL_BKG_TRIES failed blocks
        }
        // 1. Krylov matrix of one random vector, with one more column for the dependency
        kg_clk::time_point t0 = kg_clk::now();
        Mat v = kg_random(C, n, 1);
        while (std::all_of(v.h.begin(), v.h.end(), [](u32 x) { return x == 0u; })) v = kg_random(C, n, 1);
        const Mat K = kg_krylov(C, dev, A, v, n + 1);
        C.T.krylov += kg_since(t0);
        // 2. its row reduction: rank r and the minimal polynomial of v; the quotient data
        //    (on the CPU with A appended, which gives the quotient data at once; on the GPU recorded for a later replay)
        t0 = kg_clk::now();
        KgReduced red;
        BlRrefRec rec;
        const bool grref = dev && C.E.want_rref(n, n + 1);
        if (grref) {
            Mat Kc = C.E.clone(K);
            kg_reduce_dev(C, Kc, -2, A, false, red, rec);
        }
        else kg_reduce_cpu(C, K, -2, A, true, red);
        const int r = red.r;
        if (r == 0) throw std::runtime_error("KG: zero Krylov vector");
        std::vector<u32> mu((size_t)r + 1);
        mu[(size_t)r] = 1u;
        for (int t = 0; t < r; ++t) mu[(size_t)t] = (u32)F.neg(red.coord[(size_t)t]);
        C.T.minpoly += kg_since(t0);
        // 3. its roots (distinct, all in F_p for a diagonalizable A)
        t0 = kg_clk::now();
        std::vector<std::vector<u32>> roots;
        block_eigenvalues(F, std::vector<Poly>{ mu }, 0, 0, roots);
        const std::vector<u32> lv = roots[0];
        const std::vector<u32> dinv = kg_dinv(F, mu, lv);
        C.T.roots += kg_since(t0);
        // 4a. high multiplicity: eigenspaces from a block of vectors, then the quotient of what they span
        if (2 * r < n && kg_block_level(C, dev, A, mu, lv, dinv, S, lam)) return;
        // 4b. eigenvectors X = K[:, 0:r] Q (one per distinct eigenvalue)
        t0 = kg_clk::now();
        const Mat Q = kg_lagrange_mat(C, dev, mu, lv, nullptr);
        Mat X = kg_new(n, r, dev);
        kg_gemm(C, dev, n, r, r, kg_cbuf(K, dev), (size_t)n + 1, kg_cbuf(Q, dev), (size_t)r, kg_buf(X, dev), (size_t)r, 0);
        C.T.eigvec += kg_since(t0);
        if (r == n) { S = std::move(X); lam = lv; return; }
        // 5. quotient F^n / span K: induced matrix, its eigenvectors lifted (Krylov -> eigenvector coordinates by Vd)
        t0 = kg_clk::now();
        if (grref) kg_quotient_dev(C, A, rec, red);
        const Mat Vd = kg_vander_mat(C, dev, lv, dinv);
        C.T.quotient += kg_since(t0);
        kg_deflate(C, dev, X, lv, red, &Vd, S, lam);
    }

    // T back to the counters of T0, keeping its times (time spent): a level done again on the CPU counts once.
    inline void kg_reset_counts(KgTimes& T, const KgTimes& T0) {
        KgTimes t = T0;
        t.krylov = T.krylov; t.minpoly = T.minpoly; t.roots = T.roots; t.eigvec = T.eigvec; t.quotient = T.quotient;
        t.total = T.total;
        T = t;
    }

    // Eigen-decomposition of the diagonalizable n x n matrix A: S (n x n, columns eigenvectors), lam (n).
    // On the GPU when its products are; after a CUDA error the level is done again on the CPU, with the same random
    // vectors and the counters as before it.
    inline void kg_solve(KgCtx& C, const Mat& A, Mat& S, std::vector<u32>& lam, const std::vector<u32>* known) {
        const int n = A.r;
        lam.clear();
        if (n == 0) { S = Mat(); return; }
        ++C.T.levels;
        u32 sc = 0;
        if (n == 1 || C.E.is_scalar(A, sc)) {                    // scalar: every vector is an eigenvector
            S = Mat::host(n, n, true);
            for (int i = 0; i < n; ++i) S.h[(size_t)i * n + i] = 1u;
            lam.assign((size_t)n, n == 1 ? A.hp()[0] : sc);
            return;
        }
        if (C.E.want_gemm(n, n, n)) {
            const u64 ctr0 = C.ctr;
            const KgTimes T0 = C.T;
            try { kg_level(C, true, A, S, lam, known); return; }
            catch (const bl_cuda_error& e) { bl_gpu_fail("Keller-Gehrig level", e); C.ctr = ctr0; kg_reset_counts(C.T, T0); }
        }
        kg_level(C, false, A, S, lam, known);
    }

} // namespace BL

inline void kg_diagonalize(const vector<vector<long long>>& A, BlFlatOut& Out, bool use_gpu, KgTimes* times, bool block) {
    using namespace BL;
    KgTimes tloc;
    KgTimes& T = times ? *times : tloc;
    T = KgTimes();
    const int n = (int)A.size();
    Out.clear();
    if (n == 0) return;
    for (int i = 0; i < n; ++i)
        if ((int)A[(size_t)i].size() != n) throw std::invalid_argument("KG: matrix is not square");
    if (MOD < 2 || MOD >= (1LL << 31)) throw std::invalid_argument("KG: MOD must be a prime below 2^31");

    const Field F((u64)MOD);
    Engine E(F, use_gpu);
    const kg_clk::time_point t0 = kg_clk::now();
    const Mat M = load_input(E, A, E.want_gemm(n, n, n));
    T.gpu = E.want_gemm(n, n, n);
    KgCtx C{ E, F, T };
    C.block = block;
    if (block) T.block = std::min(bkg_block_size(n), n);
    Mat Sm;
    std::vector<u32> lam;
    kg_solve(C, M, Sm, lam);
    // columns grouped by eigenvalue, ascending (as the other methods)
    std::vector<int> ord((size_t)n);
    std::iota(ord.begin(), ord.end(), 0);
    std::stable_sort(ord.begin(), ord.end(), [&](int a, int b) { return lam[(size_t)a] < lam[(size_t)b]; });
    const Mat So = E.gather(Sm, Idx::range(0, n), Idx::list(ord));
    std::vector<u32> lo((size_t)n);
    for (int i = 0; i < n; ++i) lo[(size_t)i] = lam[(size_t)ord[(size_t)i]];
    emit_output(Out, n, So, lo);
    T.total = kg_since(t0);
    std::vector<u32> dl(lam);
    std::sort(dl.begin(), dl.end());
    T.distinct = (int)(std::unique(dl.begin(), dl.end()) - dl.begin());
}

inline void matrix_diagonalize_kg(const vector<vector<long long>>& A, BlFlatOut& R, bool use_gpu, KgTimes* times = nullptr) {
    kg_diagonalize(A, R, use_gpu, times, false);
}

// Block Keller-Gehrig (section comment before BL::bkg_level): same interface and phases as matrix_diagonalize_kg.
inline void matrix_diagonalize_bkg(const vector<vector<long long>>& A, BlFlatOut& R, bool use_gpu, BkgTimes* times = nullptr) {
    kg_diagonalize(A, R, use_gpu, times, true);
}


// =====================================================================================================
//  SPECTRAL ALGORITHM  --  matrix_diagonalize_spectral(A, R, &times)
//
//  The three phases of the paper:
//    Phase 1  B = A^(p-1);  U1 = ker(B - I), U0 = ker B;  A_nz = A restricted to U1.
//    Phase 2  for each prime factor d of p-1 (nondecreasing), every block X with X^(l_{j-1}) = mu I is split
//             along the eigenspaces of Y = X^(l_j):   d <= d_dir = 7: ker(Y - gamma I) for gamma in R_d(mu);
//             d > d_dir: Hessenberg-Krylov with gcd(f, x^d - mu), using the baseline's code (hk_eigen).
//    Phase 3  S = [Q1 S_* | Q0],  D = diag(eigenvalues, 0).
//  Implementation (the same subspaces and blocks as the paper's procedure, with less work):
//    - every product, power, elimination and Hessenberg-Krylov pipeline goes through the same Engine as the
//      baselines (GPU from the g_bl_policy sizes on); matrices stay on the device between operations;
//    - no inverses: a basis read off a reduced row echelon form has identity rows at the free columns, so
//      restricting a commuting matrix to it is a row selection of one product;
//    - powers top-down: A^(d_m), raised to d_(m-1), ..., gives every A^(l_j) on the way (addition chains
//      on the device); A^(l_j) restricted to a block is X^(l_j) (restriction commutes with powers), so the
//      powers that will be needed and fit in memory are kept and a block takes its stage power from its parent
//      by the same restriction as X - unless recomputing it later is cheaper (keep_power). A block without its
//      power builds the same tower from its X and keeps the later powers too;
//    - Phase 1 folded into stage 1: the tower stops at Y = A^(l_1), whose eigenvalues are 1 (quadratic residues),
//      -1 (non-residues) and 0 (ker A); one direct split of Y with the zero eigenspace as a third part replaces
//      B = A^(p-1), the elimination of B - I and the restriction to A_nz, and Phase 3 is S = the final blocks' bases;
//    - direct stage: candidates are evaluated one after another on the part of the space not yet assigned
//      (it contains every remaining eigenspace of Y); the last candidate needs no elimination;
//    - local solver (Krylov: Hessenberg-Krylov or Keller-Gehrig, the same mathematics): after stage 1 a block of
//      at least g_spec.kg_min rows at a stage with d > d_dir is finished by block Keller-Gehrig on X (matrix products
//      instead of the memory-bound Hessenberg reduction), and any other block smaller than g_spec.cutoff by one
//      Hessenberg-Krylov solve of X (CPU-sized work, one call instead of many tiny stages); the global
//      eigenvectors W Z of such a block are formed in Phase 3;
//    - one basis per block instead of a dense k x k update of S_* per stage; scalar blocks are final;
//    - no field-sized tables: candidates come from a primitive root and the tracked discrete log of mu;
//    - wide first split (g_spec.wide, on by default; --spec-wide 0 for the binary stage 1): instead of stage 1 (D = 2), one D-way split along the eigenspaces of
//      Y = A^((p-1)/D) for a divisor D of p-1 chosen by a cost rule (wide_choose): projections P_t R of a random block,
//      P_t = (1/D) sum_{i=1..D} w^(-t i) Y^i, from D thin products and one DFT product (spectral_wide). The tower is
//      log2(D) squarings shorter and the blocks start at stage omega(D) + 1 with about n / D rows. It is the matrix
//      counterpart of the Graeffe-transform root finding of B. Grenet, J. van der Hoeven, G. Lecerf, "Deterministic
//      root finding over finite fields using Graeffe transforms", AAECC 27 (2016) (descent along a smooth p-1 as in
//      R. Moenck, Math. Comp. 31 (1977); M. Mignotte, C. P. Schnorr, C. R. Acad. Sci. Paris (1988)).
//  The full descent of the paper (every stage on every block): cutoff = 0, kg_min = 0. p = 2 (no stage): the baseline.
//  Input: diagonalizable over F_p (the paper's promise). The experiment verifies every result.
// =====================================================================================================

// Batched reduced row echelon form of many small row ranges of one matrix (the bases of a wide split): thread block b
// reduces rows [offs[b], offs[b] + rks[b]) of M (n columns, ld n), rks[b] <= BL_BRREF_R, in one pass.
// Lazy Gauss-Jordan: the r x r transform T (T M = the reduced block) is built by visiting the columns from the left (the
// reduced column j is T M[:, j]; a nonzero entry at or below the current rank makes j the next pivot column), so only
// about r columns are touched; then M <- T M in place, a tile of columns at a time. The result is the row reduction of
// the block (the reduced row echelon form of a matrix is unique). pcs[offs[b] + i] = pivot column i, rank_out[b] = rank.
#define BL_BRREF_R 64
#define BL_BRREF_TW 64
__global__ void __launch_bounds__(256) bl_batch_rref_kernel(unsigned* M, int n, const int* offs, const int* rks, int* pcs, int* rank_out,
    unsigned long long p, unsigned long long magic) {
    __shared__ unsigned T[BL_BRREF_R * BL_BRREF_R];
    __shared__ unsigned V[BL_BRREF_R * BL_BRREF_TW];
    __shared__ int s_k, s_piv;
    const int b = blockIdx.x, r = rks[b], tid = threadIdx.x, nt = blockDim.x;
    unsigned* A = M + (size_t)offs[b] * n;
    for (int e = tid; e < r * r; e += nt) T[e] = (e / r == e % r) ? 1u : 0u;
    if (tid == 0) s_k = 0;
    __syncthreads();
    for (int j = 0; j < n; ++j) {
        const int k = s_k;
        if (k == r) break;
        for (int i = tid; i < r; i += nt) {                       // reduced column j: T M[:, j]
            unsigned long long acc = 0;
            for (int l = 0; l < r; ++l) {
                const unsigned t = T[i * r + l];
                if (t) acc += bl_red64((unsigned long long)t * A[(size_t)l * n + j], p, magic);
            }
            V[i] = (unsigned)bl_red64(acc, p, magic);
        }
        __syncthreads();
        if (tid == 0) {
            int piv = -1;
            for (int i = k; i < r; ++i) if (V[i]) { piv = i; break; }
            s_piv = piv;
        }
        __syncthreads();
        const int piv = s_piv;
        if (piv < 0) continue;                                    // column j depends on the pivot columns so far
        if (piv != k) {
            for (int l = tid; l < r; l += nt) { const unsigned x = T[piv * r + l]; T[piv * r + l] = T[k * r + l]; T[k * r + l] = x; }
            __syncthreads();
            if (tid == 0) { const unsigned x = V[piv]; V[piv] = V[k]; V[k] = x; }
            __syncthreads();
        }
        const unsigned inv = bl_inv_mod(V[k], (unsigned)p);
        __syncthreads();
        for (int l = tid; l < r; l += nt) T[k * r + l] = (unsigned)bl_red64((unsigned long long)T[k * r + l] * inv, p, magic);
        __syncthreads();
        for (int e = tid; e < r * r; e += nt) {
            const int i = e / r;
            if (i != k && V[i]) T[e] = bl_dmulsub(T[e], V[i], T[k * r + e % r], p, magic);
        }
        __syncthreads();
        if (tid == 0) { pcs[offs[b] + k] = j; s_k = k + 1; }
        __syncthreads();
    }
    const int rk = s_k;
    if (tid == 0) rank_out[b] = rk;
    if (rk < r) return;                                           // not of full row rank: the caller retries
    for (int j0 = 0; j0 < n; j0 += BL_BRREF_TW) {                 // M <- T M
        const int w = bl_imin(BL_BRREF_TW, n - j0);
        for (int e = tid; e < r * w; e += nt) { const int l = e / w, c = e % w; V[l * BL_BRREF_TW + c] = A[(size_t)l * n + j0 + c]; }
        __syncthreads();
        for (int e = tid; e < r * w; e += nt) {
            const int i = e / w, c = e % w;
            unsigned long long acc = 0;
            for (int l = 0; l < r; ++l) acc += bl_red64((unsigned long long)T[i * r + l] * V[l * BL_BRREF_TW + c], p, magic);
            A[(size_t)i * n + j0 + c] = (unsigned)bl_red64(acc, p, magic);
        }
        __syncthreads();
    }
}

static const int SPECTRAL_D_DIR = 7;   // direct candidate evaluation for prime factors d <= 7 (paper's d_dir)

// Implementation switches of the Spectral algorithm (defaults: the paper's configuration).
struct SpecConfig {
    int cutoff = 1000;        // after stage 1, blocks smaller than this are finished by one Hessenberg-Krylov solve (0: never)
    // (without these local solvers, i.e. in the full descent with cutoff 0 and kg_min 0, Spectral is up to 3.7x slower
    // at N = 16000 in the paper's Table 3, which also shows the binary first split with and without them; in the
    // paper's runs with uniformly random eigenvalues a wide split with D > 6 leaves only blocks below 400 rows)
    int kg_min = 200;         // after stage 1, blocks of at least this size at a stage with d > d_dir are finished by
    // Keller-Gehrig (0: never); checked before the cutoff
    bool local_bkg = true;    // those Keller-Gehrig solves use the block variant (false: classic Keller-Gehrig)
    int wide = 1;             // first split: 0 binary (stage 1); 1 wide, D-way by the cost rule (binary if no D pays off);
    // -1 (self-tests): the largest D with n/D >= wide_block;
    // D > 1: wide with this D (if it divides p-1)
    int wide_block = 32;      // wide: smallest expected block size n / D the rule may choose
    bool rule_table = false;  // print the rule's choice of D (--spec-rule-table)
};
static SpecConfig g_spec;

struct SpectralTimes {
    double phase1 = 0, phase2 = 0, phase3 = 0, total = 0;
    // details: input conversion, Phase 1 powers, splits (eliminations, restrictions, bases), block towers in
    // Phase 2, local solves, assembly of S, output conversion; split / powers / local are summed over the
    // threads that process blocks concurrently
    double input = 0, tower = 0, split = 0, powers = 0, local = 0, assemble = 0, output = 0;
    int k = 0;                  // dimension of the nonzero part (rank of A)
    int stages = 0;             // stages run
    int direct_splits = 0, hk_splits = 0;
    int block_powers = 0;       // blocks that built a tower (the others took a carried power)
    int carried = 0;            // later stage powers kept from Phase 1
    int local_hk = 0, local_kg = 0;   // blocks finished by Hessenberg-Krylov / Keller-Gehrig
    int local_proj = 0;         // projector levels inside those Keller-Gehrig solves (KgTimes::block_levels)
    int wide_D = 0, wide_c = 0;       // wide first split: D (0: binary first split) and the final block width c
    int wide_attempts = 0, wide_sat = 0, wide_fail = 0;   // wide split: attempts, saturated attempts, failed (binary used instead)
    int wide_blocks = 0, wide_max = 0;  // wide split: nonempty parts (blocks) and the largest
    int tower_products = 0;     // products of the first (whole-matrix) power
    double w_thin = 0, w_dft = 0, w_basis = 0, w_restrict = 0;   // wide split: thin products, DFT product, block bases, restriction
    int distinct = 0;           // distinct eigenvalues
    int gpu_calls = 0, cpu_calls = 0;
};

namespace BL {

    struct SpecField {
        std::vector<u64> chain;     // prime factors d_1 <= ... <= d_m of p-1 (chain[j-1] = d_j)
        std::vector<u64> ell;       // ell[0] = p-1, ell[j] = ell[j-1] / d_j
        std::vector<int> pcost;     // products of X^(ell[j]) by sliding-window exponentiation (0 if ell[j] <= 1)
        u64 g = 1;                  // primitive root mod p
        // d_(s+1) ... d_(j-1): blocks into which a block of stage s splits before stage j when its spectrum is spread
        double span(int s, int j) const {
            double D = 1;
            for (int i = s + 1; i <= j - 1; ++i) D *= (double)chain[(size_t)i - 1];
            return D;
        }
    };

    inline SpecField spec_field(const Field& F) {
        SpecField S;
        u64 x = F.p - 1;
        for (u64 q = 2; q * q <= x; ++q)
            while (x % q == 0) { S.chain.push_back(q); x /= q; }
        if (x > 1) S.chain.push_back(x);
        S.ell.push_back(F.p - 1);
        for (u64 d : S.chain) S.ell.push_back(S.ell.back() / d);
        for (u64 e : S.ell) S.pcost.push_back(e > 1 ? bl_pow_best(e, 4).products : 0);
        std::vector<u64> qs(S.chain);
        qs.erase(std::unique(qs.begin(), qs.end()), qs.end());
        for (u64 g = 2; g < F.p; ++g) {
            bool ok = true;
            for (u64 q : qs) if (F.pw(g, (F.p - 1) / q) == 1) { ok = false; break; }
            if (ok) { S.g = g; break; }
        }
        return S;
    }

    // Busy time per part of the algorithm, summed over the threads that process blocks concurrently.
    enum { SPT_TOWER, SPT_SPLIT, SPT_POWER, SPT_LOCAL, SPT_COUNT };
    struct SpecClock {
        std::atomic<long long> ns[SPT_COUNT];
        std::atomic<int> local_hk{ 0 }, local_kg{ 0 }, local_proj{ 0 };
        SpecClock() { for (auto& x : ns) x = 0; }
        double secs(int k) const { return 1e-9 * (double)ns[k].load(); }
    };
    struct SpecTimer {
        std::atomic<long long>& acc;
        std::chrono::steady_clock::time_point t0;
        SpecTimer(SpecClock& c, int k) : acc(c.ns[k]), t0(std::chrono::steady_clock::now()) {}
        ~SpecTimer() { acc += (long long)std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - t0).count(); }
    };

    typedef std::vector<std::pair<int, Mat>> SpecPowers;    // (j, X^(l_j)) carried for coming stages j

    struct SpecBlock {
        int v = 0;
        Mat X;                      // v x v restriction of A
        SpecPowers pw;              // stage powers already known (restrictions of A^(l_j))
        Mat W;                      // k x v basis in A_nz coordinates; empty = identity (root block)
        u64 mu = 1;                 // X^(l_{j-1}) = mu I
        long long elog = 0;         // log_g(mu); -1 if unknown (only direct stages need it)
        bool fin = false;           // final block: X = lambda I, or (Z not empty) finished by a local solver
        u64 lambda = 0;
        Mat Z;                      // local solver: eigenvectors W Z (v x v) with eigenvalues lams (one per column)
        std::vector<u32> lams;
    };

    inline SpecBlock spec_block(int v, Mat&& X, Mat&& W, u64 mu, long long elog, SpecPowers&& pw = SpecPowers()) {
        SpecBlock b;
        b.v = v;
        b.X = std::move(X);
        b.W = std::move(W);
        b.pw = std::move(pw);
        b.mu = mu;
        b.elog = elog;
        return b;
    }

    inline SpecBlock zero_block(int v, Mat&& W) {                  // part of ker A: final, eigenvalue 0
        SpecBlock b;
        b.v = v;
        b.W = std::move(W);
        b.fin = true;
        b.lambda = 0;
        return b;
    }

    inline Mat take_power(SpecPowers& pw, int j) {          // the carried X^(l_j), removed from the list (empty if none)
        for (size_t i = 0; i < pw.size(); ++i)
            if (pw[i].first == j) {
                Mat m = std::move(pw[i].second);
                pw.erase(pw.begin() + (std::ptrdiff_t)i);
                return m;
            }
        return Mat();
    }

    // Whether a block of about `est` rows at stage j will use its stage power X^(l_j): blocks that the cutoff or
    // Keller-Gehrig will finish do not (stage 1 is always the whole matrix).
    inline bool power_needed(const SpecField& SF, int j, double est) {
        if (j < 1 || j >(int)SF.chain.size() || SF.ell[(size_t)j] <= 1) return false;
        if (j == 1) return true;                                 // stage 1: only the whole matrix, never finished locally
        if (SF.chain[(size_t)j - 1] > (u64)SPECTRAL_D_DIR && g_spec.kg_min > 0 && est >= (double)g_spec.kg_min) return false;
        if (g_spec.cutoff > 0 && est < (double)g_spec.cutoff) return false;
        return true;
    }

    // Whether a part of size c split off at stage s (restriction cost: rcost multiply-adds now, at most c^3 / 3 more for
    // the splits before stage j) should carry A^(l_j), rather than exponentiate at stage j (pcost[j] products on
    // blocks of about c / D(s, j)).
    inline bool keep_power(const SpecField& SF, int s, int j, double c, double rcost) {
        const double D = SF.span(s, j);
        if (!power_needed(SF, j, c / D)) return false;
        return (double)SF.pcost[(size_t)j] * c * c * c / (D * D) > rcost + (D > 1.5 ? c * c * c / 3.0 : 0.0);
    }

    struct SpecCtx {
        const Field& F;
        Engine& E;
        const SpecField& SF;
        int k;                      // dimension of A_nz = rows of every block basis
        SpecClock& clk;
    };

    // For an RREF  M = M[:, pc] R  of a v x v matrix M that commutes with X (pc = pivot columns, fc = free
    // columns, RF = R[:, fc], r = |pc|, f = |fc|):
    //   ker M has the basis E with E[fc,:] = I, E[pc,:] = -RF,   and  X on ker M = X[fc,fc] - X[fc,pc] RF;
    //   im M  has the basis M[:, pc],                           and  X on im M  = X[pc,pc] + RF X[fc,pc].
    inline Mat restrict_ker(SpecCtx& C, const Mat& X, const std::vector<int>& pc, const std::vector<int>& fc, const Mat& RF) {
        Mat out = C.E.gather(X, Idx::list(fc), Idx::list(fc));
        if (!pc.empty() && !fc.empty()) {
            const Mat Xfp = C.E.gather(X, Idx::list(fc), Idx::list(pc));
            C.E.mul(Xfp, RF, out, 2);
        }
        return out;
    }

    inline Mat restrict_im(SpecCtx& C, const Mat& X, const std::vector<int>& pc, const std::vector<int>& fc, const Mat& RF) {
        Mat out = C.E.gather(X, Idx::list(pc), Idx::list(pc));
        if (!pc.empty() && !fc.empty()) {
            const Mat Xfp = C.E.gather(X, Idx::list(fc), Idx::list(pc));
            C.E.mul(RF, Xfp, out, 1);
        }
        return out;
    }

    // How many v x v stage powers a block may keep: the device memory left after the product planes and four
    // working matrices (any number on the CPU).
    inline long long power_room(SpecCtx& C, int v) {
        if (!C.E.gpu) return 64;
        const size_t bytes = (size_t)v * v * 4 + 1;
        const size_t avail = bl_dev_available();
        const size_t ws = std::min(g_bl_gemm_ws, avail / 2);
        const size_t reserve = ws + 4 * bytes;
        return avail > reserve ? (long long)((avail - reserve) / bytes) : 0;
    }

    // X^(l_s) by the tower X^(l_(m-1)) = X^(d_m), raised by d_(m-1), ..., d_(s+1) (addition chains). The intermediate powers
    // X^(l_j) (j > s) are kept in pw, at most `room` of them, the earliest stages first. exclusive (the whole-matrix tower,
    // one thread on the device): a kept power that neither this block (if it passes stages unsplit) nor its parts (about
    // v / (d_s D(s, j)) rows) will use (power_needed) is dropped when one chain over the exponents on both sides of it has
    // fewer products (estimated by the shortest chains), and so are the stages beyond `room`: those exponents are joined
    // into one chain. Otherwise (blocks in parallel) every stage has its own chain, with the working matrices of a sliding window.
    // A split drops those its parts will not need or can recompute more cheaply (keep_power), a block that passes a stage
    // unsplit keeps them all. prods (if set) gets the products; exclusive: see bl_matpow_dev.
    inline Mat block_tower(SpecCtx& C, const Mat& X, int s, SpecPowers& pw, long long room, bool exclusive = false, int* prods = nullptr) {
        const int m = (int)C.SF.chain.size();
        std::vector<char> keep((size_t)m + 1, 0);
        long long left = room;
        for (int j = s + 1; j < m && left > 0; ++j)
            if (C.SF.ell[(size_t)j] > 1) { keep[(size_t)j] = 1; --left; }
        // products of X^e by the path that will run (device chains or the CPU's sliding windows)
        const bool dev = C.E.gpu && g_bl_gpu_gemm_ok && X.r >= g_bl_policy.gemm, deep = X.r >= 4096;
        auto cost = [&](u64 e) { return e < 2 ? 0 : dev ? bl_chain_candidates(e, deep).front().C.products() : bl_pow_best(e, 4).products; };
        // whether a block of lo .. hi rows may use X^(l_j): power_needed holds on [cutoff, kg_min) (non-direct stage) or
        // from the cutoff on (direct), so at the smallest size of the range from the cutoff on
        auto needed = [&](int j, double lo, double hi) {
            const double x = g_spec.cutoff > 0 ? std::max(lo, (double)g_spec.cutoff) : lo;
            return x <= hi && power_needed(C.SF, j, x);
        };
        for (int j = s + 1; exclusive && j < m; ++j) {       // drop a kept power no block will use when one chain over
            if (!keep[(size_t)j]) continue;                  // both segments has fewer products than the two
            if (needed(j, (double)X.r / ((double)C.SF.chain[(size_t)s - 1] * C.SF.span(s, j)), (double)X.r)) continue;
            int lo = j - 1, hi = j + 1;                      // the neighbouring powers made: X^(l_hi) -> X^(l_j) -> X^(l_lo)
            while (lo > s && !keep[(size_t)lo]) --lo;
            while (hi < m && !keep[(size_t)hi]) ++hi;
            u64 e1 = 1, e2 = 1;                              // X^(l_j) = (X^(l_hi))^e1, X^(l_lo) = (X^(l_j))^e2
            for (int i = j; i < hi; ++i) e1 *= C.SF.chain[(size_t)i];
            for (int i = lo; i < j; ++i) e2 *= C.SF.chain[(size_t)i];
            if (cost(e1 * e2) < cost(e1) + cost(e2)) keep[(size_t)j] = 0;
        }
        Mat cur;                                                 // the last power made, X^(l_jl) (none yet: X)
        int jl = m, np = 0;
        u64 e = 1;
        for (int j = m - 1; j >= s; --j) {
            e *= C.SF.chain[(size_t)j];
            if (exclusive && j > s && !keep[(size_t)j]) continue;
            Mat next;
            np += C.E.pow(cur.empty() ? X : cur, e, next, exclusive);
            if (!cur.empty() && keep[(size_t)jl]) pw.emplace_back(jl, std::move(cur));
            cur = std::move(next);
            jl = j;
            e = 1;
        }
        if (prods) *prods = np;
        return cur;
    }

    // The carried powers restricted to ker M (part size f) and im M (part size r) of a split at stage s; each power is
    // released as soon as both parts are made (peak memory: one power more than the parts).
    inline void split_powers(SpecCtx& C, SpecPowers& pw, int s, const std::vector<int>& pc, const std::vector<int>& fc,
        const Mat& RF, SpecPowers& pker, SpecPowers& pim, bool want_im = true) {
        const double f = (double)fc.size(), r = (double)pc.size();
        for (auto& e : pw) {
            if (e.first <= s || e.second.empty()) continue;
            if (keep_power(C.SF, s, e.first, f, f * f * r)) pker.emplace_back(e.first, restrict_ker(C, e.second, pc, fc, RF));
            if (want_im && keep_power(C.SF, s, e.first, r, r * r * f)) pim.emplace_back(e.first, restrict_im(C, e.second, pc, fc, RF));
            e.second = Mat();
        }
        pw.clear();
    }

    // Basis of ker M in A_nz coordinates: W E = W[:, fc] - W[:, pc] RF   (W empty = identity: E itself).
    inline Mat basis_ker(SpecCtx& C, const Mat& W, int v, const std::vector<int>& pc, const std::vector<int>& fc, const Mat& RF) {
        const int f = (int)fc.size();
        if (W.empty()) {
            Mat E = C.E.zeros(v, f, RF.dv || (pc.empty() && C.E.gpu && (size_t)v * f >= (size_t)g_bl_policy.rref * g_bl_policy.rref));
            C.E.add_at(E, fc, 0, 1u);
            C.E.scatter_rows(E, pc, RF, true);
            return E;
        }
        Mat out = C.E.gather(W, Idx::range(0, C.k), Idx::list(fc));
        if (!pc.empty() && f > 0) {
            const Mat Wp = C.E.gather(W, Idx::range(0, C.k), Idx::list(pc));
            C.E.mul(Wp, RF, out, 2);
        }
        return out;
    }

    // Basis of im(Y - gamma I) in A_nz coordinates: W (Y - gamma I)[:, pc]   (W empty = identity).
    inline Mat basis_im(SpecCtx& C, const Mat& W, int v, const Mat& Y, u64 gam, const std::vector<int>& pc) {
        Mat Mp = C.E.gather(Y, Idx::range(0, v), Idx::list(pc));
        C.E.add_at(Mp, pc, 0, (u32)C.F.neg(gam));
        if (W.empty()) return Mp;
        return C.E.mul(W, Mp);
    }

    // Direct candidate evaluation (d <= d_dir): R_d(mu) = { g^(log(mu)/d + t (p-1)/d) : t < d }.
    // Each candidate is evaluated on the part of the space not yet assigned, which contains every remaining
    // eigenspace of Y: ker(Y - gamma I) becomes a new block, im(Y - gamma I) is what remains.
    // zeros (fold, stage 1): Y may also vanish on part of the space (ker A); that part is a final block of eigenvalue 0,
    // so the last candidate is evaluated too unless Y is already scalar on what remains.
    inline void direct_split(SpecCtx& C, SpecBlock& b, Mat Y, u64 d, int stage, std::vector<SpecBlock>& out, bool zeros = false) {
        const Field& F = C.F;
        if (b.elog < 0 || (u64)b.elog % d != 0)
            throw std::logic_error("Spectral: log(mu) unknown or not divisible by d at a direct stage");
        const u64 step = (F.p - 1) / d, base = (u64)b.elog / d;
        int v = b.v;
        Mat X = std::move(b.X), W = std::move(b.W);
        SpecPowers pw = std::move(b.pw);
        u32 ys = 0;
        if (C.E.is_scalar(Y, ys)) {                              // Y = gamma I: the block passes unchanged
            if (zeros && ys == 0) { out.push_back(zero_block(v, std::move(W))); return; }
            for (u64 t = 0; t < d; ++t) {
                const u64 e = base + t * step;
                if (F.pw(C.SF.g, e) == ys) {
                    out.push_back(spec_block(v, std::move(X), std::move(W), ys, (long long)e, std::move(pw)));
                    return;
                }
            }
            throw std::runtime_error("Spectral: X^(l_j) is not a d-th root of mu (A not diagonalizable over F_p?)");
        }
        for (u64 t = 0; t < d && v > 0; ++t) {
            const u64 e = base + t * step, gam = F.pw(C.SF.g, e);
            const bool lastc = (t + 1 == d);
            if (lastc && !zeros) {                               // what remains is the last candidate's eigenspace
                out.push_back(spec_block(v, std::move(X), std::move(W), gam, (long long)e, std::move(pw)));
                return;
            }
            if (lastc && t > 0) {                                // zeros: Y = gamma I or Y = 0 on what remains?
                u32 rs = 0;
                if (C.E.is_scalar(Y, rs)) {
                    if (rs == (u32)gam) out.push_back(spec_block(v, std::move(X), std::move(W), gam, (long long)e, std::move(pw)));
                    else if (rs == 0) out.push_back(zero_block(v, std::move(W)));
                    else throw std::runtime_error("Spectral: X^(l_1) has an eigenvalue other than 0, 1, -1 (A not diagonalizable over F_p?)");
                    return;
                }
            }
            Mat M = C.E.clone(Y);
            C.E.add_diag(M, (u32)F.neg(gam));
            std::vector<int> pc;
            const int r = C.E.rref(M, pc);
            if (r == v) {                                        // gamma is not an eigenvalue of Y
                if (lastc) { out.push_back(zero_block(v, std::move(W))); return; }   // zeros: the rest is ker A
                continue;
            }
            if (r == 0) {                                        // Y = gamma I on what remains
                out.push_back(spec_block(v, std::move(X), std::move(W), gam, (long long)e, std::move(pw)));
                return;
            }
            const std::vector<int> fc = complement(v, pc);
            const Mat RF = C.E.gather(M, Idx::range(0, r), Idx::list(fc));
            SpecPowers pker, pim;
            split_powers(C, pw, stage, pc, fc, RF, pker, pim, !lastc);
            out.push_back(spec_block(v - r, restrict_ker(C, X, pc, fc, RF), basis_ker(C, W, v, pc, fc, RF), gam, (long long)e,
                std::move(pker)));
            if (lastc) {                                         // zeros: the image of Y - gamma I is ker A
                out.push_back(zero_block(r, basis_im(C, W, v, Y, gam, pc)));
                return;
            }
            Mat Xr = restrict_im(C, X, pc, fc, RF);
            Mat Wr = basis_im(C, W, v, Y, gam, pc);
            pw = std::move(pim);
            if (t + 2 < d || zeros) Y = restrict_im(C, Y, pc, fc, RF);
            else Y = Mat();
            X = std::move(Xr);
            W = std::move(Wr);
            v = r;
        }
    }

    // Hessenberg-Krylov branch (d > d_dir): the baseline's pipeline on Y with the root filter gcd(f, x^d - mu).
    inline void hk_split(SpecCtx& C, SpecBlock& b, const Mat& Y, u64 d, bool last, int stage, std::vector<SpecBlock>& out) {
        const int v = b.v;
        u32 ys = 0;
        if (C.E.is_scalar(Y, ys)) {                              // Y = gamma I: the block passes unchanged
            SpecBlock c = spec_block(v, std::move(b.X), std::move(b.W), ys, -1, std::move(b.pw));
            if (last) { c.fin = true; c.lambda = ys; }
            out.push_back(std::move(c));
            return;
        }
        HkResult R;
        hk_eigen(C.E, Y, d, b.mu, R);
        const int nr = (int)R.roots.size();
        const int rows = b.W.empty() ? v : C.k;
        if (last) {                                  // l_m = 1, so Y = X: each eigenspace is a final scalar block
            Mat WZ = b.W.empty() ? std::move(R.Z) : C.E.mul(b.W, R.Z);
            if (WZ.dv) WZ.dp(); else WZ.hp();                    // residency fixed before the parallel gathers
            std::vector<SpecBlock> kids((size_t)nr);
            pfor(0, nr, 8, [&](int i) {
                SpecBlock& c = kids[(size_t)i];
                c.v = R.mult[(size_t)i];
                c.fin = true;
                c.lambda = R.roots[(size_t)i];
                c.W = C.E.gather(WZ, Idx::range(0, rows), Idx::range(R.offs[(size_t)i], c.v));
                });
            for (auto& c : kids) out.push_back(std::move(c));
            return;
        }
        // Not the last stage: give each eigenspace a basis with identity rows (RREF of its eigenvectors as rows),
        // then restrict X and extend the block basis with two products for all eigenspaces together.
        std::vector<std::vector<int>> P((size_t)nr);
        Mat Ball;
        bool simple = true;
        for (int m : R.mult) simple = simple && m == 1;
        if (simple) {                                            // one eigenvector each: scale its first nonzero to 1
            std::vector<int> piv;
            C.E.norm_cols(R.Z, piv);
            for (int i = 0; i < nr; ++i) {
                if (piv[(size_t)i] < 0) throw std::runtime_error("Spectral: zero eigenvector in the Hessenberg-Krylov branch");
                P[(size_t)i] = { piv[(size_t)i] };
            }
            Ball = std::move(R.Z);
        }
        else {
            const u32* Z = R.Z.hp();
            Ball = Mat::host(v, v, false);
            pfor(0, nr, 1, [&](int i) {
                const int dl = R.mult[(size_t)i], c0 = R.offs[(size_t)i];
                std::vector<u32> Mt((size_t)dl * v);                  // eigenvectors as rows
                for (int s = 0; s < dl; ++s)
                    for (int j = 0; j < v; ++j) Mt[(size_t)s * v + j] = Z[(size_t)j * v + c0 + s];
                if (rref_cpu(C.F, dl, v, Mt.data(), P[(size_t)i]) != dl)
                    throw std::runtime_error("Spectral: dependent eigenvectors in the Hessenberg-Krylov branch");
                for (int s = 0; s < dl; ++s)                          // column block i of Ball = Mt^T
                    for (int j = 0; j < v; ++j) Ball.h[(size_t)j * v + c0 + s] = Mt[(size_t)s * v + j];
                });
        }
        Mat XB = C.E.mul(b.X, Ball);                             // X restricted: rows P_i of column block i
        std::vector<std::pair<int, Mat>> PB;                      // carried powers, restricted the same way
        {
            double sum3 = 0;
            for (int m : R.mult) sum3 += (double)m * m * m;
            const double avg = (double)v / std::max(1, nr);
            for (auto& e : b.pw) {
                if (e.first <= stage || e.second.empty()) continue;
                const double D = C.SF.span(stage, e.first);
                if (power_needed(C.SF, e.first, avg / D) &&
                    (double)C.SF.pcost[(size_t)e.first] * sum3 / (D * D) > (double)v * v * v + (D > 1.5 ? sum3 / 3.0 : 0.0))
                    PB.emplace_back(e.first, C.E.mul(e.second, Ball));
            }
            b.pw.clear();
        }
        Mat WB = b.W.empty() ? std::move(Ball) : C.E.mul(b.W, Ball);
        if (XB.dv) XB.dp(); else XB.hp();
        if (WB.dv) WB.dp(); else WB.hp();
        for (auto& e : PB) { if (e.second.dv) e.second.dp(); else e.second.hp(); }
        std::vector<SpecBlock> kids((size_t)nr);
        pfor(0, nr, 8, [&](int i) {
            const int dl = R.mult[(size_t)i];
            SpecPowers pw;
            for (auto& e : PB) pw.emplace_back(e.first, C.E.gather(e.second, Idx::list(P[(size_t)i]), Idx::range(R.offs[(size_t)i], dl)));
            kids[(size_t)i] = spec_block(dl, C.E.gather(XB, Idx::list(P[(size_t)i]), Idx::range(R.offs[(size_t)i], dl)),
                C.E.gather(WB, Idx::range(0, rows), Idx::range(R.offs[(size_t)i], dl)), R.roots[(size_t)i], -1, std::move(pw));
            });
        for (auto& c : kids) out.push_back(std::move(c));
    }

    // Seed of the random vectors of a Keller-Gehrig solve inside the algorithm (deterministic, so that the CPU and
    // GPU runs give the same result).
    inline u64 spec_kg_seed(int v, int stage, u64 mu) {
        return kg_mix64(0x5eedULL ^ ((u64)(unsigned)v << 20) ^ ((u64)(unsigned)stage << 52) ^ (mu * 0x9E3779B97F4A7C15ULL)) | 1ULL;
    }

    // Finishes block b by one eigen-decomposition of X (Keller-Gehrig if kg, else Hessenberg-Krylov): a final block
    // whose eigenvectors W Z are formed in Phase 3, one eigenvalue per column.
    inline void local_finish(SpecCtx& C, SpecBlock& b, int stage, bool kg, std::vector<SpecBlock>& out) {
        SpecTimer tm(C.clk, SPT_LOCAL);
        SpecBlock f;
        f.v = b.v;
        f.W = std::move(b.W);
        f.fin = true;
        if (kg) {
            KgTimes kt;
            KgCtx kc{ C.E, C.F, kt };
            kc.seed = spec_kg_seed(b.v, stage, b.mu);
            kc.block = g_spec.local_bkg;
            kg_solve(kc, b.X, f.Z, f.lams);
            ++C.clk.local_kg;
            C.clk.local_proj += kt.block_levels;
        }
        else {
            HkResult R;
            hk_eigen(C.E, b.X, 0, 0, R);
            f.Z = std::move(R.Z);
            f.lams.assign((size_t)b.v, 0u);
            for (size_t i = 0; i + 1 < R.offs.size(); ++i)
                for (int s = R.offs[i]; s < R.offs[i + 1]; ++s) f.lams[(size_t)s] = R.roots[i];
            ++C.clk.local_hk;
        }
        if ((int)f.lams.size() != f.v || f.Z.r != f.v || f.Z.c != f.v) throw std::logic_error("Spectral: local solver output size");
        b.X = Mat();
        b.pw.clear();
        out.push_back(std::move(f));
    }

    // ---- Wide first split (g_spec.wide) ----
    // The factor chain with the primes of D first, so that the blocks of a D-way split continue at stage omega(D) + 1.
    inline SpecField spec_field_reordered(const Field& F, const SpecField& S, u64 D) {
        SpecField R;
        R.g = S.g;
        u64 x = D;
        std::vector<u64> rest;
        for (u64 q : S.chain) {
            if (x % q == 0) { R.chain.push_back(q); x /= q; }
            else rest.push_back(q);
        }
        if (x != 1) throw std::logic_error("Spectral: D does not divide p-1");
        R.chain.insert(R.chain.end(), rest.begin(), rest.end());
        R.ell.push_back(F.p - 1);
        for (u64 d : R.chain) R.ell.push_back(R.ell.back() / d);
        for (u64 e : R.ell) R.pcost.push_back(e > 1 ? bl_pow_best(e, 4).products : 0);
        return R;
    }

    inline int omega_of(const SpecField& S, u64 D) {           // number of prime factors of D (with multiplicity)
        int k = 0;
        for (u64 q : S.chain) if (D % q == 0) { D /= q; ++k; }
        return k;
    }

    // Columns c of the random block for a D-way split of n rows: the expected block size n / D with 25% and 16 columns
    // of slack, times 2^attempt (a retry after a saturated block takes the first doubling that can hold it, at most 8, if
    // its blocks fit in the device memory); at most n.
    inline int wide_width(int n, u64 D, int attempt) {
        const long long c = ((long long)std::ceil(1.25 * (double)n / (double)D) + 16) << attempt;
        return (int)std::min<long long>(n, c);
    }

    // Cost rule for the first split, in units of one n x n product (a fixed formula in n, p-1 and the chain lengths; its
    // constants were fitted once to the measured times of every divisor D on the experiment primes, n = 500 to 20000):
    //   binary split: the tower to (p-1)/2, and WIDE_BIN + WIDE_BIN_N / n for the binary descent beyond it;
    //   D-way split: the tower to (p-1)/D; (1 + WIDE_ELIM_N / n) / D for the restrictions (D products n_t x n x n_t) and
    //     the eliminations of the projections (D+1 of n x c, together about n^3 / D); D+1 thin products n x n x c, c/n each;
    //     and the fixed cost of a block, min(WIDE_BLOCK_MAX, WIDE_BLOCK_N / n) each.
    // A tower counts the products of the shortest addition chain for its exponent (bl_chain_candidates, the tier the device
    // tower uses), searched only for the three cheapest choices by bl_pow_best(e, 4) (never fewer products) and only when
    // the lower bound ceil(log2 e) could still beat the best of them. The pick does not depend on where the products run
    // (the CPU and device runs of the self-tests must agree); the binary tower is counted as one chain, which bounds
    // block_tower's from below. The constants come from device timings (on the CPU alone the rule is an estimate).
    // A divisor D needs n/D >= wide_block and (p-1)/D >= WIDE_KMIN values per class (with fewer, one repeated eigenvalue
    // fills a class far beyond the 25% slack of the block; the test generator, which maps a drawn 0 to 1, shows this).
    // Returns the cheapest D, or 0 if none beats the binary split.
    static const double WIDE_BIN = 4.0, WIDE_BIN_N = 32000.0, WIDE_ELIM_N = 160000.0, WIDE_BLOCK_MAX = 0.024, WIDE_BLOCK_N = 192.0;
    static const u64 WIDE_KMIN = 4;
    // pc: 0 = bl_pow_best(e, 4), 1 = the shortest chain, 2 = its lower bound ceil(log2 e)
    inline double wide_pc(u64 e, int n, int pc) {
        if (e < 2) return 0.0;
        if (pc == 2) { int b = 0; while ((1ULL << b) < e) ++b; return (double)b; }
        return pc ? (double)bl_chain_candidates(e, n >= 4096).front().C.products() : (double)bl_pow_best(e, 4).products;
    }
    inline double wide_cost(const Field& F, int n, u64 D, int pc) {
        const double N = (double)n;
        if (D <= 2) return wide_pc((F.p - 1) / 2, n, pc) + WIDE_BIN + WIDE_BIN_N / N;
        const double x = (double)wide_width(n, D, 0) / N;
        return wide_pc((F.p - 1) / D, n, pc) + (1.0 + WIDE_ELIM_N / N) / (double)D
            + (double)(D + 1) * (x + std::min(WIDE_BLOCK_MAX, WIDE_BLOCK_N / N));
    }
    inline u64 wide_choose(const Field& F, const SpecField& S, int n) {
        if (S.chain.empty() || n < 2) return 0;
        if (g_spec.wide > 1) return ((F.p - 1) % (u64)g_spec.wide == 0) ? (u64)g_spec.wide : 0;
        std::vector<u64> divs{ 1 };
        for (size_t i = 0; i < S.chain.size();) {
            const u64 q = S.chain[i];
            size_t j = i;
            while (j < S.chain.size() && S.chain[j] == q) ++j;
            const size_t base = divs.size();
            u64 qk = 1;
            for (size_t e = i; e < j; ++e) {
                qk *= q;
                for (size_t b = 0; b < base; ++b) divs.push_back(divs[b] * qk);
            }
            i = j;
        }
        if (g_spec.wide < 0) {                                    // self-tests: the most blocks allowed (many tiny blocks)
            u64 best = 0;
            for (u64 D : divs) if (D >= 3 && (double)n / (double)D >= (double)std::max(1, g_spec.wide_block)) best = std::max(best, D);
            return best;
        }
        std::vector<std::pair<double, u64>> cs{ { wide_cost(F, n, 2, 0), 0 } };   // (estimate, D); 0 = binary
        for (u64 D : divs)
            if (D >= 3 && (double)n / (double)D >= (double)std::max(1, g_spec.wide_block) && (F.p - 1) / D >= WIDE_KMIN)
                cs.emplace_back(wide_cost(F, n, D, 0), D);
        if (cs.size() == 1) return 0;
        std::stable_sort(cs.begin(), cs.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        double best = 0;
        u64 bestD = 0;
        for (size_t i = 0; i < cs.size(); ++i) {
            const u64 D = cs[i].second;
            const bool search = i == 0 || (i < 3 && wide_cost(F, n, D ? D : 2, 2) < best);
            const double cost = search ? wide_cost(F, n, D ? D : 2, 1) : cs[i].first;
            if (g_spec.rule_table) {
                if (search) printf("    n=%d D=%llu estimate %.2f, with the chains %.2f\n", n, (unsigned long long)D, cs[i].first, cost);
                else printf("    n=%d D=%llu estimate %.2f\n", n, (unsigned long long)D, cs[i].first);
            }
            if (search && (i == 0 || cost < best)) { best = cost; bestD = D; }
        }
        return bestD;
    }

    // X (rows x cols) = splitmix64(s + r rs + c cs) mod p: the wide split's random blocks on the device (the same values
    // as kg_mix64(...) % p on the host).
    __global__ void bl_spec_mixfill_kernel(unsigned* X, int rows, int cols, unsigned long long s, unsigned long long rs,
        unsigned long long cs, unsigned long long p, unsigned long long magic) {
        const size_t total = (size_t)rows * cols;
        for (size_t o = (size_t)blockIdx.x * blockDim.x + threadIdx.x; o < total; o += (size_t)gridDim.x * blockDim.x) {
            const size_t r = o / (size_t)cols, c = o % (size_t)cols;
            X[o] = (unsigned)bl_red64(bl_mix64(s + r * rs + c * cs), p, magic);
        }
    }
    __global__ void bl_spec_vsub_kernel(unsigned* C, const unsigned* A, const unsigned* B, size_t total, unsigned long long p) {
        for (size_t o = (size_t)blockIdx.x * blockDim.x + threadIdx.x; o < total; o += (size_t)gridDim.x * blockDim.x)
            C[o] = bl_dsub(A[o], B[o], p);
    }

    // D-way first split (D | p-1, w = g^((p-1)/D), Y = A^((p-1)/D)). Every eigenvalue g^e of A gives Y the eigenvalue
    // w^(e mod D), ker A gives 0, so Y is diagonalizable and its eigenspace for w^t is the image of
    // P_t = (1/D) sum_{i=1..D} w^(-t i) Y^i  (the sum from i = 1 annihilates ker A), and ker A is the image of I - Y^D.
    // For a random n x c block R: Z_i = Y^i R (D thin products), [P_t R]_t = one product with the D x D DFT matrix,
    // (I - Y^D) R = Z_0 - Z_D. The reduced row echelon form of (P_t R)^T gives the dimension n_t and a basis W_t with
    // identity rows Pt (its independent columns found first on a random sketch); X_t = (A W_t)[Pt, :] (one product A W). Las Vegas: sum n_t = n and no block
    // saturated (n_t = c < n), else retry with a new R (and doubled c after saturation); false after 4 attempts.
    // Each block t has X_t^((p-1)/D) = w^t I: a block of the scheme at stage omega(D) + 1 with mu = w^t, elog = t (p-1)/D.
    inline bool spectral_wide(SpecCtx& C, int n, const Mat& Af, u64 D, std::vector<SpecBlock>& blocks, SpectralTimes& T) {
        const Field& F = C.F;
        Engine& E = C.E;
        const u64 m = (F.p - 1) / D, w = F.pw(C.SF.g, m);
        const int Dp = (int)D + 1;
        Mat Y;
        {
            SpecTimer tm(C.clk, SPT_TOWER);
            if (m == 1) Y = E.clone(Af);
            else T.tower_products = E.pow(Af, m, Y, true);
        }
        SpecTimer tm(C.clk, SPT_SPLIT);
        std::vector<u32> fm((size_t)Dp * Dp, 0u);                 // rows t < D: w^(-t i) / D for i = 1..D; row D: e_0 - e_D
        {
            const u64 dinv = F.inv(D % F.p), winv = F.inv(w);
            for (int t = 0; t < (int)D; ++t) {
                const u64 step = F.pw(winv, (u64)t);
                u64 x = F.mul(dinv, step);
                for (int i = 1; i <= (int)D; ++i) { fm[(size_t)t * Dp + i] = (u32)x; x = F.mul(x, step); }
            }
            fm[(size_t)D * Dp] = 1u;
            fm[(size_t)D * Dp + D] = (u32)F.neg(1);
        }
        const Mat Fm = Mat::from(Dp, Dp, std::move(fm));
        bool saturated = false;
        int widen = 0, next_widen = 0;
        for (int attempt = 0; attempt < 4; ++attempt) {
            if (saturated) widen = next_widen;
            const int c = wide_width(n, D, widen);
            // A wider retry holds [Z; Q], then [Q; K], 2 (D+1) n c words, next to Y and A: if they do not fit in the device
            // memory, the binary split instead (the driver may otherwise page to system memory and slow every kernel down).
            if (widen > 0 && E.want_gemm(n, n, c)) {
                const size_t need = 2 * (size_t)Dp * (size_t)n * (size_t)c * sizeof(u32) + (Y.empty() ? (size_t)n * n * sizeof(u32) : 0)
                    + ((size_t)256 << 20);
                if (need > bl_dev_available()) break;
            }
            ++T.wide_attempts;
            const u64 rseed = kg_mix64(0x57D3ULL ^ ((u64)(unsigned)n << 24) ^ (D << 40) ^ (u64)(attempt + 1) * 0x9E3779B97F4A7C15ULL);
            if (Y.empty()) {                                      // released after an accepted attempt that a later step lost
                const auto ty = std::chrono::steady_clock::now();
                {
                    SpecTimer tm2(C.clk, SPT_TOWER);
                    if (m == 1) Y = E.clone(Af);
                    else T.tower_products += E.pow(Af, m, Y, true);
                }
                C.clk.ns[SPT_SPLIT] -= (long long)std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - ty).count();
            }
            auto tw = std::chrono::steady_clock::now();
            Mat Z;                                                // [R; Y R; ...; Y^D R], (D+1) n x c
            const size_t blk = (size_t)n * c;                     // R: entries kg_mix64(rseed + i) mod p (row-major)
            E.run(E.want_gemm(n, n, c), "wide products", [&] {
                BlGpuCtx& g = bl_gpu_ctx();
                Z = Mat::device(Dp * n, c);
                u32* z = Z.d.u();
                bl_spec_mixfill_kernel << <bl_grid(blk, 256), 256, 0, g.s >> > (z, n, c, rseed, (unsigned long long)c, 1ULL, F.p, F.magic);
                BL_CUDA_CHECK(cudaGetLastError());
                const u32* y = Y.dp();
                BlPresplit PS;                                    // Y's planes once for all D products
                const bool pre = bl_presplit_make(g, PS, n, n, y, (size_t)n, c, F.p);
                for (int i = 1; i <= (int)D; ++i) {
                    if (pre) bl_presplit_mul(g, PS, z + (size_t)(i - 1) * blk, (size_t)c, z + (size_t)i * blk, (size_t)c, F.magic);
                    else bl_gemm_dev(g, n, n, c, y, (size_t)n, z + (size_t)(i - 1) * blk, (size_t)c, z + (size_t)i * blk, (size_t)c, 0, F.p, F.magic);
                }
                bl_sync(g);
                }, [&] {
                    Z = Mat::host(Dp * n, c, false);
                    u32* z = Z.h.data();
                    tbb::parallel_for(tbb::blocked_range<size_t>(0, blk, 1 << 16), [&](const tbb::blocked_range<size_t>& br) {
                        for (size_t i = br.begin(); i != br.end(); ++i) z[i] = (u32)(kg_mix64(rseed + i) % F.p);
                        });
                    const u32* y = Y.hp();
                    for (int i = 1; i <= (int)D; ++i)
                        gemm(F.M, n, n, c, y, (size_t)n, z + (size_t)(i - 1) * blk, (size_t)c, z + (size_t)i * blk, (size_t)c, 0);
                    });
            T.w_thin += std::chrono::duration<double>(std::chrono::steady_clock::now() - tw).count();
            tw = std::chrono::steady_clock::now();
            Z.r = Dp;                                             // the same memory as (D+1) x (n c): one product with the DFT
            Z.c = (int)blk;
            Mat Q;
            if (Z.dv && E.gpu && g_bl_gpu_gemm_ok) {              // on the device: Q[t] = sum_{i=1..D} Fm[t, i] Z_i (t < D) by the
                try {                                             // CUDA-core kernel (inner length D), Q[D] = Z_0 - Z_D
                    BlGpuCtx& g = bl_gpu_ctx();
                    std::vector<u32> fd((size_t)D * D);
                    const u32* fh = Fm.hp();
                    for (int t = 0; t < (int)D; ++t) std::copy(fh + (size_t)t * Dp + 1, fh + (size_t)t * Dp + Dp, fd.begin() + (size_t)t * D);
                    BlDevMem dF;
                    dF.alloc(fd.size() * 4);
                    BL_CUDA_CHECK(cudaMemcpyAsync(dF.ptr, fd.data(), fd.size() * 4, cudaMemcpyHostToDevice, g.s));
                    Q = Mat::device(Dp, (int)blk);
                    const u32* z = Z.dp();
                    u32* q = Q.dw();
                    bl_gemm_cc(g, (int)D, (int)D, nullptr, (int)blk, dF.u(), (size_t)D, 0, z + blk, blk, nullptr, q, blk, 0, F.p, F.magic);
                    bl_spec_vsub_kernel << <bl_grid(blk, 256), 256, 0, g.s >> > (q + (size_t)D * blk, z, z + (size_t)D * blk, blk, F.p);
                    BL_CUDA_CHECK(cudaGetLastError());
                    bl_sync(g);
                    ++E.n_gpu;
                }
                catch (const bl_cuda_error& e) { bl_gpu_fail("DFT product", e); Q = Mat(); }
            }
            if (Q.empty()) Q = E.mul(Fm, Z);
            Z = Mat();
            Q.r = Dp * n;
            Q.c = c;
            if (Q.dv) Q.dp(); else Q.hp();                        // residency fixed before the parallel gathers
            T.w_dft += std::chrono::duration<double>(std::chrono::steady_clock::now() - tw).count();
            tw = std::chrono::steady_clock::now();
            std::vector<int> rk((size_t)Dp, 0);
            std::vector<std::vector<int>> pcs((size_t)Dp), sels((size_t)Dp);
            // Independent columns of P_t R from the small sketch H^T P_t R (H random n x (c+16): the same column
            // dependencies with high probability), so that the elimination over all n columns is of a full-rank block
            // (it stops after about n_t columns) instead of c rows of which only n_t are independent.
            // Batched over all blocks: K = Q^T read as c (D+1) x n has row (b, t) = column b of P_t R, so one product K H
            // gives every sketch, one gather of the selected rows gives every block's basis rows (stacked in block order:
            // W_all^T), and the blocks' row reductions run in place on row ranges of that one matrix.
            const int ch = c + 16;
            const u64 hseed = kg_mix64(0x5E7C4ULL ^ ((u64)(unsigned)n << 24) ^ (D << 40) ^ (u64)(attempt + 1) * 0xD1B54A32D192ED03ULL);
            Mat H;                                                // H[a, j] = kg_mix64(hseed + j n + a) mod p
            if (Q.dv && E.gpu && g_bl_gpu_ops_ok) {
                try {
                    BlGpuCtx& g = bl_gpu_ctx();
                    H = Mat::device(n, ch);
                    bl_spec_mixfill_kernel << <bl_grid((size_t)n * ch, 256), 256, 0, g.s >> > (H.dw(), n, ch, hseed, 1ULL, (unsigned long long)n, F.p, F.magic);
                    BL_CUDA_CHECK(cudaGetLastError());
                    bl_sync(g);
                }
                catch (const bl_cuda_error& e) { bl_gpu_fail("random block", e); H = Mat(); }
            }
            if (H.empty()) {
                std::vector<u32> hv((size_t)n * ch);
                tbb::parallel_for(0, n, [&](int a) {
                    for (int j = 0; j < ch; ++j) hv[(size_t)a * ch + j] = (u32)(kg_mix64(hseed + (size_t)j * n + a) % F.p);
                    });
                H = Mat::from(n, ch, std::move(hv));
            }
            Mat K = E.transpose(Q);                               // c x (D+1) n
            Q = Mat();
            K.r = c * Dp;                                         // the same memory as c (D+1) x n
            K.c = n;
            Mat KH = E.mul(K, H);                                 // c (D+1) x (c+16): row (b, t) = (H^T P_t R)[:, b]^T
            H = Mat();
            // Sketch ranks: G_t = (rows (b, t) of KH)^T, (c+16) x c, and its pivot columns. On the GPU when the sketch is
            // as large as the elimination policy asks (wide c), on the CPU otherwise or after a CUDA error. The pivot
            // columns of an echelon form are the first independent columns, so both give the same selection.
            bool sk_gpu = KH.dv && E.want_rref(c, ch);
            if (sk_gpu) {
                std::atomic<bool> skf{ false };
                tbb::parallel_for(0, Dp, [&](int t) {
                    if (skf) return;
                    try {
                        std::vector<int> rr((size_t)c);
                        for (int b = 0; b < c; ++b) rr[(size_t)b] = b * Dp + t;
                        Mat G = E.transpose(E.gather(KH, Idx::list(rr), Idx::range(0, ch)));
                        rk[(size_t)t] = bl_rref_dev(bl_gpu_ctx(), ch, c, G.dw(), sels[(size_t)t], F.p, F.magic);
                        ++E.n_gpu;
                    }
                    catch (const std::exception&) { skf = true; }
                    });
                sk_gpu = !skf;
            }
            if (!sk_gpu) {
                const u32* kh = KH.hp();
                tbb::parallel_for(0, Dp, [&](int t) {
                    std::vector<u32> g((size_t)ch * c);
                    for (int b = 0; b < c; ++b)
                        for (int j = 0; j < ch; ++j) g[(size_t)j * c + b] = kh[((size_t)b * Dp + t) * ch + j];
                    rk[(size_t)t] = rref_cpu(F, ch, c, g.data(), sels[(size_t)t]);
                    });
            }
            KH = Mat();
            int sum = 0;
            saturated = false;
            for (int t = 0; t < Dp; ++t) {
                sum += rk[(size_t)t];
                if (rk[(size_t)t] == c && c < n) saturated = true;
            }
            if (saturated) {
                // The largest saturated part has at least need = ceil((n - unsaturated ranks) / #saturated) rows (those
                // ranks are their part sizes with high probability): the next attempt takes the first doubling of the width
                // above it (at most 8 times the first width); if none is, the binary split at once.
                ++T.wide_sat;
                long long un = 0, ks = 0;
                for (int t = 0; t < Dp; ++t) { if (rk[(size_t)t] == c) ++ks; else un += rk[(size_t)t]; }
                const long long need = ((long long)n - un + ks - 1) / ks;
                next_widen = widen + 1;
                while (next_widen <= 3 && wide_width(n, D, next_widen) <= need && wide_width(n, D, next_widen) < n) ++next_widen;
                if (next_widen > 3) { T.w_basis += std::chrono::duration<double>(std::chrono::steady_clock::now() - tw).count(); break; }
            }
            if (saturated || sum != n) { T.w_basis += std::chrono::duration<double>(std::chrono::steady_clock::now() - tw).count(); continue; }
            Y = Mat();                                            // accepted: Y is needed again only if the attempt is repeated
            std::vector<int> off((size_t)Dp + 1, 0), rows;
            rows.reserve((size_t)n);
            for (int t = 0; t < Dp; ++t) {
                off[(size_t)t + 1] = off[(size_t)t] + rk[(size_t)t];
                for (int b : sels[(size_t)t]) rows.push_back(b * Dp + t);
            }
            Mat WT = E.gather(K, Idx::list(rows), Idx::range(0, n));   // n x n, block t: rows off_t .. off_t + n_t
            const bool kdev = K.dv;
            K = Mat();
            std::atomic<bool> lost{ false }, gfail{ false };
            std::vector<char> done((size_t)Dp, 0);
            // Blocks of at most BL_BRREF_R rows: one batched kernel for all of them (on the GPU, wherever WT is there)
            if (WT.dv && E.gpu && g_bl_gpu_rref_ok) {
                std::vector<int> bo, br, bt;
                for (int t = 0; t < Dp; ++t)
                    if (rk[(size_t)t] > 0 && rk[(size_t)t] <= BL_BRREF_R) { bo.push_back(off[(size_t)t]); br.push_back(rk[(size_t)t]); bt.push_back(t); }
                if (!bo.empty()) {
                    try {
                        BlGpuCtx& g = bl_gpu_ctx();
                        u32* wd = WT.dw();
                        BlDevMem dO, dR, dP, dK;
                        bl_upload_idx(g, dO, bo);
                        bl_upload_idx(g, dR, br);
                        dP.alloc((size_t)n * sizeof(int));
                        dK.alloc(bo.size() * sizeof(int));
                        bl_batch_rref_kernel << <(unsigned)bo.size(), 256, 0, g.s >> > (wd, n, dO.i(), dR.i(), dP.i(), dK.i(), F.p, F.magic);
                        BL_CUDA_CHECK(cudaGetLastError());
                        std::vector<int> hp((size_t)n), hk(bo.size());
                        BL_CUDA_CHECK(cudaMemcpyAsync(hp.data(), dP.ptr, (size_t)n * sizeof(int), cudaMemcpyDeviceToHost, g.s));
                        BL_CUDA_CHECK(cudaMemcpyAsync(hk.data(), dK.ptr, bo.size() * sizeof(int), cudaMemcpyDeviceToHost, g.s));
                        bl_sync(g);
                        ++E.n_gpu;
                        for (size_t q = 0; q < bo.size(); ++q) {
                            const int t = bt[q];
                            if (hk[q] != br[q]) { lost = true; continue; }
                            pcs[(size_t)t].assign(hp.begin() + bo[q], hp.begin() + bo[q] + br[q]);
                            done[(size_t)t] = 1;
                        }
                    }
                    catch (const std::exception&) { lost = true; }      // (the attempt is repeated; then the binary split)
                }
            }
            int rmax = 0;
            for (int t = 0; t < Dp; ++t) if (!done[(size_t)t]) rmax = std::max(rmax, rk[(size_t)t]);
            const bool grr = !lost && rmax > 0 && WT.dv && E.want_rref(rmax, n);
            u32* wd = grr ? WT.dw() : nullptr;
            if (grr)
                tbb::parallel_for(0, Dp, [&](int t) {
                    const int r = rk[(size_t)t];
                    if (r == 0 || done[(size_t)t] || gfail) return;
                    bool tch = false;
                    try { if (bl_rref_dev(bl_gpu_ctx(), r, n, wd + (size_t)off[(size_t)t] * n, pcs[(size_t)t], F.p, F.magic, nullptr, nullptr, &tch) != r) lost = true; }
                    catch (const std::exception&) { gfail = true; if (tch) lost = true; }   // partly reduced: attempt repeated
                    });
            if (!lost && rmax > 0 && (!grr || gfail)) {           // row reduction on the CPU (also after a CUDA error that
                u32* wh = WT.hw();                                // left the blocks reduced or untouched: same row spaces)
                tbb::parallel_for(0, Dp, [&](int t) {
                    const int r = rk[(size_t)t];
                    if (r == 0 || done[(size_t)t]) return;
                    pcs[(size_t)t].clear();
                    if (rref_cpu(F, r, n, wh + (size_t)off[(size_t)t] * n, pcs[(size_t)t]) != r) lost = true;
                    });
                if (kdev) WT.dp();                                // back where the following products run
            }
            T.w_basis += std::chrono::duration<double>(std::chrono::steady_clock::now() - tw).count();
            tw = std::chrono::steady_clock::now();
            if (lost) continue;
            // W_all^T: the basis rows of all blocks; W_all its transpose (columns: identity rows Pt in block t)
            Mat Wall = E.transpose(WT);
            WT = Mat();
            if (Wall.dv) Wall.dp(); else Wall.hp();               // residency fixed before the parallel gathers
            if (Af.dv) Af.dp(); else Af.hp();
            std::vector<SpecBlock> kids((size_t)Dp);
            tbb::parallel_for(0, Dp, [&](int t) {
                const int r = rk[(size_t)t];
                if (r == 0) return;
                Mat Wt = E.gather(Wall, Idx::range(0, n), Idx::range(off[(size_t)t], r));
                if (t == (int)D) { kids[(size_t)t] = zero_block(r, std::move(Wt)); return; }
                // X_t = (A W_t)[Pt, :] = A[Pt, :] W_t (W_t[Pt, :] = I): n n_t^2 per block, about n^3 / D in all
                Mat Xt = E.mul(E.gather(Af, Idx::list(pcs[(size_t)t]), Idx::range(0, n)), Wt);
                kids[(size_t)t] = spec_block(r, std::move(Xt), std::move(Wt), F.pw(w, (u64)t), (long long)((u64)t * m));
                });
            for (int t = 0; t < Dp; ++t) if (rk[(size_t)t] > 0) blocks.push_back(std::move(kids[(size_t)t]));
            T.w_restrict += std::chrono::duration<double>(std::chrono::steady_clock::now() - tw).count();
            T.wide_D = (int)D;
            T.wide_c = c;
            for (int t = 0; t < Dp; ++t) if (rk[(size_t)t] > 0) { ++T.wide_blocks; T.wide_max = std::max(T.wide_max, rk[(size_t)t]); }
            return true;
        }
        return false;
    }

    // Phase 2: refinement along the prime factors of p-1, from stage j0 on. Blocks of one stage are processed concurrently.
    inline void spectral_phase2(SpecCtx& C, std::vector<SpecBlock>&& start, int j0, std::vector<SpecBlock>& finals, SpectralTimes& T) {
        std::vector<SpecBlock> cur = std::move(start);
        const int m = (int)C.SF.chain.size();
        for (int j = j0; j <= m && !cur.empty(); ++j) {
            const u64 d = C.SF.chain[(size_t)j - 1], ell = C.SF.ell[(size_t)j];
            const bool last = (j == m), direct = (d <= (u64)SPECTRAL_D_DIR);
            std::vector<std::vector<SpecBlock>> res(cur.size());
            std::atomic<int> nsplit{ 0 }, nexp{ 0 };
            // direct stage with few blocks: the CPU threads would mostly idle in Hessenberg-Krylov solves, so the blocks the cutoff
            // finishes locally that have at least kg_min rows are finished by (block) Keller-Gehrig on the GPU instead
            const bool kg_here = 4 * (long long)cur.size() <= (long long)tbb::this_task_arena::max_concurrency();
            tbb::parallel_for(tbb::blocked_range<size_t>(0, cur.size(), 1), [&](const tbb::blocked_range<size_t>& br) {
                for (size_t i = br.begin(); i != br.end(); ++i) {
                    SpecBlock& b = cur[i];
                    u32 xs = 0;
                    if (b.v == 1 || C.E.is_scalar(b.X, xs)) {          // already diagonal
                        b.fin = true;
                        b.lambda = b.v == 1 ? b.X.hp()[0] : xs;
                        res[i].push_back(std::move(b));
                        continue;
                    }
                    const bool after1 = j >= 2;                         // stage 1 is always a split of the whole matrix
                    if (after1 && !direct && g_spec.kg_min > 0 && b.v >= g_spec.kg_min) { local_finish(C, b, j, true, res[i]); continue; }
                    if (after1 && direct && kg_here && g_spec.cutoff > 0 && b.v < g_spec.cutoff && b.v >= g_spec.kg_min) { local_finish(C, b, j, true, res[i]); continue; }
                    if (after1 && g_spec.cutoff > 0 && b.v < g_spec.cutoff) { local_finish(C, b, j, false, res[i]); continue; }
                    Mat Y = take_power(b.pw, j);
                    if (Y.empty()) {
                        if (ell == 1) Y = C.E.clone(b.X);
                        else {
                            SpecTimer tm(C.clk, SPT_POWER);
                            Y = block_tower(C, b.X, j, b.pw, power_room(C, b.v));
                            ++nexp;
                        }
                    }
                    {
                        SpecTimer tm(C.clk, SPT_SPLIT);
                        if (direct) direct_split(C, b, std::move(Y), d, j, res[i]);
                        else hk_split(C, b, Y, d, last, j, res[i]);
                    }
                    ++nsplit;
                }
                });
            std::vector<SpecBlock> next;
            for (auto& r : res)
                for (auto& c : r) {
                    if (c.fin) finals.push_back(std::move(c));
                    else next.push_back(std::move(c));
                }
            cur.swap(next);
            T.stages = j;
            if (direct) T.direct_splits += nsplit.load();
            else T.hk_splits += nsplit.load();
            if (ell > 1) T.block_powers += nexp.load();
        }
        for (auto& b : cur) {                                    // after the last stage X = mu I
            u32 xs = 0;
            if (!(b.v == 1 || C.E.is_scalar(b.X, xs)))
                throw std::runtime_error("Spectral: block not scalar after the last stage (A not diagonalizable over F_p?)");
            b.fin = true;
            b.lambda = b.v == 1 ? b.X.hp()[0] : xs;
            finals.push_back(std::move(b));
        }
    }

    // Phase 1 folded into stage 1: Y = A^(l_1) by the tower (later stage powers kept as they fit and will be needed),
    // then one direct split of Y into its eigenspaces for 1, -1 and 0 (the last one: final block of ker A).
    inline void spectral_phase1_fold(SpecCtx& C, int n, Mat&& Af, std::vector<SpecBlock>& blocks, int& carried, int& prods) {
        C.k = n;
        SpecPowers pw;
        Mat Y;
        prods = 0;
        {
            SpecTimer tm(C.clk, SPT_TOWER);
            if (C.SF.ell[1] == 1) Y = C.E.clone(Af);                          // p = 3: Y = A
            else Y = block_tower(C, Af, 1, pw, power_room(C, n), true, &prods);
        }
        carried = (int)pw.size();
        SpecBlock root = spec_block(n, std::move(Af), Mat(), 1, 0, std::move(pw));
        SpecTimer tm(C.clk, SPT_SPLIT);
        direct_split(C, root, std::move(Y), 2, 1, blocks, true);
    }

    // Eigenvector matrix W_all (k x k) of the final blocks, one column block each, and their eigenvalues.
    inline Mat spectral_assemble(SpecCtx& C, const std::vector<SpecBlock>& finals, std::vector<u32>& lam) {
        const int k = C.k;
        std::vector<int> c0(finals.size() + 1, 0);
        for (size_t b = 0; b < finals.size(); ++b) c0[b + 1] = c0[b] + finals[b].v;
        if (c0.back() != k) throw std::logic_error("Spectral: final blocks do not cover the space");
        lam.assign((size_t)k, 0u);
        bool dev = false;
        for (const auto& s : finals) dev = dev || s.W.dv || s.Z.dv;
        dev = dev && C.E.gpu && g_bl_gpu_ops_ok;
        Mat Wall = C.E.zeros(k, k, dev);
        for (size_t b = 0; b < finals.size(); ++b) {
            const SpecBlock& s = finals[b];
            if (!s.Z.empty()) {                                          // local solver: W Z
                if (s.W.empty()) C.E.copy_cols(Wall, c0[b], s.Z);
                else C.E.mul_into(s.W, s.Z, Wall, c0[b]);
                std::copy(s.lams.begin(), s.lams.end(), lam.begin() + c0[b]);
                continue;
            }
            if (s.W.empty()) C.E.add_diag(Wall, 1u);                     // the whole space is one final block
            else C.E.copy_cols(Wall, c0[b], s.W);
            std::fill(lam.begin() + c0[b], lam.begin() + c0[b + 1], (u32)s.lambda);
        }
        return Wall;
    }

} // namespace BL

inline void matrix_diagonalize_spectral(const vector<vector<long long>>& A, BlFlatOut& Out, SpectralTimes* times = nullptr) {
    using namespace BL;
    typedef std::chrono::steady_clock clk;
    auto secs = [](clk::time_point a, clk::time_point b) { return std::chrono::duration<double>(b - a).count(); };

    SpectralTimes tloc;
    SpectralTimes& T = times ? *times : tloc;
    T = SpectralTimes();
    const int n = (int)A.size();
    Out.clear();
    if (n == 0) return;
    for (int i = 0; i < n; ++i)
        if ((int)A[(size_t)i].size() != n) throw std::invalid_argument("Spectral: matrix is not square");
    if (MOD < 2 || MOD >= (1LL << 31)) throw std::invalid_argument("Spectral: MOD must be a prime below 2^31");

    const Field F((u64)MOD);
    const SpecField SF = spec_field(F);
    if (SF.chain.empty()) { matrix_diagonalize_baseline(A, Out, true); return; }   // p = 2: no stage (A^1 = A); Hessenberg-Krylov
    Engine E(F, true);
    SpecClock sc;
    const u64 Dw = g_spec.wide ? wide_choose(F, SF, n) : 0;           // wide first split (ker A is one of its parts)
    const SpecField SFw = Dw ? spec_field_reordered(F, SF, Dw) : SpecField();
    SpecCtx Cb{ F, E, SF, 0, sc }, Cw{ F, E, Dw ? SFw : SF, 0, sc };
    bool wide_ok = false;
    const clk::time_point t0 = clk::now();
    Mat Af = load_input(E, A, E.gpu && g_bl_gpu_gemm_ok && n >= g_bl_policy.gemm);
    const clk::time_point ti = clk::now();

    // ---- Phase 1 with stage 1: the zero eigenspace is one part of the first split ----
    std::vector<SpecBlock> blocks;
    int carried = 0;
    if (Dw) {
        Cw.k = n;
        wide_ok = spectral_wide(Cw, n, Af, Dw, blocks, T);
        if (!wide_ok) { T.wide_fail = 1; blocks.clear(); }
    }
    SpecCtx& C = wide_ok ? Cw : Cb;
    if (wide_ok) Af = Mat();
    else {
        spectral_phase1_fold(C, n, std::move(Af), blocks, carried, T.tower_products);
    }
    const clk::time_point t1 = clk::now();

    // ---- Phase 2: refinement along the prime factors of p-1 ----
    std::vector<SpecBlock> finals, start;
    for (auto& b : blocks) {
        if (b.fin) finals.push_back(std::move(b));
        else start.push_back(std::move(b));
    }
    blocks.clear();
    if (!start.empty()) spectral_phase2(C, std::move(start), wide_ok ? omega_of(SF, Dw) + 1 : 2, finals, T);
    const clk::time_point t2 = clk::now();

    // ---- Phase 3: S = W_all (the final blocks' bases), eigenvalues ----
    std::vector<u32> lam;
    Mat Sm = spectral_assemble(C, finals, lam);
    finals.clear();
    const clk::time_point ta = clk::now();
    emit_output(Out, n, Sm, lam);
    const clk::time_point t3 = clk::now();

    std::vector<u32> dl(lam);
    std::sort(dl.begin(), dl.end());
    T.distinct = (int)(std::unique(dl.begin(), dl.end()) - dl.begin());
    int rank = 0;
    for (u32 x : lam) rank += x ? 1 : 0;
    T.k = rank;
    T.carried = carried;
    T.phase1 = secs(t0, t1);
    T.phase2 = secs(t1, t2);
    T.phase3 = secs(t2, t3);
    T.total = secs(t0, t3);
    T.input = secs(t0, ti);
    T.tower = sc.secs(SPT_TOWER);
    T.split = sc.secs(SPT_SPLIT);
    T.powers = sc.secs(SPT_POWER);
    T.local = sc.secs(SPT_LOCAL);
    T.assemble = secs(t2, ta);
    T.output = secs(ta, t3);
    T.local_hk = sc.local_hk.load();
    T.local_kg = sc.local_kg.load();
    T.local_proj = sc.local_proj.load();
    T.gpu_calls = E.n_gpu.load();
    T.cpu_calls = E.n_cpu.load();
}


// ---- Self-tests and experiment (baseline and Spectral) ----

namespace BL {

    inline std::vector<u32> rand_matrix(const Field& F, int n, int zero_percent = 0) {
        std::vector<u32> M((size_t)n * n);
        for (auto& v : M) v = (zero_percent > 0 && (int)get_rand(100) < zero_percent) ? 0u : (u32)get_rand((long long)F.p);
        return M;
    }

    inline std::vector<u32> naive_mul(const Field& F, int n, const std::vector<u32>& A, const std::vector<u32>& B) {
        std::vector<u32> C((size_t)n * n);
        pfor(0, n, 4, [&](int i) {
            for (int j = 0; j < n; ++j) {
                u64 s = 0;
                for (int t = 0; t < n; ++t) s = F.add(s, F.mul(A[(size_t)i * n + t], B[(size_t)t * n + j]));
                C[(size_t)i * n + j] = (u32)s;
            }
            });
        return C;
    }

    // Gauss-Jordan on a copy; returns rank and (if full rank and inv != nullptr) the inverse.
    inline int gauss_cpu(const Field& F, int n, std::vector<u32> M, std::vector<u32>* inv) {
        std::vector<u32> I;
        if (inv) { I.assign((size_t)n * n, 0u); for (int i = 0; i < n; ++i) I[(size_t)i * n + i] = 1u; }
        int row = 0;
        for (int col = 0; col < n && row < n; ++col) {
            int pr = -1;
            for (int i = row; i < n; ++i) if (M[(size_t)i * n + col]) { pr = i; break; }
            if (pr < 0) continue;
            if (pr != row) {
                std::swap_ranges(M.begin() + (size_t)row * n, M.begin() + (size_t)(row + 1) * n, M.begin() + (size_t)pr * n);
                if (inv) std::swap_ranges(I.begin() + (size_t)row * n, I.begin() + (size_t)(row + 1) * n, I.begin() + (size_t)pr * n);
            }
            const u64 pi = F.inv(M[(size_t)row * n + col]);
            for (int j = 0; j < n; ++j) {
                M[(size_t)row * n + j] = (u32)F.mul(M[(size_t)row * n + j], pi);
                if (inv) I[(size_t)row * n + j] = (u32)F.mul(I[(size_t)row * n + j], pi);
            }
            for (int i = 0; i < n; ++i) {
                if (i == row) continue;
                const u64 f = M[(size_t)i * n + col];
                if (!f) continue;
                const u64 nf = F.p - f;
                for (int j = 0; j < n; ++j) {
                    M[(size_t)i * n + j] = (u32)F.red(M[(size_t)i * n + j] + nf * M[(size_t)row * n + j]);
                    if (inv) I[(size_t)i * n + j] = (u32)F.red(I[(size_t)i * n + j] + nf * I[(size_t)row * n + j]);
                }
            }
            ++row;
        }
        if (inv && row == n) *inv = I;
        return row;
    }

    inline vector<vector<long long>> to_ll(int n, const std::vector<u32>& M) {
        vector<vector<long long>> R((size_t)n, vector<long long>((size_t)n));
        for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) R[(size_t)i][(size_t)j] = (long long)M[(size_t)i * n + j];
        return R;
    }

    inline std::vector<u32> from_ll(const vector<vector<long long>>& A) {
        const int n = (int)A.size();
        std::vector<u32> M((size_t)n * n);
        for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) M[(size_t)i * n + j] = (u32)A[(size_t)i][(size_t)j];
        return M;
    }

    // A = S diag(eig) S^{-1} with a random invertible S (zero_percent of S's entries set to 0)
    inline vector<vector<long long>> make_diagonalizable(const Field& F, int n, const std::vector<u32>& eig, int zero_percent = 0) {
        std::vector<u32> S, Sinv;
        for (int tries = 0; ; ++tries) {
            S = rand_matrix(F, n, zero_percent);
            if (gauss_cpu(F, n, S, &Sinv) == n) break;
            if (tries > 200) { S.assign((size_t)n * n, 0u); for (int i = 0; i < n; ++i) S[(size_t)i * n + i] = 1u; Sinv = S; break; }
        }
        std::vector<u32> SD(S);
        for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) SD[(size_t)i * n + j] = (u32)F.mul(S[(size_t)i * n + j], eig[(size_t)j]);
        return to_ll(n, naive_mul(F, n, SD, Sinv));
    }

    // Exact check (self-tests): A S = S diag(lam), rank S = n.
    inline bool verify_cpu(const Field& F, const vector<vector<long long>>& A, const BlFlatOut& R, std::string& why) {
        const int n = (int)A.size();
        if (R.n != n || (int)R.lam.size() != n || (n > 0 && !R.S)) { why = "wrong output size"; return false; }
        const std::vector<u32> Am = from_ll(A), Sm(R.S.get(), R.S.get() + (size_t)n * n);
        const std::vector<u32> AS = naive_mul(F, n, Am, Sm);
        for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j)
            if ((u64)AS[(size_t)i * n + j] != F.mul(Sm[(size_t)i * n + j], (u64)R.lam[(size_t)j])) { why = "A*S != S*D"; return false; }
        if (gauss_cpu(F, n, Sm, nullptr) != n) { why = "S is singular"; return false; }
        return true;
    }

} // namespace BL

// Policy override for the self-tests: every primitive on the GPU (ALL_GPU) or on the CPU (ALL_CPU).
struct BlPolicyScope {
    enum Mode { ALL_CPU, ALL_GPU };
    BlGpuPolicy saved;
    explicit BlPolicyScope(Mode m) : saved(g_bl_policy) {
        const int never = std::numeric_limits<int>::max();
        if (m == ALL_GPU) { g_bl_policy.gemm = 1; g_bl_policy.rref = 1; g_bl_policy.hess = 3; }
        else { g_bl_policy.gemm = never; g_bl_policy.rref = never; g_bl_policy.hess = never; }
    }
    ~BlPolicyScope() { g_bl_policy = saved; }
};

static const char* const BL_TEST_KINDS[7] = { "random", "with zeros", "repeated", "diagonal", "zero", "scalar", "sparse S" };

// Diagonalizable test matrices: 0 random spectrum, 1 with zero eigenvalues, 2 repeated eigenvalues,
// 3 diagonal, 4 zero matrix, 5 scalar matrix, 6 random spectrum with a sparse eigenvector matrix.
inline vector<vector<long long>> bl_test_matrix(const BL::Field& F, int kind, int n) {
    using namespace BL;
    std::vector<u32> eig((size_t)n);
    const int pool = std::max(1, n / 10);
    std::vector<u32> pv((size_t)pool);
    for (auto& v : pv) v = (u32)get_rand((long long)F.p);
    for (int i = 0; i < n; ++i) {
        switch (kind) {
        case 1:  eig[(size_t)i] = (get_rand(3) == 0) ? 0u : (u32)get_rand((long long)F.p); break;
        case 2:
        case 3:  eig[(size_t)i] = pv[(size_t)get_rand(pool)]; break;
        case 4:  eig[(size_t)i] = 0u; break;
        case 5:  eig[(size_t)i] = pv[0]; break;
        default: eig[(size_t)i] = (u32)get_rand((long long)F.p); break;
        }
    }
    if (kind >= 3 && kind <= 5) {
        vector<vector<long long>> A((size_t)n, vector<long long>((size_t)n, 0));
        for (int i = 0; i < n; ++i) A[(size_t)i][(size_t)i] = eig[(size_t)i];
        return A;
    }
    return make_diagonalizable(F, n, eig, kind == 6 ? 85 : 0);
}

inline const char* bl_gemm_kind() {
    const int m = g_bl_tensor_mode.load();
    return m == 1 ? "INT8 tensor cores, NN" : m == 2 ? "INT8 tensor cores, TN" : m == 0 ? "CUDA-core kernel" : "not probed";
}

// GPU primitives against the CPU, bit for bit: products (both kernels, all modes, leading dimensions), power,
// row reduction, Hessenberg reduction, characteristic polynomial, eigenvectors, data operations. A primitive
// that fails is disabled on the GPU (for both methods). Returns true if all passed.
inline bool gpu_primitives_self_test() {
    using namespace BL;
    const Field F((u64)MOD);
    printf("\n[GPU self-test] MOD = %lld, %s, CPU kernels: %s\n", MOD, bl_gpu_name().c_str(), simd_name(simd_level()));
    BlGpuCtx& g = bl_gpu_ctx();
    if (!g.ok) {
        printf("  no CUDA stream: every primitive runs on the CPU\n");
        g_bl_gpu_gemm_ok = g_bl_gpu_rref_ok = g_bl_gpu_hk_ok = g_bl_gpu_ops_ok = false;
        return false;
    }
    auto rnd = [&](int rows, int cols, int zero_percent) {
        std::vector<u32> M((size_t)rows * cols);
        for (auto& v : M) v = ((int)get_rand(100) < zero_percent) ? 0u : (u32)get_rand((long long)F.p);
        return M;
        };
    auto up = [&](const std::vector<u32>& v) {
        BlDevMem d;
        d.alloc(std::max<size_t>(v.size(), 1) * 4);
        if (!v.empty()) BL_CUDA_CHECK(cudaMemcpyAsync(d.ptr, v.data(), v.size() * 4, cudaMemcpyHostToDevice, g.s));
        return d;
        };
    auto down = [&](const BlDevMem& d, size_t n) {
        std::vector<u32> v(n);
        if (n) BL_CUDA_CHECK(cudaMemcpyAsync(v.data(), d.ptr, n * 4, cudaMemcpyDeviceToHost, g.s));
        bl_sync(g);
        return v;
        };
    auto attempt = [&](const char* what, const std::function<bool()>& fn) {
        try { return fn(); }
        catch (const std::exception& e) { printf("  %s: exception: %s\n", what, e.what()); cudaGetLastError(); return false; }
        };

    // 1. products (CUDA-core kernel and every exact int8 plan, whole and in 16 x 16 tiles, modes, leading
    //    dimensions) and powers
    const bool gemm_ok = attempt("products", [&] {
        const int shapes[9][3] = { {1,1,1}, {17,33,9}, {64,64,64}, {65,65,66}, {130,77,201}, {300,256,300}, {5,700,3}, {128,512,128}, {40,64,500} };
        struct Restore { size_t ws = g_bl_gemm_ws; ~Restore() { g_bl_scheme_force = -1; g_bl_gemm_ws = ws; } } restore;
        for (int force = -1; force < BL_SCH_COUNT; ++force)
            for (int s = 0; s < 9; ++s) {
                const int m = shapes[s][0], k = shapes[s][1], n = shapes[s][2];
                g_bl_scheme_force = force;
                const BlGemmPlan P = bl_gemm_plan(F.p, bl_round16(k));
                if (force >= 0 && (P.scheme != force || k <= BL_CC_MAX_K)) continue;
                const int lda = k + s % 3, ldb = n + (s + 1) % 3, ldc = n + s % 2;
                std::vector<u32> A = rnd(m, lda, 20), B = rnd(k, ldb, 20), C0 = rnd(m, ldc, 0);
                if (s == 7) { std::fill(A.begin(), A.end(), (u32)(F.p - 1)); std::fill(B.begin(), B.end(), (u32)(F.p - 1)); }
                if (s == 5) { std::fill(A.begin(), A.end(), (u32)((F.p - 1) / 2)); std::fill(B.begin(), B.end(), (u32)((F.p + 1) / 2)); }
                for (int tiny = 0; tiny < 2; ++tiny) {
                    if (tiny && (k <= BL_CC_MAX_K || P.scheme < 0)) continue;
                    g_bl_gemm_ws = tiny ? (size_t)P.nin * bl_round16(k) * 32 + (size_t)P.nout * 4 * 256 : restore.ws;
                    for (int mode = 0; mode < 3; ++mode) {
                        std::vector<u32> Cc = C0;
                        gemm(F.M, m, k, n, A.data(), (size_t)lda, B.data(), (size_t)ldb, Cc.data(), (size_t)ldc, mode);
                        BlDevMem dA = up(A), dB = up(B), dC = up(C0);
                        bl_gemm_dev(g, m, k, n, dA.u(), (size_t)lda, dB.u(), (size_t)ldb, dC.u(), (size_t)ldc, mode, F.p, F.magic);
                        if (down(dC, C0.size()) != Cc) {
                            printf("  product mismatch: %d x %d x %d, mode %d, plan %s%s\n", m, k, n, mode,
                                P.scheme >= 0 ? bl_scheme_names[P.scheme] : "CUDA-core", tiny ? ", 16 x 16 tiles" : "");
                            return false;
                        }
                    }
                }
            }
        g_bl_scheme_force = -1;
        g_bl_gemm_ws = restore.ws;
        const int v = 96;
        const std::vector<u32> X = rnd(v, v, 0);
        const u64 exps[5] = { 2, 3, 77, (F.p - 1) / 2, F.p - 1 };
        for (int t = 0; t < 5; ++t) {
            if (exps[t] < 2) continue;
            std::vector<u32> Pc((size_t)v * v);
            matpow_cpu(F, v, X.data(), exps[t], Pc.data());
            BlDevMem dX = up(X), dP;
            dP.alloc((size_t)v * v * 4);
            struct RoomReset { ~RoomReset() { g_bl_pow_room = -1; } } rr;
            for (int room = -1; room <= 4; ++room) {                  // the default rule, then 0..4 working matrices
                g_bl_pow_room = room;
                for (int ex = 0; ex < 2; ++ex) {
                    bl_dev_set(g, dP.u(), v, v, (size_t)v, 0u);
                    bl_matpow_dev(g, v, dX.u(), exps[t], dP.u(), F.p, F.magic, ex == 1);
                    if (down(dP, Pc.size()) != Pc) return false;
                }
            }
            g_bl_pow_room = -1;
        }
        return true;
        });
    g_bl_gpu_gemm_ok = gemm_ok;
    printf("  modular product and power (%s; %s for 1024 x 1024): %s\n", bl_gemm_kind(), bl_plan_text(F.p, 1024).c_str(),
        gemm_ok ? "PASS" : "FAIL -> CPU products");

    // 2. reduced row echelon form
    const bool rref_ok = attempt("row reduction", [&] {
        std::vector<std::vector<u32>> mats;
        std::vector<std::pair<int, int>> dims;
        const std::vector<u32> L = rnd(200, 120, 0), R = rnd(120, 200, 0);
        std::vector<u32> low((size_t)200 * 200);
        matmul_rect_cpu(F, 200, 120, 200, L.data(), R.data(), low.data());
        mats.push_back(low);              dims.push_back({ 200, 200 });   // rank <= 120
        mats.push_back(rnd(150, 260, 0)); dims.push_back({ 150, 260 });
        mats.push_back(rnd(260, 150, 0)); dims.push_back({ 260, 150 });
        mats.push_back(rnd(90, 90, 100)); dims.push_back({ 90, 90 });     // zero
        mats.push_back(rnd(120, 120, 95)); dims.push_back({ 120, 120 });  // sparse
        mats.push_back(rnd(1, 500, 30));  dims.push_back({ 1, 500 });
        mats.push_back(rnd(70, 3, 40));   dims.push_back({ 70, 3 });
        for (size_t t = 0; t < mats.size(); ++t) {
            const int rows = dims[t].first, cols = dims[t].second;
            std::vector<u32> Mc = mats[t];
            std::vector<int> pg, pcc;
            const int rc = rref_cpu(F, rows, cols, Mc.data(), pcc);
            BlDevMem dM = up(mats[t]);
            const int rg = bl_rref_dev(g, rows, cols, dM.u(), pg, F.p, F.magic);
            if (rg != rc || pg != pcc || down(dM, Mc.size()) != Mc) return false;
        }
        return true;
        });
    g_bl_gpu_rref_ok = rref_ok;
    printf("  reduced row echelon form: %s\n", rref_ok ? "PASS" : "FAIL -> CPU eliminations");

    // 3. Hessenberg reduction, characteristic polynomials, eigenvectors (random, sparse, repeated eigenvalues)
    const bool hk_ok = attempt("Hessenberg-Krylov", [&] {
        const int sizes[4] = { 300, 200, 150, 130 };
        for (int t = 0; t < 4; ++t) {
            const int n = sizes[t];
            std::vector<u32> H0;
            if (t == 1) H0 = rnd(n, n, 90);
            else if (t == 2) {
                std::vector<u32> eig((size_t)n), pool(7);
                for (auto& x : pool) x = (u32)get_rand((long long)F.p);
                for (auto& x : eig) x = pool[(size_t)get_rand(7)];
                H0 = from_ll(make_diagonalizable(F, n, eig, 0));
            }
            else {
                std::vector<u32> eig((size_t)n);
                for (auto& x : eig) x = (u32)get_rand((long long)F.p);
                H0 = from_ll(make_diagonalizable(F, n, eig, 0));
            }
            std::vector<u32> Hc = H0, Qc((size_t)n * n);
            hessenberg_cpu(F, n, Hc.data(), Qc.data());
            BlDevMem dH = up(H0), dQ;
            dQ.alloc((size_t)n * n * 4);
            bl_hessenberg_dev(g, n, dH.u(), dQ.u(), F.p, F.magic);
            if (down(dH, Hc.size()) != Hc || down(dQ, Qc.size()) != Qc) return false;
            std::vector<u32> sub((size_t)n, 0u);
            for (int i = 1; i < n; ++i) sub[(size_t)i] = Hc[(size_t)i * n + i - 1];
            std::vector<int> b0, b1;
            hess_blocks(n, sub.data(), b0, b1);
            std::vector<Poly> fs;
            for (size_t j = 0; j < b0.size(); ++j) {
                const int m = b1[j] - b0[j];
                const Poly fc = charpoly_block_cpu(F, Hc.data(), (size_t)n, b0[j], m);
                std::vector<u32> hinv((size_t)m + 1, 0u);
                u64 s = 1;
                for (int k = 1; k < m; ++k) { hinv[(size_t)k] = (u32)F.inv(sub[(size_t)(b0[j] + k)]); s = F.mul(s, sub[(size_t)(b0[j] + k)]); }
                std::vector<u32> fg;
                bl_charpoly_dev(g, dH.u(), (size_t)n, b0[j], m, hinv, (u32)s, fg, F.p, F.magic);
                if (fg != fc) return false;
                fs.push_back(fc);
            }
            if (t == 1) continue;                                   // random sparse matrix: not diagonalizable in general
            std::vector<std::vector<u32>> roots;
            block_eigenvalues(F, fs, 0, 0, roots);
            std::vector<u32> lam;
            std::vector<int> seed;
            HkResult R;
            hk_columns(roots, lam, seed, R);
            std::vector<u32> Xc((size_t)n * lam.size());
            hess_eigvecs_cpu(F, n, Hc.data(), b0, b1, lam, seed, Xc.data());
            std::vector<u32> hinvn((size_t)n, 0u);
            for (int i = 1; i < n; ++i) if (sub[(size_t)i]) hinvn[(size_t)i] = (u32)F.neg(F.inv(sub[(size_t)i]));
            BlDevMem dX;
            dX.alloc(Xc.size() * 4);
            bl_eigvecs_dev(g, n, dH.u(), hinvn, b0, b1, lam, seed, dX.u(), F.p, F.magic);
            if (down(dX, Xc.size()) != Xc) return false;
        }
        return true;
        });
    g_bl_gpu_hk_ok = hk_ok;
    printf("  Hessenberg reduction, characteristic polynomial, eigenvectors: %s\n", hk_ok ? "PASS" : "FAIL -> CPU pipeline");

    // 4. data operations through the Engine (device) against the Engine on the CPU
    const bool ops_ok = attempt("data operations", [&] {
        Engine Eg(F, true), Ec(F, false);
        const int r = 70, c = 90;
        const std::vector<u32> A = rnd(r, c, 10);
        std::vector<int> ri, ci, rows;
        for (int i = 0; i < 40; ++i) ri.push_back((int)get_rand(r));
        for (int i = 0; i < 33; ++i) ci.push_back((int)get_rand(c));
        for (int i = 0; i < 25; ++i) rows.push_back(i * 2);
        auto both = [&](Engine& E, std::vector<u32>& out) {
            Mat M = Mat::from(r, c, std::vector<u32>(A));
            if (E.gpu) M.dw();
            Mat G1 = E.gather(M, Idx::list(ri), Idx::list(ci), false);
            Mat G2 = E.gather(M, Idx::range(3, 30), Idx::list(ci), true);
            Mat G3 = E.gather(M, Idx::list(ri), Idx::range(5, 20), false);
            E.add_diag(M, 12345u % (u32)F.p);
            E.add_at(M, rows, 7, (u32)(F.p - 1));
            Mat S = E.zeros(60, 33, E.gpu);
            E.scatter_rows(S, rows, G1, true);
            E.copy_cols(S, 2, G3);
            Mat Cl = E.clone(S);
            u32 sv = 0;
            const bool sc1 = E.is_scalar(G1, sv);
            Mat Id = E.zeros(9, 9, E.gpu);
            E.add_diag(Id, 5u % (u32)F.p);
            u32 sv2 = 0;
            const bool sc2 = E.is_scalar(Id, sv2);
            Mat Z = E.gather(M, Idx::range(0, r), Idx::range(0, 30), false);
            Mat Tr = E.transpose(G2);
            std::vector<int> piv;
            E.norm_cols(Z, piv);
            out.clear();
            for (const Mat* x : { &M, &G1, &G2, &G3, &S, &Cl, &Z, &Tr }) { const u32* h = x->hp(); out.insert(out.end(), h, h + x->size()); }
            out.push_back(sc1); out.push_back(sv); out.push_back(sc2); out.push_back(sv2);
            for (int q : piv) out.push_back((u32)q);
            };
        std::vector<u32> og, oc;
        both(Eg, og);
        both(Ec, oc);
        return og == oc;
        });
    g_bl_gpu_ops_ok = ops_ok;
    printf("  gathers, scatters, elementwise operations: %s\n", ops_ok ? "PASS" : "FAIL -> CPU data operations");
    return gemm_ok && rref_ok && hk_ok && ops_ok;
}

// One self-test run of a method fn(R) on A with every primitive on the CPU (gpu = 0) or on the GPU (gpu = 1; only
// primitives that passed gpu_primitives_self_test() run there), exact verification.
template <class Fn>
inline bool bl_test_run(const BL::Field& F, const vector<vector<long long>>& A, int gpu, BlFlatOut& R, Fn fn, std::string& why) {
    BlPolicyScope scope(gpu ? BlPolicyScope::ALL_GPU : BlPolicyScope::ALL_CPU);
    try { fn(R); return BL::verify_cpu(F, A, R, why); }
    catch (const std::exception& e) { why = e.what(); return false; }
}

// Baseline (method 0), Keller-Gehrig (1) and block Keller-Gehrig (2) on every kind of test matrix, on the CPU and on the GPU
// (the two results may differ: pivot rows of the row reductions are chosen differently; both are verified). Block
// Keller-Gehrig gets one more size, 600, so that its row reduction runs on the GPU too, and five more parts, the first,
// third and fourth with the block size of the rule whatever --bkg-s says:
//  - small fields with n >= p: every eigenvalue repeated (quotient levels; projector levels for quotients with the
//    eigenvalues known, at n = 1000 in F_2 and F_3 with blocks of 576 and 393 vectors eliminated on the GPU, the width
//    from which that path is taken lowered from BL_KG_WIDE to 256 for this part), Krylov dimensions r >= p (det P(x) at
//    every point of F_p) and, in the tiniest fields, random blocks that are not generic (drawn again);
//  - the same up to n = 600 with block size 1: every level by the classic method (its projector levels in small fields);
//  - random blocks forced to count as not generic: BL_BKG_TRIES - 1 of them (drawn again until the last try succeeds)
//    and BL_BKG_TRIES (the classic level), with the counters checked;
//  - a projector block for known eigenvalues forced to count as not exact (F_3, n = 400): block levels follow, until a
//    later quotient is a projector level again, with the counters checked.
//  - a projector block taken on the GPU in chunks (as when it does not fit whole in the device memory): the same
//    eigenvectors as the whole block on the GPU and on the CPU (F_3, n = 400).
inline bool method_self_test(int method) {
    using namespace BL;
    const char* name = method == 0 ? "Baseline" : method == 1 ? "Keller-Gehrig" : "Block Keller-Gehrig";
    printf("\n[%s self-test] MOD = %lld\n", name, MOD);
    int fails = 0, runs = 0, deflated = 0, blocks = 0, fallbacks = 0, redraws = 0, all_points = 0, proj = 0, misses = 0,
        wide = 0;
    auto check = [&](const Field& F, int kind, int n) {
        const vector<vector<long long>> A = bl_test_matrix(F, kind, n);
        for (int gpu = 0; gpu < 2; ++gpu) {
            ++runs;
            BlFlatOut R;
            KgTimes T;
            std::string why;
            const bool ok = bl_test_run(F, A, gpu, R, [&](BlFlatOut& r) {
                if (method == 0) matrix_diagonalize_baseline(A, r, gpu == 1);
                else if (method == 1) matrix_diagonalize_kg(A, r, gpu == 1, &T);
                else matrix_diagonalize_bkg(A, r, gpu == 1, &T);
                }, why);
            if (T.levels > 1) ++deflated;
            if (T.block_levels > 0) ++blocks;
            proj += T.block_levels;
            misses += T.block_misses;
            wide += T.wide;
            fallbacks += T.fallbacks;
            redraws += T.redraws;
            all_points += T.all_points;
            if (!ok) {
                ++fails;
                printf("  FAIL: %s mode, p=%llu, %s, n=%d: %s\n", gpu ? "GPU" : "CPU", (unsigned long long)F.p, BL_TEST_KINDS[kind], n, why.c_str());
            }
        }
        };
    {
        const Field F((u64)MOD);
        const int ns[8] = { 1, 2, 3, 5, 17, 64, 150, 600 };
        const int nn = method == 2 ? 8 : 7;
        for (int kind = 0; kind < 7; ++kind)
            for (int ni = 0; ni < nn; ++ni) check(F, kind, ns[ni]);
    }
    if (method == 2) {
        printf("  Diagonalization checks: %d/%d passed (%d with quotient levels; %d levels with det P at all points of F_p;\n"
            "  %d projector levels, %d projector blocks not used; %d random blocks drawn again; %d levels by the classic\n"
            "  method)\n", runs - fails, runs, deflated, all_points, proj, misses, redraws, fallbacks);
        // (n = 4 at p = 3 and n = 16, 32 at p = 17: Krylov matrices without a spare block column, where a non-generic
        // block has probability of order 1/p)
        struct SmallField { long long p; int ns[6]; };
        const SmallField small[5] = { { 2, { 5, 17, 64, 150, 1000, 0 } }, { 3, { 4, 5, 17, 64, 150, 1000 } },
            { 17, { 16, 17, 32, 64, 150, 0 } }, { 257, { 300, 600, 0, 0, 0, 0 } }, { 769, { 1000, 0, 0, 0, 0, 0 } } };
        const long long saved = MOD;
        auto small_fields = [&](const char* title, int nmax) {
            const int f0 = fails, r0 = runs, d0 = deflated, a0 = all_points, b0 = proj, m0 = misses, e0 = wide, w0 = redraws,
                c0 = fallbacks;
            try {
                for (const SmallField& sf : small) {
                    MOD = sf.p;
                    const Field F((u64)MOD);
                    for (int kind = 0; kind < 7; ++kind)
                        for (int n : sf.ns) if (n > 0 && n <= nmax) check(F, kind, n);
                }
            }
            catch (...) { MOD = saved; throw; }
            MOD = saved;
            printf("  %s: %d/%d passed\n  (%d with quotient levels; %d levels with det P at all points of F_p; %d projector levels,\n"
                "  %d of them with GPU eliminations of wide blocks; %d projector blocks not used; %d random blocks drawn again;\n"
                "  %d levels by the classic method)\n",
                title, (runs - r0) - (fails - f0), runs - r0, deflated - d0, all_points - a0, proj - b0, wide - e0, misses - m0,
                redraws - w0, fallbacks - c0);
            };
        struct BlockSizeScope { int saved = g_bkg_s; ~BlockSizeScope() { g_bkg_s = saved; } };
        struct WideScope { int saved = g_kg_test_wide; ~WideScope() { g_kg_test_wide = saved; } };
        {
            BlockSizeScope bs;
            WideScope ws;
            g_bkg_s = 0;                                         // the block size rule
            g_kg_test_wide = 256;                                // F_3 too (blocks of 393 vectors, three eigenvalues)
            small_fields("Small fields with n >= p (p = 2, 3, 17, 257, 769; n up to 1000)", 1000);
        }
        {
            BlockSizeScope bs;
            g_bkg_s = 1;                                         // block size 1: every level by the classic method
            small_fields("The same with block size 1 (classic levels; n up to 600)", 600);
        }
        BlockSizeScope bs;
        g_bkg_s = 0;
        // Random blocks forced to count as not generic, on matrices that one block level solves, in a large field (where
        // a random block fails with negligible probability, so that the counters are exact)
        int forced_ok = 0, forced_runs = 0;
        try {
            MOD = 2147483579;
            const Field F((u64)MOD);
            for (int n : { 64, 600 })
                for (int forced : { BL_BKG_TRIES - 1, BL_BKG_TRIES }) {
                    const vector<vector<long long>> A = bl_test_matrix(F, 0, n);
                    for (int gpu = 0; gpu < 2; ++gpu) {
                        ++runs;
                        ++forced_runs;
                        BlFlatOut R;
                        KgTimes T;
                        std::string why;
                        g_bkg_test_nongeneric = forced;
                        const bool ok = bl_test_run(F, A, gpu, R, [&](BlFlatOut& r) { matrix_diagonalize_bkg(A, r, gpu == 1, &T); }, why);
                        g_bkg_test_nongeneric = 0;
                        if (ok && T.redraws == BL_BKG_TRIES - 1 && T.fallbacks == (forced == BL_BKG_TRIES ? 1 : 0)) ++forced_ok;
                        else {
                            ++fails;
                            printf("  FAIL: %s mode, n=%d, %d blocks forced not generic: %s (redraws %d, classic levels %d)\n",
                                gpu ? "GPU" : "CPU", n, forced, ok ? "wrong counters" : why.c_str(), T.redraws, T.fallbacks);
                        }
                    }
                }
        }
        catch (...) { MOD = saved; g_bkg_test_nongeneric = 0; throw; }
        MOD = saved;
        printf("  Random blocks forced not generic (p = 2147483579, n = 64, 600; %d: drawn again, %d: the classic level): %d/%d passed\n",
            BL_BKG_TRIES - 1, BL_BKG_TRIES, forced_ok, forced_runs);
        // A projector block for the known eigenvalues of a quotient forced to count as not exact, in F_3 at n = 400 (block
        // level, quotient with the 3 eigenvalues known): the next block level runs instead, and its quotient is again a
        // projector level (exactly one block not used, at least one projector level)
        int inexact_ok = 0, inexact_runs = 0;
        try {
            MOD = 3;
            const Field F((u64)MOD);
            const vector<vector<long long>> A = bl_test_matrix(F, 0, 400);
            for (int gpu = 0; gpu < 2; ++gpu) {
                ++runs;
                ++inexact_runs;
                BlFlatOut R;
                KgTimes T;
                std::string why;
                g_bkg_test_inexact = 1;
                const bool ok = bl_test_run(F, A, gpu, R, [&](BlFlatOut& r) { matrix_diagonalize_bkg(A, r, gpu == 1, &T); }, why);
                const bool spent = g_bkg_test_inexact.load() == 0;
                g_bkg_test_inexact = 0;
                if (ok && spent && T.block_misses == 1 && T.block_levels >= 1) ++inexact_ok;
                else {
                    ++fails;
                    printf("  FAIL: %s mode, p=3, n=400, a projector block forced not exact: %s (blocks not used %d, projector levels %d)\n",
                        gpu ? "GPU" : "CPU", ok ? "wrong counters" : why.c_str(), T.block_misses, T.block_levels);
                }
            }
        }
        catch (...) { MOD = saved; g_bkg_test_inexact = 0; throw; }
        MOD = saved;
        printf("  A projector block forced not exact (p = 3, n = 400; block levels instead): %d/%d passed\n", inexact_ok, inexact_runs);
        // A projector block taken on the GPU in chunks of 50 vectors (as when it does not fit whole in the device memory)
        // gives the same eigenvectors as the whole block on the GPU and on the CPU: p = 3, n = 400, the eigenvalues 0, 1,
        // 2 (a block of 184 vectors; seeded, as inside the Spectral algorithm)
        int chunk_ok = 0, chunk_runs = 0;
        try {
            struct ChunkScope { int saved = g_kg_test_chunk; ~ChunkScope() { g_kg_test_chunk = saved; } } chs;
            MOD = 3;
            const Field F((u64)MOD);
            const vector<vector<long long>> A = bl_test_matrix(F, 0, 400);
            const std::vector<u32> lv = { 0u, 1u, 2u }, mu = { 0u, 2u, 0u, 1u };   // x^3 - x over F_3
            const std::vector<u32> dinv = kg_dinv(F, mu, lv);
            std::vector<u32> W0, l0;
            int w0 = -1;
            for (int k = 0; k < 3; ++k) {                        // the CPU, the GPU whole, the GPU in chunks
                const bool dev = k > 0;
                Engine E(F, dev);
                if (dev && !E.gpu) break;
                KgTimes T;
                KgCtx Cx{ E, F, T };
                Cx.seed = 0x5EEDULL;
                g_kg_test_chunk = k == 2 ? 50 : 0;
                const Mat M = load_input(E, A, dev);
                Mat Wk;
                std::vector<u32> lk;
                ++runs;
                ++chunk_runs;
                const bool ok = kg_block_eigvecs(Cx, dev, M, mu, lv, dinv, Wk, lk);
                const u32* wp = Wk.hp();
                const std::vector<u32> wv(wp, wp + Wk.size());
                if (k == 0) { W0 = wv; l0 = lk; w0 = Wk.c; }
                if (ok && Wk.c > 0 && Wk.c == w0 && wv == W0 && lk == l0 && T.chunked == (k == 2 ? 1 : 0)) ++chunk_ok;
                else {
                    ++fails;
                    printf("  FAIL: p=3, n=400, a projector block %s: not the eigenvectors of the CPU (exact %d, %d columns, chunked %d)\n",
                        k == 0 ? "on the CPU" : k == 1 ? "on the GPU" : "in chunks on the GPU", (int)ok, Wk.c, T.chunked);
                }
            }
        }
        catch (...) { MOD = saved; throw; }
        MOD = saved;
        printf("  A projector block in chunks of 50 vectors on the GPU (p = 3, n = 400): the same as whole and on the CPU: %d/%d\n",
            chunk_ok, chunk_runs);
    }
    else if (method == 1)
        printf("  Diagonalization checks: %d/%d passed (%d with quotient levels, %d with vector blocks)\n", runs - fails, runs, deflated, blocks);
    else printf("  Diagonalization checks: %d/%d passed\n", runs - fails, runs);
    printf("[%s self-test] %s\n", name, fails ? "SOME CHECKS FAILED" : "ALL PASSED");
    return fails == 0;
}

// Spectral implementation switches used by the self-tests (fields: cutoff, kg_min, local_bkg, wide, wide_block): the
// defaults; the full descent (every stage on every block) with the wide and with the binary first split; small
// thresholds (direct stages after stage 1, Keller-Gehrig and Hessenberg-Krylov finishes and the Hessenberg-Krylov branch
// all occur on small matrices); classic Keller-Gehrig; wide splits on small matrices.
struct SpecTestConfig { const char* name; SpecConfig c; };
static const SpecTestConfig BL_SPEC_TEST_CONFIGS[8] = {
    { "default", SpecConfig() }, { "descent", { 0, 0 } }, { "descent-binary", { 0, 0, true, 0 } }, { "small", { 12, 24 } },
    { "classic-kg", { 12, 24, false } }, { "wide", { 1000, 500, true, 1, 4 } }, { "wide-small", { 6, 10, true, 1, 2 } },
    { "wide-max", { 6, 10, true, -1, 1 } } };   // the largest D with n/D >= 1: up to about n blocks (batched elimination)
struct SpecConfigScope {
    SpecConfig saved;
    explicit SpecConfigScope(const SpecConfig& c) : saved(g_spec) { g_spec = c; }
    ~SpecConfigScope() { g_spec = saved; }
};

// Full Spectral diagonalizations with exact verification, once with every primitive on the CPU and once with every
// primitive on the GPU; both results must be identical.
inline bool spectral_self_test() {
    using namespace BL;
    printf("\n[Spectral self-test] MOD = %lld\n", MOD);
    int fails = 0, runs = 0, same = 0, local_kg = 0, local_proj = 0;
    auto check = [&](const Field& F, const SpecTestConfig& tc, int kind, int n) {
        const vector<vector<long long>> A = bl_test_matrix(F, kind, n);
        BlFlatOut R[2];
        bool ok[2] = { false, false };
        for (int gpu = 0; gpu < 2; ++gpu) {
            ++runs;
            std::string why;
            SpectralTimes T;
            ok[gpu] = bl_test_run(F, A, gpu, R[gpu], [&](BlFlatOut& r) { matrix_diagonalize_spectral(A, r, &T); }, why);
            local_kg += T.local_kg;
            local_proj += T.local_proj;
            if (!ok[gpu]) {
                ++fails;
                printf("  FAIL: %s mode, p=%llu, %s, %s, n=%d: %s\n", gpu ? "GPU" : "CPU", (unsigned long long)F.p, tc.name, BL_TEST_KINDS[kind], n, why.c_str());
            }
        }
        if (ok[0] && ok[1]) {
            if (R[0].lam == R[1].lam && std::equal(R[0].S.get(), R[0].S.get() + (size_t)n * n, R[1].S.get())) ++same;
            else printf("  MISMATCH: GPU and CPU results differ (p=%llu, %s, %s, n=%d)\n", (unsigned long long)F.p, tc.name, BL_TEST_KINDS[kind], n);
        }
        };
    {
        const Field F((u64)MOD);
        const int ns[7] = { 1, 2, 3, 5, 17, 64, 150 };
        for (const SpecTestConfig& tc : BL_SPEC_TEST_CONFIGS) {
            SpecConfigScope cs(tc.c);
            for (int kind = 0; kind < 7; ++kind)
                for (int n : ns) check(F, tc, kind, n);
        }
    }
    // Small primes with n > p (every eigenvalue repeated): every configuration at p = 257, n = 300; and blocks finished by
    // (block) Keller-Gehrig (cutoff 1000, from 24 rows), each group of cases checked to reach it:
    //  - at p = 257 (n = 600) and p = 17 (n = 300), primes with only direct stages, the blocks of the binary first split,
    //    finished so when there are few of them (at most one per 4 threads: run in an arena of at least 8 threads, so
    //    that this holds on any machine): at p = 257 blocks of about 300 rows with Krylov dimensions r >= p (det P at
    //    every point of F_p), at p = 17 blocks of about 140 rows with 8 eigenvalues of multiplicity about 18 (projector
    //    levels);
    //  - at p = 23 (n = 300; 22 = 2 * 11: the stage d = 11 is not direct and finishes its blocks by Keller-Gehrig on any
    //    machine), blocks of about 140 rows with 11 eigenvalues of multiplicity about 13, by block Keller-Gehrig (r >= p,
    //    projector levels) and by the classic method (its projector levels).
    const long long saved = MOD;
    const SpecTestConfig local = { "local-bkg", { 1000, 24, true, 0 } }, local_classic = { "local-kg", { 1000, 24, false, 0 } };
    int reach[3] = { 0, 0, 0 };                                  // local Keller-Gehrig solves of each group of cases
    try {
        MOD = 257;
        {
            const Field F((u64)MOD);
            for (const SpecTestConfig& tc : BL_SPEC_TEST_CONFIGS) {
                SpecConfigScope cs(tc.c);
                for (int kind = 0; kind < 7; ++kind) check(F, tc, kind, 300);
            }
        }
        int k0 = local_kg;
        tbb::task_arena arena(std::max(8, tbb::this_task_arena::max_concurrency()));
        arena.execute([&] {
            SpecConfigScope cs(local.c);
            const long long cases[2][2] = { { 257, 600 }, { 17, 300 } };
            for (const auto& pn : cases) {
                MOD = pn[0];
                const Field F((u64)MOD);
                for (int kind = 0; kind < 7; ++kind) check(F, local, kind, (int)pn[1]);
            }
            });
        reach[0] = local_kg - k0;
        MOD = 23;
        const Field F((u64)MOD);
        int g = 1;
        for (const SpecTestConfig* tc : { &local, &local_classic }) {
            SpecConfigScope cs(tc->c);
            k0 = local_kg;
            for (int kind = 0; kind < 7; ++kind) check(F, *tc, kind, 300);
            reach[g++] = local_kg - k0;
        }
    }
    catch (...) { MOD = saved; throw; }
    MOD = saved;
    printf("  Diagonalization checks: %d/%d passed; GPU result == CPU result: %d/%d (configurations: default, descent,\n"
        "  descent-binary, small, classic-kg, wide, wide-small, wide-max; n = 300 at p = 257; blocks finished by block\n"
        "  Keller-Gehrig: n = 600 at p = 257 and n = 300 at p = 17, %d solves; n = 300 at p = 23, %d solves; by the classic\n"
        "  method: n = 300 at p = 23, %d solves); local Keller-Gehrig solves %d, projector levels in them %d\n",
        runs - fails, runs, same, runs / 2, reach[0], reach[1], reach[2], local_kg, local_proj);
    const bool reached = reach[0] > 0 && reach[1] > 0 && reach[2] > 0;
    if (!reached) printf("  FAIL: a group of cases for local Keller-Gehrig solves did not reach them\n");
    const bool all = (fails == 0) && (2 * same == runs) && reached;
    printf("[Spectral self-test] %s\n", all ? "ALL PASSED" : "SOME CHECKS FAILED");
    return all;
}

// Exact check of S^{-1} A S = diag(lam) that does not rely on the code being timed: Freivalds' test A (S r) = S (lam r)
// on the CPU for random vectors r (a wrong S passes a round with probability <= 1/p, rounds are added until
// p^rounds >= 2^40); rank S = n by elimination.
inline void bl_verify(const vector<vector<long long>>& A, const BlFlatOut& O) {
    using namespace BL;
    const int n = (int)A.size();
    if (O.n != n || (int)O.lam.size() != n || (n > 0 && !O.S)) throw std::runtime_error("wrong output size");
    const Field F((u64)MOD);
    auto matvec = [&](bool isA, const std::vector<u32>& x) {
        std::vector<u32> y((size_t)n);
        pfor(0, n, 16, [&](int i) {
            u64 s = 0;
            if (isA) { const long long* row = A[(size_t)i].data(); for (int j = 0; j < n; ++j) s = F.acc(s, (u64)row[j] * x[(size_t)j]); }
            else { const unsigned* row = O.S.get() + (size_t)i * n; for (int j = 0; j < n; ++j) s = F.acc(s, (u64)row[j] * x[(size_t)j]); }
            y[(size_t)i] = (u32)F.red(s);
            });
        return y;
        };
    int rounds = 1;
    for (double w = (double)F.p; w < 1099511627776.0; w *= (double)F.p) ++rounds;
    for (int t = 0; t < rounds; ++t) {
        std::vector<u32> r((size_t)n);
        for (auto& x : r) x = (u32)get_rand((long long)F.p);
        const std::vector<u32> lhs = matvec(true, matvec(false, r));
        for (int i = 0; i < n; ++i) r[(size_t)i] = (u32)F.mul(r[(size_t)i], O.lam[(size_t)i]);
        if (matvec(false, r) != lhs) throw std::runtime_error("A*S != S*D");
    }
    Engine E(F, true);
    Mat M = Mat::from(n, n, std::vector<u32>(O.S.get(), O.S.get() + (size_t)n * n));
    std::vector<int> pc;
    if (E.rref(M, pc) != n) throw std::runtime_error("S is singular");
}

// ---- Experiment harness ----
#ifdef _WIN32
#define BL_MKDIR(path) _mkdir(path)
#else
#define BL_MKDIR(path) mkdir(path, 0755)
#endif

// fopen without the MSVC deprecation error (C4996 under /sdl)
inline FILE* bl_fopen(const char* path, const char* mode) {
#ifdef _MSC_VER
    FILE* f = nullptr;
    return fopen_s(&f, path, mode) == 0 ? f : nullptr;
#else
    return fopen(path, mode);
#endif
}

// =====================================================================================================
//  EXPERIMENT  --  Spectral vs the baselines on identical matrices (no arguments: the configuration in main)
//    Spectral, Base-GPU, KG-GPU, BKG-GPU: GPU allowed; g_bl_policy decides per primitive (the same rule for all)
//    Base-CPU: the baseline on the CPU only (all TBB threads, or cfg.cpu_threads), for N < cfg.base_cpu_limit
//  One untimed warm-up run of every method first. Timed: the call matrix_diagonalize_*(A, R, ...) (input upload,
//  the algorithm, the output step into R). Not timed: generating A, verifying the result (bl_verify), emptying the
//  device memory pool between runs, the optional cool-down gate (--cool: wait before each run until the GPU is back
//  near its idle temperature and power, so that runs do not inherit the previous run's heat under the power cap; then,
//  after the generation, a short spin until the SM clock is back at load level, so that no run starts at idle clock).
//  The GPU state (temperature, SM clock, power, free memory) at the start and end of every timed run is in _runs.csv.
//  Times: medians over cfg.trials in the report (.txt, .csv), every run in _runs.csv.
//  Output: experiment_BASELINE_results_<MOD>[_t<threads>].txt / .csv / _runs.csv
//
//  Test matrices: A = S D S^{-1}, D = the eigenvalues (random nonzero; --distinct: k distinct values), S = F4 F3 F2 F1
//  a product of four random block-unit-triangular factors [I X; 0 I], [I 0; Y I] (blocks of N/2), so no inversion is
//  needed: A starts as D and each factor is applied as A <- F A F^{-1} by two half-size products (the shared modular
//  GEMM, on the GPU when available). X and Y entries: splitmix64 of (seed, factor, index) mod p, the same on both sides.
// =====================================================================================================
__host__ __device__ inline unsigned long long bl_mix64(unsigned long long z) {
    z += 0x9E3779B97F4A7C15ULL;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
__global__ void bl_rand_kernel(unsigned* X, size_t total, unsigned long long seed, unsigned long long p, unsigned long long magic) {
    for (size_t o = (size_t)blockIdx.x * blockDim.x + threadIdx.x; o < total; o += (size_t)gridDim.x * blockDim.x)
        X[o] = (unsigned)bl_red64(bl_mix64(seed ^ ((unsigned long long)o * 0xD1B54A32D192ED03ULL)), p, magic);
}

// A (N x N, row-major) <- F A F^{-1} for the four factors, on the GPU (device pointer) or the CPU.
inline void bl_gen_similarity(const BL::Field& F, int N, unsigned* A, unsigned* X, unsigned long long seed, bool dev) {
    const int h1 = N / 2, h2 = N - h1;
    const size_t n = (size_t)N;
    for (int f = 0; f < 4; ++f) {
        const bool upper = (f % 2) == 0;                        // [I X; 0 I] (X: h1 x h2) or [I 0; Y I] (Y: h2 x h1)
        const int a = upper ? h1 : h2, b = upper ? h2 : h1;
        const unsigned long long sd = bl_mix64(seed + (unsigned long long)f);
        if (dev) {
            BlGpuCtx& g = bl_gpu_ctx();
            bl_rand_kernel << <bl_grid((size_t)a * b, 256), 256, 0, g.s >> > (X, (size_t)a * b, sd, F.p, F.magic);
            BL_CUDA_CHECK(cudaGetLastError());
            if (upper) {
                bl_gemm_dev(g, h1, h2, N, X, (size_t)h2, A + (size_t)h1 * n, n, A, n, 1, F.p, F.magic);       // top rows += X A_bottom
                bl_gemm_dev(g, N, h1, h2, A, n, X, (size_t)h2, A + h1, n, 2, F.p, F.magic);                   // right cols -= A_left X
            }
            else {
                bl_gemm_dev(g, h2, h1, N, X, (size_t)h1, A, n, A + (size_t)h1 * n, n, 1, F.p, F.magic);       // bottom rows += Y A_top
                bl_gemm_dev(g, N, h2, h1, A + h1, n, X, (size_t)h1, A, n, 2, F.p, F.magic);                   // left cols -= A_right Y
            }
            bl_sync(g);
        }
        else {
            BL::pfor(0, a, 16, [&](int i) {
                for (int j = 0; j < b; ++j) {
                    const unsigned long long o = (unsigned long long)i * b + j;
                    X[o] = (unsigned)bl_red64(bl_mix64(sd ^ (o * 0xD1B54A32D192ED03ULL)), F.p, F.magic);
                }
                });
            if (upper) {
                BL::gemm(F.M, h1, h2, N, X, (size_t)h2, A + (size_t)h1 * n, n, A, n, 1);
                BL::gemm(F.M, N, h1, h2, A, n, X, (size_t)h2, A + h1, n, 2);
            }
            else {
                BL::gemm(F.M, h2, h1, N, X, (size_t)h1, A, n, A + (size_t)h1 * n, n, 1);
                BL::gemm(F.M, N, h2, h1, A + h1, n, X, (size_t)h1, A, n, 2);
            }
        }
    }
}

// Spectrum with few distinct eigenvalues (--distinct k | --distinct N/x): k distinct nonzero eigenvalues drawn uniformly
// without repetition (k capped by N and p - 1), multiplicities balanced (each floor(N/k) or floor(N/k) + 1), the diagonal
// shuffled; A = S diag S^{-1} as for every test matrix.
static int g_gen_k = 0, g_gen_div = 0;
inline string gen_spectrum_text() {
    if (!g_gen_k && !g_gen_div) return "random, nonzero";
    return string("k = ") + (g_gen_div ? "N/" + to_string(g_gen_div) : to_string(g_gen_k)) + " distinct nonzero eigenvalues, balanced";
}
inline std::vector<BL::u32> gen_few_distinct(int N, long long mod) {
    using namespace BL;
    int k = g_gen_div ? std::max(1, N / g_gen_div) : g_gen_k;
    k = (int)std::max(1LL, std::min<long long>({ (long long)k, (long long)N, mod - 1 }));
    std::vector<u32> val;                                         // k distinct values
    if ((long long)k * 4 >= mod - 1) {                            // dense draw: a shuffled prefix of all values
        std::vector<u32> all;
        for (long long v = 1; v < mod; ++v) all.push_back((u32)v);
        for (int i = 0; i < k; ++i) std::swap(all[(size_t)i], all[(size_t)(i + get_rand((long long)all.size() - i))]);
        val.assign(all.begin(), all.begin() + k);
    }
    else {
        std::unordered_set<u32> seen;
        while ((int)val.size() < k) {
            const u32 v = (u32)(1 + get_rand(mod - 1));
            if (seen.insert(v).second) val.push_back(v);
        }
    }
    std::vector<u32> diag;
    diag.reserve((size_t)N);
    for (int i = 0; i < k; ++i) diag.insert(diag.end(), (size_t)(N / k + (i < N % k ? 1 : 0)), val[(size_t)i]);
    for (int i = N - 1; i > 0; --i) std::swap(diag[(size_t)i], diag[(size_t)get_rand(i + 1)]);
    return diag;
}

inline vector<vector<long long>> generate_test_matrix(int N, long long mod) {
    using namespace BL;
    const Field F((u64)mod);
    std::vector<u32> diag((size_t)std::max(N, 0));
    if (g_gen_k || g_gen_div) diag = gen_few_distinct(N, mod);
    else for (int i = 0; i < N; ++i) { u32 v = (u32)get_rand(mod); if (v == 0u) v = 1u; diag[(size_t)i] = v; }
    const unsigned long long seed = ((unsigned long long)get_rand(1LL << 30) << 30) ^ (unsigned long long)get_rand(1LL << 30);
    const size_t nn = (size_t)N * N;
    std::vector<u32> Ah;
    bool done = false;
    if (N >= 64 && bl_gpu_ctx().ok && g_bl_gpu_gemm_ok) {
        try {
            BlGpuCtx& g = bl_gpu_ctx();
            BlDevMem dA, dX;
            dA.alloc(nn * 4);
            dX.alloc((size_t)(N / 2) * (N - N / 2) * 4 + 4);
            bl_dev_set(g, dA.u(), N, N, (size_t)N, 0u);
            BL_CUDA_CHECK(cudaMemcpy2DAsync(dA.u(), ((size_t)N + 1) * 4, diag.data(), 4, 4, (size_t)N, cudaMemcpyHostToDevice, g.s));
            bl_gen_similarity(F, N, dA.u(), dX.u(), seed, true);
            u32* pin = (u32*)bl_pinned(nn * 4);
            Ah.resize(nn);
            BL_CUDA_CHECK(cudaMemcpyAsync(pin ? pin : Ah.data(), dA.ptr, nn * 4, cudaMemcpyDeviceToHost, g.s));
            bl_sync(g);
            if (pin) std::copy(pin, pin + nn, Ah.begin());
            done = true;
        }
        catch (const bl_cuda_error& e) { bl_gpu_fail("test-matrix generation", e); }
    }
    if (!done) {
        Ah.assign(nn, 0u);
        for (int i = 0; i < N; ++i) Ah[(size_t)i * N + i] = diag[(size_t)i];
        std::vector<u32> X((size_t)(N / 2) * (N - N / 2) + 1);
        bl_gen_similarity(F, N, Ah.data(), X.data(), seed, false);
    }
    vector<vector<long long>> A((size_t)N, vector<long long>((size_t)N));
    pfor(0, N, 16, [&](int i) {
        const u32* src = Ah.data() + (size_t)i * N;
        long long* d = A[(size_t)i].data();
        for (int j = 0; j < N; ++j) d[j] = (long long)src[j];
        });
    return A;
}

enum { EXM_SPEC, EXM_BG, EXM_KG, EXM_BKG, EXM_BC, EXM_COUNT };
static const char* const EXM_NAME[EXM_COUNT] = { "Spectral", "Base-GPU", "KG-GPU", "BKG-GPU", "Base-CPU" };
static const char* const EXM_ID[EXM_COUNT] = { "spectral", "base_gpu", "kg_gpu", "bkg_gpu", "base_cpu" };
static const char* const EXM_OPT[EXM_COUNT] = { "spectral", "base", "kg", "bkg", "basecpu" };   // --methods
static const char EXM_TAG[EXM_COUNT] = { 'S', 'B', 'K', 'X', 'C' };
static const int EXM_PHASES[EXM_COUNT] = { 3, 5, 5, 5, 5 };

struct ExperimentConfig {
    vector<int> N_values = { 500, 1000, 2000, 4000, 8000, 16000 };
    int  trials = 5;
    int  cpu_threads = 0;            // 0 = all hardware threads
    bool run[EXM_COUNT] = { true, true, true, true, true };   // methods (EXM_*)
    int  base_cpu_limit = 5000;      // Base-CPU only for N below this
    string out_dir;                  // non-empty: result files go to this folder (created if needed)
    unsigned long long seed = 0;     // test matrices: 0 = clock-seeded; else matrix (N, trial) is the same in every run
    bool isolate = false;            // one pass per method over the same (seeded) matrices, instead of all methods
    // back to back on each matrix; needs a seed (chosen if 0)
    double cool = -1;                // >= 0: cool-down gate before every timed run, until the GPU is within this many degrees
    // C of its temperature at the start of the process and its power draw is near idle (see ex_cool_gate)
    double cool_max = 180;           // the gate's maximum wait (s)
    bool runs(int mi, int N) const { return run[mi] && !(mi == EXM_BC && N >= base_cpu_limit); }
};

static const int EX_SDET = 7;        // Spectral details: input, tower, split, powers, local, assemble, output
static const int EX_INFO = 15;       // counters, see ExRun::info

struct ExRun {                       // one timed run
    double total = 0, ph[5] = { 0, 0, 0, 0, 0 };
    double det[EX_SDET] = { 0, 0, 0, 0, 0, 0, 0 };
    double wd[4] = { 0, 0, 0, 0 };   // Spectral wide split: thin products, DFT, bases, restriction
    double outs = 0;                 // output step (S and the eigenvalues)
    double gen = 0, verify = 0;      // generation of A and verification (outside the timed region)
    int attempt = 1;                 // attempt that succeeded (1 = first)
    double gate = 0;                 // cool-down wait before the run (s, outside the timed region); -1: gate timed out
    double warm = 0;                 // clock warm-up after the gate and the generation (s, outside the timed region)
    double gs[2][4] = { { -1, -1, -1, -1 }, { -1, -1, -1, -1 } };   // GPU at the start / end of the timed run: temperature C,
    // SM clock MHz, power W, free device memory GB (-1: not read)
    int gpu_calls = 0, cpu_calls = 0, distinct = -1;
    bool gpu_hess = false;
    int info[EX_INFO] = {};   // Spectral: carried powers, block towers, local HK, local KG, wide D, wide c, tower products, splits at
    // direct / other stages, wide attempts, saturated attempts, wide failed, blocks after the wide split, largest block,
    // projector levels in the local Keller-Gehrig solves;
    // KG: levels, block levels (BKG: fallbacks to the classic level), squarings, (BKG) block size, (BKG) redrawn blocks,
    // (BKG) levels with det P at every point of F_p, (BKG) projector levels
};

struct ExSeries {                    // all runs of one method at one N
    vector<double> total, ph[5], det[EX_SDET], wd[4], outs, verify, gen;
    int runs = 0, gpu_hess = 0;
    long long gpu_calls = 0, cpu_calls = 0, info[EX_INFO] = {};
    void add(const ExRun& r) {
        total.push_back(r.total);
        for (int i = 0; i < 5; ++i) ph[i].push_back(r.ph[i]);
        for (int i = 0; i < EX_SDET; ++i) det[i].push_back(r.det[i]);
        for (int i = 0; i < 4; ++i) wd[i].push_back(r.wd[i]);
        outs.push_back(r.outs);
        verify.push_back(r.verify);
        gen.push_back(r.gen);
        ++runs;
        gpu_hess += r.gpu_hess ? 1 : 0;
        gpu_calls += r.gpu_calls;
        cpu_calls += r.cpu_calls;
        for (int i = 0; i < EX_INFO; ++i) info[i] += r.info[i];
    }
};

// Runs method mi once on A into R (timed); R is not verified here.
inline void ex_solve(int mi, const vector<vector<long long>>& A, BlFlatOut& R, ExRun& out) {
    typedef std::chrono::steady_clock clk;
    const clk::time_point s0 = clk::now();
    if (mi == EXM_SPEC) {
        SpectralTimes t;
        matrix_diagonalize_spectral(A, R, &t);
        out.ph[0] = t.phase1; out.ph[1] = t.phase2; out.ph[2] = t.phase3;
        out.gpu_calls = t.gpu_calls; out.cpu_calls = t.cpu_calls;
        out.distinct = t.distinct;
        const int info[EX_INFO] = { t.carried, t.block_powers, t.local_hk, t.local_kg, t.wide_D, t.wide_c, t.tower_products, t.direct_splits,
            t.hk_splits, t.wide_attempts, t.wide_sat, t.wide_fail, t.wide_blocks, t.wide_max, t.local_proj };
        std::copy(info, info + EX_INFO, out.info);
        const double wd[4] = { t.w_thin, t.w_dft, t.w_basis, t.w_restrict };
        std::copy(wd, wd + 4, out.wd);
        const double det[EX_SDET] = { t.input, t.tower, t.split, t.powers, t.local, t.assemble, t.output };
        std::copy(det, det + EX_SDET, out.det);
    }
    else if (mi == EXM_KG || mi == EXM_BKG) {
        KgTimes t;
        if (mi == EXM_KG) matrix_diagonalize_kg(A, R, true, &t);
        else matrix_diagonalize_bkg(A, R, true, &t);
        out.ph[0] = t.krylov; out.ph[1] = t.minpoly; out.ph[2] = t.roots; out.ph[3] = t.eigvec; out.ph[4] = t.quotient;
        out.gpu_hess = t.gpu;
        out.distinct = t.distinct;
        out.info[0] = t.levels; out.info[1] = mi == EXM_BKG ? t.fallbacks : t.block_levels; out.info[2] = t.squarings;
        out.info[3] = mi == EXM_BKG ? t.block : 0;
        out.info[4] = mi == EXM_BKG ? t.redraws : 0;
        out.info[5] = mi == EXM_BKG ? t.all_points : 0;
        out.info[6] = mi == EXM_BKG ? t.block_levels : 0;
    }
    else {
        BaselineTimes t;
        matrix_diagonalize_baseline(A, R, mi == EXM_BG, &t);
        out.ph[0] = t.hess; out.ph[1] = t.charpoly; out.ph[2] = t.roots; out.ph[3] = t.eigvec; out.ph[4] = t.backtf;
        out.gpu_hess = t.gpu_hess;
        out.distinct = t.distinct;
    }
    out.total = std::chrono::duration<double>(clk::now() - s0).count();
    out.outs = g_bl_out_secs;
}

// GPU state for the run log (outside the timed region): temperature, SM clock and power draw through NVML (the driver's
// library, loaded at run time; microseconds per read, so the reads do not change the GPU's state), free device memory
// from CUDA. Fields that cannot be read stay -1.
struct ExNvml {
    typedef int (*FInit)();
    typedef int (*FHandle)(unsigned, void**);
    typedef int (*FTemp)(void*, int, unsigned*);
    typedef int (*FClock)(void*, int, unsigned*);
    typedef int (*FPower)(void*, unsigned*);
    void* dev = nullptr;
    FTemp temp = nullptr;
    FClock clock = nullptr, max_clock = nullptr;
    FPower power = nullptr;
    ExNvml() {
#ifdef _WIN32
        HMODULE h = LoadLibraryA("nvml.dll");
        auto sym = [&](const char* n) { return h ? (void*)GetProcAddress(h, n) : nullptr; };
#else
        void* h = dlopen("libnvidia-ml.so.1", RTLD_NOW);
        auto sym = [&](const char* n) { return h ? dlsym(h, n) : nullptr; };
#endif
        FInit init = (FInit)sym("nvmlInit_v2");
        FHandle handle = (FHandle)sym("nvmlDeviceGetHandleByIndex_v2");
        temp = (FTemp)sym("nvmlDeviceGetTemperature");
        clock = (FClock)sym("nvmlDeviceGetClockInfo");
        max_clock = (FClock)sym("nvmlDeviceGetMaxClockInfo");
        power = (FPower)sym("nvmlDeviceGetPowerUsage");
        if (!init || !handle || init() != 0 || handle(0, &dev) != 0) dev = nullptr;
    }
};
inline ExNvml& ex_nvml() { static ExNvml nv; return nv; }
inline void ex_gpu_state(double st[4]) {
    ExNvml& nv = ex_nvml();
    st[0] = st[1] = st[2] = st[3] = -1;
    size_t fr = 0, tot = 0;
    if (bl_gpu_ctx().ok) { if (cudaMemGetInfo(&fr, &tot) == cudaSuccess) st[3] = fr / 1073741824.0; else cudaGetLastError(); }
    if (!nv.dev) return;
    unsigned v = 0;
    if (nv.temp && nv.temp(nv.dev, 0, &v) == 0) st[0] = v;            // NVML_TEMPERATURE_GPU
    if (nv.clock && nv.clock(nv.dev, 1, &v) == 0) st[1] = v;          // NVML_CLOCK_SM
    if (nv.power && nv.power(nv.dev, &v) == 0) st[2] = v / 1000.0;    // milliwatts
}
// Cool-down gate (outside the timed region; run before the generation of the matrix, so that the timed run follows the
// generation as without the gate): waits until the GPU temperature is at most idle[0] + cfg.cool and the power draw at
// most idle[2] + 20 W (the card is back in its idle state, so the run does not inherit the previous runs' heat under
// the power cap), polling every 0.25 s, at most cfg.cool_max s.
// Returns the wait in s, or -1 after a timeout.
inline double ex_cool_gate(const ExperimentConfig& cfg, const double idle[4]) {
    if (cfg.cool < 0 || idle[0] < 0) return 0;
    const auto t0 = std::chrono::steady_clock::now();
    for (;;) {
        double st[4];
        ex_gpu_state(st);
        const double w = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        const bool cool = st[0] >= 0 && st[0] <= idle[0] + cfg.cool && (st[2] < 0 || idle[2] < 0 || st[2] <= idle[2] + 20);
        if (cool) return w;
        if (w >= cfg.cool_max) return -1;
        std::this_thread::sleep_for(std::chrono::milliseconds(250));
    }
}

// Clock warm-up after the cool-down gate (outside the timed region): the gate leaves the GPU at its idle clock, and a
// short generation (small N) does not bring it back, so the timed run would start at a fraction of the load clock while
// back-to-back runs (no gate) start at the full clock. A spin kernel runs in 10 ms steps until the SM clock reaches
// 80% of the maximum SM clock (at most 1 s; it draws little power, so it does not undo the cool-down). Returns the s spent.
__global__ void ex_spin_kernel(long long cycles) {
    const long long t0 = clock64();
    while (clock64() - t0 < cycles) {}
}
inline double ex_clock_warm() {
    ExNvml& nv = ex_nvml();
    unsigned mx = 0;
    if (!nv.dev || !nv.clock || !nv.max_clock || nv.max_clock(nv.dev, 1, &mx) != 0 || !mx || !bl_gpu_ctx().ok) return 0;
    const auto t0 = std::chrono::steady_clock::now();
    for (;;) {
        unsigned v = 0;
        if (nv.clock(nv.dev, 1, &v) == 0 && v >= 0.8 * mx) break;
        const double w = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (w >= 1.0) break;
        ex_spin_kernel << <64, 32, 0, bl_gpu_ctx().s >> > ((long long)mx * 10000);   // about 10 ms at the maximum clock
        if (cudaStreamSynchronize(bl_gpu_ctx().s) != cudaSuccess) { cudaGetLastError(); break; }
    }
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

// One verified run (the verification is not part of the measured time); up to 3 attempts. False if all failed.
// With log, the GPU state is read just before and just after the timed call.
inline bool ex_run(int mi, const vector<vector<long long>>& A, ExRun& out, bool log) {
    const double gen = out.gen, gate = out.gate, warm = out.warm;
    for (int a = 1; a <= 3; ++a) {
        try {
            out = ExRun();
            out.gen = gen;
            out.gate = gate;
            out.warm = warm;
            out.attempt = a;
            BlFlatOut R;
            if (log) ex_gpu_state(out.gs[0]);
            ex_solve(mi, A, R, out);
            if (log) ex_gpu_state(out.gs[1]);
            const auto v0 = std::chrono::steady_clock::now();
            bl_verify(A, R);
            out.verify = std::chrono::duration<double>(std::chrono::steady_clock::now() - v0).count();
            return true;
        }
        catch (const std::exception& e) { printf("\n[%s] attempt %d/3 failed: %s\n", EXM_NAME[mi], a, e.what()); }
    }
    return false;
}

inline double ex_median(vector<double> v) {
    if (v.empty()) return std::numeric_limits<double>::quiet_NaN();
    std::sort(v.begin(), v.end());
    const size_t h = v.size() / 2;
    return (v.size() % 2) ? v[h] : 0.5 * (v[h - 1] + v[h]);
}
inline double ex_min(const vector<double>& v) {
    return v.empty() ? std::numeric_limits<double>::quiet_NaN() : *std::min_element(v.begin(), v.end());
}
inline double ex_ratio(double a, double b) {
    return (a == a && b == b && b > 0) ? a / b : std::numeric_limits<double>::quiet_NaN();
}
inline string ex_num(double x, const char* fmt = "%.4f") {     // text table cell ("   -  " = not run)
    if (!(x == x)) return "   -  ";
    char b[64];
    snprintf(b, sizeof(b), fmt, x);
    return b;
}
inline string ex_cell(double x) { return (x == x) ? ex_num(x, "%.6f") : string(); }   // CSV cell (empty = not run)

// Console + text file
inline void ex_out(FILE* txt, const char* fmt, ...) {
    char buf[4096];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(buf, sizeof(buf), fmt, ap);
    va_end(ap);
    fputs(buf, stdout);
    if (txt) { fputs(buf, txt); fflush(txt); }
}

inline string ex_factor_text(unsigned long long p) {           // p - 1 as a product of primes, computed
    string fac;
    for (unsigned long long d : BL::spec_field(BL::Field(p)).chain) fac += (fac.empty() ? "" : "*") + to_string(d);
    return fac;
}

inline void ex_header(FILE* txt, const ExperimentConfig& cfg, unsigned long long seed) {
    const string thr = cfg.cpu_threads > 0 ? to_string(cfg.cpu_threads) : string("all");
    ex_out(txt, "=====================================================================================================\n");
    ex_out(txt, "Experiment BASELINE: Spectral vs Hessenberg-Krylov and Keller-Gehrig   MOD = %lld   (MOD-1 = %s)\n", MOD, ex_factor_text((unsigned long long)MOD).c_str());
    ex_out(txt, "GPU: %s (products: %s) | CPU threads: %s of %u | spectrum: %s\n", bl_gpu_name().c_str(), bl_gemm_kind(),
        thr.c_str(), std::thread::hardware_concurrency(), gen_spectrum_text().c_str());
    ex_out(txt, "GPU policy (all methods): products from %d^3, eliminations from %d^2, Hessenberg-Krylov from n = %d | CPU kernels: %s\n",
        g_bl_policy.gemm, g_bl_policy.rref, g_bl_policy.hess, BL::simd_name(BL::simd_level()));
    if (!g_bl_gpu_gemm_ok || !g_bl_gpu_rref_ok || !g_bl_gpu_hk_ok || !g_bl_gpu_ops_ok)
        ex_out(txt, "NOTE: GPU disabled for:%s%s%s%s (failed self-test)\n", g_bl_gpu_gemm_ok ? "" : " products",
            g_bl_gpu_rref_ok ? "" : " eliminations", g_bl_gpu_hk_ok ? "" : " Hessenberg-Krylov", g_bl_gpu_ops_ok ? "" : " data-ops");
    ex_out(txt, "Spectral: after stage 1: blocks >= %d at stages with d > %d finished by %sKeller-Gehrig%s, other blocks < %d by Hessenberg-Krylov%s\n",
        g_spec.kg_min, SPECTRAL_D_DIR, g_spec.local_bkg ? "block " : "", g_spec.kg_min > 0 ? "" : " (off)", g_spec.cutoff, g_spec.cutoff > 0 ? "" : " (off)");
    ex_out(txt, "Spectral first split: %s\n", g_spec.wide == 0 ? "binary (stage 1)" : g_spec.wide == 1 ? ("wide by the cost rule (blocks n/D >= " + to_string(g_spec.wide_block) + ")").c_str() : ("wide, D = " + to_string(g_spec.wide)).c_str());
    ex_out(txt, "Block Keller-Gehrig: block size %s; det P at every point of F_p when r >= p, or p <= %g r (if those p matrices take at most 4 n^2 words)\n",
        BL::g_bkg_s > 0 ? to_string(std::min(BL::g_bkg_s, BL_BKG_SMAX)).c_str() : "the power of two with 4 s^2 >= n, at most 64", BL::g_bkg_all_points);
    ex_out(txt, "Trials per N: %d (median). Speedup = baseline time / Spectral time (> 1: Spectral faster). Base-CPU for N < %d\n",
        cfg.trials, cfg.base_cpu_limit);
    if (seed) ex_out(txt, "Test matrices seeded: --seed %llu | %s\n", seed,
        cfg.isolate ? "isolated timing: one pass per method over the same matrices" : "all methods on each matrix in turn");
    ex_out(txt, "=====================================================================================================\n");
    ex_out(txt, "N      Spectral  Base-GPU  speedup | KG-GPU    speedup | BKG-GPU   speedup | Base-CPU  speedup | distinct | GEMM plan\n");
    ex_out(txt, "-----------------------------------------------------------------------------------------------------\n");
}

inline void ex_report(FILE* txt, FILE* csv, int N, const ExSeries* s, int distinct) {
    double med[EXM_COUNT];
    for (int mi = 0; mi < EXM_COUNT; ++mi) med[mi] = ex_median(s[mi].total);
    auto x = [](double a, double b) { const double q = ex_ratio(a, b); return (q == q) ? ex_num(q, "%.2fx") : string("   -  "); };
    auto m = [](const vector<double>& v) { return ex_num(ex_median(v)); };
    ex_out(txt, "%-6d %-9s %-9s %-7s | %-9s %-7s | %-9s %-7s | %-9s %-7s | %-8d | %s\n", N,
        ex_num(med[EXM_SPEC]).c_str(), ex_num(med[EXM_BG]).c_str(), x(med[EXM_BG], med[EXM_SPEC]).c_str(),
        ex_num(med[EXM_KG]).c_str(), x(med[EXM_KG], med[EXM_SPEC]).c_str(),
        ex_num(med[EXM_BKG]).c_str(), x(med[EXM_BKG], med[EXM_SPEC]).c_str(),
        ex_num(med[EXM_BC]).c_str(), x(med[EXM_BC], med[EXM_SPEC]).c_str(), distinct, bl_plan_text((unsigned long long)MOD, N).c_str());
    const ExSeries& sp = s[EXM_SPEC];
    const ExSeries& bg = s[EXM_BG];
    const ExSeries& kg = s[EXM_KG];
    const ExSeries& bk = s[EXM_BKG];
    if (sp.runs) {
        const long long r = sp.runs;
        ex_out(txt, "       Spectral phase 1/2/3: %s / %s / %s s (carried stage powers %lld, block towers %lld, local HK/KG %lld/%lld (projector levels %lld), stage splits direct/other %lld/%lld; GPU calls %lld, CPU calls %lld per run)\n",
            m(sp.ph[0]).c_str(), m(sp.ph[1]).c_str(), m(sp.ph[2]).c_str(), sp.info[0] / r, sp.info[1] / r, sp.info[2] / r, sp.info[3] / r,
            sp.info[14] / r, sp.info[7] / r, sp.info[8] / r, sp.gpu_calls / r, sp.cpu_calls / r);
        ex_out(txt, "       Spectral first split: %s (tower products %.1f per run; wide attempts %.1f, saturated %.1f, failed to binary %.1f; blocks %.1f, largest %.1f)\n",
            sp.info[4] ? ("wide, D = " + to_string(sp.info[4] / r) + ", c = " + to_string(sp.info[5] / r)).c_str() : "binary", (double)sp.info[6] / r,
            (double)sp.info[9] / r, (double)sp.info[10] / r, (double)sp.info[11] / r, (double)sp.info[12] / r, (double)sp.info[13] / r);
        if (sp.info[4]) ex_out(txt, "       Spectral wide split thin/DFT/bases/restriction: %s / %s / %s / %s s\n", m(sp.wd[0]).c_str(),
            m(sp.wd[1]).c_str(), m(sp.wd[2]).c_str(), m(sp.wd[3]).c_str());
        ex_out(txt, "       Spectral input/tower/split/powers/local/assemble/output: %s / %s / %s / %s / %s / %s / %s s (split, powers, local: summed over threads)\n",
            m(sp.det[0]).c_str(), m(sp.det[1]).c_str(), m(sp.det[2]).c_str(), m(sp.det[3]).c_str(), m(sp.det[4]).c_str(), m(sp.det[5]).c_str(), m(sp.det[6]).c_str());
    }
    if (bg.runs)
        ex_out(txt, "       Base-GPU hess/charpoly/roots/eigvec/backtf: %s / %s / %s / %s / %s s (GPU pipeline %d/%d)\n",
            m(bg.ph[0]).c_str(), m(bg.ph[1]).c_str(), m(bg.ph[2]).c_str(), m(bg.ph[3]).c_str(), m(bg.ph[4]).c_str(), bg.gpu_hess, bg.runs);
    if (kg.runs)
        ex_out(txt, "       KG-GPU krylov/minpoly/roots/eigvec/quotient: %s / %s / %s / %s / %s s (levels %.1f, block levels %.1f, squarings %.1f per run)\n",
            m(kg.ph[0]).c_str(), m(kg.ph[1]).c_str(), m(kg.ph[2]).c_str(), m(kg.ph[3]).c_str(), m(kg.ph[4]).c_str(),
            (double)kg.info[0] / kg.runs, (double)kg.info[1] / kg.runs, (double)kg.info[2] / kg.runs);
    if (bk.runs)
        ex_out(txt, "       BKG-GPU krylov/charpoly/roots/eigvec/quotient: %s / %s / %s / %s / %s s (block size %lld, levels %.1f, of them with det P at all points of F_p %.1f, projector levels %.1f, redrawn blocks %.1f, classic fallbacks %.1f, squarings %.1f per run)\n",
            m(bk.ph[0]).c_str(), m(bk.ph[1]).c_str(), m(bk.ph[2]).c_str(), m(bk.ph[3]).c_str(), m(bk.ph[4]).c_str(), bk.info[3] / bk.runs,
            (double)bk.info[0] / bk.runs, (double)bk.info[5] / bk.runs, (double)bk.info[6] / bk.runs, (double)bk.info[4] / bk.runs,
            (double)bk.info[1] / bk.runs, (double)bk.info[2] / bk.runs);
    string o, hv;
    for (int mi = 0; mi < EXM_COUNT; ++mi)
        if (s[mi].runs) {
            o += string(o.empty() ? "" : " | ") + EXM_NAME[mi] + " " + m(s[mi].outs);
            hv += string(hv.empty() ? "" : " | ") + EXM_NAME[mi] + " gen " + m(s[mi].gen) + " verify " + m(s[mi].verify);
        }
    ex_out(txt, "       Output step (flat S uint32 + eigenvalues): %s s\n", o.c_str());
    ex_out(txt, "       Harness per run, outside the timed region (median s): %s\n", hv.c_str());
    fprintf(csv, "%d,%d", N, s[EXM_SPEC].runs);
    for (int mi = 0; mi < EXM_COUNT; ++mi) {
        fprintf(csv, ",%s,%s", ex_cell(med[mi]).c_str(), ex_cell(ex_min(s[mi].total)).c_str());
        for (int i = 0; i < EXM_PHASES[mi]; ++i) fprintf(csv, ",%s", ex_cell(ex_median(s[mi].ph[i])).c_str());
    }
    fprintf(csv, ",%s,%s,%s,%s,%s,%s,\"%s\"", ex_cell(ex_ratio(med[EXM_BG], med[EXM_SPEC])).c_str(),
        ex_cell(ex_ratio(med[EXM_KG], med[EXM_SPEC])).c_str(), ex_cell(ex_ratio(med[EXM_BKG], med[EXM_SPEC])).c_str(),
        ex_cell(ex_ratio(med[EXM_BC], med[EXM_SPEC])).c_str(),
        sp.runs ? to_string(sp.gpu_calls / sp.runs).c_str() : "", distinct >= 0 ? to_string(distinct).c_str() : "",
        bl_plan_text((unsigned long long)MOD, N).c_str());
    for (int i = 0; i < EX_SDET; ++i) fprintf(csv, ",%s", ex_cell(ex_median(sp.det[i])).c_str());
    fprintf(csv, ",%s,%s\n", sp.runs ? to_string(sp.info[2] / sp.runs).c_str() : "", sp.runs ? to_string(sp.info[3] / sp.runs).c_str() : "");
    fflush(csv);
}

// One line per timed run (phase1..5: Spectral phase 1/2/3; Base hess/charpoly/roots/eigvec/backtf; KG and BKG
// krylov/minpoly(charpoly)/roots/eigvec/quotient). A run whose 3 attempts all failed has verified = 0 and no times.
static const char* const EX_RUNS_HEADER = "mod,n,trial,method,total_s,phase1_s,phase2_s,phase3_s,phase4_s,phase5_s,output_s,gen_s,verify_s,"
    "verified,attempt,distinct,spec_input_s,spec_tower_s,spec_split_s,spec_powers_s,spec_local_s,spec_assemble_s,spec_output_s,"
    "spec_carried,spec_block_towers,spec_local_hk,spec_local_kg,spec_D,spec_c,spec_tower_products,spec_direct_splits,spec_hk_splits,"
    "spec_wide_attempts,spec_wide_saturated,spec_wide_failed,spec_blocks,spec_largest_block,spec_local_proj,kg_levels,kg_block_levels_or_bkg_fallbacks,"
    "kg_squarings,bkg_block,bkg_redraws,bkg_all_points,bkg_projector_levels,gate_s,warm_s,gpu_temp0_c,gpu_sm0_mhz,gpu_power0_w,gpu_free0_gb,gpu_temp1_c,gpu_sm1_mhz,gpu_power1_w,gpu_free1_gb";
inline void ex_run_row(FILE* f, int N, int trial, int mi, const ExRun* r) {
    fprintf(f, "%lld,%d,%d,%s", MOD, N, trial, EXM_ID[mi]);
    if (!r) { fprintf(f, ",,,,,,,,,,0\n"); fflush(f); return; }
    fprintf(f, ",%.6f", r->total);
    for (int i = 0; i < 5; ++i) fprintf(f, ",%s", i < EXM_PHASES[mi] ? ex_cell(r->ph[i]).c_str() : "");
    fprintf(f, ",%.6f,%.6f,%.6f,1,%d,%d", r->outs, r->gen, r->verify, r->attempt, r->distinct);
    for (int i = 0; i < EX_SDET; ++i) fprintf(f, ",%s", mi == EXM_SPEC ? ex_cell(r->det[i]).c_str() : "");
    for (int i = 0; i < EX_INFO; ++i) fprintf(f, ",%s", mi == EXM_SPEC ? to_string(r->info[i]).c_str() : "");
    for (int i = 0; i < 7; ++i) fprintf(f, ",%s", (mi == EXM_KG || mi == EXM_BKG) && (i < 3 || mi == EXM_BKG) ? to_string(r->info[i]).c_str() : "");
    fprintf(f, ",%.2f,%.3f", r->gate, r->warm);
    for (int e = 0; e < 2; ++e)
        for (int i = 0; i < 4; ++i) {
            if (r->gs[e][i] < 0) fprintf(f, ",");
            else fprintf(f, i == 3 ? ",%.3f" : ",%.0f", r->gs[e][i]);
        }
    fprintf(f, "\n");
    fflush(f);
}

inline void EX_BASELINE(const ExperimentConfig& cfg) {
    std::unique_ptr<tbb::global_control> limit;
    if (cfg.cpu_threads > 0) limit.reset(new tbb::global_control(tbb::global_control::max_allowed_parallelism, (size_t)cfg.cpu_threads));
    const string tag = cfg.cpu_threads > 0 ? "_t" + to_string(cfg.cpu_threads) : "";
    if (!cfg.out_dir.empty()) BL_MKDIR(cfg.out_dir.c_str());
    const string base = (cfg.out_dir.empty() ? string() : cfg.out_dir + "/") + "experiment_BASELINE_results_" + to_string(MOD) + tag;
    FILE* csv = bl_fopen((base + ".csv").c_str(), "w");
    FILE* txt = bl_fopen((base + ".txt").c_str(), "w");
    FILE* rcsv = bl_fopen((base + "_runs.csv").c_str(), "w");
    if (!csv || !txt || !rcsv) {
        printf("Error: could not open %s.csv/.txt/_runs.csv\n", base.c_str());
        for (FILE* f : { csv, txt, rcsv }) if (f) fclose(f);
        return;
    }
    const char* sp[3] = { "phase1", "phase2", "phase3" };
    const char* bp[5] = { "hess", "charpoly", "roots", "eigvec", "backtf" };
    const char* kp[5] = { "krylov", "minpoly", "roots", "eigvec", "quotient" };
    fprintf(csv, "n,trials");
    for (int mi = 0; mi < EXM_COUNT; ++mi) {
        fprintf(csv, ",%s_s,%s_min_s", EXM_ID[mi], EXM_ID[mi]);
        for (int i = 0; i < EXM_PHASES[mi]; ++i) fprintf(csv, ",%s_%s_s", EXM_ID[mi], mi == EXM_SPEC ? sp[i] : (mi == EXM_KG || mi == EXM_BKG) ? kp[i] : bp[i]);
    }
    fprintf(csv, ",speedup_vs_base_gpu,speedup_vs_kg_gpu,speedup_vs_bkg_gpu,speedup_vs_base_cpu,spectral_gpu_calls,distinct,gemm_plan,"
        "spectral_input_s,spectral_tower_s,spectral_split_s,spectral_powers_s,spectral_local_s,spectral_assemble_s,spectral_output_s,"
        "spectral_local_hk,spectral_local_kg\n");
    fprintf(rcsv, "%s\n", EX_RUNS_HEADER);

    // GPU idle reference for the cool-down gate (--cool): the state at the start of the process, read before the
    // warm-up (a valid reference only if the process starts on an idle GPU).
    double idle[4];
    ex_gpu_state(idle);
    // Warm-up (not timed): CUDA context, cuBLAS handles, tensor-core probe, TBB threads, and the page-locked
    // staging buffer for the largest N (its allocation would otherwise fall into the first timed run).
    {
        int nmax = 0;
        for (int N : cfg.N_values) nmax = std::max(nmax, N);
        bl_pinned((size_t)nmax * nmax * 4);
        vector<vector<long long>> A;
        try { A = generate_test_matrix(256, MOD); }
        catch (...) {}
        for (int mi = 0; mi < EXM_COUNT && !A.empty(); ++mi) {
            if (!cfg.run[mi]) continue;
            ExRun r;
            BlFlatOut R;
            try { ex_solve(mi, A, R, r); }
            catch (...) {}
        }
    }
    // Seeded matrices: matrix (N, trial) depends only on the seed, the prime, N and the trial. The random blocks of BKG
    // and KG and the root finder's shifts stay clock-seeded; Spectral seeds its random blocks deterministically.
    const unsigned long long seed0 = cfg.seed ? cfg.seed : (cfg.isolate ? (unsigned long long)std::chrono::system_clock::now().time_since_epoch().count() | 1ULL : 0ULL);
    auto gen = [&](int N, int trial, vector<vector<long long>>& A, double& secs) {
        const auto g0 = std::chrono::steady_clock::now();
        if (seed0) get_rand_reseed(BL::kg_mix64(seed0 ^ ((unsigned long long)MOD << 20) ^ ((unsigned long long)N << 40) ^ (unsigned long long)(trial + 1)) | 1ULL);
        bool ok = false;
        for (int a = 1; a <= 3 && !ok; ++a) {
            try { A = generate_test_matrix(N, MOD); ok = true; }
            catch (const std::exception& e) { printf("\n[generate] attempt %d/3 failed: %s\n", a, e.what()); }
        }
        if (seed0) get_rand_reseed(0);
        secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - g0).count();
        return ok;
    };
    ex_header(txt, cfg, seed0);
    ex_out(txt, "GPU at the start: %.0f C, SM %.0f MHz, %.1f W | cool-down gate: %s\n", idle[0], idle[1], idle[2],
        cfg.cool >= 0 ? ("before every timed run, until <= " + ex_num(idle[0] + cfg.cool, "%.0f") + " C and <= " + ex_num(idle[2] + 20, "%.0f") +
            " W (at most " + ex_num(cfg.cool_max, "%.0f") + " s)").c_str() : "off");

    // Device memory between runs (outside the timed region): the pool keeps freed memory for reuse, which a long
    // experiment (many primes, sizes and methods) would otherwise accumulate until the driver starts backing new
    // allocations with system memory; so the pool is emptied after every generation and run, and a run whose pool
    // peak exceeded the device memory free at the start is reported.
    size_t dev_free0 = 0, dev_total = 0;
    if (bl_gpu_ctx().ok) {
        bl_pool_trim();
        if (cudaMemGetInfo(&dev_free0, &dev_total) != cudaSuccess) { cudaGetLastError(); dev_free0 = 0; }
        bl_pool_peak_reset();
        ex_out(txt, "Device memory free at the start: %.2f of %.2f GB\n", dev_free0 / 1073741824.0, dev_total / 1073741824.0);
    }
    int oversub = 0, gate_timeouts = 0;
    auto settle = [&](const char* what, int N) {
        if (!bl_gpu_ctx().ok) return;
        bl_pool_trim();
        const unsigned long long hi = bl_pool_peak_reset();
        if (dev_free0 && hi > (unsigned long long)dev_free0) {
            ++oversub;
            ex_out(txt, "WARNING: %s at N = %d reserved %.2f GB of device memory, more than the %.2f GB free at the start: the driver "
                "may have used system memory (timing not representative)\n", what, N, hi / 1073741824.0, dev_free0 / 1073741824.0);
        }
        };
    for (int N : cfg.N_values) {
        ExSeries ser[EXM_COUNT];
        int distinct = -1;
        // isolate: method by method, each over all trials' matrices (regenerated); else all methods on each matrix in turn
        for (int pass = 0; pass < (cfg.isolate ? EXM_COUNT : 1); ++pass) {
            if (cfg.isolate && !cfg.runs(pass, N)) continue;
            for (int trial = 0; trial < cfg.trials; ++trial) {
                vector<vector<long long>> A;
                double gsecs = 0;
                const double gw = cfg.isolate ? ex_cool_gate(cfg, idle) : 0;    // isolate: one run per generation
                if (gw < 0) ++gate_timeouts;
                printf("G");
                fflush(stdout);
                if (!gen(N, trial, A, gsecs)) continue;
                settle("generation", N);
                for (int mi = 0; mi < EXM_COUNT; ++mi) {
                    if (cfg.isolate ? mi != pass : !cfg.runs(mi, N)) continue;
                    printf("%c", EXM_TAG[mi]);
                    fflush(stdout);
                    ExRun r;
                    r.gen = gsecs;
                    r.gate = cfg.isolate ? gw : ex_cool_gate(cfg, idle);
                    if (!cfg.isolate && r.gate < 0) ++gate_timeouts;
                    if (cfg.cool >= 0) r.warm = ex_clock_warm();
                    const bool ok = ex_run(mi, A, r, true);
                    if (ok) {
                        ser[mi].add(r);
                        if (distinct < 0) distinct = r.distinct;
                    }
                    ex_run_row(rcsv, N, trial, mi, ok ? &r : nullptr);
                    settle(EXM_NAME[mi], N);
                }
            }
        }
        printf("\n");
        ex_report(txt, csv, N, ser, distinct);
    }
    if (oversub) ex_out(txt, "NOTE: %d runs exceeded the free device memory (see the warnings above)\n", oversub);
    if (gate_timeouts) ex_out(txt, "NOTE: the cool-down gate timed out before %d runs (gate_s = -1 in the runs file)\n", gate_timeouts);
    ex_out(txt, "=====================================================================================================\n");
    printf("Results saved to '%s.csv', '%s.txt' and '%s_runs.csv'\n", base.c_str(), base.c_str(), base.c_str());
    for (FILE* f : { csv, txt, rcsv }) fclose(f);
}

// Golden results (--golden): for each N (the --seed matrix of trial 0, as in the experiment) every selected method's
// eigenvalue list and a canonical form of S (per eigenvalue, the reduced row echelon form of its eigenvectors as rows:
// independent of the methods' random choices), hashed. Two builds that print the same lines compute the same decomposition.
inline void golden_run(const ExperimentConfig& cfg) {
    using namespace BL;
    const Field F((u64)MOD);
    auto mix = [](u64 h, u64 x) { return kg_mix64(h ^ (x + 0x9E3779B97F4A7C15ULL + (h << 6) + (h >> 2))); };
    for (int N : cfg.N_values) {
        get_rand_reseed(kg_mix64((cfg.seed ? cfg.seed : 1ULL) ^ ((unsigned long long)MOD << 20) ^ ((unsigned long long)N << 40) ^ 1ULL) | 1ULL);
        const vector<vector<long long>> A = generate_test_matrix(N, MOD);
        get_rand_reseed(0);
        for (int mi = 0; mi < EXM_COUNT; ++mi) {
            if (!cfg.runs(mi, N)) continue;
            BlFlatOut R;
            ExRun r;
            ex_solve(mi, A, R, r);
            bl_verify(A, R);
            std::map<u32, std::vector<int>> groups;
            for (int j = 0; j < N; ++j) groups[R.lam[(size_t)j]].push_back(j);
            u64 hl = 1, hs = 1;
            for (const auto& gr : groups) {
                const int m = (int)gr.second.size();
                hl = mix(mix(hl, gr.first), (u64)m);
                std::vector<u32> M((size_t)m * N);
                for (int q = 0; q < m; ++q)
                    for (int i = 0; i < N; ++i) M[(size_t)q * N + i] = R.s((size_t)i, (size_t)gr.second[(size_t)q]);
                std::vector<int> pc;
                const int rk = rref_cpu(F, m, N, M.data(), pc);
                hs = mix(hs, (u64)rk);
                for (size_t q = 0; q < M.size(); ++q) hs = mix(hs, M[q]);
            }
            printf("GOLDEN p=%lld N=%d %-8s lam=%016llx S=%016llx\n", MOD, N, EXM_NAME[mi], (unsigned long long)hl, (unsigned long long)hs);
            fflush(stdout);
        }
    }
}

// ---- Command line (no arguments: the full experiment as configured in main) ----
// With any argument the result files go to profile_runs/ unless --out is given, so test runs are not mistaken for
// experiment data.
static const char* const BL_USAGE =
    "Options:\n"
    "  --primes p1,p2,..   primes to run (each below 2^31)        --n N1,N2,..     matrix sizes\n"
    "  --trials k          timed runs per N                      --methods list   spectral,base,kg,bkg,basecpu\n"
    "  --base-cpu-limit N  Base-CPU only for N below this         --out DIR        folder for the result files\n"
    "  --no-selftest       skip the self-tests                    --selftest-only  only the self-tests\n"
    "  --distinct k|N/x    k distinct nonzero eigenvalues, balanced multiplicities\n"
    "  --seed x            reproducible test matrices (x > 0)    --isolate        one pass per method over the same matrices\n"
    "  --cool d            cool-down gate before every timed run: GPU within d C of its start temperature, near-idle power\n"
    "  --cool-max s        the gate's maximum wait (default 180 s)\n"
    "  --golden            hashes of every method's result on the --seed matrices (refactoring check; no experiment)\n"
    "  --bkg-s s           block Keller-Gehrig with block size s (default: the rule in its section comment)\n"
    "  --bkg-all-points x  block Keller-Gehrig: det P at every point of F_p when p <= x r and those p matrices (with the\n"
    "                      powers of the points) take at most 4 n^2 words (default 4; x >= 0; always when r >= p)\n"
    "  --spec-wide w       Spectral's first split: 0 binary, 1 wide by the cost rule (default), D > 1 wide with D\n"
    "  --spec-wide-block b the rule's minimum n/D                 --spec-rule-table  print the rule's D for --primes, --n\n"
    "  --spec-cutoff c     after stage 1, blocks < c finished by one Hessenberg-Krylov solve (0: full descent)\n"
    "  --spec-kg-min k     after stage 1, blocks >= k at stages with d > 7 finished by Keller-Gehrig (0: never)\n"
    "  --spec-classic-kg   those Keller-Gehrig solves: classic instead of block\n";

struct BlCmdLine {
    vector<long long> mods;
    bool selftest = true, experiment = true, golden = false;
};

inline vector<long long> bl_parse_list(const string& s) {
    vector<long long> v;
    size_t i = 0;
    while (i < s.size()) {
        size_t j = s.find(',', i);
        if (j == string::npos) j = s.size();
        if (j > i) v.push_back(std::stoll(s.substr(i, j - i)));
        i = j + 1;
    }
    return v;
}

// Applies the options to cfg and cl; false (after a message) on an unknown or malformed option.
inline bool bl_parse_cmdline(int argc, char** argv, ExperimentConfig& cfg, BlCmdLine& cl) {
    if (argc > 1) cfg.out_dir = "profile_runs";
    try {
        for (int a = 1; a < argc; ++a) {
            const string o = argv[a];
            auto val = [&]() -> string {
                if (a + 1 >= argc) throw std::invalid_argument("missing value after " + o);
                return string(argv[++a]);
                };
            if (o == "--primes") cl.mods = bl_parse_list(val());
            else if (o == "--n") { cfg.N_values.clear(); for (long long x : bl_parse_list(val())) cfg.N_values.push_back((int)x); }
            else if (o == "--trials") cfg.trials = std::stoi(val());
            else if (o == "--base-cpu-limit") cfg.base_cpu_limit = std::stoi(val());
            else if (o == "--out") cfg.out_dir = val();
            else if (o == "--no-selftest") cl.selftest = false;
            else if (o == "--selftest-only") cl.experiment = false;
            else if (o == "--distinct") { const string v = val(); if (v.rfind("N/", 0) == 0) { g_gen_div = std::max(1, std::stoi(v.substr(2))); g_gen_k = 0; } else { g_gen_k = std::max(1, std::stoi(v)); g_gen_div = 0; } }
            else if (o == "--bkg-s") BL::g_bkg_s = std::stoi(val());
            else if (o == "--bkg-all-points") {
                const double x = std::stod(val());
                if (!std::isfinite(x) || x < 0) throw std::invalid_argument("--bkg-all-points needs a finite x >= 0");
                BL::g_bkg_all_points = x;
            }
            else if (o == "--seed") cfg.seed = std::stoull(val());
            else if (o == "--isolate") cfg.isolate = true;
            else if (o == "--cool") cfg.cool = std::stod(val());
            else if (o == "--cool-max") cfg.cool_max = std::stod(val());
            else if (o == "--golden") { cl.golden = true; cl.experiment = false; cl.selftest = false; }
            else if (o == "--spec-classic-kg") g_spec.local_bkg = false;
            else if (o == "--spec-kg-min") g_spec.kg_min = std::stoi(val());
            else if (o == "--spec-cutoff") g_spec.cutoff = std::stoi(val());
            else if (o == "--spec-wide") g_spec.wide = std::stoi(val());
            else if (o == "--spec-wide-block") g_spec.wide_block = std::stoi(val());
            else if (o == "--spec-rule-table") { g_spec.rule_table = true; cl.experiment = false; cl.selftest = false; }
            else if (o == "--methods") {
                for (bool& r : cfg.run) r = false;
                const string s = val() + ",";
                for (size_t i = 0, j; (j = s.find(',', i)) != string::npos; i = j + 1) {
                    const string m = s.substr(i, j - i);
                    const int mi = (int)(std::find(EXM_OPT, EXM_OPT + EXM_COUNT, m) - EXM_OPT);
                    if (mi < EXM_COUNT) cfg.run[mi] = true;
                    else if (!m.empty()) throw std::invalid_argument("unknown method '" + m + "' (spectral, base, kg, bkg, basecpu)");
                }
            }
            else throw std::invalid_argument("unknown option " + o);
        }
        for (long long p : cl.mods) if (p < 2 || p >= (1LL << 31)) throw std::invalid_argument("prime out of range: " + to_string(p));
    }
    catch (const std::exception& e) {
        printf("Error: %s\n%s", e.what(), BL_USAGE);
        return false;
    }
    return true;
}

int main(int argc, char** argv)
{
    // Spectral vs the Hessenberg-Krylov and Keller-Gehrig baselines on identical matrices, for each prime.
    vector<long long> mods = {
        131071,       // 2^17 - 1:  p-1 = 2 * 3 * 5 * 17 * 257
        524287,       // 2^19 - 1:  p-1 = 2 * 3^3 * 7 * 19 * 73
        565127,       // safe:      p-1 = 2 * 282563
        653659,       //            p-1 = 2 * 3 * 108943
        100000007,    //            p-1 = 2 * 491 * 101833
        2013265921,   // BabyBear:  p-1 = 2^27 * 3 * 5 (every stage direct)
        2147483579    // largest safe prime below 2^31: p-1 = 2 * 1073741789
    };
    ExperimentConfig cfg;
    cfg.N_values = { 500, 1000, 2000, 4000, 8000, 16000 };
    cfg.trials = 5;                // median of 5 runs per N (after one untimed warm-up)
    cfg.cpu_threads = 0;           // 0 = all threads; e.g. 1, 2, 4, 8, 16, 32 for scaling runs
    cfg.base_cpu_limit = 5000;     // Hessenberg-Krylov baseline on the CPU only for N < 5000 (too slow above)
    // Smallest sizes that run on the GPU, the same for all methods (below them the CPU is faster)
    g_bl_policy.gemm = 128;        // products with m*k*n >= 128^3 and powers of n >= 128
    g_bl_policy.rref = 512;        // eliminations with rows*cols >= 512^2
    g_bl_policy.hess = 1000;       // Hessenberg-Krylov pipelines (reduction, charpoly, eigenvectors) with n >= 1000
    // Spectral implementation switches (defaults: the paper's configuration; its full descent: cutoff = 0, kg_min = 0)
    g_spec.kg_min = 200;           // after stage 1: blocks >= kg_min at stages with d > 7 finished by Keller-Gehrig on X
    g_spec.cutoff = 1000;          // after stage 1: other blocks < cutoff finished by one Hessenberg-Krylov solve of X
    g_spec.local_bkg = true;       // those Keller-Gehrig solves: block Keller-Gehrig (false: classic)

    BlCmdLine cl;
    if (!bl_parse_cmdline(argc, argv, cfg, cl)) return 2;
    if (!cl.mods.empty()) mods = cl.mods;
    bool all_passed = true;
    for (long long p : mods) {
        MOD = p;
        MOD_magic = (~0ULL) / (unsigned long long)MOD;
        printf("\n======================================================================\n");
        printf("Spectral vs baselines for MOD = %lld   (MOD-1 = %s)\n", MOD, ex_factor_text((unsigned long long)MOD).c_str());
        printf("======================================================================\n");
        if (cl.selftest) {
            bool ok = gpu_primitives_self_test();   // GPU vs CPU, bit for bit; a failing primitive runs on the CPU
            ok = method_self_test(0) && ok;         // baseline
            ok = spectral_self_test() && ok;
            ok = method_self_test(1) && ok;         // Keller-Gehrig
            ok = method_self_test(2) && ok;         // block Keller-Gehrig
            all_passed = all_passed && ok;
        }
        if (cl.experiment) EX_BASELINE(cfg);
        if (cl.golden) golden_run(cfg);
        if (g_spec.rule_table) {
            const BL::Field F((BL::u64)MOD);
            const BL::SpecField SF = BL::spec_field(F);
            for (int N : cfg.N_values) printf("  N=%d: rule picks D=%llu\n", N, (unsigned long long)BL::wide_choose(F, SF, N));
        }
    }
    if (cl.selftest && argc > 1) printf("\n[Self-tests] %s\n", all_passed ? "ALL PASSED" : "SOME CHECKS FAILED");
    return (argc > 1 && !all_passed) ? 1 : 0;
}
