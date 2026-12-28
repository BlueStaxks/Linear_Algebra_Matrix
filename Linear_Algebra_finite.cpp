// =====================================================================================================
//  Linear_Algebra_finite.cpp  --  linear algebra and diagonalization over F_p, sequential C++17
//
//  The sequential version of Linear_Algebra_finite_parallel.cu, the CUDA code behind
//  paper/spectral_diagonalization.pdf: the same algorithms and steps (differences below), on one CPU thread,
//  without GPU, TBB or any other library. Function names follow the CUDA code.
//
//    matrix_diagonalize_spectral(A, R)   the Spectral algorithm of the paper
//    matrix_diagonalize_baseline(A, R)   Hessenberg-Krylov
//    matrix_diagonalize_kg(A, R)         Keller-Gehrig (Krylov with matrix products)
//    matrix_diagonalize_bkg(A, R)        block Keller-Gehrig (BKG, the paper's reference method)
//
//  A: n x n (vector<vector<long long>>, entries taken mod MOD). R.S (n x n, row-major) and R.lam satisfy
//  A S = S diag(lam) with S invertible. MOD is a prime below 2^31. A must be diagonalizable over F_p, which
//  holds exactly when A^p = A (Theorem 2 of the paper); otherwise the methods throw std::runtime_error.
//  Also: products, powers, rank, determinant, inverse, null space and Ax = b over F_p (section "Library").
//
//  Build:  g++ -O2 -std=c++17 Linear_Algebra_finite.cpp -o la_finite     (MSVC: cl /O2 /std:c++17 /EHsc)
//  Run:    la_finite                   self-tests (13 primes), then a timing comparison of the four methods
//          la_finite test              self-tests only
//          la_finite p n [method]      one random diagonalizable n x n matrix mod p, every method or one of
//                                      spectral, bkg, kg, hk, timed and checked exactly
//
//  Differences from the CUDA code: products, eliminations and the Hessenberg reduction are the plain sequential
//  algorithms (the CUDA code's blocked and GPU versions compute the same matrices); random numbers come from one
//  seeded generator (set_seed), so runs are reproducible; the CUDA rule that sends a direct stage's few
//  medium-sized blocks to block Keller-Gehrig, which only applies with many CPU threads, is left out; block
//  Keller-Gehrig evaluates det P at every point of F_p only when it must (r >= p), where the CUDA code also does so
//  for p <= 4 r when the p matrices P(x) (with the powers of the points) take at most 4 n^2 words, because its
//  batch of p determinants on the GPU costs less than interpolation and root finding there; the CUDA
//  code takes the block of a projector level in chunks when it does not fit whole in the device memory, and does
//  not use a block of fewer than 64 vectors that does not fit (its level is then solved as here after a block that
//  is not exact); matrix powers use sliding windows of up to four bits, as the CUDA code does on the CPU (on the GPU
//  it runs the shortest addition chain it finds), every stage of a tower has its own chain (the CUDA code joins
//  stages of the whole-matrix tower into one chain when that saves products), and a wider attempt of the wide split
//  is not checked against the device memory.
//  Timings of this file are sequential CPU timings. They do not reproduce the paper's GPU comparison, where
//  Spectral gains from tensor-core matrix products.
//
// =====================================================================================================
#include <algorithm>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <iterator>
#include <map>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#ifdef _MSC_VER
#include <intrin.h>
#endif

using namespace std;

typedef std::uint32_t u32;
typedef std::uint64_t u64;

long long MOD = 65537;                        // the prime p of F_p (2 <= p < 2^31), used by every method

// ---- Random numbers: one generator with a fixed seed (set_seed changes it) ----
inline std::mt19937_64& rand_engine() { static std::mt19937_64 g(20261212ULL); return g; }
inline void set_seed(unsigned long long seed) { rand_engine().seed(seed); }
inline long long get_rand(long long mod) { return (long long)(rand_engine()() % (unsigned long long)mod); }

// High 64 bits of a 64 x 64-bit product.
inline u64 mulhi64(u64 a, u64 b) {
#if defined(__SIZEOF_INT128__)
    return (u64)(((unsigned __int128)a * b) >> 64);
#elif defined(_MSC_VER) && (defined(_M_X64) || defined(_M_ARM64))
    return __umulh(a, b);
#else
    const u64 a0 = (u32)a, a1 = a >> 32, b0 = (u32)b, b1 = b >> 32;
    const u64 p00 = a0 * b0, p01 = a0 * b1, p10 = a1 * b0, p11 = a1 * b1;
    const u64 mid = (p00 >> 32) + (u32)p01 + (u32)p10;
    return p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32);
#endif
}

namespace BL {

    typedef std::vector<u32> Poly;    // coefficients low -> high, no leading zeros; zero polynomial = empty

    // ---------------------------------------------------------------------------------------------------
    //  Field arithmetic mod p (p < 2^31, residues stored as 32-bit values)
    // ---------------------------------------------------------------------------------------------------
    struct Field {
        u64 p, magic, c32;            // magic = floor((2^64 - 1) / p), c32 = 2^32 mod p
        int fold;                     // products of residues that fit on top of a value below 2^63
        explicit Field(u64 mod) : p(mod), magic(~0ULL / mod), c32((1ULL << 32) % mod) {
            const u64 q = (mod - 1) * (mod - 1);
            fold = q ? (int)std::min<u64>((1ULL << 63) / q, (u64)INT_MAX) : INT_MAX;
        }
        // v mod p for any 64-bit v (Barrett; one correction step is always enough)
        u64 red(u64 v) const { const u64 r = v - mulhi64(v, magic) * p; return r >= p ? r - p : r; }
        u64 mul(u64 a, u64 b) const { return red(a * b); }
        u64 add(u64 a, u64 b) const { const u64 s = a + b; return s >= p ? s - p : s; }
        u64 sub(u64 a, u64 b) const { return a >= b ? a - b : a + p - b; }
        u64 neg(u64 a) const { return a ? p - a : 0; }
        // v -> (v >> 32) (2^32 mod p) + (v mod 2^32): the same residue, below 2^63 (sums of products use it)
        u64 fold64(u64 v) const { return (v >> 32) * c32 + (v & 0xFFFFFFFFULL); }
        u64 inv(u64 a) const {        // a^{-1}: binary extended Euclid
            a %= p;
            if (a == 0) throw std::invalid_argument("attempted to invert 0 mod p");
            if (p == 2) return 1;
            const u32 P = (u32)p;
            u32 u = (u32)a, v = P, x1 = 1u, x2 = 0u;
            while (u != 1u && v != 1u) {
                while (!(u & 1u)) { u >>= 1; x1 = (x1 & 1u) ? (u32)(((u64)x1 + P) >> 1) : x1 >> 1; }
                while (!(v & 1u)) { v >>= 1; x2 = (x2 & 1u) ? (u32)(((u64)x2 + P) >> 1) : x2 >> 1; }
                if (u >= v) { u -= v; x1 = x1 >= x2 ? x1 - x2 : x1 + P - x2; }
                else { v -= u; x2 = x2 >= x1 ? x2 - x1 : x2 + P - x1; }
            }
            return u == 1u ? x1 : x2;
        }
        u64 pw(u64 a, u64 e) const {
            u64 r = 1 % p;
            a %= p;
            for (; e; e >>= 1, a = mul(a, a)) if (e & 1) r = mul(r, a);
            return r;
        }
    };

    // dst[j] = src[j] + a x[j] for j < len (src null: dst = a x); Shoup's multiplication by the fixed a:
    // q = floor(a' x / 2^32) with a' = floor(a 2^32 / p) is the quotient or one less, so a x - q p lies in [0, 2p).
    inline void axpy(const Field& F, u32* dst, const u32* src, const u32* x, u32 a, int len) {
        const u32 p = (u32)F.p, ash = (u32)(((u64)a << 32) / F.p);
        if (src) {
            for (int j = 0; j < len; ++j) {
                const u32 q = (u32)(((u64)ash * x[j]) >> 32);
                u32 t = a * x[j] - q * p;                      // exact value mod 2^32
                t = t >= p ? t - p : t;
                t += src[j];
                dst[j] = t >= p ? t - p : t;
            }
        }
        else {
            for (int j = 0; j < len; ++j) {
                const u32 q = (u32)(((u64)ash * x[j]) >> 32);
                const u32 t = a * x[j] - q * p;
                dst[j] = t >= p ? t - p : t;
            }
        }
    }

    // sum_j a[j] b[j] mod p
    inline u32 dot(const Field& F, const u32* a, const u32* b, int len) {
        u64 s = 0;
        int j = 0;
        while (j < len) {
            const int c = std::min(len - j, F.fold);
            u64 t = 0;
            for (const int e = j + c; j < e; ++j) t += (u64)a[j] * b[j];
            s = F.fold64(s + t);
        }
        return (u32)F.red(s);
    }

    // C (m x n, ldc) = / += / -= A (m x k, lda) B (k x n, ldb) for mode 0 / 1 / 2. C must not overlap A or B.
    // Four rows of A against a tile of B's columns; 64-bit sums folded every F.fold steps of k.
    inline void gemm(const Field& F, int m, int k, int n, const u32* A, size_t lda, const u32* B, size_t ldb,
        u32* C, size_t ldc, int mode) {
        if (m <= 0 || n <= 0) return;
        const int JT = 256;
        u64 acc[4][JT];
        for (int j0 = 0; j0 < n; j0 += JT) {
            const int nc = std::min(JT, n - j0);
            for (int i0 = 0; i0 < m; i0 += 4) {
                const int mr = std::min(4, m - i0);
                const u32* a0 = A + (size_t)i0 * lda;
                const u32* a1 = mr > 1 ? a0 + lda : a0;
                const u32* a2 = mr > 2 ? a0 + 2 * lda : a0;
                const u32* a3 = mr > 3 ? a0 + 3 * lda : a0;
                u64* c0 = acc[0]; u64* c1 = acc[1]; u64* c2 = acc[2]; u64* c3 = acc[3];
                for (int j = 0; j < nc; ++j) c0[j] = c1[j] = c2[j] = c3[j] = 0;
                int cnt = 0;
                for (int t = 0; t < k; ++t) {
                    const u64 x0 = a0[t], x1 = a1[t], x2 = a2[t], x3 = a3[t];
                    const u32* b = B + (size_t)t * ldb + j0;
                    for (int j = 0; j < nc; ++j) {
                        const u64 y = b[j];
                        c0[j] += x0 * y; c1[j] += x1 * y; c2[j] += x2 * y; c3[j] += x3 * y;
                    }
                    if (++cnt == F.fold) {
                        cnt = 0;
                        for (int j = 0; j < nc; ++j) {
                            c0[j] = F.fold64(c0[j]); c1[j] = F.fold64(c1[j]); c2[j] = F.fold64(c2[j]); c3[j] = F.fold64(c3[j]);
                        }
                    }
                }
                for (int r = 0; r < mr; ++r) {
                    u32* c = C + (size_t)(i0 + r) * ldc + j0;
                    const u64* s = acc[r];
                    if (mode == 0) for (int j = 0; j < nc; ++j) c[j] = (u32)F.red(s[j]);
                    else if (mode == 1) for (int j = 0; j < nc; ++j) c[j] = (u32)F.add(c[j], F.red(s[j]));
                    else for (int j = 0; j < nc; ++j) c[j] = (u32)F.sub(c[j], F.red(s[j]));
                }
            }
        }
    }

    // ---------------------------------------------------------------------------------------------------
    //  Matrices (row-major residues) and the primitives every method uses
    // ---------------------------------------------------------------------------------------------------
    struct Mat {
        int r = 0, c = 0;
        std::vector<u32> h;
        Mat() {}
        Mat(int rows, int cols) : r(rows), c(cols), h((size_t)rows * cols, 0u) {}
        static Mat from(int rows, int cols, std::vector<u32>&& v) {
            Mat m;
            m.r = rows; m.c = cols; m.h.swap(v);
            if (m.h.size() != m.size()) throw std::logic_error("Mat::from: size");
            return m;
        }
        static Mat identity(int n) { Mat m(n, n); for (int i = 0; i < n; ++i) m.h[(size_t)i * n + i] = 1u; return m; }
        size_t size() const { return (size_t)r * c; }
        bool empty() const { return r == 0 || c == 0; }
        u32* row(int i) { return h.data() + (size_t)i * c; }
        const u32* row(int i) const { return h.data() + (size_t)i * c; }
        u32& at(int i, int j) { return h[(size_t)i * c + j]; }
        u32 at(int i, int j) const { return h[(size_t)i * c + j]; }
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

    // C = A B (mode 0, C created) or C +-= A B (mode 1 / 2, C must exist)
    inline void mul(const Field& F, const Mat& A, const Mat& B, Mat& C, int mode = 0) {
        if (A.c != B.r) throw std::logic_error("mul: inner dimensions differ");
        if (mode == 0) C = Mat(A.r, B.c);
        else if (C.r != A.r || C.c != B.c) throw std::logic_error("mul: output shape");
        if (A.c == 0) return;
        gemm(F, A.r, A.c, B.c, A.h.data(), (size_t)A.c, B.h.data(), (size_t)B.c, C.h.data(), (size_t)C.c, mode);
    }
    inline Mat mul(const Field& F, const Mat& A, const Mat& B) { Mat C; mul(F, A, B, C, 0); return C; }

    // C[:, c0 .. c0 + B.c) = A B
    inline void mul_into(const Field& F, const Mat& A, const Mat& B, Mat& C, int c0) {
        if (A.c != B.r || C.r != A.r || c0 < 0 || c0 + B.c > C.c) throw std::logic_error("mul_into: shapes");
        if (A.r == 0 || B.c == 0) return;
        if (A.c == 0) { for (int i = 0; i < C.r; ++i) std::fill(C.row(i) + c0, C.row(i) + c0 + B.c, 0u); return; }
        gemm(F, A.r, A.c, B.c, A.h.data(), (size_t)A.c, B.h.data(), (size_t)B.c, C.h.data() + c0, (size_t)C.c, 0);
    }

    // out[a][b] = (neg ? -1 : 1) M[ri(a)][ci(b)]
    inline Mat gather(const Field& F, const Mat& M, const Idx& ri, const Idx& ci, bool neg = false) {
        const int nr = ri.size(), nc = ci.size();
        Mat out(nr, nc);
        for (int a = 0; a < nr; ++a) {
            const u32* src = M.row(ri.at(a));
            u32* o = out.row(a);
            if (ci.v) for (int b = 0; b < nc; ++b) o[b] = src[(*ci.v)[(size_t)b]];
            else std::copy(src + ci.lo, src + ci.lo + nc, o);
            if (neg) for (int b = 0; b < nc; ++b) o[b] = (u32)F.neg(o[b]);
        }
        return out;
    }

    inline Mat transpose(const Mat& M) {
        Mat out(M.c, M.r);
        const int TB = 64;
        for (int i0 = 0; i0 < M.r; i0 += TB)
            for (int j0 = 0; j0 < M.c; j0 += TB)
                for (int i = i0; i < std::min(M.r, i0 + TB); ++i)
                    for (int j = j0; j < std::min(M.c, j0 + TB); ++j) out.h[(size_t)j * M.r + i] = M.h[(size_t)i * M.c + j];
        return out;
    }

    inline void add_diag(const Field& F, Mat& M, u32 v) {                       // M[i][i] += v
        for (int i = 0; i < std::min(M.r, M.c); ++i) { u32& e = M.at(i, i); e = (u32)F.add(e, v); }
    }
    inline void add_at(const Field& F, Mat& M, const std::vector<int>& rows, int c0, u32 v) {   // M[rows[t]][c0 + t] += v
        for (size_t t = 0; t < rows.size(); ++t) { u32& e = M.at(rows[t], c0 + (int)t); e = (u32)F.add(e, v); }
    }
    inline void scatter_rows(const Field& F, Mat& dst, const std::vector<int>& rows, const Mat& src, bool neg) {   // dst[rows[a]] = +-src[a]
        for (size_t a = 0; a < rows.size(); ++a) {
            u32* o = dst.row(rows[a]);
            const u32* in = src.row((int)a);
            for (int b = 0; b < src.c; ++b) o[b] = neg ? (u32)F.neg(in[b]) : in[b];
        }
    }
    inline void copy_cols(Mat& dst, int c0, const Mat& src) {                   // dst[:, c0 .. c0 + src.c) = src
        for (int i = 0; i < src.r; ++i) std::copy(src.row(i), src.row(i) + src.c, dst.row(i) + c0);
    }
    inline bool is_scalar(const Mat& M, u32& val) {                             // M = val I ?
        val = 0;
        if (M.empty()) return true;
        if (M.r != M.c) return false;
        val = M.h[0];
        for (int i = 0; i < M.r; ++i) {
            const u32* r = M.row(i);
            for (int j = 0; j < M.c; ++j) if (r[j] != (i == j ? val : 0u)) return false;
        }
        return true;
    }
    // Columns scaled so that their first nonzero entry is 1; piv[c] = that row.
    inline void norm_cols(const Field& F, Mat& Z, std::vector<int>& piv) {
        piv.assign((size_t)Z.c, -1);
        for (int c = 0; c < Z.c; ++c) {
            int r = 0;
            while (r < Z.r && Z.at(r, c) == 0u) ++r;
            if (r >= Z.r) continue;
            piv[(size_t)c] = r;
            const u64 inv = F.inv(Z.at(r, c));
            for (int i = r; i < Z.r; ++i) Z.at(i, c) = (u32)F.mul(Z.at(i, c), inv);
        }
    }
    inline std::vector<int> complement(int n, const std::vector<int>& pc) {      // sorted complement of pc in 0..n-1
        std::vector<char> used((size_t)n, 0);
        for (int c : pc) used[(size_t)c] = 1;
        std::vector<int> fc;
        for (int j = 0; j < n; ++j) if (!used[(size_t)j]) fc.push_back(j);
        return fc;
    }

    // In-place reduced row echelon form (Gauss-Jordan, the first nonzero row as pivot). Rows 0..rank-1 become the
    // nonzero RREF rows, the others zero; pc[t] = pivot column of row t. Returns the rank.
    inline int rref(const Field& F, int rows, int cols, u32* M, std::vector<int>& pc) {
        pc.clear();
        int rho = 0;
        for (int c = 0; c < cols && rho < rows; ++c) {
            int piv = -1;
            for (int r = rho; r < rows; ++r) if (M[(size_t)r * cols + c]) { piv = r; break; }
            if (piv < 0) continue;
            u32* Mp = M + (size_t)rho * cols;
            if (piv != rho) std::swap_ranges(Mp, Mp + cols, M + (size_t)piv * cols);
            axpy(F, Mp + c, nullptr, Mp + c, (u32)F.inv(Mp[c]), cols - c);
            for (int r = 0; r < rows; ++r) {
                if (r == rho) continue;
                u32* Mr = M + (size_t)r * cols;
                const u32 f = Mr[c];
                if (!f) continue;
                axpy(F, Mr + c + 1, Mr + c + 1, Mp + c + 1, (u32)(F.p - f), cols - c - 1);
                Mr[c] = 0u;
            }
            pc.push_back(c);
            ++rho;
        }
        return rho;
    }
    inline int rref(const Field& F, Mat& M, std::vector<int>& pc) { return rref(F, M.r, M.c, M.h.data(), pc); }

    // ---------------------------------------------------------------------------------------------------
    //  Powers: sliding-window exponentiation with the fewest matrix products (window up to 4)
    // ---------------------------------------------------------------------------------------------------
    // Chain for e >= 1 with window w: start at X^(2 start + 1), then steps -1 = square, k >= 0 = multiply by
    // X^(2k + 1). products counts squarings, multiplications and (w > 1) the 2^(w-1) products that build X^2 and
    // the odd powers X^3, ..., X^(2^w - 1).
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
    inline BlPowChain bl_pow_best(u64 e, int wmax) {     // fewest products, narrowest window on ties
        BlPowChain best = bl_pow_chain(e, 1);
        for (int w = 2; w <= wmax; ++w) {
            BlPowChain c = bl_pow_chain(e, w);
            if (c.products < best.products) best = std::move(c);
        }
        return best;
    }
    // The shortest addition chains below are what the CUDA code's device powers run; here they serve only the cost rule
    // of the first split (wide_choose), whose choice must agree with the CUDA code. The powers of this file use
    // sliding windows (matpow), as the CUDA code does on the CPU.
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

    // Candidate chains for X^e, sorted by products: sliding windows w = 1..5 and windowed chains over the
    // shortest addition sequence of their window values (table of odd values below 2^w, w <= 7, pruned greedily; deep:
    // a longer search for the sequences, for large matrices). Cached per exponent.
    struct BlChainCand { BlAddChain C; };
    inline const std::vector<BlChainCand>& bl_chain_candidates(u64 e, bool deep) {
        static std::map<std::pair<u64, bool>, std::vector<BlChainCand>> cache;
        auto it = cache.find({ e, deep });
        if (it != cache.end()) return it->second;
        std::vector<BlChainCand> cs;
        auto push = [&](BlAddChain&& C) {
            if (C.res < 0 || C.ex[(size_t)C.res] != e) return;
            BlChainCand c;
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
        std::stable_sort(cs.begin(), cs.end(), [](const BlChainCand& x, const BlChainCand& y) { return x.C.products() < y.C.products(); });
        return cache.emplace(std::make_pair(e, deep), std::move(cs)).first->second;
    }
    inline Mat matpow(const Field& F, const Mat& X, u64 e) {
        const int v = X.r;
        if (e == 0) return Mat::identity(v);
        const BlPowChain C = bl_pow_best(e, 4);
        std::vector<Mat> odd((size_t)1 << (C.w - 1));
        odd[0] = X;
        if (C.w > 1) {
            const Mat X2 = mul(F, X, X);
            for (size_t k = 1; k < odd.size(); ++k) odd[k] = mul(F, odd[k - 1], X2);
        }
        Mat R = odd[(size_t)C.start];
        for (int s : C.steps) R = mul(F, R, s < 0 ? R : odd[(size_t)s]);
        return R;
    }

} // namespace BL

// =====================================================================================================
//  Polynomials over F_p and eigenvalues (roots of characteristic and minimal polynomials)
// =====================================================================================================
namespace BL {

    inline void ptrim(Poly& a) { while (!a.empty() && a.back() == 0u) a.pop_back(); }
    inline int pdeg(const Poly& a) { return (int)a.size() - 1; }

    inline Poly pmonic(const Field& F, Poly a) {
        ptrim(a);
        if (!a.empty() && a.back() != 1u) axpy(F, a.data(), nullptr, a.data(), (u32)F.inv(a.back()), (int)a.size());
        return a;
    }

    // c = a b (coefficient k = dot of a with the reversed b)
    inline Poly pmul(const Field& F, const Poly& a, const Poly& b) {
        if (a.empty() || b.empty()) return Poly();
        const int la = (int)a.size(), lb = (int)b.size(), nc = la + lb - 1;
        const Poly rb(b.rbegin(), b.rend());
        Poly c((size_t)nc);
        for (int k = 0; k < nc; ++k) {
            const int i0 = std::max(0, k - (lb - 1)), i1 = std::min(k, la - 1);
            c[(size_t)k] = dot(F, &a[(size_t)i0], &rb[(size_t)(lb - 1 - k + i0)], i1 - i0 + 1);
        }
        ptrim(c);
        return c;
    }

    inline Poly psqr(const Field& F, const Poly& a) {
        if (a.empty()) return Poly();
        const int na = (int)a.size(), nc = 2 * na - 1;
        Poly c((size_t)nc);
        const Poly ar(a.rbegin(), a.rend());                  // a_{k-i} = ar_{na-1-k+i}
        for (int k = 0; k < nc; ++k) {
            const int i0 = std::max(0, k - (na - 1));
            const int i1 = (k >= 1) ? (k - 1) / 2 : -1;        // pairs i < k - i
            u64 v = (i1 >= i0) ? dot(F, &a[(size_t)i0], &ar[(size_t)(na - 1 - k + i0)], i1 - i0 + 1) : 0ULL;
            v = F.add(v, v);
            if ((k & 1) == 0) v = F.add(v, F.mul(a[(size_t)k / 2], a[(size_t)k / 2]));
            c[(size_t)k] = (u32)v;
        }
        ptrim(c);
        return c;
    }

    // a = q b + r with deg r < deg b. Returns r; writes q if requested.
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
            axpy(F, ai, ai, b.data(), (u32)(F.p - c), db);
            a[(size_t)i] = 0u;
        }
        a.resize((size_t)db);
        ptrim(a);
        if (q) ptrim(*q);
        return a;
    }

    inline Poly pgcd(const Field& F, Poly a, Poly b) {       // monic gcd
        ptrim(a); ptrim(b);
        while (!b.empty()) {
            Poly r = pdivrem(F, a, b, nullptr);
            a.swap(b);
            b.swap(r);
        }
        return pmonic(F, a);
    }

    inline u32 peval(const Field& F, const Poly& f, u64 x) {  // Horner
        u64 v = 0;
        for (int i = pdeg(f); i >= 0; --i) v = F.red(v * x + f[(size_t)i]);
        return (u32)v;
    }

    // Arithmetic modulo a fixed monic g of degree d >= 2, with Barrett-style division by the precomputed
    // ginv = rev(g)^{-1} mod x^{d-1}.
    struct PolyMod {
        const Field& F;
        Poly g, ginv;
        int d;
        PolyMod(const Field& F_, const Poly& g_) : F(F_), g(g_), d(pdeg(g_)) {
            const int L = d - 1;
            ginv.assign((size_t)std::max(L, 0), 0u);
            if (L > 0) {
                ginv[0] = 1u;
                for (int j = 1; j < L; ++j)                       // ginv_j = -sum_{u<j} g_{d-j+u} ginv_u
                    ginv[(size_t)j] = (u32)F.neg(dot(F, &ginv[0], &g[(size_t)(d - j)], j));
            }
        }
        Poly reduce(Poly c) const {                               // c mod g, deg c <= 2d - 2
            ptrim(c);
            const int N = pdeg(c);
            if (N < d) return c;
            if (N > 2 * d - 2) return pdivrem(F, c, g, nullptr);
            const int qlen = N - d + 1;                           // the quotient has qlen <= d - 1 coefficients
            Poly qrev((size_t)qlen);
            for (int j = 0; j < qlen; ++j)                        // qrev_j = sum_{u<=j} ginv_u c_{N-j+u}
                qrev[(size_t)j] = dot(F, &ginv[0], &c[(size_t)(N - j)], j + 1);
            Poly r((size_t)d);
            for (int t = 0; t < d; ++t) {                         // r_t = c_t - sum_{i<=i1} q_i g_{t-i}, q_i = qrev_{qlen-1-i}
                const int i1 = std::min(t, qlen - 1);
                const u64 s = dot(F, &qrev[(size_t)(qlen - 1 - i1)], &g[(size_t)(t - i1)], i1 + 1);
                r[(size_t)t] = (u32)F.sub(c[(size_t)t], s);
            }
            ptrim(r);
            return r;
        }
        Poly sqrmod(const Poly& a) const { return reduce(psqr(F, a)); }
        Poly mul_xpa(const Poly& a, u64 alpha) const {            // (x + alpha) a mod g
            if (a.empty()) return Poly();
            Poly c(a.size() + 1, 0u);
            for (size_t i = 0; i < a.size(); ++i) c[i + 1] = a[i];
            if (alpha) axpy(F, c.data(), c.data(), a.data(), (u32)alpha, (int)a.size());
            ptrim(c);
            if (pdeg(c) == d) {
                const u32 nl = (u32)F.neg(c[(size_t)d]);
                axpy(F, c.data(), c.data(), g.data(), nl, d);
                c.resize((size_t)d);
                ptrim(c);
            }
            return c;
        }
        Poly powmod_xpa(u64 alpha, u64 e) const {                 // (x + alpha)^e mod g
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
    // (the Hessenberg-Krylov branch of the Spectral algorithm; x^d - mu is square-free because d | p - 1).
    inline Poly filtered_linear_part(const Field& F, const Poly& f, u64 d, u64 mu) {
        const Poly fm = pmonic(F, f);
        if (pdeg(fm) <= 0) return Poly{ 1u };
        if (pdeg(fm) == 1) {                                       // a single root: test it directly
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

    // Roots of a g that splits into distinct linear factors (Cantor-Zassenhaus: gcd(g, (x + alpha)^((p-1)/2) - 1)
    // for random alpha; fields below 1024 elements: every point is evaluated). A g that does not split this way
    // either throws or yields repeated roots (the caller checks).
    inline void cz_roots(const Field& F, const Poly& g0, std::vector<u32>& out) {
        const Poly g = pmonic(F, g0);
        const int d = pdeg(g);
        if (d <= 0) return;
        if (d == 1) { out.push_back((u32)F.neg(g[0])); return; }
        if (F.p < 1024) {
            for (u64 x = 0; x < F.p; ++x) if (peval(F, g, x) == 0u) out.push_back((u32)x);
            return;
        }
        const PolyMod M(F, g);
        const u64 e = (F.p - 1) / 2;
        for (int attempt = 0; attempt < 256; ++attempt) {
            const u64 alpha = (u64)get_rand((long long)F.p);
            Poly h = M.powmod_xpa(alpha, e);                       // (x + alpha)^((p-1)/2) mod g
            if (h.empty()) h.push_back(0u);
            h[0] = (u32)F.sub(h[0], 1u);
            ptrim(h);
            const Poly dd = pgcd(F, g, h);
            const int k = pdeg(dd);
            if (k > 0 && k < d) {
                Poly q;
                pdivrem(F, g, dd, &q);
                cz_roots(F, dd, out);
                cz_roots(F, q, out);
                return;
            }
        }
        throw std::runtime_error("root splitting failed (characteristic polynomial does not split into linear factors over F_p?)");
    }

    // Eigenvalues of the unreduced Hessenberg blocks from their characteristic polynomials fs[j] (monic).
    // A diagonalizable matrix has diagonalizable blocks, and an unreduced block has one eigenvector per eigenvalue,
    // so every fs[j] is a product of distinct linear factors. Roots found in earlier blocks are tested first
    // (Horner); only the remaining factor is split. filt_d > 0: only eigenvalues lambda with lambda^filt_d = mu are
    // accepted (gcd with x^filt_d - mu, the Spectral algorithm's Hessenberg-Krylov filter).
    // roots[j] receives the eigenvalues of block j (ascending); throws if a block is not of that form.
    inline void block_eigenvalues(const Field& F, const std::vector<Poly>& fs, u64 filt_d, u64 mu,
        std::vector<std::vector<u32>>& roots) {
        roots.assign(fs.size(), std::vector<u32>());
        std::vector<u32> known;
        for (size_t j = 0; j < fs.size(); ++j) {
            const Poly& f = fs[j];
            const int m = pdeg(f);
            std::vector<u32>& R = roots[j];
            for (u32 l : known) if (peval(F, f, l) == 0u) R.push_back(l);
            if ((int)R.size() < m) {
                Poly h = f;
                for (u32 l : R) {                                   // divide out the known roots
                    Poly q;
                    const Poly rem = pdivrem(F, h, Poly{ (u32)F.neg(l), 1u }, &q);
                    if (!rem.empty()) throw std::logic_error("block_eigenvalues: known root does not divide");
                    h.swap(q);
                }
                h = pmonic(F, h);
                const Poly g = filt_d ? filtered_linear_part(F, h, filt_d, mu) : h;
                if (pdeg(g) != pdeg(h))
                    throw std::runtime_error("characteristic polynomial of a Hessenberg block has roots outside the expected set (matrix not diagonalizable over F_p)");
                std::vector<u32> nr;
                cz_roots(F, g, nr);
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
//  Hessenberg-Krylov eigen-decomposition (the baseline, and the local solver / Hessenberg-Krylov branch of
//  the Spectral algorithm)
// =====================================================================================================
namespace BL {

    // Hessenberg reduction H = Q^{-1} A Q by Gauss similarity transforms. Step k: pivot = first nonzero of column k at
    // or below row k+1 (rows and columns k+1 and pivot swapped), multipliers m_i = a_i / a_{k+1} (i > k+1),
    // A <- L^{-1} A L with L = I + m e_{k+1}^T, Q <- Q P L. (The CUDA code runs the same steps blocked, in panels of
    // 64 with deferred updates; the arithmetic is exact, so both give the same H and Q.)
    // Q is accumulated transposed: before step k the columns k+1.. of Q are unit vectors e_perm[i], so Q <- Q L only
    // adds m_i at position perm[i] of column k+1.
    inline void hessenberg(const Field& F, int n, u32* H, u32* Q) {
        std::vector<int> perm((size_t)n);
        std::vector<u32> QT((size_t)n * n, 0u), m((size_t)n, 0u);
        for (int i = 0; i < n; ++i) { QT[(size_t)i * n + i] = 1u; perm[(size_t)i] = i; }
        for (int k = 0; k + 2 < n; ++k) {
            int piv = -1;
            for (int i = k + 1; i < n; ++i) if (H[(size_t)i * n + k]) { piv = i; break; }
            if (piv < 0) continue;
            if (piv > k + 1) {
                std::swap_ranges(H + (size_t)(k + 1) * n, H + (size_t)(k + 2) * n, H + (size_t)piv * n);
                for (int r = 0; r < n; ++r) std::swap(H[(size_t)r * n + k + 1], H[(size_t)r * n + piv]);
                std::swap_ranges(QT.begin() + (std::ptrdiff_t)((size_t)(k + 1) * n), QT.begin() + (std::ptrdiff_t)((size_t)(k + 2) * n),
                    QT.begin() + (std::ptrdiff_t)((size_t)piv * n));
                std::swap(perm[(size_t)k + 1], perm[(size_t)piv]);
            }
            bool any = false;
            for (int i = k + 2; i < n && !any; ++i) any = H[(size_t)i * n + k] != 0u;
            if (!any) continue;
            const u64 inv = F.inv(H[(size_t)(k + 1) * n + k]);
            const u32* rk1 = H + (size_t)(k + 1) * n;
            for (int i = k + 2; i < n; ++i) {                       // L^{-1} A: row i -= m_i row k+1
                u32* hi = H + (size_t)i * n;
                m[(size_t)i] = (u32)F.mul(hi[k], inv);
                if (!m[(size_t)i]) continue;
                axpy(F, hi + k + 1, hi + k + 1, rk1 + k + 1, (u32)(F.p - m[(size_t)i]), n - k - 1);
                hi[k] = 0u;
            }
            for (int r = 0; r < n; ++r) {                           // (L^{-1} A) L: column k+1 += sum_i m_i column i
                u32* hr = H + (size_t)r * n;
                hr[k + 1] = (u32)F.add(hr[k + 1], dot(F, hr + k + 2, m.data() + k + 2, n - k - 2));
            }
            u32* qr = QT.data() + (size_t)(k + 1) * n;              // Q L: column k+1 of Q += sum_i m_i e_perm[i]
            for (int i = k + 2; i < n; ++i)
                if (m[(size_t)i]) { u32& q = qr[perm[(size_t)i]]; q = (u32)F.add(q, m[(size_t)i]); }
        }
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) Q[(size_t)j * n + i] = QT[(size_t)i * n + j];
    }

    // Unreduced diagonal blocks of an upper Hessenberg matrix: [b0[j], b1[j]), split at zero subdiagonals.
    inline void hess_blocks(int n, const u32* sub, std::vector<int>& b0, std::vector<int>& b1) {   // sub[i] = H[i][i-1]
        b0.clear(); b1.clear();
        int s = 0;
        for (int i = 1; i <= n; ++i)
            if (i == n || sub[i] == 0u) { b0.push_back(s); b1.push_back(i); s = i; }
    }

    // Characteristic polynomial of an unreduced Hessenberg block (h = the block, size m, h(k,k-1) != 0).
    // Scaled recurrence (no prefix products): Q_0 = 1,
    //    R_k = x Q_{k-1} - sum_{i<k} h(i,k-1) Q_i,   Q_k = R_k / h(k,k-1)  (k < m),   det(xI - h) = s R_m,
    // s = prod h(k,k-1). (The CUDA code blocks this recurrence over k; same polynomial.)
    inline Poly charpoly_block(const Field& F, const u32* H, size_t ldh, int b0, int m) {
        auto h = [&](int i, int j) -> u32 { return H[(size_t)(b0 + i) * ldh + (size_t)(b0 + j)]; };
        if (m == 1) return Poly{ (u32)F.neg(h(0, 0)), 1u };
        std::vector<Poly> Qs((size_t)m);                           // Q_i has i + 1 coefficients
        Qs[0] = Poly{ 1u };
        u64 s = 1;
        Poly R;
        for (int k = 1; k <= m; ++k) {
            R.assign((size_t)k + 1, 0u);
            std::copy(Qs[(size_t)k - 1].begin(), Qs[(size_t)k - 1].end(), R.begin() + 1);      // x Q_{k-1}
            for (int i = 0; i < k; ++i) {
                const u32 hv = h(i, k - 1);
                if (hv) axpy(F, R.data(), R.data(), Qs[(size_t)i].data(), (u32)F.neg(hv), i + 1);
            }
            if (k < m) {
                const u32 hk = h(k, k - 1);
                Qs[(size_t)k].resize((size_t)k + 1);
                axpy(F, Qs[(size_t)k].data(), nullptr, R.data(), (u32)F.inv(hk), k + 1);
                s = F.mul(s, hk);
            }
        }
        axpy(F, R.data(), nullptr, R.data(), (u32)s, m + 1);
        return R;
    }

    // ---------------------------------------------------------------------------------------------------
    // Eigenvectors of an upper Hessenberg matrix H with unreduced diagonal blocks [b0[j], b1[j]), all of them
    // diagonalizable (true when H is). Column c of X is the eigenvector for lam[c] that is zero below block seed[c]
    // (its "seed"); columns must be ordered by seed block, descending. Blocks are processed from the bottom; in
    // block j the unknowns are
    //    S columns (seed j):    homogeneous back-substitution, x_{b1-1} = 1 (an eigenvector of the block),
    //    P columns (seed > j):  particular solution with x_{b1-1} = 0 and the right-hand side from below,
    //                           then x += t x_h(lam) so that the block's top row holds (t from its residual),
    //    E columns:             x_h(lam) for eigenvalues of P columns that are not eigenvalues of the block.
    // Back-substitution: row i gives x_{i-1} = -(sum_{j>=i} (H - lam I)_{ij} x_j) / h_{i,i-1}.
    // ---------------------------------------------------------------------------------------------------
    struct EigCols {                    // columns of one block's back-substitution
        int np = 0, ns = 0;             // X columns [0, np) = P, [np, np+ns) = S
        std::vector<u32> lamE;          // eigenvalues of the E columns
        std::vector<int> pe;            // for each P column: S column (>= 0) or -1-(E column) holding x_h(lam)
    };

    inline EigCols eig_cols_for_block(const std::vector<u32>& lam, const std::vector<int>& seed, int j) {
        EigCols E;
        const int nc = (int)lam.size();
        while (E.np < nc && seed[(size_t)E.np] > j) ++E.np;
        while (E.np + E.ns < nc && seed[(size_t)(E.np + E.ns)] == j) ++E.ns;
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

    // Rows [bt, bb) of the back-substitution for the columns [0, w) of X (ld ldx), summing over rows below up to rlo;
    // the block's top row gives the residual res (zero for a solution).
    inline void ev_rows(const Field& F, int n, const u32* H, int bt, int bb, const u32* hinvn, u32* X, size_t ldx, int w,
        int rlo, const u32* lam, u32* res) {
        if (w <= 0) return;
        std::vector<u64> acc((size_t)w);
        for (int i = bb - 1; i >= bt; --i) {
            std::fill(acc.begin(), acc.end(), 0ULL);
            int cnt = 0;
            const u32* hr = H + (size_t)i * n;
            for (int jj = i; jj < rlo; ++jj) {
                const u64 hv = hr[jj];
                if (!hv) continue;
                const u32* xr = X + (size_t)jj * ldx;
                for (int c = 0; c < w; ++c) acc[(size_t)c] += hv * xr[c];
                if (++cnt == F.fold) { cnt = 0; for (auto& a : acc) a = F.fold64(a); }
            }
            const u32* xi = X + (size_t)i * ldx;
            u32* xo = i > bt ? X + (size_t)(i - 1) * ldx : nullptr;
            for (int c = 0; c < w; ++c) {
                const u64 v = F.sub(F.red(acc[(size_t)c]), F.mul(lam[c], xi[c]));
                if (xo) xo[c] = (u32)F.mul(v, hinvn[i]);
                else res[c] = (u32)v;
            }
        }
    }

    inline void hess_eigvecs(const Field& F, int n, const u32* H, const std::vector<int>& b0, const std::vector<int>& b1,
        const std::vector<u32>& lam, const std::vector<int>& seed, u32* X) {
        const int nc = (int)lam.size();
        std::fill(X, X + (size_t)n * nc, 0u);
        std::vector<u32> hinvn((size_t)n, 0u);                       // -1 / h(i, i-1)
        for (int i = 1; i < n; ++i) { const u32 hv = H[(size_t)i * n + i - 1]; if (hv) hinvn[(size_t)i] = (u32)F.neg(F.inv(hv)); }
        std::vector<u32> res((size_t)nc), XE, resE;
        for (int j = (int)b0.size() - 1; j >= 0; --j) {
            const int bt = b0[(size_t)j], bb = b1[(size_t)j];
            const EigCols E = eig_cols_for_block(lam, seed, j);
            const int na = E.np + E.ns, ne = (int)E.lamE.size();
            for (int c = E.np; c < na; ++c) X[(size_t)(bb - 1) * nc + c] = 1u;   // seeds (P columns: 0)
            std::fill(res.begin(), res.end(), 0u);
            ev_rows(F, n, H, bt, bb, hinvn.data(), X, (size_t)nc, na, n, lam.data(), res.data());
            if (ne > 0) {                                            // x_h for the E eigenvalues
                XE.assign((size_t)n * ne, 0u);
                resE.assign((size_t)ne, 0u);
                for (int e = 0; e < ne; ++e) XE[(size_t)(bb - 1) * ne + e] = 1u;
                ev_rows(F, n, H, bt, bb, hinvn.data(), XE.data(), (size_t)ne, ne, bb, E.lamE.data(), resE.data());
            }
            for (int c = E.np; c < na; ++c)
                if (res[(size_t)c]) throw std::runtime_error("eigenvalue of a Hessenberg block has no eigenvector (not diagonalizable over F_p)");
            std::vector<u32> tc((size_t)E.np, 0u);                   // x += t x_h on the block's rows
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
            for (int i = bt; i < bb; ++i) {
                u32* xr = X + (size_t)i * nc;
                for (int c = 0; c < E.np; ++c) {
                    const int pe = E.pe[(size_t)c];
                    if (pe >= 0 || !tc[(size_t)c]) continue;
                    xr[c] = (u32)F.add(xr[c], F.mul(tc[(size_t)c], XE[(size_t)i * ne + (size_t)(-1 - pe)]));
                }
            }
        }
    }

    // ---------------------------------------------------------------------------------------------------
    // Hessenberg-Krylov eigen-decomposition of a diagonalizable v x v matrix C:
    //   H = Q^{-1} C Q; unreduced blocks of H; characteristic polynomial of every block; eigenvalues block by block
    //   (filter gcd(f, x^filt_d - mu) if filt_d > 0, Cantor-Zassenhaus); eigenvectors of H for all eigenvalues at
    //   once (back-substitution); Z = Q Y. Columns of Z are grouped by eigenvalue, ascending.
    // ---------------------------------------------------------------------------------------------------
    struct HkResult {
        std::vector<u32> roots;     // distinct eigenvalues, ascending
        std::vector<int> mult;      // multiplicity (= eigenspace dimension) of each
        std::vector<int> offs;      // eigenvalue i owns the columns offs[i] .. offs[i+1]-1 of Z
        Mat Z;                      // v x v
        double t_hess = 0, t_charpoly = 0, t_roots = 0, t_eigvec = 0, t_backtf = 0;
    };

    typedef std::chrono::steady_clock clk;
    inline double secs_since(clk::time_point a) { return std::chrono::duration<double>(clk::now() - a).count(); }

    // Eigenvalues -> columns: work order (by seed block, descending) for the back-substitution, and the output order
    // (by eigenvalue ascending, then seed descending). Fills R.roots/mult/offs; returns perm[work] = output column.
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

    inline void hk_eigen(const Field& F, const Mat& C, u64 filt_d, u64 mu, HkResult& R) {
        const int v = C.r;
        clk::time_point t = clk::now();
        std::vector<u32> H(C.h), Q((size_t)v * v);
        hessenberg(F, v, H.data(), Q.data());
        R.t_hess = secs_since(t); t = clk::now();
        std::vector<u32> sub((size_t)v, 0u);
        for (int i = 1; i < v; ++i) sub[(size_t)i] = H[(size_t)i * v + i - 1];
        std::vector<int> b0, b1;
        hess_blocks(v, sub.data(), b0, b1);
        std::vector<Poly> fs(b0.size());
        for (size_t j = 0; j < b0.size(); ++j) fs[j] = charpoly_block(F, H.data(), (size_t)v, b0[j], b1[j] - b0[j]);
        R.t_charpoly = secs_since(t); t = clk::now();
        std::vector<std::vector<u32>> roots;
        block_eigenvalues(F, fs, filt_d, mu, roots);
        std::vector<u32> lam;
        std::vector<int> seed;
        const std::vector<int> perm = hk_columns(roots, lam, seed, R);
        R.t_roots = secs_since(t); t = clk::now();
        std::vector<u32> X((size_t)v * v), Y((size_t)v * v);
        hess_eigvecs(F, v, H.data(), b0, b1, lam, seed, X.data());
        for (int i = 0; i < v; ++i)                                  // to the output column order
            for (int c = 0; c < v; ++c) Y[(size_t)i * v + perm[(size_t)c]] = X[(size_t)i * v + c];
        R.t_eigvec = secs_since(t); t = clk::now();
        R.Z = mul(F, Mat::from(v, v, std::move(Q)), Mat::from(v, v, std::move(Y)));
        R.t_backtf = secs_since(t);
    }

} // namespace BL

// The result of every method: S (n x n, row-major, columns = eigenvectors) and the eigenvalues lam (column order),
// A S = S diag(lam).
struct BlFlatOut {
    int n = 0;
    std::vector<u32> S, lam;
    u32 s(size_t i, size_t j) const { return S[i * (size_t)n + j]; }
    void clear() { n = 0; S.clear(); lam.clear(); }
};

namespace BL {
    // Square input matrix as residues mod p.
    inline Mat load_input(const Field& F, const vector<vector<long long>>& A) {
        const int n = (int)A.size();
        Mat m(n, n);
        for (int i = 0; i < n; ++i) {
            if ((int)A[(size_t)i].size() != n) throw std::invalid_argument("matrix is not square");
            for (int j = 0; j < n; ++j) {
                long long v = A[(size_t)i][(size_t)j] % (long long)F.p;
                if (v < 0) v += (long long)F.p;
                m.h[(size_t)i * n + j] = (u32)v;
            }
        }
        return m;
    }
    inline void emit_output(BlFlatOut& R, int n, Mat&& M, const std::vector<u32>& lam) {
        if (M.r != n || M.c != n || (int)lam.size() != n) throw std::logic_error("output: S is not n x n");
        R.n = n;
        R.S.swap(M.h);
        R.lam = lam;
    }
    inline Field field_of_MOD(const char* who) {
        if (MOD < 2 || MOD >= (1LL << 31)) throw std::invalid_argument(std::string(who) + ": MOD must be a prime below 2^31");
        return Field((u64)MOD);
    }
} // namespace BL

// =====================================================================================================
//  BASELINE  --  matrix_diagonalize_baseline(A, R, &times): S^{-1} A S = diag(lam) by the standard
//  Hessenberg-Krylov pipeline (hk_eigen):
//    1. Hessenberg reduction   H = Q^{-1} A Q
//    2. characteristic polynomials of the unreduced blocks
//    3. eigenvalues block by block (Cantor-Zassenhaus)
//    4. eigenvectors of H, all eigenvalues at once (back-substitution)
//    5. back-transform   S = Q Y
// =====================================================================================================
struct BaselineTimes {
    double hess = 0, charpoly = 0, roots = 0, eigvec = 0, backtf = 0, total = 0;
    int distinct = 0;                            // number of distinct eigenvalues
};

inline void matrix_diagonalize_baseline(const vector<vector<long long>>& A, BlFlatOut& Out, BaselineTimes* times = nullptr) {
    using namespace BL;
    BaselineTimes tloc;
    BaselineTimes& T = times ? *times : tloc;
    T = BaselineTimes();
    Out.clear();
    const int n = (int)A.size();
    if (n == 0) return;
    const Field F = field_of_MOD("Baseline");
    const clk::time_point t0 = clk::now();
    const Mat M = load_input(F, A);
    HkResult R;
    hk_eigen(F, M, 0, 0, R);
    std::vector<u32> lam((size_t)n, 0u);
    for (size_t i = 0; i + 1 < R.offs.size(); ++i)
        for (int s = R.offs[i]; s < R.offs[i + 1]; ++s) lam[(size_t)s] = R.roots[i];
    emit_output(Out, n, std::move(R.Z), lam);
    T.hess = R.t_hess; T.charpoly = R.t_charpoly; T.roots = R.t_roots; T.eigvec = R.t_eigvec; T.backtf = R.t_backtf;
    T.total = secs_since(t0);
    T.distinct = (int)R.roots.size();
}

// =====================================================================================================
//  KELLER-GEHRIG BASELINE  --  matrix_diagonalize_kg(A, R, &times)
//  Krylov with matrix products (Keller-Gehrig 1985): K = [v, Av, ..., A^n v] by doubling, the columns so far
//  multiplied by A, A^2, A^4, ... (ceil(log2(n+1)) - 1 squarings); one row reduction of K gives the minimal
//  polynomial mu of v; its roots lambda_i; the eigenvectors X = K Q at once (column i of Q = coefficients of
//  mu(x) / (x - lambda_i)), in the original coordinates (no back-transformation).
//  Repeated eigenvalues (or v without a component in some eigenspace) leave a Krylov space smaller than F^n:
//  the row reduction, applied to A as well, gives the induced matrix A' on the quotient F^n / span K and the
//  coordinates needed to lift its eigenvectors; A' is solved the same way. When the Krylov space has less than
//  half the dimension (eigenvalues of high multiplicity), the eigenspaces come from a block of random vectors and
//  the spectral projectors mu(A) / ((A - lambda_i) mu'(lambda_i)) instead.
// =====================================================================================================
struct KgTimes {
    double krylov = 0, minpoly = 0, roots = 0, eigvec = 0, quotient = 0, total = 0;
    int levels = 0;             // Krylov solves (1: the Krylov space of one vector was everything)
    int block_levels = 0;       // projector levels: eigenspaces from spectral projectors applied to a block of vectors
                                // (eigenvalues of high multiplicity; block Keller-Gehrig: quotients with the eigenvalues
                                // known, see BL::kg_level)
    int block_misses = 0;       // projector blocks not used (not exact, mu(A) V != 0): the level was done otherwise
    int squarings = 0;          // matrix squarings of the doublings
    int distinct = 0;           // distinct eigenvalues
    int block = 0;              // block Keller-Gehrig: block size s of the top level (0: classic, one vector)
    int redraws = 0;            // block Keller-Gehrig: random blocks that were not generic and were drawn again
    int all_points = 0;         // block Keller-Gehrig: levels with det P at every point of F_p (r >= p, or
                                // p <= g_bkg_all_points r when the p matrices P(x) and the powers of the points,
                                // p (s^2 + D + 1) words, take at most 4 n^2)
    int fallbacks = 0;          // block Keller-Gehrig: levels done by the classic method (block size 1, or BL_BKG_TRIES
                                // non-generic blocks in a row)
};
typedef KgTimes BkgTimes;       // block Keller-Gehrig: same phases, "minpoly" = characteristic polynomial of the block form

namespace BL {

    struct KgCtx {
        const Field& F;
        KgTimes& T;
        u64 seed = 0;               // nonzero: random vectors from a deterministic stream (inside the Spectral algorithm)
        u64 ctr = 0;
        bool block = false;         // block Keller-Gehrig levels (bkg_level; the classic level only after BL_BKG_TRIES
                                    // non-generic random blocks)
    };

    inline u64 kg_mix64(u64 z) {                                 // splitmix64 finalizer
        z += 0x9E3779B97F4A7C15ULL;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    }

    inline Mat kg_random(KgCtx& C, int r, int c) {
        std::vector<u32> v((size_t)r * c);
        if (C.seed) {
            const u64 s = kg_mix64(C.seed ^ (++C.ctr * 0xD1B54A32D192ED03ULL));
            for (size_t i = 0; i < v.size(); ++i) v[i] = (u32)(kg_mix64(s + i) % C.F.p);
        }
        else for (auto& x : v) x = (u32)get_rand((long long)C.F.p);
        return Mat::from(r, c, std::move(v));
    }

    static const int BL_KG_WIDE = 512;                           // a block of at least this many vectors: thin Krylov
                                                                 // products (kg_krylov)

    // [V, A V, ..., A^(L-1) V] (n x L s, block t = A^t V) by doubling: columns [w, 2w) = A^(w/s) * columns [0, w).
    // The doubling's products do the same work as the L - 1 thin products A (A^t V) and its ceil(log2 L) - 1
    // squarings come on top; they pay off by making the products wide. For L <= 4 (at most one squaring) or a wide
    // block (s >= BL_KG_WIDE: each thin product is wide already) the thin products are taken instead.
    inline Mat kg_krylov(KgCtx& C, const Mat& A, const Mat& V, int L) {
        const int n = A.r, s = V.c, cols = L * s;
        Mat K(n, cols);
        for (int i = 0; i < n; ++i) std::copy(V.row(i), V.row(i) + s, K.row(i));
        const bool thin = L <= 4 || s >= BL_KG_WIDE;
        Mat P;                                                   // A^(w/s), squared after each doubling
        for (int w = s; w < cols;) {
            const int c = thin ? s : std::min(w, cols - w);
            const Mat& Pm = P.empty() ? A : P;
            gemm(C.F, n, n, c, Pm.h.data(), (size_t)n, K.h.data() + (thin ? w - s : 0), (size_t)cols, K.h.data() + w,
                (size_t)cols, 0);
            w += c;
            if (!thin && w < cols) { P = mul(C.F, Pm, Pm); ++C.T.squarings; }
        }
        return K;
    }

    // Row reduction of a basis matrix B (n x b, columns independent up to the first dependent one), with pivots
    // only in its own columns: rank r, pivot row of column t (t < r), the other rows (quotient coordinates), and
    // the reduced column `ccol` (coordinates of that column in columns 0..r-1; -1: none, -2: column r).
    // With quotient: the same row operations T applied to A as well: A' = (T A)[crow, crow] (the matrix induced
    // on F^n / span B in the coordinates crow) and H = (T A)[prow, crow] (coordinates in the basis).
    struct KgReduced {
        int r = 0;
        std::vector<int> prow, crow;
        std::vector<u32> coord;
        Mat Aq, H;
    };

    inline void kg_reduce(KgCtx& C, const Mat& B, int ccol, const Mat& A, bool quotient, KgReduced& out) {
        const Field& F = C.F;
        const int n = B.r, b = B.c, w = b + (quotient ? n : 0);
        std::vector<u32> M((size_t)n * w);
        for (int i = 0; i < n; ++i) {
            std::copy(B.row(i), B.row(i) + b, M.begin() + (std::ptrdiff_t)((size_t)i * w));
            if (quotient) std::copy(A.row(i), A.row(i) + n, M.begin() + (std::ptrdiff_t)((size_t)i * w + b));
        }
        std::vector<char> ispiv((size_t)n, 0);
        out.prow.clear();
        for (int c = 0; c < b; ++c) {                            // Gauss-Jordan, rows stay in place
            int piv = -1;
            for (int r = 0; r < n; ++r)
                if (!ispiv[(size_t)r] && M[(size_t)r * w + c]) { piv = r; break; }
            if (piv < 0) continue;
            if (c != (int)out.prow.size()) throw std::logic_error("KG: basis columns are not independent up to the rank");
            u32* Mp = M.data() + (size_t)piv * w;
            axpy(F, Mp + c, nullptr, Mp + c, (u32)F.inv(Mp[c]), w - c);
            for (int r = 0; r < n; ++r) {
                if (r == piv) continue;
                u32* Mr = M.data() + (size_t)r * w;
                const u32 mr = Mr[c];
                if (!mr) continue;
                axpy(F, Mr + c + 1, Mr + c + 1, Mp + c + 1, (u32)(F.p - mr), w - c - 1);
                Mr[c] = 0u;
            }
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
        out.Aq = Mat(); out.H = Mat();
        if (quotient && q > 0) {
            out.Aq = Mat(q, q);
            out.H = Mat(out.r, q);
            for (int a = 0; a < q; ++a)
                for (int c2 = 0; c2 < q; ++c2) out.Aq.at(a, c2) = M[(size_t)out.crow[(size_t)a] * w + b + out.crow[(size_t)c2]];
            for (int t = 0; t < out.r; ++t)
                for (int c2 = 0; c2 < q; ++c2) out.H.at(t, c2) = M[(size_t)out.prow[(size_t)t] * w + b + out.crow[(size_t)c2]];
        }
    }

    // mu = x^r + sum_{t<r} a_t x^t (mu[r] = 1). Q (r x r): column i = coefficients of mu(x) / (x - lam_i),
    // optionally times 1 / mu'(lam_i) (then Q gives the spectral projectors' coefficients).
    inline Mat kg_lagrange(const Field& F, const std::vector<u32>& mu, const std::vector<u32>& lam, const std::vector<u32>* dinv) {
        const int r = (int)lam.size();
        Mat Q(r, r);
        std::vector<u64> b((size_t)r, 1);
        for (int t = r; t >= 1; --t) {                           // b_(t-1) = a_t + lam b_t, b_(r-1) = 1
            u32* row = Q.row(t - 1);
            for (int i = 0; i < r; ++i) {
                if (t < r) b[(size_t)i] = F.add(mu[(size_t)t], F.mul(lam[(size_t)i], b[(size_t)i]));
                row[i] = (u32)(dinv ? F.mul(b[(size_t)i], (*dinv)[(size_t)i]) : b[(size_t)i]);
            }
        }
        return Q;
    }

    // 1 / mu'(lam_i) for the distinct roots lam of mu.
    inline std::vector<u32> kg_dinv(const Field& F, const std::vector<u32>& mu, const std::vector<u32>& lam) {
        const int r = (int)lam.size();
        std::vector<u32> d((size_t)r);
        for (int i = 0; i < r; ++i) {
            u64 v = 0;
            for (int t = r; t >= 1; --t) v = F.add(F.mul(v, lam[(size_t)i]), F.mul((u64)t % F.p, mu[(size_t)t]));
            if (!v) throw std::runtime_error("KG: repeated root of the minimal polynomial (A not diagonalizable over F_p?)");
            d[(size_t)i] = (u32)F.inv(v);
        }
        return d;
    }

    // Vd (r x r) = diag(1/mu'(lam_i)) [lam_i^t]: Krylov coordinates -> eigenvector coordinates (inverse of Q).
    inline Mat kg_vander(const Field& F, const std::vector<u32>& lam, const std::vector<u32>& dinv) {
        const int r = (int)lam.size();
        Mat V(r, r);
        for (int i = 0; i < r; ++i) {
            u64 x = dinv[(size_t)i];
            for (int t = 0; t < r; ++t) { V.at(i, t) = (u32)x; x = F.mul(x, lam[(size_t)i]); }
        }
        return V;
    }

    inline Mat kg_concat(const Mat& L, const Mat& R) {           // [L | R]
        const int n = L.r, a = L.c, b = R.c;
        Mat S(n, a + b);
        for (int i = 0; i < n; ++i) {
            std::copy(L.row(i), L.row(i) + a, S.row(i));
            std::copy(R.row(i), R.row(i) + b, S.row(i) + a);
        }
        return S;
    }

    // Eigenvectors of A for the quotient's eigenpairs (Sq, lq): x = E_crow s' + Bas b' with Bas (n x r) eigenvectors
    // for lb, b'_i = -beta_i / (lb_i - lq_j), beta = eigen-coordinates of (A - lq_j) E_crow s' = [Vd] H s'.
    inline Mat kg_lift(KgCtx& C, const Mat& Bas, const std::vector<u32>& lb, const KgReduced& red, const Mat* Vd,
        const Mat& Sq, const std::vector<u32>& lq) {
        const Field& F = C.F;
        const int n = Bas.r, r = Bas.c, q = Sq.r;
        Mat beta = mul(F, red.H, Sq);
        if (Vd) beta = mul(F, *Vd, beta);
        std::vector<u64> den((size_t)q), pre((size_t)q + 1);
        for (int i = 0; i < r; ++i) {                           // one inversion per row (batch inversion)
            u32* row = beta.row(i);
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
        }
        Mat Xe(n, q);
        scatter_rows(F, Xe, red.crow, Sq, false);
        mul(F, Bas, beta, Xe, 1);
        return Xe;
    }

    // known: the distinct eigenvalues of A are almost always among these (checked), see kg_level.
    inline void kg_solve(KgCtx& C, const Mat& A, Mat& S, std::vector<u32>& lam, const std::vector<u32>* known = nullptr);

    // Solve the quotient left by the eigenvector basis Bas (eigenvalues lb) and append its lifted eigenvectors
    // (known: see kg_solve).
    inline void kg_deflate(KgCtx& C, const Mat& Bas, const std::vector<u32>& lb, const KgReduced& red, const Mat* Vd,
        Mat& S, std::vector<u32>& lam, const std::vector<u32>* known = nullptr) {
        Mat Sq;
        std::vector<u32> lq;
        kg_solve(C, red.Aq, Sq, lq, known);
        const clk::time_point t0 = clk::now();
        const Mat Xe = kg_lift(C, Bas, lb, red, Vd, Sq, lq);
        S = kg_concat(Bas, Xe);
        lam = lb;
        lam.insert(lam.end(), lq.begin(), lq.end());
        C.T.quotient += secs_since(t0);
    }

    // Eigenspaces from a block of s random vectors: E_i v_j = sum_t P[t][i] A^t v_j for the roots lam_i of mu
    // (degree r), then a basis of span{E_i v_j : j < s} for each i, into W (n x w). The projectors are exact only
    // if mu(A) V = 0 (v may have missed an eigenspace that the block has): false if not (nothing produced).
    inline bool kg_block_eigvecs(KgCtx& C, const Mat& A, const std::vector<u32>& mu, const std::vector<u32>& lam,
        const std::vector<u32>& dinv, Mat& W, std::vector<u32>& lw) {
        const Field& F = C.F;
        const int n = A.r, r = (int)lam.size(), r1 = r + 1;
        const double ratio = (double)n / r;
        const int s = std::min(n, (int)std::ceil(ratio + 4.0 * std::sqrt(ratio)) + 4);
        clk::time_point t0 = clk::now();
        Mat KVp;
        {
            const Mat V = kg_random(C, n, s);
            const Mat KV = kg_krylov(C, A, V, r1);               // column t s + j = A^t v_j, t <= r
            C.T.krylov += secs_since(t0);
            t0 = clk::now();
            std::vector<int> perm((size_t)r1 * s);               // column j r1 + t of KVp = column t s + j of KV
            for (int j = 0; j < s; ++j)
                for (int t = 0; t < r1; ++t) perm[(size_t)j * r1 + t] = t * s + j;
            KVp = gather(F, KV, Idx::range(0, n), Idx::list(perm));
        }
        // KVp row-major is the (n s) x r1 matrix whose row a s + j is [A^t v_j]_a (t <= r): both products below are
        // one product each on that view
        {                                                        // mu(A) v_j = sum_t mu_t A^t v_j must vanish
            std::vector<u32> R((size_t)n * s);
            gemm(F, n * s, r1, 1, KVp.h.data(), (size_t)r1, mu.data(), 1, R.data(), 1, 0);
            for (u32 x : R) if (x) { C.T.eigvec += secs_since(t0); return false; }
        }
        const Mat Pm = kg_lagrange(F, mu, lam, &dinv);
        std::vector<u32> y((size_t)n * s * r);                   // (n s) x r: row a s + j, column i = (E_i v_j)[a]
        gemm(F, n * s, r, r, KVp.h.data(), (size_t)r1, Pm.h.data(), (size_t)r, y.data(), (size_t)r, 0);
        KVp = Mat();
        std::vector<std::vector<int>> pcs((size_t)r);            // per root: the independent columns j of E_i V
        std::vector<u32> Z((size_t)n * s);
        for (int i = 0; i < r; ++i) {
            for (int a = 0; a < n; ++a)
                for (int j = 0; j < s; ++j) Z[(size_t)a * s + j] = y[(size_t)a * s * r + (size_t)j * r + i];
            rref(F, n, s, Z.data(), pcs[(size_t)i]);
        }
        std::vector<int> c0((size_t)r + 1, 0);                   // first column of root i in W
        for (int i = 0; i < r; ++i) c0[(size_t)i + 1] = c0[(size_t)i] + (int)pcs[(size_t)i].size();
        const int w = c0[(size_t)r];
        W = Mat(n, w);
        for (int a = 0; a < n; ++a) {                            // W[a][c0_i + q] = (E_i v_{pc_i[q]})[a]
            const u32* ya = y.data() + (size_t)a * s * r;
            u32* wa = W.row(a);
            for (int i = 0; i < r; ++i)
                for (size_t q = 0; q < pcs[(size_t)i].size(); ++q) wa[c0[(size_t)i] + (int)q] = ya[(size_t)pcs[(size_t)i][q] * r + i];
        }
        lw.clear();
        for (int i = 0; i < r; ++i) lw.insert(lw.end(), pcs[(size_t)i].size(), lam[(size_t)i]);
        C.T.eigvec += secs_since(t0);
        return true;
    }

    // Eigenspaces from a block of vectors (kg_block_eigvecs, for the roots lv of mu; dinv = kg_dinv(mu, lv)) and, for
    // any rest, the quotient of what they span: true if done (a projector level); false (nothing produced, a miss) if
    // the block was not exact.
    inline bool kg_block_level(KgCtx& C, const Mat& A, const std::vector<u32>& mu, const std::vector<u32>& lv,
        const std::vector<u32>& dinv, Mat& S, std::vector<u32>& lam) {
        const int n = A.r;
        Mat W;
        std::vector<u32> lw;
        if (!kg_block_eigvecs(C, A, mu, lv, dinv, W, lw) || W.c == 0) { ++C.T.block_misses; return false; }
        ++C.T.block_levels;
        if (W.c == n) { S = std::move(W); lam = std::move(lw); return true; }
        const clk::time_point t0 = clk::now();
        KgReduced rw;
        kg_reduce(C, W, -1, A, true, rw);
        C.T.quotient += secs_since(t0);
        kg_deflate(C, W, lw, rw, nullptr, S, lam);
        return true;
    }

    // =================================================================================================
    //  BLOCK KELLER-GEHRIG  --  matrix_diagonalize_bkg(A, R, &times)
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
    //      evaluated at every x in F_p (one product with a power matrix, a batch of p s x s determinants) and its
    //      zeros are the roots - no interpolation, no root finding. (Evaluation points in an extension field F_(p^k)
    //      with p^k > r would also allow interpolation, at r + 1 > p determinants over F_(p^k) followed by root
    //      extraction: strictly more work.) Otherwise det P is computed by evaluation at the points 0..r-1 and
    //      interpolation, and the roots of its square-free part come from the shared root finder. g_bkg_all_points
    //      moves this choice (all points when p <= g_bkg_all_points r and the p matrices P(x) and the powers of the
    //      points, p (s^2 + D + 1) words, take at most 4 n^2 words): the GPU version uses 4, where its batch of p
    //      determinants costs less than interpolation and root finding; here all points are used only when they
    //      must be (r >= p);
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
    //  Block size s: the power of two with 4 s^2 >= n (about sqrt(n)/2), at most BL_BKG_SMAX.
    //  Las Vegas: the result is always checked to be complete. A random block that is not generic (V = 0, or a vector
    //  without its dependent column in K: an unbalanced staircase, probability of order 1/p) is drawn again, up to
    //  BL_BKG_TRIES blocks per level (KgTimes::redraws); only if all of them fail is the level done by the classic
    //  method (KgTimes::fallbacks), a safety net for tiny fields. No level needs the classic method otherwise. A
    //  projector level (5.) is used only if mu(A) V = 0 for its block (checked); if not, block levels follow.
    // =================================================================================================
    static const int BL_BKG_SMAX = 64;
    static int g_bkg_s = 0;                                      // block size; 0: the rule above
    static double g_bkg_all_points = 1.0;                        // det P at every point of F_p when p <= this * r and
                                                                 // p (s^2 + D + 1) <= 4 n^2 (1: only when it must, r >= p,
                                                                 // see 3.)
    static const int BL_BKG_TRIES = 8;                           // random blocks per level before the classic method
    static int g_bkg_test_nongeneric = 0;                        // self-test only: the next k random blocks count as
                                                                 // not generic (redraws and the classic level, tested)
    static int g_bkg_test_inexact = 0;                           // self-test only: the next k projector blocks for known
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
        return pmul(F, bkg_prod_linear(F, lo, mid), bkg_prod_linear(F, mid, hi));
    }

    // The monic f of degree r = |y| with f(k) = y_k, k = 0..r-1 (r <= p): f = x^r + q, q by Lagrange interpolation,
    // q = sum_k w_k M(x) / (x - k), M = prod (x - k), w_k = (y_k - k^r) / M'(k), M'(k) = (-1)^(r-1-k) k! (r-1-k)!.
    inline Poly bkg_interp_monic(const Field& F, const std::vector<u32>& y) {
        const int r = (int)y.size();
        const Poly M = bkg_prod_linear(F, 0, r);                 // r + 1 coefficients, M[r] = 1
        std::vector<u64> fact((size_t)r, 1), w((size_t)r);
        for (int k = 1; k < r; ++k) fact[(size_t)k] = F.mul(fact[(size_t)k - 1], (u64)k);
        for (int k = 0; k < r; ++k) {
            u64 d = F.mul(fact[(size_t)k], fact[(size_t)(r - 1 - k)]);
            if ((r - 1 - k) & 1) d = F.neg(d);
            w[(size_t)k] = F.mul(F.sub(y[(size_t)k], F.pw((u64)k, (u64)r)), F.inv(d));
        }
        std::vector<u64> acc((size_t)r, 0);
        for (int k = 0; k < r; ++k) {
            const u64 wk = w[(size_t)k];
            if (!wk) continue;
            u64 c = 1;                                           // c_(r-1) = 1, c_(t-1) = M_t + k c_t
            for (int t = r - 1; t >= 0; --t) {
                acc[(size_t)t] = F.red(acc[(size_t)t] + wk * c);
                if (t > 0) c = F.red(M[(size_t)t] + (u64)k * c);
            }
        }
        Poly f((size_t)r + 1);
        f[(size_t)r] = 1u;
        for (int t = 0; t < r; ++t) f[(size_t)t] = (u32)acc[(size_t)t];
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

    // P(x_k) for every point (|x| x s^2, row k = the s x s matrix row-major) from Pc ((D+1) x s^2, row t = P_t).
    inline Mat bkg_eval(const Field& F, const std::vector<u32>& x, const Mat& Pc, int D) {
        const int np = (int)x.size();
        Mat Vx(np, D + 1);                                       // Vx[k][t] = x_k^t
        for (int k = 0; k < np; ++k) {
            u64 v = 1;
            for (int t = 0; t <= D; ++t) { Vx.at(k, t) = (u32)v; v = F.mul(v, x[(size_t)k]); }
        }
        return mul(F, Vx, Pc);
    }

    // Elimination of one s x s matrix m (row-major). mode 0: det (forward elimination with row swaps). mode 1: reduced
    // row echelon form, then a basis of the null space written over the matrix (row v = null vector v: 1 at its free
    // column, minus the RREF column at the pivots), nul = its dimension.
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

    // One block level (s >= 2); false: the random block was not generic (nothing produced, the caller draws a new one).
    inline bool bkg_level(KgCtx& C, const Mat& A, Mat& S, std::vector<u32>& lam) {
        const Field& F = C.F;
        const int n = A.r;
        const int s = std::min(bkg_block_size(n), n);
        const int L = (int)std::min<u64>((u64)((n + s - 1) / s), F.p) + 1, cols = L * s;
        // 1. block Krylov matrix
        clk::time_point t0 = clk::now();
        Mat V = kg_random(C, n, s);
        if (g_bkg_test_nongeneric > 0) { --g_bkg_test_nongeneric; return false; }
        Mat K = kg_krylov(C, A, V, L);
        V = Mat();
        C.T.krylov += secs_since(t0);
        // 2. rank profile and the dependent columns' coordinates: the block companion form P(x)
        t0 = clk::now();
        std::vector<int> pc;
        std::vector<int> d((size_t)s, 0), cj((size_t)s);
        Mat coef;                                                // r x s: coordinates of A^(d_j) v_j
        int r = 0;
        {
            Mat R = K;
            r = rref(F, R, pc);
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
            coef = gather(F, R, Idx::range(0, r), Idx::list(cj));
        }
        const int Dm = *std::max_element(d.begin(), d.end()), ss = s * s;
        Mat Pc(Dm + 1, ss);                                      // row t = P_t (s x s, row-major)
        for (int k = 0; k < r; ++k) {
            const int t = pc[(size_t)k] / s, i = pc[(size_t)k] % s;
            for (int j = 0; j < s; ++j) Pc.h[(size_t)t * ss + (size_t)i * s + j] = (u32)F.neg(coef.at(k, j));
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
            Mat Pv = bkg_eval(F, pts, Pc, Dm);
            std::vector<u32> det(pts.size());
            int unused = 0;
            for (size_t k = 0; k < pts.size(); ++k) bkg_elim_host(F, Pv.row((int)k), s, 0, det[k], unused);
            if (all_points) {                                    // the zeros of det P on F_p, ascending
                ++C.T.all_points;
                C.T.minpoly += secs_since(t0);
                t0 = clk::now();
                for (size_t x = 0; x < det.size(); ++x) if (det[x] == 0u) lv.push_back((u32)x);
            }
            else {
                const Poly f = bkg_interp_monic(F, det);
                C.T.minpoly += secs_since(t0);
                t0 = clk::now();
                std::vector<std::vector<u32>> roots;
                block_eigenvalues(F, std::vector<Poly>{ bkg_squarefree(F, f) }, 0, 0, roots);
                lv = std::move(roots[0]);
            }
        }
        const int rd = (int)lv.size();
        C.T.roots += secs_since(t0);
        // 4. eigenvectors X = K W, column = sum_t A^t V w_t, w = P(x) u / (x - lambda), u in ker P(lambda)
        t0 = clk::now();
        Mat Nb = bkg_eval(F, lv, Pc, Dm);
        std::vector<int> nul((size_t)rd, 0);
        for (int i = 0; i < rd; ++i) { u32 unused = 0; bkg_elim_host(F, Nb.row(i), s, 1, unused, nul[(size_t)i]); }
        std::vector<int> off((size_t)rd + 1, 0);
        for (int i = 0; i < rd; ++i) off[(size_t)i + 1] = off[(size_t)i] + nul[(size_t)i];
        const int ncol = off[(size_t)rd];
        if (ncol != r) throw std::runtime_error("block KG: eigenspaces do not span the Krylov space (A not diagonalizable over F_p?)");
        std::vector<u32> lw((size_t)ncol);
        for (int i = 0; i < rd; ++i) std::fill(lw.begin() + off[(size_t)i], lw.begin() + off[(size_t)i + 1], lv[(size_t)i]);
        Mat U(s, ncol);
        for (int i = 0; i < rd; ++i)
            for (int v = 0; v < nul[(size_t)i]; ++v)
                for (int j = 0; j < s; ++j) U.at(j, off[(size_t)i] + v) = Nb.h[((size_t)i * s + v) * s + j];
        Nb = Mat();
        Mat Pb((Dm + 1) * s, ncol);                              // rows t s + i: P_t u (Pc row-major is (D+1) s x s)
        gemm(F, (Dm + 1) * s, s, ncol, Pc.h.data(), (size_t)s, U.h.data(), (size_t)ncol, Pb.h.data(), (size_t)ncol, 0);
        for (int i = 0; i < s; ++i)                              // w = P(x) u / (x - lambda): synthetic division
            for (int q = 0; q < ncol; ++q) {
                const u64 l = lw[(size_t)q];
                u64 b = 0;
                u32 nxt = Pb.at(Dm * s + i, q);
                for (int t = Dm; t >= 1; --t) {                  // p_(t-1) is read before b_(t-1) replaces it
                    const u32 cur = nxt;
                    u32& e = Pb.at((t - 1) * s + i, q);
                    nxt = e;
                    b = F.add(cur, F.mul(l, b));
                    e = (u32)b;
                }
            }
        Mat X(n, ncol);
        gemm(F, n, Dm * s, ncol, K.h.data(), (size_t)cols, Pb.h.data(), (size_t)ncol, X.h.data(), (size_t)ncol, 0);
        Pb = Mat();
        K = Mat();
        C.T.eigvec += secs_since(t0);
        if (ncol == n) { S = std::move(X); lam = std::move(lw); return true; }
        // 5. quotient by span X (an eigenvector basis: its coordinates are eigen-coordinates); its eigenvalues are almost
        //    always among the sat with dim ker P(lambda) = s. If one more block level could not take it whole, kg_level
        //    takes its eigenspaces from a block of vectors (see 5. in the section comment; checked there).
        t0 = clk::now();
        KgReduced rw;
        kg_reduce(C, X, -1, A, true, rw);
        C.T.quotient += secs_since(t0);
        std::vector<u32> sat;
        for (int i = 0; i < rd; ++i) if (nul[(size_t)i] == s) sat.push_back(lv[(size_t)i]);
        const int nq = n - ncol;
        const bool known = sat.size() >= 2 && (u64)sat.size() * (u64)std::min(bkg_block_size(nq), nq) < (u64)nq;
        kg_deflate(C, X, lw, rw, nullptr, S, lam, known ? &sat : nullptr);
        return true;
    }

    // One level of the eigen-decomposition. Block Keller-Gehrig with known (the quotient of a block level, its
    // eigenvalues among *known, which one more block level could not take whole): the eigenspaces from a block of
    // vectors first, with mu = prod (x - lambda) (no Krylov space for the eigenvalues); if that block is not exact
    // (an eigenvalue missing from *known), block levels.
    inline void kg_level(KgCtx& C, const Mat& A, Mat& S, std::vector<u32>& lam, const std::vector<u32>* known) {
        const Field& F = C.F;
        const int n = A.r;
        lam.clear();
        if (C.block) {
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
                if (g_bkg_test_inexact > 0) { --g_bkg_test_inexact; ++C.T.block_misses; }   // self-test: as if not exact
                else if (kg_block_level(C, A, mu, *known, kg_dinv(F, mu, *known), S, lam)) return;
            }
            if (std::min(bkg_block_size(n), n) >= 2)
                for (int a = 0; a < BL_BKG_TRIES; ++a) {         // Las Vegas: a non-generic random block is drawn again
                    if (bkg_level(C, A, S, lam)) return;
                    if (a + 1 < BL_BKG_TRIES) ++C.T.redraws;
                }
            ++C.T.fallbacks;                                     // block size 1, or BL_BKG_TRIES failed blocks
        }
        // 1. Krylov matrix of one random vector, with one more column for the dependency
        clk::time_point t0 = clk::now();
        Mat v = kg_random(C, n, 1);
        while (std::all_of(v.h.begin(), v.h.end(), [](u32 x) { return x == 0u; })) v = kg_random(C, n, 1);
        const Mat K = kg_krylov(C, A, v, n + 1);
        C.T.krylov += secs_since(t0);
        // 2. its row reduction (with A appended): rank r, the minimal polynomial of v and the quotient data
        t0 = clk::now();
        KgReduced red;
        kg_reduce(C, K, -2, A, true, red);
        const int r = red.r;
        if (r == 0) throw std::runtime_error("KG: zero Krylov vector");
        std::vector<u32> mu((size_t)r + 1);
        mu[(size_t)r] = 1u;
        for (int t = 0; t < r; ++t) mu[(size_t)t] = (u32)F.neg(red.coord[(size_t)t]);
        C.T.minpoly += secs_since(t0);
        // 3. its roots (distinct, all in F_p for a diagonalizable A)
        t0 = clk::now();
        std::vector<std::vector<u32>> roots;
        block_eigenvalues(F, std::vector<Poly>{ mu }, 0, 0, roots);
        const std::vector<u32> lv = roots[0];
        const std::vector<u32> dinv = kg_dinv(F, mu, lv);
        C.T.roots += secs_since(t0);
        // 4a. high multiplicity: eigenspaces from a block of vectors, then the quotient of what they span
        if (2 * r < n && kg_block_level(C, A, mu, lv, dinv, S, lam)) return;
        // 4b. eigenvectors X = K[:, 0:r] Q (one per distinct eigenvalue)
        t0 = clk::now();
        const Mat Q = kg_lagrange(F, mu, lv, nullptr);
        Mat X(n, r);
        gemm(F, n, r, r, K.h.data(), (size_t)n + 1, Q.h.data(), (size_t)r, X.h.data(), (size_t)r, 0);
        C.T.eigvec += secs_since(t0);
        if (r == n) { S = std::move(X); lam = lv; return; }
        // 5. quotient F^n / span K: induced matrix, its eigenvectors lifted (Krylov -> eigenvector coordinates by Vd)
        const Mat Vd = kg_vander(F, lv, dinv);
        kg_deflate(C, X, lv, red, &Vd, S, lam);
    }

    // Eigen-decomposition of the diagonalizable n x n matrix A: S (n x n, columns eigenvectors), lam (n).
    inline void kg_solve(KgCtx& C, const Mat& A, Mat& S, std::vector<u32>& lam, const std::vector<u32>* known) {
        const int n = A.r;
        lam.clear();
        if (n == 0) { S = Mat(); return; }
        ++C.T.levels;
        u32 sc = 0;
        if (n == 1 || is_scalar(A, sc)) {                        // scalar: every vector is an eigenvector
            S = Mat::identity(n);
            lam.assign((size_t)n, n == 1 ? A.h[0] : sc);
            return;
        }
        kg_level(C, A, S, lam, known);
    }

} // namespace BL

inline void kg_diagonalize(const vector<vector<long long>>& A, BlFlatOut& Out, KgTimes* times, bool block) {
    using namespace BL;
    KgTimes tloc;
    KgTimes& T = times ? *times : tloc;
    T = KgTimes();
    Out.clear();
    const int n = (int)A.size();
    if (n == 0) return;
    const Field F = field_of_MOD("KG");
    const clk::time_point t0 = clk::now();
    const Mat M = load_input(F, A);
    KgCtx C{ F, T };
    C.block = block;
    if (block) T.block = std::min(bkg_block_size(n), n);
    Mat Sm;
    std::vector<u32> lam;
    kg_solve(C, M, Sm, lam);
    // columns grouped by eigenvalue, ascending (as the other methods)
    std::vector<int> ord((size_t)n);
    std::iota(ord.begin(), ord.end(), 0);
    std::stable_sort(ord.begin(), ord.end(), [&](int a, int b) { return lam[(size_t)a] < lam[(size_t)b]; });
    std::vector<u32> lo((size_t)n);
    for (int i = 0; i < n; ++i) lo[(size_t)i] = lam[(size_t)ord[(size_t)i]];
    emit_output(Out, n, gather(F, Sm, Idx::range(0, n), Idx::list(ord)), lo);
    T.total = secs_since(t0);
    std::sort(lam.begin(), lam.end());
    T.distinct = (int)(std::unique(lam.begin(), lam.end()) - lam.begin());
}

inline void matrix_diagonalize_kg(const vector<vector<long long>>& A, BlFlatOut& R, KgTimes* times = nullptr) {
    kg_diagonalize(A, R, times, false);
}

// Block Keller-Gehrig (section comment before BL::bkg_level): same interface and phases as matrix_diagonalize_kg.
inline void matrix_diagonalize_bkg(const vector<vector<long long>>& A, BlFlatOut& R, BkgTimes* times = nullptr) {
    kg_diagonalize(A, R, times, true);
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
//    - no inverses: a basis read off a reduced row echelon form has identity rows at the free columns, so
//      restricting a commuting matrix to it is a row selection of one product;
//    - powers top-down: A^(d_m), raised to d_(m-1), ..., gives every A^(l_j) on the way (sliding-window
//      exponentiation, as the CUDA code on the CPU); A^(l_j) restricted to a block is X^(l_j) (restriction commutes with powers), so the
//      powers that will be needed are kept and a block takes its stage power from its parent by the same
//      restriction as X - unless recomputing it later is cheaper (keep_power). A block without its power builds
//      the same tower from its X and keeps the later powers too;
//    - Phase 1 folded into stage 1: the tower stops at Y = A^(l_1), whose eigenvalues are 1 (quadratic residues),
//      -1 (non-residues) and 0 (ker A); one direct split of Y with the zero eigenspace as a third part replaces
//      B = A^(p-1), the elimination of B - I and the restriction to A_nz, and Phase 3 is S = the final blocks' bases;
//    - direct stage: candidates are evaluated one after another on the part of the space not yet assigned
//      (it contains every remaining eigenspace of Y); the last candidate needs no elimination;
//    - local solver (Krylov: Hessenberg-Krylov or Keller-Gehrig, the same mathematics): after stage 1 a block of
//      at least g_spec.kg_min rows at a stage with d > d_dir is finished by block Keller-Gehrig on X, and any other
//      block smaller than g_spec.cutoff by one Hessenberg-Krylov solve of X (one call instead of many tiny
//      stages); the global eigenvectors W Z of such a block are formed in Phase 3;
//    - one basis per block instead of a dense k x k update of S_* per stage; scalar blocks are final;
//    - no field-sized tables: candidates come from a primitive root and the tracked discrete log of mu;
//    - wide first split (g_spec.wide, on by default; 0 for the binary stage 1): instead of stage 1 (D = 2), one
//      D-way split along the eigenspaces of Y = A^((p-1)/D) for a divisor D of p-1 chosen by a cost rule
//      (wide_choose): projections P_t R of a random block, P_t = (1/D) sum_{i=1..D} w^(-t i) Y^i, from D thin
//      products and one DFT product (spectral_wide). The tower is log2(D) squarings shorter and the blocks start
//      at stage omega(D) + 1 with about n / D rows. It is the matrix counterpart of the Graeffe-transform root
//      finding of B. Grenet, J. van der Hoeven, G. Lecerf, "Deterministic root finding over finite fields using
//      Graeffe transforms", AAECC 27 (2016).
//  The full descent of the paper (every stage on every block): cutoff = 0, kg_min = 0. p = 2 (no stage): the baseline.
//  Input: diagonalizable over F_p (the paper's promise); see is_diagonalizable and verify_diagonalization.
// =====================================================================================================
static const int SPECTRAL_D_DIR = 7;   // direct candidate evaluation for prime factors d <= 7 (paper's d_dir)

// Implementation switches of the Spectral algorithm (defaults: those of the CUDA code, used for the paper).
struct SpecConfig {
    int cutoff = 1000;        // after stage 1, blocks smaller than this are finished by one Hessenberg-Krylov solve (0: never)
    int kg_min = 200;         // after stage 1, blocks of at least this size at a stage with d > d_dir are finished by
                              // Keller-Gehrig (0: never); checked before the cutoff
    bool local_bkg = true;    // those Keller-Gehrig solves use the block variant (false: classic Keller-Gehrig)
    int wide = 1;             // first split: 0 binary (stage 1); 1 wide, D-way by the cost rule (binary if no D pays off);
                              // -1 (self-tests): the largest D with n/D >= wide_block; D > 1: wide with this D (if D | p-1)
    int wide_block = 32;      // wide: smallest expected block size n / D the rule may choose
};
static SpecConfig g_spec;

struct SpectralTimes {
    double phase1 = 0, phase2 = 0, phase3 = 0, total = 0;
    // details: input conversion, first power, splits (eliminations, restrictions, bases), block towers in Phase 2,
    // local solves, assembly of S, output conversion
    double input = 0, tower = 0, split = 0, powers = 0, local = 0, assemble = 0, output = 0;
    int k = 0;                  // dimension of the nonzero part (rank of A)
    int stages = 0;             // stages run
    int direct_splits = 0, hk_splits = 0;
    int block_powers = 0;       // blocks that built a tower (the others took a carried power)
    int carried = 0;            // later stage powers kept from Phase 1
    int local_hk = 0, local_kg = 0;   // blocks finished by Hessenberg-Krylov / Keller-Gehrig
    int wide_D = 0, wide_c = 0;       // wide first split: D (0: binary first split) and the final block width c
    int wide_attempts = 0, wide_sat = 0, wide_fail = 0;   // wide split: attempts, saturated attempts, failed (binary used instead)
    int wide_blocks = 0, wide_max = 0;  // wide split: nonempty parts (blocks) and the largest
    int tower_products = 0;     // products of the first (whole-matrix) power
    double w_thin = 0, w_dft = 0, w_basis = 0, w_restrict = 0;   // wide split: thin products, DFT product, block bases, restriction
    int distinct = 0;           // distinct eigenvalues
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

    struct SpecTimer {                                           // adds the time of a scope to a field of SpectralTimes
        double& acc;
        clk::time_point t0;
        explicit SpecTimer(double& a) : acc(a), t0(clk::now()) {}
        ~SpecTimer() { acc += secs_since(t0); }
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
        if (j < 1 || j > (int)SF.chain.size() || SF.ell[(size_t)j] <= 1) return false;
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
        const SpecField& SF;
        int k;                      // dimension of A_nz = rows of every block basis
        SpectralTimes& T;
    };

    // For an RREF  M = M[:, pc] R  of a v x v matrix M that commutes with X (pc = pivot columns, fc = free
    // columns, RF = R[:, fc], r = |pc|, f = |fc|):
    //   ker M has the basis E with E[fc,:] = I, E[pc,:] = -RF,   and  X on ker M = X[fc,fc] - X[fc,pc] RF;
    //   im M  has the basis M[:, pc],                           and  X on im M  = X[pc,pc] + RF X[fc,pc].
    inline Mat restrict_ker(SpecCtx& C, const Mat& X, const std::vector<int>& pc, const std::vector<int>& fc, const Mat& RF) {
        Mat out = gather(C.F, X, Idx::list(fc), Idx::list(fc));
        if (!pc.empty() && !fc.empty()) {
            const Mat Xfp = gather(C.F, X, Idx::list(fc), Idx::list(pc));
            mul(C.F, Xfp, RF, out, 2);
        }
        return out;
    }

    inline Mat restrict_im(SpecCtx& C, const Mat& X, const std::vector<int>& pc, const std::vector<int>& fc, const Mat& RF) {
        Mat out = gather(C.F, X, Idx::list(pc), Idx::list(pc));
        if (!pc.empty() && !fc.empty()) {
            const Mat Xfp = gather(C.F, X, Idx::list(fc), Idx::list(pc));
            mul(C.F, RF, Xfp, out, 1);
        }
        return out;
    }

    // How many v x v stage powers a block may keep (the CUDA code: what fits in device memory; on the CPU: 64).
    inline long long power_room(int) { return 64; }

    // X^(l_s) by the tower X^(l_(m-1)) = X^(d_m), raised by d_(m-1), ..., d_(s+1) (sliding windows). The intermediate powers
    // X^(l_j) (j > s) are kept in pw, at most `room` of them, the earliest stages first; a split drops those its parts will
    // not need or can recompute more cheaply (keep_power), a block that passes a stage unsplit keeps them all.
    inline Mat block_tower(SpecCtx& C, const Mat& X, int s, SpecPowers& pw, long long room) {
        const int m = (int)C.SF.chain.size();
        std::vector<char> keep((size_t)m + 1, 0);
        long long left = room;
        for (int j = s + 1; j < m && left > 0; ++j)
            if (C.SF.ell[(size_t)j] > 1) { keep[(size_t)j] = 1; --left; }
        Mat cur;                                                 // X^(l_(j+1)) while X^(l_j) is computed
        for (int j = m - 1; j >= s; --j) {
            Mat next = matpow(C.F, j == m - 1 ? X : cur, C.SF.chain[(size_t)j]);
            if (j + 1 < m && keep[(size_t)j + 1]) pw.emplace_back(j + 1, std::move(cur));
            cur = std::move(next);
        }
        return cur;
    }

    // The carried powers restricted to ker M (part size f) and im M (part size r) of a split at stage s; each power is
    // released as soon as both parts are made.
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
            Mat E(v, f);
            add_at(C.F, E, fc, 0, 1u);
            scatter_rows(C.F, E, pc, RF, true);
            return E;
        }
        Mat out = gather(C.F, W, Idx::range(0, C.k), Idx::list(fc));
        if (!pc.empty() && f > 0) {
            const Mat Wp = gather(C.F, W, Idx::range(0, C.k), Idx::list(pc));
            mul(C.F, Wp, RF, out, 2);
        }
        return out;
    }

    // Basis of im(Y - gamma I) in A_nz coordinates: W (Y - gamma I)[:, pc]   (W empty = identity).
    inline Mat basis_im(SpecCtx& C, const Mat& W, int v, const Mat& Y, u64 gam, const std::vector<int>& pc) {
        Mat Mp = gather(C.F, Y, Idx::range(0, v), Idx::list(pc));
        add_at(C.F, Mp, pc, 0, (u32)C.F.neg(gam));
        if (W.empty()) return Mp;
        return mul(C.F, W, Mp);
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
        if (is_scalar(Y, ys)) {                                  // Y = gamma I: the block passes unchanged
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
                if (is_scalar(Y, rs)) {
                    if (rs == (u32)gam) out.push_back(spec_block(v, std::move(X), std::move(W), gam, (long long)e, std::move(pw)));
                    else if (rs == 0) out.push_back(zero_block(v, std::move(W)));
                    else throw std::runtime_error("Spectral: X^(l_1) has an eigenvalue other than 0, 1, -1 (A not diagonalizable over F_p?)");
                    return;
                }
            }
            Mat M = Y;
            add_diag(F, M, (u32)F.neg(gam));
            std::vector<int> pc;
            const int r = rref(F, M, pc);
            if (r == v) {                                        // gamma is not an eigenvalue of Y
                if (lastc) { out.push_back(zero_block(v, std::move(W))); return; }   // zeros: the rest is ker A
                continue;
            }
            if (r == 0) {                                        // Y = gamma I on what remains
                out.push_back(spec_block(v, std::move(X), std::move(W), gam, (long long)e, std::move(pw)));
                return;
            }
            const std::vector<int> fc = complement(v, pc);
            const Mat RF = gather(F, M, Idx::range(0, r), Idx::list(fc));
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
        const Field& F = C.F;
        const int v = b.v;
        u32 ys = 0;
        if (is_scalar(Y, ys)) {                                  // Y = gamma I: the block passes unchanged
            SpecBlock c = spec_block(v, std::move(b.X), std::move(b.W), ys, -1, std::move(b.pw));
            if (last) { c.fin = true; c.lambda = ys; }
            out.push_back(std::move(c));
            return;
        }
        HkResult R;
        hk_eigen(F, Y, d, b.mu, R);
        const int nr = (int)R.roots.size();
        const int rows = b.W.empty() ? v : C.k;
        if (last) {                                  // l_m = 1, so Y = X: each eigenspace is a final scalar block
            const Mat WZ = b.W.empty() ? std::move(R.Z) : mul(F, b.W, R.Z);
            for (int i = 0; i < nr; ++i) {
                SpecBlock c;
                c.v = R.mult[(size_t)i];
                c.fin = true;
                c.lambda = R.roots[(size_t)i];
                c.W = gather(F, WZ, Idx::range(0, rows), Idx::range(R.offs[(size_t)i], c.v));
                out.push_back(std::move(c));
            }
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
            norm_cols(F, R.Z, piv);
            for (int i = 0; i < nr; ++i) {
                if (piv[(size_t)i] < 0) throw std::runtime_error("Spectral: zero eigenvector in the Hessenberg-Krylov branch");
                P[(size_t)i] = { piv[(size_t)i] };
            }
            Ball = std::move(R.Z);
        }
        else {
            Ball = Mat(v, v);
            std::vector<u32> Mt;
            for (int i = 0; i < nr; ++i) {
                const int dl = R.mult[(size_t)i], c0 = R.offs[(size_t)i];
                Mt.assign((size_t)dl * v, 0u);                   // eigenvectors as rows
                for (int s = 0; s < dl; ++s)
                    for (int j = 0; j < v; ++j) Mt[(size_t)s * v + j] = R.Z.at(j, c0 + s);
                if (rref(F, dl, v, Mt.data(), P[(size_t)i]) != dl)
                    throw std::runtime_error("Spectral: dependent eigenvectors in the Hessenberg-Krylov branch");
                for (int s = 0; s < dl; ++s)                     // column block i of Ball = Mt^T
                    for (int j = 0; j < v; ++j) Ball.at(j, c0 + s) = Mt[(size_t)s * v + j];
            }
        }
        const Mat XB = mul(F, b.X, Ball);                        // X restricted: rows P_i of column block i
        std::vector<std::pair<int, Mat>> PB;                     // carried powers, restricted the same way
        {
            double sum3 = 0;
            for (int m : R.mult) sum3 += (double)m * m * m;
            const double avg = (double)v / std::max(1, nr);
            for (auto& e : b.pw) {
                if (e.first <= stage || e.second.empty()) continue;
                const double D = C.SF.span(stage, e.first);
                if (power_needed(C.SF, e.first, avg / D) &&
                    (double)C.SF.pcost[(size_t)e.first] * sum3 / (D * D) > (double)v * v * v + (D > 1.5 ? sum3 / 3.0 : 0.0))
                    PB.emplace_back(e.first, mul(F, e.second, Ball));
            }
            b.pw.clear();
        }
        const Mat WB = b.W.empty() ? std::move(Ball) : mul(F, b.W, Ball);
        for (int i = 0; i < nr; ++i) {
            const int dl = R.mult[(size_t)i];
            SpecPowers pw;
            for (auto& e : PB) pw.emplace_back(e.first, gather(F, e.second, Idx::list(P[(size_t)i]), Idx::range(R.offs[(size_t)i], dl)));
            out.push_back(spec_block(dl, gather(F, XB, Idx::list(P[(size_t)i]), Idx::range(R.offs[(size_t)i], dl)),
                gather(F, WB, Idx::range(0, rows), Idx::range(R.offs[(size_t)i], dl)), R.roots[(size_t)i], -1, std::move(pw)));
        }
    }

    // Seed of the random vectors of a Keller-Gehrig solve inside the algorithm (deterministic, as in the CUDA code).
    inline u64 spec_kg_seed(int v, int stage, u64 mu) {
        return kg_mix64(0x5eedULL ^ ((u64)(unsigned)v << 20) ^ ((u64)(unsigned)stage << 52) ^ (mu * 0x9E3779B97F4A7C15ULL)) | 1ULL;
    }

    // Finishes block b by one eigen-decomposition of X (Keller-Gehrig if kg, else Hessenberg-Krylov): a final block
    // whose eigenvectors W Z are formed in Phase 3, one eigenvalue per column.
    inline void local_finish(SpecCtx& C, SpecBlock& b, int stage, bool kg, std::vector<SpecBlock>& out) {
        SpecTimer tm(C.T.local);
        SpecBlock f;
        f.v = b.v;
        f.W = std::move(b.W);
        f.fin = true;
        if (kg) {
            KgTimes kt;
            KgCtx kc{ C.F, kt };
            kc.seed = spec_kg_seed(b.v, stage, b.mu);
            kc.block = g_spec.local_bkg;
            kg_solve(kc, b.X, f.Z, f.lams);
            ++C.T.local_kg;
        }
        else {
            HkResult R;
            hk_eigen(C.F, b.X, 0, 0, R);
            f.Z = std::move(R.Z);
            f.lams.assign((size_t)b.v, 0u);
            for (size_t i = 0; i + 1 < R.offs.size(); ++i)
                for (int s = R.offs[i]; s < R.offs[i + 1]; ++s) f.lams[(size_t)s] = R.roots[i];
            ++C.T.local_hk;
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
    // of slack, times 2^attempt (a retry after a saturated block takes the first doubling that can hold it, at most 8);
    // at most n.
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
    // the lower bound ceil(log2 e) could still beat the best of them; the binary tower is counted as one chain. The rule
    // is the CUDA code's, so both choose the same D; its constants come from GPU timings (on one CPU thread it is an
    // estimate).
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
            if (search && (i == 0 || cost < best)) { best = cost; bestD = D; }
        }
        return bestD;
    }


    // D-way first split (D | p-1, w = g^((p-1)/D), Y = A^((p-1)/D)). Every eigenvalue g^e of A gives Y the eigenvalue
    // w^(e mod D), ker A gives 0, so Y is diagonalizable and its eigenspace for w^t is the image of
    // P_t = (1/D) sum_{i=1..D} w^(-t i) Y^i  (the sum from i = 1 annihilates ker A), and ker A is the image of I - Y^D.
    // For a random n x c block R: Z_i = Y^i R (D thin products), [P_t R]_t = one product with the D x D DFT matrix,
    // (I - Y^D) R = Z_0 - Z_D. The reduced row echelon form of (P_t R)^T gives the dimension n_t and a basis W_t with
    // identity rows Pt (its independent columns found first on a random sketch); X_t = A[Pt, :] W_t. Las Vegas:
    // sum n_t = n and no block saturated (n_t = c < n), else retry with a new R (after saturation with the first doubling
    // of c that can hold the largest saturated part, at most 8 times the first width); false after 4 attempts or when
    // no such width exists. Each block t has X_t^((p-1)/D) = w^t I: a block of the scheme at stage omega(D) + 1 with
    // mu = w^t, elog = t (p-1)/D.
    inline bool spectral_wide(SpecCtx& C, int n, const Mat& Af, u64 D, std::vector<SpecBlock>& blocks, SpectralTimes& T) {
        const Field& F = C.F;
        const u64 m = (F.p - 1) / D, w = F.pw(C.SF.g, m);
        const int Dp = (int)D + 1;
        Mat Y;
        {
            SpecTimer tm(T.tower);
            Y = m == 1 ? Af : matpow(F, Af, m);
        }
        T.tower_products = m > 1 ? bl_pow_best(m, 4).products : 0;
        SpecTimer tm(T.split);
        Mat Fm(Dp, Dp);                                          // rows t < D: w^(-t i) / D for i = 1..D; row D: e_0 - e_D
        {
            const u64 dinv = F.inv(D % F.p), winv = F.inv(w);
            for (int t = 0; t < (int)D; ++t) {
                const u64 step = F.pw(winv, (u64)t);
                u64 x = F.mul(dinv, step);
                for (int i = 1; i <= (int)D; ++i) { Fm.at(t, i) = (u32)x; x = F.mul(x, step); }
            }
            Fm.at((int)D, 0) = 1u;
            Fm.at((int)D, (int)D) = (u32)F.neg(1);
        }
        bool saturated = false;
        int widen = 0, next_widen = 0;
        for (int attempt = 0; attempt < 4; ++attempt) {
            if (saturated) widen = next_widen;
            ++T.wide_attempts;
            const int c = wide_width(n, D, widen);
            const size_t blk = (size_t)n * c;
            clk::time_point tw = clk::now();
            std::vector<u32> z((size_t)Dp * blk);                // [R; Y R; ...; Y^D R], (D+1) n x c
            {
                const u64 s = kg_mix64(0x57D3ULL ^ ((u64)(unsigned)n << 24) ^ (D << 40) ^ (u64)(attempt + 1) * 0x9E3779B97F4A7C15ULL);
                for (size_t i = 0; i < blk; ++i) z[i] = (u32)(kg_mix64(s + i) % F.p);
            }
            for (int i = 1; i <= (int)D; ++i)
                gemm(F, n, n, c, Y.h.data(), (size_t)n, z.data() + (size_t)(i - 1) * blk, (size_t)c, z.data() + (size_t)i * blk, (size_t)c, 0);
            T.w_thin += secs_since(tw);
            tw = clk::now();
            // the same memory as (D+1) x (n c): one product with the DFT matrix gives Q = [P_0 R; ...; P_(D-1) R; (I - Y^D) R]
            std::vector<u32> q((size_t)Dp * blk);
            gemm(F, Dp, Dp, (int)blk, Fm.h.data(), (size_t)Dp, z.data(), blk, q.data(), blk, 0);
            std::vector<u32>().swap(z);
            Mat Q = Mat::from(Dp * n, c, std::move(q));
            T.w_dft += secs_since(tw);
            tw = clk::now();
            std::vector<int> rk((size_t)Dp, 0);
            std::vector<std::vector<int>> pcs((size_t)Dp), sels((size_t)Dp);
            // Independent columns of P_t R from the small sketch H^T P_t R (H random n x (c+16): the same column
            // dependencies with high probability), so that the elimination over all n columns is of a full-rank block
            // (it stops after about n_t columns) instead of c rows of which only n_t are independent.
            // K = Q^T read as c (D+1) x n has row (b, t) = column b of P_t R, so one product K H gives every sketch,
            // one gather of the selected rows gives every block's basis rows (stacked in block order: W_all^T), and
            // the blocks' row reductions run in place on row ranges of that one matrix.
            const int ch = c + 16;
            Mat H(n, ch);
            {
                const u64 s = kg_mix64(0x5E7C4ULL ^ ((u64)(unsigned)n << 24) ^ (D << 40) ^ (u64)(attempt + 1) * 0xD1B54A32D192ED03ULL);
                for (int a = 0; a < n; ++a)
                    for (int j = 0; j < ch; ++j) H.at(a, j) = (u32)(kg_mix64(s + (size_t)j * n + a) % F.p);
            }
            Mat K = transpose(Q);                                // c x (D+1) n
            Q = Mat();
            K.r = c * Dp;                                        // the same memory as c (D+1) x n
            K.c = n;
            const Mat KH = mul(F, K, H);                         // c (D+1) x (c+16): row (b, t) = (H^T P_t R)[:, b]^T
            H = Mat();
            {                                                    // sketch ranks: G_t = (rows (b, t) of KH)^T, (c+16) x c
                std::vector<u32> g((size_t)ch * c);
                for (int t = 0; t < Dp; ++t) {
                    for (int b = 0; b < c; ++b)
                        for (int j = 0; j < ch; ++j) g[(size_t)j * c + b] = KH.h[((size_t)b * Dp + t) * ch + j];
                    rk[(size_t)t] = rref(F, ch, c, g.data(), sels[(size_t)t]);
                }
            }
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
                if (next_widen > 3) { T.w_basis += secs_since(tw); break; }
            }
            if (saturated || sum != n) { T.w_basis += secs_since(tw); continue; }
            std::vector<int> off((size_t)Dp + 1, 0), rows;
            rows.reserve((size_t)n);
            for (int t = 0; t < Dp; ++t) {
                off[(size_t)t + 1] = off[(size_t)t] + rk[(size_t)t];
                for (int b : sels[(size_t)t]) rows.push_back(b * Dp + t);
            }
            Mat WT = gather(F, K, Idx::list(rows), Idx::range(0, n));   // n x n, block t: rows off_t .. off_t + n_t
            K = Mat();
            bool lost = false;
            for (int t = 0; t < Dp && !lost; ++t) {
                const int r = rk[(size_t)t];
                if (r > 0 && rref(F, r, n, WT.row(off[(size_t)t]), pcs[(size_t)t]) != r) lost = true;
            }
            T.w_basis += secs_since(tw);
            tw = clk::now();
            if (lost) continue;
            // W_all^T: the basis rows of all blocks; W_all its transpose (columns: identity rows Pt in block t)
            const Mat Wall = transpose(WT);
            WT = Mat();
            for (int t = 0; t < Dp; ++t) {
                const int r = rk[(size_t)t];
                if (r == 0) continue;
                Mat Wt = gather(F, Wall, Idx::range(0, n), Idx::range(off[(size_t)t], r));
                if (t == (int)D) { blocks.push_back(zero_block(r, std::move(Wt))); continue; }
                // X_t = (A W_t)[Pt, :] = A[Pt, :] W_t (W_t[Pt, :] = I): n n_t^2 per block, about n^3 / D in all
                Mat Xt = mul(F, gather(F, Af, Idx::list(pcs[(size_t)t]), Idx::range(0, n)), Wt);
                blocks.push_back(spec_block(r, std::move(Xt), std::move(Wt), F.pw(w, (u64)t), (long long)((u64)t * m)));
            }
            T.w_restrict += secs_since(tw);
            T.wide_D = (int)D;
            T.wide_c = c;
            for (int t = 0; t < Dp; ++t) if (rk[(size_t)t] > 0) { ++T.wide_blocks; T.wide_max = std::max(T.wide_max, rk[(size_t)t]); }
            return true;
        }
        return false;
    }

    // Phase 2: refinement along the prime factors of p-1, from stage j0 on.
    inline void spectral_phase2(SpecCtx& C, std::vector<SpecBlock>&& start, int j0, std::vector<SpecBlock>& finals, SpectralTimes& T) {
        std::vector<SpecBlock> cur = std::move(start);
        const int m = (int)C.SF.chain.size();
        for (int j = j0; j <= m && !cur.empty(); ++j) {
            const u64 d = C.SF.chain[(size_t)j - 1], ell = C.SF.ell[(size_t)j];
            const bool last = (j == m), direct = (d <= (u64)SPECTRAL_D_DIR);
            std::vector<SpecBlock> res;
            int nsplit = 0, nexp = 0;
            for (SpecBlock& b : cur) {
                u32 xs = 0;
                if (b.v == 1 || is_scalar(b.X, xs)) {                // already diagonal
                    b.fin = true;
                    b.lambda = b.v == 1 ? b.X.h[0] : xs;
                    res.push_back(std::move(b));
                    continue;
                }
                const bool after1 = j >= 2;                          // stage 1 is always a split of the whole matrix
                if (after1 && !direct && g_spec.kg_min > 0 && b.v >= g_spec.kg_min) { local_finish(C, b, j, true, res); continue; }
                if (after1 && g_spec.cutoff > 0 && b.v < g_spec.cutoff) { local_finish(C, b, j, false, res); continue; }
                Mat Y = take_power(b.pw, j);
                if (Y.empty()) {
                    if (ell == 1) Y = b.X;
                    else {
                        SpecTimer tm(T.powers);
                        Y = block_tower(C, b.X, j, b.pw, power_room(b.v));
                        ++nexp;
                    }
                }
                {
                    SpecTimer tm(T.split);
                    if (direct) direct_split(C, b, std::move(Y), d, j, res);
                    else hk_split(C, b, Y, d, last, j, res);
                }
                ++nsplit;
            }
            std::vector<SpecBlock> next;
            for (auto& c : res) {
                if (c.fin) finals.push_back(std::move(c));
                else next.push_back(std::move(c));
            }
            cur.swap(next);
            T.stages = j;
            if (direct) T.direct_splits += nsplit;
            else T.hk_splits += nsplit;
            if (ell > 1) T.block_powers += nexp;
        }
        for (auto& b : cur) {                                    // after the last stage X = mu I
            u32 xs = 0;
            if (!(b.v == 1 || is_scalar(b.X, xs)))
                throw std::runtime_error("Spectral: block not scalar after the last stage (A not diagonalizable over F_p?)");
            b.fin = true;
            b.lambda = b.v == 1 ? b.X.h[0] : xs;
            finals.push_back(std::move(b));
        }
    }

    // Phase 1 folded into stage 1: Y = A^(l_1) by the tower (later stage powers kept as they will be needed),
    // then one direct split of Y into its eigenspaces for 1, -1 and 0 (the last one: final block of ker A).
    inline void spectral_phase1_fold(SpecCtx& C, int n, Mat&& Af, std::vector<SpecBlock>& blocks, int& carried) {
        C.k = n;
        SpecPowers pw;
        Mat Y;
        {
            SpecTimer tm(C.T.tower);
            if (C.SF.ell[1] == 1) Y = Af;                                    // p = 3: Y = A
            else Y = block_tower(C, Af, 1, pw, power_room(n));
        }
        carried = (int)pw.size();
        SpecBlock root = spec_block(n, std::move(Af), Mat(), 1, 0, std::move(pw));
        SpecTimer tm(C.T.split);
        direct_split(C, root, std::move(Y), 2, 1, blocks, true);
    }

    // Eigenvector matrix W_all (k x k) of the final blocks, one column block each, and their eigenvalues.
    inline Mat spectral_assemble(SpecCtx& C, const std::vector<SpecBlock>& finals, std::vector<u32>& lam) {
        const int k = C.k;
        std::vector<int> c0(finals.size() + 1, 0);
        for (size_t b = 0; b < finals.size(); ++b) c0[b + 1] = c0[b] + finals[b].v;
        if (c0.back() != k) throw std::logic_error("Spectral: final blocks do not cover the space");
        lam.assign((size_t)k, 0u);
        Mat Wall(k, k);
        for (size_t b = 0; b < finals.size(); ++b) {
            const SpecBlock& s = finals[b];
            if (!s.Z.empty()) {                                          // local solver: W Z
                if (s.W.empty()) copy_cols(Wall, c0[b], s.Z);
                else mul_into(C.F, s.W, s.Z, Wall, c0[b]);
                std::copy(s.lams.begin(), s.lams.end(), lam.begin() + c0[b]);
                continue;
            }
            if (s.W.empty()) add_diag(C.F, Wall, 1u);                    // the whole space is one final block
            else copy_cols(Wall, c0[b], s.W);
            std::fill(lam.begin() + c0[b], lam.begin() + c0[b + 1], (u32)s.lambda);
        }
        return Wall;
    }

} // namespace BL

inline void matrix_diagonalize_spectral(const vector<vector<long long>>& A, BlFlatOut& Out, SpectralTimes* times = nullptr) {
    using namespace BL;
    SpectralTimes tloc;
    SpectralTimes& T = times ? *times : tloc;
    T = SpectralTimes();
    const int n = (int)A.size();
    Out.clear();
    if (n == 0) return;
    const Field F = field_of_MOD("Spectral");
    const SpecField SF = spec_field(F);
    if (SF.chain.empty()) { matrix_diagonalize_baseline(A, Out); return; }   // p = 2: no stage (A^1 = A); Hessenberg-Krylov
    const u64 Dw = g_spec.wide ? wide_choose(F, SF, n) : 0;           // wide first split (ker A is one of its parts)
    const SpecField SFw = Dw ? spec_field_reordered(F, SF, Dw) : SpecField();
    SpecCtx Cb{ F, SF, 0, T }, Cw{ F, Dw ? SFw : SF, 0, T };
    bool wide_ok = false;
    const clk::time_point t0 = clk::now();
    Mat Af = load_input(F, A);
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
        T.tower_products = 0;
        spectral_phase1_fold(C, n, std::move(Af), blocks, carried);
        for (size_t j = 1; j < SF.chain.size(); ++j) T.tower_products += bl_pow_best(SF.chain[j], 4).products;   // the tower's products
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
    emit_output(Out, n, std::move(Sm), lam);
    const clk::time_point t3 = clk::now();

    std::vector<u32> dl(lam);
    std::sort(dl.begin(), dl.end());
    T.distinct = (int)(std::unique(dl.begin(), dl.end()) - dl.begin());
    int rank = 0;
    for (u32 x : lam) rank += x ? 1 : 0;
    T.k = rank;
    T.carried = carried;
    auto secs = [](clk::time_point a, clk::time_point b) { return std::chrono::duration<double>(b - a).count(); };
    T.phase1 = secs(t0, t1);
    T.phase2 = secs(t1, t2);
    T.phase3 = secs(t2, t3);
    T.total = secs(t0, t3);
    T.input = secs(t0, ti);
    T.assemble = secs(t2, ta);
    T.output = secs(ta, t3);
}

// =====================================================================================================
//  LIBRARY  --  matrices over F_p as vector<vector<long long>> (Matrix), p = MOD prime below 2^31.
//  Inputs may hold any long long values (taken mod MOD), results are in [0, MOD).
// =====================================================================================================
typedef vector<vector<long long>> Matrix;

namespace BL {
    inline Mat to_mat(const Field& F, const Matrix& A) {          // r x c, rows of equal length
        const int r = (int)A.size(), c = r ? (int)A[0].size() : 0;
        Mat M(r, c);
        for (int i = 0; i < r; ++i) {
            if ((int)A[(size_t)i].size() != c) throw std::invalid_argument("matrix rows differ in length");
            for (int j = 0; j < c; ++j) {
                long long v = A[(size_t)i][(size_t)j] % (long long)F.p;
                M.at(i, j) = (u32)(v < 0 ? v + (long long)F.p : v);
            }
        }
        return M;
    }
    inline Matrix to_ll(const Mat& M) {
        Matrix A((size_t)M.r, vector<long long>((size_t)M.c));
        for (int i = 0; i < M.r; ++i) for (int j = 0; j < M.c; ++j) A[(size_t)i][(size_t)j] = M.at(i, j);
        return A;
    }
    inline Field lib_field() { return field_of_MOD("Linear_Algebra_finite"); }
} // namespace BL

inline long long power(long long a, unsigned long long e) {     // a^e mod MOD
    const BL::Field F = BL::lib_field();
    long long r = a % MOD;
    return (long long)F.pw((u64)(r < 0 ? r + MOD : r), e);
}
inline long long inverse(long long a) {                         // a^{-1} mod MOD; std::domain_error if a = 0 mod MOD
    const BL::Field F = BL::lib_field();
    long long r = a % MOD;
    if (r < 0) r += MOD;
    if (r == 0) throw std::domain_error("inverse: 0 has no inverse mod p");
    return (long long)F.inv((u64)r);
}
inline Matrix I_n(int n) {
    Matrix I((size_t)n, vector<long long>((size_t)n, 0));
    for (int i = 0; i < n; ++i) I[(size_t)i][(size_t)i] = 1;
    return I;
}
inline Matrix operator*(const Matrix& a, const Matrix& b) {
    const BL::Field F = BL::lib_field();
    const BL::Mat A = BL::to_mat(F, a), B = BL::to_mat(F, b);
    if (A.c != B.r) throw std::invalid_argument("matrix product: inner dimensions differ");
    return BL::to_ll(BL::mul(F, A, B));
}
inline Matrix matrix_add(const Matrix& a, const Matrix& b, bool subtract) {
    const BL::Field F = BL::lib_field();
    BL::Mat A = BL::to_mat(F, a);
    const BL::Mat B = BL::to_mat(F, b);
    if (A.r != B.r || A.c != B.c) throw std::invalid_argument("matrix sum: shapes differ");
    for (size_t i = 0; i < A.h.size(); ++i) A.h[i] = (u32)(subtract ? F.sub(A.h[i], B.h[i]) : F.add(A.h[i], B.h[i]));
    return BL::to_ll(A);
}
inline Matrix operator+(const Matrix& a, const Matrix& b) { return matrix_add(a, b, false); }
inline Matrix operator-(const Matrix& a, const Matrix& b) { return matrix_add(a, b, true); }
inline Matrix matrix_transpose(const Matrix& a) {
    const BL::Field F = BL::lib_field();
    return BL::to_ll(BL::transpose(BL::to_mat(F, a)));
}
inline Matrix matrix_power(const Matrix& a, unsigned long long e) {   // a^e (a square; a^0 = I)
    const BL::Field F = BL::lib_field();
    const BL::Mat A = BL::to_mat(F, a);
    if (A.r != A.c) throw std::invalid_argument("matrix power: matrix is not square");
    return BL::to_ll(BL::matpow(F, A, e));
}
inline int matrix_rank(const Matrix& a) {
    const BL::Field F = BL::lib_field();
    BL::Mat A = BL::to_mat(F, a);
    std::vector<int> pc;
    return BL::rref(F, A, pc);
}
inline long long matrix_determinant(const Matrix& a) {
    const BL::Field F = BL::lib_field();
    BL::Mat A = BL::to_mat(F, a);
    if (A.r != A.c) throw std::invalid_argument("determinant: matrix is not square");
    if (A.r == 0) return 1;
    u32 det = 0;
    int unused = 0;
    BL::bkg_elim_host(F, A.h.data(), A.r, 0, det, unused);
    return det;
}
inline Matrix matrix_inverse(const Matrix& a) {                 // std::domain_error if a is singular
    const BL::Field F = BL::lib_field();
    const BL::Mat A = BL::to_mat(F, a);
    const int n = A.r;
    if (A.r != A.c) throw std::invalid_argument("inverse: matrix is not square");
    BL::Mat M(n, 2 * n);                                         // [A | I] -> [I | A^{-1}]
    for (int i = 0; i < n; ++i) { std::copy(A.row(i), A.row(i) + n, M.row(i)); M.at(i, n + i) = 1u; }
    std::vector<int> pc;
    BL::rref(F, M, pc);
    if (n > 0 && (pc.size() < (size_t)n || pc[(size_t)n - 1] != n - 1)) throw std::domain_error("inverse: matrix is singular");
    return BL::to_ll(BL::gather(F, M, BL::Idx::range(0, n), BL::Idx::range(n, n)));
}
// Basis of {x : a x = 0} as the columns of an n x f matrix (f = n - rank); an empty Matrix if the null space is {0}.
inline Matrix Null_Space(const Matrix& a) {
    const BL::Field F = BL::lib_field();
    BL::Mat A = BL::to_mat(F, a);
    const int n = A.c;
    std::vector<int> pc;
    const int r = BL::rref(F, A, pc);
    const std::vector<int> fc = BL::complement(n, pc);
    if (fc.empty()) return Matrix();
    BL::Mat E(n, (int)fc.size());                               // E[fc, :] = I, E[pc, :] = -R[:, fc]
    BL::add_at(F, E, fc, 0, 1u);
    BL::scatter_rows(F, E, pc, BL::gather(F, A, BL::Idx::range(0, r), BL::Idx::list(fc)), true);
    return BL::to_ll(E);
}
// One solution x of A x = b (free variables 0); false if there is none.
inline bool Ax_b(const Matrix& A, const vector<long long>& b, vector<long long>& x) {
    const BL::Field F = BL::lib_field();
    const BL::Mat M0 = BL::to_mat(F, A);
    const int m = M0.r, n = M0.c;
    if ((int)b.size() != m) throw std::invalid_argument("Ax_b: size of b differs from the rows of A");
    BL::Mat M(m, n + 1);                                        // [A | b]
    for (int i = 0; i < m; ++i) {
        std::copy(M0.row(i), M0.row(i) + n, M.row(i));
        const long long v = b[(size_t)i] % MOD;
        M.at(i, n) = (u32)(v < 0 ? v + MOD : v);
    }
    std::vector<int> pc;
    const int r = BL::rref(F, M, pc);
    if (r > 0 && pc[(size_t)r - 1] == n) return false;           // a row 0 = nonzero
    x.assign((size_t)n, 0);
    for (int t = 0; t < r; ++t) x[(size_t)pc[(size_t)t]] = M.at(t, n);
    return true;
}
inline bool is_in(const Matrix& A, const vector<long long>& b) { // b in the column space of A?
    vector<long long> x;
    return Ax_b(A, b, x);
}
inline void matrix_print(const Matrix& a) {
    for (const auto& row : a) {
        for (long long v : row) printf("%lld ", v);
        printf("\n");
    }
    printf("\n");
}
// Theorem 2 of the paper: A is diagonalizable over F_p exactly when A^p = A.
inline bool is_diagonalizable(const Matrix& a) {
    const BL::Field F = BL::lib_field();
    const BL::Mat A = BL::to_mat(F, a);
    if (A.r != A.c) throw std::invalid_argument("is_diagonalizable: matrix is not square");
    return BL::matpow(F, A, F.p).h == A.h;
}
// Exact check of a result: A S = S diag(lam) and S invertible.
inline bool verify_diagonalization(const Matrix& a, const BlFlatOut& R, std::string* why = nullptr) {
    const BL::Field F = BL::lib_field();
    const BL::Mat A = BL::to_mat(F, a);
    const int n = A.r;
    auto fail = [&](const char* w) { if (why) *why = w; return false; };
    if (A.c != n || R.n != n || (int)R.lam.size() != n || R.S.size() != (size_t)n * n) return fail("wrong output size");
    BL::Mat S = BL::Mat::from(n, n, std::vector<u32>(R.S));
    const BL::Mat AS = BL::mul(F, A, S);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            if ((u64)AS.at(i, j) != F.mul(S.at(i, j), R.lam[(size_t)j])) return fail("A*S != S*D");
    std::vector<int> pc;
    if (BL::rref(F, S, pc) != n) return fail("S is singular");
    return true;
}
// S^{-1} A S = D (D diagonal) by one of the methods: "spectral" (default), "bkg", "kg" or "hk". The result is checked
// exactly; std::domain_error if A is not diagonalizable over F_p.
inline void matrix_diagonalize(const Matrix& A, Matrix& S, Matrix& D, const std::string& method = "spectral") {
    BlFlatOut R;
    bool ok = false;
    std::string why;
    try {
        if (method == "spectral") matrix_diagonalize_spectral(A, R);
        else if (method == "bkg") matrix_diagonalize_bkg(A, R);
        else if (method == "kg") matrix_diagonalize_kg(A, R);
        else if (method == "hk") matrix_diagonalize_baseline(A, R);
        else throw std::invalid_argument("matrix_diagonalize: unknown method " + method + " (spectral, bkg, kg, hk)");
        ok = verify_diagonalization(A, R, &why);
    }
    catch (const std::runtime_error& e) { why = e.what(); }
    if (!ok) {
        if (!is_diagonalizable(A)) throw std::domain_error("matrix_diagonalize: A is not diagonalizable over F_p (A^p != A)");
        throw std::logic_error("matrix_diagonalize: " + method + " failed on a diagonalizable matrix: " + why);
    }
    const int n = R.n;
    S.assign((size_t)n, vector<long long>((size_t)n));
    D.assign((size_t)n, vector<long long>((size_t)n, 0));
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) S[(size_t)i][(size_t)j] = R.s((size_t)i, (size_t)j);
        D[(size_t)i][(size_t)i] = R.lam[(size_t)i];
    }
}

// =====================================================================================================
//  SELF-TESTS AND TIMING
// =====================================================================================================
namespace BL {
    inline Mat rand_mat(const Field& F, int r, int c, int zero_percent = 0) {
        Mat M(r, c);
        for (auto& v : M.h) v = (zero_percent > 0 && (int)get_rand(100) < zero_percent) ? 0u : (u32)get_rand((long long)F.p);
        return M;
    }

    // A = S diag(eig) S^{-1} with a random invertible S (zero_percent of S's entries set to 0)
    inline Matrix make_diagonalizable(const Field& F, int n, const std::vector<u32>& eig, int zero_percent = 0) {
        Mat S, Sinv;
        for (int tries = 0; ; ++tries) {
            S = tries > 200 ? Mat::identity(n) : rand_mat(F, n, n, zero_percent);
            Mat M(n, 2 * n);
            for (int i = 0; i < n; ++i) { std::copy(S.row(i), S.row(i) + n, M.row(i)); M.at(i, n + i) = 1u; }
            std::vector<int> pc;
            rref(F, M, pc);
            if (n == 0 || (pc.size() >= (size_t)n && pc[(size_t)n - 1] == n - 1)) {
                Sinv = gather(F, M, Idx::range(0, n), Idx::range(n, n));
                break;
            }
        }
        Mat SD = S;
        for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) SD.at(i, j) = (u32)F.mul(S.at(i, j), eig[(size_t)j]);
        return to_ll(mul(F, SD, Sinv));
    }
} // namespace BL

static const char* const BL_TEST_KINDS[7] = { "random", "with zeros", "repeated", "diagonal", "zero", "scalar", "sparse S" };

// Diagonalizable test matrices: 0 random spectrum, 1 with zero eigenvalues, 2 repeated eigenvalues,
// 3 diagonal, 4 zero matrix, 5 scalar matrix, 6 random spectrum with a sparse eigenvector matrix.
inline Matrix bl_test_matrix(const BL::Field& F, int kind, int n) {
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
        Matrix A((size_t)n, vector<long long>((size_t)n, 0));
        for (int i = 0; i < n; ++i) A[(size_t)i][(size_t)i] = eig[(size_t)i];
        return A;
    }
    return make_diagonalizable(F, n, eig, kind == 6 ? 85 : 0);
}

// Test matrices of the paper's experiment: A = S D S^{-1}, D random nonzero eigenvalues, S = F4 F3 F2 F1 a product of
// four random block-unit-triangular factors [I X; 0 I], [I 0; Y I] (blocks of N/2), applied as A <- F A F^{-1} by two
// half-size products each (no inversion). X and Y entries: splitmix64 of (seed, factor, index) mod p.
inline Matrix generate_test_matrix(int N, unsigned long long seed) {
    using namespace BL;
    const Field F = lib_field();
    const int h1 = N / 2, h2 = N - h1;
    const size_t n = (size_t)N;
    std::vector<u32> A(n * n, 0u), X((size_t)h1 * h2 + 1);
    for (int i = 0; i < N; ++i) { u32 v = (u32)get_rand((long long)F.p); A[(size_t)i * n + i] = v ? v : 1u; }
    for (int f = 0; f < 4; ++f) {
        const bool upper = (f % 2) == 0;                        // [I X; 0 I] (X: h1 x h2) or [I 0; Y I] (Y: h2 x h1)
        const int a = upper ? h1 : h2, b = upper ? h2 : h1;
        const u64 sd = kg_mix64(seed + (u64)f);
        for (size_t o = 0; o < (size_t)a * b; ++o) X[o] = (u32)F.red(kg_mix64(sd ^ (o * 0xD1B54A32D192ED03ULL)));
        if (upper) {
            gemm(F, h1, h2, N, X.data(), (size_t)h2, A.data() + (size_t)h1 * n, n, A.data(), n, 1);   // top rows += X A_bottom
            gemm(F, N, h1, h2, A.data(), n, X.data(), (size_t)h2, A.data() + h1, n, 2);               // right cols -= A_left X
        }
        else {
            gemm(F, h2, h1, N, X.data(), (size_t)h1, A.data(), n, A.data() + (size_t)h1 * n, n, 1);   // bottom rows += Y A_top
            gemm(F, N, h2, h1, A.data() + h1, n, X.data(), (size_t)h1, A.data(), n, 2);               // left cols -= A_right Y
        }
    }
    return to_ll(Mat::from(N, N, std::move(A)));
}

// Runs fn and checks its result exactly; false with the reason on an exception or a wrong result.
template <class Fn>
inline bool bl_test_run(const Matrix& A, BlFlatOut& R, Fn fn, std::string& why) {
    try { fn(R); }
    catch (const std::exception& e) { why = std::string("exception: ") + e.what(); return false; }
    return verify_diagonalization(A, R, &why);
}

inline bool method_self_test(int method) {
    const BL::Field F = BL::lib_field();
    const char* name = method == 0 ? "Hessenberg-Krylov" : method == 1 ? "Keller-Gehrig" : "Block Keller-Gehrig";
    const int ns[8] = { 1, 2, 3, 5, 17, 64, 150, 600 };
    const int nn = method == 2 ? 8 : 7;
    int fails = 0, runs = 0, deflated = 0, blocks = 0, fallbacks = 0, redraws = 0, all_points = 0, proj = 0, misses = 0;
    auto check = [&](const Matrix& A, int kind, int n) {
        ++runs;
        BlFlatOut R;
        KgTimes T;
        std::string why;
        const bool ok = bl_test_run(A, R, [&](BlFlatOut& r) {
            if (method == 0) matrix_diagonalize_baseline(A, r);
            else if (method == 1) matrix_diagonalize_kg(A, r, &T);
            else matrix_diagonalize_bkg(A, r, &T);
            }, why);
        if (T.levels > 1) ++deflated;
        if (T.block_levels > 0) ++blocks;
        proj += T.block_levels;
        misses += T.block_misses;
        fallbacks += T.fallbacks;
        redraws += T.redraws;
        all_points += T.all_points;
        if (!ok) { ++fails; printf("  FAIL: %s, p=%lld, %s, n=%d: %s\n", name, MOD, BL_TEST_KINDS[kind], n, why.c_str()); }
        };
    for (int kind = 0; kind < 7; ++kind)
        for (int ni = 0; ni < nn; ++ni) check(bl_test_matrix(F, kind, ns[ni]), kind, ns[ni]);
    printf("  %-20s %3d/%3d passed", name, runs - fails, runs);
    if (method == 1) printf(" (%d with quotient levels, %d with vector blocks)", deflated, blocks);
    if (method == 2)
        printf(" (%d with quotient levels; %d levels with det P at all points of F_p; %d projector levels,\n"
            "                       %d projector blocks not used; %d random blocks drawn again; %d levels by the classic method)",
            deflated, all_points, proj, misses, redraws, fallbacks);
    printf("\n");
    if (method == 2 && MOD < 1000) {                             // small fields: every level by the classic method
        const int f0 = fails, r0 = runs, b0 = proj;
        {
            struct BlockSizeScope { int saved = BL::g_bkg_s; ~BlockSizeScope() { BL::g_bkg_s = saved; } } bs;
            BL::g_bkg_s = 1;
            for (int kind = 0; kind < 7; ++kind)
                for (int ni = 0; ni < nn; ++ni) check(bl_test_matrix(F, kind, ns[ni]), kind, ns[ni]);
        }
        printf("  %-20s %3d/%3d passed (block size 1: classic levels, %d projector levels)\n", "  same, classic",
            (runs - r0) - (fails - f0), runs - r0, proj - b0);
    }
    return fails == 0;
}

// Block Keller-Gehrig with its Las Vegas safety nets forced (once per run; MOD set and restored here):
//  - random blocks forced to count as not generic, on matrices that one block level solves, in a large field (where a
//    random block fails with negligible probability, so that the counters are exact): BL_BKG_TRIES - 1 of them (drawn
//    again until the last try succeeds) and BL_BKG_TRIES (the classic level);
//  - a projector block for the known eigenvalues of a quotient forced to count as not exact, in F_3 at n = 400 (block
//    level, quotient with the 3 eigenvalues known): the next block level runs instead, and its quotient is again a
//    projector level (exactly one block not used, at least one projector level).
inline bool bkg_forced_tests() {
    const long long saved = MOD;
    int fails = 0, forced_ok = 0, forced_runs = 0, inexact_ok = 0, inexact_runs = 0;
    printf("\n[Self-tests] block Keller-Gehrig with forced failures\n");
    try {
        MOD = 2147483579;
        const BL::Field G = BL::lib_field();
        for (int n : { 64, 600 })
            for (int forced : { BL::BL_BKG_TRIES - 1, BL::BL_BKG_TRIES }) {
                const Matrix A = bl_test_matrix(G, 0, n);
                ++forced_runs;
                BlFlatOut R;
                KgTimes T;
                std::string why;
                BL::g_bkg_test_nongeneric = forced;
                const bool ok = bl_test_run(A, R, [&](BlFlatOut& r) { matrix_diagonalize_bkg(A, r, &T); }, why);
                BL::g_bkg_test_nongeneric = 0;
                if (ok && T.redraws == BL::BL_BKG_TRIES - 1 && T.fallbacks == (forced == BL::BL_BKG_TRIES ? 1 : 0)) ++forced_ok;
                else {
                    ++fails;
                    printf("  FAIL: n=%d, %d blocks forced not generic: %s (redraws %d, classic levels %d)\n", n, forced,
                        ok ? "wrong counters" : why.c_str(), T.redraws, T.fallbacks);
                }
            }
        MOD = 3;
        const BL::Field F3 = BL::lib_field();
        const Matrix A = bl_test_matrix(F3, 0, 400);
        ++inexact_runs;
        BlFlatOut R;
        KgTimes T;
        std::string why;
        BL::g_bkg_test_inexact = 1;
        const bool ok = bl_test_run(A, R, [&](BlFlatOut& r) { matrix_diagonalize_bkg(A, r, &T); }, why);
        const bool spent = BL::g_bkg_test_inexact == 0;
        BL::g_bkg_test_inexact = 0;
        if (ok && spent && T.block_misses == 1 && T.block_levels >= 1) ++inexact_ok;
        else {
            ++fails;
            printf("  FAIL: p=3, n=400, a projector block forced not exact: %s (blocks not used %d, projector levels %d)\n",
                ok ? "wrong counters" : why.c_str(), T.block_misses, T.block_levels);
        }
    }
    catch (...) { MOD = saved; BL::g_bkg_test_nongeneric = 0; BL::g_bkg_test_inexact = 0; throw; }
    MOD = saved;
    printf("  %-20s %3d/%3d passed (p = 2147483579, n = 64, 600: %d forced: drawn again, %d: the classic level)\n",
        "forced redraws", forced_ok, forced_runs, BL::BL_BKG_TRIES - 1, BL::BL_BKG_TRIES);
    printf("  %-20s %3d/%3d passed (p = 3, n = 400: a projector block forced not exact, block levels instead)\n",
        "forced inexact", inexact_ok, inexact_runs);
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
    { "wide-max", { 6, 10, true, -1, 1 } } };   // the largest D with n/D >= 1: up to about n blocks
struct SpecConfigScope {
    SpecConfig saved;
    explicit SpecConfigScope(const SpecConfig& c) : saved(g_spec) { g_spec = c; }
    ~SpecConfigScope() { g_spec = saved; }
};

// Full Spectral diagonalizations with exact verification: every configuration, kind and size; with sizes above p when
// p is small (every eigenvalue repeated).
inline bool spectral_self_test() {
    const BL::Field F = BL::lib_field();
    int fails = 0, runs = 0, wide = 0;
    std::vector<int> ns = { 1, 2, 3, 5, 17, 64, 150 };
    if (MOD < 300) ns.push_back(300);
    for (const SpecTestConfig& tc : BL_SPEC_TEST_CONFIGS) {
        SpecConfigScope cs(tc.c);
        for (int kind = 0; kind < 7; ++kind)
            for (int n : ns) {
                const Matrix A = bl_test_matrix(F, kind, n);
                ++runs;
                BlFlatOut R;
                SpectralTimes T;
                std::string why;
                if (!bl_test_run(A, R, [&](BlFlatOut& r) { matrix_diagonalize_spectral(A, r, &T); }, why)) {
                    ++fails;
                    printf("  FAIL: Spectral, p=%lld, %s, %s, n=%d: %s\n", MOD, tc.name, BL_TEST_KINDS[kind], n, why.c_str());
                }
                if (T.wide_D > 0) ++wide;
            }
    }
    printf("  %-20s %3d/%3d passed (%d with a wide first split; configurations: default, descent, descent-binary,\n"
        "                       small, classic-kg, wide, wide-small, wide-max)\n", "Spectral", runs - fails, runs, wide);
    return fails == 0;
}

// Library functions and the diagonalizability criterion.
inline bool library_self_test() {
    const BL::Field F = BL::lib_field();
    int fails = 0, runs = 0;
    auto check = [&](bool ok, const char* what) { ++runs; if (!ok) { ++fails; printf("  FAIL: library, p=%lld: %s\n", MOD, what); } };
    auto rnd = [&](int r, int c) { return BL::to_ll(BL::rand_mat(F, r, c)); };
    for (int n : { 1, 2, 7, 40 }) {
        const Matrix A = rnd(n, n), B = rnd(n, n);
        check(matrix_determinant(A * B) == (long long)F.mul((u64)matrix_determinant(A), (u64)matrix_determinant(B)), "det(AB) = det(A) det(B)");
        if (matrix_determinant(A) != 0) {
            check(matrix_rank(A) == n, "rank of an invertible matrix");
            check(A * matrix_inverse(A) == I_n(n) && matrix_inverse(A) * A == I_n(n), "inverse");
        }
        check(matrix_power(A, 5) == A * A * A * A * A && matrix_power(A, 0) == I_n(n), "power");
        check(matrix_transpose(A * B) == matrix_transpose(B) * matrix_transpose(A), "transpose of a product");
        check((A + B) - B == A, "sum and difference");
    }
    for (int r : { 1, 3, 20 }) {                                 // rank-r 30 x 25 matrix
        const Matrix A = rnd(30, r) * rnd(r, 25);
        const Matrix N = Null_Space(A);
        check(matrix_rank(A) == r, "rank of a product of rank r");
        check(!N.empty() && (int)N[0].size() == 25 - matrix_rank(A) && matrix_rank(N) == 25 - matrix_rank(A), "null space dimension");
        check(!N.empty() && matrix_rank(A * N) == 0, "A N = 0");
        const Matrix x0 = rnd(25, 1);
        const Matrix b = A * x0;
        vector<long long> bv(30), x;
        for (int i = 0; i < 30; ++i) bv[(size_t)i] = b[(size_t)i][0];
        check(Ax_b(A, bv, x) && is_in(A, bv), "A x = b solvable");
        Matrix xm(25, vector<long long>(1));
        for (int i = 0; i < 25; ++i) xm[(size_t)i][0] = x[(size_t)i];
        check(A * xm == b, "A x = b solution");
        {                                                        // a random b: in the column space iff rank [A | b] = rank A
            vector<long long> ev(30);
            Matrix Ae = A;
            for (int i = 0; i < 30; ++i) { ev[(size_t)i] = get_rand(MOD); Ae[(size_t)i].push_back(ev[(size_t)i]); }
            check(is_in(A, ev) == (matrix_rank(Ae) == matrix_rank(A)), "is_in agrees with the rank test");
        }
    }
    {                                                            // the criterion, and a matrix that is not diagonalizable
        const Matrix A = bl_test_matrix(F, 0, 12);
        check(is_diagonalizable(A), "A^p = A for a diagonalizable matrix");
        Matrix S, D;
        matrix_diagonalize(A, S, D);
        check(A * S == S * D && matrix_determinant(S) != 0, "matrix_diagonalize");
        Matrix J = I_n(4);
        J[0][1] = 1;                                             // Jordan block: not diagonalizable
        check(!is_diagonalizable(J), "A^p != A for a Jordan block");
        for (const char* m : { "spectral", "bkg", "kg", "hk" }) {
            bool thrown = false;
            try { matrix_diagonalize(J, S, D, m); }
            catch (const std::domain_error&) { thrown = true; }
            check(thrown, "matrix_diagonalize rejects a Jordan block");
        }
    }
    printf("  %-20s %3d/%3d passed\n", "Library", runs - fails, runs);
    return fails == 0;
}

inline std::string factor_text(long long p) {                  // "2 * 3^2 * 7"
    std::string s;
    long long x = p;
    for (long long q = 2; q * q <= x; ++q) {
        int e = 0;
        while (x % q == 0) { x /= q; ++e; }
        if (e) s += (s.empty() ? "" : " * ") + std::to_string(q) + (e > 1 ? "^" + std::to_string(e) : "");
    }
    if (x > 1) s += (s.empty() ? "" : " * ") + std::to_string(x);
    return s.empty() ? "1" : s;
}

inline bool self_tests(const std::vector<long long>& primes) {
    bool all = true;
    for (long long p : primes) {
        MOD = p;
        printf("\n[Self-tests] p = %lld (p-1 = %s)\n", p, factor_text(p - 1).c_str());
        all = library_self_test() && all;
        all = method_self_test(0) && all;
        all = spectral_self_test() && all;
        all = method_self_test(1) && all;
        all = method_self_test(2) && all;
    }
    all = bkg_forced_tests() && all;
    printf("\n[Self-tests] %s\n", all ? "ALL PASSED" : "SOME CHECKS FAILED");
    return all;
}

// One matrix of the paper's experiment, solved by every method (or one), timed and checked exactly.
inline bool time_methods(long long p, int n, const std::string& only, unsigned long long seed) {
    MOD = p;
    set_seed(seed);
    const Matrix A = generate_test_matrix(n, seed);
    bool all = true;
    for (const char* m : { "spectral", "bkg", "kg", "hk" }) {
        if (!only.empty() && only != m) continue;
        BlFlatOut R;
        SpectralTimes ts;
        KgTimes tk;
        BaselineTimes tb;
        const auto t0 = BL::clk::now();
        std::string why;
        bool ok = true;
        try {
            if (!strcmp(m, "spectral")) matrix_diagonalize_spectral(A, R, &ts);
            else if (!strcmp(m, "bkg")) matrix_diagonalize_bkg(A, R, &tk);
            else if (!strcmp(m, "kg")) matrix_diagonalize_kg(A, R, &tk);
            else matrix_diagonalize_baseline(A, R, &tb);
        }
        catch (const std::exception& e) { ok = false; why = e.what(); }
        const double t = BL::secs_since(t0);
        if (ok) ok = verify_diagonalization(A, R, &why);
        all = all && ok;
        char info[160] = "";
        if (!strcmp(m, "spectral"))
            snprintf(info, sizeof info, "first split %s, %d stages, local HK %d, local KG %d", ts.wide_D ? ("D = " + std::to_string(ts.wide_D)).c_str() : "binary",
                ts.stages, ts.local_hk, ts.local_kg);
        else if (!strcmp(m, "bkg"))
            snprintf(info, sizeof info, "block size %d, %d levels (%d with det P at all points of F_p, %d projector levels), %d random blocks drawn again, %d levels classic",
                tk.block, tk.levels, tk.all_points, tk.block_levels, tk.redraws, tk.fallbacks);
        else if (!strcmp(m, "kg")) snprintf(info, sizeof info, "%d levels", tk.levels);
        printf("  p=%-10lld n=%-5d %-9s %9.3f s  %s  %s\n", p, n, m, t, ok ? "verified" : ("FAILED: " + why).c_str(), info);
    }
    return all;
}

static const char* const BL_USAGE =
    "Usage:  la_finite                    self-tests, then a timing comparison of the four methods\n"
    "        la_finite test               self-tests only\n"
    "        la_finite p n [method]       one random diagonalizable n x n matrix mod p (the paper's generator), solved by\n"
    "                                     every method or by one of spectral, bkg, kg, hk; timed and checked exactly\n";

int main(int argc, char** argv) {
    setvbuf(stdout, nullptr, _IONBF, 0);                         // progress visible when the output is redirected
    const std::vector<long long> test_primes = {
        2, 3, 5, 7, 13, 257,          // tiny fields: n > p, every eigenvalue repeated
        7681, 65537,                  // p-1 = 2^9 * 3 * 5, 2^16 (every stage direct)
        131071, 524287,               // 2^17 - 1: p-1 = 2 * 3 * 5 * 17 * 257;  2^19 - 1: p-1 = 2 * 3^3 * 7 * 19 * 73
        100000007,                    // p-1 = 2 * 491 * 101833 (Hessenberg-Krylov stages)
        2013265921, 2147483579        // p-1 = 2^27 * 3 * 5;  largest safe prime below 2^31: p-1 = 2 * 1073741789
    };
    try {
        if (argc == 1 || (argc == 2 && !strcmp(argv[1], "test"))) {
            const bool ok = self_tests(test_primes);
            if (argc == 2) return ok ? 0 : 1;
            printf("\n[Timing] one matrix per row (the paper's generator), one CPU thread\n");
            bool all = ok;
            for (long long p : { 257LL, 65537LL, 2147483579LL })
                for (int n : { 250, 500 }) all = time_methods(p, n, "", 4242) && all;
            return all ? 0 : 1;
        }
        if (argc == 3 || argc == 4) {
            const long long p = std::stoll(argv[1]);
            const int n = std::stoi(argv[2]);
            const std::string m = argc == 4 ? argv[3] : "";
            if (p < 2 || p >= (1LL << 31) || n < 0) throw std::invalid_argument("p must be a prime below 2^31 and n >= 0");
            for (long long q = 2; q * q <= p; ++q) if (p % q == 0) throw std::invalid_argument("p must be a prime");
            if (!m.empty() && m != "spectral" && m != "bkg" && m != "kg" && m != "hk") throw std::invalid_argument("unknown method " + m);
            printf("p = %lld (p-1 = %s), n = %d\n", p, factor_text(p - 1).c_str(), n);
            return time_methods(p, n, m, 4242) ? 0 : 1;
        }
        printf("%s", BL_USAGE);
        return 2;
    }
    catch (const std::exception& e) {
        printf("Error: %s\n%s", e.what(), BL_USAGE);
        return 2;
    }
}
