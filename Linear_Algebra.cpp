// =====================================================================================================
//  Linear_Algebra.cpp  --  matrices over the rationals (exact, Ratio) and the reals (long double), C++17, CPU
//
//  Ratio is an exact rational number: a sign bit and an unsigned 64-bit numerator a and denominator b, always
//  in lowest terms. A result that does not fit in 64 bits throws std::overflow_error (it is never silently
//  wrong). Every matrix function is a template for T = Ratio (exact) or long double (floating point: pivots of
//  largest magnitude, comparisons with a tolerance). Matrices are vector<vector<T>> (row-major), vectors are
//  vector<T>.
//
//    Ratio:     + - * / (also with integers), < <= > >= == !=, normalize(), value(), Ratio_print(),
//               Ratio_power()
//    matrices:  == != * + -, matrix * vector, vector * vector (dot product), scalar * vector, vector + - vector
//    functions: I_n, matrix_transpose, matrix_power, matrix_rank, matrix_determinant, matrix_inverse,
//               Null_Space, Ax_b, matrix_full_row_rank, change_of_basis_P, LU_decomposition,
//               QR_decomposition, Eigen_Approx (long double, symmetric), RatioMat_to_LDMat, matrix_print,
//               vector_print
//  Errors (a singular matrix, sizes that do not match, ...) throw std::invalid_argument, std::domain_error or
//  std::runtime_error with a message; nothing calls exit().
//
//  Build:  g++ -O2 -std=c++17 Linear_Algebra.cpp -o la_real          (MSVC: cl /O2 /std:c++17 /EHsc)
//  Run:    la_real          an exact least-squares example, then self-checks of every function
// =====================================================================================================
#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdio>
#include <numeric>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>
using namespace std;

typedef unsigned long long ull;

// ---------------------------------------------------------------------------------------------------
//  Ratio
// ---------------------------------------------------------------------------------------------------
inline ull gcd_ull(ull a, ull b) {
    while (b) { const ull t = a % b; a = b; b = t; }
    return a;
}
inline ull mul_checked(ull a, ull b) {
    if (a != 0 && b > ULLONG_MAX / a) throw std::overflow_error("Ratio: result does not fit in 64 bits");
    return a * b;
}
inline ull add_checked(ull a, ull b) {
    if (b > ULLONG_MAX - a) throw std::overflow_error("Ratio: result does not fit in 64 bits");
    return a + b;
}
// a * b as a 128-bit number hi:lo (exact comparisons of cross products)
inline void mul_wide(ull a, ull b, ull& hi, ull& lo) {
    const ull a0 = a & 0xFFFFFFFFULL, a1 = a >> 32, b0 = b & 0xFFFFFFFFULL, b1 = b >> 32;
    const ull p00 = a0 * b0, p01 = a0 * b1, p10 = a1 * b0, p11 = a1 * b1;
    const ull mid = (p00 >> 32) + (p01 & 0xFFFFFFFFULL) + (p10 & 0xFFFFFFFFULL);
    lo = (mid << 32) | (p00 & 0xFFFFFFFFULL);
    hi = p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32);
}

struct Ratio {
    bool sign = false;          // true: negative (zero is never negative)
    ull a = 0, b = 1;           // |value| = a / b, in lowest terms, b > 0

    Ratio() {}
    template <class I, std::enable_if_t<std::is_integral<I>::value, int> = 0>
    Ratio(I k) {                                                 // from any integer (also LLONG_MIN)
        if constexpr (std::is_signed<I>::value) { sign = k < 0; a = sign ? 0ULL - (ull)(long long)k : (ull)k; }
        else a = (ull)k;
    }
    Ratio(long long num, long long den) {
        if (!den) throw std::domain_error("Ratio: zero denominator");
        sign = (num < 0) != (den < 0);
        a = num < 0 ? 0ULL - (ull)num : (ull)num;
        b = den < 0 ? 0ULL - (ull)den : (ull)den;
        normalize();
    }
    Ratio(bool negative, ull num, ull den) : sign(negative), a(num), b(den) {
        if (!den) throw std::domain_error("Ratio: zero denominator");
        normalize();
    }
    void normalize() {                                           // lowest terms; zero is 0 / 1 and not negative
        if (!a) { sign = false; b = 1; return; }
        const ull d = gcd_ull(a, b);
        a /= d;
        b /= d;
    }
    long double value() const {
        const long double v = (long double)a / (long double)b;
        return sign ? -v : v;
    }
    void Ratio_print(bool decimal) const {
        if (sign) printf("-");
        if (decimal) printf("%Lf\t", (long double)a / (long double)b);
        else printf("%llu / %llu\t\t", a, b);
    }
};

inline Ratio operator-(const Ratio& x) {
    Ratio r = x;
    if (r.a) r.sign = !r.sign;
    return r;
}
inline Ratio operator*(const Ratio& x, const Ratio& y) {
    if (!x.a || !y.a) return Ratio();
    const ull g1 = gcd_ull(x.a, y.b), g2 = gcd_ull(y.a, x.b);   // cancel first: the product is then in lowest terms
    return Ratio(x.sign != y.sign, mul_checked(x.a / g1, y.a / g2), mul_checked(x.b / g2, y.b / g1));
}
inline Ratio operator/(const Ratio& x, const Ratio& y) {
    if (!y.a) throw std::domain_error("Ratio: division by zero");
    return x * Ratio(y.sign, y.b, y.a);
}
inline Ratio operator+(const Ratio& x, const Ratio& y) {
    if (!x.a) return y;
    if (!y.a) return x;
    const ull g = gcd_ull(x.b, y.b), bx = x.b / g, by = y.b / g;   // common denominator g bx by
    const ull p = mul_checked(x.a, by), q = mul_checked(y.a, bx);
    bool neg;
    ull num;
    if (x.sign == y.sign) { neg = x.sign; num = add_checked(p, q); }
    else if (p >= q) { neg = x.sign; num = p - q; }
    else { neg = y.sign; num = q - p; }
    if (!num) return Ratio();
    const ull g2 = gcd_ull(num, g);                              // gcd(num, bx by) = 1, so this is all that cancels
    return Ratio(neg, num / g2, mul_checked(mul_checked(g / g2, bx), by));
}
inline Ratio operator-(const Ratio& x, const Ratio& y) { return x + (-y); }
inline Ratio& operator+=(Ratio& x, const Ratio& y) { return x = x + y; }
inline Ratio& operator-=(Ratio& x, const Ratio& y) { return x = x - y; }
inline Ratio& operator*=(Ratio& x, const Ratio& y) { return x = x * y; }
inline Ratio& operator/=(Ratio& x, const Ratio& y) { return x = x / y; }

// -1, 0, 1 as x <, =, > y (exact: cross products in 128 bits)
inline int ratio_compare(const Ratio& x, const Ratio& y) {
    const int sx = x.a ? (x.sign ? -1 : 1) : 0, sy = y.a ? (y.sign ? -1 : 1) : 0;
    if (sx != sy) return sx < sy ? -1 : 1;
    if (sx == 0) return 0;
    ull h1, l1, h2, l2;
    mul_wide(x.a, y.b, h1, l1);
    mul_wide(y.a, x.b, h2, l2);
    const int c = h1 != h2 ? (h1 < h2 ? -1 : 1) : l1 != l2 ? (l1 < l2 ? -1 : 1) : 0;
    return sx > 0 ? c : -c;
}
inline bool operator==(const Ratio& x, const Ratio& y) { return x.sign == y.sign && x.a == y.a && x.b == y.b; }
inline bool operator!=(const Ratio& x, const Ratio& y) { return !(x == y); }
inline bool operator<(const Ratio& x, const Ratio& y) { return ratio_compare(x, y) < 0; }
inline bool operator<=(const Ratio& x, const Ratio& y) { return ratio_compare(x, y) <= 0; }
inline bool operator>(const Ratio& x, const Ratio& y) { return ratio_compare(x, y) > 0; }
inline bool operator>=(const Ratio& x, const Ratio& y) { return ratio_compare(x, y) >= 0; }

template <class T>
inline T Ratio_power(T a, ull n) {                               // a^n by squaring (T = Ratio or long double)
    T res = 1;
    for (; n; n >>= 1, a = a * a)
        if (n & 1) res = res * a;
    return res;
}

// ---------------------------------------------------------------------------------------------------
//  Scalars: exact zero and equality for Ratio, a tolerance for long double
// ---------------------------------------------------------------------------------------------------
static const long double LA_EPS = 1e-12L;   // long double entries of at most this magnitude count as zero (pivots)
static const long double LA_TOL = 1e-9L;    // long double values this close (relative, at least absolute) are equal

inline bool is_zero(const Ratio& x) { return x.a == 0; }
inline bool is_zero(long double x) { return std::fabs(x) <= LA_EPS; }
inline bool approx_equal(const Ratio& x, const Ratio& y) { return x == y; }
inline bool approx_equal(long double x, long double y, long double tol = LA_TOL) {
    return std::fabs(x - y) <= tol * std::max({ 1.0L, std::fabs(x), std::fabs(y) });
}

// ---------------------------------------------------------------------------------------------------
//  Matrix and vector operators (for entries Ratio or floating point; other vectors keep the standard ones)
// ---------------------------------------------------------------------------------------------------
template <class T>
using if_scalar = std::enable_if_t<std::is_same<T, Ratio>::value || std::is_floating_point<T>::value, int>;

template <class T>
inline size_t cols(const vector<vector<T>>& a) { return a.empty() ? 0 : a[0].size(); }

template <class T>
inline void check_rect(const vector<vector<T>>& a, const char* who) {
    for (const auto& row : a)
        if (row.size() != cols(a)) throw std::invalid_argument(std::string(who) + ": rows of different lengths");
}

template <class T, if_scalar<T> = 0>
inline bool operator==(const vector<vector<T>>& a, const vector<vector<T>>& b) {
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i) {
        if (a[i].size() != b[i].size()) return false;
        for (size_t j = 0; j < a[i].size(); ++j)
            if (!approx_equal(a[i][j], b[i][j])) return false;
    }
    return true;
}
template <class T, if_scalar<T> = 0>
inline bool operator!=(const vector<vector<T>>& a, const vector<vector<T>>& b) { return !(a == b); }
inline bool operator==(const vector<vector<Ratio>>& a, const vector<vector<long double>>& b) {   // exact vs floating point
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i) {
        if (a[i].size() != b[i].size()) return false;
        for (size_t j = 0; j < a[i].size(); ++j)
            if (!approx_equal(a[i][j].value(), b[i][j])) return false;
    }
    return true;
}
inline bool operator!=(const vector<vector<Ratio>>& a, const vector<vector<long double>>& b) { return !(a == b); }
template <class T, if_scalar<T> = 0>
inline bool operator==(const vector<T>& a, const vector<T>& b) {
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i)
        if (!approx_equal(a[i], b[i])) return false;
    return true;
}
template <class T, if_scalar<T> = 0>
inline bool operator!=(const vector<T>& a, const vector<T>& b) { return !(a == b); }

template <class T, if_scalar<T> = 0>
inline vector<vector<T>> operator*(const vector<vector<T>>& a, const vector<vector<T>>& b) {
    check_rect(a, "matrix product");
    check_rect(b, "matrix product");
    if (cols(a) != b.size()) throw std::invalid_argument("matrix product: sizes do not match");
    vector<vector<T>> R(a.size(), vector<T>(cols(b), T(0)));
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t k = 0; k < b.size(); ++k) {
            if (is_zero(a[i][k]) && std::is_same<T, Ratio>::value) continue;   // exact zeros contribute nothing
            for (size_t j = 0; j < cols(b); ++j) R[i][j] = R[i][j] + a[i][k] * b[k][j];
        }
    return R;
}
template <class T, if_scalar<T> = 0>
inline vector<T> operator*(const vector<vector<T>>& a, const vector<T>& v) {
    check_rect(a, "matrix-vector product");
    if (cols(a) != v.size()) throw std::invalid_argument("matrix-vector product: sizes do not match");
    vector<T> R(a.size(), T(0));
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < v.size(); ++j) R[i] = R[i] + a[i][j] * v[j];
    return R;
}
template <class T, if_scalar<T> = 0>
inline T operator*(const vector<T>& a, const vector<T>& b) {    // dot product
    if (a.size() != b.size()) throw std::invalid_argument("dot product: sizes do not match");
    T r = 0;
    for (size_t i = 0; i < a.size(); ++i) r = r + a[i] * b[i];
    return r;
}
template <class T, if_scalar<T> = 0>
inline vector<T> operator*(const T& s, const vector<T>& v) {
    vector<T> R(v.size());
    for (size_t i = 0; i < v.size(); ++i) R[i] = s * v[i];
    return R;
}
template <class T, if_scalar<T> = 0>
inline vector<vector<T>> matrix_add(const vector<vector<T>>& a, const vector<vector<T>>& b, bool subtract) {
    check_rect(a, "matrix sum");
    check_rect(b, "matrix sum");
    if (a.size() != b.size() || cols(a) != cols(b)) throw std::invalid_argument("matrix sum: sizes do not match");
    vector<vector<T>> R = a;
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < cols(a); ++j) R[i][j] = subtract ? a[i][j] - b[i][j] : a[i][j] + b[i][j];
    return R;
}
template <class T, if_scalar<T> = 0>
inline vector<vector<T>> operator+(const vector<vector<T>>& a, const vector<vector<T>>& b) { return matrix_add(a, b, false); }
template <class T, if_scalar<T> = 0>
inline vector<vector<T>> operator-(const vector<vector<T>>& a, const vector<vector<T>>& b) { return matrix_add(a, b, true); }
template <class T, if_scalar<T> = 0>
inline vector<T> vector_add(const vector<T>& a, const vector<T>& b, bool subtract) {
    if (a.size() != b.size()) throw std::invalid_argument("vector sum: sizes do not match");
    vector<T> R(a.size());
    for (size_t i = 0; i < a.size(); ++i) R[i] = subtract ? a[i] - b[i] : a[i] + b[i];
    return R;
}
template <class T, if_scalar<T> = 0>
inline vector<T> operator+(const vector<T>& a, const vector<T>& b) { return vector_add(a, b, false); }
template <class T, if_scalar<T> = 0>
inline vector<T> operator-(const vector<T>& a, const vector<T>& b) { return vector_add(a, b, true); }

// ---------------------------------------------------------------------------------------------------
//  Basic functions
// ---------------------------------------------------------------------------------------------------
template <class T = Ratio>
inline vector<vector<T>> I_n(size_t n) {
    vector<vector<T>> I(n, vector<T>(n, T(0)));
    for (size_t i = 0; i < n; ++i) I[i][i] = 1;
    return I;
}
template <class T>
inline vector<vector<T>> matrix_transpose(const vector<vector<T>>& a) {
    check_rect(a, "matrix_transpose");
    vector<vector<T>> R(cols(a), vector<T>(a.size()));
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < cols(a); ++j) R[j][i] = a[i][j];
    return R;
}
template <class T>
inline vector<vector<T>> matrix_power(vector<vector<T>> a, ull n) {   // a^n by squaring (a^0 = I)
    check_rect(a, "matrix_power");
    if (a.size() != cols(a)) throw std::invalid_argument("matrix_power: matrix is not square");
    vector<vector<T>> res = I_n<T>(a.size());
    for (; n; n >>= 1) {
        if (n & 1) res = res * a;
        if (n > 1) a = a * a;
    }
    return res;
}
inline vector<vector<long double>> RatioMat_to_LDMat(const vector<vector<Ratio>>& A) {
    vector<vector<long double>> R(A.size());
    for (size_t i = 0; i < A.size(); ++i)
        for (const Ratio& x : A[i]) R[i].push_back(x.value());
    return R;
}
inline void matrix_print(const vector<vector<Ratio>>& a, bool decimal) {
    for (const auto& row : a) {
        for (const Ratio& x : row) x.Ratio_print(decimal);
        printf("\n");
    }
    printf("\n\n");
}
inline void matrix_print(const vector<vector<long double>>& a) {
    for (const auto& row : a) {
        for (long double x : row) printf("%Lf\t", x);
        printf("\n");
    }
    printf("\n\n");
}
inline void vector_print(const vector<Ratio>& a, bool decimal) {
    for (const Ratio& x : a) x.Ratio_print(decimal);
    printf("\n\n\n");
}
inline void vector_print(const vector<long double>& a) {
    for (long double x : a) printf("%Lf\t", x);
    printf("\n\n\n");
}

// ---------------------------------------------------------------------------------------------------
//  Elimination
// ---------------------------------------------------------------------------------------------------
// Pivot row for column c among rows r0.. (-1: none). Ratio: the first nonzero entry (exact arithmetic, any nonzero
// pivot is exact); long double: the entry of largest magnitude (partial pivoting).
template <class T>
inline int pivot_row(const vector<vector<T>>& A, size_t r0, size_t c) {
    int best = -1;
    for (size_t r = r0; r < A.size(); ++r) {
        if (is_zero(A[r][c])) continue;
        if constexpr (std::is_floating_point<T>::value) {
            if (best < 0 || std::fabs(A[r][c]) > std::fabs(A[(size_t)best][c])) best = (int)r;
        }
        else return (int)r;
    }
    return best;
}

// Reduced row echelon form of A in place (Gauss-Jordan with row exchanges), pivots in the first ncols columns only
// (the other columns, such as a right-hand side, are carried along). Returns the pivot columns; rows 0..rank-1 are
// the pivot rows (pivot 1, zeros above and below it), the others are zero in the first ncols columns.
// perm (optional): perm[i] = the original index of the row that is now row i.
template <class T>
inline vector<size_t> row_reduce(vector<vector<T>>& A, size_t ncols, vector<size_t>* perm = nullptr) {
    const size_t m = A.size(), n = cols(A);
    if (perm) { perm->resize(m); std::iota(perm->begin(), perm->end(), (size_t)0); }
    vector<size_t> pc;
    size_t r = 0;
    for (size_t c = 0; c < ncols && r < m; ++c) {
        const int pr = pivot_row(A, r, c);
        if (pr < 0) continue;
        if ((size_t)pr != r) {
            std::swap(A[(size_t)pr], A[r]);
            if (perm) std::swap((*perm)[(size_t)pr], (*perm)[r]);
        }
        const T piv = A[r][c];
        for (size_t j = c + 1; j < n; ++j) A[r][j] = A[r][j] / piv;
        A[r][c] = 1;
        for (size_t i = 0; i < m; ++i) {
            if (i == r) continue;
            const T f = A[i][c];
            if (!is_zero(f))
                for (size_t j = c + 1; j < n; ++j) A[i][j] = A[i][j] - f * A[r][j];
            A[i][c] = 0;
        }
        pc.push_back(c);
        ++r;
    }
    return pc;
}

template <class T>
inline size_t matrix_rank(vector<vector<T>> A) {
    check_rect(A, "matrix_rank");
    return row_reduce(A, cols(A)).size();
}

template <class T>
inline T matrix_determinant(vector<vector<T>> a) {               // forward elimination with row exchanges
    check_rect(a, "matrix_determinant");
    const size_t n = a.size();
    if (cols(a) != n) throw std::invalid_argument("matrix_determinant: matrix is not square");
    T det = 1;
    for (size_t c = 0; c < n; ++c) {
        const int pr = pivot_row(a, c, c);
        if (pr < 0) return T(0);
        if ((size_t)pr != c) { std::swap(a[(size_t)pr], a[c]); det = -det; }
        det = det * a[c][c];
        for (size_t i = c + 1; i < n; ++i) {
            if (is_zero(a[i][c])) continue;
            const T f = a[i][c] / a[c][c];
            for (size_t j = c + 1; j < n; ++j) a[i][j] = a[i][j] - f * a[c][j];
        }
    }
    return det;
}

template <class T>
inline vector<vector<T>> matrix_inverse(const vector<vector<T>>& A) {   // std::domain_error if A is singular
    check_rect(A, "matrix_inverse");
    const size_t n = A.size();
    if (cols(A) != n) throw std::invalid_argument("matrix_inverse: matrix is not square");
    vector<vector<T>> M(n);                                      // [A | I] -> [I | A^{-1}]
    for (size_t i = 0; i < n; ++i) {
        M[i] = A[i];
        M[i].resize(2 * n, T(0));
        M[i][n + i] = 1;
    }
    if (row_reduce(M, n).size() < n) throw std::domain_error("matrix_inverse: matrix is singular");
    vector<vector<T>> R(n);
    for (size_t i = 0; i < n; ++i) R[i].assign(M[i].begin() + (std::ptrdiff_t)n, M[i].end());
    return R;
}

// Basis of {x : A x = 0}: the columns of an n x f matrix (f = n - rank), the special solutions (free variable k is 1,
// the other free variables 0), in the order of the free columns. An empty matrix if the null space is {0}.
template <class T>
inline vector<vector<T>> Null_Space(vector<vector<T>> A) {
    check_rect(A, "Null_Space");
    const size_t n = cols(A);
    const vector<size_t> pc = row_reduce(A, n);
    vector<size_t> fc;
    for (size_t j = 0, t = 0; j < n; ++j) {
        if (t < pc.size() && pc[t] == j) ++t;
        else fc.push_back(j);
    }
    if (fc.empty()) return {};
    vector<vector<T>> N(n, vector<T>(fc.size(), T(0)));
    for (size_t k = 0; k < fc.size(); ++k) {
        N[fc[k]][k] = 1;
        for (size_t t = 0; t < pc.size(); ++t) N[pc[t]][k] = -A[t][fc[k]];
    }
    return N;
}

// A particular solution x of A x = b (free variables 0); false if there is none.
template <class T>
inline bool Ax_b(const vector<vector<T>>& A, const vector<T>& b, vector<T>& x) {
    check_rect(A, "Ax_b");
    if (A.size() != b.size()) throw std::invalid_argument("Ax_b: size of b differs from the rows of A");
    const size_t n = cols(A);
    vector<vector<T>> M = A;                                     // [A | b]
    for (size_t i = 0; i < M.size(); ++i) M[i].push_back(b[i]);
    const vector<size_t> pc = row_reduce(M, n);
    for (size_t i = pc.size(); i < M.size(); ++i)               // a zero row of A with a nonzero right-hand side
        if (!is_zero(M[i][n])) return false;
    x.assign(n, T(0));
    for (size_t t = 0; t < pc.size(); ++t) x[pc[t]] = M[t][n];
    return true;
}

// The rows of A that the elimination keeps as pivot rows: rank(A) independent rows spanning the row space, in their
// original order (m x n -> r x n; applied to the transpose as well, an r x r submatrix of full rank).
template <class T>
inline vector<vector<T>> matrix_full_row_rank(const vector<vector<T>>& A) {
    check_rect(A, "matrix_full_row_rank");
    vector<vector<T>> M = A;
    vector<size_t> perm;
    const size_t r = row_reduce(M, cols(M), &perm).size();
    vector<size_t> keep(perm.begin(), perm.begin() + (std::ptrdiff_t)r);
    std::sort(keep.begin(), keep.end());
    vector<vector<T>> R;
    for (size_t i : keep) R.push_back(A[i]);
    return R;
}

// Change of basis from the columns of B to the columns of C: P = C^{-1} B, so that C (P x) = B x.
template <class T>
inline vector<vector<T>> change_of_basis_P(const vector<vector<T>>& B, const vector<vector<T>>& C) {
    if (B.size() != cols(B) || C.size() != B.size() || cols(C) != C.size())
        throw std::invalid_argument("change_of_basis_P: B and C must be square matrices of the same size");
    if (matrix_rank(B) < B.size()) throw std::domain_error("change_of_basis_P: the columns of B are dependent");
    return matrix_inverse(C) * B;                               // (std::domain_error from the inverse if C is singular)
}

// ---------------------------------------------------------------------------------------------------
//  Decompositions
// ---------------------------------------------------------------------------------------------------
// A = L U without row exchanges: L (m x m) unit lower triangular, U (m x n) in row echelon form. A pivot column with a
// zero pivot and a nonzero entry below it would need a row exchange: std::domain_error.
template <class T>
inline void LU_decomposition(vector<vector<T>> A, vector<vector<T>>& L, vector<vector<T>>& U) {
    check_rect(A, "LU_decomposition");
    const size_t m = A.size(), n = cols(A);
    L = I_n<T>(m);
    size_t r = 0;                                                // current pivot row
    for (size_t c = 0; c < n && r < m; ++c) {
        if (is_zero(A[r][c])) {
            for (size_t i = r + 1; i < m; ++i)
                if (!is_zero(A[i][c])) throw std::domain_error("LU_decomposition: zero pivot (a row exchange is needed)");
            continue;
        }
        for (size_t i = r + 1; i < m; ++i) {
            const T f = A[i][c] / A[r][c];
            L[i][r] = f;
            if (is_zero(f)) continue;
            for (size_t j = c; j < n; ++j) A[i][j] = A[i][j] - f * A[r][j];
            A[i][c] = 0;
        }
        ++r;
    }
    U = std::move(A);
}

// Gram-Schmidt (modified): A (m x n, independent columns) = Q R, R (n x n) upper triangular. long double: Q has
// orthonormal columns. Ratio (no square roots): Q has orthogonal columns, not normalized, and R has ones on its diagonal.
// std::domain_error if the columns of A are dependent.
template <class T>
inline void QR_decomposition(const vector<vector<T>>& A, vector<vector<T>>& Q, vector<vector<T>>& R) {
    check_rect(A, "QR_decomposition");
    const size_t n = cols(A);
    vector<vector<T>> V = matrix_transpose(A);                   // V[i] = column i, orthogonalized in place
    vector<T> dp(n);                                             // dp[i] = V[i] . V[i]
    R = vector<vector<T>>(n, vector<T>(n, T(0)));
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < i; ++j) {
            const T c = (V[j] * V[i]) / dp[j];
            R[j][i] = c;
            V[i] = V[i] - c * V[j];
        }
        dp[i] = V[i] * V[i];
        if (is_zero(dp[i])) throw std::domain_error("QR_decomposition: the columns are linearly dependent");
        R[i][i] = 1;
    }
    if constexpr (std::is_floating_point<T>::value) {           // normalize: Q = V / |V|, R = diag(|V|) R
        for (size_t i = 0; i < n; ++i) {
            const T norm = std::sqrt(dp[i]);
            for (T& x : V[i]) x = x / norm;
            for (T& x : R[i]) x = x * norm;
        }
    }
    Q = matrix_transpose(V);
}

// Eigenvalues and eigenvectors of a symmetric (non-singular) long double matrix by n steps of the QR algorithm:
// A = e_vec e_val e_vec^T with e_vec orthogonal and e_val (nearly) diagonal. std::runtime_error if it has not
// converged after n steps (try a larger n); std::invalid_argument for Ratio (it needs square roots).
template <class T>
inline void Eigen_Approx(const vector<vector<T>>& A, vector<vector<T>>& e_val, vector<vector<T>>& e_vec, int n) {
    if constexpr (!std::is_floating_point<T>::value) {
        (void)A; (void)e_val; (void)e_vec; (void)n;
        throw std::invalid_argument("Eigen_Approx: needs long double (square roots), not Ratio");
    }
    else {
        check_rect(A, "Eigen_Approx");
        if (A.size() != cols(A)) throw std::invalid_argument("Eigen_Approx: matrix is not square");
        for (size_t i = 0; i < A.size(); ++i)
            for (size_t j = 0; j < i; ++j)
                if (!approx_equal(A[i][j], A[j][i])) throw std::invalid_argument("Eigen_Approx: matrix is not symmetric");
        vector<vector<T>> Q, R;
        e_val = A;
        e_vec = I_n<T>(A.size());
        for (int i = 0; i < n; ++i) {
            QR_decomposition(e_val, Q, R);
            e_vec = e_vec * Q;
            e_val = R * Q;
        }
        QR_decomposition(e_val, Q, R);                           // Q = diag(+-1) once e_val is diagonal
        e_vec = e_vec * Q;
        const vector<vector<T>> K = e_vec * e_val * matrix_transpose(e_vec);
        for (size_t i = 0; i < A.size(); ++i)
            for (size_t j = 0; j < A.size(); ++j)
                if (!approx_equal(K[i][j], A[i][j], 1e-8L)) throw std::runtime_error("Eigen_Approx: not converged (try a larger n)");
    }
}

// =====================================================================================================
//  EXAMPLE AND SELF-CHECKS
// =====================================================================================================
static int g_checks = 0, g_fails = 0;
inline void check(bool ok, const char* what) {
    ++g_checks;
    if (!ok) { ++g_fails; printf("  FAIL: %s\n", what); }
}
template <class E, class F>
inline bool throws(F f) {
    try { f(); }
    catch (const E&) { return true; }
    catch (...) { return false; }
    return false;
}

inline ull lcg_next() {                                          // deterministic pseudo-random numbers for the checks
    static ull s = 20261212ULL;
    s = s * 6364136223846793005ULL + 1442695040888963407ULL;
    return s >> 33;
}
inline vector<vector<Ratio>> random_ratio_matrix(size_t m, size_t n, int range) {   // entries in -range..range
    vector<vector<Ratio>> A(m, vector<Ratio>(n));
    for (auto& row : A)
        for (Ratio& x : row) x = (long long)(lcg_next() % (ull)(2 * range + 1)) - range;
    return A;
}
inline bool is_upper(const vector<vector<Ratio>>& U) {
    for (size_t i = 0; i < U.size(); ++i)
        for (size_t j = 0; j < i && j < cols(U); ++j) if (!is_zero(U[i][j])) return false;
    return true;
}

inline void self_checks() {
    // Ratio arithmetic
    check(Ratio(2, 4) == Ratio(1, 2) && Ratio(0, -5) == Ratio(0) && !Ratio(0, -5).sign, "Ratio: lowest terms, zero not negative");
    check(Ratio(1, -3) == -Ratio(1, 3) && Ratio(-2, -6) == Ratio(1, 3), "Ratio: signs");
    check(Ratio(1, 2) + Ratio(1, 3) == Ratio(5, 6) && Ratio(1, 2) - Ratio(1, 3) == Ratio(1, 6), "Ratio: + -");
    check(Ratio(2, 3) * Ratio(9, 4) == Ratio(3, 2) && Ratio(2, 3) / Ratio(-4, 9) == Ratio(-3, 2), "Ratio: * /");
    check(Ratio(1, 3) * 6 == 2 && 6 * Ratio(1, 3) == 2 && Ratio(7, 2) - 3 == Ratio(1, 2), "Ratio: with integers");
    check(Ratio(-1, 2) < Ratio(-1, 3) && Ratio(1, 3) < Ratio(1, 2) && Ratio(-1, 2) <= Ratio(-1, 2) && !(Ratio(-1, 2) < Ratio(-1, 2)) &&
        Ratio(2) > Ratio(-3) && Ratio(0) >= Ratio(-1, 7), "Ratio: comparisons");
    check(Ratio(ULLONG_MAX / 3, 7) < Ratio(ULLONG_MAX / 3 + 1, 7) && Ratio(LLONG_MIN).a == 9223372036854775808ULL, "Ratio: large values");
    check(Ratio_power(Ratio(-2, 3), 5) == Ratio(-32, 243) && Ratio_power(Ratio(5), 0) == 1, "Ratio_power");
    check(throws<std::overflow_error>([] { Ratio x = Ratio(1LL << 40) * Ratio(1LL << 40); (void)x; }), "Ratio: overflow is detected");
    check(throws<std::domain_error>([] { Ratio x = Ratio(1) / Ratio(0); (void)x; }), "Ratio: division by zero");

    // Matrices with exact entries
    const vector<vector<Ratio>> A = { {2, 1, 1}, {1, 3, 2}, {1, 0, 0} };
    const vector<vector<Ratio>> Ainv = matrix_inverse(A);
    check(A * Ainv == I_n(3) && Ainv * A == I_n(3), "matrix_inverse");
    check(matrix_determinant(A) == -1, "matrix_determinant");
    check(matrix_power(A, 3) == A * A * A && matrix_power(A, 0) == I_n(3), "matrix_power");
    check(matrix_transpose(matrix_transpose(A)) == A, "matrix_transpose");
    for (int trial = 0; trial < 20; ++trial) {
        const size_t n = 1 + trial % 5;
        const vector<vector<Ratio>> B = random_ratio_matrix(n, n, 4), C = random_ratio_matrix(n, n, 4);
        check(matrix_determinant(B * C) == matrix_determinant(B) * matrix_determinant(C), "det(BC) = det(B) det(C)");
        check((matrix_determinant(B) == 0) == (matrix_rank(B) < n), "det = 0 exactly when rank < n");
        if (matrix_determinant(B) != 0) {
            check(B * matrix_inverse(B) == I_n(n), "random inverse");
            check(matrix_inverse(B) * (B * C) == C, "inverse cancels");
            if (matrix_determinant(C) != 0) {
                const vector<vector<Ratio>> P = change_of_basis_P(B, C);
                check(C * P == B, "change_of_basis_P: C P = B");
            }
            vector<vector<Ratio>> Q, R;
            QR_decomposition(B, Q, R);
            const vector<vector<Ratio>> G = matrix_transpose(Q) * Q;
            bool diag = true;
            for (size_t i = 0; i < n; ++i) for (size_t j = 0; j < n; ++j) if (i != j && !is_zero(G[i][j])) diag = false;
            check(Q * R == B && is_upper(R) && diag, "QR_decomposition (exact): B = Q R, Q^T Q diagonal");
        }
        else check(throws<std::domain_error>([&] { matrix_inverse(B); }), "inverse of a singular matrix throws");
        try {
            vector<vector<Ratio>> L, U;
            LU_decomposition(B, L, U);
            check(L * U == B && is_upper(U) && is_upper(matrix_transpose(L)), "LU_decomposition: B = L U");
        }
        catch (const std::domain_error&) {}                      // a row exchange would be needed
    }
    for (size_t r : { 1, 2, 4 }) {                               // rank-r 6 x 5 matrices
        const vector<vector<Ratio>> M = random_ratio_matrix(6, r, 3) * random_ratio_matrix(r, 5, 3);
        const size_t rk = matrix_rank(M);
        const vector<vector<Ratio>> N = Null_Space(M);
        check(rk <= r, "rank of a product");
        check(N.empty() ? rk == 5 : (cols(N) == 5 - rk && matrix_rank(N) == 5 - rk && M * N == vector<vector<Ratio>>(6, vector<Ratio>(5 - rk))),
            "Null_Space: M N = 0, dimension 5 - rank");
        const vector<vector<Ratio>> F = matrix_full_row_rank(M);
        check(F.size() == rk && matrix_rank(F) == rk && matrix_rank(matrix_full_row_rank(matrix_transpose(F))) == rk, "matrix_full_row_rank");
        const vector<Ratio> x0 = random_ratio_matrix(1, 5, 5)[0];
        const vector<Ratio> b = M * x0;
        vector<Ratio> x;
        check(Ax_b(M, b, x) && M * x == b, "Ax_b: solvable system");
        vector<Ratio> e(6, 0);
        e[0] = 1;
        vector<vector<Ratio>> Me = M;
        for (size_t i = 0; i < 6; ++i) Me[i].push_back(e[i]);
        check(Ax_b(M, e, x) == (matrix_rank(Me) == rk), "Ax_b: solvable exactly when rank [M | e] = rank M");
    }
    check(Null_Space(A).empty() && Null_Space(vector<vector<Ratio>>(2, vector<Ratio>(3))) == I_n(3), "Null_Space: trivial and full");
    {                                                            // a known null space (G. Strang's example)
        const vector<vector<Ratio>> M = { {1, 2, 2, 2}, {2, 4, 6, 8}, {3, 6, 8, 10} };
        const vector<vector<Ratio>> N = Null_Space(M);
        check(N == vector<vector<Ratio>>{ {-2, 2}, {1, 0}, {0, -2}, {0, 1} }, "Null_Space: special solutions");
    }
    // long double
    {
        const vector<vector<long double>> S = { {4, 1, 2}, {1, 3, 0}, {2, 0, 5} };
        vector<vector<long double>> D, V, Q, R;
        Eigen_Approx(S, D, V, 200);
        check(V * D * matrix_transpose(V) == S && matrix_transpose(V) * V == I_n<long double>(3), "Eigen_Approx: S = V D V^T, V orthogonal");
        check(std::fabs(D[0][1]) < 1e-9L && std::fabs(D[1][2]) < 1e-9L, "Eigen_Approx: D diagonal");
        check(std::fabs(D[0][0] + D[1][1] + D[2][2] - 12) < 1e-9L, "Eigen_Approx: trace preserved");
        QR_decomposition(S, Q, R);
        check(Q * R == S && matrix_transpose(Q) * Q == I_n<long double>(3), "QR_decomposition (long double): S = Q R, Q orthonormal");
        check(matrix_inverse(S) * S == I_n<long double>(3) && std::fabs(matrix_determinant(S) - 43) < 1e-9L, "long double inverse and determinant");
        check(A == RatioMat_to_LDMat(A) && !(A != RatioMat_to_LDMat(A)), "RatioMat_to_LDMat, exact == floating point");
        check(throws<std::invalid_argument>([&] { vector<vector<Ratio>> d, v; Eigen_Approx(A, d, v, 10); }), "Eigen_Approx rejects Ratio");
    }
}

int main() {
    // Example: the least-squares line y = x0 + x1 t through (0, 4), (1, 1), (2, 0), exactly:
    // x = (A^T A)^{-1} A^T y with A = [1 t]
    const vector<pair<Ratio, Ratio>> data = { {0, 4}, {1, 1}, {2, 0} };
    const int n = 2;
    vector<vector<Ratio>> A(data.size(), vector<Ratio>(n));
    vector<Ratio> y(data.size());
    for (size_t i = 0; i < data.size(); ++i) {
        y[i] = data[i].second;
        for (int j = 0; j < n; ++j) A[i][(size_t)j] = Ratio_power(data[i].first, (ull)j);
    }
    const vector<vector<Ratio>> AT = matrix_transpose(A);
    const vector<Ratio> x = matrix_inverse(AT * A) * AT * y;
    const vector<Ratio> fit = A * x;
    Ratio s = 0;
    printf("Least squares through (0, 4), (1, 1), (2, 0): squared residuals\n");
    for (size_t i = 0; i < fit.size(); ++i) {
        const Ratio e2 = Ratio_power(fit[i] - data[i].second, 2);
        s = s + e2;
        e2.Ratio_print(false);
    }
    printf("\ncoefficients x0, x1:\n");
    vector_print(x, false);
    printf("sum of squared residuals: %llu / %llu\n", s.a, s.b);

    printf("\n[Self-checks]\n");
    try { self_checks(); }
    catch (const std::exception& e) { ++g_fails; printf("  FAIL: exception: %s\n", e.what()); }
    printf("  %d/%d passed\n[Self-checks] %s\n", g_checks - g_fails, g_checks, g_fails ? "SOME CHECKS FAILED" : "ALL PASSED");
    return g_fails ? 1 : 0;
}
