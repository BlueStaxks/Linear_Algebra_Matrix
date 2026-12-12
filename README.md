# Linear_Algebra_Matrix

Exact linear algebra in C++: matrices over the rationals and the reals, and matrices over prime fields F_p,
including the Spectral diagonalization algorithm of the paper in [`paper/`](paper/).

## Contents

| Path | What it is |
| --- | --- |
| [`paper/spectral_diagonalization.pdf`](paper/spectral_diagonalization.pdf) | The paper *A Parallel Spectral Algorithm for Matrix Diagonalization over Prime Fields F_p* (source: [`spectral_diagonalization.tex`](paper/spectral_diagonalization.tex)) |
| [`Linear_Algebra_finite_parallel.cu`](Linear_Algebra_finite_parallel.cu) | The CUDA code behind the paper's experiments: Spectral and three baselines on the GPU, with self-tests and the timing experiment |
| [`Linear_Algebra_finite.cpp`](Linear_Algebra_finite.cpp) | The same algorithms as sequential C++17 (one CPU thread, no libraries), plus basic matrix functions over F_p |
| [`Linear_Algebra.cpp`](Linear_Algebra.cpp) | Matrices over the rationals (exact `Ratio` type) and the reals (`long double`), C++17 |

## The paper

A matrix A over F_p is diagonalizable over F_p if and only if A^p = A. The paper turns this criterion into an
algorithm, Spectral, that diagonalizes such a matrix with matrix products and eliminations on small blocks
instead of a characteristic polynomial. For a divisor D of p-1 the eigenvalues of Y = A^((p-1)/D) are D-th roots
of unity or zero; a Fourier split applies all spectral projectors of Y to a random block at once, and the
resulting blocks are refined along the remaining prime factors of p-1 or finished by a local solver. A rank
identity certifies every split (Las Vegas).

On an RTX 5080 with n = 16000, Spectral is 2.1 to 6.1 times faster than block Keller-Gehrig (BKG, the fastest of
the baselines) for the four primes p < n, equal at p = 65537, and 1.1 to 3.4 times slower for larger p. For
p <= n the BKG implementation has to fall back to Keller-Gehrig; the paper estimates that a reference tuned for
that case would reduce the factors to about 1.2 to 1.9.

The PDF is built from the single `.tex` file with three `pdflatex` runs (it needs `pgfplots`, no BibTeX).

## Linear_Algebra_finite_parallel.cu (GPU)

`matrix_diagonalize_spectral`, `matrix_diagonalize_bkg` (block Keller-Gehrig), `matrix_diagonalize_kg`
(Keller-Gehrig) and `matrix_diagonalize_baseline` (Hessenberg-Krylov), all on the same primitives: exact modular
matrix products on INT8 tensor cores, blocked row reduction, a blocked Hessenberg-Krylov pipeline and AVX-512/AVX2
CPU kernels. This is the source of the paper's measurements (the Windows copy with CRLF line endings has SHA-256
`215345FA62209B95622ADFAEEECA78D60CB20092129291B1D0E263C27AD98DB7`).

Requirements: an NVIDIA GPU, CUDA 12 or later, cuBLAS and oneTBB. The paper's build used Visual Studio 2022
(MSVC 14.52), CUDA 13.2 and oneTBB 2023.0 on Windows 11 with an RTX 5080. Other builds, for example with `nvcc`
on Linux, have not been tested.

Without arguments the program runs the self-tests and then the full experiment of `main()` (seven primes, n up
to 16000, five trials each), which takes hours. Shorter runs:

```
--selftest-only                 only the self-tests
--primes 65537,131071 --n 1000,2000 --trials 3 --methods spectral,bkg
--seed 4242                     reproducible test matrices
```

An unknown option prints the full list (also in `BL_USAGE` near the end of the file).

## Linear_Algebra_finite.cpp (sequential)

The sequential version of the CUDA code: the same four methods with the same steps and decisions, on one CPU
thread in plain C++17 (no GPU, TBB or other libraries).

```cpp
MOD = 65537;                                   // a prime below 2^31
vector<vector<long long>> A = ...;             // n x n, diagonalizable over F_p
BlFlatOut R;
matrix_diagonalize_spectral(A, R);             // or matrix_diagonalize_bkg, _kg, _baseline
// R.S: n x n eigenvector matrix (row-major, eigenvectors as columns), R.lam: eigenvalues, A S = S diag(lam)

Matrix S, D;                                   // Matrix = vector<vector<long long>>
matrix_diagonalize(A, S, D);                   // checked: S^{-1} A S = D; std::domain_error if A^p != A
```

Also over F_p: `is_diagonalizable` (A^p = A), `verify_diagonalization`, `matrix_rank`, `matrix_determinant`,
`matrix_inverse`, `Null_Space`, `Ax_b`, `is_in`, `matrix_power`, `matrix_transpose`, `I_n`, the operators
`* + -`, and `power` and `inverse` for numbers mod p.

```
g++ -O2 -std=c++17 Linear_Algebra_finite.cpp -o la_finite      (MSVC: cl /O2 /std:c++17 /EHsc Linear_Algebra_finite.cpp)
./la_finite                   self-tests for 13 primes from 2 to 2147483579, then a small timing comparison
./la_finite test              self-tests only
./la_finite 65537 500         one random diagonalizable 500 x 500 matrix: every method, timed and checked exactly
./la_finite 257 300 spectral  the same with one method (spectral, bkg, kg or hk)
```

The timings are single-thread CPU timings and do not reproduce the paper's GPU comparison: Spectral gains from
fast matrix products on tensor cores, and on one CPU core the Hessenberg-Krylov baseline is usually the fastest
of the four methods.

## Linear_Algebra.cpp (rationals and reals)

Templates for T = `Ratio` (exact) or `long double`:

- `Ratio`: a sign bit with an unsigned 64-bit numerator and denominator, always in lowest terms. `+ - * /` (also
  with integers), `< <= > >= == !=`, `normalize()`, `value()`, `Ratio_print()`, `Ratio_power()`. A result that
  does not fit in 64 bits throws `std::overflow_error` instead of being silently wrong.
- Operators `== != * + -` for matrices, matrix times vector, dot product, scalar times vector. For `long double`,
  `==` compares with a tolerance and eliminations pivot on the entry of largest magnitude.
- `I_n`, `matrix_transpose`, `matrix_power`, `matrix_rank`, `matrix_determinant`, `matrix_inverse`,
  `Null_Space` (the special solutions as columns), `Ax_b` (a particular solution), `matrix_full_row_rank`,
  `change_of_basis_P`, `LU_decomposition` (without row exchanges), `QR_decomposition` (Gram-Schmidt; for `Ratio`
  the columns of Q are orthogonal but not normalized), `Eigen_Approx` (QR algorithm for symmetric `long double`
  matrices), `RatioMat_to_LDMat`, `matrix_print`, `vector_print`.
- Errors throw exceptions with a message (`std::domain_error` for a singular matrix, `std::invalid_argument` for
  sizes that do not match).

```
g++ -O2 -std=c++17 Linear_Algebra.cpp -o la_real
./la_real                     an exact least-squares example, then self-checks of every function
```

## History

The 9-page note *O(n^3) Diagonalization over Fp via the A^p=A criterion* and its prime tables (`*.bin`) are
replaced by the paper and by the new code, which needs no tables. The key reconstruction code (fake Shamir
shares) moved to a separate repository.
