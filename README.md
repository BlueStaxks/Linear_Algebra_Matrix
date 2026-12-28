# Linear_Algebra_Matrix

Exact linear algebra in C++: matrices over the rationals and the reals, and matrices over prime fields F_p,
including the Spectral diagonalization algorithm of the paper in [`paper/`](paper/).

## Contents

| Path | What it is |
| --- | --- |
| [`paper/spectral_diagonalization.pdf`](paper/spectral_diagonalization.pdf) | The paper *A Parallel Spectral Algorithm for Matrix Diagonalization over Prime Fields F_p* |
| [`Linear_Algebra_finite_parallel.cu`](Linear_Algebra_finite_parallel.cu) | The CUDA code behind the paper's experiments: Spectral and three baselines on the GPU, with self-tests and the timing experiment |
| [`Linear_Algebra_finite.cpp`](Linear_Algebra_finite.cpp) | The same algorithms as sequential C++17 (one CPU thread, no libraries), plus basic matrix functions over F_p |
| [`Linear_Algebra.cpp`](Linear_Algebra.cpp) | Matrices over the rationals (exact `Ratio` type) and the reals (`long double`), C++17 |

## The paper

A matrix A over F_p is diagonalizable over F_p if and only if A^p = A. The paper turns this criterion into an
algorithm, Spectral, that diagonalizes such a matrix with matrix products and eliminations instead of the
characteristic polynomial of A. For a divisor D of p-1 the eigenvalues of Y = A^((p-1)/D) are D-th roots of unity
or zero; a Fourier split applies all spectral projectors of Y to a random block at once, and the resulting blocks
are refined along the remaining prime factors of p-1 or finished by a local solver (Hessenberg-Krylov or block
Keller-Gehrig). A rank identity certifies every split (Las Vegas).

On an RTX 5080 with n = 16000, Spectral is 1.2 to 2.3 times faster than block Keller-Gehrig (BKG, the fastest of
the baselines) for the four primes p < n, 1.09 times faster at p = 65537, and 1.1 to 2.3 times slower for larger p.

## Linear_Algebra_finite_parallel.cu (GPU)

`matrix_diagonalize_spectral`, `matrix_diagonalize_bkg` (block Keller-Gehrig), `matrix_diagonalize_kg`
(Keller-Gehrig) and `matrix_diagonalize_baseline` (Hessenberg-Krylov), all on the same primitives: exact modular
matrix products on INT8 tensor cores, blocked row reduction, a blocked Hessenberg-Krylov pipeline and AVX-512/AVX2
CPU kernels. This is the source of the paper's measurements (the Windows copy with CRLF line endings has SHA-256
`594E059BF1545FC35DD0A914777B1850E88E97B64445DB97F488731BF3E17E4C`).

Requirements: an NVIDIA GPU, CUDA 12 or later, cuBLAS and oneTBB. The paper's build used Visual Studio 2026
(MSVC 14.52), CUDA 13.2 and oneTBB 2023.0 on Windows 11 with an RTX 5080. Other builds, for example with `nvcc`
on Linux, have not been tested.

Without arguments the program runs the self-tests and then the experiment of `main()` (seven primes,
n up to 16000, five trials each), which takes hours. The paper's table ran each of the primes 257, 769,
7681, 12289, 65537, 131071, 524287, 565127, 653659 and 100000007 in its own process,
restricted to one hardware thread per physical core, with
`--primes p --n 500,1000,2000,4000,8000,16000 --trials 5 --methods spectral,bkg,kg,base --seed 4242 --isolate --no-selftest`,
and then once more with `--n 20000`.
Shorter runs:

```
--selftest-only                 only the self-tests
--primes 65537,131071 --n 1000,2000 --trials 3 --methods spectral,bkg
--seed 4242                     reproducible test matrices
```

An unknown option prints the full list (also in `BL_USAGE` near the end of the file).

## Linear_Algebra_finite.cpp (sequential)

The sequential version of the CUDA code: the same four methods with the same steps, on one CPU thread in plain
C++17 (no GPU, TBB or other libraries). Some choices made for the GPU or for many CPU threads differ, as listed at
the top of the file: det P is evaluated at all points of F_p only when r >= p; a direct stage's few medium-sized
blocks are finished by Hessenberg-Krylov instead of block Keller-Gehrig; a projector block is never split into
chunks or skipped for lack of device memory; matrix powers use sliding windows instead of the shortest addition
chains of the GPU; and a wider attempt of the Fourier split is not checked against the device memory. The rule that
chooses D is the same, so both programs pick the same D.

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

The timings are single-thread CPU timings and do not reproduce the paper's GPU comparison, where Spectral gains
from fast matrix products on tensor cores.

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

## Related code

The key reconstruction code (fake Shamir shares) is in a separate repository.
