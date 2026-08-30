#include <fstream>
#include <time.h>
#include <chrono>
#include <random>

#include <cuda_runtime.h>

#include <tbb/spin_mutex.h>
#include <tbb/parallel_for.h>
#include <tbb/blocked_range.h>
#include <tbb/concurrent_vector.h>

#include <set>
#include <map>
#include <math.h>
#include <atomic>
#include <vector>
#include <numeric>
#include <cstring>
#include <intrin.h>
#include <iostream>
#include <algorithm>
#include <stdexcept>
#include <exception>

using namespace std;
long long MOD = 10e9 + 7; //should be inside of INT32 range. It's GF so MOD must be a prime.
unsigned long long MOD_magic;
long long primitive;
vector<int> int_inverse;
vector<int> seeds; // primitive ^ seeds[i] = i
vector<int> cubic_z;
vector<long long> MOD_decompose;
vector<long long> MOD_divisors;
vector<vector<int>> ones_roots; // 1^(1/i) = ones_roots.front() ~ back()

inline long long get_rand(long long mod) {
    static std::atomic<int> seed_counter{ 1 };
    thread_local mt19937 rng(
        std::chrono::steady_clock::now().time_since_epoch().count() +
        (seed_counter.fetch_add(1, std::memory_order_relaxed) * 19937)
    );
    uniform_int_distribution<long long> dist(0, mod - 1);
    return dist(rng);
}

inline long long fast_mod(long long val) { // no negative allowed
    unsigned long long r = val - __umulh(val, MOD_magic) * MOD;
    return r >= MOD ? r - MOD : r;
}

std::unique_ptr<tbb::spin_mutex[]> inverse_locks(new tbb::spin_mutex[1024]);
inline long long inverse(long long a) {
    if (!a) {
        throw std::invalid_argument("Integer Inverse Error: 0 has no inverse.");
    }
    int lock_index = a % 1024;

    {
        tbb::spin_mutex::scoped_lock lock(inverse_locks[lock_index]);
        if (int_inverse[a]) {
            return int_inverse[a];
        }
    }

    long long q, r1 = MOD, r2 = a, r = 1, t1 = 0, t2 = 1, t;
    while (r) {
        q = r1 / r2;
        r = r1 % r2;
        long long qt2_mod = fast_mod(q * t2);
        t = t1 - qt2_mod;
        if (t < 0) t += MOD;
        r1 = r2;  r2 = r;   t1 = t2;  t2 = t;
    }

    {
        tbb::spin_mutex::scoped_lock lock(inverse_locks[lock_index]);
        int_inverse[a] = (int)t1;
    }

    return t1;
}
inline long long power(long long a, long long n) {
    long long y = 1;
    while (n > 0) {
        if (n & 1)
            y = fast_mod(a * y);
        a = fast_mod(a * a);
        n >>= 1;
    }
    return y;
}
inline vector<long long> decompose(long long a) {
    vector<long long> r;
    while (!(a & 1)) {
        r.push_back(2);
        a >>= 1;
    }
    for (long long i = 3; i * i <= a; i += 2) {
        while (a % i == 0) {
            r.push_back(i);
            a /= i;
        }
    }
    if (a > 1)  r.push_back(a);
    return r;
}
inline vector<long long> divisor(long long a) {
    vector<long long> r;
    for (long long i = 1; i * i <= a; ++i)
        if (a % i == 0) {
            r.push_back(i);
            if (i * i != a) r.push_back(a / i);
        }
    sort(r.begin(), r.end());
    return r;
}
void readData(const string& filename) {
    ifstream inFile(filename, ios::binary);
    if (!inFile) {
        cerr << "Error opening file for reading." << endl;
        return;
    }
    auto readVector = [&inFile](auto& vec) {
        size_t size;
        inFile.read(reinterpret_cast<char*>(&size), sizeof(size));
        // Use assign or clear to wipe previous MOD data
        vec.assign(size, 0);
        inFile.read(reinterpret_cast<char*>(vec.data()), size * sizeof(decltype(vec[0])));
        };

    inFile.read(reinterpret_cast<char*>(&primitive), sizeof(primitive));

    readVector(int_inverse);
    readVector(seeds);
    readVector(MOD_decompose);
    readVector(MOD_divisors);
    readVector(cubic_z);

    size_t outerSize;
    inFile.read(reinterpret_cast<char*>(&outerSize), sizeof(outerSize));

    // Clear out the vector of vectors before resizing
    ones_roots.clear();
    ones_roots.resize(outerSize);
    for (auto& vec : ones_roots)
        readVector(vec);

    inFile.close();
    if (!inFile.good()) {
        cerr << "Error occurred during file read." << endl;
        return;
    }
}
void writeData(const string& filename) {
    ofstream outFile(filename, ios::binary | ios::out);
    if (!outFile) {
        cerr << "Error opening file for writing." << endl;
        return;
    }
    outFile.write(reinterpret_cast<char*>(&primitive), sizeof(primitive));

    auto writeVector = [&outFile](const auto& vec) {
        size_t size = vec.size();
        outFile.write(reinterpret_cast<const char*>(&size), sizeof(size));
        outFile.write(reinterpret_cast<const char*>(vec.data()), size * sizeof(decltype(vec[0])));
        };

    // Write vectors to file
    writeVector(int_inverse);
    writeVector(seeds);
    writeVector(MOD_decompose);
    writeVector(MOD_divisors);
    writeVector(cubic_z); // Write the new cubic table

    size_t outerSize = ones_roots.size();
    outFile.write(reinterpret_cast<const char*>(&outerSize), sizeof(outerSize));
    for (const auto& vec : ones_roots)
        writeVector(vec);
    outFile.close();
    if (!outFile.good()) {
        cerr << "Error occurred during file write." << endl;
        return;
    }
}
void Initiation() {
    string name = to_string(MOD) + ".bin";
    ifstream file1(name);
    MOD_magic = (~0ULL) / MOD;

    if (!file1) {
        // 1. Prime factorization of MOD - 1
        MOD_decompose = decompose(MOD - 1);
        MOD_divisors = divisor(MOD - 1);

        vector<long long> unique_prime_factors;
        for (long long p : MOD_decompose) {
            if (unique_prime_factors.empty() || unique_prime_factors.back() != p) {
                unique_prime_factors.push_back(p);
            }
        }

        // 2. Find primitive root with algebraic fast-paths & precomputed exponents
        primitive = 0;

        // Fast-path A: Fermat primes (e.g. 3, 5, 17, 257, 65537)
        // If (MOD - 1) is a power of 2, the only prime factor is 2.
        if (unique_prime_factors.size() == 1 && unique_prime_factors[0] == 2 && MOD > 5) {
            primitive = 3;
        }
        // Fast-path B: Safe primes where MOD = 2q + 1 with q prime
        // MOD - 1 has prime factors {2, q} where 2 * q == MOD - 1.
        else if (unique_prime_factors.size() == 2 &&
            unique_prime_factors[0] == 2 &&
            (2 * unique_prime_factors[1] == MOD - 1)) {
            if (MOD % 8 == 3) {
                primitive = 2;
            }
            else if (MOD % 8 == 7) {
                primitive = MOD - 2; // -2 mod MOD
            }
        }

        // General search path (if fast-paths don't apply)
        if (primitive == 0) {
            // Precompute exponents (MOD - 1) / q to avoid 64-bit integer divisions inside the hot loop.
            // Since decompose() extracts 2 first, unique_prime_factors[0] == 2, so exponents[0] == (MOD - 1) / 2.
            // This immediately discards 50% of candidates (all quadratic residues) via Euler's criterion on the first check.
            vector<long long> exponents;
            exponents.reserve(unique_prime_factors.size());
            for (long long q : unique_prime_factors) {
                exponents.push_back((MOD - 1) / q);
            }

            for (long long i = 2; i < MOD; ++i) {
                bool is_primitive = true;
                for (long long exp : exponents) {
                    if (power(i, exp) == 1) {
                        is_primitive = false;
                        break;
                    }
                }
                if (is_primitive) {
                    primitive = i;
                    break;
                }
            }
        }

        // 3. Precompute discrete logarithms (seeds)
        seeds.assign(MOD, 0);
        for (long long i = 0, t = 1; i < MOD - 1; ++i, t = fast_mod(t * primitive)) {
            seeds[t] = (int)i; // primitive^i = t
        }

        // 4. Precompute linear modular inverses in O(MOD)
        int_inverse.assign(MOD, 0);
        int_inverse[1] = 1;
        for (long long i = 2; i < MOD; ++i) {
            long long term = (MOD - (MOD / i)) * static_cast<long long>(int_inverse[MOD % i]);
            int_inverse[i] = static_cast<int>(fast_mod(term));
        }

        // 5. Generate exact roots of unity directly via cyclic subgroups (O(sigma(MOD-1)))
        ones_roots.clear();
        ones_roots.resize(MOD);
        for (long long d : MOD_divisors) {
            if (d >= MOD) continue;
            long long generator = power(primitive, (MOD - 1) / d);
            ones_roots[d].reserve(d);
            long long cur = 1;
            for (long long k = 0; k < d; ++k) {
                ones_roots[d].push_back((int)cur);
                cur = fast_mod(cur * generator);
            }
        }

        // 6. Precompute cubic_z using O(1) inverse
        cubic_z.assign(MOD, 0);
        for (long long z = 1; z < MOD; ++z) {
            long long z_inv = int_inverse[z];
            long long z3_inv = fast_mod(fast_mod(z_inv * z_inv) * z_inv);
            long long M = MOD - z - 1;
            M = fast_mod(M * z3_inv);
            cubic_z[M] = (int)z;
        }

        writeData(name);
    }
    else {
        readData(name);
    }
    printf("Init done.\n");
}


inline void matrix_print(const vector<vector<long long>> a) {
    if (a.empty())   return;   if (a[0].empty())    return;
    for (int i = 0; i < a.size(); ++i)
    {
        for (int j = 0; j < a[0].size(); ++j)
            printf("%lld\t", a[i][j]);
        printf("\n");
    }
    printf("\n\n");
}
inline void vector_print(const vector<long long> a) {
    for (int i = 0; i < a.size(); ++i)
        printf("%lld\t", a[i]);
    printf("\n\n\n");
}

#define TILE_SIZE 16
#define GPU_MAX_RETRIES 3
__global__ void matrixMulModTiledKernel(const unsigned int* __restrict__ A,
    const unsigned int* __restrict__ B,
    unsigned int* __restrict__ C,
    int rowsA, int colsA, int colsB,
    unsigned long long mod,
    unsigned long long mod_magic) {

    // +1 padding: skews 4-byte columns across banks, kills conflicts on tile_B column reads
    __shared__ unsigned int tile_A[TILE_SIZE][TILE_SIZE + 1];
    __shared__ unsigned int tile_B[TILE_SIZE][TILE_SIZE + 1];

    int row = blockIdx.y * TILE_SIZE + threadIdx.y;
    int col = blockIdx.x * TILE_SIZE + threadIdx.x;

    unsigned long long sum = 0;

    int numTiles = (colsA + TILE_SIZE - 1) / TILE_SIZE;
    for (int t = 0; t < numTiles; ++t) {

        int aCol = t * TILE_SIZE + threadIdx.x;
        int bRow = t * TILE_SIZE + threadIdx.y;

        tile_A[threadIdx.y][threadIdx.x] =
            (row < rowsA && aCol < colsA) ? A[row * colsA + aCol] : 0u;
        tile_B[threadIdx.y][threadIdx.x] =
            (bRow < colsA && col < colsB) ? B[bRow * colsB + col] : 0u;

        __syncthreads();

#pragma unroll
        for (int k = 0; k < TILE_SIZE; ++k) {
            // 32x32 -> 64 multiply: no 64-bit integer emulation
            sum += (unsigned long long)tile_A[threadIdx.y][k] * tile_B[k][threadIdx.x];

            // sum < 2^61 before add, product < 2^62 -> sum < 2^63: no wraparound
            if (sum >> 61) {
                unsigned long long q = __umul64hi(sum, mod_magic);
                unsigned long long r = sum - q * mod;
                if (r >= mod) r -= mod;
                sum = r;
            }
        }

        __syncthreads();
    }

    if (row < rowsA && col < colsB) {
        unsigned long long q = __umul64hi(sum, mod_magic);
        unsigned long long r = sum - q * mod;
        if (r >= mod) r -= mod;
        C[row * colsB + col] = (unsigned int)r;
    }
}
inline vector<vector<long long>> operator*(const vector<vector<long long>>& a,
    const vector<vector<long long>>& b) {
    if (a.empty() || b.empty() || a[0].empty() || b[0].empty()) return {};
    int rowsA = (int)a.size(), colsA = (int)a[0].size(), colsB = (int)b[0].size();

    if ((size_t)colsA != b.size()) {
        throw std::invalid_argument("Matrix Multiplication Error: Matrix size does not match");
    }

    bool use_gpu = !(rowsA <= 20 && colsA <= 20 && colsB <= 20);

    // ---------------- GPU path ----------------
    if (use_gpu) {
        thread_local cudaStream_t stream = nullptr;
        if (!stream && cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking) != cudaSuccess) {
            stream = nullptr;
            use_gpu = false; // no GPU available -> CPU
        }

        // Thread-local pinned staging buffers (geometric growth, raw pointers)
        thread_local unsigned int* h_A = nullptr; thread_local size_t capA = 0;
        thread_local unsigned int* h_B = nullptr; thread_local size_t capB = 0;
        thread_local unsigned int* h_C = nullptr; thread_local size_t capC = 0;

        size_t elemsA = (size_t)rowsA * colsA;
        size_t elemsB = (size_t)colsA * colsB;
        size_t elemsC = (size_t)rowsA * colsB;

        if (use_gpu) {
            if (elemsA > capA) {
                if (h_A) cudaFreeHost(h_A);
                capA = capA ? capA : 4096; while (capA < elemsA) capA <<= 1;
                if (cudaMallocHost(&h_A, capA * sizeof(unsigned int)) != cudaSuccess) { h_A = nullptr; capA = 0; use_gpu = false; }
            }
        }
        if (use_gpu) {
            if (elemsB > capB) {
                if (h_B) cudaFreeHost(h_B);
                capB = capB ? capB : 4096; while (capB < elemsB) capB <<= 1;
                if (cudaMallocHost(&h_B, capB * sizeof(unsigned int)) != cudaSuccess) { h_B = nullptr; capB = 0; use_gpu = false; }
            }
        }
        if (use_gpu) {
            if (elemsC > capC) {
                if (h_C) cudaFreeHost(h_C);
                capC = capC ? capC : 4096; while (capC < elemsC) capC <<= 1;
                if (cudaMallocHost(&h_C, capC * sizeof(unsigned int)) != cudaSuccess) { h_C = nullptr; capC = 0; use_gpu = false; }
            }
        }

        if (use_gpu) {
            // Flatten + narrow to 32-bit (lossless: all values < MOD < 2^31)
            for (int i = 0; i < rowsA; ++i) {
                const long long* src = a[i].data();
                unsigned int* dst = h_A + (size_t)i * colsA;
                for (int j = 0; j < colsA; ++j) dst[j] = (unsigned int)src[j];
            }
            for (int i = 0; i < colsA; ++i) {
                const long long* src = b[i].data();
                unsigned int* dst = h_B + (size_t)i * colsB;
                for (int j = 0; j < colsB; ++j) dst[j] = (unsigned int)src[j];
            }

            size_t bytesA = elemsA * sizeof(unsigned int);
            size_t bytesB = elemsB * sizeof(unsigned int);
            size_t bytesC = elemsC * sizeof(unsigned int);

            dim3 threads(TILE_SIZE, TILE_SIZE);
            dim3 blocks((colsB + TILE_SIZE - 1) / TILE_SIZE,
                (rowsA + TILE_SIZE - 1) / TILE_SIZE);

            // Retry loop: launch/exec failures are noted and re-executed
            cudaError_t err = cudaErrorUnknown;
            for (int attempt = 1; attempt <= GPU_MAX_RETRIES && stream; ++attempt) {
                unsigned int* d_A = nullptr, * d_B = nullptr, * d_C = nullptr;
                err = cudaSuccess;

                if (err == cudaSuccess) err = cudaMallocAsync(&d_A, bytesA, stream);
                if (err == cudaSuccess) err = cudaMallocAsync(&d_B, bytesB, stream);
                if (err == cudaSuccess) err = cudaMallocAsync(&d_C, bytesC, stream);
                if (err == cudaSuccess) err = cudaMemcpyAsync(d_A, h_A, bytesA, cudaMemcpyHostToDevice, stream);
                if (err == cudaSuccess) err = cudaMemcpyAsync(d_B, h_B, bytesB, cudaMemcpyHostToDevice, stream);
                if (err == cudaSuccess) {
                    matrixMulModTiledKernel << <blocks, threads, 0, stream >> > (
                        d_A, d_B, d_C, rowsA, colsA, colsB,
                        (unsigned long long)MOD, MOD_magic);
                    err = cudaGetLastError(); // launch failure
                }
                if (err == cudaSuccess) err = cudaMemcpyAsync(h_C, d_C, bytesC, cudaMemcpyDeviceToHost, stream);

                if (d_A) cudaFreeAsync(d_A, stream);
                if (d_B) cudaFreeAsync(d_B, stream);
                if (d_C) cudaFreeAsync(d_C, stream);

                // Sync surfaces async execution errors (illegal address, kernel fault, ...)
                cudaError_t syncErr = cudaStreamSynchronize(stream);
                if (err == cudaSuccess) err = syncErr;

                if (err == cudaSuccess) break;

                fprintf(stderr, "[GPU] matmul attempt %d/%d failed: %s. %s\n",
                    attempt, GPU_MAX_RETRIES, cudaGetErrorString(err),
                    attempt < GPU_MAX_RETRIES ? "Retrying..." : "Falling back to CPU.");

                // Sticky errors poison pending work on the old stream: recreate it
                cudaStreamDestroy(stream);
                stream = nullptr;
                cudaGetLastError(); // clear sticky state
                if (attempt < GPU_MAX_RETRIES &&
                    cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking) != cudaSuccess) {
                    stream = nullptr; // context unusable -> CPU
                }
            }

            if (err == cudaSuccess) {
                // Widen back to long long
                vector<vector<long long>> R(rowsA, vector<long long>(colsB));
                for (int i = 0; i < rowsA; ++i) {
                    const unsigned int* src = h_C + (size_t)i * colsB;
                    long long* dst = R[i].data();
                    for (int j = 0; j < colsB; ++j) dst[j] = (long long)src[j];
                }
                return R;
            }
            // fall through to CPU on total GPU failure
        }
    }

    // ---------------- CPU path (small matrices + guaranteed-correct fallback) ----------------
    vector<vector<long long>> R(rowsA, vector<long long>(colsB, 0));
    for (int i = 0; i < rowsA; ++i) {
        for (int k = 0; k < colsA; ++k) {
            long long a_ik = a[i][k];
            if (a_ik == 0) continue;
            for (int j = 0; j < colsB; ++j) {
                R[i][j] = fast_mod(R[i][j] + a_ik * b[k][j]);
            }
        }
    }
    return R;
}

#define TILE_SIZE2 256
__global__ void matrixVectorMulModKernel(const unsigned int* __restrict__ A,
    const unsigned int* __restrict__ B,
    unsigned int* __restrict__ C,
    int rowsA, int colsA,
    unsigned long long mod,
    unsigned long long mod_magic) {

    int row = blockIdx.x * blockDim.x + threadIdx.x;
    unsigned long long sum = 0;

    __shared__ unsigned int shared_B[TILE_SIZE2];

    int numTiles = (colsA + TILE_SIZE2 - 1) / TILE_SIZE2;
    for (int t = 0; t < numTiles; ++t) {

        // Cooperative load of B chunk (uniform loop bound: all threads reach syncs)
        int b_idx = t * TILE_SIZE2 + threadIdx.x;
        if (b_idx < colsA) {
            shared_B[threadIdx.x] = B[b_idx];
        }

        __syncthreads();

        if (row < rowsA) {
            int limit = (t + 1) * TILE_SIZE2 > colsA ? colsA - t * TILE_SIZE2 : TILE_SIZE2;
            const unsigned int* aRow = A + (size_t)row * colsA + t * TILE_SIZE2;

#pragma unroll
            for (int j = 0; j < limit; ++j) {
                // 32x32 -> 64 multiply, 64-bit accumulate
                sum += (unsigned long long)aRow[j] * shared_B[j];

                // sum < 2^61 before add, product < 2^62 -> sum < 2^63: no wraparound
                if (sum >> 61) {
                    unsigned long long q = __umul64hi(sum, mod_magic);
                    unsigned long long r = sum - q * mod;
                    if (r >= mod) r -= mod;
                    sum = r;
                }
            }
        }

        __syncthreads();
    }

    if (row < rowsA) {
        unsigned long long q = __umul64hi(sum, mod_magic);
        unsigned long long r = sum - q * mod;
        if (r >= mod) r -= mod;
        C[row] = (unsigned int)r;
    }
}
inline vector<long long> operator*(const vector<vector<long long>>& a,
    const vector<long long>& b) {
    if (a.empty() || a[0].empty() || b.empty()) return {};
    if (a[0].size() != b.size()) {
        throw std::invalid_argument("Matrix Vector Multiplication Error: Matrix and Vector's size do not match");
    }

    int rowsA = (int)a.size(), colsA = (int)a[0].size();

    bool use_gpu = !(rowsA <= 100 && colsA <= 100);

    // ---------------- GPU path ----------------
    if (use_gpu) {
        thread_local cudaStream_t stream = nullptr;
        if (!stream && cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking) != cudaSuccess) {
            stream = nullptr;
            use_gpu = false;
        }

        // Thread-local pinned staging buffers (geometric growth, raw pointers)
        thread_local unsigned int* h_A = nullptr; thread_local size_t capA = 0;
        thread_local unsigned int* h_B = nullptr; thread_local size_t capB = 0;
        thread_local unsigned int* h_C = nullptr; thread_local size_t capC = 0;

        size_t elemsA = (size_t)rowsA * colsA;
        size_t elemsB = (size_t)colsA;
        size_t elemsC = (size_t)rowsA;

        if (use_gpu && elemsA > capA) {
            if (h_A) cudaFreeHost(h_A);
            capA = capA ? capA : 4096; while (capA < elemsA) capA <<= 1;
            if (cudaMallocHost(&h_A, capA * sizeof(unsigned int)) != cudaSuccess) { h_A = nullptr; capA = 0; use_gpu = false; }
        }
        if (use_gpu && elemsB > capB) {
            if (h_B) cudaFreeHost(h_B);
            capB = capB ? capB : 4096; while (capB < elemsB) capB <<= 1;
            if (cudaMallocHost(&h_B, capB * sizeof(unsigned int)) != cudaSuccess) { h_B = nullptr; capB = 0; use_gpu = false; }
        }
        if (use_gpu && elemsC > capC) {
            if (h_C) cudaFreeHost(h_C);
            capC = capC ? capC : 4096; while (capC < elemsC) capC <<= 1;
            if (cudaMallocHost(&h_C, capC * sizeof(unsigned int)) != cudaSuccess) { h_C = nullptr; capC = 0; use_gpu = false; }
        }

        if (use_gpu) {
            // Flatten + narrow to 32-bit (lossless: all values < MOD < 2^31)
            for (int i = 0; i < rowsA; ++i) {
                const long long* src = a[i].data();
                unsigned int* dst = h_A + (size_t)i * colsA;
                for (int j = 0; j < colsA; ++j) dst[j] = (unsigned int)src[j];
            }
            for (int j = 0; j < colsA; ++j) h_B[j] = (unsigned int)b[j];

            size_t bytesA = elemsA * sizeof(unsigned int);
            size_t bytesB = elemsB * sizeof(unsigned int);
            size_t bytesC = elemsC * sizeof(unsigned int);

            int threads = TILE_SIZE2;
            int blocks = (rowsA + threads - 1) / threads;

            // Retry loop: launch/exec failures are noted and re-executed
            cudaError_t err = cudaErrorUnknown;
            for (int attempt = 1; attempt <= GPU_MAX_RETRIES && stream; ++attempt) {
                unsigned int* d_A = nullptr, * d_B = nullptr, * d_C = nullptr;
                err = cudaSuccess;

                if (err == cudaSuccess) err = cudaMallocAsync(&d_A, bytesA, stream);
                if (err == cudaSuccess) err = cudaMallocAsync(&d_B, bytesB, stream);
                if (err == cudaSuccess) err = cudaMallocAsync(&d_C, bytesC, stream);
                if (err == cudaSuccess) err = cudaMemcpyAsync(d_A, h_A, bytesA, cudaMemcpyHostToDevice, stream);
                if (err == cudaSuccess) err = cudaMemcpyAsync(d_B, h_B, bytesB, cudaMemcpyHostToDevice, stream);
                if (err == cudaSuccess) {
                    matrixVectorMulModKernel << <blocks, threads, 0, stream >> > (
                        d_A, d_B, d_C, rowsA, colsA,
                        (unsigned long long)MOD, MOD_magic);
                    err = cudaGetLastError(); // launch failure
                }
                if (err == cudaSuccess) err = cudaMemcpyAsync(h_C, d_C, bytesC, cudaMemcpyDeviceToHost, stream);

                if (d_A) cudaFreeAsync(d_A, stream);
                if (d_B) cudaFreeAsync(d_B, stream);
                if (d_C) cudaFreeAsync(d_C, stream);

                cudaError_t syncErr = cudaStreamSynchronize(stream);
                if (err == cudaSuccess) err = syncErr;

                if (err == cudaSuccess) break;

                fprintf(stderr, "[GPU] matvec attempt %d/%d failed: %s. %s\n",
                    attempt, GPU_MAX_RETRIES, cudaGetErrorString(err),
                    attempt < GPU_MAX_RETRIES ? "Retrying..." : "Falling back to CPU.");

                cudaStreamDestroy(stream);
                stream = nullptr;
                cudaGetLastError(); // clear sticky state
                if (attempt < GPU_MAX_RETRIES &&
                    cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking) != cudaSuccess) {
                    stream = nullptr; // context unusable -> CPU
                }
            }

            if (err == cudaSuccess) {
                vector<long long> R(rowsA);
                for (int i = 0; i < rowsA; ++i) R[i] = (long long)h_C[i];
                return R;
            }
            // fall through to CPU on total GPU failure
        }
    }

    // ---------------- CPU path (small workloads + guaranteed-correct fallback) ----------------
    vector<long long> R(rowsA, 0);
    for (int i = 0; i < rowsA; ++i) {
        unsigned long long sum = 0;
        const long long* ai = a[i].data();
        for (int j = 0; j < colsA; ++j) {
            if (ai[j] == 0 || b[j] == 0) continue;
            sum += (unsigned long long)ai[j] * (unsigned long long)b[j];
            if (sum >> 61) sum = fast_mod(sum);
        }
        R[i] = fast_mod(sum);
    }
    return R;
}
inline long long operator * (const vector<long long>& a, const vector<long long>& b) {
    if (a.size() != b.size()) {
        throw std::invalid_argument("Vector Dot Product Error: Vector size does not match");
    }
    unsigned long long sum = 0;
    for (size_t i = 0; i < a.size(); ++i) {
        sum += (unsigned long long)a[i] * b[i];
        if (sum >> 61)  sum = fast_mod(sum);
    }
    return fast_mod(sum);
}
inline vector<long long> operator * (const long long a, const vector<long long>& b) {
    if (a == 0) return vector<long long>(b.size(), 0);
    if (a == 1) return b;
    vector<long long> R(b.size());
    for (auto i = 0; i < b.size(); ++i)
        R[i] = fast_mod(a * b[i]);
    return R;
}
inline vector<vector<long long>> operator * (const long long a, const vector<vector<long long>>& b) {
    int rows = b.size();
    int cols = b[0].size();
    if (a == 0) return vector<vector<long long>>(rows, vector<long long>(cols, 0));
    if (a == 1) return b;
    vector<vector<long long>> R(rows, vector<long long>(cols));
    for (int i = 0; i < rows; ++i)
        for (int j = 0; j < cols; ++j)
            R[i][j] = fast_mod(a * b[i][j]);
    return R;
}
inline vector<vector<long long>> operator + (const vector<vector<long long>>& a, const vector<vector<long long>>& b) {
    if (a.empty() || b.empty() || a[0].empty() || b[0].empty()) return {};
    if (a[0].size() != b[0].size() || a.size() != b.size()) {
        throw std::invalid_argument("Matrix Addition Error: Matrix size does not match");
    }
    int rows = a.size();
    int cols = a[0].size();
    vector<vector<long long>> R(rows, vector<long long>(cols));
    for (int i = 0; i < rows; ++i) {
        for (int j = 0; j < cols; ++j) {
            long long val = a[i][j] + b[i][j];
            if (val >= MOD) val -= MOD;
            R[i][j] = val;
        }
    }
    return R;
}
inline vector<vector<long long>> operator - (const vector<vector<long long>>& a, const vector<vector<long long>>& b) {
    if (a.empty() || b.empty() || a[0].empty() || b[0].empty()) return {};
    if (a[0].size() != b[0].size() || a.size() != b.size()) {
        throw std::invalid_argument("Matrix Subtraction Error: Matrix size does not match");
    }
    int rows = a.size();
    int cols = a[0].size();
    vector<vector<long long>> R(rows, vector<long long>(cols));
    for (int i = 0; i < rows; ++i) {
        for (int j = 0; j < cols; ++j) {
            long long val = a[i][j] - b[i][j];
            if (val < 0) val += MOD;
            R[i][j] = val;
        }
    }
    return R;
}
inline vector<vector<long long>> operator | (const vector<vector<long long>>& a, const vector<vector<long long>>& b) {
    if (a.empty() || a[0].empty()) return b;
    if (b.empty() || b[0].empty()) return a;

    int rowsA = a.size();
    int colsA = a[0].size();
    int rowsB = b.size();
    int colsB = b[0].size();

    vector<vector<long long>> R(rowsA + rowsB, vector<long long>(colsA + colsB, 0));
    for (int i = 0; i < rowsA; ++i)
        copy(a[i].begin(), a[i].end(), R[i].begin());
    for (int i = 0; i < rowsB; ++i)
        copy(b[i].begin(), b[i].end(), R[rowsA + i].begin() + colsA);
    return R;
}
inline vector<long long> operator + (const vector<long long>& a, const vector<long long>& b) {
    if (a.size() != b.size()) {
        throw std::invalid_argument("Vector Addition Error: Vector size does not match");
    }
    vector<long long> R(a.size());
    for (size_t i = 0; i < a.size(); ++i) {
        long long val = a[i] + b[i];
        if (val >= MOD) val -= MOD;
        R[i] = val;
    }
    return R;
}
inline vector<long long> operator - (const vector<long long>& a, const vector<long long>& b) {
    if (a.size() != b.size()) {
        throw std::invalid_argument("Vector Subtraction Error: Vector size does not match");
    }
    vector<long long> R(a.size());
    for (size_t i = 0; i < a.size(); ++i) {
        long long val = a[i] - b[i];
        if (val < 0) val += MOD;
        R[i] = val;
    }
    return R;
}
inline vector<long long> Extended_Euclid(long long a, long long b) {
    long long q, r1 = a, r2 = b, r = 1, s1 = 1, s2 = 0, s, t1 = 0, t2 = 1, t;
    while (r) {
        q = r1 / r2;    r = r1 % r2;
        s = (s1 - q * s2);
        t = (t1 - q * t2);
        r1 = r2;  r2 = r;   s1 = s2;  s2 = s;   t1 = t2;  t2 = t;
    }
    return { r1,s1,t1 };
}
__global__ void initIdentityKernel(unsigned int* I, int n) {
    int r = blockIdx.y * blockDim.y + threadIdx.y;
    int c = blockIdx.x * blockDim.x + threadIdx.x;
    if (r < n && c < n) I[r * n + c] = (r == c) ? 1 : 0;
}
inline vector<vector<long long>> I_n(int n) {
    vector<vector<long long>> I(n, vector<long long>(n, 0));
    for (size_t i = 0; i < n; ++i)  I[i][i] = 1;
    return I;
}
inline vector<vector<long long>> I_n(int n, long long a) {
    vector<vector<long long>> I(n, vector<long long>(n, 0));
    for (size_t i = 0; i < n; ++i)  I[i][i] = a;
    return I;
}
inline vector<vector<long long>> matrix_transpose(const vector<vector<long long>>& a) {
    if (a.empty() || a[0].empty()) return {};
    vector<vector<long long>> R(a.front().size(), vector<long long>(a.size()));
    size_t i, j;
    for (i = 0; i < a.size(); ++i)
        for (j = 0; j < a.front().size(); ++j)
            R[j][i] = a[i][j];
    return R;
}
inline vector<vector<long long>> matrix_transpose_tiled(const vector<vector<long long>>& a) {
    if (a.empty() || a[0].empty()) return {};
    size_t rows = a.size();
    size_t cols = a[0].size();
    vector<vector<long long>> R(cols, vector<long long>(rows));
    const size_t BLOCK_SIZE = 32;
    for (size_t i = 0; i < rows; i += BLOCK_SIZE) {
        for (size_t j = 0; j < cols; j += BLOCK_SIZE) {
            size_t max_i = min(i + BLOCK_SIZE, rows);
            size_t max_j = min(j + BLOCK_SIZE, cols);

            for (size_t ii = i; ii < max_i; ++ii)
                for (size_t jj = j; jj < max_j; ++jj)
                    R[jj][ii] = a[ii][jj];
        }
    }
    return R;
}
inline vector<vector<long long>> matrix_power_gpu(const vector<vector<long long>>& a, unsigned long long p) {
    if (a.empty() || a[0].empty()) return {};
    int N = (int)a.size();

    // ---------------- CPU fallback for small matrices ----------------
    if (N <= 20) {
        vector<vector<long long>> res = I_n(N); // Assumes I_n returns long long identity
        vector<vector<long long>> base = a;
        while (p) {
            if (p & 1) res = res * base;
            p >>= 1;
            if (!p) break;
            base = base * base;
        }
        return res;
    }

    // ---------------- Stream & Environment Setup ----------------
    thread_local cudaStream_t stream = nullptr;
    bool use_gpu = true;
    if (!stream && cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking) != cudaSuccess) {
        stream = nullptr;
        use_gpu = false;
    }

    size_t elems = (size_t)N * N;
    size_t bytes = elems * sizeof(unsigned int);

    // Thread-local pinned memory buffers for fast PCIe transfers
    thread_local unsigned int* h_A = nullptr; thread_local size_t capA = 0;
    thread_local unsigned int* h_res = nullptr; thread_local size_t capRes = 0;

    if (use_gpu) {
        if (elems > capA) {
            if (h_A) cudaFreeHost(h_A);
            capA = capA ? capA : 4096; while (capA < elems) capA <<= 1;
            if (cudaMallocHost(&h_A, capA * sizeof(unsigned int)) != cudaSuccess) { h_A = nullptr; capA = 0; use_gpu = false; }
        }
        if (elems > capRes) {
            if (h_res) cudaFreeHost(h_res);
            capRes = capRes ? capRes : 4096; while (capRes < elems) capRes <<= 1;
            if (cudaMallocHost(&h_res, capRes * sizeof(unsigned int)) != cudaSuccess) { h_res = nullptr; capRes = 0; use_gpu = false; }
        }
    }

    // ---------------- GPU Execution Path ----------------
    if (use_gpu) {
        // Flatten and narrow to 32-bit unsigned int
        for (int i = 0; i < N; ++i) {
            const long long* src = a[i].data();
            unsigned int* dst = h_A + (size_t)i * N;
            for (int j = 0; j < N; ++j) dst[j] = (unsigned int)src[j];
        }

        dim3 threads(TILE_SIZE, TILE_SIZE);
        dim3 blocks((N + TILE_SIZE - 1) / TILE_SIZE, (N + TILE_SIZE - 1) / TILE_SIZE);

        cudaError_t err = cudaErrorUnknown;

        // Fault-tolerant retry loop wrapping the entire exponentiation
        for (int attempt = 1; attempt <= GPU_MAX_RETRIES && stream; ++attempt) {
            unsigned int* d_A = nullptr, * d_res = nullptr, * d_temp = nullptr;
            err = cudaSuccess;

            if (err == cudaSuccess) err = cudaMallocAsync(&d_A, bytes, stream);
            if (err == cudaSuccess) err = cudaMallocAsync(&d_res, bytes, stream);
            if (err == cudaSuccess) err = cudaMallocAsync(&d_temp, bytes, stream);
            if (err == cudaSuccess) err = cudaMemcpyAsync(d_A, h_A, bytes, cudaMemcpyHostToDevice, stream);
            if (err == cudaSuccess) {
                initIdentityKernel << <blocks, threads, 0, stream >> > (d_res, N);
                err = cudaGetLastError();
            }

            unsigned long long current_p = p;

            // Exponentiation Kernel Loop (Zero host-device synchronizations here)
            while (current_p) {
                if (current_p & 1) {
                    matrixMulModTiledKernel << <blocks, threads, 0, stream >> > (
                        d_res, d_A, d_temp, N, N, N, (unsigned long long)MOD, MOD_magic);
                    std::swap(d_res, d_temp);
                }
                current_p >>= 1;
                if (!current_p) break;

                matrixMulModTiledKernel << <blocks, threads, 0, stream >> > (
                    d_A, d_A, d_temp, N, N, N, (unsigned long long)MOD, MOD_magic);
                std::swap(d_A, d_temp);
            }

            // Check for launch errors once after queueing all kernels
            if (err == cudaSuccess) err = cudaGetLastError();
            if (err == cudaSuccess) err = cudaMemcpyAsync(h_res, d_res, bytes, cudaMemcpyDeviceToHost, stream);

            // Clean up exact allocations (swap permutation makes this 100% safe)
            if (d_A) cudaFreeAsync(d_A, stream);
            if (d_res) cudaFreeAsync(d_res, stream);
            if (d_temp) cudaFreeAsync(d_temp, stream);

            cudaError_t syncErr = cudaStreamSynchronize(stream);
            if (err == cudaSuccess) err = syncErr;

            if (err == cudaSuccess) break;

            fprintf(stderr, "[GPU] matrix_power attempt %d/%d failed: %s. %s\n",
                attempt, GPU_MAX_RETRIES, cudaGetErrorString(err),
                attempt < GPU_MAX_RETRIES ? "Retrying..." : "Falling back to CPU.");

            cudaStreamDestroy(stream);
            stream = nullptr;
            cudaGetLastError(); // Clear sticky state
            if (attempt < GPU_MAX_RETRIES && cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking) != cudaSuccess) {
                stream = nullptr;
            }
        }

        // ---------------- Reconstruct & Widen Result ----------------
        if (err == cudaSuccess) {
            vector<vector<long long>> R(N, vector<long long>(N));
            for (int i = 0; i < N; ++i) {
                const unsigned int* src = h_res + (size_t)i * N;
                long long* dst = R[i].data();
                for (int j = 0; j < N; ++j) dst[j] = (long long)src[j];
            }
            return R;
        }
        // Fall through to CPU on total failure
    }

    // ---------------- Final CPU Fallback (Total GPU Failure) ----------------
    vector<vector<long long>> res = I_n(N);
    vector<vector<long long>> base = a;
    while (p) {
        if (p & 1) res = res * base; // Uses robust operator* implementation
        p >>= 1;
        if (!p) break;
        base = base * base;
    }
    return res;
}
inline vector<vector<long long>> matrix_power(vector<vector<long long>> a, unsigned long long n) {
    vector<vector<long long>> res = I_n(a.size());
    while (n) {
        if (n & 1)  res = res * a;
        n >>= 1;
        if (!n) break;
        a = a * a;
    }
    return res;
}
inline void matrix_chop(vector<vector<vector<long long>>>& M, const vector<vector<long long>>& F, const vector<int>& list) {
    M.reserve(M.size() + list.size());
    size_t p = 0;

    for (size_t i = 0; i < list.size(); ++i) {
        size_t block_size = list[i];
        if (p + block_size > F.size() || p + block_size > F[0].size()) {
            throw std::invalid_argument("Matrix Chop Error: Block bounds exceed matrix dimensions");
        }

        vector<vector<long long>> block;
        block.reserve(block_size); // Pre-allocate the outer vector to avoid reallocations

        for (size_t j = 0; j < block_size; ++j) {
            // Emplace back directly constructs the row vector using iterators.
            // This allocates and copies the data in one step, skipping the zero-initialization!
            block.emplace_back(
                F[j + p].begin() + p,
                F[j + p].begin() + p + block_size
            );
        }

        M.push_back(move(block));
        p += block_size;
    }
}
inline vector<vector<long long>> matrix_partial_multiply(const vector<vector<long long>>& A, const vector<vector<long long>>& B, const vector<int>& list) {
    size_t n = A.size();
    vector<vector<long long>> R(n, vector<long long>(n, 0));
    size_t p = 0;

    for (size_t i = 0; i < list.size(); ++i) {
        size_t block_size = list[i];
        if (p + block_size > n || p + block_size > B[0].size()) {
            throw std::invalid_argument("Matrix Partial Multiply Error: Block bounds exceed matrix dimensions");
        }

        vector<vector<long long>> B_block_T(block_size, vector<long long>(block_size));
        for (size_t r = 0; r < block_size; ++r) {
            for (size_t c = 0; c < block_size; ++c) {
                B_block_T[c][r] = B[p + r][p + c];
            }
        }

        for (size_t j = 0; j < n; ++j) {
            for (size_t l = 0; l < block_size; ++l) {
                unsigned long long sum = 0;
                for (size_t k = 0; k < block_size; ++k) {
                    sum += (unsigned long long)A[j][p + k] * B_block_T[l][k];
                    if (sum >> 61)  sum = fast_mod(sum);
                }
                R[j][p + l] = fast_mod(R[j][p + l] + sum);
            }
        }
        p += block_size;
    }
    return R;
}





// Device-side modular inverse
__device__ long long inverse_gpu(long long a, long long m) {
    long long m0 = m, t, q;
    long long x0 = 0, x1 = 1;
    if (m == 1) return 0;
    while (a > 1) {
        q = a / m; t = m; m = a % m; a = t;
        t = x0; x0 = x1 - q * x0; x1 = t;
    }
    return x1 < 0 ? x1 + m0 : x1;
}

// ------------------------------------------------------------------
// 1. Pivot Search 
// ------------------------------------------------------------------
__global__ void findPivotKernel(const unsigned int* A, int m, int cols_A, int static_row, const int* d_dynamic_row, int col, int* out_pivot_row, unsigned int* out_pivot_val, const int* d_info) {
    bool skip = (d_info != nullptr && *d_info != 0);

    __shared__ int min_row;
    if (threadIdx.x == 0) min_row = m;
    __syncthreads();

    if (!skip) {
        int current_row = (d_dynamic_row != nullptr) ? *d_dynamic_row : static_row;
        if (current_row < m) {
            for (int r = current_row + threadIdx.x; r < m; r += blockDim.x) {
                if (A[r * cols_A + col] != 0) {
                    atomicMin(&min_row, r);
                }
            }
        }
    }
    __syncthreads();

    if (!skip && threadIdx.x == 0) {
        *out_pivot_row = min_row;
        if (out_pivot_val != nullptr) {
            if (min_row < m) *out_pivot_val = A[min_row * cols_A + col];
            else *out_pivot_val = 0;
        }
    }
}

// ------------------------------------------------------------------
// 2. Row Swap 
// ------------------------------------------------------------------
template <bool HAS_AUG>
__global__ void swapRowsKernel(unsigned int* A, unsigned int* B, int m, int cols_A, int cols_B, int static_row, const int* d_dynamic_row, const int* d_pivot_row, const int* d_info) {
    if (d_info != nullptr && *d_info != 0) return; 

    int pivot_row = *d_pivot_row;
    if (pivot_row == m) return; 

    int current_row = (d_dynamic_row != nullptr) ? *d_dynamic_row : static_row;
    if (current_row == pivot_row) return; 

    int c = blockIdx.x * blockDim.x + threadIdx.x;
    if (c < cols_A) {
        unsigned int t = A[current_row * cols_A + c];
        A[current_row * cols_A + c] = A[pivot_row * cols_A + c];
        A[pivot_row * cols_A + c] = t;
    }
    if (HAS_AUG && c < cols_B) {
        unsigned int t = B[current_row * cols_B + c];
        B[current_row * cols_B + c] = B[pivot_row * cols_B + c];
        B[pivot_row * cols_B + c] = t;
    }
}

// ------------------------------------------------------------------
// 3. Normalize Pivot Row 
// ------------------------------------------------------------------
template <bool HAS_AUG>
__global__ void normalizePivotRowKernel(unsigned int* A, unsigned int* B, int m, int cols_A, int cols_B,
    int static_row, const int* d_dynamic_row, int pivot_col,
    const int* d_pivot_row, unsigned long long mod, unsigned long long mod_magic,
    const unsigned int* d_pivot_val, const int* d_info) {

    bool skip = (d_info != nullptr && *d_info != 0) || (*d_pivot_row == m);

    __shared__ unsigned long long inv;
    if (threadIdx.x == 0 && !skip) {
        // Compute inverse in 64-bit, store for block
        inv = (unsigned long long)inverse_gpu((long long)*d_pivot_val, (long long)mod);
    }
    __syncthreads();

    if (!skip) {
        int current_row = (d_dynamic_row != nullptr) ? *d_dynamic_row : static_row;
        int c = blockIdx.x * blockDim.x + threadIdx.x;

        if (c < cols_A) {
            unsigned long long val = static_cast<unsigned long long>(A[current_row * cols_A + c]) * inv;
            unsigned long long q = __umul64hi(val, mod_magic);
            unsigned long long r = val - q * mod;
            if (r >= mod) r -= mod;
            A[current_row * cols_A + c] = (unsigned int)r; // Narrow back to 32-bit
        }
        if (HAS_AUG && c < cols_B) {
            unsigned long long val = static_cast<unsigned long long>(B[current_row * cols_B + c]) * inv;
            unsigned long long q = __umul64hi(val, mod_magic);
            unsigned long long r = val - q * mod;
            if (r >= mod) r -= mod;
            B[current_row * cols_B + c] = (unsigned int)r; // Narrow back to 32-bit
        }
    }
}

// ------------------------------------------------------------------
// 4. Compute Multipliers 
// ------------------------------------------------------------------
__global__ void computeMultipliersKernel(const unsigned int* A, int m, int cols_A,
    int static_row, const int* d_dynamic_row,
    int pivot_col, const int* d_pivot_row,
    unsigned long long mod, unsigned int* multipliers,
    bool both_directions, const int* d_info) {

    if (d_info != nullptr && *d_info != 0) return;
    if (*d_pivot_row == m) return;

    int current_row = (d_dynamic_row != nullptr) ? *d_dynamic_row : static_row;
    int j = blockIdx.x * blockDim.x + threadIdx.x;

    if (j < m) {
        if (j == current_row || (!both_directions && j < current_row)) {
            multipliers[j] = 0;
        }
        else {
            unsigned int val = A[j * cols_A + pivot_col];
            multipliers[j] = (val == 0) ? 0u : (unsigned int)(mod - val);
        }
    }
}

// ------------------------------------------------------------------
// 5. Eliminate Rows 
// ------------------------------------------------------------------
template <bool HAS_AUG>
__global__ void eliminateRowsKernel(unsigned int* A, unsigned int* B, int m, int cols_A, int cols_B,
    int static_row, const int* d_dynamic_row, const int* d_pivot_row,
    const unsigned int* multipliers, unsigned long long mod, unsigned long long mod_magic,
    const int* d_info) {

    if (d_info != nullptr && *d_info != 0) return;
    if (*d_pivot_row == m) return;

    int current_row = (d_dynamic_row != nullptr) ? *d_dynamic_row : static_row;

    int r = blockIdx.y * blockDim.y + threadIdx.y;
    int c = blockIdx.x * blockDim.x + threadIdx.x;

    if (r < m) {
        unsigned long long mul = multipliers[r];
        if (mul != 0) {
            if (c < cols_A) {
                // Widen to 64-bit for safe math
                unsigned long long val = static_cast<unsigned long long>(A[r * cols_A + c]) +
                    static_cast<unsigned long long>(A[current_row * cols_A + c]) * mul;

                unsigned long long q = __umul64hi(val, mod_magic);
                unsigned long long rem = val - q * mod;
                if (rem >= mod) rem -= mod;

                A[r * cols_A + c] = (unsigned int)rem; // Narrow back to 32-bit
            }
            if (HAS_AUG && c < cols_B) {
                // Widen to 64-bit for safe math
                unsigned long long val = static_cast<unsigned long long>(B[r * cols_B + c]) +
                    static_cast<unsigned long long>(B[current_row * cols_B + c]) * mul;

                unsigned long long q = __umul64hi(val, mod_magic);
                unsigned long long rem = val - q * mod;
                if (rem >= mod) rem -= mod;

                B[r * cols_B + c] = (unsigned int)rem;
            }
        }
    }
}

// ------------------------------------------------------------------
// HELPER: Update State for Determinant / Inverse
// ------------------------------------------------------------------
__global__ void updateDetInfoKernel(const int* d_pivot_row, const unsigned int* d_pivot_val,
    int static_row, int m, unsigned int* d_det, int* d_info,
    unsigned long long mod, unsigned long long mod_magic) {

    if (d_info != nullptr && *d_info != 0) return;
    if (threadIdx.x != 0 || blockIdx.x != 0) return; // Strictly single-threaded

    if (*d_pivot_row == m) {
        if (d_info != nullptr) *d_info = 1;
        if (d_det != nullptr) *d_det = 0u; // 32-bit zero
    }
    else if (d_det != nullptr) {
        // Swap flips sign: mod - det
        if (*d_pivot_row != static_row && *d_det != 0) {
            *d_det = (unsigned int)(mod - *d_det);
        }

        // Multiply by pivot value (Widen to 64-bit for safe Barrett reduction)
        unsigned long long val = static_cast<unsigned long long>(*d_det) *
            static_cast<unsigned long long>(*d_pivot_val);

        unsigned long long q = __umul64hi(val, mod_magic);
        unsigned long long r = val - q * mod;
        if (r >= mod) r -= mod;

        *d_det = (unsigned int)r; // Narrow back to 32-bit for global memory
    }
}

// ------------------------------------------------------------------
// HELPER: Update State for Rank / Null Space
// ------------------------------------------------------------------
__global__ void updateRankStateKernel(const int* d_pivot_row, int m, int col,
    int* d_dynamic_row, int* d_piv_array) {
    if (threadIdx.x != 0 || blockIdx.x != 0) return;
    if (*d_pivot_row < m) {
        if (d_piv_array != nullptr) {
            d_piv_array[*d_dynamic_row] = col;
        }
        (*d_dynamic_row)++;
    }
}




inline size_t matrix_rank_gpu(const vector<vector<long long>>& A_2D) {
    if (A_2D.empty() || A_2D[0].empty()) return 0;
    int m = (int)A_2D.size();
    int n = (int)A_2D[0].size();

    // ---------------------------------------------------------
    // 1. Thread-Local Stream & Pinned Memory Caching
    // ---------------------------------------------------------
    thread_local cudaStream_t stream = nullptr;
    if (!stream && cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking) != cudaSuccess) {
        stream = nullptr;
    }

    size_t elems = (size_t)m * n;
    size_t bytesA = elems * sizeof(unsigned int);

    // Persistently cached pinned memory for uint mapping
    thread_local unsigned int* h_A = nullptr;
    thread_local size_t capA = 0;
    thread_local int* h_rank = nullptr;

    if (stream) {
        if (elems > capA) {
            if (h_A) cudaFreeHost(h_A);
            capA = capA ? capA : 4096; while (capA < elems) capA <<= 1;
            if (cudaMallocHost(&h_A, capA * sizeof(unsigned int)) != cudaSuccess) { h_A = nullptr; capA = 0; stream = nullptr; }
        }
        if (!h_rank) {
            if (cudaMallocHost(&h_rank, sizeof(int)) != cudaSuccess) { h_rank = nullptr; stream = nullptr; }
        }
    }

    // Flatten directly into pinned memory, narrowing from long long to unsigned int
    if (h_A) {
        for (int i = 0; i < m; ++i) {
            const long long* src = A_2D[i].data();
            unsigned int* dst = h_A + i * n;
            for (int j = 0; j < n; ++j) {
                dst[j] = (unsigned int)src[j];
            }
        }
    }
    else {
        throw std::runtime_error("Matrix Rank Error: Failed to allocate host pinned memory.");
    }

    // ---------------------------------------------------------
    // 2. GPU Grid Settings
    // ---------------------------------------------------------
    int threads1D = 256;
    int blocks1D = (n + threads1D - 1) / threads1D;
    int blocksMult = (m + threads1D - 1) / threads1D;
    dim3 threads2D(16, 16);
    dim3 blocks2D((n + 15) / 16, (m + 15) / 16);

    cudaError_t err = cudaErrorUnknown;
    size_t final_rank = 0;

    // ---------------------------------------------------------
    // 3. Fault-Tolerant Execution Loop
    // ---------------------------------------------------------
    for (int attempt = 1; attempt <= GPU_MAX_RETRIES && stream; ++attempt) {
        err = cudaSuccess;

        unsigned int* d_A = nullptr, * d_mults = nullptr, * d_pivot_val = nullptr;
        int* d_pivot_row = nullptr, * d_row = nullptr;

        // Async Allocations (Sizes shifted to unsigned int)
        if (err == cudaSuccess) err = cudaMallocAsync(&d_A, bytesA, stream);
        if (err == cudaSuccess) err = cudaMallocAsync(&d_mults, m * sizeof(unsigned int), stream);
        if (err == cudaSuccess) err = cudaMallocAsync(&d_pivot_row, sizeof(int), stream);
        if (err == cudaSuccess) err = cudaMallocAsync(&d_pivot_val, sizeof(unsigned int), stream);
        if (err == cudaSuccess) err = cudaMallocAsync(&d_row, sizeof(int), stream);

        // State Initialization
        if (err == cudaSuccess) err = cudaMemsetAsync(d_row, 0, sizeof(int), stream);
        if (err == cudaSuccess) err = cudaMemcpyAsync(d_A, h_A, bytesA, cudaMemcpyHostToDevice, stream);

        // ENTIRE LOOP QUEUED ASYNCHRONOUSLY
        if (err == cudaSuccess) {
            for (int col = 0; col < n; ++col) {

                findPivotKernel << <1, 256, 0, stream >> > (
                    d_A, m, n, 0, d_row, col, d_pivot_row, d_pivot_val, nullptr);

                swapRowsKernel<false> << <blocks1D, threads1D, 0, stream >> > (
                    d_A, nullptr, m, n, 0, 0, d_row, d_pivot_row, nullptr);

                normalizePivotRowKernel<false> << <blocks1D, threads1D, 0, stream >> > (
                    d_A, nullptr, m, n, 0, 0, d_row, col, d_pivot_row,
                    (unsigned long long)MOD, MOD_magic, d_pivot_val, nullptr);

                computeMultipliersKernel << <blocksMult, threads1D, 0, stream >> > (
                    d_A, m, n, 0, d_row, col, d_pivot_row,
                    (unsigned long long)MOD, d_mults, false, nullptr);

                eliminateRowsKernel<false> << <blocks2D, threads2D, 0, stream >> > (
                    d_A, nullptr, m, n, 0, 0, d_row, d_pivot_row, d_mults,
                    (unsigned long long)MOD, MOD_magic, nullptr);

                updateRankStateKernel << <1, 1, 0, stream >> > (
                    d_pivot_row, m, col, d_row, nullptr);
            }

            err = cudaGetLastError();
        }

        // Retrieve answer asynchronously
        if (err == cudaSuccess) {
            err = cudaMemcpyAsync(h_rank, d_row, sizeof(int), cudaMemcpyDeviceToHost, stream);
        }

        // Clean up device memory
        if (d_A) cudaFreeAsync(d_A, stream);
        if (d_mults) cudaFreeAsync(d_mults, stream);
        if (d_pivot_row) cudaFreeAsync(d_pivot_row, stream);
        if (d_pivot_val) cudaFreeAsync(d_pivot_val, stream);
        if (d_row) cudaFreeAsync(d_row, stream);

        // ONE SINGLE SYNCHRONIZATION POINT
        cudaError_t syncErr = cudaStreamSynchronize(stream);
        if (err == cudaSuccess) err = syncErr;

        if (err == cudaSuccess) {
            final_rank = (size_t)(*h_rank);
            break;
        }

        fprintf(stderr, "[GPU] matrix_rank attempt %d/%d failed: %s.\n",
            attempt, GPU_MAX_RETRIES, cudaGetErrorString(err));

        cudaStreamDestroy(stream);
        stream = nullptr;
        cudaGetLastError(); // Clear sticky state
        if (attempt < GPU_MAX_RETRIES && cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking) != cudaSuccess) {
            stream = nullptr;
        }
    }

    if (err != cudaSuccess) {
        throw std::runtime_error("Matrix Rank Error: GPU Execution Failed.");
    }

    return final_rank;
}
inline size_t matrix_rank(const vector<vector<long long>>& A_2D) {
    if (A_2D.empty() || A_2D[0].empty()) return 0;

    size_t m = A_2D.size();
    size_t n = A_2D[0].size();

    vector<long long> A(m * n);
    for (size_t i = 0; i < m; ++i)
        copy(A_2D[i].begin(), A_2D[i].end(), A.begin() + i * n);

    size_t rank = 0;
    size_t row = 0; // Tracks the current pivot row
    for (size_t col = 0; col < n && row < m; ++col) {
        size_t pivot_row = row;
        while (pivot_row < m && A[pivot_row * n + col] == 0) pivot_row++;
        if (pivot_row == m) continue; // All zeros in this column below 'row'
        if (pivot_row != row)
            swap_ranges(A.begin() + row * n, A.begin() + (row + 1) * n, A.begin() + pivot_row * n);

        long long inv = inverse(A[row * n + col]);
        for (size_t k = col; k < n; ++k)
            A[row * n + k] = fast_mod(A[row * n + k] * inv);

        tbb::parallel_for(tbb::blocked_range<size_t>(row + 1, m),
            [&](const tbb::blocked_range<size_t>& r) {
                for (size_t j = r.begin(); j != r.end(); ++j) {
                    long long factor = A[j * n + col];
                    if (factor == 0) continue; // Optimization: Skip if already 0
                    for (size_t k = col; k < n; ++k) {
                        long long sub = fast_mod(A[row * n + k] * factor);
                        A[j * n + k] -= sub;
                        if (A[j * n + k] < 0) A[j * n + k] += MOD;
                    }
                }
            });
        row++;
        rank++;
    }
    return rank;
}
inline vector<vector<long long>> matrix_inverse_gpu(const vector<vector<long long>>& A_2D) {
    if (A_2D.empty() || A_2D[0].empty()) return {};
    int n = (int)A_2D.size();
    if (n != (int)A_2D[0].size()) {
        throw std::invalid_argument("Matrix Inverse Error: Matrix must be square.");
    }

    // ---------------------------------------------------------
    // 1. Thread-Local Stream & Pinned Memory Caching
    // ---------------------------------------------------------
    thread_local cudaStream_t stream = nullptr;
    if (!stream && cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking) != cudaSuccess) {
        stream = nullptr;
    }

    size_t elems = (size_t)n * n;
    size_t bytesA = elems * sizeof(unsigned int);

    // Persistently cached pinned memory (uint mapping)
    thread_local unsigned int* h_A = nullptr;
    thread_local unsigned int* h_I = nullptr;
    thread_local size_t cap = 0;
    thread_local int* h_info_val = nullptr;

    if (stream) {
        if (elems > cap) {
            if (h_A) cudaFreeHost(h_A);
            if (h_I) cudaFreeHost(h_I);
            cap = cap ? cap : 4096; while (cap < elems) cap <<= 1;

            if (cudaMallocHost(&h_A, cap * sizeof(unsigned int)) != cudaSuccess) { h_A = nullptr; cap = 0; stream = nullptr; }
            if (cudaMallocHost(&h_I, cap * sizeof(unsigned int)) != cudaSuccess) { h_I = nullptr; cap = 0; stream = nullptr; }
        }
        if (!h_info_val) {
            if (cudaMallocHost(&h_info_val, sizeof(int)) != cudaSuccess) { h_info_val = nullptr; stream = nullptr; }
        }
    }

    // Flatten directly into pinned memory, narrowing from long long to unsigned int
    if (h_A && h_I && h_info_val) {
        for (int i = 0; i < n; ++i) {
            const long long* src = A_2D[i].data();
            unsigned int* dst = h_A + i * n;
            for (int j = 0; j < n; ++j) {
                dst[j] = (unsigned int)src[j];
            }
        }
    }
    else {
        throw std::runtime_error("Matrix Inverse Error: Failed to allocate host pinned memory.");
    }

    // ---------------------------------------------------------
    // 2. GPU Grid Settings
    // ---------------------------------------------------------
    int threads1D = 256;
    int blocks1D = (n + threads1D - 1) / threads1D;
    dim3 t2D(16, 16);
    dim3 b2D((n + 15) / 16, (n + 15) / 16);

    cudaError_t err = cudaErrorUnknown;
    bool is_singular = false;

    // ---------------------------------------------------------
    // 3. Fault-Tolerant Execution Loop
    // ---------------------------------------------------------
    for (int attempt = 1; attempt <= GPU_MAX_RETRIES && stream; ++attempt) {
        err = cudaSuccess;
        is_singular = false;

        unsigned int* d_A = nullptr, * d_I = nullptr, * d_mults = nullptr, * d_pivot_val = nullptr;
        int* d_pivot = nullptr, * d_info = nullptr;

        // Async Allocations
        if (err == cudaSuccess) err = cudaMallocAsync(&d_A, bytesA, stream);
        if (err == cudaSuccess) err = cudaMallocAsync(&d_I, bytesA, stream);
        if (err == cudaSuccess) err = cudaMallocAsync(&d_mults, n * sizeof(unsigned int), stream);
        if (err == cudaSuccess) err = cudaMallocAsync(&d_pivot, sizeof(int), stream);
        if (err == cudaSuccess) err = cudaMallocAsync(&d_info, sizeof(int), stream);
        if (err == cudaSuccess) err = cudaMallocAsync(&d_pivot_val, sizeof(unsigned int), stream);

        // State Initialization
        if (err == cudaSuccess) err = cudaMemcpyAsync(d_A, h_A, bytesA, cudaMemcpyHostToDevice, stream);
        if (err == cudaSuccess) err = cudaMemsetAsync(d_info, 0, sizeof(int), stream);

        if (err == cudaSuccess) {
            initIdentityKernel << <b2D, t2D, 0, stream >> > (d_I, n);
            err = cudaGetLastError();
        }

        // ENTIRE PIPELINE QUEUED ASYNCHRONOUSLY
        if (err == cudaSuccess) {
            for (int p = 0; p < n; ++p) {

                findPivotKernel << <1, 256, 0, stream >> > (
                    d_A, n, n, p, nullptr, p, d_pivot, d_pivot_val, d_info);

                // Note: d_det is passed as nullptr because we only care about singularity (d_info)
                updateDetInfoKernel << <1, 1, 0, stream >> > (
                    d_pivot, d_pivot_val, p, n, nullptr, d_info,
                    (unsigned long long)MOD, MOD_magic);

                swapRowsKernel<true> << <blocks1D, threads1D, 0, stream >> > (
                    d_A, d_I, n, n, n, p, nullptr, d_pivot, d_info);

                normalizePivotRowKernel<true> << <blocks1D, threads1D, 0, stream >> > (
                    d_A, d_I, n, n, n, p, nullptr, p, d_pivot,
                    (unsigned long long)MOD, MOD_magic, d_pivot_val, d_info);

                computeMultipliersKernel << <blocks1D, threads1D, 0, stream >> > (
                    d_A, n, n, p, nullptr, p, d_pivot,
                    (unsigned long long)MOD, d_mults, true, d_info);

                eliminateRowsKernel<true> << <b2D, t2D, 0, stream >> > (
                    d_A, d_I, n, n, n, p, nullptr, d_pivot, d_mults,
                    (unsigned long long)MOD, MOD_magic, d_info);
            }
            err = cudaGetLastError();
        }

        // Retrieve error flag and inverted matrix asynchronously
        if (err == cudaSuccess) err = cudaMemcpyAsync(h_info_val, d_info, sizeof(int), cudaMemcpyDeviceToHost, stream);
        if (err == cudaSuccess) err = cudaMemcpyAsync(h_I, d_I, bytesA, cudaMemcpyDeviceToHost, stream);

        // Clean up device memory BEFORE synchronization
        if (d_A) cudaFreeAsync(d_A, stream);
        if (d_I) cudaFreeAsync(d_I, stream);
        if (d_mults) cudaFreeAsync(d_mults, stream);
        if (d_pivot) cudaFreeAsync(d_pivot, stream);
        if (d_info) cudaFreeAsync(d_info, stream);
        if (d_pivot_val) cudaFreeAsync(d_pivot_val, stream);

        // ONE SINGLE SYNCHRONIZATION POINT
        cudaError_t syncErr = cudaStreamSynchronize(stream);
        if (err == cudaSuccess) err = syncErr;

        if (err == cudaSuccess) {
            is_singular = (*h_info_val == 1);
            break;
        }

        // ---------------------------------------------------------
        // Recovery Protocol
        // ---------------------------------------------------------
        fprintf(stderr, "[GPU] matrix_inverse attempt %d/%d failed: %s.\n",
            attempt, GPU_MAX_RETRIES, cudaGetErrorString(err));

        cudaStreamDestroy(stream);
        stream = nullptr;
        cudaGetLastError(); // Clear sticky state
        if (attempt < GPU_MAX_RETRIES && cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking) != cudaSuccess) {
            stream = nullptr;
        }
    }

    if (err != cudaSuccess) {
        throw std::runtime_error("Matrix Inverse Error: GPU Execution Failed.");
    }

    if (is_singular) {
        throw std::invalid_argument("Matrix Inverse Error: Matrix is singular.");
    }

    // ---------------------------------------------------------
    // 4. Final Output Reconstruction (Widen back to 64-bit)
    // ---------------------------------------------------------
    vector<vector<long long>> I_out(n, vector<long long>(n));
    for (int i = 0; i < n; ++i) {
        const unsigned int* src = h_I + i * n;
        long long* dst = I_out[i].data();
        for (int j = 0; j < n; ++j) {
            dst[j] = (long long)src[j];
        }
    }

    return I_out;
}
inline vector<vector<long long>> matrix_inverse(const vector<vector<long long>>& A_2D) {
    if (A_2D.empty() || A_2D.size() != A_2D.front().size()) {
        throw std::invalid_argument("Matrix Inversion Error: Matrix is not square");
    }

    size_t n = A_2D.size();
    vector<long long> A(n * n);
    vector<long long> I(n * n, 0);

    // 1. PARALLELIZE INITIALIZATION
    tbb::parallel_for(tbb::blocked_range<size_t>(0, n),
        [&](const tbb::blocked_range<size_t>& r) {
            for (size_t i = r.begin(); i != r.end(); ++i) {
                copy(A_2D[i].begin(), A_2D[i].end(), A.begin() + i * n);
                I[i * n + i] = 1;
            }
        });

    // 2. FUSE FORWARD AND BACKWARD ELIMINATION
    for (size_t p = 0; p < n; ++p) {
        // Pivot search (Sequential, as we break early on success)
        if (A[p * n + p] == 0) {
            bool found = false;
            for (size_t j = p + 1; j < n; ++j) {
                if (A[j * n + p] != 0) {
                    swap_ranges(A.begin() + j * n, A.begin() + (j + 1) * n, A.begin() + p * n);
                    swap_ranges(I.begin() + j * n, I.begin() + (j + 1) * n, I.begin() + p * n);
                    found = true;
                    break;
                }
            }
            if (!found) {
                throw std::invalid_argument("Matrix Inversion Error: Matrix is singular");
            }
        }

        long long inv_pivot = inverse(A[p * n + p]);

        // Eliminate ALL other rows (both above and below the pivot) simultaneously
        tbb::parallel_for(tbb::blocked_range<size_t>(0, n),
            [&](const tbb::blocked_range<size_t>& r) {
                for (size_t j = r.begin(); j != r.end(); ++j) {
                    if (j == p) continue; // Skip the pivot row itself

                    long long val = A[j * n + p];
                    if (val == 0) continue; // Skip if already zero (saves math operations)

                    long long mul = fast_mod((MOD - val) * inv_pivot);

                    for (size_t k = p; k < n; ++k)
                        A[j * n + k] = fast_mod(A[j * n + k] + A[p * n + k] * mul);

                    for (size_t k = 0; k < n; ++k)
                        I[j * n + k] = fast_mod(I[j * n + k] + I[p * n + k] * mul);
                }
            });
    }

    // 3. DIAGONAL NORMALIZATION (Extract output directly)
    vector<vector<long long>> I_out(n, vector<long long>(n));
    tbb::parallel_for(tbb::blocked_range<size_t>(0, n),
        [&](const tbb::blocked_range<size_t>& r) {
            for (size_t i = r.begin(); i != r.end(); ++i) {
                long long t = inverse(A[i * n + i]); // The diagonal element
                for (size_t j = 0; j < n; ++j) {
                    I_out[i][j] = (I[i * n + j] * t) % MOD;
                }
            }
        });

    return I_out;
}
inline long long matrix_determinant_gpu(const vector<vector<long long>>& A_2D) {
    if (A_2D.empty() || A_2D.size() != A_2D.front().size()) {
        throw std::invalid_argument("Matrix determinant Error: Matrix is not square");
    }

    int n = (int)A_2D.size();

    // ---------------------------------------------------------
    // 1. Thread-Local Stream & Pinned Memory Caching
    // ---------------------------------------------------------
    thread_local cudaStream_t stream = nullptr;
    if (!stream && cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking) != cudaSuccess) {
        stream = nullptr;
    }

    size_t elems = (size_t)n * n;
    size_t bytesA = elems * sizeof(unsigned int);

    // Persistently cached pinned memory
    thread_local unsigned int* h_A = nullptr;
    thread_local size_t capA = 0;
    thread_local unsigned int* h_det = nullptr; // Used for both init and retrieval

    if (stream) {
        if (elems > capA) {
            if (h_A) cudaFreeHost(h_A);
            capA = capA ? capA : 4096; while (capA < elems) capA <<= 1;
            if (cudaMallocHost(&h_A, capA * sizeof(unsigned int)) != cudaSuccess) { h_A = nullptr; capA = 0; stream = nullptr; }
        }
        if (!h_det) {
            if (cudaMallocHost(&h_det, sizeof(unsigned int)) != cudaSuccess) { h_det = nullptr; stream = nullptr; }
        }
    }

    // Flatten directly into pinned memory, narrowing to 32-bit uint
    if (h_A) {
        for (int i = 0; i < n; ++i) {
            const long long* src = A_2D[i].data();
            unsigned int* dst = h_A + i * n;
            for (int j = 0; j < n; ++j) dst[j] = (unsigned int)src[j];
        }
    }
    else {
        throw std::runtime_error("Matrix Determinant Error: Failed to allocate host pinned memory.");
    }

    // ---------------------------------------------------------
    // 2. GPU Grid Settings
    // ---------------------------------------------------------
    int threads1D = 256;
    int blocks1D = (n + threads1D - 1) / threads1D;
    int blocksMult = (n + threads1D - 1) / threads1D; // m == n for determinant
    dim3 threads2D(16, 16);
    dim3 blocks2D((n + 15) / 16, (n + 15) / 16);

    cudaError_t err = cudaErrorUnknown;
    long long final_det = 0;

    // ---------------------------------------------------------
    // 3. Fault-Tolerant Execution Loop
    // ---------------------------------------------------------
    for (int attempt = 1; attempt <= GPU_MAX_RETRIES && stream; ++attempt) {
        err = cudaSuccess;

        unsigned int* d_A = nullptr, * d_mults = nullptr, * d_pivot_val = nullptr, * d_det = nullptr;
        int* d_pivot_row = nullptr, * d_info = nullptr;

        // Async Allocations
        if (err == cudaSuccess) err = cudaMallocAsync(&d_A, bytesA, stream);
        if (err == cudaSuccess) err = cudaMallocAsync(&d_mults, n * sizeof(unsigned int), stream);
        if (err == cudaSuccess) err = cudaMallocAsync(&d_pivot_row, sizeof(int), stream);
        if (err == cudaSuccess) err = cudaMallocAsync(&d_pivot_val, sizeof(unsigned int), stream);
        if (err == cudaSuccess) err = cudaMallocAsync(&d_det, sizeof(unsigned int), stream);
        if (err == cudaSuccess) err = cudaMallocAsync(&d_info, sizeof(int), stream);

        // State Initialization
        if (err == cudaSuccess) {
            *h_det = 1u; // Reset pinned memory to 1 before every attempt
            err = cudaMemcpyAsync(d_det, h_det, sizeof(unsigned int), cudaMemcpyHostToDevice, stream);
            if (err == cudaSuccess) err = cudaMemsetAsync(d_info, 0, sizeof(int), stream);
            if (err == cudaSuccess) err = cudaMemcpyAsync(d_A, h_A, bytesA, cudaMemcpyHostToDevice, stream);
        }

        // ENTIRE LOOP QUEUED ASYNCHRONOUSLY
        if (err == cudaSuccess) {
            for (int p = 0; p < n; ++p) {
                findPivotKernel << <1, 256, 0, stream >> > (
                    d_A, n, n, p, nullptr, p, d_pivot_row, d_pivot_val, d_info);

                updateDetInfoKernel << <1, 1, 0, stream >> > (
                    d_pivot_row, d_pivot_val, p, n, d_det, d_info,
                    (unsigned long long)MOD, MOD_magic);

                swapRowsKernel<false> << <blocks1D, threads1D, 0, stream >> > (
                    d_A, nullptr, n, n, 0, p, nullptr, d_pivot_row, d_info);

                // Safe to break loop bounds using host CPU variable `p`
                if (p == n - 1) break;

                normalizePivotRowKernel<false> << <blocks1D, threads1D, 0, stream >> > (
                    d_A, nullptr, n, n, 0, p, nullptr, p, d_pivot_row,
                    (unsigned long long)MOD, MOD_magic, d_pivot_val, d_info);

                computeMultipliersKernel << <blocksMult, threads1D, 0, stream >> > (
                    d_A, n, n, p, nullptr, p, d_pivot_row,
                    (unsigned long long)MOD, d_mults, false, d_info);

                eliminateRowsKernel<false> << <blocks2D, threads2D, 0, stream >> > (
                    d_A, nullptr, n, n, 0, p, nullptr, d_pivot_row, d_mults,
                    (unsigned long long)MOD, MOD_magic, d_info);
            }
            err = cudaGetLastError();
        }

        // Retrieve answer asynchronously into the exact same pinned memory variable
        if (err == cudaSuccess) {
            err = cudaMemcpyAsync(h_det, d_det, sizeof(unsigned int), cudaMemcpyDeviceToHost, stream);
        }

        // Clean up device memory asynchronously BEFORE synchronizing
        if (d_A) cudaFreeAsync(d_A, stream);
        if (d_mults) cudaFreeAsync(d_mults, stream);
        if (d_pivot_row) cudaFreeAsync(d_pivot_row, stream);
        if (d_pivot_val) cudaFreeAsync(d_pivot_val, stream);
        if (d_det) cudaFreeAsync(d_det, stream);
        if (d_info) cudaFreeAsync(d_info, stream);

        // ONE SINGLE SYNCHRONIZATION POINT
        cudaError_t syncErr = cudaStreamSynchronize(stream);
        if (err == cudaSuccess) err = syncErr;

        if (err == cudaSuccess) {
            final_det = (long long)(*h_det); // Safely widen to 64-bit return type
            break;
        }

        // ---------------------------------------------------------
        // Recovery Protocol
        // ---------------------------------------------------------
        fprintf(stderr, "[GPU] matrix_determinant attempt %d/%d failed: %s.\n",
            attempt, GPU_MAX_RETRIES, cudaGetErrorString(err));

        cudaStreamDestroy(stream);
        stream = nullptr;
        cudaGetLastError(); // Clear sticky state
        if (attempt < GPU_MAX_RETRIES && cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking) != cudaSuccess) {
            stream = nullptr;
        }
    }

    if (err != cudaSuccess) {
        throw std::runtime_error("Matrix Determinant Error: GPU Execution Failed.");
    }

    return final_det;
}
inline long long matrix_determinant(const vector<vector<long long>>& A_2D) {
    if (A_2D.empty() || A_2D.size() != A_2D.front().size()) {
        throw std::invalid_argument("Matrix determinant Error: Matrix is not square");
    }
    size_t n = A_2D.size();
    vector<long long> A(n * n);
    for (size_t i = 0; i < n; ++i)
        copy(A_2D[i].begin(), A_2D[i].end(), A.begin() + i * n);
    long long det = 1;

    for (size_t p = 0; p < n; ++p) {
        if (A[p * n + p] == 0) {
            bool found = false;
            for (size_t j = p + 1; j < n; ++j) {
                if (A[j * n + p] != 0) {
                    swap_ranges(A.begin() + j * n, A.begin() + (j + 1) * n, A.begin() + p * n);
                    det = fast_mod(MOD - det);
                    found = true;
                    break;
                }
            }
            if (!found) return 0;
        }

        det = fast_mod(det * A[p * n + p]);
        if (p == n - 1) break;

        long long inv_pivot = inverse(A[p * n + p]);
        tbb::parallel_for(tbb::blocked_range<size_t>(p + 1, n),
            [&](const tbb::blocked_range<size_t>& r) {
                for (size_t j = r.begin(); j != r.end(); ++j) {
                    long long factor = A[j * n + p];
                    if (factor == 0) continue; // Skip already zeroed rows
                    long long mul = fast_mod((MOD - factor) * inv_pivot);
                    for (size_t k = p + 1; k < n; ++k)
                        A[j * n + k] = fast_mod(A[j * n + k] + A[p * n + k] * mul);
                }
            });
    }
    return det;
}
inline vector<vector<long long>> Null_Space_gpu(const vector<vector<long long>>& A_2D, bool Orth) {
    if (A_2D.empty() || A_2D[0].empty()) return {};
    int m = (int)A_2D.size();
    int n = (int)A_2D[0].size();

    // ---------------------------------------------------------
    // 1. Thread-Local Stream & Pinned Memory Caching
    // ---------------------------------------------------------
    thread_local cudaStream_t stream = nullptr;
    if (!stream && cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking) != cudaSuccess) {
        stream = nullptr;
    }

    size_t elems = (size_t)m * n;
    size_t bytesA = elems * sizeof(unsigned int);

    // Persistently cached pinned memory for the matrix, rank, and pivot array
    thread_local unsigned int* h_A = nullptr;
    thread_local size_t capA = 0;

    thread_local int* h_piv_array = nullptr;
    thread_local size_t capPiv = 0;

    thread_local int* h_rank = nullptr;

    if (stream) {
        if (elems > capA) {
            if (h_A) cudaFreeHost(h_A);
            capA = capA ? capA : 4096; while (capA < elems) capA <<= 1;
            if (cudaMallocHost(&h_A, capA * sizeof(unsigned int)) != cudaSuccess) { h_A = nullptr; capA = 0; stream = nullptr; }
        }
        if (n > capPiv) {
            if (h_piv_array) cudaFreeHost(h_piv_array);
            capPiv = capPiv ? capPiv : 4096; while (capPiv < (size_t)n) capPiv <<= 1;
            if (cudaMallocHost(&h_piv_array, capPiv * sizeof(int)) != cudaSuccess) { h_piv_array = nullptr; capPiv = 0; stream = nullptr; }
        }
        if (!h_rank) {
            if (cudaMallocHost(&h_rank, sizeof(int)) != cudaSuccess) { h_rank = nullptr; stream = nullptr; }
        }
    }

    // Fast flattening directly into 32-bit pinned memory
    if (h_A && h_piv_array && h_rank) {
        for (int i = 0; i < m; ++i) {
            const long long* src = A_2D[i].data();
            unsigned int* dst = h_A + i * n;
            for (int j = 0; j < n; ++j) dst[j] = (unsigned int)src[j];
        }
    }
    else {
        throw std::runtime_error("Null Space Error: Failed to allocate host pinned memory.");
    }

    // ---------------------------------------------------------
    // 2. GPU Grid Settings
    // ---------------------------------------------------------
    int threads1D = 256;
    int blocks1D_cols = (n + threads1D - 1) / threads1D;
    int blocks1D_rows = (m + threads1D - 1) / threads1D;
    dim3 threads2D(16, 16);
    dim3 blocks2D((n + 15) / 16, (m + 15) / 16);

    cudaError_t err = cudaErrorUnknown;

    // ---------------------------------------------------------
    // 3. Fault-Tolerant Execution Loop (Phase 1: GPU RREF)
    // ---------------------------------------------------------
    for (int attempt = 1; attempt <= GPU_MAX_RETRIES && stream; ++attempt) {
        err = cudaSuccess;

        unsigned int* d_A = nullptr, * d_mults = nullptr, * d_pivot_val = nullptr;
        int* d_pivot_row = nullptr, * d_dynamic_row = nullptr, * d_piv_array = nullptr;

        // Async Allocations
        if (err == cudaSuccess) err = cudaMallocAsync(&d_A, bytesA, stream);
        if (err == cudaSuccess) err = cudaMallocAsync(&d_mults, m * sizeof(unsigned int), stream);
        if (err == cudaSuccess) err = cudaMallocAsync(&d_pivot_row, sizeof(int), stream);
        if (err == cudaSuccess) err = cudaMallocAsync(&d_dynamic_row, sizeof(int), stream);
        if (err == cudaSuccess) err = cudaMallocAsync(&d_piv_array, n * sizeof(int), stream);
        if (err == cudaSuccess) err = cudaMallocAsync(&d_pivot_val, sizeof(unsigned int), stream);

        // State Initialization
        if (err == cudaSuccess) err = cudaMemcpyAsync(d_A, h_A, bytesA, cudaMemcpyHostToDevice, stream);
        if (err == cudaSuccess) err = cudaMemsetAsync(d_dynamic_row, 0, sizeof(int), stream);

        // ENTIRE LOOP QUEUED ASYNCHRONOUSLY
        if (err == cudaSuccess) {
            for (int col = 0; col < n; ++col) {
                findPivotKernel << <1, 256, 0, stream >> > (
                    d_A, m, n, 0, d_dynamic_row, col, d_pivot_row, d_pivot_val, nullptr);

                swapRowsKernel<false> << <blocks1D_cols, threads1D, 0, stream >> > (
                    d_A, nullptr, m, n, 0, 0, d_dynamic_row, d_pivot_row, nullptr);

                normalizePivotRowKernel<false> << <blocks1D_cols, threads1D, 0, stream >> > (
                    d_A, nullptr, m, n, 0, 0, d_dynamic_row, col, d_pivot_row,
                    (unsigned long long)MOD, MOD_magic, d_pivot_val, nullptr);

                // 'true' turns on Gauss-Jordan Elimination (up AND down)
                computeMultipliersKernel << <blocks1D_rows, threads1D, 0, stream >> > (
                    d_A, m, n, 0, d_dynamic_row, col, d_pivot_row,
                    (unsigned long long)MOD, d_mults, true, nullptr);

                eliminateRowsKernel<false> << <blocks2D, threads2D, 0, stream >> > (
                    d_A, nullptr, m, n, 0, 0, d_dynamic_row, d_pivot_row, d_mults,
                    (unsigned long long)MOD, MOD_magic, nullptr);

                updateRankStateKernel << <1, 1, 0, stream >> > (
                    d_pivot_row, m, col, d_dynamic_row, d_piv_array);
            }
            err = cudaGetLastError();
        }

        // Retrieve arrays asynchronously into cached pinned memory
        if (err == cudaSuccess) {
            err = cudaMemcpyAsync(h_A, d_A, bytesA, cudaMemcpyDeviceToHost, stream);
            err = cudaMemcpyAsync(h_rank, d_dynamic_row, sizeof(int), cudaMemcpyDeviceToHost, stream);
            err = cudaMemcpyAsync(h_piv_array, d_piv_array, n * sizeof(int), cudaMemcpyDeviceToHost, stream);
        }

        // Pipelined memory cleanup
        if (d_A) cudaFreeAsync(d_A, stream);
        if (d_mults) cudaFreeAsync(d_mults, stream);
        if (d_pivot_row) cudaFreeAsync(d_pivot_row, stream);
        if (d_dynamic_row) cudaFreeAsync(d_dynamic_row, stream);
        if (d_piv_array) cudaFreeAsync(d_piv_array, stream);
        if (d_pivot_val) cudaFreeAsync(d_pivot_val, stream);

        // ONE SINGLE SYNCHRONIZATION POINT
        cudaError_t syncErr = cudaStreamSynchronize(stream);
        if (err == cudaSuccess) err = syncErr;

        if (err == cudaSuccess) break;

        fprintf(stderr, "[GPU] Null_Space attempt %d/%d failed: %s.\n",
            attempt, GPU_MAX_RETRIES, cudaGetErrorString(err));

        cudaStreamDestroy(stream);
        stream = nullptr;
        cudaGetLastError();
        if (attempt < GPU_MAX_RETRIES && cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking) != cudaSuccess) {
            stream = nullptr;
        }
    }

    if (err != cudaSuccess) {
        throw std::runtime_error("Null Space Error: GPU Execution Failed.");
    }

    // ---------------------------------------------------------
    // 4. PHASE 2: CPU Null Space Extraction & Orthogonalization
    // ---------------------------------------------------------
    int rank = *h_rank;
    if (rank == n) return {};

    int null_dim = n - rank;
    vector<vector<long long>> NS(null_dim, vector<long long>(n, 0));
    vector<bool> is_pivot(n, false);
    for (int i = 0; i < rank; i++) is_pivot[h_piv_array[i]] = true;

    for (int col = 0, free_idx = 0; col < n; ++col) {
        if (!is_pivot[col]) {
            NS[free_idx][col] = 1;
            for (int i = 0; i < rank; ++i) {
                // Optimization: Directly extract from pinned 32-bit host array
                unsigned int val = h_A[i * n + col];
                NS[free_idx][h_piv_array[i]] = (val == 0) ? 0 : fast_mod(MOD - val);
            }
            free_idx++;
        }
    }

    if (Orth) {
        vector<long long> DP(null_dim, 0);
        for (int i = 0; i < null_dim; ++i) {
            for (int j = 0; j < i; ++j) {
                unsigned long long dot_accum = 0;
                for (int k = 0; k < n; ++k) {
                    dot_accum += (unsigned long long)NS[i][k] * NS[j][k];
                    if (dot_accum >> 61) dot_accum %= MOD;
                }
                long long dot = (long long)(dot_accum % MOD);

                // Assuming `inverse(DP[j])` exists in your CPU codebase
                long long c = (dot * inverse(DP[j])) % MOD;
                for (int k = 0; k < n; ++k) {
                    NS[i][k] = (NS[i][k] - ((c * NS[j][k]) % MOD) + MOD) % MOD;
                }
            }

            unsigned long long norm_sq_accum = 0;
            for (int k = 0; k < n; ++k) {
                norm_sq_accum += (unsigned long long)NS[i][k] * NS[i][k];
                if (norm_sq_accum >> 61) norm_sq_accum %= MOD;
            }

            if ((DP[i] = (long long)(norm_sq_accum % MOD)) == 0) {
                throw std::invalid_argument("NullSpace's G-S Process Error: Isotropic vector encountered");
            }
        }
    }

    // Fast transposed write
    vector<vector<long long>> NS_col(n, vector<long long>(null_dim));
    tbb::parallel_for(tbb::blocked_range<int>(0, n), [&](const tbb::blocked_range<int>& r) {
        for (int j = r.begin(); j != r.end(); ++j) {
            for (int i = 0; i < null_dim; ++i) {
                NS_col[j][i] = NS[i][j];
            }
        }
        });

    return NS_col;
}
inline vector<vector<long long>> Null_Space(const vector<vector<long long>>& A_2D, bool Orth) {
    if (A_2D.empty() || A_2D[0].empty()) return {};

    int m = A_2D.size();
    int n = A_2D[0].size();
    vector<long long> A(m * n);
    for (int i = 0; i < m; ++i)
        copy(A_2D[i].begin(), A_2D[i].end(), A.begin() + i * n);
    vector<int> piv;
    int row = 0;
    for (int col = 0; col < n && row < m; ++col) {
        int pivot_row = row;
        while (pivot_row < m && A[pivot_row * n + col] == 0) pivot_row++;
        if (pivot_row == m) continue; // Free variable column
        if (pivot_row != row)
            swap_ranges(A.begin() + row * n, A.begin() + (row + 1) * n, A.begin() + pivot_row * n);

        piv.push_back(col);
        long long inv = inverse(A[row * n + col]);
        for (int k = col; k < n; ++k)
            A[row * n + k] = fast_mod(A[row * n + k] * inv);

        tbb::parallel_for(tbb::blocked_range<int>(row + 1, m),
            [&](const tbb::blocked_range<int>& r) {
                for (int j = r.begin(); j != r.end(); ++j) {
                    long long factor = A[j * n + col];
                    if (factor == 0) continue;
                    for (int k = col; k < n; ++k) {
                        long long sub = fast_mod(A[row * n + k] * factor);
                        A[j * n + k] -= sub;
                        if (A[j * n + k] < 0)   A[j * n + k] += MOD;
                    }
                }
            });
        row++;
    }

    int rank = row;
    if (rank == n) return {}; // Trivial null space (empty)

    for (int i = rank - 1; i >= 0; --i) {
        int p_col = piv[i];
        tbb::parallel_for(tbb::blocked_range<int>(0, i),
            [&](const tbb::blocked_range<int>& r) {
                for (int j = r.begin(); j != r.end(); ++j) {
                    long long factor = A[j * n + p_col];
                    if (factor == 0) continue;
                    for (int k = p_col; k < n; ++k) {
                        long long sub = fast_mod(A[i * n + k] * factor);
                        A[j * n + k] -= sub;
                        if (A[j * n + k] < 0)   A[j * n + k] += MOD;
                    }
                }
            });
    }

    int null_dim = n - rank;
    vector<vector<long long>> NS(null_dim, vector<long long>(n, 0));

    vector<bool> is_pivot(n, false);
    for (int p : piv) is_pivot[p] = true;

    int free_idx = 0;
    for (int col = 0; col < n; ++col) {
        if (!is_pivot[col]) {
            NS[free_idx][col] = 1; // The identity portion
            for (int i = 0; i < rank; ++i)
                NS[free_idx][piv[i]] = fast_mod(MOD - A[i * n + col]);
            free_idx++;
        }
    }

    if (Orth) {
        vector<long long> DP(null_dim, 0);
        for (int i = 0; i < null_dim; ++i) {
            for (int j = 0; j < i; ++j) {
                long long dot = 0;
                for (int k = 0; k < n; ++k)
                    dot = fast_mod(dot + NS[i][k] * NS[j][k]);

                long long c = fast_mod(dot * inverse(DP[j]));

                for (int k = 0; k < n; ++k) {
                    long long sub = fast_mod(c * NS[j][k]);
                    NS[i][k] -= sub;
                    if (NS[i][k] < 0)   NS[i][k] += MOD;
                }
            }
            long long norm_sq = 0;
            for (int k = 0; k < n; ++k)
                norm_sq = fast_mod(norm_sq + NS[i][k] * NS[i][k]);
            DP[i] = norm_sq;
            if (DP[i] == 0) {
                throw std::invalid_argument("NullSpace's G-S Process Error: Isotropic vector encountered (v*v = 0 mod P)");
            }
        }
    }

    vector<vector<long long>> NS_col(n, vector<long long>(null_dim));
    tbb::parallel_for(tbb::blocked_range<int>(0, null_dim),
        [&](const tbb::blocked_range<int>& r) {
            for (int i = r.begin(); i != r.end(); ++i)
                for (int j = 0; j < n; ++j)
                    NS_col[j][i] = NS[i][j];
        });

    return NS_col;
}
inline vector<long long> Ax_b(const vector<vector<long long>>& A_2D, const vector<long long>& b) {
    if (A_2D.empty() || A_2D.size() != b.size()) {
        throw std::invalid_argument("Ax=b calculation Error: Size is different");
    }

    int m = A_2D.size();
    int n = A_2D[0].size();
    int cols = n + 1; // Width of the augmented matrix [A | b]

    vector<long long> R(m * cols, 0);
    for (int i = 0; i < m; ++i) {
        copy(A_2D[i].begin(), A_2D[i].end(), R.begin() + i * cols);
        R[i * cols + n] = b[i];
    }
    vector<int> piv;
    int row = 0;
    for (int col = 0; col < n && row < m; ++col) {
        int pivot_row = row;
        while (pivot_row < m && R[pivot_row * cols + col] == 0) pivot_row++;
        if (pivot_row == m) continue; // Free variable
        if (pivot_row != row)
            swap_ranges(R.begin() + row * cols, R.begin() + (row + 1) * cols, R.begin() + pivot_row * cols);

        piv.push_back(col);
        long long inv = inverse(R[row * cols + col]);
        for (int k = col; k < cols; ++k)
            R[row * cols + k] = fast_mod(R[row * cols + k] * inv);

        tbb::parallel_for(tbb::blocked_range<int>(row + 1, m),
            [&](const tbb::blocked_range<int>& r) {
                for (int j = r.begin(); j != r.end(); ++j) {
                    long long factor = R[j * cols + col];
                    if (factor == 0) continue;
                    for (int k = col; k < cols; ++k) {
                        long long sub = fast_mod(R[row * cols + k] * factor);
                        R[j * cols + k] -= sub;
                        if (R[j * cols + k] < 0) R[j * cols + k] += MOD;
                    }
                }
            });
        row++;
    }

    int rank = row;
    for (int i = rank; i < m; ++i) {
        if (R[i * cols + n] != 0) {
            printf("Ax=b calculation Error : This System is Not Solvable\n\n");
            return vector<long long>(n, 0);
        }
    }

    for (int i = rank - 1; i >= 0; --i) {
        int p_col = piv[i];
        tbb::parallel_for(tbb::blocked_range<int>(0, i),
            [&](const tbb::blocked_range<int>& r) {
                for (int j = r.begin(); j != r.end(); ++j) {
                    long long factor = R[j * cols + p_col];
                    if (factor == 0) continue;

                    // We only need to eliminate the specific column 'p_col' and update 'b' 
                    R[j * cols + p_col] -= fast_mod(R[i * cols + p_col] * factor);
                    if (R[j * cols + p_col] < 0) R[j * cols + p_col] += MOD;
                    R[j * cols + n] -= fast_mod(R[i * cols + n] * factor);
                    if (R[j * cols + n] < 0) R[j * cols + n] += MOD;
                }
            });
    }

    vector<long long> x(n, 0);
    for (int i = 0; i < rank; ++i)
        x[piv[i]] = R[i * cols + n];
    return x;
}
inline bool is_in(const vector<vector<long long>>& A_2D, const vector<long long>& b) {
    if (A_2D.empty() || A_2D.size() != b.size()) {
        throw std::invalid_argument("Ax=b calculation Error: Size is different");
    }

    int m = A_2D.size();
    int n = A_2D[0].size();
    int cols = n + 1; // Width of [A | b]

    vector<long long> R(m * cols, 0);
    for (int i = 0; i < m; ++i) {
        copy(A_2D[i].begin(), A_2D[i].end(), R.begin() + i * cols);
        R[i * cols + n] = b[i]; // Append b
    }
    int row = 0;

    for (int col = 0; col < n && row < m; ++col) {
        int pivot_row = row;
        while (pivot_row < m && R[pivot_row * cols + col] == 0) pivot_row++;
        if (pivot_row == m) continue; // Free variable column
        if (pivot_row != row)
            swap_ranges(R.begin() + row * cols, R.begin() + (row + 1) * cols, R.begin() + pivot_row * cols);

        long long inv = inverse(R[row * cols + col]);
        for (int k = col; k < cols; ++k)
            R[row * cols + k] = fast_mod(R[row * cols + k] * inv);

        tbb::parallel_for(tbb::blocked_range<int>(row + 1, m),
            [&](const tbb::blocked_range<int>& r) {
                for (int j = r.begin(); j != r.end(); ++j) {
                    long long factor = R[j * cols + col];
                    if (factor == 0) continue;
                    for (int k = col; k < cols; ++k) {
                        long long sub = fast_mod(R[row * cols + k] * factor);
                        R[j * cols + k] -= sub;
                        if (R[j * cols + k] < 0) R[j * cols + k] += MOD;
                    }
                }
            });
        row++;
    }

    for (int i = row; i < m; ++i)
        if (R[i * cols + n] != 0)
            return false;
    return true;
}
inline void matrix_diagonalize_2x2(const vector<vector<long long>>& A, vector<vector<long long>>& S, vector<vector<long long>>& D) {
    S = { {0, 0}, {0, 0} };
    D = { {0, 0}, {0, 0} };

    long long a = A[0][0], b = A[0][1];
    long long c = A[1][0], d = A[1][1];

    long long tr = a + d;
    if (tr >= MOD) tr -= MOD;

    long long inv2 = inverse(2);
    long long fr = fast_mod(tr * inv2);

    // FIX 1: Safely compute ad and bc separately to avoid negative inputs to fast_mod
    long long ad = fast_mod(a * d);
    long long bc = fast_mod(b * c);
    long long det = ad - bc;
    if (det < 0) det += MOD;

    // FIX 2: Safely compute fr^2 separately before subtracting
    long long fr2 = fast_mod(fr * fr);
    long long inroot = fr2 - det;
    if (inroot < 0) inroot += MOD;

    if (!inroot) {
        D[0][0] = D[1][1] = fr;
    }
    else {
        long long k = seeds[inroot];
        if (k & 1) {        // If the exponent is odd, the square root DOES NOT EXIST in F_p.
            throw std::invalid_argument("Matrix Diagonalize Error: Discriminant is a non-residue. Eigenvalues exist in F_p^2.");
        }
        long long seed2 = power(primitive, k >> 1);
        long long d1 = fr + seed2;
        if (d1 >= MOD) d1 -= MOD;
        long long d2 = fr - seed2;
        if (d2 < 0) d2 += MOD;
        D[0][0] = d1;
        D[1][1] = d2;
    }

    if (D[0][0] == D[1][1]) {
        long long a_minus_l = a - D[0][0];
        if (a_minus_l < 0) a_minus_l += MOD;
        long long d_minus_l = d - D[0][0];
        if (d_minus_l < 0) d_minus_l += MOD;
        if (a_minus_l == 0 && b == 0 && c == 0 && d_minus_l == 0) {
            S[0][0] = 1; S[1][1] = 1; // Identity
        }
        else {
            throw std::invalid_argument("Matrix Diagonalize Error: 2x2 matrix is defective (not diagonalizable)");
        }
    }
    else {
        long long a1 = a - D[0][0];
        if (a1 < 0) a1 += MOD;
        if (a1 != 0 || b != 0) {
            S[0][0] = b;
            S[1][0] = (a1 == 0) ? 0 : MOD - a1; // Fast Negation
        }
        else {
            long long d1 = d - D[0][0];
            if (d1 < 0) d1 += MOD;
            S[0][0] = d1;
            S[1][0] = (c == 0) ? 0 : MOD - c;
        }

        long long a2 = a - D[1][1];
        if (a2 < 0) a2 += MOD;
        if (a2 != 0 || b != 0) {
            S[0][1] = b;
            S[1][1] = (a2 == 0) ? 0 : MOD - a2;
        }
        else {
            long long d2 = d - D[1][1];
            if (d2 < 0) d2 += MOD;
            S[0][1] = d2;
            S[1][1] = (c == 0) ? 0 : MOD - c;
        }
    }
}
inline void matrix_diagonalize_3x3(const vector<vector<long long>>& A, vector<vector<long long>>& S, vector<vector<long long>>& D) {
    S.assign(3, vector<long long>(3, 0));
    D.assign(3, vector<long long>(3, 0));

    // --- High-Speed Modulo Arithmetic Helpers ---
    auto add = [](long long a, long long b) {
        long long res = a + b;
        return res >= MOD ? res - MOD : res;
        };
    auto sub = [](long long a, long long b) {
        long long res = a - b;
        return res < 0 ? res + MOD : res;
        };
    auto mul = [&](long long a, long long b) {
        return fast_mod(a * b);
        };

    long long A00 = A[0][0], A01 = A[0][1], A02 = A[0][2];
    long long A10 = A[1][0], A11 = A[1][1], A12 = A[1][2];
    long long A20 = A[2][0], A21 = A[2][1], A22 = A[2][2];

    long long c2 = add(add(A00, A11), A22);
    long long m00 = sub(mul(A11, A22), mul(A12, A21));
    long long m11 = sub(mul(A00, A22), mul(A02, A20));
    long long m22 = sub(mul(A00, A11), mul(A01, A10));
    long long c1 = add(add(m00, m11), m22);

    long long sub0 = sub(mul(A10, A22), mul(A12, A20));
    long long sub1 = sub(mul(A10, A21), mul(A11, A20));
    long long term0 = mul(A00, m00);
    long long term1 = mul(A01, sub0);
    long long term2 = mul(A02, sub1);
    long long c0 = add(sub(term0, term1), term2);

    long long lambdas[3];
    long long inv2 = inverse(2);

    long long lambda1 = -1;
    auto check_root = [&](long long r) {
        long long r2 = mul(r, r);
        long long r3 = mul(r2, r);
        long long c2_r2 = mul(c2, r2);
        long long c1_r = mul(c1, r);
        return sub(add(r3, c1_r), add(c2_r2, c0)) == 0;
        };

    if (check_root(0)) {
        lambda1 = 0;
    }
    else {
        long long a = 1, half_p = (MOD - 1) >> 1;
        while (true) {
            long long res_u = 0, res_v = 0, res_w = 1;
            long long base_u = 0, base_v = 1, base_w = a;
            long long exp = half_p;

            while (exp > 0) {
                if (exp & 1) {
                    long long C4 = mul(res_u, base_u);
                    long long C3 = add(mul(res_u, base_v), mul(res_v, base_u));
                    long long C2 = add(add(mul(res_u, base_w), mul(res_v, base_v)), mul(res_w, base_u));
                    long long C1 = add(mul(res_v, base_w), mul(res_w, base_v));
                    long long C0 = mul(res_w, base_w);

                    C3 = add(C3, mul(C4, c2));
                    C2 = sub(C2, mul(C4, c1));
                    C1 = add(C1, mul(C4, c0));

                    res_u = add(C2, mul(C3, c2));
                    res_v = sub(C1, mul(C3, c1));
                    res_w = add(C0, mul(C3, c0));
                }
                long long C4 = mul(base_u, base_u);
                long long uv = mul(base_u, base_v);
                long long C3 = add(uv, uv);

                long long uw = mul(base_u, base_w);
                long long vv = mul(base_v, base_v);
                long long C2 = add(add(uw, uw), vv);

                long long vw = mul(base_v, base_w);
                long long C1 = add(vw, vw);
                long long C0 = mul(base_w, base_w);

                C3 = add(C3, mul(C4, c2));
                C2 = sub(C2, mul(C4, c1));
                C1 = add(C1, mul(C4, c0));

                base_u = add(C2, mul(C3, c2));
                base_v = sub(C1, mul(C3, c1));
                base_w = add(C0, mul(C3, c0));

                exp >>= 1;
            }

            res_w = sub(res_w, 1);
            if (res_u == 0 && res_v == 0) { a++; continue; }

            if (res_u == 0) {
                long long cand = mul(sub(0, res_w), inverse(res_v));
                if (check_root(cand)) { lambda1 = cand; break; }
            }
            else {
                long long inv_u = inverse(res_u);
                long long V = mul(res_v, inv_u);
                long long W = mul(res_w, inv_u);

                long long A_div = sub(sub(0, c2), V);
                long long R1 = sub(c1, add(W, mul(A_div, V)));
                long long R0 = sub(0, add(c0, mul(A_div, W)));

                if (R1 == 0 && R0 == 0) {
                    long long cand = add(V, c2);
                    if (check_root(cand)) { lambda1 = cand; break; }
                }
                else if (R1 != 0) {
                    long long cand = mul(sub(0, R0), inverse(R1));
                    if (check_root(cand)) { lambda1 = cand; break; }
                }
            }
            a++;
        }
    }

    // 2. Deflate to Quadratic safely
    long long A_coef = sub(lambda1, c2);
    long long B_coef = add(c1, mul(lambda1, A_coef));

    long long A2 = mul(A_coef, A_coef);
    long long B2 = add(B_coef, B_coef);
    long long B4 = add(B2, B2);
    long long discriminant = sub(A2, B4);

    long long sq;
    if (discriminant == 0) {
        sq = 0;
    }
    else {
        long long k = seeds[discriminant];
        if (k & 1) { // Guard against mathematical corruption from parent caller
            throw std::invalid_argument("Matrix Diagonalize Error: 3x3 Discriminant is a non-residue.");
        }
        sq = power(primitive, k >> 1);
    }
    long long neg_A = sub(0, A_coef);

    lambdas[0] = lambda1;
    lambdas[1] = mul(add(neg_A, sq), inv2);
    lambdas[2] = mul(sub(neg_A, sq), inv2);

    D[0][0] = lambdas[0]; D[1][1] = lambdas[1]; D[2][2] = lambdas[2];

    // 3. Construct Eigenvectors Fast Column Mapping
    bool used[3] = { false, false, false };
    for (int i = 0; i < 3; i++) {
        if (used[i]) continue;
        long long lambda = lambdas[i];

        int indices[3], m = 0;
        for (int j = i; j < 3; j++) {
            if (lambdas[j] == lambda) { indices[m++] = j; used[j] = true; }
        }

        long long M00 = sub(A00, lambda), M01 = A01, M02 = A02;
        long long M10 = A10, M11 = sub(A11, lambda), M12 = A12;
        long long M20 = A20, M21 = A21, M22 = sub(A22, lambda);

        if (m == 1) {
            long long v0 = sub(mul(M01, M12), mul(M02, M11));
            long long v1 = sub(mul(M02, M10), mul(M00, M12));
            long long v2 = sub(mul(M00, M11), mul(M01, M10));

            if (v0 == 0 && v1 == 0 && v2 == 0) {
                v0 = sub(mul(M11, M22), mul(M12, M21));
                v1 = sub(mul(M12, M20), mul(M10, M22));
                v2 = sub(mul(M10, M21), mul(M11, M20));
            }
            if (v0 == 0 && v1 == 0 && v2 == 0) {
                v0 = sub(mul(M01, M22), mul(M02, M21));
                v1 = sub(mul(M02, M20), mul(M00, M22));
                v2 = sub(mul(M00, M21), mul(M01, M20));
            }

            S[0][indices[0]] = v0; S[1][indices[0]] = v1; S[2][indices[0]] = v2;
        }
        else if (m == 2) {
            long long r0 = 0, r1 = 0, r2 = 0;
            if (M00 || M01 || M02) { r0 = M00; r1 = M01; r2 = M02; }
            else if (M10 || M11 || M12) { r0 = M10; r1 = M11; r2 = M12; }
            else { r0 = M20; r1 = M21; r2 = M22; }

            if (r0 != 0) {
                S[0][indices[0]] = sub(0, r1); S[1][indices[0]] = r0; S[2][indices[0]] = 0;
                S[0][indices[1]] = sub(0, r2); S[1][indices[1]] = 0;  S[2][indices[1]] = r0;
            }
            else if (r1 != 0) {
                S[0][indices[0]] = 1; S[1][indices[0]] = 0; S[2][indices[0]] = 0;
                S[0][indices[1]] = 0; S[1][indices[1]] = sub(0, r2); S[2][indices[1]] = r1;
            }
            else {
                S[0][indices[0]] = 1; S[1][indices[0]] = 0; S[2][indices[0]] = 0;
                S[0][indices[1]] = 0; S[1][indices[1]] = 1; S[2][indices[1]] = 0;
            }
        }
        else if (m == 3) {
            S[0][indices[0]] = 1; S[1][indices[0]] = 0; S[2][indices[0]] = 0;
            S[0][indices[1]] = 0; S[1][indices[1]] = 1; S[2][indices[1]] = 0;
            S[0][indices[2]] = 0; S[1][indices[2]] = 0; S[2][indices[2]] = 1;
        }
    }
}
inline void matrix_diagonalize_4x4(const vector<vector<long long>>& A, vector<vector<long long>>& S, vector<vector<long long>>& D) {
    S.assign(4, vector<long long>(4, 0));
    D.assign(4, vector<long long>(4, 0));

    // --- High-Speed Modulo Arithmetic Helpers ---
    auto add = [](long long a, long long b) {
        long long res = a + b;
        return res >= MOD ? res - MOD : res;
        };
    auto sub = [](long long a, long long b) {
        long long res = a - b;
        return res < 0 ? res + MOD : res;
        };
    auto mul = [&](long long a, long long b) {
        return fast_mod(a * b);
        };

    long long A00 = A[0][0], A01 = A[0][1], A02 = A[0][2], A03 = A[0][3];
    long long A10 = A[1][0], A11 = A[1][1], A12 = A[1][2], A13 = A[1][3];
    long long A20 = A[2][0], A21 = A[2][1], A22 = A[2][2], A23 = A[2][3];
    long long A30 = A[3][0], A31 = A[3][1], A32 = A[3][2], A33 = A[3][3];

    long long inv2 = inverse(2);
    long long inv3 = inverse(3);
    long long inv4 = inverse(4);
    long long inv8 = inverse(8);
    long long inv16 = inverse(16);
    long long inv27 = inverse(27);
    long long inv256 = inverse(256 % MOD);

    // 1. Calculate Characteristic Polynomial
    long long S1 = fast_mod(A00 + A11 + A22 + A33);

    auto minor2 = [&](long long m11, long long m12, long long m21, long long m22) {
        return sub(mul(m11, m22), mul(m12, m21));
        };

    long long S2 = fast_mod(minor2(A00, A01, A10, A11) + minor2(A00, A02, A20, A22) + minor2(A00, A03, A30, A33) +
        minor2(A11, A12, A21, A22) + minor2(A11, A13, A31, A33) + minor2(A22, A23, A32, A33));

    auto minor3 = [&](long long m11, long long m12, long long m13,
        long long m21, long long m22, long long m23,
        long long m31, long long m32, long long m33) {
            long long t1 = mul(m11, minor2(m22, m23, m32, m33));
            long long t2 = mul(m12, minor2(m21, m23, m31, m33));
            long long t3 = mul(m13, minor2(m21, m22, m31, m32));
            return sub(add(t1, t3), t2);
        };

    long long S3 = fast_mod(minor3(A00, A01, A02, A10, A11, A12, A20, A21, A22) +
        minor3(A00, A01, A03, A10, A11, A13, A30, A31, A33) +
        minor3(A00, A02, A03, A20, A22, A23, A30, A32, A33) +
        minor3(A11, A12, A13, A21, A22, A23, A31, A32, A33));

    long long S4_t1 = mul(A00, minor3(A11, A12, A13, A21, A22, A23, A31, A32, A33));
    long long S4_t2 = mul(A01, minor3(A10, A12, A13, A20, A22, A23, A30, A32, A33));
    long long S4_t3 = mul(A02, minor3(A10, A11, A13, A20, A21, A23, A30, A31, A33));
    long long S4_t4 = mul(A03, minor3(A10, A11, A12, A20, A21, A22, A30, A31, A32));
    long long S4 = sub(add(S4_t1, S4_t3), add(S4_t2, S4_t4));

    long long a = sub(0, S1);
    long long b = S2;
    long long c = sub(0, S3);
    long long d = S4;

    // 2. Depress the Quartic
    long long a2 = mul(a, a);
    long long a3 = mul(a2, a);
    long long a4 = mul(a3, a);

    long long a2_inv8 = mul(a2, inv8);
    long long p = sub(b, add(add(a2_inv8, a2_inv8), a2_inv8));
    long long q = add(sub(c, mul(mul(a, b), inv2)), mul(a3, inv8));

    long long a4_inv256 = mul(a4, inv256);
    long long a4_inv256_3 = add(add(a4_inv256, a4_inv256), a4_inv256);
    long long r_val = sub(add(sub(d, mul(mul(a, c), inv4)), mul(mul(a2, b), inv16)), a4_inv256_3);

    long long lambdas[4];

    // 3. Early branch for Bi-quadratic (Crucial to prevent Ferrari non-residue crash)
    if (q == 0) {
        long long r2 = add(r_val, r_val);
        long long r4 = add(r2, r2);
        long long delta_u = sub(mul(p, p), r4);

        long long sq_u = 0;
        if (delta_u != 0) {
            long long k_u = seeds[delta_u];
            if (k_u & 1) throw std::invalid_argument("Matrix Diagonalize Error: 4x4 biquadratic delta_u non-residue.");
            sq_u = power(primitive, k_u >> 1);
        }

        long long neg_p = sub(0, p);
        long long u1 = mul(add(neg_p, sq_u), inv2);
        long long u2 = mul(sub(neg_p, sq_u), inv2);

        long long y1 = 0, y2 = 0, y3 = 0, y4 = 0;
        if (u1 != 0) {
            long long k1 = seeds[u1];
            if (k1 & 1) throw std::invalid_argument("Matrix Diagonalize Error: 4x4 biquadratic u1 non-residue.");
            long long s1 = power(primitive, k1 >> 1);
            y1 = s1; y2 = sub(0, s1);
        }
        if (u2 != 0) {
            long long k2 = seeds[u2];
            if (k2 & 1) throw std::invalid_argument("Matrix Diagonalize Error: 4x4 biquadratic u2 non-residue.");
            long long s2 = power(primitive, k2 >> 1);
            y3 = s2; y4 = sub(0, s2);
        }
        lambdas[0] = y1; lambdas[1] = y2; lambdas[2] = y3; lambdas[3] = y4;
    }
    else {
        // 4. Resolvent Cubic for standard Ferrari
        long long p2 = mul(p, p);
        long long q2 = mul(q, q);

        long long Ac = p;
        long long Bc = sub(mul(p2, inv4), r_val);
        long long Cc = sub(0, mul(q2, inv8));

        long long Ac2 = mul(Ac, Ac);
        long long Pc = sub(Bc, mul(Ac2, inv3));

        long long Ac3 = mul(Ac2, Ac);
        long long Ac3_inv27 = mul(Ac3, inv27);
        long long Qc = sub(add(Cc, add(Ac3_inv27, Ac3_inv27)), mul(mul(Ac, Bc), inv3));

        long long t = 0;
        if (Pc == 0) {
            long long K = sub(0, Qc);
            if (K != 0) {
                long long s = seeds[K];
                if (s % 3 != 0) throw std::invalid_argument("Matrix Diagonalize Error: Resolvent cubic lacks root in F_p.");
                t = power(primitive, s / 3);
            }
        }
        else if (Qc == 0) {
            t = 0;
        }
        else {
            long long P3 = mul(Pc, mul(Pc, Pc));
            long long P3_inv = inverse(P3);
            long long M = mul(mul(Qc, Qc), P3_inv);
            long long z_val = cubic_z[M];
            if (z_val == 0) throw std::invalid_argument("Matrix Diagonalize Error: Resolvent cubic lacks root in F_p.");
            t = mul(mul(z_val, Qc), inverse(Pc));
        }

        long long z = sub(t, mul(Ac, inv3));
        long long z2_val = add(z, z);

        long long k_z = seeds[z2_val];
        if (k_z & 1) throw std::invalid_argument("Matrix Diagonalize Error: 4x4 Ferrari W^2 non-residue.");
        long long W = power(primitive, k_z >> 1);
        long long inv2W = inverse(add(W, W));

        long long term1 = add(mul(p, inv2), z);
        long long term2 = mul(q, inv2W);

        long long C1 = sub(term1, term2);
        long long C2 = add(term1, term2);
        long long W_sq = mul(W, W);
        long long neg_W = sub(0, W);

        // Quadratic 1
        long long C1_4 = add(add(C1, C1), add(C1, C1));
        long long delta1 = sub(W_sq, C1_4);
        long long sq1 = 0;
        if (delta1 != 0) {
            long long k1 = seeds[delta1];
            if (k1 & 1) throw std::invalid_argument("Matrix Diagonalize Error: 4x4 delta1 non-residue.");
            sq1 = power(primitive, k1 >> 1);
        }
        lambdas[0] = mul(add(neg_W, sq1), inv2);
        lambdas[1] = mul(sub(neg_W, sq1), inv2);

        // Quadratic 2
        long long C2_4 = add(add(C2, C2), add(C2, C2));
        long long delta2 = sub(W_sq, C2_4);
        long long sq2 = 0;
        if (delta2 != 0) {
            long long k2 = seeds[delta2];
            if (k2 & 1) throw std::invalid_argument("Matrix Diagonalize Error: 4x4 delta2 non-residue.");
            sq2 = power(primitive, k2 >> 1);
        }
        lambdas[2] = mul(add(W, sq2), inv2);
        lambdas[3] = mul(sub(W, sq2), inv2);
    }

    // 5. Shift Eigenvalues back: lambda = y - a/4
    long long shift = sub(0, mul(a, inv4));
    for (int i = 0; i < 4; i++) {
        lambdas[i] = add(lambdas[i], shift);
        D[i][i] = lambdas[i];
    }

    // 6. Eigenspace Construction via Gauss-Jordan
    bool used[4] = { false, false, false, false };
    for (int i = 0; i < 4; i++) {
        if (used[i]) continue;
        long long lambda = lambdas[i];

        int indices[4], m = 0;
        for (int j = i; j < 4; j++) {
            if (lambdas[j] == lambda) { indices[m++] = j; used[j] = true; }
        }

        long long M[4][4];
        for (int r = 0; r < 4; ++r) {
            for (int c = 0; c < 4; ++c) M[r][c] = A[r][c];
            M[r][r] = sub(M[r][r], lambda);
        }

        int pivot_col[4] = { -1, -1, -1, -1 };
        int row = 0;
        for (int col = 0; col < 4 && row < 4; ++col) {
            int pivot = row;
            while (pivot < 4 && M[pivot][col] == 0) pivot++;
            if (pivot == 4) continue;

            if (pivot != row) {
                for (int c = col; c < 4; ++c) std::swap(M[row][c], M[pivot][c]);
            }

            long long inv_val = inverse(M[row][col]);
            for (int c = col; c < 4; ++c) M[row][c] = mul(M[row][c], inv_val);

            for (int r = 0; r < 4; ++r) {
                if (r != row && M[r][col] != 0) {
                    long long factor = M[r][col];
                    for (int c = col; c < 4; ++c) {
                        M[r][c] = sub(M[r][c], mul(factor, M[row][c]));
                    }
                }
            }
            pivot_col[row] = col;
            row++;
        }

        bool is_free[4] = { true, true, true, true };
        for (int r = 0; r < row; ++r) is_free[pivot_col[r]] = false;

        int m_count = 0;
        for (int col = 0; col < 4; ++col) {
            if (is_free[col] && m_count < m) {
                S[col][indices[m_count]] = 1;
                for (int r = 0; r < row; ++r) {
                    S[pivot_col[r]][indices[m_count]] = sub(0, M[r][col]);
                }
                m_count++;
            }
        }

        if (m_count < m) {
            throw std::invalid_argument("Matrix Diagonalize Error: 4x4 matrix is defective (not diagonalizable)");
        }
    }
}
inline void matrix_diagonalize_BF(vector<vector<long long>> A, vector<vector<long long>>& S, vector<vector<long long>>& D, bool Orth) {
    int n = A.size();
    if (n == 0 || A.front().size() != n) {
        throw std::invalid_argument("Matrix diagonalization Error: Matrix is not square");
    }

    S.assign(n, vector<long long>(n, 0));
    D.assign(n, vector<long long>(n, 0));

    long long trace = 0;
    for (int i = 0; i < n; ++i)
        trace = fast_mod(trace + A[i][i]);

    int vc = 0; // Vector count (number of eigenvectors found so far)
    for (long long lambda = 0; lambda < MOD; ++lambda) {
        vector<vector<long long>> ZN = Null_Space_gpu(A, Orth);
        if (!ZN.empty()) {
            int multiplicity = ZN[0].size();
            for (int k = 0; k < multiplicity; ++k) {
                D[vc + k][vc + k] = lambda;
                for (int row = 0; row < n; ++row)
                    S[row][vc + k] = ZN[row][k];
            }
            vc += multiplicity;
            if (vc == n) return; // Fully diagonalized
            if (vc == n - 1) {
                long long eig_sum = 0;
                for (int k = 0; k < n - 1; ++k)
                    eig_sum = fast_mod(eig_sum + D[k][k]);
                long long last_lambda = (trace + MOD - eig_sum);
				last_lambda >= MOD ? last_lambda -= MOD : 0;

                D[n - 1][n - 1] = last_lambda;
                long long diff = (lambda + MOD - last_lambda);
				diff >= MOD ? diff -= MOD : 0;
                for (int k = 0; k < n; ++k)
                    A[k][k] = fast_mod(A[k][k] + diff);
                ZN = Null_Space(A, Orth);
                for (int row = 0; row < n; ++row)
                    S[row][n - 1] = ZN[row][0];
                return;
            }
        }
        for (int j = 0; j < n; ++j) {
            A[j][j] = (A[j][j] + MOD - 1);
            A[j][j] >= MOD ? A[j][j] -= MOD : 0;
        }
    }
    throw std::invalid_argument("Matrix Diagonalize Error: Matrix is defective (not diagonalizable over F_p)");
}


















__global__ void build_S_and_SD_kernel(const unsigned int* R, const unsigned int* diag, unsigned int* S, unsigned int* SD, int n, unsigned long long mod, unsigned long long mod_magic) {
    int i = blockIdx.y * blockDim.y + threadIdx.y;
    int j = blockIdx.x * blockDim.x + threadIdx.x;

    if (i < n && j < n) {
        unsigned long long local_sum = 0;
        int limit = (i < j) ? i : j; // min(i, j)

        for (int k = 0; k <= limit; ++k) {
            // L[i][k]: 1 on diagonal, R[i][k] below diagonal
            unsigned long long Lik = (k == i) ? 1u : R[i * n + k];

            // U[k][j]: R[k][j] on and above diagonal (with 0-check on diagonal)
            unsigned long long Ukj = R[k * n + j];
            if (k == j && Ukj == 0) Ukj = 1u;

            local_sum += Lik * Ukj;

            // Deferred Barrett modulo trick inside the loop
            if (local_sum >> 61) {
                unsigned long long q = __umul64hi(local_sum, mod_magic);
                unsigned long long rem = local_sum - q * mod;
                if (rem >= mod) rem -= mod;
                local_sum = rem;
            }
        }

        // Final Barrett reduction for S_ij
        unsigned long long q = __umul64hi(local_sum, mod_magic);
        unsigned long long S_ij = local_sum - q * mod;
        if (S_ij >= mod) S_ij -= mod;

        S[i * n + j] = (unsigned int)S_ij;

        // Multiply by diag[j] and reduce for SD
        unsigned long long sd_val = S_ij * diag[j];
        unsigned long long q2 = __umul64hi(sd_val, mod_magic);
        unsigned long long sd_rem = sd_val - q2 * mod;
        if (sd_rem >= mod) sd_rem -= mod;

        SD[i * n + j] = (unsigned int)sd_rem;
    }
}
inline vector<vector<long long>> generate_test_matrix_gpu(int N, long long MOD, bool sparse_eigenvalues = false, bool invertible = false) {
    // ---------------------------------------------------------
    // 1. Thread-Local Stream & Pinned Memory Caching
    // ---------------------------------------------------------
    thread_local cudaStream_t stream = nullptr;
    if (!stream && cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking) != cudaSuccess) {
        stream = nullptr;
    }

    size_t elems = (size_t)N * N;
    size_t bytes = elems * sizeof(unsigned int);

    // Persistently cached pinned memory for zero-copy CPU->GPU transfers
    thread_local unsigned int* h_R = nullptr;
    thread_local unsigned int* h_Final = nullptr;
    thread_local size_t capMatrix = 0;

    thread_local unsigned int* h_diag = nullptr;
    thread_local size_t capDiag = 0;

    thread_local int* h_info = nullptr;

    if (stream) {
        if (elems > capMatrix) {
            if (h_R) cudaFreeHost(h_R);
            if (h_Final) cudaFreeHost(h_Final);
            capMatrix = capMatrix ? capMatrix : 4096; while (capMatrix < elems) capMatrix <<= 1;
            if (cudaMallocHost(&h_R, capMatrix * sizeof(unsigned int)) != cudaSuccess) stream = nullptr;
            if (cudaMallocHost(&h_Final, capMatrix * sizeof(unsigned int)) != cudaSuccess) stream = nullptr;
        }
        if (N > capDiag) {
            if (h_diag) cudaFreeHost(h_diag);
            capDiag = capDiag ? capDiag : 4096; while (capDiag < (size_t)N) capDiag <<= 1;
            if (cudaMallocHost(&h_diag, capDiag * sizeof(unsigned int)) != cudaSuccess) stream = nullptr;
        }
        if (!h_info) {
            if (cudaMallocHost(&h_info, sizeof(int)) != cudaSuccess) stream = nullptr;
        }
    }

    if (!stream) {
        throw std::runtime_error("Matrix Generation Error: Failed to allocate host pinned memory.");
    }

    // ---------------------------------------------------------
    // 2. Direct Pinned Memory RNG (No redundant CPU vectors)
    // ---------------------------------------------------------
    int pool_size = max(1, N / 100);
    vector<unsigned int> eigen_pool(pool_size);
    if (sparse_eigenvalues) {
        for (int i = 0; i < pool_size; ++i) {
            unsigned int val = (unsigned int)get_rand(MOD);
            if (invertible && val == 0) val = 1u;
            eigen_pool[i] = val;
        }
    }

    for (int i = 0; i < N * N; ++i) {
        h_R[i] = (unsigned int)get_rand(MOD);
    }

    for (int i = 0; i < N; ++i) {
        if (sparse_eigenvalues) {
            h_diag[i] = eigen_pool[get_rand(MOD) % pool_size];
        }
        else {
            unsigned int val = (unsigned int)get_rand(MOD);
            if (invertible && val == 0) val = 1u;
            h_diag[i] = val;
        }
    }

    // ---------------------------------------------------------
    // 3. GPU Grid Configurations
    // ---------------------------------------------------------
    dim3 threads2D(16, 16);
    dim3 blocks2D((N + 15) / 16, (N + 15) / 16);

    int threads1D = 256;
    int blocks1D = (N + threads1D - 1) / threads1D;

    // Tiled configurations specifically for matrixMulModTiledKernel
    dim3 threadsTiled(TILE_SIZE, TILE_SIZE);
    dim3 blocksTiled((N + TILE_SIZE - 1) / TILE_SIZE, (N + TILE_SIZE - 1) / TILE_SIZE);

    cudaError_t err = cudaErrorUnknown;

    // ---------------------------------------------------------
    // 4. Fault-Tolerant Execution Pipeline
    // ---------------------------------------------------------
    for (int attempt = 1; attempt <= GPU_MAX_RETRIES && stream; ++attempt) {
        err = cudaSuccess;

        unsigned int* d_R = nullptr, * d_diag = nullptr, * d_S = nullptr, * d_SD = nullptr;
        unsigned int* d_S_inv = nullptr, * d_Final = nullptr, * d_mults = nullptr, * d_pivot_val = nullptr;
        int* d_pivot_row = nullptr, * d_info = nullptr;

        // Async Allocations
        if (err == cudaSuccess) err = cudaMallocAsync(&d_R, bytes, stream);
        if (err == cudaSuccess) err = cudaMallocAsync(&d_diag, N * sizeof(unsigned int), stream);
        if (err == cudaSuccess) err = cudaMallocAsync(&d_S, bytes, stream);
        if (err == cudaSuccess) err = cudaMallocAsync(&d_SD, bytes, stream);
        if (err == cudaSuccess) err = cudaMallocAsync(&d_S_inv, bytes, stream);
        if (err == cudaSuccess) err = cudaMallocAsync(&d_Final, bytes, stream);

        if (err == cudaSuccess) err = cudaMallocAsync(&d_mults, N * sizeof(unsigned int), stream);
        if (err == cudaSuccess) err = cudaMallocAsync(&d_pivot_row, sizeof(int), stream);
        if (err == cudaSuccess) err = cudaMallocAsync(&d_pivot_val, sizeof(unsigned int), stream);
        if (err == cudaSuccess) err = cudaMallocAsync(&d_info, sizeof(int), stream);

        // State Initialization
        if (err == cudaSuccess) err = cudaMemsetAsync(d_info, 0, sizeof(int), stream);
        if (err == cudaSuccess) err = cudaMemcpyAsync(d_R, h_R, bytes, cudaMemcpyHostToDevice, stream);
        if (err == cudaSuccess) err = cudaMemcpyAsync(d_diag, h_diag, N * sizeof(unsigned int), cudaMemcpyHostToDevice, stream);

        // ENTIRE ALGORITHM QUEUED ASYNCHRONOUSLY
        if (err == cudaSuccess) {

            // Build S and SD simultaneously from R
            build_S_and_SD_kernel << <blocks2D, threads2D, 0, stream >> > (
                d_R, d_diag, d_S, d_SD, N, (unsigned long long)MOD, MOD_magic);

            // Invert d_S natively on the GPU 
            initIdentityKernel << <blocks2D, threads2D, 0, stream >> > (d_S_inv, N);

            for (int p = 0; p < N; ++p) {
                findPivotKernel << <1, 256, 0, stream >> > (
                    d_S, N, N, p, nullptr, p, d_pivot_row, d_pivot_val, d_info);

                updateDetInfoKernel << <1, 1, 0, stream >> > (
                    d_pivot_row, nullptr, p, N, nullptr, d_info,
                    (unsigned long long)MOD, MOD_magic);

                swapRowsKernel<true> << <blocks1D, threads1D, 0, stream >> > (
                    d_S, d_S_inv, N, N, N, p, nullptr, d_pivot_row, d_info);

                normalizePivotRowKernel<true> << <blocks1D, threads1D, 0, stream >> > (
                    d_S, d_S_inv, N, N, N, p, nullptr, p, d_pivot_row,
                    (unsigned long long)MOD, MOD_magic, d_pivot_val, d_info);

                computeMultipliersKernel << <blocks1D, threads1D, 0, stream >> > (
                    d_S, N, N, p, nullptr, p, d_pivot_row,
                    (unsigned long long)MOD, d_mults, true, d_info);

                eliminateRowsKernel<true> << <blocks2D, threads2D, 0, stream >> > (
                    d_S, d_S_inv, N, N, N, p, nullptr, d_pivot_row, d_mults,
                    (unsigned long long)MOD, MOD_magic, d_info);
            }

            // [NEW]: Highly optimized matrix multiplication A = SD * S_inv
            matrixMulModTiledKernel << <blocksTiled, threadsTiled, 0, stream >> > (
                d_SD, d_S_inv, d_Final, N, N, N, (unsigned long long)MOD, MOD_magic);

            err = cudaGetLastError();
        }

        // Retrieve arrays asynchronously
        if (err == cudaSuccess) {
            err = cudaMemcpyAsync(h_info, d_info, sizeof(int), cudaMemcpyDeviceToHost, stream);
            err = cudaMemcpyAsync(h_Final, d_Final, bytes, cudaMemcpyDeviceToHost, stream);
        }

        // Pipelined memory cleanup
        if (d_R) cudaFreeAsync(d_R, stream);
        if (d_diag) cudaFreeAsync(d_diag, stream);
        if (d_S) cudaFreeAsync(d_S, stream);
        if (d_SD) cudaFreeAsync(d_SD, stream);
        if (d_S_inv) cudaFreeAsync(d_S_inv, stream);
        if (d_Final) cudaFreeAsync(d_Final, stream);
        if (d_mults) cudaFreeAsync(d_mults, stream);
        if (d_pivot_row) cudaFreeAsync(d_pivot_row, stream);
        if (d_pivot_val) cudaFreeAsync(d_pivot_val, stream);
        if (d_info) cudaFreeAsync(d_info, stream);

        // ONE SINGLE SYNCHRONIZATION POINT
        cudaError_t syncErr = cudaStreamSynchronize(stream);
        if (err == cudaSuccess) err = syncErr;

        if (err == cudaSuccess) break;

        fprintf(stderr, "[GPU] matrix_generator attempt %d/%d failed: %s.\n",
            attempt, GPU_MAX_RETRIES, cudaGetErrorString(err));

        cudaStreamDestroy(stream);
        stream = nullptr;
        cudaGetLastError(); // Clear sticky state
        if (attempt < GPU_MAX_RETRIES && cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking) != cudaSuccess) {
            stream = nullptr;
        }
    }

    if (err != cudaSuccess) {
        throw std::runtime_error("Matrix Generation Error: GPU Execution Failed.");
    }

    if (*h_info == 1) {
        throw std::invalid_argument("Matrix Generation Error: Generated matrix S is singular (retry with different seed).");
    }

    // ---------------------------------------------------------
    // 5. Convert 1D h_Final to 2D vector
    // ---------------------------------------------------------
    vector<vector<long long>> Out(N, vector<long long>(N));
    for (int i = 0; i < N; ++i) {
        unsigned int* src = h_Final + i * N;
        long long* dst = Out[i].data();
        for (int j = 0; j < N; ++j) {
            dst[j] = (long long)src[j];
        }
    }

    return Out;
}

inline vector<vector<long long>> generate_test_matrix(int N, long long MOD, bool sparse_eigenvalues = false, bool invertible = false) {
    // 1. Thread-Safe RNG: Pre-generate all random numbers sequentially.
    // Memory allocation and a simple 2D sequential loop is incredibly fast 
    // and completely sidesteps any RNG race conditions.
    vector<vector<long long>> R(N, vector<long long>(N));
    vector<long long> diag(N);

    // Pre-generate a small pool for sparse (high-multiplicity) eigenvalues
    int pool_size = N / 100;
	if (pool_size < 1) pool_size = 1;
    vector<long long> eigen_pool(pool_size);
    if (sparse_eigenvalues) {
        for (int i = 0; i < pool_size; ++i) {
            long long val = get_rand(MOD);
            if (invertible && val == 0) val = 1; // Prevent 0 eigenvalue
            eigen_pool[i] = val;
        }
    }

    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            R[i][j] = get_rand(MOD);
        }

        // Choose eigenvalue distribution based on the flag
        if (sparse_eigenvalues) {
            // Pick from the limited pool to guarantee repeating eigenvalues
            diag[i] = eigen_pool[get_rand(MOD) % pool_size];
        }
        else {
            // Dense: practically all distinct
            long long val = get_rand(MOD);
            if (invertible && val == 0) val = 1; // Prevent 0 eigenvalue
            diag[i] = val;
        }
    }

    vector<vector<long long>> L(N, vector<long long>(N, 0));
    vector<vector<long long>> U(N, vector<long long>(N, 0));

    // 2. Fully Parallel Construction (No sequential outer loops!)
    tbb::parallel_for(tbb::blocked_range<int>(0, N), [&](const tbb::blocked_range<int>& r) {
        for (int i = r.begin(); i != r.end(); ++i) {
            L[i][i] = 1; // Unit lower diagonal guarantees det(L) = 1

            for (int j = 0; j < i; ++j) L[i][j] = R[i][j];
            for (int j = i; j < N; ++j) {
                U[i][j] = R[i][j];
                // Guarantee det(U) != 0. (If random hits 0, safely default to 1)
                if (i == j && U[i][i] == 0) U[i][i] = 1;
            }
        }
        });

    // 3. Fully Parallel Matrix Multiplication: S = L * U
    // Optimized: Because L and U are triangular, we only need to loop 'k' up to min(i, j)
    vector<vector<long long>> S(N, vector<long long>(N, 0));
    tbb::parallel_for(tbb::blocked_range<int>(0, N), [&](const tbb::blocked_range<int>& r) {
        for (int i = r.begin(); i != r.end(); ++i) {
            for (int j = 0; j < N; ++j) {
                unsigned long long local_sum = 0;
                int limit = std::min(i, j);
                for (int k = 0; k <= limit; ++k) {
                    local_sum += (unsigned long long)L[i][k] * U[k][j];
                    if (local_sum >> 61) local_sum %= MOD; // Deferred modulo trick
                }
                S[i][j] = local_sum % MOD;
            }
        }
        });

    // 4. Fully Parallel Column Scaling: SD = S * D
    vector<vector<long long>> SD(N, vector<long long>(N, 0));
    tbb::parallel_for(tbb::blocked_range<int>(0, N), [&](const tbb::blocked_range<int>& r) {
        for (int i = r.begin(); i != r.end(); ++i) {
            for (int j = 0; j < N; ++j) {
                SD[i][j] = (S[i][j] * diag[j]) % MOD;
            }
        }
        });

    // 5. Final multiplication
    // Note: Ensure your matrix_inverse() and operator* are also using TBB internally!
    return SD * matrix_inverse(S);
}







namespace PolyMath {
    // Helper to strip leading zeros
    void trim(vector<long long>& p) {
        while (p.size() > 1 && p.back() == 0) p.pop_back();
        if (p.empty()) p.push_back(0);
    }

    // O(N^2) Polynomial Multiplication
    vector<long long> mul(const vector<long long>& A, const vector<long long>& B, long long MOD) {
        if (A.empty() || B.empty()) return { 0 };
        vector<long long> C(A.size() + B.size() - 1, 0);
        for (size_t i = 0; i < A.size(); ++i) {
            for (size_t j = 0; j < B.size(); ++j) {
                C[i + j] = fast_mod(C[i + j] + A[i] * B[j]);
            }
        }
        trim(C);
        return C;
    }

    // O(N^2) Polynomial Long Division (Returns remainder A % B)
    // OPTIMIZATION: B is passed by const ref and assumed trimmed to avoid redundant copies
    vector<long long> mod(vector<long long> A, const vector<long long>& B, long long MOD) {
        trim(A);
        if (B.size() == 1 && B[0] == 0) return { 0 }; // Div by zero fallback
        if (A.size() < B.size()) return A;

        long long inv_lead = inverse(B.back()); // Needs your global inverse()
        for (int i = A.size() - 1; i >= (int)B.size() - 1; --i) {
            if (A[i] == 0) continue;
            long long factor = fast_mod(A[i] * inv_lead);
            for (size_t j = 0; j < B.size() - 1; ++j) {
                long long sub = fast_mod(factor * B[j]);
                int idx = i - B.size() + 1 + j; // Cache index calculation

                // OPTIMIZATION: Fast deferred modulo instead of fast_mod()
                A[idx] = A[idx] - sub + MOD;
                if (A[idx] >= MOD) A[idx] -= MOD;
            }
            A[i] = 0; // Analytically guaranteed
        }
        trim(A);
        return A;
    }

    // O(N^2) Polynomial Long Division (Returns QUOTIENT A / B)
    vector<long long> div(vector<long long> A, const vector<long long>& B, long long MOD) {
        trim(A);
        if (B.size() == 1 && B[0] == 0) return { 0 }; // Div by zero fallback
        if (A.size() < B.size()) return { 0 };

        vector<long long> Q(A.size() - B.size() + 1, 0);
        long long inv_lead = inverse(B.back());

        for (int i = A.size() - 1; i >= (int)B.size() - 1; --i) {
            if (A[i] == 0) continue;
            long long factor = fast_mod(A[i] * inv_lead);

            // Store in quotient
            Q[i - B.size() + 1] = factor;

            for (size_t j = 0; j < B.size() - 1; ++j) {
                long long sub = fast_mod(factor * B[j]);
                int idx = i - B.size() + 1 + j;

                // OPTIMIZATION: Fast deferred modulo
                A[idx] = A[idx] - sub + MOD;
                if (A[idx] >= MOD) A[idx] -= MOD;
            }
            A[i] = 0; // Analytically guaranteed
        }
        trim(Q);
        return Q;
    }

    // O(N^2 * log K) Binary Exponentiation for Polynomials: (base^exp) % P
    vector<long long> pow_mod(vector<long long> base, long long exp, const vector<long long>& P, long long MOD) {
        // OPTIMIZATION: Trim P exactly once rather than inside every mod() call
        vector<long long> P_trimmed = P;
        trim(P_trimmed);

        vector<long long> res = { 1 };
        while (exp > 0) {
            if (exp & 1) res = mod(mul(res, base, MOD), P_trimmed, MOD);
            base = mod(mul(base, base, MOD), P_trimmed, MOD);
            exp >>= 1;
        }
        return res;
    }

    // Euclidean Algorithm for Polynomial GCD
    vector<long long> gcd(vector<long long> A, vector<long long> B, long long MOD) {
        trim(A); trim(B);
        while (!(B.size() == 1 && B[0] == 0)) {
            vector<long long> R = mod(A, B, MOD);
            A = B;
            B = R; // R is naturally trimmed by mod(), so B stays trimmed
        }
        // Normalize so leading coefficient is 1
        if (A.size() > 0 && A.back() != 1) {
            long long inv = inverse(A.back());
            for (long long& x : A) x = fast_mod(x * inv);
        }
        return A;
    }
}

// 1. New Struct and Optimized Hessenberg Reduction (Tracks V with Cache-Friendly Transpose)
struct HessenbergResult {
    vector<vector<long long>> H;
    vector<vector<long long>> V;
};

HessenbergResult reduce_to_hessenberg_with_V(vector<vector<long long>> H, long long MOD) {
    int n = H.size();

    // Maintain V as its transpose (V_T) so column operations become fast row operations
    vector<vector<long long>> V_T(n, vector<long long>(n, 0));
    for (int i = 0; i < n; ++i) V_T[i][i] = 1;

    for (int r = 0; r < n - 2; ++r) {
        int pivot = r + 1;
        while (pivot < n && H[pivot][r] == 0) pivot++;
        if (pivot == n) continue;

        if (pivot != r + 1) {
            swap(H[r + 1], H[pivot]);
            for (int i = 0; i < n; ++i)
                swap(H[i][r + 1], H[i][pivot]);
            swap(V_T[r + 1], V_T[pivot]);
        }

        long long inv = inverse(H[r + 1][r]);
        for (int i = r + 2; i < n; ++i) {
            if (H[i][r] != 0) {
                long long factor = fast_mod(H[i][r] * inv);

                // Row operations on H
                for (int j = r; j < n; ++j) {
                    H[i][j] -= fast_mod(factor * H[r + 1][j]);
                    if (H[i][j] < 0) H[i][j] += MOD;
                }

                // Column operations on H
                for (int j = 0; j < n; ++j) {
                    H[j][r + 1] = fast_mod(H[j][r + 1] + factor * H[j][i]);
                }

                // Column operations on V (Using V_T makes this a cache-friendly horizontal scan)
                for (int j = 0; j < n; ++j) {
                    V_T[r + 1][j] = fast_mod(V_T[r + 1][j] + factor * V_T[i][j]);
                }
            }
        }
    }

    // Transpose V_T back to V to return standard row-major format
    vector<vector<long long>> V(n, vector<long long>(n, 0));
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            V[i][j] = V_T[j][i];
    return { H, V };
}

// 2. Compute the characteristic polynomial of a single unreduced Hessenberg block using Krylov
vector<long long> get_char_poly_unreduced_hessenberg(const vector<vector<long long>>& H, int start, int end, long long MOD) {
    int m = end - start + 1;
    if (m == 1) {
        // Char poly of 1x1 matrix [h] is x - h
        return { fast_mod(MOD - H[start][start]), 1 };
    }

    // Krylov sequence starting with e_1 = [1, 0, ..., 0]^T
    vector<vector<long long>> K(m, vector<long long>(m, 0));
    vector<long long> curr(m, 0);
    curr[0] = 1;

    for (int j = 0; j < m; ++j) {
        for (int i = 0; i < m; ++i) K[i][j] = curr[i];

        vector<long long> next_v(m, 0);
        for (int i = 0; i <= min(m - 1, j + 1); ++i) {
            for (int k = max(0, i - 1); k <= min(m - 1, j); ++k) {
                next_v[i] = fast_mod(next_v[i] + H[start + i][start + k] * curr[k]);
            }
        }
        curr = next_v;
    }

    // Solve K * c = -H^m * e_1
    vector<long long> target(m, 0);
    for (int i = 0; i < m; ++i) target[i] = fast_mod(MOD - curr[i]);

    vector<long long> c(m, 0);
    for (int i = m - 1; i >= 0; --i) {
        unsigned long long sum = target[i];
        for (int j = i + 1; j < m; ++j) {
            // (MOD - K) handles the implicit subtraction: target - (K * c)
            sum += (unsigned long long)(MOD - K[i][j]) * c[j];
            if (sum >> 61) sum = fast_mod(sum); // Defer modulo safely
        }
        sum = fast_mod(sum);
        c[i] = fast_mod(sum * inverse(K[i][i]));
    }

    c.push_back(1); // Explicitly append the leading 1 for x^m
    return c;
}

// 3. Modified Char Poly Wrapper (Accepts pre-reduced H to avoid double-work)
inline vector<long long> get_char_poly_krylov(const vector<vector<long long>>& H, long long MOD) {
    int n = H.size();
    vector<long long> total_poly = { 1 };
    int block_start = 0;

    for (int i = 0; i < n; ++i) {
        if (i == n - 1 || H[i + 1][i] == 0) {
            vector<long long> block_poly = get_char_poly_unreduced_hessenberg(H, block_start, i, MOD);
            total_poly = PolyMath::mul(total_poly, block_poly, MOD);
            block_start = i + 1;
        }
    }
    return total_poly;
}

// 4. Fast O(n^2) Nullspace for Upper Hessenberg Matrices (With Deferred Modulo)
vector<vector<long long>> get_hessenberg_nullspace(const vector<vector<long long>>& H, long long lambda, long long MOD) {
    int n = H.size();
    if (n == 0) return {};

    vector<vector<long long>> M = H;
    for (int i = 0; i < n; ++i) {
        M[i][i] -= lambda;
        if (M[i][i] < 0) M[i][i] += MOD;
    }

    vector<int> pivot_col_to_row(n, -1);
    int row = 0;

    for (int col = 0; col < n && row < n; ++col) {
        int sel = row;

        // Due to Hessenberg structure, non-zeros only exist down to row = col + 1
        int limit = min(n, col + 2);

        while (sel < limit && M[sel][col] == 0) sel++;
        if (sel == limit) continue;

        if (sel != row) swap(M[row], M[sel]);
        pivot_col_to_row[col] = row;

        long long inv = inverse(M[row][col]);
        for (int j = col; j < n; ++j) M[row][j] = fast_mod(M[row][j] * inv);

        // OPTIMIZATION: Bounded elimination. We never have to eliminate rows below col + 1.
        for (int i = row + 1; i < limit; ++i) {
            if (M[i][col] != 0) {
                long long factor = M[i][col];
                for (int j = col + 1; j < n; ++j) {
                    long long sub = fast_mod(factor * M[row][j]);
                    M[i][j] = M[i][j] - sub + MOD;
					if (M[i][j] >= MOD) M[i][j] -= MOD;
                }
                M[i][col] = 0;
            }
        }
        row++;
    }

    vector<vector<long long>> basis;
    for (int free_col = 0; free_col < n; ++free_col) {
        if (pivot_col_to_row[free_col] == -1) {
            vector<long long> vec(n, 0);
            vec[free_col] = 1;

            // Sequential Back-substitution using Deferred Modulo
            for (int c = free_col - 1; c >= 0; --c) {
                int r = pivot_col_to_row[c];
                if (r != -1) {
                    unsigned long long val = 0;
                    for (int j = c + 1; j <= free_col; ++j) {
                        if (vec[j]) {
                            val += (unsigned long long)M[r][j] * vec[j];
                            if (val >> 61) val = fast_mod(val);
                        }
                    }
                    vec[c] = MOD - fast_mod(val);
                    if (vec[c] >= MOD) vec[c] -= MOD;
                }
            }
            basis.push_back(vec);
        }
    }
    return basis;
}

// Internal recursive root finder
void cz_split(const vector<long long>& poly, vector<long long>& roots, long long MOD) {
    if (poly.size() == 2) {
        // Degree 1 polynomial: c_1 * x + c_0 = 0 => x = -c_0 / c_1
        long long root = (MOD - poly[0]);
		if (root >= MOD) root -= MOD;
        long long inv_c1 = inverse(poly[1]);
        roots.push_back(fast_mod(root * inv_c1));
        return;
    }
    if (poly.size() <= 1) return;

    // Pick a random polynomial a(x) of degree < deg(poly)
    vector<long long> a = { get_rand(MOD), 1 }; // a(x) = x + c

    // Compute d(x) = gcd(a(x)^((p-1)/2) - 1, poly(x))
    vector<long long> a_pow = PolyMath::pow_mod(a, (MOD - 1) >> 1, poly, MOD);
    a_pow[0] = (a_pow[0] - 1 + MOD); // Subtract 1
	if (a_pow[0] >= MOD) a_pow[0] -= MOD;

    vector<long long> d = PolyMath::gcd(a_pow, poly, MOD);

    // If it successfully split the polynomial into non-trivial factors, recurse
    if (d.size() > 1 && d.size() < poly.size()) {
        cz_split(d, roots, MOD);

        // BUG FIX: Use exact division (div) instead of modulo (mod)
        cz_split(PolyMath::div(poly, d, MOD), roots, MOD);
    }
    else {
        // Failed to split (50% chance). Try again in the next stack frame.
        cz_split(poly, roots, MOD);
    }
}

// --- The New Optimal Root Finder ---
vector<long long> find_roots_Fp(const vector<long long>& poly, long long MOD) {
    vector<long long> p = poly;
    PolyMath::trim(p);
    if (p.size() <= 1) return {};

    // 1. Compute x^p (mod P) to isolate distinct roots
    vector<long long> X = { 0, 1 }; // The polynomial f(x) = x
    vector<long long> x_pow_p = PolyMath::pow_mod(X, MOD, p, MOD);

    // 2. Subtract x: (x^p - x) mod P
    if (x_pow_p.size() < 2) x_pow_p.resize(2, 0);
    x_pow_p[1] = x_pow_p[1] - 1 + MOD; // x term
	if (x_pow_p[1] >= MOD) x_pow_p[1] -= MOD;
    PolyMath::trim(x_pow_p);

    // 3. g(x) = gcd(x^p - x, P(x)). This polynomial contains only the distinct linear factors.
    vector<long long> g = PolyMath::gcd(x_pow_p, p, MOD);

    // 4. Split g(x) using Cantor-Zassenhaus
    vector<long long> roots;
    cz_split(g, roots, MOD);
    return roots;
}

// 5. Updated Main Wrapper (Now with Lock-Free TBB Parallelization)
void matrix_diagonalize_krylov(const vector<vector<long long>>& A, vector<vector<long long>>& S, vector<vector<long long>>& D, long long MOD) {
    int n = A.size();
    S.assign(n, vector<long long>(n, 0));
    D.assign(n, vector<long long>(n, 0));

    // Phase 1: Reduce to Hessenberg (O(n^3))
    HessenbergResult hess = reduce_to_hessenberg_with_V(A, MOD);

    // Phase 2: Get characteristic polynomial from reduced H (O(n^3))
    vector<long long> poly = get_char_poly_krylov(hess.H, MOD);

    // Phase 3: Find eigenvalues
    vector<long long> roots = find_roots_Fp(poly, MOD);

    // Phase 4: Find Eigenvectors of H and map back to A in PARALLEL
    std::atomic<int> col_idx{ 0 };

    tbb::parallel_for(tbb::blocked_range<size_t>(0, roots.size()),
        [&](const tbb::blocked_range<size_t>& r) {
            for (size_t i = r.begin(); i != r.end(); ++i) {
                // Early exit: Stop if the matrix is fully populated
                if (col_idx.load(std::memory_order_relaxed) >= n) return;

                long long lambda = roots[i];

                // O(n^2) nullspace extraction
                vector<vector<long long>> H_basis = get_hessenberg_nullspace(hess.H, lambda, MOD);

                for (const auto& y : H_basis) {
                    // 1. Atomically claim our column index BEFORE doing the math
                    // This entirely eliminates the need for std::mutex.
                    int current_col = col_idx.fetch_add(1, std::memory_order_relaxed);
                    
                    if (current_col >= n) return; // Over-allocated, stop work

                    // 2. Do the O(n^2) back-substitution directly into the matrix S
                    for (int r_idx = 0; r_idx < n; ++r_idx) {
                        
                        // 3. Use 128-bit integer to avoid inner-loop modulo branching 
                        // (Requires 64-bit GCC/Clang). If on 32-bit MSVC, revert to your original sum >> 61 logic.
                        long long sum = 0; 
                        
                        for (int c_idx = 0; c_idx < n; ++c_idx) {
                            if (y[c_idx]) {
                                sum += (long long)hess.V[r_idx][c_idx] * y[c_idx];
                                if (sum >> 61) sum = fast_mod(sum);
                            }
                        }
                        
                        // Modulo happens exactly once per row instead of randomly inside the loop
                        S[r_idx][current_col] = fast_mod(sum);
                    }
                    
                    // Safely write the eigenvalue to the diagonal
                    D[current_col][current_col] = lambda;
                }
            }
        });
}

// Finds roots of P(x) that belong to the set of candidates (seed2 * omega)
// Time Complexity: O(N^2 * log d + N^2 * log MOD)
vector<long long> find_shifted_candidate_roots(const vector<long long>& poly, long long d, long long seed2, long long MOD) {
    vector<long long> p = poly;
    PolyMath::trim(p);
    if (p.size() <= 1) return {};

    // 1. Calculate A = seed2^d
    long long A = power(seed2, d);

    // 2. Compute x^d mod P(x) in O(N^2 log d)
    vector<long long> X = { 0, 1 };
    vector<long long> x_pow_d = PolyMath::pow_mod(X, d, p, MOD);

    // 3. Subtract A to form (x^d - A) mod P(x)
    if (x_pow_d.empty()) x_pow_d.push_back(0);
    x_pow_d[0] = (x_pow_d[0] - A + MOD);
	if (x_pow_d[0] >= MOD) x_pow_d[0] -= MOD;
    PolyMath::trim(x_pow_d);

    // 4. g(x) = gcd(x^d - A, P(x)). 
    // This instantly filters out any eigenvalues that don't match your seed2 * omega structure!
    vector<long long> g = PolyMath::gcd(x_pow_d, p, MOD);

    // 5. Extract the exact numbers from g(x) using Cantor-Zassenhaus
    vector<long long> exact_roots;
    cz_split(g, exact_roots, MOD);

    return exact_roots;
}

//// 5. Updated Main Wrapper (Sequential Version)
//void matrix_diagonalize_krylov(const vector<vector<long long>>& A, vector<vector<long long>>& S, vector<vector<long long>>& D, long long MOD) {
//    int n = A.size();
//    S.assign(n, vector<long long>(n, 0));
//    D.assign(n, vector<long long>(n, 0));
//
//    // Phase 1: Reduce to Hessenberg (O(n^3))
//    HessenbergResult hess = reduce_to_hessenberg_with_V(A, MOD);
//
//    // Phase 2: Get characteristic polynomial from reduced H (O(n^3))
//    vector<long long> poly = get_char_poly_krylov(hess.H, MOD);
//
//    // Phase 3: Find eigenvalues
//    vector<long long> roots = find_roots_Fp(poly, MOD);
//
//    // Phase 4: Find Eigenvectors of H and map back to A sequentially
//    int col_idx = 0;
//
//    for (size_t i = 0; i < roots.size(); ++i) {
//        // Early exit: Stop if the matrix is fully populated
//        if (col_idx >= n) break;
//
//        long long lambda = roots[i];
//
//        // O(n^2) nullspace extraction
//        vector<vector<long long>> H_basis = get_hessenberg_nullspace(hess.H, lambda, MOD);
//
//        for (const auto& y : H_basis) {
//            // 1. Claim our column index
//            int current_col = col_idx++;
//
//            if (current_col >= n) break; // Over-allocated, stop work
//
//            // 2. Do the O(n^2) back-substitution directly into the matrix S
//            for (int r_idx = 0; r_idx < n; ++r_idx) {
//
//                // 3. Use 128-bit integer to avoid inner-loop modulo branching 
//                // (Requires 64-bit GCC/Clang). If on 32-bit MSVC, revert to your original sum >> 61 logic.
//                long long sum = 0;
//
//                for (int c_idx = 0; c_idx < n; ++c_idx) {
//                    if (y[c_idx]) {
//                        sum += (long long)hess.V[r_idx][c_idx] * y[c_idx];
//                        if (sum >> 61) sum %= MOD;
//                    }
//                }
//
//                // Modulo happens exactly once per row instead of randomly inside the loop
//                S[r_idx][current_col] = (long long)(sum % MOD);
//            }
//
//            // Safely write the eigenvalue to the diagonal
//            D[current_col][current_col] = lambda;
//        }
//
//        // Break outer loop if matrix is filled during inner loop iterations
//        if (col_idx >= n) break;
//    }
//}









inline void matrix_diagonalize_henry(vector<vector<long long>> A, vector<vector<long long>>& S, vector<vector<long long>>& D, bool Orth) {
    int n = (int)A.size();
    S.assign(n, vector<long long>(n, 0));
    D.assign(n, vector<long long>(n, 0));

    vector<vector<long long>> AP_1 = matrix_power_gpu(A, MOD - 1);
    vector<vector<long long>> ZN1 = Null_Space_gpu(AP_1 - I_n(n), Orth);
    int eigvec_count = ZN1.empty() ? 0 : (int)ZN1[0].size();
    if (eigvec_count > 0)
        for (int j = 0; j < n; ++j)
            copy(ZN1[j].begin(), ZN1[j].end(), S[j].begin());
    vector<vector<long long>> ZN2 = Null_Space_gpu(AP_1, Orth);
    if (!ZN2.empty())
        for (int j = 0; j < n; ++j)
            copy(ZN2[j].begin(), ZN2[j].end(), S[j].begin() + eigvec_count);

    vector<vector<long long>> New_A(eigvec_count, vector<long long>(eigvec_count, 0));
    if (eigvec_count > 0 && eigvec_count < n) {
        vector<vector<long long>> S_inv = matrix_inverse_gpu(S);
        vector<vector<long long>> AS_left(n, vector<long long>(eigvec_count, 0));

        tbb::parallel_for(tbb::blocked_range<int>(0, n),
            [&](const tbb::blocked_range<int>& r) {
                for (int i = r.begin(); i != r.end(); ++i) {
                    for (int j = 0; j < eigvec_count; ++j) {
                        long long sum = 0;
                        for (int k = 0; k < n; ++k)
                            sum = (sum + A[i][k] * S[k][j]) % MOD;
                        AS_left[i][j] = sum;
                    }
                }
            });
        tbb::parallel_for(tbb::blocked_range<int>(0, eigvec_count),
            [&](const tbb::blocked_range<int>& r) {
                for (int i = r.begin(); i != r.end(); ++i) {
                    for (int j = 0; j < eigvec_count; ++j) {
                        long long sum = 0;
                        for (int k = 0; k < n; ++k)
                            sum = (sum + S_inv[i][k] * AS_left[k][j]) % MOD;
                        New_A[i][j] = sum;
                    }
                }
            });
    }
    else if (eigvec_count == n) {
        New_A = A;
    }

    n = eigvec_count;
    vector<vector<long long>> Ss = I_n(n);
    vector<vector<vector<long long>>> M;
    M.push_back(New_A);
    vector<long long> FE(1, 1);
    long long powC = MOD - 1;

    int mat_i = 0;

    for (int pi = 0; pi < MOD_decompose.size(); ++pi) {
        int start_mat_i = mat_i;
        int mati_upperbound = (int)M.size();

        vector<int> stp_offsets(mati_upperbound - start_mat_i, 0);
        int current_stp = 0;
        for (int k = start_mat_i; k < mati_upperbound; ++k) {
            stp_offsets[k - start_mat_i] = current_stp;
            current_stp += M[k].size();
        }

        // Struct to hold results from each parallel block locally
        struct BlockResult {
            vector<vector<vector<long long>>> new_matrices;
            vector<long long> new_FEs;
        };
        vector<BlockResult> block_results(mati_upperbound - start_mat_i);
        powC /= MOD_decompose[pi];
        vector<vector<long long>> ST(n, vector<long long>(n, 0));
        tbb::parallel_for(tbb::blocked_range<int>(start_mat_i, mati_upperbound),
            [&](const tbb::blocked_range<int>& r) {
                for (int m_idx = r.begin(); m_idx != r.end(); ++m_idx) {

                    int local_stp = stp_offsets[m_idx - start_mat_i];
                    auto& local_result = block_results[m_idx - start_mat_i];

                    int N = M[m_idx].size();
                    if (N >= 1 && N <= 4) {
                        vector<vector<long long>> D, S;
                        if (N == 1) {
                            D = { { M[m_idx][0][0] } };
                            S = { { 1 } };
                        }
                        else if (N == 2)
                            matrix_diagonalize_2x2(M[m_idx], S, D);
                        else if (N == 3)
                            matrix_diagonalize_3x3(M[m_idx], S, D);
                        else if (N == 4)
                            matrix_diagonalize_4x4(M[m_idx], S, D);
                        for (int r = 0; r < N; ++r) {
                            local_result.new_matrices.push_back({ {D[r][r]} });
                            local_result.new_FEs.push_back(D[r][r]);
                            for (int c = 0; c < N; ++c)
                                ST[local_stp + r][local_stp + c] = S[r][c];
                        }
                        continue;
                    }

                    int m_size = M[m_idx].size();
                    int roots_size = ones_roots[MOD_decompose[pi]].size();
                    int current_col = 0;

                    vector<vector<long long>> PM = matrix_power_gpu(M[m_idx], powC);
                    vector<vector<long long>> St(m_size, vector<long long>(m_size, 0));
                    vector<int> eigspace_dim;

                    long long seed = fast_mod(seeds[FE[m_idx]] * inverse(MOD_decompose[pi]));
                    long long seed2 = power(primitive, seed);

                    struct RootResult {
                        long long candidate;
                        vector<vector<long long>> ZN;
                    };
                    vector<RootResult> valid_roots;

                    std::mutex roots_mtx;
                    atomic<int> local_eigvec_count{ 0 };
                    if (roots_size <= 7) {
                        tbb::parallel_for(tbb::blocked_range<int>(0, roots_size),
                            [&](const tbb::blocked_range<int>& inner_r) {
                                for (int i = inner_r.begin(); i != inner_r.end(); ++i) {
                                    if (local_eigvec_count.load(std::memory_order_relaxed) >= m_size) return;

                                    long long candidate = fast_mod(seed2 * ones_roots[MOD_decompose[pi]][i]);
                                    vector<vector<long long>> query = PM;
                                    for (int j = 0; j < query.size(); ++j) {
                                        query[j][j] -= candidate;
                                        if (query[j][j] < 0) query[j][j] += MOD;
                                    }

                                    vector<vector<long long>> ZN = query.size() > 100 ? Null_Space_gpu(query, Orth) : Null_Space(query, Orth);

                                    if (!ZN.empty()) {
                                        std::lock_guard<std::mutex> lock(roots_mtx);
                                        if (local_eigvec_count.load(std::memory_order_relaxed) >= m_size) return;
                                        valid_roots.push_back({ candidate, ZN });
                                        local_eigvec_count.fetch_add(ZN[0].size(), std::memory_order_relaxed);
                                    }
                                }
                            });
                    }
                    else {
                        HessenbergResult hess_PM = reduce_to_hessenberg_with_V(PM, MOD);
                        vector<long long> fp_roots = find_shifted_candidate_roots(get_char_poly_krylov(hess_PM.H, MOD), roots_size, seed2, MOD);

                        tbb::parallel_for(tbb::blocked_range<size_t>(0, fp_roots.size()),
                            [&](const tbb::blocked_range<size_t>& inner_r) {
                                for (size_t i = inner_r.begin(); i != inner_r.end(); ++i) {
                                    // Early exit: Stop if other threads already found the full basis
                                    if (local_eigvec_count.load(std::memory_order_relaxed) >= m_size) return;

                                    long long candidate = fp_roots[i];

                                    // O(n^2) nullspace extraction on the upper Hessenberg matrix
                                    vector<vector<long long>> H_basis = get_hessenberg_nullspace(hess_PM.H, candidate, MOD);

                                    if (!H_basis.empty()) {
                                        int k = H_basis.size();
                                        vector<vector<long long>> ZN = hess_PM.V * matrix_transpose_tiled(H_basis);
                                        std::lock_guard<std::mutex> lock(roots_mtx);
                                        if (local_eigvec_count.load(std::memory_order_relaxed) >= m_size) return;
                                        valid_roots.push_back({ candidate, std::move(ZN) });
                                        local_eigvec_count.fetch_add(k, std::memory_order_relaxed);
                                    }
                                }
                            });
                    }

                    for (auto& root : valid_roots) {
                        if (current_col >= m_size) break;

                        local_result.new_FEs.push_back(root.candidate);
                        eigspace_dim.push_back((int)root.ZN[0].size());

                        for (int j = 0; j < root.ZN.size(); ++j)
                            copy(root.ZN[j].begin(), root.ZN[j].end(), St[j].begin() + current_col);
                        current_col += root.ZN[0].size();
                    }

                    vector<vector<long long>> mt = St.size() > 100 ? matrix_inverse_gpu(St) * (M[m_idx] * St) : matrix_inverse(St) * (M[m_idx] * St);
                    for (int i = 0; i < St.size(); ++i)
                        copy(St[i].begin(), St[i].end(), ST[i + local_stp].begin() + local_stp);
                    matrix_chop(local_result.new_matrices, mt, eigspace_dim);
                }
            });

        mat_i = mati_upperbound;
        for (const auto& res : block_results) {
            for (const auto& mat : res.new_matrices) M.push_back(mat);
            for (auto fe : res.new_FEs) FE.push_back(fe);
        }
        Ss = Ss * ST; // update S sequentially
    }
    for (int Di = 0; mat_i < M.size(); ++mat_i)
        for (int i = 0; i < M[mat_i].size(); ++i, ++Di)
            D[Di][Di] = M[mat_i][i][i];
    vector<vector<long long>> St_final = I_n((int)S.size());
    for (int i = 0; i < Ss.size(); ++i)
        copy(Ss[i].begin(), Ss[i].end(), St_final[i].begin());

    S = S * St_final;
}

inline void matrix_diagonalize_henry_naive(vector<vector<long long>> A, vector<vector<long long>>& S, vector<vector<long long>>& D, bool Orth) {
    int n = (int)A.size();
    S.assign(n, vector<long long>(n, 0));
    D.assign(n, vector<long long>(n, 0));

    vector<vector<long long>> AP_1 = matrix_power(A, MOD - 1);
    vector<vector<long long>> ZN1 = Null_Space(AP_1 - I_n(n), Orth);
    int eigvec_count = ZN1.empty() ? 0 : (int)ZN1[0].size();
    if (eigvec_count > 0)
        for (int j = 0; j < n; ++j)
            copy(ZN1[j].begin(), ZN1[j].end(), S[j].begin());
    vector<vector<long long>> ZN2 = Null_Space(AP_1, Orth);
    if (!ZN2.empty())
        for (int j = 0; j < n; ++j)
            copy(ZN2[j].begin(), ZN2[j].end(), S[j].begin() + eigvec_count);

    vector<vector<long long>> New_A(eigvec_count, vector<long long>(eigvec_count, 0));
    if (eigvec_count > 0 && eigvec_count < n) {
        vector<vector<long long>> S_inv = matrix_inverse(S);
        vector<vector<long long>> AS_left(n, vector<long long>(eigvec_count, 0));

        tbb::parallel_for(tbb::blocked_range<int>(0, n),
            [&](const tbb::blocked_range<int>& r) {
                for (int i = r.begin(); i != r.end(); ++i) {
                    for (int j = 0; j < eigvec_count; ++j) {
                        long long sum = 0;
                        for (int k = 0; k < n; ++k)
                            sum = (sum + A[i][k] * S[k][j]) % MOD;
                        AS_left[i][j] = sum;
                    }
                }
            });
        tbb::parallel_for(tbb::blocked_range<int>(0, eigvec_count),
            [&](const tbb::blocked_range<int>& r) {
                for (int i = r.begin(); i != r.end(); ++i) {
                    for (int j = 0; j < eigvec_count; ++j) {
                        long long sum = 0;
                        for (int k = 0; k < n; ++k)
                            sum = (sum + S_inv[i][k] * AS_left[k][j]) % MOD;
                        New_A[i][j] = sum;
                    }
                }
            });
    }
    else if (eigvec_count == n) {
        New_A = A;
    }

    n = eigvec_count;
    vector<vector<long long>> Ss = I_n(n);
    vector<vector<vector<long long>>> M;
    M.push_back(New_A);
    vector<long long> FE(1, 1);
    long long powC = MOD - 1;

    int mat_i = 0; // Initialize global queue iterator

    for (int pi = 0; pi < MOD_decompose.size(); ++pi) {
        int start_mat_i = mat_i;
        int mati_upperbound = (int)M.size();

        // 1. Pre-calculate 'stp' offsets
        vector<int> stp_offsets(mati_upperbound - start_mat_i, 0);
        int current_stp = 0;
        for (int k = start_mat_i; k < mati_upperbound; ++k) {
            stp_offsets[k - start_mat_i] = current_stp;
            current_stp += M[k].size();
        }

        // Struct to hold results from each parallel block locally
        struct BlockResult {
            vector<vector<vector<long long>>> new_matrices;
            vector<long long> new_FEs;
        };
        vector<BlockResult> block_results(mati_upperbound - start_mat_i);
        powC /= MOD_decompose[pi];
        vector<vector<long long>> ST(n, vector<long long>(n, 0));
        tbb::parallel_for(tbb::blocked_range<int>(start_mat_i, mati_upperbound),
            [&](const tbb::blocked_range<int>& r) {
                for (int m_idx = r.begin(); m_idx != r.end(); ++m_idx) {

                    int local_stp = stp_offsets[m_idx - start_mat_i];
                    auto& local_result = block_results[m_idx - start_mat_i];

                    int N = M[m_idx].size();
                    if (N >= 1 && N <= 4) {
                        vector<vector<long long>> D, S;
                        if (N == 1) {
                            D = { { M[m_idx][0][0] } };
                            S = { { 1 } };
                        }
                        else if (N == 2)
                            matrix_diagonalize_2x2(M[m_idx], S, D);
                        else if (N == 3)
                            matrix_diagonalize_3x3(M[m_idx], S, D);
                        else if (N == 4)
                            matrix_diagonalize_4x4(M[m_idx], S, D);
                        for (int r = 0; r < N; ++r) {
                            local_result.new_matrices.push_back({ {D[r][r]} });
                            local_result.new_FEs.push_back(D[r][r]);
                            for (int c = 0; c < N; ++c)
                                ST[local_stp + r][local_stp + c] = S[r][c];
                        }
                        continue;
                    }

                    int m_size = M[m_idx].size();
                    int roots_size = ones_roots[MOD_decompose[pi]].size();

                    if (roots_size > 5) {
                        vector<vector<long long>> D, S;
                        matrix_diagonalize_krylov(M[m_idx], S, D, MOD);

                        for (int r = 0; r < N; ++r) {
                            local_result.new_matrices.push_back({ {D[r][r]} });
                            local_result.new_FEs.push_back(D[r][r]);
                            for (int c = 0; c < N; ++c) {
                                ST[local_stp + r][local_stp + c] = S[r][c];
                            }
                        }
                        continue;
                    }


                    vector<vector<long long>> PM = matrix_power(M[m_idx], powC);
                    vector<vector<long long>> St(m_size, vector<long long>(m_size, 0));
                    vector<int> eigspace_dim;
                    int current_col = 0;
                    //int local_eigvec_count = 0;

                    long long seed = seeds[FE[m_idx]] * inverse(MOD_decompose[pi]) % MOD;
                    long long seed2 = power(primitive, seed);

                    struct RootResult {
                        long long candidate;
                        vector<vector<long long>> ZN;
                    };
                    vector<RootResult> valid_roots;

                    std::mutex roots_mtx;
                    atomic<int> local_eigvec_count{ 0 };

                    tbb::parallel_for(tbb::blocked_range<int>(0, roots_size),
                        [&](const tbb::blocked_range<int>& inner_r) {
                            for (int i = inner_r.begin(); i != inner_r.end(); ++i) {
                                if (local_eigvec_count.load(std::memory_order_relaxed) >= m_size) return;

                                long long candidate = seed2 * ones_roots[MOD_decompose[pi]][i] % MOD;
                                vector<vector<long long>> query = PM;
                                for (int j = 0; j < query.size(); ++j) {
                                    query[j][j] -= candidate;
                                    if (query[j][j] < 0) query[j][j] += MOD;
                                }

                                vector<vector<long long>> ZN = Null_Space(query, Orth);

                                if (!ZN.empty()) {
                                    std::lock_guard<std::mutex> lock(roots_mtx);
                                    if (local_eigvec_count.load(std::memory_order_relaxed) >= m_size) return;
                                    valid_roots.push_back({ candidate, ZN });
                                    local_eigvec_count.fetch_add(ZN[0].size(), std::memory_order_relaxed);
                                }
                            }
                        });

                    for (auto& root : valid_roots) {
                        if (current_col >= m_size) break;

                        local_result.new_FEs.push_back(root.candidate);
                        eigspace_dim.push_back((int)root.ZN[0].size());

                        for (int j = 0; j < root.ZN.size(); ++j)
                            copy(root.ZN[j].begin(), root.ZN[j].end(), St[j].begin() + current_col);
                        current_col += root.ZN[0].size();
                    }
                    //printf("%d", (int)eigspace_dim.size());

                    vector<vector<long long>> mt = matrix_inverse(St) * M[m_idx] * St;
                    for (int i = 0; i < St.size(); ++i)
                        copy(St[i].begin(), St[i].end(), ST[i + local_stp].begin() + local_stp);
                    matrix_chop(local_result.new_matrices, mt, eigspace_dim);
                }
            }); // END OF tbb::parallel_for

        mat_i = mati_upperbound; // Advance queue iterator to new elements
        for (const auto& res : block_results) {
            for (const auto& mat : res.new_matrices) M.push_back(mat);
            for (auto fe : res.new_FEs) FE.push_back(fe);
        }
        Ss = Ss * ST; // update S sequentially
    }
    for (int Di = 0; mat_i < M.size(); ++mat_i)
        for (int i = 0; i < M[mat_i].size(); ++i, ++Di)
            D[Di][Di] = M[mat_i][i][i];
    vector<vector<long long>> St_final = I_n((int)S.size());
    for (int i = 0; i < Ss.size(); ++i)
        copy(Ss[i].begin(), Ss[i].end(), St_final[i].begin());

    S = S * St_final;
}
















// --- Experiment B: Full Traditional vs Full Proposed Algorithm ---
inline void EX_B() {
    // 1. Create a dynamic filename based on the MOD value
    std::string filename = "experiment_B_results_" + std::to_string(MOD) + ".txt";
    std::ofstream outfile(filename);
    if (!outfile.is_open()) {
        printf("Error: Could not open %s for writing.\n", filename.c_str());
        return;
    }

    // Helper lambda to print to both console and file simultaneously
    auto print_and_write = [&](const std::string& text) {
        printf("%s", text.c_str());
        outfile << text;
        };

    print_and_write("Initializing inverse cache for field F_p...\n");
    for (long long i = 1; i < MOD; ++i)
        inverse(i);
    print_and_write("Cache initialized.\n\n");

    //vector<int> N_values = { 32, 64, 128, 256, 512, 1024, 2048, 4096, 8192 };
    //vector<int> N_values = { 512, 1024, 2048, 4096, 8192 };
    vector<int> N_values;
    for (int i = 1; i < 10; ++i)
        N_values.push_back(i * 300);

    print_and_write("=========================================================================================================\n");
    // Dynamically insert the MOD value using std::to_string
    print_and_write("Experiment B: Full Krylov Diagonalization vs Proposed Algorithm (" + std::to_string(MOD) + ")\n");
    print_and_write("=========================================================================================================\n");
    print_and_write("N\tTrials\tTrad Time (s)\tTrad Exp (x)\tProp Time (s)\tProp Exp (x)\tSpeedup\n");
    print_and_write("---------------------------------------------------------------------------------------------------------\n");

    int prev_N = 0;
    double prev_avg_krylov = 0.0;
    double prev_avg_henry = 0.0;

    for (int N : N_values) {
        int num_trials = (N <= 2000) ? 10 : 5;

        double total_time_krylov = 0.0;
        double total_time_henry = 0.0;

        // Ensure both algorithms have fresh output matrices
        std::vector<std::vector<long long>> S_krylov, D_krylov;
        std::vector<std::vector<long long>> S_henry, D_henry;

        for (int trial = 0; trial < num_trials; ++trial) {
            printf("G");
            std::vector<std::vector<long long>> A = generate_test_matrix_gpu(N, MOD, false, false);

            // --- Time the Full Traditional Baseline ---
            printf("K");
            auto start_krylov = std::chrono::high_resolution_clock::now();
            matrix_diagonalize_krylov(A, S_krylov, D_krylov, MOD);
            auto end_krylov = std::chrono::high_resolution_clock::now();

            if (A * S_krylov != S_krylov * D_krylov) {
                printf("Krylov Diagonalization Error: A*S != S*D\n");
                exit(1);
            }
			if (matrix_rank(S_krylov) != N) {
				printf("Krylov Diagonalization Error: S is not full rank\n");
				exit(1);
			}

            std::chrono::duration<double> duration_krylov = end_krylov - start_krylov;
            total_time_krylov += duration_krylov.count();

            // --- Time the Proposed Algorithm ---
            printf("H");
            auto start_henry = std::chrono::high_resolution_clock::now();
            matrix_diagonalize_henry(A, S_henry, D_henry, false);
            auto end_henry = std::chrono::high_resolution_clock::now();

            if (A * S_henry != S_henry * D_henry) {
                printf("Henry Diagonalization Error: A*S != S*D\n");
                exit(1);
            }
            if (matrix_rank(S_henry) != N) {
                printf("Henry Diagonalization Error: S is not full rank\n");
                exit(1);
            }

            std::chrono::duration<double> duration_henry = end_henry - start_henry;
            total_time_henry += duration_henry.count();
        }
		printf("\n");

        double avg_krylov = total_time_krylov / num_trials;
        double avg_henry = total_time_henry / num_trials;
        double speedup = avg_krylov / avg_henry;

        // 2. Format the numbers safely into a buffer to retain your exact formatting
        char buffer[256];

        if (prev_N > 0 && prev_avg_krylov > 0.0 && prev_avg_henry > 0.0) {
            // Calculate exponents
            double exp_krylov = std::log(avg_krylov / prev_avg_krylov) / std::log((double)N / prev_N);
            double exp_henry = std::log(avg_henry / prev_avg_henry) / std::log((double)N / prev_N);

            snprintf(buffer, sizeof(buffer), "%d\t%d\t%lf\t%lf\t%lf\t%lf\t%.2fx\n",
                N, num_trials, avg_krylov, exp_krylov, avg_henry, exp_henry, speedup);
        }
        else {
            // First run, no previous data
            snprintf(buffer, sizeof(buffer), "%d\t%d\t%lf\tN/A\t\t%lf\tN/A\t\t%.2fx\n",
                N, num_trials, avg_krylov, avg_henry, speedup);
        }

        // 3. Send formatted buffer to both console and file
        print_and_write(buffer);

        // Store current values for the next iteration
        prev_N = N;
        prev_avg_krylov = avg_krylov;
        prev_avg_henry = avg_henry;
    }

    print_and_write("=========================================================================================================\n");

    // 4. Close the file and notify the user using the dynamic filename
    outfile.close();
    printf("Results successfully saved to '%s'\n", filename.c_str());
}

// --- Experiment C: Parallel Scaling Evaluation (O(I(n)) Proof) ---
inline void EX_C() {
    // 1. Create a dynamic filename based on the MOD value
    std::string filename = "experiment_C_results_" + std::to_string(MOD) + ".txt";
    std::ofstream outfile(filename);
    if (!outfile.is_open()) {
        printf("Error: Could not open %s for writing.\n", filename.c_str());
        return;
    }

    // Helper lambda to print to both console and file simultaneously
    auto print_and_write = [&](const std::string& text) {
        printf("%s", text.c_str());
        outfile << text;
        };

    print_and_write("Initializing inverse cache for field F_p...\n");
    for (long long i = 1; i < MOD; ++i)
        inverse(i);
    print_and_write("Cache initialized.\n\n");

    // This array can now hold ANY arbitrary sequence of N values
    //vector<int> N_values = { 32, 64, 128, 256, 512, 1024, 2048, 4096 };
    vector<int> N_values;
    for (int i = 0; i < 10; ++i)
        N_values.push_back((i + 1) * 300);

    print_and_write("=========================================================================================================\n");
    // Dynamically insert the MOD value using std::to_string
    print_and_write("Experiment C: Parallel Diagonalization vs Parallel Inversion Scaling (" + std::to_string(MOD) + ")\n");
    print_and_write("=========================================================================================================\n");
    print_and_write("N\tTrials\tInversion (s)\tInv Exp (x)\tDiag Total (s)\tDiag Exp (x)\tRatio (Diag/Inv)\n");
    print_and_write("---------------------------------------------------------------------------------------------------------\n");

    double prev_inv_time = -1.0;
    double prev_diag_time = -1.0;
    int prev_N = -1; // Added to track the previous matrix dimension

    for (int N : N_values) {
        // Fewer trials for very large matrices
        int num_trials = (N <= 2000) ? 10 : 5;

        double total_time_inv = 0.0;
        double total_time_diag = 0.0;

        vector<vector<long long>> S_out, D_out;

        for (int trial = 0; trial < num_trials; ++trial) {
            vector<vector<long long>> A = generate_test_matrix_gpu(N, MOD, false, true);

            // --- Time Parallel Matrix Inversion I(n) ---
            auto start_inv = std::chrono::high_resolution_clock::now();
            vector<vector<long long>> A_inv = matrix_inverse(A);
            auto end_inv = std::chrono::high_resolution_clock::now();

            std::chrono::duration<double> duration_inv = end_inv - start_inv;
            total_time_inv += duration_inv.count();

            // --- Time Parallel Proposed Diagonalization ---
            auto start_diag = std::chrono::high_resolution_clock::now();
            matrix_diagonalize_henry(A, S_out, D_out, false);
            auto end_diag = std::chrono::high_resolution_clock::now();

            std::chrono::duration<double> duration_diag = end_diag - start_diag;
            total_time_diag += duration_diag.count();
        }

        double avg_inv = total_time_inv / num_trials;
        double avg_diag = total_time_diag / num_trials;

        // Calculate empirical exponents dynamically using the general formula
        double exp_inv = 0.0;
        double exp_diag = 0.0;

        if (prev_inv_time > 0.0 && prev_N > 0) {
            double n_ratio = (double)N / prev_N;
            // x = ln(T_new / T_old) / ln(N_new / N_old)
            exp_inv = log(avg_inv / prev_inv_time) / log(n_ratio);
            exp_diag = log(avg_diag / prev_diag_time) / log(n_ratio);
        }

        double ratio = avg_diag / avg_inv;

        // 2. Format the numbers safely into a buffer
        char buffer[256];
        if (prev_inv_time < 0.0) {
            snprintf(buffer, sizeof(buffer), "%d\t%d\t%lf\t-\t\t%lf\t-\t\t%.2fx\n", N, num_trials, avg_inv, avg_diag, ratio);
        }
        else {
            snprintf(buffer, sizeof(buffer), "%d\t%d\t%lf\t%.3f\t\t%lf\t%.3f\t\t%.2fx\n", N, num_trials, avg_inv, exp_inv, avg_diag, exp_diag, ratio);
        }

        // 3. Send formatted buffer to both console and file
        print_and_write(buffer);

        // Store current metrics for the next iteration's exponent calculation
        prev_inv_time = avg_inv;
        prev_diag_time = avg_diag;
        prev_N = N;
    }
    print_and_write("=========================================================================================================\n");

    // 4. Close the file and notify the user using the dynamic filename
    outfile.close();
    printf("Results successfully saved to '%s'\n", filename.c_str());
}

// --- Experiment D: Naive Henry vs Optimized Henry Algorithm ---
inline void EX_D() {
    // 1. Open the text file for writing
    std::ofstream outfile("experiment_D_results.txt");
    if (!outfile.is_open()) {
        printf("Error: Could not open experiment_D_results.txt for writing.\n");
        return;
    }

    // Helper lambda to print to both console and file simultaneously
    auto print_and_write = [&](const std::string& text) {
        printf("%s", text.c_str());
        outfile << text;
        };

    print_and_write("Initializing inverse cache for field F_p...\n");
    for (long long i = 1; i < MOD; ++i)
        inverse(i);
    print_and_write("Cache initialized.\n\n");

    vector<int> N_values;
    for (int i = 1; i < 10; ++i)
        N_values.push_back(i * 500);

    print_and_write("=========================================================================================================\n");
    print_and_write("Experiment D: Naive Henry vs Optimized Henry Algorithm (Fixed p)\n");
    print_and_write("=========================================================================================================\n");
    print_and_write("N\tTrials\tNaive Time(s)\tNaive Exp(x)\tOpt Time (s)\tOpt Exp (x)\tSpeedup\n");
    print_and_write("---------------------------------------------------------------------------------------------------------\n");

    int prev_N = 0;
    double prev_avg_naive = 0.0;
    double prev_avg_opt = 0.0;

    for (int N : N_values) {
        int num_trials = (N <= 256) ? 10 : (N <= 512) ? 5 : 2;

        double total_time_naive = 0.0;
        double total_time_opt = 0.0;

        // Ensure both algorithms have fresh output matrices
        std::vector<std::vector<long long>> S_naive, D_naive;
        std::vector<std::vector<long long>> S_opt, D_opt;

        for (int trial = 0; trial < num_trials; ++trial) {
            printf("G");
            std::vector<std::vector<long long>> A = generate_test_matrix(N, MOD, true, false);

            // --- Time the Naive Henry Baseline ---
            printf("N");
            auto start_naive = std::chrono::high_resolution_clock::now();
            matrix_diagonalize_henry_naive(A, S_naive, D_naive, false);
            auto end_naive = std::chrono::high_resolution_clock::now();

            if (A * S_naive != S_naive * D_naive) {
                printf("Naive Henry Error: A*S != S*D\n");
                exit(1);
            }
            if (matrix_rank(S_naive) != N) {
                printf("Naive Henry Error: S is not full rank\n");
                exit(1);
            }

            std::chrono::duration<double> duration_naive = end_naive - start_naive;
            total_time_naive += duration_naive.count();

            // --- Time the Optimized Henry Algorithm ---
            printf("O");
            auto start_opt = std::chrono::high_resolution_clock::now();
            matrix_diagonalize_henry(A, S_opt, D_opt, false);
            auto end_opt = std::chrono::high_resolution_clock::now();

            if (A * S_opt != S_opt * D_opt) {
                printf("Optimized Henry Error: A*S != S*D\n");
                exit(1);
            }
            if (matrix_rank(S_opt) != N) {
                printf("Optimized Henry Error: S is not full rank\n");
                exit(1);
            }

            std::chrono::duration<double> duration_opt = end_opt - start_opt;
            total_time_opt += duration_opt.count();
        }
        printf("\n");

        double avg_naive = total_time_naive / num_trials;
        double avg_opt = total_time_opt / num_trials;
        double speedup = avg_naive / avg_opt;

        // 2. Format the numbers safely into a buffer to retain your exact formatting
        char buffer[256];

        if (prev_N > 0 && prev_avg_naive > 0.0 && prev_avg_opt > 0.0) {
            // Calculate exponents
            double exp_naive = std::log(avg_naive / prev_avg_naive) / std::log((double)N / prev_N);
            double exp_opt = std::log(avg_opt / prev_avg_opt) / std::log((double)N / prev_N);

            snprintf(buffer, sizeof(buffer), "%d\t%d\t%lf\t%lf\t%lf\t%lf\t%.2fx\n",
                N, num_trials, avg_naive, exp_naive, avg_opt, exp_opt, speedup);
        }
        else {
            // First run, no previous data
            snprintf(buffer, sizeof(buffer), "%d\t%d\t%lf\tN/A\t\t%lf\tN/A\t\t%.2fx\n",
                N, num_trials, avg_naive, avg_opt, speedup);
        }

        // 3. Send formatted buffer to both console and file
        print_and_write(buffer);

        // Store current values for the next iteration
        prev_N = N;
        prev_avg_naive = avg_naive;
        prev_avg_opt = avg_opt;
    }

    print_and_write("=========================================================================================================\n");

    // 4. Close the file and notify the user
    outfile.close();
    printf("Results successfully saved to 'experiment_D_results.txt'\n");
}

// --- Experiment B: Full Traditional vs Full Proposed Algorithm vs Inverse ---
inline void EX_FULL() {
    // 1. Create a dynamic filename based on the MOD value
    std::string filename = "experiment_FULL_results_" + std::to_string(MOD) + ".txt";
    std::ofstream outfile(filename);
    if (!outfile.is_open()) {
        printf("Error: Could not open %s for writing.\n", filename.c_str());
        return;
    }

    // Helper lambda to print to both console and file simultaneously
    auto print_and_write = [&](const std::string& text) {
        printf("%s", text.c_str());
        outfile << text;
        };

    //print_and_write("Initializing inverse cache for field F_p...\n");
    //for (long long i = 1; i < MOD; ++i)
    //    inverse(i);
    print_and_write("Cache initialized.\n\n");

    int protocol = 3;
    vector<int> N_values;
    if (protocol == 1) {
        for (int i = 1; i <= 10; ++i)
            N_values.push_back(100 * (1 << i)); // (1 << i) is 2^i
    }
    else if (protocol == 2) {
        for (int i = 1; i <= 10; ++i)
            N_values.push_back(300 * i);
    }
    else if (protocol == 3) {
        for (int i = 6; i <= 12; ++i)
            N_values.push_back(500 * i);
    }

    print_and_write("=======================================================================================================================================\n");
    // Dynamically insert the MOD value using std::to_string
    print_and_write("Experiment FULL: Proposed (Henry) vs Krylov Diagonalization vs Matrix Inverse (" + std::to_string(MOD) + ")\n");
    print_and_write("=======================================================================================================================================\n");
    print_and_write("N\tTrials\tHenry(s)\tHenry(x)\t|\tKrylov(s)\tKrylov(x)\tSpeedup\t|\tInverse(s)\tInverse(x)\tSpeedup\n");
    print_and_write("---------------------------------------------------------------------------------------------------------------------------------------\n");

    int prev_N = 0;
    double prev_avg_henry = 0.0;
    double prev_avg_krylov = 0.0;
    double prev_avg_inverse = 0.0;

    for (int N : N_values) {
        int num_trials = (N <= 2000) ? 10 : 5;

        double total_time_henry = 0.0;
        double total_time_krylov = 0.0;
        double total_time_inverse = 0.0;

        for (int trial = 0; trial < num_trials; ++trial) {
            std::vector<std::vector<long long>> A;

            // 1. Guard Matrix Generation Separately
            bool matrix_generated = false;
            while (!matrix_generated) {
                try {
                    printf("G");
                    A = generate_test_matrix_gpu(N, MOD, true, true);
                    matrix_generated = true;
                }
                catch (const std::exception& e) {
                    printf("\n[Matrix Gen Error] %s - Retrying matrix generation...\n", e.what());
                }
                catch (...) {
                    printf("\n[Matrix Gen Error] Unknown exception - Retrying matrix generation...\n");
                }
            }

            // 2. Guard Algorithms and retry with the SAME matrix if they fail
            bool trial_successful = false;
            while (!trial_successful) {
                try {
                    // --- Time the Proposed Algorithm (Henry) ---
                    printf("H");
                    std::vector<std::vector<long long>> S_henry, D_henry;
                    auto start_henry = std::chrono::high_resolution_clock::now();
                    matrix_diagonalize_henry(A, S_henry, D_henry, false);
					//matrix_diagonalize_2x2(A, S_henry, D_henry);
                    auto end_henry = std::chrono::high_resolution_clock::now();

                    if (A * S_henry != S_henry * D_henry) {
                        throw std::runtime_error("Henry Diagonalization Error: A*S != S*D");
                    }
                    if (matrix_rank_gpu(S_henry) != N) {
                        throw std::runtime_error("Henry Diagonalization Error: S is not full rank");
                    }

                    std::chrono::duration<double> duration_henry = end_henry - start_henry;

                    // --- Time the Full Traditional Baseline (Krylov) ---
                    printf("K");
                    std::vector<std::vector<long long>> S_krylov, D_krylov;
                    auto start_krylov = std::chrono::high_resolution_clock::now();
                    //matrix_diagonalize_krylov(A, S_krylov, D_krylov, MOD);
                    auto end_krylov = std::chrono::high_resolution_clock::now();

                    //if (A * S_krylov != S_krylov * D_krylov) {
                    //    throw std::runtime_error("Krylov Diagonalization Error: A*S != S*D");
                    //}
                    //if (matrix_rank_gpu(S_krylov) != N) {
                    //    throw std::runtime_error("Krylov Diagonalization Error: S is not full rank");
                    //}

                    std::chrono::duration<double> duration_krylov = end_krylov - start_krylov;

                    // --- Time Matrix Inverse ---
                    printf("I");
                    auto start_inverse = std::chrono::high_resolution_clock::now();
                    std::vector<std::vector<long long>> A_inv = matrix_inverse_gpu(A);
                    auto end_inverse = std::chrono::high_resolution_clock::now();

                    std::chrono::duration<double> duration_inverse = end_inverse - start_inverse;

                    // ONLY add to total times if all three algorithms finished without throwing exceptions
                    total_time_henry += duration_henry.count();
                    total_time_krylov += duration_krylov.count();
                    total_time_inverse += duration_inverse.count();

                    // Mark as successful to break the retry loop
                    trial_successful = true;
                }
                catch (const std::exception& e) {
                    // WARNING: If the error is deterministic (e.g. matrix is singular), this will infinite loop.
                    printf("\n[Error] %s - Retrying trial with SAME matrix...\n", e.what());
                }
                catch (...) {
                    printf("\n[Error] Unknown exception occurred - Retrying trial with SAME matrix...\n");
                }
            }
        }
        printf("\n");

        double avg_henry = total_time_henry / num_trials;
        double avg_krylov = total_time_krylov / num_trials;
        double avg_inverse = total_time_inverse / num_trials;

        // Speedups are calculated relative to Henry
        double speedup_krylov = avg_krylov / avg_henry;
        double speedup_inverse = avg_inverse / avg_henry;

        // 2. Format the numbers safely into a larger buffer
        char buffer[512];

        if (prev_N > 0 && prev_avg_henry > 0.0 && prev_avg_krylov > 0.0 && prev_avg_inverse > 0.0) {
            // Calculate exponents
            double exp_henry = std::log(avg_henry / prev_avg_henry) / std::log((double)N / prev_N);
            double exp_krylov = std::log(avg_krylov / prev_avg_krylov) / std::log((double)N / prev_N);
            double exp_inverse = std::log(avg_inverse / prev_avg_inverse) / std::log((double)N / prev_N);

            snprintf(buffer, sizeof(buffer), "%d\t%d\t%lf\t%lf\t|\t%lf\t%lf\t%.2fx\t|\t%lf\t%lf\t%.2fx\n",
                N, num_trials, avg_henry, exp_henry, avg_krylov, exp_krylov, speedup_krylov, avg_inverse, exp_inverse, speedup_inverse);
        }
        else {
            // First run, no previous data
            snprintf(buffer, sizeof(buffer), "%d\t%d\t%lf\tN/A\t\t|\t%lf\tN/A\t\t%.2fx\t|\t%lf\tN/A\t\t%.2fx\n",
                N, num_trials, avg_henry, avg_krylov, speedup_krylov, avg_inverse, speedup_inverse);
        }

        // 3. Send formatted buffer to both console and file
        print_and_write(buffer);

        // Store current values for the next iteration
        prev_N = N;
        prev_avg_henry = avg_henry;
        prev_avg_krylov = avg_krylov;
        prev_avg_inverse = avg_inverse;
    }

    print_and_write("=======================================================================================================================================\n");

    // 4. Close the file and notify the user using the dynamic filename
    outfile.close();
    printf("Results successfully saved to '%s'\n", filename.c_str());
}

// --- Experiment: Matrix Inverse vs Null Space Performance and Correctness (Parallelized with TBB) ---
inline void EX_NULL_AND_INVERSE() {
    string filename = "experiment_null_inverse_results_" + to_string(MOD) + ".txt";
    ofstream outfile(filename);
    if (!outfile.is_open()) {
        printf("Error: Could not open %s for writing.\n", filename.c_str());
        return;
    }

    auto print_and_write = [&](const string& text) {
        printf("%s", text.c_str());
        outfile << text;
        };

    print_and_write("Initializing inverse cache for field F_p...\n");
    for (long long i = 1; i < MOD; ++i)
        inverse(i);
    print_and_write("Cache initialized.\n\n");

    vector<int> N_values;
    for (int i = 1; i <= 10; ++i)
        N_values.push_back(i * 300);

    print_and_write("=======================================================================================================================================\n");
    print_and_write("Experiment: Matrix Inverse vs Null Space (GPU) (" + to_string(MOD) + ")\n");
    print_and_write("=======================================================================================================================================\n");
    print_and_write("N\tTrials\tInverse(s)\tInverse(x)\t|\tNullSpace(s)\tNullSpace(x)\n");
    print_and_write("---------------------------------------------------------------------------------------------------------------------------------------\n");

    int prev_N = 0;
    double prev_avg_inverse = 0.0;
    double prev_avg_nullspace = 0.0;

    for (int N : N_values) {
        int num_trials = (N <= 1500) ? 100 : 10;

        double total_time_inverse = 0.0;
        double total_time_nullspace = 0.0;
        tbb::spin_mutex mtx;

        // Parallelize trials using TBB
        tbb::parallel_for(0, num_trials, [&](int trial) {
            vector<vector<long long>> A;

            // 1. Guard Matrix Generation Separately
            bool matrix_generated = false;
            while (!matrix_generated) {
                try {
                    {
                        tbb::spin_mutex::scoped_lock lock(mtx);
                        printf("G");
                    }
                    A = generate_test_matrix_gpu(N, MOD, false, true);
                    matrix_generated = true;
                }
                catch (const exception& e) {
                    tbb::spin_mutex::scoped_lock lock(mtx);
                    printf("\n[Matrix Gen Error] %s - Retrying matrix generation...\n", e.what());
                }
                catch (...) {
                    tbb::spin_mutex::scoped_lock lock(mtx);
                    printf("\n[Matrix Gen Error] Unknown exception - Retrying matrix generation...\n");
                }
            }

            // 2. Guard Algorithms and retry with the SAME matrix if they fail
            bool trial_successful = false;
            while (!trial_successful) {
                try {
                    // --- Time Matrix Inverse ---
                    {
                        tbb::spin_mutex::scoped_lock lock(mtx);
                        printf("I");
                    }
                    auto start_inverse = chrono::high_resolution_clock::now();
                    vector<vector<long long>> A_inv = matrix_inverse_gpu(A);
                    auto end_inverse = chrono::high_resolution_clock::now();

                    // Correctness Check for Inverse: A * A^-1 == I (modulo MOD)
                    vector<vector<long long>> identity_mat = I_n(N);
                    vector<vector<long long>> product_inv = A * A_inv;
                    for (int i = 0; i < N; ++i) {
                        for (int j = 0; j < N; ++j) {
                            if (product_inv[i][j] != identity_mat[i][j]) {
                                throw runtime_error("Matrix Inverse Error: A * A^-1 != I");
                            }
                        }
                    }

                    chrono::duration<double> duration_inverse = end_inverse - start_inverse;

                    // --- Time Null Space of (A - I_n(N)) ---
                    {
                        tbb::spin_mutex::scoped_lock lock(mtx);
                        printf("N");
                    }
                    vector<vector<long long>> M = A - identity_mat;
                    auto start_nullspace = chrono::high_resolution_clock::now();
                    vector<vector<long long>> ZN = Null_Space_gpu(M, false);
                    auto end_nullspace = chrono::high_resolution_clock::now();

                    int ra = matrix_rank_gpu(A);
                    if (N > ra) {
                        if (N - ra != ZN[0].size()) {
                            throw runtime_error("Null Space Error: Dimension mismatch");
                        }

                        // Correctness Check for Null Space: (A - I) * Nullspace == 0 (modulo MOD)
                        if (!ZN.empty()) {
                            vector<vector<long long>> product_null = M * ZN;
                            for (size_t i = 0; i < product_null.size(); ++i) {
                                for (size_t j = 0; j < product_null[i].size(); ++j) {
                                    if (product_null[i][j] != 0) {
                                        throw runtime_error("Null Space Error: (A - I) * Nullspace != 0");
                                    }
                                }
                            }
                        }
                    }

                    chrono::duration<double> duration_nullspace = end_nullspace - start_nullspace;

                    // Safely add to total times using a mutex lock
                    {
                        tbb::spin_mutex::scoped_lock lock(mtx);
                        total_time_inverse += duration_inverse.count();
                        total_time_nullspace += duration_nullspace.count();
                    }

                    trial_successful = true;
                }
                catch (const exception& e) {
                    tbb::spin_mutex::scoped_lock lock(mtx);
                    printf("\n[Error] %s - Retrying trial with SAME matrix...\n", e.what());
                }
                catch (...) {
                    tbb::spin_mutex::scoped_lock lock(mtx);
                    printf("\n[Error] Unknown exception occurred - Retrying trial with SAME matrix...\n");
                }
            }
            });

        printf("\n");

        double avg_inverse = total_time_inverse / num_trials;
        double avg_nullspace = total_time_nullspace / num_trials;

        char buffer[512];

        if (prev_N > 0 && prev_avg_inverse > 0.0 && prev_avg_nullspace > 0.0) {
            double exp_inverse = log(avg_inverse / prev_avg_inverse) / log((double)N / prev_N);
            double exp_nullspace = log(avg_nullspace / prev_avg_nullspace) / log((double)N / prev_N);

            snprintf(buffer, sizeof(buffer), "%d\t%d\t%lf\t%lf\t|\t%lf\t%lf\n",
                N, num_trials, avg_inverse, exp_inverse, avg_nullspace, exp_nullspace);
        }
        else {
            snprintf(buffer, sizeof(buffer), "%d\t%d\t%lf\tN/A\t\t|\t%lf\tN/A\n",
                N, num_trials, avg_inverse, avg_nullspace);
        }

        print_and_write(buffer);

        prev_N = N;
        prev_avg_inverse = avg_inverse;
        prev_avg_nullspace = avg_nullspace;
    }

    print_and_write("=======================================================================================================================================\n");
    outfile.close();
    printf("Results successfully saved to '%s'\n", filename.c_str());
}



inline void Shamir_Shares_Generate(long long K, long long real, long long fake, long long s, long long t, vector<pair<long long, long long>>& Points, vector<vector<long long>>& M) {
    /*
    1. initiate Shamir-SS for a polynomial degree of t with random secret key K.
    2. create real share and fake shares
    3. create DHF matrix M
    4. Mix positions
    */

    // 1
    vector<long long> Shamir_Poly(t + 1);
    Shamir_Poly[0] = K;
    for (int i = 1; i < Shamir_Poly.size(); ++i)
        Shamir_Poly[i] = get_rand(MOD);

    // 2
    Points.clear();
    set<long long> x_cor;
    while (x_cor.size() < real + fake)
        x_cor.insert(get_rand(MOD));

    for (auto a : x_cor) {
        long long r = K;
        for (int i = 1; i < t + 1; ++i)
            r = (r + Shamir_Poly[i] * power(a, i)) % MOD;
        Points.push_back({ a, r });
    }

    for (int i = 0; i < fake; ++i) {
        long long rk = get_rand(MOD);
        while (Points[i].second == rk)
            rk = get_rand(MOD);
        Points[i].second = rk; // Modify the Y-coordinate for fake shares
    }

    // 3
    vector<vector<long long>> KM(s, vector<long long>(t));
    M.clear();
    for (int i = 0; i < s; ++i)
        for (int j = 0; j < t; ++j)
            KM[i][j] = get_rand(MOD);

    for (int i = 0; i < fake; ++i) { // fake DHF value
        vector<long long> r(s + 1);
        r[0] = Points[i].first;
        for (int j = 1; j <= s; ++j) // Only randomize the s auxiliary evaluations
            r[j] = get_rand(MOD);
        M.push_back(r);
    }

    for (int i = fake; i < real + fake; ++i) { // real DHF value
        vector<long long> r(s + 1);
        r[0] = Points[i].first;
        for (int j = 0; j < s; ++j) {
            long long temp = KM[j][0];
            for (int l = 1; l < t; ++l)
                temp = (temp + KM[j][l] * power(r[0], l)) % MOD;
            r[j + 1] = temp;
        }
        M.push_back(r);
    }

    // 4
    for (int i = 0; i < real + fake; ++i) {
        int k = get_rand(fake + real);

        auto T1 = Points[i];
        Points[i] = Points[k];
        Points[k] = T1;

        auto T2 = M[i];
        M[i] = M[k];
        M[k] = T2;
    }
}

inline long long Detection_Algorithm(long long s, long long t, vector<pair<long long, long long>>& Points, vector<vector<long long>>& v) {
    long long m = v.size();
    vector<vector<long long>> M(s + t, vector<long long>(m));

    // 1. Construct the top Vandermonde basis rows
    for (int i = 0; i < t; ++i)
        for (int j = 0; j < m; ++j)
            M[i][j] = power(v[j][0], i);

    // 2. Append the s auxiliary polynomial rows
    for (int i = t; i < t + s; ++i)
        for (int j = 0; j < m; ++j)
            M[i][j] = v[j][i - t + 1];

    // 3. Compute Null Space
    vector<vector<long long>> NL = Null_Space(M, false);
    if (NL.empty())
        return -1; // Trivial null space; not enough valid shares

    vector<long long> b;
    vector<vector<long long>> A;

    // 4. Identify valid shares and collect exactly t+1 points
    for (int i = 0; i < m && b.size() < t + 1; ++i) {
        bool is_valid = false;
        for (int k = 0; k < NL[i].size(); ++k) {
            if (NL[i][k] != 0) {
                is_valid = true;
                break;
            }
        }

        if (is_valid) {
            b.push_back(Points[i].second);
            vector<long long> tv;
            for (int j = 0; j < t + 1; ++j)
                tv.push_back(power(Points[i].first, j));
            A.push_back(tv);
        }
    }
    if (b.size() < t + 1)
        return -1;

    // 5. Reconstruct K
    vector<long long> x = Ax_b(A, b);
    return x[0]; // The secret K is the y-intercept (coefficient of x^0)
}

inline void testing() {
    double avt = 0;
    for (int trial = 1; trial < 1000000000; ++trial) {
        vector<pair<long long, long long>> v;
        vector<vector<long long>> M;
        long long K = rand() % MOD, s = 1001, t = 10, real = 11, fake = 1000; //only when real > t, it is possible to reconstruct K 
        bool possible = real > t;

        auto start = chrono::high_resolution_clock::now();
        Shamir_Shares_Generate(K, real, fake, s, t, v, M);
        long long reconstructed_K = Detection_Algorithm(s, t, v, M);
        auto end = chrono::high_resolution_clock::now();

        if ((reconstructed_K == -1 && possible) || (possible && K != reconstructed_K)) {
            printf("NOT GOOD...\n\n");
            printf("original K      = %lld\nrecunstructed K = %lld\n", K, reconstructed_K);

            exit(1);
        }
        printf("original K      = %lld\nrecunstructed K = %lld\n", K, reconstructed_K);
        chrono::duration<double> e1 = end - start;
        double d1 = (double)(e1.count());
        avt += d1;
        printf("-- %d\t\t%lf sec.\t\t(avg %lf sec)\n", trial, d1, avt / trial);
    }
}

int main()
{
    //MOD = 100000007;          //2*491*101833
    //MOD = 100663291;          //2*3*3*3*5*7*13*16*241
    //MOD = 131071;             //2*3*5*17*257
    //MOD = 524287;             //2*3*3*3*7*19*73
    //MOD = 65537;              //2^16
    //MOD = 653659;             //2*3*108943
    //MOD = 257;			    //2*2*2*2*2*2*2*2
    //MOD = 101;                //2*2*5*5

    //Safe primes
    //MOD = 565127;
    //MOD = 1000000007;


    //Initiation();

    //EX_B();
    //EX_C();



    vector<long long> mod_values = {
        //100663291,  // 2*3*3*3*5*7*13*16*241
        131071,     // 2*3*5*17*257
        //524287,     // 2*3*3*3*7*19*73

        //100000007,  // 2*491*101833
        //653659,     // 2*3*108943
        //565127,     // Safe prime
    };

    for (long long current_mod : mod_values) {
        MOD = current_mod;

        printf("\n======================================================================\n");
        printf("Starting sequence for MOD = %lld\n", MOD);
        printf("======================================================================\n\n");

        Initiation();

		EX_FULL();
        //EX_NULL_AND_INVERSE();
    }





    MOD = 653659;
	Initiation();

	//vector<vector<long long>> M = generate_test_matrix_gpu(3000, MOD);
 //   
 //   auto start_cpu = std::chrono::high_resolution_clock::now();
 //   generate_test_matrix(3000, MOD);
 //   auto end_cpu = std::chrono::high_resolution_clock::now();
 //   std::chrono::duration<double, std::milli> time_cpu = end_cpu - start_cpu;

 //   printf("CPU Time taken: %.3f ms\n\n", time_cpu.count());

 //   auto start_gpu = std::chrono::high_resolution_clock::now();
 //   generate_test_matrix_gpu(3000, MOD);
 //   auto end_gpu = std::chrono::high_resolution_clock::now();
 //   std::chrono::duration<double, std::milli> time_gpu = end_gpu - start_gpu;

 //   printf("GPU Time taken: %.3f ms\n", time_gpu.count());


    vector<vector<long long>> M = generate_test_matrix(2, MOD, false, true), S, D;
	//vector<vector<long long>> D = I_n(5);
	//D[0][0] = 3, D[1][1] = 2, D[2][2] = 4, D[3][3] = 1, D[4][4] = 0;
 //   M = M * D * matrix_inverse(M);

	//vector<vector<long long>> MP_1 = matrix_power(M, MOD - 1);
 //   matrix_print(MP_1);
 //   matrix_print(Null_Space(MP_1 - I_n(5), false));
 //   matrix_print(Null_Space(MP_1, false));
 //   matrix_print(Null_Space(M, false));

    matrix_diagonalize_2x2(M, S, D);
    matrix_print(M);
	matrix_print(S * D * matrix_inverse(S));



    return 0;
}
