// The normal matrix of a cycle kept on the card (`takanawa --gpu`, gpu_matrix.py; docs/findings/gpu.md, "Restraints and damping
// on the card"): what the host does to the sum D of product.cu before the solution, done here on the card in double precision, with the
// operations of the CPU's route in the same order, so that the matrix is the host's to the last bit.
//
// D is the upper triangle of a p x p double matrix in the bands of `d_index` of product.cu.  On the CPU's route
// (native_rows.reduced_equations, refine.build_up, origin.py, gpu_solve.py) the host
//   1. eliminates the scale factor (tk_reduce_packed of rows.cpp)                                               -> tk_d_reduce
//   2. adds the products of the restraint rows to elements of the matrix, one after the other in their order    -> tk_d_gather,
//      (sparse_rows.py): the host adds them to the values that the card gathered for it, and they go back           tk_d_scatter
//   3. adds the origin-fixing rows (scitbx's add_equation: A_ij += (w a_i) a_j)                                 -> tk_d_rank1
//   4. multiplies the diagonal by 1 + DAMP/1000 (scitbx, on the diagonal alone)                                 -> tk_d_scatter
//   5. scales to a unit diagonal and rounds to float (tk_band_to_float)                                         -> tk_d_float
//   6. makes A x for the residual of the shift (tk_symv_rows)                                                   -> tk_d_symv
// Every product and sum of doubles is written with the .rn intrinsics (never contracted by a compiler); the conversions are exact or
// round-to-nearest; the file is compiled with -fmad=false.  The CPU's library is compiled with -ffp-contract=off and numpy makes no
// fused multiply-add of its own, so that the bits are the host's.  Nothing is atomic but the OR of a flag.
//
// Compile (scripts/build_ptx.sh matrix):  nvcc -ptx -arch=compute_61 -fmad=false -O3 matrix.cu -o matrix.ptx

#define TILE_I 128          // rows of a band of the matrix (TILE_I of product.cu and solve.cu)
#define THREADS 256

// The place of the element (i, j), j >= i, among the elements of the matrix: as D of product.cu (and, with p rounded up to a multiple
// of 4, as the float matrix of solve.cu).
__device__ __forceinline__ size_t d_index(int i, int j, int p) {
    const int y = i / TILE_I, first = y * TILE_I;
    return (size_t)TILE_I * y * p - (size_t)(TILE_I * TILE_I / 2) * y * (y - 1) + (size_t)(i - first) * (p - first) + (j - first);
}

__device__ __forceinline__ int pad4(int p) { return (p + 3) & ~3; }

extern "C" {

// What the host needs to launch the kernels (read with cuModuleGetGlobal): TILE_I, THREADS.
__constant__ int tk_matrix_config[2] = {TILE_I, THREADS};

// flag |= 1 if an element of the upper triangle of D is not finite.  Launch: grid (p), 256 threads.
__global__ void __launch_bounds__(THREADS) tk_d_finite(const double *__restrict__ D, int p, int *__restrict__ flag) {
    const int i = blockIdx.x;
    const size_t row = d_index(i, i, p);
    int bad = 0;
    for (int j = i + threadIdx.x; j < p; j += THREADS)
        if ((__double2hiint(D[row + (j - i)]) & 0x7ff00000) == 0x7ff00000) bad = 1;
    if (bad) atomicOr(flag, 1);
}

// out[k] = D[index[k]].  Launch: grid ceil(n / 256), 256 threads.
__global__ void __launch_bounds__(THREADS) tk_d_gather(const double *__restrict__ D, const long long *__restrict__ index,
                                                       double *__restrict__ out, int n) {
    const int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k < n) out[k] = D[index[k]];
}

// D[index[k]] = in[k] (the places are all different).  Launch: grid ceil(n / 256), 256 threads.
__global__ void __launch_bounds__(THREADS) tk_d_scatter(double *__restrict__ D, const long long *__restrict__ index,
                                                        const double *__restrict__ in, int n) {
    const int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k < n) D[index[k]] = in[k];
}

// The elimination of the overall scale factor, element by element as tk_reduce_packed (rows.cpp) makes it:
// D_ij = ((D_ij kk + k (y_i g_j + g_i y_j)) + yc2 (g_i g_j)) / norm, and + 0.0, which makes of -0 the +0 that the host has after it
// adds the matrix to its zeros.  Launch: grid (p), 256 threads.
__global__ void __launch_bounds__(THREADS) tk_d_reduce(double *__restrict__ D, const double *__restrict__ y,
                                                       const double *__restrict__ g, double kk, double k, double yc2, double norm,
                                                       int p) {
    const int i = blockIdx.x;
    const size_t row = d_index(i, i, p);
    const double yi = y[i], gi = g[i];
    for (int j = i + threadIdx.x; j < p; j += THREADS) {
        const double a = __dmul_rn(D[row + (j - i)], kk);
        const double b = __dmul_rn(k, __dadd_rn(__dmul_rn(yi, g[j]), __dmul_rn(gi, y[j])));
        const double c = __dmul_rn(yc2, __dmul_rn(gi, g[j]));
        D[row + (j - i)] = __dadd_rn(__ddiv_rn(__dadd_rn(__dadd_rn(a, b), c), norm), 0.0);
    }
}

// D_ij += (w a_i) a_j, as scitbx's linear_ls::add_equation adds a row (origin.py).  Launch: grid (p), 256 threads.
__global__ void __launch_bounds__(THREADS) tk_d_rank1(double *__restrict__ D, const double *__restrict__ a, double w, int p) {
    const int i = blockIdx.x;
    const size_t row = d_index(i, i, p);
    const double wa = __dmul_rn(w, a[i]);
    for (int j = i + threadIdx.x; j < p; j += THREADS) D[row + (j - i)] = __dadd_rn(D[row + (j - i)], __dmul_rn(wa, a[j]));
}

// The float matrix of the sweep (tk_band_to_float of rows.cpp): F_ij = (float)((D_ij s_i) s_j) for j >= i, 0 left of the diagonal and
// after the last column, in the bands of solve.cu (rows of length pad4(p) - band start).  Launch: grid (p), 256 threads.
__global__ void __launch_bounds__(THREADS) tk_d_float(const double *__restrict__ D, float *__restrict__ F,
                                                      const double *__restrict__ s, int p) {
    const int i = blockIdx.x, ld = pad4(p), first = i / TILE_I * TILE_I;
    const size_t out = d_index(i, first, ld), row = d_index(i, i, p);
    const double si = s[i];
    for (int j = first + threadIdx.x; j < ld; j += THREADS) {
        float v = 0.0f;
        if (j >= i && j < p) v = (float)__dmul_rn(__dmul_rn(D[row + (j - i)], si), s[j]);
        F[out + (j - first)] = v;
    }
}

// y = A x for the symmetric matrix of D, in the order of the additions of tk_symv_rows (rows.cpp): thread j has first the parts of the
// rows i < j, one after the other (they come to y[j] in that order on the host), then the sums of its own row in four chains.
// Launch: grid ceil(p / 256), 256 threads.
__global__ void __launch_bounds__(THREADS) tk_d_symv(const double *__restrict__ D, const double *__restrict__ x,
                                                     double *__restrict__ y, int p) {
    const int j = blockIdx.x * blockDim.x + threadIdx.x;
    if (j >= p) return;
    double c = 0.0;
    for (int top = 0; top < j; top += TILE_I) {
        const int width = p - top, end = j < top + TILE_I ? j : top + TILE_I;
        size_t at = d_index(top, j, p);                  // D[top][j]; the next row of the band is `width` further
        for (int i = top; i < end; i++, at += width) c = __dadd_rn(c, __dmul_rn(D[at], x[i]));
    }
    const double *__restrict__ a = D + d_index(j, j, p);
    const int m = p - j;
    double s0 = __dmul_rn(a[0], x[j]), s1 = 0.0, s2 = 0.0, s3 = 0.0;
    int k = 1;
    for (; k + 3 < m; k += 4) {
        s0 = __dadd_rn(s0, __dmul_rn(a[k], x[j + k]));
        s1 = __dadd_rn(s1, __dmul_rn(a[k + 1], x[j + k + 1]));
        s2 = __dadd_rn(s2, __dmul_rn(a[k + 2], x[j + k + 2]));
        s3 = __dadd_rn(s3, __dmul_rn(a[k + 3], x[j + k + 3]));
    }
    for (; k < m; k++) s0 = __dadd_rn(s0, __dmul_rn(a[k], x[j + k]));
    y[j] = __dadd_rn(c, __dadd_rn(__dadd_rn(s0, s1), __dadd_rn(s2, s3)));
}

}   // extern "C"
