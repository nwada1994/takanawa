// The solution of the normal equations of a cycle on an NVIDIA GPU: the symmetric inverse of the matrix (a block Gauss-Jordan sweep) and
// the products with it that the shift needs (docs/findings/gpu.md, "The solution on the card").
//
// The matrix is the normal matrix scaled to a unit diagonal, in single precision, in the layout of D of product.cu: the upper triangle
// in bands of TILE_I = 128 rows, each row from the first column of its band on (`d_index`), here as floats and with the length of a
// row rounded up to a multiple of 4 (`ld` = p rounded up: d_index(i, j, ld)), so that a thread reads and writes 4 elements at once: about
// p^2 / 2 floats, the first half of the memory of D, which is not needed once the host has it.  The sweep of Beaton (the symmetric Gauss-Jordan step) for
// the block K of NB rows and columns, with P = A_KK^-1:
//
//     W = P A_K,:                                  (the rows of K, scaled)
//     A_ij  <-  A_ij - A_iK P A_Kj                 (i, j not in K)
//     A_Kj  <-  W_j,  A_iK <- W_i^T                (the row and the column of K)
//     A_KK  <-  -P
//
// after the sweeps of all the blocks the matrix is -A^-1.  A block is made in four steps, kernels of their own: `gather` makes the
// rows of K as a dense NB x p array X (the part of the rows that is left of the diagonal is read from the columns above it: the matrix
// is stored as a triangle), `pivot` makes -P of the block with the scalar sweep in shared memory (and says whether a pivot is not
// positive or not finite: the matrix is then not positive definite for single precision, and the host does not use the card's inverse),
// `scale` makes W, and `update` makes every element of the triangle in tiles as tk_product_upper does: the chains of NB products with
// `fmaf`, in the order of the rows of K, and one float subtraction.
//
// The order of the additions is fixed in this file as in product.cu: nothing is atomic but the OR of a flag, no two thread blocks write
// the same element, and the file is compiled with -fmad=false, so that every fused multiply-add is one that is written here; the
// matrix, its inverse and the shift are the same on every card, in every run and with every `-t`.
//
// Two more kernels make the product of the (symmetric, stored as an upper triangle) matrix with a vector of doubles, the floats of the
// matrix converted exactly and the sums in double, in an order that is fixed: the shift of the cycle is made from the inverse in
// single precision and corrected by the residual that the host makes in double (iterative refinement).
//
// The last kernel (tk_fc_double, at the end) makes F of the structure for the reflections in double precision, with the operations of
// the CPU's kernel (rows.cpp) in the same order: the same bits as the CPU.
//
// Compile (scripts/build_ptx.sh solve):  nvcc -ptx -arch=compute_61 -fmad=false -O3 solve.cu -o solve.ptx

#define NB 64               // rows of the block K
#define TILE_I 128          // rows of a band of the matrix (TILE_I of product.cu)
#define TJ 64               // columns of the tile of `update`
#define TX (TJ / 4)
#define THREADS (16 * TX)   // 256
#define WARPS (THREADS / 32)
#define BK 16               // rows of X and W taken in one step of the loop of `update`

// The place of the element (i, j), j >= i, among the elements of the matrix: as D of product.cu.
__device__ __forceinline__ size_t d_index(int i, int j, int p) {
    const int y = i / TILE_I, first = y * TILE_I;
    return (size_t)TILE_I * y * p - (size_t)(TILE_I * TILE_I / 2) * y * (y - 1) + (size_t)(i - first) * (p - first) + (j - first);
}

// The length of a row of the float matrix: p rounded up to a multiple of 4.
__device__ __forceinline__ int pad4(int p) { return (p + 3) & ~3; }

extern "C" {

// What the host needs to launch the kernels (read with cuModuleGetGlobal): NB, TILE_I, TJ, THREADS.
__constant__ int tk_solve_config[4] = {NB, TILE_I, TJ, THREADS};

// X[r][j] = A[K_r][j] for the rows r < nbk of the block that starts at the row k0, every j < p (the symmetric matrix from its triangle).
// Launch: grid (ceil(p / 256), nbk), 256 threads.
__global__ void tk_sweep_gather(const float *__restrict__ M, float *__restrict__ X, int p, int k0, int nbk) {
    const int j = blockIdx.x * blockDim.x + threadIdx.x, r = blockIdx.y;
    if (j >= p || r >= nbk) return;
    const int c = k0 + r, ld = pad4(p);
    X[(size_t)r * p + j] = j >= c ? M[d_index(c, j, ld)] : M[d_index(j, c, ld)];
}

// P = -(the block A_KK)^-1 by the scalar sweep in shared memory (one thread block of 256 threads; the block is padded with the identity
// to NB x NB, so that every block takes the same steps), written to P (NB x NB, row-major).  `flag` gets the bit 1 if a pivot is not
// positive or not finite, the bit 2 if an element of the result is not finite.
__global__ void __launch_bounds__(256) tk_sweep_pivot(const float *__restrict__ X, float *__restrict__ P, int p, int k0, int nbk,
                                                      int *__restrict__ flag) {
    __shared__ float S[NB][NB + 1];
    __shared__ float row[NB];
    const int tid = threadIdx.x;
    for (int e = tid; e < NB * NB; e += 256) {
        const int r = e / NB, c = e % NB;
        S[r][c] = (r < nbk && c < nbk) ? X[(size_t)r * p + k0 + c] : (r == c ? 1.0f : 0.0f);
    }
    __syncthreads();
    int bad = 0;
    for (int q = 0; q < NB; q++) {
        float d = S[q][q];
        if (!(d > 0.0f) || !(d < 3.0e38f)) { bad = 1; d = 1.0f; }       // (a pivot that is not positive or not finite)
        const float inverse = 1.0f / d;
        if (tid < NB) row[tid] = S[q][tid];
        __syncthreads();
        for (int e = tid; e < NB * NB; e += 256) {
            const int i = e / NB, j = e % NB;
            if (i == q && j == q) S[i][j] = -inverse;
            else if (i == q) S[i][j] = row[j] * inverse;
            else if (j == q) S[i][j] = row[i] * inverse;
            else S[i][j] = S[i][j] - (row[i] * row[j]) * inverse;       // (row_i row_j is the same product for (i, j) and (j, i))
        }
        __syncthreads();
    }
    int infinite = 0;
    for (int e = tid; e < NB * NB; e += 256) {
        const int r = e / NB, c = e % NB;
        const float v = S[r][c];
        P[e] = v;
        if (!(v > -3.0e38f && v < 3.0e38f)) infinite = 1;
    }
    if (bad || infinite) atomicOr(flag, (bad ? 1 : 0) | (infinite ? 2 : 0));
}

// W[r][j] = -sum over s < nbk of P[r][s] X[s][j] (P is minus the inverse of the block), for r < nbk and every column j < p.
// Launch: grid ceil(p / 128), 128 threads.
__global__ void __launch_bounds__(128) tk_sweep_scale(const float *__restrict__ P, const float *__restrict__ X, float *__restrict__ W,
                                                      int p, int nbk) {
    __shared__ float Ps[NB][NB];
    for (int e = threadIdx.x; e < NB * NB; e += blockDim.x) Ps[e / NB][e % NB] = P[e];
    __syncthreads();
    const int j = blockIdx.x * blockDim.x + threadIdx.x;
    if (j >= p) return;
    float x[NB];
#pragma unroll
    for (int s = 0; s < NB; s++) x[s] = s < nbk ? X[(size_t)s * p + j] : 0.0f;
    for (int r = 0; r < nbk; r++) {
        float acc = 0.0f;
#pragma unroll
        for (int s = 0; s < NB; s++) acc = fmaf(Ps[r][s], x[s], acc);
        W[(size_t)r * p + j] = -acc;
    }
}

// M[i][j] -= sum over r < nbk of X[r][i] W[r][j] for every element of the triangle that is in neither the rows nor the columns of K; the
// rows of K (j outside K) take W, the columns of K (i outside K) the transpose of W, and the block itself P (= -(A_KK)^-1).
// One thread block makes the tile of 128 rows from 128 blockIdx.y and TJ columns from TJ blockIdx.x; the tiles that have no element on
// or above the diagonal return at once.  A thread makes 8 x 4 elements (the layout of product.cu).
__global__ void __launch_bounds__(THREADS, 2) tk_sweep_update(float *__restrict__ M, const float *__restrict__ X,
                                                              const float *__restrict__ W, const float *__restrict__ P, int p,
                                                              int k0, int nbk) {
    const int i0 = blockIdx.y * TILE_I, j0 = blockIdx.x * TJ;
    if (i0 > j0 + TJ - 1) return;
    __shared__ __align__(16) float As[2][BK][TILE_I];
    __shared__ __align__(16) float Bs[2][BK][TJ];
    const int tid = threadIdx.x, lane = tid & 31, warp = tid >> 5;
    const int tx = (warp >> 1) * 4 + (lane & 3), ty = (warp & 1) * 8 + (lane >> 2);
    float pa[BK / WARPS * 4], pb[BK / WARPS * TJ / 32];
    float acc[8][4];
#pragma unroll
    for (int i = 0; i < 8; i++)
#pragma unroll
        for (int j = 0; j < 4; j++) acc[i][j] = 0.0f;

#define LOAD(k0_)                                                                                         \
    {                                                                                                     \
        _Pragma("unroll") for (int r = 0; r < BK / WARPS; r++) {                                          \
            const int k = (k0_) + warp + WARPS * r;                                                       \
            const bool row = k < nbk;                                                                     \
            _Pragma("unroll") for (int e = 0; e < 4; e++) {                                               \
                const int c = i0 + lane + 32 * e;                                                         \
                pa[r * 4 + e] = (row && c < p) ? X[(size_t)k * p + c] : 0.0f;                             \
            }                                                                                             \
            _Pragma("unroll") for (int e = 0; e < TJ / 32; e++) {                                         \
                const int c = j0 + lane + 32 * e;                                                         \
                pb[r * (TJ / 32) + e] = (row && c < p) ? W[(size_t)k * p + c] : 0.0f;                     \
            }                                                                                             \
        }                                                                                                 \
    }
#define STORE(buffer)                                                                                     \
    {                                                                                                     \
        _Pragma("unroll") for (int r = 0; r < BK / WARPS; r++) {                                          \
            _Pragma("unroll") for (int e = 0; e < 4; e++)                                                 \
                As[buffer][warp + WARPS * r][lane + 32 * e] = pa[r * 4 + e];                              \
            _Pragma("unroll") for (int e = 0; e < TJ / 32; e++)                                           \
                Bs[buffer][warp + WARPS * r][lane + 32 * e] = pb[r * (TJ / 32) + e];                      \
        }                                                                                                 \
    }

    LOAD(0);
    STORE(0);
    __syncthreads();
    int buffer = 0;
    for (int kk = 0; kk < nbk; kk += BK) {
        const bool more = kk + BK < nbk;
        if (more) LOAD(kk + BK);
#pragma unroll
        for (int k = 0; k < BK; k++) {
            const float4 a0 = *reinterpret_cast<const float4 *>(&As[buffer][k][ty * 4]);
            const float4 a1 = *reinterpret_cast<const float4 *>(&As[buffer][k][ty * 4 + 64]);
            const float4 b0 = *reinterpret_cast<const float4 *>(&Bs[buffer][k][tx * 4]);
            const float a[8] = {a0.x, a0.y, a0.z, a0.w, a1.x, a1.y, a1.z, a1.w};
            const float b[4] = {b0.x, b0.y, b0.z, b0.w};
#pragma unroll
            for (int i = 0; i < 8; i++)
#pragma unroll
                for (int j = 0; j < 4; j++) acc[i][j] = fmaf(a[i], b[j], acc[i][j]);
        }
        if (more) STORE(buffer ^ 1);
        __syncthreads();
        buffer ^= 1;
    }
#ifdef TK_EXP_NOEPI
    {
        float total = 0.0f;
#pragma unroll
        for (int i = 0; i < 8; i++)
#pragma unroll
            for (int j = 0; j < 4; j++) total += acc[i][j];
        if (total == 123456.0f) M[0] = total;
        return;
    }
#endif
    const int ld = pad4(p);
#pragma unroll
    for (int i = 0; i < 8; i++) {
        const int I = i0 + ty * 4 + (i & 3) + (i >> 2) * 64;
        const int J0 = j0 + tx * 4;                 // (a multiple of 4: the 4 elements are one aligned float4)
        if (I >= p || J0 >= p || J0 + 3 < I) continue;
        const bool in_i = I >= k0 && I < k0 + nbk;
        const int first = (I / TILE_I) * TILE_I;
        float4 *place = reinterpret_cast<float4 *>(M + d_index(I, first, ld) + (J0 - first));
        float4 stored = *place;
        float v[4] = {stored.x, stored.y, stored.z, stored.w};
#pragma unroll
        for (int j = 0; j < 4; j++) {
            const int J = J0 + j;
            if (J >= p || J < I) continue;
            const bool in_j = J >= k0 && J < k0 + nbk;
            if (in_i && in_j) v[j] = P[(I - k0) * NB + (J - k0)];
            else if (in_i) v[j] = W[(size_t)(I - k0) * p + J];
            else if (in_j) v[j] = W[(size_t)(J - k0) * p + I];
            else v[j] = __fsub_rn(v[j], acc[i][j]);
        }
        *place = make_float4(v[0], v[1], v[2], v[3]);
    }
#undef LOAD
#undef STORE
}

// out[i] = sum over j >= i of M[i][j] v[j] (the part of the product that is on and right of the diagonal), one warp for a row: the lanes
// take the elements 32 apart, in double, and the 32 sums are added in a fixed tree.  Launch: grid ceil(p / 8), 256 threads.
__global__ void tk_symv_rows(const float *__restrict__ M, const double *__restrict__ v, double *__restrict__ out, int p) {
    const int row = blockIdx.x * (blockDim.x / 32) + (threadIdx.x >> 5), lane = threadIdx.x & 31;
    if (row >= p) return;
    const float *base = M + d_index(row, row, pad4(p));
    double sum = 0.0;
    for (int j = lane; j < p - row; j += 32) sum = __dadd_rn(sum, __dmul_rn((double)base[j], v[row + j]));
#pragma unroll
    for (int offset = 16; offset > 0; offset >>= 1) sum = __dadd_rn(sum, __shfl_down_sync(0xffffffffu, sum, offset));
    if (lane == 0) out[row] = sum;
}

// out[j] += sum over i < j of M[i][j] v[i] (the part left of the diagonal), one thread for a column, the rows in order.
// Launch: grid ceil(p / 128), 128 threads.
__global__ void tk_symv_columns(const float *__restrict__ M, const double *__restrict__ v, double *__restrict__ out, int p) {
    const int j = blockIdx.x * blockDim.x + threadIdx.x;
    if (j >= p) return;
    double sum = 0.0;
    const int ld = pad4(p);
    for (int band = 0; band * TILE_I < p && band * TILE_I < j; band++) {
        const int first = band * TILE_I, last = min(first + TILE_I, j);
        const float *base = M + d_index(first, j, ld);
        const size_t stride = (size_t)(ld - first);
        for (int i = first; i < last; i++) sum = __dadd_rn(sum, __dmul_rn((double)base[(size_t)(i - first) * stride], v[i]));
    }
    out[j] = __dadd_rn(out[j], sum);
}

}   // extern "C"


// ---- F of the structure for the reflections, in double: what tk_rows of rows.cpp makes without the derivatives, with the same
// operations in the same order (the series of `wave`, the sums over the operations, the atoms of a type and the types), none of them
// fused (-fmad=false) and no function of the library: the F of the card is the F of the CPU to the last bit (docs/findings/gpu.md).
// One thread for each reflection.

#define TK_TWO_PI 6.283185307179586476925286766559
#define TK_TWO_PI_SQ 19.739208802178717237668981999752
#define TK_ROUND 6755399441055744.0

__device__ __forceinline__ long long tk_bits(double v) { return __double_as_longlong(v); }
__device__ __forceinline__ double tk_from_bits(long long i) { return __longlong_as_double(i); }
__device__ __forceinline__ double tk_clamp(double a) { return a < -700.0 ? -700.0 : (a > 700.0 ? 700.0 : a); }

__device__ __forceinline__ void tk_wave(double x, double a, double &re, double &im) {
    // x = k / 4 + t, |t| <= 1/8 (exact subtraction), y = 2 pi t in [-pi/4, pi/4]
    double kr = 4.0 * x + TK_ROUND;
    long long k = tk_bits(kr);
    double t = x - 0.25 * (kr - TK_ROUND);
    double y = TK_TWO_PI * t, y2 = y * y;
    // the series of sin to y^17 and of cos to y^16 (what is left out is below 1e-17 on this range)
    double s = 1.0 / 355687428096000.0;
    s = s * y2 - 1.0 / 1307674368000.0;
    s = s * y2 + 1.0 / 6227020800.0;
    s = s * y2 - 1.0 / 39916800.0;
    s = s * y2 + 1.0 / 362880.0;
    s = s * y2 - 1.0 / 5040.0;
    s = s * y2 + 1.0 / 120.0;
    s = s * y2 - 1.0 / 6.0;
    s = s * y2 * y + y;
    double c = 1.0 / 20922789888000.0;
    c = c * y2 - 1.0 / 87178291200.0;
    c = c * y2 + 1.0 / 479001600.0;
    c = c * y2 - 1.0 / 3628800.0;
    c = c * y2 + 1.0 / 40320.0;
    c = c * y2 - 1.0 / 720.0;
    c = c * y2 + 1.0 / 24.0;
    c = c * y2 * y2 - 0.5 * y2 + 1.0;
    // the quadrant: odd k swaps them, bit 1 of k (k + 1 for the cosine) changes the sign
    long long odd = -(k & 1);
    long long cb = tk_bits(c), sb = tk_bits(s);
    long long co = (cb & ~odd) | (sb & odd), si = (sb & ~odd) | (cb & odd);
    co ^= (long long)((unsigned long long)((k + 1) & 2) << 62);
    si ^= (long long)((unsigned long long)(k & 2) << 62);
    // exp(a) = 2^n exp(r), |r| <= ln(2) / 2, by the series to r^13 (relative error 4e-18 before rounding)
    double nr = a * 1.4426950408889634073599 + TK_ROUND;
    long long n = tk_bits(nr) - tk_bits(TK_ROUND);
    double nd = nr - TK_ROUND;
    double r = (a - nd * 6.93145751953125e-1) - nd * 1.42860682030941723212e-6;
    double e = 1.0 / 6227020800.0;
    e = e * r + 1.0 / 479001600.0;
    e = e * r + 1.0 / 39916800.0;
    e = e * r + 1.0 / 3628800.0;
    e = e * r + 1.0 / 362880.0;
    e = e * r + 1.0 / 40320.0;
    e = e * r + 1.0 / 5040.0;
    e = e * r + 1.0 / 720.0;
    e = e * r + 1.0 / 120.0;
    e = e * r + 1.0 / 24.0;
    e = e * r + 1.0 / 6.0;
    e = e * r + 0.5;
    e = e * r + 1.0;
    e = e * r + 1.0;
    e *= tk_from_bits((n + 1023) << 52);
    re = tk_from_bits(co) * e;
    im = tk_from_bits(si) * e;
}

extern "C" {

__global__ void __launch_bounds__(128) tk_fc_double(const int *__restrict__ hkl, const double *__restrict__ f0,
        const double *__restrict__ d_star_sq, const double *__restrict__ add, const double *__restrict__ x,
        const double *__restrict__ y, const double *__restrict__ z, const double *__restrict__ u, const double *__restrict__ u_iso,
        const double *__restrict__ occ, const double *__restrict__ weight, const long long *__restrict__ type_start,
        const double *__restrict__ fp, const double *__restrict__ fdp, const double *__restrict__ rot,
        const double *__restrict__ trans, const double *__restrict__ t_inv, double *__restrict__ f_out,
        double *__restrict__ i_out, int n, int na, int ns, int nt, int centric, int n_ltr, int any_iso) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    const double h = hkl[3 * i], k = hkl[3 * i + 1], l = hkl[3 * i + 2];
    const double centring = (double)n_ltr;
    double c_re = 0.0, c_im = 0.0;
    if (centric) tk_wave(h * t_inv[0] + k * t_inv[1] + l * t_inv[2], 0.0, c_re, c_im);
    const double b_iso = -TK_TWO_PI_SQ * d_star_sq[i];
    double fr = 0.0, fi = 0.0;
    for (int t = 0; t < nt; t++) {
        double a = 0.0, b = 0.0;
        for (long long j = type_start[t]; j < type_start[t + 1]; j++) {
            double sr = 0.0, si = 0.0;
            for (int s = 0; s < ns; s++) {
                const double *R = rot + 9 * s, *T = trans + 3 * s;
                const double h1 = h * R[0] + k * R[3] + l * R[6], h2 = h * R[1] + k * R[4] + l * R[7],
                             h3 = h * R[2] + k * R[5] + l * R[8];
                const double ht = h * T[0] + k * T[1] + l * T[2];
                const double q11 = -TK_TWO_PI_SQ * h1 * h1, q22 = -TK_TWO_PI_SQ * h2 * h2, q33 = -TK_TWO_PI_SQ * h3 * h3,
                             q12 = -2 * TK_TWO_PI_SQ * h1 * h2, q13 = -2 * TK_TWO_PI_SQ * h1 * h3,
                             q23 = -2 * TK_TWO_PI_SQ * h2 * h3;
                const double e = q11 * u[j] + q22 * u[na + j] + q33 * u[2 * na + j] + q12 * u[3 * na + j]
                    + q13 * u[4 * na + j] + q23 * u[5 * na + j];
                double re, im;
                tk_wave(h1 * x[j] + h2 * y[j] + h3 * z[j] + ht, tk_clamp(e), re, im);
                if (s == 0) { sr = re; si = im; }
                else { sr += re; si += im; }
            }
            double scale;
            if (any_iso) {
                double re, im;
                tk_wave(0.0, tk_clamp(b_iso * u_iso[j]), re, im);
                scale = centring * weight[j] * re;
            } else {
                scale = centring * weight[j];
            }
            const double w = scale * occ[j];
            a += w * sr;
            b += w * si;
        }
        if (centric) {
            const double p = a + (c_re * a + c_im * b), q = b + (c_im * a - c_re * b);
            a = p; b = q;
        }
        const double ffr = f0[nt * i + t] + fp[t], ffi = fdp[t];
        fr += ffr * a - ffi * b;
        fi += ffr * b + ffi * a;
    }
    if (add) { fr += add[2 * i]; fi += add[2 * i + 1]; }
    f_out[2 * i] = fr; f_out[2 * i + 1] = fi;
    i_out[i] = fr * fr + fi * fi;
}

}   // extern "C"
