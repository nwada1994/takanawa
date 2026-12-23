// The product of a block of rows of the normal equations, on an NVIDIA GPU (docs/findings/gpu.md).
//
//   D[i][j] += double( sum over the rows k of A[k][i] * A[k][j] )   for i <= j
//
// A is n x p float32, row-major (leading dimension p; n <= 2048), the rows that takanawa made already multiplied by
// sqrt(w).  D is p x p double, row-major; only its upper triangle is read and written.  This is the product that the CPU
// makes with `ssyrk` and adds to the sum in double (native_rows.block_product): here one kernel makes both, so the sum over
// the blocks of rows is in double, in the order in which the blocks are launched into one stream.
//
// The order of the additions is fixed in this file, so that the result does not depend on the card, on the driver, on the
// run or on the number of threads of the host:
//   - the products are added with `fmaf` in the order of the rows 0, 1, 2, ... of the block, in chunks of TK_CHUNK rows;
//     the float sums of the chunks are added to a float total in the order of the chunks, and that total is added to D as a
//     double (the CPU's `ssyrk` adds in chunks too; one chain of 2048 float additions is five times less accurate);
//   - the file is compiled with -fmad=false, so that the compiler makes no fused multiply-add of its own; the additions of
//     this file are written with __fadd_rn and __dadd_rn, which are never contracted, and the conversions are exact;
//   - nothing is atomic, and no two thread blocks write the same element of D.
// A thread block of 256 threads makes a tile of 128 rows x 64 columns of D, 8 x 4 elements per thread (112 registers, 24 KB of
// shared memory, two thread blocks on a multiprocessor); a tile with no element on or above the diagonal ends at once.
// Compile (scripts/build_ptx.sh):  nvcc -ptx -arch=compute_61 -fmad=false -O3 product.cu -o product.ptx
// compute_61 (Pascal) is the oldest card of CUDA 12.9 that matters here; the driver compiles the PTX for any card of a
// higher compute capability when the module is loaded (CUDA C++ Programming Guide, PTX Compatibility).

#ifndef TK_BK
#define TK_BK 16            // rows of A taken in one step of the loop over the rows
#endif
#ifndef TK_CHUNK
#define TK_CHUNK 256        // rows of A added to one float sum; the float sums of the chunks are added in order (0: one sum)
#endif
#ifndef TK_TJ
#define TK_TJ 64            // columns of the tile that a thread block makes: 64 (256 threads) or 128 (512 threads)
#endif
#ifndef TK_MINB
#define TK_MINB 2           // thread blocks per multiprocessor that the register count must allow
#endif

#define TILE_I 128          // rows of the tile of D that one thread block makes
#define TX (TK_TJ / 4)      // threads along the columns of the tile; 16 along the rows; each makes 8 x 4 elements
#define THREADS (16 * TX)
#define WARPS (THREADS / 32)

extern "C" {

// What the host needs to launch the kernel (gpu.py reads it with cuModuleGetGlobal): the threads per block, the rows and the
// columns of a tile.
__constant__ int tk_config[3] = {THREADS, TILE_I, TK_TJ};

// One thread block makes the tile of TILE_I rows from row 128 * blockIdx.y and TK_TJ columns from column TK_TJ * blockIdx.x
// of D; the tiles that have no element on or above the diagonal return at once.
__global__ void __launch_bounds__(THREADS, TK_MINB)
tk_product_upper(const float *__restrict__ A, double *__restrict__ D, int n, int p) {
    const int i0 = blockIdx.y * TILE_I, j0 = blockIdx.x * TK_TJ;
    if (i0 > j0 + TK_TJ - 1) return;
    __shared__ __align__(16) float As[2][TK_BK][TILE_I];
    __shared__ __align__(16) float Bs[2][TK_BK][TK_TJ];
    const int tid = threadIdx.x, lane = tid & 31, warp = tid >> 5;
    // a warp is 8 rows x 4 columns of threads: per row of the step it reads 8 different float4 of A and 4 of B from the shared
    // memory (the layout of 2 rows x 16 columns made the same product about 15% slower: docs/findings/gpu.md, the trials)
    const int tx = (warp >> 1) * 4 + (lane & 3), ty = (warp & 1) * 8 + (lane >> 2);
    float pa[TK_BK / WARPS * 4], pb[TK_BK / WARPS * TK_TJ / 32];
    float acc[8][4], total[8][4];
#pragma unroll
    for (int i = 0; i < 8; i++)
#pragma unroll
        for (int j = 0; j < 4; j++) { acc[i][j] = 0.0f; total[i][j] = 0.0f; }

    // Load the rows k0 .. k0 + TK_BK - 1 of the two column ranges into registers (zero where there is no row or no column).
    // A warp reads one row of 128 consecutive floats per step: coalesced, and conflict-free when stored.
#define LOAD(k0)                                                                                          \
    {                                                                                                     \
        _Pragma("unroll") for (int r = 0; r < TK_BK / WARPS; r++) {                                       \
            const int k = (k0) + warp + WARPS * r;                                                        \
            const bool row = k < n;                                                                       \
            _Pragma("unroll") for (int e = 0; e < 4; e++) {                                               \
                const int c = i0 + lane + 32 * e;                                                         \
                pa[r * 4 + e] = (row && c < p) ? A[(size_t)k * p + c] : 0.0f;                             \
            }                                                                                             \
            _Pragma("unroll") for (int e = 0; e < TK_TJ / 32; e++) {                                      \
                const int c = j0 + lane + 32 * e;                                                         \
                pb[r * (TK_TJ / 32) + e] = (row && c < p) ? A[(size_t)k * p + c] : 0.0f;                  \
            }                                                                                             \
        }                                                                                                 \
    }
#define STORE(buffer)                                                                                     \
    {                                                                                                     \
        _Pragma("unroll") for (int r = 0; r < TK_BK / WARPS; r++) {                                       \
            _Pragma("unroll") for (int e = 0; e < 4; e++)                                                 \
                As[buffer][warp + WARPS * r][lane + 32 * e] = pa[r * 4 + e];                              \
            _Pragma("unroll") for (int e = 0; e < TK_TJ / 32; e++)                                        \
                Bs[buffer][warp + WARPS * r][lane + 32 * e] = pb[r * (TK_TJ / 32) + e];                   \
        }                                                                                                 \
    }

    LOAD(0);
    STORE(0);
    __syncthreads();
    int buffer = 0;
    for (int k0 = 0; k0 < n; k0 += TK_BK) {
        const bool more = k0 + TK_BK < n;
        if (more) LOAD(k0 + TK_BK);
#pragma unroll
        for (int k = 0; k < TK_BK; k++) {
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
#if TK_CHUNK > 0
        if (((k0 + TK_BK) % TK_CHUNK) == 0) {
#pragma unroll
            for (int i = 0; i < 8; i++)
#pragma unroll
                for (int j = 0; j < 4; j++) { total[i][j] = __fadd_rn(total[i][j], acc[i][j]); acc[i][j] = 0.0f; }
        }
#endif
        if (more) STORE(buffer ^ 1);
        __syncthreads();
        buffer ^= 1;
    }
#pragma unroll
    for (int i = 0; i < 8; i++) {
        const int I = i0 + ty * 4 + (i & 3) + (i >> 2) * 64;
        if (I >= p) continue;
#pragma unroll
        for (int j = 0; j < 4; j++) {
            const int J = j0 + tx * 4 + j;
            if (J >= p || J < I) continue;
            const float sum = __fadd_rn(total[i][j], acc[i][j]);
            D[(size_t)I * p + J] = __dadd_rn(D[(size_t)I * p + J], (double)sum);
        }
    }
#undef LOAD
#undef STORE
}

// D += X for the upper triangle, both p x p double: the product of a block that was made again in double on the host
// (a block of rows beyond float's range).  One thread per element.
__global__ void tk_add_upper_double(double *__restrict__ D, const double *__restrict__ X, int p) {
    const size_t index = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (index >= (size_t)p * p) return;
    const size_t i = index / p, j = index % p;
    if (j >= i) D[index] = __dadd_rn(D[index], X[index]);
}

}   // extern "C"
