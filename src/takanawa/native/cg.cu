// The conjugate gradients of CGLS on the card (cg.py, gpu_cg.py, spec D-171): the rows of a block of reflections, as rows.cu
// made them (count x p float32, row-major, already multiplied by sqrt(w)), are kept as 16-bit integers with a scale for each
// column, and the product of the data's normal matrix with a vector is made from them in two kernels per block,
//
//   t[i] = sum over j of q[i][j] (scale[j] v[j])          (tk_cg_dot)
//   y[j] += scale[j] sum over i of q[i][j] t[i]           (tk_cg_axpy)
//
// and the cross term with the scale factor's column from the same packed rows, sum (sqrt(w) Fc) g~ (tk_cg_axpy with the t of
// tk_cg_weight), so that only the vectors v and y cross the bus in an iteration.  The order of every addition is fixed here, so the result
// does not depend on the card, on the run or on the threads of the host.  The file is compiled with -fmad=false.
//
// Compile:  scripts/build_ptx.sh cg

#define TK_GROUP 32         // columns of a group, one warp
#define TK_WARPS 8
#define TK_THREADS (TK_GROUP * TK_WARPS)

extern "C" __constant__ int tk_cg_config[2] = {TK_THREADS, TK_GROUP};

// The scale of each column of a block (the largest |element| / 32767) and the squares of the columns added to `squares`.
// Grid: (p + 31) / 32 groups of columns.
extern "C" __global__ void __launch_bounds__(TK_THREADS)
tk_cg_columns(const float *rows, float *scale, double *squares, int count, int p) {
    __shared__ float tops[TK_THREADS];
    __shared__ double sums[TK_THREADS];
    const int t = threadIdx.x, lane = t % TK_GROUP, warp = t / TK_GROUP;
    const int j = blockIdx.x * TK_GROUP + lane;
    float top = 0.0f;
    double sum = 0.0;
    if (j < p)
        for (int i = warp; i < count; i += TK_WARPS) {
            const float v = rows[(size_t)i * p + j];
            top = fmaxf(top, fabsf(v));
            sum = __dadd_rn(sum, __dmul_rn((double)v, (double)v));
        }
    tops[t] = top;
    sums[t] = sum;
    __syncthreads();
    if (warp == 0 && j < p) {
        for (int k = 1; k < TK_WARPS; k++) {
            top = fmaxf(top, tops[k * TK_GROUP + lane]);
            sum = __dadd_rn(sum, sums[k * TK_GROUP + lane]);
        }
        scale[j] = top / 32767.0f;
        squares[j] = __dadd_rn(squares[j], sum);
    }
}

// Grid: ceil(count p / 256) blocks.
extern "C" __global__ void __launch_bounds__(TK_THREADS)
tk_cg_pack(const float *rows, const float *scale, short *out, int count, int p) {
    const size_t k = (size_t)blockIdx.x * TK_THREADS + threadIdx.x;
    if (k >= (size_t)count * p) return;
    const float s = scale[k % p];
    const int q = s > 0.0f ? __float2int_rn(rows[k] / s) : 0;
    out[k] = (short)max(-32767, min(32767, q));
}

// t[i] = sqrt(w) Fc of the reflection start + i, from the numbers of the reflections that the rows' kernels left (4 x n
// doubles: Fc^2, the mixed intensity, m, w).  Grid: ceil(count / 256) blocks.
extern "C" __global__ void __launch_bounds__(TK_THREADS)
tk_cg_weight(const double *numbers, float *t_rows, int start, int count, int n) {
    const int i = blockIdx.x * TK_THREADS + threadIdx.x;
    if (i >= count) return;
    const size_t k = (size_t)start + i;
    t_rows[i] = (float)__dmul_rn(sqrt(numbers[3 * (size_t)n + k]), numbers[k]);
}

// Grid: count rows, one block each.
extern "C" __global__ void __launch_bounds__(TK_THREADS)
tk_cg_dot(const short *q, const float *scale, const float *v, float *out, int p) {
    __shared__ float sums[TK_THREADS];
    const int t = threadIdx.x;
    const short *row = q + (size_t)blockIdx.x * p;
    float sum = 0.0f;
    for (int j = t; j < p; j += TK_THREADS) sum = __fadd_rn(sum, __fmul_rn((float)row[j], __fmul_rn(scale[j], v[j])));
    sums[t] = sum;
    __syncthreads();
    for (int half = TK_THREADS / 2; half > 0; half /= 2) {
        if (t < half) sums[t] = __fadd_rn(sums[t], sums[t + half]);
        __syncthreads();
    }
    if (t == 0) out[blockIdx.x] = sums[0];
}

// Grid: (p + 31) / 32 groups of columns.
extern "C" __global__ void __launch_bounds__(TK_THREADS)
tk_cg_axpy(const short *q, const float *scale, const float *t_rows, double *y, int count, int p) {
    __shared__ float sums[TK_THREADS];
    const int t = threadIdx.x, lane = t % TK_GROUP, warp = t / TK_GROUP;
    const int j = blockIdx.x * TK_GROUP + lane;
    float sum = 0.0f;
    if (j < p)
        for (int i = warp; i < count; i += TK_WARPS)
            sum = __fadd_rn(sum, __fmul_rn((float)q[(size_t)i * p + j], t_rows[i]));
    sums[t] = sum;
    __syncthreads();
    if (warp == 0 && j < p) {
        for (int k = 1; k < TK_WARPS; k++) sum = __fadd_rn(sum, sums[k * TK_GROUP + lane]);
        y[j] = __dadd_rn(y[j], (double)__fmul_rn(scale[j], sum));
    }
}
