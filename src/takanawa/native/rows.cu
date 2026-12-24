// The rows of the normal equations on an NVIDIA GPU (docs/findings/gpu.md): what native/rows.cpp (`tk_rows_single`,
// `tk_weigh_float`) makes on the CPU, made on the card, so that the rows (n x p float32) never go through the bus.
//
// For a block of reflections, in the order of the blocks and in one stream:
//   tk_rows_f       one warp per reflection: F and I = |F|^2 in float (the sums over the atoms of a type in double), then the
//                   derivatives of I with respect to the parameters of every atom (the 3 coordinates, the isotropic U, the
//                   occupancy, the 6 U*: 12 floats, three float4, for each atom, in the order of the atoms of the kernel, written
//                   through shared memory 32 atoms at a time so that a warp writes a stretch of 1.5 KB) into `grad` (row of the
//                   reflection, 12 n_atoms floats), and the weight and the other per-reflection numbers of the least squares
//                   (`RowInfo`: the weight, the multiplier and the extra columns of the extinction or SWAT);
//   tk_rows_heavy   the columns of the independent parameters that the Jacobian makes of many columns of `grad` (a free variable
//                   of a disorder, say): a warp for each of them and each row;
//   tk_rows_gather  one thread per column of the rows, the rows of a segment of 64 in a loop: the column of the independent
//                   parameter as the sum of the columns of `grad` that the Jacobian (a sparse matrix, by independent parameter)
//                   names, multiplied by the correction, then by sqrt(w) into `rows`; the sums yo = sum w fo g and yc = sum w c g
//                   (double) of the segment into `y_part`;
//   tk_rows_sums    the sums of the segments, in the order of the segments, added to yo and yc.
// The product of the block is then made by tk_product_upper (product.cu) from `rows`, and added to the sum D.
//
// The order of every addition is fixed in this file, so that the result is the same on every card and in every run: a warp
// sums the atoms of a type in a fixed order (the lane j takes the atoms j, j + 32, ...; the lanes are added by a butterfly in
// fixed order), the operations of the group and the entries of the Jacobian are added in their order, nothing is atomic, and
// no compiler fusion happens (compiled with -fmad=false; every fused multiply-add is an explicit fmaf).  The functions of
// the library of CUDA (sinf, expf) are not used: the sine, the cosine and the exponential are the series of rows.cpp.
//
// The phase 2 pi (h . R x + h . t) of an atom and an operation is made in integers: the coordinates and the translations are
// fixed-point numbers of 32 bits (turns, modulo 1: 2^-32 per unit, a coordinate is moved by 1e-10 of the cell at most, the same
// for F and for its derivatives), h . R is an integer, and the product wraps around modulo 2^32, which is the integer number of
// turns that float cannot hold, taken off exactly (docs/findings/fp32.md, `Jp`).
//
// Compile (scripts/build_ptx.sh rows):  nvcc -ptx -arch=compute_61 -fmad=false -O3 rows.cu -o rows.ptx

typedef unsigned int u32;

#define TK_ROWS_PER_BLOCK 8         // warps (reflections) of a thread block of tk_rows_f
#define TK_SEGMENT 64               // rows of a segment of the sums yo and yc
#define TK_GATHER 128               // threads of a block of tk_rows_gather
#define TK_MAX_LINES 32             // lines of a measurement that the kernel takes
#define TK_MAX_SCALES 16            // scales (the domains of a twin: 1 and the fractions) that it takes
#define TK_MAX_OPS 16               // the operations of a group without the inversion and the centring that the kernel takes (all but
                                    // the highest cubic groups: 12 and fewer are the rest of the 230, 24 at most)
#define TK_LIGHT 4                  // a column of the rows with at most this many entries of the Jacobian is gathered by one thread

#define TWO_PI_F 6.2831855f
#define TWO_PI_SQ_F 19.739208f

// what is known of a reflection after F: what tk_rows_gather needs of it
struct RowInfo {
    double wo, wc;          // w fo, w c: the weights of the sums yo and yc
    double scale;           // the multiplier of the row (the extinction's (m + m^3) / 2, SWAT's A^2; 1 without them)
    double extra1, extra2;  // what is added to the columns `column1` and `column2` of the row (the extinction's, SWAT's)
    float root;             // sqrt(w)
    float pad;
};

struct RowsParams {
    // per reflection (the lines of the run)
    const int *hkl;                 // [n][3]
    const double *d_star_sq;        // [n]
    const double *f0;               // [n][n_types]
    const double *fo, *sigma;       // [n]
    const float *add;               // [n][2] or null: the complex number added to F (ABIN)
    const double *k1, *k2, *k3;     // [n]: the extinction's q (k1), SWAT's A, dA/dg, dA/dU
    // the lines of a measurement (a twin, HKLF 5 data): `hkl`, `d_star_sq`, `f0` and `add` are those of the lines; with no `line_start`
    // a measurement is one line, the one of its own number
    const int *line_start;          // [n + 1]: the first line of each measurement (null: one line each)
    const int *line_kind;           // [lines]: the number of the scale of each line (the fraction that it is of)
    const int *label_rel;           // [n]: the line (counted from the first of the measurement) that names it, for the fractions
    const unsigned char *line_absent;   // [lines] or null: 1 for a line that the centring extinguishes (I = 0, no derivative)
    // the atoms (sorted by type), n_atoms_pad apart for the 6 U
    const u32 *x, *y, *z;           // fixed-point turns (2^-32)
    const float *u;                 // [6][n_atoms_pad]
    const float *u_iso, *occ, *weight;
    const int *type_start;          // [n_types + 1]
    const double *fp, *fdp;         // [n_types]
    const int *c_site, *c_uiso, *c_uaniso, *c_occ;
    const int *aniso;               // 1 for an atom with U* (the others have none: u = 0)
    // the operations of the group (the inversion and the centring are not among them)
    const int *rot;                 // [n_ops][9]
    const u32 *trans;               // [n_ops][3] fixed-point turns
    u32 t_inv[4];                   // the translation of the inversion, fixed-point turns
    // the Jacobian, by independent parameter: the entries (full column, value) in the order of the columns
    const int *j_ptr, *j_col;
    const float *j_val;
    const int *j_heavy;             // [n_rows]: the number of the heavy column of the row (more than TK_LIGHT entries), else -1
    const int *heavy_row;           // [n_heavy]: the column of the rows of each heavy one
    // outputs and work
    float *grad;                    // [rows of a block][n_grad = 12 n_atoms]
    float *heavy;                   // [rows of a block][n_heavy]
    float *rows;                    // [rows of a block][n_rows]
    double *yo, *yc;                // [n_rows]: the sums over the blocks
    double *y_part;                 // [segments of a block][2][n_rows]
    RowInfo *info;                  // [n]
    double *calc, *mixed, *mult, *weights;      // [n]: the calculated intensity, I, the extinction's m, the weight
    int *flag;                      // 1 where a value left float's range (written, never read, on the card)
    double *frac;                   // [n][n_frac]: what each refined fraction's column is given (the sum of its lines less the first one's)
    double scales[16];              // the scale of each domain (1 - the sum of the fractions, the fractions)
    double scale, a, b, x_ext;      // the scale factor, the weighting scheme (a, b), the extinction x
    int n_atoms, n_atoms_pad, n_ops, n_types, centric, n_ltr, any_iso, mode;    // mode: 0, 1 extinction, 2 SWAT
    int n_grad, n_rows, start, count, weigh, column1, column2, n_segments, n_heavy;
    int n_scales, n_frac;
    int frac_k[8], frac_col[8];     // the refined fractions: the number of the scale and the column of the rows
    int pad_[2];
};

// ---- the series of rows.cpp, in float (cos, sin of 2 pi x for |x| <= 1/2 turn, and exp(a) for |a| <= 80)

__device__ __forceinline__ float tk_clamp(float a) { return a < -80.0f ? -80.0f : (a > 80.0f ? 80.0f : a); }

// exp(a), by 2^n exp(r), |r| <= ln(2) / 2
__device__ __forceinline__ float tk_exp(float a) {
    const float ROUND_F = 12582912.0f;                              // 1.5 * 2^23: adding it rounds to an integer
    const float nr = a * 1.44269504f + ROUND_F;
    const int n = __float_as_int(nr) - __float_as_int(ROUND_F);
    const float nd = nr - ROUND_F;
    const float r = (a - nd * 0.693359375f) + nd * 2.12194440e-4f;
    float e = 1.0f / 5040.0f;
    e = fmaf(e, r, 1.0f / 720.0f);
    e = fmaf(e, r, 1.0f / 120.0f);
    e = fmaf(e, r, 1.0f / 24.0f);
    e = fmaf(e, r, 1.0f / 6.0f);
    e = fmaf(e, r, 0.5f);
    e = fmaf(e, r, 1.0f);
    e = fmaf(e, r, 1.0f);
    return e * __int_as_float((n + 127) << 23);
}

// cos and sin of 2 pi x (|x| <= 1/2)
__device__ __forceinline__ void tk_cis(float x, float &re, float &im) {
    const float ROUND_F = 12582912.0f;
    const float kr = 4.0f * x + ROUND_F;
    const int k = __float_as_int(kr);
    const float t = x - 0.25f * (kr - ROUND_F);                     // |t| <= 1/8, exact
    const float y = TWO_PI_F * t, y2 = y * y;
    float s = 1.0f / 362880.0f;
    s = fmaf(s, y2, -1.0f / 5040.0f);
    s = fmaf(s, y2, 1.0f / 120.0f);
    s = fmaf(s, y2, -1.0f / 6.0f);
    s = fmaf(s * y2, y, y);
    float c = -1.0f / 3628800.0f;
    c = fmaf(c, y2, 1.0f / 40320.0f);
    c = fmaf(c, y2, -1.0f / 720.0f);
    c = fmaf(c, y2, 1.0f / 24.0f);
    c = fmaf(c * y2, y2, fmaf(-0.5f, y2, 1.0f));
    // the quadrant: odd k swaps them, bit 1 of k (k + 1 for the cosine) changes the sign
    const int odd = -(k & 1);
    const int cb = __float_as_int(c), sb = __float_as_int(s);
    int co = (cb & ~odd) | (sb & odd), si = (sb & ~odd) | (cb & odd);
    co ^= ((k + 1) & 2) << 30;
    si ^= (k & 2) << 30;
    re = __int_as_float(co);
    im = __int_as_float(si);
}

// fixed-point turns (modulo 1) as float turns in [-1/2, 1/2): the integer number of turns is gone, and the rounding is that of
// converting the exact fraction to float
__device__ __forceinline__ float tk_turns(u32 phase) {
    return (float)(int)phase * __int_as_float(0x2F800000);          // 2^-32
}

// What of an operation s of the group the reflection (h, k, l) needs, made once for each reflection and kept in shared memory:
// the integers h . R (the columns of the rotation), the phase h . t, and the coefficients of the exponent and of the derivatives.
struct __align__(16) Op {
    int d1, d2, d3;
    u32 ht;
    float q11, q22, q33, q12, q13, q23;
    float pad[2];
};

__device__ __forceinline__ Op tk_op(const RowsParams &P, int s, int h, int k, int l) {
    const int *R = P.rot + 9 * s;
    const u32 *T = P.trans + 3 * s;
    Op o;
    o.d1 = h * __ldg(R) + k * __ldg(R + 3) + l * __ldg(R + 6);
    o.d2 = h * __ldg(R + 1) + k * __ldg(R + 4) + l * __ldg(R + 7);
    o.d3 = h * __ldg(R + 2) + k * __ldg(R + 5) + l * __ldg(R + 8);
    o.ht = (u32)h * __ldg(T) + (u32)k * __ldg(T + 1) + (u32)l * __ldg(T + 2);
    const float h1 = (float)o.d1, h2 = (float)o.d2, h3 = (float)o.d3;
    o.q11 = -TWO_PI_SQ_F * h1 * h1;
    o.q22 = -TWO_PI_SQ_F * h2 * h2;
    o.q33 = -TWO_PI_SQ_F * h3 * h3;
    o.q12 = -2 * TWO_PI_SQ_F * h1 * h2;
    o.q13 = -2 * TWO_PI_SQ_F * h1 * h3;
    o.q23 = -2 * TWO_PI_SQ_F * h2 * h3;
    o.pad[0] = o.pad[1] = 0.0f;
    return o;
}

struct Atom {
    u32 x, y, z;
    float u[6];
    bool aniso;
};

__device__ __forceinline__ Atom tk_atom(const RowsParams &P, int j) {
    Atom a;
    a.x = __ldg(P.x + j);
    a.y = __ldg(P.y + j);
    a.z = __ldg(P.z + j);
    const int pad = P.n_atoms_pad;
    a.aniso = __ldg(P.aniso + j) != 0;
#pragma unroll
    for (int d = 0; d < 6; d++) a.u[d] = __ldg(P.u + d * pad + j);
    return a;
}

// z_js = exp(2 pi i phase) exp(a) of the atom for the operation o
__device__ __forceinline__ void tk_term(const Op &o, const Atom &a, float &zr, float &zi) {
    const u32 phase = (u32)o.d1 * a.x + (u32)o.d2 * a.y + (u32)o.d3 * a.z + o.ht;
    const float turns = tk_turns(phase);
    if (a.aniso) {
        float e = o.q11 * a.u[0];
        e = fmaf(o.q22, a.u[1], e);
        e = fmaf(o.q33, a.u[2], e);
        e = fmaf(o.q12, a.u[3], e);
        e = fmaf(o.q13, a.u[4], e);
        e = fmaf(o.q23, a.u[5], e);
        float c, s;
        tk_cis(turns, c, s);
        const float factor = tk_exp(tk_clamp(e));
        zr = c * factor;
        zi = s * factor;
    } else {                        // the isotropic atom has no U*: exp(0) = 1, which the series gives exactly
        tk_cis(turns, zr, zi);
    }
}

// the isotropic factor and the weight of the atom: L w T (T = exp(-2 pi^2 d*^2 U), only where an atom has an isotropic U)
__device__ __forceinline__ float tk_scale(const RowsParams &P, int j, float ds, float centring) {
    if (P.any_iso) {
        const float u = __ldg(P.u_iso + j);
        const float e = u != 0.0f ? tk_exp(tk_clamp(-TWO_PI_SQ_F * ds * u)) : 1.0f;
        return centring * __ldg(P.weight + j) * e;
    }
    return centring * __ldg(P.weight + j);
}

__device__ __forceinline__ double tk_warp_sum(double v) {
    for (int offset = 16; offset > 0; offset >>= 1) v = __dadd_rn(v, __shfl_xor_sync(0xffffffffu, v, offset));
    return v;
}

#ifndef TK_F_MINB
#define TK_F_MINB 4             // thread blocks per multiprocessor that the register count of tk_rows_f must allow
#endif
extern "C" __global__ void __launch_bounds__(32 * TK_ROWS_PER_BLOCK, TK_F_MINB)
tk_rows_f(const RowsParams P) {
    __shared__ Op table[TK_ROWS_PER_BLOCK][TK_MAX_OPS];
    __shared__ float4 tile[TK_ROWS_PER_BLOCK][96];          // the derivatives of 32 atoms on their way to `grad`
    __shared__ double sums[TK_ROWS_PER_BLOCK][TK_MAX_SCALES];      // the intensities of the lines of a measurement, by scale
    __shared__ double line_i[TK_ROWS_PER_BLOCK][TK_MAX_LINES];     // and one by one
    const int w = threadIdx.x >> 5;
    const int warp = blockIdx.x * TK_ROWS_PER_BLOCK + w;
    if (warp >= P.count) return;
    const int lane = threadIdx.x & 31;
    const int i = P.start + warp;                           // the measurement
    const bool multi = P.line_start != 0;
    const int first_line = multi ? __ldg(P.line_start + i) : i;
    const int n_lines = multi ? __ldg(P.line_start + i + 1) - first_line : 1;
    const float centring = (float)P.n_ltr;
    const int nt = P.n_types, ns = P.n_ops;
    if (lane < TK_MAX_SCALES) sums[w][lane] = 0.0;
    __syncwarp();
    // the derivatives of I with respect to the parameters of the atoms, in blocks of 12 floats in the order of the atoms: 32 atoms
    // (the lanes) at a time are put together in shared memory and written as one stretch (the blocks of 48 bytes that the lanes
    // would write one by one are what the memory system takes badly: 3 times the time of the whole rest of the kernel); the lines
    // of a measurement (a twin, HKLF 5) are added to the same stretch, in the order of the lines
    float4 *out = reinterpret_cast<float4 *>(P.grad + (size_t)warp * P.n_grad);
    bool overflow = false;
    for (int ln = 0; ln < n_lines; ln++) {
        const int line = first_line + ln;
        const bool absent = P.line_absent != 0 && __ldg(P.line_absent + line) != 0;
        const int kind = multi ? __ldg(P.line_kind + line) : 0;
        const int h = __ldg(P.hkl + 3 * line), k = __ldg(P.hkl + 3 * line + 1), l = __ldg(P.hkl + 3 * line + 2);
        const float ds = (float)__ldg(P.d_star_sq + line);
        float frf = 0.0f, fif = 0.0f, intensity = 0.0f, c_re = 0.0f, c_im = 0.0f;
        if (!absent) {
            for (int s = lane; s < ns; s += 32) table[w][s] = tk_op(P, s, h, k, l);
            __syncwarp();
            if (P.centric) {
                const u32 phase = (u32)h * P.t_inv[0] + (u32)k * P.t_inv[1] + (u32)l * P.t_inv[2];
                tk_cis(tk_turns(phase), c_re, c_im);
            }
            // F
            double fr = 0.0, fi = 0.0;
            for (int t = 0; t < nt; t++) {
                double a = 0.0, b = 0.0;
                const int j1 = __ldg(P.type_start + t + 1);
                for (int j = __ldg(P.type_start + t) + lane; j < j1; j += 32) {
                    const Atom atom = tk_atom(P, j);
                    float sr = 0.0f, si = 0.0f;
                    for (int s = 0; s < ns; s++) {
                        float zr, zi;
                        tk_term(table[w][s], atom, zr, zi);
                        sr += zr;
                        si += zi;
                    }
                    const double wgt = (double)(tk_scale(P, j, ds, centring) * __ldg(P.occ + j));
                    a = __fma_rn(wgt, (double)sr, a);
                    b = __fma_rn(wgt, (double)si, b);
                }
                a = tk_warp_sum(a);
                b = tk_warp_sum(b);
                if (P.centric) {            // S = S' + c conj(S')
                    const double p = a + ((double)c_re * a + (double)c_im * b), q = b + ((double)c_im * a - (double)c_re * b);
                    a = p;
                    b = q;
                }
                const double ffr = __ldg(P.f0 + nt * line + t) + __ldg(P.fp + t), ffi = __ldg(P.fdp + t);
                fr += ffr * a - ffi * b;
                fi += ffr * b + ffi * a;
            }
            frf = (float)fr;
            fif = (float)fi;
            if (P.add) {
                frf += __ldg(P.add + 2 * line);
                fif += __ldg(P.add + 2 * line + 1);
            }
            intensity = frf * frf + fif * fif;
            if (!(intensity <= 3.0e38f)) overflow = true;
        }
        if (lane == 0) {
            sums[w][kind] += (double)intensity;
            line_i[w][ln] = (double)intensity;
        }
        const float factor = multi ? (float)(absent ? 0.0 : P.scales[kind]) : 1.0f;
        if (absent && ln > 0) {
            __syncwarp();
            continue;
        }

        for (int t = 0; t < nt; t++) {
            const float ffr = (float)(__ldg(P.f0 + nt * line + t) + __ldg(P.fp + t)), ffi = (float)__ldg(P.fdp + t);
            float qr = frf * ffr + fif * ffi, qi = frf * ffi - fif * ffr;
            if (P.centric) {            // + conj(conj(F) ff c)
                const float pr = qr * c_re - qi * c_im, pi = qr * c_im + qi * c_re;
                qr += pr;
                qi -= pi;
            }
            qr *= 2.0f;
            qi *= 2.0f;
            const int j1 = __ldg(P.type_start + t + 1);
            for (int j0 = __ldg(P.type_start + t); j0 < j1; j0 += 32) {
                const int j = j0 + lane;
                float4 b0 = make_float4(0.0f, 0.0f, 0.0f, 0.0f), b1 = b0, b2 = b0;
                if (j < j1 && !absent) {
                    const int cs = __ldg(P.c_site + j), cu = __ldg(P.c_uaniso + j), ci = __ldg(P.c_uiso + j), co = __ldg(P.c_occ + j);
                    if (cs >= 0 || cu >= 0 || ci >= 0 || co >= 0) {
                        const Atom atom = tk_atom(P, j);
                        float g0 = 0.0f, g1 = 0.0f, g2 = 0.0f, g3 = 0.0f, g4 = 0.0f, g5 = 0.0f, g6 = 0.0f, g7 = 0.0f, g8 = 0.0f;
                        float sr = 0.0f, si = 0.0f;
                        for (int s = 0; s < ns; s++) {
                            const Op o = table[w][s];
                            float zr, zi;
                            tk_term(o, atom, zr, zi);
                            sr += zr;
                            si += zi;
                            const float re = qr * zr - qi * zi, im = qr * zi + qi * zr;
                            g0 = fmaf(-TWO_PI_F * (float)o.d1, im, g0);
                            g1 = fmaf(-TWO_PI_F * (float)o.d2, im, g1);
                            g2 = fmaf(-TWO_PI_F * (float)o.d3, im, g2);
                            g3 = fmaf(o.q11, re, g3);
                            g4 = fmaf(o.q22, re, g4);
                            g5 = fmaf(o.q33, re, g5);
                            g6 = fmaf(o.q12, re, g6);
                            g7 = fmaf(o.q13, re, g7);
                            g8 = fmaf(o.q23, re, g8);
                        }
                        const float scale_j = tk_scale(P, j, ds, centring);
                        const float occ = __ldg(P.occ + j);
                        float wj = scale_j * occ;
                        const float pj = scale_j * (qr * sr - qi * si);
                        if (multi) wj *= factor;            // (the line's share of the measurement's derivatives)
                        b0 = make_float4(wj * g0, wj * g1, wj * g2, -TWO_PI_SQ_F * ds * occ * pj);   // x, y, z, the isotropic U
                        b1 = make_float4(pj, wj * g3, wj * g4, wj * g5);                               // the occupancy, U11, U22, U33
                        b2 = make_float4(wj * g6, wj * g7, wj * g8, 0.0f);                             // U12, U13, U23
                        if (multi) {                        // (the isotropic U and the occupancy have no wj in them)
                            b0.w *= factor;
                            b1.x *= factor;
                        }
                    }
                }
#ifdef TK_NO_WRITE
                if (b0.x + b1.x + b2.x == 1234.5f) out[0] = b0;
                continue;
#endif
                tile[w][3 * lane] = b0;
                tile[w][3 * lane + 1] = b1;
                tile[w][3 * lane + 2] = b2;
                __syncwarp();
                const int count = min(32, j1 - j0);
                for (int e = lane; e < 3 * count; e += 32) {
                    float4 v = tile[w][e];
                    if (ln > 0) {
                        const float4 before = out[3 * j0 + e];
                        v = make_float4(before.x + v.x, before.y + v.y, before.z + v.z, before.w + v.w);
                    }
                    out[3 * j0 + e] = v;
                }
                __syncwarp();
            }
        }
        __syncwarp();
    }

    // the numbers of the measurement for the least squares (double, as numpy makes them in native_rows.build): the intensity of the
    // measurement is the sum of the intensities of its lines by the scales of their fractions
    double I = 0.0;
    for (int q = 0; q < P.n_scales; q++) I += sums[w][q] * P.scales[q];
    double calc, m = 1.0, scale = 1.0, extra1 = 0.0, extra2 = 0.0;
    if (P.mode == 1) {              // the extinction: m = (1 + q x I)^(-1/2), Fc^2 = m I
        const double q = P.k1[i];
        m = 1.0 / sqrt(1.0 + q * P.x_ext * I);
        calc = m * I;
        scale = (m + m * m * m) / 2.0;
        extra1 = -(0.5 * q * I * I * (m * m * m));
    } else if (P.mode == 2) {       // SWAT: Fc^2 = A^2 I
        const double A = P.k1[i];
        calc = A * A * I;
        scale = A * A;
        extra1 = 2.0 * A * P.k2[i] * I;
        extra2 = 2.0 * A * P.k3[i] * I;
    } else {
        calc = I;
    }
    const double fo = P.fo[i], sg = P.sigma[i];
    const double pp = ((fo > 0.0 ? fo : 0.0) + 2.0 * P.scale * calc) / 3.0;
    const double ap = P.a * pp;
    const double wt = 1.0 / (sg * sg + ap * ap + P.b * P.scale * m * pp);
    if (lane == 0) {
        if (overflow || !(wt == wt) || !(calc == calc)) *P.flag = 1;
        RowInfo r;
        r.wo = wt * fo;
        r.wc = wt * calc;
        r.scale = scale;
        r.extra1 = extra1;
        r.extra2 = extra2;
        r.root = (float)sqrt(wt);
        r.pad = 0.0f;
        P.info[i] = r;
        P.calc[i] = calc;
        P.mixed[i] = I;
        P.mult[i] = m;
        P.weights[i] = wt;
        // the columns of the fractions: the sum of the lines of the fraction less that of the first domain, which is the naming line
        // alone where that is of the first domain (native_rows.Lines.fraction_columns)
        for (int q = 0; q < P.n_frac; q++) {
            const int label = __ldg(P.label_rel + i);
            const double first = __ldg(P.line_kind + first_line + label) == 0 ? line_i[w][label] : sums[w][0];
            P.frac[(size_t)i * P.n_frac + q] = sums[w][P.frac_k[q]] - first;
        }
    }
}

// The heavy columns: for the row `row` of the block and the heavy column h, the sum of the entries of the Jacobian's row (a
// warp: the entries j, j + 32, ... of each lane in order, the lanes added by a butterfly in fixed order).
extern "C" __global__ void tk_rows_heavy(const RowsParams P) {
    const int pair = blockIdx.x * 8 + (threadIdx.x >> 5);
    if (pair >= P.count * P.n_heavy) return;
    const int lane = threadIdx.x & 31;
    const int row = pair / P.n_heavy, h = pair - row * P.n_heavy;
    const int r = P.heavy_row[h];
    const float *g = P.grad + (size_t)row * P.n_grad;
    float v = 0.0f;
    for (int e = P.j_ptr[r] + lane; e < P.j_ptr[r + 1]; e += 32) v = fmaf(P.j_val[e], g[P.j_col[e]], v);
    for (int offset = 16; offset > 0; offset >>= 1) v = __fadd_rn(v, __shfl_xor_sync(0xffffffffu, v, offset));
    if (lane == 0) P.heavy[(size_t)row * P.n_heavy + h] = v;
}

// Column r (an independent parameter) of the rows of the segment blockIdx.y of the block: the gather of the columns of `grad`
// in the order of the Jacobian's entries, the correction, and with `weigh` the multiplication by sqrt(w) and the sums.
extern "C" __global__ void __launch_bounds__(TK_GATHER)
tk_rows_gather(const RowsParams P) {
    __shared__ float4 shared[TK_SEGMENT * 3];
    const int first = blockIdx.y * TK_SEGMENT, last = min(first + TK_SEGMENT, P.count);
    for (int i = threadIdx.x; i < (last - first) * 3; i += TK_GATHER)
        shared[i] = reinterpret_cast<const float4 *>(P.info + P.start + first)[i];
    __syncthreads();
    const RowInfo *info = reinterpret_cast<const RowInfo *>(shared);
    const int r = blockIdx.x * TK_GATHER + threadIdx.x;
    if (r >= P.n_rows) return;
    const int e0 = P.j_ptr[r], e1 = P.j_ptr[r + 1], heavy = P.j_heavy[r];
    int column[TK_LIGHT];
    float value[TK_LIGHT];
#pragma unroll
    for (int k = 0; k < TK_LIGHT; k++) {
        column[k] = e0 + k < e1 && heavy < 0 ? P.j_col[e0 + k] : 0;
        value[k] = e0 + k < e1 && heavy < 0 ? P.j_val[e0 + k] : 0.0f;
    }
    const float *__restrict__ g = P.grad + (size_t)first * P.n_grad;
    const float *__restrict__ h = P.heavy + (size_t)first * P.n_heavy + (heavy < 0 ? 0 : heavy);
    float *__restrict__ out = P.rows + (size_t)first * P.n_rows + r;
    double yo = 0.0, yc = 0.0;
#pragma unroll 4
    for (int row = 0; row < last - first; row++) {
        float v;
        if (heavy >= 0) {
            v = h[(size_t)row * P.n_heavy];
        } else {
            v = 0.0f;
#pragma unroll
            for (int k = 0; k < TK_LIGHT; k++) v = fmaf(value[k], g[(size_t)row * P.n_grad + column[k]], v);
        }
        const RowInfo q = info[row];
        for (int f = 0; f < P.n_frac; f++)
            if (r == P.frac_col[f]) v = (float)((double)v + P.frac[(size_t)(P.start + first + row) * P.n_frac + f]);
        if (P.mode) {
            double d = (double)v * q.scale;
            if (r == P.column1) d += q.extra1;
            if (r == P.column2) d += q.extra2;
            v = (float)d;
        }
        if (P.weigh) {
            yo = __fma_rn((double)v, q.wo, yo);
            yc = __fma_rn((double)v, q.wc, yc);
            v = v * q.root;
        }
        out[(size_t)row * P.n_rows] = v;
    }
    if (P.weigh) {
        P.y_part[(size_t)blockIdx.y * 2 * P.n_rows + r] = yo;
        P.y_part[((size_t)blockIdx.y * 2 + 1) * P.n_rows + r] = yc;
    }
}

// yo, yc += the sums of the segments, in the order of the segments
extern "C" __global__ void tk_rows_sums(const RowsParams P) {
    const int r = blockIdx.x * blockDim.x + threadIdx.x;
    if (r >= P.n_rows) return;
    double yo = 0.0, yc = 0.0;
    for (int s = 0; s < P.n_segments; s++) {
        yo += P.y_part[(size_t)s * 2 * P.n_rows + r];
        yc += P.y_part[((size_t)s * 2 + 1) * P.n_rows + r];
    }
    P.yo[r] += yo;
    P.yc[r] += yc;
}
