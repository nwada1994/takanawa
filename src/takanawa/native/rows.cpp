// Structure factors and intensity derivatives of blocks of reflections (takanawa's own kernel).
//
// A plain C interface over arrays: no cctbx, Boost or Python headers and nothing of the C++ library, so that any
// compiler of the platform builds it and the result needs the C library only.  ctypes calls it with the GIL released
// (the blocks run in threads on every platform).
//
// For a reflection h and the operations s = (R_s, t_s) that the inversion and the centring do not give,
//     z_js = exp(2 pi i (h R_s x_j + h t_s)) exp(-2 pi^2 (h R_s) U_j (h R_s)^T),     S'_j = sum_s z_js,
// S_j = S'_j + c conj(S'_j) for a centric group (c = exp(2 pi i h t_inv)), S_j = S'_j otherwise, and
//     F = L sum_j ff_j w_j occ_j T_j S_j        (L: centring factor, ff = f0 + f' + i f'', T: isotropic U)
// as smtbx's structure_factors/direct/standard_xray.h has it.  The derivatives of I = |F|^2 are taken in real
// arithmetic once F is known:  dI = 2 Re(conj(F) dF) = 2 L w occ T Re(Q_j dS'_j),
//     Q = conj(F) ff + c_ conj(conj(F) ff),  c_ = conj(c) for a centric group and 0 otherwise.
//
// The loops over the atoms are written for the compiler's vectoriser: no calls of libm, no branches.

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#if defined(_WIN32)
#define TK_API extern "C" __declspec(dllexport)
#else
#define TK_API extern "C" __attribute__((visibility("default")))
#endif
#if defined(_MSC_VER) && !defined(__clang__)
#define RESTRICT __restrict
#else
#define RESTRICT __restrict__
#endif
// GCC does not vectorise the loops of the derivatives (eleven arrays, some of them of one block of memory: it does not see
// that they do not overlap) without this, and up to GCC 14 not the loop of the waves of the atoms in single precision (a tenth of a
// run); clang does.  The loops are element by element, so the bits are the same.
#if defined(__GNUC__) && !defined(__clang__)
#define TK_NO_ALIAS _Pragma("GCC ivdep")
#else
#define TK_NO_ALIAS
#endif

namespace {

const double TWO_PI = 6.283185307179586476925286766559;
const double TWO_PI_SQ = 19.739208802178717237668981999752;     // 2 pi^2
const double ROUND = 6755399441055744.0;                        // 1.5 * 2^52: adding it rounds to an integer

inline int64_t bits(double x) { int64_t i; memcpy(&i, &x, 8); return i; }
inline double from_bits(int64_t i) { double x; memcpy(&x, &i, 8); return x; }

// cos and sin of 2 pi x (x: turns, |x| < 2^40), and exp(a), multiplied; a in [-708, 708]
inline void wave(double x, double a, double &re, double &im) {
    // x = k / 4 + t, |t| <= 1/8 (exact subtraction), y = 2 pi t in [-pi/4, pi/4]
    double kr = 4.0 * x + ROUND;
    int64_t k = bits(kr);
    double t = x - 0.25 * (kr - ROUND);
    double y = TWO_PI * t, y2 = y * y;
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
    int64_t odd = -(k & 1);
    int64_t cb = bits(c), sb = bits(s);
    int64_t co = (cb & ~odd) | (sb & odd), si = (sb & ~odd) | (cb & odd);
    co ^= ((k + 1) & 2) << 62;
    si ^= (k & 2) << 62;
    // exp(a) = 2^n exp(r), |r| <= ln(2) / 2, by the series to r^13 (relative error 4e-18 before rounding)
    double nr = a * 1.4426950408889634073599 + ROUND;
    int64_t n = bits(nr) - bits(ROUND);
    double nd = nr - ROUND;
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
    e *= from_bits((n + 1023) << 52);
    re = from_bits(co) * e;
    im = from_bits(si) * e;
}

inline double clamp(double a) { return a < -700.0 ? -700.0 : (a > 700.0 ? 700.0 : a); }

// The same in single precision (the rows of the least squares, docs/findings/fp32.md): cos and sin of 2 pi x (x: turns,
// reduced to [-1/2, 1/2] in double by the caller), and exp(a), multiplied; a in [-80, 80] (float's range), the series cut
// where float's last bit is.
const float ROUND_F = 12582912.0f;                              // 1.5 * 2^23

inline int32_t bits(float x) { int32_t i; memcpy(&i, &x, 4); return i; }
inline float from_bits_f(int32_t i) { float x; memcpy(&x, &i, 4); return x; }

inline void wave(float x, float a, float &re, float &im) {
    float kr = 4.0f * x + ROUND_F;
    int32_t k = bits(kr);
    float t = x - 0.25f * (kr - ROUND_F);
    float y = 6.2831855f * t, y2 = y * y;
    float s = 1.0f / 362880.0f;
    s = s * y2 - 1.0f / 5040.0f;
    s = s * y2 + 1.0f / 120.0f;
    s = s * y2 - 1.0f / 6.0f;
    s = s * y2 * y + y;
    float c = -1.0f / 3628800.0f;
    c = c * y2 + 1.0f / 40320.0f;
    c = c * y2 - 1.0f / 720.0f;
    c = c * y2 + 1.0f / 24.0f;
    c = c * y2 * y2 - 0.5f * y2 + 1.0f;
    int32_t odd = -(k & 1);
    int32_t cb = bits(c), sb = bits(s);
    int32_t co = (cb & ~odd) | (sb & odd), si = (sb & ~odd) | (cb & odd);
    co ^= ((k + 1) & 2) << 30;
    si ^= (k & 2) << 30;
    float nr = a * 1.44269504f + ROUND_F;
    int32_t n = bits(nr) - bits(ROUND_F);
    float nd = nr - ROUND_F;
    float r = (a - nd * 0.693359375f) + nd * 2.12194440e-4f;
    float e = 1.0f / 5040.0f;
    e = e * r + 1.0f / 720.0f;
    e = e * r + 1.0f / 120.0f;
    e = e * r + 1.0f / 24.0f;
    e = e * r + 1.0f / 6.0f;
    e = e * r + 0.5f;
    e = e * r + 1.0f;
    e = e * r + 1.0f;
    e *= from_bits_f((n + 127) << 23);
    re = from_bits_f(co) * e;
    im = from_bits_f(si) * e;
}

inline float clamp(float a) { return a < -80.0f ? -80.0f : (a > 80.0f ? 80.0f : a); }

}  // namespace

// The structure as arrays.  Atoms are sorted by their scattering type; `n_grad` columns of derivatives, whose
// column for each quantity of an atom is given by `c_*` (-1: not refined).
struct Model {
    int64_t n_atoms, n_ops, n_types;
    int64_t centric, n_ltr;            // an inversion in the group; the number of centring translations
    const double *x, *y, *z;                // [n_atoms]
    const double *u;                        // [6][n_atoms]: u* 11 22 33 12 13 23 (0 for an isotropic atom)
    const double *u_iso;                    // [n_atoms] (0 for an anisotropic one)
    const double *occ, *weight;             // occupancy; multiplicity / order of the group
    const int64_t *type_start;         // [n_types + 1]: the atoms of each type
    const double *fp, *fdp;                 // [n_types]
    const double *rot;                      // [n_ops][9]: R by rows
    const double *trans;                    // [n_ops][3]
    const double *t_inv;                    // [3]
    const int32_t *c_site, *c_uiso, *c_uaniso, *c_occ;     // [n_atoms]: the first column
    int64_t n_grad, n_rows;            // the full and the independent parameters
    const int64_t *jac_start;          // [n_grad + 1]: the Jacobian (independent x full) by its columns
    const int32_t *jac_row;
    const double *jac_value;
    int64_t any_iso;                   // an atom with an isotropic U
};

namespace {

// The Jacobian as the rows are made with it (docs/findings/speed.md): runs of entries of consecutive columns and rows with
// the value 1 (the parameters that are refined themselves, most of them; `entry` -1), and the other entries one by one.
// The runs keep the order of the columns, so every element of a row is summed in the same order as by the columns, and the
// bits are the same; a loop over the columns and their entries takes a mispredicted branch for most of them.
struct Run {
    int32_t row, column, length, entry;
};

// The runs of the model's Jacobian in a new array (NULL: no memory); their number in `count`.
inline Run *jacobian_runs(const Model *m, int64_t *count) {
    Run *runs = static_cast<Run *>(calloc(m->jac_start[m->n_grad] + 1, sizeof(Run)));
    if (!runs) return 0;
    int64_t n = 0;
    for (int64_t c = 0; c < m->n_grad; c++)
        for (int64_t e = m->jac_start[c]; e < m->jac_start[c + 1]; e++) {
            const int32_t row = m->jac_row[e];
            const bool unit = m->jac_value[e] == 1.0;
            if (unit && n && runs[n - 1].entry < 0 && runs[n - 1].row + runs[n - 1].length == row &&
                runs[n - 1].column + runs[n - 1].length == c) {
                runs[n - 1].length++;
                continue;
            }
            Run r = {row, static_cast<int32_t>(c), 1, unit ? -1 : static_cast<int32_t>(e)};
            runs[n++] = r;
        }
    *count = n;
    return runs;
}

// row += J (f grad): the chain rule to the independent parameters.
template <class T>
inline void add_jacobian(const Run *runs, int64_t count, const double *value, T f, const T *RESTRICT grad, T *RESTRICT row) {
    for (int64_t s = 0; s < count; s++) {
        const Run run = runs[s];
        if (run.entry < 0) {
            T *RESTRICT to = row + run.row;
            const T *RESTRICT from = grad + run.column;
            TK_NO_ALIAS
            for (int32_t k = 0; k < run.length; k++) to[k] += f * from[k];
        } else {
            row[run.row] += static_cast<T>(value[run.entry] * (f * grad[run.column]));
        }
    }
}

}  // namespace

// F (2 doubles per reflection), I = |F|^2 and, when `design` is not null, the rows dI/dp (n_rows columns, row-major)
// of the n reflections `hkl` (n x 3).  f0: [n][n_types]; d_star_sq: [n]; add: null or the complex numbers added
// to F (ABIN, the Debye-Waller correction), 2 doubles per reflection.
// target: null (reflection i makes row i), or the row that factor[i] dI/dp is added to (the lines of a twin or of an
// HKLF 5 measurement; the caller has set the rows to zero).
// Returns 0, or 1 when there is no memory for the work arrays.
TK_API int tk_rows(const Model *m, int64_t n, const int32_t *hkl, const double *f0,
                    const double *d_star_sq, const double *add, double *f_out, double *i_out, double *design,
                    const int64_t *target, const double *factor) {
    const int64_t na = m->n_atoms, ns = m->n_ops, nt = m->n_types;
    const int64_t pad = (na + 7) / 8 * 8;
    double *store = static_cast<double *>(calloc(pad * (2 * ns + 12) + 3 * ns + m->n_grad + 1, sizeof(double)));
    if (!store) return 1;
    Run *runs = 0;
    int64_t n_runs = 0;
    if (design && !(runs = jacobian_runs(m, &n_runs))) {
        free(store);
        return 1;
    }
    double *zr = store, *zi = zr + pad * ns;
    double *scale = zi + pad * ns, *g = scale + pad;        // g: [11][pad]: site 3, u* 6, sum, spare
    double *hr = g + 11 * pad, *grad = hr + 3 * ns;
    for (int64_t i = 0; i < n; i++) {
        const double h = hkl[3 * i], k = hkl[3 * i + 1], l = hkl[3 * i + 2];
        // cctbx's factor (xray/hr_ht_cache.h): the number of centring translations, whatever the index, so an index that
        // the centring extinguishes does not give 0 (a general twin law can make one)
        const double centring = static_cast<double>(m->n_ltr);
        double c_re = 0.0, c_im = 0.0;
        if (m->centric) wave(h * m->t_inv[0] + k * m->t_inv[1] + l * m->t_inv[2], 0.0, c_re, c_im);
        for (int64_t s = 0; s < ns; s++) {
            const double *R = m->rot + 9 * s, *T = m->trans + 3 * s;
            const double h1 = h * R[0] + k * R[3] + l * R[6], h2 = h * R[1] + k * R[4] + l * R[7],
                         h3 = h * R[2] + k * R[5] + l * R[8];
            hr[3 * s] = h1; hr[3 * s + 1] = h2; hr[3 * s + 2] = h3;
            const double ht = h * T[0] + k * T[1] + l * T[2];
            const double q11 = -TWO_PI_SQ * h1 * h1, q22 = -TWO_PI_SQ * h2 * h2, q33 = -TWO_PI_SQ * h3 * h3,
                         q12 = -2 * TWO_PI_SQ * h1 * h2, q13 = -2 * TWO_PI_SQ * h1 * h3, q23 = -2 * TWO_PI_SQ * h2 * h3;
            const double *RESTRICT x = m->x, *RESTRICT y = m->y, *RESTRICT z = m->z, *RESTRICT u = m->u;
            double *RESTRICT r = zr + pad * s, *RESTRICT q = zi + pad * s;
            for (int64_t j = 0; j < na; j++) {
                double a = q11 * u[j] + q22 * u[na + j] + q33 * u[2 * na + j] + q12 * u[3 * na + j]
                    + q13 * u[4 * na + j] + q23 * u[5 * na + j];
                wave(h1 * x[j] + h2 * y[j] + h3 * z[j] + ht, clamp(a), r[j], q[j]);
            }
        }
        // the isotropic factor without the occupancy: L w T
        {
            const double *RESTRICT w = m->weight, *RESTRICT ui = m->u_iso;
            if (m->any_iso) {
                const double b = -TWO_PI_SQ * d_star_sq[i];
                for (int64_t j = 0; j < na; j++) {
                    double re, im;
                    wave(0.0, clamp(b * ui[j]), re, im);
                    scale[j] = centring * w[j] * re;
                }
            } else {
                for (int64_t j = 0; j < na; j++) scale[j] = centring * w[j];
            }
        }
        // F
        double fr = 0.0, fi = 0.0;
        double *RESTRICT sr = g + 9 * pad, *RESTRICT si = g + 10 * pad;
        for (int64_t j = 0; j < na; j++) { sr[j] = zr[j]; si[j] = zi[j]; }
        for (int64_t s = 1; s < ns; s++) {
            const double *RESTRICT r = zr + pad * s, *RESTRICT q = zi + pad * s;
            for (int64_t j = 0; j < na; j++) { sr[j] += r[j]; si[j] += q[j]; }
        }
        for (int64_t t = 0; t < nt; t++) {
            double a = 0.0, b = 0.0;
            for (int64_t j = m->type_start[t]; j < m->type_start[t + 1]; j++) {
                const double w = scale[j] * m->occ[j];
                a += w * sr[j];
                b += w * si[j];
            }
            if (m->centric) {       // S = S' + c conj(S')
                const double p = a + (c_re * a + c_im * b), q = b + (c_im * a - c_re * b);
                a = p; b = q;
            }
            const double ffr = f0[nt * i + t] + m->fp[t], ffi = m->fdp[t];
            fr += ffr * a - ffi * b;
            fi += ffr * b + ffi * a;
        }
        if (add) { fr += add[2 * i]; fi += add[2 * i + 1]; }
        f_out[2 * i] = fr; f_out[2 * i + 1] = fi;
        i_out[i] = fr * fr + fi * fi;
        if (!design) continue;

        // the derivatives: 2 scale occ Re(Q dS')
        const double ds = d_star_sq[i];
        for (int64_t t = 0; t < nt; t++) {
            const int64_t begin = m->type_start[t], end = m->type_start[t + 1];
            const double ffr = f0[nt * i + t] + m->fp[t], ffi = m->fdp[t];
            double qr = fr * ffr + fi * ffi, qi = fr * ffi - fi * ffr;          // conj(F) ff
            if (m->centric) {       // + conj(conj(F) ff c)
                const double pr = qr * c_re - qi * c_im, pi = qr * c_im + qi * c_re;
                qr += pr; qi -= pi;
            }
            qr *= 2.0; qi *= 2.0;
            for (int d = 0; d < 9; d++) memset(g + d * pad + begin, 0, (end - begin) * sizeof(double));
            for (int64_t s = 0; s < ns; s++) {
                const double h1 = hr[3 * s], h2 = hr[3 * s + 1], h3 = hr[3 * s + 2];
                const double c1 = -TWO_PI * h1, c2 = -TWO_PI * h2, c3 = -TWO_PI * h3;
                const double q11 = -TWO_PI_SQ * h1 * h1, q22 = -TWO_PI_SQ * h2 * h2, q33 = -TWO_PI_SQ * h3 * h3,
                             q12 = -2 * TWO_PI_SQ * h1 * h2, q13 = -2 * TWO_PI_SQ * h1 * h3,
                             q23 = -2 * TWO_PI_SQ * h2 * h3;
                const double *RESTRICT r = zr + pad * s, *RESTRICT q = zi + pad * s;
                double *RESTRICT g0 = g, *RESTRICT g1 = g + pad, *RESTRICT g2 = g + 2 * pad,
                       *RESTRICT g3 = g + 3 * pad, *RESTRICT g4 = g + 4 * pad, *RESTRICT g5 = g + 5 * pad,
                       *RESTRICT g6 = g + 6 * pad, *RESTRICT g7 = g + 7 * pad, *RESTRICT g8 = g + 8 * pad;
                TK_NO_ALIAS
                for (int64_t j = begin; j < end; j++) {
                    const double re = qr * r[j] - qi * q[j], im = qr * q[j] + qi * r[j];
                    g0[j] += c1 * im; g1[j] += c2 * im; g2[j] += c3 * im;
                    g3[j] += q11 * re; g4[j] += q22 * re; g5[j] += q33 * re;
                    g6[j] += q12 * re; g7[j] += q13 * re; g8[j] += q23 * re;
                }
            }
            for (int64_t j = begin; j < end; j++) {
                const double w = scale[j] * m->occ[j];
                if (m->c_site[j] >= 0) {
                    double *o = grad + m->c_site[j];
                    o[0] = w * g[j]; o[1] = w * g[pad + j]; o[2] = w * g[2 * pad + j];
                }
                if (m->c_uaniso[j] >= 0) {
                    double *o = grad + m->c_uaniso[j];
                    for (int d = 0; d < 6; d++) o[d] = w * g[(3 + d) * pad + j];
                }
                if (m->c_uiso[j] >= 0 || m->c_occ[j] >= 0) {
                    const double p = scale[j] * (qr * sr[j] - qi * si[j]);
                    if (m->c_uiso[j] >= 0) grad[m->c_uiso[j]] = -TWO_PI_SQ * ds * m->occ[j] * p;
                    if (m->c_occ[j] >= 0) grad[m->c_occ[j]] = p;
                }
            }
        }
        double *RESTRICT row = design + (target ? target[i] : i) * m->n_rows;
        if (!target) memset(row, 0, m->n_rows * sizeof(double));
        const double f = target ? factor[i] : 1.0;
        add_jacobian<double>(runs, n_runs, m->jac_value, f, grad, row);
    }
    free(runs);
    free(store);
    return 0;
}

// ---- single precision (the rows of the least squares, docs/findings/fp32.md) ----
//
// The rows of tk_rows with the work in float and the rows written as float.  The phase 2 pi (h x + k y + l z + h t) is
// reduced to [-1/2, 1/2] turns in double first (the indices of an operation are exact in double): the integer turns taken
// off there are what float cannot hold.  The sums over the atoms of a scattering type and over the operations of the
// intensity are made in double.  F and I come back as double (the float values widened).
// Returns 0, 1 (no memory) or 2 (a value is not finite: the exponent of a very negative U is beyond float's range; the
// caller makes the rows again in double).
TK_API int tk_rows_single(const Model *m, int64_t n, const int32_t *hkl, const double *f0,
                          const double *d_star_sq, const double *add, double *f_out, double *i_out, float *design,
                          const int64_t *target, const double *factor) {
    typedef float R;
    const int64_t na = m->n_atoms, ns = m->n_ops, nt = m->n_types;
    const int64_t pad = (na + 15) / 16 * 16;
    // u (6), u_iso, occ and weight of the atoms as float, then the work arrays
    R *store = static_cast<R *>(calloc(9 * pad + pad * (2 * ns + 12) + 3 * ns + m->n_grad + 1 + 9 * ns, sizeof(R)));
    if (!store) return 1;
    Run *runs = 0;
    int64_t n_runs = 0;
    if (design && !(runs = jacobian_runs(m, &n_runs))) {
        free(store);
        return 1;
    }
    R *uf = store, *uif = uf + 6 * pad, *occf = uif + pad, *wf = occf + pad;
    for (int64_t j = 0; j < na; j++) {
        for (int d = 0; d < 6; d++) uf[d * pad + j] = static_cast<R>(m->u[d * na + j]);
        uif[j] = static_cast<R>(m->u_iso[j]); occf[j] = static_cast<R>(m->occ[j]); wf[j] = static_cast<R>(m->weight[j]);
    }
    R *zr = wf + pad, *zi = zr + pad * ns;
    R *scale = zi + pad * ns, *g = scale + pad;                       // g: [11][pad]
    R *hr = g + 11 * pad, *grad = hr + 3 * ns;
    R *rotf = grad + m->n_grad + 1;                                    // 9 ns floats
    for (int64_t s = 0; s < 9 * ns; s++) rotf[s] = static_cast<R>(m->rot[s]);
    const R TWO_PI_F = 6.2831855f, TWO_PI_SQ_F = 19.739208f;
    int bad = 0;
    for (int64_t i = 0; i < n; i++) {
        const double hd = hkl[3 * i], kd = hkl[3 * i + 1], ld = hkl[3 * i + 2];
        const R h = static_cast<R>(hd), k = static_cast<R>(kd), l = static_cast<R>(ld);
        const R centring = static_cast<R>(m->n_ltr);
        R c_re = 0.0f, c_im = 0.0f;
        if (m->centric) {
            const double turns = hd * m->t_inv[0] + kd * m->t_inv[1] + ld * m->t_inv[2];
            wave(static_cast<R>(turns - ((turns + ROUND) - ROUND)), 0.0f, c_re, c_im);
        }
        for (int64_t s = 0; s < ns; s++) {
            const R *R_ = rotf + 9 * s;
            const double *Rd = m->rot + 9 * s, *Td = m->trans + 3 * s;
            const R h1 = h * R_[0] + k * R_[3] + l * R_[6], h2 = h * R_[1] + k * R_[4] + l * R_[7],
                    h3 = h * R_[2] + k * R_[5] + l * R_[8];
            hr[3 * s] = h1; hr[3 * s + 1] = h2; hr[3 * s + 2] = h3;
            const R q11 = -TWO_PI_SQ_F * h1 * h1, q22 = -TWO_PI_SQ_F * h2 * h2, q33 = -TWO_PI_SQ_F * h3 * h3,
                    q12 = -2 * TWO_PI_SQ_F * h1 * h2, q13 = -2 * TWO_PI_SQ_F * h1 * h3,
                    q23 = -2 * TWO_PI_SQ_F * h2 * h3;
            const R *RESTRICT u = uf;
            R *RESTRICT r = zr + pad * s, *RESTRICT q = zi + pad * s;
            const double d1 = hd * Rd[0] + kd * Rd[3] + ld * Rd[6], d2 = hd * Rd[1] + kd * Rd[4] + ld * Rd[7],
                         d3 = hd * Rd[2] + kd * Rd[5] + ld * Rd[8];
            const double dt = hd * Td[0] + kd * Td[1] + ld * Td[2];
            const double *RESTRICT xd = m->x, *RESTRICT yd = m->y, *RESTRICT zd = m->z;
            TK_NO_ALIAS
            for (int64_t j = 0; j < na; j++) {
                R a = q11 * u[j] + q22 * u[pad + j] + q33 * u[2 * pad + j] + q12 * u[3 * pad + j]
                    + q13 * u[4 * pad + j] + q23 * u[5 * pad + j];
                const double turns = d1 * xd[j] + d2 * yd[j] + d3 * zd[j] + dt;
                wave(static_cast<R>(turns - ((turns + ROUND) - ROUND)), clamp(a), r[j], q[j]);
            }
        }
        {
            const R *RESTRICT w = wf, *RESTRICT ui = uif;
            if (m->any_iso) {
                const R b = -TWO_PI_SQ_F * static_cast<R>(d_star_sq[i]);
                TK_NO_ALIAS
                for (int64_t j = 0; j < na; j++) {
                    R re, im;
                    wave(0.0f, clamp(b * ui[j]), re, im);
                    scale[j] = centring * w[j] * re;
                }
            } else {
                for (int64_t j = 0; j < na; j++) scale[j] = centring * w[j];
            }
        }
        R *RESTRICT sr = g + 9 * pad, *RESTRICT si = g + 10 * pad;
        for (int64_t j = 0; j < na; j++) { sr[j] = zr[j]; si[j] = zi[j]; }
        for (int64_t s = 1; s < ns; s++) {
            const R *RESTRICT r = zr + pad * s, *RESTRICT q = zi + pad * s;
            for (int64_t j = 0; j < na; j++) { sr[j] += r[j]; si[j] += q[j]; }
        }
        double fr = 0, fi = 0;
        for (int64_t t = 0; t < nt; t++) {
            double a = 0, b = 0;
            for (int64_t j = m->type_start[t]; j < m->type_start[t + 1]; j++) {
                const double w = static_cast<double>(scale[j] * occf[j]);
                a += w * sr[j];
                b += w * si[j];
            }
            if (m->centric) {
                const double p = a + (c_re * a + c_im * b), q = b + (c_im * a - c_re * b);
                a = p; b = q;
            }
            const double ffr = f0[nt * i + t] + m->fp[t], ffi = m->fdp[t];
            fr += ffr * a - ffi * b;
            fi += ffr * b + ffi * a;
        }
        R frf = static_cast<R>(fr), fif = static_cast<R>(fi);
        if (add) { frf += static_cast<R>(add[2 * i]); fif += static_cast<R>(add[2 * i + 1]); }
        const R intensity = frf * frf + fif * fif;
        f_out[2 * i] = frf; f_out[2 * i + 1] = fif;
        i_out[i] = intensity;
        if (!(intensity <= 3.0e38f)) bad = 1;       // also NaN

        const R ds = static_cast<R>(d_star_sq[i]);
        for (int64_t t = 0; t < nt; t++) {
            const int64_t begin = m->type_start[t], end = m->type_start[t + 1];
            const R ffr = static_cast<R>(f0[nt * i + t] + m->fp[t]), ffi = static_cast<R>(m->fdp[t]);
            R qr = frf * ffr + fif * ffi, qi = frf * ffi - fif * ffr;
            if (m->centric) {
                const R pr = qr * c_re - qi * c_im, pi = qr * c_im + qi * c_re;
                qr += pr; qi -= pi;
            }
            qr *= 2.0f; qi *= 2.0f;
            for (int d = 0; d < 9; d++) memset(g + d * pad + begin, 0, (end - begin) * sizeof(R));
            for (int64_t s = 0; s < ns; s++) {
                const R h1 = hr[3 * s], h2 = hr[3 * s + 1], h3 = hr[3 * s + 2];
                const R c1 = -TWO_PI_F * h1, c2 = -TWO_PI_F * h2, c3 = -TWO_PI_F * h3;
                const R q11 = -TWO_PI_SQ_F * h1 * h1, q22 = -TWO_PI_SQ_F * h2 * h2, q33 = -TWO_PI_SQ_F * h3 * h3,
                        q12 = -2 * TWO_PI_SQ_F * h1 * h2, q13 = -2 * TWO_PI_SQ_F * h1 * h3,
                        q23 = -2 * TWO_PI_SQ_F * h2 * h3;
                const R *RESTRICT r = zr + pad * s, *RESTRICT q = zi + pad * s;
                R *RESTRICT g0 = g, *RESTRICT g1 = g + pad, *RESTRICT g2 = g + 2 * pad,
                  *RESTRICT g3 = g + 3 * pad, *RESTRICT g4 = g + 4 * pad, *RESTRICT g5 = g + 5 * pad,
                  *RESTRICT g6 = g + 6 * pad, *RESTRICT g7 = g + 7 * pad, *RESTRICT g8 = g + 8 * pad;
                TK_NO_ALIAS
                for (int64_t j = begin; j < end; j++) {
                    const R re = qr * r[j] - qi * q[j], im = qr * q[j] + qi * r[j];
                    g0[j] += c1 * im; g1[j] += c2 * im; g2[j] += c3 * im;
                    g3[j] += q11 * re; g4[j] += q22 * re; g5[j] += q33 * re;
                    g6[j] += q12 * re; g7[j] += q13 * re; g8[j] += q23 * re;
                }
            }
            for (int64_t j = begin; j < end; j++) {
                const R w = scale[j] * occf[j];
                if (m->c_site[j] >= 0) {
                    R *o = grad + m->c_site[j];
                    o[0] = w * g[j]; o[1] = w * g[pad + j]; o[2] = w * g[2 * pad + j];
                }
                if (m->c_uaniso[j] >= 0) {
                    R *o = grad + m->c_uaniso[j];
                    for (int d = 0; d < 6; d++) o[d] = w * g[(3 + d) * pad + j];
                }
                if (m->c_uiso[j] >= 0 || m->c_occ[j] >= 0) {
                    const R p = scale[j] * (qr * sr[j] - qi * si[j]);
                    if (m->c_uiso[j] >= 0) grad[m->c_uiso[j]] = -TWO_PI_SQ_F * ds * occf[j] * p;
                    if (m->c_occ[j] >= 0) grad[m->c_occ[j]] = p;
                }
            }
        }
        R *RESTRICT row = design + (target ? target[i] : i) * m->n_rows;
        if (!target) memset(row, 0, m->n_rows * sizeof(R));
        const R f = target ? static_cast<R>(factor[i]) : 1.0f;
        add_jacobian<R>(runs, n_runs, m->jac_value, f, grad, row);
    }
    free(runs);
    free(store);
    return bad ? 2 : 0;
}

// Multiply row i of `design` (n x p) by sqrt(w_i), after adding w_i fo_i and w_i fc_i times it to yo and yc, in the
// order of the rows (these two vectors nearly cancel in the right-hand side).
TK_API void tk_weigh(int64_t n, int64_t p, const double *w, const double *fo, const double *fc,
                     double *design, double *yo, double *yc) {
    for (int64_t i = 0; i < n; i++) {
        double *RESTRICT row = design + i * p;
        double *RESTRICT a = yo, *RESTRICT b = yc;
        const double wo = w[i] * fo[i], wc = w[i] * fc[i], root = sqrt(w[i]);
        for (int64_t j = 0; j < p; j++) {
            const double v = row[j];
            a[j] += v * wo;
            b[j] += v * wc;
            row[j] = v * root;
        }
    }
}

// The normal equations with the scale factor eliminated (scitbx's reduced equations): the matrix N, kept as a packed upper triangle
// by rows, is replaced where it is (D-159: no second triangle is held) by (k^2 N + k (yc gk^T + gk yc^T) + yc2 gk gk^T) / norm.
TK_API void tk_reduce_packed(int64_t p, double *packed, const double *yc, const double *gk, double k, double yc2, double norm) {
    const double kk = k * k;
    for (int64_t i = 0; i < p; i++) {
        const double yi = yc[i], gi = gk[i];
        for (int64_t j = i; j < p; j++)
            packed[j - i] = ((packed[j - i] * kk + k * (yi * gk[j] + gi * yc[j])) + yc2 * (gi * gk[j])) / norm;
        packed += p - i;
    }
}

// A packed upper triangle by rows to and from the upper triangle of a row-major n x n matrix, for the rows first..end-1 only:
// `piece` holds just their elements of the packed triangle (lapack.py copies a piece at a time, so that no second copy of the
// whole triangle is held).
TK_API void tk_unpack_rows(int64_t n, int64_t first, int64_t end, const double *piece, double *dense) {
    for (int64_t i = first; i < end; i++) {
        memcpy(dense + i * n + i, piece, (n - i) * sizeof(double));
        piece += n - i;
    }
}

TK_API void tk_pack_rows(int64_t n, int64_t first, int64_t end, const double *dense, double *piece) {
    for (int64_t i = first; i < end; i++) {
        memcpy(piece, dense + i * n + i, (n - i) * sizeof(double));
        piece += n - i;
    }
}

// The matrix of the cycle's solution on the card (gpu_solve.py): the rows first..first+rows-1 of the packed upper triangle (`piece`) as the
// float rows of the band of the card's matrix (each row from the column `first` to the end of the row, n rounded up to a multiple of 4,
// the columns left of the diagonal and after the last one 0), scaled to a unit diagonal: the element is (a scale_i) scale_j, rounded to
// float.
TK_API void tk_band_to_float(int64_t n, int64_t first, int64_t rows, const double *piece, const double *scale, float *out) {
    const int64_t ld = (n + 3) & ~(int64_t)3, width = ld - first;
    for (int64_t r = 0; r < rows; r++) {
        const int64_t i = first + r;
        float *RESTRICT row = out + r * width;
        for (int64_t c = 0; c < r; c++) row[c] = 0.0f;
        const double si = scale[i];
        for (int64_t j = i; j < n; j++) row[j - first] = (float)((piece[j - i] * si) * scale[j]);
        for (int64_t j = n; j < ld; j++) row[j - first] = 0.0f;
        piece += n - i;
    }
}

// The reverse: the float rows of a band of the card's matrix (minus the inverse of the scaled matrix) to the packed rows of the inverse of
// the matrix itself: the element is -((v scale_i) scale_j) in double.
TK_API void tk_band_from_float(int64_t n, int64_t first, int64_t rows, const float *in, const double *scale, double *piece) {
    const int64_t width = ((n + 3) & ~(int64_t)3) - first;
    for (int64_t r = 0; r < rows; r++) {
        const int64_t i = first + r;
        const float *RESTRICT row = in + r * width;
        const double si = scale[i];
        for (int64_t j = i; j < n; j++) piece[j - i] = -(((double)row[j - first] * si) * scale[j]);
        piece += n - i;
    }
}

// y += (the rows first..end-1 of the symmetric matrix, given by its packed upper triangle `piece`) times x, in double, in an order that does
// not depend on anything: the product of the matrix with the shift of the cycle, for its residual (gpu_solve.py).  The sums of a row are
// in four chains.
TK_API void tk_symv_rows(int64_t n, int64_t first, int64_t end, const double *piece, const double *RESTRICT x, double *RESTRICT y) {
    for (int64_t i = first; i < end; i++) {
        const double *RESTRICT a = piece;
        const double xi = x[i];
        double s0 = a[0] * xi, s1 = 0.0, s2 = 0.0, s3 = 0.0;
        const int64_t m = n - i;
        int64_t k = 1;
        for (; k + 3 < m; k += 4) {
            y[i + k] += a[k] * xi;
            y[i + k + 1] += a[k + 1] * xi;
            y[i + k + 2] += a[k + 2] * xi;
            y[i + k + 3] += a[k + 3] * xi;
            s0 += a[k] * x[i + k];
            s1 += a[k + 1] * x[i + k + 1];
            s2 += a[k + 2] * x[i + k + 2];
            s3 += a[k + 3] * x[i + k + 3];
        }
        for (; k < m; k++) {
            y[i + k] += a[k] * xi;
            s0 += a[k] * x[i + k];
        }
        y[i] += (s0 + s1) + (s2 + s3);
        piece += m;
    }
}

// The tables of a cycle (cycle_tables.py) read a covariance matrix kept as a packed upper triangle by rows, scaled by `factor`,
// without a dense copy of it.  The element is (a * factor) as the dense matrix `dense *= factor` has it, and with `scales`
// (not NULL) (a * factor) * (scales_i * scales_j), as that matrix times np.outer(scales, scales) has it.
//
// The pairs i < j whose correlation ((a_ij factor) inverse_i) inverse_j is large: |c| > limit, or |c| >= limit with `inclusive`,
// in the order of the rows.  Their number is returned; the first `capacity` of them are written.
TK_API int64_t tk_large_correlations(int64_t n, const double *packed, double factor, const double *scales, const double *inverse,
                                     double limit, int64_t inclusive, int64_t capacity, int32_t *first, int32_t *second,
                                     double *value) {
    int64_t count = 0;
    for (int64_t i = 0; i < n; i++) {
        const double *RESTRICT row = packed;
        const double inverse_i = inverse[i];
        for (int64_t j = i + 1; j < n; j++) {
            double a = row[j - i] * factor;
            if (scales) a *= scales[i] * scales[j];
            const double c = (a * inverse_i) * inverse[j];
            const double magnitude = fabs(c);
            if (inclusive ? magnitude >= limit : magnitude > limit) {
                if (count < capacity) {
                    first[count] = static_cast<int32_t>(i);
                    second[count] = static_cast<int32_t>(j);
                    value[count] = c;
                }
                count++;
            }
        }
        packed += n - i;
    }
    return count;
}

// y = A x for the symmetric matrix A of that packed triangle (the elements as above): y_i is the sum of the products of the
// columns before i (in the order of the rows that came first) and then of the sum of the rest of its row.  One thread.
TK_API void tk_symmetric_product(int64_t n, const double *packed, double factor, const double *scales, const double *x,
                                 double *y) {
    for (int64_t i = 0; i < n; i++) y[i] = 0.0;
    for (int64_t i = 0; i < n; i++) {
        const double *RESTRICT row = packed;
        const double xi = x[i];
        double d = row[0] * factor;
        if (scales) d *= scales[i] * scales[i];
        double sum = d * xi;
        for (int64_t j = i + 1; j < n; j++) {
            double a = row[j - i] * factor;
            if (scales) a *= scales[i] * scales[j];
            sum += a * x[j];
            y[j] += a * xi;
        }
        y[i] += sum;
        packed += n - i;
    }
}

// The lines of an HKLF 4 file as iotbx reads them (its Fortran emulation, `(3i4,2f8.0,i4,f8.4)`): `   1   2   3  123.45   12.34` of
// exactly `width` = 28 characters, or 32 with the number of the batch (an integer or blanks) after them, and a line feed, up to
// the line of 0 0 0.  A number is not the nearest double to its text: fable's
// string_to_double adds the digits (the first that is not 0 times 1, each next one times 1e-1, 1e-2, ...) and then multiplies
// or divides by a power of ten made of 1e1, 1e2, 1e4, ...; with `use_fma` each sum is one fused multiply-add, as the C++ of
// iotbx is where the compiler fused it (arm64).  Returns the number of lines read, or -1 where a line is not of that form (the
// caller then asks iotbx), or -2 where `capacity` is too small.
namespace {
const double TENTHS[17] = {1e0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10, 1e-11, 1e-12, 1e-13, 1e-14, 1e-15, 1e-16};
const double TENS[4] = {1e1, 1e2, 1e4, 1e8};

// blanks, a minus, digits (4 characters)
bool fixed_int(const char *f, int width, int32_t *value) {
    int i = 0;
    while (i < width && f[i] == ' ') i++;
    bool negative = false;
    if (i < width && f[i] == '-') { negative = true; i++; }
    if (i >= width) return false;
    int32_t v = 0;
    for (; i < width; i++) {
        if (f[i] < '0' || f[i] > '9') return false;
        v = v * 10 + (f[i] - '0');
    }
    *value = negative ? -v : v;
    return true;
}

// blanks, a minus, digits, a point, digits (8 characters)
bool fixed_double(const char *f, int width, bool use_fma, double *value) {
    int i = 0;
    while (i < width && f[i] == ' ') i++;
    bool negative = false;
    if (i < width && f[i] == '-') { negative = true; i++; }
    double result = 0;
    bool had_dot = false, had_19 = false, had_digit_before_dot = false;
    int rexp = -1, dexp = 0, points = 0;
    for (; i < width; i++) {
        const char c = f[i];
        if (c == '.') {
            if (!had_digit_before_dot || ++points > 1) return false;
            had_dot = true;
            continue;
        }
        if (c < '0' || c > '9') return false;
        if (!had_dot) had_digit_before_dot = true;
        const int d = c - '0';
        if (d != 0) {
            had_19 = true;
            if (dexp <= 16) {
#if defined(__aarch64__) || defined(__FMA__)
                // one instruction; elsewhere fma() would be a call of the C library, which the Windows library (built without it)
                // does not have, and a machine without the instruction is not one where iotbx has its sums fused
                if (use_fma) result = fma(static_cast<double>(d), TENTHS[dexp], result); else
#else
                if (use_fma) return false; else
#endif
                result = result + d * TENTHS[dexp];
            }
        }
        if (had_19) {
            if (!had_dot) rexp++;
            dexp++;
        } else if (had_dot) {
            rexp--;
        }
    }
    if (points != 1) return false;
    if (negative) result *= -1;
    int exp_int = rexp;
    const bool shrink = exp_int < 0;
    if (shrink) exp_int = -exp_int;
    double scale = 1;
    for (int bit = 0; exp_int != 0 && bit < 4; bit++) {
        if (exp_int & 1) scale *= TENS[bit];
        exp_int >>= 1;
    }
    if (exp_int != 0) return false;
    *value = shrink ? result / scale : result * scale;
    return true;
}
}  // namespace

TK_API int64_t tk_read_hklf(const char *text, int64_t length, int64_t capacity, int32_t *hkl, double *data, double *sigma,
                            int64_t use_fma, int64_t width) {
    if (width != 28 && width != 32) return -1;
    int64_t n = 0;
    for (int64_t pos = 0; pos < length; pos += width + 1) {
        if (pos + width > length || (pos + width < length && text[pos + width] != '\n')) return -1;
        const char *line = text + pos;
        int32_t h[3];
        for (int k = 0; k < 3; k++)
            if (!fixed_int(line + 4 * k, 4, h + k)) return -1;
        double fo, so;
        if (!fixed_double(line + 12, 8, use_fma != 0, &fo) || !fixed_double(line + 20, 8, use_fma != 0, &so)) return -1;
        if (width == 32) {
            int32_t batch;
            bool blank = true;
            for (int k = 28; k < 32; k++) blank = blank && line[k] == ' ';
            if (!blank && !fixed_int(line + 28, 4, &batch)) return -1;
        }
        if (h[0] == 0 && h[1] == 0 && h[2] == 0) return n;
        if (n >= capacity) return -2;
        hkl[3 * n] = h[0];
        hkl[3 * n + 1] = h[1];
        hkl[3 * n + 2] = h[2];
        data[n] = fo;
        sigma[n] = so;
        n++;
    }
    return n;
}

// The product of single precision (docs/findings/fp32.md).
// Like tk_weigh for rows that are float already: the row is multiplied by sqrt(w) in place (in float), yo and yc are sums
// in double.
TK_API void tk_weigh_float(int64_t n, int64_t p, const double *w, const double *fo, const double *fc,
                           float *design, double *yo, double *yc) {
    for (int64_t i = 0; i < n; i++) {
        float *RESTRICT row = design + i * p;
        double *RESTRICT a = yo, *RESTRICT b = yc;
        const double wo = w[i] * fo[i], wc = w[i] * fc[i];
        const float root = static_cast<float>(sqrt(w[i]));
        for (int64_t j = 0; j < p; j++) {
            const double v = row[j];
            a[j] += v * wo;
            b[j] += v * wc;
            row[j] = row[j] * root;
        }
    }
}

// sum += tile: the part of a product of a block that lies in the rows i0..i1-1 and the columns j0..j1-1 of the matrix of order p
// (row-major, `ld` the distance of its rows), added to the packed upper triangle by rows `sum` (D-159: the product in tiles).  Where
// the tile is on the diagonal (i0 == j0, i1 == j1) only its upper triangle is added; any other tile lies
// above the diagonal (i1 <= j0) and is added as it is.  The float form widens the part first (the same bits as widening it after).
TK_API void tk_add_tile(int64_t p, int64_t i0, int64_t i1, int64_t j0, int64_t j1, int64_t ld, const double *tile, double *sum) {
    for (int64_t i = i0; i < i1; i++) {
        const double *RESTRICT a = tile + (i - i0) * ld;
        double *RESTRICT b = sum + (i * p - i * (i - 1) / 2);
        for (int64_t j = (j0 > i ? j0 : i); j < j1; j++) b[j - i] += a[j - j0];
    }
}

TK_API void tk_add_tile_float(int64_t p, int64_t i0, int64_t i1, int64_t j0, int64_t j1, int64_t ld, const float *tile,
                              double *sum) {
    for (int64_t i = i0; i < i1; i++) {
        const float *RESTRICT a = tile + (i - i0) * ld;
        double *RESTRICT b = sum + (i * p - i * (i - 1) / 2);
        for (int64_t j = (j0 > i ? j0 : i); j < j1; j++) b[j - i] += static_cast<double>(a[j - j0]);
    }
}

// ---- conjugate gradients on the rows, without the normal matrix (cg.py, spec D-171) ----

// The rows of a chunk in the order of the preconditioner's clusters: out[i][j] = design[i][order[j]].
TK_API void tk_cg_order(int64_t n, int64_t p, const float *design, const int32_t *order, float *out) {
    for (int64_t i = 0; i < n; i++) {
        const float *RESTRICT from = design + i * p;
        float *RESTRICT to = out + i * p;
        for (int64_t j = 0; j < p; j++) to[j] = from[order[j]];
    }
}

// The rows of a chunk of the conjugate gradients (n x p, float32, dI/dp; cg.py, spec D-171), in two passes over them.  In the
// first, row i gets the correction of the calculated intensity, g[j] = design[j] factor[i] (a float times a double, rounded once,
// as numpy's `design *= factor` of the full matrix does) plus values[k * n + i] in column columns[k]; yo += w fo g and
// yc += w fc g; and the row is left as sqrt(w) g.  In the second the row r = sqrt(w) g - (sqrt(w) fc) beta, what the scale
// factor's column does not take up of it where beta is near yc / sum w fc^2 (cg.py), is kept in `out` as 8-bit integers with a
// scale for each column (to 1 part in 254 of the column's largest element in these n rows), a quarter of the bytes that every
// product with the rows would read in float.  `squares` (p) gets the squares of the columns of sqrt(w) g added (float sums in the
// chunk, as the product of a block of rows of the full matrix makes them).  `cross` (p) gets G^T (sqrt(w) fc) added, G the rows
// as `out` and `scale` keep them: the sum of the cross term with the scale factor's column that the products with these rows need
// (cg.py).  A column whose largest element is 1e-30 or less (its reciprocal is beyond float's range) is kept as zeros.  Returns 1
// when there is no memory.
TK_API int tk_cg_rows(int64_t n, int64_t p, float *design, const double *factor, int64_t n_extra, const int64_t *columns,
                      const double *values, const double *w, const double *fo, const double *fc, double *yo, double *yc,
                      int8_t *out, float *scale, double *squares, const double *beta, double *cross) {
    float *largest = static_cast<float *>(malloc(static_cast<size_t>(p) * 4 * sizeof(float)));
    if (!largest) return 1;
    float *total = largest + p, *inverse = total + p, *along = inverse + p;
    for (int64_t j = 0; j < p; j++) {
        largest[j] = 0.0f;
        total[j] = 0.0f;
        along[j] = static_cast<float>(beta[j]);
    }
    for (int64_t i = 0; i < n; i++) {
        float *RESTRICT row = design + i * p;
        if (factor) {
            const double c = factor[i];
            TK_NO_ALIAS
            for (int64_t j = 0; j < p; j++) row[j] = static_cast<float>(static_cast<double>(row[j]) * c);
        }
        for (int64_t k = 0; k < n_extra; k++)
            row[columns[k]] = static_cast<float>(static_cast<double>(row[columns[k]]) + values[k * n + i]);
        const double wo = w[i] * fo[i], wc = w[i] * fc[i];
        const float root = static_cast<float>(sqrt(w[i]));
        double *RESTRICT a = yo, *RESTRICT b = yc;
        TK_NO_ALIAS
        for (int64_t j = 0; j < p; j++) {
            const double v = row[j];
            a[j] += v * wo;
            b[j] += v * wc;
        }
        float *RESTRICT top = largest, *RESTRICT sum = total;
        const float *RESTRICT b1 = along;
        const float s = static_cast<float>(sqrt(w[i]) * fc[i]);
        TK_NO_ALIAS
        for (int64_t j = 0; j < p; j++) {
            const float u = row[j] * root, r = u - s * b1[j], size = r < 0 ? -r : r;
            row[j] = u;
            top[j] = size > top[j] ? size : top[j];
            sum[j] += u * u;
        }
    }
    for (int64_t j = 0; j < p; j++) {
        const float top = largest[j];
        inverse[j] = top > 1e-30f ? 127.0f / top : 0.0f;
        scale[j] = top > 1e-30f ? top / 127.0f : 0.0f;
        squares[j] += total[j];
        total[j] = 0.0f;                    // (from here on: the sum of q sqrt(w) fc)
    }
    for (int64_t i = 0; i < n; i++) {
        const float *RESTRICT row = design + i * p, *RESTRICT up = inverse;
        int8_t *RESTRICT q = out + i * p;
        float *RESTRICT sum = total;
        const float *RESTRICT b1 = along;
        const float s = static_cast<float>(sqrt(w[i]) * fc[i]);
        TK_NO_ALIAS
        for (int64_t j = 0; j < p; j++) {
            const float x = (row[j] - s * b1[j]) * up[j];
            const int32_t v = static_cast<int32_t>(x + (x < 0 ? -0.5f : 0.5f));
            q[j] = static_cast<int8_t>(v);
            sum[j] += static_cast<float>(v) * s;
        }
    }
    for (int64_t j = 0; j < p; j++) cross[j] += static_cast<double>(total[j]) * static_cast<double>(scale[j]);
    free(largest);
    return 0;
}

// Vectors of 8 floats (two registers where the processor's are half as wide, with the same results): the accumulators of the
// product below stay in registers, which the compiler does not make of arrays of lanes.
typedef float tk_f8 __attribute__((vector_size(32)));
typedef int32_t tk_i8 __attribute__((vector_size(32)));
typedef int8_t tk_b8 __attribute__((vector_size(8)));

// (the vectors go through references: a vector returned by value has another ABI without AVX, which GCC warns of)
static inline __attribute__((always_inline)) void load8(tk_f8 &out, const float *p) {
    __builtin_memcpy(&out, p, sizeof(out));
}

static inline __attribute__((always_inline)) void load8(tk_f8 &out, const int8_t *p) {
    tk_b8 small;
    __builtin_memcpy(&small, p, sizeof(small));
    out = __builtin_convertvector(__builtin_convertvector(small, tk_i8), tk_f8);
}

static inline __attribute__((always_inline)) float lanes(const tk_f8 &low, const tk_f8 &high) {
    float total = 0;
    for (int l = 0; l < 8; l++) total += low[l];
    for (int l = 0; l < 8; l++) total += high[l];
    return total;
}

// y += sum_i g_i (g_i . v) over the rows g_i (n x p).  The dot products are in 16 lanes (the compiler may not add them in
// another order), and four rows update y in one pass over it.
template <class Element>
static void gram_product(int64_t n, int64_t p, const Element *rows, const float *v, float *y) {
    const int64_t q = p - p % 16;
    int64_t i = 0;
    for (; i + 4 <= n; i += 4) {
        const Element *a = rows + i * p, *b = a + p, *c = b + p, *d = c + p;
        tk_f8 a0 = {0}, a1 = {0}, b0 = {0}, b1 = {0}, c0 = {0}, c1 = {0}, d0 = {0}, d1 = {0};
        for (int64_t j = 0; j < q; j += 16) {
            tk_f8 x0, x1, g;
            load8(x0, v + j);
            load8(x1, v + j + 8);
            load8(g, a + j); a0 += g * x0;
            load8(g, a + j + 8); a1 += g * x1;
            load8(g, b + j); b0 += g * x0;
            load8(g, b + j + 8); b1 += g * x1;
            load8(g, c + j); c0 += g * x0;
            load8(g, c + j + 8); c1 += g * x1;
            load8(g, d + j); d0 += g * x0;
            load8(g, d + j + 8); d1 += g * x1;
        }
        float ta = lanes(a0, a1), tb = lanes(b0, b1), tc = lanes(c0, c1), td = lanes(d0, d1);
        for (int64_t j = q; j < p; j++) {
            ta += (float)a[j] * v[j]; tb += (float)b[j] * v[j]; tc += (float)c[j] * v[j]; td += (float)d[j] * v[j];
        }
        for (int64_t j = 0; j < q; j += 8) {
            tk_f8 o, ga, gb, gc, gd;
            load8(o, y + j);
            load8(ga, a + j);
            load8(gb, b + j);
            load8(gc, c + j);
            load8(gd, d + j);
            o += (ta * ga + tb * gb) + (tc * gc + td * gd);
            __builtin_memcpy(y + j, &o, sizeof(o));
        }
        for (int64_t j = q; j < p; j++)
            y[j] += (ta * (float)a[j] + tb * (float)b[j]) + (tc * (float)c[j] + td * (float)d[j]);
    }
    for (; i < n; i++) {
        const Element *a = rows + i * p;
        tk_f8 a0 = {0}, a1 = {0};
        for (int64_t j = 0; j < q; j += 16) {
            tk_f8 g, x;
            load8(g, a + j); load8(x, v + j); a0 += g * x;
            load8(g, a + j + 8); load8(x, v + j + 8); a1 += g * x;
        }
        float t = lanes(a0, a1);
        for (int64_t j = q; j < p; j++) t += (float)a[j] * v[j];
        for (int64_t j = 0; j < p; j++) y[j] += t * (float)a[j];
    }
}

// The product of the data's normal matrix, which is not formed, with v, over the rows of a chunk that tk_cg_rows made in blocks
// of `block` rows (rows[i][j] = scales[i / block][j] * packed[i][j]): y += G^T (G v).  The bits do not depend on the threads: each
// chunk of rows has its own y.  Returns 1 when there is no memory.
TK_API int tk_cg_apply8(int64_t n, int64_t p, int64_t block, const int8_t *packed, const float *scales, const float *v, float *y) {
    float *in = static_cast<float *>(malloc(static_cast<size_t>(p) * 2 * sizeof(float))), *out = in + p;
    if (!in) return 1;
    for (int64_t first = 0, k = 0; first < n; first += block, k++) {
        const float *scale = scales + k * p;
        for (int64_t j = 0; j < p; j++) {
            in[j] = scale[j] * v[j];
            out[j] = 0.0f;
        }
        gram_product(n - first < block ? n - first : block, p, packed + first * p, in, out);
        for (int64_t j = 0; j < p; j++) y[j] += scale[j] * out[j];
    }
    free(in);
    return 0;
}

TK_API int64_t tk_version() { return 13; }

// The first 16 digits of the SHA-256 of this file when the library was built (scripts/build_native.sh).
#ifndef TK_SOURCE
#define TK_SOURCE ""
#endif
TK_API const char *tk_source() { return TK_SOURCE; }

// The products that the rows of a restraint make in the normal matrix (docs/findings/restraint-speed.md).  The rows
// first..last-1 are sparse (CSR: indptr, cols, vals), and for each of them, each pair of entries p, q with cols[p] <= cols[q]
// gives one product scale[row] * vals[p] * vals[q] for the place (cols[p], cols[q]) of the packed upper triangle (by rows) of
// the matrix of order n, in the order of the rows, then p, then q.  A column that a row has twice (the two atoms of a
// distance to one of its own images) makes the products of its entries one by one, which add up to the square of their sum.
// The caller adds the products to its matrix in this order, which does not depend on the threads.  `index` and `value` must
// have room for the sum of the squares of the numbers of entries of the rows; the number of products is returned.
TK_API int64_t tk_restraint_pairs(int64_t n, int64_t first, int64_t last, const int64_t *indptr, const int32_t *cols,
                                  const double *vals, const double *scale, int64_t *index, double *value) {
    int64_t k = 0;
    for (int64_t r = first; r < last; r++) {
        const int64_t begin = indptr[r], end = indptr[r + 1];
        for (int64_t p = begin; p < end; p++) {
            const int64_t i = cols[p];
            const double sv = scale[r] * vals[p];
            const int64_t base = i * n - i * (i + 1) / 2;
            for (int64_t q = begin; q < end; q++) {
                const int64_t j = cols[q];
                if (i <= j) {
                    index[k] = base + j;
                    value[k] = sv * vals[q];
                    k++;
                }
            }
        }
    }
    return k;
}
