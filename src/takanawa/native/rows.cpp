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

// The same in single precision (the J of docs/findings/fp32.md): cos and sin of 2 pi x (x: turns), and exp(a), multiplied;
// a in [-80, 80] (float's range), the series cut where float's last bit is.  An argument of any size is reduced in float
// (the all-float phase of the study), or the caller reduces it to [-1/2, 1/2] in double first.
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
        for (int64_t c = 0; c < m->n_grad; c++) {
            const double v = f * grad[c];
            for (int64_t e = m->jac_start[c]; e < m->jac_start[c + 1]; e++) row[m->jac_row[e]] += m->jac_value[e] * v;
        }
    }
    free(store);
    return 0;
}

// ---- single precision (the J of docs/findings/fp32.md) ----
//
// The same rows with the work in float: R is float, D the type of the rows written (float or double), PHASE64 reduces the
// phase 2 pi (h x + k y + l z + h t) to [-1/2, 1/2] turns in double before it becomes float (otherwise all float), ACC the
// type of the sums over the atoms of a scattering type.  F and I come back as double (the float values widened).
// Returns 0, 1 (no memory) or 2 (a value is not finite: the exponent of a very negative U is beyond float's range; the
// caller makes the rows again in double).
template <typename D, bool PHASE64, typename ACC>
static int rows_single(const Model *m, int64_t n, const int32_t *hkl, const double *f0, const double *d_star_sq,
                       const double *add, double *f_out, double *i_out, D *design, const int64_t *target,
                       const double *factor) {
    typedef float R;
    const int64_t na = m->n_atoms, ns = m->n_ops, nt = m->n_types;
    const int64_t pad = (na + 15) / 16 * 16;
    // the model as float: x y z (3), u (6), u_iso, occ, weight, then the work arrays
    const int64_t nconv = 3 * pad + 6 * pad + 3 * pad;
    R *store = static_cast<R *>(calloc(nconv + pad * (2 * ns + 12) + 3 * ns + m->n_grad + 1 + 12 * ns, sizeof(R)));
    if (!store) return 1;
    R *xf = store, *yf = xf + pad, *zf = yf + pad, *uf = zf + pad, *uif = uf + 6 * pad, *occf = uif + pad,
      *wf = occf + pad;
    for (int64_t j = 0; j < na; j++) {
        xf[j] = static_cast<R>(m->x[j]); yf[j] = static_cast<R>(m->y[j]); zf[j] = static_cast<R>(m->z[j]);
        for (int d = 0; d < 6; d++) uf[d * pad + j] = static_cast<R>(m->u[d * na + j]);
        uif[j] = static_cast<R>(m->u_iso[j]); occf[j] = static_cast<R>(m->occ[j]); wf[j] = static_cast<R>(m->weight[j]);
    }
    R *zr = wf + pad, *zi = zr + pad * ns;
    R *scale = zi + pad * ns, *g = scale + pad;                       // g: [11][pad]
    R *hr = g + 11 * pad, *grad = hr + 3 * ns;
    R *rotf = grad + m->n_grad + 1, *transf = rotf + 9 * ns;           // 9 ns + 3 ns floats
    for (int64_t s = 0; s < 9 * ns; s++) rotf[s] = static_cast<R>(m->rot[s]);
    for (int64_t s = 0; s < 3 * ns; s++) transf[s] = static_cast<R>(m->trans[s]);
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
            const R ht = h * transf[3 * s] + k * transf[3 * s + 1] + l * transf[3 * s + 2];
            const R q11 = -TWO_PI_SQ_F * h1 * h1, q22 = -TWO_PI_SQ_F * h2 * h2, q33 = -TWO_PI_SQ_F * h3 * h3,
                    q12 = -2 * TWO_PI_SQ_F * h1 * h2, q13 = -2 * TWO_PI_SQ_F * h1 * h3,
                    q23 = -2 * TWO_PI_SQ_F * h2 * h3;
            const R *RESTRICT x = xf, *RESTRICT y = yf, *RESTRICT z = zf, *RESTRICT u = uf;
            R *RESTRICT r = zr + pad * s, *RESTRICT q = zi + pad * s;
            if (PHASE64) {
                // the integer turns are taken off in double (the indices of the operation are exact in double)
                const double d1 = hd * Rd[0] + kd * Rd[3] + ld * Rd[6], d2 = hd * Rd[1] + kd * Rd[4] + ld * Rd[7],
                             d3 = hd * Rd[2] + kd * Rd[5] + ld * Rd[8];
                const double dt = hd * Td[0] + kd * Td[1] + ld * Td[2];
                const double *RESTRICT xd = m->x, *RESTRICT yd = m->y, *RESTRICT zd = m->z;
                for (int64_t j = 0; j < na; j++) {
                    R a = q11 * u[j] + q22 * u[pad + j] + q33 * u[2 * pad + j] + q12 * u[3 * pad + j]
                        + q13 * u[4 * pad + j] + q23 * u[5 * pad + j];
                    const double turns = d1 * xd[j] + d2 * yd[j] + d3 * zd[j] + dt;
                    wave(static_cast<R>(turns - ((turns + ROUND) - ROUND)), clamp(a), r[j], q[j]);
                }
            } else {
                for (int64_t j = 0; j < na; j++) {
                    R a = q11 * u[j] + q22 * u[pad + j] + q33 * u[2 * pad + j] + q12 * u[3 * pad + j]
                        + q13 * u[4 * pad + j] + q23 * u[5 * pad + j];
                    wave(h1 * x[j] + h2 * y[j] + h3 * z[j] + ht, clamp(a), r[j], q[j]);
                }
            }
        }
        {
            const R *RESTRICT w = wf, *RESTRICT ui = uif;
            if (m->any_iso) {
                const R b = -TWO_PI_SQ_F * static_cast<R>(d_star_sq[i]);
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
        ACC fr = 0, fi = 0;
        for (int64_t t = 0; t < nt; t++) {
            ACC a = 0, b = 0;
            for (int64_t j = m->type_start[t]; j < m->type_start[t + 1]; j++) {
                const ACC w = static_cast<ACC>(scale[j] * occf[j]);
                a += w * sr[j];
                b += w * si[j];
            }
            if (m->centric) {
                const ACC p = a + (c_re * a + c_im * b), q = b + (c_im * a - c_re * b);
                a = p; b = q;
            }
            const ACC ffr = static_cast<ACC>(f0[nt * i + t] + m->fp[t]), ffi = static_cast<ACC>(m->fdp[t]);
            fr += ffr * a - ffi * b;
            fi += ffr * b + ffi * a;
        }
        R frf = static_cast<R>(fr), fif = static_cast<R>(fi);
        if (add) { frf += static_cast<R>(add[2 * i]); fif += static_cast<R>(add[2 * i + 1]); }
        const R intensity = frf * frf + fif * fif;
        f_out[2 * i] = frf; f_out[2 * i + 1] = fif;
        i_out[i] = intensity;
        if (!(intensity <= 3.0e38f)) bad = 1;       // also NaN
        if (!design) continue;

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
        D *RESTRICT row = design + (target ? target[i] : i) * m->n_rows;
        if (!target) memset(row, 0, m->n_rows * sizeof(D));
        const R f = target ? static_cast<R>(factor[i]) : 1.0f;
        for (int64_t c = 0; c < m->n_grad; c++) {
            const R v = f * grad[c];
            for (int64_t e = m->jac_start[c]; e < m->jac_start[c + 1]; e++)
                row[m->jac_row[e]] += static_cast<D>(m->jac_value[e] * v);
        }
    }
    free(store);
    return bad ? 2 : 0;
}

// flags: 1 the phase reduced in double, 2 sums over the atoms of a type in float (otherwise double), 4 the rows are
// float (otherwise double).
TK_API int tk_rows_single(const Model *m, int64_t n, const int32_t *hkl, const double *f0,
                          const double *d_star_sq, const double *add, double *f_out, double *i_out, void *design,
                          const int64_t *target, const double *factor, int64_t flags) {
    const bool phase64 = flags & 1, acc_float = flags & 2, rows_float = flags & 4;
#define TK_CALL(D, P, A) return rows_single<D, P, A>(m, n, hkl, f0, d_star_sq, add, f_out, i_out, \
                                                      static_cast<D *>(design), target, factor)
    if (rows_float) {
        if (phase64) { if (acc_float) TK_CALL(float, true, float); else TK_CALL(float, true, double); }
        else { if (acc_float) TK_CALL(float, false, float); else TK_CALL(float, false, double); }
    } else {
        if (phase64) { if (acc_float) TK_CALL(double, true, float); else TK_CALL(double, true, double); }
        else { if (acc_float) TK_CALL(double, false, float); else TK_CALL(double, false, double); }
    }
#undef TK_CALL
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

// The normal equations with the scale factor eliminated (scitbx's reduced equations), as a packed upper triangle by
// rows: (k^2 N + k (yc gk^T + gk yc^T) + yc2 gk gk^T) / norm, N the p x p matrix `normal` (its upper triangle is read).
TK_API void tk_reduce(int64_t p, const double *normal, const double *yc, const double *gk, double k, double yc2,
                      double norm, double *packed) {
    const double kk = k * k;
    for (int64_t i = 0; i < p; i++) {
        const double *RESTRICT row = normal + i * p;
        const double yi = yc[i], gi = gk[i];
        for (int64_t j = i; j < p; j++)
            packed[j - i] = ((row[j] * kk + k * (yi * gk[j] + gi * yc[j])) + yc2 * (gi * gk[j])) / norm;
        packed += p - i;
    }
}

// A packed upper triangle by rows to and from the upper triangle of a row-major n x n matrix.
TK_API void tk_unpack(int64_t n, const double *packed, double *dense) {
    for (int64_t i = 0; i < n; i++) {
        memcpy(dense + i * n + i, packed, (n - i) * sizeof(double));
        packed += n - i;
    }
}

TK_API void tk_pack(int64_t n, const double *dense, double *packed) {
    for (int64_t i = 0; i < n; i++) {
        memcpy(packed, dense + i * n + i, (n - i) * sizeof(double));
        packed += n - i;
    }
}

// sum += part, both row-major n x n, the upper triangle only.
TK_API void tk_add_upper(int64_t n, const double *part, double *sum) {
    for (int64_t i = 0; i < n; i++) {
        const double *RESTRICT a = part + i * n;
        double *RESTRICT b = sum + i * n;
        for (int64_t j = i; j < n; j++) b[j] += a[j];
    }
}

// The single-precision parts (docs/findings/fp32.md; TAKANAWA_FP32 in fp32.py).
// Like tk_weigh, but the weighted row goes to `out` as float32 (design is not changed); yo and yc are sums in double of
// the double rows, as before.
TK_API void tk_weigh32(int64_t n, int64_t p, const double *w, const double *fo, const double *fc,
                       const double *design, double *yo, double *yc, float *out) {
    for (int64_t i = 0; i < n; i++) {
        const double *RESTRICT row = design + i * p;
        float *RESTRICT o = out + i * p;
        double *RESTRICT a = yo, *RESTRICT b = yc;
        const double wo = w[i] * fo[i], wc = w[i] * fc[i], root = sqrt(w[i]);
        for (int64_t j = 0; j < p; j++) {
            const double v = row[j];
            a[j] += v * wo;
            b[j] += v * wc;
            o[j] = static_cast<float>(v * root);
        }
    }
}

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

// TF32 (10 bits of mantissa), round to nearest even, of a float: the rows that a tensor core multiplies.
static inline float tf32(float x) {
    uint32_t u;
    memcpy(&u, &x, 4);
    if ((u & 0x7f800000u) == 0x7f800000u) return x;         // inf, NaN
    u += 0x0fffu + ((u >> 13) & 1u);
    u &= ~0x1fffu;
    memcpy(&x, &u, 4);
    return x;
}

// Like tk_weigh32, with the row as float first (what the rows of a float product are) and then as TF32: `high` gets
// the TF32 rounding H; with `split` `low` gets the TF32 rounding of what is left, L (so that H + L is the float row up to
// 2^-21), for HtH + HtL + LtH (TF32x3).
TK_API void tk_weigh_tf32(int64_t n, int64_t p, const double *w, const double *fo, const double *fc,
                          const double *design, double *yo, double *yc, float *high, float *low, int64_t split) {
    for (int64_t i = 0; i < n; i++) {
        const double *RESTRICT row = design + i * p;
        float *RESTRICT h = high + i * p;
        float *RESTRICT l = low + i * p;
        double *RESTRICT a = yo, *RESTRICT b = yc;
        const double wo = w[i] * fo[i], wc = w[i] * fc[i], root = sqrt(w[i]);
        for (int64_t j = 0; j < p; j++) {
            const double v = row[j];
            a[j] += v * wo;
            b[j] += v * wc;
            const float x = static_cast<float>(v * root);
            const float hi = tf32(x);
            h[j] = hi;
            if (split) l[j] = tf32(x - hi);
        }
    }
}

// The study of 16-bit products (docs/findings/fp32.md, "FP16 and BF16"; TAKANAWA_FP32 F16, F16raw, F16x2, B16, B16x3).
// BF16 (7 bits of mantissa and the hidden one, the range of float), round to nearest even, of a float.
static inline float bf16(float x) {
    uint32_t u;
    memcpy(&u, &x, 4);
    if ((u & 0x7f800000u) == 0x7f800000u) return x;         // inf, NaN
    u += 0x7fffu + ((u >> 16) & 1u);
    u &= 0xffff0000u;
    memcpy(&x, &u, 4);
    return x;
}

// FP16 (10 bits of mantissa and the hidden one, exponent -14 to 15, subnormals as multiples of 2^-24), round to nearest even,
// of a float: what is too large for it becomes infinity.  counts[0]: a value that is not zero became zero, counts[1]: the
// result is a subnormal, counts[2]: the result is infinity.
static inline float fp16(float x, int64_t *counts) {
    uint32_t u;
    memcpy(&u, &x, 4);
    const uint32_t sign = u & 0x80000000u;
    u &= 0x7fffffffu;
    if (u >= 0x7f800000u) return x;                         // inf, NaN
    if (u < 0x38800000u) {                                  // below 2^-14
        uint32_t q = 0;
        const int64_t field = u >> 23;
        if (field != 0) {                                   // (a float subnormal is below 2^-126: zero)
            const uint64_t m = (1u << 23) | (u & 0x7fffffu);    // |x| = m 2^(field - 150); the result q 2^-24
            const int64_t s = 126 - field;                  // = -(field - 127) - 1, at least 14
            if (s < 25) {
                q = static_cast<uint32_t>(m >> s);
                const uint64_t rest = m & ((static_cast<uint64_t>(1) << s) - 1), half = static_cast<uint64_t>(1) << (s - 1);
                if (rest > half || (rest == half && (q & 1u))) q++;
            }
        }
        if (q == 0 && u != 0) counts[0]++;
        if (q > 0 && q < 1024) counts[1]++;
        const float r = static_cast<float>(q) * 5.9604644775390625e-8f;     // 2^-24
        memcpy(&u, &r, 4);
        u |= sign;
    } else {
        u += 0xfffu + ((u >> 13) & 1u);
        u &= ~0x1fffu;
        if (u >= 0x47800000u) {                             // 65536 and more
            u = 0x7f800000u;
            counts[2]++;
        }
        u |= sign;
    }
    memcpy(&x, &u, 4);
    return x;
}

// e[j]: the exponent that puts the largest |rows[., j]| (n x p floats, row-major) into [1, 2) (0 for a column of zeros);
// `maxima` (p floats) is the work space.
TK_API void tk_lowprec_exponents(int64_t n, int64_t p, const float *rows, float *maxima, int32_t *e) {
    for (int64_t j = 0; j < p; j++) maxima[j] = 0.0f;
    for (int64_t i = 0; i < n; i++) {
        const float *RESTRICT row = rows + i * p;
        for (int64_t j = 0; j < p; j++) {
            const float v = row[j] < 0.0f ? -row[j] : row[j];
            if (v > maxima[j]) maxima[j] = v;
        }
    }
    for (int64_t j = 0; j < p; j++) {
        uint32_t u;
        memcpy(&u, maxima + j, 4);
        const int32_t field = static_cast<int32_t>(u >> 23);
        e[j] = (u == 0 || field >= 255) ? 0 : (field == 0 ? -126 : field - 127);
    }
}

static inline float power_of_two(int32_t k) {              // 2^k as a float, k from -126 to 127
    const uint32_t u = static_cast<uint32_t>(k + 127) << 23;
    float x;
    memcpy(&x, &u, 4);
    return x;
}

// The rows of 16 bits (as float32 numbers) that a tensor core multiplies, from the float32 rows.  With e (not null) the
// column j is multiplied by 2^-e[j] first (the range of FP16 is small).
//   kind 1 (F16, F16raw): a = FP16 of the row.
//   kind 2 (F16x2): a = H = FP16 of the row, b = L = FP16 of (the row - H) 2^11 (the range again), so that the row is H + L 2^-11.
//   kind 3 (B16): a = BF16 of the row.
//   kind 4 (B16x3): a = H, b = M, c = L: BF16 of the row, of what is left, of what is left again (H + M + L is the row up to 2^-24).
// counts (4 numbers): see fp16 above, and counts[3] the elements.
TK_API void tk_lowprec_split(int64_t n, int64_t p, const float *rows, const int32_t *e, int64_t kind, float *a, float *b,
                             float *c, int64_t *counts) {
    for (int64_t i = 0; i < n; i++) {
        const float *RESTRICT row = rows + i * p;
        float *RESTRICT ha = a + i * p;
        float *hb = b + i * p;
        float *hc = c + i * p;
        for (int64_t j = 0; j < p; j++) {
            float x = row[j];
            if (e != nullptr) x *= power_of_two(-e[j]);
            if (kind == 1) {
                ha[j] = fp16(x, counts);
            } else if (kind == 2) {
                const float h = fp16(x, counts);
                ha[j] = h;
                hb[j] = fp16((x - h) * 2048.0f, counts);
            } else if (kind == 3) {
                ha[j] = bf16(x);
            } else {
                const float h = bf16(x), r1 = x - h, m = bf16(r1);
                ha[j] = h;
                hb[j] = m;
                hc[j] = bf16(r1 - m);
            }
        }
        counts[3] += p;
    }
}

// part (double) = the upper triangle of part32 (float) times back[i] back[j] (powers of two; null: 1), both row-major n x n.
TK_API void tk_widen_upper_scaled(int64_t n, const float *part32, const double *back, double *part) {
    for (int64_t i = 0; i < n; i++) {
        const float *RESTRICT a = part32 + i * n;
        double *RESTRICT b = part + i * n;
        if (back == nullptr) {
            for (int64_t j = i; j < n; j++) b[j] = static_cast<double>(a[j]);
        } else {
            for (int64_t j = i; j < n; j++) b[j] = static_cast<double>(a[j]) * (back[i] * back[j]);
        }
    }
}

// part (double) = the upper triangle of part32 (float), both row-major n x n.
TK_API void tk_widen_upper(int64_t n, const float *part32, double *part) {
    for (int64_t i = 0; i < n; i++) {
        const float *RESTRICT a = part32 + i * n;
        double *RESTRICT b = part + i * n;
        for (int64_t j = i; j < n; j++) b[j] = static_cast<double>(a[j]);
    }
}

// The packed upper triangle (by rows) scaled by dinv[i] dinv[j] (a unit diagonal) into the upper triangle of a row-major
// n x n matrix, as float or as double (the double one also symmetric when `full`).
TK_API void tk_scale_unpack32(int64_t n, const double *packed, const double *dinv, float *out) {
    for (int64_t i = 0; i < n; i++) {
        for (int64_t j = i; j < n; j++) out[i * n + j] = static_cast<float>(packed[j - i] * dinv[i] * dinv[j]);
        packed += n - i;
    }
}

TK_API void tk_scale_unpack64(int64_t n, const double *packed, const double *dinv, double *out, int64_t full) {
    for (int64_t i = 0; i < n; i++) {
        for (int64_t j = i; j < n; j++) {
            const double v = packed[j - i] * dinv[i] * dinv[j];
            out[i * n + j] = v;
            if (full) out[j * n + i] = v;
        }
        packed += n - i;
    }
}

// packed[i][j] = dense[i][j] dinv[i] dinv[j] for the upper triangle of a row-major float or double matrix.
TK_API void tk_pack_unscale32(int64_t n, const float *dense, const double *dinv, double *packed) {
    for (int64_t i = 0; i < n; i++) {
        for (int64_t j = i; j < n; j++) packed[j - i] = static_cast<double>(dense[i * n + j]) * dinv[i] * dinv[j];
        packed += n - i;
    }
}

TK_API void tk_pack_unscale64(int64_t n, const double *dense, const double *dinv, double *packed) {
    for (int64_t i = 0; i < n; i++) {
        for (int64_t j = i; j < n; j++) packed[j - i] = dense[i * n + j] * dinv[i] * dinv[j];
        packed += n - i;
    }
}

TK_API int64_t tk_version() { return 5; }

// The first 16 digits of the SHA-256 of this file when the library was built (scripts/build_native.sh).
#ifndef TK_SOURCE
#define TK_SOURCE ""
#endif
TK_API const char *tk_source() { return TK_SOURCE; }
