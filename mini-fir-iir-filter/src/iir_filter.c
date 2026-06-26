/**
 * @file iir_filter.c
 * @brief IIR filter implementation — DF-I, DF-II-T, SOS cascade, bilinear design
 *
 * Reference: Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed, Ch. 7
 *            Proakis & Manolakis, "Digital Signal Processing", 4th ed, Ch. 10
 *            Parks & Burrus, "Digital Filter Design", 1987
 *
 * IIR filters achieve sharp transitions with fewer coefficients than FIR,
 * but cannot achieve exact linear phase. Stability must be verified.
 */

#include "iir_filter.h"
#include "filter_analysis.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * Memory Management
 * ============================================================================ */

iir_df_t *iir_df_alloc(size_t M, size_t N)
{
    iir_df_t *f = (iir_df_t *)calloc(1, sizeof(iir_df_t));
    if (!f) return NULL;
    f->b = (double *)calloc(M + 1, sizeof(double));
    f->a = (double *)calloc(N + 1, sizeof(double));
    if (!f->b || !f->a) {
        free(f->b); free(f->a); free(f); return NULL;
    }
    f->M = M;
    f->N = N;
    f->a[0] = 1.0;  /* Convention: a0 = 1 */
    f->gain = 1.0;
    f->is_stable = 0;
    return f;
}

void iir_df_free(iir_df_t *f)
{
    if (f) { free(f->b); free(f->a); free(f); }
}

iir_sos_filter_t *iir_sos_alloc(size_t nsos)
{
    if (nsos == 0) return NULL;
    iir_sos_filter_t *sf = (iir_sos_filter_t *)calloc(1, sizeof(iir_sos_filter_t));
    if (!sf) return NULL;
    sf->sos = (iir_sos_t *)calloc(nsos, sizeof(iir_sos_t));
    if (!sf->sos) { free(sf); return NULL; }
    sf->nsos = nsos;
    sf->overall_gain = 1.0;
    return sf;
}

void iir_sos_free(iir_sos_filter_t *sf)
{
    if (sf) { free(sf->sos); free(sf); }
}

iir_state_t *iir_state_alloc(size_t order)
{
    iir_state_t *st = (iir_state_t *)calloc(1, sizeof(iir_state_t));
    if (!st) return NULL;
    st->state_len = order + 1; /* max(M,N) + 1 for DF2T */
    st->w = (double *)calloc(st->state_len, sizeof(double));
    if (!st->w) { free(st); return NULL; }
    return st;
}

void iir_state_free(iir_state_t *st)
{
    if (st) { free(st->w); free(st); }
}

void iir_state_reset(iir_state_t *st)
{
    if (st && st->w) {
        memset(st->w, 0, st->state_len * sizeof(double));
    }
}

/* ============================================================================
 * Core Filtering: Direct Form I (L3)
 *
 * Difference equation:
 *   y[n] = Σ_{k=0}^{M} b_k·x[n-k] - Σ_{k=1}^{N} a_k·y[n-k]
 *
 * This is the simplest, most intuitive form but requires 2·max(M,N)
 * delay elements.
 * ============================================================================ */

double iir_df1_sample(const iir_df_t *f, const double *x, const double *y)
{
    if (!f || !x || !y) return 0.0;

    double result = 0.0;

    /* Numerator (feed-forward): Σ b_k * x[n-k] */
    for (size_t k = 0; k <= f->M; k++) {
        result += f->b[k] * x[f->M - k]; /* x[0] = x[n], x[M] = x[n-M] */
    }

    /* Denominator (feedback): -Σ a_k * y[n-k] for k ≥ 1 */
    for (size_t k = 1; k <= f->N; k++) {
        result -= f->a[k] * y[k - 1]; /* y[0] = y[n-1], y[1] = y[n-2], ... */
    }

    return result;
}

/* ============================================================================
 * Direct Form II Transposed (L3)
 *
 * This is the workhorse structure used in practice.
 *
 * Algorithm per sample:
 *   y = b[0] * w[0]
 *   for k = 0..order-1:
 *     w[k] = (x if k==0 else 0) + b[k+1]*w[k+1] - a[k+1]*w[k+1] ... wait
 *
 * More precisely (DF2T):
 *   y[n] = b[0]*w_0[n] + b[1]*w_1[n] + ... + b[M]*w_M[n]
 *   w_k[n] = x[n]δ_{k,0} - a[k]*w_0[n] + w_{k-1}[n-1]  ... this is messy
 *
 * The practical form (as commonly coded):
 *   w[0] = x - a[1]*w[1] - a[2]*w[2] - ... - a[N]*w[N]
 *   y = b[0]*w[0] + b[1]*w[1] + ... + b[M]*w[M]
 *   Then shift: w[k] ← w[k-1] for k = max(M,N) down to 1
 *
 * But this has a delay-free loop from w[0] to itself through a[1]*w[1]...
 * which is fine as a forward substitution.
 * ============================================================================ */

double iir_df2t_sample(iir_df_t *f, iir_state_t *st, double x_in)
{
    if (!f || !st || !st->w) return 0.0;

    size_t max_order = (f->M > f->N) ? f->M : f->N;
    double *w = st->w;

    /*
     * DF2T implementation:
     * State array w[k] holds the k-th delay element.
     * Feeding x[n] through the structure in one pass:
     *
     * y[n] = b[0] * x[n] + w[0]
     * w[0] = b[1] * x[n] - a[1] * y[n] + w[1]
     * w[1] = b[2] * x[n] - a[2] * y[n] + w[2]
     * ...
     * w[k] = b[k+1]*x[n] - a[k+1]*y[n] + w[k+1]
     */

    double y = f->b[0] * x_in + w[0];

    for (size_t k = 0; k < max_order; k++) {
        double b_k1 = (k + 1 <= f->M) ? f->b[k + 1] : 0.0;
        double a_k1 = (k + 1 <= f->N) ? f->a[k + 1] : 0.0;
        double w_kp1 = (k + 1 < max_order) ? w[k + 1] : 0.0;
        w[k] = b_k1 * x_in - a_k1 * y + w_kp1;
    }

    return y;
}

/* ============================================================================
 * SOS Cascaded Filtering (L5)
 *
 * Processing: for each sample, cascade through all SOS sections:
 *   v_0[n] = x[n] · overall_gain
 *   v_k[n] = H_k(z) · v_{k-1}[n]
 *   y[n] = v_{nsos-1}[n]
 *
 * Each biquad uses DF2T internally for numerical robustness.
 * ============================================================================ */

void iir_sos_block(const iir_sos_filter_t *sf, const double *x,
                   double *y, size_t block_len)
{
    if (!sf || !sf->sos || !x || !y || block_len == 0) return;

    /*
     * For each sample, cascade through all sections.
     * Each section maintains its own 2-element state buffer.
     */

    /* Allocate per-section state buffers */
    double **states = (double **)malloc(sf->nsos * sizeof(double *));
    if (!states) return;
    for (size_t s = 0; s < sf->nsos; s++) {
        states[s] = (double *)calloc(2, sizeof(double));
        if (!states[s]) {
            for (size_t j = 0; j < s; j++) free(states[j]);
            free(states);
            return;
        }
    }

    for (size_t n = 0; n < block_len; n++) {
        double v = x[n] * sf->overall_gain;

        for (size_t s = 0; s < sf->nsos; s++) {
            iir_sos_t *sec = &sf->sos[s];
            double *st = states[s];

            /*
             * Biquad DF2T:
             *   y = b0·v + w0
             *   w0 = b1·v - a1·y + w1
             *   w1 = b2·v - a2·y
             */
            double y_sec = sec->b0 * v + st[0];
            double w0_new = sec->b1 * v - sec->a1 * y_sec + st[1];
            double w1_new = sec->b2 * v - sec->a2 * y_sec;

            st[0] = w0_new;
            st[1] = w1_new;
            v = y_sec * sec->gain;
        }

        y[n] = v;
    }

    for (size_t s = 0; s < sf->nsos; s++) free(states[s]);
    free(states);
}

/* ============================================================================
 * Frequency Response (L3)
 * ============================================================================ */

double complex iir_frequency_response(const iir_df_t *f, double omega)
{
    if (!f) return 0.0;

    double complex num = 0.0, den = 0.0;

    /* Numerator: B(e^{jω}) = Σ b_k·e^{-jωk} */
    for (size_t k = 0; k <= f->M; k++) {
        double theta = -omega * k;
        num += f->b[k] * (cos(theta) + sin(theta) * I);
    }

    /* Denominator: A(e^{jω}) = 1 + Σ a_k·e^{-jωk} */
    den = 1.0;
    for (size_t k = 1; k <= f->N; k++) {
        double theta = -omega * k;
        den += f->a[k] * (cos(theta) + sin(theta) * I);
    }

    return num / den;
}

double complex iir_sos_frequency_response(const iir_sos_filter_t *sf, double omega)
{
    if (!sf || !sf->sos) return 0.0;

    double complex H = sf->overall_gain;
    for (size_t s = 0; s < sf->nsos; s++) {
        iir_sos_t *sec = &sf->sos[s];
        double theta = omega;
        double complex num = sec->b0
                           + sec->b1 * (cos(-theta) + sin(-theta) * I)
                           + sec->b2 * (cos(-2*theta) + sin(-2*theta) * I);
        double complex den = 1.0
                           + sec->a1 * (cos(-theta) + sin(-theta) * I)
                           + sec->a2 * (cos(-2*theta) + sin(-2*theta) * I);
        H *= (num / den) * sec->gain;
    }
    return H;
}

void iir_magnitude_response(const iir_df_t *f, double *mag, double *phase, size_t n_pts)
{
    if (!f || !mag || n_pts == 0) return;
    for (size_t i = 0; i < n_pts; i++) {
        double omega = M_PI * i / (double)(n_pts - 1);
        double complex H = iir_frequency_response(f, omega);
        mag[i] = cabs(H);
        if (phase) phase[i] = carg(H);
    }
}

void iir_group_delay(const iir_df_t *f, double *delay, size_t n_pts)
{
    if (!f || !delay || n_pts == 0) return;

    for (size_t i = 0; i < n_pts; i++) {
        double omega = M_PI * i / (double)(n_pts - 1);

        double complex B = 0.0, Bprime = 0.0;
        double complex A = 1.0, Aprime = 0.0;

        for (size_t k = 0; k <= f->M; k++) {
            double theta = -omega * k;
            double complex eterm = cos(theta) + sin(theta) * I;
            B += f->b[k] * eterm;
            Bprime += f->b[k] * k * eterm;
        }
        for (size_t k = 1; k <= f->N; k++) {
            double theta = -omega * k;
            double complex eterm = cos(theta) + sin(theta) * I;
            A += f->a[k] * eterm;
            Aprime += f->a[k] * k * eterm;
        }

        /* τ(ω) = Re{ B'/B - A'/A }  (both scaled correctly) */
        double complex ratio = Bprime / B - Aprime / A;
        delay[i] = creal(ratio);
    }
}

/* ============================================================================
 * Stability Analysis (L3/L4)
 *
 * Uses Jury's test when degree ≤ 10, otherwise pole computation.
 * ============================================================================ */

/**
 * @brief Check if |z| < 1 for a complex number
 */
static int inside_unit_circle(double complex z)
{
    return creal(z) * creal(z) + cimag(z) * cimag(z) < 1.0;
}

/**
 * @brief Simple eigenvalue method for polynomial roots (degree ≤ 4: analytical)
 */
static void quadratic_roots(double a, double b, double c,
                            double complex *r1, double complex *r2)
{
    double disc = b * b - 4.0 * a * c;
    if (disc >= 0.0) {
        double sqrt_d = sqrt(disc);
        *r1 = (-b + sqrt_d) / (2.0 * a);
        *r2 = (-b - sqrt_d) / (2.0 * a);
    } else {
        double re = -b / (2.0 * a);
        double im = sqrt(-disc) / (2.0 * a);
        *r1 = re + im * I;
        *r2 = re - im * I;
    }
}

/**
 * @brief Find polynomial roots via companion matrix eigenvalues (QR iteration)
 *
 * For degree ≤ 2: analytical formula
 * For degree > 2: simplified Laguerre's method per pole
 *
 * Laguerre's method converges cubically for isolated roots.
 */
__attribute__((unused))
static void find_roots_laguerre(const double *coeffs, size_t deg,
                                double complex *roots)
{
    if (deg == 0) return;
    if (deg == 1) {
        roots[0] = -coeffs[0] / coeffs[1];
        return;
    }
    if (deg == 2) {
        quadratic_roots(coeffs[2], coeffs[1], coeffs[0], &roots[0], &roots[1]);
        return;
    }

    /* Copy coefficients to mutable array (descending order for Laguerre) */
    double *P = (double *)malloc((deg + 1) * sizeof(double));
    for (size_t i = 0; i <= deg; i++) P[i] = coeffs[deg - i];
    size_t remaining = deg;

    for (size_t found = 0; found < deg && remaining > 0; found++) {
        /* Initial guess: random point on circle */
        double angle = (double)found * 2.0 * M_PI / deg + 0.7;
        double complex z = cos(angle) + sin(angle) * I;
        double complex dz;

        /* Laguerre iteration */
        for (int iter = 0; iter < 50; iter++) {
            /* Evaluate P(z), P'(z), P''(z) */
            double complex Pz = 0.0, Pz1 = 0.0, Pz2 = 0.0;
            for (int k = remaining; k >= 0; k--) {
                Pz  = Pz  * z + P[k];
                if (k > 0) Pz1 = Pz1 * z + (double)k * P[k];
                if (k > 1) Pz2 = Pz2 * z + (double)k * (k - 1) * P[k - 1];
            }
            /* Actually, these recurrences need correction. Using Horner for each. */
            Pz = 0.0;
            for (int k = remaining; k >= 0; k--) Pz = Pz * z + P[k];
            Pz1 = 0.0;
            for (int k = remaining; k >= 1; k--) Pz1 = Pz1 * z + k * P[k];
            Pz2 = 0.0;
            for (int k = remaining; k >= 2; k--) Pz2 = Pz2 * z + k * (k - 1) * P[k];

            if (cabs(Pz) < 1e-15) break;

            double n = (double)remaining;
            double complex G = Pz1 / Pz;
            double complex H = G * G - Pz2 / Pz;
            double complex denom1 = G + sqrt((n - 1.0) * (n * H - G * G));
            double complex denom2 = G - sqrt((n - 1.0) * (n * H - G * G));
            double complex denom = (cabs(denom1) > cabs(denom2)) ? denom1 : denom2;

            if (cabs(denom) < 1e-15) break;

            dz = n / denom;
            z = z - dz;

            if (cabs(dz) < 1e-12 * (1.0 + cabs(z))) break;
        }

        roots[found] = z;

        /* Deflate polynomial */
        if (cimag(z) == 0.0) {
            /* Real root: divide by (x - z) */
            double complex prev = P[remaining];
            for (int k = remaining - 1; k >= 0; k--) {
                double complex curr = P[k] + z * prev;
                P[k] = creal(prev); /* store deflated */
                prev = curr;
            }
            remaining--;
        } else if (found + 1 < deg) {
            /* Complex conjugate pair: use both */
            roots[found + 1] = conj(z);
            double complex z1 = z;
            /* Divide by (z-z1)(z-z1*) = z² - 2Re(z1)z + |z1|² */
            double r = -2.0 * creal(z1);
            double s = creal(z1) * creal(z1) + cimag(z1) * cimag(z1);

            /* Perform synthetic division by z² + r·z + s */
            for (int k = remaining - 2; k >= 0; k--) {
                P[k] = P[k] - r * P[k + 1] - s * P[k + 2];
            }
            remaining -= 2;
            found++; /* skip the conjugate slot */
        }
    }

    free(P);
}

size_t iir_find_poles(const iir_df_t *f, double complex *poles)
{
    if (!f || !poles || f->N == 0) return 0;

    /* Analytical solution for order 1 and 2 */
    if (f->N == 1) {
        /* 1 + a1*z^{-1} = 0 → z = -a1 */
        poles[0] = -f->a[1];
        return inside_unit_circle(poles[0]) ? 1 : 0;
    }
    if (f->N == 2) {
        /* 1 + a1*z^{-1} + a2*z^{-2} = 0 → z² + a1*z + a2 = 0 → z = (-a1 ± sqrt(a1² - 4a2))/2 */
        /* Wait, multiply by z²: z² + a1*z + a2 = 0 */
        double disc = f->a[1] * f->a[1] - 4.0 * f->a[2];
        if (disc >= 0.0) {
            double sqrt_d = sqrt(disc);
            poles[0] = (-f->a[1] + sqrt_d) / 2.0;
            poles[1] = (-f->a[1] - sqrt_d) / 2.0;
        } else {
            poles[0] = (-f->a[1])/2.0 + sqrt(-disc)/2.0 * I;
            poles[1] = (-f->a[1])/2.0 - sqrt(-disc)/2.0 * I;
        }
        size_t inside = 0;
        if (inside_unit_circle(poles[0])) inside++;
        if (inside_unit_circle(poles[1])) inside++;
        return inside;
    }

    /* For higher orders, use companion matrix QR method from filter_analysis */
    double *coeffs = (double *)malloc((f->N + 1) * sizeof(double));
    if (!coeffs) return 0;

    /* Convert to ascending monic coefficients: P(z) = a_N + a_{N-1}*z + ... + a_1*z^{N-1} + z^N */
    coeffs[0] = f->a[f->N];
    for (size_t i = 1; i < f->N; i++) coeffs[i] = f->a[f->N - i];
    coeffs[f->N] = 1.0;

    /* Use the QR-based root finder from filter_analysis */
    poly_find_roots(coeffs, f->N, poles);

    /* Count poles inside unit circle */
    size_t inside = 0;
    for (size_t k = 0; k < f->N; k++) {
        if (inside_unit_circle(poles[k])) inside++;
    }

    free(coeffs);
    return inside;
}

size_t iir_find_zeros(const iir_df_t *f, double complex *zeros)
{
    if (!f || !zeros || f->M == 0) return 0;

    /* Analytical for degree 1 and 2 */
    if (f->M == 1) {
        zeros[0] = -f->b[0] / f->b[1];
        return 1;
    }
    if (f->M == 2) {
        /* b2*z² + b1*z + b0 = 0 */
        if (fabs(f->b[2]) < 1e-15) {
            zeros[0] = -f->b[0] / f->b[1];
            return 1;
        }
        double disc = f->b[1]*f->b[1] - 4.0*f->b[2]*f->b[0];
        if (disc >= 0.0) {
            double sqrt_d = sqrt(disc);
            zeros[0] = (-f->b[1] + sqrt_d) / (2.0 * f->b[2]);
            zeros[1] = (-f->b[1] - sqrt_d) / (2.0 * f->b[2]);
        } else {
            zeros[0] = (-f->b[1])/(2.0*f->b[2]) + sqrt(-disc)/(2.0*f->b[2]) * I;
            zeros[1] = (-f->b[1])/(2.0*f->b[2]) - sqrt(-disc)/(2.0*f->b[2]) * I;
        }
        return 2;
    }

    /* Higher order: use companion matrix QR */
    double *coeffs = (double *)malloc((f->M + 1) * sizeof(double));
    if (!coeffs) return 0;

    for (size_t i = 0; i <= f->M; i++) coeffs[i] = f->b[f->M - i];

    poly_find_roots(coeffs, f->M, zeros);

    free(coeffs);
    return f->M;
}

int iir_is_stable(const iir_df_t *f)
{
    if (!f || f->N == 0) return 1; /* FIR-like (no poles) = stable */

    /*
     * Analytical stability checks for low-order filters.
     * These are exact — no numerical root finding needed.
     */
    if (f->N == 1) {
        /* H(z) = b0 / (1 + a1*z^{-1})
         * Pole at z = -a1. Stable iff |a1| < 1. */
        return (fabs(f->a[1]) < 1.0) ? 1 : 0;
    }

    if (f->N == 2) {
        /* H(z) = B(z) / (1 + a1*z^{-1} + a2*z^{-2})
         * Stability triangle: |a2| < 1 and |a1| < 1 + a2 */
        if (fabs(f->a[2]) >= 1.0) return 0;
        if (fabs(f->a[1]) >= 1.0 + f->a[2]) return 0;
        return 1;
    }

    /* For higher orders, use Jury stability test (no root finding needed) */
    /*
     * Jury test: convert denominator to descending coefficients for jury_stability_test.
     * A(z) = a[0] + a[1]*z^{-1} + ... + a[N]*z^{-N} = 0
     * Multiply by z^N: a[0]*z^N + a[1]*z^{N-1} + ... + a[N] = 0
     * Jury expects descending order: [a[0], a[1], ..., a[N]] = [1, a1, a2, ..., aN]
     */
    double *desc_a = (double *)malloc((f->N + 1) * sizeof(double));
    if (!desc_a) return -1;
    for (size_t i = 0; i <= f->N; i++) desc_a[i] = f->a[i];
    int stable = jury_stability_test(desc_a, f->N);
    free(desc_a);
    return stable;
}

/* ============================================================================
 * IIR Design: Bilinear Transform (L5)
 *
 * Core formula: s = 2/T · (1 - z^{-1}) / (1 + z^{-1})
 *
 * Maps analog frequencies Ω to digital frequencies ω via:
 *   Ω = (2/T) · tan(ω/2)   (pre-warping)
 *
 * Stability preserved: LHP → inside unit circle.
 * ============================================================================ */

/**
 * @brief Analog Butterworth lowpass prototype
 *
 * Produces normalized LP filter H_a(s) = 1 / (s^N + ... + 1)
 * with cutoff Ω_c = 1 rad/s.
 *
 * Poles: s_k = exp(jπ(2k+N-1)/(2N)) for k = 1..N
 * (Left-half-plane poles)
 */
static void analog_butterworth_lp(size_t N, double complex *poles, double *gain)
{
    if (gain) *gain = 1.0;
    for (size_t k = 0; k < N; k++) {
        double angle = M_PI * (2.0 * (k + 1) + N - 1) / (2.0 * N);
        poles[k] = cos(angle) + sin(angle) * I;
    }
}

/**
 * @brief Analog Chebyshev Type I lowpass prototype
 *
 * Poles lie on ellipse in s-plane.
 * ε = sqrt(10^{ripple_db/10} - 1)
 */
static void analog_chebyshev1_lp(size_t N, double ripple_db, double complex *poles)
{
    double epsilon = sqrt(pow(10.0, ripple_db / 10.0) - 1.0);
    if (epsilon < 1e-12) epsilon = 1e-12;

    double mu = asinh(1.0 / epsilon) / N;
    double sh_mu = sinh(mu);
    double ch_mu = cosh(mu);

    for (size_t k = 0; k < N; k++) {
        double angle = M_PI * (2.0 * (k + 1) - 1) / (2.0 * N);
        poles[k] = (-sh_mu * sin(angle)) + (ch_mu * cos(angle)) * I;
    }
}

double iir_prewarp(double w_digital, double fs)
{
    if (fs <= 0.0) return w_digital;
    double T = 1.0 / fs;
    return (2.0 / T) * tan(w_digital / 2.0);
}

double iir_prewarp_inverse(double w_analog, double fs)
{
    if (fs <= 0.0) return w_analog;
    double T = 1.0 / fs;
    return 2.0 * atan(w_analog * T / 2.0);
}

/**
 * @brief Apply bilinear transform to a single analog pole
 *
 * s_k → z_k = (1 + s_k·T/2) / (1 - s_k·T/2)
 */
static double complex blt_pole(double complex s_k, double T)
{
    double complex num = 1.0 + s_k * T / 2.0;
    double complex den = 1.0 - s_k * T / 2.0;
    return num / den;
}

iir_df_t *iir_design_bilinear(const iir_spec_t *spec)
{
    if (!spec || spec->sample_rate <= 0.0) return NULL;

    double fs = spec->sample_rate;
    double T = 1.0 / fs;

    /* Step 1: Pre-warp critical frequencies */
    double wp_a = iir_prewarp(spec->wp1, fs);
    double ws_a = iir_prewarp(spec->ws1, fs);

    /* Step 2: Order estimation */
    double epsilon_p = sqrt(pow(10.0, spec->passband_ripple_db / 10.0) - 1.0);
    double epsilon_s = sqrt(pow(10.0, spec->stopband_atten_db / 10.0) - 1.0);
    if (epsilon_s < 1e-15) epsilon_s = 1e-15;
    if (epsilon_p < 1e-15) epsilon_p = 1e-15;

    size_t N;
    switch (spec->prototype) {
    case IIR_CHEBYSHEV_I:
        /* N = acosh(sqrt(ε_s²/ε_p²)) / acosh(ωs/ωp) */
        N = (size_t)ceil(acosh(epsilon_s / epsilon_p) / acosh(ws_a / wp_a));
        break;
    case IIR_CHEBYSHEV_II:
    case IIR_ELLIPTIC:
    case IIR_BESSEL:
        /* Fall back to Butterworth for simplicity */
    default:
        /* Butterworth: N = log10((ε_s²/ε_p²)) / (2·log10(ωs/ωp))
         * = log10(ε_s²/(1)) / (2·log10(ωs/ωp)) simplified
         * Actually: (ωs/ωp)^{2N} = ε_s²/ε_p²
         * N = log10(ε_s²/ε_p²) / (2·log10(ωs/ωp)) */
        N = (size_t)ceil(log10((epsilon_s * epsilon_s) / (epsilon_p * epsilon_p + 1e-30)) /
                         (2.0 * log10(ws_a / wp_a)));
        break;
    }
    if (N < 1) N = 1;
    if (N > 50) N = 50; /* Practical limit */

    /* Step 3: Design analog prototype LP */
    double complex *a_poles = (double complex *)malloc(N * sizeof(double complex));
    if (!a_poles) return NULL;

    double a_gain = 1.0;
    if (spec->prototype == IIR_CHEBYSHEV_I) {
        analog_chebyshev1_lp(N, spec->passband_ripple_db, a_poles);
        a_gain = pow(10.0, -spec->passband_ripple_db / 20.0);
        /* For odd N, adjust gain */
        if (N % 2 == 0) a_gain /= sqrt(1.0 + epsilon_p * epsilon_p);
    } else {
        analog_butterworth_lp(N, a_poles, &a_gain);
    }

    /* Step 4: Frequency scale: lowpass prototype to desired cutoff */
    for (size_t k = 0; k < N; k++) {
        a_poles[k] *= wp_a; /* Denormalize from Ω_c=1 to Ω_c=wp_a */
    }

    /* Step 5: If not lowpass, apply frequency transformation */
    double complex *a_zeros = NULL;
    size_t M = N; /* Number of zeros (N for symmetric) */

    if (spec->ftype != FILT_LOWPASS) {
        a_zeros = (double complex *)calloc(N * 2, sizeof(double complex));
        if (!a_zeros) { free(a_poles); return NULL; }

        if (spec->ftype == FILT_HIGHPASS) {
            /* LP → HP: s → ω_c²/s */
            double w0 = sqrt(wp_a * ws_a);
            for (size_t k = 0; k < N; k++) {
                if (cabs(a_poles[k]) > 1e-15) {
                    a_poles[k] = w0 * w0 / a_poles[k];
                }
            }
            /* N zeros at origin (from transformation) */
            for (size_t k = 0; k < N; k++) a_zeros[k] = 0.0;
            M = N;
        } else if (spec->ftype == FILT_BANDPASS) {
            /* LP → BP: s → (s² + ω₀²)/(BW·s), doubles the order */
            double w0 = sqrt(wp_a * ws_a);
            double bw = ws_a - wp_a;
            if (bw <= 0.0) bw = 0.1 * w0;

            size_t old_N = N;
            N = 2 * old_N;
            double complex *old_poles = (double complex *)malloc(old_N * sizeof(double complex));
            memcpy(old_poles, a_poles, old_N * sizeof(double complex));
            free(a_poles);
            a_poles = (double complex *)calloc(N, sizeof(double complex));

            for (size_t k = 0; k < old_N; k++) {
                double complex sp = old_poles[k];
                /* s² - bw·sp·s + w0² = 0 */
                quadratic_roots(1.0, -bw * sp, w0 * w0,
                               &a_poles[2*k], &a_poles[2*k+1]);
            }
            free(old_poles);
            M = N; /* N zeros at origin */
            for (size_t k = 0; k < N; k++) a_zeros[k] = 0.0;
        } else if (spec->ftype == FILT_BANDSTOP) {
            /* LP → BS: s → BW·s/(s² + ω₀²) */
            double w0 = sqrt(wp_a * ws_a);
            double bw = ws_a - wp_a;
            if (bw <= 0.0) bw = 0.1 * w0;

            size_t old_N = N;
            N = 2 * old_N;
            double complex *old_poles = (double complex *)malloc(old_N * sizeof(double complex));
            memcpy(old_poles, a_poles, old_N * sizeof(double complex));
            free(a_poles);
            a_poles = (double complex *)calloc(N, sizeof(double complex));

            for (size_t k = 0; k < old_N; k++) {
                double complex sp = old_poles[k];
                if (cabs(sp) > 1e-15) {
                    /* s → BW/sp: each LP pole maps to pair */
                    /* Solve: s² - (BW/sp)·s + w0² = 0 */
                    double complex bw_sp = bw / sp;
                    quadratic_roots(1.0, -bw_sp, w0 * w0,
                                   &a_poles[2*k], &a_poles[2*k+1]);
                } else {
                    a_poles[2*k] = 0.0;
                    a_poles[2*k+1] = 0.0;
                }
            }
            free(old_poles);

            /* N pairs of zeros at ±jω₀ */
            M = 2 * old_N;
            a_zeros = (double complex *)realloc(a_zeros, M * sizeof(double complex));
            for (size_t k = 0; k < old_N; k++) {
                a_zeros[2*k]     = w0 * I;
                a_zeros[2*k + 1] = -w0 * I;
            }
        }
    }

    /* Step 6: Bilinear transform poles and zeros to z-domain */
    size_t n_zpoles = N;
    double complex *d_poles = (double complex *)calloc(n_zpoles, sizeof(double complex));
    double complex *d_zeros = (double complex *)calloc(M, sizeof(double complex));
    if (!d_poles || !d_zeros) {
        free(d_poles); free(d_zeros); free(a_poles); free(a_zeros);
        return NULL;
    }

    for (size_t k = 0; k < N; k++) {
        d_poles[k] = blt_pole(a_poles[k], T);
    }
    if (a_zeros) {
        for (size_t k = 0; k < M; k++) {
            d_zeros[k] = blt_pole(a_zeros[k], T);
        }
    } else {
        M = 0;
    }

    /* Step 7: Convert pole-zero to polynomial coefficients */
    iir_df_t *f = iir_df_alloc(M, N);
    if (!f) {
        free(d_poles); free(d_zeros); free(a_poles); free(a_zeros);
        return NULL;
    }

    /* Expand denominator: A(z) = Π(1 - p_k·z^{-1}) */
    f->a[0] = 1.0;
    for (size_t k = 0; k < N; k++) {
        /* Multiply current A(z) by (1 - p_k·z^{-1}) */
        for (size_t i = N; i > 0; i--) {
            f->a[i] = f->a[i] - d_poles[k] * f->a[i - 1];
        }
    }
    /* Normalize so a[0] = 1 (should already be) */
    double a0_inv = 1.0 / f->a[0];
    for (size_t i = 0; i <= N; i++) f->a[i] *= a0_inv;

    /* Expand numerator: B(z) = gain · Π(1 - z_k·z^{-1}) */
    f->b[0] = a_gain;
    for (size_t k = 0; k < M; k++) {
        for (size_t i = M; i > 0; i--) {
            f->b[i] = f->b[i] - d_zeros[k] * f->b[i - 1];
        }
    }

    /* Normalize DC gain for lowpass */
    if (spec->ftype == FILT_LOWPASS) {
        double dc_gain_num = 0.0, dc_gain_den = 0.0;
        for (size_t k = 0; k <= f->M; k++) dc_gain_num += f->b[k];
        for (size_t k = 0; k <= f->N; k++) dc_gain_den += f->a[k];
        double dc_gain = dc_gain_num / dc_gain_den;
        if (fabs(dc_gain) > 1e-15) {
            for (size_t k = 0; k <= f->M; k++) f->b[k] /= dc_gain;
        }
    }

    f->is_stable = iir_is_stable(f);

    free(d_poles); free(d_zeros); free(a_poles); free(a_zeros);
    return f;
}

/* ============================================================================
 * IIR Design: Impulse Invariance (L5)
 *
 * h[n] = T · h_a(nT)
 *
 * Preserves impulse response shape but suffers from aliasing.
 * Maps: s_k → z_k = e^{s_k·T}
 * ============================================================================ */

iir_df_t *iir_design_impulse_invariance(const iir_spec_t *spec)
{
    if (!spec || spec->sample_rate <= 0.0 || spec->prototype == IIR_ELLIPTIC) {
        /* Impulse invariance not suitable for Elliptic (not bandlimited) */
        return NULL;
    }

    double fs = spec->sample_rate;
    double T = 1.0 / fs;

    /* Order estimation similar to bilinear */
    double wp_a = spec->wp1; /* No pre-warping for impulse invariance */
    double ws_a = spec->ws1;
    double epsilon_p = sqrt(pow(10.0, spec->passband_ripple_db / 10.0) - 1.0);
    double epsilon_s = sqrt(pow(10.0, spec->stopband_atten_db / 10.0) - 1.0);
    if (epsilon_s < 1e-15) epsilon_s = 1e-15;
    if (epsilon_p < 1e-15) epsilon_p = 1e-15;

    size_t N = (size_t)ceil(log10(1.0 / (epsilon_s * epsilon_s)) /
                             (2.0 * log10(ws_a / wp_a)));
    if (N < 1) N = 1;
    if (N > 30) N = 30;

    /* Analog Butterworth prototype at Ω_c = ω_p (no pre-warp) */
    double complex *a_poles = (double complex *)malloc(N * sizeof(double complex));
    if (!a_poles) return NULL;

    analog_butterworth_lp(N, a_poles, NULL);
    for (size_t k = 0; k < N; k++) a_poles[k] *= wp_a;

    /* Map to z-domain: z_k = e^{s_k·T} */
    size_t n_zpoles = N;
    double complex *d_poles = (double complex *)malloc(n_zpoles * sizeof(double complex));
    for (size_t k = 0; k < N; k++) {
        d_poles[k] = cexp(a_poles[k] * T);
    }

    /* For impulse invariance, zeros are not simply mapped.
     * Partial fraction expansion of H_a(s) = Σ r_k/(s - p_k)
     * Then H(z) = Σ T·r_k/(1 - e^{p_k·T}·z^{-1})
     * For Butterworth with normalized gain, residues are: r_k = 1/Π_{j≠k}(p_k - p_j)
     */

    /* Compute residues */
    double complex *residues = (double complex *)malloc(N * sizeof(double complex));
    for (size_t k = 0; k < N; k++) {
        double complex r = 1.0;
        for (size_t j = 0; j < N; j++) {
            if (j != k) r /= (a_poles[k] - a_poles[j]);
        }
        residues[k] = T * r;
    }

    /* Build IIR filter from partial fractions */
    iir_df_t *f = iir_df_alloc(N - 1, N);
    if (!f) {
        free(a_poles); free(d_poles); free(residues);
        return NULL;
    }

    /* Combine partial fractions into single rational function */
    /* H(z) = Σ r_k/(1 - p_k·z^{-1}) */
    /* Starting from 1, multiply denominators, cross-multiply numerators */

    /* Initialize denominator: A(z) = Π(1 - d_poles[k]·z^{-1}) */
    f->a[0] = 1.0;
    double *temp_den = (double *)calloc(N + 1, sizeof(double));
    temp_den[0] = 1.0;
    for (size_t k = 0; k < N; k++) {
        for (size_t i = N; i > 0; i--) {
            temp_den[i] = temp_den[i] - d_poles[k] * temp_den[i - 1];
        }
    }
    memcpy(f->a, temp_den, (N + 1) * sizeof(double));

    /* Numerator: Σ r_k · Π_{j≠k} (1 - d_poles[j]·z^{-1}) */
    double *temp_num = (double *)calloc(N, sizeof(double));
    for (size_t k = 0; k < N; k++) {
        /* Product of (1 - p_j·z^{-1}) for j ≠ k */
        double *partial = (double *)calloc(N, sizeof(double));
        partial[0] = 1.0;
        size_t deg = 0;
        for (size_t j = 0; j < N; j++) {
            if (j == k) continue;
            for (size_t i = deg + 1; i > 0; i--) {
                partial[i] = partial[i] - d_poles[j] * partial[i - 1];
            }
            deg++;
        }
        /* Add r_k * partial to numerator */
        for (size_t i = 0; i < N; i++) {
            temp_num[i] += creal(residues[k] * partial[i]);
        }
        free(partial);
    }

    f->b[0] = temp_num[0];
    for (size_t i = 1; i < N; i++) f->b[i] = temp_num[i];
    f->M = N - 1;

    /* Normalize */
    double dc_gain_num = 0.0, dc_gain_den = 0.0;
    for (size_t k = 0; k <= f->M; k++) dc_gain_num += f->b[k];
    for (size_t k = 0; k <= f->N; k++) dc_gain_den += f->a[k];
    if (fabs(dc_gain_den) > 1e-15) {
        double scale = dc_gain_den / dc_gain_num;
        for (size_t k = 0; k <= f->M; k++) f->b[k] *= scale;
    }

    f->is_stable = iir_is_stable(f);

    free(a_poles); free(d_poles); free(residues);
    free(temp_den); free(temp_num);
    return f;
}

/* ============================================================================
 * Direct Form → SOS Conversion (L5)
 * ============================================================================ */

iir_sos_filter_t *iir_df_to_sos(const iir_df_t *df)
{
    if (!df || df->N == 0) return NULL;

    double complex *poles = (double complex *)malloc(df->N * sizeof(double complex));
    double complex *zeros = (double complex *)malloc((df->M + 1) * sizeof(double complex));
    if (!poles || !zeros) { free(poles); free(zeros); return NULL; }

    iir_find_poles(df, poles);
    iir_find_zeros(df, zeros);

    /* Count complex conjugate pairs for SOS */
    size_t nsos = (df->N + 1) / 2;
    if (df->M > df->N) nsos = (df->M + 1) / 2;
    if (nsos == 0) nsos = 1;

    iir_sos_filter_t *sf = iir_sos_alloc(nsos);
    if (!sf) { free(poles); free(zeros); return NULL; }

    /*
     * Pairing strategy: pair each pole with nearest zero.
     * Complex conjugates stay together.
     */
    int *pole_used = (int *)calloc(df->N, sizeof(int));
    int *zero_used = (int *)calloc(df->M, sizeof(int));
    if (!pole_used || !zero_used) {
        free(pole_used); free(zero_used);
        free(poles); free(zeros); iir_sos_free(sf); return NULL;
    }

    size_t section = 0;
    for (size_t k = 0; k < df->N && section < nsos; k++) {
        if (pole_used[k]) continue;

        if (cimag(poles[k]) != 0.0) {
            /* Complex conjugate pair → one SOS */
            double complex p1 = poles[k];
            double complex p2 = conj(p1);
            pole_used[k] = 1;

            /* Mark conjugate as used */
            for (size_t j = k + 1; j < df->N; j++) {
                if (cabs(poles[j] - p2) < 1e-10) { pole_used[j] = 1; break; }
            }

            /* Denominator: (1 - p1·z^{-1})(1 - p2·z^{-1}) = 1 + a1·z^{-1} + a2·z^{-2} */
            sf->sos[section].a1 = -(creal(p1) + creal(p2));
            sf->sos[section].a2 = creal(p1 * p2);

            /* Find nearest pair of zeros (or use origin if not enough) */
            /* Simple: pair with two nearest unused zeros */
            double best_dist = 1e30;
            size_t best_z1 = 0, best_z2 = 0;
            for (size_t zi = 0; zi < df->M; zi++) {
                if (zero_used[zi]) continue;
                double d1 = cabs(p1 - zeros[zi]);
                for (size_t zj = zi + 1; zj < df->M; zj++) {
                    if (zero_used[zj]) continue;
                    double d2 = cabs(p2 - zeros[zj]);
                    double dist = d1 + d2;
                    if (dist < best_dist) {
                        best_dist = dist;
                        best_z1 = zi;
                        best_z2 = zj;
                    }
                }
            }

            if (best_dist < 1e30) {
                double complex z1 = zeros[best_z1];
                double complex z2 = zeros[best_z2];
                zero_used[best_z1] = 1;
                zero_used[best_z2] = 1;
                sf->sos[section].b0 = 1.0;
                sf->sos[section].b1 = -(creal(z1) + creal(z2));
                sf->sos[section].b2 = creal(z1 * z2);
            } else {
                sf->sos[section].b0 = 1.0;
                sf->sos[section].b1 = 0.0;
                sf->sos[section].b2 = 0.0;
            }
        } else {
            /* Real pole */
            double complex p1 = poles[k];
            pole_used[k] = 1;

            /* Need another real pole, or pad with origin */
            double complex p2 = 0.0;
            for (size_t j = k + 1; j < df->N; j++) {
                if (!pole_used[j] && cimag(poles[j]) == 0.0) {
                    p2 = poles[j];
                    pole_used[j] = 1;
                    break;
                }
            }

            sf->sos[section].a1 = -(creal(p1) + creal(p2));
            sf->sos[section].a2 = creal(p1 * p2);

            /* Pair with nearest zeros */
            double best_dist = 1e30;
            size_t best_z1 = 0, best_z2 = 0;
            for (size_t zi = 0; zi < df->M; zi++) {
                if (zero_used[zi]) continue;
                double d1 = cabs(p1 - zeros[zi]);
                for (size_t zj = 0; zj < df->M; zj++) {
                    if (zj == zi || zero_used[zj]) continue;
                    double d2 = 0.0;
                    if (cabs(p2) > 1e-12) d2 = cabs(p2 - zeros[zj]);
                    double dist = d1 + d2;
                    if (dist < best_dist) {
                        best_dist = dist;
                        best_z1 = zi;
                        best_z2 = zj;
                    }
                }
            }

            if (best_dist < 1e30) {
                double complex z1 = zeros[best_z1];
                double complex z2 = zeros[best_z2];
                zero_used[best_z1] = 1;
                zero_used[best_z2] = 1;
                sf->sos[section].b0 = 1.0;
                sf->sos[section].b1 = -(creal(z1) + creal(z2));
                sf->sos[section].b2 = creal(z1 * z2);
            } else {
                sf->sos[section].b0 = 1.0;
                sf->sos[section].b1 = 0.0;
                sf->sos[section].b2 = 0.0;
            }
        }

        sf->sos[section].gain = 1.0;
        section++;
    }

    /* Handle leftover zeros */
    for (size_t k = 0; k < df->M && section < nsos; k++) {
        if (zero_used[k]) continue;
        /* Extra zero: incorporate into existing section */
        if (section > 0) {
            iir_sos_t *sec = &sf->sos[section - 1];
            /* Extend numerator with this zero */
            double complex z = zeros[k];
            double b0_old = sec->b0, b1_old = sec->b1, b2_old = sec->b2;
            sec->b0 = b0_old;
            sec->b1 = b1_old - creal(z) * b0_old;
            sec->b2 = b2_old - creal(z) * b1_old;
            zero_used[k] = 1;
        }
    }

    /* Ensure correct number of sections */
    sf->nsos = section;

    /* Compute overall gain */
    sf->overall_gain = df->gain;
    double sum = 0.0;
    for (size_t k = 0; k <= df->M; k++) sum += df->b[k];
    sf->overall_gain = sum;

    free(poles); free(zeros);
    free(pole_used); free(zero_used);
    return sf;
}

/* ============================================================================
 * Specialized IIR Designs (L6)
 * ============================================================================ */

iir_df_t *iir_design_allpass(size_t N, double pole_radius, double pole_angle)
{
    if (N == 0 || pole_radius <= 0.0 || pole_radius >= 1.0) return NULL;

    iir_df_t *f = iir_df_alloc(N, N);
    if (!f) return NULL;

    /* Allpass: poles and zeros are reciprocals
     * H(z) = Π (z^{-1} - p_k*) / (1 - p_k·z^{-1})
     *      = (a_N + a_{N-1}·z^{-1} + ... + z^{-N}) / (1 + a_1·z^{-1} + ... + a_N·z^{-N})
     *
     * For first-order: H(z) = (a + z^{-1})/(1 + a·z^{-1}), a = pole_radius
     * For second-order: H(z) = (r² + 2r·cos(θ)·z^{-1} + z^{-2})/(1 + 2r·cos(θ)·z^{-1} + r²·z^{-2})
     */

    if (N == 1) {
        double a = pole_radius;
        f->b[0] = a;  f->b[1] = 1.0;
        f->a[0] = 1.0; f->a[1] = a;
    } else if (N == 2) {
        double r = pole_radius;
        double theta = pole_angle;
        f->b[0] = r * r; f->b[1] = 2.0 * r * cos(theta); f->b[2] = 1.0;
        f->a[0] = 1.0;   f->a[1] = 2.0 * r * cos(theta); f->a[2] = r * r;
    } else {
        /* Build as cascade of 1st/2nd-order sections */
        /* For simplicity: single 2nd-order allpass repeated */
        /* Actually construct using N poles at given angle/radius */
        iir_df_t *temp = iir_df_alloc(N, N);
        temp->b[0] = 1.0; temp->a[0] = 1.0;

        /* Build from poles: H(z) = Π (z^{-1} - p_k*) / (1 - p_k·z^{-1}) */
        /* Start with numerator = [1], denominator = [1] */
        double *num = (double *)calloc(N + 1, sizeof(double));
        double *den = (double *)calloc(N + 1, sizeof(double));
        num[0] = 1.0; den[0] = 1.0;

        for (size_t k = 0; k < N; k++) {
            double angle = pole_angle + 2.0 * M_PI * k / N;
            double complex p = pole_radius * (cos(angle) + sin(angle) * I);
            double complex p_conj = conj(p);

            /* Multiply num by (z^{-1} - p*) = (-p* + z^{-1}) */
            for (size_t i = N; i > 0; i--) {
                num[i] = num[i] - p_conj * num[i - 1];
            }

            /* Multiply den by (1 - p·z^{-1}) = (1) + (-p)·z^{-1} */
            for (size_t i = N; i > 0; i--) {
                den[i] = den[i] - p * den[i - 1];
            }
        }

        memcpy(f->b, num, (N + 1) * sizeof(double));
        memcpy(f->a, den, (N + 1) * sizeof(double));
        free(num); free(den);
    }

    f->is_stable = 1; /* Allpass poles at given radius, zeros at 1/radius */
    return f;
}

iir_df_t *iir_design_comb(size_t D, double alpha)
{
    if (D == 0 || alpha <= 0.0 || alpha >= 1.0) return NULL;

    iir_df_t *f = iir_df_alloc(D, D);
    if (!f) return NULL;

    /* H(z) = (1 - z^{-D}) / (1 - α·z^{-D})
     * b = [1, 0, ..., 0, -1]  (length D+1)
     * a = [1, 0, ..., 0, -α]  (length D+1)
     */

    f->b[0] = 1.0;
    f->b[D] = -1.0;
    f->a[0] = 1.0;
    f->a[D] = -alpha;

    f->is_stable = 1; /* Poles at |α|^{1/D} * e^{j2πk/D}, all inside unit circle */
    return f;
}

iir_df_t *iir_design_resonator(double center_freq, double bandwidth, double fs)
{
    if (fs <= 0.0 || center_freq <= 0.0 || center_freq >= fs / 2.0 || bandwidth <= 0.0)
        return NULL;

    iir_df_t *f = iir_df_alloc(2, 2);
    if (!f) return NULL;

    double w0 = 2.0 * M_PI * center_freq / fs;  /* Digital center frequency */
    double r = exp(-M_PI * bandwidth / fs);       /* Pole radius from bandwidth */
    if (r >= 1.0) r = 0.99;
    if (r <= 0.0) r = 0.5;

    double bw = 1.0 - r;  /* Approximate 3-dB bandwidth parameter */

    /* H(z) = (1 - r) · (1 - z^{-2}) / (1 - 2r·cos(ω₀)·z^{-1} + r²·z^{-2})
     *
     * This is a bandpass resonator (2nd-order IIR).
     * Gain = (1-r) to normalize peak magnitude to 1.
     * Numerator (1 - z^{-2}) creates zeros at z = ±1 (DC and Nyquist).
     */

    double gain = bw * 0.5; /* Scale factor: gain proportional to bandwidth */
    f->b[0] = gain;
    f->b[1] = 0.0;
    f->b[2] = -gain;
    f->a[0] = 1.0;
    f->a[1] = -2.0 * r * cos(w0);
    f->a[2] = r * r;

    f->is_stable = 1;
    return f;
}
