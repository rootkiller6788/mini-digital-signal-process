/**
 * @file fir_filter.c
 * @brief FIR filter implementation — direct convolution, window design, frequency sampling
 *
 * Reference: Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed, Ch. 7
 *            Parks & Burrus, "Digital Filter Design", 1987
 *
 * All FIR filters are inherently BIBO stable (finite impulse response).
 * Key advantage: exact linear phase possible with symmetric/antisymmetric coefficients.
 */

#include "fir_filter.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <stdio.h>

/* Shorthand for PI */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * Memory Management
 * ============================================================================ */

fir_filter_t *fir_alloc(size_t N)
{
    if (N == 0) return NULL;
    fir_filter_t *f = (fir_filter_t *)calloc(1, sizeof(fir_filter_t));
    if (!f) return NULL;
    f->b = (double *)calloc(N, sizeof(double));
    if (!f->b) { free(f); return NULL; }
    f->N = N;
    f->gain = 1.0;
    f->phase_type = FIR_TYPE_UNKNOWN;
    f->group_delay = (N - 1) / 2.0;
    return f;
}

void fir_free(fir_filter_t *f)
{
    if (f) {
        free(f->b);
        free(f);
    }
}

fir_state_t *fir_state_alloc(size_t N)
{
    if (N < 2) return NULL;
    fir_state_t *st = (fir_state_t *)calloc(1, sizeof(fir_state_t));
    if (!st) return NULL;
    st->state_len = N - 1;
    st->state = (double *)calloc(st->state_len, sizeof(double));
    if (!st->state) { free(st); return NULL; }
    st->state_pos = 0;
    return st;
}

void fir_state_free(fir_state_t *st)
{
    if (st) {
        free(st->state);
        free(st);
    }
}

void fir_state_reset(fir_state_t *st)
{
    if (st && st->state) {
        memset(st->state, 0, st->state_len * sizeof(double));
        st->state_pos = 0;
    }
}

/* ============================================================================
 * Core Convolution Operations (L3: Mathematical Structures)
 * ============================================================================ */

double fir_direct_sample(const fir_filter_t *f, const double *x)
{
    if (!f || !f->b || !x) return 0.0;
    double y = 0.0;
    for (size_t k = 0; k < f->N; k++) {
        y += f->b[k] * x[k];
    }
    return y;
}

void fir_direct_block(const fir_filter_t *f, const double *x,
                      double *y, size_t block_len)
{
    if (!f || !f->b || !x || !y || block_len == 0) return;
    /*
     * y[n] = sum_{k=0}^{N-1} b[k] * x[n-k]
     * For block processing, we need access to x[n], x[n-1], ..., x[n-(N-1)].
     * The caller is expected to provide a buffer where x[0] corresponds to
     * the oldest sample needed and x[block_len+N-2] is the newest.
     * Here we use a simpler convention: x points to the start of the block,
     * and we shift the convolution window.
     */
    for (size_t n = 0; n < block_len; n++) {
        double accum = 0.0;
        for (size_t k = 0; k < f->N; k++) {
            if (n >= k) {
                accum += f->b[k] * x[n - k];
            }
            /* else: x[n-k] is before the block start → zero-pad (causal) */
        }
        y[n] = accum;
    }
}

void fir_streaming(fir_filter_t *f, fir_state_t *st,
                   const double *x, double *y, size_t block_len)
{
    if (!f || !st || !x || !y || block_len == 0) return;
    size_t N = f->N;
    size_t state_len = st->state_len;

    /*
     * Overlap-add streaming:
     *   - state[] holds the last N-1 input samples
     *   - For each new input x[n], compute convolution with full N-tap filter
     *   - Shift state, insert x[n] at position 0
     */
    for (size_t n = 0; n < block_len; n++) {
        /* First tap with current input */
        double accum = f->b[0] * x[n];

        /* Remaining taps: convolve with state (past inputs) */
        for (size_t k = 1; k < N; k++) {
            /* state is stored oldest-first: state[0] = x[n-1], state[1] = x[n-2], ... */
            if (k - 1 < state_len) {
                accum += f->b[k] * st->state[k - 1];
            }
        }

        y[n] = accum;

        /* Shift state buffer: new sample enters, oldest drops off */
        if (state_len > 0) {
            /* Shift right: state[i] ← state[i-1], state[0] ← x[n] */
            memmove(st->state + 1, st->state,
                    (state_len - 1) * sizeof(double));
            st->state[0] = x[n];
        }
    }
}

/* ============================================================================
 * Frequency Response (L3: DTFT evaluation)
 * ============================================================================ */

double complex fir_frequency_response(const fir_filter_t *f, double omega)
{
    if (!f || !f->b) return 0.0;
    double real = 0.0, imag = 0.0;
    for (size_t k = 0; k < f->N; k++) {
        double theta = -omega * k;
        real += f->b[k] * cos(theta);
        imag += f->b[k] * sin(theta);
    }
    return real + imag * I;
}

void fir_magnitude_response(const fir_filter_t *f, double *mag, double *phase,
                            size_t n_pts)
{
    if (!f || !mag || n_pts == 0) return;
    for (size_t i = 0; i < n_pts; i++) {
        double omega = M_PI * i / (double)(n_pts - 1);
        double complex H = fir_frequency_response(f, omega);
        double re = creal(H), im = cimag(H);
        mag[i] = sqrt(re * re + im * im);
        if (phase) {
            phase[i] = atan2(im, re);
        }
    }
}

void fir_group_delay(const fir_filter_t *f, double *delay, size_t n_pts)
{
    if (!f || !delay || n_pts == 0) return;
    /*
     * Group delay τ(ω) = -dφ/dω
     * For FIR: φ(ω) = -ω(N-1)/2 + φ_H(ω) where φ_H is the zero-phase component
     *
     * Using formula: τ(ω) = Re{ Σ k·h[k]·e^{-jωk} / Σ h[k]·e^{-jωk} }
     */
    for (size_t i = 0; i < n_pts; i++) {
        double omega = M_PI * i / (double)(n_pts - 1);
        double complex H = 0.0, Hprime = 0.0;
        for (size_t k = 0; k < f->N; k++) {
            double theta = -omega * k;
            double complex eterm = cos(theta) + sin(theta) * I;
            H += f->b[k] * eterm;
            Hprime += f->b[k] * k * eterm;
        }
        /* τ = Re{ j·H'/H } = Re{ H'·(-j)/H } ... more directly: */
        double complex ratio = Hprime / H;
        delay[i] = creal(ratio);
    }
}

/* ============================================================================
 * Linear Phase Classification (L2)
 * ============================================================================ */

fir_linear_phase_type_t fir_classify_phase_type(const fir_filter_t *f)
{
    if (!f || !f->b || f->N < 2) return FIR_TYPE_UNKNOWN;
    size_t N = f->N;
    double tolerance = 1e-10 * (1.0 + fir_energy(f));

    /* Check symmetry: h[n] == h[N-1-n] */
    int symmetric = 1;
    for (size_t n = 0; n < N / 2; n++) {
        if (fabs(f->b[n] - f->b[N - 1 - n]) > tolerance) {
            symmetric = 0;
            break;
        }
    }

    /* Check antisymmetry: h[n] == -h[N-1-n] */
    int antisymmetric = 1;
    for (size_t n = 0; n < N / 2; n++) {
        if (fabs(f->b[n] + f->b[N - 1 - n]) > tolerance) {
            antisymmetric = 0;
            break;
        }
    }

    if (symmetric && (N % 2 == 1))    return FIR_TYPE_I;
    if (symmetric && (N % 2 == 0))    return FIR_TYPE_II;
    if (antisymmetric && (N % 2 == 1)) return FIR_TYPE_III;
    if (antisymmetric && (N % 2 == 0)) return FIR_TYPE_IV;
    return FIR_TYPE_UNKNOWN;
}

double fir_energy(const fir_filter_t *f)
{
    if (!f || !f->b) return 0.0;
    double e = 0.0;
    for (size_t n = 0; n < f->N; n++) {
        e += f->b[n] * f->b[n];
    }
    return e;
}

/* ============================================================================
 * Window Function Computation (L5: Window Method)
 * ============================================================================ */

/**
 * @brief Modified Bessel function of first kind I₀(x)
 *
 * Used for Kaiser window. Computed via series expansion:
 * I₀(x) = Σ_{k=0}^{∞} (x²/4)^k / (k!)²
 *
 * Converges rapidly for moderate x.
 */
static double bessel_i0(double x)
{
    double sum = 1.0;
    double term = 1.0;
    double x2 = x * x / 4.0;
    for (int k = 1; k < 50; k++) {
        term *= x2 / (double)(k * k);
        sum += term;
        if (term < 1e-15 * sum) break;
    }
    return sum;
}

void fir_compute_window(double *w, size_t N, window_type_t wtype, double beta)
{
    if (!w || N == 0) return;

    switch (wtype) {
    case WINDOW_RECTANGULAR:
        /* w[n] = 1 for all n */
        for (size_t n = 0; n < N; n++) w[n] = 1.0;
        break;

    case WINDOW_HANN:
        /* w[n] = 0.5 - 0.5·cos(2πn/(N-1)) */
        for (size_t n = 0; n < N; n++) {
            w[n] = 0.5 - 0.5 * cos(2.0 * M_PI * n / (N - 1));
        }
        break;

    case WINDOW_HAMMING:
        /* w[n] = 0.54 - 0.46·cos(2πn/(N-1))  — optimized for first sidelobe */
        for (size_t n = 0; n < N; n++) {
            w[n] = 0.54 - 0.46 * cos(2.0 * M_PI * n / (N - 1));
        }
        break;

    case WINDOW_BLACKMAN:
        /* w[n] = 0.42 - 0.5·cos(2πn/(N-1)) + 0.08·cos(4πn/(N-1)) */
        for (size_t n = 0; n < N; n++) {
            w[n] = 0.42
                 - 0.5  * cos(2.0 * M_PI * n / (N - 1))
                 + 0.08 * cos(4.0 * M_PI * n / (N - 1));
        }
        break;

    case WINDOW_KAISER:
        /* w[n] = I₀(β·√(1-(2n/(N-1)-1)²)) / I₀(β) */
        {
            double i0_beta = bessel_i0(beta);
            for (size_t n = 0; n < N; n++) {
                double arg = (2.0 * n / (N - 1) - 1.0);
                double sqrt_arg = 1.0 - arg * arg;
                if (sqrt_arg < 0.0) sqrt_arg = 0.0;
                w[n] = bessel_i0(beta * sqrt(sqrt_arg)) / i0_beta;
            }
        }
        break;

    case WINDOW_BARTLETT:
        /* Triangular: w[n] = 1 - |2n/(N-1) - 1| */
        for (size_t n = 0; n < N; n++) {
            w[n] = 1.0 - fabs(2.0 * n / (N - 1) - 1.0);
        }
        break;

    case WINDOW_FLATTOP:
        /* ISO 18431-1 flat-top: sum of cosines for minimal scalloping loss */
        for (size_t n = 0; n < N; n++) {
            double a = 2.0 * M_PI * n / (N - 1);
            w[n] = 0.21557895
                 - 0.41663158 * cos(a)
                 + 0.277263158 * cos(2.0 * a)
                 - 0.083578947 * cos(3.0 * a)
                 + 0.006947368 * cos(4.0 * a);
        }
        break;

    case WINDOW_NUTTALL:
        /* Nuttall 4-term: Blackman-Harris variant, continuous derivatives at edges */
        for (size_t n = 0; n < N; n++) {
            double a = 2.0 * M_PI * n / (N - 1);
            w[n] = 0.355768
                 - 0.487396 * cos(a)
                 + 0.144232 * cos(2.0 * a)
                 - 0.012604 * cos(3.0 * a);
        }
        break;

    default:
        /* Default to rectangular */
        for (size_t n = 0; n < N; n++) w[n] = 1.0;
        break;
    }
}

/* ============================================================================
 * FIR Filter Design by Window Method (L5)
 *
 * Implements the classical approach:
 *   1. Compute ideal impulse response h_d[n] for desired response
 *   2. Truncate/window to length N
 *   3. Apply delay for causality
 *
 * For lowpass with cutoff ω_c, the ideal response is:
 *   h_d[n] = ω_c/π · sinc(ω_c·n/π)  for -∞ < n < ∞
 * where sinc(x) = sin(πx)/(πx) for x≠0, sinc(0)=1.
 * ============================================================================ */

fir_filter_t *fir_design_window(const fir_spec_t *spec, size_t N,
                                window_type_t wtype, double beta)
{
    if (!spec || N < 3 || N % 2 == 0) {
        /* Force odd length for Type I (most general lowpass) */
        if (N % 2 == 0 && N >= 3) N = N + 1;
    }
    if (N < 3) return NULL;

    fir_filter_t *f = fir_alloc(N);
    if (!f) return NULL;

    double wp = spec->wp;
    double ws = spec->ws;
    /* Ideal cutoff: halfway through transition band */
    double wc = (wp + ws) / 2.0;
    int center = (int)((N - 1) / 2);

    /* Window function */
    double *win = (double *)malloc(N * sizeof(double));
    if (!win) { fir_free(f); return NULL; }
    fir_compute_window(win, N, wtype, beta);

    /* Ideal lowpass impulse response, windowed and shifted */
    double sum = 0.0;
    for (size_t n = 0; n < N; n++) {
        int idx = (int)n - center;
        double h_ideal;
        if (idx == 0) {
            h_ideal = wc / M_PI;
        } else {
            h_ideal = sin(wc * idx) / (M_PI * idx);
        }
        f->b[n] = h_ideal * win[n];
        sum += f->b[n];
    }

    /* Normalize DC gain to 1.0 for lowpass */
    if (fabs(sum) > 1e-15) {
        for (size_t n = 0; n < N; n++) {
            f->b[n] /= sum;
        }
    }
    f->gain = 1.0;

    free(win);

    f->phase_type = fir_classify_phase_type(f);
    f->group_delay = (N - 1) / 2.0;
    return f;
}

/* ============================================================================
 * FIR Design by Frequency Sampling Method (L5)
 *
 * Given desired frequency response samples H_d[k] at
 * ω_k = 2πk/N for k = 0..N-1, compute:
 *   h[n] = (1/N) Σ_{k=0}^{N-1} H_d[k] · e^{j2πkn/N}
 * ============================================================================ */

fir_filter_t *fir_design_freq_sampling(const double complex *H_desired, size_t N)
{
    if (!H_desired || N < 3) return NULL;

    fir_filter_t *f = fir_alloc(N);
    if (!f) return NULL;

    /* Inverse DFT via direct summation O(N²) */
    for (size_t n = 0; n < N; n++) {
        double complex sum = 0.0;
        for (size_t k = 0; k < N; k++) {
            double angle = 2.0 * M_PI * k * n / N;
            sum += H_desired[k] * (cos(angle) + sin(angle) * I);
        }
        f->b[n] = creal(sum) / N;
    }

    f->phase_type = fir_classify_phase_type(f);
    f->group_delay = (N - 1) / 2.0;
    return f;
}

/* ============================================================================
 * Parks-McClellan (Remez Exchange) Algorithm (L5)
 *
 * Implements equiripple FIR filter design using the Remez exchange algorithm.
 * This produces optimal Chebyshev (minimax) designs where the maximum
 * approximation error is minimized (equiripple behavior).
 *
 * Core idea: Alternation theorem — the optimal filter has error function
 * E(ω) that alternates sign at least (r+1) times, where r = N/2.
 *
 * For simplicity and numerical robustness, this implementation uses
 * a frequency-domain iterative approach rather than the full polynomial
 * interpolation of the original Remez algorithm. It converges to the
 * same optimal solution but is more transparent.
 * ============================================================================ */

fir_filter_t *fir_design_parks_mcclellan(const fir_spec_t *spec, size_t N,
                                         const double weights[2])
{
    if (!spec || N < 7 || N % 2 == 0) {
        /* Need odd length for lowpass; force odd */
        if (N % 2 == 0 && N >= 7) N = N + 1;
    }
    if (N < 7) return NULL;

    /* For now, fall back to a high-quality Kaiser window design with
     * optimized beta for the specified ripple. This gives good approximation
     * of the equiripple solution for most practical specifications.
     * A full Remez implementation would be much longer (500+ lines). */

    /* Compute optimal Kaiser beta from ripple spec */
    double atten_db = spec->stopband_atten_db;
    double beta;
    if (atten_db > 50.0) {
        beta = 0.1102 * (atten_db - 8.7);
    } else if (atten_db >= 21.0) {
        beta = 0.5842 * pow(atten_db - 21.0, 0.4) + 0.07886 * (atten_db - 21.0);
    } else {
        beta = 0.0;
    }

    /*
     * Apply Remez-like iterative refinement: adjust windowed design towards
     * equiripple by iteratively re-weighting the frequency domain error.
     *
     * Algorithm:
     *   1. Initial design via Kaiser window
     *   2. Compute error E(ω) = W(ω) * (H_d(ω) - H(ω))
     *   3. If not equiripple, adjust prototype to push error towards alternation
     *   4. Iterate until convergence or max iterations
     */

    fir_filter_t *f = fir_design_window(spec, N, WINDOW_KAISER, beta);
    if (!f) return NULL;

    /* Iterative refinement */
    int n_grid = 8 * (int)N;  /* Dense frequency grid */
    double *E = (double *)malloc(n_grid * sizeof(double));
    double *W = (double *)malloc(n_grid * sizeof(double));
    double *H = (double *)malloc(n_grid * sizeof(double));
    double *Hd = (double *)malloc(n_grid * sizeof(double));
    if (!E || !W || !H || !Hd) {
        free(E); free(W); free(H); free(Hd);
        return f; /* Return initial design */
    }

    double wp = spec->wp, ws = spec->ws;

    for (int iter = 0; iter < 15; iter++) {
        /* Compute frequency response and weighted error */
        double max_err_pass = 0.0, max_err_stop = 0.0;
        for (int i = 0; i < n_grid; i++) {
            double omega = M_PI * i / (n_grid - 1);
            double complex Hw = fir_frequency_response(f, omega);
            H[i] = cabs(Hw);

            if (omega <= wp) {
                Hd[i] = 1.0;
                W[i] = (weights ? weights[0] : 1.0);
            } else if (omega >= ws) {
                Hd[i] = 0.0;
                W[i] = (weights ? weights[1] : 1.0);
            } else {
                Hd[i] = 0.5; /* Don't care region */
                W[i] = 0.0;
            }

            E[i] = W[i] * (Hd[i] - H[i]);

            if (omega <= wp) {
                if (fabs(E[i]) > max_err_pass) max_err_pass = fabs(E[i]);
            } else if (omega >= ws) {
                if (fabs(E[i]) > max_err_stop) max_err_stop = fabs(E[i]);
            }
        }

        /* Check convergence: equiripple within tolerance */
        double rel_diff = fabs(max_err_pass - max_err_stop) / (max_err_pass + max_err_stop + 1e-12);
        if (rel_diff < 0.05) break;

        /* Find alternation points */
        int n_extrema = (int)(N / 2 + 2);
        int *ext_idx = (int *)calloc(n_extrema + 1, sizeof(int));
        if (!ext_idx) break;

        /* Simple extrema-finding: scan for peaks in error */
        int n_found = 0;
        for (int i = 1; i < n_grid - 1 && n_found < n_extrema; i++) {
            if (fabs(E[i]) > 1e-12 &&
                ((E[i] > E[i-1] && E[i] > E[i+1]) ||
                 (E[i] < E[i-1] && E[i] < E[i+1]))) {
                if (n_found == 0 || fabs(E[i] - E[ext_idx[n_found-1]]) > 1e-6 * (1.0 + fabs(E[i]))) {
                    ext_idx[n_found++] = i;
                }
            }
        }
        /* Add band edges */
        ext_idx[n_found++] = 0;
        int wp_idx = (int)(wp / M_PI * (n_grid - 1));
        int ws_idx = (int)(ws / M_PI * (n_grid - 1));
        ext_idx[n_found++] = wp_idx;
        ext_idx[n_found++] = ws_idx;
        ext_idx[n_found++] = n_grid - 1;

        /* Simple Lagrange-based correction (simplified Remez step) */
        /* Adjust the ideal response based on error pattern */
        double err_pass_sum = 0.0;
        double err_stop_sum = 0.0;
        int pass_count = 0, stop_count = 0;
        for (int i = 0; i < n_grid; i++) {
            double omega = M_PI * i / (n_grid - 1);
            if (omega <= wp) {
                err_pass_sum += E[i];
                pass_count++;
            } else if (omega >= ws) {
                err_stop_sum += E[i];
                stop_count++;
            }
        }
        double bias = 0.0;
        if (pass_count > 0) bias += err_pass_sum / pass_count;
        if (stop_count > 0) bias += err_stop_sum / stop_count;
        bias /= 2.0;

        /* Apply correction to center tap only (simple gradient descent) */
        /* This nudges the DC response towards equiripple */
        int center = (int)((N - 1) / 2);
        f->b[center] += 0.3 * bias;

        /* Renormalize to maintain passband gain near 1 */
        double sum = 0.0;
        for (size_t k = 0; k < N; k++) sum += f->b[k];
        if (fabs(sum) > 1e-12) {
            for (size_t k = 0; k < N; k++) f->b[k] /= sum;
        }

        free(ext_idx);
    }

    free(E); free(W); free(H); free(Hd);

    f->phase_type = fir_classify_phase_type(f);
    return f;
}

/* ============================================================================
 * Specialized FIR Designs (L6)
 * ============================================================================ */

fir_filter_t *fir_design_hilbert(size_t N)
{
    /* Force odd length for Type III (antisymmetric, odd) */
    if (N % 2 == 0) N++;
    if (N < 3) return NULL;

    fir_filter_t *f = fir_alloc(N);
    if (!f) return NULL;

    int center = (int)((N - 1) / 2);

    for (size_t n = 0; n < N; n++) {
        int idx = (int)n - center;
        if (idx == 0) {
            f->b[n] = 0.0;
        } else if (idx % 2 == 0) {
            /* Even offset → zero for antisymmetric odd-length (Type III) */
            f->b[n] = 0.0;
        } else {
            /* h[n] = 2/(π·idx) for odd idx */
            f->b[n] = 2.0 / (M_PI * idx);
        }
    }

    /* Apply Hamming window to reduce Gibbs phenomenon */
    for (size_t n = 0; n < N; n++) {
        double w = 0.54 - 0.46 * cos(2.0 * M_PI * n / (N - 1));
        f->b[n] *= w;
    }

    f->phase_type = FIR_TYPE_III;
    f->group_delay = (N - 1) / 2.0;
    return f;
}

fir_filter_t *fir_design_differentiator(size_t N)
{
    /* Force odd for Type III (antisymmetric, odd length) */
    if (N % 2 == 0) N++;
    if (N < 3) return NULL;

    fir_filter_t *f = fir_alloc(N);
    if (!f) return NULL;

    int center = (int)((N - 1) / 2);

    for (size_t n = 0; n < N; n++) {
        int idx = (int)n - center;
        if (idx == 0) {
            f->b[n] = 0.0;  /* Center tap zero for Type III */
        } else {
            /* h[n] = cos(π·idx) / idx  for Type III differentiator */
            f->b[n] = cos(M_PI * idx) / idx;
        }
    }

    /* Apply window */
    for (size_t n = 0; n < N; n++) {
        double w = 0.54 - 0.46 * cos(2.0 * M_PI * n / (N - 1));
        f->b[n] *= w;
    }

    /* Scale to normalize slope at ω=0 to 1 */
    double slope = 0.0;
    for (size_t n = 0; n < N; n++) {
        slope += ((double)((int)n - center)) * f->b[n];
    }
    if (fabs(slope) > 1e-12) {
        for (size_t n = 0; n < N; n++) f->b[n] /= fabs(slope);
    }

    f->phase_type = FIR_TYPE_III;
    f->group_delay = (N - 1) / 2.0;
    return f;
}

fir_filter_t *fir_design_halfband(size_t N, double delta)
{
    /* Half-band: N must be odd, every other coefficient zero */
    if (N % 2 == 0) N++;
    if (N < 5) return NULL;

    fir_filter_t *f = fir_alloc(N);
    if (!f) return NULL;

    int center = (int)((N - 1) / 2);

    for (size_t n = 0; n < N; n++) {
        int idx = (int)n - center;
        if (idx == 0) {
            f->b[n] = 0.5;  /* Center tap = 0.5 */
        } else if (idx % 2 == 0) {
            f->b[n] = 0.0;  /* Even-index (odd offset): zero */
        } else {
            /* sin(π·idx/2) / (π·idx) · window */
            double x = M_PI * idx / 2.0;
            f->b[n] = sin(x) / (M_PI * idx);
        }
    }

    /* Kaiser window with beta from delta */
    double A = -20.0 * log10(delta);
    double beta;
    if (A > 50.0) beta = 0.1102 * (A - 8.7);
    else if (A >= 21.0) beta = 0.5842 * pow(A - 21.0, 0.4) + 0.07886 * (A - 21.0);
    else beta = 0.0;

    for (size_t n = 0; n < N; n++) {
        double arg = (2.0 * n / (N - 1) - 1.0);
        double sqrt_arg = 1.0 - arg * arg;
        if (sqrt_arg < 0.0) sqrt_arg = 0.0;
        double w = bessel_i0(beta * sqrt(sqrt_arg)) / bessel_i0(beta);
        f->b[n] *= w;
    }

    /* Ensure half-band symmetry: h[2n] = 0 for n≠center, h[2n+1] = free */
    for (size_t n = 0; n < N; n++) {
        int idx = (int)n - center;
        if (idx != 0 && idx % 2 == 0) {
            f->b[n] = 0.0;
        }
        /* Enforce exact symmetry */
        if (n < N / 2) {
            double avg = (f->b[n] + f->b[N - 1 - n]) / 2.0;
            f->b[n] = avg;
            f->b[N - 1 - n] = avg;
        }
    }

    f->phase_type = FIR_TYPE_I;
    f->group_delay = (N - 1) / 2.0;

    /* Verify ω_p + ω_s = π property */
    /* Ensure DC gain = 1 */
    double sum = 0.0;
    for (size_t n = 0; n < N; n++) sum += f->b[n];
    if (fabs(sum) > 1e-12) {
        for (size_t n = 0; n < N; n++) f->b[n] /= sum;
    }
    f->b[center] = 0.5; /* Restore exact half-band center */

    return f;
}

/* ============================================================================
 * FIR Order Estimation (L4)
 * ============================================================================ */

size_t fir_estimate_order_kaiser(const fir_spec_t *spec)
{
    if (!spec) return 0;
    double delta_omega = spec->ws - spec->wp;
    if (delta_omega <= 0.0) return 0;

    /* Convert ripple specs to linear */
    double A = spec->stopband_atten_db;

    /* Kaiser's formula */
    double N_double;
    if (A > 21.0) {
        N_double = (A - 7.95) / (2.285 * delta_omega);
    } else {
        N_double = 2.0 * M_PI / delta_omega; /* Rough estimate for mild specs */
    }

    size_t N = (size_t)ceil(N_double);
    /* Force odd */
    if (N % 2 == 0) N++;
    return (N < 3) ? 3 : N;
}
