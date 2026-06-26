/**
 * @file filter_analysis.c
 * @brief Filter frequency-domain analysis, stability, quantization effects
 *
 * Provides post-design analysis tools:
 * - Magnitude/phase/group delay computation
 * - Pole-zero analysis
 * - Stability testing (Jury, eigenvalue-based)
 * - Coefficient quantization and roundoff noise analysis
 *
 * Reference: Oppenheim & Schafer, Ch.5, 13;
 *            Jury, "Theory and Application of the z-Transform Method", 1964;
 *            Jackson, "On the Interaction of Roundoff Noise...", BSTJ, 1970
 */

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
 * Polynomial Evaluation in Frequency Domain (L3)
 * ============================================================================ */

double poly_magnitude_db(const double *coeffs, size_t order,
                         double omega, int is_den)
{
    if (!coeffs || order == 0) return 0.0;

    double real = 0.0, imag = 0.0;
    size_t start = is_den ? 1 : 0;

    /* Denominator: 1 + a1*e^{-jw} + a2*e^{-j2w} + ... */
    if (is_den) {
        real = 1.0;
        imag = 0.0;
    }

    for (size_t k = start; k <= order; k++) {
        double theta = -omega * (double)k;
        real += coeffs[k] * cos(theta);
        imag += coeffs[k] * sin(theta);
    }

    double mag = sqrt(real * real + imag * imag);
    if (mag < 1e-15) return -300.0; /* -∞ dB */
    return 20.0 * log10(mag);
}

double poly_phase(const double *coeffs, size_t order,
                  double omega, int is_den)
{
    if (!coeffs) return 0.0;

    double real = is_den ? 1.0 : coeffs[0];
    double imag = 0.0;
    size_t start = is_den ? 1 : 1;

    for (size_t k = start; k <= order; k++) {
        double theta = -omega * (double)k;
        real += (k <= order) ? coeffs[k] * cos(theta) : 0.0;
        imag += (k <= order) ? coeffs[k] * sin(theta) : 0.0;
    }

    return atan2(imag, real);
}

double group_delay_at(const double *b, size_t M,
                      const double *a, size_t N, double omega)
{
    if (!b || !a) return 0.0;

    double complex B = 0.0, Bprime = 0.0;
    double complex A = 1.0, Aprime = 0.0;

    for (size_t k = 0; k <= M; k++) {
        double theta = -omega * k;
        double complex eterm = cos(theta) + sin(theta) * I;
        B += b[k] * eterm;
        Bprime += b[k] * k * eterm;
    }

    for (size_t k = 1; k <= N; k++) {
        double theta = -omega * k;
        double complex eterm = cos(theta) + sin(theta) * I;
        A += a[k] * eterm;
        Aprime += a[k] * k * eterm;
    }

    /*
     * τ(ω) = Re{B'/B - A'/A}
     * where B'(z) = d/dz B(z) * (-jz)  ... corrections required.
     *
     * Actually: H(e^{jω}) = B/A
     * d/dω H = (B'·A - B·A')/A²
     * group delay = -Im{d/dω H / H} = -Im{(B'·A - B·A')/(B·A)}
     *
     * The formula above is for τ where B' means derivative in z then
     * substituted. For our polynomial evaluation the formula simplifies to
     * what we computed.
     */
    double complex ratio = Bprime / B - Aprime / A;
    return creal(ratio);
}

/* ============================================================================
 * Polynomial Root Finding via Companion Matrix (L3)
 *
 * Uses QR algorithm on Hessenberg form of the companion matrix.
 * Implementation via simplified iterative eigenvalue approach.
 * ============================================================================ */

/**
 * @brief 2x2 eigenvalue computation (analytical)
 */
static void eigen2x2(double a00, double a01, double a10, double a11,
                     double complex *e1, double complex *e2)
{
    double trace = a00 + a11;
    double det = a00 * a11 - a01 * a10;
    double disc = trace * trace - 4.0 * det;

    if (disc >= 0.0) {
        double sqrt_d = sqrt(disc);
        *e1 = (trace + sqrt_d) / 2.0;
        *e2 = (trace - sqrt_d) / 2.0;
    } else {
        *e1 = trace / 2.0 + sqrt(-disc) / 2.0 * I;
        *e2 = trace / 2.0 - sqrt(-disc) / 2.0 * I;
    }
}

/**
 * @brief Simplified QR iteration for small matrices
 *
 * Uses Wilkinson shift for faster convergence.
 * For degree ≤ 50 (higher-order filters are rare).
 */
static void qr_eigenvalues(double *H, size_t n, double complex *eigenvals)
{
    if (n == 0) return;
    if (n == 1) {
        eigenvals[0] = H[0];
        return;
    }
    if (n == 2) {
        eigen2x2(H[0], H[1], H[n], H[n+1], &eigenvals[0], &eigenvals[1]);
        return;
    }

    /* For larger n, use simplified QR with shift */
    /* Copy to working matrix */
    double *A = (double *)malloc(n * n * sizeof(double));
    if (!A) return;
    memcpy(A, H, n * n * sizeof(double));

    int max_iter = 100 * (int)n;
    for (int iter = 0; iter < max_iter; iter++) {
        /* Check if last row/column is sufficiently decoupled */
        if (n <= 2) break;

        double sub = 0.0;
        for (size_t i = 0; i < n - 1; i++) {
            sub += fabs(A[(n-1) * n + i]);
        }
        if (sub < 1e-14 * (1.0 + fabs(A[(n-1)*n + n-1]))) {
            /* Deflate: extract eigenvalue, reduce size */
            eigenvals[n - 1] = A[(n-1)*n + n-1];
            n--;
            max_iter = 100 * (int)n;
            continue;
        }

        /* Wilkinson shift: use eigenvalue of lower-right 2x2 closest to a_{n,n} */
        double a_nn = A[(n-1)*n + n-1];
        double a_nm1 = A[(n-2)*n + n-2];
        double a_n_nm1 = A[(n-1)*n + n-2];
        double a_nm1_n = A[(n-2)*n + n-1];

        double trace_2x2 = a_nm1 + a_nn;
        double det_2x2 = a_nm1 * a_nn - a_nm1_n * a_n_nm1;
        double disc_2x2 = trace_2x2 * trace_2x2 - 4.0 * det_2x2;

        double shift;
        double e1, e2;
        if (disc_2x2 >= 0.0) {
            e1 = (trace_2x2 + sqrt(disc_2x2)) / 2.0;
            e2 = (trace_2x2 - sqrt(disc_2x2)) / 2.0;
        } else {
            e1 = trace_2x2 / 2.0;
            e2 = e1; /* Complex conjugate; use real part */
        }
        shift = (fabs(e1 - a_nn) < fabs(e2 - a_nn)) ? e1 : e2;

        /* Shifted QR step: A - shift·I */
        for (size_t i = 0; i < n; i++) A[i * n + i] -= shift;

        /* Givens rotations for QR decomposition (simplified: single sweep) */
        for (size_t i = 0; i < n - 1; i++) {
            double a_ii = A[i * n + i];
            double a_ip1i = A[(i+1) * n + i];

            double r = sqrt(a_ii * a_ii + a_ip1i * a_ip1i);
            if (r < 1e-15) continue;

            double c = a_ii / r;
            double s = -a_ip1i / r;

            /* Apply rotation to rows i and i+1 */
            for (size_t j = i; j < n; j++) {
                double tmp1 = A[i * n + j];
                double tmp2 = A[(i+1) * n + j];
                A[i * n + j]     =  c * tmp1 - s * tmp2;
                A[(i+1) * n + j] =  s * tmp1 + c * tmp2;
            }

            /* Apply rotation to columns i and i+1 (for RQ) */
            for (size_t j = 0; j < n; j++) {
                double tmp1 = A[j * n + i];
                double tmp2 = A[j * n + i + 1];
                A[j * n + i]     =  c * tmp1 - s * tmp2;
                A[j * n + i + 1] =  s * tmp1 + c * tmp2;
            }
        }

        /* Restore shift */
        for (size_t i = 0; i < n; i++) A[i * n + i] += shift;
    }

    /* Extract remaining eigenvalues */
    if (n == 2) {
        eigen2x2(A[0], A[1], A[n], A[n+1], &eigenvals[0], &eigenvals[1]);
    } else if (n == 1) {
        eigenvals[0] = A[0];
    }

    free(A);
}

void denom_to_monic_poly(const double *a, size_t N, double *coeffs)
{
    if (!a || !coeffs || N == 0) return;
    /* coeffs[N] = 1, coeffs[k] = a[N-k] for k = 0..N-1 */
    for (size_t k = 0; k < N; k++) coeffs[k] = a[N - k];
    coeffs[N] = 1.0;
}

size_t poly_find_roots(const double *coeffs, size_t degree, double complex *roots)
{
    if (!coeffs || !roots || degree == 0) return 0;

    if (degree == 1) {
        if (fabs(coeffs[1]) < 1e-15) return 0;
        roots[0] = -coeffs[0] / coeffs[1];
        return 1;
    }

    /* Build companion matrix: n×n, n=degree */
    size_t n = degree;
    double *C = (double *)calloc(n * n, sizeof(double));
    if (!C) return 0;

    /* Companion matrix in Hessenberg form:
     * [-c[n-1]/c[n]  -c[n-2]/c[n]  ...  -c[0]/c[n]]
     * [ 1             0             ...   0        ]
     * [ 0             1             ...   0        ]
     * ...
     */
    double cn = coeffs[degree];
    if (fabs(cn) < 1e-15) { free(C); return 0; }

    for (size_t j = 0; j < n; j++) {
        C[j] = -coeffs[degree - 1 - j] / cn; /* First row */
    }
    for (size_t i = 1; i < n; i++) {
        C[i * n + i - 1] = 1.0; /* Subdiagonal */
    }

    qr_eigenvalues(C, n, roots);

    size_t real_count = 0;
    for (size_t i = 0; i < n; i++) {
        if (fabs(cimag(roots[i])) < 1e-12) real_count++;
    }

    free(C);
    return real_count;
}

/* ============================================================================
 * Jury Stability Test (L4)
 *
 * For polynomial A(z) = a_N·z^N + ... + a_1·z + a_0:
 * All roots inside unit circle iff:
 *   1. A(1) > 0
 *   2. (-1)^N · A(-1) > 0
 *   3. |a_0| < a_N
 *   4. Jury table: |b_0| > |b_{N-1}|, |c_0| > |c_{N-2}|, ...
 * ============================================================================ */

int jury_stability_test(const double *a, size_t N)
{
    if (!a || N == 0) return 1; /* No poles = stable */
    if (N == 1) return (fabs(a[0]) < fabs(a[1])) ? 1 : 0;

    /* a[] is in descending order: a[N], a[N-1], ..., a[0] */
    /* Check condition 3: |a_0| < a_N
     * a[] is in descending order: a[0]=a_N(leading), a[N]=a_0(constant)
     * Jury: |constant term| < |leading coefficient| → |a[N]| < |a[0]| */
    if (fabs(a[N]) >= fabs(a[0])) return 0;

    /* Check condition 1: A(1) > 0 */
    double A1 = 0.0;
    for (size_t k = 0; k <= N; k++) A1 += a[N - k]; /* Evaluate at z=1 */
    if (A1 <= 0.0) return 0;

    /* Check condition 2: (-1)^N * A(-1) > 0 */
    double A_neg1 = 0.0;
    double sign = 1.0;
    for (size_t k = 0; k <= N; k++) {
        A_neg1 += sign * a[N - k];
        sign = -sign;
    }
    if ((N % 2 == 0) ? A_neg1 <= 0.0 : A_neg1 >= 0.0) return 0;

    /* Build Jury table */
    double **table = (double **)malloc((2 * N - 3 + 1) * sizeof(double *));
    if (!table) return -1;

    /* First row: original coefficients */
    table[0] = (double *)malloc((N + 1) * sizeof(double));
    for (size_t k = 0; k <= N; k++) table[0][k] = a[N - k]; /* Ascending: a0..aN */

    int stable = 1;
    size_t current_N = N;

    for (size_t row = 1; row <= 2 * N - 3 && current_N >= 1 && stable; row++) {
        table[row] = (double *)malloc((current_N + 1) * sizeof(double));
        if (!table[row]) { stable = -1; break; }

        if (row % 2 == 1) {
            /* Odd row: compute determinant-like coefficients */
            /* First row → third row: b_k = a_0·a_k - a_N·a_{N-k}  (for k=0..N-1) */
            /* Actually: b_k = det([a_0, a_{N-k}]; [a_N, a_k]) */
            for (size_t k = 0; k < current_N; k++) {
                table[row][k] = table[row-1][0] * table[row-1][k]
                              - table[row-1][current_N] * table[row-1][current_N - k];
            }

            /* Condition: |b_0| > |b_{current_N-1}| */
            if (fabs(table[row][0]) <= fabs(table[row][current_N - 1])) {
                stable = 0;
            }
            current_N--;
        } else {
            /* Even row: just copy for next iteration */
            for (size_t k = 0; k <= current_N; k++) {
                table[row][k] = table[row-1][k];
            }
        }
    }

    /* Free table */
    for (size_t i = 0; i < 2 * N - 3 + 1; i++) {
        free(table[i]);
    }
    free(table);

    return stable;
}

double stability_gain_margin(const iir_df_t *f)
{
    if (!f || f->N == 0) return INFINITY;

    /*
     * Find the maximum gain K such that multiplying b[] by K
     * pushes the system to instability. This is the distance
     * of the closest pole to the unit circle.
     */
    double complex *poles = (double complex *)malloc(f->N * sizeof(double complex));
    if (!poles) return INFINITY;

    iir_find_poles(f, poles);

    double min_distance = 1.0;
    for (size_t k = 0; k < f->N; k++) {
        double dist = 1.0 - cabs(poles[k]);
        if (dist < min_distance && dist > 0.0) min_distance = dist;
    }

    free(poles);

    if (min_distance <= 0.0) return 1.0; /* Already unstable */
    return 1.0 / (1.0 - min_distance); /* Approximate gain margin */
}

void pole_sensitivity(const double complex *poles, size_t N, double complex *sens)
{
    if (!poles || !sens || N < 2) return;

    /*
     * ∂p_k/∂a_i = -p_k^{N-i} / Π_{j≠k} (p_k - p_j)
     * Compute N×N sensitivity matrix (row-major: sens[k*N + i])
     */
    for (size_t k = 0; k < N; k++) {
        /* Compute denominator: Π_{j≠k} (p_k - p_j) */
        double complex denom = 1.0;
        for (size_t j = 0; j < N; j++) {
            if (j != k) denom *= (poles[k] - poles[j]);
        }

        for (size_t i = 0; i < N; i++) {
            /* -p_k^{N-i} / denom */
            double complex p_pow = 1.0;
            for (size_t e = 0; e < N - i; e++) p_pow *= poles[k];
            sens[k * N + i] = -p_pow / denom;
        }
    }
}

/* ============================================================================
 * Quantization Effects (L6)
 * ============================================================================ */

double coeff_quantization_error(const iir_df_t *f, int frac_bits,
                                size_t n_freq_pts, double *freq_error)
{
    if (!f || frac_bits <= 0 || n_freq_pts == 0) return 0.0;

    double q_step = pow(2.0, -(double)frac_bits);

    /* Quantize numerator coefficients */
    double *b_q = (double *)malloc((f->M + 1) * sizeof(double));
    double *a_q = (double *)malloc((f->N + 1) * sizeof(double));
    if (!b_q || !a_q) { free(b_q); free(a_q); return 0.0; }

    double max_pole_movement = 0.0;

    for (size_t k = 0; k <= f->M; k++) {
        b_q[k] = round(f->b[k] / q_step) * q_step;
    }
    for (size_t k = 0; k <= f->N; k++) {
        a_q[k] = round(f->a[k] / q_step) * q_step;
    }
    a_q[0] = 1.0; /* Ensure a0 remains exactly 1 */

    /* Compute RMS frequency response error */
    double rms_error = 0.0;
    for (size_t i = 0; i < n_freq_pts; i++) {
        double omega = M_PI * i / (n_freq_pts - 1);

        /* Original response */
        double complex H_orig = iir_frequency_response(f, omega);

        /* Quantized response */
        iir_df_t f_q = *f;
        f_q.b = b_q;
        f_q.a = a_q;
        double complex H_quant = iir_frequency_response(&f_q, omega);

        double e = cabs(H_orig - H_quant);
        rms_error += e * e;
    }
    rms_error = sqrt(rms_error / n_freq_pts);

    if (freq_error) *freq_error = rms_error;

    /* Compute max pole movement */
    double complex *poles_orig = (double complex *)malloc(f->N * sizeof(double complex));
    double complex *poles_quant = (double complex *)malloc(f->N * sizeof(double complex));
    if (poles_orig && poles_quant) {
        iir_find_poles(f, poles_orig);
        iir_df_t fq_copy = *f;
        fq_copy.a = a_q;
        iir_find_poles(&fq_copy, poles_quant);

        for (size_t k = 0; k < f->N; k++) {
            double movement = cabs(poles_orig[k] - poles_quant[k]);
            if (movement > max_pole_movement) max_pole_movement = movement;
        }
    }

    free(b_q); free(a_q); free(poles_orig); free(poles_quant);
    return max_pole_movement;
}

double roundoff_noise_gain(const iir_df_t *f)
{
    if (!f || f->N == 0) return 1.0;

    /*
     * For DF-II, noise sources are:
     * - One per multiplication (2N+1 noise sources for order N)
     * - Each noise injected at summation node
     *
     * Noise gain = Σ ||H_k(e^{jω})||_2²
     * where H_k is transfer function from noise source k to output.
     *
     * For simplicity, approximate as: noise_gain = 1/(1 - |p_max|²)
     * where p_max is the pole with largest magnitude.
     * This is the worst-case scaling factor.
     */
    double complex *poles = (double complex *)malloc(f->N * sizeof(double complex));
    if (!poles) return 1.0;

    iir_find_poles(f, poles);

    double max_r = 0.0;
    for (size_t k = 0; k < f->N; k++) {
        double r = cabs(poles[k]);
        if (r > max_r) max_r = r;
    }

    free(poles);

    if (max_r >= 1.0) return INFINITY; /* Unstable */

    /* L2 norm scaling: Σ 1/|1 - p_k| or more precisely */
    double noise_gain = 1.0 / (1.0 - max_r * max_r);

    /* Additional factor for DF II: typically (N+1) noise sources */
    noise_gain *= (double)(f->N + 1);

    return noise_gain;
}

/* ============================================================================
 * Phase Utilities (L3)
 * ============================================================================ */

void phase_unwrap(double *phase, size_t n_pts)
{
    if (!phase || n_pts < 2) return;

    double accum = 0.0;
    for (size_t i = 1; i < n_pts; i++) {
        double diff = phase[i] - phase[i - 1];
        /* Check for 2π jump */
        if (diff > M_PI) {
            accum -= 2.0 * M_PI;
        } else if (diff < -M_PI) {
            accum += 2.0 * M_PI;
        }
        phase[i] += accum;
    }
}

void phase_delay(const iir_df_t *f, double *delay, size_t n_pts)
{
    if (!f || !delay || n_pts == 0) return;

    for (size_t i = 0; i < n_pts; i++) {
        double omega = M_PI * i / (n_pts - 1);
        if (i == 0) {
            /* Phase delay at DC = -φ(0)/0 → limit = group delay at DC */
            delay[i] = group_delay_at(f->b, f->M, f->a, f->N, 1e-8);
        } else {
            double complex H = iir_frequency_response(f, omega);
            double phi = carg(H);
            delay[i] = -phi / omega;
        }
    }
}

int iir_is_minimum_phase(const iir_df_t *f)
{
    if (!f) return 0;

    /* Check poles: all inside unit circle */
    if (!iir_is_stable(f)) return 0;

    /* Check zeros: all inside unit circle */
    double complex *zeros = (double complex *)malloc(f->M * sizeof(double complex));
    if (!zeros) return -1;

    iir_find_zeros(f, zeros);

    for (size_t k = 0; k < f->M; k++) {
        double r = cabs(zeros[k]);
        if (r >= 1.0 - 1e-12) { free(zeros); return 0; }
    }

    free(zeros);
    return 1;
}

void iir_impulse_response(const iir_df_t *f, double *h, size_t n_len)
{
    if (!f || !h || n_len == 0) return;

    /* Impulse response: input x[n] = δ[n] (1 at n=0, 0 otherwise)
     * Computed via difference equation.
     *
     * y[n] = Σ b_k·x[n-k] - Σ a_k·y[n-k]
     *
     * Since x[0]=1, x[n]=0 for n>0:
     * y[n] = b_n - Σ_{k=1}^{N} a_k·y[n-k]  (with b_k=0 for k>M, y[n]=0 for n<0)
     */

    /* Use DF2T state for computation */
    double *state = (double *)calloc((f->N > f->M ? f->N : f->M) + 1, sizeof(double));

    for (size_t n = 0; n < n_len; n++) {
        double x_n = (n == 0) ? 1.0 : 0.0;

        double y = f->b[0] * x_n + state[0];
        h[n] = y;

        size_t max_order = (f->M > f->N) ? f->M : f->N;
        for (size_t k = 0; k < max_order; k++) {
            double b_k1 = (k + 1 <= f->M) ? f->b[k + 1] : 0.0;
            double a_k1 = (k + 1 <= f->N) ? f->a[k + 1] : 0.0;
            double w_kp1 = (k + 1 < max_order) ? state[k + 1] : 0.0;
            state[k] = b_k1 * x_n - a_k1 * y + w_kp1;
        }
    }

    free(state);
}

void iir_step_response(const iir_df_t *f, double *s, size_t n_len)
{
    if (!f || !s || n_len == 0) return;

    /* Step response: cumulative sum of impulse response */
    double *h = (double *)malloc(n_len * sizeof(double));
    if (!h) return;

    iir_impulse_response(f, h, n_len);

    double accum = 0.0;
    for (size_t n = 0; n < n_len; n++) {
        accum += h[n];
        s[n] = accum;
    }

    free(h);
}
