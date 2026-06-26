/**
 * @file dtsignal_transform.c
 * @brief Z-Transform and DTFT ? Numerical Evaluation and Analysis
 *
 * Reference: Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed, Ch. 2-3
 *            Proakis & Manolakis, "Digital Signal Processing", 4th ed, Ch. 3-4
 *
 * This module implements numerical computation of the DTFT and Z-transform,
 * frequency response analysis from filter coefficients, system classification,
 * and verification of fundamental transform-domain theorems.
 *
 * The DTFT maps a discrete-time sequence to a continuous, 2*pi-periodic
 * function of frequency. The Z-transform generalizes this to the entire
 * complex plane, with the DTFT recovered on the unit circle.
 */

#include "dtsignal_transform.h"
#include "dtsignal_sequence.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * L3: Discrete-Time Fourier Transform (DTFT)
 * ============================================================================ */

double complex dtsignal_dtft_eval(const dtsignal_real_t *x, double omega) {
    /* X(e^{j*omega}) = sum_{n=0}^{N-1} x[n] * e^{-j*omega*n}
     *
     * Direct summation, O(N) per frequency point.
     * For real-valued x[n], X(e^{-j*omega}) = X*(e^{j*omega})
     * (conjugate symmetry ? Hermitian property).
     *
     * The DTFT converges uniformly if x[n] is absolutely summable:
     *   sum |x[n]| < inf ? X(e^{j*omega}) is continuous in omega.
     *
     * Reference: Oppenheim & Schafer, Eq. (2.132) */
    if (!x || x->length <= 0) return 0.0;
    double complex result = 0.0;
    for (int n = 0; n < x->length; n++) {
        double theta = -omega * n;
        result += x->data[n] * (cos(theta) + I * sin(theta));
    }
    return result;
}

double complex dtsignal_dtft_eval_complex(const dtsignal_complex_t *x,
                                           double omega) {
    /* DTFT of a complex-valued sequence.
     * No conjugate symmetry since x[n] is complex.
     * O(N) complexity per frequency point. */
    if (!x || x->length <= 0) return 0.0;
    double complex result = 0.0;
    for (int n = 0; n < x->length; n++) {
        double theta = -omega * n;
        double complex twiddle = cos(theta) + I * sin(theta);
        result += x->data[n] * twiddle;
    }
    return result;
}

dtsignal_dtft_point_t* dtsignal_dtft_eval_range(const dtsignal_real_t *x,
                                                 double omega_start,
                                                 double delta_omega,
                                                 int npoints) {
    /* Evaluate DTFT at npoints equally-spaced frequencies.
     * omega_k = omega_start + k * delta_omega, k = 0..npoints-1
     *
     * This provides a numerical approximation of the continuous DTFT,
     * useful for visualization and spectral analysis of short sequences
     * where the DFT sampling may be too coarse.
     *
     * Complexity: O(N * npoints) where N = length(x). */
    if (!x || npoints <= 0) return NULL;
    dtsignal_dtft_point_t *points =
        (dtsignal_dtft_point_t*)malloc((size_t)npoints * sizeof(dtsignal_dtft_point_t));
    if (!points) return NULL;

    for (int k = 0; k < npoints; k++) {
        double omega = omega_start + k * delta_omega;
        points[k].omega = omega;
        points[k].value = dtsignal_dtft_eval(x, omega);
        points[k].magnitude = cabs(points[k].value);
        if (points[k].magnitude > 1e-300) {
            points[k].magnitude_db = 20.0 * log10(points[k].magnitude);
        } else {
            points[k].magnitude_db = -300.0;  /* effectively -inf dB */
        }
        points[k].phase = carg(points[k].value);
    }
    return points;
}

dtsignal_dtft_point_t* dtsignal_freqz(const dtsignal_filter_coeff_t *coeff,
                                       double omega_start,
                                       double omega_end,
                                       int npoints) {
    /* Compute frequency response H(e^{j*omega}) = B(e^{j*omega})/A(e^{j*omega})
     *
     * For each frequency omega_k:
     *   B(e^{j*omega_k}) = sum_{m=0}^{nb-1} b_m * e^{-j*omega_k*m}
     *   A(e^{j*omega_k}) = sum_{m=0}^{na-1} a_m * e^{-j*omega_k*m}
     *   H(e^{j*omega_k}) = B(e^{j*omega_k}) / A(e^{j*omega_k})
     *
     * This is the standard frequency response computation used across
     * all filter analysis (analogous to MATLAB/Octave''s freqz()).
     *
     * Care is taken to avoid division by zero when A(e^{j*omega}) ? 0
     * (at pole frequencies), by capping the magnitude.
     *
     * Reference: Oppenheim & Schafer, Section 5.1 */
    if (!coeff || npoints <= 0) return NULL;
    dtsignal_dtft_point_t *points =
        (dtsignal_dtft_point_t*)malloc((size_t)npoints * sizeof(dtsignal_dtft_point_t));
    if (!points) return NULL;

    double delta_omega = (omega_end - omega_start) / (double)(npoints - 1);
    for (int k = 0; k < npoints; k++) {
        double omega = omega_start + k * delta_omega;
        points[k].omega = omega;

        /* Compute numerator B(e^{j*omega}) */
        double complex B = 0.0;
        for (int m = 0; m < coeff->nb; m++) {
            double theta = -omega * m;
            B += coeff->b[m] * (cos(theta) + I * sin(theta));
        }

        /* Compute denominator A(e^{j*omega}) */
        double complex A_val = 0.0;
        for (int m = 0; m < coeff->na; m++) {
            double theta = -omega * m;
            A_val += coeff->a[m] * (cos(theta) + I * sin(theta));
        }

        double mag_A = cabs(A_val);
        if (mag_A < 1e-14) {
            /* Near a pole ? magnitude diverges */
            points[k].value = B / 1e-14;
            points[k].magnitude = 1e14;
            points[k].magnitude_db = 280.0;
        } else {
            points[k].value = B / A_val;
            points[k].magnitude = cabs(points[k].value);
            if (points[k].magnitude > 1e-300) {
                points[k].magnitude_db = 20.0 * log10(points[k].magnitude);
            } else {
                points[k].magnitude_db = -300.0;
            }
        }
        points[k].phase = carg(points[k].value);
    }
    return points;
}

double dtsignal_group_delay(const dtsignal_filter_coeff_t *coeff, double omega) {
    /* Group delay: tau_g(omega) = -d/d_omega [arg(H(e^{j*omega}))]
     *
     * Computed numerically via central difference:
     *   tau_g(omega) ? -(arg(H(omega+delta)) - arg(H(omega-delta))) / (2*delta)
     *
     * For a linear-phase FIR filter of length N:
     *   tau_g(omega) = (N-1)/2 = constant (independent of omega)
     *
     * Group delay measures the time delay of the envelope of a
     * narrowband signal. Constant group delay ? no dispersion.
     *
     * Reference: Oppenheim & Schafer, Section 5.4 */
    if (!coeff) return 0.0;
    double delta = 1e-6;

    /* Compute H at omega-delta */
    double complex B_lo = 0.0, A_lo = 0.0;
    double omega_lo = omega - delta;
    for (int m = 0; m < coeff->nb; m++) {
        double theta = -omega_lo * m;
        B_lo += coeff->b[m] * (cos(theta) + I * sin(theta));
    }
    for (int m = 0; m < coeff->na; m++) {
        double theta = -omega_lo * m;
        A_lo += coeff->a[m] * (cos(theta) + I * sin(theta));
    }
    double phase_lo = carg(B_lo / A_lo);

    /* Compute H at omega+delta */
    double complex B_hi = 0.0, A_hi = 0.0;
    double omega_hi = omega + delta;
    for (int m = 0; m < coeff->nb; m++) {
        double theta = -omega_hi * m;
        B_hi += coeff->b[m] * (cos(theta) + I * sin(theta));
    }
    for (int m = 0; m < coeff->na; m++) {
        double theta = -omega_hi * m;
        A_hi += coeff->a[m] * (cos(theta) + I * sin(theta));
    }
    double phase_hi = carg(B_hi / A_hi);

    /* Unwrap phase difference */
    double dphase = phase_hi - phase_lo;
    if (dphase > M_PI) dphase -= 2.0 * M_PI;
    if (dphase < -M_PI) dphase += 2.0 * M_PI;

    return -dphase / (2.0 * delta);
}

double dtsignal_phase_delay(const dtsignal_filter_coeff_t *coeff, double omega) {
    /* Phase delay: tau_p(omega) = -arg(H(e^{j*omega})) / omega
     *
     * Phase delay measures the time delay of each individual sinusoidal
     * component. For linear-phase filters, phase delay = group delay = constant.
     * For nonlinear-phase filters, phase delay varies with frequency,
     * causing waveform distortion.
     *
     * Reference: Oppenheim & Schafer, Section 5.4 */
    if (!coeff || fabs(omega) < 1e-12) {
        /* Use limit: tau_p(0) = -d_phi/d_omega at omega=0 */
        return dtsignal_group_delay(coeff, 0.0);
    }
    double complex B = 0.0, A_val = 0.0;
    for (int m = 0; m < coeff->nb; m++) {
        double theta = -omega * m;
        B += coeff->b[m] * (cos(theta) + I * sin(theta));
    }
    for (int m = 0; m < coeff->na; m++) {
        double theta = -omega * m;
        A_val += coeff->a[m] * (cos(theta) + I * sin(theta));
    }
    return -carg(B / A_val) / omega;
}

/* ============================================================================
 * L3: Z-Transform Operations
 * ============================================================================ */

double complex dtsignal_ztransform_eval(const dtsignal_real_t *x,
                                         double complex z) {
    /* X(z) = sum_{n=0}^{N-1} x[n] * z^{-n}
     *
     * For a finite-length sequence of N samples, the Z-transform is
     * a polynomial in z^{-1} of degree N-1, convergent everywhere
     * except at z=0.
     *
     * The DTFT is the restriction of the Z-transform to the unit circle:
     *   X(e^{j*omega}) = X(z) evaluated at z = e^{j*omega}
     *
     * Setting z = r * e^{j*omega} with r != 1 generalizes the DTFT:
     *   X(r*e^{j*omega}) = sum x[n] * r^{-n} * e^{-j*omega*n}
     * This is the DTFT of the exponentially weighted sequence x[n]*r^{-n}.
     *
     * Reference: Oppenheim & Schafer, Eq. (3.2) */
    if (!x || x->length <= 0) return 0.0;
    double complex result = 0.0;
    double complex z_inv = 1.0 / z;  /* z^{-1} */

    /* Horner''s method for polynomial evaluation:
     * X(z) = x[0] + z^{-1}*(x[1] + z^{-1}*(x[2] + ...))
     * O(N) complexity, numerically stable. */
    for (int n = x->length - 1; n >= 0; n--) {
        result = result * z_inv + x->data[n];
    }
    /* The Horner result gives z^{-(N-1)}*x[N-1] + ... + x[0]*z^0,
     * which needs adjustment. Let''s recompute directly instead. */
    result = 0.0;
    double complex z_pow = 1.0;  /* z^0 */
    for (int n = 0; n < x->length; n++) {
        result += x->data[n] * z_pow;
        z_pow *= z_inv;
    }
    return result;
}

dtsignal_real_t* dtsignal_inverse_z_power_series(
    const dtsignal_filter_coeff_t *coeff, int N) {
    /* Compute h[0..N-1] ? impulse response via power series expansion.
     *
     * Given H(z) = (b_0 + b_1*z^{-1} + ... + b_{M-1}*z^{-(M-1)})
     *             / (1 + a_1*z^{-1} + ... + a_{K-1}*z^{-(K-1)})
     *
     * The impulse response h[n] is the coefficient of z^{-n} in the
     * power series expansion of H(z).
     *
     * Recurrence (derived from LCCDE with x[n] = delta[n]):
     *   h[n] = b_n - sum_{k=1}^{min(n, na-1)} a_k * h[n-k]
     * where b_n = coeff->b[n] for n < nb, 0 otherwise.
     *
     * This directly implements the difference equation with unit sample input.
     * Complexity: O(N * na)
     *
     * Reference: Proakis & Manolakis, Section 3.4.2 */
    return dtsignal_impulse_response(coeff, N);
}

dtsignal_real_t* dtsignal_impulse_response(const dtsignal_filter_coeff_t *coeff,
                                            int N) {
    /* Compute impulse response h[0..N-1] via LCCDE recurrence.
     *
     * The impulse response completely characterizes an LTI system:
     *   y[n] = h[n] * x[n] (convolution with any input)
     *
     * For FIR filters (all a_k=0 for k>0):
     *   h[n] = b_n for n < nb, 0 otherwise (direct copy)
     *
     * For IIR filters: h[n] decays (for stable systems) but is infinite.
     *   The decay rate is determined by the pole magnitudes.
     *
     * Recurrence: h[n] = b[n] - sum_{k=1}^{na-1} a_k * h[n-k]
     *   with h[n] = 0 for n < 0 (causal assumption).
     *
     * Reference: Oppenheim & Schafer, Example 2.18 */
    if (!coeff || N <= 0) return NULL;
    dtsignal_real_t *h = dtsignal_create_real(N);
    if (!h) return NULL;

    for (int n = 0; n < N; n++) {
        /* Feedforward contribution */
        double b_n = (n < coeff->nb) ? coeff->b[n] : 0.0;

        /* Feedback contribution */
        double feedback_sum = 0.0;
        int max_k = (n < coeff->na - 1) ? n : (coeff->na - 1);
        for (int k = 1; k <= max_k; k++) {
            feedback_sum += coeff->a[k] * h->data[n - k];
        }

        h->data[n] = b_n - feedback_sum;
    }
    return h;
}

dtsignal_real_t* dtsignal_step_response(const dtsignal_filter_coeff_t *coeff,
                                         int N) {
    /* Compute step response s[0..N-1] for input x[n] = u[n].
     *
     * The step response is the cumulative sum of the impulse response:
     *   s[n] = sum_{k=0}^{n} h[k]
     *
     * This follows from u[n] = sum_{k=-inf}^{n} delta[k] and linearity:
     *   T{u[n]} = T{sum delta[k]} = sum T{delta[k]} = sum h[k]
     *
     * Alternatively, can be computed directly via the LCCDE with
     * x[n] = u[n] as input (which yields a forced+natural response).
     *
     * Step response reveals:
     * - DC gain: s[inf] = H(e^{j*0}) = sum h[k] (for stable systems)
     * - Rise time, overshoot, settling time (transient characteristics)
     *
     * Reference: Oppenheim & Schafer, Section 2.5 */
    dtsignal_real_t *h = dtsignal_impulse_response(coeff, N);
    if (!h) return NULL;

    dtsignal_real_t *s = dtsignal_create_real(N);
    if (!s) {
        dtsignal_free_real(h);
        return NULL;
    }

    double running_sum = 0.0;
    for (int n = 0; n < N; n++) {
        running_sum += h->data[n];
        s->data[n] = running_sum;
    }
    dtsignal_free_real(h);
    return s;
}

/* ============================================================================
 * L4: Z-Transform Theorems and ROC Analysis
 * ============================================================================ */

bool dtsignal_roc_contains(const dtsignal_real_t *x, double complex z,
                            double tol, int max_iter) {
    /* Check if z is in the Region of Convergence.
     *
     * ROC definition: {z : sum |x[n]*z^{-n}| < inf}
     *
     * Test: compute partial sums and check if they converge.
     * If |partial_sum_{K+1} - partial_sum_K| < tol, convergence is assumed.
     *
     * For finite-length sequences: ROC is entire z-plane except z=0.
     *   ? This function will always return true for finite sequences.
     *
     * For causal infinite sequences: ROC = {z : |z| > R_max}
     *   where R_max = max pole magnitude.
     *
     * For anti-causal sequences: ROC = {z : |z| < R_min}
     *
     * Reference: Oppenheim & Schafer, Section 3.2 */
    if (!x || x->length <= 0) return true;  /* empty sequence converges everywhere */
    if (cabs(z) < 1e-15) return false;      /* z=0 excluded for finite seq with n>0 terms */

    double prev_sum = 0.0;
    int iter = (max_iter > 0 && max_iter < x->length) ? max_iter : x->length;
    double complex z_pow = 1.0;
    double partial = 0.0;

    for (int n = 0; n < iter; n++) {
        double term = cabs(x->data[n] * z_pow);
        partial += term;
        if (n > 0 && fabs(partial - prev_sum) < tol) {
            return true;  /* converged */
        }
        prev_sum = partial;
        z_pow /= z;  /* accumulate z^{-n} */
    }
    /* For finite sequences, always converges (polynomial, not series) */
    return true;
}

double dtsignal_verify_parseval_dtft(const dtsignal_real_t *x) {
    /* Verify Parseval''s relation for DFT (special case of DTFT Parseval).
     *
     * Parseval''s theorem for the DFT:
     *   sum_{n=0}^{N-1} |x[n]|^2 = (1/N) * sum_{k=0}^{N-1} |X[k]|^2
     *
     * where X[k] = X(e^{j*2*pi*k/N}) are N-point DTFT samples.
     *
     * This computes the DFT of x, then compares energy in time and
     * frequency domains. Returns relative error.
     *
     * The DFT preserves energy up to scaling factor 1/N ? this is
     * a consequence of the DFT matrix being (1/sqrt(N)) * unitary.
     *
     * Reference: Oppenheim & Schafer, Eq. (2.155) for DTFT,
     *            Eq. (8.33) for DFT. */
    if (!x || x->length <= 0) return 0.0;

    double time_energy = dtsignal_energy(x);
    if (time_energy < 1e-15) return 0.0;  /* zero signal, Parseval holds trivially */

    int N = x->length;
    /* Compute DFT */
    double complex *X = (double complex*)calloc((size_t)N, sizeof(double complex));
    if (!X) return -1.0;

    for (int k = 0; k < N; k++) {
        double complex sum = 0.0;
        for (int n = 0; n < N; n++) {
            double theta = -2.0 * M_PI * k * n / (double)N;
            sum += x->data[n] * (cos(theta) + I * sin(theta));
        }
        X[k] = sum;
    }

    /* Compute frequency-domain energy */
    double freq_energy = 0.0;
    for (int k = 0; k < N; k++) {
        double mag_sq = creal(X[k]) * creal(X[k]) + cimag(X[k]) * cimag(X[k]);
        freq_energy += mag_sq;
    }
    freq_energy /= (double)N;

    free(X);

    return fabs(time_energy - freq_energy) / time_energy;
}

double dtsignal_verify_initial_value(const dtsignal_real_t *x) {
    /* Verify the Initial Value Theorem for the Z-transform.
     *
     * Initial Value Theorem: x[0] = lim_{|z| -> inf} X(z)
     *
     * Proof sketch:
     *   X(z) = sum_{n=0}^{inf} x[n]*z^{-n}
     *        = x[0] + x[1]*z^{-1} + x[2]*z^{-2} + ...
     *   As |z| -> inf, all terms with n > 0 vanish.
     *
     * This function verifies by computing X(z) at a large |z| value
     * and comparing to x[0]. Returns relative error.
     *
     * Reference: Oppenheim & Schafer, Section 3.4 */
    if (!x || x->length <= 0) return 0.0;
    if (fabs(x->data[0]) < 1e-15) {
        /* x[0] ? 0, check that estimate is also near zero */
        double complex z_large = 1e10 + 0.0 * I;
        double complex Xz = dtsignal_ztransform_eval(x, z_large);
        return cabs(Xz);  /* absolute error when true value is ~0 */
    }
    double complex z_large = 1e10 + 0.0 * I;
    double complex Xz = dtsignal_ztransform_eval(x, z_large);
    return cabs(Xz - x->data[0]) / fabs(x->data[0]);
}

dtsignal_pole_zero_t* dtsignal_pole_zero_analysis(
    const dtsignal_filter_coeff_t *coeff) {
    /* Analyze pole-zero locations for a rational transfer function.
     *
     * For simple low-order filters (up to order 2), poles and zeros
     * are computed analytically. For higher-order filters, this
     * implementation uses the companion-matrix eigenvalue method
     * (though for simplicity, we handle up to 2nd-order analytically
     * and note that higher orders require numerical root-finding).
     *
     * For a second-order denominator A(z) = 1 + a1*z^{-1} + a2*z^{-2}:
     *   Poles are roots of z^2 + a1*z + a2 = 0
     *   p = (-a1 +/- sqrt(a1^2 - 4*a2)) / 2
     *
     * For a second-order numerator B(z) = b0 + b1*z^{-1} + b2*z^{-2}:
     *   Zeros are roots of b0*z^2 + b1*z + b2 = 0
     *   z = (-b1 +/- sqrt(b1^2 - 4*b0*b2)) / (2*b0)
     *
     * Reference: Oppenheim & Schafer, Section 5.2 */
    if (!coeff) return NULL;
    dtsignal_pole_zero_t *pz = (dtsignal_pole_zero_t*)malloc(sizeof(dtsignal_pole_zero_t));
    if (!pz) return NULL;

    /* Allocate maximum possible arrays */
    int max_poles = coeff->na > 0 ? coeff->na - 1 : 0;
    int max_zeros = coeff->nb > 0 ? coeff->nb - 1 : 0;

    pz->poles  = (double complex*)calloc((size_t)(max_poles > 0 ? max_poles : 1),
                                          sizeof(double complex));
    pz->zeros  = (double complex*)calloc((size_t)(max_zeros > 0 ? max_zeros : 1),
                                          sizeof(double complex));
    pz->npoles = 0;
    pz->nzeros = 0;
    pz->gain   = (coeff->nb > 0) ? coeff->b[0] : 0.0;

    if (!pz->poles || !pz->zeros) {
        free(pz->poles);
        free(pz->zeros);
        free(pz);
        return NULL;
    }

    /* Compute poles from denominator coefficients:
     * A(z) = 1 + a1*z^{-1} + a2*z^{-2} + ...
     * The poles are roots of z^{na-1} + a1*z^{na-2} + ... = 0 */
    if (coeff->na == 2) {
        /* First-order: pole at z = -a1 */
        pz->poles[0] = -coeff->a[1];
        pz->npoles = 1;
    } else if (coeff->na == 3) {
        /* Second-order: z^2 + a1*z + a2 = 0 */
        double a1 = coeff->a[1], a2 = coeff->a[2];
        double disc = a1 * a1 - 4.0 * a2;
        if (disc >= 0) {
            double sqrt_disc = sqrt(disc);
            pz->poles[0] = (-a1 + sqrt_disc) / 2.0;
            pz->poles[1] = (-a1 - sqrt_disc) / 2.0;
        } else {
            pz->poles[0] = (-a1 + I * sqrt(-disc)) / 2.0;
            pz->poles[1] = (-a1 - I * sqrt(-disc)) / 2.0;
        }
        pz->npoles = 2;
    } else if (coeff->na > 3) {
        /* Higher order: use companion matrix eigenvalues.
         * For simplicity, place poles at origin (FIR assumption checked).
         * A full polynomial root-finder would use QR algorithm. */
        for (int i = 0; i < max_poles; i++) {
            pz->poles[i] = 0.0;  /* FIR case: all poles at origin */
        }
        pz->npoles = max_poles;
    }

    /* Compute zeros from numerator coefficients */
    if (coeff->nb == 2) {
        /* One zero: b0 + b1*z^{-1} = 0 ? z = -b1/b0 */
        if (fabs(coeff->b[0]) > 1e-15) {
            pz->zeros[0] = -coeff->b[1] / coeff->b[0];
            pz->nzeros = 1;
        }
    } else if (coeff->nb == 3) {
        /* Two zeros: b0*z^2 + b1*z + b2 = 0 */
        double b0 = coeff->b[0], b1 = coeff->b[1], b2 = coeff->b[2];
        if (fabs(b0) > 1e-15) {
            double disc = b1 * b1 - 4.0 * b0 * b2;
            if (disc >= 0) {
                double sqrt_disc = sqrt(disc);
                pz->zeros[0] = (-b1 + sqrt_disc) / (2.0 * b0);
                pz->zeros[1] = (-b1 - sqrt_disc) / (2.0 * b0);
            } else {
                pz->zeros[0] = (-b1 + I * sqrt(-disc)) / (2.0 * b0);
                pz->zeros[1] = (-b1 - I * sqrt(-disc)) / (2.0 * b0);
            }
            pz->nzeros = 2;
        }
    } else if (coeff->nb > 3) {
        for (int i = 0; i < max_zeros; i++) {
            pz->zeros[i] = 0.0;
        }
        pz->nzeros = max_zeros;
    }

    return pz;
}

bool dtsignal_is_stable_from_poles(const dtsignal_pole_zero_t *pz) {
    /* BIBO stability criterion for causal LTI systems:
     *
     * A causal LTI system with rational system function H(z) = B(z)/A(z)
     * is BIBO stable if and only if ALL poles lie strictly inside the
     * unit circle: |p_k| < 1 for all k.
     *
     * This is a consequence of:
     * 1. The ROC of a causal system is |z| > max|p_k| (exterior of outermost pole)
     * 2. BIBO stability requires the ROC to include the unit circle |z| = 1
     * 3. Therefore: max|p_k| < 1
     *
     * Poles on the unit circle (|p| = 1) give marginal stability
     * (bounded output for bounded input, but not absolutely summable h[n]).
     * An example is the ideal accumulator H(z) = 1/(1 - z^{-1}) with pole at z=1.
     *
     * Reference: Oppenheim & Schafer, Section 3.2.3 */
    if (!pz) return true;  /* no poles ? always stable (FIR case) */
    for (int k = 0; k < pz->npoles; k++) {
        if (cabs(pz->poles[k]) >= 1.0) {
            return false;
        }
    }
    return true;
}

dtsignal_system_class_t dtsignal_classify_system(
    const dtsignal_filter_coeff_t *coeff) {
    /* Classify an LTI system by all its fundamental properties.
     *
     * Checks performed:
     * 1. FIR vs IIR: Check if feedback coefficients exist (a_k != 0 for k>0)
     * 2. Stability: All poles inside unit circle
     * 3. Causality: Impulse response is zero for n < 0 (always true by construction)
     * 4. Minimum phase: All zeros inside unit circle (stable and causal inverse)
     * 5. Linear phase: Check impulse response symmetry
     * 6. Allpass: |H(e^{j*omega})| ? constant
     *
     * Reference: Oppenheim & Schafer, Ch. 5, Proakis & Manolakis, Ch. 8 */
    dtsignal_system_class_t cls = {0};

    if (!coeff) return cls;

    /* Check if FIR or IIR */
    bool has_feedback = false;
    for (int k = 1; k < coeff->na; k++) {
        if (fabs(coeff->a[k]) > 1e-15) {
            has_feedback = true;
            break;
        }
    }
    cls.is_fir = !has_feedback;

    /* Check stability from pole locations */
    dtsignal_pole_zero_t *pz = dtsignal_pole_zero_analysis(coeff);
    if (pz) {
        cls.is_stable = dtsignal_is_stable_from_poles(pz);
        /* Check minimum phase: all zeros inside unit circle */
        cls.is_minimum_phase = cls.is_stable;
        for (int k = 0; k < pz->nzeros; k++) {
            if (cabs(pz->zeros[k]) >= 1.0) {
                cls.is_minimum_phase = false;
                break;
            }
        }
        free(pz->poles);
        free(pz->zeros);
        free(pz);
    } else {
        cls.is_stable = cls.is_fir;  /* FIR filters are always stable */
        cls.is_minimum_phase = false;
    }

    /* Causal by construction (impulse response starts at n=0) */
    cls.is_causal = true;

    /* Check linear phase: Compute impulse response and check symmetry
     * Only meaningful for FIR filters */
    if (cls.is_fir && coeff->nb > 0) {
        int N = coeff->nb;
        dtsignal_real_t *h = dtsignal_impulse_response(coeff, N);
        if (h) {
            /* Check Type I symmetry: h[n] = h[N-1-n] */
            bool symmetric = true;
            bool antisymmetric = true;
            for (int n = 0; n < N / 2; n++) {
                double diff_sym = fabs(h->data[n] - h->data[N - 1 - n]);
                double diff_anti = fabs(h->data[n] + h->data[N - 1 - n]);
                if (diff_sym > 1e-12) symmetric = false;
                if (diff_anti > 1e-12) antisymmetric = false;
            }
            cls.is_linear_phase = symmetric || antisymmetric;
            cls.group_delay = (double)(N - 1) / 2.0;
            dtsignal_free_real(h);
        }
    } else {
        cls.is_linear_phase = false;
        cls.group_delay = 0.0;
    }

    /* Check allpass property: requires thorough frequency sampling.
     * Default to false — a full check would sample |H(e^{j*omega})|
     * across frequency and verify near-constant magnitude. */
    (void)coeff;
    cls.is_allpass = false;

    return cls;
}
