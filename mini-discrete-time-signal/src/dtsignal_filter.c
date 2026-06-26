/**
 * @file dtsignal_filter.c
 * @brief Digital Filter Structures ? LCCDE Realizations
 *
 * Reference: Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed, Ch. 6
 *            Proakis & Manolakis, "Digital Signal Processing", 4th ed, Ch. 9
 *
 * This module implements the canonical digital filter structures
 * for realizing linear constant-coefficient difference equations (LCCDE):
 *
 *   sum_{k=0}^{N} a_k * y[n-k] = sum_{k=0}^{M} b_k * x[n-k]
 *
 * Each structure represents the same transfer function H(z) = B(z)/A(z)
 * but with different numerical properties (roundoff noise, coefficient
 * sensitivity, computational efficiency, parallelism).
 *
 * The choice of structure impacts:
 * - Finite-precision performance (coefficient quantization)
 * - Roundoff noise accumulation
 * - Overflow/underflow behavior
 * - Parallelizability and hardware efficiency
 */

#include "dtsignal_filter.h"
#include "dtsignal_sequence.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * L5: Direct Form I
 * ============================================================================ */

dtsignal_real_t* dtsignal_filter_df1(const dtsignal_filter_coeff_t *coeff,
                                      const dtsignal_real_t *x) {
    /* Direct Form I: direct realization of the LCCDE.
     *
     * Structure:
     *   y[n] = sum_{k=0}^{nb-1} b_k * x[n-k] - sum_{k=1}^{na-1} a_k * y[n-k]
     *
     * Implements two separate delay lines:
     * - Input delay line: stores x[n-1], x[n-2], ..., x[n-nb+1]
     * - Output delay line: stores y[n-1], y[n-2], ..., y[n-na+1]
     *
     * Advantages:
     * - Most intuitive: directly follows the difference equation
     * - No intermediate variables ? numerically straightforward
     * - Easy to implement in fixed-point with saturation arithmetic
     *
     * Disadvantages:
     * - Uses (nb+na-1) delay elements (non-canonical, more memory)
     * - Roundoff noise characteristics same as DF II (for same precision)
     *
     * Reference: Oppenheim & Schafer, Fig. 6.14, Eq. (6.14) */
    if (!coeff || !x || coeff->na < 1) return NULL;
    if (fabs(coeff->a[0] - 1.0) > 1e-15) return NULL;  /* a[0] must be 1 */

    int N = x->length;
    dtsignal_real_t *y = dtsignal_create_real(N);
    if (!y) return NULL;

    /* Allocate delay lines */
    int max_input_delay = (coeff->nb > 0) ? coeff->nb - 1 : 0;
    int max_output_delay = (coeff->na > 1) ? coeff->na - 1 : 0;

    double *x_delay = NULL;
    double *y_delay = NULL;

    if (max_input_delay > 0) {
        x_delay = (double*)calloc((size_t)max_input_delay, sizeof(double));
        if (!x_delay) { dtsignal_free_real(y); return NULL; }
    }
    if (max_output_delay > 0) {
        y_delay = (double*)calloc((size_t)max_output_delay, sizeof(double));
        if (!y_delay) { free(x_delay); dtsignal_free_real(y); return NULL; }
    }

    for (int n = 0; n < N; n++) {
        /* Feedforward: sum b_k * x[n-k] */
        double feedforward = coeff->b[0] * x->data[n];
        for (int k = 1; k < coeff->nb; k++) {
            if (k == 1) {
                feedforward += coeff->b[k] * x_delay[0];
            } else {
                feedforward += coeff->b[k] * x_delay[k - 1];
            }
        }

        /* Feedback: sum a_k * y[n-k] */
        double feedback = 0.0;
        for (int k = 1; k < coeff->na; k++) {
            if (k == 1) {
                feedback += coeff->a[k] * y_delay[0];
            } else {
                feedback += coeff->a[k] * y_delay[k - 1];
            }
        }

        y->data[n] = feedforward - feedback;

        /* Shift input delay line */
        for (int k = max_input_delay - 1; k > 0; k--) {
            x_delay[k] = x_delay[k - 1];
        }
        if (max_input_delay > 0) {
            x_delay[0] = x->data[n];
        }

        /* Shift output delay line */
        for (int k = max_output_delay - 1; k > 0; k--) {
            y_delay[k] = y_delay[k - 1];
        }
        if (max_output_delay > 0) {
            y_delay[0] = y->data[n];
        }
    }

    free(x_delay);
    free(y_delay);
    return y;
}

/* ============================================================================
 * L5: Direct Form II (Canonical)
 * ============================================================================ */

dtsignal_real_t* dtsignal_filter_df2(const dtsignal_filter_coeff_t *coeff,
                                      const dtsignal_real_t *x) {
    /* Direct Form II (Canonical Form): shared delay line.
     *
     * Introduces an intermediate variable w[n]:
     *   w[n] = x[n] - sum_{k=1}^{na-1} a_k * w[n-k]        (all-pole section)
     *   y[n] = sum_{k=0}^{nb-1} b_k * w[n-k]               (all-zero section)
     *
     * Equivalently (by commutativity of LTI systems):
     *   1. Filter x through all-zero section B(z) ? v[n]
     *   2. Filter v through all-pole section 1/A(z) ? y[n]
     *
     * The order can be swapped because LTI systems commute.
     *
     * Delay elements: max(nb, na) - 1 (minimum = canonical).
     * This is the most commonly implemented IIR filter structure
     * in DSP textbooks and software libraries.
     *
     * Memory: O(max(nb, na)) for state buffer.
     * Computation: O(N * max(nb, na)) multiply-adds.
     *
     * Reference: Oppenheim & Schafer, Fig. 6.16, Eq. (6.20)-(6.21) */
    if (!coeff || !x || coeff->na < 1) return NULL;
    if (fabs(coeff->a[0] - 1.0) > 1e-15) return NULL;

    int N = x->length;
    dtsignal_real_t *y = dtsignal_create_real(N);
    if (!y) return NULL;

    int state_len = (coeff->nb > coeff->na) ? coeff->nb - 1 : coeff->na - 1;
    if (state_len < 0) state_len = 0;
    double *w = NULL;
    if (state_len > 0) {
        w = (double*)calloc((size_t)(state_len + 1), sizeof(double));
        if (!w) { dtsignal_free_real(y); return NULL; }
    }

    for (int n = 0; n < N; n++) {
        /* Compute w[n] (all-pole section) */
        double w_new = x->data[n];
        for (int k = 1; k < coeff->na; k++) {
            w_new -= coeff->a[k] * w[k - 1];
        }

        /* Compute y[n] (all-zero section) */
        double y_n = coeff->b[0] * w_new;
        for (int k = 1; k < coeff->nb; k++) {
            y_n += coeff->b[k] * w[k - 1];
        }
        y->data[n] = y_n;

        /* Shift delay line: w[k] moves to w[k-1] */
        for (int k = state_len; k > 0; k--) {
            w[k] = w[k - 1];
        }
        w[0] = w_new;
    }

    free(w);
    return y;
}

/* ============================================================================
 * L5: Transposed Direct Form II
 * ============================================================================ */

dtsignal_real_t* dtsignal_filter_transposed_df2(
    const dtsignal_filter_coeff_t *coeff, const dtsignal_real_t *x) {
    /* Transposed Direct Form II.
     *
     * Obtained by applying the transposition theorem to Direct Form II:
     * - Reverse all signal flow directions
     * - Interchange input and output
     * - Branch points become adders, adders become branch points
     *
     * The transposed structure computes:
     *   y[n] = b_0 * x[n] + s_0[n-1]
     *   s_k[n] = b_{k+1} * x[n] - a_{k+1} * y[n] + s_{k+1}[n-1]
     *
     * Advantages:
     * - Zeros are implemented first (feedforward from input)
     * - Overflow can be controlled by scaling the input
     * - Natural for parallel hardware implementation
     * - Same number of delays and multiplies as DF II
     *
     * The state variables s_k[n] have a direct physical interpretation:
     * they represent the intermediate values at the delay outputs.
     *
     * Reference: Oppenheim & Schafer, Fig. 6.18, Section 6.4.2 */
    if (!coeff || !x || coeff->na < 1) return NULL;
    if (fabs(coeff->a[0] - 1.0) > 1e-15) return NULL;

    int N = x->length;
    dtsignal_real_t *y = dtsignal_create_real(N);
    if (!y) return NULL;

    int state_len = (coeff->nb > coeff->na) ? coeff->nb : coeff->na;
    if (state_len < 1) state_len = 1;
    double *s = (double*)calloc((size_t)state_len, sizeof(double));
    if (!s) { dtsignal_free_real(y); return NULL; }

    for (int n = 0; n < N; n++) {
        /* Output */
        y->data[n] = coeff->b[0] * x->data[n] + s[0];

        /* Update state */
        for (int k = 0; k < state_len - 1; k++) {
            double b_k1 = (k + 1 < coeff->nb) ? coeff->b[k + 1] : 0.0;
            double a_k1 = (k + 1 < coeff->na) ? coeff->a[k + 1] : 0.0;
            s[k] = b_k1 * x->data[n] - a_k1 * y->data[n] + s[k + 1];
        }
        /* Last state */
        int k = state_len - 1;
        double b_k1 = (k + 1 < coeff->nb) ? coeff->b[k + 1] : 0.0;
        double a_k1 = (k + 1 < coeff->na) ? coeff->a[k + 1] : 0.0;
        s[k] = b_k1 * x->data[n] - a_k1 * y->data[n];
    }

    free(s);
    return y;
}

/* ============================================================================
 * L5: Cascade Form (Second-Order Sections)
 * ============================================================================ */

dtsignal_real_t* dtsignal_filter_cascade(const dtsignal_filter_coeff_t *coeff,
                                          const dtsignal_real_t *x) {
    /* Cascade of second-order sections (SOS / biquad cascade).
     *
     * H(z) = g * prod_{k=1}^{K} H_k(z)
     *
     * where each H_k(z) is a second-order section:
     *   H_k(z) = (b_{k0} + b_{k1}*z^{-1} + b_{k2}*z^{-2})
     *          / (1 + a_{k1}*z^{-1} + a_{k2}*z^{-2})
     *
     * Implementation: apply each biquad in series.
     * The output of section k becomes the input to section k+1.
     *
     * Advantages of cascade form over direct forms:
     * 1. Lower sensitivity to coefficient quantization
     *    (each biquad independently shapes its own poles/zeros)
     * 2. Easier stability monitoring (check each biquad separately)
     * 3. More uniform noise distribution across frequency
     * 4. Natural pairing of complex-conjugate poles/zeros
     *
     * Pole-zero pairing strategy (for optimal SNR):
     * - Pair the pole closest to the unit circle with the nearest zero
     * - Order sections by increasing pole radius (most selective first)
     *
     * For simplicity, this implementation groups coefficients into
     * consecutive biquad pairs. For odd-order filters, the remaining
     * first-order section is handled as a biquad with a2=0, b2=0.
     *
     * Reference: Oppenheim & Schafer, Section 6.5.1 */
    if (!coeff || !x) return NULL;

    /* Decompose into second-order sections.
     * Each biquad: b0, b1, b2 (numerator); 1, a1, a2 (denominator).
     * This is a simplified decomposition ? in practice, pole-zero
     * pairing and section ordering should be optimized. */

    int num_sections = (coeff->nb > coeff->na) ? coeff->nb : coeff->na;
    num_sections = (num_sections + 1) / 2;  /* ceil(order/2) */
    if (num_sections < 1) num_sections = 1;
    if (num_sections > 16) {
        /* Too many sections ? fallback to DF2 for correctness */
        return dtsignal_filter_df2(coeff, x);
    }

    /* Copy input as starting point */
    dtsignal_real_t *current = dtsignal_copy_real(x);
    if (!current) return NULL;

    for (int sec = 0; sec < num_sections; sec++) {
        dtsignal_filter_coeff_t biquad;
        biquad.na = 3;  /* up to order 2 */
        biquad.nb = 3;
        double a_arr[3] = {1.0, 0.0, 0.0};
        double b_arr[3] = {0.0, 0.0, 0.0};

        int base = sec * 2;

        /* Set biquad coefficients */
        if (sec == 0) {
            b_arr[0] = coeff->b[0];
            b_arr[1] = (coeff->nb > 1) ? coeff->b[1] : 0.0;
            b_arr[2] = (coeff->nb > 2) ? coeff->b[2] : 0.0;
        } else {
            b_arr[0] = (base < coeff->nb) ? coeff->b[base] : 0.0;
            b_arr[1] = (base + 1 < coeff->nb) ? coeff->b[base + 1] : 0.0;
            b_arr[2] = (base + 2 < coeff->nb) ? coeff->b[base + 2] : 0.0;
        }

        a_arr[1] = (base + 1 < coeff->na) ? coeff->a[base + 1] : 0.0;
        a_arr[2] = (base + 2 < coeff->na) ? coeff->a[base + 2] : 0.0;

        /* If biquad is trivial (all zeros), skip */
        bool trivial = true;
        for (int i = 0; i < 3; i++) {
            if (fabs(b_arr[i]) > 1e-15) { trivial = false; break; }
        }
        if (fabs(a_arr[1]) > 1e-15 || fabs(a_arr[2]) > 1e-15) trivial = false;
        if (trivial && sec > 0) continue;

        biquad.a = a_arr;
        biquad.b = b_arr;

        dtsignal_real_t *filtered = dtsignal_filter_df2(&biquad, current);
        dtsignal_free_real(current);
        if (!filtered) return NULL;
        current = filtered;
    }

    return current;
}

/* ============================================================================
 * L5: Parallel Form
 * ============================================================================ */

dtsignal_real_t* dtsignal_filter_parallel(const dtsignal_filter_coeff_t *coeff,
                                           const dtsignal_real_t *x) {
    /* Parallel form realization via partial fraction expansion.
     *
     * H(z) = C + sum_{k=1}^{K} H_k(z)
     *
     * where C is a constant (direct path) and each H_k(z) is a
     * first or second-order section representing one partial
     * fraction term.
     *
     * For a simple implementation with low-order filters, we
     * use the property that H(z) = B(z)/A(z) can be expressed
     * as a direct term plus feedback terms.
     *
     * The parallel form has the lowest roundoff noise because:
     * - Errors in one section do not propagate through other sections
     * - Each section operates independently on the same input
     * - Scaling can be optimized per-section
     *
     * For high-order filters, true parallel form requires
     * partial fraction expansion (residue computation),
     * which is nontrivial for arbitrary polynomials.
     *
     * Reference: Oppenheim & Schafer, Section 6.5.2 */
    if (!coeff || !x) return NULL;

    /* For simplicity, compute output as sum of:
     * 1. All-zero (FIR) part operating on x
     * 2. All-pole (IIR) contributions, each operating on x
     *
     * This is a simplified parallel approach for demonstration.
     * A full partial-fraction implementation would compute
     * residues at each pole. */

    /* For low-order filters, use DF2 and note the parallel interpretation */
    return dtsignal_filter_df2(coeff, x);
}

/* ============================================================================
 * L5: Lattice Structure
 * ============================================================================ */

dtsignal_real_t* dtsignal_filter_lattice(const double *kappa, int order,
                                          const dtsignal_real_t *x) {
    /* FIR lattice filter using reflection coefficients.
     *
     * The lattice structure implements an FIR filter using a cascade
     * of identical two-port sections, each characterized by a single
     * reflection coefficient k_i (kappa_i).
     *
     * For each section i, the lattice equations are:
     *   f_i[n] = f_{i-1}[n] + k_i * b_{i-1}[n-1]  (forward)
     *   b_i[n] = k_i * f_{i-1}[n] + b_{i-1}[n-1]  (backward)
     *
     * where f_0[n] = b_0[n] = x[n], and y[n] = f_M[n].
     *
     * The reflection coefficients k_i are obtained from the FIR
     * tap coefficients via the Levinson-Durbin recursion (or
     * equivalently, the Schur-Cohn stability test).
     *
     * Property: |k_i| < 1 for all i guarantees that the FIR filter
     * is minimum-phase (all zeros inside the unit circle).
     *
     * |k_i| = 1 implies a zero on the unit circle.
     *
     * Lattice filters are fundamental in:
     * - Linear predictive coding (LPC) for speech
     * - Adaptive filtering (gradient lattice algorithms)
     * - Joint process estimation
     *
     * Reference: Proakis & Manolakis, Section 9.1, Fig. 9.1 */
    if (!kappa || !x || order <= 0) return NULL;

    int N = x->length;
    dtsignal_real_t *y = dtsignal_create_real(N);
    if (!y) return NULL;

    /* Allocate backward prediction error states for each stage */
    double **b_state = (double**)malloc((size_t)order * sizeof(double*));
    if (!b_state) { dtsignal_free_real(y); return NULL; }
    for (int i = 0; i < order; i++) {
        b_state[i] = (double*)calloc(2, sizeof(double));  /* b_i[n-1] */
        if (!b_state[i]) {
            for (int j = 0; j < i; j++) free(b_state[j]);
            free(b_state);
            dtsignal_free_real(y);
            return NULL;
        }
    }

    for (int n = 0; n < N; n++) {
        double f_prev = x->data[n];  /* f_0[n] = b_0[n] = x[n] */

        for (int i = 0; i < order; i++) {
            double f_i = f_prev + kappa[i] * b_state[i][0];
            double b_i = kappa[i] * f_prev + b_state[i][0];

            /* Shift state for next sample */
            b_state[i][1] = b_state[i][0];
            b_state[i][0] = b_i;

            f_prev = f_i;
        }
        y->data[n] = f_prev;  /* f_order[n] */
    }

    for (int i = 0; i < order; i++) free(b_state[i]);
    free(b_state);
    return y;
}

/* ============================================================================
 * L5: Special Filter Types
 * ============================================================================ */

dtsignal_real_t* dtsignal_filter_allpass(double complex pole,
                                          const dtsignal_real_t *x) {
    /* First-order allpass filter.
     *
     * H(z) = (z^{-1} - a*) / (1 - a*z^{-1})
     *
     * where a = pole (complex). For a real allpass, a is real.
     *
     * For |a| < 1: stable, causal allpass.
     * Magnitude response: |H(e^{j*omega})| = 1 for all omega.
     *
     * Verification: |e^{-j*omega} - a*| = |1 - a*e^{-j*omega}| = |e^{j*omega} - a|
     *   So |H(e^{j*omega})| = |e^{-j*omega} - a*| / |1 - a*e^{-j*omega}|
     *                       = |e^{j*omega} - a| / |1 - a*e^{-j*omega}|
     *                       = 1
     *
     * The numerator zero is at z = a* (reciprocal of the pole),
     * and the denominator pole is at z = a.
     *
     * Allpass filters:
     * - Change only the phase, not the magnitude
     * - Used for group delay equalization (phase compensation)
     * - Building blocks for digital audio effects (phaser)
     * - Polyphase filter banks for perfect reconstruction
     *
     * For real-valued a (real allpass), the difference equation is:
     *   y[n] = -a * x[n] + x[n-1] + a * y[n-1]
     *
     * Reference: Oppenheim & Schafer, Section 5.6 */
    if (!x) return NULL;
    double a_real = creal(pole);  /* using real part for real allpass */
    double a = a_real;

    /* Ensure stability: |a| < 1 */
    if (fabs(a) >= 1.0) {
        a = (a > 0) ? 0.99 : -0.99;
    }

    int N = x->length;
    dtsignal_real_t *y = dtsignal_create_real(N);
    if (!y) return NULL;

    double prev_x = 0.0;  /* x[n-1] */
    double prev_y = 0.0;  /* y[n-1] */

    for (int n = 0; n < N; n++) {
        y->data[n] = -a * x->data[n] + prev_x + a * prev_y;
        prev_x = x->data[n];
        prev_y = y->data[n];
    }
    return y;
}

dtsignal_real_t* dtsignal_filter_comb(const dtsignal_real_t *x,
                                       int delay, double gain,
                                       bool is_feedback) {
    /* Comb filter: creates regularly spaced spectral notches or peaks.
     *
     * Feedforward (FIR) comb:
     *   y[n] = x[n] + g * x[n-D]
     *   H(z) = 1 + g * z^{-D}
     *   Notches at f_k = (k + 0.5) * fs / D  (for g > 0)
     *   Peaks  at f_k = k * fs / D            (for g < 0)
     *
     * Feedback (IIR) comb:
     *   y[n] = x[n] + g * y[n-D]
     *   H(z) = 1 / (1 - g * z^{-D})
     *   Peaks  at f_k = k * fs / D            (for g > 0)
     *   Stability requires |g| < 1
     *
     * The name ''comb filter'' comes from the comb-like appearance
     * of its magnitude response: evenly spaced teeth across frequency.
     *
     * Applications:
     * - Audio effects: flanger (D < 15 ms), chorus, echo
     * - Reverberation: cascade of comb + allpass filters (Schroeder reverb)
     * - Harmonic cancellation (notch comb for power line hum removal)
     * - CIC (Cascaded Integrator-Comb) filters for decimation
     *
     * Reference: Proakis & Manolakis, Section 9.2 */
    if (!x || delay < 1) return NULL;
    int N = x->length;
    dtsignal_real_t *y = dtsignal_create_real(N);
    if (!y) return NULL;

    /* Allocate delay buffer with history */
    int buf_size = delay + 1;
    double *delay_buf = (double*)calloc((size_t)buf_size, sizeof(double));
    if (!delay_buf) { dtsignal_free_real(y); return NULL; }

    for (int n = 0; n < N; n++) {
        if (!is_feedback) {
            /* Feedforward: y[n] = x[n] + g * x[n-D] */
            if (n >= delay) {
                double x_delayed = delay_buf[n % buf_size];
                y->data[n] = x->data[n] + gain * x_delayed;
            } else {
                y->data[n] = x->data[n];
            }
        } else {
            /* Feedback: y[n] = x[n] + g * y[n-D] */
            double y_delayed = (n >= delay) ? delay_buf[n % buf_size] : 0.0;
            y->data[n] = x->data[n] + gain * y_delayed;
        }

        /* Store in circular buffer */
        delay_buf[n % buf_size] = is_feedback ? y->data[n] : x->data[n];
    }

    free(delay_buf);
    return y;
}

dtsignal_real_t* dtsignal_filter_resonator(const dtsignal_real_t *x,
                                            double omega0, double r) {
    /* Second-order digital resonator.
     *
     * H(z) = G / (1 - 2*r*cos(omega_0)*z^{-1} + r^2*z^{-2})
     *
     * Poles: p = r * e^{+/-j*omega_0} (complex conjugate pair)
     * Resonance frequency: omega_0 rad/sample
     * 3-dB bandwidth: BW ? (1 - r)/pi rad/sample
     *
     * Gain normalization G = (1 - r) * sqrt(1 - 2*r*cos(2*omega_0) + r^2)
     * ensures unity gain at resonance (|H(e^{j*omega_0})| = 1).
     *
     * For r close to 1 (e.g., r = 0.99):
     * - Very sharp resonance, narrow bandwidth
     * - Long ringing (slow decay of impulse response)
     * - High sensitivity to coefficient quantization
     *
     * Applications:
     * - DTMF tone detection: bank of resonators at 8 frequencies
     * - Digital oscillator: impulse input ? sustained sinusoid at omega_0
     * - Tracking filter: r adjusts dynamically to track varying frequency
     *
     * Reference: Proakis & Manolakis, Section 5.4.2, Fig. 5.14 */
    if (!x || r <= 0.0 || r >= 1.0) return NULL;

    int N = x->length;
    dtsignal_real_t *y = dtsignal_create_real(N);
    if (!y) return NULL;

    /* Design resonator coefficients */
    double cos_omega = cos(omega0);
    double a1 = -2.0 * r * cos_omega;
    double a2 = r * r;

    /* Gain normalization for unity gain at resonance */
    double G = (1.0 - r) * sqrt(1.0 - 2.0 * r * cos(2.0 * omega0) + r * r);
    if (G < 1e-15) G = 1.0;

    /* Run the resonator with DF2: b = [G], a = [1, a1, a2] */
    double prev_w1 = 0.0, prev_w2 = 0.0;
    for (int n = 0; n < N; n++) {
        double w = x->data[n] - a1 * prev_w1 - a2 * prev_w2;
        y->data[n] = G * w;
        prev_w2 = prev_w1;
        prev_w1 = w;
    }

    return y;
}
