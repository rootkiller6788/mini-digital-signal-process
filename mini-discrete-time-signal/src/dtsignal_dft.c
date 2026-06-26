/**
 * @file dtsignal_dft.c
 * @brief Discrete Fourier Transform ? Fundamentals and Analysis
 *
 * Reference: Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed, Ch. 8-9
 *            Proakis & Manolakis, "Digital Signal Processing", 4th ed, Ch. 7
 *
 * The DFT is the computational engine of digital signal processing.
 * For an N-point sequence x[n], the DFT is:
 *
 *   X[k] = sum_{n=0}^{N-1} x[n] * W_N^{k*n}
 *
 * where W_N = e^{-j*2*pi/N} is the primitive N-th root of unity.
 *
 * The DFT maps N time-domain samples to N frequency-domain samples.
 * It is the only Fourier representation that can be computed exactly
 * (without infinite summation or integration) and is suitable for
 * digital computation.
 */

#include "dtsignal_dft.h"
#include "dtsignal_sequence.h"
#include "dtsignal_transform.h"
#include "dtsignal_convolution.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * L5: DFT Computation (Direct Method)
 * ============================================================================ */

dtsignal_dft_result_t* dtsignal_dft_direct(const dtsignal_real_t *x, int N) {
    /* Compute N-point DFT by direct summation: O(N^2)
     *
     * X[k] = sum_{n=0}^{N-1} x[n] * exp(-j*2*pi*k*n/N)
     *
     * This is the definitional computation. For each frequency bin k:
     * - Compute the inner product of x[n] with the complex sinusoid W_N^{kn}
     * - W_N = e^{-j*2*pi/N} is the primitive N-th root of unity.
     *
     * The DFT computes N equally-spaced samples of the DTFT:
     *   X[k] = X(e^{j*omega_k}) where omega_k = 2*pi*k/N
     *
     * Frequency resolution: Delta_f = fs/N Hz per bin.
     * Bin k corresponds to analog frequency f_k = k * fs / N.
     *
     * Nyquist bin: k = N/2 corresponds to f = fs/2.
     * For real x[n], X[N-k] = X*[k] (conjugate symmetry).
     *
     * Complexity: O(N^2). For N > 1024, prefer FFT (O(N log N)).
     * This implementation is the reference for correctness verification.
     *
     * Reference: Oppenheim & Schafer, Eq. (8.11) */
    if (!x || N <= 0) return NULL;
    dtsignal_dft_result_t *result =
        (dtsignal_dft_result_t*)malloc(sizeof(dtsignal_dft_result_t));
    if (!result) return NULL;

    result->data = (double complex*)calloc((size_t)N, sizeof(double complex));
    if (!result->data) {
        free(result);
        return NULL;
    }
    result->N = N;

    double two_pi_over_N = -2.0 * M_PI / (double)N;
    for (int k = 0; k < N; k++) {
        double complex sum = 0.0;
        for (int n = 0; n < N; n++) {
            double theta = two_pi_over_N * k * n;
            double val = (n < x->length) ? x->data[n] : 0.0;
            sum += val * (cos(theta) + I * sin(theta));
        }
        result->data[k] = sum;
    }
    return result;
}

dtsignal_real_t* dtsignal_idft_direct(const dtsignal_complex_t *X, int N) {
    /* Compute inverse DFT by direct summation: O(N^2)
     *
     * x[n] = (1/N) * sum_{k=0}^{N-1} X[k] * exp(+j*2*pi*k*n/N)
     *
     * The IDFT recovers the original time-domain sequence from its
     * frequency-domain representation. For real-valued x[n], the
     * imaginary part of the result should be zero (within numerical
     * precision).
     *
     * DFT/IDFT are exact inverses:
     *   IDFT_N(DFT_N(x)) = x  (up to floating-point precision)
     *
     * This is the discrete counterpart of the Fourier inversion theorem.
     * The 1/N scaling factor can be placed in either the DFT or IDFT
     * (or split as 1/sqrt(N) in each for a unitary transform).
     *
     * Reference: Oppenheim & Schafer, Eq. (8.12) */
    if (!X || N <= 0) return NULL;
    dtsignal_real_t *x = dtsignal_create_real(N);
    if (!x) return NULL;

    double two_pi_over_N = 2.0 * M_PI / (double)N;
    for (int n = 0; n < N; n++) {
        double complex sum = 0.0;
        for (int k = 0; k < N; k++) {
            double theta = two_pi_over_N * k * n;
            double complex val = (k < X->length) ? X->data[k] : 0.0;
            sum += val * (cos(theta) + I * sin(theta));
        }
        x->data[n] = creal(sum) / (double)N;
        /* Imaginary part should be ~0 for real x; discard it */
    }
    return x;
}

dtsignal_dft_result_t* dtsignal_dft_real_symmetric(const dtsignal_real_t *x,
                                                     int N) {
    /* Compute DFT of a real-valued sequence with conjugate symmetry.
     *
     * For real x[n]: X[N-k] = X*[k] (complex conjugate).
     * This means only bins 0..N/2 need to be computed.
     * The remaining bins N/2+1..N-1 are filled via symmetry.
     *
     * This reduces computation by approximately 50% (plus the
     * overhead of computing the remaining N/2-1 bins).
     *
     * Special bins for real sequences:
     * - X[0]: DC component, always real (sum of all samples)
     * - X[N/2]: Nyquist component, always real (for N even)
     *
     * This property is exploited in FFT algorithms for real data:
     * an N-point real FFT can be computed using an N/2-point complex FFT
     * plus O(N) post-processing (packing/unpacking).
     *
     * Reference: Oppenheim & Schafer, Table 8.1, Property 6 */
    if (!x || N <= 0) return NULL;
    dtsignal_dft_result_t *result =
        (dtsignal_dft_result_t*)malloc(sizeof(dtsignal_dft_result_t));
    if (!result) return NULL;
    result->data = (double complex*)calloc((size_t)N, sizeof(double complex));
    if (!result->data) { free(result); return NULL; }
    result->N = N;

    int N_half = N / 2;
    double two_pi_over_N = -2.0 * M_PI / (double)N;

    /* Compute first N/2+1 bins */
    for (int k = 0; k <= N_half; k++) {
        double complex sum = 0.0;
        for (int n = 0; n < N; n++) {
            double theta = two_pi_over_N * k * n;
            double val = (n < x->length) ? x->data[n] : 0.0;
            sum += val * (cos(theta) + I * sin(theta));
        }
        result->data[k] = sum;
    }

    /* Fill remaining bins via conjugate symmetry */
    for (int k = N_half + 1; k < N; k++) {
        result->data[k] = conj(result->data[N - k]);
    }

    return result;
}

/* ============================================================================
 * L3: DFT Properties ? Verification Functions
 * ============================================================================ */

double dtsignal_dft_verify_linearity(const dtsignal_real_t *x1,
                                      const dtsignal_real_t *x2,
                                      double a, double b) {
    /* Verify: DFT{a*x1 + b*x2} = a*DFT{x1} + b*DFT{x2}
     *
     * The DFT is a linear operator: it distributes over addition
     * and commutes with scalar multiplication. Proof:
     *   DFT{ax1+bx2}[k] = sum (a*x1[n]+b*x2[n])*W^{kn}
     *                    = a*sum x1[n]*W^{kn} + b*sum x2[n]*W^{kn}
     *                    = a*X1[k] + b*X2[k]
     *
     * Returns maximum absolute error across all bins.
     * Reference: Oppenheim & Schafer, Table 8.1, Property 1 */
    if (!x1 || !x2) return -1.0;
    int N = (x1->length > x2->length) ? x1->length : x2->length;
    if (N <= 0) return 0.0;

    /* Create ax1 + bx2 */
    dtsignal_real_t *ax1 = dtsignal_scale(x1, a);
    dtsignal_real_t *bx2 = dtsignal_scale(x2, b);
    if (!ax1 || !bx2) {
        dtsignal_free_real(ax1);
        dtsignal_free_real(bx2);
        return -1.0;
    }

    /* Pad to same length N */
    dtsignal_real_t *sum_seq = dtsignal_create_real(N);
    if (!sum_seq) {
        dtsignal_free_real(ax1); dtsignal_free_real(bx2);
        return -1.0;
    }
    for (int n = 0; n < N; n++) {
        double v1 = (n < ax1->length) ? ax1->data[n] : 0.0;
        double v2 = (n < bx2->length) ? bx2->data[n] : 0.0;
        sum_seq->data[n] = v1 + v2;
    }

    /* Compute DFTs */
    dtsignal_dft_result_t *X_sum = dtsignal_dft_direct(sum_seq, N);
    dtsignal_dft_result_t *X1 = dtsignal_dft_direct(x1, N);
    dtsignal_dft_result_t *X2 = dtsignal_dft_direct(x2, N);

    double max_err = 0.0;
    if (X_sum && X1 && X2) {
        for (int k = 0; k < N; k++) {
            double complex lhs = X_sum->data[k];
            double complex rhs = a * X1->data[k] + b * X2->data[k];
            double err = cabs(lhs - rhs);
            if (err > max_err) max_err = err;
        }
    }

    if (X_sum) { free(X_sum->data); free(X_sum); }
    if (X1) { free(X1->data); free(X1); }
    if (X2) { free(X2->data); free(X2); }
    dtsignal_free_real(ax1); dtsignal_free_real(bx2);
    dtsignal_free_real(sum_seq);
    return max_err;
}

double dtsignal_dft_verify_time_shift(const dtsignal_real_t *x, int n0) {
    /* Verify: DFT{x[((n-n0))_N]} = W_N^{k*n0} * X[k]
     *
     * where ((n))_N denotes circular (modulo-N) shift.
     *
     * A circular time shift induces a linear phase shift in frequency.
     * The magnitude spectrum is unchanged: |X_shifted[k]| = |X[k]|.
     *
     * This property is the discrete-time counterpart of the
     * continuous-time Fourier transform time-shift property:
     *   F{x(t-t0)} = e^{-j*Omega*t0} * X(j*Omega)
     *
     * Reference: Oppenheim & Schafer, Table 8.1, Property 3 */
    if (!x || x->length <= 0) return -1.0;
    int N = x->length;

    /* Create circularly shifted sequence */
    dtsignal_real_t *x_shifted = dtsignal_create_real(N);
    if (!x_shifted) return -1.0;
    for (int n = 0; n < N; n++) {
        int src_idx = (n - n0) % N;
        if (src_idx < 0) src_idx += N;
        x_shifted->data[n] = x->data[src_idx];
    }

    /* Compute DFTs */
    dtsignal_dft_result_t *X = dtsignal_dft_direct(x, N);
    dtsignal_dft_result_t *Xs = dtsignal_dft_direct(x_shifted, N);

    double max_err = 0.0;
    if (X && Xs) {
        double two_pi_over_N = -2.0 * M_PI / (double)N;
        for (int k = 0; k < N; k++) {
            double theta = two_pi_over_N * k * n0;
            double complex twiddle = cos(theta) + I * sin(theta);
            double complex lhs = Xs->data[k];
            double complex rhs = twiddle * X->data[k];
            double err = cabs(lhs - rhs);
            if (err > max_err) max_err = err;
        }
    }

    if (X) { free(X->data); free(X); }
    if (Xs) { free(Xs->data); free(Xs); }
    dtsignal_free_real(x_shifted);
    return max_err;
}

double dtsignal_dft_verify_freq_shift(const dtsignal_real_t *x, int k0) {
    /* Verify: DFT{W_N^{-k0*n} * x[n]} = X[((k-k0))_N]
     *
     * Multiplying x[n] by a complex exponential causes a circular
     * shift in the frequency domain. This is the basis of:
     * - Frequency-division multiplexing (shifting spectra apart)
     * - Single-sideband modulation
     * - Fractional-delay filters (via frequency-domain phase shift)
     *
     * Reference: Oppenheim & Schafer, Table 8.1, Property 4 */
    if (!x || x->length <= 0) return -1.0;
    int N = x->length;

    dtsignal_complex_t *x_mod = dtsignal_create_complex(N);
    if (!x_mod) return -1.0;

    double two_pi_over_N = 2.0 * M_PI / (double)N;
    for (int n = 0; n < N; n++) {
        double theta = two_pi_over_N * k0 * n;
        x_mod->data[n] = x->data[n] * (cos(theta) + I * sin(theta));
    }

    /* Compute DFTs */
    dtsignal_dft_result_t *X = dtsignal_dft_direct(x, N);

    /* DFT of modulated signal (complex input ? complex DFT) */
    double complex *X_mod_data = (double complex*)calloc((size_t)N,
                                                          sizeof(double complex));
    if (!X_mod_data || !X) {
        free(X_mod_data);
        if (X) { free(X->data); free(X); }
        dtsignal_free_complex(x_mod);
        return -1.0;
    }

    double neg_two_pi = -2.0 * M_PI / (double)N;
    for (int k = 0; k < N; k++) {
        double complex sum = 0.0;
        for (int n = 0; n < N; n++) {
            double theta = neg_two_pi * k * n;
            sum += x_mod->data[n] * (cos(theta) + I * sin(theta));
        }
        X_mod_data[k] = sum;
    }

    double max_err = 0.0;
    for (int k = 0; k < N; k++) {
        int shifted_k = (k - k0) % N;
        if (shifted_k < 0) shifted_k += N;
        double err = cabs(X_mod_data[k] - X->data[shifted_k]);
        if (err > max_err) max_err = err;
    }

    free(X_mod_data);
    free(X->data); free(X);
    dtsignal_free_complex(x_mod);
    return max_err;
}

double dtsignal_dft_verify_parseval(const dtsignal_real_t *x) {
    /* Verify Parseval''s theorem for the DFT:
     *
     * sum_{n=0}^{N-1} |x[n]|^2 = (1/N) * sum_{k=0}^{N-1} |X[k]|^2
     *
     * The DFT preserves signal energy (up to scaling factor 1/N).
     *
     * This is a discrete counterpart of Parseval''s theorem for the
     * continuous-time Fourier transform and follows from the unitary
     * nature of the normalized DFT matrix F_N/sqrt(N).
     *
     * Proof outline:
     *   sum |x[n]|^2 = (1/N) x^H F^H F x = (1/N) X^H X = (1/N) sum |X[k]|^2
     *   since F^H F = N*I (the DFT matrix columns are orthogonal).
     *
     * Returns relative energy error.
     * Reference: Oppenheim & Schafer, Eq. (8.33) */
    if (!x || x->length <= 0) return 0.0;

    double time_energy = dtsignal_energy(x);
    if (time_energy < 1e-15) return 0.0;

    int N = x->length;
    dtsignal_dft_result_t *X = dtsignal_dft_direct(x, N);
    if (!X) return -1.0;

    double freq_energy = 0.0;
    for (int k = 0; k < N; k++) {
        freq_energy += creal(X->data[k]) * creal(X->data[k])
                     + cimag(X->data[k]) * cimag(X->data[k]);
    }
    freq_energy /= (double)N;

    free(X->data); free(X);
    return fabs(time_energy - freq_energy) / time_energy;
}

double dtsignal_dft_verify_convolution_theorem(const dtsignal_real_t *x,
                                                const dtsignal_real_t *h) {
    /* Verify: DFT_N{x (N) h} = X[k] * H[k]
     *
     * where (N) denotes N-point circular convolution.
     *
     * The circular convolution theorem is the foundation for:
     * - FFT-based fast convolution (OLA, OLS methods)
     * - Frequency-domain filtering
     * - Efficient computation of long convolutions
     *
     * Returns maximum error between DFT of circular convolution
     * and element-wise product of DFTs.
     *
     * Reference: Oppenheim & Schafer, Table 8.2, Property 7 */
    if (!x || !h) return -1.0;
    int N = (x->length > h->length) ? x->length : h->length;
    if (N <= 0) return 0.0;

    /* Compute circular convolution */
    dtsignal_real_t *circ_conv = dtsignal_conv_circular(x, h, N);
    if (!circ_conv) return -1.0;

    /* DFT of circular convolution result */
    dtsignal_dft_result_t *Xc = dtsignal_dft_direct(circ_conv, N);
    /* DFTs of individual sequences */
    dtsignal_dft_result_t *X1 = dtsignal_dft_direct(x, N);
    dtsignal_dft_result_t *X2 = dtsignal_dft_direct(h, N);

    double max_err = 0.0;
    if (Xc && X1 && X2) {
        for (int k = 0; k < N; k++) {
            double complex prod = X1->data[k] * X2->data[k];
            double err = cabs(Xc->data[k] - prod);
            if (err > max_err) max_err = err;
        }
    }

    if (Xc) { free(Xc->data); free(Xc); }
    if (X1) { free(X1->data); free(X1); }
    if (X2) { free(X2->data); free(X2); }
    dtsignal_free_real(circ_conv);
    return max_err;
}

/* ============================================================================
 * L5: Spectral Analysis Tools
 * ============================================================================ */

dtsignal_real_t* dtsignal_window(dtsignal_window_type_t type, int N,
                                  double beta) {
    /* Generate an N-point window function.
     *
     * Window functions (tapers) are multiplied with the data sequence
     * before DFT computation to reduce spectral leakage.
     *
     * Formulas:
     *
     * Rectangular: w[n] = 1
     *   Simplest window ? equivalent to no windowing.
     *   Main lobe width: 4*pi/N, peak side lobe: -13.3 dB.
     *   Best frequency resolution, worst leakage.
     *
     * Hann (Hanning): w[n] = 0.5 * (1 - cos(2*pi*n/(N-1)))
     *   Main lobe: 8*pi/N, peak side lobe: -31.5 dB.
     *   Good general-purpose window, smooth taper to zero.
     *
     * Hamming: w[n] = 0.54 - 0.46*cos(2*pi*n/(N-1))
     *   Main lobe: 8*pi/N, peak side lobe: -42.7 dB.
     *   Optimized to minimize the first side lobe.
     *   Does NOT taper to zero at edges (0.08 at n=0, N-1).
     *
     * Blackman: w[n] = 0.42 - 0.5*cos(2*pi*n/(N-1))
     *                 + 0.08*cos(4*pi*n/(N-1))
     *   Main lobe: 12*pi/N, peak side lobe: -58.1 dB.
     *   Three-term cosine sum, excellent side-lobe suppression.
     *   Wider main lobe ? reduced frequency resolution.
     *
     * Bartlett (triangular): w[n] = 1 - |2n/(N-1) - 1|
     *   Main lobe: 8*pi/N, peak side lobe: -26.5 dB.
     *
     * Flat-top: w[n] = a0 - a1*cos(2*pi*n/(N-1)) + a2*cos(4*pi*n/(N-1))
     *                  - a3*cos(6*pi*n/(N-1)) + a4*cos(8*pi*n/(N-1))
     *   Maximally flat passband, used for calibration/amplitude accuracy.
     *
     * Kaiser: w[n] = I0(beta*sqrt(1-(2n/(N-1)-1)^2)) / I0(beta)
     *   Near-optimal: maximizes energy in main lobe for given side lobe level.
     *   beta = 0 ? Rectangular; beta ? 5 ? similar to Hamming;
     *   beta ? 8.6 ? similar to Blackman.
     *
     * Reference: Oppenheim & Schafer, Section 10.2, Table 10.1 */
    if (N <= 0) return NULL;
    dtsignal_real_t *w = dtsignal_create_real(N);
    if (!w) return NULL;

    double N_minus_1 = (double)(N - 1);
    if (N == 1) {
        w->data[0] = 1.0;
        return w;
    }

    switch (type) {
    case WINDOW_RECTANGULAR:
        for (int n = 0; n < N; n++) w->data[n] = 1.0;
        break;

    case WINDOW_HANN:
        for (int n = 0; n < N; n++) {
            w->data[n] = 0.5 * (1.0 - cos(2.0 * M_PI * n / N_minus_1));
        }
        break;

    case WINDOW_HAMMING:
        for (int n = 0; n < N; n++) {
            w->data[n] = 0.54 - 0.46 * cos(2.0 * M_PI * n / N_minus_1);
        }
        break;

    case WINDOW_BLACKMAN:
        for (int n = 0; n < N; n++) {
            w->data[n] = 0.42 - 0.5 * cos(2.0 * M_PI * n / N_minus_1)
                        + 0.08 * cos(4.0 * M_PI * n / N_minus_1);
        }
        break;

    case WINDOW_KAISER: {
        /* Compute I0(beta) using series expansion */
        double I0_beta = 1.0;
        {
            double term = 1.0;
            double beta_half = beta / 2.0;
            for (int k = 1; k < 50; k++) {
                term *= beta_half / (double)k;
                double add = term * term;
                I0_beta += add;
                if (add < 1e-15) break;
            }
        }
        for (int n = 0; n < N; n++) {
            double x = 2.0 * n / N_minus_1 - 1.0;  /* in [-1, 1] */
            double arg = beta * sqrt(1.0 - x * x);
            /* Compute I0(arg) */
            double I0_arg = 1.0;
            double term = 1.0;
            double arg_half = arg / 2.0;
            for (int k = 1; k < 50; k++) {
                term *= arg_half / (double)k;
                double add = term * term;
                I0_arg += add;
                if (add < 1e-15) break;
            }
            w->data[n] = I0_arg / I0_beta;
        }
        break;
    }

    case WINDOW_BARTLETT:
        for (int n = 0; n < N; n++) {
            w->data[n] = 1.0 - fabs(2.0 * n / N_minus_1 - 1.0);
        }
        break;

    case WINDOW_FLATTOP: {
        /* 5-term flat-top coefficients */
        const double a0 = 0.21557895, a1 = 0.41663158,
                     a2 = 0.277263158, a3 = 0.083578947, a4 = 0.006947368;
        for (int n = 0; n < N; n++) {
            double theta = 2.0 * M_PI * n / N_minus_1;
            w->data[n] = a0 - a1 * cos(theta) + a2 * cos(2.0 * theta)
                        - a3 * cos(3.0 * theta) + a4 * cos(4.0 * theta);
        }
        break;
    }

    default:
        for (int n = 0; n < N; n++) w->data[n] = 1.0;
        break;
    }

    return w;
}

int dtsignal_apply_window(dtsignal_real_t *x, const dtsignal_real_t *window) {
    /* Apply window: x_windowed[n] = w[n] * x[n] (in-place) */
    if (!x || !window) return DTSIGNAL_ERR_NULL;
    if (x->length != window->length) return DTSIGNAL_ERR_SHAPE;
    for (int n = 0; n < x->length; n++) {
        x->data[n] *= window->data[n];
    }
    return DTSIGNAL_OK;
}

double* dtsignal_magnitude_spectrum_db(const dtsignal_dft_result_t *X,
                                        bool normalize, double noise_floor_dB) {
    /* Compute magnitude spectrum in dB.
     * Normalized: max = 0 dB. Values below noise floor are clamped. */
    if (!X || X->N <= 0) return NULL;
    int N = X->N;
    double *mag_db = (double*)malloc((size_t)N * sizeof(double));
    if (!mag_db) return NULL;

    double max_mag = 0.0;
    /* First pass: compute linear magnitudes and find max */
    for (int k = 0; k < N; k++) {
        double mag = cabs(X->data[k]);
        if (mag > max_mag) max_mag = mag;
    }

    /* Second pass: convert to dB */
    for (int k = 0; k < N; k++) {
        double mag = cabs(X->data[k]);
        if (normalize && max_mag > 1e-15) {
            mag /= max_mag;
        }
        if (mag > 1e-15) {
            double db = 20.0 * log10(mag);
            if (db < noise_floor_dB) db = noise_floor_dB;
            mag_db[k] = db;
        } else {
            mag_db[k] = noise_floor_dB;
        }
    }
    return mag_db;
}

double* dtsignal_phase_spectrum(const dtsignal_dft_result_t *X, bool unwrap) {
    /* Compute phase spectrum: phase[k] = arg(X[k]).
     * Optional phase unwrapping to remove 2*pi jumps. */
    if (!X || X->N <= 0) return NULL;
    int N = X->N;
    double *phase = (double*)malloc((size_t)N * sizeof(double));
    if (!phase) return NULL;

    for (int k = 0; k < N; k++) {
        phase[k] = carg(X->data[k]);
    }

    if (unwrap && N > 1) {
        /* Phase unwrapping: add/subtract 2*pi to minimize jumps */
        for (int k = 1; k < N; k++) {
            double diff = phase[k] - phase[k - 1];
            while (diff > M_PI) {
                phase[k] -= 2.0 * M_PI;
                diff -= 2.0 * M_PI;
            }
            while (diff < -M_PI) {
                phase[k] += 2.0 * M_PI;
                diff += 2.0 * M_PI;
            }
        }
    }
    return phase;
}

double dtsignal_spectral_leakage(const dtsignal_real_t *x,
                                  const dtsignal_real_t *window) {
    /* Quantify spectral leakage: ratio of side-lobe energy to
     * main-lobe energy in the DFT of a windowed sinusoid.
     *
     * For a pure sinusoid at frequency f0 = k0*fs/N (on-bin):
     *   Main lobe: bin k0
     *   Side lobes: all other bins
     *
     * Leakage ratio = sum_{k != k0} |X[k]|^2 / |X[k0]|^2
     *
     * Lower leakage = better window (at cost of wider main lobe).
     * This metric is the basis for window selection in spectral analysis. */
    if (!x || x->length <= 0) return 0.0;

    int N = x->length;

    /* Apply window if provided */
    dtsignal_real_t *x_work = dtsignal_copy_real(x);
    if (!x_work) return 0.0;

    if (window) {
        dtsignal_apply_window(x_work, window);
    }

    /* Compute DFT */
    dtsignal_dft_result_t *X = dtsignal_dft_direct(x_work, N);
    dtsignal_free_real(x_work);
    if (!X) return 0.0;

    /* Find peak bin */
    int peak_bin = 0;
    double peak_mag = 0.0;
    for (int k = 0; k <= N / 2; k++) {
        double mag = cabs(X->data[k]);
        if (mag > peak_mag) {
            peak_mag = mag;
            peak_bin = k;
        }
    }

    if (peak_mag < 1e-15) {
        free(X->data); free(X);
        return 0.0;
    }

    /* Compute leakage energy (sum of all non-peak bins) */
    double main_lobe_energy = peak_mag * peak_mag;
    double side_lobe_energy = 0.0;
    for (int k = 0; k <= N / 2; k++) {
        if (k != peak_bin) {
            double mag = cabs(X->data[k]);
            side_lobe_energy += mag * mag;
        }
    }

    free(X->data); free(X);
    if (main_lobe_energy < 1e-15) return 1e10;
    return side_lobe_energy / main_lobe_energy;
}

dtsignal_real_t* dtsignal_zero_pad(const dtsignal_real_t *x, int new_len) {
    /* Zero-pad sequence to length new_len.
     *
     * Zero-padding adds zeros to the end of the sequence before DFT.
     * This interpolates the DTFT (more frequency samples) without
     * changing the underlying continuous spectrum.
     *
     * Important: zero-padding does NOT increase frequency RESOLUTION.
     * Resolution is fundamentally limited by the data length:
     *   Delta_f = fs / N_original
     *
     * Zero-padding to M > N provides an M-point sampling of the same
     * DTFT, revealing finer detail of the spectral envelope but not
     * resolving two closely-spaced sinusoids better than 1/N_original.
     *
     * To increase resolution: acquire more data (longer observation).
     * To improve spectral display: zero-pad (interpolate DTFT). */
    if (!x || new_len < x->length) return NULL;
    dtsignal_real_t *padded = dtsignal_create_real(new_len);
    if (!padded) return NULL;
    memcpy(padded->data, x->data, (size_t)x->length * sizeof(double));
    /* rest already zero from calloc */
    return padded;
}

double complex dtsignal_goertzel(const dtsignal_real_t *x, int k) {
    /* Goertzel algorithm: efficient computation of a single DFT bin.
     *
     * Computes X[k] = sum x[n] * W_N^{k*n} using a second-order
     * IIR resonator tuned to frequency 2*pi*k/N.
     *
     * Recurrence (for n = 0..N-1):
     *   s[n] = 2*cos(2*pi*k/N) * s[n-1] - s[n-2] + x[n]
     *   with s[-1] = s[-2] = 0
     *
     * After N iterations:
     *   X[k] = s[N-1] - W_N^k * s[N-2]
     *
     * where W_N^k = e^{-j*2*pi*k/N}
     *
     * Complexity: O(N) per bin, using only 2 real multiplies per sample
     * (vs. 4 real multiplies + 2 additions for direct DFT).
     *
     * Goertzel is the algorithm of choice for:
     * - DTMF (touch-tone) decoding: detect 8 specific frequencies
     * - Any application needing a few specific frequency bins
     *
     * For all N bins, Goertzel is O(N^2) ? same as direct DFT.
     * For few bins (K << N), Goertzel is O(K*N) ? far more efficient.
     *
     * Reference: Oppenheim & Schafer, Section 9.1, Eq. (9.5)-(9.10) */
    if (!x || k < 0 || k >= x->length) return 0.0;

    int N = x->length;
    double omega = 2.0 * M_PI * k / (double)N;
    double coeff = 2.0 * cos(omega);
    double s0 = 0.0, s1 = 0.0, s2 = 0.0;

    for (int n = 0; n < N; n++) {
        s0 = coeff * s1 - s2 + x->data[n];
        s2 = s1;
        s1 = s0;
    }

    /* One more iteration with x[N] = 0:
     * X[k] = v_k[N] - W_N^k * v_k[N-1]
     * where v_k[N] = 2*cos(omega)*v_k[N-1] - v_k[N-2]
     * Reference: Proakis & Manolakis, Eq. (7.3.8-7.3.9) */
    double vN = coeff * s1 - s2;  /* v_k[N] with x[N]=0 */
    double complex Wk = cos(omega) - I * sin(omega);  /* W_N^k = e^{-j*omega} */
    return vN - Wk * s1;
}

double* dtsignal_dft_frequencies(int N, double fs) {
    /* Compute frequency axis: f[k] = k * fs / N */
    if (N <= 0) return NULL;
    double *freqs = (double*)malloc((size_t)N * sizeof(double));
    if (!freqs) return NULL;
    for (int k = 0; k < N; k++) {
        freqs[k] = (double)k * fs / (double)N;
    }
    return freqs;
}

int dtsignal_find_spectral_peaks(const dtsignal_dft_result_t *X,
                                  double threshold,
                                  int *peak_bins, int max_peaks) {
    /* Find local maxima in the magnitude spectrum.
     *
     * Peak criterion: |X[k]| > |X[k-1]| AND |X[k]| >= |X[k+1]|
     *                 AND |X[k]| > threshold
     *
     * For real signals, only search bins 1..N/2-1
     * (DC and Nyquist are special and not treated as peaks).
     *
     * Returns number of peaks found (<= max_peaks). */
    if (!X || !peak_bins || max_peaks <= 0) return 0;

    int N = X->N;
    int search_end = N / 2;  /* for real signals, unique bins */
    if (search_end < 3) return 0;

    int num_peaks = 0;
    for (int k = 1; k < search_end - 1 && num_peaks < max_peaks; k++) {
        double mag_prev = cabs(X->data[k - 1]);
        double mag_curr = cabs(X->data[k]);
        double mag_next = cabs(X->data[k + 1]);

        if (mag_curr > threshold && mag_curr > mag_prev
            && mag_curr >= mag_next) {
            peak_bins[num_peaks] = k;
            num_peaks++;
        }
    }
    return num_peaks;
}
