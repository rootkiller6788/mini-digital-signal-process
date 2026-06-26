/**
 * @file dtsignal_convolution.c
 * @brief Convolution, Correlation, and Deconvolution ? Implementation
 *
 * Reference: Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed, Ch. 2
 *            Proakis & Manolakis, "Digital Signal Processing", 4th ed, Ch. 2
 *
 * Convolution is the fundamental LTI system operation:
 *   y[n] = x[n] * h[n] = sum_{k=-inf}^{inf} x[k] * h[n-k]
 *
 * This module implements linear and circular convolution via direct methods,
 * block-based overlap-add/save algorithms, correlation analysis,
 * and theorem verification.
 */

#include "dtsignal_convolution.h"
#include "dtsignal_sequence.h"
#include "dtsignal_transform.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * L5: Linear Convolution (Direct Method)
 * ============================================================================ */

dtsignal_conv_result_t* dtsignal_conv_linear(const dtsignal_real_t *x,
                                              const dtsignal_real_t *h) {
    /* Compute y[n] = x[n] * h[n] via direct summation.
     *
     * y[n] = sum_{k=0}^{min(n, Nh-1)} x[k] * h[n-k]
     *
     * for n = 0..Nx+Nh-2. Result length = Nx + Nh - 1.
     *
     * Boundary handling: x[k]=0 for k<0 or k>=Nx (zero-padding).
     *                      h[n-k]=0 for n-k<0 or n-k>=Nh.
     *
     * The convolution sum is the defining input-output relationship
     * for any LTI system. The double-loop implementation is O(Nx*Nh)
     * and is the reference standard for correctness.
     *
     * Convolution Theorem (frequency domain):
     *   DTFT{x*h} = DTFT{x} * DTFT{h}
     *   (convolution in time = multiplication in frequency)
     *
     * Reference: Oppenheim & Schafer, Eq. (2.39), Table 2.1 */
    if (!x || !h) return NULL;

    int result_len = x->length + h->length - 1;
    dtsignal_conv_result_t *result =
        (dtsignal_conv_result_t*)malloc(sizeof(dtsignal_conv_result_t));
    if (!result) return NULL;

    result->data = (double*)calloc((size_t)result_len, sizeof(double));
    if (!result->data) {
        free(result);
        return NULL;
    }
    result->length = result_len;

    for (int n = 0; n < result_len; n++) {
        double sum = 0.0;
        int k_start = (n >= h->length) ? (n - h->length + 1) : 0;
        int k_end   = (n < x->length) ? n : (x->length - 1);
        for (int k = k_start; k <= k_end; k++) {
            sum += x->data[k] * h->data[n - k];
        }
        result->data[n] = sum;
    }
    return result;
}

dtsignal_complex_t* dtsignal_conv_linear_complex(
    const dtsignal_complex_t *x, const dtsignal_complex_t *h) {
    /* Linear convolution for complex-valued sequences.
     * Same formula as real convolution, operating on complex numbers.
     * O(Nx * Nh) complexity.
     *
     * Complex convolution is essential for:
     * - Complex baseband signal processing
     * - Analytic signal filtering
     * - IQ modulation/demodulation analysis */
    if (!x || !h) return NULL;
    int result_len = x->length + h->length - 1;
    dtsignal_complex_t *result = dtsignal_create_complex(result_len);
    if (!result) return NULL;

    for (int n = 0; n < result_len; n++) {
        double complex sum = 0.0;
        int k_start = (n >= h->length) ? (n - h->length + 1) : 0;
        int k_end   = (n < x->length) ? n : (x->length - 1);
        for (int k = k_start; k <= k_end; k++) {
            sum += x->data[k] * h->data[n - k];
        }
        result->data[n] = sum;
    }
    return result;
}

/* ============================================================================
 * L5: Circular Convolution
 * ============================================================================ */

dtsignal_real_t* dtsignal_conv_circular(const dtsignal_real_t *x,
                                         const dtsignal_real_t *h, int N) {
    /* Compute N-point circular convolution:
     *
     * y[n] = sum_{k=0}^{N-1} x[k mod Nx] * h[(n-k) mod N]
     *
     * where x is implicitly zero-padded or periodically extended to length N.
     *
     * Circular convolution emerges naturally from the DFT multiplication property:
     *   DFT_N{x (N) h}[k] = X[k] * H[k]
     *
     * This is the foundation for FFT-based fast convolution.
     * Linear convolution can be performed via circular convolution
     * with zero-padding to length >= Nx+Nh-1.
     *
     * Complexity: O(N^2) direct, or O(N log N) via FFT.
     *
     * Reference: Oppenheim & Schafer, Section 8.7, Eq. (8.64) */
    if (!x || !h || N <= 0) return NULL;
    dtsignal_real_t *y = dtsignal_create_real(N);
    if (!y) return NULL;

    for (int n = 0; n < N; n++) {
        double sum = 0.0;
        for (int k = 0; k < N; k++) {
            int idx = (n - k) % N;
            if (idx < 0) idx += N;
            double x_k = (k < x->length) ? x->data[k] : 0.0;
            double h_idx = (idx < h->length) ? h->data[idx] : 0.0;
            sum += x_k * h_idx;
        }
        y->data[n] = sum;
    }
    return y;
}

dtsignal_conv_result_t* dtsignal_conv_linear_via_circular(
    const dtsignal_real_t *x, const dtsignal_real_t *h) {
    /* Compute linear convolution using circular convolution with zero-padding.
     *
     * Pad both sequences to length L = Nx + Nh - 1.
     * L-point circular convolution of the padded sequences yields
     * the linear convolution result.
     *
     * This demonstrates the fundamental equivalence:
     *   Linear convolution = zero-padded circular convolution
     *
     * This is the key insight enabling FFT-based fast convolution:
     * - Zero-pad to length L
     * - FFT both sequences
     * - Multiply pointwise
     * - IFFT
     * Achieves O(L log L) instead of O(Nx*Nh).
     *
     * Reference: Oppenheim & Schafer, Section 8.7.3 */
    if (!x || !h) return NULL;
    int L = x->length + h->length - 1;
    dtsignal_real_t *circ_result = dtsignal_conv_circular(x, h, L);
    if (!circ_result) return NULL;

    dtsignal_conv_result_t *result =
        (dtsignal_conv_result_t*)malloc(sizeof(dtsignal_conv_result_t));
    if (!result) {
        dtsignal_free_real(circ_result);
        return NULL;
    }
    result->data = circ_result->data;
    result->length = L;
    free(circ_result);  /* free struct but keep data */
    return result;
}

/* ============================================================================
 * L5: Fast Convolution via Block Processing
 * ============================================================================ */

dtsignal_conv_result_t* dtsignal_conv_overlap_add(const dtsignal_real_t *x,
                                                   const dtsignal_real_t *h,
                                                   int L) {
    /* Overlap-Add (OLA) method for convolving a long sequence x with
     * a short filter h using block processing.
     *
     * Algorithm:
     * 1. Partition x into non-overlapping blocks of length L.
     * 2. For each block x_m, compute y_m = x_m * h (linear convolution).
     *    Each y_m has length L + Nh - 1.
     * 3. Sum overlapping sections of consecutive y_m blocks:
     *    Overlap region for blocks m and m+1 is Nh-1 samples.
     *
     * Total complexity: O(Nx * Nh) ? same as direct, but enables
     * streaming for real-time processing and FFT acceleration
     * within each block.
     *
     * Reference: Oppenheim & Schafer, Section 8.7.4 */
    if (!x || !h || L < 1) return NULL;
    int Nx = x->length, Nh = h->length;
    int result_len = Nx + Nh - 1;

    dtsignal_conv_result_t *result =
        (dtsignal_conv_result_t*)malloc(sizeof(dtsignal_conv_result_t));
    if (!result) return NULL;
    result->data = (double*)calloc((size_t)result_len, sizeof(double));
    if (!result->data) {
        free(result);
        return NULL;
    }
    result->length = result_len;

    int block_start = 0;
    while (block_start < Nx) {
        int block_len = (block_start + L <= Nx) ? L : (Nx - block_start);

        /* Extract block x_m */
        dtsignal_real_t x_block;
        x_block.data = x->data + block_start;
        x_block.length = block_len;

        /* Convolve block with h */
        dtsignal_conv_result_t *y_m = dtsignal_conv_linear(&x_block, h);
        if (!y_m) {
            free(result->data);
            free(result);
            return NULL;
        }

        /* Add y_m to result with overlap */
        int out_start = block_start;
        for (int i = 0; i < y_m->length; i++) {
            if (out_start + i < result_len) {
                result->data[out_start + i] += y_m->data[i];
            }
        }

        free(y_m->data);
        free(y_m);
        block_start += L;
    }
    return result;
}

dtsignal_conv_result_t* dtsignal_conv_overlap_save(const dtsignal_real_t *x,
                                                    const dtsignal_real_t *h,
                                                    int N) {
    /* Overlap-Save (OLS) method for block-based convolution.
     *
     * Algorithm:
     * 1. Choose FFT block size N > Nh (filter length).
     * 2. Partition x into overlapping blocks of length N,
     *    with overlap of Nh-1 samples between consecutive blocks.
     * 3. For each block: compute N-point circular convolution with h.
     * 4. Discard the first Nh-1 output samples (they are aliased/corrupted).
     * 5. Concatenate the remaining N-Nh+1 valid samples.
     *
     * This method is preferred over OLA when using FFT because
     * it avoids the accumulation roundoff errors of OLA and
     * is more efficient when N is a power of two.
     *
     * Reference: Oppenheim & Schafer, Section 8.7.4, Fig. 8.28 */
    if (!x || !h || N <= h->length) return NULL;
    int Nx = x->length, Nh = h->length;
    int valid_per_block = N - Nh + 1;
    int num_blocks = (Nx + Nh - 2) / valid_per_block + 1;
    int result_len = Nx + Nh - 1;

    dtsignal_conv_result_t *result =
        (dtsignal_conv_result_t*)malloc(sizeof(dtsignal_conv_result_t));
    if (!result) return NULL;
    result->data = (double*)calloc((size_t)result_len, sizeof(double));
    if (!result->data) {
        free(result);
        return NULL;
    }
    result->length = result_len;

    /* Prepare zero-padded block */
    double *block = (double*)calloc((size_t)N, sizeof(double));
    if (!block) {
        free(result->data);
        free(result);
        return NULL;
    }

    for (int blk = 0; blk < num_blocks; blk++) {
        int block_start = blk * valid_per_block;
        /* Fill block with overlap */
        for (int i = 0; i < N; i++) {
            int src_idx = block_start + i - (Nh - 1);
            block[i] = (src_idx >= 0 && src_idx < Nx) ? x->data[src_idx] : 0.0;
        }

        /* Circular convolution of block with h */
        dtsignal_real_t block_sig = {block, N};
        dtsignal_real_t *circ_y = dtsignal_conv_circular(&block_sig, h, N);
        if (!circ_y) continue;

        /* Save only valid samples (skip first Nh-1) */
        for (int i = Nh - 1; i < N; i++) {
            int out_idx = block_start + i - (Nh - 1);
            if (out_idx < result_len) {
                result->data[out_idx] = circ_y->data[i];
            }
        }
        dtsignal_free_real(circ_y);

        if (block_start + valid_per_block >= Nx + Nh - 1) break;
    }
    free(block);
    return result;
}

/* ============================================================================
 * L5: Correlation
 * ============================================================================ */

dtsignal_real_t* dtsignal_cross_correlation(const dtsignal_real_t *x,
                                             const dtsignal_real_t *y,
                                             int *lags) {
    /* Cross-correlation: r_xy[l] = sum_n x[n] * y[n+l]
     *
     * For finite sequences of length Nx, Ny:
     *   r_xy[l] = sum_{n=max(0,-l)}^{min(Nx-1, Ny-1-l)} x[n] * y[n+l]
     *
     * The lag l ranges from -(Ny-1) to +(Nx-1).
     * Output array is indexed such that result[lag + (Ny-1)] = r_xy[lag].
     *
     * Applications:
     * - Time-delay estimation (find lag of peak correlation)
     * - Pattern matching / template matching
     * - Radar/sonar: matched filter detection
     * - GPS: code-phase acquisition (correlate received with replica)
     *
     * Cross-correlation and convolution relationship:
     *   r_xy[l] = x[-l] * y[l] (correlation = convolution with time-reversed x)
     *
     * Complexity: O(Nx * Ny)
     * Reference: Oppenheim & Schafer, Section 2.9.1 */
    if (!x || !y) return NULL;
    int Nx = x->length, Ny = y->length;
    int total_lags = Nx + Ny - 1;
    if (lags) *lags = total_lags;

    dtsignal_real_t *r = dtsignal_create_real(total_lags);
    if (!r) return NULL;

    for (int lag = -(Ny - 1); lag <= (Nx - 1); lag++) {
        double sum = 0.0;
        int n_start = (lag < 0) ? -lag : 0;
        int n_end   = Nx - 1;
        if (Ny - 1 - lag < n_end) n_end = Ny - 1 - lag;
        if (n_end < 0) n_end = -1;

        for (int n = n_start; n <= n_end && n < Nx; n++) {
            int y_idx = n + lag;
            if (y_idx >= 0 && y_idx < Ny) {
                sum += x->data[n] * y->data[y_idx];
            }
        }
        r->data[lag + (Ny - 1)] = sum;
    }
    return r;
}

dtsignal_real_t* dtsignal_auto_correlation(const dtsignal_real_t *x,
                                            int max_lag) {
    /* Auto-correlation: r_xx[l] = sum_n x[n] * x[n+l]
     *
     * Properties of auto-correlation for real sequences:
     * 1. Even symmetry: r_xx[-l] = r_xx[l]
     * 2. Maximum at zero lag: r_xx[0] >= |r_xx[l]| for all l
     * 3. r_xx[0] = sum x[n]^2 = energy of the signal
     *
     * Wiener-Khinchin Theorem:
     *   The power spectral density S_xx(omega) is the DTFT of r_xx[l]:
     *     S_xx(e^{j*omega}) = sum_{l=-inf}^{inf} r_xx[l] * e^{-j*omega*l}
     *
     * Auto-correlation is fundamental for:
     * - Period detection (peaks at multiples of period)
     * - Linear predictive coding (LPC) in speech processing
     * - PSD estimation (correlogram method)
     *
     * Complexity: O(Nx * max_lag)
     * Reference: Oppenheim & Schafer, Section 2.9.2 */
    if (!x || max_lag < 0) return NULL;
    int Nx = x->length;
    int effective_lag = (max_lag < Nx) ? max_lag : (Nx - 1);
    int result_len = 2 * effective_lag + 1;

    dtsignal_real_t *r = dtsignal_create_real(result_len);
    if (!r) return NULL;

    for (int lag = -effective_lag; lag <= effective_lag; lag++) {
        double sum = 0.0;
        int n_start = (lag < 0) ? -lag : 0;
        int n_end = Nx - 1;
        if (Nx - 1 - lag < n_end) n_end = Nx - 1 - lag;
        if (n_end < 0) n_end = -1;

        for (int n = n_start; n <= n_end && n < Nx; n++) {
            sum += x->data[n] * x->data[n + lag];
        }
        r->data[lag + effective_lag] = sum;
    }
    return r;
}

double dtsignal_correlation_coefficient(const dtsignal_real_t *x,
                                         const dtsignal_real_t *y, int lag) {
    /* Normalized cross-correlation coefficient:
     *
     * rho_xy[l] = r_xy[l] / sqrt(r_xx[0] * r_yy[0])
     *
     * Bounded in [-1, 1] by Cauchy-Schwarz inequality:
     *   |sum x[n]y[n+l]|^2 <= (sum x[n]^2) * (sum y[n]^2)
     *
     * rho = +1: perfect positive correlation
     * rho = -1: perfect negative correlation
     * rho =  0: uncorrelated
     *
     * This is the Pearson correlation coefficient adapted for
     * finite sequences with a relative lag. */
    if (!x || !y) return 0.0;
    double ex = dtsignal_energy(x);
    double ey = dtsignal_energy(y);
    if (ex < 1e-15 || ey < 1e-15) return 0.0;

    /* Compute r_xy[lag] */
    double r_xy = 0.0;
    int Nx = x->length, Ny = y->length;
    for (int n = 0; n < Nx; n++) {
        int y_idx = n + lag;
        if (y_idx >= 0 && y_idx < Ny) {
            r_xy += x->data[n] * y->data[y_idx];
        }
    }
    return r_xy / sqrt(ex * ey);
}

/* ============================================================================
 * L4: Convolution Theorem Verification
 * ============================================================================ */

double dtsignal_verify_convolution_theorem(const dtsignal_real_t *x,
                                            const dtsignal_real_t *h) {
    /* Verify: DTFT{x * h} = DTFT{x} * DTFT{h}
     *
     * Computes the DTFT of the convolution result and compares it
     * to the pointwise product of individual DTFTs at N equally-spaced
     * frequency points (omega_k = 2*pi*k/N).
     *
     * The convolution theorem is the single most important property
     * linking time and frequency domains, enabling FFT-based fast
     * convolution and frequency-domain filtering.
     *
     * Returns maximum absolute difference across frequency.
     *
     * Reference: Oppenheim & Schafer, Table 2.2, Property 7 */
    if (!x || !h) return -1.0;

    dtsignal_conv_result_t *y = dtsignal_conv_linear(x, h);
    if (!y) return -1.0;

    int N = (y->length > 512) ? 512 : y->length;
    double max_err = 0.0;

    for (int k = 0; k < N; k++) {
        double omega = 2.0 * M_PI * k / (double)N;
        double complex Xw = dtsignal_dtft_eval(x, omega);
        double complex Hw = dtsignal_dtft_eval(h, omega);
        double complex Yw;

        /* Compute DTFT of convolution result */
        dtsignal_real_t y_seq = {y->data, y->length};
        Yw = dtsignal_dtft_eval(&y_seq, omega);

        double complex product = Xw * Hw;
        double err = cabs(Yw - product);
        if (err > max_err) max_err = err;
    }

    free(y->data);
    free(y);
    return max_err;
}

double dtsignal_verify_convolution_commutative(const dtsignal_real_t *x,
                                                const dtsignal_real_t *h) {
    /* Verify commutativity: x * h = h * x
     *
     * Convolution is commutative because:
     *   y[n] = sum x[k]*h[n-k] = sum h[k]*x[n-k] (substitute m=n-k)
     *
     * Returns maximum absolute difference between the two results. */
    if (!x || !h) return -1.0;

    dtsignal_conv_result_t *y1 = dtsignal_conv_linear(x, h);
    dtsignal_conv_result_t *y2 = dtsignal_conv_linear(h, x);
    if (!y1 || !y2) {
        if (y1) { free(y1->data); free(y1); }
        if (y2) { free(y2->data); free(y2); }
        return -1.0;
    }

    double max_err = 0.0;
    int L = y1->length;
    for (int n = 0; n < L; n++) {
        double err = fabs(y1->data[n] - y2->data[n]);
        if (err > max_err) max_err = err;
    }

    free(y1->data); free(y1);
    free(y2->data); free(y2);
    return max_err;
}

/* ============================================================================
 * L5: Deconvolution
 * ============================================================================ */

dtsignal_real_t* dtsignal_deconvolution(const dtsignal_real_t *y,
                                         const dtsignal_real_t *h,
                                         double epsilon) {
    /* Estimate input x given output y = x * h.
     *
     * Frequency-domain deconvolution (inverse filtering):
     *   X(e^{j*omega}) = Y(e^{j*omega}) / H(e^{j*omega})
     *
     * To avoid division by zero when |H(omega)| is small, we use
     * Tikhonov regularization (Wiener-like):
     *
     *   X_est(e^{j*omega}) = Y(e^{j*omega}) * conj(H(e^{j*omega}))
     *                       / (|H(e^{j*omega})|^2 + epsilon^2)
     *
     * This minimizes ||y - x*h||^2 + epsilon^2*||x||^2 (regularized LS).
     *
     * When epsilon ? 0: perfect inverse (but noise amplification at nulls)
     * When epsilon ? large: output tends to zero (over-regularized)
     *
     * The result is inverse-DFT'd back to time domain.
     *
     * Complexity: O(N^2) for DFT + O(N) for division + O(N^2) for IDFT.
     * Reference: Proakis & Manolakis, Section 5.5 (channel equalization) */
    if (!y || !h || y->length < h->length) return NULL;

    int N = y->length - h->length + 1;
    if (N <= 0) return NULL;

    dtsignal_real_t *x_est = dtsignal_create_real(N);
    if (!x_est) return NULL;

    /* Frequency-domain deconvolution via DFT */
    int fft_len = y->length;
    double complex *Y_freq = (double complex*)calloc((size_t)fft_len,
                                                      sizeof(double complex));
    double complex *H_freq = (double complex*)calloc((size_t)fft_len,
                                                      sizeof(double complex));
    double complex *X_freq = (double complex*)calloc((size_t)fft_len,
                                                      sizeof(double complex));
    if (!Y_freq || !H_freq || !X_freq) {
        free(Y_freq); free(H_freq); free(X_freq);
        dtsignal_free_real(x_est);
        return NULL;
    }

    /* Compute DFTs */
    for (int k = 0; k < fft_len; k++) {
        double omega = 2.0 * M_PI * k / (double)fft_len;
        Y_freq[k] = dtsignal_dtft_eval(y, omega);
        H_freq[k] = dtsignal_dtft_eval(h, omega);
    }

    /* Regularized division */
    double eps_sq = epsilon * epsilon;
    for (int k = 0; k < fft_len; k++) {
        double H_mag_sq = creal(H_freq[k]) * creal(H_freq[k])
                        + cimag(H_freq[k]) * cimag(H_freq[k]);
        if (H_mag_sq < eps_sq && epsilon < 1e-10) {
            /* Near-zero: skip this frequency */
            X_freq[k] = 0.0;
        } else {
            /* X = Y * conj(H) / (|H|^2 + epsilon^2) */
            X_freq[k] = Y_freq[k] * conj(H_freq[k]) / (H_mag_sq + eps_sq);
        }
    }

    /* Inverse DFT to get time-domain estimate */
    for (int n = 0; n < N; n++) {
        double complex sum = 0.0;
        for (int k = 0; k < fft_len; k++) {
            double theta = 2.0 * M_PI * k * n / (double)fft_len;
            sum += X_freq[k] * (cos(theta) + I * sin(theta));
        }
        x_est->data[n] = creal(sum) / (double)fft_len;
    }

    free(Y_freq); free(H_freq); free(X_freq);
    return x_est;
}
