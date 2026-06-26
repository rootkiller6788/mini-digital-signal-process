/**
 * @file fft_convolution.c
 * @brief Fast convolution via FFT: linear convolution, overlap-add, overlap-save
 *
 * Reference: Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed, Ch. 8.
 *            Stockham, T.G. (1966), "High-speed convolution and correlation",
 *            Proc. AFIPS Spring Joint Computer Conference.
 *
 * Convolution Theorem: y[n] = x[n] * h[n]  <=>  Y[k] = X[k] . H[k]
 *
 * Linear convolution of length-L x and length-M h produces length L+M-1 output.
 * Using FFT:
 *   1. Zero-pad both to N >= L+M-1 (N next power of 2)
 *   2. X = FFT(x_pad), H = FFT(h_pad)
 *   3. Y = X .* H (element-wise multiply)
 *   4. y = IFFT(Y), take first L+M-1 samples
 */
#include "fft_core.h"
#include "fft_radix2.h"
#include "fft_convolution.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ============================================================================
 * FFT-based Linear Convolution (Single Block)
 * ============================================================================ */

int fft_linear_convolution(const fft_complex_t *x, size_t L,
                            const fft_complex_t *h, size_t M,
                            fft_complex_t *y)
{
    if (!x || !h || !y || L == 0 || M == 0) return -1;

    size_t out_len = L + M - 1;
    size_t fft_N = fft_next_power_of_two(out_len);

    /* Allocate zero-padded arrays */
    fft_complex_t *X = (fft_complex_t *)calloc(fft_N, sizeof(fft_complex_t));
    fft_complex_t *H = (fft_complex_t *)calloc(fft_N, sizeof(fft_complex_t));
    if (!X || !H) {
        free(X); free(H);
        return -1;
    }

    /* Copy and zero-pad */
    memcpy(X, x, L * sizeof(fft_complex_t));
    memcpy(H, h, M * sizeof(fft_complex_t));

    /* Forward FFT */
    fft_radix2_dit(X, fft_N, FFT_FORWARD);
    fft_radix2_dit(H, fft_N, FFT_FORWARD);

    /* Frequency-domain multiply */
    for (size_t k = 0; k < fft_N; k++) {
        X[k] = fft_complex_mul(X[k], H[k]);
    }

    /* Inverse FFT */
    fft_radix2_dit(X, fft_N, FFT_INVERSE);
    fft_scale_inverse(X, fft_N);

    /* Copy output (first L+M-1 samples) */
    memcpy(y, X, out_len * sizeof(fft_complex_t));

    free(X); free(H);
    return 0;
}

int fft_linear_convolution_real(const double *x, size_t L,
                                 const double *h, size_t M,
                                 double *y)
{
    if (!x || !h || !y || L == 0 || M == 0) return -1;

    /* Convert to complex, compute, convert back */
    fft_complex_t *cx = (fft_complex_t *)malloc(L * sizeof(fft_complex_t));
    fft_complex_t *ch = (fft_complex_t *)malloc(M * sizeof(fft_complex_t));
    size_t out_len = L + M - 1;
    fft_complex_t *cy = (fft_complex_t *)malloc(out_len * sizeof(fft_complex_t));

    if (!cx || !ch || !cy) {
        free(cx); free(ch); free(cy);
        return -1;
    }

    for (size_t i = 0; i < L; i++) cx[i] = fft_complex_make(x[i], 0.0);
    for (size_t i = 0; i < M; i++) ch[i] = fft_complex_make(h[i], 0.0);

    int ret = fft_linear_convolution(cx, L, ch, M, cy);
    if (ret != 0) {
        free(cx); free(ch); free(cy);
        return ret;
    }

    /* Imaginary parts should be ~0; take real part */
    for (size_t i = 0; i < out_len; i++) {
        y[i] = cy[i].re;
    }

    free(cx); free(ch); free(cy);
    return 0;
}

/* ============================================================================
 * Overlap-Add Method
 * ============================================================================ */

int fft_overlap_add(const double *x, size_t L,
                     const double *h, size_t M,
                     size_t block_size, double *y)
{
    if (!x || !h || !y || L == 0 || M == 0 || block_size == 0) return -1;
    if (block_size < M) block_size = M; /* Block must be >= filter length */

    size_t fft_N = fft_next_power_of_two(block_size + M - 1);
    size_t out_len = L + M - 1;

    /* Precompute H = FFT(h_pad) */
    fft_complex_t *H = (fft_complex_t *)calloc(fft_N, sizeof(fft_complex_t));
    fft_complex_t *X_block = (fft_complex_t *)calloc(fft_N, sizeof(fft_complex_t));
    fft_complex_t *Y_block = (fft_complex_t *)calloc(fft_N, sizeof(fft_complex_t));
    double *y_temp = (double *)calloc(out_len, sizeof(double));
    if (!H || !X_block || !Y_block || !y_temp) {
        free(H); free(X_block); free(Y_block); free(y_temp);
        return -1;
    }

    /* Precompute H = FFT(h_padded) */
    for (size_t i = 0; i < M; i++) {
        H[i] = fft_complex_make(h[i], 0.0);
    }
    fft_radix2_dit(H, fft_N, FFT_FORWARD);

    /* Process each block */
    for (size_t block_start = 0; block_start < L; block_start += block_size) {
        /* Load current block, zero-padded */
        memset(X_block, 0, fft_N * sizeof(fft_complex_t));
        size_t block_len = block_size;
        if (block_start + block_len > L) block_len = L - block_start;

        for (size_t i = 0; i < block_len; i++) {
            X_block[i] = fft_complex_make(x[block_start + i], 0.0);
        }

        /* FFT of block */
        fft_radix2_dit(X_block, fft_N, FFT_FORWARD);

        /* Multiply in frequency domain */
        for (size_t k = 0; k < fft_N; k++) {
            Y_block[k] = fft_complex_mul(X_block[k], H[k]);
        }

        /* IFFT */
        fft_radix2_dit(Y_block, fft_N, FFT_INVERSE);
        fft_scale_inverse(Y_block, fft_N);

        /* Overlap-Add: add to output buffer */
        for (size_t i = 0; i < fft_N; i++) {
            size_t out_idx = block_start + i;
            if (out_idx < out_len) {
                y_temp[out_idx] += Y_block[i].re;
            }
        }
    }

    /* Copy result */
    memcpy(y, y_temp, out_len * sizeof(double));

    free(H); free(X_block); free(Y_block); free(y_temp);
    return 0;
}

/* ============================================================================
 * Overlap-Save Method
 * ============================================================================ */

int fft_overlap_save(const double *x, size_t L,
                      const double *h, size_t M,
                      size_t fft_size, double *y)
{
    if (!x || !h || !y || L == 0 || M == 0) return -1;
    if (!fft_is_power_of_two(fft_size)) return -1;
    if (fft_size <= M) return -1;

    size_t out_len = L + M - 1;
    size_t overlap = M - 1;
    size_t step = fft_size - overlap; /* new samples per block */

    /* Precompute H = FFT(h_pad) */
    fft_complex_t *H = (fft_complex_t *)calloc(fft_size, sizeof(fft_complex_t));
    fft_complex_t *X_block = (fft_complex_t *)calloc(fft_size, sizeof(fft_complex_t));
    fft_complex_t *Y_block = (fft_complex_t *)calloc(fft_size, sizeof(fft_complex_t));
    if (!H || !X_block || !Y_block) {
        free(H); free(X_block); free(Y_block);
        return -1;
    }

    for (size_t i = 0; i < M; i++) {
        H[i] = fft_complex_make(h[i], 0.0);
    }
    fft_radix2_dit(H, fft_size, FFT_FORWARD);

    size_t out_idx = 0;

    /* Process input in blocks of `step` new samples, overlapping `overlap` */
    for (size_t block_start = 0; block_start < L + overlap; block_start += step) {
        /* Load block: overlap from previous block's tail + new samples */
        size_t load_start = (block_start >= overlap) ? (block_start - overlap) : 0;
        memset(X_block, 0, fft_size * sizeof(fft_complex_t));
        for (size_t i = 0; i < fft_size; i++) {
            size_t src_idx = load_start + i;
            if (src_idx < L) {
                X_block[i] = fft_complex_make(x[src_idx], 0.0);
            }
            /* else: zero (implicit zero-padding) */
        }

        /* FFT-based circular convolution */
        fft_radix2_dit(X_block, fft_size, FFT_FORWARD);
        for (size_t k = 0; k < fft_size; k++) {
            Y_block[k] = fft_complex_mul(X_block[k], H[k]);
        }
        fft_radix2_dit(Y_block, fft_size, FFT_INVERSE);
        fft_scale_inverse(Y_block, fft_size);

        /* Save valid portion (discard first `overlap` wrapped-around samples) */
        size_t valid_samples = fft_size - overlap;
        for (size_t i = 0; i < valid_samples; i++) {
            size_t global_idx = block_start + i;
            if (global_idx < out_len) {
                y[global_idx] = Y_block[overlap + i].re;
            }
        }
        out_idx += valid_samples;
    }

    free(H); free(X_block); free(Y_block);
    return 0;
}

/* ============================================================================
 * Auto-correlation and Cross-correlation via FFT
 * ============================================================================ */

int fft_autocorrelation(const double *x, size_t N, double *r)
{
    if (!x || !r || N == 0) return -1;

    /* Zero-pad to 2*N-1 for linear auto-correlation */
    size_t pad_N = 2 * N - 1;
    size_t fft_size = fft_next_power_of_two(pad_N);

    fft_complex_t *X = (fft_complex_t *)calloc(fft_size, sizeof(fft_complex_t));
    if (!X) return -1;

    for (size_t n = 0; n < N; n++) {
        X[n] = fft_complex_make(x[n], 0.0);
    }

    fft_radix2_dit(X, fft_size, FFT_FORWARD);

    /* |X[k]|^2 = X[k] * conj(X[k]) = X[k] * X*[k] */
    for (size_t k = 0; k < fft_size; k++) {
        X[k] = fft_complex_make(fft_complex_mag2(X[k]), 0.0);
    }

    fft_radix2_dit(X, fft_size, FFT_INVERSE);
    fft_scale_inverse(X, fft_size);

    /* Take first N samples of autocorrelation */
    for (size_t k = 0; k < N; k++) {
        r[k] = X[k].re;
    }

    free(X);
    return 0;
}

int fft_cross_correlation(const double *x, size_t Nx,
                           const double *y, size_t Ny, double *r)
{
    if (!x || !y || !r || Nx == 0 || Ny == 0) return -1;

    size_t out_len = Nx + Ny - 1;
    size_t fft_size = fft_next_power_of_two(out_len);

    fft_complex_t *X = (fft_complex_t *)calloc(fft_size, sizeof(fft_complex_t));
    fft_complex_t *Y = (fft_complex_t *)calloc(fft_size, sizeof(fft_complex_t));
    if (!X || !Y) { free(X); free(Y); return -1; }

    for (size_t n = 0; n < Nx; n++) X[n] = fft_complex_make(x[n], 0.0);
    for (size_t n = 0; n < Ny; n++) Y[n] = fft_complex_make(y[n], 0.0);

    fft_radix2_dit(X, fft_size, FFT_FORWARD);
    fft_radix2_dit(Y, fft_size, FFT_FORWARD);

    /* Cross-spectrum: conj(X) .* Y */
    for (size_t k = 0; k < fft_size; k++) {
        X[k] = fft_complex_mul(fft_complex_conj(X[k]), Y[k]);
    }

    fft_radix2_dit(X, fft_size, FFT_INVERSE);
    fft_scale_inverse(X, fft_size);

    for (size_t n = 0; n < out_len; n++) {
        r[n] = X[n].re;
    }

    free(X); free(Y);
    return 0;
}

/* ============================================================================
 * Direct Linear Convolution (for verification)
 * ============================================================================ */

/**
 * @brief Direct O(L*M) linear convolution for ground truth
 *
 * y[n] = sum_{m=0}^{M-1} h[m] * x[n-m]  where x[n-m]=0 for n<m
 *
 * @param x   First sequence, length L
 * @param L   Length of x
 * @param h   Second sequence, length M
 * @param M   Length of h
 * @param y   Output, length L+M-1 (pre-allocated)
 */
void fft_direct_linear_convolution(const double *x, size_t L,
                                    const double *h, size_t M,
                                    double *y)
{
    if (!x || !h || !y || L == 0 || M == 0) return;

    size_t out_len = L + M - 1;
    memset(y, 0, out_len * sizeof(double));

    for (size_t n = 0; n < out_len; n++) {
        for (size_t m = 0; m < M; m++) {
            if (m > n) break;  /* x index would be negative */
            size_t x_idx = n - m;
            if (x_idx < L) {
                y[n] += h[m] * x[x_idx];
            }
        }
    }
}

/**
 * @brief Verify FFT-based linear convolution against direct method
 *
 * @param x   Input signal
 * @param L   Signal length
 * @param h   Kernel
 * @param M   Kernel length
 * @param tol Relative tolerance
 * @return    1 if FFT method matches direct within tolerance
 */
int fft_verify_linear_convolution(const double *x, size_t L,
                                   const double *h, size_t M,
                                   double tol)
{
    if (!x || !h || L == 0 || M == 0) return 0;

    size_t out_len = L + M - 1;
    double *y_direct = (double *)malloc(out_len * sizeof(double));
    double *y_fft    = (double *)malloc(out_len * sizeof(double));
    if (!y_direct || !y_fft) {
        free(y_direct); free(y_fft);
        return 0;
    }

    fft_direct_linear_convolution(x, L, h, M, y_direct);
    int ret = fft_linear_convolution_real(x, L, h, M, y_fft);
    if (ret != 0) {
        free(y_direct); free(y_fft);
        return 0;
    }

    int ok = 1;
    for (size_t n = 0; n < out_len && ok; n++) {
        double err = fabs(y_direct[n] - y_fft[n]);
        double mag = fmax(fabs(y_direct[n]), 1e-30);
        if (err / mag > tol) ok = 0;
    }

    free(y_direct); free(y_fft);
    return ok;
}
