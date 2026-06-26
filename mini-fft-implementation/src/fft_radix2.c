/**
 * @file fft_radix2.c
 * @brief Radix-2 DIT and DIF FFT implementations (iterative and recursive)
 *
 * Reference: Cooley & Tukey (1965)
 *            Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed, Ch. 9.
 *
 * The radix-2 Cooley-Tukey FFT reduces O(N²) DFT to O(N log N) by recursively
 * decomposing the transform. With N = 2^m, there are m = log2(N) stages, each
 * performing N/2 butterfly operations.
 *
 * Butterfly (DIT):
 *   X_top    = x_top + W * x_bottom
 *   X_bottom = x_top - W * x_bottom
 *
 * Butterfly (DIF):
 *   X_top    = x_top + x_bottom
 *   X_bottom = (x_top - x_bottom) * W
 *
 * Total operations for radix-2 DIT:
 *   Complex multiplies: (N/2) * log2(N)
 *   Complex additions:  N * log2(N)
 */
#include "fft_core.h"
#include "fft_radix2.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ============================================================================
 * Bit-Reversal Permutation
 * ============================================================================ */

void fft_bit_reverse_permute(fft_complex_t *data, const size_t *bit_rev, size_t N)
{
    if (!data || !bit_rev || N <= 1) return;

    for (size_t i = 0; i < N; i++) {
        size_t j = bit_rev[i];
        if (i < j) {
            /* Swap data[i] and data[j] */
            fft_complex_t tmp = data[i];
            data[i] = data[j];
            data[j] = tmp;
        }
    }
}

size_t *fft_bit_rev_table_create(size_t N, int log2_N)
{
    if (N == 0) return NULL;

    size_t *table = (size_t *)malloc(N * sizeof(size_t));
    if (!table) return NULL;

    for (size_t i = 0; i < N; i++) {
        table[i] = fft_bit_reverse(i, log2_N);
    }
    return table;
}

void fft_bit_reverse_inplace(fft_complex_t *data, size_t N, int log2_N)
{
    (void)log2_N; /* algorithm works incrementally without explicit bit count */
    if (!data || N <= 1) return;

    size_t j = 0;
    for (size_t i = 0; i < N - 1; i++) {
        if (i < j) {
            fft_complex_t tmp = data[i];
            data[i] = data[j];
            data[j] = tmp;
        }

        /* Compute next bit-reversed index incrementally */
        size_t k = N >> 1;
        while (k <= j) {
            j -= k;
            k >>= 1;
        }
        j += k;
    }
}

/* ============================================================================
 * Twiddle Factor Precomputation
 * ============================================================================ */

fft_complex_t *fft_twiddle_table_create(size_t N, fft_direction_t dir)
{
    if (N < 2) return NULL;

    fft_complex_t *W = (fft_complex_t *)malloc((N / 2) * sizeof(fft_complex_t));
    if (!W) return NULL;

    for (size_t k = 0; k < N / 2; k++) {
        W[k] = fft_twiddle(k, N, dir);
    }
    return W;
}

/* ============================================================================
 * Radix-2 DIT FFT (iterative, in-place)
 * ============================================================================ */

void fft_radix2_dit(fft_complex_t *data, size_t N, fft_direction_t dir)
{
    if (!data || N <= 1) return;
    if (!fft_is_power_of_two(N)) return;

    int log2_N = fft_floor_log2(N);

    /* Step 1: Bit-reversal permutation */
    fft_bit_reverse_inplace(data, N, log2_N);

    /* Step 2: Butterfly stages */
    for (int stage = 1; stage <= log2_N; stage++) {
        size_t butterfly_size = (size_t)1 << stage;       /* 2^stage */
        size_t half_size      = butterfly_size >> 1;       /* 2^{stage-1} */

        /* Twiddle factor step for this stage: W_{butterfly_size}^{k} */
        for (size_t group = 0; group < N; group += butterfly_size) {
            for (size_t k = 0; k < half_size; k++) {
                /* Twiddle factor: W_N^{k * N/butterfly_size} */
                size_t twiddle_idx = k * (N / butterfly_size);
                fft_complex_t W = fft_twiddle(twiddle_idx, N, dir);

                size_t top_idx    = group + k;
                size_t bottom_idx = group + k + half_size;

                fft_complex_t top    = data[top_idx];
                fft_complex_t bottom = data[bottom_idx];

                /* Butterfly: DIT */
                fft_complex_t W_bottom = fft_complex_mul(W, bottom);

                data[top_idx]    = fft_complex_add(top, W_bottom);
                data[bottom_idx] = fft_complex_sub(top, W_bottom);
            }
        }
    }
}

/* ============================================================================
 * Radix-2 DIF FFT (iterative, in-place)
 * ============================================================================ */

void fft_radix2_dif(fft_complex_t *data, size_t N, fft_direction_t dir)
{
    if (!data || N <= 1) return;
    if (!fft_is_power_of_two(N)) return;

    int log2_N = fft_floor_log2(N);

    /* Step 1: Butterfly stages (from largest to smallest) */
    for (int stage = log2_N; stage >= 1; stage--) {
        size_t butterfly_size = (size_t)1 << stage;
        size_t half_size      = butterfly_size >> 1;

        for (size_t group = 0; group < N; group += butterfly_size) {
            for (size_t k = 0; k < half_size; k++) {
                size_t top_idx    = group + k;
                size_t bottom_idx = group + k + half_size;

                fft_complex_t top    = data[top_idx];
                fft_complex_t bottom = data[bottom_idx];

                /* Butterfly: DIF (add first, then multiply) */
                fft_complex_t sum = fft_complex_add(top, bottom);
                fft_complex_t diff = fft_complex_sub(top, bottom);

                /* Twiddle: W_N^{k * N/butterfly_size} */
                size_t twiddle_idx = k * (N / butterfly_size);
                fft_complex_t W = fft_twiddle(twiddle_idx, N, dir);

                /* Bottom path gets multiplied AFTER subtraction */
                data[top_idx]    = sum;
                data[bottom_idx] = fft_complex_mul(diff, W);
            }
        }
    }

    /* Step 2: Bit-reversal permutation */
    fft_bit_reverse_inplace(data, N, log2_N);
}

/* ============================================================================
 * Recursive Radix-2 DIT FFT (pedagogical)
 * ============================================================================ */

void fft_radix2_dit_recursive(const fft_complex_t *x, fft_complex_t *X,
                               size_t N, fft_direction_t dir)
{
    if (!x || !X || N == 0) return;

    /* Base case: N = 1, DFT is identity */
    if (N == 1) {
        X[0] = x[0];
        return;
    }

    /* Allocate even/odd subsequences */
    size_t half = N / 2;
    fft_complex_t *x_even = (fft_complex_t *)malloc(half * sizeof(fft_complex_t));
    fft_complex_t *x_odd  = (fft_complex_t *)malloc(half * sizeof(fft_complex_t));
    fft_complex_t *E = (fft_complex_t *)malloc(half * sizeof(fft_complex_t));
    fft_complex_t *O = (fft_complex_t *)malloc(half * sizeof(fft_complex_t));

    if (!x_even || !x_odd || !E || !O) {
        free(x_even); free(x_odd); free(E); free(O);
        return;
    }

    /* Decimate in time */
    for (size_t n = 0; n < half; n++) {
        x_even[n] = x[2 * n];
        x_odd[n]  = x[2 * n + 1];
    }

    /* Recursive FFT on even and odd halves */
    fft_radix2_dit_recursive(x_even, E, half, dir);
    fft_radix2_dit_recursive(x_odd,  O, half, dir);

    /* Combine: X[k] = E[k] + W_N^k * O[k]
     *          X[k+half] = E[k] - W_N^k * O[k] */
    for (size_t k = 0; k < half; k++) {
        fft_complex_t W = fft_twiddle(k, N, dir);
        fft_complex_t W_O = fft_complex_mul(W, O[k]);

        X[k]         = fft_complex_add(E[k], W_O);
        X[k + half]  = fft_complex_sub(E[k], W_O);
    }

    free(x_even); free(x_odd); free(E); free(O);
}

/* ============================================================================
 * Inverse FFT via Conjugation
 * ============================================================================ */

void fft_inverse_via_conjugate(const fft_complex_t *X, fft_complex_t *x, size_t N)
{
    if (!X || !x || N == 0) return;
    if (!fft_is_power_of_two(N)) return;

    /* Copy and conjugate input */
    memcpy(x, X, N * sizeof(fft_complex_t));
    for (size_t k = 0; k < N; k++) {
        x[k] = fft_complex_conj(x[k]);
    }

    /* Forward FFT on conjugated input */
    fft_radix2_dit(x, N, FFT_FORWARD);

    /* Conjugate and scale */
    for (size_t n = 0; n < N; n++) {
        x[n] = fft_complex_conj(x[n]);
        x[n] = fft_complex_scale(1.0 / (double)N, x[n]);
    }
}

void fft_scale_inverse(fft_complex_t *data, size_t N)
{
    if (!data || N == 0) return;
    double inv_N = 1.0 / (double)N;
    for (size_t i = 0; i < N; i++) {
        data[i] = fft_complex_scale(inv_N, data[i]);
    }
}

size_t fft_next_power_of_two(size_t min_N)
{
    if (min_N == 0) return 1;
    size_t power = 1;
    while (power < min_N) {
        power <<= 1;
    }
    return power;
}

/* ============================================================================
 * Real Array to Complex Array Conversion
 * ============================================================================ */

/**
 * @brief Convert real array to complex array: z[n] = x[n] + j*0
 *
 * @param x_real  Real input array, length N
 * @param z       Complex output array, length N (pre-allocated)
 * @param N       Number of elements
 */
void fft_real_to_complex(const double *x_real, fft_complex_t *z, size_t N)
{
    if (!x_real || !z || N == 0) return;
    for (size_t i = 0; i < N; i++) {
        z[i] = fft_complex_make(x_real[i], 0.0);
    }
}

/**
 * @brief Convert complex magnitudes to real array: y[n] = |z[n]|
 *
 * @param z        Complex input array, length N
 * @param y_mag    Real magnitude output array, length N (pre-allocated)
 * @param N        Number of elements
 */
void fft_complex_to_magnitude(const fft_complex_t *z, double *y_mag, size_t N)
{
    if (!z || !y_mag || N == 0) return;
    for (size_t i = 0; i < N; i++) {
        y_mag[i] = fft_complex_mag(z[i]);
    }
}

/**
 * @brief Convert complex to power (dB scale): y[k] = 10*log10(|z[k]|^2)
 *
 * Handles very small magnitudes by clamping to a minimum floor to avoid -inf.
 *
 * @param z          Complex input array, length N
 * @param y_db       Output power in dB (pre-allocated)
 * @param N          Number of elements
 * @param min_db     Floor value in dB (e.g., -120.0)
 */
void fft_complex_to_db(const fft_complex_t *z, double *y_db, size_t N,
                        double min_db)
{
    if (!z || !y_db || N == 0) return;
    for (size_t i = 0; i < N; i++) {
        double mag2 = fft_complex_mag2(z[i]);
        if (mag2 < 1e-30) {
            y_db[i] = min_db;
        } else {
            double db = 10.0 * log10(mag2);
            y_db[i] = (db < min_db) ? min_db : db;
        }
    }
}

/**
 * @brief Compute frequency axis labels for one-sided spectrum
 *
 * f[k] = k * sample_rate / N  for k = 0..N/2
 *
 * @param freq_bins    Output frequency bins in Hz (pre-allocated, N/2+1)
 * @param N            FFT size
 * @param sample_rate  Sample rate in Hz
 */
void fft_frequency_axis(double *freq_bins, size_t N, double sample_rate)
{
    if (!freq_bins || N == 0) return;
    size_t num_bins = N / 2 + 1;
    for (size_t k = 0; k < num_bins; k++) {
        freq_bins[k] = (double)k * sample_rate / (double)N;
    }
}

/**
 * @brief Compute the index of the nearest frequency bin
 *
 * bin = round(freq * N / sample_rate)
 *
 * @param freq_hz      Target frequency in Hz
 * @param N            FFT size
 * @param sample_rate  Sample rate in Hz
 * @return             Nearest bin index
 */
size_t fft_freq_to_bin(double freq_hz, size_t N, double sample_rate)
{
    if (sample_rate <= 0.0) return 0;
    double bin_float = freq_hz * (double)N / sample_rate;
    return (size_t)(bin_float + 0.5);
}

/**
 * @brief Compute frequency corresponding to FFT bin index
 *
 * freq = bin * sample_rate / N
 *
 * @param bin          FFT bin index
 * @param N            FFT size
 * @param sample_rate  Sample rate in Hz
 * @return             Frequency in Hz
 */
double fft_bin_to_freq(size_t bin, size_t N, double sample_rate)
{
    return (double)bin * sample_rate / (double)N;
}

/**
 * @brief Zero-pad a signal to a larger FFT size
 *
 * Copies first N samples, pads remaining with zeros.
 *
 * @param x_src    Source array, length src_len
 * @param src_len  Source length
 * @param x_dst    Destination array, length dst_len (pre-allocated)
 * @param dst_len  Destination length (must be >= src_len)
 */
void fft_zero_pad(const double *x_src, size_t src_len,
                   double *x_dst, size_t dst_len)
{
    if (!x_src || !x_dst || dst_len == 0) return;
    if (src_len > dst_len) src_len = dst_len;

    memcpy(x_dst, x_src, src_len * sizeof(double));
    memset(x_dst + src_len, 0, (dst_len - src_len) * sizeof(double));
}

/**
 * @brief Zero-pad complex array
 */
void fft_zero_pad_complex(const fft_complex_t *x_src, size_t src_len,
                           fft_complex_t *x_dst, size_t dst_len)
{
    if (!x_src || !x_dst || dst_len == 0) return;
    if (src_len > dst_len) src_len = dst_len;

    memcpy(x_dst, x_src, src_len * sizeof(fft_complex_t));
    fft_complex_t zero = fft_complex_make(0.0, 0.0);
    for (size_t i = src_len; i < dst_len; i++) {
        x_dst[i] = zero;
    }
}

/**
 * @brief Extract real part from complex array
 */
void fft_complex_real_part(const fft_complex_t *z, double *re, size_t N)
{
    if (!z || !re || N == 0) return;
    for (size_t i = 0; i < N; i++) {
        re[i] = z[i].re;
    }
}

/**
 * @brief Extract imaginary part from complex array
 */
void fft_complex_imag_part(const fft_complex_t *z, double *im, size_t N)
{
    if (!z || !im || N == 0) return;
    for (size_t i = 0; i < N; i++) {
        im[i] = z[i].im;
    }
}

/**
 * @brief Compute inter-aural time difference (ITD) via cross-correlation
 *
 * ITD is used in binaural hearing. Estimate delay between two microphone
 * signals using FFT-based cross-correlation.
 *
 * @param x        First signal, length N
 * @param y        Second signal, length N
 * @param N        Signal length
 * @param max_lag  Maximum lag to search
 * @param lag      Output: estimated lag in samples (positive = y delayed)
 * @return         0 on success, -1 on error
 */
int fft_estimate_delay(const double *x, const double *y, size_t N,
                        size_t max_lag, int *lag)
{
    if (!x || !y || !lag || N == 0 || max_lag >= N) return -1;

    size_t fft_size = fft_next_power_of_two(2 * N - 1);
    fft_complex_t *X = (fft_complex_t *)calloc(fft_size, sizeof(fft_complex_t));
    fft_complex_t *Y = (fft_complex_t *)calloc(fft_size, sizeof(fft_complex_t));
    if (!X || !Y) { free(X); free(Y); return -1; }

    /* Load signals */
    for (size_t n = 0; n < N; n++) {
        X[n] = fft_complex_make(x[n], 0.0);
        Y[n] = fft_complex_make(y[n], 0.0);
    }

    /* FFT both signals */
    fft_radix2_dit(X, fft_size, FFT_FORWARD);
    fft_radix2_dit(Y, fft_size, FFT_FORWARD);

    /* Cross-spectrum: conj(X) .* Y */
    for (size_t k = 0; k < fft_size; k++) {
        X[k] = fft_complex_mul(fft_complex_conj(X[k]), Y[k]);
    }

    /* IFFT gives cross-correlation */
    fft_radix2_dit(X, fft_size, FFT_INVERSE);
    fft_scale_inverse(X, fft_size);

    /* Find peak in cross-correlation */
    double max_corr = 0.0;
    int best_lag = 0;
    for (int l = -(int)max_lag; l <= (int)max_lag; l++) {
        size_t idx = (l >= 0) ? (size_t)l : (fft_size + l);
        double corr = fft_complex_mag2(X[idx]);
        if (corr > max_corr) {
            max_corr = corr;
            best_lag = l;
        }
    }

    *lag = best_lag;
    free(X); free(Y);
    return 0;
}
