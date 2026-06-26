/**
 * @file fft_radix2.h
 * @brief Radix-2 DIT and DIF FFT implementations
 *
 * Reference: Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed, Ch. 9.
 *
 * Radix-2 Cooley-Tukey FFT decomposes N-point DFT into two N/2-point DFTs
 * recursively. With N = 2^m, there are m = log2(N) stages.
 *
 * DIT (Decimation-In-Time):
 *   X[k] = sum_n x[2n]*W_{N/2}^{nk} + W_N^k * sum_n x[2n+1]*W_{N/2}^{nk}
 *   = E[k] + W_N^k * O[k]  (butterfly)
 *
 * DIF (Decimation-In-Frequency):
 *   X[2k] = sum_n (x[n] + x[n+N/2]) * W_{N/2}^{nk}
 *   X[2k+1] = sum_n (x[n] - x[n+N/2]) * W_N^n * W_{N/2}^{nk}
 *
 * Complexity: N*log2(N)/2 complex multiplications, N*log2(N) complex additions.
 */
#ifndef FFT_RADIX2_H
#define FFT_RADIX2_H

#include "fft_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Bit-reversal permutation: reorder array in-place
 *
 * For DIT: apply before the butterfly stages.
 * For DIF: apply after the butterfly stages.
 * Uses the precomputed bit_rev table from the plan.
 *
 * Complexity: O(N) with O(N) bit-reversal table space.
 */
void fft_bit_reverse_permute(fft_complex_t *data, const size_t *bit_rev, size_t N);

/**
 * @brief Generate bit-reversal permutation table
 *
 * Allocates and fills table where bit_rev[i] = bit-reversed index of i.
 * Caller must free the returned array.
 *
 * @param N       Transform length (power of 2)
 * @param log2_N  log2(N)
 * @return        Bit-reversal table of size N (caller must free)
 */
size_t *fft_bit_rev_table_create(size_t N, int log2_N);

/**
 * @brief In-place bit-reversal without precomputed table
 *
 * Uses the linear-time in-place algorithm that swaps element i with
 * bit_rev(i) when i < bit_rev(i), avoiding double-swap.
 * No auxiliary memory needed beyond O(1) stack variables.
 *
 * @param data    Array to permute
 * @param N       Length (power of 2)
 * @param log2_N  log2(N)
 */
void fft_bit_reverse_inplace(fft_complex_t *data, size_t N, int log2_N);

/**
 * @brief Generate twiddle factors for N-point FFT
 *
 * W_N^k = exp(-j * 2*pi * k / N) for k = 0, 1, ..., N/2 - 1.
 * Only need first half: W_N^{k+N/2} = -W_N^k, enabling
 * the classic radix-2 butterfly with one complex multiply.
 *
 * @param N    Transform length
 * @param dir  Forward or inverse
 * @return     Twiddle factor array of length N/2 (caller must free)
 */
fft_complex_t *fft_twiddle_table_create(size_t N, fft_direction_t dir);

/**
 * @brief Radix-2 DIT FFT (iterative, in-place)
 *
 * Cooley-Tukey Decimation-In-Time algorithm:
 * 1. Bit-reverse input array
 * 2. For stage = 1..log2(N):
 *      butterfly_size = 2^stage
 *      for each butterfly group:
 *        W = W_N^{0..butterfly_size/2-1}
 *        top = top + W * bottom
 *        bottom = top - W * bottom
 *
 * This is the most widely taught and implemented FFT variant.
 * All memory access is within the input array (in-place).
 *
 * @param data    Input/output array, length N (modified in-place)
 * @param N       Transform length (must be power of 2)
 * @param dir     FFT_FORWARD or FFT_INVERSE
 */
void fft_radix2_dit(fft_complex_t *data, size_t N, fft_direction_t dir);

/**
 * @brief Radix-2 DIF FFT (iterative, in-place)
 *
 * Cooley-Tukey Decimation-In-Frequency algorithm.
 * Dual of DIT: stages process in opposite order.
 * Butterfly: top' = top + bottom, bottom' = (top - bottom) * W
 * (Note: multiply comes AFTER subtraction, unlike DIT).
 *
 * For DIF, bit-reversal is applied after the butterfly stages.
 *
 * @param data    Input/output array, length N (modified in-place)
 * @param N       Transform length (must be power of 2)
 * @param dir     FFT_FORWARD or FFT_INVERSE
 */
void fft_radix2_dif(fft_complex_t *data, size_t N, fft_direction_t dir);

/**
 * @brief Radix-2 DIT FFT (recursive, out-of-place)
 *
 * Educational recursive implementation that directly mirrors the
 * mathematical divide-and-conquer definition.
 *
 * X[k] = E[k] + W_N^k * O[k]  for k = 0..N/2-1
 * X[k+N/2] = E[k] - W_N^k * O[k]
 *
 * where E = DFT(x_even), O = DFT(x_odd).
 *
 * Not in-place; uses O(N log N) stack space (from recursion) and
 * O(N) heap for temporary arrays. Primarily for pedagogy.
 *
 * @param x     Input array, length N
 * @param X     Output array, length N (pre-allocated)
 * @param N     Transform length (must be power of 2)
 * @param dir   FFT_FORWARD or FFT_INVERSE
 */
void fft_radix2_dit_recursive(const fft_complex_t *x, fft_complex_t *X,
                               size_t N, fft_direction_t dir);

/**
 * @brief Inverse FFT using conjugation method
 *
 * IDFT via FFT: x = conj(FFT(conj(X))) / N
 * This reuses the forward FFT code without modification.
 *
 * Mathematical basis: X*[k] = sum x*[n] * W_N^{nk}
 * After forward FFT on conjugated input: conj(FFT(conj(X))) = N * x
 *
 * @param X     Frequency-domain data, length N
 * @param x     Time-domain output, length N (pre-allocated)
 * @param N     Transform length
 */
void fft_inverse_via_conjugate(const fft_complex_t *X, fft_complex_t *x, size_t N);

/**
 * @brief In-place scaling by 1/N (normalization after inverse FFT)
 *
 * FFT followed by IFFT should recover the original signal exactly,
 * but the combined operation introduces a factor of N:
 *   IFFT(FFT(x)) = N * x
 * This function corrects for that factor.
 *
 * @param data  Array to scale in-place
 * @param N     Length
 */
void fft_scale_inverse(fft_complex_t *data, size_t N);

/**
 * @brief Compute N for next power of 2 >= min_N
 *
 * Used for zero-padding: round up to next power of 2 for FFT.
 * Example: 100 -> 128, 256 -> 256, 1025 -> 2048.
 *
 * @param min_N  Minimum desired length
 * @return       Smallest power of 2 >= min_N
 */
size_t fft_next_power_of_two(size_t min_N);

/* ============================================================================
 * Utility functions: conversion, padding, frequency axis
 * ============================================================================ */

void fft_real_to_complex(const double *x_real, fft_complex_t *z, size_t N);
void fft_complex_to_magnitude(const fft_complex_t *z, double *y_mag, size_t N);
void fft_complex_to_db(const fft_complex_t *z, double *y_db, size_t N, double min_db);
void fft_frequency_axis(double *freq_bins, size_t N, double sample_rate);
size_t fft_freq_to_bin(double freq_hz, size_t N, double sample_rate);
double fft_bin_to_freq(size_t bin, size_t N, double sample_rate);
void fft_zero_pad(const double *x_src, size_t src_len, double *x_dst, size_t dst_len);
void fft_zero_pad_complex(const fft_complex_t *x_src, size_t src_len, fft_complex_t *x_dst, size_t dst_len);
void fft_complex_real_part(const fft_complex_t *z, double *re, size_t N);
void fft_complex_imag_part(const fft_complex_t *z, double *im, size_t N);
double fft_complex_rms_error(const fft_complex_t *a, const fft_complex_t *b, size_t N);
int fft_estimate_delay(const double *x, const double *y, size_t N, size_t max_lag, int *lag);
void fft_complex_elementwise_mul(const fft_complex_t *a, const fft_complex_t *b, fft_complex_t *z, size_t N);

#ifdef __cplusplus
}
#endif

#endif /* FFT_RADIX2_H */
