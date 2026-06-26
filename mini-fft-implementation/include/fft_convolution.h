/**
 * @file fft_convolution.h
 * @brief Fast convolution via FFT: overlap-add and overlap-save methods
 *
 * Reference: Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed, Ch. 8.
 *
 * The Convolution Theorem:
 *   DFT(x * h) = DFT(x) . DFT(h)   (circular convolution)
 *
 * Linear convolution via circular convolution requires zero-padding:
 *   x: length L, h: length M => pad both to N >= L+M-1
 *   y = IFFT(FFT(x_padded) .* FFT(h_padded))
 *
 * For long signals (L >> M), block-based methods avoid processing entire signal
 * at once, reducing latency and memory:
 *   - Overlap-Add: partition x, zero-pad each block, add overlapping results
 *   - Overlap-Save: partition x with overlap, discard wrapped-around portion
 */
#ifndef FFT_CONVOLUTION_H
#define FFT_CONVOLUTION_H

#include "fft_core.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief FFT-based linear convolution (single-block)
 *
 * Computes y = x * h where * is linear convolution.
 * Zero-pads both sequences to N = next_pow2(L+M-1), computes
 * FFT(x_pad) .* FFT(h_pad), then IFFT.
 *
 * Complexity: O(N log N) vs O(L*M) for direct convolution.
 * Efficient when L+M > ~128 (crossover depends on implementation).
 *
 * @param x        First sequence, length L
 * @param L        Length of x
 * @param h        Second sequence (kernel), length M
 * @param M        Length of h
 * @param y        Output sequence, length L+M-1 (pre-allocated by caller)
 * @return         0 on success, -1 on memory allocation failure
 */
int fft_linear_convolution(const fft_complex_t *x, size_t L,
                            const fft_complex_t *h, size_t M,
                            fft_complex_t *y);

/**
 * @brief FFT-based linear convolution for real-valued signals
 *
 * Same as fft_linear_convolution but input/output are real doubles.
 * Uses conjugate symmetry to reduce FFT size and computation.
 *
 * @param x        Real input signal, length L
 * @param L        Length of x
 * @param h        Real kernel, length M
 * @param M        Length of h
 * @param y        Real output signal, length L+M-1 (pre-allocated)
 * @return         0 on success, -1 on error
 */
int fft_linear_convolution_real(const double *x, size_t L,
                                 const double *h, size_t M,
                                 double *y);

/**
 * @brief Overlap-Add convolution for long signals
 *
 * Partition x into blocks of length B, zero-pad each block with h to
 * N = next_pow2(B+M-1), compute FFT-based convolution per block,
 * add overlapping portions.
 *
 * Overlap region: M-1 samples from previous block added to first M-1
 * samples of current block output.
 *
 * @param x         Input signal, length L (can be very large)
 * @param L         Length of x
 * @param h         Filter kernel, length M
 * @param M         Length of h
 * @param block_size Block size B (choose ~M to ~4*M for efficiency)
 * @param y         Output signal, length L+M-1 (pre-allocated)
 * @return          0 on success, -1 on error
 */
int fft_overlap_add(const double *x, size_t L,
                     const double *h, size_t M,
                     size_t block_size, double *y);

/**
 * @brief Overlap-Save convolution for long signals
 *
 * Partition x into blocks of length N (FFT size), with overlap of M-1
 * samples from previous block. Compute FFT-based circular convolution,
 * discard first M-1 samples (wrapped-around), save remaining N-M+1.
 *
 * Faster than overlap-add when N is pre-chosen to be a power of 2
 * and M << N.
 *
 * @param x         Input signal, length L
 * @param L         Length of x
 * @param h         Filter kernel, length M
 * @param M         Length of h
 * @param fft_size  FFT block size N (power of 2, N > M)
 * @param y         Output signal, length L+M-1 (pre-allocated)
 * @return          0 on success, -1 on error
 */
int fft_overlap_save(const double *x, size_t L,
                      const double *h, size_t M,
                      size_t fft_size, double *y);

/**
 * @brief Auto-correlation via FFT
 *
 * r[k] = sum_{n=0}^{N-1-k} x[n] * x[n+k]  for k = 0..N-1
 *
 * Computed via: r = IFFT(|FFT(x_pad)|^2) using zero-padding to 2N-1.
 * This is O(N log N) vs O(N^2) for direct computation.
 *
 * @param x    Input signal, length N
 * @param N    Signal length
 * @param r    Output autocorrelation, length N (pre-allocated)
 * @return     0 on success, -1 on error
 */
int fft_autocorrelation(const double *x, size_t N, double *r);

/**
 * @brief Cross-correlation via FFT
 *
 * r[k] = sum_{n} x[n] * y[n+k]
 *
 * Computed via: r = IFFT(conj(FFT(x_pad)) .* FFT(y_pad))
 *
 * @param x    First signal, length Nx
 * @param Nx   Length of x
 * @param y    Second signal, length Ny
 * @param Ny   Length of y
 * @param r    Output cross-correlation, length Nx+Ny-1 (pre-allocated)
 * @return     0 on success, -1 on error
 */
int fft_cross_correlation(const double *x, size_t Nx,
                           const double *y, size_t Ny, double *r);

#ifdef __cplusplus
}
#endif

#endif /* FFT_CONVOLUTION_H */
