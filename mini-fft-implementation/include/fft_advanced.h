/**
 * @file fft_advanced.h
 * @brief Advanced FFT algorithms: split-radix, mixed-radix, Goertzel, Bluestein, Rader
 *
 * Reference: Duhamel & Hollmann (1984), "Split radix FFT algorithm", Electronics Letters.
 *            Bluestein, L. (1970), "A linear filtering approach to the computation
 *            of discrete Fourier transform", IEEE Trans. Audio Electroacoust.
 *            Rader, C. (1968), "Discrete Fourier transforms when the number of data
 *            samples is prime", Proc. IEEE.
 *            Goertzel, G. (1958), "An algorithm for the evaluation of finite
 *            trigonometric series", American Mathematical Monthly.
 *
 * These algorithms handle cases beyond basic power-of-2 radix-2 FFT:
 * - Split-radix: minimizes total operations (lowest known flop count for power-of-2)
 * - Mixed-radix: for composite N = N1*N2 (e.g., N=6=2*3)
 * - Goertzel: efficient computation of a single DFT bin (e.g., DTMF detection)
 * - Bluestein (Chirp-Z): FFT for arbitrary N using convolution
 * - Rader: FFT for prime N using permutation to circular convolution
 * - Pruned FFT: skip computation for zero inputs/outputs
 */
#ifndef FFT_ADVANCED_H
#define FFT_ADVANCED_H

#include "fft_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * Split-Radix FFT
 * ============================================================================ */

/**
 * @brief Split-radix FFT (iterative, in-place)
 *
 * The split-radix algorithm decomposes the DFT differently:
 *   - even-indexed terms: radix-2 on half-size DFT
 *   - odd-indexed terms k=1 mod 4: radix-4 style
 *   - odd-indexed terms k=3 mod 4: radix-4 style
 *
 * This mix of radix-2 and radix-4 achieves the lowest known arithmetic
 * operation count for power-of-2 DFTs:
 *   4N*log2(N) - 6N + 8 real multiplications (vs ~5N*log2(N) for radix-2)
 *
 * The L-shaped butterfly is the characteristic building block.
 *
 * @param data  Input/output array, length N (power of 2, >= 16)
 * @param N     Transform length (must be power of 2)
 * @param dir   FFT_FORWARD or FFT_INVERSE
 */
void fft_split_radix(fft_complex_t *data, size_t N, fft_direction_t dir);

/* ============================================================================
 * Mixed-Radix FFT
 * ============================================================================ */

/**
 * @brief Mixed-radix FFT for composite N = N1 * N2
 *
 * Uses the Cooley-Tukey factorization when N factors into smaller
 * mutually prime or compatible factors. Decomposes 1D DFT into a
 * 2D DFT (row-column decomposition):
 *
 * n = n1 + N1*n2  (n1=0..N1-1, n2=0..N2-1)
 * k = k2 + N2*k1  (k1=0..N1-1, k2=0..N2-1)
 *
 * X[k1,k2] = sum_{n1} [W_{N1}^{n1*k1} * sum_{n2} x[n1,n2]*W_{N2}^{n2*k2}] * W_N^{n1*k2}
 *
 * Steps:
 * 1. N2-point FFT on each row
 * 2. Multiply by twiddle factors W_N^{n1*k2}
 * 3. N1-point FFT on each column
 * 4. Transpose (implicit or explicit)
 *
 * @param data  Input/output array, length N
 * @param N1    First factor
 * @param N2    Second factor (N = N1 * N2)
 * @param dir   FFT_FORWARD or FFT_INVERSE
 */
void fft_mixed_radix(fft_complex_t *data, size_t N1, size_t N2,
                      fft_direction_t dir);

/* ============================================================================
 * Goertzel Algorithm
 * ============================================================================ */

/**
 * @brief Goertzel algorithm: compute single DFT bin efficiently
 *
 * X[k] = sum_{n=0}^{N-1} x[n] * W_N^{n*k}
 *
 * Implemented as a second-order IIR filter:
 *   s[n] = x[n] + 2*cos(2*pi*k/N) * s[n-1] - s[n-2]
 *   X[k] = s[N-1] - W_N^k * s[N-2]
 *
 * Complexity: O(N) per bin vs O(N log N) for full FFT.
 * Memory: O(1). Ideal for DTMF tone detection (8 frequencies).
 *
 * @param x     Real input samples, length N
 * @param N     Number of samples
 * @param k     Frequency bin index
 * @return      Complex DFT value X[k]
 */
fft_complex_t fft_goertzel(const double *x, size_t N, size_t k);

/**
 * @brief Goertzel algorithm for multiple frequency bins
 *
 * More efficient than calling fft_goertzel() independently when
 * computing many bins, since the cosine values can be precomputed.
 *
 * @param x         Real input samples, length N
 * @param N         Number of samples
 * @param bins      Array of bin indices to compute
 * @param num_bins  Number of bins to compute
 * @param X         Output complex values (pre-allocated, length num_bins)
 */
void fft_goertzel_multi(const double *x, size_t N,
                         const size_t *bins, size_t num_bins,
                         fft_complex_t *X);

/**
 * @brief DTMF tone detection using Goertzel algorithm
 *
 * DTMF (Dual-Tone Multi-Frequency) uses 8 frequencies:
 *   Row: 697, 770, 852, 941 Hz
 *   Col: 1209, 1336, 1477, 1633 Hz
 *
 * Detects which row and column tones are present by computing
 * Goertzel bins for all 8 frequencies and selecting max power in each group.
 *
 * @param x           Real input signal
 * @param N           Signal length
 * @param sample_rate Sample rate in Hz
 * @param row_freq    Output: detected row frequency (Hz), 0 if none
 * @param col_freq    Output: detected column frequency (Hz), 0 if none
 * @param key         Output: DTMF key character ('0'-'9','A'-'D','*','#'), 0 if none
 * @return            0 on success, -1 if no valid tone pair detected
 */
int fft_dtmf_detect(const double *x, size_t N, double sample_rate,
                     double *row_freq, double *col_freq, char *key);

/* ============================================================================
 * Chirp-Z Transform (Bluestein's Algorithm)
 * ============================================================================ */

/**
 * @brief Chirp-Z transform: compute DFT for arbitrary N
 *
 * Uses Bluestein's algorithm which converts DFT computation into
 * a convolution, then uses FFT to compute the convolution:
 *
 * n*k = (n^2 + k^2 - (k-n)^2) / 2  (identity)
 * X[k] = W_N^{k^2/2} * sum_{n} (x[n]*W_N^{n^2/2}) * W_N^{-(k-n)^2/2}
 *      = chirp_out * (chirp_in * chirp_kernel)
 *
 * This yields O(N log N) complexity for ANY N, not just power-of-2.
 * The constant factor is larger than radix-2, but it handles prime N.
 *
 * @param x     Input samples, length N
 * @param X     Output DFT bins, length N (pre-allocated)
 * @param N     Transform length (any positive integer)
 * @param dir   FFT_FORWARD or FFT_INVERSE
 * @return      0 on success, -1 on error
 */
int fft_bluestein(const fft_complex_t *x, fft_complex_t *X,
                   size_t N, fft_direction_t dir);

/* ============================================================================
 * Rader's Algorithm (Prime N)
 * ============================================================================ */

/**
 * @brief Compute DFT for prime N using Rader's algorithm
 *
 * For prime N, there exists a primitive root g such that the non-zero
 * indices modulo N can be generated as powers of g:
 *   {1, 2, ..., N-1} = {g^0, g^1, ..., g^{N-2}} mod N
 *
 * This permutation converts the DFT into a circular convolution,
 * which can then be computed via FFT.
 *
 * @param x     Input samples, length N (N must be prime)
 * @param X     Output DFT bins, length N (pre-allocated)
 * @param N     Prime transform length
 * @return      0 on success, -1 on error (N not prime, alloc failure)
 */
int fft_rader_prime(const fft_complex_t *x, fft_complex_t *X, size_t N);

/* ============================================================================
 * Pruned FFT
 * ============================================================================ */

/**
 * @brief Pruned FFT: skip computation for zero-valued input samples
 *
 * When only L out of N inputs are non-zero, we can skip butterfly
 * operations involving zero inputs. The speedup is roughly N/L
 * when L << N. This is useful for:
 *   - Interpolation (zeros in frequency domain)
 *   - OFDM with unused subcarriers
 *   - Sparse signal reconstruction
 *
 * @param x           Input array (sparse), length N
 * @param non_zero_map Bitmap: non_zero_map[i]=1 if x[i] != 0
 * @param X           Output DFT bins, length N (pre-allocated)
 * @param N           Transform length
 * @param dir         FFT_FORWARD or FFT_INVERSE
 */
void fft_pruned_in2(const fft_complex_t *x, const uint8_t *non_zero_map,
                     fft_complex_t *X, size_t N, fft_direction_t dir);

/**
 * @brief Pruned FFT: only compute specified output bins
 *
 * When only K out of N frequency bins are needed, prune the
 * output computation. Each stage evaluates whether an output
 * contributes to any requested bin, skipping if not.
 *
 * @param x           Input array, length N
 * @param output_map  Bitmap: output_map[k]=1 to compute X[k]
 * @param X           Output DFT bins (only mapped bins computed)
 * @param N           Transform length
 * @param dir         FFT_FORWARD or FFT_INVERSE
 */
void fft_pruned_out(const fft_complex_t *x, const uint8_t *output_map,
                     fft_complex_t *X, size_t N, fft_direction_t dir);

/* ============================================================================
 * Real FFT via half-length complex FFT
 * ============================================================================ */

/**
 * @brief Pack two real N-point sequences into one N-point complex FFT
 *
 * Given real sequences a[n] and b[n], form c[n] = a[n] + j*b[n].
 * Then A[k] = (C[k] + conj(C[N-k]))/2, B[k] = (C[k] - conj(C[N-k]))/(2j).
 *
 * This computes two real FFTs for the cost of one complex FFT plus
 * O(N) post-processing — nearly 2x speedup.
 *
 * @param a     First real input, length N
 * @param b     Second real input, length N
 * @param A     FFT of a (output, pre-allocated, length N)
 * @param B     FFT of b (output, pre-allocated, length N)
 * @param N     Transform length (power of 2)
 */
void fft_two_real(const double *a, const double *b,
                   fft_complex_t *A, fft_complex_t *B, size_t N);

/**
 * @brief Real FFT using N/2-point complex FFT
 *
 * Pack even and odd samples: c[n] = x[2n] + j*x[2n+1] for n=0..N/2-1.
 * Compute C = FFT(c) of size N/2, then unpack:
 *
 * X[k] = 0.5*(C[k] + conj(C[N/2-k])) - j*0.5*(C[k] - conj(C[N/2-k])) * W_N^k
 *
 * This saves roughly half the computation and memory vs full complex FFT.
 *
 * @param x     Real input, length N (power of 2)
 * @param X     Complex DFT output, length N/2+1 (one-sided!)
 * @param N     Transform length (must be even)
 * @return      0 on success, -1 on error
 */
int fft_real(const double *x, fft_complex_t *X, size_t N);

/**
 * @brief Inverse real FFT: reconstruct real signal from half-spectrum
 *
 * Given one-sided spectrum X[0..N/2], reconstruct the real time-domain
 * signal x[0..N-1].
 *
 * @param X     One-sided spectrum, length N/2+1
 * @param x     Reconstructed real signal, length N (pre-allocated)
 * @param N     Transform length (power of 2)
 * @return      0 on success, -1 on error
 */
int fft_ireal(const fft_complex_t *X, double *x, size_t N);

/* ============================================================================
 * 2D FFT
 * ============================================================================ */

/**
 * @brief 2D FFT (row-column decomposition)
 *
 * Computes 2D DFT of MxN complex matrix:
 * X[k1,k2] = sum_{n1} sum_{n2} x[n1,n2] * W_M^{n1*k1} * W_N^{n2*k2}
 *
 * Implemented as:
 * 1. 1D FFT along each row (N columns, M times)
 * 2. 1D FFT along each column (M rows, N times)
 *
 * Total: M*N*log2(N) + N*M*log2(M) = MN*log2(MN) complex operations.
 *
 * @param x     Input matrix (row-major: x[n1*N + n2]), size M*N
 * @param X     Output matrix (row-major, pre-allocated), size M*N
 * @param M     Number of rows
 * @param N     Number of columns (both M, N must be powers of 2)
 * @param dir   FFT_FORWARD or FFT_INVERSE
 * @return      0 on success, -1 on error
 */
int fft_2d(const fft_complex_t *x, fft_complex_t *X,
            size_t M, size_t N, fft_direction_t dir);

/**
 * @brief 2D FFT shift: center low frequencies (like fftshift in MATLAB)
 *
 * Rearranges 2D FFT output so that DC component is at center.
 * Equivalent to multiplying input by (-1)^{n1+n2} before FFT.
 *
 * @param data  Input/output matrix (modified in-place), size M*N
 * @param M     Number of rows
 * @param N     Number of columns
 */
void fft_2d_shift(fft_complex_t *data, size_t M, size_t N);

#ifdef __cplusplus
}
#endif

#endif /* FFT_ADVANCED_H */
