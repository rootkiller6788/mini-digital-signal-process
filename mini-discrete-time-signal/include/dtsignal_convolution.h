/**
 * @file dtsignal_convolution.h
 * @brief Convolution, Correlation, and Deconvolution API
 *
 * Reference: Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed, Ch. 2
 *            Proakis & Manolakis, "Digital Signal Processing", 4th ed, Ch. 2
 *
 * Convolution is the fundamental operation that characterizes LTI systems.
 * The output y[n] of an LTI system with impulse response h[n] for input x[n] is:
 *   y[n] = x[n] * h[n] = sum_{k=-inf}^{inf} x[k] * h[n-k]
 *
 * @defgroup L1-Definitions Convolution
 * - Linear convolution: y[n] = x[n] * h[n] = sum x[k]*h[n-k]
 * - Circular convolution: y[n] = x[n] (N) h[n] = sum_{k=0}^{N-1} x[k]*h[(n-k) mod N]
 * - Cross-correlation: r_{xy}[l] = sum x[n]*y[n+l] (or sum x[n]*conj(y[n-l]))
 * - Auto-correlation: r_{xx}[l] = sum x[n]*x[n+l]
 *
 * @defgroup L2-CoreConcepts Convolution Properties
 * - Commutativity: x*h = h*x
 * - Associativity: (x*h1)*h2 = x*(h1*h2)
 * - Distributivity: x*(h1+h2) = x*h1 + x*h2
 * - Identity: x*delta = x
 * - Convolution theorem: DTFT{x*h} = X(e^{j*omega}) * H(e^{j*omega})
 *
 * @defgroup L5-Algorithms Fast Convolution
 * - Overlap-add method: block-based convolution using DFT
 * - Overlap-save method: block-based convolution with circular aliasing management
 * - Deconvolution: recover input given output and impulse response
 */

#ifndef DTSIGNAL_CONVOLUTION_H
#define DTSIGNAL_CONVOLUTION_H

#include "dtsignal_types.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L5: Linear Convolution (Direct Method)
 * ============================================================================ */

/**
 * @brief Compute linear convolution: y[n] = x[n] * h[n]
 *
 * y[n] = sum_{k=0}^{min(n, M-1)} x[k] * h[n-k]
 *   for n = 0, 1, ..., M+N-2
 *
 * where M = length(x), N = length(h).
 * Result length = M + N - 1.
 *
 * Complexity: O(M*N) ? direct summation
 * Theorem (Convolution): The output of an LTI system is the convolution
 *   of its input with its impulse response.
 *
 * @param x  First sequence (e.g., input signal)
 * @param h  Second sequence (e.g., impulse response)
 * @return Convolution result (length = len(x)+len(h)-1), caller must free
 */
dtsignal_conv_result_t* dtsignal_conv_linear(const dtsignal_real_t *x,
                                              const dtsignal_real_t *h);

/**
 * @brief Compute linear convolution of complex sequences
 */
dtsignal_complex_t* dtsignal_conv_linear_complex(
    const dtsignal_complex_t *x, const dtsignal_complex_t *h);

/* ============================================================================
 * L5: Circular Convolution
 * ============================================================================ */

/**
 * @brief Compute N-point circular convolution
 *
 * y[n] = sum_{k=0}^{N-1} x[k] * h[(n-k) mod N],  n = 0..N-1
 *
 * Circular convolution corresponds to the product of DFTs:
 *   DFT_N{y[n]} = DFT_N{x[n]} * DFT_N{h[n]}  (element-wise)
 *
 * Linear convolution can be computed via circular convolution
 * by zero-padding both sequences to length >= M+N-1.
 *
 * Complexity: O(N^2) ? direct method (use FFT for O(N log N))
 *
 * @param x  First sequence
 * @param h  Second sequence
 * @param N  Circular convolution length (both sequences treated as length N)
 * @return N-point circular convolution result, caller must free
 */
dtsignal_real_t* dtsignal_conv_circular(const dtsignal_real_t *x,
                                         const dtsignal_real_t *h, int N);

/**
 * @brief Compute linear convolution via circular convolution (zero-padding)
 *
 * Pads both sequences to length L >= M+N-1 and performs L-point
 * circular convolution, which is equivalent to linear convolution.
 *
 * This demonstrates the fundamental relationship:
 *   Linear convolution = Circular convolution with sufficient zero-padding
 *
 * @param x  First sequence
 * @param h  Second sequence
 * @return Linear convolution result via circular method
 */
dtsignal_conv_result_t* dtsignal_conv_linear_via_circular(
    const dtsignal_real_t *x, const dtsignal_real_t *h);

/* ============================================================================
 * L5: Fast Convolution via Block Processing
 * ============================================================================ */

/**
 * @brief Overlap-Add method for convolving a long sequence with a short filter
 *
 * Partitions the long input x[n] into non-overlapping blocks of length L,
 * convolves each block with h[n] (producing L+M-1 samples per block),
 * and adds the overlapping tail sections.
 *
 * Block k contributes to output samples [k*L, k*L+L+M-2].
 * Overlap region: [k*L+L, k*L+L+M-2] is added to the next block.
 *
 * Complexity: O(Nx * Nh) ? same as direct, but enables streaming/FFT acceleration
 *
 * @param x       Long input sequence
 * @param h       Short filter impulse response
 * @param L       Block size (typically L >> M)
 * @return Full convolution result, caller must free
 */
dtsignal_conv_result_t* dtsignal_conv_overlap_add(const dtsignal_real_t *x,
                                                   const dtsignal_real_t *h,
                                                   int L);

/**
 * @brief Overlap-Save method for convolving a long sequence with a short filter
 *
 * Partitions input into overlapping blocks of length N (block size).
 * Each block overlaps with the previous by M-1 samples (M = length of h).
 * Circular convolution of each block with h produces N samples;
 * the first M-1 are discarded (aliased), the remaining N-M+1 are saved.
 *
 * This method is well-suited for frequency-domain (FFT-based) implementation.
 *
 * @param x       Long input sequence
 * @param h       Short filter impulse response
 * @param N       FFT block size (N > M)
 * @return Full convolution result, caller must free
 */
dtsignal_conv_result_t* dtsignal_conv_overlap_save(const dtsignal_real_t *x,
                                                    const dtsignal_real_t *h,
                                                    int N);

/* ============================================================================
 * L5: Correlation
 * ============================================================================ */

/**
 * @brief Compute cross-correlation: r_{xy}[l] = sum_{n} x[n] * y[n+l]
 *
 * For finite sequences of length Nx, Ny:
 *   r_{xy}[l] = sum_{n=max(0,-l)}^{min(Nx-1, Ny-1-l)} x[n] * y[n+l]
 *
 * Lag l ranges from -(Ny-1) to (Nx-1).
 * Correlation detects similarity between sequences as a function of lag.
 *
 * Relationship to convolution:
 *   r_{xy}[l] = x[-l] * y[l]  (correlation = convolution with time-reversed x)
 *
 * Complexity: O(Nx * Ny)
 *
 * @param x       First sequence
 * @param y       Second sequence
 * @param lags    Output: number of lags computed (set by function)
 * @return Cross-correlation sequence, length = Nx + Ny - 1
 */
dtsignal_real_t* dtsignal_cross_correlation(const dtsignal_real_t *x,
                                             const dtsignal_real_t *y,
                                             int *lags);

/**
 * @brief Compute auto-correlation: r_{xx}[l] = sum_{n} x[n] * x[n+l]
 *
 * Auto-correlation is the cross-correlation of a signal with itself.
 * Properties:
 *   - Symmetric: r_{xx}[l] = r_{xx}[-l]
 *   - Maximum at zero lag: |r_{xx}[l]| <= r_{xx}[0]
 *   - r_{xx}[0] = energy of the signal
 *
 * Wiener-Khinchin theorem: The DTFT of auto-correlation is the
 * power spectral density: S_{xx}(e^{j*omega}) = DTFT{r_{xx}[l]}
 *
 * @param x       Input sequence
 * @param max_lag Maximum lag to compute (positive integer)
 * @return Auto-correlation for lags -max_lag..+max_lag, length 2*max_lag+1
 */
dtsignal_real_t* dtsignal_auto_correlation(const dtsignal_real_t *x,
                                            int max_lag);

/**
 * @brief Compute normalized cross-correlation (correlation coefficient)
 *
 * rho_{xy}[l] = r_{xy}[l] / sqrt(r_{xx}[0] * r_{yy}[0])
 *
 * Normalized to [-1, 1]. rho = 1 indicates perfect correlation.
 *
 * @param x     First sequence
 * @param y     Second sequence
 * @param lag   Lag value
 * @return Normalized correlation coefficient at specified lag
 */
double dtsignal_correlation_coefficient(const dtsignal_real_t *x,
                                         const dtsignal_real_t *y, int lag);

/* ============================================================================
 * L4: Convolution Theorem Verification
 * ============================================================================ */

/**
 * @brief Verify the convolution property of DTFT
 *
 * Convolution Theorem: DTFT{x * h} = DTFT{x} * DTFT{h}
 *
 * Computes both sides and returns the maximum absolute difference
 * across frequency. Verifies that convolution in time domain
 * corresponds to multiplication in frequency domain.
 *
 * @param x  First sequence
 * @param h  Second sequence
 * @return Maximum error between left and right sides
 */
double dtsignal_verify_convolution_theorem(const dtsignal_real_t *x,
                                            const dtsignal_real_t *h);

/**
 * @brief Verify commutativity of convolution: x*h == h*x
 *
 * @param x  First sequence
 * @param h  Second sequence
 * @return Maximum absolute difference between x*h and h*x
 */
double dtsignal_verify_convolution_commutative(const dtsignal_real_t *x,
                                                const dtsignal_real_t *h);

/* ============================================================================
 * L5: Deconvolution
 * ============================================================================ */

/**
 * @brief Deconvolution: estimate input x given output y and impulse response h
 *
 * Given y[n] = x[n] * h[n], recover x[n].
 *
 * This implements frequency-domain deconvolution:
 *   X(e^{j*omega}) = Y(e^{j*omega}) / H(e^{j*omega})
 *
 * Regularization is applied to avoid division by zero when |H| is small.
 * Also known as inverse filtering.
 *
 * Complexity: O(N) per frequency point for direct method
 *
 * @param y       Output sequence
 * @param h       Impulse response (must not have spectral nulls)
 * @param epsilon Regularization parameter (to avoid division by zero)
 * @return Estimated input sequence, caller must free
 */
dtsignal_real_t* dtsignal_deconvolution(const dtsignal_real_t *y,
                                         const dtsignal_real_t *h,
                                         double epsilon);

#ifdef __cplusplus
}
#endif

#endif /* DTSIGNAL_CONVOLUTION_H */
