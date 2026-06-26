#ifndef DWT_FILTERBANK_H
#define DWT_FILTERBANK_H

#include "wavelet_common.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L3: Filter Bank DWT/IDWT (Mallat's Algorithm)
 *
 * The discrete wavelet transform can be implemented entirely
 * via two-channel filter banks with decimation and interpolation.
 *
 * Forward (analysis) bank:
 *   cA_j[k] = sum_n h[n] * cA_{j-1}[2k - n]   (LP + down2)
 *   cD_j[k] = sum_n g[n] * cA_{j-1}[2k - n]   (HP + down2)
 *
 * Inverse (synthesis) bank:
 *   cA_{j-1}[n] = sum_k h_tilde[n-2k] * cA_j[k] +
 *                  sum_k g_tilde[n-2k] * cD_j[k]  (up2 + LP + HP)
 *
 * Reference:
 * - Mallat (1989), "A Theory for Multiresolution Signal Decomposition", IEEE PAMI
 * - Vetterli & Kovacevic (1995), "Wavelets and Subband Coding", Prentice Hall
 * - Strang & Nguyen (1996), "Wavelets and Filter Banks", Wellesley-Cambridge
 * ========================================================================= */

/**
 * @brief L3: Single level forward (analysis) DWT
 *
 * Decompose cA_in into cA_out and cD_out using the analysis
 * filter bank (h_dec_lo, h_dec_hi) with downsampling by 2.
 *
 * @param filter    Wavelet filter bank
 * @param cA_in     Input approximation coefficients [in_len]
 * @param in_len    Input length
 * @param cA_out    Output approximation coefficients [in_len/2] (caller-allocated)
 * @param cD_out    Output detail coefficients [in_len/2] (caller-allocated)
 * @return 0 on success, -1 on error
 *
 * Reference: Mallat (1989) Algorithm 1
 * Complexity: O(filter_order * in_len)
 */
int dwt_forward_1level(const wavelet_filter_t *filter,
                       const double *cA_in, int in_len,
                       double *cA_out, double *cD_out);

/**
 * @brief L3: Single level inverse (synthesis) DWT
 *
 * Reconstruct cA_in from cA and cD using the synthesis
 * filter bank (h_rec_lo, h_rec_hi) with upsampling by 2.
 *
 * @param filter    Wavelet filter bank
 * @param cA        Approximation coefficients [half_len]
 * @param cD        Detail coefficients [half_len]
 * @param half_len  Length of each subband
 * @param cA_out    Output reconstructed signal [2*half_len]
 * @return 0 on success, -1 on error
 *
 * Reference: Mallat (1989) Algorithm 2
 * Complexity: O(filter_order * 2*half_len)
 */
int dwt_inverse_1level(const wavelet_filter_t *filter,
                       const double *cA, const double *cD,
                       int half_len, double *cA_out);

/**
 * @brief L3: Multi-level forward DWT with boundary extension
 *
 * Performs J-level decomposition with configurable boundary handling.
 * The coefficient array layout is:
 *   [cA_J | cD_J | cD_{J-1} | ... | cD_1]
 *
 * Aligned with MRA: V_0 = V_J + W_J + W_{J-1} + ... + W_1
 *
 * @param config    DWT configuration (filter, extension, levels)
 * @param input     Input signal [config->orig_len]
 * @return 0 on success, -1 on error
 *
 * Complexity: O(J * filter_order * input_len)
 */
int dwt_multilevel_forward(wavelet_dwt_config_t *config,
                           const double *input);

/**
 * @brief L3: Multi-level inverse DWT
 *
 * Reconstructs the original signal from the coefficient array
 * produced by dwt_multilevel_forward().
 *
 * @param config    DWT configuration (same as used in forward)
 * @param output    Output reconstructed signal [config->orig_len]
 * @return 0 on success, -1 on error
 */
int dwt_multilevel_inverse(const wavelet_dwt_config_t *config,
                           double *output);

/**
 * @brief L3: Initialize DWT config for a signal
 *
 * Allocates coefficient array, bookmark array, and workspace.
 * Determines maximum levels automatically.
 *
 * @param config       Output configuration
 * @param filter       Wavelet filter to use
 * @param signal_len   Signal length
 * @param extension    Boundary extension method
 * @param max_levels   Maximum decomposition levels (0 = auto)
 * @return 0 on success, -1 on error
 */
int dwt_config_init(wavelet_dwt_config_t *config,
                    const wavelet_filter_t *filter,
                    int signal_len,
                    wavelet_extension_t extension,
                    int max_levels);

/**
 * @brief L3: Free DWT config resources
 */
void dwt_config_free(wavelet_dwt_config_t *config);

/**
 * @brief L3: Get approximation coefficients for a specific level
 *
 * Returns a pointer into the coefficient array for cA at level j.
 * The returned pointer is valid until the next DWT operation.
 */
const double *dwt_get_approx(const wavelet_dwt_config_t *config, int level);

/**
 * @brief L3: Get detail coefficients for a specific level
 */
const double *dwt_get_detail(const wavelet_dwt_config_t *config, int level);

/**
 * @brief L3: Get the length of the subband at a given level
 */
int dwt_get_level_len(const wavelet_dwt_config_t *config, int level);

/**
 * @brief L4: Verify perfect reconstruction
 *
 * Performs forward + inverse DWT and compares to input.
 * Returns the maximum absolute reconstruction error.
 *
 * @param config    DWT configuration
 * @param input     Original signal [config->orig_len]
 * @param tol       Tolerance for equality
 * @return max|input[i] - output[i]|
 */
double dwt_verify_pr(const wavelet_dwt_config_t *config,
                     const double *input, double tol);

/**
 * @brief L5: Stationary (undecimated) Wavelet Transform single level
 *
 * SWT omits the downsampling step, producing shift-invariant
 * coefficients at the cost of O(N log N) storage.
 *
 * cA_j[k] = sum_n h_j[n] * cA_{j-1}[k-n]   (no decimation)
 * cD_j[k] = sum_n g_j[n] * cA_{j-1}[k-n]   (no decimation)
 *
 * Where h_j has 2^{j-1}-1 zeros inserted between coefficients.
 *
 * Reference: Nason & Silverman (1995), "The Stationary Wavelet Transform"
 * Complexity: O(J * order * N)
 */
int swt_forward_1level(const wavelet_filter_t *filter,
                       const double *cA_in, int in_len,
                       double *cA_out, double *cD_out);

/**
 * @brief L5: SWT inverse (non-decimated)
 */
int swt_inverse_1level(const wavelet_filter_t *filter,
                       const double *cA, const double *cD,
                       int half_len, double *cA_out);

/**
 * @brief L4: Compute frequency response of a wavelet filter
 *
 * Evaluates the DTFT at specified frequencies:
 *   H(omega) = sum_n h[n] * exp(-j*omega*n)
 *
 * @param h      Filter coefficients
 * @param order  Filter order
 * @param omega  Frequency (rad/sample) [num_freqs]
 * @param mag    Output: magnitude response [num_freqs]
 * @param phase  Output: phase response [num_freqs]
 * @param num_freqs  Number of frequency points
 */
void dwt_frequency_response(const double *h, int order,
                            const double *omega, int num_freqs,
                            double *mag, double *phase);

#ifdef __cplusplus
}
#endif

#endif /* DWT_FILTERBANK_H */
