#ifndef WAVELET_DENOISE_H
#define WAVELET_DENOISE_H

#include "wavelet_common.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L5: Wavelet-based Signal Denoising
 *
 * Wavelet denoising exploits the sparsity of wavelet representations:
 * signal energy concentrates in few large coefficients, while noise
 * spreads uniformly across all coefficients (for white noise).
 *
 * Procedure (Donoho & Johnstone, Proc. IEEE 1995):
 * 1. DWT: Decompose noisy signal into wavelet coefficients
 * 2. Threshold: Shrink or zero coefficients below threshold
 * 3. IDWT: Reconstruct denoised signal from thresholded coefficients
 *
 * Key assumption: additive white Gaussian noise (AWGN)
 *   y[n] = x[n] + w[n],  w[n] ~ N(0, sigma^2)
 *
 * Reference:
 * - Donoho & Johnstone (1994), "Ideal Spatial Adaptation via Wavelet
 *   Shrinkage", Biometrika 81:425-455
 * - Donoho (1995), "De-noising by Soft Thresholding", IEEE TIT 41:613-627
 * - Mallat (2008), "A Wavelet Tour of Signal Processing", 3rd ed., §11
 * ========================================================================= */

/**
 * @brief L5: Initialize denoising configuration
 *
 * Sets up wavelet filter, threshold type, decomposition levels.
 *
 * @param config       Output config
 * @param filter       Wavelet filter for DWT
 * @param thresh_type  Threshold method
 * @param signal_len   Input signal length
 * @param max_levels   Decomposition levels
 * @param extension    Boundary extension
 * @return 0 on success, -1 on error
 */
int wden_config_init(wavelet_denoise_config_t *config,
                     const wavelet_filter_t *filter,
                     wavelet_threshold_t thresh_type,
                     int signal_len,
                     int max_levels,
                     wavelet_extension_t extension);

/**
 * @brief L5: Free denoising configuration
 */
void wden_config_free(wavelet_denoise_config_t *config);

/**
 * @brief L5: Estimate noise standard deviation from wavelet coefficients
 *
 * Robust estimator using Median Absolute Deviation of
 * finest-scale detail coefficients:
 *   sigma_hat = MAD(|cD_1|) / 0.6745
 *
 * The factor 0.6745 = Phi^{-1}(0.75) is the 75th percentile
 * of the standard normal distribution, making MAD consistent
 * with sigma for Gaussian data.
 *
 * @param detail_coeff  Finest-scale detail coefficients
 * @param len           Number of coefficients
 * @return Estimated noise standard deviation
 *
 * Reference: Donoho & Johnstone (1994) §3.2
 */
double wden_estimate_noise(const double *detail_coeff, int len);

/**
 * @brief L5: Compute universal threshold (VisuShrink)
 *
 * T = sigma * sqrt(2 * log(N))
 *
 * This threshold has the asymptotic minimax property:
 * with probability approaching 1 as N->infinity, all noise
 * coefficients are below T.
 *
 * @param sigma  Noise standard deviation
 * @param N      Number of coefficients
 * @return Universal threshold
 *
 * Reference: Donoho & Johnstone (1994) Theorem 1
 */
double wden_universal_threshold(double sigma, int N);

/**
 * @brief L5: Compute level-dependent threshold
 *
 * T_j = sigma * sqrt(2 * log(N)) / sqrt(2^j)
 * or
 * T_j = sigma * sqrt(2 * log(N / 2^j))
 *
 * Level-dependent thresholds account for different numbers
 * of coefficients at each scale.
 *
 * @param sigma       Noise std
 * @param N           Total coefficients
 * @param level       Current level j
 * @param method      0=standard, 1=scale-invariant
 * @return Level-dependent threshold
 */
double wden_level_threshold(double sigma, int N, int level, int method);

/**
 * @brief L5: Hard thresholding
 *
 * w_hard = w if |w| > T, 0 otherwise
 *
 * Properties:
 * - Unbiased for large coefficients
 * - Discontinuous → may create artifacts (Gibbs-like oscillations)
 * - Larger variance than soft thresholding
 *
 * Reference: Donoho & Johnstone (1994) §2.1
 */
double wden_hard_threshold(double w, double T);

/**
 * @brief L5: Soft thresholding
 *
 * w_soft = sgn(w) * max(|w| - T, 0)
 *
 * Properties:
 * - Continuous (smooth transition)
 * - Biased (shrinks all coefficients toward zero)
 * - Smaller variance → smoother reconstruction
 * - Minimax optimal under squared error loss
 *
 * Reference: Donoho (1995) §II
 */
double wden_soft_threshold(double w, double T);

/**
 * @brief L5: Semi-soft thresholding
 *
 * w_semi = 0 if |w| <= T1
 *        = sgn(w)*T2*(|w|-T1)/(T2-T1) if T1 < |w| <= T2
 *        = w if |w| > T2
 *
 * Offers a compromise between hard and soft.
 *
 * Reference: Gao & Bruce (1997), Statistica Sinica
 */
double wden_semisoft_threshold(double w, double T1, double T2);

/**
 * @brief L5: Garrote thresholding
 *
 * w_g = w - T^2/w if |w| > T, 0 otherwise
 *    = (1 - T^2/w^2) * w
 *
 * Non-negative garrote (Breiman, 1995).
 * Continuous and asymptotically unbiased.
 */
double wden_garrote_threshold(double w, double T);

/**
 * @brief L5: Firm thresholding
 *
 * w_firm = 0 if |w| <= T1
 *        = sgn(w)*(T2*(|w|-T1)/(T2-T1)) if T1 < |w| <= T2
 *        = w if |w| > T2
 */
double wden_firm_threshold(double w, double T1, double T2);

/**
 * @brief L5: SCAD thresholding (Smoothly Clipped Absolute Deviation)
 *
 * Nonconvex penalty used in high-dimensional statistics.
 * Continuous, unbiased for large coefficients, sparse.
 *
 * SCAD penalty derivative (Fan & Li, 2001):
 *   p'_lambda(theta) = lambda * {I(theta <= lambda) +
 *     (a*lambda - theta)+ / ((a-1)*lambda) * I(theta > lambda)}
 *
 * @param w       Coefficient
 * @param lambda  Regularization parameter
 * @param a       SCAD parameter (typically 3.7)
 */
double wden_scad_threshold(double w, double lambda, double a);

/**
 * @brief L5: Apply threshold to coefficient array
 *
 * @param coeff      Input/output coefficients
 * @param len        Number of coefficients
 * @param thresh     Threshold value
 * @param type       Threshold type
 */
void wden_apply_threshold(double *coeff, int len,
                          double thresh,
                          wavelet_threshold_t type);

/**
 * @brief L5: Apply level-dependent thresholds
 *
 * Thresholds each scale independently.
 */
void wden_apply_level_threshold(double *coeff, const int *bookmark,
                                int max_levels,
                                const double *level_thresh,
                                wavelet_threshold_t type);

/**
 * @brief L6: Complete wavelet denoising pipeline
 *
 * Performs the full denoising procedure:
 * 1. Decompose signal via DWT
 * 2. Estimate noise from finest detail coefficients
 * 3. Compute threshold(s)
 * 4. Apply thresholding
 * 5. Reconstruct via IDWT
 *
 * @param config       Denoising config
 * @param noisy_input  Noisy signal
 * @param denoised_out Output: denoised signal
 * @return 0 on success, -1 on error
 *
 * Reference: Donoho & Johnstone (1995), Proc. IEEE
 */
int wden_process(wavelet_denoise_config_t *config,
                 const double *noisy_input,
                 double *denoised_out);

/**
 * @brief L8: Cross-validation for threshold selection
 *
 * Uses leave-one-out or k-fold cross-validation to
 * select the optimal threshold.
 *
 * @param noisy_input  Noisy signal
 * @param len          Signal length
 * @param config       Denoising config template
 * @param t_min        Minimum threshold to test
 * @param t_max        Maximum threshold to test
 * @param t_step       Threshold step
 * @param best_thresh  Output: optimal threshold
 * @return 0 on success, -1 on error
 */
int wden_cross_validate(const double *noisy_input, int len,
                        wavelet_denoise_config_t *config,
                        double t_min, double t_max, double t_step,
                        double *best_thresh);

#ifdef __cplusplus
}
#endif

#endif /* WAVELET_DENOISE_H */
