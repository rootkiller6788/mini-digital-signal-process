#ifndef CWT_CONTINUOUS_H
#define CWT_CONTINUOUS_H

#include "wavelet_common.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L3: Continuous Wavelet Transform (CWT)
 *
 * The CWT provides a time-frequency (more precisely, time-scale)
 * representation that is the foundation of wavelet theory.
 *
 * CWT{x}(a,b) = integral_{-inf}^{inf} x(t)*psi*_{a,b}(t) dt
 *
 * where psi_{a,b}(t) = (1/sqrt(|a|))*psi((t-b)/a)
 *
 * a = scale (dilation), b = translation (shift)
 *
 * Key properties:
 * 1. Linearity: CWT{a*x1 + b*x2} = a*CWT{x1} + b*CWT{x2}
 * 2. Translation: CWT{x(t-tau)}(a,b) = CWT{x}(a,b-tau)
 * 3. Scale: CWT{x(alpha*t)}(a,b) = (1/sqrt(|alpha|))*CWT{x}(alpha*a,alpha*b)
 * 4. Energy conservation (Parseval):
 *    integral|x(t)|^2 dt = (1/C_psi)*integral|CWT(a,b)|^2 da db / a^2
 * 5. Inverse CWT:
 *    x(t) = (1/C_psi)*integral_CWT(a,b)*psi_{a,b}(t) da db / a^2
 *
 * Reference:
 * - Grossmann & Morlet (1984), SIAM J. Math. Anal.
 * - Daubechies (1992), "Ten Lectures on Wavelets", §2
 * - Torrence & Compo (1998), "A Practical Guide to Wavelet Analysis", BAMS
 * ========================================================================= */

/**
 * @brief L3: Initialize CWT configuration
 *
 * Sets up scales logarithmically: scale[i] = scale_min * scale_base^i
 * For dyadic: scale_base = 2
 *
 * @param config      Output configuration
 * @param family      Mother wavelet family
 * @param signal_len  Input signal length
 * @param num_scales  Number of scale levels
 * @param scale_min   Minimum scale
 * @param scale_max   Maximum scale
 * @param scale_base  Logarithmic base for scale spacing
 * @return 0 on success, -1 on error
 */
int cwt_config_init(wavelet_cwt_config_t *config,
                    wavelet_family_t family,
                    int signal_len,
                    int num_scales,
                    double scale_min,
                    double scale_max,
                    double scale_base);

/**
 * @brief L3: Free CWT configuration
 */
void cwt_config_free(wavelet_cwt_config_t *config);

/**
 * @brief L3: Sample the mother wavelet psi(t)
 *
 * For a given wavelet family, sample psi(t) at integer
 * multiples of dt over an effective support interval.
 *
 * Wavelet sampling details by family:
 * - Haar: psi(t) = 1 for t in [0,0.5), -1 for [0.5,1)
 * - Mexican Hat: psi(t) = (2/(sqrt(3)*pi^{1/4}))*(1-t^2)*exp(-t^2/2)
 * - Morlet: psi(t) = pi^{-1/4} * exp(i*omega_0*t) * exp(-t^2/2)
 *   with omega_0 = 6 (satisfies admissibility within 1e-14)
 * - Gaussian Der: psi^{(n)}(t) = (-1)^{n+1} * d^n/dt^n exp(-t^2/2)
 *
 * @param family     Wavelet family
 * @param t_min      Sampling start
 * @param t_max      Sampling end
 * @param dt         Sampling interval
 * @param psi_out    Output: mother wavelet samples (caller-allocated)
 * @param len_out    Output: number of samples
 * @return 0 on success, -1 on error
 */
int cwt_mother_wavelet(wavelet_family_t family,
                       double t_min, double t_max, double dt,
                       double *psi_out, int *len_out);

/**
 * @brief L3: Compute CWT via direct convolution
 *
 * For each scale a, compute the CWT as the convolution of
 * x(t) with the time-reversed scaled wavelet:
 *   CWT(a,b) = sum_t x[t]*psi((t-b)/a) / sqrt(a)
 *
 * This is an O(N_scales * N^2) algorithm suitable for
 * understanding, validation, and small signals.
 *
 * For large signals, consider FFT-based CWT (cwt_fft()).
 *
 * @param config  CWT configuration
 * @param signal  Input signal [signal_len]
 * @return 0 on success, -1 on error
 *
 * Complexity: O(num_scales * signal_len^2)
 */
int cwt_direct(const wavelet_cwt_config_t *config, const double *signal);

/**
 * @brief L5: Compute CWT via FFT-based convolution
 *
 * Exploits the convolution theorem: convolution in time
 * is multiplication in frequency.
 *
 * CWT(a,b) = IFFT( FFT(x) * conj(FFT(psi_a)) * sqrt(a) )
 *
 * The FFT of the scaled wavelet psi_a[k] = psi(k/a)/sqrt(a)
 * is precomputed for efficiency.
 *
 * @param config  CWT configuration
 * @param signal  Input signal [signal_len]
 * @return 0 on success, -1 on error
 *
 * Reference: Torrence & Compo (1998) §3c
 * Complexity: O(num_scales * N * log N)
 */
int cwt_fft(const wavelet_cwt_config_t *config, const double *signal);

/**
 * @brief L3: Get CWT coefficient at a specific scale and translation
 *
 * Returns CWT(a_i, b_j) where a_i = scales[i], b_j = j.
 */
double cwt_get_coeff(const wavelet_cwt_config_t *config,
                     int scale_idx, int trans_idx);

/**
 * @brief L4: Compute the wavelet admissibility constant
 *
 * C_psi = integral_{-inf}^{inf} |Psi(omega)|^2 / |omega| d omega
 *
 * For a valid wavelet, C_psi must be finite.
 * This is computed numerically via FFT.
 *
 * @param family  Wavelet family
 * @return C_psi value, or -1 if not admissible
 *
 * Reference: Daubechies (1992) §1.3, Eq. (1.3.1)
 */
double cwt_admissibility_constant(wavelet_family_t family);

/**
 * @brief L6: CWT scalogram (power spectrum)
 *
 * Scalogram = |CWT(a,b)|^2
 *
 * This is the wavelet analog of the spectrogram.
 * Used in time-frequency analysis.
 */
void cwt_scalogram(const wavelet_cwt_config_t *config,
                   const double *cwt_coeff,
                   double *scalogram_out);

/**
 * @brief L6: CWT phase
 */
void cwt_phase(const wavelet_cwt_config_t *config,
               const double *cwt_coeff,
               double *phase_out);

/**
 * @brief L6: Extract ridge (instantaneous frequency)
 *
 * For each time b, find the scale a that maximizes |CWT(a,b)|.
 * The instantaneous frequency is inversely proportional to a.
 *
 * Reference: Carmona, Hwang, Torresani (1999), IEEE TSP
 */
void cwt_ridge(const wavelet_cwt_config_t *config,
               const double *cwt_coeff,
               double *ridge_scales);

#ifdef __cplusplus
}
#endif

#endif /* CWT_CONTINUOUS_H */
