/*
 * @file    periodogram.h
 * @brief   Classical non-parametric spectrum estimation API.
 *
 * Provides periodogram, Welch, Bartlett, and Blackman-Tukey methods.
 *
 * Theory:
 *   Periodogram: P_per(w) = (1/N)|sum x[n]exp(-jwn)|^2
 *     - Asymptotically unbiased: E[P_per] -> P(w) as N->inf
 *     - Inconsistent: Var[P_per] -> P^2(w) as N->inf
 *   Welch: Average overlapped windowed periodograms, Var ~ P^2/K
 *   Bartlett: Average non-overlapped periodograms (special Welch)
 *   Blackman-Tukey: DFT of windowed ACF, smoother but limited resolution
 *
 * Knowledge: L1(PSD), L2(bias/variance), L3(DFT), L4(Wiener-Khinchin), L5(FFT)
 *
 * References:
 *   Schuster (1898) Terr. Magn. Atmos. Electr. 3:13-41
 *   Bartlett (1948) Nature 161:686-687
 *   Welch (1967) IEEE Trans. Audio Electroacoust. 15:70-73
 *   Blackman & Tukey (1958) The Measurement of Power Spectra, Dover
 *   Oppenheim & Schafer (2010) Discrete-Time Signal Processing, Ch.10
 */
#ifndef PERIODOGRAM_H
#define PERIODOGRAM_H

#include "spectrum_types.h"
#include <stddef.h>

/* Computes the Schuster periodogram using radix-2 FFT.
 * Parameters:
 *   x          - input signal (length N)
 *   nfft       - FFT size (>= N for zero-padding, must be power of 2)
 *   remove_mean - subtract DC mean before FFT (0=no, 1=yes)
 *   use_log    - output in dB scale (0=linear, 1=dB)
 *   result     - output PSD (caller must call sp_psd_free)
 * Returns 0 on success, -1 on error. */
int sp_periodogram(const sp_vector_t *x, size_t nfft, int remove_mean, int use_log, sp_psd_t *result);

/* Welch averaged periodogram with Hann window and overlap.
 * seg_len    - length of each segment (determines resolution)
 * overlap    - overlap fraction [0, 0.5, 0.75 typical]
 * win_type   - window type (0=rectangular, 1=Hann, 2=Hamming, etc.)
 * variance reduced by factor ~ 1/num_segments */
int sp_welch(const sp_vector_t *x, size_t seg_len, double overlap, int win_type, size_t nfft, int remove_mean, int use_log, sp_psd_t *result);

/* Bartlett method: average K non-overlapping periodograms.
 * num_segments - number of non-overlapping segments
 * variance ~ P^2/K, resolution = K/N (worse than single periodogram) */
int sp_bartlett(const sp_vector_t *x, size_t num_segments, size_t nfft, int remove_mean, int use_log, sp_psd_t *result);

/* Blackman-Tukey correlogram: DFT of windowed ACF.
 * max_lag - maximum autocorrelation lag (determines resolution)
 * nfft    - FFT size (>= 2*max_lag)
 * Uses Bartlett (triangular) lag window: w[k] = 1 - k/M
 * Advantage: smoother PSD; Disadvantage: limited resolution */
int sp_blackman_tukey(const sp_vector_t *x, size_t max_lag, size_t nfft, int use_log, sp_psd_t *result);

/* Integrate PSD using trapezoidal rule to compute total power. */
double sp_integrate_psd(const sp_psd_t *psd);

/* Free PSD resources allocated by estimation functions. */
void sp_psd_free(sp_psd_t *psd);

#endif /* PERIODOGRAM_H */
