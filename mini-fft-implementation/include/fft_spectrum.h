/**
 * @file fft_spectrum.h
 * @brief Spectral analysis: window functions, periodogram, Welch method
 *
 * Reference: Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed, Ch. 10.
 *            Welch, P.D. (1967), "The Use of Fast Fourier Transform for the
 *            Estimation of Power Spectra", IEEE Trans. Audio Electroacoust.
 *
 * Spectral analysis estimates the power distribution of a signal across
 * frequency. Key concepts:
 *   - Periodogram: |DFT(x)|^2 / N (basic, high variance)
 *   - Welch method: average periodograms of overlapping windowed segments
 *   - Windowing: reduces spectral leakage, trades resolution for dynamic range
 *
 * @defgroup L1-Definitions
 * - Power spectrum: P[k] = |X[k]|^2 / N (periodogram)
 * - Magnitude spectrum: M[k] = |X[k]|
 * - Phase spectrum: phi[k] = arg(X[k])
 * - Spectral leakage: energy from one frequency bin spreading to others
 * - Equivalent noise bandwidth (ENBW): noise power bandwidth of window
 * - Coherent gain: DC gain of window = (1/N) * sum w[n]
 * - Scalloping loss: max amplitude error due to frequency lying between bins
 *
 * @defgroup L2-CoreConcepts
 * - Periodogram: direct power spectrum estimate from one DFT
 * - Welch averaging: reduced-variance estimate via segment averaging
 * - Window function: multiplicative tapering to control side-lobes
 * - Main lobe width: frequency resolution (wider = less resolution)
 * - Side-lobe level: dynamic range (lower = better for weak signals)
 * - Zero-padding: interpolate spectrum (does not add information)
 */
#ifndef FFT_SPECTRUM_H
#define FFT_SPECTRUM_H

#include "fft_core.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * Window Functions
 * ============================================================================ */

/**
 * @brief Create a window object with precomputed coefficients
 *
 * Generates window coefficients w[n] for n=0..len-1 and computes
 * window metrics (coherent gain, ENBW).
 *
 * Window formulas:
 *   Hann:    w[n] = 0.5 * (1 - cos(2*pi*n/(N-1)))
 *   Hamming: w[n] = 0.54 - 0.46*cos(2*pi*n/(N-1))
 *   Blackman: w[n] = 0.42 - 0.5*cos(2*pi*n/(N-1)) + 0.08*cos(4*pi*n/(N-1))
 *   Kaiser:  w[n] = I0(beta*sqrt(1-(2n/(N-1)-1)^2)) / I0(beta)
 *   FlatTop: w[n] = sum_{k=0}^4 a_k*cos(2*pi*k*n/(N-1))
 *            a = [0.21557895, -0.41663158, 0.277263158, -0.083578947, 0.006947368]
 *   Bartlett: w[n] = 1 - |2n/(N-1) - 1|
 *   Blackman-Harris: 4-term, -92 dB side-lobes
 *   Nuttall: 4-term with continuous first derivative
 *
 * @param len   Window length (number of samples)
 * @param type  Window type
 * @param beta  Kaiser beta parameter (ignored for non-Kaiser windows)
 * @return      Window object (caller frees with window_destroy), or NULL
 */
window_obj_t *window_create(size_t len, window_type_t type, double beta);

/**
 * @brief Destroy a window object and free memory
 * @param win  Window to destroy (NULL-safe)
 */
void window_destroy(window_obj_t *win);

/**
 * @brief Apply window to a signal: y[n] = x[n] * w[n]
 *
 * Multiplication by a window in time domain corresponds to convolution
 * with the window's Fourier transform in frequency domain.
 *
 * @param x     Input signal, length N
 * @param win   Window coefficients, length N
 * @param y     Output (windowed) signal, length N (pre-allocated)
 * @param N     Signal length
 */
void window_apply(const double *x, const window_obj_t *win, double *y, size_t N);

/**
 * @brief Apply window to complex signal
 * @param x     Input complex signal, length N
 * @param win   Window object
 * @param y     Output complex signal (pre-allocated)
 * @param N     Signal length
 */
void window_apply_complex(const fft_complex_t *x, const window_obj_t *win,
                           fft_complex_t *y, size_t N);

/**
 * @brief Compute Kaiser beta for given side-lobe attenuation
 *
 * Empirical formula (Oppenheim & Schafer, Eq. 10.46):
 *   A <= 21 dB:  beta = 0
 *   21 < A <= 50: beta = 0.5842*(A-21)^0.4 + 0.07886*(A-21)
 *   A > 50:  beta = 0.1102*(A - 8.7)
 *
 * @param attenuation_db  Desired side-lobe attenuation in dB (> 0)
 * @return                Kaiser beta parameter
 */
double window_kaiser_beta(double attenuation_db);

/**
 * @brief Estimate Kaiser window length from specifications
 *
 * N ≈ (A - 8) / (2.285 * delta_w)  where delta_w = transition width in rad/sample
 * (Oppenheim & Schafer, Eq. 10.47)
 *
 * @param attenuation_db   Stopband attenuation in dB
 * @param transition_width Transition width in rad/sample (normalized frequency)
 * @return                 Estimated required window length
 */
size_t window_kaiser_order(double attenuation_db, double transition_width);

/* ============================================================================
 * Spectrum Computation
 * ============================================================================ */

/**
 * @brief Create a spectrum object for holding analysis results
 *
 * Allocates storage for magnitude, phase, and power arrays of
 * length N/2+1 (one-sided spectrum for real input).
 *
 * @param N            FFT size
 * @param sample_rate  Sampling rate in Hz
 * @return             Spectrum object (caller frees with spectrum_destroy)
 */
spectrum_t *spectrum_create(size_t N, double sample_rate);

/**
 * @brief Destroy a spectrum object
 * @param spec  Spectrum to destroy (NULL-safe)
 */
void spectrum_destroy(spectrum_t *spec);

/**
 * @brief Compute one-sided power spectrum from complex FFT output
 *
 * For real input, X[k] for k=1..N/2-1 gives power in positive frequencies.
 * DC (k=0) and Nyquist (k=N/2) are real-valued.
 *
 * P[0] = |X[0]|^2 / N
 * P[k] = 2*|X[k]|^2 / N   for k=1..N/2-1  (factor 2 for energy conservation)
 * P[N/2] = |X[N/2]|^2 / N
 *
 * @param X     Complex FFT output (length N)
 * @param N     FFT size
 * @param spec  Spectrum object to fill (pre-created with spectrum_create)
 */
void spectrum_compute_power(const fft_complex_t *X, size_t N, spectrum_t *spec);

/**
 * @brief Compute periodogram: power spectrum estimate from one data block
 *
 * 1. Apply window to data
 * 2. Compute FFT
 * 3. Compute power spectrum from FFT bins
 * 4. Normalize by window energy for unbiased estimate
 *
 * P_periodogram[k] = |FFT(x*w)|^2 / (N * U)
 * where U = (1/N) * sum w[n]^2 is the window energy correction factor.
 *
 * @param x           Real input signal, length N
 * @param N           Signal length
 * @param win         Window to apply (NULL = rectangular)
 * @param spec        Output spectrum (pre-created, may have different FFT size)
 * @param pad_to      FFT size (>= N, zero-padded if > N). 0 = next_pow2(N)
 * @return            0 on success, -1 on error
 */
int spectrum_periodogram(const double *x, size_t N,
                          const window_obj_t *win,
                          spectrum_t *spec,
                          size_t pad_to);

/**
 * @brief Welch power spectral density estimate
 *
 * Divides signal into overlapping segments, computes periodogram of each,
 * averages for reduced variance (vs single periodogram).
 *
 * Parameters:
 *   segment_len: length of each segment (e.g., N/4 or N/8)
 *   overlap: fraction of overlap (0.5 = 50% overlap, typical)
 *
 * Variance reduction: var(P_welch) ≈ var(P_periodogram) / K
 * where K ≈ (L - segment_len) / (segment_len * (1-overlap)) ~ number of segments.
 *
 * @param x            Real input signal, length L
 * @param L            Signal length
 * @param segment_len  Length of each Welch segment
 * @param overlap      Overlap fraction [0, 1), typically 0.5
 * @param win_type     Window type for segments
 * @param spec         Output spectrum (pre-created)
 * @return             0 on success, -1 on error
 */
int spectrum_welch(const double *x, size_t L,
                    size_t segment_len, double overlap,
                    window_type_t win_type,
                    spectrum_t *spec);

/**
 * @brief Find peak frequencies in a spectrum
 *
 * Identifies local maxima in the power spectrum that exceed a threshold
 * relative to the maximum peak. Returns up to max_peaks frequencies.
 *
 * @param spec        Input power spectrum
 * @param peaks_hz    Output peak frequencies in Hz (pre-allocated, size max_peaks)
 * @param peak_power  Output peak power values (pre-allocated, size max_peaks)
 * @param max_peaks   Maximum number of peaks to find
 * @param threshold_db Peaks below max_peak - threshold_db are ignored
 * @return            Number of peaks found
 */
int spectrum_find_peaks(const spectrum_t *spec,
                         double *peaks_hz, double *peak_power,
                         int max_peaks, double threshold_db);

/**
 * @brief Compute signal statistics from time-domain samples
 *
 * @param x     Real input signal, length N
 * @param N     Signal length
 * @param stats Output statistics (pre-allocated)
 */
void signal_compute_stats(const double *x, size_t N, signal_stats_t *stats);

#ifdef __cplusplus
}
#endif

#endif /* FFT_SPECTRUM_H */
