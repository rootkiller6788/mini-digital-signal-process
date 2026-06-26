/**
 * @file dtsignal_dft.h
 * @brief Discrete Fourier Transform (DFT) ? Fundamentals
 *
 * Reference: Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed, Ch. 8-9
 *            Proakis & Manolakis, "Digital Signal Processing", 4th ed, Ch. 7
 *
 * The DFT is the workhorse of digital signal processing ? the bridge
 * between the theoretical DTFT (continuous in frequency) and practical
 * computation on finite-length sequences.
 *
 * @defgroup L1-Definitions DFT Fundamentals
 * - N-point DFT: X[k] = sum_{n=0}^{N-1} x[n] * W_N^{k*n}
 *   where W_N = e^{-j*2*pi/N} is the N-th root of unity
 * - Inverse DFT: x[n] = (1/N) * sum_{k=0}^{N-1} X[k] * W_N^{-k*n}
 * - DFT as sampled DTFT: X[k] = X(e^{j*2*pi*k/N})
 * - Frequency resolution: Delta_f = fs/N Hz
 * - Bin k corresponds to frequency f_k = k * fs/N
 *
 * @defgroup L2-CoreConcepts DFT Properties
 * - Linearity: DFT{a*x1 + b*x2} = a*DFT{x1} + b*DFT{x2}
 * - Time shift: DFT{x[n-n0]} = W_N^{k*n0} * X[k]
 * - Frequency shift: DFT{W_N^{-k0*n} * x[n]} = X[k-k0]
 * - Conjugation: DFT{x*[n]} = X*[N-k] for real x[n]
 * - Parseval: sum |x[n]|^2 = (1/N) * sum |X[k]|^2
 * - Duality: DFT{X[n]} = N*x[-k] (up to scaling and reversal)
 *
 * @defgroup L3-MathStructures DFT as Unitary Transform
 * - DFT matrix F_N: (F_N)_{kn} = W_N^{kn} / sqrt(N)
 * - F_N is unitary: F_N * F_N^H = I
 * - Eigenvalues of F_N: {1, -1, j, -j} (period-4 property)
 *
 * @defgroup L4-FundamentalLaws Theorems
 * - Fourier inversion theorem for DFT
 * - Convolution theorem for DFT (circular): DFT{x (N) h} = X[k] * H[k]
 * - Parseval's theorem for DFT
 */

#ifndef DTSIGNAL_DFT_H
#define DTSIGNAL_DFT_H

#include "dtsignal_types.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L5: DFT Computation (Direct Method)
 * ============================================================================ */

/**
 * @brief Compute N-point DFT by direct summation
 *
 * X[k] = sum_{n=0}^{N-1} x[n] * exp(-j*2*pi*k*n/N),  k = 0..N-1
 *
 * Complexity: O(N^2) ? direct matrix-vector multiplication.
 * This is the reference implementation for verification of FFT algorithms.
 *
 * The DFT computes N equally-spaced samples of the DTFT on the unit circle:
 *   X[k] = X(e^{j*omega_k}) where omega_k = 2*pi*k/N
 *
 * @param x  Input sequence (length N)
 * @param N  DFT length (N >= length of x, zero-padded if longer)
 * @return DFT result of length N, caller must free
 */
dtsignal_dft_result_t* dtsignal_dft_direct(const dtsignal_real_t *x, int N);

/**
 * @brief Compute inverse DFT by direct summation
 *
 * x[n] = (1/N) * sum_{k=0}^{N-1} X[k] * exp(+j*2*pi*k*n/N),  n = 0..N-1
 *
 * Complexity: O(N^2)
 * Verifies that DFT and IDFT are exact inverses (up to numerical precision).
 *
 * @param X  DFT coefficients (length N)
 * @return Time-domain sequence of length N, caller must free
 */
dtsignal_real_t* dtsignal_idft_direct(const dtsignal_complex_t *X, int N);

/**
 * @brief Compute DFT of a real-valued sequence, exploiting conjugate symmetry
 *
 * For real x[n], X[k] = X*[N-k] (conjugate symmetry).
 * This implementation computes only the first N/2+1 bins and fills the rest
 * via symmetry, roughly halving computation cost.
 *
 * @param x  Real input sequence
 * @param N  DFT length
 * @return DFT result with conjugate symmetry enforced
 */
dtsignal_dft_result_t* dtsignal_dft_real_symmetric(const dtsignal_real_t *x,
                                                     int N);

/* ============================================================================
 * L3: DFT Properties ? Verification Functions
 * ============================================================================ */

/**
 * @brief Verify DFT linearity property
 *
 * DFT{a*x1 + b*x2} = a*DFT{x1} + b*DFT{x2}
 *
 * Returns the maximum absolute difference between left and right sides
 * across all frequency bins.
 *
 * @param x1  First sequence
 * @param x2  Second sequence
 * @param a   Scalar multiplier for x1
 * @param b   Scalar multiplier for x2
 * @return Maximum error (should be < 1e-12 for exact linearity)
 */
double dtsignal_dft_verify_linearity(const dtsignal_real_t *x1,
                                      const dtsignal_real_t *x2,
                                      double a, double b);

/**
 * @brief Verify DFT time-shift property
 *
 * DFT{x[((n-n0))_N]} = W_N^{k*n0} * X[k]
 *
 * where ((n))_N denotes modulo-N indexing (circular shift).
 * The DFT of a circularly-shifted sequence acquires a linear phase factor.
 *
 * Returns maximum error between the DFT of the shifted sequence and
 * the phase-rotated original DFT.
 *
 * @param x   Input sequence
 * @param n0  Circular shift amount
 * @return Maximum error
 */
double dtsignal_dft_verify_time_shift(const dtsignal_real_t *x, int n0);

/**
 * @brief Verify DFT frequency-shift (modulation) property
 *
 * DFT{W_N^{-k0*n} * x[n]} = X[((k-k0))_N]
 *
 * Multiplying by a complex exponential in time shifts the spectrum.
 * This is the basis of frequency-division multiplexing.
 *
 * @param x   Input sequence
 * @param k0  Frequency shift in bins
 * @return Maximum error
 */
double dtsignal_dft_verify_freq_shift(const dtsignal_real_t *x, int k0);

/**
 * @brief Verify Parseval's theorem for the DFT
 *
 * sum_{n=0}^{N-1} |x[n]|^2 = (1/N) * sum_{k=0}^{N-1} |X[k]|^2
 *
 * Energy is conserved between time and frequency domains.
 * Returns the relative difference between the two energy computations.
 *
 * @param x  Input sequence
 * @return Relative energy error
 */
double dtsignal_dft_verify_parseval(const dtsignal_real_t *x);

/**
 * @brief Verify DFT convolution theorem (circular)
 *
 * DFT_N{x (N) h} = DFT_N{x} * DFT_N{h}  (element-wise product)
 *
 * Circular convolution in time corresponds to multiplication
 * in frequency. This is the theoretical foundation for fast
 * convolution algorithms.
 *
 * @param x  First sequence
 * @param h  Second sequence
 * @return Maximum error between DFT of circular convolution
 *         and product of DFTs
 */
double dtsignal_dft_verify_convolution_theorem(const dtsignal_real_t *x,
                                                const dtsignal_real_t *h);

/* ============================================================================
 * L5: Spectral Analysis Tools
 * ============================================================================ */

/**
 * @brief Generate a window function of specified type and length
 *
 * Window functions taper the signal at its boundaries to reduce
 * spectral leakage in DFT analysis. Each window offers a different
 * trade-off between main-lobe width (frequency resolution) and
 * side-lobe level (leakage suppression).
 *
 * All windows are symmetric: w[n] = w[N-1-n]
 * Normalized to unity peak gain: max(w[n]) = 1
 *
 * Coherent gain: CG = (1/N) * sum w[n]
 * Noise bandwidth: ENBW = N * sum w[n]^2 / (sum w[n])^2
 *
 * @param type    Window type
 * @param N       Window length
 * @param beta    Kaiser beta parameter (used only for WINDOW_KAISER)
 * @return Window sequence of length N, caller must free
 */
dtsignal_real_t* dtsignal_window(dtsignal_window_type_t type, int N,
                                  double beta);

/**
 * @brief Apply a window function to a sequence (in-place)
 *
 * x_windowed[n] = w[n] * x[n]
 *
 * This is the standard procedure before computing the DFT to
 * mitigate spectral leakage caused by the implicit rectangular
 * window of finite-length data.
 *
 * Trade-off:
 *   Rectangular: best resolution, worst leakage (-13.3 dB side lobes)
 *   Hann: good leakage suppression (-31.5 dB), wider main lobe
 *   Blackman: best leakage suppression (-58.1 dB), widest main lobe
 *
 * @param x       Input/output sequence (modified in place)
 * @param window  Window sequence (must be same length)
 * @return DTSIGNAL_OK or error
 */
int dtsignal_apply_window(dtsignal_real_t *x, const dtsignal_real_t *window);

/**
 * @brief Compute magnitude spectrum in dB
 *
 * |X[k]|_dB = 20 * log10(|X[k]|)
 *
 * Normalized such that the maximum magnitude is 0 dB.
 * Values below noise_floor_dB are clamped.
 *
 * @param X               DFT result
 * @param normalize       If true, normalize to 0 dB peak
 * @param noise_floor_dB  Floor value for log display (e.g., -120)
 * @return Magnitude spectrum in dB, length N, caller must free
 */
double* dtsignal_magnitude_spectrum_db(const dtsignal_dft_result_t *X,
                                        bool normalize, double noise_floor_dB);

/**
 * @brief Compute phase spectrum
 *
 * phase[k] = atan2(imag(X[k]), real(X[k]))
 *
 * Phase is unwrapped to remove 2*pi discontinuities for
 * continuous display and group delay computation.
 *
 * @param X        DFT result
 * @param unwrap   If true, apply phase unwrapping
 * @return Phase spectrum in radians, length N
 */
double* dtsignal_phase_spectrum(const dtsignal_dft_result_t *X, bool unwrap);

/**
 * @brief Analyze spectral leakage
 *
 * Computes the ratio of energy in side lobes to energy in the
 * main lobe, quantifying the amount of spectral leakage for
 * a given window function applied to a pure sinusoid.
 *
 * Spectral leakage occurs because the DFT implicitly assumes
 * periodic extension of the input, and discontinuities at the
 * boundaries create broadband noise in the frequency domain.
 *
 * @param x       Input sequence (should be a pure sinusoid for this test)
 * @param window  Window function applied (NULL = rectangular)
 * @return Spectral leakage ratio (side_lobe_energy / main_lobe_energy)
 */
double dtsignal_spectral_leakage(const dtsignal_real_t *x,
                                  const dtsignal_real_t *window);

/**
 * @brief Zero-pad a sequence for DFT spectral interpolation
 *
 * Zero-padding increases the number of DFT frequency samples
 * (interpolating the DTFT) without changing the underlying
 * continuous spectrum. This provides a smoother spectral display
 * but does NOT increase frequency resolution.
 *
 * Resolution is determined by data length: Delta_f = fs/N_original
 * Zero-padding to M > N provides M-point DTFT sampling.
 *
 * @param x         Original sequence (length N)
 * @param new_len   Desired length after zero-padding (M >= N)
 * @return Zero-padded sequence of length new_len
 */
dtsignal_real_t* dtsignal_zero_pad(const dtsignal_real_t *x, int new_len);

/**
 * @brief Goertzel algorithm ? efficient single-bin DFT computation
 *
 * Computes X[k] for a single frequency bin k using a second-order
 * IIR filter structure, requiring only 2*N real multiplies per bin
 * (vs. 4*N for direct complex DFT).
 *
 * Recurrence:
 *   s[n] = 2*cos(2*pi*k/N) * s[n-1] - s[n-2] + x[n]
 *   X[k] = s[N-1] - W_N^k * s[N-2]
 *
 * Goertzel is ideal for DTMF (touch-tone) decoding where only
 * a few specific frequency bins need to be monitored.
 *
 * Complexity: O(N) per frequency bin
 *
 * @param x  Input sequence
 * @param k  Frequency bin index (0 <= k <= N-1)
 * @return Complex DFT value X[k]
 */
double complex dtsignal_goertzel(const dtsignal_real_t *x, int k);

/**
 * @brief Compute frequency axis labels for DFT bins
 *
 * f[k] = k * fs / N,  for k = 0, 1, ..., N-1
 *
 * For real-valued signals, only bins 0..N/2 are unique
 * (the rest are conjugate symmetric).
 *
 * @param N   DFT length
 * @param fs  Sampling rate (Hz)
 * @return Frequency values for each bin (length N), caller must free
 */
double* dtsignal_dft_frequencies(int N, double fs);

/**
 * @brief Find peaks in magnitude spectrum
 *
 * Identifies local maxima in the magnitude spectrum, useful for
 * harmonic analysis, pitch detection, and spectral feature extraction.
 *
 * A peak at bin k satisfies: |X[k]| > |X[k-1]| AND |X[k]| >= |X[k+1]|
 *
 * @param X            DFT result
 * @param threshold    Minimum magnitude for peak detection (linear)
 * @param peak_bins    Output: array of detected peak bin indices
 * @param max_peaks    Maximum number of peaks to detect
 * @return Number of peaks found
 */
int dtsignal_find_spectral_peaks(const dtsignal_dft_result_t *X,
                                  double threshold,
                                  int *peak_bins, int max_peaks);

#ifdef __cplusplus
}
#endif

#endif /* DTSIGNAL_DFT_H */
