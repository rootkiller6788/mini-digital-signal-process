/**
 * @file dtsignal_sampling.h
 * @brief Sampling, Reconstruction, and Quantization API
 *
 * Reference: Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed, Ch. 4
 *            Proakis & Manolakis, "Digital Signal Processing", 4th ed, Ch. 6
 *
 * The bridge between continuous-time and discrete-time signal processing.
 * Sampling converts analog signals to discrete sequences; reconstruction
 * recovers the analog signal from its samples.
 *
 * @defgroup L1-Definitions Sampling Theory
 * - Ideal sampling: x[n] = x_c(n*Ts), Ts = 1/fs
 * - Nyquist rate: fs_min = 2*f_max samples/second
 * - Nyquist frequency: f_N = fs/2 (folding frequency)
 * - Aliasing: spectral overlap when fs < 2*f_max
 * - Quantization: mapping continuous amplitude to discrete levels
 * - Quantization error: e[n] = x_q[n] - x[n], modeled as uniform white noise
 * - SNR: 6.02*B + 1.76 dB for full-scale sinusoid with B-bit quantization
 *
 * @defgroup L2-CoreConcepts Sampling Theorems
 * - Sampling theorem (Nyquist-Shannon): A bandlimited signal can be
 *   exactly reconstructed from its samples if fs > 2*f_max
 * - Reconstruction formula: x_c(t) = sum x[n] * sinc((t-n*Ts)/Ts)
 * - Zero-order hold (ZOH): staircase reconstruction
 * - First-order hold (FOH): linear interpolation reconstruction
 *
 * @defgroup L4-FundamentalLaws Fundamental Theorems
 * - Nyquist-Shannon sampling theorem
 * - Poisson summation formula: relationship between CTFT and DTFT
 * - Quantization noise model: sigma_e^2 = Delta^2 / 12
 */

#ifndef DTSIGNAL_SAMPLING_H
#define DTSIGNAL_SAMPLING_H

#include "dtsignal_types.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L2: Sampling Methods
 * ============================================================================ */

/**
 * @brief Ideal sampling of a continuous-time signal
 *
 * x[n] = x_c(n*Ts) where Ts = 1/fs
 *
 * In the frequency domain: X(e^{j*omega}) = (1/Ts) * sum X_c(j*(omega/Ts - 2*pi*k/Ts))
 *
 * This function simulates ideal sampling by evaluating a mathematical
 * model of the continuous-time signal (provided as a function pointer)
 * at discrete time instants.
 *
 * Provided model: x_c(t) = A * cos(2*pi*f0*t + phi) + A * cos(2*pi*2*f0*t + phi/2)
 * (two-tone test signal for verification)
 *
 * @param length   Number of samples to generate
 * @param fs       Sampling rate in Hz
 * @param f0       Fundamental frequency in Hz
 * @param A        Amplitude
 * @param phi      Phase in radians
 * @return Sampled discrete-time sequence
 */
dtsignal_real_t* dtsignal_sample_sinusoid(int length, double fs,
                                           double f0, double A, double phi);

/**
 * @brief Sample a multi-tone continuous-time signal
 *
 * x_c(t) = sum_{k=0}^{N_tones-1} A_k * cos(2*pi*f_k*t + phi_k)
 *
 * This models a general bandlimited signal with known spectral content,
 * useful for testing sampling theorem compliance and aliasing effects.
 *
 * @param length   Number of samples
 * @param fs       Sampling rate (Hz)
 * @param freqs    Array of tone frequencies (Hz)
 * @param amps     Array of tone amplitudes
 * @param phases   Array of tone phases (rad)
 * @param ntones   Number of tones
 * @return Sampled sequence
 */
dtsignal_real_t* dtsignal_sample_multitone(int length, double fs,
                                            const double *freqs,
                                            const double *amps,
                                            const double *phases,
                                            int ntones);

/**
 * @brief Simulate zero-order hold (ZOH) sampling
 *
 * ZOH holds each sample value constant for the entire sampling period:
 *   x_zoh(t) = x[n] for n*Ts <= t < (n+1)*Ts
 *
 * Frequency response of ZOH: H_zoh(j*Omega) = Ts * e^{-j*Omega*Ts/2} * sinc(Omega*Ts/2)
 *
 * This introduces amplitude distortion (sinc rolloff) that must be
 * compensated in reconstruction.
 *
 * @param x    Input discrete-time sequence
 * @param up   Upsampling factor for continuous-time simulation
 * @return ZOH-reconstructed waveform (length = up * N)
 */
dtsignal_real_t* dtsignal_zoh_reconstruct(const dtsignal_real_t *x, int up);

/**
 * @brief Simulate first-order hold (FOH) reconstruction
 *
 * Linear interpolation between consecutive samples:
 *   x_foh(t) = x[n] + (x[n+1]-x[n]) * (t-n*Ts)/Ts
 *
 * Frequency response: H_foh(j*Omega) = Ts * sinc^2(Omega*Ts/2)
 *
 * Better reconstruction than ZOH but still requires compensation.
 *
 * @param x    Input discrete-time sequence
 * @param up   Upsampling factor for visualization
 * @return FOH-reconstructed waveform
 */
dtsignal_real_t* dtsignal_foh_reconstruct(const dtsignal_real_t *x, int up);

/* ============================================================================
 * L4: Nyquist Sampling Theorem ? Analysis
 * ============================================================================ */

/**
 * @brief Compute Nyquist sampling parameters
 *
 * Given the maximum frequency component f_max of an analog signal,
 * computes the minimum sampling rate (Nyquist rate) and checks
 * whether a given sampling rate f_s is sufficient.
 *
 * Nyquist-Shannon Sampling Theorem (1949):
 *   A continuous-time bandlimited signal with maximum frequency f_max
 *   can be exactly reconstructed from its samples if and only if
 *   f_s > 2*f_max (strict inequality for practical purposes).
 *
 * @param f_max  Maximum frequency in signal (Hz)
 * @param fs     Actual sampling rate to check (Hz)
 * @return Nyquist analysis result
 */
dtsignal_nyquist_result_t dtsignal_nyquist_analysis(double f_max, double fs);

/**
 * @brief Compute the aliased frequency for a given input frequency
 *
 * When sampling at rate fs, a frequency component at f (with f > fs/2)
 * will alias to:
 *   f_alias = |f - k*fs|  for integer k such that f_alias in [0, fs/2]
 *
 * Equivalently: f_alias = |f mod fs| if < fs/2, else fs - |f mod fs|
 *
 * This demonstrates the "folding" property of the Nyquist frequency.
 *
 * @param f   Input analog frequency (Hz)
 * @param fs  Sampling rate (Hz)
 * @return Aliased frequency in range [0, fs/2]
 */
double dtsignal_aliased_frequency(double f, double fs);

/**
 * @brief Detect aliasing in a sampled signal
 *
 * Compares the spectral content of the sampled signal against
 * the Nyquist limit. Returns true if energy is detected above fs/2
 * (indicating potential aliasing).
 *
 * Analyzes by evaluating DTFT at finely-spaced frequency points
 * and checking for non-negligible content near/above Nyquist.
 *
 * @param x   Sampled sequence
 * @param fs  Sampling rate used to acquire x (Hz)
 * @return true if aliasing is detected
 */
bool dtsignal_detect_aliasing(const dtsignal_real_t *x, double fs);

/* ============================================================================
 * L5: Signal Reconstruction
 * ============================================================================ */

/**
 * @brief Ideal bandlimited sinc interpolation (Whittaker-Shannon)
 *
 * Reconstructs intermediate values using the sinc interpolation formula:
 *   x_r(t) = sum_{n=0}^{N-1} x[n] * sinc((t - n*Ts) / Ts)
 *
 * where sinc(x) = sin(pi*x)/(pi*x) for x != 0, and sinc(0) = 1.
 *
 * This is the theoretically perfect reconstruction for bandlimited signals,
 * but requires infinite summation in practice ? truncation is needed.
 *
 * Complexity: O(N * npoints) per evaluation
 *
 * @param x        Sampled sequence
 * @param Ts       Sampling period (seconds)
 * @param t_start  Start time for reconstruction
 * @param t_end    End time for reconstruction
 * @param npoints  Number of reconstruction points
 * @return Reconstructed signal values at specified times
 */
dtsignal_real_t* dtsignal_sinc_reconstruct(const dtsignal_real_t *x,
                                            double Ts,
                                            double t_start, double t_end,
                                            int npoints);

/**
 * @brief Reconstruct a single sample value using sinc interpolation
 *
 * x(t) = sum_{n=0}^{N-1} x[n] * sinc((t - n*Ts) / Ts)
 *
 * Implements truncated sinc interpolation with a Kaiser window
 * to reduce Gibbs phenomenon. The number of terms used can be
 * limited via the half_width parameter for practical implementation.
 *
 * @param x          Sampled sequence
 * @param Ts         Sampling period
 * @param t          Time instant to reconstruct
 * @param half_width Number of samples to use on each side (practical truncation)
 * @return Reconstructed value at time t
 */
double dtsignal_sinc_interpolate(const dtsignal_real_t *x, double Ts,
                                  double t, int half_width);

/* ============================================================================
 * L5: Quantization
 * ============================================================================ */

/**
 * @brief Initialize a quantizer with given parameters
 *
 * For B bits and full-scale range [-Vfs, +Vfs]:
 *   Delta = 2*Vfs / (2^B - 1)  (using mid-tread characteristic)
 *   sigma_e^2 = Delta^2 / 12    (theoretical quantization noise variance)
 *
 * @param bits        Number of bits
 * @param full_scale  Full-scale voltage Vfs
 * @return Initialized quantizer
 */
dtsignal_quantizer_t dtsignal_quantizer_init(int bits, double full_scale);

/**
 * @brief Uniform mid-tread quantization
 *
 * Rounds each sample to the nearest quantization level.
 * Mid-tread: zero is a quantization level (no dead zone at zero).
 *
 * Quantization levels: q_k = (k - 2^{B-1}) * Delta, k = 0..2^B-1
 * Output is the quantized level index ? Delta (reconstructed value).
 *
 * Complexity: O(N)
 *
 * @param x   Input sequence
 * @param q   Quantizer parameters
 * @return Quantized sequence, caller must free
 */
dtsignal_real_t* dtsignal_quantize_uniform(const dtsignal_real_t *x,
                                            const dtsignal_quantizer_t *q);

/**
 * @brief Compute quantization error (noise) sequence
 *
 * e[n] = x_q[n] - x[n]
 *
 * Under the high-resolution assumption, e[n] is modeled as:
 *   - Uniformly distributed in [-Delta/2, +Delta/2]
 *   - White (uncorrelated in time)
 *   - Uncorrelated with the input signal
 *
 * @param x_original   Original (unquantized) sequence
 * @param x_quantized  Quantized sequence
 * @return Quantization error sequence
 */
dtsignal_real_t* dtsignal_quantization_error(const dtsignal_real_t *x_original,
                                              const dtsignal_real_t *x_quantized);

/**
 * @brief Compute Signal-to-Quantization-Noise Ratio (SQNR)
 *
 * SQNR_dB = 10 * log10(signal_power / quantization_noise_power)
 *
 * For a full-scale sinusoidal input with B-bit uniform quantization:
 *   SQNR_dB ? 6.02*B + 1.76 dB
 *
 * The formula derives from:
 *   Signal power = (Vfs)^2 / 2  (for full-scale sine)
 *   Noise power = Delta^2 / 12 = (2*Vfs/2^B)^2 / 12
 *   SQNR = (Vfs^2/2) / (4*Vfs^2/(12*2^{2B})) = (3/2) * 2^{2B}
 *   SQNR_dB = 6.02*B + 1.76
 *
 * @param x_original   Original sequence
 * @param x_quantized  Quantized sequence
 * @return SQNR in dB
 */
double dtsignal_sqnr(const dtsignal_real_t *x_original,
                     const dtsignal_real_t *x_quantized);

/**
 * @brief Compute theoretical SQNR for B-bit quantization
 *
 * SQNR_theoretical = 6.02*B + 1.76 + 10*log10(crest_factor)
 *
 * where crest factor = peak_power / average_power.
 * For sine: crest_factor = 1 (0 dB), SQNR = 6.02*B + 1.76
 *
 * @param B  Number of bits
 * @return Theoretical SQNR in dB
 */
double dtsignal_sqnr_theoretical(int B);

/* ============================================================================
 * L6: Sampling Rate Conversion
 * ============================================================================ */

/**
 * @brief Rational sampling rate conversion by factor L/M
 *
 * Changes the effective sampling rate from fs to (L/M)*fs.
 *
 * Process:
 *   1. Upsample by L (insert L-1 zeros)
 *   2. Lowpass filter (anti-imaging + anti-aliasing combined)
 *   3. Downsample by M (keep every M-th sample)
 *
 * The lowpass filter cutoff is: omega_c = pi / max(L, M)
 *
 * This is the foundation of multi-rate signal processing,
 * enabling efficient sample rate conversion without
 * going through the analog domain.
 *
 * @param x   Input sequence (sampled at fs)
 * @param L   Upsampling factor (numerator)
 * @param M   Downsampling factor (denominator)
 * @return Rate-converted sequence, caller must free
 */
dtsignal_real_t* dtsignal_rate_convert(const dtsignal_real_t *x,
                                        int L, int M);

#ifdef __cplusplus
}
#endif

#endif /* DTSIGNAL_SAMPLING_H */
