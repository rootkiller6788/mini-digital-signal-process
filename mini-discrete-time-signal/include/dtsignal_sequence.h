/**
 * @file dtsignal_sequence.h
 * @brief Discrete-Time Sequence Operations API
 *
 * Reference: Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed, Ch. 2
 *            Proakis & Manolakis, "Digital Signal Processing", 4th ed, Ch. 2
 *
 * This module implements fundamental operations on discrete-time sequences.
 * Each function corresponds to a well-defined mathematical operation on
 * sequences x[n], y[n] defined over integer index n.
 *
 * @defgroup L1-Definitions Sequence Operations
 * - Unit sample (impulse): delta[n] = 1 if n=0 else 0
 * - Unit step: u[n] = 1 if n>=0 else 0
 * - Real exponential: x[n] = A * alpha^n for n>=0
 * - Complex exponential: x[n] = A * e^{j*(omega*n+phi)}
 * - Sinusoid: x[n] = A * cos(omega*n + phi)
 * - Energy: E = sum |x[n]|^2
 * - Average power: P = lim (1/(2N+1)) * sum |x[n]|^2
 * - Periodic sequence: x[n] = x[n+N] for all n, N is period
 * - Even part: x_e[n] = (x[n] + x[-n]) / 2
 * - Odd part: x_o[n] = (x[n] - x[-n]) / 2
 *
 * @defgroup L2-CoreConcepts Sequence Properties
 * - Time shift (delay): y[n] = x[n - n0]
 * - Time reversal: y[n] = x[-n]
 * - Amplitude scaling: y[n] = A * x[n]
 * - Sequence addition: y[n] = x1[n] + x2[n]
 * - Sequence multiplication: y[n] = x1[n] * x2[n]
 * - Accumulation (discrete-time integrator): y[n] = sum_{k=-inf}^{n} x[k]
 * - First difference (discrete-time differentiator): y[n] = x[n] - x[n-1]
 *
 * @defgroup L5-Algorithms Sequence Generation
 * - Basic waveform synthesis (sine, square, sawtooth, chirp)
 * - Upsampling: insert L-1 zeros between samples
 * - Downsampling: keep every M-th sample
 */

#ifndef DTSIGNAL_SEQUENCE_H
#define DTSIGNAL_SEQUENCE_H

#include "dtsignal_types.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * Memory Management
 * ============================================================================ */

/** Allocate a real sequence of given length, zero-initialized */
dtsignal_real_t* dtsignal_create_real(int length);

/** Allocate a complex sequence of given length, zero-initialized */
dtsignal_complex_t* dtsignal_create_complex(int length);

/** Free a real sequence */
void dtsignal_free_real(dtsignal_real_t *seq);

/** Free a complex sequence */
void dtsignal_free_complex(dtsignal_complex_t *seq);

/** Deep-copy a real sequence */
dtsignal_real_t* dtsignal_copy_real(const dtsignal_real_t *src);

/** Deep-copy a complex sequence */
dtsignal_complex_t* dtsignal_copy_complex(const dtsignal_complex_t *src);

/* ============================================================================
 * L1: Elementary Sequence Generation
 * ============================================================================ */

/**
 * @brief Generate a unit sample (Kronecker delta) sequence
 * delta[n - n0] = 1 at n=n0, 0 elsewhere
 * @param length  Total sequence length
 * @param n0      Index of the impulse (0-based)
 * @return Allocated sequence, caller must free
 */
dtsignal_real_t* dtsignal_unit_sample(int length, int n0);

/**
 * @brief Generate a unit step sequence
 * u[n - n0] = 1 for n >= n0, 0 for n < n0
 * @param length  Total sequence length
 * @param n0      Step onset index
 * @return Allocated sequence
 */
dtsignal_real_t* dtsignal_unit_step(int length, int n0);

/**
 * @brief Generate a real exponential sequence
 * x[n] = A * alpha^n  for n >= 0
 * Stability: bounded iff |alpha| <= 1
 * @param length  Sequence length
 * @param A       Amplitude scale factor
 * @param alpha   Base of exponential
 * @return Allocated sequence
 */
dtsignal_real_t* dtsignal_real_exponential(int length, double A, double alpha);

/**
 * @brief Generate a complex exponential sequence
 * x[n] = A * e^{j*(omega0*n + phi)} = A*cos(omega0*n+phi) + j*A*sin(omega0*n+phi)
 * Periodic iff omega0/(2*pi) is rational
 * @param length  Sequence length
 * @param A       Amplitude
 * @param omega0  Digital frequency (rad/sample)
 * @param phi     Phase offset (rad)
 * @return Allocated complex sequence
 */
dtsignal_complex_t* dtsignal_complex_exponential(int length, double A,
                                                  double omega0, double phi);

/**
 * @brief Generate a sinusoidal sequence
 * x[n] = A * cos(omega0*n + phi)
 * @param length  Sequence length
 * @param A       Amplitude
 * @param omega0  Digital frequency (rad/sample), 0 <= omega0 <= pi
 * @param phi     Phase offset (rad)
 * @return Allocated real sequence
 */
dtsignal_real_t* dtsignal_sinusoid(int length, double A, double omega0,
                                    double phi);

/**
 * @brief Generate a linear chirp sequence
 * x[n] = A * cos(2*pi*(f0*n/fs + (k/2)*(n/fs)^2))
 * Instantaneous frequency sweeps from f0 to f0 + k*T
 * @param length  Sequence length
 * @param A       Amplitude
 * @param f0      Start frequency (Hz)
 * @param f1      End frequency (Hz)
 * @param fs      Sampling rate (Hz)
 * @return Allocated real sequence
 */
dtsignal_real_t* dtsignal_chirp(int length, double A, double f0, double f1,
                                 double fs);

/* ============================================================================
 * L2: Sequence Transformations
 * ============================================================================ */

/**
 * @brief Time shift: y[n] = x[n - shift]
 * Positive shift = delay (shift right), negative = advance (shift left)
 * Zero-padded at boundaries.
 * @param x      Input sequence
 * @param shift  Number of samples to shift
 * @return Shifted sequence (same length), caller must free
 */
dtsignal_real_t* dtsignal_shift(const dtsignal_real_t *x, int shift);

/**
 * @brief Time reversal: y[n] = x[N-1-n] for n = 0..N-1
 * Corresponds to replacing z by z^{-1} in Z-domain.
 * @param x  Input sequence
 * @return Reversed sequence, caller must free
 */
dtsignal_real_t* dtsignal_reverse(const dtsignal_real_t *x);

/**
 * @brief Amplitude scaling: y[n] = gain * x[n]
 * @param x     Input sequence
 * @param gain  Scale factor
 * @return Scaled sequence, caller must free
 */
dtsignal_real_t* dtsignal_scale(const dtsignal_real_t *x, double gain);

/**
 * @brief Element-wise addition: y[n] = x1[n] + x2[n]
 * Sequences must have same length.
 * @return Result sequence, or NULL on shape mismatch
 */
dtsignal_real_t* dtsignal_add(const dtsignal_real_t *x1,
                               const dtsignal_real_t *x2);

/**
 * @brief Element-wise multiplication: y[n] = x1[n] * x2[n]
 * Represents amplitude modulation (windowing) in time domain,
 * or circular convolution in frequency domain.
 * @return Result sequence, or NULL on shape mismatch
 */
dtsignal_real_t* dtsignal_multiply(const dtsignal_real_t *x1,
                                    const dtsignal_real_t *x2);

/**
 * @brief Accumulation (discrete-time running sum / integrator):
 * y[n] = sum_{k=0}^{n} x[k]
 * This is the inverse operation of the first difference.
 * The Z-transform of the accumulator is 1/(1 - z^{-1}).
 * @param x  Input sequence
 * @return Accumulated sequence, caller must free
 */
dtsignal_real_t* dtsignal_accumulate(const dtsignal_real_t *x);

/**
 * @brief First difference (discrete-time differentiator):
 * y[n] = x[n] - x[n-1], with y[0] = x[0]
 * The Z-transform is 1 - z^{-1}, approximating differentiation.
 * @param x  Input sequence
 * @return Differenced sequence, caller must free
 */
dtsignal_real_t* dtsignal_difference(const dtsignal_real_t *x);

/* ============================================================================
 * L2: Sequence Properties (Metrics)
 * ============================================================================ */

/**
 * @brief Compute total energy: E = sum_{n=0}^{N-1} |x[n]|^2
 * For real sequences, E = sum x[n]^2.
 * A signal is an energy signal if 0 < E < infinity.
 * Complexity: O(N)
 */
double dtsignal_energy(const dtsignal_real_t *x);

/**
 * @brief Compute average power: P = (1/N) * sum_{n=0}^{N-1} |x[n]|^2
 * For a periodic signal, P is computed over one period.
 * A signal is a power signal if 0 < P < infinity.
 * Complexity: O(N)
 */
double dtsignal_power(const dtsignal_real_t *x);

/**
 * @brief Compute Root-Mean-Square (RMS) value
 * RMS = sqrt(P) where P is the average power
 */
double dtsignal_rms(const dtsignal_real_t *x);

/**
 * @brief Find the maximum absolute value (peak amplitude)
 * Complexity: O(N)
 */
double dtsignal_peak_amplitude(const dtsignal_real_t *x);

/**
 * @brief Determine if a sequence is periodic
 *
 * Checks if x[n] = x[n+N] for some integer period N > 0.
 * Returns the detected period, or 0 if not periodic.
 */
int dtsignal_detect_period(const dtsignal_real_t *x, double tolerance);

/**
 * @brief Decompose sequence into even and odd parts
 *
 * x_even[n] = (x[n] + x[N-1-n]) / 2  (conjugate symmetric)
 * x_odd[n]  = (x[n] - x[N-1-n]) / 2  (conjugate antisymmetric)
 *
 * Property: x[n] = x_even[n] + x_odd[n]
 *
 * @param x        Input sequence
 * @param x_even   Output: even part (pre-allocated, same length)
 * @param x_odd    Output: odd part (pre-allocated, same length)
 * @return DTSIGNAL_OK or error code
 */
int dtsignal_even_odd_decompose(const dtsignal_real_t *x,
                                 dtsignal_real_t *x_even,
                                 dtsignal_real_t *x_odd);

/* ============================================================================
 * L5: Multi-rate Operations
 * ============================================================================ */

/**
 * @brief Upsample by factor L (insert L-1 zeros between samples)
 * y[n] = x[n/L] if n mod L == 0, else 0
 * In frequency domain: Y(e^{j*omega}) = X(e^{j*omega*L})
 * Creates L-1 spectral images -- requires lowpass filtering afterward.
 * @param x  Input sequence
 * @param L  Upsampling factor (L >= 1)
 * @return Upsampled sequence of length L*N
 */
dtsignal_real_t* dtsignal_upsample(const dtsignal_real_t *x, int L);

/**
 * @brief Downsample by factor M (keep every M-th sample)
 * y[n] = x[n*M]
 * In frequency domain: Y(e^{j*omega}) = (1/M) * sum X(e^{j*(omega-2*pi*k)/M})
 * Requires anti-aliasing lowpass filter before decimation.
 * @param x  Input sequence
 * @param M  Downsampling factor (M >= 1)
 * @return Downsampled sequence of length ceil(N/M)
 */
dtsignal_real_t* dtsignal_downsample(const dtsignal_real_t *x, int M);

/* ============================================================================
 * L6: Basic Waveform Synthesis
 * ============================================================================ */

/**
 * @brief Generate a square wave sequence
 * x[n] = A * sign(sin(2*pi*f0*n/fs)), 50% duty cycle
 */
dtsignal_real_t* dtsignal_square_wave(int length, double A, double f0,
                                       double fs);

/**
 * @brief Generate a sawtooth wave sequence
 * x[n] = 2*A*(frac(f0*n/fs) - 0.5), ramps from -A to +A
 */
dtsignal_real_t* dtsignal_sawtooth_wave(int length, double A, double f0,
                                         double fs);

#ifdef __cplusplus
}
#endif

#endif /* DTSIGNAL_SEQUENCE_H */
