/**
 * @file dtsignal_sequence.c
 * @brief Discrete-Time Sequence Operations ? Implementation
 *
 * Reference: Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed, Ch. 2
 *            Proakis & Manolakis, "Digital Signal Processing", 4th ed, Ch. 2
 *
 * This module implements fundamental discrete-time sequence operations:
 * generation of elementary sequences (impulse, step, exponential, sinusoid),
 * transformations (shift, reverse, scale, add, multiply), and metrics
 * (energy, power, RMS, period detection, even-odd decomposition).
 */

#include "dtsignal_sequence.h"
#include "dtsignal_types.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * Memory Management
 * ============================================================================ */

dtsignal_real_t* dtsignal_create_real(int length) {
    if (length <= 0) return NULL;
    dtsignal_real_t *seq = (dtsignal_real_t*)malloc(sizeof(dtsignal_real_t));
    if (!seq) return NULL;
    seq->data = (double*)calloc((size_t)length, sizeof(double));
    if (!seq->data) {
        free(seq);
        return NULL;
    }
    seq->length = length;
    return seq;
}

dtsignal_complex_t* dtsignal_create_complex(int length) {
    if (length <= 0) return NULL;
    dtsignal_complex_t *seq = (dtsignal_complex_t*)malloc(sizeof(dtsignal_complex_t));
    if (!seq) return NULL;
    seq->data = (double complex*)calloc((size_t)length, sizeof(double complex));
    if (!seq->data) {
        free(seq);
        return NULL;
    }
    seq->length = length;
    return seq;
}

void dtsignal_free_real(dtsignal_real_t *seq) {
    if (seq) {
        free(seq->data);
        free(seq);
    }
}

void dtsignal_free_complex(dtsignal_complex_t *seq) {
    if (seq) {
        free(seq->data);
        free(seq);
    }
}

dtsignal_real_t* dtsignal_copy_real(const dtsignal_real_t *src) {
    if (!src || src->length <= 0) return NULL;
    dtsignal_real_t *dst = dtsignal_create_real(src->length);
    if (!dst) return NULL;
    memcpy(dst->data, src->data, (size_t)src->length * sizeof(double));
    return dst;
}

dtsignal_complex_t* dtsignal_copy_complex(const dtsignal_complex_t *src) {
    if (!src || src->length <= 0) return NULL;
    dtsignal_complex_t *dst = dtsignal_create_complex(src->length);
    if (!dst) return NULL;
    memcpy(dst->data, src->data, (size_t)src->length * sizeof(double complex));
    return dst;
}

/* ============================================================================
 * L1: Elementary Sequence Generation
 * ============================================================================ */

dtsignal_real_t* dtsignal_unit_sample(int length, int n0) {
    /* delta[n - n0]: 1 at n=n0, 0 elsewhere.
     * The unit sample is the identity element for convolution: x * delta = x
     * Reference: Oppenheim & Schafer, Eq. (2.7) */
    dtsignal_real_t *seq = dtsignal_create_real(length);
    if (!seq) return NULL;
    if (n0 >= 0 && n0 < length) {
        seq->data[n0] = 1.0;
    }
    return seq;
}

dtsignal_real_t* dtsignal_unit_step(int length, int n0) {
    /* u[n - n0]: 1 for n >= n0, 0 otherwise.
     * The unit step is the running sum of the unit sample:
     *   u[n] = sum_{k=-inf}^{n} delta[k]
     * Reference: Oppenheim & Schafer, Eq. (2.9) */
    dtsignal_real_t *seq = dtsignal_create_real(length);
    if (!seq) return NULL;
    for (int n = 0; n < length; n++) {
        seq->data[n] = (n >= n0) ? 1.0 : 0.0;
    }
    return seq;
}

dtsignal_real_t* dtsignal_real_exponential(int length, double A, double alpha) {
    /* x[n] = A * alpha^n, for n >= 0.
     * This is the homogeneous solution of first-order LCCDEs.
     * Bounded iff |alpha| <= 1 (marginal at |alpha|=1).
     * The Z-transform is X(z) = A / (1 - alpha*z^{-1}), |z| > |alpha|.
     * Reference: Oppenheim & Schafer, Example 2.1 */
    dtsignal_real_t *seq = dtsignal_create_real(length);
    if (!seq) return NULL;
    double pow_val = 1.0;  /* alpha^0 = 1 */
    for (int n = 0; n < length; n++) {
        seq->data[n] = A * pow_val;
        pow_val *= alpha;
    }
    return seq;
}

dtsignal_complex_t* dtsignal_complex_exponential(int length, double A,
                                                  double omega0, double phi) {
    /* x[n] = A * exp(j*(omega0*n + phi))
     * = A*cos(omega0*n+phi) + j*A*sin(omega0*n+phi)
     *
     * This is the eigenfunction of LTI systems:
     *   T{exp(j*omega0*n)} = H(e^{j*omega0}) * exp(j*omega0*n)
     *
     * Periodic iff omega0/(2*pi) = p/q for integers p,q (rational multiple of pi).
     * The fundamental period is N = q / gcd(p,q) samples.
     * Reference: Oppenheim & Schafer, Section 2.6 */
    dtsignal_complex_t *seq = dtsignal_create_complex(length);
    if (!seq) return NULL;
    for (int n = 0; n < length; n++) {
        double theta = omega0 * n + phi;
        seq->data[n] = A * (cos(theta) + I * sin(theta));
    }
    return seq;
}

dtsignal_real_t* dtsignal_sinusoid(int length, double A, double omega0,
                                    double phi) {
    /* x[n] = A * cos(omega0*n + phi)
     *
     * A sinusoid is the sum of two complex exponentials:
     *   A*cos(omega0*n+phi) = (A/2)*exp(j*(omega0*n+phi))
     *                      + (A/2)*exp(-j*(omega0*n+phi))
     *
     * The DTFT of a sinusoid is a pair of impulses at +/-omega0.
     * Periodic if omega0/(2*pi) is rational.
     * Reference: Oppenheim & Schafer, Eq. (2.17) */
    dtsignal_real_t *seq = dtsignal_create_real(length);
    if (!seq) return NULL;
    for (int n = 0; n < length; n++) {
        seq->data[n] = A * cos(omega0 * n + phi);
    }
    return seq;
}

dtsignal_real_t* dtsignal_chirp(int length, double A, double f0, double f1,
                                 double fs) {
    /* Linear frequency sweep from f0 to f1 over the sequence duration.
     * Instantaneous frequency: f_inst(t) = f0 + (f1-f0)*t/T
     * Phase: phi(t) = 2*pi*integral(f_inst(t) dt)
     *              = 2*pi*(f0*t + (f1-f0)*t^2/(2*T))
     * x[n] = A * cos(phi(n/fs)) where T = (length-1)/fs
     *
     * Chirp signals are fundamental in radar (pulse compression),
     * sonar, and spread-spectrum communications.
     * Reference: Proakis & Manolakis, Section 12.2 */
    dtsignal_real_t *seq = dtsignal_create_real(length);
    if (!seq || length < 2) return seq;
    double T = (double)(length - 1) / fs;
    double k = (f1 - f0) / T;  /* chirp rate (Hz/s) */
    for (int n = 0; n < length; n++) {
        double t = (double)n / fs;
        double phase = 2.0 * M_PI * (f0 * t + 0.5 * k * t * t);
        seq->data[n] = A * cos(phase);
    }
    return seq;
}

/* ============================================================================
 * L2: Sequence Transformations
 * ============================================================================ */

dtsignal_real_t* dtsignal_shift(const dtsignal_real_t *x, int shift) {
    /* y[n] = x[n - shift] (time shift)
     *
     * Positive shift = delay (causal shift), shifts sequence to the right.
     * In Z-domain: Y(z) = z^{-shift} * X(z)
     * In frequency: Y(e^{j*omega}) = e^{-j*omega*shift} * X(e^{j*omega})
     *                   (linear phase factor | magnitude unchanged)
     *
     * Zero-padded at boundaries: samples shifted out of range become 0.
     * Reference: Oppenheim & Schafer, Section 2.3.1 */
    if (!x) return NULL;
    dtsignal_real_t *y = dtsignal_create_real(x->length);
    if (!y) return NULL;
    for (int n = 0; n < x->length; n++) {
        int src_idx = n - shift;
        if (src_idx >= 0 && src_idx < x->length) {
            y->data[n] = x->data[src_idx];
        } else {
            y->data[n] = 0.0;
        }
    }
    return y;
}

dtsignal_real_t* dtsignal_reverse(const dtsignal_real_t *x) {
    /* y[n] = x[N-1-n] for n = 0..N-1 (time reversal)
     *
     * In Z-domain: Y(z) = z^{-(N-1)} * X(z^{-1})
     * Reverses the order of samples. For the DTFT:
     *   Y(e^{j*omega}) = e^{-j*omega*(N-1)} * X(e^{-j*omega})
     *
     * If x[n] is causal and stable, x[-n] is anti-causal.
     * Reference: Oppenheim & Schafer, Section 2.3.2 */
    if (!x) return NULL;
    dtsignal_real_t *y = dtsignal_create_real(x->length);
    if (!y) return NULL;
    for (int n = 0; n < x->length; n++) {
        y->data[n] = x->data[x->length - 1 - n];
    }
    return y;
}

dtsignal_real_t* dtsignal_scale(const dtsignal_real_t *x, double gain) {
    /* y[n] = gain * x[n] (amplitude scaling)
     *
     * Energy scales by gain^2: E_y = gain^2 * E_x
     * Power scales by gain^2: P_y = gain^2 * P_x
     * DTFT scales linearly: Y(e^{j*omega}) = gain * X(e^{j*omega}) */
    if (!x) return NULL;
    dtsignal_real_t *y = dtsignal_create_real(x->length);
    if (!y) return NULL;
    for (int n = 0; n < x->length; n++) {
        y->data[n] = gain * x->data[n];
    }
    return y;
}

dtsignal_real_t* dtsignal_add(const dtsignal_real_t *x1,
                               const dtsignal_real_t *x2) {
    /* y[n] = x1[n] + x2[n] (element-wise addition)
     *
     * Linearity of DTFT: DTFT{x1+x2} = DTFT{x1} + DTFT{x2}
     * This is the superposition principle for LTI systems:
     *   T{x1 + x2} = T{x1} + T{x2} */
    if (!x1 || !x2) return NULL;
    if (x1->length != x2->length) return NULL;
    dtsignal_real_t *y = dtsignal_create_real(x1->length);
    if (!y) return NULL;
    for (int n = 0; n < x1->length; n++) {
        y->data[n] = x1->data[n] + x2->data[n];
    }
    return y;
}

dtsignal_real_t* dtsignal_multiply(const dtsignal_real_t *x1,
                                    const dtsignal_real_t *x2) {
    /* y[n] = x1[n] * x2[n] (element-wise multiplication / modulation)
     *
     * In time domain, this represents amplitude modulation (windowing).
     * In frequency domain: DTFT{x1*x2} is the periodic convolution
     *   (1/(2*pi)) * integral X1(e^{j*theta})*X2(e^{j*(omega-theta)}) d_theta
     *
     * Windowing: multiplying by a finite-duration window reduces spectral leakage.
     * Modulation: multiplying by cos(omega_c*n) shifts spectrum to +/-omega_c. */
    if (!x1 || !x2) return NULL;
    if (x1->length != x2->length) return NULL;
    dtsignal_real_t *y = dtsignal_create_real(x1->length);
    if (!y) return NULL;
    for (int n = 0; n < x1->length; n++) {
        y->data[n] = x1->data[n] * x2->data[n];
    }
    return y;
}

dtsignal_real_t* dtsignal_accumulate(const dtsignal_real_t *x) {
    /* y[n] = sum_{k=0}^{n} x[k] (running sum / discrete-time integrator)
     *
     * This is the inverse of the first-difference operator:
     *   difference(accumulate(x)) = x
     *
     * Z-transform: H(z) = 1/(1 - z^{-1}), |z| > 1
     * The accumulator has a pole at z=1 (integrator pole).
     * Impulse response: h[n] = u[n] (unit step)
     *
     * The accumulator system is unstable (pole on unit circle)
     * but can be stabilized by incorporating a leaky factor alpha:
     *   H(z) = 1/(1 - alpha*z^{-1}), |alpha| < 1
     *
     * Reference: Oppenheim & Schafer, Example 2.16 */
    if (!x) return NULL;
    dtsignal_real_t *y = dtsignal_create_real(x->length);
    if (!y) return NULL;
    double running_sum = 0.0;
    for (int n = 0; n < x->length; n++) {
        running_sum += x->data[n];
        y->data[n] = running_sum;
    }
    return y;
}

dtsignal_real_t* dtsignal_difference(const dtsignal_real_t *x) {
    /* y[n] = x[n] - x[n-1], with y[0] = x[0] (backward difference)
     *
     * This approximates the derivative for discrete-time signals.
     * Z-transform: H(z) = 1 - z^{-1}
     * Frequency response: H(e^{j*omega}) = 1 - e^{-j*omega}
     *   |H(e^{j*omega})| = 2*|sin(omega/2)|  (highpass characteristic)
     *
     * The first-difference operator amplifies high frequencies (noise!)
     * and is useful for edge detection in discrete-time signals.
     *
     * Reference: Oppenheim & Schafer, Example 2.15 */
    if (!x) return NULL;
    dtsignal_real_t *y = dtsignal_create_real(x->length);
    if (!y) return NULL;
    y->data[0] = x->data[0];
    for (int n = 1; n < x->length; n++) {
        y->data[n] = x->data[n] - x->data[n - 1];
    }
    return y;
}

/* ============================================================================
 * L2: Sequence Properties (Metrics)
 * ============================================================================ */

double dtsignal_energy(const dtsignal_real_t *x) {
    /* E = sum_{n=0}^{N-1} x[n]^2
     *
     * For a signal to be an ''energy signal'', E must be finite and non-zero.
     * Energy signals have zero average power: lim_{N->inf} E/(2N+1) = 0.
     * All finite-length sequences are energy signals (by definition).
     *
     * Complexity: O(N), N operations.
     * Reference: Oppenheim & Schafer, Eq. (2.28) */
    if (!x || x->length <= 0) return 0.0;
    double energy = 0.0;
    for (int n = 0; n < x->length; n++) {
        energy += x->data[n] * x->data[n];
    }
    return energy;
}

double dtsignal_power(const dtsignal_real_t *x) {
    /* P = (1/N) * sum_{n=0}^{N-1} x[n]^2
     *
     * Average power over the finite observation interval.
     * For a true power signal (infinite duration), this estimates
     * the average power from a finite segment.
     *
     * Power signals: periodic signals, stationary random processes,
     *   unit step u[n] (P = 1/2 in the limit).
     *
     * Complexity: O(N)
     * Reference: Oppenheim & Schafer, Eq. (2.30) */
    if (!x || x->length <= 0) return 0.0;
    double energy = dtsignal_energy(x);
    return energy / (double)x->length;
}

double dtsignal_rms(const dtsignal_real_t *x) {
    /* RMS = sqrt((1/N) * sum x[n]^2) = sqrt(P)
     *
     * RMS (Root Mean Square) is the effective DC-equivalent amplitude.
     * For a sinusoid of amplitude A: RMS = A/sqrt(2) ? 0.707*A
     * For a square wave of amplitude A: RMS = A
     *
     * RMS is the standard metric for AC voltage/current measurements. */
    if (!x || x->length <= 0) return 0.0;
    return sqrt(dtsignal_power(x));
}

double dtsignal_peak_amplitude(const dtsignal_real_t *x) {
    /* Returns max |x[n]| for n = 0..N-1.
     * The peak-to-RMS ratio (crest factor) = peak / RMS
     * is important for dynamic range specification in ADCs. */
    if (!x || x->length <= 0) return 0.0;
    double peak = fabs(x->data[0]);
    for (int n = 1; n < x->length; n++) {
        double abs_val = fabs(x->data[n]);
        if (abs_val > peak) peak = abs_val;
    }
    return peak;
}

int dtsignal_detect_period(const dtsignal_real_t *x, double tolerance) {
    /* Detect fundamental period of a periodic sequence.
     *
     * A sequence is periodic with period N if x[n] = x[n+N] for all n.
     * Algorithm: compute auto-correlation and find the first non-zero
     * lag where the correlation coefficient exceeds the tolerance
     * threshold (close to 1.0 for exact periodicity).
     *
     * For perfect periodic sequences, tolerance ? 0.99 works well.
     * For noisy sequences, a lower tolerance is needed.
     *
     * Returns the detected period, or 0 if no periodicity is found
     * within the sequence length.
     *
     * Reference: Proakis & Manolakis, Section 2.6 */
    if (!x || x->length < 3) return 0;
    int N = x->length;

    for (int period = 1; period <= N / 2; period++) {
        int match_count = 0;
        int total = N - period;
        for (int n = 0; n < total; n++) {
            double diff = fabs(x->data[n] - x->data[n + period]);
            double max_val = fmax(fabs(x->data[n]), fabs(x->data[n + period]));
            if (max_val < 1e-12) {
                if (diff < 1e-12) match_count++;
            } else {
                if (diff / max_val < (1.0 - tolerance)) match_count++;
            }
        }
        if ((double)match_count / (double)total >= tolerance) {
            return period;
        }
    }
    return 0;
}

int dtsignal_even_odd_decompose(const dtsignal_real_t *x,
                                 dtsignal_real_t *x_even,
                                 dtsignal_real_t *x_odd) {
    /* Decompose x[n] into even and odd components about index symmetry:
     *
     * x_even[n] = (x[n] + x[N-1-n]) / 2
     * x_odd[n]  = (x[n] - x[N-1-n]) / 2
     *
     * Property: x[n] = x_even[n] + x_odd[n] (exact decomposition)
     *
     * For real sequences:
     * - DTFT of even part is purely real (zero phase)
     * - DTFT of odd part is purely imaginary (90-degree phase shift)
     *
     * This decomposition is fundamental in:
     * - Linear-phase FIR filter design (symmetry types)
     * - Hilbert transform relations
     * - Analytic signal construction
     *
     * Reference: Oppenheim & Schafer, Problem 2.20 */
    if (!x || !x_even || !x_odd) return DTSIGNAL_ERR_NULL;
    if (x->length != x_even->length || x->length != x_odd->length)
        return DTSIGNAL_ERR_SHAPE;

    int N = x->length;
    for (int n = 0; n < N; n++) {
        double fwd = x->data[n];
        double rev = x->data[N - 1 - n];
        x_even->data[n] = 0.5 * (fwd + rev);
        x_odd->data[n]  = 0.5 * (fwd - rev);
    }
    return DTSIGNAL_OK;
}

/* ============================================================================
 * L5: Multi-rate Operations
 * ============================================================================ */

dtsignal_real_t* dtsignal_upsample(const dtsignal_real_t *x, int L) {
    /* Insert L-1 zeros between each pair of samples:
     * y[n] = x[n/L] if n mod L == 0, else 0
     *
     * Length becomes L * N.
     *
     * Frequency domain effect (zero-insertion view):
     *   Y(e^{j*omega}) = X(e^{j*omega*L})
     *
     * The DTFT is compressed by factor L, creating L-1 spectral images
     * (replicas of the original spectrum) in [0, 2*pi).
     * A lowpass filter after upsampling removes these images ? this is
     * the interpolation filter.
     *
     * This is the first stage of interpolation (sample rate increase).
     * Reference: Oppenheim & Schafer, Section 4.6.1 */
    if (!x || L < 1) return NULL;
    int new_len = x->length * L;
    dtsignal_real_t *y = dtsignal_create_real(new_len);
    if (!y) return NULL;
    for (int n = 0; n < x->length; n++) {
        y->data[n * L] = x->data[n];
    }
    /* other positions already zero from calloc */
    return y;
}

dtsignal_real_t* dtsignal_downsample(const dtsignal_real_t *x, int M) {
    /* Keep every M-th sample: y[n] = x[n*M]
     *
     * Length becomes ceil(N/M).
     *
     * Frequency domain effect:
     *   Y(e^{j*omega}) = (1/M) * sum_{k=0}^{M-1} X(e^{j*(omega - 2*pi*k)/M})
     *
     * The spectrum is stretched by factor M and M-1 aliased copies
     * are added. An anti-aliasing lowpass filter (cutoff pi/M) must
     * precede downsampling to prevent aliasing.
     *
     * This is the final stage of decimation (sample rate decrease).
     * Reference: Oppenheim & Schafer, Section 4.6.2 */
    if (!x || M < 1) return NULL;
    int new_len = (x->length + M - 1) / M;  /* ceil division */
    dtsignal_real_t *y = dtsignal_create_real(new_len);
    if (!y) return NULL;
    for (int n = 0; n < new_len; n++) {
        y->data[n] = x->data[n * M];
    }
    return y;
}

/* ============================================================================
 * L6: Basic Waveform Synthesis
 * ============================================================================ */

dtsignal_real_t* dtsignal_square_wave(int length, double A, double f0,
                                       double fs) {
    /* x[n] = A * sign(sin(2*pi*f0*n/fs))
     *
     * Fourier series of ideal square wave:
     *   x(t) = (4*A/pi) * sum_{k=1,3,5,...}^{inf} (1/k) * sin(2*pi*k*f0*t)
     *
     * Contains only odd harmonics (f0, 3*f0, 5*f0, ...)
     * with amplitudes falling as 1/k (slow decay ? sharp edges).
     *
     * Aliasing: harmonics above fs/2 will alias back into baseband,
     * causing audible distortion in digital audio synthesis.
     * Antialiased square wave requires bandlimited synthesis. */
    dtsignal_real_t *seq = dtsignal_create_real(length);
    if (!seq) return NULL;
    for (int n = 0; n < length; n++) {
        double t = (double)n / fs;
        double val = sin(2.0 * M_PI * f0 * t);
        seq->data[n] = (val >= 0.0) ? A : -A;
    }
    return seq;
}

dtsignal_real_t* dtsignal_sawtooth_wave(int length, double A, double f0,
                                         double fs) {
    /* x[n] = 2*A * (frac(f0*n/fs) - 0.5)  [ramps from -A to +A]
     *
     * Fourier series of sawtooth wave:
     *   x(t) = (2*A/pi) * sum_{k=1}^{inf} ((-1)^{k+1}/k) * sin(2*pi*k*f0*t)
     *
     * Contains ALL harmonics (both even and odd), making it the
     * ''brightest'' standard waveform ? rich harmonic content.
     *
     * The frac() function is t/T - floor(t/T) where T = 1/f0. */
    dtsignal_real_t *seq = dtsignal_create_real(length);
    if (!seq) return NULL;
    double T = 1.0 / f0;  /* period in seconds */
    for (int n = 0; n < length; n++) {
        double t = (double)n / fs;
        double phase = fmod(t, T) / T;  /* frac(t/T) */
        seq->data[n] = 2.0 * A * (phase - 0.5);
    }
    return seq;
}
