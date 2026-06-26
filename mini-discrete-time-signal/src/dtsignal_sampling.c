/**
 * @file dtsignal_sampling.c
 * @brief Sampling, Reconstruction, and Quantization ? Implementation
 *
 * Reference: Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed, Ch. 4
 *            Proakis & Manolakis, "Digital Signal Processing", 4th ed, Ch. 6
 *
 * This module provides the crucial bridge between continuous-time and
 * discrete-time domains: sampling theory, practical reconstruction methods,
 * quantization analysis, and sample-rate conversion.
 *
 * Nyquist-Shannon Sampling Theorem (1949):
 *   A bandlimited signal x_c(t) with X_c(j*Omega) = 0 for |Omega| > Omega_N
 *   is uniquely determined by its samples x[n] = x_c(n*Ts) if
 *   Omega_s = 2*pi/Ts > 2*Omega_N, i.e., fs > 2*f_max.
 */

#include "dtsignal_sampling.h"
#include "dtsignal_sequence.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * L2: Sampling Methods
 * ============================================================================ */

dtsignal_real_t* dtsignal_sample_sinusoid(int length, double fs,
                                           double f0, double A, double phi) {
    /* Sample a continuous-time sinusoid: x[n] = A * cos(2*pi*f0*n/fs + phi)
     *
     * This is the simplest and most instructive sampling example.
     *
     * The digital frequency is omega_0 = 2*pi*f0/fs rad/sample.
     *
     * Aliasing condition:
     *   If f0 > fs/2, the sampled sinusoid is indistinguishable from
     *   a sinusoid at frequency f_alias = |f0 - k*fs| where
     *   k is chosen so that f_alias in [0, fs/2].
     *
     * Example: sampling a 8 kHz tone at 10 kHz:
     *   f_Nyquist = 5 kHz, f0 = 8 kHz > 5 kHz ? aliasing!
     *   f_alias = |8000 - 1*10000| = 2000 Hz
     *   The 8 kHz sinusoid appears as a 2 kHz sinusoid after sampling.
     *
     * Reference: Oppenheim & Schafer, Example 4.1 */
    dtsignal_real_t *x = dtsignal_create_real(length);
    if (!x) return NULL;
    double omega0 = 2.0 * M_PI * f0 / fs;
    for (int n = 0; n < length; n++) {
        x->data[n] = A * cos(omega0 * n + phi);
    }
    return x;
}

dtsignal_real_t* dtsignal_sample_multitone(int length, double fs,
                                            const double *freqs,
                                            const double *amps,
                                            const double *phases,
                                            int ntones) {
    /* Sample a multi-tone continuous-time signal:
     * x_c(t) = sum_{k=0}^{N-1} A_k * cos(2*pi*f_k*t + phi_k)
     *
     * This creates a bandlimited signal with known spectral content,
     * useful for verifying sampling theorem compliance.
     *
     * For correct sampling, fs must be > 2 * max(f_k).
     * If any tone exceeds fs/2, it will alias.
     *
     * This models practical signals like:
     * - Audio: multiple harmonics of musical instruments
     * - RF: multi-carrier communication signals
     * - Vibration: multiple resonance modes */
    if (!freqs || !amps || !phases || ntones <= 0) return NULL;
    dtsignal_real_t *x = dtsignal_create_real(length);
    if (!x) return NULL;

    for (int n = 0; n < length; n++) {
        double t = (double)n / fs;
        double sum = 0.0;
        for (int k = 0; k < ntones; k++) {
            sum += amps[k] * cos(2.0 * M_PI * freqs[k] * t + phases[k]);
        }
        x->data[n] = sum;
    }
    return x;
}

dtsignal_real_t* dtsignal_zoh_reconstruct(const dtsignal_real_t *x, int up) {
    /* Zero-Order Hold (ZOH) reconstruction.
     *
     * The ZOH holds each sample value constant for the entire
     * sampling interval, producing a staircase approximation:
     *
     * x_zoh[n*up + i] = x[n] for i = 0..up-1
     *
     * This is the behavior of a typical DAC (digital-to-analog converter):
     * it outputs the current digital value and holds it until the next
     * sample arrives.
     *
     * ZOH frequency response:
     *   H_zoh(j*Omega) = Ts * e^{-j*Omega*Ts/2} * sinc(Omega*Ts/2)
     *
     * The sinc term causes amplitude droop at high frequencies
     * (about -3.9 dB at Nyquist). This is often compensated by
     * a pre-emphasis filter before the DAC or post-equalization.
     *
     * Reference: Oppenheim & Schafer, Section 4.4.1 */
    if (!x || up < 1) return NULL;
    int out_len = x->length * up;
    dtsignal_real_t *out = dtsignal_create_real(out_len);
    if (!out) return NULL;

    for (int n = 0; n < x->length; n++) {
        for (int i = 0; i < up; i++) {
            out->data[n * up + i] = x->data[n];
        }
    }
    return out;
}

dtsignal_real_t* dtsignal_foh_reconstruct(const dtsignal_real_t *x, int up) {
    /* First-Order Hold (FOH) ? linear interpolation reconstruction.
     *
     * Between samples at n*Ts and (n+1)*Ts:
     *   x_foh(n*Ts + tau) = x[n] + (x[n+1]-x[n]) * tau/Ts
     *
     * for 0 <= tau < Ts. This produces a piecewise-linear waveform
     * which is a better approximation than the staircase of ZOH.
     *
     * FOH frequency response:
     *   H_foh(j*Omega) = Ts * sinc^2(Omega*Ts/2)
     *
     * The sinc^2 term provides better high-frequency rolloff than ZOH,
     * but still requires compensation for accurate reconstruction.
     *
     * The last sample is extrapolated (held constant) since x[N] is unknown. */
    if (!x || up < 1) return NULL;
    int out_len = x->length * up;
    dtsignal_real_t *out = dtsignal_create_real(out_len);
    if (!out) return NULL;

    for (int n = 0; n < x->length; n++) {
        for (int i = 0; i < up; i++) {
            double frac = (double)i / (double)up;
            if (n < x->length - 1) {
                /* Linear interpolation between x[n] and x[n+1] */
                out->data[n * up + i] = x->data[n] * (1.0 - frac)
                                      + x->data[n + 1] * frac;
            } else {
                /* Last sample: hold constant */
                out->data[n * up + i] = x->data[n];
            }
        }
    }
    return out;
}

/* ============================================================================
 * L4: Nyquist Sampling Theorem ? Analysis
 * ============================================================================ */

dtsignal_nyquist_result_t dtsignal_nyquist_analysis(double f_max, double fs) {
    /* Compute Nyquist sampling parameters.
     *
     * The Nyquist-Shannon Sampling Theorem:
     *
     * Let x_c(t) be a bandlimited continuous-time signal with
     * X_c(j*Omega) = 0 for |Omega| > 2*pi*f_max.
     *
     * Then x_c(t) can be uniquely reconstructed from its samples
     * x[n] = x_c(n*Ts) if the sampling rate satisfies:
     *
     *   fs > 2*f_max  (Nyquist criterion)
     *
     * The reconstruction formula (Whittaker-Shannon interpolation):
     *   x_c(t) = sum_{n=-inf}^{inf} x[n] * sinc((t - n*Ts)/Ts)
     *
     * where sinc(x) = sin(pi*x)/(pi*x).
     *
     * If fs < 2*f_max (undersampling), the spectra overlap ? aliasing.
     * Aliasing is irreversible ? information is permanently lost.
     *
     * f_Nyquist = fs/2 is the ''folding frequency'' ? frequencies
     * above it are ''folded'' back into [0, fs/2].
     *
     * Reference: Oppenheim & Schafer, Section 4.2, Eq. (4.6)-(4.8) */
    dtsignal_nyquist_result_t result;
    result.f_max = f_max;
    result.nyquist_rate = 2.0 * f_max;
    result.nyquist_freq = fs / 2.0;
    result.is_undersampled = (fs < 2.0 * f_max - 1e-12);
    result.aliasing_margin = fs - 2.0 * f_max;
    return result;
}

double dtsignal_aliased_frequency(double f, double fs) {
    /* Compute the aliased frequency when sampling at rate fs.
     *
     * For an input frequency f, the sampled signal is indistinguishable
     * from a frequency f_alias in the range [0, fs/2]:
     *
     *   f_alias = |f - k * fs|
     *
     * where integer k is chosen to minimize |f - k*fs| and ensure
     * f_alias is in [0, fs/2].
     *
     * Equivalent folding formula:
     *   f' = f mod fs
     *   if f' > fs/2: f_alias = fs - f'
     *   else: f_alias = f'
     *
     * Example (fs = 44.1 kHz):
     *   f = 30 kHz ? f' = 30 kHz ? f_alias = 44.1 - 30 = 14.1 kHz
     *   f = 50 kHz ? f' = 5.9 kHz ? f_alias = 5.9 kHz
     *
     * This is why audio ADCs need aggressive anti-aliasing filters ?
     * ultrasonic content must be attenuated before sampling.
     *
     * Reference: Oppenheim & Schafer, Section 4.2.3 */
    double f_fold = fmod(f, fs);
    if (f_fold > fs / 2.0) {
        return fs - f_fold;
    }
    return f_fold;
}

bool dtsignal_detect_aliasing(const dtsignal_real_t *x, double fs) {
    /* Detect if aliasing has occurred in a sampled signal.
     *
     * Strategy: compute the DFT magnitude spectrum and check for
     * significant energy near the Nyquist frequency (fs/2).
     *
     * If there is non-negligible energy within the top 5% of the
     * Nyquist band (0.95*fs/2 to fs/2), this suggests the original
     * signal was not properly bandlimited, and aliasing may have
     * corrupted the spectrum.
     *
     * Energy near Nyquist:
     * - Could be genuine signal content (properly bandlimited at fs/2)
     * - Could be aliased high-frequency content folded back
     *
     * The distinction requires knowledge of the original signal.
     * This heuristic flags suspicious cases for investigation. */
    if (!x || x->length < 4) return false;

    int N = x->length;
    double total_energy = 0.0;
    double nyquist_energy = 0.0;

    /* Compute DFT */
    for (int k = 0; k < N / 2; k++) {
        double complex Xk = 0.0;
        for (int n = 0; n < N; n++) {
            double theta = -2.0 * M_PI * k * n / (double)N;
            Xk += x->data[n] * (cos(theta) + I * sin(theta));
        }
        double mag_sq = creal(Xk) * creal(Xk) + cimag(Xk) * cimag(Xk);
        total_energy += mag_sq;

        double bin_freq = (double)k * fs / (double)N;
        if (bin_freq > 0.95 * fs / 2.0) {
            nyquist_energy += mag_sq;
        }
    }

    if (total_energy < 1e-15) return false;
    double ratio = nyquist_energy / total_energy;
    return (ratio > 0.01);  /* >1% energy near Nyquist ? suspect aliasing */
}

/* ============================================================================
 * L5: Signal Reconstruction
 * ============================================================================ */

dtsignal_real_t* dtsignal_sinc_reconstruct(const dtsignal_real_t *x,
                                            double Ts,
                                            double t_start, double t_end,
                                            int npoints) {
    /* Ideal bandlimited reconstruction using sinc interpolation.
     *
     * x_r(t) = sum_{n=0}^{N-1} x[n] * sinc((t - n*Ts)/Ts)
     *
     * where sinc(u) = sin(pi*u) / (pi*u) for u != 0, sinc(0) = 1.
     *
     * This is the theoretically perfect reconstruction for bandlimited
     * signals sampled above the Nyquist rate. In practice:
     * - The summation is infinite; we truncate to available N samples.
     * - Truncation causes Gibbs phenomenon near discontinuities.
     * - Windowing the sinc function reduces ringing at the expense of
     *   slightly wider transition bands.
     *
     * The sinc interpolator is an ideal lowpass filter with cutoff fs/2,
     * which exactly passes the baseband spectrum and rejects all images.
     *
     * Complexity: O(N * npoints)
     * Reference: Oppenheim & Schafer, Eq. (4.23) */
    if (!x || npoints <= 0 || Ts <= 0.0) return NULL;
    dtsignal_real_t *recon = dtsignal_create_real(npoints);
    if (!recon) return NULL;

    double dt = (t_end - t_start) / (double)(npoints - 1);
    for (int i = 0; i < npoints; i++) {
        double t = t_start + i * dt;
        double sum = 0.0;
        for (int n = 0; n < x->length; n++) {
            double u = (t - n * Ts) / Ts;
            double sinc_val;
            if (fabs(u) < 1e-12) {
                sinc_val = 1.0;
            } else {
                sinc_val = sin(M_PI * u) / (M_PI * u);
            }
            sum += x->data[n] * sinc_val;
        }
        recon->data[i] = sum;
    }
    return recon;
}

double dtsignal_sinc_interpolate(const dtsignal_real_t *x, double Ts,
                                  double t, int half_width) {
    /* Reconstruct a single sample value at time t using truncated
     * sinc interpolation with a Kaiser window.
     *
     * x(t) = sum_{n=n0-N}^{n0+N} x[n] * w[n-n0] * sinc((t-n*Ts)/Ts)
     *
     * where n0 = round(t/Ts) is the nearest sample index,
     * and w[k] is a window function to reduce truncation artifacts.
     *
     * The half_width parameter controls the trade-off:
     * - Small half_width: faster, more ringing (worse reconstruction)
     * - Large half_width: better reconstruction, more computation
     *
     * Practical note: half_width = 8 to 16 gives good results for
     * most audio applications (? 16-32 tap interpolation filter).
     *
     * Reference: Proakis & Manolakis, Section 6.3.3 */
    if (!x || Ts <= 0.0 || half_width < 1) return 0.0;

    int n0 = (int)round(t / Ts);
    if (n0 < 0) n0 = 0;
    if (n0 >= x->length) n0 = x->length - 1;

    double sum = 0.0;
    double weight_sum = 0.0;

    /* Use Hann window for truncation of sinc */
    for (int n = n0 - half_width; n <= n0 + half_width; n++) {
        if (n < 0 || n >= x->length) continue;

        int k = n - n0;
        double u = (t - n * Ts) / Ts;
        double sinc_val;
        if (fabs(u) < 1e-12) {
            sinc_val = 1.0;
        } else {
            sinc_val = sin(M_PI * u) / (M_PI * u);
        }

        /* Hann window: w[k] = 0.5 * (1 + cos(pi*k/half_width)) */
        double window = 0.5 * (1.0 + cos(M_PI * (double)k / (double)half_width));

        sum += x->data[n] * window * sinc_val;
        weight_sum += window * fabs(sinc_val);
    }

    if (weight_sum < 1e-15) return 0.0;
    return sum;  /* already window-normalized by design */
}

/* ============================================================================
 * L5: Quantization
 * ============================================================================ */

dtsignal_quantizer_t dtsignal_quantizer_init(int bits, double full_scale) {
    /* Initialize a uniform quantizer.
     *
     * For B bits and full-scale range [-Vfs, +Vfs]:
     *   Number of levels: 2^B
     *   Step size: Delta = 2*Vfs / (2^B - 1)  (mid-tread, symmetric)
     *
     * Alternative (mid-rise): Delta = 2*Vfs / 2^B
     *   Mid-tread has a level at zero (no dead zone)
     *   Mid-rise has a transition at zero (dead zone for small signals)
     *
     * Theoretical quantization noise variance (high-resolution model):
     *   sigma_e^2 = Delta^2 / 12
     *
     * This assumes the quantization error is uniformly distributed
     * in [-Delta/2, +Delta/2] and uncorrelated with the input.
     *
     * This model breaks down at low bit counts (< 4 bits) where
     * the error becomes correlated with the signal.
     *
     * Reference: Oppenheim & Schafer, Section 4.8.0-4.8.3 */
    dtsignal_quantizer_t q;
    q.bits = bits;
    q.full_scale = full_scale;

    if (bits <= 0) {
        q.delta = 0.0;
        q.noise_var = 1e30;  /* infinite quantization error */
    } else {
        int levels = (1 << bits);  /* 2^bits */
        q.delta = 2.0 * full_scale / (double)(levels - 1);
        q.noise_var = q.delta * q.delta / 12.0;
    }
    return q;
}

dtsignal_real_t* dtsignal_quantize_uniform(const dtsignal_real_t *x,
                                            const dtsignal_quantizer_t *q) {
    /* Apply uniform mid-tread quantization.
     *
     * For each sample x[n]:
     * 1. Clamp to [-Vfs, +Vfs] (saturation)
     * 2. Map to nearest quantization level
     * 3. Output the level value
     *
     * Mid-tread characteristic:
     *   Q(x) = Delta * round(x / Delta)
     *   Levels: {..., -2*Delta, -Delta, 0, +Delta, +2*Delta, ...}
     *
     * The quantization error e[n] = Q(x[n]) - x[n] satisfies:
     *   -Delta/2 <= e[n] <= +Delta/2
     *
     * SNR for full-scale sinusoidal input with B-bit quantization:
     *   SNR_dB = 6.02*B + 1.76 dB
     *
     * Each additional bit improves SNR by approximately 6 dB.
     *
     * Reference: Oppenheim & Schafer, Section 4.8.3, Eq. (4.106) */
    if (!x || !q || q->bits <= 0) return NULL;
    dtsignal_real_t *xq = dtsignal_create_real(x->length);
    if (!xq) return NULL;

    double inv_delta = 1.0 / q->delta;
    for (int n = 0; n < x->length; n++) {
        /* Clamp to full-scale range */
        double val = x->data[n];
        if (val > q->full_scale) val = q->full_scale;
        if (val < -q->full_scale) val = -q->full_scale;

        /* Quantize: round to nearest integer level, then scale back */
        xq->data[n] = q->delta * round(val * inv_delta);
    }
    return xq;
}

dtsignal_real_t* dtsignal_quantization_error(const dtsignal_real_t *x_original,
                                              const dtsignal_real_t *x_quantized) {
    /* Compute quantization error sequence: e[n] = x_q[n] - x[n]
     *
     * Under the high-resolution assumption (B >= 6):
     * - e[n] is uniformly distributed in [-Delta/2, +Delta/2]
     * - e[n] is white noise (spectrally flat, uncorrelated in time)
     * - e[n] is uncorrelated with x[n]
     *
     * For low bit counts (B < 6), the error becomes:
     * - Non-uniformly distributed
     * - Correlated with the signal (harmonic distortion)
     * - Non-white (structured spectrum)
     *
     * These effects are quantified by:
     * - THD (Total Harmonic Distortion)
     * - SINAD (Signal-to-Noise-and-Distortion Ratio)
     * - SFDR (Spurious-Free Dynamic Range) */
    if (!x_original || !x_quantized) return NULL;
    if (x_original->length != x_quantized->length) return NULL;

    dtsignal_real_t *err = dtsignal_create_real(x_original->length);
    if (!err) return NULL;

    for (int n = 0; n < x_original->length; n++) {
        err->data[n] = x_quantized->data[n] - x_original->data[n];
    }
    return err;
}

double dtsignal_sqnr(const dtsignal_real_t *x_original,
                     const dtsignal_real_t *x_quantized) {
    /* Compute actual Signal-to-Quantization-Noise Ratio:
     *
     * SQNR_dB = 10 * log10(P_signal / P_noise)
     *
     * where P_signal = average power of original signal,
     *       P_noise  = average power of quantization error.
     *
     * For a full-scale sinusoid with B bits:
     *   Theoretical SQNR ? 6.02*B + 1.76 dB
     *
     * The actual SQNR may differ from theoretical due to:
     * - Non-full-scale input (crest factor adjustment needed)
     * - Non-sinusoidal input (different peak-to-average ratio)
     * - Correlation between signal and quantization error at low B */
    if (!x_original || !x_quantized) return 0.0;
    if (x_original->length < 1) return 0.0;

    double sig_power = dtsignal_power(x_original);
    dtsignal_real_t *err = dtsignal_quantization_error(x_original, x_quantized);
    if (!err) return 0.0;

    double noise_power = dtsignal_power(err);
    dtsignal_free_real(err);

    if (noise_power < 1e-20) return 300.0;  /* essentially infinite SQNR */
    return 10.0 * log10(sig_power / noise_power);
}

double dtsignal_sqnr_theoretical(int B) {
    /* Theoretical SQNR for a full-scale sinusoidal input.
     *
     * Derivation:
     *   Signal power (full-scale sine): P_sig = (Vfs)^2 / 2
     *   Noise power: P_noise = Delta^2 / 12 = (2*Vfs/2^B)^2 / 12
     *   SQNR = P_sig / P_noise = (Vfs^2/2) / (4*Vfs^2/(12*2^{2B}))
     *        = (1/2) * (12*2^{2B}/4) = (3/2) * 2^{2B}
     *   SQNR_dB = 10*log10(3/2) + 20*B*log10(2)
     *           = 1.76 + 6.02*B
     *
     * For non-sinusoidal signals, subtract the crest factor in dB:
     *   SQNR_actual_dB = 6.02*B + 1.76 - CF_dB
     *
     * Reference: Oppenheim & Schafer, Eq. (4.117) */
    return 6.02 * (double)B + 1.76;
}

/* ============================================================================
 * L6: Sampling Rate Conversion
 * ============================================================================ */

dtsignal_real_t* dtsignal_rate_convert(const dtsignal_real_t *x,
                                        int L, int M) {
    /* Rational sampling rate conversion by factor L/M.
     *
     * Changes effective sampling rate: fs_new = (L/M) * fs_old
     *
     * Three-stage process:
     *
     * 1. UPSAMPLE by L: insert L-1 zeros between samples.
     *    Creates L-1 spectral images in [0, pi).
     *    Output rate: L * fs.
     *
     * 2. LOWPASS FILTER: remove the L-1 images and also prevent
     *    aliasing in the subsequent downsampling.
     *    Ideal cutoff: omega_c = pi / max(L, M)
     *    This is a combined anti-imaging AND anti-aliasing filter.
     *
     * 3. DOWNSAMPLE by M: keep every M-th sample.
     *    Stretches spectrum by M, potentially causing aliasing.
     *    Output rate: (L/M) * fs.
     *
     * This implementation uses a simple moving-average filter as
     * a practical (though non-ideal) lowpass. For high-quality
     * rate conversion, a proper FIR lowpass is required.
     *
     * Reference: Oppenheim & Schafer, Section 4.6.3, Fig. 4.27 */
    if (!x || L < 1 || M < 1) return NULL;

    /* Stage 1: Upsample by L */
    dtsignal_real_t *up = dtsignal_upsample(x, L);
    if (!up) return NULL;

    /* Stage 2: Simple anti-imaging/anti-aliasing lowpass filter.
     * Use a moving average of length min(L, M) as a crude lowpass.
     * In a full implementation, this would be a proper FIR filter. */
    int filter_len = (L < M) ? L : M;
    if (filter_len > 1 && filter_len <= up->length) {
        double *filtered = (double*)calloc((size_t)up->length, sizeof(double));
        if (filtered) {
            for (int n = 0; n < up->length; n++) {
                double sum = 0.0;
                int count = 0;
                for (int k = 1 - filter_len; k <= 0; k++) {
                    int idx = n + k;
                    if (idx >= 0 && idx < up->length) {
                        sum += up->data[idx];
                        count++;
                    }
                }
                filtered[n] = (count > 0) ? (sum / (double)count) : 0.0;
            }
            memcpy(up->data, filtered, (size_t)up->length * sizeof(double));
            free(filtered);
        }
    }

    /* Stage 3: Downsample by M */
    dtsignal_real_t *result = dtsignal_downsample(up, M);
    dtsignal_free_real(up);
    return result;
}
