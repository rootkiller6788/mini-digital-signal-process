/**
 * @file fft_core.c
 * @brief Core FFT: complex arithmetic, direct DFT, energy, Parseval, plan management
 *
 * Reference: Cooley & Tukey (1965)
 *            Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed, Ch. 9.
 */
#include "fft_core.h"
#include "fft_radix2.h"
#include "fft_advanced.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ============================================================================
 * Direct DFT Computation (O(N^2) ground truth)
 * ============================================================================ */

void fft_direct_dft(const fft_complex_t *x, fft_complex_t *X,
                    size_t N, fft_direction_t dir)
{
    if (!x || !X || N == 0) return;

    for (size_t k = 0; k < N; k++) {
        fft_complex_t sum = fft_complex_make(0.0, 0.0);
        for (size_t n = 0; n < N; n++) {
            /* W_N^{n*k} = exp(dir * j * 2*pi * n * k / N) */
            double theta = dir * 2.0 * M_PI * (double)(n * k) / (double)N;
            fft_complex_t W = fft_complex_exp(theta);
            /* sum += x[n] * W */
            fft_complex_t prod = fft_complex_mul(x[n], W);
            sum = fft_complex_add(sum, prod);
        }
        X[k] = sum;
    }

    /* Normalize inverse DFT */
    if (dir == FFT_INVERSE) {
        double inv_N = 1.0 / (double)N;
        for (size_t k = 0; k < N; k++) {
            X[k] = fft_complex_scale(inv_N, X[k]);
        }
    }
}

void fft_direct_dft_real(const double *x, fft_complex_t *X, size_t N)
{
    if (!x || !X || N == 0) return;

    for (size_t k = 0; k < N; k++) {
        fft_complex_t sum = fft_complex_make(0.0, 0.0);
        for (size_t n = 0; n < N; n++) {
            double theta = -2.0 * M_PI * (double)(n * k) / (double)N;
            fft_complex_t W = fft_complex_exp(theta);
            sum.re += x[n] * W.re;
            sum.im += x[n] * W.im;
        }
        X[k] = sum;
    }
}

/* ============================================================================
 * Energy Computation and Parseval Verification
 * ============================================================================ */

double fft_energy_time(const fft_complex_t *x, size_t N)
{
    if (!x || N == 0) return 0.0;

    double energy = 0.0;
    for (size_t n = 0; n < N; n++) {
        energy += fft_complex_mag2(x[n]);
    }
    return energy;
}

double fft_energy_freq(const fft_complex_t *X, size_t N)
{
    if (!X || N == 0) return 0.0;

    double energy = 0.0;
    for (size_t k = 0; k < N; k++) {
        energy += fft_complex_mag2(X[k]);
    }
    /* Parseval: sum|x[n]|^2 = (1/N) * sum|X[k]|^2 */
    return energy / (double)N;
}

int fft_verify_parseval(const fft_complex_t *x, const fft_complex_t *X,
                        size_t N, double tol)
{
    if (!x || !X || N == 0) return 0;

    double E_t = fft_energy_time(x, N);
    double E_f = fft_energy_freq(X, N);

    if (E_t < 1e-30 && E_f < 1e-30) return 1; /* Both zero */

    double rel_err = fabs(E_t - E_f) / fmax(E_t, 1e-30);
    return (rel_err < tol) ? 1 : 0;
}

/* ============================================================================
 * FFT Plan Management
 * ============================================================================ */

fft_plan_t *fft_plan_create(size_t N, fft_radix_t radix, fft_direction_t dir)
{
    if (N == 0) return NULL;

    /* For radix-2, N must be power of 2 */
    if (radix == FFT_RADIX_2 && !fft_is_power_of_two(N)) {
        return NULL;
    }

    fft_plan_t *plan = (fft_plan_t *)calloc(1, sizeof(fft_plan_t));
    if (!plan) return NULL;

    plan->N = N;
    plan->radix = radix;
    plan->direction = dir;

    int log2_N = fft_floor_log2(N);
    if (fft_is_power_of_two(N)) {
        plan->log2_N = log2_N;
    } else {
        plan->log2_N = log2_N + 1;
    }

    /* Allocate and fill bit-reversal table */
    plan->bit_rev = fft_bit_rev_table_create(N, plan->log2_N);
    if (!plan->bit_rev && fft_is_power_of_two(N)) {
        free(plan);
        return NULL;
    }

    /* Allocate and fill twiddle factor table */
    plan->twiddle = fft_twiddle_table_create(N, dir);
    if (!plan->twiddle) {
        free(plan->bit_rev);
        free(plan);
        return NULL;
    }

    return plan;
}

void fft_plan_destroy(fft_plan_t *plan)
{
    if (!plan) return;
    free(plan->twiddle);
    free(plan->bit_rev);
    free(plan);
}

void fft_execute(const fft_plan_t *plan, fft_complex_t *data)
{
    if (!plan || !data) return;

    switch (plan->radix) {
        case FFT_RADIX_2:
            fft_radix2_dit(data, plan->N, plan->direction);
            break;
        case FFT_SPLIT_RADIX:
            fft_split_radix(data, plan->N, plan->direction);
            break;
        case FFT_RADIX_4:
            /* Radix-4 not implemented separately; fall back to radix-2 */
            fft_radix2_dit(data, plan->N, plan->direction);
            break;
        case FFT_MIXED_RADIX:
            /* Mixed-radix handled via separate API */
            fft_radix2_dit(data, plan->N, plan->direction);
            break;
        default:
            fft_radix2_dit(data, plan->N, plan->direction);
            break;
    }

    /* Apply 1/N scaling for inverse transform if not already done */
    if (plan->direction == FFT_INVERSE) {
        fft_scale_inverse(data, plan->N);
    }
}

/* ============================================================================
 * Circular Convolution (Direct O(N^2), ground truth)
 * ============================================================================ */

void fft_circular_convolution(const fft_complex_t *x, const fft_complex_t *h,
                               fft_complex_t *y, size_t N)
{
    if (!x || !h || !y || N == 0) return;

    for (size_t n = 0; n < N; n++) {
        fft_complex_t sum = fft_complex_make(0.0, 0.0);
        for (size_t m = 0; m < N; m++) {
            /* Circular index: (n - m) mod N */
            size_t idx = (n >= m) ? (n - m) : (n - m + N);
            fft_complex_t prod = fft_complex_mul(x[m], h[idx]);
            sum = fft_complex_add(sum, prod);
        }
        y[n] = sum;
    }
}

/* ============================================================================
 * FFT-based circular convolution verification
 * ============================================================================ */

/**
 * @brief Verify convolution theorem: FFT(x) .* FFT(h) = FFT(x (*) h)
 *
 * Performs FFT-based circular convolution and compares with direct method.
 * This is the core concept behind all fast convolution methods.
 *
 * @param x   First sequence
 * @param h   Second sequence
 * @param N   Length (power of 2)
 * @param tol Tolerance for comparison
 * @return    1 if theorem holds, 0 otherwise
 */
int fft_verify_convolution_theorem(const fft_complex_t *x,
                                    const fft_complex_t *h,
                                    size_t N, double tol)
{
    if (!x || !h || N == 0) return 0;
    if (!fft_is_power_of_two(N)) return 0;

    /* Compute direct circular convolution */
    fft_complex_t *y_direct = (fft_complex_t *)malloc(N * sizeof(fft_complex_t));
    if (!y_direct) return 0;
    fft_circular_convolution(x, h, y_direct, N);

    /* Compute via FFT */
    fft_complex_t *X = (fft_complex_t *)malloc(N * sizeof(fft_complex_t));
    fft_complex_t *H = (fft_complex_t *)malloc(N * sizeof(fft_complex_t));
    fft_complex_t *y_fft = (fft_complex_t *)malloc(N * sizeof(fft_complex_t));
    if (!X || !H || !y_fft) {
        free(y_direct); free(X); free(H); free(y_fft);
        return 0;
    }

    memcpy(X, x, N * sizeof(fft_complex_t));
    memcpy(H, h, N * sizeof(fft_complex_t));

    fft_radix2_dit(X, N, FFT_FORWARD);
    fft_radix2_dit(H, N, FFT_FORWARD);

    /* Element-wise multiply */
    for (size_t k = 0; k < N; k++) {
        y_fft[k] = fft_complex_mul(X[k], H[k]);
    }

    fft_radix2_dit(y_fft, N, FFT_INVERSE);
    fft_scale_inverse(y_fft, N);

    /* Compare */
    int ok = 1;
    for (size_t n = 0; n < N && ok; n++) {
        fft_complex_t diff = fft_complex_sub(y_direct[n], y_fft[n]);
        double err = fft_complex_mag2(diff);
        double mag = fmax(fft_complex_mag2(y_direct[n]), 1e-30);
        if (err / mag > tol * tol) ok = 0;
    }

    free(y_direct); free(X); free(H); free(y_fft);
    return ok;
}

/* ============================================================================
 * DTMF Tone Generation Helper
 * ============================================================================ */

/**
 * @brief Generate a single DTMF tone
 *
 * DTMF uses two simultaneous tones (row + column frequencies).
 * Standard frequencies:
 *   Rows: 697, 770, 852, 941 Hz
 *   Cols: 1209, 1336, 1477, 1633 Hz
 *
 * @param f_low          Low frequency (row), Hz
 * @param f_high         High frequency (column), Hz
 * @param sample_rate    Sampling rate, Hz
 * @param duration_sec   Tone duration in seconds
 * @param samples        Output buffer (pre-allocated)
 * @param num_samples    Number of samples
 */
void fft_dtmf_generate_tone(double f_low, double f_high,
                              double sample_rate, double duration_sec,
                              double *samples, size_t num_samples)
{
    if (!samples || num_samples == 0) return;
    (void)duration_sec; /* duration derived from num_samples / sample_rate */

    for (size_t n = 0; n < num_samples; n++) {
        double t = (double)n / sample_rate;
        samples[n] = 0.5 * sin(2.0 * M_PI * f_low * t)
                   + 0.5 * sin(2.0 * M_PI * f_high * t);
    }
}

/* ============================================================================
 * Complex Array Utilities
 * ============================================================================ */

/**
 * @brief Copy complex array: dst = src
 * @param src  Source array, length N
 * @param dst  Destination array, length N (pre-allocated)
 * @param N    Number of elements
 */
void fft_complex_copy(const fft_complex_t *src, fft_complex_t *dst, size_t N)
{
    if (!src || !dst || N == 0) return;
    memcpy(dst, src, N * sizeof(fft_complex_t));
}

/**
 * @brief Fill complex array with constant value
 * @param data  Array to fill
 * @param N     Number of elements
 * @param val   Value to fill
 */
void fft_complex_fill(fft_complex_t *data, size_t N, fft_complex_t val)
{
    if (!data || N == 0) return;
    for (size_t i = 0; i < N; i++) {
        data[i] = val;
    }
}

/**
 * @brief Compute element-wise product of two complex arrays: z[k] = a[k] * b[k]
 *
 * Used in frequency-domain filtering: multiply spectra element-wise.
 *
 * @param a   First array, length N
 * @param b   Second array, length N
 * @param z   Output array, length N (pre-allocated)
 * @param N   Length
 */
void fft_complex_elementwise_mul(const fft_complex_t *a,
                                  const fft_complex_t *b,
                                  fft_complex_t *z, size_t N)
{
    if (!a || !b || !z || N == 0) return;
    for (size_t i = 0; i < N; i++) {
        z[i] = fft_complex_mul(a[i], b[i]);
    }
}

/**
 * @brief Compute RMS error between two complex arrays
 *
 * RMS = sqrt( (1/N) * sum |a[n] - b[n]|^2 )
 *
 * @param a  First array
 * @param b  Second array
 * @param N  Length
 * @return   RMS error
 */
double fft_complex_rms_error(const fft_complex_t *a,
                              const fft_complex_t *b, size_t N)
{
    if (!a || !b || N == 0) return 0.0;
    double sum_sq = 0.0;
    for (size_t i = 0; i < N; i++) {
        fft_complex_t diff = fft_complex_sub(a[i], b[i]);
        sum_sq += fft_complex_mag2(diff);
    }
    return sqrt(sum_sq / (double)N);
}

/* ============================================================================
 * Sine/Cosine Signal Generation (for testing and demos)
 * ============================================================================ */

/**
 * @brief Generate a real sinusoidal signal
 *
 * x[n] = amplitude * sin(2*pi*f*t[n] + phase)
 * where t[n] = n / sample_rate
 *
 * @param freq_hz        Frequency in Hz
 * @param sample_rate    Sample rate in Hz
 * @param amplitude      Peak amplitude
 * @param phase_rad      Initial phase in radians
 * @param num_samples    Number of samples to generate
 * @param signal         Output buffer (pre-allocated)
 */
void fft_signal_sine(double freq_hz, double sample_rate,
                      double amplitude, double phase_rad,
                      double *signal, size_t num_samples)
{
    if (!signal || num_samples == 0) return;
    for (size_t n = 0; n < num_samples; n++) {
        double t = (double)n / sample_rate;
        signal[n] = amplitude * sin(2.0 * M_PI * freq_hz * t + phase_rad);
    }
}

/**
 * @brief Generate multi-tone signal: sum of sine waves
 *
 * x[n] = sum_{i=0}^{num_tones-1} amp[i] * sin(2*pi*freq[i]*t + phase[i])
 *
 * @param freqs          Frequency array, size num_tones
 * @param amps           Amplitude array, size num_tones
 * @param phases         Phase array, size num_tones
 * @param num_tones      Number of sinusoidal components
 * @param sample_rate    Sample rate in Hz
 * @param signal         Output buffer (pre-allocated)
 * @param num_samples    Number of samples
 */
void fft_signal_multitone(const double *freqs, const double *amps,
                           const double *phases, size_t num_tones,
                           double sample_rate,
                           double *signal, size_t num_samples)
{
    if (!freqs || !amps || !signal || num_samples == 0) return;
    memset(signal, 0, num_samples * sizeof(double));
    for (size_t i = 0; i < num_tones; i++) {
        double phase = (phases) ? phases[i] : 0.0;
        for (size_t n = 0; n < num_samples; n++) {
            double t = (double)n / sample_rate;
            signal[n] += amps[i] * sin(2.0 * M_PI * freqs[i] * t + phase);
        }
    }
}

/**
 * @brief Generate a chirp signal (linear frequency sweep)
 *
 * x[n] = amplitude * sin(2*pi * (f0*t + 0.5*k*t^2) + phase)
 * where k = (f1 - f0) / duration  (sweep rate in Hz/s)
 *
 * @param f0             Start frequency, Hz
 * @param f1             End frequency, Hz
 * @param sample_rate    Sample rate, Hz
 * @param duration_sec   Duration in seconds
 * @param amplitude      Peak amplitude
 * @param signal         Output buffer (pre-allocated, ceil(duration*sample_rate))
 * @param num_samples    Number of samples
 */
void fft_signal_chirp(double f0, double f1, double sample_rate,
                       double duration_sec, double amplitude,
                       double *signal, size_t num_samples)
{
    if (!signal || num_samples == 0) return;
    double k = (f1 - f0) / duration_sec;  /* sweep rate Hz/s */
    for (size_t n = 0; n < num_samples; n++) {
        double t = (double)n / sample_rate;
        double phase = 2.0 * M_PI * (f0 * t + 0.5 * k * t * t);
        signal[n] = amplitude * sin(phase);
    }
}

/**
 * @brief Add white Gaussian noise (AWGN) to a signal
 *
 * Uses Box-Muller transform to generate Gaussian random numbers.
 *
 * @param signal     Signal to add noise to (modified in-place)
 * @param std_dev    Noise standard deviation (sigma)
 * @param num_samples Number of samples
 */
void fft_signal_add_awgn(double *signal, double std_dev, size_t num_samples)
{
    if (!signal || num_samples == 0 || std_dev <= 0.0) return;

    for (size_t n = 0; n < num_samples; n++) {
        /* Box-Muller transform */
        double u1 = (double)rand() / (double)RAND_MAX;
        double u2 = (double)rand() / (double)RAND_MAX;
        /* Avoid log(0) */
        if (u1 < 1e-30) u1 = 1e-30;
        double gauss = sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
        signal[n] += std_dev * gauss;
    }
}

/**
 * @brief Compute Signal-to-Noise Ratio in dB
 *
 * SNR = 10 * log10( sum(signal^2) / sum(noise^2) )
 *
 * @param signal       Clean signal
 * @param noisy        Signal + noise
 * @param num_samples  Number of samples
 * @return             SNR in dB
 */
double fft_signal_snr_db(const double *signal, const double *noisy,
                           size_t num_samples)
{
    if (!signal || !noisy || num_samples == 0) return -INFINITY;

    double sig_energy = 0.0, noise_energy = 0.0;
    for (size_t n = 0; n < num_samples; n++) {
        sig_energy += signal[n] * signal[n];
        double noise = noisy[n] - signal[n];
        noise_energy += noise * noise;
    }
    if (noise_energy < 1e-30) return INFINITY;
    return 10.0 * log10(sig_energy / noise_energy);
}

/**
 * @brief Generate rectangular pulse
 *
 * p[n] = amplitude for start <= n < start+width, 0 otherwise
 *
 * @param amplitude    Pulse amplitude
 * @param start        Start sample index
 * @param width        Pulse width in samples
 * @param signal       Output buffer (pre-allocated, filled with zeros first)
 * @param num_samples  Buffer length
 */
void fft_signal_rect_pulse(double amplitude, size_t start, size_t width,
                             double *signal, size_t num_samples)
{
    if (!signal || num_samples == 0) return;
    memset(signal, 0, num_samples * sizeof(double));
    size_t end = start + width;
    if (end > num_samples) end = num_samples;
    for (size_t n = start; n < end; n++) {
        signal[n] = amplitude;
    }
}

/**
 * @brief Generate triangular pulse
 *
 * @param amplitude    Peak amplitude
 * @param center       Center sample index
 * @param half_width   Half-width in samples
 * @param signal       Output buffer (pre-allocated)
 * @param num_samples  Buffer length
 */
void fft_signal_tri_pulse(double amplitude, size_t center,
                            size_t half_width,
                            double *signal, size_t num_samples)
{
    if (!signal || num_samples == 0) return;
    memset(signal, 0, num_samples * sizeof(double));
    size_t start = (center >= half_width) ? (center - half_width) : 0;
    size_t end   = center + half_width;
    if (end > num_samples) end = num_samples;
    for (size_t n = start; n <= center && n < num_samples; n++) {
        double frac = (double)(n - start) / (double)half_width;
        signal[n] = amplitude * frac;
    }
    for (size_t n = center + 1; n < end; n++) {
        double frac = (double)(end - n) / (double)half_width;
        signal[n] = amplitude * frac;
    }
}

/**
 * @brief Generate complex exponential: x[n] = A * exp(j*(2*pi*f*t + phi))
 *
 * @param freq_hz       Frequency in Hz
 * @param sample_rate   Sample rate in Hz
 * @param amplitude     Magnitude
 * @param phase_rad     Initial phase in radians
 * @param signal        Output complex buffer (pre-allocated)
 * @param num_samples   Number of samples
 */
void fft_signal_complex_tone(double freq_hz, double sample_rate,
                               double amplitude, double phase_rad,
                               fft_complex_t *signal, size_t num_samples)
{
    if (!signal || num_samples == 0) return;
    for (size_t n = 0; n < num_samples; n++) {
        double t = (double)n / sample_rate;
        double theta = 2.0 * M_PI * freq_hz * t + phase_rad;
        signal[n] = fft_complex_make(amplitude * cos(theta),
                                      amplitude * sin(theta));
    }
}
