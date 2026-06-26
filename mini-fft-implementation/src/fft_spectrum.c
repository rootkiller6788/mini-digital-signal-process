/**
 * @file fft_spectrum.c
 * @brief Spectral analysis: window functions, periodogram, Welch method, peak finding
 *
 * Reference: Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed, Ch. 10.
 *            Welch, P.D. (1967), "The Use of Fast Fourier Transform for the
 *            Estimation of Power Spectra", IEEE Trans. Audio Electroacoust.
 *            Harris, F.J. (1978), "On the use of windows for harmonic analysis
 *            with the discrete Fourier transform", Proc. IEEE.
 */
#include "fft_core.h"
#include "fft_radix2.h"
#include "fft_spectrum.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ============================================================================
 * Window Functions
 * ============================================================================ */

/**
 * @brief Modified Bessel function I0(x) for Kaiser window
 *
 * I0(x) = sum_{k=0}^{inf} (x^2/4)^k / (k!)^2
 *
 * Uses series expansion with enough terms for double precision.
 * This is the core computation behind the Kaiser-Bessel window family.
 *
 * @param x  Argument
 * @return   I0(x)
 */
static double bessel_i0(double x)
{
    double sum = 1.0;
    double term = 1.0;
    double x2 = x * x / 4.0;

    for (int k = 1; k < 50; k++) {
        term *= x2 / (double)(k * k);
        sum += term;
        if (term < 1e-16 * sum) break; /* Convergence check */
    }
    return sum;
}

window_obj_t *window_create(size_t len, window_type_t type, double beta)
{
    if (len == 0) return NULL;

    window_obj_t *win = (window_obj_t *)calloc(1, sizeof(window_obj_t));
    if (!win) return NULL;

    win->window = (double *)malloc(len * sizeof(double));
    if (!win->window) {
        free(win);
        return NULL;
    }

    win->len = len;
    win->type = type;
    win->beta = beta;

    double sum_w = 0.0;
    double sum_w2 = 0.0;

    switch (type) {
        case WINDOW_RECTANGULAR:
            for (size_t n = 0; n < len; n++) {
                win->window[n] = 1.0;
                sum_w += 1.0;
                sum_w2 += 1.0;
            }
            break;

        case WINDOW_HANN:
            for (size_t n = 0; n < len; n++) {
                double val = 0.5 * (1.0 - cos(2.0 * M_PI * n / (len - 1)));
                win->window[n] = val;
                sum_w += val;
                sum_w2 += val * val;
            }
            break;

        case WINDOW_HAMMING:
            for (size_t n = 0; n < len; n++) {
                double val = 0.54 - 0.46 * cos(2.0 * M_PI * n / (len - 1));
                win->window[n] = val;
                sum_w += val;
                sum_w2 += val * val;
            }
            break;

        case WINDOW_BLACKMAN:
            for (size_t n = 0; n < len; n++) {
                double val = 0.42
                           - 0.5 * cos(2.0 * M_PI * n / (len - 1))
                           + 0.08 * cos(4.0 * M_PI * n / (len - 1));
                win->window[n] = val;
                sum_w += val;
                sum_w2 += val * val;
            }
            break;

        case WINDOW_KAISER: {
            double denom = bessel_i0(beta);
            if (denom < 1e-30) denom = 1.0;
            for (size_t n = 0; n < len; n++) {
                double x = 2.0 * (double)n / (double)(len - 1) - 1.0;
                double arg = beta * sqrt(1.0 - x * x);
                double val = bessel_i0(arg) / denom;
                win->window[n] = val;
                sum_w += val;
                sum_w2 += val * val;
            }
            break;
        }

        case WINDOW_FLATTOP: {
            /* Flat-top coefficients for max amplitude accuracy */
            const double a0 = 0.21557895;
            const double a1 = -0.41663158;
            const double a2 = 0.277263158;
            const double a3 = -0.083578947;
            const double a4 = 0.006947368;
            for (size_t n = 0; n < len; n++) {
                double theta = 2.0 * M_PI * n / (len - 1);
                double val = a0
                           + a1 * cos(theta)
                           + a2 * cos(2.0 * theta)
                           + a3 * cos(3.0 * theta)
                           + a4 * cos(4.0 * theta);
                win->window[n] = val;
                sum_w += val;
                sum_w2 += val * val;
            }
            break;
        }

        case WINDOW_BARTLETT:
            for (size_t n = 0; n < len; n++) {
                double val = 1.0 - fabs(2.0 * (double)n / (double)(len - 1) - 1.0);
                win->window[n] = val;
                sum_w += val;
                sum_w2 += val * val;
            }
            break;

        case WINDOW_BLACKMAN_HARRIS: {
            /* 4-term Blackman-Harris, -92 dB sidelobes */
            const double a0 = 0.35875;
            const double a1 = 0.48829;
            const double a2 = 0.14128;
            const double a3 = 0.01168;
            for (size_t n = 0; n < len; n++) {
                double theta = 2.0 * M_PI * n / (len - 1);
                double val = a0
                           - a1 * cos(theta)
                           + a2 * cos(2.0 * theta)
                           - a3 * cos(3.0 * theta);
                win->window[n] = val;
                sum_w += val;
                sum_w2 += val * val;
            }
            break;
        }

        case WINDOW_NUTTALL: {
            /* 4-term Nuttall, continuous first derivative */
            const double a0 = 0.355768;
            const double a1 = 0.487396;
            const double a2 = 0.144232;
            const double a3 = 0.012604;
            for (size_t n = 0; n < len; n++) {
                double theta = 2.0 * M_PI * n / (len - 1);
                double val = a0
                           - a1 * cos(theta)
                           + a2 * cos(2.0 * theta)
                           - a3 * cos(3.0 * theta);
                win->window[n] = val;
                sum_w += val;
                sum_w2 += val * val;
            }
            break;
        }

        default:
            /* Fallback to rectangular */
            for (size_t n = 0; n < len; n++) {
                win->window[n] = 1.0;
                sum_w += 1.0;
                sum_w2 += 1.0;
            }
            break;
    }

    /* Window metrics */
    win->coherent_gain = sum_w / (double)len;
    /* Equivalent noise bandwidth: N * sum(w^2) / (sum(w))^2 */
    win->equiv_noise_bw = (sum_w > 1e-30)
        ? (double)len * sum_w2 / (sum_w * sum_w)
        : 1.0;

    return win;
}

void window_destroy(window_obj_t *win)
{
    if (!win) return;
    free(win->window);
    free(win);
}

void window_apply(const double *x, const window_obj_t *win, double *y, size_t N)
{
    if (!x || !win || !win->window || !y || N == 0) return;
    size_t wlen = win->len;
    if (wlen > N) wlen = N;

    for (size_t n = 0; n < N; n++) {
        double w = (n < wlen) ? win->window[n] : 0.0;
        y[n] = x[n] * w;
    }
}

void window_apply_complex(const fft_complex_t *x, const window_obj_t *win,
                           fft_complex_t *y, size_t N)
{
    if (!x || !win || !win->window || !y || N == 0) return;
    size_t wlen = win->len;
    if (wlen > N) wlen = N;

    for (size_t n = 0; n < N; n++) {
        double w = (n < wlen) ? win->window[n] : 0.0;
        y[n] = fft_complex_scale(w, x[n]);
    }
}

double window_kaiser_beta(double attenuation_db)
{
    if (attenuation_db <= 21.0) {
        return 0.0;
    } else if (attenuation_db <= 50.0) {
        double A = attenuation_db;
        return 0.5842 * pow(A - 21.0, 0.4) + 0.07886 * (A - 21.0);
    } else {
        return 0.1102 * (attenuation_db - 8.7);
    }
}

size_t window_kaiser_order(double attenuation_db, double transition_width)
{
    if (transition_width <= 0.0) return 1;
    double A = attenuation_db;
    double N = (A - 8.0) / (2.285 * transition_width);
    return (size_t)ceil(N);
}

/* ============================================================================
 * Spectrum Management
 * ============================================================================ */

spectrum_t *spectrum_create(size_t N, double sample_rate)
{
    if (N == 0) return NULL;

    spectrum_t *spec = (spectrum_t *)calloc(1, sizeof(spectrum_t));
    if (!spec) return NULL;

    spec->N = N;
    spec->sample_rate = sample_rate;
    size_t num_bins = N / 2 + 1;

    spec->magnitude = (double *)calloc(num_bins, sizeof(double));
    spec->phase     = (double *)calloc(num_bins, sizeof(double));
    spec->power     = (double *)calloc(num_bins, sizeof(double));
    spec->freq_bins = (double *)calloc(num_bins, sizeof(double));

    if (!spec->magnitude || !spec->phase || !spec->power || !spec->freq_bins) {
        spectrum_destroy(spec);
        return NULL;
    }

    /* Pre-compute frequency axis */
    for (size_t k = 0; k < num_bins; k++) {
        spec->freq_bins[k] = (double)k * sample_rate / (double)N;
    }

    return spec;
}

void spectrum_destroy(spectrum_t *spec)
{
    if (!spec) return;
    free(spec->magnitude);
    free(spec->phase);
    free(spec->power);
    free(spec->freq_bins);
    free(spec);
}

void spectrum_compute_power(const fft_complex_t *X, size_t N, spectrum_t *spec)
{
    if (!X || !spec || N == 0) return;

    size_t num_bins = N / 2 + 1;

    /* DC component (k=0): no factor of 2 */
    spec->magnitude[0] = fft_complex_mag(X[0]);
    spec->phase[0]     = fft_complex_phase(X[0]);
    spec->power[0]     = fft_complex_mag2(X[0]) / (double)N;

    /* Positive frequencies k=1..N/2-1 */
    for (size_t k = 1; k < num_bins - 1; k++) {
        double mag = fft_complex_mag(X[k]);
        spec->magnitude[k] = mag;
        spec->phase[k]     = fft_complex_phase(X[k]);
        /* Factor of 2 for one-sided spectrum (energy in negative freq folded) */
        spec->power[k] = 2.0 * fft_complex_mag2(X[k]) / (double)N;
    }

    /* Nyquist component (k=N/2): no factor of 2 (same for N even) */
    if (N > 1 && N % 2 == 0) {
        size_t kn = num_bins - 1;
        spec->magnitude[kn] = fft_complex_mag(X[kn]);
        spec->phase[kn]     = fft_complex_phase(X[kn]);
        spec->power[kn]     = fft_complex_mag2(X[kn]) / (double)N;
    }
}

/* ============================================================================
 * Periodogram
 * ============================================================================ */

int spectrum_periodogram(const double *x, size_t N,
                          const window_obj_t *win,
                          spectrum_t *spec,
                          size_t pad_to)
{
    if (!x || !spec || N == 0) return -1;

    size_t fft_N = (pad_to > 0) ? pad_to : fft_next_power_of_two(N);
    size_t num_bins = fft_N / 2 + 1;

    /* Recreate spec if FFT size differs */
    if (fft_N != spec->N) {
        /* We cannot resize the spec here; caller must provide correct size */
        fft_N = spec->N;
        num_bins = fft_N / 2 + 1;
    }

    /* Allocate work buffer */
    fft_complex_t *X = (fft_complex_t *)calloc(fft_N, sizeof(fft_complex_t));
    if (!X) return -1;

    /* Apply window and load into complex array */
    if (win && win->window) {
        size_t wlen = (win->len < N) ? win->len : N;
        for (size_t n = 0; n < wlen; n++) {
            X[n] = fft_complex_make(x[n] * win->window[n], 0.0);
        }
    } else {
        for (size_t n = 0; n < N; n++) {
            X[n] = fft_complex_make(x[n], 0.0);
        }
    }

    /* FFT */
    if (fft_is_power_of_two(fft_N)) {
        fft_radix2_dit(X, fft_N, FFT_FORWARD);
    } else {
        fft_direct_dft(X, X, fft_N, FFT_FORWARD);
    }

    /* Compute power spectrum */
    spectrum_compute_power(X, fft_N, spec);

    /* Window energy normalization */
    if (win && win->window) {
        double U = 0.0; /* S1 = sum(w[n]^2) / N */
        size_t wlen = (win->len < N) ? win->len : N;
        for (size_t n = 0; n < wlen; n++) {
            U += win->window[n] * win->window[n];
        }
        U /= (double)wlen;

        if (U > 1e-30) {
            for (size_t k = 0; k < num_bins; k++) {
                spec->power[k] /= U;
                /* Magnitude also scaled for consistency */
                spec->magnitude[k] /= sqrt(U);
            }
        }
    }

    free(X);
    return 0;
}

/* ============================================================================
 * Welch Method for Power Spectral Density
 * ============================================================================ */

int spectrum_welch(const double *x, size_t L,
                    size_t segment_len, double overlap,
                    window_type_t win_type,
                    spectrum_t *spec)
{
    if (!x || !spec || L == 0 || segment_len == 0 || segment_len > L) return -1;
    if (overlap < 0.0 || overlap >= 1.0) return -1;

    size_t fft_N = spec->N;
    size_t num_bins = fft_N / 2 + 1;

    /* Create window */
    window_obj_t *win = window_create(segment_len, win_type, 0.0);
    if (!win) return -1;

    /* Clear accumulation buffers */
    memset(spec->power, 0, num_bins * sizeof(double));

    size_t step = (size_t)((double)segment_len * (1.0 - overlap));
    if (step == 0) step = 1;
    size_t num_segments = 0;

    fft_complex_t *X = (fft_complex_t *)calloc(fft_N, sizeof(fft_complex_t));
    if (!X) {
        window_destroy(win);
        return -1;
    }

    double U = 0.0; /* Window energy correction */
    for (size_t n = 0; n < segment_len; n++) {
        U += win->window[n] * win->window[n];
    }
    U /= (double)segment_len;

    for (size_t start = 0; start + segment_len <= L; start += step) {
        /* Load windowed segment */
        memset(X, 0, fft_N * sizeof(fft_complex_t));
        for (size_t n = 0; n < segment_len; n++) {
            double val = x[start + n] * win->window[n];
            X[n] = fft_complex_make(val, 0.0);
        }

        /* FFT */
        if (fft_is_power_of_two(fft_N)) {
            fft_radix2_dit(X, fft_N, FFT_FORWARD);
        } else {
            fft_direct_dft(X, X, fft_N, FFT_FORWARD);
        }

        /* Accumulate power */
        for (size_t k = 0; k < num_bins; k++) {
            double pwr = fft_complex_mag2(X[k]);
            /* One-sided factor of 2 */
            if (k > 0 && k < num_bins - 1) pwr *= 2.0;
            spec->power[k] += pwr;
        }

        num_segments++;
    }

    /* Average and normalize */
    if (num_segments > 0 && U > 1e-30) {
        double norm = (double)(fft_N * num_segments) * U;
        for (size_t k = 0; k < num_bins; k++) {
            spec->power[k] /= norm;
            spec->magnitude[k] = sqrt(spec->power[k]);
            /* Phase: accumulated from last segment */
        }
    }

    free(X);
    window_destroy(win);
    return 0;
}

/* ============================================================================
 * Peak Finding in Spectrum
 * ============================================================================ */

int spectrum_find_peaks(const spectrum_t *spec,
                         double *peaks_hz, double *peak_power,
                         int max_peaks, double threshold_db)
{
    if (!spec || !spec->power || !peaks_hz || !peak_power || max_peaks <= 0) {
        return 0;
    }

    size_t num_bins = spec->N / 2 + 1;

    /* Find maximum power for threshold reference */
    double max_power = 0.0;
    for (size_t k = 1; k < num_bins - 1; k++) {
        if (spec->power[k] > max_power) max_power = spec->power[k];
    }
    if (max_power < 1e-30) return 0;

    double threshold_linear = max_power * pow(10.0, -threshold_db / 10.0);

    /* Find local maxima above threshold */
    int num_found = 0;
    for (size_t k = 1; k < num_bins - 1 && num_found < max_peaks; k++) {
        /* Check if local maximum */
        if (spec->power[k] > spec->power[k-1] &&
            spec->power[k] > spec->power[k+1] &&
            spec->power[k] >= threshold_linear) {

            /* Quadratic interpolation for sub-bin accuracy */
            double alpha = spec->power[k-1];
            double beta  = spec->power[k];
            double gamma = spec->power[k+1];
            double denom = alpha - 2.0 * beta + gamma;
            double delta = 0.0;
            if (fabs(denom) > 1e-30) {
                delta = 0.5 * (alpha - gamma) / denom;
            }
            double peak_bin = (double)k + delta;

            peaks_hz[num_found] = peak_bin * spec->sample_rate / (double)spec->N;
            peak_power[num_found] = beta - 0.25 * (alpha - gamma) * delta;
            num_found++;
        }
    }

    return num_found;
}

/* ============================================================================
 * Signal Statistics
 * ============================================================================ */

void signal_compute_stats(const double *x, size_t N, signal_stats_t *stats)
{
    if (!x || !stats || N == 0) {
        if (stats) {
            memset(stats, 0, sizeof(signal_stats_t));
        }
        return;
    }

    double sum = 0.0, sum_sq = 0.0;
    double min_val = x[0], max_val = x[0];

    for (size_t n = 0; n < N; n++) {
        double val = x[n];
        sum += val;
        sum_sq += val * val;
        if (val < min_val) min_val = val;
        if (val > max_val) max_val = val;
    }

    stats->min_val = min_val;
    stats->max_val = max_val;
    stats->mean = sum / (double)N;
    stats->variance = (sum_sq / (double)N) - (stats->mean * stats->mean);
    if (stats->variance < 0.0) stats->variance = 0.0;
    stats->rms = sqrt(sum_sq / (double)N);
}

/* ============================================================================
 * Additional spectrum utilities
 * ============================================================================ */

/**
 * @brief Compute cumulative sum of power spectrum (for energy percentiles)
 *
 * S[k] = sum_{i=0}^{k} P[i] / sum_{i=0}^{N/2} P[i]
 *
 * @param spec   Input spectrum with power computed
 * @param cumsum Output cumulative sum array, length N/2+1 (pre-allocated)
 */
void spectrum_cumulative_power(const spectrum_t *spec, double *cumsum)
{
    if (!spec || !spec->power || !cumsum) return;

    size_t num_bins = spec->N / 2 + 1;
    double total = 0.0;
    for (size_t k = 0; k < num_bins; k++) {
        total += spec->power[k];
    }

    if (total < 1e-30) {
        for (size_t k = 0; k < num_bins; k++) cumsum[k] = 0.0;
        return;
    }

    double running = 0.0;
    for (size_t k = 0; k < num_bins; k++) {
        running += spec->power[k];
        cumsum[k] = running / total;
    }
}

/**
 * @brief Find bandwidth containing given fraction of total power
 *
 * Returns frequency range [f_low, f_high] containing `fraction` of total power.
 *
 * @param spec       Input spectrum
 * @param fraction   Energy fraction [0, 1] (e.g., 0.99 for 99% bandwidth)
 * @param f_low      Output: lower bound frequency, Hz
 * @param f_high     Output: upper bound frequency, Hz
 */
void spectrum_power_bandwidth(const spectrum_t *spec, double fraction,
                               double *f_low, double *f_high)
{
    if (!spec || !spec->power || !f_low || !f_high) return;

    size_t num_bins = spec->N / 2 + 1;
    double *cumsum = (double *)malloc(num_bins * sizeof(double));
    if (!cumsum) {
        *f_low = 0.0; *f_high = 0.0;
        return;
    }

    spectrum_cumulative_power(spec, cumsum);

    /* Find lower bound: first bin where cumsum >= (1-fraction)/2 */
    double low_thresh = (1.0 - fraction) / 2.0;
    double high_thresh = 1.0 - low_thresh;

    size_t low_bin = 0, high_bin = num_bins - 1;
    for (size_t k = 0; k < num_bins; k++) {
        if (cumsum[k] >= low_thresh && low_bin == 0) low_bin = k;
        if (cumsum[k] >= high_thresh) {
            high_bin = k;
            break;
        }
    }

    *f_low = spec->freq_bins[low_bin];
    *f_high = spec->freq_bins[high_bin];

    free(cumsum);
}

/**
 * @brief Compute total harmonic distortion (THD) from spectrum
 *
 * Given fundamental frequency f0, computes:
 * THD = sqrt(sum(P[harmonics])) / P[f0] * 100%
 *
 * @param spec         Input power spectrum
 * @param fundamental_hz Fundamental frequency, Hz
 * @param num_harmonics  Number of harmonics to include (e.g., 5)
 * @return             THD percentage [0, 100], or -1 on error
 */
double spectrum_thd(const spectrum_t *spec, double fundamental_hz,
                     int num_harmonics)
{
    if (!spec || !spec->power || fundamental_hz <= 0.0 || num_harmonics < 1) {
        return -1.0;
    }

    size_t f0_bin = fft_freq_to_bin(fundamental_hz, spec->N, spec->sample_rate);
    size_t num_bins = spec->N / 2 + 1;

    if (f0_bin >= num_bins) return -1.0;

    double P_fund = spec->power[f0_bin];
    if (P_fund < 1e-30) return -1.0;

    double P_harm = 0.0;
    for (int h = 2; h <= num_harmonics + 1; h++) {
        double harm_freq = fundamental_hz * (double)h;
        size_t h_bin = fft_freq_to_bin(harm_freq, spec->N, spec->sample_rate);
        if (h_bin < num_bins) {
            P_harm += spec->power[h_bin];
        }
    }

    return sqrt(P_harm / P_fund) * 100.0;
}

/**
 * @brief Compute signal-to-noise and distortion ratio (SINAD)
 *
 * SINAD = 10*log10(P_signal / P_noise_distortion)
 *
 * @param spec         Power spectrum
 * @param signal_freqs Array of signal frequencies, Hz
 * @param num_signals  Number of signal frequencies
 * @param bandwidth_hz Analysis bandwidth (excludes signals within this range)
 * @return             SINAD in dB
 */
double spectrum_sinad(const spectrum_t *spec,
                       const double *signal_freqs, size_t num_signals,
                       double bandwidth_hz)
{
    if (!spec || !spec->power || !signal_freqs || num_signals == 0) {
        return -INFINITY;
    }

    size_t num_bins = spec->N / 2 + 1;
    size_t bw_bins = fft_freq_to_bin(bandwidth_hz, spec->N, spec->sample_rate);

    double P_signal = 0.0;
    double P_noise  = 0.0;

    for (size_t k = 0; k < num_bins; k++) {
        int is_signal = 0;
        double bin_freq = spec->freq_bins[k];

        for (size_t s = 0; s < num_signals && !is_signal; s++) {
            if (fabs(bin_freq - signal_freqs[s]) <= bandwidth_hz) {
                is_signal = 1;
                /* Include neighboring bins within bandwidth */
                if (k >= bw_bins && k + bw_bins < num_bins) {
                    /* Only count the exact signal bin */
                    if (fabs(bin_freq - signal_freqs[s]) < spec->sample_rate / (double)spec->N) {
                        P_signal += spec->power[k];
                        is_signal = 2; /* Mark as counted */
                    }
                }
            }
        }

        if (is_signal != 2) {
            P_noise += spec->power[k];
        }
    }

    if (P_noise < 1e-30) return INFINITY;
    return 10.0 * log10(P_signal / P_noise);
}

/**
 * @brief Interpolate spectrum value at arbitrary frequency using sinc interpolation
 *
 * Uses Dirichlet kernel (periodic sinc) for exact interpolation of DFT samples.
 * This is the correct interpolation for bandlimited periodic signals.
 *
 * X(f) = sum_{k=0}^{N-1} X[k] * sin(pi*(f*T - k)) / (N * sin(pi*(f*T - k)/N))
 *
 * @param X      Complex DFT bins, length N
 * @param N      FFT size
 * @param freq   Target frequency, Hz
 * @param fs     Sample rate, Hz
 * @return       Interpolated complex value at freq
 */
fft_complex_t spectrum_interpolate(const fft_complex_t *X, size_t N,
                                     double freq, double fs)
{
    if (!X || N == 0 || fs <= 0.0) {
        return fft_complex_make(0.0, 0.0);
    }

    double bin_cont = freq * (double)N / fs;  /* Continuous bin index */
    fft_complex_t result = fft_complex_make(0.0, 0.0);

    /* Dirichlet interpolation using N/2 nearest bins for efficiency */
    int center = (int)round(bin_cont);
    int radius = 16;
    int lo = center - radius;
    int hi = center + radius;
    if (lo < 0) lo = 0;
    if (hi >= (int)N) hi = (int)N - 1;

    (void)(M_PI * bin_cont / (double)N); /* alpha reserved for full Dirichlet formula */
    for (int k = lo; k <= hi; k++) {
        double delta = M_PI * (bin_cont - (double)k);
        double denom = (double)N * sin(delta / (double)N);
        double kern;
        if (fabs(denom) < 1e-30) {
            kern = 1.0; /* Limit: sin(N*x)/(N*sin(x)) -> 1 as x -> 0 */
        } else {
            kern = sin(delta) / denom;
        }
        result.re += X[k].re * kern;
        result.im += X[k].im * kern;
    }

    return result;
}
