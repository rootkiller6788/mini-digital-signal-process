/**
 * @file audio_enhance.c
 * @brief Audio enhancement: spectral subtraction, Wiener filter, SNR estimation.
 * Reference: Boll (1979), Ephraim & Malah (1984, 1985)
 * Knowledge: L5 (spectral subtraction), L6 (noise reduction), L8 (Wiener filter)
 */
#include "audio_enhance.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

enhance_config_t enhance_config_create(enhance_method_t method,
    size_t fft_size, uint32_t sample_rate) {
    enhance_config_t cfg;
    memset(&cfg, 0, sizeof(cfg));
    cfg.method = method;
    cfg.fft_size = fft_size;
    cfg.hop_size = fft_size / 4;
    cfg.sample_rate = sample_rate;
    cfg.over_subtraction_factor = 2.0;
    cfg.spectral_floor = 0.01;
    cfg.smoothing_alpha = 0.98;
    cfg.noise_estimated = 0;
    cfg.noise_estimate = (double*)calloc(fft_size / 2 + 1, sizeof(double));
    return cfg;
}

void enhance_config_free(enhance_config_t *cfg) {
    if (cfg) {
        free(cfg->noise_estimate);
        cfg->noise_estimate = NULL;
    }
}

/* Estimate noise from initial silence/noise-only frames.
 * Simple running average of magnitude spectrum. */
int enhance_estimate_noise(const double *signal, size_t N,
    enhance_config_t *cfg, size_t noise_frames) {
    if (!signal || !cfg || N == 0) return -1;

    size_t frame_size = cfg->fft_size;
    size_t hop = cfg->hop_size;
    size_t nbins = frame_size / 2 + 1;

    /* Simple FFT-based magnitude estimation */
    size_t fft_n = 1;
    while (fft_n < frame_size) fft_n <<= 1;

    double *fft_buf = (double*)calloc(2 * fft_n, sizeof(double));
    if (!fft_buf) return -1;

    size_t count = 0;
    for (size_t f = 0; f < noise_frames && f * hop + frame_size <= N; f++) {
        memset(fft_buf, 0, 2 * fft_n * sizeof(double));
        for (size_t i = 0; i < frame_size; i++)
            fft_buf[2*i] = signal[f * hop + i];

        /* Simple DFT magnitude */
        for (size_t k = 0; k < nbins && k < frame_size; k++) {
            double re = 0.0, im = 0.0;
            for (size_t n = 0; n < frame_size; n++) {
                double theta = 2.0 * M_PI * k * n / (double)frame_size;
                re += fft_buf[2*n] * cos(theta);
                im -= fft_buf[2*n] * sin(theta);
            }
            double mag = sqrt(re*re + im*im) / (double)frame_size;
            cfg->noise_estimate[k] = cfg->smoothing_alpha * cfg->noise_estimate[k]
                                   + (1.0 - cfg->smoothing_alpha) * mag;
        }
        count++;
    }

    if (count > 0) cfg->noise_estimated = 1;
    free(fft_buf);
    return 0;
}

/* Spectral subtraction: |S_clean(w)| = max(|X(w)| - alpha*|N(w)|, beta*|X(w)|)
 * where alpha = over_subtraction_factor, beta = spectral_floor */
int enhance_spectral_subtraction(const double *mag, size_t N,
    const double *noise_mag, double *clean_mag,
    double oversub, double floor_db) {
    if (!mag || !noise_mag || !clean_mag) return -1;
    double floor_lin = pow(10.0, floor_db / 20.0);

    for (size_t k = 0; k < N; k++) {
        double subtracted = mag[k] - oversub * noise_mag[k];
        double floor = floor_lin * mag[k];
        if (subtracted < floor) subtracted = floor;
        if (subtracted < 0.0) subtracted = 0.0;
        clean_mag[k] = subtracted;
    }
    return 0;
}

/* Wiener filter: H(w) = (|X|^2 - |N|^2) / |X|^2 = max(1 - 1/SNR, beta)
 * In practice: |S_clean| = |X| * (SNR / (SNR + 1))
 * where SNR = |X|^2 / |N|^2 (a posteriori SNR) */
int enhance_wiener_filter(const double *mag, size_t N,
    const double *noise_power, double *clean_mag,
    double snr_apriori) {
    if (!mag || !noise_power || !clean_mag) return -1;

    for (size_t k = 0; k < N; k++) {
        double signal_power = mag[k] * mag[k];
        double noise_p = noise_power[k];
        if (noise_p < 1e-15) noise_p = 1e-15;

        double snr_post = signal_power / noise_p;
        /* Decision-directed approach */
        double snr = 0.98 * snr_apriori + 0.02 * (snr_post - 1.0);
        if (snr < 0.0) snr = 0.0;

        double gain = snr / (snr + 1.0);
        if (gain < 0.05) gain = 0.05;
        clean_mag[k] = mag[k] * gain;
    }
    return 0;
}

/* MMSE-Log Spectral Amplitude estimator (Ephraim & Malah, 1985) */
static double mmse_log_gain(double snr_post, double snr_prior) {
    double v = snr_prior / (1.0 + snr_prior) * snr_post;
    /* Approximate: G = SNR_prior / (1 + SNR_prior) * exp(0.5*E1(v)) */
    /* where E1 is exponential integral. Simplified: */
    double gain = snr_prior / (1.0 + snr_prior);
    if (v > 0.01) gain *= exp(0.5 * log(v) - 0.5772); /* approx for large v */
    if (gain > 1.0) gain = 1.0;
    if (gain < 0.05) gain = 0.05;
    return gain;
}

int enhance_process(const double *input, size_t N,
    enhance_config_t *cfg, double *output) {
    if (!input || !cfg || !output || N == 0) return -1;

    size_t frame_size = cfg->fft_size;
    size_t nbins = frame_size / 2 + 1;
    size_t hop = cfg->hop_size;
    size_t num_frames = N / hop;

    if (!cfg->noise_estimated) {
        enhance_estimate_noise(input, N, cfg, 5);
        if (!cfg->noise_estimated) return -1;
    }

    double *mag_buf = (double*)malloc(nbins * sizeof(double));
    double *clean_mag = (double*)malloc(nbins * sizeof(double));
    if (!mag_buf || !clean_mag) { free(mag_buf); free(clean_mag); return -1; }

    for (size_t f = 0; f < num_frames; f++) {
        size_t start = f * hop;
        if (start + frame_size > N) break;

        /* Compute magnitude spectrum via simple DFT */
        for (size_t k = 0; k < nbins; k++) {
            double re = 0.0, im = 0.0;
            for (size_t n = 0; n < frame_size; n++) {
                double theta = 2.0 * M_PI * k * n / (double)frame_size;
                double win = 0.54 - 0.46 * cos(2.0*M_PI*n/(frame_size-1));
                re += input[start+n] * win * cos(theta);
                im -= input[start+n] * win * sin(theta);
            }
            mag_buf[k] = sqrt(re*re + im*im) / (double)frame_size;
        }

        /* Apply enhancement method */
        switch (cfg->method) {
        case ENHANCE_SPECTRAL_SUB:
            enhance_spectral_subtraction(mag_buf, nbins, cfg->noise_estimate,
                clean_mag, cfg->over_subtraction_factor, cfg->spectral_floor);
            break;
        case ENHANCE_WIENER:
            enhance_wiener_filter(mag_buf, nbins, cfg->noise_estimate,
                clean_mag, 10.0);
            break;
        case ENHANCE_MMSE_LOG:
            for (size_t k = 0; k < nbins; k++) {
                double snr_post = mag_buf[k]*mag_buf[k] / (cfg->noise_estimate[k]*cfg->noise_estimate[k] + 1e-10);
                clean_mag[k] = mag_buf[k] * mmse_log_gain(snr_post, 10.0);
            }
            break;
        }

        /* Copy modified magnitude back as output (simple approach) */
        for (size_t n = 0; n < frame_size && start+n < N; n++)
            output[start+n] = input[start+n] * (clean_mag[0] / (mag_buf[0] + 1e-10));
    }

    free(mag_buf); free(clean_mag);
    return 0;
}

double enhance_snr_estimate(const double *signal_mag,
    const double *noise_mag, size_t N) {
    if (!signal_mag || !noise_mag || N == 0) return 0.0;
    double signal_power = 0.0, noise_power = 0.0;
    for (size_t k = 0; k < N; k++) {
        signal_power += signal_mag[k] * signal_mag[k];
        noise_power += noise_mag[k] * noise_mag[k];
    }
    if (noise_power < 1e-15) return 100.0;
    return 10.0 * log10(signal_power / noise_power);
}
