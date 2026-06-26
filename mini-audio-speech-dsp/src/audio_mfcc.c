/**
 * @file audio_mfcc.c
 * @brief Mel-Frequency Cepstral Coefficients (MFCC) extraction.
 * Reference: Davis & Mermelstein, IEEE ASSP-28(4), 1980.
 * Knowledge: L3 (cepstrum, DCT-II), L5 (MFCC pipeline, Mel filterbank)
 */
#include "audio_mfcc.h"
#include "audio_stft.h"
#include "audio_window.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

double audio_hz_to_mel(double hz) { return 2595.0 * log10(1.0 + hz / 700.0); }
double audio_mel_to_hz(double mel) { return 700.0 * (pow(10.0, mel / 2595.0) - 1.0); }

mfcc_config_t mfcc_config_create(size_t num_ceps, size_t num_mel_filters,
    double fmin, double fmax, uint32_t sample_rate, size_t fft_size) {
    mfcc_config_t cfg; memset(&cfg, 0, sizeof(cfg));
    cfg.num_ceps = num_ceps; cfg.num_mel_filters = num_mel_filters;
    cfg.mel_fmin = fmin; cfg.mel_fmax = fmax;
    cfg.use_energy = 1; cfg.use_deltas = 0; cfg.use_delta_deltas = 0;

    double mel_low = audio_hz_to_mel(fmin), mel_high = audio_hz_to_mel(fmax);
    size_t num_bins = fft_size / 2 + 1;

    double *mel_points = (double*)malloc((num_mel_filters + 2) * sizeof(double));
    double *hz_points = (double*)malloc((num_mel_filters + 2) * sizeof(double));
    double *bin_points = (double*)malloc((num_mel_filters + 2) * sizeof(double));
    if (!mel_points || !hz_points || !bin_points) {
        free(mel_points); free(hz_points); free(bin_points); return cfg;
    }
    for (size_t i = 0; i < num_mel_filters + 2; i++)
        mel_points[i] = mel_low + i * (mel_high - mel_low) / (double)(num_mel_filters + 1);
    for (size_t i = 0; i < num_mel_filters + 2; i++) {
        hz_points[i] = audio_mel_to_hz(mel_points[i]);
        bin_points[i] = hz_points[i] * (double)fft_size / (double)sample_rate;
    }
    if (num_mel_filters > 1024) num_mel_filters = 1024;  /* safety bound */
    cfg.mel_weights = (double*)calloc(num_mel_filters * num_bins, sizeof(double));
    cfg.mel_bins_start = (size_t*)malloc(num_mel_filters * sizeof(size_t));
    cfg.mel_bins_end = (size_t*)malloc(num_mel_filters * sizeof(size_t));
    if (!cfg.mel_weights || !cfg.mel_bins_start || !cfg.mel_bins_end) {
        mfcc_config_free(&cfg); free(mel_points); free(hz_points); free(bin_points); return cfg;
    }
    for (size_t m = 0; m < num_mel_filters; m++) {
        cfg.mel_bins_start[m] = (size_t)floor(bin_points[m]);
        cfg.mel_bins_end[m] = (size_t)ceil(bin_points[m+2]);
        for (size_t k = cfg.mel_bins_start[m]; k <= cfg.mel_bins_end[m] && k < num_bins; k++) {
            double fbin = (double)k, weight;
            if (fbin <= bin_points[m]) weight = 0.0;
            else if (fbin <= bin_points[m+1])
                weight = (fbin - bin_points[m]) / (bin_points[m+1] - bin_points[m] + 1e-10);
            else if (fbin <= bin_points[m+2])
                weight = (bin_points[m+2] - fbin) / (bin_points[m+2] - bin_points[m+1] + 1e-10);
            else weight = 0.0;
            cfg.mel_weights[m * num_bins + k] = weight;
        }
    }
    free(mel_points); free(hz_points); free(bin_points);
    return cfg;
}

void mfcc_config_free(mfcc_config_t *cfg) {
    if (cfg) { free(cfg->mel_weights); free(cfg->mel_bins_start); free(cfg->mel_bins_end);
               cfg->mel_weights = NULL; cfg->mel_bins_start = NULL; cfg->mel_bins_end = NULL; }
}

mfcc_features_t* mfcc_features_alloc(size_t num_frames, size_t num_coeffs) {
    mfcc_features_t *feat = (mfcc_features_t*)calloc(1, sizeof(*feat));
    if (!feat) return NULL;
    feat->num_frames = num_frames; feat->num_coeffs = num_coeffs;
    feat->coeffs = (double*)calloc(num_frames * num_coeffs, sizeof(double));
    if (!feat->coeffs) { free(feat); return NULL; }
    return feat;
}

void mfcc_features_free(mfcc_features_t *feat) {
    if (feat) { free(feat->coeffs); free(feat); }
}

/* DCT Type-II: C[k] = sum_{n=0}^{N-1} x[n] * cos(pi*k*(n+0.5)/N) */
static void dct_type2(const double *x, size_t N, double *c, size_t K) {
    for (size_t k = 0; k < K; k++) {
        double sum = 0.0;
        for (size_t n = 0; n < N; n++)
            sum += x[n] * cos(M_PI * (double)k * ((double)n + 0.5) / (double)N);
        c[k] = sum;
    }
}

int mfcc_extract(const double *signal, size_t signal_len, uint32_t sample_rate,
    const mfcc_config_t *cfg, mfcc_features_t *feat) {
    if (!signal || !cfg || !feat || signal_len == 0) return -1;

    size_t frame_size = (size_t)(sample_rate * 0.025);
    size_t hop_size = frame_size / 2;
    size_t fft_size = 1;
    while (fft_size < frame_size) fft_size <<= 1;
    if (fft_size < 512) fft_size = 512;

    stft_config_t stft_cfg = stft_config_init(frame_size, hop_size, WINDOW_HAMMING);
    size_t num_frames = stft_num_frames(signal_len, frame_size, hop_size);
    size_t num_bins = fft_size / 2 + 1;

    stft_spectrogram_t *spec = stft_spectrogram_alloc(num_frames, num_bins, fft_size, hop_size, sample_rate);
    if (!spec) { stft_config_free(&stft_cfg); return -1; }
    if (stft_analyze(signal, signal_len, &stft_cfg, spec) != 0) {
        stft_spectrogram_free(spec); stft_config_free(&stft_cfg); return -1;
    }

    mfcc_config_t local_cfg = *cfg;
    int own_weights = 0;
    if (!local_cfg.mel_weights) {
        local_cfg = mfcc_config_create(cfg->num_ceps, cfg->num_mel_filters,
            cfg->mel_fmin, cfg->mel_fmax, sample_rate, fft_size);
        own_weights = 1;
    }

    size_t nf = num_frames < feat->num_frames ? num_frames : feat->num_frames;
    double *mel_e = (double*)malloc(local_cfg.num_mel_filters * sizeof(double));
    double *logme = (double*)malloc(local_cfg.num_mel_filters * sizeof(double));
    if (!mel_e || !logme) { free(mel_e); free(logme); goto cleanup; }

    for (size_t f = 0; f < nf; f++) {
        memset(mel_e, 0, local_cfg.num_mel_filters * sizeof(double));
        for (size_t m = 0; m < local_cfg.num_mel_filters; m++) {
            for (size_t k = local_cfg.mel_bins_start[m];
                 k <= local_cfg.mel_bins_end[m] && k < num_bins; k++) {
                double w = local_cfg.mel_weights[m * num_bins + k];
                double mag = spec->magnitude[f * num_bins + k];
                mel_e[m] += w * mag * mag;
            }
        }
        for (size_t m = 0; m < local_cfg.num_mel_filters; m++)
            logme[m] = log(mel_e[m] + 1e-10);
        dct_type2(logme, local_cfg.num_mel_filters,
                  feat->coeffs + f * feat->num_coeffs, feat->num_coeffs);
    }
    free(mel_e); free(logme);

cleanup:
    stft_spectrogram_free(spec); stft_config_free(&stft_cfg);
    if (own_weights) mfcc_config_free(&local_cfg);
    return 0;
}

/* Delta: d_t = sum_{m=1}^{M} m*(c_{t+m} - c_{t-m}) / (2*sum m^2) */
int mfcc_extract_delta(mfcc_features_t *feat, int delta_order) {
    if (!feat || delta_order < 1) return 0;
    if (feat->num_frames < 3) return -1;
    size_t NC = feat->num_coeffs, NF = feat->num_frames;
    double *deltas = (double*)malloc(NF * NC * sizeof(double));
    if (!deltas) return -1;
    int M = 2; double denom = 0.0;
    for (int m = 1; m <= M; m++) denom += 2.0 * m * m;
    for (size_t t = 0; t < NF; t++) {
        for (size_t c = 0; c < NC; c++) {
            double d = 0.0;
            for (int m = 1; m <= M; m++) {
                double cp = (t + (size_t)m < NF) ? feat->coeffs[(t+m)*NC+c] : feat->coeffs[t*NC+c];
                double cm = (t >= (size_t)m) ? feat->coeffs[(t-m)*NC+c] : feat->coeffs[t*NC+c];
                d += (double)m * (cp - cm);
            }
            deltas[t*NC + c] = d / denom;
        }
    }
    memcpy(feat->coeffs, deltas, NF * NC * sizeof(double));
    free(deltas);
    return 0;
}
