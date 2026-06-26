/**
 * @file    wavelet_denoise.c
 * @brief   Wavelet-based signal denoising (Donoho-Johnstone)
 *
 * Knowledge Coverage:
 *   L5: Soft/hard/Garrote/SCAD threshold functions
 *   L5: Universal threshold (VisuShrink), level-dependent threshold
 *   L5: Noise estimation via MAD of finest detail coefficients
 *   L6: Complete denoising pipeline (DWT + threshold + IDWT)
 *   L8: Cross-validation for threshold selection
 *
 * Reference:
 *   Donoho & Johnstone (1994), Biometrika 81:425-455
 *   Donoho (1995), IEEE TIT 41:613-627
 *   Mallat (2008), "A Wavelet Tour of Signal Processing", 3rd ed., Ch. 11
 */

#include "wavelet_denoise.h"
#include "wavelet_common.h"
#include "dwt_filterbank.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

int wden_config_init(wavelet_denoise_config_t *config,
                     const wavelet_filter_t *filter,
                     wavelet_threshold_t thresh_type,
                     int signal_len, int max_levels,
                     wavelet_extension_t extension) {
    if (!config || !filter || signal_len <= 0) return -1;
    memset(config, 0, sizeof(wavelet_denoise_config_t));
    config->filter = filter; config->thresh_type = thresh_type;
    config->signal_len = signal_len; config->extension = extension;
    config->mad_scale = 0.6745;
    if (max_levels <= 0)
        config->max_levels = wavelet_max_levels(signal_len, filter->filter_order);
    else config->max_levels = max_levels;
    config->level_thresholds = (double*)calloc((size_t)(config->max_levels+1), sizeof(double));
    if (!config->level_thresholds) return -1;
    return 0;
}

void wden_config_free(wavelet_denoise_config_t *config) {
    if (!config) return;
    free(config->level_thresholds);
    config->level_thresholds = NULL;
    config->signal_len = 0;
}

double wden_estimate_noise(const double *detail_coeff, int len) {
    if (!detail_coeff || len <= 0) return 0.0;
    const double mad_factor = 0.6745;
    double *abs_vals = (double*)malloc((size_t)len * sizeof(double));
    if (!abs_vals) return 0.0;
    for (int i = 0; i < len; i++) abs_vals[i] = fabs(detail_coeff[i]);
    double mad_val = wavelet_mad(abs_vals, len);
    free(abs_vals);
    return mad_val / mad_factor;
}

double wden_universal_threshold(double sigma, int N) {
    if (sigma <= 0.0 || N <= 0) return 0.0;
    return sigma * sqrt(2.0 * log((double)N));
}

double wden_level_threshold(double sigma, int N, int level, int method) {
    if (sigma <= 0.0 || N <= 0 || level < 0) return 0.0;
    if (method == 0)
        return sigma * sqrt(2.0 * log((double)N));
    else
        return sigma * sqrt(2.0 * log((double)N / (double)(1 << level)));
}

double wden_hard_threshold(double w, double T) {
    return (fabs(w) > T) ? w : 0.0;
}

double wden_soft_threshold(double w, double T) {
    if (fabs(w) <= T) return 0.0;
    return (w > 0.0) ? (w - T) : (w + T);
}

double wden_semisoft_threshold(double w, double T1, double T2) {
    double aw = fabs(w);
    if (aw <= T1) return 0.0;
    if (aw >= T2) return w;
    double sgn = (w > 0.0) ? 1.0 : -1.0;
    return sgn * T2 * (aw - T1) / (T2 - T1);
}

double wden_garrote_threshold(double w, double T) {
    double aw = fabs(w);
    if (aw <= T) return 0.0;
    return w - T * T / w;
}

double wden_firm_threshold(double w, double T1, double T2) {
    double aw = fabs(w);
    if (aw <= T1) return 0.0;
    if (aw >= T2) return w;
    double sgn = (w > 0.0) ? 1.0 : -1.0;
    return sgn * T2 * (aw - T1) / (T2 - T1);
}

double wden_scad_threshold(double w, double lambda, double a) {
    double aw = fabs(w);
    if (aw <= lambda) return wden_soft_threshold(w, lambda);
    if (aw <= a * lambda) {
        double sgn = (w > 0.0) ? 1.0 : -1.0;
        return sgn * ((a - 1.0) * lambda - (a * lambda - aw)) / (a - 1.0);
    }
    return w;
}

void wden_apply_threshold(double *coeff, int len, double thresh,
                          wavelet_threshold_t type) {
    if (!coeff || len <= 0) return;
    for (int i = 0; i < len; i++) {
        switch (type) {
        case WAVELET_THRESH_HARD: coeff[i] = wden_hard_threshold(coeff[i], thresh); break;
        case WAVELET_THRESH_SOFT: coeff[i] = wden_soft_threshold(coeff[i], thresh); break;
        case WAVELET_THRESH_GARROTE: coeff[i] = wden_garrote_threshold(coeff[i], thresh); break;
        default: break;
        }
    }
}

void wden_apply_level_threshold(double *coeff, const int *bookmark,
                                int max_levels, const double *level_thresh,
                                wavelet_threshold_t type) {
    if (!coeff || !bookmark || !level_thresh || max_levels <= 0) return;
    for (int j = 1; j <= max_levels; j++) {
        int start = bookmark[j];
        int end = (j < max_levels) ? bookmark[j+1] : bookmark[max_levels+1];
        wden_apply_threshold(coeff + start, end - start, level_thresh[j-1], type);
    }
}


int wden_process(wavelet_denoise_config_t *config,
                 const double *noisy_input, double *denoised_out) {
    if (!config || !noisy_input || !denoised_out) return -1;
    int N = config->signal_len, J = config->max_levels;
    wavelet_dwt_config_t dwt_cfg;
    if (dwt_config_init(&dwt_cfg, config->filter, N, config->extension, J) != 0)
        return -1;
    dwt_multilevel_forward(&dwt_cfg, noisy_input);
    double sigma = wden_estimate_noise(
        dwt_cfg.coeff + dwt_cfg.bookmark[1],
        dwt_cfg.bookmark[2] - dwt_cfg.bookmark[1]);
    config->noise_sigma = sigma;
    if (config->use_scale_dependent) {
        for (int j = 1; j <= J; j++) {
            int dlen = dwt_get_level_len(&dwt_cfg, j);
            config->level_thresholds[j-1] = wden_level_threshold(sigma, N, j, 0);
        }
        wden_apply_level_threshold(dwt_cfg.coeff, dwt_cfg.bookmark, J,
                                   config->level_thresholds, config->thresh_type);
    } else {
        config->threshold = wden_universal_threshold(sigma, N);
        for (int j = 1; j <= J; j++) {
            int dstart = dwt_cfg.bookmark[j];
            int dend = (j < J) ? dwt_cfg.bookmark[j+1] : dwt_cfg.input_len;
            wden_apply_threshold(dwt_cfg.coeff + dstart, dend - dstart,
                                 config->threshold, config->thresh_type);
        }
    }
    dwt_multilevel_inverse(&dwt_cfg, denoised_out);
    dwt_config_free(&dwt_cfg);
    return 0;
}

int wden_cross_validate(const double *noisy_input, int len,
                        wavelet_denoise_config_t *config,
                        double t_min, double t_max, double t_step,
                        double *best_thresh) {
    if (!noisy_input || !config || !best_thresh || len <= 0) return -1;
    if (t_min >= t_max || t_step <= 0.0) return -1;
    int num_steps = (int)((t_max - t_min) / t_step) + 1;
    double best_mse = INFINITY;
    double best_t = t_min;
    double *test_out = (double*)malloc((size_t)len * sizeof(double));
    if (!test_out) return -1;
    wavelet_denoise_config_t cfg_copy = *config;
    cfg_copy.level_thresholds = (double*)calloc(
        (size_t)(config->max_levels+1), sizeof(double));
    if (!cfg_copy.level_thresholds) { free(test_out); return -1; }
    for (int s = 0; s < num_steps; s++) {
        double t = t_min + (double)s * t_step;
        if (t > t_max) t = t_max;
        cfg_copy.threshold = t;
        cfg_copy.use_scale_dependent = 0;
        wden_process(&cfg_copy, noisy_input, test_out);
        double mse = 0.0;
        for (int i = 0; i < len; i++) {
            double diff = noisy_input[i] - test_out[i];
            mse += diff * diff;
        }
        mse /= (double)len;
        if (mse < best_mse) { best_mse = mse; best_t = t; }
    }
    *best_thresh = best_t;
    free(test_out);
    free(cfg_copy.level_thresholds);
    return 0;
}
