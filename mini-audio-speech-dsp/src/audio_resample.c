/**
 * @file audio_resample.c
 * @brief Sample rate conversion: sinc interpolation, decimation, polyphase.
 * Reference: Crochiere & Rabiner, "Multirate DSP" (1983)
 * Knowledge: L2 (decimation/interpolation), L5 (polyphase resampling)
 */
#include "audio_resample.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* Sinc function: sin(pi*x)/(pi*x), with limit handling */
static double sinc(double x) {
    if (fabs(x) < 1e-12) return 1.0;
    return sin(M_PI * x) / (M_PI * x);
}

/* Kaiser-windowed sinc filter for resampling */
static double resample_filter_tap(double t, double cutoff, double beta,
                                  size_t half_len) {
    if (fabs(t) < 1e-12) return cutoff;
    double x = t / (double)half_len;
    double arg = beta * sqrt(1.0 - x*x);

    /* I0 via series */
    double i0_arg = 1.0, term = 1.0, xh = arg*arg*0.25;
    for (int k = 1; k <= 25; k++) {
        term *= xh / (k*k);
        i0_arg += term;
        if (term < i0_arg * 1e-15) break;
    }
    double i0_beta = 1.0; term = 1.0; xh = beta*beta*0.25;
    for (int k = 1; k <= 25; k++) {
        term *= xh / (k*k);
        i0_beta += term;
        if (term < i0_beta * 1e-15) break;
    }

    return cutoff * sinc(cutoff * t) * (i0_arg / i0_beta);
}

resample_config_t resample_config_create(uint32_t in_rate, uint32_t out_rate,
    resample_quality_t quality) {
    resample_config_t cfg;
    memset(&cfg, 0, sizeof(cfg));
    cfg.in_rate = in_rate;
    cfg.out_rate = out_rate;
    cfg.quality = quality;
    cfg.ratio = (double)out_rate / (double)in_rate;

    size_t half_len;
    double beta;
    switch (quality) {
    case RESAMPLE_SINC_FAST:   half_len = 16;  beta = 4.0;  break;
    case RESAMPLE_SINC_MEDIUM: half_len = 32;  beta = 6.0;  break;
    case RESAMPLE_SINC_BEST:   half_len = 64;  beta = 8.0;  break;
    case RESAMPLE_LINEAR:      half_len = 1;   beta = 0.0;  break;
    default:                   half_len = 1;   beta = 0.0;  break;
    }

    cfg.filter_half_len = half_len;
    if (half_len > 0 && quality != RESAMPLE_LINEAR) {
        cfg.filter = (double*)malloc((2*half_len+1) * sizeof(double));
        if (cfg.filter) {
            double cutoff = (cfg.ratio < 1.0) ? cfg.ratio : 1.0;
            for (size_t i = 0; i < 2*half_len+1; i++) {
                double t = (double)((int)i - (int)half_len);
                cfg.filter[i] = resample_filter_tap(t, cutoff, beta, half_len);
            }
        }
    }
    return cfg;
}

void resample_config_free(resample_config_t *cfg) {
    if (cfg) { free(cfg->filter); cfg->filter = NULL; }
}

size_t resample_output_length(size_t input_len, double ratio) {
    return (size_t)ceil((double)input_len * ratio);
}

int resample_process(const resample_config_t *cfg, const double *input,
    size_t input_len, double *output, size_t *output_len) {
    if (!cfg || !input || !output || !output_len) return -1;
    if (input_len == 0 || cfg->ratio <= 0.0) return -1;

    size_t out_max = *output_len;
    size_t out_idx = 0;

    if (cfg->quality == RESAMPLE_LINEAR) {
        /* Linear interpolation */
        for (size_t i = 0; i < out_max; i++) {
            double pos = (double)i / cfg->ratio;
            size_t idx = (size_t)pos;
            if (idx + 1 >= input_len) break;
            double frac = pos - (double)idx;
            output[out_idx++] = input[idx] * (1.0 - frac) + input[idx+1] * frac;
        }
    } else if (cfg->filter && cfg->quality != RESAMPLE_ZERO_ORDER_HOLD) {
        /* Sinc interpolation */
        for (size_t i = 0; i < out_max; i++) {
            double pos = (double)i / cfg->ratio;
            double sum = 0.0;
            size_t center = (size_t)round(pos);
            size_t half = cfg->filter_half_len;
            for (size_t k = 0; k < 2*half+1; k++) {
                int src_idx = (int)center - (int)half + (int)k;
                if (src_idx >= 0 && (size_t)src_idx < input_len)
                    sum += input[src_idx] * cfg->filter[k];
            }
            output[out_idx++] = sum;
        }
    } else {
        /* Zero-order hold (nearest neighbor) */
        for (size_t i = 0; i < out_max; i++) {
            size_t idx = (size_t)((double)i / cfg->ratio);
            if (idx >= input_len) break;
            output[out_idx++] = input[idx];
        }
    }

    *output_len = out_idx;
    return 0;
}

/* Rational resampling by L/M:
 * 1. Upsample by L (insert L-1 zeros)
 * 2. Low-pass filter at min(pi/L, pi/M)
 * 3. Downsample by M (take every M-th sample) */
int resample_rational(const double *input, size_t input_len,
    size_t up, size_t down, double *output, size_t *output_len) {
    if (!input || !output || !output_len) return -1;
    if (up == 0 || down == 0) return -1;

    /* Upsample by inserting zeros */
    size_t up_len = input_len * up;
    double *up_signal = (double*)calloc(up_len, sizeof(double));
    if (!up_signal) return -1;
    for (size_t i = 0; i < input_len; i++)
        up_signal[i * up] = input[i] * (double)up;

    /* Filter with cutoff = min(1/up, 1/down) */
    double cutoff = (1.0 / up < 1.0 / down) ? (1.0 / up) : (1.0 / down);
    size_t half_len = 32;
    double *filtered = (double*)calloc(up_len, sizeof(double));
    if (!filtered) { free(up_signal); return -1; }

    for (size_t n = 0; n < up_len; n++) {
        double sum = 0.0;
        for (size_t k = 0; k < 2*half_len+1; k++) {
            int idx = (int)n - (int)half_len + (int)k;
            if (idx >= 0 && (size_t)idx < up_len) {
                double t = (double)((int)k - (int)half_len);
                sum += up_signal[idx] * cutoff * sinc(cutoff * t);
            }
        }
        filtered[n] = sum;
    }

    /* Downsample */
    size_t out_idx = 0;
    size_t out_max = *output_len;
    for (size_t i = 0; i < up_len && out_idx < out_max; i += down)
        output[out_idx++] = filtered[i];

    *output_len = out_idx;
    free(up_signal); free(filtered);
    return 0;
}
