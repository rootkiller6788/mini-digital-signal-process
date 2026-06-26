/**
 * @file    dwt_filterbank.c
 * @brief   DWT via Filter Banks (Mallat algorithm)
 *
 * Knowledge Coverage:
 *   L3: Filter bank DWT/IDWT implementation
 *   L4: Perfect reconstruction verification
 *   L5: Stationary (undecimated) wavelet transform
 *   L4: Frequency response analysis of wavelet filters
 *
 * Reference: Mallat (1989), Vetterli & Kovacevic (1995)
 */

#include "dwt_filterbank.h"
#include "wavelet_common.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

int dwt_forward_1level(const wavelet_filter_t *filter,
                       const double *cA_in, int in_len,
                       double *cA_out, double *cD_out) {
    if (!filter || !cA_in || !cA_out || !cD_out) return -1;
    if (in_len <= 0) return -1;
    const double *h = filter->h_dec_lo;
    const double *g = filter->h_dec_hi;
    int M = filter->filter_order;
    if (!h || !g || M <= 0) return -1;
    /* Periodic boundary: for Haar (M=2), output_len = in_len/2 */
    int out_len = in_len / 2;
    for (int k = 0; k < out_len; k++) {
        double sa = 0.0, sd = 0.0;
        for (int n = 0; n < M; n++) {
            /* Use periodic extension: (2k + (M-1) - n) mod in_len */
            int idx = (2 * k + (M - 1) - n) % in_len;
            if (idx < 0) idx += in_len;
            sa += h[n] * cA_in[idx];
            sd += g[n] * cA_in[idx];
        }
        cA_out[k] = sa; cD_out[k] = sd;
    }
    return 0;
}

int dwt_inverse_1level(const wavelet_filter_t *filter,
                       const double *cA, const double *cD,
                       int half_len, double *cA_out) {
    if (!filter || !cA || !cD || !cA_out) return -1;
    if (half_len <= 0) return -1;
    const double *hr = filter->h_rec_lo;
    const double *gr = filter->h_rec_hi;
    int M = filter->filter_order;
    if (!hr || !gr || M <= 0) return -1;
    int out_len = 2 * half_len;
    for (int n = 0; n < out_len; n++) cA_out[n] = 0.0;
    for (int n = 0; n < out_len; n++) {
        double sum = 0.0;
        for (int k = 0; k < half_len; k++) {
            /* Periodic: index into half-length subband */
            int kp = k % half_len;
            if (kp < 0) kp += half_len;
            int idx = n - 2 * kp;
            /* Periodic: index into filter */
            if (idx >= 0 && idx < M)
                sum += hr[idx] * cA[kp] + gr[idx] * cD[kp];
        }
        cA_out[n] = sum;
    }
    return 0;
}


int dwt_config_init(wavelet_dwt_config_t *config,
                    const wavelet_filter_t *filter,
                    int signal_len, wavelet_extension_t ext, int max_levels) {
    if (!config || !filter || signal_len <= 0) return -1;
    memset(config, 0, sizeof(wavelet_dwt_config_t));
    config->filter = filter; config->extension = ext;
    config->orig_len = signal_len;
    int padded = wavelet_next_power_of_two(signal_len);
    if (padded < signal_len + filter->filter_order)
        padded = wavelet_next_power_of_two(signal_len + filter->filter_order);
    config->input_len = padded;
    if (max_levels <= 0)
        config->max_levels = wavelet_max_levels(padded, filter->filter_order);
    else config->max_levels = max_levels;
    config->coeff = (double*)calloc((size_t)padded, sizeof(double));
    config->bookmark = (int*)calloc((size_t)(config->max_levels+2), sizeof(int));
    config->workspace = (double*)calloc((size_t)padded, sizeof(double));
    if (!config->coeff || !config->bookmark || !config->workspace) {
        dwt_config_free(config); return -1;
    }
    return 0;
}

void dwt_config_free(wavelet_dwt_config_t *config) {
    if (!config) return;
    free(config->coeff); config->coeff = NULL;
    free(config->bookmark); config->bookmark = NULL;
    free(config->workspace); config->workspace = NULL;
    config->input_len = 0; config->max_levels = 0;
}

int dwt_multilevel_forward(wavelet_dwt_config_t *config, const double *input) {
    if (!config || !input || !config->coeff) return -1;
    int N = config->orig_len, padded = config->input_len;
    for (int i = 0; i < padded; i++)
        config->coeff[i] = (i < N) ? input[i] : 0.0;
    int cur_len = padded, J = config->max_levels;
    double *nc = (double*)malloc((size_t)padded*sizeof(double));
    double *cd = (double*)malloc((size_t)padded*sizeof(double));
    if (!nc || !cd) { free(nc); free(cd); return -1; }
    int *bm = config->bookmark;
    int doff = padded;
    for (int j = 0; j < J; j++) {
        if (cur_len < config->filter->filter_order) { J = j; break; }
        int half = (cur_len + 1)/2;
        dwt_forward_1level(config->filter, config->coeff, cur_len, nc, cd);
        doff -= half;
        memcpy(config->coeff+doff, cd, (size_t)half*sizeof(double));
        cur_len = half; memcpy(config->coeff, nc, (size_t)half*sizeof(double));
    }
    config->max_levels = J; bm[0] = 0; bm[1] = cur_len;
    int acc = cur_len;
    for (int j = 0; j < J; j++) {
        int dlen = (padded >> (J - j));
        bm[j + 1] = acc;
        acc += dlen;
    }
    free(nc); free(cd);
    return 0;
}


int dwt_multilevel_inverse(const wavelet_dwt_config_t *config, double *output) {
    if (!config || !output || !config->coeff) return -1;
    int J = config->max_levels, *bm = config->bookmark, padded = config->input_len;
    int cur_len = bm[1] - bm[0];
    double *wk = (double*)malloc((size_t)padded*sizeof(double));
    double *rc = (double*)malloc((size_t)padded*sizeof(double));
    if (!wk || !rc) { free(wk); free(rc); return -1; }
    memcpy(wk, config->coeff+bm[0], (size_t)cur_len*sizeof(double));
    for (int j = 1; j <= J; j++) {
        int ds = bm[j], de = (j < J) ? bm[j+1] : padded;
        dwt_inverse_1level(config->filter, wk, config->coeff+ds, cur_len, rc);
        cur_len *= 2; if (cur_len > padded) cur_len = padded;
        memcpy(wk, rc, (size_t)cur_len*sizeof(double));
    }
    for (int i = 0; i < config->orig_len && i < padded; i++) output[i] = wk[i];
    free(wk); free(rc); return 0;
}

const double *dwt_get_approx(const wavelet_dwt_config_t *config, int level) {
    if (!config || level < 0 || level > config->max_levels) return NULL;
    return (level == config->max_levels) ? config->coeff + config->bookmark[0]
           : config->coeff + config->bookmark[config->max_levels - level];
}

const double *dwt_get_detail(const wavelet_dwt_config_t *config, int level) {
    if (!config || level < 1 || level > config->max_levels) return NULL;
    return config->coeff + config->bookmark[level];
}

int dwt_get_level_len(const wavelet_dwt_config_t *config, int level) {
    if (!config) return 0;
    if (level == config->max_levels) return config->bookmark[1] - config->bookmark[0];
    if (level >= 1 && level < config->max_levels)
        return config->bookmark[level+1] - config->bookmark[level];
    return 0;
}

double dwt_verify_pr(const wavelet_dwt_config_t *config,
                     const double *input, double tol) {
    if (!config || !input) return tol + 1.0;
    double *coeff = (double*)calloc((size_t)config->input_len, sizeof(double));
    int *bm = (int*)calloc((size_t)(config->max_levels+2), sizeof(int));
    double *ws = (double*)calloc((size_t)config->input_len, sizeof(double));
    double *out = (double*)calloc((size_t)config->orig_len, sizeof(double));
    if (!coeff || !bm || !ws || !out) {
        free(coeff); free(bm); free(ws); free(out); return tol + 1.0;
    }
    wavelet_dwt_config_t cc = *config;
    cc.coeff = coeff; cc.bookmark = bm; cc.workspace = ws;
    dwt_multilevel_forward(&cc, input);
    dwt_multilevel_inverse(&cc, out);
    double max_err = 0.0;
    for (int i = 0; i < config->orig_len; i++) {
        double e = fabs(input[i] - out[i]); if (e > max_err) max_err = e;
    }
    free(coeff); free(bm); free(ws); free(out);
    return max_err;
}


/* =========================================================================
 * L5: Stationary (Undecimated) Wavelet Transform
 * ========================================================================= */

int swt_forward_1level(const wavelet_filter_t *filter,
                       const double *cA_in, int in_len,
                       double *cA_out, double *cD_out) {
    if (!filter || !cA_in || !cA_out || !cD_out) return -1;
    const double *h = filter->h_dec_lo, *g = filter->h_dec_hi;
    int M = filter->filter_order;
    if (!h || !g || M <= 0 || in_len <= 0) return -1;
    for (int n = 0; n < in_len; n++) {
        double sa = 0.0, sd = 0.0;
        for (int m = 0; m < M; m++) {
            int idx = n - m;
            if (idx >= 0 && idx < in_len) { sa += h[m]*cA_in[idx]; sd += g[m]*cA_in[idx]; }
        }
        cA_out[n] = sa; cD_out[n] = sd;
    }
    return 0;
}

int swt_inverse_1level(const wavelet_filter_t *filter,
                       const double *cA, const double *cD,
                       int len, double *cA_out) {
    if (!filter || !cA || !cD || !cA_out) return -1;
    const double *hr = filter->h_rec_lo, *gr = filter->h_rec_hi;
    int M = filter->filter_order;
    if (!hr || !gr || M <= 0 || len <= 0) return -1;
    for (int n = 0; n < len; n++) {
        double sum = 0.0;
        for (int k = 0; k < len; k++) {
            int idx = n - k;
            if (idx >= 0 && idx < M) sum += hr[idx]*cA[k] + gr[idx]*cD[k];
        }
        cA_out[n] = sum * 0.5;
    }
    return 0;
}

void dwt_frequency_response(const double *h, int order,
                            const double *omega, int num_freqs,
                            double *mag, double *phase) {
    if (!h || !omega || !mag || !phase || order <= 0 || num_freqs <= 0) return;
    for (int k = 0; k < num_freqs; k++) {
        double re = 0.0, im = 0.0;
        for (int n = 0; n < order; n++) {
            double theta = -omega[k] * (double)n;
            re += h[n] * cos(theta); im += h[n] * sin(theta);
        }
        mag[k] = sqrt(re*re + im*im);
        phase[k] = atan2(im, re);
    }
}
