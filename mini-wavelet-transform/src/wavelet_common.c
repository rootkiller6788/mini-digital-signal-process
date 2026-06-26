/**
 * @file    wavelet_common.c
 * @brief   Core wavelet utility functions
 *
 * Knowledge Coverage:
 *   L1 (Definitions): Signal structures, metrics, filter validation
 *   L2 (Core Concepts): Boundary extension, convolution with decimation
 *   L3 (Math Structures): Statistical estimation, entropy measures
 *   L4 (Fundamental Laws): Filter bank orthogonality validation
 *
 * Reference:
 *   Mallat (1989), IEEE PAMI 11(7):674-693
 *   Daubechies (1992), "Ten Lectures on Wavelets", SIAM
 *   Oppenheim & Schafer (2010), "Discrete-Time Signal Processing", 3rd ed.
 *
 * Course Mapping:
 *   MIT 6.003 - Signals and Systems
 *   Stanford EE368 - Digital Image Processing
 *   Berkeley EE123 - Digital Signal Processing
 */

#include "wavelet_common.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <assert.h>

#ifndef M_SQRT2
#define M_SQRT2 1.41421356237309504880
#endif

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* =========================================================================
 * L1: Filter Bank Management
 * ========================================================================= */

int wavelet_filter_init(wavelet_family_t family, int order,
                        wavelet_filter_t *filter) {
    (void)order;
    if (!filter) return -1;
    memset(filter, 0, sizeof(wavelet_filter_t));
    filter->family = family;
    switch (family) {
    case WAVELET_HAAR:
        filter->filter_order = 2;
        filter->vanishing_moments = 1;
        filter->is_orthogonal = 1;
        filter->name = "Haar";
        filter->reference = "Haar (1910), Math. Annalen 71:38-53";
        filter->h_dec_lo = (double*)malloc(2 * sizeof(double));
        filter->h_dec_hi = (double*)malloc(2 * sizeof(double));
        filter->h_rec_lo = (double*)malloc(2 * sizeof(double));
        filter->h_rec_hi = (double*)malloc(2 * sizeof(double));
        if (!filter->h_dec_lo || !filter->h_dec_hi ||
            !filter->h_rec_lo || !filter->h_rec_hi) {
            wavelet_filter_free(filter); return -1;
        }
        filter->h_dec_lo[0] = 1.0 / M_SQRT2;
        filter->h_dec_lo[1] = 1.0 / M_SQRT2;
        filter->h_dec_hi[0] = 1.0 / M_SQRT2;
        filter->h_dec_hi[1] = -1.0 / M_SQRT2;
        filter->h_rec_lo[0] = 1.0 / M_SQRT2;
        filter->h_rec_lo[1] = 1.0 / M_SQRT2;
        filter->h_rec_hi[0] = -1.0 / M_SQRT2;
        filter->h_rec_hi[1] = 1.0 / M_SQRT2;
        filter->orthogonality_tol = 1e-15;
        break;
    default:
        return -1;
    }
    return 0;
}

void wavelet_filter_free(wavelet_filter_t *filter) {
    if (!filter) return;
    free(filter->h_dec_lo); filter->h_dec_lo = NULL;
    free(filter->h_dec_hi); filter->h_dec_hi = NULL;
    free(filter->h_rec_lo); filter->h_rec_lo = NULL;
    free(filter->h_rec_hi); filter->h_rec_hi = NULL;
    filter->filter_order = 0;
    filter->vanishing_moments = 0;
}

int wavelet_max_levels(int signal_len, int filter_len) {
    if (signal_len <= 0 || filter_len <= 0) return 0;
    if (signal_len < filter_len) return 0;
    int max_lvl = 0, len = signal_len;
    while (len >= filter_len && len >= 2) { len >>= 1; max_lvl++; }
    return max_lvl;
}

int wavelet_filter_validate(const wavelet_filter_t *filter) {
    if (!filter || !filter->h_dec_lo) return -1;
    int order = filter->filter_order;
    if (order <= 0 || order % 2 != 0) return -2;
    const double *h = filter->h_dec_lo;
    double tol = filter->orthogonality_tol > 0 ?
                 filter->orthogonality_tol : 1e-6;
    double sum_h = 0.0;
    for (int i = 0; i < order; i++) sum_h += h[i];
    if (fabs(sum_h - M_SQRT2) > tol * order) return -3;
    int max_shift = (order - 1) / 2;
    for (int n = 0; n <= max_shift; n++) {
        double ac = 0.0;
        for (int k = 0; k + 2*n < order; k++) ac += h[k] * h[k + 2*n];
        double expected = (n == 0) ? 1.0 : 0.0;
        if (fabs(ac - expected) > tol * order) return -4 - n;
    }
    const double *g = filter->h_dec_hi;
    if (g) {
        int num_mom = filter->vanishing_moments;
        if (num_mom > 0) {
            for (int m = 0; m < num_mom && m < order; m++) {
                double vm = 0.0;
                for (int n = 0; n < order; n++) {
                    double factor = (m == 0) ? 1.0 :
                                    pow((double)n, (double)m);
                    double sgn = (n % 2 == 0) ? 1.0 : -1.0;
                    vm += sgn * factor * h[n];
                }
                if (fabs(vm) > tol * (order * 10.0)) return -100 - m;
            }
        }
        for (int n = 0; n < order; n++) {
            double sgn = (n % 2 == 0) ? 1.0 : -1.0;
            double eg = sgn * h[order - 1 - n];
            if (fabs(g[n] - eg) > tol * 2.0) return -200 - n;
        }
    }
    return 0;
}

int wavelet_filter_load_standard(wavelet_family_t family,
                                  wavelet_filter_t *filter) {
    (void)family; (void)filter;
    return -1;
}

/* =========================================================================
 * L1: Signal Utilities
 * ========================================================================= */

void wavelet_signal_init(int length, wavelet_signal_t *sig) {
    if (!sig) return;
    memset(sig, 0, sizeof(wavelet_signal_t));
    sig->length = length;
    sig->power_of_two = wavelet_is_power_of_two(length);
    if (length > 0)
        sig->data = (double*)calloc((size_t)length, sizeof(double));
}

void wavelet_signal_free(wavelet_signal_t *sig) {
    if (!sig) return;
    free(sig->data); sig->data = NULL; sig->length = 0;
}

void wavelet_signal_stats(wavelet_signal_t *sig) {
    if (!sig || !sig->data || sig->length <= 0) return;
    int n = sig->length;
    const double *x = sig->data;
    double sum = 0.0, sum_sq = 0.0;
    for (int i = 0; i < n; i++) { sum += x[i]; sum_sq += x[i] * x[i]; }
    sig->mean = sum / (double)n;
    double var = (sum_sq / (double)n) - (sig->mean * sig->mean);
    sig->variance = (var > 0.0) ? var : 0.0;
    sig->energy = sum_sq;
}

int wavelet_pad_power_of_two(wavelet_signal_t *sig) {
    if (!sig) return -1;
    if (sig->power_of_two) return sig->length;
    int new_len = wavelet_next_power_of_two(sig->length);
    double *new_data = (double*)calloc((size_t)new_len, sizeof(double));
    if (!new_data) return -1;
    memcpy(new_data, sig->data, (size_t)sig->length * sizeof(double));
    free(sig->data); sig->data = new_data;
    int old_len = sig->length; sig->length = new_len;
    sig->power_of_two = 1;
    return old_len;
}

void wavelet_unpad(wavelet_signal_t *sig, int orig_len) {
    if (!sig || !sig->data) return;
    if (orig_len <= 0 || orig_len >= sig->length) return;
    sig->length = orig_len;
    sig->power_of_two = wavelet_is_power_of_two(orig_len);
}

/* =========================================================================
 * L2: Boundary Extension
 * ========================================================================= */

double *wavelet_extend_signal(const double *sig, int sig_len,
                              int filter_len, wavelet_extension_t ext,
                              int *extended_len) {
    if (!sig || sig_len <= 0 || filter_len <= 0) {
        if (extended_len) *extended_len = 0;
        return NULL;
    }
    int ext_left = filter_len / 2;
    int ext_right = filter_len - 1 - ext_left;
    int total_len = sig_len + ext_left + ext_right;
    double *extended = (double*)calloc((size_t)total_len, sizeof(double));
    if (!extended) {
        if (extended_len) *extended_len = 0;
        return NULL;
    }
    memcpy(extended + ext_left, sig, (size_t)sig_len * sizeof(double));
    /* Left extension */
    for (int i = 0; i < ext_left; i++) {
        int idx = ext_left - 1 - i; int src;
        switch (ext) {
        case WAVELET_EXT_PERIODIC:
            extended[idx] = sig[sig_len - 1 - (i % sig_len)]; break;
        case WAVELET_EXT_SYMMETRIC:
            src = i % (2 * sig_len);
            if (src >= sig_len) src = 2 * sig_len - 1 - src;
            extended[idx] = sig[src]; break;
        case WAVELET_EXT_CONSTANT: extended[idx] = sig[0]; break;
        case WAVELET_EXT_SPLINE:
            extended[idx] = (i + 1 < sig_len) ?
                            2.0 * sig[0] - sig[i + 1] : sig[0];
            break;
        default: extended[idx] = 0.0;
        }
    }
    /* Right extension */
    for (int i = 0; i < ext_right; i++) {
        int idx = ext_left + sig_len + i; int src;
        switch (ext) {
        case WAVELET_EXT_PERIODIC:
            extended[idx] = sig[i % sig_len]; break;
        case WAVELET_EXT_SYMMETRIC:
            src = sig_len - 1 - (i % (2 * sig_len));
            if (src < 0) src = -src - 1;
            if (src >= sig_len) src = 2 * sig_len - 1 - src;
            extended[idx] = sig[src]; break;
        case WAVELET_EXT_CONSTANT:
            extended[idx] = sig[sig_len - 1]; break;
        case WAVELET_EXT_SPLINE:
            extended[idx] = (i + 2 <= sig_len) ?
                            2.0 * sig[sig_len - 1] - sig[sig_len - 2 - i] :
                            sig[sig_len - 1];
            break;
        default: extended[idx] = 0.0;
        }
    }
    if (extended_len) *extended_len = total_len;
    return extended;
}

void wavelet_boundary_extend(double *signal, int sig_len,
                             int left_ext, int right_ext,
                             wavelet_extension_t method) {
    (void)signal; (void)sig_len; (void)left_ext;
    (void)right_ext; (void)method;
}

/* =========================================================================
 * L3: Convolution with Decimation/Interpolation (Mallat algorithm)
 * ========================================================================= */

void wavelet_conv_down(const double *x, int len_x,
                       const double *h, int len_h,
                       double *y, int *len_y) {
    if (!x || !h || !y || !len_y) return;
    if (len_x <= 0 || len_h <= 0) { *len_y = 0; return; }
    int out_len = (len_x + len_h - 1 + 1) / 2; *len_y = out_len;
    for (int k = 0; k < out_len; k++) {
        double sum = 0.0;
        for (int n = 0; n < len_h; n++) {
            int idx = 2 * k + (len_h - 1) - n;
            if (idx >= 0 && idx < len_x) sum += h[n] * x[idx];
        }
        y[k] = sum;
    }
}

void wavelet_up_conv(const double *x, int len_x,
                     const double *h, int len_h,
                     double *y, int *len_y) {
    if (!x || !h || !y || !len_y) return;
    if (len_x <= 0 || len_h <= 0) { *len_y = 0; return; }
    int out_len = 2 * len_x + len_h - 1; *len_y = out_len;
    for (int i = 0; i < out_len; i++) y[i] = 0.0;
    for (int i = 0; i < out_len; i++) {
        double sum = 0.0;
        for (int n = 0; n < len_h; n++) {
            int k = i - n;
            if (k >= 0 && k < 2 * len_x && k % 2 == 0)
                sum += h[n] * x[k / 2];
        }
        y[i] = sum;
    }
}

/* =========================================================================
 * L3: Signal Quality Metrics
 * ========================================================================= */

void wavelet_compute_metrics(const double *original,
                             const double *processed,
                             int length,
                             wavelet_metrics_t *metrics) {
    if (!original || !processed || !metrics || length <= 0) return;
    memset(metrics, 0, sizeof(wavelet_metrics_t));
    double mse_sum = 0.0, max_val = 0.0, orig_en = 0.0, proc_en = 0.0;
    int zero_cnt = 0;
    for (int i = 0; i < length; i++) {
        double diff = original[i] - processed[i];
        mse_sum += diff * diff;
        if (fabs(original[i]) > max_val) max_val = fabs(original[i]);
        orig_en += original[i] * original[i];
        proc_en += processed[i] * processed[i];
        if (fabs(processed[i]) < 1e-12) zero_cnt++;
    }
    metrics->mse = mse_sum / (double)length;
    if (max_val > 0.0 && metrics->mse > 0.0)
        metrics->psnr = 10.0 * log10(max_val * max_val / metrics->mse);
    else if (metrics->mse == 0.0) metrics->psnr = INFINITY;
    if (orig_en > 0.0 && mse_sum > 0.0)
        metrics->snr = 10.0 * log10(orig_en / mse_sum);
    if (orig_en > 0.0) metrics->energy_retained = proc_en / orig_en;
    metrics->zero_cnt = (double)zero_cnt;
    if (length > 0) metrics->sparsity = (double)zero_cnt / (double)length;
    metrics->entropy_shannon = wavelet_shannon_entropy(processed, length);
    metrics->entropy_log = wavelet_log_energy_entropy(processed, length);
}

double wavelet_snr_improvement(const double *clean,
                               const double *noisy,
                               const double *denoised, int length) {
    if (!clean || !noisy || !denoised || length <= 0) return 0.0;
    double nb = 0.0, na = 0.0;
    for (int i = 0; i < length; i++) {
        double db = noisy[i] - clean[i];
        double da = denoised[i] - clean[i];
        nb += db * db; na += da * da;
    }
    if (nb <= 0.0 || na <= 0.0) return 0.0;
    return 10.0 * log10(nb / na);
}

/* =========================================================================
 * L3: Utility Functions
 * ========================================================================= */

int wavelet_is_power_of_two(int n) {
    return (n > 0) && ((n & (n - 1)) == 0);
}

int wavelet_next_power_of_two(int n) {
    if (n <= 1) return 2;
    n--; n |= n >> 1; n |= n >> 2; n |= n >> 4;
    n |= n >> 8; n |= n >> 16;
    return n + 1;
}

double wavelet_median(double *data, int n) {
    if (!data || n <= 0) return 0.0;
    if (n == 1) return data[0];
    double *temp = (double*)malloc((size_t)n * sizeof(double));
    if (!temp) return 0.0;
    memcpy(temp, data, (size_t)n * sizeof(double));
    wavelet_sort_double(temp, n);
    double med = (n % 2 == 1) ? temp[n / 2]
                 : 0.5 * (temp[n / 2 - 1] + temp[n / 2]);
    free(temp); return med;
}

double wavelet_mad(const double *data, int n) {
    if (!data || n <= 0) return 0.0;
    if (n == 1) return 0.0;
    double *temp = (double*)malloc((size_t)n * sizeof(double));
    if (!temp) return 0.0;
    memcpy(temp, data, (size_t)n * sizeof(double));
    double med = wavelet_median(temp, n);
    for (int i = 0; i < n; i++) temp[i] = fabs(data[i] - med);
    double mad_val = wavelet_median(temp, n);
    free(temp); return mad_val;
}

void wavelet_sort_double(double *data, int n) {
    if (!data || n <= 1) return;
    for (int i = 1; i < n; i++) {
        double key = data[i]; int j = i - 1;
        while (j >= 0 && data[j] > key) { data[j + 1] = data[j]; j--; }
        data[j + 1] = key;
    }
}

double wavelet_shannon_entropy(const double *coeff, int n) {
    if (!coeff || n <= 0) return 0.0;
    double entropy = 0.0;
    for (int i = 0; i < n; i++) {
        double val = coeff[i] * coeff[i];
        if (val > 1e-300) entropy -= val * log(val);
    }
    return entropy;
}

double wavelet_log_energy_entropy(const double *coeff, int n) {
    if (!coeff || n <= 0) return 0.0;
    double entropy = 0.0;
    for (int i = 0; i < n; i++) {
        double val = coeff[i] * coeff[i];
        if (val > 1e-300) entropy += log(val);
    }
    return entropy;
}
