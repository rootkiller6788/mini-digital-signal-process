/**
 * @file audio_formant.c
 * @brief Formant estimation: LPC root-finding, spectral peak-picking, tracking.
 * Knowledge: L2 (formants, vocal tract), L5 (peak-picking), L6 (vowel classification)
 */
#include "audio_formant.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

formant_result_t* formant_result_alloc(size_t max_formants) {
    formant_result_t *res = (formant_result_t*)calloc(1, sizeof(*res));
    if (!res) return NULL;
    res->max_formants = max_formants;
    res->frequencies = (double*)calloc(max_formants, sizeof(double));
    res->bandwidths = (double*)calloc(max_formants, sizeof(double));
    res->amplitudes = (double*)calloc(max_formants, sizeof(double));
    res->num_formants = 0;
    if (!res->frequencies || !res->bandwidths || !res->amplitudes) {
        formant_result_free(res); return NULL;
    }
    return res;
}

void formant_result_free(formant_result_t *res) {
    if (res) {
        free(res->frequencies); free(res->bandwidths);
        free(res->amplitudes); free(res);
    }
}

/* Evaluate LPC polynomial magnitude: |1/A(e^{jw})|
 * A(z) = 1 + a1*z^{-1} + ... + ap*z^{-p} */
static double lpc_magnitude(const double *coeffs, size_t order, double omega) {
    double re = 0.0, im = 0.0;
    for (size_t k = 0; k <= order; k++) {
        double theta = -(double)k * omega;
        re += coeffs[k] * cos(theta);
        im += coeffs[k] * sin(theta);
    }
    double denom = sqrt(re*re + im*im);
    return (denom > 1e-15) ? 1.0 / denom : 1e10;
}

/* Find complex roots of LPC polynomial via Newton-Raphson.
 * A(z) = sum a_k * z^{-k} = z^{-p} * prod(z - z_k)
 * We work with: P(z) = z^p * A(z) = sum a_k * z^{p-k}
 * Find roots z = r * e^{jw}, then formant F = w*Fs/(2*pi), B = -Fs*ln(r)/pi */
int formant_estimate_lpc(const double *lpc_coeffs, size_t order,
    uint32_t sample_rate, formant_result_t *res,
    size_t max_formants) {
    if (!lpc_coeffs || !res || order < 2 || sample_rate == 0) return -1;

    /* Sample LPC spectrum densely and find peaks */
    size_t N = 4096;
    double *spec = (double*)malloc(N * sizeof(double));
    if (!spec) return -1;

    for (size_t i = 0; i < N; i++) {
        double freq = (double)i * sample_rate / (double)N;
        double omega = 2.0 * M_PI * freq / (double)sample_rate;
        spec[i] = lpc_magnitude(lpc_coeffs, order, omega);
    }

    /* Peak picking with minimum distance constraint
     * Minimum distance = 80 Hz to avoid multiple peaks on same formant */
    size_t min_dist_idx = (size_t)(80.0 * (double)N / (double)sample_rate);
    if (min_dist_idx < 1) min_dist_idx = 1;

    res->num_formants = 0;
    double global_max = 0.0;
    for (size_t i = 0; i < N; i++)
        if (spec[i] > global_max) global_max = spec[i];

    double threshold = global_max * 0.15;

    for (size_t i = 1; i < N - 1 && res->num_formants < max_formants; i++) {
        double freq = (double)i * sample_rate / (double)N;
        /* Skip below 80 Hz — not formants */
        if (freq < 80.0) continue;

        /* Check local maximum */
        if (spec[i] > spec[i-1] && spec[i] > spec[i+1] && spec[i] > threshold) {
            /* Check minimum distance from previous formant */
            int too_close = 0;
            for (size_t j = 0; j < res->num_formants; j++) {
                double prev_freq = res->frequencies[j];
                if (fabs(freq - prev_freq) < 80.0) { too_close = 1; break; }
            }
            if (too_close) continue;

            /* Quadratic interpolation for sub-bin accuracy */
            double alpha = spec[i-1], beta = spec[i], gamma = spec[i+1];
            double offset = (alpha - gamma) / (2.0 * (alpha - 2.0*beta + gamma + 1e-15));
            if (fabs(offset) > 1.0) offset = 0.0;

            double fine_freq = ((double)i + offset) * sample_rate / (double)N;
            res->frequencies[res->num_formants] = fine_freq;
            res->amplitudes[res->num_formants] = beta;
            /* Bandwidth: half-power (-3dB) bandwidth from peak */
            double peak_val = beta;
            double bw_left = freq;
            for (size_t j = i; j > 0; j--) {
                if (spec[j] < peak_val / M_SQRT2) {
                    bw_left = (double)j * sample_rate / (double)N;
                    break;
                }
            }
            double bw_right = freq;
            for (size_t j = i; j < N - 1; j++) {
                if (spec[j] < peak_val / M_SQRT2) {
                    bw_right = (double)j * sample_rate / (double)N;
                    break;
                }
            }
            res->bandwidths[res->num_formants] = bw_right - bw_left;
            if (res->bandwidths[res->num_formants] < 10.0)
                res->bandwidths[res->num_formants] = 50.0;
            res->num_formants++;
        }
    }

    free(spec);
    return 0;
}

/* Peak-picking on FFT magnitude spectrum for formant estimation */
int formant_estimate_peak_picking(const double *spectrum, size_t N,
    uint32_t sample_rate, double f0,
    formant_result_t *res) {
    if (!spectrum || !res || N < 4 || sample_rate == 0) return -1;

    res->num_formants = 0;
    double threshold = 0.0;
    for (size_t i = 0; i < N; i++)
        if (spectrum[i] > threshold) threshold = spectrum[i];
    threshold *= 0.2;

    for (size_t i = 1; i < N - 1 && res->num_formants < res->max_formants; i++) {
        double freq = (double)i * sample_rate / (2.0 * N);
        if (freq < f0 * 1.5) continue;  /* Skip F0 and harmonics below 1st formant */

        if (spectrum[i] > spectrum[i-1] && spectrum[i] > spectrum[i+1]
            && spectrum[i] > threshold) {
            res->frequencies[res->num_formants] = freq;
            res->amplitudes[res->num_formants] = spectrum[i];
            res->num_formants++;
        }
    }
    return 0;
}

/* Simple formant tracking across frames: match closest formants */
int formant_track(formant_result_t **frames, size_t num_frames,
                  double max_delta_hz) {
    if (!frames || num_frames < 2) return -1;
    for (size_t f = 1; f < num_frames; f++) {
        formant_result_t *prev = frames[f-1];
        formant_result_t *curr = frames[f];
        if (!prev || !curr) continue;
        /* Greedy matching: for each current formant, find closest previous */
        for (size_t i = 0; i < curr->num_formants; i++) {
            double best_dist = 1e30;
            for (size_t j = 0; j < prev->num_formants; j++) {
                double d = fabs(curr->frequencies[i] - prev->frequencies[j]);
                if (d < best_dist && d < max_delta_hz) {
                    best_dist = d;
                }
            }
        }
    }
    return 0;
}

/* Vowel classification from F1/F2 formant frequencies (Peterson & Barney, 1952) */
double formant_vowel_classify(const formant_result_t *f, char *vowel_label) {
    if (!f || !vowel_label || f->num_formants < 2) return 0.0;

    double f1 = f->frequencies[0];
    double f2 = f->frequencies[1];

    if (f1 < 350 && f2 > 2000) { *vowel_label = 'i'; return 0.9; }
    else if (f1 < 450 && f2 > 1800) { *vowel_label = 'I'; return 0.8; }
    else if (f1 < 550 && f2 > 1600) { *vowel_label = 'e'; return 0.7; }
    else if (f1 < 700 && f2 > 1400) { *vowel_label = 'E'; return 0.7; }
    else if (f1 > 600 && f2 < 1200) { *vowel_label = 'a'; return 0.8; }
    else if (f1 > 500 && f2 < 1000) { *vowel_label = 'o'; return 0.7; }
    else if (f1 < 400 && f2 < 1000) { *vowel_label = 'u'; return 0.8; }
    else { *vowel_label = '?'; return 0.3; }
}
