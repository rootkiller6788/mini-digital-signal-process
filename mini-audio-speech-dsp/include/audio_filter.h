/**
 * @file audio_filter.h
 * @brief FIR/IIR digital filter design and application for audio.
 * Reference: Oppenheim & Schafer (2010), Ch. 6-7.
 * Knowledge: L2 (filter types, frequency response), L3 (Z-transform, transfer function),
 *            L5 (window design, bilinear transform, biquad cascades)
 */
#ifndef AUDIO_FILTER_H
#define AUDIO_FILTER_H
#include <stddef.h>
#include <stdint.h>
#include "audio_window.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    FILTER_LOWPASS = 0, FILTER_HIGHPASS, FILTER_BANDPASS, FILTER_BANDSTOP,
    FILTER_PEAKING, FILTER_LOWSHELF, FILTER_HIGHSHELF, FILTER_ALLPASS
} filter_type_t;

typedef enum {
    FILTER_DESIGN_WINDOW = 0, FILTER_DESIGN_REMEZ, FILTER_DESIGN_BILINEAR
} filter_design_method_t;

typedef struct {
    double *b, *a;
    size_t num_b, num_a;
} filter_coeffs_t;

typedef struct {
    filter_type_t type;
    double fc, bw, Q, gain_db;
    uint32_t sample_rate;
} filter_spec_t;

typedef struct {
    double b0, b1, b2, a1, a2;
    double x1, x2, y1, y2;
} biquad_t;

filter_coeffs_t* filter_coeffs_alloc(size_t num_b, size_t num_a);
void filter_coeffs_free(filter_coeffs_t *coeffs);
int filter_design_fir_window(filter_type_t type, const filter_spec_t *spec, size_t num_taps, double *taps, window_type_t win);
int filter_design_biquad(const filter_spec_t *spec, biquad_t *bq);
void biquad_init(biquad_t *bq);
double biquad_process(biquad_t *bq, double x);
void biquad_process_block(biquad_t *bq, const double *x, double *y, size_t N);
int filter_apply_fir(const double *taps, size_t num_taps, const double *x, double *y, size_t N);
int filter_apply_iir(const filter_coeffs_t *coeffs, const double *x, double *y, size_t N);
void filter_freqz(const double *b, size_t nb, const double *a, size_t na, double *mag, double *phase, size_t N, uint32_t sample_rate);
double filter_group_delay(const double *b, size_t nb, const double *a, size_t na, double freq_hz, uint32_t sample_rate);

#ifdef __cplusplus
}
#endif
#endif
