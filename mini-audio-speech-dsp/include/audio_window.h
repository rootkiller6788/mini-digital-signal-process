/**
 * @file audio_window.h
 * @brief Window functions for short-time audio analysis.
 * Reference: Harris, "On the Use of Windows for Harmonic Analysis" (1978)
 * Knowledge: L2 (windowing), L5 (window parameter trade-offs)
 */
#ifndef AUDIO_WINDOW_H
#define AUDIO_WINDOW_H
#include <stddef.h>
#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    WINDOW_RECTANGULAR = 0,
    WINDOW_HANN = 1, WINDOW_HAMMING = 2, WINDOW_BLACKMAN = 3,
    WINDOW_BLACKMAN_HARRIS = 4, WINDOW_KAISER = 5,
    WINDOW_TRIANGULAR = 6, WINDOW_NUTTALL = 7, WINDOW_FLATTOP = 8
} window_type_t;

typedef struct { window_type_t type; double beta; double sidelobe_db; } window_params_t;

void audio_window_generate(window_type_t type, size_t N, double *w, const window_params_t *params);
double audio_window_coherent_gain(const double *w, size_t N);
double audio_window_enbw(const double *w, size_t N);
void audio_window_apply(const double *w, double *x, size_t N);
void audio_window_synthesis_ola(const double *analysis_win, size_t N, size_t hop_size, double *synthesis_win);
double audio_window_kaiser_beta(double sidelobe_attenuation_db);

#ifdef __cplusplus
}
#endif
#endif
