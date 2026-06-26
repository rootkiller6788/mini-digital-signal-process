/**
 * @file audio_stft.h
 * @brief Short-Time Fourier Transform for audio.
 * Reference: Allen & Rabiner (1977), Griffin & Lim (1984).
 * Knowledge: L2 (STFT, time-frequency resolution), L3 (Fourier in windows),
 *            L5 (overlap-add, Griffin-Lim phase reconstruction)
 */
#ifndef AUDIO_STFT_H
#define AUDIO_STFT_H
#include <stddef.h>
#include <stdint.h>
#include "audio_dsp.h"
#include "audio_window.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    size_t frame_size, fft_size, hop_size;
    window_type_t window_type;
    double *window;
} stft_config_t;

typedef struct {
    double *magnitude, *phase;
    size_t num_frames, num_bins, fft_size, hop_size;
    uint32_t sample_rate;
} stft_spectrogram_t;

stft_config_t stft_config_init(size_t frame_size, size_t hop_size, window_type_t win_type);
void stft_config_free(stft_config_t *cfg);
size_t stft_num_frames(size_t signal_length, size_t frame_size, size_t hop_size);
int stft_analyze(const double *signal, size_t signal_len, const stft_config_t *cfg, stft_spectrogram_t *spec);
stft_spectrogram_t* stft_spectrogram_alloc(size_t num_frames, size_t num_bins, size_t fft_size, size_t hop_size, uint32_t sample_rate);
void stft_spectrogram_free(stft_spectrogram_t *spec);
int stft_synthesize(const stft_spectrogram_t *spec, const stft_config_t *cfg, double *signal, size_t *signal_len);
int stft_griffin_lim(stft_spectrogram_t *magnitude, const stft_config_t *cfg, int num_iterations);

#ifdef __cplusplus
}
#endif
#endif
