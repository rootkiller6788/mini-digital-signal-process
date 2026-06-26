/**
 * @file audio_vad.h
 * @brief Voice Activity Detection for speech/non-speech discrimination.
 * Knowledge: L5 (energy threshold, ZCR, spectral entropy VAD)
 */
#ifndef AUDIO_VAD_H
#define AUDIO_VAD_H
#include <stddef.h>
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif

typedef enum { VAD_SILENCE = 0, VAD_VOICE = 1, VAD_UNSURE = 2 } vad_state_t;

typedef struct {
    double energy_threshold;
    double zcr_threshold;
    double spectral_entropy_threshold;
    size_t hangover_frames;
    size_t min_voice_frames;
    double energy_smoothing;
    size_t frame_size;
    uint32_t sample_rate;
} vad_config_t;

vad_config_t vad_config_default(uint32_t sample_rate, size_t frame_size);
int vad_energy_detect(const double *frame, size_t N, const vad_config_t *cfg, vad_state_t *state);
int vad_zcr_detect(const double *frame, size_t N, const vad_config_t *cfg, vad_state_t *state);
int vad_combined_detect(const double *frame, size_t N, const vad_config_t *cfg, vad_state_t *state);
double vad_frame_energy(const double *frame, size_t N);
size_t vad_zero_crossing_rate(const double *frame, size_t N);
double vad_spectral_entropy(const double *magnitude, size_t num_bins);

#ifdef __cplusplus
}
#endif
#endif
