/**
 * @file audio_vad.c
 * @brief Voice Activity Detection — energy, ZCR, spectral entropy methods.
 * Reference: Rabiner & Sambur (1975), Sohn et al. (1999)
 * Knowledge: L5 (VAD algorithms), L6 (speech/non-speech discrimination)
 */
#include "audio_vad.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

vad_config_t vad_config_default(uint32_t sample_rate, size_t frame_size) {
    vad_config_t cfg;
    memset(&cfg, 0, sizeof(cfg));
    cfg.frame_size = frame_size;
    cfg.sample_rate = sample_rate;
    cfg.energy_threshold = 0.01;
    cfg.zcr_threshold = 0.4;
    cfg.spectral_entropy_threshold = 0.5;
    cfg.hangover_frames = 8;
    cfg.min_voice_frames = 4;
    cfg.energy_smoothing = 0.9;
    return cfg;
}

double vad_frame_energy(const double *frame, size_t N) {
    if (!frame || N == 0) return 0.0;
    double e = 0.0;
    for (size_t i = 0; i < N; i++) e += frame[i] * frame[i];
    return e / (double)N;
}

size_t vad_zero_crossing_rate(const double *frame, size_t N) {
    if (!frame || N < 2) return 0;
    size_t zcr = 0;
    for (size_t i = 1; i < N; i++) {
        if ((frame[i] >= 0.0 && frame[i-1] < 0.0) ||
            (frame[i] < 0.0 && frame[i-1] >= 0.0))
            zcr++;
    }
    return zcr;
}

/* Energy-based VAD: compare frame energy against adaptive threshold.
 * Initially estimates noise floor from early frames. */
int vad_energy_detect(const double *frame, size_t N,
                      const vad_config_t *cfg, vad_state_t *state) {
    if (!frame || !cfg || !state) return -1;
    double energy = vad_frame_energy(frame, N);
    double energy_db = 10.0 * log10(energy + 1e-10);

    static double noise_floor_db = -100.0;
    static double smoothed_energy_db = -100.0;

    /* Smooth energy */
    smoothed_energy_db = cfg->energy_smoothing * smoothed_energy_db
                       + (1.0 - cfg->energy_smoothing) * energy_db;

    /* Adaptive noise floor tracking */
    if (energy_db < noise_floor_db + 3.0)
        noise_floor_db = 0.95 * noise_floor_db + 0.05 * energy_db;

    double snr_db = smoothed_energy_db - noise_floor_db;
    double threshold_db = 10.0 * log10(cfg->energy_threshold + 1e-10) + 3.0;

    if (snr_db > threshold_db)
        *state = VAD_VOICE;
    else if (snr_db > threshold_db - 6.0)
        *state = VAD_UNSURE;
    else
        *state = VAD_SILENCE;

    return 0;
}

/* ZCR-based VAD: voiced speech has low ZCR, unvoiced/silence has high ZCR.
 * Typical thresholds: 30-50 crossings per 10ms for unvoiced. */
int vad_zcr_detect(const double *frame, size_t N,
                   const vad_config_t *cfg, vad_state_t *state) {
    if (!frame || !cfg || !state) return -1;
    size_t zcr = vad_zero_crossing_rate(frame, N);
    double zcr_norm = (double)zcr / (double)N;

    if (zcr_norm < cfg->zcr_threshold * 0.7)
        *state = VAD_VOICE;
    else if (zcr_norm < cfg->zcr_threshold)
        *state = VAD_UNSURE;
    else
        *state = VAD_SILENCE;

    return 0;
}

/* Combined VAD: uses both energy and ZCR.
 * Energy dominates decision; ZCR confirms voiced/unvoiced. */
int vad_combined_detect(const double *frame, size_t N,
                        const vad_config_t *cfg, vad_state_t *state) {
    if (!frame || !cfg || !state) return -1;

    /* Check ZCR first: extremely high ZCR = fricative/silence */
    size_t zcr = vad_zero_crossing_rate(frame, N);
    double energy = vad_frame_energy(frame, N);

    /* High energy + low ZCR = voiced speech */
    if (energy > cfg->energy_threshold * 2.0 && zcr < N / 3)
        *state = VAD_VOICE;
    /* High energy + high ZCR = unvoiced speech */
    else if (energy > cfg->energy_threshold && zcr >= N / 3)
        *state = VAD_VOICE;
    /* Low energy = silence */
    else if (energy < cfg->energy_threshold * 0.3)
        *state = VAD_SILENCE;
    else
        *state = VAD_UNSURE;

    return 0;
}

double vad_spectral_entropy(const double *magnitude, size_t num_bins) {
    if (!magnitude || num_bins == 0) return 0.0;
    double total = 0.0;
    for (size_t i = 0; i < num_bins; i++)
        total += magnitude[i] * magnitude[i];
    if (total < 1e-15) return 0.0;

    double entropy = 0.0;
    for (size_t i = 0; i < num_bins; i++) {
        double p = magnitude[i] * magnitude[i] / total;
        if (p > 1e-15) entropy -= p * log(p);
    }
    return entropy;
}
