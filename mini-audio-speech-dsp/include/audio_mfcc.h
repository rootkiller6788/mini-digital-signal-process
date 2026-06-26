/**
 * @file audio_mfcc.h
 * @brief Mel-Frequency Cepstral Coefficients extraction.
 * Reference: Davis & Mermelstein, IEEE ASSP-28(4), 1980.
 * Knowledge: L3 (cepstrum, DCT), L5 (MFCC pipeline, mel filterbank)
 */
#ifndef AUDIO_MFCC_H
#define AUDIO_MFCC_H
#include <stddef.h>
#include "audio_stft.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    size_t num_ceps;
    size_t num_mel_filters;
    double mel_fmin, mel_fmax;
    double *mel_weights;
    size_t *mel_bins_start;
    size_t *mel_bins_end;
    int use_energy;
    int use_deltas;
    int use_delta_deltas;
} mfcc_config_t;

typedef struct {
    double *coeffs;
    size_t num_frames;
    size_t num_coeffs;
} mfcc_features_t;

double audio_hz_to_mel(double hz);
double audio_mel_to_hz(double mel);
mfcc_config_t mfcc_config_create(size_t num_ceps, size_t num_mel_filters, double fmin, double fmax, uint32_t sample_rate, size_t fft_size);
void mfcc_config_free(mfcc_config_t *cfg);
mfcc_features_t* mfcc_features_alloc(size_t num_frames, size_t num_coeffs);
void mfcc_features_free(mfcc_features_t *feat);
int mfcc_extract(const double *signal, size_t signal_len, uint32_t sample_rate, const mfcc_config_t *cfg, mfcc_features_t *feat);
int mfcc_extract_delta(mfcc_features_t *feat, int delta_order);

#ifdef __cplusplus
}
#endif
#endif
