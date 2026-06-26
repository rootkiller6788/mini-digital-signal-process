/**
 * @file audio_enhance.h
 * @brief Audio enhancement: spectral subtraction, Wiener filter.
 * Reference: Boll (1979), Ephraim & Malah (1984).
 * Knowledge: L5 (spectral subtraction), L6 (noise reduction), L8 (Wiener filter)
 */
#ifndef AUDIO_ENHANCE_H
#define AUDIO_ENHANCE_H
#include <stddef.h>
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif
typedef enum { ENHANCE_SPECTRAL_SUB = 0, ENHANCE_WIENER, ENHANCE_MMSE_LOG } enhance_method_t;
typedef struct {
    enhance_method_t method;
    double over_subtraction_factor, spectral_floor, smoothing_alpha;
    size_t fft_size, hop_size;
    uint32_t sample_rate;
    double *noise_estimate;
    int noise_estimated;
} enhance_config_t;
enhance_config_t enhance_config_create(enhance_method_t method, size_t fft_size, uint32_t sample_rate);
void enhance_config_free(enhance_config_t *cfg);
int enhance_estimate_noise(const double *signal, size_t N, enhance_config_t *cfg, size_t noise_frames);
int enhance_process(const double *input, size_t N, enhance_config_t *cfg, double *output);
int enhance_spectral_subtraction(const double *mag, size_t N, const double *noise_mag, double *clean_mag, double oversub, double floor_db);
int enhance_wiener_filter(const double *mag, size_t N, const double *noise_power, double *clean_mag, double snr_apriori);
double enhance_snr_estimate(const double *signal_mag, const double *noise_mag, size_t N);
#ifdef __cplusplus
}
#endif
#endif
