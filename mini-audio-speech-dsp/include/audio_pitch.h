/**
 * @file audio_pitch.h
 * @brief Pitch (F0) detection algorithms.
 * Reference: Rabiner & Schafer (2011), De Cheveigne & Kawahara (YIN, 2002).
 * Knowledge: L5 (autocorrelation method, YIN algorithm, cepstral pitch)
 */
#ifndef AUDIO_PITCH_H
#define AUDIO_PITCH_H
#include <stddef.h>
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    PITCH_METHOD_AUTOCORR = 0, PITCH_METHOD_YIN, PITCH_METHOD_CEPSTRAL, PITCH_METHOD_AMDF
} pitch_method_t;

typedef struct {
    double f0_hz;
    double confidence;
    int is_voiced;
} pitch_result_t;

typedef struct {
    pitch_method_t method;
    double f0_min, f0_max;
    uint32_t sample_rate;
    double voicing_threshold;
    double yin_threshold;
    size_t frame_size;
} pitch_config_t;

pitch_config_t pitch_config_default(pitch_method_t method, uint32_t sample_rate, size_t frame_size);
int pitch_detect(const double *frame, size_t N, const pitch_config_t *cfg, pitch_result_t *result);
int pitch_autocorrelation(const double *frame, size_t N, uint32_t sample_rate, double f0_min, double f0_max, pitch_result_t *result);
int pitch_yin(const double *frame, size_t N, uint32_t sample_rate, double f0_min, double f0_max, double threshold, pitch_result_t *result);
int pitch_amdf(const double *frame, size_t N, uint32_t sample_rate, double f0_min, double f0_max, pitch_result_t *result);
int pitch_cepstral(const double *frame, size_t N, uint32_t sample_rate, double f0_min, double f0_max, pitch_result_t *result);
double pitch_snr_estimation(const double *acf, size_t N, size_t lag);

#ifdef __cplusplus
}
#endif
#endif
