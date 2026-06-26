#ifndef AUDIO_RESAMPLE_H
#define AUDIO_RESAMPLE_H
#include <stddef.h>
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif
/** Sample rate conversion. Knowledge: L2 (decimation/interpolation), L5 (polyphase resampling) */
typedef enum { RESAMPLE_SINC_FAST=0, RESAMPLE_SINC_MEDIUM, RESAMPLE_SINC_BEST, RESAMPLE_LINEAR, RESAMPLE_ZERO_ORDER_HOLD } resample_quality_t;
typedef struct { resample_quality_t quality; double ratio; size_t filter_half_len; double *filter; size_t in_rate, out_rate; } resample_config_t;
resample_config_t resample_config_create(uint32_t in_rate, uint32_t out_rate, resample_quality_t quality);
void resample_config_free(resample_config_t *cfg);
size_t resample_output_length(size_t input_len, double ratio);
int resample_process(const resample_config_t *cfg, const double *input, size_t input_len, double *output, size_t *output_len);
int resample_rational(const double *input, size_t input_len, size_t up, size_t down, double *output, size_t *output_len);
#ifdef __cplusplus
}
#endif
#endif
