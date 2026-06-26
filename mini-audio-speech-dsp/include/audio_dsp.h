/**
 * @file audio_dsp.h
 * @brief Core Audio/Speech DSP types, constants, and WAV file handling.
 * Reference: Oppenheim & Schafer (2010), ITU-T G.711.
 * Knowledge: L1 (sampling, PCM), L2 (quantization, dithering), L4 (Nyquist)
 */
#ifndef AUDIO_DSP_H
#define AUDIO_DSP_H
#include <stdint.h>
#include <stddef.h>
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#ifndef M_SQRT2
#define M_SQRT2 1.41421356237309504880
#endif

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    AUDIO_SR_8000=8000, AUDIO_SR_11025=11025, AUDIO_SR_16000=16000,
    AUDIO_SR_22050=22050, AUDIO_SR_32000=32000, AUDIO_SR_44100=44100,
    AUDIO_SR_48000=48000, AUDIO_SR_96000=96000, AUDIO_SR_192000=192000
} audio_sample_rate_t;

typedef enum { AUDIO_BITS_8=8, AUDIO_BITS_16=16, AUDIO_BITS_24=24, AUDIO_BITS_32=32 } audio_bit_depth_t;
typedef enum { AUDIO_MONO=1, AUDIO_STEREO=2 } audio_channels_t;
typedef enum { WAV_FORMAT_PCM=0x0001, WAV_FORMAT_IEEE_FLOAT=0x0003, WAV_FORMAT_ALAW=0x0006, WAV_FORMAT_MULAW=0x0007 } wav_format_tag_t;

typedef struct {
    double *data; size_t num_samples, num_channels;
    uint32_t sample_rate; uint16_t bit_depth;
} audio_buffer_t;

#pragma pack(push, 1)
typedef struct {
    char riff_id[4]; uint32_t riff_size; char wave_id[4];
    char fmt_id[4]; uint32_t fmt_size; uint16_t audio_format, num_channels;
    uint32_t sample_rate, byte_rate; uint16_t block_align, bits_per_sample;
    char data_id[4]; uint32_t data_size;
} wav_header_t;
#pragma pack(pop)

typedef struct { uint16_t bits; int is_signed; double full_scale, quant_step; } pcm_format_t;
typedef enum { DITHER_NONE=0, DITHER_RECTANGULAR=1, DITHER_TRIANGULAR=2, DITHER_SHAPED=3 } dither_type_t;
typedef struct { dither_type_t type; uint32_t seed; double prev_error, prev_prev_error; } dither_state_t;

audio_buffer_t* audio_buffer_alloc(size_t num_samples, size_t num_channels);
void audio_buffer_free(audio_buffer_t *buf);
void audio_buffer_zero(audio_buffer_t *buf);
pcm_format_t pcm_format_create(uint16_t bits);
void audio_float_to_pcm(const double *src, uint8_t *dst, size_t num_samples, const pcm_format_t *fmt, dither_state_t *dither);
void audio_pcm_to_float(const uint8_t *src, double *dst, size_t num_samples, const pcm_format_t *fmt);
audio_buffer_t* audio_wav_read(const char *filename);
int audio_wav_write(const char *filename, const audio_buffer_t *buf);
int audio_wav_write_ex(const char *filename, const audio_buffer_t *buf, uint16_t bit_depth);
int audio_design_antialias_filter(double cutoff_hz, double sample_rate, size_t num_taps, double *taps);
double audio_rms(const double *samples, size_t n);
double audio_peak(const double *samples, size_t n);
double audio_crest_factor(const double *samples, size_t n);
double audio_linear_to_db(double linear);
double audio_db_to_linear(double db);
double audio_power_to_db(double power_ratio);

#ifdef __cplusplus
}
#endif
#endif
