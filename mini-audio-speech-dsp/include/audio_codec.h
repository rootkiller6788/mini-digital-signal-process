/**
 * @file audio_codec.h
 * @brief Audio codec: mu-law, A-law (G.711), ADPCM (G.726-like).
 * Knowledge: L2 (companding), L5 (ADPCM prediction)
 */
#ifndef AUDIO_CODEC_H
#define AUDIO_CODEC_H
#include <stdint.h>
#include <stddef.h>
#ifdef __cplusplus
extern "C" {
#endif

uint8_t mulaw_encode(int16_t sample);
int16_t mulaw_decode(uint8_t code);
uint8_t alaw_encode(int16_t sample);
int16_t alaw_decode(uint8_t code);
void mulaw_encode_block(const int16_t *src, uint8_t *dst, size_t N);
void alaw_encode_block(const int16_t *src, uint8_t *dst, size_t N);
void mulaw_decode_block(const uint8_t *src, int16_t *dst, size_t N);
void alaw_decode_block(const uint8_t *src, int16_t *dst, size_t N);

typedef struct { int16_t prev_sample, step_size; int step_index; } adpcm_encoder_t;
typedef struct { int16_t prev_sample, step_size; int step_index; } adpcm_decoder_t;

void adpcm_encoder_init(adpcm_encoder_t *enc);
uint8_t adpcm_encode_sample(adpcm_encoder_t *enc, int16_t sample);
void adpcm_decoder_init(adpcm_decoder_t *dec);
int16_t adpcm_decode_sample(adpcm_decoder_t *dec, uint8_t code);
void adpcm_encode_block(adpcm_encoder_t *enc, const int16_t *src, uint8_t *dst, size_t N);
void adpcm_decode_block(adpcm_decoder_t *dec, const uint8_t *src, int16_t *dst, size_t N);

#ifdef __cplusplus
}
#endif
#endif
