/**
 * @file audio_codec.c
 * @brief G.711 mu-law/A-law companding and ADPCM codec.
 * Reference: ITU-T G.711 (1988), ITU-T G.726 (1990)
 * Knowledge: L2 (logarithmic quantization/companding), L5 (ADPCM)
 */
#include "audio_codec.h"
#include <string.h>
#include <math.h>

/* =========================================================================
 * G.711 mu-law (North America/Japan)
 *
 * Encodes 14-bit linear PCM to 8-bit log PCM.
 * F(x) = sgn(x) * ln(1 + mu*|x|) / ln(1 + mu)  with mu = 255
 *
 * The ITU-T standard uses a piecewise-linear approximation:
 *   abs_value = |sample|
 *   if abs_value < 32: segment = 0, step = 2
 *   else: segment = floor(log2(abs_value)) - 4
 *   quantized = (abs_value >> (segment+3)) & 0xF
 *   code = (segment << 4) | (0xF - quantized)  (inverted for transmission)
 *
 * Decoding reverses the process.
 * ========================================================================= */

static const int16_t mulaw_decode_table[256] = {
    -32124,-31100,-30076,-29052,-28028,-27004,-25980,-24956,
    -23932,-22908,-21884,-20860,-19836,-18812,-17788,-16764,
    -15996,-15484,-14972,-14460,-13948,-13436,-12924,-12412,
    -11900,-11388,-10876,-10364, -9852, -9340, -8828, -8316,
     -7932, -7676, -7420, -7164, -6908, -6652, -6396, -6140,
     -5884, -5628, -5372, -5116, -4860, -4604, -4348, -4092,
     -3900, -3772, -3644, -3516, -3388, -3260, -3132, -3004,
     -2876, -2748, -2620, -2492, -2364, -2236, -2108, -1980,
     -1884, -1820, -1756, -1692, -1628, -1564, -1500, -1436,
     -1372, -1308, -1244, -1180, -1116, -1052,  -988,  -924,
      -876,  -844,  -812,  -780,  -748,  -716,  -684,  -652,
      -620,  -588,  -556,  -524,  -492,  -460,  -428,  -396,
      -372,  -356,  -340,  -324,  -308,  -292,  -276,  -260,
      -244,  -228,  -212,  -196,  -180,  -164,  -148,  -132,
      -120,  -112,  -104,   -96,   -88,   -80,   -72,   -64,
       -56,   -48,   -40,   -32,   -24,   -16,    -8,    -1,
     32124, 31100, 30076, 29052, 28028, 27004, 25980, 24956,
     23932, 22908, 21884, 20860, 19836, 18812, 17788, 16764,
     15996, 15484, 14972, 14460, 13948, 13436, 12924, 12412,
     11900, 11388, 10876, 10364,  9852,  9340,  8828,  8316,
      7932,  7676,  7420,  7164,  6908,  6652,  6396,  6140,
      5884,  5628,  5372,  5116,  4860,  4604,  4348,  4092,
      3900,  3772,  3644,  3516,  3388,  3260,  3132,  3004,
      2876,  2748,  2620,  2492,  2364,  2236,  2108,  1980,
      1884,  1820,  1756,  1692,  1628,  1564,  1500,  1436,
      1372,  1308,  1244,  1180,  1116,  1052,   988,   924,
       876,   844,   812,   780,   748,   716,   684,   652,
       620,   588,   556,   524,   492,   460,   428,   396,
       372,   356,   340,   324,   308,   292,   276,   260,
       244,   228,   212,   196,   180,   164,   148,   132,
       120,   112,   104,    96,    88,    80,    72,    64,
        56,    48,    40,    32,    24,    16,     8,     0
};

uint8_t mulaw_encode(int16_t sample) {
    uint16_t sign = (sample < 0) ? 0x80 : 0x00;
    int16_t abs_val = (sample < 0) ? -sample : sample;
    /* Clamp to 13-bit (8158) for mu-law */
    if (abs_val > 8158) abs_val = 8158;

    /* Add bias (mu-law midpoint correction) */
    abs_val += 132;  /* 33 << 2 */

    /* Determine segment */
    int segment = 7;
    int16_t seg_thresh = 256;
    for (int s = 0; s < 8; s++) {
        if (abs_val < seg_thresh) { segment = s; break; }
        seg_thresh <<= 1;
    }

    if (segment >= 8) segment = 7;

    /* Quantize within segment */
    int quant;
    if (segment == 0) {
        quant = (abs_val >> 1) & 0xF;
    } else {
        quant = (abs_val >> (segment)) & 0xF;
    }

    /* Mu-law code: inverted (sgn + segment + complement of quant) */
    return (uint8_t)(sign | ((7 - segment) << 4) | (0xF - quant));
}

int16_t mulaw_decode(uint8_t code) {
    return mulaw_decode_table[code];
}

void mulaw_encode_block(const int16_t *src, uint8_t *dst, size_t N) {
    if (!src || !dst) return;
    for (size_t i = 0; i < N; i++) dst[i] = mulaw_encode(src[i]);
}

void mulaw_decode_block(const uint8_t *src, int16_t *dst, size_t N) {
    if (!src || !dst) return;
    for (size_t i = 0; i < N; i++) dst[i] = mulaw_decode(src[i]);
}

/* =========================================================================
 * G.711 A-law (Europe)
 *
 * Similar to mu-law but uses different segment thresholds optimized
 * for European telephone networks (A = 87.6).
 * F(x) = sgn(x) * A*|x|/(1+ln(A)) for |x| < 1/A
 *      = sgn(x) * (1+ln(A*|x|))/(1+ln(A)) for 1/A <= |x| <= 1
 * ========================================================================= */

uint8_t alaw_encode(int16_t sample) {
    uint16_t sign = (sample < 0) ? 0x80 : 0x00;
    int16_t abs_val = (sample < 0) ? -sample : sample;
    if (abs_val > 4095) abs_val = 4095;

    int segment;
    int16_t quant;

    if (abs_val < 256) {
        /* Input range 0–255 */
        segment = 0;
        quant = (abs_val + 8) >> 4;
    } else {
        /* Input range 256–4095: find segment */
        segment = 1;
        int16_t seg_start = 256;
        for (int s = 1; s < 8; s++) {
            if (abs_val < seg_start * 2) { segment = s; break; }
            seg_start <<= 1;
        }
        if (segment > 7) segment = 7;
        /* Recalculate seg_start */
        seg_start = (segment == 1) ? 256 : (256 << (segment-1));
        quant = (abs_val - seg_start) >> (segment + 3);
    }

    return (uint8_t)(sign | (segment << 4) | quant);
}

int16_t alaw_decode(uint8_t code) {
    uint8_t sign = code & 0x80;
    uint8_t segment = (code >> 4) & 0x07;
    uint8_t quant = code & 0x0F;
    int16_t abs_val;

    if (segment == 0) {
        abs_val = ((int16_t)quant << 4) + 8;
    } else {
        abs_val = (1 << (segment + 3)) + ((int16_t)quant << (segment + 3));
    }

    return (sign) ? -abs_val : abs_val;
}

void alaw_encode_block(const int16_t *src, uint8_t *dst, size_t N) {
    if (!src || !dst) return;
    for (size_t i = 0; i < N; i++) dst[i] = alaw_encode(src[i]);
}

void alaw_decode_block(const uint8_t *src, int16_t *dst, size_t N) {
    if (!src || !dst) return;
    for (size_t i = 0; i < N; i++) dst[i] = alaw_decode(src[i]);
}

/* =========================================================================
 * ADPCM Encoder (G.726-like, 4-bit adaptive differential)
 *
 * Predicts next sample, encodes difference as 4-bit value.
 * Step size adapts based on magnitude of encoded difference.
 *
 * Step size table (ITU-T G.726 standard):
 * ========================================================================= */

static const int step_size_table[89] = {
    7, 8, 9, 10, 11, 12, 13, 14, 16, 17,
    19, 21, 23, 25, 28, 31, 34, 37, 41, 45,
    50, 55, 60, 66, 73, 80, 88, 97, 107, 118,
    130, 143, 157, 173, 190, 209, 230, 253, 279, 307,
    337, 371, 408, 449, 494, 544, 598, 658, 724, 796,
    876, 963, 1060, 1166, 1282, 1411, 1552, 1707, 1878, 2066,
    2272, 2499, 2749, 3024, 3327, 3660, 4026, 4428, 4871, 5358,
    5894, 6484, 7132, 7845, 8630, 9493, 10442, 11487, 12635, 13899,
    15289, 16818, 18500, 20350, 22385, 24623, 27086, 29794, 32767
};

static const int index_adjust[16] = {
    -1, -1, -1, -1, 2, 4, 6, 8,
    -1, -1, -1, -1, 2, 4, 6, 8
};

void adpcm_encoder_init(adpcm_encoder_t *enc) {
    if (enc) {
        enc->prev_sample = 0;
        enc->step_size = step_size_table[0];
        enc->step_index = 0;
    }
}

uint8_t adpcm_encode_sample(adpcm_encoder_t *enc, int16_t sample) {
    /* Predict: previous sample (simplest predictor) */
    int16_t predicted = enc->prev_sample;

    /* Difference */
    int32_t diff = (int32_t)sample - (int32_t)predicted;

    /* Determine sign and magnitude */
    uint8_t sign_bit = (diff < 0) ? 8 : 0;
    if (diff < 0) diff = -diff;

    /* Quantize difference to 4 bits */
    int32_t step = enc->step_size;
    int32_t threshold = step;
    uint8_t code = 0;

    for (int i = 0; i < 3; i++) {
        if (diff >= threshold) {
            code |= (1 << i);
            diff -= threshold;
        }
        threshold += step;
    }

    if (diff >= step) code |= 8;

    code |= sign_bit;

    /* Reconstruct quantized difference (for state update) */
    int32_t quant_diff = 0;
    threshold = step;
    for (int i = 0; i < 3; i++) {
        if (code & (1 << i)) quant_diff += threshold;
        threshold += step;
    }

    if (code & 8) quant_diff += step;
    if (sign_bit) quant_diff = -quant_diff;

    /* Update state */
    enc->prev_sample += (int16_t)quant_diff;

    /* Update step index */
    enc->step_index += index_adjust[code & 0x0F];
    if (enc->step_index < 0) enc->step_index = 0;
    if (enc->step_index > 88) enc->step_index = 88;
    enc->step_size = step_size_table[enc->step_index];

    return code & 0x0F;
}

void adpcm_decoder_init(adpcm_decoder_t *dec) {
    if (dec) {
        dec->prev_sample = 0;
        dec->step_size = step_size_table[0];
        dec->step_index = 0;
    }
}

int16_t adpcm_decode_sample(adpcm_decoder_t *dec, uint8_t code) {
    code &= 0x0F;

    /* Reconstruct difference */
    int32_t step = dec->step_size;
    int32_t diff = 0;
    int32_t threshold = step;

    for (int i = 0; i < 3; i++) {
        if (code & (1 << i)) diff += threshold;
        threshold += step;
    }

    if (code & 8) diff += step;

    /* For the sign encoding we used: bit 3 of the 4-bit code = sign */
    /* Reinterpret: bits 0-2 are magnitude, bit 3 is sign */
    int32_t mag = 0;
    threshold = step;
    for (int i = 0; i < 3; i++) {
        if (code & (1 << i)) mag += threshold;
        threshold += step;
    }
    int32_t output_diff = (code & 8) ? -mag : mag;

    /* Update state */
    int16_t output = dec->prev_sample + (int16_t)output_diff;
    dec->prev_sample = output;

    /* Update step index */
    dec->step_index += index_adjust[code];
    if (dec->step_index < 0) dec->step_index = 0;
    if (dec->step_index > 88) dec->step_index = 88;
    dec->step_size = step_size_table[dec->step_index];

    return output;
}

void adpcm_encode_block(adpcm_encoder_t *enc, const int16_t *src,
                        uint8_t *dst, size_t N) {
    if (!enc || !src || !dst) return;
    for (size_t i = 0; i < N; i++)
        dst[i] = adpcm_encode_sample(enc, src[i]);
}

void adpcm_decode_block(adpcm_decoder_t *dec, const uint8_t *src,
                        int16_t *dst, size_t N) {
    if (!dec || !src || !dst) return;
    for (size_t i = 0; i < N; i++)
        dst[i] = adpcm_decode_sample(dec, src[i]);
}
