/**
 * @file audio_dsp.c
 * @brief Core audio DSP utilities: buffer management, PCM conversion,
 *        WAV I/O, anti-aliasing filter design, signal statistics.
 *
 * Implements:
 *   L1: WAV RIFF parsing (Microsoft/IBM, 1991), PCM format conversion
 *   L2: Dithering (TPDF, noise-shaped), anti-aliasing filter via Kaiser window
 *   L4: Nyquist-Shannon sampling theorem validation
 */

#include "audio_dsp.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <errno.h>

/* =========================================================================
 * PRNG for dither noise generation (xorshift32 by George Marsaglia, 2003)
 * ========================================================================= */

static uint32_t dsp_prng(uint32_t *state) {
    uint32_t x = *state;
    x ^= x << 13;
    x ^= x >> 17;
    x ^= x << 5;
    *state = x;
    return x;
}

/* Uniform random in [0, 1) from a uint32_t PRNG state */
static double dsp_rand_uniform(uint32_t *state) {
    return (double)(dsp_prng(state) & 0x7FFFFFFF) / 2147483648.0;
}

/* =========================================================================
 * Audio buffer lifecycle
 * ========================================================================= */

audio_buffer_t* audio_buffer_alloc(size_t num_samples, size_t num_channels) {
    if (num_samples == 0 || num_channels == 0 || num_channels > 16) {
        return NULL;
    }
    audio_buffer_t *buf = (audio_buffer_t*)calloc(1, sizeof(audio_buffer_t));
    if (!buf) return NULL;

    buf->data = (double*)calloc(num_samples, sizeof(double));
    if (!buf->data) {
        free(buf);
        return NULL;
    }
    buf->num_samples = num_samples;
    buf->num_channels = num_channels;
    buf->sample_rate = 0;
    buf->bit_depth = 0;
    return buf;
}

void audio_buffer_free(audio_buffer_t *buf) {
    if (buf) {
        free(buf->data);
        free(buf);
    }
}

void audio_buffer_zero(audio_buffer_t *buf) {
    if (buf && buf->data) {
        memset(buf->data, 0, buf->num_samples * sizeof(double));
    }
}

/* =========================================================================
 * PCM format — integer/float conversion
 * ========================================================================= */

pcm_format_t pcm_format_create(uint16_t bits) {
    pcm_format_t fmt;
    fmt.bits = bits;
    switch (bits) {
    case 8:
        fmt.is_signed = 0;
        fmt.full_scale = 255.0;
        break;
    case 16:
        fmt.is_signed = 1;
        fmt.full_scale = 32767.0;
        break;
    case 24:
        fmt.is_signed = 1;
        fmt.full_scale = 8388607.0;
        break;
    case 32:
        fmt.is_signed = 1;
        fmt.full_scale = 2147483647.0;
        break;
    default:
        fmt.is_signed = 1;
        fmt.full_scale = (double)((1ULL << (bits - 1)) - 1);
        break;
    }
    fmt.quant_step = 1.0 / fmt.full_scale;
    return fmt;
}

/* =========================================================================
 * Dither implementation
 *
 * TPDF (Triangular PDF) dither: adds noise from the difference of two
 * independent uniform random variables, giving triangular PDF over [-LSB, +LSB].
 * This decorrelates the quantization error from the signal, enabling
 * statistically unbiased quantization.  (Vanderkooy & Lipshitz, 1984)
 *
 * Noise-shaped dither: high-pass filters the error feedback to push
 * quantization noise above the audible range (Wannamaker, 1990).
 * ========================================================================= */

static double dither_generate_rpdf(uint32_t *state, double lsb) {
    /* Rectangular PDF: uniform over [-LSB/2, +LSB/2] */
    return (dsp_rand_uniform(state) - 0.5) * lsb;
}

static double dither_generate_tpdf(uint32_t *state, double lsb) {
    /* Triangular PDF: sum of two independent RPDFs gives range [-LSB, +LSB] */
    double r1 = dsp_rand_uniform(state);
    double r2 = dsp_rand_uniform(state);
    return (r1 + r2 - 1.0) * lsb;  /* center around 0, range [-LSB, +LSB] */
}

static double dither_generate_shaped(dither_state_t *ds, double lsb) {
    /* Simple first-order high-pass noise shaping via error feedback.
     * e[n] = quant_error[n] - quant_error[n-1]
     * This gives a +6dB/oct spectral shaping, pushing noise above 15 kHz. */
    double raw = dither_generate_tpdf(&ds->seed, lsb);
    double shaped = raw - ds->prev_error + 0.5 * ds->prev_prev_error;
    ds->prev_prev_error = ds->prev_error;
    ds->prev_error = raw;
    return shaped;
}

void audio_float_to_pcm(const double *src, uint8_t *dst, size_t num_samples,
                        const pcm_format_t *fmt, dither_state_t *dither) {
    if (!src || !dst || !fmt) return;

    uint32_t prng_state = dither ? dither->seed : 1;
    double lsb = fmt->quant_step;
    int bytes_per_sample = (fmt->bits + 7) / 8;
    double scale = fmt->full_scale;

    for (size_t i = 0; i < num_samples; i++) {
        double sample = src[i];

        /* Clamp to [-1.0, 1.0] */
        if (sample > 1.0) sample = 1.0;
        if (sample < -1.0) sample = -1.0;

        /* Apply dither if requested */
        double dither_val = 0.0;
        if (dither) {
            switch (dither->type) {
            case DITHER_RECTANGULAR:
                dither_val = dither_generate_rpdf(&prng_state, lsb);
                break;
            case DITHER_TRIANGULAR:
                dither_val = dither_generate_tpdf(&prng_state, lsb);
                break;
            case DITHER_SHAPED:
                dither_val = dither_generate_shaped(dither, lsb);
                break;
            default:
                break;
            }
        }

        /* Add dither before quantization (non-subtractive dither) */
        sample += dither_val;

        /* Map [-1.0, 1.0] to integer range */
        double quantized;
        if (fmt->is_signed) {
            quantized = sample * scale;
        } else {
            quantized = (sample + 1.0) * 0.5 * scale;
        }

        /* Round to nearest integer */
        int64_t int_sample = (int64_t)round(quantized);

        /* Clamp to valid range */
        if (fmt->is_signed) {
            int64_t max_val = (int64_t)fmt->full_scale;
            int64_t min_val = -(max_val + 1);
            if (int_sample > max_val) int_sample = max_val;
            if (int_sample < min_val) int_sample = min_val;
        } else {
            if (int_sample > (int64_t)fmt->full_scale) int_sample = (int64_t)fmt->full_scale;
            if (int_sample < 0) int_sample = 0;
        }

        /* Write bytes in little-endian order */
        uint8_t *out = dst + i * bytes_per_sample;
        for (int b = 0; b < bytes_per_sample; b++) {
            out[b] = (uint8_t)((int_sample >> (b * 8)) & 0xFF);
        }
    }

    if (dither) dither->seed = prng_state;
}

void audio_pcm_to_float(const uint8_t *src, double *dst, size_t num_samples,
                        const pcm_format_t *fmt) {
    if (!src || !dst || !fmt) return;

    int bytes_per_sample = (fmt->bits + 7) / 8;
    double scale = fmt->full_scale;

    for (size_t i = 0; i < num_samples; i++) {
        const uint8_t *in = src + i * bytes_per_sample;

        /* Read bytes in little-endian order */
        int64_t int_sample = 0;
        for (int b = 0; b < bytes_per_sample; b++) {
            int_sample |= ((int64_t)in[b]) << (b * 8);
        }

        /* Sign-extend if signed format */
        if (fmt->is_signed && (int_sample & (1ULL << (fmt->bits - 1)))) {
            int64_t sign_extend = ~((1ULL << fmt->bits) - 1);
            int_sample |= sign_extend;
        }

        /* Map to [-1.0, 1.0] */
        if (fmt->is_signed) {
            dst[i] = (double)int_sample / scale;
        } else {
            dst[i] = 2.0 * (double)int_sample / scale - 1.0;
        }
    }
}

/* =========================================================================
 * WAV file I/O
 *
 * RIFF WAVE format (Microsoft/IBM, 1991):
 *   RIFF header (12 bytes) + fmt chunk (24 bytes) + data chunk (8 + N bytes)
 * ========================================================================= */

/* Validate RIFF/WAVE identifiers */
static int wav_validate_header(const wav_header_t *hdr) {
    if (memcmp(hdr->riff_id, "RIFF", 4) != 0) return -1;
    if (memcmp(hdr->wave_id, "WAVE", 4) != 0) return -2;
    if (memcmp(hdr->fmt_id,  "fmt ", 4) != 0) return -3;
    return 0;
}

audio_buffer_t* audio_wav_read(const char *filename) {
    if (!filename) return NULL;

    FILE *fp = fopen(filename, "rb");
    if (!fp) return NULL;

    /* Read RIFF header */
    wav_header_t hdr;
    if (fread(&hdr, sizeof(wav_header_t), 1, fp) != 1) {
        fclose(fp);
        return NULL;
    }

    if (wav_validate_header(&hdr) != 0) {
        fclose(fp);
        return NULL;
    }

    /* Check for extensible format and skip extra fmt bytes */
    uint32_t fmt_size = hdr.fmt_size;
    if (fmt_size > 16) {
        /* Skip additional fmt bytes */
        uint32_t skip = fmt_size - 16;
        if (skip > 1024) { fclose(fp); return NULL; }
        fseek(fp, (long)skip, SEEK_CUR);
    }

    /* Find the data chunk (may be preceded by other chunks like 'fact') */
    char chunk_id[4];
    uint32_t chunk_size;
    int found_data = 0;

    while (!found_data && fread(chunk_id, 1, 4, fp) == 4) {
        if (fread(&chunk_size, 4, 1, fp) != 1) break;

        if (memcmp(chunk_id, "data", 4) == 0) {
            found_data = 1;
        } else {
            /* Skip non-data chunk */
            fseek(fp, (long)chunk_size, SEEK_CUR);
        }
    }

    if (!found_data) {
        fclose(fp);
        return NULL;
    }

    /* Allocate buffer */
    size_t bytes_per_sample = hdr.bits_per_sample / 8;
    size_t num_samples = chunk_size / bytes_per_sample;

    if (num_samples == 0) {
        fclose(fp);
        return NULL;
    }

    audio_buffer_t *buf = audio_buffer_alloc(num_samples, hdr.num_channels);
    if (!buf) {
        fclose(fp);
        return NULL;
    }

    buf->sample_rate = hdr.sample_rate;
    buf->bit_depth = hdr.bits_per_sample;

    /* Read raw PCM data */
    size_t raw_bytes = num_samples * bytes_per_sample;
    uint8_t *raw_data = (uint8_t*)malloc(raw_bytes);
    if (!raw_data) {
        audio_buffer_free(buf);
        fclose(fp);
        return NULL;
    }

    size_t bytes_read = fread(raw_data, 1, raw_bytes, fp);
    fclose(fp);

    if (bytes_read < raw_bytes) {
        /* Zero-pad remaining samples */
        memset(raw_data + bytes_read, 0, raw_bytes - bytes_read);
    }

    /* Convert to float */
    pcm_format_t fmt = pcm_format_create(hdr.bits_per_sample);
    audio_pcm_to_float(raw_data, buf->data, num_samples, &fmt);

    free(raw_data);
    return buf;
}

int audio_wav_write(const char *filename, const audio_buffer_t *buf) {
    return audio_wav_write_ex(filename, buf, 16);
}

int audio_wav_write_ex(const char *filename, const audio_buffer_t *buf,
                       uint16_t bit_depth) {
    if (!filename || !buf || !buf->data) return -1;
    if (buf->num_samples == 0) return -1;

    FILE *fp = fopen(filename, "wb");
    if (!fp) return -1;

    size_t num_samples = buf->num_samples;
    uint16_t num_channels = (uint16_t)buf->num_channels;
    uint32_t sample_rate = buf->sample_rate;
    uint16_t bytes_per_sample = bit_depth / 8;
    uint32_t data_size = (uint32_t)(num_samples * bytes_per_sample);
    uint32_t riff_size = 36 + data_size;

    /* Write RIFF header */
    wav_header_t hdr;
    memset(&hdr, 0, sizeof(hdr));
    memcpy(hdr.riff_id, "RIFF", 4);
    hdr.riff_size = riff_size;
    memcpy(hdr.wave_id, "WAVE", 4);
    memcpy(hdr.fmt_id, "fmt ", 4);
    hdr.fmt_size = 16;
    hdr.audio_format = (bit_depth == 32) ? WAV_FORMAT_IEEE_FLOAT : WAV_FORMAT_PCM;
    hdr.num_channels = num_channels;
    hdr.sample_rate = sample_rate;
    hdr.byte_rate = sample_rate * num_channels * bytes_per_sample;
    hdr.block_align = num_channels * bytes_per_sample;
    hdr.bits_per_sample = bit_depth;
    memcpy(hdr.data_id, "data", 4);
    hdr.data_size = data_size;

    if (fwrite(&hdr, sizeof(hdr), 1, fp) != 1) {
        fclose(fp);
        return -1;
    }

    /* Convert float to PCM and write */
    pcm_format_t fmt = pcm_format_create(bit_depth);
    uint8_t *raw_data = (uint8_t*)malloc(data_size);
    if (!raw_data) {
        fclose(fp);
        return -1;
    }

    audio_float_to_pcm(buf->data, raw_data, num_samples, &fmt, NULL);
    size_t written = fwrite(raw_data, 1, data_size, fp);
    free(raw_data);
    fclose(fp);

    return (written == data_size) ? 0 : -1;
}

/* =========================================================================
 * Anti-aliasing filter design — Kaiser-windowed sinc
 *
 * h[n] = w_Kaiser[n] * sinc(fc * (n - (M-1)/2))
 * where fc = 2 * cutoff_hz / sample_rate (normalized cutoff)
 *
 * Reference: Oppenheim & Schafer (2010), Chapter 7
 * ========================================================================= */

/* Modified Bessel function I0(x) via Taylor series (Abramowitz & Stegun, 9.6.10) */
static double bessel_i0(double x) {
    double sum = 1.0;
    double term = 1.0;
    double x2 = x * x * 0.25;
    for (int k = 1; k <= 25; k++) {
        term *= x2 / (k * k);
        sum += term;
        if (term < 1e-15 * sum) break;
    }
    return sum;
}

int audio_design_antialias_filter(double cutoff_hz, double sample_rate,
                                  size_t num_taps, double *taps) {
    if (!taps || num_taps < 3 || num_taps % 2 == 0) return -1;
    if (cutoff_hz <= 0.0 || cutoff_hz >= sample_rate / 2.0) return -1;

    double fc = cutoff_hz / sample_rate;  /* Normalized cutoff: 0 < fc < 0.5 */
    /* Kaiser window with beta = 5.0 (≈ 40 dB sidelobe attenuation) */
    double beta = 5.0;
    double i0_beta = bessel_i0(beta);
    int half = (int)(num_taps / 2);

    for (size_t n = 0; n < num_taps; n++) {
        double x = (double)((int)n - half);

        /* Ideal low-pass: sinc(2*fc*x) = sin(2*pi*fc*x) / (pi*x) */
        double h_ideal;
        if (fabs(x) < 1e-12) {
            h_ideal = 2.0 * fc;  /* limit as x→0: 2*fc */
        } else {
            h_ideal = sin(2.0 * M_PI * fc * x) / (M_PI * x);
        }

        /* Kaiser window */
        double arg = beta * sqrt(1.0 - pow((x - 0) / half, 2.0));
        double w = bessel_i0(arg) / i0_beta;

        taps[n] = h_ideal * w;
    }

    return 0;
}

/* =========================================================================
 * Signal statistics
 * ========================================================================= */

double audio_rms(const double *samples, size_t n) {
    if (!samples || n == 0) return 0.0;
    double sum_sq = 0.0;
    for (size_t i = 0; i < n; i++) {
        sum_sq += samples[i] * samples[i];
    }
    return sqrt(sum_sq / (double)n);
}

double audio_peak(const double *samples, size_t n) {
    if (!samples || n == 0) return 0.0;
    double peak = 0.0;
    for (size_t i = 0; i < n; i++) {
        double abs_val = fabs(samples[i]);
        if (abs_val > peak) peak = abs_val;
    }
    return peak;
}

double audio_crest_factor(const double *samples, size_t n) {
    double rms = audio_rms(samples, n);
    if (rms < 1e-30) return 0.0;
    return audio_peak(samples, n) / rms;
}

/* =========================================================================
 * dB conversion utilities
 * ========================================================================= */

double audio_linear_to_db(double linear) {
    if (linear <= 0.0) return -INFINITY;
    return 20.0 * log10(linear);
}

double audio_db_to_linear(double db) {
    if (db <= -700.0) return 0.0;  /* exp(-700/20*ln(10)) ≈ 0 underflows */
    return pow(10.0, db / 20.0);
}

double audio_power_to_db(double power_ratio) {
    if (power_ratio <= 0.0) return -INFINITY;
    return 10.0 * log10(power_ratio);
}
