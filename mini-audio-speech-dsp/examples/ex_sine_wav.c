/**
 * @file ex_sine_wav.c
 * @brief Example: Generate a 440 Hz sine tone, write to WAV file.
 * Demonstrates WAV I/O and PCM conversion (L1, L2).
 */
#include "audio_dsp.h"
#include <stdlib.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

int main(void) {
    printf("=== Example: Sine Wave WAV Generator ===\n");

    uint32_t sr = 44100;
    double freq = 440.0;    /* A4 note */
    double duration = 2.0;  /* 2 seconds */
    size_t N = (size_t)(sr * duration);

    printf("Generating %.1f sec of %.0f Hz sine at %u Hz sample rate...\n",
           duration, freq, sr);

    audio_buffer_t *buf = audio_buffer_alloc(N, AUDIO_MONO);
    if (!buf) { printf("ERROR: buffer allocation failed\n"); return 1; }
    buf->sample_rate = sr;
    buf->bit_depth = 16;

    /* Generate sine wave with exponential fade-in/out */
    for (size_t i = 0; i < N; i++) {
        double t = (double)i / (double)sr;
        double envelope = 1.0;
        /* Fade in over first 50ms */
        if (t < 0.05) envelope = t / 0.05;
        /* Fade out over last 100ms */
        if (t > duration - 0.1)
            envelope = (duration - t) / 0.1;
        buf->data[i] = 0.8 * envelope * sin(2.0 * M_PI * freq * t);
    }

    double rms = audio_rms(buf->data, N);
    double peak = audio_peak(buf->data, N);
    double cf = audio_crest_factor(buf->data, N);
    printf("Signal stats: RMS=%.4f, Peak=%.4f, Crest factor=%.2f (%.1f dB)\n",
           rms, peak, cf, audio_linear_to_db(cf));

    const char *fname = "sine_440hz.wav";
    printf("Writing to %s...\n", fname);
    if (audio_wav_write(fname, buf) != 0) {
        printf("ERROR: WAV write failed\n");
        audio_buffer_free(buf);
        return 1;
    }

    /* Read back and verify */
    audio_buffer_t *verify = audio_wav_read(fname);
    if (verify) {
        printf("Verified: read back %zu samples at %u Hz, %u-bit\n",
               verify->num_samples, verify->sample_rate, verify->bit_depth);
        audio_buffer_free(verify);
    }

    printf("Done! File: %s\n", fname);
    audio_buffer_free(buf);
    return 0;
}