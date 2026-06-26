/**
 * @file    example_audio_src.c
 * @brief   Example: Audio Sample Rate Conversion — 44.1 kHz to 48 kHz
 *
 * Demonstrates rational SRC for the canonical audio conversion problem:
 * converting CD-quality audio (44.1 kHz) to professional audio (48 kHz)
 * using the ratio 160/147 via polyphase rational SRC.
 *
 * Usage: ./example_audio_src
 * Output: Prints input/output rates, filter specs, and quality metrics.
 */

#include "multirate_core.h"
#include "multirate_converter.h"
#include "multirate_applications.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void)
{
    printf("=== Audio Sample Rate Conversion: 44.1 kHz -> 48 kHz ===\n\n");

    /* Design the audio SRC */
    printf("Designing 160/147 rational SRC with 100 dB quality...\n");
    audio_src_t audio = audio_src_design(160, 147, 44100.0, 100.0);

    printf("  Input rate:  %.1f Hz\n", audio.input_rate_hz);
    printf("  Output rate: %.1f Hz\n", audio.output_rate_hz);
    printf("  Ratio L/M:   %u/%u = %.6f\n", audio.L, audio.M,
           (double)audio.L / (double)audio.M);
    printf("  Prototype filter length: %u taps\n",
           audio.src_engine->proto_len);
    printf("  Polyphase branches: %u\n", audio.src_engine->poly_L.M);
    printf("  Stopband attenuation: %.1f dB\n", audio.stopband_att_db);

    /* Generate test tone: 1 kHz sine at 44.1 kHz */
    printf("\nGenerating 1 kHz test tone...\n");
    size_t N_in = 4410;  /* 0.1 seconds */
    double *input = (double*)malloc(N_in * sizeof(double));
    for (size_t i = 0; i < N_in; i++) {
        double t = (double)i / 44100.0;
        input[i] = sin(2.0 * M_PI * 1000.0 * t);
    }

    /* Convert */
    printf("Converting...\n");
    size_t N_out;
    double *output = audio_src_process(&audio, input, N_in, &N_out);

    printf("  Input samples:  %zu\n", N_in);
    printf("  Output samples: %zu\n", N_out);
    printf("  Expected ratio: %.4f\n", (double)N_out / (double)N_in);
    printf("  Theoretical:    %.4f (160/147)\n", 160.0 / 147.0);

    /* Analyze output */
    if (output && N_out > 0) {
        /* Find peak amplitude */
        double peak = 0.0;
        for (size_t i = 0; i < N_out; i++) {
            if (fabs(output[i]) > peak) peak = fabs(output[i]);
        }
        printf("  Output peak amplitude: %.6f\n", peak);

        /* Compute energy ratio */
        double e_in = 0.0, e_out = 0.0;
        for (size_t i = 0; i < N_in; i++) e_in += input[i] * input[i];
        for (size_t i = 0; i < N_out; i++) e_out += output[i] * output[i];
        printf("  Energy ratio (out/in): %.6f\n",
               (e_in > 1e-20) ? e_out / e_in : 0.0);
    }

    printf("\nAudio SRC example complete.\n");

    free(input);
    free(output);
    audio_src_free(&audio);

    return 0;
}