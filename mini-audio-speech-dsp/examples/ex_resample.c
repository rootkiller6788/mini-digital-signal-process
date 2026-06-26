/**
 * @file ex_resample.c
 * @brief Example: Sample rate conversion.
 * Demonstrates resampling between common audio rates (L2, L5).
 */
#include "audio_resample.h"
#include "audio_dsp.h"
#include <stdlib.h>
#include <math.h>
#include <stdio.h>

int main(void) {
    printf("=== Example: Sample Rate Conversion ===\n");

    uint32_t from_rate = 48000;
    uint32_t to_rate = 44100;
    double duration = 0.1;
    size_t in_len = (size_t)(from_rate * duration);

    /* Generate test signal: sine sweep 100-4000 Hz */
    double *input = (double*)malloc(in_len * sizeof(double));
    if (!input) { printf("ERROR: malloc\n"); return 1; }

    printf("Generating %.0f ms chirp at %u Hz...\n", duration*1000, from_rate);
    for (size_t i = 0; i < in_len; i++) {
        double t = (double)i / from_rate;
        double f_inst = 100.0 + (4000.0 - 100.0) * t / duration;
        double phase = 2.0 * M_PI * (100.0 * t + 0.5 * (4000.0-100.0) * t*t / duration);
        input[i] = 0.8 * sin(phase);
    }

    printf("Input: %zu samples @ %u Hz, RMS=%.4f\n",
           in_len, from_rate, audio_rms(input, in_len));

    /* Resample using sinc-based converter */
    resample_config_t cfg = resample_config_create(from_rate, to_rate,
                                                    RESAMPLE_SINC_MEDIUM);
    printf("Resampling %u -> %u Hz (ratio %.6f)...\n",
           from_rate, to_rate, cfg.ratio);

    size_t out_max = resample_output_length(in_len, cfg.ratio) + 64;
    double *output = (double*)calloc(out_max, sizeof(double));
    if (!output) {
        free(input); resample_config_free(&cfg);
        printf("ERROR: malloc output\n"); return 1;
    }

    size_t out_len = out_max;
    int ret = resample_process(&cfg, input, in_len, output, &out_len);
    if (ret != 0) {
        printf("ERROR: resample_process failed\n");
        free(input); free(output); resample_config_free(&cfg);
        return 1;
    }

    printf("Output: %zu samples, RMS=%.4f\n", out_len, audio_rms(output, out_len));
    printf("Expected ratio: %.6f, Actual ratio: %.6f\n",
           cfg.ratio, (double)out_len / (double)in_len);

    free(input);
    free(output);
    resample_config_free(&cfg);
    printf("\nResample example complete.\n");
    return 0;
}