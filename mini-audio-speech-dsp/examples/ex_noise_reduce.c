/**
 * @file ex_noise_reduce.c
 * @brief Example: Noise reduction on a noisy sine wave.
 * Demonstrates spectral subtraction and Wiener filtering (L5, L6).
 */
#include "audio_dsp.h"
#include "audio_enhance.h"
#include <stdlib.h>
#include <math.h>
#include <stdio.h>

int main(void) {
    printf("=== Example: Noise Reduction ===\n");

    uint32_t sr = 16000;
    size_t N = 16000;
    double *clean = (double*)malloc(N * sizeof(double));
    double *noisy = (double*)malloc(N * sizeof(double));
    double *output = (double*)calloc(N, sizeof(double));
    if (!clean || !noisy || !output) {
        printf("ERROR: malloc failed\n");
        free(clean); free(noisy); free(output);
        return 1;
    }

    /* Generate clean tone + white noise */
    for (size_t i = 0; i < N; i++) {
        double t = (double)i / sr;
        clean[i] = 0.5 * sin(2.0 * M_PI * 440.0 * t);
        noisy[i] = clean[i] + 0.15 * ((double)rand() / RAND_MAX - 0.5);
    }

    double snr_before = 10.0 * log10(
        (audio_rms(clean, N) * audio_rms(clean, N)) /
        (audio_rms(noisy, N) * audio_rms(noisy, N) + 1e-10));
    printf("SNR before: %.2f dB\n", snr_before);

    /* Configure noise reduction */
    enhance_config_t cfg = enhance_config_create(ENHANCE_SPECTRAL_SUB, 256, sr);
    cfg.over_subtraction_factor = 2.0;
    cfg.spectral_floor = 0.01;

    /* Estimate noise from first 100ms (silent period) */
    enhance_estimate_noise(noisy, 4000, &cfg, 10);

    /* Apply spectral subtraction */
    if (enhance_process(noisy, N, &cfg, output) == 0) {
        double snr_after = 10.0 * log10(
            (audio_rms(clean, N) * audio_rms(clean, N)) /
            (audio_rms(output, N) * audio_rms(output, N) + 1e-10));
        printf("SNR after:  %.2f dB\n", snr_after);
        printf("Improvement: %.2f dB\n", snr_after - snr_before);
    } else {
        printf("ERROR: noise reduction failed\n");
    }

    enhance_config_free(&cfg);
    free(clean); free(noisy); free(output);
    printf("Noise reduction example complete.\n");
    return 0;
}
