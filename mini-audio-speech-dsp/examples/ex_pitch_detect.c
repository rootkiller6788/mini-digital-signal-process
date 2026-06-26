/**
 * @file ex_pitch_detect.c
 * @brief Example: Pitch detection on synthetic tones.
 * Demonstrates autocorrelation and YIN pitch detection (L5, L6).
 */
#include "audio_pitch.h"
#include <stdlib.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

int main(void) {
    printf("=== Example: Pitch Detection ===\n");

    uint32_t sr = 16000;
    size_t N = 512;
    double *sig = (double*)malloc(N * sizeof(double));
    if (!sig) { printf("ERROR: malloc\n"); return 1; }

    /* Test pitch detection at various F0 frequencies */
    double test_freqs[] = {100.0, 150.0, 200.0, 250.0, 300.0};
    int nfreqs = 5;

    printf("Testing autocorrelation pitch detection:\n");
    printf("%8s %12s %8s %10s\n", "True F0", "Detected F0", "Voiced", "Confidence");

    pitch_config_t cfg = pitch_config_default(PITCH_METHOD_AUTOCORR, sr, N);
    pitch_result_t result;

    for (int i = 0; i < nfreqs; i++) {
        double f0_true = test_freqs[i];
        /* Generate single sine wave */
        for (size_t n = 0; n < N; n++)
            sig[n] = sin(2.0 * M_PI * f0_true * (double)n / (double)sr);

        memset(&result, 0, sizeof(result));
        pitch_autocorrelation(sig, N, sr, 50.0, 400.0, &result);

        printf("%8.1f %12.1f %8s %10.4f\n",
               f0_true, result.f0_hz,
               result.is_voiced ? "yes" : "no",
               result.confidence);
    }

    printf("\nTesting YIN pitch detection:\n");
    printf("%8s %12s %8s %10s\n", "True F0", "Detected F0", "Voiced", "Confidence");

    cfg.method = PITCH_METHOD_YIN;
    cfg.yin_threshold = 0.15;

    for (int i = 0; i < nfreqs; i++) {
        double f0_true = test_freqs[i];
        for (size_t n = 0; n < N; n++)
            sig[n] = sin(2.0 * M_PI * f0_true * (double)n / (double)sr);

        memset(&result, 0, sizeof(result));
        pitch_yin(sig, N, sr, 50.0, 400.0, 0.15, &result);

        printf("%8.1f %12.1f %8s %10.4f\n",
               f0_true, result.f0_hz,
               result.is_voiced ? "yes" : "no",
               result.confidence);
    }

    /* Test unvoiced (noise) detection */
    printf("\nUnvoiced (white noise) detection:\n");
    uint32_t seed = 12345;
    for (size_t n = 0; n < N; n++) {
        seed = seed * 1103515245 + 12345;
        sig[n] = (double)(seed & 0x7FFFFFFF) / 1073741824.0 - 1.0;
    }
    memset(&result, 0, sizeof(result));
    pitch_autocorrelation(sig, N, sr, 50.0, 400.0, &result);
    printf("Autocorr: F0=%.1f Hz, voiced=%s, conf=%.4f\n",
           result.f0_hz, result.is_voiced ? "yes" : "no", result.confidence);

    memset(&result, 0, sizeof(result));
    pitch_yin(sig, N, sr, 50.0, 400.0, 0.15, &result);
    printf("YIN:      F0=%.1f Hz, voiced=%s, conf=%.4f\n",
           result.f0_hz, result.is_voiced ? "yes" : "no", result.confidence);

    free(sig);
    printf("\nPitch detection example complete.\n");
    return 0;
}