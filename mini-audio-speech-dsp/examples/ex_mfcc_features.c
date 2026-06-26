/**
 * @file ex_mfcc_features.c
 * @brief Example: Extract MFCC features from a synthetic speech-like signal.
 * Demonstrates MFCC pipeline (L5, L6).
 */
#include "audio_mfcc.h"
#include "audio_stft.h"
#include <stdlib.h>
#include <math.h>
#include <stdio.h>

int main(void) {
    printf("=== Example: MFCC Feature Extraction ===\n");

    uint32_t sr = 16000;
    double duration = 1.0;
    size_t N = (size_t)(sr * duration);

    /* Generate synthetic vowel-like signal: F0=120Hz + 3 formants */
    double *sig = (double*)malloc(N * sizeof(double));
    if (!sig) { printf("ERROR: malloc failed\n"); return 1; }

    double f0 = 120.0;
    double f1 = 730.0, f2 = 1090.0, f3 = 2440.0;
    for (size_t i = 0; i < N; i++) {
        double t = (double)i / sr;
        double x = 0.0;
        /* Impulse train (glottal pulses) */
        double phase = fmod(t * f0, 1.0);
        if (phase < 0.02) x = 1.0;
        /* Resonances (formants via second-order resonators) */
        x += 0.3 * sin(2*M_PI*f1*t) * exp(-20*t);
        x += 0.2 * sin(2*M_PI*f2*t) * exp(-30*t);
        x += 0.1 * sin(2*M_PI*f3*t) * exp(-40*t);
        sig[i] = x * 0.5;
    }

    printf("Signal: %zu samples, %u Hz\n", N, sr);

    /* Configure and extract MFCC */
    mfcc_config_t cfg = mfcc_config_create(13, 26, 300.0, 8000.0, sr, 512);
    if (!cfg.mel_weights) {
        printf("WARNING: Mel filterbank not built (using defaults)\n");
    }

    size_t num_frames = stft_num_frames(N, 400, 160);
    mfcc_features_t *feat = mfcc_features_alloc(num_frames, 13);
    if (!feat) { free(sig); mfcc_config_free(&cfg); return 1; }

    int ret = mfcc_extract(sig, N, sr, &cfg, feat);
    if (ret != 0) {
        printf("ERROR: MFCC extraction failed\n");
        free(sig); mfcc_features_free(feat); mfcc_config_free(&cfg);
        return 1;
    }

    printf("Extracted MFCC: %zu frames x %zu coefficients\n",
           feat->num_frames, feat->num_coeffs);

    /* Print first frame MFCC */
    printf("\nFirst frame MFCC (c0-c12):\n");
    for (size_t c = 0; c < feat->num_coeffs && c < 13; c++)
        printf("  c%-2zu = %8.4f\n", c, feat->coeffs[c]);

    /* Compute delta features */
    mfcc_extract_delta(feat, 1);
    printf("\nFirst frame delta-MFCC:\n");
    for (size_t c = 0; c < feat->num_coeffs && c < 13; c++)
        printf("  dc%-1zu = %8.4f\n", c, feat->coeffs[c]);

    free(sig);
    mfcc_features_free(feat);
    mfcc_config_free(&cfg);
    printf("\nMFCC example complete.\n");
    return 0;
}