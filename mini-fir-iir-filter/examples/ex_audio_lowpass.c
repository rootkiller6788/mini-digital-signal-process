/**
 * @file ex_audio_lowpass.c
 * @brief Example: Audio lowpass filter for 1 kHz tone + 8 kHz noise
 *
 * Designs an FIR lowpass filter and applies it to a simulated audio signal
 * containing a 1 kHz desired tone and 8 kHz noise, sampled at 44.1 kHz.
 *
 * Demonstrates: FIR window design, convolution, frequency response analysis.
 *
 * L6 Canonical Problem: Audio denoising via digital filtering
 * L7 Application: Audio signal processing (music, voice)
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "../include/fir_filter.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void)
{
    printf("=== Audio Lowpass Filter Example ===\n\n");

    double fs = 44100.0;     /* CD-quality sample rate */
    double f_tone = 1000.0;  /* Desired signal: 1 kHz */
    double f_noise = 8000.0; /* Noise to remove: 8 kHz */
    double cutoff = 3000.0;  /* Cutoff between tone and noise */

    /* Step 1: Design FIR lowpass filter */
    printf("Designing FIR lowpass filter (Kaiser window)...\n");
    printf("  Sample rate: %.0f Hz\n", fs);
    printf("  Cutoff: %.0f Hz, Stopband: %.0f Hz\n", cutoff, f_noise);

    fir_spec_t spec = {
        .wp = 2.0 * M_PI * cutoff / fs,
        .ws = 2.0 * M_PI * f_noise / fs,
        .passband_ripple_db = 0.1,
        .stopband_atten_db = 60.0,
        .sample_rate = fs
    };

    size_t N = fir_estimate_order_kaiser(&spec);
    printf("  Estimated order: %zu taps\n", N);

    /* Kaiser beta for 60 dB attenuation */
    double beta = 0.1102 * (60.0 - 8.7);
    fir_filter_t *f = fir_design_window(&spec, N, WINDOW_KAISER, beta);
    printf("  Filter designed: %zu coefficients\n", f->N);
    printf("  Linear phase type: %d (0=TypeI, 1=TypeII, ...)\n", f->phase_type);

    /* Step 2: Generate test signal */
    size_t sig_len = 512;
    double *x = (double *)malloc(sig_len * sizeof(double));
    double *y = (double *)malloc(sig_len * sizeof(double));

    printf("\nGenerating test signal (%zu samples)...\n", sig_len);
    for (size_t n = 0; n < sig_len; n++) {
        double t = n / fs;
        x[n] = 0.8 * sin(2.0 * M_PI * f_tone * t)       /* Desired 1 kHz tone */
             + 0.3 * sin(2.0 * M_PI * f_noise * t);     /* 8 kHz noise */
    }

    /* Step 3: Filter the signal */
    printf("Filtering signal...\n");
    fir_direct_block(f, x, y, sig_len);

    /* Step 4: Analyze results */
    printf("\n--- Analysis ---\n");

    /* Compute RMS of input and output */
    double rms_in = 0.0, rms_out = 0.0;
    for (size_t n = N; n < sig_len; n++) { /* Skip transient */
        rms_in += x[n] * x[n];
        rms_out += y[n] * y[n];
    }
    rms_in = sqrt(rms_in / (sig_len - N));
    rms_out = sqrt(rms_out / (sig_len - N));
    printf("Input RMS:  %.4f\n", rms_in);
    printf("Output RMS: %.4f\n", rms_out);
    printf("Attenuation: %.1f dB\n", 20.0 * log10(rms_out / (rms_in + 1e-15)));

    /* Step 5: Show frequency response at key points */
    printf("\n--- Frequency Response ---\n");
    double w_tone = 2.0 * M_PI * f_tone / fs;
    double w_noise = 2.0 * M_PI * f_noise / fs;
    double complex H_tone = fir_frequency_response(f, w_tone);
    double complex H_noise = fir_frequency_response(f, w_noise);

    printf("At %d Hz: |H| = %.4f (%.2f dB) — should be ~1\n",
           (int)f_tone, cabs(H_tone), 20.0 * log10(cabs(H_tone) + 1e-15));
    printf("At %d Hz: |H| = %.6f (%.1f dB) — should be highly attenuated\n",
           (int)f_noise, cabs(H_noise), 20.0 * log10(cabs(H_noise) + 1e-15));

    /* Step 6: Show first few output samples vs input */
    printf("\n--- First 10 samples (post-transient, n>=N) ---\n");
    printf("%6s  %10s  %10s\n", "n", "x[n]", "y[n]");
    for (size_t n = N; n < N + 10 && n < sig_len; n++) {
        printf("%6zu  %10.5f  %10.5f\n", n, x[n], y[n]);
    }

    printf("\n=== Audio Lowpass Filter: COMPLETE ===\n");

    free(x); free(y);
    fir_free(f);
    return 0;
}
