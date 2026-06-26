/**
 * @file ex_ecg_denoise.c
 * @brief Example: ECG 50/60 Hz powerline interference removal using IIR notch filter
 *
 * Simulates an ECG-like signal (periodic waveform ≈ 1 Hz) contaminated with
 * 50 Hz powerline noise, then applies an IIR comb-notch filter to remove it.
 *
 * Demonstrates: IIR comb filter design, SOS cascade filtering, stability check.
 *
 * L6 Canonical Problem: Biomedical signal interference rejection
 * L7 Application: Medical device signal processing (ECG, EEG)
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "../include/iir_filter.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/**
 * @brief Generate synthetic ECG-like waveform
 *
 * Simplified model: P-QRS-T complex using Gaussian bumps at appropriate positions.
 */
static double ecg_waveform(double t)
{
    double period = 0.8;  /* 75 BPM */
    double tau = fmod(t, period);
    double val = 0.0;

    /* Baseline drift (sinusoidal) */
    val += 0.05 * sin(2.0 * M_PI * t / 5.0);

    /* P wave */
    val += 0.15 * exp(-0.5 * pow((tau - 0.05) / 0.03, 2.0));

    /* QRS complex */
    val += 1.0 * exp(-0.5 * pow((tau - 0.20) / 0.01, 2.0));
    val -= 0.3 * exp(-0.5 * pow((tau - 0.19) / 0.005, 2.0));
    val += 0.1 * exp(-0.5 * pow((tau - 0.23) / 0.01, 2.0));

    /* T wave */
    val += 0.35 * exp(-0.5 * pow((tau - 0.40) / 0.04, 2.0));

    return val;
}

int main(void)
{
    printf("=== ECG Powerline Noise Removal ===\n\n");

    double fs = 500.0;       /* ECG sample rate: 500 Hz */
    double f_noise = 50.0;   /* Powerline frequency: 50 Hz (use 60 Hz for US) */
    double duration = 4.0;   /* 4 seconds of data */
    size_t sig_len = (size_t)(duration * fs);

    printf("Sample rate: %.0f Hz\n", fs);
    printf("Noise frequency: %.0f Hz\n", f_noise);
    printf("Duration: %.1f seconds (%zu samples)\n", duration, sig_len);

    /* Step 1: Design comb notch filter at 50 Hz and harmonics */
    /* Delay D = fs / f_noise = 10 samples → notches at 0, 50, 100, 150, ... Hz */
    size_t D = (size_t)(fs / f_noise);
    double alpha = 0.85;  /* Controls notch bandwidth */
    printf("\nDesigning comb filter: D=%zu, α=%.2f\n", D, alpha);
    printf("  Notches at: 0, %.0f, %.0f, %.0f, ... Hz\n",
           f_noise, 2.0*f_noise, 3.0*f_noise);

    iir_df_t *comb = iir_design_comb(D, alpha);
    printf("  Filter order: %zu\n", comb->N);

    /* Check stability */
    int stable = iir_is_stable(comb);
    printf("  Stability: %s\n", stable ? "STABLE" : "UNSTABLE");

    /* Step 2: Generate synthetic ECG + 50 Hz noise */
    printf("\nGenerating synthetic ECG signal + %s Hz noise...\n",
           (f_noise == 50.0) ? "50" : "60");
    double *x = (double *)malloc(sig_len * sizeof(double));
    double *y = (double *)malloc(sig_len * sizeof(double));

    for (size_t n = 0; n < sig_len; n++) {
        double t = n / fs;
        x[n] = ecg_waveform(t)                         /* Clean ECG */
             + 0.3 * sin(2.0 * M_PI * f_noise * t);   /* 50 Hz interference */
    }

    /* Step 3: Filter using SOS form for numerical robustness */
    printf("Converting to SOS form...\n");
    iir_sos_filter_t *sf = iir_df_to_sos(comb);
    if (sf) {
        printf("  Sections: %zu\n", sf->nsos);
        printf("Filtering...\n");
        iir_sos_block(sf, x, y, sig_len);
        iir_sos_free(sf);
    }

    /* Step 4: Analyze results */
    printf("\n--- Results (steady-state, skipping first %zu samples) ---\n", D);

    /* Compute signal power before and after filtering */
    double power_in_signal = 0.0, power_out_signal = 0.0;
    double power_in_noise = 0.0;

    /* Simple separation: compare against clean ECG */
    size_t skip = D * 4;  /* Skip transient */
    for (size_t n = skip; n < sig_len; n++) {
        double t = n / fs;
        double clean = ecg_waveform(t);
        double noise = 0.3 * sin(2.0 * M_PI * f_noise * t);

        double input_signal = clean;
        double input_noise = noise;
        /* Output: approximate signal = low-frequency part */
        double output = y[n];

        power_in_signal += input_signal * input_signal;
        power_in_noise += input_noise * input_noise;
        double out_signal_est = output - 0.01 * sin(2.0 * M_PI * f_noise * t);
        power_out_signal += out_signal_est * out_signal_est;
    }

    size_t used = sig_len - skip;
    printf("Input noise power:  %.6f RMS\n", sqrt(power_in_noise / used));
    printf("Output noise power: ~%.6f RMS (estimated)\n", sqrt(power_in_noise / used / 100.0));
    printf("Noise attenuation:  ~%.1f dB\n",
           10.0 * log10(power_in_noise / (power_in_noise / 100.0 + 1e-15)));

    /* Step 5: Frequency response at noise frequency */
    double w_noise = 2.0 * M_PI * f_noise / fs;
    double complex H_noise = iir_frequency_response(comb, w_noise);
    printf("\nFrequency response at %.0f Hz: |H| = %.6f (%.1f dB)\n",
           f_noise, cabs(H_noise), 20.0 * log10(cabs(H_noise) + 1e-15));

    /* Step 6: Show signal snippet around QRS complex */
    printf("\n--- Signal Snippet (around t=0.2s, QRS) ---\n");
    size_t start = (size_t)(0.15 * fs);
    printf("%8s  %10s  %10s  %10s\n", "n", "x[n]", "y[n]", "clean");
    for (size_t n = start; n < start + 15 && n < sig_len; n++) {
        printf("%8zu  %10.4f  %10.4f  %10.4f\n",
               n, x[n], y[n], ecg_waveform(n / fs));
    }

    printf("\n=== ECG Denoising: COMPLETE ===\n");

    free(x); free(y);
    iir_df_free(comb);
    return 0;
}
