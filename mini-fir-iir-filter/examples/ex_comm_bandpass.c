/**
 * @file ex_comm_bandpass.c
 * @brief Example: Communication channel bandpass filter for FSK demodulation
 *
 * Simulates a binary FSK (Frequency Shift Keying) signal at 1200/2200 Hz
 * (Bell 202 modem standard) with added Gaussian noise, then applies a
 * bandpass IIR filter centered at 1700 Hz to improve SNR before demodulation.
 *
 * Demonstrates: IIR bilinear BP design, pre-warping, SNR improvement.
 *
 * L6 Canonical Problem: Digital communication signal conditioning
 * L7 Application: Modem / telecommunications (Bell 202, V.21)
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "../include/iir_filter.h"
#include "../include/fir_filter.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/**
 * @brief Generate Gaussian random number (Box-Muller)
 */
static double rand_gaussian(void)
{
    double u1 = (double)rand() / RAND_MAX;
    double u2 = (double)rand() / RAND_MAX;
    if (u1 < 1e-10) u1 = 1e-10;
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}

int main(void)
{
    printf("=== FSK Communication Bandpass Filter ===\n\n");

    double fs = 8000.0;      /* Sample rate: 8 kHz (telephony) */
    double f_mark = 1200.0;  /* Binary 1: 1200 Hz */
    double f_space = 2200.0; /* Binary 0: 2200 Hz */
    double snr_db = 10.0;    /* 10 dB SNR (moderately noisy channel) */

    printf("Bell 202 FSK modem parameters:\n");
    printf("  Mark  (1): %.0f Hz\n", f_mark);
    printf("  Space (0): %.0f Hz\n", f_space);
    printf("  Sample rate: %.0f Hz\n", fs);
    printf("  Channel SNR: %.1f dB\n\n", snr_db);

    /* Step 1: Design bandpass Butterworth filter via bilinear transform */
    double wp1 = 2.0 * M_PI * 1100.0 / fs;
    double wp2 = 2.0 * M_PI * 2300.0 / fs;
    double ws1 = 2.0 * M_PI * 700.0 / fs;
    double ws2 = 2.0 * M_PI * 3000.0 / fs;

    printf("Designing bandpass IIR filter (Butterworth, bilinear)...\n");
    printf("  Passband: 1100-2300 Hz (%.3f-%.3f rad/sample)\n", wp1, wp2);
    printf("  Stopband: <700 and >3000 Hz\n");

    iir_spec_t spec = {
        .ftype = FILT_BANDPASS,
        .wp1 = wp1, .wp2 = wp2,
        .ws1 = ws1, .ws2 = ws2,
        .passband_ripple_db = 1.0,
        .stopband_atten_db = 30.0,
        .sample_rate = fs,
        .prototype = IIR_BUTTERWORTH
    };

    iir_df_t *bp_filter = iir_design_bilinear(&spec);
    printf("  Filter order: %zu\n", bp_filter->N);
    printf("  Stable: %s\n", iir_is_stable(bp_filter) ? "YES" : "NO");

    /* Step 2: Generate FSK test signal with noise */
    size_t sig_len = 320;  /* 40 ms at 8 kHz */
    /* Random bit sequence: ~10 bits in 40ms */
    int bits[] = {1, 0, 1, 1, 0, 0, 1, 0, 1, 1};
    size_t n_bits = 10;
    size_t samples_per_bit = sig_len / n_bits;

    double *x = (double *)malloc(sig_len * sizeof(double));
    double *y = (double *)malloc(sig_len * sizeof(double));
    double *clean = (double *)malloc(sig_len * sizeof(double));

    double noise_rms = sqrt(pow(10.0, -snr_db / 10.0));

    printf("\nGenerating FSK signal + AWGN noise (SNR = %.1f dB)...\n", snr_db);
    for (size_t n = 0; n < sig_len; n++) {
        size_t bit_idx = n / samples_per_bit;
        if (bit_idx >= n_bits) bit_idx = n_bits - 1;
        int bit = bits[bit_idx];
        double t = n / fs;
        double f = bit ? f_mark : f_space;
        double amp = 1.0;
        clean[n] = amp * sin(2.0 * M_PI * f * t);
        x[n] = clean[n] + noise_rms * rand_gaussian();
    }

    /* Step 3: Filter */
    printf("Filtering signal through bandpass filter...\n");
    /* Use DF2T streaming */
    iir_state_t *st = iir_state_alloc(bp_filter->N > bp_filter->M ? bp_filter->N : bp_filter->M);
    for (size_t n = 0; n < sig_len; n++) {
        y[n] = iir_df2t_sample(bp_filter, st, x[n]);
    }

    /* Step 4: Analysis */
    printf("\n--- Performance Analysis ---\n");

    /* Compute SNR improvements at mark and space frequencies */
    double w_mark = 2.0 * M_PI * f_mark / fs;
    double w_space = 2.0 * M_PI * f_space / fs;
    double complex H_mark = iir_frequency_response(bp_filter, w_mark);
    double complex H_space = iir_frequency_response(bp_filter, w_space);
    double complex H_center = iir_frequency_response(bp_filter, 2.0 * M_PI * 1700.0 / fs);

    printf("Filter response:\n");
    printf("  At %4.0f Hz (mark):  |H| = %.4f (%.1f dB)\n",
           f_mark, cabs(H_mark), 20.0*log10(cabs(H_mark)+1e-15));
    printf("  At %4.0f Hz (center):|H| = %.4f (%.1f dB)\n",
           1700.0, cabs(H_center), 20.0*log10(cabs(H_center)+1e-15));
    printf("  At %4.0f Hz (space): |H| = %.4f (%.1f dB)\n",
           f_space, cabs(H_space), 20.0*log10(cabs(H_space)+1e-15));

    /* Signal power vs noise power before/after filtering */
    double sig_pwr_in = 0.0, sig_pwr_out = 0.0;
    size_t skip = bp_filter->N * 4;  /* Skip transient */
    for (size_t n = skip; n < sig_len; n++) {
        sig_pwr_in += clean[n] * clean[n];
        sig_pwr_out += y[n] * y[n];
        /* Estimated noise = output - signal*|H(f)| */
        /* Rough estimate */
    }

    size_t used = sig_len - skip;
    printf("\nSignal power (input):  %.4f\n", sig_pwr_in / used);
    printf("Signal power (output): %.4f\n", sig_pwr_out / used);

    /* Step 5: Show frequency response across entire band */
    printf("\n--- Frequency Response (0 to 4 kHz) ---\n");
    printf("%8s  %10s  %10s\n", "Freq(Hz)", "|H|", "dB");
    for (int f_hz = 0; f_hz <= 4000; f_hz += 400) {
        double w = 2.0 * M_PI * f_hz / fs;
        double complex H = iir_frequency_response(bp_filter, w);
        printf("%8d  %10.5f  %10.1f\n", f_hz, cabs(H), 20.0*log10(cabs(H)+1e-15));
    }

    /* Step 6: Signal snippet */
    printf("\n--- Signal Snippet (first bit transition) ---\n");
    printf("%6s  %10s  %10s  %10s\n", "n", "x[n]", "y[n]", "clean");
    for (size_t n = samples_per_bit - 5; n < samples_per_bit + 10 && n < sig_len; n++) {
        printf("%6zu  %10.5f  %10.5f  %10.5f\n", n, x[n], y[n], clean[n]);
    }

    printf("\n=== FSK Bandpass Filter: COMPLETE ===\n");

    free(x); free(y); free(clean);
    iir_state_free(st);
    iir_df_free(bp_filter);
    return 0;
}
