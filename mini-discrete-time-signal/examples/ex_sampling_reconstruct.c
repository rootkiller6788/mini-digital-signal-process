/**
 * @file ex_sampling_reconstruct.c
 * @brief Example: Sampling, Aliasing, and Reconstruction Demo
 *
 * Demonstrates the Nyquist-Shannon sampling theorem by:
 * 1. Generating a multi-tone analog signal
 * 2. Sampling at above-Nyquist and below-Nyquist rates
 * 3. Showing aliasing effects
 * 4. Reconstructing using sinc interpolation
 *
 * This is an L6 canonical problem: sampling and reconstruction.
 */
#include "dtsignal_sampling.h"
#include "dtsignal_sequence.h"
#include "dtsignal_dft.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void) {
    printf("=== Example: Sampling, Aliasing, and Reconstruction ===\n");
    printf("Reference: Oppenheim & Schafer, Ch. 4\n\n");

    /* Create a two-tone analog signal with f1=500 Hz, f2=1200 Hz */
    double f_max = 1200.0;
    double freqs[2] = {500.0, 1200.0};
    double amps[2] = {1.0, 0.5};
    double phases[2] = {0.0, M_PI/4.0};

    printf("Analog signal: f1=500 Hz (A=1.0), f2=1200 Hz (A=0.5)\n");
    printf("Maximum frequency: %.1f Hz\n\n", f_max);

    /* Case 1: Proper sampling at fs = 10 kHz (>> 2*1200 = 2400 Hz) */
    double fs1 = 10000.0;
    dtsignal_nyquist_result_t nyq1 = dtsignal_nyquist_analysis(f_max, fs1);
    printf("Case 1: fs = %.1f Hz\n", fs1);
    printf("  Nyquist rate: %.1f Hz\n", nyq1.nyquist_rate);
    printf("  Undersampled: %s\n", nyq1.is_undersampled ? "YES (aliasing!)" : "NO");
    printf("  Aliasing margin: %.1f Hz\n\n", nyq1.aliasing_margin);

    dtsignal_real_t *x1 = dtsignal_sample_multitone(500, fs1, freqs, amps, phases, 2);
    printf("  Sampled %d points at %.1f kHz\n", x1->length, fs1/1000.0);

    /* Compute DFT to check spectrum */
    dtsignal_dft_result_t *X1 = dtsignal_dft_direct(x1, x1->length);
    printf("  DFT: frequency resolution = %.1f Hz\n", fs1 / (double)x1->length);

    /* Find spectral peaks */
    int peaks[10];
    int npeaks = dtsignal_find_spectral_peaks(X1, 1.0, peaks, 10);
    printf("  Detected %d spectral peaks:\n", npeaks);
    double *freqs1 = dtsignal_dft_frequencies(X1->N, fs1);
    for (int i = 0; i < npeaks && i < 10; i++) {
        double mag = cabs(X1->data[peaks[i]]);
        printf("    Bin %d: %.1f Hz, magnitude = %.3f\n",
               peaks[i], freqs1[peaks[i]], mag);
    }
    free(freqs1);

    /* Case 2: Undersampling at fs = 1500 Hz (< 2*1200 = 2400 Hz) */
    double fs2 = 1500.0;
    dtsignal_nyquist_result_t nyq2 = dtsignal_nyquist_analysis(f_max, fs2);
    printf("\nCase 2: fs = %.1f Hz (UNDERSAMPLING)\n", fs2);
    printf("  Nyquist rate: %.1f Hz\n", nyq2.nyquist_rate);
    printf("  Undersampled: %s\n", nyq2.is_undersampled ? "YES (aliasing!)" : "NO");

    /* Compute aliased frequency of the 1200 Hz tone */
    double f_alias = dtsignal_aliased_frequency(1200.0, fs2);
    printf("  1200 Hz tone aliases to: %.1f Hz\n", f_alias);
    printf("  (appears as if it were a %.1f Hz signal below Nyquist=%.1f Hz)\n\n",
           f_alias, fs2/2.0);

    /* Reconstruction using sinc interpolation (Case 1, proper sampling) */
    printf("=== Reconstruction (sinc interpolation of properly sampled signal) ===\n");
    double Ts = 1.0 / fs1;
    dtsignal_real_t *recon = dtsignal_sinc_reconstruct(x1, Ts,
        0.0, 0.005, 101);  /* reconstruct first 5 ms at 100 points */
    printf("  Reconstructed %d points over [0, 5] ms\n", recon->length);
    printf("  First 10 reconstructed values:\n");
    for (int i = 0; i < 10; i++) {
        double t = i * 0.005 / 100.0;
        printf("    t=%.6f s: %.6f\n", t, recon->data[i]);
    }

    /* Quantization example */
    printf("\n=== Quantization Example ===\n");
    dtsignal_quantizer_t q8 = dtsignal_quantizer_init(8, 1.0);
    dtsignal_quantizer_t q12 = dtsignal_quantizer_init(12, 1.0);
    printf("  8-bit: step=%.6f, theoretical SQNR=%.1f dB\n",
           q8.delta, dtsignal_sqnr_theoretical(8));
    printf("  12-bit: step=%.6f, theoretical SQNR=%.1f dB\n",
           q12.delta, dtsignal_sqnr_theoretical(12));

    dtsignal_real_t *xq8 = dtsignal_quantize_uniform(x1, &q8);
    double sqnr8 = dtsignal_sqnr(x1, xq8);
    printf("  Actual 8-bit SQNR: %.1f dB\n", sqnr8);

    /* Cleanup */
    free(X1->data); free(X1);
    dtsignal_free_real(x1);
    dtsignal_free_real(recon);
    dtsignal_free_real(xq8);

    printf("\n=== Example Complete ===\n");
    return 0;
}
