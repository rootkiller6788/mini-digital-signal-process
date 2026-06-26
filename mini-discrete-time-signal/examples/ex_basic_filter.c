/**
 * @file ex_basic_filter.c
 * @brief Example: Basic Digital Filtering ? Filter Structures and Analysis
 *
 * Demonstrates:
 * 1. Different filter structures (DF1, DF2, cascade)
 * 2. Frequency response analysis (magnitude, phase, group delay)
 * 3. Allpass, comb, and resonator filters
 * 4. Pole-zero analysis and stability assessment
 *
 * This is an L6 canonical problem: digital filter implementation and analysis.
 */
#include "dtsignal_filter.h"
#include "dtsignal_transform.h"
#include "dtsignal_sequence.h"
#include "dtsignal_dft.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void) {
    printf("=== Example: Digital Filter Structures and Analysis ===\n");
    printf("Reference: Oppenheim & Schafer, Ch. 6\n\n");

    /* Part 1: Second-order IIR filter ? compare DF1, DF2, Transposed DF2 */
    printf("--- Part 1: Filter Structure Comparison ---\n");
    dtsignal_filter_coeff_t iir_coeff;
    double b_iir[3] = {0.5, 0.2, -0.1};
    double a_iir[3] = {1.0, -1.2, 0.48};
    iir_coeff.b = b_iir; iir_coeff.a = a_iir; iir_coeff.nb = 3; iir_coeff.na = 3;

    /* Poles: roots of z^2 - 1.2z + 0.48 = 0 ? z = 0.6, 0.8 (stable) */
    printf("IIR Filter: H(z) = (0.5 + 0.2z^{-1} - 0.1z^{-2}) / (1 - 1.2z^{-1} + 0.48z^{-2})\n");
    printf("Expected poles: 0.6, 0.8 (both inside unit circle ? STABLE)\n\n");

    /* Impulse response */
    dtsignal_real_t *h_iir = dtsignal_impulse_response(&iir_coeff, 20);
    printf("Impulse response (first 10 samples):\n");
    for (int n = 0; n < 10; n++) {
        printf("  h[%d] = %+.4f\n", n, h_iir->data[n]);
    }

    /* Frequency response */
    printf("\nFrequency response (DC to Nyquist):\n");
    dtsignal_dtft_point_t *freqz = dtsignal_freqz(&iir_coeff, 0.0, M_PI, 21);
    printf("  omega(rad)  |  mag(dB)  |  phase(deg)\n");
    printf("  ------------+------------+-------------\n");
    for (int k = 0; k < 21; k += 2) {
        printf("  %10.4f  |  %+8.2f  |  %+8.2f\n",
               freqz[k].omega, freqz[k].magnitude_db,
               freqz[k].phase * 180.0 / M_PI);
    }
    free(freqz);

    /* Group delay at DC */
    double gd_dc = dtsignal_group_delay(&iir_coeff, 0.0);
    printf("\nGroup delay at DC: %.3f samples\n", gd_dc);

    /* Stability check */
    dtsignal_pole_zero_t *pz = dtsignal_pole_zero_analysis(&iir_coeff);
    if (pz) {
        printf("Poles: ");
        for (int i = 0; i < pz->npoles; i++) {
            printf("%.4f%+.4fj (|z|=%.4f) ",
                   creal(pz->poles[i]), cimag(pz->poles[i]),
                   cabs(pz->poles[i]));
        }
        printf("\nZeros: ");
        for (int i = 0; i < pz->nzeros; i++) {
            printf("%.4f%+.4fj ", creal(pz->zeros[i]), cimag(pz->zeros[i]));
        }
        printf("\nStable: %s\n", dtsignal_is_stable_from_poles(pz) ? "YES" : "NO");
        free(pz->poles); free(pz->zeros); free(pz);
    }

    /* Part 2: Allpass Filter */
    printf("\n--- Part 2: First-Order Allpass Filter (a = 0.7) ---\n");
    dtsignal_real_t *ap_in = dtsignal_create_real(100);
    for (int n = 0; n < 100; n++) {
        ap_in->data[n] = sin(2.0 * M_PI * 0.05 * n);
    }
    dtsignal_real_t *ap_out = dtsignal_filter_allpass(0.7, ap_in);
    double energy_in = dtsignal_energy(ap_in);
    double energy_out = dtsignal_energy(ap_out);
    printf("Energy in: %.6f, Energy out: %.6f\n", energy_in, energy_out);
    printf("Energy ratio: %.6f (should be ~1.0 for allpass)\n",
           energy_out / energy_in);

    dtsignal_free_real(ap_in); dtsignal_free_real(ap_out);

    /* Part 3: Comb Filter */
    printf("\n--- Part 3: Feedforward Comb Filter (D=8, g=-1) ---\n");
    dtsignal_real_t *comb_in = dtsignal_create_real(80);
    for (int n = 0; n < 80; n++) {
        double t = (double)n;
        comb_in->data[n] = sin(2.0 * M_PI * 0.02 * t) + 0.3 * sin(2.0 * M_PI * 0.15 * t);
    }
    dtsignal_real_t *comb_out = dtsignal_filter_comb(comb_in, 8, -1.0, false);
    printf("Input energy: %.4f\n", dtsignal_energy(comb_in));
    printf("Output energy: %.4f\n", dtsignal_energy(comb_out));
    printf("(Notches at (2k+1)*fs/(2*8) ? energy reduction expected)\n");

    dtsignal_free_real(comb_in); dtsignal_free_real(comb_out);

    /* Part 4: Digital Resonator */
    printf("\n--- Part 4: Digital Resonator (omega0=0.3*pi, r=0.95) ---\n");
    dtsignal_real_t *res_in = dtsignal_create_real(200);
    res_in->data[0] = 1.0;  /* impulse excitation */
    dtsignal_real_t *res_out = dtsignal_filter_resonator(res_in, 0.3*M_PI, 0.95);
    printf("Resonator output (impulse response, first 20 samples):\n");
    for (int n = 0; n < 20; n++) {
        printf("  y[%d] = %+.4f\n", n, res_out->data[n]);
    }

    /* DFT of resonator output to find resonant frequency */
    dtsignal_dft_result_t *Xres = dtsignal_dft_direct(res_out, 200);
    int peaks[5];
    int npeaks = dtsignal_find_spectral_peaks(Xres, 0.01, peaks, 5);
    printf("\nResonant frequency peak(s):\n");
    for (int i = 0; i < npeaks && i < 5; i++) {
        double f_bin = (double)peaks[i] / 200.0;  /* digital frequency */
        printf("  Bin %d: omega = %.4f*pi rad/sample (expected: 0.3*pi)\n",
               peaks[i], f_bin);
    }

    free(Xres->data); free(Xres);
    dtsignal_free_real(res_in); dtsignal_free_real(res_out);

    /* Cleanup */
    dtsignal_free_real(h_iir);

    printf("\n=== Example Complete ===\n");
    return 0;
}
