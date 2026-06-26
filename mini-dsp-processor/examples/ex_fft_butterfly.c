/**
 * @file ex_fft_butterfly.c
 * @brief Example: FFT Butterfly Addressing on DSP
 *
 * Demonstrates bit-reversed addressing for in-place FFT computation.
 * The AGU bit-reverse feature is essential for real-time FFT on DSPs.
 *
 * L6: Canonical DSP problem ? FFT butterfly with bit-reversed addressing
 * L7: Application ? Spectrum analysis (GPS/radar signal processing)
 */
#include "dsp_addressing.h"
#include "dsp_processor_arch.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/**
 * Simple radix-2 DIT FFT with pre-computed bit-reversal table
 */
static void fft_radix2(double *real, double *imag, size_t N, const size_t *bitrev)
{
    if (!real || !imag || !bitrev || N < 2) return;

    /* Step 1: Bit-reverse permutation */
    for (size_t i = 0; i < N; i++) {
        size_t j = bitrev[i];
        if (i < j) {
            double tr = real[i], ti = imag[i];
            real[i] = real[j]; imag[i] = imag[j];
            real[j] = tr;      imag[j] = ti;
        }
    }

    /* Step 2: Butterfly stages */
    for (size_t stage = 1; stage < N; stage <<= 1) {
        size_t step = stage << 1;
        double angle = -M_PI / (double)stage;

        for (size_t group = 0; group < N; group += step) {
            for (size_t pair = 0; pair < stage; pair++) {
                size_t idx = group + pair;
                size_t idx2 = idx + stage;

                double w_real = cos(angle * (double)pair);
                double w_imag = sin(angle * (double)pair);

                double tr = w_real * real[idx2] - w_imag * imag[idx2];
                double ti = w_real * imag[idx2] + w_imag * real[idx2];

                real[idx2] = real[idx] - tr;
                imag[idx2] = imag[idx] - ti;
                real[idx]  = real[idx] + tr;
                imag[idx]  = imag[idx] + ti;
            }
        }
    }
}

int main(void)
{
    printf("=== FFT Butterfly Addressing on DSP ===\n\n");

    /* FFT size (must be power of 2) */
    const size_t N = 16;
    const size_t bits = 4;  /* log2(16) */

    printf("FFT size: %zu points (2^%zu)\n\n", N, bits);

    /* Generate bit-reversed index table (AGU hardware equivalent) */
    size_t *bitrev_table = dsp_bit_reverse_table(bits);
    if (!bitrev_table) return 1;

    printf("Bit-Reversed Index Table (AGU-generated):\n");
    printf("  Natural -> Bit-Reversed\n");
    for (size_t i = 0; i < N; i++) {
        printf("  %4zu -> %4zu\n", i, bitrev_table[i]);
    }
    printf("\n");

    /* Test signal: 2 sinusoids at bin 1 and bin 3 */
    double *real = (double *)malloc(N * sizeof(double));
    double *imag = (double *)calloc(N, sizeof(double));
    if (!real || !imag) { free(bitrev_table); free(real); free(imag); return 1; }

    printf("Test signal: sin(2*pi*1*n/N) + 0.5*sin(2*pi*3*n/N)\n\n");
    for (size_t n = 0; n < N; n++) {
        real[n] = sin(2.0 * M_PI * 1.0 * (double)n / (double)N)
                + 0.5 * sin(2.0 * M_PI * 3.0 * (double)n / (double)N);
    }

    printf("Input samples:\n  ");
    for (size_t i = 0; i < N; i++) printf("%7.3f ", real[i]);
    printf("\n\n");

    /* Apply bit-reverse permutation (AGU reordering) */
    printf("After bit-reverse permutation (in-place, O(N), 0 extra cycles with AGU):\n  ");
    double *permuted = (double *)malloc(N * sizeof(double));
    memcpy(permuted, real, N * sizeof(double));
    dsp_bit_reverse_permute(permuted, N);
    for (size_t i = 0; i < N; i++) printf("%7.3f ", permuted[i]);
    printf("\n\n");

    /* Compute FFT using pre-computed bitrev table */
    fft_radix2(real, imag, N, bitrev_table);

    /* Compute magnitude spectrum */
    printf("FFT Magnitude Spectrum:\n");
    printf("  Bin | Magnitude\n");
    printf("  ----+----------\n");
    for (size_t k = 0; k < N / 2; k++) {
        double mag = sqrt(real[k] * real[k] + imag[k] * imag[k]);
        printf("  %3zu | %8.4f %s\n", k, mag,
               (k == 1 || k == 3) ? "<-- signal component" : "");
    }
    printf("\n");

    /* AGU performance analysis */
    printf("--- AGU Bit-Reverse Performance ---\n");
    /* With hardware AGU bit-reverse: O(1) per access (parallel with ALU)
     * Without: requires software bit-reversal or table lookup */
    printf("Bit-reverse table size: %zu entries (%zu bytes)\n",
           N, N * sizeof(size_t));
    printf("Hardware AGU: 0 extra cycles per bit-reversed access\n");
    printf("Software:     1 table lookup or ~%zu cycles per reverse\n", bits);

    /* DSP processor selection for FFT */
    printf("\n--- DSP Processor for Real-Time FFT ---\n");
    const dsp_processor_spec_t *spec = dsp_get_spec(DSP_MODEL_ADI_SHARC);
    printf("Recommended processor: %s\n", spec->name);
    printf("Clock: %.0f MHz, Dual-MAC: %s\n",
           spec->clock_mhz, spec->mac.has_dual_mac ? "Yes" : "No");

    /* FFT cycle count estimate: N*log2(N) butterflies * ~10 cycles each */
    size_t fft_cycles = (size_t)(N * bits * 10);
    bool realtime = dsp_meets_realtime(spec, fft_cycles, 48000.0);
    printf("%zu-point FFT estimate: ~%zu cycles, Real-time at 48 kHz: %s\n",
           N, fft_cycles, realtime ? "YES" : "NO");

    free(real);
    free(imag);
    free(permuted);
    free(bitrev_table);

    printf("\n=== FFT Addressing Example Complete ===\n");
    return 0;
}
