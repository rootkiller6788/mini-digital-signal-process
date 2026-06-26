/**
 * @file    example_filterbank_demo.c
 * @brief   Example: QMF Filter Bank — Subband Analysis/Synthesis
 *
 * Demonstrates two-channel QMF analysis and synthesis, verifies
 * near-perfect reconstruction, and shows octave-band tree decomposition.
 *
 * Usage: ./example_filterbank_demo
 * Output: PR quality (SNR), subband energy distribution, reconstruction error.
 */

#include "multirate_core.h"
#include "multirate_filterbank.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void)
{
    printf("=== QMF Filter Bank: Subband Analysis/Synthesis ===\n\n");

    /* Design QMF bank */
    uint32_t filter_len = 64;
    double stopband_db = 80.0;
    printf("Designing QMF bank: %u taps, %.0f dB stopband\n",
           filter_len, stopband_db);

    two_channel_fb_t fb = qmf_bank_design(filter_len, stopband_db);
    printf("  Filter length: %u\n", fb.filter_len);
    printf("  H0 passband:   %.4f (normalized)\n", fb.h0_passband);
    printf("  H0 stopband:   %.4f (normalized)\n", fb.h0_stopband);

    /* Generate test signal: two tones */
    printf("\nGenerating test signal: 100 Hz + 1500 Hz tones...\n");
    size_t N = 512;
    double fs = 8000.0;  /* 8 kHz sample rate */
    double *x = (double*)malloc(N * sizeof(double));
    for (size_t i = 0; i < N; i++) {
        double t = (double)i / fs;
        x[i] = sin(2.0 * M_PI * 100.0 * t)   /* Low freq: 100 Hz */
             + 0.5 * sin(2.0 * M_PI * 1500.0 * t);  /* High freq: 1500 Hz */
    }

    /* Analysis: decompose into subbands */
    printf("\n--- Analysis (Decomposition) ---\n");
    double *v0 = (double*)calloc(N/2 + 10, sizeof(double));
    double *v1 = (double*)calloc(N/2 + 10, sizeof(double));
    size_t sb_len;
    qmf_analysis(&fb, x, N, v0, v1, &sb_len);

    printf("  Input samples:  %zu\n", N);
    printf("  Subband length: %zu each (decimated by 2)\n", sb_len);

    /* Compute energy per subband */
    double e_v0 = 0.0, e_v1 = 0.0;
    for (size_t i = 0; i < sb_len; i++) {
        e_v0 += v0[i] * v0[i];
        e_v1 += v1[i] * v1[i];
    }
    printf("  Low subband energy:  %.6f\n", e_v0);
    printf("  High subband energy: %.6f\n", e_v1);
    printf("  Energy ratio (low/total): %.2f%%\n",
           100.0 * e_v0 / (e_v0 + e_v1 + 1e-20));

    /* Synthesis: reconstruct */
    printf("\n--- Synthesis (Reconstruction) ---\n");
    double *y = (double*)calloc(N + filter_len + 10, sizeof(double));
    size_t y_len;
    qmf_synthesis(&fb, v0, v1, sb_len, y, &y_len);

    printf("  Reconstructed samples: %zu\n", y_len);

    /* Measure reconstruction error */
    double max_err = 0.0;
    double mse = 0.0;
    size_t offset = filter_len / 2;  /* Account for filter delay */
    for (size_t i = 0; i < N - offset && i + offset < y_len; i++) {
        double err = fabs(x[i] - y[i + offset]);
        if (err > max_err) max_err = err;
        mse += err * err;
    }
    mse /= (double)(N - offset);

    printf("  Max absolute error: %.6e\n", max_err);
    printf("  MSE: %.6e\n", mse);

    /* Perfect reconstruction quality */
    double snr = qmf_pr_quality(&fb, x, N);
    printf("  PR SNR: %.2f dB\n", snr);
    printf("  (QMF near-PR, >40 dB is good, >80 dB is excellent)\n");

    /* Octave-band tree decomposition (2 levels -> 3 bands) */
    printf("\n--- Tree-Structured Decomposition (2 levels) ---\n");
    double **tree_subbands = (double**)malloc(3 * sizeof(double*));
    for (int i = 0; i < 3; i++)
        tree_subbands[i] = (double*)calloc(N/2 + 10, sizeof(double));
    size_t tree_lens[3];

    tree_structured_decompose(&fb, x, N, 2, tree_subbands, tree_lens);
    for (int i = 0; i < 3; i++) {
        printf("  Band %d: %zu samples (%.1f - %.1f Hz)\n",
               i, tree_lens[i],
               (i == 0) ? 0.0 : fs / pow(2.0, (double)(4-i)),
               fs / pow(2.0, (double)(3-i)));
    }

    /* Reconstruct from tree */
    double *tree_y = (double*)calloc(N + filter_len * 4, sizeof(double));
    size_t tree_y_len;
    tree_structured_reconstruct(&fb, tree_subbands, tree_lens, 2,
                                 tree_y, &tree_y_len);
    printf("  Tree reconstruction samples: %zu\n", tree_y_len);

    printf("\nFilter bank demo complete.\n");

    free(x); free(y); free(tree_y);
    free(v0); free(v1);
    for (int i = 0; i < 3; i++) free(tree_subbands[i]);
    free(tree_subbands);
    two_channel_fb_free(&fb);

    return 0;
}