/**
 * @file ex_convolution_demo.c
 * @brief Example: Convolution, Correlation, and System Identification
 *
 * Demonstrates:
 * 1. Linear convolution as the fundamental LTI system operation
 * 2. Auto-correlation for period detection
 * 3. Deconvolution for system identification
 * 4. Overlap-add for efficient long convolution
 *
 * This is an L6 canonical problem: LTI system analysis via convolution.
 */
#include "dtsignal_convolution.h"
#include "dtsignal_sequence.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void) {
    printf("=== Example: Convolution, Correlation, and System Identification ===\n");
    printf("Reference: Oppenheim & Schafer, Ch. 2\n\n");

    /* Part 1: Linear Convolution ? Moving Average Filter */
    printf("--- Part 1: Moving Average via Convolution ---\n");
    int Nx = 50, Nh = 5;
    dtsignal_real_t *x = dtsignal_create_real(Nx);
    dtsignal_real_t *h = dtsignal_create_real(Nh);

    /* Input: noisy sinusoid */
    for (int n = 0; n < Nx; n++) {
        double clean = sin(2.0 * M_PI * 0.05 * n);
        double noise = 0.3 * ((double)rand() / RAND_MAX - 0.5);
        x->data[n] = clean + noise;
    }

    /* Impulse response: 5-point moving average */
    for (int n = 0; n < Nh; n++) {
        h->data[n] = 1.0 / (double)Nh;
    }

    dtsignal_conv_result_t *y = dtsignal_conv_linear(x, h);
    printf("Input length: %d, Filter length: %d, Output length: %d\n",
           Nx, Nh, y->length);
    printf("First 10 output samples (smoothed):\n");
    for (int n = 0; n < 10 && n < y->length; n++) {
        printf("  y[%d] = %.4f\n", n, y->data[n]);
    }

    /* Part 2: Verify commutativity */
    printf("\n--- Part 2: Convolution Commutativity ---\n");
    double comm_err = dtsignal_verify_convolution_commutative(x, h);
    printf("Max error (x*h vs h*x): %.2e %s\n", comm_err,
           comm_err < 1e-12 ? "(PASS)" : "(FAIL)");

    /* Part 3: Verify Convolution Theorem */
    printf("\n--- Part 3: Convolution Theorem Verification ---\n");
    double theorem_err = dtsignal_verify_convolution_theorem(x, h);
    printf("Max error DTFT{x*h} vs DTFT{x}*DTFT{h}: %.2e %s\n",
           theorem_err, theorem_err < 0.01 ? "(PASS)" : "(FAIL)");

    /* Part 4: Auto-correlation for Period Detection */
    printf("\n--- Part 4: Period Detection via Auto-correlation ---\n");
    int N_periodic = 60;
    dtsignal_real_t *periodic = dtsignal_create_real(N_periodic);
    for (int n = 0; n < N_periodic; n++) {
        periodic->data[n] = sin(2.0 * M_PI * n / 10.0);  /* period = 10 */
    }

    dtsignal_real_t *rxx = dtsignal_auto_correlation(periodic, 20);
    printf("Auto-correlation of periodic signal (period=10):\n");
    int center = 20;
    for (int lag = 0; lag <= 20; lag += 5) {
        printf("  rxx[%+d] = %.4f\n", lag, rxx->data[center + lag]);
    }

    int detected_period = dtsignal_detect_period(periodic, 0.95);
    printf("Detected period: %d (expected: 10)\n", detected_period);

    /* Part 5: Overlap-add vs Direct Convolution ? Long Sequence */
    printf("\n--- Part 5: Overlap-Add for Long Sequences ---\n");
    int N_long = 500;
    dtsignal_real_t *x_long = dtsignal_create_real(N_long);
    for (int n = 0; n < N_long; n++) {
        x_long->data[n] = sin(2.0 * M_PI * 0.01 * n) + 0.2 * sin(2.0 * M_PI * 0.05 * n);
    }

    dtsignal_conv_result_t *y_dir = dtsignal_conv_linear(x_long, h);
    dtsignal_conv_result_t *y_ola = dtsignal_conv_overlap_add(x_long, h, 128);

    double max_diff = 0.0;
    for (int n = 0; n < y_dir->length; n++) {
        double diff = fabs(y_dir->data[n] - y_ola->data[n]);
        if (diff > max_diff) max_diff = diff;
    }
    printf("Overlap-add (L=128) vs direct: max error = %.2e\n", max_diff);

    /* Part 6: Deconvolution (Channel Equalization) */
    printf("\n--- Part 6: Deconvolution (Inverse Filtering) ---\n");
    dtsignal_real_t *x_est = dtsignal_deconvolution(
        &(dtsignal_real_t){y->data, y->length}, h, 0.01);
    if (x_est) {
        printf("Deconvolution: estimated first 5 input samples:\n");
        for (int n = 0; n < 5 && n < x_est->length; n++) {
            printf("  x_est[%d] = %.4f (true: %.4f)\n",
                   n, x_est->data[n], x->data[n]);
        }
        dtsignal_free_real(x_est);
    }

    /* Cleanup */
    free(y->data); free(y);
    free(y_dir->data); free(y_dir);
    free(y_ola->data); free(y_ola);
    dtsignal_free_real(x); dtsignal_free_real(h);
    dtsignal_free_real(periodic); dtsignal_free_real(rxx);
    dtsignal_free_real(x_long);

    printf("\n=== Example Complete ===\n");
    return 0;
}
