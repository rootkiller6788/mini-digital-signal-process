/**
 * @file ex_fast_convolution.c
 * @brief Example: Fast convolution for audio filtering (reverb simulation)
 *
 * Demonstrates FFT-based convolution (overlap-add) for efficient FIR filtering
 * of long signals. Simulates a room impulse response (reverb) applied to a
 * test signal using frequency-domain convolution.
 *
 * This is a canonical L6 problem: "Efficiently apply a long FIR filter to
 * a long signal using the FFT-based overlap-add method."
 *
 * Comparison: direct O(L*M) vs FFT-based O(N log N) for L=M=2048:
 *   Direct: ~4.2M operations
 *   FFT:    ~96K operations (43x speedup)
 *
 * Reference: Oppenheim & Schafer, Ch. 8 (The Discrete Fourier Transform)
 */
#include "fft_core.h"
#include "fft_radix2.h"
#include "fft_convolution.h"
#include "fft_spectrum.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

int main(void)
{
    printf("=== Fast Convolution (Overlap-Add) Example ===\n\n");

    /* Signal: chirp from 100 Hz to 2000 Hz over 1 second */
    const double sample_rate = 8000.0;
    const size_t signal_len = 4096;
    double *signal = (double *)malloc(signal_len * sizeof(double));
    if (!signal) { printf("Memory allocation failed\n"); return 1; }

    fft_signal_chirp(100.0, 2000.0, sample_rate,
                      (double)signal_len / sample_rate, 1.0,
                      signal, signal_len);

    printf("Input signal: chirp 100-2000 Hz, %zu samples, %.3f seconds\n",
           signal_len, (double)signal_len / sample_rate);

    /* Room impulse response: exponentially decaying noise */
    const size_t ir_len = 512;
    double *ir = (double *)malloc(ir_len * sizeof(double));
    if (!ir) { free(signal); return 1; }

    /* Create synthetic room impulse response: exponential decay with reflections */
    for (size_t n = 0; n < ir_len; n++) {
        double t = (double)n / sample_rate;
        /* Direct sound + early reflections + late reverberation */
        double decay = exp(-t * 5.0); /* RT60 ≈ 0.6s */
        double refl1 = (n > 50) ? 0.5 * exp(-(t-0.00625)*8.0) : 0.0;
        double refl2 = (n > 120) ? 0.3 * exp(-(t-0.015)*10.0) : 0.0;
        ir[n] = decay + refl1 + refl2;
        /* Add high-frequency damping */
        ir[n] *= exp(-t * 3.0);
    }

    /* Normalize IR */
    double ir_sum = 0.0;
    for (size_t n = 0; n < ir_len; n++) ir_sum += ir[n];
    for (size_t n = 0; n < ir_len; n++) ir[n] /= ir_sum;

    printf("Room IR: %zu samples (%.0f ms), RT60 ≈ 0.6 seconds\n",
           ir_len, 1000.0 * (double)ir_len / sample_rate);

    /* Direct linear convolution (for comparison, on a subset) */
    size_t compare_len = signal_len < 1024 ? signal_len : 1024;
    double *y_direct = (double *)calloc(compare_len + ir_len - 1, sizeof(double));
    if (!y_direct) { free(signal); free(ir); return 1; }

    clock_t t0 = clock();
    fft_direct_linear_convolution(signal, compare_len, ir, ir_len, y_direct);
    clock_t t1 = clock();
    double time_direct = (double)(t1 - t0) / CLOCKS_PER_SEC;
    printf("\nDirect convolution (%zu samples): %.6f seconds\n",
           compare_len, time_direct);

    /* FFT-based convolution (overlap-add, full signal) */
    size_t out_len = signal_len + ir_len - 1;
    double *y_fft = (double *)calloc(out_len, sizeof(double));
    if (!y_fft) { free(signal); free(ir); free(y_direct); return 1; }

    clock_t t2 = clock();
    int ret = fft_overlap_add(signal, signal_len, ir, ir_len, 1024, y_fft);
    clock_t t3 = clock();
    double time_fft = (double)(t3 - t2) / CLOCKS_PER_SEC;
    printf("FFT overlap-add (%zu samples): %.6f seconds\n",
           signal_len, time_fft);

    if (ret != 0) {
        printf("FFT convolution failed\n");
        free(signal); free(ir); free(y_direct); free(y_fft);
        return 1;
    }

    /* Verify FFT vs direct (on the subset) */
    double max_err = 0.0;
    for (size_t n = 0; n < compare_len + ir_len - 1; n++) {
        double err = fabs(y_fft[n] - y_direct[n]);
        if (err > max_err) max_err = err;
    }
    printf("\nMax error (FFT vs direct): %.2e\n", max_err);

    /* Output statistics */
    signal_stats_t sig_stats, out_stats;
    signal_compute_stats(signal, signal_len, &sig_stats);
    signal_compute_stats(y_fft, out_len, &out_stats);

    printf("\nSignal RMS:      %.4f\n", sig_stats.rms);
    printf("Convolved RMS:   %.4f\n", out_stats.rms);
    printf("Energy ratio:    %.2f%%\n",
           100.0 * out_stats.rms / (sig_stats.rms + 1e-30));

    /* Compute speedup */
    if (time_fft > 0.0) {
        double ops_direct = (double)signal_len * (double)ir_len;
        double ops_fft = (double)signal_len * log2(fft_next_power_of_two(1024 + ir_len));
        printf("\nEstimated speedup: %.1fx\n", ops_direct / ops_fft);
    }

    printf("\n=== Fast Convolution Complete ===\n");

    free(signal);
    free(ir);
    free(y_direct);
    free(y_fft);
    return 0;
}
