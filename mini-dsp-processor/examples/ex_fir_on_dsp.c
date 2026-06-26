/**
 * @file ex_fir_on_dsp.c
 * @brief Example: FIR Filter Execution on DSP Processor
 *
 * Demonstrates FIR filter execution using DSP architectural features:
 * circular buffers, MAC unit, zero-overhead loops.
 *
 * L6: Canonical DSP problem ? FIR filtering with hardware-aware cycle counting
 * L7: Application ? Audio lowpass filtering example
 */
#include "dsp_processor_arch.h"
#include "dsp_instruction_set.h"
#include "dsp_addressing.h"
#include "dsp_pipeline.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void)
{
    printf("=== FIR Filter on DSP Processor ===\n\n");

    /* Select a DSP processor */
    const dsp_processor_spec_t *spec = dsp_get_spec(DSP_MODEL_TI_C5000);
    printf("Processor: %s at %.0f MHz\n", spec->name, spec->clock_mhz);
    printf("MAC throughput: %.1f MMACS\n\n", spec->mac.throughput_mmacs);

    /* Design a simple 64-tap lowpass FIR filter using the window method.
     * Coefficients: sinc function with Hamming window.
     * Cutoff = 0.25 * pi rad/sample (normalized) */
    size_t N = 64;
    double cutoff = 0.25 * M_PI;
    double *coeff = (double *)malloc(N * sizeof(double));
    if (!coeff) return 1;

    for (size_t n = 0; n < N; n++) {
        double alpha = (double)((int)n - (int)(N - 1) / 2);
        if (fabs(alpha) < 1e-10) {
            coeff[n] = cutoff / M_PI;
        } else {
            coeff[n] = sin(cutoff * alpha) / (M_PI * alpha);
        }
        /* Apply Hamming window */
        double w = 0.54 - 0.46 * cos(2.0 * M_PI * (double)n / (double)(N - 1));
        coeff[n] *= w;
    }

    printf("Designed %zu-tap lowpass FIR (cutoff = 0.25*pi rad/sample)\n", N);
    printf("Coefficients: [%.4f, %.4f, ..., %.4f]\n\n", coeff[0], coeff[1], coeff[N-1]);

    /* Compute theoretical cycle count for FIR on this DSP */
    uint64_t cycles_per_sample = dsp_fir_cycle_count(spec, N);
    printf("Theoretical cycles per FIR output: %llu\n",
           (unsigned long long)cycles_per_sample);

    /* Check real-time capability at 48 kHz */
    bool realtime_ok = dsp_meets_realtime(spec, cycles_per_sample, 48000.0);
    printf("Real-time at 48 kHz: %s\n\n", realtime_ok ? "YES" : "NO");

    /* Set up circular buffer for streaming input */
    dsp_circular_buffer_t *cbuf = dsp_cbuf_alloc(N + 128);
    if (!cbuf) { free(coeff); return 1; }

    /* Initialize DSP execution state */
    dsp_exec_state_t *state = dsp_exec_init(spec);
    if (!state) { dsp_cbuf_free(cbuf); free(coeff); return 1; }

    /* Simulate processing 1000 samples of a test signal:
     * 1 kHz tone + 8 kHz tone sampled at 48 kHz */
    double sample_rate = 48000.0;
    printf("Processing 1000 samples of test signal (1 kHz + 8 kHz at %.0f Hz)...\n",
           sample_rate);

    double output_sum = 0.0;
    size_t mac_count = 0;

    for (int n = 0; n < 1000; n++) {
        double t = (double)n / sample_rate;
        double input = 0.5 * sin(2.0 * M_PI * 1000.0 * t)
                     + 0.2 * sin(2.0 * M_PI * 8000.0 * t);
        /* Add some noise */
        input += 0.02 * ((double)rand() / (double)RAND_MAX - 0.5);

        /* Write to circular buffer */
        dsp_cbuf_write(cbuf, input);

        /* FIR filter: MAC-based computation */
        double output = dsp_cbuf_fir(coeff, N, cbuf);

        /* Track MAC operations (N multiplies + N adds = N MACs) */
        mac_count += N;

        /* Accumulate output for verification */
        if (n >= (int)N) {
            output_sum += output * output;
        }
    }

    /* Update cycle count based on MAC operations */
    /* Simulate loop overhead: setup + per-iteration cycles */
    uint64_t total_cycles = (uint64_t)1000 * cycles_per_sample;
    state->cycle_count = total_cycles;

    double rms_output = sqrt(output_sum / (1000.0 - (double)N));
    printf("Output RMS: %.4f\n", rms_output);
    printf("Total MAC operations: %zu\n", mac_count);
    printf("Total cycles: %llu\n", (unsigned long long)total_cycles);

    /* MAC utilization */
    double util = dsp_mac_utilization(spec, mac_count, total_cycles);
    printf("MAC utilization: %.1f%%\n", util * 100.0);

    /* Performance summary */
    printf("\n--- Performance Summary ---\n");
    printf("Filter order:       %zu taps\n", N);
    printf("Sample rate:        %.0f Hz\n", sample_rate);
    printf("Cycles per sample:  %llu\n", (unsigned long long)cycles_per_sample);
    printf("Throughput:         %.1f MMACS\n", spec->mac.throughput_mmacs);
    printf("Required MMACS:     %.1f\n", (double)mac_count / (1000.0 / sample_rate) / 1e6);

    dsp_exec_free(state);
    dsp_cbuf_free(cbuf);
    free(coeff);

    printf("\n=== FIR on DSP Simulation Complete ===\n");
    return 0;
}
