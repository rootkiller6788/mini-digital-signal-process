/**
 * @file ex_real_time_filter.c
 * @brief Example: Real-Time Filtering with Pipeline Simulation
 *
 * Demonstrates the end-to-end real-time DSP processing chain:
 * DMA -> circular buffer -> FIR filter -> pipeline execution -> output.
 *
 * L6: Canonical DSP problem ? real-time streaming filter
 * L7: Application ? Real-time audio DSP for hearing aid / noise cancellation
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
    printf("=== Real-Time DSP Filtering Pipeline Simulation ===\n\n");

    /* Processor selection for real-time audio */
    const dsp_processor_spec_t *spec = dsp_get_spec(DSP_MODEL_ADI_BLACKFIN);
    printf("Processor: %s\n", spec->name);
    printf("Architecture: ");
    switch (spec->arch) {
        case ARCH_HARVARD:          printf("Harvard\n"); break;
        case ARCH_MODIFIED_HARVARD: printf("Modified Harvard\n"); break;
        case ARCH_SUPER_HARVARD:    printf("Super Harvard\n"); break;
        case ARCH_VLIW:             printf("VLIW\n"); break;
        default:                    printf("Other\n"); break;
    }
    printf("Clock: %.0f MHz, Word: %zu-bit, MAC: %.0f MMACS\n\n",
           spec->clock_mhz, spec->word_size, spec->mac.throughput_mmacs);

    /* Audio processing parameters */
    const double sample_rate = 48000.0;
    const size_t block_size = 128;   /* DMA block size */
    const size_t filter_order = 64;  /* FIR filter taps */
    const size_t num_blocks = 50;    /* Process 50 blocks (~133 ms) */

    printf("Audio Processing Parameters:\n");
    printf("  Sample rate:    %.0f Hz\n", sample_rate);
    printf("  Block size:     %zu samples (%.2f ms)\n",
           block_size, 1000.0 * (double)block_size / sample_rate);
    printf("  Filter order:   %zu taps\n", filter_order);
    printf("  Total duration: %.1f ms\n\n",
           1000.0 * (double)(block_size * num_blocks) / sample_rate);

    /* Allocate resources */
    dsp_circular_buffer_t *input_buf = dsp_cbuf_alloc(
        dsp_fir_buffer_size(filter_order, block_size));
    dsp_exec_state_t *state = dsp_exec_init(spec);
    dsp_pipeline_t *pipeline = dsp_pipeline_alloc(spec->pipe.num_stages, state);

    if (!input_buf || !state || !pipeline) {
        printf("ERROR: allocation failed\n");
        return 1;
    }

    /* Design a bandpass FIR filter (audio processing) */
    double *coeff = (double *)malloc(filter_order * sizeof(double));
    if (!coeff) return 1;

    /* Bandpass 300-3400 Hz (voice band) at 48 kHz */
    double f_low = 300.0 / sample_rate * 2.0 * M_PI;
    double f_high = 3400.0 / sample_rate * 2.0 * M_PI;

    for (size_t n = 0; n < filter_order; n++) {
        double alpha = (double)((int)n - (int)(filter_order - 1) / 2);
        if (fabs(alpha) < 1e-10) {
            coeff[n] = (f_high - f_low) / M_PI;
        } else {
            coeff[n] = (sin(f_high * alpha) - sin(f_low * alpha)) / (M_PI * alpha);
        }
        /* Kaiser window, beta = 5 (good side-lobe suppression) */
        double ratio = 2.0 * (double)n / (double)(filter_order - 1) - 1.0;
        double beta = 5.0;
        /* Simplified Kaiser: I0 approximated with polynomial */
        double i0_approx = 1.0 + (beta*beta/4.0) * (1.0 + (beta*beta/36.0));
        double i0_scaled = 1.0 + (beta*beta*ratio*ratio/4.0);
        double w = i0_scaled / i0_approx;
        coeff[n] *= w;
    }

    printf("Filter: Voice-band bandpass (300-3400 Hz)\n\n");

    /* Generate FIR loop instruction sequence */
    dsp_instruction_t fir_insts[200];
    size_t num_insts = dsp_generate_fir_loop(fir_insts, 200, filter_order);
    printf("FIR loop: %zu instructions\n", num_insts);

    /* Analyze hazards */
    size_t hazards = 0;
    size_t stalls = dsp_analyze_hazards(fir_insts, num_insts, &hazards);
    printf("Hazards detected: %zu, Stall cycles: %zu\n", hazards, stalls);

    /* CPI analysis */
    double cpi = dsp_compute_cpi(spec, fir_insts, num_insts);
    printf("Estimated CPI: %.2f\n", cpi);

    /* MIPS estimation */
    double mips = dsp_estimate_mips(spec, cpi);
    printf("Effective MIPS: %.0f\n\n", mips);

    /* Pipeline utilization (software pipelining) */
    size_t mii = dsp_software_pipeline_mii(pipeline, fir_insts, num_insts);
    printf("Minimum Iteration Interval (MII): %zu cycles\n", mii);
    printf("Pipeline efficiency: ~%.0f%% (filter: %zu/%zu cycles used per iteration)\n\n",
           100.0 / (double)mii, (size_t)1, mii);

    /* Real-time analysis */
    uint64_t cycles_per_block = dsp_fir_cycle_count(spec, filter_order)
                                * block_size + stalls;
    bool realtime = dsp_meets_realtime(spec, cycles_per_block / block_size, sample_rate);
    printf("Real-time constraint: %s\n", realtime ? "SATISFIED" : "VIOLATED");
    printf("  Cycles per sample: %llu\n",
           (unsigned long long)(cycles_per_block / block_size));
    printf("  Time budget: %.3f us\n", 1e6 / sample_rate);
    printf("  Actual time:  %.3f us\n\n",
           1e6 * (double)(cycles_per_block / block_size) / (spec->clock_mhz * 1e6));

    /* Simulate real-time processing */
    printf("Simulating %zu blocks of real-time processing...\n", num_blocks);

    double total_output_power = 0.0;
    size_t total_mac = 0;

    for (size_t block = 0; block < num_blocks; block++) {
        /* DMA would fill input_buf here (simulated) */
        for (size_t i = 0; i < block_size; i++) {
            double t = (double)(block * block_size + i) / sample_rate;
            /* Test signal: 1 kHz tone + white noise */
            double signal = sin(2.0 * M_PI * 1000.0 * t);
            double noise = 0.1 * ((double)rand() / (double)RAND_MAX - 0.5);
            dsp_cbuf_write(input_buf, signal + noise);
        }

        /* FIR filtering loop */
        for (size_t i = 0; i < block_size; i++) {
            double output = dsp_cbuf_fir(coeff, filter_order, input_buf);
            total_output_power += output * output;
        }

        total_mac += block_size * filter_order;

        /* Inject FIR instructions into pipeline each block */
        dsp_pipeline_flush(pipeline);
        for (size_t i = 0; i < num_insts; i++) {
            dsp_pipeline_inject(pipeline, &fir_insts[i],
                                (uint32_t)(0x1000 + i));
        }
        /* Advance pipeline to drain */
        for (size_t i = 0; i < pipeline->num_stages + num_insts; i++) {
            dsp_pipeline_advance(pipeline);
        }
    }

    /* Results */
    double rms_output = sqrt(total_output_power /
                              (double)(block_size * num_blocks));
    printf("\n=== Results ===\n");
    printf("Output RMS level:       %.4f\n", rms_output);
    printf("Total MAC operations:   %zu\n", total_mac);
    printf("Pipeline cycles:        %llu\n",
           (unsigned long long)pipeline->total_cycles);
    printf("Pipeline stalls:        %zu\n", pipeline->stall_count);
    printf("Pipeline flushes:       %zu\n", pipeline->flush_count);

    double ipc = dsp_pipeline_ipc(pipeline,
        num_insts * num_blocks);
    printf("Pipeline IPC:           %.3f\n", ipc);

    double efficiency = dsp_pipeline_efficiency(pipeline,
        (double)spec->pipe.issue_width);
    printf("Pipeline efficiency:    %.1f%%\n", efficiency * 100.0);
    printf("Stall rate:             %.3f\n",
           dsp_pipeline_stall_rate(pipeline, num_insts * num_blocks));

    /* Throughput */
    double mac_util = dsp_mac_utilization(spec, total_mac,
                                           pipeline->total_cycles);
    printf("MAC utilization:        %.1f%%\n", mac_util * 100.0);

    /* Cleanup */
    free(coeff);
    dsp_pipeline_free(pipeline);
    dsp_exec_free(state);
    dsp_cbuf_free(input_buf);

    printf("\n=== Real-Time DSP Simulation Complete ===\n");
    return 0;
}
