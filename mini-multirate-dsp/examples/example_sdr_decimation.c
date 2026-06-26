/**
 * @file    example_sdr_decimation.c
 * @brief   Example: Software-Defined Radio Decimation Chain
 *
 * Simulates an SDR receive path: ADC at 100 MSPS decimated to 100 kSPS
 * baseband using a CIC + compensation + half-band cascade.
 *
 * Usage: ./example_sdr_decimation
 * Output: Stage-by-stage rates and computational savings analysis.
 */

#include "multirate_core.h"
#include "multirate_filters.h"
#include "multirate_applications.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void)
{
    printf("=== SDR Decimation Chain: 100 MHz -> 100 kHz ===\n\n");

    double adc_rate = 100e6;       /* 100 MSPS ADC */
    double bw = 40e3;              /* 40 kHz channel bandwidth */
    double final_rate = 100e3;     /* 100 kSPS baseband output */
    uint32_t total_decim = (uint32_t)(adc_rate / final_rate);  /* 1000 */

    printf("ADC rate:        %.1f MSPS\n", adc_rate / 1e6);
    printf("Channel BW:      %.1f kHz\n", bw / 1e3);
    printf("Baseband rate:   %.1f kSPS\n", final_rate / 1e3);
    printf("Total decimation: %ux\n\n", total_decim);

    /* Design the chain */
    printf("Designing multistage decimation chain...\n");
    sdr_decimation_chain_t chain = sdr_decimation_chain_design(
        adc_rate, bw, final_rate);

    printf("  CIC stages:     %u\n", chain.cic_cfg.N);
    printf("  CIC decimation: %ux (%.1f MHz -> %.2f MHz)\n",
           chain.cic_decim,
           adc_rate / 1e6,
           adc_rate / (double)chain.cic_decim / 1e6);
    printf("  Compensation filter: %u taps\n", chain.comp_len);
    printf("  Half-band stages: %u\n", chain.num_hb_stages);
    printf("  Final decimation:  %ux\n", chain.final_decim);

    /* Computational savings analysis */
    printf("\n--- Computational Efficiency ---\n");
    printf("Single-stage FIR approach:\n");
    printf("  Filter length ~ %u taps at 100 MHz\n",
           total_decim * 4);
    printf("  Mults/sec ~ %.1f GMACS\n",
           (double)(total_decim * 4) * adc_rate / 1e9);

    printf("\nMultistage approach:\n");
    double cic_rate = adc_rate;  /* CIC uses only adders, no multipliers! */
    printf("  CIC stage:      0 mults/sec (adder-only!)\n");
    double comp_rate = adc_rate / chain.cic_decim;
    printf("  Compensation:   %.0f kMACS at %.2f MHz\n",
           (double)chain.comp_len * comp_rate / 1e3,
           comp_rate / 1e6);

    double current_rate = comp_rate;
    double total_mults = (double)chain.comp_len * current_rate;
    for (uint32_t i = 0; i < chain.num_hb_stages; i++) {
        current_rate /= 2.0;
        uint32_t taps = chain.hb_filters[i].num_coeffs / 4;  /* 75% zero */
        total_mults += (double)taps * current_rate;
        printf("  Half-band %u:    %.0f kMACS at %.2f MHz (%u non-zero taps)\n",
               i+1, (double)taps * current_rate / 1e3,
               current_rate / 1e6, (chain.hb_filters[i].num_coeffs + 3) / 4);
    }

    printf("  Total multistage: %.1f MMACS\n", total_mults / 1e6);
    printf("  Savings vs single-stage: %.0fx\n",
           (double)(total_decim * 4) * adc_rate / total_mults);

    /* Simulate with test signal */
    printf("\n--- Simulation with CW tone ---\n");
    double f_tone = 10e3;  /* 10 kHz test tone */
    size_t N_test = 10000;

    printf("Processing %zu ADC samples...\n", N_test);
    int baseband_count = 0;
    for (size_t i = 0; i < N_test; i++) {
        double t = (double)i / adc_rate;
        double sample = sin(2.0 * M_PI * f_tone * t);
        double bb_out;
        if (sdr_chain_process(&chain, sample, &bb_out)) {
            baseband_count++;
        }
    }

    printf("  ADC samples processed: %zu\n", N_test);
    printf("  Baseband samples output: %d\n", baseband_count);
    printf("  Effective decimation: %.1fx\n",
           (double)N_test / (double)baseband_count);
    printf("  Expected: %ux\n", total_decim);

    printf("\nSDR decimation chain example complete.\n");
    sdr_decimation_chain_free(&chain);

    return 0;
}