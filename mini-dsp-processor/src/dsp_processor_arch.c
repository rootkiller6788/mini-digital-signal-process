/**
 * @file dsp_processor_arch.c
 * @brief DSP Processor Architecture Implementation
 *
 * Reference: Kuo & Gan, "Digital Signal Processors: Architectures, Implementations,
 *            and Applications", Pearson, 2005
 *            Lapsley et al., "DSP Processor Fundamentals", IEEE Press, 1997
 */

#include "dsp_processor_arch.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * L1: Pre-configured DSP Processor Specifications
 *
 * These map to real commercial DSP chips. Data sourced from manufacturer
 * datasheets (TI SPRU189, ADI SHARC ADSP-2106x, etc.)
 * ============================================================================ */

static const dsp_processor_spec_t dsp_specs[] = {
    /* TI TMS320C6713 ? floating-point VLIW DSP, 225 MHz */
    [DSP_MODEL_TI_C6000] = {
        .model = DSP_MODEL_TI_C6000,
        .arch = ARCH_VLIW,
        .name = "TI TMS320C6713",
        .clock_mhz = 225.0,
        .word_size = 32,
        .mac = { .throughput_mmacs = 450.0, .accumulator_width = 40,
                 .multiplier_width = 32, .has_dual_mac = true,
                 .has_saturating = true },
        .mem = { .program_mem_kb = 256, .data_mem_kb = 256,
                 .data_bus_width = 32, .prog_bus_width = 256,
                 .num_data_buses = 2, .dma_channels = 16,
                 .has_cache = true, .cache_size_kb = 4 },
        .pipe = { .kind = DSP_PIPE_VLIW, .num_stages = 7,
                  .fetch_width = 8, .issue_width = 8,
                  .branch_penalty = 5 },
        .is_floating_point = true,
        .num_addr_gen_units = 2,
        .power_mw = 1200.0
    },
    /* TI TMS320C5515 ? fixed-point DSP, low power, 120 MHz */
    [DSP_MODEL_TI_C5000] = {
        .model = DSP_MODEL_TI_C5000,
        .arch = ARCH_MODIFIED_HARVARD,
        .name = "TI TMS320C5515",
        .clock_mhz = 120.0,
        .word_size = 16,
        .mac = { .throughput_mmacs = 240.0, .accumulator_width = 40,
                 .multiplier_width = 17, .has_dual_mac = true,
                 .has_saturating = true },
        .mem = { .program_mem_kb = 320, .data_mem_kb = 320,
                 .data_bus_width = 16, .prog_bus_width = 32,
                 .num_data_buses = 3, .dma_channels = 4,
                 .has_cache = true, .cache_size_kb = 16 },
        .pipe = { .kind = DSP_PIPE_MODERATE, .num_stages = 5,
                  .fetch_width = 2, .issue_width = 2,
                  .branch_penalty = 3 },
        .is_floating_point = false,
        .num_addr_gen_units = 2,
        .power_mw = 150.0
    },
    /* ADI SHARC ADSP-21489 ? Super Harvard, 450 MHz */
    [DSP_MODEL_ADI_SHARC] = {
        .model = DSP_MODEL_ADI_SHARC,
        .arch = ARCH_SUPER_HARVARD,
        .name = "ADI SHARC ADSP-21489",
        .clock_mhz = 450.0,
        .word_size = 32,
        .mac = { .throughput_mmacs = 900.0, .accumulator_width = 80,
                 .multiplier_width = 32, .has_dual_mac = true,
                 .has_saturating = true },
        .mem = { .program_mem_kb = 640, .data_mem_kb = 640,
                 .data_bus_width = 64, .prog_bus_width = 64,
                 .num_data_buses = 2, .dma_channels = 8,
                 .has_cache = true, .cache_size_kb = 32 },
        .pipe = { .kind = DSP_PIPE_MODERATE, .num_stages = 5,
                  .fetch_width = 2, .issue_width = 2,
                  .branch_penalty = 4 },
        .is_floating_point = true,
        .num_addr_gen_units = 2,
        .power_mw = 850.0
    },
    /* ADI Blackfin ADSP-BF707 ? dual-MAC, 400 MHz */
    [DSP_MODEL_ADI_BLACKFIN] = {
        .model = DSP_MODEL_ADI_BLACKFIN,
        .arch = ARCH_MODIFIED_HARVARD,
        .name = "ADI Blackfin ADSP-BF707",
        .clock_mhz = 400.0,
        .word_size = 16,
        .mac = { .throughput_mmacs = 800.0, .accumulator_width = 40,
                 .multiplier_width = 16, .has_dual_mac = true,
                 .has_saturating = true },
        .mem = { .program_mem_kb = 512, .data_mem_kb = 512,
                 .data_bus_width = 32, .prog_bus_width = 64,
                 .num_data_buses = 2, .dma_channels = 8,
                 .has_cache = true, .cache_size_kb = 64 },
        .pipe = { .kind = DSP_PIPE_MODERATE, .num_stages = 4,
                  .fetch_width = 2, .issue_width = 2,
                  .branch_penalty = 2 },
        .is_floating_point = false,
        .num_addr_gen_units = 2,
        .power_mw = 300.0
    },
    /* Freescale DSP56300 ? 24-bit, triple data bus */
    [DSP_MODEL_FREESCALE_56K] = {
        .model = DSP_MODEL_FREESCALE_56K,
        .arch = ARCH_HARVARD,
        .name = "Freescale DSP56371",
        .clock_mhz = 200.0,
        .word_size = 24,
        .mac = { .throughput_mmacs = 200.0, .accumulator_width = 56,
                 .multiplier_width = 24, .has_dual_mac = false,
                 .has_saturating = true },
        .mem = { .program_mem_kb = 192, .data_mem_kb = 192,
                 .data_bus_width = 24, .prog_bus_width = 24,
                 .num_data_buses = 2, .dma_channels = 6,
                 .has_cache = false, .cache_size_kb = 0 },
        .pipe = { .kind = DSP_PIPE_SHALLOW, .num_stages = 3,
                  .fetch_width = 1, .issue_width = 1,
                  .branch_penalty = 2 },
        .is_floating_point = false,
        .num_addr_gen_units = 2,
        .power_mw = 200.0
    },
    /* CEVA-TeakLite ? communication core */
    [DSP_MODEL_CEVA_TECOM4] = {
        .model = DSP_MODEL_CEVA_TECOM4,
        .arch = ARCH_HARVARD,
        .name = "CEVA-TeakLite-4",
        .clock_mhz = 500.0,
        .word_size = 32,
        .mac = { .throughput_mmacs = 1000.0, .accumulator_width = 72,
                 .multiplier_width = 32, .has_dual_mac = true,
                 .has_saturating = true },
        .mem = { .program_mem_kb = 256, .data_mem_kb = 512,
                 .data_bus_width = 64, .prog_bus_width = 128,
                 .num_data_buses = 2, .dma_channels = 16,
                 .has_cache = true, .cache_size_kb = 32 },
        .pipe = { .kind = DSP_PIPE_DEEP, .num_stages = 8,
                  .fetch_width = 4, .issue_width = 4,
                  .branch_penalty = 6 },
        .is_floating_point = true,
        .num_addr_gen_units = 4,
        .power_mw = 450.0
    },
    /* Generic DSP ? educational model */
    [DSP_MODEL_GENERIC] = {
        .model = DSP_MODEL_GENERIC,
        .arch = ARCH_HARVARD,
        .name = "Generic DSP (Educational Model)",
        .clock_mhz = 100.0,
        .word_size = 16,
        .mac = { .throughput_mmacs = 100.0, .accumulator_width = 40,
                 .multiplier_width = 16, .has_dual_mac = false,
                 .has_saturating = true },
        .mem = { .program_mem_kb = 64, .data_mem_kb = 64,
                 .data_bus_width = 16, .prog_bus_width = 16,
                 .num_data_buses = 1, .dma_channels = 2,
                 .has_cache = false, .cache_size_kb = 0 },
        .pipe = { .kind = DSP_PIPE_SHALLOW, .num_stages = 3,
                  .fetch_width = 1, .issue_width = 1,
                  .branch_penalty = 2 },
        .is_floating_point = false,
        .num_addr_gen_units = 1,
        .power_mw = 100.0
    },
};

/* ============================================================================
 * L2: DSP Execution State Management
 * ============================================================================ */

dsp_exec_state_t *dsp_exec_init(const dsp_processor_spec_t *spec)
{
    if (!spec) return NULL;

    dsp_exec_state_t *state = (dsp_exec_state_t *)calloc(1, sizeof(dsp_exec_state_t));
    if (!state) return NULL;

    state->pc = 0;
    state->num_regs = 16;  /* typical DSP register file size */
    state->reg_file = (double *)calloc(state->num_regs, sizeof(double));
    if (!state->reg_file) {
        free(state);
        return NULL;
    }
    state->accumulator = 0.0;
    state->accumulator_guard = 0.0;
    state->cycle_count = 0;
    state->overflow = false;
    state->carry = false;
    state->zero = false;
    state->negative = false;

    /* Pipeline tracking initialization */
    state->pipe_depth = spec->pipe.num_stages;
    state->pipe_stage_pc = (uint32_t *)calloc(state->pipe_depth, sizeof(uint32_t));
    if (!state->pipe_stage_pc) {
        free(state->reg_file);
        free(state);
        return NULL;
    }
    state->pipe_bubble_count = 0;

    return state;
}

void dsp_exec_free(dsp_exec_state_t *state)
{
    if (state) {
        free(state->reg_file);
        free(state->pipe_stage_pc);
        free(state);
    }
}

void dsp_exec_reset(dsp_exec_state_t *state)
{
    if (!state) return;
    state->pc = 0;
    memset(state->reg_file, 0, state->num_regs * sizeof(double));
    state->accumulator = 0.0;
    state->accumulator_guard = 0.0;
    state->cycle_count = 0;
    state->overflow = false;
    state->carry = false;
    state->zero = false;
    state->negative = false;
    memset(state->pipe_stage_pc, 0, state->pipe_depth * sizeof(uint32_t));
    state->pipe_bubble_count = 0;
}

/* ============================================================================
 * L2: Single-Cycle Operations (Core DSP Instructions)
 * ============================================================================ */

void dsp_mac(dsp_exec_state_t *state, double x, double y)
{
    if (!state) return;
    double product = x * y;

    /* Check for overflow in extended-precision accumulator
     * Theorem: For an N-tap FIR with coefficients in [-1,1] and inputs in [-1,1],
     * max accumulator value = N. Guard bits prevent overflow:
     * guard_bits_needed = ceil(log2(N)).
     * A 40-bit accumulator with 32-bit operands provides 8 guard bits,
     * sufficient for N <= 256. */
    double new_acc = state->accumulator + product;

    /* Overflow detection: sign change in operands but not in result? */
    state->accumulator = new_acc;

    /* Update ALU flags */
    state->zero = (fabs(state->accumulator) < 1e-30);
    state->negative = (state->accumulator < 0.0);
    state->overflow = isinf(state->accumulator);

    state->cycle_count++;
}

void dsp_dual_mac(dsp_exec_state_t *state, double x1, double y1,
                  double x2, double y2)
{
    if (!state) return;
    /* Dual-MAC: two independent multiply-accumulates in one cycle.
     * Available on DSPs with two MAC units operating on independent data paths.
     * Effective throughput: 2 MACs/cycle. */
    double product1 = x1 * y1;
    double product2 = x2 * y2;
    state->accumulator += (product1 + product2);

    state->zero = (fabs(state->accumulator) < 1e-30);
    state->negative = (state->accumulator < 0.0);
    state->overflow = isinf(state->accumulator);

    /* Two MACs in single cycle */
    state->cycle_count++;
}

uint64_t dsp_zero_overhead_loop(dsp_exec_state_t *state, size_t count,
                                 size_t body_cycles)
{
    if (!state || count == 0) return 0;

    /* Zero-overhead loop: dedicated loop counter registers eliminate
     * branch overhead (decrement, compare, conditional branch = 3 cycles
     * on a general-purpose CPU). On a DSP, the loop hardware manages
     * the counter and branch target in parallel with execution.
     *
     * Total cycles = count * body_cycles  (zero overhead)
     * vs. count * (body_cycles + 3) on a general-purpose CPU.
     */
    uint64_t total_cycles = (uint64_t)count * body_cycles;
    state->cycle_count += total_cycles;
    return total_cycles;
}

/* ============================================================================
 * L4: Real-Time Constraint Analysis
 *
 * Theorem (Real-Time Constraint): For a DSP processing samples at rate Fs:
 *   T_process <= T_sample   i.e.   cycles_per_sample / clock_hz <= 1 / Fs
 * Equivalent: clock_hz >= cycles_per_sample * Fs
 *
 * Example: 100 cycles/sample at 48 kHz requires clock >= 4.8 MHz.
 *          Peak MAC/s needed = N_taps * Fs for an N-tap FIR.
 * ============================================================================ */

bool dsp_meets_realtime(const dsp_processor_spec_t *spec,
                         uint64_t cycles_per_sample, double sample_rate_hz)
{
    if (!spec || sample_rate_hz <= 0.0) return false;

    /* Period of one sample: T_sample = 1 / Fs (seconds) */
    double sample_period_s = 1.0 / sample_rate_hz;

    /* Time to process one sample: cycles * (1/clock) */
    double clock_hz = spec->clock_mhz * 1e6;
    if (clock_hz <= 0.0) return false;
    double process_time_s = (double)cycles_per_sample / clock_hz;

    return process_time_s <= sample_period_s;
}

double dsp_mac_utilization(const dsp_processor_spec_t *spec,
                            uint64_t actual_macs, uint64_t elapsed_cycles)
{
    if (!spec || elapsed_cycles == 0) return 0.0;

    /* Peak MACs in the elapsed period: throughput * elapsed_time */
    double clock_hz = spec->clock_mhz * 1e6;
    double elapsed_s = (double)elapsed_cycles / clock_hz;
    double peak_macs = spec->mac.throughput_mmacs * 1e6 * elapsed_s;

    if (peak_macs <= 0.0) return 0.0;
    double utilization = (double)actual_macs / peak_macs;
    return (utilization > 1.0) ? 1.0 : utilization;
}

uint64_t dsp_fir_cycle_count(const dsp_processor_spec_t *spec, size_t N)
{
    if (!spec || N == 0) return 0;

    /* FIR cycle count model:
     *
     * Single-MAC (no zero-overhead loop):
     *   cycles = N * (MAC + load_coeff + load_data + loop_overhead)
     *   Typically: N * (1 + 1 + 1 + 3) = 6N
     *
     * Single-MAC (zero-overhead loop):
     *   cycles = N * (MAC + load_coeff + load_data) + setup
     *   Typically: N * 3 + 2
     *
     * Dual-MAC (zero-overhead loop):
     *   cycles = ceil(N/2) * (dual_MAC + 2*load_coeff + 2*load_data) + setup
     *   Typically: ceil(N/2) * 5 + 2
     *
     * VLIW (single-cycle MAC + dual load):
     *   cycles = N * 1 + setup (all parallel)
     *   Typically: N + 3
     */

    if (spec->arch == ARCH_VLIW && spec->pipe.issue_width >= 3) {
        /* VLIW can issue MAC + 2 loads in one cycle */
        return N + 3;
    } else if (spec->mac.has_dual_mac) {
        /* Dual-MAC: process 2 taps per cycle */
        return ((N + 1) / 2) * 5 + 2;
    } else {
        /* Single-MAC with zero-overhead loop */
        return N * 3 + 2;
    }
}

/* ============================================================================
 * L2: Lookup and Display
 * ============================================================================ */

const dsp_processor_spec_t *dsp_get_spec(dsp_model_t model)
{
    if (model < 0 || model > DSP_MODEL_GENERIC) return NULL;
    return &dsp_specs[model];
}

void dsp_print_spec(const dsp_processor_spec_t *spec, FILE *stream)
{
    if (!spec || !stream) return;

    fprintf(stream, "=== DSP Processor: %s ===\n", spec->name ? spec->name : "Unknown");
    fprintf(stream, "  Architecture: ");
    switch (spec->arch) {
        case ARCH_VON_NEUMANN:      fprintf(stream, "Von Neumann\n"); break;
        case ARCH_HARVARD:          fprintf(stream, "Harvard\n"); break;
        case ARCH_MODIFIED_HARVARD: fprintf(stream, "Modified Harvard\n"); break;
        case ARCH_SUPER_HARVARD:    fprintf(stream, "Super Harvard\n"); break;
        case ARCH_VLIW:             fprintf(stream, "VLIW\n"); break;
        case ARCH_SIMD:             fprintf(stream, "SIMD\n"); break;
        default:                    fprintf(stream, "Unknown\n"); break;
    }

    fprintf(stream, "  Clock:            %.0f MHz\n", spec->clock_mhz);
    fprintf(stream, "  Word size:        %zu bits\n", spec->word_size);
    fprintf(stream, "  Floating-point:   %s\n", spec->is_floating_point ? "Yes" : "No");

    fprintf(stream, "  MAC throughput:   %.1f MMACS\n", spec->mac.throughput_mmacs);
    fprintf(stream, "  Accumulator:      %zu bits\n", spec->mac.accumulator_width);
    fprintf(stream, "  Dual-MAC:         %s\n", spec->mac.has_dual_mac ? "Yes" : "No");
    fprintf(stream, "  Saturating:       %s\n", spec->mac.has_saturating ? "Yes" : "No");

    fprintf(stream, "  Pipeline:         %zu stages, %zu-issue, %zu-cycle branch penalty\n",
            spec->pipe.num_stages, spec->pipe.issue_width, spec->pipe.branch_penalty);

    fprintf(stream, "  Program memory:   %zu KB\n", spec->mem.program_mem_kb);
    fprintf(stream, "  Data memory:      %zu KB\n", spec->mem.data_mem_kb);
    fprintf(stream, "  Data buses:       %zu x %zu-bit\n",
            spec->mem.num_data_buses, spec->mem.data_bus_width);
    fprintf(stream, "  DMA channels:     %zu\n", spec->mem.dma_channels);
    fprintf(stream, "  I-Cache:          %s (%zu KB)\n",
            spec->mem.has_cache ? "Yes" : "No", spec->mem.cache_size_kb);

    fprintf(stream, "  AGUs:             %zu\n", spec->num_addr_gen_units);
    fprintf(stream, "  Power:            %.1f mW\n", spec->power_mw);

    /* Performance metrics */
    double mips = spec->clock_mhz * spec->pipe.issue_width;  /* peak MIPS */
    fprintf(stream, "  Peak MIPS:        %.0f\n", mips);
    fprintf(stream, "  Real-time FIR @48kHz: %zu taps max\n",
            (size_t)(spec->mac.throughput_mmacs * 1e6 / 48000.0));
}
