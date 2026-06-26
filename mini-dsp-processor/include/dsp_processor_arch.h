/**
 * @file dsp_processor_arch.h
 * @brief DSP Processor Architecture ? Core Definitions and Data Structures
 *
 * Reference: Kuo & Gan, "Digital Signal Processors: Architectures, Implementations,
 *            and Applications", Pearson, 2005
 *            Lapsley et al., "DSP Processor Fundamentals", IEEE Press, 1997
 *
 * Covers the architectural foundations of digital signal processors: Harvard
 * architecture, multiply-accumulate (MAC) units, instruction-level parallelism,
 * and the execution model that distinguishes DSPs from general-purpose CPUs.
 *
 * @defgroup L1-Definitions
 * - DSP Processor: specialized microprocessor optimized for real-time signal processing
 * - Harvard Architecture: separate program and data memory buses, enabling simultaneous
 *   instruction fetch and data access in a single cycle
 * - MAC Unit: multiply-accumulate hardware that computes A += X * Y in one cycle
 * - Instruction Cycle: time for one basic DSP operation; critical for real-time guarantees
 * - DMA (Direct Memory Access): background data transfer without CPU intervention
 *
 * @defgroup L2-CoreConcepts
 * - Harvard vs Von Neumann architecture trade-offs
 * - Single-cycle MAC as the defining DSP operation
 * - Instruction-level parallelism in DSP cores
 * - Real-time constraint: deterministic execution time per sample
 */

#ifndef DSP_PROCESSOR_ARCH_H
#define DSP_PROCESSOR_ARCH_H

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>
#include <complex.h>
#include <stdio.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L1: DSP Processor Architecture Types
 * ============================================================================ */

/**
 * @brief Processor architecture classification
 *
 * Harvard architecture dominates DSP design because it enables simultaneous
 * instruction fetch and data access ? essential for single-cycle MAC operations.
 * Modified Harvard adds cache coherency between instruction and data spaces.
 */
typedef enum {
    ARCH_VON_NEUMANN       = 0,  /**< Shared program/data memory bus */
    ARCH_HARVARD           = 1,  /**< Separate program and data memory buses */
    ARCH_MODIFIED_HARVARD  = 2,  /**< Harvard with I/D cache coherency */
    ARCH_SUPER_HARVARD     = 3,  /**< Enhanced Harvard: I-cache, dual D-bus, DMA */
    ARCH_VLIW              = 4,  /**< Very Long Instruction Word: multiple execution units */
    ARCH_SIMD              = 5,  /**< Single Instruction Multiple Data (vector DSP) */
} dsp_arch_type_t;

/**
 * @brief DSP processor model identifiers
 *
 * Maps to real-world DSP families for reference. Each has distinct trade-offs
 * in parallelism, fixed-point precision, and power consumption.
 */
typedef enum {
    DSP_MODEL_TI_C6000     = 0,  /**< TI TMS320C6000 VLIW family, 8-way issue */
    DSP_MODEL_TI_C5000     = 1,  /**< TI TMS320C5000 fixed-point, low power */
    DSP_MODEL_ADI_SHARC    = 2,  /**< ADI SHARC: Super Harvard, 32/40-bit float */
    DSP_MODEL_ADI_BLACKFIN = 3,  /**< ADI Blackfin: media-oriented, dual-MAC */
    DSP_MODEL_FREESCALE_56K = 4, /**< Freescale DSP56000, triple data bus */
    DSP_MODEL_CEVA_TECOM4  = 5,  /**< CEVA-TeakLite: communication DSP core */
    DSP_MODEL_GENERIC      = 6,  /**< Generic DSP model for simulation */
} dsp_model_t;

/* ============================================================================
 * L1: Core DSP Processor Data Structure
 * ============================================================================ */

/**
 * @brief MAC (Multiply-Accumulate) unit configuration
 *
 * The MAC unit is the heart of a DSP. It computes acc += a * b in a single
 * clock cycle. Dual-MAC architectures perform two MACs per cycle.
 *
 * Key metric: MAC operations per second (MMACS ? millions of MACs/sec).
 * For an N-tap FIR at sample rate Fs: required MAC/s = N * Fs.
 *
 * Reference: Lapsley et al., "DSP Processor Fundamentals", Ch. 2
 */
typedef struct {
    double  throughput_mmacs;  /**< Peak MAC throughput in millions of MAC/sec */
    size_t  accumulator_width; /**< Accumulator bit-width (e.g., 40, 64, 80) */
    size_t  multiplier_width;  /**< Multiplier input bit-width (e.g., 16, 24, 32) */
    bool    has_dual_mac;      /**< true if dual-MAC (2 MAC/cycle) */
    bool    has_saturating;    /**< true if hardware saturating arithmetic */
} dsp_mac_config_t;

/**
 * @brief Memory subsystem configuration for DSP
 *
 * DSP memory is organized for maximum bandwidth: multiple independent banks
 * allow simultaneous access for MAC operands and coefficient reads.
 *
 * Bandwidth (bytes/sec) = bus_width_bytes * clock_freq_hz * num_buses.
 */
typedef struct {
    size_t  program_mem_kb;    /**< Program memory size in KB */
    size_t  data_mem_kb;       /**< Data memory size in KB */
    size_t  data_bus_width;    /**< Data bus width in bits (16/32/64) */
    size_t  prog_bus_width;    /**< Program bus width in bits */
    size_t  num_data_buses;    /**< Number of independent data buses (typ. 2-4) */
    size_t  dma_channels;      /**< Number of DMA channels */
    bool    has_cache;         /**< true if instruction cache present */
    size_t  cache_size_kb;     /**< I-cache size if present */
} dsp_memory_config_t;

/**
 * @brief Pipeline configuration
 *
 * DSP pipelines typically have 3 to 8 stages. Deeper pipelines allow higher
 * clock rates but increase branch penalty. Harvard architecture eliminates
 * the structural hazard of instruction/data fetch conflict.
 */
typedef enum {
    DSP_PIPE_SHALLOW  = 0,  /**< 2-3 stages: simple, short latency */
    DSP_PIPE_MODERATE = 1,  /**< 4-6 stages: balanced latency/throughput */
    DSP_PIPE_DEEP     = 2,  /**< 7-10 stages: high clock, higher branch cost */
    DSP_PIPE_VLIW     = 3,  /**< VLIW with clustered functional units */
} dsp_pipe_kind_t;

typedef struct {
    dsp_pipe_kind_t kind;         /**< Pipeline depth category */
    size_t          num_stages;   /**< Total pipeline stages */
    size_t          fetch_width;  /**< Instructions fetched per cycle */
    size_t          issue_width;  /**< Instructions issued per cycle */
    size_t          branch_penalty; /**< Cycles lost on branch mispredict */
} dsp_pipeline_config_t;

/**
 * @brief Complete DSP processor specification
 *
 * Bundles all architectural parameters into one configuration structure.
 * This maps to the datasheet specifications of commercial DSP chips.
 */
typedef struct {
    dsp_model_t        model;        /**< Processor model identifier */
    dsp_arch_type_t    arch;         /**< Architecture type */
    const char        *name;         /**< Human-readable name */
    double             clock_mhz;    /**< Clock frequency in MHz */
    size_t             word_size;    /**< Data word size in bits (16/24/32) */
    dsp_mac_config_t   mac;          /**< MAC unit configuration */
    dsp_memory_config_t mem;         /**< Memory subsystem */
    dsp_pipeline_config_t pipe;      /**< Pipeline configuration */
    bool               is_floating_point; /**< true if native FP support */
    size_t             num_addr_gen_units; /**< Address generation units (AGU) */
    double             power_mw;     /**< Typical power consumption in mW */
} dsp_processor_spec_t;

/* ============================================================================
 * L1: Execution State
 * ============================================================================ */

/**
 * @brief Execution state of a DSP program
 *
 * Tracks program counter, register file, and cycle count during simulation.
 * The accumulator is an extended-precision register (e.g., 40-bit for C54x)
 * that prevents overflow in MAC chains.
 */
typedef struct {
    uint32_t  pc;                /**< Program counter */
    double   *reg_file;          /**< General-purpose register file */
    size_t    num_regs;          /**< Number of registers */
    double    accumulator;       /**< MAC accumulator (extended precision conceptually) */
    double    accumulator_guard; /**< Guard bits for overflow detection */
    uint64_t  cycle_count;       /**< Total cycles executed */
    bool      overflow;          /**< Arithmetic overflow flag */
    bool      carry;             /**< Carry flag */
    bool      zero;              /**< Zero result flag */
    bool      negative;          /**< Negative result flag */

    /* Pipeline tracking */
    uint32_t *pipe_stage_pc;     /**< PC at each pipeline stage */
    size_t    pipe_depth;        /**< Current pipeline depth tracked */
    size_t    pipe_bubble_count; /**< Pipeline bubbles (stalls) counted */
} dsp_exec_state_t;

/* ============================================================================
 * L2: Single-Cycle Operations
 * ============================================================================ */

/**
 * @brief Single-cycle MAC: accumulator += x * y
 *
 * This is THE defining operation of a DSP processor. All DSP architectures
 * are designed to make this operation execute in one cycle.
 *
 * Real-time constraint: For an N-tap FIR at sample rate Fs, we need
 * N MACs per sample, which requires N * Fs MACs/second < MAC throughput.
 *
 * Example: 256-tap FIR at 48 kHz -> 12.288 MMACS needed.
 *
 * @param state  DSP execution state
 * @param x      First operand
 * @param y      Second operand
 */
void dsp_mac(dsp_exec_state_t *state, double x, double y);

/**
 * @brief Dual MAC: performs two MACs in one cycle (dual-MAC architectures)
 *
 * accumulator += x1 * y1 + x2 * y2
 * Available on TI C55x, ADI Blackfin, and other dual-MAC DSPs.
 *
 * @param state  DSP execution state
 * @param x1     First operand, lane 1
 * @param y1     Second operand, lane 1
 * @param x2     First operand, lane 2
 * @param y2     Second operand, lane 2
 */
void dsp_dual_mac(dsp_exec_state_t *state, double x1, double y1,
                  double x2, double y2);

/**
 * @brief Zero-overhead loop setup ? dedicated loop hardware
 *
 * DSPs have hardware loop counters that eliminate branch overhead.
 * A traditional CPU loses cycles on: decrement, compare, conditional branch.
 * DSP loop hardware eliminates all three.
 *
 * @param state   DSP execution state
 * @param count   Loop iteration count
 * @param body_cycles  Cycles for one loop iteration
 * @return        Total cycles for loop execution (count * body_cycles, no overhead)
 */
uint64_t dsp_zero_overhead_loop(dsp_exec_state_t *state, size_t count,
                                 size_t body_cycles);

/* ============================================================================
 * L2: Processor Initialization and Metrics
 * ============================================================================ */

dsp_exec_state_t *dsp_exec_init(const dsp_processor_spec_t *spec);
void dsp_exec_free(dsp_exec_state_t *state);
void dsp_exec_reset(dsp_exec_state_t *state);
double dsp_mac_utilization(const dsp_processor_spec_t *spec,
                            uint64_t actual_macs, uint64_t elapsed_cycles);
bool dsp_meets_realtime(const dsp_processor_spec_t *spec,
                         uint64_t cycles_per_sample, double sample_rate_hz);
uint64_t dsp_fir_cycle_count(const dsp_processor_spec_t *spec, size_t N);
void dsp_print_spec(const dsp_processor_spec_t *spec, FILE *stream);
const dsp_processor_spec_t *dsp_get_spec(dsp_model_t model);

#ifdef __cplusplus
}
#endif

#endif /* DSP_PROCESSOR_ARCH_H */
