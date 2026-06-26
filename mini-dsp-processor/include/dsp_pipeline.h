/**
 * @file dsp_pipeline.h
 * @brief DSP Pipeline Architecture - Stages, Hazards, and Stall Management
 *
 * Reference: Hennessy & Patterson, "Computer Architecture: A Quantitative Approach", 6th ed
 *            Lapsley et al., "DSP Processor Fundamentals", Ch. 6
 *
 * Pipelining is the foundational technique for high-throughput DSP execution.
 * By overlapping instruction fetch, decode, and execute stages, DSP processors
 * achieve near-1 CPI (cycles per instruction) despite multi-cycle operations.
 *
 * @defgroup L1-Definitions
 * - Pipeline Stage: one step in instruction execution (fetch, decode, execute, writeback)
 * - Pipeline Hazard: condition preventing next instruction from executing in next cycle
 * - Pipeline Stall (Bubble): idle cycle inserted to resolve a hazard
 * - Pipeline Forwarding: bypass data directly from later stage to earlier stage
 * - Branch Delay Slot: instruction(s) after branch that execute regardless of branch outcome
 *
 * @defgroup L2-CoreConcepts
 * - Structural hazards: two instructions need same resource (resolved by Harvard arch)
 * - Data hazards: RAW (Read After Write), WAR, WAW dependencies
 * - Control hazards: branch target unknown until branch resolved
 * - Delayed branching: DSP compiler schedules independent instructions in delay slots
 * - Software pipelining: reorganize loop iterations to maximize pipeline utilization
 */

#ifndef DSP_PIPELINE_H
#define DSP_PIPELINE_H

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>
#include "dsp_processor_arch.h"
#include "dsp_instruction_set.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L1: Pipeline Stage Types
 * ============================================================================ */

/**
 * @brief Pipeline stage identifiers
 *
 * A typical DSP pipeline:
 *   F (Fetch) -> D (Decode) -> E (Execute/MAC) -> M (Memory) -> W (Writeback)
 *
 * Some VLIW DSPs have additional dispatch and execute stages.
 */
typedef enum {
    DSP_STAGE_FETCH     = 0,  /**< Instruction fetch from program memory */
    DSP_STAGE_DECODE    = 1,  /**< Instruction decode and register read */
    DSP_STAGE_EXECUTE   = 2,  /**< ALU/MAC execution (may be multi-cycle) */
    DSP_STAGE_MEMORY    = 3,  /**< Data memory access (load/store) */
    DSP_STAGE_WRITEBACK = 4,  /**< Write result to register file */
    DSP_STAGE_DISPATCH  = 5,  /**< VLIW dispatch to functional units */
} dsp_pipe_stage_t;

/**
 * @brief Hazard types detected in pipeline analysis
 */
typedef enum {
    DSP_HAZARD_NONE      = 0,  /**< No hazard: safe to proceed */
    DSP_HAZARD_RAW       = 1,  /**< Read-After-Write: consumer needs producer result */
    DSP_HAZARD_WAR       = 2,  /**< Write-After-Read: anti-dependence */
    DSP_HAZARD_WAW       = 3,  /**< Write-After-Write: output dependence */
    DSP_HAZARD_STRUCTURAL = 4, /**< Resource conflict (same functional unit needed) */
    DSP_HAZARD_CONTROL   = 5,  /**< Branch/jump target not yet resolved */
} dsp_hazard_type_t;

/* ============================================================================
 * L2: Pipeline State Tracking
 * ============================================================================ */

/**
 * @brief State of a single pipeline stage
 */
typedef struct {
    dsp_pipe_stage_t    stage;       /**< Which stage this is */
    dsp_instruction_t   instruction; /**< Instruction currently in this stage */
    bool                valid;       /**< true if valid instruction present (not a bubble) */
    bool                stalled;     /**< true if this stage is stalled */
    uint32_t            pc;          /**< Program counter of instruction in this stage */
} dsp_pipe_register_t;

/**
 * @brief Complete pipeline state
 *
 * Models a DSP pipeline as an array of pipeline registers.
 * Instructions flow through stages; hazards cause stalls.
 */
typedef struct {
    dsp_pipe_register_t *stages;    /**< Array of pipeline registers, length num_stages */
    size_t               num_stages; /**< Number of pipeline stages */
    dsp_exec_state_t    *exec;      /**< Associated execution state */
    uint64_t             total_cycles; /**< Total cycles simulated */
    size_t               stall_count;  /**< Total stalls inserted */
    size_t               flush_count;  /**< Total pipeline flushes */
} dsp_pipeline_t;

/* ============================================================================
 * L2: Pipeline Operations
 * ============================================================================ */

/**
 * @brief Allocate and initialize a pipeline
 *
 * @param num_stages  Number of pipeline stages
 * @param exec        Associated DSP execution state
 * @return            Allocated pipeline, NULL on failure
 */
dsp_pipeline_t *dsp_pipeline_alloc(size_t num_stages, dsp_exec_state_t *exec);

/**
 * @brief Free pipeline resources
 */
void dsp_pipeline_free(dsp_pipeline_t *pipe);

/**
 * @brief Advance the pipeline by one cycle
 *
 * Each instruction moves to the next stage if not stalled.
 * Hazards are detected and resolved.
 *
 * @param pipe  Pipeline to advance
 * @return      Number of instructions completed this cycle (0 or 1 normally)
 */
size_t dsp_pipeline_advance(dsp_pipeline_t *pipe);

/**
 * @brief Inject an instruction into the pipeline (fetch stage)
 *
 * @param pipe  Pipeline
 * @param inst  Instruction to inject
 * @param pc    Program counter value
 */
void dsp_pipeline_inject(dsp_pipeline_t *pipe, const dsp_instruction_t *inst, uint32_t pc);

/**
 * @brief Flush the pipeline (on branch mispredict or interrupt)
 *
 * Invalidates all pipeline stages and resets to empty.
 *
 * @param pipe  Pipeline to flush
 */
void dsp_pipeline_flush(dsp_pipeline_t *pipe);

/* ============================================================================
 * L2 & L3: Hazard Detection and Resolution
 * ============================================================================ */

/**
 * @brief Detect hazard between two pipeline stages
 *
 * Checks for RAW, WAR, and WAW hazards by comparing source/destination
 * registers of instructions in different stages.
 *
 * @param producer  Earlier pipeline stage (produces result)
 * @param consumer  Later pipeline stage (consumes result)
 * @return          Hazard type, or DSP_HAZARD_NONE if safe
 */
dsp_hazard_type_t dsp_detect_hazard(const dsp_pipe_register_t *producer,
                                     const dsp_pipe_register_t *consumer);

/**
 * @brief Check if forwarding can resolve a RAW hazard
 *
 * Forwarding bypasses the register file, sending the ALU result directly
 * to the next instruction's input. This avoids a stall.
 *
 * @param producer  Producing stage
 * @param consumer  Consuming stage
 * @return          true if forwarding can resolve the hazard
 */
bool dsp_can_forward(const dsp_pipe_register_t *producer,
                      const dsp_pipe_register_t *consumer);

/**
 * @brief Compute stall cycles needed for a hazard
 *
 * RAW hazard without forwarding: stall until producer reaches writeback
 * Control hazard: stall until branch resolved (branch_penalty cycles)
 *
 * @param pipe    Pipeline
 * @param hazard  Detected hazard
 * @return        Number of stall cycles required
 */
size_t dsp_hazard_stall_cycles(const dsp_pipeline_t *pipe, dsp_hazard_type_t hazard);

/* ============================================================================
 * L3: Pipeline Performance Analysis
 * ============================================================================ */

/**
 * @brief Compute pipeline throughput (instructions per cycle)
 *
 * IPC = total_instructions_completed / total_cycles
 * Ideal IPC = issue_width (for VLIW) or 1 (scalar)
 *
 * @param pipe   Pipeline state
 * @param total_instructions  Total instructions completed
 * @return       Instructions per cycle (IPC)
 */
double dsp_pipeline_ipc(const dsp_pipeline_t *pipe, uint64_t total_instructions);

/**
 * @brief Compute pipeline efficiency
 *
 * Efficiency = actual_IPC / ideal_IPC
 * Accounts for stalls, flushes, and unused issue slots.
 *
 * @param pipe       Pipeline
 * @param ideal_ipc  Ideal IPC (issue_width for VLIW)
 * @return           Pipeline efficiency (0.0 to 1.0)
 */
double dsp_pipeline_efficiency(const dsp_pipeline_t *pipe, double ideal_ipc);

/**
 * @brief Estimate stall rate (stalls per instruction)
 *
 * stall_rate = total_stalls / total_instructions
 *
 * @param pipe               Pipeline
 * @param total_instructions  Total instructions executed
 * @return                   Stall rate
 */
double dsp_pipeline_stall_rate(const dsp_pipeline_t *pipe, uint64_t total_instructions);

/* ============================================================================
 * L5: Software Pipelining
 * ============================================================================ */

/**
 * @brief Compute the minimum iteration interval for a software-pipelined loop
 *
 * Resource-constrained minimum iteration interval (II):
 *   II = max(RecMII, ResMII)
 * where RecMII = recurrence constraint (longest dependence chain)
 *       ResMII = resource constraint (max usage of any functional unit)
 *
 * This is the key metric for software pipelining on VLIW DSPs.
 *
 * @param pipe          Pipeline
 * @param loop_body     Instructions in the loop body
 * @param body_count    Number of instructions in loop body
 * @return              Minimum iteration interval (cycles)
 */
size_t dsp_software_pipeline_mii(const dsp_pipeline_t *pipe,
                                  const dsp_instruction_t *loop_body,
                                  size_t body_count);

/**
 * @brief Generate software-pipelined loop schedule
 *
 * Produces a prologue, kernel, and epilogue schedule for a loop.
 * The kernel executes at the minimum iteration interval.
 *
 * @param pipe          Pipeline
 * @param loop_body     Loop instructions
 * @param body_count    Number of loop instructions
 * @param schedule      Output: scheduled instructions (caller must free)
 * @param sched_count   Output: number of instructions in schedule
 * @return              Iteration interval achieved, 0 on failure
 */
size_t dsp_software_pipeline_schedule(const dsp_pipeline_t *pipe,
                                       const dsp_instruction_t *loop_body,
                                       size_t body_count,
                                       dsp_instruction_t **schedule,
                                       size_t *sched_count);

#ifdef __cplusplus
}
#endif

#endif /* DSP_PIPELINE_H */
