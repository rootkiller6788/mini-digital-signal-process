/**
 * @file dsp_pipeline.c
 * @brief DSP Pipeline Architecture - Implementation
 *
 * Reference: Hennessy & Patterson, "Computer Architecture: A Quantitative Approach", 6th ed
 *            Lapsley et al., "DSP Processor Fundamentals", Ch. 6
 *            Texas Instruments, "TMS320C6000 Optimizing Compiler User's Guide" (SW pipelining)
 */

#include "dsp_pipeline.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* ============================================================================
 * L2: Pipeline Lifecycle Management
 * ============================================================================ */

dsp_pipeline_t *dsp_pipeline_alloc(size_t num_stages, dsp_exec_state_t *exec)
{
    if (num_stages == 0) return NULL;

    dsp_pipeline_t *pipe = (dsp_pipeline_t *)calloc(1, sizeof(dsp_pipeline_t));
    if (!pipe) return NULL;

    pipe->stages = (dsp_pipe_register_t *)calloc(num_stages, sizeof(dsp_pipe_register_t));
    if (!pipe->stages) {
        free(pipe);
        return NULL;
    }

    pipe->num_stages = num_stages;
    pipe->exec = exec;
    pipe->total_cycles = 0;
    pipe->stall_count = 0;
    pipe->flush_count = 0;

    /* Initialize stage types */
    const dsp_pipe_stage_t stage_order[] = {
        DSP_STAGE_FETCH, DSP_STAGE_DECODE, DSP_STAGE_EXECUTE,
        DSP_STAGE_MEMORY, DSP_STAGE_WRITEBACK
    };

    for (size_t i = 0; i < num_stages && i < 5; i++) {
        pipe->stages[i].stage = stage_order[i];
        pipe->stages[i].valid = false;
        pipe->stages[i].stalled = false;
        pipe->stages[i].pc = 0;
        memset(&pipe->stages[i].instruction, 0, sizeof(dsp_instruction_t));
    }

    /* For deeper pipelines, add additional execute stages */
    for (size_t i = 5; i < num_stages; i++) {
        pipe->stages[i].stage = DSP_STAGE_EXECUTE;
        pipe->stages[i].valid = false;
        pipe->stages[i].stalled = false;
        pipe->stages[i].pc = 0;
        memset(&pipe->stages[i].instruction, 0, sizeof(dsp_instruction_t));
    }

    return pipe;
}

void dsp_pipeline_free(dsp_pipeline_t *pipe)
{
    if (pipe) {
        free(pipe->stages);
        free(pipe);
    }
}

void dsp_pipeline_flush(dsp_pipeline_t *pipe)
{
    if (!pipe || !pipe->stages) return;

    for (size_t i = 0; i < pipe->num_stages; i++) {
        pipe->stages[i].valid = false;
        pipe->stages[i].stalled = false;
        pipe->stages[i].pc = 0;
        memset(&pipe->stages[i].instruction, 0, sizeof(dsp_instruction_t));
    }
    pipe->flush_count++;
}

void dsp_pipeline_inject(dsp_pipeline_t *pipe, const dsp_instruction_t *inst, uint32_t pc)
{
    if (!pipe || !pipe->stages || !inst) return;

    /* Inject into fetch stage (stage 0) */
    pipe->stages[0].instruction = *inst;
    pipe->stages[0].pc = pc;
    pipe->stages[0].valid = true;
    pipe->stages[0].stalled = false;
}

/* ============================================================================
 * L2 & L3: Pipeline Advance and Hazard Resolution
 *
 * Pipeline advance follows the classic 5-stage RISC model adapted for DSP:
 *   F (Fetch) -> D (Decode) -> E (Execute) -> M (Memory) -> W (Writeback)
 *
 * In Harvard architecture, the F stage never conflicts with M stage
 * (separate program and data buses eliminate the structural hazard).
 *
 * Data forwarding: results from E or M stage can be forwarded directly
 * to the E stage input, bypassing the register file write in W stage.
 * This reduces RAW hazard penalty from 2 cycles to 0.
 * ============================================================================ */

size_t dsp_pipeline_advance(dsp_pipeline_t *pipe)
{
    if (!pipe || !pipe->stages) return 0;

    /* Step 1: Check for hazards between adjacent stages */
    bool stall = false;

    for (size_t i = 0; i < pipe->num_stages - 1; i++) {
        if (!pipe->stages[i].valid || !pipe->stages[i+1].valid) continue;

        dsp_hazard_type_t hazard = dsp_detect_hazard(&pipe->stages[i], &pipe->stages[i+1]);

        if (hazard == DSP_HAZARD_RAW) {
            /* Try forwarding first */
            if (!dsp_can_forward(&pipe->stages[i], &pipe->stages[i+1])) {
                stall = true;
                pipe->stall_count++;
            }
        } else if (hazard == DSP_HAZARD_STRUCTURAL) {
            stall = true;
            pipe->stall_count++;
        } else if (hazard == DSP_HAZARD_CONTROL) {
            /* Branch: flush pipeline after branch */
            dsp_pipeline_flush(pipe);
            pipe->total_cycles++;
            return 0;
        }
    }

    /* Step 2: Advance instructions through pipeline (right to left to avoid overwriting) */
    size_t completed = 0;

    /* Check if writeback stage has a valid instruction completing */
    if (pipe->stages[pipe->num_stages - 1].valid) {
        completed = 1;
    }

    /* Shift all stages right by one */
    for (size_t i = pipe->num_stages - 1; i > 0; i--) {
        if (!stall) {
            pipe->stages[i] = pipe->stages[i-1];
        }
        /* If stalled, current instruction stays put; a bubble enters */
    }

    /* Clear fetch stage (new instruction must be injected) */
    pipe->stages[0].valid = false;
    pipe->stages[0].stalled = false;

    pipe->total_cycles++;
    return completed;
}

/* ============================================================================
 * L3: Hazard Detection
 * ============================================================================ */

dsp_hazard_type_t dsp_detect_hazard(const dsp_pipe_register_t *producer,
                                     const dsp_pipe_register_t *consumer)
{
    if (!producer || !consumer) return DSP_HAZARD_NONE;
    if (!producer->valid || !consumer->valid) return DSP_HAZARD_NONE;

    int prod_dst = producer->instruction.dst_reg;
    int cons_src1 = consumer->instruction.src1_reg;
    int cons_src2 = consumer->instruction.src2_reg;

    /* RAW: consumer reads a register that producer will write */
    if (prod_dst >= 0) {
        if (cons_src1 == prod_dst &&
            consumer->instruction.src1_mode != DSP_ADDR_IMMEDIATE) {
            return DSP_HAZARD_RAW;
        }
        if (cons_src2 == prod_dst &&
            consumer->instruction.src2_mode != DSP_ADDR_IMMEDIATE) {
            return DSP_HAZARD_RAW;
        }
    }

    /* WAW: both write to same destination register */
    if (prod_dst >= 0 && consumer->instruction.dst_reg >= 0 &&
        prod_dst == consumer->instruction.dst_reg) {
        return DSP_HAZARD_WAW;
    }

    /* Structural hazard: both need MAC unit */
    if (producer->instruction.opcode == DSP_OP_MAC &&
        consumer->instruction.opcode == DSP_OP_MAC) {
        return DSP_HAZARD_STRUCTURAL;
    }

    /* Control hazard: branch in producer */
    if (producer->instruction.opcode == DSP_OP_BRANCH ||
        producer->instruction.opcode == DSP_OP_CALL) {
        return DSP_HAZARD_CONTROL;
    }

    return DSP_HAZARD_NONE;
}

bool dsp_can_forward(const dsp_pipe_register_t *producer,
                      const dsp_pipe_register_t *consumer)
{
    if (!producer || !consumer) return false;

    /* Forwarding is possible if:
     * 1. Producer is in execute or memory stage (result available early)
     * 2. Consumer is in execute stage (can accept forwarded result)
     * 3. The value being forwarded is the one the consumer needs */

    bool producer_has_result = (producer->stage == DSP_STAGE_EXECUTE ||
                                 producer->stage == DSP_STAGE_MEMORY);

    if (!producer_has_result) return false;

    /* Forwarding paths in a 5-stage pipeline:
     *   E/M -> E: result from previous instruction's execute stage
     *            forwards directly to current instruction's ALU input
     *   M/W -> E: result from two instructions ago forwards to ALU
     *
     * In DSP pipelines, the MAC unit result can be forwarded in the same
     * cycle it's produced (bypass path), eliminating RAW stalls entirely
     * for MAC chains. */

    return true;
}

size_t dsp_hazard_stall_cycles(const dsp_pipeline_t *pipe, dsp_hazard_type_t hazard)
{
    if (!pipe) return 0;

    switch (hazard) {
        case DSP_HAZARD_NONE:
            return 0;

        case DSP_HAZARD_RAW:
            /* Without forwarding: stall 2 cycles (wait for writeback)
             * With forwarding: 0 cycles (bypass result directly) */
            return 0;  /* Assume forwarding is available (standard in DSP) */

        case DSP_HAZARD_WAR:
        case DSP_HAZARD_WAW:
            /* These are typically handled by register renaming in hardware */
            return 0;

        case DSP_HAZARD_STRUCTURAL:
            /* Resource conflict: stall 1 cycle */
            return 1;

        case DSP_HAZARD_CONTROL:
            /* Branch penalty = mispredict penalty from pipeline config */
            return pipe->exec ? 0 : 3;  /* Use default if no exec state */

        default:
            return 0;
    }
}

/* ============================================================================
 * L3: Pipeline Performance Analysis
 *
 * Key performance metrics for DSP pipelines:
 *
 * IPC (Instructions Per Cycle):
 *   IPC = completed_instructions / total_cycles
 *   Ideal IPC = issue_width for VLIW, 1 for scalar
 *
 * Pipeline efficiency:
 *   Efficiency = actual_IPC / ideal_IPC
 *
 * Stall rate:
 *   stall_rate = total_stalls / total_instructions
 *
 * Typical numbers:
 *   Scalar DSP: IPC ~0.8-0.95 (5-20% stall rate)
 *   VLIW DSP:   IPC ~2-5 (for 8-issue VLIW, efficiency ~25-60%)
 *               Lower VLIW efficiency due to difficulty filling all slots
 * ============================================================================ */

double dsp_pipeline_ipc(const dsp_pipeline_t *pipe, uint64_t total_instructions)
{
    if (!pipe || pipe->total_cycles == 0) return 0.0;
    return (double)total_instructions / (double)pipe->total_cycles;
}

double dsp_pipeline_efficiency(const dsp_pipeline_t *pipe, double ideal_ipc)
{
    if (!pipe || ideal_ipc <= 0.0) return 0.0;

    /* Efficiency based on stall ratio */
    if (pipe->total_cycles == 0) return 0.0;

    /* Usable cycles = total_cycles - stall_count */
    uint64_t usable_cycles = pipe->total_cycles;
    if (pipe->stall_count < usable_cycles) {
        usable_cycles -= pipe->stall_count;
    } else {
        usable_cycles = 0;
    }

    double actual_ipc = 0.0;
    if (pipe->total_cycles > 0) {
        actual_ipc = 1.0 - (double)pipe->stall_count / (double)pipe->total_cycles;
    }
    return actual_ipc / ideal_ipc;
}

double dsp_pipeline_stall_rate(const dsp_pipeline_t *pipe, uint64_t total_instructions)
{
    if (!pipe || total_instructions == 0) return 0.0;
    return (double)pipe->stall_count / (double)total_instructions;
}

/* ============================================================================
 * L5: Software Pipelining
 *
 * Software pipelining is a compiler technique for VLIW DSPs (especially
 * TI C6000) that reorganizes loops to maximize pipeline utilization.
 *
 * The loop is split into three phases:
 *   Prologue: fill the pipeline (first II-1 iterations)
 *   Kernel: steady state (executes at rate II)
 *   Epilogue: drain the pipeline (last II-1 iterations)
 *
 * Minimum Iteration Interval (MII):
 *   RecMII: constrained by recurrence (carried dependence chain length)
 *   ResMII: constrained by resource usage (max use of any functional unit)
 *   MII = max(RecMII, ResMII)
 *
 * Reference: Rau, "Iterative Modulo Scheduling", HP Labs, 1994
 *            Texas Instruments, "TMS320C6000 Optimizing Compiler", SPRU187
 * ============================================================================ */

size_t dsp_software_pipeline_mii(const dsp_pipeline_t *pipe,
                                  const dsp_instruction_t *loop_body,
                                  size_t body_count)
{
    if (!pipe || !loop_body || body_count == 0) return 0;

    /* Count resource usage per functional unit type */
    size_t mac_count = 0;
    size_t alu_count = 0;
    size_t load_count = 0;
    size_t store_count = 0;

    for (size_t i = 0; i < body_count; i++) {
        switch (loop_body[i].opcode) {
            case DSP_OP_MAC:
            case DSP_OP_DMAC:
                mac_count++;
                break;
            case DSP_OP_ADD:
            case DSP_OP_SUB:
            case DSP_OP_MUL:
            case DSP_OP_SHIFT:
            case DSP_OP_ABS:
            case DSP_OP_NEG:
                alu_count++;
                break;
            case DSP_OP_LOAD:
                load_count++;
                break;
            case DSP_OP_STORE:
                store_count++;
                break;
            default:
                break;
        }
    }

    /* ResMII: max usage of any resource type
     * Assume 1 of each functional unit for conservative estimate */
    size_t res_mii = mac_count;
    if (alu_count > res_mii) res_mii = alu_count;
    if (load_count > res_mii) res_mii = load_count;
    if (store_count > res_mii) res_mii = store_count;
    if (res_mii == 0) res_mii = 1;

    /* RecMII: longest dependence chain (simplified: count MAC dependencies) */
    size_t rec_mii = 1;  /* Minimum 1 cycle between dependent MACs */
    /* In reality, RecMII is the longest recurrence cycle in the dependence graph */

    return (res_mii > rec_mii) ? res_mii : rec_mii;
}

size_t dsp_software_pipeline_schedule(const dsp_pipeline_t *pipe,
                                       const dsp_instruction_t *loop_body,
                                       size_t body_count,
                                       dsp_instruction_t **schedule,
                                       size_t *sched_count)
{
    if (!pipe || !loop_body || body_count == 0 || !schedule || !sched_count) return 0;

    size_t mii = dsp_software_pipeline_mii(pipe, loop_body, body_count);
    if (mii == 0) return 0;

    /* Prologue: II-1 stages, each filling the pipeline more
     * Kernel: (trip_count - (II-1)) stages at full rate
     * Epilogue: II-1 stages, draining the pipeline
     *
     * For simplicity, we just replicate the kernel body at the MII rate.
     * Real modulo schedulers use modulo variable expansion. */

    /* Total schedule size: prologue + kernel + epilogue for a conservative bound */
    size_t total_sched = body_count * 3;  /* 3x expansion for prologue/kernel/epilogue */
    dsp_instruction_t *sched = (dsp_instruction_t *)calloc(total_sched, sizeof(dsp_instruction_t));
    if (!sched) return 0;

    /* Copy loop body into schedule (simplified: just the kernel) */
    memcpy(sched, loop_body, body_count * sizeof(dsp_instruction_t));

    *schedule = sched;
    *sched_count = body_count;

    return mii;
}
