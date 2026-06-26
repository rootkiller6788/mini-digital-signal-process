/**
 * @file dsp_instruction_set.c
 * @brief DSP Instruction Set Architecture Implementation
 *
 * Reference: Lapsley et al., "DSP Processor Fundamentals", IEEE Press, 1997
 *            Texas Instruments, "TMS320C6000 CPU and Instruction Set Reference Guide"
 *            Hennessy & Patterson, "Computer Architecture: A Quantitative Approach"
 */

#include "dsp_instruction_set.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* ============================================================================
 * L2: Instruction Encode/Decode
 *
 * Instruction encoding (simplified 32-bit format):
 *   [31:26] opcode (6 bits)
 *   [25:22] src1_mode (4 bits)
 *   [21:18] src2_mode (4 bits)
 *   [17:14] dst_mode (4 bits)
 *   [13:10] src1_reg (4 bits)
 *   [9:6]   src2_reg (4 bits)
 *   [5:2]   dst_reg (4 bits)
 *   [1]     parallel flag
 *   [0]     unused
 *
 * This is a simplified model based on TI C6000 and ADI SHARC instruction
 * formats. Real DSP instruction encodings are ISA-specific.
 * ============================================================================ */

dsp_instruction_t dsp_decode(uint32_t encoding)
{
    dsp_instruction_t inst;
    memset(&inst, 0, sizeof(inst));

    inst.encoding = encoding;
    inst.opcode     = (dsp_opcode_t)((encoding >> 26) & 0x3F);
    inst.src1_mode  = (dsp_addr_mode_t)((encoding >> 22) & 0xF);
    inst.src2_mode  = (dsp_addr_mode_t)((encoding >> 18) & 0xF);
    inst.dst_mode   = (dsp_addr_mode_t)((encoding >> 14) & 0xF);
    inst.src1_reg   = (int)((encoding >> 10) & 0xF);
    inst.src2_reg   = (int)((encoding >> 6) & 0xF);
    inst.dst_reg    = (int)((encoding >> 2) & 0xF);
    inst.is_parallel = (encoding & 0x2) != 0;

    /* Immediate values are not encoded in this simplified format;
     * they must be set separately. */
    inst.immediate1 = 0.0;
    inst.immediate2 = 0.0;
    inst.mem_addr = 0;

    return inst;
}

uint32_t dsp_encode(const dsp_instruction_t *inst)
{
    if (!inst) return 0;

    uint32_t encoding = 0;
    encoding |= ((uint32_t)inst->opcode    & 0x3F) << 26;
    encoding |= ((uint32_t)inst->src1_mode & 0xF)  << 22;
    encoding |= ((uint32_t)inst->src2_mode & 0xF)  << 18;
    encoding |= ((uint32_t)inst->dst_mode  & 0xF)  << 14;
    encoding |= ((uint32_t)inst->src1_reg  & 0xF)  << 10;
    encoding |= ((uint32_t)inst->src2_reg  & 0xF)  << 6;
    encoding |= ((uint32_t)inst->dst_reg   & 0xF)  << 2;
    if (inst->is_parallel) encoding |= 0x2;

    return encoding;
}

/* ============================================================================
 * L2: Instruction Execution
 * ============================================================================ */

/**
 * Read operand value based on register or immediate
 */
static double read_operand(const dsp_exec_state_t *state,
                            const dsp_instruction_t *inst, int operand)
{
    if (!state || !inst || !state->reg_file) return 0.0;

    if (operand == 1) {
        if (inst->src1_mode == DSP_ADDR_IMMEDIATE) {
            return inst->immediate1;
        }
        if (inst->src1_reg >= 0 && (size_t)inst->src1_reg < state->num_regs) {
            return state->reg_file[inst->src1_reg];
        }
    } else {
        if (inst->src2_mode == DSP_ADDR_IMMEDIATE) {
            return inst->immediate2;
        }
        if (inst->src2_reg >= 0 && (size_t)inst->src2_reg < state->num_regs) {
            return state->reg_file[inst->src2_reg];
        }
    }
    return 0.0;
}

/**
 * Write result to destination register
 */
static void write_result(dsp_exec_state_t *state, const dsp_instruction_t *inst,
                          double value)
{
    if (!state || !inst || !state->reg_file) return;
    if (inst->dst_reg >= 0 && (size_t)inst->dst_reg < state->num_regs) {
        state->reg_file[inst->dst_reg] = value;
    }
}

size_t dsp_execute(dsp_exec_state_t *state, const dsp_instruction_t *inst)
{
    if (!state || !inst) return 0;

    double src1 = read_operand(state, inst, 1);
    double src2 = read_operand(state, inst, 2);
    double result = 0.0;

    switch (inst->opcode) {
        case DSP_OP_NOP:
            /* No operation: pipeline filler or delay slot */
            break;

        case DSP_OP_MAC:
            /* Multiply-Accumulate: ACC += src1 * src2 */
            dsp_mac(state, src1, src2);
            break;

        case DSP_OP_ADD:
            result = src1 + src2;
            write_result(state, inst, result);
            /* Update flags */
            state->zero = (fabs(result) < 1e-30);
            state->negative = (result < 0.0);
            state->overflow = isinf(result);
            state->cycle_count++;
            break;

        case DSP_OP_SUB:
            result = src1 - src2;
            write_result(state, inst, result);
            state->zero = (fabs(result) < 1e-30);
            state->negative = (result < 0.0);
            state->overflow = isinf(result);
            state->cycle_count++;
            break;

        case DSP_OP_MUL:
            result = src1 * src2;
            write_result(state, inst, result);
            state->zero = (fabs(result) < 1e-30);
            state->negative = (result < 0.0);
            state->overflow = isinf(result);
            state->cycle_count++;
            break;

        case DSP_OP_MOV:
            result = src1;
            write_result(state, inst, result);
            state->cycle_count++;
            break;

        case DSP_OP_CMP:
            /* Compare: set flags based on src1 - src2, no destination write */
            result = src1 - src2;
            state->zero = (fabs(result) < 1e-30);
            state->negative = (result < 0.0);
            state->carry = (src1 >= src2);
            state->cycle_count++;
            break;

        case DSP_OP_ABS:
            result = fabs(src1);
            write_result(state, inst, result);
            state->negative = false;
            state->zero = (fabs(result) < 1e-30);
            state->cycle_count++;
            break;

        case DSP_OP_NEG:
            result = -src1;
            write_result(state, inst, result);
            state->negative = (result < 0.0);
            state->zero = (fabs(result) < 1e-30);
            state->cycle_count++;
            break;

        case DSP_OP_SHIFT:
            /* Arithmetic shift: dst = src1 * 2^src2 (scaling) */
            result = src1 * pow(2.0, src2);
            write_result(state, inst, result);
            state->cycle_count++;
            break;

        case DSP_OP_AND:
            result = (double)((int64_t)src1 & (int64_t)src2);
            write_result(state, inst, result);
            state->cycle_count++;
            break;

        case DSP_OP_OR:
            result = (double)((int64_t)src1 | (int64_t)src2);
            write_result(state, inst, result);
            state->cycle_count++;
            break;

        case DSP_OP_XOR:
            result = (double)((int64_t)src1 ^ (int64_t)src2);
            write_result(state, inst, result);
            state->cycle_count++;
            break;

        case DSP_OP_DMAC:
            /* Dual MAC: two multiplies accumulate in one cycle */
            dsp_dual_mac(state, src1, src2,
                         state->reg_file[(inst->src1_reg + 1) % state->num_regs],
                         state->reg_file[(inst->src2_reg + 1) % state->num_regs]);
            break;

        case DSP_OP_BRANCH:
            /* Branch: update PC (delayed branch handled by pipeline) */
            state->pc = (uint32_t)src1;
            state->cycle_count++;
            break;

        case DSP_OP_SAT:
            /* Saturate accumulator */
            if (state->accumulator > 1.0) state->accumulator = 1.0;
            if (state->accumulator < -1.0) state->accumulator = -1.0;
            state->cycle_count++;
            break;

        case DSP_OP_RND:
            /* Round accumulator to nearest integer */
            state->accumulator = round(state->accumulator);
            state->cycle_count++;
            break;

        default:
            /* Unknown instruction treated as NOP */
            state->cycle_count++;
            break;
    }

    return 1;  /* 1 cycle for most instructions */
}

size_t dsp_execute_vliw(dsp_exec_state_t *state, const dsp_vliw_packet_t *packet)
{
    if (!state || !packet || packet->num_slots == 0) return 0;

    /* Execute all slots in parallel (VLIW semantics) */
    for (size_t i = 0; i < packet->num_slots && i < DSP_VLIW_MAX_SLOTS; i++) {
        dsp_execute(state, &packet->slots[i]);
    }

    /* VLIW: multiple instructions complete in one cycle (only count 1) */
    /* Cycle already incremented by each dsp_execute call;
     * correct by subtracting (num_slots - 1) */
    if (packet->num_slots > 1) {
        state->cycle_count -= (packet->num_slots - 1);
    }

    return 1;
}

/* ============================================================================
 * L3: Instruction-Level Parallelism Analysis
 * ============================================================================ */

/**
 * Check for data hazards between two instructions
 */
bool dsp_can_parallelize(const dsp_instruction_t *a, const dsp_instruction_t *b)
{
    if (!a || !b) return false;

    /* Cannot parallelize if b reads a register that a writes (RAW hazard) */
    if (a->dst_reg >= 0) {
        if (b->src1_reg == a->dst_reg && b->src1_mode != DSP_ADDR_IMMEDIATE) return false;
        if (b->src2_reg == a->dst_reg && b->src2_mode != DSP_ADDR_IMMEDIATE) return false;
    }

    /* Cannot parallelize if both write to same register (WAW hazard) */
    if (a->dst_reg >= 0 && b->dst_reg >= 0 && a->dst_reg == b->dst_reg) return false;

    /* Cannot parallelize if a reads a register that b writes (WAR hazard) */
    if (b->dst_reg >= 0) {
        if (a->src1_reg == b->dst_reg && a->src1_mode != DSP_ADDR_IMMEDIATE) return false;
        if (a->src2_reg == b->dst_reg && a->src2_mode != DSP_ADDR_IMMEDIATE) return false;
    }

    /* Both use MAC unit? Structural hazard */
    if (a->opcode == DSP_OP_MAC && b->opcode == DSP_OP_MAC) return false;

    return true;
}

size_t dsp_analyze_hazards(const dsp_instruction_t *insts, size_t count,
                            size_t *hazards)
{
    if (!insts || count < 2) {
        if (hazards) *hazards = 0;
        return 0;
    }

    size_t hazard_count = 0;
    size_t stall_cycles = 0;

    /* Scan consecutive instruction pairs for hazards */
    for (size_t i = 0; i < count - 1; i++) {
        /* Check RAW: instruction i writes to a register that i+1 reads */
        if (insts[i].dst_reg >= 0) {
            bool raw = false;
            if (insts[i+1].src1_reg == insts[i].dst_reg &&
                insts[i+1].src1_mode != DSP_ADDR_IMMEDIATE) raw = true;
            if (insts[i+1].src2_reg == insts[i].dst_reg &&
                insts[i+1].src2_mode != DSP_ADDR_IMMEDIATE) raw = true;

            if (raw) {
                hazard_count++;
                /* RAW needs 1 stall cycle without forwarding, 0 with forwarding */
                stall_cycles += 1;
            }
        }

        /* Check WAW: both write same register */
        if (insts[i].dst_reg >= 0 && insts[i+1].dst_reg >= 0 &&
            insts[i].dst_reg == insts[i+1].dst_reg) {
            hazard_count++;
            stall_cycles += 1;
        }

        /* Check branch delay */
        if (insts[i].opcode == DSP_OP_BRANCH || insts[i].opcode == DSP_OP_CALL) {
            hazard_count++;
            stall_cycles += 2;  /* Typical branch penalty: 2 cycles */
        }
    }

    if (hazards) *hazards = hazard_count;
    return stall_cycles;
}

/* ============================================================================
 * L5: FIR Inner Loop Generation
 *
 * This generates the canonical DSP instruction sequence for an N-tap FIR:
 *
 *   LOOP N              ; set loop counter to N
 *   MAC *AR0++%, *AR1++%, ACC  ; multiply-accumulate with circular post-increment
 *
 * In VLIW DSPs (TI C6000), this can be:
 *   [ LOOP | MAC .L1 *A4++, *A5++, A6 || LOAD .D1 *A7++, A8 ]
 *   where MAC and LOAD execute in parallel.
 *
 * The generated sequence uses 3 instructions per tap on single-MAC,
 * or 2.5 instructions per tap on dual-MAC (amortized).
 * ============================================================================ */

size_t dsp_generate_fir_loop(dsp_instruction_t *insts, size_t max_insts, size_t N)
{
    if (!insts || max_insts < 3 || N == 0) return 0;

    size_t count = 0;

    /* Instruction 0: LOOP setup (zero-overhead loop) */
    dsp_instruction_t loop_inst;
    memset(&loop_inst, 0, sizeof(loop_inst));
    loop_inst.opcode = DSP_OP_LOOP;
    loop_inst.immediate1 = (double)N;
    loop_inst.src1_mode = DSP_ADDR_IMMEDIATE;
    insts[count++] = loop_inst;

    /* Instruction 1..N: MAC with post-increment */
    for (size_t i = 0; i < N && count < max_insts; i++) {
        dsp_instruction_t mac_inst;
        memset(&mac_inst, 0, sizeof(mac_inst));
        mac_inst.opcode = DSP_OP_MAC;
        /* src1: coefficient pointer (circular buffer addressing) */
        mac_inst.src1_mode = DSP_ADDR_CIRCULAR;
        mac_inst.src1_reg = 4;   /* AR4: coefficient pointer */
        /* src2: data pointer (circular buffer addressing) */
        mac_inst.src2_mode = DSP_ADDR_CIRCULAR;
        mac_inst.src2_reg = 5;   /* AR5: data pointer */
        /* Destination implicit: accumulator */
        mac_inst.dst_reg = 6;    /* ACC */
        insts[count++] = mac_inst;
    }

    return count;
}

/* ============================================================================
 * L5: Performance Metrics
 * ============================================================================ */

double dsp_compute_cpi(const dsp_processor_spec_t *spec,
                        const dsp_instruction_t *insts, size_t count)
{
    if (!spec || !insts || count == 0) return 1.0;

    /* Estimate cycles based on instruction mix and pipeline */
    size_t hazards = 0;
    size_t stall_cycles = dsp_analyze_hazards(insts, count, &hazards);

    /* Ideal cycles: count (1 per instruction) */
    /* Actual cycles: count + stall_cycles */
    size_t actual_cycles = count + stall_cycles;

    /* For VLIW, effective CPI can be < 1 due to parallelism */
    if (spec->arch == ARCH_VLIW) {
        /* Estimate parallel instructions */
        size_t parallel_pairs = 0;
        for (size_t i = 0; i < count - 1; i++) {
            if (dsp_can_parallelize(&insts[i], &insts[i+1])) {
                parallel_pairs++;
                i++;  /* Skip the paired instruction */
            }
        }
        size_t vliw_cycles = count - parallel_pairs + stall_cycles;
        return (double)vliw_cycles / (double)count;
    }

    return (double)actual_cycles / (double)count;
}

double dsp_estimate_mips(const dsp_processor_spec_t *spec, double cpi)
{
    if (!spec || cpi <= 0.0) return 0.0;

    /* MIPS = clock_freq_MHz * issue_width / CPI */
    return spec->clock_mhz * (double)spec->pipe.issue_width / cpi;
}
