/**
 * @file dsp_instruction_set.h
 * @brief DSP Instruction Set Architecture - Operation Codes and Execution Model
 *
 * Reference: Lapsley et al., "DSP Processor Fundamentals", IEEE Press, 1997, Ch.3
 *            Texas Instruments, "TMS320C6000 CPU and Instruction Set Reference Guide"
 *
 * @defgroup L1-Definitions
 * - Instruction: atomic DSP operation executed in one (or more) cycles
 * - Opcode: binary encoding of an instruction
 * - Addressing mode: how operands are located (register, immediate, indirect)
 * - Parallel instruction: multiple operations encoded in one instruction word
 * - VLIW: Very Long Instruction Word - multiple independent ops per cycle
 *
 * @defgroup L2-CoreConcepts
 * - Load-Store architecture: ALU ops only on registers, separate memory ops
 * - Instruction-level parallelism: independent ops executed simultaneously
 * - Conditional execution: predicated instructions avoid branches
 * - Delayed branches: branch takes effect after N cycles (N = delay slots)
 */

#ifndef DSP_INSTRUCTION_SET_H
#define DSP_INSTRUCTION_SET_H

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>
#include "dsp_processor_arch.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L1: DSP Instruction Types
 * ============================================================================ */

typedef enum {
    DSP_OP_NOP      = 0,
    DSP_OP_MAC      = 1,
    DSP_OP_ADD      = 2,
    DSP_OP_SUB      = 3,
    DSP_OP_MUL      = 4,
    DSP_OP_LOAD     = 5,
    DSP_OP_STORE    = 6,
    DSP_OP_MOV      = 7,
    DSP_OP_CMP      = 8,
    DSP_OP_BRANCH   = 9,
    DSP_OP_CALL     = 10,
    DSP_OP_RET      = 11,
    DSP_OP_LOOP     = 12,
    DSP_OP_SHIFT    = 13,
    DSP_OP_AND      = 14,
    DSP_OP_OR       = 15,
    DSP_OP_XOR      = 16,
    DSP_OP_ABS      = 17,
    DSP_OP_NEG      = 18,
    DSP_OP_SAT      = 19,
    DSP_OP_RND      = 20,
    DSP_OP_DMUL     = 21,
    DSP_OP_DMAC     = 22,
    DSP_OP_AGU_INC  = 23,
    DSP_OP_AGU_CIRC = 24,
    DSP_OP_AGU_BREV = 25,
} dsp_opcode_t;

typedef enum {
    DSP_ADDR_REGISTER     = 0,
    DSP_ADDR_IMMEDIATE    = 1,
    DSP_ADDR_INDIRECT     = 2,
    DSP_ADDR_POSTINC      = 3,
    DSP_ADDR_PREDEC       = 4,
    DSP_ADDR_CIRCULAR     = 5,
    DSP_ADDR_BITREV       = 6,
    DSP_ADDR_INDEXED      = 7,
    DSP_ADDR_DISPLACEMENT = 8,
} dsp_addr_mode_t;

/* ============================================================================
 * L1: Instruction Encoding
 * ============================================================================ */

typedef struct {
    dsp_opcode_t    opcode;
    dsp_addr_mode_t src1_mode;
    dsp_addr_mode_t src2_mode;
    dsp_addr_mode_t dst_mode;
    int             src1_reg;
    int             src2_reg;
    int             dst_reg;
    double          immediate1;
    double          immediate2;
    int             mem_addr;
    bool            is_parallel;
    uint32_t        encoding;
} dsp_instruction_t;

#define DSP_VLIW_MAX_SLOTS 8

typedef struct {
    dsp_instruction_t slots[DSP_VLIW_MAX_SLOTS];
    size_t            num_slots;
    uint32_t          address;
    bool              is_execute_packet;
} dsp_vliw_packet_t;

/* ============================================================================
 * L2: Instruction Decode and Execute
 * ============================================================================ */

dsp_instruction_t dsp_decode(uint32_t encoding);
uint32_t dsp_encode(const dsp_instruction_t *inst);
size_t dsp_execute(dsp_exec_state_t *state, const dsp_instruction_t *inst);
size_t dsp_execute_vliw(dsp_exec_state_t *state, const dsp_vliw_packet_t *packet);

/* ============================================================================
 * L3: Instruction-Level Parallelism Analysis
 * ============================================================================ */

bool dsp_can_parallelize(const dsp_instruction_t *a, const dsp_instruction_t *b);
size_t dsp_analyze_hazards(const dsp_instruction_t *insts, size_t count, size_t *hazards);
size_t dsp_generate_fir_loop(dsp_instruction_t *insts, size_t max_insts, size_t N);

/* ============================================================================
 * L5: Performance Metrics
 * ============================================================================ */

double dsp_compute_cpi(const dsp_processor_spec_t *spec,
                        const dsp_instruction_t *insts, size_t count);
double dsp_estimate_mips(const dsp_processor_spec_t *spec, double cpi);

#ifdef __cplusplus
}
#endif

#endif /* DSP_INSTRUCTION_SET_H */
