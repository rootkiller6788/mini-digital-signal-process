/**
 * @file test_processor.c
 * @brief Tests for DSP Processor Architecture
 *
 * Tests cover: processor specification, MAC operations, real-time constraints,
 * instruction encode/decode, pipeline hazards, and performance analysis.
 */
#include "dsp_processor_arch.h"
#include "dsp_instruction_set.h"
#include "dsp_pipeline.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) printf("  TEST: %s ... ", name)
#define PASS() do { printf("PASS\n"); tests_passed++; } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); tests_failed++; } while(0)
#define CHECK(cond, msg) do { if (cond) PASS(); else FAIL(msg); } while(0)
#define CHECK_EQ(a, b, msg) do { if ((a) == (b)) PASS(); else { printf("FAIL: %s (got %zu, expected %zu)\n", msg, (size_t)(a), (size_t)(b)); tests_failed++; } } while(0)
#define CHECK_DBL(a, b, tol, msg) do { if (fabs((a)-(b)) < (tol)) PASS(); else { printf("FAIL: %s (got %.6f, expected %.6f)\n", msg, a, b); tests_failed++; } } while(0)

/* ============================================================================
 * L1: Processor Specification Tests
 * ============================================================================ */

static void test_get_spec_valid(void)
{
    TEST("get_spec valid model");
    const dsp_processor_spec_t *spec = dsp_get_spec(DSP_MODEL_TI_C6000);
    CHECK(spec != NULL, "spec should not be NULL");
}

static void test_get_spec_invalid(void)
{
    TEST("get_spec invalid model");
    const dsp_processor_spec_t *spec = dsp_get_spec((dsp_model_t)999);
    CHECK(spec == NULL, "invalid model should return NULL");
}

static void test_all_models(void)
{
    TEST("all 7 models non-NULL");
    bool ok = true;
    for (int m = 0; m <= DSP_MODEL_GENERIC; m++) {
        if (dsp_get_spec((dsp_model_t)m) == NULL) ok = false;
    }
    CHECK(ok, "all models should be defined");
}

static void test_ti_c6000_spec(void)
{
    TEST("TI C6000 spec sanity");
    const dsp_processor_spec_t *spec = dsp_get_spec(DSP_MODEL_TI_C6000);
    CHECK(spec->arch == ARCH_VLIW, "TI C6000 should be VLIW");
    CHECK(spec->is_floating_point == true, "TI C6000 should be floating-point");
    CHECK(spec->mac.has_dual_mac == true, "TI C6000 should have dual-MAC");
    CHECK(spec->clock_mhz > 0.0, "clock should be positive");
}

/* ============================================================================
 * L2: Execution State Tests
 * ============================================================================ */

static void test_exec_init_free(void)
{
    TEST("exec_init and exec_free");
    const dsp_processor_spec_t *spec = dsp_get_spec(DSP_MODEL_GENERIC);
    dsp_exec_state_t *state = dsp_exec_init(spec);
    CHECK(state != NULL, "exec_init should succeed");
    CHECK(state->num_regs == 16, "should have 16 registers");
    CHECK(state->cycle_count == 0, "cycle count should be 0");
    dsp_exec_free(state);
    /* Should not crash */
    PASS();
}

static void test_exec_init_null(void)
{
    TEST("exec_init with NULL spec");
    dsp_exec_state_t *state = dsp_exec_init(NULL);
    CHECK(state == NULL, "NULL spec should return NULL");
}

static void test_exec_reset(void)
{
    TEST("exec_reset clears state");
    const dsp_processor_spec_t *spec = dsp_get_spec(DSP_MODEL_GENERIC);
    dsp_exec_state_t *state = dsp_exec_init(spec);
    assert(state);
    state->cycle_count = 100;
    state->accumulator = 42.0;
    state->overflow = true;
    dsp_exec_reset(state);
    CHECK(state->cycle_count == 0, "cycle count should reset");
    CHECK(state->accumulator == 0.0, "accumulator should reset");
    CHECK(state->overflow == false, "overflow flag should reset");
    dsp_exec_free(state);
}

/* ============================================================================
 * L2: MAC Operation Tests
 * ============================================================================ */

static void test_mac_basic(void)
{
    TEST("MAC basic operation");
    const dsp_processor_spec_t *spec = dsp_get_spec(DSP_MODEL_GENERIC);
    dsp_exec_state_t *state = dsp_exec_init(spec);
    assert(state);

    /* mac: acc += 2.0 * 3.0 = 6.0 */
    dsp_mac(state, 2.0, 3.0);
    CHECK_DBL(state->accumulator, 6.0, 1e-10, "2*3 should equal 6");

    /* mac: acc += 4.0 * 0.5 = 2.0 -> total = 8.0 */
    dsp_mac(state, 4.0, 0.5);
    CHECK_DBL(state->accumulator, 8.0, 1e-10, "6+2 should equal 8");

    CHECK(state->cycle_count == 2, "should have 2 cycle counts");
    dsp_exec_free(state);
}

static void test_mac_null(void)
{
    TEST("MAC with NULL state");
    dsp_mac(NULL, 1.0, 1.0);
    PASS();  /* Should not crash */
}

static void test_dual_mac(void)
{
    TEST("Dual MAC operation");
    const dsp_processor_spec_t *spec = dsp_get_spec(DSP_MODEL_GENERIC);
    dsp_exec_state_t *state = dsp_exec_init(spec);
    assert(state);

    /* dual_mac: acc += 1*2 + 3*4 = 14 */
    dsp_dual_mac(state, 1.0, 2.0, 3.0, 4.0);
    CHECK_DBL(state->accumulator, 14.0, 1e-10, "1*2+3*4 should equal 14");
    CHECK(state->cycle_count == 1, "dual MAC should count as 1 cycle");
    dsp_exec_free(state);
}

static void test_zero_overhead_loop(void)
{
    TEST("Zero-overhead loop cycle count");
    const dsp_processor_spec_t *spec = dsp_get_spec(DSP_MODEL_GENERIC);
    dsp_exec_state_t *state = dsp_exec_init(spec);
    assert(state);

    uint64_t cycles = dsp_zero_overhead_loop(state, 100, 3);
    CHECK_EQ(cycles, 300, "100 * 3 should be 300 cycles");
    CHECK_EQ(state->cycle_count, 300, "state cycle count should match");
    dsp_exec_free(state);
}

/* ============================================================================
 * L4: Real-Time Constraint Tests
 * ============================================================================ */

static void test_meets_realtime_pass(void)
{
    TEST("realtime constraint satisfied");
    const dsp_processor_spec_t *spec = dsp_get_spec(DSP_MODEL_GENERIC);
    /* 100 MHz clock, 100 cycles/sample, 48 kHz -> needs 4.8 MHz -> PASS */
    bool ok = dsp_meets_realtime(spec, 100, 48000.0);
    CHECK(ok, "100 MHz should handle 100 cycles at 48 kHz");
}

static void test_meets_realtime_fail(void)
{
    TEST("realtime constraint violated");
    const dsp_processor_spec_t *spec = dsp_get_spec(DSP_MODEL_GENERIC);
    /* 100 MHz clock, 10000 cycles/sample, 48 kHz -> needs 480 MHz -> FAIL */
    bool ok = dsp_meets_realtime(spec, 10000, 48000.0);
    CHECK(!ok, "100 MHz cannot handle 10000 cycles at 48 kHz");
}

static void test_fir_cycle_count(void)
{
    TEST("FIR cycle count computation");
    const dsp_processor_spec_t *spec = dsp_get_spec(DSP_MODEL_GENERIC);
    uint64_t cycles = dsp_fir_cycle_count(spec, 256);
    /* Single-MAC with zero-overhead loop: 256*3+2 = 770 */
    CHECK(cycles > 0, "FIR cycle count should be positive");
    CHECK(cycles <= 256 * 6, "FIR cycle count should be bounded");
}

static void test_mac_utilization(void)
{
    TEST("MAC utilization computation");
    const dsp_processor_spec_t *spec = dsp_get_spec(DSP_MODEL_GENERIC);
    /* 100 MMACS, 1000 MACs in 1000 cycles at 100 MHz -> 1e-5 seconds
     * peak MACs in that time = 100e6 * 1e-5 = 1000 */
    double util = dsp_mac_utilization(spec, 500, 1000);
    CHECK(util >= 0.0 && util <= 1.0, "utilization should be in [0,1]");
}

/* ============================================================================
 * L2: Instruction Encode/Decode Tests
 * ============================================================================ */

static void test_encode_decode_roundtrip(void)
{
    TEST("instruction encode/decode roundtrip");
    dsp_instruction_t inst;
    memset(&inst, 0, sizeof(inst));
    inst.opcode = DSP_OP_MAC;
    inst.src1_mode = DSP_ADDR_POSTINC;
    inst.src2_mode = DSP_ADDR_POSTINC;
    inst.src1_reg = 4;
    inst.src2_reg = 5;
    inst.dst_reg = 6;

    uint32_t enc = dsp_encode(&inst);
    dsp_instruction_t decoded = dsp_decode(enc);

    CHECK(decoded.opcode == DSP_OP_MAC, "opcode should survive roundtrip");
    CHECK(decoded.src1_reg == 4, "src1_reg should survive roundtrip");
    CHECK(decoded.src2_reg == 5, "src2_reg should survive roundtrip");
    CHECK(decoded.dst_reg == 6, "dst_reg should survive roundtrip");
}

static void test_execute_add(void)
{
    TEST("execute ADD instruction");
    const dsp_processor_spec_t *spec = dsp_get_spec(DSP_MODEL_GENERIC);
    dsp_exec_state_t *state = dsp_exec_init(spec);
    assert(state);

    state->reg_file[1] = 3.0;
    state->reg_file[2] = 4.0;

    dsp_instruction_t inst;
    memset(&inst, 0, sizeof(inst));
    inst.opcode = DSP_OP_ADD;
    inst.src1_reg = 1;
    inst.src2_reg = 2;
    inst.dst_reg = 3;
    inst.src1_mode = DSP_ADDR_REGISTER;
    inst.src2_mode = DSP_ADDR_REGISTER;

    dsp_execute(state, &inst);
    CHECK_DBL(state->reg_file[3], 7.0, 1e-10, "3+4 should equal 7");
    dsp_exec_free(state);
}

static void test_generate_fir_loop(void)
{
    TEST("generate FIR loop instruction sequence");
    dsp_instruction_t insts[260];
    size_t count = dsp_generate_fir_loop(insts, 260, 256);
    CHECK(count > 0, "should generate instructions");
    CHECK(insts[0].opcode == DSP_OP_LOOP, "first instruction should be LOOP");
    CHECK(insts[1].opcode == DSP_OP_MAC, "second instruction should be MAC");
    dsp_exec_free(NULL);  /* no-op, just for coverage */
}

/* ============================================================================
 * L3: Pipeline Tests
 * ============================================================================ */

static void test_pipeline_alloc_free(void)
{
    TEST("pipeline alloc and free");
    const dsp_processor_spec_t *spec = dsp_get_spec(DSP_MODEL_GENERIC);
    dsp_exec_state_t *state = dsp_exec_init(spec);
    assert(state);

    dsp_pipeline_t *pipe = dsp_pipeline_alloc(5, state);
    CHECK(pipe != NULL, "pipeline alloc should succeed");
    CHECK(pipe->num_stages == 5, "should have 5 stages");
    CHECK(pipe->total_cycles == 0, "initial cycles should be 0");

    dsp_pipeline_free(pipe);
    dsp_exec_free(state);
}

static void test_pipeline_advance_empty(void)
{
    TEST("pipeline advance empty");
    const dsp_processor_spec_t *spec = dsp_get_spec(DSP_MODEL_GENERIC);
    dsp_exec_state_t *state = dsp_exec_init(spec);
    assert(state);
    dsp_pipeline_t *pipe = dsp_pipeline_alloc(5, state);

    size_t completed = dsp_pipeline_advance(pipe);
    CHECK(completed == 0, "no instruction should complete");
    CHECK(pipe->total_cycles == 1, "cycle should advance");

    dsp_pipeline_free(pipe);
    dsp_exec_free(state);
}

static void test_pipeline_inject_and_advance(void)
{
    TEST("pipeline inject and advance through stages");
    const dsp_processor_spec_t *spec = dsp_get_spec(DSP_MODEL_GENERIC);
    dsp_exec_state_t *state = dsp_exec_init(spec);
    assert(state);
    dsp_pipeline_t *pipe = dsp_pipeline_alloc(5, state);

    dsp_instruction_t inst;
    memset(&inst, 0, sizeof(inst));
    inst.opcode = DSP_OP_NOP;

    dsp_pipeline_inject(pipe, &inst, 0x100);
    CHECK(pipe->stages[0].valid == true, "fetch stage should be valid");
    CHECK(pipe->stages[0].pc == 0x100, "PC should be set");

    /* Advance through all 5 stages */
    for (int i = 0; i < 5; i++) {
        dsp_pipeline_advance(pipe);
    }
    /* After 5 advances, the NOP should have completed */
    CHECK(pipe->total_cycles == 5, "should have 5 cycles");
    CHECK(pipe->stages[0].valid == false, "fetch stage should be empty");

    dsp_pipeline_free(pipe);
    dsp_exec_free(state);
}

static void test_pipeline_flush(void)
{
    TEST("pipeline flush clears all stages");
    const dsp_processor_spec_t *spec = dsp_get_spec(DSP_MODEL_GENERIC);
    dsp_exec_state_t *state = dsp_exec_init(spec);
    assert(state);
    dsp_pipeline_t *pipe = dsp_pipeline_alloc(5, state);

    dsp_instruction_t inst;
    memset(&inst, 0, sizeof(inst));
    inst.opcode = DSP_OP_NOP;

    /* Fill pipeline */
    for (int i = 0; i < 3; i++) {
        dsp_pipeline_inject(pipe, &inst, 0x100 + (uint32_t)i);
        dsp_pipeline_advance(pipe);
    }

    dsp_pipeline_flush(pipe);
    CHECK(pipe->flush_count == 1, "flush counter should increment");

    for (size_t i = 0; i < pipe->num_stages; i++) {
        CHECK(pipe->stages[i].valid == false, "all stages should be invalid after flush");
    }

    dsp_pipeline_free(pipe);
    dsp_exec_free(state);
}

/* ============================================================================
 * L3: Hazard Detection Tests
 * ============================================================================ */

static void test_raw_hazard_detect(void)
{
    TEST("RAW hazard detection");
    dsp_pipe_register_t producer, consumer;
    memset(&producer, 0, sizeof(producer));
    memset(&consumer, 0, sizeof(consumer));

    producer.valid = true;
    producer.instruction.dst_reg = 3;
    producer.instruction.opcode = DSP_OP_ADD;

    consumer.valid = true;
    consumer.instruction.src1_reg = 3;  /* reads r3 that producer writes */
    consumer.instruction.src1_mode = DSP_ADDR_REGISTER;
    consumer.instruction.opcode = DSP_OP_MUL;

    dsp_hazard_type_t hazard = dsp_detect_hazard(&producer, &consumer);
    CHECK(hazard == DSP_HAZARD_RAW, "should detect RAW hazard");
}

static void test_no_hazard(void)
{
    TEST("no hazard between independent instructions");
    dsp_pipe_register_t producer, consumer;
    memset(&producer, 0, sizeof(producer));
    memset(&consumer, 0, sizeof(consumer));

    producer.valid = true;
    producer.instruction.dst_reg = 1;
    consumer.valid = true;
    consumer.instruction.src1_reg = 2;  /* different register */
    consumer.instruction.src1_mode = DSP_ADDR_REGISTER;
    consumer.instruction.src2_reg = 3;
    consumer.instruction.src2_mode = DSP_ADDR_REGISTER;

    dsp_hazard_type_t hazard = dsp_detect_hazard(&producer, &consumer);
    CHECK(hazard == DSP_HAZARD_NONE, "no hazard expected");
}

static void test_analyze_hazards(void)
{
    TEST("hazard analysis on instruction sequence");
    dsp_instruction_t insts[4];
    memset(insts, 0, sizeof(insts));

    /* inst 0: r3 = r1 + r2 */
    insts[0].opcode = DSP_OP_ADD;
    insts[0].dst_reg = 3;
    /* inst 1: r4 = r3 * 2  -- RAW on r3 */
    insts[1].opcode = DSP_OP_MUL;
    insts[1].src1_reg = 3;
    insts[1].src1_mode = DSP_ADDR_REGISTER;
    insts[1].dst_reg = 4;
    /* inst 2: r5 = r6 + r7  -- independent */
    insts[2].opcode = DSP_OP_ADD;
    insts[2].src1_reg = 6;
    insts[2].src1_mode = DSP_ADDR_REGISTER;
    insts[2].src2_reg = 7;
    insts[2].src2_mode = DSP_ADDR_REGISTER;
    insts[2].dst_reg = 5;

    size_t hazards = 0;
    size_t stalls = dsp_analyze_hazards(insts, 3, &hazards);
    CHECK(hazards > 0, "should detect at least one hazard");
    CHECK(stalls > 0, "should require stall cycles");
}

static void test_can_parallelize(void)
{
    TEST("instruction parallelization check");
    dsp_instruction_t a, b;
    memset(&a, 0, sizeof(a));
    memset(&b, 0, sizeof(b));

    /* Independent instructions should parallelize */
    a.opcode = DSP_OP_ADD;
    a.dst_reg = 1;
    b.opcode = DSP_OP_MUL;
    b.src1_reg = 2;
    b.src1_mode = DSP_ADDR_REGISTER;
    b.dst_reg = 3;

    bool can = dsp_can_parallelize(&a, &b);
    CHECK(can == true, "independent instructions should parallelize");

    /* RAW dependency should prevent parallelization */
    b.src1_reg = 1;  /* b reads r1 which a writes */
    can = dsp_can_parallelize(&a, &b);
    CHECK(can == false, "RAW dependency should prevent parallelization");
}

/* ============================================================================
 * L5: Performance Metrics Tests
 * ============================================================================ */

static void test_compute_cpi(void)
{
    TEST("CPI computation");
    const dsp_processor_spec_t *spec = dsp_get_spec(DSP_MODEL_GENERIC);
    dsp_instruction_t insts[3];
    memset(insts, 0, sizeof(insts));
    insts[0].opcode = DSP_OP_ADD;
    insts[0].dst_reg = 1;
    insts[1].opcode = DSP_OP_MUL;
    insts[1].src1_reg = 1;
    insts[1].src1_mode = DSP_ADDR_REGISTER;
    insts[1].dst_reg = 2;
    insts[2].opcode = DSP_OP_MAC;

    double cpi = dsp_compute_cpi(spec, insts, 3);
    CHECK(cpi >= 1.0, "CPI should be at least 1.0 for scalar DSP");
}

static void test_estimate_mips(void)
{
    TEST("MIPS estimation");
    const dsp_processor_spec_t *spec = dsp_get_spec(DSP_MODEL_GENERIC);
    double mips = dsp_estimate_mips(spec, 1.0);
    CHECK(mips > 0.0, "MIPS should be positive");
    CHECK_DBL(mips, 100.0, 1.0, "100 MHz * 1 issue / 1 CPI = 100 MIPS");
}

/* ============================================================================
 * L5: Software Pipelining Tests
 * ============================================================================ */

static void test_sw_pipeline_mii(void)
{
    TEST("software pipeline MII calculation");
    const dsp_processor_spec_t *spec = dsp_get_spec(DSP_MODEL_GENERIC);
    dsp_exec_state_t *state = dsp_exec_init(spec);
    assert(state);
    dsp_pipeline_t *pipe = dsp_pipeline_alloc(5, state);

    dsp_instruction_t loop_body[3];
    memset(loop_body, 0, sizeof(loop_body));
    loop_body[0].opcode = DSP_OP_MAC;
    loop_body[1].opcode = DSP_OP_ADD;
    loop_body[2].opcode = DSP_OP_LOAD;

    size_t mii = dsp_software_pipeline_mii(pipe, loop_body, 3);
    /* All 3 use different functional units, MII = max(1,1,1,0) = 1 */
    CHECK(mii > 0, "MII should be positive");

    dsp_pipeline_free(pipe);
    dsp_exec_free(state);
}

static void test_sw_pipeline_schedule(void)
{
    TEST("software pipeline schedule generation");
    const dsp_processor_spec_t *spec = dsp_get_spec(DSP_MODEL_GENERIC);
    dsp_exec_state_t *state = dsp_exec_init(spec);
    assert(state);
    dsp_pipeline_t *pipe = dsp_pipeline_alloc(5, state);

    dsp_instruction_t loop_body[2];
    memset(loop_body, 0, sizeof(loop_body));
    loop_body[0].opcode = DSP_OP_MAC;
    loop_body[1].opcode = DSP_OP_ADD;

    dsp_instruction_t *schedule = NULL;
    size_t sched_count = 0;
    size_t mii = dsp_software_pipeline_schedule(pipe, loop_body, 2,
                                                  &schedule, &sched_count);
    CHECK(mii > 0, "schedule MII should be positive");
    CHECK(schedule != NULL, "schedule should be allocated");
    CHECK(sched_count == 2, "should have 2 instructions");

    free(schedule);
    dsp_pipeline_free(pipe);
    dsp_exec_free(state);
}

/* ============================================================================
 * L5: Pipeline Performance Analysis Tests
 * ============================================================================ */

static void test_pipeline_ipc(void)
{
    TEST("pipeline IPC computation");
    const dsp_processor_spec_t *spec = dsp_get_spec(DSP_MODEL_GENERIC);
    dsp_exec_state_t *state = dsp_exec_init(spec);
    assert(state);
    dsp_pipeline_t *pipe = dsp_pipeline_alloc(5, state);

    /* Simulate 5 instructions through pipeline */
    dsp_instruction_t inst;
    memset(&inst, 0, sizeof(inst));
    inst.opcode = DSP_OP_NOP;

    for (int i = 0; i < 5; i++) {
        dsp_pipeline_inject(pipe, &inst, 100 + (uint32_t)i);
        dsp_pipeline_advance(pipe);
    }
    /* Drain pipeline */
    for (int i = 0; i < 5; i++) {
        dsp_pipeline_advance(pipe);
    }

    double ipc = dsp_pipeline_ipc(pipe, 5);
    CHECK(ipc > 0.0 && ipc <= 1.0, "IPC should be in (0,1]");

    dsp_pipeline_free(pipe);
    dsp_exec_free(state);
}

static void test_pipeline_efficiency(void)
{
    TEST("pipeline efficiency computation");
    const dsp_processor_spec_t *spec = dsp_get_spec(DSP_MODEL_GENERIC);
    dsp_exec_state_t *state = dsp_exec_init(spec);
    assert(state);
    dsp_pipeline_t *pipe = dsp_pipeline_alloc(5, state);

    double efficiency = dsp_pipeline_efficiency(pipe, 1.0);
    CHECK(efficiency >= 0.0 && efficiency <= 1.0, "efficiency should be in [0,1]");

    dsp_pipeline_free(pipe);
    dsp_exec_free(state);
}

/* ============================================================================
 * L4: Print Test (visual verification)
 * ============================================================================ */

static void test_print_spec(void)
{
    TEST("print_spec output");
    const dsp_processor_spec_t *spec = dsp_get_spec(DSP_MODEL_TI_C6000);
    dsp_print_spec(spec, stdout);
    PASS();  /* Visual inspection only */
}

/* ============================================================================
 * Main
 * ============================================================================ */

int main(void)
{
    printf("=== DSP Processor Architecture Tests ===\n\n");

    printf("-- L1: Processor Specifications --\n");
    test_get_spec_valid();
    test_get_spec_invalid();
    test_all_models();
    test_ti_c6000_spec();

    printf("\n-- L2: Execution State --\n");
    test_exec_init_free();
    test_exec_init_null();
    test_exec_reset();

    printf("\n-- L2: MAC Operations --\n");
    test_mac_basic();
    test_mac_null();
    test_dual_mac();
    test_zero_overhead_loop();

    printf("\n-- L4: Real-Time Constraints --\n");
    test_meets_realtime_pass();
    test_meets_realtime_fail();
    test_fir_cycle_count();
    test_mac_utilization();

    printf("\n-- L2: Instructions --\n");
    test_encode_decode_roundtrip();
    test_execute_add();
    test_generate_fir_loop();

    printf("\n-- L3: Pipeline --\n");
    test_pipeline_alloc_free();
    test_pipeline_advance_empty();
    test_pipeline_inject_and_advance();
    test_pipeline_flush();

    printf("\n-- L3: Hazard Detection --\n");
    test_raw_hazard_detect();
    test_no_hazard();
    test_analyze_hazards();
    test_can_parallelize();

    printf("\n-- L5: Performance --\n");
    test_compute_cpi();
    test_estimate_mips();
    test_sw_pipeline_mii();
    test_sw_pipeline_schedule();
    test_pipeline_ipc();
    test_pipeline_efficiency();

    printf("\n-- L4: Print --\n");
    test_print_spec();

    printf("\n=== Results: %d passed, %d failed ===\n", tests_passed, tests_failed);
    return tests_failed > 0 ? 1 : 0;
}
