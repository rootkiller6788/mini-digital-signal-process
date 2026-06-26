/**
 * @file test_fixed_point.c
 * @brief Tests for DSP Fixed-Point Arithmetic and Addressing
 */
#include "dsp_fixed_point.h"
#include "dsp_addressing.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

static int passed = 0, failed = 0;

#define T(msg) printf("  TEST: %s ... ", msg)
#define P() do { printf("PASS\n"); passed++; } while(0)
#define F(m) do { printf("FAIL: %s\n", m); failed++; } while(0)
#define C(c,m) do { if(c) P(); else F(m); } while(0)
#define CEQ(a,b,m) do { if((a)==(b)) P(); else {printf("FAIL: %s (%zu!=%zu)\n",m,(size_t)(a),(size_t)(b));failed++;}} while(0)
#define CDBL(a,b,t,m) do { if(fabs((a)-(b))<(t)) P(); else {printf("FAIL: %s (%.6f!=%.6f)\n",m,a,b);failed++;}} while(0)

static void test_qformat_step(void) {
    T("Q-format step size");
    dsp_qformat_t q15 = {1, 15, 16, true};
    double step = dsp_qformat_step(&q15);
    CDBL(step, 1.0/32768.0, 1e-9, "Q1.15 step should be 2^-15");
}

static void test_qformat_max_min(void) {
    T("Q-format max/min values");
    dsp_qformat_t q15 = {1, 15, 16, true};
    double maxv = dsp_qformat_max(&q15);
    double minv = dsp_qformat_min(&q15);
    C(maxv > 0.99 && maxv < 1.0, "Q1.15 max ~ 0.999969");
    C(minv == -1.0, "Q1.15 min should be -1.0");
}

static void test_float_to_fixed_roundtrip(void) {
    T("Float <-> fixed roundtrip");
    dsp_qformat_t q15 = {1, 15, 16, true};
    dsp_fixed_t fx = dsp_float_to_fixed(0.5, q15, DSP_ROUND_NEAREST, DSP_OVERFLOW_SATURATE);
    double back = dsp_fixed_to_float(fx);
    CDBL(back, 0.5, 1e-4, "0.5 roundtrip in Q1.15");
}

static void test_fixed_add(void) {
    T("Fixed-point addition");
    dsp_qformat_t q15 = {1, 15, 16, true};
    dsp_fixed_t a = dsp_float_to_fixed(0.25, q15, DSP_ROUND_NEAREST, DSP_OVERFLOW_SATURATE);
    dsp_fixed_t b = dsp_float_to_fixed(0.5, q15, DSP_ROUND_NEAREST, DSP_OVERFLOW_SATURATE);
    dsp_fixed_t c = dsp_fixed_add(a, b, DSP_OVERFLOW_SATURATE);
    double val = dsp_fixed_to_float(c);
    CDBL(val, 0.75, 1e-4, "0.25+0.5 in Q1.15");
}

static void test_fixed_mul(void) {
    T("Fixed-point multiplication");
    dsp_qformat_t q15 = {1, 15, 16, true};
    dsp_fixed_t a = dsp_float_to_fixed(0.5, q15, DSP_ROUND_NEAREST, DSP_OVERFLOW_SATURATE);
    dsp_fixed_t b = dsp_float_to_fixed(0.5, q15, DSP_ROUND_NEAREST, DSP_OVERFLOW_SATURATE);
    dsp_fixed_t c = dsp_fixed_mul(a, b, &q15, DSP_ROUND_NEAREST, DSP_OVERFLOW_SATURATE);
    double val = dsp_fixed_to_float(c);
    CDBL(val, 0.25, 1e-3, "0.5*0.5 in Q1.15");
}

static void test_fixed_mac(void) {
    T("Fixed-point MAC");
    dsp_qformat_t q8 = {8, 8, 16, true};
    dsp_fixed_t acc = dsp_float_to_fixed(0.0, q8, DSP_ROUND_NEAREST, DSP_OVERFLOW_SATURATE);
    dsp_fixed_t a = dsp_float_to_fixed(0.2, q8, DSP_ROUND_NEAREST, DSP_OVERFLOW_SATURATE);
    dsp_fixed_t b = dsp_float_to_fixed(0.3, q8, DSP_ROUND_NEAREST, DSP_OVERFLOW_SATURATE);
    dsp_fixed_mac(&acc, a, b, DSP_OVERFLOW_SATURATE);
    double val = dsp_fixed_to_float(acc);
    CDBL(val, 0.06, 1e-2, "MAC: 0.2*0.3");
}

static void test_quantization_noise(void) {
    T("Quantization noise variance");
    dsp_qformat_t q15 = {1, 15, 16, true};
    double var = dsp_quantization_noise_variance(&q15);
    C(var > 0.0, "noise variance should be positive");
    C(var < 1e-8, "Q1.15 noise variance should be small");
}

static void test_sqnr(void) {
    T("SQNR computation");
    dsp_qformat_t q15 = {1, 15, 16, true};
    double sqnr = dsp_sqnr(&q15, 0.7071);  /* RMS of full-scale sine */
    C(sqnr > 80.0, "SQNR for 16-bit should be > 80 dB");
    C(sqnr < 100.0, "SQNR for 16-bit should be < 100 dB");
}

static void test_dynamic_range(void) {
    T("Fixed-point dynamic range");
    dsp_qformat_t q15 = {1, 15, 16, true};
    double dr = dsp_fixed_dynamic_range_db(&q15);
    CDBL(dr, 90.3, 1.0, "Q1.15 DR ~ 90.3 dB");
}

static void test_fixed_fir(void) {
    T("Fixed-point FIR filter");
    dsp_qformat_t q15 = {1, 15, 16, true};
    /* Simple 3-tap moving average */
    dsp_fixed_t coeff[3];
    coeff[0] = dsp_float_to_fixed(1.0/3.0, q15, DSP_ROUND_NEAREST, DSP_OVERFLOW_SATURATE);
    coeff[1] = dsp_float_to_fixed(1.0/3.0, q15, DSP_ROUND_NEAREST, DSP_OVERFLOW_SATURATE);
    coeff[2] = dsp_float_to_fixed(1.0/3.0, q15, DSP_ROUND_NEAREST, DSP_OVERFLOW_SATURATE);

    double x[] = {1.0, 1.0, 1.0, 0.0, 0.0};
    double y[5];
    dsp_fixed_fir(coeff, 3, x, 5, y, q15, q15, DSP_ROUND_NEAREST, DSP_OVERFLOW_SATURATE);
    CDBL(y[2], 1.0, 1e-3, "FIR output at steady state ~ 1.0");
}

static void test_quantization_error_measure(void) {
    T("Quantization error measurement");
    dsp_qformat_t q15 = {1, 15, 16, true};
    double src[] = {0.1, 0.2, 0.3, 0.4, 0.5};
    double dst[5];
    double err = dsp_quantization_error(src, dst, 5, q15, DSP_ROUND_NEAREST);
    C(err >= 0.0, "RMS error should be non-negative");
    C(err < 1e-4, "RMS error should be small for Q1.15");
}

static void test_rounding_modes(void) {
    T("Rounding mode comparison");
    dsp_qformat_t q8 = {8, 8, 16, true};
    dsp_fixed_t t = dsp_float_to_fixed(0.3333, q8, DSP_ROUND_TRUNCATE, DSP_OVERFLOW_SATURATE);
    dsp_fixed_t n = dsp_float_to_fixed(0.3333, q8, DSP_ROUND_NEAREST, DSP_OVERFLOW_SATURATE);
    double vt = dsp_fixed_to_float(t);
    double vn = dsp_fixed_to_float(n);
    C(fabs(vn - 0.3333) <= fabs(vt - 0.3333), "nearest should be at least as good as truncate");
}

/* Addressing tests */
static void test_cbuf_alloc_free(void) {
    T("Circular buffer alloc/free");
    dsp_circular_buffer_t *cb = dsp_cbuf_alloc(64);
    C(cb != NULL, "allocation should succeed");
    C(cb->N == 64, "size should be 64");
    dsp_cbuf_free(cb);
}

static void test_cbuf_write_read(void) {
    T("Circular buffer write/read");
    dsp_circular_buffer_t *cb = dsp_cbuf_alloc(8);
    for (int i = 0; i < 10; i++) dsp_cbuf_write(cb, (double)i);
    double v = dsp_cbuf_read_delayed(cb, 0);
    CDBL(v, 9.0, 1e-10, "latest should be 9");
    v = dsp_cbuf_read_delayed(cb, 7);
    CDBL(v, 2.0, 1e-10, "7 back should be 2");
    dsp_cbuf_free(cb);
}

static void test_cbuf_fir(void) {
    T("Circular buffer FIR");
    dsp_circular_buffer_t *cb = dsp_cbuf_alloc(4);
    dsp_cbuf_write(cb, 1.0);
    dsp_cbuf_write(cb, 1.0);
    dsp_cbuf_write(cb, 1.0);
    dsp_cbuf_write(cb, 1.0);
    double coeff[] = {0.25, 0.25, 0.25, 0.25};
    double out = dsp_cbuf_fir(coeff, 4, cb);
    CDBL(out, 1.0, 1e-10, "moving average of [1,1,1,1] should be 1.0");
    dsp_cbuf_free(cb);
}

static void test_bit_reverse(void) {
    T("Bit-reverse addressing");
    C(dsp_bit_reverse(0, 3) == 0, "0<->0");
    C(dsp_bit_reverse(1, 3) == 4, "001<->100");
    C(dsp_bit_reverse(3, 3) == 6, "011<->110");
    C(dsp_bit_reverse(7, 3) == 7, "111<->111");
}

static void test_bit_reverse_table(void) {
    T("Bit-reverse table generation");
    size_t *table = dsp_bit_reverse_table(4);
    C(table != NULL, "table should be allocated");
    C(table[0] == 0, "table[0] should be 0");
    C(table[1] == 8, "table[1] should be 8 for 4 bits");
    C(table[15] == 15, "table[15] should be 15");
    free(table);
}

static void test_bit_reverse_permute(void) {
    T("Bit-reverse permutation");
    double data[8];
    for (int i = 0; i < 8; i++) data[i] = (double)i;
    dsp_bit_reverse_permute(data, 8);
    C(data[0] == 0.0, "0 stays at 0");
    C(data[1] == 4.0, "1<->4");
    C(data[3] == 6.0, "3<->6");
}

static void test_modulo_address(void) {
    T("Modulo addressing");
    C(dsp_modulo_address(0x1000, 5, 4) == 0x1001, "5%%4=1, so 0x1000+1=0x1001");
    C(dsp_modulo_address(0x1000, 4, 4) == 0x1000, "4%%4=0");
}

static void test_is_power_of_two(void) {
    T("Power-of-two check");
    C(dsp_is_power_of_two(1), "1 is power of 2");
    C(dsp_is_power_of_two(2), "2 is power of 2");
    C(dsp_is_power_of_two(1024), "1024 is power of 2");
    C(!dsp_is_power_of_two(0), "0 is not power of 2");
    C(!dsp_is_power_of_two(3), "3 is not power of 2");
    C(!dsp_is_power_of_two(100), "100 is not power of 2");
}

static void test_agu_post_modify(void) {
    T("AGU post-modify addressing");
    size_t base = 0x1000;
    size_t addr = dsp_agu_post_modify(&base, 0, 8, 16, true);
    C(addr == 0x1008, "post-modify should increment");
    C(base == 0x1008, "base should be updated");
}

static void test_agu_cycles_saved(void) {
    T("AGU cycles saved calculation");
    double saved = dsp_agu_cycles_saved(256, 48000.0, 30);
    C(saved > 1e8, "should save hundreds of millions of cycles");
}

static void test_fir_buffer_size(void) {
    T("FIR buffer size calculation");
    size_t sz = dsp_fir_buffer_size(256, 64);
    C(sz >= 256, "buffer should fit filter");
    C(sz == 64 + 256 - 1, "overlap-save size");
}

static void test_block_float(void) {
    T("Block floating-point roundtrip");
    double data[] = {100.0, 200.0, -150.0, 50.0, 0.0};
    dsp_block_float_t *bf = dsp_block_float_from_double(data, 5);
    C(bf != NULL, "block float creation");
    double out[5];
    dsp_block_float_to_double(bf, out);
    for (int i = 0; i < 5; i++) {
        if (fabs(out[i] - data[i]) > 1.0) { F("roundtrip error too large"); goto done; }
    }
    P();
done:
    dsp_block_float_free(bf);
}

static void test_overflow_saturation(void) {
    T("Overflow saturation");
    dsp_qformat_t q8 = {8, 8, 16, true};
    dsp_fixed_t fx = dsp_float_to_fixed(1000.0, q8, DSP_ROUND_NEAREST, DSP_OVERFLOW_SATURATE);
    double val = dsp_fixed_to_float(fx);
    C(val <= dsp_qformat_max(&q8), "saturated value should not exceed max");
}

static void test_different_qformat_conversion(void) {
    T("Q-format conversion");
    dsp_qformat_t q15 = {1, 15, 16, true};
    dsp_qformat_t q31 = {1, 31, 32, true};
    dsp_fixed_t a = dsp_float_to_fixed(0.5, q15, DSP_ROUND_NEAREST, DSP_OVERFLOW_SATURATE);
    dsp_fixed_t b = dsp_fixed_convert(a, q31, DSP_ROUND_NEAREST, DSP_OVERFLOW_SATURATE);
    double val = dsp_fixed_to_float(b);
    CDBL(val, 0.5, 1e-6, "0.5 converted from Q15 to Q31");
}

static void test_null_safety(void) {
    T("NULL pointer safety");
    dsp_qformat_step(NULL);
    dsp_quantization_noise_variance(NULL);
    dsp_apply_quantization(NULL, 10, (dsp_qformat_t){1,15,16,true}, DSP_ROUND_NEAREST);
    dsp_quantization_error(NULL, NULL, 0, (dsp_qformat_t){1,15,16,true}, DSP_ROUND_NEAREST);
    dsp_cbuf_write(NULL, 1.0);
    dsp_cbuf_free(NULL);
    dsp_bit_reverse_permute(NULL, 0);
    P();
}

int main(void) {
    printf("=== DSP Fixed-Point & Addressing Tests ===\n\n");

    printf("-- Q-Format Basics --\n");
    test_qformat_step();
    test_qformat_max_min();
    test_dynamic_range();

    printf("\n-- Float <-> Fixed Conversion --\n");
    test_float_to_fixed_roundtrip();
    test_different_qformat_conversion();
    test_rounding_modes();

    printf("\n-- Fixed-Point Arithmetic --\n");
    test_fixed_add();
    test_fixed_mul();
    test_fixed_mac();

    printf("\n-- Quantization Analysis --\n");
    test_quantization_noise();
    test_sqnr();
    test_quantization_error_measure();

    printf("\n-- Fixed-Point FIR --\n");
    test_fixed_fir();

    printf("\n-- Overflow --\n");
    test_overflow_saturation();

    printf("\n-- Block Floating-Point --\n");
    test_block_float();

    printf("\n-- Circular Buffer --\n");
    test_cbuf_alloc_free();
    test_cbuf_write_read();
    test_cbuf_fir();

    printf("\n-- Bit-Reversed Addressing --\n");
    test_bit_reverse();
    test_bit_reverse_table();
    test_bit_reverse_permute();

    printf("\n-- Modulo Addressing --\n");
    test_modulo_address();
    test_is_power_of_two();
    test_agu_post_modify();

    printf("\n-- Performance Analysis --\n");
    test_agu_cycles_saved();
    test_fir_buffer_size();

    printf("\n-- NULL Safety --\n");
    test_null_safety();

    printf("\n=== Results: %d passed, %d failed ===\n", passed, failed);
    return failed > 0 ? 1 : 0;
}
