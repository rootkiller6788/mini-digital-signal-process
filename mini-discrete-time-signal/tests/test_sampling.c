/**
 * @file test_sampling.c - Tests for sampling, quantization, reconstruction
 */
#include "dtsignal_sampling.h"
#include "dtsignal_sequence.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static int tests_run = 0, tests_passed = 0;
#define TEST(n) do { tests_run++; printf("  %-50s", n); } while(0)
#define PASS() do { tests_passed++; printf("PASS\n"); } while(0)
#define FAIL(m) do { printf("FAIL: %s\n", m); } while(0)
#define ASSERT_TRUE(c, m) do { if(!(c)){FAIL(m);return;} }while(0)
#define ASSERT_NEAR(a,b,t,m) do {if(fabs((a)-(b))>(t)){printf("FAIL: %s (%.12f vs %.12f)\n",m,a,b);return;}}while(0)

static void test_nyquist_analysis(void) {
    TEST("Nyquist analysis: f_max=5000, fs=8000 = undersampled");
    dtsignal_nyquist_result_t r = dtsignal_nyquist_analysis(5000.0, 8000.0);
    ASSERT_TRUE(r.is_undersampled, "should be undersampled");
    ASSERT_NEAR(r.nyquist_rate, 10000.0, 1e-10, "Nyquist rate wrong");
    r = dtsignal_nyquist_analysis(5000.0, 44100.0);
    ASSERT_TRUE(!r.is_undersampled, "should NOT be undersampled");
    PASS();
}

static void test_aliased_frequency(void) {
    TEST("aliased frequency: 8kHz at 10kHz = 2kHz");
    double fa = dtsignal_aliased_frequency(8000.0, 10000.0);
    ASSERT_NEAR(fa, 2000.0, 1e-10, "aliased freq wrong");
    PASS();
}

static void test_quantization(void) {
    TEST("8-bit quantization SNR approx 49.9 dB");
    dtsignal_quantizer_t q = dtsignal_quantizer_init(8, 1.0);
    ASSERT_NEAR(q.delta, 2.0/255.0, 1e-12, "delta wrong");
    dtsignal_real_t *x = dtsignal_sample_sinusoid(1000, 10000.0, 50.0, 0.9, 0.0);
    dtsignal_real_t *xq = dtsignal_quantize_uniform(x, &q);
    ASSERT_TRUE(xq != NULL, "quantization failed");
    double sqnr = dtsignal_sqnr(x, xq);
    double theo = dtsignal_sqnr_theoretical(8);
    ASSERT_TRUE(sqnr > theo - 3.0, "SQNR too low");
    dtsignal_free_real(x); dtsignal_free_real(xq);
    PASS();
}

static void test_zoh_foh(void) {
    TEST("ZOH and FOH reconstruction");
    dtsignal_real_t *x = dtsignal_create_real(5);
    for (int i = 0; i < 5; i++) x->data[i] = (double)i;
    dtsignal_real_t *zoh = dtsignal_zoh_reconstruct(x, 4);
    ASSERT_TRUE(zoh && zoh->length == 20, "ZOH length wrong");
    dtsignal_real_t *foh = dtsignal_foh_reconstruct(x, 4);
    ASSERT_TRUE(foh && foh->length == 20, "FOH length wrong");
    dtsignal_free_real(x); dtsignal_free_real(zoh); dtsignal_free_real(foh);
    PASS();
}

int main(void) {
    printf("=== Test: dtsignal_sampling ===\n");
    test_nyquist_analysis();
    test_aliased_frequency();
    test_quantization();
    test_zoh_foh();
    printf("\nResults: %d/%d tests passed\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
