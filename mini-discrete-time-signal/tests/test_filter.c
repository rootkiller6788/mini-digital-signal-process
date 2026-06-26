/**
 * @file test_filter.c - Tests for filter structures
 */
#include "dtsignal_filter.h"
#include "dtsignal_sequence.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

static int tests_run = 0, tests_passed = 0;
#define TEST(n) do { tests_run++; printf("  %-50s", n); } while(0)
#define PASS() do { tests_passed++; printf("PASS\n"); } while(0)
#define FAIL(m) do { printf("FAIL: %s\n", m); } while(0)
#define ASSERT_TRUE(c, m) do { if(!(c)){FAIL(m);return;} }while(0)
#define ASSERT_NEAR(a,b,t,m) do {if(fabs((a)-(b))>(t)){printf("FAIL: %s (%.12f vs %.12f)\n",m,a,b);return;}}while(0)

static void test_df2_moving_average(void) {
    TEST("DF2: 3-tap moving average filter");
    dtsignal_filter_coeff_t coeff;
    double b[3] = {1.0/3.0, 1.0/3.0, 1.0/3.0};
    double a[1] = {1.0};
    coeff.b = b; coeff.a = a; coeff.nb = 3; coeff.na = 1;
    dtsignal_real_t *x = dtsignal_create_real(10);
    for (int i = 0; i < 10; i++) x->data[i] = (i == 0) ? 3.0 : 0.0;
    dtsignal_real_t *y = dtsignal_filter_df2(&coeff, x);
    ASSERT_TRUE(y != NULL, "DF2 failed");
    ASSERT_NEAR(y->data[0], 1.0, 1e-12, "y[0]");
    ASSERT_NEAR(y->data[1], 1.0, 1e-12, "y[1]");
    ASSERT_NEAR(y->data[2], 1.0, 1e-12, "y[2]");
    ASSERT_NEAR(y->data[3], 0.0, 1e-12, "y[3]");
    dtsignal_free_real(x); dtsignal_free_real(y);
    PASS();
}

static void test_df1_vs_df2(void) {
    TEST("DF1 and DF2 produce identical output (IIR)");
    dtsignal_filter_coeff_t coeff;
    double b[2] = {0.5, 0.5};
    double a[2] = {1.0, -0.5};
    coeff.b = b; coeff.a = a; coeff.nb = 2; coeff.na = 2;
    dtsignal_real_t *x = dtsignal_create_real(20);
    for (int i = 0; i < 20; i++) x->data[i] = (i == 0) ? 1.0 : 0.0;
    dtsignal_real_t *y1 = dtsignal_filter_df1(&coeff, x);
    dtsignal_real_t *y2 = dtsignal_filter_df2(&coeff, x);
    ASSERT_TRUE(y1 && y2, "filter failed");
    for (int i = 0; i < 20; i++)
        ASSERT_NEAR(y1->data[i], y2->data[i], 1e-12, "DF1 != DF2");
    dtsignal_free_real(x); dtsignal_free_real(y1); dtsignal_free_real(y2);
    PASS();
}

static void test_comb_filter(void) {
    TEST("feedforward comb filter notch at DC");
    /* D=4, g=-1 => H(z)=1-z^{-4}, zeros at z=1,-1,j,-j
     * Notch at omega=0 (DC) should cancel constant signal */
    dtsignal_real_t *x = dtsignal_create_real(200);
    for (int i = 0; i < 200; i++) x->data[i] = 1.0;  /* DC = 1 */
    dtsignal_real_t *y = dtsignal_filter_comb(x, 4, -1.0, false);
    ASSERT_TRUE(y != NULL, "comb filter failed");
    /* y[n] = x[n] - x[n-4] = 1 - 1 = 0 for n >= 4 */
    double energy_in = dtsignal_energy(x);
    double energy_out = dtsignal_energy(y);
    ASSERT_TRUE(energy_out < energy_in * 0.5, "comb should strongly reduce DC");
    dtsignal_free_real(x); dtsignal_free_real(y);
    PASS();
}

static void test_resonator(void) {
    TEST("digital resonator at omega=0.5*pi, r=0.99");
    dtsignal_real_t *x = dtsignal_create_real(200);
    x->data[0] = 1.0;
    dtsignal_real_t *y = dtsignal_filter_resonator(x, 0.5*3.1415926535, 0.99);
    ASSERT_TRUE(y != NULL, "resonator failed");
    double energy_out = dtsignal_energy(y);
    ASSERT_TRUE(energy_out > 0.001, "resonator should ring");
    dtsignal_free_real(x); dtsignal_free_real(y);
    PASS();
}

int main(void) {
    printf("=== Test: dtsignal_filter ===\n");
    test_df2_moving_average();
    test_df1_vs_df2();
    test_comb_filter();
    test_resonator();
    printf("\nResults: %d/%d tests passed\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
