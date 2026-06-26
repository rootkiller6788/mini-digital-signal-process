/**
 * @file test_sequence.c
 * @brief Tests for dtsignal_sequence ? sequence operations
 */
#include "dtsignal_sequence.h"
#include "dtsignal_types.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static int tests_run = 0;
static int tests_passed = 0;
#define TEST(name) do { tests_run++; printf("  %-50s", name); } while(0)
#define PASS() do { tests_passed++; printf("PASS\n"); } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); } while(0)
#define ASSERT_TRUE(cond, msg) do { if (!(cond)) { FAIL(msg); return; } } while(0)
#define ASSERT_NEAR(a, b, tol, msg) do { if (fabs((a)-(b)) > (tol)) { printf("FAIL: %s (%.12f vs %.12f)\n", msg, a, b); return; } } while(0)

static void test_create_free(void) {
    TEST("create/free real sequence");
    dtsignal_real_t *x = dtsignal_create_real(100);
    ASSERT_TRUE(x != NULL, "create failed");
    ASSERT_TRUE(x->length == 100, "length mismatch");
    for (int i = 0; i < 100; i++) ASSERT_TRUE(x->data[i] == 0.0, "not zero-initialized");
    dtsignal_free_real(x);
    PASS();
}

static void test_unit_sample(void) {
    TEST("unit sample (delta) generation");
    dtsignal_real_t *x = dtsignal_unit_sample(10, 5);
    ASSERT_TRUE(x != NULL, "create failed");
    ASSERT_TRUE(x->data[5] == 1.0, "delta[5] should be 1");
    ASSERT_TRUE(x->data[0] == 0.0, "delta[0] should be 0");
    ASSERT_TRUE(x->data[9] == 0.0, "delta[9] should be 0");
    dtsignal_free_real(x);
    PASS();
}

static void test_unit_step(void) {
    TEST("unit step generation");
    dtsignal_real_t *x = dtsignal_unit_step(10, 3);
    ASSERT_TRUE(x != NULL, "create failed");
    ASSERT_TRUE(x->data[0] == 0.0, "u[0] should be 0");
    ASSERT_TRUE(x->data[2] == 0.0, "u[2] should be 0");
    ASSERT_TRUE(x->data[3] == 1.0, "u[3] should be 1");
    ASSERT_TRUE(x->data[9] == 1.0, "u[9] should be 1");
    dtsignal_free_real(x);
    PASS();
}

static void test_sinusoid(void) {
    TEST("sinusoid generation");
    int N = 100;
    double A = 2.0, omega0 = 0.1 * M_PI, phi = M_PI / 4.0;
    dtsignal_real_t *x = dtsignal_sinusoid(N, A, omega0, phi);
    ASSERT_TRUE(x != NULL, "create failed");
    ASSERT_NEAR(x->data[0], A * cos(phi), 1e-12, "x[0] incorrect");
    ASSERT_NEAR(x->data[50], A * cos(omega0 * 50 + phi), 1e-12, "x[50] incorrect");

    /* Check peak amplitude */
    double peak = dtsignal_peak_amplitude(x);
    ASSERT_NEAR(peak, A, 0.05, "peak amplitude incorrect");
    dtsignal_free_real(x);
    PASS();
}

static void test_energy_power(void) {
    TEST("energy and power computation");
    /* Energy of unit sample: 1^2 = 1 */
    dtsignal_real_t *imp = dtsignal_unit_sample(10, 3);
    ASSERT_NEAR(dtsignal_energy(imp), 1.0, 1e-12, "impulse energy should be 1");
    ASSERT_NEAR(dtsignal_power(imp), 0.1, 1e-12, "impulse power should be 0.1");

    /* Energy of unit step (10 samples starting at 0): sum 1^2 = 10 */
    dtsignal_real_t *step = dtsignal_unit_step(10, 0);
    ASSERT_NEAR(dtsignal_energy(step), 10.0, 1e-12, "step energy should be 10");

    /* RMS of DC offset: sqrt(A^2) = |A| */
    dtsignal_real_t *dc = dtsignal_create_real(5);
    for (int i = 0; i < 5; i++) dc->data[i] = 3.0;
    ASSERT_NEAR(dtsignal_rms(dc), 3.0, 1e-12, "RMS of DC should be 3");

    dtsignal_free_real(imp);
    dtsignal_free_real(step);
    dtsignal_free_real(dc);
    PASS();
}

static void test_shift(void) {
    TEST("time shift operation");
    dtsignal_real_t *x = dtsignal_unit_sample(10, 3);
    dtsignal_real_t *delayed = dtsignal_shift(x, 2);   /* delay by 2 ? impulse at n=5 */
    ASSERT_TRUE(delayed != NULL, "shift failed");
    ASSERT_NEAR(delayed->data[5], 1.0, 1e-12, "delayed impulse at wrong position");
    ASSERT_NEAR(delayed->data[3], 0.0, 1e-12, "should be zero at original position");

    dtsignal_real_t *advanced = dtsignal_shift(x, -1);  /* advance by 1 ? impulse at n=2 */
    ASSERT_NEAR(advanced->data[2], 1.0, 1e-12, "advanced impulse at wrong position");

    dtsignal_free_real(x);
    dtsignal_free_real(delayed);
    dtsignal_free_real(advanced);
    PASS();
}

static void test_add_multiply(void) {
    TEST("sequence addition and multiplication");
    dtsignal_real_t *x1 = dtsignal_create_real(5);
    dtsignal_real_t *x2 = dtsignal_create_real(5);
    for (int i = 0; i < 5; i++) { x1->data[i] = (double)i; x2->data[i] = (double)(i * 2); }

    dtsignal_real_t *sum = dtsignal_add(x1, x2);
    ASSERT_TRUE(sum != NULL, "add failed");
    for (int i = 0; i < 5; i++)
        ASSERT_NEAR(sum->data[i], (double)(i * 3), 1e-12, "addition incorrect");

    dtsignal_real_t *prod = dtsignal_multiply(x1, x2);
    for (int i = 0; i < 5; i++)
        ASSERT_NEAR(prod->data[i], (double)(i * i * 2), 1e-12, "multiplication incorrect");

    dtsignal_free_real(x1); dtsignal_free_real(x2);
    dtsignal_free_real(sum); dtsignal_free_real(prod);
    PASS();
}

static void test_even_odd(void) {
    TEST("even-odd decomposition");
    int N = 6;
    dtsignal_real_t *x = dtsignal_create_real(N);
    for (int i = 0; i < N; i++) x->data[i] = (double)(i + 1);

    dtsignal_real_t *xe = dtsignal_create_real(N);
    dtsignal_real_t *xo = dtsignal_create_real(N);

    int rc = dtsignal_even_odd_decompose(x, xe, xo);
    ASSERT_TRUE(rc == DTSIGNAL_OK, "decomposition failed");

    /* Verify x[n] = xe[n] + xo[n] */
    for (int i = 0; i < N; i++) {
        ASSERT_NEAR(x->data[i], xe->data[i] + xo->data[i], 1e-12, "decomposition sum mismatch");
    }
    /* Verify xe is symmetric: xe[n] == xe[N-1-n] */
    for (int i = 0; i < N/2; i++) {
        ASSERT_NEAR(xe->data[i], xe->data[N-1-i], 1e-12, "even part not symmetric");
    }
    /* Verify xo is antisymmetric: xo[n] == -xo[N-1-n] */
    for (int i = 0; i < N/2; i++) {
        ASSERT_NEAR(xo->data[i], -xo->data[N-1-i], 1e-12, "odd part not antisymmetric");
    }

    dtsignal_free_real(x); dtsignal_free_real(xe); dtsignal_free_real(xo);
    PASS();
}

static void test_upsample_downsample(void) {
    TEST("upsample and downsample");
    dtsignal_real_t *x = dtsignal_create_real(4);
    for (int i = 0; i < 4; i++) x->data[i] = (double)(i + 1);  /* [1,2,3,4] */

    /* Upsample by 2 */
    dtsignal_real_t *up = dtsignal_upsample(x, 2);
    ASSERT_TRUE(up != NULL && up->length == 8, "upsample length");
    ASSERT_NEAR(up->data[0], 1.0, 1e-12, "up[0]");
    ASSERT_NEAR(up->data[1], 0.0, 1e-12, "up[1] should be zero");
    ASSERT_NEAR(up->data[2], 2.0, 1e-12, "up[2]");
    ASSERT_NEAR(up->data[4], 3.0, 1e-12, "up[4]");
    ASSERT_NEAR(up->data[6], 4.0, 1e-12, "up[6]");

    /* Downsample by 2 ? should recover original */
    dtsignal_real_t *down = dtsignal_downsample(up, 2);
    ASSERT_TRUE(down != NULL && down->length == 4, "downsample length");
    for (int i = 0; i < 4; i++)
        ASSERT_NEAR(down->data[i], x->data[i], 1e-12, "downsample recovery");

    dtsignal_free_real(x); dtsignal_free_real(up); dtsignal_free_real(down);
    PASS();
}

static void test_accumulate_difference(void) {
    TEST("accumulate and first difference");
    dtsignal_real_t *x = dtsignal_create_real(5);
    for (int i = 0; i < 5; i++) x->data[i] = 1.0;  /* constant signal */

    /* Accumulate: y[n] = sum x[k] ? y = [1,2,3,4,5] */
    dtsignal_real_t *acc = dtsignal_accumulate(x);
    for (int i = 0; i < 5; i++)
        ASSERT_NEAR(acc->data[i], (double)(i + 1), 1e-12, "accumulate");

    /* Difference of accumulated = original */
    dtsignal_real_t *diff = dtsignal_difference(acc);
    for (int i = 0; i < 5; i++)
        ASSERT_NEAR(diff->data[i], x->data[i], 1e-12, "difference(accumulate) != x");

    dtsignal_free_real(x); dtsignal_free_real(acc); dtsignal_free_real(diff);
    PASS();
}

static void test_chirp(void) {
    TEST("chirp signal generation");
    dtsignal_real_t *chirp = dtsignal_chirp(100, 1.0, 100.0, 1000.0, 8000.0);
    ASSERT_TRUE(chirp != NULL, "chirp create failed");
    ASSERT_TRUE(chirp->length == 100, "chirp length");
    /* First sample should be at f0 */
    ASSERT_NEAR(chirp->data[0], 1.0, 1e-12, "chirp[0]");  /* cos(0) = 1 with phi=0 */
    dtsignal_free_real(chirp);
    PASS();
}

int main(void) {
    printf("=== Test: dtsignal_sequence ===\n");
    test_create_free();
    test_unit_sample();
    test_unit_step();
    test_sinusoid();
    test_energy_power();
    test_shift();
    test_add_multiply();
    test_even_odd();
    test_upsample_downsample();
    test_accumulate_difference();
    test_chirp();

    printf("\nResults: %d/%d tests passed\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
