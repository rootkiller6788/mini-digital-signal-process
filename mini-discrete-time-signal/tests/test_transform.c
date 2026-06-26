/**
 * @file test_transform.c
 * @brief Tests for DTFT, Z-transform, frequency response
 */
#include "dtsignal_transform.h"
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

static void test_dtft_unit_sample(void) {
    TEST("DTFT of unit sample: X(e^{j*omega}) = 1");
    dtsignal_real_t *delta = dtsignal_unit_sample(1, 0);
    for (int k = 0; k < 10; k++) {
        double omega = 2.0 * M_PI * k / 10.0;
        double complex X = dtsignal_dtft_eval(delta, omega);
        ASSERT_NEAR(cabs(X), 1.0, 1e-12, "|DTFT(delta)| != 1");
        ASSERT_NEAR(creal(X), 1.0, 1e-12, "DTFT(delta) should be real and = 1");
    }
    dtsignal_free_real(delta);
    PASS();
}

static void test_dtft_dc_signal(void) {
    TEST("DTFT of DC: X(e^{j*0}) = N, X(e^{j*pi}) = 0");
    int N = 10;
    dtsignal_real_t *dc = dtsignal_create_real(N);
    for (int i = 0; i < N; i++) dc->data[i] = 1.0;

    double complex X0 = dtsignal_dtft_eval(dc, 0.0);
    ASSERT_NEAR(creal(X0), (double)N, 1e-10, "DC at omega=0 should be N");
    ASSERT_NEAR(cimag(X0), 0.0, 1e-10, "DC imaginary should be 0");

    /* At omega=pi, alternating signs: sum (-1)^n = 0 for even N */
    double complex Xpi = dtsignal_dtft_eval(dc, M_PI);
    ASSERT_NEAR(cabs(Xpi), 0.0, 1e-10, "alternating sum should cancel");

    dtsignal_free_real(dc);
    PASS();
}

static void test_parseval_verification(void) {
    TEST("Parseval theorem verification for DTFT");
    dtsignal_real_t *x = dtsignal_create_real(16);
    for (int i = 0; i < 16; i++) x->data[i] = sin(2.0 * M_PI * i / 16.0);
    double err = dtsignal_verify_parseval_dtft(x);
    ASSERT_TRUE(err < 1e-12, "Parseval verification failed");
    dtsignal_free_real(x);
    PASS();
}

static void test_impulse_response(void) {
    TEST("impulse response of FIR filter");
    /* Simple 3-tap moving average: y[n] = (x[n] + x[n-1] + x[n-2])/3 */
    dtsignal_filter_coeff_t coeff;
    double b[3] = {1.0/3.0, 1.0/3.0, 1.0/3.0};
    double a[1] = {1.0};
    coeff.b = b; coeff.a = a; coeff.nb = 3; coeff.na = 1;

    dtsignal_real_t *h = dtsignal_impulse_response(&coeff, 6);
    ASSERT_TRUE(h != NULL, "impulse response failed");
    ASSERT_NEAR(h->data[0], 1.0/3.0, 1e-12, "h[0]");
    ASSERT_NEAR(h->data[1], 1.0/3.0, 1e-12, "h[1]");
    ASSERT_NEAR(h->data[2], 1.0/3.0, 1e-12, "h[2]");
    ASSERT_NEAR(h->data[3], 0.0, 1e-12, "h[3] should be 0 (FIR)");
    dtsignal_free_real(h);
    PASS();
}

static void test_step_response(void) {
    TEST("step response of first-order IIR");
    /* y[n] = 0.5*y[n-1] + x[n], H(z) = 1/(1-0.5*z^{-1}) */
    dtsignal_filter_coeff_t coeff;
    double b[1] = {1.0};
    double a[2] = {1.0, -0.5};
    coeff.b = b; coeff.a = a; coeff.nb = 1; coeff.na = 2;

    dtsignal_real_t *s = dtsignal_step_response(&coeff, 10);
    ASSERT_TRUE(s != NULL, "step response failed");
    /* s[inf] = H(e^{j*0}) = 1/(1-0.5) = 2.0 */
    ASSERT_NEAR(s->data[9], 2.0, 0.01, "steady-state gain should be ~2.0");
    /* s[0] = h[0] = 1 */
    ASSERT_NEAR(s->data[0], 1.0, 1e-12, "s[0] should be h[0] = b[0] = 1");
    dtsignal_free_real(s);
    PASS();
}

static void test_stability_check(void) {
    TEST("BIBO stability from pole locations");
    dtsignal_filter_coeff_t coeff;
    double b[1] = {1.0};
    double a_stable[3] = {1.0, -1.4, 0.48};     /* poles at 0.6, 0.8 ? stable */
    double a_unstable[3] = {1.0, -1.4, -0.48};   /* one pole > 1 ? unstable */

    coeff.b = b; coeff.nb = 1;
    coeff.a = a_stable; coeff.na = 3;
    dtsignal_pole_zero_t *pz_s = dtsignal_pole_zero_analysis(&coeff);
    ASSERT_TRUE(pz_s != NULL, "pole-zero analysis failed");
    ASSERT_TRUE(dtsignal_is_stable_from_poles(pz_s), "stable system misclassified");
    free(pz_s->poles); free(pz_s->zeros); free(pz_s);

    coeff.a = a_unstable;
    dtsignal_pole_zero_t *pz_u = dtsignal_pole_zero_analysis(&coeff);
    ASSERT_TRUE(!dtsignal_is_stable_from_poles(pz_u), "unstable system misclassified as stable");
    free(pz_u->poles); free(pz_u->zeros); free(pz_u);
    PASS();
}

int main(void) {
    printf("=== Test: dtsignal_transform ===\n");
    test_dtft_unit_sample();
    test_dtft_dc_signal();
    test_parseval_verification();
    test_impulse_response();
    test_step_response();
    test_stability_check();
    printf("\nResults: %d/%d tests passed\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
