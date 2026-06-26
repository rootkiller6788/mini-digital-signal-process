/**
 * @file test_dft.c - Tests for DFT computation and properties
 */
#include "dtsignal_dft.h"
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

static void test_dft_idft_roundtrip(void) {
    TEST("DFT-IDFT roundtrip: IDFT(DFT(x)) == x");
    int N = 16;
    dtsignal_real_t *x = dtsignal_create_real(N);
    for (int i = 0; i < N; i++) x->data[i] = sin(2.0*M_PI*i/N) + 0.5*cos(6.0*M_PI*i/N);
    dtsignal_dft_result_t *X = dtsignal_dft_direct(x, N);
    ASSERT_TRUE(X != NULL, "DFT failed");
    dtsignal_complex_t Xc = {X->data, X->N};
    dtsignal_real_t *xr = dtsignal_idft_direct(&Xc, N);
    ASSERT_TRUE(xr != NULL, "IDFT failed");
    for (int i = 0; i < N; i++)
        ASSERT_NEAR(x->data[i], xr->data[i], 1e-10, "roundtrip failed");
    free(X->data); free(X);
    dtsignal_free_real(x); dtsignal_free_real(xr);
    PASS();
}

static void test_dft_dc_signal(void) {
    TEST("DFT of DC signal: X[0]=N, X[k]=0 for k>0");
    int N = 8;
    dtsignal_real_t *x = dtsignal_create_real(N);
    for (int i = 0; i < N; i++) x->data[i] = 3.0;
    dtsignal_dft_result_t *X = dtsignal_dft_direct(x, N);
    ASSERT_TRUE(X != NULL, "DFT failed");
    ASSERT_NEAR(creal(X->data[0]), 24.0, 1e-10, "DC bin");
    ASSERT_NEAR(cimag(X->data[0]), 0.0, 1e-10, "DC imaginary");
    for (int k = 1; k < N; k++)
        ASSERT_NEAR(cabs(X->data[k]), 0.0, 1e-10, "non-DC bin should be zero");
    free(X->data); free(X);
    dtsignal_free_real(x);
    PASS();
}

static void test_parseval_dft(void) {
    TEST("Parseval theorem for DFT: energy conservation");
    int N = 32;
    dtsignal_real_t *x = dtsignal_create_real(N);
    for (int i = 0; i < N; i++) x->data[i] = sin(2.0*M_PI*i/8.0) + 0.3*cos(2.0*M_PI*3*i/N);
    double err = dtsignal_dft_verify_parseval(x);
    ASSERT_TRUE(err < 1e-12, "Parseval violation");
    dtsignal_free_real(x);
    PASS();
}

static void test_linearity_dft(void) {
    TEST("DFT linearity property");
    int N = 16;
    dtsignal_real_t *x1 = dtsignal_create_real(N);
    dtsignal_real_t *x2 = dtsignal_create_real(N);
    for (int i = 0; i < N; i++) {
        x1->data[i] = sin(2.0*M_PI*i/N);
        x2->data[i] = cos(4.0*M_PI*i/N);
    }
    double err = dtsignal_dft_verify_linearity(x1, x2, 2.0, -1.5);
    ASSERT_TRUE(err < 1e-10, "DFT linearity violation");
    dtsignal_free_real(x1); dtsignal_free_real(x2);
    PASS();
}

static void test_window_functions(void) {
    TEST("window functions: Hann vs Rectangular leakage");
    int N = 64;
    dtsignal_real_t *x = dtsignal_sinusoid(N, 1.0, 2.0*M_PI*10.5/N, 0.0);
    double leak_rect = dtsignal_spectral_leakage(x, NULL);
    dtsignal_real_t *hann = dtsignal_window(WINDOW_HANN, N, 0.0);
    double leak_hann = dtsignal_spectral_leakage(x, hann);
    ASSERT_TRUE(leak_hann < leak_rect, "Hann should have less leakage");
    dtsignal_free_real(x); dtsignal_free_real(hann);
    PASS();
}

static void test_goertzel(void) {
    TEST("Goertzel algorithm: matches direct DFT");
    int N = 32;
    dtsignal_real_t *x = dtsignal_create_real(N);
    for (int i = 0; i < N; i++) x->data[i] = sin(2.0*M_PI*3*i/N);
    dtsignal_dft_result_t *X = dtsignal_dft_direct(x, N);
    for (int k = 0; k < 5; k++) {
        double complex gk = dtsignal_goertzel(x, k);
        ASSERT_NEAR(cabs(gk - X->data[k]), 0.0, 1e-8, "Goertzel != DFT");
    }
    free(X->data); free(X);
    dtsignal_free_real(x);
    PASS();
}

int main(void) {
    printf("=== Test: dtsignal_dft ===\n");
    test_dft_idft_roundtrip();
    test_dft_dc_signal();
    test_parseval_dft();
    test_linearity_dft();
    test_window_functions();
    test_goertzel();
    printf("\nResults: %d/%d tests passed\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
