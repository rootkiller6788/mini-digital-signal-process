/**
 * @file test_convolution.c ? Tests for convolution, correlation, deconvolution
 */
#include "dtsignal_convolution.h"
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

static void test_identity_convolution(void) {
    TEST("convolution with impulse = identity");
    int N = 5;
    dtsignal_real_t *x = dtsignal_create_real(N);
    for (int i = 0; i < N; i++) x->data[i] = (double)(i + 1);
    dtsignal_real_t *delta = dtsignal_unit_sample(1, 0);

    dtsignal_conv_result_t *y = dtsignal_conv_linear(x, delta);
    ASSERT_TRUE(y != NULL, "convolution failed");
    ASSERT_TRUE(y->length == x->length, "result length wrong");
    for (int i = 0; i < y->length; i++)
        ASSERT_NEAR(y->data[i], x->data[i], 1e-12, "identity convolution failed");

    free(y->data); free(y);
    dtsignal_free_real(x); dtsignal_free_real(delta);
    PASS();
}

static void test_linear_convolution_length(void) {
    TEST("linear convolution result length = M+N-1");
    dtsignal_real_t *x = dtsignal_create_real(4);
    dtsignal_real_t *h = dtsignal_create_real(3);
    for (int i = 0; i < 4; i++) x->data[i] = 1.0;
    for (int i = 0; i < 3; i++) h->data[i] = 1.0;

    dtsignal_conv_result_t *y = dtsignal_conv_linear(x, h);
    ASSERT_TRUE(y->length == 6, "length should be 4+3-1=6");
    /* Convolution of two all-ones sequences gives triangular: [1,2,3,3,2,1] */
    ASSERT_NEAR(y->data[0], 1.0, 1e-12, "y[0]");
    ASSERT_NEAR(y->data[1], 2.0, 1e-12, "y[1]");
    ASSERT_NEAR(y->data[2], 3.0, 1e-12, "y[2]");
    ASSERT_NEAR(y->data[3], 3.0, 1e-12, "y[3]");
    ASSERT_NEAR(y->data[4], 2.0, 1e-12, "y[4]");
    ASSERT_NEAR(y->data[5], 1.0, 1e-12, "y[5]");

    free(y->data); free(y);
    dtsignal_free_real(x); dtsignal_free_real(h);
    PASS();
}

static void test_circular_convolution(void) {
    TEST("circular convolution via zero-padding = linear");
    dtsignal_real_t *x = dtsignal_create_real(3);
    dtsignal_real_t *h = dtsignal_create_real(2);
    x->data[0]=1; x->data[1]=2; x->data[2]=3;
    h->data[0]=1; h->data[1]=1;

    dtsignal_conv_result_t *y_lin = dtsignal_conv_linear(x, h);
    dtsignal_conv_result_t *y_circ = dtsignal_conv_linear_via_circular(x, h);
    ASSERT_TRUE(y_lin && y_circ, "convolution failed");
    ASSERT_TRUE(y_lin->length == y_circ->length, "length mismatch");
    for (int i = 0; i < y_lin->length; i++)
        ASSERT_NEAR(y_lin->data[i], y_circ->data[i], 1e-12, "linear vs circular mismatch");

    free(y_lin->data); free(y_lin);
    free(y_circ->data); free(y_circ);
    dtsignal_free_real(x); dtsignal_free_real(h);
    PASS();
}

static void test_commutativity(void) {
    TEST("convolution commutativity: x*h == h*x");
    dtsignal_real_t *x = dtsignal_create_real(5);
    dtsignal_real_t *h = dtsignal_create_real(4);
    for (int i = 0; i < 5; i++) x->data[i] = (double)i;
    for (int i = 0; i < 4; i++) h->data[i] = (double)(i * i);

    double err = dtsignal_verify_convolution_commutative(x, h);
    ASSERT_TRUE(err < 1e-12, "commutativity violation");

    dtsignal_free_real(x); dtsignal_free_real(h);
    PASS();
}

static void test_auto_correlation(void) {
    TEST("auto-correlation: max at zero lag");
    dtsignal_real_t *x = dtsignal_create_real(10);
    for (int i = 0; i < 10; i++) x->data[i] = sin(2.0 * M_PI * i / 10.0);

    dtsignal_real_t *rxx = dtsignal_auto_correlation(x, 5);
    ASSERT_TRUE(rxx != NULL, "auto-correlation failed");
    /* rxx[0] at index max_lag should be largest */
    int center = 5;
    double r0 = rxx->data[center];
    ASSERT_TRUE(r0 > 0.0, "rxx[0] should be positive");
    for (int i = 0; i < rxx->length; i++) {
        ASSERT_TRUE(fabs(rxx->data[i]) <= r0 + 1e-12, "rxx[0] not maximum");
    }
    /* Check symmetry: rxx[l] = rxx[-l] */
    for (int l = 0; l < 5; l++) {
        ASSERT_NEAR(rxx->data[center + l], rxx->data[center - l], 1e-12, "rxx not symmetric");
    }

    dtsignal_free_real(x); dtsignal_free_real(rxx);
    PASS();
}

static void test_overlap_add(void) {
    TEST("overlap-add matches direct convolution");
    int Nx = 100, Nh = 10;
    dtsignal_real_t *x = dtsignal_create_real(Nx);
    dtsignal_real_t *h = dtsignal_create_real(Nh);
    for (int i = 0; i < Nx; i++) x->data[i] = (double)(i % 10);
    for (int i = 0; i < Nh; i++) h->data[i] = exp(-0.5 * i);

    dtsignal_conv_result_t *y_dir = dtsignal_conv_linear(x, h);
    dtsignal_conv_result_t *y_ola = dtsignal_conv_overlap_add(x, h, 20);
    ASSERT_TRUE(y_dir && y_ola, "convolution failed");
    ASSERT_TRUE(y_dir->length == y_ola->length, "length mismatch");
    for (int i = 0; i < y_dir->length; i++)
        ASSERT_NEAR(y_dir->data[i], y_ola->data[i], 1e-10, "overlap-add mismatch");

    free(y_dir->data); free(y_dir);
    free(y_ola->data); free(y_ola);
    dtsignal_free_real(x); dtsignal_free_real(h);
    PASS();
}

int main(void) {
    printf("=== Test: dtsignal_convolution ===\n");
    test_identity_convolution();
    test_linear_convolution_length();
    test_circular_convolution();
    test_commutativity();
    test_auto_correlation();
    test_overlap_add();
    printf("\nResults: %d/%d tests passed\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
