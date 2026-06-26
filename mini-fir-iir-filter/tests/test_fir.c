/**
 * @file test_fir.c
 * @brief FIR filter test suite — convolution, window design, frequency response
 *
 * Tests all core FIR filter operations with mathematical assertions.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include "../include/fir_filter.h"

#define TEST_PASS() printf("  PASS: %s\n", __func__)
#define TEST_FAIL(msg) do { printf("  FAIL: %s — %s\n", __func__, msg); return 1; } while(0)
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define EPS 1e-10
#define EPS_SOFT 1e-6

static int test_alloc_free(void)
{
    fir_filter_t *f = fir_alloc(10);
    assert(f != NULL);
    assert(f->N == 10);
    assert(f->b != NULL);
    fir_free(f);

    /* Zero-length should fail */
    fir_filter_t *f0 = fir_alloc(0);
    assert(f0 == NULL);

    TEST_PASS();
    return 0;
}

static int test_direct_convolution(void)
{
    /* Simple moving average: h = [1/3, 1/3, 1/3] */
    fir_filter_t *f = fir_alloc(3);
    f->b[0] = 1.0/3.0; f->b[1] = 1.0/3.0; f->b[2] = 1.0/3.0;

    /* Input: x = [1, 2, 3, 1, 1] with preceding zeros for history */
    double x[] = {0.0, 0.0, 1.0, 2.0, 3.0, 1.0, 1.0};
    /* Verify convolution at several offsets */
    /* x[-2..0] = [0, 0, 1], y0 = 1/3 */
    /* x[-1..1] = [0, 1, 2], y1 = 3/3 = 1 */
    /* x[0..2] = [1, 2, 3], y2 = 6/3 = 2 */
    double y2 = fir_direct_sample(f, &x[2]); /* x[0..2] */
    double y3 = fir_direct_sample(f, &x[3]); /* x[1..3] */
    double y4 = fir_direct_sample(f, &x[4]); /* x[2..4] */

    /* y[n] = (1+2+3)/3 = 2 for n=2, and similar */
    assert(fabs(y2 - 2.0) < EPS);
    assert(fabs(y3 - 2.0) < EPS);
    assert(fabs(y4 - 5.0/3.0) < EPS);

    fir_free(f);
    TEST_PASS();
    return 0;
}

static int test_direct_block(void)
{
    fir_filter_t *f = fir_alloc(3);
    f->b[0] = 1.0/3.0; f->b[1] = 1.0/3.0; f->b[2] = 1.0/3.0;

    double x[] = {1.0, 2.0, 3.0, 4.0, 5.0};
    double y[5] = {0};
    fir_direct_block(f, x, y, 5);

    /* y[0] = b0*x[0] = 1/3, y[1] = b0*x[1]+b1*x[0] = 2/3+1/3=1,
       y[2] = 3/3+2/3+1/3=2, y[3] = 4/3+3/3+2/3=3, y[4]=5/3+4/3+3/3=4 */
    assert(fabs(y[0] - 1.0/3.0) < EPS);
    assert(fabs(y[1] - 1.0) < EPS);
    assert(fabs(y[2] - 2.0) < EPS);
    assert(fabs(y[3] - 3.0) < EPS);
    assert(fabs(y[4] - 4.0) < EPS);

    fir_free(f);
    TEST_PASS();
    return 0;
}

static int test_frequency_response_dc(void)
{
    /* At DC (omega=0), H(0) = sum of all coefficients */
    fir_filter_t *f = fir_alloc(5);
    for (size_t i = 0; i < 5; i++) f->b[i] = 0.2; /* Normalized average */

    double complex H0 = fir_frequency_response(f, 0.0);
    assert(fabs(creal(H0) - 1.0) < EPS);
    assert(fabs(cimag(H0) - 0.0) < EPS);

    fir_free(f);
    TEST_PASS();
    return 0;
}

static int test_linear_phase_classification(void)
{
    /* Type I: symmetric, odd length */
    fir_filter_t *f1 = fir_alloc(5);
    f1->b[0] = 1.0; f1->b[1] = 2.0; f1->b[2] = 3.0; f1->b[3] = 2.0; f1->b[4] = 1.0;
    assert(fir_classify_phase_type(f1) == FIR_TYPE_I);
    fir_free(f1);

    /* Type III: antisymmetric, odd length */
    fir_filter_t *f3 = fir_alloc(5);
    f3->b[0] = -1.0; f3->b[1] = -2.0; f3->b[2] = 0.0; f3->b[3] = 2.0; f3->b[4] = 1.0;
    assert(fir_classify_phase_type(f3) == FIR_TYPE_III);
    fir_free(f3);

    TEST_PASS();
    return 0;
}

static int test_window_generation(void)
{
    size_t N = 5;
    double *w = (double *)malloc(N * sizeof(double));

    /* Rectangular window: all ones */
    fir_compute_window(w, N, WINDOW_RECTANGULAR, 0.0);
    for (size_t i = 0; i < N; i++) assert(fabs(w[i] - 1.0) < EPS);

    /* Hamming: endpoints are 0.08, center is 1.0 */
    fir_compute_window(w, N, WINDOW_HAMMING, 0.0);
    assert(fabs(w[0] - 0.08) < EPS);      /* Hamming endpoint */
    assert(fabs(w[N/2] - 1.0) < EPS_SOFT); /* Hamming peak */

    free(w);
    TEST_PASS();
    return 0;
}

static int test_window_lowpass_design(void)
{
    /* Design a lowpass FIR with window method */
    fir_spec_t spec = {
        .wp = 0.4 * M_PI,
        .ws = 0.6 * M_PI,
        .passband_ripple_db = 0.1,
        .stopband_atten_db = 40.0,
        .sample_rate = 1000.0
    };

    fir_filter_t *f = fir_design_window(&spec, 21, WINDOW_HAMMING, 0.0);
    assert(f != NULL);
    assert(f->N == 21);

    /* DC gain should be approximately 1 */
    double complex H0 = fir_frequency_response(f, 0.0);
    assert(fabs(creal(H0) - 1.0) < 0.01);

    /* At Nyquist, should be attenuated */
    double complex Hpi = fir_frequency_response(f, M_PI);
    assert(cabs(Hpi) < 0.01);

    /* Check linear phase type */
    assert(fir_classify_phase_type(f) == FIR_TYPE_I);

    fir_free(f);
    TEST_PASS();
    return 0;
}

static int test_energy_parseval(void)
{
    fir_filter_t *f = fir_alloc(4);
    f->b[0] = 1.0; f->b[1] = 2.0; f->b[2] = 2.0; f->b[3] = 1.0;

    double energy = fir_energy(f);
    double expected = 1.0 + 4.0 + 4.0 + 1.0; /* = 10 */
    assert(fabs(energy - expected) < EPS);

    fir_free(f);
    TEST_PASS();
    return 0;
}

static int test_group_delay_linear_phase(void)
{
    /* For linear-phase FIR, group delay should be (N-1)/2 constant */
    fir_filter_t *f = fir_alloc(7);
    /* Symmetric (Type I) */
    f->b[0] = 0.1; f->b[1] = 0.2; f->b[2] = 0.3; f->b[3] = 0.4;
    f->b[4] = 0.3; f->b[5] = 0.2; f->b[6] = 0.1;

    size_t n_pts = 64;
    double *delay = (double *)malloc(n_pts * sizeof(double));
    fir_group_delay(f, delay, n_pts);

    /* Check delay is approximately constant = 3.0 */
    for (size_t i = 10; i < n_pts - 10; i++) {
        /* Skip band edges where numerical issues occur */
        if (delay[i] > 0) {
            assert(fabs(delay[i] - 3.0) < 0.1);
        }
    }

    free(delay);
    fir_free(f);
    TEST_PASS();
    return 0;
}

static int test_hilbert_design(void)
{
    fir_filter_t *f = fir_design_hilbert(11);
    assert(f != NULL);
    assert(fir_classify_phase_type(f) == FIR_TYPE_III);

    /* Hilbert transformer: H(0) = 0 (antisymmetric) */
    double complex H0 = fir_frequency_response(f, 1e-8);
    assert(cabs(H0) < 0.01);

    fir_free(f);
    TEST_PASS();
    return 0;
}

static int test_state_streaming(void)
{
    fir_filter_t *f = fir_alloc(3);
    f->b[0] = 0.25; f->b[1] = 0.5; f->b[2] = 0.25;

    fir_state_t *st = fir_state_alloc(3);
    assert(st != NULL);

    /* Process block 1 */
    double x1[] = {1.0, 0.0, 0.0};
    double y1[3];
    fir_streaming(f, st, x1, y1, 3);
    /* y1[0] = 0.25*1 = 0.25, y1[1] = 0.25*0+0.5*1=0.5, y1[2] = 0.25*0+0.5*0+0.25*1=0.25 */
    assert(fabs(y1[0] - 0.25) < EPS);
    assert(fabs(y1[1] - 0.5) < EPS);
    assert(fabs(y1[2] - 0.25) < EPS);

    /* Process block 2 (state should carry over) */
    double x2[] = {2.0, 0.0, 0.0};
    double y2[3];
    fir_streaming(f, st, x2, y2, 3);
    /* State from block 1: last two inputs were [0.0, 0.0] */
    assert(fabs(y2[0] - 0.5) < EPS); /* 0.25*2 + 0.5*0 + 0.25*0 */

    fir_state_free(st);
    fir_free(f);
    TEST_PASS();
    return 0;
}

static int test_order_estimation(void)
{
    fir_spec_t spec = {
        .wp = 0.4 * M_PI,
        .ws = 0.5 * M_PI,
        .passband_ripple_db = 0.1,
        .stopband_atten_db = 60.0,
        .sample_rate = 1000.0
    };

    size_t N = fir_estimate_order_kaiser(&spec);
    /* With 60 dB attenuation and Δω=0.1π, order should be substantial */
    assert(N > 10);
    /* Should produce odd length */
    assert(N % 2 == 1);

    TEST_PASS();
    return 0;
}

static int test_differentiator_design(void)
{
    fir_filter_t *f = fir_design_differentiator(9);
    assert(f != NULL);
    /* Type III: antisymmetric, odd length */
    assert(fir_classify_phase_type(f) == FIR_TYPE_III);

    /* Differentiator: H(0) = 0 */
    double complex H0 = fir_frequency_response(f, 1e-8);
    assert(cabs(H0) < 0.1);

    fir_free(f);
    TEST_PASS();
    return 0;
}

int main(void)
{
    printf("=== FIR Filter Tests ===\n");
    int failures = 0;
    failures += test_alloc_free();
    failures += test_direct_convolution();
    failures += test_direct_block();
    failures += test_frequency_response_dc();
    failures += test_linear_phase_classification();
    failures += test_window_generation();
    failures += test_window_lowpass_design();
    failures += test_energy_parseval();
    failures += test_group_delay_linear_phase();
    failures += test_hilbert_design();
    failures += test_state_streaming();
    failures += test_order_estimation();
    failures += test_differentiator_design();

    printf("\n=== FIR Tests: %d failures ===\n", failures);
    return failures;
}
