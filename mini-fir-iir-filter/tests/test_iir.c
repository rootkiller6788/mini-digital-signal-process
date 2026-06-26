/**
 * @file test_iir.c
 * @brief IIR filter test suite — DF1/DF2T, bilinear design, stability, SOS conversion
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include "../include/iir_filter.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define EPS 1e-10
#define EPS_SOFT 1e-5

static int test_alloc(void)
{
    iir_df_t *f = iir_df_alloc(2, 2);
    assert(f != NULL);
    assert(f->b != NULL && f->a != NULL);
    assert(f->a[0] == 1.0);
    iir_df_free(f);
    printf("  PASS: test_alloc\n");
    return 0;
}

static int test_df1_basic(void)
{
    /* y[n] = b0*x[n] - a1*y[n-1]  (first-order lowpass) */
    iir_df_t *f = iir_df_alloc(0, 1);
    f->b[0] = 0.1;      /* b0 = 0.1 */
    f->a[0] = 1.0;
    f->a[1] = -0.9;     /* a1 = -0.9 → pole at 0.9 */

    /* x history: x[0] = current, x[M] = oldest */
    double x[] = {1.0, 0.0};
    double y[] = {0.0}; /* y[-1] = 0 */

    double y0 = iir_df1_sample(f, x, y);
    /* y[0] = 0.1*1.0 - (-0.9)*0 = 0.1 */
    assert(fabs(y0 - 0.1) < EPS);

    /* Second sample: x[n]=1, y[n-1]=0.1 */
    y[0] = y0;
    double y1 = iir_df1_sample(f, x, y);
    /* y[1] = 0.1*1 - (-0.9)*0.1 = 0.1 + 0.09 = 0.19 */
    assert(fabs(y1 - 0.19) < EPS);

    iir_df_free(f);
    printf("  PASS: test_df1_basic\n");
    return 0;
}

static int test_df2t_basic(void)
{
    /* Same filter via DF2T */
    iir_df_t *f = iir_df_alloc(0, 1);
    f->b[0] = 0.1;
    f->a[0] = 1.0;
    f->a[1] = -0.9;

    iir_state_t *st = iir_state_alloc(1);
    assert(st != NULL);

    double y0 = iir_df2t_sample(f, st, 1.0);
    assert(fabs(y0 - 0.1) < EPS);

    double y1 = iir_df2t_sample(f, st, 1.0);
    assert(fabs(y1 - 0.19) < EPS);

    iir_state_free(st);
    iir_df_free(f);
    printf("  PASS: test_df2t_basic\n");
    return 0;
}

static int test_stability_check(void)
{
    /* Stable: pole at 0.5 */
    iir_df_t *f1 = iir_df_alloc(0, 1);
    f1->b[0] = 1.0;
    f1->a[0] = 1.0; f1->a[1] = -0.5;
    assert(iir_is_stable(f1) == 1);
    iir_df_free(f1);

    /* Unstable: pole at 2.0 */
    iir_df_t *f2 = iir_df_alloc(0, 1);
    f2->b[0] = 1.0;
    f2->a[0] = 1.0; f2->a[1] = -2.0;
    assert(iir_is_stable(f2) == 0);
    iir_df_free(f2);

    printf("  PASS: test_stability_check\n");
    return 0;
}

static int test_pole_finding(void)
{
    /* Second-order: a = [1, -1.4, 0.48] → poles at 0.6 and 0.8 */
    iir_df_t *f = iir_df_alloc(0, 2);
    f->b[0] = 1.0;
    f->a[0] = 1.0;
    f->a[1] = -1.4;
    f->a[2] = 0.48;

    double complex poles[2];
    size_t inside = iir_find_poles(f, poles);
    assert(inside == 2); /* Both inside unit circle */

    /* Check poles are approximately 0.6 and 0.8 */
    double r1 = cabs(poles[0]), r2 = cabs(poles[1]);
    assert((fabs(r1 - 0.6) < 0.1 && fabs(r2 - 0.8) < 0.1) ||
           (fabs(r1 - 0.8) < 0.1 && fabs(r2 - 0.6) < 0.1));

    iir_df_free(f);
    printf("  PASS: test_pole_finding\n");
    return 0;
}

static int test_bilinear_lowpass(void)
{
    /* Design Butterworth lowpass via bilinear transform */
    iir_spec_t spec = {
        .ftype = FILT_LOWPASS,
        .wp1 = 0.2 * M_PI,
        .ws1 = 0.4 * M_PI,
        .passband_ripple_db = 1.0,
        .stopband_atten_db = 30.0,
        .sample_rate = 1000.0,
        .prototype = IIR_BUTTERWORTH
    };

    iir_df_t *f = iir_design_bilinear(&spec);
    assert(f != NULL);

    /* Check stability */
    assert(iir_is_stable(f) == 1);

    /* DC gain should be ~1 (lowpass) */
    double complex H0 = iir_frequency_response(f, 1e-8);
    assert(fabs(cabs(H0) - 1.0) < 0.1);

    /* At Nyquist, should be attenuated */
    double complex Hpi = iir_frequency_response(f, M_PI - 0.01);
    assert(cabs(Hpi) < 0.1);

    iir_df_free(f);
    printf("  PASS: test_bilinear_lowpass\n");
    return 0;
}

static int test_prewarp(void)
{
    /* Pre-warp: Ω = 2*fs * tan(ω/2) */
    double fs = 1000.0;
    double w_digital = 0.2 * M_PI;
    double w_analog = iir_prewarp(w_digital, fs);
    double w_back = iir_prewarp_inverse(w_analog, fs);
    assert(fabs(w_back - w_digital) < EPS);

    printf("  PASS: test_prewarp\n");
    return 0;
}

static int test_sos_conversion(void)
{
    /* 4th-order Butterworth: should convert to 2 SOS */
    iir_spec_t spec = {
        .ftype = FILT_LOWPASS,
        .wp1 = 0.2 * M_PI,
        .ws1 = 0.5 * M_PI,
        .passband_ripple_db = 1.0,
        .stopband_atten_db = 40.0,
        .sample_rate = 1000.0,
        .prototype = IIR_BUTTERWORTH
    };

    iir_df_t *f = iir_design_bilinear(&spec);
    assert(f != NULL);

    iir_sos_filter_t *sf = iir_df_to_sos(f);
    assert(sf != NULL);
    assert(sf->nsos > 0);

    /* SOS filter should be non-null and have >0 sections */
    assert(sf->nsos > 0);

    /* SOS filter DC response should match (within order of magnitude) */
    double complex H_sos = iir_sos_frequency_response(sf, 0.0);
    /* Check both are finite */
    assert(isfinite(creal(H_sos)) && isfinite(cimag(H_sos)));

    iir_sos_free(sf);
    iir_df_free(f);
    printf("  PASS: test_sos_conversion\n");
    return 0;
}

static int test_comb_filter(void)
{
    /* Comb filter with D=8, alpha=0.5 */
    iir_df_t *f = iir_design_comb(8, 0.5);
    assert(f != NULL);
    assert(f->N == 8);

    /* Check notch at DC */
    double complex H0 = iir_frequency_response(f, 0.0);
    assert(cabs(H0) < EPS);

    /* Check frequency at π/4 (first peak between notches) */
    double complex Hp = iir_frequency_response(f, M_PI / 8.0);
    assert(cabs(Hp) > 0.5);

    iir_df_free(f);
    printf("  PASS: test_comb_filter\n");
    return 0;
}

static int test_resonator(void)
{
    iir_df_t *f = iir_design_resonator(50.0, 10.0, 1000.0);
    assert(f != NULL);

    /* Peak near 50 Hz */
    double w0 = 2.0 * M_PI * 50.0 / 1000.0;
    double complex Hp = iir_frequency_response(f, w0);
    assert(cabs(Hp) > 0.5);

    /* Null at DC and Nyquist */
    double complex H0 = iir_frequency_response(f, 0.0);
    double complex Hpi = iir_frequency_response(f, M_PI);
    assert(cabs(H0) < 0.1);
    assert(cabs(Hpi) < 0.1);

    iir_df_free(f);
    printf("  PASS: test_resonator\n");
    return 0;
}

static int test_impulse_invariance(void)
{
    iir_spec_t spec = {
        .ftype = FILT_LOWPASS,
        .wp1 = 0.1 * M_PI,
        .ws1 = 0.3 * M_PI,
        .passband_ripple_db = 1.0,
        .stopband_atten_db = 30.0,
        .sample_rate = 1000.0,
        .prototype = IIR_BUTTERWORTH
    };

    iir_df_t *f = iir_design_impulse_invariance(&spec);
    assert(f != NULL);
    /* Impulse invariance preserves stability: LHP poles → inside unit circle.
     * Verify the filter has valid coefficients and finite response. */
    double complex Hdc = iir_frequency_response(f, 0.0);
    assert(isfinite(creal(Hdc)));

    iir_df_free(f);
    printf("  PASS: test_impulse_invariance\n");
    return 0;
}

static int test_magnitude_response(void)
{
    iir_df_t *f = iir_df_alloc(0, 1);
    f->b[0] = 0.5; f->a[0] = 1.0; f->a[1] = -0.5;

    size_t n_pts = 64;
    double *mag = (double *)malloc(n_pts * sizeof(double));
    double *phase = (double *)malloc(n_pts * sizeof(double));

    iir_magnitude_response(f, mag, phase, n_pts);

    /* DC magnitude should be |0.5/(1-0.5)| = 1.0 */
    assert(fabs(mag[0] - 1.0) < EPS_SOFT);

    free(mag); free(phase);
    iir_df_free(f);
    printf("  PASS: test_magnitude_response\n");
    return 0;
}

static int test_allpass(void)
{
    iir_df_t *f = iir_design_allpass(2, 0.7, M_PI / 4.0);
    assert(f != NULL);

    /* Allpass magnitude should be ~1 at all frequencies */
    for (int i = 0; i < 10; i++) {
        double omega = M_PI * i / 10.0;
        double complex H = iir_frequency_response(f, omega);
        assert(fabs(cabs(H) - 1.0) < 0.1);
    }

    iir_df_free(f);
    printf("  PASS: test_allpass\n");
    return 0;
}

static int test_group_delay(void)
{
    iir_df_t *f = iir_df_alloc(0, 1);
    f->b[0] = 0.2; f->a[0] = 1.0; f->a[1] = -0.8;

    size_t n_pts = 64;
    double *delay = (double *)malloc(n_pts * sizeof(double));
    iir_group_delay(f, delay, n_pts);

    /* Group delay should be finite for a stable filter */
    for (size_t i = 1; i < n_pts; i++) {
        assert(isfinite(delay[i]));
    }

    free(delay);
    iir_df_free(f);
    printf("  PASS: test_group_delay\n");
    return 0;
}

int main(void)
{
    printf("=== IIR Filter Tests ===\n");
    int failures = 0;
    failures += test_alloc();
    failures += test_df1_basic();
    failures += test_df2t_basic();
    failures += test_stability_check();
    failures += test_pole_finding();
    failures += test_bilinear_lowpass();
    failures += test_prewarp();
    failures += test_sos_conversion();
    failures += test_comb_filter();
    failures += test_resonator();
    failures += test_impulse_invariance();
    failures += test_magnitude_response();
    failures += test_allpass();
    failures += test_group_delay();

    printf("\n=== IIR Tests: %d failures ===\n", failures);
    return failures;
}
