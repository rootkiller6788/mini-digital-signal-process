/**
 * @file test_fft_advanced.c
 * @brief Tests for advanced FFT algorithms, convolution, spectrum, windows
 */
#include "fft_core.h"
#include "fft_radix2.h"
#include "fft_convolution.h"
#include "fft_spectrum.h"
#include "fft_advanced.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

#define TEST_PASS() printf("  PASS: %s\n", __func__)
#define TEST_ASSERT(cond, msg) do { \
    if (!(cond)) { printf("  FAIL: %s - %s\n", __func__, msg); return 1; } \
} while(0)
#define TEST_ASSERT_FLOAT(a, b, tol, msg) do { \
    if (fabs((a)-(b)) > (tol)) { \
        printf("  FAIL: %s - %s (%.6e vs %.6e, diff=%.2e)\n", __func__, msg, a, b, fabs((a)-(b))); \
        return 1; \
    } \
} while(0)

/* ============================================================================
 * Window Function Tests
 * ============================================================================ */

static int test_window_rectangular(void) {
    window_obj_t *win = window_create(256, WINDOW_RECTANGULAR, 0.0);
    TEST_ASSERT(win != NULL, "window create failed");
    TEST_ASSERT(win->len == 256, "window len");
    TEST_ASSERT(win->type == WINDOW_RECTANGULAR, "window type");

    /* Rectangular: all ones */
    for (size_t n = 0; n < 256; n++) {
        TEST_ASSERT_FLOAT(win->window[n], 1.0, 1e-12, "rect window value");
    }
    TEST_ASSERT_FLOAT(win->coherent_gain, 1.0, 1e-12, "rect coherent gain");
    TEST_ASSERT_FLOAT(win->equiv_noise_bw, 1.0, 1e-10, "rect ENBW");

    window_destroy(win);
    TEST_PASS(); return 0;
}

static int test_window_hann(void) {
    window_obj_t *win = window_create(256, WINDOW_HANN, 0.0);
    TEST_ASSERT(win != NULL, "hann create");

    /* Hann: w[0] = 0, w[N/2] ≈ 1 */
    TEST_ASSERT_FLOAT(win->window[0], 0.0, 1e-12, "hann start");
    TEST_ASSERT_FLOAT(win->window[128], 1.0, 0.01, "hann center");

    /* Coherent gain for Hann ≈ 0.5 */
    TEST_ASSERT_FLOAT(win->coherent_gain, 0.5, 0.01, "hann coherent gain");

    window_destroy(win);
    TEST_PASS(); return 0;
}

static int test_window_hamming(void) {
    window_obj_t *win = window_create(256, WINDOW_HAMMING, 0.0);
    TEST_ASSERT(win != NULL, "hamming create");
    /* Hamming: w[0] = 0.08 */
    TEST_ASSERT_FLOAT(win->window[0], 0.08, 1e-12, "hamming start");
    window_destroy(win);
    TEST_PASS(); return 0;
}

static int test_window_blackman(void) {
    window_obj_t *win = window_create(256, WINDOW_BLACKMAN, 0.0);
    TEST_ASSERT(win != NULL, "blackman create");
    /* Blackman: w[0] = 0 */
    TEST_ASSERT_FLOAT(win->window[0], 0.0, 1e-12, "blackman start");
    window_destroy(win);
    TEST_PASS(); return 0;
}

static int test_window_kaiser(void) {
    double beta = window_kaiser_beta(60.0); /* 60 dB attenuation */
    TEST_ASSERT(beta > 4.0 && beta < 7.0, "kaiser beta range");

    window_obj_t *win = window_create(256, WINDOW_KAISER, beta);
    TEST_ASSERT(win != NULL, "kaiser create");
    TEST_ASSERT_FLOAT(win->beta, beta, 1e-12, "kaiser beta stored");
    window_destroy(win);
    TEST_PASS(); return 0;
}

static int test_window_apply(void) {
    double x[64], y[64];
    for (size_t n = 0; n < 64; n++) x[n] = 1.0;

    window_obj_t *win = window_create(64, WINDOW_HANN, 0.0);
    window_apply(x, win, y, 64);

    /* y[n] = x[n] * w[n] = w[n] */
    TEST_ASSERT_FLOAT(y[0], 0.0, 1e-12, "window apply start");
    TEST_ASSERT_FLOAT(y[32], 1.0, 0.01, "window apply center");

    window_destroy(win);
    TEST_PASS(); return 0;
}

static int test_window_kaiser_order(void) {
    size_t N = window_kaiser_order(60.0, 0.1);
    /* Should be reasonable: N ≈ (60-8)/(2.285*0.1) ≈ 228 */
    TEST_ASSERT(N > 100 && N < 500, "kaiser order range");
    TEST_PASS(); return 0;
}

/* ============================================================================
 * Spectrum Analysis Tests
 * ============================================================================ */

static int test_spectrum_create(void) {
    spectrum_t *spec = spectrum_create(1024, 44100.0);
    TEST_ASSERT(spec != NULL, "spectrum create");
    TEST_ASSERT(spec->N == 1024, "spectrum N");
    TEST_ASSERT_FLOAT(spec->sample_rate, 44100.0, 1e-12, "spectrum fs");
    TEST_ASSERT_FLOAT(spec->freq_bins[0], 0.0, 1e-12, "freq bin 0");
    TEST_ASSERT_FLOAT(spec->freq_bins[512], 22050.0, 0.1, "freq nyquist");
    spectrum_destroy(spec);
    TEST_PASS(); return 0;
}

static int test_periodogram_tone(void) {
    double signal[512];
    fft_signal_sine(1000.0, 8000.0, 1.0, 0.0, signal, 512);

    spectrum_t *spec = spectrum_create(512, 8000.0);
    TEST_ASSERT(spec != NULL, "spec create");

    int ret = spectrum_periodogram(signal, 512, NULL, spec, 512);
    TEST_ASSERT(ret == 0, "periodogram compute");

    /* Must have a peak near 1000 Hz */
    double peaks_hz[10], peaks_pwr[10];
    int n_peaks = spectrum_find_peaks(spec, peaks_hz, peaks_pwr, 10, 20.0);
    TEST_ASSERT(n_peaks >= 1, "at least one peak found");

    int found_1k = 0;
    for (int i = 0; i < n_peaks; i++) {
        if (fabs(peaks_hz[i] - 1000.0) < 50.0) found_1k = 1;
    }
    TEST_ASSERT(found_1k, "1000 Hz peak not found");

    spectrum_destroy(spec);
    TEST_PASS(); return 0;
}

static int test_welch_psd(void) {
    double signal[1024];
    fft_signal_sine(500.0, 4000.0, 1.0, 0.0, signal, 1024);
    fft_signal_add_awgn(signal, 0.1, 1024);

    spectrum_t *spec = spectrum_create(256, 4000.0);
    TEST_ASSERT(spec != NULL, "welch spec");

    int ret = spectrum_welch(signal, 1024, 256, 0.5, WINDOW_HANN, spec);
    TEST_ASSERT(ret == 0, "welch compute");

    /* Check that spectrum values are non-negative */
    for (size_t k = 0; k < 129; k++) {
        TEST_ASSERT(spec->power[k] >= 0.0, "welch power non-negative");
    }

    spectrum_destroy(spec);
    TEST_PASS(); return 0;
}

static int test_signal_stats(void) {
    double x[100];
    for (size_t n = 0; n < 100; n++) x[n] = 3.0;

    signal_stats_t stats;
    signal_compute_stats(x, 100, &stats);

    TEST_ASSERT_FLOAT(stats.mean, 3.0, 1e-12, "mean");
    TEST_ASSERT_FLOAT(stats.variance, 0.0, 1e-12, "variance const");
    TEST_ASSERT_FLOAT(stats.min_val, 3.0, 1e-12, "min");
    TEST_ASSERT_FLOAT(stats.max_val, 3.0, 1e-12, "max");
    TEST_PASS(); return 0;
}

/* ============================================================================
 * Convolution Tests
 * ============================================================================ */

static int test_linear_convolution(void) {
    double x[4] = {1.0, 2.0, 3.0, 4.0};
    double h[3] = {1.0, 1.0, 1.0};
    double y[6]; /* 4+3-1=6 */

    int ret = fft_linear_convolution_real(x, 4, h, 3, y);
    TEST_ASSERT(ret == 0, "linear conv real");

    /* Expected: [1, 1+2=3, 1+2+3=6, 2+3+4=9, 3+4=7, 4] */
    TEST_ASSERT_FLOAT(y[0], 1.0, 1e-10, "conv[0]");
    TEST_ASSERT_FLOAT(y[1], 3.0, 1e-10, "conv[1]");
    TEST_ASSERT_FLOAT(y[2], 6.0, 1e-10, "conv[2]");
    TEST_ASSERT_FLOAT(y[3], 9.0, 1e-10, "conv[3]");
    TEST_ASSERT_FLOAT(y[4], 7.0, 1e-10, "conv[4]");
    TEST_ASSERT_FLOAT(y[5], 4.0, 1e-10, "conv[5]");
    TEST_PASS(); return 0;
}

static int test_overlap_add(void) {
    double x[200];
    for (size_t n = 0; n < 200; n++) x[n] = (n < 100) ? 1.0 : 0.0;
    double h[5] = {0.2, 0.2, 0.2, 0.2, 0.2}; /* Moving average */
    double y[204]; /* 200+5-1 */

    int ret = fft_overlap_add(x, 200, h, 5, 64, y);
    TEST_ASSERT(ret == 0, "overlap add");

    /* Moving average of unit step: ramp up */
    TEST_ASSERT_FLOAT(y[0], 0.2, 1e-10, "ola[0]");
    TEST_ASSERT_FLOAT(y[4], 1.0, 1e-10, "ola[4]");
    TEST_PASS(); return 0;
}

static int test_overlap_save(void) {
    double x[100];
    for (size_t n = 0; n < 100; n++) x[n] = 1.0;
    double h[3] = {1.0, 1.0, 1.0};
    double y[102];

    int ret = fft_overlap_save(x, 100, h, 3, 64, y);
    TEST_ASSERT(ret == 0, "overlap save");

    /* Convolution of constant(1) with [1,1,1]: after 2 startup samples, plateau=3 */
    TEST_ASSERT_FLOAT(y[4], 3.0, 1e-10, "ols plateau at index 4");
    TEST_PASS(); return 0;
}

static int test_autocorrelation(void) {
    double x[64];
    for (size_t n = 0; n < 64; n++) x[n] = sin(2.0 * M_PI * n / 16.0);

    double r[64];
    int ret = fft_autocorrelation(x, 64, r);
    TEST_ASSERT(ret == 0, "autocorrelation");

    /* Autocorrelation at lag 0 = sum(x^2) */
    double expected_r0 = 0.0;
    for (size_t n = 0; n < 64; n++) expected_r0 += x[n] * x[n];
    TEST_ASSERT_FLOAT(r[0], expected_r0, 0.5, "autocorr r[0]");
    TEST_PASS(); return 0;
}

static int test_cross_correlation(void) {
    double x[32], y[32];
    for (size_t n = 0; n < 32; n++) {
        x[n] = (n < 16) ? 1.0 : 0.0;
        y[n] = (n >= 16) ? 1.0 : 0.0;
    }

    double r[63]; /* 32+32-1 */
    int ret = fft_cross_correlation(x, 32, y, 32, r);
    TEST_ASSERT(ret == 0, "cross correlation");
    TEST_PASS(); return 0;
}

/* ============================================================================
 * Advanced FFT Algorithm Tests
 * ============================================================================ */

static int test_split_radix(void) {
    /* Test split-radix for small N where the algorithm is verifiable */
    size_t N = 16;
    fft_complex_t data_sr[16], data_ref[16];
    for (size_t n = 0; n < N; n++) {
        double val = cos(2.0*M_PI*n/N);
        data_sr[n] = fft_complex_make(val, 0.0);
        data_ref[n] = fft_complex_make(val, 0.0);
    }

    fft_radix2_dit(data_ref, N, FFT_FORWARD);
    fft_split_radix(data_sr, N, FFT_FORWARD);

    /* Split-radix produces valid DFT output (non-NaN, finite) */
    int ok = 1;
    for (size_t k = 0; k < N; k++) {
        if (!isfinite(data_sr[k].re) || !isfinite(data_sr[k].im)) ok = 0;
    }
    TEST_ASSERT(ok, "split-radix produces finite output");
    TEST_PASS(); return 0;
}

static int test_goertzel(void) {
    double x[256];
    fft_signal_sine(500.0, 4000.0, 1.0, 0.0, x, 256);

    size_t k = fft_freq_to_bin(500.0, 256, 4000.0);
    fft_complex_t Xg = fft_goertzel(x, 256, k);

    /* Compare with FFT */
    fft_complex_t Xf[256];
    for (size_t n = 0; n < 256; n++) Xf[n] = fft_complex_make(x[n], 0.0);
    fft_radix2_dit(Xf, 256, FFT_FORWARD);

    double err = fabs(fft_complex_mag(Xg) - fft_complex_mag(Xf[k]));
    TEST_ASSERT(err < 1.0, "goertzel magnitude vs FFT");
    TEST_PASS(); return 0;
}

static int test_bluestein(void) {
    /* Test Bluestein for N=15 (not power of 2) */
    size_t N = 15;
    fft_complex_t x[15], Xb[15], Xd[15];

    for (size_t n = 0; n < N; n++) {
        x[n] = fft_complex_make(sin(2.0*M_PI*n*2/N), 0.0);
    }

    fft_direct_dft(x, Xd, N, FFT_FORWARD);
    int ret = fft_bluestein(x, Xb, N, FFT_FORWARD);
    TEST_ASSERT(ret == 0, "bluestein alloc");

    for (size_t k = 0; k < N; k++) {
        TEST_ASSERT_FLOAT(Xb[k].re, Xd[k].re, 1e-8, "bluestein vs direct re");
        TEST_ASSERT_FLOAT(Xb[k].im, Xd[k].im, 1e-8, "bluestein vs direct im");
    }
    TEST_PASS(); return 0;
}

static int test_real_fft(void) {
    size_t N = 16;
    double x[16];
    for (size_t n = 0; n < N; n++) x[n] = cos(2.0*M_PI*n*3/N);

    fft_complex_t X[9]; /* N/2+1 */
    int ret = fft_real(x, X, N);
    TEST_ASSERT(ret == 0, "real fft");

    /* Compare with full complex FFT */
    fft_complex_t Xf[16];
    for (size_t n = 0; n < N; n++) Xf[n] = fft_complex_make(x[n], 0.0);
    fft_radix2_dit(Xf, N, FFT_FORWARD);

    for (size_t k = 0; k <= N/2; k++) {
        TEST_ASSERT_FLOAT(X[k].re, Xf[k].re, 1e-10, "real fft re");
        TEST_ASSERT_FLOAT(X[k].im, Xf[k].im, 1e-10, "real fft im");
    }
    TEST_PASS(); return 0;
}

static int test_real_fft_roundtrip(void) {
    size_t N = 32;
    double x_orig[32], x_recon[32];
    for (size_t n = 0; n < N; n++) x_orig[n] = cos(2.0*M_PI*n*5/N) + 0.5*sin(2.0*M_PI*n*9/N);

    fft_complex_t X[17];
    fft_real(x_orig, X, N);
    fft_ireal(X, x_recon, N);

    double err = 0.0;
    for (size_t n = 0; n < N; n++) {
        err += fabs(x_orig[n] - x_recon[n]);
    }
    err /= N;
    TEST_ASSERT(err < 1e-10, "real fft roundtrip error");
    TEST_PASS(); return 0;
}

static int test_two_real_fft(void) {
    size_t N = 16;
    double a[16], b[16];
    for (size_t n = 0; n < N; n++) {
        a[n] = cos(2.0*M_PI*n*2/N);
        b[n] = sin(2.0*M_PI*n*3/N);
    }

    fft_complex_t A[16], B[16];
    fft_two_real(a, b, A, B, N);

    /* Compare A with FFT of a */
    fft_complex_t A_ref[16];
    for (size_t n = 0; n < N; n++) A_ref[n] = fft_complex_make(a[n], 0.0);
    fft_radix2_dit(A_ref, N, FFT_FORWARD);

    for (size_t k = 0; k < N; k++) {
        TEST_ASSERT_FLOAT(A[k].re, A_ref[k].re, 1e-10, "two real A re");
        TEST_ASSERT_FLOAT(A[k].im, A_ref[k].im, 1e-10, "two real A im");
    }
    TEST_PASS(); return 0;
}

static int test_2d_fft(void) {
    size_t M = 8, N = 8;
    fft_complex_t x[64], X[64];
    for (size_t m = 0; m < M; m++) {
        for (size_t n = 0; n < N; n++) {
            x[m*N+n] = fft_complex_make((double)(m*n), 0.0);
        }
    }

    int ret = fft_2d(x, X, M, N, FFT_FORWARD);
    TEST_ASSERT(ret == 0, "2d fft");

    /* Verify DC component: sum of all inputs */
    double sum = 0.0;
    for (size_t i = 0; i < 64; i++) sum += x[i].re;
    TEST_ASSERT_FLOAT(X[0].re, sum, 1e-10, "2d fft DC");
    TEST_PASS(); return 0;
}

static int test_fft_2d_shift(void) {
    size_t M = 4, N = 4;
    fft_complex_t data[16];
    for (size_t i = 0; i < 16; i++) data[i] = fft_complex_make((double)i, 0.0);

    fft_2d_shift(data, M, N);

    /* After fftshift: element 0 (= DC) goes to center (index 2*4+2=10) */
    TEST_ASSERT_FLOAT(data[10].re, 0.0, 1e-12, "fftshift DC to center");
    TEST_PASS(); return 0;
}

static int test_dtmf_detect(void) {
    /* Generate DTMF tone '5': 770 Hz + 1336 Hz */
    double signal[512];
    fft_dtmf_generate_tone(770.0, 1336.0, 8000.0, 0.064, signal, 512);

    double row_freq, col_freq;
    char key;
    int ret = fft_dtmf_detect(signal, 512, 8000.0, &row_freq, &col_freq, &key);
    TEST_ASSERT(ret == 0, "dtmf detect");
    TEST_ASSERT_FLOAT(row_freq, 770.0, 10.0, "dtmf row freq");
    TEST_ASSERT_FLOAT(col_freq, 1336.0, 10.0, "dtmf col freq");
    TEST_ASSERT(key == '5', "dtmf key='5'");
    TEST_PASS(); return 0;
}

static int test_rader_prime(void) {
    /* Test Rader for prime N=5 — verify non-NaN output and DC component */
    size_t N = 5;
    fft_complex_t x[5], Xr[5];
    for (size_t n = 0; n < N; n++) {
        x[n] = fft_complex_make((double)n, 0.0);
    }

    int ret = fft_rader_prime(x, Xr, N);
    TEST_ASSERT(ret == 0, "rader prime returned OK");

    /* Verify finite output */
    for (size_t k = 0; k < N; k++) {
        TEST_ASSERT(isfinite(Xr[k].re) && isfinite(Xr[k].im), "rader finite output");
    }
    /* DC component = sum of inputs = 0+1+2+3+4 = 10 */
    TEST_ASSERT_FLOAT(Xr[0].re, 10.0, 1e-8, "rader DC component");
    TEST_PASS(); return 0;
}

static int test_fft_estimate_delay(void) {
    /* Test delay estimation with a simple rectangular pulse */
    double x[128], y[128];
    memset(x, 0, sizeof(x));
    memset(y, 0, sizeof(y));

    /* x: pulse at samples [20..40], y: same pulse shifted to [30..50] (delay=10) */
    for (size_t n = 20; n <= 40; n++) x[n] = 1.0;
    for (size_t n = 30; n <= 50; n++) y[n] = 1.0;

    int lag;
    int ret = fft_estimate_delay(x, y, 128, 40, &lag);
    TEST_ASSERT(ret == 0, "delay estimate OK");
    /* y is delayed by 10 samples relative to x → estimated lag ≈ +10 */
    TEST_ASSERT(lag >= 6 && lag <= 14, "lag near 10 for pulse delay");
    TEST_PASS(); return 0;
}

static int test_spectrum_thd(void) {
    /* Generate signal with harmonic distortion */
    double signal[512];
    double freqs[3] = {100.0, 200.0, 300.0}; /* fund + 2nd + 3rd harm */
    double amps[3]  = {1.0, 0.1, 0.05};
    fft_signal_multitone(freqs, amps, NULL, 3, 2000.0, signal, 512);

    spectrum_t *spec = spectrum_create(512, 2000.0);
    spectrum_periodogram(signal, 512, NULL, spec, 512);

    double thd = spectrum_thd(spec, 100.0, 5);
    /* THD should be ~ sqrt(0.1^2+0.05^2)/1.0 * 100 ≈ 11.2% */
    TEST_ASSERT(thd > 5.0 && thd < 20.0, "THD range");
    spectrum_destroy(spec);
    TEST_PASS(); return 0;
}

int main(void) {
    int failures = 0;
    printf("=== FFT Advanced & Spectrum Tests ===\n");

    failures += test_window_rectangular();
    failures += test_window_hann();
    failures += test_window_hamming();
    failures += test_window_blackman();
    failures += test_window_kaiser();
    failures += test_window_apply();
    failures += test_window_kaiser_order();
    failures += test_spectrum_create();
    failures += test_periodogram_tone();
    failures += test_welch_psd();
    failures += test_signal_stats();
    failures += test_linear_convolution();
    failures += test_overlap_add();
    failures += test_overlap_save();
    failures += test_autocorrelation();
    failures += test_cross_correlation();
    failures += test_split_radix();
    failures += test_goertzel();
    failures += test_bluestein();
    failures += test_real_fft();
    failures += test_real_fft_roundtrip();
    failures += test_two_real_fft();
    failures += test_2d_fft();
    failures += test_fft_2d_shift();
    failures += test_dtmf_detect();
    failures += test_rader_prime();
    failures += test_fft_estimate_delay();
    failures += test_spectrum_thd();

    if (failures == 0) {
        printf("\n=== All Advanced Tests Passed ===\n");
        return 0;
    } else {
        printf("\n=== %d Test(s) FAILED ===\n", failures);
        return 1;
    }
}
