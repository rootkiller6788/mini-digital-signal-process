/**
 * @file test_fft_core.c
 * @brief Tests for FFT core: direct DFT, energy, Parseval, complex arithmetic
 */
#include "fft_core.h"
#include "fft_radix2.h"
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
        printf("  FAIL: %s - %s (%.6f vs %.6f)\n", __func__, msg, a, b); \
        return 1; \
    } \
} while(0)

static int test_complex_create(void) {
    fft_complex_t z = fft_complex_make(3.0, 4.0);
    TEST_ASSERT(z.re == 3.0 && z.im == 4.0, "complex create failed");
    TEST_PASS(); return 0;
}

static int test_complex_add(void) {
    fft_complex_t a = fft_complex_make(1.0, 2.0);
    fft_complex_t b = fft_complex_make(3.0, 4.0);
    fft_complex_t c = fft_complex_add(a, b);
    TEST_ASSERT(c.re == 4.0 && c.im == 6.0, "complex add failed");
    TEST_PASS(); return 0;
}

static int test_complex_mul(void) {
    /* (1+2j)*(3+4j) = (1*3-2*4) + j(1*4+2*3) = -5 + 10j */
    fft_complex_t a = fft_complex_make(1.0, 2.0);
    fft_complex_t b = fft_complex_make(3.0, 4.0);
    fft_complex_t c = fft_complex_mul(a, b);
    TEST_ASSERT_FLOAT(c.re, -5.0, 1e-12, "complex mul re");
    TEST_ASSERT_FLOAT(c.im, 10.0, 1e-12, "complex mul im");
    TEST_PASS(); return 0;
}

static int test_complex_mag(void) {
    fft_complex_t z = fft_complex_make(3.0, 4.0);
    double mag = fft_complex_mag(z);
    TEST_ASSERT_FLOAT(mag, 5.0, 1e-12, "complex magnitude");
    TEST_PASS(); return 0;
}

static int test_complex_conj(void) {
    fft_complex_t z = fft_complex_make(3.0, 4.0);
    fft_complex_t zc = fft_complex_conj(z);
    TEST_ASSERT(zc.re == 3.0 && zc.im == -4.0, "complex conjugate");
    TEST_PASS(); return 0;
}

static int test_bit_reverse(void) {
    /* N=8: bitrev(1=001b) = 100b = 4, bitrev(3=011b) = 110b = 6 */
    TEST_ASSERT(fft_bit_reverse(1, 3) == 4, "bit rev 1->4");
    TEST_ASSERT(fft_bit_reverse(3, 3) == 6, "bit rev 3->6");
    TEST_ASSERT(fft_bit_reverse(0, 3) == 0, "bit rev 0->0");
    TEST_ASSERT(fft_bit_reverse(7, 3) == 7, "bit rev 7->7");
    TEST_PASS(); return 0;
}

static int test_is_power_of_two(void) {
    TEST_ASSERT(fft_is_power_of_two(1), "1 is power of 2");
    TEST_ASSERT(fft_is_power_of_two(2), "2 is power of 2");
    TEST_ASSERT(fft_is_power_of_two(1024), "1024 is power of 2");
    TEST_ASSERT(!fft_is_power_of_two(0), "0 is not");
    TEST_ASSERT(!fft_is_power_of_two(3), "3 is not");
    TEST_ASSERT(!fft_is_power_of_two(100), "100 is not");
    TEST_PASS(); return 0;
}

static int test_direct_dft_delta(void) {
    /* DFT of impulse: x[0]=1, x[n>0]=0 => X[k] = 1 for all k */
    size_t N = 8;
    fft_complex_t x[8] = {0};
    fft_complex_t X[8] = {0};
    x[0] = fft_complex_make(1.0, 0.0);
    fft_direct_dft(x, X, N, FFT_FORWARD);
    for (size_t k = 0; k < N; k++) {
        TEST_ASSERT_FLOAT(X[k].re, 1.0, 1e-12, "DFT of delta");
        TEST_ASSERT_FLOAT(X[k].im, 0.0, 1e-12, "DFT of delta imag");
    }
    TEST_PASS(); return 0;
}

static int test_direct_dft_dc(void) {
    /* DFT of constant: x[n]=1 => X[0]=N, X[k>0]=0 */
    size_t N = 8;
    fft_complex_t x[8], X[8];
    for (size_t n = 0; n < N; n++) x[n] = fft_complex_make(1.0, 0.0);
    fft_direct_dft(x, X, N, FFT_FORWARD);
    TEST_ASSERT_FLOAT(X[0].re, (double)N, 1e-12, "DC bin");
    for (size_t k = 1; k < N; k++) {
        TEST_ASSERT_FLOAT(X[k].re, 0.0, 1e-10, "AC bin");
        TEST_ASSERT_FLOAT(X[k].im, 0.0, 1e-10, "AC bin imag");
    }
    TEST_PASS(); return 0;
}

static int test_dft_inverse(void) {
    /* FFT^-1(FFT(x)) = N*x (unnormalized) */
    size_t N = 16;
    fft_complex_t x[16], X[16], x2[16];
    for (size_t n = 0; n < N; n++) {
        double val = sin(2.0 * M_PI * n / (double)N);
        x[n] = fft_complex_make(val, 0.0);
    }
    fft_direct_dft(x, X, N, FFT_FORWARD);
    fft_direct_dft(X, x2, N, FFT_INVERSE);
    for (size_t n = 0; n < N; n++) {
        TEST_ASSERT_FLOAT(x2[n].re, x[n].re, 1e-12, "IFFT of FFT");
        TEST_ASSERT_FLOAT(x2[n].im, 0.0, 1e-12, "IFFT imag");
    }
    TEST_PASS(); return 0;
}

static int test_parseval(void) {
    size_t N = 32;
    fft_complex_t x[32], X[32];
    for (size_t n = 0; n < N; n++) {
        x[n] = fft_complex_make(cos(2.0 * M_PI * n * 3.0 / (double)N), 0.0);
    }
    fft_direct_dft(x, X, N, FFT_FORWARD);
    TEST_ASSERT(fft_verify_parseval(x, X, N, 1e-12), "Parseval verification failed");
    TEST_PASS(); return 0;
}

static int test_radix2_dit_impulse(void) {
    /* Impulse DFT: all ones in frequency */
    size_t N = 8;
    fft_complex_t data[8];
    memset(data, 0, sizeof(data));
    data[0] = fft_complex_make(1.0, 0.0);
    fft_radix2_dit(data, N, FFT_FORWARD);
    for (size_t k = 0; k < N; k++) {
        TEST_ASSERT_FLOAT(data[k].re, 1.0, 1e-12, "radix2 dit impulse");
        TEST_ASSERT_FLOAT(data[k].im, 0.0, 1e-12, "radix2 dit impulse imag");
    }
    TEST_PASS(); return 0;
}

static int test_radix2_dif_impulse(void) {
    size_t N = 8;
    fft_complex_t data[8];
    memset(data, 0, sizeof(data));
    data[0] = fft_complex_make(1.0, 0.0);
    fft_radix2_dif(data, N, FFT_FORWARD);
    for (size_t k = 0; k < N; k++) {
        TEST_ASSERT_FLOAT(data[k].re, 1.0, 1e-12, "radix2 dif impulse");
    }
    TEST_PASS(); return 0;
}

static int test_fft_vs_dft(void) {
    /* FFT must match direct DFT for arbitrary input */
    size_t N = 64;
    fft_complex_t x[64], X_dft[64], X_fft[64];
    for (size_t n = 0; n < N; n++) {
        x[n] = fft_complex_make(sin(2.0*M_PI*n*3/(double)N) + 0.5*cos(2.0*M_PI*n*7/(double)N), 0.0);
    }
    fft_direct_dft(x, X_dft, N, FFT_FORWARD);
    memcpy(X_fft, x, N * sizeof(fft_complex_t));
    fft_radix2_dit(X_fft, N, FFT_FORWARD);
    for (size_t k = 0; k < N; k++) {
        TEST_ASSERT_FLOAT(X_fft[k].re, X_dft[k].re, 1e-10, "fft vs dft re");
        TEST_ASSERT_FLOAT(X_fft[k].im, X_dft[k].im, 1e-10, "fft vs dft im");
    }
    TEST_PASS(); return 0;
}

static int test_fft_inverse_roundtrip(void) {
    /* Verify: IFFT(FFT(x)) = x using conjugation method for IFFT */
    size_t N = 32;
    fft_complex_t orig[32], fwd[32], recon[32];
    for (size_t n = 0; n < N; n++) {
        /* Use smooth continuous inputs (like test_inverse_via_conjugate) */
        orig[n] = fft_complex_make(cos(2.0*M_PI*n*5.0/N), sin(2.0*M_PI*n*7.0/N));
    }
    /* Forward FFT */
    memcpy(fwd, orig, N * sizeof(fft_complex_t));
    fft_radix2_dit(fwd, N, FFT_FORWARD);
    /* Inverse via conjugation */
    fft_inverse_via_conjugate(fwd, recon, N);
    double err = fft_complex_rms_error(orig, recon, N);
    TEST_ASSERT(err < 1e-10, "FFT roundtrip error too large");
    TEST_PASS(); return 0;
}

static int test_inverse_via_conjugate(void) {
    size_t N = 16;
    fft_complex_t orig[16], fwd[16], inv[16];
    for (size_t n = 0; n < N; n++) {
        orig[n] = fft_complex_make(cos(2.0*M_PI*n*2/N), sin(2.0*M_PI*n*3/N));
    }
    memcpy(fwd, orig, N * sizeof(fft_complex_t));
    fft_radix2_dit(fwd, N, FFT_FORWARD);
    fft_inverse_via_conjugate(fwd, inv, N);
    double err = fft_complex_rms_error(orig, inv, N);
    TEST_ASSERT(err < 1e-12, "inverse via conjugate");
    TEST_PASS(); return 0;
}

static int test_recursive_fft(void) {
    size_t N = 16;
    fft_complex_t x[16], X_rec[16], X_iter[16];
    for (size_t n = 0; n < N; n++) {
        x[n] = fft_complex_make(sin(2.0*M_PI*n*5/N), cos(2.0*M_PI*n*2/N));
    }
    memcpy(X_iter, x, N * sizeof(fft_complex_t));
    fft_radix2_dit(X_iter, N, FFT_FORWARD);
    fft_radix2_dit_recursive(x, X_rec, N, FFT_FORWARD);
    double err = fft_complex_rms_error(X_iter, X_rec, N);
    TEST_ASSERT(err < 1e-11, "recursive vs iterative FFT mismatch");
    TEST_PASS(); return 0;
}

static int test_plan_and_execute(void) {
    size_t N = 32;
    fft_plan_t *plan = fft_plan_create(N, FFT_RADIX_2, FFT_FORWARD);
    TEST_ASSERT(plan != NULL, "plan creation failed");

    fft_complex_t data[32], orig[32];
    for (size_t n = 0; n < N; n++) {
        orig[n] = fft_complex_make((double)n, 0.0);
    }
    memcpy(data, orig, N * sizeof(fft_complex_t));

    fft_execute(plan, data);

    /* Verify against direct DFT */
    fft_complex_t X_ref[32];
    fft_direct_dft(orig, X_ref, N, FFT_FORWARD);
    double err = fft_complex_rms_error(data, X_ref, N);
    TEST_ASSERT(err < 1e-10, "plan execute vs direct DFT");

    fft_plan_destroy(plan);
    TEST_PASS(); return 0;
}

static int test_circular_convolution(void) {
    size_t N = 8;
    fft_complex_t x[8], h[8], y_direct[8];

    x[0] = fft_complex_make(1.0, 0.0);
    x[1] = fft_complex_make(2.0, 0.0);
    for (size_t n = 2; n < N; n++) x[n] = fft_complex_make(0.0, 0.0);

    h[0] = fft_complex_make(1.0, 0.0);
    h[1] = fft_complex_make(1.0, 0.0);
    for (size_t n = 2; n < N; n++) h[n] = fft_complex_make(0.0, 0.0);

    fft_circular_convolution(x, h, y_direct, N);

    /* Expected circular conv:
     * y[0]=x[0]h[0]+x[1]h[7]=1*1+2*0=1
     * y[1]=x[0]h[1]+x[1]h[0]=1*1+2*1=3
     * y[2]=x[0]h[2]+x[1]h[1]=1*0+2*1=2 */
    TEST_ASSERT_FLOAT(y_direct[0].re, 1.0, 1e-12, "circ conv[0]");
    TEST_ASSERT_FLOAT(y_direct[1].re, 3.0, 1e-12, "circ conv[1]");
    TEST_ASSERT_FLOAT(y_direct[2].re, 2.0, 1e-12, "circ conv[2]");
    TEST_PASS(); return 0;
}

static int test_signal_generation(void) {
    double signal[256];
    fft_signal_sine(1000.0, 8000.0, 1.0, 0.0, signal, 256);

    /* Check amplitude and zero crossing */
    double max_val = 0.0;
    for (size_t n = 0; n < 256; n++) {
        if (fabs(signal[n]) > max_val) max_val = fabs(signal[n]);
    }
    TEST_ASSERT_FLOAT(max_val, 1.0, 0.01, "sine amplitude");

    /* Check zero crossing at n=0: sin(0) = 0 */
    TEST_ASSERT_FLOAT(signal[0], 0.0, 1e-12, "sine at t=0");
    TEST_PASS(); return 0;
}

static int test_signal_multitone(void) {
    double freqs[3] = {100.0, 200.0, 300.0};
    double amps[3] = {1.0, 0.5, 0.25};
    double signal[512];
    fft_signal_multitone(freqs, amps, NULL, 3, 2000.0, signal, 512);

    /* Verify using FFT: should see peaks at 100, 200, 300 Hz */
    fft_complex_t X[512];
    for (size_t n = 0; n < 512; n++) X[n] = fft_complex_make(signal[n], 0.0);
    fft_radix2_dit(X, 512, FFT_FORWARD);

    size_t b100 = fft_freq_to_bin(100.0, 512, 2000.0);
    size_t b200 = fft_freq_to_bin(200.0, 512, 2000.0);
    size_t b300 = fft_freq_to_bin(300.0, 512, 2000.0);

    double mag100 = fft_complex_mag(X[b100]);
    double mag200 = fft_complex_mag(X[b200]);
    double mag300 = fft_complex_mag(X[b300]);

    TEST_ASSERT(mag100 > 100.0, "100 Hz peak too small");
    TEST_ASSERT(mag200 > 40.0, "200 Hz peak too small");
    TEST_ASSERT(mag300 > 15.0, "300 Hz peak too small");
    TEST_PASS(); return 0;
}

int main(void) {
    int failures = 0;
    printf("=== FFT Core Tests ===\n");

    failures += test_complex_create();
    failures += test_complex_add();
    failures += test_complex_mul();
    failures += test_complex_mag();
    failures += test_complex_conj();
    failures += test_bit_reverse();
    failures += test_is_power_of_two();
    failures += test_direct_dft_delta();
    failures += test_direct_dft_dc();
    failures += test_dft_inverse();
    failures += test_parseval();
    failures += test_radix2_dit_impulse();
    failures += test_radix2_dif_impulse();
    failures += test_fft_vs_dft();
    failures += test_fft_inverse_roundtrip();
    failures += test_inverse_via_conjugate();
    failures += test_recursive_fft();
    failures += test_plan_and_execute();
    failures += test_circular_convolution();
    failures += test_signal_generation();
    failures += test_signal_multitone();

    if (failures == 0) {
        printf("\n=== All FFT Core Tests Passed ===\n");
        return 0;
    } else {
        printf("\n=== %d Test(s) FAILED ===\n", failures);
        return 1;
    }
}
