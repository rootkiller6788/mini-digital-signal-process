/**
 * @file test_core.c
 * @brief Tests for core audio DSP: buffer, PCM, WAV, statistics, antialias.
 * Verifies L1 definitions and L4 theorems with math-based assertions.
 */
#include "audio_dsp.h"
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include <stdio.h>
#include <string.h>

static int tests_run = 0, tests_passed = 0;
#define TEST(name) do { tests_run++; printf("  TEST %s... ", #name); } while(0)
#define CHECK(cond) do { if (!(cond)) { printf("FAIL at %s:%d\n",__FILE__,__LINE__); return 1; } } while(0)
#define PASS() do { tests_passed++; printf("OK\n"); } while(0)

static int test_buffer_alloc(void) {
    TEST(buffer_alloc);
    audio_buffer_t *buf = audio_buffer_alloc(100, 2);
    CHECK(buf != NULL);
    CHECK(buf->num_samples == 100);
    CHECK(buf->num_channels == 2);
    CHECK(buf->data != NULL);
    audio_buffer_free(buf);
    PASS(); return 0;
}

static int test_buffer_zero(void) {
    TEST(buffer_zero);
    audio_buffer_t *buf = audio_buffer_alloc(50, 1);
    CHECK(buf != NULL);
    for (size_t i = 0; i < 50; i++) buf->data[i] = 1.0;
    audio_buffer_zero(buf);
    for (size_t i = 0; i < 50; i++) CHECK(fabs(buf->data[i]) < 1e-15);
    audio_buffer_free(buf);
    PASS(); return 0;
}

static int test_pcm_format(void) {
    TEST(pcm_format);
    pcm_format_t fmt16 = pcm_format_create(16);
    CHECK(fmt16.bits == 16);
    CHECK(fmt16.is_signed == 1);
    CHECK(fmt16.full_scale == 32767.0);
    CHECK(fabs(fmt16.quant_step - 1.0/32767.0) < 1e-10);
    pcm_format_t fmt8 = pcm_format_create(8);
    CHECK(fmt8.is_signed == 0);
    CHECK(fmt8.full_scale == 255.0);
    PASS(); return 0;
}

static int test_float_to_pcm(void) {
    TEST(float_to_pcm);
    double src[4] = {0.0, 0.5, -0.5, 1.0};
    uint8_t dst[8] = {0};
    pcm_format_t fmt = pcm_format_create(16);
    audio_float_to_pcm(src, dst, 4, &fmt, NULL);
    int16_t v0 = (int16_t)(dst[0] | (dst[1] << 8));
    int16_t v1 = (int16_t)(dst[2] | (dst[3] << 8));
    int16_t v2 = (int16_t)(dst[4] | (dst[5] << 8));
    int16_t v3 = (int16_t)(dst[6] | (dst[7] << 8));
    CHECK(v0 == 0);
    CHECK(abs(v1 - 16384) <= 1);
    CHECK(abs(v2 + 16384) <= 1);
    CHECK(v3 == 32767);
    PASS(); return 0;
}

static int test_pcm_roundtrip(void) {
    TEST(pcm_roundtrip);
    double src[3] = {0.25, -0.75, 0.0};
    uint8_t pcm[6]; double dst[3];
    pcm_format_t fmt = pcm_format_create(16);
    audio_float_to_pcm(src, pcm, 3, &fmt, NULL);
    audio_pcm_to_float(pcm, dst, 3, &fmt);
    for (int i = 0; i < 3; i++)
        CHECK(fabs(src[i] - dst[i]) < 1.0 / 32767.0 * 2.0);
    PASS(); return 0;
}

static int test_rms(void) {
    TEST(rms);
    double x[4] = {1.0, 2.0, 3.0, 4.0};
    double r = audio_rms(x, 4);
    CHECK(fabs(r - sqrt(7.5)) < 1e-6);
    PASS(); return 0;
}

static int test_peak_crest(void) {
    TEST(peak_crest);
    double x[5] = {0.1, -0.9, 0.5, 0.3, -0.2};
    CHECK(fabs(audio_peak(x, 5) - 0.9) < 1e-10);
    double y[4] = {1.0, -1.0, 1.0, -1.0};
    CHECK(fabs(audio_crest_factor(y, 4) - 1.0) < 1e-6);
    PASS(); return 0;
}

static int test_db_conversion(void) {
    TEST(db_conversion);
    double lin = 0.5;
    double db = audio_linear_to_db(lin);
    double back = audio_db_to_linear(db);
    CHECK(fabs(lin - back) < 1e-10);
    CHECK(fabs(audio_db_to_linear(0.0) - 1.0) < 1e-10);
    CHECK(fabs(audio_db_to_linear(-6.0) - 0.5) < 0.01);
    PASS(); return 0;
}

static int test_dither(void) {
    TEST(dither);
    dither_state_t ds = {DITHER_TRIANGULAR, 42, 0.0, 0.0};
    double src[100]; uint8_t dst[200];
    for (int i = 0; i < 100; i++) src[i] = 0.0;
    pcm_format_t fmt = pcm_format_create(16);
    audio_float_to_pcm(src, dst, 100, &fmt, &ds);
    int nz = 0;
    for (int i = 0; i < 200; i++) if (dst[i] != 0) nz++;
    CHECK(nz > 0);
    PASS(); return 0;
}

static int test_antialias(void) {
    TEST(antialias);
    size_t nt = 31; double taps[31];
    CHECK(audio_design_antialias_filter(4000.0, 48000.0, nt, taps) == 0);
    for (size_t i = 0; i < nt/2; i++)
        CHECK(fabs(taps[i] - taps[nt-1-i]) < 1e-10);
    double center = taps[nt/2];
    for (size_t i = 0; i < nt; i++)
        CHECK(fabs(taps[i]) <= fabs(center) * 1.5 + 0.1);
    double sum = 0.0;
    for (size_t i = 0; i < nt; i++) sum += taps[i];
    CHECK(sum > 0.01 && sum < 1.0);
    PASS(); return 0;
}

static int test_null_safety(void) {
    TEST(null_safety);
    audio_buffer_free(NULL);
    audio_buffer_zero(NULL);
    CHECK(audio_buffer_alloc(0, 1) == NULL);
    CHECK(audio_rms(NULL, 10) == 0.0);
    CHECK(audio_peak(NULL, 10) == 0.0);
    PASS(); return 0;
}

int main(void) {
    printf("=== Core Audio DSP Tests ===\n");
    int fail = 0;
    fail |= test_buffer_alloc();
    fail |= test_buffer_zero();
    fail |= test_pcm_format();
    fail |= test_float_to_pcm();
    fail |= test_pcm_roundtrip();
    fail |= test_rms();
    fail |= test_peak_crest();
    fail |= test_db_conversion();
    fail |= test_dither();
    fail |= test_antialias();
    fail |= test_null_safety();
    printf("\nResults: %d/%d tests passed\n", tests_passed, tests_run);
    return fail;
}