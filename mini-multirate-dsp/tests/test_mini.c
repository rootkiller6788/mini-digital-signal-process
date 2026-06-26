#include "multirate_core.h"
#include "multirate_filters.h"
#include "multirate_converter.h"
#include "multirate_filterbank.h"
#include "multirate_applications.h"
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <math.h>

int main(void) {
    printf("T1: downsample_direct\n"); fflush(stdout);
    double x[] = {1,2,3,4,5,6}; size_t ol;
    double *y = downsample_direct(x, 6, 2, &ol);
    assert(y && ol == 3); free(y);
    printf("  OK\n");

    printf("T2: upsample_zero_insert\n"); fflush(stdout);
    y = upsample_zero_insert(x, 3, 2, &ol);
    assert(y && ol == 6); free(y);
    printf("  OK\n");

    printf("T3: upsample_zoh\n"); fflush(stdout);
    y = upsample_zero_order_hold(x, 2, 3, &ol);
    assert(y); free(y);
    printf("  OK\n");

    printf("T4: upsample_linear\n"); fflush(stdout);
    double x2[] = {0, 3};
    y = upsample_linear(x2, 2, 3, &ol);
    assert(y && ol == 4); free(y);
    printf("  OK\n");

    printf("T5: src_ratio_init\n"); fflush(stdout);
    src_ratio_t r = src_ratio_init(160, 147, 44100);
    assert(r.L == 160);
    printf("  OK\n");

    printf("T6: prime_factorize\n"); fflush(stdout);
    uint32_t fac[32];
    uint32_t n = prime_factorize(12, fac);
    assert(n == 3);
    printf("  OK\n");

    printf("T7: polyphase_decomp\n"); fflush(stdout);
    double h[] = {1,2,3,4,5,6};
    polyphase_decomp_t poly = polyphase_decomp_create(h, 6, 2);
    assert(poly.M == 2);
    polyphase_decomp_free(&poly);
    printf("  OK\n");

    printf("T8: fir_lowpass_kaiser\n"); fflush(stdout);
    multirate_filter_spec_t spec = {0.2, 0.25, 0, 0, 60, 0.1};
    double hf[73];
    fir_lowpass_kaiser(&spec, hf, 73);
    printf("  OK\n");

    printf("T9: halfband_design\n"); fflush(stdout);
    halfband_filter_t hb = halfband_filter_design(15, 0.1, 60.0);
    assert(hb.num_coeffs == 16);
    halfband_filter_free(&hb);
    printf("  OK\n");

    printf("T10: nyquist_design\n"); fflush(stdout);
    double nc[21];
    nyquist_filter_design(3, 19, 0.05, 80.0, nc);
    printf("  OK\n");

    printf("T11: rational_src_design\n"); fflush(stdout);
    rational_src_t src = rational_src_design(3, 2, 100, 80);
    assert(src.proto_len > 0);
    printf("  OK (len=%u)\n", src.proto_len);

    printf("T12: rational_src_process_block\n"); fflush(stdout);
    double in[20];
    for(int i=0;i<20;i++) in[i]=sin(2*M_PI*i/10);
    size_t no;
    double *out = rational_src_process_block(&src, in, 20, &no);
    assert(out && no > 0); free(out);
    printf("  OK (%zu out)\n", no);

    printf("T13: src_energy\n"); fflush(stdout);
    double econ = src_energy_conservation(&src, in, 20);
    printf("  OK (%.4f)\n", econ);
    rational_src_free(&src);

    printf("T14: multistage_decimator\n"); fflush(stdout);
    multistage_decimator_t md = multistage_decimator_design(16, 16000, 200, 80);
    assert(md.num_stages > 0);
    multistage_decimator_free(&md);
    printf("  OK\n");

    printf("T15: QMF bank\n"); fflush(stdout);
    two_channel_fb_t fb = qmf_bank_design(32, 60);
    assert(fb.filter_len == 32);
    two_channel_fb_free(&fb);
    printf("  OK\n");

    printf("T16: CQF bank\n"); fflush(stdout);
    fb = cqf_bank_design(16, 60);
    assert(fb.filter_len == 16);
    two_channel_fb_free(&fb);
    printf("  OK\n");

    printf("T17: farrow_src\n"); fflush(stdout);
    farrow_src_t farrow = farrow_src_design(3, 100, 150);
    assert(farrow.poly_order == 3);
    farrow_src_free(&farrow);
    printf("  OK\n");

    printf("T18: audio_src\n"); fflush(stdout);
    audio_src_t audio = audio_src_design(160, 147, 44100, 100);
    assert(audio.src_engine != NULL);
    audio_src_free(&audio);
    printf("  OK\n");

    printf("T19: delta_sigma\n"); fflush(stdout);
    delta_sigma_decimator_t dsd = delta_sigma_decimator_design(6144000, 48000, 2);
    assert(dsd.osr == 128);
    delta_sigma_decimator_free(&dsd);
    printf("  OK\n");

    printf("T20: subband_bit_alloc\n"); fflush(stdout);
    uint32_t ba[4];
    subband_bit_allocation(4, 16, ba);
    assert(ba[0]+ba[1]+ba[2]+ba[3] == 16);
    printf("  OK\n");

    printf("T21: sdr_chain\n"); fflush(stdout);
    sdr_decimation_chain_t chain = sdr_decimation_chain_design(100e6, 40e3, 100e3);
    assert(chain.total_decimation > 0);
    sdr_decimation_chain_free(&chain);
    printf("  OK\n");

    printf("\nALL MINI TESTS PASSED!\n");
    return 0;
}
