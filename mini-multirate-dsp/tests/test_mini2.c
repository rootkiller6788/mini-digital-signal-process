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
    printf("T14: multistage_decimator\n"); fflush(stdout);
    multistage_decimator_t md = multistage_decimator_design(16, 16000, 200, 80);
    assert(md.num_stages > 0);
    size_t N=256;
    double *xs = malloc(N*sizeof(double));
    for(size_t i=0;i<N;i++) xs[i]=sin(2*M_PI*100*i/16000);
    size_t no;
    double *ys = malloc(N*sizeof(double));
    multistage_decimator_execute(&md, xs, N, ys, &no);
    assert(no > 0);
    free(xs); free(ys);
    multistage_decimator_free(&md);
    printf("  OK\n");

    printf("T15: QMF bank\n"); fflush(stdout);
    two_channel_fb_t fb = qmf_bank_design(32, 60);
    assert(fb.filter_len == 32);
    double *xv = malloc(128*sizeof(double));
    for(int i=0;i<128;i++) xv[i]=sin(2*M_PI*0.05*i)+0.5*sin(2*M_PI*0.3*i);
    double *v0 = calloc(128,sizeof(double));
    double *v1 = calloc(128,sizeof(double));
    size_t sl;
    qmf_analysis(&fb, xv, 128, v0, v1, &sl);
    assert(sl > 0);
    double *yv = calloc(256,sizeof(double));
    size_t yl;
    qmf_synthesis(&fb, v0, v1, sl, yv, &yl);
    assert(yl > 0);
    double snr = qmf_pr_quality(&fb, xv, 128);
    printf("  OK (SNR=%.1f dB)\n", snr);
    free(xv); free(v0); free(v1); free(yv);
    two_channel_fb_free(&fb);

    printf("T16: CQF bank\n"); fflush(stdout);
    fb = cqf_bank_design(16, 60);
    assert(fb.filter_len == 16);
    two_channel_fb_free(&fb);
    printf("  OK\n");

    printf("T17: M-channel FB\n"); fflush(stdout);
    m_channel_fb_t mfb = m_channel_fb_design(4, 32, 60, 1000);
    assert(mfb.M == 4);
    m_channel_fb_free(&mfb);
    printf("  OK\n");

    printf("T18: farrow_src\n"); fflush(stdout);
    farrow_src_t farrow = farrow_src_design(3, 100, 150);
    assert(farrow.poly_order == 3);
    farrow_src_free(&farrow);
    printf("  OK\n");

    printf("T19: audio_src\n"); fflush(stdout);
    audio_src_t audio = audio_src_design(160, 147, 44100, 100);
    assert(audio.src_engine);
    audio_src_free(&audio);
    printf("  OK\n");

    printf("T20: delta_sigma\n"); fflush(stdout);
    delta_sigma_decimator_t dsd = delta_sigma_decimator_design(6144000, 48000, 2);
    assert(dsd.osr == 128);
    delta_sigma_decimator_free(&dsd);
    printf("  OK\n");

    printf("T21: subband_bit_alloc\n"); fflush(stdout);
    uint32_t ba[4];
    subband_bit_allocation(4, 16, ba);
    assert(ba[0]+ba[1]+ba[2]+ba[3] == 16);
    printf("  OK\n");

    printf("T22: sdr_chain\n"); fflush(stdout);
    sdr_decimation_chain_t chain = sdr_decimation_chain_design(100e6, 40e3, 100e3);
    assert(chain.total_decimation > 0);
    sdr_decimation_chain_free(&chain);
    printf("  OK\n");

    printf("\nALL MINI2 TESTS PASSED!\n");
    return 0;
}
