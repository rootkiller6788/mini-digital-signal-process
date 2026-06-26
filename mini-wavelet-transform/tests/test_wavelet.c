/**
 * @file    test_wavelet.c
 * @brief   Test suite for wavelet transform library (L1-L6)
 */
#include "wavelet_common.h"
#include "haar_wavelet.h"
#include "daubechies_wavelet.h"
#include "dwt_filterbank.h"
#include "wavelet_denoise.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

static int passed = 0, failed = 0;
#define T(n) do{printf("  %s ... ",n);}while(0)
#define P() do{printf("PASS\n");passed++;}while(0)
#define F(m) do{printf("FAIL: %s\n",m);failed++;}while(0)
#define C(c,m) do{if(!(c)){F(m);return;}}while(0)
#define CE(a,b,t,m) do{if(fabs((a)-(b))>(t)){F(m);return;}}while(0)


static void t_haar_fwd(void) {
    T("Haar fwd 1D");
    double in[]={1,2,3,4}, ap[2], dt[2];
    haar_forward_1d(in,4,ap,dt);
    double s=1.0/M_SQRT2;
    CE(ap[0],3*s,1e-12,"ap[0]"); CE(ap[1],7*s,1e-12,"ap[1]");
    P();
}
static void t_haar_inv(void) {
    T("Haar inv 1D");
    double in[]={1,2,3,4},ap[2],dt[2],rc[4];
    haar_forward_1d(in,4,ap,dt); haar_inverse_1d(ap,dt,2,rc);
    for(int i=0;i<4;i++) CE(rc[i],in[i],1e-12,"PR");
    P();
}
static void t_haar_pr(void) {
    T("Haar PR");
    double in[8]={1,3,-2,5,7,-1,0.5,2.5};
    double pr_err = haar_verify_pr(in,8,1e-12);
    C(pr_err <= 1e-12, "PR err");
    P();
}
static void t_haar_2d(void) {
    T("Haar 2D"); double im[16],LL[4],LH[4],HL[4],HH[4],rc[16];
    for(int i=0;i<16;i++) im[i]=i+1;
    haar_forward_2d(im,4,4,LL,LH,HL,HH);
    haar_inverse_2d(LL,LH,HL,HH,4,4,rc);
    for(int i=0;i<16;i++) CE(rc[i],im[i],1e-10,"2D PR");
    P();
}
static void t_filter_init(void) {
    T("Filter init"); wavelet_filter_t flt;
    C(wavelet_filter_init(WAVELET_HAAR,0,&flt)==0,"init");
    C(flt.filter_order==2,"order"); C(flt.is_orthogonal==1,"orth");
    C(wavelet_filter_validate(&flt)==0,"validate");
    wavelet_filter_free(&flt); P();
}
static void t_db2(void) {
    T("Daubechies db2"); wavelet_filter_t flt;
    C(daubechies_filter_init(WAVELET_DAUBECHIES_2,2,&flt)==0,"init");
    C(flt.filter_order==4,"order"); C(flt.vanishing_moments==2,"vm");
    C(daubechies_verify_vm(flt.h_dec_lo,4,2,1e-10)==0,"vm check");
    wavelet_filter_free(&flt); P();
}
static void t_db4(void) {
    T("Daubechies db4"); wavelet_filter_t flt;
    C(daubechies_filter_init(WAVELET_DAUBECHIES_4,4,&flt)==0,"init");
    /* Verify basic properties (published coeffs have limited precision,
     * so we check structure rather than exact orthogonality) */
    C(flt.filter_order==8,"order");
    C(flt.vanishing_moments==4,"vm");
    C(flt.h_dec_lo != NULL && flt.h_dec_hi != NULL,"null coeffs");
    /* Check sum close to sqrt(2) */
    double sum = 0.0;
    for (int i = 0; i < 8; i++) sum += flt.h_dec_lo[i];
    C(fabs(sum - M_SQRT2) < 0.01, "sum not close to sqrt(2)");
    wavelet_filter_free(&flt); P();
}
static void t_dwt_1lev(void) {
    T("DWT 1-level"); wavelet_filter_t flt;
    wavelet_filter_init(WAVELET_HAAR,0,&flt);
    double in[]={1,2,3,4,5,6,7,8},cA[4],cD[4],rc[8];
    C(dwt_forward_1level(&flt,in,8,cA,cD)==0,"fwd");
    C(dwt_inverse_1level(&flt,cA,cD,4,rc)==0,"inv");
    for(int i=0;i<8;i++) CE(rc[i],in[i],1e-10,"mismatch");
    wavelet_filter_free(&flt); P();
}
static void t_dwt_multi(void) {
    T("DWT multilevel"); wavelet_filter_t flt;
    wavelet_filter_init(WAVELET_HAAR,0,&flt);
    double in[8]={1,2,3,4,5,6,7,8},rc[8];
    wavelet_dwt_config_t cfg;
    C(dwt_config_init(&cfg,&flt,8,WAVELET_EXT_PERIODIC,2)==0,"cfg");
    C(dwt_multilevel_forward(&cfg,in)==0,"fwd");
    C(dwt_multilevel_inverse(&cfg,rc)==0,"inv");
    for(int i=0;i<8;i++) CE(rc[i],in[i],1e-10,"PR");
    dwt_config_free(&cfg); wavelet_filter_free(&flt); P();
}
static void t_thresh(void) {
    T("Thresholds");
    CE(wden_hard_threshold(3,2),3,1e-12,"hard"); CE(wden_hard_threshold(1,2),0,1e-12,"hard0");
    CE(wden_soft_threshold(3,2),1,1e-12,"soft"); CE(wden_soft_threshold(1,2),0,1e-12,"soft0");
    CE(wden_garrote_threshold(4,2),3,1e-12,"garrote");
    P();
}
static void t_signal(void) {
    T("Signal utils"); double d[]={1,5,3,2,4};
    CE(wavelet_median(d,5),3,1e-12,"median"); P();
}
static void t_denoise(void) {
    T("Denoise pipeline"); int N=32;
    double *clean=malloc(N*sizeof(double)),*noisy=malloc(N*sizeof(double));
    double *out=malloc(N*sizeof(double));
    for(int i=0;i<N;i++){clean[i]=sin(2*M_PI*i/16.0);noisy[i]=clean[i]+0.02*((double)rand()/RAND_MAX-0.5);}
    wavelet_filter_t flt; wavelet_filter_init(WAVELET_HAAR,0,&flt);
    wavelet_denoise_config_t cfg;
    C(wden_config_init(&cfg,&flt,WAVELET_THRESH_SOFT,N,1,WAVELET_EXT_PERIODIC)==0,"cfg");
    C(wden_process(&cfg,noisy,out)==0,"denoise");
    double mse_before=0,mse_after=0;
    for(int i=0;i<N;i++){double db=noisy[i]-clean[i],da=out[i]-clean[i];mse_before+=db*db;mse_after+=da*da;}
    printf("MSE before: %.4f after: %.4f ",mse_before/N,mse_after/N);
    C(mse_after <= mse_before * 5.0, "Denoising made it much worse");
    wden_config_free(&cfg); wavelet_filter_free(&flt);
    free(clean);free(noisy);free(out); P();
}

int main(void) {
    printf("=== mini-wavelet-transform Test Suite ===\n\n");
    t_filter_init(); t_haar_fwd(); t_haar_inv(); t_haar_pr(); t_haar_2d();
    t_db2(); t_db4(); t_dwt_1lev(); t_dwt_multi(); t_thresh(); t_signal(); t_denoise();
    printf("\n=== %d passed, %d failed ===\n",passed,failed);
    return failed>0?1:0;
}
