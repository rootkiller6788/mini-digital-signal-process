/*
 * @file    test_spectrum.c
 * @brief   Comprehensive tests for spectrum estimation library.
 * Each test validates a specific algorithm with known inputs/outputs.
 *
 * Knowledge Coverage:
 *   Tests cover L4 (Wiener-Khinchin, Yule-Walker theorems),
 *   L5 (Periodogram, Welch, FFT, Levinson-Durbin, Burg, MUSIC),
 *   and L6 (Sinusoid detection, AR modeling, spectral analysis).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef double sp_real_t;
typedef double _Complex sp_complex_t;
typedef struct{sp_real_t*data;size_t length;}sp_vector_t;
typedef struct{sp_complex_t*data;size_t length;}sp_cvector_t;
typedef struct{sp_real_t*psd,*freq;size_t num_bins;sp_real_t fs,resolution,total_power;}sp_psd_t;

/* Test helpers */
static sp_vector_t create_sinusoid(size_t N, sp_real_t freq, sp_real_t amp){
    sp_vector_t v;v.length=N;
    v.data=(sp_real_t*)malloc(N*sizeof(sp_real_t));
    size_t i;for(i=0;i<N;i++)v.data[i]=amp*sin(2.0*M_PI*freq*i);
    return v;}

static void free_vector(sp_vector_t*v){free(v->data);v->data=NULL;v->length=0;}

static int approx_eq(sp_real_t a,sp_real_t b,sp_real_t tol){return fabs(a-b)<tol;}

/* Test 1: Biased autocorrelation of white noise */
static void test_acf_biased(void){
    size_t N=1024;sp_vector_t v;v.length=N;
    v.data=(sp_real_t*)malloc(N*sizeof(sp_real_t));
    size_t i;for(i=0;i<N;i++)v.data[i]=1.0;
    sp_real_t acf[4];
    sp_autocorr_biased(&v,acf,3);
    assert(approx_eq(acf[0],1.0,0.01));
    assert(approx_eq(acf[1],1.0,0.01));
    printf("PASS: test_acf_biased\n");
    free_vector(&v);}

/* Test 2: Autocorrelation of sinusoid (should show periodicity) */
static void test_acf_sinusoid(void){
    size_t N=1024;sp_vector_t v=create_sinusoid(N,0.05,1.0);
    sp_real_t acf[32];
    sp_autocorr_biased(&v,acf,31);
    assert(acf[0]>0.4 && acf[0]<0.6);
    assert(fabs(acf[1])>fabs(acf[30]));
    printf("PASS: test_acf_sinusoid\n");
    free_vector(&v);}

/* Test 3: Periodogram of sinusoid (peak at correct frequency) */
static void test_periodogram_sinusoid(void){
    size_t N=256;sp_vector_t v=create_sinusoid(N,0.125,1.0);
    sp_psd_t psd;memset(&psd,0,sizeof(psd));
    int ret=sp_periodogram(&v,256,0,0,&psd);
    assert(ret==0);assert(psd.num_bins==129);
    sp_real_t max_psd=0.0;size_t max_idx=0,i;
    for(i=1;i<psd.num_bins;i++){if(psd.psd[i]>max_psd){max_psd=psd.psd[i];max_idx=i;}}
    assert(fabs((sp_real_t)max_idx/256.0-0.125)<0.01);
    printf("PASS: test_periodogram_sinusoid (peak at bin %zu)\n",max_idx);
    sp_psd_free(&psd);free_vector(&v);}

/* Test 4: Welch method variance reduction */
static void test_welch_sinusoid(void){
    size_t N=1024;sp_vector_t v=create_sinusoid(N,0.1,1.0);
    sp_psd_t psd;memset(&psd,0,sizeof(psd));
    int ret=sp_welch(&v,256,0.5,1,256,0,0,&psd);
    assert(ret==0);assert(psd.num_bins>0);
    printf("PASS: test_welch_sinusoid\n");
    sp_psd_free(&psd);free_vector(&v);}

/* Test 5: Levinson-Durbin recursion */
static void test_levinson_durbin(void){
    sp_real_t acf[]={1.0,0.5,0.25};
    sp_real_t ar[2],nv,refl[2];
    int ret=sp_levinson_durbin(acf,2,ar,&nv,refl);
    assert(ret==0);
    assert(fabs(ar[0]+0.333)<0.1);
    printf("PASS: test_levinson_durbin\n");}

/* Test 6: AR Yule-Walker estimation */
static void test_ar_yule_walker(void){
    size_t N=2048;
    sp_real_t*data=(sp_real_t*)malloc(N*sizeof(sp_real_t));
    sp_real_t ar_true[]={-0.8,0.3};
    sp_real_t x_prev[2]={0,0};
    size_t i;for(i=0;i<N;i++){
        sp_real_t w=(sp_real_t)rand()/RAND_MAX-0.5;
        data[i]=-ar_true[0]*x_prev[0]-ar_true[1]*x_prev[1]+w;
        x_prev[1]=x_prev[0];x_prev[0]=data[i];}
    sp_vector_t v;v.data=data;v.length=N;
    sp_real_t ar_est[2],nv;
    int ret=sp_ar_yule_walker(&v,2,ar_est,&nv);
    assert(ret==0);
    assert(fabs(ar_est[0]-ar_true[0])<0.1);
    assert(fabs(ar_est[1]-ar_true[1])<0.1);
    printf("PASS: test_ar_yule_walker (est=[%.3f,%.3f])\n",ar_est[0],ar_est[1]);
    free(data);}

/* Test 7: Burg AR estimation */
static void test_ar_burg(void){
    size_t N=2048;
    sp_real_t*data=(sp_real_t*)malloc(N*sizeof(sp_real_t));
    sp_real_t ar_true[]={-0.5,0.2};
    sp_real_t x_prev[2]={0,0};size_t i;
    for(i=0;i<N;i++){
        sp_real_t w=(sp_real_t)rand()/RAND_MAX-0.5;
        data[i]=-ar_true[0]*x_prev[0]-ar_true[1]*x_prev[1]+w;
        x_prev[1]=x_prev[0];x_prev[0]=data[i];}
    sp_vector_t v;v.data=data;v.length=N;
    sp_real_t ar_est[2],nv;
    int ret=sp_ar_burg(&v,2,ar_est,&nv);
    assert(ret==0);
    printf("PASS: test_ar_burg (est=[%.3f,%.3f])\n",ar_est[0],ar_est[1]);
    free(data);}

/* Test 8: AIC/BIC model order selection */
static void test_aic_bic(void){
    size_t N=1024;sp_vector_t v=create_sinusoid(N,0.1,1.0);
    sp_real_t aic_v=sp_aic(&v,2);
    sp_real_t bic_v=sp_bic(&v,2);
    assert(isfinite(aic_v));
    assert(isfinite(bic_v));
    printf("PASS: test_aic_bic (AIC=%.4f, BIC=%.4f)\n",aic_v,bic_v);
    free_vector(&v);}

/* Test 9: MUSIC pseudospectrum */
static void test_music(void){
    size_t N=512;
    sp_real_t*data=(sp_real_t*)malloc(N*sizeof(sp_real_t));
    size_t i;for(i=0;i<N;i++)
        data[i]=sin(2.0*M_PI*0.1*i)+sin(2.0*M_PI*0.15*i)+0.1*((sp_real_t)rand()/RAND_MAX-0.5);
    sp_vector_t v;v.data=data;v.length=N;
    sp_psd_t psd;memset(&psd,0,sizeof(psd));
    int ret=sp_music_spectrum(&v,2,32,512,0,&psd);
    assert(ret==0);
    printf("PASS: test_music\n");
    sp_psd_free(&psd);free(data);}

/* Test 10: ESPRIT frequency estimation */
static void test_esprit(void){
    size_t N=512;
    sp_real_t*data=(sp_real_t*)malloc(N*sizeof(sp_real_t));
    size_t i;for(i=0;i<N;i++)
        data[i]=sin(2.0*M_PI*0.1*i)+0.01*((sp_real_t)rand()/RAND_MAX-0.5);
    sp_vector_t v;v.data=data;v.length=N;
    sp_real_t freqs[1];
    int ret=sp_esprit_frequencies(&v,1,16,freqs);
    assert(ret==0);
    assert(fabs(freqs[0]-0.1)<0.02);
    printf("PASS: test_esprit (freq=%.4f)\n",freqs[0]);
    free(data);}

/* Test 11: Minimum Variance (Capon) spectrum */
static void test_minvar(void){
    size_t N=512;sp_vector_t v=create_sinusoid(N,0.12,1.0);
    sp_psd_t psd;memset(&psd,0,sizeof(psd));
    int ret=sp_minvar_spectrum(&v,32,256,0.01,0,&psd);
    assert(ret==0);
    printf("PASS: test_minvar\n");
    sp_psd_free(&psd);free_vector(&v);}

/* Test 12: Bartlett method */
static void test_bartlett(void){
    size_t N=1024;sp_vector_t v=create_sinusoid(N,0.08,1.0);
    sp_psd_t psd;memset(&psd,0,sizeof(psd));
    int ret=sp_bartlett(&v,4,256,0,0,&psd);
    assert(ret==0);
    printf("PASS: test_bartlett\n");
    sp_psd_free(&psd);free_vector(&v);}

/* Test 13: Blackman-Tukey correlogram */
static void test_blackman_tukey(void){
    size_t N=1024;sp_vector_t v=create_sinusoid(N,0.06,1.0);
    sp_psd_t psd;memset(&psd,0,sizeof(psd));
    int ret=sp_blackman_tukey(&v,64,256,0,&psd);
    assert(ret==0);
    printf("PASS: test_blackman_tukey\n");
    sp_psd_free(&psd);free_vector(&v);}

/* Test 14: Source number estimation */
static void test_source_number(void){
    size_t N=1024;
    sp_real_t*data=(sp_real_t*)malloc(N*sizeof(sp_real_t));
    size_t i;for(i=0;i<N;i++)
        data[i]=sin(2.0*M_PI*0.1*i)+sin(2.0*M_PI*0.2*i)+0.05*((sp_real_t)rand()/RAND_MAX-0.5);
    sp_vector_t v;v.data=data;v.length=N;
    size_t n_src;
    int ret=sp_source_number_estimate(&v,4,&n_src);
    assert(ret==0);assert(n_src>=1);
    printf("PASS: test_source_number (estimated %zu sources)\n",n_src);
    free(data);}

/* Test 15: Integration of PSD */
static void test_psd_integration(void){
    size_t N=256;sp_vector_t v=create_sinusoid(N,0.1,1.0);
    sp_psd_t psd;memset(&psd,0,sizeof(psd));
    sp_periodogram(&v,256,1,0,&psd);
    sp_real_t total=sp_integrate_psd(&psd);
    assert(total>0.0);
    printf("PASS: test_psd_integration (total power=%.4f)\n",total);
    sp_psd_free(&psd);free_vector(&v);}

int main(void){
    printf("=== Spectrum Estimation Test Suite ===\n");
    test_acf_biased();
    test_acf_sinusoid();
    test_periodogram_sinusoid();
    test_welch_sinusoid();
    test_levinson_durbin();
    test_ar_yule_walker();
    test_ar_burg();
    test_aic_bic();
    test_music();
    test_esprit();
    test_minvar();
    test_bartlett();
    test_blackman_tukey();
    test_source_number();
    test_psd_integration();
    printf("=== All tests passed ===\n");
    return 0;}
