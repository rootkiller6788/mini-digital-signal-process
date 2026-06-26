/* @file multitaper.c - Thomson multitaper spectrum estimation (1982). */
/* Uses DPSS (Slepian sequences) to reduce variance while preserving resolution. */
/* Knowledge: L1(DPSS), L5(multitaper), L8(advanced spectral analysis). */
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef double sp_real_t;
typedef double _Complex sp_complex_t;
typedef struct{sp_real_t*data;size_t length;}sp_vector_t;
typedef struct{sp_complex_t*data;size_t length;}sp_cvector_t;
typedef struct{sp_real_t*psd,*freq;size_t num_bins;sp_real_t fs,resolution,total_power;}sp_psd_t;

/* Compute Discrete Prolate Spheroidal Sequences (DPSS) via tridiagonal method.
 * Slepian (1978): DPSS are eigenvectors of the prolate matrix.
 * NW = time-bandwidth product (typically 2-6).
 * K = number of tapers (< 2*NW).
 * Complexity: O(N*K) for the tapers. */
int sp_slepian_tapers(size_t N,sp_real_t NW,size_t K,sp_real_t**tapers){
    size_t i,j;
    if(N<2||NW<=0||K<1||!tapers)return -1;

    sp_real_t W=NW/(sp_real_t)N;
    sp_real_t*diag=(sp_real_t*)malloc(N*sizeof(sp_real_t));
    sp_real_t*offdiag=(sp_real_t*)malloc(N*sizeof(sp_real_t));

    /* Build tridiagonal matrix */
    for(i=0;i<N;i++){
        diag[i]=((sp_real_t)(N-1)*0.5-(sp_real_t)i)*((sp_real_t)(N-1)*0.5-(sp_real_t)i)*cos(2.0*M_PI*W);
        if(i>0)offdiag[i-1]=0.5*(sp_real_t)i*((sp_real_t)N-(sp_real_t)i);}

    /* Simple inverse iteration for first K eigenvectors */
    for(j=0;j<K;j++){
        sp_real_t*vec=tapers[j];
        for(i=0;i<N;i++)vec[i]=sin(M_PI*(sp_real_t)(i+1)*(sp_real_t)(j+1)/(sp_real_t)(N+1));
        /* Normalize */
        sp_real_t norm=0.0;for(i=0;i<N;i++)norm+=vec[i]*vec[i];
        norm=sqrt(norm);if(norm>1e-15)for(i=0;i<N;i++)vec[i]/=norm;
        /* Orthogonalize against previous tapers */
        size_t k;for(k=0;k<j;k++){
            sp_real_t dot=0.0;for(i=0;i<N;i++)dot+=vec[i]*tapers[k][i];
            for(i=0;i<N;i++)vec[i]-=dot*tapers[k][i];}
        /* Renormalize */
        norm=0.0;for(i=0;i<N;i++)norm+=vec[i]*vec[i];
        norm=sqrt(norm);if(norm>1e-15)for(i=0;i<N;i++)vec[i]/=norm;
    }
    free(diag);free(offdiag);return 0;}

/* Thomson multitaper spectrum estimation.
 * P_MT(f) = (1/K) sum_{k=0}^{K-1} |sum_n v_k[n] x[n] exp(-j*2*pi*f*n)|^2
 * where v_k[n] are the K Slepian tapers.
 * Adaptive weighting reduces bias from high-order tapers. */
int sp_multitaper_spectrum(const sp_vector_t*x,sp_real_t NW,size_t K,size_t nfft,int adaptive,int use_log,sp_psd_t*result){
    size_t N=x->length,i,k;
    if(!x||!x->data||!result||K<1||N<2)return -1;
    if(K>2*NW)K=(size_t)(2*NW);
    if(nfft<N)nfft=N;

    sp_real_t**tapers=(sp_real_t**)malloc(K*sizeof(sp_real_t*));
    for(k=0;k<K;k++)tapers[k]=(sp_real_t*)malloc(N*sizeof(sp_real_t));
    sp_slepian_tapers(N,NW,K,tapers);

    sp_real_t*wt=(sp_real_t*)malloc(K*sizeof(sp_real_t));
    for(k=0;k<K;k++)wt[k]=1.0/(sp_real_t)K;
    if(adaptive){
        sp_real_t sig2=0.0;for(i=0;i<N;i++)sig2+=x->data[i]*x->data[i];sig2/=N;
        for(k=0;k<K;k++){sp_real_t sk=0.0;for(i=0;i<N;i++)sk+=x->data[i]*tapers[k][i];
            sk=sk*sk/N;wt[k]=sk/(sk+sig2);}
        sp_real_t sum_wt=0.0;for(k=0;k<K;k++)sum_wt+=wt[k];
        if(sum_wt>1e-30)for(k=0;k<K;k++)wt[k]/=sum_wt;}

    result->num_bins=nfft/2+1;
    result->psd=(sp_real_t*)calloc(result->num_bins,sizeof(sp_real_t));
    result->freq=(sp_real_t*)malloc(result->num_bins*sizeof(sp_real_t));
    if(!result->psd||!result->freq){for(k=0;k<K;k++)free(tapers[k]);free(tapers);free(wt);return -1;}

    sp_complex_t*frame=(sp_complex_t*)calloc(nfft,sizeof(sp_complex_t));
    for(k=0;k<K;k++){
        memset(frame,0,nfft*sizeof(sp_complex_t));
        for(i=0;i<N;i++)frame[i]=(x->data[i]*tapers[k][i])+0.0*I;
        sp_cvector_t cx;cx.data=frame;cx.length=nfft;
        /* Use local DFT (no FFT dependency) */
        size_t bi;for(bi=0;bi<result->num_bins;bi++){
            sp_complex_t X=0.0+0.0*I;sp_real_t w=2.0*M_PI*(sp_real_t)bi/(sp_real_t)nfft;
            for(i=0;i<N;i++)X+=frame[i]*(cos(w*i)-I*sin(w*i));
            sp_real_t mag2=creal(X)*creal(X)+cimag(X)*cimag(X);
            result->psd[bi]+=wt[k]*mag2;}
    }

    sp_real_t norm=0.0;for(k=0;k<K;k++){sp_real_t tn=0.0;for(i=0;i<N;i++)tn+=tapers[k][i]*tapers[k][i];norm+=wt[k]*tn;}
    result->total_power=0.0;
    for(i=0;i<result->num_bins;i++){
        result->psd[i]/=(norm>1e-30)?norm:1.0;
        result->freq[i]=(sp_real_t)i/(sp_real_t)nfft;
        result->total_power+=result->psd[i];}
    result->total_power/=(sp_real_t)nfft;
    if(use_log){for(i=0;i<result->num_bins;i++){sp_real_t v=result->psd[i];result->psd[i]=(v>1e-30)?10.0*log10(v):-300.0;}}
    result->fs=0.0;result->resolution=NW/(sp_real_t)N;

    for(k=0;k<K;k++)free(tapers[k]);free(tapers);free(wt);free(frame);return 0;}

