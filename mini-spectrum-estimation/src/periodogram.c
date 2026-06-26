/* @file periodogram.c - Classical non-parametric spectrum estimation. */
/* Periodogram(Schuster1898), Bartlett(1948), Welch(1967), Blackman-Tukey(1958). */
/* Knowledge: L1(PSD), L2(bias/variance), L3(DFT), L4(Wiener-Khinchin), L5(FFT). */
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

static size_t bit_rev(size_t x,size_t bits){
    size_t r=0,i;for(i=0;i<bits;i++){r=(r<<1)|(x&1);x>>=1;}return r;}

int sp_fft_radix2(sp_cvector_t*x,int inverse){
    size_t N=x->length,bits=0,i,s,k;sp_complex_t*d=x->data;
    if(N<2||(N&(N-1))!=0)return -1;
    {size_t t=N;while(t>>=1)bits++;}
    for(i=0;i<N;i++){size_t r=bit_rev(i,bits);if(r>i){sp_complex_t t=d[i];d[i]=d[r];d[r]=t;}}
    for(s=1;s<=bits;s++){
        size_t m=(size_t)1<<s,half=m>>1;
        sp_complex_t wm=cos(2.0*M_PI/m)-I*sin(2.0*M_PI/m);
        if(inverse)wm=conj(wm);
        for(k=0;k<N;k+=m){
            sp_complex_t w=1.0+0.0*I;
            for(i=0;i<half;i++){
                sp_complex_t t=w*d[k+i+half],u=d[k+i];
                d[k+i]=u+t;d[k+i+half]=u-t;w*=wm;
            }}}
    if(inverse){for(i=0;i<N;i++)d[i]/=(double)N;}
    return 0;}

size_t sp_next_pow2(size_t n){size_t p=1;while(p<n)p<<=1;return p;}

int sp_periodogram(const sp_vector_t*x,size_t nfft,int rem_mean,int use_log,sp_psd_t*r){
    size_t N=x->length,i;
    if(!x||!x->data||!r)return -1;if(nfft<N)nfft=N;
    sp_complex_t*c=(sp_complex_t*)calloc(nfft,sizeof(sp_complex_t));if(!c)return -1;
    double mean=0.0;if(rem_mean){for(i=0;i<N;i++)mean+=x->data[i];mean/=(double)N;}
    for(i=0;i<N;i++)c[i]=(x->data[i]-mean)+0.0*I;
    sp_cvector_t cx;cx.data=c;cx.length=nfft;sp_fft_radix2(&cx,0);
    r->num_bins=nfft/2+1;
    r->psd=(sp_real_t*)malloc(r->num_bins*sizeof(sp_real_t));
    r->freq=(sp_real_t*)malloc(r->num_bins*sizeof(sp_real_t));
    if(!r->psd||!r->freq){free(c);return -1;}
    r->total_power=0.0;
    for(i=0;i<r->num_bins;i++){
        double m2=creal(c[i])*creal(c[i])+cimag(c[i])*cimag(c[i]);
        r->psd[i]=m2/(double)N;r->freq[i]=(double)i/(double)nfft;
        r->total_power+=r->psd[i];}
    for(i=1;i<r->num_bins-1;i++)r->psd[i]*=2.0;
    r->total_power/=(double)nfft;
    if(use_log){for(i=0;i<r->num_bins;i++){double v=r->psd[i];r->psd[i]=(v>1e-30)?10.0*log10(v):-300.0;}}
    r->fs=0.0;r->resolution=1.0/(double)nfft;free(c);return 0;}

int sp_welch(const sp_vector_t*x,size_t seg_len,double overlap,int win_type,
             size_t nfft,int rem_mean,int use_log,sp_psd_t*r){
    size_t N=x->length,i,seg;size_t step=(size_t)(seg_len*(1.0-overlap));if(step<1)step=1;
    size_t nsegs=(N-seg_len)/step+1;if(nsegs<1){seg_len=N;step=N;nsegs=1;}
    if(nfft<seg_len)nfft=seg_len;
    r->num_bins=nfft/2+1;
    r->psd=(sp_real_t*)calloc(r->num_bins,sizeof(sp_real_t));
    r->freq=(sp_real_t*)malloc(r->num_bins*sizeof(sp_real_t));
    if(!r->psd||!r->freq)return -1;
    double*wc=(double*)malloc(seg_len*sizeof(double));double sw2=0.0;
    for(i=0;i<seg_len;i++){wc[i]=0.5*(1.0-cos(2.0*M_PI*i/(double)(seg_len-1)));sw2+=wc[i]*wc[i];}
    sp_complex_t*c=(sp_complex_t*)calloc(nfft,sizeof(sp_complex_t));
    sp_cvector_t cx;cx.data=c;cx.length=nfft;
    for(seg=0;seg<nsegs;seg++){
        size_t off=seg*step;memset(c,0,nfft*sizeof(sp_complex_t));
        for(i=0;i<seg_len;i++)c[i]=(x->data[off+i])*wc[i]+0.0*I;
        sp_fft_radix2(&cx,0);
        for(i=0;i<r->num_bins;i++){double m2=creal(c[i])*creal(c[i])+cimag(c[i])*cimag(c[i]);r->psd[i]+=m2;}}
    double norm=(double)nsegs*sw2;r->total_power=0.0;
    for(i=0;i<r->num_bins;i++){r->psd[i]/=norm;r->freq[i]=(double)i/(double)nfft;}
    for(i=1;i<r->num_bins-1;i++)r->psd[i]*=2.0;
    for(i=0;i<r->num_bins;i++)r->total_power+=r->psd[i];r->total_power/=(double)nfft;
    if(use_log){for(i=0;i<r->num_bins;i++){double v=r->psd[i];r->psd[i]=(v>1e-30)?10.0*log10(v):-300.0;}}
    r->fs=0.0;r->resolution=(double)nsegs/(double)N;
    free(c);free(wc);return 0;}

int sp_bartlett(const sp_vector_t*x,size_t num_segs,size_t nfft,int rem_mean,int use_log,sp_psd_t*r){
    size_t N=x->length,seg_len=N/num_segs,i,seg;
    if(!x||!x->data||!r||num_segs<1)return -1;
    if(seg_len<2){seg_len=N;num_segs=1;}if(nfft<seg_len)nfft=seg_len;
    r->num_bins=nfft/2+1;
    r->psd=(sp_real_t*)calloc(r->num_bins,sizeof(sp_real_t));
    r->freq=(sp_real_t*)malloc(r->num_bins*sizeof(sp_real_t));
    if(!r->psd||!r->freq)return -1;
    sp_complex_t*c=(sp_complex_t*)calloc(nfft,sizeof(sp_complex_t));
    sp_cvector_t cx;cx.data=c;cx.length=nfft;
    for(seg=0;seg<num_segs;seg++){
        size_t off=seg*seg_len;memset(c,0,nfft*sizeof(sp_complex_t));
        for(i=0;i<seg_len&&(off+i)<N;i++)c[i]=x->data[off+i]+0.0*I;
        sp_fft_radix2(&cx,0);
        for(i=0;i<r->num_bins;i++){double m2=creal(c[i])*creal(c[i])+cimag(c[i])*cimag(c[i]);r->psd[i]+=m2;}}
    double norm=(double)num_segs*(double)seg_len;
    for(i=0;i<r->num_bins;i++){r->psd[i]/=norm;r->freq[i]=(double)i/(double)nfft;}
    for(i=1;i<r->num_bins-1;i++)r->psd[i]*=2.0;r->total_power=0.0;
    for(i=0;i<r->num_bins;i++)r->total_power+=r->psd[i];r->total_power/=(double)nfft;
    if(use_log){for(i=0;i<r->num_bins;i++){double v=r->psd[i];r->psd[i]=(v>1e-30)?10.0*log10(v):-300.0;}}
    r->fs=0.0;r->resolution=(double)num_segs/(double)N;free(c);return 0;}

int sp_blackman_tukey(const sp_vector_t*x,size_t max_lag,size_t nfft,int use_log,sp_psd_t*r){
    size_t N=x->length,k,n;
    if(!x||!x->data||!r||max_lag<1)return -1;
    if(max_lag>=N)max_lag=N-1;if(nfft<2*max_lag)nfft=sp_next_pow2(2*max_lag);
    double*acf=(double*)calloc(max_lag+1,sizeof(double));
    for(k=0;k<=max_lag;k++){double sum=0.0;for(n=0;n<N-k;n++)sum+=x->data[n]*x->data[n+k];acf[k]=sum/(double)N;}
    double*lw=(double*)malloc((max_lag+1)*sizeof(double));
    for(k=0;k<=max_lag;k++)lw[k]=1.0-(double)k/(double)max_lag;
    r->num_bins=nfft/2+1;
    r->psd=(sp_real_t*)calloc(r->num_bins,sizeof(sp_real_t));
    r->freq=(sp_real_t*)malloc(r->num_bins*sizeof(sp_real_t));
    if(!r->psd||!r->freq){free(acf);free(lw);return -1;}
    sp_complex_t*c=(sp_complex_t*)calloc(nfft,sizeof(sp_complex_t));
    c[0]=acf[0]+0.0*I;
    for(k=1;k<=max_lag;k++){double rw=acf[k]*lw[k];c[k]=rw+0.0*I;c[nfft-k]=rw+0.0*I;}
    sp_cvector_t cx;cx.data=c;cx.length=nfft;sp_fft_radix2(&cx,0);
    for(k=0;k<r->num_bins;k++){r->psd[k]=creal(c[k]);r->freq[k]=(double)k/(double)nfft;}
    r->total_power=0.0;for(k=0;k<r->num_bins;k++)r->total_power+=r->psd[k];
    if(use_log){for(k=0;k<r->num_bins;k++){double v=r->psd[k];r->psd[k]=(v>1e-30)?10.0*log10(v):-300.0;}}
    r->fs=0.0;r->resolution=(double)max_lag/(double)N;
    free(acf);free(lw);free(c);return 0;}

double sp_integrate_psd(const sp_psd_t*psd){
    size_t i;double t=0.0;if(!psd||!psd->psd||psd->num_bins<2)return 0.0;
    for(i=0;i<psd->num_bins-1;i++){double df=psd->freq[i+1]-psd->freq[i];t+=0.5*(psd->psd[i]+psd->psd[i+1])*df;}
    return t;}

void sp_psd_free(sp_psd_t*psd){if(psd){free(psd->psd);free(psd->freq);psd->psd=NULL;psd->freq=NULL;psd->num_bins=0;}}
