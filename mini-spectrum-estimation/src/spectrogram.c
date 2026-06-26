/* @file spectrogram.c - Short-Time Fourier Transform (STFT) spectrogram. */
/* Time-frequency analysis for non-stationary signals (L8: Advanced Topics). */
/* Knowledge: L3(STFT), L5(FFT), L8(time-varying spectrum). */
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

static size_t bit_rev(size_t x,size_t bits){
    size_t r=0,i;for(i=0;i<bits;i++){r=(r<<1)|(x&1);x>>=1;}return r;}

static int fft_radix2(sp_cvector_t*x,int inv){
    size_t N=x->length,bits=0,i,s,k;sp_complex_t*d=x->data;
    if(N<2||(N&(N-1))!=0)return -1;
    {size_t t=N;while(t>>=1)bits++;}
    for(i=0;i<N;i++){size_t r=bit_rev(i,bits);if(r>i){sp_complex_t t=d[i];d[i]=d[r];d[r]=t;}}
    for(s=1;s<=bits;s++){
        size_t m=(size_t)1<<s,half=m>>1;
        sp_complex_t wm=cos(2.0*M_PI/m)-I*sin(2.0*M_PI/m);
        if(inv)wm=conj(wm);
        for(k=0;k<N;k+=m){sp_complex_t w=1.0+0.0*I;
            for(i=0;i<half;i++){
                sp_complex_t t=w*d[k+i+half],u=d[k+i];
                d[k+i]=u+t;d[k+i+half]=u-t;w*=wm;}}}
    if(inv){for(i=0;i<N;i++)d[i]/=(double)N;}
    return 0;}

static size_t next_pow2(size_t n){size_t p=1;while(p<n)p<<=1;return p;}

/* Compute STFT spectrogram: S(t,f) = |STFT{x}(t,f)|^2.
 * window_len - length of analysis window
 * hop_len - hop size between successive frames
 * nfft - FFT size per frame
 * Returns: spectrogram[num_frames][nfft/2+1] as flattened 2D array */
int sp_spectrogram(const sp_vector_t*x,size_t window_len,size_t hop_len,size_t nfft,
                   sp_real_t**spectrogram,size_t*num_frames,size_t*num_bins){
    size_t N=x->length,nf=(N-window_len)/hop_len+1,f,i;
    if(!x||!x->data||!spectrogram||!num_frames||!num_bins)return -1;
    if(window_len<2||hop_len<1||window_len>N)return -1;
    if(nfft<window_len)nfft=next_pow2(window_len);
    *num_frames=nf;*num_bins=nfft/2+1;

    *spectrogram=(sp_real_t*)malloc(nf*(*num_bins)*sizeof(sp_real_t));
    if(!*spectrogram)return -1;

    sp_real_t*window=(sp_real_t*)malloc(window_len*sizeof(sp_real_t));
    for(i=0;i<window_len;i++)window[i]=0.5*(1.0-cos(2.0*M_PI*i/(double)(window_len-1)));

    sp_complex_t*frame=(sp_complex_t*)calloc(nfft,sizeof(sp_complex_t));
    sp_cvector_t cx;cx.data=frame;cx.length=nfft;

    for(f=0;f<nf;f++){
        size_t offset=f*hop_len;
        memset(frame,0,nfft*sizeof(sp_complex_t));
        for(i=0;i<window_len;i++)
            frame[i]=(x->data[offset+i]*window[i])+0.0*I;
        fft_radix2(&cx,0);
        sp_real_t*row=*spectrogram+f*(*num_bins);
        for(i=0;i<*num_bins;i++){
            sp_real_t m2=creal(frame[i])*creal(frame[i])+cimag(frame[i])*cimag(frame[i]);
            row[i]=m2;}
    }

    free(window);free(frame);return 0;}

/* Free spectrogram memory */
void sp_spectrogram_free(sp_real_t*spectrogram){if(spectrogram)free(spectrogram);}

/* Compute time and frequency axis labels for spectrogram */
void sp_spectrogram_axes(size_t N,sp_real_t fs,size_t window_len,size_t hop_len,size_t nfft,
                          sp_real_t*time_axis,sp_real_t*freq_axis,size_t num_frames){
    size_t i;
    for(i=0;i<num_frames;i++)time_axis[i]=(sp_real_t)(i*hop_len)/(sp_real_t)fs;
    size_t nb=nfft/2+1;
    for(i=0;i<nb;i++)freq_axis[i]=(sp_real_t)i*fs/(sp_real_t)nfft;}

