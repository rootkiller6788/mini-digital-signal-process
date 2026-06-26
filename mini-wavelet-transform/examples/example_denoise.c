/**
 * @file    example_denoise.c
 * @brief   L6: Wavelet denoising example - removes noise from a sinusoidal signal
 */
#include "wavelet_common.h"
#include "haar_wavelet.h"
#include "daubechies_wavelet.h"
#include "dwt_filterbank.h"
#include "wavelet_denoise.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
int main(void) {
    printf("=== Wavelet Denoising Example ===\n");
    int N=128;
    double *clean=malloc(N*sizeof(double));
    double *noisy=malloc(N*sizeof(double));
    double *out=malloc(N*sizeof(double));
    for(int i=0;i<N;i++){
        clean[i]=sin(2*M_PI*i/32.0)+0.5*sin(2*M_PI*i/8.0);
        noisy[i]=clean[i]+0.15*((double)rand()/RAND_MAX-0.5);
    }
    wavelet_filter_t flt;
    daubechies_filter_init(WAVELET_DAUBECHIES_4,4,&flt);
    wavelet_denoise_config_t cfg;
    wden_config_init(&cfg,&flt,WAVELET_THRESH_SOFT,N,3,WAVELET_EXT_PERIODIC);
    wden_process(&cfg,noisy,out);
    double snr_before=0,snr_after=0;
    for(int i=0;i<N;i++){double nb=noisy[i]-clean[i],na=out[i]-clean[i];snr_before+=nb*nb;snr_after+=na*na;}
    printf("SNR before: %.2f dB\n",10*log10(snr_before>0?snr_before:1));
    printf("SNR after:  %.2f dB\n",10*log10(snr_after>0?snr_after:1));
    printf("Improvement: %.2f dB\n",10*log10(snr_before/snr_after));
    wden_config_free(&cfg); wavelet_filter_free(&flt);
    free(clean);free(noisy);free(out);
    return 0;
}
