#include "audio_stft.h"
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include <stdio.h>
static int tr=0,tp=0;
#define T(n) do{tr++;printf("  TEST %s... ",#n);}while(0)
#define C(c) do{if(!(c)){printf("FAIL %s:%d\n",__FILE__,__LINE__);return 1;}}while(0)
#define P() do{tp++;printf("OK\n");}while(0)
static int t_cfg(void){T(cfg);stft_config_t c=stft_config_init(256,128,WINDOW_HANN);C(c.frame_size==256);C(c.fft_size>=256);C(c.hop_size==128);C(c.window!=NULL);stft_config_free(&c);P();return 0;}
static int t_nf(void){T(num_frames);C(stft_num_frames(1000,256,128)==6);P();return 0;}
static int t_rnd(void){T(roundtrip);size_t N=512;double*s=(double*)malloc(N*8);for(size_t i=0;i<N;i++)s[i]=sin(2*M_PI*440*i/16000);stft_config_t c=stft_config_init(128,64,WINDOW_HANN);size_t nf=stft_num_frames(N,c.frame_size,c.hop_size);stft_spectrogram_t*sp=stft_spectrogram_alloc(nf,c.fft_size/2+1,c.fft_size,c.hop_size,16000);C(sp!=NULL);C(stft_analyze(s,N,&c,sp)==0);for(size_t i=0;i<nf*(c.fft_size/2+1);i++)C(sp->magnitude[i]>=0);double*r=calloc(N+256,8);size_t rl=N+256;C(stft_synthesize(sp,&c,r,&rl)==0);double corr=0;for(size_t i=0;i<N&&i<rl;i++)corr+=s[i]*r[i];C(corr>0);free(s);free(r);stft_spectrogram_free(sp);stft_config_free(&c);P();return 0;}
static int t_gl(void){T(griffin_lim);size_t N=256;double*s=malloc(N*8);for(size_t i=0;i<N;i++)s[i]=sin(2*M_PI*220*i/8000)*0.5;stft_config_t c=stft_config_init(128,64,WINDOW_HANN);size_t nf=stft_num_frames(N,c.frame_size,c.hop_size);stft_spectrogram_t*sp=stft_spectrogram_alloc(nf,c.fft_size/2+1,c.fft_size,c.hop_size,8000);C(stft_analyze(s,N,&c,sp)==0);C(stft_griffin_lim(sp,&c,5)==0);for(size_t i=0;i<nf*(c.fft_size/2+1);i++){C(sp->phase[i]>=-M_PI-0.01);C(sp->phase[i]<=M_PI+0.01);}free(s);stft_spectrogram_free(sp);stft_config_free(&c);P();return 0;}
int main(void){printf("=== STFT Tests ===\n");int f=0;f|=t_cfg();f|=t_nf();f|=t_rnd();f|=t_gl();printf("\nResults: %d/%d passed\n",tp,tr);return f;}