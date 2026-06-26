#include "audio_filter.h"
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include <stdio.h>
static int tr=0,tp=0;
#define T(n) do{tr++;printf("  TEST %s... ",#n);}while(0)
#define C(c) do{if(!(c)){printf("FAIL %s:%d\n",__FILE__,__LINE__);return 1;}}while(0)
#define P() do{tp++;printf("OK\n");}while(0)
static int t_fir(void){T(fir_design);filter_spec_t s={FILTER_LOWPASS,1000,0,0.707,0,48000};double taps[31];C(filter_design_fir_window(FILTER_LOWPASS,&s,31,taps,WINDOW_HAMMING)==0);double sum=0;for(int i=0;i<31;i++)sum+=taps[i];C(sum>0);P();return 0;}
static int t_biquad(void){T(biquad);filter_spec_t s={FILTER_LOWPASS,1000,0,0.707,0,48000};biquad_t bq;biquad_init(&bq);C(filter_design_biquad(&s,&bq)==0);double y=biquad_process(&bq,1.0);C(fabs(y)<2.0);P();return 0;}
static int t_fir_apply(void){T(fir_apply);double taps[7]={0.1,0.15,0.2,0.25,0.2,0.15,0.1};double x[10]={1,0,0,0,0,0,0,0,0,0};double y[10];C(filter_apply_fir(taps,7,x,y,10)==0);C(fabs(y[0]-0.1)<1e-10);C(fabs(y[3]-0.25)<1e-10);P();return 0;}
static int t_freqz(void){T(freqz);double b[3]={0.2,0.3,0.2};double mag[128],ph[128];filter_freqz(b,3,NULL,0,mag,ph,128,48000);C(mag[0]>0);P();return 0;}
int main(void){printf("=== Filter Tests ===\n");int f=0;f|=t_fir();f|=t_biquad();f|=t_fir_apply();f|=t_freqz();printf("\nResults: %d/%d passed\n",tp,tr);return f;}