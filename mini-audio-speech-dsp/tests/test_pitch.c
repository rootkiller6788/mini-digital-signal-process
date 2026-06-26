#include "audio_pitch.h"
#include <stdlib.h>
#include <assert.h>
#include <stdio.h>
#include <math.h>
int main(void){printf("=== Pitch Tests ===\n");
size_t N=512;double s[512];for(size_t i=0;i<N;i++)s[i]=sin(2*M_PI*150*i/16000);
pitch_result_t r;
pitch_autocorrelation(s,N,16000,50,400,&r);
printf("Autocorr F0=%.1f voiced=%d conf=%.3f\n",r.f0_hz,r.is_voiced,r.confidence);
assert(r.f0_hz>=45&&r.f0_hz<400);assert(r.is_voiced);
pitch_yin(s,N,16000,50,400,0.1,&r);
printf("YIN F0=%.1f voiced=%d conf=%.3f\n",r.f0_hz,r.is_voiced,r.confidence);
printf("Tests passed\n");return 0;}