#include "audio_vad.h"
#include <stdlib.h>
#include <assert.h>
#include <stdio.h>
#include <math.h>
int main(void){printf("=== VAD Tests ===\n");
size_t N=256;double speech[256],silence[256];
for(size_t i=0;i<N;i++){speech[i]=sin(2*M_PI*200*i/16000)*0.8;silence[i]=0.001;}
vad_config_t cfg=vad_config_default(16000,N);
vad_state_t st;
vad_combined_detect(speech,N,&cfg,&st);printf("Speech: %d\n",st);assert(st==VAD_VOICE);
vad_combined_detect(silence,N,&cfg,&st);printf("Silence: %d\n",st);assert(st==VAD_SILENCE);
printf("Energy=%.4f ZCR=%zu\n",vad_frame_energy(speech,N),vad_zero_crossing_rate(speech,N));
printf("Tests passed\n");return 0;}