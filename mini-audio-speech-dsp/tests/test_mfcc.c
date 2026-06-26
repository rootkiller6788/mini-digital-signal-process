#include "audio_mfcc.h"
#include <stdlib.h>
#include <assert.h>
#include <stdio.h>
#include <math.h>
int main(void){printf("=== MFCC Tests ===\n");
double signal[16000];for(int i=0;i<16000;i++)signal[i]=sin(2*M_PI*440*i/16000);
mfcc_config_t cfg=mfcc_config_create(13,26,300,8000,16000,512);
mfcc_features_t*feat=mfcc_features_alloc(50,13);
assert(feat);assert(cfg.mel_weights);
int r=mfcc_extract(signal,16000,16000,&cfg,feat);
printf("Extraction: %s\n",r==0?"OK":"FAIL");
assert(r==0);assert(feat->num_frames>0);
printf("Frames: %zu, Coeffs: %zu\n",feat->num_frames,feat->num_coeffs);
mfcc_features_free(feat);mfcc_config_free(&cfg);
printf("Tests passed\n");return 0;}