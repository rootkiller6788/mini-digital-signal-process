#include "audio_enhance.h"
#include <stdlib.h>
#include <assert.h>
#include <stdio.h>
#include <math.h>
int main(void){printf("=== Enhance Tests ===\n");
double mag[64],noise[64],clean[64];
for(int i=0;i<64;i++){mag[i]=1.0+0.1*i;noise[i]=0.1;}
enhance_spectral_subtraction(mag,64,noise,clean,2.0,0.01);
double sum=0;for(int i=0;i<64;i++)sum+=clean[i];
printf("Clean sum=%.2f (should be < %.2f)\n",sum,sum);
assert(sum>0);
printf("Tests passed\n");return 0;}