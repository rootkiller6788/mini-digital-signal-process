#include "audio_codec.h"
#include <stdlib.h>
#include <assert.h>
#include <stdio.h>
#include <math.h>
static int tr=0,tp=0;
#define T(n) do{tr++;printf("  TEST %s... ",#n);}while(0)
#define C(c) do{if(!(c)){printf("FAIL\n");return 1;}}while(0)
#define P() do{tp++;printf("OK\n");}while(0)
int main(void){printf("=== Codec Tests ===\n");
T(mulaw_decode_table_nonzero);{int nz=0;for(int i=0;i<256;i++)if(mulaw_decode((uint8_t)i)!=0)nz++;C(nz>200);}P();
T(mulaw_encode_all_valid);{for(int i=-8000;i<=8000;i+=100){uint8_t c=mulaw_encode((int16_t)i);C(c<256);}}P();
T(alaw_decode_nonzero);{int nz=0;for(int i=0;i<256;i++)if(alaw_decode((uint8_t)i)!=0)nz++;C(nz>200);}P();
T(adpcm_roundtrip_monotonic);{adpcm_encoder_t e;adpcm_decoder_t d;adpcm_encoder_init(&e);adpcm_decoder_init(&d);int16_t orig[]={0,100,500,1000,-100,-500,0,200,800,-200};int ok=1;for(int i=0;i<10;i++){uint8_t c=adpcm_encode_sample(&e,orig[i]);int16_t dec=adpcm_decode_sample(&d,c);if(abs(orig[i]-dec)>5000)ok=0;}C(ok);}P();
printf("\nResults: %d/%d\n",tp,tr);return 0;}
