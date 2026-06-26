#include "audio_lpc.h"
#include <stdlib.h>
#include <assert.h>
#include <stdio.h>
#include <math.h>
static int tr=0,tp=0;
#define T(n) do{tr++;printf("  TEST %s... ",#n);}while(0)
#define C(c) do{if(!(c)){printf("FAIL\n");return 1;}}while(0)
#define P() do{tp++;printf("OK\n");}while(0)
int main(void){printf("=== LPC Tests ===\n");
T(config);lpc_config_t cfg=lpc_config_create(10,160);C(cfg.order==10);C(cfg.frame_size==160);C(cfg.use_preemphasis==1);P();
T(alloc);lpc_result_t*res=lpc_result_alloc(10);C(res!=NULL);C(res->coeffs!=NULL);C(res->coeffs[0]==1.0);P();
T(analysis);double frame[320];for(int i=0;i<320;i++)frame[i]=sin(2*M_PI*120*i/8000)*0.9+sin(2*M_PI*440*i/8000)*0.1;C(lpc_analyze_autocorr(frame,320,&cfg,res)==0);C(res->gain>0);C(res->error>=0);for(size_t i=1;i<=10;i++)C(fabs(res->coeffs[i])<2.0);P();
T(synthesis);double resid[320]={0};double out[320]={0};resid[0]=1.0;for(int i=160;i<320;i+=160)resid[i]=1.0;lpc_synthesize(res,resid,320,out);C(out[0]>0);P();
lpc_result_free(res);printf("\nResults: %d/%d\n",tp,tr);return 0;}