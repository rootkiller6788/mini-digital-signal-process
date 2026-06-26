#include "audio_dtw.h"
#include <stdlib.h>
#include <assert.h>
#include <stdio.h>
#include <math.h>
int main(void){printf("=== DTW Tests ===\n");
double a[12]={1,0,2,0,3,0,4,0,5,0,6,0};
double b[12]={1,0,2,0,3,0,4,0,5,0,6,0};
dtw_config_t cfg=dtw_config_default();
dtw_result_t*res=dtw_result_alloc(6,6);
assert(res);
dtw_compute(a,b,6,6,2,&cfg,res);
printf("DTW cost self-self=%.4f\n",res->total_cost);
assert(res->total_cost<0.01);
dtw_backtrack(res);
printf("Path length=%zu\n",res->path_length);
dtw_result_free(res);
printf("Tests passed\n");return 0;}