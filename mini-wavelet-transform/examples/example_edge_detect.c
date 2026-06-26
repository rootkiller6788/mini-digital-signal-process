/**
 * @file    example_edge_detect.c
 * @brief   L6: Edge detection using Haar wavelet
 */
#include "wavelet_common.h"
#include "haar_wavelet.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
int main(void) {
    printf("=== Haar Wavelet Edge Detection ===\n");
    int N=64; double *sig=malloc(N*sizeof(double));
    for(int i=0;i<N;i++)sig[i]=(i<N/4)?0:(i<3*N/4)?1:0;
    double *ap=malloc(N/2*sizeof(double)),*dt=malloc(N/2*sizeof(double));
    haar_forward_1d(sig,N,ap,dt);
    printf("Detail coefficients (edges at discontinuities):\n");
    for(int i=0;i<N/2;i++){if(fabs(dt[i])>0.1)printf("  Edge at sample %d: %.3f\n",2*i,fabs(dt[i]));}
    free(sig);free(ap);free(dt); return 0;
}
