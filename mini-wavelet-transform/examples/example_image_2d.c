/**
 * @file    example_image_2d.c
 * @brief   L6: 2D Haar wavelet transform demonstration
 */
#include "wavelet_common.h"
#include "haar_wavelet.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
int main(void) {
    printf("=== 2D Haar Wavelet Transform ===\n");
    int r=4,c=4,N=r*c;
    double im[]={1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16};
    double LL[4],LH[4],HL[4],HH[4],rc[16];
    haar_forward_2d(im,r,c,LL,LH,HL,HH);
    printf("Input 4x4 image:\n");
    for(int i=0;i<r;i++){for(int j=0;j<c;j++)printf("%5.1f ",im[i*c+j]);printf("\n");}
    printf("\nLL (approximation):\n");
    for(int i=0;i<r/2;i++){for(int j=0;j<c/2;j++)printf("%6.2f ",LL[i*(c/2)+j]);printf("\n");}
    printf("\nLH (horizontal detail):\n");
    for(int i=0;i<r/2;i++){for(int j=0;j<c/2;j++)printf("%6.2f ",LH[i*(c/2)+j]);printf("\n");}
    haar_inverse_2d(LL,LH,HL,HH,r,c,rc);
    double maxe=0;
    for(int i=0;i<N;i++){double e=fabs(rc[i]-im[i]);if(e>maxe)maxe=e;}
    printf("\nReconstruction max error: %.2e (should be ~0)\n",maxe);
    return 0;
}
