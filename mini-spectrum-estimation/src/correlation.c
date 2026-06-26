/* @file correlation.c - Autocorrelation and cross-correlation estimation. */
/* Knowledge: L3(Wiener-Khinchin), L4(Correlation theorem), L5(ACF/CCF estimation). */
#include <stdlib.h>
#include <string.h>
#include <math.h>

typedef double sp_real_t;
typedef struct{sp_real_t*data;size_t length;}sp_vector_t;
typedef double _Complex sp_complex_t;
typedef struct{sp_complex_t*data;size_t length;}sp_cvector_t;

int sp_autocorr_biased(const sp_vector_t*x,sp_real_t*acf,size_t max_lag){
    size_t N=x->length,k,n;if(!x||!x->data||!acf)return -1;
    if(max_lag>=N)max_lag=N-1;
    for(k=0;k<=max_lag;k++){
        double sum=0.0;for(n=0;n<N-k;n++)sum+=x->data[n]*x->data[n+k];
        acf[k]=sum/(double)N;}
    return 0;}

int sp_autocorr_unbiased(const sp_vector_t*x,sp_real_t*acf,size_t max_lag){
    size_t N=x->length,k,n;if(!x||!x->data||!acf)return -1;
    if(max_lag>=N)max_lag=N-1;
    for(k=0;k<=max_lag;k++){
        double sum=0.0;for(n=0;n<N-k;n++)sum+=x->data[n]*x->data[n+k];
        acf[k]=sum/(double)(N-k);}
    return 0;}

int sp_autocorrelation(const sp_vector_t*x,sp_real_t*acf,size_t max_lag,int method){
    if(method==0)return sp_autocorr_biased(x,acf,max_lag);
    if(method==1)return sp_autocorr_unbiased(x,acf,max_lag);
    return sp_autocorr_biased(x,acf,max_lag);}

int sp_cross_correlation(const sp_vector_t*x,const sp_vector_t*y,sp_real_t*ccf,size_t max_lag){
    size_t N=x->length,k,n;
    if(!x||!y||!x->data||!y->data||!ccf)return -1;
    if(x->length!=y->length)return -1;if(max_lag>=N)max_lag=N-1;
    for(k=0;k<=max_lag;k++){
        double sum=0.0;for(n=0;n<N-k;n++)sum+=x->data[n]*y->data[n+k];
        ccf[k]=sum/(double)N;}
    return 0;}

int sp_autocorr_matrix(const sp_vector_t*x,size_t M,sp_real_t**R){
    size_t i,j;sp_real_t*acf=(sp_real_t*)malloc(M*sizeof(sp_real_t));
    if(!acf)return -1;sp_autocorr_biased(x,acf,M-1);
    for(i=0;i<M;i++){for(j=0;j<M;j++){size_t lag=(i>j)?(i-j):(j-i);R[i][j]=acf[lag];}}
    free(acf);return 0;}

int sp_vector_mean(const sp_vector_t*x,sp_real_t*mean){
    size_t i;sp_real_t s=0.0;if(!x||!x->data||!mean)return -1;
    for(i=0;i<x->length;i++)s+=x->data[i];*mean=s/(double)x->length;return 0;}

int sp_vector_variance(const sp_vector_t*x,sp_real_t*var){
    size_t i;sp_real_t m=0.0,s=0.0;if(!x||!x->data||!var)return -1;
    sp_vector_mean(x,&m);for(i=0;i<x->length;i++){sp_real_t d=x->data[i]-m;s+=d*d;}
    *var=s/(double)(x->length-1);return 0;}

int sp_vector_subtract_mean(sp_vector_t*x){
    size_t i;sp_real_t m=0.0;if(!x||!x->data)return -1;
    for(i=0;i<x->length;i++)m+=x->data[i];m/=(double)x->length;
    for(i=0;i<x->length;i++)x->data[i]-=m;return 0;}

void sp_vector_free(sp_vector_t*v){if(v){free(v->data);v->data=NULL;v->length=0;}}
void sp_cvector_free(sp_cvector_t*v){if(v){free(v->data);v->data=NULL;v->length=0;}}
