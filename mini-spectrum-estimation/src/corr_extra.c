/* @file corr_extra.c - Extended correlation and statistical functions. */
#include <stdlib.h>
#include <string.h>
#include <math.h>

typedef double sp_real_t;
typedef struct{sp_real_t*data;size_t length;}sp_vector_t;

/* Partial autocorrelation function (PACF) via Durbin-Levinson. */
int sp_pacf(const sp_vector_t*x,sp_real_t*pacf,size_t max_lag){
    size_t N=x->length,k,n;
    sp_real_t*acf=(sp_real_t*)malloc((max_lag+1)*sizeof(sp_real_t));
    for(k=0;k<=max_lag;k++){sp_real_t sum=0.0;for(n=0;n<N-k;n++)sum+=x->data[n]*x->data[n+k];acf[k]=sum/(sp_real_t)N;}
    sp_real_t err=acf[0];
    sp_real_t*phi_prev=(sp_real_t*)calloc(max_lag,sizeof(sp_real_t));
    sp_real_t*phi_curr=(sp_real_t*)calloc(max_lag,sizeof(sp_real_t));
    for(k=0;k<max_lag;k++){
        sp_real_t num=acf[k+1];
        size_t j;for(j=0;j<k;j++)num-=phi_curr[j]*acf[k-j];
        sp_real_t gamma=(err>1e-30)?num/err:0.0;
        pacf[k]=gamma;
        for(j=0;j<=k;j++)phi_prev[j]=phi_curr[j];
        phi_curr[k]=gamma;
        for(j=0;j<k;j++)phi_curr[j]=phi_prev[j]-gamma*phi_prev[k-1-j];
        err*=(1.0-gamma*gamma);if(err<1e-30)err=1e-30;}
    free(acf);free(phi_prev);free(phi_curr);return 0;}

/* Cross-correlation with lag range [-max_lag, max_lag] */
int sp_xcorr_full(const sp_vector_t*x,const sp_vector_t*y,sp_real_t*xcorr,size_t max_lag){
    size_t N=x->length,k,n;
    for(k=0;k<=max_lag;k++){
        sp_real_t sum=0.0;for(n=0;n<N-k;n++)sum+=x->data[n+k]*y->data[n];
        xcorr[max_lag+k]=sum/(sp_real_t)N;}
    for(k=1;k<=max_lag;k++){
        sp_real_t sum=0.0;for(n=0;n<N-k;n++)sum+=x->data[n]*y->data[n+k];
        xcorr[max_lag-k]=sum/(sp_real_t)N;}
    return 0;}

/* Signal-to-Noise Ratio estimation from time-domain data. */
sp_real_t sp_estimate_snr(const sp_vector_t*signal,const sp_vector_t*noise){
    size_t i;sp_real_t sig_pow=0.0,noise_pow=0.0;
    for(i=0;i<signal->length;i++)sig_pow+=signal->data[i]*signal->data[i];
    sig_pow/=(sp_real_t)signal->length;
    for(i=0;i<noise->length;i++)noise_pow+=noise->data[i]*noise->data[i];
    noise_pow/=(sp_real_t)noise->length;
    return (noise_pow>1e-30)?10.0*log10(sig_pow/noise_pow):100.0;}

/* RMS value of signal */
sp_real_t sp_rms(const sp_vector_t*x){
    size_t i;sp_real_t sum=0.0;
    for(i=0;i<x->length;i++)sum+=x->data[i]*x->data[i];
    return sqrt(sum/(sp_real_t)x->length);}

/* Peak-to-average power ratio (PAPR) */
sp_real_t sp_papr(const sp_vector_t*x){
    size_t i;sp_real_t max_val=0.0,sum=0.0;
    for(i=0;i<x->length;i++){
        sp_real_t v=fabs(x->data[i]);if(v>max_val)max_val=v;
        sum+=x->data[i]*x->data[i];}
    sp_real_t avg_pow=sum/(sp_real_t)x->length;
    return (avg_pow>1e-30)?max_val*max_val/avg_pow:0.0;}

/* Zero-crossing rate */
sp_real_t sp_zero_crossing_rate(const sp_vector_t*x){
    size_t i,nz=0;
    for(i=1;i<x->length;i++){if(x->data[i]*x->data[i-1]<0.0)nz++;}
    return (sp_real_t)nz/(sp_real_t)(x->length-1);}

/* Skewness (3rd standardized moment) */
sp_real_t sp_skewness(const sp_vector_t*x){
    size_t i,N=x->length;sp_real_t mean=0.0,m2=0.0,m3=0.0;
    for(i=0;i<N;i++)mean+=x->data[i];mean/=N;
    for(i=0;i<N;i++){sp_real_t d=x->data[i]-mean;m2+=d*d;m3+=d*d*d;}
    m2/=N;m3/=N;return (m2>1e-30)?m3/pow(m2,1.5):0.0;}

/* Kurtosis (4th standardized moment, excess) */
sp_real_t sp_kurtosis(const sp_vector_t*x){
    size_t i,N=x->length;sp_real_t mean=0.0,m2=0.0,m4=0.0;
    for(i=0;i<N;i++)mean+=x->data[i];mean/=N;
    for(i=0;i<N;i++){sp_real_t d=x->data[i]-mean;m2+=d*d;m4+=d*d*d*d;}
    m2/=N;m4/=N;return (m2>1e-30)?m4/(m2*m2)-3.0:0.0;}

/* Median filter for outlier removal */
int sp_median_filter(const sp_vector_t*x,sp_real_t*y,size_t window_size){
    size_t N=x->length,i,j,half=window_size/2;
    sp_real_t*win=(sp_real_t*)malloc(window_size*sizeof(sp_real_t));
    for(i=0;i<N;i++){
        size_t cnt=0;
        for(j=(i>half?i-half:0);j<=i+half&&j<N;j++)win[cnt++]=x->data[j];
        for(j=0;j<cnt-1;j++){size_t min_j=j;size_t k;for(k=j+1;k<cnt;k++){if(win[k]<win[min_j])min_j=k;}
            sp_real_t t=win[j];win[j]=win[min_j];win[min_j]=t;}
        y[i]=win[cnt/2];}
    free(win);return 0;}

/* Spectral entropy from PSD (measure of spectral flatness) */
sp_real_t sp_spectral_entropy(const sp_real_t*psd,size_t nbins){
    size_t i;sp_real_t sum=0.0,entropy=0.0;
    for(i=0;i<nbins;i++)sum+=psd[i];
    if(sum<1e-30)return 0.0;
    for(i=0;i<nbins;i++){
        sp_real_t p=psd[i]/sum;if(p>1e-30)entropy-=p*log(p);}
    return entropy/log((sp_real_t)nbins);}

/* Spectral centroid (center of mass of spectrum) */
sp_real_t sp_spectral_centroid(const sp_real_t*psd,size_t nbins){
    size_t i;sp_real_t num=0.0,den=0.0;
    for(i=0;i<nbins;i++){num+=(sp_real_t)i*psd[i];den+=psd[i];}
    return (den>1e-30)?num/den:0.0;}

/* Spectral rolloff point (frequency below which X% of energy lies) */
sp_real_t sp_spectral_rolloff(const sp_real_t*psd,size_t nbins,sp_real_t percentage){
    size_t i;sp_real_t total=0.0,cum=0.0;
    for(i=0;i<nbins;i++)total+=psd[i];
    sp_real_t threshold=total*percentage*0.01;
    for(i=0;i<nbins;i++){cum+=psd[i];if(cum>=threshold)return (sp_real_t)i;}
    return (sp_real_t)(nbins-1);}

