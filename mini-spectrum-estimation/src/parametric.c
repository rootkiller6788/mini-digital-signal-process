/* @file parametric.c - Parametric spectrum estimation: AR, MA, ARMA models. */
/* Yule-Walker, Burg, Covariance, Modified Covariance, Levinson-Durbin. */
/* Knowledge: L1(AR/MA/ARMA models), L3(Toeplitz, Z-transform), */
/*            L4(Yule-Walker equations), L5(Levinson-Durbin, Burg). */
#include <stdlib.h>
#include <string.h>
#include <math.h>

typedef double sp_real_t;
typedef double _Complex sp_complex_t;
typedef struct{sp_real_t*data;size_t length;}sp_vector_t;
typedef struct{sp_real_t*psd,*freq;size_t num_bins;sp_real_t fs,resolution,total_power;}sp_psd_t;

/* Levinson-Durbin recursion: solves Toeplitz system R*a = -r in O(p^2). */
int sp_levinson_durbin(const sp_real_t*acf,size_t order,sp_real_t*ar_coeffs,sp_real_t*noise_var,sp_real_t*reflection){
    size_t i,k;sp_real_t err=acf[0];
    if(!acf||!ar_coeffs||!noise_var||order<1||err<=0.0)return -1;
    sp_real_t*a_prev=(sp_real_t*)calloc(order+1,sizeof(sp_real_t));
    sp_real_t*a_curr=(sp_real_t*)calloc(order+1,sizeof(sp_real_t));
    if(!a_prev||!a_curr){free(a_prev);free(a_curr);return -1;}
    a_curr[0]=1.0;
    for(k=1;k<=order;k++){
        sp_real_t rho=0.0;for(i=0;i<k;i++)rho+=a_curr[i]*acf[k-i];
        sp_real_t gamma=-rho/err;
        if(reflection)reflection[k-1]=gamma;
        for(i=0;i<=k;i++){
            a_prev[i]=a_curr[i];
            a_curr[i]=(i==0)?1.0:((i==k)?gamma:(a_prev[i]+gamma*a_prev[k-i]));
        }
        err*=(1.0-gamma*gamma);if(err<=0.0)err=1e-30;}
    for(i=1;i<=order;i++)ar_coeffs[i-1]=a_curr[i];
    *noise_var=err;free(a_prev);free(a_curr);return 0;}

int sp_ar_yule_walker(const sp_vector_t*x,size_t order,sp_real_t*ar_coeffs,sp_real_t*noise_var){
    size_t N=x->length,k,n;if(!x||!x->data||!ar_coeffs||!noise_var||order<1)return -1;
    if(order>=N)order=N-1;
    sp_real_t*acf=(sp_real_t*)calloc(order+1,sizeof(sp_real_t));
    for(k=0;k<=order;k++){
        sp_real_t sum=0.0;for(n=0;n<N-k;n++)sum+=x->data[n]*x->data[n+k];
        acf[k]=sum/(double)N;}
    int ret=sp_levinson_durbin(acf,order,ar_coeffs,noise_var,NULL);
    free(acf);return ret;}

/* Burg method: minimizes forward+backward prediction errors. */
int sp_ar_burg(const sp_vector_t*x,size_t order,sp_real_t*ar_coeffs,sp_real_t*noise_var){
    size_t N=x->length,k,n;
    if(!x||!x->data||!ar_coeffs||!noise_var||order<1||order>=N)return -1;
    sp_real_t*ef=(sp_real_t*)malloc(N*sizeof(sp_real_t));
    sp_real_t*eb=(sp_real_t*)malloc(N*sizeof(sp_real_t));
    sp_real_t*coeff=(sp_real_t*)calloc(order,sizeof(sp_real_t));
    sp_real_t err=0.0;
    for(n=0;n<N;n++){ef[n]=x->data[n];eb[n]=x->data[n];err+=ef[n]*ef[n];}
    err/=(double)N;
    for(k=0;k<order;k++){
        sp_real_t num=0.0,den=0.0;
        for(n=k+1;n<N;n++){num+=ef[n]*eb[n-1];den+=ef[n]*ef[n]+eb[n-1]*eb[n-1];}
        sp_real_t gamma=(den>1e-30)?-2.0*num/den:0.0;
        for(n=N-1;n>k;n--){
            sp_real_t ef_prev=ef[n];
            ef[n]=ef[n-1]+gamma*eb[n-1];
            eb[n-1]=eb[n-1]+gamma*ef_prev;}
        coeff[k]=gamma;
        for(n=0;n<=k/2;n++){sp_real_t tmp=coeff[n];coeff[n]-=gamma*coeff[k-n];if(n!=k-n)coeff[k-n]-=gamma*tmp;}
        err*=(1.0-gamma*gamma);}
    for(k=0;k<order;k++)ar_coeffs[k]=coeff[k];
    *noise_var=err;free(ef);free(eb);free(coeff);return 0;}

int sp_ar_covariance(const sp_vector_t*x,size_t order,sp_real_t*ar_coeffs,sp_real_t*noise_var){
    size_t N=x->length,k,i,j;
    if(!x||!x->data||!ar_coeffs||!noise_var||order<1||order>=N)return -1;
    size_t M=N-order;
    sp_real_t**A=(sp_real_t**)malloc(order*sizeof(sp_real_t*));
    sp_real_t*b=(sp_real_t*)malloc(order*sizeof(sp_real_t));
    for(i=0;i<order;i++){A[i]=(sp_real_t*)calloc(order,sizeof(sp_real_t));}
    for(i=0;i<M;i++){for(j=0;j<order;j++){for(k=0;k<order;k++){A[j][k]+=x->data[i+order-1-j]*x->data[i+order-1-k];}b[j]-=x->data[i+order]*x->data[i+order-1-j];}}
    /* Simple Gaussian elimination for small order */
    for(i=0;i<order;i++){
        sp_real_t piv=A[i][i];if(fabs(piv)<1e-15)piv=1e-15;
        for(j=i+1;j<order;j++){sp_real_t f=A[j][i]/piv;for(k=i;k<order;k++)A[j][k]-=f*A[i][k];b[j]-=f*b[i];}}
    for(i=order;i>0;i--){sp_real_t s=b[i-1];for(j=i;j<order;j++)s-=A[i-1][j]*ar_coeffs[j];ar_coeffs[i-1]=s/A[i-1][i-1];}
    sp_real_t err=0.0;for(i=0;i<M;i++){sp_real_t pred=0.0;for(j=0;j<order;j++)pred+=ar_coeffs[j]*x->data[i+order-1-j];sp_real_t e=x->data[i+order]-pred;err+=e*e;}
    *noise_var=err/(double)M;
    for(i=0;i<order;i++)free(A[i]);free(A);free(b);return 0;}

int sp_ar_modified_covariance(const sp_vector_t*x,size_t order,sp_real_t*ar_coeffs,sp_real_t*noise_var){
    size_t N=x->length,n,i,j;
    if(!x||!x->data||!ar_coeffs||!noise_var||order<1||order>=N)return -1;
    sp_real_t**A=(sp_real_t**)malloc(order*sizeof(sp_real_t*));
    sp_real_t*bv=(sp_real_t*)calloc(order,sizeof(sp_real_t));
    for(i=0;i<order;i++){A[i]=(sp_real_t*)calloc(order,sizeof(sp_real_t));}
    for(n=order;n<N;n++){for(i=0;i<order;i++){for(j=0;j<order;j++){A[i][j]+=x->data[n-1-i]*x->data[n-1-j];}bv[i]-=x->data[n]*x->data[n-1-i];}}
    for(n=0;n<N-order;n++){for(i=0;i<order;i++){for(j=0;j<order;j++){A[i][j]+=x->data[n+i]*x->data[n+j];}bv[i]-=x->data[n+order]*x->data[n+order-1-i];}}
    for(i=0;i<order;i++){sp_real_t piv=A[i][i];if(fabs(piv)<1e-15)piv=1e-15;for(j=i+1;j<order;j++){sp_real_t f=A[j][i]/piv;for(n=i;n<order;n++)A[j][n]-=f*A[i][n];bv[j]-=f*bv[i];}}
    for(i=order;i>0;i--){sp_real_t s=bv[i-1];for(j=i;j<order;j++)s-=A[i-1][j]*ar_coeffs[j];ar_coeffs[i-1]=s/A[i-1][i-1];}
    *noise_var=1.0;for(i=0;i<order;i++)free(A[i]);free(A);free(bv);return 0;}

int sp_ar_spectrum(const sp_real_t*ar_coeffs,size_t order,sp_real_t noise_var,size_t nfft,sp_psd_t*psd){
    size_t i,k;sp_real_t df=2.0*M_PI/(double)nfft;
    psd->num_bins=nfft/2+1;psd->psd=(sp_real_t*)malloc(psd->num_bins*sizeof(sp_real_t));
    psd->freq=(sp_real_t*)malloc(psd->num_bins*sizeof(sp_real_t));
    if(!psd->psd||!psd->freq)return -1;
    for(i=0;i<psd->num_bins;i++){
        sp_real_t w=(sp_real_t)i*df;
        sp_real_t Ar=1.0,Ai=0.0;
        for(k=0;k<order;k++){sp_real_t kw=w*(k+1);Ar+=ar_coeffs[k]*cos(kw);Ai+=ar_coeffs[k]*sin(kw);}
        sp_real_t den=Ar*Ar+Ai*Ai;psd->psd[i]=(den>1e-30)?noise_var/den:noise_var/1e-30;
        psd->freq[i]=(sp_real_t)i/(sp_real_t)nfft;}
    psd->fs=1.0;psd->resolution=1.0/(double)nfft;psd->total_power=0.0;
    for(i=0;i<psd->num_bins;i++)psd->total_power+=psd->psd[i];psd->total_power/=(double)nfft;
    return 0;}

int sp_ma_estimate_durbin(const sp_vector_t*x,size_t ar_order,size_t ma_order,sp_real_t*ma_coeffs,sp_real_t*noise_var){
    if(!x||!x->data||!ma_coeffs||!noise_var)return -1;
    sp_real_t*ar_coeffs=(sp_real_t*)malloc(ar_order*sizeof(sp_real_t));
    sp_real_t ar_var;sp_ar_yule_walker(x,ar_order,ar_coeffs,&ar_var);
    size_t i;for(i=0;i<ma_order&&i<ar_order;i++)ma_coeffs[i]=-ar_coeffs[i];
    *noise_var=ar_var;free(ar_coeffs);return 0;}

int sp_ma_spectrum(const sp_real_t*ma_coeffs,size_t order,sp_real_t noise_var,size_t nfft,sp_psd_t*psd){
    size_t i,k;sp_real_t df=2.0*M_PI/(double)nfft;
    psd->num_bins=nfft/2+1;psd->psd=(sp_real_t*)malloc(psd->num_bins*sizeof(sp_real_t));
    psd->freq=(sp_real_t*)malloc(psd->num_bins*sizeof(sp_real_t));
    if(!psd->psd||!psd->freq)return -1;
    for(i=0;i<psd->num_bins;i++){
        sp_real_t w=(sp_real_t)i*df;
        sp_real_t Br=1.0,Bi=0.0;
        for(k=0;k<order;k++){sp_real_t kw=w*(k+1);Br+=ma_coeffs[k]*cos(kw);Bi+=ma_coeffs[k]*sin(kw);}
        psd->psd[i]=noise_var*(Br*Br+Bi*Bi);
        psd->freq[i]=(sp_real_t)i/(sp_real_t)nfft;}
    psd->fs=1.0;psd->resolution=1.0/(double)nfft;psd->total_power=0.0;
    for(i=0;i<psd->num_bins;i++)psd->total_power+=psd->psd[i];psd->total_power/=(double)nfft;
    return 0;}

double sp_aic(const sp_vector_t*x,size_t order){
    sp_real_t nc,ar_v;sp_real_t*ac=(sp_real_t*)malloc(order*sizeof(sp_real_t));
    sp_ar_yule_walker(x,order,ac,&nc);
    double aic=x->length*log(nc)+2.0*(double)(order+1);free(ac);return aic;}

double sp_bic(const sp_vector_t*x,size_t order){
    sp_real_t nc,ar_v;sp_real_t*ac=(sp_real_t*)malloc(order*sizeof(sp_real_t));
    sp_ar_yule_walker(x,order,ac,&nc);
    double bic=x->length*log(nc)+(double)(order+1)*log((double)x->length);free(ac);return bic;}

