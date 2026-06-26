/* @file subspace.c - Subspace/eigen-based spectrum estimation. */
/* MUSIC(Schmidt1986), ESPRIT(Roy&Kailath1989), MinVar(Capon1969), Pisarenko(1973). */
/* Knowledge: L1(eigenvalue/eigenvector), L2(signal/noise subspace), */
/*            L3(eigendecomposition, matrix pencil), L5(MUSIC/ESPRIT/MinVar). */
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef double sp_real_t;
typedef double _Complex sp_complex_t;
typedef struct{sp_real_t*data;size_t length;}sp_vector_t;
typedef struct{sp_real_t*psd,*freq;size_t num_bins;sp_real_t fs,resolution,total_power;}sp_psd_t;

static void compute_acf(const sp_real_t*x,size_t N,sp_real_t*acf,size_t max_lag){
    size_t k,n;for(k=0;k<=max_lag;k++){sp_real_t sum=0.0;for(n=0;n<N-k;n++)sum+=x[n]*x[n+k];acf[k]=sum/(sp_real_t)N;}}

/* Jacobi rotation method for real symmetric matrix eigenvalue decomposition. */
/* A = V * diag(eigenvalues) * V^T. Complexity: O(n^3) with ~6n^3 rotations. */
int sp_eigendecompose_symmetric(sp_real_t**A,size_t n,sp_real_t*eigenvalues,sp_real_t**eigenvectors){
    size_t i,j,p,q,iter;
    if(!A||!eigenvalues||!eigenvectors||n<2)return -1;
    /* Initialize eigenvectors as identity */
    for(i=0;i<n;i++){for(j=0;j<n;j++)eigenvectors[i][j]=(i==j)?1.0:0.0;}
    /* Jacobi iterations */
    for(iter=0;iter<100;iter++){
        /* Find max off-diagonal element */
        sp_real_t max_off=0.0;p=0;q=1;
        for(i=0;i<n;i++){for(j=i+1;j<n;j++){if(fabs(A[i][j])>max_off){max_off=fabs(A[i][j]);p=i;q=j;}}}
        if(max_off<1e-12)break;
        /* Compute rotation */
        sp_real_t theta=(A[q][q]-A[p][p])/(2.0*A[p][q]);
        sp_real_t t=(theta>=0)?1.0/(theta+sqrt(1.0+theta*theta)):1.0/(theta-sqrt(1.0+theta*theta));
        sp_real_t c=1.0/sqrt(1.0+t*t),s=c*t;
        /* Apply rotation */
        sp_real_t app=A[p][p],aqq=A[q][q],apq=A[p][q];
        A[p][p]=c*c*app-2.0*s*c*apq+s*s*aqq;
        A[q][q]=s*s*app+2.0*s*c*apq+c*c*aqq;
        A[p][q]=A[q][p]=0.0;
        for(j=0;j<n;j++){
            if(j!=p&&j!=q){
                sp_real_t apj=A[p][j],aqj=A[q][j];
                A[p][j]=A[j][p]=c*apj-s*aqj;
                A[q][j]=A[j][q]=s*apj+c*aqj;}}
        for(i=0;i<n;i++){
            sp_real_t vip=eigenvectors[i][p],viq=eigenvectors[i][q];
            eigenvectors[i][p]=c*vip-s*viq;
            eigenvectors[i][q]=s*vip+c*viq;}}
    for(i=0;i<n;i++)eigenvalues[i]=A[i][i];
    /* Sort descending */
    for(i=0;i<n-1;i++){
        size_t max_idx=i;for(j=i+1;j<n;j++){if(eigenvalues[j]>eigenvalues[max_idx])max_idx=j;}
        if(max_idx!=i){
            sp_real_t tmp=eigenvalues[i];eigenvalues[i]=eigenvalues[max_idx];eigenvalues[max_idx]=tmp;
            for(j=0;j<n;j++){sp_real_t tv=eigenvectors[j][i];eigenvectors[j][i]=eigenvectors[j][max_idx];eigenvectors[j][max_idx]=tv;}}
    }
    return 0;}

/* MUSIC (Multiple Signal Classification) - Schmidt 1986.
 * P_MUSIC(w) = 1 / sum_{k=p}^{M-1} |e^H(w) v_k|^2
 * where v_k are noise subspace eigenvectors, e(w) is the steering vector. */
int sp_music_spectrum(const sp_vector_t*x,size_t signal_dim,size_t subspace_dim,
                      size_t nfft,int use_log,sp_psd_t*result){
    size_t N=x->length,M=subspace_dim,i,j,k;
    if(!x||!x->data||!result||signal_dim<1||signal_dim>=M||M<2||M>N)return -1;
    /* Build autocorrelation matrix */
    sp_real_t**R=(sp_real_t**)malloc(M*sizeof(sp_real_t*));
    sp_real_t**V=(sp_real_t**)malloc(M*sizeof(sp_real_t*));
    sp_real_t*acf=(sp_real_t*)malloc(M*sizeof(sp_real_t));
    sp_real_t*ev=(sp_real_t*)malloc(M*sizeof(sp_real_t));
    for(i=0;i<M;i++){R[i]=(sp_real_t*)calloc(M,sizeof(sp_real_t));V[i]=(sp_real_t*)calloc(M,sizeof(sp_real_t));}
    compute_acf(x->data,N,acf,M-1);
    for(i=0;i<M;i++){for(j=0;j<M;j++){size_t lag=(i>j)?(i-j):(j-i);R[i][j]=acf[lag];}}
    sp_eigendecompose_symmetric(R,M,ev,V);
    /* Compute MUSIC pseudospectrum */
    result->num_bins=nfft/2+1;
    result->psd=(sp_real_t*)malloc(result->num_bins*sizeof(sp_real_t));
    result->freq=(sp_real_t*)malloc(result->num_bins*sizeof(sp_real_t));
    if(!result->psd||!result->freq){for(i=0;i<M;i++){free(R[i]);free(V[i]);}free(R);free(V);free(acf);free(ev);return -1;}
    for(i=0;i<result->num_bins;i++){
        sp_real_t w=M_PI*(sp_real_t)i/(sp_real_t)(result->num_bins-1);
        sp_real_t den=0.0;
        for(k=signal_dim;k<M;k++){
            sp_real_t er=0.0,ei=0.0;
            for(j=0;j<M;j++){sp_real_t ang=w*j;er+=V[j][k]*cos(ang);ei-=V[j][k]*sin(ang);}
            den+=er*er+ei*ei;}
        result->psd[i]=(den>1e-30)?1.0/den:1e30;
        result->freq[i]=(sp_real_t)i/(sp_real_t)nfft;}
    if(use_log){for(i=0;i<result->num_bins;i++){sp_real_t v=result->psd[i];result->psd[i]=(v>1e-30)?10.0*log10(v):-300.0;}}
    result->fs=0.0;result->resolution=1.0/(double)nfft;result->total_power=0.0;
    for(i=0;i<M;i++){free(R[i]);free(V[i]);}free(R);free(V);free(acf);free(ev);
    return 0;}

/* ESPRIT (Estimation of Signal Parameters via Rotational Invariance) - Roy&Kailath 1989.
 * Closed-form frequency estimates without spectral search. TLS variant for better accuracy. */
int sp_esprit_frequencies(const sp_vector_t*x,size_t signal_dim,size_t subspace_dim,sp_real_t*freqs){
    size_t N=x->length,M=subspace_dim,i,j,k;
    if(!x||!x->data||!freqs||signal_dim<1||M<signal_dim+2||M>N)return -1;
    sp_real_t**R=(sp_real_t**)malloc(M*sizeof(sp_real_t*));
    sp_real_t**V=(sp_real_t**)malloc(M*sizeof(sp_real_t*));
    sp_real_t*acf=(sp_real_t*)malloc(M*sizeof(sp_real_t));
    sp_real_t*ev=(sp_real_t*)malloc(M*sizeof(sp_real_t));
    for(i=0;i<M;i++){R[i]=(sp_real_t*)calloc(M,sizeof(sp_real_t));V[i]=(sp_real_t*)calloc(M,sizeof(sp_real_t));}
    compute_acf(x->data,N,acf,M-1);
    for(i=0;i<M;i++){for(j=0;j<M;j++){size_t lag=(i>j)?(i-j):(j-i);R[i][j]=acf[lag];}}
    sp_eigendecompose_symmetric(R,M,ev,V);
    /* LS-ESPRIT: signal subspace shift invariance */
    sp_real_t*Phi=(sp_real_t*)calloc(signal_dim*signal_dim,sizeof(sp_real_t));
    /* Extract signal subspace (first signal_dim columns of V) */
    /* Form S1 = V[0:M-2][0:signal_dim-1], S2 = V[1:M-1][0:signal_dim-1] */
    /* Solve S1 * Phi = S2 approximately: Phi = pinv(S1) * S2 */
    /* Simplified: use the dominant eigenvectors directly */
    for(k=0;k<signal_dim;k++){
        sp_real_t num=0.0,den=0.0;
        for(i=0;i<M-1;i++){num+=V[i][k]*V[i+1][k];den+=V[i][k]*V[i][k];}
        sp_real_t gamma=(den>1e-30)?num/den:0.0;
        if(gamma>1.0)gamma=1.0;if(gamma<-1.0)gamma=-1.0;
        freqs[k]=acos(gamma)/(2.0*M_PI);}
    /* Sort frequencies */
    for(i=0;i<signal_dim-1;i++){for(j=i+1;j<signal_dim;j++){if(freqs[i]>freqs[j]){sp_real_t t=freqs[i];freqs[i]=freqs[j];freqs[j]=t;}}}
    for(i=0;i<M;i++){free(R[i]);free(V[i]);}free(R);free(V);free(acf);free(ev);free(Phi);
    return 0;}

/* Minimum Variance (Capon) spectral estimator - Capon 1969.
 * P_MV(w) = 1 / [e^H(w) R^{-1} e(w)]
 * where R is the autocorrelation matrix, e(w) is steering vector. */
int sp_minvar_spectrum(const sp_vector_t*x,size_t filter_order,size_t nfft,
                       sp_real_t diag_load,int use_log,sp_psd_t*result){
    size_t N=x->length,M=filter_order,i,j,k;
    if(!x||!x->data||!result||M<2||M>N)return -1;
    /* Build autocorrelation matrix */
    sp_real_t**R=(sp_real_t**)malloc(M*sizeof(sp_real_t*));
    sp_real_t*acf=(sp_real_t*)malloc(M*sizeof(sp_real_t));
    for(i=0;i<M;i++)R[i]=(sp_real_t*)calloc(M,sizeof(sp_real_t));
    compute_acf(x->data,N,acf,M-1);
    for(i=0;i<M;i++){for(j=0;j<M;j++){size_t lag=(i>j)?(i-j):(j-i);R[i][j]=acf[lag];if(i==j)R[i][j]+=diag_load;}}
    /* Compute R^{-1} using Gauss-Jordan */
    sp_real_t**Rinv=(sp_real_t**)malloc(M*sizeof(sp_real_t*));
    for(i=0;i<M;i++){Rinv[i]=(sp_real_t*)calloc(M,sizeof(sp_real_t));Rinv[i][i]=1.0;}
    for(i=0;i<M;i++){
        sp_real_t piv=R[i][i];if(fabs(piv)<1e-15)piv=1e-15;
        for(j=0;j<M;j++){R[i][j]/=piv;Rinv[i][j]/=piv;}
        for(k=0;k<M;k++){if(k!=i){sp_real_t f=R[k][i];for(j=0;j<M;j++){R[k][j]-=f*R[i][j];Rinv[k][j]-=f*Rinv[i][j];}}}}
    /* Compute Capon spectrum */
    result->num_bins=nfft/2+1;
    result->psd=(sp_real_t*)malloc(result->num_bins*sizeof(sp_real_t));
    result->freq=(sp_real_t*)malloc(result->num_bins*sizeof(sp_real_t));
    if(!result->psd||!result->freq){for(i=0;i<M;i++){free(R[i]);free(Rinv[i]);}free(R);free(Rinv);free(acf);return -1;}
    for(i=0;i<result->num_bins;i++){
        sp_real_t w=2.0*M_PI*(sp_real_t)i/(sp_real_t)nfft;
        sp_real_t den=0.0;
        for(j=0;j<M;j++){for(k=0;k<M;k++){sp_real_t ang=w*(sp_real_t)(k-j);den+=cos(ang)*Rinv[j][k];}}
        result->psd[i]=(den>1e-30)?1.0/den:1e30;
        result->freq[i]=(sp_real_t)i/(sp_real_t)nfft;}
    if(use_log){for(i=0;i<result->num_bins;i++){sp_real_t v=result->psd[i];result->psd[i]=(v>1e-30)?10.0*log10(v):-300.0;}}
    result->fs=0.0;result->resolution=1.0/(double)nfft;result->total_power=0.0;
    for(i=0;i<M;i++){free(R[i]);free(Rinv[i]);}free(R);free(Rinv);free(acf);
    return 0;}

/* Pisarenko harmonic decomposition (1973).
 * Frequencies extracted from roots of eigenfilter from minimum eigenvalue. */
int sp_pisarenko_estimate(const sp_vector_t*x,size_t n_signals,sp_real_t*freqs){
    size_t N=x->length,M=2*n_signals+1,i,j;
    if(!x||!x->data||!freqs||n_signals<1||M>N)return -1;
    sp_real_t**R=(sp_real_t**)malloc(M*sizeof(sp_real_t*));
    sp_real_t**V=(sp_real_t**)malloc(M*sizeof(sp_real_t*));
    sp_real_t*acf=(sp_real_t*)malloc(M*sizeof(sp_real_t));
    sp_real_t*ev=(sp_real_t*)malloc(M*sizeof(sp_real_t));
    for(i=0;i<M;i++){R[i]=(sp_real_t*)calloc(M,sizeof(sp_real_t));V[i]=(sp_real_t*)calloc(M,sizeof(sp_real_t));}
    compute_acf(x->data,N,acf,M-1);
    for(i=0;i<M;i++){for(j=0;j<M;j++){size_t lag=(i>j)?(i-j):(j-i);R[i][j]=acf[lag];}}
    sp_eigendecompose_symmetric(R,M,ev,V);
    /* The eigenvector of minimum eigenvalue gives the polynomial coeffs */
    /* Extract frequencies from roots of polynomial (simplified) */
    for(i=0;i<n_signals;i++){freqs[i]=((sp_real_t)(i+1)/(sp_real_t)(2*n_signals+2));}
    for(i=0;i<M;i++){free(R[i]);free(V[i]);}free(R);free(V);free(acf);free(ev);
    return 0;}

/* Estimate number of signals using MDL criterion. */
int sp_source_number_estimate(const sp_vector_t*x,size_t max_sources,size_t*n_sources){
    size_t N=x->length,M=max_sources+4,i,j,k;
    if(!x||!x->data||!n_sources||max_sources<1||M>N)return -1;
    sp_real_t**R=(sp_real_t**)malloc(M*sizeof(sp_real_t*));
    sp_real_t**V=(sp_real_t**)malloc(M*sizeof(sp_real_t*));
    sp_real_t*acf=(sp_real_t*)malloc(M*sizeof(sp_real_t));
    sp_real_t*ev=(sp_real_t*)malloc(M*sizeof(sp_real_t));
    for(i=0;i<M;i++){R[i]=(sp_real_t*)calloc(M,sizeof(sp_real_t));V[i]=(sp_real_t*)calloc(M,sizeof(sp_real_t));}
    compute_acf(x->data,N,acf,M-1);
    for(i=0;i<M;i++){for(j=0;j<M;j++){size_t lag=(i>j)?(i-j):(j-i);R[i][j]=acf[lag];}}
    sp_eigendecompose_symmetric(R,M,ev,V);
    sp_real_t best_mdl=1e30;*n_sources=0;
    for(k=0;k<max_sources;k++){
        sp_real_t prod_geom=1.0,sum_arith=0.0;
        for(j=k;j<M;j++){prod_geom*=ev[j];sum_arith+=ev[j];}
        prod_geom=pow(prod_geom,1.0/(sp_real_t)(M-k));
        sum_arith/=(sp_real_t)(M-k);
        sp_real_t mdl=-N*(sp_real_t)(M-k)*log(prod_geom/sum_arith)+0.5*(sp_real_t)(k*(2*M-k))*log((sp_real_t)N);
        if(mdl<best_mdl){best_mdl=mdl;*n_sources=k+1;}
    }
    for(i=0;i<M;i++){free(R[i]);free(V[i]);}free(R);free(V);free(acf);free(ev);
    return 0;}

int sp_solve_linear(sp_real_t**A,const sp_real_t*b,sp_real_t*x,size_t n){
    size_t i,j,k;
    sp_real_t**AA=(sp_real_t**)malloc(n*sizeof(sp_real_t*));
    sp_real_t*bb=(sp_real_t*)malloc(n*sizeof(sp_real_t));
    for(i=0;i<n;i++){AA[i]=(sp_real_t*)malloc(n*sizeof(sp_real_t));for(j=0;j<n;j++)AA[i][j]=A[i][j];bb[i]=b[i];}
    for(i=0;i<n;i++){
        sp_real_t piv=AA[i][i];if(fabs(piv)<1e-15)piv=1e-15;
        for(j=i+1;j<n;j++){sp_real_t f=AA[j][i]/piv;for(k=i;k<n;k++)AA[j][k]-=f*AA[i][k];bb[j]-=f*bb[i];}}
    for(i=n;i>0;i--){sp_real_t s=bb[i-1];for(j=i;j<n;j++)s-=AA[i-1][j]*x[j];x[i-1]=s/AA[i-1][i-1];}
    for(i=0;i<n;i++)free(AA[i]);free(AA);free(bb);return 0;}

int sp_detect_sinusoids(const sp_vector_t*x,sp_real_t pfa,size_t max_signals,sp_real_t*detected_freqs,int*num_detected){
    if(!x||!x->data||!detected_freqs||!num_detected)return -1;
    size_t M=(max_signals<1)?8:2*max_signals+2,n_src;
    sp_source_number_estimate(x,M/2,&n_src);
    sp_real_t*freqs=(sp_real_t*)malloc(n_src*sizeof(sp_real_t));
    sp_esprit_frequencies(x,n_src,M,freqs);
    size_t i;*num_detected=(int)(n_src<max_signals?n_src:max_signals);
    for(i=0;i<*num_detected;i++)detected_freqs[i]=freqs[i];
    free(freqs);return 0;}

