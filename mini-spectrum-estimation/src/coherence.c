/* @file coherence.c - Coherence, transfer function, and cross-spectral analysis. */
/* Knowledge: L1(coherence), L3(cross-spectrum), L6(system identification). */
/* References: Bendat & Piersol (2010) Random Data, 4th ed. */
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef double sp_real_t;
typedef double _Complex sp_complex_t;
typedef struct{sp_real_t*data;size_t length;}sp_vector_t;

/* ================================================================
 * MAGNITUDE SQUARED COHERENCE (MSC)
 * gamma^2_xy(f) = |P_xy(f)|^2 / (P_xx(f) * P_yy(f))
 * where P_xy is the cross-spectral density,
 * P_xx, P_yy are auto-spectral densities.
 *
 * MSC ranges [0,1]:
 *   1 = perfect linear relationship (y = h*x)
 *   0 = no linear relationship
 *
 * Applications:
 *   - System identification quality measure
 *   - Signal-to-noise ratio estimation
 *   - Causality analysis (Granger causality)
 *   - EEG/MEG brain connectivity analysis
 *   - Structural health monitoring
 * ================================================================ */
int sp_coherence(const sp_vector_t*x,const sp_vector_t*y,size_t seg_len,
                 sp_real_t overlap,sp_real_t*coherence,size_t nfft){
    size_t N=x->length,i,seg,nbins=nfft/2+1;
    size_t step=(size_t)(seg_len*(1.0-overlap));
    size_t nsegs=(N-seg_len)/step+1;

    sp_real_t*Pxx=(sp_real_t*)calloc(nbins,sizeof(sp_real_t));
    sp_real_t*Pyy=(sp_real_t*)calloc(nbins,sizeof(sp_real_t));
    sp_complex_t*Pxy=(sp_complex_t*)calloc(nbins,sizeof(sp_complex_t));
    sp_complex_t*frame_x=(sp_complex_t*)calloc(nfft,sizeof(sp_complex_t));
    sp_complex_t*frame_y=(sp_complex_t*)calloc(nfft,sizeof(sp_complex_t));
    sp_real_t*win=(sp_real_t*)malloc(seg_len*sizeof(sp_real_t));
    for(i=0;i<seg_len;i++)win[i]=0.5*(1.0-cos(2.0*M_PI*i/(sp_real_t)(seg_len-1)));

    for(seg=0;seg<nsegs;seg++){
        size_t off=seg*step;
        memset(frame_x,0,nfft*sizeof(sp_complex_t));
        memset(frame_y,0,nfft*sizeof(sp_complex_t));
        for(i=0;i<seg_len;i++){
            frame_x[i]=(x->data[off+i]*win[i])+0.0*I;
            frame_y[i]=(y->data[off+i]*win[i])+0.0*I;}
        size_t k,n;for(k=0;k<nbins;k++){
            sp_complex_t Xk=0.0+0.0*I,Yk=0.0+0.0*I;
            for(n=0;n<seg_len;n++){
                sp_real_t ang=2.0*M_PI*k*n/(sp_real_t)nfft;
                sp_complex_t rot=cos(ang)-I*sin(ang);
                Xk+=frame_x[n]*rot;Yk+=frame_y[n]*rot;}
            Pxx[k]+=creal(Xk)*creal(Xk)+cimag(Xk)*cimag(Xk);
            Pyy[k]+=creal(Yk)*creal(Yk)+cimag(Yk)*cimag(Yk);
            Pxy[k]+=Xk*conj(Yk);}
    }

    for(i=0;i<nbins;i++){
        sp_real_t den=Pxx[i]*Pyy[i];
        if(den>1e-30){sp_real_t mag_xy=creal(Pxy[i])*creal(Pxy[i])+cimag(Pxy[i])*cimag(Pxy[i]);coherence[i]=mag_xy/den;}
        else coherence[i]=0.0;}
    free(Pxx);free(Pyy);free(Pxy);free(frame_x);free(frame_y);free(win);return 0;}

/* ================================================================
 * TRANSFER FUNCTION ESTIMATION: H(f) = P_xy(f) / P_xx(f)
 * Estimates the frequency response of a linear system.
 * H1 estimator (least-squares): H1 = Pxy/Pxx (minimizes output noise)
 * H2 estimator: H2 = Pyy/Pyx (minimizes input noise)
 * ================================================================ */
int sp_transfer_function(const sp_vector_t*x,const sp_vector_t*y,size_t seg_len,
                         sp_real_t overlap,sp_complex_t*H,size_t nfft){
    size_t N=x->length,i,seg,nbins=nfft/2+1;
    size_t step=(size_t)(seg_len*(1.0-overlap));
    size_t nsegs=(N-seg_len)/step+1;

    sp_real_t*Pxx=(sp_real_t*)calloc(nbins,sizeof(sp_real_t));
    sp_complex_t*Pxy=(sp_complex_t*)calloc(nbins,sizeof(sp_complex_t));
    sp_complex_t*fx=(sp_complex_t*)calloc(nfft,sizeof(sp_complex_t));
    sp_complex_t*fy=(sp_complex_t*)calloc(nfft,sizeof(sp_complex_t));

    for(seg=0;seg<nsegs;seg++){
        size_t off=seg*step;
        memset(fx,0,nfft*sizeof(sp_complex_t));memset(fy,0,nfft*sizeof(sp_complex_t));
        for(i=0;i<seg_len;i++){fx[i]=x->data[off+i]+0.0*I;fy[i]=y->data[off+i]+0.0*I;}
        size_t k,n;for(k=0;k<nbins;k++){
            sp_complex_t X=0.0+0.0*I,Y=0.0+0.0*I;
            for(n=0;n<seg_len;n++){sp_real_t ang=2.0*M_PI*k*n/(sp_real_t)nfft;sp_complex_t r=cos(ang)-I*sin(ang);X+=fx[n]*r;Y+=fy[n]*r;}
            Pxx[k]+=creal(X)*creal(X)+cimag(X)*cimag(X);Pxy[k]+=X*conj(Y);}}
    for(i=0;i<nbins;i++){H[i]=(Pxx[i]>1e-30)?Pxy[i]/Pxx[i]:0.0+0.0*I;}
    free(Pxx);free(Pxy);free(fx);free(fy);return 0;}

/* ================================================================
 * GROUP DELAY estimation from transfer function phase.
 * tau_g(f) = -d(phase(H(f))) / d(omega)
 * ================================================================ */
int sp_group_delay(const sp_complex_t*H,size_t nbins,sp_real_t*group_delay){
    size_t i;
    for(i=0;i<nbins;i++)group_delay[i]=0.0;
    sp_real_t prev_phase=carg(H[0]);
    for(i=1;i<nbins;i++){
        sp_real_t phase=carg(H[i]);
        sp_real_t dphase=phase-prev_phase;
        if(dphase>M_PI)dphase-=2.0*M_PI;if(dphase<-M_PI)dphase+=2.0*M_PI;
        sp_real_t dw=2.0*M_PI/(sp_real_t)nbins;
        group_delay[i]=-dphase/dw;prev_phase=phase;}
    group_delay[0]=group_delay[1];return 0;}

/* ================================================================
 * SIGNAL-TO-NOISE RATIO estimation from coherence.
 * SNR(f) = gamma^2_xy(f) / (1 - gamma^2_xy(f))
 * ================================================================ */
int sp_snr_from_coherence(const sp_real_t*coherence,size_t nbins,
                          sp_real_t*snr){
    size_t i;
    if(!coherence||!snr)return -1;
    for(i=0;i<nbins;i++){
        sp_real_t g2=coherence[i];
        if(g2>0.9999)g2=0.9999;if(g2<0.0001)g2=0.0001;
        snr[i]=g2/(1.0-g2);}
    return 0;}

