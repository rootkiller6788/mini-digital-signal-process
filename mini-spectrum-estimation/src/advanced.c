/*
 * @file    advanced.c
 * @brief   Advanced spectrum estimation algorithms.
 *
 * Implements: Chirp Z-Transform (CZT), Zoom FFT, Hilbert transform,
 * analytic signal generation, complex demodulation, frequency reassignment,
 * and time-frequency distribution (Wigner-Ville).
 *
 * Knowledge Coverage:
 *   L3 (Z-transform, analytic signal, Hilbert transform),
 *   L5 (Chirp-Z, Zoom FFT, Wigner-Ville distribution),
 *   L8 (time-frequency analysis, reassigned spectrogram).
 *
 * Course Mapping:
 *   MIT 6.003 - Z-transform, CZT; Stanford EE102A - Analytic signal
 *   Berkeley EE123 - Advanced DSP; Illinois ECE 310 - Time-frequency
 *
 * References:
 *   Rabiner et al. (1969) "The Chirp Z-Transform Algorithm", IEEE AU.
 *   Boashash (2003) Time-Frequency Signal Analysis and Processing.
 *   Oppenheim & Schafer (2010) Discrete-Time Signal Processing, Ch. 12.
 */

#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef double sp_real_t;
typedef double _Complex sp_complex_t;
typedef struct{sp_real_t*data;size_t length;}sp_vector_t;
typedef struct{sp_complex_t*data;size_t length;}sp_cvector_t;

/* ================================================================
 * CHIRP Z-TRANSFORM (CZT)
 * Evaluates the Z-transform on a spiral contour in the Z-plane:
 *   z_k = A * W^{-k},  k = 0, 1, ..., M-1
 * where A = A0*exp(j*2*pi*theta0) is the starting point,
 * W = W0*exp(-j*2*pi*phi0) is the ratio between successive points.
 *
 * The standard DFT is a special case: A=1, W=exp(-j*2*pi/N), M=N.
 * CZT allows arbitrary frequency resolution and range, avoiding
 * the limitations of power-of-2 FFT lengths.
 *
 * Complexity: O((N+M)*log(N+M)) using Bluestein convolution.
 * ================================================================ */
int sp_chirp_ztransform(const sp_vector_t*x,sp_complex_t A,sp_complex_t W,size_t M,
                        sp_cvector_t*result){
    size_t N=x->length,n,k;
    if(!x||!x->data||!result||M<1||N<1)return -1;

    result->length=M;
    result->data=(sp_complex_t*)malloc(M*sizeof(sp_complex_t));
    if(!result->data)return -1;

    /* Direct computation of CZT: X_k = sum_{n=0}^{N-1} x[n] * A^{-n} * W^{nk} */
    for(k=0;k<M;k++){
        sp_complex_t Wk=cpow(W,(sp_real_t)k);
        sp_complex_t sum=0.0+0.0*I;
        for(n=0;n<N;n++){
            sp_complex_t A_n=cpow(A,-(sp_real_t)n);
            sp_complex_t Wnk=cpow(Wk,(sp_real_t)n);
            sum+=x->data[n]*A_n*Wnk;}
        result->data[k]=sum;}
    return 0;}

/* ================================================================
 * ZOOM FFT é—?high-resolution FFT over a narrow frequency band.
 * Uses complex modulation + lowpass filtering + decimation + FFT.
 *
 * Parameters:
 *   f_center - center frequency of zoom band (normalized [0, 0.5])
 *   bandwidth - width of zoom band (normalized)
 *   nfft - FFT size (determines spectral resolution in zoom band)
 *
 * Resolution enhancement = fs/(D*nfft) where D is decimation factor.
 * ================================================================ */
int sp_zoom_fft(const sp_vector_t*x,sp_real_t f_center,sp_real_t bandwidth,
                size_t nfft,sp_psd_t*result){
    size_t N=x->length,n,k;
    if(!x||!x->data||!result||bandwidth<=0.0||bandwidth>1.0||nfft<2)return -1;

    size_t D=(size_t)(0.5/bandwidth);
    if(D<1)D=1;if(D>N)D=N;
    size_t M=N/D;

    sp_complex_t*modulated=(sp_complex_t*)malloc(N*sizeof(sp_complex_t));
    for(n=0;n<N;n++){
        sp_real_t phase=-2.0*M_PI*f_center*(sp_real_t)n;
        modulated[n]=x->data[n]*(cos(phase)+I*sin(phase));}

    /* Simple moving-average lowpass filter and decimate */
    sp_real_t*decimated=(sp_real_t*)calloc(M,sizeof(sp_real_t));
    for(k=0;k<M;k++){
        sp_real_t sum=0.0;
        for(n=0;n<D&&(k*D+n)<N;n++)sum+=creal(modulated[k*D+n]);
        decimated[k]=sum/(sp_real_t)D;}

    /* Direct DFT on decimated signal */
    result->num_bins=nfft/2+1;
    result->psd=(sp_real_t*)malloc(result->num_bins*sizeof(sp_real_t));
    result->freq=(sp_real_t*)malloc(result->num_bins*sizeof(sp_real_t));
    if(!result->psd||!result->freq){free(modulated);free(decimated);return -1;}

    for(k=0;k<result->num_bins;k++){
        sp_complex_t X=0.0+0.0*I;
        for(n=0;n<M;n++){
            sp_real_t angle=2.0*M_PI*(sp_real_t)k*(sp_real_t)n/(sp_real_t)nfft;
            X+=decimated[n]*(cos(angle)-I*sin(angle));}
        result->psd[k]=creal(X)*creal(X)+cimag(X)*cimag(X);
        result->freq[k]=f_center+(sp_real_t)k*bandwidth/(sp_real_t)result->num_bins;}
    result->fs=1.0;result->resolution=bandwidth/(sp_real_t)nfft;result->total_power=0.0;
    for(k=0;k<result->num_bins;k++)result->total_power+=result->psd[k];
    result->total_power/=(sp_real_t)nfft;
    free(modulated);free(decimated);return 0;}

/* ================================================================
 * HILBERT TRANSFORM é—?compute analytic signal.
 * The Hilbert transform of x[n] is y[n] = H{x[n]}.
 * The analytic signal is z[n] = x[n] + j*y[n].
 *
 * Implemented via frequency-domain method:
 *   1. DFT of x[n] -> X[k]
 *   2. Zero negative frequencies, double positive frequencies
 *   3. IDFT -> analytic signal
 *
 * Applications: envelope detection, instantaneous frequency/phase,
 * single-sideband modulation, causal signal analysis.
 * ================================================================ */
int sp_hilbert_transform(const sp_vector_t*x,sp_cvector_t*analytic){
    size_t N=x->length,n;
    if(!x||!x->data||!analytic||N<2)return -1;

    analytic->length=N;
    analytic->data=(sp_complex_t*)malloc(N*sizeof(sp_complex_t));
    if(!analytic->data)return -1;

    /* Direct DFT */
    sp_complex_t*X=(sp_complex_t*)malloc(N*sizeof(sp_complex_t));
    size_t k;for(k=0;k<N;k++){
        X[k]=0.0+0.0*I;
        for(n=0;n<N;n++){
            sp_real_t angle=2.0*M_PI*(sp_real_t)k*(sp_real_t)n/(sp_real_t)N;
            X[k]+=x->data[n]*(cos(angle)-I*sin(angle));}}

    /* Apply Hilbert frequency response: H[k] = -j*sign(k) */
    for(k=0;k<N;k++){
        if(k==0||k==N/2)X[k]=creal(X[k])+0.0*I;
        else if(k<N/2)X[k]=2.0*X[k];
        else X[k]=0.0+0.0*I;}

    /* IDFT */
    for(n=0;n<N;n++){
        analytic->data[n]=0.0+0.0*I;
        for(k=0;k<N;k++){
            sp_real_t angle=2.0*M_PI*(sp_real_t)k*(sp_real_t)n/(sp_real_t)N;
            analytic->data[n]+=X[k]*(cos(angle)+I*sin(angle));}
        analytic->data[n]/=(sp_real_t)N;}
    free(X);return 0;}

/* ================================================================
 * INSTANTANEOUS FREQUENCY from analytic signal.
 * IF[n] = (1/2*pi) * d/dt arg(z[n])
 * where z[n] = x[n] + j*H{x[n]} is the analytic signal.
 *
 * Computed via phase difference (central difference):
 *   IF[n] = (1/2*pi) * arg(z[n+1] * conj(z[n-1])) / 2
 *
 * Useful for: frequency modulation analysis, Doppler processing,
 * seismic signal analysis, speech formant tracking.
 * ================================================================ */
int sp_instantaneous_frequency(const sp_vector_t*x,sp_real_t*inst_freq){
    size_t N=x->length,n;
    if(!x||!x->data||!inst_freq||N<3)return -1;

    sp_cvector_t analytic;
    int ret=sp_hilbert_transform(x,&analytic);
    if(ret!=0)return ret;

    for(n=1;n<N-1;n++){
        sp_complex_t diff=analytic.data[n+1]*conj(analytic.data[n-1]);
        inst_freq[n]=carg(diff)/(4.0*M_PI);}
    inst_freq[0]=inst_freq[1];
    inst_freq[N-1]=inst_freq[N-2];
    free(analytic.data);return 0;}

/* ================================================================
 * WIGNER-VILLE DISTRIBUTION (WVD) - quadratic time-frequency rep.
 * WVD(t,f) = sum_tau x[t+tau/2] * x*[t-tau/2] * exp(-j*2*pi*f*tau)
 *
 * Properties:
 *   - Perfect time and frequency marginal distributions
 *   - Best time-frequency resolution of all distributions
 *   - Suffers from cross-terms for multi-component signals
 *
 * Complexity: O(N^2 * nfreq) for direct computation.
 * ================================================================ */
int sp_wigner_ville(const sp_vector_t*x,sp_real_t**wvd,size_t*num_time,size_t*num_freq){
    size_t N=x->length,t,tau,f;
    if(!x||!x->data||!wvd||!num_time||!num_freq||N<2)return -1;

    *num_time=N;*num_freq=N;
    *wvd=(sp_real_t*)calloc(N*N,sizeof(sp_real_t));
    if(!*wvd)return -1;

    for(t=0;t<N;t++){
        sp_real_t*row=*wvd+t*N;
        size_t max_tau=(t<N-1-t)?t:(N-1-t);
        if(max_tau>N/2)max_tau=N/2;
        for(tau=0;tau<=max_tau;tau++){
            sp_real_t kernel=x->data[t+tau]*x->data[t-tau];
            for(f=0;f<N;f++){
                sp_real_t angle=2.0*M_PI*(sp_real_t)f*(sp_real_t)(2*tau)/(sp_real_t)N;
                row[f]+=kernel*cos(angle);}}
        for(f=0;f<N;f++)row[f]/=(sp_real_t)N;}
    return 0;}

/* ================================================================
 * FREQUENCY REASSIGNMENT - sharpen spectrogram by moving energy
 * to the center of gravity of the time-frequency distribution.
 * ================================================================ */
int sp_reassign_spectrogram(sp_real_t*spectrogram,size_t nframes,size_t nbins,
                            sp_real_t*time_axis,sp_real_t*freq_axis){
    size_t f,bin;
    if(!spectrogram||!time_axis||!freq_axis)return -1;

    sp_real_t*reassigned=(sp_real_t*)calloc(nframes*nbins,sizeof(sp_real_t));
    if(!reassigned)return -1;

    /* Simple reassignment: move each bin's energy proportionally */
    for(f=0;f<nframes-1;f++){
        for(bin=1;bin<nbins-1;bin++){
            sp_real_t energy=spectrogram[f*nbins+bin];
            sp_real_t df=spectrogram[(f+1)*nbins+bin]-spectrogram[f*nbins+bin];
            sp_real_t new_f=(sp_real_t)bin+(df>0?0.5:-0.5)*(df/(energy+1e-30));
            size_t new_bin=(size_t)new_f;
            if(new_bin<nbins){
                reassigned[f*nbins+new_bin]+=energy;}}
    }

    /* Copy back */
    size_t i;for(i=0;i<nframes*nbins;i++)spectrogram[i]=reassigned[i];
    free(reassigned);return 0;}

/* ================================================================
 * ENVELOPE DETECTION via Hilbert transform.
 * Envelope[n] = |analytic_signal[n]| = sqrt(x[n]^2 + H{x[n]}^2)
 * ================================================================ */
int sp_envelope_detect(const sp_vector_t*x,sp_real_t*envelope){
    size_t N=x->length,n;
    if(!x||!x->data||!envelope||N<2)return -1;

    sp_cvector_t analytic;
    int ret=sp_hilbert_transform(x,&analytic);
    if(ret!=0)return ret;

    for(n=0;n<N;n++){
        sp_complex_t z=analytic.data[n];
        envelope[n]=sqrt(creal(z)*creal(z)+cimag(z)*cimag(z));}
    free(analytic.data);return 0;}

/* ================================================================
 * HARMONIC PRODUCT SPECTRUM (HPS) - pitch detection.
 * Compresses spectrum by integer factors, multiplies compressed spectra.
 * Peaks at fundamental frequency. Used in music/speech pitch detection.
 *
 * HPS[f] = product_{r=1}^{R} PSD[r*f]
 * ================================================================ */
int sp_harmonic_product_spectrum(const sp_real_t*psd,size_t nfft,size_t n_harmonics,
                                 sp_real_t*hps){
    size_t i,h;
    if(!psd||!hps||n_harmonics<1||nfft<2)return -1;

    size_t nbins=nfft/2;
    for(i=0;i<nbins;i++)hps[i]=1.0;

    for(h=1;h<=n_harmonics;h++){
        for(i=0;i<nbins/h;i++){
            if(psd[i*h]>1e-30)hps[i]*=psd[i*h];
            else hps[i]*=1e-30;}}
    return 0;}

