/* @file advanced2.c - More advanced signal processing algorithms. */
/* Cepstrum, Goertzel, Welch PSD estimation enhancements, etc. */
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
typedef struct{sp_real_t*psd,*freq;size_t num_bins;sp_real_t fs,resolution,total_power;}sp_psd_t;

/* ================================================================
 * REAL CEPSTRUM: c[n] = IDFT(ln|DFT(x[n])|)
 * Used for: echo detection, deconvolution, speech analysis,
 * gearbox fault diagnosis, seismic signal processing.
 * The cepstrum separates convolved signals into additive components.
 * ================================================================ */
int sp_real_cepstrum(const sp_vector_t*x,sp_real_t*cepstrum,size_t nfft){
    size_t n,k,N=x->length;
    if(!x||!x->data||!cepstrum||nfft<2)return -1;
    if(nfft<N)nfft=N;
    sp_complex_t*X=(sp_complex_t*)calloc(nfft,sizeof(sp_complex_t));
    for(n=0;n<N;n++)X[n]=x->data[n]+0.0*I;
    for(k=0;k<nfft;k++){
        sp_complex_t sum=0.0+0.0*I;
        for(n=0;n<nfft;n++){sp_real_t ang=2.0*M_PI*k*n/(sp_real_t)nfft;sum+=X[n]*(cos(ang)-I*sin(ang));}
        sp_real_t mag=sqrt(creal(sum)*creal(sum)+cimag(sum)*cimag(sum));
        mag=(mag>1e-30)?log(mag):log(1e-30);
        X[k]=mag+0.0*I;}
    for(n=0;n<nfft;n++){
        sp_complex_t sum=0.0+0.0*I;
        for(k=0;k<nfft;k++){sp_real_t ang=2.0*M_PI*k*n/(sp_real_t)nfft;sum+=X[k]*(cos(ang)+I*sin(ang));}
        cepstrum[n]=creal(sum)/(sp_real_t)nfft;}
    free(X);return 0;}

/* ================================================================
 * COMPLEX CEPSTRUM: c_c[n] = IDFT(ln(DFT(x[n])))
 * Uses phase unwrapping for continuous phase. More general than real
 * cepstrum; can separate minimum-phase and all-pass components.
 * ================================================================ */
int sp_complex_cepstrum(const sp_vector_t*x,sp_complex_t*cepstrum,size_t nfft){
    size_t n,k,N=x->length;
    if(!x||!x->data||!cepstrum||nfft<2)return -1;
    if(nfft<N)nfft=N;
    sp_complex_t*X=(sp_complex_t*)calloc(nfft,sizeof(sp_complex_t));
    for(n=0;n<N;n++)X[n]=x->data[n]+0.0*I;
    for(k=0;k<nfft;k++){
        sp_complex_t sum=0.0+0.0*I;
        for(n=0;n<nfft;n++){sp_real_t ang=2.0*M_PI*k*n/(sp_real_t)nfft;sum+=X[n]*(cos(ang)-I*sin(ang));}
        sp_real_t mag=sqrt(creal(sum)*creal(sum)+cimag(sum)*cimag(sum));
        sp_real_t phase=atan2(cimag(sum),creal(sum));
        mag=(mag>1e-30)?log(mag):log(1e-30);
        X[k]=mag+I*phase;}
    for(n=0;n<nfft;n++){
        sp_complex_t sum=0.0+0.0*I;
        for(k=0;k<nfft;k++){sp_real_t ang=2.0*M_PI*k*n/(sp_real_t)nfft;sum+=X[k]*(cos(ang)+I*sin(ang));}
        cepstrum[n]=sum/(sp_real_t)nfft;}
    free(X);return 0;}

/* ================================================================
 * GOERTZEL ALGORITHM - efficient single-bin DFT computation.
 * Computes DFT at a specific frequency bin with O(N) complexity
 * compared to O(N log N) for full FFT.
 *
 * Based on the second-order IIR filter:
 *   H(z) = (1 - exp(-j*2*pi*k/N) * z^{-1}) / (1 - 2*cos(2*pi*k/N)*z^{-1} + z^{-2})
 *
 * Used in DTMF (touch-tone) decoding, where only 8 frequencies
 * need to be detected, making full FFT wasteful.
 * ================================================================ */
sp_complex_t sp_goertzel(const sp_vector_t*x,size_t k,size_t N){
    sp_real_t omega=2.0*M_PI*(sp_real_t)k/(sp_real_t)N;
    sp_real_t coeff=2.0*cos(omega);
    sp_real_t s0=0.0,s1=0.0,s2;
    size_t n;
    for(n=0;n<N;n++){
        s0=x->data[n]+coeff*s1-s2;
        s2=s1;s1=s0;}
    sp_real_t real_part=0.5*coeff*s1-s2;
    sp_real_t imag_part=sin(omega)*s1;
    return real_part+I*imag_part;}

/* ================================================================
 * DTMF (Dual-Tone Multi-Frequency) tone detection.
 * Detects which of the 16 standard DTMF digits is present.
 * Uses Goertzel algorithm for efficient 8-frequency detection.
 * Returns digit '0'-'9', '*', '#', 'A'-'D', or 0 if none detected.
 * ================================================================ */
char sp_dtmf_detect(const sp_vector_t*x,size_t N){
    sp_real_t row_freqs[]={697.0,770.0,852.0,941.0};
    sp_real_t col_freqs[]={1209.0,1336.0,1477.0,1633.0};
    char dtmf_map[4][4]={
        {'1','2','3','A'},
        {'4','5','6','B'},
        {'7','8','9','C'},
        {'*','0','#','D'}};
    sp_real_t max_row=0.0,max_col=0.0;
    size_t row_idx=0,col_idx=0,r,c;
    for(r=0;r<4;r++){
        size_t k=(size_t)(row_freqs[r]*N/8000.0);
        sp_complex_t g=sp_goertzel(x,k,N);
        sp_real_t mag=creal(g)*creal(g)+cimag(g)*cimag(g);
        if(mag>max_row){max_row=mag;row_idx=r;}
    }
    for(c=0;c<4;c++){
        size_t k=(size_t)(col_freqs[c]*N/8000.0);
        sp_complex_t g=sp_goertzel(x,k,N);
        sp_real_t mag=creal(g)*creal(g)+cimag(g)*cimag(g);
        if(mag>max_col){max_col=mag;col_idx=c;}
    }
    sp_real_t threshold=0.01*(sp_real_t)N;
    if(max_row>threshold&&max_col>threshold)return dtmf_map[row_idx][col_idx];
    return 0;}

/* ================================================================
 * PHASE VOCODER - time-scale modification without pitch change.
 * Analysis: STFT with overlapping windows.
 * Synthesis: overlap-add with phase adjustment for time scaling.
 *
 * Used in audio processing for time-stretching, pitch-shifting,
 * and audio restoration.
 * ================================================================ */
int sp_phase_vocoder_analysis(const sp_vector_t*x,size_t win_len,size_t hop_in,
                              sp_real_t**magnitude,sp_real_t**phase,
                              size_t*num_frames,size_t*nfft){
    size_t N=x->length,nf=(N-win_len)/hop_in+1,f,n,k;
    if(!x||!x->data||win_len<2||hop_in<1)return -1;
    size_t nf2=next_pow2(win_len);if(nfft)*nfft=nf2;
    *num_frames=nf;
    *magnitude=(sp_real_t*)malloc(nf*nf2*sizeof(sp_real_t));
    *phase=(sp_real_t*)malloc(nf*nf2*sizeof(sp_real_t));
    if(!*magnitude||!*phase){free(*magnitude);free(*phase);return -1;}

    sp_real_t*win=(sp_real_t*)malloc(win_len*sizeof(sp_real_t));
    sp_complex_t*frame=(sp_complex_t*)calloc(nf2,sizeof(sp_complex_t));
    for(n=0;n<win_len;n++)win[n]=0.5*(1.0-cos(2.0*M_PI*n/(sp_real_t)(win_len-1)));

    for(f=0;f<nf;f++){
        size_t off=f*hop_in;
        memset(frame,0,nf2*sizeof(sp_complex_t));
        for(n=0;n<win_len;n++)frame[n]=(x->data[off+n]*win[n])+0.0*I;
        for(k=0;k<nf2;k++){
            sp_complex_t sum=0.0+0.0*I;
            for(n=0;n<nf2;n++){sp_real_t ang=2.0*M_PI*k*n/(sp_real_t)nf2;sum+=frame[n]*(cos(ang)-I*sin(ang));}
            magnitude[f][k]=sqrt(creal(sum)*creal(sum)+cimag(sum)*cimag(sum));
            phase[f][k]=atan2(cimag(sum),creal(sum));}}
    free(win);free(frame);return 0;}

static size_t next_pow2(size_t n){size_t p=1;while(p<n)p<<=1;return p;}

