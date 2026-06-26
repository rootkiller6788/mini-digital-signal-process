/*
 * @file    signal_gen.c
 * @brief   Test signal generation utilities for spectrum estimation.
 *
 * Generates: sinusoids, chirps (linear/exponential), white/Gaussian noise,
 * AR/ARMA processes, impulse trains, square/triangle/sawtooth waves.
 *
 * Knowledge: L1(signal types), L3(Fourier series), L5(signal synthesis),
 *            L6(test signals for spectral analysis)
 *
 * References: Oppenheim & Schafer (2010) Ch.2 (signals),
 *   Kay (1988) Modern Spectral Estimation (AR process generation)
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

/* Generate real sinusoid: x[n] = A * sin(2*pi*f*n + phi) */
int sp_sinusoid(sp_real_t*x,size_t N,sp_real_t freq,sp_real_t amp,sp_real_t phase){
    size_t n;if(!x)return -1;
    for(n=0;n<N;n++)x[n]=amp*sin(2.0*M_PI*freq*(sp_real_t)n+phase);
    return 0;}

/* Generate sum of K sinusoids: x[n] = sum A_k * sin(2*pi*f_k*n + phi_k) */
int sp_multitone(sp_real_t*x,size_t N,const sp_real_t*freqs,const sp_real_t*amps,const sp_real_t*phases,size_t K){
    size_t n,k;if(!x||!freqs||!amps)return -1;
    for(n=0;n<N;n++){x[n]=0.0;for(k=0;k<K;k++)x[n]+=amps[k]*sin(2.0*M_PI*freqs[k]*(sp_real_t)n+(phases?phases[k]:0.0));}
    return 0;}

/* Linear chirp: instantaneous frequency sweeps from f0 to f1 over N samples.
 * x[n] = A * sin(2*pi*(f0*n + (f1-f0)*n^2/(2*N))) */
int sp_linear_chirp(sp_real_t*x,size_t N,sp_real_t f0,sp_real_t f1,sp_real_t amp){
    size_t n;if(!x)return -1;
    sp_real_t slope=(f1-f0)/(2.0*(sp_real_t)N);
    for(n=0;n<N;n++){sp_real_t inst_f=f0+2.0*slope*n;x[n]=amp*sin(2.0*M_PI*inst_f*n);}
    return 0;}

/* Exponential chirp: f(t) = f0 * (f1/f0)^{t/T} */
int sp_exponential_chirp(sp_real_t*x,size_t N,sp_real_t f0,sp_real_t f1,sp_real_t amp){
    size_t n;if(!x||f0<=0.0||f1<=0.0)return -1;
    sp_real_t k=log(f1/f0)/(sp_real_t)N;
    for(n=0;n<N;n++){sp_real_t inst_f=f0*exp(k*n);x[n]=amp*sin(2.0*M_PI*inst_f*n);}
    return 0;}

/* White Gaussian noise: Box-Muller transform for N(0, sigma^2) */
int sp_gaussian_noise(sp_real_t*x,size_t N,sp_real_t sigma,unsigned int seed){
    size_t n;if(!x)return -1;
    srand(seed);
    for(n=0;n<N;n+=2){
        sp_real_t u1=(sp_real_t)rand()/RAND_MAX;
        sp_real_t u2=(sp_real_t)rand()/RAND_MAX;
        sp_real_t r=sqrt(-2.0*log(u1>1e-30?u1:1e-30));
        x[n]=sigma*r*cos(2.0*M_PI*u2);
        if(n+1<N)x[n+1]=sigma*r*sin(2.0*M_PI*u2);}
    return 0;}

/* Uniform white noise in [0, amplitude] */
int sp_uniform_noise(sp_real_t*x,size_t N,sp_real_t amp,unsigned int seed){
    size_t n;if(!x)return -1;
    srand(seed);
    for(n=0;n<N;n++)x[n]=amp*((sp_real_t)rand()/RAND_MAX-0.5)*2.0;
    return 0;}

/* Generate AR(p) process: x[n] = -sum a[k]x[n-k] + e[n] */
int sp_ar_process(sp_real_t*x,size_t N,const sp_real_t*ar_coeffs,size_t order,sp_real_t noise_std,unsigned int seed){
    size_t n,k;if(!x||!ar_coeffs)return -1;
    srand(seed);
    sp_real_t*noise=(sp_real_t*)malloc(N*sizeof(sp_real_t));
    sp_gaussian_noise(noise,N,noise_std,seed);
    for(n=0;n<order;n++)x[n]=noise[n];
    for(n=order;n<N;n++){
        x[n]=noise[n];
        for(k=0;k<order;k++)x[n]-=ar_coeffs[k]*x[n-1-k];}
    free(noise);return 0;}

/* Square wave with duty cycle */
int sp_square_wave(sp_real_t*x,size_t N,sp_real_t freq,sp_real_t amp,sp_real_t duty){
    size_t n;if(!x||duty<=0.0||duty>=1.0)return -1;
    sp_real_t period=1.0/freq;
    for(n=0;n<N;n++){sp_real_t phase=fmod((sp_real_t)n*freq,1.0);x[n]=(phase<duty)?amp:-amp;}
    return 0;}

/* Sawtooth wave */
int sp_sawtooth_wave(sp_real_t*x,size_t N,sp_real_t freq,sp_real_t amp){
    size_t n;if(!x)return -1;
    for(n=0;n<N;n++)x[n]=2.0*amp*(fmod((sp_real_t)n*freq,1.0)-0.5);
    return 0;}

/* Triangle wave */
int sp_triangle_wave(sp_real_t*x,size_t N,sp_real_t freq,sp_real_t amp){
    size_t n;if(!x)return -1;
    for(n=0;n<N;n++){sp_real_t ph=fmod((sp_real_t)n*freq+0.25,1.0);x[n]=4.0*amp*(fabs(ph-0.5)-0.25);}
    return 0;}

/* Impulse train: 1 at every period samples, 0 elsewhere */
int sp_impulse_train(sp_real_t*x,size_t N,size_t period,sp_real_t amp){
    size_t n;if(!x||period<1)return -1;
    for(n=0;n<N;n++)x[n]=(n%period==0)?amp:0.0;
    return 0;}

/* Exponentially damped sinusoid: x[n] = A * exp(-alpha*n) * sin(2*pi*f*n) */
int sp_damped_sinusoid(sp_real_t*x,size_t N,sp_real_t freq,sp_real_t amp,sp_real_t alpha){
    size_t n;if(!x)return -1;
    for(n=0;n<N;n++)x[n]=amp*exp(-alpha*(sp_real_t)n)*sin(2.0*M_PI*freq*(sp_real_t)n);
    return 0;}

/* Frequency-modulated (FM) signal */
int sp_fm_signal(sp_real_t*x,size_t N,sp_real_t fc,sp_real_t fm,sp_real_t beta,sp_real_t amp){
    size_t n;if(!x)return -1;
    for(n=0;n<N;n++)x[n]=amp*sin(2.0*M_PI*fc*n+beta*sin(2.0*M_PI*fm*n));
    return 0;}

/* Amplitude-modulated (AM) signal */
int sp_am_signal(sp_real_t*x,size_t N,sp_real_t fc,sp_real_t fm,sp_real_t depth,sp_real_t amp){
    size_t n;if(!x)return -1;
    for(n=0;n<N;n++)x[n]=amp*(1.0+depth*sin(2.0*M_PI*fm*n))*sin(2.0*M_PI*fc*n);
    return 0;}

/* Add two signals: z[n] = a[n] + b[n] */
int sp_signal_add(const sp_real_t*a,const sp_real_t*b,sp_real_t*c,size_t N){
    size_t n;if(!a||!b||!c)return -1;
    for(n=0;n<N;n++)c[n]=a[n]+b[n];return 0;}

/* Convolve two signals: y[n] = sum x[k]*h[n-k] */
int sp_convolve(const sp_real_t*x,size_t Nx,const sp_real_t*h,size_t Nh,sp_real_t*y){
    size_t n,k;if(!x||!h||!y)return -1;
    size_t Ny=Nx+Nh-1;
    for(n=0;n<Ny;n++){y[n]=0.0;
        size_t kmin=(n>=Nh-1)?n-(Nh-1):0;
        size_t kmax=(n<Nx)?n:Nx-1;
        for(k=kmin;k<=kmax;k++)y[n]+=x[k]*h[n-k];}
    return 0;}

/* Upsample by factor L (insert L-1 zeros between samples) */
int sp_upsample(const sp_real_t*x,size_t N,size_t L,sp_real_t*y){
    size_t n;if(!x||!y||L<1)return -1;
    for(n=0;n<N*L;n++)y[n]=(n%L==0)?x[n/L]:0.0;return 0;}

/* Downsample by factor M (keep every M-th sample) */
int sp_downsample(const sp_real_t*x,size_t N,size_t M,sp_real_t*y){
    size_t n;if(!x||!y||M<1)return -1;
    for(n=0;n<N/M;n++)y[n]=x[n*M];return 0;}

