/*
 * @file    spectrum_helpers.c
 * @brief   Miscellaneous spectrum estimation helper functions.
 *
 * Includes: PSD conversion routines (linear/dB/power), confidence
 * intervals for periodogram, chi-squared statistics for spectral
 * estimates, Bartlett correction for bias, Welch overlap optimization,
 * and segment count estimation for target variance reduction.
 *
 * Knowledge: L1(PSD units), L2(Bias-variance trade-off, confidence intervals),
 *            L4(Chi-squared distribution for periodogram), L5(Bartlett correction)
 *
 * References:
 *   Jenkins & Watts (1968) Spectral Analysis and Its Applications.
 *   Percival & Walden (1993) Spectral Analysis for Physical Applications.
 *   Bloomfield (2000) Fourier Analysis of Time Series, 2nd ed.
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
typedef struct{sp_real_t*psd,*freq;size_t num_bins;sp_real_t fs,resolution,total_power;}sp_psd_t;

/* Convert PSD from linear to dB scale: P_dB = 10*log10(P_linear). */
void sp_psd_linear_to_db(sp_psd_t*psd){
    size_t i;if(!psd||!psd->psd)return;
    for(i=0;i<psd->num_bins;i++){
        sp_real_t v=psd->psd[i];
        psd->psd[i]=(v>1e-30)?10.0*log10(v):-300.0;}
}

/* Convert PSD from dB to linear scale. */
void sp_psd_db_to_linear(sp_psd_t*psd){
    size_t i;if(!psd||!psd->psd)return;
    for(i=0;i<psd->num_bins;i++)psd->psd[i]=pow(10.0,psd->psd[i]/10.0);}

/* Convert PSD to power spectral density in V^2/Hz by dividing by df. */
int sp_psd_to_density(sp_psd_t*psd,sp_real_t fs){
    size_t i;sp_real_t df=fs/(sp_real_t)(psd->num_bins*2);
    if(!psd||!psd->psd||fs<=0.0)return -1;
    for(i=0;i<psd->num_bins;i++)psd->psd[i]/=df;return 0;}

/* Estimate periodogram variance from number of averages K. */
sp_real_t sp_periodogram_variance(const sp_psd_t*psd,size_t K){
    size_t i;sp_real_t var=0.0,mean=0.0;
    if(!psd||!psd->psd||K<1)return 0.0;
    for(i=0;i<psd->num_bins;i++)mean+=psd->psd[i];
    mean/=(sp_real_t)psd->num_bins;
    for(i=0;i<psd->num_bins;i++){sp_real_t d=psd->psd[i]-mean;var+=d*d;}
    return var/(sp_real_t)(psd->num_bins*K);}

/* Confidence interval for periodogram (chi-squared approximation).
 * For K averaged periodograms: PSD ~ sigma^2 * chi2(2K) / (2K)
 * 95% CI: [2K*P/chi2(2K,0.975), 2K*P/chi2(2K,0.025)]
 * Returns half-width of 95% confidence interval in dB. */
sp_real_t sp_periodogram_ci_db(size_t K,sp_real_t confidence){
    sp_real_t nu=2.0*(sp_real_t)K;
    sp_real_t alpha=(1.0-confidence)/2.0;
    sp_real_t chi2_low=nu*pow(1.0-2.0/(9.0*nu)+sqrt(2.0/(9.0*nu))*1.96,3.0);
    sp_real_t chi2_high=nu*pow(1.0-2.0/(9.0*nu)-sqrt(2.0/(9.0*nu))*1.96,3.0);
    return 5.0*log10(chi2_high/chi2_low);}

/* Optimal Welch overlap for Hann window: 50% (0.5) or 75% (0.75).
 * For Hann window, 50% overlap provides ~50% variance reduction.
sp_real_t sp_optimal_welch_overlap(int window_type){
    sp_real_t overlaps[]={0.0,0.5,0.5,0.5,0.5,0.5,0.0,0.5,0.5,0.5,0.5,0.5,0.5};
    return (window_type>=0&&window_type<13)?overlaps[window_type]:0.5;}

/* Compute number of Welch segments for given parameters. */
size_t sp_welch_num_segments(size_t N,size_t seg_len,sp_real_t overlap){
    size_t step=(size_t)(seg_len*(1.0-overlap));
    if(step<1)step=1;
    return (N>=seg_len)?(N-seg_len)/step+1:1;}

/* Bartlett correction for periodogram bias at boundaries. */
void sp_bartlett_bias_correction(sp_psd_t*psd){
    size_t i;
    if(!psd||!psd->psd||psd->num_bins<3)return;
    psd->psd[0]*=0.5;
    if(psd->num_bins>1)psd->psd[psd->num_bins-1]*=0.5;}

