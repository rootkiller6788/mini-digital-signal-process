/*
 * @file    spectral_utils.c
 * @brief   Spectral analysis utility functions.
 *
 * Peak detection, spectral interpolation, frequency estimation,
 * spectral smoothing, DC removal, normalization, window factor
 * computation, resolution-bandwidth trade-off analysis.
 *
 * Knowledge: L2(spectral resolution), L5(peak detection, interpolation),
 *            L7(spectral feature extraction)
 *
 * References: Kay (1988), Stoica & Moses (2005)
 */
#include <stdlib.h>
#include <string.h>
#include <math.h>

typedef double sp_real_t;
typedef double _Complex sp_complex_t;
typedef struct{sp_real_t*data;size_t length;}sp_vector_t;
typedef struct{sp_real_t*psd,*freq;size_t num_bins;sp_real_t fs,resolution,total_power;}sp_psd_t;

/* Find K largest spectral peaks (simple local maxima detection). */
int sp_find_peaks(const sp_real_t*psd,size_t nbins,size_t K,sp_real_t*peak_freqs,sp_real_t*peak_amps,size_t*n_peaks){
    size_t i;
    if(!psd||!peak_freqs||!peak_amps||!n_peaks||K<1)return -1;

    sp_real_t*amps=(sp_real_t*)malloc(nbins*sizeof(sp_real_t));
    sp_real_t*freqs=(sp_real_t*)malloc(nbins*sizeof(sp_real_t));
    size_t cnt=0;
    for(i=1;i<nbins-1;i++){
        if(psd[i]>psd[i-1]&&psd[i]>psd[i+1]){
            amps[cnt]=psd[i];freqs[cnt]=(sp_real_t)i;cnt++;}}

    for(i=0;i<cnt-1;i++){size_t mi=i;size_t j;for(j=i+1;j<cnt;j++){if(amps[j]>amps[mi])mi=j;}if(mi!=i){sp_real_t t=amps[i];amps[i]=amps[mi];amps[mi]=t;t=freqs[i];freqs[i]=freqs[mi];freqs[mi]=t;}}
    *n_peaks=(cnt<K)?cnt:K;
    for(i=0;i<*n_peaks;i++){peak_freqs[i]=freqs[i];peak_amps[i]=amps[i];}
    free(amps);free(freqs);return 0;}

/* Quadratic peak interpolation for improved frequency accuracy.
 * f_peak = k + 0.5 * (P[k-1] - P[k+1]) / (P[k-1] - 2*P[k] + P[k+1])
 * derived from fitting a parabola through three adjacent DFT bins. */
sp_real_t sp_interpolate_peak(const sp_real_t*psd,size_t k){
    sp_real_t a=psd[k-1],b=psd[k],c=psd[k+1];
    sp_real_t den=a-2.0*b+c;
    return (fabs(den)>1e-15)?(sp_real_t)k+0.5*(a-c)/den:(sp_real_t)k;}

/* Moving average spectral smoothing (Daniell periodogram).
 * Smoothed_PSD[k] = (1/(2L+1)) sum_{j=-L}^{L} PSD[k+j] */
int sp_spectral_smooth(const sp_real_t*psd,size_t nbins,size_t half_window,sp_real_t*smoothed){
    size_t i,j;
    if(!psd||!smoothed)return -1;
    for(i=0;i<nbins;i++){
        sp_real_t sum=0.0;size_t cnt=0;
        for(j=(i>half_window?i-half_window:0);j<=i+half_window&&j<nbins;j++){sum+=psd[j];cnt++;}
        smoothed[i]=sum/(sp_real_t)cnt;}
    return 0;}

/* Remove DC component from signal (subtract mean). */
int sp_remove_dc(sp_real_t*x,size_t N){
    size_t n;sp_real_t mean=0.0;if(!x)return -1;
    for(n=0;n<N;n++)mean+=x[n];mean/=N;
    for(n=0;n<N;n++)x[n]-=mean;return 0;}

/* Normalize signal to [-1, 1] range. */
int sp_normalize(sp_real_t*x,size_t N){
    size_t n;sp_real_t max_val=0.0;if(!x||N<1)return -1;
    for(n=0;n<N;n++){sp_real_t v=fabs(x[n]);if(v>max_val)max_val=v;}
    if(max_val>1e-15){for(n=0;n<N;n++)x[n]/=max_val;}
    return 0;}

/* Normalize PSD to unit total power. */
int sp_normalize_psd(sp_psd_t*psd){
    size_t i;sp_real_t total=0.0;if(!psd||!psd->psd)return -1;
    for(i=0;i<psd->num_bins;i++)total+=psd->psd[i];
    if(total>1e-30){for(i=0;i<psd->num_bins;i++)psd->psd[i]/=total;}
    return 0;}

/* Compute Rayleigh resolution limit: delta_f = 1/T = fs/N. */
sp_real_t sp_rayleigh_resolution(sp_real_t fs,size_t N){return fs/(sp_real_t)N;}

/* Compute 3dB resolution for given window type. */
sp_real_t sp_window_resolution(int win_type,sp_real_t fs,size_t N){
    sp_real_t factors[]={0.89,1.44,1.30,1.68,1.90,1.98,2.94,1.44,1.90,1.30,1.82,1.0,1.0,1.0};
    sp_real_t k=(win_type>=0&&win_type<14)?factors[win_type]:1.0;
    return k*fs/(sp_real_t)N;}

/* Compute window coherent gain correction factor. */
sp_real_t sp_coherent_gain_correction(const sp_real_t*window,size_t N){
    size_t n;sp_real_t sum=0.0;
    for(n=0;n<N;n++)sum+=window[n];
    return (sum>1e-30)?(sp_real_t)N/sum:1.0;}

/* Compute equivalent noise bandwidth of a data window. */
sp_real_t sp_enbw(const sp_real_t*window,size_t N){
    size_t n;sp_real_t s1=0.0,s2=0.0;
    for(n=0;n<N;n++){s1+=window[n];s2+=window[n]*window[n];}
    return (s1>1e-30)?(sp_real_t)N*s2/(s1*s1):1.0;}

/* Design Kaiser window beta parameter from desired side-lobe level. */
sp_real_t sp_kaiser_beta(sp_real_t sidelobe_db){
    if(sidelobe_db<21.0)return 0.0;
    if(sidelobe_db<=50.0)return 0.5842*pow(sidelobe_db-21.0,0.4)+0.07886*(sidelobe_db-21.0);
    return 0.1102*(sidelobe_db-8.7);}

/* Design Kaiser window length from transition width and side-lobe level. */
size_t sp_kaiser_length(sp_real_t transition_width,sp_real_t sidelobe_db){
    sp_real_t N=(sidelobe_db-8.0)/(2.285*2.0*M_PI*transition_width);
    return (size_t)(N+1.0);}

/* Apply cosine taper to both ends of signal (for transient suppression). */
int sp_cosine_taper(sp_real_t*x,size_t N,sp_real_t taper_fraction){
    size_t n,nt=(size_t)(taper_fraction*N);
    if(!x||taper_fraction<=0.0||taper_fraction>=0.5)return -1;
    for(n=0;n<nt;n++){
        sp_real_t w=0.5*(1.0-cos(M_PI*n/(sp_real_t)nt));
        x[n]*=w;x[N-1-n]*=w;}
    return 0;}

/* Pad signal with zeros to specified length. */
int sp_zero_pad(const sp_real_t*x,size_t N,sp_real_t*padded,size_t new_N){
    size_t n;if(!x||!padded||new_N<N)return -1;
    for(n=0;n<N;n++)padded[n]=x[n];
    for(n=N;n<new_N;n++)padded[n]=0.0;return 0;}

/* Generate frequency axis for one-sided PSD. */
int sp_frequency_axis(sp_real_t*freq,size_t nfft,sp_real_t fs){
    size_t i;if(!freq)return -1;
    for(i=0;i<nfft/2+1;i++)freq[i]=fs*(sp_real_t)i/(sp_real_t)nfft;return 0;}

/* Nyquist check: returns 1 if signal can be sampled at fs without aliasing. */
int sp_nyquist_check(sp_real_t max_freq,sp_real_t fs){
    return (fs>2.0*max_freq)?1:0;}

/* Aliased frequency: returns aliased frequency when fs < 2*f. */
sp_real_t sp_aliased_freq(sp_real_t f,sp_real_t fs){
    sp_real_t fn=fs*0.5;sp_real_t r=fmod(f,fs);
    return (r<=fn)?r:fs-r;}

