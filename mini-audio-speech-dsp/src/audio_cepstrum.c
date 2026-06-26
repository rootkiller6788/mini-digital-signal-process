/**
 * @file audio_cepstrum.c
 * @brief Cepstral analysis: real/complex cepstrum, LPCC, liftering, distance.
 * Reference: Oppenheim & Schafer, "From Frequency to Quefrency" (2004)
 * Knowledge: L3 (cepstrum, homomorphic deconvolution), L5 (cepstral liftering)
 */
#include "audio_cepstrum.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* Real cepstrum: c[n] = IFFT(log(|FFT(x)|))
 * Useful for: pitch detection, deconvolution of source and filter.
 *
 * Steps:
 *   1. Compute DFT of x[n] (via FFT or direct DFT)
 *   2. Take log magnitude: log|X[k]|
 *   3. Compute inverse DFT of log|X[k]| → c[n]
 *
 * The cepstrum separates slowly-varying spectral envelope (low quefrency)
 * from periodic fine structure (high quefrency / pitch peak). */
int cepstrum_real(const double *signal, size_t N, double *cepstrum,
                  size_t num_cep) {
    if (!signal || !cepstrum || N == 0 || num_cep == 0) return -1;

    size_t fft_n = 1;
    while (fft_n < N * 2) fft_n <<= 1;

    double *buf = (double*)calloc(2 * fft_n, sizeof(double));
    if (!buf) return -1;

    /* Copy real signal to buffer */
    for (size_t i = 0; i < N; i++) buf[2*i] = signal[i];

    /* Forward FFT */
    size_t j = 0;
    for (size_t i = 1; i < fft_n; i++) {
        size_t bit = fft_n >> 1;
        while (j & bit) { j ^= bit; bit >>= 1; }
        j ^= bit;
        if (i < j) {
            double tr = buf[2*i], ti = buf[2*i+1];
            buf[2*i]=buf[2*j]; buf[2*i+1]=buf[2*j+1];
            buf[2*j]=tr; buf[2*j+1]=ti;
        }
    }
    for (size_t len = 2; len <= fft_n; len <<= 1) {
        double ang = 2.0*M_PI/len, wr=cos(ang), wi=sin(ang);
        for (size_t i=0; i<fft_n; i+=len) {
            double w_r=1, w_i=0;
            for (size_t k=0; k<len/2; k++) {
                size_t ev=i+k, od=ev+len/2;
                double ur=buf[2*ev], ui=buf[2*ev+1];
                double vr=buf[2*od]*w_r - buf[2*od+1]*w_i;
                double vi=buf[2*od]*w_i + buf[2*od+1]*w_r;
                buf[2*ev]=ur+vr; buf[2*ev+1]=ui+vi;
                buf[2*od]=ur-vr; buf[2*od+1]=ui-vi;
                double tmp=w_r*wr-w_i*wi;
                w_i=w_r*wi+w_i*wr; w_r=tmp;
            }
        }
    }

    /* Log magnitude (real cepstrum discards phase) */
    for (size_t k = 0; k < fft_n/2+1; k++) {
        double mag = sqrt(buf[2*k]*buf[2*k] + buf[2*k+1]*buf[2*k+1]);
        buf[2*k] = log(mag + 1e-15);
        buf[2*k+1] = 0.0;
    }
    for (size_t k = 1; k < fft_n/2; k++) {
        buf[2*(fft_n-k)] = buf[2*k];
        buf[2*(fft_n-k)+1] = 0.0;
    }

    /* Inverse FFT */
    j = 0;
    for (size_t i = 1; i < fft_n; i++) {
        size_t bit = fft_n >> 1;
        while (j & bit) { j ^= bit; bit >>= 1; }
        j ^= bit;
        if (i < j) {
            double tr=buf[2*i], ti=buf[2*i+1];
            buf[2*i]=buf[2*j]; buf[2*i+1]=buf[2*j+1];
            buf[2*j]=tr; buf[2*j+1]=ti;
        }
    }
    for (size_t len = 2; len <= fft_n; len <<= 1) {
        double ang = -2.0*M_PI/len, wr=cos(ang), wi=sin(ang);
        for (size_t i=0; i<fft_n; i+=len) {
            double w_r=1, w_i=0;
            for (size_t k=0; k<len/2; k++) {
                size_t ev=i+k, od=ev+len/2;
                double ur=buf[2*ev], ui=buf[2*ev+1];
                double vr=buf[2*od]*w_r - buf[2*od+1]*w_i;
                double vi=buf[2*od]*w_i + buf[2*od+1]*w_r;
                buf[2*ev]=ur+vr; buf[2*ev+1]=ui+vi;
                buf[2*od]=ur-vr; buf[2*od+1]=ui-vi;
                double tmp=w_r*wr-w_i*wi;
                w_i=w_r*wi+w_i*wr; w_r=tmp;
            }
        }
    }
    for (size_t i = 0; i < fft_n; i++) buf[2*i] /= (double)fft_n;

    /* Extract cepstral coefficients */
    size_t nc = (num_cep < fft_n) ? num_cep : fft_n;
    for (size_t i = 0; i < nc; i++) cepstrum[i] = buf[2*i];

    free(buf);
    return 0;
}

/* Complex cepstrum: preserves phase information.
 * c[n] = IFFT(log(FFT(x))) where log is complex log.
 * Requires phase unwrapping. */
int cepstrum_complex(const double *signal, size_t N, double *cepstrum,
                     size_t num_cep) {
    if (!signal || !cepstrum || N == 0 || num_cep == 0) return -1;

    size_t fft_n = 1;
    while (fft_n < N * 2) fft_n <<= 1;

    double *buf = (double*)calloc(2 * fft_n, sizeof(double));
    if (!buf) return -1;

    for (size_t i = 0; i < N; i++) buf[2*i] = signal[i];

    /* Forward FFT (same as above, abbreviated) */
    size_t j = 0;
    for (size_t i = 1; i < fft_n; i++) {
        size_t bit = fft_n >> 1;
        while (j & bit) { j ^= bit; bit >>= 1; }
        j ^= bit;
        if (i < j) {
            double t = buf[2*i]; buf[2*i]=buf[2*j]; buf[2*j]=t;
            t = buf[2*i+1]; buf[2*i+1]=buf[2*j+1]; buf[2*j+1]=t;
        }
    }
    for (size_t len = 2; len <= fft_n; len <<= 1) {
        double a = 2.0*M_PI/len, wr=cos(a), wi=sin(a);
        for (size_t i=0; i<fft_n; i+=len) {
            double w_r=1, w_i=0;
            for (size_t k=0; k<len/2; k++) {
                size_t e=i+k, o=e+len/2;
                double ur=buf[2*e], ui=buf[2*e+1];
                double vr=buf[2*o]*w_r - buf[2*o+1]*w_i;
                double vi=buf[2*o]*w_i + buf[2*o+1]*w_r;
                buf[2*e]=ur+vr; buf[2*e+1]=ui+vi;
                buf[2*o]=ur-vr; buf[2*o+1]=ui-vi;
                double tmp=w_r*wr-w_i*wi; w_i=w_r*wi+w_i*wr; w_r=tmp;
            }
        }
    }

    /* Complex log: log|X| + j*unwrap(angle(X)) */
    double *phase = (double*)malloc((fft_n/2+1) * sizeof(double));
    if (!phase) { free(buf); return -1; }

    for (size_t k = 0; k < fft_n/2+1; k++) {
        double re = buf[2*k], im = buf[2*k+1];
        double mag = sqrt(re*re + im*im);
        phase[k] = atan2(im, re);
        buf[2*k] = log(mag + 1e-15);
        buf[2*k+1] = phase[k];
    }
    /* Phase unwrapping */
    for (size_t k = 1; k < fft_n/2+1; k++) {
        double dp = phase[k] - phase[k-1];
        while (dp > M_PI) { phase[k] -= 2.0*M_PI; dp -= 2.0*M_PI; }
        while (dp < -M_PI) { phase[k] += 2.0*M_PI; dp += 2.0*M_PI; }
        buf[2*k+1] = phase[k];
    }
    for (size_t k = 1; k < fft_n/2; k++) {
        buf[2*(fft_n-k)] = buf[2*k];
        buf[2*(fft_n-k)+1] = -buf[2*k+1];
    }

    /* Inverse FFT */
    j = 0;
    for (size_t i = 1; i < fft_n; i++) {
        size_t bit = fft_n >> 1;
        while (j & bit) { j ^= bit; bit >>= 1; }
        j ^= bit;
        if (i < j) {
            double t = buf[2*i]; buf[2*i]=buf[2*j]; buf[2*j]=t;
            t = buf[2*i+1]; buf[2*i+1]=buf[2*j+1]; buf[2*j+1]=t;
        }
    }
    for (size_t len = 2; len <= fft_n; len <<= 1) {
        double a = -2.0*M_PI/len, wr=cos(a), wi=sin(a);
        for (size_t i=0; i<fft_n; i+=len) {
            double w_r=1, w_i=0;
            for (size_t k=0; k<len/2; k++) {
                size_t e=i+k, o=e+len/2;
                double ur=buf[2*e], ui=buf[2*e+1];
                double vr=buf[2*o]*w_r - buf[2*o+1]*w_i;
                double vi=buf[2*o]*w_i + buf[2*o+1]*w_r;
                buf[2*e]=ur+vr; buf[2*e+1]=ui+vi;
                buf[2*o]=ur-vr; buf[2*o+1]=ui-vi;
                double tmp=w_r*wr-w_i*wi; w_i=w_r*wi+w_i*wr; w_r=tmp;
            }
        }
    }
    size_t nc = (num_cep < fft_n) ? num_cep : fft_n;
    for (size_t i = 0; i < nc; i++) cepstrum[i] = buf[2*i] / (double)fft_n;

    free(phase); free(buf);
    return 0;
}

/* LPCC: LPC-derived cepstral coefficients.
 * Recursion: c[0] = log(G)
 *            c[m] = a_m + (1/m)*sum_{k=1}^{m-1} k*c[k]*a_{m-k}
 * where a_k are LPC coefficients and G is the gain. */
int cepstrum_from_lpc(const double *lpc_coeffs, size_t order, double gain,
                      double *lpcc, size_t num_cep) {
    if (!lpc_coeffs || !lpcc || order == 0) return -1;

    lpcc[0] = (gain > 0.0) ? log(gain) : 0.0;
    size_t nc = (num_cep < order) ? num_cep : order;

    for (size_t m = 1; m <= nc; m++) {
        double sum = (m <= order) ? lpc_coeffs[m] : 0.0;
        for (size_t k = 1; k < m && k <= order; k++)
            sum += (double)k * lpcc[k] * lpc_coeffs[m-k] / (double)m;
        lpcc[m] = sum;
    }
    return 0;
}

/* Liftering: c[n] *= w[n] where w[n] = 1 + (L/2)*sin(pi*n/L)
 * for n <= L (low-time liftering for spectral smoothing). */
void cepstrum_lifter(double *cepstrum, size_t N, size_t lifter_order) {
    if (!cepstrum || lifter_order == 0) return;
    for (size_t n = 0; n < N && n <= lifter_order; n++)
        cepstrum[n] *= (1.0 + (double)lifter_order/2.0 * sin(M_PI*n/lifter_order));
}

/* Pitch from cepstrum: find peak in cepstrum at expected quefrency range */
int cepstrum_pitch_from_cepstrum(const double *cepstrum, size_t N,
                                  double *f0, double sample_rate) {
    if (!cepstrum || !f0 || N < 2 || sample_rate <= 0) return -1;

    /* Search quefrency range: 2ms (=500Hz max) to 20ms (=50Hz min) */
    size_t q_min = (size_t)(sample_rate / 500.0);
    size_t q_max = (size_t)(sample_rate / 50.0);
    if (q_min < 1) q_min = 1;
    if (q_max >= N) q_max = N - 1;

    double best = -1e30;
    size_t best_q = 0;
    for (size_t q = q_min; q <= q_max; q++) {
        if (cepstrum[q] > best) { best = cepstrum[q]; best_q = q; }
    }

    if (best_q > 0 && best > 0.0) {
        *f0 = sample_rate / (double)best_q;
        return 0;
    }
    *f0 = 0.0;
    return -1;
}

/* Cepstral distance: Euclidean distance between two cepstral vectors.
 * Commonly used in speech recognition to compare MFCC feature vectors. */
double cepstral_distance(const double *c1, const double *c2, size_t N) {
    if (!c1 || !c2) return 1e30;
    double sum = 0.0;
    for (size_t i = 0; i < N; i++) {
        double d = c1[i] - c2[i];
        sum += d * d;
    }
    return sqrt(sum);
}
