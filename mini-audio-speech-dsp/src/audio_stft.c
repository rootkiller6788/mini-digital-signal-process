/**
 * @file audio_stft.c
 * @brief STFT: analysis, synthesis, Griffin-Lim phase reconstruction.
 * Reference: Allen & Rabiner (1977), Griffin & Lim (1984)
 * Knowledge: L3 (FFT), L5 (STFT OLA), L6 (Griffin-Lim)
 */
#include "audio_stft.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* Radix-2 DIT FFT (Cooley-Tukey, 1965). In-place, interleaved real/imag.
 * Complexity: O(N log N) */
static void fft_radix2(double *data, size_t N, int inverse) {
    size_t j = 0;
    for (size_t i = 1; i < N; i++) {
        size_t bit = N >> 1;
        while (j & bit) { j ^= bit; bit >>= 1; }
        j ^= bit;
        if (i < j) {
            double tr = data[2*i], ti = data[2*i+1];
            data[2*i] = data[2*j]; data[2*i+1] = data[2*j+1];
            data[2*j] = tr; data[2*j+1] = ti;
        }
    }
    for (size_t len = 2; len <= N; len <<= 1) {
        double ang = 2.0 * M_PI / (double)len;
        if (inverse) ang = -ang;
        double wr = cos(ang), wi = sin(ang);
        for (size_t i = 0; i < N; i += len) {
            double w_r = 1.0, w_i = 0.0;
            for (size_t k = 0; k < len/2; k++) {
                size_t ev = i + k, od = ev + len/2;
                double u_r = data[2*ev], u_i = data[2*ev+1];
                double v_r = data[2*od]*w_r - data[2*od+1]*w_i;
                double v_i = data[2*od]*w_i + data[2*od+1]*w_r;
                data[2*ev] = u_r + v_r; data[2*ev+1] = u_i + v_i;
                data[2*od] = u_r - v_r; data[2*od+1] = u_i - v_i;
                double tmp = w_r*wr - w_i*wi;
                w_i = w_r*wi + w_i*wr; w_r = tmp;
            }
        }
    }
    if (inverse) {
        for (size_t i = 0; i < N; i++) {
            data[2*i] /= (double)N;
            data[2*i+1] /= (double)N;
        }
    }
}

stft_config_t stft_config_init(size_t frame_size, size_t hop_size, window_type_t win_type) {
    stft_config_t cfg; memset(&cfg, 0, sizeof(cfg));
    size_t fft_size = 1;
    while (fft_size < frame_size) fft_size <<= 1;
    if (fft_size < 64) fft_size = 64;
    cfg.frame_size = frame_size; cfg.fft_size = fft_size;
    cfg.hop_size = hop_size > 0 ? hop_size : frame_size/2;
    cfg.window_type = win_type;
    cfg.window = (double*)calloc(fft_size, sizeof(double));
    if (cfg.window) audio_window_generate(win_type, frame_size, cfg.window, NULL);
    return cfg;
}

void stft_config_free(stft_config_t *cfg) {
    if (cfg) { free(cfg->window); cfg->window = NULL; }
}

size_t stft_num_frames(size_t signal_length, size_t frame_size, size_t hop_size) {
    if (frame_size == 0 || hop_size == 0 || signal_length < frame_size) return 0;
    return (signal_length - frame_size) / hop_size + 1;
}

stft_spectrogram_t* stft_spectrogram_alloc(size_t num_frames, size_t num_bins,
    size_t fft_size, size_t hop_size, uint32_t sample_rate) {
    stft_spectrogram_t *spec = (stft_spectrogram_t*)calloc(1, sizeof(*spec));
    if (!spec) return NULL;
    spec->num_frames = num_frames; spec->num_bins = num_bins;
    spec->fft_size = fft_size; spec->hop_size = hop_size;
    spec->sample_rate = sample_rate;
    spec->magnitude = (double*)calloc(num_frames * num_bins, sizeof(double));
    spec->phase = (double*)calloc(num_frames * num_bins, sizeof(double));
    if (!spec->magnitude || !spec->phase) { stft_spectrogram_free(spec); return NULL; }
    return spec;
}

void stft_spectrogram_free(stft_spectrogram_t *spec) {
    if (spec) { free(spec->magnitude); free(spec->phase); free(spec); }
}

int stft_analyze(const double *signal, size_t signal_len,
    const stft_config_t *cfg, stft_spectrogram_t *spec) {
    if (!signal || !cfg || !spec || !cfg->window) return -1;
    size_t N = cfg->fft_size, M = cfg->frame_size, hop = cfg->hop_size;
    size_t nb = N/2+1;
    double *fb = (double*)calloc(2*N, sizeof(double));
    if (!fb) return -1;
    for (size_t f = 0; f < spec->num_frames; f++) {
        size_t start = f * hop;
        memset(fb, 0, 2*N*sizeof(double));
        for (size_t n = 0; n < M && start+n < signal_len; n++)
            fb[2*n] = signal[start+n] * cfg->window[n];
        fft_radix2(fb, N, 0);
        for (size_t k = 0; k < nb; k++) {
            double re = fb[2*k], im = fb[2*k+1];
            size_t idx = f*nb + k;
            spec->magnitude[idx] = sqrt(re*re + im*im);
            spec->phase[idx] = atan2(im, re);
        }
    }
    free(fb); return 0;
}

int stft_synthesize(const stft_spectrogram_t *spec, const stft_config_t *cfg,
    double *signal, size_t *signal_len) {
    if (!spec || !cfg || !signal || !signal_len || !cfg->window) return -1;
    size_t N = cfg->fft_size, M = cfg->frame_size, hop = cfg->hop_size;
    size_t out_len = (spec->num_frames - 1)*hop + M;
    if (*signal_len < out_len) return -1;
    double *synth = (double*)calloc(M, sizeof(double));
    double *ola = (double*)calloc(out_len, sizeof(double));
    double *fb = (double*)calloc(2*N, sizeof(double));
    if (!synth || !ola || !fb) { free(synth); free(ola); free(fb); return -1; }
    memcpy(synth, cfg->window, M*sizeof(double));
    memset(signal, 0, out_len*sizeof(double));
    for (size_t f = 0; f < spec->num_frames; f++) {
        memset(fb, 0, 2*N*sizeof(double));
        for (size_t k = 0; k < spec->num_bins; k++) {
            size_t idx = f*spec->num_bins+k;
            double mag = spec->magnitude[idx], ph = spec->phase[idx];
            fb[2*k] = mag*cos(ph); fb[2*k+1] = mag*sin(ph);
            if (k > 0 && k < spec->num_bins-1) {
                fb[2*(N-k)] = fb[2*k]; fb[2*(N-k)+1] = -fb[2*k+1];
            }
        }
        fft_radix2(fb, N, 1);
        size_t start = f*hop;
        for (size_t n = 0; n < M && start+n < out_len; n++) {
            signal[start+n] += fb[2*n]*synth[n];
            ola[start+n] += synth[n]*cfg->window[n];
        }
    }
    for (size_t i = 0; i < out_len; i++)
        signal[i] = (ola[i] > 1e-10) ? signal[i]/ola[i] : 0.0;
    *signal_len = out_len;
    free(synth); free(ola); free(fb); return 0;
}

int stft_griffin_lim(stft_spectrogram_t *spec, const stft_config_t *cfg, int num_iterations) {
    if (!spec || !cfg || num_iterations < 1) return -1;
    size_t N = cfg->fft_size, M = cfg->frame_size, hop = cfg->hop_size;
    size_t nb = spec->num_bins, nf = spec->num_frames;
    size_t out_len = (nf-1)*hop + M;
    uint32_t seed = 12345;
    for (size_t i = 0; i < nf*nb; i++) {
        seed = seed*1103515245 + 12345;
        spec->phase[i] = ((double)(seed&0x7FFFFFFF)/1073741824.0 - 1.0)*M_PI;
    }
    double *signal = (double*)calloc(out_len, sizeof(double));
    stft_spectrogram_t *tmp = stft_spectrogram_alloc(nf, nb, N, hop, spec->sample_rate);
    if (!signal || !tmp) { free(signal); stft_spectrogram_free(tmp); return -1; }
    for (int iter = 0; iter < num_iterations; iter++) {
        size_t len = out_len;
        stft_synthesize(spec, cfg, signal, &len);
        stft_analyze(signal, out_len, cfg, tmp);
        for (size_t i = 0; i < nf*nb; i++) spec->phase[i] = tmp->phase[i];
    }
    stft_spectrogram_free(tmp); free(signal);
    return 0;
}
