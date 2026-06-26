/*
 * @file    spectrogram.h
 * @brief   Short-Time Fourier Transform (STFT) spectrogram API.
 *
 * The STFT decomposes a signal into time-frequency representation:
 *   S(t,f) = |sum_m x[m] w[t-m] exp(-j*2*pi*f*m)|^2
 *
 * where w[t] is the analysis window sliding over time.
 *
 * Knowledge: L3(STFT), L5(FFT-based spectrogram), L8(time-frequency)
 * References: Allen & Rabiner (1977) Proc. IEEE 65:1558-1564
 */
#ifndef SPECTROGRAM_H
#define SPECTROGRAM_H
#include "spectrum_types.h"

int sp_spectrogram(const sp_vector_t *x, size_t window_len, size_t hop_len,
                   size_t nfft, sp_real_t **spectrogram,
                   size_t *num_frames, size_t *num_bins);
void sp_spectrogram_free(sp_real_t *spectrogram);
void sp_spectrogram_axes(size_t N, sp_real_t fs, size_t window_len,
                         size_t hop_len, size_t nfft,
                         sp_real_t *time_axis, sp_real_t *freq_axis,
                         size_t num_frames);
#endif
