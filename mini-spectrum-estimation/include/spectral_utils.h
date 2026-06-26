/*
 * @file    spectral_utils.h
 * @brief   Spectral analysis utility functions API.
 *
 * Peak detection, quadratic interpolation, spectral smoothing,
 * DC removal, normalization, resolution analysis, window design,
 * cosine tapering, zero padding, frequency axis, aliasing tools.
 *
 * Knowledge: L2(resolution, aliasing), L5(peak detection),
 *            L7(spectral feature extraction)
 */
#ifndef SPECTRAL_UTILS_H
#define SPECTRAL_UTILS_H
#include "spectrum_types.h"

int sp_find_peaks(const sp_real_t *psd, size_t nbins, size_t K,
                  sp_real_t *peak_freqs, sp_real_t *peak_amps, size_t *n_peaks);
sp_real_t sp_interpolate_peak(const sp_real_t *psd, size_t k);
int sp_spectral_smooth(const sp_real_t *psd, size_t nbins, size_t half_window, sp_real_t *smoothed);
int sp_remove_dc(sp_real_t *x, size_t N);
int sp_normalize(sp_real_t *x, size_t N);
int sp_normalize_psd(sp_psd_t *psd);

sp_real_t sp_rayleigh_resolution(sp_real_t fs, size_t N);
sp_real_t sp_window_resolution(int win_type, sp_real_t fs, size_t N);
sp_real_t sp_coherent_gain_correction(const sp_real_t *window, size_t N);
sp_real_t sp_enbw(const sp_real_t *window, size_t N);
sp_real_t sp_kaiser_beta(sp_real_t sidelobe_db);
size_t sp_kaiser_length(sp_real_t transition_width, sp_real_t sidelobe_db);

int sp_cosine_taper(sp_real_t *x, size_t N, sp_real_t taper_fraction);
int sp_zero_pad(const sp_real_t *x, size_t N, sp_real_t *padded, size_t new_N);
int sp_frequency_axis(sp_real_t *freq, size_t nfft, sp_real_t fs);

int sp_nyquist_check(sp_real_t max_freq, sp_real_t fs);
sp_real_t sp_aliased_freq(sp_real_t f, sp_real_t fs);
#endif
