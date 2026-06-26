/*
 * @file    corr_extra.h
 * @brief   Extended correlation, statistics, and spectral feature API.
 *
 * Functions: PACF, full cross-correlation, SNR estimation, RMS, PAPR,
 * zero-crossing rate, skewness, kurtosis, median filter,
 * spectral entropy, spectral centroid, spectral rolloff.
 *
 * Knowledge: L1(statistical moments), L2(spectral features),
 *            L5(PACF, median filter), L7(audio/speech feature extraction)
 *
 * References:
 *   - Box & Jenkins (1970) Time Series Analysis (PACF)
 *   - Peeters (2004) "A Large Set of Audio Features", IRCAM.
 *   - Tzanetakis & Cook (2002) "Musical Genre Classification", IEEE TASLP.
 */
#ifndef CORR_EXTRA_H
#define CORR_EXTRA_H
#include "spectrum_types.h"

int sp_pacf(const sp_vector_t *x, sp_real_t *pacf, size_t max_lag);
int sp_xcorr_full(const sp_vector_t *x, const sp_vector_t *y, sp_real_t *xcorr, size_t max_lag);
sp_real_t sp_estimate_snr(const sp_vector_t *signal, const sp_vector_t *noise);
sp_real_t sp_rms(const sp_vector_t *x);
sp_real_t sp_papr(const sp_vector_t *x);
sp_real_t sp_zero_crossing_rate(const sp_vector_t *x);
sp_real_t sp_skewness(const sp_vector_t *x);
sp_real_t sp_kurtosis(const sp_vector_t *x);
int sp_median_filter(const sp_vector_t *x, sp_real_t *y, size_t window_size);
sp_real_t sp_spectral_entropy(const sp_real_t *psd, size_t nbins);
sp_real_t sp_spectral_centroid(const sp_real_t *psd, size_t nbins);
sp_real_t sp_spectral_rolloff(const sp_real_t *psd, size_t nbins, sp_real_t percentage);
#endif
