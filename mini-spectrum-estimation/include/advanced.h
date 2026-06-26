/*
 * @file    advanced.h
 * @brief   Advanced spectrum estimation algorithms API.
 *
 * Chirp Z-Transform (CZT), Zoom FFT, Hilbert transform,
 * analytic signal, instantaneous frequency, Wigner-Ville distribution,
 * frequency reassignment, envelope detection, harmonic product spectrum.
 *
 * Knowledge: L3(Z-transform, Hilbert), L5(CZT, Zoom FFT, WVD),
 *            L7(pitch detection, envelope), L8(time-frequency)
 */
#ifndef ADVANCED_H
#define ADVANCED_H
#include "spectrum_types.h"

int sp_chirp_ztransform(const sp_vector_t *x, sp_complex_t A, sp_complex_t W,
                        size_t M, sp_cvector_t *result);
int sp_zoom_fft(const sp_vector_t *x, sp_real_t f_center, sp_real_t bandwidth,
                size_t nfft, sp_psd_t *result);
int sp_hilbert_transform(const sp_vector_t *x, sp_cvector_t *analytic);
int sp_instantaneous_frequency(const sp_vector_t *x, sp_real_t *inst_freq);
int sp_wigner_ville(const sp_vector_t *x, sp_real_t **wvd,
                    size_t *num_time, size_t *num_freq);
int sp_reassign_spectrogram(sp_real_t *spectrogram, size_t nframes,
                            size_t nbins, sp_real_t *time_axis,
                            sp_real_t *freq_axis);
int sp_envelope_detect(const sp_vector_t *x, sp_real_t *envelope);
int sp_harmonic_product_spectrum(const sp_real_t *psd, size_t nfft,
                                 size_t n_harmonics, sp_real_t *hps);
#endif
