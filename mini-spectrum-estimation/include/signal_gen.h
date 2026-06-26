/*
 * @file    signal_gen.h
 * @brief   Signal generation API for testing spectrum estimation.
 *
 * Generates: sinusoids, multitone, linear/exponential chirps,
 * Gaussian/uniform noise, AR processes, square/sawtooth/triangle waves,
 * impulse train, damped sinusoid, FM/AM signals, convolution,
 * upsampling/downsampling.
 *
 * Knowledge: L1(signal types), L5(signal synthesis),
 *            L6(test signals for spectral analysis)
 */
#ifndef SIGNAL_GEN_H
#define SIGNAL_GEN_H
#include "spectrum_types.h"

/* Tonal signals */
int sp_sinusoid(sp_real_t *x, size_t N, sp_real_t freq, sp_real_t amp, sp_real_t phase);
int sp_multitone(sp_real_t *x, size_t N, const sp_real_t *freqs, const sp_real_t *amps, const sp_real_t *phases, size_t K);

/* Chirp signals */
int sp_linear_chirp(sp_real_t *x, size_t N, sp_real_t f0, sp_real_t f1, sp_real_t amp);
int sp_exponential_chirp(sp_real_t *x, size_t N, sp_real_t f0, sp_real_t f1, sp_real_t amp);

/* Noise signals */
int sp_gaussian_noise(sp_real_t *x, size_t N, sp_real_t sigma, unsigned int seed);
int sp_uniform_noise(sp_real_t *x, size_t N, sp_real_t amp, unsigned int seed);

/* Process models */
int sp_ar_process(sp_real_t *x, size_t N, const sp_real_t *ar_coeffs, size_t order, sp_real_t noise_std, unsigned int seed);

/* Waveform signals */
int sp_square_wave(sp_real_t *x, size_t N, sp_real_t freq, sp_real_t amp, sp_real_t duty);
int sp_sawtooth_wave(sp_real_t *x, size_t N, sp_real_t freq, sp_real_t amp);
int sp_triangle_wave(sp_real_t *x, size_t N, sp_real_t freq, sp_real_t amp);
int sp_impulse_train(sp_real_t *x, size_t N, size_t period, sp_real_t amp);

/* Special signals */
int sp_damped_sinusoid(sp_real_t *x, size_t N, sp_real_t freq, sp_real_t amp, sp_real_t alpha);
int sp_fm_signal(sp_real_t *x, size_t N, sp_real_t fc, sp_real_t fm, sp_real_t beta, sp_real_t amp);
int sp_am_signal(sp_real_t *x, size_t N, sp_real_t fc, sp_real_t fm, sp_real_t depth, sp_real_t amp);

/* Signal operations */
int sp_signal_add(const sp_real_t *a, const sp_real_t *b, sp_real_t *c, size_t N);
int sp_convolve(const sp_real_t *x, size_t Nx, const sp_real_t *h, size_t Nh, sp_real_t *y);
int sp_upsample(const sp_real_t *x, size_t N, size_t L, sp_real_t *y);
int sp_downsample(const sp_real_t *x, size_t N, size_t M, sp_real_t *y);
#endif
