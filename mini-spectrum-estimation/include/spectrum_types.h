/*
 * @file    spectrum_types.h
 * @brief   Core data types for the spectrum estimation library.
 *
 * Defines fundamental types: real/complex scalars, vectors, matrices,
 * Toeplitz matrices, PSD estimates, window descriptors, estimator configs.
 *
 * Knowledge Coverage:
 *   L1 (Definitions): PSD, periodogram, ACF, AR model, eigen decomposition,
 *       spectral resolution, window function parameters.
 *   L2 (Core Concepts): Stationarity, spectral leakage, windowing trade-off,
 *       bias-variance-resolution trade-off, subspace concepts.
 *   L3 (Math Structures): Toeplitz/Hermitian matrices, Z-transform,
 *       Fourier basis, eigenvalue decomposition.
 *
 * Course Mapping:
 *   MIT 6.003 - Complex numbers, matrix structures
 *   Stanford EE102A - Spectral representation
 *   Berkeley EE123 - DSP data structures
 *   Illinois ECE 310 - Discrete-time signal representations
 *   TU Munich - Signal processing fundamentals
 *   ETH Zurich - Statistical signal processing types
 *
 * References:
 *   Oppenheim & Schafer (2010) Discrete-Time Signal Processing, 3rd ed.
 *   Stoica & Moses (2005) Spectral Analysis of Signals
 *   Kay (1988) Modern Spectral Estimation: Theory and Application
 *   Hayes (1996) Statistical Digital Signal Processing and Modeling
 *   Harris (1978) On the Use of Windows for Harmonic Analysis, Proc. IEEE 66:51-83
 */

#ifndef SPECTRUM_TYPES_H
#define SPECTRUM_TYPES_H

#include <stddef.h>
#include <stdint.h>
#include <complex.h>

/* === Fundamental Scalar Types ===
 * sp_real_t:  double-precision real (64-bit IEEE 754)
 * sp_complex_t: double-precision complex (C99 _Complex double)
 * These types ensure consistent precision across all algorithms.
 * The complex type uses native C99 for SIMD compatibility with FFTW/BLAS.
 */
typedef double sp_real_t;
typedef double _Complex sp_complex_t;

/* === Vector Types === */
typedef struct { sp_real_t *data; size_t length; } sp_vector_t;
typedef struct { sp_complex_t *data; size_t length; } sp_cvector_t;

/* === Matrix Types === */
typedef struct { sp_real_t *data; size_t rows, cols; } sp_matrix_t;
typedef struct { sp_complex_t *data; size_t rows, cols; } sp_cmatrix_t;

/* Toeplitz matrix: constant along diagonals, defined by first row. */
typedef struct { sp_real_t *row, *col; size_t n; } sp_toeplitz_t;

/* === Power Spectral Density (PSD) ===
 * P(w) = lim_{M->inf} E[|X_M(w)|^2 / M]
 * X_M(w) = sum_{n=0}^{M-1} x[n] exp(-j w n) is the DTFT.
 * Wiener-Khinchin theorem: PSD and ACF form a Fourier pair.
 */
typedef struct {
    sp_real_t *psd, *freq;
    size_t num_bins;
    sp_real_t fs, resolution, total_power;
} sp_psd_t;

/* === Periodogram Configs === */
typedef struct { size_t nfft; int use_window, window_type, remove_mean, use_log; sp_cvector_t window; } sp_periodogram_config_t;
typedef struct { size_t segment_len, nfft; double overlap; int window_type, remove_mean, use_log; } sp_welch_config_t;
typedef struct { size_t num_segments, nfft; int window_type, remove_mean, use_log; } sp_bartlett_config_t;
typedef struct { size_t max_lag; int lag_window_type; size_t nfft; int use_log; } sp_bt_config_t;

/* === AR Model ===
 * AR(p): x[n] = -sum_{k=1}^{p} a[k] x[n-k] + e[n], e[n]~WN(0,sigma^2)
 * Yule-Walker: R_p * a = -r_p (Toeplitz system, O(p^2) via Levinson-Durbin)
 */
typedef struct { sp_real_t *coeffs, noise_var, *reflection; size_t order; double aic, bic; } sp_ar_model_t;
typedef enum { SP_AR_YULE_WALKER=0, SP_AR_BURG=1, SP_AR_COVARIANCE=2, SP_AR_MOD_COV=3, SP_AR_LEVINSON=4 } sp_ar_method_t;
typedef struct { size_t order; sp_ar_method_t method; size_t max_lag; int use_biased_acf; } sp_ar_config_t;

/* === MA/ARMA Models === */
typedef struct { sp_real_t *coeffs, noise_var; size_t order; } sp_ma_model_t;
typedef struct { sp_real_t *ar_coeffs, *ma_coeffs, noise_var; size_t ar_order, ma_order; } sp_arma_model_t;

/* === Subspace Method Configs === */
typedef struct { size_t signal_dim, subspace_dim, nfft; int use_log; sp_real_t freq_min, freq_max; size_t num_freqs; } sp_music_config_t;
typedef struct { size_t signal_dim, subspace_dim; int use_tls; } sp_esprit_config_t;
typedef struct { size_t filter_order, nfft; int use_log; sp_real_t diagonal_loading; } sp_minvar_config_t;

/* === Window Types === */
typedef enum {
    SP_WIN_RECTANGULAR=0, SP_WIN_HANN=1, SP_WIN_HAMMING=2, SP_WIN_BLACKMAN=3,
    SP_WIN_BLACKMAN_HARRIS=4, SP_WIN_NUTTALL=5, SP_WIN_FLATTOP=6, SP_WIN_KAISER=7,
    SP_WIN_DOLPH_CHEBYSHEV=8, SP_WIN_BARTLETT=9, SP_WIN_PARZEN=10,
    SP_WIN_GAUSSIAN=11, SP_WIN_TUKEY=12, SP_WIN_NONE=13
} sp_window_type_t;

typedef struct {
    sp_real_t *coeff; size_t length; sp_window_type_t type;
    sp_real_t main_lobe_3db, main_lobe_6db, peak_sidelobe, sidelobe_rolloff;
    sp_real_t coherent_gain, noise_bandwidth, processing_loss;
    sp_real_t scalloping_loss, worst_case_processing_loss;
} sp_window_t;

/* === ACF / Criteria === */
typedef enum { SP_ACF_BIASED=0, SP_ACF_UNBIASED=1, SP_ACF_FFT=2 } sp_acf_method_t;
typedef enum { SP_CRITERION_AIC=0, SP_CRITERION_BIC=1, SP_CRITERION_FPE=2, SP_CRITERION_CAT=3, SP_CRITERION_MDL=4 } sp_criterion_t;

/* === Detection Result === */
typedef struct { double statistic, threshold, pfa; int num_detected; sp_real_t *frequencies; size_t max_signals; } sp_detection_result_t;

/* === Time-Varying Spectrum (L8) === */
typedef struct { sp_real_t **data; size_t num_time_bins, num_freq_bins; sp_real_t fs, time_resolution, freq_resolution, time_start; int use_log; } sp_spectrogram_t;
typedef struct { size_t num_tapers, nw, nfft; sp_cvector_t *tapers; int adaptive, use_log; } sp_multitaper_config_t;

#endif /* SPECTRUM_TYPES_H */
