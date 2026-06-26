/*
 * @file    parametric.h
 * @brief   Parametric (model-based) spectrum estimation API.
 *
 * AR(p): x[n] = -sum a[k]x[n-k] + e[n], e[n]~WN(0,sigma^2)
 * P_AR(w) = sigma^2 / |1 + sum a[k]exp(-jwk)|^2
 *
 * MA(q): x[n] = e[n] + sum b[k]e[n-k]
 * P_MA(w) = sigma^2 * |1 + sum b[k]exp(-jwk)|^2
 *
 * ARMA(p,q): x[n] = -sum a[k]x[n-k] + e[n] + sum b[k]e[n-k]
 * P_ARMA(w) = sigma^2 * |B(exp(jw))|^2 / |A(exp(jw))|^2
 *
 * Knowledge: L1(AR/MA/ARMA), L3(Toeplitz/Z-transform),
 *            L4(Yule-Walker equations), L5(Levinson-Durbin O(p^2), Burg)
 */
#ifndef PARAMETRIC_H
#define PARAMETRIC_H
#include "spectrum_types.h"

/* Levinson-Durbin recursion: solves Toeplitz system R*a=-r in O(p^2).
 * acf[0..order] - autocorrelation sequence (must have acf[0] > 0)
 * ar_coeffs[order] - output AR coefficients a[1..p]
 * noise_var - output white noise variance
 * reflection[order] - output PARCOR/reflection coefficients (or NULL) */
int sp_levinson_durbin(const sp_real_t *acf, size_t order, sp_real_t *ar_coeffs, sp_real_t *noise_var, sp_real_t *reflection);

/* Yule-Walker AR estimation (autocorrelation method).
 * Biased ACF estimate (1/N normalization) guarantees positive definite matrix. */
int sp_ar_yule_walker(const sp_vector_t *x, size_t order, sp_real_t *ar_coeffs, sp_real_t *noise_var);

/* Burg AR estimation (maximum entropy method).
 * Minimizes forward+backward prediction errors, guarantees stable filter.
 * Uses lattice structure, O(N*p) complexity. */
int sp_ar_burg(const sp_vector_t *x, size_t order, sp_real_t *ar_coeffs, sp_real_t *noise_var);

/* Covariance method (least-squares, no data windowing).
 * Minimizes forward prediction error, may produce unstable filter. */
int sp_ar_covariance(const sp_vector_t *x, size_t order, sp_real_t *ar_coeffs, sp_real_t *noise_var);

/* Modified covariance (forward-backward least-squares).
 * More accurate than covariance, may still produce unstable filter. */
int sp_ar_modified_covariance(const sp_vector_t *x, size_t order, sp_real_t *ar_coeffs, sp_real_t *noise_var);

/* Compute AR spectrum: P(w) = sigma^2 / |A(exp(jw))|^2 */
int sp_ar_spectrum(const sp_real_t *ar_coeffs, size_t order, sp_real_t noise_var, size_t nfft, sp_psd_t *psd);

/* MA estimation via Durbin method (approximate MA as high-order AR). */
int sp_ma_estimate_durbin(const sp_vector_t *x, size_t ar_order, size_t ma_order, sp_real_t *ma_coeffs, sp_real_t *noise_var);

/* Compute MA spectrum: P(w) = sigma^2 * |B(exp(jw))|^2 */
int sp_ma_spectrum(const sp_real_t *ma_coeffs, size_t order, sp_real_t noise_var, size_t nfft, sp_psd_t *psd);

/* Model order selection criteria.
 * AIC (Akaike 1974): minimizes expected KL divergence
 * BIC (Schwarz 1978): consistent estimator as N->inf
 * FPE (Akaike 1969): Final Prediction Error */
double sp_aic(const sp_vector_t *x, size_t order);
double sp_bic(const sp_vector_t *x, size_t order);
#endif /* PARAMETRIC_H */
