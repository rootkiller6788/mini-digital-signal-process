/*
 * @file    utils.h
 * @brief   Utility functions: FFT, windowing, vector/matrix ops, linear algebra.
 *
 * Knowledge: L1(Window), L3(Matrix, Vector, Toeplitz),
 *            L5(FFT, Cholesky, linear solve, I0(x)).
 */
#ifndef UTILS_H
#define UTILS_H
#include "spectrum_types.h"

/* Window functions */
int sp_window_create(sp_window_type_t type, size_t length, sp_window_t *win, double param);
int sp_window_apply(const sp_vector_t *x, const sp_window_t *win, sp_vector_t *y);
int sp_window_compute_metrics(sp_window_t *win);
void sp_window_free(sp_window_t *win);

/* FFT (Cooley-Tukey radix-2, O(N log N)) */
int sp_fft_radix2(sp_cvector_t *x, int inverse);
size_t sp_next_pow2(size_t n);
sp_complex_t sp_dft_bin(const sp_vector_t *x, size_t k, size_t nfft);

/* Correlation */
int sp_autocorrelation(const sp_vector_t *x, sp_real_t *acf, size_t max_lag, int method);
int sp_cross_correlation(const sp_vector_t *x, const sp_vector_t *y, sp_real_t *ccf, size_t max_lag);

/* Linear algebra */
int sp_toeplitz_solve(const sp_toeplitz_t *T, const sp_real_t *b, sp_real_t *x);
int sp_cholesky_decomp(const sp_matrix_t *A, sp_matrix_t *L);
int sp_matrix_inverse(const sp_matrix_t *A, sp_matrix_t *Ainv);
int sp_solve_linear(sp_real_t **A, const sp_real_t *b, sp_real_t *x, size_t n);

/* Vector statistics */
int sp_vector_mean(const sp_vector_t *x, sp_real_t *mean);
int sp_vector_variance(const sp_vector_t *x, sp_real_t *variance);
int sp_vector_subtract_mean(sp_vector_t *x);

/* Bessel I0 (for Kaiser window) */
double sp_bessel_i0(double x);

/* Memory management */
void sp_vector_free(sp_vector_t *v);
void sp_cvector_free(sp_cvector_t *v);
void sp_matrix_free(sp_matrix_t *m);
void sp_cmatrix_free(sp_cmatrix_t *m);
void sp_toeplitz_free(sp_toeplitz_t *t);

#endif
