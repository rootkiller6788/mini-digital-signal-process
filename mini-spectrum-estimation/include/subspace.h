/*
 * @file    subspace.h
 * @brief   Subspace / eigen-based spectrum estimation API.
 *
 * MUSIC (Schmidt 1986): super-resolution via signal/noise subspace orthogonality.
 * ESPRIT (Roy & Kailath 1989): closed-form via rotational invariance.
 * MinVar/Capon (1969): data-adaptive bandpass filter approach.
 * Pisarenko (1973): harmonic decomposition via eigenfilter.
 *
 * Knowledge: L1(eigenvalue/eigenvector), L2(signal subspace),
 *            L3(eigendecomposition), L5(MUSIC/ESPRIT/MinVar),
 *            L8(super-resolution methods)
 */
#ifndef SUBSPACE_H
#define SUBSPACE_H
#include "spectrum_types.h"

/* Jacobi eigenvalue decomposition of real symmetric matrix.
 * A = V * diag(eigenvalues) * V^T
 * eigenvalues sorted descending. Complexity: O(n^3) with ~6n^3 rotations. */
int sp_eigendecompose_symmetric(sp_real_t **A, size_t n, sp_real_t *eigenvalues, sp_real_t **eigenvectors);

/* MUSIC pseudospectrum: P_MUSIC(w) = 1/sum|e^H(w)v_k|^2 for noise eigenvectors.
 * signal_dim - number of sinusoids (p)
 * subspace_dim - autocorrelation matrix size (M)
 * Overcomes Rayleigh resolution limit of classical methods. */
int sp_music_spectrum(const sp_vector_t *x, size_t signal_dim, size_t subspace_dim, size_t nfft, int use_log, sp_psd_t *result);

/* ESPRIT frequency estimation (LS variant).
 * Returns closed-form frequency estimates without spectral search.
 * O(M^3) vs MUSIC's O(M^3+N_grid*M^2). */
int sp_esprit_frequencies(const sp_vector_t *x, size_t signal_dim, size_t subspace_dim, sp_real_t *freqs);

/* Minimum Variance (Capon) spectrum: P_MV(w) = 1/[e^H(w)R^{-1}e(w)].
 * diag_load - diagonal loading for ill-conditioned R (0.0 = no loading). */
int sp_minvar_spectrum(const sp_vector_t *x, size_t filter_order, size_t nfft, sp_real_t diag_load, int use_log, sp_psd_t *result);

/* Pisarenko harmonic decomposition.
 * n_signals - number of sinusoids to estimate.
 * Uses eigenvector of minimum eigenvalue as polynomial coefficients. */
int sp_pisarenko_estimate(const sp_vector_t *x, size_t n_signals, sp_real_t *freqs);

/* MDL-based source number estimation.
 * Estimates number of signals present in the data. */
int sp_source_number_estimate(const sp_vector_t *x, size_t max_sources, size_t *n_sources);

/* Detect sinusoids in noise using subspace methods + MDL. */
int sp_detect_sinusoids(const sp_vector_t *x, sp_real_t pfa, size_t max_signals, sp_real_t *detected_freqs, int *num_detected);

/* Gaussian elimination for linear system solve. */
int sp_solve_linear(sp_real_t **A, const sp_real_t *b, sp_real_t *x, size_t n);
#endif /* SUBSPACE_H */
