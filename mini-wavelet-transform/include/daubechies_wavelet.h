#ifndef DAUBECHIES_WAVELET_H
#define DAUBECHIES_WAVELET_H

#include "wavelet_common.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L3: Daubechies Wavelet Family
 *
 * Daubechies (1988) constructed compactly supported orthogonal
 * wavelets with arbitrary numbers of vanishing moments.
 *
 * dbN has N vanishing moments, support width 2N-1.
 * The scaling filter h[n] of length 2N satisfies:
 * 1. Sum_n h[n] = sqrt(2)
 * 2. Sum_n h[n]*h[n+2k] = delta_{0,k}  (orthogonality)
 * 3. Sum_n (-1)^n * n^k * h[n] = 0 for k=0..N-1  (vanishing moments)
 *
 * The filter coefficients are computed via spectral factorization
 * of the Lagrange half-band filter:
 *   |m_0(omega)|^2 = (cos(omega/2))^{2N} * P(sin^2(omega/2))
 * where P is a polynomial of degree N-1.
 *
 * Reference:
 * - Daubechies (1988), Comm. Pure Appl. Math. 41:909-996
 * - Daubechies (1992), "Ten Lectures on Wavelets", SIAM, §6.4
 * ========================================================================= */

/* Standard Daubechies filter lengths */
#define DB2_LEN   4
#define DB4_LEN   8
#define DB6_LEN   12
#define DB8_LEN   16
#define DB10_LEN  20

/**
 * @brief L1: Daubechies db2 filter coefficients (4-tap)
 *
 * # 0: (1+sqrt(3))/(4*sqrt(2)) ≈ 0.4829629131445341
 * # 1: (3+sqrt(3))/(4*sqrt(2)) ≈ 0.8365163037378079
 * # 2: (3-sqrt(3))/(4*sqrt(2)) ≈ 0.2241438680420134
 * # 3: (1-sqrt(3))/(4*sqrt(2)) ≈ -0.1294095225512604
 *
 * 2 vanishing moments.
 */
extern const double DB2_DEC_LO[DB2_LEN];

/**
 * @brief L1: Daubechies db4 filter coefficients (8-tap)
 *
 * 4 vanishing moments. These are computed by spectral factorization
 * of the polynomial (1+z^{-1})^{8} * Q(z) where Q is the
 * Daubechies polynomial of degree 3.
 */
extern const double DB4_DEC_LO[DB4_LEN];

/**
 * @brief L1: Daubechies db6 filter coefficients (12-tap)
 *
 * 6 vanishing moments.
 */
extern const double DB6_DEC_LO[DB6_LEN];

/**
 * @brief L1: Daubechies db8 filter coefficients (16-tap)
 *
 * 8 vanishing moments.
 */
extern const double DB8_DEC_LO[DB8_LEN];

/**
 * @brief L1: Daubechies db10 filter coefficients (20-tap)
 *
 * 10 vanishing moments.
 */
extern const double DB10_DEC_LO[DB10_LEN];

/**
 * @brief L3: Symlet sym4 filter coefficients
 *
 * Symlets are the "least asymmetric" Daubechies wavelets.
 * They are obtained by selecting a different set of roots
 * in the spectral factorization to minimize phase.
 */
extern const double SYM4_DEC_LO[DB4_LEN];

/**
 * @brief L3: Symlet sym6 filter coefficients
 */
extern const double SYM6_DEC_LO[DB6_LEN];

/**
 * @brief L3: Symlet sym8 filter coefficients
 */
extern const double SYM8_DEC_LO[DB8_LEN];

/**
 * @brief L3: Coiflet coif6 (12-tap) filter coefficients
 *
 * Coiflets have vanishing moments on both the scaling
 * function and the wavelet function.
 * Sum_n n^k * phi(t) = 0 for k=1..2N-1
 */
extern const double COIF6_DEC_LO[DB6_LEN];

/**
 * @brief L3: Coiflet coif12 (24-tap) filter coefficients
 */
extern const double COIF12_DEC_LO[24];

/**
 * @brief L3: Coiflet coif18 (36-tap) filter coefficients
 */
extern const double COIF18_DEC_LO[36];

/**
 * @brief L3: Biorthogonal bior2.2 decomposition filter
 *
 * Biorthogonal wavelets use different analysis and synthesis
 * filters to achieve symmetry. bior2.2 uses B-spline.
 */
extern const double BIOR22_DEC_LO[5];
extern const double BIOR22_REC_LO[3];

/**
 * @brief L3: Biorthogonal bior4.4 decomposition filter
 */
extern const double BIOR44_DEC_LO[9];
extern const double BIOR44_REC_LO[7];

/**
 * @brief L3: Initialize Daubechies filter bank for given order
 *
 * Allocates filter coefficients for the specified Daubechies
 * wavelet (db2, db4, db6, db8, db10) and populates:
 * - h_dec_lo from precomputed constants
 * - h_dec_hi = (-1)^n * h_dec_lo[order-1-n]  (alternating flip)
 * - h_rec_lo = h_dec_lo (time-reversed)
 * - h_rec_hi = h_dec_hi (time-reversed)
 *
 * For orthogonal wavelets, reconstruction filters are
 * time-reversals of decomposition filters.
 *
 * @param family  WAVELET_DAUBECHIES_2/4/6/8/10
 * @param order   Number of vanishing moments (must match table)
 * @param filter  Output filter structure
 * @return 0 on success, -1 on invalid parameters
 */
int daubechies_filter_init(wavelet_family_t family, int order,
                           wavelet_filter_t *filter);

/**
 * @brief L3: Derive high-pass from low-pass filter (quadrature mirror)
 *
 * For orthogonal wavelets:
 *   g[n] = (-1)^n * h[order-1+n]  (alternating flip, causal direction)
 * More precisely: g[n] = (-1)^{1-n} * h[order-1-n]
 *
 * This ensures QMF (Quadrature Mirror Filter) relationship:
 *   G(z) = z^{-(N-1)} * H(-z^{-1})
 *
 * @param h_dec_lo   Low-pass filter coefficients [order]
 * @param order      Filter order (even)
 * @param h_dec_hi   Output: high-pass filter [order]
 *
 * Reference: Vaidyanathan (1993), "Multirate Systems and Filter Banks", §5.2
 */
void daubechies_derive_highpass(const double *h_dec_lo, int order,
                                double *h_dec_hi);

/**
 * @brief L4: Verify Daubechies polynomial construction
 *
 * Checks that the magnitude squared response |m_0(omega)|^2
 * correctly satisfies the half-band condition:
 *   |m_0(omega)|^2 + |m_0(omega+pi)|^2 = 1
 *
 * This is the fundamental perfect reconstruction condition
 * for orthogonal filter banks.
 *
 * @param h_dec_lo  Low-pass filter
 * @param order     Filter order
 * @param tol       Tolerance for equality check
 * @return 0 if condition holds, nonzero otherwise
 */
int daubechies_verify_halfband(const double *h_dec_lo, int order, double tol);

/**
 * @brief L4: Verify vanishing moments
 *
 * Checks that sum_n (-1)^n * n^k * h[n] = 0
 * for k = 0, 1, ..., num_moments-1.
 *
 * This is the defining property that gives wavelets
 * their ability to represent polynomials exactly and
 * produce sparse representations of smooth signals.
 */
int daubechies_verify_vm(const double *h_dec_lo, int order,
                         int num_moments, double tol);

/**
 * @brief L4: Daubechies-Lagarias convergence algorithm
 *
 * Computes the scaling function phi(t) at dyadic rationals
 * using the cascade algorithm.
 *
 * phi(t) = sqrt(2) * sum_n h[n] * phi(2t - n)
 *
 * This iteratively refines phi at points t = k/2^J.
 *
 * @param h         Low-pass filter [order]
 * @param order     Filter order
 * @param J         Number of iterations (precision 2^-J)
 * @param phi_out   Output: phi at dyadic rationals [order*2^J + 1]
 * @param len_out   Output length
 *
 * Reference: Daubechies & Lagarias (1991), SIAM J. Math. Anal.
 * Complexity: O(J * order * 2^J)
 */
int daubechies_cascade_phi(const double *h, int order, int J,
                           double *phi_out, int *len_out);

/**
 * @brief L4: Compute psi from phi via two-scale relation
 *
 * psi(t) = sqrt(2) * sum_n g[n] * phi(2t - n)
 */
int daubechies_cascade_psi(const double *g, int order,
                           const double *phi, int phi_len,
                           double *psi_out, int *psi_len);

#ifdef __cplusplus
}
#endif

#endif /* DAUBECHIES_WAVELET_H */
