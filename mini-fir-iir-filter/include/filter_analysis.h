/**
 * @file filter_analysis.h
 * @brief Frequency-domain analysis, zero-pole analysis, and numerical properties
 *
 * Provides tools for analyzing digital filters post-design:
 * magnitude/phase response, group delay, zero-pole plots, stability margins,
 * sensitivity analysis, and quantization effects.
 *
 * Reference: Oppenheim & Schafer, Ch. 5, 13; Proakis & Manolakis, Ch. 8
 *
 * @defgroup L1-Definitions
 * - Magnitude response: |H(e^{jω})| vs ω
 * - Phase response: ∠H(e^{jω}) vs ω
 * - Group delay: τ(ω) = -d∠H(e^{jω})/dω
 * - Phase delay: τ_p(ω) = -∠H(e^{jω})/ω
 * - Zero-pole diagram: plot in z-plane
 *
 * @defgroup L3-MathematicalStructures
 * - Complex polynomial evaluation (Horner's method)
 * - Polynomial root finding (companion matrix eigenvalue)
 * - Cauchy's argument principle for stability
 *
 * @defgroup L4-FundamentalLaws
 * - Stability: all poles inside unit circle (causal systems)
 * - Parseval's theorem for filter energy
 * - Paley-Wiener criterion for realizability
 */

#ifndef FILTER_ANALYSIS_H
#define FILTER_ANALYSIS_H

#include "fir_filter.h"
#include "iir_filter.h"
#include <stddef.h>
#include <complex.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L1: Frequency Response Metrics
 * ============================================================================ */

/**
 * @brief Compute magnitude response in dB
 *
 * |H(e^{jω})|_{dB} = 20·log10(|H(e^{jω})|)
 *
 * @param coeffs  Polynomial coefficients (numerator or denominator)
 * @param order   Polynomial order (N for denominator, M for numerator)
 * @param omega   Normalized frequency (rad/sample)
 * @param is_den  If 1, evaluates denominator (1 + a1*e^{-jw} + ...);
 *                if 0, evaluates numerator
 * @return        Magnitude in dB
 *
 * Complexity: O(order)
 */
double poly_magnitude_db(const double *coeffs, size_t order,
                         double omega, int is_den);

/**
 * @brief Compute phase response at a single frequency
 *
 * ∠H(e^{jω}) = atan2(Im{H(e^{jω})}, Re{H(e^{jω})})
 *
 * @param coeffs  Polynomial coefficients
 * @param order   Polynomial order
 * @param omega   Normalized frequency
 * @param is_den  Is denominator? (sign convention)
 * @return        Phase in radians [-π, π]
 *
 * Complexity: O(order)
 */
double poly_phase(const double *coeffs, size_t order,
                  double omega, int is_den);

/**
 * @brief Compute group delay from polynomial coefficients
 *
 * τ(ω) = Re{ (d/dω H(e^{jω})) / H(e^{jω}) }
 *
 * For rational H(z) = B(z)/A(z):
 * τ(ω) = τ_B(ω) - τ_A(ω)
 *
 * Each: τ_P(ω) = Re{ Σ k·p_k·e^{-jωk} / Σ p_k·e^{-jωk} }
 *
 * @param b       Numerator coefficients
 * @param M       Numerator order
 * @param a       Denominator coefficients (a[0]=1)
 * @param N       Denominator order
 * @param omega   Normalized frequency
 * @return        Group delay in samples
 *
 * Complexity: O(M+N)
 */
double group_delay_at(const double *b, size_t M,
                      const double *a, size_t N, double omega);

/* ============================================================================
 * L3: Polynomial Root Finding
 * ============================================================================ */

/**
 * @brief Find all roots of a real-coefficient polynomial
 *
 * Uses the companion matrix eigenvalue method. For polynomial:
 *   P(z) = c[0] + c[1]·z + ... + c[N]·z^N
 *
 * Companion matrix (N×N):
 *   [ -c[N-1]/c[N]  ...  -c[0]/c[N] ]
 *   [ 1       0    ...     0       ]
 *   [ 0       1    ...     0       ]
 *   [       ...     ...            ]
 *
 * Eigenvalues are the roots of P(z).
 * Uses QR algorithm (Francis) for eigenvalue computation.
 *
 * @param coeffs  Polynomial coefficients (coeffs[0] = constant term)
 * @param degree  Polynomial degree
 * @param roots   Output complex roots (pre-allocated, degree entries)
 * @return        Number of real roots found
 *
 * Complexity: O(N³) for full QR, but typically O(N²) for Hessenberg
 *
 * Reference: Edelman & Murakami, "Polynomial Roots from Companion Matrix
 *            Eigenvalues", Math. of Comp., 1995
 */
size_t poly_find_roots(const double *coeffs, size_t degree, double complex *roots);

/**
 * @brief Convert polynomial from a_k form to c_k form for root finding
 *
 * H(z) = 1 + a₁z⁻¹ + a₂z⁻² + ... is denominator.
 * Multiply by z^N: P(z) = z^N + a₁z^{N-1} + ... + a_N
 *
 * @param a      Denominator coefficients (a[0]=1, length N+1)
 * @param N      Order
 * @param coeffs Output polynomial coefficients (coeffs[N]=1, coeffs[0]=a_N)
 */
void denom_to_monic_poly(const double *a, size_t N, double *coeffs);

/* ============================================================================
 * L4: Stability Analysis
 * ============================================================================ */

/**
 * @brief Jury stability test for discrete-time systems
 *
 * Determines stability without explicitly computing roots.
 * For polynomial A(z) = a_N·z^N + a_{N-1}·z^{N-1} + ... + a_1·z + a_0:
 *   - All roots inside unit circle iff all Jury-test conditions pass.
 *
 * Conditions (Jury, 1964):
 *   1. A(1) > 0
 *   2. (-1)^N · A(-1) > 0
 *   3. |a_0| < a_N
 *   4. Construct Jury table of 2N-3 rows; all first-column elements positive.
 *
 * @param a      Denominator coefficients in descending order: a[N..0]
 * @param N      Polynomial degree
 * @return       1 if stable (all poles inside unit circle), 0 otherwise
 *
 * Complexity: O(N²)
 */
int jury_stability_test(const double *a, size_t N);

/**
 * @brief Gain margin: how much gain increase before instability
 *
 * For systems with feedback. Computes gain at which a pole crosses
 * the unit circle.
 *
 * @param f   IIR filter
 * @return    Gain margin (≥ 1.0), INFINITY if unconditionally stable
 */
double stability_gain_margin(const iir_df_t *f);

/**
 * @brief Pole sensitivity to coefficient quantization
 *
 * ∂p_k/∂a_i: how much each pole moves when a coefficient changes.
 * Critical for fixed-point implementations.
 *
 * For pole p_k with multiplicity 1:
 *   ∂p_k/∂a_i = -p_k^{N-i} / Π_{j≠k} (p_k - p_j)
 *
 * @param poles  Array of poles
 * @param N      Number of poles
 * @param sens   Output sensitivity matrix (N × N, row-major)
 *
 * Complexity: O(N³)
 */
void pole_sensitivity(const double complex *poles, size_t N, double complex *sens);

/* ============================================================================
 * L5: Quantization Effects
 * ============================================================================ */

/**
 * @brief Compute coefficient quantization error
 *
 * Quantizes filter coefficients to B bits (fixed-point) and reports
 * the resulting deviation in frequency response.
 *
 * @param f            IIR filter
 * @param frac_bits    Number of fractional bits
 * @param n_freq_pts   Number of frequency points
 * @param freq_error   Output RMS frequency response error (dB)
 * @return             Maximum pole displacement due to quantization
 *
 * Reference: Kaiser, "Some Practical Considerations in the Realization of
 *            Linear Digital Filters", IEEE CT, 1965
 */
double coeff_quantization_error(const iir_df_t *f, int frac_bits,
                                size_t n_freq_pts, double *freq_error);

/**
 * @brief Compute roundoff noise gain for Direct Form II
 *
 * Models roundoff noise as white noise injection at each summation node.
 * Output noise variance = σ_e² · Σ ||G_k(z)||₂²
 * where G_k(z) is transfer function from k-th noise source to output.
 *
 * @param f   IIR filter (direct form)
 * @return    Roundoff noise gain (factor relative to single noise source σ_e²)
 *
 * Complexity: O(N³)
 */
double roundoff_noise_gain(const iir_df_t *f);

/* ============================================================================
 * L3: Special mathematical operations for filter analysis
 * ============================================================================ */

/**
 * @brief Compute the unwrapped phase response
 *
 * Removes 2π discontinuities from phase response for group delay computation.
 *
 * @param phase     Phase array (modified in place)
 * @param n_pts     Number of points
 */
void phase_unwrap(double *phase, size_t n_pts);

/**
 * @brief Compute phase delay τ_p(ω) = -φ(ω)/ω
 *
 * @param f         IIR filter
 * @param delay     Output phase delay array
 * @param n_pts     Number of frequency points
 */
void phase_delay(const iir_df_t *f, double *delay, size_t n_pts);

/**
 * @brief Check if filter is minimum-phase
 *
 * A filter is minimum-phase if all poles AND zeros are inside the unit circle.
 * Minimum-phase filters have the smallest possible group delay for a given
 * magnitude response.
 *
 * @param f   IIR filter
 * @return    1 if minimum-phase, 0 otherwise
 */
int iir_is_minimum_phase(const iir_df_t *f);

/**
 * @brief Compute the impulse response energy via Parseval
 *
 * Σ|h[n]|² = (1/2π) · ∫|H(e^{jω})|² dω
 *
 * @param f      IIR filter
 * @param n_len  Length of impulse response to compute
 * @param h      Output impulse response (pre-allocated, n_len)
 */
void iir_impulse_response(const iir_df_t *f, double *h, size_t n_len);

/**
 * @brief Compute step response
 *
 * s[n] = Σ_{k=0}^{n} h[k]  (cumulative sum of impulse response)
 *
 * @param f      IIR filter
 * @param n_len  Length
 * @param s      Output step response
 */
void iir_step_response(const iir_df_t *f, double *s, size_t n_len);

#ifdef __cplusplus
}
#endif

#endif /* FILTER_ANALYSIS_H */
