/**
 * @file dtsignal_filter.h
 * @brief Discrete-Time Filter Structures and LCCDE Realizations
 *
 * Reference: Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed, Ch. 6
 *            Proakis & Manolakis, "Digital Signal Processing", 4th ed, Ch. 9
 *
 * Linear constant-coefficient difference equations (LCCDE) represent
 * the most general class of discrete-time LTI systems:
 *
 *   sum_{k=0}^{N} a_k * y[n-k] = sum_{k=0}^{M} b_k * x[n-k]
 *
 * With a_0 normalized to 1. This module implements all canonical
 * filter realization structures ? the computational networks that
 * convert the mathematical LCCDE into executable algorithms.
 *
 * @defgroup L1-Definitions Filter Structures
 * - LCCDE: linear constant-coefficient difference equation
 * - Direct Form I: direct implementation of LCCDE with separate
 *   delay lines for input and output
 * - Direct Form II: canonical form with shared delay line (minimum delays)
 * - Transposed forms: obtained by flow-graph reversal of direct forms
 * - Cascade form: factorization into second-order sections (SOS)
 * - Parallel form: partial fraction expansion into parallel sections
 * - Lattice structure: orthogonal realization, low sensitivity
 *
 * @defgroup L2-CoreConcepts Filter Properties
 * - BIBO stability: all poles inside unit circle, ROC includes |z|=1
 * - Causality: h[n] = 0 for n < 0, ROC is exterior of outermost pole
 * - Minimum phase: all zeros and poles inside unit circle
 * - Linear phase: h[n] = +-h[N-1-n], constant group delay
 * - Allpass: |H(e^{j*omega})| = 1 for all omega
 *
 * @defgroup L5-Algorithms Filter Realizations
 * - Direct Form I: 2N delay elements (non-canonical)
 * - Direct Form II: N delay elements (canonical)
 * - Cascade of second-order sections (numerically robust)
 * - Parallel form (low sensitivity to coefficient quantization)
 */

#ifndef DTSIGNAL_FILTER_H
#define DTSIGNAL_FILTER_H

#include "dtsignal_types.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L5: Direct Form Realizations
 * ============================================================================ */

/**
 * @brief Direct Form I filter implementation
 *
 * Direct implementation of the LCCDE:
 *   y[n] = sum_{k=0}^{nb-1} b_k * x[n-k] - sum_{k=1}^{na-1} a_k * y[n-k]
 *
 * Structure: separate delay lines for input (x) and output (y).
 * Delay elements: nb + na - 1 (non-canonical, but straightforward).
 *
 * This is the most intuitive form ? directly implementing the
 * difference equation as written. Numerically robust but uses
 * extra memory compared to Direct Form II.
 *
 * Reference: Oppenheim & Schafer, Fig. 6.14
 * Complexity: O(N * max(nb,na)) for N output samples
 *
 * @param coeff  Filter coefficients (a[0]=1)
 * @param x      Input sequence
 * @return Filtered output sequence, caller must free
 */
dtsignal_real_t* dtsignal_filter_df1(const dtsignal_filter_coeff_t *coeff,
                                      const dtsignal_real_t *x);

/**
 * @brief Direct Form II (canonical) filter implementation
 *
 * Combines the poles and zeros to share a single delay line:
 *   w[n] = x[n] - sum_{k=1}^{na-1} a_k * w[n-k]
 *   y[n] = sum_{k=0}^{nb-1} b_k * w[n-k]
 *
 * Delay elements: max(nb, na) - 1 (canonical = minimum number of delays).
 *
 * The intermediate signal w[n] has no direct physical interpretation.
 * Direct Form II is the transpose of Direct Form I.
 *
 * Reference: Oppenheim & Schafer, Fig. 6.16
 * Complexity: O(N * max(nb,na))
 *
 * @param coeff  Filter coefficients
 * @param x      Input sequence
 * @return Filtered output sequence, caller must free
 */
dtsignal_real_t* dtsignal_filter_df2(const dtsignal_filter_coeff_t *coeff,
                                      const dtsignal_real_t *x);

/**
 * @brief Transposed Direct Form II filter implementation
 *
 * Obtained by reversing all signal flow in Direct Form II:
 * - Inputs become outputs, adders become branch points
 * - Delay direction reversed
 *
 * Advantage: the zeros are implemented first (feedforward from input),
 * then poles (feedback), which can be advantageous for fixed-point
 * implementations where overflow control is critical.
 *
 * Complexity: O(N * max(nb,na))
 *
 * @param coeff  Filter coefficients
 * @param x      Input sequence
 * @return Filtered output sequence
 */
dtsignal_real_t* dtsignal_filter_transposed_df2(
    const dtsignal_filter_coeff_t *coeff, const dtsignal_real_t *x);

/* ============================================================================
 * L5: Cascade and Parallel Realizations
 * ============================================================================ */

/**
 * @brief Cascade (series) form ? second-order sections
 *
 * Factorizes H(z) into a product of second-order sections (biquads):
 *   H(z) = g * prod_{k=1}^{K} (b_{k0} + b_{k1}*z^{-1} + b_{k2}*z^{-2})
 *                           / (1 + a_{k1}*z^{-1} + a_{k2}*z^{-2})
 *
 * where K = ceil(max(nb, na) / 2).
 *
 * Advantages over direct forms:
 * - Lower sensitivity to coefficient quantization
 * - Easier stability monitoring (check each biquad)
 * - Natural pairing of complex conjugate poles/zeros
 *
 * @param coeff   Overall filter coefficients
 * @param x       Input sequence
 * @return Filtered output
 */
dtsignal_real_t* dtsignal_filter_cascade(const dtsignal_filter_coeff_t *coeff,
                                          const dtsignal_real_t *x);

/**
 * @brief Parallel form realization
 *
 * Expands H(z) via partial fraction expansion into a sum of
 * first and second-order sections:
 *   H(z) = sum_{k=0}^{K} H_k(z)  (each H_k is 1st or 2nd order)
 *
 * Advantages:
 * - Lowest roundoff noise (errors in each section don't propagate to others)
 * - Natural for fixed-point implementation
 * - Each section can be scaled independently
 *
 * @param coeff   Filter coefficients
 * @param x       Input sequence
 * @return Filtered output
 */
dtsignal_real_t* dtsignal_filter_parallel(const dtsignal_filter_coeff_t *coeff,
                                           const dtsignal_real_t *x);

/* ============================================================================
 * L5: Lattice Structure
 * ============================================================================ */

/**
 * @brief FIR lattice filter implementation
 *
 * The lattice structure implements an FIR filter using
 * reflection coefficients (kappa parameters) instead of
 * direct tap coefficients.
 *
 * Lattice structure is motivated by:
 * - Speech processing (linear predictive coding)
 * - Orthogonal realization ? low sensitivity
 * - Modular structure ? easy to increase order
 *
 * The reflection coefficients k_i satisfy |k_i| < 1 for
 * minimum-phase filters, providing inherent stability monitoring.
 *
 * @param kappa   Reflection coefficients (length = order)
 * @param order   Filter order
 * @param x       Input sequence
 * @return Filtered output
 */
dtsignal_real_t* dtsignal_filter_lattice(const double *kappa, int order,
                                          const dtsignal_real_t *x);

/* ============================================================================
 * L5: Special Filter Types
 * ============================================================================ */

/**
 * @brief Allpass filter implementation
 *
 * An allpass filter has unit magnitude response for all frequencies:
 *   |H(e^{j*omega})| = 1 for all omega
 *
 * General first-order allpass:
 *   H(z) = (z^{-1} - a) / (1 - a*z^{-1}),  |a| < 1 for stability
 *
 * Second-order allpass:
 *   H(z) = (z^{-2} - 2*r*cos(theta)*z^{-1} + r^2)
 *        / (1 - 2*r*cos(theta)*z^{-1} + r^2*z^{-2}),  |r| < 1
 *
 * Allpass filters are building blocks for:
 * - Digital audio effects (phaser, reverb)
 * - Group delay equalization
 * - Polyphase filter banks
 *
 * @param pole   Pole location (|pole| < 1 for stability)
 * @param x      Input sequence
 * @return Filtered output (same energy as input)
 */
dtsignal_real_t* dtsignal_filter_allpass(double complex pole,
                                          const dtsignal_real_t *x);

/**
 * @brief Comb filter implementation
 *
 * H(z) = (1 + g*z^{-D}) or H(z) = 1/(1 - g*z^{-D})
 *
 * Creates regularly spaced spectral notches or peaks.
 * D is the delay in samples, determining the spacing:
 *   notch/peak spacing = fs/D Hz
 *
 * Feedforward comb (FIR): y[n] = x[n] + g*x[n-D]
 *   ? notches at f_k = (2k+1)*fs/(2D)
 *
 * Feedback comb (IIR): y[n] = x[n] + g*y[n-D]
 *   ? peaks at f_k = k*fs/D
 *
 * @param x        Input sequence
 * @param delay    Delay D in samples
 * @param gain     Feedback/feedforward gain g
 * @param is_feedback  true for IIR (feedback), false for FIR (feedforward)
 * @return Filtered output
 */
dtsignal_real_t* dtsignal_filter_comb(const dtsignal_real_t *x,
                                       int delay, double gain,
                                       bool is_feedback);

/**
 * @brief Digital resonator implementation
 *
 * A second-order IIR filter with a pair of complex conjugate poles
 * near the unit circle, creating a sharp resonance at frequency omega_0:
 *
 * H(z) = G / (1 - 2*r*cos(omega_0)*z^{-1} + r^2*z^{-2})
 *
 * Parameters:
 * - omega_0: resonance frequency (rad/sample)
 * - r: pole radius (0 < r < 1, closer to 1 = sharper resonance)
 * - G: gain normalization = (1-r)*sqrt(1 - 2*r*cos(2*omega_0) + r^2)
 *
 * Bandwidth (3 dB): BW ? (1-r)/pi rad/sample
 *
 * Applications: tone detection, oscillator, narrowband filtering.
 *
 * @param x        Input sequence
 * @param omega0   Resonance frequency (rad/sample)
 * @param r        Pole radius (0 < r < 1)
 * @return Resonator output
 */
dtsignal_real_t* dtsignal_filter_resonator(const dtsignal_real_t *x,
                                            double omega0, double r);

#ifdef __cplusplus
}
#endif

#endif /* DTSIGNAL_FILTER_H */
