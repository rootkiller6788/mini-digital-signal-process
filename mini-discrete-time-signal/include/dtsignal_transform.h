/**
 * @file dtsignal_transform.h
 * @brief Z-Transform and Discrete-Time Fourier Transform (DTFT) API
 *
 * Reference: Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed, Ch. 2-3
 *            Proakis & Manolakis, "Digital Signal Processing", 4th ed, Ch. 3-4
 *
 * This module provides numerical evaluation and analysis tools for the two
 * fundamental frequency-domain representations of discrete-time signals:
 *
 * DTFT (Discrete-Time Fourier Transform):
 *   X(e^{j*omega}) = sum_{n=-inf}^{inf} x[n] * e^{-j*omega*n}
 *   - Continuous function of frequency omega
 *   - Periodic with period 2*pi
 *   - Exists if x[n] is absolutely summable (sufficient condition)
 *
 * Z-Transform:
 *   X(z) = sum_{n=-inf}^{inf} x[n] * z^{-n}
 *   - Generalization of DTFT: z = r * e^{j*omega}
 *   - DTFT is Z-transform evaluated on unit circle: X(e^{j*omega}) = X(z)|_{z=e^{j*omega}}
 *   - Region of Convergence (ROC): set of z where sum converges absolutely
 *
 * @defgroup L1-Definitions Transform Domain
 * - DTFT: X(e^{j*omega}) = sum x[n] * e^{-j*omega*n}
 * - Z-transform: X(z) = sum x[n] * z^{-n}
 * - ROC: {z in C : sum |x[n]*z^{-n}| < inf}
 * - Frequency response: H(e^{j*omega}) = DTFT of impulse response h[n]
 * - Magnitude response: |H(e^{j*omega})|
 * - Phase response: angle(H(e^{j*omega}))
 * - Group delay: tau(omega) = -d/d_omega [angle(H(e^{j*omega}))]
 *
 * @defgroup L3-MathStructures Mathematical Structures
 * - Rational Z-transforms: H(z) = B(z)/A(z) (pole-zero model)
 * - Partial fraction expansion for inverse Z-transform
 * - Power series expansion (long division) for inverse Z-transform
 *
 * @defgroup L4-FundamentalLaws Fundamental Theorems
 * - Parseval's theorem (DTFT): sum |x[n]|^2 = (1/2*pi) * int |X(e^{j*omega})|^2 d_omega
 * - Initial value theorem: x[0] = lim_{z->inf} X(z)
 * - Final value theorem: lim_{n->inf} x[n] = lim_{z->1} (1-z^{-1})*X(z)
 */

#ifndef DTSIGNAL_TRANSFORM_H
#define DTSIGNAL_TRANSFORM_H

#include "dtsignal_types.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L3: Discrete-Time Fourier Transform (DTFT)
 * ============================================================================ */

/**
 * @brief Evaluate DTFT at a single frequency omega
 *
 * X(e^{j*omega}) = sum_{n=0}^{N-1} x[n] * e^{-j*omega*n}
 *
 * This computes the DTFT by direct summation for finite-length sequences.
 * For long sequences, this is O(N) per frequency point.
 *
 * @param x      Input sequence
 * @param omega  Digital frequency in rad/sample (typically in [-pi, pi])
 * @return DTFT value at omega
 */
double complex dtsignal_dtft_eval(const dtsignal_real_t *x, double omega);

/**
 * @brief Evaluate DTFT for a complex-valued sequence
 */
double complex dtsignal_dtft_eval_complex(const dtsignal_complex_t *x,
                                           double omega);

/**
 * @brief Evaluate DTFT at multiple frequency points
 *
 * Computes X(e^{j*omega_k}) for k = 0..npoints-1
 * where omega_k = omega_start + k * delta_omega
 *
 * @param x            Input sequence
 * @param omega_start  First frequency (rad/sample)
 * @param delta_omega  Frequency step (rad/sample)
 * @param npoints      Number of frequency points
 * @return Array of DTFT values (length npoints), caller must free
 */
dtsignal_dtft_point_t* dtsignal_dtft_eval_range(const dtsignal_real_t *x,
                                                 double omega_start,
                                                 double delta_omega,
                                                 int npoints);

/**
 * @brief Compute magnitude response |H(e^{j*omega})| from filter coefficients
 *
 * H(e^{j*omega}) = B(e^{j*omega}) / A(e^{j*omega})
 *   = (sum b_k*e^{-j*omega*k}) / (1 + sum a_k*e^{-j*omega*k})
 *
 * Complexity: O((nb+na) * npoints)
 *
 * @param coeff        Filter coefficients (a[0] must be 1.0)
 * @param omega_start  Start frequency (rad/sample)
 * @param omega_end    End frequency (rad/sample)
 * @param npoints      Number of evaluation points
 * @return Array of DTFT points, caller must free
 */
dtsignal_dtft_point_t* dtsignal_freqz(const dtsignal_filter_coeff_t *coeff,
                                       double omega_start,
                                       double omega_end,
                                       int npoints);

/**
 * @brief Compute group delay at a given frequency
 *
 * tau_g(omega) = -d/d_omega [angle(H(e^{j*omega}))]
 *
 * For linear-phase FIR filters, group delay is constant = (N-1)/2.
 * Numerical derivative via central difference.
 *
 * @param coeff  Filter coefficients
 * @param omega  Frequency (rad/sample)
 * @return Group delay in samples
 */
double dtsignal_group_delay(const dtsignal_filter_coeff_t *coeff, double omega);

/**
 * @brief Compute phase delay at a given frequency
 *
 * tau_p(omega) = -angle(H(e^{j*omega})) / omega
 *
 * Phase delay is the time delay of each frequency component.
 * For linear-phase filters, phase delay = group delay = constant.
 *
 * @param coeff  Filter coefficients
 * @param omega  Frequency (rad/sample)
 * @return Phase delay in samples
 */
double dtsignal_phase_delay(const dtsignal_filter_coeff_t *coeff, double omega);

/* ============================================================================
 * L3: Z-Transform Operations
 * ============================================================================ */

/**
 * @brief Evaluate the Z-transform X(z) at a specific complex point z
 *
 * X(z) = sum_{n=0}^{N-1} x[n] * z^{-n}
 *
 * For finite-length sequences, the Z-transform converges everywhere
 * except possibly at z=0. The DTFT is recovered by setting z = e^{j*omega}.
 *
 * Complexity: O(N)
 *
 * @param x  Input sequence
 * @param z  Complex evaluation point
 * @return X(z) ? complex value
 */
double complex dtsignal_ztransform_eval(const dtsignal_real_t *x,
                                         double complex z);

/**
 * @brief Evaluate inverse Z-transform via power series (long division)
 *
 * For a rational Z-transform H(z) = B(z)/A(z), the inverse can be
 * obtained by polynomial long division, yielding h[0], h[1], ...
 * as the coefficients of the quotient series.
 *
 * This method is exact for FIR systems (where A(z)=1).
 * For IIR systems, it produces the first N terms of the impulse response.
 *
 * Formula: h[n] = b_n - sum_{k=1}^{min(n,na-1)} a_k * h[n-k]
 *   with b_n = 0 for n >= nb
 *
 * Complexity: O(N * na)
 *
 * @param coeff   Filter coefficients
 * @param N       Number of impulse response samples to compute
 * @return Impulse response h[0..N-1], caller must free
 */
dtsignal_real_t* dtsignal_inverse_z_power_series(
    const dtsignal_filter_coeff_t *coeff, int N);

/**
 * @brief Compute impulse response via inverse Z-transform (power series)
 *
 * This is the canonical method to verify that a given difference equation
 * produces the expected impulse response. Uses the recurrence:
 *   h[n] = b[n] - sum_{k=1}^{na-1} a_k * h[n-k]
 *
 * where b[n] is zero-padded to the required length.
 *
 * @param coeff  Filter coefficients with a[0]=1
 * @param N      Desired length of impulse response
 * @return Impulse response h[0..N-1], caller must free
 */
dtsignal_real_t* dtsignal_impulse_response(const dtsignal_filter_coeff_t *coeff,
                                            int N);

/**
 * @brief Compute step response from difference equation
 *
 * The step response s[n] is the output when input is the unit step u[n].
 * Can be computed via the recurrence derived from the LCCDE,
 * or as the cumulative sum of the impulse response:
 *   s[n] = sum_{k=0}^{n} h[k]
 *
 * @param coeff  Filter coefficients
 * @param N      Length of step response
 * @return Step response s[0..N-1], caller must free
 */
dtsignal_real_t* dtsignal_step_response(const dtsignal_filter_coeff_t *coeff,
                                         int N);

/* ============================================================================
 * L4: Z-Transform Theorems and ROC Analysis
 * ============================================================================ */

/**
 * @brief Check if a point z lies within the Region of Convergence (ROC)
 *
 * For a causal sequence (x[n]=0 for n<0), the ROC is the exterior of
 * the outermost pole: |z| > max|p_k|.
 *
 * For a finite-length sequence, ROC is the entire z-plane except z=0.
 *
 * This function computes the sum |x[n]*z^{-n}| and checks convergence
 * by testing if the partial sums approach a limit.
 *
 * @param x         Sequence
 * @param z         Complex point to test
 * @param tol       Convergence tolerance
 * @param max_iter  Maximum partial sums to test
 * @return true if z is in ROC
 */
bool dtsignal_roc_contains(const dtsignal_real_t *x, double complex z,
                            double tol, int max_iter);

/**
 * @brief Verify Parseval's theorem for the DTFT
 *
 * Parseval's relation:
 *   sum_{n=0}^{N-1} |x[n]|^2 = (1/N) * sum_{k=0}^{N-1} |X[k]|^2
 *
 * where X[k] = X(e^{j*2*pi*k/N}) are N equally-spaced DTFT samples.
 *
 * Returns the relative error between left and right sides.
 *
 * @param x  Input sequence
 * @return Relative error; < 1e-10 indicates numerical verification
 */
double dtsignal_verify_parseval_dtft(const dtsignal_real_t *x);

/**
 * @brief Verify initial value theorem
 *
 * Initial Value Theorem: x[0] = lim_{z->inf} X(z)
 *
 * For finite sequences, X(z) at large |z| is dominated by x[0]*z^0 = x[0].
 * This function verifies by computing X(z) at increasingly large |z|.
 *
 * @param x  Input sequence
 * @return Relative error between x[0] and estimated limit
 */
double dtsignal_verify_initial_value(const dtsignal_real_t *x);

/**
 * @brief Compute pole-zero plot data for stability analysis
 *
 * Extracts poles and zeros from filter coefficients for visualization
 * and stability assessment.
 *
 * For denominator A(z) = 1 + a_1*z^{-1} + ... + a_M*z^{-M}:
 *   The poles are the roots of z^M + a_1*z^{M-1} + ... + a_M = 0
 *
 * Stability: all poles must satisfy |p_k| < 1
 *
 * This implementation uses polynomial root-finding via the
 * companion matrix eigenvalue method.
 *
 * @param coeff  Filter coefficients
 * @return Pole-zero representation, caller must free
 */
dtsignal_pole_zero_t* dtsignal_pole_zero_analysis(
    const dtsignal_filter_coeff_t *coeff);

/**
 * @brief Check BIBO stability from pole locations
 *
 * A causal LTI system with rational system function is BIBO stable
 * if and only if all poles lie strictly inside the unit circle.
 *
 * Additionally checks that ROC includes the unit circle.
 *
 * @param pz  Pole-zero representation
 * @return true if system is BIBO stable
 */
bool dtsignal_is_stable_from_poles(const dtsignal_pole_zero_t *pz);

/**
 * @brief Classify an LTI system by its properties
 *
 * Determines stability, causality, FIR/IIR type, minimum-phase,
 * linear-phase, and allpass properties from pole-zero analysis
 * and impulse response characteristics.
 *
 * @param coeff  Filter coefficients
 * @return System classification structure
 */
dtsignal_system_class_t dtsignal_classify_system(
    const dtsignal_filter_coeff_t *coeff);

#ifdef __cplusplus
}
#endif

#endif /* DTSIGNAL_TRANSFORM_H */
