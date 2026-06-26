/**
 * @file filter_structures.h
 * @brief Filter implementation structures — Direct Forms, Transposed, Lattice, Cascade
 *
 * Reference: Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed, Ch. 13
 *
 * While the transfer function H(z) is unique, there are many equivalent
 * implementation structures with different numerical properties.
 *
 * @defgroup L1-Definitions
 * - Direct Form I (DF-I): direct implementation of difference equation
 * - Direct Form II (DF-II): canonical form, min delay elements
 * - Transposed Direct Form II (DF-II-T): preferred for fixed-point
 * - Cascade form: product of biquadratic sections
 * - Parallel form: sum of partial fractions
 * - Lattice form: reflection-coefficient based, modular
 *
 * @defgroup L3-MathematicalStructures
 * - Signal flow graph representation
 * - Transposition theorem (reverse all arrows, swap input/output)
 * - Delay-free loop analysis
 */

#ifndef FILTER_STRUCTURES_H
#define FILTER_STRUCTURES_H

#include "fir_filter.h"
#include "iir_filter.h"
#include <stddef.h>
#include <complex.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L1: Structure Type Definitions
 * ============================================================================ */

/**
 * @brief Lattice filter structure (all-zero / FIR lattice)
 *
 * The lattice realization is numerically robust and modular.
 * Reflection coefficients κ_i (i=0..N-2) completely characterize the filter.
 *
 * Forward prediction: f_m[n] = f_{m-1}[n] + κ_{m-1}·b_{m-1}[n-1]
 * Backward prediction: b_m[n] = b_{m-1}[n-1] + κ_{m-1}·f_{m-1}[n]
 *
 * Used in: linear prediction, adaptive filtering, speech processing
 */
typedef struct {
    double *kappa;       /**< Reflection coefficients, length N-1 */
    size_t  stages;      /**< Number of lattice stages (= N-1 for order N) */
} fir_lattice_t;

/**
 * @brief Lattice-ladder filter (ARMA / IIR lattice)
 *
 * Combines lattice (AR part) with ladder (MA part) for general IIR.
 * REF: Gray & Markel, "Digital Lattice and Ladder Filter Synthesis", IEEE AU, 1973
 */
typedef struct {
    double *kappa;       /**< Reflection coefficients for AR part, length N */
    double *v;           /**< Ladder coefficients for MA part, length N+1 */
    size_t  stages;      /**< Number of stages */
} iir_lattice_ladder_t;

/**
 * @brief Parallel form IIR filter
 *
 * Partial fraction expansion:
 * H(z) = c + Σ_{k=0}^{nsos-1} (b0_k + b1_k·z^{-1})/(1 + a1_k·z^{-1} + a2_k·z^{-2})
 *
 * Advantage: each section operates independently → parallel computation possible.
 */
typedef struct {
    double *b0, *b1;     /**< Numerator coefficients per section, length nsos */
    double *a1, *a2;     /**< Denominator coefficients per section, length nsos */
    double  c;           /**< Constant term (when M >= N) */
    size_t  nsos;        /**< Number of parallel sections */
} iir_parallel_t;

/**
 * @brief Normalized lattice structure
 *
 * Uses normalized step-up/down recursions with all |κ_i| ≤ 1.
 * Guarantees no overflow in fixed-point implementations.
 */
typedef struct {
    double *theta;       /**< Rotation angles (κ_i = -sin(θ_i)), length N-1 */
    size_t  stages;
} fir_normalized_lattice_t;

/* ============================================================================
 * L2: FIR Structure Conversions
 * ============================================================================ */

/**
 * @brief Convert direct-form FIR coefficients to lattice reflection coefficients
 *
 * Uses the step-down (Schur) recursion:
 *   Initialize: a_N[k] = h[k]/h[0]
 *   For m = N-1 down to 1:
 *     κ_{m-1} = a_m[m]
 *     For k = 0..m-1: a_{m-1}[k] = (a_m[k] - κ_{m-1}·a_m[m-k])/(1-κ_{m-1}²)
 *
 * @param f          FIR filter
 * @param lattice    Output lattice (pre-allocated, f->N - 1 stages)
 * @return           0 on success, -1 if |κ_i| ≥ 1 (unstable/unrealizable)
 */
int fir_to_lattice(const fir_filter_t *f, fir_lattice_t *lattice);

/**
 * @brief Convert lattice to direct-form FIR coefficients
 *
 * Step-up recursion: Given {κ_i}, compute {h[k]}.
 *
 * @param lattice  Lattice filter
 * @param f        Output FIR filter (pre-allocated with N = lattice->stages + 1)
 */
void lattice_to_fir(const fir_lattice_t *lattice, fir_filter_t *f);

/* ============================================================================
 * L2: IIR Structure Conversions
 * ============================================================================ */

/**
 * @brief Convert Direct Form IIR to parallel form
 *
 * Performs partial fraction expansion of H(z) = B(z)/A(z).
 * For simple poles p_k:
 *   H(z) = Σ r_k/(1 - p_k·z^{-1}) + (polynomial part)
 *
 * Complex conjugate poles paired into real second-order sections.
 *
 * @param df    Direct-form IIR filter
 * @param par   Output parallel form (pre-allocated)
 * @return      0 on success, -1 on failure
 */
int iir_df_to_parallel(const iir_df_t *df, iir_parallel_t *par);

/**
 * @brief Convert Direct Form IIR to lattice-ladder
 *
 * Uses the step-down recursion on the denominator polynomial,
 * then computes ladder coefficients from numerator.
 *
 * @param df     Direct-form IIR
 * @param ll     Output lattice-ladder (pre-allocated)
 * @return       0 on success, -1 if unstable
 */
int iir_df_to_lattice_ladder(const iir_df_t *df, iir_lattice_ladder_t *ll);

/* ============================================================================
 * L3: Signal Flow Operations
 * ============================================================================ */

/**
 * @brief Process sample through FIR lattice (all-zero)
 *
 * @param lattice  FIR lattice structure
 * @param x        Input sample
 * @param states   Internal delay states (length lattice->stages, updated in place)
 * @return         Filtered output
 */
double fir_lattice_sample(const fir_lattice_t *lattice, double x, double *states);

/**
 * @brief Process sample through IIR lattice-ladder
 *
 * @param ll       Lattice-ladder structure
 * @param x        Input sample
 * @param f_states Forward prediction states (length ll->stages)
 * @param b_states Backward prediction states (length ll->stages)
 * @return         Filtered output
 */
double iir_lattice_ladder_sample(const iir_lattice_ladder_t *ll, double x,
                                  double *f_states, double *b_states);

/**
 * @brief Process sample through parallel IIR
 */
double iir_parallel_sample(iir_parallel_t *par, double *states, double x);

/* ============================================================================
 * L5: Transposed Direct Form II implementation
 *
 * This is the most commonly used IIR structure in practice.
 * Signal flow:
 *   y[n] = b₀·w₀[n]
 *   w₀[n] = x[n] - a₁·w₁[n] - a₂·w₂[n] - ...
 *   w_k[n] = w_{k-1}[n-1]  (delay propagation)
 *
 * States stored as w[k] for k = 0..max(M,N).
 * On each iteration: shift down, compute new w[0].
 * ============================================================================ */

/**
 * @brief Process one sample through transposed DF-II
 *
 * @param b      Numerator coefficients (length M+1)
 * @param a      Denominator coefficients (length N+1, a[0]=1)
 * @param M      Numerator order
 * @param N      Denominator order
 * @param state  Internal states (length max(M,N)+1, updated in place)
 * @param x      Input sample
 * @return       Output sample
 */
double df2t_sample(const double *b, const double *a, size_t M, size_t N,
                    double *state, double x);

/**
 * @brief Block processing through transposed DF-II
 */
void df2t_block(const double *b, const double *a, size_t M, size_t N,
                double *state, const double *x, double *y, size_t block_len);

/* ============================================================================
 * L6: Quantization and Scaling
 * ============================================================================ */

/**
 * @brief Compute L2 norm scaling for cascade SOS ordering
 *
 * To minimize overflow probability, SOS sections should be ordered
 * by increasing L2 norm of their transfer function (from input to output).
 *
 * H_k(z) = (b0_k + b1_k·z^{-1} + b2_k·z^{-2})/(1 + a1_k·z^{-1} + a2_k·z^{-2})
 *
 * L2 norm: ||H_k||₂ = (1/2π · ∫|H_k(e^{jω})|² dω)^{1/2}
 *         ≈ RMS of |H_k| over frequency grid
 *
 * @param sos   Array of SOS sections
 * @param nsos  Number of sections
 * @param norms Output L2 norms (pre-allocated, nsos)
 */
void sos_compute_l2_norms(const iir_sos_t *sos, size_t nsos, double *norms);

/**
 * @brief Reorder SOS sections for optimal dynamic range
 *
 * Sorts sections by increasing L2 norm (peak gain).
 * Pairs poles with nearest zeros for each section.
 *
 * @param sos   SOS array (sorted in place)
 * @param nsos  Number of sections
 *
 * Reference: Jackson, "On the Interaction of Roundoff Noise and Dynamic Range
 *            in Digital Filters", Bell System Tech. J., 1970
 */
void sos_optimize_ordering(iir_sos_t *sos, size_t nsos);

/**
 * @brief Scale SOS gains to prevent overflow
 *
 * Distributes overall gain across sections to keep internal
 * signal levels within [-1, 1] range.
 *
 * @param sos           SOS array
 * @param nsos          Number of sections
 * @param overall_gain  Desired overall gain
 */
void sos_scale_gains(iir_sos_t *sos, size_t nsos, double overall_gain);

/* ============================================================================
 * Memory management
 * ============================================================================ */

fir_lattice_t *fir_lattice_alloc(size_t stages);
void fir_lattice_free(fir_lattice_t *l);
iir_lattice_ladder_t *iir_lattice_ladder_alloc(size_t stages);
void iir_lattice_ladder_free(iir_lattice_ladder_t *ll);
iir_parallel_t *iir_parallel_alloc(size_t nsos);
void iir_parallel_free(iir_parallel_t *par);
fir_normalized_lattice_t *fir_normalized_lattice_alloc(size_t stages);
void fir_normalized_lattice_free(fir_normalized_lattice_t *nl);

#ifdef __cplusplus
}
#endif

#endif /* FILTER_STRUCTURES_H */
