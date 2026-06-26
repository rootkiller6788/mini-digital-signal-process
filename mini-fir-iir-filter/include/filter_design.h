/**
 * @file filter_design.h
 * @brief Unified filter design framework bridging FIR and IIR methodologies
 *
 * Provides a single entry point for designing digital filters regardless
 * of FIR/IIR choice. Handles specification validation, order estimation,
 * and automatic selection of design method based on constraints.
 *
 * Reference: Oppenheim & Schafer Ch.7, Proakis & Manolakis Ch.10
 *
 * @defgroup L1-Definitions
 * - Filter specification: passband ripple δ_p, stopband ripple δ_s
 * - Transition bandwidth: Δω = ω_s - ω_p
 * - Quality factor: Q = ω₀ / BW
 *
 * @defgroup L2-CoreConcepts
 * - FIR vs IIR tradeoffs: linear phase vs lower order
 * - Design method selection criteria
 * - Pre-warping for bilinear transform
 *
 * @defgroup L4-FundamentalLaws
 * - Kaiser's order estimation formula (empirical)
 * - Bellanger's IIR order estimation
 * - Transition bandwidth ↔ filter order relationship
 */

#ifndef FILTER_DESIGN_H
#define FILTER_DESIGN_H

#include "fir_filter.h"
#include "iir_filter.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L1: Unified Filter Type Definitions
 * ============================================================================ */

/**
 * @brief Filter realization type
 */
typedef enum {
    DESIGN_FIR_WINDOW         = 0,
    DESIGN_FIR_FREQ_SAMPLING  = 1,
    DESIGN_FIR_PARKS_MCCLELLAN = 2,
    DESIGN_IIR_BILINEAR       = 3,
    DESIGN_IIR_IMPULSE_INV    = 4,
    DESIGN_AUTO               = 99  /**< Automatically choose best method */
} design_method_t;

/**
 * @brief Unified filter specification
 *
 * Combines parameters needed for both FIR and IIR design.
 * All frequency values in rad/sample (normalized).
 */
typedef struct {
    filter_type_t ftype;
    double wp1, wp2;           /**< Passband edges (rad/sample) */
    double ws1, ws2;           /**< Stopband edges (rad/sample) */
    double passband_ripple_db;
    double stopband_atten_db;
    double sample_rate;
} filter_spec_t;

/**
 * @brief Result of a filter design — union of FIR/IIR possibilities
 */
typedef enum {
    RESULT_FIR,
    RESULT_IIR_DF,
    RESULT_IIR_SOS
} filter_result_type_t;

typedef struct {
    filter_result_type_t type;
    union {
        fir_filter_t    *fir;
        iir_df_t        *iir_df;
        iir_sos_filter_t *iir_sos;
    } filter;
} design_result_t;

/* ============================================================================
 * L5: Unified Design Interface
 * ============================================================================ */

/**
 * @brief Design a digital filter from specification
 *
 * This is the main entry point. It validates the specification,
 * estimates the required order, and applies the chosen design method.
 *
 * @param spec     Filter specification
 * @param method   Design method (DESIGN_AUTO for automatic selection)
 * @return         Designed filter result (contains FIR or IIR), NULL on error
 *
 * Auto-selection logic:
 *   - If strict linear phase required → FIR (Parks-McClellan)
 *   - If minimum order critical → IIR (Elliptic via bilinear)
 *   - Default → FIR (window method with Kaiser)
 */
design_result_t *filter_design(const filter_spec_t *spec, design_method_t method);

/**
 * @brief Free a design result
 */
void design_result_free(design_result_t *r);

/**
 * @brief Estimate required filter order for given specification
 *
 * FIR estimate (Kaiser): N ≈ (-20 log10(√(δ_p·δ_s)) - 13) / (14.6·Δf/fs) + 1
 * IIR estimate (Butterworth): N ≈ log10((10^{-δs/10}-1)/(10^{δp/10}-1)) / (2·log10(ω_s/ω_p))
 *
 * @param spec       Filter specification
 * @param is_fir     1 for FIR order, 0 for IIR order
 * @param prototype  IIR prototype (ignored if is_fir=1)
 * @return           Estimated order (rounded up to integer)
 */
size_t filter_estimate_order(const filter_spec_t *spec, int is_fir,
                             iir_prototype_t prototype);

/* ============================================================================
 * L5: Analog Prototype Design (used internally by IIR design)
 * ============================================================================ */

/**
 * @brief Design analog Butterworth lowpass prototype
 *
 * H_a(s) = 1 / B_N(s)  where B_N is the Butterworth polynomial
 * |H_a(jΩ)|² = 1 / (1 + (Ω/Ω_c)^{2N})
 *
 * Returns poles in left half-plane.
 *
 * @param N     Filter order
 * @param wc    Cutoff frequency (rad/s)
 * @param poles Output complex array (pre-allocated, length N)
 * @return      Number of poles (N)
 */
size_t analog_butterworth_poles(size_t N, double wc, double complex *poles);

/**
 * @brief Design analog Chebyshev Type I lowpass prototype
 *
 * |H_a(jΩ)|² = 1 / (1 + ε²·T_N²(Ω/Ω_c))
 * where T_N is Chebyshev polynomial of order N.
 * Equiripple in passband, monotonic in stopband.
 *
 * @param N      Filter order
 * @param wc     Cutoff frequency
 * @param ripple Passband ripple factor ε
 * @param poles  Output poles (pre-allocated, length N)
 * @return       Number of poles
 */
size_t analog_chebyshev1_poles(size_t N, double wc, double ripple, double complex *poles);

/**
 * @brief Analog frequency transformation: lowpass → highpass
 *
 * s → wc²/s  (maps DC to ∞, ∞ to DC)
 *
 * @param lp_poles  Lowpass prototype poles
 * @param N         Number of poles
 * @param wc        New cutoff frequency
 * @param hp_poles  Output highpass poles (pre-allocated, length N)
 */
void analog_lp_to_hp(const double complex *lp_poles, size_t N,
                     double wc, double complex *hp_poles);

/**
 * @brief Analog frequency transformation: lowpass → bandpass
 *
 * s → (s² + ω₀²) / (BW·s)
 *
 * @param lp_poles   Lowpass prototype poles
 * @param N          Number of poles
 * @param w0         Center frequency
 * @param bw         Bandwidth
 * @param bp_poles   Output bandpass poles (pre-allocated, length 2N)
 * @param bp_zeros   Output bandpass zeros (pre-allocated, length N, can be NULL)
 */
void analog_lp_to_bp(const double complex *lp_poles, size_t N,
                     double w0, double bw,
                     double complex *bp_poles, double complex *bp_zeros);

/**
 * @brief Analog frequency transformation: lowpass → bandstop
 *
 * s → BW·s / (s² + ω₀²)
 *
 * @param lp_poles   Lowpass prototype poles
 * @param N          Number of poles
 * @param w0         Center frequency
 * @param bw         Bandwidth
 * @param bs_poles   Output bandstop poles (pre-allocated, length 2N)
 * @param bs_zeros   Output bandstop zeros (pre-allocated, length N, can be NULL)
 */
void analog_lp_to_bs(const double complex *lp_poles, size_t N,
                     double w0, double bw,
                     double complex *bs_poles, double complex *bs_zeros);

/**
 * @brief Convert analog poles to digital via bilinear transform
 *
 * For each analog pole s_k, compute digital pole:
 *   z_k = (1 + s_k·T/2) / (1 - s_k·T/2)
 *
 * Maps: LHP → inside unit circle (stable → stable)
 *       jΩ axis → unit circle (but with frequency warping)
 *
 * @param a_poles  Analog poles
 * @param N        Number of poles
 * @param fs       Sampling frequency (Hz)
 * @param d_poles  Output digital poles (pre-allocated, N)
 * @param d_zeros  Output digital zeros from analog zeros (pre-allocated, or NULL)
 * @param n_zeros  Number of analog zeros
 */
void analog_s2z_bilinear(const double complex *a_poles, size_t N, double fs,
                         double complex *d_poles,
                         const double complex *a_zeros, size_t n_zeros,
                         double complex *d_zeros);

/**
 * @brief Compute IIR coefficients from pole-zero representation
 *
 * Given poles {p_k} and zeros {z_k}, form:
 *   H(z) = gain · ∏(1 - z_k·z^{-1}) / ∏(1 - p_k·z^{-1})
 *
 * Expands products into polynomial form b[], a[].
 *
 * @param zeros   Array of zeros (length n_zeros)
 * @param n_zeros Number of zeros
 * @param poles   Array of poles (length n_poles)
 * @param n_poles Number of poles
 * @param gain    Overall gain
 * @param b       Output numerator coefficients (length n_zeros+1)
 * @param a       Output denominator coefficients (length n_poles+1, a[0]=1)
 */
void poles_zeros_to_coeffs(const double complex *zeros, size_t n_zeros,
                           const double complex *poles, size_t n_poles,
                           double gain, double *b, double *a);

/* ============================================================================
 * L4: Order Estimation Formulas
 * ============================================================================ */

/**
 * @brief Kaiser FIR order estimation
 *
 * N ≈ (A - 8) / (2.285 · Δω)  where A = -20·log10(min(δ_p, δ_s))
 *
 * This empirical formula gives order for window method with Kaiser window.
 * Δω = ω_s - ω_p (normalized transition width in rad/sample).
 *
 * @param spec  Filter specification
 * @return      Estimated FIR order
 */
size_t order_estimate_kaiser(const filter_spec_t *spec);

/**
 * @brief Bellanger IIR order estimation
 *
 * For Butterworth: N ≥ log10((10^{-α_s/10}-1)/(10^{α_p/10}-1)) / (2·log10(ω_s/ω_p))
 *
 * @param spec      Filter specification
 * @param prototype IIR prototype type
 * @return          Estimated IIR order
 */
size_t order_estimate_iir(const filter_spec_t *spec, iir_prototype_t prototype);

#ifdef __cplusplus
}
#endif

#endif /* FILTER_DESIGN_H */
