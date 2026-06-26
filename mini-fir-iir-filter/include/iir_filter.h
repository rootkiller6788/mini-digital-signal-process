/**
 * @file iir_filter.h
 * @brief Infinite Impulse Response (IIR) filter data structures and API
 *
 * Reference: Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed, Ch. 7
 *
 * IIR transfer function (rational):
 *   H(z) = (b₀ + b₁z⁻¹ + ... + b_M z⁻ᴹ) / (1 + a₁z⁻¹ + ... + a_N z⁻ᴺ)
 *        = B(z) / A(z)
 *
 * Poles at roots of A(z). For stability: all poles must be inside unit circle.
 *
 * @defgroup L1-Definitions
 * - IIR filter: rational transfer function with poles
 * - Difference equation: y[n] = Σb_k·x[n-k] - Σa_k·y[n-k]
 * - Direct Form I/II: canonical implementation structures
 * - Second-Order Section (SOS): cascade of biquads, preferred for numerical reasons
 * - Pole/Zero: roots of denominator/numerator polynomials
 *
 * @defgroup L2-CoreConcepts
 * - Stability condition: all poles |p_k| < 1
 * - Minimum phase: all poles and zeros inside unit circle
 * - Allpass: |H(e^{jω})| = 1 for all ω
 */

#ifndef IIR_FILTER_H
#define IIR_FILTER_H

#include <stddef.h>
#include <complex.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L1: Core Type Definitions
 * ============================================================================ */

/**
 * @brief Analog prototype filter types used for IIR design
 *
 * These are the continuous-time prototypes from which digital IIR filters
 * are derived via bilinear transform or impulse invariance.
 */
typedef enum {
    IIR_BUTTERWORTH    = 0,  /**< Maximally flat magnitude in passband */
    IIR_CHEBYSHEV_I    = 1,  /**< Equiripple in passband, monotonic in stopband */
    IIR_CHEBYSHEV_II   = 2,  /**< Monotonic in passband, equiripple in stopband */
    IIR_ELLIPTIC       = 3,  /**< Equiripple in both passband and stopband (Cauer) */
    IIR_BESSEL         = 4,  /**< Maximally flat group delay (not magnitude) */
} iir_prototype_t;

/**
 * @brief IIR filter representation — Direct Form coefficients
 *
 * Stores numerator coefficients b[0..M] and denominator a[0..N] with a[0]=1.
 * Transfer function: H(z) = (b_0+b_1*z^{-1}+..) / (1+a_1*z^{-1}+..)
 */
typedef struct {
    double *b;              /**< Numerator coefficients, length M+1 */
    double *a;              /**< Denominator coefficients, length N+1, a[0]=1 */
    size_t  M;              /**< Numerator order */
    size_t  N;              /**< Denominator order (also called filter order) */
    double  gain;           /**< Overall gain factor */
    int     is_stable;      /**< 1 if all poles inside unit circle, else 0 */
} iir_df_t;

/**
 * @brief Single second-order section (biquad)
 *
 * H_k(z) = (b0_k + b1_k*z^{-1} + b2_k*z^{-2}) / (1 + a1_k*z^{-1} + a2_k*z^{-2})
 *
 * Cascade of SOS is preferred for higher-order IIR filters due to:
 * - Better numerical stability (smaller dynamic range per section)
 * - Simpler stability monitoring (check each biquad individually)
 * - Natural pairing of complex-conjugate poles
 */
typedef struct {
    double b0, b1, b2;      /**< Numerator coefficients */
    double a1, a2;          /**< Denominator coefficients (a0 = 1 implicit) */
    double gain;            /**< Per-section gain */
} iir_sos_t;

/**
 * @brief IIR filter in cascade-of-sos form
 *
 * H(z) = gain * ∏_{k=0}^{nsos-1} H_k(z)
 */
typedef struct {
    iir_sos_t *sos;         /**< Array of second-order sections */
    size_t     nsos;        /**< Number of SOS sections */
    double     overall_gain;/**< Overall gain factor */
} iir_sos_filter_t;

/**
 * @brief IIR filter states for streaming processing
 *
 * Direct Form II transposed is typically used for state storage
 * since it requires only max(M,N) delay elements.
 */
typedef struct {
    double *w;              /**< Delay-line states, length max(M,N)+1 */
    size_t  state_len;      /**< Number of delay elements */
} iir_state_t;

/* ============================================================================
 * @defgroup L2: Filter specification for IIR design
 * ============================================================================ */

/**
 * @brief IIR filter design specification
 *
 * Analogous to fir_spec_t but includes filter type (LP/HP/BP/BS)
 * and prototype selection.
 */
typedef enum {
    FILT_LOWPASS  = 0,
    FILT_HIGHPASS = 1,
    FILT_BANDPASS = 2,
    FILT_BANDSTOP = 3,
} filter_type_t;

typedef struct {
    filter_type_t ftype;       /**< Lowpass/Highpass/Bandpass/Bandstop */
    double wp1, wp2;           /**< Passband edge(s) in rad/sample (wp2 only for BP/BS) */
    double ws1, ws2;           /**< Stopband edge(s) in rad/sample */
    double passband_ripple_db; /**< Max passband ripple dB */
    double stopband_atten_db;  /**< Min stopband attenuation dB */
    double sample_rate;        /**< Sample rate in Hz */
    iir_prototype_t prototype; /**< Analog prototype type */
} iir_spec_t;

/* ============================================================================
 * L3 & L5: Core IIR Operations
 * ============================================================================ */

/**
 * @brief Direct Form I single-sample filtering
 *
 * y[n] = Σ_{k=0}^{M} b_k·x[n-k] - Σ_{k=1}^{N} a_k·y[n-k]
 *
 * This is the textbook difference equation, directly implemented.
 *
 * @param f  IIR filter (direct form)
 * @param x  Input sample history (x[0] = current, length M+1)
 * @param y  Output sample history (y[-1] = most recent, length N)
 * @return   y[n]
 *
 * Complexity: O(M+N) per sample
 */
double iir_df1_sample(const iir_df_t *f, const double *x, const double *y);

/**
 * @brief Direct Form II transposed — the preferred streaming form
 *
 * w[n] = x[n] - Σ_{k=1}^{N} a_k·w[n-k]
 * y[n] = Σ_{k=0}^{M} b_k·w[n-k]
 *
 * Requires only max(M,N) delay elements.
 *
 * @param f     IIR filter
 * @param st    Filter state (internal delay line)
 * @param x_in  Current input sample
 * @return      Filtered output sample
 *
 * Complexity: O(M+N) per sample
 */
double iir_df2t_sample(iir_df_t *f, iir_state_t *st, double x_in);

/**
 * @brief Process a block of samples through IIR SOS filter
 *
 * Processes all SOS sections in cascade for each sample.
 *
 * @param sf         SOS filter
 * @param x          Input signal block
 * @param y          Output signal block (pre-allocated, length block_len)
 * @param block_len  Number of samples
 *
 * Complexity: O(nsos * block_len)
 */
void iir_sos_block(const iir_sos_filter_t *sf, const double *x,
                   double *y, size_t block_len);

/**
 * @brief Frequency response of IIR filter at a single frequency
 *
 * H(e^{jω}) = B(e^{jω}) / A(e^{jω})
 *           = Σ b_k e^{-jωk} / (1 + Σ a_k e^{-jωk})
 *
 * For SOS form, compute product of biquad responses.
 *
 * @param f      IIR filter (direct form)
 * @param omega  Normalized frequency (rad/sample)
 * @return       Complex frequency response
 */
double complex iir_frequency_response(const iir_df_t *f, double omega);

/**
 * @brief Frequency response of SOS filter at a single frequency
 */
double complex iir_sos_frequency_response(const iir_sos_filter_t *sf, double omega);

/**
 * @brief Compute magnitude response over frequency grid
 *
 * @param f      IIR filter
 * @param mag    Output magnitude (pre-allocated, n_pts)
 * @param phase  Output phase in radians (pre-allocated, n_pts), NULL if not needed
 * @param n_pts  Number of frequency points
 */
void iir_magnitude_response(const iir_df_t *f, double *mag, double *phase, size_t n_pts);

/**
 * @brief Compute group delay of IIR filter
 *
 * τ(ω) = -dφ(ω)/dω computed via derivative of the unwrapped phase.
 *
 * @param f      IIR filter
 * @param delay  Output group delay array (pre-allocated, n_pts)
 * @param n_pts  Number of frequency points
 */
void iir_group_delay(const iir_df_t *f, double *delay, size_t n_pts);

/* ============================================================================
 * L5: IIR Filter Design Methods
 * ============================================================================ */

/**
 * @brief Design IIR filter via bilinear transform
 *
 * Steps:
 *   1. Pre-warp critical frequencies: Ω = 2/T · tan(ω/2)
 *   2. Design analog prototype H_a(s) with pre-warped frequencies
 *   3. Apply bilinear transform: s = 2/T · (1-z^{-1})/(1+z^{-1})
 *
 * Pre-warping compensates for the nonlinear frequency mapping of the bilinear
 * transform, ensuring the digital filter meets specifications at the correct
 * frequencies.
 *
 * @param spec  IIR filter specification
 * @return      IIR filter in direct form, NULL on failure
 */
iir_df_t *iir_design_bilinear(const iir_spec_t *spec);

/**
 * @brief Design IIR filter via impulse invariance method
 *
 * Samples the analog impulse response: h[n] = T · h_a(nT)
 * This preserves the impulse response shape but suffers from aliasing.
 * Only suitable for lowpass/bandpass filters where H_a(s) is bandlimited.
 *
 * @param spec  IIR filter specification
 * @return      IIR filter in direct form
 */
iir_df_t *iir_design_impulse_invariance(const iir_spec_t *spec);

/**
 * @brief Convert direct-form IIR to cascade of second-order sections
 *
 * Decomposes a high-order IIR filter into biquads by:
 *   1. Finding poles and zeros of H(z)
 *   2. Pairing complex-conjugate poles into real-coefficient biquads
 *   3. Ordering sections for optimal SNR (typically by increasing pole radius)
 *
 * @param df  Direct-form IIR filter
 * @return    SOS filter, NULL on failure
 */
iir_sos_filter_t *iir_df_to_sos(const iir_df_t *df);

/* ============================================================================
 * L3: Pole-Zero Analysis
 * ============================================================================ */

/**
 * @brief Find poles of an IIR filter
 *
 * Computes roots of denominator polynomial A(z) = 1 + Σ a_k z^{-k} = 0.
 * Multiplying by z^N: z^N + a_1 z^{N-1} + ... + a_N = 0
 *
 * For order > 4: uses iterative eigenvalue method (companion matrix).
 * For order ≤ 4: uses analytical formulas.
 * For order 2: quadratic formula with careful handling of near-double roots.
 *
 * @param f      IIR filter
 * @param poles  Output complex array (pre-allocated, length f->N)
 * @return       Number of poles found within unit circle
 *
 * Complexity: O(N³) for eigenvalue method
 */
size_t iir_find_poles(const iir_df_t *f, double complex *poles);

/**
 * @brief Find zeros of an IIR filter
 *
 * Computes roots of numerator polynomial B(z) = Σ b_k z^{-k} = 0.
 *
 * @param f      IIR filter
 * @param zeros  Output complex array (pre-allocated, length f->M)
 * @return       Number of zeros found
 */
size_t iir_find_zeros(const iir_df_t *f, double complex *zeros);

/**
 * @brief Check IIR filter stability
 *
 * A causal IIR filter is BIBO stable iff all poles lie strictly inside
 * the unit circle (|p_k| < 1). Uses the Schur-Cohn or Jury stability test
 * without explicitly computing poles when possible.
 *
 * @param f  IIR filter
 * @return   1 if stable, 0 if unstable
 *
 * Reference: Jury, E.I. "Theory and Application of the z-Transform Method", 1964
 */
int iir_is_stable(const iir_df_t *f);

/* ============================================================================
 * L6: Specialized IIR Designs
 * ============================================================================ */

/**
 * @brief Design allpass IIR filter for group delay equalization
 *
 * H_ap(z) = (z^{-N} + a_1 z^{-(N-1)} + ... + a_N) / (1 + a_1 z^{-1} + ... + a_N z^{-N})
 *
 * |H(e^{jω})| = 1 for all ω. Used to equalize group delay of other filters.
 *
 * @param N      Filter order
 * @param pole_radius  Distance of poles from origin (0 < r < 1)
 * @param pole_angle   Angle of poles in radians
 * @return       Allpass IIR filter
 */
iir_df_t *iir_design_allpass(size_t N, double pole_radius, double pole_angle);

/**
 * @brief Design comb filter (notch at multiples of fundamental frequency)
 *
 * H(z) = (1 - z^{-D}) / (1 - α·z^{-D})
 *
 * Creates notches at f = k·fs/D for k = 0, 1, ...
 *
 * @param D      Delay (notch spacing = fs/D)
 * @param alpha  Feedback coefficient (0 < α < 1, controls notch width)
 * @return       Comb filter (D-th order IIR)
 */
iir_df_t *iir_design_comb(size_t D, double alpha);

/**
 * @brief Design resonator (bandpass with single complex-conjugate pole pair)
 *
 * H(z) = G · (1 - z^{-2}) / (1 - 2r·cos(θ)·z^{-1} + r²·z^{-2})
 *
 * Center frequency: ω₀ = θ rad/sample
 * 3-dB bandwidth:  BW ≈ (1-r)/π · fs  (for r close to 1)
 *
 * @param center_freq  Center frequency in Hz
 * @param bandwidth    -3 dB bandwidth in Hz
 * @param fs           Sample rate in Hz
 * @return             Resonator IIR filter
 */
iir_df_t *iir_design_resonator(double center_freq, double bandwidth, double fs);

/* ============================================================================
 * Memory management
 * ============================================================================ */

iir_df_t *iir_df_alloc(size_t M, size_t N);
void iir_df_free(iir_df_t *f);
iir_sos_filter_t *iir_sos_alloc(size_t nsos);
void iir_sos_free(iir_sos_filter_t *sf);
iir_state_t *iir_state_alloc(size_t order);
void iir_state_free(iir_state_t *st);
void iir_state_reset(iir_state_t *st);

/* ============================================================================
 * Utility: Compute frequency pre-warping for bilinear transform
 * ============================================================================ */

/**
 * @brief Pre-warp analog frequency for bilinear transform
 *
 * Ω_a = (2/T) · tan(ω_d/2)  where T = 1/fs
 * or  Ω_a = 2·fs · tan(ω_d/2)
 *
 * Without pre-warping, the bilinear transform compresses the entire
 * jΩ axis onto the unit circle, causing frequency warping.
 *
 * @param w_digital  Digital frequency (rad/sample)
 * @param fs         Sample rate (Hz)
 * @return           Pre-warped analog frequency (rad/s)
 */
double iir_prewarp(double w_digital, double fs);

/**
 * @brief Inverse pre-warp: from analog back to digital
 *
 * ω_d = 2 · atan(Ω_a / (2·fs))
 */
double iir_prewarp_inverse(double w_analog, double fs);

#ifdef __cplusplus
}
#endif

#endif /* IIR_FILTER_H */
