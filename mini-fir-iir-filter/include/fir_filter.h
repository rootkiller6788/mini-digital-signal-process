/**
 * @file fir_filter.h
 * @brief Finite Impulse Response (FIR) filter data structures and API
 *
 * Reference: Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed, Ch. 7
 *
 * FIR filters have transfer function H(z) = sum_{k=0}^{N-1} b_k * z^{-k}
 * All poles at z=0 → inherently stable → always BIBO stable.
 *
 * @defgroup L1-Definitions
 * - FIR filter: H(z) = b_0 + b_1*z^{-1} + ... + b_{N-1}*z^{-(N-1)}
 * - Filter order N: number of taps (coefficients)
 * - Impulse response h[n]: finite-length sequence, h[n]=0 for n>=N
 * - Linear phase: h[n] = ±h[N-1-n] (symmetric) or h[n] = ±-h[N-1-n] (antisymmetric)
 *
 * @defgroup L2-CoreConcepts
 * - Linear Phase FIR Types I-IV
 * - Group delay: constant = (N-1)/2 for linear phase filters
 * - Zero locations: reciprocal pairs for linear-phase FIR
 * - Windowing method for design
 */

#ifndef FIR_FILTER_H
#define FIR_FILTER_H

#include <stddef.h>
#include <stdint.h>
#include <complex.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L1: Core Type Definitions
 * ============================================================================ */

/**
 * @brief FIR filter linear-phase type classification
 *
 * Type I:   Symmetric impulse response, odd length  → H(ω) general
 * Type II:  Symmetric impulse response, even length → H(π)=0
 * Type III: Antisymmetric impulse response, odd length → H(0)=0, H(π)=0
 * Type IV:  Antisymmetric impulse response, even length → H(0)=0
 */
typedef enum {
    FIR_TYPE_I   = 0,  /**< Symmetric, N odd: no frequency restrictions */
    FIR_TYPE_II  = 1,  /**< Symmetric, N even: H(π) = 0 */
    FIR_TYPE_III = 2,  /**< Antisymmetric, N odd: H(0)=H(π)=0, 90° phase shift */
    FIR_TYPE_IV  = 3,  /**< Antisymmetric, N even: H(0)=0, 90° phase shift */
    FIR_TYPE_UNKNOWN = -1
} fir_linear_phase_type_t;

/**
 * @brief Filter specification for FIR design
 *
 * Maps to the canonical filter specification used across all design methods.
 * Passband edge ω_p, stopband edge ω_s (normalized, 0 to π=Nyquist).
 * Ripple in dB; transition width Δω = ω_s - ω_p.
 */
typedef struct {
    double wp;              /**< Passband edge frequency (rad/sample, 0 to π) */
    double ws;              /**< Stopband edge frequency (rad/sample, 0 to π) */
    double passband_ripple_db;  /**< Maximum passband ripple in dB */
    double stopband_atten_db;   /**< Minimum stopband attenuation in dB */
    double sample_rate;     /**< Sample rate in Hz (for absolute frequency conversion) */
} fir_spec_t;

/**
 * @brief FIR filter representation
 *
 * Stores filter coefficients b[0..N-1] and metadata.
 * For linear-phase filters, coefficients stored fully (not folded)
 * to permit direct convolution computation.
 */
typedef struct {
    double *b;              /**< Filter coefficients (impulse response), length N */
    size_t  N;              /**< Filter order: number of coefficients/taps */
    double  gain;           /**< Overall filter gain (DC gain for lowpass) */
    fir_linear_phase_type_t phase_type; /**< Linear phase classification */
    double  group_delay;    /**< Group delay in samples (N-1)/2 for linear-phase */
} fir_filter_t;

/**
 * @brief State buffer for block-based FIR filtering
 *
 * Maintains overlap-add state for processing long signals in blocks.
 * state_len = N - 1, stores previous input samples.
 */
typedef struct {
    double *state;          /**< Overlap buffer, length state_len = N-1 */
    size_t  state_len;      /**< Length of state buffer */
    size_t  state_pos;      /**< Current write position (circular) */
} fir_state_t;

/* ============================================================================
 * L2: Window Function Types — used in FIR design by window method
 * ============================================================================ */

/**
 * @brief Window functions for FIR filter design
 *
 * Each window provides different trade-off between main-lobe width (transition
 * bandwidth) and side-lobe level (stopband attenuation).
 *
 * Reference: Harris, F.J. "On the Use of Windows for Harmonic Analysis", Proc. IEEE 1978
 */
typedef enum {
    WINDOW_RECTANGULAR = 0,  /**< w[n]=1, narrowest main lobe, -13 dB sidelobe */
    WINDOW_HANN        = 1,  /**< Hann (Hanning), -31.5 dB sidelobe */
    WINDOW_HAMMING     = 2,  /**< Hamming, -42.7 dB sidelobe, minimized first sidelobe */
    WINDOW_BLACKMAN    = 3,  /**< Blackman, -58 dB sidelobe */
    WINDOW_KAISER      = 4,  /**< Kaiser, parameterized by β for customizable trade-off */
    WINDOW_BARTLETT    = 5,  /**< Bartlett (triangular), -25 dB sidelobe */
    WINDOW_FLATTOP     = 6,  /**< Flat-top, minimal scalloping loss, -93 dB sidelobe */
    WINDOW_NUTTALL     = 7,  /**< Nuttall 4-term, -98 dB sidelobe */
} window_type_t;

/* ============================================================================
 * L3 & L5: Core Filter Operations
 * ============================================================================ */

/**
 * @brief Compute single output sample via direct convolution
 *
 * y[n] = sum_{k=0}^{N-1} b[k] * x[n-k]
 *
 * @param f    FIR filter
 * @param x    Input signal array (of length >= f->N, centered so x[0] is current)
 * @return     Filtered output sample y[n]
 *
 * Complexity: O(N) per sample
 */
double fir_direct_sample(const fir_filter_t *f, const double *x);

/**
 * @brief Block convolution: filter entire signal block
 *
 * y[n] = sum_{k=0}^{N-1} b[k] * x[n-k]  for n = 0..block_len-1
 *
 * @param f          FIR filter
 * @param x          Input signal (length block_len)
 * @param y          Output signal (length block_len, pre-allocated)
 * @param block_len  Number of samples to process
 *
 * Complexity: O(N * block_len)
 */
void fir_direct_block(const fir_filter_t *f, const double *x,
                      double *y, size_t block_len);

/**
 * @brief FIR filtering with state (overlap-add for streaming)
 *
 * Maintains overlap buffer between calls for continuous streaming operation.
 *
 * @param f          FIR filter
 * @param st         State buffer (initialized to zeros on first call)
 * @param x          Input signal block
 * @param y          Output signal block (pre-allocated, length block_len)
 * @param block_len  Block length
 *
 * Complexity: O(N * block_len)
 */
void fir_streaming(fir_filter_t *f, fir_state_t *st,
                   const double *x, double *y, size_t block_len);

/**
 * @brief Frequency response at a single normalized frequency
 *
 * H(e^{jω}) = sum_{k=0}^{N-1} b[k] * e^{-jωk}
 *
 * @param f      FIR filter
 * @param omega  Normalized frequency (rad/sample, 0 to π)
 * @return       Complex frequency response H(e^{jω})
 *
 * Complexity: O(N)
 */
double complex fir_frequency_response(const fir_filter_t *f, double omega);

/**
 * @brief Compute full magnitude response over frequency grid
 *
 * @param f       FIR filter
 * @param mag     Output magnitude array (pre-allocated, length n_pts)
 * @param phase   Output phase array (pre-allocated, length n_pts), NULL if not needed
 * @param n_pts   Number of frequency points (e.g., 1024)
 *
 * Complexity: O(N * n_pts)
 */
void fir_magnitude_response(const fir_filter_t *f, double *mag, double *phase,
                            size_t n_pts);

/**
 * @brief Compute group delay τ(ω) = -dφ(ω)/dω
 *
 * For linear-phase FIR: τ(ω) = (N-1)/2 constant.
 * For non-linear-phase: computed via numerical differentiation.
 *
 * @param f       FIR filter
 * @param delay   Output group delay array (pre-allocated, length n_pts)
 * @param n_pts   Number of frequency points
 *
 * Complexity: O(N * n_pts)
 */
void fir_group_delay(const fir_filter_t *f, double *delay, size_t n_pts);

/* ============================================================================
 * L5: FIR Filter Design Methods
 * ============================================================================ */

/**
 * @brief Design FIR filter by window method
 *
 * Steps:
 *   1. Compute ideal impulse response h_d[n] (e.g., sinc for lowpass)
 *   2. Truncate/multiply by window w[n]
 *   3. Apply delay shift for causality
 *
 * Result: h[n] = h_d[n - (N-1)/2] * w[n],  n = 0..N-1
 *
 * @param spec   Filter specification
 * @param N      Filter order (number of taps)
 * @param wtype  Window type
 * @param beta   Kaiser window β parameter (only used for WINDOW_KAISER)
 * @return       Designed FIR filter (caller must free with fir_free)
 *
 * Complexity: O(N)
 */
fir_filter_t *fir_design_window(const fir_spec_t *spec, size_t N,
                                window_type_t wtype, double beta);

/**
 * @brief Design FIR filter by frequency sampling method
 *
 * Samples desired frequency response at N equally-spaced points and
 * computes IDFT to obtain filter coefficients.
 *
 * H[k] = H_d(e^{j·2πk/N})  →  h[n] = IDFT{H[k]}
 *
 * @param H_desired  Desired frequency response samples (length N)
 * @param N          Number of frequency samples (= filter order)
 * @return           Designed FIR filter (caller must free)
 *
 * Complexity: O(N^2) using direct DFT, O(N log N) if FFT available
 */
fir_filter_t *fir_design_freq_sampling(const double complex *H_desired, size_t N);

/**
 * @brief Design lowpass FIR filter using Parks-McClellan (Remez exchange)
 *
 * Optimal equiripple design per Chebyshev approximation criterion.
 * Minimizes maximum error in passband and stopband.
 *
 * Reference: Parks & McClellan, "Chebyshev Approximation for Nonrecursive
 *            Digital Filters", IEEE Trans. CT, 1972
 *
 * @param spec    Filter specification
 * @param N       Filter order
 * @param weights Array of 2 weights: [passband_weight, stopband_weight]
 * @return        Designed FIR filter (caller must free), NULL on failure
 *
 * Complexity: O(N^2) per iteration (Remez exchange)
 */
fir_filter_t *fir_design_parks_mcclellan(const fir_spec_t *spec, size_t N,
                                         const double weights[2]);

/* ============================================================================
 * L6: Specialized FIR Designs
 * ============================================================================ */

/**
 * @brief Design a Hilbert transformer (90° phase shift)
 *
 * h[n] = { 0         for n = (N-1)/2 (center tap)
 *        { 2/π * sin²(π(n-(N-1)/2)/2) / (n-(N-1)/2)  otherwise
 *
 * Produces analytic signal when combined with original (I/Q).
 * Used in SSB modulation, instantaneous frequency estimation.
 *
 * @param N  Filter order (must be odd for Type III, even for Type IV)
 * @return   FIR Hilbert transformer
 */
fir_filter_t *fir_design_hilbert(size_t N);

/**
 * @brief Design a differentiator (ideal derivative in discrete time)
 *
 * h[n] = { 0                         for n = (N-1)/2
 *        { cos(π(n-(N-1)/2)) / (n-(N-1)/2)  otherwise
 *
 * Amplitude response |H(ω)| ≈ ω for 0 ≤ ω ≤ π.
 *
 * @param N  Filter order (even recommended for Type IV)
 * @return   FIR differentiator filter
 */
fir_filter_t *fir_design_differentiator(size_t N);

/**
 * @brief Design a half-band FIR filter (efficient decimation/interpolation)
 *
 * Nearly half the coefficients are zero. ω_p + ω_s = π.
 * Used in multirate DSP for factor-2 decimation/interpolation.
 *
 * @param N     Filter order (must be odd)
 * @param delta Passband/stopband ripple
 * @return      Half-band FIR filter
 */
fir_filter_t *fir_design_halfband(size_t N, double delta);

/* ============================================================================
 * Memory management
 * ============================================================================ */

/**
 * @brief Allocate a new FIR filter with given order
 *
 * @param N  Number of coefficients
 * @return   Allocated FIR filter (coefficients zeroed, call fir_free to release)
 */
fir_filter_t *fir_alloc(size_t N);

/**
 * @brief Free FIR filter and all associated memory
 */
void fir_free(fir_filter_t *f);

/**
 * @brief Allocate state buffer for streaming FIR filtering
 *
 * @param N  Filter order
 * @return   Allocated state (zeroed)
 */
fir_state_t *fir_state_alloc(size_t N);

/**
 * @brief Free state buffer
 */
void fir_state_free(fir_state_t *st);

/**
 * @brief Reset state buffer to zero
 */
void fir_state_reset(fir_state_t *st);

/* ============================================================================
 * Utility functions
 * ============================================================================ */

/**
 * @brief Classify the linear phase type of an FIR filter from its coefficients
 *
 * Checks symmetry: h[n] == h[N-1-n]  → Type I or II
 *           antisym: h[n] == -h[N-1-n] → Type III or IV
 *
 * @param f  FIR filter
 * @return   Linear phase type classification
 */
fir_linear_phase_type_t fir_classify_phase_type(const fir_filter_t *f);

/**
 * @brief Compute the impulse response energy (Parseval: sum h[n]²)
 *
 * @param f  FIR filter
 * @return   sum_{n=0}^{N-1} h[n]²
 */
double fir_energy(const fir_filter_t *f);

/**
 * @brief Estimate required FIR filter order for window method
 *
 * Kaiser's formula: N ≈ (-20 log10(sqrt(δ_p·δ_s)) - 13) / (14.6·Δω/2π) + 1
 *
 * @param spec  Filter specification
 * @return      Estimated filter order
 */
size_t fir_estimate_order_kaiser(const fir_spec_t *spec);

/**
 * @brief Compute window coefficients
 *
 * Generates window w[n] for n = 0..N-1 according to the specified type.
 *
 * @param w      Output window array (pre-allocated, length N)
 * @param N      Window length
 * @param wtype  Window type
 * @param beta   Kaiser β (only when wtype == WINDOW_KAISER)
 *
 * Reference equations:
 *   Rectangular: w[n] = 1
 *   Hann:   w[n] = 0.5 - 0.5*cos(2πn/(N-1))
 *   Hamming: w[n] = 0.54 - 0.46*cos(2πn/(N-1))
 *   Blackman: w[n] = 0.42 - 0.5*cos(2πn/(N-1)) + 0.08*cos(4πn/(N-1))
 *   Kaiser: w[n] = I₀(β·√(1-(2n/(N-1)-1)²)) / I₀(β)
 */
void fir_compute_window(double *w, size_t N, window_type_t wtype, double beta);

#ifdef __cplusplus
}
#endif

#endif /* FIR_FILTER_H */
