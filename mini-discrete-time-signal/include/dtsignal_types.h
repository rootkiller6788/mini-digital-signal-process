/**
 * @file dtsignal_types.h
 * @brief Discrete-Time Signal Processing — Core Type Definitions
 *
 * Reference: Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed, 2010
 *            Proakis & Manolakis, "Digital Signal Processing", 4th ed, 2006
 *
 * This header defines the fundamental data structures used throughout the
 * discrete-time signal processing library. Every structure maps directly to
 * a well-defined mathematical object from discrete-time signal theory.
 *
 * @defgroup L1-Definitions Core Definitions
 * - Discrete-time signal: a sequence x[n] defined for integer n
 * - Energy signal: finite total energy E = Σ|x[n]|²
 * - Power signal: finite average power P = lim (1/(2N+1)) Σ|x[n]|²
 * - Unit sample (impulse): δ[n] = 1 for n=0, 0 otherwise
 * - Unit step: u[n] = 1 for n≥0, 0 otherwise
 * - Stable system: BIBO stable iff Σ|h[n]| < ∞
 * - Causal system: output depends only on present and past inputs
 *
 * @defgroup L2-CoreConcepts Core Concepts
 * - Linearity: T{ax₁+bx₂} = aT{x₁}+bT{x₂}
 * - Time-invariance: y[n-n₀] = T{x[n-n₀]}
 * - Convolution sum: y[n] = Σx[k]h[n-k]
 * - Z-transform: X(z) = Σx[n]z^{-n}
 * - DTFT: X(e^{jω}) = Σx[n]e^{-jωn}
 * - Sampling: x[n] = x_c(nT)
 */

#ifndef DTSIGNAL_TYPES_H
#define DTSIGNAL_TYPES_H

#include <stddef.h>
#include <stdint.h>
#include <complex.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L1: Discrete-Time Signal — Fundamental Data Types
 * ============================================================================ */

/**
 * @brief Real-valued discrete-time signal (sequence)
 *
 * Represents a finite-length sequence x[n] for n = 0, 1, ..., length-1.
 * For mathematical convenience, the sequence is implicitly zero outside
 * its defined range (zero-padded model).
 *
 * Mathematical model: x: Z → R, where x[n] = 0 for n < 0 or n ≥ length
 */
typedef struct {
    double *data;
    int     length;
} dtsignal_real_t;

/**
 * @brief Complex-valued discrete-time signal (sequence)
 *
 * Represents x[n] = x_r[n] + j·x_i[n].
 * Essential for frequency-domain analysis and analytic signals.
 */
typedef struct {
    double complex *data;
    int             length;
} dtsignal_complex_t;

/**
 * @brief Index range specification
 *
 * Defines a contiguous range of integer indices [start, end] inclusive.
 */
typedef struct {
    int start;
    int end;
} dtsignal_index_range_t;

/**
 * @brief Sampling parameters
 *
 * Captures the relationship between discrete-time index n and
 * continuous time t = n·Ts = n/fs.
 *
 * Key relationships:
 *   Ts = 1/fs
 *   ω (digital, rad/sample) = Ω (analog, rad/s) · Ts
 */
typedef struct {
    double fs;
    double Ts;
} dtsignal_sampling_info_t;

/**
 * @brief Filter coefficients for difference equation
 *
 * Represents the linear constant-coefficient difference equation (LCCDE):
 *   Σ a_k·y[n-k] = Σ b_k·x[n-k], with a[0] normalized to 1.0
 *
 * Transfer function: H(z) = B(z)/A(z) = Σb_k·z^{-k} / Σa_k·z^{-k}
 */
typedef struct {
    double *b;
    double *a;
    int     nb;
    int     na;
} dtsignal_filter_coeff_t;

/**
 * @brief Pole-zero representation of a rational system function
 *
 * H(z) = g · Π(1 - z_k·z^{-1}) / Π(1 - p_k·z^{-1})
 *
 * BIBO stability condition: all |p_k| < 1
 */
typedef struct {
    double complex *zeros;
    double complex *poles;
    int     nzeros;
    int     npoles;
    double  gain;
} dtsignal_pole_zero_t;

/**
 * @brief Window function type enumeration
 *
 * Key figures of merit for N-point windows:
 *   Rectangular: main lobe 4π/N,  peak side lobe -13.3 dB
 *   Hann:        main lobe 8π/N,  peak side lobe -31.5 dB
 *   Hamming:     main lobe 8π/N,  peak side lobe -42.7 dB
 *   Blackman:    main lobe 12π/N, peak side lobe -58.1 dB
 *   Kaiser(β):   tunable via β parameter
 */
typedef enum {
    WINDOW_RECTANGULAR = 0,
    WINDOW_HANN        = 1,
    WINDOW_HAMMING     = 2,
    WINDOW_BLACKMAN    = 3,
    WINDOW_KAISER      = 4,
    WINDOW_BARTLETT    = 5,
    WINDOW_FLATTOP     = 6
} dtsignal_window_type_t;

/**
 * @brief Quantization model parameters
 *
 * For B-bit uniform quantization with full-scale range [-Vfs, +Vfs]:
 *   Δ = 2·Vfs / 2^B
 *   σ_e² = Δ²/12  (quantization noise power)
 *   SNR ≈ 6.02·B + 1.76 dB
 */
typedef struct {
    int     bits;
    double  full_scale;
    double  delta;
    double  noise_var;
} dtsignal_quantizer_t;

/**
 * @brief LTI system classification
 */
typedef struct {
    bool is_stable;
    bool is_causal;
    bool is_fir;
    bool is_minimum_phase;
    bool is_linear_phase;
    bool is_allpass;
    double group_delay;
} dtsignal_system_class_t;

/**
 * @brief Convolution result descriptor
 */
typedef struct {
    double *data;
    int     length;
} dtsignal_conv_result_t;

/**
 * @brief DTFT evaluation result at a single frequency
 */
typedef struct {
    double  omega;
    double complex value;
    double  magnitude;
    double  magnitude_db;
    double  phase;
} dtsignal_dtft_point_t;

/**
 * @brief Nyquist sampling analysis result
 */
typedef struct {
    double  f_max;
    double  nyquist_rate;
    double  nyquist_freq;
    bool    is_undersampled;
    double  aliasing_margin;
} dtsignal_nyquist_result_t;

/**
 * @brief DFT computation result
 */
typedef struct {
    double complex *data;
    int     N;
} dtsignal_dft_result_t;

/**
 * @brief Error codes
 */
typedef enum {
    DTSIGNAL_OK           =  0,
    DTSIGNAL_ERR_NULL     = -1,
    DTSIGNAL_ERR_LENGTH   = -2,
    DTSIGNAL_ERR_ALLOC    = -3,
    DTSIGNAL_ERR_DOMAIN   = -4,
    DTSIGNAL_ERR_RANGE    = -5,
    DTSIGNAL_ERR_CONVERGE = -6,
    DTSIGNAL_ERR_SHAPE    = -7
} dtsignal_status_t;

#ifdef __cplusplus
}
#endif

#endif /* DTSIGNAL_TYPES_H */
