/**
 * @file dsp_fixed_point.h
 * @brief Fixed-Point Arithmetic for DSP Processors ? Q-Format Representations
 *
 * Reference: Kuo & Gan, "Digital Signal Processors", Ch. 3 (Fixed-Point DSP)
 *            ARM, "IQmath Library Users Guide", 2012
 *            Texas Instruments, "TMS320C64x DSP Library Programmer's Reference"
 *
 * Fixed-point DSP processors represent real numbers using integer arithmetic.
 * The Q-format Qm.n uses m integer bits (including sign) and n fractional bits.
 * Total word width = m + n. For a 16-bit signed word: Q1.15, Q3.13, Q15.0, etc.
 *
 * @defgroup L1-Definitions
 * - Q-format: Qm.n representation with m integer + n fractional bits
 * - Fixed-point dynamic range: 20*log10(2^(m-1)) ~= 6.02*(m-1) dB for signed
 * - Quantization step: q = 2^(-n), smallest representable value
 * - Quantization error: +/-q/2 uniform, variance sigma^2 = q^2/12
 * - Saturation: overflow handling by clamping to maximum representable value
 *
 * @defgroup L2-CoreConcepts
 * - Fixed-point vs. floating-point trade-off (cost, power, precision)
 * - Q-format conversion and alignment for arithmetic operations
 * - Rounding modes: truncation, round-to-nearest, convergent rounding
 * - Overflow modes: wrap-around vs. saturation
 * - Block floating-point: shared exponent for a block of samples
 *
 * @defgroup L3-MathStructures
 * - Fixed-point addition: align Q-formats, add, then saturate
 * - Fixed-point multiplication: product has Q(2m).(2n) format, need rescale
 * - MAC accumulation: extended-precision accumulator prevents intermediate overflow
 * - Quantization noise model: additive white noise, sigma^2 = q^2/12 per quantization
 */

#ifndef DSP_FIXED_POINT_H
#define DSP_FIXED_POINT_H

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L1: Q-Format Type Definitions
 * ============================================================================ */

/**
 * @brief Q-format descriptor
 *
 * Qm.n means m integer bits (including sign bit) and n fractional bits.
 * Total bits = m + n. For signed numbers, range = [-2^(m-1), 2^(m-1) - 2^(-n)].
 *
 * Common DSP formats:
 *   Q1.15  (16-bit signed): range [-1, 0.999969], resolution 2^(-15) ~= 3.05e-5
 *   Q1.31  (32-bit signed): range [-1, 0.9999999995], resolution 2^(-31) ~= 4.66e-10
 *   Q3.13  (16-bit): range [-4, 3.999878], used for signals with +/-4 dynamic range
 *   Q15.0  (16-bit): standard 16-bit integer
 */
typedef struct {
    int     m;              /**< Number of integer bits (including sign for signed) */
    int     n;              /**< Number of fractional bits */
    int     total_bits;     /**< Total word width: m + n */
    bool    is_signed;      /**< true for signed Q-format (typical for DSP) */
} dsp_qformat_t;

/**
 * @brief Fixed-point number container
 *
 * Supports 16, 32, and 64-bit fixed-point values with associated Q-format.
 * The value field holds the raw integer representation.
 */
typedef struct {
    int64_t       raw;      /**< Raw integer value in Q-format */
    dsp_qformat_t fmt;      /**< Q-format specification */
} dsp_fixed_t;

/**
 * @brief Block floating-point representation
 *
 * Used in FFT and filter banks: all samples share a common exponent,
 * combining fixed-point efficiency with floating-point dynamic range.
 * Each mantissa is a fixed-point number; the shared exponent shifts
 * the entire block.
 */
typedef struct {
    double  *mantissa;      /**< Fixed-point mantissa values, length N */
    int      shared_exponent; /**< Common exponent (block scale factor) */
    size_t   N;             /**< Block size */
} dsp_block_float_t;

/* ============================================================================
 * L1: Rounding and Overflow Modes
 * ============================================================================ */

/**
 * @brief Rounding modes for fixed-point quantization
 *
 * Different modes trade off bias, variance, and computational cost.
 * Convergent rounding (round-to-nearest-even) eliminates the 0.5 LSB bias
 * of simple round-half-up and is preferred for high-quality audio DSP.
 */
typedef enum {
    DSP_ROUND_TRUNCATE      = 0,  /**< Round toward zero (cheapest, biased) */
    DSP_ROUND_NEAREST       = 1,  /**< Round to nearest (unbiased for random inputs) */
    DSP_ROUND_CONVERGENT    = 2,  /**< Round to nearest even (banker's rounding) */
    DSP_ROUND_CEIL          = 3,  /**< Round toward +inf */
    DSP_ROUND_FLOOR         = 4,  /**< Round toward -inf */
} dsp_round_mode_t;

/**
 * @brief Overflow handling modes
 *
 * Saturation is essential in DSP: overflow in a MAC accumulator can cause
 * severe signal distortion. DSP hardware typically supports saturating
 * arithmetic natively.
 */
typedef enum {
    DSP_OVERFLOW_WRAP       = 0,  /**< Two's complement wrap-around (cheap, distorting) */
    DSP_OVERFLOW_SATURATE   = 1,  /**< Saturate to min/max (safe, slight distortion) */
    DSP_OVERFLOW_EXTEND     = 2,  /**< Use extended-precision accumulator */
} dsp_overflow_mode_t;

/* ============================================================================
 * L2 & L3: Q-Format Conversion and Arithmetic
 * ============================================================================ */

/**
 * @brief Convert floating-point to fixed-point in specified Q-format
 *
 * fixed = round(float * 2^n)
 * Clamps to representable range if overflow mode is SATURATE.
 *
 * @param value   Floating-point input value
 * @param fmt     Target Q-format
 * @param round   Rounding mode
 * @param ovfl    Overflow mode
 * @return        Fixed-point representation
 */
dsp_fixed_t dsp_float_to_fixed(double value, dsp_qformat_t fmt,
                                dsp_round_mode_t rmode, dsp_overflow_mode_t ovfl);

/**
 * @brief Convert fixed-point to floating-point
 *
 * float = raw / 2^n
 *
 * @param fx  Fixed-point value
 * @return    Floating-point equivalent
 */
double dsp_fixed_to_float(dsp_fixed_t fx);

/**
 * @brief Align two fixed-point numbers to a common Q-format
 *
 * Shifts the smaller-n value left by (n_larger - n_smaller) bits so both
 * operands have the same Q-format. Required before addition/subtraction.
 *
 * @param a     First fixed-point value
 * @param b     Second fixed-point value
 * @param a_out Aligned version of a (output)
 * @param b_out Aligned version of b (output)
 * @param common_fmt Common Q-format used for alignment
 * @return      0 on success, -1 if alignment causes overflow
 */
int dsp_fixed_align(dsp_fixed_t a, dsp_fixed_t b,
                     dsp_fixed_t *a_out, dsp_fixed_t *b_out,
                     dsp_qformat_t *common_fmt);

/**
 * @brief Fixed-point addition: c = a + b
 *
 * Pre-aligns Q-formats if necessary, adds, applies saturation/rounding.
 *
 * @param a      First operand
 * @param b      Second operand
 * @param ovfl   Overflow mode
 * @return       a + b in common Q-format
 */
dsp_fixed_t dsp_fixed_add(dsp_fixed_t a, dsp_fixed_t b, dsp_overflow_mode_t ovfl);

/**
 * @brief Fixed-point subtraction: c = a - b
 *
 * @param a      First operand
 * @param b      Second operand
 * @param ovfl   Overflow mode
 * @return       a - b in common Q-format
 */
dsp_fixed_t dsp_fixed_sub(dsp_fixed_t a, dsp_fixed_t b, dsp_overflow_mode_t ovfl);

/**
 * @brief Fixed-point multiplication: c = a * b
 *
 * Product has Q(ma+mb).(na+nb) format internally. Result is rounded
 * and saturated to a usable format.
 *
 * @param a       First operand
 * @param b       Second operand
 * @param out_fmt Desired output Q-format (or NULL to auto-select)
 * @param round   Rounding mode
 * @param ovfl    Overflow mode
 * @return        a * b in output Q-format
 */
dsp_fixed_t dsp_fixed_mul(dsp_fixed_t a, dsp_fixed_t b,
                           const dsp_qformat_t *out_fmt,
                           dsp_round_mode_t rmode, dsp_overflow_mode_t ovfl);

/**
 * @brief Fixed-point multiply-accumulate: acc += a * b
 *
 * Uses extended-precision accumulator internally. This simulates the
 * DSP hardware MAC with 40-bit or 80-bit accumulator that prevents
 * intermediate overflow in long MAC chains.
 *
 * @param acc    Accumulator (input/output, modified in place)
 * @param a      First operand
 * @param b      Second operand
 * @param ovfl   Overflow mode for final accumulator value
 */
void dsp_fixed_mac(dsp_fixed_t *acc, dsp_fixed_t a, dsp_fixed_t b,
                    dsp_overflow_mode_t ovfl);

/**
 * @brief Change the Q-format of a fixed-point number
 *
 * Shifts value left or right with appropriate rounding.
 *
 * @param fx      Original fixed-point value
 * @param new_fmt Desired new Q-format
 * @param round   Rounding mode
 * @param ovfl    Overflow mode
 * @return        Value in new Q-format
 */
dsp_fixed_t dsp_fixed_convert(dsp_fixed_t fx, dsp_qformat_t new_fmt,
                               dsp_round_mode_t rmode, dsp_overflow_mode_t ovfl);

/* ============================================================================
 * L3: Quantization Analysis
 * ============================================================================ */

/**
 * @brief Compute quantization step size
 *
 * q = 2^(-n), the value of the least significant bit.
 *
 * @param fmt  Q-format specification
 * @return     Quantization step size (LSB value)
 */
double dsp_qformat_step(const dsp_qformat_t *fmt);

/**
 * @brief Compute quantization noise variance (theoretical)
 *
 * For uniform quantization with rounding: sigma^2 = q^2 / 12
 * This is the cornerstone of fixed-point noise analysis.
 *
 * Reference: Oppenheim & Schafer, "Discrete-Time Signal Processing", Ch. 6
 *            Widrow & Kollar, "Quantization Noise", Cambridge, 2008
 *
 * @param fmt  Q-format specification
 * @return     Quantization noise variance sigma^2
 */
double dsp_quantization_noise_variance(const dsp_qformat_t *fmt);

/**
 * @brief Compute signal-to-quantization-noise ratio (SQNR)
 *
 * For a full-scale sinusoid: SQNR = 6.02*N_bits + 1.76 dB
 * For arbitrary signal with RMS amplitude A_rms:
 *   SQNR = 20*log10(A_rms / (q/sqrt(12)))
 *
 * @param fmt         Q-format
 * @param signal_rms  RMS amplitude of signal (0 to full-scale)
 * @return            SQNR in dB
 */
double dsp_sqnr(const dsp_qformat_t *fmt, double signal_rms);

/**
 * @brief Compute maximum representable value in Q-format
 *
 * For signed Qm.n: max = 2^(m-1) - 2^(-n)
 * For unsigned Qm.n: max = 2^m - 2^(-n)
 *
 * @param fmt  Q-format specification
 * @return     Maximum representable value
 */
double dsp_qformat_max(const dsp_qformat_t *fmt);

/**
 * @brief Compute minimum representable value in Q-format
 *
 * For signed Qm.n: min = -2^(m-1)
 * For unsigned Qm.n: min = 0
 *
 * @param fmt  Q-format specification
 * @return     Minimum representable value
 */
double dsp_qformat_min(const dsp_qformat_t *fmt);

/* ============================================================================
 * L4: Fixed-Point Dynamic Range Theorem
 * ============================================================================ */

/**
 * @brief Dynamic range of fixed-point representation
 *
 * Theorem: DR_dB = 20*log10(2^(m-1) / 2^(-n)) ~= 6.02*(m+n-1) dB
 *
 * For a signed 16-bit Q1.15: DR ~= 6.02*15 = 90.3 dB
 * For a signed 32-bit Q1.31: DR ~= 6.02*31 = 186.6 dB
 *
 * This is the fundamental trade-off: more bits = more dynamic range
 * but also more silicon area, power, and cost.
 *
 * @param fmt  Q-format specification
 * @return     Dynamic range in dB
 */
double dsp_fixed_dynamic_range_db(const dsp_qformat_t *fmt);

/* ============================================================================
 * L5: Block Floating-Point Operations
 * ============================================================================ */

/**
 * @brief Create a block floating-point representation from double array
 *
 * Finds the maximum magnitude, determines the common exponent to maximize
 * precision without overflow, and converts all samples to mantissa form.
 *
 * @param data   Input floating-point data, length N
 * @param N      Number of samples
 * @return       Block floating-point representation (caller must free)
 */
dsp_block_float_t *dsp_block_float_from_double(const double *data, size_t N);

/**
 * @brief Convert block floating-point back to double array
 *
 * @param bf    Block floating-point data
 * @param out   Output double array (pre-allocated, length bf->N)
 */
void dsp_block_float_to_double(const dsp_block_float_t *bf, double *out);

/**
 * @brief Free block floating-point structure
 */
void dsp_block_float_free(dsp_block_float_t *bf);

/* ============================================================================
 * L5: Fixed-Point FIR Filter Simulation
 * ============================================================================ */

/**
 * @brief Simulate fixed-point FIR filtering
 *
 * Implements an FIR filter using Q-format arithmetic, modeling the
 * quantization effects at each step (coefficient quantization, product
 * quantization, and accumulation).
 *
 * y[n] = sum_{k=0}^{N-1} b[k] * x[n-k]
 *
 * @param b_fixed  Fixed-point filter coefficients, length N
 * @param N        Filter order (number of taps)
 * @param x        Input samples (floating-point, will be quantized)
 * @param len       Number of input samples
 * @param y        Output samples (pre-allocated, length len)
 * @param coeff_fmt Q-format for coefficients
 * @param data_fmt  Q-format for data
 * @param round     Rounding mode
 * @param ovfl      Overflow mode
 */
void dsp_fixed_fir(const dsp_fixed_t *b_fixed, size_t N,
                    const double *x, size_t len, double *y,
                    dsp_qformat_t coeff_fmt, dsp_qformat_t data_fmt,
                    dsp_round_mode_t rmode, dsp_overflow_mode_t ovfl);

/**
 * @brief Quantize a double array to fixed-point and back, measuring error
 *
 * @param src       Source floating-point array
 * @param dst       Destination (quantized then dequantized) array
 * @param len       Array length
 * @param fmt       Q-format for quantization
 * @param round     Rounding mode
 * @return          RMS error between src and dst
 */
double dsp_quantization_error(const double *src, double *dst, size_t len,
                               dsp_qformat_t fmt, dsp_round_mode_t rmode);

/**
 * @brief Simulate quantization noise on a signal
 *
 * Adds quantization noise model: round(x / q) * q where q = 2^(-fmt.n).
 *
 * @param signal    Input signal array (modified in place)
 * @param len       Signal length
 * @param fmt       Q-format for quantization
 * @param round     Rounding mode
 */
void dsp_apply_quantization(double *signal, size_t len, dsp_qformat_t fmt,
                             dsp_round_mode_t rmode);

#ifdef __cplusplus
}
#endif

#endif /* DSP_FIXED_POINT_H */
