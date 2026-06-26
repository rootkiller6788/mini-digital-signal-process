/**
 * @file dsp_fixed_point.c
 * @brief Fixed-Point Arithmetic for DSP Processors - Implementation
 *
 * Reference: Kuo & Gan, "Digital Signal Processors", Ch. 3
 *            ARM, "IQmath Library Users Guide", 2012
 *            Widrow & Kollar, "Quantization Noise", Cambridge, 2008
 *
 * Implements Q-format fixed-point arithmetic as used in fixed-point DSP
 * processors (TI C5000, ADI Blackfin, etc.). The Qm.n format represents
 * real numbers as integers: value = raw * 2^(-n).
 */

#include "dsp_fixed_point.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * L2: Q-Format Utilities
 * ============================================================================ */

double dsp_qformat_step(const dsp_qformat_t *fmt)
{
    if (!fmt || fmt->n <= 0) return 1.0;
    return pow(2.0, -(double)fmt->n);
}

double dsp_qformat_max(const dsp_qformat_t *fmt)
{
    if (!fmt) return 0.0;
    if (fmt->is_signed) {
        return pow(2.0, (double)(fmt->m - 1)) - pow(2.0, -(double)fmt->n);
    } else {
        return pow(2.0, (double)fmt->m) - pow(2.0, -(double)fmt->n);
    }
}

double dsp_qformat_min(const dsp_qformat_t *fmt)
{
    if (!fmt) return 0.0;
    if (fmt->is_signed) {
        return -pow(2.0, (double)(fmt->m - 1));
    } else {
        return 0.0;
    }
}

/* ============================================================================
 * L3: Float <-> Fixed-Point Conversion
 * ============================================================================ */

/**
 * Internal: clamp value to [min, max] range
 */
static double clamp_value(double value, double min_val, double max_val)
{
    if (value > max_val) return max_val;
    if (value < min_val) return min_val;
    return value;
}

/**
 * Internal: apply rounding mode to a value, returning nearest integer
 */
static int64_t apply_rounding(double value, dsp_round_mode_t rmode)
{
    switch (rmode) {
        case DSP_ROUND_TRUNCATE:
            /* Round toward zero */
            return (int64_t)value;

        case DSP_ROUND_NEAREST:
            /* Round to nearest, ties away from zero */
            return (int64_t)llround(value);

        case DSP_ROUND_CONVERGENT:
            /* Banker's rounding: round to nearest even on exact .5 */
            {
                double int_part;
                double frac = modf(value, &int_part);
                if (fabs(frac) == 0.5) {
                    /* Round to even */
                    int64_t ip = (int64_t)int_part;
                    return (ip % 2 == 0) ? ip : ip + ((value > 0) ? 1 : -1);
                }
                return (int64_t)llround(value);
            }

        case DSP_ROUND_CEIL:
            return (int64_t)ceil(value);

        case DSP_ROUND_FLOOR:
            return (int64_t)floor(value);

        default:
            return (int64_t)llround(value);
    }
}

dsp_fixed_t dsp_float_to_fixed(double value, dsp_qformat_t fmt,
                                dsp_round_mode_t rmode, dsp_overflow_mode_t ovfl)
{
    dsp_fixed_t result;
    result.fmt = fmt;

    /* Handle overflow: clamp to representable range */
    if (ovfl == DSP_OVERFLOW_SATURATE) {
        double max_val = dsp_qformat_max(&fmt);
        double min_val = dsp_qformat_min(&fmt);
        value = clamp_value(value, min_val, max_val);
    }

    /* Convert: fixed = round(float * 2^n) */
    double scaled = value * pow(2.0, (double)fmt.n);
    result.raw = apply_rounding(scaled, rmode);

    return result;
}

double dsp_fixed_to_float(dsp_fixed_t fx)
{
    double scale = pow(2.0, -(double)fx.fmt.n);
    return (double)fx.raw * scale;
}

/* ============================================================================
 * L3: Fixed-Point Arithmetic Operations
 * ============================================================================ */

int dsp_fixed_align(dsp_fixed_t a, dsp_fixed_t b,
                     dsp_fixed_t *a_out, dsp_fixed_t *b_out,
                     dsp_qformat_t *common_fmt)
{
    if (!a_out || !b_out || !common_fmt) return -1;

    /* Use the larger n (more fractional bits) as common format */
    int common_n = (a.fmt.n > b.fmt.n) ? a.fmt.n : b.fmt.n;
    int common_m = (a.fmt.m > b.fmt.m) ? a.fmt.m : b.fmt.m;

    /* Check if alignment would overflow */
    int shift_a = common_n - a.fmt.n;
    int shift_b = common_n - b.fmt.n;

    /* Align by shifting */
    *a_out = a;
    a_out->raw = a.raw << shift_a;
    a_out->fmt.n = common_n;
    a_out->fmt.m = common_m;

    *b_out = b;
    b_out->raw = b.raw << shift_b;
    b_out->fmt.n = common_n;
    b_out->fmt.m = common_m;

    *common_fmt = a_out->fmt;
    return 0;
}

dsp_fixed_t dsp_fixed_add(dsp_fixed_t a, dsp_fixed_t b, dsp_overflow_mode_t ovfl)
{
    dsp_fixed_t result;
    dsp_fixed_t a_aligned, b_aligned;
    dsp_qformat_t common;

    if (a.fmt.n != b.fmt.n) {
        dsp_fixed_align(a, b, &a_aligned, &b_aligned, &common);
    } else {
        a_aligned = a;
        b_aligned = b;
        common = a.fmt;
    }

    result.fmt = common;
    result.raw = a_aligned.raw + b_aligned.raw;

    /* Handle overflow */
    if (ovfl == DSP_OVERFLOW_SATURATE) {
        double max_val = dsp_qformat_max(&common);
        double min_val = dsp_qformat_min(&common);
        double val = dsp_fixed_to_float(result);
        val = clamp_value(val, min_val, max_val);
        result = dsp_float_to_fixed(val, common, DSP_ROUND_NEAREST, DSP_OVERFLOW_WRAP);
    }

    return result;
}

dsp_fixed_t dsp_fixed_sub(dsp_fixed_t a, dsp_fixed_t b, dsp_overflow_mode_t ovfl)
{
    dsp_fixed_t neg_b = b;
    neg_b.raw = -neg_b.raw;
    return dsp_fixed_add(a, neg_b, ovfl);
}

dsp_fixed_t dsp_fixed_mul(dsp_fixed_t a, dsp_fixed_t b,
                           const dsp_qformat_t *out_fmt,
                           dsp_round_mode_t rmode, dsp_overflow_mode_t ovfl)
{
    /* Product: (a_raw * 2^(-na)) * (b_raw * 2^(-nb)) = (a_raw * b_raw) * 2^-(na+nb)
     * Product Q-format: Q(ma+mb).(na+nb)
     */
    int64_t raw_product = a.raw * b.raw;
    int product_n = a.fmt.n + b.fmt.n;

    /* Convert to desired output Q-format */
    dsp_qformat_t target_fmt;
    if (out_fmt) {
        target_fmt = *out_fmt;
    } else {
        /* Auto-select: keep all fractional bits */
        target_fmt = a.fmt;
        target_fmt.n = product_n;
        target_fmt.m = a.fmt.m + b.fmt.m;
    }

    /* Rescale: shift right by (product_n - target_n) bits with rounding */
    int shift = product_n - target_fmt.n;
    dsp_fixed_t result;
    result.fmt = target_fmt;

    if (shift > 0) {
        /* Need to right-shift (reduce fractional bits) */
        if (rmode == DSP_ROUND_NEAREST) {
            /* Add 0.5 LSB before truncating: add (1 << (shift-1)) */
            int64_t rounding_bias = (int64_t)1 << (shift - 1);
            result.raw = (raw_product + rounding_bias) >> shift;
        } else if (rmode == DSP_ROUND_CONVERGENT) {
            int64_t rounding_bias = (int64_t)1 << (shift - 1);
            int64_t truncated = raw_product >> shift;
            /* Check if exact .5: if truncated is odd, round to even */
            if ((raw_product & ((1LL << shift) - 1)) == rounding_bias) {
                result.raw = (truncated % 2 == 0) ? truncated : truncated + 1;
            } else {
                result.raw = (raw_product + rounding_bias) >> shift;
            }
        } else {
            result.raw = raw_product >> shift;
        }
    } else if (shift < 0) {
        /* Need to left-shift (increase fractional bits) */
        result.raw = raw_product << (-shift);
    } else {
        result.raw = raw_product;
    }

    /* Saturation check */
    if (ovfl == DSP_OVERFLOW_SATURATE) {
        double max_val = dsp_qformat_max(&target_fmt);
        double min_val = dsp_qformat_min(&target_fmt);
        double val = dsp_fixed_to_float(result);
        val = clamp_value(val, min_val, max_val);
        result = dsp_float_to_fixed(val, target_fmt, DSP_ROUND_NEAREST, DSP_OVERFLOW_WRAP);
    }

    return result;
}

void dsp_fixed_mac(dsp_fixed_t *acc, dsp_fixed_t a, dsp_fixed_t b,
                    dsp_overflow_mode_t ovfl)
{
    if (!acc) return;

    /* Simulate extended-precision MAC accumulator:
     * In hardware, the accumulator has extra guard bits (e.g., 40-bit acc
     * with 16-bit inputs provides 8 guard bits). We simulate this by
     * using double (64-bit) for intermediate computation. */
    double acc_val = dsp_fixed_to_float(*acc);
    double a_val = dsp_fixed_to_float(a);
    double b_val = dsp_fixed_to_float(b);

    acc_val += a_val * b_val;

    /* Clamp and convert back to fixed-point */
    *acc = dsp_float_to_fixed(acc_val, acc->fmt, DSP_ROUND_NEAREST, ovfl);
}

dsp_fixed_t dsp_fixed_convert(dsp_fixed_t fx, dsp_qformat_t new_fmt,
                               dsp_round_mode_t rmode, dsp_overflow_mode_t ovfl)
{
    double val = dsp_fixed_to_float(fx);
    return dsp_float_to_fixed(val, new_fmt, rmode, ovfl);
}

/* ============================================================================
 * L3: Quantization Analysis (Theoretical)
 * ============================================================================ */

/**
 * Theorem (Quantization Noise Variance):
 * For uniform rounding quantization with step size q:
 *   The quantization error e is uniformly distributed on [-q/2, q/2].
 *   Variance: sigma^2 = E[e^2] = (1/q) * integral_{-q/2}^{q/2} x^2 dx = q^2/12.
 *
 * Reference: Widrow, "Statistical Analysis of Amplitude-Quantized Sampled-Data Systems", 1961
 *            Oppenheim & Schafer, "Discrete-Time Signal Processing", Ch. 6
 */

double dsp_quantization_noise_variance(const dsp_qformat_t *fmt)
{
    if (!fmt) return 0.0;
    double q = dsp_qformat_step(fmt);
    return (q * q) / 12.0;
}

double dsp_sqnr(const dsp_qformat_t *fmt, double signal_rms)
{
    if (!fmt || signal_rms <= 0.0) return 0.0;

    /* SQNR = 10*log10(signal_power / quantization_noise_power)
     * signal_power = signal_rms^2
     * noise_power = q^2/12
     */
    double q = dsp_qformat_step(fmt);
    double noise_power = (q * q) / 12.0;
    double signal_power = signal_rms * signal_rms;

    if (noise_power <= 0.0) return INFINITY;
    return 10.0 * log10(signal_power / noise_power);
}

double dsp_fixed_dynamic_range_db(const dsp_qformat_t *fmt)
{
    if (!fmt) return 0.0;

    /* DR = 20*log10(2^(m+n-1)) for signed Q-format
     *    = (m+n-1) * 20*log10(2)
     *    = (m+n-1) * 6.0206 dB
     *
     * This is the ratio between max representable value and quantization step.
     */
    int total_bits = fmt->m + fmt->n;
    if (fmt->is_signed) {
        return (double)(total_bits - 1) * 20.0 * log10(2.0);
    } else {
        return (double)total_bits * 20.0 * log10(2.0);
    }
}

/* ============================================================================
 * L5: Block Floating-Point Operations
 * ============================================================================ */

dsp_block_float_t *dsp_block_float_from_double(const double *data, size_t N)
{
    if (!data || N == 0) return NULL;

    dsp_block_float_t *bf = (dsp_block_float_t *)calloc(1, sizeof(dsp_block_float_t));
    if (!bf) return NULL;

    bf->N = N;
    bf->mantissa = (double *)calloc(N, sizeof(double));
    if (!bf->mantissa) {
        free(bf);
        return NULL;
    }

    /* Find maximum magnitude to determine block exponent */
    double max_abs = 0.0;
    for (size_t i = 0; i < N; i++) {
        double abs_val = fabs(data[i]);
        if (abs_val > max_abs) max_abs = abs_val;
    }

    if (max_abs < 1e-30) {
        /* All zeros */
        bf->shared_exponent = 0;
        memset(bf->mantissa, 0, N * sizeof(double));
        return bf;
    }

    /* Choose exponent to scale max value to < 1.0 (avoid overflow)
     * mantissa[i] = data[i] * 2^(-shared_exponent)
     * shared_exponent = ceil(log2(max_abs)) + 1  for safety margin */
    bf->shared_exponent = (int)ceil(log2(max_abs)) + 1;

    double scale = pow(2.0, -(double)bf->shared_exponent);
    for (size_t i = 0; i < N; i++) {
        bf->mantissa[i] = data[i] * scale;
    }

    return bf;
}

void dsp_block_float_to_double(const dsp_block_float_t *bf, double *out)
{
    if (!bf || !bf->mantissa || !out) return;

    double scale = pow(2.0, (double)bf->shared_exponent);
    for (size_t i = 0; i < bf->N; i++) {
        out[i] = bf->mantissa[i] * scale;
    }
}

void dsp_block_float_free(dsp_block_float_t *bf)
{
    if (bf) {
        free(bf->mantissa);
        free(bf);
    }
}

/* ============================================================================
 * L5: Fixed-Point FIR Filter
 * ============================================================================ */

void dsp_fixed_fir(const dsp_fixed_t *b_fixed, size_t N,
                    const double *x, size_t len, double *y,
                    dsp_qformat_t coeff_fmt, dsp_qformat_t data_fmt,
                    dsp_round_mode_t rmode, dsp_overflow_mode_t ovfl)
{
    if (!b_fixed || !x || !y || N == 0 || len == 0) return;

    /* For each output sample */
    for (size_t n = 0; n < len; n++) {
        /* Initialize accumulator in extended precision */
        dsp_fixed_t acc;
        acc.fmt = coeff_fmt;
        /* Extend accumulator: more integer bits for MAC chain */
        acc.fmt.m += (int)ceil(log2((double)N));  /* guard bits for N additions */
        acc.raw = 0;

        /* MAC loop: acc += b[k] * x[n-k] */
        for (size_t k = 0; k < N; k++) {
            if (n < k) break;  /* past beginning of x */

            dsp_fixed_t x_fixed = dsp_float_to_fixed(x[n - k], data_fmt, rmode, ovfl);
            dsp_fixed_mac(&acc, b_fixed[k], x_fixed, ovfl);
        }

        /* Convert accumulator back to floating-point for output */
        y[n] = dsp_fixed_to_float(acc);
    }
}

double dsp_quantization_error(const double *src, double *dst, size_t len,
                               dsp_qformat_t fmt, dsp_round_mode_t rmode)
{
    if (!src || !dst || len == 0) return 0.0;

    double sum_sq_error = 0.0;
    for (size_t i = 0; i < len; i++) {
        dsp_fixed_t q = dsp_float_to_fixed(src[i], fmt, rmode, DSP_OVERFLOW_SATURATE);
        dst[i] = dsp_fixed_to_float(q);
        double err = dst[i] - src[i];
        sum_sq_error += err * err;
    }

    return sqrt(sum_sq_error / (double)len);
}

void dsp_apply_quantization(double *signal, size_t len, dsp_qformat_t fmt,
                             dsp_round_mode_t rmode)
{
    if (!signal || len == 0) return;

    for (size_t i = 0; i < len; i++) {
        dsp_fixed_t q = dsp_float_to_fixed(signal[i], fmt, rmode, DSP_OVERFLOW_SATURATE);
        signal[i] = dsp_fixed_to_float(q);
    }
}
