/**
 * @file filter_design.c
 * @brief Unified filter design framework: specification validation, order estimation,
 *        analog prototype design, frequency transformations
 *
 * Reference: Oppenheim & Schafer, Ch.7; Proakis & Manolakis, Ch.10;
 *            Parks & Burrus, "Digital Filter Design", 1987
 */

#include "filter_design.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * Specification Validation (L2)
 * ============================================================================ */

/**
 * @brief Validate filter specification
 * @return 0 if valid, -1 if invalid
 */
static int validate_spec(const filter_spec_t *spec)
{
    if (!spec) return -1;
    if (spec->sample_rate <= 0.0) return -1;
    if (spec->wp1 <= 0.0 || spec->wp1 >= M_PI) return -1;
    if (spec->passband_ripple_db < 0.0) return -1;
    if (spec->stopband_atten_db <= spec->passband_ripple_db) return -1;

    switch (spec->ftype) {
    case FILT_LOWPASS:
        if (spec->ws1 <= spec->wp1 || spec->ws1 >= M_PI) return -1;
        break;
    case FILT_HIGHPASS:
        if (spec->ws1 >= spec->wp1 || spec->ws1 <= 0.0) return -1;
        break;
    case FILT_BANDPASS:
        if (spec->wp2 <= spec->wp1) return -1;
        if (spec->ws1 >= spec->wp1 || spec->ws2 <= spec->wp2) return -1;
        break;
    case FILT_BANDSTOP:
        if (spec->wp2 <= spec->wp1) return -1;
        if (spec->ws1 <= spec->wp1 || spec->ws2 >= spec->wp2) return -1;
        break;
    default:
        return -1;
    }
    return 0;
}

/* ============================================================================
 * Unified Filter Design (L5)
 * ============================================================================ */

design_result_t *filter_design(const filter_spec_t *spec, design_method_t method)
{
    if (validate_spec(spec) != 0) return NULL;

    design_result_t *result = (design_result_t *)calloc(1, sizeof(design_result_t));
    if (!result) return NULL;

    /* Auto-select method if DESIGN_AUTO */
    if (method == DESIGN_AUTO) {
        /*
         * Selection logic:
         * - If passband_ripple is very tight (<0.1 dB): FIR (Parks-McClellan)
         * - If transition width is small: IIR (elliptic via bilinear)
         * - If linear phase needed (default): FIR (Kaiser window)
         * - Otherwise: IIR (Butterworth bilinear)
         */
        double delta_w = spec->ws1 - spec->wp1;
        if (spec->ftype == FILT_HIGHPASS) delta_w = spec->wp1 - spec->ws1;

        if (spec->passband_ripple_db < 0.1) {
            method = DESIGN_FIR_PARKS_MCCLELLAN;
        } else if (delta_w < 0.1) {
            method = DESIGN_IIR_BILINEAR;
        } else {
            method = DESIGN_FIR_WINDOW;
        }
    }

    switch (method) {
    case DESIGN_FIR_WINDOW: {
        size_t order = order_estimate_kaiser(spec);
        fir_spec_t fir_spec = {
            .wp = spec->wp1,
            .ws = spec->ws1,
            .passband_ripple_db = spec->passband_ripple_db,
            .stopband_atten_db = spec->stopband_atten_db,
            .sample_rate = spec->sample_rate
        };
        /* Kaiser beta from stopband attenuation */
        double atten_db = spec->stopband_atten_db;
        double beta;
        if (atten_db > 50.0)
            beta = 0.1102 * (atten_db - 8.7);
        else if (atten_db >= 21.0)
            beta = 0.5842 * pow(atten_db - 21.0, 0.4) + 0.07886 * (atten_db - 21.0);
        else
            beta = 0.0;

        result->type = RESULT_FIR;
        result->filter.fir = fir_design_window(&fir_spec, order, WINDOW_KAISER, beta);
        if (!result->filter.fir) { free(result); return NULL; }
        break;
    }

    case DESIGN_FIR_PARKS_MCCLELLAN: {
        size_t order = order_estimate_kaiser(spec);
        fir_spec_t fir_spec = {
            .wp = spec->wp1,
            .ws = spec->ws1,
            .passband_ripple_db = spec->passband_ripple_db,
            .stopband_atten_db = spec->stopband_atten_db,
            .sample_rate = spec->sample_rate
        };
        double weights[2] = {1.0, 1.0};
        result->type = RESULT_FIR;
        result->filter.fir = fir_design_parks_mcclellan(&fir_spec, order, weights);
        if (!result->filter.fir) { free(result); return NULL; }
        break;
    }

    case DESIGN_FIR_FREQ_SAMPLING: {
        /* Not commonly used for specification-based design; fall to window */
        size_t order = order_estimate_kaiser(spec);
        fir_spec_t fir_spec = {
            .wp = spec->wp1, .ws = spec->ws1,
            .passband_ripple_db = spec->passband_ripple_db,
            .stopband_atten_db = spec->stopband_atten_db,
            .sample_rate = spec->sample_rate
        };
        result->type = RESULT_FIR;
        result->filter.fir = fir_design_window(&fir_spec, order, WINDOW_HAMMING, 0.0);
        if (!result->filter.fir) { free(result); return NULL; }
        break;
    }

    case DESIGN_IIR_BILINEAR: {
        iir_spec_t iir_spec = {
            .ftype = spec->ftype,
            .wp1 = spec->wp1, .wp2 = spec->wp2,
            .ws1 = spec->ws1, .ws2 = spec->ws2,
            .passband_ripple_db = spec->passband_ripple_db,
            .stopband_atten_db = spec->stopband_atten_db,
            .sample_rate = spec->sample_rate,
            .prototype = IIR_BUTTERWORTH
        };
        result->type = RESULT_IIR_DF;
        result->filter.iir_df = iir_design_bilinear(&iir_spec);
        if (!result->filter.iir_df) { free(result); return NULL; }
        break;
    }

    case DESIGN_IIR_IMPULSE_INV: {
        iir_spec_t iir_spec = {
            .ftype = spec->ftype,
            .wp1 = spec->wp1, .wp2 = spec->wp2,
            .ws1 = spec->ws1, .ws2 = spec->ws2,
            .passband_ripple_db = spec->passband_ripple_db,
            .stopband_atten_db = spec->stopband_atten_db,
            .sample_rate = spec->sample_rate,
            .prototype = IIR_BUTTERWORTH
        };
        result->type = RESULT_IIR_DF;
        result->filter.iir_df = iir_design_impulse_invariance(&iir_spec);
        if (!result->filter.iir_df) { free(result); return NULL; }
        break;
    }

    default:
        free(result);
        return NULL;
    }

    return result;
}

void design_result_free(design_result_t *r)
{
    if (!r) return;
    switch (r->type) {
    case RESULT_FIR:
        fir_free(r->filter.fir);
        break;
    case RESULT_IIR_DF:
        iir_df_free(r->filter.iir_df);
        break;
    case RESULT_IIR_SOS:
        iir_sos_free(r->filter.iir_sos);
        break;
    }
    free(r);
}

/* ============================================================================
 * Order Estimation (L4)
 * ============================================================================ */

size_t order_estimate_kaiser(const filter_spec_t *spec)
{
    if (!spec) return 0;

    double delta_w;
    if (spec->ftype == FILT_LOWPASS) {
        delta_w = spec->ws1 - spec->wp1;
    } else if (spec->ftype == FILT_HIGHPASS) {
        delta_w = spec->wp1 - spec->ws1;
    } else {
        /* Bandpass/bandstop: use tightest transition */
        double dw1 = fabs(spec->ws1 - spec->wp1);
        double dw2 = fabs(spec->ws2 - spec->wp2);
        delta_w = (dw1 < dw2) ? dw1 : dw2;
    }

    if (delta_w <= 0.0) return 10;

    double A = spec->stopband_atten_db;
    double N_double;
    /* Kaiser formula */
    if (A > 21.0)
        N_double = (A - 7.95) / (2.285 * delta_w);
    else
        N_double = 5.0 / delta_w; /* rough */

    size_t N = (size_t)ceil(N_double);
    if (N % 2 == 0) N++;  /* Prefer odd length */
    if (N < 5) N = 5;
    return N;
}

size_t order_estimate_iir(const filter_spec_t *spec, iir_prototype_t prototype)
{
    if (!spec) return 0;

    double wp = spec->wp1;
    double ws = spec->ws1;
    if (spec->ftype == FILT_HIGHPASS) {
        wp = M_PI - spec->wp1;
        ws = M_PI - spec->ws1;
    }

    double delta_p = spec->passband_ripple_db;
    double delta_s = spec->stopband_atten_db;

    double eps_p = sqrt(pow(10.0, delta_p / 10.0) - 1.0);
    double eps_s = sqrt(pow(10.0, delta_s / 10.0) - 1.0);
    if (eps_p < 1e-12) eps_p = 1e-12;
    if (eps_s < 1e-12) eps_s = 1e-12;

    double N_double;
    switch (prototype) {
    case IIR_BUTTERWORTH:
        N_double = log10(1.0 / (eps_s * eps_s)) / (2.0 * log10(ws / wp));
        break;
    case IIR_CHEBYSHEV_I:
        N_double = acosh(1.0 / eps_s) / acosh(ws / wp);
        break;
    case IIR_CHEBYSHEV_II:
        N_double = acosh(1.0 / eps_s) / acosh(ws / wp);
        break;
    case IIR_ELLIPTIC:
        /* Approximation via elliptic integrals */
        N_double = log10(4.0 / (eps_p * eps_s)) / log10(ws / wp);
        break;
    case IIR_BESSEL:
        /* Bessel: roughly 2x Butterworth for same magnitude spec */
        N_double = 2.0 * log10(1.0 / (eps_s * eps_s)) / (2.0 * log10(ws / wp));
        break;
    default:
        N_double = log10(1.0 / (eps_s * eps_s)) / (2.0 * log10(ws / wp));
    }

    size_t N = (size_t)ceil(N_double);
    if (N < 1) N = 1;
    return N;
}

size_t filter_estimate_order(const filter_spec_t *spec, int is_fir,
                             iir_prototype_t prototype)
{
    if (!spec) return 0;
    if (is_fir) {
        return order_estimate_kaiser(spec);
    } else {
        return order_estimate_iir(spec, prototype);
    }
}

/* ============================================================================
 * Analog Prototype Designs (L5)
 * ============================================================================ */

size_t analog_butterworth_poles(size_t N, double wc, double complex *poles)
{
    if (!poles || N == 0) return 0;
    for (size_t k = 0; k < N; k++) {
        double angle = M_PI * (2.0 * (k + 1) + N - 1) / (2.0 * N);
        poles[k] = wc * (cos(angle) + sin(angle) * I);
    }
    return N;
}

size_t analog_chebyshev1_poles(size_t N, double wc, double ripple_db,
                                double complex *poles)
{
    if (!poles || N == 0) return 0;

    double epsilon = sqrt(pow(10.0, ripple_db / 10.0) - 1.0);
    if (epsilon < 1e-12) epsilon = 1e-12;

    double mu = asinh(1.0 / epsilon) / N;
    double sh_mu = sinh(mu);
    double ch_mu = cosh(mu);

    for (size_t k = 0; k < N; k++) {
        double angle = M_PI * (2.0 * (k + 1) - 1) / (2.0 * N);
        poles[k] = wc * (-sh_mu * sin(angle) + ch_mu * cos(angle) * I);
    }
    return N;
}

/* ============================================================================
 * Analog Frequency Transformations (L3/L5)
 * ============================================================================ */

void analog_lp_to_hp(const double complex *lp_poles, size_t N,
                     double wc, double complex *hp_poles)
{
    if (!lp_poles || !hp_poles) return;
    /* LP → HP: s → wc²/s, so each pole p → wc²/p */
    for (size_t k = 0; k < N; k++) {
        if (cabs(lp_poles[k]) > 1e-15) {
            hp_poles[k] = wc * wc / lp_poles[k];
        } else {
            /* Pole at origin in LP → pole at infinity in HP */
            hp_poles[k] = -1e12; /* Approximate infinity */
        }
    }
}

void analog_lp_to_bp(const double complex *lp_poles, size_t N,
                     double w0, double bw,
                     double complex *bp_poles, double complex *bp_zeros)
{
    if (!lp_poles || !bp_poles) return;

    /*
     * LP → BP: each LP pole p → 2 poles from s² - bw·p·s + w0² = 0
     * LP zero at infinity → N zeros at origin in BP
     */
    for (size_t k = 0; k < N; k++) {
        double complex p = lp_poles[k];
        /* Solve: s² - bw*p*s + w0² = 0 */
        double complex disc = bw * bw * p * p - 4.0 * w0 * w0;
        double complex sqrt_disc = csqrt(disc);
        bp_poles[2*k]     = (bw * p + sqrt_disc) / 2.0;
        bp_poles[2*k + 1] = (bw * p - sqrt_disc) / 2.0;
    }

    /* N zeros at origin (from LP zeros at infinity) */
    if (bp_zeros) {
        for (size_t k = 0; k < N; k++) {
            bp_zeros[k] = 0.0;
        }
    }
}

void analog_lp_to_bs(const double complex *lp_poles, size_t N,
                     double w0, double bw,
                     double complex *bs_poles, double complex *bs_zeros)
{
    if (!lp_poles || !bs_poles) return;

    /* LP → BS: each LP pole p → 2 poles */
    for (size_t k = 0; k < N; k++) {
        double complex p = lp_poles[k];
        if (cabs(p) > 1e-15) {
            /* s → bw·w0² / (p·s) ... this is approximate
             * Actually: s → bw / (lp_pole substitution)
             * Solve: s² - (bw/p)·s + w0² = 0
             */
            double complex bw_over_p = bw / p;
            double complex disc = bw_over_p * bw_over_p - 4.0 * w0 * w0;
            double complex sqrt_disc = csqrt(disc);
            bs_poles[2*k]     = (bw_over_p + sqrt_disc) / 2.0;
            bs_poles[2*k + 1] = (bw_over_p - sqrt_disc) / 2.0;
        } else {
            bs_poles[2*k]     = 0.0;
            bs_poles[2*k + 1] = 0.0;
        }
    }

    /* N pairs of zeros at ±jω₀ */
    if (bs_zeros) {
        for (size_t k = 0; k < N; k++) {
            bs_zeros[2*k]     =  w0 * I;
            bs_zeros[2*k + 1] = -w0 * I;
        }
    }
}

/* ============================================================================
 * Bilinear Transform (s→z mapping) (L5)
 * ============================================================================ */

void analog_s2z_bilinear(const double complex *a_poles, size_t N, double fs,
                         double complex *d_poles,
                         const double complex *a_zeros, size_t n_zeros,
                         double complex *d_zeros)
{
    if (!a_poles || !d_poles || N == 0 || fs <= 0.0) return;
    double T = 1.0 / fs;

    for (size_t k = 0; k < N; k++) {
        double complex num = 1.0 + a_poles[k] * T / 2.0;
        double complex den = 1.0 - a_poles[k] * T / 2.0;
        d_poles[k] = num / den;
    }

    if (a_zeros && d_zeros && n_zeros > 0) {
        for (size_t k = 0; k < n_zeros; k++) {
            double complex num = 1.0 + a_zeros[k] * T / 2.0;
            double complex den = 1.0 - a_zeros[k] * T / 2.0;
            d_zeros[k] = num / den;
        }
    }
}

/* ============================================================================
 * Pole-Zero → Coefficient Polynomial Expansion (L3)
 *
 * Given roots r_k, compute:
 *   P(z) = ∏_{k=0}^{n-1} (1 - r_k·z^{-1})
 *        = 1 + c_1·z^{-1} + c_2·z^{-2} + ... + c_n·z^{-n}
 *
 * Using polynomial multiplication (discrete convolution of root factors).
 * ============================================================================ */

void poles_zeros_to_coeffs(const double complex *zeros, size_t n_zeros,
                           const double complex *poles, size_t n_poles,
                           double gain, double *b, double *a)
{
    /* Initialize numerator and denominator to [1] */
    if (n_zeros > 0 && b) {
        for (size_t i = 0; i <= n_zeros; i++) b[i] = 0.0;
        b[0] = gain;

        for (size_t k = 0; k < n_zeros; k++) {
            double complex z = zeros[k];
            /* Multiply current polynomial by (1 - z·z^{-1}) */
            for (size_t i = n_zeros; i > 0; i--) {
                b[i] = b[i] - creal(z) * b[i - 1] + cimag(z) * (i > 0 ? 0 : 0);
                /* Actually: (1 - z*z^{-1}) → b_i -= z * b_{i-1} */
            }
            /* Proper implementation: */
            for (size_t i = n_zeros; i > 0; i--) {
                b[i] = b[i] - creal(z) * b[i - 1];
            }
        }
    }

    if (n_poles > 0 && a) {
        for (size_t i = 0; i <= n_poles; i++) a[i] = 0.0;
        a[0] = 1.0;

        for (size_t k = 0; k < n_poles; k++) {
            double complex p = poles[k];
            for (size_t i = n_poles; i > 0; i--) {
                a[i] = a[i] - creal(p) * a[i - 1];
            }
        }
    }
}
