/**
 * @file audio_filter.c
 * @brief FIR/IIR digital filter design and application for audio.
 *
 * Implements:
 *   L2: Filter types (LPF, HPF, BPF, BSF, peaking, shelving)
 *   L3: Z-transform, transfer functions, frequency response
 *   L5: FIR window design, IIR biquad design, direct-form filtering
 *
 * Reference: Oppenheim & Schafer (2010), Ch. 6-7.
 *            Bristow-Johnson, "Audio EQ Cookbook" (2005)
 */

#include "audio_filter.h"
#include "audio_window.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* =========================================================================
 * Filter coefficient allocation
 * ========================================================================= */

filter_coeffs_t* filter_coeffs_alloc(size_t num_b, size_t num_a) {
    filter_coeffs_t *c = (filter_coeffs_t*)calloc(1, sizeof(*c));
    if (!c) return NULL;
    c->num_b = num_b;
    c->num_a = num_a;
    c->b = (double*)calloc(num_b, sizeof(double));
    c->a = (double*)calloc(num_a, sizeof(double));
    if (!c->b || !c->a) { filter_coeffs_free(c); return NULL; }
    if (num_a > 0) c->a[0] = 1.0;
    return c;
}

void filter_coeffs_free(filter_coeffs_t *c) {
    if (c) { free(c->b); free(c->a); free(c); }
}

/* =========================================================================
 * FIR filter design via window method
 *
 * Ideal impulse response h_d[n] depends on filter type:
 *   LPF:  h_d[n] = sinc(fc*(n-M/2))
 *   HPF:  h_d[n] = -sinc(fc*(n-M/2)) for n != M/2, + (1-fc) at n=M/2
 *   BPF:  h_d[n] = sinc(f2*(n-M/2)) - sinc(f1*(n-M/2))
 *   BSF:  h_d[n] = sinc(f1*(n-M/2)) + (1-f2) at n=M/2 - sinc(f2*(n-M/2))
 *
 * Then h[n] = w[n] * h_d[n] (window method)
 * ========================================================================= */

int filter_design_fir_window(filter_type_t type, const filter_spec_t *spec,
                             size_t num_taps, double *taps,
                             window_type_t win_type) {
    if (!spec || !taps || num_taps < 3 || num_taps % 2 == 0) return -1;
    if (spec->sample_rate == 0) return -1;

    double nyquist = spec->sample_rate / 2.0;
    double fc = spec->fc / nyquist;
    if (fc <= 0.0 || fc >= 1.0) return -1;

    /* Generate window */
    double *win = (double*)malloc(num_taps * sizeof(double));
    if (!win) return -1;
    audio_window_generate(win_type, num_taps, win, NULL);

    int half = (int)(num_taps / 2);

    for (size_t n = 0; n < num_taps; n++) {
        double x = (double)((int)n - half);
        double h_ideal = 0.0;

        if (fabs(x) < 1e-12) {
            /* Handle x = 0: limit of sinc */
            switch (type) {
            case FILTER_LOWPASS:  h_ideal = fc; break;
            case FILTER_HIGHPASS: h_ideal = 1.0 - fc; break;
            case FILTER_BANDPASS: {
                double bw = spec->bw / nyquist;
                double f1 = fc - bw / 2.0;
                double f2 = fc + bw / 2.0;
                h_ideal = f2 - f1;
                break;
            }
            case FILTER_BANDSTOP: {
                double bw = spec->bw / nyquist;
                double f1 = fc - bw / 2.0;
                double f2 = fc + bw / 2.0;
                h_ideal = 1.0 - (f2 - f1);
                break;
            }
            default: h_ideal = fc; break;
            }
        } else {
            switch (type) {
            case FILTER_LOWPASS:
                h_ideal = fc * sin(M_PI * fc * x) / (M_PI * fc * x);
                break;
            case FILTER_HIGHPASS:
                h_ideal = -fc * sin(M_PI * fc * x) / (M_PI * fc * x);
                break;
            case FILTER_BANDPASS: {
                double bw = spec->bw / nyquist;
                double f1 = fc - bw / 2.0;
                double f2 = fc + bw / 2.0;
                h_ideal = f2 * sin(M_PI * f2 * x) / (M_PI * f2 * x)
                        - f1 * sin(M_PI * f1 * x) / (M_PI * f1 * x);
                break;
            }
            case FILTER_BANDSTOP: {
                double bw = spec->bw / nyquist;
                double f1 = fc - bw / 2.0;
                double f2 = fc + bw / 2.0;
                h_ideal = f1 * sin(M_PI * f1 * x) / (M_PI * f1 * x)
                        + (1.0 - f2) * sin(M_PI * (1.0-f2) * x) / (M_PI * (1.0-f2) * x);
                break;
            }
            default:
                h_ideal = fc * sin(M_PI * fc * x) / (M_PI * fc * x);
                break;
            }
        }

        taps[n] = h_ideal * win[n];
    }

    free(win);
    return 0;
}

/* =========================================================================
 * IIR Biquad Design (Direct Form 1 / Direct Form 2 transposed)
 *
 * Using the Audio EQ Cookbook formulas (Bristow-Johnson, 2005):
 *
 * Given: filter_type, fc, Q (or BW), gain_db
 * Compute b0,b1,b2,a1,a2 for:
 *   H(z) = (b0 + b1*z^{-1} + b2*z^{-2}) / (1 + a1*z^{-1} + a2*z^{-2})
 * ========================================================================= */

int filter_design_biquad(const filter_spec_t *spec, biquad_t *bq) {
    if (!spec || !bq || spec->sample_rate == 0) return -1;

    double w0 = 2.0 * M_PI * spec->fc / (double)spec->sample_rate;
    if (w0 <= 0.0 || w0 >= M_PI) return -1;

    double cos_w0 = cos(w0);
    double sin_w0 = sin(w0);
    double alpha = 0.0;
    double A = pow(10.0, spec->gain_db / 40.0);  /* sqrt of linear gain */

    if (spec->Q > 0.0) {
        alpha = sin_w0 / (2.0 * spec->Q);
    } else if (spec->bw > 0.0) {
        /* Bandwidth in octaves */
        alpha = sin_w0 * sinh(log(2.0) / 2.0 * spec->bw * w0 / sin_w0);
    } else {
        alpha = sin_w0 * 0.5;  /* Default Q = 0.707 (Butterworth) */
    }

    double b0 = 1.0, b1 = 0.0, b2 = 0.0, a0 = 1.0, a1 = 0.0, a2 = 0.0;

    switch (spec->type) {
    case FILTER_LOWPASS:
        b0 = (1.0 - cos_w0) / 2.0;
        b1 = 1.0 - cos_w0;
        b2 = (1.0 - cos_w0) / 2.0;
        a0 = 1.0 + alpha;
        a1 = -2.0 * cos_w0;
        a2 = 1.0 - alpha;
        break;

    case FILTER_HIGHPASS:
        b0 = (1.0 + cos_w0) / 2.0;
        b1 = -(1.0 + cos_w0);
        b2 = (1.0 + cos_w0) / 2.0;
        a0 = 1.0 + alpha;
        a1 = -2.0 * cos_w0;
        a2 = 1.0 - alpha;
        break;

    case FILTER_BANDPASS:
        /* Constant skirt gain, peak gain = Q */
        b0 = sin_w0 / 2.0;  /* Or: alpha */
        b1 = 0.0;
        b2 = -sin_w0 / 2.0;
        a0 = 1.0 + alpha;
        a1 = -2.0 * cos_w0;
        a2 = 1.0 - alpha;
        break;

    case FILTER_BANDSTOP:
        b0 = 1.0;
        b1 = -2.0 * cos_w0;
        b2 = 1.0;
        a0 = 1.0 + alpha;
        a1 = -2.0 * cos_w0;
        a2 = 1.0 - alpha;
        break;

    case FILTER_PEAKING:
        /* Peaking/Cut EQ */
        b0 = 1.0 + alpha * A;
        b1 = -2.0 * cos_w0;
        b2 = 1.0 - alpha * A;
        a0 = 1.0 + alpha / A;
        a1 = -2.0 * cos_w0;
        a2 = 1.0 - alpha / A;
        break;

    case FILTER_LOWSHELF:
        b0 = A * ((A + 1.0) - (A - 1.0) * cos_w0 + 2.0 * sqrt(A) * alpha);
        b1 = 2.0 * A * ((A - 1.0) - (A + 1.0) * cos_w0);
        b2 = A * ((A + 1.0) - (A - 1.0) * cos_w0 - 2.0 * sqrt(A) * alpha);
        a0 = (A + 1.0) + (A - 1.0) * cos_w0 + 2.0 * sqrt(A) * alpha;
        a1 = -2.0 * ((A - 1.0) + (A + 1.0) * cos_w0);
        a2 = (A + 1.0) + (A - 1.0) * cos_w0 - 2.0 * sqrt(A) * alpha;
        break;

    case FILTER_HIGHSHELF:
        b0 = A * ((A + 1.0) + (A - 1.0) * cos_w0 + 2.0 * sqrt(A) * alpha);
        b1 = -2.0 * A * ((A - 1.0) + (A + 1.0) * cos_w0);
        b2 = A * ((A + 1.0) + (A - 1.0) * cos_w0 - 2.0 * sqrt(A) * alpha);
        a0 = (A + 1.0) - (A - 1.0) * cos_w0 + 2.0 * sqrt(A) * alpha;
        a1 = 2.0 * ((A - 1.0) - (A + 1.0) * cos_w0);
        a2 = (A + 1.0) - (A - 1.0) * cos_w0 - 2.0 * sqrt(A) * alpha;
        break;

    case FILTER_ALLPASS:
        b0 = 1.0 - alpha;
        b1 = -2.0 * cos_w0;
        b2 = 1.0 + alpha;
        a0 = 1.0 + alpha;
        a1 = -2.0 * cos_w0;
        a2 = 1.0 - alpha;
        break;
    }

    /* Normalize by a0 */
    if (fabs(a0) < 1e-15) return -1;

    bq->b0 = b0 / a0;
    bq->b1 = b1 / a0;
    bq->b2 = b2 / a0;
    bq->a1 = a1 / a0;
    bq->a2 = a2 / a0;

    return 0;
}

/* =========================================================================
 * Biquad filtering (Direct Form 1)
 * ========================================================================= */

void biquad_init(biquad_t *bq) {
    if (bq) {
        bq->x1 = 0.0; bq->x2 = 0.0;
        bq->y1 = 0.0; bq->y2 = 0.0;
    }
}

double biquad_process(biquad_t *bq, double x) {
    /* y[n] = b0*x[n] + b1*x[n-1] + b2*x[n-2] - a1*y[n-1] - a2*y[n-2] */
    double y = bq->b0 * x + bq->b1 * bq->x1 + bq->b2 * bq->x2
             - bq->a1 * bq->y1 - bq->a2 * bq->y2;

    bq->x2 = bq->x1;
    bq->x1 = x;
    bq->y2 = bq->y1;
    bq->y1 = y;

    return y;
}

void biquad_process_block(biquad_t *bq, const double *x, double *y, size_t N) {
    if (!bq || !x || !y) return;
    for (size_t i = 0; i < N; i++)
        y[i] = biquad_process(bq, x[i]);
}

/* =========================================================================
 * FIR filtering (Direct Form convolution)
 *   y[n] = sum_{k=0}^{M-1} h[k] * x[n-k]
 * O(N*M) complexity
 * ========================================================================= */

int filter_apply_fir(const double *taps, size_t num_taps,
                     const double *x, double *y, size_t N) {
    if (!taps || !x || !y || num_taps == 0 || N == 0) return -1;

    for (size_t n = 0; n < N; n++) {
        double sum = 0.0;
        for (size_t k = 0; k < num_taps && k <= n; k++)
            sum += taps[k] * x[n - k];
        y[n] = sum;
    }
    return 0;
}

/* =========================================================================
 * IIR filtering (Direct Form 1)
 *   y[n] = sum(b[k]*x[n-k]) - sum(a[k]*y[n-k])
 * ========================================================================= */

int filter_apply_iir(const filter_coeffs_t *coeffs,
                     const double *x, double *y, size_t N) {
    if (!coeffs || !x || !y || N == 0) return -1;

    size_t nb = coeffs->num_b;
    size_t na = coeffs->num_a;

    for (size_t n = 0; n < N; n++) {
        double sum_b = 0.0;
        for (size_t k = 0; k < nb && k <= n; k++)
            sum_b += coeffs->b[k] * x[n - k];

        double sum_a = 0.0;
        for (size_t k = 1; k < na && k <= n; k++)
            sum_a += coeffs->a[k] * y[n - k];

        y[n] = sum_b - sum_a;
    }
    return 0;
}

/* =========================================================================
 * Frequency response computation
 *
 * H(e^{jw}) = (sum b[k]*e^{-jwk}) / (sum a[k]*e^{-jwk})
 *
 * Evaluated at N equally spaced points from 0 to Nyquist.
 * ========================================================================= */

void filter_freqz(const double *b, size_t nb, const double *a, size_t na,
                  double *mag, double *phase, size_t N, uint32_t sample_rate) {
    if (!b || !mag || !phase || N == 0 || sample_rate == 0) return;

    for (size_t i = 0; i < N; i++) {
        double freq = (double)i * sample_rate / (2.0 * N);
        double omega = 2.0 * M_PI * freq / (double)sample_rate;

        /* Compute numerator */
        double bre = 0.0, bim = 0.0;
        for (size_t k = 0; k < nb; k++) {
            bre += b[k] * cos(-(double)k * omega);
            bim += b[k] * sin(-(double)k * omega);
        }

        /* Compute denominator */
        double are = 0.0, aim = 0.0;
        if (a && na > 0) {
            for (size_t k = 0; k < na; k++) {
                are += a[k] * cos(-(double)k * omega);
                aim += a[k] * sin(-(double)k * omega);
            }
        } else {
            are = 1.0;  /* FIR filter: denominator = 1 */
        }

        double den_mag = are * are + aim * aim;
        if (den_mag < 1e-30) den_mag = 1e-30;

        double num_re = bre, num_im = bim;
        double Hre = (num_re * are + num_im * aim) / den_mag;
        double Him = (num_im * are - num_re * aim) / den_mag;

        mag[i] = sqrt(Hre * Hre + Him * Him);
        phase[i] = atan2(Him, Hre);
    }
}

/* =========================================================================
 * Group delay
 *   tau_g(omega) = -d(phase)/d(omega)
 * Approximated via phase difference.
 * ========================================================================= */

double filter_group_delay(const double *b, size_t nb, const double *a, size_t na,
                          double freq_hz, uint32_t sample_rate) {
    if (!b || sample_rate == 0) return 0.0;

    double delta_f = 1.0;  /* 1 Hz step */
    double omega1 = 2.0 * M_PI * (freq_hz - delta_f) / sample_rate;
    double omega2 = 2.0 * M_PI * (freq_hz + delta_f) / sample_rate;

    /* Compute phase at omega1 */
    double bre1 = 0.0, bim1 = 0.0, are1 = 0.0, aim1 = 0.0;
    for (size_t k = 0; k < nb; k++) {
        bre1 += b[k] * cos(-(double)k * omega1);
        bim1 += b[k] * sin(-(double)k * omega1);
    }
    if (a) for (size_t k = 0; k < na; k++) {
        are1 += a[k] * cos(-(double)k * omega1);
        aim1 += a[k] * sin(-(double)k * omega1);
    } else { are1 = 1.0; }
    double phase1 = atan2(bim1 * are1 - bre1 * aim1, bre1 * are1 + bim1 * aim1);

    /* Compute phase at omega2 */
    double bre2 = 0.0, bim2 = 0.0, are2 = 0.0, aim2 = 0.0;
    for (size_t k = 0; k < nb; k++) {
        bre2 += b[k] * cos(-(double)k * omega2);
        bim2 += b[k] * sin(-(double)k * omega2);
    }
    if (a) for (size_t k = 0; k < na; k++) {
        are2 += a[k] * cos(-(double)k * omega2);
        aim2 += a[k] * sin(-(double)k * omega2);
    } else { are2 = 1.0; }
    double phase2 = atan2(bim2 * are2 - bre2 * aim2, bre2 * are2 + bim2 * aim2);

    /* Unwrap phase difference */
    double dphi = phase2 - phase1;
    if (dphi > M_PI) dphi -= 2.0 * M_PI;
    if (dphi < -M_PI) dphi += 2.0 * M_PI;

    double domega = omega2 - omega1;
    return -dphi / domega;
}
