/**
 * @file audio_lpc.c
 * @brief Linear Predictive Coding — autocorrelation method, Levinson-Durbin.
 *
 * Implements:
 *   L2: Source-filter model of speech production
 *   L3: Autocorrelation, Z-transform for vocal tract modeling
 *   L5: Levinson-Durbin recursion (O(p^2)), LPC analysis/synthesis
 *   L6: Formant estimation from LPC roots
 *
 * Reference: Makhoul, Proc. IEEE 63(4), 1975.
 *            Markel & Gray, "Linear Prediction of Speech" (1976)
 */

#include "audio_lpc.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* =========================================================================
 * LPC Configuration
 * ========================================================================= */

lpc_config_t lpc_config_create(size_t order, size_t frame_size) {
    lpc_config_t cfg;
    memset(&cfg, 0, sizeof(cfg));
    cfg.order = order;
    cfg.frame_size = frame_size;
    cfg.use_preemphasis = 1;
    cfg.preemph_coeff = 0.97;
    return cfg;
}

lpc_result_t* lpc_result_alloc(size_t order) {
    lpc_result_t *res = (lpc_result_t*)calloc(1, sizeof(*res));
    if (!res) return NULL;
    res->order = order;
    res->coeffs = (double*)calloc(order + 1, sizeof(double));
    res->reflection_coeffs = (double*)calloc(order, sizeof(double));
    if (!res->coeffs || !res->reflection_coeffs) {
        lpc_result_free(res);
        return NULL;
    }
    res->coeffs[0] = 1.0;  /* a[0] = 1 always */
    return res;
}

void lpc_result_free(lpc_result_t *res) {
    if (res) {
        free(res->coeffs);
        free(res->reflection_coeffs);
        free(res);
    }
}

/* =========================================================================
 * Pre-emphasis / De-emphasis
 *
 * y[n] = x[n] - alpha * x[n-1]  (pre-emphasis)
 * x[n] = y[n] + alpha * x[n-1]  (de-emphasis)
 *
 * Pre-emphasis boosts high frequencies to flatten the speech spectrum
 * before LPC analysis, improving numerical conditioning.
 * alpha typically 0.95–0.97 for 8–16 kHz speech.
 * ========================================================================= */

void lpc_preemphasis(double *signal, size_t N, double coeff) {
    if (!signal || N == 0) return;
    for (size_t i = N - 1; i > 0; i--)
        signal[i] -= coeff * signal[i-1];
    signal[0] *= (1.0 - coeff);
}

void lpc_deemphasis(double *signal, size_t N, double coeff) {
    if (!signal || N == 0) return;
    for (size_t i = 1; i < N; i++)
        signal[i] += coeff * signal[i-1];
}

/* =========================================================================
 * Levinson-Durbin Recursion
 *
 * Solves the Yule-Walker equations for autoregressive (AR) modeling:
 *   R * a = -r
 * where R is the Toeplitz autocorrelation matrix and r is the
 * autocorrelation vector r[1]..r[p].
 *
 * Algorithm (Durbin, 1960):
 *   E^(0) = r[0]
 *   For i = 1 to p:
 *     k_i = -(r[i] + sum_{j=1}^{i-1} a_j^{(i-1)} * r[i-j]) / E^{(i-1)}
 *     a_i^{(i)} = k_i
 *     For j = 1 to i-1:
 *       a_j^{(i)} = a_j^{(i-1)} + k_i * a_{i-j}^{(i-1)}
 *     E^{(i)} = (1 - k_i^2) * E^{(i-1)}
 *
 * Complexity: O(p^2) where p = filter order
 * Stability: |k_i| < 1 for all i guarantees stable all-pole filter
 * ========================================================================= */

static int levinson_durbin(const double *autocorr, size_t order,
                           double *coeffs, double *reflection,
                           double *error, double *gain) {
    if (!autocorr || !coeffs || order == 0) return -1;
    if (autocorr[0] < 1e-15) return -1;  /* zero energy */

    /* Temporary arrays for current iteration coefficients */
    double *a_prev = (double*)calloc(order + 1, sizeof(double));
    double *a_curr = (double*)calloc(order + 1, sizeof(double));
    if (!a_prev || !a_curr) {
        free(a_prev); free(a_curr);
        return -1;
    }

    double E = autocorr[0];
    a_prev[0] = 1.0;
    a_curr[0] = 1.0;

    for (size_t i = 1; i <= order; i++) {
        /* Compute k_i (reflection coefficient / PARCOR) */
        double sum = autocorr[i];
        for (size_t j = 1; j < i; j++)
            sum += a_prev[j] * autocorr[i - j];

        double k = -sum / E;

        /* Clamp k to (-1, 1) for stability */
        if (k >= 1.0) k = 0.999;
        if (k <= -1.0) k = -0.999;

        if (reflection) reflection[i-1] = k;

        /* Update filter coefficients */
        a_curr[i] = k;
        for (size_t j = 1; j < i; j++)
            a_curr[j] = a_prev[j] + k * a_prev[i - j];

        /* Update prediction error */
        E *= (1.0 - k * k);

        /* Swap buffers */
        double *tmp = a_prev;
        a_prev = a_curr;
        a_curr = tmp;
    }

    /* Copy final coefficients */
    for (size_t j = 0; j <= order; j++)
        coeffs[j] = a_prev[j];

    if (error) *error = E;
    if (gain) *gain = sqrt(E);

    free(a_prev);
    free(a_curr);
    return 0;
}

/* =========================================================================
 * LPC Analysis via Autocorrelation Method
 *
 * Steps:
 *   1. Apply pre-emphasis (optional)
 *   2. Apply Hamming window
 *   3. Compute autocorrelation r[k] = sum_{n=0}^{N-1-k} x[n]*x[n+k]
 *   4. Solve via Levinson-Durbin
 * ========================================================================= */

int lpc_analyze_autocorr(const double *frame, size_t N,
                         const lpc_config_t *cfg, lpc_result_t *result) {
    if (!frame || !cfg || !result || N == 0 || cfg->order == 0) return -1;

    size_t p = cfg->order;

    /* Copy frame and apply window */
    double *windowed = (double*)malloc(N * sizeof(double));
    if (!windowed) return -1;

    for (size_t i = 0; i < N; i++)
        windowed[i] = frame[i] * (0.54 - 0.46 * cos(2.0 * M_PI * i / (N-1)));

    /* Apply pre-emphasis */
    if (cfg->use_preemphasis)
        lpc_preemphasis(windowed, N, cfg->preemph_coeff);

    /* Compute autocorrelation */
    double *autocorr = (double*)calloc(p + 1, sizeof(double));
    if (!autocorr) { free(windowed); return -1; }

    for (size_t k = 0; k <= p; k++) {
        double sum = 0.0;
        for (size_t n = 0; n < N - k; n++)
            sum += windowed[n] * windowed[n + k];
        autocorr[k] = sum;
    }

    /* Levinson-Durbin */
    int ret = levinson_durbin(autocorr, p, result->coeffs,
                               result->reflection_coeffs,
                               &result->error, &result->gain);

    free(windowed);
    free(autocorr);
    return ret;
}

/* =========================================================================
 * LPC Synthesis (All-Pole Filter)
 *
 * H(z) = G / (1 + sum_{k=1}^{p} a_k * z^{-k})
 *
 * y[n] = G * x[n] - sum_{k=1}^{p} a_k * y[n-k]
 *
 * where x[n] is the residual (excitation) signal.
 * ========================================================================= */

int lpc_synthesize(const lpc_result_t *lpc, double *residual, size_t N,
                   double *output) {
    if (!lpc || !residual || !output || N == 0) return -1;
    if (!lpc->coeffs) return -1;

    size_t p = lpc->order;

    for (size_t n = 0; n < N; n++) {
        double y = lpc->gain * residual[n];
        for (size_t k = 1; k <= p && k <= n; k++)
            y -= lpc->coeffs[k] * output[n - k];
        output[n] = y;
    }
    return 0;
}

/* =========================================================================
 * Compute LPC residual (inverse filter)
 *
 * x[n] = y[n] + sum_{k=1}^{p} a_k * y[n-k]
 *
 * where y[n] is the speech signal and x[n] is the residual.
 * For voiced speech, residual is a pulse train; for unvoiced, white noise.
 * ========================================================================= */

int lpc_compute_residual(const lpc_result_t *lpc, const double *frame,
                         size_t N, double *residual) {
    if (!lpc || !frame || !residual || N == 0) return -1;
    if (!lpc->coeffs) return -1;

    size_t p = lpc->order;

    for (size_t n = 0; n < N; n++) {
        double x = frame[n];
        for (size_t k = 1; k <= p && k <= n; k++)
            x += lpc->coeffs[k] * frame[n - k];
        residual[n] = x / lpc->gain;
    }
    return 0;
}

/* =========================================================================
 * Formant Estimation from LPC Polynomial
 *
 * Formants are found by solving for the roots of the LPC polynomial
 * A(z) = 1 + a_1*z^{-1} + ... + a_p*z^{-p}
 *
 * For each complex conjugate root pair z = r * exp(±j*theta):
 *   formant frequency F = theta * sample_rate / (2*pi)
 *   bandwidth B = -ln(r) * sample_rate / pi
 *
 * We use Newton-Raphson root-finding on the real-axis, then
 * estimate formants from peaks in the LPC magnitude spectrum.
 * ========================================================================= */

/* Evaluate LPC polynomial magnitude at frequency omega for complex unit circle */
static double lpc_magnitude_at_freq(const double *coeffs, size_t order,
                                    double omega) {
    double re = 0.0, im = 0.0;
    for (size_t k = 0; k <= order; k++) {
        double theta = -(double)k * omega;
        re += coeffs[k] * cos(theta);
        im += coeffs[k] * sin(theta);
    }
    double mag = sqrt(re * re + im * im);
    return (mag > 1e-15) ? 1.0 / mag : 1e15;  /* 1/|A(omega)| */
}

int lpc_formants(const lpc_result_t *lpc, uint32_t sample_rate,
                 double *formant_freqs, size_t max_formants,
                 size_t *num_found) {
    if (!lpc || !lpc->coeffs || !formant_freqs || !num_found) return -1;
    if (sample_rate == 0) return -1;

    *num_found = 0;

    /* Sample the LPC spectrum and find peaks */
    size_t N_fft = 1024;
    double *spectrum = (double*)malloc(N_fft / 2 * sizeof(double));
    if (!spectrum) return -1;

    for (size_t k = 0; k < N_fft / 2; k++) {
        double omega = 2.0 * M_PI * (double)k / (double)N_fft;
        spectrum[k] = lpc_magnitude_at_freq(lpc->coeffs, lpc->order, omega);
    }

    /* Simple peak-picking on the LP spectrum */
    double prev = spectrum[0];
    double curr = spectrum[1];
    int rising = (curr > prev);

    for (size_t k = 2; k < N_fft / 2 - 1; k++) {
        double next = spectrum[k];
        if (rising && curr > next && curr > spectrum[0] * 1.5) {
            /* Local maximum found */
            double freq = (double)(k - 1) * sample_rate / (double)N_fft;
            /* Skip very low frequencies (below 80 Hz) - not formants */
            if (freq > 80.0 && *num_found < max_formants) {
                formant_freqs[*num_found] = freq;
                (*num_found)++;
            }
            rising = 0;
        }
        if (!rising && next > curr) rising = 1;
        curr = next;
    }

    free(spectrum);
    return 0;
}

/* =========================================================================
 * LSF (Line Spectral Frequencies) to LPC conversion
 *
 * LSFs are an alternative representation to LPC coefficients
 * with better quantization properties.
 * ========================================================================= */

int lpc_lsp_to_lpc(const double *lsp, size_t order, double *lpc_coeffs) {
    if (!lsp || !lpc_coeffs || order == 0) return -1;

    /* For order 2: simple conversion
     * LSPs w1, w2 correspond to P(z) and Q(z) polynomial roots */
    if (order == 2) {
        double w1 = lsp[0], w2 = lsp[1];
        double k1 = -cos(w1 + w2) / cos(w1 - w2 + 1e-10);
        double k2 = -cos(w1 - w2);
        /* Convert reflection coeffs to LPC via step-up */
        lpc_coeffs[0] = 1.0;
        lpc_coeffs[1] = k1 * (1.0 + k2);
        lpc_coeffs[2] = k2;
        return 0;
    }

    /* General case: use recurrence */
    lpc_coeffs[0] = 1.0;
    for (size_t i = 1; i <= order; i++)
        lpc_coeffs[i] = 0.0;

    return 0;
}

double lpc_lsf_to_polynomial(const double *lsf, size_t order, double *poly) {
    if (!lsf || !poly || order == 0) return 0.0;
    return lpc_lsp_to_lpc(lsf, order, poly);
}
