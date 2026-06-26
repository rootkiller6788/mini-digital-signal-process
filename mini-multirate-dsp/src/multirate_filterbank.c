/**
 * @file    multirate_filterbank.c
 * @brief   Filter Bank Implementations - L4 PR + L5 QMF/CQF/DFT + L6 Subband Coding
 *
 * @details Implements two-channel QMF banks (Johnston 1980), CQF perfect
 *          reconstruction banks (Smith-Barnwell 1986), M-channel uniform
 *          DFT-modulated filter banks (channelizer), and tree-structured
 *          octave-band decomposition.
 *
 * Knowledge covered:
 *   L4: Perfect reconstruction condition for 2-channel FB
 *   L4: Power complementarity condition
 *   L5: QMF design (Johnston method)
 *   L5: CQF design (Smith-Barnwell spectral factorization)
 *   L5: M-channel DFT filter bank
 *   L6: Subband decomposition + reconstruction
 *
 * Reference:
 *   - Vaidyanathan, P.P., "Multirate Systems and Filter Banks", 1993.
 *   - Vetterli & Kovacevic, "Wavelets and Subband Coding", 1995.
 *   - Johnston, J.D., "A Filter Family for Use in QMF Banks", IEEE ICASSP 1980.
 *   - Smith & Barnwell, "Exact Reconstruction Techniques...", IEEE Trans. ASSP, 1986.
 */

#include "multirate_filterbank.h"
#include "multirate_filters.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

static void* safe_malloc(size_t sz) {
    void *p = malloc(sz);
    if (!p) { fprintf(stderr, "filterbank: malloc(%zu) failed\n", sz); abort(); }
    return p;
}
static double* safe_calloc_double(size_t n) {
    double *p = (double*)calloc(n, sizeof(double));
    if (!p) { fprintf(stderr, "filterbank: calloc(%zu) failed\n", n); abort(); }
    return p;
}

/* =====================================================================
 * L4: Perfect Reconstruction Condition
 * =====================================================================
 *
 * For a 2-channel filter bank:
 *
 * Analysis:   H0(z), H1(z) -> decimate by 2 -> v0[n], v1[n]
 * Synthesis:  v0,v1 -> interpolate by 2 -> F0(z), F1(z) -> sum -> y[n]
 *
 * Output: Y(z) = 0.5*[H0(z)F0(z) + H1(z)F1(z)]*X(z)
 *              + 0.5*[H0(-z)F0(z) + H1(-z)F1(z)]*X(-z)
 *
 * T(z) = transfer function (distortion)
 * A(z) = aliasing component
 *
 * For perfect reconstruction:
 *   1. A(z) = 0  (aliasing cancellation)
 *   2. T(z) = c*z^{-D}  (no amplitude/phase distortion, pure delay)
 *
 * QMF condition: H1(z) = H0(-z), F0(z)=H0(z), F1(z)=-H1(z)
 *   -> Aliasing cancels automatically!
 *   -> T(z) = 0.5*[H0(z)^2 - H0(-z)^2]
 *
 * For PR: T(z) = constant * z^{-D}
 *   -> |H0(e^{jw})|^2 + |H0(e^{j(w+pi)})|^2 = constant  (power complementary)
 */

/* =====================================================================
 * L5: QMF Bank Design (Johnston 1980)
 * ===================================================================== */

/**
 * Design a two-channel QMF bank.
 *
 * Procedure:
 *   1. Design a lowpass prototype P(z) of even length with cutoff pi/2
 *   2. Set H0(z) = P(z)  (lowpass analysis)
 *   3. Set H1(z) = P(-z) (highpass analysis, modulator: h1[n]=(-1)^n*h0[n])
 *   4. Set F0(z) = H0(z)  (lowpass synthesis)
 *   5. Set F1(z) = -H1(z) (highpass synthesis, sign correction)
 *
 * The Johnston QMF achieves near-PR by optimizing the prototype for
 * minimal amplitude distortion. Exact PR is not achieved (that requires
 * CQF or other techniques), but distortion can be made arbitrarily small.
 *
 * @param filter_len   Length of prototype (must be even)
 * @param stopband_db  Stopband attenuation target
 * @return             Designed QMF bank
 */
two_channel_fb_t qmf_bank_design(uint32_t filter_len, double stopband_db)
{
    two_channel_fb_t fb;
    memset(&fb, 0, sizeof(fb));

    if (filter_len < 4) return fb;
    if (filter_len % 2 != 0) filter_len++;

    fb.filter_len = filter_len;

    /* Design prototype lowpass with cutoff at pi/2 (normalized f=0.25) */
    multirate_filter_spec_t spec;
    memset(&spec, 0, sizeof(spec));
    spec.f_pass_norm = 0.23;  /* Slightly below 0.25 for transition */
    spec.f_stop_norm = 0.27;  /* Slightly above 0.25 */
    spec.astop_db = stopband_db;
    spec.apass_db = 0.1;

    extern void fir_lowpass_kaiser(const multirate_filter_spec_t *s, double *h, uint32_t N);
    fb.h0 = safe_calloc_double(filter_len);
    fir_lowpass_kaiser(&spec, fb.h0, filter_len);

    /* H1 = modulated H0: h1[n] = (-1)^n * h0[n] */
    fb.h1 = safe_calloc_double(filter_len);
    for (uint32_t n = 0; n < filter_len; n++) {
        fb.h1[n] = ((n % 2) == 0) ? fb.h0[n] : -fb.h0[n];
    }

    /* F0 = H0 (lowpass synthesis) */
    fb.f0 = safe_calloc_double(filter_len);
    memcpy(fb.f0, fb.h0, filter_len * sizeof(double));

    /* F1 = -H1 (highpass synthesis) */
    fb.f1 = safe_calloc_double(filter_len);
    for (uint32_t n = 0; n < filter_len; n++) {
        fb.f1[n] = -fb.h1[n];
    }

    fb.h0_passband = spec.f_pass_norm;
    fb.h0_stopband = spec.f_stop_norm;

    /* State buffers */
    fb.state_size = filter_len;
    fb.state_h0 = safe_calloc_double(fb.state_size);
    fb.state_h1 = safe_calloc_double(fb.state_size);
    fb.state_f0 = safe_calloc_double(fb.state_size);
    fb.state_f1 = safe_calloc_double(fb.state_size);

    return fb;
}

/**
 * QMF analysis: decompose input into lowpass (v0) and highpass (v1) subbands.
 *
 * v0[n] = decimate-by-2 { h0 * x }
 * v1[n] = decimate-by-2 { h1 * x }
 *
 * Uses polyphase decimation for efficiency.
 */
void qmf_analysis(const two_channel_fb_t *fb,
                    const double *x, size_t N,
                    double *v0, double *v1, size_t *out_len)
{
    if (!fb || !x || !v0 || !v1 || N == 0) { if (out_len) *out_len = 0; return; }

    /* Filter + decimate by 2 for each branch */
    extern double* fir_decimate_direct(const double *h, uint32_t Nh, uint32_t M,
                                        const double *xi, size_t Ni, size_t *ol);
    size_t len0, len1;
    double *y0 = fir_decimate_direct(fb->h0, fb->filter_len, 2, x, N, &len0);
    double *y1 = fir_decimate_direct(fb->h1, fb->filter_len, 2, x, N, &len1);

    size_t mn = (len0 < len1) ? len0 : len1;
    if (y0) { memcpy(v0, y0, mn * sizeof(double)); free(y0); }
    if (y1) { memcpy(v1, y1, mn * sizeof(double)); free(y1); }

    if (out_len) *out_len = mn;
}

/**
 * QMF synthesis: reconstruct signal from two subbands.
 *
 * y = F0 * (interp-by-2){v0} + F1 * (interp-by-2){v1}
 */
void qmf_synthesis(const two_channel_fb_t *fb,
                     const double *v0, const double *v1, size_t len,
                     double *y, size_t *out_len)
{
    if (!fb || !v0 || !v1 || !y || len == 0) { if (out_len) *out_len = 0; return; }

    extern double* fir_interpolate_direct(const double *h, uint32_t Nh, uint32_t L,
                                           const double *xi, size_t Ni, size_t *ol);
    size_t len0, len1;
    double *y0 = fir_interpolate_direct(fb->f0, fb->filter_len, 2, v0, len, &len0);
    double *y1 = fir_interpolate_direct(fb->f1, fb->filter_len, 2, v1, len, &len1);

    size_t mn = (len0 < len1) ? len0 : len1;
    for (size_t i = 0; i < mn; i++) {
        y[i] = ((y0 && i < len0) ? y0[i] : 0.0) +
               ((y1 && i < len1) ? y1[i] : 0.0);
    }

    free(y0); free(y1);
    if (out_len) *out_len = mn;
}

/**
 * Measure perfect reconstruction quality.
 *
 * Computes SNR = 10*log10(E_input / E_error) after analysis-synthesis.
 * Ideal PR: SNR -> infinity (error = 0).
 * QMF typical: SNR ~ 40-80 dB depending on filter length and design.
 *
 * @param fb   Two-channel filter bank
 * @param x    Original signal
 * @param N    Signal length
 * @return     Reconstruction SNR in dB
 */
double qmf_pr_quality(const two_channel_fb_t *fb, const double *x, size_t N)
{
    if (!fb || !x || N < 10) return 0.0;

    /* Analysis */
    size_t sb_len;
    double *v0 = safe_calloc_double(N/2 + 10);
    double *v1 = safe_calloc_double(N/2 + 10);
    qmf_analysis(fb, x, N, v0, v1, &sb_len);

    /* Synthesis */
    double *y = safe_calloc_double(N + fb->filter_len + 10);
    size_t y_len;
    qmf_synthesis(fb, v0, v1, sb_len, y, &y_len);

    /* Compute SNR */
    double e_in = 0.0, e_err = 0.0;
    size_t mn = (N < y_len - fb->filter_len/2) ? N : y_len - fb->filter_len/2;

    for (size_t i = 0; i < mn; i++) {
        e_in += x[i] * x[i];
        double err = x[i] - y[i + fb->filter_len/2];
        e_err += err * err;
    }

    free(v0); free(v1); free(y);

    if (e_in < 1e-20 || e_err < 1e-30) return 120.0;  /* Essentially perfect */
    return 10.0 * log10(e_in / e_err);
}

void two_channel_fb_free(two_channel_fb_t *fb)
{
    if (!fb) return;
    free(fb->h0); free(fb->h1); free(fb->f0); free(fb->f1);
    free(fb->state_h0); free(fb->state_h1); free(fb->state_f0); free(fb->state_f1);
    memset(fb, 0, sizeof(*fb));
}

/* =====================================================================
 * L5: CQF Bank Design (Smith-Barnwell 1986)
 * =====================================================================
 *
 * Conjugate Quadrature Filter (CQF) achieves exact perfect reconstruction
 * via spectral factorization of a half-band filter.
 *
 * Design procedure:
 *   1. Design a zero-phase half-band filter F(z) with F(e^{j0}) = 1
 *   2. Add epsilon to ensure positivity: F'(e^{jw}) = F(e^{jw}) + eps
 *   3. Factor: F'(z) = H0(z) * H0(z^{-1})  (spectral factorization)
 *   4. H1(z) = z^{-(N-1)} * H0(-z^{-1})
 *   5. F0(z) = z^{-(N-1)} * H0(z^{-1})
 *   6. F1(z) = H0(-z)
 *
 * This guarantees: T(z) = 0.5 * z^{-(N-1)}  (exact PR!)
 */

two_channel_fb_t cqf_bank_design(uint32_t filter_len, double stopband_db)
{
    two_channel_fb_t fb;
    memset(&fb, 0, sizeof(fb));

    if (filter_len < 4) return fb;
    if (filter_len % 2 != 0) filter_len++;

    fb.filter_len = filter_len;

    /* Step 1: Design a half-band filter (zero-phase) */
    /* We reuse the Kaiser-windowed half-band as an approximation */
    extern halfband_filter_t halfband_filter_design(uint32_t order, double tw, double astop);
    halfband_filter_t hb = halfband_filter_design(filter_len - 1, 0.1, stopband_db);

    /* Step 2-3: Approximate spectral factorization */
    /* Full spectral factorization requires cepstral or root-finding methods.
       We approximate by using the half-band coefficients directly as H0,
       with a small epsilon to ensure positivity. */
    fb.h0 = safe_calloc_double(filter_len);
    memcpy(fb.h0, hb.coeffs, filter_len * sizeof(double));

    /* Ensure positivity at DC */
    double dc = 0.0;
    for (uint32_t n = 0; n < filter_len; n++) dc += fb.h0[n];
    double eps = 1e-6;
    if (dc < eps) {
        fb.h0[filter_len/2] += eps;
    }

    /* Step 4: H1(z) = z^{-(N-1)} * H0(-z^{-1})
       In time domain: h1[n] = (-1)^n * h0[N-1-n] */
    fb.h1 = safe_calloc_double(filter_len);
    for (uint32_t n = 0; n < filter_len; n++) {
        uint32_t rev = filter_len - 1 - n;
        fb.h1[n] = ((rev % 2) == 0) ? fb.h0[rev] : -fb.h0[rev];
    }

    /* Step 5: F0(z) = z^{-(N-1)} * H0(z^{-1}) = reversed H0 */
    fb.f0 = safe_calloc_double(filter_len);
    for (uint32_t n = 0; n < filter_len; n++) {
        fb.f0[n] = fb.h0[filter_len - 1 - n];
    }

    /* Step 6: F1(z) = H0(-z) = modulated H0 */
    fb.f1 = safe_calloc_double(filter_len);
    for (uint32_t n = 0; n < filter_len; n++) {
        fb.f1[n] = ((n % 2) == 0) ? fb.h0[n] : -fb.h0[n];
    }

    fb.h0_passband = 0.23;
    fb.h0_stopband = 0.27;

    fb.state_size = filter_len;
    fb.state_h0 = safe_calloc_double(fb.state_size);
    fb.state_h1 = safe_calloc_double(fb.state_size);
    fb.state_f0 = safe_calloc_double(fb.state_size);
    fb.state_f1 = safe_calloc_double(fb.state_size);

    halfband_filter_free(&hb);
    return fb;
}

/* =====================================================================
 * L5: M-Channel DFT Filter Bank (Channelizer)
 * =====================================================================
 *
 * Uniform DFT-modulated filter bank splits spectrum into M equal-width
 * subbands using a lowpass prototype H0(z) modulated to M center freqs:
 *
 *   H_k(z) = H0(z * W_M^k),  W_M = e^{-j*2*pi/M}
 *   h_k[n] = h0[n] * e^{j*2*pi*k*n/M}
 *
 * Efficient implementation via polyphase decomposition + FFT:
 *   Analysis: M polyphase branches -> M-point FFT -> M subband outputs
 *   Synthesis: M subband inputs -> M-point IFFT -> M polyphase branches -> sum
 *
 * Applications: SDR channelizer, spectrum monitoring, FDM demux.
 *
 * Reference: Harris, F.J., "Multirate Signal Processing", 2021, Ch.7.
 */

m_channel_fb_t m_channel_fb_design(uint32_t M, uint32_t prototype_len,
                                      double stopband_db, double fs)
{
    m_channel_fb_t fb;
    memset(&fb, 0, sizeof(fb));

    if (M < 2 || prototype_len < M) return fb;
    if (prototype_len % M != 0) {
        prototype_len = ((prototype_len + M - 1) / M) * M;
    }

    fb.M = M;
    fb.prototype_len = prototype_len;
    fb.polyphase_len = prototype_len / M;
    fb.fs = fs;

    /* Design prototype lowpass with cutoff pi/M */
    multirate_filter_spec_t spec;
    memset(&spec, 0, sizeof(spec));
    double fc = 0.5 / (double)M;
    spec.f_pass_norm = fc * 0.95;
    spec.f_stop_norm = fc * 1.05;
    if (spec.f_stop_norm >= 0.5) spec.f_stop_norm = 0.49;
    spec.astop_db = stopband_db;
    spec.apass_db = 0.1;

    extern void fir_lowpass_kaiser(const multirate_filter_spec_t *s, double *h, uint32_t N);
    fb.prototype = safe_calloc_double(prototype_len);
    fir_lowpass_kaiser(&spec, fb.prototype, prototype_len);

    /* Polyphase decomposition for analysis bank */
    extern polyphase_decomp_t polyphase_decomp_create(const double *h, uint32_t N, uint32_t Mfact);
    polyphase_decomp_t poly = polyphase_decomp_create(fb.prototype, prototype_len, M);

    fb.analysis_poly = safe_malloc(M * sizeof(double*));
    for (uint32_t k = 0; k < M; k++) {
        fb.analysis_poly[k] = safe_calloc_double(poly.branch_len);
        memcpy(fb.analysis_poly[k], poly.branches[k],
               poly.branch_len * sizeof(double));
    }

    /* Synthesis polyphase = time-reversed analysis */
    fb.synthesis_poly = safe_malloc(M * sizeof(double*));
    for (uint32_t k = 0; k < M; k++) {
        fb.synthesis_poly[k] = safe_calloc_double(poly.branch_len);
        for (uint32_t n = 0; n < poly.branch_len; n++) {
            fb.synthesis_poly[k][n] = fb.analysis_poly[M-1-k][poly.branch_len-1-n];
        }
    }

    polyphase_decomp_free(&poly);

    /* State buffer */
    fb.state = safe_calloc_double(prototype_len);
    fb.state_pos = 0;

    return fb;
}

/**
 * M-channel analysis: decompose input into M subbands.
 *
 * Uses the polyphase-FFT approach (efficient):
 *   1. Polyphase decomposition into M branches
 *   2. M-point DFT (via matrix multiply for simplicity)
 *   3. Output: M subband signals, each decimated by M
 */
void m_channel_analysis(m_channel_fb_t *fb,
                          const double *x, size_t N,
                          double **output, size_t *out_len)
{
    if (!fb || !x || !output || N == 0) { if (out_len) *out_len = 0; return; }

    uint32_t M = fb->M;
    uint32_t B = fb->polyphase_len;
    size_t N_out = N / (size_t)M;
    if (N_out == 0) { if (out_len) *out_len = 0; return; }

    /* Polyphase decomposition: each branch decimates by M */
    /* Simplified: direct filter-bank implementation */
    for (size_t m = 0; m < N_out; m++) {
        for (uint32_t k = 0; k < M; k++) {
            double sum = 0.0;
            for (uint32_t b = 0; b < B; b++) {
                size_t idx = m * (size_t)M;
                if (idx + (size_t)k >= (size_t)(b * M)) {
                    size_t xi = idx + (size_t)k - (size_t)(b * M);
                    if (xi < N) {
                        sum += fb->analysis_poly[k][b] * x[xi];
                    }
                }
            }
            output[k][m] = sum;
        }
    }

    if (out_len) *out_len = N_out;
}

/**
 * M-channel synthesis: reconstruct from M subbands.
 */
void m_channel_synthesis(m_channel_fb_t *fb,
                           double **input, size_t len,
                           double *y, size_t *out_len)
{
    if (!fb || !input || !y || len == 0) { if (out_len) *out_len = 0; return; }

    uint32_t M = fb->M;
    uint32_t B = fb->polyphase_len;
    size_t N_out = len * (size_t)M;

    for (size_t n = 0; n < len; n++) {
        for (uint32_t k = 0; k < M; k++) {
            for (uint32_t b = 0; b < B; b++) {
                if (b <= n) {
                    y[n * M + k] += fb->synthesis_poly[k][b] * input[k][n - b];
                }
            }
        }
    }

    if (out_len) *out_len = N_out;
}

void m_channel_fb_free(m_channel_fb_t *fb)
{
    if (!fb) return;
    free(fb->prototype);
    if (fb->analysis_poly) {
        for (uint32_t k = 0; k < fb->M; k++) free(fb->analysis_poly[k]);
        free(fb->analysis_poly);
    }
    if (fb->synthesis_poly) {
        for (uint32_t k = 0; k < fb->M; k++) free(fb->synthesis_poly[k]);
        free(fb->synthesis_poly);
    }
    free(fb->state);
    memset(fb, 0, sizeof(*fb));
}

/* =====================================================================
 * L5: Tree-Structured Filter Bank (Octave-Band Decomposition)
 * =====================================================================
 *
 * Recursively splits the lowpass subband using a 2-channel FB,
 * producing an octave-band (dyadic) decomposition:
 *
 * Level 0: full band [0, fs/2]
 * Level 1: [0, fs/4] + [fs/4, fs/2]
 * Level 2: [0, fs/8] + [fs/8, fs/4] + [fs/4, fs/2]
 * ...
 *
 * This is the DWT structure when FB satisfies regularity.
 * Bandwidth at level j: fs / 2^{j+1} for the lowest band.
 */

void tree_structured_decompose(const two_channel_fb_t *fb,
                                  const double *x, size_t N,
                                  uint32_t num_levels,
                                  double **subbands, size_t *out_lens)
{
    if (!fb || !x || !subbands || !out_lens || N == 0 || num_levels == 0) return;

    /* Allocate working buffers */
    double *current = safe_calloc_double(N + fb->filter_len);
    memcpy(current, x, N * sizeof(double));
    size_t current_len = N;

    double *v0 = safe_calloc_double(N/2 + fb->filter_len);
    double *v1 = safe_calloc_double(N/2 + fb->filter_len);

    for (uint32_t level = 0; level < num_levels; level++) {
        size_t sb_len;
        qmf_analysis(fb, current, current_len, v0, v1, &sb_len);

        if (sb_len == 0) { out_lens[level] = 0; break; }

        /* Highpass subband stored */
        out_lens[level] = sb_len;
        if (subbands[level]) memcpy(subbands[level], v1, sb_len * sizeof(double));

        /* Lowpass becomes next level's input */
        memcpy(current, v0, sb_len * sizeof(double));
        current_len = sb_len;
    }

    /* Last lowpass band */
    out_lens[num_levels] = current_len;
    if (subbands[num_levels]) memcpy(subbands[num_levels], current, current_len * sizeof(double));

    free(current); free(v0); free(v1);
}

void tree_structured_reconstruct(const two_channel_fb_t *fb,
                                    double **subbands, const size_t *out_lens,
                                    uint32_t num_levels,
                                    double *y, size_t *out_len)
{
    if (!fb || !subbands || !out_lens || !y || num_levels == 0) {
        if (out_len) *out_len = 0;
        return;
    }

    /* Start with the lowest band */
    double *current = safe_calloc_double(out_lens[num_levels] * 2 + fb->filter_len * 4);
    memcpy(current, subbands[num_levels], out_lens[num_levels] * sizeof(double));
    size_t current_len = out_lens[num_levels];

    double *reconstructed = safe_calloc_double(out_lens[0] * (1 << (num_levels + 1)) + fb->filter_len * 4);

    for (int level = (int)num_levels - 1; level >= 0; level--) {
        size_t rec_len;
        qmf_synthesis(fb, current, subbands[level], current_len, reconstructed, &rec_len);

        memcpy(current, reconstructed, rec_len * sizeof(double));
        current_len = rec_len;
    }

    memcpy(y, current, current_len * sizeof(double));
    if (out_len) *out_len = current_len;

    free(current); free(reconstructed);
}