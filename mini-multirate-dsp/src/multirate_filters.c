/**
 * @file    multirate_filters.c
 * @brief   Multirate Filter Implementations - L5 CIC, Half-Band, Nyquist
 *
 * @details Implements CIC decimation/interpolation filters (Hogenauer 1981),
 *          CIC compensation filter, half-band FIR design via Kaiser window,
 *          Nyquist (Nth-band) generalization, and polyphase commutator models.
 *
 * Knowledge covered:
 *   L3: Polyphase commutator model (hardware-efficient view)
 *   L5: CIC filter algorithm (no multipliers, Hogenauer architecture)
 *   L5: Half-band filter design (window method + zero-coefficient optimization)
 *   L5: Nyquist filter design (generalized half-band)
 *   L3: Polyphase-vs-direct equivalence verification
 *
 * Reference:
 *   - Hogenauer, E.B., IEEE Trans. ASSP, vol.29, no.2, pp.155-162, 1981.
 *   - Vaidyanathan, P.P., "Multirate Systems and Filter Banks", 1993.
 *   - Harris, F.J., "Multirate Signal Processing", 2nd ed., 2021.
 */

#include "multirate_filters.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

static void* safe_malloc(size_t sz) {
    void *p = malloc(sz);
    if (!p) { fprintf(stderr, "mf: malloc(%zu) failed\n", sz); abort(); }
    return p;
}

static double* safe_calloc_double(size_t n) {
    double *p = (double*)calloc(n, sizeof(double));
    if (!p) { fprintf(stderr, "mf: calloc(%zu) failed\n", n); abort(); }
    return p;
}

/* ─── L5: CIC Filter Initialization ──────────────────────────────────── */

/**
 * CIC decimator architecture (Hogenauer 1981, Fig.5):
 *   Input (high rate fs) -> [Integ x N] -> (decimate M) -> [Comb x N] -> Output
 *
 * Integrator: y[n] = y[n-1] + x[n]
 * Comb:       y[n] = x[n] - x[n - D]   where D = R*M (decimator), D = R (interpolator)
 *
 * For interpolator (reversed):
 *   Input (low rate) -> [Comb x N] -> (interpolate L) -> [Integ x N] -> Output
 */

void cic_config_init(cic_config_t *config, uint32_t N, uint32_t M,
                      uint32_t R, double fs_in, int is_decimator)
{
    if (!config) return;
    memset(config, 0, sizeof(*config));
    config->N = N;
    config->M = M;
    config->R = R;
    config->num_sections = N;
    config->rate_change = (double)M;
    config->input_rate_hz = fs_in;
    config->is_decimator = is_decimator;
    config->output_rate_hz = is_decimator ? (fs_in / (double)M) : (fs_in * (double)M);
}

cic_state_t cic_decimator_init(const cic_config_t *config)
{
    cic_state_t state;
    memset(&state, 0, sizeof(state));
    if (!config || config->N == 0) return state;

    state.num_integrators = config->N;
    state.num_combs = config->N;
    state.diff_delay = config->R * config->M;
    state.is_decimator = 1;
    state.integrator_state = safe_calloc_double(config->N);
    state.comb_state = safe_calloc_double(config->N * state.diff_delay);
    return state;
}

/**
 * CIC decimator single-sample processing.
 *
 * Integrators run at full input rate. Every M-th sample feeds the comb
 * cascade running at the decimated rate. This is the Hogenauer (1981)
 * non-recursive implementation.
 */
int cic_decimator_process(cic_state_t *state, double input, double *output)
{
    if (!state || !state->integrator_state || !state->comb_state) return 0;

    /* Integrator cascade (full rate) */
    double acc = input;
    for (uint32_t j = 0; j < state->num_integrators; j++) {
        state->integrator_state[j] += acc;
        acc = state->integrator_state[j];
    }

    /* Embedded decimation: produce output every M samples */
    static uint64_t sample_count = 0;
    sample_count++;
    uint32_t M = state->diff_delay / state->num_combs;
    if (M == 0) M = state->diff_delay;

    if (sample_count % (uint64_t)M == 0) {
        double comb_val = acc;
        uint32_t D = state->diff_delay;
        for (uint32_t j = 0; j < state->num_combs; j++) {
            uint32_t offset = j * D;
            uint32_t wpos = state->comb_write_idx % D;
            double prev = state->comb_state[offset + wpos];
            state->comb_state[offset + wpos] = comb_val;
            comb_val = comb_val - prev;
        }
        state->comb_write_idx = (state->comb_write_idx + 1) % D;
        if (output) *output = comb_val;
        return 1;
    }
    return 0;
}

void cic_decimator_process_block(cic_state_t *state,
                                   const double *input, size_t N_in,
                                   double *output, size_t *N_out)
{
    if (!state || !input || !output || N_in == 0) { if (N_out) *N_out = 0; return; }
    size_t out_count = 0;
    for (size_t i = 0; i < N_in; i++) {
        double out_sample;
        if (cic_decimator_process(state, input[i], &out_sample))
            output[out_count++] = out_sample;
    }
    if (N_out) *N_out = out_count;
}

/* ─── L5: CIC Interpolation ───────────────────────────────────────────── */

cic_state_t cic_interpolator_init(const cic_config_t *config)
{
    cic_state_t state;
    memset(&state, 0, sizeof(state));
    if (!config || config->N == 0) return state;

    state.num_combs = config->N;
    state.num_integrators = config->N;
    state.diff_delay = config->R;
    state.is_decimator = 0;
    state.integrator_state = safe_calloc_double(config->N);
    state.comb_state = safe_calloc_double(config->N * config->R);
    return state;
}

int cic_interpolator_process(cic_state_t *state, double input, double *output)
{
    if (!state || !output) return 0;

    uint32_t Nc = state->num_combs;
    uint32_t D = state->diff_delay;
    double comb_val = input;

    /* Comb stages at low input rate */
    for (uint32_t j = 0; j < Nc; j++) {
        uint32_t offset = j * D;
        uint32_t wpos = state->comb_write_idx % D;
        double prev = state->comb_state[offset + wpos];
        state->comb_state[offset + wpos] = comb_val;
        comb_val = comb_val - prev;
    }
    state->comb_write_idx++;

    /* Zero-insertion + integrators at high output rate */
    uint32_t L = state->diff_delay;
    if (L == 0) L = 2;

    for (uint32_t k = 0; k < L; k++) {
        double int_val = (k == 0) ? comb_val : 0.0;
        for (uint32_t j = 0; j < state->num_integrators; j++) {
            state->integrator_state[j] += int_val;
            int_val = state->integrator_state[j];
        }
        output[k] = int_val;
    }
    return (int)L;
}

void cic_interpolator_process_block(cic_state_t *state,
                                      const double *input, size_t N_in,
                                      double *output, size_t *N_out)
{
    if (!state || !input || !output || N_in == 0) { if (N_out) *N_out = 0; return; }
    size_t out_count = 0;
    for (size_t i = 0; i < N_in; i++) {
        double out_buf[32];
        int n = cic_interpolator_process(state, input[i], out_buf);
        for (int j = 0; j < n; j++) output[out_count++] = out_buf[j];
    }
    if (N_out) *N_out = out_count;
}

/* ─── L5: CIC Compensation Filter ─────────────────────────────────────── */

/**
 * Design compensation FIR for CIC passband droop.
 * |H_CIC(f)| = |sin(pi*R*M*f) / (M*sin(pi*f))|^N
 * Target: |H_comp(f)| = 1/|H_CIC(f)| for f in [0, f_pass].
 * Method: frequency sampling + IDFT.
 */
void cic_compensation_filter_design(uint32_t N_cic, uint32_t R, uint32_t M,
                                      double f_pass, uint32_t comp_len,
                                      double *coeffs)
{
    if (!coeffs || comp_len == 0 || M == 0) return;

    uint32_t L = comp_len;
    double *H = (double*)calloc(L, sizeof(double));
    if (!H) return;

    for (uint32_t k = 0; k <= L/2; k++) {
        double f = (double)k / (double)L;
        if (f <= f_pass && f > 0.0) {
            double num = sin(M_PI * (double)(R*M) * f);
            double den = (double)M * sin(M_PI * f);
            double cic_mag = (fabs(den) < 1e-15) ? 1.0 : fabs(num/den);
            cic_mag = pow(cic_mag, (double)N_cic);
            H[k] = (cic_mag > 1e-10) ? 1.0/cic_mag : 1.0;
            if (k > 0 && k < L-k) H[L-k] = H[k];
        }
    }
    H[0] = 1.0;

    /* Inverse DFT via cosine transform */
    for (uint32_t n = 0; n < L; n++) {
        double sum = 0.0;
        for (uint32_t k = 0; k < L; k++) {
            sum += H[k] * cos(2.0 * M_PI * (double)(k*n) / (double)L);
        }
        coeffs[n] = sum / (double)L;
    }
    free(H);
}

/* ─── L5: Half-Band Filter Design ─────────────────────────────────────── */

/**
 * Half-band FIR via Kaiser window method.
 *
 * Properties: h[2k]=0 for k!=0, h[0]=0.5, H(w)+H(pi-w)=1.
 * 75% computation savings in decimation/interpolation by 2.
 * Design: lowpass prototype at fs/4, zero even taps, normalize.
 */
halfband_filter_t halfband_filter_design(uint32_t order, double tw_norm, double astop)
{
    halfband_filter_t hb;
    memset(&hb, 0, sizeof(hb));
    if (order < 3 || tw_norm <= 0.0 || tw_norm >= 0.5) return hb;
    if (order % 2 == 0) order++;

    hb.order = order;
    hb.num_coeffs = order + 1;
    hb.transition_width = tw_norm;
    hb.stopband_att_db = astop;
    hb.coeffs = safe_calloc_double(hb.num_coeffs);

    multirate_filter_spec_t spec;
    memset(&spec, 0, sizeof(spec));
    spec.f_pass_norm = 0.25 - tw_norm/2.0;
    spec.f_stop_norm = 0.25 + tw_norm/2.0;
    spec.astop_db = astop;
    spec.apass_db = 0.1;

    extern void fir_lowpass_kaiser(const multirate_filter_spec_t *s, double *h, uint32_t N);
    double *proto = safe_calloc_double(hb.num_coeffs);
    fir_lowpass_kaiser(&spec, proto, hb.num_coeffs);

    double dc = 0.0;
    for (uint32_t n = 0; n < hb.num_coeffs; n++) {
        if (n == 0) hb.coeffs[n] = 0.5;
        else if (n % 2 == 0) hb.coeffs[n] = 0.0;
        else hb.coeffs[n] = proto[n];
        dc += hb.coeffs[n];
    }
    if (fabs(dc) > 1e-12 && fabs(dc-1.0) > 1e-10) {
        double sf = 1.0/dc;
        for (uint32_t n = 0; n < hb.num_coeffs; n++) hb.coeffs[n] *= sf;
        hb.coeffs[0] = 0.5;
    }
    free(proto);
    return hb;
}

/**
 * Half-band decimate-by-2: y[m] = sum h[k] * x[2m-k], k odd only + h[0].
 * ~N/4 multiply-accumulate per output (75% saving vs direct FIR decimation).
 */
double* halfband_decimate_by2(const halfband_filter_t *hb,
                                const double *x, size_t N_in, size_t *out_len)
{
    if (!hb || !x || N_in < 2) { if (out_len) *out_len = 0; return NULL; }
    size_t N_out = N_in/2;
    double *y = safe_calloc_double(N_out);

    for (size_t m = 0; m < N_out; m++) {
        double sum = 0.5 * x[2*m];
        uint32_t half = hb->num_coeffs/2;
        for (uint32_t k = 1; k <= half; k += 2) {
            if (2*m >= (size_t)k) sum += hb->coeffs[k] * x[2*m - k];
            if (2*m + (size_t)k < N_in) sum += hb->coeffs[k] * x[2*m + k];
        }
        y[m] = sum;
    }
    if (out_len) *out_len = N_out;
    return y;
}

/**
 * Half-band interpolate-by-2 via two polyphase branches.
 */
double* halfband_interpolate_by2(const halfband_filter_t *hb,
                                   const double *x, size_t N_in, size_t *out_len)
{
    if (!hb || !x || N_in == 0) { if (out_len) *out_len = 0; return NULL; }
    size_t N_out = N_in * 2;
    double *y = safe_calloc_double(N_out);

    for (size_t n = 0; n < N_in; n++) {
        double s_even = 0.0, s_odd = 0.0;
        for (uint32_t k = 1; k < hb->num_coeffs; k += 2) {
            if (n >= k/2) s_even += hb->coeffs[k] * x[n - k/2];
            if (n >= (k+1)/2) s_odd += hb->coeffs[k] * x[n - (k+1)/2];
        }
        y[2*n]   = 0.5*x[n] + s_even;
        y[2*n+1] = 0.5*x[n] + s_odd;
    }
    if (out_len) *out_len = N_out;
    return y;
}

void halfband_filter_free(halfband_filter_t *hb) {
    if (hb) { free(hb->coeffs); memset(hb, 0, sizeof(*hb)); }
}

/* ─── L5: Nyquist (Nth-band) Filter ────────────────────────────────────── */

/**
 * Nth-band filter: h[k*N] = 0 for k != 0, h[0] = 1/N.
 * Half-band is N=2 case. For N=3: third-band (2/3 coeffs zero).
 */
void nyquist_filter_design(uint32_t N, uint32_t order, double tw_norm,
                             double astop, double *coeffs)
{
    if (!coeffs || N < 2 || order < 3) return;
    if (order % 2 == 0) order++;
    uint32_t Nt = order + 1;

    multirate_filter_spec_t spec;
    memset(&spec, 0, sizeof(spec));
    double fc = 0.5/(double)N;
    spec.f_pass_norm = fc - tw_norm/2.0;
    spec.f_stop_norm = fc + tw_norm/2.0;
    spec.astop_db = astop;
    spec.apass_db = 0.1;

    extern void fir_lowpass_kaiser(const multirate_filter_spec_t *s, double *h, uint32_t Ntaps);
    fir_lowpass_kaiser(&spec, coeffs, Nt);

    for (uint32_t k = 1; k*N < Nt; k++) coeffs[k*N] = 0.0;
    coeffs[0] = 1.0/(double)N;

    double dc = 0.0;
    for (uint32_t k = 0; k < Nt; k++) dc += coeffs[k];
    if (dc > 1e-12 && fabs(dc-1.0) > 1e-10) {
        double sf = 1.0/dc;
        for (uint32_t k = 1; k < Nt; k++)
            if (k % N != 0) coeffs[k] *= sf;
        coeffs[0] = 1.0/(double)N;
    }
}

/* ─── L3: Polyphase Commutator ─────────────────────────────────────────── */

/**
 * Hardware-oriented commutator model for polyphase decimation.
 * M parallel polyphase branches, 1 output every M inputs.
 */
double* polyphase_commutator_decimate(const polyphase_decomp_t *poly,
                                        const double *x, size_t N_in,
                                        size_t *out_len)
{
    if (!poly || !x || N_in == 0) { if (out_len) *out_len = 0; return NULL; }
    uint32_t M = poly->M, B = poly->branch_len;
    size_t N_out = N_in/(size_t)M;
    if (N_out == 0) { if (out_len) *out_len = 0; return NULL; }

    double *y = safe_calloc_double(N_out);
    for (size_t m = 0; m < N_out; m++) {
        double total = 0.0;
        for (uint32_t k = 0; k < M; k++) {
            double sum = 0.0;
            for (uint32_t b = 0; b < B; b++) {
                size_t idx = m*(size_t)M;
                if (idx+(size_t)k >= (size_t)(b*M)) {
                    size_t xi = idx+(size_t)k - (size_t)(b*M);
                    if (xi < N_in) sum += poly->branches[k][b] * x[xi];
                }
            }
            total += sum;
        }
        y[m] = total;
    }
    if (out_len) *out_len = N_out;
    return y;
}

double* polyphase_commutator_interpolate(const polyphase_decomp_t *poly,
                                           const double *x, size_t N_in,
                                           uint32_t L, size_t *out_len)
{
    if (!poly || !x || N_in == 0 || L == 0) { if (out_len) *out_len = 0; return NULL; }
    uint32_t B = poly->branch_len;
    size_t N_out = N_in*(size_t)L;
    double *y = safe_calloc_double(N_out);

    for (size_t n = 0; n < N_in; n++)
        for (uint32_t k = 0; k < L; k++) {
            double sum = 0.0;
            for (uint32_t b = 0; b < B; b++)
                if (b <= n) sum += poly->branches[k][b] * x[n-b];
            y[n*L + k] = sum;
        }
    if (out_len) *out_len = N_out;
    return y;
}

/* ─── L3: Polyphase vs Direct Equivalence ──────────────────────────────── */

/**
 * Verify Noble Identity I: polyphase decimation equals direct filter+decimate.
 * Mathematical identity — error should be ~0 to FP precision.
 */
double verify_polyphase_decim_equivalence(const double *h, uint32_t N,
                                            uint32_t M,
                                            const double *x, size_t N_sig)
{
    if (!h || !x || N == 0 || M == 0 || N_sig == 0) return -1.0;

    extern double* fir_decimate_direct(const double*,uint32_t,uint32_t,const double*,size_t,size_t*);
    size_t len_dir;
    double *y_dir = fir_decimate_direct(h,N,M,x,N_sig,&len_dir);

    polyphase_decomp_t poly = polyphase_decomp_create(h,N,M);
    extern double* polyphase_decimate(const polyphase_decomp_t*,const double*,size_t,uint32_t,size_t*);
    size_t len_poly;
    double *y_poly = polyphase_decimate(&poly,x,N_sig,M,&len_poly);

    double max_err = 0.0;
    if (y_dir && y_poly && len_dir == len_poly && len_dir > 0)
        for (size_t i = 0; i < len_dir; i++) {
            double e = fabs(y_dir[i]-y_poly[i]);
            if (e > max_err) max_err = e;
        }
    else max_err = -1.0;

    free(y_dir); free(y_poly); polyphase_decomp_free(&poly);
    return max_err;
}

double verify_polyphase_interp_equivalence(const double *h, uint32_t N,
                                              uint32_t L,
                                              const double *x, size_t N_sig)
{
    if (!h || !x || N == 0 || L == 0 || N_sig == 0) return -1.0;

    extern double* fir_interpolate_direct(const double*,uint32_t,uint32_t,const double*,size_t,size_t*);
    size_t len_dir;
    double *y_dir = fir_interpolate_direct(h,N,L,x,N_sig,&len_dir);

    polyphase_decomp_t poly = polyphase_decomp_create(h,N,L);
    extern double* polyphase_interpolate(const polyphase_decomp_t*,const double*,size_t,uint32_t,size_t*);
    size_t len_poly;
    double *y_poly = polyphase_interpolate(&poly,x,N_sig,L,&len_poly);

    double max_err = 0.0;
    if (y_dir && y_poly) {
        size_t mn = (len_dir<len_poly)?len_dir:len_poly;
        for (size_t i = 0; i < mn; i++) {
            double e = fabs(y_dir[i]-y_poly[i]);
            if (e > max_err) max_err = e;
        }
    } else max_err = -1.0;

    free(y_dir); free(y_poly); polyphase_decomp_free(&poly);
    return max_err;
}

void cic_state_free(cic_state_t *state) {
    if (state) { free(state->integrator_state); free(state->comb_state); memset(state,0,sizeof(*state)); }
}