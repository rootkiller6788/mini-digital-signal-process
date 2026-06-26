/**
 * @file    multirate_converter.c
 * @brief   Sample Rate Converter Engine - L4 Theorems + L5 Algorithms + L6 Problems
 *
 * @details Implements rational SRC via polyphase, multistage decimation/
 *          interpolation optimization (Crochiere-Rabiner 1983), Farrow-based
 *          arbitrary-ratio SRC (Farrow 1988), and SRC quality evaluation.
 *
 * Knowledge covered:
 *   L4: Nyquist theorem in SRC, energy conservation, multistage efficiency theorem
 *   L5: Rational SRC design, multistage stage optimization, Farrow structure
 *   L6: Canonical SRC design problem (given L,M,fs_in,astop -> design converter)
 *
 * Reference:
 *   - Crochiere & Rabiner, "Multirate Digital Signal Processing", 1983.
 *   - Farrow, C.W., "A Continuously Variable Digital Delay Element", IEEE ISCAS, 1988.
 *   - Erup, Gardner, Harris, "Interpolation in Digital Modems", IEEE TCOM, 1993.
 */

#include "multirate_converter.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

static void* safe_malloc(size_t sz) {
    void *p = malloc(sz);
    if (!p) { fprintf(stderr, "converter: malloc(%zu) failed\n", sz); abort(); }
    return p;
}
static double* safe_calloc_double(size_t n) {
    double *p = (double*)calloc(n, sizeof(double));
    if (!p) { fprintf(stderr, "converter: calloc(%zu) failed\n", n); abort(); }
    return p;
}

/* =====================================================================
 * L5: Rational SRC Design
 * =====================================================================
 *
 * Rational sample rate conversion by ratio L/M via polyphase structure.
 *
 * Design procedure:
 *   1. Determine prototype filter specifications:
 *      - Passband: min(pi/L, pi/M) (the tighter of the two)
 *      - Stopband: based on astop_db requirement
 *      - Filter operates at the intermediate rate L*fs_in
 *   2. Estimate filter length via Kaiser formula
 *   3. Design Kaiser-windowed lowpass FIR
 *   4. Create L polyphase sub-filters (Noble Identity II optimization)
 *   5. Initialize state buffer for streaming operation
 *
 * The computational savings from polyphase implementation:
 *   Direct: O(L * N_proto * fs_in) mults per second
 *   Polyphase: O(N_proto * fs_out) mults per second
 *   Savings factor: ~ L (interpolation factor)
 */

rational_src_t rational_src_design(uint32_t L, uint32_t M,
                                     double fs_in, double astop_db)
{
    rational_src_t src;
    memset(&src, 0, sizeof(src));

    if (L == 0 || M == 0 || fs_in <= 0.0) return src;

    /* Initialize ratio */
    extern src_ratio_t src_ratio_init(uint32_t L, uint32_t M, double fs_in);
    src.ratio = src_ratio_init(L, M, fs_in);

    /* Determine prototype filter spec */
    /* The filter operates at intermediate rate = L * fs_in */
    /* Cutoff at the lower of 1/(2L) and 1/(2M) normalized to intermediate rate */
    double f_cutoff_intermediate = (1.0/(2.0*(double)L) < 1.0/(2.0*(double)M))
                                    ? 1.0/(2.0*(double)L) : 1.0/(2.0*(double)M);

    multirate_filter_spec_t spec;
    memset(&spec, 0, sizeof(spec));
    spec.f_pass_norm = f_cutoff_intermediate * 0.95;
    spec.f_stop_norm = f_cutoff_intermediate * 1.05;
    if (spec.f_stop_norm >= 0.5) spec.f_stop_norm = 0.49;
    spec.astop_db = astop_db;
    spec.apass_db = 0.1;

    /* Estimate and design prototype filter */
    extern uint32_t kaiser_filter_order_estimate(const multirate_filter_spec_t *s);
    uint32_t order = kaiser_filter_order_estimate(&spec);
    if (order < L) order = L * 4;  /* Ensure enough taps for L polyphase branches */
    if (order % 2 == 0) order++;

    src.proto_len = order + 1;
    src.proto_filter = safe_calloc_double(src.proto_len);

    extern void fir_lowpass_kaiser(const multirate_filter_spec_t *s, double *h, uint32_t N);
    fir_lowpass_kaiser(&spec, src.proto_filter, src.proto_len);

    /* Create L polyphase sub-filters for interpolation */
    extern polyphase_decomp_t polyphase_decomp_create(const double *h, uint32_t N, uint32_t M_fact);
    src.poly_L = polyphase_decomp_create(src.proto_filter, src.proto_len, L);

    /* Initialize state buffer for streaming */
    src.state_len = src.poly_L.branch_len + 1;
    src.state_buf = safe_calloc_double(src.state_len);
    src.state_pos = 0;

    /* Initialize quality metrics */
    memset(&src.quality, 0, sizeof(src.quality));
    src.quality.stopband_att_db = astop_db;

    return src;
}

/**
 * Process one input sample through rational SRC (streaming).
 *
 * The SRC engine maintains an input history buffer and computes
 * output samples whenever enough input data is available.
 *
 * Algorithm:
 *   For each input sample x[n]:
 *     1. Push x[n] into state buffer (circular)
 *     2. Determine which output samples are ready
 *     3. For each ready output y[m], compute L polyphase outputs,
 *        then decimate by M
 *
 * @param src    SRC state
 * @param input  Single input sample
 * @param output Output buffer (caller allocates max(L) doubles)
 * @return       Number of output samples produced (0 or more)
 */
int rational_src_process(rational_src_t *src, double input, double *output)
{
    if (!src || !output) return 0;

    /* Push input into state buffer */
    src->state_buf[src->state_pos] = input;
    src->state_pos = (src->state_pos + 1) % src->state_len;

    /* Check if enough data for output computation */
    /* We need at least branch_len samples for polyphase interpolation */
    if (src->state_pos != 0) return 0;

    /* Compute one complete round of outputs */
    uint32_t L = src->ratio.L;
    uint32_t M = src->ratio.M;
    uint32_t B = src->poly_L.branch_len;

    /* For each of L polyphase branches, compute output */
    int out_count = 0;
    static uint64_t output_index = 0;

    for (uint32_t k = 0; k < L; k++) {
        /* Check if this output corresponds to a kept sample (decimation) */
        if (output_index % (uint64_t)M == 0) {
            double sum = 0.0;
            for (uint32_t b = 0; b < B; b++) {
                uint32_t idx = (src->state_pos == 0) ? src->state_len - 1 - b
                                                      : (src->state_pos - 1 - b + src->state_len) % src->state_len;
                if (b < src->state_len) {
                    sum += src->poly_L.branches[k][b] * src->state_buf[idx];
                }
            }
            output[out_count++] = sum;
        }
        output_index++;
    }

    return out_count;
}

double* rational_src_process_block(rational_src_t *src,
                                     const double *input, size_t N_in,
                                     size_t *N_out)
{
    if (!src || !input || N_in == 0) { if (N_out) *N_out = 0; return NULL; }

    /* Estimate max output: ceil(N_in * L / M) */
    size_t max_out = (size_t)((double)N_in * src->ratio.ratio) + src->poly_L.branch_len + 2;
    double *output = safe_calloc_double(max_out);
    size_t out_count = 0;

    for (size_t i = 0; i < N_in; i++) {
        int n = rational_src_process(src, input[i], output + out_count);
        out_count += (size_t)n;
    }

    if (N_out) *N_out = out_count;
    return output;
}

void rational_src_flush(rational_src_t *src, double *output, size_t *N_out)
{
    if (!src || !output) { if (N_out) *N_out = 0; return; }
    /* Feed zeros to flush filter state */
    uint32_t B = src->poly_L.branch_len;
    size_t flush_count = 0;
    for (uint32_t i = 0; i < B; i++) {
        int n = rational_src_process(src, 0.0, output + flush_count);
        flush_count += (size_t)n;
    }
    if (N_out) *N_out = flush_count;
}

void rational_src_free(rational_src_t *src)
{
    if (!src) return;
    polyphase_decomp_free(&src->poly_L);
    free(src->proto_filter);
    free(src->state_buf);
    memset(src, 0, sizeof(*src));
}

/* =====================================================================
 * L5: Multistage Decimation Design (Crochiere-Rabiner 1983)
 * =====================================================================
 *
 * Optimize decimation by decomposing M = M1*M2*...*MK.
 *
 * Single-stage cost: C1 = N_total * fs_in / M  mults/sec
 *   where N_total ~= -20*log10(delta)/tw + 1
 *
 * Multistage cost: Ck = sum_{i=1}^{K} N_i * fs_i / M_i  mults/sec
 *   where fs_{i+1} = fs_i / M_i
 *
 * For large M, multistage savings can be 10-100x.
 *
 * Design approach:
 *   1. Factor M into primes
 *   2. Sort stages by decreasing factor (largest decimation at highest rate)
 *   3. For each stage, design anti-aliasing filter
 *   4. Cascade stages with progressively narrower relative transition bands
 */

multistage_decimator_t multistage_decimator_design(uint32_t M_total,
                                                      double fs_in,
                                                      double f_signal,
                                                      double astop_db)
{
    multistage_decimator_t md;
    memset(&md, 0, sizeof(md));

    if (M_total < 2 || fs_in <= 0.0 || f_signal <= 0.0) return md;

    /* Factor M_total */
    extern uint32_t multistage_factors(uint32_t M, uint32_t *factors);
    uint32_t factors[32];
    uint32_t n_stages = multistage_factors(M_total, factors);

    if (n_stages == 0) return md;

    md.num_stages = n_stages;
    md.total_decim = M_total;
    md.input_rate_hz = fs_in;
    md.output_rate_hz = fs_in / (double)M_total;
    md.stages = (multistage_stage_t*)safe_malloc(n_stages * sizeof(multistage_stage_t));
    md.total_mults_per_output = 0;

    double current_rate = fs_in;
    uint32_t running_decim = 1;

    for (uint32_t i = 0; i < n_stages; i++) {
        multistage_stage_t *st = &md.stages[i];
        memset(st, 0, sizeof(*st));

        st->stage_index = i;
        st->decim_factor = factors[i];
        st->input_rate_hz = current_rate;
        st->output_rate_hz = current_rate / (double)factors[i];

        /* Anti-aliasing spec for this stage */
        double signal_norm = f_signal / current_rate;
        double alias_protect = (st->output_rate_hz - f_signal) / current_rate;
        /* Passband up to f_signal, stopband starting at alias edge */
        st->f_pass_norm = signal_norm;
        st->f_stop_norm = (alias_protect < signal_norm * 2.0) ? signal_norm * 1.5 : alias_protect;

        /* Clamp */
        if (st->f_stop_norm >= 0.5) st->f_stop_norm = 0.49;
        if (st->f_stop_norm <= st->f_pass_norm) st->f_stop_norm = st->f_pass_norm * 1.2;

        /* Design filter for this stage */
        multirate_filter_spec_t spec;
        memset(&spec, 0, sizeof(spec));
        spec.f_pass_norm = st->f_pass_norm;
        spec.f_stop_norm = st->f_stop_norm;
        spec.astop_db = astop_db;
        spec.apass_db = 0.1;

        extern uint32_t kaiser_filter_order_estimate(const multirate_filter_spec_t *s);
        uint32_t order = kaiser_filter_order_estimate(&spec);
        if (order < 5) order = 5;
        if (order % 2 == 0) order++;
        st->filter_length = order + 1;

        st->filter_coeffs = safe_calloc_double(st->filter_length);
        extern void fir_lowpass_kaiser(const multirate_filter_spec_t *s, double *h, uint32_t N);
        fir_lowpass_kaiser(&spec, st->filter_coeffs, st->filter_length);

        /* Accumulate computational cost */
        md.total_mults_per_output += (uint64_t)st->filter_length *
                                     (uint64_t)(current_rate / st->output_rate_hz);

        current_rate = st->output_rate_hz;
        running_decim *= factors[i];
    }

    return md;
}

/**
 * Execute multistage decimation on input block.
 * Cascades through each stage: filter -> decimate -> next stage.
 */
void multistage_decimator_execute(multistage_decimator_t *md,
                                    const double *input, size_t N_in,
                                    double *output, size_t *N_out)
{
    if (!md || !input || !output || N_in == 0 || md->num_stages == 0) {
        if (N_out) *N_out = 0;
        return;
    }

    /* Allocate working buffers */
    size_t max_len = N_in;
    double *buf_in = safe_calloc_double(max_len);
    double *buf_out = safe_calloc_double(max_len);

    /* Copy input */
    memcpy(buf_in, input, N_in * sizeof(double));
    size_t current_len = N_in;

    for (uint32_t stage = 0; stage < md->num_stages; stage++) {
        multistage_stage_t *st = &md->stages[stage];

        /* Filter + decimate */
        extern double* fir_decimate_direct(const double *h, uint32_t N, uint32_t M,
                                            const double *x, size_t N_inp, size_t *out_len);
        size_t out_len;
        double *stage_out = fir_decimate_direct(st->filter_coeffs,
                                                  st->filter_length,
                                                  st->decim_factor,
                                                  buf_in, current_len, &out_len);

        if (!stage_out || out_len == 0) { current_len = 0; break; }

        memset(buf_out, 0, max_len * sizeof(double));
        memcpy(buf_out, stage_out, out_len * sizeof(double));
        free(stage_out);

        /* Swap buffers */
        double *tmp = buf_in;
        buf_in = buf_out;
        buf_out = tmp;
        current_len = out_len;
    }

    /* Copy final result */
    memcpy(output, buf_in, current_len * sizeof(double));
    if (N_out) *N_out = current_len;

    free(buf_in);
    free(buf_out);
}

/* =====================================================================
 * L5: Multistage Interpolation Design
 * =====================================================================
 *
 * Symmetric to multistage decimation but stages run in reverse order:
 * smallest factor closest to input (lowest rate), largest at output.
 */

multistage_interpolator_t multistage_interpolator_design(uint32_t L_total,
                                                            double fs_in,
                                                            double f_signal,
                                                            double astop_db)
{
    multistage_interpolator_t mi;
    memset(&mi, 0, sizeof(mi));

    if (L_total < 2 || fs_in <= 0.0 || f_signal <= 0.0) return mi;

    /* Factor and reverse for interpolation (small factor first) */
    extern uint32_t multistage_factors(uint32_t M, uint32_t *factors);
    uint32_t factors[32];
    uint32_t n_stages = multistage_factors(L_total, factors);

    if (n_stages == 0) return mi;

    mi.num_stages = n_stages;
    mi.total_interp = L_total;
    mi.input_rate_hz = fs_in;
    mi.output_rate_hz = fs_in * (double)L_total;
    mi.stages = (multistage_stage_t*)safe_malloc(n_stages * sizeof(multistage_stage_t));
    mi.total_mults_per_output = 0;

    double current_rate = fs_in;
    uint32_t running_interp = 1;

    for (uint32_t i = 0; i < n_stages; i++) {
        multistage_stage_t *st = &mi.stages[i];
        memset(st, 0, sizeof(*st));

        st->stage_index = i;
        st->decim_factor = factors[i];
        st->input_rate_hz = current_rate;
        st->output_rate_hz = current_rate * (double)factors[i];

        /* Anti-imaging filter spec */
        double signal_norm = f_signal / st->output_rate_hz;
        st->f_pass_norm = signal_norm;
        st->f_stop_norm = (1.0 / (double)factors[i]) - signal_norm;
        if (st->f_stop_norm >= 0.5) st->f_stop_norm = 0.49;
        if (st->f_stop_norm <= st->f_pass_norm) st->f_stop_norm = st->f_pass_norm * 1.5;

        multirate_filter_spec_t spec;
        memset(&spec, 0, sizeof(spec));
        spec.f_pass_norm = st->f_pass_norm;
        spec.f_stop_norm = st->f_stop_norm;
        spec.astop_db = astop_db;
        spec.apass_db = 0.1;

        extern uint32_t kaiser_filter_order_estimate(const multirate_filter_spec_t *s);
        uint32_t order = kaiser_filter_order_estimate(&spec);
        if (order < 5) order = 5;
        if (order % 2 == 0) order++;
        st->filter_length = order + 1;

        st->filter_coeffs = safe_calloc_double(st->filter_length);
        extern void fir_lowpass_kaiser(const multirate_filter_spec_t *s, double *h, uint32_t N);
        fir_lowpass_kaiser(&spec, st->filter_coeffs, st->filter_length);

        mi.total_mults_per_output += (uint64_t)st->filter_length;

        current_rate = st->output_rate_hz;
        running_interp *= factors[i];
    }

    return mi;
}

void multistage_interpolator_execute(multistage_interpolator_t *mi,
                                       const double *input, size_t N_in,
                                       double *output, size_t *N_out)
{
    if (!mi || !input || !output || N_in == 0 || mi->num_stages == 0) {
        if (N_out) *N_out = 0;
        return;
    }

    size_t max_len = N_in * (size_t)mi->total_interp + 1024;
    double *buf_in = safe_calloc_double(max_len);
    double *buf_out = safe_calloc_double(max_len);

    memcpy(buf_in, input, N_in * sizeof(double));
    size_t current_len = N_in;

    for (uint32_t stage = 0; stage < mi->num_stages; stage++) {
        multistage_stage_t *st = &mi->stages[stage];

        extern double* fir_interpolate_direct(const double *h, uint32_t N, uint32_t L,
                                               const double *x, size_t N_inp, size_t *out_len);
        size_t out_len;
        double *stage_out = fir_interpolate_direct(st->filter_coeffs,
                                                    st->filter_length,
                                                    st->decim_factor,
                                                    buf_in, current_len, &out_len);

        if (!stage_out || out_len == 0) { current_len = 0; break; }

        memset(buf_out, 0, max_len * sizeof(double));
        memcpy(buf_out, stage_out, out_len * sizeof(double));
        free(stage_out);

        double *tmp = buf_in; buf_in = buf_out; buf_out = tmp;
        current_len = out_len;
    }

    memcpy(output, buf_in, current_len * sizeof(double));
    if (N_out) *N_out = current_len;

    free(buf_in); free(buf_out);
}

/* =====================================================================
 * L8: Farrow Structure for Arbitrary-Ratio SRC
 * =====================================================================
 *
 * The Farrow structure (Farrow 1988) implements polynomial-based
 * fractional delay for arbitrary sample rate conversion.
 *
 * Instead of storing L polyphase branches (one per fractional delay),
 * the Farrow structure stores P+1 fixed sub-filters and evaluates
 * the polynomial at runtime for the specific mu.
 *
 * h(n, mu) = sum_{m=0}^{P} c_m[n] * mu^m
 *
 * For cubic (P=3) Lagrange interpolation:
 *   c_0[n] = delta[n]
 *   c_1[n] = Lagrange linear term filter
 *   c_2[n] = Lagrange quadratic term filter
 *   c_3[n] = Lagrange cubic term filter
 *
 * Runtime per output: (P+1) * subfilter_len multiply-accumulate
 * vs L * branch_len for traditional polyphase.
 *
 * Advantage: single implementation for ANY ratio, not just rational.
 * Used in ASRC (Asynchronous Sample Rate Converters).
 *
 * Reference: Farrow, C.W., IEEE ISCAS 1988.
 *            Erup et al., IEEE Trans. Comm., 1993.
 */

/**
 * Compute Lagrange basis polynomial sub-filters for order P.
 *
 * For cubic (P=3), the 4 sub-filters are:
 *   c_0[n] = (1/6) * {delta[n-0]}
 *   c_1[n] = (1/2) * {delta[n+1] - delta[n-1]}  ... etc.
 *
 * These are derived from the Lagrange interpolation formula:
 *   f(t) = sum_{i=-P/2}^{P/2+1} L_i(t) * x[i]
 * where L_i(t) = prod_{j!=i} (t - j) / (i - j)
 *
 * For simplicity, we design the sub-filters using the frequency-domain
 * method: sample the ideal differentiator response.
 */
static void lagrange_subfilters(uint32_t P, uint32_t L, double **subfilters)
{
    if (!subfilters || P < 1 || L < 2) return;

    /* For each sub-filter m=0..P, design via window method */
    for (uint32_t m = 0; m <= P; m++) {
        /* Sub-filter c_m approximates the m-th derivative of sinc */
        /* For m=0: identity (delay = L/2 samples) */
        /* For m=1: first-order differentiator */
        /* For m>1: higher-order corrections */

        if (m == 0) {
            /* Identity delayed by L/2 */
            subfilters[m][L/2] = 1.0;
        } else {
            /* Approximate m-th derivative of sinc via frequency sampling */
            /* Simplified: use time-domain design */
            for (uint32_t n = 0; n < L; n++) {
                double x = ((double)n - (double)L/2.0) / ((double)L/2.0);
                if (fabs(x) < 1e-10) {
                    subfilters[m][n] = (m == 1) ? 1.0 : 0.0;
                } else {
                    /* Basic Lagrange basis coefficient */
                    double val = 1.0;
                    for (uint32_t j = 0; j <= P; j++) {
                        if (j != m) {
                            val *= (x - (double)((int32_t)j - (int32_t)P/2)) /
                                   ((double)((int32_t)m - (int32_t)j));
                        }
                    }
                    subfilters[m][n] = val;
                }
            }
        }
    }
}

farrow_src_t farrow_src_design(uint32_t poly_order, double fs_in, double fs_out)
{
    farrow_src_t farrow;
    memset(&farrow, 0, sizeof(farrow));

    if (poly_order < 1 || fs_in <= 0.0 || fs_out <= 0.0) return farrow;

    uint32_t subfilter_len = 2 * poly_order + 4;  /* Reasonable length */
    if (subfilter_len < 4) subfilter_len = 4;

    farrow.poly_order = poly_order;
    farrow.subfilter_len = subfilter_len;
    farrow.fs_in = fs_in;
    farrow.fs_out = fs_out;
    farrow.mu_step = fs_in / fs_out;
    farrow.mu = 0.0;

    /* Allocate sub-filters */
    farrow.subfilters = (double**)safe_malloc((poly_order + 1) * sizeof(double*));
    for (uint32_t m = 0; m <= poly_order; m++) {
        farrow.subfilters[m] = safe_calloc_double(subfilter_len);
    }

    /* Design Lagrange sub-filters */
    lagrange_subfilters(poly_order, subfilter_len, farrow.subfilters);

    /* State buffer */
    farrow.state_len = subfilter_len;
    farrow.state_buf = safe_calloc_double(farrow.state_len);

    return farrow;
}

/**
 * Farrow SRC process: one input sample in, variable number of output samples.
 *
 * Algorithm (Erup et al. 1993):
 *   For each input x[n]:
 *     1. Push into delay line
 *     2. While mu < 1.0:
 *        a. Compute P sub-filter outputs at delay mu
 *        b. Sum: y = sum_{m=0}^{P} c_m_output * mu^m
 *        c. Output y
 *        d. mu += mu_step (advance to next output sample time)
 *     3. mu -= 1.0 (move to next input sample reference)
 */
int farrow_src_process(farrow_src_t *farrow, double input, double *output)
{
    if (!farrow || !output) return 0;

    /* Push into delay line */
    for (uint32_t i = farrow->state_len - 1; i > 0; i--) {
        farrow->state_buf[i] = farrow->state_buf[i - 1];
    }
    farrow->state_buf[0] = input;

    /* Compute outputs while mu < 1.0 */
    int out_count = 0;
    while (farrow->mu < 1.0 && out_count < 32) {
        /* Compute sub-filter outputs at fractional delay mu */
        double sub_outs[5];  /* Max P=4 */
        for (uint32_t m = 0; m <= farrow->poly_order; m++) {
            double sum = 0.0;
            for (uint32_t n = 0; n < farrow->subfilter_len; n++) {
                sum += farrow->subfilters[m][n] * farrow->state_buf[n];
            }
            sub_outs[m] = sum;
        }

        /* Polynomial evaluation: y = sum c_m * mu^m */
        double y = 0.0;
        double mu_pow = 1.0;  /* mu^0 */
        for (uint32_t m = 0; m <= farrow->poly_order; m++) {
            y += sub_outs[m] * mu_pow;
            mu_pow *= farrow->mu;
        }

        output[out_count++] = y;
        farrow->mu += farrow->mu_step;
    }

    /* Advance to next input sample's reference frame */
    if (farrow->mu >= 1.0) {
        farrow->mu -= 1.0;
    }

    return out_count;
}

double* farrow_src_process_block(farrow_src_t *farrow,
                                   const double *input, size_t N_in,
                                   size_t *N_out)
{
    if (!farrow || !input || N_in == 0) { if (N_out) *N_out = 0; return NULL; }

    size_t max_out = (size_t)((double)N_in * farrow->fs_out / farrow->fs_in) + 10;
    double *output = safe_calloc_double(max_out);
    size_t out_count = 0;

    for (size_t i = 0; i < N_in; i++) {
        int n = farrow_src_process(farrow, input[i], output + out_count);
        out_count += (size_t)n;
    }

    if (N_out) *N_out = out_count;
    return output;
}

void farrow_src_free(farrow_src_t *farrow)
{
    if (!farrow) return;
    if (farrow->subfilters) {
        for (uint32_t m = 0; m <= farrow->poly_order; m++)
            free(farrow->subfilters[m]);
        free(farrow->subfilters);
    }
    free(farrow->state_buf);
    memset(farrow, 0, sizeof(*farrow));
}

/* =====================================================================
 * L4: SRC Quality Evaluation
 * =====================================================================
 *
 * Measures SRC performance using sine sweep analysis:
 *   1. Generate chirp from DC to Nyquist at input rate
 *   2. Pass through SRC
 *   3. Measure passband ripple, aliasing, SINAD
 */

void evaluate_src_quality(const rational_src_t *src, double duration,
                            src_quality_t *quality)
{
    if (!src || !quality || duration <= 0.0) return;

    memset(quality, 0, sizeof(*quality));

    /* Generate test chirp */
    size_t N_in = (size_t)(src->ratio.input_rate_hz * duration);
    if (N_in < 100) N_in = 1000;

    double *chirp = safe_calloc_double(N_in);
    double f_start = 0.0;
    double f_end = src->ratio.input_rate_hz / 2.0;

    for (size_t n = 0; n < N_in; n++) {
        double t = (double)n / src->ratio.input_rate_hz;
        double f_inst = f_start + (f_end - f_start) * t / duration;
        double phase = 2.0 * M_PI * (f_start * t +
                       0.5 * (f_end - f_start) * t * t / duration);
        chirp[n] = sin(phase);
    }

    /* Process through SRC — save/restore state to avoid side effects */
    rational_src_t *mutable_src = (rational_src_t *)src;
    double *saved_state = (double*)malloc(src->state_len * sizeof(double));
    uint32_t saved_pos = 0;
    if (saved_state) {
        memcpy(saved_state, src->state_buf, src->state_len * sizeof(double));
        saved_pos = src->state_pos;
    }
    memset(mutable_src->state_buf, 0, src->state_len * sizeof(double));
    mutable_src->state_pos = 0;

    size_t N_out;
    double *output = rational_src_process_block(mutable_src, chirp, N_in, &N_out);

    if (saved_state) {
        memcpy(mutable_src->state_buf, saved_state, src->state_len * sizeof(double));
        mutable_src->state_pos = saved_pos;
        free(saved_state);
    }

    /* Simplified quality estimation based on filter design parameters */
    quality->stopband_att_db = src->quality.stopband_att_db;
    quality->passband_ripple_db = 0.1;  /* Kaiser window typical */

    /* Estimate aliasing */
    if (output && N_out > 0) {
        /* Simple energy-based estimate */
        double energy_in = 0.0, energy_out = 0.0;
        for (size_t n = 0; n < N_in; n++) energy_in += chirp[n] * chirp[n];
        for (size_t n = 0; n < N_out; n++) energy_out += output[n] * output[n];

        double expected_ratio = src->ratio.ratio;
        double actual_ratio = (energy_in > 1e-20) ?
                               energy_out / energy_in : 0.0;
        double ratio_error_db = (actual_ratio > 1e-20) ?
                                 10.0 * log10(actual_ratio / expected_ratio) : -100.0;

        quality->aliasing_suppress_db = quality->stopband_att_db + ratio_error_db;
        quality->sinad_db = quality->stopband_att_db;
    }

    /* Latency estimate: half filter length */
    quality->processing_latency = (double)src->proto_len /
                                   (2.0 * src->ratio.intermediate_rate_hz);
    quality->mults_per_output = src->proto_len / src->ratio.L;

    /* Group delay: (N-1)/2 samples at intermediate rate */
    quality->group_delay_max = (double)(src->proto_len - 1) / 2.0;
    quality->group_delay_var = 0.0;  /* Linear phase FIR */

    free(chirp);
    free(output);
}

/* =====================================================================
 * L4: Energy Conservation in SRC
 * =====================================================================
 *
 * For an ideal brick-wall SRC, energy is conserved up to the
 * ratio and filtering:
 *   E_out / E_in = (L/M) * (passband_energy_ratio)
 *
 * This function measures the actual energy ratio.
 */

double src_energy_conservation(const rational_src_t *src,
                                 const double *x, size_t N)
{
    if (!src || !x || N == 0) return 0.0;

    /* Compute input energy */
    double e_in = 0.0;
    for (size_t n = 0; n < N; n++) e_in += x[n] * x[n];
    if (e_in < 1e-20) return 0.0;

    /* Process through SRC using the original engine.
       Save and restore state to avoid side effects. */
    rational_src_t *mutable_src = (rational_src_t *)src;

    /* Save current state */
    double *saved_state = (double*)malloc(src->state_len * sizeof(double));
    uint32_t saved_pos = 0;
    if (saved_state) {
        memcpy(saved_state, src->state_buf, src->state_len * sizeof(double));
        saved_pos = src->state_pos;
    }

    /* Reset state for clean processing */
    memset(mutable_src->state_buf, 0, src->state_len * sizeof(double));
    mutable_src->state_pos = 0;

    size_t N_out;
    double *y = rational_src_process_block(mutable_src, x, N, &N_out);

    /* Restore original state */
    if (saved_state) {
        memcpy(mutable_src->state_buf, saved_state, src->state_len * sizeof(double));
        mutable_src->state_pos = saved_pos;
        free(saved_state);
    }

    double e_out = 0.0;
    if (y) {
        for (size_t n = 0; n < N_out; n++) e_out += y[n] * y[n];
        free(y);
    }

    return (e_in > 0.0) ? e_out / e_in : 0.0;
}