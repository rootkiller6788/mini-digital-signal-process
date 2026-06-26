/**
 * @file    multirate_core.h
 * @brief   Core Multirate DSP Definitions — L1 Definitions + L2 Concepts
 *
 * @details This header defines the fundamental data structures for multirate
 *          digital signal processing: decimation, interpolation, sample rate
 *          conversion, polyphase decomposition, and multistage processing.
 *
 * Knowledge Mapping:
 *   L1 - Definitions:
 *     - Decimation factor M (downsampling ratio)
 *     - Interpolation factor L (upsampling ratio)
 *     - Sample rate conversion ratio R = L/M
 *     - Polyphase components E_k(z)
 *     - CIC filter parameters (Hogenauer, 1981)
 *     - Half-band filter (symmetric, half zeros)
 *     - Multistage decimation / interpolation
 *   L2 - Core Concepts:
 *     - Aliasing in decimation (spectral folding)
 *     - Imaging in interpolation (spectral replicas)
 *     - Noble identities for efficient polyphase implementation
 *     - Equivalence of commutator model and polyphase decomposition
 *     - Computational efficiency of multistage vs single-stage
 *   L3 - Mathematical Structures:
 *     - Polyphase decomposition of H(z): H(z) = Sum z^{-k} E_k(z^M)
 *     - Noble identity type I: (down M){H(z)} = {H(z^M)}(down M)
 *     - Noble identity type II: (up L)H(z) = H(z^L)(up L)
 *     - z-transform analysis of rate-changing operations
 *
 * Reference:
 *   - Vaidyanathan, P.P., "Multirate Systems and Filter Banks", 1993.
 *   - Fliege, N.J., "Multirate Digital Signal Processing", Wiley, 1994.
 *   - Harris, F.J., "Multirate Signal Processing for Communication Systems", 2021.
 *   - Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed., Ch.4, 2010.
 */

#ifndef MULTIRATE_CORE_H
#define MULTIRATE_CORE_H

#include <stddef.h>
#include <stdint.h>
#include <math.h>
#include <complex.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifndef CMPLX
#define CMPLX(r, i) ((double complex)((double)(r) + I * (double)(i)))
#endif

typedef double multirate_sample_t;
typedef double complex multirate_complex_t;

/* ─── L1: Decimation Config ─────────────────────────────────────── */

/**
 * @brief Decimation (downsampling) by factor M.
 *        y[n] = x[n*M]
 *        Y(e^{jw}) = (1/M) * sum_{k=0}^{M-1} X(e^{j(w-2pi*k)/M})
 *        Requires anti-aliasing LPF with cutoff pi/M before downsampler.
 */
typedef struct {
    uint32_t M;
    double   anti_alias_cutoff;
    double   input_rate_hz;
    double   output_rate_hz;
} decimator_config_t;

/* ─── L1: Interpolation Config ───────────────────────────────────── */

/**
 * @brief Interpolation (upsampling) by factor L.
 *        Zero-insertion: y[n] = x[n/L] if n mod L == 0, else 0.
 *        Creates L-1 spectral images; anti-imaging LPF with cutoff pi/L follows.
 */
typedef struct {
    uint32_t L;
    double   anti_image_cutoff;
    double   input_rate_hz;
    double   output_rate_hz;
} interpolator_config_t;

/* ─── L1: Rational SRC Ratio ─────────────────────────────────────── */

/**
 * @brief Rational sample rate conversion R = L/M.
 *        Cascade: interpolate by L, filter, decimate by M.
 *        Combined filter cutoff = min(pi/L, pi/M).
 */
typedef struct {
    uint32_t L;
    uint32_t M;
    uint32_t gcd_LM;
    double   ratio;
    double   input_rate_hz;
    double   intermediate_rate_hz;
    double   output_rate_hz;
} src_ratio_t;

/* ─── L1: Polyphase Decomposition ─────────────────────────────────── */

/**
 * @brief Type-I polyphase decomposition: H(z) = sum_{k=0}^{M-1} z^{-k} E_k(z^M)
 *        For FIR h[n] of length N: e_k[n] = h[k + n*M]
 */
typedef struct {
    uint32_t   M;
    uint32_t   branch_len;
    uint32_t   original_len;
    double    **branches;
} polyphase_decomp_t;

/**
 * @brief Type-II polyphase: H(z) = sum_{k=0}^{M-1} z^{-(M-1-k)} R_k(z^M)
 *        R_k(z) = E_{M-1-k}(z)
 */
typedef struct {
    uint32_t   M;
    uint32_t   branch_len;
    uint32_t   original_len;
    double    **branches;
} polyphase_decomp_type2_t;

/* ─── L1: Multirate Filter Spec ──────────────────────────────────── */

typedef struct {
    double   f_pass_norm;
    double   f_stop_norm;
    double   delta_pass;
    double   delta_stop;
    double   astop_db;
    double   apass_db;
} multirate_filter_spec_t;

/* ─── L1: CIC Filter (Hogenauer 1981) ────────────────────────────── */

/**
 * @brief Cascaded Integrator-Comb (CIC) filter.
 *        H(z) = [(1 - z^{-RM}) / (1 - z^{-1})]^N
 *        No multipliers required — only adders and delays.
 *        Magnitude: |H(f)| = |sin(pi*R*M*f) / sin(pi*f)|^N
 */
typedef struct {
    uint32_t   N;
    uint32_t   M;
    uint32_t   R;
    uint32_t   num_sections;
    double     rate_change;
    double     input_rate_hz;
    double     output_rate_hz;
    int        is_decimator;
} cic_config_t;

typedef struct {
    uint32_t   num_integrators;
    uint32_t   num_combs;
    uint32_t   diff_delay;
    double    *integrator_state;
    double    *comb_state;
    uint32_t   comb_write_idx;
    int        is_decimator;
} cic_state_t;

/* ─── L1: Half-Band Filter ───────────────────────────────────────── */

/**
 * @brief Half-band filter: h[2k] = 0 for k != 0, h[0] = 0.5.
 *        H(e^{jw}) + H(e^{j(pi-w)}) = 1.
 *        Half the coefficients are zero — halved computation.
 *        Used in decimation/interpolation by 2.
 */
typedef struct {
    uint32_t   order;
    uint32_t   num_coeffs;
    double    *coeffs;
    double     transition_width;
    double     stopband_att_db;
} halfband_filter_t;

/* ─── L1: Multistage Chain ────────────────────────────────────────── */

/**
 * @brief Single stage in multistage decimation/interpolation.
 *        Decompose large M into M = M1*M2*...*MK for dramatic
 *        reduction in total filter length and computation.
 *        Total mults per output: sum N_k vs single-stage N.
 */
typedef struct {
    uint32_t   stage_index;
    uint32_t   decim_factor;
    uint32_t   filter_length;
    double    *filter_coeffs;
    double     input_rate_hz;
    double     output_rate_hz;
    double     f_pass_norm;
    double     f_stop_norm;
} multistage_stage_t;

typedef struct {
    uint32_t            num_stages;
    uint32_t            total_decim;
    multistage_stage_t *stages;
    double              input_rate_hz;
    double              output_rate_hz;
    uint64_t            total_mults_per_output;
} multistage_decimator_t;

typedef struct {
    uint32_t            num_stages;
    uint32_t            total_interp;
    multistage_stage_t *stages;
    double              input_rate_hz;
    double              output_rate_hz;
    uint64_t            total_mults_per_output;
} multistage_interpolator_t;

/* ─── L2: Subband Decomposition ──────────────────────────────────── */

typedef struct {
    uint32_t   M;
    uint32_t   subband_length;
    double    **subbands;
    double     rate_per_subband;
    double     original_rate;
} subband_signal_t;

/* ─── L1: SRC Quality Metrics ────────────────────────────────────── */

typedef struct {
    double   passband_ripple_db;
    double   stopband_att_db;
    double   aliasing_suppress_db;
    double   sinad_db;
    double   group_delay_max;
    double   group_delay_var;
    double   processing_latency;
    uint64_t mults_per_output;
} src_quality_t;

/* ─── L2: Signal Buffer ───────────────────────────────────────────── */

typedef struct {
    double  *data;
    uint64_t capacity;
    uint64_t length;
    uint64_t read_pos;
    uint64_t write_pos;
} signal_buffer_t;

/* ─── L3: Noble Identity Verification ────────────────────────────── */

/**
 * @brief Noble Identity verification result.
 *        Id I: (decimate M){H(z)} = H(z^M)(decimate M)
 *        Id II: (interpolate L){H(z)} = H(z^L)(interpolate L)
 */
typedef struct {
    uint32_t   rate_factor;
    double     time_err;
    double     freq_err;
    int        is_verified;
} noble_identity_result_t;

/* ─── Function Declarations ───────────────────────────────────────── */

/* Core decimation / interpolation */
double*  downsample_direct(const double *x, size_t N, uint32_t M, size_t *out_len);
double*  upsample_zero_insert(const double *x, size_t N, uint32_t L, size_t *out_len);
double*  upsample_zero_order_hold(const double *x, size_t N, uint32_t L, size_t *out_len);
double*  upsample_linear(const double *x, size_t N, uint32_t L, size_t *out_len);

/* SRC utilities */
src_ratio_t  src_ratio_init(uint32_t L, uint32_t M, double fs_in);
uint32_t  prime_factorize(uint32_t n, uint32_t *factors);
uint32_t  multistage_factors(uint32_t M, uint32_t *factors);

/* Polyphase operations */
polyphase_decomp_t  polyphase_decomp_create(const double *h, uint32_t N, uint32_t M);
double*  polyphase_decimate(const polyphase_decomp_t *poly,
                            const double *x, size_t N_in,
                            uint32_t M, size_t *out_len);
double*  polyphase_interpolate(const polyphase_decomp_t *poly,
                               const double *x, size_t N_in,
                               uint32_t L, size_t *out_len);
void  polyphase_decomp_free(polyphase_decomp_t *poly);

/* Noble identity verification */
noble_identity_result_t  noble_identity_verify_decim(const double *h, uint32_t N,
                                                       uint32_t M,
                                                       const double *x, size_t N_sig);
noble_identity_result_t  noble_identity_verify_interp(const double *h, uint32_t N,
                                                        uint32_t L,
                                                        const double *x, size_t N_sig);

/* Filter design utilities */
uint32_t  kaiser_filter_order_estimate(const multirate_filter_spec_t *spec);
void  fir_lowpass_kaiser(const multirate_filter_spec_t *spec, double *h, uint32_t N);

/* Memory management */
void  src_quality_free(src_quality_t *q);
void  signal_buffer_free(signal_buffer_t *buf);
void  subband_signal_free(subband_signal_t *sb);
void  multistage_decimator_free(multistage_decimator_t *md);
void  multistage_interpolator_free(multistage_interpolator_t *mi);

#endif /* MULTIRATE_CORE_H */