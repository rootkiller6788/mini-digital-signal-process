/**
 * @file    multirate_converter.h
 * @brief   Sample Rate Converter Design — L4 Theorems + L5 Algorithms + L6 Problems
 *
 * @details Complete sample rate conversion engine: rational SRC design,
 *          multistage decimation/interpolation optimization, arbitrary-ratio
 *          SRC via Farrow structure, and performance evaluation.
 *
 * Knowledge Mapping:
 *   L4 - Fundamental Laws:
 *     - Nyquist-Shannon theorem applied to SRC: output rate must exceed
 *       2 * signal_bandwidth after conversion
 *     - Energy conservation through rate conversion
 *     - Multistage efficiency theorem (Crochiere-Rabiner optimality)
 *   L5 - Algorithms:
 *     - Rational SRC via polyphase (L/M conversion)
 *     - Multistage decimation stage optimization
 *     - Multistage interpolation stage optimization
 *     - Fractional delay via Farrow structure
 *     - Farrow-based arbitrary ratio SRC
 *   L6 - Canonical Problems:
 *     - 44.1 kHz to 48 kHz audio SRC (ratio 160/147)
 *     - ADC decimation chain (e.g., 100 MHz → 100 kHz)
 *     - Software-defined radio (SDR) decimation
 *
 * Reference:
 *   - Crochiere, R.E. & Rabiner, L.R., "Multirate Digital Signal Processing", 1983.
 *   - Farrow, C.W., "A Continuously Variable Digital Delay Element", IEEE ISCAS, 1988.
 *   - Erup, L., Gardner, F.M., Harris, R.A., "Interpolation in Digital Modems",
 *     IEEE Trans. Comm., 1993.
 */

#ifndef MULTIRATE_CONVERTER_H
#define MULTIRATE_CONVERTER_H

#include "multirate_core.h"
#include "multirate_filters.h"

/* ─── L5: Rational SRC Engine ──────────────────────────────────────────────── */

/**
 * @brief  Complete rational sample rate converter state.
 *
 *         Implements SRC by ratio L/M via the efficient polyphase
 *         structure. The design procedure:
 *
 *         1. Design prototype lowpass filter h[n] with:
 *              f_pass = min(1/(2L), 1/(2M)) * min(input_rate, output_rate)
 *            stopband attenuation matching system requirements
 *         2. Compute L polyphase sub-filters for interpolation
 *         3. Implement as polyphase interpolator followed by decimator
 *            with Noble identity optimization
 *
 *         Total complexity: O(N_proto * output_rate) mults per second
 *         vs O(N_proto * L * input_rate) for naive implementation.
 *         Savings factor: ~L (interpolation factor).
 */
typedef struct {
    src_ratio_t      ratio;
    polyphase_decomp_t poly_L;
    double           *proto_filter;
    uint32_t          proto_len;
    uint32_t          state_len;
    double           *state_buf;
    uint32_t          state_pos;
    src_quality_t     quality;
} rational_src_t;

/**
 * @brief  Design a rational sample rate converter L/M.
 *
 *         Designs the prototype filter, computes polyphase decomposition,
 *         and initializes the SRC engine.
 *
 * @param  L         Interpolation factor (numerator)
 * @param  M         Decimation factor (denominator)
 * @param  fs_in     Input sample rate (Hz)
 * @param  astop_db  Stopband attenuation requirement (dB)
 * @return           Initialized rational SRC engine
 *
 * Complexity: O(N_proto * log N_proto) for prototype design.
 */
rational_src_t  rational_src_design(uint32_t L, uint32_t M,
                                     double fs_in, double astop_db);

/**
 * @brief  Process one input sample through rational SRC.
 *         Returns number of output samples produced in this step.
 *
 * @param  src     Rational SRC state
 * @param  input   Single input sample
 * @param  output  Output buffer (caller provides max L elements)
 * @return         Number of output samples written to output[]
 */
int  rational_src_process(rational_src_t *src, double input, double *output);

/**
 * @brief  Process a block of samples through rational SRC.
 *
 * @param  src     Rational SRC state
 * @param  input   Input samples (length N_in)
 * @param  N_in    Number of input samples
 * @param  output  Output buffer (allocated internally)
 * @param  N_out   Output: number of output samples
 * @return         Output array (caller frees)
 */
double*  rational_src_process_block(rational_src_t *src,
                                     const double *input, size_t N_in,
                                     size_t *N_out);

/**
 * @brief  Flush SRC filter state, producing any remaining output samples.
 *
 * @param  src     Rational SRC state
 * @param  output  Output buffer (caller allocates max proto_len elements)
 * @param  N_out   Output: number of flush samples produced
 */
void  rational_src_flush(rational_src_t *src, double *output, size_t *N_out);

void  rational_src_free(rational_src_t *src);

/* ─── L5: Multistage Decimation Design ─────────────────────────────────────── */

/**
 * @brief  Design an optimal multistage decimation chain.
 *
 *         Given a total decimation factor M_total, this function
 *         decomposes it into optimal per-stage factors minimizing
 *         total multiplications per output sample (MPO) and total
 *         storage (TSR).
 *
 *         The optimization follows Crochiere & Rabiner (1983):
 *         - Factor M into primes: M = p1*p2*...*pK
 *         - Order stages by increasing prime factor for best efficiency
 *         - Design each stage's anti-aliasing filter
 *
 *         Algorithm:
 *         1. Factor M_total into prime factors
 *         2. Group factors into stages (typically 2-4 stages total)
 *         3. For each stage k with factor M_k:
 *            - Design FIR LPF with f_pass = f_signal / fs_k
 *            - f_stop = (fs_k / M_k - f_signal) / fs_k
 *            - Allocate filter length proportional to 1/transition_width
 *         4. Cascade stages: output of stage k → input of stage k+1
 *
 * @param  M_total      Total decimation factor
 * @param  fs_in        Input sample rate (Hz)
 * @param  f_signal     Signal bandwidth (Hz), must satisfy f_signal < fs_in/(2*M_total)
 * @param  astop_db     Stopband attenuation per stage (dB)
 * @return              Designed multistage decimator
 *
 * Reference: Crochiere & Rabiner (1983), Ch.5
 */
multistage_decimator_t  multistage_decimator_design(uint32_t M_total,
                                                      double fs_in,
                                                      double f_signal,
                                                      double astop_db);

/**
 * @brief  Execute multistage decimation on a block of input samples.
 *
 * @param  md       Designed multistage decimator
 * @param  input    Input samples at full rate
 * @param  N_in     Number of input samples
 * @param  output   Output buffer (caller allocates ceil(N_in / M_total) elements)
 * @param  N_out    Output: number of output samples
 */
void  multistage_decimator_execute(multistage_decimator_t *md,
                                    const double *input, size_t N_in,
                                    double *output, size_t *N_out);

/* ─── L5: Multistage Interpolation Design ──────────────────────────────────── */

/**
 * @brief  Design an optimal multistage interpolation chain.
 *
 *         Symmetric to multistage decimation but reversed:
 *         start with the smallest factor closest to the output.
 *
 * @param  L_total      Total interpolation factor
 * @param  fs_in        Input sample rate (Hz)
 * @param  f_signal     Signal bandwidth (Hz)
 * @param  astop_db     Stopband attenuation per stage (dB)
 * @return              Designed multistage interpolator
 */
multistage_interpolator_t  multistage_interpolator_design(uint32_t L_total,
                                                            double fs_in,
                                                            double f_signal,
                                                            double astop_db);

/**
 * @brief  Execute multistage interpolation on a block of input samples.
 *
 * @param  mi       Designed multistage interpolator
 * @param  input    Input samples at low rate
 * @param  N_in     Number of input samples
 * @param  output   Output buffer (caller allocates L_total * N_in elements)
 * @param  N_out    Output: number of output samples
 */
void  multistage_interpolator_execute(multistage_interpolator_t *mi,
                                       const double *input, size_t N_in,
                                       double *output, size_t *N_out);

/* ─── L8: Farrow Structure for Arbitrary Ratio SRC ─────────────────────────── */

/**
 * @brief  Farrow structure for fractional delay / arbitrary SRC.
 *
 *         The Farrow structure implements a variable fractional delay
 *         filter using a polynomial approximation:
 *
 *           h(n, mu) = sum_{m=0}^{P} c_m[n] * mu^m
 *
 *         where P is the polynomial order and mu in [0, 1) is the
 *         fractional delay. Each c_m is a fixed sub-filter.
 *
 *         For arbitrary-ratio SRC, the Farrow structure computes the
 *         correct fractional delay mu for each output sample relative
 *         to the input samples. No polyphase coefficient storage needed.
 *
 *         This is the basis for modern asynchronous SRC (ASRC).
 *
 * @note  Advanced topic (L8): Polynomial interpolation for continuous-time
 *        resampling. Replaces L polyphase branches with P+1 fixed filters
 *        evaluated at runtime for arbitrary mu.
 *
 * Reference:
 *   - Farrow, C.W., "A Continuously Variable Digital Delay Element", 1988.
 *   - Erup, L. et al., "Interpolation in Digital Modems", IEEE TCOM, 1993.
 */
typedef struct {
    uint32_t   poly_order;          /**< Polynomial order P (typically 3=cubic) */
    uint32_t   subfilter_len;       /**< Length of each sub-filter c_m[n] */
    double    **subfilters;         /**< P+1 fixed sub-filters [P+1][subfilter_len] */
    double     fs_in;               /**< Input sample rate */
    double     fs_out;              /**< Output sample rate */
    double     mu;                  /**< Current fractional interval */
    double     mu_step;             /**< mu increment per output sample = fs_in/fs_out */
    double    *state_buf;           /**< Input sample history (circular buffer) */
    uint32_t   state_len;
    uint32_t   state_pos;
} farrow_src_t;

/**
 * @brief  Design a Farrow-based arbitrary ratio SRC.
 *
 *         Uses Lagrange interpolation basis for the polynomial
 *         sub-filters. For order P, the sub-filters are derived from
 *         the Lagrange basis polynomials.
 *
 * @param  poly_order   Polynomial order P (2=quadratic, 3=cubic, 4=quartic)
 * @param  fs_in        Input sample rate (Hz)
 * @param  fs_out       Output sample rate (Hz)
 * @return              Initialized Farrow SRC engine
 *
 * Complexity: Design O(P^2 * L), runtime O(P * L) per output sample.
 */
farrow_src_t  farrow_src_design(uint32_t poly_order, double fs_in, double fs_out);

/**
 * @brief  Process one input sample through Farrow SRC.
 *
 * @param  farrow  Farrow SRC state
 * @param  input   Single input sample
 * @param  output  Output buffer (caller provides at least ceil(fs_out/fs_in)+1 doubles)
 * @return         Number of output samples produced
 */
int  farrow_src_process(farrow_src_t *farrow, double input, double *output);

/**
 * @brief  Process a block through Farrow SRC.
 *
 * @param  farrow  Farrow SRC state
 * @param  input   Input samples
 * @param  N_in    Number of input samples
 * @param  output  Output buffer (allocated internally)
 * @param  N_out   Output: number of output samples
 * @return         Output array (caller frees)
 */
double*  farrow_src_process_block(farrow_src_t *farrow,
                                   const double *input, size_t N_in,
                                   size_t *N_out);

void  farrow_src_free(farrow_src_t *farrow);

/* ─── L4: SRC Quality Evaluation ───────────────────────────────────────────── */

/**
 * @brief  Evaluate SRC quality by processing a sine sweep and measuring
 *         passband flatness, aliasing suppression, and SINAD.
 *
 *         Test procedure:
 *         1. Generate a chirp signal sweeping from DC to Nyquist
 *         2. Pass through the SRC
 *         3. Compute output spectrum
 *         4. Measure:
 *            - Passband: max deviation from flat response
 *            - Aliasing: max component above the expected passband
 *            - SINAD: signal to (noise + aliasing + distortion)
 *
 * @param  src       Rational SRC under test
 * @param  duration  Test signal duration in seconds
 * @param  quality   Output quality metrics
 *
 * Complexity: O(N_samples * log N_samples) for FFT-based analysis.
 */
void  evaluate_src_quality(const rational_src_t *src, double duration,
                            src_quality_t *quality);

/* ─── L4: Energy Conservation Check ────────────────────────────────────────── */

/**
 * @brief  Verify that SRC preserves signal energy (Parseval extended to SRC).
 *
 *         For ideal lowpass SRC, energy_ratio = (L/M) * (passband_energy_ratio).
 *         This function computes the actual energy ratio and compares
 *         with the theoretical value.
 *
 * @param  src       Rational SRC
 * @param  x         Input test signal
 * @param  N         Input length
 * @return           Energy ratio: output_energy / input_energy
 *                   0 indicates error
 */
double  src_energy_conservation(const rational_src_t *src,
                                 const double *x, size_t N);

#endif /* MULTIRATE_CONVERTER_H */