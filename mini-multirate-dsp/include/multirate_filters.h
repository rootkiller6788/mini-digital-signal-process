/**
 * @file    multirate_filters.h
 * @brief   Multirate Filter Design — L3 Polyphase + L5 CIC/Half-Band/Nyquist
 *
 * @details Specialized filter design for multirate DSP: polyphase FIR
 *          implementation, CIC decimation/interpolation filters, half-band
 *          filters, Nyquist filters, and efficient polyphase commutator
 *          structures.
 *
 * Knowledge Mapping:
 *   L3 - Mathematical Structures:
 *     - Polyphase interpolation via commutator model
 *     - Polyphase decimation via commutator model
 *     - Type-I vs Type-II polyphase decomposition duality
 *   L4 - Fundamental Laws:
 *     - Nyquist theorem applied to decimation (fs >= 2*M*B)
 *     - Perfect reconstruction condition for filter banks
 *   L5 - Algorithms:
 *     - CIC decimation filter (Hogenauer algorithm, no multipliers)
 *     - CIC interpolation filter
 *     - CIC compensation filter design
 *     - Half-band FIR filter design (window method)
 *     - Nth-band / Nyquist filter design
 *
 * Reference:
 *   - Hogenauer, E.B., "An Economical Class of Digital Filters for Decimation
 *     and Interpolation", IEEE Trans. ASSP, vol.29, no.2, pp.155-162, 1981.
 *   - Vaidyanathan, P.P., "Multirate Systems and Filter Banks", 1993, Ch.4.
 *   - Harris, F.J., "Multirate Signal Processing", 2nd ed., 2021, Ch.3-5.
 *   - Crochiere & Rabiner, "Multirate Digital Signal Processing", 1983.
 */

#ifndef MULTIRATE_FILTERS_H
#define MULTIRATE_FILTERS_H

#include "multirate_core.h"

/* ─── L5: CIC Decimation Filter ────────────────────────────────────────────── */

/**
 * @brief  Initialize CIC decimation filter state.
 *
 *         The CIC decimator consists of N integrator stages operating
 *         at the high input rate, followed by decimation by M, followed
 *         by N comb stages operating at the low output rate.
 *
 *         Integrator: y[n] = y[n-1] + x[n]
 *         Comb:       y[n] = x[n] - x[n - R*M]
 *
 *         Bit growth: B_out = B_in + N * log2(R*M)
 *         We use double precision to avoid overflow concerns.
 *
 * @param  config  CIC configuration
 * @return         Initialized CIC state
 *
 * Reference: Hogenauer (1981), §III
 */
cic_state_t  cic_decimator_init(const cic_config_t *config);

/**
 * @brief  Process one input sample through CIC decimator.
 *         Returns number of output samples produced (0 or 1).
 *         The decimation is embedded: output produced every M input samples.
 *
 * @param  state   CIC state
 * @param  input   Single input sample at full rate
 * @param  output  Output sample (valid only when return == 1)
 * @return         1 if output produced, 0 otherwise
 */
int  cic_decimator_process(cic_state_t *state, double input, double *output);

/**
 * @brief  Process a block through CIC decimation filter.
 *         Convenience function: processes N_in samples, stores N_out results.
 *
 * @param  state   CIC state
 * @param  input   Input samples (length N_in)
 * @param  N_in    Number of input samples
 * @param  output  Output buffer (must hold at least N_in/M samples)
 * @param  N_out   Output: number of output samples produced
 */
void  cic_decimator_process_block(cic_state_t *state,
                                   const double *input, size_t N_in,
                                   double *output, size_t *N_out);

/* ─── L5: CIC Interpolation Filter ────────────────────────────────────────── */

/**
 * @brief  Initialize CIC interpolation filter state.
 *
 *         The CIC interpolator reverses the order: N comb stages at
 *         the low input rate, interpolation by L (zero-insertion),
 *         then N integrator stages at the high output rate.
 *
 *         Note: Interpolation zero-insertion between comb and integrator
 *         means integrators run at the high rate L*fs_in.
 *
 * @param  config  CIC configuration (is_decimator=0)
 * @return         Initialized CIC state
 */
cic_state_t  cic_interpolator_init(const cic_config_t *config);

/**
 * @brief  Process one input sample through CIC interpolator.
 *         Returns number of output samples produced (=L).
 *
 * @param  state   CIC state
 * @param  input   Single input sample at low rate
 * @param  output  Output buffer (must hold L samples)
 * @return         Number of output samples (=L on success)
 */
int  cic_interpolator_process(cic_state_t *state, double input, double *output);

/**
 * @brief  Process a block through CIC interpolation filter.
 *
 * @param  state   CIC state
 * @param  input   Input samples at low rate (length N_in)
 * @param  N_in    Number of input samples
 * @param  output  Output buffer (must hold L * N_in samples)
 * @param  N_out   Output: number of output samples
 */
void  cic_interpolator_process_block(cic_state_t *state,
                                      const double *input, size_t N_in,
                                      double *output, size_t *N_out);

/* ─── L5: CIC Compensation Filter ──────────────────────────────────────────── */

/**
 * @brief  Design a CIC compensation FIR filter.
 *
 *         CIC filters have a droop in the passband: sinc^N response.
 *         A compensation filter with response ~ 1/sinc^N over the
 *         passband flattens the overall response.
 *
 *         Compensation response (for N stages):
 *           H_comp(f) = |N * sin(pi*f/M) / sin(pi*R*f)|^N
 *         approximated over passband as:
 *           H_comp(f) ≈ 1 / sinc(pi*R*f)^N for |f| < f_pass
 *
 *         The compensation filter operates at the decimated rate
 *         (after CIC decimation) or at the input rate (before CIC
 *         interpolation). This keeps the compensation filter short
 *         since it runs at the lower rate.
 *
 * @param  N_cic      CIC stages
 * @param  R          Differential delay
 * @param  M          Rate change factor
 * @param  f_pass     Normalized passband edge (at compensated rate)
 * @param  comp_len   Desired compensation filter length
 * @param  coeffs     Output coefficient array (caller allocates comp_len)
 *
 * Complexity: O(comp_len * freq_points) using frequency sampling design.
 */
void  cic_compensation_filter_design(uint32_t N_cic, uint32_t R, uint32_t M,
                                      double f_pass, uint32_t comp_len,
                                      double *coeffs);

/* ─── L5: Half-Band Filter Design ──────────────────────────────────────────── */

/**
 * @brief  Design a half-band lowpass FIR filter using the window method.
 *
 *         Half-band property:
 *           h[2k] = 0 for all k ≠ 0 (every other coefficient is zero)
 *           h[0] = 0.5
 *           H(e^{jw}) + H(e^{j(pi-w)}) = 1
 *
 *         The design procedure:
 *         1. Design a standard lowpass filter h_lp[n] with cutoff w_c = pi/2
 *         2. Set h[0] = 0.5
 *         3. Set all even-indexed coefficients h[2k] = 0 for k ≠ 0
 *         4. Keep odd-indexed coefficients from the lowpass prototype
 *
 *         The zero coefficients provide a 50% reduction in multiply-accumulate
 *         operations when used in decimation-by-2 or interpolation-by-2.
 *
 * @param  order   Filter order (must be odd: N mod 2 != 0)
 * @param  tw_norm Normalized transition width (e.g., 0.05 for 5%)
 * @param  astop   Stopband attenuation in dB (e.g., 60, 80, 100)
 * @return         Designed half-band filter (caller frees via halfband_filter_free)
 *
 * Complexity: O(N*log N) for window computation.
 */
halfband_filter_t  halfband_filter_design(uint32_t order, double tw_norm, double astop);

/**
 * @brief  Apply half-band decimation by 2 (exploits zero coefficients).
 *
 *         Direct: filter all N coefficients, decimate by 2 → N mults/output
 *         Half-band: skip zero coeffs → N/4 mults/output (75% saving)
 *
 * @param  hb      Half-band filter
 * @param  x       Input signal (length N_in)
 * @param  N_in    Input length
 * @param  out_len Output: number of output samples
 * @return         Decimated signal (caller frees)
 */
double*  halfband_decimate_by2(const halfband_filter_t *hb,
                                const double *x, size_t N_in,
                                size_t *out_len);

/**
 * @brief  Apply half-band interpolation by 2.
 *
 * @param  hb      Half-band filter
 * @param  x       Input signal (length N_in)
 * @param  N_in    Input length
 * @param  out_len Output: number of output samples
 * @return         Interpolated signal
 */
double*  halfband_interpolate_by2(const halfband_filter_t *hb,
                                   const double *x, size_t N_in,
                                   size_t *out_len);

void  halfband_filter_free(halfband_filter_t *hb);

/* ─── L5: Nyquist (Nth-band) Filter ────────────────────────────────────────── */

/**
 * @brief  Design an Nth-band (Nyquist) FIR filter.
 *
 *         An Nth-band filter satisfies h[kN] = 0 for all k ≠ 0.
 *         For N > 2, less than 1/N of coefficients are non-zero.
 *
 *         Used for fractional decimation/interpolation.
 *         The half-band filter is the special case N = 2.
 *
 * @param  N       Nyquist factor (N >= 2)
 * @param  order   Filter order (must satisfy order mod N != 0)
 * @param  tw_norm Normalized transition width
 * @param  astop   Stopband attenuation in dB
 * @param  coeffs  Output coefficients (caller allocates order+1 doubles)
 *
 * Complexity: O(order * log(order)) for window + IDFT.
 */
void  nyquist_filter_design(uint32_t N, uint32_t order, double tw_norm,
                             double astop, double *coeffs);

/* ─── L5: Polyphase Commutator Model ───────────────────────────────────────── */

/**
 * @brief  Compute the M-path polyphase commutator output for decimation.
 *
 *         The commutator model rotates through the M polyphase filter
 *         branches, computing one output per M inputs:
 *
 *         For input sample index n, route to branch k = n mod M.
 *         When a full round completes, sum the M branch outputs
 *         for one decimated output sample.
 *
 *         This is mathematically equivalent to:
 *           y[m] = sum_{k=0}^{M-1} sum_{n} e_k[n] * x[m*M - n*M - k]
 *
 * @param  poly    M-branch polyphase decomposition
 * @param  x       Input signal
 * @param  N_in    Input length
 * @param  out_len Output: number of output samples
 * @return         Decimated+filtered signal (caller frees)
 *
 * Complexity: O(N_in * branch_len) multiplications per output = O(branch_len).
 */
double*  polyphase_commutator_decimate(const polyphase_decomp_t *poly,
                                        const double *x, size_t N_in,
                                        size_t *out_len);

/**
 * @brief  Compute M-path polyphase commutator for interpolation.
 *
 *         For each input sample, compute M outputs by cycling through
 *         M polyphase branches (commutator rotating at output rate).
 *
 * @param  poly    M-branch polyphase decomposition
 * @param  x       Input signal at low rate
 * @param  N_in    Input length
 * @param  M       Interpolation factor
 * @param  out_len Output: number of output samples (M * N_in approx)
 * @return         Interpolated+filtered signal
 */
double*  polyphase_commutator_interpolate(const polyphase_decomp_t *poly,
                                           const double *x, size_t N_in,
                                           uint32_t M, size_t *out_len);

/* ─── L3: Polyphase vs Direct Equivalence ─────────────────────────────────── */

/**
 * @brief  Verify that polyphase decimation produces identical results
 *         to direct filter+decimate. Returns max absolute difference.
 *
 * @param  h       Original filter coefficients
 * @param  N       Filter length
 * @param  M       Decimation factor
 * @param  x       Test signal
 * @param  N_sig   Test signal length
 * @return         Maximum absolute error between methods
 */
double  verify_polyphase_decim_equivalence(const double *h, uint32_t N,
                                            uint32_t M,
                                            const double *x, size_t N_sig);

/**
 * @brief  Verify polyphase vs direct interpolation equivalence.
 */
double  verify_polyphase_interp_equivalence(const double *h, uint32_t N,
                                              uint32_t L,
                                              const double *x, size_t N_sig);

/* ─── L3: FIR Convolution (used internally by all filters) ────────────────── */

/**
 * @brief  Generic FIR filter: y[n] = sum_{k=0}^{N-1} h[k] * x[n-k]
 *
 * @param  h       Filter coefficients (length N)
 * @param  N       Filter length
 * @param  x       Input signal (length N_in)
 * @param  N_in    Input length
 * @param  y       Output buffer (caller allocates N_in elements)
 *
 * Complexity: O(N * N_in). For long filters use FFT-based convolution.
 */
void  fir_conv_direct(const double *h, uint32_t N,
                       const double *x, size_t N_in, double *y);

/**
 * @brief  FIR filtering + decimation: filter then keep every M-th sample.
 *         y[n] = sum_{k=0}^{N-1} h[k] * x[n*M - k]
 *
 *         This is the naive reference implementation (O(N*N_in/M)).
 *         Use polyphase decimation for efficiency.
 *
 * @param  h       Filter coefficients
 * @param  N       Filter length
 * @param  M       Decimation factor
 * @param  x       Input signal
 * @param  N_in    Input length
 * @param  out_len Output: number of output samples
 * @return         Filtered and decimated signal (caller frees)
 */
double*  fir_decimate_direct(const double *h, uint32_t N, uint32_t M,
                              const double *x, size_t N_in, size_t *out_len);

/**
 * @brief  FIR filtering + interpolation: upsample by L then filter.
 *         y[n] = sum_{k=0}^{N-1} h[k] * x_up[n - k]
 *         where x_up[n] = x[n/L] if n mod L == 0, else 0.
 *
 *         This is the naive O(L * N * N_in) implementation.
 *         Use polyphase interpolation for efficiency.
 *
 * @param  h       Filter coefficients
 * @param  N       Filter length
 * @param  L       Interpolation factor
 * @param  x       Input signal
 * @param  N_in    Input length
 * @param  out_len Output: number of output samples
 * @return         Filtered and interpolated signal
 */
double*  fir_interpolate_direct(const double *h, uint32_t N, uint32_t L,
                                 const double *x, size_t N_in, size_t *out_len);

/* ─── Memory Management ───────────────────────────────────────────────────── */

void  cic_state_free(cic_state_t *state);
void  cic_config_init(cic_config_t *config, uint32_t N, uint32_t M,
                       uint32_t R, double fs_in, int is_decimator);

#endif /* MULTIRATE_FILTERS_H */