/**
 * @file    multirate_filterbank.h
 * @brief   Filter Banks for Multirate DSP — L5 QMF + L6 Perfect Reconstruction
 *
 * @details Analysis/synthesis filter banks: two-channel quadrature mirror
 *          filter (QMF) banks, perfect reconstruction conditions, M-channel
 *          uniform filter banks, and DFT-modulated filter banks.
 *
 * Knowledge Mapping:
 *   L4 - Fundamental Laws:
 *     - Perfect reconstruction (PR) condition for 2-channel filter banks:
 *       H0(z)*F0(z) + H1(z)*F1(z) = c*z^{-D} (no aliasing + no distortion)
 *     - Power complementary condition: |H0(e^{jw})|^2 + |H1(e^{jw})|^2 = 1
 *   L5 - Algorithms:
 *     - QMF bank design (Johnston, 1980)
 *     - Conjugate quadrature filter (CQF) design
 *     - DFT filter bank (channelizer)
 *     - Tree-structured filter banks
 *   L6 - Canonical Problems:
 *     - Subband splitting and reconstruction
 *     - Critically sampled vs oversampled filter banks
 *     - M-band uniform filter banks
 *
 * Reference:
 *   - Vaidyanathan, P.P., "Multirate Systems and Filter Banks", 1993, Ch.5-7.
 *   - Vetterli, M. & Kovacevic, J., "Wavelets and Subband Coding", 1995, Ch.3-4.
 *   - Johnston, J.D., "A Filter Family Designed for Use in Quadrature Mirror
 *     Filter Banks", IEEE ICASSP, 1980.
 *   - Smith, M.J.T. & Barnwell, T.P., "Exact Reconstruction Techniques for
 *     Tree-Structured Subband Coders", IEEE Trans. ASSP, 1986.
 */

#ifndef MULTIRATE_FILTERBANK_H
#define MULTIRATE_FILTERBANK_H

#include "multirate_core.h"

/* ─── L4: Two-Channel Filter Bank ──────────────────────────────────────────── */

/**
 * @brief Two-channel analysis/synthesis filter bank.
 *
 *        Analysis (encoder):
 *          Input x[n] → H0(z) → (decimate 2) → v0[n]  (lowpass subband)
 *                       H1(z) → (decimate 2) → v1[n]  (highpass subband)
 *
 *        Synthesis (decoder):
 *          v0[n] → (interpolate 2) → F0(z) → +
 *          v1[n] → (interpolate 2) → F1(z) → + → y[n]
 *
 *        Perfect reconstruction requires:
 *          |H0(e^{jw})|^2 + |H0(e^{j(w+pi)})|^2 = 2  (power complementarity)
 *          F0(z) =  H1(-z)  (alternating sign)
 *          F1(z) = -H0(-z)  (alternating sign)
 */
typedef struct {
    /* Analysis filters */
    double    *h0;                /**< Lowpass analysis filter H0(z) */
    double    *h1;                /**< Highpass analysis filter H1(z) */
    uint32_t   filter_len;        /**< Length of analysis filters */
    
    /* Synthesis filters */
    double    *f0;                /**< Lowpass synthesis filter F0(z) */
    double    *f1;                /**< Highpass synthesis filter F1(z) */
    
    double     h0_passband;       /**< H0 passband edge (normalized) */
    double     h0_stopband;       /**< H0 stopband edge */
    
    /* State for streaming */
    double    *state_h0;          /**< Analysis H0 filter state buffer */
    double    *state_h1;          /**< Analysis H1 filter state buffer */
    double    *state_f0;          /**< Synthesis F0 filter state buffer */
    double    *state_f1;          /**< Synthesis F1 filter state buffer */
    uint32_t   state_size;
} two_channel_fb_t;

/**
 * @brief  Design a two-channel QMF bank using the Johnston (1980) method.
 *
 *         Design procedure:
 *         1. Design a lowpass prototype filter P(z) of length 2K
 *            with cutoff w_c = pi/2 using Kaiser/Parks-McClellan
 *         2. The analysis filters are:
 *              H0(z) = P(z)   (lowpass, cutoff pi/2)
 *              H1(z) = P(-z)  (highpass, modulator)
 *            equivalently: h1[n] = (-1)^n * h0[n]
 *         3. Synthesis filters for QMF:
 *              F0(z) =  H0(z)  (lowpass)
 *              F1(z) = -H1(z)  (highpass, with sign correction)
 *            Transfer function: T(z) = H0(z)^2 - H0(-z)^2
 *
 *         The aliasing cancels automatically for QMF.
 *         Amplitude distortion: |T(e^{jw})| = |H0(e^{jw})|^2 + |H0(e^{j(w+pi)})|^2
 *         For PR: |T(e^{jw})| = 1 for all w.
 *
 * @param  filter_len   Length of prototype (must be even for power symmetry)
 * @param  stopband_db  Stopband attenuation target (dB)
 * @return              Designed two-channel QMF bank
 */
two_channel_fb_t  qmf_bank_design(uint32_t filter_len, double stopband_db);

/**
 * @brief  Analysis stage: decompose input into two subbands.
 *
 *         v0[n] = (decimate 2){h0 * x}
 *         v1[n] = (decimate 2){h1 * x}
 *
 * @param  fb       Two-channel filter bank
 * @param  x        Input signal (length N)
 * @param  N        Input length
 * @param  v0       Output lowpass subband (caller allocates N/2)
 * @param  v1       Output highpass subband (caller allocates N/2)
 * @param  out_len  Output: number of samples per subband
 */
void  qmf_analysis(const two_channel_fb_t *fb,
                    const double *x, size_t N,
                    double *v0, double *v1, size_t *out_len);

/**
 * @brief  Synthesis stage: reconstruct signal from two subbands.
 *
 *         y[n] = f0 * (interpolate 2){v0} + f1 * (interpolate 2){v1}
 *
 * @param  fb       Two-channel filter bank
 * @param  v0       Lowpass subband (length len)
 * @param  v1       Highpass subband (length len)
 * @param  len      Length of each subband
 * @param  y        Output reconstructed signal (caller allocates 2*len + fb->filter_len)
 * @param  out_len  Output: length of reconstructed signal
 */
void  qmf_synthesis(const two_channel_fb_t *fb,
                     const double *v0, const double *v1, size_t len,
                     double *y, size_t *out_len);

/**
 * @brief  Verify perfect reconstruction quality.
 *         Returns the signal-to-reconstruction-error ratio in dB.
 *
 * @param  fb       Two-channel QMF bank
 * @param  x        Original signal
 * @param  N        Signal length
 * @return          Reconstruction SNR in dB (> 60 dB = good, > 100 dB = excellent)
 */
double  qmf_pr_quality(const two_channel_fb_t *fb, const double *x, size_t N);

void  two_channel_fb_free(two_channel_fb_t *fb);

/* ─── L5: Conjugate Quadrature Filter (CQF) ─────────────────────────────────── */

/**
 * @brief CQF (Smith-Barnwell) perfect reconstruction filter bank.
 *
 *        Unlike QMF, CQF achieves exact perfect reconstruction by
 *        designing a spectral factor of a half-band filter.
 *
 *        Design procedure (Smith & Barnwell, 1986):
 *         1. Design a zero-phase half-band filter F(z) with F(e^{j0}) = 1
 *         2. Add a small constant eps to ensure positivity: F'(e^{jw}) > 0
 *         3. Factor F'(z) = H0(z) * H0(z^{-1})  (spectral factorization)
 *         4. H1(z) = z^{-(N-1)} * H0(-z^{-1})
 *         5. F0(z) = z^{-(N-1)} * H0(z^{-1})
 *         6. F1(z) = H0(-z)
 *
 *        Result: T(z) = 0.5 * z^{-(N-1)}  (pure delay, no distortion)
 *
 * @param  filter_len   Desired filter length (even number)
 * @param  stopband_db  Stopband attenuation
 * @return              CQF filter bank with exact PR
 */
two_channel_fb_t  cqf_bank_design(uint32_t filter_len, double stopband_db);

/* ─── L5: M-Channel Uniform Filter Bank ────────────────────────────────────── */

/**
 * @brief M-channel uniform DFT-modulated filter bank (channelizer).
 *
 *        Splits input spectrum into M equal-width subbands using a
 *        lowpass prototype H0(z) modulated to M center frequencies:
 *
 *        H_k(z) = H0(z * W_M^k),  where W_M = e^{-j*2pi/M}
 *        h_k[n] = h0[n] * e^{j*2pi*k*n/M}
 *
 *        This is the DFT filter bank: analysis via DFT of polyphase
 *        outputs, synthesis via IDFT before polyphase interpolation.
 *
 *        Applications:
 *        - Channelizer in SDR (extract multiple narrowband channels)
 *        - FDM demultiplexing
 *        - Spectrum monitoring
 *        - MPEG audio filter bank (similar to polyphase + MDCT)
 */
typedef struct {
    uint32_t   M;                  /**< Number of channels (subbands) */
    uint32_t   prototype_len;      /**< Length of prototype filter */
    double    *prototype;          /**< Prototype lowpass filter coefficients */
    uint32_t   polyphase_len;      /**< Length of each polyphase branch */
    double    **analysis_poly;     /**< M analysis polyphase components */
    double    **synthesis_poly;    /**< M synthesis polyphase components */
    double    *state;              /**< State buffer for streaming */
    uint32_t   state_pos;
    double     fs;                 /**< Sampling rate */
} m_channel_fb_t;

/**
 * @brief  Design an M-channel uniform DFT filter bank.
 *
 *         Uses a Kaiser-windowed lowpass prototype with cutoff pi/M.
 *         Polyphase decomposition yields the efficient commutator
 *         implementation for the analysis bank.
 *
 * @param  M           Number of channels
 * @param  prototype_len Prototype filter length (must be multiple of M)
 * @param  stopband_db Stopband attenuation (dB)
 * @param  fs          Sampling rate (Hz)
 * @return             Designed M-channel filter bank
 *
 * Reference: Harris, F.J., "Multirate Signal Processing", 2021, Ch.7.
 */
m_channel_fb_t  m_channel_fb_design(uint32_t M, uint32_t prototype_len,
                                      double stopband_db, double fs);

/**
 * @brief  M-channel analysis: decompose input into M subbands.
 *
 * @param  fb       M-channel filter bank
 * @param  x        Input signal (length N)
 * @param  N        Input length
 * @param  output   Subband signals (M rows, each ceil(N/M) columns)
 *                  Caller allocates M x ceil(N/M) doubles
 * @param  out_len  Output: samples per subband
 */
void  m_channel_analysis(m_channel_fb_t *fb,
                          const double *x, size_t N,
                          double **output, size_t *out_len);

/**
 * @brief  M-channel synthesis: reconstruct signal from M subbands.
 *
 * @param  fb       M-channel filter bank
 * @param  input    M subband signals (each length len)
 * @param  len      Samples per subband
 * @param  y        Output reconstructed signal (caller allocates M*len elements)
 * @param  out_len  Output: length of reconstructed signal
 */
void  m_channel_synthesis(m_channel_fb_t *fb,
                           double **input, size_t len,
                           double *y, size_t *out_len);

void  m_channel_fb_free(m_channel_fb_t *fb);

/* ─── L5: Tree-Structured Filter Bank ──────────────────────────────────────── */

/**
 * @brief  Octave-band (dyadic) tree-structured filter bank.
 *
 *         Recursively splits the lowpass subband using a two-channel
 *         filter bank, producing an octave-band decomposition:
 *
 *         Level 0: [0, pi] (full band)
 *         Level 1: [0, pi/2] + [pi/2, pi]
 *         Level 2: [0, pi/4] + [pi/4, pi/2] + [pi/2, pi]
 *         Level 3: [0, pi/8] + [pi/8, pi/4] + [pi/4, pi/2] + [pi/2, pi]
 *
 *         This is the discrete wavelet transform (DWT) structure when
 *         the filter bank satisfies regularity conditions.
 *
 *         Bandwidth at level j: pi / 2^j for the lowest band.
 *
 * @param  fb          Two-channel filter bank for splitting
 * @param  x           Input signal (length N)
 * @param  N           Input length
 * @param  num_levels  Number of decomposition levels
 * @param  subbands    Output subband matrix: num_levels+1 rows, variable columns
 *                     subbands[0]: lowest frequency band
 *                     subbands[1..num_levels]: higher bands in order
 * @param  out_lens    Output: length of each subband
 */
void  tree_structured_decompose(const two_channel_fb_t *fb,
                                  const double *x, size_t N,
                                  uint32_t num_levels,
                                  double **subbands, size_t *out_lens);

/**
 * @brief  Reconstruct signal from octave-band decomposition.
 *
 * @param  fb          Two-channel filter bank
 * @param  subbands    Subband signals (num_levels+1 arrays)
 * @param  out_lens    Length of each subband
 * @param  num_levels  Number of levels
 * @param  y           Output reconstructed signal
 * @param  out_len     Output: length of reconstructed signal
 */
void  tree_structured_reconstruct(const two_channel_fb_t *fb,
                                    double **subbands, const size_t *out_lens,
                                    uint32_t num_levels,
                                    double *y, size_t *out_len);

#endif /* MULTIRATE_FILTERBANK_H */