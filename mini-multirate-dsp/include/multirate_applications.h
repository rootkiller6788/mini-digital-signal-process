/**
 * @file    multirate_applications.h
 * @brief   Multirate DSP Applications — L7 Audio SRC, SDR, Delta-Sigma
 *
 * @details Real-world applications of multirate DSP techniques: audio
 *          sample rate conversion (44.1k↔48k), software-defined radio
 *          decimation chains, delta-sigma ADC decimation filtering,
 *          and subband speech processing.
 *
 * Knowledge Mapping:
 *   L7 - Applications:
 *     - Audio SRC: 44.1 kHz ↔ 48 kHz via 160/147 or 147/160 ratio
 *     - SDR decimation: 100 MHz → baseband via multistage CIC + FIR
 *     - Delta-sigma decimation: 1-bit OSR*fs → Nyquist-rate PCM
 *     - Subband speech: analysis/synthesis for coding/compression
 *
 * Reference:
 *   - Analog Devices, "ADC Basics", MT-022 Tutorial.
 *   - Texas Instruments, "Understanding CIC Compensation Filters", SPRABB5.
 *   - Harris, F.J., "Multirate Signal Processing", 2nd ed., 2021, Ch.10-12.
 */

#ifndef MULTIRATE_APPLICATIONS_H
#define MULTIRATE_APPLICATIONS_H

#include "multirate_core.h"
#include "multirate_filters.h"
#include "multirate_converter.h"
#include "multirate_filterbank.h"

/* ─── L7: Audio Sample Rate Conversion ─────────────────────────────────────── */

/**
 * @brief Audio sample rate converter configuration.
 *
 *        Common audio rates and conversion ratios:
 *          44.1 kHz → 48 kHz:  L=160, M=147  (ratio = 160/147 ≈ 1.0884)
 *          48 kHz → 44.1 kHz:  L=147, M=160  (ratio = 147/160 = 0.91875)
 *          44.1 kHz → 96 kHz:  L=320, M=147  (ratio = 320/147 ≈ 2.177)
 *          48 kHz → 96 kHz:   L=2, M=1       (simple 2x)
 *          88.2 kHz → 96 kHz: L=320, M=294   (reduce to 160/147)
 *
 *        For professional audio, target specifications:
 *          - Passband: 0-20 kHz (+-0.1 dB)
 *          - Stopband: > 100 dB attenuation
 */
typedef struct {
    double   input_rate_hz;
    double   output_rate_hz;
    uint32_t L;
    uint32_t M;
    rational_src_t *src_engine;
    double   passband_ripple_db;
    double   stopband_att_db;
} audio_src_t;

/**
 * @brief  Design a high-quality audio sample rate converter.
 *
 *         44.1k↔48k is the canonical audio conversion problem.
 *         The ratio 160/147 cannot be simplified by common factors
 *         (gcd(160,147)=1), requiring a full rational SRC.
 *
 *         The prototype filter needs:
 *         - Extremely flat passband for audio fidelity
 *         - Very high stopband attenuation (>100 dB) for inaudible aliasing
 *         - Linear phase for preserving waveform shape
 *         - Filter length N ~ 10^4 to 10^5 taps typical
 *
 * @param  L            Interpolation factor
 * @param  M            Decimation factor
 * @param  fs_in        Input sample rate (Hz)
 * @param  quality_db   Target stopband attenuation (typically 120 dB for pro audio)
 * @return              Audio SRC engine
 */
audio_src_t  audio_src_design(uint32_t L, uint32_t M, double fs_in,
                               double quality_db);

/**
 * @brief  Process an audio block through SRC.
 *
 * @param  audio   Audio SRC state
 * @param  input   Input samples
 * @param  N_in    Number of input samples
 * @param  output  Output samples (allocated internally)
 * @param  N_out   Output: number of output samples
 * @return         Output sample buffer (caller frees)
 */
double*  audio_src_process(audio_src_t *audio, const double *input,
                            size_t N_in, size_t *N_out);

void  audio_src_free(audio_src_t *audio);

/* ─── L7: SDR Decimation Chain ─────────────────────────────────────────────── */

/**
 * @brief Software-defined radio (SDR) decimation chain configuration.
 *
 *        Typical SDR receive path:
 *          RF → ADC (100 MSPS) → DDC → CIC decimation → compensation FIR
 *              → half-band decimation × N → channel filter → demodulator
 *
 *        Example: 100 MHz ADC → 100 kHz baseband (decimate by 1000)
 *
 *        Stage 1: CIC decimation by 50 (100M → 2M)
 *        Stage 2: CIC compensation FIR (runs at 2 MHz)
 *        Stage 3: Half-band decimate-by-2 (2M → 1M)
 *        Stage 4: Half-band decimate-by-2 (1M → 500k)
 *        Stage 5: Half-band decimate-by-2 (500k → 250k)
 *        Stage 6: Channel FIR + decimate by 2.5 (250k → 100k)
 *
 *        CIC handles the high-rate first stage efficiently (no multipliers).
 *        Subsequent half-band stages exploit zero coefficients.
 *        Final channel filter provides the sharp cutoff.
 */
typedef struct {
    double     adc_rate_hz;         /**< ADC sample rate (e.g., 100 MHz) */
    double     baseband_rate_hz;    /**< Desired output rate (e.g., 100 kHz) */
    double     channel_bw_hz;       /**< Channel bandwidth of interest */
    
    /* CIC first stage */
    uint32_t   cic_decim;
    cic_config_t cic_cfg;
    cic_state_t  cic_state;
    
    /* Compensation filter */
    uint32_t   comp_len;
    double    *comp_coeffs;
    double    *comp_state;
    
    /* Half-band stages */
    uint32_t   num_hb_stages;
    halfband_filter_t *hb_filters;
    double    **hb_states;
    
    /* Final channel filter */
    uint32_t   final_decim;
    double    *channel_filter;
    uint32_t   channel_filter_len;
    double    *channel_state;
    
    uint32_t   total_decimation;
} sdr_decimation_chain_t;

/**
 * @brief  Design a complete SDR decimation chain.
 *
 *         Automatically determines optimal stage partitioning:
 *         1. First stage: Max CIC decimation (limited by CIC droop tolerance)
 *         2. Middle stages: Half-band by 2 until rate is close to target
 *         3. Final stage: Channel filter with remaining decimation factor
 *
 * @param  adc_rate     ADC sample rate (Hz)
 * @param  bw           Channel bandwidth of interest (Hz)
 * @param  final_rate   Desired baseband sample rate (Hz)
 * @return              Configured SDR decimation chain
 *
 * Reference: Harris, F.J., "Multirate Signal Processing", 2021, Ch.10.
 */
sdr_decimation_chain_t  sdr_decimation_chain_design(double adc_rate,
                                                       double bw,
                                                       double final_rate);

/**
 * @brief  Process one ADC sample through the SDR chain.
 *         Returns number of baseband output samples produced.
 *
 * @param  chain   SDR decimation chain
 * @param  adc_sample   Single ADC sample at full rate
 * @param  output  Output buffer for baseband samples
 * @return         Number of baseband samples produced (0 or 1)
 */
int  sdr_chain_process(sdr_decimation_chain_t *chain, double adc_sample,
                        double *output);

void  sdr_decimation_chain_free(sdr_decimation_chain_t *chain);

/* ─── L7: Delta-Sigma Decimation ───────────────────────────────────────────── */

/**
 * @brief Delta-sigma ADC decimation filter.
 *
 *        A delta-sigma modulator produces a high-rate 1-bit stream at
 *        OSR * Nyquist rate. The decimation filter removes the shaped
 *        quantization noise and reduces the rate to Nyquist.
 *
 *        Typical OSR values: 64, 128, 256, 512.
 *
 *        The decimation filter chain typically uses:
 *        - sinc^K (CIC) filter for initial decimation
 *        - FIR compensation for sinc droop
 *        - Final half-band stages
 *
 *        This is a staple application in precision ADC design (e.g.,
 *        Texas Instruments ADS127L01, Analog Devices AD7768).
 */
typedef struct {
    uint32_t   osr;                 /**< Oversampling ratio */
    uint32_t   cic_order;           /**< CIC filter order (N) */
    uint32_t   cic_stages;          /**< CIC cascade stages */
    cic_state_t cic_state;
    uint32_t   remaining_decim;     /**< Decimation factor after CIC */
    uint32_t   total_decim;         /**< Total decimation = OSR */
    double     input_rate_hz;       /**< Modulator rate */
    double     output_rate_hz;      /**< Nyquist output rate */
    double    *fir_state;           /**< FIR compensation state */
    double    *fir_coeffs;          /**< FIR compensation coefficients */
    uint32_t   fir_len;
} delta_sigma_decimator_t;

/**
 * @brief  Design a delta-sigma ADC decimation chain.
 *
 *         Design rules (from Analog Devices MT-022):
 *         - CIC order K+1 where K is the modulator order (2nd order → CIC^3)
 *         - Total decimation from modulator rate to Nyquist rate = OSR
 *         - CIC handles first 1/4 to 1/2 of decimation
 *         - FIR compensation + final half-band for remainder
 *
 * @param  modulator_rate   Delta-sigma modulator clock rate (Hz)
 * @param  nyquist_rate     Desired output Nyquist rate (Hz)
 * @param  modulator_order  Delta-sigma modulator order (1, 2, or 3)
 * @return                  Configured decimation chain
 */
delta_sigma_decimator_t  delta_sigma_decimator_design(double modulator_rate,
                                                        double nyquist_rate,
                                                        uint32_t modulator_order);

/**
 * @brief  Process one 1-bit sample through delta-sigma decimation filter.
 *
 * @param  dsd     Delta-sigma decimator state
 * @param  bit     Input bit (0.0 or 1.0, scaled to +/-1 range internally)
 * @param  output  Output Nyquist sample (valid when return is 1)
 * @return         1 if output produced, 0 otherwise
 */
int  delta_sigma_process_bit(delta_sigma_decimator_t *dsd,
                               double bit, double *output);

void  delta_sigma_decimator_free(delta_sigma_decimator_t *dsd);

/* ─── L7: Subband Speech Processing ────────────────────────────────────────── */

/**
 * @brief  Subband-based speech analysis for coding/compression.
 *
 *         Splits speech signal (0-4 kHz) into subbands using a
 *         tree-structured QMF bank. Each subband is encoded with
 *         fewer bits based on perceptual importance.
 *
 *         Typical subband allocation:
 *         Band 0 (0-500 Hz):   6 bits (voicing information)
 *         Band 1 (500-1000 Hz): 4 bits (first formant)
 *         Band 2 (1-2 kHz):    3 bits (second formant)
 *         Band 3 (2-4 kHz):    2 bits (fricatives)
 *
 *         This is the basis for ITU G.722 wideband speech coding.
 *
 * @param  fs           Sampling rate (typically 8000 Hz for narrowband, 16000 for WB)
 * @param  num_subbands Number of subbands (power of 2: 2, 4, 8, 16)
 * @param  x            Input speech signal
 * @param  N            Number of samples
 * @param  subbands     Output: subband signals matrix [num_subbands][N/num_subbands]
 * @param  sb_len       Output: length per subband
 */
void  subband_speech_analyze(double fs, uint32_t num_subbands,
                               const double *x, size_t N,
                               double **subbands, size_t *sb_len);

/**
 * @brief  Reconstruct speech from subband signals.
 *
 * @param  fs           Original sampling rate
 * @param  num_subbands Number of subbands
 * @param  subbands     Input subband signals
 * @param  sb_len       Length per subband
 * @param  y            Output reconstructed speech (caller allocs num_subbands*sb_len)
 * @param  out_len      Output: number of reconstructed samples
 */
void  subband_speech_synthesize(double fs, uint32_t num_subbands,
                                  double **subbands, size_t sb_len,
                                  double *y, size_t *out_len);

/**
 * @brief  Compute perceptual bit allocation for subband speech coder.
 *
 *         Based on Bark scale critical bands and speech formant structure.
 *         Returns the quantization SNR achievable with n_bits per sample.
 *
 * @param  num_subbands Number of subbands
 * @param  total_bits   Total bits available per frame
 * @param  bit_alloc    Output: bits allocated per subband (caller allocates num_subbands)
 *
 * Complexity: O(num_subbands).
 */
void  subband_bit_allocation(uint32_t num_subbands, uint32_t total_bits,
                               uint32_t *bit_alloc);

#endif /* MULTIRATE_APPLICATIONS_H */