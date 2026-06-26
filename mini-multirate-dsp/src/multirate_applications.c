/**
 * @file    multirate_applications.c
 * @brief   Multirate DSP Applications - L7 Audio SRC, SDR, Delta-Sigma, Subband Speech
 *
 * @details Real-world applications: audio sample rate conversion (44.1k<->48k),
 *          software-defined radio decimation chains, delta-sigma ADC decimation,
 *          and subband speech processing for coding/compression.
 *
 * Knowledge covered:
 *   L7: Audio SRC (44.1k<->48k via 160/147 ratio)
 *   L7: SDR decimation chain (CIC + compensation + half-band cascade)
 *   L7: Delta-sigma ADC decimation (CIC^3 + FIR compensation)
 *   L7: Subband speech analysis/synthesis (QMF tree + bit allocation)
 *
 * Reference:
 *   - Analog Devices, MT-022 "ADC Architectures III: Sigma-Delta ADC Basics".
 *   - Texas Instruments, SPRABB5 "Understanding CIC Compensation Filters".
 *   - Harris, F.J., "Multirate Signal Processing", 2nd ed., 2021, Ch.10-12.
 *   - ITU-T G.722, "7 kHz Audio-Coding Within 64 kbit/s".
 */

#include "multirate_applications.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

static void* safe_malloc(size_t sz) {
    void *p = malloc(sz);
    if (!p) { fprintf(stderr, "applications: malloc(%zu) failed\n", sz); abort(); }
    return p;
}
static double* safe_calloc_double(size_t n) {
    double *p = (double*)calloc(n, sizeof(double));
    if (!p) { fprintf(stderr, "applications: calloc(%zu) failed\n", n); abort(); }
    return p;
}

/* =====================================================================
 * L7: Audio Sample Rate Conversion (44.1k <-> 48k)
 * =====================================================================
 *
 * The classic audio SRC problem: convert between 44.1 kHz (CD) and
 * 48 kHz (professional audio / DAT / video).
 *
 * Ratio: 44100 / 48000 = 147 / 160
 *   L=160, M=147  for 44.1k -> 48k (upsample ratio ~1.088)
 *   L=147, M=160  for 48k -> 44.1k (downsample ratio ~0.919)
 *
 * Since gcd(147,160) = 1, this requires a full rational SRC with
 * a very long prototype filter (~10^4 taps for 120 dB quality).
 *
 * The prototype filter must:
 *   - Passband: 0-20 kHz (up to 0.4535 normalized at 44.1k input)
 *   - Stopband: > 100 dB attenuation (transparent audio quality)
 *   - Linear phase (FIR, symmetric coefficients)
 *
 * This is used in: DAC chips, audio interfaces, DAW software,
 * SRC libraries (libsamplerate / Secret Rabbit Code).
 */

audio_src_t audio_src_design(uint32_t L, uint32_t M, double fs_in,
                               double quality_db)
{
    audio_src_t audio;
    memset(&audio, 0, sizeof(audio));

    if (L == 0 || M == 0 || fs_in <= 0.0) return audio;

    audio.input_rate_hz = fs_in;
    audio.output_rate_hz = fs_in * (double)L / (double)M;
    audio.L = L;
    audio.M = M;

    extern rational_src_t rational_src_design(uint32_t L, uint32_t M,
                                               double fs_in, double astop_db);
    audio.src_engine = (rational_src_t*)safe_malloc(sizeof(rational_src_t));
    *audio.src_engine = rational_src_design(L, M, fs_in, quality_db);

    audio.passband_ripple_db = 0.1;
    audio.stopband_att_db = quality_db;

    return audio;
}

double* audio_src_process(audio_src_t *audio, const double *input,
                            size_t N_in, size_t *N_out)
{
    if (!audio || !audio->src_engine || !input || N_in == 0) {
        if (N_out) *N_out = 0;
        return NULL;
    }

    extern double* rational_src_process_block(rational_src_t *src,
                                               const double *input, size_t N_in,
                                               size_t *N_out);
    return rational_src_process_block(audio->src_engine, input, N_in, N_out);
}

void audio_src_free(audio_src_t *audio)
{
    if (!audio) return;
    if (audio->src_engine) {
        extern void rational_src_free(rational_src_t *src);
        rational_src_free(audio->src_engine);
        free(audio->src_engine);
    }
    memset(audio, 0, sizeof(*audio));
}

/* =====================================================================
 * L7: SDR Decimation Chain
 * =====================================================================
 *
 * Software-defined radio receive path:
 *   Antenna -> LNA -> Mixer -> ADC (100 MSPS) -> DDC -> Decimation -> Baseband
 *
 * Typical SDR decimation example: 100 MHz -> 100 kHz (decimate by 1000).
 *
 * Multi-stage approach for efficiency:
 *   Stage 1: CIC decimation by 50 (100M -> 2M)
 *            - No multipliers needed, very fast at high rate
 *            - Wide transition, significant droop
 *   Stage 2: CIC compensation FIR (runs at 2 MHz, ~30 taps)
 *            - Corrects sinc droop from CIC stage
 *   Stage 3: Half-band decimate by 2 (2M -> 1M)
 *   Stage 4: Half-band decimate by 2 (1M -> 500k)
 *   Stage 5: Half-band decimate by 2 (500k -> 250k)
 *   Stage 6: Channel filter + decimate by 2.5 (250k -> 100k)
 *
 * Reference: Harris, F.J. "Multirate Signal Processing", 2021, Ch.10.
 */

sdr_decimation_chain_t sdr_decimation_chain_design(double adc_rate,
                                                       double bw,
                                                       double final_rate)
{
    sdr_decimation_chain_t chain;
    memset(&chain, 0, sizeof(chain));

    if (adc_rate <= 0.0 || bw <= 0.0 || final_rate <= 0.0) return chain;
    if (final_rate >= adc_rate || bw * 2.0 > final_rate) return chain;

    chain.adc_rate_hz = adc_rate;
    chain.baseband_rate_hz = final_rate;
    chain.channel_bw_hz = bw;

    /* Determine total decimation */
    double ratio = adc_rate / final_rate;
    uint32_t total_decim = (uint32_t)(ratio + 0.5);
    chain.total_decimation = total_decim;

    /* Stage 1: CIC decimation */
    /* CIC should handle the first 1/4 to 1/3 of decimation */
    chain.cic_decim = total_decim / 4;
    if (chain.cic_decim < 2) chain.cic_decim = 2;
    if (chain.cic_decim > 64) chain.cic_decim = 64;

    /* CIC configuration: 4 stages, R=1 */
    chain.cic_cfg.N = 4;
    chain.cic_cfg.M = chain.cic_decim;
    chain.cic_cfg.R = 1;
    chain.cic_cfg.num_sections = 4;
    chain.cic_cfg.rate_change = (double)chain.cic_decim;
    chain.cic_cfg.input_rate_hz = adc_rate;
    chain.cic_cfg.output_rate_hz = adc_rate / (double)chain.cic_decim;
    chain.cic_cfg.is_decimator = 1;

    extern cic_state_t cic_decimator_init(const cic_config_t *config);
    chain.cic_state = cic_decimator_init(&chain.cic_cfg);

    /* Stage 2: CIC compensation FIR */
    double cic_rate = chain.cic_cfg.output_rate_hz;
    double f_pass_comp = bw / cic_rate;
    chain.comp_len = 31;
    if (chain.comp_len % 2 == 0) chain.comp_len++;
    chain.comp_coeffs = safe_calloc_double(chain.comp_len);

    extern void cic_compensation_filter_design(uint32_t N_cic, uint32_t R, uint32_t M,
                                                double f_pass, uint32_t comp_len,
                                                double *coeffs);
    cic_compensation_filter_design(chain.cic_cfg.N, chain.cic_cfg.R,
                                    chain.cic_cfg.M, f_pass_comp,
                                    chain.comp_len, chain.comp_coeffs);
    chain.comp_state = safe_calloc_double(chain.comp_len);

    /* Stages 3-5: Half-band decimate-by-2 stages */
    uint32_t remaining_decim = total_decim / chain.cic_decim;
    chain.num_hb_stages = 0;
    uint32_t temp_decim = remaining_decim;

    /* Count factors of 2 */
    while (temp_decim % 2 == 0 && chain.num_hb_stages < 5) {
        chain.num_hb_stages++;
        temp_decim /= 2;
    }

    chain.final_decim = temp_decim;

    /* Allocate half-band filters */
    if (chain.num_hb_stages > 0) {
        chain.hb_filters = (halfband_filter_t*)safe_malloc(
            chain.num_hb_stages * sizeof(halfband_filter_t));
        chain.hb_states = (double**)safe_malloc(
            chain.num_hb_stages * sizeof(double*));

        extern halfband_filter_t halfband_filter_design(uint32_t order,
                                                          double tw, double astop);
        for (uint32_t i = 0; i < chain.num_hb_stages; i++) {
            /* Progressively tighter as rate decreases */
            double tw = 0.05 + 0.02 * (double)i;
            chain.hb_filters[i] = halfband_filter_design(31, tw, 80.0);
            chain.hb_states[i] = safe_calloc_double(chain.hb_filters[i].num_coeffs);
        }
    }

    /* Final channel filter */
    if (chain.final_decim > 1) {
        chain.channel_filter_len = 63;
        if (chain.channel_filter_len % 2 == 0) chain.channel_filter_len++;
        chain.channel_filter = safe_calloc_double(chain.channel_filter_len);

        multirate_filter_spec_t spec;
        memset(&spec, 0, sizeof(spec));
        spec.f_pass_norm = bw / (cic_rate / (double)(1 << chain.num_hb_stages));
        spec.f_stop_norm = spec.f_pass_norm * 1.2;
        if (spec.f_stop_norm >= 0.5) spec.f_stop_norm = 0.49;
        spec.astop_db = 80.0;
        spec.apass_db = 0.1;

        extern void fir_lowpass_kaiser(const multirate_filter_spec_t *s,
                                        double *h, uint32_t N);
        fir_lowpass_kaiser(&spec, chain.channel_filter, chain.channel_filter_len);
        chain.channel_state = safe_calloc_double(chain.channel_filter_len);
    }

    return chain;
}

int sdr_chain_process(sdr_decimation_chain_t *chain, double adc_sample,
                        double *output)
{
    if (!chain || !output) return 0;

    /* Stage 1: CIC decimation */
    double cic_out;
    int has_cic = cic_decimator_process(&chain->cic_state, adc_sample, &cic_out);
    if (!has_cic) return 0;

    /* Stage 2: CIC compensation FIR */
    /* Shift comp state and filter */
    for (int i = chain->comp_len - 1; i > 0; i--)
        chain->comp_state[i] = chain->comp_state[i-1];
    chain->comp_state[0] = cic_out;

    double comp_out = 0.0;
    for (uint32_t i = 0; i < chain->comp_len; i++)
        comp_out += chain->comp_coeffs[i] * chain->comp_state[i];

    /* Stages 3-N: Half-band decimation cascade */
    double hb_out = comp_out;
    for (uint32_t s = 0; s < chain->num_hb_stages; s++) {
        /* Shift state for this HB filter */
        for (int i = chain->hb_filters[s].num_coeffs - 1; i > 0; i--)
            chain->hb_states[s][i] = chain->hb_states[s][i-1];
        chain->hb_states[s][0] = hb_out;

        /* HB decimate by 2: only produce output every other input */
        static int hb_counter[8] = {0};
        hb_counter[s]++;
        if (hb_counter[s] % 2 == 0) {
            double sum = 0.5 * chain->hb_states[s][0];
            for (uint32_t k = 1; k < chain->hb_filters[s].num_coeffs; k += 2)
                sum += chain->hb_filters[s].coeffs[k] * chain->hb_states[s][k];
            hb_out = sum;
        } else {
            return 0;
        }
    }

    /* Final channel filter */
    if (chain->final_decim > 1) {
        static int ch_counter = 0;
        for (int i = chain->channel_filter_len - 1; i > 0; i--)
            chain->channel_state[i] = chain->channel_state[i-1];
        chain->channel_state[0] = hb_out;
        ch_counter++;

        if (ch_counter % chain->final_decim == 0) {
            double sum = 0.0;
            for (uint32_t i = 0; i < chain->channel_filter_len; i++)
                sum += chain->channel_filter[i] * chain->channel_state[i];
            *output = sum;
            return 1;
        }
        return 0;
    }

    *output = hb_out;
    return 1;
}

void sdr_decimation_chain_free(sdr_decimation_chain_t *chain)
{
    if (!chain) return;
    extern void cic_state_free(cic_state_t *s);
    cic_state_free(&chain->cic_state);
    free(chain->comp_coeffs);
    free(chain->comp_state);
    if (chain->hb_filters) {
        extern void halfband_filter_free(halfband_filter_t *hb);
        for (uint32_t i = 0; i < chain->num_hb_stages; i++) {
            halfband_filter_free(&chain->hb_filters[i]);
            free(chain->hb_states[i]);
        }
        free(chain->hb_filters);
        free(chain->hb_states);
    }
    free(chain->channel_filter);
    free(chain->channel_state);
    memset(chain, 0, sizeof(*chain));
}

/* =====================================================================
 * L7: Delta-Sigma ADC Decimation
 * =====================================================================
 *
 * Delta-sigma ADCs use oversampling + noise shaping + digital decimation
 * to achieve high resolution from a 1-bit quantizer.
 *
 * Typical parameters:
 *   - Modulator clock: 6.144 MHz
 *   - Oversampling ratio (OSR): 128
 *   - Output Nyquist rate: 48 kHz
 *   - Modulator order: 2 (second-order noise shaping, 40 dB/decade)
 *
 * Decimation filter requirements:
 *   - CIC order: K+1 = 3 (for 2nd-order modulator)
 *   - Stopband attenuation: must suppress shaped quantization noise
 *   - Passband: flat to within 0.01 dB for hi-res audio
 *
 * The sinc^3 CIC filter zeros align with multiples of fs_out,
 * naturally notching out the quantization noise peaks.
 *
 * Reference: Analog Devices MT-022, TI ADS127L01 datasheet.
 */

delta_sigma_decimator_t delta_sigma_decimator_design(double modulator_rate,
                                                        double nyquist_rate,
                                                        uint32_t modulator_order)
{
    delta_sigma_decimator_t dsd;
    memset(&dsd, 0, sizeof(dsd));

    if (modulator_rate <= 0.0 || nyquist_rate <= 0.0) return dsd;
    if (nyquist_rate >= modulator_rate) return dsd;

    dsd.input_rate_hz = modulator_rate;
    dsd.output_rate_hz = nyquist_rate;
    dsd.osr = (uint32_t)(modulator_rate / nyquist_rate);
    dsd.total_decim = dsd.osr;
    dsd.cic_order = modulator_order + 1;  /* CIC order = modulator_order + 1 */
    dsd.cic_stages = dsd.cic_order;

    /* CIC first stage: decimate by osr/2 or osr */
    /* For high OSR, split decimation: CIC handles first 1/2 */
    uint32_t cic_decim = dsd.osr / 2;
    if (cic_decim < 2) cic_decim = dsd.osr;

    cic_config_t cic_cfg;
    memset(&cic_cfg, 0, sizeof(cic_cfg));
    cic_cfg.N = dsd.cic_stages;
    cic_cfg.M = cic_decim;
    cic_cfg.R = 1;
    cic_cfg.num_sections = dsd.cic_stages;
    cic_cfg.rate_change = (double)cic_decim;
    cic_cfg.input_rate_hz = modulator_rate;
    cic_cfg.output_rate_hz = modulator_rate / (double)cic_decim;
    cic_cfg.is_decimator = 1;

    extern cic_state_t cic_decimator_init(const cic_config_t *config);
    dsd.cic_state = cic_decimator_init(&cic_cfg);

    dsd.remaining_decim = dsd.total_decim / cic_decim;
    if (dsd.remaining_decim < 1) dsd.remaining_decim = 1;

    /* FIR compensation filter */
    dsd.fir_len = 31;
    if (dsd.fir_len % 2 == 0) dsd.fir_len++;
    dsd.fir_coeffs = safe_calloc_double(dsd.fir_len);
    dsd.fir_state = safe_calloc_double(dsd.fir_len);

    /* Design compensation for passband */
    double f_pass = nyquist_rate / dsd.cic_state.num_integrators;
    extern void cic_compensation_filter_design(uint32_t N_cic, uint32_t R,
                                                uint32_t M, double f_pass,
                                                uint32_t comp_len, double *coeffs);
    cic_compensation_filter_design(dsd.cic_stages, 1, cic_decim,
                                    f_pass, dsd.fir_len, dsd.fir_coeffs);

    return dsd;
}

/**
 * Process one 1-bit sample from delta-sigma modulator.
 *
 * The modulator output is typically +/- Vref, represented as +/- 1.0.
 * The CIC integrator accumulates, and every osr samples outputs one result.
 */
int delta_sigma_process_bit(delta_sigma_decimator_t *dsd,
                               double bit, double *output)
{
    if (!dsd || !output) return 0;

    /* Scale 1-bit to +/- 1 */
    double scaled = (bit > 0.5) ? 1.0 : -1.0;

    /* CIC decimation */
    double cic_out;
    int has_cic = cic_decimator_process(&dsd->cic_state, scaled, &cic_out);
    if (!has_cic) return 0;

    /* FIR compensation filter */
    for (int i = dsd->fir_len - 1; i > 0; i--)
        dsd->fir_state[i] = dsd->fir_state[i-1];
    dsd->fir_state[0] = cic_out;

    /* Remaining decimation if needed */
    static uint32_t fir_counter = 0;
    fir_counter++;
    if (fir_counter % dsd->remaining_decim == 0) {
        double sum = 0.0;
        for (uint32_t i = 0; i < dsd->fir_len; i++)
            sum += dsd->fir_coeffs[i] * dsd->fir_state[i];
        *output = sum;
        return 1;
    }

    return 0;
}

void delta_sigma_decimator_free(delta_sigma_decimator_t *dsd)
{
    if (!dsd) return;
    extern void cic_state_free(cic_state_t *s);
    cic_state_free(&dsd->cic_state);
    free(dsd->fir_coeffs);
    free(dsd->fir_state);
    memset(dsd, 0, sizeof(*dsd));
}

/* =====================================================================
 * L7: Subband Speech Processing
 * =====================================================================
 *
 * Subband coding splits speech into frequency bands, each encoded
 * with perceptual bit allocation.
 *
 * Typical 4-band allocation for 8 kHz narrowband speech:
 *   Band 0 (0-500 Hz):   5 bits - voicing, pitch (most important)
 *   Band 1 (500-1000 Hz): 4 bits - first formant
 *   Band 2 (1-2 kHz):    3 bits - second formant
 *   Band 3 (2-4 kHz):    2 bits - fricatives, noise-like (least important)
 *
 * Using QMF tree structure (2 levels for 4 bands).
 *
 * Reference: ITU-T G.722, Jayant & Noll "Digital Coding of Waveforms".
 */

void subband_speech_analyze(double fs, uint32_t num_subbands,
                               const double *x, size_t N,
                               double **subbands, size_t *sb_len)
{
    if (!x || !subbands || N == 0 || num_subbands < 2) {
        if (sb_len) *sb_len = 0;
        return;
    }

    /* Design QMF bank */
    extern two_channel_fb_t qmf_bank_design(uint32_t filter_len, double stopband_db);
    two_channel_fb_t fb = qmf_bank_design(64, 60.0);

    /* Number of tree levels: log2(num_subbands) */
    uint32_t levels = 0;
    uint32_t temp = num_subbands;
    while (temp > 1) { temp >>= 1; levels++; }

    if (levels == 0) levels = 1;

    /* Tree-structured decomposition */
    extern void tree_structured_decompose(const two_channel_fb_t *fb,
                                            const double *x, size_t N,
                                            uint32_t num_levels,
                                            double **subbands, size_t *out_lens);
    size_t *lens = (size_t*)safe_malloc((levels + 1) * sizeof(size_t));
    tree_structured_decompose(&fb, x, N, levels, subbands, lens);

    if (sb_len) *sb_len = lens[0];

    extern void two_channel_fb_free(two_channel_fb_t *fbp);
    two_channel_fb_free(&fb);
    free(lens);
}

void subband_speech_synthesize(double fs, uint32_t num_subbands,
                                  double **subbands, size_t sb_len,
                                  double *y, size_t *out_len)
{
    if (!subbands || !y || sb_len == 0 || num_subbands < 2) {
        if (out_len) *out_len = 0;
        return;
    }

    extern two_channel_fb_t qmf_bank_design(uint32_t filter_len, double stopband_db);
    two_channel_fb_t fb = qmf_bank_design(64, 60.0);

    uint32_t levels = 0;
    uint32_t temp = num_subbands;
    while (temp > 1) { temp >>= 1; levels++; }
    if (levels == 0) levels = 1;

    extern void tree_structured_reconstruct(const two_channel_fb_t *fb,
                                              double **subbands, const size_t *out_lens,
                                              uint32_t num_levels,
                                              double *y, size_t *out_len);
    tree_structured_reconstruct(&fb, subbands, &sb_len, levels, y, out_len);

    extern void two_channel_fb_free(two_channel_fb_t *fbp);
    two_channel_fb_free(&fb);
}

/**
 * Compute perceptual bit allocation based on Bark scale.
 *
 * For subband speech coding, lower frequencies need more bits
 * due to higher perceptual importance (voicing, formants).
 *
 * Simplified allocation: bits proportional to 1/sqrt(band_index+1).
 */
void subband_bit_allocation(uint32_t num_subbands, uint32_t total_bits,
                               uint32_t *bit_alloc)
{
    if (!bit_alloc || num_subbands == 0) return;

    /* Weight by perceptual importance (Bark scale approximation) */
    double *weights = safe_calloc_double(num_subbands);
    double sum_weights = 0.0;

    for (uint32_t i = 0; i < num_subbands; i++) {
        /* Lower bands get higher weight */
        weights[i] = 1.0 / sqrt((double)(i + 1));
        sum_weights += weights[i];
    }

    /* Allocate bits proportionally (minimum 1 bit) */
    uint32_t allocated = 0;
    for (uint32_t i = 0; i < num_subbands; i++) {
        double frac = weights[i] / sum_weights;
        uint32_t bits = (uint32_t)(frac * (double)total_bits + 0.5);
        if (bits < 1) bits = 1;
        bit_alloc[i] = bits;
        allocated += bits;
    }

    /* Adjust to match total (distribute remainder to lowest bands) */
    if (allocated < total_bits) {
        uint32_t extra = total_bits - allocated;
        for (uint32_t i = 0; i < num_subbands && extra > 0; i++) {
            bit_alloc[i]++;
            extra--;
        }
    }

    free(weights);
}