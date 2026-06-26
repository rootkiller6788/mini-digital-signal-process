#ifndef WAVELET_COMPRESS_H
#define WAVELET_COMPRESS_H

#include "wavelet_common.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L6: Wavelet-based Signal Compression
 *
 * Wavelet compression exploits:
 * 1. Energy compaction: most energy in few large coefficients
 * 2. Sparsity: many near-zero coefficients after quantization
 * 3. Multiresolution: progressive transmission capability
 *
 * The basic compression pipeline:
 * 1. Forward DWT: sparse wavelet representation
 * 2. Quantization: uniform dead-zone quantization
 * 3. Entropy encoding: run-length encoding or EZW/SPIHT
 * 4. (Storage/Transmission)
 * 5. Entropy decoding
 * 6. Inverse quantization
 * 7. Inverse DWT: reconstruct signal
 *
 * Reference:
 * - Shapiro (1993), "Embedded Image Coding Using Zerotrees of
 *   Wavelet Coefficients", IEEE TSP 41:3445-3462
 * - Said & Pearlman (1996), "A New Fast and Efficient Image Codec
 *   Based on Set Partitioning in Hierarchical Trees", IEEE TCSVT 6:243-250
 * - JPEG2000: ISO/IEC 15444, based on wavelet + EBCOT
 * ========================================================================= */

/**
 * @brief L6: Initialize compression configuration
 */
int wcomp_config_init(wavelet_compress_config_t *config,
                      const wavelet_filter_t *filter,
                      wavelet_compress_type_t method,
                      int signal_len, int max_levels);

/**
 * @brief L6: Free compression configuration
 */
void wcomp_config_free(wavelet_compress_config_t *config);

/**
 * @brief L6: Uniform dead-zone quantizer
 *
 * For wavelet compression, a dead-zone quantizer is preferred
 * because it maps small coefficients to zero (increasing sparsity):
 *
 * Q(x) = 0                     if |x| < T
 *      = sgn(x) * floor(|x|/delta) * delta  otherwise
 *
 * @param coeff       Input coefficients
 * @param len         Number of coefficients
 * @param step        Quantization step size
 * @param dead_zone   Dead zone threshold (typically 2*step)
 * @param q_coeff     Output: quantized coefficients
 *
 * Reference: JPEG2000 §E.1.1.2
 */
void wcomp_uniform_deadzone(const double *coeff, int len,
                            double step, double dead_zone,
                            double *q_coeff);

/**
 * @brief L6: Inverse quantizer
 */
void wcomp_inverse_quantize(const double *q_coeff, int len,
                            double step, double *coeff);

/**
 * @brief L6: Run-length encoding of zero runs
 *
 * Wavelet coefficients often have long runs of zeros,
 * especially in the high-frequency subbands.
 * RLE encodes (value, run_length) pairs.
 *
 * @param coeff        Quantized coefficients
 * @param len          Number of coefficients
 * @param bitstream    Output: encoded bytes
 * @param bitstream_len Output: bitstream length in bytes
 * @return 0 on success, -1 on error
 */
int wcomp_runlength_encode(const double *coeff, int len,
                           uint8_t *bitstream, int *bitstream_len);

/**
 * @brief L6: Run-length decoding
 */
int wcomp_runlength_decode(const uint8_t *bitstream, int bitstream_len,
                           double *coeff, int max_len);

/**
 * @brief L6: Embedded Zerotree Wavelet (EZW) encoding
 *
 * EZW exploits the self-similarity across wavelet scales:
 * if a coefficient at a coarse scale is insignificant relative
 * to a threshold, its children at finer scales are also likely
 * to be insignificant ("zerotree").
 *
 * Algorithm:
 * 1. Start with threshold T = 2^floor(log2(max|coeff|))
 * 2. Dominant pass: classify coefficients as:
 *    POS, NEG, IZ (isolated zero), ZTR (zerotree root)
 * 3. Subordinate pass: refine significant coefficients
 * 4. T = T / 2, repeat
 *
 * This produces an embedded bitstream: truncated versions
 * give progressively better reconstructions.
 *
 * @param config  Compression config
 * @return 0 on success, -1 on error
 *
 * Reference: Shapiro (1993) §III-V
 */
int wcomp_ezw_encode(wavelet_compress_config_t *config);

/**
 * @brief L6: EZW decoding
 */
int wcomp_ezw_decode(wavelet_compress_config_t *config);

/**
 * @brief L6: Simple threshold-based compression
 *
 * Threshold = quant_step
 * Retain: {i : |coeff[i]| > threshold}
 * Store: (index, value) pairs for retained coefficients
 *
 * This is the simplest wavelet compression method,
 * useful for benchmarking and educational purposes.
 */
int wcomp_threshold_encode(wavelet_compress_config_t *config);

/**
 * @brief L6: Decode threshold-compressed data
 */
int wcomp_threshold_decode(wavelet_compress_config_t *config);

/**
 * @brief L6: Complete compression pipeline
 *
 * Performs the full compression procedure:
 * 1. Forward DWT
 * 2. Quantization
 * 3. Encoding
 *
 * @param config       Compression config
 * @param input        Input signal
 * @param output       Output: reconstructed (decompressed) signal
 * @return 0 on success, -1 on error
 */
int wcomp_process(wavelet_compress_config_t *config,
                  const double *input, double *output);

/**
 * @brief L6: Compression ratio
 *
 * CR = original_size / compressed_size
 * where original_size = signal_len * sizeof(double)
 * and compressed_size = bitstream_len
 */
double wcomp_compression_ratio(int signal_len, int bitstream_len);

/**
 * @brief L6: Compute PSNR between original and decompressed
 *
 * PSNR = 10 * log10( max_signal^2 / MSE )
 * where max_signal = max(|original|)
 */
double wcomp_psnr(const double *original, const double *decompressed,
                  int len);

/**
 * @brief L8: Rate-distortion optimization
 *
 * Select quantization step to achieve target bitrate
 * while minimizing distortion (via Lagrange multiplier).
 *
 * min D + lambda * R
 *
 * where D = |x - x_hat|^2, R = bits
 *
 * @param config     Compression config
 * @param target_bpp Target bits per pixel/sample
 * @return optimal quant_step (caller should set config->quant_step)
 */
double wcomp_rate_distortion(wavelet_compress_config_t *config,
                             double target_bpp);

#ifdef __cplusplus
}
#endif

#endif /* WAVELET_COMPRESS_H */
