#ifndef HAAR_WAVELET_H
#define HAAR_WAVELET_H

#include "wavelet_common.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L2: Haar Wavelet Transform
 *
 * The Haar wavelet (Haar, 1910) is the simplest orthogonal wavelet.
 * It is discontinuous, resembling a step function.
 *
 * Scaling function phi(t) = 1 for t in [0,1), 0 otherwise
 * Wavelet function  psi(t) = 1 for t in [0,0.5), -1 for t in [0.5,1), 0 otherwise
 *
 * Filter coefficients:
 *   h = [1/sqrt(2), 1/sqrt(2)]     (low-pass / scaling)
 *   g = [1/sqrt(2), -1/sqrt(2)]    (high-pass / wavelet)
 *
 * Properties:
 * - 1 vanishing moment: integral(psi(t) dt) = 0
 * - Symmetric (odd symmetry about t=0.5)
 * - Compact support [0, 1]
 * - Orthogonal
 * ========================================================================= */

/**
 * @brief L2: Initialize Haar filter bank
 *
 * Sets up the standard Haar wavelet filters with
 * normalization 1/sqrt(2).
 */
int haar_filter_init(wavelet_filter_t *filter);

/**
 * @brief L2: Haar forward 1D DWT (single level)
 *
 * Decomposes input of length N (must be even) into:
 *   approximation: cA[k] = (x[2k] + x[2k+1]) / sqrt(2)
 *   detail:       cD[k] = (x[2k] - x[2k+1]) / sqrt(2)
 *
 * Reference: Haar (1910), Mallat (1989) §III-A
 * Complexity: O(N)
 */
void haar_forward_1d(const double *input, int length,
                     double *approx, double *detail);

/**
 * @brief L2: Haar inverse 1D DWT (single level)
 *
 * Reconstructs from approximation and detail:
 *   x[2k]   = (cA[k] + cD[k]) / sqrt(2)
 *   x[2k+1] = (cA[k] - cD[k]) / sqrt(2)
 *
 * Perfect reconstruction is guaranteed.
 * Complexity: O(N)
 */
void haar_inverse_1d(const double *approx, const double *detail,
                     int half_len, double *output);

/**
 * @brief L3: Haar multi-level DWT
 *
 * Recursively decomposes the approximation coefficients
 * up to the specified number of levels.
 *
 * Output layout: [cA_J | cD_J | cD_{J-1} | ... | cD_1]
 *
 * Reference: Mallat (1989), "A Theory for Multiresolution
 *   Signal Decomposition"
 * Complexity: O(N) per level
 */
int  haar_dwt_multilevel(const double *input, int length,
                         int levels, double *coeff, int *bookmark);

/**
 * @brief L3: Haar multi-level inverse DWT
 *
 * Reconstructs the signal from the wavelet coefficient array.
 * Complexity: O(N) per level
 */
int  haar_idwt_multilevel(const double *coeff, const int *bookmark,
                          int levels, int orig_len, double *output);

/**
 * @brief L2: 2D Haar wavelet transform (single level)
 *
 * Tensor product of 1D Haar transforms.
 * Returns 4 subbands: LL, LH, HL, HH.
 *
 * For image rows and cols both even.
 * Complexity: O(rows * cols)
 */
void haar_forward_2d(const double *image, int rows, int cols,
                     double *LL, double *LH, double *HL, double *HH);

/**
 * @brief L2: 2D Haar inverse wavelet transform (single level)
 */
void haar_inverse_2d(const double *LL, const double *LH,
                     const double *HL, const double *HH,
                     int rows, int cols, double *image);

/**
 * @brief L3: 2D Haar multi-level DWT
 *
 * Recursively decomposes the LL subband.
 * Complexity: O(rows * cols) total
 */
int  haar_dwt2d_multilevel(const double *image, int rows, int cols,
                           int levels, double *coeff);

/**
 * @brief L4: Verify perfect reconstruction for Haar
 *
 * Tests that forward + inverse = identity (within tolerance).
 * Returns max absolute error.
 */
double haar_verify_pr(const double *input, int length, double tolerance);

#ifdef __cplusplus
}
#endif

#endif /* HAAR_WAVELET_H */
