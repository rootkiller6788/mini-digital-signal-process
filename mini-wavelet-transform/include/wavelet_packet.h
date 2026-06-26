#ifndef WAVELET_PACKET_H
#define WAVELET_PACKET_H

#include "wavelet_common.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L5: Wavelet Packet Decomposition
 *
 * Wavelet packets (Coifman, Meyer & Wickerhauser, 1992) generalize
 * the DWT by decomposing BOTH approximation and detail coefficients
 * at each level, producing a full binary tree of 2^J subspaces.
 *
 * The standard DWT only decomposes approximations:
 *   V_0 -> V_1 + W_1 -> V_2 + W_2 + W_1 -> ...
 *
 * Wavelet packets also decompose details:
 *   V_0 -> V_1 + W_1 -> (V_{20}+W_{20}) + (V_{21}+W_{21}) -> ...
 *
 * Each node (j,p) in the tree corresponds to a subspace spanned by
 * 2^j translates of the packet function omega_{j,p,n}(t).
 *
 * Best basis selection (Coifman & Wickerhauser):
 * - Compute an additive cost function for each node
 * - Use dynamic programming: keep a node if its cost <= sum of children costs
 *
 * Common cost functions:
 * - Shannon entropy: -sum |c_i|^2 * log(|c_i|^2)
 * - Log energy: sum log(|c_i|^2)
 * - Threshold: count(|c_i| > threshold)
 *
 * Reference:
 * - Coifman, Meyer & Wickerhauser (1992), "Wavelet Analysis and Signal
 *   Processing", in "Wavelets and Their Applications", Jones & Bartlett
 * - Wickerhauser (1994), "Adapted Wavelet Analysis from Theory to Software"
 * - Mallat (2008), "A Wavelet Tour of Signal Processing", 3rd ed., §8
 * ========================================================================= */

/**
 * @brief L5: Initialize wavelet packet configuration
 *
 * @param config       Output config
 * @param filter       Wavelet filter bank
 * @param signal_len   Signal length (must be power of 2)
 * @param max_levels   Maximum decomposition depth
 * @param extension    Boundary extension
 * @return 0 on success, -1 on error
 */
int wp_config_init(wavelet_packet_config_t *config,
                   const wavelet_filter_t *filter,
                   int signal_len,
                   int max_levels,
                   wavelet_extension_t extension);

/**
 * @brief L5: Free wavelet packet configuration
 */
void wp_config_free(wavelet_packet_config_t *config);

/**
 * @brief L5: Full wavelet packet decomposition
 *
 * Computes the full binary tree of wavelet packet coefficients.
 * At level j, there are 2^j nodes, each with N / 2^j coefficients.
 *
 * Total coefficients across all nodes: N * (J + 1)
 *
 * Node indexing: position p (0 to 2^j-1) at level j (0 to J).
 *
 * @param config   Wavelet packet config
 * @param signal   Input signal [signal_len]
 * @return 0 on success, -1 on error
 *
 * Reference: Coifman & Wickerhauser (1992) Algorithm
 * Complexity: O(N * J * filter_order)
 */
int wp_full_decompose(wavelet_packet_config_t *config,
                      const double *signal);

/**
 * @brief L5: Get wavelet packet coefficients at node (j,p)
 *
 * @param config  Wavelet packet config
 * @param level   Level j (0 = root, J = leaves)
 * @param pos     Position p within level (0 to 2^j-1)
 * @param coeff   Output: pointer to coefficients
 * @param length  Output: number of coefficients at this node
 * @return 0 on success, -1 if node invalid
 */
int wp_get_node(const wavelet_packet_config_t *config,
                int level, int pos,
                double *coeff, int *length);

/**
 * @brief L5: Shannon entropy of a node
 *
 * M(c) = -sum |c_i|^2 * log(|c_i|^2)
 * (with 0*log(0) = 0 by convention)
 *
 * This is used as an additive cost function for
 * best basis selection.
 */
double wp_shannon_entropy(const double *coeff, int len);

/**
 * @brief L5: Threshold-based cost function
 *
 * Number of coefficients with magnitude > threshold
 */
double wp_threshold_cost(const double *coeff, int len, double thresh);

/**
 * @brief L5: Log-energy entropy
 *
 * M(c) = sum log(|c_i|^2)
 */
double wp_log_energy_cost(const double *coeff, int len);

/**
 * @brief L5: Best basis selection (Coifman-Wickerhauser algorithm)
 *
 * Uses dynamic programming to select the optimal basis
 * that minimizes the cost function.
 *
 * Algorithm (bottom-up):
 * 1. Mark all leaf nodes as best
 * 2. For each level from J-1 down to 0:
 *    If cost(parent) <= cost(left_child) + cost(right_child),
 *    mark parent as best; otherwise keep children as best.
 *
 * @param config      Wavelet packet config
 * @param cost_func   Cost function
 * @return 0 on success, -1 on error
 *
 * Reference: Coifman & Wickerhauser (1992) §3
 * Complexity: O(N * J)
 */
int wp_best_basis(wavelet_packet_config_t *config,
                  double (*cost_func)(const double*, int));

/**
 * @brief L5: Reconstruct signal from best basis
 *
 * Performs inverse transform using only the best basis
 * coefficients. Non-selected coefficients are zero.
 *
 * @param config  Wavelet packet config (with best basis selected)
 * @param signal  Output: reconstructed signal [config->signal_len]
 * @return 0 on success, -1 on error
 */
int wp_reconstruct(const wavelet_packet_config_t *config,
                   double *signal);

#ifdef __cplusplus
}
#endif

#endif /* WAVELET_PACKET_H */
