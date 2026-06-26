/**
 * @file audio_lpc.h
 * @brief Linear Predictive Coding for speech analysis.
 * Reference: Makhoul, Proc. IEEE 63(4), 1975.
 * Knowledge: L2 (source-filter model), L3 (LPC, autocorrelation method),
 *            L5 (Levinson-Durbin recursion)
 */
#ifndef AUDIO_LPC_H
#define AUDIO_LPC_H
#include <stddef.h>
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    double *coeffs;
    size_t order;
    double gain;
    double error;
    double *reflection_coeffs;
} lpc_result_t;

typedef struct {
    size_t order;
    int use_preemphasis;
    double preemph_coeff;
    size_t frame_size;
} lpc_config_t;

lpc_config_t lpc_config_create(size_t order, size_t frame_size);
lpc_result_t* lpc_result_alloc(size_t order);
void lpc_result_free(lpc_result_t *res);
int lpc_analyze_autocorr(const double *frame, size_t N, const lpc_config_t *cfg, lpc_result_t *result);
void lpc_preemphasis(double *signal, size_t N, double coeff);
void lpc_deemphasis(double *signal, size_t N, double coeff);
int lpc_synthesize(const lpc_result_t *lpc, double *residual, size_t N, double *output);
int lpc_compute_residual(const lpc_result_t *lpc, const double *frame, size_t N, double *residual);
int lpc_formants(const lpc_result_t *lpc, uint32_t sample_rate, double *formant_freqs, size_t max_formants, size_t *num_found);
double lpc_lsf_to_polynomial(const double *lsf, size_t order, double *poly);
int lpc_lsp_to_lpc(const double *lsp, size_t order, double *lpc_coeffs);

#ifdef __cplusplus
}
#endif
#endif
