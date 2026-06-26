#ifndef AUDIO_CEPSTRUM_H
#define AUDIO_CEPSTRUM_H
#include <stddef.h>
#ifdef __cplusplus
extern "C" {
#endif
/** Cepstral analysis. Knowledge: L3 (cepstrum, homomorphic deconvolution), L5 (liftering) */
int cepstrum_real(const double *signal, size_t N, double *cepstrum, size_t num_cep);
int cepstrum_complex(const double *signal, size_t N, double *cepstrum, size_t num_cep);
int cepstrum_from_lpc(const double *lpc_coeffs, size_t order, double gain, double *lpcc, size_t num_cep);
void cepstrum_lifter(double *cepstrum, size_t N, size_t lifter_order);
int cepstrum_pitch_from_cepstrum(const double *cepstrum, size_t N, double *f0, double sample_rate);
double cepstral_distance(const double *c1, const double *c2, size_t N);
#ifdef __cplusplus
}
#endif
#endif
