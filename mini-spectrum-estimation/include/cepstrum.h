/*
 * @file    cepstrum.h
 * @brief   Cepstral analysis API.
 *
 * Real cepstrum: c[n] = IDFT(ln|DFT(x[n])|)
 * Complex cepstrum: c_c[n] = IDFT(ln(DFT(x[n])))
 *
 * Applications: echo detection, deconvolution, speech analysis,
 * gearbox fault diagnosis, seismic signal processing.
 *
 * Knowledge: L3(DFT/IDFT), L5(cepstral analysis), L7(speech, fault diagnosis)
 * References: Oppenheim & Schafer (2004) From Frequency to Quefrency, IEEE.
 */
#ifndef CEPSTRUM_H
#define CEPSTRUM_H
#include "spectrum_types.h"

int sp_real_cepstrum(const sp_vector_t *x, sp_real_t *cepstrum, size_t nfft);
int sp_complex_cepstrum(const sp_vector_t *x, sp_complex_t *cepstrum, size_t nfft);
sp_complex_t sp_goertzel(const sp_vector_t *x, size_t k, size_t N);
char sp_dtmf_detect(const sp_vector_t *x, size_t N);
int sp_phase_vocoder_analysis(const sp_vector_t *x, size_t win_len, size_t hop_in,
                              sp_real_t **magnitude, sp_real_t **phase,
                              size_t *num_frames, size_t *nfft);
#endif
