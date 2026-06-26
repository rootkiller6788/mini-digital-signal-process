/*
 * @file    multitaper.h
 * @brief   Thomson multitaper spectrum estimation API.
 *
 * P_MT(f) = (1/K) sum |sum v_k[n]x[n]exp(-j2pifn)|^2
 * using Slepian sequences (DPSS) v_k[n].
 *
 * Knowledge: L1(DPSS), L5(multitaper), L8(advanced spectral analysis)
 * References: Thomson (1982) Proc. IEEE 70:1055-1096
 */
#ifndef MULTITAPER_H
#define MULTITAPER_H
#include "spectrum_types.h"

int sp_slepian_tapers(size_t N, sp_real_t NW, size_t K, sp_real_t **tapers);
int sp_multitaper_spectrum(const sp_vector_t *x, sp_real_t NW, size_t K,
                           size_t nfft, int adaptive, int use_log,
                           sp_psd_t *result);
#endif
