/*
 * @file    coherence.h
 * @brief   Coherence, transfer function, and cross-spectral analysis API.
 *
 * Magnitude Squared Coherence: gamma^2_xy(f) = |P_xy(f)|^2 / (P_xx(f)*P_yy(f))
 * Transfer Function (H1 estimator): H(f) = P_xy(f) / P_xx(f)
 * Group Delay: tau_g(f) = -d(phase(H))/d(omega)
 *
 * Applications: system identification, brain connectivity (EEG/MEG),
 * structural health monitoring, causality analysis.
 *
 * Knowledge: L1(coherence/SNR), L3(cross-spectrum), L6(system ID)
 * References: Bendat & Piersol (2010) Random Data, 4th ed., Wiley.
 */
#ifndef COHERENCE_H
#define COHERENCE_H
#include "spectrum_types.h"

int sp_coherence(const sp_vector_t *x, const sp_vector_t *y, size_t seg_len,
                 sp_real_t overlap, sp_real_t *coherence, size_t nfft);
int sp_transfer_function(const sp_vector_t *x, const sp_vector_t *y,
                         size_t seg_len, sp_real_t overlap,
                         sp_complex_t *H, size_t nfft);
int sp_group_delay(const sp_complex_t *H, size_t nbins, sp_real_t *group_delay);
int sp_snr_from_coherence(const sp_real_t *coherence, size_t nbins,
                          sp_real_t *snr);
#endif
