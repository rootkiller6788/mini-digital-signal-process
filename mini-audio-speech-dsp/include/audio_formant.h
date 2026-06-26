#ifndef AUDIO_FORMANT_H
#define AUDIO_FORMANT_H
#include <stddef.h>
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif
/** Formant estimation from speech signals.
 *  Knowledge: L2 (formants, vocal tract), L5 (LPC root-finding, peak-picking) */
typedef struct { double *frequencies, *bandwidths, *amplitudes; size_t num_formants, max_formants; } formant_result_t;
formant_result_t* formant_result_alloc(size_t max_formants);
void formant_result_free(formant_result_t *res);
int formant_estimate_lpc(const double *lpc_coeffs, size_t order, uint32_t sample_rate, formant_result_t *res, size_t max_formants);
int formant_estimate_peak_picking(const double *spectrum, size_t N, uint32_t sample_rate, double f0, formant_result_t *res);
int formant_track(formant_result_t **frames, size_t num_frames, double max_delta_hz);
double formant_vowel_classify(const formant_result_t *f, char *vowel_label);
#ifdef __cplusplus
}
#endif
#endif
