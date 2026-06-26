#ifndef AUDIO_COMPAND_H
#define AUDIO_COMPAND_H
#include <stddef.h>
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif
/** Dynamic range compression/expansion. Knowledge: L2 (dynamic range), L5 (RMS compression, limiting) */
typedef struct { double threshold_db, ratio, attack_ms, release_ms, knee_width_db, makeup_gain_db; uint32_t sample_rate; double *envelope; } compressor_t;
typedef struct { double threshold_db, ratio, attack_ms, release_ms, knee_width_db; uint32_t sample_rate; } expander_t;
typedef struct { double ceiling_db, attack_ms, release_ms, lookahead_ms; uint32_t sample_rate; } limiter_t;
compressor_t* compressor_create(double threshold_db, double ratio, double attack_ms, double release_ms, uint32_t sample_rate);
void compressor_free(compressor_t *comp);
void compressor_process(compressor_t *comp, double *signal, size_t N);
void expander_process(expander_t *exp, double *signal, size_t N);
void limiter_process(limiter_t *lim, double *signal, size_t N);
double compressor_gain_computer(double level_db, double threshold_db, double ratio, double knee_db);
double envelope_rms(const double *signal, size_t N, double attack_coeff, double release_coeff, double *state);
double envelope_peak(const double *signal, size_t N, double attack_coeff, double release_coeff, double *state);
#ifdef __cplusplus
}
#endif
#endif
