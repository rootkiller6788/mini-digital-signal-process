/**
 * @file audio_compand.c
 * @brief Dynamic range compression, expansion, and limiting.
 * Reference: Giannoulis et al., JAES 60(6), 2012.
 * Knowledge: L2 (dynamic range, crest factor), L5 (RMS compression, look-ahead limiting)
 */
#include "audio_compand.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* Compute attack/release smoothing coefficients from time constants */
static double time_constant_to_coeff(double time_ms, double sample_rate) {
    if (time_ms <= 0.0) return 1.0;
    return exp(-1.0 / (time_ms * sample_rate / 1000.0));
}

compressor_t* compressor_create(double threshold_db, double ratio,
    double attack_ms, double release_ms, uint32_t sample_rate) {
    compressor_t *comp = (compressor_t*)calloc(1, sizeof(*comp));
    if (!comp) return NULL;
    comp->threshold_db = threshold_db;
    comp->ratio = ratio;
    comp->attack_ms = attack_ms;
    comp->release_ms = release_ms;
    comp->knee_width_db = 6.0;
    comp->makeup_gain_db = 0.0;
    comp->sample_rate = sample_rate;
    return comp;
}

void compressor_free(compressor_t *comp) {
    if (comp) { free(comp->envelope); free(comp); }
}

/* Downward compression: above threshold, apply gain reduction.
 * For a hard knee:
 *   gain_reduction = (1 - 1/ratio) * (input_db - threshold_db) if input > threshold
 * For a soft knee (width W):
 *   transition region from (threshold - W/2) to (threshold + W/2) */
double compressor_gain_computer(double level_db, double threshold_db,
                                double ratio, double knee_db) {
    if (ratio <= 1.0) return 0.0;  /* No compression needed */

    double half_knee = knee_db / 2.0;
    if (level_db < threshold_db - half_knee) {
        return 0.0;  /* Below knee: no gain reduction */
    } else if (level_db > threshold_db + half_knee) {
        /* Above knee: full compression */
        return (1.0 - 1.0/ratio) * (level_db - threshold_db);
    } else {
        /* In knee: quadratic interpolation */
        double delta = level_db - (threshold_db - half_knee);
        double slope = (1.0 - 1.0/ratio);
        return slope * delta * delta / (2.0 * knee_db);
    }
}

void compressor_process(compressor_t *comp, double *signal, size_t N) {
    if (!comp || !signal || N == 0) return;

    double attack_coeff = time_constant_to_coeff(comp->attack_ms,
                                                  (double)comp->sample_rate);
    double release_coeff = time_constant_to_coeff(comp->release_ms,
                                                   (double)comp->sample_rate);
    double makeup_lin = pow(10.0, comp->makeup_gain_db / 20.0);

    if (!comp->envelope) {
        comp->envelope = (double*)calloc(N, sizeof(double));
        if (!comp->envelope) return;
    }

    /* Level detection: RMS-like with exponential smoothing */
    double env_state = 0.0;
    for (size_t i = 0; i < N; i++) {
        double abs_val = fabs(signal[i]);
        double coeff = (abs_val > env_state) ? attack_coeff : release_coeff;
        env_state = coeff * env_state + (1.0 - coeff) * abs_val;
        comp->envelope[i] = env_state;
    }

    /* Apply gain reduction */
    for (size_t i = 0; i < N; i++) {
        double level_db = 20.0 * log10(comp->envelope[i] + 1e-15);
        double gr_db = compressor_gain_computer(level_db, comp->threshold_db,
                                                 comp->ratio, comp->knee_width_db);
        double gain_lin = pow(10.0, -gr_db / 20.0) * makeup_lin;
        signal[i] *= gain_lin;
    }
}

/* Expander: opposite of compressor. Reduces gain below threshold.
 *   gain = (1 - 1/ratio) * (threshold_db - input_db) */
void expander_process(expander_t *exp, double *signal, size_t N) {
    if (!exp || !signal || N == 0) return;

    double attack_coeff = time_constant_to_coeff(exp->attack_ms,
                                                  (double)exp->sample_rate);
    double release_coeff = time_constant_to_coeff(exp->release_ms,
                                                   (double)exp->sample_rate);
    double env_state = 0.0;

    for (size_t i = 0; i < N; i++) {
        double abs_val = fabs(signal[i]);
        double coeff = (abs_val > env_state) ? attack_coeff : release_coeff;
        env_state = coeff * env_state + (1.0 - coeff) * abs_val;

        double level_db = 20.0 * log10(env_state + 1e-15);
        if (level_db < exp->threshold_db) {
            double gr_db = (1.0 - 1.0/exp->ratio) * (exp->threshold_db - level_db);
            signal[i] *= pow(10.0, -gr_db / 20.0);
        }
    }
}

/* Look-ahead brickwall limiter: prevents clipping by applying
 * instant gain reduction to keep peaks below ceiling. */
void limiter_process(limiter_t *lim, double *signal, size_t N) {
    if (!lim || !signal || N == 0) return;

    size_t lookahead_samples = (size_t)(lim->lookahead_ms * lim->sample_rate / 1000.0);
    if (lookahead_samples < 1) lookahead_samples = 1;

    double attack_coeff = time_constant_to_coeff(lim->attack_ms,
                                                  (double)lim->sample_rate);
    double release_coeff = time_constant_to_coeff(lim->release_ms,
                                                   (double)lim->sample_rate);
    double gain_reduction = 0.0;  /* in dB */

    for (size_t i = 0; i < N; i++) {
        /* Look ahead for peak within window */
        double peak = fabs(signal[i]);
        for (size_t j = 1; j <= lookahead_samples && i+j < N; j++) {
            double val = fabs(signal[i+j]);
            if (val > peak) peak = val;
        }

        double peak_db = 20.0 * log10(peak + 1e-15);
        double target_gr = 0.0;
        if (peak_db > lim->ceiling_db)
            target_gr = peak_db - lim->ceiling_db;

        /* Smooth gain reduction */
        double coeff = (target_gr > gain_reduction) ? attack_coeff : release_coeff;
        gain_reduction = coeff * gain_reduction + (1.0 - coeff) * target_gr;

        signal[i] *= pow(10.0, -gain_reduction / 20.0);
    }
}

double envelope_rms(const double *signal, size_t N, double attack_coeff,
                    double release_coeff, double *state) {
    if (!signal || N == 0) return 0.0;
    double local_state = 0.0;
    double *st = state ? state : &local_state;

    for (size_t i = 0; i < N; i++) {
        double sq = signal[i] * signal[i];
        double coeff = (sq > *st) ? attack_coeff : release_coeff;
        *st = coeff * (*st) + (1.0 - coeff) * sq;
    }
    return sqrt(*st);
}

double envelope_peak(const double *signal, size_t N, double attack_coeff,
                     double release_coeff, double *state) {
    if (!signal || N == 0) return 0.0;
    double local_state = 0.0;
    double *st = state ? state : &local_state;

    for (size_t i = 0; i < N; i++) {
        double abs_val = fabs(signal[i]);
        double coeff = (abs_val > *st) ? attack_coeff : release_coeff;
        *st = coeff * (*st) + (1.0 - coeff) * abs_val;
    }
    return *st;
}
