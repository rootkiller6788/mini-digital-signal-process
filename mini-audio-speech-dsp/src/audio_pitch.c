/**
 * @file audio_pitch.c
 * @brief Pitch (F0) detection: autocorrelation, YIN, AMDF, cepstral.
 * Reference: Rabiner (1977), De Cheveigne & Kawahara (YIN, 2002)
 * Knowledge: L5 (pitch detection algorithms), L6 (F0 estimation)
 */
#include "audio_pitch.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

pitch_config_t pitch_config_default(pitch_method_t method,
    uint32_t sample_rate, size_t frame_size) {
    pitch_config_t cfg;
    memset(&cfg, 0, sizeof(cfg));
    cfg.method = method;
    cfg.sample_rate = sample_rate;
    cfg.frame_size = frame_size;
    cfg.f0_min = 50.0;
    cfg.f0_max = 400.0;
    cfg.voicing_threshold = 0.3;
    cfg.yin_threshold = 0.1;
    return cfg;
}

int pitch_detect(const double *frame, size_t N, const pitch_config_t *cfg,
                 pitch_result_t *result) {
    if (!frame || !cfg || !result) return -1;
    switch (cfg->method) {
    case PITCH_METHOD_AUTOCORR:
        return pitch_autocorrelation(frame, N, cfg->sample_rate,
                                      cfg->f0_min, cfg->f0_max, result);
    case PITCH_METHOD_YIN:
        return pitch_yin(frame, N, cfg->sample_rate, cfg->f0_min,
                          cfg->f0_max, cfg->yin_threshold, result);
    case PITCH_METHOD_AMDF:
        return pitch_amdf(frame, N, cfg->sample_rate, cfg->f0_min,
                           cfg->f0_max, result);
    case PITCH_METHOD_CEPSTRAL:
        return pitch_cepstral(frame, N, cfg->sample_rate, cfg->f0_min,
                               cfg->f0_max, result);
    }
    return -1;
}

/* Autocorrelation pitch detection:
 * F0 = argmax_{tau} R[tau] for tau in [tau_min, tau_max]
 * where R[tau] = sum x[n]*x[n+tau] */
int pitch_autocorrelation(const double *frame, size_t N, uint32_t sample_rate,
                          double f0_min, double f0_max,
                          pitch_result_t *result) {
    if (!frame || !result || sample_rate == 0) return -1;

    size_t tau_min = (size_t)(sample_rate / f0_max);
    size_t tau_max = (size_t)(sample_rate / f0_min);
    if (tau_max >= N) tau_max = N - 1;
    if (tau_min < 1) tau_min = 1;
    if (tau_max <= tau_min) { result->f0_hz = 0.0; return 0; }

    double best_corr = -1e30;
    size_t best_tau = 0;

    for (size_t tau = tau_min; tau <= tau_max; tau++) {
        double corr = 0.0;
        for (size_t n = 0; n < N - tau; n++)
            corr += frame[n] * frame[n + tau];
        corr /= (double)(N - tau);
        if (corr > best_corr) { best_corr = corr; best_tau = tau; }
    }

    if (best_tau > 0 && best_corr > 0.0) {
        result->f0_hz = (double)sample_rate / (double)best_tau;
        result->is_voiced = (best_corr > 0.01) ? 1 : 0;
        result->confidence = best_corr;
    } else {
        result->f0_hz = 0.0;
        result->is_voiced = 0;
        result->confidence = 0.0;
    }
    return 0;
}

/* YIN algorithm (De Cheveigne & Kawahara, 2002):
 * d_t[tau] = sum_{j=1}^{W} (x[j] - x[j+tau])^2
 * Then cumulative mean normalized difference:
 * d'_t[tau] = 1 if tau=0, else d_t[tau] / ((1/tau)*sum_{j=1}^{tau} d_t[j])
 * F0 = first tau where d'_t[tau] < threshold */
int pitch_yin(const double *frame, size_t N, uint32_t sample_rate,
              double f0_min, double f0_max, double threshold,
              pitch_result_t *result) {
    if (!frame || !result || sample_rate == 0) return -1;

    size_t tau_max = (size_t)(sample_rate / f0_min);
    if (tau_max >= N / 2) tau_max = N / 2;
    if (tau_max < 2) { result->f0_hz = 0.0; return 0; }

    double *diff = (double*)calloc(tau_max + 1, sizeof(double));
    double *cmnd = (double*)calloc(tau_max + 1, sizeof(double));
    if (!diff || !cmnd) { free(diff); free(cmnd); return -1; }

    /* Step 1: Difference function */
    for (size_t tau = 0; tau <= tau_max; tau++) {
        double sum = 0.0;
        for (size_t j = 0; j < N - tau; j++) {
            double d = frame[j] - frame[j + tau];
            sum += d * d;
        }
        diff[tau] = sum;
    }

    /* Step 2: Cumulative mean normalized difference */
    cmnd[0] = 1.0;
    double running_sum = 0.0;
    for (size_t tau = 1; tau <= tau_max; tau++) {
        running_sum += diff[tau];
        cmnd[tau] = diff[tau] * (double)tau / (running_sum + 1e-10);
    }

    /* Step 3: Find first dip below threshold */
    size_t tau_min = (size_t)(sample_rate / f0_max);
    if (tau_min < 1) tau_min = 1;

    int found = 0;

    for (size_t tau = tau_min; tau < tau_max; tau++) {
        if (cmnd[tau] < threshold && cmnd[tau] < cmnd[tau-1] &&
            cmnd[tau] < cmnd[tau+1]) {
            /* Parabolic interpolation for sub-sample precision */
            double alpha = cmnd[tau-1];
            double beta = cmnd[tau];
            double gamma_val = cmnd[tau+1];
            double denom = alpha - 2.0*beta + gamma_val;
            double offset = (denom != 0.0) ? (alpha - gamma_val) / (2.0*denom) : 0.0;
            double tau_fine = (double)tau + offset;
            if (tau_fine > 0 && tau_fine > (double)tau_min) {
                result->f0_hz = (double)sample_rate / tau_fine;
                result->is_voiced = 1;
                result->confidence = 1.0 - beta;
                found = 1;
                break;
            }
        }
    }

    if (!found) {
        result->f0_hz = 0.0;
        result->is_voiced = 0;
        result->confidence = 0.0;
    }

    free(diff); free(cmnd);
    return 0;
}

/* AMDF (Average Magnitude Difference Function):
 * AMDF[tau] = (1/N) * sum |x[n] - x[n+tau]|
 * F0 = argmin AMDF[tau] for tau in range */
int pitch_amdf(const double *frame, size_t N, uint32_t sample_rate,
               double f0_min, double f0_max, pitch_result_t *result) {
    if (!frame || !result || sample_rate == 0) return -1;

    size_t tau_min = (size_t)(sample_rate / f0_max);
    size_t tau_max = (size_t)(sample_rate / f0_min);
    if (tau_max >= N) tau_max = N - 1;
    if (tau_min < 1) tau_min = 1;

    if (tau_max <= tau_min) { result->f0_hz = 0.0; return 0; }

    double best_amdf = 1e30;
    size_t best_tau = 0;

    for (size_t tau = tau_min; tau <= tau_max; tau++) {
        double amdf = 0.0;
        for (size_t n = 0; n < N - tau; n++)
            amdf += fabs(frame[n] - frame[n + tau]);
        amdf /= (double)(N - tau);
        if (amdf < best_amdf) { best_amdf = amdf; best_tau = tau; }
    }

    if (best_tau > 0) {
        result->f0_hz = (double)sample_rate / (double)best_tau;
        result->is_voiced = (best_amdf < 0.3) ? 1 : 0;
        result->confidence = 1.0 - best_amdf;
    } else {
        result->f0_hz = 0.0; result->is_voiced = 0; result->confidence = 0.0;
    }
    return 0;
}

/* Cepstral pitch detection:
 * Cepstrum = IFFT(log(|FFT(x)|))
 * F0 = peak in cepstrum at expected quefrency range */
int pitch_cepstral(const double *frame, size_t N, uint32_t sample_rate,
                   double f0_min, double f0_max, pitch_result_t *result) {
    if (!frame || !result || N < 64 || sample_rate == 0) return -1;

    /* Simple approach: compute real cepstrum via FFT-Mag-Log-IFFT */
    size_t fft_n = 1;
    while (fft_n < N * 2) fft_n <<= 1;

    double *fft_buf = (double*)calloc(2 * fft_n, sizeof(double));
    if (!fft_buf) return -1;

    for (size_t i = 0; i < N; i++) fft_buf[2*i] = frame[i];

    /* FFT */
    size_t j = 0;
    for (size_t i = 1; i < fft_n; i++) {
        size_t bit = fft_n >> 1;
        while (j & bit) { j ^= bit; bit >>= 1; }
        j ^= bit;
        if (i < j) {
            double tr = fft_buf[2*i], ti = fft_buf[2*i+1];
            fft_buf[2*i] = fft_buf[2*j]; fft_buf[2*i+1] = fft_buf[2*j+1];
            fft_buf[2*j] = tr; fft_buf[2*j+1] = ti;
        }
    }
    for (size_t len = 2; len <= fft_n; len <<= 1) {
        double ang = 2.0 * M_PI / len;
        double wr = cos(ang), wi = sin(ang);
        for (size_t i = 0; i < fft_n; i += len) {
            double w_r = 1.0, w_i = 0.0;
            for (size_t k = 0; k < len/2; k++) {
                size_t ev = i+k, od = ev+len/2;
                double u_r = fft_buf[2*ev], u_i = fft_buf[2*ev+1];
                double v_r = fft_buf[2*od]*w_r - fft_buf[2*od+1]*w_i;
                double v_i = fft_buf[2*od]*w_i + fft_buf[2*od+1]*w_r;
                fft_buf[2*ev] = u_r+v_r; fft_buf[2*ev+1] = u_i+v_i;
                fft_buf[2*od] = u_r-v_r; fft_buf[2*od+1] = u_i-v_i;
                double tmp = w_r*wr - w_i*wi;
                w_i = w_r*wi + w_i*wr; w_r = tmp;
            }
        }
    }

    /* Log magnitude */
    for (size_t k = 0; k < fft_n/2+1; k++) {
        double mag = sqrt(fft_buf[2*k]*fft_buf[2*k] + fft_buf[2*k+1]*fft_buf[2*k+1]);
        double phase = atan2(fft_buf[2*k+1], fft_buf[2*k]);
        fft_buf[2*k] = log(mag + 1e-10);
        fft_buf[2*k+1] = phase;
    }
    /* Conjugate symmetry */
    for (size_t k = 1; k < fft_n/2; k++) {
        fft_buf[2*(fft_n-k)] = fft_buf[2*k];
        fft_buf[2*(fft_n-k)+1] = -fft_buf[2*k+1];
    }

    /* IFFT */
    for (size_t i = 1; i < fft_n; i++) {
        size_t bit = fft_n >> 1;
        while (j & bit) { j ^= bit; bit >>= 1; }
        j ^= bit;
        if (i < j) {
            double tr = fft_buf[2*i], ti = fft_buf[2*i+1];
            fft_buf[2*i] = fft_buf[2*j]; fft_buf[2*i+1] = fft_buf[2*j+1];
            fft_buf[2*j] = tr; fft_buf[2*j+1] = ti;
        }
    }
    for (size_t len = 2; len <= fft_n; len <<= 1) {
        double ang = -2.0 * M_PI / len;
        double wr = cos(ang), wi = sin(ang);
        for (size_t i = 0; i < fft_n; i += len) {
            double w_r = 1.0, w_i = 0.0;
            for (size_t k = 0; k < len/2; k++) {
                size_t ev = i+k, od = ev+len/2;
                double u_r = fft_buf[2*ev], u_i = fft_buf[2*ev+1];
                double v_r = fft_buf[2*od]*w_r - fft_buf[2*od+1]*w_i;
                double v_i = fft_buf[2*od]*w_i + fft_buf[2*od+1]*w_r;
                fft_buf[2*ev] = u_r+v_r; fft_buf[2*ev+1] = u_i+v_i;
                fft_buf[2*od] = u_r-v_r; fft_buf[2*od+1] = u_i-v_i;
                double tmp = w_r*wr - w_i*wi;
                w_i = w_r*wi + w_i*wr; w_r = tmp;
            }
        }
    }
    for (size_t i = 0; i < fft_n; i++) fft_buf[2*i] /= (double)fft_n;

    /* Find peak in quefrency range */
    size_t q_min = (size_t)(sample_rate / f0_max);
    size_t q_max = (size_t)(sample_rate / f0_min);
    if (q_max >= fft_n/2) q_max = fft_n/2 - 1;
    if (q_min < 1) q_min = 1;

    double best_cep = -1e30;
    size_t best_q = 0;
    for (size_t q = q_min; q <= q_max; q++) {
        double cep_val = fft_buf[2*q];
        if (cep_val > best_cep) { best_cep = cep_val; best_q = q; }
    }

    if (best_q > 0 && best_cep > 0.0) {
        result->f0_hz = (double)sample_rate / (double)best_q;
        result->is_voiced = 1;
        result->confidence = best_cep;
    } else {
        result->f0_hz = 0.0; result->is_voiced = 0; result->confidence = 0.0;
    }

    free(fft_buf);
    return 0;
}

double pitch_snr_estimation(const double *acf, size_t N, size_t lag) {
    if (!acf || lag >= N) return 0.0;
    double signal_power = acf[lag];
    double noise_power = (acf[0] - signal_power) / ((double)lag + 1e-10);
    if (noise_power <= 0.0) return 100.0;
    return 10.0 * log10(signal_power / noise_power);
}
