/**
 * @file ex_spectrum_analyzer.c
 * @brief Example: Multi-tone spectrum analyzer using FFT
 *
 * Demonstrates: FFT-based spectral analysis with windowing.
 * Generates a signal with multiple sinusoidal components, adds noise,
 * computes the power spectrum, and identifies frequency peaks.
 *
 * This is a canonical L6 problem: "Identify unknown frequency components in
 * a noisy multi-tone signal using spectral analysis."
 *
 * Reference: Oppenheim & Schafer, Ch. 10 (Fourier Analysis of Signals Using
 * the Discrete Fourier Transform)
 */
#include "fft_core.h"
#include "fft_radix2.h"
#include "fft_spectrum.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void)
{
    printf("=== FFT Spectrum Analyzer Example ===\n\n");

    /* Parameters */
    const double sample_rate = 8000.0;
    const size_t N = 512;
    const size_t num_components = 4;

    /* Generate multi-tone test signal:
     * 400 Hz (strong), 1000 Hz (medium), 2300 Hz (weak), 3500 Hz (very weak)
     * Plus additive white Gaussian noise */
    double freqs[4] = {400.0, 1000.0, 2300.0, 3500.0};
    double amps[4]  = {1.0, 0.5, 0.15, 0.05};
    double signal[512];
    fft_signal_multitone(freqs, amps, NULL, 4, sample_rate, signal, N);
    fft_signal_add_awgn(signal, 0.02, N);

    printf("Test signal: %zu samples @ %.0f Hz sample rate\n", N, sample_rate);
    printf("Components: ");
    for (size_t i = 0; i < num_components; i++) {
        printf("%.0f Hz (A=%.3f)  ", freqs[i], amps[i]);
    }
    printf("\nNoise: sigma=0.02 (AWGN)\n\n");

    /* Compute signal statistics */
    signal_stats_t stats;
    signal_compute_stats(signal, N, &stats);
    printf("Signal Statistics:\n");
    printf("  Min: %.4f, Max: %.4f\n", stats.min_val, stats.max_val);
    printf("  Mean: %.6f, RMS: %.4f\n", stats.mean, stats.rms);
    printf("  Variance: %.6f\n\n", stats.variance);

    /* Create Hanning window for spectral analysis */
    window_obj_t *win = window_create(N, WINDOW_HANN, 0.0);
    printf("Window: Hanning, N=%zu\n", win->len);
    printf("  Coherent gain: %.4f\n", win->coherent_gain);
    printf("  Equivalent noise BW: %.4f bins\n\n", win->equiv_noise_bw);

    /* Compute periodogram */
    spectrum_t *spec = spectrum_create(N, sample_rate);
    spectrum_periodogram(signal, N, win, spec, N);

    /* Find peaks */
    double peaks_hz[16], peaks_pwr[16];
    int n_peaks = spectrum_find_peaks(spec, peaks_hz, peaks_pwr, 16, 15.0);

    printf("Detected Peaks (threshold: 15 dB below max):\n");
    printf("  %-12s  %-12s  %-14s  %-10s\n", "Freq (Hz)", "Power", "Rel. Power (dB)", "Detected");
    for (int i = 0; i < n_peaks; i++) {
        double rel_db = 10.0 * log10(peaks_pwr[i] / peaks_pwr[0]);
        const char *marker = "  ";
        for (size_t j = 0; j < num_components; j++) {
            if (fabs(peaks_hz[i] - freqs[j]) < 30.0) {
                marker = "OK";
                break;
            }
        }
        printf("  %8.1f Hz  %12.6f  %9.1f dB     [%s]\n",
               peaks_hz[i], peaks_pwr[i], rel_db, marker);
    }

    /* Frequency resolution check */
    double res_hz = sample_rate / (double)N;
    printf("\nFrequency resolution: %.1f Hz per bin\n", res_hz);
    printf("Nyquist frequency: %.0f Hz\n\n", sample_rate / 2.0);

    /* Compute power bandwidths */
    double f_low, f_high;
    spectrum_power_bandwidth(spec, 0.95, &f_low, &f_high);
    printf("95%% power bandwidth: %.0f - %.0f Hz (%.0f Hz)\n",
           f_low, f_high, f_high - f_low);
    spectrum_power_bandwidth(spec, 0.99, &f_low, &f_high);
    printf("99%% power bandwidth: %.0f - %.0f Hz (%.0f Hz)\n",
           f_low, f_high, f_high - f_low);

    /* Cleanup */
    spectrum_destroy(spec);
    window_destroy(win);

    printf("\n=== Analysis Complete ===\n");
    return 0;
}
