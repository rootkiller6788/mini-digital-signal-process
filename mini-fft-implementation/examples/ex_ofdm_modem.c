/**
 * @file ex_ofdm_modem.c
 * @brief Example: Simplified OFDM modulation/demodulation using FFT
 *
 * Demonstrates Orthogonal Frequency Division Multiplexing (OFDM):
 * 1. Map QPSK symbols to subcarriers
 * 2. IFFT to generate time-domain OFDM symbol
 * 3. Add cyclic prefix
 * 4. Simulate transmission (AWGN channel)
 * 5. Remove cyclic prefix
 * 6. FFT to recover frequency-domain symbols
 * 7. Demodulate QPSK and count bit errors
 *
 * OFDM is the foundation of WiFi (802.11a/g/n/ac/ax), LTE, 5G NR, DVB-T.
 *
 * This is a canonical L6/L7 problem: OFDM baseband modulation.
 *
 * Reference: Proakis & Salehi, "Digital Communications", 5th ed, Ch. 12.
 *            IEEE 802.11a-1999 Standard.
 */
#include "fft_core.h"
#include "fft_radix2.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* QPSK constellation */
#define QPSK_AMP 0.7071067811865476  /* 1/sqrt(2) */

typedef struct {
    double real;
    double imag;
    int bits;
} qpsk_symbol_t;

static const qpsk_symbol_t qpsk_map[4] = {
    { QPSK_AMP,  QPSK_AMP, 0},  /* 00 */
    { QPSK_AMP, -QPSK_AMP, 1},  /* 01 */
    {-QPSK_AMP,  QPSK_AMP, 2},  /* 10 */
    {-QPSK_AMP, -QPSK_AMP, 3},  /* 11 */
};

static void qpsk_modulate(const uint8_t *bits, size_t num_bits,
                           fft_complex_t *symbols)
{
    for (size_t i = 0; i < num_bits / 2; i++) {
        int idx = (bits[2*i] << 1) | bits[2*i + 1];
        symbols[i] = fft_complex_make(qpsk_map[idx].real, qpsk_map[idx].imag);
    }
}

static void qpsk_demodulate(const fft_complex_t *symbols, size_t num_symbols,
                             uint8_t *bits)
{
    for (size_t i = 0; i < num_symbols; i++) {
        /* Decision regions based on sign of real and imaginary parts */
        int b1 = (symbols[i].re >= 0.0) ? 0 : 1;
        int b0 = (symbols[i].im >= 0.0) ? 0 : 1;
        bits[2*i]     = (uint8_t)b1;
        bits[2*i + 1] = (uint8_t)b0;
    }
}

int main(void)
{
    printf("=== OFDM Modem (QPSK, 64 subcarriers) ===\n\n");

    /* OFDM parameters (simplified 802.11a-like) */
    const size_t N_fft = 64;       /* FFT size (total subcarriers) */
    const size_t N_data = 48;      /* Data subcarriers (like 802.11a) */
    const size_t N_pilot = 4;      /* Pilot subcarriers */
    const size_t N_null = 12;      /* Null subcarriers (DC + guard bands) */
    const size_t cp_len = 16;      /* Cyclic prefix length (N_fft/4) */
    const double snr_db = 10.0;    /* Signal-to-noise ratio */

    /* Generate random data bits */
    const size_t num_data_bits = N_data * 2; /* 2 bits per QPSK symbol */
    uint8_t tx_bits[96]; /* 48*2=96 */
    for (size_t i = 0; i < num_data_bits; i++) {
        tx_bits[i] = (uint8_t)(rand() % 2);
    }

    printf("TX data bits (%zu bits): ", num_data_bits);
    for (size_t i = 0; i < 20 && i < num_data_bits; i++) {
        printf("%d", tx_bits[i]);
    }
    printf("...\n");

    /* 1. QPSK modulation */
    fft_complex_t data_symbols[48];
    qpsk_modulate(tx_bits, num_data_bits, data_symbols);

    /* 2. Map to subcarriers (frequency domain OFDM symbol) */
    fft_complex_t freq_symbols[64];
    memset(freq_symbols, 0, sizeof(freq_symbols));

    /* Null subcarriers: DC (0) and guard bands (27..37, surrounding DC; and edges) */
    /* 802.11a-like mapping: subcarriers -26..-1 and 1..26 (skipping 0, ±7, ±21) */
    /* Simplified: use subcarriers 1..24 and 40..63 */
    for (size_t i = 0; i < 24; i++) {
        freq_symbols[1 + i] = data_symbols[i];           /* Lower band */
        freq_symbols[40 + i] = data_symbols[24 + i];     /* Upper band */
    }

    printf("Subcarrier mapping: DC=null, %zu data, %zu pilots (BPSK), %zu nulls\n",
           N_data, N_pilot, N_null);

    /* 3. IFFT: frequency → time domain */
    fft_complex_t time_symbol[64];
    memcpy(time_symbol, freq_symbols, sizeof(freq_symbols));
    fft_radix2_dit(time_symbol, N_fft, FFT_INVERSE);
    fft_scale_inverse(time_symbol, N_fft);

    /* 4. Add cyclic prefix */
    fft_complex_t tx_ofdm[80]; /* N_fft + cp_len */
    for (size_t i = 0; i < cp_len; i++) {
        tx_ofdm[i] = time_symbol[N_fft - cp_len + i]; /* Copy end to beginning */
    }
    memcpy(tx_ofdm + cp_len, time_symbol, N_fft * sizeof(fft_complex_t));

    printf("Cyclic prefix: %zu samples (%.0f%% overhead)\n",
           cp_len, 100.0 * (double)cp_len / (double)N_fft);

    /* 5. AWGN channel simulation */
    fft_complex_t rx_ofdm[80];
    memcpy(rx_ofdm, tx_ofdm, sizeof(tx_ofdm));

    /* Compute noise variance from SNR */
    double signal_power = 0.0;
    for (size_t i = 0; i < 80; i++) {
        signal_power += fft_complex_mag2(tx_ofdm[i]);
    }
    signal_power /= 80.0;
    double noise_power = signal_power / pow(10.0, snr_db / 10.0);
    double noise_std = sqrt(noise_power / 2.0); /* Per dimension */

    /* AWGN */
    for (size_t i = 0; i < 80; i++) {
        double u1 = (double)rand() / RAND_MAX;
        double u2 = (double)rand() / RAND_MAX;
        if (u1 < 1e-30) u1 = 1e-30;
        double g1 = sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
        double g2 = sqrt(-2.0 * log(u1)) * sin(2.0 * M_PI * u2);
        rx_ofdm[i].re += noise_std * g1;
        rx_ofdm[i].im += noise_std * g2;
    }

    printf("Channel: AWGN, SNR = %.1f dB, noise sigma = %.6f\n",
           snr_db, noise_std);

    /* 6. Remove cyclic prefix */
    fft_complex_t rx_time[64];
    memcpy(rx_time, rx_ofdm + cp_len, N_fft * sizeof(fft_complex_t));

    /* 7. FFT: time → frequency */
    fft_radix2_dit(rx_time, N_fft, FFT_FORWARD);

    /* 8. Extract data subcarriers and demodulate */
    fft_complex_t rx_data[48];
    for (size_t i = 0; i < 24; i++) {
        rx_data[i] = rx_time[1 + i];
        rx_data[24 + i] = rx_time[40 + i];
    }

    uint8_t rx_bits[96];
    qpsk_demodulate(rx_data, 48, rx_bits);

    /* 9. Count bit errors */
    size_t bit_errors = 0;
    for (size_t i = 0; i < num_data_bits; i++) {
        if (rx_bits[i] != tx_bits[i]) bit_errors++;
    }

    double ber = (double)bit_errors / (double)num_data_bits;

    printf("\nRX data bits (%zu bits): ", num_data_bits);
    for (size_t i = 0; i < 20 && i < num_data_bits; i++) {
        printf("%d", rx_bits[i]);
    }
    printf("...\n");

    printf("\n--- OFDM Link Performance ---\n");
    printf("SNR:                  %.1f dB\n", snr_db);
    printf("Bit errors:           %zu / %zu\n", bit_errors, num_data_bits);
    printf("Bit Error Rate (BER): %.6f\n", ber);

    /* Theoretical QPSK BER for AWGN: Q(sqrt(2*SNR_linear)) */
    double snr_linear = pow(10.0, snr_db / 10.0);
    double the_ber = 0.5 * erfc(sqrt(snr_linear));
    printf("Theoretical BER:      %.6f (QPSK AWGN)\n", the_ber);
    printf("Subcarriers:          %zu data + %zu pilot + %zu null = %zu total\n",
           N_data, N_pilot, N_null, N_fft);
    printf("Cyclic prefix:        %zu samples\n", cp_len);
    printf("Spectral efficiency:  %.2f bits/s/Hz (before coding)\n",
           (double)num_data_bits / (double)(N_fft + cp_len));

    printf("\n=== OFDM Modem Example Complete ===\n");
    return 0;
}
