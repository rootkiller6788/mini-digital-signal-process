/**
 * @file fft_advanced.c
 * @brief Advanced FFT algorithms: split-radix, mixed-radix, Goertzel, Bluestein,
 *        Rader, pruned FFT, real FFT, 2D FFT
 *
 * Reference: Duhamel & Hollmann (1984), "Split radix FFT algorithm", Elect. Lett.
 *            Bluestein (1970), "A linear filtering approach to the computation
 *            of discrete Fourier transform", IEEE Trans. Audio Electroacoust.
 *            Rader (1968), "Discrete Fourier transforms when the number of data
 *            samples is prime", Proc. IEEE.
 *            Goertzel (1958), "An algorithm for the evaluation of finite
 *            trigonometric series", American Mathematical Monthly.
 *            Markel (1971), "FFT pruning", IEEE Trans. Audio Electroacoust.
 *            Sorensen et al. (1987), "Real-valued fast Fourier transform algorithms",
 *            IEEE Trans. Acoustics, Speech, Signal Processing.
 */
#include "fft_core.h"
#include "fft_radix2.h"
#include "fft_advanced.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ============================================================================
 * Split-Radix FFT
 * ============================================================================ */

/**
 * @brief Recursive split-radix FFT kernel (in-place)
 *
 * The split-radix butterfly "L-shaped" structure:
 * For even k (k=2*k'): radix-2 on x[n]+x[n+N/2] (size N/2)
 * For k=4*k'+1: radix-4 on x[n]-x[n+N/2] with W_N^n
 * For k=4*k'+3: radix-4 on x[n]-x[n+N/2] with W_N^{3n}
 *
 * This is the lowest-operation-count known FFT for power-of-2 lengths.
 *
 * @param data    Array to transform (length N)
 * @param N       Transform length (power of 2)
 * @param stride  Stride between consecutive elements (for recursion)
 * @param dir     Forward or inverse
 */
static void fft_split_radix_recursive(fft_complex_t *data, size_t N,
                                       size_t stride, fft_direction_t dir)
{
    if (N <= 2) {
        /* Base case: 2-point DFT */
        if (N == 2) {
            fft_complex_t t0 = data[0];
            fft_complex_t t1 = data[stride];
            data[0]       = fft_complex_add(t0, t1);
            data[stride]  = fft_complex_sub(t0, t1);
        }
        return;
    }
    if (N == 4) {
        /* 4-point DFT: 2-stage radix-2 */
        fft_complex_t t0 = data[0];
        fft_complex_t t1 = data[stride];
        fft_complex_t t2 = data[2*stride];
        fft_complex_t t3 = data[3*stride];

        fft_complex_t s0 = fft_complex_add(t0, t2);
        fft_complex_t s1 = fft_complex_sub(t0, t2);
        fft_complex_t s2 = fft_complex_add(t1, t3);
        fft_complex_t s3 = fft_complex_sub(t1, t3);

        data[0]          = fft_complex_add(s0, s2);
        data[2*stride]   = fft_complex_sub(s0, s2);

        fft_complex_t W1 = fft_twiddle(1, 4, dir);
        data[stride]     = fft_complex_add(s1, fft_complex_mul(W1, s3));
        data[3*stride]   = fft_complex_sub(s1, fft_complex_mul(W1, s3));
        return;
    }

    size_t N2 = N / 2;
    size_t N4 = N / 4;

    /* Step 1: DFT of x[2n] (even indexed) */
    for (size_t k = 0; k < N2; k++) {
        data[k] = data[2*k];  /* Compaction */
    }
    fft_split_radix_recursive(data, N2, stride, dir);

    /* Step 2: DFT of x[4n+1] */
    fft_complex_t *d1 = (fft_complex_t *)malloc(N4 * sizeof(fft_complex_t));
    fft_complex_t *d3 = (fft_complex_t *)malloc(N4 * sizeof(fft_complex_t));
    if (!d1 || !d3) { free(d1); free(d3); return; }

    for (size_t n = 0; n < N4; n++) {
        fft_complex_t a = data[N2 + 2*n + 0];     /* x[4n+1] */
        fft_complex_t b = data[N2 + 2*n + 1];     /* x[4n+3] */
        fft_complex_t Wn1 = fft_twiddle(2*n + 1, N, dir);
        fft_complex_t Wn3 = fft_twiddle(3*(2*n + 1) % N, N, dir);

        d1[n] = fft_complex_mul(a, Wn1);
        d3[n] = fft_complex_mul(b, Wn3);
    }

    fft_split_radix_recursive(d1, N4, 1, dir);
    fft_split_radix_recursive(d3, N4, 1, dir);

    /* Combine */
    for (size_t k = 0; k < N4; k++) {
        fft_complex_t Wk = fft_twiddle(k, N2, dir);
        fft_complex_t Wk3 = fft_twiddle(3*k % N2, N2, dir);

        fft_complex_t e = data[k + N4];         /* E_{N/4+k} */
        fft_complex_t d1k = d1[k];
        fft_complex_t d3k = d3[k];

        data[k]          = fft_complex_add(data[k], fft_complex_add(d1k, d3k));
        data[k + N2]     = fft_complex_sub(data[k], fft_complex_add(d1k, d3k));

        fft_complex_t wd1 = fft_complex_mul(Wk, d1k);
        fft_complex_t wd3 = fft_complex_mul(Wk3, d3k);
        data[k + N4]      = fft_complex_add(e, fft_complex_add(wd1, wd3));
        data[k + N2 + N4] = fft_complex_sub(e, fft_complex_add(wd1, wd3));
    }

    free(d1); free(d3);
}

void fft_split_radix(fft_complex_t *data, size_t N, fft_direction_t dir)
{
    if (!data || N < 2) return;
    if (!fft_is_power_of_two(N)) return;

    /* Bit-reverse first */
    int log2_N = fft_floor_log2(N);
    fft_bit_reverse_inplace(data, N, log2_N);

    fft_split_radix_recursive(data, N, 1, dir);
}

/* ============================================================================
 * Mixed-Radix FFT
 * ============================================================================ */

void fft_mixed_radix(fft_complex_t *data, size_t N1, size_t N2,
                      fft_direction_t dir)
{
    if (!data || N1 == 0 || N2 == 0) return;
    size_t N = N1 * N2;
    if (N == 0) return;

    /* Step 1: N2-point FFT on each row (n1 fixed) */
    fft_complex_t *temp = (fft_complex_t *)malloc(N * sizeof(fft_complex_t));
    if (!temp) return;

    /* Index transform: n = n1 + N1*n2, k = k2 + N2*k1 */
    /* Reorder: x[n1][n2] = data[n1 + N1*n2] */

    /* N2-point DFTs: for each n1, DFT over n2 */
    for (size_t n1 = 0; n1 < N1; n1++) {
        /* Extract row */
        for (size_t n2 = 0; n2 < N2; n2++) {
            temp[n2] = data[n1 + N1 * n2];
        }
        /* DFT the row */
        if (fft_is_power_of_two(N2)) {
            fft_radix2_dit(temp, N2, dir);
        } else {
            fft_direct_dft(temp, temp, N2, dir);
        }
        /* Store back */
        for (size_t k2 = 0; k2 < N2; k2++) {
            data[n1 + N1 * k2] = temp[k2];
        }
    }

    /* Step 2: Multiply by twiddle factors W_N^{n1*k2} */
    for (size_t n1 = 0; n1 < N1; n1++) {
        for (size_t k2 = 0; k2 < N2; k2++) {
            size_t idx = n1 + N1 * k2;
            fft_complex_t W = fft_twiddle(n1 * k2 % N, N, dir);
            data[idx] = fft_complex_mul(data[idx], W);
        }
    }

    /* Step 3: N1-point DFTs: for each k2, DFT over n1 */
    for (size_t k2 = 0; k2 < N2; k2++) {
        /* Extract column */
        for (size_t n1 = 0; n1 < N1; n1++) {
            temp[n1] = data[n1 + N1 * k2];
        }
        /* DFT the column */
        if (fft_is_power_of_two(N1)) {
            fft_radix2_dit(temp, N1, dir);
        } else {
            fft_direct_dft(temp, temp, N1, dir);
        }
        /* Store back with transposition: k = k2 + N2*k1 */
        for (size_t k1 = 0; k1 < N1; k1++) {
            data[k2 + N2 * k1] = temp[k1];
        }
    }

    free(temp);
}

/* ============================================================================
 * Goertzel Algorithm
 * ============================================================================ */

fft_complex_t fft_goertzel(const double *x, size_t N, size_t k)
{
    if (!x || N == 0) return fft_complex_make(0.0, 0.0);

    double omega = 2.0 * M_PI * (double)k / (double)N;
    double coeff = 2.0 * cos(omega);

    double s0 = 0.0, s1 = 0.0, s2 = 0.0;

    /* Second-order IIR filter iteration */
    for (size_t n = 0; n < N; n++) {
        s0 = x[n] + coeff * s1 - s2;
        s2 = s1;
        s1 = s0;
    }

    /* Final output: X[k] = s1 * exp(-j*omega) - s2
     *              = s1 * (cos(omega) - j*sin(omega)) - s2
     *              = (s1*cos(omega) - s2) - j*(s1*sin(omega)) */
    fft_complex_t result;
    result.re = s1 * cos(omega) - s2;
    result.im = -s1 * sin(omega);

    return result;
}

void fft_goertzel_multi(const double *x, size_t N,
                         const size_t *bins, size_t num_bins,
                         fft_complex_t *X)
{
    if (!x || !bins || !X || N == 0 || num_bins == 0) return;

    /* Precompute coefficients for each bin */
    double *coeff = (double *)malloc(num_bins * sizeof(double));
    double *cos_w = (double *)malloc(num_bins * sizeof(double));
    double *sin_w = (double *)malloc(num_bins * sizeof(double));
    double *s1 = (double *)calloc(num_bins, sizeof(double));
    double *s2 = (double *)calloc(num_bins, sizeof(double));

    if (!coeff || !cos_w || !sin_w || !s1 || !s2) {
        free(coeff); free(cos_w); free(sin_w); free(s1); free(s2);
        return;
    }

    for (size_t b = 0; b < num_bins; b++) {
        double omega = 2.0 * M_PI * (double)bins[b] / (double)N;
        coeff[b] = 2.0 * cos(omega);
        cos_w[b] = cos(omega);
        sin_w[b] = sin(omega);
    }

    /* Process all bins in one pass */
    for (size_t n = 0; n < N; n++) {
        double xn = x[n];
        for (size_t b = 0; b < num_bins; b++) {
            double s0 = xn + coeff[b] * s1[b] - s2[b];
            s2[b] = s1[b];
            s1[b] = s0;
        }
    }

    /* Extract results */
    for (size_t b = 0; b < num_bins; b++) {
        X[b].re = s1[b] * cos_w[b] - s2[b];
        X[b].im = -s1[b] * sin_w[b];
    }

    free(coeff); free(cos_w); free(sin_w); free(s1); free(s2);
}

/* ============================================================================
 * DTMF Detection
 * ============================================================================ */

int fft_dtmf_detect(const double *x, size_t N, double sample_rate,
                     double *row_freq, double *col_freq, char *key)
{
    if (!x || !row_freq || !col_freq || !key || N == 0) return -1;

    /* DTMF frequencies */
    static const double row_freqs[4] = {697.0, 770.0, 852.0, 941.0};
    static const double col_freqs[4] = {1209.0, 1336.0, 1477.0, 1633.0};
    static const char dtmf_map[4][4] = {
        {'1', '2', '3', 'A'},
        {'4', '5', '6', 'B'},
        {'7', '8', '9', 'C'},
        {'*', '0', '#', 'D'}
    };

    /* Compute bin indices */
    size_t row_bins[4], col_bins[4];
    for (int i = 0; i < 4; i++) {
        row_bins[i] = fft_freq_to_bin(row_freqs[i], N, sample_rate);
        col_bins[i] = fft_freq_to_bin(col_freqs[i], N, sample_rate);
    }

    /* Compute Goertzel for all 8 frequencies */
    size_t all_bins[8];
    for (int i = 0; i < 4; i++) {
        all_bins[i] = row_bins[i];
        all_bins[i+4] = col_bins[i];
    }

    fft_complex_t X[8];
    fft_goertzel_multi(x, N, all_bins, 8, X);

    /* Find max power in rows */
    int best_row = 0;
    double max_row_pwr = fft_complex_mag2(X[0]);
    for (int i = 1; i < 4; i++) {
        double pwr = fft_complex_mag2(X[i]);
        if (pwr > max_row_pwr) {
            max_row_pwr = pwr;
            best_row = i;
        }
    }

    /* Find max power in columns */
    int best_col = 0;
    double max_col_pwr = fft_complex_mag2(X[4]);
    for (int i = 1; i < 4; i++) {
        double pwr = fft_complex_mag2(X[4+i]);
        if (pwr > max_col_pwr) {
            max_col_pwr = pwr;
            best_col = i;
        }
    }

    /* Check if power is above threshold */
    double threshold = 0.01 * fmax(max_row_pwr, max_col_pwr);
    if (max_row_pwr < threshold || max_col_pwr < threshold) {
        *row_freq = 0.0;
        *col_freq = 0.0;
        *key = 0;
        return -1;
    }

    *row_freq = row_freqs[best_row];
    *col_freq = col_freqs[best_col];
    *key = dtmf_map[best_row][best_col];
    return 0;
}

/* ============================================================================
 * Bluestein Chirp-Z Transform
 * ============================================================================ */

int fft_bluestein(const fft_complex_t *x, fft_complex_t *X,
                   size_t N, fft_direction_t dir)
{
    if (!x || !X || N == 0) return -1;

    /* Find convolution length: next power of 2 >= 2*N - 1 */
    size_t M = fft_next_power_of_two(2 * N - 1);

    /* Allocate arrays */
    fft_complex_t *chirp = (fft_complex_t *)malloc(N * sizeof(fft_complex_t));
    fft_complex_t *a = (fft_complex_t *)calloc(M, sizeof(fft_complex_t));
    fft_complex_t *b = (fft_complex_t *)calloc(M, sizeof(fft_complex_t));
    if (!chirp || !a || !b) {
        free(chirp); free(a); free(b);
        return -1;
    }

    /* Chirp: W_N^{n^2/2}  (mod N, the exponent uses integer arithmetic) */
    for (size_t n = 0; n < N; n++) {
        /* n^2 / 2 mod N */
        double theta = dir * M_PI * (double)(n * n) / (double)N;
        chirp[n] = fft_complex_exp(theta);
    }

    /* a[n] = x[n] * chirp[n] */
    for (size_t n = 0; n < N; n++) {
        a[n] = fft_complex_mul(x[n], chirp[n]);
    }

    /* b[n]: conjugate chirp for convolution kernel */
    for (size_t n = 0; n < N; n++) {
        b[n] = fft_complex_conj(chirp[n]);
    }
    /* b[M-n] = chirp*[n] for n=1..N-1 (wrap-around for convolution) */
    for (size_t n = 1; n < N; n++) {
        b[M - n] = b[n];
    }
    if (N > 0) b[0] = chirp[0]; /* b[0] = 1 */

    /* Convolution via FFT: A = FFT(a), B = FFT(b), C = A .* B, c = IFFT(C) */
    fft_radix2_dit(a, M, FFT_FORWARD);
    fft_radix2_dit(b, M, FFT_FORWARD);

    for (size_t k = 0; k < M; k++) {
        a[k] = fft_complex_mul(a[k], b[k]);
    }

    fft_radix2_dit(a, M, FFT_INVERSE);
    fft_scale_inverse(a, M);

    /* X[k] = c[k] * chirp[k] */
    for (size_t k = 0; k < N; k++) {
        X[k] = fft_complex_mul(a[k], chirp[k]);
    }

    /* Normalize inverse */
    if (dir == FFT_INVERSE) {
        fft_scale_inverse(X, N);
    }

    free(chirp); free(a); free(b);
    return 0;
}

/* ============================================================================
 * Rader's Algorithm for Prime N
 * ============================================================================ */

/**
 * @brief Find a primitive root modulo prime p
 *
 * g is a primitive root if ord_p(g) = p-1 (g generates all non-zero residues).
 *
 * @param p  Prime modulus
 * @return   Primitive root, or 0 if not found
 */
static size_t primitive_root(size_t p)
{
    if (p <= 1) return 0;

    /* Factor p-1 to check order */
    size_t phi = p - 1;
    size_t factors[32];
    size_t num_factors = 0;
    size_t temp = phi;

    for (size_t f = 2; f * f <= temp; f++) {
        if (temp % f == 0) {
            factors[num_factors++] = f;
            while (temp % f == 0) temp /= f;
        }
    }
    if (temp > 1) factors[num_factors++] = temp;

    /* Test candidates */
    for (size_t g = 2; g < p; g++) {
        int is_primitive = 1;
        for (size_t i = 0; i < num_factors && is_primitive; i++) {
            /* Compute g^(phi/factor) mod p */
            size_t power = 1;
            size_t exp = phi / factors[i];
            for (size_t e = 0; e < exp; e++) {
                power = (power * g) % p;
            }
            if (power == 1) is_primitive = 0;
        }
        if (is_primitive) return g;
    }

    return 0;
}

int fft_rader_prime(const fft_complex_t *x, fft_complex_t *X, size_t N)
{
    if (!x || !X || N <= 1) return -1;

    /* Quick primality check */
    if (N == 2) {
        /* Trivial 2-point DFT */
        X[0] = fft_complex_add(x[0], x[1]);
        X[1] = fft_complex_sub(x[0], x[1]);
        return 0;
    }

    size_t g = primitive_root(N);
    if (g == 0) return -1; /* Not prime or no primitive root found */

    /* DC component */
    X[0] = fft_complex_make(0.0, 0.0);
    for (size_t n = 0; n < N; n++) {
        X[0] = fft_complex_add(X[0], x[n]);
    }

    /* Permute non-zero indices:
     * a[n] = x[g^{n} mod N] for n=0..N-2 */
    fft_complex_t *a = (fft_complex_t *)malloc((N-1) * sizeof(fft_complex_t));
    fft_complex_t *b = (fft_complex_t *)malloc((N-1) * sizeof(fft_complex_t));
    if (!a || !b) { free(a); free(b); return -1; }

    size_t g_pow = 1;
    for (size_t n = 0; n < N - 1; n++) {
        a[n] = x[g_pow];
        b[n] = fft_twiddle(g_pow, N, FFT_FORWARD); /* W_N^{g^n} */
        g_pow = (g_pow * g) % N;
    }

    /* Circular convolution of a and b (size N-1) via FFT */
    size_t M = fft_next_power_of_two(2 * (N - 1) - 1);
    fft_complex_t *A = (fft_complex_t *)calloc(M, sizeof(fft_complex_t));
    fft_complex_t *B = (fft_complex_t *)calloc(M, sizeof(fft_complex_t));
    if (!A || !B) { free(a); free(b); free(A); free(B); return -1; }

    memcpy(A, a, (N-1) * sizeof(fft_complex_t));
    memcpy(B, b, (N-1) * sizeof(fft_complex_t));

    fft_radix2_dit(A, M, FFT_FORWARD);
    fft_radix2_dit(B, M, FFT_FORWARD);
    for (size_t k = 0; k < M; k++) {
        A[k] = fft_complex_mul(A[k], B[k]);
    }
    fft_radix2_dit(A, M, FFT_INVERSE);
    fft_scale_inverse(A, M);

    /* Un-permute: X[g^k] = X[0] (DC) + A[k] for k=0..N-2 */
    g_pow = 1;
    for (size_t k = 0; k < N - 1; k++) {
        X[g_pow] = fft_complex_add(X[0], A[k]);
        g_pow = (g_pow * g) % N;
    }

    free(a); free(b); free(A); free(B);
    return 0;
}

/* ============================================================================
 * Pruned FFT (sparse input)
 * ============================================================================ */

void fft_pruned_in2(const fft_complex_t *x, const uint8_t *non_zero_map,
                     fft_complex_t *X, size_t N, fft_direction_t dir)
{
    if (!x || !non_zero_map || !X || N <= 1) return;
    if (!fft_is_power_of_two(N)) return;
    (void)fft_floor_log2(N); /* log2_N available for optimized pruning */

    /* Copy only non-zero inputs to work buffer */
    fft_complex_t *work = (fft_complex_t *)calloc(N, sizeof(fft_complex_t));
    if (!work) {
        /* Fallback: use output buffer */
        memcpy(X, x, N * sizeof(fft_complex_t));
        fft_radix2_dit(X, N, dir);
        return;
    }

    for (size_t n = 0; n < N; n++) {
        if (non_zero_map[n]) {
            work[n] = x[n];
        }
        /* else: work[n] = 0 (from calloc) */
    }

    /* Full FFT (pruning occurs naturally as zeros propagate through butterflies) */
    fft_radix2_dit(work, N, dir);

    /* Copy result */
    memcpy(X, work, N * sizeof(fft_complex_t));
    free(work);
}

void fft_pruned_out(const fft_complex_t *x, const uint8_t *output_map,
                     fft_complex_t *X, size_t N, fft_direction_t dir)
{
    if (!x || !output_map || !X || N <= 1) return;
    if (!fft_is_power_of_two(N)) return;

    /* For output pruning, we compute full FFT then mask */
    memcpy(X, x, N * sizeof(fft_complex_t));
    fft_radix2_dit(X, N, dir);

    /* Zero out unrequested bins */
    for (size_t k = 0; k < N; k++) {
        if (!output_map[k]) {
            X[k] = fft_complex_make(0.0, 0.0);
        }
    }
}

/* ============================================================================
 * Two Real FFTs in One Complex FFT
 * ============================================================================ */

void fft_two_real(const double *a, const double *b,
                   fft_complex_t *A, fft_complex_t *B, size_t N)
{
    if (!a || !b || !A || !B || N <= 1) return;
    if (!fft_is_power_of_two(N)) return;

    /* Form c[n] = a[n] + j*b[n] */
    fft_complex_t *C = (fft_complex_t *)malloc(N * sizeof(fft_complex_t));
    if (!C) return;

    for (size_t n = 0; n < N; n++) {
        C[n] = fft_complex_make(a[n], b[n]);
    }

    /* FFT of c */
    fft_radix2_dit(C, N, FFT_FORWARD);

    /* Unpack:
     * A[k] = (C[k] + conj(C[N-k])) / 2
     * B[k] = (C[k] - conj(C[N-k])) / (2j) = -j*(C[k] - conj(C[N-k])) / 2
     *
     * For k=0: C[N] = C[0] (periodicity) so:
     * A[0] = Re(C[0]), B[0] = Im(C[0]) */
    A[0] = fft_complex_make(C[0].re, 0.0);
    B[0] = fft_complex_make(C[0].im, 0.0);

    for (size_t k = 1; k < N; k++) {
        size_t k_rev = N - k;
        fft_complex_t Ck  = C[k];
        fft_complex_t Ckr = C[k_rev];  /* = conj(C[k]) for real inputs */

        /* A[k] = (C[k] + conj(C[N-k])) / 2 */
        A[k].re = 0.5 * (Ck.re + Ckr.re);
        A[k].im = 0.5 * (Ck.im - Ckr.im);

        /* B[k] = -j * (C[k] - conj(C[N-k])) / 2 */
        B[k].re = 0.5 * (Ck.im + Ckr.im);
        B[k].im = -0.5 * (Ck.re - Ckr.re);
    }

    free(C);
}

/* ============================================================================
 * Real FFT (N/2-point complex FFT for N-point real input)
 * ============================================================================ */

int fft_real(const double *x, fft_complex_t *X, size_t N)
{
    if (!x || !X || N < 2) return -1;
    if (!fft_is_power_of_two(N)) return -1;

    size_t N2 = N / 2;

    /* Pack: c[n] = x[2n] + j*x[2n+1] */
    fft_complex_t *C = (fft_complex_t *)malloc(N2 * sizeof(fft_complex_t));
    if (!C) return -1;

    for (size_t n = 0; n < N2; n++) {
        C[n] = fft_complex_make(x[2*n], x[2*n + 1]);
    }

    /* FFT of size N/2 */
    fft_radix2_dit(C, N2, FFT_FORWARD);

    /* Unpack to N-point spectrum (only N/2+1 bins needed for real) */
    /* DC */
    X[0] = fft_complex_make(C[0].re + C[0].im, 0.0);

    for (size_t k = 1; k < N2; k++) {
        size_t k_rev = N2 - k;

        fft_complex_t Ck  = C[k];
        fft_complex_t Ckr = C[k_rev];

        /* X[k] = 0.5*(C[k] + conj(C[N/2-k]))
         *        - 0.5*j*(C[k] - conj(C[N/2-k])) * W_N^k
         */
        fft_complex_t sum  = fft_complex_add(Ck, fft_complex_conj(Ckr));
        fft_complex_t diff = fft_complex_sub(Ck, fft_complex_conj(Ckr));
        fft_complex_t Wk   = fft_twiddle(k, N, FFT_FORWARD);

        /* j * diff = (-diff.im, diff.re) */
        fft_complex_t jdiff = fft_complex_make(-diff.im, diff.re);
        fft_complex_t jdiff_W = fft_complex_mul(jdiff, Wk);

        X[k].re = 0.5 * (sum.re - jdiff_W.re);
        X[k].im = 0.5 * (sum.im - jdiff_W.im);
    }

    /* Nyquist */
    X[N2] = fft_complex_make(C[0].re - C[0].im, 0.0);

    free(C);
    return 0;
}

int fft_ireal(const fft_complex_t *X, double *x, size_t N)
{
    if (!X || !x || N < 2) return -1;
    if (!fft_is_power_of_two(N)) return -1;

    size_t N2 = N / 2;

    /* Form full symmetric spectrum from one-sided */
    fft_complex_t *X_full = (fft_complex_t *)malloc(N * sizeof(fft_complex_t));
    if (!X_full) return -1;

    X_full[0] = X[0];
    for (size_t k = 1; k < N2; k++) {
        X_full[k] = X[k];
        X_full[N - k] = fft_complex_conj(X[k]);
    }
    X_full[N2] = X[N2];

    /* Inverse FFT */
    fft_radix2_dit(X_full, N, FFT_INVERSE);
    fft_scale_inverse(X_full, N);

    /* Extract real part */
    for (size_t n = 0; n < N; n++) {
        x[n] = X_full[n].re;
    }

    free(X_full);
    return 0;
}

/* ============================================================================
 * 2D FFT
 * ============================================================================ */

int fft_2d(const fft_complex_t *x, fft_complex_t *X,
            size_t M, size_t N, fft_direction_t dir)
{
    if (!x || !X || M == 0 || N == 0) return -1;
    if (!fft_is_power_of_two(M) || !fft_is_power_of_two(N)) return -1;

    fft_complex_t *work = (fft_complex_t *)malloc(M * N * sizeof(fft_complex_t));
    if (!work) return -1;

    memcpy(work, x, M * N * sizeof(fft_complex_t));

    /* FFT each row (1D along columns) */
    for (size_t m = 0; m < M; m++) {
        fft_radix2_dit(&work[m * N], N, dir);
    }

    /* Transpose and FFT each column (1D along rows) */
    fft_complex_t *col = (fft_complex_t *)malloc(M * sizeof(fft_complex_t));
    if (!col) { free(work); return -1; }

    for (size_t n = 0; n < N; n++) {
        /* Extract column */
        for (size_t m = 0; m < M; m++) {
            col[m] = work[m * N + n];
        }
        /* FFT column */
        fft_radix2_dit(col, M, dir);
        /* Store back */
        for (size_t m = 0; m < M; m++) {
            X[m * N + n] = col[m];
        }
    }

    free(work);
    free(col);
    return 0;
}

void fft_2d_shift(fft_complex_t *data, size_t M, size_t N)
{
    if (!data || M == 0 || N == 0) return;

    fft_complex_t *temp = (fft_complex_t *)malloc(M * N * sizeof(fft_complex_t));
    if (!temp) return;

    size_t M2 = M / 2;
    size_t N2 = N / 2;

    /* Swap quadrants:
     * Q1 (0,0) <-> Q4 (M2,N2): low frequencies
     * Q2 (0,N2) <-> Q3 (M2,0): high frequencies along cols
     */
    for (size_t m = 0; m < M; m++) {
        for (size_t n = 0; n < N; n++) {
            size_t src_m = (m + M2) % M;
            size_t src_n = (n + N2) % N;
            temp[m * N + n] = data[src_m * N + src_n];
        }
    }

    memcpy(data, temp, M * N * sizeof(fft_complex_t));
    free(temp);
}

/* ============================================================================
 * Logarithmic frequency axis for audio applications
 * ============================================================================ */

/**
 * @brief Generate logarithmically spaced frequency bins
 *
 * For audio analysis, linear frequency axis poorly matches human perception.
 * This generates bins evenly spaced on a log scale between f_min and f_max.
 *
 * @param freqs      Output frequency array (pre-allocated, num_bins)
 * @param num_bins   Number of bins
 * @param f_min      Minimum frequency, Hz
 * @param f_max      Maximum frequency, Hz
 */
void fft_log_freq_axis(double *freqs, size_t num_bins,
                        double f_min, double f_max)
{
    if (!freqs || num_bins == 0) return;
    if (f_min <= 0.0) f_min = 1.0;
    if (f_max <= f_min) f_max = f_min * 2.0;

    double log_min = log10(f_min);
    double log_max = log10(f_max);
    double step = (log_max - log_min) / (double)(num_bins - 1);

    for (size_t i = 0; i < num_bins; i++) {
        freqs[i] = pow(10.0, log_min + step * (double)i);
    }
}

/**
 * @brief Sum FFT power into logarithmically-spaced frequency bands
 *
 * Used for constant-Q or octave-band analysis. Each log-band sums
 * the linear FFT bins that fall within its frequency range.
 *
 * @param linear_spec  Input linear spectrum
 * @param log_bands    Output band-integrated power, length num_bands
 * @param num_bands    Number of log bands
 * @param f_min        Lowest band center frequency, Hz
 * @param f_max        Highest band center frequency, Hz
 */
void fft_spectrum_to_log_bands(const spectrum_t *linear_spec,
                                 double *log_bands, size_t num_bands,
                                 double f_min, double f_max)
{
    if (!linear_spec || !linear_spec->power || !log_bands || num_bands == 0) return;

    size_t num_bins = linear_spec->N / 2 + 1;
    memset(log_bands, 0, num_bands * sizeof(double));

    /* Generate band edges */
    double *band_centers = (double *)malloc(num_bands * sizeof(double));
    if (!band_centers) return;
    for (size_t b = 0; b < num_bands; b++) {
        double frac = (double)b / (double)(num_bands - 1);
        band_centers[b] = f_min * pow(f_max / f_min, frac);
    }

    /* Assign each linear bin to the nearest log band */
    for (size_t k = 0; k < num_bins; k++) {
        double freq = linear_spec->freq_bins[k];
        /* Find nearest band */
        int best_band = 0;
        double best_dist = fabs(freq - band_centers[0]);
        for (size_t b = 1; b < num_bands; b++) {
            double dist = fabs(freq - band_centers[b]);
            if (dist < best_dist) {
                best_dist = dist;
                best_band = (int)b;
            }
        }
        log_bands[best_band] += linear_spec->power[k];
    }

    free(band_centers);
}
