/**
 * @file fft_core.h
 * @brief Core FFT types, complex arithmetic, twiddle factors, and bit-reversal
 *
 * Reference: Cooley & Tukey (1965), "An algorithm for the machine calculation
 *            of complex Fourier series", Mathematics of Computation.
 *            Also: Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed, Ch. 9.
 *
 * The Discrete Fourier Transform (DFT) of sequence x[n], n=0..N-1:
 *   X[k] = sum_{n=0}^{N-1} x[n] * exp(-j * 2*pi * k * n / N)   for k=0..N-1
 *
 * Inverse DFT (IDFT):
 *   x[n] = (1/N) * sum_{k=0}^{N-1} X[k] * exp(j * 2*pi * k * n / N)
 *
 * The twiddle factor: W_N^{nk} = exp(-j * 2*pi * n * k / N)
 *
 * @defgroup L1-Definitions
 * - DFT: discrete Fourier transform, maps N time samples to N frequency bins
 * - IDFT: inverse DFT, reconstructs time signal from frequency bins
 * - Twiddle factor W_N^k: complex root of unity, W_N^k = exp(-j2*pi*k/N)
 * - Butterfly operation: core FFT building block, complex multiply + add/sub
 * - Bit-reversal: reorder indices so binary digits are reversed
 * - Radix: base factor by which DFT is decomposed (2, 4, split, mixed)
 * - In-place computation: O(1) auxiliary storage, reuse input array
 * - Complex number: a + jb, magnitude |z| = sqrt(a^2+b^2), phase arg(z) = atan2(b,a)
 * - Spectral leakage: energy spreading due to finite window length
 *
 * @defgroup L2-CoreConcepts
 * - Cooley-Tukey decomposition: N-point DFT -> 2*(N/2)-point DFTs
 * - DIT (Decimation-In-Time): split time samples into even/odd indexed
 * - DIF (Decimation-In-Frequency): split frequency bins into even/odd indexed
 * - Conjugate symmetry: for real x[n], X[N-k] = conj(X[k])
 * - Circular convolution: DFT maps circular convolution to pointwise multiply
 *
 * @defgroup L3-MathematicalStructures
 * - Fourier matrix F_{N,k,n} = W_N^{k*n}
 * - Orthogonality: (1/N) * F^H * F = I
 * - Kronecker product: radix decomposition uses tensor product structure
 */

#ifndef FFT_CORE_H
#define FFT_CORE_H

#include <stddef.h>
#include <stdint.h>
#include <complex.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L1: Core Type Definitions
 * ============================================================================ */

typedef struct {
    double re;
    double im;
} fft_complex_t;

typedef enum {
    FFT_FORWARD  = -1,
    FFT_INVERSE  =  1,
} fft_direction_t;

typedef enum {
    FFT_RADIX_2       = 2,
    FFT_RADIX_4       = 4,
    FFT_SPLIT_RADIX   = 0,
    FFT_MIXED_RADIX   = -1,
} fft_radix_t;

typedef struct {
    size_t           N;
    int              log2_N;
    fft_complex_t   *twiddle;
    size_t          *bit_rev;
    fft_radix_t      radix;
    fft_direction_t  direction;
} fft_plan_t;

typedef enum {
    WINDOW_RECTANGULAR  = 0,
    WINDOW_HANN         = 1,
    WINDOW_HAMMING      = 2,
    WINDOW_BLACKMAN     = 3,
    WINDOW_KAISER       = 4,
    WINDOW_FLATTOP      = 5,
    WINDOW_BARTLETT     = 6,
    WINDOW_BLACKMAN_HARRIS = 7,
    WINDOW_NUTTALL       = 8,
} window_type_t;

typedef enum {
    FFT_CONV_OVERLAP_ADD  = 0,
    FFT_CONV_OVERLAP_SAVE = 1,
} fft_conv_method_t;

typedef struct {
    double min_val;
    double max_val;
    double mean;
    double variance;
    double rms;
} signal_stats_t;

typedef struct {
    double *window;       /* Window coefficients */
    size_t  len;          /* Window length */
    window_type_t type;   /* Window type */
    double  beta;         /* Kaiser beta parameter */
    double  coherent_gain;/* sum(w[n])/N */
    double  equiv_noise_bw;/* equivalent noise bandwidth */
} window_obj_t;

typedef struct {
    double    *magnitude;    /* |X[k]|, length N/2+1 for real input */
    double    *phase;        /* arg(X[k]), length N/2+1 */
    double    *power;        /* |X[k]|^2, length N/2+1 */
    size_t     N;            /* FFT size */
    double     sample_rate;  /* Sampling rate in Hz */
    double    *freq_bins;    /* Frequency axis labels, length N/2+1 */
} spectrum_t;

/* ============================================================================
 * L1: Complex number arithmetic (inline, pedagogical)
 * ============================================================================ */

static inline fft_complex_t fft_complex_make(double re, double im) {
    fft_complex_t z = {re, im};
    return z;
}

static inline fft_complex_t fft_complex_add(fft_complex_t a, fft_complex_t b) {
    return fft_complex_make(a.re + b.re, a.im + b.im);
}

static inline fft_complex_t fft_complex_sub(fft_complex_t a, fft_complex_t b) {
    return fft_complex_make(a.re - b.re, a.im - b.im);
}

static inline fft_complex_t fft_complex_mul(fft_complex_t a, fft_complex_t b) {
    return fft_complex_make(
        a.re * b.re - a.im * b.im,
        a.re * b.im + a.im * b.re
    );
}

static inline fft_complex_t fft_complex_scale(double s, fft_complex_t z) {
    return fft_complex_make(s * z.re, s * z.im);
}

static inline fft_complex_t fft_complex_conj(fft_complex_t z) {
    return fft_complex_make(z.re, -z.im);
}

static inline double fft_complex_mag2(fft_complex_t z) {
    return z.re * z.re + z.im * z.im;
}

static inline double fft_complex_mag(fft_complex_t z) {
    return sqrt(fft_complex_mag2(z));
}

static inline double fft_complex_phase(fft_complex_t z) {
    return atan2(z.im, z.re);
}

static inline fft_complex_t fft_complex_exp(double theta) {
    return fft_complex_make(cos(theta), sin(theta));
}

static inline fft_complex_t fft_twiddle(size_t k, size_t N, fft_direction_t dir) {
    double theta = dir * 2.0 * M_PI * (double)k / (double)N;
    return fft_complex_exp(theta);
}

/* ============================================================================
 * L2: Bit-reversal and index permutation
 * ============================================================================ */

static inline size_t fft_bit_reverse(size_t i, int log2_N) {
    size_t rev = 0;
    for (int b = 0; b < log2_N; b++) {
        rev = (rev << 1) | (i & 1);
        i >>= 1;
    }
    return rev;
}

static inline int fft_is_power_of_two(size_t N) {
    return (N > 0) && ((N & (N - 1)) == 0);
}

static inline int fft_floor_log2(size_t N) {
    int log2 = 0;
    while (N >>= 1) log2++;
    return log2;
}

/* ============================================================================
 * L3: DFT direct computation (for verification)
 * ============================================================================ */

void fft_direct_dft(const fft_complex_t *x, fft_complex_t *X,
                    size_t N, fft_direction_t dir);

void fft_direct_dft_real(const double *x, fft_complex_t *X, size_t N);

/* ============================================================================
 * L4: Energy and Parseval
 * ============================================================================ */

double fft_energy_time(const fft_complex_t *x, size_t N);

double fft_energy_freq(const fft_complex_t *X, size_t N);

int fft_verify_parseval(const fft_complex_t *x, const fft_complex_t *X,
                        size_t N, double tol);

/* ============================================================================
 * L5: Plan management and execution
 * ============================================================================ */

fft_plan_t *fft_plan_create(size_t N, fft_radix_t radix, fft_direction_t dir);

void fft_plan_destroy(fft_plan_t *plan);

void fft_execute(const fft_plan_t *plan, fft_complex_t *data);

void fft_circular_convolution(const fft_complex_t *x, const fft_complex_t *h,
                               fft_complex_t *y, size_t N);

/* ============================================================================
 * Signal generation utilities (for testing and demos)
 * ============================================================================ */

void fft_signal_sine(double freq_hz, double sample_rate, double amplitude,
                      double phase_rad, double *signal, size_t num_samples);

void fft_signal_multitone(const double *freqs, const double *amps,
                           const double *phases, size_t num_tones,
                           double sample_rate, double *signal, size_t num_samples);

void fft_signal_chirp(double f0, double f1, double sample_rate,
                       double duration_sec, double amplitude,
                       double *signal, size_t num_samples);

void fft_signal_add_awgn(double *signal, double std_dev, size_t num_samples);

double fft_signal_snr_db(const double *signal, const double *noisy, size_t num_samples);

void fft_signal_rect_pulse(double amplitude, size_t start, size_t width,
                             double *signal, size_t num_samples);

void fft_signal_tri_pulse(double amplitude, size_t center, size_t half_width,
                            double *signal, size_t num_samples);

void fft_signal_complex_tone(double freq_hz, double sample_rate,
                               double amplitude, double phase_rad,
                               fft_complex_t *signal, size_t num_samples);

void fft_dtmf_generate_tone(double f_low, double f_high,
                              double sample_rate, double duration_sec,
                              double *samples, size_t num_samples);

void fft_complex_copy(const fft_complex_t *src, fft_complex_t *dst, size_t N);
void fft_complex_fill(fft_complex_t *data, size_t N, fft_complex_t val);

/* Direct linear convolution (O(L*M) ground truth) */
void fft_direct_linear_convolution(const double *x, size_t L,
                                    const double *h, size_t M, double *y);

int fft_verify_convolution_theorem(const fft_complex_t *x,
                                    const fft_complex_t *h,
                                    size_t N, double tol);

int fft_verify_linear_convolution(const double *x, size_t L,
                                   const double *h, size_t M, double tol);

/* Spectrum additional utilities */
void spectrum_cumulative_power(const spectrum_t *spec, double *cumsum);
void spectrum_power_bandwidth(const spectrum_t *spec, double fraction,
                               double *f_low, double *f_high);
double spectrum_thd(const spectrum_t *spec, double fundamental_hz, int num_harmonics);
double spectrum_sinad(const spectrum_t *spec, const double *signal_freqs,
                       size_t num_signals, double bandwidth_hz);
fft_complex_t spectrum_interpolate(const fft_complex_t *X, size_t N,
                                     double freq, double fs);

void fft_log_freq_axis(double *freqs, size_t num_bins, double f_min, double f_max);
void fft_spectrum_to_log_bands(const spectrum_t *linear_spec,
                                 double *log_bands, size_t num_bands,
                                 double f_min, double f_max);

#ifdef __cplusplus
}
#endif

#endif /* FFT_CORE_H */
