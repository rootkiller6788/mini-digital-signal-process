/**
 * @file    multirate_core.c
 * @brief   Core Multirate DSP Implementation — L1-L4 Operations
 *
 * @details Implements fundamental multirate operations: downsampling,
 *          upsampling (zero-insertion, ZOH, linear), polyphase decomposition,
 *          Noble identity verification, filter specification utilities,
 *          and rational SRC ratio initialization.
 *
 * Knowledge covered:
 *   L1: Downsample, upsample (3 forms), polyphase decomposition
 *   L2: Noble identity verification
 *   L3: Polyphase mathematical equivalence
 *   L4: Filter order estimation (Kaiser formula)
 *
 * Reference: Oppenheim & Schafer (2010), Ch.4.
 *            Vaidyanathan (1993), Ch.4.
 *            Crochiere & Rabiner (1983), Ch.2-3.
 */

#include "multirate_core.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ─── Internal helpers ──────────────────────────────────────────────────── */

static void* safe_malloc(size_t sz) {
    void *p = malloc(sz);
    if (!p) { fprintf(stderr, "multirate_core: malloc(%zu) failed\n", sz); abort(); }
    return p;
}

static double* safe_calloc_double(size_t n) {
    double *p = (double*)calloc(n, sizeof(double));
    if (!p) { fprintf(stderr, "multirate_core: calloc(%zu) failed\n", n); abort(); }
    return p;
}

/** Compute gcd of two positive integers (Euclidean algorithm) */
static uint32_t gcd_u32(uint32_t a, uint32_t b) {
    while (b != 0) {
        uint32_t t = b;
        b = a % b;
        a = t;
    }
    return a;
}

/* ─── L1: Direct Downsampling ────────────────────────────────────────────── */

/**
 * y[n] = x[n * M]
 *
 * Downsampling by M reduces the sample rate by factor M.
 * This is lossy if signal bandwidth exceeds pi/M (aliasing).
 * Caller must apply anti-aliasing filter before downsampling.
 *
 * Boundary: returns length floor(N/M). If N < M, returns empty.
 */
double* downsample_direct(const double *x, size_t N, uint32_t M, size_t *out_len)
{
    if (!x || N == 0 || M == 0) {
        if (out_len) *out_len = 0;
        return NULL;
    }

    size_t out_N = N / (size_t)M;
    if (out_N == 0) {
        if (out_len) *out_len = 0;
        return NULL;
    }

    double *y = (double*)safe_malloc(out_N * sizeof(double));
    for (size_t i = 0; i < out_N; i++) {
        y[i] = x[i * (size_t)M];
    }

    if (out_len) *out_len = out_N;
    return y;
}

/* ─── L1: Zero-Insertion Upsampling ──────────────────────────────────────── */

/**
 * y[n] = x[n/L] if n mod L == 0, else 0
 *
 * This is the canonical upsampling: insert L-1 zeros between each sample.
 * Creates spectral images at multiples of the original sampling rate.
 * An interpolation filter (lowpass with cutoff pi/L) follows to remove images.
 */
double* upsample_zero_insert(const double *x, size_t N, uint32_t L, size_t *out_len)
{
    if (!x || N == 0 || L == 0) {
        if (out_len) *out_len = 0;
        return NULL;
    }

    size_t out_N = N * (size_t)L;
    if (out_N == 0) {
        if (out_len) *out_len = 0;
        return NULL;
    }

    double *y = (double*)calloc(out_N, sizeof(double));
    if (!y) { fprintf(stderr, "upsample_zero_insert: calloc failed\n"); abort(); }

    for (size_t i = 0; i < N; i++) {
        y[i * (size_t)L] = x[i];
    }

    if (out_len) *out_len = out_N;
    return y;
}

/* ─── L1: Zero-Order Hold Upsampling ─────────────────────────────────────── */

/**
 * Each input sample is held (repeated) L times.
 * ZOH is equivalent to: upsample by L (zero-insert), then filter with
 * rectangular window of length L (moving average).
 *
 * Frequency response: H(f) = sinc(L*f/fs) * e^{-j*pi*(L-1)*f/fs}
 *
 * ZOH is a simple but imperfect interpolation: it introduces sin(x)/x
 * droop. For high-quality SRC, use linear, cubic, or polyphase FIR.
 */
double* upsample_zero_order_hold(const double *x, size_t N, uint32_t L, size_t *out_len)
{
    if (!x || N == 0 || L == 0) {
        if (out_len) *out_len = 0;
        return NULL;
    }

    size_t out_N = N * (size_t)L;
    double *y = (double*)safe_malloc(out_N * sizeof(double));

    for (size_t i = 0; i < N; i++) {
        double val = x[i];
        size_t base = i * (size_t)L;
        for (uint32_t j = 0; j < L; j++) {
            y[base + j] = val;
        }
    }

    if (out_len) *out_len = out_N;
    return y;
}

/* ─── L1: Linear Interpolation Upsampling ────────────────────────────────── */

/**
 * Linear interpolation between successive input samples:
 * For each interval [x[n], x[n+1]], compute L-1 intermediate points.
 *
 * Result: y[n*L + k] = x[n] + (k/L) * (x[n+1] - x[n]) for k=0..L-1
 *
 * This corresponds to convolution with triangular kernel of width 2L.
 * Better than ZOH: zero at multiple of output rate, -26 dB first sidelobe.
 * Still not ideal: use polyphase FIR for highest quality.
 *
 * Formula derived from Lagrange interpolation of degree 1.
 */
double* upsample_linear(const double *x, size_t N, uint32_t L, size_t *out_len)
{
    if (!x || N < 2 || L < 2) {
        /* Degenerate: copy input for L=1 or single sample */
        if (N == 1 && L >= 1) {
            return upsample_zero_order_hold(x, N, L, out_len);
        }
        if (out_len) *out_len = 0;
        return NULL;
    }

    /* Output: L*(N-1) + 1 points */
    size_t out_N = (size_t)L * (N - 1) + 1;
    double *y = (double*)safe_malloc(out_N * sizeof(double));

    for (size_t i = 0; i < N - 1; i++) {
        double x0 = x[i];
        double x1 = x[i + 1];
        for (uint32_t k = 0; k < L; k++) {
            double frac = (double)k / (double)L;
            y[i * L + k] = x0 + frac * (x1 - x0);
        }
    }
    /* Last point */
    y[out_N - 1] = x[N - 1];

    if (out_len) *out_len = out_N;
    return y;
}

/* ─── L1: Rational SRC Ratio ─────────────────────────────────────────────── */

/**
 * Initialize a rational SRC ratio L/M.
 * Computes gcd for reduced form and all derived rates.
 *
 * gcd(L, M) is used to simplify polyphase buffer management:
 * the intermediate rate = L * fs_in can be reduced in practice
 * by skipping common factors.
 */
src_ratio_t src_ratio_init(uint32_t L, uint32_t M, double fs_in)
{
    src_ratio_t ratio;
    memset(&ratio, 0, sizeof(ratio));

    if (L == 0 || M == 0 || fs_in <= 0.0) return ratio;

    ratio.L = L;
    ratio.M = M;
    ratio.gcd_LM = gcd_u32(L, M);
    ratio.ratio = (double)L / (double)M;
    ratio.input_rate_hz = fs_in;
    ratio.intermediate_rate_hz = fs_in * (double)L;
    ratio.output_rate_hz = fs_in * (double)L / (double)M;

    return ratio;
}

/* ─── L2: Prime Factorization ────────────────────────────────────────────── */

/**
 * Factor an integer into its prime factors.
 * Used for determining optimal multistage decomposition.
 *
 * Algorithm: Trial division up to sqrt(n).
 * For n ≤ 2^32-1, at most 32 factors.
 */
uint32_t prime_factorize(uint32_t n, uint32_t *factors)
{
    if (!factors || n < 2) return 0;

    uint32_t count = 0;
    uint32_t m = n;

    /* Factor out 2 */
    while (m % 2 == 0) {
        factors[count++] = 2;
        m /= 2;
    }

    /* Odd factors */
    for (uint32_t d = 3; d * d <= m; d += 2) {
        while (m % d == 0) {
            factors[count++] = d;
            m /= d;
        }
    }

    /* Remaining prime */
    if (m > 1) {
        factors[count++] = m;
    }

    return count;
}

/* ─── L2: Optimal Multistage Factors ──────────────────────────────────────── */

/**
 * Determine optimal multistage decimation factors.
 *
 * Rule (Crochiere-Rabiner 1983): For minimum computation,
 * order stages by decreasing prime factor. Larger decimation
 * at higher rates means more aliasing protection needed,
 * but the filter runs at a higher rate → longer filter.
 *
 * Optimizing: group primes so that stages have similar transition
 * bandwidths, balancing filter lengths.
 *
 * For simplicity, we take each prime factor as its own stage,
 * ordered smallest to largest (most efficient for decimation).
 */
uint32_t multistage_factors(uint32_t M, uint32_t *factors)
{
    if (!factors || M < 2) return 0;

    uint32_t primes[32];
    uint32_t n_primes = prime_factorize(M, primes);

    if (n_primes == 0) return 0;

    /* Sort ascending for multistage optimality (small first is better:
       the filter with smallest transition runs at highest rate) */
    for (uint32_t i = 0; i < n_primes; i++) {
        for (uint32_t j = i + 1; j < n_primes; j++) {
            if (primes[i] > primes[j]) {
                uint32_t tmp = primes[i];
                primes[i] = primes[j];
                primes[j] = tmp;
            }
        }
    }

    /* Copy to output reversed (largest decimation first for efficiency) */
    for (uint32_t i = 0; i < n_primes; i++) {
        factors[i] = primes[n_primes - 1 - i];
    }

    return n_primes;
}

/* ─── L3: Polyphase Decomposition ────────────────────────────────────────── */

/**
 * Type-I polyphase decomposition of FIR filter h[n]:
 *   e_k[n] = h[k + n * M]  for k = 0..M-1, n = 0..ceil((N-k)/M)-1
 *
 * This is the fundamental mathematical structure of multirate DSP.
 * It enables moving filtering after decimation (Noble Identity I).
 *
 * For a filter of length N and M branches:
 *   branch_len = ceil(N / M)
 *   Each branch k has the original samples h[k], h[k+M], h[k+2M], ...
 */
polyphase_decomp_t polyphase_decomp_create(const double *h, uint32_t N, uint32_t M)
{
    polyphase_decomp_t poly;
    memset(&poly, 0, sizeof(poly));

    if (!h || N == 0 || M == 0) return poly;

    poly.M = M;
    poly.original_len = N;
    poly.branch_len = (N + M - 1) / M;  /* ceil division */

    poly.branches = (double**)safe_malloc(M * sizeof(double*));
    for (uint32_t k = 0; k < M; k++) {
        poly.branches[k] = (double*)calloc(poly.branch_len, sizeof(double));
        if (!poly.branches[k]) {
            fprintf(stderr, "polyphase_decomp_create: calloc failed\n"); abort();
        }
        for (uint32_t n = 0; n < poly.branch_len; n++) {
            uint32_t idx = k + n * M;
            if (idx < N) {
                poly.branches[k][n] = h[idx];
            }
        }
    }

    return poly;
}

/* ─── L3: Polyphase Decimation ───────────────────────────────────────────── */

/**
 * Polyphase decimation — the efficient implementation of
 * filter + decimate-by-M (Noble Identity I).
 *
 * Direct method: for each output sample m:
 *   y[m] = sum_{k=0}^{N-1} h[k] * x[m*M - k]   (N mults per output)
 *
 * Polyphase method: decompose into M branches, each at 1/M rate:
 *   y[m] = sum_{r=0}^{M-1} sum_{n} e_r[n] * x[(m-n)*M - r]
 *
 * Each output sample costs ~ N/M mults (M times fewer!).
 *
 * This is the canonical Noble Identity I application:
 *   (decimate M){H(z)} = E_0(z^M)(decimate M)
 * where the polyphase branches process at the (slower) output rate.
 */
double* polyphase_decimate(const polyphase_decomp_t *poly,
                            const double *x, size_t N_in,
                            uint32_t M, size_t *out_len)
{
    if (!poly || !x || N_in == 0 || M == 0) {
        if (out_len) *out_len = 0;
        return NULL;
    }

    /* Number of output samples */
    uint32_t branch_len = poly->branch_len;
    size_t expected_out = (N_in + (size_t)M - 1 - (size_t)branch_len) / (size_t)M;
    if (expected_out == 0 || expected_out > N_in) {
        if (out_len) *out_len = 0;
        return NULL;
    }

    double *y = safe_calloc_double(expected_out);

    for (size_t m = 0; m < expected_out; m++) {
        double sum = 0.0;
        size_t base_idx = m * (size_t)M;
        for (uint32_t k = 0; k < M; k++) {
            for (uint32_t n = 0; n < branch_len; n++) {
                /* Input index: x[m*M - n*M - k] = x[(m-n)*M - k] */
                if (n <= m) {
                    size_t idx = base_idx - (size_t)n * (size_t)M - (size_t)k;
                    if (idx < N_in) {
                        sum += poly->branches[k][n] * x[idx];
                    }
                }
            }
        }
        y[m] = sum;
    }

    if (out_len) *out_len = expected_out;
    return y;
}

/* ─── L3: Polyphase Interpolation ────────────────────────────────────────── */

/**
 * Polyphase interpolation — efficient implementation of
 * upsample-by-L + filter (Noble Identity II).
 *
 * Direct method: zero-insert then filter at high rate:
 *   O(L * N_in * N_proto) operations
 *
 * Polyphase method: compute L polyphase outputs at low rate:
 *   For each input sample n:
 *     For each polyphase branch k (0..L-1):
 *       y[n*L + k] = sum_{i} e_k[i] * x[n - i]
 *   O(L * N_in * N_proto/L) = O(N_in * N_proto) → L times fewer!
 *
 * The commutator cycles through L branches at the output rate.
 */
double* polyphase_interpolate(const polyphase_decomp_t *poly,
                               const double *x, size_t N_in,
                               uint32_t L, size_t *out_len)
{
    if (!poly || !x || N_in == 0 || L == 0) {
        if (out_len) *out_len = 0;
        return NULL;
    }

    uint32_t branch_len = poly->branch_len;
    size_t N_out = N_in * (size_t)L;
    double *y = safe_calloc_double(N_out);

    for (size_t n = 0; n < N_in; n++) {
        size_t out_base = n * (size_t)L;
        for (uint32_t k = 0; k < L; k++) {
            /* Output y[n*L + k] uses branch k */
            double sum = 0.0;
            for (uint32_t i = 0; i < branch_len; i++) {
                /* poly branch k, tap i * x[n - i] */
                if (i <= n) {
                    sum += poly->branches[k][i] * x[n - i];
                }
            }
            y[out_base + k] = sum;
        }
    }

    if (out_len) *out_len = N_out;
    return y;
}

void polyphase_decomp_free(polyphase_decomp_t *poly)
{
    if (!poly) return;
    if (poly->branches) {
        for (uint32_t k = 0; k < poly->M; k++) {
            free(poly->branches[k]);
        }
        free(poly->branches);
    }
    memset(poly, 0, sizeof(*poly));
}

/* ─── L2: Noble Identity Verification ────────────────────────────────────── */

/**
 * Noble Identity I: (decimate M){filter h} == {polyphase E_0(z^M)}(decimate M)
 *
 * We verify by computing both paths and comparing:
 * Path A: filter x with h (full rate FIR), then decimate by M
 * Path B: polyphase decimation using Noble identity
 *
 * The two should produce identical (to FP precision) results.
 * This is not an approximation — it's an exact mathematical identity.
 */
noble_identity_result_t noble_identity_verify_decim(const double *h, uint32_t N,
                                                       uint32_t M,
                                                       const double *x, size_t N_sig)
{
    noble_identity_result_t result;
    memset(&result, 0, sizeof(result));
    result.rate_factor = M;

    if (!h || N == 0 || M == 0 || !x || N_sig == 0) return result;

    /* Path A: Direct filter + decimate */
    /* Filter first */
    size_t Ny = N_sig;  /* full-rate output length */
    double *filtered = safe_calloc_double(Ny);
    /* Simple FIR convolution */
    for (size_t i = 0; i < Ny; i++) {
        double sum = 0.0;
        for (uint32_t k = 0; k < N; k++) {
            if (i >= (size_t)k) {
                sum += h[k] * x[i - k];
            }
        }
        filtered[i] = sum;
    }

    /* Then decimate */
    size_t len_a;
    double *y_a = downsample_direct(filtered, Ny, M, &len_a);
    free(filtered);

    /* Path B: Polyphase decimation */
    polyphase_decomp_t poly = polyphase_decomp_create(h, N, M);
    size_t len_b;
    double *y_b = polyphase_decimate(&poly, x, N_sig, M, &len_b);

    /* Compare */
    if (y_a && y_b && len_a == len_b && len_a > 0) {
        double max_err = 0.0;
        double sum_sq_err = 0.0;
        for (size_t i = 0; i < len_a; i++) {
            double err = fabs(y_a[i] - y_b[i]);
            if (err > max_err) max_err = err;
            sum_sq_err += err * err;
        }
        result.time_err = sqrt(sum_sq_err / (double)len_a);
        result.is_verified = (max_err < 1e-10) ? 1 : 0;
    }

    free(y_a);
    free(y_b);
    polyphase_decomp_free(&poly);

    return result;
}

/**
 * Noble Identity II: (interpolate L){filter h} == H(z^L)(interpolate L)
 *
 * Path A: upsample by L (zero-insert), then filter
 * Path B: filter with H(z^L) at low rate, then upsample
 *
 * Since H(z^L) has L-1 zero samples between each coefficient,
 * it's equivalent to polyphase interpolation.
 */
noble_identity_result_t noble_identity_verify_interp(const double *h, uint32_t N,
                                                        uint32_t L,
                                                        const double *x, size_t N_sig)
{
    noble_identity_result_t result;
    memset(&result, 0, sizeof(result));
    result.rate_factor = L;

    if (!h || N == 0 || L == 0 || !x || N_sig == 0) return result;

    /* Path A: Upsample then filter */
    size_t len_up;
    double *x_up = upsample_zero_insert(x, N_sig, L, &len_up);
    if (!x_up) return result;

    /* Filter upsampled signal (direct FIR) */
    double *y_a = safe_calloc_double(len_up);
    for (size_t i = 0; i < len_up; i++) {
        double sum = 0.0;
        for (uint32_t k = 0; k < N; k++) {
            if (i >= (size_t)k) {
                sum += h[k] * x_up[i - k];
            }
        }
        y_a[i] = sum;
    }
    free(x_up);

    /* Path B: Polyphase interpolation */
    polyphase_decomp_t poly = polyphase_decomp_create(h, N, L);
    size_t len_b;
    double *y_b = polyphase_interpolate(&poly, x, N_sig, L, &len_b);

    /* Compare */
    if (y_a && y_b && len_b > 0) {
        size_t min_len = (len_up < len_b) ? len_up : len_b;
        double max_err = 0.0;
        double sum_sq_err = 0.0;
        for (size_t i = 0; i < min_len; i++) {
            double err = fabs(y_a[i] - y_b[i]);
            if (err > max_err) max_err = err;
            sum_sq_err += err * err;
        }
        result.time_err = sqrt(sum_sq_err / (double)min_len);
        result.is_verified = (max_err < 1e-10) ? 1 : 0;
    }

    free(y_a);
    free(y_b);
    polyphase_decomp_free(&poly);

    return result;
}

/* ─── L4: Kaiser Filter Order Estimation ─────────────────────────────────── */

/**
 * Estimate FIR filter length using Kaiser's formula:
 *
 *   N ≈ (-20*log10(sqrt(delta_p*delta_s)) - 13) / (14.6 * delta_f/fs) + 1
 *
 * where:
 *   delta_p = passband ripple (linear)
 *   delta_s = stopband attenuation (linear)
 *   delta_f = f_stop - f_pass (transition width in Hz)
 *
 * This formula comes from Kaiser's approximation of the I0-sinh window
 * function and is accurate to within ~5% for most practical designs.
 *
 * Reference: Kaiser, J.F., "Nonrecursive Digital Filter Design Using
 * the I0-sinh Window Function", Proc. IEEE ISCAS, 1974.
 */
uint32_t kaiser_filter_order_estimate(const multirate_filter_spec_t *spec)
{
    if (!spec || spec->f_stop_norm <= spec->f_pass_norm) return 0;

    double tw = spec->f_stop_norm - spec->f_pass_norm;  /* normalized transition width */
    if (tw <= 0.0) return 0;

    /* Use astop_db for the estimate (more reliable than individual deltas) */
    double atten = spec->astop_db;
    double N_est;

    if (atten <= 21.0) {
        N_est = 1.0 / tw;  /* Simple for modest attenuation */
    } else if (atten <= 50.0) {
        N_est = (atten - 7.95) / (14.36 * tw);
    } else {
        /* Kaiser's formula for high attenuation */
        N_est = (atten - 7.95) / (14.36 * tw);
    }

    /* Round up to next odd integer for linear-phase Type I FIR */
    uint32_t order = (uint32_t)ceil(N_est);
    if (order % 2 == 0) order++;  /* Make odd for Type I */

    return (order < 3) ? 3 : order;
}

/* ─── L5: Kaiser-Windowed FIR Lowpass ────────────────────────────────────── */

/**
 * Design a Kaiser-windowed lowpass FIR filter.
 *
 * Procedure:
 * 1. Compute ideal lowpass impulse response:
 *      h_ideal[n] = sin(w_c*(n-alpha)) / (pi*(n-alpha))  for n != alpha
 *      h_ideal[alpha] = w_c / pi                          for n == alpha
 *    where w_c = 2*pi*(f_pass + f_stop)/2  (center of transition)
 *    and alpha = (N-1)/2 (group delay)
 * 2. Apply Kaiser window w[n] = I0(beta*sqrt(1-(2n/(N-1) - 1)^2)) / I0(beta)
 * 3. Normalize for unity gain at DC
 *
 * The I0(x) Bessel function is computed via series expansion.
 */
/* I0(x) Bessel function (modified, first kind, order 0) via series */
static double bessel_i0(double x)
{
    double sum = 1.0;
    double term = 1.0;
    double x2 = x * x / 4.0;

    for (int k = 1; k <= 25; k++) {
        term *= x2 / (double)(k * k);
        sum += term;
        if (term < 1e-15 * sum) break;
    }

    return sum;
}

/**
 * Compute Kaiser window parameter beta from stopband attenuation.
 *
 * Empirical formula from Kaiser (1974):
 *   beta = 0          if A <= 21 dB
 *   beta = 0.5842*(A-21)^0.4 + 0.07886*(A-21)   if 21 < A <= 50
 *   beta = 0.1102*(A-8.7)                         if A > 50
 */
static double kaiser_beta_from_atten(double astop_db)
{
    if (astop_db <= 21.0) return 0.0;
    if (astop_db <= 50.0) {
        return 0.5842 * pow(astop_db - 21.0, 0.4) + 0.07886 * (astop_db - 21.0);
    }
    return 0.1102 * (astop_db - 8.7);
}

void fir_lowpass_kaiser(const multirate_filter_spec_t *spec, double *h, uint32_t N)
{
    if (!spec || !h || N == 0) return;

    double f_center = 0.5 * (spec->f_pass_norm + spec->f_stop_norm);
    double wc = 2.0 * M_PI * f_center;  /* cutoff angular frequency */
    double alpha = (double)(N - 1) / 2.0;
    double beta = kaiser_beta_from_atten(spec->astop_db);
    double i0_beta = bessel_i0(beta);

    for (uint32_t n = 0; n < N; n++) {
        /* Ideal lowpass: sinc */
        double dn = (double)n - alpha;
        double h_ideal;
        if (fabs(dn) < 1e-12) {
            h_ideal = wc / M_PI;
        } else {
            h_ideal = sin(wc * dn) / (M_PI * dn);
        }

        /* Kaiser window */
        double ratio = 2.0 * (double)n / (double)(N - 1) - 1.0;
        double arg = beta * sqrt(1.0 - ratio * ratio);
        double window = bessel_i0(arg) / i0_beta;

        h[n] = h_ideal * window;
    }

    /* Normalize for unity DC gain */
    double dc_gain = 0.0;
    for (uint32_t n = 0; n < N; n++) {
        dc_gain += h[n];
    }
    if (dc_gain > 1e-30) {
        for (uint32_t n = 0; n < N; n++) {
            h[n] /= dc_gain;
        }
    }
}

/* ─── FIR Convolution (Basic) ────────────────────────────────────────────── */

/**
 * Direct-form FIR convolution: y[n] = sum_{k=0}^{N-1} h[k] * x[n-k]
 * This is the reference implementation — not optimized for speed,
 * but essential for verification and teaching.
 */
void fir_conv_direct(const double *h, uint32_t N,
                      const double *x, size_t N_in, double *y)
{
    if (!h || !x || !y || N == 0 || N_in == 0) return;

    for (size_t i = 0; i < N_in; i++) {
        double sum = 0.0;
        for (uint32_t k = 0; k < N; k++) {
            if (i >= (size_t)k) {
                sum += h[k] * x[i - k];
            }
        }
        y[i] = sum;
    }
}

/* ─── Direct FIR Decimation ──────────────────────────────────────────────── */

/**
 * Naive FIR filter + decimate: compute full-rate filter output,
 * then keep every M-th sample.
 * Used only for verification; use polyphase_decimate in practice.
 *
 * Complexity: O(N * N_in) — wasteful because (M-1)/M of computations
 * are discarded.
 */
double* fir_decimate_direct(const double *h, uint32_t N, uint32_t M,
                             const double *x, size_t N_in, size_t *out_len)
{
    if (!h || !x || N == 0 || M == 0 || N_in == 0) {
        if (out_len) *out_len = 0;
        return NULL;
    }

    size_t Ny = N_in;
    double *y_full = safe_calloc_double(Ny);
    fir_conv_direct(h, N, x, N_in, y_full);

    return downsample_direct(y_full, Ny, M, out_len);
}

/* ─── Direct FIR Interpolation ───────────────────────────────────────────── */

/**
 * Naive upsampling + filter: zero-insert then filter at high rate.
 * Used only for verification; use polyphase_interpolate in practice.
 *
 * Complexity: O(L * N * N_in) — majority of operations multiply zero.
 */
double* fir_interpolate_direct(const double *h, uint32_t N, uint32_t L,
                                const double *x, size_t N_in, size_t *out_len)
{
    if (!h || !x || N == 0 || L == 0 || N_in == 0) {
        if (out_len) *out_len = 0;
        return NULL;
    }

    size_t len_up;
    double *x_up = upsample_zero_insert(x, N_in, L, &len_up);
    if (!x_up) {
        if (out_len) *out_len = 0;
        return NULL;
    }

    double *y = safe_calloc_double(len_up);
    fir_conv_direct(h, N, x_up, len_up, y);
    free(x_up);

    if (out_len) *out_len = len_up;
    return y;
}

/* ─── Memory Management ──────────────────────────────────────────────────── */

void src_quality_free(src_quality_t *q) {
    /* Nothing heap-allocated in src_quality_t */
    if (q) memset(q, 0, sizeof(*q));
}

void signal_buffer_free(signal_buffer_t *buf) {
    if (buf) {
        free(buf->data);
        memset(buf, 0, sizeof(*buf));
    }
}

void subband_signal_free(subband_signal_t *sb) {
    if (sb) {
        if (sb->subbands) {
            for (uint32_t i = 0; i < sb->M; i++) {
                free(sb->subbands[i]);
            }
            free(sb->subbands);
        }
        memset(sb, 0, sizeof(*sb));
    }
}

void multistage_decimator_free(multistage_decimator_t *md) {
    if (md) {
        if (md->stages) {
            for (uint32_t i = 0; i < md->num_stages; i++) {
                free(md->stages[i].filter_coeffs);
            }
            free(md->stages);
        }
        memset(md, 0, sizeof(*md));
    }
}

void multistage_interpolator_free(multistage_interpolator_t *mi) {
    if (mi) {
        if (mi->stages) {
            for (uint32_t i = 0; i < mi->num_stages; i++) {
                free(mi->stages[i].filter_coeffs);
            }
            free(mi->stages);
        }
        memset(mi, 0, sizeof(*mi));
    }
}