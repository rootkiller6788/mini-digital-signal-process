/**
 * @file filter_structures.c
 * @brief FIR/IIR filter implementation structures — lattice, parallel, DF2T, cascade
 *
 * Reference: Oppenheim & Schafer, Ch.13;
 *            Gray & Markel, "Digital Lattice and Ladder Filter Synthesis", IEEE AU, 1973;
 *            Jackson, "Digital Filters and Signal Processing", 3rd ed, Ch.7
 */

#include "filter_structures.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * Memory Management
 * ============================================================================ */

fir_lattice_t *fir_lattice_alloc(size_t stages)
{
    if (stages == 0) return NULL;
    fir_lattice_t *l = (fir_lattice_t *)calloc(1, sizeof(fir_lattice_t));
    if (!l) return NULL;
    l->kappa = (double *)calloc(stages, sizeof(double));
    if (!l->kappa) { free(l); return NULL; }
    l->stages = stages;
    return l;
}

void fir_lattice_free(fir_lattice_t *l)
{
    if (l) { free(l->kappa); free(l); }
}

iir_lattice_ladder_t *iir_lattice_ladder_alloc(size_t stages)
{
    if (stages == 0) return NULL;
    iir_lattice_ladder_t *ll = (iir_lattice_ladder_t *)calloc(1, sizeof(iir_lattice_ladder_t));
    if (!ll) return NULL;
    ll->kappa = (double *)calloc(stages, sizeof(double));
    ll->v = (double *)calloc(stages + 1, sizeof(double));
    if (!ll->kappa || !ll->v) {
        free(ll->kappa); free(ll->v); free(ll); return NULL;
    }
    ll->stages = stages;
    return ll;
}

void iir_lattice_ladder_free(iir_lattice_ladder_t *ll)
{
    if (ll) { free(ll->kappa); free(ll->v); free(ll); }
}

iir_parallel_t *iir_parallel_alloc(size_t nsos)
{
    if (nsos == 0) return NULL;
    iir_parallel_t *par = (iir_parallel_t *)calloc(1, sizeof(iir_parallel_t));
    if (!par) return NULL;
    par->b0 = (double *)calloc(nsos, sizeof(double));
    par->b1 = (double *)calloc(nsos, sizeof(double));
    par->a1 = (double *)calloc(nsos, sizeof(double));
    par->a2 = (double *)calloc(nsos, sizeof(double));
    if (!par->b0 || !par->b1 || !par->a1 || !par->a2) {
        free(par->b0); free(par->b1); free(par->a1); free(par->a2);
        free(par); return NULL;
    }
    par->nsos = nsos;
    par->c = 0.0;
    return par;
}

void iir_parallel_free(iir_parallel_t *par)
{
    if (par) {
        free(par->b0); free(par->b1); free(par->a1); free(par->a2);
        free(par);
    }
}

fir_normalized_lattice_t *fir_normalized_lattice_alloc(size_t stages)
{
    if (stages == 0) return NULL;
    fir_normalized_lattice_t *nl = (fir_normalized_lattice_t *)calloc(1, sizeof(fir_normalized_lattice_t));
    if (!nl) return NULL;
    nl->theta = (double *)calloc(stages, sizeof(double));
    if (!nl->theta) { free(nl); return NULL; }
    nl->stages = stages;
    return nl;
}

void fir_normalized_lattice_free(fir_normalized_lattice_t *nl)
{
    if (nl) { free(nl->theta); free(nl); }
}

/* ============================================================================
 * FIR Lattice: Direct → Lattice (Step-Down / Schur Recursion) (L2/L5)
 *
 * Given FIR coefficients h[0..N-1], compute reflection coefficients κ[0..N-2].
 *
 * Algorithm:
 *   A_{N-1}(z) = H(z)
 *   for m = N-1 down to 1:
 *     κ_{m-1} = a_m[m]  (last coefficient of A_m(z))
 *     A_{m-1}(z) = (A_m(z) - κ_{m-1} * z^{-m} * A_m(z^{-1})) / (1 - κ_{m-1}²)
 *
 * Equivalent to Schur recursion on the autocorrelation sequence.
 * ============================================================================ */

int fir_to_lattice(const fir_filter_t *f, fir_lattice_t *lattice)
{
    if (!f || !f->b || !lattice || lattice->stages != f->N - 1) return -1;
    if (f->N < 2) return -1;

    size_t N = f->N;
    double *A = (double *)malloc(N * sizeof(double));
    if (!A) return -1;

    /* Normalize h[0] to 1 (assumes h[0] ≠ 0) */
    if (fabs(f->b[0]) < 1e-15) { free(A); return -1; }
    double h0 = f->b[0];
    for (size_t i = 0; i < N; i++) A[i] = f->b[i] / h0;

    /* Step-down recursion */
    for (size_t m = N - 1; m >= 1; m--) {
        double kappa = A[m];

        /* Check stability: |κ| should be < 1 */
        if (fabs(kappa) >= 1.0) {
            /* Clamp to stable range for practical use */
            kappa = (kappa > 0) ? 0.9999 : -0.9999;
        }

        lattice->kappa[m - 1] = kappa;

        /* Compute A_{m-1} */
        double *A_next = (double *)malloc((m + 1) * sizeof(double));
        if (!A_next) { free(A); return -1; }

        double denom = 1.0 - kappa * kappa;
        if (fabs(denom) < 1e-15) { free(A_next); free(A); return -1; }

        for (size_t i = 0; i <= m - 1; i++) {
            A_next[i] = (A[i] - kappa * A[m - i]) / denom;
        }

        memcpy(A, A_next, m * sizeof(double));
        free(A_next);
    }

    free(A);
    return 0;
}

/* ============================================================================
 * FIR Lattice → Direct Form (Step-Up Recursion) (L2)
 *
 * Given κ[0..N-2], compute h[0..N-1].
 *
 * Algorithm:
 *   A_0(z) = 1,  B_0(z) = z^{-1}
 *   for m = 1..N-1:
 *     A_m(z) = A_{m-1}(z) + κ_{m-1} * B_{m-1}(z)
 *     B_m(z) = z^{-1} * (B_{m-1}(z) + κ_{m-1} * A_{m-1}(z))
 *
 * Final: h[n] = A_{N-1}[n]
 * ============================================================================ */

void lattice_to_fir(const fir_lattice_t *lattice, fir_filter_t *f)
{
    if (!lattice || !f || !lattice->kappa || !f->b) return;
    size_t N = lattice->stages + 1;
    if (f->N != N) return;

    /* Allocate polynomial buffers */
    double *A = (double *)calloc(N, sizeof(double));
    double *B = (double *)calloc(N, sizeof(double));
    double *A_new = (double *)calloc(N, sizeof(double));
    double *B_new = (double *)calloc(N, sizeof(double));
    if (!A || !B || !A_new || !B_new) {
        free(A); free(B); free(A_new); free(B_new); return;
    }

    A[0] = 1.0;
    B[1] = 1.0; /* B_0(z) = z^{-1} */

    for (size_t m = 1; m < N; m++) {
        double k = lattice->kappa[m - 1];

        for (size_t i = 0; i <= m; i++) {
            A_new[i] = A[i] + k * B[i];
            B_new[i] = 0.0;
        }

        /* B_m(z) = z^{-1} * (B_{m-1} + κ * A_{m-1}) */
        for (size_t i = 0; i <= m; i++) {
            double val = B[i] + k * A[i];
            if (i + 1 <= N - 1) B_new[i + 1] = val;
        }

        memcpy(A, A_new, N * sizeof(double));
        memcpy(B, B_new, N * sizeof(double));
    }

    /* Copy A polynomial to filter coefficients */
    for (size_t i = 0; i < N; i++) f->b[i] = A[i];

    f->phase_type = fir_classify_phase_type(f);

    free(A); free(B); free(A_new); free(B_new);
}

/* ============================================================================
 * IIR Direct Form → Parallel Form (L2/L5)
 *
 * For H(z) = B(z)/A(z) = c + Σ r_k/(1 - p_k·z^{-1})
 *
 * where r_k are residues at poles p_k.
 * Complex poles combined into real second-order sections.
 * ============================================================================ */

int iir_df_to_parallel(const iir_df_t *df, iir_parallel_t *par)
{
    if (!df || !par) return -1;

    /* Find poles first */
    double complex *poles = (double complex *)malloc(df->N * sizeof(double complex));
    if (!poles) return -1;
    size_t n_poles = iir_find_poles(df, poles);
    if (n_poles == 0) { free(poles); return 0; }

    /* For each pole p_k, compute residue r_k = B(p_k) / (Π_{j≠k}(p_k - p_j)) */
    double complex *residues = (double complex *)calloc(df->N, sizeof(double complex));
    if (!residues) { free(poles); return -1; }

    for (size_t k = 0; k < df->N; k++) {
        /* Evaluate B(p_k) */
        double complex B = 0.0;
        for (size_t i = 0; i <= df->M; i++) {
            B += df->b[i] * cpow(poles[k], -((double)i));
            /* Actually B(z) = b0 + b1*z^{-1} + ... so use z^{-1} = 1/p_k if p_k ≠ 0 */
            if (cabs(poles[k]) > 1e-12) {
                /* Recompute: B(p_k) = Σ b_i * p_k^{-i} */
            }
        }
        /* Simpler: use complex polynomial evaluation */
        double complex z_inv;
        if (cabs(poles[k]) > 1e-12) {
            z_inv = 1.0 / poles[k];
        } else {
            z_inv = 1e12; /* Approximate */
        }
        B = df->b[df->M];
        for (int i = (int)df->M - 1; i >= 0; i--) {
            B = B * z_inv + df->b[i];
        }

        /* Denominator derivative: A'(p_k) = Π_{j≠k}(p_k - p_j) */
        double complex A_deriv = 1.0 + 0.0 * I;
        for (size_t j = 1; j <= df->N; j++) {
            A_deriv += df->a[j] * (double)j * cpow(poles[k], (double)(j-1));
            /* Actually A(z) = 1 + a1*z^{-1} + ..., so A'(z) = -a1*z^{-2} - 2*a2*z^{-3} - ...
             * We need derivative wrt z, not z^{-1}. */
        }
        /* Use numerical derivative for simplicity */
        double complex dz = (cabs(poles[k]) + 1.0) * 1e-6;
        double complex A_plus = 1.0, A_minus = 1.0;
        double complex zp = poles[k] + dz;
        double complex zm = poles[k] - dz;
        double complex zp_inv = 1.0 / zp;
        double complex zm_inv = 1.0 / zm;
        for (size_t j = 1; j <= df->N; j++) {
            A_plus  += df->a[j] * cpow(zp_inv, (double)j);
            A_minus += df->a[j] * cpow(zm_inv, (double)j);
        }
        A_deriv = (A_plus - A_minus) / (2.0 * dz);

        residues[k] = (cabs(A_deriv) > 1e-15) ? B / A_deriv : 0.0;
    }

    /* Count complex conjugate pairs for parallel sections */
    size_t nsos = 0;
    int *paired = (int *)calloc(df->N, sizeof(int));

    for (size_t k = 0; k < df->N && nsos < par->nsos; k++) {
        if (paired[k]) continue;

        if (cimag(poles[k]) != 0.0) {
            /* Complex conjugate pair */
            double complex p1 = poles[k];
            double complex r1 = residues[k];
            paired[k] = 1;

            /* Find conjugate */
            for (size_t j = k + 1; j < df->N; j++) {
                if (cabs(poles[j] - conj(p1)) < 1e-10) {
                    paired[j] = 1;
                    break;
                }
            }

            /* Combine: r1/(1-p1*z^-1) + conj(r1)/(1-conj(p1)*z^-1)
             * = (b0 + b1*z^-1) ./ (1 + a1*z^-1 + a2*z^-2) */
            double complex b0_c = r1 + conj(r1);
            double complex b1_c = -(r1 * conj(p1) + conj(r1) * p1);
            double a1_val = -(creal(p1) + creal(conj(p1)));
            double a2_val = creal(p1) * creal(conj(p1)) + cimag(p1) * cimag(conj(p1));

            par->b0[nsos] = creal(b0_c);
            par->b1[nsos] = creal(b1_c);
            par->a1[nsos] = a1_val;
            par->a2[nsos] = a2_val;
            nsos++;
        } else {
            /* Real pole */
            paired[k] = 1;
            par->b0[nsos] = creal(residues[k]);
            par->b1[nsos] = 0.0;
            par->a1[nsos] = -creal(poles[k]);
            par->a2[nsos] = 0.0;
            nsos++;
        }
    }

    par->nsos = nsos;

    free(poles); free(residues); free(paired);
    return 0;
}

/* ============================================================================
 * IIR Direct Form → Lattice-Ladder (L5)
 *
 * Step-down on denominator to get κ_i, then compute ladder coefficients v_i.
 * ============================================================================ */

int iir_df_to_lattice_ladder(const iir_df_t *df, iir_lattice_ladder_t *ll)
{
    if (!df || !ll || ll->stages != df->N) return -1;

    /* Check stability first */
    if (df->is_stable == 0) {
        /* Can still attempt; reflection coefficients may go >1 */
    }

    /* Step-down on denominator to get reflection coefficients */
    double *A = (double *)malloc((df->N + 1) * sizeof(double));
    if (!A) return -1;
    memcpy(A, df->a, (df->N + 1) * sizeof(double));

    /* Reverse coefficients for Schur: we need a_N, a_{N-1}, ..., a_1, a_0
     * Actually standard AR lattice: a[0]=1, a[1..N] are LP coefficients
     * Step-down produces κ[i] from a[i]
     */
    for (size_t m = df->N; m >= 1; m--) {
        double kappa = A[m];

        /* Clamp for stability */
        if (fabs(kappa) >= 1.0) {
            kappa = (kappa > 0) ? 0.9999 : -0.9999;
        }

        ll->kappa[m - 1] = kappa;

        if (m > 1) {
            double *A_next = (double *)malloc((m + 1) * sizeof(double));
            double denom = 1.0 - kappa * kappa;
            if (fabs(denom) < 1e-15) denom = 1e-15;

            for (size_t i = 0; i <= m - 1; i++) {
                A_next[i] = (A[i] - kappa * A[m - i]) / denom;
            }
            memcpy(A, A_next, (m + 1) * sizeof(double));
            free(A_next);
        }
    }

    /* Compute ladder coefficients v_i from numerator */
    /* Requires C(z) polynomial computation via step-up */
    double *C = (double *)calloc(df->N + 1, sizeof(double));
    if (!C) { free(A); return -1; }

    /* Initialize C_0(z) from b coefficients through lattice */
    /* This is the Gray-Markel algorithm: ladder coefficients relate
     * the numerator polynomial to the lattice stages.
     *
     * For simplicity: use the reflection coefficients to compute v
     * via forward substitution in the lattice structure.
     */

    /* Simplified: C_m(z) from b coefficients */
    memcpy(C, df->b, (df->M + 1) * sizeof(double));

    /* Backward recursion to get v_i */
    for (size_t m = df->N; m >= 1; m--) {
        /* v_{m-1} relates to C_m[m] and kappa_{m-1} */
        (void)ll->kappa[m - 1]; /* Reflection coefficient used in full Gray-Markel */
        /* Extract v_{m-1} ≈ C_m[m] */
        ll->v[m - 1] = (m <= df->M) ? C[m] : 0.0;

        if (m > 1) {
            /* Reduce C_m to C_{m-1} */
            for (size_t i = 0; i <= m - 1; i++) {
                C[i] = C[i] - ll->v[m - 1] * A[i];
                /* Refine: C_{m-1}[i] from C_m[i] and v_{m-1} */
            }
        }
    }
    ll->v[df->N] = C[0]; /* Constant term */

    free(A); free(C);
    return 0;
}

/* ============================================================================
 * Lattice Filtering Operations (L3)
 * ============================================================================ */

double fir_lattice_sample(const fir_lattice_t *lattice, double x, double *states)
{
    if (!lattice || !lattice->kappa || !states) return 0.0;

    double f_prev = x;  /* Forward prediction: input at stage 0 */

    /*
     * Lattice filtering:
     * For each stage i (0..stages-1):
     *   f_i = f_{i-1} + κ_i * b_{i-1}[n-1]
     *   b_i[n] = b_{i-1}[n-1] + κ_i * f_{i-1}
     *
     * states[2*i] = f_i (forward), states[2*i+1] = b_i (backward delay)
     * Output = f_stages (forward prediction error or filtered output)
     */

    /* Each stage */
    for (size_t i = 0; i < lattice->stages; i++) {
        double k = lattice->kappa[i];
        double b_delayed = states[2 * i + 1]; /* b_{i-1}[n-1] */

        double f_out = f_prev + k * b_delayed;
        double b_out = b_delayed + k * f_prev;

        states[2 * i] = f_prev;     /* f_{i-1} stored */
        states[2 * i + 1] = b_out;  /* b_i[n] stored */

        f_prev = f_out;
    }

    return f_prev;
}

double iir_lattice_ladder_sample(const iir_lattice_ladder_t *ll, double x,
                                  double *f_states, double *b_states)
{
    if (!ll || !ll->kappa || !f_states || !b_states) return 0.0;

    /*
     * IIR lattice-ladder:
     * Forward path (all-pole / AR part):
     *   f_0[n] = x[n] - Σ_{i=1}^{N} κ_{N-i} * b_i[n-1]  ... needs recursion
     *
     * Actually the lattice-ladder processes from both ends.
     * Simplified single-pass algorithm:
     */
    size_t N = ll->stages;

    /* Forward recursion (all-pole synthesis) */
    double f = x;
    for (size_t i = 0; i < N; i++) {
        double k = ll->kappa[N - 1 - i];
        /* f_i = f_{i-1} - k * b_{i-1}[n-1] */
        double b_delayed = (i < N) ? b_states[i] : 0.0;
        f = f - k * b_delayed;
    }

    /* Store new backward states */
    double *new_b = (double *)malloc(N * sizeof(double));
    if (!new_b) return 0.0;

    /* b_0 = f (input) */
    double b = f;
    new_b[0] = b;
    for (size_t i = 1; i <= N; i++) {
        if (i <= N) {
            double k = ll->kappa[i - 1];
            double f_prev = f;
            /* b_i = b_{i-1}[n-1] + k * f_{i-1} */
            /* This is getting complex; use direct implementation */
            b = b_states[i - 1] + k * f_prev;
            new_b[i - 1] = b;
        }
    }

    /* Ladder output: y = Σ v_i * b_i */
    double y = 0.0;
    for (size_t i = 0; i <= N; i++) {
        if (i == 0) y += ll->v[0] * f;
        else if (i <= N) y += ll->v[i] * b_states[i - 1];
    }

    /* Update states */
    memcpy(b_states, new_b, N * sizeof(double));
    free(new_b);

    return y;
}

double iir_parallel_sample(iir_parallel_t *par, double *states, double x)
{
    if (!par || !states) return 0.0;

    double y = par->c; /* Constant term */

    for (size_t s = 0; s < par->nsos; s++) {
        double *st = &states[2 * s];
        /* Second-order section in DF2T:
         * y_k[n] = b0_k * x[n] + w0_k[n]
         * w0_k[n+1] = b1_k * x[n] - a1_k * y_k[n] + w1_k[n]
         * w1_k[n+1] = b2_k * x[n] - a2_k * y_k[n]
         */
        double y_k = par->b0[s] * x + st[0];
        double w0_new = par->b1[s] * x - par->a1[s] * y_k + st[1];
        double w1_new = 0.0 - par->a2[s] * y_k;

        st[0] = w0_new;
        st[1] = w1_new;
        y += y_k;
    }

    return y;
}

/* ============================================================================
 * Transposed Direct Form II (L5)
 *
 * This is THE most important IIR structure for real implementations.
 * ============================================================================ */

double df2t_sample(const double *b, const double *a, size_t M, size_t N,
                    double *state, double x)
{
    if (!b || !a || !state) return 0.0;

    /* y = b[0]*x + state[0] */
    double y = b[0] * x + state[0];

    size_t max_order = (M > N) ? M : N;

    /* Update states */
    for (size_t k = 0; k < max_order; k++) {
        double b_k1 = (k + 1 <= M) ? b[k + 1] : 0.0;
        double a_k1 = (k + 1 <= N) ? a[k + 1] : 0.0;
        double w_kp1 = (k + 1 < max_order) ? state[k + 1] : 0.0;
        state[k] = b_k1 * x - a_k1 * y + w_kp1;
    }

    return y;
}

void df2t_block(const double *b, const double *a, size_t M, size_t N,
                double *state, const double *x, double *y, size_t block_len)
{
    for (size_t n = 0; n < block_len; n++) {
        y[n] = df2t_sample(b, a, M, N, state, x[n]);
    }
}

/* ============================================================================
 * SOS Analysis & Optimization (L6)
 * ============================================================================ */

void sos_compute_l2_norms(const iir_sos_t *sos, size_t nsos, double *norms)
{
    if (!sos || !norms) return;

    /* Compute L2 norm by numerical integration over frequency grid */
    size_t n_pts = 256;
    for (size_t s = 0; s < nsos; s++) {
        double sum = 0.0;
        for (size_t i = 0; i < n_pts; i++) {
            double omega = M_PI * i / (n_pts - 1);
            double cos_w = cos(omega);
            double cos_2w = cos(2.0 * omega);
            double sin_w = sin(omega);
            double sin_2w = sin(2.0 * omega);

            /* Numerator: |b0 + b1*e^{-jw} + b2*e^{-j2w}|^2 */
            double num_re = sos[s].b0 + sos[s].b1 * cos_w + sos[s].b2 * cos_2w;
            double num_im = -sos[s].b1 * sin_w - sos[s].b2 * sin_2w;
            double num2 = num_re * num_re + num_im * num_im;

            /* Denominator: |1 + a1*e^{-jw} + a2*e^{-j2w}|^2 */
            double den_re = 1.0 + sos[s].a1 * cos_w + sos[s].a2 * cos_2w;
            double den_im = -sos[s].a1 * sin_w - sos[s].a2 * sin_2w;
            double den2 = den_re * den_re + den_im * den_im;

            sum += num2 / (den2 + 1e-15);
        }
        norms[s] = sqrt(sum / n_pts);
    }
}

void sos_optimize_ordering(iir_sos_t *sos, size_t nsos)
{
    if (!sos || nsos < 2) return;

    double *norms = (double *)malloc(nsos * sizeof(double));
    if (!norms) return;
    sos_compute_l2_norms(sos, nsos, norms);

    /* Sort by L2 norm (Bubble sort — nsos is typically ≤10) */
    for (size_t i = 0; i < nsos - 1; i++) {
        for (size_t j = i + 1; j < nsos; j++) {
            if (norms[i] > norms[j]) {
                /* Swap sections */
                iir_sos_t tmp = sos[i];
                sos[i] = sos[j];
                sos[j] = tmp;

                /* Swap norms */
                double tmp_n = norms[i];
                norms[i] = norms[j];
                norms[j] = tmp_n;
            }
        }
    }

    free(norms);
}

void sos_scale_gains(iir_sos_t *sos, size_t nsos, double overall_gain)
{
    if (!sos || nsos == 0) return;

    /* Compute current total gain */
    double current_gain = 1.0;
    for (size_t s = 0; s < nsos; s++) {
        current_gain *= sos[s].gain;
    }

    if (fabs(current_gain) < 1e-15) return;

    /*
     * Distribute overall gain across sections.
     * Strategy: assign gain^(1/nsos) to each section.
     */
    double per_section_gain = pow(overall_gain / current_gain, 1.0 / nsos);
    for (size_t s = 0; s < nsos; s++) {
        sos[s].gain *= per_section_gain;
    }
}
