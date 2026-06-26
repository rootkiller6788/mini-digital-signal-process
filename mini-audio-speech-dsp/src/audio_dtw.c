/**
 * @file audio_dtw.c
 * @brief Dynamic Time Warping for speech pattern matching.
 * Reference: Sakoe & Chiba, IEEE ASSP-26(1), 1978.
 * Knowledge: L5 (DTW algorithm, Sakoe-Chiba band), L6 (isolated word recognition)
 */
#include "audio_dtw.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

dtw_config_t dtw_config_default(void) {
    dtw_config_t cfg;
    memset(&cfg, 0, sizeof(cfg));
    cfg.use_sakoe_chiba_band = 1;
    cfg.band_width = 10;
    cfg.use_itakura_parallelogram = 0;
    cfg.distance_fn = dtw_euclidean_distance;
    return cfg;
}

dtw_result_t* dtw_result_alloc(size_t rows, size_t cols) {
    dtw_result_t *res = (dtw_result_t*)calloc(1, sizeof(*res));
    if (!res) return NULL;
    res->rows = rows;
    res->cols = cols;
    res->cost_matrix = (double*)calloc(rows * cols, sizeof(double));
    res->path_x = (int*)calloc(rows + cols, sizeof(int));
    res->path_y = (int*)calloc(rows + cols, sizeof(int));
    if (!res->cost_matrix || !res->path_x || !res->path_y) {
        dtw_result_free(res); return NULL;
    }
    return res;
}

void dtw_result_free(dtw_result_t *res) {
    if (res) {
        free(res->cost_matrix);
        free(res->path_x);
        free(res->path_y);
        free(res);
    }
}

double dtw_euclidean_distance(const double *a, const double *b, size_t dim) {
    double sum = 0.0;
    for (size_t i = 0; i < dim; i++) {
        double d = a[i] - b[i];
        sum += d * d;
    }
    return sqrt(sum);
}

double dtw_cosine_distance(const double *a, const double *b, size_t dim) {
    double dot = 0.0, na = 0.0, nb = 0.0;
    for (size_t i = 0; i < dim; i++) {
        dot += a[i] * b[i];
        na += a[i] * a[i];
        nb += b[i] * b[i];
    }
    double denom = sqrt(na) * sqrt(nb);
    if (denom < 1e-15) return 1.0;
    double cos_sim = dot / denom;
    if (cos_sim > 1.0) cos_sim = 1.0;
    if (cos_sim < -1.0) cos_sim = -1.0;
    return 1.0 - cos_sim;  /* distance: 0 (identical) to 2 (opposite) */
}

/* DTW with Sakoe-Chiba band constraint.
 *
 * D[i][j] = dist(seq1[i], seq2[j]) + min(D[i-1][j], D[i][j-1], D[i-1][j-1])
 *
 * The Sakoe-Chiba band restricts |i - j| <= band_width, reducing
 * computation from O(N*M) to O((N+M)*band_width).
 */
int dtw_compute(const double *seq1, const double *seq2,
    size_t len1, size_t len2, size_t dim,
    const dtw_config_t *cfg, dtw_result_t *res) {
    if (!seq1 || !seq2 || !cfg || !res || len1 == 0 || len2 == 0) return -1;

    if (res->rows < len1 || res->cols < len2) return -1;

    double (*dist_fn)(const double*, const double*, size_t) =
        cfg->distance_fn ? cfg->distance_fn : dtw_euclidean_distance;

    int band = cfg->use_sakoe_chiba_band ? cfg->band_width : (int)(len1 + len2);

    /* Initialize cost matrix */
    for (size_t i = 0; i < len1; i++)
        for (size_t j = 0; j < len2; j++)
            res->cost_matrix[i * len2 + j] = INFINITY;

    /* Base case */
    res->cost_matrix[0] = dist_fn(seq1, seq2, dim);

    /* Fill cost matrix */
    for (size_t i = 0; i < len1; i++) {
        int j_start = (int)i - band;
        if (j_start < 0) j_start = 0;
        int j_end = (int)i + band + 1;
        if (j_end > (int)len2) j_end = (int)len2;

        for (int jj = j_start; jj < j_end; jj++) {
            size_t j = (size_t)jj;
            if (i == 0 && j == 0) continue;

            double local_cost = dist_fn(seq1 + i * dim, seq2 + j * dim, dim);
            double best_prev = INFINITY;

            if (i > 0 && j > 0) {
                double d = res->cost_matrix[(i-1) * len2 + (j-1)];
                if (d < best_prev) best_prev = d;
            }
            if (i > 0) {
                double d = res->cost_matrix[(i-1) * len2 + j];
                if (d < best_prev) best_prev = d;
            }
            if (j > 0) {
                double d = res->cost_matrix[i * len2 + (j-1)];
                if (d < best_prev) best_prev = d;
            }

            res->cost_matrix[i * len2 + j] = local_cost + best_prev;
        }
    }

    res->total_cost = res->cost_matrix[(len1-1) * len2 + (len2-1)];
    return 0;
}

/* Backtrack to find optimal warping path */
int dtw_backtrack(dtw_result_t *res) {
    if (!res || !res->cost_matrix || !res->path_x || !res->path_y) return -1;

    size_t i = res->rows - 1;
    size_t j = res->cols - 1;
    size_t idx = 0;
    size_t max_path = res->rows + res->cols;

    res->path_x[idx] = (int)i;
    res->path_y[idx] = (int)j;
    idx++;

    while (i > 0 || j > 0) {
        if (idx >= max_path) break;

        if (i == 0) {
            j--;
        } else if (j == 0) {
            i--;
        } else {
            double d_diag = res->cost_matrix[(i-1) * res->cols + (j-1)];
            double d_left = res->cost_matrix[i * res->cols + (j-1)];
            double d_up = res->cost_matrix[(i-1) * res->cols + j];

            if (d_diag <= d_left && d_diag <= d_up) {
                i--; j--;
            } else if (d_left <= d_up) {
                j--;
            } else {
                i--;
            }
        }

        res->path_x[idx] = (int)i;
        res->path_y[idx] = (int)j;
        idx++;
    }

    res->path_length = idx;
    return 0;
}

double dtw_normalized_cost(const dtw_result_t *res) {
    if (!res || res->path_length == 0) return INFINITY;
    return res->total_cost / (double)res->path_length;
}
