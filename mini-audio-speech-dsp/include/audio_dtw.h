#ifndef AUDIO_DTW_H
#define AUDIO_DTW_H
#include <stddef.h>
#ifdef __cplusplus
extern "C" {
#endif
/** Dynamic Time Warping. Knowledge: L5 (DTW, Sakoe-Chiba band), L6 (isolated word recognition) */
typedef struct { double *cost_matrix; int *path_x, *path_y; size_t path_length; double total_cost; size_t rows, cols; } dtw_result_t;
typedef struct { int use_sakoe_chiba_band, band_width, use_itakura_parallelogram; double (*distance_fn)(const double *a, const double *b, size_t dim); } dtw_config_t;
dtw_config_t dtw_config_default(void);
dtw_result_t* dtw_result_alloc(size_t rows, size_t cols);
void dtw_result_free(dtw_result_t *res);
int dtw_compute(const double *seq1, const double *seq2, size_t len1, size_t len2, size_t dim, const dtw_config_t *cfg, dtw_result_t *res);
double dtw_euclidean_distance(const double *a, const double *b, size_t dim);
double dtw_cosine_distance(const double *a, const double *b, size_t dim);
int dtw_backtrack(dtw_result_t *res);
double dtw_normalized_cost(const dtw_result_t *res);
#ifdef __cplusplus
}
#endif
#endif
