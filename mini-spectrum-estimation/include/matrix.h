/*
 * @file    matrix.h
 * @brief   Matrix operations API for spectrum estimation.
 *
 * Matrix-vector multiply, matrix-matrix multiply, transpose,
 * Gauss-Jordan inverse, Cholesky decomposition, determinant,
 * condition number, Toeplitz solver, least-squares.
 *
 * Knowledge: L3(Matrix algebra), L5(Gauss-Jordan O(n^3),
 *            Cholesky O(n^3/6), Levinson-Durbin O(n^2)).
 * References: Golub & Van Loan (2013) Matrix Computations, 4th ed.
 */
#ifndef MATRIX_H
#define MATRIX_H
#include "spectrum_types.h"

int sp_matrix_vec_mul(sp_real_t **A, const sp_real_t *x, sp_real_t *y, size_t rows, size_t cols);
int sp_matrix_mul(sp_real_t **A, sp_real_t **B, sp_real_t **C, size_t m, size_t p, size_t n);
int sp_matrix_transpose(sp_real_t **A, sp_real_t **AT, size_t rows, size_t cols);
int sp_matrix_inverse_gj(sp_real_t **A, sp_real_t **Ainv, size_t n);
int sp_cholesky_decomp(sp_real_t **A, sp_real_t **L, size_t n);
sp_real_t sp_matrix_det(sp_real_t **A, size_t n);
sp_real_t sp_matrix_cond(sp_real_t **A, size_t n);
int sp_toeplitz_solve_row(const sp_real_t *row, size_t n, const sp_real_t *b, sp_real_t *x);
int sp_lstsq(sp_real_t **A, sp_real_t *b, sp_real_t *x, size_t m, size_t n);
#endif
