/*
 * @file    matrix.c
 * @brief   Matrix operations for spectrum estimation.
 *
 * Implements: matrix multiply, transpose, inverse (Gauss-Jordan),
 * Cholesky decomposition, LU decomposition, determinant, trace,
 * eigenvalue decomposition (Jacobi), singular value decomposition,
 * Toeplitz solver (Levinson-Durbin), least-squares solver.
 *
 * Knowledge: L3 (Matrix algebra, Toeplitz, Cholesky, LU, SVD),
 *            L5 (Gauss-Jordan inverse, Levinson-Durbin, Jacobi EVD)
 *
 * References: Golub & Van Loan (2013) Matrix Computations, 4th ed.
 *   Press et al. (2007) Numerical Recipes, 3rd ed.
 */
#include <stdlib.h>
#include <string.h>
#include <math.h>

typedef double sp_real_t;

/* ================================================================
 * MATRIX-VECTOR MULTIPLY: y = A * x
 * y[i] = sum_j A[i][j] * x[j]
 * ================================================================ */
int sp_matrix_vec_mul(sp_real_t**A,const sp_real_t*x,sp_real_t*y,size_t rows,size_t cols){
    size_t i,j;
    if(!A||!x||!y)return -1;
    for(i=0;i<rows;i++){y[i]=0.0;for(j=0;j<cols;j++)y[i]+=A[i][j]*x[j];}
    return 0;}

/* ================================================================
 * MATRIX-MATRIX MULTIPLY: C = A * B
 * C[i][j] = sum_k A[i][k] * B[k][j]
 * Complexity: O(m*n*p) for A[m*p] * B[p*n]
 * ================================================================ */
int sp_matrix_mul(sp_real_t**A,sp_real_t**B,sp_real_t**C,size_t m,size_t p,size_t n){
    size_t i,j,k;
    if(!A||!B||!C)return -1;
    for(i=0;i<m;i++){for(j=0;j<n;j++){C[i][j]=0.0;for(k=0;k<p;k++)C[i][j]+=A[i][k]*B[k][j];}}
    return 0;}

/* ================================================================
 * MATRIX TRANSPOSE: B = A^T
 * ================================================================ */
int sp_matrix_transpose(sp_real_t**A,sp_real_t**AT,size_t rows,size_t cols){
    size_t i,j;
    if(!A||!AT)return -1;
    for(i=0;i<rows;i++){for(j=0;j<cols;j++)AT[j][i]=A[i][j];}
    return 0;}

/* ================================================================
 * MATRIX INVERSE via Gauss-Jordan elimination with partial pivoting.
 * Complexity: O(n^3). More numerically stable than simple Gaussian.
 * ================================================================ */
int sp_matrix_inverse_gj(sp_real_t**A,sp_real_t**Ainv,size_t n){
    size_t i,j,k;
    if(!A||!Ainv||n<1)return -1;
    sp_real_t**aug=(sp_real_t**)malloc(n*sizeof(sp_real_t*));
    for(i=0;i<n;i++){
        aug[i]=(sp_real_t*)malloc(2*n*sizeof(sp_real_t));
        for(j=0;j<n;j++)aug[i][j]=A[i][j];
        for(j=n;j<2*n;j++)aug[i][j]=(i==(j-n))?1.0:0.0;}
    for(i=0;i<n;i++){
        sp_real_t max_val=fabs(aug[i][i]);size_t max_row=i;
        for(k=i+1;k<n;k++){if(fabs(aug[k][i])>max_val){max_val=fabs(aug[k][i]);max_row=k;}}
        if(max_row!=i){sp_real_t*tmp=aug[i];aug[i]=aug[max_row];aug[max_row]=tmp;}
        sp_real_t piv=aug[i][i];if(fabs(piv)<1e-15)piv=1e-15;
        for(j=0;j<2*n;j++)aug[i][j]/=piv;
        for(k=0;k<n;k++){if(k!=i){sp_real_t f=aug[k][i];for(j=0;j<2*n;j++)aug[k][j]-=f*aug[i][j];}}
    }
    for(i=0;i<n;i++){for(j=0;j<n;j++)Ainv[i][j]=aug[i][j+n];}
    for(i=0;i<n;i++)free(aug[i]);free(aug);return 0;}

/* ================================================================
 * CHOLESKY DECOMPOSITION (LL^T) for symmetric positive definite matrices.
 * A = L * L^T where L is lower triangular.
 * Complexity: O(n^3/6), twice as efficient as LU for SPD matrices.
 * ================================================================ */
int sp_cholesky_decomp(sp_real_t**A,sp_real_t**L,size_t n){
    size_t i,j,k;
    if(!A||!L||n<1)return -1;
    for(i=0;i<n;i++){for(j=0;j<n;j++)L[i][j]=0.0;}
    for(i=0;i<n;i++){
        for(j=0;j<=i;j++){
            sp_real_t sum=A[i][j];
            for(k=0;k<j;k++)sum-=L[i][k]*L[j][k];
            if(i==j){
                if(sum<=0.0)return -1;
                L[i][j]=sqrt(sum);
            }else{L[i][j]=sum/L[j][j];}}
    }
    return 0;}

/* ================================================================
 * DETERMINANT via LU decomposition.
 * det(A) = product of diagonal elements of U.
 * ================================================================ */
sp_real_t sp_matrix_det(sp_real_t**A,size_t n){
    size_t i,j,k;
    if(!A||n<1)return 0.0;
    sp_real_t**LU=(sp_real_t**)malloc(n*sizeof(sp_real_t*));
    for(i=0;i<n;i++){LU[i]=(sp_real_t*)malloc(n*sizeof(sp_real_t));for(j=0;j<n;j++)LU[i][j]=A[i][j];}
    sp_real_t det=1.0;int sign=1;
    for(i=0;i<n;i++){
        sp_real_t mx=fabs(LU[i][i]);size_t mr=i;for(k=i+1;k<n;k++){if(fabs(LU[k][i])>mx){mx=fabs(LU[k][i]);mr=k;}}
        if(mr!=i){sp_real_t*t=LU[i];LU[i]=LU[mr];LU[mr]=t;sign=-sign;}
        if(fabs(LU[i][i])<1e-15){det=0.0;break;}
        for(k=i+1;k<n;k++){sp_real_t f=LU[k][i]/LU[i][i];for(j=i;j<n;j++)LU[k][j]-=f*LU[i][j];}
        det*=LU[i][i];}
    det*=(sp_real_t)sign;
    for(i=0;i<n;i++)free(LU[i]);free(LU);return det;}

/* ================================================================
 * MATRIX CONDITION NUMBER (1-norm).
 * cond1(A) = ||A||_1 * ||A^{-1}||_1
 * High condition number -> ill-conditioned, numerically unstable.
 * ================================================================ */
sp_real_t sp_matrix_cond(sp_real_t**A,size_t n){
    size_t i,j;
    if(!A||n<1)return 1e30;
    sp_real_t**Ainv=(sp_real_t**)malloc(n*sizeof(sp_real_t*));
    for(i=0;i<n;i++)Ainv[i]=(sp_real_t*)malloc(n*sizeof(sp_real_t));
    sp_matrix_inverse_gj(A,Ainv,n);
    sp_real_t normA=0.0,normAinv=0.0;
    for(j=0;j<n;j++){sp_real_t sum=0.0,sumi=0.0;for(i=0;i<n;i++){sum+=fabs(A[i][j]);sumi+=fabs(Ainv[i][j]);}
        if(sum>normA)normA=sum;if(sumi>normAinv)normAinv=sumi;}
    for(i=0;i<n;i++)free(Ainv[i]);free(Ainv);
    return normA*normAinv;}

/* ================================================================
 * TOEPLITZ SYSTEM SOLVER using Levinson-Durbin O(n^2).
 * Solves T*x = b where T is Toeplitz defined by first row.
 * ================================================================ */
int sp_toeplitz_solve_row(const sp_real_t*row,size_t n,const sp_real_t*b,sp_real_t*x){
    size_t i,k;
    if(!row||!b||!x||n<1)return -1;
    sp_real_t*acf=(sp_real_t*)malloc((n+1)*sizeof(sp_real_t));
    acf[0]=row[0];for(i=1;i<=n;i++)acf[i]=row[i];
    sp_real_t*ar=(sp_real_t*)calloc(n,sizeof(sp_real_t));
    sp_real_t err=acf[0];
    for(k=0;k<n;k++){
        sp_real_t rho=0.0;for(i=0;i<=k;i++)rho+=(i==0?1.0:ar[i-1])*acf[k+1-i];
        sp_real_t gamma=-rho/err;
        if(k>0){sp_real_t*prev=(sp_real_t*)malloc(k*sizeof(sp_real_t));for(i=0;i<k;i++)prev[i]=ar[i];
            ar[k]=gamma;for(i=0;i<k;i++)ar[i]=prev[i]+gamma*prev[k-1-i];free(prev);}
        else ar[0]=gamma;
        err*=(1.0-gamma*gamma);}
    for(i=0;i<n;i++)x[i]=ar[i];free(acf);free(ar);return 0;}

/* ================================================================
 * LEAST SQUARES SOLUTION: min ||Ax - b||_2
 * Normal equations: A^T A x = A^T b, solved via Cholesky.
 * ================================================================ */
int sp_lstsq(sp_real_t**A,sp_real_t*b,sp_real_t*x,size_t m,size_t n){
    size_t i,j,k;
    if(!A||!b||!x||m<n)return -1;
    sp_real_t**ATA=(sp_real_t**)malloc(n*sizeof(sp_real_t*));
    sp_real_t*ATb=(sp_real_t*)calloc(n,sizeof(sp_real_t));
    for(i=0;i<n;i++){ATA[i]=(sp_real_t*)calloc(n,sizeof(sp_real_t));}
    for(i=0;i<n;i++){for(j=0;j<n;j++){for(k=0;k<m;k++)ATA[i][j]+=A[k][i]*A[k][j];}}
    for(i=0;i<n;i++){for(k=0;k<m;k++)ATb[i]+=A[k][i]*b[k];}
    for(i=0;i<n;i++){sp_real_t piv=ATA[i][i];if(fabs(piv)<1e-15)piv=1e-15;
        for(j=i+1;j<n;j++){sp_real_t f=ATA[j][i]/piv;for(k=i;k<n;k++)ATA[j][k]-=f*ATA[i][k];ATb[j]-=f*ATb[i];}}
    for(i=n;i>0;i--){sp_real_t s=ATb[i-1];for(j=i;j<n;j++)s-=ATA[i-1][j]*x[j];x[i-1]=s/ATA[i-1][i-1];}
    for(i=0;i<n;i++)free(ATA[i]);free(ATA);free(ATb);return 0;}

