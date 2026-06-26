/**
 * @file    haar_wavelet.c
 * @brief   Haar wavelet transform - simplest orthogonal wavelet
 *
 * Knowledge Coverage:
 *   L2: Haar basis, piecewise-constant approximation
 *   L3: Multiresolution decomposition via Haar basis
 *   L4: Perfect reconstruction for orthogonal transforms
 *   L5: Multi-level DWT/IDWT, 2D tensor product transform
 *
 * Reference: Haar (1910), Mallat (1989)
 */

#include "haar_wavelet.h"
#include "wavelet_common.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

int haar_filter_init(wavelet_filter_t *filter) {
    return wavelet_filter_init(WAVELET_HAAR, 0, filter);
}

void haar_forward_1d(const double *input, int length,
                     double *approx, double *detail) {
    assert(input && approx && detail);
    assert(length >= 2 && length % 2 == 0);
    int half = length / 2;
    const double inv_sqrt2 = 1.0 / M_SQRT2;
    for (int k = 0; k < half; k++) {
        double a = input[2 * k], b = input[2 * k + 1];
        approx[k] = (a + b) * inv_sqrt2;
        detail[k] = (a - b) * inv_sqrt2;
    }
}

void haar_inverse_1d(const double *approx, const double *detail,
                     int half_len, double *output) {
    assert(approx && detail && output && half_len >= 1);
    const double inv_sqrt2 = 1.0 / M_SQRT2;
    for (int k = 0; k < half_len; k++) {
        double a = approx[k], d = detail[k];
        output[2 * k]     = (a + d) * inv_sqrt2;
        output[2 * k + 1] = (a - d) * inv_sqrt2;
    }
}


int haar_dwt_multilevel(const double *input, int length,
                        int levels, double *coeff, int *bookmark) {
    if (levels <= 0) return -1;
    int max_lvl = wavelet_max_levels(length, 2);
    if (levels > max_lvl) levels = max_lvl;
    double *cur = (double*)malloc((size_t)length * sizeof(double));
    if (!cur) return -1;
    memcpy(cur, input, (size_t)length * sizeof(double));
    int clen = length;
    int *lv = (int*)calloc((size_t)(levels + 1), sizeof(int));
    double **ld = (double**)calloc((size_t)levels, sizeof(double*));
    if (!lv || !ld) { free(cur); free(lv); free(ld); return -1; }
    for (int j = 0; j < levels; j++) {
        int half = clen / 2;
        if (half < 1) { levels = j; break; }
        lv[j] = half;
        ld[j] = (double*)malloc((size_t)half * sizeof(double));
        double *cd = (double*)malloc((size_t)half * sizeof(double));
        double *ca = (double*)malloc((size_t)half * sizeof(double));
        if (!ld[j] || !cd || !ca) {
            free(cd); free(ca);
            for (int k = 0; k < j; k++) free(ld[k]);
            free(cur); free(lv); free(ld); return -1;
        }
        haar_forward_1d(cur, clen, ca, cd);
        memcpy(ld[j], cd, (size_t)half * sizeof(double));
        memcpy(cur, ca, (size_t)half * sizeof(double));
        clen = half; free(cd); free(ca);
    }
    lv[levels] = clen;
    memcpy(coeff, cur, (size_t)clen * sizeof(double));
    bookmark[0] = 0;
    int accum = clen;
    for (int j = levels - 1; j >= 0; j--) {
        bookmark[levels - j] = accum;
        memcpy(coeff + accum, ld[j], (size_t)lv[j] * sizeof(double));
        accum += lv[j]; free(ld[j]);
    }
    free(cur); free(lv); free(ld);
    return levels;
}


int haar_idwt_multilevel(const double *coeff, const int *bookmark,
                          int levels, int orig_len, double *output) {
    int cA_len = bookmark[1] - bookmark[0];
    double *cur = (double*)malloc((size_t)orig_len * sizeof(double));
    if (!cur) return -1;
    memcpy(cur, coeff + bookmark[0], (size_t)cA_len * sizeof(double));
    int clen = cA_len;
    for (int j = 0; j < levels; j++) {
        int cD_start = bookmark[j + 1];
        double *rec = (double*)malloc((size_t)(clen*2)*sizeof(double));
        if (!rec) { free(cur); return -1; }
        haar_inverse_1d(cur, coeff+cD_start, clen, rec);
        clen *= 2; if (clen > orig_len) clen = orig_len;
        memcpy(cur, rec, (size_t)clen*sizeof(double));
        free(rec);
    }
    memcpy(output, cur, (size_t)orig_len*sizeof(double));
    free(cur); return 0;
}


void haar_forward_2d(const double *image, int rows, int cols,
                     double *LL, double *LH, double *HL, double *HH) {
    int rh=rows/2, ch=cols/2, tot=rows*cols;
    double *t=(double*)malloc(tot*sizeof(double));
    double *ra=(double*)malloc(ch*sizeof(double));
    double *rd=(double*)malloc(ch*sizeof(double));
    if(!t||!ra||!rd){free(t);free(ra);free(rd);return;}
    for(int r=0;r<rows;r++){haar_forward_1d(image+r*cols,cols,ra,rd);
        for(int c=0;c<ch;c++){t[r*cols+c]=ra[c];t[r*cols+ch+c]=rd[c];}}
    double *ci=(double*)malloc(rows*sizeof(double));
    double *ca=(double*)malloc(rh*sizeof(double));
    double *cd=(double*)malloc(rh*sizeof(double));
    if(!ci||!ca||!cd){free(t);free(ra);free(rd);free(ci);free(ca);free(cd);return;}
    for(int c=0;c<cols;c++){for(int r=0;r<rows;r++)ci[r]=t[r*cols+c];
        haar_forward_1d(ci,rows,ca,cd);int isL=(c<ch);
        for(int r=0;r<rh;r++){if(isL){LL[r*ch+c]=ca[r];LH[r*ch+c]=cd[r];}
            else{HL[r*ch+(c-ch)]=ca[r];HH[r*ch+(c-ch)]=cd[r];}}}
    free(t);free(ra);free(rd);free(ci);free(ca);free(cd);
}

void haar_inverse_2d(const double *LL, const double *LH,
                     const double *HL, const double *HH,
                     int rows, int cols, double *image) {
    int rh=rows/2,ch=cols/2,tot=rows*cols;
    double *t=(double*)malloc(tot*sizeof(double));
    double *ca=(double*)malloc(rh*sizeof(double));
    double *cd=(double*)malloc(rh*sizeof(double));
    double *co=(double*)malloc(rows*sizeof(double));
    if(!t||!ca||!cd||!co){free(t);free(ca);free(cd);free(co);return;}
    for(int c=0;c<cols;c++){int isL=(c<ch);
        for(int r=0;r<rh;r++){if(isL){ca[r]=LL[r*ch+c];cd[r]=LH[r*ch+c];}
            else{ca[r]=HL[r*ch+(c-ch)];cd[r]=HH[r*ch+(c-ch)];}}
        haar_inverse_1d(ca,cd,rh,co);
        for(int r=0;r<rows;r++)t[r*cols+c]=co[r];}
    double *ra=(double*)malloc(ch*sizeof(double));
    double *rd=(double*)malloc(ch*sizeof(double));
    double *ro=(double*)malloc(cols*sizeof(double));
    if(!ra||!rd||!ro){free(t);free(ca);free(cd);free(co);free(ra);free(rd);free(ro);return;}
    for(int r=0;r<rows;r++){for(int c=0;c<ch;c++){ra[c]=t[r*cols+c];rd[c]=t[r*cols+ch+c];}
        haar_inverse_1d(ra,rd,ch,ro);
        for(int c=0;c<cols;c++)image[r*cols+c]=ro[c];}
    free(t);free(ca);free(cd);free(co);free(ra);free(rd);free(ro);
}

int haar_dwt2d_multilevel(const double *image, int rows, int cols,
                          int levels, double *coeff) {
    int total=rows*cols; double *w=(double*)malloc(total*sizeof(double));
    if(!w) return -1;
    memcpy(w,image,total*sizeof(double));
    int cr=rows,cc=cols;
    for(int lev=0;lev<levels;lev++){if(cr<2||cc<2)break;
        int hr=cr/2,hc=cc/2,ss=hr*hc;
        double *ll=(double*)malloc(ss*sizeof(double));
        double *lh=(double*)malloc(ss*sizeof(double));
        double *hl=(double*)malloc(ss*sizeof(double));
        double *hh=(double*)malloc(ss*sizeof(double));
        if(!ll||!lh||!hl||!hh){free(ll);free(lh);free(hl);free(hh);free(w);return -1;}
        haar_forward_2d(w,cr,cc,ll,lh,hl,hh);
        memcpy(w+ss,lh,ss*sizeof(double));memcpy(w+2*ss,hl,ss*sizeof(double));
        memcpy(w+3*ss,hh,ss*sizeof(double));memcpy(w,ll,ss*sizeof(double));
        free(ll);free(lh);free(hl);free(hh);cr=hr;cc=hc;}
    memcpy(coeff,w,total*sizeof(double));free(w);return 0;
}

double haar_verify_pr(const double *input, int length, double tolerance) {
    int half=length/2;
    double *ap=(double*)malloc(half*sizeof(double));
    double *dt=(double*)malloc(half*sizeof(double));
    double *rc=(double*)malloc(length*sizeof(double));
    if(!ap||!dt||!rc){free(ap);free(dt);free(rc);return tolerance+1.0;}
    haar_forward_1d(input,length,ap,dt);
    haar_inverse_1d(ap,dt,half,rc);
    double max_err=0.0;
    for(int i=0;i<length;i++){double e=fabs(input[i]-rc[i]);if(e>max_err)max_err=e;}
    free(ap);free(dt);free(rc);return max_err;
}
