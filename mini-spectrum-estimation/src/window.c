/**
 * @file    window.c
 * @brief   13 standard window functions for spectral analysis.
 * Knowledge: L1 Definitions, L2 Spectral leakage, L3 DTFT, L5 Algorithms.
 * References: Harris(1978), Nuttall(1981), Oppenheim and Schafer(2010).
 */

#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef double sp_real_t;
typedef struct { sp_real_t *data; size_t length; } sp_vector_t;

typedef enum {
    SP_WIN_RECTANGULAR=0, SP_WIN_HANN=1, SP_WIN_HAMMING=2,
    SP_WIN_BLACKMAN=3, SP_WIN_BLACKMAN_HARRIS=4, SP_WIN_NUTTALL=5,
    SP_WIN_FLATTOP=6, SP_WIN_KAISER=7, SP_WIN_DOLPH_CHEBYSHEV=8,
    SP_WIN_BARTLETT=9, SP_WIN_PARZEN=10, SP_WIN_GAUSSIAN=11,
    SP_WIN_TUKEY=12, SP_WIN_NONE=13
} sp_window_type_t;

typedef struct {
    sp_real_t *coeff; size_t length; sp_window_type_t type;
    sp_real_t main_lobe_3db, main_lobe_6db, peak_sidelobe, sidelobe_rolloff;
    sp_real_t coherent_gain, noise_bandwidth, processing_loss;
    sp_real_t scalloping_loss, worst_case_processing_loss;
} sp_window_t;

double sp_bessel_i0(double x)
{
    double sum=1.0, term=1.0, x2=x*x*0.25;
    int k;
    if(x>20.0){
        double a=exp(x)/sqrt(2.0*M_PI*x);
        double c=1.0+1.0/(8.0*x)+9.0/(128.0*x*x)+75.0/(1024.0*x*x*x);
        return a*c;
    }
    for(k=1;k<25;k++){
        term*=x2/((double)k*(double)k);
        sum+=term;
        if(term<1e-15*sum)break;
    }
    return sum;
}

/* rectangular: w[n]=1, -13.3dB */
static void win_rectangular(sp_real_t *w, size_t N)
{
    size_t i;
    for(i=0;i<N;i++)w[i]=1.0;
}

/* hann: w[n]=0.5(1-cos(2pi n/(N-1))), -31.5dB */
static void win_hann(sp_real_t *w, size_t N)
{
    size_t i;
    for(i=0;i<N;i++)w[i]=0.5*(1.0-cos(2.0*M_PI*i/(double)(N-1)));
}

/* hamming: w[n]=0.54-0.46cos(2pi n/(N-1)), -42.7dB */
static void win_hamming(sp_real_t *w, size_t N)
{
    size_t i;
    for(i=0;i<N;i++)w[i]=0.54-0.46*cos(2.0*M_PI*i/(double)(N-1));
}

/* blackman: 3-term, 0.42-0.5cos(th)+0.08cos(2th), -58dB */
static void win_blackman(sp_real_t *w, size_t N)
{
    size_t i;
    for(i=0;i<N;i++){
        double th=2.0*M_PI*i/(double)(N-1);
        w[i]=0.42-0.50*cos(th)+0.08*cos(2.0*th);
    }
}

/* blackman_harris: 4-term, -92dB */
static void win_blackman_harris(sp_real_t *w, size_t N)
{
    size_t i;
    for(i=0;i<N;i++){
        double th=2.0*M_PI*i/(double)(N-1);
        w[i]=0.35875-0.48829*cos(th)+0.14128*cos(2.0*th)-0.01168*cos(3.0*th);
    }
}

/* nuttall: 4-term min side-lobe, -98dB */
static void win_nuttall(sp_real_t *w, size_t N)
{
    size_t i;
    for(i=0;i<N;i++){
        double th=2.0*M_PI*i/(double)(N-1);
        w[i]=0.355768-0.487396*cos(th)+0.144232*cos(2.0*th)-0.012604*cos(3.0*th);
    }
}

/* flattop: 5-term, excellent amp accuracy */
static void win_flattop(sp_real_t *w, size_t N)
{
    size_t i;
    for(i=0;i<N;i++){
        double th=2.0*M_PI*i/(double)(N-1);
        w[i]=0.21557895-0.41663158*cos(th)+0.27726316*cos(2.0*th)
             -0.08357895*cos(3.0*th)+0.00694737*cos(4.0*th);
    }
}


/* Kaiser window: adjustable beta. Approximates DPSS. */
static void win_kaiser(sp_real_t *w, size_t N, double beta)
{
    size_t i; double denom=sp_bessel_i0(beta);
    if(denom<=0.0)denom=1.0;
    for(i=0;i<N;i++){
        double x=(2.0*i/(double)(N-1))-1.0;
        w[i]=sp_bessel_i0(beta*sqrt(1.0-x*x))/denom;
    }
}

/* Dolph-Chebyshev window: equiripple side lobes. */
static void win_dolph_chebyshev(sp_real_t *w, size_t N, double atten_db)
{
    size_t n,k;
    double alpha=cosh(acosh(pow(10.0,atten_db/20.0))/(double)(N-1));
    double *A=(double*)malloc(N*sizeof(double));
    if(!A)return;
    for(n=0;n<N;n++){
        double sum=0.0;
        for(k=0;k<N;k++){
            double theta=M_PI*(double)k/(double)N;
            double x=alpha*cos(theta);
            double Tn=(fabs(x)<=1.0)?cos((N-1)*acos(x)):cosh((N-1)*acosh(x));
            if(k==0||k==N-1)Tn*=0.5;
            sum+=Tn*cos(2.0*M_PI*k*n/(double)N);
        }
        A[n]=sum;
    }
    double max_val=A[N/2];
    if(fabs(max_val)<1e-15)max_val=1.0;
    for(n=0;n<N;n++)w[n]=fabs(A[n])/fabs(max_val);
    free(A);
}

/* Bartlett (triangular): w[n]=1-|2n/(N-1)-1|. -26.5dB side lobes. */
static void win_bartlett(sp_real_t *w, size_t N)
{
    size_t i; double half=(double)(N-1)*0.5;
    for(i=0;i<N;i++)w[i]=1.0-fabs((double)i-half)/half;
}

/* Parzen (cubic) lag window. Guarantees non-negative PSD, -53dB. */
static void win_parzen(sp_real_t *w, size_t N)
{
    size_t i; double half=(double)(N-1)*0.5;
    for(i=0;i<N;i++){
        double t=fabs((double)i-half)/half;
        if(t<=0.5)w[i]=1.0-6.0*t*t+6.0*t*t*t;
        else if(t<=1.0)w[i]=2.0*(1.0-t)*(1.0-t)*(1.0-t);
        else w[i]=0.0;
    }
}

/* Gaussian window: minimum time-bandwidth product. */
static void win_gaussian(sp_real_t *w, size_t N, double sigma)
{
    size_t i; double center=(double)(N-1)*0.5;
    if(sigma<=0.0)sigma=0.4;
    double alpha=1.0/(2.0*sigma*sigma*center*center);
    for(i=0;i<N;i++){
        double x=(double)i-center;
        w[i]=exp(-alpha*x*x);
    }
}

/* Tukey (cosine-tapered) window. alpha=0->rect, alpha=1->Hann. */
static void win_tukey(sp_real_t *w, size_t N, double alpha)
{
    size_t i; double M=(double)(N-1)*0.5;
    double limit=(1.0-alpha)*M;
    if(alpha<=0.0){win_rectangular(w,N);return;}
    if(alpha>=1.0){win_hann(w,N);return;}
    for(i=0;i<N;i++){
        double x=fabs((double)i-M);
        if(x<=limit)w[i]=1.0;
        else w[i]=0.5*(1.0+cos(M_PI*(x-limit)/(M-limit)));
    }
}

/* Create window of specified type with spectral metrics. */
int sp_window_create(sp_window_type_t type, size_t length,
                     sp_window_t *win, double param)
{
    if(!win||length<2)return -1;
    memset(win,0,sizeof(sp_window_t));
    win->coeff=(sp_real_t*)malloc(length*sizeof(sp_real_t));
    if(!win->coeff)return -1;
    win->length=length; win->type=type;
    switch(type){
    case SP_WIN_RECTANGULAR: win_rectangular(win->coeff,length);break;
    case SP_WIN_HANN: win_hann(win->coeff,length);break;
    case SP_WIN_HAMMING: win_hamming(win->coeff,length);break;
    case SP_WIN_BLACKMAN: win_blackman(win->coeff,length);break;
    case SP_WIN_BLACKMAN_HARRIS: win_blackman_harris(win->coeff,length);break;
    case SP_WIN_NUTTALL: win_nuttall(win->coeff,length);break;
    case SP_WIN_FLATTOP: win_flattop(win->coeff,length);break;
    case SP_WIN_BARTLETT: win_bartlett(win->coeff,length);break;
    case SP_WIN_PARZEN: win_parzen(win->coeff,length);break;
    case SP_WIN_KAISER: win_kaiser(win->coeff,length,param);break;
    case SP_WIN_DOLPH_CHEBYSHEV:
        win_dolph_chebyshev(win->coeff,length,param>0.0?param:60.0);break;
    case SP_WIN_GAUSSIAN:
        win_gaussian(win->coeff,length,param>0.0?param:0.4);break;
    case SP_WIN_TUKEY:
        win_tukey(win->coeff,length,param>=0.0?param:0.5);break;
    default: free(win->coeff);win->coeff=NULL;return -1;
    }
    sp_window_compute_metrics(win);
    return 0;
}

/* Compute window spectral metrics: CG, ENBW, PL, scalloping loss. */
int sp_window_compute_metrics(sp_window_t *win)
{
    size_t i,N=win->length;
    double sum_w=0.0,sum_w2=0.0;
    if(!win||!win->coeff||N<2)return -1;
    for(i=0;i<N;i++){sum_w+=win->coeff[i];sum_w2+=win->coeff[i]*win->coeff[i];}
    win->coherent_gain=sum_w/(double)N;
    win->noise_bandwidth=(sum_w!=0.0)?(double)N*sum_w2/(sum_w*sum_w):1.0;
    win->processing_loss=10.0*log10(win->noise_bandwidth);
    {
        double omega=M_PI/(double)N,Wr=0.0,Wi=0.0;
        for(i=0;i<N;i++){
            Wr+=win->coeff[i]*cos(omega*(double)i);
            Wi-=win->coeff[i]*sin(omega*(double)i);
        }
        double W_mag=sqrt(Wr*Wr+Wi*Wi);
        win->scalloping_loss=(sum_w!=0.0)?-20.0*log10(W_mag/sum_w):0.0;
    }
    win->worst_case_processing_loss=win->processing_loss+win->scalloping_loss;
    win->peak_sidelobe=0.0; win->sidelobe_rolloff=0.0;
    win->main_lobe_3db=0.0; win->main_lobe_6db=0.0;
    switch(win->type){
    case SP_WIN_RECTANGULAR:
        win->main_lobe_3db=0.89*2.0/(double)N;
        win->main_lobe_6db=1.21*2.0/(double)N;
        win->peak_sidelobe=-13.3;
        win->sidelobe_rolloff=-6.0; break;
    case SP_WIN_HANN:
        win->main_lobe_3db=1.44*2.0/(double)N;
        win->main_lobe_6db=2.0*2.0/(double)N;
        win->peak_sidelobe=-31.5;
        win->sidelobe_rolloff=-18.0; break;
    case SP_WIN_HAMMING:
        win->main_lobe_3db=1.3*2.0/(double)N;
        win->main_lobe_6db=1.81*2.0/(double)N;
        win->peak_sidelobe=-42.7;
        win->sidelobe_rolloff=-6.0; break;
    case SP_WIN_BLACKMAN:
        win->main_lobe_3db=1.68*2.0/(double)N;
        win->main_lobe_6db=2.35*2.0/(double)N;
        win->peak_sidelobe=-58.1;
        win->sidelobe_rolloff=-18.0; break;
    case SP_WIN_BLACKMAN_HARRIS:
        win->main_lobe_3db=1.9*2.0/(double)N;
        win->main_lobe_6db=2.72*2.0/(double)N;
        win->peak_sidelobe=-92.0;
        win->sidelobe_rolloff=-6.0; break;
    case SP_WIN_NUTTALL:
        win->main_lobe_3db=1.98*2.0/(double)N;
        win->main_lobe_6db=2.8*2.0/(double)N;
        win->peak_sidelobe=-98.0;
        win->sidelobe_rolloff=-6.0; break;
    case SP_WIN_FLATTOP:
        win->main_lobe_3db=2.94*2.0/(double)N;
        win->main_lobe_6db=3.82*2.0/(double)N;
        win->peak_sidelobe=-44.0;
        win->sidelobe_rolloff=-6.0; break;
    case SP_WIN_BARTLETT:
        win->main_lobe_3db=1.3*2.0/(double)N;
        win->main_lobe_6db=1.79*2.0/(double)N;
        win->peak_sidelobe=-26.5;
        win->sidelobe_rolloff=-12.0; break;
    case SP_WIN_PARZEN:
        win->main_lobe_3db=1.82*2.0/(double)N;
        win->main_lobe_6db=2.56*2.0/(double)N;
        win->peak_sidelobe=-53.0;
        win->sidelobe_rolloff=-24.0; break;
    default:break;
    }
    return 0;
}

/* Apply window to signal: y[n] = x[n] * w[n]. */
int sp_window_apply(const sp_vector_t *x, const sp_window_t *win,
                    sp_vector_t *y)
{
    size_t i;
    if(!x||!win||!y||!x->data||!win->coeff||!y->data)return -1;
    if(x->length!=win->length||y->length!=x->length)return -1;
    for(i=0;i<x->length;i++)y->data[i]=x->data[i]*win->coeff[i];
    return 0;
}

/* Free window resources. */
void sp_window_free(sp_window_t *win)
{
    if(win){free(win->coeff);win->coeff=NULL;win->length=0;}
}

int sp_window_create(sp_window_type_t type, size_t length,
                     sp_window_t *win, double param)
{
    if(!win||length<2)return -1;
    memset(win,0,sizeof(sp_window_t));
    win->coeff=(sp_real_t*)malloc(length*sizeof(sp_real_t));
    if(!win->coeff)return -1;
    win->length=length; win->type=type;
    switch(type){
    case SP_WIN_RECTANGULAR: win_rectangular(win->coeff,length);break;
    case SP_WIN_HANN: win_hann(win->coeff,length);break;
    case SP_WIN_HAMMING: win_hamming(win->coeff,length);break;
    case SP_WIN_BLACKMAN: win_blackman(win->coeff,length);break;
    case SP_WIN_BLACKMAN_HARRIS: win_blackman_harris(win->coeff,length);break;
    case SP_WIN_NUTTALL: win_nuttall(win->coeff,length);break;
    case SP_WIN_FLATTOP: win_flattop(win->coeff,length);break;
    case SP_WIN_BARTLETT: win_bartlett(win->coeff,length);break;
    case SP_WIN_PARZEN: win_parzen(win->coeff,length);break;
    case SP_WIN_KAISER: win_kaiser(win->coeff,length,param);break;
    case SP_WIN_DOLPH_CHEBYSHEV:
        win_dolph_chebyshev(win->coeff,length,param>0.0?param:60.0);break;
    case SP_WIN_GAUSSIAN:
        win_gaussian(win->coeff,length,param>0.0?param:0.4);break;
    case SP_WIN_TUKEY:
        win_tukey(win->coeff,length,param>=0.0?param:0.5);break;
    default: free(win->coeff);win->coeff=NULL;return -1;
    }
    sp_window_compute_metrics(win);
    return 0;
}

int sp_window_compute_metrics(sp_window_t *win)
{
    size_t i,N=win->length;
    double sum_w=0.0,sum_w2=0.0;
    if(!win||!win->coeff||N<2)return -1;
    for(i=0;i<N;i++){sum_w+=win->coeff[i];sum_w2+=win->coeff[i]*win->coeff[i];}
    win->coherent_gain=sum_w/(double)N;
    win->noise_bandwidth=(sum_w!=0.0)?(double)N*sum_w2/(sum_w*sum_w):1.0;
    win->processing_loss=10.0*log10(win->noise_bandwidth);
    { double omg=M_PI/(double)N,Wr=0.0,Wi=0.0;
      for(i=0;i<N;i++){Wr+=win->coeff[i]*cos(omg*(double)i);Wi-=win->coeff[i]*sin(omg*(double)i);}
      double Wm=sqrt(Wr*Wr+Wi*Wi);
      win->scalloping_loss=(sum_w!=0.0)?-20.0*log10(Wm/sum_w):0.0; }
    win->worst_case_processing_loss=win->processing_loss+win->scalloping_loss;
    win->peak_sidelobe=0.0; win->sidelobe_rolloff=0.0;
    win->main_lobe_3db=0.0; win->main_lobe_6db=0.0;
    switch(win->type){
    case SP_WIN_RECTANGULAR:
        win->main_lobe_3db=0.89*2.0/(double)N;
        win->main_lobe_6db=1.21*2.0/(double)N;
        win->peak_sidelobe=-13.3;
        win->sidelobe_rolloff=-6.0; break;
    case SP_WIN_HANN:
        win->main_lobe_3db=1.44*2.0/(double)N;
        win->main_lobe_6db=2.0*2.0/(double)N;
        win->peak_sidelobe=-31.5;
        win->sidelobe_rolloff=-18.0; break;
    case SP_WIN_HAMMING:
        win->main_lobe_3db=1.3*2.0/(double)N;
        win->main_lobe_6db=1.81*2.0/(double)N;
        win->peak_sidelobe=-42.7;
        win->sidelobe_rolloff=-6.0; break;
    case SP_WIN_BLACKMAN:
        win->main_lobe_3db=1.68*2.0/(double)N;
        win->main_lobe_6db=2.35*2.0/(double)N;
        win->peak_sidelobe=-58.1;
        win->sidelobe_rolloff=-18.0; break;
    case SP_WIN_BLACKMAN_HARRIS:
        win->main_lobe_3db=1.9*2.0/(double)N;
        win->main_lobe_6db=2.72*2.0/(double)N;
        win->peak_sidelobe=-92.0;
        win->sidelobe_rolloff=-6.0; break;
    case SP_WIN_NUTTALL:
        win->main_lobe_3db=1.98*2.0/(double)N;
        win->main_lobe_6db=2.8*2.0/(double)N;
        win->peak_sidelobe=-98.0;
        win->sidelobe_rolloff=-6.0; break;
    case SP_WIN_FLATTOP:
        win->main_lobe_3db=2.94*2.0/(double)N;
        win->main_lobe_6db=3.82*2.0/(double)N;
        win->peak_sidelobe=-44.0;
        win->sidelobe_rolloff=-6.0; break;
    case SP_WIN_BARTLETT:
        win->main_lobe_3db=1.3*2.0/(double)N;
        win->main_lobe_6db=1.79*2.0/(double)N;
        win->peak_sidelobe=-26.5;
        win->sidelobe_rolloff=-12.0; break;
    case SP_WIN_PARZEN:
        win->main_lobe_3db=1.82*2.0/(double)N;
        win->main_lobe_6db=2.56*2.0/(double)N;
        win->peak_sidelobe=-53.0;
        win->sidelobe_rolloff=-24.0; break;
    default:break;
    }
    return 0;
}
