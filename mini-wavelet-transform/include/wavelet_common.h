#ifndef WAVELET_COMMON_H
#define WAVELET_COMMON_H

#include <stddef.h>
#include <stdint.h>
#include <math.h>

#ifndef M_SQRT2
#define M_SQRT2 1.41421356237309504880
#endif

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1: Core Definitions - Wavelet Families and Types
 * ========================================================================= */

/**
 * @brief Wavelet family identifiers
 *
 * Wavelets are waveforms of limited duration with zero mean.
 * A wavelet psi(t) must satisfy the admissibility condition:
 *   C_psi = integral(|Psi(omega)|^2 / |omega| d omega) < infinity
 * This implies Psi(0) = 0, i.e., the wavelet has zero mean.
 */
typedef enum {
    WAVELET_HAAR            = 0,
    WAVELET_DAUBECHIES_2    = 1,
    WAVELET_DAUBECHIES_4    = 2,
    WAVELET_DAUBECHIES_6    = 3,
    WAVELET_DAUBECHIES_8    = 4,
    WAVELET_DAUBECHIES_10   = 5,
    WAVELET_SYMLET_4        = 6,
    WAVELET_SYMLET_6        = 7,
    WAVELET_SYMLET_8        = 8,
    WAVELET_COIFLET_6       = 9,
    WAVELET_COIFLET_12      = 10,
    WAVELET_COIFLET_18      = 11,
    WAVELET_BIORTHOGONAL_22 = 12,
    WAVELET_BIORTHOGONAL_44 = 13,
    WAVELET_MEXICAN_HAT     = 14,
    WAVELET_MORLET          = 15,
    WAVELET_GAUSSIAN_DERIV  = 16,
    WAVELET_SHANNON         = 17
} wavelet_family_t;

typedef enum {
    WAVELET_MODE_DWT       = 0,
    WAVELET_MODE_IDWT      = 1,
    WAVELET_MODE_CWT       = 2,
    WAVELET_MODE_SWT       = 3,
    WAVELET_MODE_LIFTING   = 4,
    WAVELET_MODE_PACKET    = 5
} wavelet_mode_t;

typedef enum {
    WAVELET_EXT_ZEROPAD   = 0,
    WAVELET_EXT_PERIODIC  = 1,
    WAVELET_EXT_SYMMETRIC = 2,
    WAVELET_EXT_CONSTANT  = 3,
    WAVELET_EXT_SPLINE    = 4
} wavelet_extension_t;

typedef enum {
    WAVELET_THRESH_HARD        = 0,
    WAVELET_THRESH_SOFT        = 1,
    WAVELET_THRESH_SEMISOFT    = 2,
    WAVELET_THRESH_GARROTE     = 3,
    WAVELET_THRESH_FIRM        = 4,
    WAVELET_THRESH_SCAD        = 5
} wavelet_threshold_t;

typedef enum {
    WAVELET_COMPRESS_EZW       = 0,
    WAVELET_COMPRESS_SPIHT     = 1,
    WAVELET_COMPRESS_RUNLENGTH = 2,
    WAVELET_COMPRESS_THRESHOLD = 3
} wavelet_compress_type_t;

/* =========================================================================
 * L1: Wavelet Filter Bank Structure
 * ========================================================================= */

/**
 * Analysis filters: h_dec_lo (low-pass), h_dec_hi (high-pass)
 * Synthesis filters: h_rec_lo (low-pass), h_rec_hi (high-pass)
 * Orthogonal case: h_rec = time-reverse of h_dec
 *
 * Perfect reconstruction (Z-domain):
 *   H(z)*H_tilde(z) + G(z)*G_tilde(z) = 2
 *   H(-z)*H_tilde(z) + G(-z)*G_tilde(z) = 0
 *
 * Vanishing moments condition (k=0..N-1):
 *   Sum_n (-1)^n * n^k * h[n] = 0
 */
typedef struct {
    wavelet_family_t family;
    int              filter_order;
    int              vanishing_moments;
    double          *h_dec_lo;
    double          *h_dec_hi;
    double          *h_rec_lo;
    double          *h_rec_hi;
    double           orthogonality_tol;
    int              is_orthogonal;
    const char      *name;
    const char      *reference;
} wavelet_filter_t;

/* =========================================================================
 * L1: DWT Configuration (Mallat, 1989)
 * ========================================================================= */

typedef struct {
    const wavelet_filter_t *filter;
    wavelet_extension_t     extension;
    int                     max_levels;
    int                     input_len;
    int                     orig_len;
    double                 *coeff;
    int                    *bookmark;
    double                 *workspace;
} wavelet_dwt_config_t;

/* =========================================================================
 * L1: CWT Configuration
 * ========================================================================= */

/**
 * CWT(a,b) = (1/sqrt(|a|)) * integral(x(t)*psi*((t-b)/a) dt)
 * Small a = high frequency, large a = low frequency
 */
typedef struct {
    wavelet_family_t family;
    int              signal_len;
    int              num_scales;
    int              num_translations;
    double           scale_min;
    double           scale_max;
    double           scale_base;
    double          *scales;
    double          *cwt_coeff;
    double          *workspace;
    double          *mother_psi;
    int              mother_len;
} wavelet_cwt_config_t;

/* =========================================================================
 * L1: Wavelet Packet Structure (Coifman & Wickerhauser, 1992)
 * ========================================================================= */

typedef struct {
    const wavelet_filter_t *filter;
    wavelet_extension_t     extension;
    int                     max_levels;
    int                     signal_len;
    double                 *node_coeff;
    double                 *best_basis;
    int                    *node_map;
    double                  entropy_thresh;
    int                     best_level;
} wavelet_packet_config_t;

/* =========================================================================
 * L1: Denoising Configuration (Donoho & Johnstone, 1994)
 * ========================================================================= */

/**
 * Universal threshold: T = sigma * sqrt(2*log(N))
 * Noise sigma est: sigma_hat = MAD(|cD_1|) / 0.6745
 */
typedef struct {
    const wavelet_filter_t *filter;
    wavelet_threshold_t     thresh_type;
    double                  threshold;
    double                  noise_sigma;
    int                     max_levels;
    wavelet_extension_t     extension;
    int                     use_scale_dependent;
    double                 *level_thresholds;
    double                  mad_scale;
    int                     signal_len;
} wavelet_denoise_config_t;

/* =========================================================================
 * L1: Compression Configuration
 * ========================================================================= */

typedef struct {
    const wavelet_filter_t *filter;
    wavelet_compress_type_t method;
    int                     max_levels;
    double                  quant_step;
    double                  cr_target;
    double                  psnr_target;
    int                     signal_len;
    int                     compressed_len;
    double                 *coefficients;
    uint8_t                *bitstream;
    int                     bitstream_len;
    double                  actual_cr;
    double                  actual_psnr;
} wavelet_compress_config_t;

/* =========================================================================
 * L1: 2D DWT Configuration (tensor product of 1D DWT)
 * ========================================================================= */

typedef struct {
    const wavelet_filter_t *filter;
    wavelet_extension_t     extension;
    int                     rows;
    int                     cols;
    int                     max_levels;
    double                 *data;
    double                 *workspace;
} wavelet_dwt2d_config_t;

/* =========================================================================
 * L1: Lifting Scheme (Sweldens, 1996)
 * ========================================================================= */

typedef struct {
    int             filter_len;
    double         *predict_coeff;
    double         *update_coeff;
    int             num_lifting_steps;
    int             is_integer;
    int             signal_len;
    double         *even_samples;
    double         *odd_samples;
    int            *even_int;
    int            *odd_int;
} wavelet_lifting_config_t;

/* =========================================================================
 * L1: Signal and Metrics Structures
 * ========================================================================= */

typedef struct {
    int      length;
    double  *data;
    double   mean;
    double   variance;
    double   energy;
    int      power_of_two;
} wavelet_signal_t;

typedef struct {
    double   mse;
    double   psnr;
    double   snr;
    double   compression_ratio;
    double   energy_retained;
    double   sparsity;
    double   zero_cnt;
    double   entropy_shannon;
    double   entropy_log;
} wavelet_metrics_t;

/* =========================================================================
 * Core API Declarations
 * ========================================================================= */

/* Filter bank */
int  wavelet_filter_init(wavelet_family_t family, int order,
                         wavelet_filter_t *filter);
void wavelet_filter_free(wavelet_filter_t *filter);
int  wavelet_max_levels(int signal_len, int filter_len);
int  wavelet_filter_validate(const wavelet_filter_t *filter);
int  wavelet_filter_load_standard(wavelet_family_t family,
                                  wavelet_filter_t *filter);

/* Signal utilities */
void wavelet_signal_init(int length, wavelet_signal_t *sig);
void wavelet_signal_free(wavelet_signal_t *sig);
void wavelet_signal_stats(wavelet_signal_t *sig);
int  wavelet_pad_power_of_two(wavelet_signal_t *sig);
void wavelet_unpad(wavelet_signal_t *sig, int orig_len);

/* Boundary extension */
double *wavelet_extend_signal(const double *sig, int sig_len,
                              int filter_len, wavelet_extension_t ext,
                              int *extended_len);
void wavelet_boundary_extend(double *signal, int sig_len,
                             int left_ext, int right_ext,
                             wavelet_extension_t method);

/* Convolution with decimation/interpolation */
void wavelet_conv_down(const double *x, int len_x,
                       const double *h, int len_h,
                       double *y, int *len_y);
void wavelet_up_conv(const double *x, int len_x,
                     const double *h, int len_h,
                     double *y, int *len_y);

/* Metrics */
void wavelet_compute_metrics(const double *original,
                             const double *processed,
                             int length,
                             wavelet_metrics_t *metrics);
double wavelet_snr_improvement(const double *clean,
                               const double *noisy,
                               const double *denoised,
                               int length);

/* Utilities */
int wavelet_is_power_of_two(int n);
int wavelet_next_power_of_two(int n);
double wavelet_median(double *data, int n);
double wavelet_mad(const double *data, int n);
void wavelet_sort_double(double *data, int n);
double wavelet_shannon_entropy(const double *coeff, int n);
double wavelet_log_energy_entropy(const double *coeff, int n);

#ifdef __cplusplus
}
#endif

#endif /* WAVELET_COMMON_H */
