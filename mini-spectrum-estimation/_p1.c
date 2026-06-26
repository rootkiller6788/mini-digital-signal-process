/* ================================================================
 * SCHUSTER PERIODOGRAM (1898)
 * P_per[k] = (1/N) * |sum x[n] exp(-j*2*pi*k*n/N)|^2
 * Properties: asymptotically unbiased but INCONSISTENT.
 * ================================================================ */
int sp_periodogram(const sp_vector_t *x, size_t nfft, int remove_mean,
                   int use_log, sp_psd_t *result)
{
    size_t N = x->length, i;
    if(!x || !x->data || !result) return -1;
    if(nfft < N) nfft = N;
    sp_complex_t *cdata = (sp_complex_t*)calloc(nfft, sizeof(sp_complex_t));
    if(!cdata) return -1;
    double mean = 0.0;
    if(remove_mean) {
        for(i = 0; i < N; i++) mean += x->data[i];
        mean /= (double)N;
    }
    for(i = 0; i < N; i++) cdata[i] = (x->data[i] - mean) + 0.0*I;
    sp_cvector_t cx; cx.data = cdata; cx.length = nfft;
    sp_fft_radix2(&cx, 0);
    result->num_bins = nfft/2 + 1;
    result->psd = (sp_real_t*)malloc(result->num_bins * sizeof(sp_real_t));
    result->freq = (sp_real_t*)malloc(result->num_bins * sizeof(sp_real_t));
    if(!result->psd || !result->freq) { free(cdata); return -1; }
    result->total_power = 0.0;
    for(i = 0; i < result->num_bins; i++) {
        double mag2 = creal(cdata[i])*creal(cdata[i]) + cimag(cdata[i])*cimag(cdata[i]);
        result->psd[i] = mag2 / (double)N;
        result->freq[i] = (double)i / (double)nfft;
    }
    for(i = 1; i < result->num_bins - 1; i++) result->psd[i] *= 2.0;
    for(i = 0; i < result->num_bins; i++) result->total_power += result->psd[i];
    result->total_power /= (double)nfft;
    if(use_log) {
        for(i = 0; i < result->num_bins; i++) {
            double val = result->psd[i];
            result->psd[i] = (val > 1e-30) ? 10.0*log10(val) : -300.0;
        }
    }
    result->fs = 0.0; result->resolution = 1.0/(double)nfft;
    free(cdata);
    return 0;
}
