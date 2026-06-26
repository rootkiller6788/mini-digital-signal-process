double sp_integrate_psd(const sp_psd_t *psd)
{
    size_t i; double total = 0.0;
    if(!psd || !psd->psd || psd->num_bins < 2) return 0.0;
    for(i = 0; i < psd->num_bins - 1; i++) {
        double df = psd->freq[i+1] - psd->freq[i];
        total += 0.5 * (psd->psd[i] + psd->psd[i+1]) * df;
    }
    return total;
}

void sp_psd_free(sp_psd_t *psd)
{
    if(psd) { free(psd->psd); free(psd->freq);
        psd->psd = NULL; psd->freq = NULL; psd->num_bins = 0; }
}
