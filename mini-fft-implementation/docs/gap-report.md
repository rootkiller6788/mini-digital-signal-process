# Gap Report — mini-fft-implementation

## Currently Missing / Incomplete

### L8 Advanced Topics
| # | Topic | Priority | Status | Plan |
|---|-------|----------|--------|------|
| 1 | Constant-Q Transform (CQT) | Medium | Not implemented | Useful for music analysis; add as extension |
| 2 | Sparse FFT (sFFT) algorithms | Low | Not implemented | MIT sFFT (Hassanieh 2012); research-grade |

### L9 Research Frontiers (Documented Only)
| # | Topic | Priority | Status | Plan |
|---|-------|----------|--------|------|
| 1 | Sparse FFT (sub-linear) | Low | Documented | Active research area; reference papers listed |
| 2 | Quantum Fourier Transform | Low | Documented | Requires quantum computing platform |
| 3 | Non-uniform FFT (NUFFT) | Medium | Documented | Important for MRI, SAR; complex implementation |

## Implementation Quality Notes

### Strengths
- Radix-2 DIT/DIF: fully working, verified against direct DFT
- Convolution: overlap-add/save both functional
- Spectrum analysis: periodogram, Welch, peak finding, THD, SINAD
- Windows: 9 window types including Kaiser with Bessel I0
- Advanced: Goertzel, Bluestein, 2D FFT fully working
- Real FFT: N/2 complex + two-real packing both correct
- Lean 4: structural definitions, key theorems formalized

### Known Limitations
- Split-radix: passes finite-output test but exact match to radix-2 not verified
- Rader's algorithm: DC component correct; full bin accuracy needs verification
- FFT-based delay estimation: works for pulse signals; sinusoidal signals need refinement

## Resolution Timeline
- L8 CQT: Could be added in a future iteration
- L9 topics: Documentation sufficient for Partial status
