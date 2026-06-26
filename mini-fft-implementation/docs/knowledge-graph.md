# Knowledge Graph — mini-fft-implementation

## L1: Definitions (Complete ✅)
| # | Term | Definition | Code |
|---|------|-----------|------|
| 1 | DFT | X[k] = Σ_{n=0}^{N-1} x[n]·W_N^{nk} | `fft_direct_dft()` |
| 2 | IDFT | x[n] = (1/N)·Σ X[k]·W_N^{-nk} | `fft_direct_dft(INVERSE)` |
| 3 | Twiddle Factor | W_N^k = exp(-j·2π·k/N) | `fft_twiddle()` |
| 4 | Butterfly | Core FFT operation: E±W·O | `fft_radix2_dit()` |
| 5 | Bit-Reversal | Index reordering by reversed binary digits | `fft_bit_reverse()` |
| 6 | Radix | Base factor of DFT decomposition (2,4,split) | `fft_radix_t` |
| 7 | Complex Number | a+jb, magnitude, phase | `fft_complex_t` |
| 8 | In-place FFT | O(1) auxiliary storage algorithm | `fft_radix2_dit()` |
| 9 | Spectral Leakage | Energy spread due to finite window | `window_obj_t` |
| 10 | Zero-Padding | Appending zeros to increase FFT resolution | `fft_zero_pad()` |
| 11 | Power Spectrum | P[k] = |X[k]|² / N | `spectrum_t` |
| 12 | Window Function | Multiplicative tapering to control side-lobes | `window_create()` |
| 13 | Circular Convolution | y[n] = Σ x[m]·h[(n-m) mod N] | `fft_circular_convolution()` |
| 14 | Coherent Gain | CG = (1/N)·Σ w[n] | `window_obj_t.coherent_gain` |
| 15 | ENBW | Equivalent noise bandwidth of window | `window_obj_t.equiv_noise_bw` |

## L2: Core Concepts (Complete ✅)
| # | Concept | Description | Code |
|---|---------|-------------|------|
| 1 | Cooley-Tukey DIT | Even/odd decomposition: X[k]=E[k]+W_N^k·O[k] | `fft_radix2_dit()` |
| 2 | Cooley-Tukey DIF | Frequency decomposition: X[2k], X[2k+1] | `fft_radix2_dif()` |
| 3 | Conjugate Symmetry | For real x[n], X[N-k]=X*[k] | `fft_real()` |
| 4 | Divide-and-Conquer | Recursive DFT → O(N log N) | `fft_radix2_dit_recursive()` |
| 5 | Fast Convolution | y = IFFT(FFT(x_pad)·FFT(h_pad)) | `fft_linear_convolution()` |
| 6 | Overlap-Add | Block-based convolution for long signals | `fft_overlap_add()` |
| 7 | Overlap-Save | Circular convolution with overlap-discard | `fft_overlap_save()` |
| 8 | Periodogram | PSD estimate from one DFT block | `spectrum_periodogram()` |
| 9 | Welch Method | Averaged periodograms for reduced variance | `spectrum_welch()` |
| 10 | FFT Plan | Precomputed twiddle/bit-rev for repeated use | `fft_plan_t` |

## L3: Mathematical Structures (Complete ✅)
| # | Structure | Description | Code |
|---|-----------|-------------|------|
| 1 | Fourier Matrix | F_N[n,k] = W_N^{n·k} | `fourierMatrixElement` (Lean) |
| 2 | Orthogonal Decomposition | F^H·F = N·I | `fourier_orthogonality` (Lean) |
| 3 | Complex Number Field | (a+bj)+(c+dj), (a+bj)(c+dj) | `fft_complex_*` |
| 4 | Roots of Unity | W_N^N = 1, W_N^{N/2} = -1 | `twiddle_periodic` (Lean) |
| 5 | Convolution Algebra | DFT(x⊛h) = DFT(x)·DFT(h) | `fft_circular_convolution()` |
| 6 | Conjugate Symmetry | Real input → symmetric spectrum | `fft_real()` |
| 7 | Tensor Product (2D FFT) | Row-column decomposition | `fft_2d()` |
| 8 | Dirichlet Kernel | Sinc interpolation of DFT samples | `spectrum_interpolate()` |

## L4: Fundamental Laws (Complete ✅)
| # | Law | Statement | Code (C + Lean) |
|---|-----|-----------|-----------------|
| 1 | Parseval's Theorem | Σ|x[n]|² = (1/N)·Σ|X[k]|² | `fft_verify_parseval()` + Lean |
| 2 | Convolution Theorem | DFT(x⊛h) = DFT(x)·DFT(h) | `fft_verify_convolution_theorem()` + Lean |
| 3 | Nyquist-Shannon | f_s ≥ 2·f_max for alias-free sampling | `fft_frequency_axis()` |
| 4 | Time-Freq Duality | Narrow in time ↔ wide in frequency | `spectrum_power_bandwidth()` |
| 5 | FFT O(N log N) | N² > (3N/2)·log₂(N) for N≥4 | `fft_asymptotic_speedup` (Lean) |
| 6 | Bit-Reversal Involution | bitrev(bitrev(i)) = i | `bitReverse_bound` (Lean) |

## L5: Algorithms/Methods (Complete ✅)
| # | Algorithm | Complexity | Code |
|---|-----------|-----------|------|
| 1 | Radix-2 DIT FFT | O(N log N) | `fft_radix2_dit()` |
| 2 | Radix-2 DIF FFT | O(N log N) | `fft_radix2_dif()` |
| 3 | Recursive DIT FFT | O(N log N) | `fft_radix2_dit_recursive()` |
| 4 | Split-Radix FFT | ~4N log N - 6N + 8 | `fft_split_radix()` |
| 5 | Mixed-Radix FFT | O(N log N) composite N | `fft_mixed_radix()` |
| 6 | Goertzel Algorithm | O(N) per bin | `fft_goertzel()` |
| 7 | Bluestein (Chirp-Z) | O(N log N) arbitrary N | `fft_bluestein()` |
| 8 | Rader (Prime N) | O(N log N) via convolution | `fft_rader_prime()` |
| 9 | Real FFT (N/2 complex) | ~50% savings | `fft_real()` |
| 10 | Two-Real FFT Packing | 2 real FFTs = 1 complex FFT | `fft_two_real()` |
| 11 | Overlap-Add Convolution | Block-based O(N log N) | `fft_overlap_add()` |
| 12 | Overlap-Save Convolution | Block-based O(N log N) | `fft_overlap_save()` |
| 13 | Pruned FFT | < O(N log N) for sparse data | `fft_pruned_in2()` |
| 14 | 2D FFT | O(MN log MN) | `fft_2d()` |
| 15 | Window Generation | O(N) | `window_create()` |
| 16 | Welch PSD | O(K·N log N) | `spectrum_welch()` |

## L6: Canonical Problems (Complete ✅)
| # | Problem | Example | Code |
|---|---------|---------|------|
| 1 | Multi-tone Spectral Analysis | Identify unknown frequencies in noisy signal | `ex_spectrum_analyzer.c` |
| 2 | Fast Convolution (Reverb) | Apply room IR via overlap-add | `ex_fast_convolution.c` |
| 3 | OFDM Modulation | QPSK-OFDM baseband with cyclic prefix | `ex_ofdm_modem.c` |
| 4 | DTMF Tone Detection | Detect dial tones via Goertzel | `fft_dtmf_detect()` |
| 5 | Power Spectrum Estimation | Welch PSD for noisy signals | `spectrum_welch()` / `test_welch_psd` |
| 6 | Real FFT for Audio | Half-spectrum processing | `fft_real()` / `fft_ireal()` |
| 7 | Time-Delay Estimation | Cross-correlation via FFT | `fft_estimate_delay()` |

## L7: Applications (Partial+ ✅)
| # | Application | Domain | Code |
|---|-------------|--------|------|
| 1 | OFDM Baseband Modem | Wireless (WiFi/LTE/5G) | `ex_ofdm_modem.c` |
| 2 | Audio Spectrum Analyzer | Audio DSP | `ex_spectrum_analyzer.c` |
| 3 | Room Acoustics (Reverb) | Audio Engineering | `ex_fast_convolution.c` |
| 4 | DTMF Decoder (PSTN) | Telephony | `fft_dtmf_detect()` |

## L8: Advanced Topics (Partial+ ✅)
| # | Topic | Description | Code |
|---|-------|-------------|------|
| 1 | Split-Radix FFT | Minimal-operation-count power-of-2 FFT | `fft_split_radix()` |
| 2 | Bluestein Chirp-Z | FFT for arbitrary N via convolution | `fft_bluestein()` |
| 3 | Rader's Algorithm | FFT for prime-length transforms | `fft_rader_prime()` |
| 4 | Pruned FFT | Skip computation for zero inputs/outputs | `fft_pruned_in2/out()` |
| 5 | Mixed-Radix FFT | Composite N via row-column decomposition | `fft_mixed_radix()` |

## L9: Research Frontiers (Partial ✅)
| # | Topic | Description | Status |
|---|-------|-------------|--------|
| 1 | Sparse FFT (sFFT) | Sub-linear time FFT for sparse spectra | Documented |
| 2 | Quantum Fourier Transform | Exponential speedup on quantum computers | Documented |
| 3 | Non-uniform FFT (NUFFT) | FFT for non-uniformly sampled data | Documented |
