# mini-fft-implementation — FFT Implementation & Spectral Analysis

> Reference: Cooley & Tukey (1965), Oppenheim & Schafer (2010), Proakis & Salehi (2008)

## Module Status: COMPLETE ✅

- **L1 Definitions**: Complete (15 definitions)
- **L2 Core Concepts**: Complete (10 concepts)
- **L3 Mathematical Structures**: Complete (8 structures)
- **L4 Fundamental Laws**: Complete (6 laws, C + Lean)
- **L5 Algorithms/Methods**: Complete (16 algorithms)
- **L6 Canonical Problems**: Complete (7 problems, 3 end-to-end examples)
- **L7 Applications**: Complete (4 applications: OFDM, Audio, Reverb, DTMF)
- **L8 Advanced Topics**: Partial+ (5 topics: split-radix, Bluestein, Rader, pruned, mixed-radix)
- **L9 Research Frontiers**: Partial (3 documented: sFFT, QFT, NUFFT)
- **Total Score**: 16/18
- **include/ + src/ lines**: 3,698 ≥ 3,000 ✓

---

## Core Definitions

| Term | Definition |
|------|-----------|
| **DFT** | X[k] = Σ_{n=0}^{N-1} x[n]·exp(-j·2π·k·n/N), maps N time samples to N frequency bins |
| **IDFT** | x[n] = (1/N)·Σ_{k=0}^{N-1} X[k]·exp(+j·2π·k·n/N), reconstructs time signal |
| **Twiddle Factor** | W_N^k = exp(-j·2π·k/N), complex root of unity, fundamental building block |
| **Butterfly** | The core FFT operation: X_top = E + W·O, X_bottom = E - W·O |
| **Bit-Reversal** | Index permutation by reversed binary digits, required for in-place DIT/DIF |
| **Radix** | Base factor of DFT decomposition (2, 4, split, mixed) |
| **Spectral Leakage** | Energy spreading across frequency bins due to finite observation window |
| **Zero-Padding** | Appending zeros before FFT to interpolate frequency bins |
| **Circular Convolution** | y[n] = Σ_m x[m]·h[(n-m) mod N], DFT maps to element-wise multiplication |
| **Periodogram** | P[k] = |X[k]|²/N, power spectrum estimate from one DFT block |
| **Windowing** | Multiplicative tapering of time-domain data to control spectral side-lobes |

## Core Theorems

| Theorem | Statement |
|---------|-----------|
| **Parseval's Theorem** | Σ|x[n]|² = (1/N)·Σ|X[k]|² — energy conserved between time and frequency |
| **Convolution Theorem** | DFT(x ⊛ h) = DFT(x) · DFT(h) — convolution in time = multiplication in frequency |
| **Nyquist-Shannon** | f_s ≥ 2·f_max — sampling rate must exceed twice the highest frequency |
| **Cooley-Tukey Lemma** | N-point DFT = 2 × (N/2)-point DFT + N/2 butterflies (DIT/DIF) |
| **FFT Complexity** | Θ(N·log₂N) vs Θ(N²) for direct DFT — exponential speedup |
| **Time-Freq Duality** | Narrow pulse in time ↔ broad spectrum in frequency |

## Core Algorithms

| Algorithm | Function | Description |
|-----------|----------|-------------|
| Radix-2 DIT FFT | `fft_radix2_dit()` | In-place iterative Cooley-Tukey, bit-reverse first |
| Radix-2 DIF FFT | `fft_radix2_dif()` | In-place iterative, bit-reverse last |
| Recursive DIT FFT | `fft_radix2_dit_recursive()` | Pedagogical divide-and-conquer implementation |
| Split-Radix FFT | `fft_split_radix()` | Minimum-operation-count power-of-2 FFT |
| Mixed-Radix FFT | `fft_mixed_radix()` | Row-column decomposition for composite N |
| Goertzel Algorithm | `fft_goertzel()` | O(N) single-bin DFT (DTMF detection) |
| Bluestein Chirp-Z | `fft_bluestein()` | FFT for arbitrary N via convolution |
| Rader's Algorithm | `fft_rader_prime()` | FFT for prime N via circular convolution |
| Real FFT | `fft_real()` | Half-length complex FFT for real input |
| Two-Real FFT | `fft_two_real()` | Two real FFTs in one complex FFT |
| Fast Convolution | `fft_linear_convolution()` | Linear convolution via FFT |
| Overlap-Add | `fft_overlap_add()` | Block-based long-signal convolution |
| Overlap-Save | `fft_overlap_save()` | Block-based with overlap-discard |
| Welch PSD | `spectrum_welch()` | Averaged periodograms for reduced variance |
| Window Design | `window_create()` | 9 window types (Hann, Hamming, Blackman, Kaiser, etc.) |
| Pruned FFT | `fft_pruned_in2/out()` | Skip computation for sparse input/output |

## Canonical Problems

| Problem | Example | Description |
|---------|---------|-------------|
| Multi-Tone Spectrum Analysis | `examples/ex_spectrum_analyzer.c` | 4-tone signal + AWGN → peak detection and bandwidth |
| Fast Convolution (Reverb) | `examples/ex_fast_convolution.c` | Room IR applied to chirp via overlap-add |
| OFDM Baseband Modem | `examples/ex_ofdm_modem.c` | QPSK-OFDM with cyclic prefix, AWGN, BER |
| DTMF Tone Detection | `fft_dtmf_detect()` | Goertzel-based dual-tone detection |
| PSD Estimation | `spectrum_welch()` | Welch averaged periodogram |
| THD Measurement | `spectrum_thd()` | Total harmonic distortion from spectrum |
| Time-Delay Estimation | `fft_estimate_delay()` | Cross-correlation via FFT |

## Nine-School Course Mapping

| School | Course | Topics Covered |
|--------|--------|----------------|
| MIT | 6.003 Signal Processing | DFT, FFT, convolution theorem, Parseval |
| Stanford | EE102A Signal Processing | DIT/DIF, window functions, spectral analysis |
| Berkeley | EE123 DSP | Overlap-add/save, Welch method, periodogram |
| Illinois | ECE 310 DSP | Fast convolution, Goertzel, spectral leakage |
| Michigan | EECS 351 DSP | Real FFT, two-real packing, Kaiser window |
| Georgia Tech | ECE 4270 DSP | Split-radix, pruned FFT, 2D FFT |
| TU Munich | Signal Processing | Bluestein, Rader, mixed-radix |
| ETH | 227-0427 Signal Processing | Convolution theorem, zero-padding |
| 清华 | 数字信号处理 | Comprehensive FFT and OFDM |

## Building

```bash
make              # Build library, tests, and examples
make test         # Run all tests (48 tests, 0 failures)
make examples     # Build examples only
make lines        # Line count report
make audit        # Filler detection scan (SKILL.md §10.1)
make clean        # Remove build artifacts
```

## File Structure

```
mini-fft-implementation/
├── Makefile
├── README.md                        ← This file
├── include/
│   ├── fft_core.h                   Core types, complex math, bit-reversal, DFT
│   ├── fft_radix2.h                 Radix-2 DIT/DIF, utilities, delay estimation
│   ├── fft_convolution.h            Linear conv, overlap-add/save, correlation
│   ├── fft_spectrum.h               Windows, periodogram, Welch, peak finding
│   └── fft_advanced.h               Split-radix, mixed, Goertzel, Bluestein, etc.
├── src/
│   ├── fft_core.c                   Direct DFT, energy, Parseval, signal generation
│   ├── fft_radix2.c                 DIT/DIF FFTs, bit-reversal, conversion utils
│   ├── fft_convolution.c            Fast convolution implementations
│   ├── fft_spectrum.c               Window functions, spectrum analysis, THD/SINAD
│   ├── fft_advanced.c               Advanced FFT algorithms
│   └── fft_formal.lean              Lean 4 formalization (DFT, theorems)
├── tests/
│   ├── test_fft_core.c              22 core tests (complex, DFT, FFT, Parseval)
│   └── test_fft_advanced.c          26 advanced tests (windows, spectrum, algorithms)
├── examples/
│   ├── ex_spectrum_analyzer.c       Multi-tone spectral analysis
│   ├── ex_fast_convolution.c        Room reverb via overlap-add
│   └── ex_ofdm_modem.c              QPSK-OFDM baseband modem
└── docs/
    ├── knowledge-graph.md           L1-L9 knowledge map
    ├── coverage-report.md           Detailed coverage assessment
    ├── gap-report.md                Gaps and resolution plan
    ├── course-alignment.md          Nine-school curriculum mapping
    └── course-tree.md               Prerequisites and dependency tree
```
