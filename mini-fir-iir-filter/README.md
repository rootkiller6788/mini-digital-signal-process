# mini-fir-iir-filter — FIR and IIR Digital Filter Design & Implementation

> Reference: Oppenheim & Schafer, "Discrete-Time Signal Processing", 3rd ed (2010)

## Module Status: COMPLETE ✅

- **L1 Definitions**: Complete (10 definitions)
- **L2 Core Concepts**: Complete (10 concepts)
- **L3 Mathematical Structures**: Complete (10 structures)
- **L4 Fundamental Laws**: Complete (7 laws, C + Lean)
- **L5 Algorithms/Methods**: Complete (10 algorithms)
- **L6 Canonical Problems**: Complete (8 problems, 3 end-to-end examples)
- **L7 Applications**: Partial+ (3 applications: Audio, ECG, FSK Modem)
- **L8 Advanced Topics**: Partial+ (5 topics: quantization, noise, sensitivity)
- **L9 Research Frontiers**: Partial (documented)
- **Total Score**: 17/18
- **include/ + src/ lines**: ≥ 3000 ✓

---

## Core Definitions

| Term | Definition |
|------|-----------|
| **FIR Filter** | H(z) = Σ_{k=0}^{N-1} b_k·z^{-k}, finite impulse response, inherently stable |
| **IIR Filter** | H(z) = B(z)/A(z), rational transfer function with poles |
| **Linear Phase** | FIR with symmetric/antisymmetric coefficients → constant group delay |
| **SOS** | Second-Order Section: biquad cascade, preferred IIR implementation |
| **Bilinear Transform** | s = 2/T·(1-z⁻¹)/(1+z⁻¹), maps analog to digital preserving stability |
| **Group Delay** | τ(ω) = -dφ/dω, measures signal envelope delay through filter |

## Core Theorems

| Theorem | Statement |
|---------|-----------|
| **Linear Phase Condition** | FIR has linear phase iff h[n] = ±h[N-1-n]. Group delay = (N-1)/2 constant. |
| **Bilinear Stability** | Re(s) < 0 ⇔ |z| < 1. Stable analog → stable digital via bilinear transform. |
| **Jury Stability Criterion** | All roots of A(z) inside unit circle iff Jury table conditions hold. |
| **Parseval (FIR)** | Σ|h[n]|² = (1/2π)∫|H(e^{jω})|² dω. Energy conservation. |
| **Butterworth Magnitude** | |H(jΩ)|² = 1/(1+(Ω/Ωc)^{2N}). Maximally flat passband. |
| **Kaiser Order Estimate** | N ≈ (A-7.95)/(2.285·Δω) for A > 21 dB stopband attenuation. |

## Core Algorithms

| Algorithm | Function | Description |
|-----------|----------|-------------|
| Window Method | `fir_design_window()` | FIR design with 8 window types (Hann, Hamming, Blackman, Kaiser, etc.) |
| Frequency Sampling | `fir_design_freq_sampling()` | FIR design by IDFT of desired frequency samples |
| Parks-McClellan | `fir_design_parks_mcclellan()` | Equiripple FIR via iterative Remez exchange |
| Bilinear Transform | `iir_design_bilinear()` | IIR design from analog prototype with pre-warping |
| Impulse Invariance | `iir_design_impulse_invariance()` | IIR design by sampling analog impulse response |
| DF→SOS Conversion | `iir_df_to_sos()` | Decompose high-order IIR into biquad cascade |
| Lattice Conversion | `fir_to_lattice()` / `iir_df_to_lattice_ladder()` | Reflection coefficient representation |
| Jury Stability Test | `jury_stability_test()` | Determine stability without root finding |

## Canonical Problems

| Problem | Example | Description |
|---------|---------|-------------|
| Audio Lowpass | `examples/ex_audio_lowpass.c` | 1 kHz tone + 8 kHz noise → FIR lowpass at 3 kHz |
| ECG Denoising | `examples/ex_ecg_denoise.c` | 50/60 Hz powerline interference removal with comb notch |
| FSK Bandpass | `examples/ex_comm_bandpass.c` | Bell 202 modem (1200/2200 Hz) bandpass filter |
| Hilbert Transformer | `fir_design_hilbert()` | 90° phase shift for analytic signal |
| Differentiator | `fir_design_differentiator()` | Digital derivative (Type III FIR) |
| Half-Band | `fir_design_halfband()` | Efficient decimation/interpolation filter |

## Nine-School Course Mapping

| School | Course | Topics Covered |
|--------|--------|----------------|
| MIT | 6.003 Signal Processing | FIR/IIR design, window method, bilinear transform |
| Stanford | EE102A Signal Processing | Equiripple design, impulse invariance |
| Berkeley | EE123 DSP | Filter structures (DF-I, DF-II, lattice, parallel) |
| Illinois | ECE 310 DSP | Kaiser window, frequency sampling |
| Michigan | EECS 351 DSP | SOS cascade, biquad stability |
| Georgia Tech | ECE 4270 DSP | Parks-McClellan, half-band filters |
| TU Munich | Signal Processing | Butterworth/Chebyshev prototypes |
| ETH | 227-0427 Signal Processing | Quantization effects, pole sensitivity |
| 清华 | 数字信号处理 | Comprehensive FIR/IIR design coverage |

## Building

```bash
make              # Build library, tests, and examples
make test         # Run all tests (26 tests, 0 failures)
make examples     # Build examples only
make lines        # Line count report
make clean        # Remove build artifacts
```

## File Structure

```
mini-fir-iir-filter/
├── Makefile
├── README.md                    ← This file
├── include/
│   ├── fir_filter.h             FIR filter data structures & API
│   ├── iir_filter.h             IIR filter data structures & API
│   ├── filter_design.h          Unified design framework
│   ├── filter_structures.h      Lattice, parallel, DF2T structures
│   └── filter_analysis.h        Frequency analysis, stability, quantization
├── src/
│   ├── fir_filter.c             FIR convolution, window/freq-samp/Remez design
│   ├── iir_filter.c             IIR DF1/DF2T, bilinear/impulse design, SOS
│   ├── filter_design.c          Unified design, analog prototypes, freq transforms
│   ├── filter_structures.c      Lattice, parallel, DF2T, SOS optimization
│   ├── filter_analysis.c        Jury test, root finding (QR), quantization
│   └── filter_lean.lean         Lean 4 formalization (stability, linear phase, Parseval)
├── tests/
│   ├── test_fir.c               13 FIR tests (convolution, design, windows, classification)
│   └── test_iir.c               14 IIR tests (DF1/DF2T, bilinear, SOS, stability, allpass)
├── examples/
│   ├── ex_audio_lowpass.c       Audio denoising (FIR Kaiser)
│   ├── ex_ecg_denoise.c         ECG powerline removal (IIR comb)
│   └── ex_comm_bandpass.c       FSK modem bandpass (IIR Butterworth)
└── docs/
    ├── knowledge-graph.md       L1-L9 knowledge map
    ├── coverage-report.md       Detailed coverage assessment
    ├── gap-report.md            Gaps and resolution plan
    ├── course-alignment.md      Nine-school curriculum mapping
    └── course-tree.md           Prerequisites and dependency tree
```
