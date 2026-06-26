# mini-multirate-dsp

Multirate Digital Signal Processing — complete implementation of decimation, interpolation, sample rate conversion, polyphase filters, CIC filters, half-band filters, filter banks, and real-world applications.

## Module Status: COMPLETE ✅

- **L1 Definitions**: Complete (10 core data structures: decimator, interpolator, SRC ratio, polyphase I/II, CIC, half-band, multistage, subband, quality, Farrow)
- **L2 Core Concepts**: Complete (aliasing, imaging, Noble identities, commutator model, multistage efficiency)
- **L3 Mathematical Structures**: Complete (polyphase decomposition, z-transform analysis, DFT-modulated filter banks)
- **L4 Fundamental Laws**: Complete (Nyquist for multirate, Noble I/II, perfect reconstruction, power complementarity, energy conservation)
- **L5 Algorithms**: Complete (polyphase decimation/interpolation, CIC decimator/interpolator, compensation filter, half-band design, Nyquist filter, Kaiser window, rational SRC, multistage design, QMF, CQF, M-channel DFT FB, Farrow SRC)
- **L6 Canonical Problems**: Complete (rational SRC design, optimal multistage design, PR quality measurement, octave-band tree decomposition)
- **L7 Applications**: Complete (4 applications: audio 44.1k/48k SRC, SDR decimation chain, delta-sigma ADC decimation, subband speech coding)
- **L8 Advanced Topics**: Partial+ (3/5: Farrow structure, CQF exact PR, M-channel DFT filter bank; missing compressive sampling SRC, time-varying SRC)
- **L9 Research Frontiers**: Partial (documented, not implemented)

## Code Metrics

| Metric | Value |
|--------|-------|
| Header files (.h) | 5 files, 1600 lines |
| Source files (.c) | 5 files, 3303 lines |
| Lean 4 formalization | 1 file, 96 lines |
| **include/ + src/ total** | **4903 lines** ✅ |
| Test coverage | 25 tests |
| Examples | 3 end-to-end examples |

## Core Definitions (L1)

| Definition | C Type | Description |
|-----------|--------|-------------|
| Decimation factor M | decimator_config_t | y[n] = x[n*M]; requires anti-alias LPF |
| Interpolation factor L | interpolator_config_t | Zero-insert + anti-image LPF |
| SRC ratio L/M | src_ratio_t | Rational sample rate conversion |
| Polyphase decomposition | polyphase_decomp_t | H(z) = Sum z^{-k} E_k(z^M) |
| CIC filter | cic_config_t / cic_state_t | [(1-z^{-RM})/(1-z^{-1})]^N |
| Half-band filter | halfband_filter_t | h[2k]=0, h[0]=0.5 |
| Multistage chain | multistage_decimator_t | M = M1*M2*...*MK |
| Subband signal | subband_signal_t | M-channel critically-sampled |
| SRC quality | src_quality_t | Ripple, aliasing, SINAD, latency |
| Farrow SRC | arrow_src_t | Polynomial arbitrary-ratio SRC |

## Core Theorems (L4)

| Theorem | Formula | Verification |
|---------|---------|-------------|
| **Noble Identity I** | (down M){H(z)} = E_0(z^M)(down M) | 
oble_identity_verify_decim() |
| **Noble Identity II** | (up L){H(z)} = H(z^L)(up L) | 
oble_identity_verify_interp() |
| **Nyquist (Multirate)** | f_sig < fs/(2M) | Anti-alias filter design |
| **Perfect Reconstruction** | |H0(w)|^2 + |H0(w+pi)|^2 = const | qmf_pr_quality() |
| **Power Complementarity** | H(w) + H(pi-w) = 1 | Half-band design |
| **Energy Conservation** | E_out/E_in = (L/M)*eta_pass | src_energy_conservation() |
| **Multistage Optimality** | Product decomposition | multistage_factors() |

## Core Algorithms (L5)

| Algorithm | Complexity | Implementation |
|-----------|-----------|---------------|
| Polyphase decimation | O(N_in * N_proto/M) | polyphase_decimate() |
| Polyphase interpolation | O(N_in * N_proto) | polyphase_interpolate() |
| CIC decimation | No multipliers! | cic_decimator_process() |
| CIC interpolation | No multipliers! | cic_interpolator_process() |
| CIC compensation FIR | Frequency sampling | cic_compensation_filter_design() |
| Half-band FIR (Kaiser) | 75% zero coeffs | halfband_filter_design() |
| Nyquist Nth-band FIR | (N-1)/N zero coeffs | 
yquist_filter_design() |
| Kaiser window FIR | O(N) | ir_lowpass_kaiser() |
| Rational SRC (L/M) | Polyphase + Noble II | ational_src_design() |
| Multistage decimation | Optimal factors | multistage_decimator_design() |
| QMF bank (Johnston) | Near-PR | qmf_bank_design() |
| CQF bank (Smith-Barnwell) | Exact PR | cqf_bank_design() |
| M-channel DFT FB | Polyphase + FFT | m_channel_fb_design() |
| Farrow SRC | Lagrange P+1 sub-filters | arrow_src_design() |

## Classic Problems (L6)

1. **Design rational SRC** — Given L, M, fs_in, astop, produce complete SRC engine
2. **Optimal multistage decimation** — Minimize total multiplications for large M
3. **Optimal multistage interpolation** — Reverse cascade for efficiency
4. **QMF perfect reconstruction** — Measure PR quality via SNR
5. **Octave-band decomposition** — Tree-structured QMF for subband analysis

## Applications (L7)

| Application | Example | Description |
|------------|---------|-------------|
| Audio SRC 44.1k/48k | example_audio_src.c | 160/147 ratio, CD to pro audio |
| SDR decimation | example_sdr_decimation.c | 100 MHz ADC to 100 kHz via CIC+HB cascade |
| Delta-sigma ADC | delta_sigma_decimator_design() | CIC^3 + FIR decimation for precision ADC |
| Subband speech | subband_speech_analyze() | QMF tree with perceptual bit allocation |

## Nine-School Curriculum Mapping

| School | Course | Topics |
|--------|--------|--------|
| **MIT** | 6.341 Discrete-Time SP | Polyphase, multirate, Noble identities |
| **Stanford** | EE264 DSP | Multirate, CIC filters, filter banks |
| **Berkeley** | EE123 DSP | Decimation, interpolation, polyphase |
| **Michigan** | EECS 351 DSP | Multirate, CIC, SDR applications |
| **TU Munich** | Signal Processing | Polyphase filter banks, QMF |
| **ETH** | 227-0427 Signal Processing | Filter banks, PR, subband coding |
| **Tsinghua** | 数字信号处理 | Multirate DSP fundamentals |

## Build & Run

`ash
make          # Build tests + all examples
make test     # Run test suite (25 tests)
make examples # Build all 3 examples
make clean    # Clean build artifacts
./tests/test_multirate                # Run tests
./examples/example_audio_src          # Audio SRC demo
./examples/example_sdr_decimation     # SDR decimation demo
./examples/example_filterbank_demo    # Filter bank demo
`

## File Structure

`
mini-multirate-dsp/
├── README.md                      # This file
├── Makefile                       # Build system
├── include/
│   ├── multirate_core.h           # Core types, polyphase, Noble
│   ├── multirate_filters.h        # CIC, half-band, Nyquist, commutator
│   ├── multirate_converter.h      # Rational SRC, multistage, Farrow
│   ├── multirate_filterbank.h     # QMF, CQF, M-channel, tree
│   └── multirate_applications.h   # Audio, SDR, delta-sigma, speech
├── src/
│   ├── multirate_core.c           # Down/up-sampling, polyphase, FIR design
│   ├── multirate_filters.c        # CIC, half-band, Nyquist filters
│   ├── multirate_converter.c      # SRC engine, multistage, Farrow
│   ├── multirate_filterbank.c     # QMF, CQF, M-channel filter banks
│   ├── multirate_applications.c   # Audio SRC, SDR, delta-sigma, speech
│   └── multirate_lean.lean        # Lean 4 formalization
├── tests/
│   └── test_multirate.c           # 25-test suite
├── examples/
│   ├── example_audio_src.c
│   ├── example_sdr_decimation.c
│   └── example_filterbank_demo.c
├── demos/
├── benches/
└── docs/
    ├── knowledge-graph.md
    ├── coverage-report.md
    ├── gap-report.md
    ├── course-alignment.md
    └── course-tree.md
`

## References

- Vaidyanathan, P.P., *Multirate Systems and Filter Banks*, Prentice Hall, 1993.
- Crochiere, R.E. & Rabiner, L.R., *Multirate Digital Signal Processing*, Prentice Hall, 1983.
- Harris, F.J., *Multirate Signal Processing for Communication Systems*, 2nd ed., River Publishers, 2021.
- Hogenauer, E.B., "An Economical Class of Digital Filters for Decimation and Interpolation", IEEE Trans. ASSP, vol.29, no.2, pp.155-162, 1981.
- Johnston, J.D., "A Filter Family Designed for Use in Quadrature Mirror Filter Banks", IEEE ICASSP, 1980.
- Smith, M.J.T. & Barnwell, T.P., "Exact Reconstruction Techniques for Tree-Structured Subband Coders", IEEE Trans. ASSP, 1986.
- Farrow, C.W., "A Continuously Variable Digital Delay Element", IEEE ISCAS, 1988.
- Erup, L., Gardner, F.M., Harris, R.A., "Interpolation in Digital Modems", IEEE Trans. Comm., 1993.
- Oppenheim, A.V. & Schafer, R.W., *Discrete-Time Signal Processing*, 3rd ed., Pearson, 2010.
- Vetterli, M. & Kovacevic, J., *Wavelets and Subband Coding*, Prentice Hall, 1995.

---

*Built to SKILL.md standard — knowledge-first, code-as-carrier.*