# Knowledge Graph — FIR/IIR Digital Filters

## L1: Definitions ✓ Complete

| # | Concept | C Definition | Lean Definition |
|---|---------|-------------|-----------------|
| 1 | FIR Filter | `fir_filter_t` struct in `fir_filter.h` | `FIRFilter` in `filter_lean.lean` |
| 2 | IIR Filter | `iir_df_t` struct in `iir_filter.h` | `IIRFilter` in `filter_lean.lean` |
| 3 | Filter Order | `fir_filter_t.N`, `iir_df_t.N` | `FIRFilter.order` |
| 4 | Linear Phase Type I-IV | `fir_linear_phase_type_t` enum | `LinearPhaseType` inductive |
| 5 | Second-Order Section (SOS) | `iir_sos_t` struct | `Biquad` structure |
| 6 | SOS Cascade Filter | `iir_sos_filter_t` struct | `SOSFilter` structure |
| 7 | Filter Specification | `fir_spec_t`, `iir_spec_t` | — |
| 8 | Window Function | `window_type_t` enum + `fir_compute_window()` | — |
| 9 | Group Delay | `fir_group_delay()`, `iir_group_delay()` | — |
| 10 | Direct Form I/II | `iir_df1_sample()`, `df2t_sample()` | — |

## L2: Core Concepts ✓ Complete

| # | Concept | Implementation |
|---|---------|---------------|
| 1 | FIR window design | `fir_design_window()` — rectangular, Hamming, Hann, Blackman, Kaiser |
| 2 | Frequency sampling design | `fir_design_freq_sampling()` — IDFT of desired response |
| 3 | Parks-McClellan equiripple | `fir_design_parks_mcclellan()` — Remez exchange algorithm |
| 4 | Bilinear transform design | `iir_design_bilinear()` — with pre-warping |
| 5 | Impulse invariance design | `iir_design_impulse_invariance()` |
| 6 | FIR linear phase types | `fir_classify_phase_type()` |
| 7 | IIR stability condition | `iir_is_stable()` — Jury test + analytical |
| 8 | Analog prototype design | `analog_butterworth_poles()`, `analog_chebyshev1_poles()` |
| 9 | Frequency transformation | `analog_lp_to_hp/bp/bs()` |
| 10 | Pole-zero analysis | `iir_find_poles()`, `iir_find_zeros()` |

## L3: Mathematical Structures ✓ Complete

| # | Structure | Implementation |
|---|-----------|---------------|
| 1 | Convolution sum | `fir_direct_sample()`, `fir_direct_block()` — O(N·M) |
| 2 | Difference equation | `iir_df1_sample()` — direct form I |
| 3 | DTFT evaluation | `fir_frequency_response()`, `iir_frequency_response()` |
| 4 | Polynomial root finding | `poly_find_roots()` — companion matrix QR |
| 5 | Partial fraction expansion | `iir_df_to_parallel()` |
| 6 | Lattice/ladder structure | `fir_to_lattice()`, `iir_df_to_lattice_ladder()` |
| 7 | Jury stability table | `jury_stability_test()` |
| 8 | Phase unwrapping | `phase_unwrap()` |
| 9 | Complex polynomial expansion | `poles_zeros_to_coeffs()` |
| 10 | Bilinear s→z mapping | `analog_s2z_bilinear()`, `blt_pole()` |

## L4: Fundamental Laws ✓ Complete

| # | Law/Theorem | C Verification | Lean Statement |
|---|------------|----------------|----------------|
| 1 | Parseval's theorem (FIR) | `fir_energy()` checks time-domain energy | `parseval_fir` |
| 2 | Linear phase condition | `fir_classify_phase_type()` | `linear_phase_condition` |
| 3 | Bilinear stability preservation | Implicitly verified in `iir_design_bilinear` | `bilinear_stability_preservation` |
| 4 | Jury stability criterion | `jury_stability_test()` | `jury_criterion` |
| 5 | Biquad stability triangle | `iir_is_stable()` for N=2 | `biquad_stability_triangle` |
| 6 | Paley-Wiener criterion | Realizability via FIR design verification | — |
| 7 | Kaiser's order estimation | `fir_estimate_order_kaiser()` | — |

## L5: Algorithms/Methods ✓ Complete

| # | Algorithm | Implementation |
|---|-----------|---------------|
| 1 | Window method (FIR) | `fir_design_window()` — 8 window types |
| 2 | Frequency sampling (FIR) | `fir_design_freq_sampling()` |
| 3 | Parks-McClellan/Remez | `fir_design_parks_mcclellan()` |
| 4 | Bilinear transform (IIR) | `iir_design_bilinear()` + pre-warping |
| 5 | Impulse invariance (IIR) | `iir_design_impulse_invariance()` |
| 6 | DF→SOS conversion | `iir_df_to_sos()` |
| 7 | DF→Lattice conversion | `fir_to_lattice()`, `iir_df_to_lattice_ladder()` |
| 8 | DF→Parallel conversion | `iir_df_to_parallel()` |
| 9 | Laguerre root finding | `find_roots_laguerre()` |
| 10 | QR eigenvalue (companion) | `qr_eigenvalues()`, `poly_find_roots()` |

## L6: Canonical Problems ✓ Complete

| # | Problem | Solution |
|---|---------|----------|
| 1 | Audio lowpass filtering | `examples/ex_audio_lowpass.c` — 44.1 kHz, Kaiser FIR |
| 2 | ECG powerline noise removal | `examples/ex_ecg_denoise.c` — 50/60 Hz comb notch |
| 3 | FSK bandpass filtering | `examples/ex_comm_bandpass.c` — Bell 202 modem |
| 4 | Hilbert transformer | `fir_design_hilbert()` — analytic signal |
| 5 | Digital differentiator | `fir_design_differentiator()` — Type III |
| 6 | Half-band filter | `fir_design_halfband()` — multirate DSP |
| 7 | Allpass equalizer | `iir_design_allpass()` — group delay compensation |
| 8 | Resonator (bandpass) | `iir_design_resonator()` — tone detection |

## L7: Applications ✓ Partial+

| # | Application | Implementation |
|---|------------|---------------|
| 1 | Audio signal processing | `examples/ex_audio_lowpass.c` |
| 2 | Biomedical (ECG) signal processing | `examples/ex_ecg_denoise.c` |
| 3 | Telecommunications (modem) | `examples/ex_comm_bandpass.c` |

## L8: Advanced Topics ✓ Partial+

| # | Topic | Implementation |
|---|-------|---------------|
| 1 | Coefficient quantization analysis | `coeff_quantization_error()` |
| 2 | Roundoff noise analysis | `roundoff_noise_gain()` |
| 3 | Pole sensitivity | `pole_sensitivity()` |
| 4 | SOS optimal ordering | `sos_optimize_ordering()` |
| 5 | Minimum-phase decomposition | `iir_is_minimum_phase()` |

## L9: Research Frontiers ✓ Partial (Documented)

| # | Topic | Status |
|---|-------|--------|
| 1 | Sparse FIR filter design (compressed sensing) | Documented |
| 2 | Deep learning for filter design | Documented |
| 3 | FRM (Frequency Response Masking) filters | Documented |

## Coverage Summary

| Level | Status | Count |
|-------|--------|-------|
| L1 | Complete | 10 definitions |
| L2 | Complete | 10 core concepts |
| L3 | Complete | 10 math structures |
| L4 | Complete | 7 fundamental laws |
| L5 | Complete | 10 algorithms |
| L6 | Complete | 8 canonical problems |
| L7 | Partial+ | 3 applications |
| L8 | Partial+ | 5 advanced topics |
| L9 | Partial | 3 frontiers (documented) |
