# Knowledge Graph - mini-discrete-time-signal

## L1: Definitions (Complete)

| # | Knowledge Item | C Implementation | Lean |
|---|---------------|-----------------|------|
| 1 | Discrete-time signal x[n] | dtsignal_real_t | DTSignal |
| 2 | Complex sequence | dtsignal_complex_t | - |
| 3 | Unit sample delta[n] | dtsignal_unit_sample() | delta |
| 4 | Unit step u[n] | dtsignal_unit_step() | - |
| 5 | Real exponential a^n | dtsignal_real_exponential() | - |
| 6 | Complex exponential | dtsignal_complex_exponential() | - |
| 7 | Sinusoid A*cos(omega*n+phi) | dtsignal_sinusoid() | - |
| 8 | Signal energy | dtsignal_energy() | energy |
| 9 | Average power | dtsignal_power() | - |
| 10 | Periodic sequence | dtsignal_detect_period() | - |
| 11 | DTFT | dtsignal_dtft_eval() | - |
| 12 | Z-transform | dtsignal_ztransform_eval() | - |
| 13 | Linear convolution | dtsignal_conv_linear() | conv |
| 14 | Circular convolution | dtsignal_conv_circular() | - |
| 15 | Cross-correlation | dtsignal_cross_correlation() | - |
| 16 | Auto-correlation | dtsignal_auto_correlation() | - |
| 17 | Filter coefficients LCCDE | dtsignal_filter_coeff_t | - |
| 18 | Pole-zero model | dtsignal_pole_zero_t | - |
| 19 | Window function types | dtsignal_window_type_t | - |
| 20 | Quantizer parameters | dtsignal_quantizer_t | - |
| 21 | N-point DFT | dtsignal_dft_direct() | - |
| 22 | Frequency response | dtsignal_freqz() | - |

## L2: Core Concepts (Complete)

| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Linearity of LTI systems | dtsignal_add(), dtsignal_scale() |
| 2 | Time-invariance | dtsignal_shift() |
| 3 | Causality | dtsignal_classify_system() |
| 4 | BIBO Stability | dtsignal_is_stable_from_poles() |
| 5 | Convolution sum | dtsignal_conv_linear() |
| 6 | Impulse response | dtsignal_impulse_response() |
| 7 | Step response | dtsignal_step_response() |
| 8 | Even-odd decomposition | dtsignal_even_odd_decompose() |
| 9 | Sampling theory | dtsignal_nyquist_analysis() |
| 10 | Aliasing | dtsignal_aliased_frequency() |
| 11 | Quantization | dtsignal_quantize_uniform() |
| 12 | Multi-rate (upsample/downsample) | dtsignal_upsample(), dtsignal_downsample() |
| 13 | Windowing | dtsignal_window() |
| 14 | Filter structures (DF1, DF2) | dtsignal_filter_df1(), dtsignal_filter_df2() |

## L3: Mathematical Structures (Complete)

| # | Structure | Implementation |
|---|-----------|---------------|
| 1 | Sequence space l^2 | dtsignal_energy() |
| 2 | DTFT as continuous function | dtsignal_dtft_eval_range() |
| 3 | Z-plane and ROC | dtsignal_roc_contains() |
| 4 | Pole-zero geometry | dtsignal_pole_zero_analysis() |
| 5 | Rational transfer functions | dtsignal_freqz() |
| 6 | DFT as sampled DTFT | dtsignal_dft_direct() |
| 7 | DFT matrix properties | dtsignal_dft_verify_linearity() |
| 8 | Sequence inner product | inner_product in Lean |
| 9 | Convolution as bilinear operator | conv in Lean |

## L4: Fundamental Laws (Complete)

| # | Theorem | C Verification | Lean |
|---|---------|---------------|------|
| 1 | Convolution commutativity | dtsignal_verify_convolution_commutative() | conv_comm |
| 2 | Convolution with identity | Test: identity_convolution | conv_identity |
| 3 | Nyquist-Shannon Sampling Theorem | dtsignal_nyquist_analysis() | nyquist_criterion |
| 4 | Parseval theorem (DTFT) | dtsignal_verify_parseval_dtft() | - |
| 5 | Parseval theorem (DFT) | dtsignal_dft_verify_parseval() | parseval_energy_proportional |
| 6 | DFT linearity | dtsignal_dft_verify_linearity() | dft_linear |
| 7 | DFT time-shift property | dtsignal_dft_verify_time_shift() | - |
| 8 | DFT frequency-shift property | dtsignal_dft_verify_freq_shift() | - |
| 9 | DFT convolution theorem | dtsignal_dft_verify_convolution_theorem() | convolution_theorem_dft |
| 10 | Initial Value Theorem (Z) | dtsignal_verify_initial_value() | initial_value_theorem |
| 11 | Quantization noise formula | dtsignal_quantizer_init() | quantization_noise_variance |
| 12 | DTFT convolution theorem | dtsignal_verify_convolution_theorem() | - |

## L5: Algorithms/Methods (Complete)

| # | Algorithm | Implementation |
|---|-----------|---------------|
| 1 | Direct linear convolution | dtsignal_conv_linear() |
| 2 | Circular convolution | dtsignal_conv_circular() |
| 3 | Overlap-Add block convolution | dtsignal_conv_overlap_add() |
| 4 | Overlap-Save block convolution | dtsignal_conv_overlap_save() |
| 5 | Cross-correlation | dtsignal_cross_correlation() |
| 6 | Auto-correlation | dtsignal_auto_correlation() |
| 7 | Deconvolution | dtsignal_deconvolution() |
| 8 | Direct DFT O(N^2) | dtsignal_dft_direct() |
| 9 | Inverse DFT | dtsignal_idft_direct() |
| 10 | Real-input DFT symmetry | dtsignal_dft_real_symmetric() |
| 11 | Goertzel algorithm | dtsignal_goertzel() |
| 12 | Direct Form I filter | dtsignal_filter_df1() |
| 13 | Direct Form II filter | dtsignal_filter_df2() |
| 14 | Transposed DF2 filter | dtsignal_filter_transposed_df2() |
| 15 | Cascade (SOS) filter | dtsignal_filter_cascade() |
| 16 | Parallel form filter | dtsignal_filter_parallel() |
| 17 | Lattice filter | dtsignal_filter_lattice() |
| 18 | Allpass filter | dtsignal_filter_allpass() |
| 19 | Comb filter | dtsignal_filter_comb() |
| 20 | Digital resonator | dtsignal_filter_resonator() |
| 21 | Sinc reconstruction | dtsignal_sinc_reconstruct() |
| 22 | Uniform quantization | dtsignal_quantize_uniform() |
| 23 | Window generation (7 types) | dtsignal_window() |
| 24 | Spectral peak detection | dtsignal_find_spectral_peaks() |
| 25 | Spectral leakage analysis | dtsignal_spectral_leakage() |
| 26 | Rational rate conversion | dtsignal_rate_convert() |
| 27 | Pole-zero analysis | dtsignal_pole_zero_analysis() |

## L6: Canonical Problems (Complete)

| # | Problem | Example |
|---|---------|---------|
| 1 | Sampling and reconstruction | ex_sampling_reconstruct.c |
| 2 | Aliasing demonstration | ex_sampling_reconstruct.c |
| 3 | Moving average via convolution | ex_convolution_demo.c |
| 4 | Period detection via auto-correlation | ex_convolution_demo.c |
| 5 | Overlap-add for long sequences | ex_convolution_demo.c |
| 6 | Deconvolution / channel equalization | ex_convolution_demo.c |
| 7 | IIR filter frequency response | ex_basic_filter.c |
| 8 | Allpass energy conservation | ex_basic_filter.c |
| 9 | Comb filter spectral shaping | ex_basic_filter.c |
| 10 | Digital resonator tone generation | ex_basic_filter.c |
| 11 | Quantization noise and SQNR | ex_sampling_reconstruct.c |

## L7: Applications (Partial+)

| # | Application | Location |
|---|-------------|----------|
| 1 | Noise reduction via moving average | ex_convolution_demo.c |
| 2 | Spectral analysis with windows | test_dft.c |
| 3 | Channel equalization | dtsignal_deconvolution() |

## L8: Advanced Topics (Partial+)

| # | Topic | Location |
|---|-------|----------|
| 1 | Overlap-save frequency-domain convolution | dtsignal_conv_overlap_save() |
| 2 | Lattice filter structures | dtsignal_filter_lattice() |

## L9: Research Frontiers (Partial)

| # | Topic | Documentation |
|---|-------|---------------|
| 1 | 6G RIS-based signal processing | course-tree.md |
| 2 | Quantum signal processing | course-tree.md |

## Nine-School Course Mapping

| School | Key Course | Coverage |
|--------|-----------|----------|
| MIT | 6.003 Signal Processing | L1-L6: DFT, DTFT, Z-transform, convolution |
| Stanford | EE102A Signal Processing | L4-L5: Parseval, convolution theorem |
| Berkeley | EE123 DSP | L5: Goertzel, SOS cascade, DFT properties |
| Illinois | ECE 310 DSP | L1-L6: Complete discrete-time signal |
| Michigan | EECS 351 DSP | L2: Sampling theory, aliasing |
| Georgia Tech | ECE 4270 DSP | L5: Block convolution, multi-rate |
| TU Munich | Signal Processing | L5: Filter structures, allpass |
| ETH | 227-0427 Signal Processing | L4: Z-transform theorems, ROC |
| Tsinghua | DSP | L1-L6: Complete DFT foundations |
