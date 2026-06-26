# Knowledge Graph — mini-multirate-dsp

## L1: Definitions

| # | Definition | C Type | Description |
|---|-----------|--------|-------------|
| 1 | Decimation factor M | decimator_config_t | Downsampling by M: y[n] = x[n*M] |
| 2 | Interpolation factor L | interpolator_config_t | Upsampling by L: zero-insert then filter |
| 3 | SRC ratio L/M | src_ratio_t | Rational sample rate conversion |
| 4 | Polyphase components | polyphase_decomp_t | Type-I decomposition: H(z) = Sum z^{-k} E_k(z^M) |
| 5 | CIC filter | cic_config_t | Cascaded Integrator-Comb (Hogenauer 1981) |
| 6 | Half-band filter | halfband_filter_t | h[2k]=0, h[0]=0.5, 50% zero coeffs |
| 7 | Multistage chain | multistage_decimator_t | Crochiere-Rabiner optimal decomposition |
| 8 | Subband signal | subband_signal_t | M-channel critically-sampled decomposition |
| 9 | SRC quality metrics | src_quality_t | Passband ripple, aliasing, SINAD, latency |
| 10 | Farrow structure | arrow_src_t | Polynomial-based arbitrary-ratio SRC (L8) |

## L2: Core Concepts

| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Aliasing in decimation | Anti-aliasing filter design, cutoff pi/M |
| 2 | Imaging in interpolation | Anti-imaging filter design, cutoff pi/L |
| 3 | Noble Identity I | 
oble_identity_verify_decim() |
| 4 | Noble Identity II | 
oble_identity_verify_interp() |
| 5 | Polyphase commutator | polyphase_commutator_decimate/interpolate() |
| 6 | Multistage efficiency | multistage_decimator_design() |
| 7 | Critical sampling | Subband analysis at fs/M per channel |
| 8 | Signal buffer streaming | signal_buffer_t with ring-buffer semantics |

## L3: Mathematical Structures

| # | Structure | Implementation |
|---|-----------|---------------|
| 1 | Type-I polyphase | polyphase_decomp_create() |
| 2 | Type-II polyphase | polyphase_decomp_type2_t |
| 3 | z-transform analysis | Noble identity derivations |
| 4 | DFT-modulated filter banks | m_channel_fb_design() |
| 5 | Commutator model | Hardware-efficient polyphase |
| 6 | Polyphase-direct equivalence | erify_polyphase_decim/interp_equivalence() |

## L4: Fundamental Laws

| # | Theorem | Verification |
|---|---------|-------------|
| 1 | Nyquist-Shannon for multirate | f_signal < fs_out/2 |
| 2 | Noble Identity I | Structurally verified |
| 3 | Noble Identity II | Structurally verified |
| 4 | Perfect reconstruction | H0(w)^2 + H0(w+pi)^2 = const |
| 5 | Power complementarity | H(w) + H(pi-w) = 1 for half-band |
| 6 | Energy conservation | src_energy_conservation() |
| 7 | Multistage optimality | Crochiere-Rabiner theorem |

## L5: Algorithms/Methods

| # | Algorithm | Implementation | Complexity |
|---|-----------|---------------|------------|
| 1 | Polyphase decimation | polyphase_decimate() | O(N*N_proto/M) |
| 2 | Polyphase interpolation | polyphase_interpolate() | O(N*N_proto) |
| 3 | CIC decimation | cic_decimator_process() | No multipliers |
| 4 | CIC interpolation | cic_interpolator_process() | No multipliers |
| 5 | CIC compensation | cic_compensation_filter_design() | Freq sampling O(L^2) |
| 6 | Half-band FIR (Kaiser) | halfband_filter_design() | 75% zero coeffs |
| 7 | Nyquist FIR | 
yquist_filter_design() | (N-1)/N zero coeffs |
| 8 | Kaiser window FIR | ir_lowpass_kaiser() | I0 Bessel, O(N) |
| 9 | Kaiser order estimate | kaiser_filter_order_estimate() | O(1) formula |
| 10 | Rational SRC | ational_src_design() | Polyphase + Noble II |
| 11 | Multistage decimation | multistage_decimator_design() | Optimal factors |
| 12 | Multistage interpolation | multistage_interpolator_design() | Reverse cascade |
| 13 | QMF bank | qmf_bank_design() | Near-PR |
| 14 | CQF bank | cqf_bank_design() | Spectral factorization |
| 15 | M-channel DFT FB | m_channel_fb_design() | Polyphase + FFT |
| 16 | Farrow SRC | arrow_src_design() | Lagrange interp (L8) |

## L6: Canonical Problems

| # | Problem | Solution |
|---|---------|---------|
| 1 | Design rational SRC | ational_src_design(L,M,fs_in,astop) |
| 2 | Design optimal multistage decimation | multistage_decimator_design() |
| 3 | Design optimal multistage interpolation | multistage_interpolator_design() |
| 4 | Verify PR quality | qmf_pr_quality() |
| 5 | Octave-band tree | 	ree_structured_decompose() |

## L7: Applications

| # | Application | Implementation |
|---|------------|---------------|
| 1 | Audio SRC 44.1k/48k | udio_src_design() |
| 2 | SDR decimation chain | sdr_decimation_chain_design() |
| 3 | Delta-sigma ADC decimation | delta_sigma_decimator_design() |
| 4 | Subband speech coding | subband_speech_analyze/synthesize() |

## L8: Advanced Topics

| # | Topic | Implementation |
|---|-------|---------------|
| 1 | Farrow arbitrary-ratio SRC | arrow_src_design() |
| 2 | CQF exact PR | cqf_bank_design() |
| 3 | M-channel DFT FB | m_channel_fb_design() |

## L9: Research Frontiers

| # | Topic | Status |
|---|-------|--------|
| 1 | Compressive sampling SRC | Documented |
| 2 | Sparse FIR filter design | Documented |
| 3 | ML-based SRC | Documented |
| 4 | 6G flexible numerology | Documented |