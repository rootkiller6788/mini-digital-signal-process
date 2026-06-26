# Course Tree — FIR/IIR Digital Filters

## Prerequisites (What This Module Depends On)

```
mini-discrete-time-signal
├── Discrete-time signals and systems
├── DTFT / Z-transform
├── Sampling theorem
└── Difference equations

mini-fft-implementation
└── FFT for frequency sampling method

mini-signal-system-theory
└── Convolution, frequency response fundamentals
```

## Knowledge Dependency Tree (Internal)

```
Fundamentals (L1-L2)
├── Filter types (LP/HP/BP/BS)
├── FIR vs IIR properties
│   ├── FIR: inherent stability, linear phase possible
│   └── IIR: rational transfer function, stability must be checked
└── Filter specifications (ripple, attenuation, transition width)

Mathematical Foundations (L3)
├── Convolution sum → FIR direct implementation
├── Difference equation → IIR direct implementation
├── DTFT evaluation → frequency response
├── Z-transform → transfer function H(z)
├── Polynomial root finding → pole-zero analysis
└── Bilinear s→z mapping → IIR design from analog

Design Methods (L5)
├── FIR Design
│   ├── Window method → fir_design_window()
│   │   └── Window functions: Rect, Hann, Hamming, Blackman, Kaiser, Bartlett, Flat-top, Nuttall
│   ├── Frequency sampling → fir_design_freq_sampling()
│   └── Parks-McClellan (Remez) → fir_design_parks_mcclellan()
├── IIR Design
│   ├── Bilinear transform → iir_design_bilinear()
│   │   └── Analog prototypes: Butterworth, Chebyshev I/II, Elliptic, Bessel
│   └── Impulse invariance → iir_design_impulse_invariance()
└── Unified framework → filter_design()

Implementation Structures (L3/L5)
├── Direct Forms
│   ├── DF-I → iir_df1_sample()
│   └── DF-II Transposed → df2t_sample()
├── Cascade (SOS) → iir_sos_block()
├── Lattice → fir_lattice_sample() / iir_lattice_ladder_sample()
└── Parallel → iir_parallel_sample()

Analysis Tools (L4/L6)
├── Stability → Jury test / iir_is_stable()
├── Frequency response → fir/iir_magnitude_response()
├── Group delay → fir/iir_group_delay()
├── Impulse/step response
├── Quantization effects
└── Pole sensitivity

Applications (L7)
├── Audio filtering (ex_audio_lowpass)
├── Biomedical (ex_ecg_denoise)
└── Communications (ex_comm_bandpass)

Advanced Topics (L8)
├── Coefficient quantization → coeff_quantization_error()
├── Roundoff noise → roundoff_noise_gain()
├── SOS optimal ordering → sos_optimize_ordering()
├── Minimum-phase check → iir_is_minimum_phase()
└── Pole sensitivity → pole_sensitivity()

Research Frontiers (L9)
├── Sparse FIR design via compressed sensing
│   └── l1-minimization for coefficient sparsity
├── Deep learning for filter design
│   └── Neural networks approximating optimal Chebyshev designs
└── Frequency Response Masking (FRM)
    └── Narrow transition bands with low complexity
```

## Downstream Dependencies (What Depends on This)

```
mini-multirate-dsp
├── Half-band filters, polyphase decomposition
└── CIC filters, decimation/interpolation

mini-audio-speech-dsp
├── Audio crossover networks
└── Perceptual audio coding filter banks

mini-spectrum-estimation
└── Pre-filtering for spectral analysis

mini-adaptive-filter (future)
└── LMS/RLS adaptive FIR filtering

mini-communication-principle
├── Pulse shaping (raised cosine FIR)
└── Channel equalization
```

## Learning Path

1. **Start with L1-L2**: Understand what FIR/IIR filters are and their specs
2. **L3**: Grasp the math — convolution, DTFT, Z-transform, poles/zeros
3. **L4**: Learn the fundamental theorems — stability, Parseval, linear phase
4. **L5**: Master the design methods — window, bilinear, Remez
5. **L6**: Apply to canonical problems — audio, biomedical, communications
6. **L7-L9**: Extend to real applications and advanced topics
