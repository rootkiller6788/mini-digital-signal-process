# Course Tree — mini-multirate-dsp

## Prerequisites

`
Discrete-Time Signals and Systems
  |-- Sampling theorem (Nyquist-Shannon)
  |-- z-Transform
  |-- FIR/IIR Filter Design
  |-- DTFT / DFT / FFT
        |
        v
  mini-discrete-time-signal
  mini-fir-iir-filter
  mini-fft-implementation
        |
        v
  MINI-MULTIRATE-DSP  <-- current module
        |
        |-- Polyphase decomposition
        |-- Noble identities
        |-- CIC filters
        |-- Half-band / Nyquist filters
        |-- Rational SRC
        |-- Multistage designs
        |-- Filter banks (QMF, CQF, M-channel)
        |-- Applications (Audio, SDR, Delta-Sigma)
              |
              v
        mini-wavelet-transform
        mini-spectrum-estimation
        mini-audio-speech-dsp
`

## Module Dependencies

| Dependency | Module | Concepts Used |
|-----------|--------|--------------|
| Required | mini-discrete-time-signal | Sampling, aliasing, z-transform |
| Required | mini-fir-iir-filter | FIR filter design (Kaiser) |
| Required | mini-fft-implementation | DFT for channelizer |
| Feeds into | mini-wavelet-transform | QMF tree -> DWT |
| Feeds into | mini-audio-speech-dsp | Audio SRC, subband coding |
| Feeds into | mini-dsp-processor | CIC, polyphase HW |

## L9 Research Frontiers Dependencies
- Compressive sampling SRC: compressed sensing fundamentals
- Sparse FIR design: convex optimization (L1)
- ML-based SRC: neural network basics
- 6G numerology: 5G NR PHY concepts