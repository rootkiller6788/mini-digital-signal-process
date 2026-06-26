# Course Dependency Tree — mini-audio-speech-dsp

```
Discrete-Time Signal Processing (Oppenheim & Schafer)
├── 0. mini-signal-system-theory
│   ├── Fourier Series/Transform
│   ├── Laplace/Z Transform
│   ├── Sampling Theorem
│   └── Convolution
├── 6. mini-digital-signal-process
│   └── mini-audio-speech-dsp ← THIS MODULE
│       ├── FFT/STFT (depends on Fourier Transform)
│       ├── FIR/IIR Filters (depends on Z-transform)
│       ├── LPC Analysis (depends on autocorrelation + Levinson-Durbin)
│       ├── MFCC (depends on STFT + DCT + Mel scale)
│       ├── Audio Codecs (depends on quantization theory)
│       └── Speech Processing (depends on LPC + MFCC + DTW)
├── 4. mini-mcu-embedded-sys (real-time audio DSP implementation)
└── 7. mini-electromagnetic-wave (acoustic wave propagation)
```

## Prerequisites for this module:
1. **Fourier analysis** — FFT, DFT, STFT (from mini-signal-system-theory)
2. **Digital filter theory** — FIR/IIR design (from mini-digital-signal-process)
3. **Linear algebra** — autocorrelation, Toeplitz matrices (LPC)
4. **Probability theory** — dither, Wiener filter, VAD thresholds
5. **C programming** — all implementations in standard C11