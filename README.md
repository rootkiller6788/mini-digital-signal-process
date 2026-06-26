# Mini Digital Signal Processing

A collection of **from-scratch, zero-dependency C implementations** of university-level digital signal processing theory. Each module maps to MIT (and other top-tier university) courses, bridging theory and practice by translating textbook equations into runnable C code.

## Sub-Modules

| Sub-Module | Topics | Key Courses |
|-----------|--------|-------------|
| [mini-discrete-time-signal](mini-discrete-time-signal/) | Convolution, DFT, DTFT/Z-transform, filter structures, sampling/reconstruction, quantization, sequence operations | MIT 6.003, MIT 6.011 |
| [mini-fir-iir-filter](mini-fir-iir-filter/) | FIR design (window, frequency sampling, Parks-McClellan), IIR design (bilinear, impulse invariance), filter structures, stability analysis, zero-pole analysis | MIT 6.003, MIT 6.341 |
| [mini-fft-implementation](mini-fft-implementation/) | Radix-2 DIT/DIF FFT, split-radix, Goertzel, Bluestein, Rader algorithms, fast convolution (overlap-add/save), spectral analysis (Welch, periodogram) | MIT 6.003, MIT 6.341 |
| [mini-multirate-dsp](mini-multirate-dsp/) | Decimation/interpolation, polyphase decomposition, CIC/half-band/Nyquist filters, multistage SRC, QMF/CQF filter banks, audio SRC, SDR, delta-sigma ADC | MIT 6.341, Stanford EE 264 |
| [mini-spectrum-estimation](mini-spectrum-estimation/) | Classical methods (periodogram, Welch, Blackman-Tukey), parametric (Burg, Yule-Walker), subspace (MUSIC, ESPRIT), multitaper, STFT spectrogram, cepstral analysis | MIT 6.341, MIT 6.432 |
| [mini-wavelet-transform](mini-wavelet-transform/) | CWT, DWT (Haar, Daubechies, Symlet, Coiflet, Biorthogonal), filter bank theory, wavelet packets, wavelet compression, wavelet denoising | MIT 6.869, Stanford EE 368 |
| [mini-dsp-processor](mini-dsp-processor/) | DSP addressing modes (circular buffers, bit-reversed AGU), fixed-point arithmetic (Q-format), ISA (MAC, zero-overhead loops), pipeline architecture, software pipelining | MIT 6.973, UC Berkeley CS152 |
| [mini-audio-speech-dsp](mini-audio-speech-dsp/) | Audio codecs (μ-law, A-law, ADPCM), LPC, MFCC, pitch detection, VAD, WAV I/O, spectral subtraction, Wiener filter, STFT for audio | MIT 6.555, Stanford EE 264 |

## Design Philosophy

- **Zero external dependencies** — pure C (C99/C11), only `libc` and `libm`
- **Self-contained modules** — each directory has its own `Makefile`, `include/`, `src/`, `examples/`, `demos/`, `tests/`
- **Theory-to-code mapping** — every module includes `docs/` with course-alignment notes
- **Practical demos** — FIR/IIR filter designers, FFT spectrum analyzers, SRC converters, audio codecs, wavelet compressors, and more

## Building

Each module is standalone. Navigate to a module directory and run:

```bash
cd mini-discrete-time-signal
make all    # build everything
make test   # run tests
```

Requires **GCC** and **GNU Make**.

## Project Structure

```
mini-digital-signal-process/
├── mini-discrete-time-signal/    # Discrete-Time Signals & Systems
├── mini-fir-iir-filter/          # FIR & IIR Digital Filter Design
├── mini-fft-implementation/      # FFT Algorithms & Implementations
├── mini-multirate-dsp/           # Multirate Signal Processing
├── mini-spectrum-estimation/     # Spectrum Estimation & Analysis
├── mini-wavelet-transform/       # Wavelet Transforms & Applications
├── mini-dsp-processor/           # DSP Processor Architecture
└── mini-audio-speech-dsp/        # Audio & Speech DSP
```

## License

MIT
