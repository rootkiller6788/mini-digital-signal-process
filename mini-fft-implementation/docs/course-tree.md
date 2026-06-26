# Course Tree — mini-fft-implementation

## Prerequisites (What You Need Before This Module)

```
mini-fft-implementation
├── mini-discrete-time-signal (discrete sequences, sampling)
│   ├── Nyquist-Shannon sampling theorem
│   ├── Discrete-time sequences and indexing
│   └── Time-frequency duality concept
├── Mathematics
│   ├── Complex numbers (algebra, Euler's formula)
│   ├── Trigonometry (sine, cosine, roots of unity)
│   ├── Linear algebra (matrix multiplication, orthogonality)
│   └── Logarithms (O(N log N) complexity understanding)
└── Programming
    ├── C arrays and pointers
    ├── Recursion concepts
    └── Memory management (malloc/free)
```

## Dependency Tree (What Depends on This Module)

```
mini-fft-implementation (THIS MODULE)
├── mini-fir-iir-filter
│   └── Frequency-domain filter design
├── mini-spectrum-estimation
│   └── Advanced spectral analysis methods
├── mini-audio-speech-dsp
│   └── FFT-based audio processing
├── mini-communication-principle
│   └── OFDM modulation/demodulation
├── mini-radar-remote-sensing
│   └── Pulse compression, Doppler processing
└── mini-wavelet-transform
    └── Comparison with Fourier-based methods
```

## Learning Path

### Beginner (L1-L2)
1. DFT definition and direct computation
2. Complex number arithmetic
3. Bit-reversal concept
4. Twiddle factors and roots of unity
5. Parseval's theorem (energy conservation)

### Intermediate (L3-L5)
1. Radix-2 DIT FFT (iterative)
2. Radix-2 DIF FFT (iterative)
3. Convolution theorem and fast convolution
4. Window functions and spectral analysis
5. Goertzel algorithm

### Advanced (L6-L8)
1. Split-radix FFT
2. Bluestein chirp-Z transform
3. Rader's algorithm for prime N
4. Real FFT optimization
5. Welch method for PSD estimation
6. OFDM modulation

### Expert (L8-L9)
1. Pruned FFT
2. Mixed-radix FFT
3. Sparse FFT (literature)
4. Quantum Fourier transform (literature)
