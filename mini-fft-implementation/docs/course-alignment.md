# Course Alignment — mini-fft-implementation

Nine-school curriculum mapping for FFT and spectral analysis topics.

| School | Course | Topics Covered |
|--------|--------|----------------|
| **MIT** | 6.003 Signal Processing | DFT definition, FFT, convolution theorem, Parseval |
| **Stanford** | EE102A Signal Processing | Radix-2 DIT/DIF, spectral analysis, window functions |
| **Berkeley** | EE123 Digital Signal Processing | FFT algorithms, overlap-add/save, Welch method, periodogram |
| **Illinois** | ECE 310 DSP | Fast convolution, Goertzel algorithm, spectral leakage |
| **Michigan** | EECS 351 DSP | Real FFT, two-real packing, Kaiser window design |
| **Georgia Tech** | ECE 4270 DSP | Split-radix FFT, pruned FFT, 2D FFT |
| **TU Munich** | Signal Processing | Bluestein chirp-Z, Rader prime algorithm, mixed-radix |
| **ETH** | 227-0427 Signal Processing | Convolution theorem, zero-padding, frequency-domain filtering |
| **清华** | 数字信号处理 | Comprehensive FFT, spectral analysis, OFDM application |

## Chapter Mapping

### Oppenheim & Schafer (3rd ed)
| Chapter | Topic | Implementation |
|---------|-------|---------------|
| Ch. 8 | The Discrete Fourier Transform | `fft_direct_dft()`, circular convolution |
| Ch. 9 | Computation of the DFT (FFT) | `fft_radix2_dit/dif()`, all radix variants |
| Ch. 10 | Fourier Analysis of Signals | `spectrum_periodogram()`, `spectrum_welch()`, windows |

### Proakis & Salehi (5th ed)
| Chapter | Topic | Implementation |
|---------|-------|---------------|
| Ch. 12 | Multicarrier Modulation (OFDM) | `ex_ofdm_modem.c` |
