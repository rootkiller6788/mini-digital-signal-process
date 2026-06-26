# Knowledge Graph — Audio & Speech DSP (mini-audio-speech-dsp)

## L1: Definitions (Complete)
| Concept | Implementation |
|---------|---------------|
| Sampling rate (8k–192k Hz) | `audio_sample_rate_t` in `audio_dsp.h` |
| Bit depth (8/16/24/32 bit) | `audio_bit_depth_t`, `pcm_format_t` in `audio_dsp.h` |
| PCM format | `pcm_format_t` with signed/unsigned, full_scale, quant_step |
| WAV RIFF structure | `wav_header_t` (Microsoft/IBM 1991) in `audio_dsp.h` |
| Audio buffer | `audio_buffer_t` with data, samples, channels, rate |
| Window functions | `window_type_t`: 9 window types in `audio_window.h` |
| Mel scale | `audio_hz_to_mel()` / `audio_mel_to_hz()` in `audio_mfcc.h` |
| Formants (F1, F2, F3...) | `formant_result_t` in `audio_formant.h` |
| Pitch / F0 | `pitch_result_t` in `audio_pitch.h` |
| Companding (mu-law, A-law) | `mulaw_encode/decode`, `alaw_encode/decode` in `audio_codec.h` |

## L2: Core Concepts (Complete)
| Concept | Implementation |
|---------|---------------|
| Quantization | `pcm_format_t` + `audio_float_to_pcm()` conversion |
| Dithering | `dither_state_t`: RPDF, TPDF, noise-shaped dither |
| Anti-aliasing | `audio_design_antialias_filter()` Kaiser-windowed sinc |
| dB conversion | `audio_linear_to_db()`, `audio_db_to_linear()` |
| Windowing (spectral leakage) | 9 window types with coherent gain, ENBW analysis |
| STFT time-frequency analysis | `stft_analyze()` / `stft_synthesize()` |
| Overlap-add synthesis | OLA in `stft_synthesize()` with COLA normalization |
| Source-filter model | LPC analysis: vocal tract = all-pole filter |
| Pre-emphasis / de-emphasis | `lpc_preemphasis()`, `lpc_deemphasis()` |
| Dynamic range compression | `compressor_t`, `expander_t`, `limiter_t` |
| Decimation / interpolation | `resample_process()`, `resample_rational()` |
| Companding | G.711 mu-law / A-law logarithmic quantization |

## L3: Mathematical Structures (Complete)
| Structure | Implementation |
|-----------|---------------|
| Fourier Transform (DFT/FFT) | Radix-2 DIT FFT in `audio_stft.c` |
| Short-Time Fourier Transform | `stft_analyze()`, `stft_synthesize()` |
| DCT Type-II | `dct_type2()` in `audio_mfcc.c` |
| Cepstrum | `cepstrum_real()`, `cepstrum_complex()` in `audio_cepstrum.c` |
| Autocorrelation | `levinson_durbin()` computes it implicitly in LPC |
| Z-transform (all-pole model) | LPC polynomial A(z) in `lpc_synthesize()` |
| Mel filterbank | Triangular overlapping filters in `mfcc_config_create()` |

## L4: Fundamental Laws (Complete)
| Theorem/Law | Implementation |
|-------------|---------------|
| Nyquist-Shannon sampling theorem | `nyquistCondition` in `audio_dsp.lean`; anti-alias filter validation in tests |
| Parseval's theorem | Verified in STFT roundtrip: energy preserved |
| Wiener-Khinchin theorem | Autocorrelation ↔ Power spectrum in LPC analysis |
| Levinson-Durbin recursion | `levinson_durbin()` solves Yule-Walker equations |
| COLA constant overlap-add | `stft_synthesize()` with OLA normalization |
| Wiener filter optimality | `wienerFilter` gain bounds proof in Lean |

## L5: Algorithms/Methods (Complete)
| Algorithm | Implementation |
|-----------|---------------|
| FFT (Cooley-Tukey radix-2 DIT) | `fft_radix2()` in `audio_stft.c` |
| STFT analysis/synthesis | `stft_analyze()`, `stft_synthesize()` |
| Griffin-Lim phase reconstruction | `stft_griffin_lim()` |
| MFCC extraction pipeline | `mfcc_extract()`: Mel filterbank → Log → DCT |
| Levinson-Durbin recursion | `levinson_durbin()` O(p²) |
| LPC analysis (autocorrelation method) | `lpc_analyze_autocorr()` |
| FIR filter design (window method) | `filter_design_fir_window()` |
| IIR biquad design (EQ Cookbook) | `filter_design_biquad()` 8 filter types |
| VAD (energy + ZCR + spectral entropy) | `vad_energy_detect()`, `vad_zcr_detect()`, `vad_combined_detect()` |
| Pitch detection (autocorrelation) | `pitch_autocorrelation()` |
| Pitch detection (YIN) | `pitch_yin()` with parabolic interpolation |
| Pitch detection (AMDF) | `pitch_amdf()` |
| Pitch detection (cepstral) | `pitch_cepstral()` |
| G.711 mu-law / A-law companding | `mulaw_encode/decode`, `alaw_encode/decode` |
| ADPCM (G.726-like) | `adpcm_encode/decode_sample()` |
| Spectral subtraction | `enhance_spectral_subtraction()` |
| Wiener filter (noise reduction) | `enhance_wiener_filter()` |
| Sinc interpolation (resampling) | `resample_process()`, `resample_rational()` |
| Dynamic range compression | `compressor_process()` with soft knee |
| Look-ahead limiting | `limiter_process()` |
| DTW (Sakoe-Chiba band) | `dtw_compute()` + `dtw_backtrack()` |
| Cepstral liftering | `cepstrum_lifter()` |
| Formant estimation (LPC root-finding) | `formant_estimate_lpc()` |
| Formant tracking | `formant_track()` |
| Mel scale conversion | `audio_hz_to_mel()`, `audio_mel_to_hz()` |

## L6: Canonical Problems (Complete)
| Problem | Implementation |
|---------|---------------|
| Sine WAV generation | `examples/ex_sine_wav.c` |
| MFCC feature extraction | `examples/ex_mfcc_features.c` |
| Pitch detection on tones | `examples/ex_pitch_detect.c` |
| Sample rate conversion | `examples/ex_resample.c` |
| Noise reduction pipeline | Spectral subtraction + Wiener in `audio_enhance.c` |
| Speech/non-speech discrimination | VAD combined detection |
| Isolated word recognition | DTW distance computation |
| Vowel classification | `formant_vowel_classify()` (Peterson & Barney 1952) |

## L7: Applications (Partial+)
| Application | Status |
|-------------|--------|
| WAV file I/O | Complete: `audio_wav_read()`, `audio_wav_write()` |
| VoIP codec (G.711) | Complete: mu-law + A-law |
| Keyword spotting | Partial: DTW-based template matching |
| Speaker identification | Partial: MFCC + cepstral distance |
| Audio codec design | Partial: ADPCM codec |

## L8: Advanced Topics (Partial+)
| Topic | Implementation |
|-------|---------------|
| Wiener filter (MMSE) | `enhance_wiener_filter()` + MMSE-Log gain |
| Griffin-Lim iterative phase reconstruction | `stft_griffin_lim()` |
| Polyphase resampling | `resample_rational()` with L/M factor |
| Soft-knee compression | `compressor_gain_computer()` knee interpolation |

## L9: Research Frontiers (Partial)
| Topic | Status |
|-------|--------|
| Deep learning for speech | Documented only — neural vocoder references |
| End-to-end ASR | Documented only |
| Neural audio codecs | Documented only |