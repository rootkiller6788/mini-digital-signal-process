# Gap Report — mini-audio-speech-dsp

## Missing Items (Priority Order)

### High Priority
- None (core coverage complete)

### Medium Priority
- [ ] HMM-based speech recognition (L8)
- [ ] GMM speaker modeling (L8)
- [ ] Perceptual audio coding (MP3/AAC principles) (L7)
- [ ] Beamforming for microphone arrays (L8)

### Low Priority
- [ ] Neural network integration (L9)
- [ ] Voice conversion / neural vocoders (L9)
- [ ] End-to-end ASR (L9)
- [ ] Audio source separation (L8)

## Known Limitations
1. FFT is limited to power-of-2 sizes (radix-2 DIT only)
2. LPC formant estimation uses peak-picking, not polynomial root-finding
3. Noise estimation uses simple averaging, not minimum statistics
4. DTW uses O(N*M) complexity, no lower-bound pruning