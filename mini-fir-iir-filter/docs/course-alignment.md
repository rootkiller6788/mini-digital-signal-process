# Course Alignment — FIR/IIR Digital Filters

## Nine-School Curriculum Mapping

| School | Course | Relevant Chapters | Our Coverage |
|--------|--------|-------------------|--------------|
| **MIT** | 6.003 Signal Processing | Ch. 11-12: DT filters, FIR/IIR design | Window method, bilinear transform, stability |
| **Stanford** | EE102A Signal Processing | Ch. 8: Digital filter design | Remez, bilinear, impulse invariance |
| **Berkeley** | EE123 Digital Signal Processing | Ch. 7-8: FIR/IIR structures | DF-I, DF-II, DF2T, lattice, parallel |
| **Illinois** | ECE 310 DSP | Ch. 5-6: Filter design techniques | Kaiser window, frequency sampling |
| **Michigan** | EECS 351 DSP | Ch. 6: IIR structures | SOS cascade, biquad stability triangle |
| **Georgia Tech** | ECE 4270 DSP | Ch. 7: FIR design | Parks-McClellan, half-band |
| **TU Munich** | Signal Processing | Ch. 4-5: Digital filters | Butterworth, Chebyshev prototypes |
| **ETH** | 227-0427 Signal Processing | Ch. 6: Filter implementation | Quantization, roundoff, pole sensitivity |
| **清华** | 数字信号处理 | Ch. 5-6: FIR/IIR设计 | Complete coverage, all classic methods |

## Reference Textbooks

| Textbook | Chapters | Coverage |
|----------|----------|----------|
| Oppenheim & Schafer (2010) | Ch. 7 (Filter Design) | FIR window/Remez, IIR bilinear/impulse invariance |
| Proakis & Manolakis (2007) | Ch. 10 (Filter Design) | Analog prototypes, frequency transformations |
| Parks & Burrus (1987) | Ch. 3-5 (FIR/IIR) | Remez exchange, lattice structures |
| Jackson (1996) | Ch. 7 (Structures) | SOS ordering, quantization noise |
| Antoniou (2006) | Ch. 7-9 (Approximations) | Butterworth, Chebyshev, Elliptic |
| Mitra (2010) | Ch. 7-8 (FIR/IIR) | Allpass, minimum-phase, complementary filters |

## Topic Coverage by Course

```
                    Window  Remez  Bilinear  Impulse  SOS  Lattice  Quant  Stability
MIT 6.003            ✓       ✓       ✓        ✓       ✓     -       ✓      ✓
Stanford EE102A      ✓       ✓       ✓        ✓       ✓     -       -      ✓
Berkeley EE123       ✓       -       ✓        ✓       ✓     ✓       ✓      ✓
Illinois ECE 310     ✓       ✓       ✓        -       ✓     -       -      ✓
Michigan EECS 351    ✓       -       ✓        ✓       ✓     -       -      ✓
Georgia Tech 4270    ✓       ✓       -        -       ✓     -       -      ✓
TU Munich SP         ✓       -       ✓        ✓       -     -       -      ✓
ETH 227-0427         ✓       -       ✓        ✓       ✓     -       ✓      ✓
清华 DSP             ✓       ✓       ✓        ✓       ✓     ✓       -      ✓
Our Coverage         ✓       ✓       ✓        ✓       ✓     ✓       ✓      ✓
```

## Unique Contributions Over Standard Curriculum

1. **8 window types** (standard courses cover 3-4)
2. **Jury stability test** (most courses use pole computation only)
3. **Lattice-ladder structures** (Gray-Markel, typically graduate-level)
4. **Unified design framework** (`filter_design()` with auto method selection)
5. **Lean 4 formalization** (stability theorems, linear phase conditions)
