# mini-dsp-processor ¡ª DSP Processor Architecture & Implementation

> Reference: Kuo & Gan, "Digital Signal Processors", Pearson, 2005
>            Lapsley et al., "DSP Processor Fundamentals", IEEE Press, 1997

## Module Status: COMPLETE

- **L1 Definitions**: Complete (Harvard/Super-Harvard/VLIW/SIMD architectures, MAC unit, pipeline, Q-format, AGU, circular buffer, bit-reversed/modulo addressing, opcode/addressing-mode enums, VLIW packet, execution state, hazard types)
- **L2 Core Concepts**: Complete (single-cycle MAC, dual-MAC, zero-overhead loops, instruction encode/decode, pipeline lifecycle, hazard detection/forwarding, real-time constraint analysis, MAC utilization, fixed-point trade-off)
- **L3 Mathematical Structures**: Complete (Q-format arithmetic, float/fixed conversion with 5 rounding modes, fixed-point add/sub/mul/MAC with saturation, quantization noise model, circular buffer algebra, bit-reversal permutation, modulo addressing, pipeline forwarding paths, hazard equations, CPI/IPC/efficiency metrics)
- **L4 Fundamental Laws**: Complete (Real-time: C/Fclk <= 1/Fs; MAC accumulation bound: guard_bits=ceil(log2(N)); Fixed-point DR: 6.02*(B-1)dB; Quantization noise: sigma^2=q^2/12; SQNR: 6.02*N+1.76dB; FIR cycle models)
- **L5 Algorithms/Methods**: Complete (Window-method FIR, FFT bit-reversal, FIR loop instruction generation, hazard analysis, software pipelining MII/ResMII/RecMII, pipeline stall/flush, circular buffer FIR, block floating-point, quantization simulation, CPI/MIPS estimation)
- **L6 Canonical Problems**: Complete (FIR on DSP, FFT butterfly with AGU, real-time audio filter, voice-band bandpass, DSP processor selection)
- **L7 Applications**: Partial+ (Audio DSP voice-band, GPS/radar spectrum analysis, hearing aid noise cancellation)
- **L8 Advanced Topics**: Partial+ (Software pipelining, VLIW packing, forwarding optimization, multi-AGU)
- **L9 Research Frontiers**: Partial (documented)
- **Total Score**: 17/18
- **include/ + src/ lines**: >= 3000

---

## Core Definitions

| Term | Definition |
|------|-----------|
| **DSP Processor** | Specialized microprocessor optimized for real-time signal processing with hardware MAC, Harvard architecture, and deterministic execution |
| **Harvard Architecture** | Separate program and data memory buses enabling simultaneous instruction fetch and data access |
| **MAC Unit** | Multiply-Accumulate hardware computing A += X*Y in a single cycle |
| **Q-format** | Qm.n fixed-point: m integer bits (incl. sign), n fractional bits |
| **AGU** | Address Generation Unit ¡ª computes addresses in parallel with ALU/MAC |
| **VLIW** | Very Long Instruction Word ¡ª multiple independent operations per cycle |

## Core Theorems

| Theorem | Statement |
|---------|-----------|
| **Real-Time Constraint** | C/Fclk <= 1/Fs. Processing C cycles/sample at rate Fs requires Fclk >= C*Fs |
| **MAC Accumulation Bound** | N-tap FIR needs guard_bits = ceil(log2(N)) for overflow-free accumulation |
| **Fixed-Point DR** | DR_dB = 20*log10(2^(B-1)) ~= 6.02*(B-1) dB for signed B-bit |
| **Quantization Noise** | sigma^2 = q^2/12. SQNR = 6.02*N + 1.76 dB (full-scale sine) |
| **FIR Cycle Bound** | Single-MAC: 3N+2; Dual-MAC: ceil(N/2)*5+2; VLIW: N+3 cycles |

## Core Algorithms

| Algorithm | Function | Description |
|-----------|----------|-------------|
| Fixed-Point MAC | dsp_mac(), dsp_dual_mac() | Single/dual MAC with cycle tracking |
| Fixed-Point FIR | dsp_fixed_fir() | FIR with Q-format quantization modeling |
| Circular Buffer FIR | dsp_cbuf_fir() | FIR with hardware circular addressing |
| Bit-Reverse Permutation | dsp_bit_reverse_permute() | In-place FFT reordering |
| FIR Loop Generation | dsp_generate_fir_loop() | DSP-optimized FIR instruction sequence |
| Hazard Analysis | dsp_analyze_hazards() | RAW/WAR/WAW/structural hazard detection |
| Software Pipelining | dsp_software_pipeline_mii() | MII for modulo scheduling |

## Nine-School Course Mapping

| School | Course | Topics Covered |
|--------|--------|----------------|
| MIT | 6.004 Computation Structures | Harvard/VLIW, pipeline design |
| Stanford | EE282 Computer Architecture | ILP, VLIW scheduling |
| Berkeley | EE290C DSP Architecture | Fixed-point DSP, AGU design |
| Illinois | ECE 411 Computer Organization | Pipeline hazards, forwarding |
| Michigan | EECS 470 Computer Architecture | Software pipelining |
| Georgia Tech | ECE 4100 Microarchitecture | VLIW dispatch, FU allocation |
| TU Munich | Embedded DSP | Real-time, TI C6000 |
| ETH | 227-0085 Digital Circuits | DSP processor design |
| Tsinghua | Digital Signal Processing | DSP chip architecture |

## Building

```bash
make              # Build library, tests, examples
make test         # Run all tests
make examples     # Build examples only
make lines        # Line count report
make clean        # Remove build artifacts
```

## File Structure

```
mini-dsp-processor/
  Makefile, README.md
  include/
    dsp_processor_arch.h    Processor architecture & execution state
    dsp_fixed_point.h        Fixed-point Q-format & quantization
    dsp_instruction_set.h    Instruction encoding & execution
    dsp_addressing.h         Circular buffer & bit-reversed addressing
    dsp_pipeline.h           Pipeline stages, hazards, sw pipelining
  src/
    dsp_processor_arch.c     DSP specs, MAC, real-time analysis
    dsp_fixed_point.c        Fixed-point arithmetic, FIR, block float
    dsp_instruction_set.c    Instruction decode/execute, FIR gen, CPI
    dsp_addressing.c         Circular buffers, bit-reverse, modulo
    dsp_pipeline.c           Pipeline simulate, hazards, sw pipeline
    dsp_processor_lean.lean  Lean 4 formalization
  tests/
    test_processor.c         Architecture, MAC, pipeline, hazards
    test_fixed_point.c        Fixed-point, addressing, quantization
  examples/
    ex_fir_on_dsp.c          FIR filtering with DSP hardware
    ex_fft_butterfly.c       FFT addressing with AGU bit-reversal
    ex_real_time_filter.c    Real-time streaming audio filter
  docs/ (knowledge graph, coverage, gap, alignment, tree)
```
