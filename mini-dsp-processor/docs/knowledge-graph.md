# Knowledge Graph - DSP Processor Architecture

## L1: Definitions
- DSP Processor, Harvard/Von Neumann/Super-Harvard/VLIW/SIMD
- MAC unit, Dual-MAC, accumulator guard bits
- Instruction cycle, pipeline stage, bubble/stall
- Q-format Qm.n, quantization step q=2^(-n)
- AGU, DMA, zero-overhead loop, delayed branch
- Circular buffer, bit-reversed addressing, modulo
- Opcode, addressing mode, VLIW packet
- Fixed-point DR, saturation, rounding modes

## L2: Core Concepts
- Harvard vs Von Neumann trade-off
- Single-cycle MAC, dual-MAC throughput
- Pipeline stages (F-D-E-M-W), forwarding/bypass
- Instruction-level parallelism, VLIW dispatch
- Software pipelining: prologue/kernel/epilogue
- Real-time constraint, deterministic execution
- Fixed vs floating-point DSP trade-off
