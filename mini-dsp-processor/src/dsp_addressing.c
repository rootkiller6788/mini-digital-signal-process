/**
 * @file dsp_addressing.c
 * @brief DSP Addressing Modes - Circular Buffers, Bit-Reversed, AGU Implementation
 *
 * Reference: Kuo & Gan, "Digital Signal Processors", Ch. 4
 *            Lapsley et al., "DSP Processor Fundamentals", Ch. 5
 *            Oppenheim & Schafer, "Discrete-Time Signal Processing", Ch. 9 (FFT)
 */

#include "dsp_addressing.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ============================================================================
 * L1 & L2: Circular Buffer Implementation
 * ============================================================================ */

dsp_circular_buffer_t *dsp_cbuf_alloc(size_t N)
{
    if (N == 0) return NULL;

    dsp_circular_buffer_t *cb = (dsp_circular_buffer_t *)calloc(1, sizeof(dsp_circular_buffer_t));
    if (!cb) return NULL;

    cb->buffer = (double *)calloc(N, sizeof(double));
    if (!cb->buffer) {
        free(cb);
        return NULL;
    }

    cb->N = N;
    cb->write_index = 0;
    cb->count = 0;
    return cb;
}

void dsp_cbuf_free(dsp_circular_buffer_t *cb)
{
    if (cb) {
        free(cb->buffer);
        free(cb);
    }
}

void dsp_cbuf_write(dsp_circular_buffer_t *cb, double sample)
{
    if (!cb || !cb->buffer) return;

    cb->buffer[cb->write_index] = sample;

    /* Advance write pointer with wrap-around */
    cb->write_index = (cb->write_index + 1) % cb->N;

    /* Track fill level */
    if (cb->count < cb->N) {
        cb->count++;
    }
}

double dsp_cbuf_read_delayed(const dsp_circular_buffer_t *cb, size_t delay)
{
    if (!cb || !cb->buffer || delay >= cb->N) return 0.0;

    /* The most recent sample is at write_index - 1.
     * Delay k means we want the sample k steps before the most recent.
     * Index = (write_index - 1 - delay + N) % N */
    size_t idx = (cb->write_index + cb->N - 1 - delay) % cb->N;
    return cb->buffer[idx];
}

void dsp_cbuf_reset(dsp_circular_buffer_t *cb)
{
    if (!cb || !cb->buffer) return;
    memset(cb->buffer, 0, cb->N * sizeof(double));
    cb->write_index = 0;
    cb->count = 0;
}

/* ============================================================================
 * L3: Circular Buffer FIR Filter
 *
 * The FIR filter on a circular buffer simulates the hardware AGU:
 * the address wraps automatically, saving the modulo operation.
 * In software, the modulo is explicit but maps 1:1 to hardware behavior.
 * ============================================================================ */

double dsp_cbuf_fir(const double *coeff, size_t N,
                     const dsp_circular_buffer_t *cbuf)
{
    if (!coeff || !cbuf || !cbuf->buffer || N == 0) return 0.0;
    if (N > cbuf->N) return 0.0;  /* Filter order exceeds buffer size */

    double acc = 0.0;

    /* Walk backwards through the buffer from most recent to oldest sample.
     * In hardware: the AGU does post-decrement with circular wrap.
     * address = (current - k) mod N, all in one cycle. */
    for (size_t k = 0; k < N; k++) {
        double sample = dsp_cbuf_read_delayed(cbuf, k);
        acc += coeff[k] * sample;
    }

    return acc;
}

/* ============================================================================
 * L1 & L3: Bit-Reversed Addressing
 *
 * Bit-reversed addressing is essential for in-place FFT.
 * The Cooley-Tukey FFT algorithm naturally produces output in bit-reversed
 * order. Bit-reversed addressing in the AGU avoids the O(N) bit-reversal
 * permutation step by accessing data in bit-reversed order during butterfly
 * computations.
 *
 * Theorem: For an N-point FFT (N=2^m), the decimation-in-time output
 * appears in bit-reversed order: X[k] = FFT_out[bitrev(k, m)].
 *
 * Bit-reverse example (3 bits):
 *   000 (0) <-> 000 (0): self-symmetric
 *   001 (1) <-> 100 (4): swap
 *   010 (2) <-> 010 (2): self-symmetric
 *   011 (3) <-> 110 (6): swap
 *   101 (5) <-> 101 (5): self-symmetric
 *   111 (7) <-> 111 (7): self-symmetric
 * ============================================================================ */

size_t dsp_bit_reverse(size_t index, size_t bits)
{
    size_t reversed = 0;
    for (size_t i = 0; i < bits; i++) {
        reversed = (reversed << 1) | (index & 1);
        index >>= 1;
    }
    return reversed;
}

size_t *dsp_bit_reverse_table(size_t bits)
{
    if (bits == 0 || bits > 30) return NULL;

    size_t N = (size_t)1 << bits;
    size_t *table = (size_t *)malloc(N * sizeof(size_t));
    if (!table) return NULL;

    for (size_t i = 0; i < N; i++) {
        table[i] = dsp_bit_reverse(i, bits);
    }

    return table;
}

void dsp_bit_reverse_permute(double *data, size_t N)
{
    if (!data || N < 2) return;

    /* Verify N is a power of 2 */
    if (!dsp_is_power_of_two(N)) return;

    size_t bits = 0;
    size_t temp = N;
    while (temp > 1) {
        temp >>= 1;
        bits++;
    }

    /* Standard in-place bit-reversal permutation:
     * Swap data[i] with data[bitrev(i)] only when i < bitrev(i)
     * to avoid double-swapping. */
    for (size_t i = 0; i < N; i++) {
        size_t j = dsp_bit_reverse(i, bits);
        if (i < j) {
            double tmp = data[i];
            data[i] = data[j];
            data[j] = tmp;
        }
    }
}

size_t dsp_bit_reverse_increment(size_t current, size_t step, size_t bits)
{
    if (bits == 0) return 0;

    /* Hardware AGU bit-reversed increment:
     * Add 'step' to the bit-reversed address using reverse-carry propagation.
     * This is equivalent to: bitrev(bitrev(current) + step, bits)
     *
     * In hardware, the carry propagates from MSB to LSB (reverse of normal),
     * implemented with a dedicated carry chain in the AGU. */
    size_t natural = dsp_bit_reverse(current, bits);
    natural += step;
    size_t N = (size_t)1 << bits;
    natural %= N;
    return dsp_bit_reverse(natural, bits);
}

/* ============================================================================
 * L3 & L5: Modulo Addressing
 *
 * Modulo (circular) addressing is the most important AGU feature for DSP.
 * It enables efficient FIR, IIR, and adaptive filter implementations by
 * automatically wrapping addresses within a buffer boundary.
 *
 * In hardware (e.g., TI C5000, ADI SHARC):
 *   - Modulo register BK (block size) defines buffer length
 *   - Address register ARn holds current pointer
 *   - Post-modify: *ARn++% increments with modulo wrap
 *   - All done in parallel with ALU/MAC, 0 cycle overhead
 * ============================================================================ */

size_t dsp_modulo_address(size_t base, size_t offset, size_t M)
{
    if (M == 0) return base + offset;
    return base + (offset % M);
}

bool dsp_is_power_of_two(size_t M)
{
    /* Classic bit-twiddling: power of two has exactly one bit set.
     * x & (x-1) clears the lowest set bit; if result is 0, x is power of 2. */
    return (M > 0) && ((M & (M - 1)) == 0);
}

size_t dsp_agu_post_modify(size_t *base, size_t offset, size_t increment,
                            size_t M, bool update_base)
{
    if (!base || M == 0) return 0;

    /* Compute the next address: base + offset + increment, with modulo wrap */
    size_t next_addr = *base + offset + increment;

    /* Apply modulo for circular buffer wrap */
    if (dsp_is_power_of_two(M)) {
        /* For power-of-2 M, wrap by masking the offset portion */
        size_t offset_part = (offset + increment) & (M - 1);
        next_addr = *base + offset_part;
    } else {
        size_t offset_part = (offset + increment) % M;
        next_addr = *base + offset_part;
    }

    /* Update base pointer after computing the address */
    if (update_base) {
        *base = *base + increment;
    }

    return next_addr;
}

/* ============================================================================
 * L5: Performance Analysis
 * ============================================================================ */

double dsp_agu_cycles_saved(size_t N, double sample_rate, size_t cpu_div_cycles)
{
    /* Without AGU, each circular buffer access requires a modulo operation
     * (division = expensive). With AGU, modulo addressing is free.
     *
     * For an N-tap FIR at sample rate Fs:
     *   - N circular accesses per sample
     *   - Fs samples per second
     *   - cpu_div_cycles per software modulo
     *
     * Total cycles saved per second = N * Fs * cpu_div_cycles
     *
     * Example: 256-tap FIR at 48 kHz with 30-cycle software modulo:
     *   saved = 256 * 48000 * 30 = 368,640,000 cycles/s = ~369 MHz
     *   This is why AGU is essential for real-time DSP.
     */
    return (double)N * sample_rate * (double)cpu_div_cycles;
}

size_t dsp_fir_buffer_size(size_t N, size_t block_size)
{
    /* FIR buffer: need N coefficients + enough history for block processing.
     * Overlap-add method: buffer = max(N, block_size + N - 1)
     * Overlap-save method: buffer = block_size + N - 1
     *
     * We return the conservative overlap-save requirement. */
    size_t min_size = block_size + N - 1;
    return (min_size > N) ? min_size : N;
}
