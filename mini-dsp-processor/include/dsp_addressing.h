/**
 * @file dsp_addressing.h
 * @brief DSP Addressing Modes - Circular Buffers, Bit-Reversed, and AGU
 *
 * Reference: Kuo & Gan, "Digital Signal Processors", Ch.4
 *            Lapsley et al., "DSP Processor Fundamentals", Ch.5
 *
 * DSP processors feature specialized Address Generation Units (AGUs) that
 * compute memory addresses in parallel with ALU/MAC operations. This enables
 * "free" address updates during signal processing loops.
 *
 * @defgroup L1-Definitions
 * - AGU (Address Generation Unit): dedicated hardware for address computation
 * - Circular Buffer: fixed-size buffer with wrap-around addressing
 * - Bit-Reversed Addressing: address permutation for in-place FFT reordering
 * - Modulo Addressing: address = (base + offset) mod N for circular access
 *
 * @defgroup L2-CoreConcepts
 * - Circular buffers eliminate data movement in FIR/IIR filtering
 * - Bit-reversed addressing enables in-place FFT without array reordering
 * - AGU operates in parallel with MAC, adding zero overhead to address updates
 * - Multiple AGUs enable simultaneous dual-operand fetch in Harvard architecture
 */

#ifndef DSP_ADDRESSING_H
#define DSP_ADDRESSING_H

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L1: Circular Buffer
 * ============================================================================ */

/**
 * @brief Circular buffer configuration
 *
 * A circular buffer of length N maintains a sliding window of the last N
 * samples. When the write pointer reaches the end, it wraps to the beginning.
 * This is the fundamental data structure for FIR filtering and adaptive filters.
 *
 * Memory layout:
 *   buffer[0..N-1]: data storage
 *   write_index: current write position (0..N-1)
 *   The most recent sample is at buffer[write_index].
 *
 * FIR access pattern (oldest to newest):
 *   for k in 0..N-1: access buffer[(write_index - k + N) % N]
 */
typedef struct {
    double *buffer;       /**< Circular buffer storage, length N */
    size_t  N;            /**< Buffer capacity (number of samples) */
    size_t  write_index;  /**< Current write position (0..N-1) */
    size_t  count;        /**< Number of valid samples (0..N) */
} dsp_circular_buffer_t;

/* ============================================================================
 * L2: Circular Buffer Operations
 * ============================================================================ */

/**
 * @brief Allocate and initialize a circular buffer
 *
 * @param N  Buffer capacity (must be > 0)
 * @return   Allocated circular buffer, NULL on failure
 */
dsp_circular_buffer_t *dsp_cbuf_alloc(size_t N);

/**
 * @brief Free circular buffer
 */
void dsp_cbuf_free(dsp_circular_buffer_t *cb);

/**
 * @brief Write a sample to the circular buffer (with wrap-around)
 *
 * Advances write_index and stores the sample. If buffer is full,
 * overwrites the oldest sample.
 *
 * @param cb     Circular buffer
 * @param sample Value to write
 */
void dsp_cbuf_write(dsp_circular_buffer_t *cb, double sample);

/**
 * @brief Read a delayed sample from the circular buffer
 *
 * Reads the sample that was written 'delay' steps ago.
 * delay=0 returns the most recent sample.
 * delay=1 returns the sample before that, etc.
 *
 * @param cb     Circular buffer
 * @param delay  Number of steps back (0..N-1)
 * @return       The delayed sample value
 */
double dsp_cbuf_read_delayed(const dsp_circular_buffer_t *cb, size_t delay);

/**
 * @brief Reset circular buffer (clear all samples)
 */
void dsp_cbuf_reset(dsp_circular_buffer_t *cb);

/* ============================================================================
 * L3: Circular Buffer FIR Filtering
 * ============================================================================ */

/**
 * @brief FIR filter using circular buffer (hardware AGU simulation)
 *
 * y[n] = sum_{k=0}^{N-1} b[k] * x[(n - k) mod N]
 *
 * This simulates the hardware circular addressing mode where the AGU
 * automatically wraps the address without software modulo operations.
 *
 * @param coeff   Filter coefficients (length N)
 * @param N       Filter order
 * @param cbuf    Input circular buffer
 * @return        Filtered output sample
 */
double dsp_cbuf_fir(const double *coeff, size_t N,
                     const dsp_circular_buffer_t *cbuf);

/* ============================================================================
 * L1 & L3: Bit-Reversed Addressing
 * ============================================================================ */

/**
 * @brief Compute bit-reversed index for FFT reordering
 *
 * For a binary number with 'bits' bits, reverses the bit order.
 * Example: 011 (3) -> 110 (6) for 3-bit reversal.
 *
 * Used in FFT: data at index k is swapped with data at index bitrev(k)
 * for k < bitrev(k) to achieve in-place bit-reversed order.
 *
 * @param index  Original index (0 to 2^bits - 1)
 * @param bits   Number of bits (e.g., 10 for 1024-point FFT)
 * @return       Bit-reversed index
 */
size_t dsp_bit_reverse(size_t index, size_t bits);

/**
 * @brief Generate bit-reversed index table for FFT
 *
 * Pre-computed table avoids per-access bit-reversal computation.
 * Many DSPs have hardware bit-reverse addressing in their AGU.
 *
 * @param bits   Number of bits (FFT size = 2^bits)
 * @return       Table of bit-reversed indices (length 2^bits), caller must free
 */
size_t *dsp_bit_reverse_table(size_t bits);

/**
 * @brief Permute an array to bit-reversed order (in-place)
 *
 * Swaps elements so that data[i] moves to data[bitrev(i)].
 * Uses the standard algorithm: only swap when i < bitrev(i).
 *
 * @param data   Array to permute (modified in place)
 * @param N      Array length (must be power of 2)
 */
void dsp_bit_reverse_permute(double *data, size_t N);

/**
 * @brief Compute bit-reversed increment (AGU hardware operation)
 *
 * In hardware, the AGU adds the step size using bit-reversed carry
 * propagation instead of normal carry.
 *
 * @param current  Current bit-reversed address
 * @param step     Increment step (usually 1)
 * @param bits     Number of bits
 * @return         Next bit-reversed address
 */
size_t dsp_bit_reverse_increment(size_t current, size_t step, size_t bits);

/* ============================================================================
 * L3 & L5: Modulo Addressing (Generalized Circular)
 * ============================================================================ */

/**
 * @brief Compute modulo address: (base + offset) mod M
 *
 * In hardware AGU, modulo addressing is performed in the same cycle as
 * the memory access. The modulo register (M) defines the buffer length.
 *
 * @param base    Base address of buffer
 * @param offset  Offset within buffer
 * @param M       Modulo value (buffer length)
 * @return        Wrapped address = base + (offset % M)
 */
size_t dsp_modulo_address(size_t base, size_t offset, size_t M);

/**
 * @brief Check if a number is a power of 2 (required by DSP hardware AGUs)
 *
 * @param M  Value to check
 * @return   true if M is a power of 2
 */
bool dsp_is_power_of_two(size_t M);

/**
 * @brief AGU post-modify address computation
 *
 * Simulates the AGU operation: compute next address with modulo wrap,
 * then optionally update the base register.
 *
 * @param base        Base address (input, may be updated)
 * @param offset      Current offset
 * @param increment   Step size
 * @param M           Modulo value
 * @param update_base true if base should be updated
 * @return            Next address: base + (offset + increment) % M
 */
size_t dsp_agu_post_modify(size_t *base, size_t offset, size_t increment,
                            size_t M, bool update_base);

/* ============================================================================
 * L5: Addressing Mode Performance Analysis
 * ============================================================================ */

/**
 * @brief Compare software vs hardware circular addressing cycle cost
 *
 * Software: modulo operation (division) costs ~20-80 cycles on most CPUs.
 * Hardware AGU: modulo addressing costs 0 extra cycles (parallel with ALU).
 *
 * @param N              Filter order
 * @param sample_rate    Sample rate in Hz
 * @param cpu_div_cycles Cycles for software modulo operation
 * @return               Cycles saved per second by hardware AGU
 */
double dsp_agu_cycles_saved(size_t N, double sample_rate, size_t cpu_div_cycles);

/**
 * @brief Compute required circular buffer memory for an FIR filter
 *
 * For an N-tap FIR: buffer_size = N + (block_size - 1) samples
 * Using overlap-add: buffer_size = max(N, block_size + N - 1)
 *
 * @param N          Filter order
 * @param block_size Input block size
 * @return           Required buffer size in samples
 */
size_t dsp_fir_buffer_size(size_t N, size_t block_size);

#ifdef __cplusplus
}
#endif

#endif /* DSP_ADDRESSING_H */
