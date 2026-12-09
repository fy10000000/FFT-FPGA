/*
 * spectrum_mul_q18.h - point-by-point product of two 18-bit spectra with one
 *                      block shift (Verilog: one complex multiplier, a shift
 *                      selected once per block, and an OR-reduce register)
 *
 * USE
 *   Fast convolution / correlation between two N-point forward FFTs and an
 *   inverse FFT:
 *     fft_q18_forward(&plan, a, &ovf);                       // A = 2^g DFT(a)
 *     fft_q18_forward(&plan, b, &ovf);                       // B = 2^g DFT(b)
 *     mag = cq18_spectrum_mul(a, b, N, SPECTRUM_MUL_CONJ_B, p, &s, &ovf);
 *     fft_q18_inverse_bfp(&plan, p, mag, &e, &ovf);           // y, exponent e
 *   Result (circular, length N):
 *     SPECTRUM_MUL_PLAIN : (a (*) b)[m] = sum_n a[n] b[m-n]       = y[m] * 2^(e + s - 2g) / N
 *     SPECTRUM_MUL_CONJ_B: corr[m]      = sum_n a[n] conj(b[n-m]) = y[m] * 2^(e + s - 2g) / N
 *   (g = fft_q18_forward_gain_log2: 4 at 1K, 2 at 4K, 0 at 16K.)
 *
 * BLOCK SHIFT (the scheme the ors_fidelity test used on recorded I&Q data)
 *   bits(v) = number of significant bits of v (0 for v = 0), mag = bitwise OR
 *   of every |re| and |im| of a spectrum (bfp_q18.h).
 *     s = max(0, bits(mag_a) + bits(mag_b) + 2 - 17)
 *   Every component is below 2^bits, so each output component
 *   |ar*br -/+ ai*bi| < 2 * 2^(bits_a + bits_b) and after >> s it is below
 *   2^16: one bit of margin under the 18-bit limit, for any inputs. (s with
 *   "+ 1" instead of "+ 2" would also be safe and keep one more bit; "+ 2" is
 *   kept for bit-exactness with the tested model.)
 *
 * ARITHMETIC (sign-extension rules M1-M4 of cq18.h, with a variable shift)
 *   Four exact 18 x 18 signed products (36 bits), summed in pairs at 37 bits,
 *   2^(s-1) added at full width, arithmetic shift by s, wrap to 18 bits. One
 *   rounding per output. Unlike cq18_mul there is no fixed >> 17: both
 *   operands are data, not Q1.17 twiddles.
 *     plain : re = ar*br - ai*bi,  im = ai*br + ar*bi
 *     conj b: re = ar*br + ai*bi,  im = ai*br - ar*bi
 *
 * HARDWARE NOTE
 *   mag_a and mag_b are free in hardware: the last FFT stage accumulates them
 *   while it writes its outputs (as fft_q18_stage returns). This C function
 *   scans the two inputs instead.
 */
#pragma once

#include <stdint.h>
#include "cq18.h"

typedef enum
{
  SPECTRUM_MUL_PLAIN  = 0, /* a[k] * b[k]       -> convolution */
  SPECTRUM_MUL_CONJ_B = 1  /* a[k] * conj(b[k]) -> correlation */
} spectrum_mul_mode_t;

/* Number of significant bits of v (0 for 0, 1 for 1, 18 for 131072). */
uint32_t spectrum_mul_q18_bits(uint32_t v);

/* Block shift s = max(0, bits(mag_a) + bits(mag_b) + 2 - 17). */
uint32_t spectrum_mul_q18_shift(uint32_t mag_a, uint32_t mag_b);

/* One element: wrap18(round((a * b or a * conj(b)) / 2^shift)).
   in : a, b data; mode; shift (0 = no rounding) */
cq18_t cq18_mul_shift(cq18_t a, cq18_t b, spectrum_mul_mode_t mode, uint32_t shift,
                      uint32_t *ovf);

/* Point-by-point product of two n-point spectra.
   in : a[n], b[n] any 18-bit values; mode
   out: out[n] (may be the same array as a or b);
        *shift = the block shift s applied (see above), so that
        out[k] = a[k] * b[k] (or conj) * 2^-s, rounded;
        returns the block magnitude of out (pass to fft_q18_inverse_bfp) */
uint32_t cq18_spectrum_mul(const cq18_t *a, const cq18_t *b, uint32_t n,
                           spectrum_mul_mode_t mode, cq18_t *out, uint32_t *shift,
                           uint32_t *ovf);
