/*
 * q18.h - 18-bit two's-complement scalar arithmetic (Verilog: q18_* leaf logic)
 *
 * NUMBER FORMAT
 *   q18_t is an 18-bit two's-complement integer, range -131072 .. +131071.
 *   Twiddle factors read it as Q1.17 (value / 2^17, range [-1, +1)). Data
 *   samples are plain integers whose scale is set by the FFT schedule (see
 *   fft_q18.h).
 *
 * SIGN-EXTENSION ASSUMPTIONS (the C model and the Verilog port must agree)
 *   S1  Storage. A q18_t is held in an int32_t and is ALWAYS sign-extended:
 *       bits 31..17 all equal bit 17. Every function that produces a q18_t
 *       guarantees this by calling q18_wrap(). In Verilog a q18_t is
 *       "wire signed [17:0]"; sign extension to any wider width is
 *       {{k{x[17]}}, x}, which $signed() operands get automatically when they
 *       appear in a wider signed expression.
 *   S2  Addition width. q18_add / q18_sub take two sign-extended 18-bit
 *       operands and form the exact 19-bit result before wrapping it back to
 *       18 bits. Because the C operands are sign-extended int32_t values, the
 *       C "+" is exactly the Verilog 19-bit add of the operands sign-extended
 *       by one bit. The result is then wrapped (low 18 bits kept, bit 17
 *       copied upward), which is what an 18-bit Verilog register does when a
 *       19-bit sum is assigned to it. The FFT schedule guarantees the wrap
 *       never changes the value for in-range inputs (see fft_q18.h, "input
 *       limit"); if it does, the overflow counter is incremented.
 *   S3  Round-and-shift width. q18_round_shift takes a WIDE value (up to
 *       int64_t: a 19-bit sum or a 37-bit product sum), adds 2^(sh-1), shifts
 *       right ARITHMETICALLY (Verilog >>> on a signed operand), and only then
 *       wraps to 18 bits. The rounding constant is added at full width, so the
 *       sign is never lost before the shift. Rounding is round-half-up
 *       (toward +infinity on exact halves), identical to (v + 2^(sh-1)) >>> sh.
 *   S4  Arithmetic shift. C leaves ">>" of a negative signed value
 *       implementation-defined, so q18_asr() implements floor division by 2^sh
 *       without relying on it. This equals Verilog ">>>" on a signed operand.
 *       (Verilog ">>" or an unsigned operand would shift in zeros: always
 *       declare these operands signed.)
 *   S5  Left shift. q18_scale_pow2 with a negative exponent multiplies by
 *       2^k exactly (no rounding) and then wraps; Verilog: x <<< k into a
 *       register at least 18 bits wide.
 *
 * OVERFLOW COUNTER
 *   Functions that can wrap take "uint32_t *ovf". If it is non-zero, *ovf is
 *   incremented each time a wrap changes a value. Pass 0 to ignore. The
 *   counter exists only in the C model (a Verilog debug port could mirror it).
 */
#pragma once

#include <stdint.h>

typedef int32_t q18_t; /* 18-bit value, sign-extended in 32 bits (S1) */

enum q18_limits
{
  Q18_BITS      = 18,
  Q18_FRAC_BITS = 17,        /* Q1.17 twiddles */
  Q18_MAX       = 131071,    /*  2^17 - 1 */
  Q18_MIN       = -131072    /* -2^17     */
};

/* Wrap any integer to 18 bits (keep bits 17..0, sign-extend bit 17).
   in : v   any value
   out: v mod 2^18 in [-131072, 131071]; *ovf += 1 if that differs from v */
q18_t q18_wrap(int64_t v, uint32_t *ovf);

/* Arithmetic (floor) shift right, sh = 0..62 (S4). Verilog: v >>> sh. */
int64_t q18_asr(int64_t v, uint32_t sh);

/* Round-half-up shift right, then wrap to 18 bits (S3).
   in : v  wide signed value; sh  shift, 0 = no rounding
   out: wrap18((v + 2^(sh-1)) >>> sh) */
q18_t q18_round_shift(int64_t v, uint32_t sh, uint32_t *ovf);

/* v * 2^-s: s > 0 rounded right shift (S3), s < 0 exact left shift (S5),
   s = 0 unchanged. Result wrapped to 18 bits. */
q18_t q18_scale_pow2(q18_t v, int32_t s, uint32_t *ovf);

/* a + b and a - b at 19 bits, wrapped to 18 bits (S2). */
q18_t q18_add(q18_t a, q18_t b, uint32_t *ovf);
q18_t q18_sub(q18_t a, q18_t b, uint32_t *ovf);

/* -a wrapped to 18 bits (only -(-131072) wraps). */
q18_t q18_neg(q18_t a, uint32_t *ovf);

/* |a| as an unsigned 18-bit magnitude, 0 .. 131072 (no wrap: 2^17 fits). */
uint32_t q18_abs(q18_t a);
