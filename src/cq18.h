/*
 * cq18.h - complex 18-bit arithmetic (Verilog: complex adder and complex
 *          multiplier modules)
 *
 * TYPES
 *   cq18_t       complex sample, re and im each a q18_t (sign-extended, S1 in
 *                q18.h). A memory word is 36 bits: {im[17:0], re[17:0]}.
 *   cq18_wide_t  un-wrapped complex sum, re and im up to 19 bits (the output
 *                of an adder whose result has not been rounded or wrapped yet).
 *                Held sign-extended in int32_t.
 *
 * SIGN-EXTENSION ASSUMPTIONS FOR COMPLEX MULTIPLICATION (x * w)
 *   M1  Both operands are signed 18-bit: x = data, w = Q1.17 twiddle (|w| <= 1,
 *       +1.0 stored as 131071). In Verilog BOTH multiplier inputs must be
 *       declared signed; if either is unsigned the product is unsigned and the
 *       sign is lost. One 18 x 18 signed multiply fits one DSP block.
 *   M2  Each partial product x.re*w.re, x.im*w.im, x.re*w.im, x.im*w.re is an
 *       exact 36-bit signed value (|product| <= 2^34). The C model forms it in
 *       int64_t from sign-extended operands, i.e. it is the product of the
 *       operands sign-extended to 64 bits.
 *   M3  The two partial products of each output are added or subtracted at 37
 *       bits (each sign-extended by one bit first), exactly, with no
 *       intermediate rounding: re = xr*wr - xi*wi, im = xr*wi + xi*wr.
 *   M4  The 37-bit sum gets the rounding constant 2^(16 + sh) added at full
 *       width, is shifted right ARITHMETICALLY by 17 + sh, and only then
 *       wrapped to 18 bits (S3/S4 in q18.h). "sh" folds a stage's rounded
 *       >> sh scaling into the multiplier output, so every output is rounded
 *       ONCE (as in the Bambu-tested arm_cfft_radix4_q17.c).
 *   M5  Four real multipliers per complex product. (A 3-multiplier form
 *       would change the rounding and break bit-exactness with the tested
 *       model.)
 *
 * MULTIPLICATION BY +j / -j
 *   Done by swapping re/im and negating one of them; no multiplier. It is only
 *   applied to the 18-bit differences inside the butterfly (see
 *   bfly_r4_q18.h), where the negation can not overflow for in-range inputs.
 */
#pragma once

#include "q18.h"

typedef struct
{
  q18_t re;
  q18_t im;
} cq18_t;

typedef struct
{
  int32_t re;
  int32_t im;
} cq18_wide_t;

/* Build a complex value; re and im are wrapped to 18 bits. */
cq18_t cq18_make(int32_t re, int32_t im, uint32_t *ovf);

/* a + b, a - b, each component at 19 bits then wrapped to 18 bits (S2). */
cq18_t cq18_add(cq18_t a, cq18_t b, uint32_t *ovf);
cq18_t cq18_sub(cq18_t a, cq18_t b, uint32_t *ovf);

/* a + b and a - b at full 19-bit width, NOT wrapped (input to a rounding
   stage or a multiplier). */
cq18_wide_t cq18_add_wide(cq18_t a, cq18_t b);
cq18_wide_t cq18_sub_wide(cq18_t a, cq18_t b);

/* a * (-j) = (a.im, -a.re) and a * (+j) = (-a.im, a.re), wrapped to 18 bits. */
cq18_t cq18_mul_neg_j(cq18_t a, uint32_t *ovf);
cq18_t cq18_mul_pos_j(cq18_t a, uint32_t *ovf);

/* Round each component of a wide value: wrap18((v + 2^(sh-1)) >>> sh). */
cq18_t cq18_round_shift(cq18_wide_t a, uint32_t sh, uint32_t *ovf);

/* Wrap each component of a wide value to 18 bits (no shift). */
cq18_t cq18_wrap(cq18_wide_t a, uint32_t *ovf);

/* Complex multiply with one rounding (M1-M4):
   in : x data, w Q1.17 twiddle, sh extra right shift (0 = plain Q1.17 product)
   out: re = wrap18((xr*wr - xi*wi + 2^(16+sh)) >>> (17+sh))
        im = wrap18((xr*wi + xi*wr + 2^(16+sh)) >>> (17+sh)) */
cq18_t cq18_mul(cq18_t x, cq18_t w, uint32_t sh, uint32_t *ovf);

/* Each component scaled by 2^-s (q18_scale_pow2). */
cq18_t cq18_scale_pow2(cq18_t a, int32_t s, uint32_t *ovf);
