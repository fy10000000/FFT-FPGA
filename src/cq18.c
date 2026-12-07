/*
 * cq18.c - complex 18-bit arithmetic. See cq18.h (M1-M5) and q18.h (S1-S5).
 */
#include "cq18.h"

cq18_t cq18_make(int32_t re, int32_t im, uint32_t *ovf)
{
  cq18_t r;
  r.re = q18_wrap((int64_t)re, ovf);
  r.im = q18_wrap((int64_t)im, ovf);
  return r;
}

cq18_t cq18_add(cq18_t a, cq18_t b, uint32_t *ovf)
{
  cq18_t r;
  r.re = q18_add(a.re, b.re, ovf);
  r.im = q18_add(a.im, b.im, ovf);
  return r;
}

cq18_t cq18_sub(cq18_t a, cq18_t b, uint32_t *ovf)
{
  cq18_t r;
  r.re = q18_sub(a.re, b.re, ovf);
  r.im = q18_sub(a.im, b.im, ovf);
  return r;
}

cq18_wide_t cq18_add_wide(cq18_t a, cq18_t b)
{
  cq18_wide_t r;
  r.re = a.re + b.re; /* sign-extended operands: exact 19-bit sum (S2) */
  r.im = a.im + b.im;
  return r;
}

cq18_wide_t cq18_sub_wide(cq18_t a, cq18_t b)
{
  cq18_wide_t r;
  r.re = a.re - b.re;
  r.im = a.im - b.im;
  return r;
}

cq18_t cq18_mul_neg_j(cq18_t a, uint32_t *ovf)
{
  cq18_t r;
  r.re = a.im;
  r.im = q18_neg(a.re, ovf);
  return r;
}

cq18_t cq18_mul_pos_j(cq18_t a, uint32_t *ovf)
{
  cq18_t r;
  r.re = q18_neg(a.im, ovf);
  r.im = a.re;
  return r;
}

cq18_t cq18_round_shift(cq18_wide_t a, uint32_t sh, uint32_t *ovf)
{
  cq18_t r;
  r.re = q18_round_shift((int64_t)a.re, sh, ovf);
  r.im = q18_round_shift((int64_t)a.im, sh, ovf);
  return r;
}

cq18_t cq18_wrap(cq18_wide_t a, uint32_t *ovf)
{
  cq18_t r;
  r.re = q18_wrap((int64_t)a.re, ovf);
  r.im = q18_wrap((int64_t)a.im, ovf);
  return r;
}

cq18_t cq18_mul(cq18_t x, cq18_t w, uint32_t sh, uint32_t *ovf)
{
  cq18_t r;
  /* M2: exact 36-bit partial products from sign-extended operands */
  int64_t rr = (int64_t)x.re * (int64_t)w.re;
  int64_t ii = (int64_t)x.im * (int64_t)w.im;
  int64_t ri = (int64_t)x.re * (int64_t)w.im;
  int64_t ir = (int64_t)x.im * (int64_t)w.re;

  /* M3: exact 37-bit sums;  M4: one rounding at full width, then wrap */
  r.re = q18_round_shift(rr - ii, (uint32_t)Q18_FRAC_BITS + sh, ovf);
  r.im = q18_round_shift(ri + ir, (uint32_t)Q18_FRAC_BITS + sh, ovf);
  return r;
}

cq18_t cq18_scale_pow2(cq18_t a, int32_t s, uint32_t *ovf)
{
  cq18_t r;
  r.re = q18_scale_pow2(a.re, s, ovf);
  r.im = q18_scale_pow2(a.im, s, ovf);
  return r;
}
