/*
 * spectrum_mul_q18.c - point-by-point spectrum product (spectrum_mul_q18.h).
 */
#include "spectrum_mul_q18.h"
#include "bfp_q18.h"

uint32_t spectrum_mul_q18_bits(uint32_t v)
{
  uint32_t n = 0u;

  while (v != 0u)
  {
    v >>= 1;
    n++;
  }
  return n;
}

uint32_t spectrum_mul_q18_shift(uint32_t mag_a, uint32_t mag_b)
{
  int32_t s = (int32_t)spectrum_mul_q18_bits(mag_a) + (int32_t)spectrum_mul_q18_bits(mag_b) + 2 -
              (int32_t)Q18_FRAC_BITS;

  return (s > 0) ? (uint32_t)s : 0u;
}

cq18_t cq18_mul_shift(cq18_t a, cq18_t b, spectrum_mul_mode_t mode, uint32_t shift,
                      uint32_t *ovf)
{
  cq18_t r;
  // exact 36-bit products of sign-extended operands (M2)
  int64_t rr = (int64_t)a.re * (int64_t)b.re;
  int64_t ii = (int64_t)a.im * (int64_t)b.im;
  int64_t ir = (int64_t)a.im * (int64_t)b.re;
  int64_t ri = (int64_t)a.re * (int64_t)b.im;

  // exact 37-bit sums (M3), one rounding at full width, then wrap (M4)
  if (mode == SPECTRUM_MUL_CONJ_B)
  {
    r.re = q18_round_shift(rr + ii, shift, ovf);
    r.im = q18_round_shift(ir - ri, shift, ovf);
  }
  else
  {
    r.re = q18_round_shift(rr - ii, shift, ovf);
    r.im = q18_round_shift(ir + ri, shift, ovf);
  }
  return r;
}

uint32_t cq18_spectrum_mul(const cq18_t *a, const cq18_t *b, uint32_t n,
                           spectrum_mul_mode_t mode, cq18_t *out, uint32_t *shift,
                           uint32_t *ovf)
{
  uint32_t s = spectrum_mul_q18_shift(bfp_q18_block_mag(a, n), bfp_q18_block_mag(b, n));
  uint32_t mag = 0u;
  uint32_t k;

  for (k = 0u; k < n; k++)
  {
    cq18_t p = cq18_mul_shift(a[k], b[k], mode, s, ovf);
    out[k] = p;
    mag = bfp_q18_mag_update(mag, p);
  }
  if (shift != 0)
  {
    *shift = s;
  }
  return mag;
}
