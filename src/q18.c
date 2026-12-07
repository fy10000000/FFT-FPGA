/*
 * q18.c - 18-bit scalar arithmetic. See q18.h for the sign-extension rules.
 */
#include "q18.h"

q18_t q18_wrap(int64_t v, uint32_t *ovf)
{
  // keep the low 18 bits as an unsigned number 0 .. 2^18-1 ... 
  uint64_t low = (uint64_t)v & 0x3FFFFu;
  // ... then sign-extend from bit 17 (subtract 2^18 when bit 17 is set) 
  int64_t r = (int64_t)low - ((low & 0x20000u) ? (int64_t)0x40000 : (int64_t)0);

  if (ovf != 0 && r != v)
  {
    (*ovf)++;
  }
  return (q18_t)r;
}

int64_t q18_asr(int64_t v, uint32_t sh)
{
  if (v >= 0)
  {
    return v >> sh;
  }
  // For v < 0, ~v = -v - 1 >= 0, and floor(v / 2^sh) = ~(~v >> sh). 
  return ~((~v) >> sh);
}

q18_t q18_round_shift(int64_t v, uint32_t sh, uint32_t *ovf)
{
  if (sh == 0u)
  {
    return q18_wrap(v, ovf);
  }
  return q18_wrap(q18_asr(v + ((int64_t)1 << (sh - 1u)), sh), ovf);
}

q18_t q18_scale_pow2(q18_t v, int32_t s, uint32_t *ovf)
{
  if (s > 0)
  {
    return q18_round_shift((int64_t)v, (uint32_t)s, ovf);
  }
  // exact left shift by -s (multiply, so no reliance on shifting negatives) 
  return q18_wrap((int64_t)v * ((int64_t)1 << (uint32_t)(-s)), ovf);
}

q18_t q18_add(q18_t a, q18_t b, uint32_t *ovf)
{
  return q18_wrap((int64_t)a + (int64_t)b, ovf);
}

q18_t q18_sub(q18_t a, q18_t b, uint32_t *ovf)
{
  return q18_wrap((int64_t)a - (int64_t)b, ovf);
}

q18_t q18_neg(q18_t a, uint32_t *ovf)
{
  return q18_wrap(-(int64_t)a, ovf);
}

uint32_t q18_abs(q18_t a)
{
  return (a < 0) ? (uint32_t)(-(int64_t)a) : (uint32_t)a;
}
