/*
 * noncoh_q18.c - non-coherent integration accumulator. See noncoh_q18.h.
 */
#include "noncoh_q18.h"

uint64_t noncoh_q18_power(cq18_t y)
{
  int64_t re = (int64_t)y.re, im = (int64_t)y.im;
  return (uint64_t)(re * re) + (uint64_t)(im * im);
}

uint64_t noncoh_q18_rshift(uint64_t v, uint32_t k)
{
  if (k == 0u)
  {
    return v;
  }
  if (k >= 63u)
  {
    return 0u;
  }
  return (v + ((uint64_t)1u << (k - 1u))) >> k;
}

int32_t noncoh_q18_align(int32_t acc_exp, int32_t pow_exp, int first,
                         uint32_t *acc_shift, uint32_t *pow_shift)
{
  int32_t new_exp;

  if (first)
  {
    *acc_shift = 0u;
    *pow_shift = 0u;
    return pow_exp;
  }
  new_exp = (acc_exp > pow_exp) ? acc_exp : pow_exp;
  *acc_shift = (uint32_t)(new_exp - acc_exp);
  *pow_shift = (uint32_t)(new_exp - pow_exp);
  return new_exp;
}

uint64_t noncoh_q18_add(uint64_t acc, uint32_t acc_shift, cq18_t y, uint32_t pow_shift, int first)
{
  uint64_t p = noncoh_q18_rshift(noncoh_q18_power(y), pow_shift);
  return first ? p : noncoh_q18_rshift(acc, acc_shift) + p;
}

int32_t noncoh_q18_accumulate(uint64_t *acc, uint32_t n, int32_t acc_exp, int first,
                              const cq18_t *y, int32_t y_exp)
{
  uint32_t acc_shift, pow_shift, m;
  int32_t new_exp = noncoh_q18_align(acc_exp, 2 * y_exp, first, &acc_shift, &pow_shift);

  for (m = 0u; m < n; m++)
  {
    acc[m] = noncoh_q18_add(acc[m], acc_shift, y[m], pow_shift, first);
  }
  return new_exp;
}
