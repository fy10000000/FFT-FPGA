/*
 * bfp_q18.c - block floating point helpers (bfp_q18.h).
 */
#include "bfp_q18.h"

uint32_t bfp_q18_mag_update(uint32_t mag, cq18_t v)
{
  return mag | q18_abs(v.re) | q18_abs(v.im);
}

uint32_t bfp_q18_block_mag(const cq18_t *buf, uint32_t n)
{
  uint32_t mag = 0u;
  uint32_t i;

  for (i = 0u; i < n; i++)
  {
    mag = bfp_q18_mag_update(mag, buf[i]);
  }
  return mag;
}

int32_t bfp_q18_msb_index(uint32_t v)
{
  int32_t n = 0;

  v >>= 1;
  while (v != 0u)
  {
    v >>= 1;
    n++;
  }
  return n;
}

int32_t bfp_q18_stage_shift(uint32_t mag)
{
  return bfp_q18_msb_index(mag) - (int32_t)BFP_Q18_STAGE_MSB;
}
