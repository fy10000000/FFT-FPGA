/*
 * bitrev_q18.c - bit-reversed reordering (bitrev_q18.h).
 */
#include "bitrev_q18.h"

uint32_t bitrev_q18_index(uint32_t i, uint32_t bits)
{
  uint32_t r = 0u;
  uint32_t k;

  for (k = 0u; k < bits; k++)
  {
    r = (r << 1) | ((i >> k) & 1u);
  }
  return r;
}

void bitrev_q18_permute(cq18_t *buf, uint32_t log2n)
{
  uint32_t n = 1u << log2n;
  uint32_t i;

  for (i = 0u; i < n; i++)
  {
    uint32_t j = bitrev_q18_index(i, log2n);
    if (i < j)
    {
      cq18_t t = buf[i];
      buf[i] = buf[j];
      buf[j] = t;
    }
  }
}
