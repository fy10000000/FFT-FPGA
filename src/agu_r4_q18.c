/*
 * agu_r4_q18.c - radix-4 address generator (agu_r4_q18.h).
 */
#include "agu_r4_q18.h"
#include "twiddle_q18.h"

void agu_r4_q18(uint32_t log2n, uint32_t stage, uint32_t b, agu_r4_q18_addr_t *addr)
{
  uint32_t n1_log2 = log2n - 2u * stage; /* group size N1 = 2^n1_log2 */
  uint32_t n2_log2 = n1_log2 - 2u;       /* quarter group N1/4        */
  uint32_t j = b & ((1u << n2_log2) - 1u);
  uint32_t g = b >> n2_log2;
  uint32_t i0 = (g << n1_log2) + j;
  uint32_t k = j << (2u * stage);                                      /* N-point units */
  uint32_t m = k << ((uint32_t)TWIDDLE_Q18_MASTER_LOG2 - log2n);       /* master units  */

  addr->idx[0] = i0;
  addr->idx[1] = i0 + (1u << n2_log2);
  addr->idx[2] = i0 + (2u << n2_log2);
  addr->idx[3] = i0 + (3u << n2_log2);
  addr->tw[0] = m;
  addr->tw[1] = 2u * m;
  addr->tw[2] = 3u * m;
}
