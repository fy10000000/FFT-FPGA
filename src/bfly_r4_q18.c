/*
 * bfly_r4_q18.c - radix-4 DIF butterfly. See bfly_r4_q18.h for the datapath.
 */
#include "bfly_r4_q18.h"

void bfly_r4_q18(const cq18_t x[4], const cq18_t w[3], fft_q18_dir_t dir,
                 uint32_t sh, uint32_t twiddle_stage, cq18_t y[4], uint32_t *ovf)
{
  /* level 1: four 18-bit complex adders */
  cq18_t p = cq18_add(x[0], x[2], ovf); /* a + c */
  cq18_t q = cq18_sub(x[0], x[2], ovf); /* a - c */
  cq18_t u = cq18_add(x[1], x[3], ovf); /* b + d */
  cq18_t v = cq18_sub(x[1], x[3], ovf); /* b - d */

  /* forward: z1 = q - j v, z3 = q + j v;  inverse: the signs of j swap */
  cq18_t jv1 = (dir == FFT_Q18_FORWARD) ? cq18_mul_neg_j(v, ovf) : cq18_mul_pos_j(v, ovf);
  cq18_t jv3 = (dir == FFT_Q18_FORWARD) ? cq18_mul_pos_j(v, ovf) : cq18_mul_neg_j(v, ovf);

  /* level 2: exact 19-bit sums */
  cq18_wide_t z0 = cq18_add_wide(p, u);
  cq18_wide_t z2 = cq18_sub_wide(p, u);
  cq18_wide_t z1 = cq18_add_wide(q, jv1);
  cq18_wide_t z3 = cq18_add_wide(q, jv3);

  y[0] = cq18_round_shift(z0, sh, ovf);

  if (twiddle_stage != 0u)
  {
    /* 18-bit multiplier inputs; the stage shift is folded into the product */
    y[1] = cq18_mul(cq18_wrap(z2, ovf), w[1], sh, ovf);
    y[2] = cq18_mul(cq18_wrap(z1, ovf), w[0], sh, ovf);
    y[3] = cq18_mul(cq18_wrap(z3, ovf), w[2], sh, ovf);
  }
  else
  {
    y[1] = cq18_round_shift(z2, sh, ovf);
    y[2] = cq18_round_shift(z1, sh, ovf);
    y[3] = cq18_round_shift(z3, sh, ovf);
  }
}
