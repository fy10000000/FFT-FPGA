/*
 * bfp_q18.h - block floating point helpers (Verilog: OR-reduction register
 *             and a priority encoder)
 *
 * BLOCK MAGNITUDE
 *   mag = bitwise OR of |re| and |im| over a block. The OR has the same
 *   highest set bit as the true maximum, so msb(mag) = floor(log2(max)).
 *   In hardware it is accumulated while a stage writes its outputs, so it
 *   costs no extra memory pass.
 *
 * STAGE SHIFT (as arm_radix4_butterfly_inverse_bfp_q17, BFP_STAGE_MSB = 13)
 *   s = msb(mag) - 13. Pre-scaling the stage input by 2^-s brings every
 *   component below 2^14; a radix-4 stage then cannot exceed 18 bits:
 *   component sums of four stay below 2^16 and a rotated output below
 *   4 * sqrt(2) * 2^14 = 92,682 < 2^17. s < 0 scales small data up exactly,
 *   s > 0 scales large data down with rounding.
 */
#pragma once

#include <stdint.h>
#include "cq18.h"

enum bfp_q18_constants
{
  BFP_Q18_STAGE_MSB = 13
};

/* in : mag running block magnitude, v sample;  out: mag | |v.re| | |v.im| */
uint32_t bfp_q18_mag_update(uint32_t mag, cq18_t v);

/* Block magnitude of n samples (for a caller that did not accumulate it). */
uint32_t bfp_q18_block_mag(const cq18_t *buf, uint32_t n);

/* Index of the highest set bit of v (0 for v = 0 or 1). */
int32_t bfp_q18_msb_index(uint32_t v);

/* Stage pre-shift exponent s = msb(mag) - BFP_Q18_STAGE_MSB (-13 .. 4). */
int32_t bfp_q18_stage_shift(uint32_t mag);
