/*
 * bitrev_q18.h - output reordering (Verilog: address wiring)
 *
 * Because the butterfly stores z2 at i1 and z1 at i2 (bfly_r4_q18.h), the
 * radix-4 DIF output ends up in plain binary bit-reversed order, as in CMSIS.
 * In hardware no reorder pass is needed: read the result memory with the
 * address bits reversed.
 */
#pragma once

#include <stdint.h>
#include "cq18.h"

/* in : i index, bits number of address bits (log2 N)
   out: i with its low "bits" bits reversed */
uint32_t bitrev_q18_index(uint32_t i, uint32_t bits);

/* In-place permutation buf[i] <-> buf[bitrev(i)] for N = 2^log2n points.
   in/out: buf, N complex samples */
void bitrev_q18_permute(cq18_t *buf, uint32_t log2n);
