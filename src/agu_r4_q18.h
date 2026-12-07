/*
 * agu_r4_q18.h - address generator for the in-place radix-4 DIF FFT
 *                (Verilog: counter + shift/mask logic, no multipliers)
 *
 * INPUTS
 *   log2n  log2 of the FFT size: 10 (1K), 12 (4K) or 14 (16K); any even value
 *          4..14 works.
 *   stage  0 .. log2n/2 - 1. Stage s works on groups of N1 = N / 4^s points.
 *   b      butterfly counter 0 .. N/4 - 1 within the stage.
 *
 * OUTPUTS (agu_r4_q18_addr_t)
 *   idx[0..3]  data addresses i0, i0 + N1/4, i0 + N1/2, i0 + 3N1/4 with
 *              j = b mod (N1/4), group g = b / (N1/4), i0 = g*N1 + j
 *   tw[0..2]   master twiddle indices (twiddle_q18.h) for W^k, W^2k, W^3k with
 *              k = j * 4^s (in N-point units), tw[r-1] = r * k * (16384 / N)
 *
 * The butterflies of one stage are independent, so any visiting order gives
 * the same result; b-order visits j fastest (CMSIS visits groups fastest).
 */
#pragma once

#include <stdint.h>

typedef struct
{
  uint32_t idx[4];
  uint32_t tw[3];
} agu_r4_q18_addr_t;

void agu_r4_q18(uint32_t log2n, uint32_t stage, uint32_t b, agu_r4_q18_addr_t *addr);
