/*
 * bfly_r4_q18.h - radix-4 decimation-in-frequency butterfly
 *                 (Verilog: one combinational/pipelined butterfly module)
 *
 * INPUTS
 *   x[0..3]  the four complex points a, b, c, d = buf[i0], buf[i0 + N1/4],
 *            buf[i0 + N1/2], buf[i0 + 3N1/4] of a group of N1 points, already
 *            pre-scaled (see fft_q18_stage in fft_q18.h). 18-bit each.
 *   w[0..2]  Q1.17 twiddles W^k, W^2k, W^3k (from twiddle_q18_get, already
 *            conjugated for the inverse). Ignored when twiddle_stage = 0.
 *   dir      FFT_Q18_FORWARD or FFT_Q18_INVERSE: selects the sign of j.
 *   sh       rounded right shift applied to every output (0 = none).
 *   twiddle_stage  1 for every stage but the last, 0 for the last stage.
 *   ovf      overflow counter or 0 (see q18.h).
 *
 * OUTPUTS (written in this memory order, as CMSIS arm_radix4_butterfly_q31
 *          does, so that the final reordering is a plain binary bit reversal)
 *   y[0] -> i0 :  z0 = a + b + c + d
 *   y[1] -> i1 :  z2 * W^2k,  z2 = (a + c) - (b + d)
 *   y[2] -> i2 :  z1 * W^k,   z1 = (a - c) -/+ j(b - d)   (- forward, + inverse)
 *   y[3] -> i3 :  z3 * W^3k,  z3 = (a - c) +/- j(b - d)   (+ forward, - inverse)
 *   Last stage: no twiddle multiply, y = (z0, z2, z1, z3) each rounded by sh.
 *
 * DATAPATH AND WIDTHS (bit-exact with bambu_fft16k_q17/arm_cfft_radix4_q17.c)
 *   level 1  p = a + c, q = a - c, u = b + d, v = b - d        18-bit adders
 *            (19-bit exact sums wrapped to 18 bits; in range by the input
 *            limit, so the wrap never changes a value)
 *            jv = -j*v or +j*v: swap re/im, negate one             (no logic
 *            beyond a negation)
 *   level 2  z0 = p + u                 19 bits, rounded >>> sh, wrapped to 18
 *            z2 = p - u, z1 = q + jv, z3 = q - jv
 *              twiddle stage: wrapped to 18 bits, then cq18_mul(z, W, sh):
 *              18x18 products, one rounding by 17 + sh (cq18.h M1-M4)
 *              last stage:    19 bits, rounded >>> sh, wrapped to 18
 */
#pragma once

#include <stdint.h>
#include "cq18.h"
#include "fft_q18_dir.h"

void bfly_r4_q18(const cq18_t x[4], const cq18_t w[3], fft_q18_dir_t dir,
                 uint32_t sh, uint32_t twiddle_stage, cq18_t y[4], uint32_t *ovf);
