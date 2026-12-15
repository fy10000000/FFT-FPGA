/*
 * noncoh_q18.h - non-coherent integration: sums |corr|^2 over several
 *                epochs (1 ms code periods) into a block-floating-point
 *                power accumulator
 *
 * WHY
 *   One 1 ms correlation is too weak below about 45 dB-Hz. Adding the
 *   squared magnitudes of K epochs (non-coherently) raises the detection
 *   margin without needing the carrier phase to stay aligned, and a
 *   navigation data bit flip between epochs does not cancel the sum.
 *
 * WHAT IT COMPUTES
 *   Each epoch's correlation y[m] comes out of fft_q18_inverse_bfp with its
 *   own exponent: corr[m] = y[m] * 2^y_exp / N, where y_exp = e + s - 2g
 *   (inverse exponent, spectrum-multiply shift, forward gain). The
 *   accumulator holds
 *     P[m] = acc[m] * 2^acc_exp  ~=  sum over epochs of |y[m]|^2 * 2^(2 y_exp)
 *   (the common factor 1/N^2 is left out). For each new epoch:
 *     pow_exp   = 2 * y_exp
 *     new_exp   = first ? pow_exp : max(acc_exp, pow_exp)
 *     acc[m]    = first ? p[m] : rshift(acc[m], new_exp - acc_exp)
 *                               + rshift(p[m],  new_exp - pow_exp)
 *     p[m]      = y.re^2 + y.im^2          (exact, < 2^35)
 *     rshift(v, k) = (v + 2^(k-1)) >> k    (unsigned round-half-up; k = 0: v)
 *   Only the term with the smaller exponent is shifted, so the larger one is
 *   kept exactly. Successive epochs normally differ by 0..2 in y_exp.
 *
 * HARDWARE (Verilog) STRUCTURE
 *   One read-modify-write pass over an accumulator RAM per epoch, fed by the
 *   inverse-FFT output stream:
 *     - two 18x18 squarers and an adder (p = re^2 + im^2, 36 bits),
 *     - two barrel right shifters with rounding (acc and p),
 *     - one adder, and a small exponent register / comparator
 *       (noncoh_q18_align) evaluated once per epoch.
 *   Width: p < 2^35, so K epochs need 35 + ceil(log2 K) + 1 bits (38 bits for
 *   K = 4; the +1 covers rounding). The C model uses uint64_t.
 *
 * INPUTS AND OUTPUTS
 *   acc[n]    accumulator (overwritten when first != 0)
 *   acc_exp   its exponent (ignored when first != 0)
 *   y[n]      this epoch's correlation (fft_q18_inverse_bfp output)
 *   y_exp     e + s - 2g for this epoch
 *   returns   the new accumulator exponent
 *   Peak search: the largest acc[m] (all values of one search share
 *   acc_exp, so no exponent is needed to compare lags within a hypothesis;
 *   compare hypotheses with acc[m] * 2^acc_exp).
 */
#pragma once

#include <stdint.h>
#include "cq18.h"

/* |y|^2 = y.re^2 + y.im^2, exact (< 2^35 for 18-bit y). */
uint64_t noncoh_q18_power(cq18_t y);

/* Unsigned round-half-up right shift: (v + 2^(k-1)) >> k, k = 0 returns v,
   k >= 63 returns 0 (only reachable for exponent gaps no real data has). */
uint64_t noncoh_q18_rshift(uint64_t v, uint32_t k);

/* Exponent alignment for one epoch (once per epoch, not per sample).
   in : acc_exp, pow_exp = 2 * y_exp, first (1 for the first epoch)
   out: *acc_shift, *pow_shift (right shifts for acc and p);
        returns the new accumulator exponent */
int32_t noncoh_q18_align(int32_t acc_exp, int32_t pow_exp, int first,
                         uint32_t *acc_shift, uint32_t *pow_shift);

/* One accumulator element: rshift(acc, acc_shift) + rshift(|y|^2, pow_shift).
   With first != 0 the old acc is ignored (acc_shift is 0 then). */
uint64_t noncoh_q18_add(uint64_t acc, uint32_t acc_shift, cq18_t y, uint32_t pow_shift, int first);

/* Add one epoch to the accumulator (see the top of this file).
   returns the new acc_exp */
int32_t noncoh_q18_accumulate(uint64_t *acc, uint32_t n, int32_t acc_exp, int first,
                              const cq18_t *y, int32_t y_exp);
