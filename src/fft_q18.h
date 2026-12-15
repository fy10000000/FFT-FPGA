/*
 * fft_q18.h - 18-bit fixed-point radix-4 FFT / IFFT, 1K, 4K and 16K points
 *             (Verilog: the top-level controller that sequences the modules)
 *
 * MODULES (each maps to one Verilog module)
 *   q18          18-bit scalar wrap / round / shift          q18.h
 *   cq18         complex add, +-j, 18x18 complex multiply      cq18.h
 *   twiddle_q18  quarter-wave Q1.17 sine ROM + lookup          twiddle_q18.h
 *   agu_r4_q18   butterfly and twiddle address generator      agu_r4_q18.h
 *   bfly_r4_q18  radix-4 DIF butterfly                        bfly_r4_q18.h
 *   bfp_q18      block-floating-point magnitude and shift     bfp_q18.h
 *   bitrev_q18   bit-reversed output order                    bitrev_q18.h
 *   fft_q18      stage sequencing, forward and inverse        this file
 *
 * SIZES
 *   N = 1024, 4096 or 16384 (4^5, 4^6, 4^7). Any power of 4 from 16 to 16384
 *   is accepted. L = log2(N)/2 radix-4 stages; stages 0 .. L-2 multiply by
 *   twiddles, stage L-1 does not.
 *
 * DATA
 *   Buffers are arrays of N cq18_t (re, im each 18-bit, sign-extended in
 *   int32_t), transformed in place. Input and output are in natural order.
 *
 * FORWARD TRANSFORM - fixed scaling schedule (the Bambu-tested schedule)
 *   The schedule is the one used by bambu_fft16k_q17 and by the ors_fidelity
 *   test that compared it with the float acquisition on recorded 2-bit I&Q
 *   data (+-1, +-3) at 4K and 16K:
 *     input_shift = 12   stage 0 input is multiplied by 2^12 (exact)
 *     stage_shift = 2    rounded >> 2 in every twiddle stage, folded into the
 *                        twiddle multiply (one rounding per output)
 *     last_shift  = 0    no shift in the last (twiddle-free) stage
 *   The same per-stage rules are used at 1K.
 *   Output:  X_out[k] = 2^g * sum_n x[n] e^(-j 2 pi n k / N),
 *            g = input_shift - sum(stage_shift) - last_shift = 12 - 2(L-1):
 *            1K: g = 4 (x16)    4K: g = 2 (x4)    16K: g = 0 (x1).
 *   INPUT LIMIT: integer samples with complex magnitude |x[n]| < 8, e.g.
 *   2-bit ADC codes {-3, -1, +1, +3} on I and Q (|3+3j| = 4.24). Why: each
 *   twiddle stage forms a sum of four points (magnitude <= 4x) and divides by
 *   4, and a rotation keeps the magnitude, so stage outputs stay below
 *   8 * 2^12 = 2^15; the last stage sums four of those (< 2^17 = 18-bit
 *   limit). The limit is on the magnitude, not on each component: 7+7j
 *   (magnitude 9.9) overflows. The limit does not depend on N.
 *   For larger inputs lower input_shift by 1 per doubling of the limit
 *   (11: |x| < 16, ...), at the cost of precision.
 *
 * INVERSE TRANSFORM - block floating point (the Bambu-tested inverse)
 *   Any 18-bit input. Before each stage the block magnitude (bfp_q18.h) of
 *   the stage input picks one pre-shift s for the whole stage; the shifts are
 *   summed into an exponent e:
 *     y[n] * 2^e = sum_k X[k] e^(+j 2 pi n k / N)        (no 1/N)
 *   The caller passes the input's block magnitude (bfp_q18_block_mag, or an
 *   OR accumulated by whatever produced the input).
 *
 * OVERFLOW
 *   Every function takes "uint32_t *ovf" (or 0); it counts 18-bit wraps that
 *   changed a value. It stays 0 for inputs within the limits above.
 */
#pragma once

#include <stdint.h>
#include "cq18.h"
#include "fft_q18_dir.h"

enum fft_q18_sizes
{
  FFT_Q18_N_1K       = 1024,
  FFT_Q18_N_4K       = 4096,
  FFT_Q18_N_16K      = 16384,
  FFT_Q18_MIN_LOG2   = 4,
  FFT_Q18_MAX_LOG2   = 14,
  FFT_Q18_MAX_STAGES = 7
};

typedef enum
{
  FFT_Q18_OK        = 0,
  FFT_Q18_ERR_SIZE  = -1, /* N is not a power of 4 in 16 .. 16384 */
  FFT_Q18_ERR_ARG   = -2  /* null pointer or bad schedule */
} fft_q18_result_t;

/* Forward scaling schedule (see "FORWARD TRANSFORM" above). */
typedef struct
{
  uint32_t input_shift;                        /* left shift of the input     */
  uint32_t stage_shift[FFT_Q18_MAX_STAGES];    /* twiddle stage s, rounded >> */
  uint32_t last_shift;                         /* last stage, rounded >>      */
} fft_q18_schedule_t;

/* Transform description, filled by fft_q18_plan_init. */
typedef struct
{
  uint32_t n;                  /* points                       */
  uint32_t log2n;              /* log2(n)                      */
  uint32_t stages;             /* log2n / 2                    */
  fft_q18_schedule_t schedule; /* forward schedule             */
} fft_q18_plan_t;

/* Set up an N-point plan with the default (Bambu-tested) forward schedule.
   in : n = 1024, 4096 or 16384 (or another power of 4, 16 .. 16384)
   out: *plan; returns FFT_Q18_OK or FFT_Q18_ERR_SIZE / FFT_Q18_ERR_ARG */
fft_q18_result_t fft_q18_plan_init(fft_q18_plan_t *plan, uint32_t n);

/* The default schedule for "stages" radix-4 stages: 12, 2, 2, ..., 0. */
void fft_q18_default_schedule(fft_q18_schedule_t *schedule, uint32_t stages);

/* g such that X_out = 2^g * DFT(x) for the plan's forward schedule. */
int32_t fft_q18_forward_gain_log2(const fft_q18_plan_t *plan);

/* One radix-4 stage over the whole buffer (all N/4 butterflies).
   in : buf (N points), stage 0 .. L-1, dir,
        pre_shift  every input component is scaled by 2^-pre_shift first
                   (negative = exact left shift, positive = rounded right),
        post_shift rounded right shift of every output (folded into the
                   twiddle multiply in twiddle stages)
   out: buf updated in place; returns the block magnitude of the outputs */
uint32_t fft_q18_stage(const fft_q18_plan_t *plan, cq18_t *buf, uint32_t stage,
                       fft_q18_dir_t dir, int32_t pre_shift, uint32_t post_shift,
                       uint32_t *ovf);

/* Forward FFT, fixed schedule.
   in : buf[0..N-1] time samples, |x| < 8 with the default schedule
   out: buf[0..N-1] = 2^g * DFT, natural order (g: fft_q18_forward_gain_log2) */
fft_q18_result_t fft_q18_forward(const fft_q18_plan_t *plan, cq18_t *buf, uint32_t *ovf);

/* Forward FFT of input that is already scaled by 2^input_shift (2^12), e.g.
   the output of doppler_q18_mix with DOPPLER_Q18_SHIFT_FFT_IN. The stage-0
   left shift is skipped; everything else is fft_q18_forward. The extra 12
   bits keep the fraction that a carrier or Doppler rotation produces.
   in : buf[0..N-1] = x * 2^12, |x| < 8 (|buf| < 2^15)
   out: as fft_q18_forward (X_out = 2^g * DFT(x));
        fft_q18_forward_prescaled(buf << 12) == fft_q18_forward(buf), bit for bit */
fft_q18_result_t fft_q18_forward_prescaled(const fft_q18_plan_t *plan, cq18_t *buf, uint32_t *ovf);

/* Inverse FFT, block floating point.
   in : buf[0..N-1] spectrum (any 18-bit values), in_mag >= block magnitude
        of buf (bfp_q18_block_mag(buf, N))
   out: buf[0..N-1] = y, natural order, with y[n] * 2^(*exponent) =
        sum_k X[k] e^(+j 2 pi n k / N)  (no 1/N) */
fft_q18_result_t fft_q18_inverse_bfp(const fft_q18_plan_t *plan, cq18_t *buf, uint32_t in_mag,
                                     int32_t *exponent, uint32_t *ovf);
