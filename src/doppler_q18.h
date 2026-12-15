/*
 * doppler_q18.h - Doppler (carrier) wipe-off: multiply a cq18_t array by a
 *                 numerically controlled oscillator (NCO), for searching
 *                 several Doppler hypotheses during acquisition
 *
 * WHAT IT COMPUTES
 *   out[i] = round( in[i] * W_i / 2^shift )
 *   W_i     = Q1.17 NCO value ~= 2^17 * e^(-j 2 pi phase_i / 2^32)
 *   phase_i = phase0 + i * step  (mod 2^32)
 *   With shift = 17 the output has the input's scale; with shift = 5 it is
 *   2^12 larger (see OUTPUT SCALE).
 *   The rotation is e^(-j theta): a signal with carrier offset +f_d Hz,
 *   x[i] = s[i] e^(+j 2 pi f_d i / Fs), comes out as s[i] when
 *   step = doppler_q18_step(f_d, Fs). To test hypothesis f_h, mix with
 *   doppler_q18_step(f_h, Fs); a residual f_d - f_h remains.
 *
 * ACQUISITION USE (one Doppler hypothesis f_h, 1 ms of signal, N = 4096)
 *   B = FFT(replica)                                   once, all hypotheses
 *   for each f_h:
 *     doppler_q18_mix(sig, a, N, 0, doppler_q18_step(f_h, Fs),
 *                     DOPPLER_Q18_SHIFT_FFT_IN, &ovf)
 *     fft_q18_forward_prescaled(&plan, a, &ovf)
 *     mag = cq18_spectrum_mul(a, B, N, SPECTRUM_MUL_CONJ_B, p, &s, &ovf)
 *     fft_q18_inverse_bfp(&plan, p, mag, &e, &ovf)
 *     peak of |p[m]| * 2^(e + s - 2g)  -> compare across hypotheses
 *   The hypothesis with the largest peak gives the Doppler; its peak lag
 *   gives the code phase. With 1 ms coherent integration the correlation
 *   falls as |sinc(f_res * 1 ms)| for a residual f_res, so a 500 Hz grid
 *   loses at most 0.9 dB (residual <= 250 Hz).
 *
 * HARDWARE (Verilog) STRUCTURE
 *   - 32-bit phase accumulator: phase <= phase + step every sample. Load
 *     phase0 at the start of a block; the function returns the phase after
 *     the last sample so a later block can continue without a jump.
 *   - Phase to ROM index: m = (phase + 2^17) >> 18 (round to 14 bits; bits
 *     13..0 are used, so 16384 wraps to 0). Worst-case phase error
 *     pi / 16384 rad.
 *   - The NCO value is twiddle_q18_get(m, FFT_Q18_FORWARD) = (cos, -sin) of
 *     2 pi m / 16384 in Q1.17: the same quarter-wave ROM as the FFT (a second
 *     read port, or a time-shared one).
 *   - One complex multiplier (4 DSP blocks), the same operation as
 *     cq18_mul_shift(in, w, SPECTRUM_MUL_PLAIN, shift): exact 36-bit
 *     products, exact 37-bit sums, one round-half-up shift, wrap to 18 bits
 *     (rules M1-M4 of cq18.h).
 *
 * OUTPUT SCALE (shift)
 *   DOPPLER_Q18_SHIFT_UNITY  = 17: out = in * w, same scale as the input.
 *     Small integer inputs (2-bit +-1/+-3) are then rounded back to
 *     integers, which adds a large quantisation error; use only for data
 *     that already has fraction bits.
 *   DOPPLER_Q18_SHIFT_FFT_IN = 5: out = in * w * 2^12, i.e. the value
 *     fft_q18_forward would see after its 2^12 input shift; feed it to
 *     fft_q18_forward_prescaled. The rotation then keeps 12 fraction bits.
 *     At zero Doppler (step = 0, phase0 = 0) the result is bit-identical to
 *     fft_q18_forward of the unmixed input (W^0 = 131071 rounds away for
 *     |x| < 16).
 *   Input limit for SHIFT_FFT_IN: the FFT input limit |x| < 8 (integer
 *   samples). |w| <= 1 + 2^-17 because the ROM values are rounded, so
 *   |out| <= |x| * 2^12 * (1 + 2^-17) + 0.71, which stays below 2^15 for
 *   every integer x with |x| < 8 (largest: 6+5j, |x| = 7.81).
 *
 * INPUTS AND OUTPUTS
 *   in, out  n cq18_t values; out may be the same array as in
 *   phase0   phase of sample 0, 2^32 = one cycle
 *   step     phase increment per sample (doppler_q18_step)
 *   shift    output right shift, 0..37 (normally one of the enum values)
 *   ovf      counts 18-bit wraps (0 within the limits above), or 0
 *   returns  phase0 + n * step (mod 2^32)
 */
#pragma once

#include <stdint.h>
#include "cq18.h"

enum doppler_q18_consts
{
  DOPPLER_Q18_PHASE_BITS   = 32, /* phase accumulator width            */
  DOPPLER_Q18_INDEX_BITS   = 14, /* ROM master index width (16384)     */
  DOPPLER_Q18_INDEX_SHIFT  = 18, /* PHASE_BITS - INDEX_BITS            */
  DOPPLER_Q18_SHIFT_UNITY  = 17, /* out = in * w                       */
  DOPPLER_Q18_SHIFT_FFT_IN = 5   /* out = in * w * 2^12 (17 - 12)      */
};

/* Phase step for a frequency offset.
   in : doppler_hz (may be negative), fs_hz > 0, |doppler_hz| < fs_hz / 2
   out: round(doppler_hz * 2^32 / fs_hz) as a two's-complement 32-bit value
        (e.g. 1000 Hz at 4.096 MHz -> 1048576; -1000 Hz -> 2^32 - 1048576).
   This is a host-side (CPU) calculation; the FPGA only receives "step". */
uint32_t doppler_q18_step(int32_t doppler_hz, uint32_t fs_hz);

/* NCO value for one phase: e^(-j 2 pi phase / 2^32) in Q1.17, phase rounded
   to 14 bits. */
cq18_t doppler_q18_nco(uint32_t phase);

/* Doppler wipe-off of an array (see the top of this file).
   returns the phase after the last sample, phase0 + n * step (mod 2^32) */
uint32_t doppler_q18_mix(const cq18_t *in, cq18_t *out, uint32_t n, uint32_t phase0,
                         uint32_t step, uint32_t shift, uint32_t *ovf);
