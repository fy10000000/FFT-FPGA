/*
 * doppler_q18.c - Doppler (carrier) wipe-off NCO and mixer. See doppler_q18.h.
 */
#include "doppler_q18.h"
#include "twiddle_q18.h"
#include "spectrum_mul_q18.h"

uint32_t doppler_q18_step(int32_t doppler_hz, uint32_t fs_hz)
{
  int64_t num = (int64_t)doppler_hz * (int64_t)4294967296LL; // f * 2^32
  int64_t fs = (int64_t)fs_hz;
  int64_t q;

  if (fs_hz == 0u)
  {
    return 0u;
  }
  // round half away from zero, so +f and -f give exactly opposite steps
  q = (num >= 0) ? (num + fs / 2) / fs : -((-num + fs / 2) / fs);
  return (uint32_t)q; // two's complement modulo 2^32
}

cq18_t doppler_q18_nco(uint32_t phase)
{
  // round the 32-bit phase to the 14-bit ROM master index (bits 13..0 used)
  uint32_t m = (phase + (1u << (DOPPLER_Q18_INDEX_SHIFT - 1))) >> DOPPLER_Q18_INDEX_SHIFT;
  return twiddle_q18_get(m, FFT_Q18_FORWARD); // (cos, -sin) = e^(-j theta)
}

uint32_t doppler_q18_mix(const cq18_t *in, cq18_t *out, uint32_t n, uint32_t phase0,
                         uint32_t step, uint32_t shift, uint32_t *ovf)
{
  uint32_t phase = phase0;
  uint32_t i;

  for (i = 0u; i < n; i++)
  {
    // the same complex multiplier as the spectrum product: one rounding
    out[i] = cq18_mul_shift(in[i], doppler_q18_nco(phase), SPECTRUM_MUL_PLAIN, shift, ovf);
    phase += step; // 32-bit accumulator, wraps modulo 2^32
  }
  return phase;
}
