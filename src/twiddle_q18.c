/*
 * twiddle_q18.c - twiddle lookup from the quarter-wave ROM (twiddle_q18.h).
 * The ROM contents are in twiddle_q18_rom_table.c (generated).
 */
#include "twiddle_q18.h"

q18_t twiddle_q18_sin(uint32_t m)
{
  uint32_t idx = m & (uint32_t)(TWIDDLE_Q18_MASTER_N - 1);
  uint32_t quadrant = idx >> (TWIDDLE_Q18_MASTER_LOG2 - 2);
  uint32_t r = idx & (uint32_t)(TWIDDLE_Q18_QUARTER - 1);
  uint32_t addr = (quadrant & 1u) ? (uint32_t)TWIDDLE_Q18_QUARTER - r : r;
  q18_t mag = twiddle_q18_sine_rom[addr];

  return (quadrant & 2u) ? -mag : mag;
}

cq18_t twiddle_q18_get(uint32_t m, fft_q18_dir_t dir)
{
  cq18_t w;
  q18_t s = twiddle_q18_sin(m);

  w.re = twiddle_q18_sin(m + (uint32_t)TWIDDLE_Q18_QUARTER); /* cos */
  w.im = (dir == FFT_Q18_FORWARD) ? -s : s;
  return w;
}
