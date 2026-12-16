/*
 * gal_e1b_code.h - Galileo E1-B primary code replica (test support)
 *
 * gal_e1b_code(prn, spc, out) writes 4092 * spc samples of the E1-B code of
 * PRN 1..50 with the BOC(1,1) sub-carrier, the same samples as GetE1BCode()
 * in gnss_codes.c: within each chip the samples are -c, ..., +c, +c (the
 * last two of the spc samples are +c, the others -c; at spc = 4: -c -c +c +c),
 * c = +1 for a 1 bit, -1 for a 0 bit.
 * No CBOC weighting and no secondary code, as synth_e1b_prn() in read_ors().
 * returns 0, or -1 for a bad PRN or spc < 2.
 */
#pragma once

#include <stdint.h>

enum gal_e1b_sizes
{
  GAL_E1B_CHIPS   = 4092, /* chips per 4 ms code period */
  GAL_E1B_BYTES   = 512,  /* packed table row (4096 bits) */
  GAL_E1B_MAX_PRN = 50
};

int gal_e1b_code(uint32_t prn, uint32_t samples_per_chip, int8_t *out);
