/*
 * gps_ca_code.h - GPS L1 C/A (Gold) code generator, adapted from getCode() in
 *                 CMSIS-DSP-main-mod/Source/TransformFunctions/gnss_codes.c
 *
 * Changes from getCode(): fixed-size arrays instead of malloc, one full code
 * period (1023 chips) only, int8_t output, no macros. Same G1/G2 taps, same
 * G2 phase-selector table, same chip values: 0 -> -1, 1 -> +1.
 */
#pragma once

#include <stdint.h>

enum gps_ca_constants
{
  GPS_CA_CHIPS   = 1023,
  GPS_CA_MAX_PRN = 37
};

/* in : prn 1 .. 37, samples_per_chip >= 1
   out: out[0 .. 1023 * samples_per_chip - 1] = +-1, each chip repeated
        samples_per_chip times
   returns 0, or -1 for a PRN out of range */
int gps_ca_code(uint32_t prn, uint32_t samples_per_chip, int8_t *out);
