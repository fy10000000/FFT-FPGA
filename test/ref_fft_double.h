/*
 * ref_fft_double.h - double-precision reference FFT (test code only)
 */
#pragma once

#include <stdint.h>

/* In-place radix-2 FFT of n = 2^log2n points (re[], im[] separate arrays).
   inverse = 0: X[k] = sum x[n] e^(-j 2 pi n k / N); 1: e^(+j ...), no 1/N. */
void ref_fft_double(double *re, double *im, uint32_t log2n, uint32_t inverse);
