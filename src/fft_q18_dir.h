/*
 * fft_q18_dir.h - transform direction, shared by the twiddle and butterfly
 *                 modules (Verilog: a 1-bit "inverse" control input).
 */
#pragma once

typedef enum
{
  FFT_Q18_FORWARD = 0, /* X[k] = sum x[n] e^(-j 2 pi n k / N) */
  FFT_Q18_INVERSE = 1  /* x[n] = sum X[k] e^(+j 2 pi n k / N)  (no 1/N) */
} fft_q18_dir_t;
