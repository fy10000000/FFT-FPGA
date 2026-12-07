/*
 * ref_fft_double.c - double-precision iterative radix-2 FFT (test reference).
 */
#include <math.h>
#include "ref_fft_double.h"

static const double ref_pi = 3.14159265358979323846;

void ref_fft_double(double *re, double *im, uint32_t log2n, uint32_t inverse)
{
  uint32_t n = 1u << log2n;
  uint32_t i, j, k, len;
  double sign = inverse ? 1.0 : -1.0;

  /* bit-reversal permutation */
  for (i = 0u; i < n; i++)
  {
    uint32_t r = 0u;
    for (k = 0u; k < log2n; k++)
    {
      r = (r << 1) | ((i >> k) & 1u);
    }
    if (i < r)
    {
      double t = re[i]; re[i] = re[r]; re[r] = t;
      t = im[i]; im[i] = im[r]; im[r] = t;
    }
  }

  for (len = 2u; len <= n; len <<= 1)
  {
    uint32_t half = len / 2u;
    for (j = 0u; j < half; j++)
    {
      double a = sign * 2.0 * ref_pi * (double)j / (double)len;
      double wr = cos(a), wi = sin(a);
      for (i = j; i < n; i += len)
      {
        uint32_t m = i + half;
        double tr = re[m] * wr - im[m] * wi;
        double ti = re[m] * wi + im[m] * wr;
        re[m] = re[i] - tr; im[m] = im[i] - ti;
        re[i] += tr;        im[i] += ti;
      }
    }
  }
}
