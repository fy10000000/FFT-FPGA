/*
 * main.c - four-tone test of the 18-bit radix-4 FFT library (fft_q18.h)
 *
 * Test vector: as the DO_Q15_RADIX4 case in CMSIS.cpp main():
 *   Fs = 500 Hz (T = 1/500 s), tones F1..F4 = 50, 80, 155, 230 Hz,
 *   signalf(t) = 0.5 sin(2 pi F1 t) + 0.5 sin(2 pi F2 t)
 *              + 0.5 sin(2 pi F3 t) + 0.5 sin(2 pi F4 t),
 *   real part only (imaginary part 0), N = 1024, 4096, 16384.
 * CMSIS feeds signalf as a Q15 fraction (clipping above 1.0). This library's
 * forward transform takes integer samples with |x| < 8 (fft_q18.h), so two
 * integer versions of the same signal are used:
 *   "2-bit ADC"   x = 2-bit quantizer of signalf: levels -3, -1, +1, +3
 *                 (thresholds 0 and +-0.7, about one standard deviation) -
 *                 the GNSS front-end format the schedule was tested with;
 *   "3-bit range" x = round(3.5 * signalf), integers -7 .. +7 (|x| <= 7, the
 *                 largest real input within the limit).
 *
 * For each size and vector:
 *   forward  fixed schedule; compared with a double FFT of the same integer
 *            input times 2^g: the four largest spectral peaks and the SNR;
 *   inverse  block floating point on the forward output; x is recovered as
 *            y * 2^e / (N * 2^g) and must round back to the input exactly.
 *
 * Usage:  fft_q18_r4                 run all tests (exit code 0 = all passed)
 *         fft_q18_r4 dump N          print |X| for bins 0 .. N/2-1 of the
 *                                    3-bit-range vector, in the CMSIS
 *                                    "rad4_q15[i] , freq , mag" format
 *         fft_q18_r4 corner [file]   run the complex-q18 corner cases
 *                                    (corner_q18.h) and, if a file is
 *                                    given, write them as a Verilog vector
 *                                    file (exit code 0 = all passed)
 *         fft_q18_r4 gps [prn] [chips] [cn0] [4096|pad]
 *                                    GPS C/A correlation through
 *                                    FFT -> cq18_spectrum_mul -> IFFT
 *                                    (gps_corr_test.h); defaults PRN 1,
 *                                    signal delayed 500 chips, no noise,
 *                                    4.096 MHz; "pad" = 4 samples/chip
 *                                    zero padded 4092 -> 4096 (as
 *                                    read_ors(); code phase comes out one
 *                                    chip late from ~500 chips upward);
 *                                    cn0 in dB-Hz adds noise (0 = none)
 *         fft_q18_r4 doppler [prn] [chips] [hz] [cn0] [epochs]
 *                                    Doppler search with doppler_q18_mix:
 *                                    21 hypotheses -5..+5 kHz, step 500 Hz;
 *                                    defaults PRN 1, 500 chips, +3200 Hz,
 *                                    no noise, 4 epochs (1 ms each) summed
 *                                    non-coherently (noncoh_q18)
 *         fft_q18_r4 ors_gps         GPS acquisition of the embedded real
 *                                    recording G_2025_09_03_23_04_22.ors,
 *                                    compared with read_ors() (11 PRNs)
 *         fft_q18_r4 ors_gal         Galileo E1-B acquisition of the same
 *                                    recording, compared with read_ors()
 *                                    (10 PRNs, 16K FFT)
 *
 * The default run also includes the GPS test (PRN 1, 500 chips, 4.096 MHz)
 * and the Doppler search (PRN 1, 500 chips, +3200 Hz, 4 epochs) without
 * noise and at 40 dB-Hz, and the real-recording GPS and Galileo tests.
 * If you wish to dump FFT to screen: dump 1024 | 4096 | 16384
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "fft_q18.h"
#include "bfp_q18.h"
#include "ref_fft_double.h"
#include "corner_q18.h"
#include "gps_corr_test.h"

static const double test_pi = 3.14159265358979323846;
static const double test_fs = 500.0;                  /* sample rate, Hz  */
static const double test_tone_hz[4] = { 50.0, 80.0, 155.0, 230.0 };
static const double adc2_threshold = 0.7;            /* 2-bit quantizer */
static const double snr_min_db = 40.0;               /* pass threshold  */

typedef enum
{
  VEC_ADC2 = 0,
  VEC_RANGE3 = 1
} vector_t;

typedef enum
{
  NUM_TONES = 4,
} num_tones_t;

static const char *const vector_name[2] = { "four-tone, 2-bit ADC (+-1, +-3)",
                                            "four-tone, 3-bit range (-7..+7)" };

static cq18_t buf[FFT_Q18_N_16K];
static int32_t x_in[FFT_Q18_N_16K];
static double ref_re[FFT_Q18_N_16K];
static double ref_im[FFT_Q18_N_16K];

/* the CMSIS test signal */
static double signalf(double t)
{
  double s = 0.0;
  int i;
  for (i = 0; i < NUM_TONES; i++)
  {
    s += 0.5 * sin(2.0 * test_pi * test_tone_hz[i] * t);
  }
  return s;
}

static int32_t quantize(double s, vector_t vec)
{
  if (vec == VEC_ADC2)
  {
    if (s >= 0.0)
    {
      return (s > adc2_threshold) ? 3 : 1;
    }
    return (s < -adc2_threshold) ? -3 : -1;
  }
  return (int32_t)floor(3.5 * s + 0.5);
}

static void make_input(uint32_t n, vector_t vec)
{
  uint32_t i;
  for (i = 0u; i < n; i++)
  {
    x_in[i] = quantize(signalf((double)i / test_fs), vec);
    buf[i] = cq18_make(x_in[i], 0, 0);
  }
}

static double mag(double re, double im)
{
  return sqrt(re * re + im * im);
}

/* indices of the four largest local maxima of |X| in bins 1 .. n/2-1 */
static void find_peaks(uint32_t n, uint32_t peaks[4])
{
  double best[NUM_TONES] = { -1.0, -1.0, -1.0, -1.0 };
  uint32_t k;
  int p, q;

  for (p = 0; p < NUM_TONES; p++)
  {
    peaks[p] = 0u;
  }
  for (k = 1u; k + 1u < n / 2u; k++)
  {
    double m0 = mag(buf[k - 1u].re, buf[k - 1u].im);
    double m1 = mag(buf[k].re, buf[k].im);
    double m2 = mag(buf[k + 1u].re, buf[k + 1u].im);
    if (m1 > m0 && m1 >= m2)
    {
      for (p = 0; p < NUM_TONES; p++)
      {
        if (m1 > best[p])
        {
          for (q = 3; q > p; q--)
          {
            best[q] = best[q - 1];
            peaks[q] = peaks[q - 1];
          }
          best[p] = m1;
          peaks[p] = k;
          break;
        }
      }
    }
  }
  /* list in frequency order */
  for (p = 0; p < NUM_TONES; p++)
  {
    for (q = p + 1; q < 4; q++)
    {
      if (peaks[q] < peaks[p])
      {
        uint32_t t = peaks[p];
        peaks[p] = peaks[q];
        peaks[q] = t;
      }
    }
  }
}

/* Runs one size / vector. Returns 1 if every check passed. */
static int run_case(uint32_t n, vector_t vec, int verbose)
{
  fft_q18_plan_t plan;
  uint32_t ovf_fwd = 0u, ovf_inv = 0u;
  uint32_t i, peaks[4];
  int32_t g, e = 0;
  double gain, sig = 0.0, err = 0.0, snr, max_err = 0.0, scale;
  uint32_t mismatches = 0u;
  int p, ok;

  if (fft_q18_plan_init(&plan, n) != FFT_Q18_OK)
  {
    printf("plan_init failed for N = %u\n", (unsigned)n);
    return 0;
  }
  g = fft_q18_forward_gain_log2(&plan);
  gain = ldexp(1.0, g);

  // reference: double FFT of the same integer input, times 2^g 
  make_input(n, vec);
  for (i = 0u; i < n; i++)
  {
    ref_re[i] = (double)x_in[i] * gain;
    ref_im[i] = 0.0;
  }
  ref_fft_double(ref_re, ref_im, plan.log2n, 0u);

  // forward 
  fft_q18_forward(&plan, buf, &ovf_fwd);
  for (i = 0u; i < n; i++)
  {
    double dr = (double)buf[i].re - ref_re[i];
    double di = (double)buf[i].im - ref_im[i];
    sig += ref_re[i] * ref_re[i] + ref_im[i] * ref_im[i];
    err += dr * dr + di * di;
  }
  snr = 10.0 * log10(sig / (err > 0.0 ? err : 1e-30));

  if (verbose)
  {
    printf("\n=== N = %u, %s ===\n", (unsigned)n, vector_name[vec]);
    printf("forward: X_out = 2^%d * DFT, input |x| <= %d\n", (int)g, vec == VEC_ADC2 ? 3 : 7);
    printf("   bin   freq(Hz)   |X| q18 model   |X| double ref   diff (LSB)\n");
    find_peaks(n, peaks);
    for (p = 0; p < 4; p++)
    {
      uint32_t k = peaks[p];
      double mq = mag(buf[k].re, buf[k].im);
      double mr = mag(ref_re[k], ref_im[k]);
      printf("  %5u  %8.3f   %13.1f   %14.1f   %9.2f\n", (unsigned)k,
             (double)k * test_fs / (double)n, mq, mr, mq - mr);
    }
    printf("forward SNR vs double: %.1f dB, overflows: %u\n", snr, (unsigned)ovf_fwd);
  }

  // inverse (block floating point) of the forward output 
  fft_q18_inverse_bfp(&plan, buf, bfp_q18_block_mag(buf, n), &e, &ovf_inv);
  scale = ldexp(1.0, e) / ((double)n * gain);
  for (i = 0u; i < n; i++)
  {
    double xr = (double)buf[i].re * scale;
    double xi = (double)buf[i].im * scale;
    double d = fabs(xr - (double)x_in[i]);
    if (fabs(xi) > d)
    {
      d = fabs(xi);
    }
    if (d > max_err)
    {
      max_err = d;
    }
    if (floor(xr + 0.5) != (double)x_in[i] || floor(xi + 0.5) != 0.0)
    {
      mismatches++;
    }
  }

  ok = (ovf_fwd == 0u) && (ovf_inv == 0u) && (snr >= snr_min_db) && (mismatches == 0u);
  if (verbose)
  {
    printf("inverse (BFP): exponent %d, max |x_hat - x| = %.4f, samples not recovered: %u, overflows: %u\n",
           (int)e, max_err, (unsigned)mismatches, (unsigned)ovf_inv);
    printf("result: %s\n", ok ? "PASS" : "FAIL");
  }
  return ok;
}

/* CMSIS-style listing of |X| (3-bit-range vector) */
static int dump(uint32_t n)
{
  fft_q18_plan_t plan;
  uint32_t i, ovf = 0u;

  if (fft_q18_plan_init(&plan, n) != FFT_Q18_OK)
  {
    printf("N must be 1024, 4096 or 16384\n");
    return 1;
  }
  make_input(n, VEC_RANGE3);
  fft_q18_forward(&plan, buf, &ovf);
  printf("************ FFT q18 Radix4 (X_out = 2^%d * DFT) ************************ \n",
         (int)fft_q18_forward_gain_log2(&plan));
  for (i = 0u; i < n / 2u; i++)
  {
    printf("rad4_q18[%u] , %g , %g\n", (unsigned)i, (double)i * test_fs / (double)n,
           mag(buf[i].re, buf[i].im));
  }
  return ovf == 0u ? 0 : 1;
}

int main(int argc, char **argv)
{
  static const uint32_t sizes[3] = { FFT_Q18_N_1K, FFT_Q18_N_4K, FFT_Q18_N_16K };
  int s, v, passed = 0, total = 0;

  if (argc >= 3 && strcmp(argv[1], "dump") == 0)
  {
    return dump((uint32_t)strtoul(argv[2], 0, 10));
  }
  if (argc >= 2 && strcmp(argv[1], "corner") == 0)
  {
    return corner_q18_run(argc >= 3 ? argv[2] : 0) == 0 ? 0 : 1;
  }
  if (argc >= 2 && strcmp(argv[1], "gps") == 0)
  {
    uint32_t prn = (argc >= 3) ? (uint32_t)strtoul(argv[2], 0, 10) : 1u;
    uint32_t chips = (argc >= 4) ? (uint32_t)strtoul(argv[3], 0, 10) : 500u;
    double cn0 = (argc >= 5) ? strtod(argv[4], 0) : 0.0;
    gps_corr_mode_t mode = (argc >= 6 && strcmp(argv[5], "pad") == 0) ? GPS_CORR_ZERO_PAD
                                                                      : GPS_CORR_FS_4096;
    return gps_corr_test_run(prn, chips, cn0, mode) ? 0 : 1;
  }
  if (argc >= 2 && strcmp(argv[1], "ors_gps") == 0)
  {
    return gps_real_signal_test() ? 0 : 1;
  }
  if (argc >= 2 && strcmp(argv[1], "ors_gal") == 0)
  {
    return gal_real_signal_test() ? 0 : 1;
  }
  if (argc >= 2 && strcmp(argv[1], "doppler") == 0)
  {
    uint32_t prn = (argc >= 3) ? (uint32_t)strtoul(argv[2], 0, 10) : 1u;
    uint32_t chips = (argc >= 4) ? (uint32_t)strtoul(argv[3], 0, 10) : 500u;
    int32_t hz = (argc >= 5) ? (int32_t)strtol(argv[4], 0, 10) : 3200;
    double cn0 = (argc >= 6) ? strtod(argv[5], 0) : 0.0;
    uint32_t epochs = (argc >= 7) ? (uint32_t)strtoul(argv[6], 0, 10) : 4u;
    return gps_doppler_test_run(prn, chips, hz, cn0, epochs) ? 0 : 1;
  }

  printf("18-bit radix-4 FFT test: Fs = %.0f Hz, tones %.0f, %.0f, %.0f, %.0f Hz\n", test_fs,
         test_tone_hz[0], test_tone_hz[1], test_tone_hz[2], test_tone_hz[3]);
  for (s = 0; s < 3; s++)
  {
    for (v = 0; v < 2; v++)
    {
      passed += run_case(sizes[s], (vector_t)v, 1);
      total++;
    }
  }
  passed += gps_corr_test_run(1u, 500u, 0.0, GPS_CORR_FS_4096);
  passed += gps_doppler_test_run(1u, 500u, 3200, 0.0, 4u);
  passed += gps_doppler_test_run(1u, 500u, 3200, 40.0, 4u);
  passed += gps_real_signal_test();
  passed += gal_real_signal_test();
  total += 5;
  printf("\n%d of %d cases passed\n", passed, total);
  return passed == total ? 0 : 1;
}
