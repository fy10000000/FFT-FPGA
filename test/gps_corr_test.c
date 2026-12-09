/*
 * gps_corr_test.c - GPS C/A code-phase test of the 18-bit correlation chain.
 * See gps_corr_test.h.
 */
#include <math.h>
#include <stdio.h>

#include "gps_corr_test.h"
#include "gps_ca_code.h"
#include "fft_q18.h"
#include "spectrum_mul_q18.h"
#include "bfp_q18.h"
#include "ref_fft_double.h"

enum gps_corr_sizes
{
  GPS_SPC     = 4,                        // samples per chip (zero-pad mode)
  GPS_SAMPLES = GPS_CA_CHIPS * GPS_SPC,   // 4092 = 1 ms at 4.092 MHz
  GPS_FFT_N   = FFT_Q18_N_4K              // 4096-point FFT
};

static const double gps_pi = 3.14159265358979323846;
static const double gps_carrier_deg = 30.0;
static const double gps_snr_min_db = 40.0;

static int8_t code[GPS_SAMPLES];
static int8_t chips[GPS_CA_CHIPS];
static int32_t sig_re[GPS_FFT_N], sig_im[GPS_FFT_N], rep[GPS_FFT_N];
static cq18_t a[GPS_FFT_N], b[GPS_FFT_N], p[GPS_FFT_N];
static double ar[GPS_FFT_N], ai[GPS_FFT_N], br[GPS_FFT_N], bi[GPS_FFT_N];
static double corr_ref_re[GPS_FFT_N], corr_ref_im[GPS_FFT_N];

static uint32_t rng_state = 1u;

static double uniform01(void)
{
  rng_state = rng_state * 1664525u + 1013904223u;
  return ((double)(rng_state >> 8) + 0.5) / 16777216.0;
}

static double gaussian(void) // Box-Muller
{
  return sqrt(-2.0 * log(uniform01())) * cos(2.0 * gps_pi * uniform01());
}

static int32_t quantize2(double v, double threshold)
{
  if (v >= 0.0)
  {
    return (v > threshold) ? 3 : 1;
  }
  return (v < -threshold) ? -3 : -1;
}

// ICD-GPS-200 first 10 chips (octal) of PRN 1..5
static int check_code_generator(void)
{
  static const uint32_t first10_octal[5] = { 01440u, 01620u, 01710u, 01744u, 01133u };
  uint32_t prn, i;
  int ok = 1;

  for (prn = 1u; prn <= 5u; prn++)
  {
    uint32_t bits = 0u;
    gps_ca_code(prn, 1u, code);
    for (i = 0u; i < 10u; i++)
    {
      bits = (bits << 1) | (code[i] > 0 ? 1u : 0u);
    }
    if (bits != first10_octal[prn - 1u])
    {
      printf("PRN %u: first 10 chips %04o, ICD %04o\n", (unsigned)prn, (unsigned)bits,
             (unsigned)first10_octal[prn - 1u]);
      ok = 0;
    }
  }
  return ok;
}

static double cmag(double re, double im)
{
  return sqrt(re * re + im * im);
}

// index of the largest |corr| (cm[] holds magnitudes)
static uint32_t peak_index(const double *cm, uint32_t n)
{
  uint32_t k, best = 0u;
  for (k = 1u; k < n; k++)
  {
    if (cm[k] > cm[best])
    {
      best = k;
    }
  }
  return best;
}

// circular distance between two lags
static uint32_t lag_distance(uint32_t x, uint32_t y, uint32_t n)
{
  uint32_t d = (x > y) ? x - y : y - x;
  return (d > n / 2u) ? n - d : d;
}

static double cm_fx[GPS_FFT_N], cm_ref[GPS_FFT_N], cm_alt[GPS_FFT_N];

int gps_corr_test_run(uint32_t prn, uint32_t shift_chips, double cn0_dbhz, gps_corr_mode_t mode)
{
  // samples in 1 ms: 4092 (4 per chip, zero padded to 4096) or 4096 (4.096 MHz)
  uint32_t samples = (mode == GPS_CORR_ZERO_PAD) ? (uint32_t)GPS_SAMPLES : (uint32_t)GPS_FFT_N;
  double fs_hz = (double)samples * 1000.0;
  double chips_per_sample = (double)GPS_CA_CHIPS / (double)samples;
  fft_q18_plan_t plan;
  uint32_t ovf = 0u, ovf_alt = 0u, s = 0u, mag, i, k;
  // expected lag: delay in samples, rounded to the nearest sample
  uint32_t lag_expected = (uint32_t)floor((double)shift_chips / chips_per_sample + 0.5) % (uint32_t)GPS_FFT_N;
  uint32_t lag_fx, lag_ref, lag_late, lag_other = 0u;
  int32_t g, e = 0, e_alt = 0;
  double amp, threshold, scale, scale_alt, sig = 0.0, err = 0.0, err_alt = 0.0;
  double snr, snr_alt, interp, y1, y2, y3, denom;
  double cphase = cos(gps_carrier_deg * gps_pi / 180.0);
  double sphase = sin(gps_carrier_deg * gps_pi / 180.0);
  int ok_code, ok;

  printf("\n=== GPS C/A correlation: PRN %u, signal delayed %u chips, %s, %s ===\n",
         (unsigned)prn, (unsigned)shift_chips,
         (mode == GPS_CORR_ZERO_PAD) ? "4 samples/chip (4.092 MHz), 4092 samples zero padded to 4096"
                                     : "4.096 MHz (4.004 samples/chip), 4096 samples, no padding",
         cn0_dbhz > 0.0 ? "with noise" : "no noise");
  if (cn0_dbhz > 0.0)
  {
    printf("C/N0 = %.1f dB-Hz\n", cn0_dbhz);
  }

  ok_code = check_code_generator();
  printf("code generator, PRN 1-5 first 10 chips vs ICD: %s\n", ok_code ? "match" : "MISMATCH");

  if (gps_ca_code(prn, 1u, chips) != 0 || shift_chips >= (uint32_t)GPS_CA_CHIPS)
  {
    printf("PRN must be 1..37 and the shift 0..1022 chips\n");
    return 0;
  }

  // signal: rotate_fwd by 4*shift samples, carrier phase, optional noise, 2-bit I/Q
  if (cn0_dbhz > 0.0)
  {
    amp = sqrt(pow(10.0, cn0_dbhz / 10.0) * 2.0 / fs_hz); // noise sigma = 1 per component
    threshold = 1.0;
  }
  else
  {
    amp = 1.0;
    threshold = 0.7;
  }
  rng_state = 1u;
  for (i = 0u; i < (uint32_t)GPS_FFT_N; i++)
  {
    if (i < samples)
    {
      // chip of sample i, and of the signal delayed by shift_chips (circular, as rotate_fwd)
      uint32_t chip = (uint32_t)(((uint64_t)i * (uint64_t)GPS_CA_CHIPS) / samples);
      uint32_t src = (chip + (uint32_t)GPS_CA_CHIPS - shift_chips) % (uint32_t)GPS_CA_CHIPS;
      double c = (double)chips[src] * amp;
      double nr = (cn0_dbhz > 0.0) ? gaussian() : 0.0;
      double ni = (cn0_dbhz > 0.0) ? gaussian() : 0.0;
      sig_re[i] = quantize2(c * cphase + nr, threshold);
      sig_im[i] = quantize2(c * sphase + ni, threshold);
      rep[i] = chips[chip];
    }
    else
    {
      sig_re[i] = 0;
      sig_im[i] = 0;
      rep[i] = 0;
    }
    a[i] = cq18_make(sig_re[i], sig_im[i], 0);
    b[i] = cq18_make(rep[i], 0, 0);
  }

  // ---- 18-bit chain
  fft_q18_plan_init(&plan, (uint32_t)GPS_FFT_N);
  g = fft_q18_forward_gain_log2(&plan);
  fft_q18_forward(&plan, a, &ovf);
  fft_q18_forward(&plan, b, &ovf);
  mag = cq18_spectrum_mul(a, b, (uint32_t)GPS_FFT_N, SPECTRUM_MUL_CONJ_B, p, &s, &ovf);
  fft_q18_inverse_bfp(&plan, p, mag, &e, &ovf);
  // corr[m] = y[m] * 2^(e + s - 2g) / N
  scale = ldexp(1.0, e + (int32_t)s - 2 * g) / (double)GPS_FFT_N;

  // ---- same chain multiply a times conj(b) with cq18_mul (fixed >> 17, conj done by hand) for cross comparison
  for (k = 0u; k < (uint32_t)GPS_FFT_N; k++)
  {
    cq18_t bc = b[k];
    bc.im = q18_neg(bc.im, &ovf_alt);
    b[k]  = cq18_mul(a[k], bc, 0u, &ovf_alt); // b reused as the product buffer
  }
  fft_q18_inverse_bfp(&plan, b, bfp_q18_block_mag(b, (uint32_t)GPS_FFT_N), &e_alt, &ovf_alt);
  scale_alt = ldexp(1.0, e_alt + 17 - 2 * g) / (double)GPS_FFT_N;

  // ---- double-precision reference of the same integer inputs
  for (i = 0u; i < (uint32_t)GPS_FFT_N; i++)
  {
    ar[i] = sig_re[i]; ai[i] = sig_im[i];
    br[i] = rep[i];    bi[i] = 0.0;
  }
  ref_fft_double(ar, ai, 12u, 0u);
  ref_fft_double(br, bi, 12u, 0u);
  for (k = 0u; k < (uint32_t)GPS_FFT_N; k++)
  {
    corr_ref_re[k] = ar[k] * br[k] + ai[k] * bi[k]; // A * conj(B)
    corr_ref_im[k] = ai[k] * br[k] - ar[k] * bi[k];
  }
  ref_fft_double(corr_ref_re, corr_ref_im, 12u, 1u);

  for (i = 0u; i < (uint32_t)GPS_FFT_N; i++)
  {
    double rr = corr_ref_re[i] / (double)GPS_FFT_N, ri = corr_ref_im[i] / (double)GPS_FFT_N;
    double fr = (double)p[i].re * scale, fi = (double)p[i].im * scale;
    double xr = (double)b[i].re * scale_alt, xi = (double)b[i].im * scale_alt;
    sig      += rr * rr + ri * ri;
    err      += (fr - rr) * (fr - rr) + (fi - ri) * (fi - ri);
    err_alt  += (xr - rr) * (xr - rr) + (xi - ri) * (xi - ri);
    cm_ref[i] = cmag(rr, ri);
    cm_fx[i]  = cmag(fr, fi);
    cm_alt[i] = cmag(xr, xi);
  }
  snr     = 10.0 * log10(sig / (err > 0.0 ? err : 1e-30));
  snr_alt = 10.0 * log10(sig / (err_alt > 0.0 ? err_alt : 1e-30));

  lag_fx   = peak_index(cm_fx, (uint32_t)GPS_FFT_N);
  lag_ref  = peak_index(cm_ref, (uint32_t)GPS_FFT_N);
  lag_late = (lag_expected + (uint32_t)GPS_SPC) % (uint32_t)GPS_FFT_N; // zero-padding alias
  for (i = 0u; i < (uint32_t)GPS_FFT_N; i++) // largest lag more than 2 chips from both peaks
  {
    if (lag_distance(i, lag_expected, (uint32_t)GPS_FFT_N) > 2u * (uint32_t)GPS_SPC &&
        lag_distance(i, lag_late    , (uint32_t)GPS_FFT_N) > 2u * (uint32_t)GPS_SPC &&
        cm_fx[i] > cm_fx[lag_other])
    {
      lag_other = i;
    }
  }

  // parabolic interpolation on the neighbours, indices wrapped at the FFT length
  y1 = cm_fx[(lag_fx + (uint32_t)GPS_FFT_N - 1u) % (uint32_t)GPS_FFT_N];
  y2 = cm_fx[lag_fx];
  y3 = cm_fx[(lag_fx + 1u) % (uint32_t)GPS_FFT_N];
  denom = y1 - 2.0 * y2 + y3;
  interp = (double)lag_fx + ((denom != 0.0) ? 0.5 * (y1 - y3) / denom : 0.0);

  printf("block shifts: spectrum product s = %u, inverse exponent e = %d, forward gain 2^%d\n",
         (unsigned)s, (int)e, (int)g);
  printf("18-bit correlation vs double: SNR %.1f dB   (same chain with cq18_mul >>17: %.1f dB)\n",
         snr, snr_alt);
  printf("   lag  code phase (chips)   |corr| 18-bit   |corr| double\n");
  printf("  %4u     %8.2f           %10.1f      %10.1f   expected lag\n", (unsigned)lag_expected,
         (double)lag_expected * chips_per_sample, cm_fx[lag_expected], cm_ref[lag_expected]);
  printf("  %4u     %8.2f           %10.1f      %10.1f   one chip later\n", (unsigned)lag_late,
         (double)lag_late * chips_per_sample, cm_fx[lag_late], cm_ref[lag_late]);
  printf("  %4u     %8.2f           %10.1f      %10.1f   largest more than 2 chips away\n",
         (unsigned)lag_other, (double)lag_other * chips_per_sample, cm_fx[lag_other], cm_ref[lag_other]);

  if (mode == GPS_CORR_ZERO_PAD && lag_expected > 4u)
  {
    // replica samples l = 0..4091 meet signal sample (l + m) mod 4096: the 4 padded
    // zeros shift the wrapped part of the code by 4 samples (one chip)
    printf("zero padding splits the peak: %u of 4092 replica samples line up at lag %u "
           "(%.2f chips), %u at lag %u (%.2f chips)\n",
           (unsigned)(GPS_SAMPLES - lag_expected), (unsigned)lag_expected,
           (double)lag_expected * chips_per_sample, (unsigned)(lag_expected - 4u),
           (unsigned)lag_late, (double)lag_late * chips_per_sample);
  }
  printf("code phase: peak lag %u -> %.2f chips (double reference: lag %u -> %.2f chips), "
         "interpolated %.3f chips, expected %u chips\n",
         (unsigned)lag_fx, (double)lag_fx * chips_per_sample, (unsigned)lag_ref,
         (double)lag_ref * chips_per_sample, interp * chips_per_sample, (unsigned)shift_chips);
  printf("overflows: %u\n", (unsigned)ovf);

  ok = ok_code && (lag_fx == lag_expected) && (lag_ref == lag_expected) && (ovf == 0u) &&
       (snr >= gps_snr_min_db);
  printf("result: %s\n", ok ? "PASS" : "FAIL");
  return ok;
}
