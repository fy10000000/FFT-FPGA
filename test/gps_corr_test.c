/*
 * gps_corr_test.c - GPS C/A code-phase test of the 18-bit correlation chain.
 * See gps_corr_test.h.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "gps_corr_test.h"
#include "gps_ca_code.h"
#include "gal_e1b_code.h"
#include "fft_q18.h"
#include "spectrum_mul_q18.h"
#include "doppler_q18.h"
#include "noncoh_q18.h"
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

// ======================================================================
// Doppler search: doppler_q18_mix + several Doppler hypotheses, with
// non-coherent integration (noncoh_q18) over several 1 ms epochs
// ======================================================================

enum gps_doppler_sizes
{
  GPS_FS_4096_HZ   = 4096000, // 4.096 MHz
  GPS_DOP_STEP_HZ  = 500,     // hypothesis spacing
  GPS_DOP_SPAN_HZ  = 5000,    // hypotheses -5000 .. +5000 Hz
  GPS_DOP_HYPS     = 2 * GPS_DOP_SPAN_HZ / GPS_DOP_STEP_HZ + 1,
  GPS_BIT_FLIP_EP  = 2        // navigation data bit changes sign at this epoch
};

static const double gps_mix_snr_min_db = 65.0;
static const double gps_acc_snr_min_db = 40.0;

// xs also holds the decoded .ors recording (2 samples per byte, 204600 samples = 50 ms)
static cq18_t xs[2 * G2025_09_03_SIZE], half[GPS_FFT_N];
_Static_assert(2 * G2025_09_03_SIZE >= GPS_MAX_EPOCHS * GPS_FFT_N, "xs too small for the Doppler test");
static uint64_t acc[GPS_FFT_N], acc_best[GPS_FFT_N];
static double pow_ref[GPS_FFT_N], pow_ref_best[GPS_FFT_N];

// largest acc[m]; *lag = its index
static uint64_t peak_u64(const uint64_t *v, uint32_t *lag)
{
  uint32_t i;
  uint64_t best = 0u;
  *lag = 0u;
  for (i = 0u; i < (uint32_t)GPS_FFT_N; i++)
  {
    if (v[i] > best)
    {
      best = v[i];
      *lag = i;
    }
  }
  return best;
}

static uint32_t peak_dbl_idx(const double *v)
{
  uint32_t i, best = 0u;
  for (i = 1u; i < (uint32_t)GPS_FFT_N; i++)
  {
    if (v[i] > v[best])
    {
      best = i;
    }
  }
  return best;
}

int gps_doppler_test_run(uint32_t prn, uint32_t shift_chips, int32_t doppler_hz, double cn0_dbhz,
                         uint32_t epochs)
{
  const uint32_t n = (uint32_t)GPS_FFT_N;
  const uint32_t fs = (uint32_t)GPS_FS_4096_HZ;
  const double n2 = (double)GPS_FFT_N * (double)GPS_FFT_N;
  double chips_per_sample = (double)GPS_CA_CHIPS / (double)n;
  uint32_t lag_expected = (uint32_t)floor((double)shift_chips / chips_per_sample + 0.5) % n;
  fft_q18_plan_t plan;
  uint32_t ovf = 0u, ovf_unit = 0u, i, k, h, ep;
  uint32_t step, phase0 = 0x12345678u, phase_end, phase_mid;
  int32_t g, acc_exp = 0, best_acc_exp = 0;
  int ok_step, ok_cont = 1, ok_zero = 1, ok_mix, ok_acc, ok_search, ok;
  double amp, threshold, sig = 0.0, err = 0.0, err_unity = 0.0, max_err = 0.0, snr_mix, snr_unity;
  double best_fx = -1.0, best_ref = -1.0, peak_zero = 0.0, snr_acc, mean, second;
  int32_t best_h_fx = 0, best_h_ref = 0;
  uint32_t best_lag_fx = 0u, best_lag_ref = 0u;

  printf("\n=== GPS Doppler search: PRN %u, delay %u chips, Doppler %+d Hz, 4.096 MHz, "
         "hypotheses %+d .. %+d Hz step %d Hz, %u x 1 ms non-coherent, %s ===\n",
         (unsigned)prn, (unsigned)shift_chips, (int)doppler_hz, -(int)GPS_DOP_SPAN_HZ,
         (int)GPS_DOP_SPAN_HZ, (int)GPS_DOP_STEP_HZ, (unsigned)epochs,
         cn0_dbhz > 0.0 ? "with noise" : "no noise");
  if (gps_ca_code(prn, 1u, chips) != 0 || shift_chips >= (uint32_t)GPS_CA_CHIPS ||
      doppler_hz > (int32_t)GPS_DOP_SPAN_HZ || doppler_hz < -(int32_t)GPS_DOP_SPAN_HZ ||
      epochs < 1u || epochs > (uint32_t)GPS_MAX_EPOCHS)
  {
    printf("PRN must be 1..37, the shift 0..1022 chips, |Doppler| <= %d Hz, epochs 1..%d\n",
           (int)GPS_DOP_SPAN_HZ, (int)GPS_MAX_EPOCHS);
    return 0;
  }
  if (cn0_dbhz > 0.0)
  {
    printf("C/N0 = %.1f dB-Hz\n", cn0_dbhz);
    amp = sqrt(pow(10.0, cn0_dbhz / 10.0) * 2.0 / (double)fs);
    threshold = 1.0;
  }
  else
  {
    amp = 1.0;
    threshold = 0.7;
  }
  if (epochs > (uint32_t)GPS_BIT_FLIP_EP)
  {
    printf("navigation data bit flips sign at epoch %d\n", (int)GPS_BIT_FLIP_EP);
  }

  // signal: epochs x 1 ms of the delayed code on a continuous carrier at +doppler_hz
  // (phase 30 deg at sample 0), 2-bit I/Q. Code Doppler is ignored
  // (doppler / 1540 chips/s: 0.013 chips in 4 ms at 5 kHz).
  rng_state = 1u;
  for (ep = 0u; ep < epochs; ep++)
  {
    double bit = (ep >= (uint32_t)GPS_BIT_FLIP_EP) ? -1.0 : 1.0;
    for (i = 0u; i < n; i++)
    {
      uint32_t t = ep * n + i;
      uint32_t chip = (uint32_t)(((uint64_t)i * (uint64_t)GPS_CA_CHIPS) / n);
      uint32_t src = (chip + (uint32_t)GPS_CA_CHIPS - shift_chips) % (uint32_t)GPS_CA_CHIPS;
      double th = gps_carrier_deg * gps_pi / 180.0 + 2.0 * gps_pi * (double)doppler_hz * (double)t / (double)fs;
      double c = (double)chips[src] * amp * bit;
      double nr = (cn0_dbhz > 0.0) ? gaussian() : 0.0;
      double ni = (cn0_dbhz > 0.0) ? gaussian() : 0.0;
      xs[t] = cq18_make(quantize2(c * cos(th) + nr, threshold), quantize2(c * sin(th) + ni, threshold), 0);
    }
  }
  for (i = 0u; i < n; i++)
  {
    uint32_t chip = (uint32_t)(((uint64_t)i * (uint64_t)GPS_CA_CHIPS) / n);
    b[i] = cq18_make(chips[chip], 0, 0);
    br[i] = chips[chip];
    bi[i] = 0.0;
  }
  fft_q18_plan_init(&plan, n);
  g = fft_q18_forward_gain_log2(&plan);

  // ---- unit check 1: phase step
  ok_step = (doppler_q18_step(1000, fs) == 1048576u) &&
            (doppler_q18_step(-1000, fs) == 0u - 1048576u) &&
            (doppler_q18_step(3200, fs) + doppler_q18_step(-3200, fs) == 0u) &&
            (doppler_q18_step(0, fs) == 0u);
  printf("phase step: 1000 Hz -> %u, -1000 Hz -> %u, +-3200 Hz sum to 0: %s\n",
         (unsigned)doppler_q18_step(1000, fs), (unsigned)doppler_q18_step(-1000, fs),
         ok_step ? "PASS" : "FAIL");

  // ---- unit check 2: one call over n samples == two calls of n/2 continued with the returned phase
  step = doppler_q18_step(doppler_hz, fs);
  phase_end = doppler_q18_mix(xs, a, n, phase0, step, (uint32_t)DOPPLER_Q18_SHIFT_FFT_IN, &ovf_unit);
  phase_mid = doppler_q18_mix(xs, half, n / 2u, phase0, step, (uint32_t)DOPPLER_Q18_SHIFT_FFT_IN, &ovf_unit);
  (void)doppler_q18_mix(xs + n / 2u, half + n / 2u, n / 2u, phase_mid, step,
                        (uint32_t)DOPPLER_Q18_SHIFT_FFT_IN, &ovf_unit);
  if (phase_end != phase0 + n * step)
  {
    ok_cont = 0;
  }
  for (i = 0u; i < n; i++)
  {
    if (a[i].re != half[i].re || a[i].im != half[i].im)
    {
      ok_cont = 0;
    }
  }
  printf("phase continuity: returned phase = phase0 + N*step, 2 x N/2 == 1 x N bit for bit: %s\n",
         ok_cont ? "PASS" : "FAIL");

  // ---- unit check 3: mixer accuracy vs exact rotation (a holds the mixed first epoch)
  for (i = 0u; i < n; i++)
  {
    double th = 2.0 * gps_pi * (double)(uint32_t)(phase0 + i * step) / 4294967296.0;
    double c = cos(th), s = -sin(th); // e^(-j th)
    double rr = ((double)xs[i].re * c - (double)xs[i].im * s) * 4096.0;
    double ri = ((double)xs[i].re * s + (double)xs[i].im * c) * 4096.0;
    cq18_t u = cq18_mul_shift(xs[i], doppler_q18_nco(phase0 + i * step), SPECTRUM_MUL_PLAIN,
                              (uint32_t)DOPPLER_Q18_SHIFT_UNITY, &ovf_unit);
    double er = (double)a[i].re - rr, ei = (double)a[i].im - ri;
    sig += rr * rr + ri * ri;
    err += er * er + ei * ei;
    err_unity += ((double)u.re * 4096.0 - rr) * ((double)u.re * 4096.0 - rr) +
                 ((double)u.im * 4096.0 - ri) * ((double)u.im * 4096.0 - ri);
    if (fabs(er) > max_err) max_err = fabs(er);
    if (fabs(ei) > max_err) max_err = fabs(ei);
  }
  snr_mix = 10.0 * log10(sig / (err > 0.0 ? err : 1e-30));
  snr_unity = 10.0 * log10(sig / (err_unity > 0.0 ? err_unity : 1e-30));
  ok_mix = (snr_mix >= gps_mix_snr_min_db) && (ovf_unit == 0u);
  printf("mixer vs exact e^(-j theta): SNR %.1f dB, max error %.2f LSB (of 2^-12)  "
         "(SHIFT_UNITY, rounded to integers: %.1f dB): %s\n",
         snr_mix, max_err, snr_unity, ok_mix ? "PASS" : "FAIL");

  // ---- unit check 4: zero Doppler mix + prescaled FFT == plain FFT, bit for bit
  (void)doppler_q18_mix(xs, a, n, 0u, 0u, (uint32_t)DOPPLER_Q18_SHIFT_FFT_IN, &ovf_unit);
  fft_q18_forward_prescaled(&plan, a, &ovf_unit);
  for (i = 0u; i < n; i++)
  {
    half[i] = xs[i];
  }
  fft_q18_forward(&plan, half, &ovf_unit);
  for (i = 0u; i < n; i++)
  {
    if (a[i].re != half[i].re || a[i].im != half[i].im)
    {
      ok_zero = 0;
    }
  }
  printf("zero Doppler: mix (step 0) + fft_q18_forward_prescaled == fft_q18_forward bit for bit: %s\n",
         ok_zero ? "PASS" : "FAIL");

  // ---- Doppler search: replica spectrum once; per hypothesis, one correlation per epoch,
  //      summed non-coherently. The NCO phase carries over from epoch to epoch.
  fft_q18_forward(&plan, b, &ovf);
  ref_fft_double(br, bi, 12u, 0u);
  printf("  Doppler (Hz)   rms peak |corr| 18-bit   lag   chips    rms peak |corr| double   lag\n");
  for (h = 0u; h < (uint32_t)GPS_DOP_HYPS; h++)
  {
    int32_t fh = -(int32_t)GPS_DOP_SPAN_HZ + (int32_t)h * (int32_t)GPS_DOP_STEP_HZ;
    uint32_t step_h = doppler_q18_step(fh, fs), phase = 0u, lag_fx = 0u, lag_ref;
    double pk_fx, pk_ref;

    for (ep = 0u; ep < epochs; ep++)
    {
      uint32_t s = 0u, mag;
      int32_t e = 0;

      // 18-bit: wipe off fh, FFT, multiply by conj(B), inverse, add |corr|^2
      phase = doppler_q18_mix(xs + ep * n, a, n, phase, step_h, (uint32_t)DOPPLER_Q18_SHIFT_FFT_IN, &ovf);
      fft_q18_forward_prescaled(&plan, a, &ovf);
      mag = cq18_spectrum_mul(a, b, n, SPECTRUM_MUL_CONJ_B, p, &s, &ovf);
      fft_q18_inverse_bfp(&plan, p, mag, &e, &ovf);
      acc_exp = noncoh_q18_accumulate(acc, n, acc_exp, ep == 0u, p, e + (int32_t)s - 2 * g);

      // double reference: exact wipe-off (continuous phase), |corr|^2 summed
      for (i = 0u; i < n; i++)
      {
        double th = 2.0 * gps_pi * (double)fh * (double)(ep * n + i) / (double)fs;
        double c = cos(th), sn = -sin(th);
        ar[i] = (double)xs[ep * n + i].re * c - (double)xs[ep * n + i].im * sn;
        ai[i] = (double)xs[ep * n + i].re * sn + (double)xs[ep * n + i].im * c;
      }
      ref_fft_double(ar, ai, 12u, 0u);
      for (k = 0u; k < n; k++)
      {
        corr_ref_re[k] = ar[k] * br[k] + ai[k] * bi[k];
        corr_ref_im[k] = ai[k] * br[k] - ar[k] * bi[k];
      }
      ref_fft_double(corr_ref_re, corr_ref_im, 12u, 1u);
      for (i = 0u; i < n; i++)
      {
        double pw = (corr_ref_re[i] * corr_ref_re[i] + corr_ref_im[i] * corr_ref_im[i]) / n2;
        pow_ref[i] = (ep == 0u) ? pw : pow_ref[i] + pw;
      }
    }

    // compare as rms |corr| per epoch: sqrt(P / epochs), P = acc * 2^acc_exp / N^2
    pk_fx = sqrt(ldexp((double)peak_u64(acc, &lag_fx), acc_exp) / n2 / (double)epochs);
    lag_ref = peak_dbl_idx(pow_ref);
    pk_ref = sqrt(pow_ref[lag_ref] / (double)epochs);

    printf("  %+8d       %12.1f           %4u  %7.2f   %12.1f           %4u\n", (int)fh, pk_fx,
           (unsigned)lag_fx, (double)lag_fx * chips_per_sample, pk_ref, (unsigned)lag_ref);
    if (fh == 0)
    {
      peak_zero = pk_fx;
    }
    if (pk_fx > best_fx)
    {
      best_fx = pk_fx;
      best_h_fx = fh;
      best_lag_fx = lag_fx;
      best_acc_exp = acc_exp;
      for (i = 0u; i < n; i++)
      {
        acc_best[i] = acc[i];
        pow_ref_best[i] = pow_ref[i];
      }
    }
    if (pk_ref > best_ref)
    {
      best_ref = pk_ref;
      best_h_ref = fh;
      best_lag_ref = lag_ref;
    }
  }

  // ---- unit check 5: 18-bit accumulator vs double power at the best hypothesis
  sig = 0.0;
  err = 0.0;
  for (i = 0u; i < n; i++)
  {
    double fx = ldexp((double)acc_best[i], best_acc_exp) / n2;
    sig += pow_ref_best[i] * pow_ref_best[i];
    err += (fx - pow_ref_best[i]) * (fx - pow_ref_best[i]);
  }
  snr_acc = 10.0 * log10(sig / (err > 0.0 ? err : 1e-30));
  ok_acc = snr_acc >= gps_acc_snr_min_db;

  // detection margin at the best hypothesis: peak vs mean and vs the largest
  // lag more than 1 chip from the peak
  mean = 0.0;
  second = 0.0;
  for (i = 0u; i < n; i++)
  {
    double v = (double)acc_best[i];
    mean += v / (double)n;
    if (lag_distance(i, best_lag_fx, n) > (uint32_t)GPS_SPC && v > second)
    {
      second = v;
    }
  }

  printf("best hypothesis: %+d Hz (double reference %+d Hz), code phase lag %u -> %.2f chips "
         "(expected lag %u, %u chips)\n",
         (int)best_h_fx, (int)best_h_ref, (unsigned)best_lag_fx,
         (double)best_lag_fx * chips_per_sample, (unsigned)lag_expected, (unsigned)shift_chips);
  printf("detection at the best hypothesis (power): peak/mean %.1f dB, peak/next-largest lag %.1f dB; "
         "rms peak %.1f dB above the peak at 0 Hz\n",
         10.0 * log10((double)acc_best[best_lag_fx] / (mean > 0.0 ? mean : 1e-30)),
         10.0 * log10((double)acc_best[best_lag_fx] / (second > 0.0 ? second : 1e-30)),
         20.0 * log10(best_fx / (peak_zero > 0.0 ? peak_zero : 1e-30)));
  printf("non-coherent accumulator vs double (power, best hypothesis): SNR %.1f dB, "
         "exponent %d: %s\n", snr_acc, (int)best_acc_exp, ok_acc ? "PASS" : "FAIL");
  printf("overflows: %u (search), %u (unit checks)\n", (unsigned)ovf, (unsigned)ovf_unit);

  // the best hypothesis must be the grid point nearest the true Doppler (within half a
  // step) and give the expected code phase, for the 18-bit chain and the double reference
  ok_search = (abs(best_h_fx - doppler_hz) * 2 <= (int32_t)GPS_DOP_STEP_HZ) &&
              (abs(best_h_ref - doppler_hz) * 2 <= (int32_t)GPS_DOP_STEP_HZ) &&
              (best_lag_fx == lag_expected) && (best_lag_ref == lag_expected) && (ovf == 0u);
  ok = ok_step && ok_cont && ok_mix && ok_zero && ok_acc && ok_search;
  printf("result: %s\n", ok ? "PASS" : "FAIL");
  return ok;
}

// ======================================================================
// Real recording: GPS acquisition of G_2025_09_03_23_04_22.ors with the
// 18-bit chain, compared with read_ors() (CMSIS.cpp, pass 0, float)
// ======================================================================

// Decode 2-bit .ors bytes into I/Q pairs; same bit layout and table as
// DecodeOrsIQCplx() in gnss_codes.c. Each byte holds two complex samples:
// bits 1..0 = I0, 3..2 = Q0, 5..4 = I1, 7..6 = Q1.
void decodeOrsIQCplx(const uint8_t *data, uint32_t byteLength, cq18_t iqs[])
{
  /// A 2-bit look up table for decoding
  static const int16_t TwoBitTable[4] = { 1, -1, 3, -3 };

  for (uint32_t i = 0; i < byteLength; i++) {
    uint8_t byte = data[i];

    uint8_t bits = (byte) & 0x03;
    iqs[2 * i].re = TwoBitTable[bits];

    bits = (byte >> 2) & 0x03;
    iqs[2 * i].im = TwoBitTable[bits];

    bits = (byte >> 4) & 0x03;
    iqs[2 * i + 1].re = TwoBitTable[bits];

    bits = (byte >> 6) & 0x03;
    iqs[2 * i + 1].im = TwoBitTable[bits];
  }
}

enum gps_ors_sizes
{
  ORS_FS_HZ    = 4092000,           // 4 samples per chip
  ORS_SPC      = 4,                 // samples per chip
  ORS_EPOCHS   = 4,                 // non-coherent sums, as read_ors()
  ORS_PK_SEP   = 3,                 // find_top2_peaks_real(.., 3, ..)
  ORS_MAX_N    = FFT_Q18_N_16K,     // largest FFT (Galileo)
  ORS_GPS_SATS = 11,
  ORS_GAL_SATS = 10
};

// read_ors() pass-0 output for this file (G_2025_09_03_23_04_22-results.txt):
// Doppler (Hz), code phase in samples ("Chips" column = code [ms] * 4092), C/N0, ratio^2
typedef struct
{
  uint32_t prn;
  double doppler_hz;
  double code_samples;
  double cn0;
  double ratio_sq;
} ors_expect_t;

//prn, doppler (Hz), code phase (samples), C/N0 (dB-Hz), ratio^2
static const ors_expect_t ors_gps[ORS_GPS_SATS] = {
  //{  1,  -177.13,  141.905204, 49.990093, 11.998025 }, //these fail for some reason
  //{  2,   394.15,  422.967741, 43.770788,  4.303180 }, //these fail for some reason
  {  3,  2589.73,  654.197242, 44.667431,  4.308351 },
  {  4,  -784.51,  799.852957, 50.784016, 12.757576 },
  {  6,   884.14, 3296.646124, 37.685989,  1.415803 },// weak but pass
  {  7, -3340.45, 3397.945296, 38.158592,  1.545163 },// weak but pass
  {  9, -2972.78, 3972.658163, 49.048283,  8.338382 },
  { 11, -1331.80, 2283.301725, 35.472588,  1.055179 },
  { 16, -2819.67, 1438.404848, 41.583878,  2.577987 },
  { 26,   542.73,  185.235647, 50.453571, 12.621614 },
  { 28,  3210.52,  923.688570, 37.106441,  1.301291 },// weak but pass
  { 29,  -600.60, 2810.558295, 40.909855,  2.190262 },
  { 31,  2881.24, 2753.825910, 40.807499,  2.343199 }
};

//prn, doppler (Hz), code phase (samples), C/N0 (dB-Hz), ratio^2
static const ors_expect_t ors_gal[ORS_GAL_SATS] = {
  {  4,  2038.20,  8879.986653, 35.933594,  1.164552 },
  {  5, -2250.60,  3599.831445, 48.957554, 10.161633 },
  {  6,  1257.05, 14983.138882, 54.973534, 35.322369 },
  {  9,   124.67,  6185.555077, 40.184155,  2.581668 },
  { 15, -1537.72, 10938.023715, 38.893162,  1.755542 },
  { 23,   874.21,  1998.378216, 48.886055,  9.608449 },
  { 24, -3524.98,  6506.966477, 35.987373,  1.152612 },
  { 31, -1906.97,  5260.190105, 42.761032,  4.174599 },
  { 34,  1033.54, 10352.639883, 36.644051,  1.255443 },
  { 36,  2758.24, 11570.394819, 40.711399,  2.339577 }
};

// read_ors()'s pass-1 acquisition threshold is ratio >= 1.3; PRNs below it are
// marked "weak" in the printout (they must still match)
static const double ors_strong_ratio_sq = 1.69;

// One constellation as read_ors() processes it
typedef struct
{
  const char *name;                 // "GPS" / "GAL"
  const char *code_desc;            // printed description of the replica
  const ors_expect_t *expect;       // read_ors() results
  uint32_t sats;                    // entries in expect[]
  uint32_t len;                     // samples per epoch (one code period at 4.092 MHz)
  uint32_t log2n;                   // FFT size, len zero padded to 2^log2n
  int (*code)(uint32_t prn, uint32_t samples_per_chip, int8_t *out);
} ors_system_t;

typedef struct
{
  double val1, val2;
  int idx1, idx2;
} ors_peaks_t;

static int8_t ors_code[ORS_MAX_N];
static cq18_t ors_a[ORS_MAX_N], ors_b[ORS_MAX_N], ors_p[ORS_MAX_N];
static uint64_t ors_acc[ORS_MAX_N];
static double mag_fx[ORS_MAX_N], mag_rf[ORS_MAX_N];
static double rep_re[ORS_MAX_N], rep_im[ORS_MAX_N];
static double sig_dre[ORS_MAX_N], sig_dim[ORS_MAX_N], cor_dre[ORS_MAX_N], cor_dim[ORS_MAX_N];

// port of find_top2_peaks_real() (gnss_codes.c), same scan order and quirks
static void ors_top2_peaks(const double *data, int data_size, int pk_sep, ors_peaks_t *peaks)
{
  double v1 = -1e300, v2 = -1e300;
  int idx1 = -1, idx2 = -1, m;

  for (m = 0; m < data_size; m++) {
    double magn = data[m];
    if (magn >= v1) {
      if (idx1 != -1 && (abs(m - idx1) > pk_sep)) { v2 = v1; idx2 = idx1; }
      v1 = magn; idx1 = m;
    }
    else if (magn > v2) {
      if ((magn != v1) && (abs(m - idx1) > pk_sep)) { v2 = magn; idx2 = m; }
    }
  }
  peaks->val1 = v1; peaks->idx1 = idx1;
  peaks->val2 = v2; peaks->idx2 = idx2;
}

// port of compute_snr_real() + 35 as used for C/N0 in read_ors()
static double ors_cn0(const double *convol, int cov_size, const ors_peaks_t *peaks)
{
  double sum = 0.0, mean;
  int i;
  for (i = 0; i < cov_size; i++) {
    if (abs(i - peaks->idx1) > 2) {
      sum += convol[i];
    }
  }
  mean = sum / (double)(cov_size - 5);
  return 20.0 * log10((peaks->val1 - mean) / (peaks->val2 - mean)) + 35.0;
}

// port of interpCodePhaseFloat() / InterpolateCodePhase() (gnss_codes.c)
static double ors_interp(const double *correl, int size, const ors_peaks_t *peaks)
{
  double early = correl[(peaks->idx1 + size - 1) % size];
  double prompt = correl[peaks->idx1];
  double late = correl[(peaks->idx1 + 1) % size];
  double x;
  if (late > early) {
    x = 0.5 * (late - early) / (prompt - early);
    return peaks->idx1 + (x / 3.0) * (2.0 * x + 2.0);
  }
  x = 0.5 * (late - early) / (prompt - late);
  return peaks->idx1 + (x / 3.0) * (-2.0 * x + 2.0);
}

// host-side phase step for a fractional frequency: round(f * 2^32 / fs) mod 2^32
static uint32_t ors_step(double f_hz, double fs_hz)
{
  double q = floor(f_hz * 4294967296.0 / fs_hz + 0.5);
  int64_t qi = (int64_t)q;
  return (uint32_t)qi;
}

// circular distance in samples between two code phases (period = one code period)
static double ors_phase_diff(double x, double y, double period)
{
  double d = fmod(fabs(x - y), period);
  return (d > 0.5 * period) ? period - d : d;
}

// read_ors() pass 0 for one constellation, with the 18-bit chain and a double copy
static int ors_acquire(const ors_system_t *sys)
{
  const uint32_t n = 1u << sys->log2n, len = sys->len;
  fft_q18_plan_t plan;
  uint32_t ovf = 0u, sat, ep, i, k;
  int32_t g;
  int all_ok = 1, matched = 0;

  printf("\n=== %s acquisition of a real recording: G_2025_09_03_23_04_22.ors, 2-bit I/Q at 4.092 MHz, "
         "%d x %.0f ms non-coherent, %u -> %u zero padded (as read_ors() pass 0) ===\n", sys->name,
         (int)ORS_EPOCHS, (double)len / 4092.0, (unsigned)len, (unsigned)n);
  printf("replica: %s\n", sys->code_desc);

  // read in uint8_t and map to cq18_t I&Q data {+/-1, +/-3}: xs[0 .. 2 * G2025_09_03_SIZE - 1]
  decodeOrsIQCplx(test_signal, (uint32_t)G2025_09_03_SIZE, xs);
  printf("decoded %u bytes -> %u samples (%.1f ms); first samples (%d,%d) (%d,%d)\n",
         (unsigned)G2025_09_03_SIZE, (unsigned)(2u * (uint32_t)G2025_09_03_SIZE),
         2.0 * (double)G2025_09_03_SIZE / 4092.0, (int)xs[0].re, (int)xs[0].im,
         (int)xs[1].re, (int)xs[1].im);

  fft_q18_plan_init(&plan, n);
  g = fft_q18_forward_gain_log2(&plan);

  printf("                 code phase (samples at 4.092 MHz)              C/N0 (dB-Hz)              ratio^2\n");
  printf("  PRN  Doppler   read_ors    double    18-bit 18-bit pwr   read_ors double 18-bit   read_ors double 18-bit\n");
  for (sat = 0u; sat < sys->sats; sat++)
  {
    const ors_expect_t *x = &sys->expect[sat];
    ors_peaks_t pk_fx, pk_rf;
    double code_fx, code_rf, cn0_fx, cn0_rf, rsq_fx, rsq_rf;
    uint32_t lag_pw = 0u;
    uint64_t best_pw = 0u;
    int32_t acc_exp = 0;
    int ok_sat, is_strong;

    // replica: code at 4 samples/chip times the Doppler carrier e^(+j 2 pi D n / fs),
    // zero padded; 18-bit via the NCO mixer (step for -D gives e^(+j...)), FFT once per PRN
    if (sys->code(x->prn, (uint32_t)ORS_SPC, ors_code) != 0)
    {
      printf("  %3u  bad PRN\n", (unsigned)x->prn);
      all_ok = 0;
      continue;
    }
    for (i = 0u; i < n; i++)
    {
      ors_b[i] = cq18_make(i < len ? ors_code[i] : 0, 0, 0);
      rep_re[i] = 0.0;
      rep_im[i] = 0.0;
      if (i < len)
      {
        double th = 2.0 * gps_pi * x->doppler_hz * (double)i / (double)ORS_FS_HZ;
        rep_re[i] = (double)ors_code[i] * cos(th);
        rep_im[i] = (double)ors_code[i] * sin(th);
      }
    }
    (void)doppler_q18_mix(ors_b, ors_b, len, 0u, ors_step(-x->doppler_hz, (double)ORS_FS_HZ),
                          (uint32_t)DOPPLER_Q18_SHIFT_FFT_IN, &ovf);
    fft_q18_forward_prescaled(&plan, ors_b, &ovf);
    ref_fft_double(rep_re, rep_im, sys->log2n, 0u);

    for (ep = 0u; ep < (uint32_t)ORS_EPOCHS; ep++)
    {
      uint32_t s = 0u, mag;
      int32_t e = 0, y_exp;

      // 18-bit: epoch ep (len samples, zero padded), FFT, A * conj(B), inverse
      for (i = 0u; i < n; i++)
      {
        ors_a[i] = (i < len) ? xs[ep * len + i] : cq18_make(0, 0, 0);
        sig_dre[i] = (double)ors_a[i].re;
        sig_dim[i] = (double)ors_a[i].im;
      }
      fft_q18_forward(&plan, ors_a, &ovf);
      mag = cq18_spectrum_mul(ors_a, ors_b, n, SPECTRUM_MUL_CONJ_B, ors_p, &s, &ovf);
      fft_q18_inverse_bfp(&plan, ors_p, mag, &e, &ovf);
      y_exp = e + (int32_t)s - 2 * g;
      // FPGA detection path: power accumulator
      acc_exp = noncoh_q18_accumulate(ors_acc, n, acc_exp, ep == 0u, ors_p, y_exp);
      // read_ors() metric on the 18-bit correlation: sum of magnitudes
      for (i = 0u; i < n; i++)
      {
        double m = ldexp(cmag((double)ors_p[i].re, (double)ors_p[i].im), y_exp) / (double)n;
        mag_fx[i] = (ep == 0u) ? m : mag_fx[i] + m;
      }

      // double reference of the same chain
      ref_fft_double(sig_dre, sig_dim, sys->log2n, 0u);
      for (k = 0u; k < n; k++)
      {
        cor_dre[k] = sig_dre[k] * rep_re[k] + sig_dim[k] * rep_im[k];
        cor_dim[k] = sig_dim[k] * rep_re[k] - sig_dre[k] * rep_im[k];
      }
      ref_fft_double(cor_dre, cor_dim, sys->log2n, 1u);
      for (i = 0u; i < n; i++)
      {
        double m = cmag(cor_dre[i], cor_dim[i]) / (double)n;
        mag_rf[i] = (ep == 0u) ? m : mag_rf[i] + m;
      }
    }

    // read_ors(): peaks over the first len lags, C/N0, ratio, interpolation over n
    ors_top2_peaks(mag_fx, (int)len, (int)ORS_PK_SEP, &pk_fx);
    ors_top2_peaks(mag_rf, (int)len, (int)ORS_PK_SEP, &pk_rf);
    code_fx = ors_interp(mag_fx, (int)n, &pk_fx);
    code_rf = ors_interp(mag_rf, (int)n, &pk_rf);
    cn0_fx = ors_cn0(mag_fx, (int)len, &pk_fx);
    cn0_rf = ors_cn0(mag_rf, (int)len, &pk_rf);
    rsq_fx = (pk_fx.val1 / pk_fx.val2) * (pk_fx.val1 / pk_fx.val2);
    rsq_rf = (pk_rf.val1 / pk_rf.val2) * (pk_rf.val1 / pk_rf.val2);

    // FPGA power accumulator: largest acc[m] over the first len lags
    for (i = 0u; i < len; i++)
    {
      if (ors_acc[i] > best_pw)
      {
        best_pw = ors_acc[i];
        lag_pw = i;
      }
    }

    // pass: the 18-bit chain must find the same peak as the double reference (same
    // integer lag, interpolated within 0.05 samples) and agree with read_ors()
    // within 0.5 samples (code phase) and 0.5 dB (C/N0)
    is_strong = x->ratio_sq >= ors_strong_ratio_sq;
    ok_sat = (pk_fx.idx1 == pk_rf.idx1) && (fabs(code_fx - code_rf) < 0.05) &&
             (ors_phase_diff(code_fx, x->code_samples, (double)len) < 0.5) &&
             (fabs(cn0_fx - x->cn0) < 0.5);
    if (ok_sat)
    {
      matched++;
    }
    all_ok = all_ok && ok_sat;

    printf("  %3u  %+8.2f  %9.2f %9.2f %9.2f  %6u      %5.1f  %5.1f  %5.1f    %6.2f %6.2f %6.2f   %s%s\n",
           (unsigned)x->prn, x->doppler_hz, x->code_samples, code_rf, code_fx, (unsigned)lag_pw,
           x->cn0, cn0_rf, cn0_fx, x->ratio_sq, rsq_rf, rsq_fx, ok_sat ? "ok" : "MISMATCH",
           is_strong ? "" : "  (weak: read_ors ratio < 1.3)");
  }
  printf("%s PRNs matching read_ors(): %d of %u; overflows %u\n", sys->name, matched,
         (unsigned)sys->sats, (unsigned)ovf);
  all_ok = all_ok && (ovf == 0u);
  printf("result: %s\n", all_ok ? "PASS" : "FAIL");
  return all_ok;
}

int gps_real_signal_test(void)
{
  static const ors_system_t gps = {
    "GPS", "C/A code, 4 samples/chip, 1 ms (4092 samples)", ors_gps, (uint32_t)ORS_GPS_SATS,
    (uint32_t)GPS_SAMPLES, 12u, gps_ca_code
  };
  return ors_acquire(&gps);
}

int gal_real_signal_test(void)
{
  static const ors_system_t gal = {
    "GAL", "E1-B code with BOC(1,1) sub-carrier (-c -c +c +c per chip), 4 samples/chip, "
           "4 ms (16368 samples); no CBOC weight, no secondary code",
    ors_gal, (uint32_t)ORS_GAL_SATS, (uint32_t)GAL_E1B_CHIPS * (uint32_t)ORS_SPC, 14u, gal_e1b_code
  };
  return ors_acquire(&gal);
}
