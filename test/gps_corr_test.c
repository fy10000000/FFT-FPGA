/*
 * gps_corr_test.c - GPS C/A code-phase test of the 18-bit correlation chain.
 * See gps_corr_test.h.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "gps_corr_test.h"
#include "gps_ca_code.h"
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

static cq18_t xs[GPS_MAX_EPOCHS * GPS_FFT_N], half[GPS_FFT_N];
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
