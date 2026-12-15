/*
 * gps_corr_test.h - GPS C/A code-phase test of the 18-bit FFT correlation
 *                   chain (forward FFT x2 -> cq18_spectrum_mul -> inverse FFT)
 *
 * MODES (1 ms = one C/A code period)
 *   GPS_CORR_FS_4096   Fs = 4.096 MHz, 4.004 samples per chip: exactly 4096
 *                      samples, no padding. The default (main.c "gps" and
 *                      the default test run).
 *   GPS_CORR_ZERO_PAD  Fs = 4.092 MHz, 4 samples per chip: 4092 samples,
 *                      zero padded to 4096 (as read_ors() does). Kept to
 *                      show the split peak described below.
 * SIGNAL
 *   GPS L1 C/A code, zero Doppler, carrier phase 30 degrees, delayed by
 *   shift_chips chips circularly (as rotate_fwd() in gnss_codes.c; in
 *   zero-pad mode sample i holds code sample i - 4*shift_chips, mod 4092).
 *   I and Q are 2-bit quantized to +-1 / +-3 (thresholds 0 and +-0.7 without
 *   noise, 0 and +-1 sigma with noise).
 * REPLICA
 *   The same PRN, undelayed, +-1 (zero padded in zero-pad mode).
 * PROCESSING (all 18-bit, fft_q18 library)
 *   A = FFT(signal), B = FFT(replica), P = A * conj(B) (cq18_spectrum_mul),
 *   corr = IFFT_bfp(P); corr[m] = sum_l signal[l + m] * replica[l].
 *   The peak lag m is the delay in samples; code phase = m * 1023 / samples.
 * KNOWN LIMITATION OF ZERO PADDING
 *   With 4092 samples padded to 4096 the correlation is circular over 4096,
 *   but the code repeats every 4092. At a delay of m samples, 4092 - m
 *   replica samples line up at lag m and the other m - 4 line up at lag
 *   m + 4 (one chip later). For delays from about 500 chips upward the late
 *   peak is as large or larger, and the code phase comes out one chip late.
 *   The 4.096 MHz mode has a single peak at every delay.
 * CHECKS
 *   - first 10 chips of PRN 1-5 against the ICD octal values
 *   - peak lag of the 18-bit correlation = expected delay (rounded to a
 *     sample), and the same for a double-precision reference
 *   - 18-bit correlation vs double: SNR >= 40 dB; no overflows
 *   Also reported: the same chain using cq18_mul (fixed >> 17) for the
 *   product.
 */
#pragma once

#include <stdint.h>

typedef enum
{
  GPS_CORR_ZERO_PAD = 0, /* 4.092 MHz, 4 samples/chip, 4092 samples zero padded to 4096 */
  GPS_CORR_FS_4096  = 1  /* 4.096 MHz, 4096 samples per code period, no padding         */
} gps_corr_mode_t;

/* in : prn 1..37, shift_chips 0..1022, cn0_dbhz 0 = no noise, else the
        carrier-to-noise density of added white Gaussian noise (dB-Hz), mode
   out: returns 1 if every check passed (peak at the expected code phase,
        same as the double reference, SNR >= 40 dB, no overflows) */
int gps_corr_test_run(uint32_t prn, uint32_t shift_chips, double cn0_dbhz, gps_corr_mode_t mode);

enum gps_doppler_limits
{
  GPS_MAX_EPOCHS = 8 /* largest number of 1 ms epochs for gps_doppler_test_run */
};

/*
 * DOPPLER SEARCH TEST (gps_doppler_test_run) - doppler_q18_mix + noncoh_q18
 *   Signal: 4.096 MHz, epochs x 4096 samples (epochs x 1 ms), PRN delayed
 *   shift_chips, on a continuous carrier at +doppler_hz (phase 30 deg at
 *   sample 0), 2-bit I/Q; optional noise. With 3 or more epochs the
 *   navigation data bit flips sign at epoch 2 (non-coherent integration
 *   must not care). Code Doppler is ignored (< 0.013 chips in 4 ms at 5 kHz).
 *   Unit checks:
 *     1. doppler_q18_step: 1000 Hz at 4.096 MHz = 2^20 exactly, -1000 Hz is
 *        its two's complement, +f and -f sum to 0, 0 Hz = 0.
 *     2. phase continuity: one call over 4096 samples is bit-identical to
 *        two calls of 2048 continued with the returned phase, and the
 *        returned phase = phase0 + N * step (mod 2^32).
 *     3. accuracy: DOPPLER_Q18_SHIFT_FFT_IN output vs the exact rotation
 *        x * e^(-j theta) * 2^12: SNR >= 65 dB, no overflow. (Also reported:
 *        SHIFT_UNITY, which rounds 2-bit data back to integers.)
 *     4. zero Doppler: mix with step 0 + fft_q18_forward_prescaled is
 *        bit-identical to fft_q18_forward of the unmixed samples.
 *     5. non-coherent accumulator (noncoh_q18) at the best hypothesis vs the
 *        double-precision sum of |corr|^2: SNR >= 40 dB.
 *   Search: 21 hypotheses, -5000 .. +5000 Hz in 500 Hz steps. For each, and
 *   each epoch: doppler_q18_mix (phase carried over between epochs) ->
 *   fft_q18_forward_prescaled -> cq18_spectrum_mul with conj(FFT(replica))
 *   (computed once) -> fft_q18_inverse_bfp -> noncoh_q18_accumulate. The
 *   largest accumulated peak over all hypotheses gives Doppler and code
 *   phase. A double-precision chain with exact wipe-off runs alongside.
 *   Also reported: peak/mean and peak/next-largest-lag power ratios.
 *   Passes when the best hypothesis is within 250 Hz of doppler_hz and its
 *   peak lag is the expected code phase (both for the 18-bit chain and the
 *   double reference), there are no overflows, and unit checks 1-5 pass.
 *
 * in : prn 1..37, shift_chips 0..1022, doppler_hz -5000..+5000, cn0_dbhz as
 *      gps_corr_test_run (0 = no noise), epochs 1..GPS_MAX_EPOCHS
 * out: returns 1 if every check passed
 */
int gps_doppler_test_run(uint32_t prn, uint32_t shift_chips, int32_t doppler_hz, double cn0_dbhz,
                         uint32_t epochs);
