/*
 * xcheck.c - bit-exactness check: fft_q18 library versus the Bambu-tested C
 * model (../../bambu_fft16k_q17/arm_cfft_radix4_q17.c, the model used by the
 * ors_fidelity test on recorded I&Q data).
 *
 * Not part of the Visual Studio project (the Bambu model uses macros); build
 * and run with build_xcheck.bat.
 *
 * Cases, for N = 1024, 4096, 16384:
 *   forward  random 2-bit I&Q (+-1, +-3), and random integers with |x| < 8
 *            (all component pairs with magnitude < 8): every output compared
 *   inverse  block floating point of the forward outputs, and of random full
 *            18-bit spectra: exponent and every output compared
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "arm_cfft_radix4_q17.h"
#include "fft16k_q17_tables.h"

#include "fft_q18.h"
#include "bfp_q18.h"

static c36_t ref[16384];
static cq18_t lib[16384];
static uint16_t sintab4k[1025], sintab1k[257];

static uint32_t rng_state = 12345u;
static uint32_t rng(void)
{
  rng_state = rng_state * 1664525u + 1013904223u;
  return rng_state >> 8;
}

static void inst(arm_cfft_radix4_instance_q17 *S, int n)
{
  memset(S, 0, sizeof *S);
  S->fftLen = (uint16_t)n;
  S->log2Len = (uint8_t)(n == 1024 ? 10 : n == 4096 ? 12 : 14);
  S->bitReverseFlag = 1;
  S->pSinTab = n == 1024 ? sintab1k : n == 4096 ? sintab4k : fft16k_q17_sintab;
  S->sinMsbFrom = (uint16_t)(n == 1024 ? (FFT16K_SIN_MSB_FROM + 15) / 16
                           : n == 4096 ? (FFT16K_SIN_MSB_FROM + 3) / 4 : FFT16K_SIN_MSB_FROM);
  S->inputShift = 12;
  for (int s = 0; s < (S->log2Len / 2) - 1; s++) S->stageShift[s] = 2;
}

static int compare(int n, const char *what)
{
  int bad = 0;
  for (int i = 0; i < n; i++)
    if (c36_re(ref[i]) != lib[i].re || c36_im(ref[i]) != lib[i].im) {
      if (bad < 3) printf("  %s: bin %d bambu (%d,%d) lib (%d,%d)\n", what, i,
                          (int)c36_re(ref[i]), (int)c36_im(ref[i]), lib[i].re, lib[i].im);
      bad++;
    }
  return bad;
}

int main(void)
{
  int sizes[3] = { 1024, 4096, 16384 }, fails = 0, trials = 0;
  for (int r = 0; r <= 1024; r++) sintab4k[r] = fft16k_q17_sintab[4 * r];
  for (int r = 0; r <= 256; r++) sintab1k[r] = fft16k_q17_sintab[16 * r];

  for (int si = 0; si < 3; si++) {
    int n = sizes[si];
    arm_cfft_radix4_instance_q17 S;
    fft_q18_plan_t plan;
    inst(&S, n);
    fft_q18_plan_init(&plan, (uint32_t)n);

    for (int t = 0; t < 40; t++) {
      uint32_t ovf = 0;
      int32_t e_lib = 0, e_ref;
      /* forward input */
      for (int i = 0; i < n; i++) {
        int re, im;
        if (t < 20) {               /* 2-bit I&Q */
          static const int lv[4] = { -3, -1, 1, 3 };
          re = lv[rng() & 3]; im = lv[rng() & 3];
        } else {                    /* any integers with |x| < 8 */
          do { re = (int)(rng() % 15) - 7; im = (int)(rng() % 15) - 7; } while (re * re + im * im >= 64);
        }
        ref[i] = c36_pack(re, im);
        lib[i].re = re; lib[i].im = im;
      }
      arm_cfft_radix4_q17(&S, ref);
      fft_q18_forward(&plan, lib, &ovf);
      int bad = compare(n, "forward");
      trials++;
      if (bad || ovf) { printf("N=%d trial %d forward: %d mismatches, %u overflows\n", n, t, bad, ovf); fails++; }

      /* inverse of that spectrum (t even) or of random full-scale 18-bit data (t odd) */
      if (t & 1) {
        for (int i = 0; i < n; i++) {
          int re = (int)(rng() & 0x3FFFF) - 131072, im = (int)(rng() & 0x3FFFF) - 131072;
          ref[i] = c36_pack(re, im);
          lib[i].re = re; lib[i].im = im;
        }
      }
      uint32_t mag = bfp_q18_block_mag(lib, (uint32_t)n);
      d18_overflows = 0;
      e_ref = arm_cifft_radix4_bfp_q17(&S, ref, mag);
      ovf = 0;
      fft_q18_inverse_bfp(&plan, lib, mag, &e_lib, &ovf);
      bad = compare(n, "inverse");
      trials++;
      if (bad || e_ref != e_lib || ovf) {
        printf("N=%d trial %d inverse: %d mismatches, exp bambu %d lib %d, %u overflows\n",
               n, t, bad, e_ref, e_lib, ovf);
        fails++;
      }
    }
    printf("N = %5d: 40 forward + 40 inverse transforms compared\n", n);
  }
  printf("%d of %d transforms bit-identical to the Bambu-tested model\n", trials - fails, trials);
  return fails ? 1 : 0;
}
