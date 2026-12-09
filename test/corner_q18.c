/*
 * corner_q18.c - runs the corner-case vectors (corner_q18.h) through the
 * library, prints a table and optionally writes the Verilog vector file.
 */
#include <stdio.h>

#include "corner_q18.h"
#include "cq18.h"
#include "twiddle_q18.h"
#include "bfly_r4_q18.h"
#include "fft_q18.h"
#include "spectrum_mul_q18.h"

static const char *const op_name[CORNER_OP_COUNT] = {
  "WRAP", "ADD", "SUB", "MUL_NEG_J", "MUL_POS_J", "ROUND_SHIFT",
  "MUL", "SCALE_POW2", "TWIDDLE", "BFLY", "FFT_IMPULSE", "FFT_DC",
  "SPEC_SHIFT", "SPEC_MUL"
};

// how many in[] / out[] fields each op uses (for printing)
static const int op_inputs[CORNER_OP_COUNT]  = { 1, 4, 4, 2, 2, 2, 4, 2, 1, 14, 3, 3, 2, 4 };
static const int op_outputs[CORNER_OP_COUNT] = { 1, 2, 2, 2, 2, 2, 2, 2, 2, 8, 2, 4, 1, 2 };

static cq18_t fft_buf[FFT_Q18_N_16K];

static cq18_t in_c(const corner_q18_vector_t *v, int k)
{
  cq18_t c;
  c.re = (q18_t)v->in[2 * k];
  c.im = (q18_t)v->in[2 * k + 1];
  return c;
}

static void put_c(int64_t *out, int k, cq18_t c)
{
  out[2 * k] = c.re;
  out[2 * k + 1] = c.im;
}

// Runs one vector; fills got[] and *ovf. Returns 0 if the vector is malformed.
static int evaluate(const corner_q18_vector_t *v, int64_t got[CORNER_Q18_OUTPUTS], uint32_t *ovf)
{
  fft_q18_dir_t dir = v->dir ? FFT_Q18_INVERSE : FFT_Q18_FORWARD;
  int k;

  for (k = 0; k < CORNER_Q18_OUTPUTS; k++)
  {
    got[k] = 0;
  }
  switch (v->op)
  {
  case CORNER_OP_WRAP:
    got[0] = q18_wrap(v->in[0], ovf);
    break;
  case CORNER_OP_ADD:
    put_c(got, 0, cq18_add(in_c(v, 0), in_c(v, 1), ovf));
    break;
  case CORNER_OP_SUB:
    put_c(got, 0, cq18_sub(in_c(v, 0), in_c(v, 1), ovf));
    break;
  case CORNER_OP_MUL_NEG_J:
    put_c(got, 0, cq18_mul_neg_j(in_c(v, 0), ovf));
    break;
  case CORNER_OP_MUL_POS_J:
    put_c(got, 0, cq18_mul_pos_j(in_c(v, 0), ovf));
    break;
  case CORNER_OP_ROUND_SHIFT:
    got[0] = q18_round_shift(v->in[0], (uint32_t)v->sh, ovf);
    got[1] = q18_round_shift(v->in[1], (uint32_t)v->sh, ovf);
    break;
  case CORNER_OP_MUL:
    put_c(got, 0, cq18_mul(in_c(v, 0), in_c(v, 1), (uint32_t)v->sh, ovf));
    break;
  case CORNER_OP_SCALE_POW2:
    put_c(got, 0, cq18_scale_pow2(in_c(v, 0), v->sh, ovf));
    break;
  case CORNER_OP_TWIDDLE:
    put_c(got, 0, twiddle_q18_get((uint32_t)v->in[0], dir));
    break;
  case CORNER_OP_BFLY:
  {
    cq18_t x[4], w[3], y[4];
    for (k = 0; k < 4; k++)
    {
      x[k] = in_c(v, k);
    }
    for (k = 0; k < 3; k++)
    {
      w[k] = in_c(v, 4 + k);
    }
    bfly_r4_q18(x, w, dir, (uint32_t)v->sh, (uint32_t)v->tw_stage, y, ovf);
    for (k = 0; k < 4; k++)
    {
      put_c(got, k, y[k]);
    }
    break;
  }
  case CORNER_OP_SPEC_SHIFT:
    got[0] = spectrum_mul_q18_shift((uint32_t)v->in[0], (uint32_t)v->in[1]);
    break;
  case CORNER_OP_SPEC_MUL:
    put_c(got, 0, cq18_mul_shift(in_c(v, 0), in_c(v, 1),
                                 v->dir ? SPECTRUM_MUL_CONJ_B : SPECTRUM_MUL_PLAIN,
                                 (uint32_t)v->sh, ovf));
    break;
  case CORNER_OP_FFT_IMPULSE:
  case CORNER_OP_FFT_DC:
  {
    fft_q18_plan_t plan;
    uint32_t n = (uint32_t)v->in[0], i, mismatched_bins = 0u;
    cq18_t val = cq18_make((int32_t)v->in[1], (int32_t)v->in[2], 0);
    cq18_t zero = cq18_make(0, 0, 0);
    if (fft_q18_plan_init(&plan, n) != FFT_Q18_OK)
    {
      return 0;
    }
    for (i = 0u; i < n; i++)
    {
      fft_buf[i] = (v->op == CORNER_OP_FFT_DC || i == 0u) ? val : zero;
    }
    (void)fft_q18_forward(&plan, fft_buf, ovf);
    // report bin 0 and bin 1; count any other bin that differs from bin 1
    put_c(got, 0, fft_buf[0]);
    put_c(got, 1, fft_buf[1]);
    for (i = 2u; i < n; i++)
    {
      if (fft_buf[i].re != fft_buf[1].re || fft_buf[i].im != fft_buf[1].im)
      {
        mismatched_bins++;
      }
    }
    if (mismatched_bins != 0u)
    {
      printf("      %u bins differ from bin 1\n", (unsigned)mismatched_bins);
      got[2] = got[2] + 1; // force a mismatch
    }
    break;
  }
  default:
    return 0;
  }
  return 1;
}

static void print_values(const int64_t *vals, int count, int as_pairs)
{
  int k;
  for (k = 0; k < count; k++)
  {
    if (as_pairs && (k & 1) == 0)
    {
      printf(" (");
    }
    printf("%s%lld", (as_pairs && (k & 1)) ? "," : (as_pairs ? "" : " "), (long long)vals[k]);
    if (as_pairs && (k & 1))
    {
      printf(")");
    }
  }
}

int corner_q18_run(const char *vector_path)
{
  FILE *fp = 0;
  uint32_t i;
  int failures = 0;
  int k;

  if (vector_path != 0)
  {
    if (fopen_s(&fp, vector_path, "w") != 0)
    {
      printf("cannot write %s\n", vector_path);
      return 1;
    }
    fprintf(fp, "# fft_q18_r4 complex q18 corner-case vectors (see test/corner_q18.h)\n");
    fprintf(fp, "# fields: id op dir sh tw_stage in0..in13 out0..out7 ovf  (signed decimal)\n");
    fprintf(fp, "# op: 0 WRAP 1 ADD 2 SUB 3 MUL_NEG_J 4 MUL_POS_J 5 ROUND_SHIFT 6 MUL 7 SCALE_POW2\n");
    fprintf(fp, "#     8 TWIDDLE 9 BFLY 10 FFT_IMPULSE 11 FFT_DC 12 SPEC_SHIFT 13 SPEC_MUL\n");
  }

  printf("complex q18 corner cases: %u vectors (expected values from an independent model)\n",
         (unsigned)corner_q18_vector_count);
  printf("  id  op           dir sh  inputs -> expected outputs  [18-bit hex]  ovf  result\n");

  for (i = 0u; i < corner_q18_vector_count; i++)
  {
    const corner_q18_vector_t *v = &corner_q18_vectors[i];
    int64_t got[CORNER_Q18_OUTPUTS];
    uint32_t ovf = 0u;
    int ok = evaluate(v, got, &ovf);
    int pairs = (v->op != CORNER_OP_WRAP && v->op != CORNER_OP_TWIDDLE &&
                 v->op != CORNER_OP_FFT_IMPULSE && v->op != CORNER_OP_FFT_DC &&
                 v->op != CORNER_OP_SPEC_SHIFT);

    for (k = 0; k < CORNER_Q18_OUTPUTS; k++)
    {
      if (got[k] != v->out[k])
      {
        ok = 0;
      }
    }
    if ((ovf != 0u) != (v->ovf != 0))
    {
      ok = 0;
    }
    if (!ok)
    {
      failures++;
    }

    printf("  %2u  %-12s %d  %2d ", (unsigned)i, op_name[v->op], (int)v->dir, (int)v->sh);
    print_values(v->in, op_inputs[v->op], pairs);
    printf(" ->");
    print_values(v->out, op_outputs[v->op], op_outputs[v->op] > 1);
    printf("  [");
    for (k = 0; k < op_outputs[v->op]; k++)
    {
      printf("%s%05llX", k ? " " : "", (unsigned long long)((uint64_t)v->out[k] & 0x3FFFFu));
    }
    printf("]  %d  %s\n", (int)v->ovf, ok ? "PASS" : "FAIL");
    printf("      %s\n", v->why);
    if (!ok)
    {
      printf("      library gave:");
      print_values(got, op_outputs[v->op], op_outputs[v->op] > 1);
      printf("  ovf count %u\n", (unsigned)ovf);
    }

    if (fp != 0)
    {
      fprintf(fp, "# %s\n%u %d %d %d %d", v->why, (unsigned)i, (int)v->op, (int)v->dir,
              (int)v->sh, (int)v->tw_stage);
      for (k = 0; k < CORNER_Q18_INPUTS; k++)
      {
        fprintf(fp, " %lld", (long long)v->in[k]);
      }
      for (k = 0; k < CORNER_Q18_OUTPUTS; k++)
      {
        fprintf(fp, " %lld", (long long)v->out[k]);
      }
      fprintf(fp, " %d\n", (int)v->ovf);
    }
  }

  if (fp != 0)
  {
    fclose(fp);
    printf("vector file written: %s\n", vector_path);
  }
  printf("%u of %u corner vectors passed\n", (unsigned)(corner_q18_vector_count - (uint32_t)failures),
         (unsigned)corner_q18_vector_count);
  return failures;
}
