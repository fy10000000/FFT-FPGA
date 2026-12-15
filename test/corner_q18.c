/*
 * corner_q18.c - runs the corner-case vectors (corner_q18.h) through the
 * library, prints a table and optionally writes the Verilog vector file.
 */
#include <stdio.h>
#include <string.h>

#include "corner_q18.h"
#include "cq18.h"
#include "twiddle_q18.h"
#include "bfly_r4_q18.h"
#include "fft_q18.h"
#include "spectrum_mul_q18.h"
#include "doppler_q18.h"
#include "noncoh_q18.h"

// Layout of each operation's row: which controls it uses, and the names of its
// inputs and outputs in the order they are stored in in[] / out[]. In the name
// lists, "|" starts a new group (printed as a column separator).
typedef struct
{
  const char *name;
  const char *formula;
  const char *ctrl_name[3]; // columns for dir, sh, tw_stage; 0 = not used
  const char *in_names;
  const char *out_names;
} corner_layout_t;

static const corner_layout_t layouts[CORNER_OP_COUNT] = {
  { "WRAP", "y = v wrapped to 18 bits (keep bits 17..0, sign-extend bit 17)",
    { 0, 0, 0 }, "v", "y" },
  { "ADD", "y = a + b (19-bit sums wrapped to 18 bits)",
    { 0, 0, 0 }, "a.re a.im | b.re b.im", "y.re y.im" },
  { "SUB", "y = a - b (19-bit differences wrapped to 18 bits)",
    { 0, 0, 0 }, "a.re a.im | b.re b.im", "y.re y.im" },
  { "MUL_NEG_J", "y = -j * a = (a.im, -a.re)",
    { 0, 0, 0 }, "a.re a.im", "y.re y.im" },
  { "MUL_POS_J", "y = +j * a = (-a.im, a.re)",
    { 0, 0, 0 }, "a.re a.im", "y.re y.im" },
  { "ROUND_SHIFT", "y = wrap18((v + 2^(sh-1)) >>> sh), v up to 37 bits",
    { 0, "sh", 0 }, "v.re v.im", "y.re y.im" },
  { "MUL", "y = wrap18(round(x * w / 2^(17+sh))), w = Q1.17 twiddle",
    { 0, "sh", 0 }, "x.re x.im | w.re w.im", "y.re y.im" },
  { "SCALE_POW2", "y = a * 2^-s (s > 0: rounded right shift, s < 0: exact left shift)",
    { 0, "s", 0 }, "a.re a.im", "y.re y.im" },
  { "TWIDDLE", "w = e^(-j 2 pi m / 16384) in Q1.17, conjugated when inverse = 1",
    { "inverse", 0, 0 }, "m", "w.re w.im" },
  { "BFLY", "radix-4 butterfly; y in memory order (y1 = z2*W^2k, y2 = z1*W^k); "
            "tw_stage 0 = last stage (no twiddles)",
    { "inverse", "sh", "tw_stage" },
    "x0.re x0.im x1.re x1.im x2.re x2.im x3.re x3.im | wk.re wk.im w2k.re w2k.im w3k.re w3k.im",
    "y0.re y0.im y1.re y1.im y2.re y2.im y3.re y3.im" },
  { "FFT_IMPULSE", "x[0] = v, other samples 0, N-point forward FFT; X0 = bin 0, Xk = every other bin",
    { 0, 0, 0 }, "N | v.re v.im", "X0.re X0.im | Xk.re Xk.im" },
  { "FFT_DC", "x[n] = v for every n, N-point forward FFT; X0 = bin 0, Xk = every other bin",
    { 0, 0, 0 }, "N | v.re v.im", "X0.re X0.im | Xk.re Xk.im" },
  { "SPEC_SHIFT", "s = max(0, bits(mag_a) + bits(mag_b) + 2 - 17)",
    { 0, 0, 0 }, "mag_a mag_b", "s" },
  { "SPEC_MUL", "y = round(a * b / 2^sh), or a * conj(b) when conj = 1",
    { "conj", "sh", 0 }, "a.re a.im | b.re b.im", "y.re y.im" },
  { "DOP_STEP", "step = round(hz * 2^32 / fs) mod 2^32, half away from zero (host side)",
    { 0, 0, 0 }, "hz fs", "step" },
  { "NCO", "w = e^(-j 2 pi phase / 2^32) in Q1.17, phase rounded to 14 bits: m = (phase + 2^17) >> 18",
    { 0, 0, 0 }, "phase", "w.re w.im" },
  { "DOP_MIX", "y = round(x * nco(phase) / 2^sh); sh 5 = FFT input scale (x 2^12), 17 = unity",
    { 0, "sh", 0 }, "x.re x.im | phase", "y.re y.im" },
  { "NONCOH_ALIGN", "new_exp = first ? pow_exp : max(acc_exp, pow_exp); acc_shift = new_exp - acc_exp, "
                    "pow_shift = new_exp - pow_exp (0 when first)",
    { "first", 0, 0 }, "acc_exp pow_exp", "acc_shift pow_shift new_exp" },
  { "NONCOH_ADD", "acc_out = (first ? 0 : rshift(acc, acc_shift)) + rshift(y.re^2 + y.im^2, pow_shift), "
                  "rshift(v, k) = (v + 2^(k-1)) >> k (unsigned)",
    { "first", 0, 0 }, "acc acc_shift | y.re y.im pow_shift", "acc_out" }
};

enum corner_print_sizes
{
  MAX_VECTORS = 256,
  MAX_COLUMNS = 40,
  MAX_LABEL   = 16,
  MAX_VALUE   = 24
};

// one printed column: a label and where its value comes from
typedef enum
{
  COL_ID, COL_OP, COL_CTRL, COL_IN, COL_OUT, COL_OVF, COL_RESULT, COL_SEP
} col_kind_t;

typedef struct
{
  col_kind_t kind;
  int index; // CTRL: 0 dir, 1 sh, 2 tw_stage; IN / OUT: index into in[] / out[]
  char label[MAX_LABEL];
  int width;
} column_t;

static cq18_t fft_buf[FFT_Q18_N_16K];
static int64_t got_all[MAX_VECTORS][CORNER_Q18_OUTPUTS];
static int ok_all[MAX_VECTORS];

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
  case CORNER_OP_DOP_STEP:
    got[0] = doppler_q18_step((int32_t)v->in[0], (uint32_t)v->in[1]);
    break;
  case CORNER_OP_NCO:
    put_c(got, 0, doppler_q18_nco((uint32_t)v->in[0]));
    break;
  case CORNER_OP_DOP_MIX:
  {
    cq18_t y;
    // one sample of the array mixer (n = 1, step = 0): exercises doppler_q18_mix itself
    (void)doppler_q18_mix(&(cq18_t){ (q18_t)v->in[0], (q18_t)v->in[1] }, &y, 1u,
                          (uint32_t)v->in[2], 0u, (uint32_t)v->sh, ovf);
    put_c(got, 0, y);
    break;
  }
  case CORNER_OP_NONCOH_ALIGN:
  {
    uint32_t acc_shift, pow_shift;
    got[2] = noncoh_q18_align((int32_t)v->in[0], (int32_t)v->in[1], v->dir, &acc_shift, &pow_shift);
    got[0] = acc_shift;
    got[1] = pow_shift;
    break;
  }
  case CORNER_OP_NONCOH_ADD:
    got[0] = (int64_t)noncoh_q18_add((uint64_t)v->in[0], (uint32_t)v->in[1], in_c(v, 1),
                                     (uint32_t)v->in[4], v->dir);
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
    fft_q18_forward(&plan, fft_buf, ovf);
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

// Appends one column to cols[]; returns the new count.
static int add_column(column_t *cols, int n, col_kind_t kind, int index, const char *label, int len)
{
  if (n >= MAX_COLUMNS)
  {
    return n;
  }
  cols[n].kind = kind;
  cols[n].index = index;
  snprintf(cols[n].label, MAX_LABEL, "%.*s", len, label);
  cols[n].width = (int)strlen(cols[n].label);
  return n + 1;
}

// Adds a column per name in a space-separated list ("|" adds a separator).
static int add_named_columns(column_t *cols, int n, col_kind_t kind, const char *names)
{
  const char *p = names;
  int index = 0;

  while (*p != '\0')
  {
    const char *start;
    while (*p == ' ')
    {
      p++;
    }
    start = p;
    while (*p != ' ' && *p != '\0')
    {
      p++;
    }
    if (p == start)
    {
      break;
    }
    if (p - start == 1 && *start == '|')
    {
      n = add_column(cols, n, COL_SEP, 0, "|", 1);
    }
    else
    {
      n = add_column(cols, n, kind, index++, start, (int)(p - start));
    }
  }
  return n;
}

// The columns of one operation: id op [controls] | inputs | outputs | ovf [result]
static int build_columns(const corner_layout_t *layout, int with_result, column_t *cols)
{
  int n = 0;
  int c;

  n = add_column(cols, n, COL_ID, 0, "id", 2);
  n = add_column(cols, n, COL_OP, 0, "op", 2);
  for (c = 0; c < 3; c++)
  {
    if (layout->ctrl_name[c] != 0)
    {
      n = add_column(cols, n, COL_CTRL, c, layout->ctrl_name[c], (int)strlen(layout->ctrl_name[c]));
    }
  }
  n = add_column(cols, n, COL_SEP, 0, "|", 1);
  n = add_named_columns(cols, n, COL_IN, layout->in_names);
  n = add_column(cols, n, COL_SEP, 0, "|", 1);
  n = add_named_columns(cols, n, COL_OUT, layout->out_names);
  n = add_column(cols, n, COL_SEP, 0, "|", 1);
  n = add_column(cols, n, COL_OVF, 0, "ovf", 3);
  if (with_result)
  {
    n = add_column(cols, n, COL_RESULT, 0, "result", 6);
  }
  return n;
}

// Text of one cell. values = the vector's expected out[] (or the library's).
static void cell_text(const column_t *col, uint32_t id, const corner_q18_vector_t *v,
                      const int64_t *outs, int ok, char *buf)
{
  int32_t ctrl[3];

  ctrl[0] = v->dir;
  ctrl[1] = v->sh;
  ctrl[2] = v->tw_stage;
  switch (col->kind)
  {
  case COL_ID:     snprintf(buf, MAX_VALUE, "%u", (unsigned)id); break;
  case COL_OP:     snprintf(buf, MAX_VALUE, "%s", layouts[v->op].name); break;
  case COL_CTRL:   snprintf(buf, MAX_VALUE, "%d", (int)ctrl[col->index]); break;
  case COL_IN:     snprintf(buf, MAX_VALUE, "%lld", (long long)v->in[col->index]); break;
  case COL_OUT:    snprintf(buf, MAX_VALUE, "%lld", (long long)outs[col->index]); break;
  case COL_OVF:    snprintf(buf, MAX_VALUE, "%d", (int)v->ovf); break;
  case COL_RESULT: snprintf(buf, MAX_VALUE, "%s", ok ? "PASS" : "FAIL"); break;
  default:         snprintf(buf, MAX_VALUE, "|"); break;
  }
}

static void print_row(FILE *fp, const char *lead, const column_t *cols, int ncols,
                      uint32_t id, const corner_q18_vector_t *v, const int64_t *outs, int ok,
                      int header)
{
  char buf[MAX_VALUE];
  int c;

  fputs(lead, fp);
  for (c = 0; c < ncols; c++)
  {
    if (header)
    {
      snprintf(buf, MAX_VALUE, "%s", cols[c].label);
    }
    else
    {
      cell_text(&cols[c], id, v, outs, ok, buf);
    }
    if (cols[c].kind == COL_OP)
    {
      fprintf(fp, " %-*s", cols[c].width, buf); // names left-aligned
    }
    else
    {
      fprintf(fp, " %*s", cols[c].width, buf);
    }
  }
}

// One section: every vector of one operation, under a header naming the columns.
static void write_section(FILE *fp, corner_q18_op_t op, int with_result)
{
  const corner_layout_t *layout = &layouts[op];
  column_t cols[MAX_COLUMNS];
  char buf[MAX_VALUE];
  int ncols = build_columns(layout, with_result, cols);
  uint32_t i;
  int c, any = 0;

  // column widths: the widest of the label and every value in this section
  for (i = 0u; i < corner_q18_vector_count; i++)
  {
    const corner_q18_vector_t *v = &corner_q18_vectors[i];
    if (v->op != op)
    {
      continue;
    }
    any = 1;
    for (c = 0; c < ncols; c++)
    {
      int len;
      cell_text(&cols[c], i, v, v->out, ok_all[i], buf);
      len = (int)strlen(buf);
      if (len > cols[c].width)
      {
        cols[c].width = len;
      }
    }
  }
  if (!any)
  {
    return;
  }

  fprintf(fp, "#\n# ==== %s (op %d): %s\n", layout->name, (int)op, layout->formula);
  print_row(fp, "#", cols, ncols, 0u, 0, 0, 0, 1);
  fputs("\n", fp);
  for (i = 0u; i < corner_q18_vector_count; i++)
  {
    const corner_q18_vector_t *v = &corner_q18_vectors[i];
    if (v->op != op)
    {
      continue;
    }
    print_row(fp, " ", cols, ncols, i, v, v->out, ok_all[i], 0);
    fprintf(fp, "   # %s\n", v->why);
    if (with_result && !ok_all[i])
    {
      fputs("#  library gave:", fp);
      for (c = 0; c < ncols; c++)
      {
        if (cols[c].kind == COL_OUT)
        {
          fprintf(fp, " %s=%lld", cols[c].label, (long long)got_all[i][cols[c].index]);
        }
      }
      fputs("\n", fp);
    }
  }
}

static void write_file_header(FILE *fp)
{
  fputs("# fft_q18_r4 complex q18 corner-case vectors (generated by: fft_q18_r4 corner <file>)\n"
        "#\n"
        "# One section per operation. Each section starts with a line\n"
        "#   # ==== NAME (op N): what the operation computes\n"
        "# and a header line naming every column of that section. Each data line is\n"
        "#   id op [controls] | inputs | outputs | ovf   # why this case matters\n"
        "# - all numbers are signed decimal; complex values are written re then im\n"
        "# - inputs are what to drive into the RTL, outputs are the expected results\n"
        "#   (compare bit for bit); ovf = 1 means the case deliberately overflows\n"
        "# - lines starting with '#' are comments; text after '#' on a data line is a\n"
        "#   comment\n"
        "# - read a data line with $sscanf: first \"%d %s\" for id and op, then the\n"
        "#   op's own format, e.g. SPEC_MUL: \"%d %s %d %d | %d %d | %d %d | %d %d | %d\"\n"
        "#   (id op conj sh | a.re a.im | b.re b.im | y.re y.im | ovf)\n", fp);
}

int corner_q18_run(const char *vector_path)
{
  FILE *fp = 0;
  uint32_t i;
  int failures = 0;
  int k, op;

  if (corner_q18_vector_count > (uint32_t)MAX_VECTORS)
  {
    printf("too many corner vectors (%u, max %d)\n", (unsigned)corner_q18_vector_count,
           (int)MAX_VECTORS);
    return 1;
  }

  // run every vector first
  for (i = 0u; i < corner_q18_vector_count; i++)
  {
    const corner_q18_vector_t *v = &corner_q18_vectors[i];
    uint32_t ovf = 0u;
    int ok = evaluate(v, got_all[i], &ovf);

    for (k = 0; k < CORNER_Q18_OUTPUTS; k++)
    {
      if (got_all[i][k] != v->out[k])
      {
        ok = 0;
      }
    }
    if ((ovf != 0u) != (v->ovf != 0))
    {
      ok = 0;
    }
    ok_all[i] = ok;
    if (!ok)
    {
      failures++;
    }
  }

  // console: same layout as the file, plus a result column
  printf("complex q18 corner cases: %u vectors (expected values from an independent model)\n",
         (unsigned)corner_q18_vector_count);
  for (op = 0; op < (int)CORNER_OP_COUNT; op++)
  {
    write_section(stdout, (corner_q18_op_t)op, 1);
  }

  if (vector_path != 0)
  {
    if (fopen_s(&fp, vector_path, "w") != 0)
    {
      printf("cannot write %s\n", vector_path);
      return 1;
    }
    write_file_header(fp);
    for (op = 0; op < (int)CORNER_OP_COUNT; op++)
    {
      write_section(fp, (corner_q18_op_t)op, 0);
    }
    fclose(fp);
    printf("vector file written: %s\n", vector_path);
  }
  printf("%u of %u corner vectors passed\n", (unsigned)(corner_q18_vector_count - (uint32_t)failures),
         (unsigned)corner_q18_vector_count);
  return failures;
}
