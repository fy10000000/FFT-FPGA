/*
 * fft_q18.c - stage sequencing for the forward and inverse transforms
 *             (fft_q18.h). Forward and inverse share one stage engine, as a
 *             shared Verilog core would.
 */
#include "fft_q18.h"
#include "agu_r4_q18.h"
#include "bfly_r4_q18.h"
#include "bfp_q18.h"
#include "bitrev_q18.h"
#include "twiddle_q18.h"

void fft_q18_default_schedule(fft_q18_schedule_t *schedule, uint32_t stages)
{
  uint32_t s;

  schedule->input_shift = 12u;
  for (s = 0u; s < (uint32_t)FFT_Q18_MAX_STAGES; s++)
  {
    schedule->stage_shift[s] = (s + 1u < stages) ? 2u : 0u;
  }
  schedule->last_shift = 0u;
}

fft_q18_result_t fft_q18_plan_init(fft_q18_plan_t *plan, uint32_t n)
{
  uint32_t log2n = 0u;

  if (plan == 0)
  {
    return FFT_Q18_ERR_ARG;
  }
  while (log2n < 31u && (1u << log2n) < n)
  {
    log2n++;
  }
  if ((1u << log2n) != n || (log2n & 1u) != 0u ||
      log2n < (uint32_t)FFT_Q18_MIN_LOG2 || log2n > (uint32_t)FFT_Q18_MAX_LOG2)
  {
    return FFT_Q18_ERR_SIZE;
  }
  plan->n = n;
  plan->log2n = log2n;
  plan->stages = log2n / 2u;
  fft_q18_default_schedule(&plan->schedule, plan->stages);
  return FFT_Q18_OK;
}

int32_t fft_q18_forward_gain_log2(const fft_q18_plan_t *plan)
{
  int32_t g = (int32_t)plan->schedule.input_shift - (int32_t)plan->schedule.last_shift;
  uint32_t s;

  for (s = 0u; s + 1u < plan->stages; s++)
  {
    g -= (int32_t)plan->schedule.stage_shift[s];
  }
  return g;
}

uint32_t fft_q18_stage(const fft_q18_plan_t *plan, cq18_t *buf, uint32_t stage,
                       fft_q18_dir_t dir, int32_t pre_shift, uint32_t post_shift,
                       uint32_t *ovf)
{
  uint32_t twiddle_stage = (stage + 1u < plan->stages) ? 1u : 0u;
  uint32_t mag = 0u;
  uint32_t b;
  uint32_t r;

  for (b = 0u; b < plan->n / 4u; b++)
  {
    agu_r4_q18_addr_t addr;
    cq18_t x[4];
    cq18_t w[3];
    cq18_t y[4];

    agu_r4_q18(plan->log2n, stage, b, &addr);

    for (r = 0u; r < 4u; r++)
    {
      x[r] = cq18_scale_pow2(buf[addr.idx[r]], pre_shift, ovf);
    }
    for (r = 0u; r < 3u; r++)
    {
      w[r] = twiddle_q18_get(addr.tw[r], dir);
    }

    bfly_r4_q18(x, w, dir, post_shift, twiddle_stage, y, ovf);

    for (r = 0u; r < 4u; r++)
    {
      buf[addr.idx[r]] = y[r];
      mag = bfp_q18_mag_update(mag, y[r]);
    }
  }
  return mag;
}

// Forward schedule; apply_input_shift = 0 when the caller already scaled the
// input by 2^input_shift (fft_q18_forward_prescaled).
static fft_q18_result_t forward_run(const fft_q18_plan_t *plan, cq18_t *buf, int apply_input_shift,
                                    uint32_t *ovf)
{
  uint32_t s;

  if (plan == 0 || buf == 0 || plan->stages == 0u)
  {
    return FFT_Q18_ERR_ARG;
  }
  for (s = 0u; s < plan->stages; s++)
  {
    int32_t pre = (s == 0u && apply_input_shift) ? -(int32_t)plan->schedule.input_shift : 0;
    uint32_t post = (s + 1u < plan->stages) ? plan->schedule.stage_shift[s]
                                            : plan->schedule.last_shift;
    fft_q18_stage(plan, buf, s, FFT_Q18_FORWARD, pre, post, ovf);
  }
  bitrev_q18_permute(buf, plan->log2n);
  return FFT_Q18_OK;
}

fft_q18_result_t fft_q18_forward(const fft_q18_plan_t *plan, cq18_t *buf, uint32_t *ovf)
{
  return forward_run(plan, buf, 1, ovf);
}

fft_q18_result_t fft_q18_forward_prescaled(const fft_q18_plan_t *plan, cq18_t *buf, uint32_t *ovf)
{
  return forward_run(plan, buf, 0, ovf);
}

fft_q18_result_t fft_q18_inverse_bfp(const fft_q18_plan_t *plan, cq18_t *buf, uint32_t in_mag,
                                     int32_t *exponent, uint32_t *ovf)
{
  uint32_t mag = in_mag;
  int32_t e = 0;
  uint32_t s;

  if (plan == 0 || buf == 0 || exponent == 0 || plan->stages == 0u)
  {
    return FFT_Q18_ERR_ARG;
  }
  for (s = 0u; s < plan->stages; s++)
  {
    int32_t shift = bfp_q18_stage_shift(mag);
    e += shift;
    mag = fft_q18_stage(plan, buf, s, FFT_Q18_INVERSE, shift, 0u, ovf);
  }
  bitrev_q18_permute(buf, plan->log2n);
  *exponent = e;
  return FFT_Q18_OK;
}
