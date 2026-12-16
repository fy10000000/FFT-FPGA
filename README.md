# fft_q18_r4: 18-bit fixed-point radix-4 FFT/IFFT (1K, 4K, 16K), written in C for porting to Verilog

This is a standalone Visual Studio 2022 C project (C11, x64). It contains a
modular 18-bit radix-4 forward and inverse FFT for 1024, 4096 and 16384 points,
plus a four-tone test program modelled on the `DO_Q15_RADIX4` case in
`CMSIS.cpp`.

- **No macros.** The C sources contain no `#define`, `#if` or other
  conditional compilation, and use no library macros (`NULL`, `M_PI`,
  `assert`, `true`/`false`). Constants are `enum`s or `static const`; headers
  use `#pragma once`. The project defines no preprocessor symbols.
- **Bit-exact with the tested design.** Every result is bit-identical to the
  18-bit C model in `bambu_fft16k_q17`, which the `ors_fidelity` test compared
  against the float acquisition on recorded 2-bit I&Q data. See
  [Verification](#verification).

## Build and run

Open `fft_q18_r4.sln` in Visual Studio 2022 and build, or from a command line:

```powershell
& "C:\Program Files\Microsoft Visual Studio\2022\Community\MSBuild\Current\Bin\MSBuild.exe" fft_q18_r4.sln -p:Configuration=Release -p:Platform=x64
```
```powershell
.\bin\Release\fft_q18_r4.exe
```
```powershell
.\bin\Release\fft_q18_r4.exe dump 4096 (must be 1024 , 4096 or 16384)
```
```powershell
.\bin\Release\fft_q18_r4.exe corner rtl\corner_q18_vectors.txt (2nd path is optional to over-ride)
```
```powershell
.\bin\Release\fft_q18_r4.exe gps prn chips cno pad   (pad is optional for 4092 samples + 0000; otherwise fully populated 4096)
```
```powershell
.\bin\Release\fft_q18_r4.exe doppler 1 500 3200
```

- The first run executes all tests: the six four-tone cases, the GPS
  correlation test at 4.096 MHz and the Doppler search without noise and at
  40 dB-Hz, and the real-recording GPS and Galileo tests. Exit code 0 means
  every case passed (11 of 11).
- `ors_gps` and `ors_gal` run GPS (11 PRNs) or Galileo E1-B (10 PRNs)
  acquisition on the embedded real recording `G_2025_09_03_23_04_22.ors` and
  compare the results with `read_ors()`. See
  [Real recording](#real-recording-gps-and-galileo-acquisition-compared-with-read_ors).
- `doppler [prn] [chips] [hz] [cn0] [epochs]` runs the Doppler search test:
  21 hypotheses from −5 to +5 kHz in 500 Hz steps, with `epochs` 1 ms
  correlations summed non-coherently. The defaults are PRN 1, a 500-chip
  delay, +3200 Hz, no noise and 4 epochs; `hz` must be within ±5000 and
  `epochs` 1 to 8. See
  [Doppler search test](#doppler-search-test).
- `gps [prn] [chips] [cn0] [4096|pad]` runs the GPS correlation test. The
  defaults are PRN 1, a 500-chip delay, no noise and 4.096 MHz sampling.
  - `cn0` in dB-Hz adds noise.
  - `pad` selects 4 samples per chip zero-padded to 4096, as `read_ors()`
    does. It reports 501 chips for a 500-chip delay; see
    [GPS correlation test](#gps-correlation-test).
- `dump N` prints `rad4_q18[i] , freq , |X|` for bins 0 to N/2−1, in the same
  layout as the CMSIS `rad4_q15[...]` printout.
- `corner [file]` runs the complex-q18 corner cases and, if a file is given,
  writes them as a vector file for Verilog testbenches. Exit code 0 means all
  passed. See [Corner cases for Verilog testbenches](#corner-cases-for-verilog-testbenches).

## Files and their Verilog modules

| C module | Purpose | Verilog counterpart |
|---|---|---|
| `src/q18.h/.c` | Scalar operations: wrap to 18 bits, round-half-up shift, arithmetic shift, add, sub, negate, abs | Leaf expressions (`>>>`, sized assignments) |
| `src/cq18.h/.c` | `cq18_t` complex type; complex add/sub, ×(±j), round, 18×18 complex multiply | Complex adder; complex multiplier (4 DSP blocks) |
| `src/twiddle_q18.h/.c`, `src/twiddle_q18_rom_table.c` | Quarter-wave Q1.17 sine ROM (4097 × 18 bits) and its lookup | ROM loaded with `$readmemh("twiddle_q18_rom.mem")`, plus quadrant muxes |
| `src/agu_r4_q18.h/.c` | Data and twiddle addresses for butterfly *b* of stage *s* | Counter with shift/mask logic |
| `src/bfly_r4_q18.h/.c` | Radix-4 DIF butterfly | Butterfly datapath |
| `src/bfp_q18.h/.c` | Block magnitude (OR of \|re\|, \|im\|) and stage shift | OR-reduce register and priority encoder |
| `src/bitrev_q18.h/.c` | Bit-reversed output order | Address wiring (no pass is needed in hardware) |
| `src/fft_q18.h/.c` | Plan, schedule, stage engine, forward and inverse transforms | Top-level FSM. Forward and inverse share one stage engine. |
| `src/fft_q18_dir.h` | Direction enum | 1-bit `inverse` input |
| `src/spectrum_mul_q18.h/.c` | `cq18_spectrum_mul`: point-by-point product of two spectra (optionally conjugating b), with one block shift | One complex multiplier, a shift chosen per block, an OR-reduce register |
| `src/doppler_q18.h/.c` | Doppler wipe-off: NCO (32-bit phase accumulator into the twiddle ROM) and complex mixer for a `cq18_t` array | Phase accumulator, second read port on the twiddle ROM, one complex multiplier |
| `src/noncoh_q18.h/.c` | Non-coherent integration: sums \|corr\|² of several epochs into a block-floating-point accumulator | Two squarers, two rounding right shifters, an adder and an accumulator RAM (38 bits for 4 epochs) |
| `test/main.c` | Four-tone test, CMSIS-style dump, and the `corner`, `gps` and `doppler` options | Testbench stimulus |
| `test/gps_ca_code.h/.c` | GPS C/A code generator, adapted from `getCode()` in `gnss_codes.c` | — |
| `test/gps_corr_test.h/.c` | GPS code-phase test (FFT, spectrum multiply, inverse FFT), the Doppler search test, and the GPS and Galileo real-recording tests (the header embeds 50 ms of `G_2025_09_03_23_04_22.ors`) | — |
| `test/gal_e1b_code.h/.c` | Galileo E1-B primary codes (copied from `gnss_codes.h`) and the BOC(1,1) replica, as `GetE1BCode()` | — |
| `test/ref_fft_double.*` | Double-precision reference FFT | — |
| `test/corner_q18.h/.c`, `test/corner_q18_vectors.c` | Corner-case vectors and the `corner` option | Unit-level testbench vectors |
| `rtl/twiddle_q18_rom.mem` | ROM contents (18-bit hex) | `$readmemh` file |
| `rtl/corner_q18_vectors.txt` | The corner vectors as text (written by `corner`) | Read by the testbench with `$fgets`/`$sscanf` |
| `tools/gen_corner_vectors.py` | Generates `corner_q18_vectors.c`, computing the expected values with an independent Python model | — |
| `tools/gen_twiddle_rom.py` | Rebuilds the ROM `.c` and `.mem` from the Bambu table, and checks them against a double-precision recomputation | — |
| `tools/gen_vs_project.py` | Regenerates the `.sln`, `.vcxproj` and `.filters` files | — |
| `verify/xcheck.c`, `build_xcheck.bat` | Bit-exactness check against the Bambu model. It is outside the VS project because the Bambu sources use macros. | — |

## Inputs and outputs

### Types
- **`q18_t`**: an 18-bit two's-complement value (−131072 to 131071), stored
  in an `int32_t` and always sign-extended.
- **`cq18_t`**: `{q18_t re; q18_t im;}`, one 36-bit memory word.
- **Buffers**: N `cq18_t` values, transformed in place. Input and output are
  both in natural order.

### `fft_q18_plan_init(&plan, n)`
- **Input:** `n` = 1024, 4096 or 16384. Any power of 4 from 16 to 16384 is
  also accepted.
- **Output:** the plan, holding the size, the number of stages and the default
  schedule.
- **Returns:** `FFT_Q18_OK`, `FFT_Q18_ERR_SIZE` or `FFT_Q18_ERR_ARG`.

### `fft_q18_forward(&plan, buf, &ovf)`
- **Input:** `buf[n]` holds integer samples with complex magnitude
  **|x| < 8**, for example 2-bit ADC codes ±1, ±3 on I and Q.
- **Output:** `buf[k]` = 2^g · Σ x[n] e^(−j2πnk/N), where g comes from
  `fft_q18_forward_gain_log2()`: g = 4 (×16) at 1K, 2 (×4) at 4K, 0 (×1) at 16K.
- **`ovf`:** the number of 18-bit wraps that changed a value. Pass `0` to
  ignore it.

### `fft_q18_inverse_bfp(&plan, buf, in_mag, &e, &ovf)`
- **Input:**
  - `buf[n]`: any 18-bit spectrum.
  - `in_mag`: at least the block magnitude of the input, i.e.
    `bfp_q18_block_mag(buf, n)`, or an OR of |re| and |im| accumulated by the
    stage that produced the data.
- **Output:** `buf[n]` = y, with y[n]·2^e = Σ X[k] e^(+j2πnk/N). There is no
  1/N factor.

### `fft_q18_stage(...)`
One radix-4 pass over the buffer. It is exposed so a testbench can compare the
hardware against the C model stage by stage. fft_q18_stage uses agu_r4_q18, cq18_scale_pow2,
twiddle_q18_get, bfly_r4_q18 and bfp_q18_mag_update. Those in turn, use q18 math functions or
twiddle_q18_rom_table.c. The final answer is recovered via bitrev_q18_permute.

### `cq18_spectrum_mul(a, b, n, mode, out, &s, &ovf)`
Multiplies two spectra point by point, for fast convolution or correlation.
- **Input:** `a[n]` and `b[n]`, any 18-bit values. `mode` is
  `SPECTRUM_MUL_PLAIN` (a·b, for convolution) or `SPECTRUM_MUL_CONJ_B`
  (a·conj(b), for correlation).
- **Output:**
  - `out[n]` = the product · 2^−s, rounded once. `out` may be the same array
    as `a` or `b`.
  - `*s` is the block shift applied: s = max(0, bits(mag_a) + bits(mag_b) + 2 − 17),
    where `mag` is the OR of every |re| and |im|. This is the same formula
    `ors_fidelity` used on the recordings.
  - **Returns** the block magnitude of `out`, ready to pass to
    `fft_q18_inverse_bfp`.
- **Why it can't overflow:** every output component is below 2^16 before
  wrapping, for any inputs.
- **Recovering the result:** with forward gain g (2 at 4K) and inverse
  exponent e,
  - circular convolution (a ⊛ b)[m] = y[m] · 2^(e + s − 2g) / N
  - correlation Σₗ a[l+m]·conj(b[l]) = y[m] · 2^(e + s − 2g) / N
- **Element operation:** `cq18_mul_shift(a, b, mode, s, &ovf)`, which is one
  complex multiplier.
- **Why not `cq18_mul`:** it always divides by 2^17 because it treats one
  operand as a Q1.17 twiddle. In the GPS test that loses about 32 dB (20.6 dB
  vs 52.4 dB SNR).

### `doppler_q18_mix(in, out, n, phase0, step, shift, &ovf)`
Removes a carrier (Doppler) offset from a block of samples, one hypothesis
per call.
- **Computes:** out[i] = round(in[i] · W_i / 2^shift), where W_i is the
  Q1.17 NCO value ≈ 2^17 · e^(−j2π·phase_i/2^32) and
  phase_i = phase0 + i·step (mod 2^32).
- **Input:**
  - `in[n]`: samples, for example 2-bit I/Q. `out` may be the same array.
  - `phase0`: phase of the first sample (2^32 = one cycle).
  - `step`: from `doppler_q18_step(f_h, fs_hz)` = round(f_h · 2^32 / fs).
    Mixing with the step for f_h removes a carrier at +f_h.
  - `shift`: `DOPPLER_Q18_SHIFT_FFT_IN` (5) or `DOPPLER_Q18_SHIFT_UNITY` (17).
- **Output:** `out[n]`. **Returns** phase0 + n·step, so a following block can
  continue without a phase jump.
- **Use `DOPPLER_Q18_SHIFT_FFT_IN` before an FFT.** It gives in·W·2^12, the
  value the FFT would have after its own 2^12 input shift, and keeps 12
  fraction bits of the rotation. Feed it to the new
  `fft_q18_forward_prescaled()`, which is `fft_q18_forward()` without that
  input shift. At zero Doppler this pair is bit-identical to
  `fft_q18_forward()`. With `SHIFT_UNITY`, 2-bit samples are rounded back to
  integers, which costs about 60 dB of accuracy (20 dB vs 79 dB).
- **Input limit:** the FFT limit, |x| < 8 for integer samples.
- **Hardware:**
  - a 32-bit phase accumulator,
  - the phase rounded to 14 bits, m = (phase + 2^17) >> 18, which addresses
    the FFT's quarter-wave twiddle ROM (a second read port),
  - one complex multiplier, the same operation as `cq18_mul_shift`.
- **Accuracy:** the worst-case phase error is π/16384 rad. Measured against
  an exact rotation, the error is 79 dB below the signal (at most 3.4 LSB of
  2^−12).
- `doppler_q18_step()` runs on the host CPU; the FPGA only receives `step`.
  `doppler_q18_nco(phase)` returns a single NCO value.

Search loop for one block (the replica spectrum B is computed once):

```c
for (f_h = -5000; f_h <= 5000; f_h += 500) {
  doppler_q18_mix(sig, a, N, 0, doppler_q18_step(f_h, fs), DOPPLER_Q18_SHIFT_FFT_IN, &ovf);
  fft_q18_forward_prescaled(&plan, a, &ovf);
  mag = cq18_spectrum_mul(a, B, N, SPECTRUM_MUL_CONJ_B, p, &s, &ovf);
  fft_q18_inverse_bfp(&plan, p, mag, &e, &ovf);
  /* peak of |p[m]| * 2^(e + s - 2g): the largest over f_h gives Doppler and code phase */
}
```

### `noncoh_q18_accumulate(acc, n, acc_exp, first, y, y_exp)`
Adds one epoch's |corr|² to a power accumulator (non-coherent integration).
- **Input:**
  - `y[n]`: one epoch's correlation from `fft_q18_inverse_bfp`.
  - `y_exp = e + s − 2g` for that epoch, so corr = y·2^y_exp / N.
  - `acc[n]`, `acc_exp`: the accumulator so far. Pass `first = 1` for the
    first epoch; the old contents are then ignored.
- **Output:** `acc[n]` updated in place. **Returns** the new exponent, with
  acc[m]·2^acc_exp ≈ Σ |y[m]|²·2^(2·y_exp) over the epochs (the common
  1/N² is left out).
- **Per epoch:** `noncoh_q18_align` picks new_exp = max(acc_exp, 2·y_exp).
  Only the term with the smaller exponent is shifted right (rounded), so the
  larger term is kept exactly.
- **Per element:** acc = rshift(acc, acc_shift) + rshift(re² + im², pow_shift),
  with the power exact (< 2^35).
- **Width:** 35 + ceil(log2 K) + 1 bits for K epochs, i.e. **38 bits for 4**.
  The C model uses `uint64_t`.
- **Peak search:** within one hypothesis every lag shares `acc_exp`, so the
  largest `acc[m]` is the peak. To compare hypotheses, use
  acc[m]·2^acc_exp.
- **Hardware:** one read-modify-write pass over an accumulator RAM per
  epoch, fed by the inverse-FFT output stream: two squarers, two rounding
  barrel shifters and an adder. The exponent logic runs once per epoch.

The search loop from `doppler_q18_mix` becomes, per hypothesis:

```c
phase = 0;
for (ep = 0; ep < 4; ep++) {
  phase = doppler_q18_mix(sig + ep * N, a, N, phase, step_h, DOPPLER_Q18_SHIFT_FFT_IN, &ovf);
  fft_q18_forward_prescaled(&plan, a, &ovf);
  mag = cq18_spectrum_mul(a, B, N, SPECTRUM_MUL_CONJ_B, p, &s, &ovf);
  fft_q18_inverse_bfp(&plan, p, mag, &e, &ovf);
  acc_exp = noncoh_q18_accumulate(acc, N, acc_exp, ep == 0, p, e + s - 2 * g);
}
/* peak of acc[m]; compare hypotheses with acc[m] * 2^acc_exp */
```

## Scaling schedule (kept identical to the Bambu-tested design)

| | Forward (fixed schedule) | Inverse (block floating point) |
|---|---|---|
| Stage 0 input | × 2^12 (exact left shift) | × 2^−s, with s = msb(block magnitude) − 13 |
| Twiddle stages 0 to L−2 | Rounded >> 2, folded into the twiddle multiply (one rounding per output) | Same pre-shift rule before every stage. No output shift. |
| Last stage (no twiddles) | No shift | Pre-shift as above |
| Result | X · 2^(12 − 2(L−1)) | y · 2^e. `e` is the sum of the shifts and is returned. |

This is the schedule that `ors_fidelity` tested at 4K (GPS L1 C/A) and 16K
(Galileo E1B) on 100 recordings. Float and 18-bit acquired the same
satellites, with peaks within 0.24%, C/N0 within 0.10 dB and code phase within
0.001 chips. The 1K size uses the same per-stage rules, but has not been run
on recordings.

**Why |x| < 8 cannot overflow.**
- A twiddle stage sums four points, which can at most quadruple the magnitude.
  It then divides by 4, and the twiddle rotation keeps the magnitude. So every
  twiddle-stage output stays below 8·2^12 = 2^15.
- The last stage sums four of those values, giving less than 2^17, which is
  the 18-bit limit.
- The limit applies to the magnitude, not to each component: 7+7j (magnitude
  9.9) overflows. It does not depend on N.
- It is not a property of radix-4. Radix-2 with ÷2 per stage gives the same
  bound.
- For larger inputs, lower `input_shift` by 1 each time the limit doubles.

**Why the inverse cannot overflow.** Pre-scaling puts every component below
2^14. A stage output is then below 4·√2·2^14 = 92,682, which is less than
2^17.

## Sign-extension assumptions

The full statements are in `q18.h` (S1–S5) and `cq18.h` (M1–M5). Each one
must hold in both the C model and the Verilog.

### q18 addition
- **S1 – storage.** A `q18_t` lives in an `int32_t` with bits 31–17 all equal
  to bit 17. Every producer guarantees this through `q18_wrap()`. In Verilog
  the value is `wire signed [17:0]`.
- **S2 – add width.**
  - Both operands are sign-extended by one bit and added at 19 bits. In C,
    `+` on sign-extended `int32_t` values gives exactly that 19-bit sum.
  - Where the result goes back into 18 bits, it is wrapped: the low 18 bits
    are kept and bit 17 is copied upward, as an 18-bit Verilog register does.
  - Level-1 sums (a±c, b±d) are wrapped this way.
  - Level-2 sums (z0–z3) stay at 19 bits until they are rounded, or until they
    are wrapped to 18 bits as multiplier inputs.
  - Under the input limit no wrap ever changes a value. The `ovf` counter
    reports any wrap that does.
- **S3 – round, then shift, then wrap.**
  - The rounding constant 2^(sh−1) is added at full width, before the shift,
    so the sign is never lost. The value is then shifted arithmetically, and
    wrapped only after that.
  - Rounding is round-half-up: `(v + 2^(sh−1)) >>> sh`.
- **S4 – arithmetic shift.**
  - C leaves `>>` of a negative value implementation-defined, so
    `q18_asr()` computes floor division explicitly.
  - In Verilog the operand must be `signed` and the operator must be `>>>`.
    `>>` would shift in zeros.
- **S5 – left shift.** The input × 2^12 and the block-floating-point
  up-shift are exact multiplications, wrapped afterwards.
- **×(±j).** This is a re/im swap plus a negation (no multiplier). It is
  applied only to the 18-bit difference b−d, which cannot be −2^17 within
  the input limits.

### Complex multiplication
- **M1 – signed operands.** Both multiplier inputs (18-bit data and the
  18-bit Q1.17 twiddle) must be declared `signed` in Verilog. Otherwise the
  product is unsigned. +1.0 is stored as 131071, so |w| < 1.
- **M2 – partial products.** Each partial product is an exact 36-bit signed
  value. The C model forms it in `int64_t` from sign-extended operands.
- **M3 – combining products.** The pairs are combined at 37 bits (each
  product sign-extended by one bit), with no intermediate rounding:
  re = xr·wr − xi·wi, im = xr·wi + xi·wr.
- **M4 – one rounding.**
  - 2^(16+sh) is added at full width, the sum is shifted arithmetically by
    17+sh, and then wrapped to 18 bits.
  - The stage's ÷4 is the "+sh", so each output is rounded once, not twice.
- **M5 – four multipliers.** The 3-multiplier form would change the rounding
  and break bit-exactness with the tested model.

## Test results (`fft_q18_r4.exe`)

The test vector is the `DO_Q15_RADIX4` signal: Fs = 500 Hz, tones at 50, 80,
155 and 230 Hz, each with amplitude 0.5, real part only. CMSIS feeds that
signal as a Q15 fraction. This library takes integers with |x| < 8, so two
integer versions are used:

- **2-bit ADC**: levels ±1 and ±3, with thresholds at 0 and ±0.7.
- **3-bit range**: round(3.5·signal), giving integers from −7 to +7.

| N | Vector | Forward SNR vs double | Peak error at the 4 tones | Inverse exponent | Max \|x̂ − x\| | Samples recovered exactly | Overflows |
|---|---|---|---|---|---|---|---|
| 1024 | 2-bit | 59.7 dB | ≤ 0.8 LSB | 2 | 0.006 | all | 0 |
| 1024 | 3-bit | 62.4 dB | ≤ 0.6 LSB | 2 | 0.008 | all | 0 |
| 4096 | 2-bit | 53.6 dB | ≤ 1.0 LSB | 2 | 0.016 | all | 0 |
| 4096 | 3-bit | 56.6 dB | ≤ 0.6 LSB | 2 | 0.023 | all | 0 |
| 16384 | 2-bit | 47.6 dB | ≤ 0.9 LSB | 2 | 0.064 | all | 0 |
| 16384 | 3-bit | 50.5 dB | ≤ 0.3 LSB | 2 | 0.086 | all | 0 |

- The peaks are at the expected bins. For example, at 4K: 410, 655, 1270 and
  1884, which are 50.0, 80.0, 155.0 and 230.0 Hz.
- SNR falls by about 6 dB from one size to the next. The schedule's output
  gain drops 4× per extra stage, so rounding noise grows relative to the
  signal. This is the precision cost of a fixed 18-bit word.
- The ~51 dB at 16K matches the earlier 18-bit measurements, and was enough
  for identical acquisition results on recordings.

## GPS correlation test

`fft_q18_r4.exe gps` correlates a delayed GPS C/A signal with its replica,
using only the 18-bit library.

- **Steps:** FFT the signal, FFT the replica, `cq18_spectrum_mul` with
  conj(b), then `fft_q18_inverse_bfp`. The peak lag is the delay; the code
  phase in chips is lag × 1023 / samples per ms.
- **Signal:** PRN 1, delayed 500 chips with the same circular rotation as
  `rotate_fwd()`, zero Doppler, carrier phase 30°, 2-bit I and Q (±1, ±3).
- **Replica:** the undelayed code, ±1.
- **Code generator check:** `gps_ca_code()` is `getCode()` without `malloc`
  or macros. Its first 10 chips for PRN 1–5 match the ICD octal values.
- **Reference:** a double-precision correlation of the same integer inputs.

Two sampling modes. The default is `4096`; `pad` is kept to show why it is
not the default.

| | `4096` (default): Fs = 4.096 MHz, 4096 samples, no padding | `pad`: 4 samples/chip, 4092 → 4096 zero padded (as `read_ors()`) |
|---|---|---|
| Peak lag, 18-bit | 2002 → **500.01 chips** | 2004 → **501.00 chips** |
| Peak lag, double reference | 2002 → 500.01 chips | 2004 → 501.00 chips |
| \|corr\| at the expected lag / one chip later | 12859 / 63 | 6449 / 6475 (split peak) |
| 18-bit vs double SNR | 53.4 dB | 52.4 dB |
| Same chain with `cq18_mul` (>> 17) | 21.6 dB | 20.6 dB |
| Overflows | 0 | 0 |
| Result (expects 500 chips) | PASS | **FAIL** |

In 4.096 MHz mode the code chips are 4.004 samples long, so a 500-chip delay
is 2001.96 samples. The peak is at the nearest lag, 2002, which reads as
500.01 chips.

**The 18-bit library is not the cause.** The 18-bit and double results agree
in both modes, at 52–53 dB.

**The zero-padded method is.** The code repeats every 4092 samples, but the
correlation wraps every 4096. At a delay of m samples:
- 4092 − m replica samples line up at lag m,
- the other m − 4 line up at lag m + 4, one chip later.

At 500 chips that is 2092 samples vs 1996, so the peak splits into two halves
of almost equal height, and the code's partial-correlation sidelobes decide
which one wins. A sweep with PRN 1 and no noise shows the effect is
systematic:

| Delay (chips) | 0 | 100 | 400 | 500 | 512 | 800 | 1000 | 1022 |
|---|---|---|---|---|---|---|---|---|
| Zero-padded result | 0 | 100 | 400 | **501** | **513** | **801** | **1001** | **1023 (= 0)** |
| 4.096 MHz result | 0 | 99.9 | 400.1 | 500.0 | 512.0 | 800.0 | 1000.0 | 1022.0 |

With noise:
- **45 dB-Hz:** the zero-padded mode lands between the two halves, at 500.5
  chips. The 4.096 MHz mode gives 500.0 chips.
- **40 dB-Hz:** neither mode finds the peak in a single 1 ms block. A
  non-coherent sum over several epochs is needed, as `read_ors()` does with 4.

The zero-padded mode also loses up to half the peak height, which is up to
6 dB, depending on the code phase. Ways to avoid this:
- sample at (or resample to) 4.096 MHz,
- use an FFT length equal to the code period,
- correlate 2 ms of signal against a zero-padded 1 ms replica in a 16K FFT.

## Doppler search test

`fft_q18_r4.exe doppler` adds a carrier offset to the 4.096 MHz GPS signal
and searches for it with `doppler_q18_mix`, summing several 1 ms epochs
non-coherently with `noncoh_q18`.

- **Signal:** PRN 1, delayed 500 chips, on a continuous carrier at +3200 Hz
  (phase 30° at sample 0), 2-bit I and Q, 4 epochs (4 ms) by default.
  - With 3 or more epochs the navigation data bit flips sign at epoch 2.
    A coherent sum would cancel; the non-coherent sum is unaffected.
  - Code Doppler is ignored; it is under 0.013 chips in 4 ms at 5 kHz.
- **Search:** 21 hypotheses, −5000 to +5000 Hz in 500 Hz steps. For each
  hypothesis and each epoch:
  1. mix, carrying the NCO phase over from the previous epoch,
  2. `fft_q18_forward_prescaled`,
  3. `cq18_spectrum_mul`,
  4. `fft_q18_inverse_bfp`,
  5. `noncoh_q18_accumulate`.

  The largest accumulated peak over all hypotheses gives the Doppler and the
  code phase. A double-precision chain with exact wipe-off runs alongside.
- **Detection margin:** reported at the best hypothesis as two power ratios:
  peak/mean, and peak/next-largest lag (more than 1 chip from the peak).

Unit checks:

| Check | Result |
|---|---|
| `doppler_q18_step`: 1000 Hz at 4.096 MHz = 2^20 exactly; −1000 Hz is its two's complement; ±f sum to 0 | PASS |
| One call over 4096 samples = two calls of 2048 continued with the returned phase, bit for bit; returned phase = phase0 + N·step | PASS |
| `SHIFT_FFT_IN` output vs exact rotation: SNR ≥ 65 dB | 78.7 dB, max error 3.4 LSB of 2^−12 |
| Zero Doppler: mix + `fft_q18_forward_prescaled` = `fft_q18_forward`, bit for bit | PASS |
| Non-coherent accumulator vs double sum of \|corr\|², best hypothesis: SNR ≥ 40 dB | 61 dB without noise, 51 dB at 36–40 dB-Hz |

Search result (PRN 1, 500 chips, +3200 Hz, 4 epochs, no noise):
- The best hypothesis is **+3000 Hz**, the nearest grid point, with the code
  phase at **500.01 chips**. The double reference agrees.
- RMS peak |corr| per epoch: 11754 at +3000 Hz, 10795 at +3500 Hz. The
  neighbour ratio (1.089) matches the 1 ms sinc loss for 200 and 300 Hz
  residuals (0.935 / 0.858 = 1.090).
- Detection margin: peak/mean 28.4 dB, peak/next-largest lag 22.5 dB.
- No overflows.

Other runs at 4 epochs, no noise or 45 dB-Hz, all **PASS**:

| PRN | Delay (chips) | Doppler (Hz) | C/N0 (dB-Hz) | Best hypothesis | Code phase |
|---|---|---|---|---|---|
| 1 | 500 | −4100 | none | −4000 | 500.01 |
| 7 | 800 | +1750 | none | +2000 | 799.97 |
| 12 | 100 | −250 | none | −500 | 99.90 |
| 1 | 500 | +3200 | 45 | +3000 | 500.01 |
| 3 | 1000 | +4900 | 45 | +5000 | 1000.02 |

+1750 and −250 Hz lie halfway between two hypotheses, so either neighbour
passes.

### 1 epoch vs 4 epochs at low C/N0

Six signals (PRN/delay/Doppler: 1/500/+3200, 7/800/−1700, 12/100/+4100,
3/1000/−4400, 20/300/+900, 25/650/−2600), counting how many find the right
Doppler and code phase:

| C/N0 (dB-Hz) | 1 epoch | 4 epochs |
|---|---|---|
| 42 | 2 of 6 | **6 of 6** |
| 40 | 1 of 6 | **6 of 6** |
| 38 | 1 of 6 | 4 of 6 |
| 36 | 0 of 6 | 1 of 6 |

- Four epochs move the working point down by about 3–4 dB, as expected for
  a 4× non-coherent sum.
- In every run, including the failures, the 18-bit chain picks the same
  Doppler and lag as the double reference. The failures are noise, not
  arithmetic.
- Below about 38 dB-Hz, more epochs are needed. The test accepts up to 8
  (`doppler 1 500 3200 36 8`). In hardware, an accumulator for K epochs
  needs 36 + ceil(log2 K) bits.
- The default run includes the 40 dB-Hz, 4-epoch case. Its noise is
  seeded, so it gives the same result every time (peak/next-largest lag
  2.1 dB).

## Real recording: GPS and Galileo acquisition compared with read_ors()

`fft_q18_r4.exe ors_gps` acquires the GPS satellites in a real recording with
the 18-bit chain, and compares the results with `read_ors()` in `CMSIS.cpp`
(`fpga-18-bit` branch, float).

- **Data:** the first 102,300 payload bytes of
  `C:/work/Baseband/TestData/100ms/bw25/G_2025_09_03_23_04_22.ors`, embedded
  in `test/gps_corr_test.h`. They are the bytes after the file's 62-byte
  header, the same ones `read_ors()` decodes. `decodeOrsIQCplx()` turns them
  into 204,600 2-bit I/Q samples (±1, ±3): 50 ms at 4.092 MHz.
- **Method:** the same as `read_ors()` pass 0, which produced the reference
  results:
  - Doppler comes from the assistance log; it is not searched.
  - Each PRN's replica is the C/A code at 4 samples/chip times the Doppler
    carrier e^(+j2πDn/fs). It is made with `doppler_q18_mix` and
    transformed once with `fft_q18_forward_prescaled`.
  - For each of the 4 epochs (1 ms each): zero-pad 4092 samples to 4096,
    then `fft_q18_forward`, `cq18_spectrum_mul` with conj(replica), and
    `fft_q18_inverse_bfp`.
  - |corr| is summed over the epochs, as `read_ors()` does. The
    `noncoh_q18` power accumulator (the FPGA path) runs alongside.
  - Peaks, C/N0 and interpolation use ports of `find_top2_peaks_real()`,
    `compute_snr_real()` + 35 and `InterpolateCodePhase()`.
- **Reference values:** `read_ors()`'s own output for this file. A
  double-precision copy of the chain also runs.

| PRN | Doppler (Hz) | Code phase, read_ors (samples) | Code phase, 18-bit | Power-accumulator peak | C/N0 read_ors / 18-bit (dB-Hz) | ratio² read_ors / 18-bit |
|---|---|---|---|---|---|---|
| 3 | +2589.73 | 654.20 | 654.20 | 654 | 44.7 / 44.7 | 4.31 / 4.30 |
| 4 | −784.51 | 799.85 | 799.85 | 800 | 50.8 / 50.8 | 12.76 / 12.80 |
| 6 | +884.14 | 3296.65 | 3296.64 | 3297 | 37.7 / 37.7 | 1.42 / 1.41 |
| 7 | −3340.45 | 3397.95 | 3397.95 | 3398 | 38.2 / 38.2 | 1.55 / 1.55 |
| 9 | −2972.78 | 3972.66 | 3972.66 | 3973 | 49.0 / 49.0 | 8.34 / 8.34 |
| 11 | −1331.80 | 2283.30 | 2283.31 | 2284 | 35.5 / 35.4 | 1.06 / 1.05 |
| 16 | −2819.67 | 1438.40 | 1438.40 | 1438 | 41.6 / 41.6 | 2.58 / 2.58 |
| 26 | +542.73 | 185.24 | 185.24 | 185 | 50.5 / 50.5 | 12.62 / 12.63 |
| 28 | +3210.52 | 923.69 | 923.69 | 924 | 37.1 / 37.1 | 1.30 / 1.30 |
| 29 | −600.60 | 2810.56 | 2810.56 | 2811 | 40.9 / 40.9 | 2.19 / 2.20 |
| 31 | +2881.24 | 2753.83 | 2753.83 | 2754 | 40.8 / 40.8 | 2.34 / 2.35 |

- Code phase is in samples at 4.092 MHz, the "Chips" column of `read_ors()`'s
  printout (code phase in ms × 4092).
- **All 11 PRNs agree:** code phase within 0.01 samples, C/N0 within 0.1 dB,
  and no overflows. This includes the four weak ones (6, 7, 11, 28) with
  ratio below 1.3, `read_ors()`'s pass-1 threshold. GPS 11 (ratio² 1.06) is
  probably not a real detection in either version, but both versions find
  the same peak.
- The double copy matches `read_ors()` to the printed precision.
- The FPGA power accumulator peaks at the nearest integer lag in every case.
- **Pass rule:** for every PRN, the 18-bit peak is the double reference's
  peak (interpolated within 0.05 samples), and the code phase and C/N0 are
  within 0.5 samples and 0.5 dB of `read_ors()`.

### Galileo E1-B (`fft_q18_r4.exe ors_gal`)

The same routine, with the settings `read_ors()` uses for Galileo:
- **Epoch:** one 4 ms E1-B code period, 16368 samples (4092 chips × 4),
  zero-padded to a **16384-point FFT**. Four epochs (16 ms) are summed.
- **Replica:** `gal_e1b_code()`. It is the E1-B memory code with the BOC(1,1)
  sub-carrier (−c −c +c +c within each chip), the same samples as
  `GetE1BCode()`, without CBOC weighting or secondary code. It is multiplied
  by the Doppler carrier in the same way as for GPS.

| PRN | Doppler (Hz) | Code phase, read_ors (samples) | Code phase, 18-bit | Power-accumulator peak | C/N0 read_ors / 18-bit (dB-Hz) | ratio² read_ors / 18-bit |
|---|---|---|---|---|---|---|
| 4 | +2038.20 | 8879.99 | 8879.98 | 8880 | 35.9 / 36.0 | 1.16 / 1.17 |
| 5 | −2250.60 | 3599.83 | 3599.83 | 3600 | 49.0 / 48.9 | 10.16 / 10.12 |
| 6 | +1257.05 | 14983.14 | 14983.14 | 14983 | 55.0 / 55.0 | 35.32 / 35.30 |
| 9 | +124.67 | 6185.56 | 6185.56 | 6186 | 40.2 / 40.2 | 2.58 / 2.59 |
| 15 | −1537.72 | 10938.02 | 10938.02 | 10938 | 38.9 / 38.9 | 1.76 / 1.76 |
| 23 | +874.21 | 1998.38 | 1998.38 | 1998 | 48.9 / 48.9 | 9.61 / 9.62 |
| 24 | −3524.98 | 6506.97 | 6506.96 | 6507 | 36.0 / 36.0 | 1.15 / 1.15 |
| 31 | −1906.97 | 5260.19 | 5260.19 | 5260 | 42.8 / 42.8 | 4.17 / 4.18 |
| 34 | +1033.54 | 10352.64 | 10352.64 | 10353 | 36.6 / 36.6 | 1.26 / 1.26 |
| 36 | +2758.24 | 11570.39 | 11570.39 | 11570 | 40.7 / 40.7 | 2.34 / 2.33 |

- **All 10 PRNs agree:** code phase within 0.01 samples, C/N0 within
  0.1 dB, and no overflows. This includes the three weak ones (4, 24, 34).
- The 16K forward FFT has gain 2^0, so this is also the first real-data test
  of the 16K path through spectrum multiply and the block-floating-point
  inverse.

## Verification

`verify\build_xcheck.bat` compiles this library together with
`bambu_fft16k_q17/arm_cfft_radix4_q17.c` and compares their outputs.

- **Sizes:** 1K, 4K and 16K. At each size, 40 forward transforms and 40
  inverse transforms.
- **Forward inputs:** random 2-bit I&Q, and random integers with |x| < 8.
- **Inverse inputs:** those spectra, plus random full-scale 18-bit data.

Result: **240 of 240 transforms are bit-identical**, including the exponents,
and none overflowed.

At 4K and 1K, the Bambu model reads every 4th or 16th entry of the 16K sine
table, exactly as `ors_fidelity` did. This library gets the same values by
stepping through the master index with stride 16384/N.

## Corner cases for Verilog testbenches

`fft_q18_r4.exe corner rtl\corner_q18_vectors.txt` runs 114 vectors through the
library and writes them to a text file. A Verilog testbench can apply the same
inputs to each RTL module and compare the outputs bit for bit.

**Where the expected values come from.** `tools/gen_corner_vectors.py`
computes them with its own Python model of rules S1–S5 and M1–M5, using
unbounded integers. They are not produced by the C library, so the `corner`
run checks the C library against the spec (114 of 114 pass), and the RTL gets
checked against the same numbers.

To add a case, edit the generator, run
`python tools/gen_corner_vectors.py`, rebuild, and rerun `corner`.

### What is covered

| Ops | Count | Cases |
|---|---|---|
| `WRAP` | 7 | ±max, one past each end, 18 ones (= −1), 2^18, a 37-bit negative value |
| `ADD`, `SUB` | 7 | max+max, max+1 and min−1, max+min, 0−min (overflows), min−max, small values crossing zero, the largest level-2 butterfly sum in range |
| `MUL_NEG_J`, `MUL_POS_J` | 5 | Both rotations; negating −2^17 (overflows); the largest values whose negation fits |
| `ROUND_SHIFT` | 8 | ±0.5, ±1.5, −0.25/−0.75 (needs `>>>`), −2.5/−3.5, the 19-bit extremes, rounding that itself overflows (131071.5 → 2^17), sh = 0, a 37-bit value shifted by 17 |
| `MUL` | 10 | 0.99999², data −1 × twiddle −0.99999, (−1)×(−1) = +1 (overflows), a 45° product needing all 37 bits, products of exactly ±0.5 LSB, a tiny negative product, mixed signs (catches an unsigned multiplier), a stage multiply with the ÷4 folded in, the largest in-range input |
| `SCALE_POW2` | 5 | Input ×2^12, 8·2^14 (overflows) vs −8·2^14 (fits), ±2.5 → 3/−2, block-floating-point down-shift by 4 and up-shift by 13 |
| `TWIDDLE` | 12 | 0°, 45°, 90°, 180°, 270°, both sides of each quadrant boundary, the last index, index 16384 (= 0), forward vs inverse |
| `BFLY` | 7 | DC at 7+7j; the largest z1 (forward) and z3 (inverse); last stage at the input limit and one step past it (overflows); 2-bit style values; an inverse stage |
| `FFT_IMPULSE`, `FFT_DC` | 6 | At 1K, 4K and 16K: an impulse gives every bin = x·2^g exactly; DC gives bin 0 = x·2^14 and every other bin 0 |
| `SPEC_SHIFT` | 6 | Block-shift selection: all zero, small spectra (no shift), 16+1, 15+12 and 17+17 bits, and \|−2^17\| = 18 bits (largest shift, 21) |
| `SPEC_MUL` | 9 | Plain and conjugate products, the −2^17 worst case at shift 21 (both modes), a 37-bit sum, exactly ±0.5 LSB, typical GPS-size spectra with mixed signs, a too-small shift that overflows |
| `DOP_STEP` | 6 | Host-side phase step: 1000 Hz at 4.096 MHz = 2^20 exactly, its negative (two's complement), 0 Hz, ±3200 Hz (symmetric rounding), the largest frequency below fs/2 |
| `NCO` | 7 | Phase 0, 90°, 180°, 315°; just below and exactly at the half-index rounding point; phase 2^32 − 1, which rounds to index 16384 and wraps to 0 |
| `DOP_MIX` | 7 | One sample of `doppler_q18_mix`: phase 0 at FFT-input scale (exactly x·2^12), 90°, 45°, the largest integer input 6+5j, −3−3j at 135°, unity scale (sh 17) rounding 2-bit data to integers, a full-scale input that overflows |
| `NONCOH_ALIGN` | 5 | Exponent alignment: first epoch, equal exponents, new epoch larger (accumulator shifted), new epoch smaller (power shifted), negative exponents |
| `NONCOH_ADD` | 7 | First epoch ignores old contents; plain sum; the largest power 2^35; the 4th worst-case epoch reaching 2^37 (38-bit accumulator); round-half-up on both terms; a shifted full-scale power; an exponent gap so large the accumulator term rounds to 0 |

The `ovf` column is 1 when the operation deliberately goes past the 18-bit
range. The RTL must still match those outputs bit for bit, because the wrap
behaviour is part of the spec.

### Vector file format

The file has one section per operation. Each section starts with a line
giving the formula and a header line naming every column, and each data line
holds only the fields that operation uses:

```text
# ==== SPEC_MUL (op 13): y = round(a * b / 2^sh), or a * conj(b) when conj = 1
# id op       conj sh |    a.re    a.im |    b.re    b.im |   y.re   y.im | ovf
  73 SPEC_MUL    0  0 |       3       1 |       1      -1 |      4     -2 |   0   # a * b, no shift: (3+j)(1-j) = 4-2j
  74 SPEC_MUL    1  0 |       3       1 |       1      -1 |      2      4 |   0   # a * conj(b), no shift: (3+j)(1+j) = 2+4j
```

- Each data line reads: `id op [controls] | inputs | outputs | ovf   # why`.
  Inputs are what to drive into the RTL; outputs are the expected values,
  compared bit for bit.
- Complex values are written re then im. All numbers are signed decimal.
- The control columns are named for the operation:
  - `inverse` (TWIDDLE, BFLY), `conj` (SPEC_MUL) or `first` (NONCOH_ALIGN,
    NONCOH_ADD; 1 for the first epoch),
  - `sh` (ROUND_SHIFT, MUL, BFLY, SPEC_MUL, DOP_MIX) or `s` (SCALE_POW2, a signed
    exponent),
  - `tw_stage` (BFLY).
- Lines starting with `#` are comments, and so is text after `#` on a data
  line.
- `id` is the vector's index in `corner_q18_vectors[]`, so ids within a
  section are not always consecutive.
- The `WRAP` and `ROUND_SHIFT` inputs need a signed register of at least
  37 bits.
- The `phase` inputs and the `DOP_STEP` `step` output are unsigned 32-bit
  values (0 to 2^32 − 1), written as positive decimals. Read them into a
  64-bit `longint` and keep the low 32 bits.
- The `NONCOH_ADD` `acc` and `acc_out` values are unsigned, up to 38 bits.

The console output of `corner` uses the same layout, with a `result` column
added. In `test/corner_q18_vectors.c` every entry uses named fields and has a
decoded comment above it, for example
`/* 73 SPEC_MUL conj=0 sh=0 : a=(3,1) b=(1,-1) -> y=(4,-2) ovf=0 */`.

A minimal SystemVerilog reader for one operation (the `|` in the format
matches the separators):

```systemverilog
integer fd, id, conj, sh, ovf; string line, op;
longint a_re, a_im, b_re, b_im, y_re, y_im;
fd = $fopen("corner_q18_vectors.txt", "r");
while (!$feof(fd)) begin
  void'($fgets(line, fd));
  if (line.len() < 2 || line[0] == "#") continue;
  void'($sscanf(line, "%d %s", id, op));
  if (op == "SPEC_MUL") begin
    void'($sscanf(line, "%d %s %d %d | %d %d | %d %d | %d %d | %d",
                  id, op, conj, sh, a_re, a_im, b_re, b_im, y_re, y_im, ovf));
    // drive a, b, conj, sh into the DUT, wait, compare its y with y_re, y_im
  end
end
```
