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
.\bin\Release\fft_q18_r4.exe dump 4096
```
```powershell
.\bin\Release\fft_q18_r4.exe corner rtl\corner_q18_vectors.txt
```

- The first run executes all tests. Exit code 0 means every case passed.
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
| `test/main.c` | Four-tone test and CMSIS-style dump | Testbench stimulus |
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

`fft_q18_r4.exe corner rtl\corner_q18_vectors.txt` runs 67 vectors through the
library and writes them to a text file. A Verilog testbench can apply the same
inputs to each RTL module and compare the outputs bit for bit.

**Where the expected values come from.** `tools/gen_corner_vectors.py`
computes them with its own Python model of rules S1–S5 and M1–M5, using
unbounded integers. They are not produced by the C library, so the `corner`
run checks the C library against the spec (67 of 67 pass), and the RTL gets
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

The `ovf` column is 1 when the operation deliberately goes past the 18-bit
range. The RTL must still match those outputs bit for bit, because the wrap
behaviour is part of the spec.

### Vector file format

- Lines starting with `#` are comments. Each vector is preceded by a comment
  saying why it matters.
- Every other line holds 28 signed decimal fields:
  `id op dir sh tw_stage in0 … in13 out0 … out7 ovf`.
- The meaning of `in[]` and `out[]` for each op is listed in
  `test/corner_q18.h`. For example, `MUL` is `in = x.re x.im w.re w.im` and
  `out = re im`. `BFLY` is `in = x0..x3, w0..w2` and `out = y0..y3`, in
  memory order.
- `sh` is the shift for `ROUND_SHIFT`, `MUL` and `BFLY`, and the signed
  exponent s for `SCALE_POW2`.
- The `WRAP` and `ROUND_SHIFT` inputs need a signed register of at least
  37 bits.

A minimal SystemVerilog reader:

```systemverilog
integer fd, n; string line;
longint f[28];                      // id op dir sh tw_stage in[14] out[8] ovf
fd = $fopen("corner_q18_vectors.txt", "r");
while (!$feof(fd)) begin
  void'($fgets(line, fd));
  if (line.len() < 2 || line[0] == "#") continue;
  n = $sscanf(line, "%d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d",
              f[0], f[1], f[2], f[3], f[4], f[5], f[6], f[7], f[8], f[9], f[10], f[11], f[12], f[13],
              f[14], f[15], f[16], f[17], f[18], f[19], f[20], f[21], f[22], f[23], f[24], f[25], f[26], f[27]);
  // drive the DUT for op f[1] from f[5..18], wait, compare its outputs with f[19..26]
end
```
