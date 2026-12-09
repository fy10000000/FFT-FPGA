"""Generate the complex-q18 corner-case vectors: test/corner_q18_vectors.c

The expected results are computed HERE, by an independent Python model of the
arithmetic rules in src/q18.h (S1-S5) and src/cq18.h (M1-M5) using unbounded
integers, not by the C library. The C program (fft_q18_r4 corner) checks the
library against these values and writes them out for a Verilog testbench.

Usage: python tools/gen_corner_vectors.py   (run from the fft_q18_r4 folder)
"""
import math, os

root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# ---------------------------------------------------------------- spec model
class Flag:
    def __init__(self):
        self.ovf = 0

def wrap(v, f):
    r = ((v + (1 << 17)) % (1 << 18)) - (1 << 17)
    if r != v:
        f.ovf = 1
    return r

def round_shift(v, sh, f):
    if sh == 0:
        return wrap(v, f)
    return wrap((v + (1 << (sh - 1))) >> sh, f)    # Python >> is floor (= Verilog >>>)

def scale_pow2(v, s, f):
    return round_shift(v, s, f) if s > 0 else wrap(v * (1 << -s), f)

def cmul(x, w, sh, f):
    return (round_shift(x[0] * w[0] - x[1] * w[1], 17 + sh, f),
            round_shift(x[0] * w[1] + x[1] * w[0], 17 + sh, f))

ROM = [min(131071, int(math.floor(math.sin(2 * math.pi * r / 16384) * 131072 + 0.5))) for r in range(4097)]

def tw_sin(m):
    m &= 16383
    quad, r = m >> 12, m & 4095
    v = ROM[4096 - r] if quad & 1 else ROM[r]
    return -v if quad & 2 else v

def twiddle(m, inverse):
    s = tw_sin(m)
    return (tw_sin(m + 4096), s if inverse else -s)

def cadd(a, b, f): return (wrap(a[0] + b[0], f), wrap(a[1] + b[1], f))
def csub(a, b, f): return (wrap(a[0] - b[0], f), wrap(a[1] - b[1], f))
def neg_j(a, f): return (a[1], wrap(-a[0], f))
def pos_j(a, f): return (wrap(-a[1], f), a[0])

def bfly(x, w, inverse, sh, tw_stage, f):
    p, q = cadd(x[0], x[2], f), csub(x[0], x[2], f)
    u, v = cadd(x[1], x[3], f), csub(x[1], x[3], f)
    jv1 = pos_j(v, f) if inverse else neg_j(v, f)
    jv3 = neg_j(v, f) if inverse else pos_j(v, f)
    z0 = (p[0] + u[0], p[1] + u[1]); z2 = (p[0] - u[0], p[1] - u[1])
    z1 = (q[0] + jv1[0], q[1] + jv1[1]); z3 = (q[0] + jv3[0], q[1] + jv3[1])
    rs = lambda z: (round_shift(z[0], sh, f), round_shift(z[1], sh, f))
    wr = lambda z: (wrap(z[0], f), wrap(z[1], f))
    y0 = rs(z0)
    if tw_stage:
        return [y0, cmul(wr(z2), w[1], sh, f), cmul(wr(z1), w[0], sh, f), cmul(wr(z3), w[2], sh, f)]
    return [y0, rs(z2), rs(z1), rs(z3)]

# ---------------------------------------------------------------- vectors
V = []   # (op, dir, sh, tw_stage, ins[14], outs[8], ovf, why)

def add(op, ins, outs, f, why, d=0, sh=0, tws=0):
    ins = list(ins) + [0] * (14 - len(ins)); outs = list(outs) + [0] * (8 - len(outs))
    V.append((op, d, sh, tws, ins, outs, f.ovf, why))

def v_wrap(x, why):
    f = Flag(); add("CORNER_OP_WRAP", [x], [wrap(x, f)], f, why)

def v_bin(op, a, b, why):
    f = Flag(); r = (cadd if op == "CORNER_OP_ADD" else csub)(a, b, f)
    add(op, [*a, *b], r, f, why)

def v_j(op, a, why):
    f = Flag(); r = (neg_j if op == "CORNER_OP_MUL_NEG_J" else pos_j)(a, f)
    add(op, a, r, f, why)

def v_rs(a, sh, why):
    f = Flag(); r = (round_shift(a[0], sh, f), round_shift(a[1], sh, f))
    add("CORNER_OP_ROUND_SHIFT", a, r, f, why, sh=sh)

def v_mul(x, w, sh, why):
    f = Flag(); add("CORNER_OP_MUL", [*x, *w], cmul(x, w, sh, f), f, why, sh=sh)

def v_scale(a, s, why):
    f = Flag(); r = (scale_pow2(a[0], s, f), scale_pow2(a[1], s, f))
    add("CORNER_OP_SCALE_POW2", a, r, f, why, sh=s)

def v_tw(m, inverse, why):
    f = Flag(); add("CORNER_OP_TWIDDLE", [m], twiddle(m, inverse), f, why, d=inverse)

def v_bfly(x, ms, inverse, sh, tws, why):
    f = Flag(); w = [twiddle(m, inverse) for m in ms]
    y = bfly(x, w, inverse, sh, tws, f)
    add("CORNER_OP_BFLY", [c for p in x + w for c in p], [c for p in y for c in p], f, why, d=inverse, sh=sh, tws=tws)

def v_fft(op, n, val, why):
    f = Flag()
    g = 12 - 2 * (int(math.log2(n)) // 2 - 1)
    if op == "CORNER_OP_FFT_IMPULSE":   # x[0] = val: every bin = val * 2^g
        outs = [val[0] << g, val[1] << g, val[0] << g, val[1] << g]
    else:                               # x[n] = val: bin 0 = val * N * 2^g = val * 2^14, others 0
        outs = [val[0] << 14, val[1] << 14, 0, 0]
    add(op, [n, *val], outs, f, why)

def spec_shift(ma, mb):
    return max(0, ma.bit_length() + mb.bit_length() + 2 - 17)

def v_spec_shift(ma, mb, why):
    f = Flag(); add("CORNER_OP_SPEC_SHIFT", [ma, mb], [spec_shift(ma, mb)], f, why)

def v_spec_mul(a, b, conj, s, why):
    f = Flag()
    if conj:
        re, im = a[0] * b[0] + a[1] * b[1], a[1] * b[0] - a[0] * b[1]
    else:
        re, im = a[0] * b[0] - a[1] * b[1], a[1] * b[0] + a[0] * b[1]
    add("CORNER_OP_SPEC_MUL", [*a, *b], [round_shift(re, s, f), round_shift(im, s, f)], f, why,
        d=1 if conj else 0, sh=s)

MX, MN = 131071, -131072

# wrap (S1, S2)
v_wrap(MX, "largest q18 value passes unchanged")
v_wrap(MN, "smallest q18 value passes unchanged")
v_wrap(MX + 1, "+2^17 is one past the top: wraps to -2^17")
v_wrap(MN - 1, "-2^17-1 is one past the bottom: wraps to +2^17-1")
v_wrap(0x3FFFF, "18 ones as an unsigned number is -1 when read signed")
v_wrap(1 << 18, "2^18 keeps only zeros in bits 17..0")
v_wrap(-(1 << 35) + 5, "37-bit negative value: only bits 17..0 survive (bit 17 = sign)")

# complex add / sub (S2)
v_bin("CORNER_OP_ADD", (MX, MN), (MX, MN), "max+max and min+min: 19-bit sums 262142 / -262144 wrap to -2 / 0")
v_bin("CORNER_OP_ADD", (MX, MN), (1, -1), "max+1 wraps to min, min-1 wraps to max")
v_bin("CORNER_OP_ADD", (MX, MN), (MN, MX), "max+min = -1 on both parts, no overflow")
v_bin("CORNER_OP_SUB", (0, 0), (MN, MN), "0 - min = +2^17 does not fit: wraps back to min")
v_bin("CORNER_OP_SUB", (MN, MX), (MX, MN), "min-max = -262143 wraps to +1; max-min = 262143 wraps to -1")
v_bin("CORNER_OP_SUB", (-1, 1), (1, -1), "small values crossing zero: -2, +2 (sign extension of -1 = all ones)")
v_bin("CORNER_OP_ADD", (65534, -65534), (65534, -65534), "largest level-2 butterfly sum in range: 131068 / -131068")

# multiply by -j / +j
v_j("CORNER_OP_MUL_NEG_J", (5, -7), "-j(5-7j) = -7-5j: swap, then negate the new imaginary part")
v_j("CORNER_OP_MUL_POS_J", (5, -7), "+j(5-7j) = 7+5j: swap, then negate the new real part")
v_j("CORNER_OP_MUL_NEG_J", (MN, 3), "-j on re = -2^17: the negation overflows (wraps to -2^17)")
v_j("CORNER_OP_MUL_POS_J", (3, MN), "+j on im = -2^17: the negation overflows (wraps to -2^17)")
v_j("CORNER_OP_MUL_NEG_J", (MX, -MX), "largest values whose negation fits: no overflow")

# round-half-up arithmetic shift (S3, S4)
v_rs((2, -2), 2, "+0.5 rounds up to 1, -0.5 rounds up to 0 (round half toward +inf)")
v_rs((6, -6), 2, "+1.5 -> 2, -1.5 -> -1")
v_rs((-1, -3), 2, "-0.25 -> 0, -0.75 -> -1: needs an ARITHMETIC shift (>>> on signed)")
v_rs((-5, -7), 1, "-2.5 -> -2, -3.5 -> -3")
v_rs((262141, -262144), 1, "19-bit extremes that just fit after >>1: 131071, -131072")
v_rs((262143, -262143), 1, "131071.5 rounds to 131072: rounding itself overflows and wraps")
v_rs((131072, -131073), 0, "sh = 0 is a plain wrap (no rounding constant)")
v_rs((1 << 34, -(1 << 34) - 1), 17, "37-bit product range: (+2^34) >> 17 = 2^17 wraps; rounding constant added at full width")

# complex multiply (M1-M4)
v_mul((MX, 0), (MX, 0), 0, "0.99999 * 0.99999: (131071^2 + 2^16) >> 17")
v_mul((MN, MN), (-MX, 0), 0, "data -1 times twiddle -0.99999: +131071, fits")
v_mul((MN, 0), (MN, 0), 0, "(-1) * (-1) = +1.0 = 2^17 does not fit: the one product that overflows by itself")
v_mul((MX, MX), (92682, -92682), 0, "|x| = 1.41 at 45 deg: re sum is 2.4e10 > 2^34, needs all 37 bits, result wraps")
v_mul((1, 0), (65536, 0), 0, "product exactly +0.5 LSB rounds to 1")
v_mul((-1, 0), (65536, 0), 0, "product exactly -0.5 LSB rounds to 0")
v_mul((-1, 0), (1, 0), 0, "tiny negative product rounds to 0 (sign extension of the 36-bit product)")
v_mul((-20000, 30000), (-50000, 70000), 0, "mixed signs: -8392, -22125; an unsigned multiplier gives a different answer")
v_mul((-49152, 49152), (92682, -92682), 2, "stage multiply with the >>2 folded in (shift 19): 0.7071 * (-3+3j)*2^14 / 4")
v_mul((131068, 0), (MX, 0), 2, "largest in-range multiplier input with W^0 and shift 19")

# scale by 2^-s (S3, S5)
v_scale((7, -7), -12, "forward input shift: x * 2^12 is exact")
v_scale((8, -8), -14, "8 * 2^14 = 2^17 does not fit (wraps); -8 * 2^14 = -2^17 fits")
v_scale((5, -5), 1, "2.5 -> 3, -2.5 -> -2")
v_scale((MN, MX), 4, "block-floating-point down-shift of the extremes: -8192, 8192")
v_scale((1, -1), -13, "block-floating-point up-shift of the smallest data (s = -13)")

# twiddle lookup
v_tw(0, 0, "W^0 = 1.0 is stored as 131071 (clamped), sin = 0")
v_tw(1, 0, "first step: cos just below 1, sin = 50/2^17; forward negates sin")
v_tw(1, 1, "same index, inverse: sin not negated")
v_tw(2048, 0, "45 degrees: cos = sin = 92682")
v_tw(4095, 0, "last index of quadrant 0")
v_tw(4096, 0, "90 degrees: cos = 0, sin = 1.0 (ROM entry 4096 = 131071)")
v_tw(4096, 1, "90 degrees, inverse")
v_tw(4097, 0, "first index of quadrant 1 (mirrored read)")
v_tw(8192, 0, "180 degrees: cos = -131071 (never -131072)")
v_tw(12288, 0, "270 degrees: sin = -1.0, forward imaginary part +131071")
v_tw(16383, 0, "last master index")
v_tw(16384, 0, "only bits 13..0 are used: same as index 0")

# radix-4 butterfly
v_bfly([(28672, 28672)] * 4, [0, 0, 0], 0, 2, 1, "DC at 7+7j * 2^12 on all four inputs: z0 = 114688 >> 2 = 28672, others 0")
v_bfly([(32767, 0), (0, 32767), (-32767, 0), (0, -32767)], [256, 512, 768], 0, 2, 1,
       "forward: z1 = (a-c) - j(b-d) = 131068 (largest in range), others 0")
v_bfly([(32767, 0), (0, 32767), (-32767, 0), (0, -32767)], [256, 512, 768], 1, 0, 1,
       "same inputs, inverse: the +-j swap puts 131068 into z3 instead")
v_bfly([(32767, 32767)] * 4, [0, 0, 0], 0, 0, 0, "last stage, DC at the input limit: z0 = 131068, fits")
v_bfly([(32768, -32768)] * 4, [0, 0, 0], 0, 0, 0, "last stage just past the limit: 4 * 32768 = 2^17 wraps to -2^17")
v_bfly([(12288, -4096), (-4096, 12288), (4096, 4096), (-12288, -12288)], [1000, 2000, 3000], 0, 2, 1,
       "2-bit style values (+-1, +-3 times 2^12), general twiddles")
v_bfly([(1000, -2000), (-3000, 4000), (5000, -6000), (-7000, 8000)], [1365, 2730, 4095], 1, 0, 1,
       "inverse stage as used by block floating point (no output shift)")

# whole transforms with closed-form results
for n in (1024, 4096, 16384):
    v_fft("CORNER_OP_FFT_IMPULSE", n, (7, -7), "x[0] = 7-7j, rest 0: every bin = (7-7j) * 2^g exactly (W^0 clamp rounds away)")
for n in (1024, 4096, 16384):
    v_fft("CORNER_OP_FFT_DC", n, (5, -3), "x[n] = 5-3j for all n: bin 0 = (5-3j) * 2^14, every other bin 0")

# spectrum multiply: block shift selection
v_spec_shift(0, 0, "all-zero spectra: shift 0")
v_spec_shift(7, 7, "small spectra (3 + 3 bits): no shift, the product is kept exact")
v_spec_shift(65535, 1, "16 + 1 bits: s = 16 + 1 + 2 - 17 = 2")
v_spec_shift(32767, 4095, "15 + 12 bits: s = 12")
v_spec_shift(MX, MX, "17 + 17 bits: s = 19")
v_spec_shift(131072, 131072, "|-2^17| has 18 bits: largest shift, s = 21")

# spectrum multiply: element products
v_spec_mul((3, 1), (1, -1), False, 0, "a * b, no shift: (3+j)(1-j) = 4-2j")
v_spec_mul((3, 1), (1, -1), True, 0, "a * conj(b), no shift: (3+j)(1+j) = 2+4j")
v_spec_mul((MN, MN), (MN, MN), True, 21, "worst case, conj: re = 2 * 2^34 = 2^35, >> 21 = 16384 (fits with margin)")
v_spec_mul((MN, MN), (MN, MN), False, 21, "worst case, plain: im = 2^35 >> 21 = 16384, re = 0")
v_spec_mul((MX, MX), (MX, -MX), True, 19, "37-bit sum: im = 2 * 131071^2 = 34359214082 > 2^34, >> 19 = 65535.000004 -> 65535")
v_spec_mul((1, 0), (1, 0), False, 1, "product exactly +0.5 LSB after the shift rounds up to 1")
v_spec_mul((-1, 0), (1, 0), False, 1, "product exactly -0.5 LSB rounds up to 0")
v_spec_mul((5000, -3000), (-120, 700), True, 8, "typical GPS spectra (13 + 10 bits, s = 8), mixed signs")
v_spec_mul((MX, 0), (MX, 0), False, 0, "a shift that is too small (0 instead of 19) overflows and wraps")

# ---------------------------------------------------------------- layouts
# Per op: (controls used, input groups, output groups). A group is
# (name, 2) for a complex value (re, im) or (name, 1) for a scalar. Must match
# the layouts[] table in test/corner_q18.c.
C2 = 2
LAYOUT = {
    "CORNER_OP_WRAP":        ([], [("v", 1)], [("y", 1)]),
    "CORNER_OP_ADD":         ([], [("a", C2), ("b", C2)], [("y", C2)]),
    "CORNER_OP_SUB":         ([], [("a", C2), ("b", C2)], [("y", C2)]),
    "CORNER_OP_MUL_NEG_J":   ([], [("a", C2)], [("y", C2)]),
    "CORNER_OP_MUL_POS_J":   ([], [("a", C2)], [("y", C2)]),
    "CORNER_OP_ROUND_SHIFT": (["sh"], [("v.re", 1), ("v.im", 1)], [("y", C2)]),
    "CORNER_OP_MUL":         (["sh"], [("x", C2), ("w", C2)], [("y", C2)]),
    "CORNER_OP_SCALE_POW2":  (["s"], [("a", C2)], [("y", C2)]),
    "CORNER_OP_TWIDDLE":     (["inverse"], [("m", 1)], [("w", C2)]),
    "CORNER_OP_BFLY":        (["inverse", "sh", "tw_stage"],
                              [("x0", C2), ("x1", C2), ("x2", C2), ("x3", C2),
                               ("wk", C2), ("w2k", C2), ("w3k", C2)],
                              [("y0", C2), ("y1", C2), ("y2", C2), ("y3", C2)]),
    "CORNER_OP_FFT_IMPULSE": ([], [("N", 1), ("v", C2)], [("X0", C2), ("Xk", C2)]),
    "CORNER_OP_FFT_DC":      ([], [("N", 1), ("v", C2)], [("X0", C2), ("Xk", C2)]),
    "CORNER_OP_SPEC_SHIFT":  ([], [("mag_a", 1), ("mag_b", 1)], [("s", 1)]),
    "CORNER_OP_SPEC_MUL":    (["conj", "sh"], [("a", C2), ("b", C2)], [("y", C2)]),
}

# ---------------------------------------------------------------- write C
out = os.path.join(root, "test", "corner_q18_vectors.c")
with open(out, "w", newline="\r\n") as f:
    f.write("/*\n * corner_q18_vectors.c - GENERATED by tools/gen_corner_vectors.py, do not edit.\n"
            " *\n * Expected results come from an independent Python model of the q18 / cq18\n"
            " * rules (unbounded integers), not from the C library. Field meanings: see\n"
            " * corner_q18.h.\n */\n#include \"corner_q18.h\"\n\n")
    f.write("/*\n * Each entry is preceded by a one-line decoding of its fields, e.g.\n"
            " *   73 SPEC_MUL conj=0 sh=0 : a=(3,1) b=(1,-1) -> y=(4,-2) ovf=0\n"
            " * Complex values are (re,im). Unused in[] / out[] slots are left out\n"
            " * (they are zero).\n */\n")
    f.write("const corner_q18_vector_t corner_q18_vectors[] = {\n")

    def trimmed(vals):
        vals = list(vals)
        while len(vals) > 1 and vals[-1] == 0:
            vals.pop()
        return ", ".join(str(x) for x in vals)

    def decode(groups, vals):
        vals = list(vals) + [0] * 16
        parts, k = [], 0
        for name, width in groups:
            if width == 2:
                parts.append("%s=(%d,%d)" % (name, vals[k], vals[k + 1]))
            else:
                parts.append("%s=%d" % (name, vals[k]))
            k += width
        return " ".join(parts)

    for idx, (op, d, sh, tws, ins, outs, ovf, why) in enumerate(V):
        ctrls, in_groups, out_groups = LAYOUT[op]
        cvals = {"inverse": d, "conj": d, "sh": sh, "s": sh, "tw_stage": tws}
        ctrl_txt = "".join(" %s=%d" % (c, cvals[c]) for c in ctrls)
        f.write("  /* %2d %s%s : %s -> %s ovf=%d */\n" % (
            idx, op[len("CORNER_OP_"):], ctrl_txt, decode(in_groups, ins), decode(out_groups, outs), ovf))
        f.write("  { .op = %s, .dir = %d, .sh = %d, .tw_stage = %d,\n"
                "    .in = { %s },\n    .out = { %s }, .ovf = %d,\n    .why = \"%s\" },\n" % (
                    op, d, sh, tws, trimmed(ins), trimmed(outs), ovf, why))
    f.write("};\n\nconst uint32_t corner_q18_vector_count = %du;\n" % len(V))
print("wrote", len(V), "vectors to", out)
