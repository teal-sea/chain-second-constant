#!/usr/bin/env python3
"""Retrospective audit: can Chain Theory's own discrete depth ladder serve as the
electroweak stopping lock?

Read-only context: the five source facts F1 to F5 were extracted by the parent from
pinned material; nothing here imports, executes or writes near the source tree.
Exact parts use fractions.Fraction only. Floats appear only for logarithms and for
the measured inputs, and every float block is labelled.

Measurements below never select anything: N_PREREG is fixed from the source before
any x is computed, and the x table prints every rung.

Run: python -I -B check.py   (stdlib only)
"""
from fractions import Fraction as Fr
import math

# ---------------------------------------------------------------- 0. exact coefficients
# Normalization Q = T3 + Y, SM one loop: b_Y = 41/6, b_2 = -19/6, b_3 = -7.
B_Y = Fr(41, 6)
B_2 = Fr(-19, 6)
B_3 = Fr(-7)


def coef(x):
    """C(x) = x b_Y - (1 - x) b_2, slope of x = sin^2 theta per alpha/(2 pi) of t."""
    return x * B_Y - (1 - x) * B_2


C_38 = coef(Fr(3, 8))
C_12 = coef(Fr(1, 2))
assert C_38 == Fr(109, 24), C_38
assert C_12 == Fr(5), C_12


# ---------------------------------------------------------------- 1. functional form, exact
def d2(seq):
    return [seq[i] - 2 * seq[i + 1] + seq[i + 2] for i in range(len(seq) - 2)]


# One loop: 1/alpha_i(t) = a + m t is affine, so exact second differences vanish on any
# uniform grid in t. The common 1/(2 pi) is dropped, as it cannot affect vanishing.
ts = [Fr(j, 3) for j in range(5)]
for b in (B_Y, B_2, B_3):
    inv = [Fr(128) - b * t for t in ts]
    assert all(d == 0 for d in d2(inv)), (b, d2(inv))

# Ladder: g_k proportional to R**(-k), so u_k = 1/g_k proportional to R**k is geometric
# with exact second difference R**k (R - 1)**2, nonzero at every rung.
for R in (36, 81):
    u = [Fr(R) ** k for k in range(6)]
    dd = d2(u)
    assert dd[0] == Fr((R - 1) ** 2)
    assert all(dd[i] == Fr(R) ** i * Fr((R - 1) ** 2) for i in range(len(dd)))
    assert all(d != 0 for d in dd)

# An affine rung-to-log map k = c t + d (c != 0) samples t on a uniform grid, hence k on a
# uniform grid with nonzero rational step delta = c h. A geometric sequence u_k = R**k
# sampled at spacing delta is also geometric with ratio rho = R**delta, and a sequence that
# is both arithmetic and geometric is constant: v0 (rho - 1)**2 = 0 forces rho = 1. Exact
# checks: (a) arithmetic second differences are zero, (b) no nonzero delta gives R**delta = 1.
for R in (36, 81):
    for c in (1, -1, 2, -3, 5):          # integer slope, unit grid: exact sample points
        for d in (0, 1, -2):
            k = [c * t + d for t in (0, 1, 2)]
            v = [Fr(R) ** kk for kk in k]
            assert d2(v)[0] == Fr(R) ** d * (Fr(R) ** c - 1) ** 2
            assert d2(v)[0] != 0                       # exponential, not affine
            rho = Fr(R) ** c
            w = [Fr(1), rho, rho * rho]
            assert d2(w)[0] == (rho - 1) ** 2 and d2(w)[0] != 0
for R in (36, 81):
    for p in (-7, -5, -3, -1, 1, 2, 3, 5, 7):
        for q in (1, 2, 3, 5, 7):
            # R**delta = 1 with delta = p/q would give R**p = 1: impossible for R >= 2.
            assert Fr(R) ** p != 1

# The map that would actually match is logarithmic, k(t) = ln((a + m t)/A)/ln R, which is
# not affine. Float sample: its second difference in t is nonzero.
for R in (36, 81):
    ks = [math.log(1.0 + 0.1 * j) / math.log(R) for j in range(5)]
    assert all(abs(v) > 1e-4 for v in d2(ks))

# ---------------------------------------------------------------- 2. magnitude (floats, measured)
ALPHA_INV_MZ = 127.930      # measured (PDG 2024), alpha-hat(M_Z)**-1
SIN2_MZ = 0.23129           # measured (PDG 2024), used only to split alpha_em into 2 and Y
ALPHA_S_MZ = 0.1180         # measured (PDG 2024)
M_Z = 91.1880               # GeV
M_PL = 1.220890e19          # GeV
T_PL = math.log(M_PL / M_Z)
assert 39.4 < T_PL < 39.5

inv0 = {"Y": (1.0 - SIN2_MZ) * ALPHA_INV_MZ,
        "2": SIN2_MZ * ALPHA_INV_MZ,
        "3": 1.0 / ALPHA_S_MZ}
bfl = {"Y": float(B_Y), "2": float(B_2), "3": float(B_3)}
LN36 = math.log(36.0)

total = {}
for k in ("Y", "2", "3"):
    invP = inv0[k] - bfl[k] * T_PL / (2.0 * math.pi)
    assert invP > 0
    f_a = inv0[k] / invP                     # alpha(M_Pl)/alpha(M_Z)
    f_g = math.sqrt(f_a)
    total[k] = (f_a, f_g)
    # the whole 17-decade SM change stays below one ladder rung, in alpha and in g
    assert max(f_a, 1.0 / f_a) < 36.0
    assert max(f_g, 1.0 / f_g) < 36.0

per_rung = {}
for k in ("Y", "2", "3"):
    # exact one-loop change over the first ln 36 above M_Z (no linearization)
    inv1 = inv0[k] - bfl[k] * LN36 / (2.0 * math.pi)
    f_a = inv0[k] / inv1
    per_rung[k] = (f_a, math.sqrt(f_a))
    assert max(f_a, 1.0 / f_a) < 36.0

worst_total_a = max(max(f, 1.0 / f) for f, _ in total.values())
worst_total_g = max(max(f, 1.0 / f) for _, f in total.values())
assert worst_total_a < 36.0 and worst_total_g < 36.0
assert 36.0 / worst_total_g > 10.0     # ladder coupling read as g
assert 36.0 / worst_total_a > 5.0      # ladder coupling read as alpha

# ---------------------------------------------------------------- 3. x(n), postulate P
ALPHA = 1.0 / ALPHA_INV_MZ
K = ALPHA * LN36 / (2.0 * math.pi)
TARGET, SIG = 0.22305, 0.00023
N_PREREG = 6                # F5: the exponent of the source scale 36^-6 in electron units; fixed in advance

table = {}
for name, xuv in (("3/8", Fr(3, 8)), ("1/2", Fr(1, 2))):
    c = float(coef(xuv))
    step = K * c
    tab = [(n, float(xuv) - n * step) for n in range(1, 16)]
    assert all(tab[i + 1][1] < tab[i][1] for i in range(len(tab) - 1))
    table[name] = (step, tab)
    x6 = dict(tab)[N_PREREG]
    assert abs(x6 - (float(xuv) - N_PREREG * step)) < 1e-15
    assert abs(x6 - TARGET) > SIG            # pre-registered rung: miss for both x_UV
    assert abs(x6 - TARGET) / SIG > 100.0

# Robustness, not a prediction: hold 1/alpha_em = 127.930 at the top of the run instead
# of at M_Z (the formula above is exact at one loop with alpha_em fixed at M_Z).
# Still a miss at n = 6 for both boundary values.
for name, xuv in (("3/8", Fr(3, 8)), ("1/2", Fr(1, 2))):
    invY0 = (1.0 - float(xuv)) * ALPHA_INV_MZ
    inv20 = float(xuv) * ALPHA_INV_MZ
    t = N_PREREG * LN36
    invY = invY0 + float(B_Y) * t / (2.0 * math.pi)
    inv2 = inv20 + float(B_2) * t / (2.0 * math.pi)
    x = (1.0 / invY) / ((1.0 / invY) + (1.0 / inv2))
    assert abs(x - TARGET) > 0.03

# The running gives the MSbar value at M_Z, so the like-for-like reference is 0.23129(4).
S2_REF, S2_SIG = 0.23129, 0.00004
for name, (step, tab) in table.items():
    assert all(abs(v - S2_REF) > 0.001 for _, v in tab)
    assert all(abs(v - TARGET) > 0.002 for _, v in tab)

# Anchor robustness: rung 0 at the electron mass (the source unit) instead of M_Z.
M_E = 0.51099895069e-3      # GeV, CODATA 2022
SHIFT = math.log(M_Z / M_E) / LN36
anchored = {}
for name, xuv in (("3/8", Fr(3, 8)), ("1/2", Fr(1, 2))):
    c = float(coef(xuv))
    rows = []
    for n in range(4, 25):                     # n >= 4 puts the rung above M_Z
        t = n * LN36 - math.log(M_Z / M_E)
        assert t > 0
        rows.append((n, float(xuv) - ALPHA * c * t / (2.0 * math.pi)))
    assert all(abs(v - S2_REF) > 0.001 and abs(v - TARGET) > 0.002 for _, v in rows)
    anchored[name] = rows

# The depth 14 the metric chapter also writes (06-cell-2-2-metric-and-horizon.tex:124)
# is row 14 of the table above: a miss for both boundary values.
for name, (step, tab) in table.items():
    assert abs(dict(tab)[14] - TARGET) > 0.03

# ---------------------------------------------------------------- 4. look-elsewhere
for name, (step, tab) in table.items():
    frac = 2.0 * SIG / step
    assert 0.015 < frac < 0.03
    expect = len(tab) * 2.0 * SIG / step
    assert 0.25 < expect < 0.45
    near = min(tab, key=lambda r: abs(r[1] - TARGET))
    assert abs(near[1] - TARGET) / SIG > 30.0

# ---------------------------------------------------------------- report
print("exact: C(3/8) = %s, C(1/2) = %s" % (C_38, C_12))
print("t_P = %.4f" % T_PL)
print("SM total change M_Z -> M_Pl (alpha factor, g factor):")
for k in ("Y", "2", "3"):
    print("  %s: alpha %.4f  g %.4f" % (k, total[k][0], total[k][1]))
print("SM change over the first ln 36 above M_Z, exact one loop (alpha, g):")
for k in ("Y", "2", "3"):
    print("  %s: alpha %.4f  g %.4f" % (k, per_rung[k][0], per_rung[k][1]))
print("worst total alpha change %.4f, worst total g change %.4f, one rung g = 36"
      % (worst_total_a, worst_total_g))
print("x(n) = x_UV - n * (alpha C ln36 / 2 pi), alpha = 1/127.930")
for name, (step, tab) in table.items():
    print("  x_UV = %s, step per rung = %.6f" % (name, step))
    print("   " + "  ".join("n=%2d %.6f" % (n, v) for n, v in tab[:8]))
    print("   " + "  ".join("n=%2d %.6f" % (n, v) for n, v in tab[8:]))
    x6 = dict(tab)[N_PREREG]
    print("   pre-registered n=6: x = %.6f, target 0.22305, dev %+.5f = %.0f sigma, MISS"
          % (x6, x6 - TARGET, abs(x6 - TARGET) / SIG))
    near = min(tab, key=lambda r: abs(r[1] - TARGET))
    print("   nearest rung (not a prediction): n=%d, dev %+.5f = %.0f sigma"
          % (near[0], near[1] - TARGET, abs(near[1] - TARGET) / SIG))
    print("   spacing %.6f, axis fraction within +-0.00023 of a rung: %.3f, expected hits in 15 rungs: %.2f"
          % (step, 2.0 * SIG / step, 15 * 2.0 * SIG / step))
print("anchor at the electron mass: shift %.4f rungs; nearest rows to 0.22305:" % SHIFT)
for name, rows in anchored.items():
    near = min(rows, key=lambda r: abs(r[1] - TARGET))
    print("   x_UV = %s: n=%d x=%.6f (%+.5f), no row within 0.002 of either reference"
          % (name, near[0], near[1], near[1] - TARGET))
print("verdict: no stopping lock in the source (F1 zero transfer, F2 scale map open, F4 Z off tower);")
print("         ladder fails the form test and the magnitude test; P is a new postulate.")
