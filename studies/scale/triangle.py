#!/usr/bin/env python3
"""Third-coupling (SU(3)) unification lock for x = 1 - (M_W/M_Z)^2.

One loop is exact (fractions.Fraction); two loops is a float RK4 with
bisection on x(M_Z).  Nothing is fitted: alpha_em(M_Z) and alpha_s(M_Z) are
the measured inputs and x is an output.  Stdlib only.

Conventions.  t = ln(Lambda/mu) > 0 and
    1/alpha_i(mu) = 1/alpha_i(Lambda) + b_i t/(2 pi),
b_Y = 41/6, b_2 = -19/6, b_3 = -7 at n_g = 3 (Q = T3 + Y, one Higgs).
Unification with normalization k: alpha_3 = alpha_2 = alpha_G and
alpha_Y = alpha_G / k, i.e. A_3 = A_2 = G and A_Y = k G, where A_i = 1/alpha_i.
Writing a = A_Y + A_2 = 1/alpha_em and as = A_3 = 1/alpha_s:

    a  = (1+k) G + (b_2 + b_Y) tau
    as = G + b_3 tau,                tau = t/(2 pi)

so  tau = [a - (1+k) as] / D,  D = b_2 + b_Y - (1+k) b_3,  G = as - b_3 tau,
and x = A_2/a = [as + (b_2 - b_3) tau]/a reduces to

    x = P_k + Q_k (alpha/alpha_s),   P_k = s/D,  Q_k = 1 - (1+k) s/D,
    s = b_2 - b_3.
"""

from fractions import Fraction as F
import math

# ---------------------------------------------------------------- one loop
BY0, B20, B30 = F(41, 6), F(-19, 6), F(-7)
NG0 = 3


def bcoef(n_g):
    """b_Y, b_2, b_3 with n_g kept explicit.

    Each extra family adds 4/3 to b_2 and b_3 and 20/9 to b_Y, so the shift is
    proportional to (n_g - 3) with the n_g = 3 values above.
    """
    d = F(n_g) - NG0
    return (BY0 + F(20, 9) * d, B20 + F(4, 3) * d, B30 + F(4, 3) * d)


def closed(k, n_g=NG0):
    """P, Q, D, s for x = P + Q (alpha/alpha_s); tau = N/D."""
    bY, b2, b3 = bcoef(n_g)
    D = (b2 + bY) - (1 + k) * b3
    s = b2 - b3
    return s / D, 1 - (1 + k) * s / D, D, s


K53, K1 = F(5, 3), F(1)
P53, Q53, D53, S53 = closed(K53)
P1, Q1, D1, S1 = closed(K1)

# exact rational identities
assert (P53, Q53, D53) == (F(23, 134), F(109, 201), F(67, 3))
assert (P1, Q1, D1) == (F(23, 106), F(30, 53), F(53, 3))
assert S53 == F(23, 6) and S1 == F(23, 6)

# n_g dependence: k = 5/3 is exactly n_g independent, k = 1 is not.
for ng in (1, 2, 3, 4, 5, 7, 10):
    assert closed(K53, ng)[:3] == (P53, Q53, D53)
assert closed(K1, 4)[:2] != (P1, Q1)
assert closed(K1, 4)[2] == F(53, 3) + F(8, 9)          # D shifts by (8/9) n_g
assert (F(4, 3) + F(20, 9)) - (1 + K53) * F(4, 3) == 0  # why k = 5/3 holds

# measured inputs (PDG 2024, MSbar)
AH = F(127930, 1000)          # 1/alpha-hat(M_Z)
AHS = F(8, 1000)              # its uncertainty
ALS = F(118, 1000)            # alpha_s(M_Z)
ALSS = F(9, 10000)            # its uncertainty
AS = 1 / ALS                  # 1/alpha_s
R = 1 / (AH * ALS)            # alpha/alpha_s

X53 = P53 + Q53 * R
X1 = P1 + Q1 * R


def tau_of(k):
    return (AH - (1 + k) * AS) / closed(k)[2]


TAU53, TAU1 = tau_of(K53), tau_of(K1)
T53, T1 = float(TAU53) * 2.0 * math.pi, float(TAU1) * 2.0 * math.pi
MZ = 91.1880
G53 = AS - B30 * TAU53
G1 = AS - B30 * TAU1


def x_err(P, Q):
    lo_a = P + Q / ((AH - AHS) * ALS)
    hi_a = P + Q / ((AH + AHS) * ALS)
    lo_s = P + Q / (AH * (ALS + ALSS))
    hi_s = P + Q / (AH * (ALS - ALSS))
    da = float(abs(hi_a - lo_a)) / 2.0
    ds = float(abs(hi_s - lo_s)) / 2.0
    return da, ds, math.hypot(da, ds)


E53 = x_err(P53, Q53)
E1 = x_err(P1, Q1)

S2PDG = 0.23129
DREF = 0.00004
DFROZ = 0.00023
XTGT = 0.22305

print("one loop, exact (PDG 2024 inputs, conditional)")
for name, k, P, Q, D, x, tau, tt, gg, ee in (
    ("k=5/3", K53, P53, Q53, D53, X53, TAU53, T53, G53, E53),
    ("k=1  ", K1, P1, Q1, D1, X1, TAU1, T1, G1, E1),
):
    print("  %s P=%s Q=%s D=%s" % (name, P, Q, D))
    print("    x = %.6f  (1/alpha_G = %.3f)" % (float(x), float(gg)))
    print("    t/(2pi) = %.6f   t = %.5f   Lambda/M_Z = %.3e"
          % (float(tau), tt, math.exp(tt)))
    print("    Lambda = %.3e GeV" % (MZ * math.exp(tt)))
    print("    dx from alpha-hat %.2e, from alpha_s %.2e, total %.2e"
          % (ee[0], ee[1], ee[2]))
    miss_ref = float(x - F(23129, 100000))
    miss_frz = float(x - F(22305, 100000))
    print("    miss vs PDG MSbar sin^2 = %+.5f = %+.1f sigma_ref = %+.0f x 0.00023"
          % (miss_ref, miss_ref / DREF, miss_ref / DFROZ))
    print("    miss vs frozen 0.22305  = %+.5f = %+.1f sigma_frozen"
          % (miss_frz, miss_frz / DFROZ))

assert 0 < X53 < X1 < 1
assert float(X1 - F(23129, 100000)) * float(X53 - F(23129, 100000)) < 0
assert math.exp(T1) > math.exp(T53)          # k = 1 unifies later
assert float(G53) > 0 and float(G1) > 0
assert E53[2] > 1e-4 and E1[2] > 1e-4        # alpha_s dominates

# ------------------------------------------------- one-loop pair crossings
S2M = F(23129, 100000)
A2M, AYM, A1M, A3M = S2M * AH, (1 - S2M) * AH, F(3, 5) * (1 - S2M) * AH, 1 / ALS
bY3, b2_3, b3_3 = bcoef(NG0)


def cross_t(Ai, bi, Aj, bj):
    """u = ln(mu/M_Z) where A_i = A_j at one loop, or None if u <= 0."""
    u = 2.0 * math.pi * float(Ai - Aj) / float(bi - bj)
    return u if u > 0 else None


DIA53 = [("A1=A2", cross_t(A1M, F(41, 10), A2M, b2_3)),
         ("A1=A3", cross_t(A1M, F(41, 10), A3M, b3_3)),
         ("A2=A3", cross_t(A2M, b2_3, A3M, b3_3))]
DIA1 = [("AY=A2", cross_t(AYM, bY3, A2M, b2_3)),
        ("AY=A3", cross_t(AYM, bY3, A3M, b3_3)),
        ("A2=A3", cross_t(A2M, b2_3, A3M, b3_3))]
print("one-loop pairwise crossings with measured couplings (sin^2 = 0.23129)")
for nm, dd in (("k=5/3", DIA53), ("k=1", DIA1)):
    print("  %s: %s" % (nm, ", ".join(
        "%s at t=%.2f" % (a, b) if b is not None else "%s at t<0" % a
        for a, b in dd)))
    vals = [b for _, b in dd if b is not None]
    assert len(vals) == 3
    assert max(vals) - min(vals) > 1.0           # no common point
for a, b in DIA1:
    assert b is not None and b > 0               # k=1 crossings are far away

# ---------------------------------------------------------------- two loops
INV2PI = 1.0 / (2.0 * math.pi)
INV8PI2 = 1.0 / (8.0 * math.pi ** 2)
B1, B2F, B3F = 41.0 / 10.0, -19.0 / 6.0, -7.0
C = ((199.0 / 50.0, 27.0 / 10.0, 44.0 / 5.0),
     (9.0 / 10.0, 35.0 / 6.0, 12.0),
     (11.0 / 10.0, 4.5, -26.0))


def deriv_full(y1, y2, y3):
    a1, a2, a3 = 1.0 / y1, 1.0 / y2, 1.0 / y3
    return (-B1 * INV2PI - (C[0][0] * a1 + C[0][1] * a2 + C[0][2] * a3) * INV8PI2,
            -B2F * INV2PI - (C[1][0] * a1 + C[1][1] * a2 + C[1][2] * a3) * INV8PI2,
            -B3F * INV2PI - (C[2][0] * a1 + C[2][1] * a2 + C[2][2] * a3) * INV8PI2)


def deriv_free(y1, y2, y3):
    return (-B1 * INV2PI, -B2F * INV2PI, -B3F * INV2PI)


def _step(y1, y2, y3, hh, d):
    k1 = d(y1, y2, y3)
    k2 = d(y1 + 0.5 * hh * k1[0], y2 + 0.5 * hh * k1[1], y3 + 0.5 * hh * k1[2])
    k3 = d(y1 + 0.5 * hh * k2[0], y2 + 0.5 * hh * k2[1], y3 + 0.5 * hh * k2[2])
    k4 = d(y1 + hh * k3[0], y2 + hh * k3[1], y3 + hh * k3[2])
    return (y1 + hh / 6.0 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]),
            y2 + hh / 6.0 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]),
            y3 + hh / 6.0 * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2]))


def run(y1, y2, y3, kmix, d, h=0.01, ucap=80.0):
    """Integrate to the first u with (5/3) y1 / k = y2.  Returns (u, state)."""
    s = (5.0 / 3.0) / kmix
    u = 0.0
    cp = s * y1 - y2
    while u < ucap - 1e-12:
        nxt = _step(y1, y2, y3, h, d)
        cn = s * nxt[0] - nxt[1]
        if cp == 0.0 or cp * cn < 0.0:
            yy, cc, hh, j = (y1, y2, y3), cp, h / 100.0, 0
            for _ in range(100):
                zz = _step(yy[0], yy[1], yy[2], hh, d)
                cz = s * zz[0] - zz[1]
                if cc * cz <= 0.0:
                    w = 0.0 if cz == cc else cc / (cc - cz)
                    return (u + (j + w) * hh,
                            (yy[0] + w * (zz[0] - yy[0]),
                             yy[1] + w * (zz[1] - yy[1]),
                             yy[2] + w * (zz[2] - yy[2])))
                yy, cc = zz, cz
                j += 1
            raise AssertionError("crossing refinement failed")
        y1, y2, y3 = nxt
        cp = cn
        u += h
    return None


AHF, ALSF, S2F = float(AH), float(ALS), float(S2M)


def y_init(x):
    ay = (1.0 - x) * AHF
    return (0.6 * ay, x * AHF, 1.0 / ALSF)


def g_of(x, kmix, d):
    y1, y2, y3 = y_init(x)
    r = run(y1, y2, y3, kmix, d)
    assert r is not None, "no meeting above M_Z for x=%r" % x
    u, (a1, a2, a3) = r
    return a3 - (5.0 / 3.0) / kmix * a1, u, a2


def root(kmix, d):
    xs = [0.12, 0.17, 0.22, 0.27, 0.32]
    vals = [(x,) + g_of(x, kmix, d)[:2] for x in xs]
    br = None
    for i in range(len(xs) - 1):
        if vals[i][1] * vals[i + 1][1] < 0.0:
            br = (vals[i][0], vals[i + 1][0])
            break
    assert br is not None, vals
    lo, hi = br
    glo = g_of(lo, kmix, d)[0]
    for _ in range(26):
        mid = 0.5 * (lo + hi)
        gm = g_of(mid, kmix, d)[0]
        if glo * gm <= 0.0:
            hi = mid
        else:
            lo, glo = mid, gm
    x = 0.5 * (lo + hi)
    g, u, _ = g_of(x, kmix, d)
    return x, u, g


XF53, UF53, GF53 = root(5.0 / 3.0, deriv_full)
XF1, UF1, GF1 = root(1.0, deriv_full)
assert abs(GF53) < 1e-7 and abs(GF1) < 1e-7
assert abs(XF53 - float(X53)) < 0.02 and abs(XF1 - float(X1)) < 0.02
assert abs(XF53 - float(X53)) > 1e-5 and abs(XF1 - float(X1)) > 1e-5

print("two loop, RK4 h=0.01, Yukawa neglected")
for nm, xf, uf, x1l, t1l in (("k=5/3", XF53, UF53, float(X53), T53),
                             ("k=1  ", XF1, UF1, float(X1), T1)):
    print("  %s x = %.6f   t = %.4f   Lambda = %.3e GeV   shift = %+.6f"
          % (nm, xf, uf, MZ * math.exp(uf), xf - x1l))
    print("     miss vs PDG MSbar = %+.5f = %+.0f sigma_ref = %+.0f x 0.00023"
          % (xf - S2F, (xf - S2F) / DREF, (xf - S2F) / DFROZ))
    assert 0.15 < xf < 0.32
    assert abs(uf - t1l) < 6.0
    assert abs(xf - S2F) > 0.01

# integrator cross-check: b_ij = 0 must reproduce the closed form
XC53, UC53, _ = root(5.0 / 3.0, deriv_free)
XC1, UC1, _ = root(1.0, deriv_free)
assert abs(XC53 - float(X53)) < 1e-6 and abs(XC1 - float(X1)) < 1e-6
assert abs(UC53 - T53) < 1e-4 and abs(UC1 - T1) < 1e-4
print("free check (b_ij = 0): x = %.9f vs %.9f, t = %.6f vs %.6f"
      % (XC53, float(X53), UC53, T53))
# ------------------------------------------- where the k = 1 triangle closes
MPL = 1.220890e19          # GeV, CODATA 2022 Planck mass energy equivalent
L1_one, L1_two = MZ * math.exp(T1), MZ * math.exp(UF1)
L53_one, L53_two = MZ * math.exp(T53), MZ * math.exp(UF53)
assert L1_one > MPL > L1_two > MPL / math.sqrt(8.0 * math.pi)
assert L53_two < L53_one < MPL / 1.0e4
print("k=1 closes at Lambda/M_Pl = %.3f (one loop), %.3f (two loops); x there misses"
      % (L1_one / MPL, L1_two / MPL))

# --------------------- known external comparison, not part of the source
# The minimal supersymmetric spectrum, placed at M_Z, changes the slopes to
# b = (33/5, 1, -3) in GUT normalization, i.e. b_Y = 11. Its particles have not
# been observed and its mass scale is one more input; shown only to separate a
# failure of the lock from a failure of the spectrum.
def closed_b(k, bY, b2, b3):
    D = (b2 + bY) - (1 + k) * b3
    s = b2 - b3
    return s / D, 1 - (1 + k) * s / D

BYS, B2S, B3S = F(5, 3) * F(33, 5), F(1), F(-3)
P53S, Q53S = closed_b(K53, BYS, B2S, B3S)
P1S, Q1S = closed_b(K1, BYS, B2S, B3S)
assert (P53S, Q53S) == (F(1, 5), F(7, 15))
assert (P1S, Q1S) == (F(2, 9), F(5, 9))
XS53, XS1 = P53S + Q53S * R, P1S + Q1S * R
assert abs(float(XS53) - S2F) < 0.001 < abs(float(XS1) - S2F)
print("supersymmetric slopes (external, unobserved): k=5/3 x = %.5f, k=1 x = %.5f"
      % (float(XS53), float(XS1)))
print("all assertions passed")
