#!/usr/bin/env python3
"""Continuum one-loop lock count for SU(2) x U(1) weak mixing.

Exact rational beta coefficients and the monotonicity theorem (Fractions only),
then clearly separated float diagnostics (log, exp and pi only).

Nothing here is fitted to any target. Reference values enter ONLY in the
labelled inverse diagnostics (Task 4), the pre-registered Planck test (Task 5)
and the alpha-reading test (Task 6). Stdlib only.
"""
from fractions import Fraction as F
import math

# ----------------------------------------------------------------------------
# Task 1.  One-loop beta coefficients, EXACT, with n_g and n_H as parameters.
#
#   b = -(11/3) C2(adj) + (2/3) sum_Weyl T(R) + (1/3) sum_complex-scalar T(R)
#   U(1)_Y: the Casimir term is 0 and Y^2 is summed over components.
# ----------------------------------------------------------------------------

def bY(n_g, n_H):
    y2_fam = (F(1, 6) + F(4, 3) + F(1, 3) + F(1, 2) + F(1))   # = 10/3
    y2_higgs = F(1, 2)
    return F(2, 3) * y2_fam * n_g + F(1, 3) * y2_higgs * n_H

def b2(n_g, n_H):
    ferm = (F(3, 2) + F(1, 2)) * n_g          # per family = 2
    higgs = F(1, 2)
    return -F(11, 3) * 2 + F(2, 3) * ferm + F(1, 3) * higgs * n_H

def b3(n_g, n_H):
    ferm = (F(1, 1) + F(1, 2) + F(1, 2)) * n_g   # per family = 2
    return -F(11, 3) * 3 + F(2, 3) * ferm        # Higgs is colour singlet

def lin3(f):
    """Coefficients (const, c_ng, c_nH) of a function linear in n_g, n_H."""
    c = f(0, 0)
    return (c, f(1, 0) - c, f(0, 1) - c)

BY, B2, B3 = lin3(bY), lin3(b2), lin3(b3)
assert BY == (F(0), F(20, 9), F(1, 6)), BY
assert B2 == (-F(22, 3), F(4, 3), F(1, 6)), B2
assert B3 == (-F(11), F(4, 3), F(0)), B3

# physical inputs (INPUTS, stated not derived)
N_G, N_H = 3, 1
by, b2v, b3v = bY(N_G, N_H), b2(N_G, N_H), b3(N_G, N_H)
b1gut = F(3, 5) * by
assert by == F(41, 6)
assert b2v == -F(19, 6)
assert b3v == -F(7)
assert b1gut == F(41, 10)
assert b2v + by == F(11, 3)      # > 0  => 1/alpha_em strictly decreasing in mu
assert b3v < 0                    # asymptotic freedom

# ----------------------------------------------------------------------------
# Task 2.  Theorem: x(tau) = x_UV - alpha*tau*C(x_UV), C(x)=x*bY-(1-x)*b2,
# tau = t/(2*pi), when x(Lambda)=x_UV and 1/alpha_em(mu)=1/alpha at the end.
# ----------------------------------------------------------------------------

def C_of(xin, n_g=N_G, n_H=N_H):
    return xin * bY(n_g, n_H) - (1 - xin) * b2(n_g, n_H)

def theorem_x(x_uv, alpha_L, tau, n_g=N_G, n_H=N_H):
    A = x_uv / alpha_L + b2(n_g, n_H) * tau
    B = (1 - x_uv) / alpha_L + bY(n_g, n_H) * tau
    alpha = 1 / (A + B)
    return A / (A + B), alpha

for x_uv, aL, tau in [
    (F(3, 8), F(1), F(2, 7)),
    (F(1, 2), F(1), F(3, 5)),
    (F(1, 3), F(7, 5), F(5, 11)),
    (F(2, 5), F(9, 4), F(1, 13)),
    (F(3, 10), F(2), F(7, 3)),
    (F(4, 9), F(5, 8), F(11, 6)),
]:
    x_direct, alpha = theorem_x(x_uv, aL, tau)
    x_closed = x_uv - alpha * tau * C_of(x_uv)
    assert x_direct == x_closed, (x_uv, aL, tau, x_direct, x_closed)
    assert C_of(x_uv) != 0

C38, C12 = C_of(F(3, 8)), C_of(F(1, 2))
assert C38 == F(109, 24)
assert C12 == F(5)
assert C38 > 0 and C12 > 0           # strictly monotone in tau

# ----------------------------------------------------------------------------
# Task 3.  n_g dependence of C at the two UV values.
# ----------------------------------------------------------------------------
def C_uv(x_uv):
    return lin3(lambda ng, nh: x_uv * bY(ng, nh) - (1 - x_uv) * b2(ng, nh))

C38_ng, C12_ng = C_uv(F(3, 8)), C_uv(F(1, 2))
assert C38_ng == (F(55, 12), F(0), -F(1, 24)), C38_ng      # n_g independent
assert C12_ng == (F(11, 3), F(4, 9), F(0)), C12_ng
assert C38_ng[1] == F(0)
# why 3/8: complete-family ratio b2_fam/bY_fam = (4/3)/(20/9) = 3/5 = x/(1-x)
assert F(4, 3) / F(20, 9) == F(3, 5)
assert F(3, 8) / (1 - F(3, 8)) == F(3, 5)
assert F(3, 5) * F(20, 9) == F(4, 3)     # GUT-normalised family b_1 == b_2

# ----------------------------------------------------------------------------
# Task 4.  Diagnostics (INVERSE, not predictions).  Floats only from here.
# ----------------------------------------------------------------------------
x_a, x_b = float(F(3, 8)), float(F(1, 2))
C_a, C_b = float(C38), float(C12)

alpha_inv = 127.930
alpha = 1.0 / alpha_inv
x_pdg = 0.23129                 # MSbar sin^2 theta-hat(M_Z), measured
x_on = 0.22305                  # frozen on-shell target, CODATA 2022
x_err = 0.00023
alpha_inv_cand = 137.035999189566

M_Z, M_Pl = 91.1880, 1.220890e19
t_Pl = math.log(M_Pl / M_Z)
t_red = t_Pl - 0.5 * math.log(8.0 * math.pi)

def t_lock(x_uv, x_t, Cv, a):
    return 2.0 * math.pi * (x_uv - x_t) / (a * Cv)

rows = []
for label, x_uv, Cv in (("3/8", x_a, C_a), ("1/2", x_b, C_b)):
    for tname, x_t, a in (
        ("PDG-MSbar", x_pdg, alpha),
        ("on-shell", x_on, alpha),
        ("PDG,cand-alpha", x_pdg, 1.0 / alpha_inv_cand),
    ):
        t = math.pi * 2.0 * (x_uv - x_t) / (a * Cv)
        rows.append((label, tname, t, math.exp(t), a * Cv))
        assert t > 0.0

dt_a = x_err * 2.0 * math.pi / (alpha * C_a)
dt_b = x_err * 2.0 * math.pi / (alpha * C_b)
gap_a = 2.0 * math.pi * (x_pdg - x_on) / (alpha * C_a)
gap_b = 2.0 * math.pi * (x_pdg - x_on) / (alpha * C_b)

# ----------------------------------------------------------------------------
# Task 5.  Pre-registered single-scale lock at the Planck scale.
# ----------------------------------------------------------------------------
plk = []
for label, x_uv, Cv in (("3/8", x_a, C_a), ("1/2", x_b, C_b)):
    for tname, t in (("M_Pl", t_Pl), ("M_Pl/sqrt(8pi)", t_red)):
        xv = x_uv - alpha * (t / (2.0 * math.pi)) * Cv
        plk.append((label, tname, t, xv))
        assert abs(xv - x_pdg) > x_err and abs(xv - x_on) > x_err

# ----------------------------------------------------------------------------
# Task 6.  Alpha-reading theorem.  Exact slopes; floats for logs only.
#   1/alpha_em = 127.930 - (11/3) t_MZ/(2pi)      (decreasing in mu)
#   1/alpha_2  = x*127.930 + (19/6) t_MZ/(2pi)    (increasing in mu, AF)
#   1/alpha_Y  = (1-x)*127.930 - (41/6) t_MZ/(2pi)(decreasing in mu)
# ----------------------------------------------------------------------------
K_EM, K_2, K_Y = b2v + by, -b2v, by
assert K_EM == F(11, 3) and K_2 == F(19, 6) and K_Y == F(41, 6)

inv_em0 = F(127930, 1000)
inv_2_0 = F(23129, 100000) * inv_em0
inv_Y_0 = (1 - F(23129, 100000)) * inv_em0
inv_1_0 = F(3, 5) * inv_Y_0
cand = F(137035999189566, 10**12)

def t_reading(target, start, K):
    # start + K*t/(2pi) = target  =>  t = (target-start)*2pi/K
    return 2.0 * math.pi * float((target - start) / K)

tEM = t_reading(cand, inv_em0, -K_EM)
t2 = t_reading(cand, inv_2_0, K_2)
tY = t_reading(cand, inv_Y_0, -K_Y)
assert tEM < 0.0                 # 137.036 above M_Z value, EM decreasing
assert tY < 0.0                  # 137.036 above M_Z value, alpha_Y decreasing
assert t2 > t_Pl                 # alpha_2 reading lies beyond the Planck lock

# Unified reading: alpha_2(Lambda) = alpha_G = 1/137.036 with alpha_Y(Lambda) =
# alpha_G / k. Then 1/alpha_em(Lambda) = (1 + k) * 137.036, already above the
# measured 127.930, and 1/alpha_em only grows on the way down to M_Z (slope
# K_EM > 0 per unit tau). The log that would be needed is negative: exact.
unified = {}
for k in (F(5, 3), F(1)):
    inv_em_top = (1 + k) * cand
    assert inv_em_top > inv_em0
    tau_needed = (inv_em0 - inv_em_top) / K_EM     # inv_em0 = top + K_EM * tau
    assert tau_needed < 0
    unified[k] = (inv_em_top, 2.0 * math.pi * float(tau_needed))

# GUT-normalised crossing alpha_1 = alpha_2 is exactly x = 3/8
assert inv_1_0 > inv_2_0
assert F(3, 8) == F(3, 5) / (1 + F(3, 5))
t_cross = t_lock(x_a, x_pdg, C_a, alpha)
inv_gut = float(inv_2_0) + float(K_2) * t_cross / (2.0 * math.pi)

# ----------------------------------------------------------------------------
# report
# ----------------------------------------------------------------------------
print("bY =", by, " b2 =", b2v, " b3 =", b3v, " b1_GUT =", b1gut)
print("bY(ng) =", BY, "  b2(ng) =", B2, "  b3(ng) =", B3)
print("C(3/8) =", C38, " n_g-part", C38_ng[1], "| C(1/2) =", C12, " n_g-part", C12_ng[1])
print("C(3/8) sym:", C38_ng, "  C(1/2) sym:", C12_ng)
print("t_Pl = %.6f   t_red = %.6f" % (t_Pl, t_red))
print("delta t: 3/8 = %.6f   1/2 = %.6f" % (dt_a, dt_b))
print("scheme gap e-folds: 3/8 = %.6f   1/2 = %.6f" % (gap_a, gap_b))
print("\nTask 4 (INVERSE, not a prediction):")
for label, tname, t, ratio, ac in rows:
    print("  UV=%-3s %-14s t_req=%9.5f Lam/M_Z=%.6e alphaC=%.7f underPl=%s"
          % (label, tname, t, ratio, ac, t < t_Pl))
print("\nTask 5 Planck lock:")
for label, tname, t, xv in plk:
    print("  UV=%-3s %-15s t=%8.5f  x=%.6f" % (label, tname, t, xv))
print("\nTask 6, reading 1/%.6f:" % float(cand))
print("  1/a_em(MZ)=%.4f 1/a_2(MZ)=%.4f 1/a_Y(MZ)=%.4f 1/a_1(MZ)=%.4f"
      % (float(inv_em0), float(inv_2_0), float(inv_Y_0), float(inv_1_0)))
print("  t_MZ EM read   = %+.5f  (needs t<0)" % tEM)
print("  t_MZ a_Y read  = %+.5f  (needs t<0)" % tY)
print("  t_MZ a_2 read  = %+.5f  (t_Pl=%.5f; beyond)" % (t2, t_Pl))
for k, (top, tneed) in unified.items():
    print("  unified k=%s: 1/a_em(Lambda) = %.3f > 127.930; needs t = %+.3f < 0"
          % (k, float(top), tneed))
print("  GUT crossing x=3/8 at t=%.4f, 1/a_GUT=%.4f" % (t_cross, inv_gut))
print("\nALL EXACT ASSERTIONS PASSED")
