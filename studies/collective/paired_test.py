#!/usr/bin/env python
"""Exact acceptance test: paired-column detector, direct amplitudes, shared t.

Model (exact only: Gaussian rationals and Fractions, no floats):

  * column j carries a sign pair (a_j, b_j) in {+1,-1}^2, n columns;
  * unscaled lane amplitudes A = prod_j (1 + i a_j), B = prod_j (1 + i b_j),
    each lane factor (1 + i a_j)/4, hence survival |A|^2/16^n = 8^-n
    (n=3 gives 1/512, matching the frozen reference);
  * transmitted relative phase R = A conj(B)/2^n, determinant H = A B/2^n;
  * absolute plus probability p+ = |(A+B)/(2*4^n)|^2;
  * columns conditionally independent with ONE shared t per run:
        P(a,b | t) = (1 + t a b)/4,   z = a b;
  * three laws for t, matched through order 2 (m1=0, m2=1/3):
        uniform on [-1,1]  (m_k = 1/(k+1) even, 0 odd)
        axis: t=+-1 mass 1/6, t=0 mass 2/3
        cube: t=+-1/sqrt(3) mass 1/2 (m_k = 3^(-k/2) even, 0 odd)
  * iid redraw of t per column as the factorised null.

Every assertion is labelled and counted; exit status is nonzero if any fails.
"""

from fractions import Fraction as Q
from itertools import product, combinations
from math import comb
import sys

# ---------------------------------------------------------------- Gaussian rationals
def cmul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])

def cadd(x, y):
    return (x[0] + y[0], x[1] + y[1])

def csub(x, y):
    return (x[0] - y[0], x[1] - y[1])

def cconj(x):
    return (x[0], -x[1])

def cscale(x, s):
    return (x[0] * s, x[1] * s)

def cabs2(x):
    return x[0] * x[0] + x[1] * x[1]

def csum(items):
    """Weighted complex sum: items yields (weight, Gaussian-rational)."""
    acc = (Q(0), Q(0))
    for w, x in items:
        acc = (acc[0] + w * x[0], acc[1] + w * x[1])
    return acc

C0 = (Q(0), Q(0))
C1 = (Q(1), Q(0))
PAIRS = ((1, 1), (1, -1), (-1, 1), (-1, -1))

# ---------------------------------------------------------------- the three t-laws
def m_uniform(k):
    """E[t^k], t uniform on [-1,1]: exact antiderivative at rational endpoints."""
    return (Q(1, k + 1) - Q((-1) ** (k + 1), k + 1)) / 2

AXIS_ATOMS = ((Q(-1), Q(1, 6)), (Q(0), Q(2, 3)), (Q(1), Q(1, 6)))

def m_axis(k):
    """t=+-1 mass 1/6 each, t=0 mass 2/3, enumerated exactly."""
    return sum((p * t ** k for t, p in AXIS_ATOMS), Q(0))

def m_cube(k):
    """t=+-1/sqrt3 mass 1/2 each: sigma^k 3^(-k/2), odd moments vanish."""
    if k % 2:
        return Q(0)
    return Q(1, 3 ** (k // 2))

LAWS = (("uniform", m_uniform), ("axis", m_axis), ("cube", m_cube))

def cube_closed(n):
    """E[((1+t)/2)^n] under the cube law, expanded exactly in rational moments."""
    return sum((Q(comb(n, k)) * m_cube(k) for k in range(0, n + 1, 2)), Q(0)) / Q(2) ** n

# ---------------------------------------------------------------- analyzer: shared t
def weight_coeffs(zs):
    """Ascending coefficients of E-free weight prod_j (1 + t z_j)/4 in t."""
    c = [Q(1)]
    for z in zs:
        new = [Q(0)] * (len(c) + 1)
        for k, v in enumerate(c):
            new[k] += v
            new[k + 1] += v * z
        c = new
    d = Q(4) ** len(zs)
    return [v / d for v in c]

def weight_law(zs, m):
    return sum((v * m(k) for k, v in enumerate(weight_coeffs(zs))), Q(0))

def weight_cond(zs, t):
    w = Q(1)
    for z in zs:
        w *= (1 + t * z) / 4
    return w

def weight_iid(zs, m):
    w = Q(1)
    for z in zs:
        w *= (1 + m(1) * z) / 4
    return w

# ---------------------------------------------------------------- word analysis
def lane_amp(signs):
    acc = C1
    for a in signs:
        acc = cmul(acc, (Q(1), Q(a)))
    return acc

def lane_amp_subsets(signs):
    """Second route: prod_j (1 + i a_j) = sum_S i^|S| prod_{j in S} a_j."""
    n = len(signs)
    e = [Q(0)] * (n + 1)
    e[0] = Q(1)
    deg = 0
    for a in signs:
        deg += 1
        for k in range(deg, 0, -1):
            e[k] += e[k - 1] * a
    re = Q(0)
    im = Q(0)
    for k in range(n + 1):
        ik = k % 4
        if ik == 0:
            re += e[k]
        elif ik == 1:
            im += e[k]
        elif ik == 2:
            re -= e[k]
        else:
            im -= e[k]
    return (re, im)

def analyse(pw):
    n = len(pw)
    A = lane_amp([p[0] for p in pw])
    B = lane_amp([p[1] for p in pw])
    zs = [p[0] * p[1] for p in pw]
    R = cscale(cmul(A, cconj(B)), Q(1, 2 ** n))
    H = cscale(cmul(A, B), Q(1, 2 ** n))
    pplus = cabs2(cscale(cadd(A, B), Q(1, 2 * 4 ** n)))
    pminus = cabs2(cscale(csub(A, B), Q(1, 2 * 4 ** n)))
    return {"n": n, "a": [p[0] for p in pw], "b": [p[1] for p in pw], "zs": zs,
            "A": A, "B": B, "R": R, "H": H, "pplus": pplus, "pminus": pminus}

CHECKS = []

def check(label, ok, detail=""):
    ok = bool(ok)
    CHECKS.append(ok)
    print(("PASS  " if ok else "FAIL  ") + label + ("   [" + detail + "]" if detail else ""))
    return ok

def fmt(x):
    return str(x)

sys.stdout.reconfigure(line_buffering=True)

print("paired detector acceptance test: exact arithmetic only (Fractions, Gaussian rationals)")
print("laws: uniform / axis / cube, matched through t^2 (m1=0, m2=1/3)")
print("")

# ---------------------------------------------------------------- 1. laws themselves
for nm, m in LAWS:
    check("law[%s]: m0=1, m1=0, m2=1/3" % nm,
          m(0) == 1 and m(1) == 0 and m(2) == Q(1, 3),
          "m0=%s m1=%s m2=%s m3=%s m4=%s" % (m(0), m(1), m(2), m(3), m(4)))
check("laws: all three matched through order 2, order 4 separates them",
      len({m_uniform(4), m_axis(4), m_cube(4)}) == 3,
      "m4 uniform=%s axis=%s cube=%s" % (m_uniform(4), m_axis(4), m_cube(4)))
check("law[axis]: atoms normalised and reproduce the specified moments",
      sum((p for _, p in AXIS_ATOMS), Q(0)) == 1
      and all(sum((p * t ** k for t, p in AXIS_ATOMS), Q(0)) == m_axis(k) for k in range(9)))
check("law[cube]: even moments satisfy m(k)^2 = 3^-k, odd moments vanish",
      all(m_cube(k) * m_cube(k) == Q(1, 3) ** k for k in (0, 2, 4, 6)) and m_cube(1) == m_cube(3) == 0)
check("law[uniform]: m(k+2)=m(k)(k+1)/(k+3), verified k=0,2,4,6",
      all(m_uniform(k + 2) == m_uniform(k) * Q(k + 1, k + 3) for k in (0, 2, 4, 6)))
check("law[axis]: m(k)=1/3 for every even k>=2 and all odd moments vanish",
      all(m_axis(k) == Q(1, 3) for k in (2, 4, 6, 8))
      and m_axis(1) == m_axis(3) == m_axis(5) == 0)
check("law[cube]: m(k+2)=m(k)/3 for k=0,2,4",
      all(m_cube(k + 2) == m_cube(k) / 3 for k in (0, 2, 4)))

# ---------------------------------------------------------------- 2. equal-input analyzer
TGRID = (Q(0), Q(1), Q(-1), Q(1, 2), Q(-1, 2), Q(1, 3))
check("analyzer: sum_{a,b} (1+t a b)/4 = 1 for t in %d exact points" % len(TGRID),
      all(sum(((1 + t * (x * y)) / 4 for x, y in PAIRS), Q(0)) == 1 for t in TGRID))
def _marg_ok():
    for t in TGRID:
        for a in (1, -1):
            if sum(((1 + t * a * b) / 4 for b in (1, -1)), Q(0)) != Q(1, 2):
                return False
        for b in (1, -1):
            if sum(((1 + t * a * b) / 4 for a in (1, -1)), Q(0)) != Q(1, 2):
                return False
    return True

check("analyzer: each lane marginal is 1/2 for all tested t", _marg_ok())
check("analyzer: |P(a,b|t)| <= 1 and P(-a,-b|t) = P(a,b|t) on the grid",
      all(Q(0) <= (1 + t * (x * y)) / 4 <= 1 and (1 + t * (x * y)) == (1 + t * (-x * -y))
          for t in TGRID for x, y in PAIRS))

# ---------------------------------------------------------------- 3. per-word exactness
DATA = {}
for n in (1, 2, 3, 4):
    recs = [analyse(pw) for pw in product(PAIRS, repeat=n)]
    wl = {nm: [weight_law(r["zs"], m) for r in recs] for nm, m in LAWS}
    DATA[n] = (recs, wl)

    ok_amp = all(cabs2(r["A"]) == 2 ** n and cabs2(r["B"]) == 2 ** n for r in recs)
    check("n=%d: direct amplitude |A|^2 = |B|^2 = 2^n for all %d words" % (n, len(recs)), ok_amp)

    check("n=%d: survival |A|^2/16^n = 8^-n exactly" % n,
          all(cabs2(r[k]) / 16 ** n == Q(1, 8 ** n) for r in recs for k in ("A", "B")),
          "8^-%d = %s" % (n, Q(1, 8 ** n)))
    check("n=%d: |R|=1 and |H|=1 for every word (pure relative phase)" % n,
          all(cabs2(r["R"]) == 1 and cabs2(r["H"]) == 1 for r in recs))
    check("n=%d: p+ = |(A+B)/(2*4^n)|^2 = (1+Re R)/(2*8^n), p+ + p- = 8^-n" % n,
          all(r["pplus"] == (1 + r["R"][0]) * Q(1, 2 * 8 ** n)
              and r["pplus"] + r["pminus"] == Q(1, 8 ** n) for r in recs))
    check("n=%d: A agrees with the subset (elementary symmetric) route" % n,
          all(r["A"] == lane_amp_subsets(r["a"]) and r["B"] == lane_amp_subsets(r["b"]) for r in recs))
    one = recs[0]
    check("n=%d: all-plus word gives A=B=(1+i)^n, R=1, p+ = 8^-n" % n,
          one["A"] == one["B"] and one["A"] == lane_amp([1] * n)
          and one["R"] == C1 and one["pplus"] == Q(1, 8 ** n))
    check("n=%d: iid redraw (per-column m1=0) factorises to 4^-n" % n,
          all(weight_iid(r["zs"], m) == Q(1, 4 ** n) == weight_cond(r["zs"], Q(0))
              for r in recs for _, m in LAWS))

# ---------------------------------------------------------------- 4. weights and marginals
for n in (1, 2, 3):
    recs, wl = DATA[n]
    same = all(wl["uniform"][i] == wl["axis"][i] == wl["cube"][i] for i in range(len(recs)))
    vals = sorted({wl["uniform"][i] for i in range(len(recs))})
    check("n=%d: all %d joint weights identical across the three laws" % (n, len(recs)), same,
          "values " + ", ".join(fmt(v) for v in vals))
    check("n=%d: joint weights normalise to 1 and stay nonnegative" % n,
          sum(wl["uniform"], Q(0)) == 1 and all(v >= 0 for v in wl["uniform"]),
          "sum=%s" % sum(wl["uniform"], Q(0)))

recs4, wl4 = DATA[4]
gap = (m_axis(4) - m_uniform(4)) / Q(4) ** 4
check("n=4: full 256-word joint splits; gap is exactly z1 z2 z3 z4 * (m4_axis - m4_uniform)/4^4",
      all(wl4["axis"][i] - wl4["uniform"][i]
          == Q(recs4[i]["zs"][0] * recs4[i]["zs"][1] * recs4[i]["zs"][2] * recs4[i]["zs"][3], 1) * gap
          for i in range(len(recs4)))
      and all(wl4["uniform"][i] != wl4["axis"][i] for i in range(len(recs4))),
      "|gap| = %s on all %d words" % (gap, len(recs4)))

def marginals(n, w, subset):
    out = {}
    recs, _ = DATA[n]
    for i, r in enumerate(recs):
        key = tuple((r["a"][j], r["b"][j]) for j in subset)
        out[key] = out.get(key, Q(0)) + w[i]
    return out

for n in (3, 4):
    _, wl_n = DATA[n]
    ok = True
    entries = 0
    for size in (1, 2, 3):
        for subset in combinations(range(n), size):
            ms = {nm: marginals(n, wl_n[nm], subset) for nm, _ in LAWS}
            ok = ok and ms["uniform"] == ms["axis"] == ms["cube"] and sum(ms["uniform"].values(), Q(0)) == 1
            entries += len(ms["uniform"])
            if size == 3:
                closed = {}
                for key in ms["uniform"]:
                    zs = [x * y for x, y in key]
                    e2 = zs[0] * zs[1] + zs[0] * zs[2] + zs[1] * zs[2]
                    closed[key] = (1 + e2 * m_uniform(2)) / Q(4) ** 3
                ok = ok and closed == ms["uniform"]
    check("n=%d: every order<=3 marginal is law-independent, normalised, closed-form exact (%d entries)"
          % (n, entries), ok)

# ---------------------------------------------------------------- 5. full R law per law
E_R = {}
PLUS = {}
for n in (1, 2, 3, 4):
    recs, wl = DATA[n]
    parts = []
    ok = True
    for nm, m in LAWS:
        dist = {}
        for r, w in zip(recs, wl[nm]):
            dist[r["R"]] = dist.get(r["R"], Q(0)) + w
        tot = sum(dist.values(), Q(0))
        e_re = sum((w * R[0] for R, w in dist.items()), Q(0))
        e_im = sum((w * R[1] for R, w in dist.items()), Q(0))
        e_abs = sum((w * cabs2(R) for R, w in dist.items()), Q(0))
        closed = (Q(1, n + 1) if nm == "uniform" else
                  Q(1, 6) + Q(2, 3) * Q(1, 2 ** n) if nm == "axis" else cube_closed(n))
        E_R[(n, nm)] = e_re
        PLUS[(n, nm)] = sum((w * r["pplus"] for w, r in zip(wl[nm], recs)), Q(0))
        parts.append("%s E[R]=%s supp=%d" % (nm, e_re, len(dist)))
        ok = ok and tot == 1 and e_abs == 1 and e_im == 0 and e_re == closed
    check("n=%d: relative phase moments checked under all laws (normalised, E|R|^2=1, E[R] real, closed form)"
          % n, ok, "; ".join(parts))

check("n=4: E[R] is 1/5, 5/24, 7/36 and the three laws are pairwise distinct",
      {E_R[(4, nm)] for nm, _ in LAWS} == {Q(1, 5), Q(5, 24), Q(7, 36)},
      "uniform=%s axis=%s cube=%s" % (E_R[(4, "uniform")], E_R[(4, "axis")], E_R[(4, "cube")]))
check("n<=3: all three laws share E[R] = 1/(n+1)",
      all(E_R[(n, nm)] == Q(1, n + 1) for n in (1, 2, 3) for nm, _ in LAWS))

# ---------------------------------------------------------------- 6. n=4 plus rates
recs, wl = DATA[4]
surv = Q(1, 8 ** 4)
check("n=4: absolute p+ rate = (1+E[R])/(2*8^4) under each law",
      all(PLUS[(4, nm)] == (1 + E_R[(4, nm)]) * Q(1, 2 * 8 ** 4) for nm, _ in LAWS),
      "; ".join("%s=%s" % (nm, PLUS[(4, nm)]) for nm, _ in LAWS))
check("n=4: the three absolute plus rates are distinct and each differs from survival 8^-4",
      len({PLUS[(4, nm)] for nm, _ in LAWS}) == 3 and all(PLUS[(4, nm)] != surv for nm, _ in LAWS),
      "survival=%s" % surv)
ok_cond = True
det = []
for t in (Q(0), Q(1), Q(-1), Q(1, 2)):
    val = sum((weight_cond(r["zs"], t) * r["pplus"] for r in recs), Q(0))
    ok_cond = ok_cond and val == (1 + ((1 + t) / 2) ** 4) * Q(1, 2 * 8 ** 4)
    det.append("t=%s:%s" % (t, val))
check("n=4: conditional p+ rate obeys (1+((1+t)/2)^4)/(2*8^4) and is law-independent", ok_cond,
      "; ".join(det))

# ---------------------------------------------------------------- 7. coherence recomputed from R
ok = True
for n in (1, 2, 3, 4):
    recs, wl = DATA[n]
    for nm, m in LAWS:
        c = csum((w, r["R"]) for w, r in zip(wl[nm], recs))
        p = sum((w * r["pplus"] for w, r in zip(wl[nm], recs)), Q(0))
        h = csum((w, r["H"]) for w, r in zip(wl[nm], recs))
        ok = ok and p == (1 + c[0]) * Q(1, 2 * 8 ** n) and h == cconj(c) and c[0] <= 1
check("coherence recomputed from R: p+ = (1+Re C)/(2*8^n), E[H] = conj(E[R]), Re C <= 1", ok)

bad = CHECKS.count(False)
print("")
print("%d assertions, %d failed" % (len(CHECKS), bad))
sys.exit(1 if bad else 0)