#!/usr/bin/env python3
"""Weighted three-event phase histogram and both projections of an ordered law.

Each record z=ab hides two sign pairs. The z-pattern probabilities sum to one;
a particular n-event sign word has 2**(-n) times the mass of its z-pattern
for the conditional sign rule used here. Both granularities are tested.
All detectors use absolute probabilities per launch, not conditional counts.
"""
from math import comb
from fractions import Fraction
from itertools import product

F = Fraction
FAILS = []
NCHECK = 0


def check(name, got, want):
    global NCHECK
    NCHECK += 1
    if got != want:
        FAILS.append((name, got, want))


def cstr(v):
    re, im = v
    if im == 0:
        return "1" if re == 1 else ("-1" if re == -1 else str(re))
    if re == 0:
        return "i" if im == 1 else ("-i" if im == -1 else "%si" % im)
    return "(%s,%s)" % (re, im)


# --------------------------------------------------------------- exact complex
def cmul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def cconj(x):
    return (x[0], -x[1])


def cscale(x, k):
    return (x[0] * k, x[1] * k)


def cabs2(x):
    return x[0] * x[0] + x[1] * x[1]


def amp(signs):
    acc = (F(1), F(0))
    for s in signs:
        acc = cmul(acc, (F(1), F(s)))
    return acc


def r3(a, b):
    return cscale(cmul(amp(a), cconj(amp(b))), F(1, 8))


# --------------------------------------------------- (A) 64-word R3 histogram
BINS = ((F(1), F(0)), (F(-1), F(0)), (F(0), F(1)), (F(0), F(-1)))
QUOTED = [F(3, 8), F(1, 8), F(1, 4), F(1, 4)]
MUTANT = [F(1, 2), F(1, 4), F(1, 8), F(1, 8)]


def mean_re(p):
    return sum((w * v[0] for v, w in zip(BINS, p)), F(0))


def pstar(z):
    """Passive three-step law on z-words, sum = 1."""
    z1, z2, z3 = z
    return F(3 + z1 * z2 + z1 * z3 + z2 * z3, 24)


def pstar4(z):
    z1, z2, z3, z4 = z
    s = z1 * z2 + z1 * z3 + z1 * z4 + z2 * z3 + z2 * z4 + z3 * z4
    return F(3 + s, 48) + F(z1 * z2 * z3 * z4, 80)


def part_a():
    words = [(a, b) for a in product((1, -1), repeat=3)
             for b in product((1, -1), repeat=3)]
    check("passive sign word count", len(words), 64)
    cnt: dict[tuple[Fraction, Fraction], int] = {v: 0 for v in BINS}
    wgt = dict((v, F(0)) for v in BINS)
    offbin, badmag = [], []
    for a, b in words:
        A, B = amp(a), amp(b)
        if cabs2(A) != 8 or cabs2(B) != 8:
            badmag.append((a, b))
        R = cscale(cmul(A, cconj(B)), F(1, 8))
        if R not in cnt:
            offbin.append((a, b, R))
            continue
        cnt[R] += 1
        z = tuple(a[j] * b[j] for j in range(3))
        wgt[R] += pstar(z) / 8
    check("|A|^2 = |B|^2 = 8 on every word", badmag, [])
    check("every word lands on a fourth root of unity", offbin, [])
    check("bin counts total 64", sum(cnt.values()), 64)
    bare = [F(cnt[v], 64) for v in BINS]
    law = [wgt[v] for v in BINS]
    check("bare counts", bare, [F(5,16), F(3,16), F(1,4), F(1,4)])
    check("passive word weights total 1", sum(law, F(0)), F(1))

    swaps = [(a, b) for a, b in words if r3(b, a) != cconj(r3(a, b))]
    check("path swap conjugates R3 on every word", swaps, [])
    check("P(R3=+i) = P(R3=-i) forced by conjugation", law[2] == law[3], True)

    for i, v in enumerate(BINS):
        check("R3 bin %s" % cstr(v), law[i], QUOTED[i])

    check("mutation normalised", sum(MUTANT, F(0)), F(1))
    check("mutation real mean equals quoted real mean",
          mean_re(MUTANT), mean_re(QUOTED))
    check("mutation cells differ from quoted cells", MUTANT != QUOTED, True)
    check("mutation rejected by the derived cells", MUTANT != law, True)

    print("A/R3 passive-law bins (1, -1, i, -i): %s" % [str(x) for x in law])
    print("A/R3 quoted                         : %s" % [str(x) for x in QUOTED])
    print("A/R3 bare 64-word count (check)     : %s  mean %s"
          % ([str(x) for x in bare], mean_re(bare)))
    print("A/R3 real mean %s = quoted %s; mutation cells %s keep mean %s"
          % (mean_re(law), mean_re(QUOTED), [str(x) for x in MUTANT],
             mean_re(MUTANT)))



# ------------------------------------------------------- (B) 256-word rival
def rival(mutate=False):
    """Memory rival on ordered full sign words (a1,b1,...,a4,b4)."""
    W = {}
    for s in product((1, -1), repeat=8):
        z1, z2, z3, z4 = (s[0] * s[1], s[2] * s[3], s[4] * s[5], s[6] * s[7])
        w = F(3 + z1 * z2, 48)                  # (1 + z1 z2/3)/16
        w *= F(4 + z3 * (z1 + z2), 16)          # (1 + z3 (z1+z2)/4)/4
        w *= F(1, 4) if mutate else F(4 + z4 * (z2 + z3), 16)
        W[s] = w
    return W


def zlaw(W, steps):
    out = {}
    for s, w in W.items():
        zs = [s[0] * s[1], s[2] * s[3], s[4] * s[5], s[6] * s[7]]
        key = tuple(zs[j - 1] for j in steps)
        out[key] = out.get(key, F(0)) + w
    return out


def compare(name, law, ref):
    bad = [(k, law[k], ref(k)) for k in sorted(law) if law[k] != ref(k)]
    check(name, bad, [])
    return bad


def plus_prob(W, steps):
    """Raw detector plus per launch: |A+B|^2/(4*16^3) = (1 + Re R3)/1024."""
    tot = F(0)
    for s, w in W.items():
        a = [s[2 * (j - 1)] for j in steps]
        b = [s[2 * (j - 1) + 1] for j in steps]
        tot += w * (1 + r3(a, b)[0]) / 1024
    return tot


def minus_prob(W, steps):
    """Raw detector minus per launch: (1 - Re R3)/1024."""
    tot = F(0)
    for s, w in W.items():
        a = [s[2 * (j - 1)] for j in steps]
        b = [s[2 * (j - 1) + 1] for j in steps]
        tot += w * (1 - r3(a, b)[0]) / 1024
    return tot


def zz(W, i, j):
    return sum((w * (s[2 * (i - 1)] * s[2 * (i - 1) + 1])
                * (s[2 * (j - 1)] * s[2 * (j - 1) + 1])
                for s, w in W.items()), F(0))


def part_b():
    W = rival()
    check("rival word count", len(W), 256)
    check("rival words nonnegative", [s for s, w in W.items() if w < 0], [])
    check("rival normalisation", sum(W.values(), F(0)), F(1))

    w1, w4 = zlaw(W, (1, 2, 3)), zlaw(W, (2, 3, 4))
    check("window 1 cells", len(w1), 8)
    check("window 4 cells", len(w4), 8)
    compare("window (z1,z2,z3) agrees with P* in every cell", w1, pstar)
    compare("window (z2,z3,z4) agrees with P* in every cell", w4, pstar)

    e14 = zz(W, 1, 4)
    check("rival E[z1 z4]", e14, F(1, 6))
    check("rival first-fourth agreement", (1 + e14) / 2, F(7, 12))
    p4 = dict((z, pstar4(z)) for z in product((1, -1), repeat=4))
    check("passive four-record law normalised", sum(p4.values(), F(0)), F(1))
    e14p = sum((p * z[0] * z[3] for z, p in p4.items()), F(0))
    check("passive E[z1 z4]", e14p, F(1, 3))
    check("passive first-fourth agreement", (1 + e14p) / 2, F(2, 3))
    check("rival keeps the three-record pair mean", zz(W, 2, 3), F(1, 3))

    lift = {}
    for a in product((1, -1), repeat=3):
        for b in product((1, -1), repeat=3):
            z = tuple(a[j] * b[j] for j in range(3))
            lift[(a[0], b[0], a[1], b[1], a[2], b[2])] = pstar(z) / 8
    check("P* sign-word lift normalised", sum(lift.values(), F(0)), F(1))
    for start in (0, 2):
        proj = {}
        for s, w in W.items():
            key = s[start:start + 6]
            proj[key] = proj.get(key, F(0)) + w
        check("full sign word count", len(proj), 64)
        check("full sign window starting at event %d" % (1 + start // 2),
              sum(proj.get(s) != lift[s] for s in lift), 0)
    check("uniform static fourth law vs integral", p4,
          {z: F(1, 5 * comb(4, z.count(1))) for z in product((1, -1), repeat=4)})
    frozen = {s: p4[tuple(a*b for a, b in zip(s[::2], s[1::2]))] / 16 for s in W}
    for tag, table, expected, raw in (("static", frozen, F(1, 5), F(3, 20480)),
                                       ("ordered", W, F(3, 16), F(19, 131072))):
        all_plus = sum(w for s, w in table.items() if s[::2] == s[1::2])
        check(tag + " all four records +1", all_plus, expected)
        rate = F(0)
        for s, w in table.items():
            A, B = amp(s[::2]), amp(s[1::2])
            rate += w * cabs2((A[0] + B[0], A[1] + B[1])) / (4 * 16**4)
        check(tag + " four-event plus per launch", rate, raw)
        check(tag + " detector vs all matches", rate, (1+all_plus)/(2*8**4))
        print("B/%s: all four +1 = %s; four-event plus per launch = %s" %
              (tag, all_plus, rate))
    pP = plus_prob(lift, (1, 2, 3))
    p1 = plus_prob(W, (1, 2, 3))
    p4v = plus_prob(W, (2, 3, 4))
    mP = minus_prob(lift, (1, 2, 3))
    check("P* plus per launch", pP, F(5, 4096))
    check("P* minus per launch", mP, F(3, 4096))
    check("plus + minus = 8^-3", pP + mP, F(1, 512))
    check("rival plus per launch, window 1", p1, F(5, 4096))
    check("rival plus per launch, window 4", p4v, F(5, 4096))
    print("B/detector plus per launch: P* %s, rival w1 %s, rival w4 %s"
          % (pP, p1, p4v))
    print("B/first-fourth agreement  : rival %s, passive %s, E[z1z4] %s vs %s"
          % ((1 + e14) / 2, (1 + e14p) / 2, e14, e14p))
    print("B/window sizes: %d and %d record cells; %d sign words each"
          % (len(w1), len(w4), len(lift)))

    M = rival(mutate=True)
    check("mutant rival normalisation", sum(M.values(), F(0)), F(1))
    l1, l4 = zlaw(M, (1, 2, 3)), zlaw(M, (2, 3, 4))
    check("mutant leaves window (z1,z2,z3) intact",
          [(k, l1[k], pstar(k)) for k in sorted(l1) if l1[k] != pstar(k)], [])
    bad4 = [(k, l4[k], pstar(k)) for k in sorted(l4) if l4[k] != pstar(k)]
    check("mutant fails window (z2,z3,z4)", len(bad4) > 0, True)
    check("mutant breaks exactly the cells with z4(z2+z3) != 0",
          [k for k, _, _ in bad4],
          sorted(z for z in product((1, -1), repeat=3)
                 if (z[0] + z[1]) * z[2] != 0))
    print("B/fresh final pair: %d/8 record cells differ in events 2-4 (z2 = z3)" % len(bad4))


def main():
    part_a()
    part_b()
    print("-" * 68)
    print("checks %d, failures %d" % (NCHECK, len(FAILS)))
    for name, got, want in FAILS:
        print("FAIL %s: got %s want %s" % (name, got, want))
    print("RESULT %s" % ("PASS" if not FAILS else "FAIL"))
    return 0 if not FAILS else 1


if __name__ == "__main__":
    raise SystemExit(main())
