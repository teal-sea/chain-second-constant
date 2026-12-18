#!/usr/bin/env python3
"""words_test.py -- exact, standalone word-level checker.

Independent verification of the three- and four-event statistics quoted in
README.md.  Every expectation is an exact rational
integral of a monomial over the uniform real unit sphere; every sign word
carries the conditional law P(a,b|t) = (1 + a b t)/4.  Nothing is simulated,
no float is used, no file or environment variable is read.

Probability per complete sign word with record pattern z (2^n words per z):
    P(a,b) = 4^-n * sum_S (prod_{j in S} z_j) * E[prod_{j in S} t_j],
subset moments cached.  A = prod(1 + i a_j), B = prod(1 + i b_j) are built with
exact integer real and imaginary parts; plus per word is |A+B|^2/(4*16^n),
minus is |A-B|^2/(4*16^n).

Run from this directory:  python -I -B words_test.py
"""
from fractions import Fraction
from itertools import product
from math import comb, prod

F = Fraction
FAILS = []
NCHECKS = 0
MOMENT_CACHE = {}


def check(name, got, want):
    global NCHECKS
    NCHECKS += 1
    if got != want:
        FAILS.append((name, got, want))


# ------------------------------------------------------------ sphere moments
def dfact(k):
    """(k-1)!! for even k, with 0!! = 1."""
    r = 1
    for m in range(1, k, 2):
        r *= m
    return r


def moment(d, exps):
    """Exact E[prod_i q_i^exps_i] for q uniform on the unit sphere S^(d-1)."""
    if any(e % 2 for e in exps):
        return F(0)
    halves = sum(exps) // 2
    num = 1
    for e in exps:
        num *= dfact(e)
    den = 1
    for t in range(halves):
        den *= d + 2 * t
    return F(num, den)


# ------------------------------------------------- polynomial (dict) algebra
def padd(a, b):
    out = dict(a)
    for e, c in b.items():
        out[e] = out.get(e, F(0)) + F(c)
    return {e: c for e, c in out.items() if c != 0}


def pneg(a):
    return {e: -F(c) for e, c in a.items()}


def pmul(a, b):
    out = {}
    for e1, c1 in a.items():
        for e2, c2 in b.items():
            e = tuple(i + j for i, j in zip(e1, e2))
            out[e] = out.get(e, F(0)) + F(c1) * F(c2)
    return {e: c for e, c in out.items() if c != 0}


def pexp(p, d):
    return sum((F(c) * moment(d, e) for e, c in p.items()), F(0))


def reduce_sphere(p, d):
    """Reduce modulo q_(d-1)^2 = 1 - sum_(i<d-1) q_i^2."""
    p = dict(p)
    while True:
        high = [e for e in p if e[d - 1] >= 2]
        if not high:
            return {e: c for e, c in p.items() if c != 0}
        e = high[0]
        c = p.pop(e)
        base = list(e)
        base[d - 1] -= 2
        k = tuple(base)
        p[k] = p.get(k, F(0)) + c
        for i in range(d - 1):
            k2 = list(base)
            k2[i] += 2
            k2 = tuple(k2)
            p[k2] = p.get(k2, F(0)) - c


def det3(M):
    def sub(a, b):
        return padd(a, pneg(b))

    t0 = pmul(M[0][0], sub(pmul(M[1][1], M[2][2]), pmul(M[1][2], M[2][1])))
    t1 = pmul(M[0][1], sub(pmul(M[1][0], M[2][2]), pmul(M[1][2], M[2][0])))
    t2 = pmul(M[0][2], sub(pmul(M[1][0], M[2][1]), pmul(M[1][1], M[2][0])))
    return padd(sub(t0, t1), t2)


# --------------------------------------------------------------------- views
def arrow_views():
    """t_L = component L of one uniform unit 3-vector, one draw per run."""
    return 3, {"X": {(1, 0, 0): 1}, "Y": {(0, 1, 0): 1}, "Z": {(0, 0, 1): 1}}


def frame_polys():
    """F(q) acting on R^3 for a unit quaternion q; entries as degree-2 polys."""
    d = 4

    def m(*pairs):
        v = [0] * d
        for i, k in pairs:
            v[i] += k
        return tuple(v)

    R = [[{} for _ in range(3)] for _ in range(3)]
    R[0][0] = {m((0, 2)): 1, m((1, 2)): 1, m((2, 2)): -1, m((3, 2)): -1}
    R[1][1] = {m((0, 2)): 1, m((1, 2)): -1, m((2, 2)): 1, m((3, 2)): -1}
    R[2][2] = {m((0, 2)): 1, m((1, 2)): -1, m((2, 2)): -1, m((3, 2)): 1}
    R[0][1] = {m((1, 1), (2, 1)): 2, m((0, 1), (3, 1)): -2}
    R[0][2] = {m((1, 1), (3, 1)): 2, m((0, 1), (2, 1)): 2}
    R[1][0] = {m((1, 1), (2, 1)): 2, m((0, 1), (3, 1)): 2}
    R[1][2] = {m((2, 1), (3, 1)): 2, m((0, 1), (1, 1)): -2}
    R[2][0] = {m((1, 1), (3, 1)): 2, m((0, 1), (2, 1)): -2}
    R[2][1] = {m((2, 1), (3, 1)): 2, m((0, 1), (1, 1)): 2}
    return R


def frame_views(mirror=False):
    """Diagonal entries of F; mirror negates the Z entry, labels held fixed."""
    R = frame_polys()
    return 4, {
        "X": R[0][0],
        "Y": R[1][1],
        "Z": pneg(R[2][2]) if mirror else R[2][2],
    }


def frame_certificate():
    R = frame_polys()
    d = 4
    for i in range(3):
        for j in range(3):
            check("F even in q (%d%d)" % (i, j),
                  all(sum(e) % 2 == 0 for e in R[i][j]), True)
            s = {}
            for k in range(3):
                s = padd(s, pmul(R[k][i], R[k][j]))
            if i == j:
                s = padd(s, {(0,) * d: -1})
            check("F^T F = 1 on sphere (%d%d)" % (i, j), reduce_sphere(s, d), {})
    check("det F = 1 on sphere", reduce_sphere(det3(R), d), {(0,) * d: F(1)})
    cons = []
    for signs in ((1, 1, -1, -1), (1, -1, 1, -1), (1, -1, -1, 1)):
        cons.append({tuple(2 if i == j else 0 for i in range(4)): s
                     for j, s in enumerate(signs)})
    for i in range(3):
        check("diagonal contrast %d" % i,
              padd(R[i][i], pneg(cons[i])), {})

    def ev(rows, cols):
        p = {(0,) * d: F(1)}
        for r, c in zip(rows, cols):
            p = pmul(p, R[r][c])
        return pexp(p, d)

    check("det formula aligned axes", ev((0, 1, 2), (0, 1, 2)), F(1, 6))
    check("det formula odd row swap", ev((1, 0, 2), (0, 1, 2)), F(-1, 6))
    check("det formula degenerate axis", ev((0, 0, 2), (0, 1, 2)), F(0))


# ------------------------------------------------------------- word machinery
def subset_moments(key, d, views, labels):
    """Cache E[prod_{j in S} t_{L_j}] for every subset S of event positions."""
    n = len(labels)
    mom = {}
    for mask in range(1 << n):
        ck = (key, mask)
        if ck not in MOMENT_CACHE:
            p = {(0,) * d: F(1)}
            for j in range(n):
                if mask >> j & 1:
                    p = pmul(p, views[labels[j]])
            MOMENT_CACHE[ck] = pexp(p, d)
        mom[mask] = MOMENT_CACHE[ck]
    return mom


def z_law(mom, n):
    """Per-word mass for each of the 2^n record patterns, by the subset sum."""
    W = {}
    for z in product((1, -1), repeat=n):
        s = F(0)
        for mask in range(1 << n):
            c = mom[mask]
            for j in range(n):
                if mask >> j & 1:
                    c *= z[j]
            s += c
        W[z] = s / 4 ** n
    return W


def amp(signs):
    """A = prod(1 + i s_j), exact integer real and imaginary parts."""
    re, im = 1, 0
    for s in signs:
        re, im = re - s * im, im + s * re
    return re, im


def word_level(mom, n):
    """Enumerate the 4^n sign words; return (W, plus, minus) per launch."""
    W = z_law(mom, n)
    den = 4 * 16 ** n
    plus = F(0)
    minus = F(0)
    words = 0
    for a in product((1, -1), repeat=n):
        ar, ai = amp(a)
        check("|A|^2 = 2^n (n=%d)" % n, ar * ar + ai * ai, 2 ** n)
        for b in product((1, -1), repeat=n):
            br, bi = amp(b)
            check("|B|^2 = 2^n (n=%d)" % n, br * br + bi * bi, 2 ** n)
            z = tuple(x * y for x, y in zip(a, b))
            plus += F((ar + br) ** 2 + (ai + bi) ** 2, den) * W[z]
            minus += F((ar - br) ** 2 + (ai - bi) ** 2, den) * W[z]
            words += 1
    check("sign word count (n=%d)" % n, words, 4 ** n)
    return W, plus, minus


def zprod(z):
    p = 1
    for v in z:
        p *= v
    return p


def z_one(W, j, n):
    """E[z_j].  W[z] is the per-sign-word law: 2^n words share each z."""
    return 2 ** n * sum((W[z] * z[j] for z in W), F(0))


def z_pair(W, i, j, n):
    return 2 ** n * sum((W[z] * z[i] * z[j] for z in W), F(0))


def z_triple(W, n):
    return 2 ** n * sum((W[z] * zprod(z) for z in W), F(0))


def parity_even(W, n):
    return 2 ** n * sum((W[z] for z in W if zprod(z) == 1), F(0))


# -------------------------------------------------------------------- audit
def crossed_views():
    # Compare holding one frame with drawing its four signs afresh each event.
    # The input is a polynomial in the coordinates before the random signs.
    signs = list(product((1, -1), repeat=4))
    R = frame_polys()
    for i, row in enumerate(R):
        for j, entry in enumerate(row):
            check("fixed second moment", pexp(pmul(entry, entry), 4), F(1, 3))
            mean = {}
            for sg in signs:
                signed = {e: c * prod(x**k for x, k in zip(sg, e))
                          for e, c in entry.items()}
                if i == j:
                    check("unchanged diagonal", signed, entry)
                mean = padd(mean, {e: F(c, len(signs)) for e, c in signed.items()})
            if i != j:
                check("fresh off-diagonal mean", mean, {})
            if (i, j) == (0, 1):
                for p, expected, raw in ((entry, F(2, 3), 16), (mean, F(1, 2), 15)):
                    c = pexp(pmul(p, p), 4)
                    W, plus, minus = word_level({0: F(1), 1: F(0), 2: F(0), 3: c}, 2)
                    check("crossed pair agreement", (1 + z_pair(W, 0, 1, 2)) / 2, expected)
                    check("crossed plus per 1536", plus * 1536, raw)
                    check("crossed total", plus + minus, F(1, 64))
                    print("crossed: agreement", (1+c)/2, "plus", plus, "minus", minus)


def main():
    frame_certificate()
    crossed_views()

    dA, VA = arrow_views()
    dF, VF = frame_views()
    dM, VM = frame_views(mirror=True)
    extra = []

    # ---- passive run: one shared draw per run
    passive = {}
    for tag, labels, exp_plus in (
        ("XXX", ("X", "X", "X"), F(5, 4096)),
        ("XXXX", ("X", "X", "X", "X"), F(3, 20480)),
    ):
        n = len(labels)
        for name, d, V in (("arrow", dA, VA), ("split/frame", dF, VF)):
            mom = subset_moments(tag + "/" + name, d, V, labels)
            W, plus, minus = word_level(mom, n)
            C = sum(mom.values(), F(0)) / 2 ** n
            check(tag + "/" + name + " plus", plus, exp_plus)
            check(tag + "/" + name + " total = 8^-n", plus + minus, F(1, 8 ** n))
            check(tag + "/" + name + " plus closed form",
                  plus, (1 + C) / (2 * 8 ** n))
            check(tag + "/" + name + " first-last agreement",
                  (1 + z_pair(W, 0, n - 1, n)) / 2, F(2, 3))
            check(tag + "/" + name + " single-word masses over z sum to 2^-n",
                  sum(W.values(), F(0)), F(1, 2 ** n))
            passive[(tag, name)] = (W, plus, minus, C)

    Wa, plusA, minusA, C3 = passive[("XXX", "arrow")]
    check("XXX clicks per 49152 (arrow)", 49152 * plusA, 60)
    check("XXX clicks per 49152 (split/frame)", 49152 * passive[("XXX", "split/frame")][1], 60)
    check("XXX minus rate", minusA, F(3, 4096))
    check("XXX even-mismatch parity", parity_even(Wa, 3), F(1, 2))
    check("XXX 64 sign words total one", sum((8 * Wa[z] for z in Wa), F(0)), F(1))
    extra.append("XXX plus 5/4096, minus 3/4096, 60 clicks/49152 (both models)")
    extra.append("XXXX plus %s, total 8^-4" % (passive[("XXXX", "arrow")][1],))

    # ---- full passive three-event law P*: 64 words, three independent routes
    for z in product((1, -1), repeat=3):
        closed = (1 + F(z[0] * z[1] + z[0] * z[2] + z[1] * z[2], 3)) / 64
        k = sum(1 for x in z if x == 1)
        check("P* closed form " + str(z), Wa[z], closed)
        check("P* monomial form " + str(z), Wa[z], F(1, 8 * 4 * comb(3, k)))
    check("P* marginal E[z_j]", [z_one(Wa, j, 3) for j in range(3)], [F(0)] * 3)
    check("P* pair marginals E[z_j z_k]",
          [z_pair(Wa, 0, 1, 3), z_pair(Wa, 0, 2, 3), z_pair(Wa, 1, 2, 3)], [F(1, 3)] * 3)
    extra.append("P*: 64 words agree with both the closed form and 1/(2^n(n+1)C(n,k))")

    # ---- Reference mean only. The separate histogram check uses raw words.
    vals = ((1, 0), (-1, 0), (0, 1), (0, -1))
    wts = (F(3, 8), F(1, 8), F(1, 4), F(1, 4))
    check("R3 normalised", sum(wts, F(0)), F(1))
    r3_re = sum((w * v[0] for w, v in zip(wts, vals)), F(0))
    r3_im = sum((w * v[1] for w, v in zip(wts, vals)), F(0))
    check("R3 imaginary mean zero", r3_im, F(0))
    check("R3 mean equals passive all-match C3", r3_re, C3)
    check("R3 mean reproduces the plus rate", (1 + r3_re) / (2 * 512), F(5, 4096))
    extra.append("Reference phase mean %s = C3 (not a histogram test)" % r3_re)

    # ---- XYZ: three labels, one shared draw
    xyz = {}
    for name, d, V, clicks, par, m3 in (
        ("arrow", dA, VA, 54, F(1, 2), F(0)),
        ("split/frame", dF, VF, 55, F(7, 12), F(1, 6)),
        ("mirror", dM, VM, 53, F(5, 12), F(-1, 6)),
    ):
        mom = subset_moments("XYZ/" + name, d, V, ("X", "Y", "Z"))
        W, plus, minus = word_level(mom, 3)
        check("XYZ/" + name + " total = 8^-3", plus + minus, F(1, 512))
        check("XYZ/" + name + " clicks per 49152", 49152 * plus, clicks)
        check("XYZ/" + name + " mean z1z2z3", z_triple(W, 3), m3)
        check("XYZ/" + name + " even-mismatch parity", parity_even(W, 3), par)
        check("XYZ/" + name + " first-last agreement",
              (1 + z_pair(W, 0, 2, 3)) / 2, F(1, 2))
        one, two = {}, {}
        for j, L in enumerate("XYZ"):
            one[L] = (mom[1 << j], (1 + mom[1 << j]) / 2,
                      pexp(pmul(V[L], V[L]), d))
            check("XYZ/" + name + " E[t_%s]" % L, one[L][0], F(0))
            check("XYZ/" + name + " P(z_%s=+1)" % L, one[L][1], F(1, 2))
            check("XYZ/" + name + " E[t_%s^2]" % L, one[L][2], F(1, 3))
        for j in range(3):
            for k in range(j + 1, 3):
                L, M = "XYZ"[j], "XYZ"[k]
                two[(L, M)] = mom[(1 << j) | (1 << k)]
                check("XYZ/" + name + " E[t_%s t_%s]" % (L, M), two[(L, M)], F(0))
                check("XYZ/" + name + " P(z_%s z_%s=+1)" % (L, M),
                      (1 + z_pair(W, j, k, 3)) / 2, F(1, 2))
        xyz[name] = (one, two, plus, par, m3)

    check("XYZ arrow and split share every 1-event law",
          {L: v[0] for L, v in xyz["arrow"][0].items()},
          {L: v[0] for L, v in xyz["split/frame"][0].items()})
    check("XYZ arrow and split share every 2-event law",
          xyz["arrow"][1], xyz["split/frame"][1])
    check("XYZ third moment sign control",
          [xyz[k][4] for k in ("arrow", "split/frame", "mirror")],
          [F(0), F(1, 6), F(-1, 6)])
    check("equal-handedness mixture kills the third moment",
          (xyz["split/frame"][4] + xyz["mirror"][4]) / 2, F(0))
    extra.append("XYZ clicks/49152: arrow %s, split/frame %s, mirror %s"
                 % (49152 * xyz["arrow"][2], 49152 * xyz["split/frame"][2],
                    49152 * xyz["mirror"][2]))
    extra.append("XYZ parity even: 1/2, 7/12, 5/12; mean z1z2z3: 0, 1/6, -1/6")

    # ---- XXYY: two views, each repeated twice
    xxyy = {}
    for name, d, V, exp_prod in (
        ("arrow", dA, VA, F(1, 15)),
        ("split/frame", dF, VF, F(2, 15)),
    ):
        mom = subset_moments("XXYY/" + name, d, V, ("X", "X", "Y", "Y"))
        W, plus, minus = word_level(mom, 4)
        check("XXYY/" + name + " mean product of records (word law)",
              z_triple(W, 4), exp_prod)
        check("XXYY/" + name + " E[t_X^2 t_Y^2] (moments)",
              mom[15], exp_prod)
        check("XXYY/" + name + " total = 8^-4", plus + minus, F(1, 4096))
        check("XXYY/" + name + " first-last agreement",
              (1 + z_pair(W, 0, 3, 4)) / 2, F(1, 2))
        check("XXYY/" + name + " E[t_X^2 t_Y^2]",
              pexp(pmul(pmul(V["X"], V["X"]), pmul(V["Y"], V["Y"])), d), exp_prod)
        xxyy[name] = mom[15]
    check("XXYY separates the two models",
          xxyy["arrow"] == xxyy["split/frame"], False)
    extra.append("XXYY mean product of records: 1/15 (arrow), 2/15 (split/frame)")

    # ---- report
    print("words_test.py -- exact word-level audit (no floats, no simulation)")
    for line in extra:
        print("  " + line)
    if FAILS:
        for name, got, want in FAILS:
            print("FAIL %s: got %s want %s" % (name, got, want))
        print("%d checks, %d FAILED" % (NCHECKS, len(FAILS)))
        return 1
    print("%d checks, 0 failures -- ALL CHECKS PASS" % NCHECKS)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
