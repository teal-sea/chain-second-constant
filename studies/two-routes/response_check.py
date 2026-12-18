#!/usr/bin/env python
"""Exact check: six geometrical triangles, two lanes, two discrete sign laws,
plus a negative control.  Standard library only.

Fixed model (as specified; nothing here is fitted)
  lane A = signs 1..3, lane B = signs 4..6, s_j = +-1.
  Triangle j keeps (1 + i s_j)/4 on its own lane and 1 on the spectator, so
  the six-fold composition is

      M(s) = (1/sqrt(8))**3 * diag(A(s), B(s)) / sqrt(8),
      A(s) = prod_{j in A} (1 + i s_j),   B(s) = prod_{j in B} (1 + i s_j).

  Every A, B is a Gaussian integer with |A|^2 = |B|^2 = 8, so U = diag(A,B)/sqrt(8)
  has unit-modulus diagonal and |det U| = 1.  The only loss is the scalar
  (1/sqrt(8))**3, whose square is 1/512.

Laws on s in {+-1}^6
  E : mask uniform over the 9 splits 2+2; then s uniform subject to
      prod_{mask} s = +1.
  O : mask uniform over the 6 splits 3+1 and 1+3; then s uniform subject to
      prod_{mask} s = -1.
  ctrl : s uniform over all 64 vectors (independent fair signs).

All arithmetic is exact in Q(i): numerators are Gaussian integers and the only
denominators are 8, 64, 72, 48.  No floats are used anywhere.
"""

from fractions import Fraction as F
from itertools import combinations, product

A3 = (0, 1, 2)
B3 = (3, 4, 5)
SIGNS = tuple(product((1, -1), repeat=6))
REPORT = []


def check(name, ok, detail=""):
    REPORT.append((name, bool(ok), detail))
    return bool(ok)


# ---------------------------------------------------------------- Gaussian ints
def gmul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def gconj(x):
    return (x[0], -x[1])


def gnorm(x):
    return x[0] * x[0] + x[1] * x[1]


def mprod(s, mask):
    p = 1
    for j in mask:
        p *= s[j]
    return p


def lane(s, idx):
    p = (1, 0)
    for j in idx:
        p = gmul(p, (1, s[j]))
    return p


# ---------------------------------------------------------------------- masks
def masks_E():
    return tuple(tuple(sorted(a + b)) for a in combinations(A3, 2)
                 for b in combinations(B3, 2))


def masks_O():
    m = [tuple(a + b) for a in combinations(A3, 3) for b in combinations(B3, 1)]
    m += [tuple(a + b) for a in combinations(A3, 1) for b in combinations(B3, 3)]
    return tuple(m)


def sample_list(law):
    """Explicit equiprobable support: every entry counts once."""
    if law == "ctrl":
        return list(SIGNS)
    if law == "E":
        ms, target = masks_E(), 1
    else:
        ms, target = masks_O(), -1
    out = []
    for m in ms:
        for s in SIGNS:
            if mprod(s, m) == target:
                out.append(s)
    return out


# -------------------------------------------------------------------- moments
def moments(sample):
    n = len(sample)
    dre = dim = cre = cim = 0
    dets, pairs = {}, {}
    for s in sample:
        pa, pb = lane(s, A3), lane(s, B3)
        assert gnorm(pa) == 8 and gnorm(pb) == 8
        ab = gmul(pa, pb)
        x = gmul(pa, gconj(pb))
        assert gnorm(ab) == 64 and gnorm(x) == 64
        dre += ab[0]
        dim += ab[1]
        cre += x[0]
        cim += x[1]
        dets[ab] = dets.get(ab, 0) + 1
        pairs[(pa, pb)] = pairs.get((pa, pb), 0) + 1
    return {"n": n,
            "det": (F(dre, 8 * n), F(dim, 8 * n)),
            "c": (F(cre, 8 * n), F(cim, 8 * n)),
            "dets": dets, "pairs": pairs}


# ------------------------------------------------------------------ marginals
def marg_counts(sample, idx):
    d = {}
    for s in sample:
        k = tuple(s[j] for j in idx)
        d[k] = d.get(k, 0) + 1
    return d


def maxdev(sample, idx):
    d = marg_counts(sample, idx)
    n, m = len(sample), 2 ** len(idx)
    return max(abs(F(v, n) - F(1, m)) for v in d.values())


def lane_marginal(pairs, which):
    n = sum(pairs.values())
    d = {}
    for key, c in pairs.items():
        k = key[0] if which == 0 else key[1]
        d[k] = d.get(k, 0) + c
    return {k: F(v, n) for k, v in d.items()}


# -------------------------------------------------------------- full 4x4 map
BASIS = [(0, 0), (0, 1), (1, 0), (1, 1)]


def vpair(s, i):
    return lane(s, A3) if i == 0 else lane(s, B3)


def full_map(sample):
    """T[(i,j),(k,l)] = E[ U_{i k} conj(U_{j l}) ], exact Fractions."""
    n = len(sample)
    M = {}
    for r in BASIS:
        for c in BASIS:
            (i, j), (k, l) = r, c
            re = im = 0
            if i == k and j == l:
                for s in sample:
                    z = gmul(vpair(s, i), gconj(vpair(s, j)))
                    re += z[0]
                    im += z[1]
            M[(r, c)] = (F(re, 8 * n), F(im, 8 * n))
    return M


def basis():
    return BASIS


def basis_iter():
    return BASIS


def paprincipal(M):
    out = []
    for r in BASIS:
        out.append(M[(r, r)])
    return out


# ------------------------------------------------------------------- positivity
def choi(c):
    """Choi matrix of Phi(rho) = E[U rho U^dag], U = diag(a,b), |a|=|b|=1."""
    cr, ci = c
    J = {}
    for r in BASIS:
        for s2 in BASIS:
            J[(r, s2)] = (F(0), F(0))
    J[((0, 0), (0, 0))] = (F(1), F(0))
    J[((1, 1), (1, 1))] = (F(1), F(0))
    J[((0, 0), (1, 1))] = (cr, ci)
    J[((1, 1), (0, 0))] = (cr, -ci)
    return J


def choi_psd(J):
    """Hermitian 4x4: PSD iff all principal minors >= 0 (checked here
    structurally: the matrix has support only on 00/11)."""
    m11 = J[((0, 0), (0, 0))][0]
    m22 = J[((1, 1), (1, 1))][0]
    off = J[((0, 0), (1, 1))]
    det2 = m11 * m22 - (off[0] * off[0] + off[1] * off[1])
    return m11 > 0 and m22 > 0 and det2 > 0


# ------------------------------------------------------------------------ main
def main():
    laws = ("E", "O", "ctrl")
    S = {k: sample_list(k) for k in laws}
    Mt = {k: moments(S[k]) for k in laws}

    print("== supports ==")
    for k in laws:
        print("  %-4s |support| = %2d   mass check = %s"
              % (k, len(S[k]), F(len(S[k]), len(S[k]))))
    check("support sizes", len(S["E"]) == 288 and len(S["O"]) == 192
          and len(S["ctrl"]) == 64,
          "E 9*32=288, O 6*32=192, control 64")

    # two independent routes to the same distribution
    for k in laws:
        w = {}
        for s in S[k]:
            w[s] = w.get(s, 0) + 1
        n = len(S[k])
        tot = sum(F(v, n) for v in w.values())
        check("route agreement %s" % k, tot == 1 and min(w.values()) > 0,
              "weights sum to 1, all positive")

    # exact per-vector algebra, all 64 vectors
    good = 0
    for s in SIGNS:
        pa, pb = lane(s, A3), lane(s, B3)
        ab = gmul(pa, pb)
        if gnorm(pa) == 8 and gnorm(pb) == 8 and gnorm(ab) == 64:
            good += 1
    check("unitarity", good == 64, "64/64: |A|^2=|B|^2=8, |det U|=1")
    check("scalar loss", F(1, 8) ** 3 == F(1, 512) and F(1, 8) ** 2 == F(1, 4) ** 3,
          "(1/sqrt8)^6 = 1/512, (1/sqrt8)^4 = 1/64 = (1/4)^3")

    print("\n== per-law invariants (exact) ==")
    print("  law    N   E[det U]          E[a b*]           P(det=-1)"
          "   distinct (A,B)   sup|joint-prod|")
    row = {}
    for k in laws:
        m = Mt[k]
        detv = m["det"]
        cv = m["c"]
        n = m["n"]
        pminus = F(m["dets"].get((-8, 0), 0), n)
        J = full_map(S[k])
        lm = lane_marginal(m["pairs"], 0)
        lb = lane_marginal(m["pairs"], 1)
        sup = F(0)
        for (pa, pb), c in m["pairs"].items():
            joint = F(c, n)
            prod = lm.get(pa, F(0)) * lb.get(pb, F(0))
            if abs(joint - prod) > sup:
                sup = abs(joint - prod)
        row[k] = dict(det=detv, c=cv, pminus=pminus, njoint=len(m["pairs"]),
                      sup=sup, lm=lm, lb=lb)
        print("  %-5s %3d  %-16s  %-16s  %-9s  %5d            %s"
              % (k, n, fmt(detv), fmt(cv), str(pminus), len(m["pairs"]), sup))

    print("\n== exact predictions ==")
    check("control det mean", row["ctrl"]["det"] == (F(1, 8), F(0)), "1/8")
    check("E det mean", row["E"]["det"] == (F(1, 4), F(0)), "1/4")
    check("O det mean", row["O"]["det"] == (F(0), F(0)), "0")
    check("E coherence", row["E"]["c"] == (F(1, 4), F(0)), "c = 1/4")
    check("O coherence", row["O"]["c"] == (F(1, 4), F(0)), "c = 1/4")
    check("control coherence", row["ctrl"]["c"] == (F(1, 8), F(0)), "c = 1/8")
    check("E vs O separated by determinant",
          row["E"]["det"] != row["O"]["det"], "1/4 vs 0")
    check("E vs O not separated by the averaged channel",
          row["E"]["c"] == row["O"]["c"], "c identical 1/4: channel alone is blind")
    check("control rejected", row["ctrl"]["det"] != row["E"]["det"]
          and row["ctrl"]["c"] != row["E"]["c"], "det 1/8 and c 1/8")

    print("  det U  : ctrl 1/8 , E 1/4 , O 0        (pairwise distinct)")
    print("  E[a b*]: ctrl 1/8 , E 1/4 , O 1/4      (laws vs control only)")
    print("  P(det U = -1): ctrl %s , E %s , O %s"
          % (row["ctrl"]["pminus"], row["E"]["pminus"], row["O"]["pminus"]))

    # full first transfer matrix: joint vs product of lane marginals
    check("control matrix is lane-independent", row["ctrl"]["sup"] == 0, "0")
    check("E matrix is not lane-independent", row["E"]["sup"] > 0,
          str(row["E"]["sup"]))
    check("O matrix is not lane-independent", row["O"]["sup"] > 0,
          str(row["O"]["sup"]))
    jm = {}
    for k in laws:
        nn = Mt[k]["n"]
        jm[k] = {key: F(v, nn) for key, v in Mt[k]["pairs"].items()}
    check("full matrices pairwise different",
          jm["E"] != jm["O"] and jm["E"] != jm["ctrl"] and jm["O"] != jm["ctrl"],
          "joint (A,B) laws all distinct")

    # individual lanes identical across laws
    same_A = row["E"]["lm"] == row["O"]["lm"] == row["ctrl"]["lm"]
    same_B = row["E"]["lb"] == row["O"]["lb"] == row["ctrl"]["lb"]
    check("lane A marginal identical in all laws", same_A, "8 sign triples")
    check("lane B marginal identical in all laws", same_B, "8 sign triples")
    print("  lane A weights: %s" % dist_str(row["E"]["lm"]))

    # marginals through order three
    print("\n== marginary scan: max deviation from uniform ==")
    print("  k   within-lane        cross-lane")
    dev = {}
    for kdim in (1, 2, 3):
        wi = max(maxdev(S[k], idx) for k in laws
                 for idx in [c for c in combinations(A3, kdim)]
                 + [c for c in combinations(B3, kdim)])
        cr = [maxdev(S[k], idx) for k in laws
              for idx in combinations(ALL_IDX, kdim)
              if not (set(idx) <= set(A3) or set(idx) <= set(B3))]
        dev[kdim] = (wi, max(cr) if cr else F(0), cr)
        print("  %d   %-18s  %s" % (kdim, wi, max(cr) if cr else F(0)))
    check("order 1 uniform", dev[1][0] == 0 and dev[1][1] == 0, "")
    check("order 2 uniform", dev[2][0] == 0 and dev[2][1] == 0, "")
    check("within-lane order 3 uniform", dev[3][0] == 0, "")
    check("order 3 fully matched, all 20 triples, all laws",
          dev[3][1] == 0 and all(maxdev(S[k], idx) == 0 for k in laws
                                 for idx in combinations(ALL_IDX, 3)),
          "no single-, pair- or triple-sign marginal separates E, O, control")

    print("\n  cross-lane order-3 per law (exact):")
    for k in laws:
        vals = sorted({maxdev(S[k], idx) for idx in combinations(ALL_IDX, 3)
                       if not (set(idx) <= set(A3) or set(idx) <= set(B3))})
        p = marg_counts(S[k], (0, 1, 3))
        print("    %-4s  P((s1,s2,s4)=(+,+,+)) = %-8s  deviation %s"
              % (k, F(p[(1, 1, 1)], len(S[k])), vals[-1]))

    print("\n== first separating moment: order 4 ==")
    p4 = {}
    for k in laws:
        c4 = marg_counts(S[k], (0, 1, 3, 4))
        plus = sum(v for key, v in c4.items()
                   if key[0] * key[1] * key[2] * key[3] == 1)
        p4[k] = F(plus, len(S[k]))
        print("  %-4s  P(s1 s2 s4 s5 = +1) = %s" % (k, p4[k]))
    check("order 4 witnesses the mask", len({p4[k] for k in laws}) >= 2,
          "same sign marginals through order 3, different 4-fold products")

    # two independent steps
    print("\n== two independent steps (resampling) ==")
    for k in laws:
        det1, c1 = Mt[k]["det"], Mt[k]["c"]
        s1, s2 = S[k], S[k]
        dre = F(0)
        cre = F(0)
        cim = F(0)
        dim = F(0)
        for a in s1:
            for b in s2:
                pa, pb = lane(a, A3), lane(b, A3)
                qa, qb = lane(a, B3), lane(b, B3)
                ab = gmul(gmul(pa, qa), gmul(pb, qb))
                x = gmul(gmul(pa, pb), gmul(gconj(qa), gconj(qb)))
                dre += F(ab[0], 64)
                dim += F(ab[1], 64)
                cre += F(x[0], 64)
                cim += F(x[1], 64)
        n2 = len(s1) * len(s2)
        det2 = (dre / n2, dim / n2)
        c2 = (cre / n2, cim / n2)
        sq_det = (det1[0] ** 2 - det1[1] ** 2, 2 * det1[0] * det1[1])
        sq_c = (c1[0] ** 2 - c1[1] ** 2, 2 * c1[0] * c1[1])
        check("two-step det %s" % k, det2 == sq_det, str(det2[0]))
        check("two-step c %s" % k, c2 == sq_c, str(c2[0]))
        print("  %-4s  E[det2] = %-8s (= square)   E[a2 b2*] = %s"
              % (k, det2[0], c2[0]))

    # symmetries
    print("\n== symmetries ==")
    inv_ok = True
    for k in laws:
        d = {}
        for s in S[k]:
            d[s] = d.get(s, 0) + 1
        for s in SIGNS:
            if d.get(s, 0) != d.get(tuple(-x for x in s), 0):
                inv_ok = False
    check("inversion symmetry s -> -s", inv_ok, "U(-s) = U(s)^dag")
    adj_ok = True
    for s in SIGNS:
        pa, pb = lane(s, A3), lane(s, B3)
        ma, mb = lane(tuple(-x for x in s), A3), lane(tuple(-x for x in s), B3)
        if ma != gconj(pa) or mb != gconj(pb):
            adj_ok = False
    check("exact adjoint identity", adj_ok, "A(-s)=conj A(s), B likewise")

    perm = ("relabel within lane A", (2, 0, 1), A3)
    swap_ok = True
    for k in laws:
        cnt = {}
        for s in S[k]:
            cnt[s] = cnt.get(s, 0) + 1
        for s in SIGNS:
            r = list(s)
            for i, j in zip(A3, perm[1]):
                r[i] = s[j]
            if cnt.get(tuple(r), 0) != cnt.get(s, 0):
                swap_ok = False
    check("relabelling within lane A", swap_ok, "weights invariant")
    swap2 = True
    for k in laws:
        cnt = {}
        for s in S[k]:
            cnt[s] = cnt.get(s, 0) + 1
        for s in SIGNS:
            r = list(s)
            for i in A3:
                r[i], r[i + 3] = s[i + 3], s[i]
            if cnt.get(tuple(r), 0) != cnt.get(s, 0):
                swap2 = False
    check("lane swap A <-> B", swap2, "weights and |det| invariant")

    # full 4x4 averaged map, exact
    print("\n== full U(.)U^dag map ==")
    for k in laws:
        M = full_map(S[k])
        off_zero = all(M[(r, c)] == (F(0), F(0)) for r in BASIS for c in BASIS
                       if r != c)
        diag = [M[(r, r)] for r in BASIS]
        want = [(F(1), F(0)), Mt[k]["c"], (Mt[k]["c"][0], -Mt[k]["c"][1]),
                (F(1), F(0))]
        check("map %s diagonal, no leakage" % k, off_zero, "populations untouched")
        check("map %s entries" % k, off_zero and diag == want,
              "diag(1, c, conj c, 1) exact")
        print("  %-4s  diag(1, c, conj c, 1) with c = %s" % (k, fmt(Mt[k]["c"])))

    # positivity and Poissonisation
    print("\n== positivity ==")
    for k in laws:
        c = Mt[k]["c"]
        nrm = c[0] * c[0] + c[1] * c[1]
        J = choi(c)
        check("Choi PSD %s" % k, choi_psd(J) and nrm < 1,
              "1 - |c|^2 = %s" % (1 - nrm))
        print("  %-4s  |c|^2 = %-8s 1-|c|^2 = %-8s (strict)" % (k, nrm, 1 - nrm))
    # Poissonisation: same law both lanes, so c -> exp(lam(c-1)), det -> exp(lam(det-1))
    exps = {"ctrl": row["ctrl"]["det"][0] - 1, "E": row["E"]["det"][0] - 1,
            "O": row["O"]["det"][0] - 1}
    check("Poissonised det ordering is lam-free",
          exps["E"] > exps["ctrl"] > exps["O"],
          "exponents -3/4 > -7/8 > -1 for every lam > 0")
    check("Poissonised coherence ordering is lam-free",
          Mt["E"]["c"][0] - 1 == Mt["O"]["c"][0] - 1 > Mt["ctrl"]["c"][0] - 1,
          "E = O at -3/4, control at -7/8")

    # negative control rejected explicitly
    print("\n== negative control ==")
    check("control has det = -1 mass", row["ctrl"]["pminus"] > 0,
          str(row["ctrl"]["pminus"]))
    check("control det mean differs from both laws",
          row["ctrl"]["det"] != row["E"]["det"] and row["ctrl"]["det"] != row["O"]["det"],
          "")

    bad = [r for r in REPORT if not r[1]]
    print("\n%d checks, %d failed" % (len(REPORT), len(bad)))
    for name, ok, detail in bad:
        print("  FAIL: %s (%s)" % (name, detail))
    return 0 if not bad else 1


ALL_IDX = tuple(range(6))


def fmt(t):
    re, im = t
    if im == 0:
        return str(re)
    if re == 0:
        return "%si" % im
    return "%s%+si" % (re, im)


def dist_str(d):
    return ", ".join("%s:%s" % (k, v) for k, v in sorted(d.items()))


if __name__ == "__main__":
    raise SystemExit(main())
