#!/usr/bin/env python3
"""sectors_test.py -- exact stdlib checker for README.md.

Ontology: an open sector is an open end of a word in the oriented link
L = (3,2)_{1/6} and its dual L* = (3bar,2)_{-1/6}, an irrep of
su(3) + su(2) + u(1) with Y = (n - m)/6 fixed by the link's central
generator.  Composition is tensor product.  This file checks, with exact
rational arithmetic only:

  1. completeness of every decomposition: total dimension = 6^(n+m);
  2. the minimal word of each of the five multiplets of one generation,
     and its multiplicity;
  3. that every minimal word is pure (a power of L or of L*);
  4. that the sector union at every truncation is conjugation-closed,
     hence has chiral index exactly zero;
  5. the two U(1)_Y anomaly sums of the generation.

Standard library only; run under `python -I -B`.
"""
from fractions import Fraction

# ---------------------------------------------------------------- SU(3)
# GL(3) partitions with at most three rows; SU(3) Dynkin labels are
# (a-b, b-c) for the partition (a,b,c), a full column being the trivial
# determinant of SU(3).

def _parts(n, rows, cap):
    if rows == 0:
        if n == 0:
            yield ()
        return
    for a in range(min(n, cap), -1, -1):
        for rest in _parts(n - a, rows - 1, a):
            yield (a,) + rest


def partitions(n):
    return list(_parts(n, 3, n))


def _cells(shape):
    return [(r, c) for r, ln in enumerate(shape) for c in range(ln)]


def lr(nu, lam, mu):
    """GL(3) Littlewood-Richardson coefficient by tableau enumeration."""
    seen = set(_cells(lam))
    skew = [c for c in _cells(nu) if c not in seen]
    if len(skew) != sum(mu):
        return 0
    k = len(mu)
    total = 0
    for vals in _products(len(skew), k):
        if tuple(sum(1 for v in vals if v == i) for i in range(1, k + 1)) != mu:
            continue
        tab = dict(zip(skew, vals))
        ok = True
        for (r, c), v in tab.items():
            if (r, c + 1) in tab and v > tab[(r, c + 1)]:
                ok = False
                break
            if (r + 1, c) in tab and v >= tab[(r + 1, c)]:
                ok = False
                break
        if not ok:
            continue
        # Yamanouchi word: rows right-to-left, top to bottom
        word = [tab[c] for c in sorted(tab, key=lambda rc: (rc[0], -rc[1]))]
        cnt = [0] * (k + 1)
        for v in word:
            cnt[v] += 1
            if any(cnt[i] < cnt[i + 1] for i in range(1, k)):
                ok = False
                break
        if ok:
            total += 1
    return total


def _products(n, k):
    if n == 0:
        yield ()
        return
    for v in range(1, k + 1):
        for rest in _products(n - 1, k):
            yield (v,) + rest


def multiply(d, factor):
    out = {}
    for lam, mult in d.items():
        n = sum(lam) + sum(factor)
        for nu in partitions(n):
            if any(nu[i] < (lam[i] if i < len(lam) else 0) for i in range(3)):
                continue
            c = lr(nu, lam, factor)
            if c:
                out[nu] = out.get(nu, 0) + mult * c
    return out


def su3_dim(p, q):
    return (p + 1) * (q + 1) * (p + q + 2) // 2


def su3_labels(shape):
    a, b, c = (list(shape) + [0, 0, 0])[:3]
    return (a - b, b - c)


# ---------------------------------------------------------------- SU(2)
# 2j is an integer J; J (x) 1 = (J-1) + (J+1).

def su2_spins(k):
    d = {0: 1}
    for _ in range(k):
        nd = {}
        for J, mult in d.items():
            for Jp in (J - 1, J + 1):
                if Jp >= 0:
                    nd[Jp] = nd.get(Jp, 0) + mult
        d = nd
    return d


def su2_dim(J):
    return J + 1


# ------------------------------------------------------- sector algebra

LINK = (1, 0, 0)      # (3,2): GL(3) partition of the 3, SU(2) J=1
DUAL = (1, 1, 0)      # (3bar,2): the same J, Y reversed


def word(n, m):
    """Decompose L^n (L*)^m into {(p,q,2j,Y): multiplicity}."""
    gl = {(0, 0, 0): 1}
    for _ in range(n):
        gl = multiply(gl, LINK)
    for _ in range(m):
        gl = multiply(gl, DUAL)
    spins = su2_spins(n + m)
    Y = Fraction(n - m, 6)
    out = {}
    for shape, gm in gl.items():
        p, q = su3_labels(shape)
        for J, sm in spins.items():
            key = (p, q, J, Y)
            out[key] = out.get(key, 0) + gm * sm
    return out


def dim(key):
    p, q, J, _ = key
    return su3_dim(p, q) * su2_dim(J)


def conj(key):
    p, q, J, Y = key
    return (q, p, J, -Y)


GENERATION = {
    "Q=(3,2)_{1/6}":     (1, 0, 1, Fraction(1, 6)),
    "u^c=(3bar,1)_{-2/3}": (0, 1, 0, Fraction(-2, 3)),
    "d^c=(3bar,1)_{1/3}":  (0, 1, 0, Fraction(1, 3)),
    "L=(1,2)_{-1/2}":    (0, 0, 1, Fraction(-1, 2)),
    "e^c=(1,1)_{1}":     (0, 0, 0, Fraction(1)),
}

MAXLEN = 6


def main():
    checks = 0

    # 1. completeness of the decomposition at every word of length <= 6
    for n in range(MAXLEN + 1):
        for m in range(MAXLEN + 1 - n):
            d = word(n, m)
            assert sum(dim(k) * v for k, v in d.items()) == 6 ** (n + m), (n, m)
            checks += 1

    assert len(word(6, 0)) == 28  # distinct irreps, not the dimension or a copy count
    checks += 1
    # 2. minimal word and multiplicity of each generation multiplet
    minimal = {}
    for name, target in GENERATION.items():
        found = None
        for length in range(MAXLEN + 1):
            for n in range(length + 1):
                m = length - n
                d = word(n, m)
                if target in d:
                    found = (n, m, d[target])
                    break
            if found:
                break
        assert found is not None, name
        minimal[name] = found

    table = {k: v for k, v in minimal.items()}
    assert [v[2] for v in minimal.values()] == [1, 6, 1, 2, 25]
    # each minimal word is pure: one exponent is zero
    assert all(n == 0 or m == 0 for n, m, _ in minimal.values())
    # length profile, and the total 16
    lengths = [n + m for n, m, _ in minimal.values()]
    assert sorted(lengths) == [1, 2, 3, 4, 6] and sum(lengths) == 16
    # uniqueness of the minimal word at its own length
    for name, target in GENERATION.items():
        n0, m0, _ = minimal[name]
        for n in range(n0 + m0 + 1):
            m = n0 + m0 - n
            if (n, m) != (n0, m0):
                assert target not in word(n, m), (name, n, m)
    checks += len(minimal)

    # 3. conjugation-closure of every truncation and zero chiral index
    for K in range(MAXLEN + 1):
        union = {}
        for n in range(K + 1):
            for m in range(K + 1 - n):
                for k, v in word(n, m).items():
                    union[k] = union.get(k, 0) + v
        for k, v in union.items():
            assert union.get(conj(k), 0) == v, (K, k)
        checks += 1

    # 4. the two U(1)_Y anomaly sums of one generation
    tot = sum(dim(k) * k[3] for k in GENERATION.values())
    cub = sum(dim(k) * k[3] ** 3 for k in GENERATION.values())
    assert tot == 0 and cub == 0
    checks += 2

    print("sectors_test: PASS (%d checks)" % checks)
    for name, (n, m, mult) in minimal.items():
        print("  %-22s L^%d (L*)^%d   mult %d" % (name, n, m, mult))
    print("  minimal lengths %s, sum %d" % (sorted(lengths), sum(lengths)))
    print("  net chirality over every truncation K<=%d: 0" % MAXLEN)
    print("  anomaly sums: Sum Y = %s, Sum Y^3 = %s" % (tot, cub))


if __name__ == "__main__":
    main()
