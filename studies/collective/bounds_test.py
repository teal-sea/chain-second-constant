#!/usr/bin/env python3
"""Exact bounds for the real mean determinant Re D under
   - fixed FULL relative-phase law R in (1,-1,i,-i) = (3/8,1/8,1/4,1/4),
   - three-wise uniform signs on the six bits (all 1-,2-,3-marginals uniform),
   - simultaneous reversal (measure invariant under s -> -s).
Stdlib only, exact Fractions, no floats. Prints witnesses and asserts bounds.
"""
from fractions import Fraction
from itertools import product, combinations
from collections import Counter

SIGNS = (1, -1)


# ---- exact Gaussian-integer arithmetic (no floats) ----
def gmul(u, v):
    return (u[0] * v[0] - u[1] * v[1], u[0] * v[1] + u[1] * v[0])


def gconj(u):
    return (u[0], -u[1])


CONFIGS = [s for s in product(SIGNS, repeat=6)]


def prod_row(row):
    z = (1, 0)
    for x in row:
        z = gmul(z, (1, x))          # factor 1 + i*x
    return z


def R_of(s):
    t = gmul(prod_row(s[:3]), gconj(prod_row(s[3:])))
    assert t[0] % 8 == 0 and t[1] % 8 == 0
    return (t[0] // 8, t[1] // 8)    # a unit in {1,-1,i,-i}


def H_of(s):
    t = gmul(prod_row(s[:3]), prod_row(s[3:]))
    assert t[0] % 8 == 0 and t[1] % 8 == 0
    return (t[0] // 8, t[1] // 8)


# ---- orbit classes: (S_a,S_b) up to simultaneous reversal ----
def cell(s):
    sa, sb = sum(s[:3]), sum(s[3:])
    return min((sa, sb), (-sa, -sb))


REPS = []
for sa in (-3, -1, 1, 3):
    for sb in (-3, -1, 1, 3):
        r = min((sa, sb), (-sa, -sb))
        if r not in REPS:
            REPS.append(r)
ORBIT = [REPS.index(cell(s)) for s in CONFIGS]
K = len(REPS)
OSZ = Counter(ORBIT)
assert K == 8


# ---- rank / particular solution / nullspace of the linear system in y_k ----
def build():
    rows, rhs = [], []
    for T in combinations(range(6), 3):
        for pat in product(SIGNS, repeat=3):
            row = [Fraction(0)] * K
            for s, o in zip(CONFIGS, ORBIT):
                if tuple(s[i] for i in T) == pat:
                    row[o] += Fraction(1, OSZ[o])
            rows.append(row)
            rhs.append(Fraction(1, 8))
    Rlaw = {(1, 0): Fraction(3, 8), (-1, 0): Fraction(1, 8),
            (0, 1): Fraction(1, 4), (0, -1): Fraction(1, 4)}
    for r, pr in Rlaw.items():
        row = [Fraction(0)] * K
        for s, o in zip(CONFIGS, ORBIT):
            if R_of(s) == r:
                row[o] += Fraction(1, OSZ[o])
        rows.append(row)
        rhs.append(pr)
    return rows, rhs


def rref(rows, rhs, n):
    A = [list(rows[i]) + [rhs[i]] for i in range(len(rows))]
    m, piv, r = len(A), [], 0
    for c in range(n):
        p = next((i for i in range(r, m) if A[i][c] != 0), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        pv = A[r][c]
        A[r] = [x / pv for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [a - f * b for a, b in zip(A[i], A[r])]
        piv.append(c)
        r += 1
        if r == m:
            break
    for i in range(m):
        if all(A[i][j] == 0 for j in range(n)) and A[i][n] != 0:
            raise AssertionError("inconsistent system")
    return A, piv


rows, rhs = build()
A, piv = rref(rows, rhs, K)
rank = len(piv)
assert rank == 6, rank
free = [c for c in range(K) if c not in piv]
assert len(free) == 2

part = [Fraction(0)] * K
for i, c in enumerate(piv):
    part[c] = A[i][K]
null = []
for fv in free:
    v = [Fraction(0)] * K
    v[fv] = Fraction(1)
    for i, c in enumerate(piv):
        v[c] = -A[i][fv]
    null.append(v)
V0, V1 = null

obj = [Fraction(0)] * K
for s, o in zip(CONFIGS, ORBIT):
    obj[o] += Fraction(H_of(s)[0], OSZ[o])     # mean of Re H over the orbit

base = sum(obj[k] * part[k] for k in range(K))
coef0 = sum(obj[k] * V0[k] for k in range(K))
coef1 = sum(obj[k] * V1[k] for k in range(K))

# inequalities y_k = part_k + alpha*V0_k + beta*V1_k >= 0
cons = [(V0[k], V1[k], part[k]) for k in range(K)]   # a*al + b*be + c >= 0

pts = []
for i in range(len(cons)):
    for j in range(i + 1, len(cons)):
        a1, b1, c1 = cons[i]
        a2, b2, c2 = cons[j]
        det = a1 * b2 - a2 * b1
        if det == 0:
            continue
        al = (-c1 * b2 + b1 * c2) / det
        be = (-a1 * c2 + c1 * a2) / det
        if all(a * al + b * be + c >= 0 for (a, b, c) in cons):
            pts.append((al, be))
assert pts, "no feasible vertex"
vals = sorted(base + coef0 * al + coef1 * be for (al, be) in pts)
lo, hi = vals[0], vals[-1]
print("rank", rank, "free dim", len(free))
print("particular y:", [str(x) for x in part])
print("objective = %s + %s*alpha + %s*beta" % (base, coef0, coef1))
print("alpha,beta feasible vertices:", [(str(a), str(b)) for (a, b) in pts])
print("Re D range:", str(lo), "to", str(hi))

assert lo == Fraction(0, 1), lo
assert hi == Fraction(1, 2), hi


# ---- exact witnesses for both endpoints ----
def witness(al, be):
    y = [part[k] + al * V0[k] + be * V1[k] for k in range(K)]
    assert all(v >= 0 for v in y)
    w = [Fraction(y[ORBIT[i]], OSZ[ORBIT[i]]) for i in range(len(CONFIGS))]
    return y, w


def check(w):
    assert all(x >= 0 for x in w)
    assert sum(w) == 1
    for T in combinations(range(6), 3):
        d = Counter()
        for s, x in zip(CONFIGS, w):
            d[tuple(s[i] for i in T)] += x
        for pat in product(SIGNS, repeat=3):
            assert d[pat] == Fraction(1, 8), (T, pat, d[pat])
    d = Counter()
    for s, x in zip(CONFIGS, w):
        d[R_of(s)] += x
    assert d[(1, 0)] == Fraction(3, 8)
    assert d[(-1, 0)] == Fraction(1, 8)
    assert d[(0, 1)] == Fraction(1, 4)
    assert d[(0, -1)] == Fraction(1, 4)
    reD = sum(x * H_of(s)[0] for s, x in zip(CONFIGS, w))
    imD = sum(x * H_of(s)[1] for s, x in zip(CONFIGS, w))
    return reD, imD


# solve for the vertex attaining the endpoints
lo_pt = min(pts, key=lambda t: base + coef0 * t[0] + coef1 * t[1])
hi_pt = max(pts, key=lambda t: base + coef0 * t[0] + coef1 * t[1])
y_lo, w_lo = witness(*lo_pt)
y_hi, w_hi = witness(*hi_pt)
reD_lo, imD_lo = check(w_lo)
reD_hi, imD_hi = check(w_hi)
print("MIN witness class masses:", [str(v) for v in y_lo], "ReD", str(reD_lo), "ImD", str(imD_lo))
print("MAX witness class masses:", [str(v) for v in y_hi], "ReD", str(reD_hi), "ImD", str(imD_hi))
assert reD_lo == lo and reD_hi == hi
print("OK: sharp attainable interval of Re D is [0, 1/2], both endpoints attained.")
