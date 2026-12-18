#!/usr/bin/env python3
"""Exact rational audit of all 14 SU(2)-covariant continuous-time (GKSL) jump
multiplets on H = (C^2_plane + C_level) x C^2_qubit, charge grading
G = diag(1, 1, 1, 1, -1, -1).

Standard library only. Every number is an exact rational (fractions.Fraction).
No floats, no measured masses, no fitting.

Verified here, all exactly:
  (C1) H decomposes as V_0 + V_1 + V_1/2 (dims 1, 3, 2), charges +1, +1, -1.
  (C2) End(H) splits into 14 irreducible covariant jump multiplets:
       8 neutral (dim 20) and 6 charged (dim 16).
  (C3) Frame identities for all 14 multiplets.
  (C4) Exact minimal-polynomial spectra for ALL 14 single-multiplet generators:
       rigid ratios in {3/8, 1/2, 1} (and one with no neutral decay).
  (C5) Two-multiplet family (V_0<-V_0) + t (V_h<-V_h): ratio = t/2 sweeps every
       positive rational (exact witnesses 1/200 and 4).
"""

from fractions import Fraction as Fr

N = 6
NEU_DIM = 20
CH_DIM = 16


def zeros(r, c=None):
    c = r if c is None else c
    return [[Fr(0)] * c for _ in range(r)]


def ident(r):
    M = zeros(r)
    for i in range(r):
        M[i][i] = Fr(1)
    return M


def add(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def sub(A, B):
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def smul(c, A):
    return [[c * A[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mul(A, B):
    n, k, m = len(A), len(B), len(B[0])
    C = zeros(n, m)
    for i in range(n):
        Ai, Ci = A[i], C[i]
        for t in range(k):
            a = Ai[t]
            if a == 0:
                continue
            Bt = B[t]
            for j in range(m):
                if Bt[j] != 0:
                    Ci[j] += a * Bt[j]
    return C


def tr(A):
    return sum(A[i][i] for i in range(len(A)))


def dag(A):
    return [[A[j][i] for j in range(len(A))] for i in range(len(A[0]))]


def kron(A, B):
    n, m, p, q = len(A), len(A[0]), len(B), len(B[0])
    C = zeros(n * p, m * q)
    for i in range(n):
        for j in range(m):
            a = A[i][j]
            if a == 0:
                continue
            for k in range(p):
                for l in range(q):
                    if B[k][l] != 0:
                        C[i * p + k][j * q + l] = a * B[k][l]
    return C


def iszero(A):
    return all(A[i][j] == 0 for i in range(len(A)) for j in range(len(A[0])))


def eq(A, B):
    return all(A[i][j] == B[i][j] for i in range(len(A)) for j in range(len(A[0])))


def poly_eval(M, roots):
    """Evaluate prod_{r in roots} (M + r I) exactly."""
    n = len(M)
    I = ident(n)
    P = ident(n)
    for r in roots:
        P = mul(P, add(M, smul(r, I)))
    return P


def assert_exact_spectrum(M, roots, label):
    """Verify every eigenvalue of M is in {-r : r in roots} AND every root occurs."""
    assert iszero(poly_eval(M, roots)), f"{label}: annihilating polynomial failed"
    for r in roots:
        without = [x for x in roots if x != r]
        if without:
            assert not iszero(poly_eval(M, without)), f"{label}: root {r} missing"


# ---------------------------------------------------------------- H and SU(2) action
Jz = zeros(N)
for i, v in enumerate([Fr(1), Fr(0), Fr(0), Fr(-1), Fr(1, 2), Fr(-1, 2)]):
    Jz[i][i] = v
S3p = zeros(3)
S3p[0][1] = Fr(1)
s2p = zeros(2)
s2p[0][1] = Fr(1)
Jp = add(kron(S3p, ident(2)), kron(ident(3), s2p))
Jm = dag(Jp)
G = zeros(N)
for i in range(4):
    G[i][i] = Fr(1)
for i in range(4, 6):
    G[i][i] = Fr(-1)


def com(A, B):
    return sub(mul(A, B), mul(B, A))


Cas = add(mul(Jz, Jz), smul(Fr(1, 2), add(mul(Jp, Jm), mul(Jm, Jp))))


def proj(C, vals, lam):
    P = ident(len(C))
    for l2 in vals:
        if l2 == lam:
            continue
        P = mul(P, smul(Fr(1) / (lam - l2), sub(C, smul(l2, ident(len(C))))))
    return P


CASVALS = [Fr(0), Fr(2), Fr(3, 4)]
P = {}
for lam in CASVALS:
    Pl = proj(Cas, CASVALS, lam)
    assert eq(mul(Pl, Pl), Pl)
    P[lam] = Pl
    assert tr(Pl) == (1 if lam == 0 else 3 if lam == 2 else 2)
assert eq(add(add(P[Fr(0)], P[Fr(2)]), P[Fr(3, 4)]), ident(N))
for lam, q in ((Fr(0), 1), (Fr(2), 1), (Fr(3, 4), -1)):
    assert tr(mul(G, P[lam])) == q * tr(P[lam])
print("(C1) H = V_0 + V_1 + V_1/2 (dims 1, 3, 2; charges +1, +1, -1): OK")


def cop(E):
    return add(com(Jz, com(Jz, E)), smul(Fr(1, 2), add(com(Jp, com(Jm, E)), com(Jm, com(Jp, E)))))


COP = zeros(N * N, N * N)
for i in range(N):
    for j in range(N):
        E = zeros(N)
        E[i][j] = Fr(1)
        O = cop(E)
        for a in range(N):
            for b in range(N):
                COP[a * N + b][i * N + j] = O[a][b]


def rref_basis(vectors, dim):
    M = [list(v) for v in vectors]
    rows, r = len(M), 0
    for c in range(dim):
        pr = next((i for i in range(r, rows) if M[i][c] != 0), None)
        if pr is None:
            continue
        M[r], M[pr] = M[pr], M[r]
        f = M[r][c]
        M[r] = [x / f for x in M[r]]
        for i in range(rows):
            if i != r and M[i][c] != 0:
                g = M[i][c]
                M[i] = [x - g * y for x, y in zip(M[i], M[r])]
        r += 1
        if r == rows:
            break
    return [M[i] for i in range(r)]


def inv(A):
    n = len(A)
    M = [list(A[i]) + [Fr(1) if i == j else Fr(0) for j in range(n)] for i in range(n)]
    for c in range(n):
        pr = next((i for i in range(c, n) if M[i][c] != 0), None)
        assert pr is not None
        M[c], M[pr] = M[pr], M[c]
        f = M[c][c]
        M[c] = [x / f for x in M[c]]
        for i in range(n):
            if i != c and M[i][c] != 0:
                g = M[i][c]
                M[i] = [x - g * y for x, y in zip(M[i], M[c])]
    return [row[n:] for row in M]


IRR = {Fr(0): Fr(0), Fr(2): Fr(1), Fr(3, 4): Fr(1, 2)}
CHG = {Fr(0): 1, Fr(2): 1, Fr(3, 4): -1}
SPIN2 = {Fr(0): "V_0", Fr(2): "V_1", Fr(3, 4): "V_h"}


def flat(M):
    return [M[i][j] for i in range(N) for j in range(N)]


def unflat(v):
    M = zeros(N)
    for r in range(N * N):
        if v[r] != 0:
            M[r // N][r % N] = v[r]
    return M


def apply36(A, v):
    return [sum(A[r][k] * v[k] for k in range(N * N) if A[r][k] != 0 and v[k] != 0)
            for r in range(N * N)]


mults = []
for la in CASVALS:
    for lb in CASVALS:
        ja, jb = IRR[la], IRR[lb]
        span = []
        for i in range(N):
            for j in range(N):
                E = zeros(N)
                E[i][j] = Fr(1)
                Mx = mul(mul(P[la], E), P[lb])
                if not iszero(Mx):
                    span.append(flat(Mx))
        Bblk = rref_basis(span, N * N)
        assert len(Bblk) == tr(P[la]) * tr(P[lb])
        Js, J = [], abs(ja - jb)
        while J <= ja + jb:
            Js.append(J)
            J = J + 1
        vals = [j * (j + 1) for j in Js]
        tot = 0
        for J in Js:
            cJ = J * (J + 1)
            Pq = ident(N * N)
            for l2 in vals:
                if l2 == cJ:
                    continue
                Pq = mul(Pq, smul(Fr(1) / (cJ - l2), sub(COP, smul(l2, ident(N * N)))))
            B = rref_basis([apply36(Pq, v) for v in Bblk], N * N)
            assert len(B) == 2 * J + 1
            tot += len(B)
            mults.append({"a": la, "b": lb, "J": J, "dim": len(B),
                          "kind": ("NEU" if CHG[la] == CHG[lb] else "CH"),
                          "mats": [unflat(v) for v in B],
                          "name": f"{SPIN2[la]}<-{SPIN2[lb]}"})
        assert tot == tr(P[la]) * tr(P[lb])

neu = [m for m in mults if m["kind"] == "NEU"]
ch = [m for m in mults if m["kind"] == "CH"]
assert len(neu) == 8 and len(ch) == 6
assert sum(m["dim"] for m in neu) == NEU_DIM and sum(m["dim"] for m in ch) == CH_DIM
print("(C2) 14 multiplets (8 neutral dim 20, 6 charged dim 16): OK")


def gen(m):
    mats = m["mats"]
    d = len(mats)
    Gm = [[tr(mul(dag(mats[i]), mats[j])) for j in range(d)] for i in range(d)]
    K = inv(Gm)
    A = zeros(N)
    S = zeros(N * N, N * N)
    for i in range(d):
        for j in range(d):
            k = K[i][j]
            if k == 0:
                continue
            A = add(A, smul(k, mul(dag(mats[i]), mats[j])))
            S = add(S, smul(k, kron(dag(mats[j]), dag(mats[i]))))
    S = sub(S, smul(Fr(1, 2), add(kron(ident(N), A), kron(dag(A), ident(N)))))
    return S, A, K


NEU_IDX = [i * N + j for i in range(N) for j in range(N) if G[i][i] == G[j][j]]
CH_IDX = [i * N + j for i in range(N) for j in range(N) if G[i][i] != G[j][j]]


def blk(S, idx):
    return [[S[r][c] for c in idx] for r in idx]


def find(name, J):
    for m in mults:
        if m["name"] == name and m["J"] == J:
            return m
    raise KeyError((name, J))


# Exhaustive exact spectra for ALL 14 single-multiplet generators.
ALL14 = [
    ("V_0<-V_0", Fr(0),    (Fr(0), Fr(1, 2)),                      (Fr(0), Fr(1, 2)),        Fr(1)),
    ("V_0<-V_1", Fr(1),    (Fr(0), Fr(1, 2), Fr(1)),               (Fr(0), Fr(1, 2)),        Fr(1)),
    ("V_0<-V_h", Fr(1, 2), (Fr(0), Fr(1)),                         (Fr(1, 2),),              Fr(1, 2)),
    ("V_1<-V_0", Fr(1),    (Fr(0), Fr(3, 2), Fr(3)),               (Fr(0), Fr(3, 2)),        Fr(1)),
    ("V_1<-V_1", Fr(0),    (Fr(0), Fr(1, 6)),                      (Fr(0), Fr(1, 6)),        Fr(1)),
    ("V_1<-V_1", Fr(1),    (Fr(0), Fr(1, 2), Fr(3, 2)),            (Fr(0), Fr(1, 2)),        Fr(1)),
    ("V_1<-V_1", Fr(2),    (Fr(0), Fr(5, 6), Fr(3, 2), Fr(5, 2)),  (Fr(0), Fr(5, 6)),        Fr(1)),
    ("V_1<-V_h", Fr(1, 2), (Fr(0), Fr(1)),                         (Fr(1, 2),),              Fr(1, 2)),
    ("V_1<-V_h", Fr(3, 2), (Fr(0), Fr(2)),                         (Fr(1),),                 Fr(1, 2)),
    ("V_h<-V_0", Fr(1, 2), (Fr(0), Fr(1), Fr(2)),                  (Fr(0), Fr(1)),           Fr(1)),
    ("V_h<-V_1", Fr(1, 2), (Fr(0), Fr(1, 3), Fr(2, 3)),            (Fr(0), Fr(1, 3)),        Fr(1)),
    ("V_h<-V_1", Fr(3, 2), (Fr(0), Fr(2, 3), Fr(4, 3)),            (Fr(0), Fr(2, 3)),        Fr(1)),
    ("V_h<-V_h", Fr(0),    (Fr(0),),                               (Fr(1, 4),),              None),
    ("V_h<-V_h", Fr(1),    (Fr(0), Fr(2)),                         (Fr(3, 4),),              Fr(3, 8)),
]
assert len(ALL14) == 14

seen_ratios = set()
for name, J, n_roots, c_roots, want_ratio in ALL14:
    m = find(name, J)
    S, A, K = gen(m)
    coef_b = Fr(2 * J + 1) / tr(P[m["b"]])
    coef_a = Fr(2 * J + 1) / tr(P[m["a"]])
    assert eq(A, smul(coef_b, P[m["b"]]))
    Bf = zeros(N)
    for i in range(len(m["mats"])):
        for jj in range(len(m["mats"])):
            if K[i][jj] != 0:
                Bf = add(Bf, smul(K[i][jj], mul(m["mats"][i], dag(m["mats"][jj]))))
    assert eq(Bf, smul(coef_a, P[m["a"]]))
    Nn, Cc = blk(S, NEU_IDX), blk(S, CH_IDX)
    assert_exact_spectrum(Nn, n_roots, f"{name} J={J} neu")
    assert_exact_spectrum(Cc, c_roots, f"{name} J={J} ch")
    gn = min((r for r in n_roots if r > 0), default=None)
    gc = min((r for r in c_roots if r > 0), default=None)
    ratio = None if gn is None else gc / gn
    assert ratio == want_ratio, (name, J, ratio, want_ratio)
    if ratio is not None:
        seen_ratios.add(ratio)

assert seen_ratios == {Fr(3, 8), Fr(1, 2), Fr(1)}
print("(C3, C4) all 14 frame identities and exact ray spectra verified; rigid ratios =",
      sorted(seen_ratios))

# (C5) Two-multiplet family: ratio = t/2 sweeps every positive rational (witnesses 1/200 and 4).
SP0, _, _ = gen(find("V_0<-V_0", Fr(0)))
SHH, _, _ = gen(find("V_h<-V_h", Fr(0)))
for t, want in ((Fr(1, 100), Fr(1, 200)), (Fr(8), Fr(4))):
    S = add(SP0, smul(t, SHH))
    Nn, Cc = blk(S, NEU_IDX), blk(S, CH_IDX)
    assert_exact_spectrum(Nn, (Fr(0), Fr(1, 2)), f"pair t={t} neu")
    assert_exact_spectrum(Cc, (t / 4, Fr(1, 2) + t / 4), f"pair t={t} ch")
    assert (t / 4) / Fr(1, 2) == want
print("(C5) two-multiplet family gives ratio = t/2 (witnesses 1/200 and 4): OK")
print("ALL EXACT CHECKS PASSED")
