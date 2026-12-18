#!/usr/bin/env python3
"""Exact checks for algebra.md.

Hilbert-Schmidt product <A,B> = sum conj(A_ij) B_ij. All arithmetic is exact:
integers, fractions and Gaussian rationals, no floats.

Checked: su(2) Casimir and J_z eigenvalues of Q1 (spin 3/2), D1 and D2
(spin 1/2), the triple products <Q1 Q1* Q1, D1> = -1 and <D1 D1* D1, Q1> = -4
with <Q1, D1> = 0, the doublet cubic overlap 4a(2b^2 - a^2), the failure of
span containment, the quaternion average identity E[D Y D*] = ((tr A)/2) I_2 + w
on the level, and the restriction of T to A0 = End(C^3) (x) I_2: idempotent,
trace 2, neutral fixed vectors, charged kernel.
"""

from fractions import Fraction as F

Z = (F(0), F(0))
O = (F(1), F(0))


def cadd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def csub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def cmul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def cconj(x):
    return (x[0], -x[1])


def csum(v):
    s = Z
    for x in v:
        s = cadd(s, x)
    return s


def cmat(A, B):
    n, k, m = len(A), len(B), len(B[0])
    return [[csum([cmul(A[i][t], B[t][j]) for t in range(k)])
             for j in range(m)] for i in range(n)]


def cadj(A):
    return [[cconj(A[j][i]) for j in range(len(A))] for i in range(len(A[0]))]


def cscale(s, A):
    return [[(s * x[0], s * x[1]) for x in row] for row in A]


def ckron(A, B):
    ra, ca, rb, cb = len(A), len(A[0]), len(B), len(B[0])
    return [[cmul(A[i // rb][j // cb], B[i % rb][j % cb])
             for j in range(ca * cb)] for i in range(ra * rb)]


def cmat_add(A, B):
    return [[cadd(A[i][j], B[i][j]) for j in range(len(A[0]))]
            for i in range(len(A))]


def cmat_sub(A, B):
    return [[csub(A[i][j], B[i][j]) for j in range(len(A[0]))]
            for i in range(len(A))]


def off(a, b, c, d, e, f):
    M = [[0] * 6 for _ in range(6)]
    M[0][4] = a
    M[0][5] = b
    M[1][4] = c
    M[1][5] = -a
    M[2][4] = d
    M[2][5] = e
    M[3][4] = f
    M[3][5] = -d
    return M


def mul(A, B):
    n, k, m = len(A), len(B), len(B[0])
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(m)]
            for i in range(n)]


def transp(A):
    return [list(r) for r in zip(*A)]


def tr(A):
    return sum(A[i][i] for i in range(len(A)))


def ip(A, B):
    return sum(A[i][j] * B[i][j]
               for i in range(len(A)) for j in range(len(A[0])))


def report(name, ok):
    print(("PASS " if ok else "FAIL ") + name)
    return ok


def main():
    good = True

    Q1 = off(1, 0, 0, 0, -1, 0)
    D1 = off(1, 0, 0, 0, 2, 0)
    Q3 = mul(mul(Q1, transp(Q1)), Q1)
    D3 = mul(mul(D1, transp(D1)), D1)

    # Verify su(2) multiplet membership: Q1 has spin 3/2 (Casimir 15/4),
    # D1 and D2 = [J_-, D1] have spin 1/2 (Casimir 3/4).
    I2 = [[O, Z], [Z, O]]
    sx = [[Z, O], [O, Z]]
    sy = [[Z, (F(0), F(-1))], [(F(0), F(1)), Z]]
    sz = [[O, Z], [Z, (F(-1), F(0))]]
    I3 = [[O if i == j else Z for j in range(3)] for i in range(3)]

    def emb3(M2):
        out = [[Z] * 3 for _ in range(3)]
        for i in range(2):
            for j in range(2):
                out[i][j] = M2[i][j]
        return out

    Jx = cscale(F(1, 2), cmat_add(ckron(emb3(sx), I2), ckron(I3, sx)))
    Jy = cscale(F(1, 2), cmat_add(ckron(emb3(sy), I2), ckron(I3, sy)))
    Jz = cscale(F(1, 2), cmat_add(ckron(emb3(sz), I2), ckron(I3, sz)))
    iJy = [[cmul((F(0), F(1)), x) for x in row] for row in Jy]
    Jm = cmat_sub(Jx, iJy)

    def ad(A, X):
        return cmat_sub(cmat(A, X), cmat(X, A))

    def casimir(X):
        out = [[Z] * 6 for _ in range(6)]
        for J in (Jx, Jy, Jz):
            out = cmat_add(out, ad(J, ad(J, X)))
        return out

    def to_c(M):
        return [[(F(x), F(0)) for x in row] for row in M]

    Q1c, D1c = to_c(Q1), to_c(D1)
    D2c = ad(Jm, D1c)
    D2 = [[int(D2c[i][j][0]) for j in range(6)] for i in range(6)]
    good &= report("Q1 is spin 3/2, weight +1/2",
                   casimir(Q1c) == cscale(F(15, 4), Q1c)
                   and ad(Jz, Q1c) == cscale(F(1, 2), Q1c))
    good &= report("D1 is spin 1/2, weight +1/2",
                   casimir(D1c) == cscale(F(3, 4), D1c)
                   and ad(Jz, D1c) == cscale(F(1, 2), D1c))
    good &= report("D2 = [J_-, D1] is spin 1/2, weight -1/2",
                   all(D2c[i][j][1] == 0 for i in range(6) for j in range(6))
                   and D2[1][4] == 2 and D2[2][4] == -1 and D2[3][5] == 1
                   and sum(abs(D2[i][j]) for i in range(6) for j in range(6)) == 4
                   and casimir(D2c) == cscale(F(3, 4), D2c)
                   and ad(Jz, D2c) == cscale(F(-1, 2), D2c))

    good &= report("<Q1,D1> = 0", ip(Q1, D1) == 0)
    good &= report("Q1Q1*Q1 = E04 - 2E15 - 2E25",
                   Q3[0][4] == 1 and Q3[1][5] == -2 and Q3[2][5] == -2
                   and sum(abs(Q3[i][j]) for i in range(6)
                           for j in range(6)) == 5)
    good &= report("D1D1*D1 = E04 - 5E15 + 10E25",
                   D3[0][4] == 1 and D3[1][5] == -5 and D3[2][5] == 10
                   and sum(abs(D3[i][j]) for i in range(6)
                           for j in range(6)) == 16)
    good &= report("<Q1Q1*Q1,D1> = -1", ip(Q3, D1) == -1)
    good &= report("<D1D1*D1,Q1> = -4", ip(D3, Q1) == -4)
    good &= report("Q1Q1*Q1 not in span(Q1,D1)", Q3[0][4] + Q3[1][5] != 0)

    cubic_ok = True
    for a in (-2, -1, 0, 1, 2):
        for b in (-2, -1, 0, 1, 2):
            X = [[a * D1[i][j] + b * D2[i][j] for j in range(6)] for i in range(6)]
            X3 = mul(mul(X, transp(X)), X)
            if ip(X3, Q1) != 4 * a * (2 * b * b - a * a):
                cubic_ok = False
    good &= report("doublet cubic form <X X* X, Q1> = 4a(2b^2 - a^2)", cubic_ok)

    # Quaternion subgroup of SU(2): exact second moments.
    gi = [[(F(0), F(1)), Z], [Z, (F(0), F(-1))]]
    gj = [[Z, O], [(F(-1), F(0)), Z]]
    gk = [[Z, (F(0), F(1))], [(F(0), F(1)), Z]]
    quat = []
    for g in (I2, gi, gj, gk):
        quat.append(g)
        quat.append(cscale(F(-1), g))

    def dmat(g):
        D = [[Z] * 3 for _ in range(3)]
        for i in range(2):
            for j in range(2):
                D[i][j] = g[i][j]
        D[2][2] = O
        return D

    def avg(Y):
        total = [[Z] * 3 for _ in range(3)]
        for g in quat:
            D = dmat(g)
            term = cmat(cmat(D, Y), cadj(D))
            total = [[cadd(total[i][j], term[i][j]) for j in range(3)]
                     for i in range(3)]
        return [[(x[0] / 8, x[1] / 8) for x in row] for row in total]

    def projected(Y):
        h = ((Y[0][0][0] + Y[1][1][0]) / 2,
             (Y[0][0][1] + Y[1][1][1]) / 2)
        out = [[Z] * 3 for _ in range(3)]
        out[0][0] = h
        out[1][1] = h
        out[2][2] = Y[2][2]
        return out

    unit = {}
    for a in range(3):
        for b in range(3):
            Y = [[Z] * 3 for _ in range(3)]
            Y[a][b] = O
            unit[(a, b)] = Y

    good &= report("quaternion average = ((tr A)/2) I2 + w",
                   all(avg(unit[(a, b)]) == projected(unit[(a, b)])
                       for a in range(3) for b in range(3)))

    order = [(a, b) for a in range(3) for b in range(3)]
    T = [[F(0)] * 9 for _ in range(9)]
    real = True
    for col, (a, b) in enumerate(order):
        M = avg(unit[(a, b)])
        for row, (c, d) in enumerate(order):
            if M[c][d][1] != 0:
                real = False
            T[row][col] = M[c][d][0]
    good &= report("transfer on A0 is real", real)

    T2 = [[sum(T[i][k] * T[k][j] for k in range(9)) for j in range(9)]
          for i in range(9)]
    good &= report("T on A0 is idempotent", T2 == T)
    good &= report("trace of T on A0 is 2", tr(T) == 2)

    charged = [order.index(x) for x in ((0, 2), (1, 2), (2, 0), (2, 1))]
    good &= report("charged directions of A0 lie in the kernel",
                   all(T[i][j] == 0 for i in range(9) for j in charged))

    v = [F(0)] * 9
    v[order.index((0, 0))] = F(1)
    v[order.index((1, 1))] = F(1)
    w = [F(0)] * 9
    w[order.index((2, 2))] = F(1)
    fixed = [sum(T[i][j] * v[j] for j in range(9)) for i in range(9)]
    fixed2 = [sum(T[i][j] * w[j] for j in range(9)) for i in range(9)]
    good &= report("diag(1,1,0) is a fixed neutral vector", fixed == v)
    good &= report("diag(0,0,1) is a fixed neutral vector", fixed2 == w)

    print("restricted spectrum of T on A0: 1 twice, 0 seven times")
    print("1/2 is not an eigenvalue of an idempotent with trace 2")
    print("ALL CHECKS PASSED" if good else "SOME CHECKS FAILED")
    raise SystemExit(0 if good else 1)


if __name__ == "__main__":
    main()
