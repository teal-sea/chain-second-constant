#!/usr/bin/env python3
"""Exact audit: can the Quantum Fisher Information (Bures / SLD) metric of an
entangled link state fix the relative SU(2) x U(1) gauge stiffness

    x = I_T / (I_T + I_Y)      (1/g^2 proportional to the QFI I)

Pure stdlib, exact rational arithmetic (fractions.Fraction), no floats.
"""

from fractions import Fraction as Fr


def zeros(n, m):
    return [[Fr(0)] * m for _ in range(n)]


def eye(n):
    return [[Fr(1) if i == j else Fr(0) for j in range(n)] for i in range(n)]


def diag(v):
    n = len(v)
    M = zeros(n, n)
    for i in range(n):
        M[i][i] = v[i]
    return M


def tr(A):
    return sum((A[i][i] for i in range(len(A))), Fr(0))


def mm(A, B):
    n, k, m = len(A), len(B), len(B[0])
    C = zeros(n, m)
    for i in range(n):
        Ai, Ci = A[i], C[i]
        for t in range(k):
            a = Ai[t]
            if a:
                Bt = B[t]
                for j in range(m):
                    Ci[j] += a * Bt[j]
    return C


def transpose(A):
    return [list(r) for r in zip(*A)]


def kron(A, B):
    n, m = len(A), len(B)
    C = zeros(n * m, n * m)
    for i in range(n):
        for j in range(n):
            a = A[i][j]
            if a:
                for p in range(m):
                    for q in range(m):
                        C[i * m + p][j * m + q] = a * B[p][q]
    return C


def scal(c, A):
    return [[c * x for x in row] for row in A]


def add(A, B):
    return [[x + y for x, y in zip(ra, rb)] for ra, rb in zip(A, B)]


def var_p(p, vals):
    m1 = sum((a * b for a, b in zip(p, vals)), Fr(0))
    m2 = sum((a * b * b for a, b in zip(p, vals)), Fr(0))
    return m2 - m1 * m1


def cov_p(p, a, b):
    return (sum((x * y * z for x, y, z in zip(p, a, b)), Fr(0))
            - sum((x * y for x, y in zip(p, a)), Fr(0))
            * sum((x * z for x, z in zip(p, b)), Fr(0)))


def qfi_sld(lam, G):
    tot = Fr(0)
    n = len(lam)
    for i in range(n):
        for j in range(n):
            s = lam[i] + lam[j]
            if s != 0:
                d = lam[i] - lam[j]
                tot += d * d * G[i][j] * G[j][i] / s
    return 2 * tot


FAMILY = ([(Fr(1, 2), Fr(1, 6))] * 3 + [(Fr(-1, 2), Fr(1, 6))] * 3
          + [(Fr(0), Fr(2, 3))] * 3 + [(Fr(0), Fr(-1, 3))] * 3
          + [(Fr(1, 2), Fr(-1, 2)), (Fr(-1, 2), Fr(-1, 2))]
          + [(Fr(0), Fr(-1))])
T3 = [t for t, _ in FAMILY]
YH = [y for _, y in FAMILY]
DBL = [i for i in range(len(FAMILY)) if T3[i] != 0]


def qfi_metrics(p):
    W = sum((p[i] for i in DBL), Fr(0))
    mt = sum((p[i] * T3[i] for i in range(len(p))), Fr(0))
    I_T1 = 4 * (W / 4)
    I_T3 = 4 * (W / 4 - mt * mt)
    I_Y = 4 * var_p(p, YH)
    I_T3Y = 4 * cov_p(p, T3, YH)
    return I_T1, I_T3, I_Y, I_T3Y


def x_of(I_T, I_Y):
    return None if I_T + I_Y == 0 else I_T / (I_T + I_Y)


BLOCKS = (("Q", range(0, 6)), ("u", range(6, 9)), ("d", range(9, 12)),
          ("L", range(12, 14)), ("e", range(14, 15)))


def state_from_blocks(w):
    p = [Fr(0)] * 15
    for name, rng in BLOCKS:
        rng = list(rng)
        if w[name]:
            each = w[name] / len(rng)
            for i in rng:
                p[i] = each
    assert sum(p, Fr(0)) == 1
    return p


def part1():
    assert qfi_sld([Fr(1, 2), Fr(1, 3), Fr(1, 6)], diag([Fr(1), Fr(-1), Fr(0)])) == 0
    assert qfi_sld([Fr(1, 3)] * 3, diag([Fr(1), Fr(-1), Fr(0)])) == 0
    assert qfi_sld([Fr(1, 2), Fr(1, 2)], [[Fr(0), Fr(1)], [Fr(1), Fr(0)]]) == 0
    assert qfi_sld([Fr(1, 15)] * 15, diag(T3)) == 0
    assert qfi_sld([Fr(1, 15)] * 15, diag(YH)) == 0
    print("P1 commutation lemma ([rho, G] = 0 => F(rho, G) = 0): OK")


def part2a():
    I2 = eye(2)
    G = kron(diag([Fr(1, 2), Fr(-1, 2)]), I2)
    v = [Fr(1), Fr(0), Fr(0), Fr(1)]
    Gv = [sum((G[i][j] * v[j] for j in range(4)), Fr(0)) for i in range(4)]
    A = mm(G, G)
    Av = [sum((A[i][j] * v[j] for j in range(4)), Fr(0)) for i in range(4)]
    m1 = sum((v[i] * Gv[i] for i in range(4)), Fr(0)) / 2
    m2 = sum((v[i] * Av[i] for i in range(4)), Fr(0)) / 2
    GA = diag([Fr(1, 2), Fr(-1, 2)])
    assert m2 - m1 * m1 == tr(mm(GA, GA)) / 2 - (tr(GA) / 2) ** 2 == Fr(1, 4)

    p15 = [Fr(1, 15)] * 15
    I_T1, I_T3, I_Y, I_T3Y = qfi_metrics(p15)
    assert I_T1 == I_T3 == Fr(8, 15) and I_Y == Fr(8, 9) and I_T3Y == 0
    assert x_of(I_T3, I_Y) == Fr(3, 8)

    p16 = [Fr(1, 16)] * 16
    W16 = sum((p16[i] for i in DBL), Fr(0))
    I_T3_16 = W16
    I_Y_16 = 4 * var_p(p16, YH + [Fr(0)])
    assert (I_T3_16, I_Y_16, x_of(I_T3_16, I_Y_16)) == (Fr(1, 2), Fr(5, 6), Fr(3, 8))

    GY6 = diag([Fr(1, 6)] * 6)
    I_Y6 = 4 * (tr(mm(GY6, GY6)) / 6 - (tr(GY6) / 6) ** 2)
    G36 = diag([Fr(1, 2)] * 3 + [Fr(-1, 2)] * 3)
    I_T6 = 4 * (tr(mm(G36, G36)) / 6 - (tr(G36) / 6) ** 2)
    assert I_Y6 == 0 and x_of(I_T6, I_Y6) == 1

    pbad = [Fr(0)] * 15
    for i in (0, 1, 2):
        pbad[i] = Fr(1, 12)
    for i in (3, 4, 5):
        pbad[i] = Fr(1, 6)
    pbad[12] = Fr(1, 4)
    Ib = qfi_metrics(pbad)
    assert Ib[0] == Ib[1] == 1 and Ib[3] == Fr(-1, 3)
    print("P2a canonical max-entangled (d=15,16 => x=3/8) and photon-mixing counterexample: OK")


def part2b():
    seen = {}
    for a in range(13):
        for b in range(13 - a):
            for c in range(13 - a - b):
                for dd in range(13 - a - b - c):
                    e = 12 - a - b - c - dd
                    w = {"Q": Fr(a, 12), "u": Fr(b, 12), "d": Fr(c, 12),
                         "L": Fr(dd, 12), "e": Fr(e, 12)}
                    p = state_from_blocks(w)
                    I_T1, I_T3, I_Y, I_T3Y = qfi_metrics(p)
                    assert I_T3Y == 0 and I_T1 == I_T3
                    x = x_of(I_T3, I_Y)
                    if x is not None:
                        seen.setdefault(x, w)
    xs = sorted(seen)
    assert len(xs) == 752 and xs[0] == 0 and xs[-1] == 1
    for target in (Fr(1, 4), Fr(1, 3), Fr(1, 2), Fr(3, 8), Fr(2, 3), Fr(3, 4)):
        assert target in seen
    print(f"P2b block-uniform sweep (denom 12): {len(xs)} distinct exact x in [0, 1]: OK")


def part3():
    _, I_T, I_Y, _ = qfi_metrics([Fr(1, 15)] * 15)
    expected = [(Fr(1), Fr(3, 8)), (Fr(3, 5), Fr(5, 8)), (Fr(1, 2), Fr(12, 17)),
                (Fr(2), Fr(3, 23)), (Fr(3), Fr(1, 16))]
    for lam, want in expected:
        assert x_of(I_T, lam * lam * I_Y) == want
    print("P3 generator rescaling Y -> lam Y sweeps (0, 1): OK")


def part4():
    I2 = eye(2)
    G = kron(diag([Fr(1, 2), Fr(-1, 2)]), I2)
    GY = kron(diag([Fr(1, 4), Fr(-1, 4)]), I2)
    V = [[Fr(1), Fr(1), Fr(0), Fr(0)],
         [Fr(0), Fr(0), Fr(1), Fr(1)],
         [Fr(0), Fr(0), Fr(1), Fr(-1)],
         [Fr(1), Fr(-1), Fr(0), Fr(0)]]
    assert mm(transpose(V), V) == scal(Fr(2), eye(4))
    Gb = scal(Fr(1, 2), mm(mm(transpose(V), G), V))
    GYb = scal(Fr(1, 2), mm(transpose(V), mm(GY, V)))
    phip = [Fr(1), Fr(0), Fr(0), Fr(1)]
    proj = scal(Fr(1, 2), [[phip[i] * phip[j] for j in range(4)] for i in range(4)])

    for lam in (Fr(0), Fr(1, 3), Fr(1, 2), Fr(2, 3), Fr(1)):
        p = [1 - lam + lam / 4, lam / 4, lam / 4, lam / 4]
        rho = add(scal(1 - lam, proj), scal(lam / 4, eye(4)))
        assert rho == scal(Fr(1, 2), mm(mm(V, diag(p)), transpose(V)))
        F_T = qfi_sld(p, Gb)
        F_Y = qfi_sld(p, GYb)
        q = (1 - lam) ** 2 / ((1 - lam) + lam / 2)
        assert F_T == q and F_Y == q / 4
        assert x_of(F_T, F_Y) == (None if lam == 1 else Fr(4, 5))
    print("P4 isotropic depolarizing noise scales both stiffnesses identically: OK")


def main():
    part1()
    part2a()
    part2b()
    part3()
    part4()
    print("All assertions passed.")


if __name__ == "__main__":
    main()
