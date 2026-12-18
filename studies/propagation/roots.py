"""Exact reproduction for the neutral roots note.

All arithmetic is rational (fractions.Fraction); no floats are used.
The neutral block is M4 direct sum M2. On M4 the two-step transfer S = T^2
has eigenvalues 1, 4/9, 1/36 (eight times) and 0 (six times). The canonical
spectral root S^(1/n) sets a = (4/9)^(1/n) and b = (1/36)^(1/n).

The program verifies, entrywise and exactly:
  * S equals the eigenvalue operator with data (1, 4/9, 1/36, 0);
  * S^(1/n) equals b P + (a-b) H + (1-a) D on M4;
  * the two-level spectator witness is (1-a-2b)/8;
  * the Choi matrix is positive semidefinite at n = 1 and n = 2;
  * the 4x4 positivity bound is (m/4)(1-a) and is attained by the singlet;
  * the witness sign: positive at n = 1, zero at n = 2, negative for n >= 3.
"""

from fractions import Fraction as F

# ---------- complex numbers over the rationals, stored as (re, im) ----------

ZC = (F(0), F(0))
OC = (F(1), F(0))


def cadd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def cmul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def csmul(s, z):
    return (s * z[0], s * z[1])


def cneg(x):
    return (-x[0], -x[1])


def R(x):
    return (x, F(0))


# ---------- the Pauli basis of M2 and of M4 = M2 (x) M2 ----------

_S0 = [[OC, ZC], [ZC, OC]]
_S1 = [[ZC, OC], [OC, ZC]]
_S2 = [[ZC, (F(0), F(-1))], [(F(0), F(1)), ZC]]
_S3 = [[OC, ZC], [ZC, (F(-1), F(0))]]
_SIG = [_S0, _S1, _S2, _S3]


def kron(A, B):
    n, m = len(A), len(B)
    out = [[ZC] * (n * m) for _ in range(n * m)]
    for i in range(n):
        for j in range(n):
            for k in range(m):
                for l in range(m):
                    out[i * m + k][j * m + l] = cmul(A[i][j], B[k][l])
    return out


_BASIS = [kron(_SIG[p], _SIG[q]) for p in range(4) for q in range(4)]


def cvec(X):
    """Coefficients c_pq = tr((sigma_p (x) sigma_q) X) / 4 of a real 4x4 matrix."""
    c = [ZC] * 16
    for idx in range(16):
        M = _BASIS[idx]
        s = ZC
        for i in range(4):
            for j in range(4):
                s = cadd(s, cmul(M[i][j], R(X[j][i])))
        c[idx] = csmul(F(1) / 4, s)
    return c


def recompose(c):
    out = [[ZC] * 4 for _ in range(4)]
    for idx in range(16):
        M = _BASIS[idx]
        for i in range(4):
            for j in range(4):
                out[i][j] = cadd(out[i][j], cmul(M[i][j], c[idx]))
    return out


# ---------- the projection maps P, H, D on coefficient vectors ----------
# s(0) = +1, s(1)=s(2)=s(3) = -1 is the sign pattern of the double spin-flip
# transpose Theta; P = (id + Theta)/2 keeps the (0,0) and the double-traceless
# directions. H is the twirl onto span{I, X0}; D is complete depolarization.

def Pmap(c):
    o = [ZC] * 16
    o[0] = c[0]
    for p in range(1, 4):
        for q in range(1, 4):
            o[p * 4 + q] = c[p * 4 + q]
    return o


def Hmap(c):
    o = [ZC] * 16
    o[0] = c[0]
    s = csmul(F(1) / 3, cadd(cadd(c[5], c[10]), c[15]))
    for p in range(1, 4):
        o[p * 4 + p] = cadd(o[p * 4 + p], s)
    return o


def Dmap(c):
    o = [ZC] * 16
    o[0] = c[0]
    return o


def Phimap(c, a, b):
    Pc, Hc, Dc = Pmap(c), Hmap(c), Dmap(c)
    o = [ZC] * 16
    for idx in range(16):
        o[idx] = cadd(cadd(csmul(b, Pc[idx]), csmul(a - b, Hc[idx])),
                      csmul(F(1) - a, Dc[idx]))
    return o


def Eop(c, e0, eX, eC):
    """Eigenvalue operator: e0 on I, eX on X0, eC on the eight correlations,
    zero on the six single-traceless directions."""
    o = [ZC] * 16
    o[0] = csmul(e0, c[0])
    s = csmul(F(1) / 3, cadd(cadd(c[5], c[10]), c[15]))
    for p in range(1, 4):
        o[p * 4 + p] = cadd(csmul(eX, s), csmul(eC, cadd(c[p * 4 + p], cneg(s))))
    for p in range(1, 4):
        for q in range(1, 4):
            if p != q:
                o[p * 4 + q] = csmul(eC, c[p * 4 + q])
    return o


def Tmap(c):
    o = [ZC] * 16
    o[0] = c[0]
    for p in range(1, 4):
        for q in range(1, 4):
            cpq = c[p * 4 + q]
            if cpq == ZC:
                continue
            o[q * 4 + p] = cadd(o[q * 4 + p], csmul(F(1) / 6, cpq))
            if p == q:
                for i in range(1, 4):
                    o[i * 4 + i] = cadd(o[i * 4 + i], csmul(F(1) / 6, cpq))
    return o


def Smap(c):
    return Tmap(Tmap(c))


def unit(idx):
    e = [ZC] * 16
    e[idx] = OC
    return e


# ---------- 1. basis formulas ----------

assert all(Smap(unit(i)) == Eop(unit(i), F(1), F(4, 9), F(1, 36)) for i in range(16)), \
    "S must equal the eigenvalue operator (1, 4/9, 1/36, 0)"

_SAMPLES = ((F(4, 9), F(1, 36)), (F(2, 3), F(1, 6)), (F(5, 7), F(2, 5)))
for _a, _b in _SAMPLES:
    assert all(Phimap(unit(i), _a, _b) == Eop(unit(i), F(1), _a, _b) for i in range(16)), \
        "S^(1/n) must equal b P + (a-b) H + (1-a) D"

# Theta is an involution and P = (id + Theta)/2.


def Tmap_theta(c):
    sign = {0: F(1), 1: F(-1), 2: F(-1), 3: F(-1)}
    o = [ZC] * 16
    for p in range(4):
        for q in range(4):
            o[p * 4 + q] = csmul(sign[p] * sign[q], c[p * 4 + q])
    return o


for i in range(16):
    assert Tmap_theta(Tmap_theta(unit(i))) == unit(i), "Theta^2 = id"
    _half = [csmul(F(1) / 2, cadd(u, t)) for u, t in zip(unit(i), Tmap_theta(unit(i)))]
    assert Pmap(unit(i)) == _half, "P = (id + Theta)/2"


# ---------- real 4x4 helpers ----------

def PhiM(X, a, b):
    return [[z[0] for z in row] for row in recompose(Phimap(cvec(X), a, b))]


def trace(A):
    return sum(A[i][i] for i in range(4))


def crossed(A, B):
    return sum(A[i][j] * B[j][i] for i in range(4) for j in range(4))


def zero4():
    return [[F(0)] * 4 for _ in range(4)]


# singlet u = (|01> - |10>)/sqrt2 and triplet v = (|00> + |11>)/sqrt2,
# written as rank one blocks with rational entries (the sqrt2 cancels).
uu = zero4(); uu[1][1] = F(1, 2); uu[1][2] = F(-1, 2); uu[2][1] = F(-1, 2); uu[2][2] = F(1, 2)
vv = zero4(); vv[0][0] = F(1, 2); vv[0][3] = F(1, 2); vv[3][0] = F(1, 2); vv[3][3] = F(1, 2)
uv = zero4(); uv[1][0] = F(1, 2); uv[1][3] = F(1, 2); uv[2][0] = F(-1, 2); uv[2][3] = F(-1, 2)
vu = [[uv[j][i] for j in range(4)] for i in range(4)]


def witness(a, b):
    t1 = crossed(PhiM(uu, a, b), vv)
    t2 = crossed(PhiM(uv, a, b), uv)
    t3 = crossed(PhiM(vu, a, b), vu)
    t4 = crossed(PhiM(vv, a, b), uu)
    return (t1 - t2 - t3 + t4) / 4


# ---------- 2. joint witness = (1 - a - 2b)/8 ----------

_M00 = witness(F(0), F(0))
_Ma = witness(F(1), F(0)) - _M00
_Mb = witness(F(0), F(1)) - _M00
assert (_M00, _Ma, _Mb) == (F(1, 8), F(-1, 8), F(-1, 4)), \
    "witness must equal 1/8 - a/8 - b/4 = (1 - a - 2b)/8"
assert _M00 + _Ma + _Mb == witness(F(1), F(1)), "witness is affine in (a, b)"

# ---------- 3. exact PSD test by symmetric elimination ----------

def is_psd(A, n):
    A = [row[:] for row in A]
    for k in range(n):
        if A[k][k] < 0:
            return False
        if A[k][k] == 0:
            for i in range(k + 1, n):
                if A[i][k] != 0:
                    return False
        else:
            for i in range(k + 1, n):
                f = A[i][k] / A[k][k]
                for j in range(k, n):
                    A[i][j] -= f * A[k][j]
    return True


def choi(a, b):
    C = [[F(0)] * 16 for _ in range(16)]
    for i in range(4):
        for j in range(4):
            E = zero4()
            E[i][j] = F(1)
            PE = PhiM(E, a, b)
            for k in range(4):
                for l in range(4):
                    C[i * 4 + k][j * 4 + l] = PE[k][l]
    return C


# ---------- 4. complete positivity at n = 1 and n = 2 ----------

for _a, _b, _name in ((F(4, 9), F(1, 36), "n=1"), (F(2, 3), F(1, 6), "n=2")):
    C = choi(_a, _b)
    assert all(C[i][j] == C[j][i] for i in range(16) for j in range(16)), _name + " Choi symmetric"
    assert is_psd(C, 16), _name + " Choi must be positive semidefinite (Choi's theorem)"

# the three coefficients are nonnegative and sum to one at n = 1, 2
for _a, _b in ((F(4, 9), F(1, 36)), (F(2, 3), F(1, 6))):
    assert _b >= 0 and (_a - _b) >= 0 and (F(1) - _a) >= 0, "coefficients nonnegative"
    assert _b + (_a - _b) + (F(1) - _a) == F(1), "coefficients sum to one"

# ---------- 5. positivity on the 4x4 corner: bound (m/4)(1-a), sharp ----------

def det4(G):
    a, b, c, d = G[0]
    e, f, g, h = G[1]
    i, j, k, l = G[2]
    m, n, o, p = G[3]
    return (a * (f * (k * p - l * o) - g * (j * p - l * n) + h * (j * o - k * n))
            - b * (e * (k * p - l * o) - g * (i * p - l * m) + h * (i * o - k * m))
            + c * (e * (j * p - l * n) - f * (i * p - l * m) + h * (i * n - j * m))
            - d * (e * (j * o - k * n) - f * (i * o - k * m) + g * (i * n - j * m)))


def bound_gap(rho, a, b):
    m = trace(rho)
    G = PhiM(rho, a, b)
    t = (m / 4) * (F(1) - a)
    for i in range(4):
        G[i][i] -= t
    return G


_BATTERY = (uu, vv, [[F(1)] + [F(0)] * 3] + [[F(0), F(0), F(0), F(0)]] * 3,)
# add a mixed state (3/4) uu + (1/4) vv, positive and of trace one
_mix = [[F(3, 4) * uu[i][j] + F(1, 4) * vv[i][j] for j in range(4)] for i in range(4)]
_BATTERY = _BATTERY + (_mix,)

for _a, _b in ((F(4, 9), F(1, 36)), (F(2, 3), F(1, 6)), (F(5, 7), F(2, 5))):
    for _rho in _BATTERY:
        G = bound_gap(_rho, _a, _b)
        assert is_psd(G, 4), "bound (m/4)(1-a) must hold on 4x4 states"
    # sharp: the singlet attains it exactly (gap is PSD with zero determinant)
    G = bound_gap(uu, _a, _b)
    assert det4(G) == 0, "the singlet attains the bound (m/4)(1-a)"

# ---------- 6. witness sign over n ----------

def root_lower_bounds(n):
    """a = (4/9)^(1/n) > 2/3 and b = (1/36)^(1/n) > 1/6, exactly, for n >= 3:
    raise to the n: 4/9 > (2/3)^n and 1/36 > (1/6)^n."""
    assert F(4, 9) > F(2, 3) ** n, "a > 2/3 fails"
    assert F(1, 36) > F(1, 6) ** n, "b > 1/6 fails"


# n = 1: witness (1 - 4/9 - 2/36)/8 = 1/16 > 0
assert (F(1) - F(4, 9) - 2 * F(1, 36)) / 8 == F(1, 16), "n=1 witness 1/16"
# n = 2: witness (1 - 2/3 - 2/6)/8 = 0
assert (F(1) - F(2, 3) - 2 * F(1, 6)) / 8 == 0, "n=2 witness 0"
# n >= 3: since a > 2/3 and b > 1/6, a + 2b > 1, so the witness is negative
for _n in range(3, 81):
    root_lower_bounds(_n)
assert F(2, 3) + 2 * F(1, 6) == F(1), "boundary value a+2b = 1 at n = 2"

if __name__ == "__main__":
    print("neutral roots: all exact checks passed")
    print("basis formula S^(1/n) = b P + (a-b) H + (1-a) D on M4: ok")
    print("two-level spectator witness (1-a-2b)/8: ok")
    print("Choi positive semidefinite, hence completely positive: n = 1, 2")
    print("witness sign: +1/16 at n=1, 0 at n=2, negative for n >= 3")
    print("4x4 positivity bound (m/4)(1-a), sharp at the singlet: ok")
