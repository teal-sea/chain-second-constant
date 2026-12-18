#!/usr/bin/env python
"""Exact stdlib check of a constructive internal-phase model on moving
rank-two qutrit supports.

Status of the model: a NEW postulate of this hunt. Nothing here claims that
matched support, or any earlier two-path result, forces such a change. The
check tests internal exactness of the claimed return maps only.

Model. Hilbert space C^3 with base E = span(e0, e1) and spare e2. A "triangle"
labelled a in {0,1} visits the rank-two normal planes (orthogonal complements)
of the two moving lines

    x = e_a + e2,        y = e_a + s*i*e2,        s = +1 or -1,

and returns to E. The return map is

    T = P_E . Q_y . Q_x . P_E,        Q_v = rank-two projector normal to span{v}.

No edge phase is assigned by hand. Every phase and every attenuation printed
below is an output of these projector products. No force coefficient is chosen;
the only numbers entering are 1/2 from normalising a line.

Conventions. <u,w> = sum_j conj(u_j) w_j (antilinear in the first slot), so a
line projector has entries P_jk = v_j conj(v_k). All arithmetic is exact
Gaussian rational with dyadic denominator. The sign of the imaginary part is
pinned by this convention; the conjugate convention is tested explicitly.

Run:  python -I -B support_check.py

"""
from fractions import Fraction as Fr


# ---------------------------------------------------------------- exact scalars
def C(re, im=0):
    return (Fr(re), Fr(im))


Z0 = C(0)
O1 = C(1)
IU = C(0, 1)


def cadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def csub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def cmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def cconj(a):
    return (a[0], -a[1])


def cabs2(a):
    return a[0] * a[0] + a[1] * a[1]


def cinv(a):
    d = cabs2(a)
    if d == 0:
        raise ZeroDivisionError("inverse of zero")
    return (a[0] / d, -a[1] / d)


def cdiv(a, b):
    return cmul(a, cinv(b))


def csum(xs):
    t = Z0
    for x in xs:
        t = cadd(t, x)
    return t


def rsum(xs):
    """Sum of real Fractions."""
    t = Fr(0)
    for x in xs:
        t += x
    return t


def sreal(q, A):
    """Multiply each entry by the real Fraction q."""
    return [[(x[0] * q, x[1] * q) for x in row] for row in A]


def fmt(z):
    re, im = z

    def f(r):
        if r.denominator == 1:
            return str(r.numerator)
        return "%d/%d" % (r.numerator, r.denominator)

    if im == 0:
        return f(re)
    if re == 0:
        return f(im) + "i"
    return "(" + f(re) + ("" if im < 0 else "+") + f(im) + "i)"


# ------------------------------------------------------------------ exact linalg
def eye(n):
    return [[O1 if i == j else Z0 for j in range(n)] for i in range(n)]


def mmul(A, B):
    k = len(B)
    m = len(B[0])
    return [[csum([cmul(A[i][t], B[t][j]) for t in range(k)]) for j in range(m)]
            for i in range(len(A))]


def mconj(A):
    return [[cconj(x) for x in row] for row in A]


def meq(A, B):
    if len(A) != len(B):
        return False
    for i in range(len(A)):
        if len(A[i]) != len(B[i]):
            return False
        for j in range(len(A[i])):
            if A[i][j] != B[i][j]:
                return False
    return True


def mv(A, v):
    return [csum([cmul(A[i][j], v[j]) for j in range(len(v))])
            for i in range(len(A))]


def blk(M):
    return [[M[i][j] for j in range(2)] for i in range(2)]


def det2(A):
    return csub(cmul(A[0][0], A[1][1]), cmul(A[0][1], A[1][0]))


def diag2(z0, z1):
    return [[z0, Z0], [Z0, z1]]


def line_proj(v):
    """Rank-one projector onto span{v}: entries v_j conj(v_k) / |v|^2."""
    n2 = rsum([cabs2(x) for x in v])
    return sreal(Fr(1) / n2,
                 [[cmul(v[i], cconj(v[j])) for j in range(len(v))]
                  for i in range(len(v))])


def normal_proj(v):
    """Rank-two projector normal to span{v}, built from an EXPLICIT
    orthonormal complement basis by exact Gram-Schmidt, independent of the
    shortcut I - P."""
    us = []
    for j in range(3):
        e = [Z0, Z0, Z0]
        e[j] = O1
        for w in [v] + us:
            n2 = rsum([cabs2(x) for x in w])
            ip = csum([cmul(cconj(w[i]), e[i]) for i in range(3)])
            inv = Fr(1) / n2
            coef = (ip[0] * inv, ip[1] * inv)
            e = [csub(e[i], cmul(coef, w[i])) for i in range(3)]
        if rsum([cabs2(x) for x in e]) != 0:
            us.append(e)
        if len(us) == 2:
            break
    assert len(us) == 2, "complement basis not found"
    Q = [[Z0, Z0, Z0], [Z0, Z0, Z0], [Z0, Z0, Z0]]
    for w in us:
        n2 = rsum([cabs2(x) for x in w])
        Pw = sreal(Fr(1) / n2,
                   [[cmul(w[i], cconj(w[j])) for j in range(3)]
                    for i in range(3)])
        Q = [[cadd(Q[i][j], Pw[i][j]) for j in range(3)] for i in range(3)]
    return Q


# ---------------------------------------------------------------- the construction
PE = [[O1 if (i == j and i < 2) else Z0 for j in range(3)] for i in range(3)]
I3 = eye(3)


def lines(a, s):
    x = [Z0, Z0, Z0]
    y = [Z0, Z0, Z0]
    x[a] = O1
    x[2] = O1
    y[a] = O1
    y[2] = C(0, s)
    return x, y


def tri(a, s, U=None, swap=False, conj_slot=True):
    """Return map of one triangle. swap=True visits x before y (orientation
    reversal). conj_slot=False conjugates every line projector, which is the
    other antilinear-slot convention."""
    x, y = lines(a, s)
    if U is not None:
        x = mv(U, x)
        y = mv(U, y)
    Qx = normal_proj(x)
    Qy = normal_proj(y)
    if not conj_slot:
        Qx = mconj(Qx)
        Qy = mconj(Qy)
    left, right = (Qx, Qy) if swap else (Qy, Qx)
    return mmul(PE, mmul(left, mmul(right, PE)))


def loop(signs, U=None, swap=False, rev_order=False, conj_slot=True):
    """Four triangles: two on a=0 then two on a=1."""
    ops = [
        tri(0, signs[0][0], U, swap, conj_slot),
        tri(0, signs[0][1], U, swap, conj_slot),
        tri(1, signs[1][0], U, swap, conj_slot),
        tri(1, signs[1][1], U, swap, conj_slot),
    ]
    if rev_order:
        ops = ops[::-1]
    M = I3
    for T in ops:
        M = mmul(T, M)
    return M


def main():
    # ---- 0. the two projector routes agree -------------------------------
    for a, s in ((0, 1), (0, -1), (1, 1), (1, -1)):
        x, y = lines(a, s)
        for v in (x, y):
            lhs = [[cadd(normal_proj(v)[i][j], line_proj(v)[i][j]) for j in range(3)]
                   for i in range(3)]
            assert meq(lhs, I3), "normal + line projector != identity"
    print("projectors: rank-two normal Q_v and rank-one P_v built from disjoint")
    print("routes satisfy Q_v + P_v = I exactly for all four moving lines")

    # ---- 1. one triangle: exact return map, Re determinant ---------------
    print()
    print("one triangle, a=0, s=+1")
    T1 = tri(0, +1)
    b1 = blk(T1)
    assert meq(b1, diag2((Fr(1, 4), Fr(-1, 4)), O1)), "single-triangle map wrong"
    d1 = det2(b1)
    assert d1 == (Fr(1, 4), Fr(-1, 4)), "single-triangle det wrong"
    print("  T on E                     : diag((1-i)/4, 1)  [off-diagonals exactly 0]")
    print("  det on E, Re and Im        : %s , %s"
          % (fmt((d1[0], Fr(0))), fmt((Fr(0), d1[1]))))
    print("  |entries|^2                : 1/8 for the moved axis, 1 for the other")
    # other antilinear-slot convention
    T1c = tri(0, +1, conj_slot=False)
    assert meq(blk(T1c), mconj(b1)), "conjugate convention is not the conjugate"
    d1c = det2(blk(T1c))
    print("  slot-conjugate convention  : map = conjugate, Im det -> %s"
          % fmt((Fr(0), d1c[1])))
    print("  so the SIGN of the internal phase is fixed by P_jk = v_j conj(v_k),")
    print("  while Re det stays 1/4 under both conventions")

    # ---- 2. three-case table -------------------------------------------
    cases = [
        ("I        ", ((+1, -1), (+1, -1)), diag2(O1, O1)),
        ("iI       ", ((-1, -1), (-1, -1)), diag2(IU, IU)),
        ("diag(i,-i)", ((-1, -1), (+1, +1)), diag2(IU, C(0, -1))),
    ]
    print()
    print("four triangles, two on a=0 then two on a=1 (T = 1/8 * U exactly)")
    print("case        signs a=0  signs a=1   8*T on E       det         |T_jj|^2  loss")
    printed = []
    for name, signs, U in cases:
        M = loop(signs)
        bm = blk(M)
        assert meq(bm, sreal(Fr(1, 8), U)), "case %s: return map wrong" % name
        # cross-block check: block diagonal so 3x3 product == 2x2 product
        acc = eye(2)
        for a in (0, 1):
            for s in signs[a]:
                acc = mmul(blk(tri(a, s)), acc)
        assert meq(bm, acc), "case %s: block product mismatch" % name
        det = det2(bm)
        for i in range(2):
            assert cabs2(bm[i][i]) == Fr(1, 64), "case %s: attenuation not 1/64" % name
        row = "%-11s (%+d,%+d)  (%+d,%+d)   %-14s %-11s 1/64     63/64" % (
            name, signs[0][0], signs[0][1], signs[1][0], signs[1][1],
            fmt(sreal(Fr(8), bm)[0][0]) + "," + fmt(sreal(Fr(8), bm)[1][1]),
            fmt(det))
        print(row)
        printed.append((name, signs, bm, det))

    print()
    print("attenuation is the SAME real 1/8 in all three cases (|det| = 1/64,")
    print("survival probability 1/64, loss 63/64); it is measured, not chosen")
    print("determinants: I -> 1/64, iI -> -1/64, diag(i,-i) -> 1/64")
    print("so Re det alone separates the iI case (det U = -1) from the other two")

    # ---- 3. reversal --------------------------------------------------
    print()
    print("reversal (reverse the four-triangle order and the two lines in each):")
    for name, signs, bm, det in printed:
        Mr = loop(signs, swap=True, rev_order=True)
        assert meq(blk(Mr), mconj(bm)), "reversal is not conjugation for %s" % name
        fixed = meq(mconj(bm), bm)
        print("  %-11s T_rev = conjugate(T) : %s" % (name, "T (fixed)" if fixed else "not fixed"))
    print("  only the real case I is reversal invariant; the imaginary cases flip")

    # ---- 4. conjugation sign tracking ---------------------------------
    print()
    print("flip every s (s -> -s on all four triangles) conjugates the map:")
    for name, signs, bm, det in printed:
        flipped = tuple(tuple(-s for s in pair) for pair in signs)
        assert meq(blk(loop(flipped)), mconj(bm)), "sign flip is not conjugation"
        print("  %-11s conjugate(T) matched exactly" % name)

    # ---- 5. spare-axis phase gauge ------------------------------------
    print()
    print("spare-axis phase gauge e2 -> omega e2 (omega = 1, i, -1, -i):")
    signsB = cases[1][1]
    ref = blk(loop(signsB))
    for w in (O1, IU, C(-1, 0), C(0, -1)):
        Uw = [[O1, Z0, Z0], [Z0, O1, Z0], [Z0, Z0, w]]
        assert meq(blk(loop(signsB, U=Uw)), ref), "phase gauge changed the map"
        print("  omega = %-4s return map on E unchanged exactly" % fmt(w))

    # ---- 6. frame control --------------------------------------------
    print()
    print("frame control: exact rational orthogonal R = (1/5)[[3,-4],[4,3]] on E")
    R5 = [[Fr(3), Fr(-4)], [Fr(4), Fr(3)]]
    R = [[x / 5 for x in row] for row in R5]
    Rz = [[(R[i][j], Fr(0)) for j in range(2)] for i in range(2)]
    Rt = [[Rz[j][i] for j in range(2)] for i in range(2)]
    U = [[Rz[0][0], Rz[0][1], Z0], [Rz[1][0], Rz[1][1], Z0], [Z0, Z0, O1]]
    signsC = cases[2][1]
    bC = blk(loop(signsC))
    bCr = blk(loop(signsC, U=U))
    expect = mmul(mmul(Rz, bC), Rt)
    assert meq(bCr, expect), "frame control failed covariance"
    target = sreal(Fr(1, 8), diag2(IU, C(0, -1)))
    tr = cadd(expect[0][0], expect[1][1])
    dt = det2(expect)
    print("  T' = R T R^T exactly; for the diag(i,-i) case:")
    q = [[cdiv(z, IU) for z in row] for row in sreal(Fr(8), expect)]
    print("    (8/i) * T' = [[%s, %s], [%s, %s]]"
          % (fmt(q[0][0]), fmt(q[0][1]), fmt(q[1][0]), fmt(q[1][1])))
    assert all(z[1] == 0 for row in q for z in row), "frame map not a real multiple of i"
    assert q[0][0] == (-Fr(7, 25), Fr(0)) and q[1][1] == (Fr(7, 25), Fr(0))
    assert q[0][1] == (Fr(24, 25), Fr(0)) and q[1][0] == (Fr(24, 25), Fr(0))
    print("  trace = %s, det = %s (both invariant under the frame change)"
          % (fmt(tr), fmt(dt)))
    assert tr == Z0 and dt == (Fr(1, 64), Fr(0)), "trace/det not invariant"

    print()
    print("ALL CHECKS PASS")


if __name__ == "__main__":
    main()
