#!/usr/bin/env python3
"""Exact two-plane readings for unit quaternions (scalar first, axes i,j,k).

  R(q)  the literal 3x3 matrix of the rotation x -> q x qbar, rows as tuples
  R^T   literally tuple(zip(*R)); no viewing axis is relabelled
  a     = imag(v conj(u)),  b = imag(conj(u) v)
  t     = 2[(u.q)^2 + (v.q)^2] - 1

and the tested identity is t = a.R b = b.R^T a. The other reading a.R^T b is
computed separately, not assumed equal to -t. All arithmetic is exact.
"""
from fractions import Fraction as Fr
from itertools import product

if not __debug__:
    raise SystemExit("Run without -O: assertions are required.")

Z = Fr(0)
ONE = Fr(1)


def qm(p, q):
    w1, x1, y1, z1 = p
    w2, x2, y2, z2 = q
    return (w1 * w2 - x1 * x2 - y1 * y2 - z1 * z2,
            w1 * x2 + x1 * w2 + y1 * z2 - z1 * y2,
            w1 * y2 - x1 * z2 + y1 * w2 + z1 * x2,
            w1 * z2 + x1 * y2 - y1 * x2 + z1 * w2)


def cj(p):
    return (p[0], -p[1], -p[2], -p[3])


def dot4(p, q):
    return sum(x * y for x, y in zip(p, q))


def imag(p):
    return (p[1], p[2], p[3])


def Rmat(q):
    """Literal 3x3 rotation matrix of x -> q x qbar, as a tuple of row tuples."""
    w, x, y, z = q
    return ((ONE - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)),
            (2 * (x * y + w * z), ONE - 2 * (x * x + z * z), 2 * (y * z - w * x)),
            (2 * (x * z - w * y), 2 * (y * z + w * x), ONE - 2 * (x * x + y * y)))


def tr(M):
    """Literal transpose of a 3x3 matrix of rows. Nothing but zip."""
    return tuple(zip(*M))


def mv(M, v):
    return tuple(sum(M[i][j] * v[j] for j in range(3)) for i in range(3))


def dt(a, b):
    return sum(p * q for p, q in zip(a, b))


def det3(M):
    (a, b, c), (d, e, f), (g, h, i) = M
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def tval(q, u, v):
    return 2 * (dot4(u, q) ** 2 + dot4(v, q) ** 2) - ONE


def ab(u, v):
    return imag(qm(v, cj(u))), imag(qm(cj(u), v))


def unit(q):
    assert dot4(q, q) == ONE, ("not a unit quaternion", q)


def fs(x):
    return f"{x.numerator}/{x.denominator}"


# ---------------------------------------------------------------- fixtures
q0 = (Fr(1, 2),) * 4
u0 = (Fr(3, 5), Z, -Fr(4, 5), Z)      # scalar part 3/5, imaginary (0,-4/5,0)
v0 = (Z, ONE, Z, Z)                   # imaginary unit 1

q1 = (ONE, Z, Z, Z)                   # identity rotation
qi = (Z, ONE, Z, Z)                   # half turn about i
e1 = (ONE, Z, Z)
e2 = (Z, ONE, Z)
e3 = (Z, Z, ONE)
I3 = ((ONE, Z, Z), (Z, ONE, Z), (Z, Z, ONE))

PLANES = (("pinned", u0, v0),
          ("previous", (Z, Fr(3, 5), Z, -Fr(4, 5)), (ONE, Z, Z, Z)))

Q = [(ONE, Z, Z, Z), (Z, ONE, Z, Z), (Z, Z, ONE, Z), (Z, Z, Z, ONE),
     (Fr(1, 2),) * 4, (Fr(1, 2), -Fr(1, 2), Fr(1, 2), -Fr(1, 2)),
     (Fr(1, 3), Fr(2, 3), Fr(2, 3), Z), (Fr(2, 7), Fr(3, 7), Fr(6, 7), Z),
     (Z, Fr(3, 5), Z, Fr(4, 5)), (Fr(1, 2), Fr(1, 2), -Fr(1, 2), -Fr(1, 2))]


# ------------------------------------------------- pinned tilted case
a0, b0 = ab(u0, v0)
r0 = Rmat(q0)
unit(q0)
t0 = tval(q0, u0, v0)
assert t0 == Fr(-12, 25), t0
assert dt(a0, mv(r0, b0)) == Fr(-12, 25)
assert dt(b0, mv(tr(r0), a0)) == Fr(-12, 25)
assert dt(a0, mv(tr(r0), b0)) == Fr(12, 25)

# ------------------------------------------- identity equals its transpose
assert Rmat(q1) == I3
assert tr(Rmat(q1)) == Rmat(q1) == I3
assert r0 != tr(r0)                     # this particular rotation is not symmetric

# The previously failed fixture: both readings at q = 1 must be +1, not -1.
uP, vP = PLANES[1][1], PLANES[1][2]
assert dot4(uP, vP) == Z and dot4(uP, uP) == ONE and dot4(vP, vP) == ONE
aP, bP = ab(uP, vP)
tP = tval(q1, uP, vP)
assert tP == ONE
assert dt(aP, mv(Rmat(q1), bP)) == ONE     # a.R b
assert dt(aP, mv(tr(Rmat(q1)), bP)) == ONE  # a.R^T b
assert dt(aP, mv(tr(Rmat(q1)), bP)) != -ONE  # the old blanket "-t" claim is false

# ------------------------------------------- sweep: every q, both planes
minus_t = 0
for name, u, v in PLANES:
    assert dot4(u, u) == ONE and dot4(v, v) == ONE and dot4(u, v) == Z, name
    a, b = ab(u, v)
    seen = set()
    for q in Q:
        unit(q)
        t = tval(q, u, v)
        r = Rmat(q)
        rt = tr(r)
        # literal matrix is the quaternion rotation, checked on the frame
        for e in (e1, e2, e3):
            assert mv(r, e) == imag(qm(qm(q, (Z,) + e), cj(q))), (name, q, e)
        assert dt(r[0], r[1]) == Z and dt(r[0], r[2]) == Z and dt(r[1], r[2]) == Z
        assert dt(r[0], r[0]) == ONE and dt(r[1], r[1]) == ONE and dt(r[2], r[2]) == ONE
        assert det3(r) == ONE, (name, q, det3(r))
        assert Rmat(tuple(-c for c in q)) == r
        assert dt(a, mv(r, b)) == t, (name, q, dt(a, mv(r, b)), t)
        assert dt(b, mv(rt, a)) == t, (name, q, dt(b, mv(rt, a)), t)
        if dt(a, mv(rt, b)) == -t:
            minus_t += 1
        seen.add(t)
    assert len(seen) >= 3, (name, seen)
assert minus_t < 2 * len(Q), "a.R^T b is not identically -t"

# ------------------------------------------- plane swap is not axis swap
a2, b2 = ab(v0, u0)                      # swap the plane basis, recompute a,b
assert tval(q0, v0, u0) == t0
assert dt(a2, mv(r0, b2)) == Fr(-12, 25)
assert a2 == tuple(-c for c in a0) and b2 == tuple(-c for c in b0)
# Swapping the viewing axes in the bilinear form is a different operation and
# lands on the other reading, +12/25, not on t.
assert dt(b0, mv(r0, a0)) == Fr(12, 25) != t0
assert dt(b0, mv(r0, a0)) == dt(a0, mv(tr(r0), b0))

# ------------------------------------------- q = 1 versus q = i on i, j
assert mv(Rmat(q1), e1) == e1 and mv(Rmat(q1), e2) == e2 and mv(Rmat(q1), e3) == e3
assert mv(Rmat(qi), e1) == e1
assert mv(Rmat(qi), e2) == (Z, -ONE, Z)
assert mv(Rmat(qi), e3) == (Z, Z, -ONE)
assert det3(Rmat(qi)) == ONE
assert Rmat(qi) == ((ONE, Z, Z), (Z, -ONE, Z), (Z, Z, -ONE))
assert Rmat(qi) != Rmat(q1) and tr(Rmat(qi)) == Rmat(qi)
mirror = ((ONE, Z, Z), (Z, ONE, Z), (Z, Z, -ONE))
assert det3(mirror) == -ONE and Rmat(qi) != mirror
assert tr(mirror) == mirror and all(mv(mirror, mv(mirror, e)) == e for e in I3)
assert len(set(Q)) == 10 and len(PLANES) == 2
assert minus_t == 3
print("mirror determinant = -1; identity and half-turn determinants = +1")

print(f"pinned t = {fs(t0)}; a.R b = {fs(dt(a0, mv(r0, b0)))};"
      f" b.R^T a = {fs(dt(b0, mv(tr(r0), a0)))}")
print(f"pinned a.R^T b = {fs(dt(a0, mv(tr(r0), b0)))} (= -t here, not in general;"
      f" -t for {minus_t} of {2 * len(Q)} q/plane pairs)")
print(f"previous fixture at q=1: t = {fs(tP)}, a.R b = {fs(dt(aP, mv(Rmat(q1), bP)))},"
      f" a.R^T b = {fs(dt(aP, mv(tr(Rmat(q1)), bP)))}")
print(f"plane swap keeps t = {fs(dt(a2, mv(r0, b2)))};"
      f" axis swap gives {fs(dt(b0, mv(r0, a0)))}")
print("q=1 identity on i,j; q=i fixes i, flips j,k, det=+1, not a reflection")
print(f"R(-q)=R(q), det R=+1, t=b.R^T a=a.R b on {len(Q)} q x {len(PLANES)} planes")
signed_q = {tuple(x * y for x, y in zip(q0, sg)) for sg in product((1, -1), repeat=4)}
frames = {Rmat(q) for q in signed_q}
assert len(signed_q) == 16 and len(frames) == 8
assert {det3(r) for r in frames} == {ONE}
assert {tuple(r[k][k] for k in range(3)) for r in frames} == {(Z, Z, Z)}
assert all(sum(r[i][j] for r in frames) == 0
           for i in range(3) for j in range(3) if i != j)
print("16 signed quaternions, 8 distinct proper frames, 1 common diagonal")
print("ALL EXACT CHECKS PASS")
