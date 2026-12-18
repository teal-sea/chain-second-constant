"""Exact finite checks in units e² = h = 1. No source imports."""
from fractions import Fraction as F
from itertools import product

half = F(1, 2)
T, Y, Q = (half, -half), (half, half), (1, 0)
I = lambda n: (1,) * n
zero = lambda n: (0,) * n
dock = ((3, 3), (-2,) * 3, zero(4))
hub = ((2, 2), zero(3), (-1,) * 4)


def gap(v):  # coefficient in the bracket with E12
    return v[0] - v[1]


def gram(v, w, b):
    assert len(v) == len(w)
    return sum(i*j for i, j in zip(v, w)) + b*sum(v)*sum(w)


def check(b, expected):
    a = 1 / gram(Q, Q, b)
    assert a > 0 and all(gram(I(n), I(n), b) > 0 for n in (2, 3, 4))
    # Complex bilinear extension on matrix units, including off-diagonals.
    def unit(n, i, j, k, l):
        A = [int(p == i and q == j) for p,q in product(range(n), repeat=2)]
        Bt = [int(p == l and q == k) for p,q in product(range(n), repeat=2)]
        return a*(sum(r*s for r,s in zip(A,Bt)) +
                  b*sum(A[::n+1])*sum(Bt[::n+1]))

    for m, n in ((2, 3), (2, 4), (3, 4)):
        for i, j, k, l in product(range(m), repeat=4):
            assert unit(m,i,j,k,l) == unit(n,i,j,k,l) == unit(n,j,i,l,k)
        assert gram(I(m), I(m), b) != gram(I(m)+zero(n-m), I(m)+zero(n-m), b+1)

    x, y = (a*gram(v, v, b) for v in (T, Y))
    assert x == unit(2,0,1,1,0)/2 and gram(T, Y, b) == 0
    assert x+y == a*gram(Q, Q, b) == 1 and 0 < x < F(2, 3)
    # Photon residue from adjugate of H + p² K at zero.
    H = ((1, -1), (-1, 1))
    (p,q), (r,s) = H
    assert all(sum(row) == 0 and row[0] != row[1] for row in H)
    adj = ((s, -q), (-r, p))
    assert all(c/(s*x+p*y) == 1 for row in adj for c in row)
    assert x+2*y != 1
    w, z = 1/x, 1/(x*y)
    def det(t):
        return (p-t*x)*(s-t*y)-q*r
    assert det(0) == det(z) == 0 and det(w) != 0
    assert (half/x)/w == half and (half/x)/z != half
    assert (x, w, z, w/z) == expected

    def blocks(v, w):
        return sum(gram(r, s, b) for r, s in zip(v, w))

    d, c, f = blocks(dock, dock), blocks(dock, hub), blocks(hub, hub)
    assert (d, c, f) == (30+72*b, 12+24*b, 12+32*b)
    assert (c, f) != (x*d, x*d)
    assert (d/36-f/16)/gram(T, T, b) == F(1, 6)
    if not b:
        assert (1/(1+a*d/(36*x)), 1/(1+a*f/(16*x))) == (F(3,8), F(2,5))


assert tuple(t+y for t,y in zip(T,Y)) == Q
assert gap(Q) == gap(T) == 1 and gap(dock[0]) == gap(hub[0]) == 0
for u, v in ((1,0), (0,1), (2,-3), (2,-1)):
    near = 3*u+2*v
    vacuum = 2*(u*dock[2][0]+v*hub[2][0])
    assert (vacuum == 0) == (v == 0)
    assert ((u+v)-u)**2 == F(vacuum**2, 4)
    assert near or vacuum
    assert (near-2*u == 0) == ((u,v) == (2,-1))
assert gram(I(4), I(4), -F(1,4)) == 0
check(F(0), (half, 2, 4, half))
check(F(1), (F(1,4), 4, F(16,3), F(3,4)))

# Diagnostic inversion only.
target = F(17,36)**2
b_star = half/target - 1
assert b_star == F(359,289)
assert gram(Y,Y,b_star)/gram(T,T,b_star) == F(1007,289)
assert gram(T,T,b_star)/gram(Q,Q,b_star) == target
print("Joint checks passed. Diagnostic b =", b_star)
