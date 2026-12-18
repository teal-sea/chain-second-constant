"""Exact diagonal operators, independent of checkout data."""
from fractions import Fraction as F
from math import gcd


def gram(a, b, t=1):
    return sum(x*y for x, y in zip(a, b, strict=True)) + (
        (t-1)*F(sum(a)*sum(b), len(a)))


def rates(w, u, t=1):
    if gram(w, u, t):
        raise ValueError("nonorthogonal")
    r = gram(u, u, t)/gram(w, w, t)
    return r, r/(1+r)


def generators(n):
    d = gcd(2, n)
    return (1, -1)+(0,)*n, (n//d,)*2+(-2//d,)*n


def tensor(v):
    return tuple(a+b for a in v[:2] for b in v[2:])


W, U = generators(4)
w, u = (v[:2]+(0, 0) for v in (W, U))
assert sum(U) == 0 and rates(W, U) == (6, F(6, 7))
assert rates(tensor(W), tensor(U)) == (1, F(1, 2))
assert rates(w, u) == (4, F(4, 5))
assert rates(w, u, 3) == (8, F(8, 9))
assert rates(w, u, 5) == (12, F(12, 13))
assert rates(w, u, F(1, 2))[0] == 3
for n in (3, 4):
    clock, center = generators(n)
    T = tuple(F(a, 2) for a in clock)
    Y = tuple(F(b, center[0]*2) for b in center)
    Q = tuple(a+b for a, b in zip(T, Y))
    ratio, share = rates(Y, T)  # inverse kinetic coefficients
    assert ratio == F(n, n+2)
    assert share == gram(T, T)/gram(Q, Q) == F(n, 2*n+2)
for r in (F(8), F(12)):
    g2, gp2 = (1+r)/r, 1+r
    assert gp2/g2 == r and 1/g2 + 1/gp2 == 1

try:
    rates(w, tuple(a+b for a, b in zip(u, w)))
except ValueError:
    print("PASS traces, extensions, gauge ratios, fixed charge, rejected U+W")
else:
    raise AssertionError("accepted contaminated centre")
