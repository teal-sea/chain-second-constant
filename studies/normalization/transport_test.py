"""Exact diagonal Gram checks. Unitary invariance extends quadratic tests."""
from fractions import Fraction as F
from itertools import combinations, product


def gram(x, y, b):
    return sum(i*j for i, j in zip(x, y, strict=True)) + b*sum(x)*sum(y)


def pulls(m, lift, src, dst, scale):
    basis = [tuple(int(i == j) for j in range(m)) for i in range(m)]
    return all(gram(lift(x), lift(y), dst) == scale*gram(x, y, src)
               for x, y in product(basis, repeat=2))


def double(x):
    return x + x


for b in (F(-1, 8), F(0), F(1)):
    for m, n in combinations((2, 3, 4), 2):
        def embed(x):
            return x + (0,)*(n-m)

        assert 1+n*b > 0 and pulls(m, embed, b, b, 1)
        assert not pulls(m, embed, b, b+1, 1)
        outside = (0,)*m + (1,)*(n-m)
        assert gram(embed((1,)*m), outside, b) == b*m*(n-m)
    assert pulls(2, double, b, b/2, 2)
    assert pulls(2, double, b, b, 2) == (b == 0)
    assert not pulls(2, double, b, b, 1)
    dock, hub = [1 + F(2, n) + 4*b for n in (3, 4)]
    assert dock - hub == F(1, 6)
    w, u = (1, -1, 0, 0), (2, 2, 0, 0)
    assert gram(w, u, b) == 0
    q = gram(u, u, b)/gram(w, w, b)
    assert q == 4*(1+2*b) > 2
    assert hub > q/4 and q > 4/q
    assert gram(u, (0, 0, 1, 1), b) == 8*b
    assert (q/4)/(1+q/4) > F(1, 3) > F(17, 36)**2
    assert 1/(1+q/4) == 1/(2+2*b)
    if not b:
        assert (q/(1+q), 1/(1+q), 1/(1+q/4)) == (F(4, 5), F(1, 5), F(1, 2))

assert gram((1,)*4, (1,)*4, F(-1, 4)) == 0
for n, expected in ((3, F(3, 8)), (4, F(2, 5))):
    y = (F(1, 2),)*2 + (F(-1, n),)*n
    assert 1/(1+2*gram(y, y, 0)) == expected
print("Transport checks passed")
