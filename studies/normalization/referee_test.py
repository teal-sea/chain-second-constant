"""Exact finite referee controls. Source and physical overall scales suppressed."""
from fractions import Fraction as F


def source(t):
    # Scalar blocks in dimensions 2,3,4, counting the common site once.
    def pair(u, v):
        return sum(d*(1+d*(t-1)/2)*i*j
                   for d, i, j in zip((2, 3, 4), u, v))
    p, q = (3, -2, 0), (2, 0, -1)
    return pair(p, p), pair(p, q), pair(q, q)


def scale(g, r, s):
    a, c, d = g
    return a*r*r, c*r*s, d*s*s


def invariant(g):
    a, c, d = g
    return c*c/(a*d)


def polynomial(t):
    return ((6*t-18)*t+10)*t-1


half = F(1, 2)
goal = F(17, 36)**2
low, high = F(22282, 100000), F(22328, 100000)
assert low < goal < high < F(1, 4)
for t in (half, F(1), F(2), F(3), *(1/x-1 for x in (low, goal, high))):
    g = a, c, d = source(t)
    assert a*d > c*c and 4*c*c-a*d == 24*(10*t-1)
    assert invariant(scale(g, -7, F(5, 3))) == invariant(g) > high
    assert (1+t)*c*c-a*d == 24*polynomial(t)
    if 1/(1+t) in (low, goal, high):
        assert invariant(g) != 1/(1+t)
assert polynomial(half) > 0 > polynomial(F(1))
assert polynomial(F(2)) < 0 < polynomial(F(3))

# Control against over-rejection. Free physical x at trace, then shear
# the second direction by minus the first to destroy diagonal equivalence.
g = source(F(1))
x = F(2, 5)
assert scale(g, F(1, 2), F(1, 2)) == tuple(F(15, 2)*z for z in (1, x, x))
a, c, d = g
assert invariant((a, c-a, d-2*c+a)) != x


def spectrum(x, vertex2):
    # e=3, h=5. Neutral inverse in Q,T coordinates via Schur complement.
    slope = (x-x*x)/9
    z = 5/slope
    w = 45/x
    for p in (F(1), F(7, 3)):
        aa, ab, bb = p/9, p*x/9, 5+p*x/9
        det = aa*bb-ab*ab
        assert bb/det == 9/p+x*x/(slope*(p+z))
        assert -ab/det == -x/(slope*(p+z))
        assert aa/det == 1/(slope*(p+z))
    return w, z, vertex2/w, vertex2/(w+1)


first = spectrum(half, 9)
second = spectrum(F(1, 4), 18)
assert first == (90, 180, F(1, 10), F(9, 91))
assert second == (180, 240, F(1, 10), F(18, 181))
assert spectrum(F(1, 4), 9)[2] != first[2]
print("PASS: band excluded, two sign changes, Gram controls and joint poles/contact")

# Tensor read factor, with spectator multiplicities canceled.
weak = (half,)*3 + (-half,)*3
hyper = (F(1, 6),)*6
charge = tuple(i+j for i, j in zip(weak, hyper))


def mean_product(u, v):
    return sum(i*j for i, j in zip(u, v))/6


assert mean_product(weak, hyper) == 0
assert mean_product(weak, weak)/mean_product(charge, charge) == F(9, 10)

# Exact field division check by multiplication, basis 1,sqrt2,sqrt3,sqrt6.
r = (F(1520, 8883), F(16000, 26649), F(-8800, 8883), F(8240, 8883))
for i, count in enumerate((79, 48, 42, 3)):
    assert (378*r[i]+336*(1 if i % 2 else 2)*r[i ^ 1])/184320 == F(count, 31104)
print("PASS: tensor kinetic rival and published dressing quotient")
