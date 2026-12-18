"""Small exact certificates. Run with python -I -B norm_test.py."""
from fractions import Fraction as Q
from math import gcd


# Coordinates indexed by the bits for sqrt(2), sqrt(3), i.
def term(c, mask=0):
    return tuple(Q(c if j == mask else 0) for j in range(8))


def add(*xs):
    return tuple(map(sum, zip(*xs)))


def mul(x, y):
    out = [Q(0)] * 8
    for j, a in enumerate(x):
        for k, b in enumerate(y):
            common = j & k
            out[j ^ k] += a*b*(2 if common & 1 else 1)*(3 if common & 2 else 1)*(
                -1 if common & 4 else 1)
    return tuple(out)


def norm(x):
    return mul(x, x[:4] + tuple(-v for v in x[4:]))


def squares(xs):
    return sum(x*x for x in xs)


share = Q(17, 36)**2
ratio = share/(1-share)
assert ratio == Q(289, 1007) and 19*53 == 1007
assert gcd(289, 1007) == 1
# Exact scalar factors for all successful quartic fields.
gauss = add(term(2), term(7, 4))
a = add(term(1), term(3, 5))
b = add(term(4), term(1, 6))
pairs = {
    'K8': (a, gauss),
    'K12': (b, gauss),
    'sqrt3,sqrt-2': (a, add(term(1, 2), term(5, 5))),
    'sqrt2,sqrt-3': (b, add(term(5, 1), term(1, 6))),
}
for name, (x, y) in pairs.items():
    w = mul(x, y)
    assert norm(x) == term(19) and norm(y) == term(53)
    assert norm(w) == term(1007)
    assert norm(mul(term(Q(17, 1007)), w)) == term(ratio)
    assert add(norm(term(17)), norm(w)) == term(36**2)
    print(name, 'factor norms 19, 53, ratio', ratio)

# Local obstruction in Q(sqrt(d),sqrt(-e)) at a split real prime.
def blocked(d, e, p):
    squares_mod = {j*j % p for j in range(p)}
    return d % p in squares_mod and -e % p not in squares_mod


for d, e, p in [(1, 1, 19), (1, 2, 53), (1, 3, 53), (1, 6, 19),
                (6, 1, 19), (6, 2, 53)]:
    assert blocked(d, e, p) and 1007 % p == 0 and 1007 % (p*p)
assert blocked(2, 1, 23) and blocked(3, 1, 23)
assert norm(gauss) == term(53) and not blocked(1, 1, 53)
print('local controls: Gaussian 53 passes, K24 norm 23 impossible')

assert squares([31, 6, 3, 1]) == 1007
assert Q(squares([17, 17]), squares([42, 15, 5])) == ratio
assert all((j*j+k*k+l*l) % 8 != 7
           for j in range(8) for k in range(8) for l in range(8))
print('rational vectors: 1 vs 4 and 2 vs 3 pass')

# Normalized trace via the constant coordinate of each power of zeta24.
z = add(term(Q(1, 4), 3), term(Q(1, 4), 1),
        term(Q(1, 4), 7), term(Q(-1, 4), 5))
assert norm(z) == term(1)
powers = [term(1)]
for _ in range(24):
    powers.append(mul(powers[-1], z))
assert powers[24] == term(1) and term(1) not in powers[1:24]
assert {2*x[0] for x in powers} == {-2, -1, 0, 1, 2}
assert powers[6] == term(1, 4)
# Expand both clock products as phase copies, including multiplicities.
for name, step, first in [('K8', 3, [0]+[3, 9]*3),
                          ('K12', 2, [0]*4+[8, 4])]:
    indices = [(j+k) % 24 for j in first for k in [0]*2+[6]*7]
    assert all(j % step == 0 for j in indices)
    assert add(*(powers[j] for j in indices)) == mul(*pairs[name])
    print(name, 'phase expansion verified, copies:', len(indices))
assert (8+6+6+8)**2 < 1007
assert all(gcd(n, 1007) == 1 for n in (28, 36, 67, 201, 319, 2, 3, 5))
print('phase trace and fixed-clock denominator checks pass')

clock, centre = (1, -1, 0, 0), (2, 2, 0, 0)
assert sum(x*y for x, y in zip(clock, centre)) == 0
assert (squares(clock), squares(centre)) == (2, 8)
weights = (1, 1, 1, 4, 6, 3)
assert [1+k*k for k in weights] == [2, 2, 2, 17, 37, 10]
assert [1+k for k in weights] == [2, 2, 2, 5, 7, 4]
assert all(Q(r, 1+r) != share for k in weights for r in (k, k*k))
assert Q(28**2, 28**2+28**2) == Q(1, 2)
assert 79+48*2+42*3+3*6 == 319 < 1296
assert all(n % share.denominator for n in (319, 638))
leg = mul(term(8), add(term(Q(7, 2400)), term(Q(7, 2700), 1)))
closure = mul(term(2), norm(leg))
assert closure == add(term(Q(10241, 3645000)), term(Q(98, 50625), 1))
assert closure[1] != 0
print('source: count share 1/2, 0/12 target hits, washed closure reproduced')
