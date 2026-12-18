"""Exact schedule enumeration in the real subfield of Q(zeta_24)."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product

ZERO = (0, 0, 0, 0)
REF = (784, 0, 0, 0)
TARGET = Fraction(289, 1296)
CENTER = Fraction(22305, 100000)
LOW, HIGH = Fraction(22282, 100000), Fraction(22328, 100000)
RADIUS = abs(TARGET - CENTER)
assert LOW <= CENTER - RADIUS <= CENTER + RADIUS <= HIGH


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e + 2*b*f + 3*c*g + 6*d*h, a*f + b*e + 3*(c*h + d*g),
            a*g + c*e + 2*(b*h + d*f), a*h + d*e + b*g + c*f)


def quadratic(a, b):
    """Sign of a + b sqrt(2)."""
    if a*b >= 0:
        return (a+b > 0) - (a+b < 0)
    return (1 if a > 0 else -1) * (1 if a*a > 2*b*b else -1)


def sign(x):
    a, b, c, d = x
    s, t = quadratic(a, b), quadratic(c, d)
    if not s or not t or s == t:
        return s or t
    return s * quadratic(a*a + 2*b*b - 3*c*c - 6*d*d, 2*a*b - 6*c*d)


def compare(u, w, p):
    """Compare u/(u+w) with p for positive rates."""
    m, n = p.denominator - p.numerator, p.numerator
    return sign((m*u[0]-n*w[0], m*u[1]-n*w[1],
                 m*u[2]-n*w[2], m*u[3]-n*w[3]))


# Four times cosine at multiples of 15 degrees, through 90 degrees.
quarter = [(4,0,0,0), (0,1,0,1), (0,0,2,0), (0,2,0,0),
           (2,0,0,0), (0,-1,0,1), ZERO]
half = quarter + [tuple(-x for x in v) for v in quarter[-2::-1]]
cos4 = half + half[-2:0:-1]
weights = (8, 6, 6, 8)
orders = (8, 12, 12, 8)
terms = [(i, j, weights[i]*weights[j]//2) for i, j in combinations(range(4), 2)]


def rate(k):
    phases = [v*(24//n) for v, n in zip(k, orders)]
    r = [sum(x*x for x in weights), 0, 0, 0]
    for i, j, scale in terms:
        for index, value in enumerate(cos4[phases[i]-phases[j]]):
            r[index] += scale*value
    return tuple(r)


def polynomial_rate(k):
    """Check each rate independently in Z[X]/(X^8-X^4+1)."""
    coeff = [0]*24
    z = list(zip(weights, (3*k[0], 2*k[1], 2*k[2], 3*k[3])))
    for a, i in z:
        for b, j in z:
            coeff[(i-j) % 24] += a*b
    for i in range(23, 7, -1):
        coeff[i-4] += coeff[i]
        coeff[i-8] -= coeff[i]
    return coeff[:8]


def report(name, pairs, witness):
    hits = Counter()
    band = []
    for u, w, count in pairs:
        if compare(u, w, LOW) < 0 or compare(u, w, HIGH) > 0:
            continue
        band.append((u, w))
        hits['band'] += count
        if not compare(u, w, TARGET):
            hits['exact'] += count
            hits['exact_pairs'] += 1
        if compare(u, w, CENTER-RADIUS) >= 0 and compare(u, w, CENTER+RADIUS) <= 0:
            hits['close'] += count
            hits['close_pairs'] += 1
    unique = []
    for u, w in band:
        if all(mul(u, v) != mul(t, w) for t, v in unique):
            unique.append((u, w))
    close = [(u, w) for u, w in unique if compare(u, w, CENTER-RADIUS) >= 0
             and compare(u, w, CENTER+RADIUS) <= 0]
    print(name, 'exact', hits['exact_pairs'], hits['exact'],
          'band', len(band), hits['band'], len(unique),
          'close', hits['close_pairs'], hits['close'], len(close))
    for u, w in unique:
        print('|', u, '|', w, '|', 'yes' if (u,w) in close else 'no', '|')
    if unique:
        u, w = (close or unique)[0]
        print('example U,W', witness[u], witness[w], u, w)


def main():
    rates = Counter()
    witness = {}
    for k in product(*(range(n) for n in orders)):
        r = rate(k)
        a, b, c, d = r
        assert polynomial_rate(k) == [a, b+d, 2*c, b+d, 0, d-b, -c, -2*d]
        rates[r] += 1
        witness.setdefault(r, k)
    print('all', len(rates), rates.total(), 'zero', rates[ZERO], 'reference', rates[REF])
    del rates[ZERO]
    assert all(sign(r) > 0 for r in rates)
    print('positive', len(rates), rates.total())
    control = rate((0, 6, 6, 0))
    assert rate((0, 0, 0, 0)) == REF and control == (16, 0, 0, 0)
    assert compare(control, REF, Fraction(1, 50)) == 0
    assert compare(REF, REF, Fraction(1, 2)) == 0
    print('control 1/50 fixed', rates[control])
    report('common', ((u, u, n) for u, n in rates.items()), witness)
    report('fixed', ((u, REF, n) for u, n in rates.items()), witness)
    report('independent', ((u, w, n*m) for u, n in rates.items()
                            for w, m in rates.items()), witness)


if __name__ == '__main__':
    main()
