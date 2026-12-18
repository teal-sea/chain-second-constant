"""Exact controls for invariant.md. Phases in quarter turns unless specified."""
from fractions import Fraction
from itertools import product

weights = (8, 6, 6, 8)
units = (1, 1j, -1, -1j)


def actions(n):
    group = range(0, 4, 4 // n)
    edges = set(product(group, repeat=4))
    for k in (1, -1):  # linear or conjugating source coordinate
        image = {tuple((k*a - b) % 4 for a, b in zip(v, v[1:]))
                 for v in product(group, repeat=5)}
        assert image == edges
    return sorted(edges)


def rate(z, g):
    a = sum(w * units[(p+t) % 4] for w, p, t in zip(weights, z, g))
    return int(a.real)**2 + int(a.imag)**2


def check(n):
    group = actions(n)
    # Quotient common line phases. Test all fourth-root schedules here.
    schedules = [(0,) + z for z in product(range(4), repeat=3)]
    rows = {z: tuple(rate(z, g) for g in group) for z in schedules}
    for x, r in rows.items():
        assert sum(r) == 200 * len(group)
        for y, s in rows.items():
            a0, b0 = next((a, b) for a, b in zip(r, s) if a+b)
            constant = all(a*b0 == b*a0 for a, b in zip(r, s))
            equivalent = x == y or (n == 2 and y == tuple(-p % 4 for p in x))
            assert constant == equivalent
            if equivalent:
                assert a0 == b0
    flat = rows[0, 0, 0, 0]
    assert flat.count(0) == n**2
    assert (rows[0, 1, 0, 0] == rows[0, 3, 0, 0]) == (n == 2)

    # x flat, y has an extra eighth turn on edge four.
    # Rotate first three terms by inverse last action. y rate = b+c sqrt(2).
    real = radical = total_b = total_c = 0
    for g, a in zip(group, flat):
        u = sum(w * units[(t-g[3]) % 4] for w, t in zip(weights[:3], g))
        h, j = int(u.real), int(u.imag)
        b, c = h*h + j*j + 64, 8*(h+j)
        total_b += b
        total_c += c
        d = (a+b)**2 - 2*c*c
        assert d > 0
        real += Fraction(a*(a+b), d)
        radical -= Fraction(a*c, d)
    assert total_b == 200 * len(group) and total_c == 0
    assert radical != 0
    print(n, len(group), 'actions,', len(rows)**2, 'pairs, mean coefficients',
          real/len(group), radical/len(group))


for order in (2, 4):
    check(order)
