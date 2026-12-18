"""Exact shared-sign check. Run with assertions enabled."""
from collections import defaultdict
from itertools import combinations, product
from math import isqrt

# Phase indices in turns of 1/24. Entries are 4*cos(k*pi/12)
# in the basis 1, sqrt(2), sqrt(3), sqrt(6), up to a quarter turn.
ZERO = (0, 0, 0, 0)
COS = ((4, 0, 0, 0), (0, 1, 0, 1), (0, 0, 2, 0),
       (0, 2, 0, 0), (2, 0, 0, 0), (0, -1, 0, 1), ZERO)
WEIGHTS = (8, 6, 6, 8)
MASKS = [(0,) + tail for tail in product((0, 12), repeat=3)]


def rate(z):
    r = [200, 0, 0, 0]
    for i, j in combinations(range(4), 2):
        k = abs(z[i] - z[j])
        k = min(k, 24 - k)
        factor = WEIGHTS[i] * WEIGHTS[j] // 2
        if k > 6:
            k, factor = 12 - k, -factor
        for t, c in enumerate(COS[k]):
            r[t] += factor * c
    return tuple(r)


scale = 10**20
roots = [isqrt(n * scale**2) for n in (1, 2, 3, 6)]


def sign(v):
    if v == ZERO:
        return 0
    s = sum(x*y for x, y in zip(v, roots))
    # Each scaled radical has floor error below one. Fail on ambiguity.
    if abs(s) <= sum(map(abs, v[1:])):
        raise ArithmeticError(v)
    return 1 if s > 0 else -1


def in_band(u, w):
    if u == ZERO or w == ZERO:
        return False
    def compare(p):
        return sign(tuple((100000-p)*x - p*y for x, y in zip(u, w)))
    return compare(22282) >= 0 and compare(22328) <= 0


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    groups = defaultdict(list)
    rates = {}
    for z in product(*(range(0, 24, step) for step in (3, 2, 2, 3))):
        rates[z] = r = rate(z)
        groups[r].append(z)
    assert len(rates) == 9216 and len(groups.pop(ZERO)) == 96
    assert len(groups) == 310 and all(sign(r) == 1 for r in groups)

    def orbit(z):
        return [rates[tuple((k+d) % 24 for k, d in zip(z, mask))]
                for mask in MASKS]

    def retained(x, y):
        return [(u, w) for u, w in zip(orbit(x), orbit(y))
                if u != ZERO and w != ZERO]

    flat = (0, 0, 0, 0)
    tilted = (0, 0, 0, 3)
    assert rates[flat] == (784, 0, 0, 0)
    assert not in_band(ZERO, ZERO)
    assert not in_band(ZERO, rates[flat])
    assert not in_band(rates[flat], ZERO)
    assert len(retained(tilted, tilted)) == 8
    for y, count in [(flat, 6), (tilted, 6), ((0, 0, 0, 12), 4),
                     ((0, 0, 12, 12), 4)]:
        rows = retained(flat, y)
        assert len(rows) == count
        signs = {sign(tuple(a-b for a, b in zip(u, w))) for u, w in rows}
        assert signs == {0} if y == flat else {-1, 1} <= signs
    for p in (22281, 22282, 22328, 22329):
        assert in_band((p, 0, 0, 0), (100000-p, 0, 0, 0)) == (22282 <= p <= 22328)

    hits = [(u, w) for u, w in product(groups, repeat=2) if in_band(u, w)]
    assert len(hits) == 35
    escaped = 0
    for u, w in hits:
        for x, y in product(groups[u], groups[w]):
            rows = retained(x, y)
            assert rows[0] == (u, w)
            assert any(sign(tuple(a-b for a, b in zip(r, s))) > 0
                       for r, s in rows), (x, y)
            escaped += 1
    assert escaped == 24448
    print(len(hits), "ordered rate pairs;", escaped, "schedule pairs escape above half")


if __name__ == "__main__":
    main()
