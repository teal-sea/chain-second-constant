"""Standalone exact census. Add --rates to list every rate and multiplicity."""
from collections import Counter
from itertools import combinations, product
from math import isqrt
import sys

ORDERS = (8, 12, 12, 8)
ZERO = (0, 0, 0, 0)
FULL = (784, 0, 0, 0)
TARGET = (289, 1296)
LOW, HIGH = (22282, 100000), (22328, 100000)


def components(n, half_weight):
    # First quadrant of twice cosine in basis 1, sqrt(2), sqrt(3).
    quarter = n // 4
    first = [(2, 0, 0), (0, 1, 0)] if n == 8 else [
        (2, 0, 0), (0, 0, 1), (1, 0, 0)]
    top = first + [(0, 0, 0)] + [tuple(-x for x in t) for t in first[:0:-1]]
    real = [tuple(s * half_weight * x for x in t)
            for s in (1, -1) for t in top]
    return [(v, real[k - quarter]) for k, v in enumerate(real)]


LINKS = [components(n, h) for n, h in zip(ORDERS, (4, 3, 3, 4))]


def square(a, b, c):
    return a*a + 2*b*b + 3*c*c, 2*a*b, 2*a*c, 2*b*c


def rate(keys):
    terms = [link[k] for link, k in zip(LINKS, keys)]
    re, im = (square(*map(sum, zip(*axis))) for axis in zip(*terms))
    return tuple(x+y for x, y in zip(re, im))


def sign(x):
    return (x > 0) - (x < 0)


def quadratic(a, b):
    if a*b >= 0:
        return sign(a+b)
    return sign(a) * sign(a*a - 2*b*b)


def field_sign(a, b, c, d):
    # A + sqrt(3) B. Compare squared magnitudes only for opposite signs.
    s, t = quadratic(a, b), quadratic(c, d)
    if s*t >= 0:
        return s or t
    return s * quadratic(a*a + 2*b*b - 3*c*c - 6*d*d, 2*a*b - 6*c*d)


def expanded_rate(keys):
    # Independent expansion using 4 cos(k*pi/12) through the first quadrant.
    cos4 = ((4, 0, 0, 0), (0, 1, 0, 1), (0, 0, 2, 0),
            (0, 2, 0, 0), (2, 0, 0, 0), (0, -1, 0, 1), ZERO)
    phases = [k*s for k, s in zip(keys, (3, 2, 2, 3))]
    weights = (8, 6, 6, 8)
    result = [200, 0, 0, 0]
    for i, j in combinations(range(4), 2):
        k = abs(phases[i]-phases[j])
        k = min(k, 24-k)
        factor = weights[i]*weights[j] // 2
        if k > 6:
            k, factor = 12-k, -factor
        for index, value in enumerate(cos4[k]):
            result[index] += factor*value
    return tuple(result)


SCALE = 10**20
ROOTS = tuple(isqrt(n*SCALE**2) for n in (2, 3, 6))


def checked_sign(v):
    result = field_sign(*v)
    if v == ZERO:
        assert result == 0
    else:
        a, b, c, d = v
        r, s, t = ROOTS
        estimate = a*SCALE + b*r + c*s + d*t
        # Fail if the floor-based enclosure cannot certify the sign.
        assert result*estimate > abs(b) + abs(c) + abs(d)
    return result


def compare(w, u, fraction):
    p, q = fraction
    return checked_sign(tuple((q-p)*y - p*x for x, y in zip(w, u)))


def census(rows, target=TARGET, low=LOW, high=HIGH):
    counts = Counter()
    witnesses = []
    for w, u, weight in rows:
        counts['pairs'] += 1
        counts['assignments'] += weight
        if compare(w, u, target) == 0:
            counts['exact_pairs'] += 1
            counts['exact'] += weight
        left, right = compare(w, u, low), compare(w, u, high)
        if left >= 0 and right <= 0:
            counts['band_pairs'] += 1
            counts['band'] += weight
            witnesses.append((w, u))
    return counts, witnesses


def main():
    freq = Counter()
    for keys in product(*(range(n) for n in ORDERS)):
        r = rate(keys)
        assert r == expanded_rate(keys)
        freq[r] += 1
    assert sum(freq.values()) == 9216
    assert len(freq) == 311 and freq[ZERO] == 96 and freq[FULL] == 4
    print("rates including zero", len(freq), "zero schedules", freq[ZERO])
    if '--rates' in sys.argv:
        for r in sorted(freq):
            print(r, freq[r])
    del freq[ZERO]
    assert all(checked_sign(r) > 0 for r in freq)  # Hence U+W > 0 throughout.
    histogram = dict(sorted(Counter(freq.values()).items()))
    assert histogram == {4: 2, 8: 23, 16: 100, 32: 175, 96: 2, 192: 8}
    print("positive multiplicity -> rate count", histogram)
    shared = census((r, r, m) for r, m in freq.items())
    fixed = census((FULL, r, m) for r, m in freq.items())
    independent = census((w, u, freq[w]*freq[u]) for w, u in product(freq, repeat=2))
    fields = ('pairs', 'assignments', 'exact_pairs', 'exact', 'band_pairs', 'band')
    print("case", *fields)
    for name, (counts, hits), expected in (
        ("shared", shared, (310, 9120, 0, 0, 0, 0)),
        ("fixed", fixed, (310, 9120, 0, 0, 0, 0)),
        ("independent", independent, (310**2, 9120**2, 0, 0, 35, 24448)),
    ):
        values = tuple(counts[f] for f in fields)
        assert values == expected and len(hits) == counts['band_pairs']
        print(name, *values)

    w, u = expanded_rate((0, 0, 3, 0)), expanded_rate((0, 3, 6, 3))
    assert (w, u) == ((520, 0, 0, 0), (104, 32, 0, 0))
    assert (w, u) in independent[1]
    print("witness", w, u, "multiplicities", freq[w], freq[u])

    # Reachable exact target and both inclusive endpoints on the same grid.
    half = (1, 2)
    control, _ = census(((r, r, m) for r, m in freq.items()), half, half, half)
    assert tuple(control[f] for f in fields) == (310, 9120)*3
    print("shared half control passed")


if __name__ == '__main__':
    main()
