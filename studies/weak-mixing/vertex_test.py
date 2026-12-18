"""Exact arithmetic for vertex.md, in the basis 1, sqrt(2), sqrt(3), sqrt(6)."""
from fractions import Fraction as F
from math import isqrt

RAD = (1, 2, 3, 6)


def mul(x, y):
    result = [F(0)] * 4
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            # Shared radical factors square out.
            result[i ^ j] += a * b * RAD[i & j]
    return tuple(result)


def check_rounded(x, digits):
    scale = 10**20
    low = high = F(0)
    for a, n in zip(x, RAD):
        k = isqrt(n * scale**2)
        ends = a * k / scale, a * (k + 1) / scale
        low += min(ends)
        high += max(ends)
    half = F(1, 2 * 10**8)
    assert 1 < F(digits) - half < low <= high < F(digits) + half, (low, high)


def closure(x):
    return tuple(128 * F(64, 45)**2 * a for a in mul(x, x))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    d23 = tuple(F(a, 31104) for a in (79, 48, 42, 3))
    d24 = tuple(F(a, 45 * 64**2) for a in (198 + 90*2, 126 + 105*2, 0, 0))
    c24 = tuple(F(a, 184320) for a in (450, 96, 0, 0))

    ratio = (F(1520, 8883), F(16000, 26649), -F(8800, 8883), F(8240, 8883))
    assert mul(ratio, d24) == d23
    assert mul(ratio, c24) != d23
    check_rounded(ratio, "1.57651927")
    check_rounded(mul(ratio, ratio), "2.48541302")

    a, b, _, _ = c24
    norm = a*a - 2*b*b
    alternative = mul(d23, (a/norm, -b/norm, 0, 0))
    assert mul(alternative, c24) == d23
    check_rounded(alternative, "2.29622659")

    assert closure(d24) == (F(10241, 3645000), F(98, 50625), 0, 0)
    assert closure(c24) == (F(6137, 3645000), F(4, 6075), 0, 0)
    muon = F(2831598, 963**2)
    assert muon == F(34958, 11449)
    print("PASS vertex arithmetic, 2 ratios above one, 2 closures, muon", muon)


if __name__ == "__main__":
    main()
