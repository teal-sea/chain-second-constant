"""Exact controls for passive shadows and motion.

All arithmetic is Fraction-exact. A view t is drawn once per run; a full sign
word with k agreements has probability 2^-n E[p^k (1-p)^(n-k)] under the beta
law of p=(1+t)/2. Direct d: p ~ Beta((d-1)/2,(d-1)/2). Split r+s: p ~ Beta(r/2,s/2).
No fixed numerical t is held between runs and no sign() shortcut is used.
"""
from fractions import Fraction as F
from math import comb, factorial
from itertools import product
import sys


def gamma(x):
    """Gamma of a positive integer or half-integer as (coefficient, sqrt(pi) power)."""
    x = F(x)
    if x.denominator == 1:
        return F(factorial(int(x) - 1)), 0
    n = int(x - F(1, 2))
    return F(factorial(2 * n), 4 ** n * factorial(n)), 1


def _mul(u, v):
    return u[0] * v[0], u[1] + v[1]


def _div(u, v):
    return u[0] / v[0], u[1] - v[1]


def beta_ratio(a, b, k, n):
    """B(a+k, b+n-k) / B(a, b), exact; sqrt(pi) must cancel."""
    num = _mul(_mul(gamma(a + k), gamma(b + n - k)), gamma(a + b))
    den = _mul(_mul(gamma(a + b + n), gamma(a)), gamma(b))
    c, e = _div(num, den)
    assert e == 0, "sqrt(pi) did not cancel"
    return c


_PW = {}


def Pw(model, n, k):
    key = (model, n, k)
    if key not in _PW:
        _PW[key] = F(1, 2 ** n) * beta_ratio(model[0], model[1], k, n)
    return _PW[key]


def stats(model):
    """Mean and second moment of t = 2p-1 for p ~ Beta(a,b)."""
    a, b = model
    s = a + b
    Ep = a / s
    Ep2 = a * (a + 1) / (s * (s + 1))
    return 2 * Ep - 1, 4 * Ep2 - 4 * Ep + 1


def target(n, k):
    """Uniform-p word law: 1 / [2^n (n+1) C(n,k)]."""
    return F(1, 2 ** n * (n + 1) * comb(n, k))


_LAWS = {}


def law(model, n):
    """Exact law over the 4^n full sign words (a1,b1,...,an,bn)."""
    key = (model, n)
    if key not in _LAWS:
        out = {}
        for s in product((1, -1), repeat=2 * n):
            k = sum(1 for j in range(n) if s[2 * j] * s[2 * j + 1] == 1)
            out[s] = Pw(model, n, k)
        _LAWS[key] = out
    return _LAWS[key]


def project(model, drop):
    """Marginal of the 4-event law after dropping one event (0 or 3)."""
    out = {}
    for s, p in law(model, 4).items():
        key = tuple(x for j, x in enumerate(s) if j // 2 != drop)
        out[key] = out.get(key, F(0)) + p
    return out


def S2(n, k):
    return comb(k, 2) + comb(n - k, 2) - k * (n - k)


def moment_word(n, k, e4):
    """2^-n E[prod (1+z t)/2] from E[t]=E[t^3]=0, E[t^2]=1/3, E[t^4]=e4."""
    val = 1 + F(1, 3) * S2(n, k)
    if n == 4:
        val += e4 * (1 if k % 2 == 0 else -1)
    return F(1, 4 ** n) * val


# ---- 1. Beta-law word tables at n=3,4 for the five readings -------------
models = [
    ("direct d=3", (F(1), F(1))),
    ("direct d=4", (F(3, 2), F(3, 2))),
    ("split 2+2", (F(1), F(1))),
    ("split 3+3", (F(3, 2), F(3, 2))),
    ("split 1+3", (F(1, 2), F(3, 2))),
]
passes = {}
print("model          E[t]    E[t^2]  pair=2/3?  n=3  n=4")
for label, model in models:
    mean, et2 = stats(model)
    p3 = all(Pw(model, 3, k) == target(3, k) for k in range(4))
    p4 = all(Pw(model, 4, k) == target(4, k) for k in range(5))
    passes[label] = (mean == 0 and et2 == F(1, 3) and p3 and p4)
    print(f"{label:14s} {str(mean):7s} {str(et2):7s} {str(et2 == F(1,3)):10s} "
          f"{'OK' if p3 else 'FAIL':4s} {'OK' if p4 else 'FAIL'}")

assert passes["direct d=3"] and passes["split 2+2"]
assert not passes["direct d=4"] and not passes["split 3+3"] and not passes["split 1+3"]
assert stats((F(3, 2), F(3, 2))) == (F(0), F(1, 4))          # d=4 and 3+3
assert stats((F(1, 2), F(3, 2))) == (F(-1, 2), F(1, 2))      # unequal split
assert Pw((F(3, 2), F(3, 2)), 3, 0) == F(7, 256)             # failed d=4 word
assert Pw((F(3, 2), F(3, 2)), 4, 0) != target(4, 0)
assert Pw((F(1, 2), F(3, 2)), 3, 0) == F(35, 512)            # failed 1+3

for d in (2, 3, 4):
    assert stats((F(d - 1, 2), F(d - 1, 2)))[1] == F(1, d)   # mean square 1/d

for label, model in (("split 2+2", (F(1), F(1))), ("direct d=4", (F(3, 2), F(3, 2)))):
    assert len(law(model, 3)) == 64 and sum(law(model, 3).values()) == 1
    assert len(law(model, 4)) == 256 and sum(law(model, 4).values()) == 1
    for drop in (0, 3):
        assert project(model, drop) == law(model, 3)
    print(f"four-event projections onto events 1-3 and 2-4 recover n=3 law ({label})")

# ---- 2. Two-step memory rival: c_k = (c_{k-1}+c_{k-2})/4 ----------------
for x, y in product((1, -1), repeat=2):
    assert (1 + x * y * F(1, 3)) * (x + y) / 4 == F(x + y, 3)
c = [F(1), F(1, 3)]
for _ in range(2, 61):
    c.append((c[-1] + c[-2]) / 4)
assert c[1] == F(1, 3) and c[2] == F(1, 3) and c[3] == F(1, 6) and c[4] == F(1, 8)
for k in range(20):
    assert c[k + 2] <= c[k] / 2
assert (1 + c[3]) / 2 == F(7, 12)          # first-to-fourth agreement
assert 0 < c[60] < F(1, 10 ** 9)           # distant recurrence -> 0, agreement 1/2
assert (1 + F(1, 6)) / 2 == F(7, 12)       # XYZ even-mismatch parity, a distinct test
print("memory law c3=1/6 -> first-to-fourth 7/12; 0 < c60 < 10^-9")

# ---- 3. Repeated two-valued t matches P* but is not forced --------------
assert moment_word(3, 0, F(0)) == target(3, 0)
for k in range(4):
    assert moment_word(3, k, F(0)) == target(3, k)   # any E[t^4]: t^4 absent
assert F(1, 9) != F(1, 5)                            # two values vs uniform arrow
for k in range(5):
    assert moment_word(4, k, F(1, 5)) == target(4, k)  # uniform arrow: 1/5
assert moment_word(4, 4, F(1, 9)) == F(7, 576)
assert moment_word(4, 4, F(1, 5)) == F(1, 80)
assert moment_word(4, 4, F(1, 9)) != moment_word(4, 4, F(1, 5))
assert moment_word(4, 0, F(1, 9)) == F(7, 576) != target(4, 0)
print("t in {+1/sqrt3,-1/sqrt3} fresh per run: n=3 P* exact, E[t^4]=1/9 != 1/5, n=4 fails")

# ---- 4. One broken control: a false pass must be rejected ---------------
def broken_control():
    assert stats((F(3, 2), F(3, 2)))[1] == F(1, 3), "split 3+3 wrongly passes"


try:
    broken_control()
except AssertionError as exc:
    print(f"broken control rejected as designed: {exc}")
else:
    print("ERROR: broken control wrongly passed")
    sys.exit(1)

print("ALL EXACT CONTROLS PASSED")
