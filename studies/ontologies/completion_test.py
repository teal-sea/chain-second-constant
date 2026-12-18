"""Exact finite checker for the completion note. Standard library only.

Object: G = (SU(3) x SU(2) x U(1))/Z6, n = 6Y, charged link Q = (3,2)_1.
Analytic claim (proof in README.md): every anomaly-free chiral content of left-handed Weyl endpoints that
contains Q has total complex dimension at least 15, and the only content at 15
is one Standard Model family with standard charges.

Rep datum: (p,q) are SU(3) Dynkin labels (dim, triality t = p-q, index T3,
cubic anomaly A), d2 is the SU(2) dimension (index T2), n the integer charge.
Anomaly functionals per Weyl field of dimension d = d3*d2:
    A3  = A*d2             SU(3)^3
    A31 = T3*d2*n          SU(3)^2 U(1)
    A21 = d3*T2*n          SU(2)^2 U(1)
    U1  = d3*d2*n^3        U(1)^3
    G   = d3*d2*n          U(1)-gravity
    W   = d3 * 2T2         Witten SU(2) index, parity only
Admissibility: the Z6 acts trivially, i.e. n = 3h - 2t (mod 6), h = 1 for even
d2.  Chirality: no rep and its conjugate both present, a self-conjugate rep at
most once.

Verifies the finite color skeletons and the algebraic steps in README.md.
All arithmetic is Fraction or int.
"""

from fractions import Fraction
from itertools import combinations_with_replacement
from collections import Counter

F = Fraction

# ------------------------------------------------------- 1. SU(3) rep table
FUND = ((F(2, 3), F(-1, 3), F(-1, 3)), (F(-1, 3), F(2, 3), F(-1, 3)),
        (F(-1, 3), F(-1, 3), F(2, 3)))
CFUND = tuple(tuple(-x for x in w) for w in FUND)


def sym(p, base):
    if p == 0:
        return [(F(0), F(0), F(0))]
    return [tuple(sum(c) for c in zip(*cm))
            for cm in combinations_with_replacement(base, p)]


def weights(p, q):
    """Weights of the SU(3) irrep (p,q): Sym^p x Sym^q less Sym^(p-1) x Sym^(q-1)."""
    c = Counter()
    for a in sym(p, FUND):
        for b in sym(q, CFUND):
            c[tuple(x + y for x, y in zip(a, b))] += 1
    if p >= 1 and q >= 1:
        for a in sym(p - 1, FUND):
            for b in sym(q - 1, CFUND):
                c[tuple(x + y for x, y in zip(a, b))] -= 1
    out = []
    for w, m in c.items():
        assert m >= 0
        out.extend([w] * m)
    return out


SU3 = {}
for _p in range(5):
    for _q in range(5 - _p):
        _w = weights(_p, _q)
        _dim = (_p + 1) * (_q + 1) * (_p + _q + 2) // 2
        assert len(_w) == _dim, ((_p, _q), len(_w), _dim)
        SU3[(_p, _q)] = dict(dim=_dim, t=(_p - _q) % 3,
                             T3=sum(sum(x * x for x in v) for v in _w) / 4,
                             A=F(3, 2) * sum(sum(x ** 3 for x in v) for v in _w))

assert SU3[(1, 0)]["A"] == 1 and SU3[(0, 1)]["A"] == -1          # 3 and 3bar
assert SU3[(1, 0)]["T3"] == F(1, 2)                              # index of 3
assert SU3[(2, 0)]["A"] == 7 and SU3[(2, 0)]["T3"] == F(5, 2)    # sextet
assert SU3[(1, 1)]["A"] == 0 and SU3[(1, 1)]["T3"] == 3          # adjoint, real
assert SU3[(3, 0)]["A"] == 27                                    # decuplet
assert SU3[(2, 1)]["A"] == 14 and SU3[(1, 2)]["A"] == -14        # 15 and 15bar
assert SU3[(4, 0)]["A"] == 77
# weight sums agree with additivity over 6 x 3bar = 15 + 3
assert SU3[(2, 0)]["A"] * 3 + 6 * SU3[(0, 1)]["A"] == SU3[(2, 1)]["A"] + SU3[(1, 0)]["A"]
assert (SU3[(2, 0)]["T3"] * 3 + 6 * SU3[(0, 1)]["T3"]
        == SU3[(2, 1)]["T3"] + SU3[(1, 0)]["T3"])
for _k, _v in SU3.items():                       # conjugation
    assert SU3[(_k[1], _k[0])]["A"] == -_v["A"]
    assert SU3[(_k[1], _k[0])]["T3"] == _v["T3"]
    if _k[0] == _k[1]:
        assert _v["A"] == 0


# ---------------------------------------------------------------- 2. the reps
def T2(d2):
    return F(d2 * (d2 * d2 - 1), 12)             # SU(2) index of the d2-plet


assert (T2(1), T2(2), T2(3), T2(4)) == (0, F(1, 2), 2, 5)


def cong(p, q, d2):
    """The Z6 acts trivially on (p,q;d2)_n exactly when n = 3h-2t (mod 6)."""
    return (3 * (1 - d2 % 2) - 2 * SU3[(p, q)]["t"]) % 6


def field(p, q, d2, n):
    s = SU3[(p, q)]
    d3 = s["dim"]
    return dict(key=(p, q, d2, n), dim=d3 * d2, A3=s["A"] * d2,
                A31=s["T3"] * d2 * n, A21=d3 * T2(d2) * n,
                U1=d3 * d2 * n ** 3, G=d3 * d2 * n,
                W=d3 * int(2 * T2(d2)))


def conj(key):
    p, q, d2, n = key
    return (q, p, d2, -n)


def chiral_ok(keys):
    cnt = Counter(keys)
    for k, m in cnt.items():
        if conj(k) == k:
            if m > 1:                # two copies of a real rep make a Dirac mass
                return False
        elif cnt[conj(k)] > 0:       # R and Rbar both present
            return False
    return True


Q = field(1, 0, 2, 1)
QKEY = Q["key"]
assert Q["dim"] == 6 and Q["A3"] == 2 and Q["G"] == 6 and Q["W"] == 3
assert cong(1, 0, 2) == 1

Y = [((1, 0), 2, F(1, 6)), ((0, 1), 1, F(-2, 3)), ((0, 1), 1, F(1, 3)),
     ((0, 0), 2, F(-1, 2)), ((0, 0), 1, F(1))]
FAMILY = []
for (p, q), d2, y in Y:
    n = 6 * y
    assert n.denominator == 1 and int(n) % 6 == cong(p, q, d2)
    FAMILY.append(field(p, q, d2, int(n)))
FKEY = [f["key"] for f in FAMILY]
assert FKEY == [(1, 0, 2, 1), (0, 1, 1, -4), (0, 1, 1, 2),
                (0, 0, 2, -3), (0, 0, 1, 6)]


# -------------------------------------------------- 3. the family's anomalies
def totals(fs):
    acc = dict(A3=F(0), A31=F(0), A21=F(0), U1=F(0), G=F(0), W=0, dim=0)
    for f in fs:
        for k in ("A3", "A31", "A21", "U1", "G"):
            acc[k] += f[k]
        acc["W"] += f["W"]
        acc["dim"] += f["dim"]
    return acc


tot = totals(FAMILY)
assert tot["dim"] == 15
assert tot["A3"] == tot["A31"] == tot["A21"] == tot["U1"] == tot["G"] == 0
assert tot["W"] == 4 and tot["W"] % 2 == 0    # three colour + one lepton doublet
assert chiral_ok(FKEY)


# ----------------------------------------------------- 4. the case analysis
# 4a. A3 = -2 with rest dimension at most 9.  A3 sees only colour, so classify
# multisets of coloured fields (d3 > 1) by dimension and d2, charges dropped.
coloured = []
for (p, q) in SU3:
    d3 = SU3[(p, q)]["dim"]
    if d3 == 1:
        continue
    for d2 in range(1, 9 // d3 + 1):
        if d3 * d2 <= 9:
            coloured.append((p, q, d2))


def shapes(limit, target=-2):
    out = []

    def rec(i, acc, bud, chosen):
        if acc == target:
            out.append(tuple(chosen))
        if i >= len(coloured):
            return
        p, q, d2 = coloured[i]
        d = SU3[(p, q)]["dim"] * d2
        a3 = SU3[(p, q)]["A"] * d2
        for c in range(bud // d + 1):
            rec(i + 1, acc + c * a3, bud - c * d, chosen + [(p, q, d2)] * c)

    rec(0, F(0), limit, [])
    return out


skel = set(shapes(9))
assert skel == {((0, 1, 1), (0, 1, 1)), ((0, 1, 2),)}, sorted(skel)

# The two complete coloured skeletons leave at most three colourless slots.
# Conjugation does not negate the quadratic index.
assert field(0,1,1,2)['A31'] == field(1,0,1,2)['A31'] == 1
assert field(0,0,4,3)['W'] % 2 == 0
assert not shapes(3, -4)
# For a sole anti-doublet, A31=1+m.  Its only root gives the forbidden pair.
assert field(0,1,2,1)['A31']==Q['A31']==1
assert not chiral_ok([QKEY,conj(QKEY)])
mirror_pair=totals([Q,field(*conj(QKEY))])
assert mirror_pair['dim']==12 and mirror_pair['W']%2==0
assert all(mirror_pair[k]==0 for k in ('A3','A31','A21','U1','G'))
# Two antitriplets, both weak singlets: their charges have sum s.
s=-Q['A31']/SU3[(0,1)]['T3']
assert s==-2
assert -Q['A21']/T2(3)==F(-3,4)  # not an integer
lepton=-Q['A21']/T2(2)
charged=-(Q['G']+3*s+2*lepton)
assert (lepton,charged)==(-3,6)
cubes=-(Q['U1']+2*lepton**3+charged**3)/3
pair_product=(s**3-cubes)/(3*s)
assert cubes==-56 and pair_product==-8
assert (s,pair_product)==(-4+2,-4*2)  # exact coefficients of the monic quadratic
assert all((n-cong(p,q,w))%6==0 for p,q,w,n in FKEY)
tr3=sum(SU3[p,q]['dim']*T2(w) for p,q,w,n in FKEY)
trY=sum(F(f['dim']*f['key'][3]**2,36) for f in FAMILY)
assert (tr3,trY)==(2,F(10,3)) and tr3/(tr3+trY)==F(3,8)
print('Colored skeletons',sorted(skel))
print('Chiral minimum: 15; vectorlike control:',mirror_pair['dim'])
print('n=6Y:',[n for p,q,w,n in FKEY], 'trace share:',tr3/(tr3+trY))
# ----------------------------------------------- 5. composite fermion parity
# a word Q^a Qbar^b has n = a - b, and a + b = a - b (mod 2): word parity is
# the character n mod 2
for a in range(8):
    for b in range(8):
        assert (a + b - (a - b)) % 2 == 0
parities = [k[3] % 2 for k in FKEY]
assert parities == [1, 0, 0, 1, 0]
assert sum(parities) == 2 and sum(parities) != len(parities)
# every entry is a left-handed Weyl fermion, so a literal reading needs odd
# parity for all five; three of the five are even words instead
for (p, q, d2, n) in FKEY:
    assert (3 * (1 - d2 % 2) + 2 * SU3[(p, q)]["t"] + n) % 6 == 0
assert len([k for k in FKEY if k[3] % 2 == 1]) == 2
