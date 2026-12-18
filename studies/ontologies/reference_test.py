"""Independent reference check: integer arithmetic on all fourth-root matchings.

Each monomial maps e_j to i^a_j e_{p(j)}. Trace on an exterior power sums
only fixed subsets, with the sign of the permutation inside each subset.
Compare the full monomial extension to its determinant-one subgroup.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product

ROOTS = ((1, 0), (0, 1), (-1, 0), (0, -1))
I = tuple(range(5))
CHARGES = (-2, -2, -2, 3, 3)
FAMILY = [s for k in (2, 4) for s in combinations(I, k)]
LINK = set(product(I[:3], I[3:]))
assert len(FAMILY) == 15 and len(LINK) == 6 and LINK.issubset(FAMILY)
assert Counter(sum(CHARGES[j] for j in s) for s in FAMILY) == {
    1: 6, 2: 3, -4: 3, -3: 2, 6: 1}


def sign_bit(seq):
    return sum(a > b for a, b in combinations(seq, 2)) % 2


def cycle_sign(perm):
    # Independent parity via disjoint cycles: each k-cycle uses k-1 swaps.
    seen = set()
    swaps = 0
    for j in I:
        if j not in seen:
            swaps -= 1
            while j not in seen:
                seen.add(j)
                swaps += 1
                j = perm[j]
    return (-1)**swaps


def fixed_terms(perm):
    for subset in FAMILY:
        image = tuple(perm[j] for j in subset)
        if tuple(sorted(image)) == subset:
            yield subset, 2 * sign_bit(image), subset in LINK


def traces(terms, phase):
    r = s = v = w = 0
    for subset, sign, tagged in terms:
        x, y = ROOTS[(sign + sum(phase[j] for j in subset)) % 4]
        r += x
        s += y
        if tagged:
            v += x
            w += y
    return r, s, v, w


# A repeated block diagonal matrix is not a new draw for its reference.
# Conjugate only the 15-dimensional block to change the relative orientation.
def sample(r, s, v, w):
    raw, tag = r*r + s*s, v*v + w*w
    aligned = (r+v)**2 + (s+w)**2
    reversed_family = (r+v)**2 + (w-s)**2
    assert aligned == (r+v)**2 + (-s-w)**2  # conjugate both
    return dict(N=1, R=raw, V=tag, same=aligned, opposite=reversed_family,
                dephased=raw+tag, r=r, s=s, v=v, w=w,
                overlap=r*v+s*w, dual_overlap=r*v-s*w)


sums = {'all': Counter(), 'det=1': Counter()}
for color, weak in product(permutations(I[:3]), permutations(I[3:])):
    perm = color + weak
    terms = list(fixed_terms(perm))
    sign = cycle_sign(perm)
    for phase in product(range(4), repeat=5):
        chars = traces(terms, phase)
        row = sample(*chars)
        sums['all'].update(row)
        member = (sum(phase) + 2*sign_bit(perm)) % 4 == 0
        # Size and trace means alone do not identify the sampled subgroup.
        assert member == (ROOTS[sum(phase) % 4] == (sign, 0)), (perm, phase)
        if member:
            sums['det=1'].update(row)
        if perm == I and phase == (2, 2, 2, 3, 3):
            assert chars == (-1, 8, 0, 6)
            assert (row['same'], row['opposite']) == (197, 5)

for group, expected in (('all', 12288), ('det=1', 3072)):
    t = sums[group]
    n = t['N']
    assert n == expected
    assert (t['R'], t['V']) == (5*n, n)
    assert (t['overlap'], t['dual_overlap']) == (n, 0)
    assert (t['same'], t['opposite'], t['dephased']) == (8*n, 6*n, 6*n)
    # With independent draws, cross terms factor into first moments.
    assert all(t[x] == 0 for x in ('r', 's', 'v', 'w'))
    independent = (t['R']+t['V'])*n + 2*(t['r']*t['v']+t['s']*t['w'])
    assert independent == 6*n*n
    assert Fraction(t['R'], n*15**2) == Fraction(1, 45)
    prob = [Fraction(t[k], n*21**2) for k in ('same','opposite','dephased')]
    assert prob[0]-prob[1] == Fraction(2, 441) and prob[1] == prob[2]
    print(group, 'count', n, 'return probabilities (same, opposite, dephased):',
          *(str(p) for p in prob))
