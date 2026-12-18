"""Neutral (charge-zero) sector of the split persistence model: exact test.

The label is the block grading G = Q - 2I/3 of the audited split model, not
electromagnetic charge, and the multipliers below are per-step amplitudes on
one added lattice, not masses or poles.

Assumptions added, not read off the source: split action D(V) = V direct sum 1,
right turn U = V (eps = +1) or V^-1 (eps = -1), odd b(c) so the branches are
equally likely given the ordinary rotation R in SO(3), V Haar on SU(2),
independent steps, one operator transfer T(X) = E[W X W^dag] with
W = D(V) (x) U.  One input identity: the rotation second moment
E[R_ia R_jb] = d_ij d_ab / 3 on the traceless block.  Everything else is
rational linear algebra.  No measured input, no fit, no selection by
numerical agreement.

T is an average of unitary conjugations, hence completely positive as a map.
That does not make it positive semidefinite as an operator on the
36-dimensional operator space; the neutral antisymmetric direction gives
-1/6 for every rule, including C = 0.
"""
from fractions import Fraction as F

LO, HI = F(333, 106), F(355, 113)     # 3.14150 < pi < 3.14160
D, zl = 20, lambda n: [F(0)] * n
idx = lambda a, b: 4 * a + b          # 0 identity, 1..3 traceless, per 2x2 factor


def image(i):
    """Image of neutral basis element i under T, in the sigma basis.

    Identities are fixed.  On the nine traceless-by-traceless coefficients the
    forward branch contributes tr(Y) I / 3 and the inverse branch contributes
    Y^T / 3, each with weight one half.  The transpose carries the same 1/3; it
    is not an undivided transpose.  Single-vector and level-traceless
    coefficients vanish.  No selector b enters.
    """
    v = zl(D)
    if i == 0 or i == 16:
        v[i] = F(1)
    elif i < 16 and i % 4 and i // 4:
        a, b = divmod(i, 4)
        if a == b:
            for k in range(1, 4):
                v[idx(k, k)] += F(1, 6)
        v[idx(b, a)] += F(1, 6)
    return v


T = [[image(j)[i] for j in range(D)] for i in range(D)]
mm = lambda A, B: [[sum((A[i][k] * B[k][j] for k in range(D)), F(0)) for j in
                    range(D)] for i in range(D)]
act = lambda X: [sum((T[i][j] * X[j] for j in range(D)), F(0)) for i in range(D)]
vec = lambda pairs: [sum((c for i, c in pairs if i == k), F(0)) for k in range(D)]


def rank(rows):
    """Exact rank over the rationals, by Gaussian elimination."""
    M = [list(r) for r in rows]
    n, m, r = len(M), len(M[0]), 0
    for c in range(m):
        p = next((i for i in range(r, n) if M[i][c]), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        piv = M[r][c]
        M[r] = [x / piv for x in M[r]]
        for i in range(n):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        r += 1
        if r == n:
            break
    return r


assert all(T[i][j] == T[j][i] for i in range(D) for j in range(D))  # self-adjoint

# 1. Complete charge-zero spectrum, by an explicit eigenbasis of all 20 directions.
EIG = [(vec([(0, F(1))]), F(1)), (vec([(16, F(1))]), F(1))]        # block identities
EIG += [(vec([(idx(k, k), F(1)) for k in (1, 2, 3)]), F(2, 3))]    # nine-block trace
for i in range(1, 4):                                             # symmetric traceless
    for j in range(i + 1, 4):
        EIG += [(vec([(idx(i, j), F(1)), (idx(j, i), F(1))]), F(1, 6)),
                (vec([(idx(i, j), F(1)), (idx(j, i), F(-1))]), F(-1, 6))]  # antisym.
EIG += [(vec([(idx(1, 1), F(1)), (idx(2, 2), F(-1))]), F(1, 6)),
        (vec([(idx(2, 2), F(1)), (idx(3, 3), F(-1))]), F(1, 6))]
for j in range(1, 4):                                             # single vectors, 0
    EIG += [(vec([(idx(0, j), F(1))]), F(0)), (vec([(idx(j, 0), F(1))]), F(0))]
EIG += [(vec([(k, F(1))]), F(0)) for k in (17, 18, 19)]           # level traceless
diag3 = [[F(1), F(1), F(1)], [F(1), F(-1), F(0)], [F(0), F(1), F(-1)]]
assert diag3[0][0] * (diag3[1][1] * diag3[2][2] - diag3[1][2] * diag3[2][1]) \
    - diag3[0][1] * (diag3[1][0] * diag3[2][2] - diag3[1][2] * diag3[2][0]) \
    + diag3[0][2] * (diag3[1][0] * diag3[2][1] - diag3[1][1] * diag3[2][0]) == 3
assert len(EIG) == D                       # disjoint supports plus det 3: a basis
assert rank([v for v, _ in EIG]) == D      # explicit full-rank check
assert all(act(v) == [lam * c for c in v] for v, lam in EIG)
assert sum(T[i][i] for i in range(D)) == 3  # 2 + 2/3 + 5/6 - 3/6, free of C
print("charge zero  1^2, 2/3, (1/6)^5, (-1/6)^3, 0^9, dim 20, tr T = 3")

# 2. The surviving nonconstant scalar is the nine-block trace X0; it is the only
#    neutral multiplier above 1/6 besides the two identities.
x0 = vec([(idx(k, k), F(1)) for k in (1, 2, 3)])
assert act(x0) == [F(2, 3) * c for c in x0] and x0[0] == 0 and sum(x0) == 3
print("surviving nonconstant scalar  X0, multiplier 2/3, one-dimensional")

# 3. One-step positivity on the whole operator space fails in the neutral block,
#    for every rule and every C: the antisymmetric direction is negative.  T is
#    completely positive as a map, but not positive semidefinite as an operator
#    on operator space.  The charged side has -t (x4) and +2t (x2) for C > 0,
#    and its global negation for C < 0, with t = 8|C|/(15 pi) > 0; the charged
#    multipliers cancel in tr(T). Higher moments need not cancel.
xa = vec([(idx(1, 2), F(1)), (idx(2, 1), F(-1))])
assert sum(xa[i] * act(xa)[i] for i in range(D)) == F(-1, 3)      # (-1/6)|xa|^2
assert 4 * (-1) + 2 * 2 == 0                     # the charged contribution to tr(T) vanishes
assert sum(T[i][i] for i in range(D)) == 3       # neutral trace, free of C
print("one-step positivity  fails; neutral -1/6 unconditional, charged signs depend on C")

# 4. Blocking by two: squared multipliers, all nonnegative, identities survive,
#    so the blocked map is positive but not strictly contractive.
T2 = mm(T, T)
assert all(act(act(v)) == [lam * lam * c for c in v] for v, lam in EIG)
assert all(lam * lam >= 0 for _, lam in EIG)
assert all(T2[i][j] == T2[j][i] for i in range(D) for j in range(D))
assert [lam * lam for _, lam in EIG if lam] == [1, 1, F(4, 9)] + [F(1, 36)] * 8
print("blocked by two  1^2, 4/9, (1/36)^8, 0^9, positive, two fixed identities")

# 5. The added comparison rule: read the slowest surviving decaying mode in each
#    label sector.  Neutral: 2/3 (X0), since 1/6 and -1/6 are faster and the
#    nine zeros do not survive.  Charged: 2t, since t is faster.  Define the log
#    gap g(l) = -log l.  The ratio R = g(2t)/g(2/3) obeys
#
#        2t = 16|C|/(15 pi) <= 16/(15 pi) < 4/9 = (2/3)^2,
#
#    because pi > 12/5.  Hence 1/(2t) > (3/2)^2 and R > 2 for every C != 0.
#    At C = 0 the charged block is the zero map, so there is no charged
#    survivor and no ratio.  Two-step blocking squares both slowest magnitudes,
#    (2t)^2 and (2/3)^2; both log gaps double, so R is unchanged.  An increasing
#    mass reading would put the charged label above the neutral one; the natural
#    lighter-charged ordering needs R < 1 and is rejected by this rule alone.
#    No measurement enters, and the rule does not select the faster neutral 1/6.
tmax = F(8, 15) / LO                 # t <= 8/(15 pi) for |C| <= 1
assert F(12, 5) < LO                 # pi > 12/5
assert 2 * tmax < F(4, 9)            # 16/(15 pi) < (2/3)^2
assert (2 * tmax) ** 2 < F(4, 9) ** 2  # blocking preserves the strict bound
assert tmax > 0
# A prescribed ratio rho would fix |C| = (15 pi/16)(2/3)^rho.  The attainable
# set is [R_min, inf) with R_min in (2, 3): rho = 2 is impossible and rho = 3
# needs |C| = 5 pi/18 <= 1.  R_min occurs at |C| = 1.
assert F(4, 9) > F(16, 15) / LO      # (2/3)^2 > 16/(15 pi): rho = 2 impossible
assert F(8, 27) <= F(16, 15) / HI    # (2/3)^3 <= 16/(15 pi): rho = 3 attainable
assert F(5) * HI <= 18               # C = 5 pi/18 <= 1
print("slowest modes  2t < (2/3)^2, log-gap ratio R > 2, unchanged by blocking")
print("OK")
