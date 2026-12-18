#!/usr/bin/env python3
"""One charged sign sector on one common lattice: the shifted moment test.

Scalar autocorrelations only.  The charged label is the block grading, not
electromagnetic charge.  One sign sector carries -8C/(15 pi) four times and
+16C/(15 pi) twice, with t = 8|C|/(15 pi) > 0.  In units of t the multipliers
are -1 four times and +2 twice for C > 0, and the global negation for C < 0.
The two remaining directions of the eight-dimensional sign sector are zero.
The slowest surviving charged magnitude is 2t.

A positive spectral representation is m_k = sum_i w_i z_i**k with weights
w_i >= 0 and nodes z_i >= 0; zero nodes are admitted and contribute only to
m_0.  The two-node identity and its pair-sum form force the shifted
determinant D_s = m_s m_{s+2} - m_{s+1}**2 to be nonnegative at every s >= 0.
D_s is homogeneous of degree 2s+2 in t, so no t > 0 changes a sign.  On the
six active directions, for either sign of C, D_s = 72 (-2)**s t**(2s+2), so
every odd shift fails and every even shift passes.  Zero nodes cannot repair
an odd shift because D_s for s >= 1 ignores m_0.

Two-step blocking squares the multipliers and passes this test; that erases
the branch sign and is not a mass statement.  The full operator space also
fails one-step positivity in the neutral sector at -1/6 for every rule, so
this charged test is a separate statement about the charged label.
T is an average of unitary conjugations, hence completely positive as a map;
that is distinct from positive semidefinite as an operator on operator space.
"""
from fractions import Fraction as Q

C_POS = ((4, Q(-1)), (2, Q(2)))   # C > 0: -t four times, +2t twice
C_NEG = ((4, Q(1)), (2, Q(-2)))   # C < 0: its global negation
MAG = ((4, Q(1)), (2, Q(2)))      # the same magnitudes, positive nodes
BLOCK = ((4, Q(1)), (2, Q(4)))    # one even step: nodes squared
ZERO = ((4, Q(0)), (2, Q(0)))     # C = 0: all six active multipliers vanish


def mom(nodes, k):
    """m_k = sum_i w_i z_i**k, exact."""
    return sum((Q(w) * Q(z) ** k for w, z in nodes), Q(0))


def det(nodes, s):
    """Shifted 2x2 determinant D_s, exact."""
    return mom(nodes, s) * mom(nodes, s + 2) - mom(nodes, s + 1) ** 2


def pair_sum(nodes, s):
    """Sum of w_i w_j (z_i z_j)**s (z_i - z_j)**2 over unordered pairs."""
    return sum(Q(w1) * Q(w2) * (Q(z1) * Q(z2)) ** s * (Q(z1) - Q(z2)) ** 2
               for i, (w1, z1) in enumerate(nodes) for w2, z2 in nodes[i + 1:])


def check(label, got, want):
    assert got == want, f"{label}: got {got!r}, want {want!r}"


def main():
    # K**2 = 2I - K and tr K = 0 on six active directions give a + b = 6,
    # a - 2b = 0.
    b = Q(6, 3)
    check("multiplicities 4, 2", (6 - b, b), (Q(4), Q(2)))
    # Two-node identity, A, B > 0, both node signs, exact.  Zero nodes are
    # admitted; the identity still holds.
    zs = (Q(0), Q(1), Q(-1), Q(3), Q(1, 3))
    for A, B, z1, z2 in [(A, B, z1, z2) for A in (Q(4), Q(2), Q(1, 7))
                         for B in (Q(2), Q(5), Q(11, 3))
                         for z1 in zs for z2 in zs]:
        check("two-node identity", det(((A, z1), (B, z2)), 1),
              A * B * z1 * z2 * (z1 - z2) ** 2)
    # Pair-sum form, any finite number of nonnegative weights and nodes.
    for nodes in (C_POS, C_NEG, MAG,
                  ((4, Q(1)), (2, Q(2)), (0, Q(7)), (3, Q(5, 2))),
                  ((4, Q(1)), (2, Q(0)))):
        for s in range(4):
            check("pair-sum form", det(nodes, s), pair_sum(nodes, s))
    # Single mode: D_s = 0 at every shift; m_1 = 0 with w >= 0 and z >= 0
    # needs every positive-weight node at z = 0, hence m_2 = 0, against
    # m_2 = 12 t**2 for the charged data.
    check("single mode", ([det(((6, Q(5, 3)),), s) for s in range(4)],
                          (mom(C_POS, 1), mom(C_POS, 2))),
          ([Q(0)] * 4, (Q(0), Q(12))))
    check("single zero node", [det(((6, Q(0)),), s) for s in range(4)],
          [Q(0)] * 4)
    # All shifts must pass for a positive representation; the signed data fail first at the shift by one.
    # The closed form is D_s = 72 (-2)**s for both C signs.
    obs = [Q(72), Q(-144), Q(288), Q(-576)]
    for nodes in (C_POS, C_NEG):
        check("signed shifts", [det(nodes, s) for s in range(4)], obs)
    for s in range(12):
        check("closed form", det(C_POS, s), Q(72) * Q(-2) ** s)
        check("C<0 same determinant", det(C_NEG, s), det(C_POS, s))
    check("odd shifts fail", all(det(C_POS, s) < 0 for s in range(1, 12, 2)),
          True)
    check("even shifts pass", all(det(C_POS, s) > 0 for s in range(0, 12, 2)),
          True)
    # Magnitudes are admissible: positive nodes t, 2t with weights 4, 2 give
    # 8t**2 and 16t**4; the amplitude ratio 2 is not the obstruction.
    check("magnitude shifts", [det(MAG, s) for s in range(4)],
          [Q(8) * 2 ** s for s in range(4)])
    # One even step: m_k(T**2) = m_2k(T), nodes squared, both positive.
    check("blocked moments", [mom(BLOCK, k) for k in range(4)],
          [mom(C_POS, 2 * k) for k in range(4)])
    check("blocked shifts", [det(BLOCK, s) for s in range(4)],
          [Q(72) * 4 ** s for s in range(4)])
    check("blocked positive", all(det(BLOCK, s) > 0 for s in range(4)), True)
    # Staggering m_k -> (-1)**k m_k is the node flip z -> -z: D_s is
    # invariant for both C signs, while one node flipped alters the data.
    stag = tuple((w, -z) for w, z in MAG)
    check("stagger invariance", [det(stag, s) for s in range(4)],
          [det(MAG, s) for s in range(4)])
    check("one node staggered", (det(MAG, 1), det(C_POS, 1)),
          (Q(16), Q(-144)))
    # C = 0: the zero map on the charged block.  Every active multiplier vanishes, so there is
    # no charged survivor.  As a positive representation it is admissible with
    # all nodes at zero; the moment test passes vacuously and says nothing
    # about a charged mode.
    check("C=0", ([mom(ZERO, k) for k in range(4)],
                  [det(ZERO, s) for s in range(4)]),
          ([Q(6), Q(0), Q(0), Q(0)], [Q(0)] * 4))
    print("all exact checks passed; C != 0 gives D_s = 72 (-2)^s t^(2s+2)")


if __name__ == "__main__":
    main()
