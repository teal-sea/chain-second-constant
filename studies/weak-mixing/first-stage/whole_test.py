"""Exact (qutrit, qubit) Weyl support and on-shell consistency checks."""
from fractions import Fraction as F
from itertools import product, permutations

bits = range(2)
labels = list(product(range(3), range(3), bits, bits))
I = ((1, 0), (0, 1))


def transpose(a):
    return tuple(zip(*a))


def mul(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, col))
                       for col in transpose(b)) for row in a)


def conjugate(u, b):
    return mul(mul(u, b), transpose(u))


def amplitudes(u, frame=I):
    # Ket sum_j |j> U|j>/sqrt(2). Real orthogonal U and operator frame.
    assert mul(transpose(u), u) == mul(transpose(frame), frame) == I
    result = {}
    for a, b, c, d in labels:
        # X^c Z^d in the qubit frame, pulled back to the ket columns.
        op = tuple(tuple((-1)**(d*j) if i == (j+c) % 2 else 0
                         for j in bits) for i in bits)
        m = conjugate(transpose(u), conjugate(frame, op))
        # Qutrit X^a Z^b sends j to j+a with phase omega^(bj).
        # Only j=0,1 occur. Reduce omega^2 = -1-omega.
        p = [0, 0, 0]
        for j in bits:
            i = (j+a) % 3
            if i < 2:
                p[b*j % 3] += F(m[i][j], 2)
        result[a,b,c,d] = (p[0]-p[2], p[1]-p[2])
    return result


def census(table):
    sectors = [0]*4
    weights = [0]*4
    for (a,b,c,d), (x,y) in table.items():
        k = 2*bool(a or b) + bool(c or d)
        sectors[k] += (x,y) != (0,0)
        weights[k] += (x*x - x*y + y*y)/6
    assert len(table) == 36
    assert weights == [F(1,6), 0, F(1,12), F(3,4)]
    return sum(sectors), sectors[3]


def main():
    fixed = amplitudes(I)
    assert census(fixed) == (17,14)
    for perm in permutations(bits):
        for signs in product((-1,1), repeat=2):
            u = tuple(tuple(signs[j] if i == perm[j] else 0
                            for j in bits) for i in bits)
            assert census(amplitudes(u)) == (17,14)
            assert amplitudes(u,u) == fixed

    r = ((F(3,5), F(-4,5)), (F(4,5), F(3,5)))
    moved = amplitudes(r)
    assert census(moved) == (25,22)
    assert fixed[1,0,0,1] == (0,0)
    assert moved[1,0,0,1] == (F(-12,25),0)
    assert amplitudes(r,r) == fixed
    assert amplitudes(I,transpose(r)) == moved

    whole, cut = (F(n,36)**2 for n in census(fixed))
    assert (whole,cut) == (F(289,1296), F(49,324))
    required = 1-whole
    assert required == F(1007,1296)
    for ratio in (F(28,28), F(28**2, 2*28**2)):
        assert required not in (ratio, ratio**2)
    # Closed reads, coordinates in 1, sqrt(2), sqrt(3), sqrt(6).
    # If W/Z or its square equals required, the sqrt(3) parts must agree.
    w3 = 0
    z3 = F(5069,373248000)
    assert w3 != required*z3
    # Positive rational constant in Z and no sqrt(6) term in its office.
    # Z^2 therefore has nonzero sqrt(3) part too (see selection.md).
    print("whole, cut:", census(fixed), "relative:", census(moved),
          "co-moving:", census(amplitudes(r,r)))
    print("squares:", whole, cut, "required W^2/Z^2:", required)


if __name__ == '__main__':
    main()
