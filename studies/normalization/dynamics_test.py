"""Exact tree certificate. Units factor out e and the common mass coefficient."""
from fractions import Fraction as F


def check(ok):
    if not ok:
        raise AssertionError("certificate failed")


def dot(v, w):
    return sum(a*b for a, b in zip(v, w))


def act(matrix, v):
    return tuple(dot(row, v) for row in matrix)


def scale(c, v):
    return tuple(c*t for t in v)


def det(m):
    return m[0][0]*m[1][1] - m[0][1]*m[1][0]


def pencil(k, h, p):
    return tuple(tuple(a+p*b for a, b in zip(r, s)) for r, s in zip(h, k))


def inverse(m):
    (a, b), (c, d) = m
    return ((d/det(m), -b/det(m)), (-c/det(m), a/det(m)))


Q = (1, 1)
H = ((1, -1), (-1, 1))


def witness(x, w, z, ratio, contact):
    y = 1-x
    k = ((x, 0), (0, y))
    check(x > 0 and det(k) > 0)
    # Columns Q,T3 in the T3,Y basis. Vacuum actions 0,-2.
    columns = (Q, (1, 0))
    gram = tuple(tuple(dot(u, act(H, v)) for v in columns) for u in columns)
    check(gram == ((0, 0), (0, 1)))
    check(act(H, Q) == (0, 0) and dot(Q, act(k, Q)) == 1)
    n = (y, -x)
    check(dot(Q, act(k, n)) == 0 and dot(n, act(k, n)) == x*y)
    check(act(H, n) == scale(z, act(k, n)))
    check(det(pencil(k, H, -z)) == 0 and det(H) == 0)
    check(w*x == 1 and w/z == ratio == y)
    vertex2 = F(1, 2)/x
    check(vertex2/w == F(1, 2))
    # Exact inverse versus spectral sum, including the photon pole.
    for p in (F(1), F(3, 7)):
        inv = inverse(pencil(k, H, p))
        for i in range(2):
            for j in range(2):
                check(inv[i][j] == 1/p + n[i]*n[j]/(x*y*(p+z)))
        check(vertex2/(p+w) == F(1, 2)/(1+p*x))
    # Distinct currents (T3,Y)=(1/2,-1/2),(0,-1).
    a, b = (F(1, 2), F(-1, 2)), (0, -1)
    # adj(H+pK) is linear in p. The constant numerator must vanish,
    # leaving its slope divided by the linear determinant coefficient.
    adj_h = ((1, 1), (1, 1))
    adj_k = ((y, 0), (0, x))
    slope = (det(pencil(k, H, 1)) - det(pencil(k, H, -1)))/F(2)
    check(dot(a, act(adj_h, b)) == 0)
    check(dot(a, act(adj_k, b))/slope == contact)
    check(dot(a, act(inverse(pencil(k, H, F(1))), b))*(1+1/z) == contact)
    check(dot(a, n)*dot(b, n)/(x*y*z) == contact == x/2)
    # Negative controls: wrong photon, wrong kinetic sum, ordinary eigenvalue.
    check(act(H, (1, -1)) != (0, 0))
    check(dot(Q, act(((x, 0), (0, y+1)), Q)) != 1)
    check(det(pencil(k, H, F(-2))) != 0)
    return vertex2, w, contact


if __name__ == "__main__":
    first = witness(F(1, 2), F(2), F(4), F(1, 2), F(1, 4))
    second = witness(F(3, 8), F(8, 3), F(64, 15), F(5, 8), F(3, 16))
    check(all(a != b for a, b in zip(first, second)))
    check(first[0]/second[1] != F(1, 2))
    check(first[1]/second[1] != 1)
    print("Both witnesses and negative controls passed.")
