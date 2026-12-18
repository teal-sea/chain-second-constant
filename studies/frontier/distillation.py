#!/usr/bin/env python3
"""Network distillation on U(2) links: exact character algebra and 4D MK flow.

U(2) = (SU(2) x U(1)) / Z_2.  A link is U = e^{i alpha} V with V in SU(2)
having eigenvalue phases +-theta; det U = e^{2 i alpha}.  A class-function
weight expands as w(U) = sum c_{j,q} chi_{j,q}(U), 2j+q even, d_j = 2j+1.

Quadratic expansion at the identity:
    ln w ~ ln w(1) - (1/2) a theta^2 - (1/2) b alpha^2,
    a = (4/3) S2 / W0,  b = S1 / W0,
    x = a / (a + b) = g'^2 / (g^2 + g'^2).

Python stdlib only. Exact rational character algebra (fractions.Fraction) is
kept separate from floating-point Bessel + Simpson integration for the 4D
Migdal-Kadanoff flow.
"""

import math
from fractions import Fraction as Fr

PRUNE = 1e-13


def ring_mul(A, B, j2max, qmax):
    out = {}
    for (ja, qa), ca in A.items():
        for (jb, qb), cb in B.items():
            Q = qa + qb
            if abs(Q) > qmax:
                continue
            prod = ca * cb
            for J2 in range(abs(ja - jb), ja + jb + 1, 2):
                if J2 > j2max:
                    break
                key = (J2, Q)
                out[key] = out.get(key, 0) + prod
    return out


def ring_pow(A, e, j2max, qmax):
    one = Fr(1) if (A and isinstance(next(iter(A.values())), Fr)) else 1.0
    R = {(0, 0): one}
    base = A
    while e > 0:
        if e & 1:
            R = ring_mul(R, base, j2max, qmax)
        e >>= 1
        if e:
            base = ring_mul(base, base, j2max, qmax)
    return R


def series_step(c, k):
    return {key: (val ** k) / (key[0] + 1) ** (k - 1) for key, val in c.items()}


def normalize(c):
    m = max((abs(v) for v in c.values()), default=0.0)
    if m == 0:
        return c
    return {k: v / m for k, v in c.items()}


def prune(c):
    m = max((abs(v) for v in c.values()), default=0.0)
    if m == 0:
        return c
    return {k: v for k, v in c.items() if abs(v) > PRUNE * m}


def stiffness_exact(c):
    S2 = S1 = W0 = Fr(0)
    for (j2, q), val in c.items():
        d = j2 + 1
        j = Fr(j2, 2)
        S2 += val * d * j * (j + 1)
        S1 += val * d * q * q
        W0 += val * d
    return S2, S1, W0


def stiffness_float(c):
    S2 = S1 = W0 = 0.0
    for (j2, q), val in c.items():
        d = j2 + 1
        j = j2 / 2.0
        S2 += val * d * j * (j + 1.0)
        S1 += val * d * (q * q)
        W0 += val * d
    return S2, S1, W0


def x_exact(c):
    S2, S1, _ = stiffness_exact(c)
    A = Fr(4, 3) * S2
    return A / (A + S1)


def x_float(c):
    S2, S1, _ = stiffness_float(c)
    A = (4.0 / 3.0) * S2
    den = A + S1
    return float("nan") if den == 0.0 else A / den


def bess_I(q, x):
    if q < 0:
        q = -q
    ax = abs(x)
    sign = -1.0 if (x < 0 and q % 2 == 1) else 1.0
    half = ax / 2.0
    term = half ** q
    for i in range(2, q + 1):
        term /= i
    tot = term
    m = 0
    while m < 400:
        m += 1
        term *= (half * half) / (m * (m + q))
        tot += term
        if m > q and abs(term) < 1e-16 * abs(tot):
            break
    return sign * tot


def char_coeffs(beta, N, j2max, qmax):
    """c_{j,q} = (2/pi) int_0^pi sin^2(theta) chi_j(theta) I_q(2 beta cos theta) dtheta."""
    h = math.pi / N
    c = {}
    for k in range(N + 1):
        th = k * h
        sth = math.sin(th)
        s2 = sth * sth
        sw = 1.0 if (k == 0 or k == N) else (4.0 if k % 2 == 1 else 2.0)
        A = 2.0 * beta * math.cos(th)
        Iq = [bess_I(q, A) for q in range(qmax + 1)]
        base = (2.0 / math.pi) * (h / 3.0) * sw * s2
        for j2 in range(0, j2max + 1):
            chi = math.sin((j2 + 1) * th) / sth if s2 > 1e-300 else float(j2 + 1)
            bj = base * chi
            for q in range(0, qmax + 1):
                if (j2 + q) % 2 != 0:
                    continue
                contrib = bj * Iq[q]
                c[(j2, q)] = c.get((j2, q), 0.0) + contrib
                if q > 0:
                    c[(j2, -q)] = c.get((j2, -q), 0.0) + contrib
    return c


def main():
    # 1. Exact rational character ring: bare Wilson w0 = exp(beta Re tr U) gives x = 1/2.
    N = 8
    ReTr = {(1, 1): Fr(1, 2), (1, -1): Fr(1, 2)}
    P = [{(0, 0): Fr(1)}]
    for _ in range(N):
        P.append(ring_mul(P[-1], ReTr, N, N))
    assert P[2][(2, 0)] == Fr(1, 2)
    assert P[2][(0, 2)] + P[2][(0, -2)] == Fr(1, 2)
    w_exact = {}
    beta = Fr(1, 2)
    for n in range(N + 1):
        cf = (beta ** n) / Fr(math.factorial(n))
        for key, val in P[n].items():
            w_exact[key] = w_exact.get(key, Fr(0)) + cf * val
    assert x_exact(w_exact) == Fr(1, 2), "bare Wilson must give x = 1/2 exactly"
    print("[1] exact rational Wilson expansion to O(beta^8): x = 1/2")

    # 2. Exact delta-limit sum on symmetric diamond |q| <= 2j: A = B, so x = 1/2.
    for Jmax in (2, 4, 6):
        c_delta = {}
        for j2 in range(0, 2 * Jmax + 1):
            for q in range(-j2, j2 + 1, 2):
                c_delta[(j2, q)] = Fr(j2 + 1)
        assert x_exact(c_delta) == Fr(1, 2)
    print("[2] exact delta limit on symmetric diamond |q| <= 2j: x = 1/2")

    # 3. Series k=2 of bare Wilson still preserves theta <-> alpha symmetry (x = 1/2),
    #    because int dV exp(beta Re tr((I+U)V)) depends only on the singular values
    #    {2|cos((alpha+-theta)/2)|} of I+U. At k=4 the symmetry breaks (x < 1/2),
    #    and parallel fusion w -> w^b keeps that non-1/2 value invariant.
    c_w4 = char_coeffs(4.0, 200, 16, 16)
    x_k2 = x_float(normalize(series_step(c_w4, 2)))
    assert abs(x_k2 - 0.5) < 1e-4, x_k2
    c_nw = normalize(series_step(c_w4, 4))
    x0 = x_float(c_nw)
    assert 0.45 < x0 < 0.49, x0
    for b in (2, 3):
        cb = ring_pow(c_nw, b, 16, 16)
        assert abs(x_float(cb) - x0) < 1e-5, (b, x_float(cb), x0)
    print(f"[3] k=2 Wilson still has x={x_k2:.6f}; parallel fusion holds non-1/2 x={x0:.6f}: ok")

    # 4. 4D weak-coupling Migdal-Kadanoff flow (k=4, b=4, beta0=4.0):
    #    SU(2) weakens linearly while U(1) stays nearly constant, driving x from 1/2 -> 0.
    c = char_coeffs(4.0, 200, 16, 16)
    xs = [x_float(c)]
    assert abs(xs[0] - 0.5) < 1e-4, xs[0]
    for _ in range(8):
        c = normalize(prune(ring_pow(series_step(c, 4), 4, 16, 16)))
        xs.append(x_float(c))
    assert all(xs[i + 1] <= xs[i] for i in range(len(xs) - 1)), xs
    assert xs[1] < 0.49 and xs[4] < 0.31 and xs[5] < 0.21 and xs[7] < 1e-3, xs
    print("[4] 4D MK flow (k=4, b=4, beta0=4.0): x =",
          " -> ".join(f"{v:.4f}" for v in xs[:8]))

    # 5. Strong-coupling flow collapses to trivial Haar disorder (W0 -> 0 or x -> 0/nan).
    c_sc = char_coeffs(0.75, 200, 8, 8)
    collapsed = False
    for _ in range(30):
        c_sc = normalize(prune(ring_pow(series_step(c_sc, 2), 2, 8, 8)))
        S2, S1, W0 = stiffness_float(c_sc)
        if abs(S2) + abs(S1) <= 1e-12 or abs(W0) <= 1e-12:
            collapsed = True
            break
    assert collapsed, "strong-coupling MK must collapse to Haar disorder"
    print("[5] strong-coupling MK (beta0=0.75, k=2, b=2): collapsed to Haar")
    print("OK")


if __name__ == "__main__":
    main()
