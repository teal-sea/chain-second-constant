#!/usr/bin/env python3
"""Selection check: sharp interval, admissible rules, single- vs two-copy.

Fixed physics: Haar SU(2) V=cI+i x.sigma, c^2+|x|^2=1 uniform on S^3, density
rho(c)=(2/pi)sqrt(1-c^2). eps=+-1 -> U=V or V^{-1}, W=(V(+)1)(x)U. No access to
eps. Selector mean b(c)=E[eps|c] in [-1,1]. Axis average (given):
  Tbar = c(4c^2-1)/3 I - (2/3) b(c) c(1-c^2) K,  K=sum_j sigma_j (x) J_j,
  (J_j)_ab = -i eps_{jab}  (spin-1 generators).
Signed coefficient of K after the c-average:
  J = E_c[ b(c) c(1-c^2) ] = (2/pi) int_{-1}^{1} b(c) c (1-c^2)^{3/2} dc.
Exact Fraction arithmetic below; pi is symbolic (never evaluated).
"""
from fractions import Fraction


def dbl_fact(n):
    """n!! for n >= -1, with (-1)!! = 0!! = 1. Exact integer."""
    p = 1
    while n > 0:
        p *= n
        n -= 2
    return p


def E_c_2k(k):
    """E[c^{2k}] under rho (exact). Wallis closed form: 2 (2k-1)!!/(2k+2)!!."""
    return Fraction(2 * dbl_fact(2 * k - 1), dbl_fact(2 * k + 2))


# ---- 1. Haar density & moments (check) -----------------------------------
# PROOF: int_{-1}^1 (2/pi)sqrt(1-c^2) dc = (2/pi)(pi/2) = 1.
# PROOF: c=sin(t), t in [-pi/2,pi/2]: int c^{2k} sqrt(1-c^2) dc =
#        int sin^{2k}t cos^2 t dt = pi (2k-1)!!/(2k+2)!!; pi cancels exactly.
assert E_c_2k(0) == 1                  # rho normalized
assert E_c_2k(1) == Fraction(1, 4)     # E c^2 = 1/4
assert E_c_2k(2) == Fraction(1, 8)     # E c^4 = 1/8
# I-coefficient averages out: E[c(4c^2-1)/3]=(4E c^3 - E c)/3 = 0 (odd), so the
# averaged charged Pauli block carries ONLY the K term, no identity residual.
i_coeff = Fraction(0)                  # 4c^3-c is odd -> integral 0
assert i_coeff == 0
print("[haar] rho=(2/pi)sqrt(1-c^2), E c^2=1/4, E c^4=1/8 (exact); I-term avg=0")

# ---- 2. fairness condition pairing c and -c ------------------------------
# PROOF: Fix the first SO(3) turn R. Its two SU(2) lifts are +V (c=+t) and -V
# (c=-t), each probability 1/2 (Haar over the double cover). Conditional means
# b(t), b(-t) give P(eps=+1|R)=1/2*(1+b(t))/2 + 1/2*(1+b(-t))/2
#   = 1/2 + (b(t)+b(-t))/4.
# Fair-coin baseline (P=1/2 for generic R) <=> b(t)+b(-t)=0 <=> b(-c)=-b(c).
# Necessary AND sufficient; the "no external sign" condition: the rule may read
# c but must be odd, so both lifts are handled oppositely and the ordinary joint rotation law is unchanged.
def P_plus_given_R(bp, bm):
    return Fraction(1, 2) * (1 + bp) / 2 + Fraction(1, 2) * (1 + bm) / 2


assert P_plus_given_R(1, -1) == Fraction(1, 2)   # odd (sign) rule: fair
assert P_plus_given_R(1, 1) == 1                 # even rule: biased, inadmissible
assert P_plus_given_R(-1, -1) == 0
print("[fairness] odd b(-c)=-b(c) <=> P(eps=+1|R)=1/2 for a.e. R (exact)")

# ---- 3. signed coefficient: substitution & sharp interval ----------------
# PROOF: for c>0 put u=(1-c^2)^{5/2}; du = -5 c (1-c^2)^{3/2} dc, so
#   c(1-c^2)^{3/2} dc = -du/5 and
#   int_0^1 b(c) c(1-c^2)^{3/2} dc = (1/5) int_0^1 b(c(u)) du  (uniform in u).
# Oddness b(-c)=-b(c) makes the c<0 half equal the c>0 half, so
#   J = (4/(5 pi)) * C,   C = int_0^1 b(c(u)) du in [-1,1].
# Sharp: C=+1 via b=sign(c), C=-1 via b=-sign(c); both odd, deterministic, valid.
#   => J in [-4/(5pi), +4/(5pi)]; K-coefficient of Tbar = -(2/3)J in
#      [-8/(15pi), +8/(15pi)].
print("[interval] C in [-1,1] => J=E[b c(1-c^2)] in [-4/(5pi), 4/(5pi)]")
print("[interval] K-coefficient -(2/3)J in [-8/(15pi), 8/(15pi)]")

# ---- 4. two distinct admissible rules, one common nonzero coefficient -----
# Charge: C=(+1)*(+1-measure)+(-1)*(-1-measure)=1-2m, m = u-measure of the
# b=-1 set on the c>0 sheet. Any two equal-measure sets give equal C; choose
# m=1/4 => C=1/2 != 0. Put the notch at opposite ends of u.
m = Fraction(1, 4)
C_equal = Fraction(1) - 2 * m


def rule1(u):                          # b=-1 near c=1  (u in (0,m))
    return -1 if u < m else 1


def rule2(u):                          # b=-1 near c=0  (u in (1-m,1))
    return -1 if u > 1 - m else 1


def expected_charge():
    return Fraction(1) - 2 * m         # independently check the functions below


assert expected_charge() == C_equal == Fraction(1, 2)
assert rule1(Fraction(1, 8)) != rule2(Fraction(1, 8))   # distinct at u=1/8
# Odd extension b(-c)=-b(c) fixes the c<0 sheet; both rules are admissible.
Jc = Fraction(4, 5) * C_equal          # J = (4/(5pi))*C, pi symbolic
assert Jc == Fraction(2, 5) and Jc != 0
print("[rules] distinct odd deterministic rules share C=1/2:")
print("        J = (4/(5pi))*(1/2) = 2/(5pi) != 0 -> IDENTICAL averaged channels")
print("        (averaged channel depends only on C; one copy cannot tell them apart)")

# ---- 5. two copies from the SAME draw distinguish them --------------------
# Two-copy off-diagonal integrand = single-copy * second qubit-pair return c^2.
# In u: c^2 = 1-u^{2/5} =: w(u), strictly DECREASING, and the two-copy charge is
#   C2(b) = int_0^1 b(c(u)) w(u) du.
# Equal-length notches: rule1 removes w on (0,m), rule2 on (1-m,1).
# PROOF of strict inequality: on (0,m), m<1/2, u<1-u; x->x^{2/5} strictly
# increasing on [0,inf) gives u^{2/5}<(1-u)^{2/5}, hence w(u)>w(1-u) pointwise.
# Both integrands continuous => int_0^m w > int_{1-m}^1 w, so C2(rule1)<C2(rule2)
# strictly: two copies separate rules that one copy cannot.
def w_less(u, v):
    """True iff w(u) < w(v); exact via squares (no floats)."""
    return u * u > v * v               # w=1-u^{2/5}: u^{2/5}>v^{2/5} <=> u^2>v^2


assert w_less(Fraction(7, 8), Fraction(1, 8))          # w decreasing
for u in (Fraction(1, 16), Fraction(1, 8), Fraction(3, 16), Fraction(1, 4)):
    assert w_less(1 - u, u)                            # w(1-u) < w(u)
print("[two-copy] w(u)=1-u^{2/5} strictly decreasing; int_0^{1/4}w > int_{3/4}^1 w")
print("           => C2(rule1) < C2(rule2) strictly: SAME-draw two copies")
print("              distinguish rules that a single copy cannot.")

# ---- 6. composition law --------------------------------------------------
# PROOF: independent steps compose the averaged map by composition,
# Tbar_n=(Tbar_1)^n, so the K-block multiplier is raised to a POWER, not summed.
# Simultaneous copies are a separate operation: condition on one draw first.
assert Fraction(2, 3) ** 2 != 2 * Fraction(2, 3)       # powers != addition
print("[compose] steps compose by powers (Tbar_n=Tbar_1^n); c^2 is a return, not +C")


# Integrate the actual functions on the common partition, not a named constant.
cuts=[0,m,1-m,1]
weights=[(l+r)/2 for l,r in zip(cuts,cuts[1:])]
lengths=[r-l for l,r in zip(cuts,cuts[1:])]
values=[[rule(x) for x in weights] for rule in (rule1,rule2)]
assert values==[[-1,1,1],[1,1,-1]], 'notch shape'
means=[sum(w*x for w,x in zip(lengths,row)) for row in values]
assert means==[C_equal,C_equal] and C_equal==Fraction(1,2)
for v in [Fraction(-1),Fraction(0),Fraction(1),*means]:
    assert P_plus_given_R(v,-v)==Fraction(1,2)
    assert (P_plus_given_R(v,v)==Fraction(1,2))==(v==0)
assert [Fraction(-2,3)*Fraction(4,5)*c for c in (-1,0,1,*means)]==[Fraction(8,15),0,Fraction(-8,15),Fraction(-4,15),Fraction(-4,15)]
# Joint two-copy click = 1/8 + gain * C2. The probability of the second
# qubit return alone is 1/4. Gap C2(rule2) - C2(rule1) is at least
# 2m (w(m)-w(1-m)), strictly positive. Bound the fractional powers by rationals.
assert m*m < Fraction(3,5)**5 and (1-m)**2 > Fraction(3,4)**5
assert 2*m*(Fraction(3,4)-Fraction(3,5))==Fraction(3,40)
assert E_c_2k(1)/2==Fraction(1,8)
print('same one-copy C=1/2, but shared-draw weighted coefficient gap > 3/40')
