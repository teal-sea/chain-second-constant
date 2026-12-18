"""Charge +1 on 6x6 matrices: K, the Haar radial coefficient and a sign test.
Only the K-block is multiplied by the coefficient. Charge -1 follows by adjoint.
"""
from fractions import Fraction

# ----------------------------------------------------------------- exact numbers
class G:  # Gaussian rational a+bi
    __slots__ = ("re", "im")
    def __init__(self, re, im=0):
        self.re = Fraction(re); self.im = Fraction(im)
    def __add__(s, o):
        o = _g(o); return G(s.re + o.re, s.im + o.im)
    __radd__ = __add__
    def __neg__(s): return G(-s.re, -s.im)
    def __sub__(s, o):
        o = _g(o); return G(s.re - o.re, s.im - o.im)
    def __mul__(s, o):
        o = _g(o)
        return G(s.re * o.re - s.im * o.im, s.re * o.im + s.im * o.re)
    __rmul__ = __mul__
    def __eq__(s, o):
        o = _g(o); return s.re == o.re and s.im == o.im
    def __repr__(s): return f"G({s.re},{s.im})"

def _g(x):
    if isinstance(x, G):    return x
    if isinstance(x, tuple): return G(*x)
    return G(x)

def z(): return G(0)
def one(): return G(1)

# ----------------------------------------------------------------- matrices over G
def E(n):   return [[G(1) if i == j else G(0) for j in range(n)] for i in range(n)]
def ma(A, B): return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]
def sm(s, A):
    s = _g(s); return [[s * A[i][j] for j in range(len(A[0]))] for i in range(len(A))]
def mm(A, B):
    n, k, m = len(A), len(B), len(B[0])
    C = [[G(0) for _ in range(m)] for _ in range(n)]
    for i in range(n):
        for j in range(m):
            acc = G(0)
            for p in range(k):
                acc = acc + A[i][p] * B[p][j]
            C[i][j] = acc
    return C
def tr(A):
    acc = G(0)
    for i in range(len(A)):
        acc = acc + A[i][i]
    return acc
def adj(A):  # conjugate transpose
    return [[G(A[j][i].re, -A[j][i].im) for j in range(len(A))] for i in range(len(A[0]))]

def meq(A, B):
    return all(A[i][j] == B[i][j] for i in range(len(A)) for j in range(len(A[0])))

# ----------------------------------------------------------------- Pauli, eps, J, K
s1 = [[G(0), G(1)], [G(1), G(0)]]
s2 = [[G(0), G(0, -1)], [G(0, 1), G(0)]]
s3 = [[G(1), G(0)], [G(0), G(-1)]]
SIG = [None, s1, s2, s3]

def eps(i, a, b):
    if (i, a, b) in {(1, 2, 3), (2, 3, 1), (3, 1, 2)}:  return 1
    if (i, a, b) in {(1, 3, 2), (3, 2, 1), (2, 1, 3)}:  return -1
    return 0

J = [None] + [[[G(0, -eps(k, a, b)) for b in range(1, 4)] for a in range(1, 4)] for k in range(1, 4)]

def K_matrix():  # K = sum_k sigma_k (ox) J_k on plane(ox)vector, index (plane,vec)->(plane,vec)
    Km = [[G(0) for _ in range(6)] for _ in range(6)]
    for p in range(2):
        for q in range(2):
            for i in range(3):
                for j in range(3):
                    acc = G(0)
                    for k in range(1, 4):
                        acc = acc + SIG[k][p][q] * J[k][i][j]
                    Km[p * 3 + i][q * 3 + j] = acc
    return Km

def M_matrix():  # M[(a,i),(b,j)] = sum_k (sigma_k)_{ab} eps_{ikj}
    Mm = [[G(0) for _ in range(6)] for _ in range(6)]
    for p in range(2):
        for q in range(2):
            for i in range(3):
                for j in range(3):
                    acc = G(0)
                    for k in range(1, 4):
                        acc = acc + SIG[k][p][q] * G(eps(i + 1, k, j + 1))
                    Mm[p * 3 + i][q * 3 + j] = acc
    return Mm

# ----------------------------------------------------------------- exact trig integrator
# Laurent poly in z=e^{it}: dict{power: G}.  integrate over a,b in {0,pi/2,pi}.
sin_t  = {1: G(0, Fraction(-1, 2)), -1: G(0, Fraction(1, 2))}
sin2t  = {2: G(0, Fraction(-1, 2)), -2: G(0, Fraction(1, 2))}
cos_t  = {1: G(Fraction(1, 2)), -1: G(Fraction(1, 2))}
cos2t  = {2: G(Fraction(1, 2)), -2: G(Fraction(1, 2))}

def lmul(a, b):
    r = {}
    for p, cp in a.items():
        for q, cq in b.items():
            r[p + q] = r.get(p + q, G(0)) + cp * cq
    return {k: v for k, v in r.items() if not (v.re == 0 and v.im == 0)}
def ladd(a, b):
    r = dict(a)
    for q, cq in b.items():
        r[q] = r.get(q, G(0)) + cq
    return {k: v for k, v in r.items() if not (v.re == 0 and v.im == 0)}

ZP = {0: G(1), 1: G(0, 1), 2: G(-1)}          # z at 0, pi/2, pi
def zpow(base, p):
    if p >= 0:
        r = G(1)
        for _ in range(p): r = r * base
        return r
    b = G(base.re, -base.im)                   # 1/base for units
    r = G(1)
    for _ in range(-p): r = r * b
    return r
LEN = {(0, 0): (0, 0), (0, 1): (0, Fraction(1, 2)), (0, 2): (0, 1),
       (1, 1): (0, 0), (1, 2): (0, Fraction(1, 2)), (2, 2): (0, 0)}

def integrate(poly, a, b):
    """return (r, pc): value = r + pc*pi, exact in G for r,pc."""
    r = G(0); pc = G(0)
    Lr, Lp = LEN[(a, b)]
    for p, c in poly.items():
        if p == 0:
            r = r + c * G(Lr)
            pc = pc + c * G(Lp)
            continue
        za = zpow(ZP[a], p); zb = zpow(ZP[b], p)
        inv_ip = G(0, -Fraction(1, p))          # 1/(i p)
        r = r + c * (zb - za) * inv_ip
    return r, pc

def rval(pair, tag):
    r, pc = pair
    assert pc.re == 0 and pc.im == 0, f"{tag}: unexpected pi term {pc}"
    assert r.im == 0, f"{tag}: non-real {r}"
    return r.re

# ----------------------------------------------------------------- checks
def check_K():
    Km = K_matrix()
    assert tr(Km) == G(0), "trace K must vanish (4*(1)+2*(-2))"
    K2 = mm(Km, Km)
    # K^2 + K - 2 I = 0  (minimal polynomial (L-1)(L+2))
    resid = ma(ma(K2, Km), sm(G(-2), E(6)))
    for i in range(6):
        for j in range(6):
            assert resid[i][j] == G(0), f"K^2+K-2I !=0 at {i},{j}: {resid[i][j]}"
    # projector onto the +1 eigenspace: P=(K+2I)/3 ; mult(1)=trace(P)
    P1 = sm(G(Fraction(1, 3)), ma(Km, sm(G(2), E(6))))
    m1 = tr(P1)
    assert m1 == G(4), f"mult(+1)={m1} expected 4 (j=3/2)"
    m2 = tr(ma(E(6), sm(G(-1), P1)))
    assert m2 == G(2), f"mult(-2)={m2} expected 2 (j=1/2)"
    return Km

def check_M_equals_iK():
    assert meq(M_matrix(), sm(G(0, -1), K_matrix())), "M must equal -i K"

def j_positive():
    s3 = lmul(lmul(sin_t, sin_t), sin_t)     # sin^3 t
    P = lmul(s3, sin2t)                       # sin^3 t sin2t
    A = rval(integrate(P, 0, 1), "A=int_0^{pi/2}")
    B = rval(integrate(P, 1, 2), "B=int_{pi/2}^{pi}")
    assert A == Fraction(2, 5), f"A={A}"
    assert B == Fraction(-2, 5), f"B={B}"
    Jpos = -A + B                            # -sin2t on c>0, +sin2t on c<0
    Jop = A - B                              # opposite prescription (signs swap)
    return Jpos, Jop

def check_transfer():
    Km = K_matrix()
    Jpos, Jop = j_positive()
    # S := (i/3) J M = (J/3) K ;  T = (2/pi) S
    S = sm(G(0, Fraction(1, 3)) * G(Jpos), M_matrix())
    assert meq(S, sm(G(Fraction(Jpos, 3)), Km)), "S = (J/3) K"
    coeff = 2 * Fraction(Jpos, 3)            # T|sl2 = coeff * K / pi
    assert coeff == Fraction(-8, 15), f"coeff={coeff}"
    Sopp = sm(G(0, Fraction(1, 3)) * G(Jop), M_matrix())
    assert meq(Sopp, sm(G(Fraction(Jop, 3)), Km)), "S_opp = (J_opp/3) K"
    assert Fraction(Jop, 3) == Fraction(4, 15), "opposite flips sign"
    return coeff

check_K()
check_M_equals_iK()

# Direct 6x6 conjugation, axes ±e_j integrate angular monomials of degree <=3.
F=Fraction
c,s=F(3,5),F(4,5)
def kron(A,B):return [[a*b for a in row for b in br] for row in A for br in B]
def zero(n,m):return [[G(0) for _ in range(m)] for _ in range(n)]
def unit(n,i,j):
 a=zero(n,n);a[i][j]=G(1);return a
def charge(a,i):return kron(unit(3,a,2), E(2) if i==3 else SIG[i+1])
for law in (1,-1,0):
 ws=[]
 for h in (1,-1):
  for ax in SIG[1:]:
   for sign in (-1,1):
    V=ma(sm(h*c,E(2)),sm(G(0,sign*s),ax));D=unit(3,2,2)
    for i in range(2):D[i][:2]=V[i][:]
    for branch in ((h*law,) if law else (1,-1)):
     W=kron(D,V if branch==1 else adj(V));assert meq(mm(W,adj(W)),E(6)); ws.append(W)
 K=K_matrix();factor=F(-2,3)*law*c*s*s
 for a in range(2):
  for i in range(4):
   X=charge(a,i);B=zero(6,6);pred=zero(6,6)
   for W in ws:B=ma(B,mm(mm(W,X),adj(W)))
   if i!=3:
    for j in range(6):pred=ma(pred,sm(factor*K[j][3*a+i],charge(j//3,j%3)))
   assert meq(sm(F(1,len(ws)),B),pred), (law,a,i)
 print('full conjugation at fixed radius, 8 matrix directions, branch law',law,'factor',factor)
# pi E[|c|(1-c²)] = 4 integral_0^1 c (1-c²)^(3/2) dc=4/5
w=4*F(1,2)*F(2,5);coeff=-F(2,3)*w; assert coeff==check_transfer()
assert (coeff,-2*coeff)==(F(-8,15),F(16,15))
assert 4*coeff+2*(-2*coeff)==0
neutral_trace=2+F(2,3)+5*F(1,6)-3*F(1,6)
assert 2+1+5+3+9+2*(4+2+2)==36
assert neutral_trace/36==(F(1,4)+4*F(1,8))/9==F(1,12)
assert (16*F(5,64)-8*F(1,8)+F(1,4))/9==F(1,18)
print('multiples of 1/pi',coeff,-2*coeff,'ratio',abs(-2*coeff/coeff),'plain return split, spin one',neutral_trace/36,F(1,18))
