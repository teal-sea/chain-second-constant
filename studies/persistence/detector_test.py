"""One-copy difference. Compare epsilon = sign(c) with epsilon = -sign(c).
See README for the analytic reduction, normalization and physical resources.
M is the nontrivial 10 by 10 restriction; A also includes 10 inactive rows.
All probabilities refer to hypothetical draws in an extension of the model.
"""
from fractions import Fraction as Q


def dfact(n):
    r = 1
    while n > 1:
        r *= n
        n -= 2
    return r


def fact(n):
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r


def e_abs(a, b, c, d):
    """E[|c| x1^(2a) x2^(2b) x3^(2c) c^(2d)] as an exact multiple of 1/pi."""
    n = a + b + c
    beta = Q((1 << d) * fact(d) * dfact(2 * n + 1), dfact(2 * (d + n) + 3))
    return 4 * beta * Q(dfact(2 * a - 1) * dfact(2 * b - 1) * dfact(2 * c - 1), dfact(2 * n + 1))


E_X2 = e_abs(1, 0, 0, 0)                      # E[|c| x_1^2] = 4/(15 pi)
assert E_X2 == Q(4, 15) and e_abs(0, 0, 0, 0) == Q(4, 3)
assert Q(1, 3) * 2 * E_X2 == Q(8, 45)         # kappa = (sqrt2/pi) * 8/45

MON = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (0, 0, 0, 0)]
live = [(p, q, k) for p in range(5) for q in range(5) for k in range(3)
        if all((MON[p][i] + MON[q][i] + (i == k + 1)) % 2 == 0 for i in range(4))]
assert sorted(live) == [(1, 4, 0), (2, 4, 1), (3, 4, 2), (4, 1, 0), (4, 2, 1), (4, 3, 2)]

A = [[0] * 20 for _ in range(20)]
for p, q, k in live:
    for r, s in ((0, k + 1), (k + 1, 0)):
        A[4 * p + r][4 * q + s] = 1
B = [[0] * 20 for _ in range(20)]
for j in range(3):
    for u, v in (((4, 0), (j + 1, j + 1)), ((4, j + 1), (j + 1, 0))):
        B[4 * u[0] + u[1]][4 * v[0] + v[1]] = 1
        B[4 * v[0] + v[1]][4 * u[0] + u[1]] = 1
assert A == B and A == [list(x) for x in zip(*A)] and sum(map(sum, A)) == 12

coords = [(4, 0)] + [(p, q) for j in range(3) for p, q in
                     ((j + 1, j + 1), (4, j + 1), (j + 1, 0))]
pos = {cd: i for i, cd in enumerate(coords)}
assert len(coords) == 10 and len(set(coords)) == 10
M = [[A[4 * u[0] + u[1]][4 * v[0] + v[1]] for v in coords] for u in coords]


def mm(X, Y):
    m = len(Y[0])
    return [[sum(X[i][k] * Y[k][j] for k in range(len(Y))) for j in range(m)]
            for i in range(len(X))]


def charpoly(X):
    n = len(X)
    Mk, out = [[Q(i == j) for j in range(n)] for i in range(n)], []
    for k in range(1, n + 1):
        AM = mm(X, Mk)
        t = -sum(AM[i][i] for i in range(n)) / k
        out.append(t)
        Mk = [[AM[i][j] + (t if i == j else 0) for j in range(n)] for i in range(n)]
    return out


coef=[1]
for root_sq in (3,1,1,1,0):
    p=[0]*(len(coef)+2)
    for i,x in enumerate(coef):
        p[i]+=x; p[i+2]-=x*root_sq
    coef=p
assert coef==[1,0,-6,0,12,0,-10,0,3,0,0]
assert charpoly(M)==coef[1:]


def rref(X):
    n, m = len(X), len(X[0])
    R, piv, r = [[Q(x) for x in row] for row in X], [], 0
    for col in range(m):
        p = next((i for i in range(r, n) if R[i][col] != 0), None)
        if p is None:
            continue
        R[r], R[p] = R[p], R[r]
        f = R[r][col]
        R[r] = [x / f for x in R[r]]
        for i in range(n):
            if i != r and R[i][col] != 0:
                R[i] = [R[i][j] - R[i][col] * R[r][j] for j in range(m)]
        piv.append(col)
        r += 1
    bas = []
    for f in [c for c in range(m) if c not in piv]:
        v = [Q(0)] * m
        v[f] = Q(1)
        for i, col in enumerate(piv):
            v[col] = -R[i][f]
        bas.append(v)
    return piv, bas


piv, ker = rref(M)
assert len(piv) == 8 and len(ker) == 2        # rank 8, kernel exactly 2


def mvec(v):
    return [sum(M[i][j] * v[j] for j in range(10)) for i in range(10)]


assert all(all(x == 0 for x in mvec(v)) for v in ker)
d = [[Q(0)] * 10 for _ in range(2)]
d[0][pos[(1, 1)]], d[0][pos[(2, 2)]] = Q(1), Q(-1)
d[1][pos[(1, 1)]], d[1][pos[(3, 3)]] = Q(1), Q(-1)
assert all(all(x == 0 for x in mvec(v)) for v in d)   # kernel = span{|11>-|22>,|11>-|33>}


def mvec3(v):
    return [(sum(M[i][j] * v[j][0] for j in range(10)),
             sum(M[i][j] * v[j][1] for j in range(10))) for i in range(10)]


def z3(items):
    v = [(0, 0)] * 10
    for cd, t in items:
        v[pos[cd]] = t
    return v


star = [(4, 0), (1, 1), (2, 2), (3, 3)]
vp = z3([(star[0], (0, 1))] + [(s, (1, 0)) for s in star[1:]])
vm = z3([(star[0], (0, -1))] + [(s, (1, 0)) for s in star[1:]])
assert mvec3(vp) == [(3 * b, a) for a, b in vp]        # sqrt3 * v
assert mvec3(vm) == [(-3 * b, -a) for a, b in vm]      # -sqrt3 * v
for j in range(3):
    u = z3([((4, j + 1), (1, 0)), ((j + 1, 0), (1, 0))])
    w = z3([((4, j + 1), (1, 0)), ((j + 1, 0), (-1, 0))])
    assert mvec3(u) == u and mvec3(w) == [(-a, -b) for a, b in w]   # +1, -1 x3

# At fixed |c|, average the odd part over both lifts and the six axis directions.
# Degree <=3 in axis components, so +/- coordinate axes match all needed moments.
# Omit the fixed amplitude sqrt(2/3) (plane) or 1/sqrt(3) (singlet).
def compare(t,r,rule):
    assert t*t+r*r==1
    delta=[[Q(0)]*20 for _ in range(20)]
    for lift in (-1,1):
        c=t*lift
        for k in (1,2,3):
            for h in (-1,1):
                x=[h*r*(j==k) for j in (1,2,3)]
                a=[c]+x+[1]
                for e in (-1,1):
                    # Probability difference (chosen law - coin) times two.
                    weight=e*rule(lift)
                    q=[c]+[e*z for z in x]
                    v=[u*z for u in a for z in q]
                    assert (2*sum(u*u for u in a[:-1])+a[-1]**2)/Q(3)==sum(z*z for z in q)==1
                    for i,u in enumerate(v):
                        if u:
                            for j,z in enumerate(v):delta[i][j]+=weight*u*z/12
    return delta
for t,r in [(Q(3,5),Q(4,5)),(Q(5,13),Q(12,13))]:
    for law in [1,-1,0,Q(1,2)]:
        dlt=compare(t,r,lambda h: law*h)
        assert dlt==[[2*law*t*r*r*z/3 for z in row] for row in A], 'trace law mismatch'
    assert compare(t,r,lambda h:1)!=compare(t,r,lambda h:h)
assert len(rref(A)[1])==12 and 12+(36-20)==28
assert sum(mm(M,M)[i][i] for i in range(10))==12
assert len([i for i in range(20) if any(A[i])])==10
assert not any(A[i][j] for i in range(20) for j in range(20) if (i//4==4)==(j//4==4))
# sign(M) = P + H/sqrt(3); P contains the pairs and H the star.
H=[[v if i==0 or j==0 else 0 for j,v in enumerate(row)] for i,row in enumerate(M)]
P=[[v-w for v,w in zip(x,y)] for x,y in zip(M,H)]
assert mm(H,P)==mm(P,H)==[[0]*10 for _ in M]
assert mm(mm(H,H),H)==[[3*v for v in x] for x in H]
assert mm(mm(P,P),P)==P
def inner(X,Y):return sum(u*v for x,y in zip(X,Y) for u,v in zip(x,y))
# tr(sign(M) M) = a + b sqrt(3), gain = kappa (a+b sqrt(3))/4.
a,b=inner(P,M),Q(inner(H,M),3)
assert (a,b)==(6,2)
assert (a+3*b)==12
kappa=2*E_X2/3  # units sqrt(2)/pi
assert (kappa*a/4,kappa*b/4)==(Q(12,45),Q(4,45))
assert all(A[i][j]==0 for i in [0,16] for j in [0,16])  # plain return
print('rank 8; nullity 2 / 12 / 28 on dimensions 10 / 20 / 36')
print('trace norm = 8 sqrt(2)/(45 pi) * (6 + 2 sqrt(3))')
print('positive detector probabilities = 1/2 + C * 4 sqrt(2)(3+sqrt(3))/(45 pi)')
print('C = +1 positive, -1 negative, 0 coin; equal-prior success is the positive value')

from collections import defaultdict
# Dictionary value k denotes i**k with k in Z/4. Index order (left,right).
B=[{(0,0):0,(1,1):0},{(0,1):1,(1,0):1},{(0,1):2,(1,0):0},
   {(0,0):1,(1,1):3},{(2,2):0}]
def vector(i):
    return {u+v:(s+t)%4 for u,s in B[i//4].items() for v,t in B[i%4].items()}
# Every nonzero edge has one singlet and three two-dimensional vectors;
# omitting the common normalization 1/(2 sqrt(2)) cannot affect vanishing.
def reduce_slot(slot):
    acc=defaultdict(int)
    for i,row in enumerate(A):
        for j,k in enumerate(row):
            if not k:continue
            for u,s in vector(i).items():
                for v,t in vector(j).items():
                    if slot is not None:
                        if u[slot]!=v[slot]:continue
                        a=u[:slot]+u[slot+1:];b=v[:slot]+v[slot+1:]
                    else:a,b=u,v
                    phase=(s-t)%4
                    acc[a,b,phase%2]+=k*(1 if phase<2 else -1)
    return {k:v for k,v in acc.items() if v}
assert sum(z*z for z in reduce_slot(None).values())==8*12
assert [len(reduce_slot(i)) for i in range(4)]==[0,0,0,0], 'one physical deletion detected a difference'
print('four physical deletions: all zero differences; plane dephasing: zero')

# Check the rounded labels without using floats. Machin's identity follows
# from tan(4 atan(1/5))=120/119, tan(4 atan(1/5)-atan(1/239))=1.
def partial(t,n):return sum(Q((-1)**k,(2*k+1)*t**(2*k+1)) for k in range(n))
pl=16*partial(5,6)-4*partial(239,5)
ph=16*partial(5,5)-4*partial(239,6)
assert Q(31415,10000)<pl<ph<Q(31416,10000)
lo2,hi2,lo3,hi3=[Q(n,100000) for n in (141421,141422,173205,173206)]
assert lo2**2<2<hi2**2 and lo3**2<3<hi3**2
lo=kappa*lo2*(a+b*lo3)/(4*ph);hi=kappa*hi2*(a+b*hi3)/(4*pl)
assert Q(378,2000)<lo<hi<Q(379,2000)
assert Q(1377,2000)<Q(1,2)+lo<Q(1,2)+hi<Q(1379,2000)
assert Q(621,2000)<Q(1,2)-hi<Q(1,2)-lo<Q(623,2000)
print('rounded positive clicks per 100: 68.9, 31.1, 50.0 (model only)')
