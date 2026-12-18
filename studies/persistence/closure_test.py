#!/usr/bin/env python3
# Closure test for the analysis in README.md, at a28db8998bce5bd5ef11195c05f13c86cd9dac5c.
# Exact integer/rational work, stdlib only, no floats.
#
# Coordinates e0..e5 = 00,01,10,11,20,21. W = span(e0..e3) = plane (x) qubit,
# V = span(e4,e5) = singlet (x) qubit. A charged mode is X: V -> W, two stacked
# traceless 2x2 blocks on columns e4,e5: T has 6 parameters. On W the
# plane-qubit swap is e1 <-> e2; S = {v : v1 = v2} (dim 3), a = e1 - e2 spans
# the antisymmetric line A (dim 1), W = S + A.
# Q (charge +1 quartet, dim 4): A=[[p,q],[r,-p]], B=[[r,-p],[s,-r]]; rows 1
# and 2 are equal, so both output columns lie in S.
# D (doublet, dim 2), the Hilbert-Schmidt orthogonal complement in T:
#   F1 = (A=diag(1,-1), B=[[0,2],[0,0]]), F2 = (A=[[0,0],[-2,0]], B=diag(1,-1)).
# Below: Q + D = T (dim 6), Q orthogonal to D, Q and its adjoints generate sl(5); D and its adjoints generate sl(6).
#
# Upper bound, Q. Every X in Q has X a = 0 (a lies in W, X has only columns
# e4,e5) and a^T X = 0 (rows 1=2). X^T also satisfies both: X^T a = 0 because
# rows 1=2, and a^T X^T = (X a)^T = 0. Brackets preserve M a = 0 and a^T M = 0,
# so the closure lies in {M : M a = 0, a^T M = 0}. In the basis (a,U), U=S+V,
# these are [[0,0],[0,N]] with N in gl(5); traceless gives sl(5), dim 24. The
# closure is not smaller: the exact rank check reaches 24, so equality holds.
#
# Upper bound, Q with G or Z. G=diag(1,1,1,1,-2,-2) is the brief's G scaled by
# 3 (scaling changes no closure); Z=(2 SWAP - I4) + 0_2. Both are diagonal in
# the basis (a,S,V): G=(1,1,-2), Z=(-3,1,0) on (a,S,V). Neither mixes a with U
# and sl(5) has zero a-row and a-column, so the closure stays block diagonal in
# a + U: contained in gl(1)+gl(5), traceless, dim 25. Write E=diag(1,-I_5/5),
# h=G-E=diag(0,6/5 on S,-9/5 on V) in sl(5). Then Z = -3E + h/3. Hence
# span{sl(5),G,Z} = span{sl(5),E} has dim 25. The two neutrals are independent
# matrices (rank 2) but add only one dimension, and Z lies in the closure with
# G alone. No eight-dimensional bracket-closed space contains these generators and adjoints.
#
# Upper bound, D. Generators are traceless and brackets preserve trace, so the
# closure lies in sl(6), dim 35. D has a^T F1 != 0 and a^T F2 != 0, so D^T does
# not kill a; the row-kernel bound that gave sl(5) is lost, and no smaller
# invariant subspace appears (the exact rank reaches 35). G and Z are traceless,
# hence already in sl(6) once the D closure reaches 35.
#
# Lower bounds: the closure algorithm spans iterated brackets. All matrices are
# real and all structure constants are rational, so the complex Lie closure is
# the complexification with the same dimension. Two primes only
# detect independence while growing the basis; the final dimension is the exact
# rational rank. The computed space sits inside the proved upper-bound space,
# so equality of dimensions identifies the closure. Smaller comparison
# (W=C^2, V=C): an S-valued charged mode closes to sl(2) (dim 3) with A inert;
# two modes touching A close to sl(3) (dim 8). No projection, no gauge ID.

from fractions import Fraction

P1, P2 = 1000000007, 998244353

def mat(d, n=6):
    m = [0]*(n*n)
    for (i,j),v in d.items():
        m[i*n+j] = v
    return tuple(m)

def off(a,b,c,d,e,f):
    return mat({(0,4):a,(0,5):b,(1,4):c,(1,5):-a,
                (2,4):d,(2,5):e,(3,4):f,(3,5):-d})

Q = [off(1,0,0,0,-1,0), off(0,1,0,0,0,0), off(0,0,1,1,0,0), off(0,0,0,0,0,1)]
D = [off(1,0,0,0,2,0), off(0,0,-2,1,0,0)]
G = mat({(i,i): (1 if i < 4 else -2) for i in range(6)})
Z = mat({(0,0):1,(1,1):-1,(2,2):-1,(3,3):1,(1,2):2,(2,1):2})
AV = (0,1,-1,0,0,0)

def adj(M, n=6):
    return tuple(M[j*n+i] for i in range(n) for j in range(n))

def mul(A,B,n):
    C = [0]*(n*n)
    for i in range(n):
        for k in range(n):
            a = A[i*n+k]
            if a:
                for j in range(n):
                    C[i*n+j] += a*B[k*n+j]
    return C

def br(A,B,n=6):
    C, E = mul(A,B,n), mul(B,A,n)
    return tuple(C[i]-E[i] for i in range(n*n))

def tr(M, n=6):
    return sum(M[i*n+i] for i in range(n))

def ip(A,B):
    return sum(x*y for x,y in zip(A,B))

def mv(M,v,n=6):
    return tuple(sum(M[i*n+j]*v[j] for j in range(n)) for i in range(n))

def arow(M):
    return tuple(sum(AV[i]*M[i*6+j] for i in range(6)) for j in range(6))

def red(v,e,p,n):
    v = [x % p for x in v]
    for k,row in e:
        c = v[k]
        if c:
            v = [(v[j]-c*row[j]) % p for j in range(n*n)]
    return v

def addm(v,e,p,n):
    v = red(v,e,p,n)
    for k in range(n*n):
        if v[k]:
            iv = pow(v[k], p-2, p)
            e.append((k, [(x*iv) % p for x in v]))
            e.sort()
            return True
    return False

def rankq(rows, n):
    A = [[Fraction(x) for x in r] for r in rows]
    r = 0
    for c in range(n*n):
        p = None
        for i in range(r, len(A)):
            if A[i][c]:
                p = i
                break
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        q = A[r][c]
        for i in range(len(A)):
            if i != r and A[i][c]:
                f = A[i][c]/q
                for j in range(c, n*n):
                    A[i][j] -= f*A[r][j]
        r += 1
        if r == len(A):
            break
    return r

def closure(gens, n=6):
    e1, e2, B = [], [], []
    def add(v):
        x = addm(v, e1, P1, n)
        y = addm(v, e2, P2, n)
        if x or y:
            B.append(v)
    for g in gens:
        add(g)
    i = 0
    while i < len(B):
        for j in range(i):
            add(br(B[i], B[j], n))
        i += 1
    return B

def mk(gens, n=6):
    B = closure(gens, n)
    return B, rankq(B, n)

BQ, dQ = mk(Q + [adj(X) for X in Q])
BD, dD = mk(D + [adj(X) for X in D])
BG, dG = mk(Q + [adj(X) for X in Q] + [G])
BGZ, dGZ = mk(Q + [adj(X) for X in Q] + [G, Z])
print("dims Q=%d D=%d QG=%d QGZ=%d" % (dQ, dD, dG, dGZ))

assert all(tr(X) == 0 for X in Q + D)
assert rankq(Q + D, 6) == 6
assert len(Q + D) == 6
assert all(ip(X,Y) == 0 for X in Q for Y in D)
assert all(X[6+j] == X[12+j] for X in Q for j in range(6))

assert dQ == 24 and len(BQ) == dQ
assert all(mv(M, AV) == (0,)*6 and arow(M) == (0,)*6 for M in BQ)
assert dD == 35 and len(BD) == dD
assert all(tr(M) == 0 for M in BD)

assert tr(G) == 0 and tr(Z) == 0
assert rankq([G,Z], 6) == 2
assert br(G, Z) == (0,)*36
assert all(br(G, X) == tuple(3*y for y in X) for X in Q)
assert all(br(Z, X) == X for X in Q)

assert dG == 25 and dGZ == 25
assert len(BG) == len(BGZ)          # Z is in the closure with Q and G alone
SEL = Q + D + [G, Z]
assert rankq(SEL, 6) == 8           # 4 + 2 positively charged directions and 2 neutrals, before adjoints
assert dD == 35 and all(tr(M) == 0 for M in SEL)  # D closure is sl(6), no isolation

# Smaller comparison: W=C^2 (e0,e1), V=C (e2), a=e1.
s0 = mat({(0,2):1}, 3)
s1 = mat({(1,2):1}, 3)
assert mk([s0, adj(s0,3)], 3)[1] == 3
assert mk([s0, s1, adj(s0,3), adj(s1,3)], 3)[1] == 8
print("small dims Qlike=3 Dlike=8")
print("OK")

# Grade every generated matrix under the actual G (here coded as 3G).
def grades(B):
 parts={g:[] for g in (0,1,-1)}
 for X in B:
  hit=[g for g in parts if br(G,X)==tuple(3*g*y for y in X)]
  assert len(hit)==1;parts[hit[0]].append(X)
 return tuple(rankq(parts[g],6) for g in (0,1,-1))
assert all(M[6*i+4]+M[6*(i+1)+5]==0 for M in Q+D for i in (0,2))
assert all( (M[6*i+j]==0) for M in Q+D for i in range(6) for j in range(6) if i>=4 or j<4 )
for B,expected in [(BQ,(12,6,6)),(BG,(13,6,6)),(BGZ,(13,6,6)),(BD,(19,8,8))]:
 assert grades(B)==expected;print('graded neutral / + / -',grades(B))
assert rankq(BQ+[Z],6)==25 and rankq(BG+[Z],6)==25
assert rankq(BD+[G,Z],6)==35
assert rankq(Q+D+[G,Z]+[br(Z,D[0])],6)==9
assert rankq(Q+D+[G,Z]+[adj(m) for m in Q+D],6)==14
print('Z adds exactly one to quartet alone; Z on doublet escapes even the 8-direction truncation without adjoints')

# On a traceless 2x2 block M, traceless(sigma_i M)=[sigma_i,M]/2.
# Thus the traceless projection of Z X represents K X. Check membership,
# without using the projected action when generating actual brackets.
def compressed(X):
    z=mul(Z,X,6)
    for i in (0,2):
        c=Fraction(z[6*i+4]+z[6*(i+1)+5],2)
        z[6*i+4]-=c; z[6*(i+1)+5]-=c
    return tuple(z)
assert all(compressed(X)==X for X in Q)
assert all(compressed(X)==tuple(-2*x for x in X) for X in D), 'doublet not in K=-2'
assert mk(Q+[adj(X) for X in Q]+[Z])[1]==25
assert mk(SEL+[adj(X) for X in Q+D])[1]==35
print('K eigenspaces match input generators; 14 selected directions generate 35')
