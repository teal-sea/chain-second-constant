#!/usr/bin/env python3
"""Exact verification: charged-endpoint / oriented-holonomy probe.

Part A: the five left Weyl multiplets (dim, m=6Y) as a charge multiset, the
antisymmetrized loop character A = chi(z) - chi(1/z), the claimed
factorization, and reversal / mirror / averaging / quotient-descent /
intensity controls. Part B: rank-2 Bell links embedded in qutrit supports
under a FIXED P3. Stdlib only, exact arithmetic (int, Fraction, Z[i]).
Run: python3 -I -B probe_test.py
"""
from fractions import Fraction as Fr
FAIL = []
N = []
def check(n, ok, d=""):
    print(("PASS " if ok else "FAIL ") + n + ("  | " + d if d else ""))
    N.append(1)
    if not ok: FAIL.append(n)
# ---------------- Part A: Laurent polynomials over Z ----------------
def pmul(p, q):
    r = {}
    for a, ca in p.items():
        for b, cb in q.items(): r[a + b] = r.get(a + b, 0) + ca * cb
    return {e: c for e, c in r.items() if c}
def ppow(p, n):
    r = {0: 1}
    for _ in range(n): r = pmul(r, p)
    return r
def padd(p, q):
    r = dict(p)
    for e, c in q.items(): r[e] = r.get(e, 0) + c
    return {e: c for e, c in r.items() if c}
def pscale(p, k): return {e: c * k for e, c in p.items() if c * k}
def prev(p): return {-e: c for e, c in p.items()}
def chi(reps):
    c = {}
    for d, m in reps: c[m] = c.get(m, 0) + d
    return c
def anti(c):
    return {k: c.get(k, 0) - c.get(-k, 0)
            for k in set(c) | {-k for k in c} if c.get(k, 0) - c.get(-k, 0)}
def pstr(p): return " ".join("%s%d z^%d" % ("+" if c > 0 else "-", abs(c), e) for e, c in sorted(p.items()))
IP = {0: (1, 0), 1: (0, 1), 2: (-1, 0), 3: (0, -1)}
def ev(p):
    re = im = 0
    for e, c in p.items():
        r, i = IP[e % 4]; re += c * r; im += c * i
    return re, im
def mom(p, k): return sum(c * e ** k for e, c in p.items())
REPS = [(6, 1), (3, 2), (3, -4), (2, -3), (1, 6)]
C, A = chi(REPS), anti(chi(REPS))
RHS = pmul(ppow({0: 1, -2: -1}, 3), ppow({0: 1, 3: -1}, 2))
print("chi:", pstr(C)); print("A  :", pstr(A))
check("A == (1-z^-2)^3 (1-z^3)^2 exactly", A == RHS, "degrees %d..%d, %d terms" % (min(A), max(A), len(A)))
check("equal at central z=i", ev(A) == ev(RHS), "A(i)=%di" % ev(A)[1])
check("normalized Im chi(i) = 8/15", ev(C) == (-1, 8))
check("zero at z=1 to order exactly 5", all(mom(A, k) == 0 for k in range(5)) and mom(A, 5), "m5=%d" % mom(A, 5))
check("reversal control A(1/z) = -A(z)", prev(A) == pscale(A, -1))
check("mirror control m->-m sends A to -A", anti(chi([(d, -m) for d, m in REPS])) == pscale(A, -1))
E = {e: Fr(C.get(e, 0) + C.get(-e, 0), 2) for e in set(C) | {-k for k in C}}
check("averaging: even part is reversal-even, E(1)=15", sum(E.values()) == 15
      and all(E.get(e, 0) == E.get(-e, 0) for e in E))
check("no constant term, A(1)=0", A.get(0, 0) == 0 and sum(A.values()) == 0)
TRI = [1, -1, -1, 0, 0]
check("triality == 6Y mod 3", all((t - m) % 3 == 0 for t, (d, m) in zip(TRI, REPS)),
      "6Y mod 3 = %s" % [m % 3 for d, m in REPS])
# Test the whole quotient generator, not triality alone.
weak = [1, 0, 0, 1, 0]
residues = [(2*t + 3*j + m) % 6 for t, j, (_, m) in zip(TRI, weak, REPS)]
check("all five descend through the diagonal Z6", residues == [0]*5)
check("wrong charge fails descent", (2 + 3 + 2) % 6 == 1)
check("first odd moment of chi", [mom(C,k) for k in (1,3,5)] == [0,0,4320])
check("mirror pair has no odd part", not anti(padd(C, prev(C))))
check("omit any multiplet", all(anti(chi(REPS[:j]+REPS[j+1:])) != RHS for j in range(len(REPS))))
check("phase-reference probabilities", [(1+Fr(im,15))/2 for im in (ev(C)[1],ev(prev(C))[1])] == [Fr(23,30),Fr(7,30)])
# Full fourth-root orbit. Gaussian integers represented as pairs.
# P3 fixed, each projected coefficient omits 1/(2 sqrt(3)).
from itertools import permutations, product
from collections import Counter
def mul(x,y):
    a,b=x; c,d=y
    return a*c-b*d, a*d+b*c
def gram(x,y): return mul(x,(y[0],-y[1]))
def norm2(v): return sum(x*x+y*y for x,y in v)
def det2(v):
    a,b=mul(v[0],v[3]); c,d=mul(v[1],v[2]); return (a-c)**2+(b-d)**2
def join(x,y):
    return [mul(x[2+i],y[2+j]) if x[i]==y[j] else (0,0) for i,j in product(range(2),repeat=2)]
links=[(a,b,w,v) for a,b in permutations(range(3),2) for w,v in product(IP.values(),repeat=2)]
x=(0,1,IP[0],IP[0]);y=(1,2,IP[0],IP[0]);aligned=join(x,x);skew=join(x,y)
check("aligned p=1/6, Bell",aligned==[IP[0],(0,0),(0,0),IP[0]] and Fr(norm2(aligned),12)==Fr(1,6))
check("shifted p=1/12, product",skew==[(0,0),(0,0),IP[0],(0,0)] and Fr(norm2(skew),12)==Fr(1,12))
full=[(k,k,i,j,m,m) for k in range(3) for i,j in product(range(2),repeat=2)
      for m in range(2) if aligned[2*i+j]!=(0,0)]
check("full projector and spectator",len(set(full))==12 and len(full)*Fr(1,12)==1)
V=[join(a,b) for a,b in product(links,repeat=2)]
count=Counter((norm2(v),det2(v)) for v in V)
check("ordered orbit pairs", count=={(2,1):3072,(1,0):6144})
D=sum(norm2(v) for v in V)
check("mean p=1/9, half of successes Bell", Fr(D,12*len(V))==Fr(1,9) and Fr(2*count[2,1],D)==Fr(1,2))
check("all labels forgotten: I/4",all(tuple(sum(gram(v[i],v[j])[a] for v in V) for a in range(2)) ==
      (D//4 if i==j else 0,0) for i,j in product(range(4),repeat=2)) and D%4==0)
def move(x,u): return (u[x[0]],u[x[1]],*x[2:])
check("simultaneous qutrit permutation", all(join(move(a,u),move(b,u))==join(a,b)
      for a,b,u in product(links,links,permutations(range(3)))))
print("\n%d failed of %d checks" % (len(FAIL), len(N)))
if FAIL: print("FAILED:", FAIL)
raise SystemExit(1 if FAIL else 0)
