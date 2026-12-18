# Exact arithmetic audit

Independent finite checks for the proposed extension. No measured numbers enter the state construction. The comparison at the top is retrospective. The hypothetical two-route weights assume raw unnormalized maps and a balanced coherent arrangement. They are not event rates of the source theory.

Python 3, isolated, standard library. The 6 anomaly columns are color cubic, color mixed, weak mixed, gravitational mixed, abelian cubic, and doublet count. The unit is n = 6Y.

```python
from itertools import product
from collections import Counter
from fractions import Fraction as F
from math import comb
from decimal import Decimal as D, localcontext
with localcontext() as ctx:
 ctx.prec=42
 x=(D(17)/36)**2;print('count square, difference/quoted uncertainty:',x,abs(x-D('0.22305'))/D('0.00023'))
 print('inverse candidate',D(31104)/(79+48*D(2).sqrt()+42*D(3).sqrt()+3*D(6).sqrt()))
S=set(product((0,1), repeat=5)); C=lambda s:sum(s[:3]); W=lambda s:sum(s[3:]); d=lambda s:C(s)-W(s)
n=lambda s:-2*C(s)+3*W(s); X=lambda s:1-2*d(s); Y=lambda s:F(n(s),6); T=lambda s:F(s[3]-s[4],2); Y5=lambda s:F(2-W(s),2)-F(C(s),3)
assert all(Y(s)==(X(s)-Y5(s))/5 for s in S)
pairs=list(product(range(3),range(3,5)))
def edges(pool,links,swap=False):
 return [(s,t) for s in pool for i,j in links if not s[i] and (swap or not s[j]) for t in [tuple(1-v if k in (i,j) else v for k,v in enumerate(s))] if t in pool]
def parts(pool,E):
 rest=set(pool);comps=[]
 while rest:
  a={rest.pop()};b=set()
  while a!=b:
   b=set(a); a.update(q for r,s in E if s in b or r in b for q in (r,s))
  rest-=a;comps.append(a)
 return comps
E=edges(S,pairs);P=parts(S,E);assert all(X(a)==X(b) and n(b)-n(a)==1 for a,b in E)
assert len(P)==6 and all(len(set(map(d,g)))==1 for g in P);B={d(next(iter(g))):g for g in P};assert all(len(g)==comb(5,2+j) for j,g in B.items());print('Blocks: D, size, X, n frequencies')
for j,g in sorted(B.items()):
 print(j,len(g),1-2*j,sorted(Counter(map(n,g)).items()));assert {tuple(1-v for v in s) for s in g}==B[1-j]
A=set.union(*(B[i] for i in [0,2,-2]));assert A=={s for s in S if sum(s)%2==0}; EA=edges(A,pairs)
print('colored, weak, n, dim by block and anomalies:')
def row(j):
 cg=Counter((C(s),W(s),n(s)) for s in B[j]); v=[0]*6
 for (c,w,q),m in cg.items():
  a,b=comb(3,c),comb(2,w);assert m==a*b;trial=(0,1,-1,0)[c];assert (2*trial+3*(w%2)+q)%6==0
  v=[s+t for s,t in zip(v,[trial*b,abs(trial)*q*b,(w==1)*q*a,m*q,m*q**3,(w==1)*a])]
 print(j,sorted(cg.items()),v);return v
R=[row(j) for j in [0,2,-2]]; assert all(sum(a)==0 for a in list(zip(*R))[:5]) and sum(r[5] for r in R)%2==0
assert [r[0] for r in R]==[1,-1,0] and [r[3] for r in R]==[12,-18,6]
for j in [0,2,-2]:
 assert all(n(s)==-n(tuple(1-v for v in s)) for s in B[j]);assert all(sum(s)%2==1 for s in B[1-j])
for rule, f in [('states',lambda G:sum(G(s)**2 for s in A)),('steps',lambda G:sum((G(a)-G(b))**2 for a,b in EA))]:
 print(rule, 'T,Y,X,Y5 norms and T share:',f(T),f(Y),f(X),f(Y5),f(T)/(f(T)+f(Y)))
 if rule=='states':assert f(T)==2 and f(Y)==F(10,3) and sum(X(s)*Y5(s) for s in A)==0 and f(X)/(25*f(Y))==F(24,25)
 else:assert f(X)==0 and f(T)==6 and f(Y)==F(2,3)
for name,es in [('within',EA),('unrestricted flips',edges(A,pairs,True)),('plus two-weak creation',edges(A,pairs+[(3,4)]))]:
 print(name,'sizes, n changes', sorted(map(len,parts(A,es))),sorted(set(n(b)-n(a) for a,b in es)))
assert len({n(s) for s in A})==6 and not any(n(a)==n(b) and d(a)!=d(b) for a,b in product(A,repeat=2))
# Distinct routes, same endpoint frames, raw single-join maps M/sqrt(12).
# Determinant transfer amplitude det(M)/12 per arm. Balanced coherent recombination.
for branch in (1,-1,0):
 p=[F((1+sign*branch)**2,24**2) for sign in [1,-1]];print('hypothetical two-route weights',branch,p, 'randomized phase per port',sum(p)/2)
assert F(1,144)==F(1,12)**2
print('One-site charged sectors disconnected under pair moves.')
assert [sorted(map(len,parts(A,g))) for g in [EA, edges(A,pairs,True), edges(A,pairs+[(3,4)])]]==[[1,5,10],[16],[16]]
assert {n(t)-n(s) for s,t in edges(A,pairs,True)}=={-5,1}
assert {n(t)-n(s) for s,t in edges(A,pairs+[(3,4)])}=={6,1}
# A two-site exchange (from 00,11 to 11,00) and its inverse.
em=(0,)*5; fullw=(0,0,0,1,1);a,b=em,fullw
assert n(b)-n(a)==6 and X(b)-X(a)==4
assert [n(b)-n(a)+n(a)-n(b),X(b)-X(a)+X(a)-X(b)]==[0,0]
print('Local n and X transferred', n(b)-n(a),X(b)-X(a))
print('All assertions passed.')

```

## Output

```text
count square, difference/quoted uncertainty: 0.222993827160493827160493827160493827160494 0.244229736983360171765968867418142780460870
inverse candidate 137.035999189566155029183744020866799566409
Blocks: D, size, X, n frequencies
-2 1 5 [(6, 1)]
-1 5 3 [(3, 2), (4, 3)]
0 10 1 [(0, 1), (1, 6), (2, 3)]
1 10 -1 [(-2, 3), (-1, 6), (0, 1)]
2 5 -3 [(-4, 3), (-3, 2)]
3 1 -5 [(-6, 1)]
colored, weak, n, dim by block and anomalies:
0 [((0, 0, 0), 1), ((1, 1, 1), 6), ((2, 2, 2), 3)] [1, 4, 3, 12, 30, 3]
2 [((2, 0, -4), 3), ((3, 1, -3), 2)] [-1, -4, -3, -18, -246, 1]
-2 [((0, 2, 6), 1)] [0, 0, 0, 6, 216, 0]
states T,Y,X,Y5 norms and T share: 2 10/3 80 10/3 3/8
steps T,Y,X,Y5 norms and T share: 6 2/3 0 50/3 9/10
within sizes, n changes [1, 5, 10] [1]
unrestricted flips sizes, n changes [16] [-5, 1]
plus two-weak creation sizes, n changes [16] [1, 6]
hypothetical two-route weights 1 [Fraction(1, 144), Fraction(0, 1)] randomized phase per port 1/288
hypothetical two-route weights -1 [Fraction(0, 1), Fraction(1, 144)] randomized phase per port 1/288
hypothetical two-route weights 0 [Fraction(1, 576), Fraction(1, 576)] randomized phase per port 1/576
One-site charged sectors disconnected under pair moves.
Local n and X transferred 6 4
All assertions passed.
```
