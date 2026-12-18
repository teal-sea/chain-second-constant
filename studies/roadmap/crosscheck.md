# Independent charge and response cross-check

Use weak holes and the weights of exterior powers directly, without using the transition graph or its anomaly rows. The finite signed-multiplicity grid is a smoke test only. The proof for all integer multiplicities is by two linear equations in ROADMAP.md. The detector formulas below condition on a supplied coherent two-path device. No detector, extra transport law or experimental result is implicit.

```python
from fractions import Fraction as F
from itertools import combinations,product
from collections import Counter
# Fill weak holes explicitly. A state of k indices has Y=(X-Y5)/5.
q=(F(-1,3),)*3+(F(1,2),)*2
S={k:list(combinations(range(5),k)) for k in range(6)}
def Y5(t):return sum((q[i] for i in t),F(0))
def n(t):return 6-2*sum(i<3 for i in t)-3*sum(i>=3 for i in t)
for k in [2,4,0,3,1,5]:
 assert all(n(t)==6*(5-2*k-Y5(t))/5 for t in S[k])
 print(k,'physical n, trace n, trace Y5:',sorted(Counter(map(n,S[k])).items()), sum(map(n,S[k])),sum(map(Y5,S[k])))
assert [sum(map(n,S[k])) for k in (2,4,0)]==[12,-18,6]
assert sum(map(n,S[0]))!=0 and all(sum(map(Y5,S[k]))==0 for k in S)
# Twice weak isospin and a color Cartan probe, calculated in the hole basis.
def t3(t):return (3 in t)-(4 in t)
def color(t):return sum((1,1,-2,0,0)[i] for i in t)
for k in [2,4,0]:
 print('Cartan cubic sums C^3,C^2 n,T^2 n,n^3:', k,[sum(f(t) for t in S[k]) for f in (lambda t:color(t)**3,lambda t:color(t)**2*n(t),lambda t:t3(t)**2*n(t),lambda t:n(t)**3)])
assert [sum(color(t)**3 for t in S[k]) for k in (2,4,0)]==[-6,6,0]
assert [sum(n(t)**3 for t in S[k]) for k in (2,4,0)]==[30,-246,216]
assert sum(1 for k in [2,4,0] for t in S[k] if t3(t)==1)==4
assert all( (a-b==0 and 12*a-18*b+6*c==0)==(a==b==c) for a,b,c in product(range(-4,5),repeat=3))
# Effective low-energy witnesses, not a physical matching prescription.
for h,goal in [(F(70,3),F(1,2)),(F(220,3),F(1,4)),(F(40),F(3,8))]:
 kt,ky=F(1),(F(5,3)+h)/25
 total=kt+ky; kt/=total;ky/=total
 assert kt+ky==1 and kt==goal and min(kt,ky)>0
 mw=1/kt;mz=1/kt+1/ky
 assert 1-mw/mz==goal and 1/(2*kt*mw)==F(1,2)
 print('KX/KT, normalized KT,KY, MW^2,MZ^2,x:',h,kt,ky,mw,mz,1-mw/mz)
# Two configurations: same ray on each edge vs phase coherent path control.
# Unit transmission: (1 +/- u)/2, u on the unit circle.
for u in [1,-1]:
 assert u*u==1
 print('coherent normalized ports',u,[F((1+s*u)**2,4) for s in (1,-1)])
# 2x2 holonomy with entries in fourth roots: center iI vs diag(i,-i).
for x,y in [(1j,1j),(1j,-1j)]:
 z=x*y; p=(1+z.real)/2;print('detector: det, port, |trace|^2',z,p,abs(x+y)**2)
 assert (p,abs(x+y)**2)==((0,4) if x==y else (1,0))
# Check the commutator on |02>,|20>, retaining both orientations explicitly.
L=((0,0),(1,0));H=((0,1),(1,0));N=(0,6)
com=lambda a:tuple(tuple((N[i]-N[j])*a[i][j] for j in range(2)) for i in range(2))
assert com(L)==((0,0),(6,0)) and com(H)==((0,-6),(6,0))
print('oriented and full Hermitian commutators',com(L),com(H))
```

```text
2 physical n, trace n, trace Y5: [(0, 1), (1, 6), (2, 3)] 12 0
4 physical n, trace n, trace Y5: [(-4, 3), (-3, 2)] -18 0
0 physical n, trace n, trace Y5: [(6, 1)] 6 0
3 physical n, trace n, trace Y5: [(-2, 3), (-1, 6), (0, 1)] -12 0
1 physical n, trace n, trace Y5: [(3, 2), (4, 3)] 18 0
5 physical n, trace n, trace Y5: [(-6, 1)] -6 0
Cartan cubic sums C^3,C^2 n,T^2 n,n^3: 2 [-6, 24, 6, 30]
Cartan cubic sums C^3,C^2 n,T^2 n,n^3: 4 [6, -24, -6, -246]
Cartan cubic sums C^3,C^2 n,T^2 n,n^3: 0 [0, 0, 0, 216]
KX/KT, normalized KT,KY, MW^2,MZ^2,x: 70/3 1/2 1/2 2 4 1/2
KX/KT, normalized KT,KY, MW^2,MZ^2,x: 220/3 1/4 3/4 4 16/3 1/4
KX/KT, normalized KT,KY, MW^2,MZ^2,x: 40 3/8 5/8 8/3 64/15 3/8
coherent normalized ports 1 [Fraction(1, 1), Fraction(0, 1)]
coherent normalized ports -1 [Fraction(0, 1), Fraction(1, 1)]
detector: det, port, |trace|^2 (-1+0j) 0.0 4.0
detector: det, port, |trace|^2 (1-0j) 1.0 0.0
oriented and full Hermitian commutators ((0, 0), (6, 0)) ((0, -6), (6, 0))
```
