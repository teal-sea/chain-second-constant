"""Independent acceptance checks. Small Gaussian integers and dyadics only in complex values.
All divisions in probability averages use Fraction. Run with assertions enabled.
"""
from fractions import Fraction as F
from itertools import product, combinations
from collections import defaultdict
from math import prod
if not __debug__:
    raise SystemExit('Enable assertions')

def norm(z):
    return (z*z.conjugate()).real

def route(S=(0,1), T=(0,1), A=(1,1)):
    assert len(set(S)) == len(set(T)) == 2
    return tuple(A[i]*sum((k==S[i])*(k==T[j]) for k in range(3))
                 for i,j in product(range(2),repeat=2))

def bell(x,y,bra=(1,1)):
    amp = sum(a*b*bra[i//2] for i,(a,b) in enumerate(zip(x,y)))
    return F(norm(amp))/576
u=route()
assert F(sum(map(norm,u)),12)==F(1,6) and F(norm(u[0]),12)==F(1,12)
assert bell(u,u)==F(1,144) and 36*bell(u,u)==F(1,4), 'aligned'
assert bell(u,route(T=(0,2)))==F(1,576) and bell(u,route(T=(1,2)))==0, 'shift'
for phases in product((1,-1,1j,-1j),repeat=4):
    p,q,r,s=phases
    assert bell(route(A=(p*q,)*2),route(A=(r*s,)*2))==bell(u,u), 'ray'
v=route(A=(1,1j))
assert bell(v,v)==0 and bell(v,v,(1,-1))==bell(u,u), 'active versus passive'
assert bell(u,route(A=(1j,-1j)))==0
assert bell(route(A=(1j,-1j)),route(A=(1j,-1j)))==bell(u,u)
assert bell((0,1,1j,0),(0,1,1j,0))==0
assert bell((0,1,1j,0),(0,1j,1,0))==F(1,144)
assert bell((0,1,1j,0),(0,1,-1j,0))==F(1,144)
print('Diamond: aligned 1/144, shifted 1/576, crossed 0. Active 0, passive 1/144.')

def inner(x,y):
    return sum(a.conjugate()*b for a,b in zip(x,y))

def project(x,v):
    return tuple(b*inner(x,v)/inner(x,x) for b in x)

def tri(s):
    # Coordinates on the active two-space (moving axis, spare); spectator unchanged.
    a,z=(1,0),(0,1)
    x,y=(1,1),(1,-1j*s)
    nx,ny=(-1,1),(-1j*s,1)
    assert inner(nx,x)==inner(ny,y)==0
    gain=inner(a,project(y,project(x,a)))
    assert gain==(1+1j*s)/4, 'triangle'
    # Left cyclic permutation on three unit normal rays, norms squared 1,2,2.
    for p,q,r in product((1,-1,1j,-1j),repeat=3):
        c,d,e=[tuple(w*t for t in v) for w,v in zip((p,q,r),(z,nx,ny))]
        cyclic=inner(c,d)*inner(d,e)*inner(e,c)/4
        assert cyclic==gain, 'cycle order'
    return gain
G={s:tri(s) for s in (-1,1)}
def lanes(ss):
    k=len(ss)//2
    return prod(G[s] for s in ss[:k]), prod(G[s] for s in ss[k:])
def click(z): return (1+F(z.real))/2
for name,ss,expect in [('zero',(1,-1,1,-1),(65,65)),('same',(1,1,1,1),(63,65)),
                       ('opposite',(1,1,-1,-1),(65,63))]:
    a,b=lanes(ss)
    assert norm(a)==norm(b)==F(1,64)
    probs=click(a*b),click(a*b.conjugate())
    assert probs==tuple(F(n,128) for n in expect), 'two effects'
    print(name, 'common, difference:', *probs)

# Independent of drawing masks: signed symmetric polynomials give the mass of each word.
words=tuple(product((-1,1),repeat=6))
def weight(s,law):
    a,b=s[:3],s[3:]
    h=lambda t: (sum(t)**2-3)//2
    if law=='E': return (1+F(h(a)*h(b),9))/64
    if law=='O': return (1-F(prod(a)*sum(b)+prod(b)*sum(a),6))/64
    return F(1,64)

def overlap(a,b):
    # P/2 for each moving plane: a fixed spectator and the normalized line y.
    return F(1,4)+F(norm(inner((1,-1j*a),(1,-1j*b))))/16

for law,target,C0 in [('E',F(1,4),F(1,4)),('O',F(0),F(1,4)),('iid',F(1,8),F(1,8))]:
    w={s:weight(s,law) for s in words}
    assert min(w.values())>=0 and sum(w.values())==1, 'positive law'
    for k in (1,2,3):
        for idx in combinations(range(6),k):
            assert sum(p*prod(s[i] for i in idx) for s,p in w.items())==0, 'low moments'
    rel: dict[complex, F] = defaultdict(F)
    det: dict[complex, F] = defaultdict(F)
    swap=F(0)
    for s,p in w.items():
        a,b=lanes(s)
        assert norm(a)==norm(b)==F(1,512), 'survival'
        rel[512*a*b.conjugate()]+=p
        det[512*a*b]+=p
        swap+=p*overlap(*s[:2])*overlap(*s[3:5])
    assert set(rel)==set(det)=={1,-1,1j,-1j}
    assert rel[1j]==rel[-1j]==det[1j]==det[-1j]==F(1,4)
    C,D=rel[1]-rel[-1],det[1]-det[-1]
    assert C==C0 and D==target, 'transfer'
    if law!='iid': assert (rel[1],rel[-1])==(F(3,8),F(1,8)), 'projective law'
    assert (1+swap)/2==(F(329,576) if law=='E' else F(73,128)), 'plane swaps'
    print(law,'relative, determinant:',C,D,'swap click:',(1+swap)/2,'normal cycle:',(1+D/512)/2)
    for k in (1,2,3):
        # Direct convolution of determinant characters for independent steps.
        z=sum(prod(det[t] for t in path)*int(prod(path).real) for path in product(det,repeat=k))
        assert z==D**k
        print('  steps:', k, 'survival:', F(1,512)**k,'determinant:', z)
print('PASS')
