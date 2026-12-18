from itertools import product, combinations
from fractions import Fraction as F
from math import prod, comb
from collections import defaultdict
cols=list(product((-1,1),repeat=2))
words=list(product(cols,repeat=3))
def sign(w): return tuple(x for c in w for x in c)
def z(c): return prod(c)
def pair(x,y):return (1+F(z(x)*z(y),3))/16
def J(w):
    s=sign(w)
    return sum(prod(s[i] for i in m) for m in combinations(range(6),4) if len({i//2 for i in m})==3)
def base(w):return (1+sum(F(z(x)*z(y),3) for x,y in combinations(w,2)))/64
def R(w):return (sum(a-b for a,b in w)//2)%4
def H(w):return (sum(a+b for a,b in w)//2)%4
def stats(P):
    assert sum(P.values())==1 and min(P.values())>=0,'probability'
    assert tuple(sum(p for w,p in P.items() if R(w)==v) for v in (0,2,1,3))==(F(3,8),F(1,8),F(1,4),F(1,4)),'relative law'
    for i,j in combinations(range(3),2):
        for x,y in product(cols,repeat=2):
            assert sum(p for w,p in P.items() if w[i]==x and w[j]==y)==pair(x,y),'rectangle'
    for k in (1,2,3):
        for M in combinations(range(6),k):
            assert sum(p*prod(sign(w)[i] for i in M) for w,p in P.items())==0,'small marginals'
    assert all(P[w]==P[w[::-1]]==P[tuple((-x,-y) for x,y in w)] for w in words)
    return sum(p*(1,0,-1,0)[H(w)] for w,p in P.items())
for eta in (F(-1,6),F(-1,12),F(0),F(1,12),F(1,6)):
    P={w:base(w)+eta*J(w)/64 for w in words}
    D=stats(P)
    assert D==F(1,4)+3*eta/2,'D3'
    Q={(a,b,c,d):P[a,b,c]*P[b,c,d]/pair(b,c) for a,b,c,d in product(cols,repeat=4)}
    assert sum(Q.values())==1 and all(Q[w]==Q[w[::-1]] for w in Q)
    assert all(sum(Q[w+(x,)] for x in cols)==P[w]==sum(Q[(x,)+w] for x in cols) for w in P),'stationarity'
    assert (min(Q.values())>0)==(abs(eta)<F(1,6)),'two-step positivity'
    C4=sum(p*(1,0,-1,0)[R(w)] for w,p in Q.items())
    eq=sum(p for w,p in Q.items() if z(w[0])==z(w[-1]))
    assert C4==F(3,16)+3*eta**2/4 and eq==F(7,12)+3*eta**2/2,'lag and four events'
    print('ordered: eta',eta,'D3',D,'extra test',(1+D/512)/2,'C4',C4,'plus/launch',(1+C4)/8192,'lag3 match',eq)
for N in (3,4,5):
    eps=F(1,24*(N+1)*comb(N,3))
    triples=list(combinations(range(N),3))
    marg={T:defaultdict(F) for T in triples}
    for w in product(cols,repeat=N):
        k=sum(z(x)==1 for x in w)
        t={T:tuple(w[i] for i in T) for T in triples}
        p=F(1,2**N*(N+1)*comb(N,k))+eps*sum(J(v) for v in t.values())/4**N
        assert p>0,'finite positivity'
        for T in triples: marg[T][t[T]]+=p
    assert all(marg[T]=={w:base(w)+eps*J(w)/64 for w in words} for T in triples),'projection'
    D=stats(marg[triples[0]])
    assert D==F(1,4)+3*eps/2,'finite D3'
    assert D=={3:F(17,64),4:F(81,320),5:F(241,960)}[N],'selected triple, not full run'
    print('finite: N',N,'all',len(triples),'triples D3',D)
