"""Joint label tables for one normalized four-slot state, not the 172 records."""
from fractions import Fraction as F

FAIL = []


def check(name, cond, detail=""):
    print(("PASS " if cond else "FAIL ") + name + ((" | " + detail) if detail else ""))
    if not cond:
        FAIL.append(name)


# ---------------------------------------------------------------- Q(i) scalars
class G:
    __slots__ = ("r", "i")

    def __init__(self, r=0, i=0):
        self.r = r if isinstance(r, F) else F(r)
        self.i = i if isinstance(i, F) else F(i)

    def __add__(self, o):
        o = g(o)
        return G(self.r + o.r, self.i + o.i)

    def __radd__(self, o):
        return self + o

    def __sub__(self, o):
        o = g(o)
        return G(self.r - o.r, self.i - o.i)

    def __rsub__(self, o):
        return g(o) - self

    def __neg__(self):
        return G(-self.r, -self.i)

    def __mul__(self, o):
        o = g(o)
        return G(self.r * o.r - self.i * o.i, self.r * o.i + self.i * o.r)

    def __rmul__(self, o):
        return self * o

    def inv(self):
        d = self.r * self.r + self.i * self.i
        if d == 0:
            raise ZeroDivisionError("G.inv(0)")
        return G(self.r / d, -self.i / d)

    def conj(self):
        return G(self.r, -self.i)

    def is0(self):
        return self.r == 0 and self.i == 0

    def __eq__(self, o):
        o = g(o)
        return self.r == o.r and self.i == o.i

    def __repr__(self):
        if self.i == 0:
            return str(self.r)
        if self.r == 0:
            return str(self.i) + "i"
        return "(%s%+si)" % (self.r, self.i)


def g(x):
    return x if isinstance(x, G) else G(x)


ZI = G(0, 1)


# --------------------------------------------------------------- Q(i) matrices
def mz(n, m=None):
    m = n if m is None else m
    return [[G() for _ in range(m)] for _ in range(n)]


def me(n):
    M = mz(n)
    for k in range(n):
        M[k][k] = G(1)
    return M


def madd(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def msub(A, B):
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mscal(A, c):
    c = g(c)
    return [[x * c for x in row] for row in A]


def mm(A, B):
    n, k, m = len(A), len(B), len(B[0])
    C = mz(n, m)
    for i in range(n):
        for j in range(m):
            s = G()
            for t in range(k):
                s = s + A[i][t] * B[t][j]
            C[i][j] = s
    return C


def mT(A):
    return [[A[j][i] for j in range(len(A))] for i in range(len(A[0]))]


def mdag(A):
    return [[A[j][i].conj() for j in range(len(A))] for i in range(len(A[0]))]


def mtr(A):
    return sum((A[k][k] for k in range(len(A))), G())


def mkron(A, B):
    n, k = len(A), len(B)
    C = mz(n * k)
    for i in range(n):
        for j in range(n):
            for p in range(k):
                for q in range(k):
                    C[i * k + p][j * k + q] = A[i][j] * B[p][q]
    return C


def meq(A, B):
    if len(A) != len(B) or len(A[0]) != len(B[0]):
        return False
    return all(A[i][j] == B[i][j] for i in range(len(A)) for j in range(len(A[0])))


def mrank(M):
    A = [[G(x.r, x.i) for x in row] for row in M]
    rows, cols, r = len(A), len(A[0]), 0
    for c in range(cols):
        piv = next((k for k in range(r, rows) if not A[k][c].is0()), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = A[r][c].inv()
        A[r] = [x * inv for x in A[r]]
        for k in range(rows):
            if k != r and not A[k][c].is0():
                f = A[k][c]
                A[k] = [A[k][j] - f * A[r][j] for j in range(cols)]
        r += 1
        if r == rows:
            break
    return r


def det3(M):
    a, b, c = M
    return (a[0] * (b[1] * c[2] - b[2] * c[1])
            - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def herm(M):
    return meq(M, mdag(M))


# ------------------------------------------------------------ Pauli and spin 1
SX = [[G(0), G(1)], [G(1), G(0)]]
SY = [[G(0), G(0, -1)], [G(0, 1), G(0)]]
SZ = [[G(1), G(0)], [G(0), G(-1)]]
PA = [SX, SY, SZ]
S = [mscal(P, F(1, 2)) for P in PA]

EPS = {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1,
       (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}


def Lmat(ax):
    M = mz(3, 3)
    for b in range(3):
        for c in range(3):
            e = EPS.get((ax, b, c), 0)
            if e:
                M[b][c] = G(0, -e)
    return M


L = [Lmat(a) for a in range(3)]
I2, I3, I6 = me(2), me(3), me(6)

J = [madd(mkron(L[a], I2), mkron(I3, S[a])) for a in range(3)]


def embed2(P):
    M = mz(3, 3)
    for i in range(2):
        for j in range(2):
            M[i][j] = P[i][j]
    return M


K = [madd(mkron(embed2(S[a]), I2), mkron(I3, S[a])) for a in range(3)]


def casimir(GENS):
    return madd(madd(mm(GENS[0], GENS[0]), mm(GENS[1], GENS[1])), mm(GENS[2], GENS[2]))


def check_lie(GENS, tag):
    ok = True
    for a in range(3):
        for b in range(3):
            lhs = msub(mm(GENS[a], GENS[b]), mm(GENS[b], GENS[a]))
            if a == b:
                ok = ok and all(x.is0() for row in lhs for x in row)
                continue
            c = 3 - a - b
            rhs = mscal(GENS[c], ZI * EPS[(a, b, c)])
            ok = ok and meq(lhs, rhs)
    check("Lie algebra [%s_a,%s_b]=i eps %s_c" % (tag, tag, tag), ok)


check_lie(J, "J")
check_lie(K, "K")

C1 = casimir(J)
C2 = casimir(K)

P32 = mscal(msub(C1, mscal(I6, F(3, 4))), F(1, 3))    # j=3/2, rank 4
P12 = mscal(msub(C1, mscal(I6, F(15, 4))), F(-1, 3))  # j=1/2, rank 2
A3 = msub(C2, mscal(I6, F(3, 4)))
B3 = msub(C2, mscal(I6, 2))
S1 = mscal(mm(C2, A3), F(2, 5))                       # j=1, rank 3
S0 = mscal(mm(B3, A3), F(2, 3))                       # j=0, rank 1
SH = mscal(mm(C2, B3), F(-16, 15))                    # j=1/2, rank 2

for tag, Ps, ranks in (("spin1", [P32, P12], [4, 2]),
                       ("split", [S1, S0, SH], [3, 1, 2])):
    tot = mz(6)
    for idx, (P, rk) in enumerate(zip(Ps, ranks)):
        check("%s P%d Hermitian" % (tag, idx), herm(P))
        check("%s P%d idempotent" % (tag, idx), meq(mm(P, P), P))
        check("%s P%d rank %d" % (tag, idx, rk), mrank(P) == rk)
        check("%s P%d trace rank" % (tag, idx), mtr(P) == G(rk), "tr=%s" % mtr(P))
        tot = madd(tot, P)
    check("%s isotypic projectors sum to I6" % tag, meq(tot, I6))

for tag, Ps, GENS in (("spin1", [P32, P12], J), ("split", [S1, S0, SH], K)):
    for i, P in enumerate(Ps):
        for a in range(3):
            check("%s P%d commutes with generator %d" % (tag, i, a),
                  meq(mm(P, GENS[a]), mm(GENS[a], P)))

PZ = mz(3)
PZ[2][2] = G(1)
PPL = msub(I3, PZ)
QPL = mkron(PPL, I2)
check("split j=1/2 block is |z><z| tensor I2", meq(SH, mkron(PZ, I2)))
check("split j=1 + j=0 is the plane block", meq(madd(S1, S0), QPL))
for a in range(3):
    check("plane label commutes with split generator %d" % a,
          meq(mm(QPL, K[a]), mm(K[a], QPL)))
check("plane label does not commute with spin1 J_x",
      not meq(mm(QPL, J[0]), mm(J[0], QPL)))


# --------------------------------------------------------------- rotations
def D3(U):
    Ud = mdag(U)
    M = mz(3, 3)
    for a in range(3):
        for b in range(3):
            t = mtr(mm(mm(PA[a], U), mm(PA[b], Ud))) * F(1, 2)
            if not t.i == 0:
                raise AssertionError("D1(U) not real")
            M[a][b] = G(t.r)
    return M


def Dsplit(U):
    M = mz(3)
    for i in range(2):
        for j in range(2):
            M[i][j] = U[i][j]
    M[2][2] = G(1)
    return M


U1 = [[G(F(3, 5)), G(F(4, 5))], [G(F(-4, 5)), G(F(3, 5))]]      # real, y axis
U2 = [[G(F(3, 5)), G(0, F(4, 5))], [G(0, F(4, 5)), G(F(3, 5))]]  # x axis
UZ = [[G(F(3, 5), F(4, 5)), G(0)], [G(0), G(F(3, 5), F(-4, 5))]]  # z axis

def det2(U):
    return U[0][0] * U[1][1] - U[0][1] * U[1][0]


for tag, U in (("U1", U1), ("U2", U2), ("Uz", UZ)):
    check("%s in SU(2)" % tag, meq(mm(U, mdag(U)), I2) and det2(U) == G(1))


def rep_checks(U, tag):
    R = D3(U)
    Rs = Dsplit(U)
    check("%s D1 orthogonal det 1" % tag, meq(mm(R, mT(R)), I3) and det3(R) == G(1))
    check("%s Dsplit equals blockdiag(U,1)" % tag,
          meq(Dsplit(U), [[U[0][0], U[0][1], G(0)],
                          [U[1][0], U[1][1], G(0)],
                          [G(0), G(0), G(1)]]))
    for tag2, Dloc, GENS in (("spin1", R, J), ("split", Rs, K)):
        W = mkron(Dloc, U)
        for b in range(3):
            lhs = mm(mm(W, GENS[b]), mdag(W))
            rhs = mz(6)
            for a in range(3):
                rhs = madd(rhs, mscal(GENS[a], R[a][b]))
            check("%s %s covariance of generator %d" % (tag, tag2, b), meq(lhs, rhs))
    return R, Rs


REPS = {tag: rep_checks(U, tag) for U, tag in ((U1, "U1"), (U2, "U2"), (UZ, "Uz"))}
check("D1 is a homomorphism on U1, Uz",
      meq(D3(mm(U1, UZ)), mm(D3(U1), D3(UZ))))


# ------------------------------------------------------------- read statistic

assert not FAIL, FAIL
for name,projs,dims,rep,ind,half in [
 ('spin',[P32,P12],[4,2],D3,((4,2),(2,1)),((10,8),(8,1))),
 ('split',[S1,S0,SH],[3,1,2],Dsplit,((9,3,0),(3,1,0),(0,0,8)),((2,1,0),(1,0,0),(0,0,2)))]:
 n=len(dims);rg=range(n)
 assert all(mrank(A)==d and meq(mdag(A),A) and meq(mm(A,A),A) for A,d in zip(projs,dims))
 def joint(A,B,W):
    z=mtr(mm(B,mm(mm(W,A),mdag(W))))
    assert z.i==0
    return z.r/6
 def table(ops):
    return [[sum(joint(A,B,W) for W in ops)/len(ops) for B in projs] for A in projs]
 def scaled(X):
    return [[F(v,sum(map(sum,X))) for v in r] for r in X]
 def diag(X):return sum(X[j][j] for j in rg)
 # Factor out V. On the qubit the four Pauli conjugations exactly average all matrices to tr(X) I/2.
 for W in [mkron(rep(U),U) for U in (U1,U2,UZ)]:
    assert all(meq(mm(W,A),mm(A,W)) for A in projs)
    a=table([W]);assert a==[[F(dims[i]*(i==j),6) for i in rg] for j in rg]
 b=table([mkron(I3,P) for P in [I2]+PA]);c=table([mkron(I3,mscal(SX,ZI))]);assert b==scaled(ind) and c==scaled(half)
 for X in (a,b,c):
    assert sum(map(sum,X))==1 and min(map(min,X))>=0 and list(map(sum,X))==list(map(sum,zip(*X)))==[F(d,6) for d in dims]
    print(name, ' '.join(','.join(map(str,row)) for row in X), 'agree',diag(X),'signed',2*diag(X)-1)
 print('shared v independent decision',F(1,2)+sum(abs(x-y) for rows in zip(a,b) for x,y in zip(*rows))/4)
 # Matched basis change, complex left convention: insert S on the right, and conjugate S on the left.
 H=mkron(I3,UZ);R=mm(mm(H,projs[0]),mdag(H));L=mT(R)
 ok=joint(mT(L),R,I6);bad=joint(mT(R),R,I6)
 assert ok==F(dims[0],6) and bad<ok,(ok,bad)
 print('conjugate control',ok,bad)
