# Closed route comparison

Hypothetical coherent transport, not a protocol made from pair projectors. For P and R transformed by the same L at the left endpoint and the same V at the right, (LPV†)(LRV†)† = LPR†L†, so trace and determinant do not depend on these endpoint frames. Independently changing the phases of P and R is a different operation and the determinant comparison in general does not survive it.

The finite check uses fourth-root monomial matrices and three fixed inputs. The center and identity give the same action on every matrix unit. The table concerns ideal readout formulas, not laboratory observations.

```python
from itertools import product
def mul(A,B):return tuple(sum(A[2*i+k]*B[2*k+j] for k in (0,1)) for i,j in product(range(2),repeat=2))
def adj(A):return tuple(A[2*j+i].conjugate() for i,j in product(range(2),repeat=2))
def det(A):return A[0]*A[3]-A[1]*A[2]
def reads(U):return abs(U[0]+U[3])**2/4,(1+det(U).real)/2
roots=[1,1j,-1,-1j]; g=[(a,0,0,b) if not sw else (0,a,b,0) for a,b,sw in product(roots,roots,[0,1])];I=(1,0,0,1);cen=(1j,0,0,1j);sp=(1j,0,0,-1j)
for U in (I,cen,sp):
 print(U,reads(U));
 for l,r in product(g,g):
  a,b=(mul(mul(l,M),adj(r)) for M in (U,I)); assert reads(mul(a,adj(b)))==reads(U)
for j in range(4):
 e=tuple(int(j==k) for k in range(4));assert mul(mul(cen,e),adj(cen))==e
assert reads(I)==(1,1) and reads(cen)==(1,0) and reads(sp)==(0,1)
print('checked',len(g)**2*3,'frame pairs / inputs')
```

```text
(1, 0, 0, 1) (1.0, 1.0)
(1j, 0, 0, 1j) (1.0, 0.0)
(1j, 0, 0, (-0-1j)) (0.0, 1.0)
checked 3072 frame pairs / inputs
```
