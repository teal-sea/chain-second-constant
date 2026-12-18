# One qubit, two tests

Pin `a28db8998bce5bd5ef11195c05f13c86cd9dac5c`. References below are relative to
`compendium/tex/`, with part filenames relative to its `parts/` directory.

**Verdict.** The physical tests admit exactly $0<x<2/3$ together under the
invariant corner and tree assumptions below. The proposed identification
of the two source centres with $Q,T_3$ fails as transport of the actual
operators for every $x$. These are different conclusions about different
hypotheses.

## Joint construction

Suppress the common $i$. Use the same $T_i=\sigma_i/2$, $Y=I_2/2$ and
$Q=T_3+Y=\operatorname{diag}(1,0)$ throughout. On full Hermitian spaces
in dimensions 2, 3 and 4 assume positive real inner products invariant
under unitary conjugation. Require exact isometry under each support
inclusion $X\mapsto JXJ^*$ with $J^*J=I$, allowing input transpose.
Flat pair transport motivates this restriction to support
(03-quantum-mechanics.tex:173-178). Its promotion to a kinetic law is extra.

Permutation symmetry gives constant diagonal and constant off-diagonal
entries in the Gram matrix of the diagonal units. Spectral decomposition
then determines every squared norm, hence by polarization
$$
 B_d(X,Z)=a[\mathrm{Tr}(XZ)+b\,\mathrm{Tr}X\,\mathrm{Tr}Z].
$$
Testing $T_3$ and $Y$ along the inclusions makes first $a$, then $b$ common.
Both trace terms are preserved separately. Positivity on traceless and
scalar parts requires exactly $a>0$, $1+db>0$ for all three dimensions,
hence $b>-1/4$. Calibration fixes $a=e^{-2}/(1+b)$ since $Q$ is rank one.
Thus in connection coordinates ordered $1,2,3,Y$ the Gram matrix is
$$
 K=e^{-2}\operatorname{diag}(x,x,x,y),\quad
 x=\frac{1}{2(1+b)},\quad y=1-x .
$$
Canonical field normalization gives $g^2=e^2/x$, $g'^2=e^2/y$, so
$x=g'^2/(g^2+g'^2)$. Inversion gives $b=1/(2x)-1$ throughout the stated
interval. The excluded upper endpoint makes $I_4$ null.

Fix $h>0$ independently and use mass form
$h[(A^1)^2+(A^2)^2+(A^3-B)^2]$ in the same coordinates
($B$ here denotes the hypercharge field). This includes a custodial
assumption. The neutral kernel is $(1,1)$, with unit column $e(1,1)$,
so the photon current is $eQ$ and its connection residue is $e^2$
times the all-ones matrix. For $s=m^2/(he^2)$ the neutral determinant
after dividing the matrix by $h$ is $s(xys-1)$. The charged mass gives
$s_W=1/x$. With ladder vertex squared $c^2=e^2/(2x)$ the contact
$c^2/m_W^2=1/(2h)$ is fixed. The two examples use simple trace
coefficients chosen independently of the target.

| $b$ | $ae^2$ | $x$ | $s_W$ | $s_Z$ | $m_W^2/m_Z^2$ | $c^2/e^2$ |
|---|---|---|---|---|---|---|
| 0 | 1 | 1/2 | 2 | 4 | 1/2 | 1 |
| 1 | 1/2 | 1/4 | 4 | 16/3 | 3/4 | 2 |

The calibration fixes one electric input across examples. The one-link
unit and residue (01-framework.tex:447,457-460) and the Fermi entry
(instruments.tex:587) supply no second vertex here. A fixed canonical
charged vertex or one charged pole would determine $x$ immediately.

## Attempt to identify the operators

Write $C_{23}=(3I_2,-2I_3)$ and $C_{24}=(2I_2,-I_4)$.
On the four matched entries of the hub vacuum the same-dimension rule
gives $(uC_{23}+vC_{24})\Phi=-2v\Phi$ (instruments.tex:1347-1361).
The map to $uQ+vT_3$ gives $(A^3,B)=(u+v,u)$, so the mass form pulls
back to $hv^2$. This matches the kernel and allows a fixed conversion
of the squared vacuum action. Sending the two centres separately to
$T_3,Y$ in either order loses the kernel. Even the successful map
identifies only neutral coordinates and their null line. It preserves
the trivial Lie bracket within that plane. It does not intertwine the
following actions.

* The dock centre acts by $3-2=1$ on both matched directions, distinct
  from the stabilizer generator acting by zero (07-cell-3-2-photon.tex:233-238,312-316).
  The dock central commutator check covers all 172 records
  (05-gauge-structure.tex:522). On a common qubit both primitive blocks
  commute with $E_{12}$, whereas $[Q,E_{12}]=[T_3,E_{12}]=E_{12}$
  in the complexified algebra. In particular even the hub centre fails
  the proposed identification with the clock in its own weak algebra.
  No basis change or rescaling splits a repeated eigenvalue.
* There really are incident hub and dock links at each of $s_2,s_4$
  in the W path (08-cell-4-2-weak.tex:123-141). A shared site
  (01-framework.tex:106) need not identify the two link copies as
  one current representation. Separate factors commute too. With
  one shared qubit the restriction is $(3u+2v)I_2$, of rank one as
  a map of planes. Its kernel $(2,-3)$ even acts nontrivially on
  the vacuum. No vacuum action factors through this restriction.
  The dock pair control gives $u+2v$ with kernel $(2,-1)$
  (instruments.tex:1361), again a different operation.
* On the hub support the source passes the clock to $JDJ^*$ and
  $C_{24}$ to $2P$, $P=JJ^*$ (08-cell-4-2-weak.tex:139-150).
  The latter commutes with the entire corner, though not with arbitrary
  mixing into its complement. The analogous dock near block gives $3P$
  on identified support. Dividing by four and six respectively gives
  the **same** $Y$ there. The dock sixths and separate weak weights
  have textual support (05-gauge-structure.tex:74-78,286-290).
  The hub division is an added convention. The physical $Q$ requires
  adding the half-clock. Neither near block alone transports it.
  In particular the physical images of $C_{24}$ under the two
  proposals would be $4Y$ and $T_3$.

## Stronger metric and observable tests

The explicit plain trace on the split (08-cell-4-2-weak.tex:395-400,428-431)
is a serious candidate. Requiring the actual trace pairing up to scale
on the passed clock and centre forces $b=0$ since their squared ratio
(centre over clock) is $4(1+2b)$. Orthogonality alone holds for every
$b$. The trace choice gives $x=1/2$ on the charge-normalized corner.

Keeping both blocks instead, suppose the metric is the orthogonal sum
of the same end metrics. For $T=(T_3,0)$ and $Y_n=(Y,-I_n/n)$ one gets
$$
 \frac{\|Y_n\|^2}{\|T\|^2}=1+2b+2(1/n+b).
$$
The extra term is strictly positive and the two ratios differ by $1/6$.
No common ratio works on both splits. At plain trace
$\|T\|^2/\|T+Y_n\|^2$ reproduces $3/8,2/5$ respectively. Imposing
either number externally on the corner selects $b=1/3,1/4$ respectively,
without preserving that split's metric.

There is a sharper check on the **primitive** neutral map. Count a
shared qubit once in the orthogonal sum over dimensions 2, 3, 4.
The source Gram matrix of the two centres divided by $a$ is
$$
 \begin{pmatrix}30+72b&12+24b\\12+24b&12+32b\end{pmatrix}.
$$
Proportionality to the physical Gram of $(Q,T_3)$, proportional in turn
to $\left(\begin{smallmatrix}1&x\\x&x\end{smallmatrix}\right)$,
forces $b=0$ by the second column, then $x=2/5$ against $1/2$.
Separate orthogonal qubit copies give zero cross term, also impossible.
These contradictions require the additional norm and matching rules.

The most direct observable challenge is the whole-sink theorem
(instruments.tex:1188-1207). Equating the centre rate share with the
physical $x$, equivalently the W/Z count square ratio with the pole
square ratio here, selects $1/2$ at count. The other distinct shares
$16/17,36/37,9/10$ all violate corner positivity. The text calls this
correspondence by name, as does 08-cell-4-2-weak.tex:437-443.
The frozen whole target $x_*=(17/36)^2$ is a separate Born square
(08-cell-4-2-weak.tex:459-464). Inversion alone gives
$b_*=359/289$ and $K_Y/K_T=1007/289$. Neither is an input to the
witnesses. I find no selection of that coefficient or conversion to
on-shell poles in these passages. This tests a proposed extension at
one scale, without running, matter matching or a no-go for the source.

Run `python -I -B joint_test.py` for rational examples and controls.
The interval and arbitrary-support statements follow from the proof.
