# Does transport calibrate the two currents?

Pin a28db8998bce5bd5ef11195c05f13c86cd9dac5c. File references are relative to
`compendium/tex/parts/`. Remove the common $i$ from generators. Write $D=\operatorname{diag}(1,-1)$.

## What crosses a link

* 03-quantum-mechanics.tex:171-178,204 gives a conditional scaled partial
  isometry for the read and a unitary join **on composed support**. Remove
  the common vector scale and write $J^*J=I_m$, $JJ^*=P$ of rank $m$ in
  dimension $n$. On the dock (2,3), 01-framework.tex:208-212 actually
  projects the conjugated qutrit direction to the qubit. The third basis
  ray dies. The nonnull image determines a traceless projector direction.
  The (3,4) restriction likewise conjugates and drops a level
  (08-cell-4-2-weak.tex:634).
* In matched coordinates on $\sum_a |a\rangle\otimes J|a\rangle$,
  moving $X$ from the first factor to the second gives $JX^tJ^*$ on
  support, directly by exchanging the two summation indices. An
  infinitesimal stabilizing partner instead has the minus sign, since
  the two actions add. 07-cell-3-2-photon.tex:233-238 distinguishes
  the stabilizer $(I_2,-P)$ from the acting centre $(3I_2,-2I_3)$,
  with matched sums zero and one. 05-gauge-structure.tex:828-834
  reports projected stabilizer dimensions $(4,4)$ and $(4,7)$ at
  (2,3) and (2,4). The extra three on the latter are the traceless
  Hermitians of the unused two-plane (off-support mixing must vanish
  and the matched traces cancel). These are not transported qubit letters.
* The W chain is $4,2,3,2,4$ with rank 28. At (2,4)
  08-cell-4-2-weak.tex:123-150 explicitly passes $(D,0)$ and
  $(2I_2,-I_4)$ to $w=JDJ^*$ and $u=2P$, checks trace orthogonality
  and uses equal count weights. This drops the far block. Neither
  transpose nor its absence can be detected on those diagonals.
  The tensor sum would act centrally by one here. The difference of
  dimensions two in 01-framework.tex:52-56 is consistent with the
  doubled pair $(4I_2,-2I_4)$ under tensor addition. These conventions
  must not be interchanged.

Thus for the induced corner map $E(X)=JXJ^*$ (absorb the optional
transpose into the input), $C(F)=J^*FJ$ satisfies $CE=1$, $EC(F)=PFP$.
Cyclicity gives
$$
 \mathrm{Tr}_n E(X)=\mathrm{Tr}_m X,\qquad
 \mathrm{Tr}_n(E(X)F)=\mathrm{Tr}_m(XC(F)).
$$
So ordinary trace preservation, Hilbert-Schmidt isometry and that
specific adjunction really follow here. With transpose, transpose the
compression output too. Full normalized trace scales by $m/n$ under
$E$, the corner unit is $P$, and compression loses the trace of
$I-P$. On the support alone the normalized traces agree. These facts
use the isometric identification, more than spectral similarity.
The invariant state in 03-quantum-mechanics.tex:178 evaluates a given
read. The trace-preserving wash in 08-cell-4-2-weak.tex:557-561 acts
at a shared end. Neither identifies a physical current metric with
the Hilbert-Schmidt pairing or requires its adjoint to be compression.

## Exact extension theorem (added hypotheses throughout)

Take one positive real inner product on each full Hermitian space
$H_d$, $d=2,3,4$, invariant under all unitary conjugations. Require
$B_n(EX,EY)=s_{mn} B_m(X,Y)$ for all Hermitians with one positive
factor per arrow. Even one corner per edge of any connected graph
suffices. **All solutions** are
$$
 B_d(X,Y)=a_d[\mathrm{Tr}(XY)+b\,\mathrm{Tr}X\,\mathrm{Tr}Y],
 \qquad a_d>0,\quad b>-1/4,\quad s_{mn}=a_n/a_m .
$$
Indeed on diagonal matrices permutation invariance allows only a common
diagonal and a common off-diagonal Gram entry. Diagonalize each input
to the quadratic form, then polarize to obtain this expression initially
with $b_d$. Positivity on traceless matrices gives $a_d>0$, and on
the identity gives $t_d=1+d b_d>0$, the scalar coefficient relative
to the traceless coefficient in Hilbert-Schmidt units. Corners preserve
both trace terms separately. Testing a traceless direction fixes $s$,
then testing $I_m$ forces $b_n=b_m$. Conversely these equations suffice
even with transposes. In particular
$$
 (t_2,t_3,t_4)=(1+2b,1+3b,1+4b).
$$
The (3,4) edge adds no ratio constraint. Prescribed scales must compose,
$s_{24}=s_{23}s_{34}$, and exact isometries set all $a_d$ equal.
Identity or index swap on support around loops
(15-quantum-information.tex:326-330) preserves both terms. Even the
weaker comparison just on the two qubit diagonals $D,I_2$ along both
legs gives the same classification under full invariance. A triple
of traceless directions alone cannot test $b$. For example $a_d=1$
with either $b=0$ or $b=1$ passes every corner exactly, with different
relative lengths. Even fixing $B_d(I_d,I_d)=1$ allows both with
$a_d=1/(d t_d)$ if arrow factors are free.

### Which extra demands change the answer?

* Require $B_n(EX,F)=s_{mn}B_m(X,CF)$ for **all** $F$ at one proper
  edge. Subtraction leaves $a_n b\,\mathrm{Tr}X\,\mathrm{Tr}((I-P)F)$.
  Taking $X=I_m,F=I-P$ forces $b=0$, sufficient everywhere. In fact
  the adjoint divided by $s$ is $CF+(b/t_m)\mathrm{Tr}((I-P)F)I_m$.
  The support inverse alone never sees this correction. Equivalently,
  orthogonality of just two disjoint rank-one projections, or additivity
  of squared lengths on disjoint blocks, kills $b$. Link-count
  additivity (08-cell-4-2-weak.tex:384) concerns a different sum.
* Motivated by the identity factor in 07-cell-3-2-photon.tex:233,
  add $X\mapsto X\otimes I_k$ from $m$ to $km$ (here $2\to4$,
  an extra identification of the four-space). Pullback multiplies
  the trace product of matrices by $k$ and the product of traces by
  $k^2$. Thus tensor compatibility alone gives $b_m=k b_{km}$,
  i.e. equal $t$, and **together** with corners forces $b=0$.
  A scalar normalization of the map changes neither conclusion.
  Normalized trace $a_d=1/d,b=0$ is an exact tensor isometry and
  scales corners by $m/n$. With ordinary trace the normalized lift
  $X\otimes I_k/\sqrt{k}$ and corners are both exact isometries.
  Insisting on both unscaled maps as exact isometries is impossible
  already on $D$. Likewise forcing $I_m$ to pass as $I_n$ contradicts
  the rank of $P$, and full compression cannot be an isometry due to
  its kernel.
* Another obstruction uses the two **actual** blocks. If a link metric
  sums the two positive end metrics, passing the pair to its near
  corner cannot preserve both lengths even up to scale. The clock fixes
  the factor and the centre loses a strictly positive far contribution.
  Even without block additivity a passage killing a nonzero far ideal
  cannot isometrically carry the entire algebra. These obstructions do
  not apply to a corner from the smaller end alone.

## Which ratio reaches the angle?

Use $x_*=(17/36)^2=289/1296$ as the exact proposed whole-count
target, with cut alternative $49/324$. 08-cell-4-2-weak.tex:411-415,459-464
separates both from the word office. For two orthogonal rates with
$r=R_U/R_W$, the centre share is $x=r/(1+r)$, so the whole target
requires $r=289/1007$. The published count gives $x=1/2$.
See 08-cell-4-2-weak.tex:104,437-452 and
`compendium/tex/instruments.tex:1188-1209` for the whole-sink
test and its correspondence by name. Below are conditional metrics
for an additional read, leaving those computations intact.

05-gauge-structure.tex:74-78,286-290 places weak letters at hub qubits
and the phase in sixths at docks. Use $Q=T_3+Y$ with doublet charges
$(1,0)$, so $T_3=D/2$ and $Y=I_2/2$ on the qubit. The dock centre
divided by six gives this, and the hub centre divided by **four**
does too, the latter an added matching convention. Thus the passed
$T_3,Y$ are $w/2,u/4$. The same corner lengths result from passing
the dock near block through dimension three, up to arrow units.
In particular $u/4=P/2$ is central in the corner, not in the full
four-space. Replacing it by $I_4/2$ or subtracting its ambient mean
changes the operator. Even a shift by $c(I_4-P)$ invisible to compression
changes its squared length by $a_4[2c^2+b(4c+4c^2)]$. The specified
zero extension fixes $c=0$.
Equality of the *primitive* near centres across links would instead
compare $3P$ with $2P$ relative to the same clock, impossible for
one common scale and positive metric.

Put $t=t_2=1+2b>1/2$. Then $B_4(w,w)=2a_4$,
$B_4(u,u)=8a_4t$, with zero cross term. The passed primitive ratio
is $q=4t$ and the charge-normalized ratio is $q/4=t$.
For a kinetic read assume a connection in the specified generator
basis, with diagonal kinetic coefficients $K_i$ given by those
squared lengths at one scale. Canonical field rescaling by
$\sqrt{K_i}$ makes the corresponding squared vertex coefficients
proportional to $1/K_i$. Hence $g'^2/g^2=K_T/K_Y$ in the physical
basis. Changing generator units inversely changes the vertex
coefficient for a fixed interaction.

| Assignment | $r$ | sharp range of $x$ | trace control $b=0$ |
|---|---:|---:|---:|
| Primitive squared lengths as rates | $4t$ | $(2/3,1)$ | $4/5$ |
| Primitive squared lengths as amplitude weights | $16t^2$ | $(4/5,1)$ | $16/17$ |
| Charge-normalized squared lengths as rates | $t$ | $(1/3,1)$ | $1/2$ |
| Inverse primitive lengths squared, before charge conversion | $1/(4t)$ | $(0,1/3)$ | $1/5$ |
| Charge-normalized kinetic inversion | $1/t$ | $(0,2/3)$ | $1/2$ |

The last row multiplies the preceding **ratio** by four before
forming the share. All intervals follow by monotonicity and the
converse theorem. Raw quadratic rates exclude the target even after
charge conversion. Kinetic inversion in physical units admits both
targets but selects neither. Requiring raw primitive and physical
kinetic ratios to coincide would give $4t=1/t$, hence $t=1/2$,
exactly the forbidden null scalar at dimension four. Conversely
imposing the count share directly on primitive quadratic rates
would require $t=1/4$, already outside positivity.

For comparison, retaining both blocks with the orthogonal sum metric
and $Y=(I_2/2,-I_n/n)$ gives
$$
 K_Y/K_T=t+2(a_n/a_2)(1/n+b).
$$
This strictly exceeds the corner ratio $t$. With exact corners the
dock and hub ratios differ by $1/6$ for **every** $b$, so they cannot
define a single common kinetic angle under that rule. With free
arrow units equality requires $a_3(1/3+b)=a_4(1/4+b)$ and leaves
freedom. At equal units and $b=0$, inversion gives $3/8,2/5$,
reconstructing the plain trace figures in 08-cell-4-2-weak.tex:395-400,428.
The source reports neither on its running rows.

**Verdict.** Global support compatibility ties the ends together but
leaves one relative coefficient. The stronger adjunction or tensor
test uniquely selects trace up to units and then gives a different
share from the target. No stated passage supplies that extra current
law, the kinetic identification at a specified scheme and scale, or
a conversion to pole mass squares (08-cell-4-2-weak.tex:114-116,443).
Thus this route yields no second measured constant.

Run `python -I -B transport_test.py` with the script path relative
to the caller or absolute. It uses exact diagonal Gram tests including
mismatched corner coefficients, incompatible tensor scales and the
singular positivity boundary.
