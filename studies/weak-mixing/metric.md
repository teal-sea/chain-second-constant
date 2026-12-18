# Which norm does the neutral read use?

Line numbers below refer to the numbered files in `compendium/tex/parts`.
I strip the common factor $i$ from anti-Hermitian generators, so the positive
trace pairing is $\operatorname{Tr}(AB)$ on Hermitian representatives.

## Construct a rate from the actual passage

08:119–146 gives a chain of dimensions (4,2,3,2,4), hence a common first
power $N=8+6+6+8=28$. At one (2,4) leg the determinant condition on a
block scalar is $2a+4b=0$. Its primitive integral solution and the qubit
clock give, with $D=\mathrm{diag}(1,-1)$,
$$
 W=(D,0_4),\qquad U=(2I_2,-I_4).
$$
They belong to the weak simple ideal and the centre of
$\mathfrak s(\mathfrak u(2)\oplus\mathfrak u(4))$, respectively.
The centre is relative to that algebra. Neither the finite centre of
$SU(4)$ (05:59–78) nor a central element of $\mathfrak{su}(4)$
supplies this continuous direction.

Let $J:\mathbb C^2\to\mathbb C^4$ be the flat pair's support isometry
(03:173–178,193–196), $P=JJ^*$. The arrows at 08:141 on these diagonals
are $L(A,B)=JAJ^*$, giving $w=JDJ^*, u=2P$.
In particular $w^2=P, u^2=4P, wu=2w$. The trace cross term vanishes.

**Strongest local construction.** Require the rate to be the same flat
state applied to the square of each *passed operator*, up to a common
factor. Then even an arbitrary common state with nonzero support weight
gives
$$
 r=\frac{\omega(u^2)}{\omega(w^2)}=4,\qquad
 x=\frac{R_U}{R_W+R_U}=\frac45.
$$
Flatness also kills the cross term. Equivalently the squared Hilbert–Schmidt
lengths are 8 and 2. This is forced if the printed trace is the rate metric
on precisely those matrices. The extra premise is the assignment of the
operator square to the read. The unique invariant state of 03:178 and the
projector readout of 05:40–45 fix how to evaluate a specified observable.
They do not assign a rate observable to a Lie algebra line. In fact the
support projectors of both squares are $P$, so counting their support
instead gives equal weights. 08:143–150 uses trace orthogonality and then
explicitly switches to count.

## Change the representation while keeping the generators fixed

* On the original end sum the ordinary trace gives
  $\|W\|^2=2,\ \|U\|^2=2(2^2)+4(-1)^2=12$, hence rate ratio 6
  and share $6/7$. Requiring the metric to extend invariantly to the
  full simple $\mathfrak{su}(6)$ on that sum forces this up to scale
  by simplicity. This adds invariance mixing the two ends.
* In the tensor action $A\otimes I_4+I_2\otimes B$ (compare 07:233–237)
  the same generators become $D\otimes I_4$ and $I_8$. Both squares
  are $I_8$, giving ratio 1 and share $1/2$. On the normalized matched
  ket they give the difference and sum of the two matched kets divided
  by $\sqrt2$, again orthogonal with unit norm. This uses the full
  infinitesimal action, including the far block. Its central phase would
  have zero variance in a projective state metric, which would violate
  strict positivity. 01:52 lists central scalar 2 at (4,2). The unreduced
  integer pair $(4I_2,-2I_4)$ indeed acts by 2, whereas 08:141 acts
  by 1 under tensor addition. Substituting that unreduced pair silently
  would multiply its quadratic weight by four.

## What invariance alone buys

Fix the generators including periods, the passage, the trace test for
orthogonality, a common word factor, and an invariant positive symmetric
quadratic rate form. Keep every specified state and count read in place.
Ask which form could govern an additional physical rate. On the full
slice write $X=(A_0,B_0)+zU$ with both subscripts traceless. Necessarily
$$
 H(X,X)=a\,\mathrm{Tr}A_0^2+b\,\mathrm{Tr}B_0^2+c z^2,\qquad a,b,c>0.
$$
Indeed each simple ideal is its own commutator and commutes with the
others, so invariance kills all mixed terms. A self-adjoint intertwiner
relative to trace has invariant eigenspaces, hence is scalar on each
simple ideal. The central Killing norm vanishes. The finite quotient
does not change adjoint invariance. Thus $r=c/(2a)$ ranges over all
positive reals, $0<x<1$. On the passed algebra alone drop the invisible
far ideal. Equivalently replace $B_0$ by zero and use $z=\mathrm{Tr}A/4$.
Even fixing a central unit leaves $a$ free.

**Stronger countermodels with the same ambient symmetry.** Require also
that the passed metric extend positively to *all* Hermitian four by four
matrices, invariant under every unitary conjugation including changes of
support. Normalize the traceless coefficient to one. The same proof gives
exactly
$$
 H_t(F,F)=\mathrm{Tr}(F-\bar F I)^2+4t\bar F^2,\qquad
 \bar F=\mathrm{Tr}(F)/4,\qquad t>0.
$$
This uses the ordinary trace on all four ambient coordinates after a
covariant linear response $F\mapsto F-\bar F I+\sqrt t\,\bar F I$.
This response is a read, with the original group action unchanged. Replacing the ambient trace by the flat state supported on the first two coordinates would instead give $r=(1+\sqrt t)^2$.
The traceless part of $u$ has diagonal $(1,1,-1,-1)$, while $w$ already
has zero mean. Hence $H_t(w,w)=2$, $H_t(u,u)=4+4t$, $H_t(w,u)=0$.
The sharp interval here is $r=2+2t>2$, or $2/3<x<1$. For example
$t=3,5$ give $(r,x)=(8,8/9),(12,12/13)$ under identical hypotheses.
Both exceed even the largest of the listed Born ratios. Extend either
back to the full slice by adding $\mathrm{Tr}B_0^2$ to the pullback.
A traceless projection alone loses the ambient scalar and sits at the
excluded boundary. Full ordinary matrix trace adds the requirement
$t=1$ (also forced by orthogonality of disjoint rank-one projectors,
whose cross term is $(t-1)/4$).

Even insisting on a representation trace needs a representation. For
example the unitary representations $V\mapsto(\det V)^k V$ of the
ambient $U(4)$ have derivatives $F+k\,\mathrm{Tr}(F) I$ in our convention.
Their trace forms realize $t=(1+4k)^2$ for integral $k$. This changes
the representation used for the norm, and is excluded if the defining
representation itself is prescribed. A simple ambient extension on the
*passed* matrices also needs a specified embedding, since $u$ has trace
four. The embedding $F\mapsto\mathrm{diag}(F,-\mathrm{Tr}F)$ into the
traceless five-level algebra gives $r=(8+16)/2=12$.

## Which power?

01:392–396 and 08:104,148–160,172,446–452 distinguish order two,
orthogonal addition and the input weights. With $S_i=N h_i$ and a
common register divisor $d$, $R_i=S_i^2/d^2$, so
$$
 R_Z=R_W+R_U,\quad R_W/R_Z=1/(1+r),\quad
 x=1-R_W/R_Z=r/(1+r).
$$
A quadratic weight ratio $q$ used directly for rates gives $r=q$.
Inserting that same number as $h_U/h_W$ gives $r=q^2$ instead.
Thus the passed trace gives $4/5$ or $16/17$ for the share, the end
sum $6/7$ or $36/37$, and equal weights $1/2$ either way. The other
reported ratio 3 gives $3/4$ or $9/10$. It can be realized by
$H_{1/2}$, equivalently $\mathrm{Tr}F^2-(\mathrm{Tr}F)^2/8$,
but 08:156,452 do not specify that operator prescription. No unique
reconstruction of a form follows from its ratio. The three count-level
coincidences in 08:437–452 are conditional. Equating the raw squared
ratio with its share would require $r=r/(1+r)$, impossible for $r>0$.
The fourth power in 08:158 gives $1-(1+r)^{-2}$, a different observable.

## Could charge or kinetics select the form?

05:31–35,74–78,255,286–290 distinguishes the (2,3) determinant slice,
its cyclic covering kernel, the hub weak letters and the dock phase in
sixths. Here is a constructive reconstruction of 08:395–400,428.
On an end sum $2+n$ choose $T=W_n/2$ with clock padded by $n$ zeros,
and choose the central direction $Y$ with doublet entry $1/2$ and
trace zero. Thus $Y=(I_2/2,-I_n/n)$, the dock generator divided by
six for $n=3$ and $U/4$ for $n=4$. The latter is a hub analogue,
an added matching convention. For $Q=T+Y$ the entries are
$(1,0,-1/n,\ldots,-1/n)$. Ordinary end trace gives
$$
 K_T=1/2,\qquad K_Y=1/2+1/n,\qquad K_Q=1+1/n.
$$
Assume this trace supplies a single kinetic metric at a matching
scale, with connection components multiplying $T,Y$ and kinetic
coefficients proportional to $K_T,K_Y$. Canonical field rescaling
then gives $g^2\propto1/K_T$, $g'^2\propto1/K_Y$. Hence
$$
 g'^2/g^2=K_T/K_Y=n/(n+2),\qquad
 \frac{g'^2}{g^2+g'^2}=K_T/K_Q=n/(2n+2).
$$
Dock gives $3/5,3/8$, hub $2/3,2/5$. These reproduce the end figures
without identifying the primitive operator norms with couplings.
Changing $Y$ by a factor requires inverse rescaling of its coupling
to keep the vertex fixed. Even at fixed charge convention, independent
kinetic coefficients are invariant. The group quotient constrains
allowed weights, and the anomaly sums at 05:488–522 concern charge
traces. Neither relates those coefficients.

For example grant canonical fields and a neutral doublet vacuum with
$T=-Y=-1/2$. Its neutral mass term is proportional to
$(gW^3-g'B)^2$. The null field is proportional to $g'W^3+gB$,
coupling to $Q$ with $e=gg'/\sqrt{g^2+g'^2}$. Even a fixed $e$
admits **every** $s>0$ via
$g^2=e^2(1+s)/s,\ g'^2=e^2(1+s)$, giving $g'^2/g^2=s$.
With the usual doublet charged normalization the common mass factor
is $v^2/4$ multiplying $g^2$ and $g^2+g'^2$ respectively. Identifying
$s=r$ requires matching the two rates to these squared vertex strengths.
Identifying $x$ with the on-shell $1-M_W^2/M_Z^2$ further requires
matching the offices to pole mass squares with a common factor or
supplying the corresponding dynamical corrections. 05:708 and
08:114–116,443 give correspondences. No such mass calculation is
supplied there.

Other potential constraints have different domains.

* 04:33,52–55,183–186 compares the order unit and half-clock on the
  six-dimensional dock tensor space. Their absolute trace squares
  are $6$ and $6/4$, with opposite signs in the Hermitian split.
  More directly, 04:310 gives the positive anti-Hermitian plane under
  minus trace over six, with Gram $\mathrm{diag}(1,1/4)$.
  Extend minus normalized trace to the eight-dimensional tensor space.
  The hub unit there is the image of $U$, but the half-clock is the
  image of $W/2$. The ratio for $U,W$ is therefore 1. On the passed
  support the unit is instead $u/2$ and the half-clock $w/2$, so the
  same unit-to-half-clock rule gives 4 for $u,w$. The two maps cannot
  both be isometries even allowing an overall change of unit.
  The central Killing direction is null (also 03:197–198).
  Even imposing this tick ratio exactly on that frame leaves both
  hub countermodels intact. Transporting a fixed frame metric to the
  passed operators as the rate metric would be an additional axiom.
* 01:447–469 normalizes the one-link residue and separates the dressed
  coupling. 07:222–241 distinguishes the dock centre $(3,3;-2,-2,-2)$
  from the stabilizer centre $(1,1;-1,-1,0)$ by their matched sums
  1 and 0. Neither a Ward identity here nor identifying the photon
  by the acting centre (07:299–311) supplies a second kinetic equation.
  In particular 01:536,551 names kinetic terms by correspondence
  and places hypercharge in a relation across genres without specifying
  coefficients. If a separate rule fixed $g$ in the same normalization
  and at the same scale as $e$, then $x=e^2/g^2$ under the above
  matching. A word office needs a vertex identification to play that role.
* 08:411–422,459–464 distinguishes the count face from the first power
  required by the office rule. 08:176–179 also changes link content
  in the closed reads. Neither gives a relative line calibration.

**Verdict.** A chosen trace and read map can fix a ratio exactly.
The stated geometry and orthogonality alone leave one relative positive
scale on the two ideals after removing the common unit. Selecting the
physical metric, and matching it to a coupling or mass observable,
remain extra inputs.
