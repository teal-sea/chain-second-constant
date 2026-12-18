# Internal AI check

This note is an internal AI check of the sibling reports, not external peer review.

Accept the **conditional non-identifiability** conclusion with a source clarification and a qualification on units. No second physical normalization established. The added primitive Gram test excludes the requested target even with independent units. Its exclusion of **all** angles does not survive that change. The charged operator obstruction does survive.

Review at `a28db8998bce5bd5ef11195c05f13c86cd9dac5c` against [test.md](test.md) and [test-rule.md](test-rule.md). I read the three sibling reports and their three checkers, checked critical implications in the pinned text and ran only my own finite checks. No independent reproduction of upstream censuses, survey of other constants, external data check or claim about every possible extension. Below, part filenames are under `compendium/tex/parts/`, instruments.tex under `compendium/tex/`, and supplement.tex under `papers/alpha/`.

## Independent units (joint.md:123-133)

Assume exact common corner units, the orthogonal sum over ends with one shared qubit and the named axes in both planes. Write $t=1+2b>1/2$. Scalar blocks of size $d$ have weight $d(1+db)$ after removing $a$. Hence the dock and hub diagonals and cross term are
$$
 A=36t-6,\quad D=16t-4,\quad C=12t.
$$
With one multiplier the equal second-column entries require $C=D$, giving $t=1$, then $C/A=2/5$ against $x=1/2$. This part is correct.

Under arbitrary independent real nonzero scalings the complete invariant for positive two by two Grams is $R=C^2/(AD)$. Necessity follows by cancellation. Match the two diagonals by square roots, then choose the relative sign to match the cross term. For the physical Gram in $(Q,T_3)$ this invariant is $x$. Here
$$
 R=\frac{6t^2}{(6t-1)(4t-1)},\qquad
 4C^2-AD=24(10t-1)>0 .
$$
In fact $1/4<R<3/4$ sharply since $6/[(6-1/t)(4-1/t)]$ decreases between these limits. Thus
$$
 22282/100000 < 289/1296 < 22328/100000 < 1/4 .
$$
Even freeing the physical angle from the corner formula cannot reach the supplied NIST band. The gap to its upper edge exceeds 0.02672 for every finite admissible $t$. This tests tolerance on the target alone, with exact Gram assumptions. It is no statistical comparison of unlike observables.

Keeping $x=1/(1+t)$, equality reduces to
$6t^3-18t^2+10t-1=0$. Signs at $0,1/2,1,2,3$ are $-,+,-,-,+$. Three disjoint sign changes exhaust the cubic, leaving exactly two allowed roots, in $(1/2,1)$ and $(2,3)$. These are genuine metric solutions under independent units. Orthogonal separate copies still have $R=0$.

Allowing an arbitrary real identification preserving the **vacuum** null line removes even the band obstruction. For source axes $p,q$, take the ordered orthonormal frame
$p/\sqrt A,(q-Cp/A)/\sqrt{D-C^2/A}$.
Send it to $Q,(T_3-xQ)/\sqrt{x(1-x)}$ in the scaled physical metric. This works for every positive physical Gram of this form, including the target, and keeps the first line. It changes the second direction in general. It need not preserve absolute vacuum action, charge units, periods or a prescribed mass conversion. A simultaneous passive relabeling cannot change a failed equality.

## Strong contrary reading from the source

**Substantive addition to transport.md:50-53 and joint.md:105-121.** The text does supply a bilinear form. Grant the normalized trace of 03-quantum-mechanics.tex:178. Supplement.tex:135-144 makes the identity unit and insertion important, and supplement.tex:279-285 explicitly induces $-\mathrm{Tr}_R(L_\xi L_\eta)/\dim R$ by ket-side left multiplication. It gives the acting centre norm squared one, against 30 for unnormalized direct sum and zero for the adjoint action. Supplement.tex:382-386 describes the 172 directions and their weighted insertion. It is too weak to discuss only invariance or orthogonality.

On one full read factor the normalized left trace reduces to the normalized tensor trace (the column multiplicity cancels). Suppress $i$. The source itself specifies $Y=C_{23}/6$ on this tensor doublet, acting by $1/6$ (supplement.tex:175-179), quite different from the near block $1/2$. Thus $T_3$ has square mean $1/4$, $Y$ has $1/36$, and their product has mean zero. Promoting **this** form to the kinetic metric with electric generator $T_3+Y$ gives $K_Y/K_T=1/9$ and $x=9/10$, outside the joint corner family. The charges are $(2/3,-1/3)$. Calling the unit centre itself electric instead gives zero mixed entry with $T_3$, incompatible with the required $x>0$. Its norm alone cannot settle this. The numerical coincidence with a sink share supplies no identification.

A unique functional fixes the value once the representation and product insertion are fixed. Even the same normalized trace $\tau_d$ evaluates
$d\tau_d((XZ+ZX)/2)+bd^2\tau_d(X)\tau_d(Z)$
for every $b$. These are possible invariant kinetic extensions, with no assertion that each is an allowed source read. Demanding the unmodified product on the passed corner forces $b=0$, hence $1/2$. The full plain split instead gives $3/8,2/5$ (08-cell-4-2-weak.tex:395-400,428-431). None of these prescriptions follows for the physical curvature terms merely by fixing the count unit. Instruments.tex:373-379 tags kinetic slots. 01-framework.tex:447,457-469 makes a strong one-link residue claim, which I grant for calibration. Supplement.tex:417-419 explicitly disclaims constructing a momentum propagator or transfer function. I found no common physical kinetic identification there.

## Support, algebra and family

03-quantum-mechanics.tex:171-178,204 grants conditional flat transport and a join on composed support. 01-framework.tex:208-212 and 08-cell-4-2-weak.tex:634 actually lose a ray. Supplement.tex:153 gives the transpose move. For a full smaller support $J^*J=I_m$, extension $JXJ^*$ preserves both traces in the metric, even with input transpose. Compression reverses it only on the corner. A chain needs compatible intermediate supports for full rank. Two orthogonal two-planes in four dimensions would compose to zero through compression. This example tests an inference from individual isometries alone, outside the claimed matched joins. The source passes two specific diagonals to $J\operatorname{diag}(1,-1)J^*,2JJ^*$ (08-cell-4-2-weak.tex:123-150). It does not thereby pass the entire link algebra isometrically.

For full Hermitians with full unitary invariance the diagonal quadratic form is a linear combination of sum of squares and square of sum by permutation symmetry. Spectral decomposition and polarization suffice. Testing a traceless direction then the identity on each connected corner forces $s_{mn}=a_n/a_m$ and common $b$. Exact corners give common $a>0$. Scalar positivity requires $1+db>0$, strongest at four. Without the full four-space scalar test this endpoint argument needs revision. Full compression adjunction tested against $I-P$ kills $b$, as does adding tensor compatibility because the two terms scale by $k,k^2$. Both are extra. The split ratio exceeds the corner by $2(1/n+b)$ at equal units. The primitive passed ratio $4t$ becomes $t$ after dividing clock and centre by two and four. Kinetic inversion gives $g'^2/g^2=1/t$ and exactly $0<x<2/3$. The target requires $b=359/289$ by inversion only.

The vacuum action is $-2v$ for $up+vq$ by instruments.tex:1347-1361, with other readings expressly distinguished. The shared restriction is $(3u+2v)I_2$, the dock pair action $u+2v$. Their kernels differ from the vacuum line. 07-cell-3-2-photon.tex:233-238 separates the acting and stabilizing generators. 05-gauge-structure.tex:74-78,286-290,522 distinguishes the weak copies and dock sixths and reports central commutation. Even if both centres share a qubit, every combination commutes with the charged ladder. With Hermitian generators and complexified brackets, $[Q,E_{12}]=[T_3,E_{12}]=E_{12}$ and $[E_{12},E_{21}]=2T_3$. An invertible neutral map cannot put both images in the one commuting direction $Y$. Transpose alone reverses brackets, with minus transpose appropriate for a stabilizing partner. No Gram solution repairs this. The abelian plane by itself poses no bracket test. This argument assumes the indicated charged action stays fixed.

## Dynamics and possible selectors

For the common tree ansatz the mass form in $(Q,T_3)$ has only entry $h$ in position 22. Eliminating the photon gives neutral inverse kernel $h+p^2x(1-x)/e^2$ for the massive coordinate and photon residue $e^2$ along $Q$. Thus $m_Z^2=he^2/[x(1-x)]$. Custodial equality gives $m_W^2=he^2/x$. Canonical ladder coupling squared $e^2/(2x)$ cancels at zero transfer to $1/(2h)=4G_F/\sqrt2$ for the stated projectors. Holding that vertex itself or the charged pole fixed removes the freedom. The illustrative neutral probes give $x/(2h)$, so neither the spectra nor all contacts coincide. Both reports' witness pairs pass. The Z-only interchange in dynamics.md applies on $(0,1)$, with both branches in the joint interval only for $1/3<x<2/3$. Instruments.tex:1252-1258,1294-1308 gives nonuniversal rate cells, so universal contact is a grant.

Additional rival worth reporting explicitly is instruments.tex:1122-1128,1132-1140. The dressing quotient is real source arithmetic. With $D_{23}$ as above in 01-framework.tex:467 and $D_{24}=(378+336\sqrt2)/184320$, the printed ratio is correct. It exceeds one (even $79+48+42+3$ over 31104 exceeds $(378+504)/184320$). The text records its mismatch with equal library offices and the half at the Z body and leaves the interpretation open. No unique rule there makes this a squared vertex ratio or a kinetic coefficient. Equal library offices as equal poles would require $x=0$ (08-cell-4-2-weak.tex:114-116,183-191).

Instruments.tex:1195-1207 and 08-cell-4-2-weak.tex:437-443 give a genuine count constraint by name. Equating the centre share with $x$ selects $1/2$ at count. The other shares $16/17,36/37,9/10$ exceed the corner ceiling. The separate whole and cut squares at 08-cell-4-2-weak.tex:411-415,459-464 yield no such conversion. Proximity of the whole square to the supplied band is insufficient under the frozen rule.

## Check disposition

No outcome-changing implementation error found by inspection. `transport_test.py`:21-48 samples diagonal units and tensor lifts. The proof carries the generality. `joint_test.py`:32-35 tests coordinate embeddings and transpose on matrix units, and line 59 tests common proportionality only. Lines 67-73 sample kernels. `dynamics_test.py`:61-85 checks the probe slope and a wrong vertex pairing, with normalization factored out. Keep assertions enabled.

`referee_test.py` passed with `python -I -B referee_test.py` under CPython 3.13.5, standard library only, assertions enabled. Single-process rational checks include the block sums, band and cubic signs, a match spoiled by a shear, and independent neutral inversion in centre coordinates at two positive transfers with $e=3,h=5$. The two joint witnesses give pole squares $(90,180),(180,240)$ and contact $1/10$ each. Swapping in the first squared vertex at the second pole gives $1/20$ and fails the contact criterion. Tensor trace and exact dressing division also passed. Continuous exclusions and root counts rely on the proofs above.
