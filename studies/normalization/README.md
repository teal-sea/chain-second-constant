# What fixes the weak mixing angle?

**The frozen construction gives an interesting number, but the tested rules do not make it an independent physical prediction.** Two exact examples keep the same electric charge, photon residue, vacuum mass form and low-energy charged interaction, yet give different W/Z mass ratios. A stricter identification of two specific source directions excludes the candidate even if each gets its own units. The two results have different hypotheses.

This is a retrospective audit of `physical-superintelligence/chain-theory` at `a28db8998bce5bd5ef11195c05f13c86cd9dac5c`. The [original test](test-rule.md) and [normalization criterion](test.md) specify the rules. No fitting, changes of target, running to a chosen scale, or upstream code execution. The algebra below is our analysis. These are ordinary proofs with exact arithmetic checks, not a reconstruction of the entire model or a computer-verified proof in a theorem prover.

## What the published numbers mean

The weak chapter counts 17 of 36 nonzero letters at the whole face and 14 of 36 at the cut. It explicitly distinguishes their squares from what its rule for the entire W word returns (lines 411–415 and 459–464).[2] The whole square is $x_*=(17/36)^2=289/1296=0.22299382716\ldots$. The NIST table lists $x_{\rm OS}=1-(M_W/M_Z)^2=0.22305\pm0.00023$.[7] The gap is 0.244 of the quoted uncertainty. This measures proximity only, not the significance of a selected match.

The published vacuum calculation singles out a surviving direction: $C_{23}$ annihilates the vacuum and $C_{24}$ acts by $-2$ under the adopted rule (instruments, lines 1347–1361).[11] That identifies which combination remains massless in an interpretation of the action. It does not determine the normalization of the massive fields. In particular, the supplement distinguishes its unit of readout from a momentum propagator, which it does not construct (line 419).[20]

## A direct test: hold the physics fixed except for one coefficient

Grant an electric charge $e$ and a common mass coefficient $h>0$. Use the same physical generators $T_i=\sigma_i/2$, $Y=I_2/2$, $Q=T_3+Y$ in both examples. This is a fixed test doublet, not a claim about all of the source's matter. Use one positive, unitary-conjugation-invariant inner product on Hermitian matrices in each dimension 2, 3 and 4. Require the same lengths when matrices are embedded on matched support. The text motivates transport on support, not its promotion to this kinetic law.[13][20]

The [classification](transport.md) gives

$$B_d(X,Z)=a\left[\operatorname{Tr}(XZ)+b\operatorname{Tr}X\operatorname{Tr}Z\right],\qquad b>-1/4.$$

A support inclusion preserves both terms separately. The scalar in dimension four sets the strict lower bound on $b$. Fixing $B(Q,Q)=1/e^2$ determines $a=1/[e^2(1+b)]$ but leaves $b$ free. The two kinetic coefficients in the neutral basis are $x/e^2,(1-x)/e^2$, with $x=1/[2(1+b)]$.

For the [tree-level test](dynamics.md), take the charged mass coefficient to be $h$ and the neutral quadratic form to be $h(A^3-B)^2$ in connection coordinates. This equality of mass coefficients is an extra assumption. Solving the mass eigenproblem **with** the kinetic coefficients gives $M_W^2=he^2/x$ and $M_Z^2=he^2/[x(1-x)]$. Thus $x=1-M_W^2/M_Z^2$ in this extension. No radiative matching to physical poles is assumed to have been derived.

| Fixed electric calibration and mass form | $x$ | $M_W^2/(he^2)$ | $M_Z^2/(he^2)$ | $M_W^2/M_Z^2$ | $h$ times charged contact |
|---|---:|---:|---:|---:|---:|
| Ordinary trace, $b=0$ | 1/2 | 2 | 4 | 1/2 | 1/2 |
| Trace plus product of traces, $b=1$ | 1/4 | 4 | 16/3 | 3/4 | 1/2 |

The charged vertex squared $c^2=e^2/(2x)$ and $M_W^2$ change together. Their ratio $c^2/M_W^2=1/(2h)$ stays fixed. A universal Fermi strength, even if granted, does not choose between the examples. The source's three low-transfer cells themselves disagree (instruments, lines 1256 and 1283).[11] A neutral probe in the same test instead gives $x/(2h)$, so the alternatives are physically distinguishable, not just renamed fields.

The [combined calculation](joint.md) allows every $0<x<2/3$ under these additional hypotheses. To obtain $x_*$ one must set $b=359/289$, equivalently $K_Y/K_T=1007/289$ or $g'^2/g^2=289/1007$. These are **backward solutions**, not values derived from the geometry. The separate dynamics note also tests $x=3/8$; its broader family without the geometry permits $0<x<1$.

## Does a stronger reading remove the choice?

1. **The source really does specify a trace pairing.** The supplement uses ket-side multiplication, not the five-dimensional direct sum. The centre has unit norm and is $6iY$ on the tensor link, whose doublet has $Y=1/6$ (lines 175–179 and 279–285).[20] On one full read factor with the others spectators, $T_3^2=I/4$ and $Y^2=I/36$. The mixed trace vanishes. Promoting that pairing to a kinetic metric with electric generator $T_3+Y$ gives $K_Y/K_T=1/9$ and $x=9/10$. Even a common normalized linear weighting of these two squares cannot change their ratio, since they are proportional to the identity. This is not a calculation of the weak kinetic action from all 172 records. The tensor doublet is different from the near-block doublet in the table.
2. **Trace on the passed support** fixes $b=0$, hence $x=1/2$. Requiring compression to be the adjoint on the entire larger matrix space would also force this result. The full split traces instead give $3/8$ and $2/5$; the weak chapter says the running rows carry neither (line 428).[2] The count-level rate also gives $1/2$ if promoted to a mass-square ratio. The other whole-sink shares are $16/17,36/37,9/10$.[2][11] These calculations are not interchangeable. The ratio of link dressings is above one and cannot directly be a squared sine.[11]
3. **Keep the two original centre axes.** Suppose one identifies them with $Q,T_3$ as directions, counts one shared qubit, and sums the three end metrics orthogonally with exact common support units. The source axes are $(3I_2,-2I_3,0)$ and $(2I_2,0,-I_4)$.[11][20] Their squared lengths and cross term, divided by $a$, are $A=30+72b$, $D=12+32b$, $C=12+24b$. The squared normalized overlap $R=C^2/(AD)$ does not change under independent nonzero rescalings. On the physical side it is exactly $x$. But

$$4C^2-AD=216+480b>96,\qquad R>1/4>0.22328.$$

This excludes the candidate and the entire quoted one-uncertainty interval **only for this identification**. With the same corner parameter, two other metric solutions survive independent rescaling, near $x=0.302149$ and $0.640220$. A general mixing of the two axes that preserves the vacuum line escapes the bound. It changes the second direction, not merely its units. See the [referee calculation](referee.md).

There is a separate operator problem. The original centres are scalar on the shared qubit; the dock commutator check is also reported for all 172 records.[15][16] Neither scalar distinguishes the two qubit states, whereas electric charge $Q=\operatorname{diag}(1,0)$ does. Both scalars commute with the charged raising operator $E_{12}$, but $[Q,E_{12}]=E_{12}$. Even a linear combination of those scalars cannot repair this while keeping that charged action. The vacuum matching in the first test is a matching of neutral directions and their null line only, not a representation of the full charged algebra.

## Decision and replay

What would change the verdict: a source rule for a canonically normalized weak vertex in the same electric convention, with a matching to the on-shell quantity. In this tree test, the necessary charged-vertex result is $c^2/e^2=648/289$. A measured vertex would determine the angle but would not make it a prediction. No such derivation was identified in the examined passages. The conclusion does not exclude other physical constructions.

Use Python 3.10 or later, standard library only, from this study directory. Keep assertions enabled. Require **all four** exit statuses to be zero, not just an intermediate PASS message.

```text
python -I -B transport_test.py
python -I -B dynamics_test.py
python -I -B joint_test.py
python -I -B referee_test.py
```

The four notes give the derivations and source line numbers. [Verification](verification.md) separates the exact checks from the analytical reasoning. `SHA256SUMS` covers the files other than itself. No upstream executable, credentials or internal working notes are included.

Attribution: [A. D. Wissner-Gross](https://orcid.org/0000-0002-4818-7674) developed Chain Theory. Its paper and compendium are licensed CC BY 4.0. External literature cited in this study has separate authors and licenses. We restate selected arguments, change notation and add independent calculations; the analysis and extensions in this study are our own independent work. See [CREDITS.md](../../CREDITS.md) for full attribution and licensing.

## Sources

[2] https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/parts/08-cell-4-2-weak.tex
[7] https://physics.nist.gov/cuu/pdf/all.pdf
[11] https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/instruments.tex
[13] https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/parts/03-quantum-mechanics.tex
[15] https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/parts/05-gauge-structure.tex
[16] https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/parts/07-cell-3-2-photon.tex
[20] https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/papers/alpha/supplement.tex
