# What one joined object can reveal

**The original two-letter records miss a correlation that a joint measurement can detect.** In the extension tested here, two different rules give exactly the same ordinary rotations. With both rules equally likely and one specified input, the best joint measurement guesses the rule correctly **68.9%** of the time. Discard any one of the four parts and success falls to **50%**. These are calculated probabilities in a hypothetical experiment. Nothing was measured.

The rules are alternatives, not predictions. Ordinary rotations allow a continuous range of signal strengths, including zero. The opposite trace choices give the largest effects in the specified class. Selecting maximum retention would itself be a new physical assumption. We did not derive a second constant.

## What the starting construction supplies

The supplement describes a join on two qutrits, an unread factor, a normalized one-copy state and 172 two-letter or commutator records. It distinguishes weights from frequencies and excludes repeated fresh instances of one link. See lines 89, 94, 108, 290 to 313 and 347.[1]

Write Φd for the unit vector with equal amplitudes on the d matched pairs. Contract the two embedded Φ2 links with ⟨Φ3| on their qutrits. Only the two terms with equal indices remain, each with amplitude 1/(2√3). The squared norm is 1/6. Reinserting Φ3 and normalizing leaves Φ3 ⊗ Φ2; tracing out the spectator leaves that state untouched. Regrouping by left and right ends gives Φ6. The product is across **pairs**, not across the left and right ends.

On Φ2 the laboratory Pauli correlations are (1, −1, 1) along equal axes, or (1, 1, 1) with the conjugated basis on one side, since the expectation is tr(AᵀB)/2. A commutator on a single maximally mixed slot has zero expectation. The product of operators is not an independent sample. In particular (X⊗X)(Y⊗Y)=−Z⊗Z; the algebra alone does not add another observation.

## What we added

Rotate just the right half: W=D(V)⊗U. A matched change of basis on both halves would leave Φ6 unchanged. Draw V=cI+i x·σ uniformly on the unit three-sphere, with Pauli matrices σ. Use either a spin-one action D or the **split** D(V)=V⊕1. The split uses a distinguishable two-dimensional plane and a reference level. We add this action, the drawing law and the right to make joint measurements. For the propagation question we also add independent successive steps. These are not rules extracted from the source.

At fixed V,U the rotated state is still a product of two rotated entangled pairs. Delete either member of a pair and its partner is maximally mixed, independent of the rotation. The intact pair depends only on its own turn. After averaging, any two laws with identical individual turns in distribution therefore agree on all four three-slot reductions, and on every smaller reduction. The reductions need not themselves be maximally mixed. In particular **no linear combination** of the 169 products and three commutator differences can distinguish the laws by expectation. This statement concerns the support of those operators, not a reinterpretation of the supplement's trace weights as measurement statistics.[1]

### Baseline: shared versus independent turns

Measure matching total-spin labels at left and right. Use the conjugate projector on the left. The joint probability is tr(B W A W†)/6 for projectors A,B in the right-hand convention. This requires comparing the two readings, not just measuring one side. Shared turns preserve the label exactly. For independent turns factor out the shared turn and average the relative qubit by the four Pauli conjugations, which send any two-by-two matrix X to tr(X)I/2. For spin one the label dimensions are 4,2 and the independent table is their outer product divided by 36. For the split, the plane has ranks 3,1 with table entries dᵢdⱼ/24 and the fixed level contributes its own diagonal cell 1/3. The tables in `sectors_test.py` also check a relative half-turn.

| Probability that the labels agree | Shared | Independent | Relative half-turn |
|---|---:|---:|---:|
| Spin one | 1 | 5/9 | 11/27 |
| Plane plus reference level | 1 | 3/4 | 2/3 |

As a separate calibration, two qubit Bell pairs allow a swap of the pairs using local swaps at both ends. Two identical pure states give swap mean 1. Independent Haar states each average to I₄/4, giving swap mean 1/4. Guess shared on the symmetric outcome and independent otherwise: success 11/16 for equal priors. One alone has identical means under the two hypotheses. The calibration needs extra pairs; the following read does not.

## Two trace rules with identical ordinary rotations

Take the split action. Choose U=V for ε=+1 or U=V⁻¹ for ε=−1. The **positive rule** uses ε=sign(c), the **negative rule** its opposite. The control flips a fair coin. No observer gets ε or V. Inversion preserves the law at each c, so U remains Haar. An ordinary three-dimensional rotation R cannot distinguish the lifts V and −V. They are equally likely and the two trace rules choose opposite branches on opposite lifts. Hence given R the second ordinary turn is R or its inverse with equal probability under all three laws. This is a joint law, not independence.

For every selector depending only on c through the conditional mean b(c)=E(ε|c), the same fair joint law holds precisely when b(−c)=−b(c) almost everywhere: the conditional forward probability for a generic R is 1/2+(b(c)+b(−c))/4. Self-inverse turns have measure zero. A fixed forward direction does not meet this condition.

### What one detector reads

In orthonormal vectorized coordinates (I,iσⱼ)/√2, with a separate unit reference vector s on the qutrit pair, the state is

    (√(2/3)(c,x), 1/√3) ⊗ (c, εx).

Let ρ₊, ρ₋, ρ₀ be the averaged densities for the two rules and the coin. In Δ=ρ₊−ρ₋ only scalar-to-axis entries of the qubit pair can survive, with factor 2|c|xⱼ. Axis parity forces exactly one matching spatial coordinate from the qutrit pair; an additional c would be odd, leaving s as its other coordinate. The sphere gives c density (2/π)√(1−c²) and E(|c| xⱼ²)=4/(15π), by taking a third of E(|c|(1−c²)). Thus

    Δ = κ M,    κ = 8√2/(45π),
    M = Σⱼ (|s⟩⟨j| + |j⟩⟨s|) ⊗ (|0⟩⟨j| + |j⟩⟨0|).

The coordinate (s,0) connects to all three (j,j). This star gives eigenvalues ±√3 and two zeros. The three other pairs (s,j) ↔ (j,0) each give ±1. The star's two zero vectors are the differences between the three leaves. Ten more zeros lie outside these ten coordinates within the 20-coordinate representation, and 16 outside that representation. **Rank 8, full nullity 28.** The trace norm is κ(6+2√3).

Let S be the sign of M, zero on its kernel. Report positive using the effect (I+S)/2. This reads each positive eigenspace as yes, each negative one as no, and flips a coin on the null space. A binary effect E has success 1/2+tr(EΔ)/2 for equal priors. Each diagonal entry of E in this eigenbasis lies between zero and one; choosing the positive eigenspace attains the upper bound. Optimality is for the prescribed input and arbitrary joint measurements, not optimization over all possible input states.

The coin density is (ρ₊+ρ₋)/2. Every edge of S is odd in the qubit branch, hence tr(Sρ₀)=0. With g=4√2(3+√3)/(45π), the **absolute** probabilities are:

| Rule | Positive click | Negative click |
|---|---:|---:|
| Positive | 1/2+g (68.9%) | 1/2−g (31.1%) |
| Negative | 1/2−g (31.1%) | 1/2+g (68.9%) |
| Coin | 1/2 | 1/2 |

The ordinary return to Φ6 has probability E[(2c+1)²c²]/9=1/12 in every case, using E c²=1/4, E c⁴=1/8. It cannot replace this detector. The detector needs a common identification of the two vector bases and a coherent relative phase between the plane and the reference level. A common rotation preserves the contracted sum over j. Averaging over independent frames or dephasing the plane against the level erases it. A global phase has no effect. Removing any one physical slot also erases it, as checked directly in `detector_test.py`. The all-four-slot support is necessary in this class; the particular detector is only one construction.

## How much is forced?

For c>0 set u=(1−c²)^(5/2) and f(u)=b(c). Write C=∫₀¹ f(u) du. The derivative du=−5c(1−c²)^(3/2)dc gives E[b(c)c(1−c²)]=4C/(5π). This substitution makes the **weighted** integral uniform, not the original distribution of u. Repeating the parity argument above gives the whole single-use density

    ρ(b) = ρ₀ + C Δ/2.

It determines the whole averaged channel T(X)=E[W X W†]: the (i,j) left block of the density is T(|i⟩⟨j|)/6. No further one-use choice of test or input can separate two selectors with the same C. Every C from −1 to 1 is attainable even deterministically: set f negative on an interval of length (1−C)/2 and positive elsewhere, then extend b oddly. Equality at an endpoint forces f constant almost everywhere since |f|≤1. Only the two extreme prescriptions maximize magnitude, up to null sets. The fair coin has C=0.

**A pair of rules that fool every one-use test.** Set f negative on the first quarter for rule A and on the last quarter for rule B, positive elsewhere. Both give C=1/2. With independent fresh turns their channels remain identical under repetition. For two specimens sharing the same draw, require the first detector to click positive and the second qubit pair to return to its starting state. Conditioned on the turn that second probability is c². The joint probability is

    1/8 + g ∫₀¹ f(u) w(u) du,    w(u)=1−u^(2/5).

Indeed, the constant half of the first effect contributes E[c²]/2. The remaining integrand acquires one factor c². Since w decreases strictly, B gives the larger click probability. The gap exceeds 3g/40: twice the quarter length times w(1/4)−w(3/4) exceeds 3/40, by the fifth-power inequalities in `selector_test.py`. This distinguishes these particular rules with an extra shared specimen; it does not identify an arbitrary rule. Two independent draws do not give that test.

## Propagation and the mass question

Let Q project onto the plane times qubit, G=Q−2I/3. This block label is conserved. An operator X from the reference block to the plane block has [G,X]=X, called charge +1 here. This is a mathematical grading, not an assignment of electric charge. On its two qubit-scalar directions the mean vanishes because E V=0. On its six qubit-traceless directions the action is V⊗Ad(U), where Ad(U) sends M to UMU†. There is no extra factor of ε.

Set K=Σσⱼ⊗Jⱼ with (Jⱼ)ₐᵦ=−i εⱼₐᵦ. Averaging over the unit axis n=x/|x| eliminates odd powers and gives E nᵢnⱼ=δᵢⱼ/3. In the rotation matrix of Ad(U), its even part gives the scalar c(4c²−1)I/3 and its odd part combines with i x·σ to give −(2/3)b(c)c(1−c²)K. The scalar term integrates to zero. Consequently T on this block is −8C K/(15π). From K²=2I−K and tr K=0, its multipliers are −8C/(15π) four times and +16C/(15π) twice. The adjoints give the same spectrum. At C≠0 the per-step magnitudes have ratio two. **The scale is free, even to vanish.** The ratio compares amplitudes, not logarithmic decay rates or particle masses.

All admissible rules agree on neutral operators. In the plane block, for the tensor of two vector components represented by a 3×3 coefficient matrix Y, Haar averaging gives tr(Y)I/3 for forward turns and Yᵀ/3 for inverse turns, by the rotation second moment. Their equal mixture therefore has multipliers 2/3, 1/6, −1/6 on trace, symmetric traceless and antisymmetric parts. Two block identities are fixed; the remaining nine neutral directions, single vectors, vanish. Independent steps give powers of T, so the two opposite trace prescriptions agree after an even number of steps. A new measurement after one step is different from observing only the final state after two.

The two charged groups do not form a small closed interaction under ordinary matrix commutators. With adjoints included, the four-dimensional group acts on a symmetric three-space and two source states, leaving an antisymmetric line inert. Tracelessness bounds the generated dimension by 24, attained by explicit brackets. Adding G and Z=(2 SWAP−I₄)⊕0₂ permits one additional independent neutral direction, giving 25. The two-dimensional group with adjoints already generates all 35 traceless directions on six states. Thus the 14 starting directions of both groups with adjoints and the two neutrals generate 35. These are operator dimensions, not particle counts. `closure_test.py` checks the actual K eigenspaces and the unprojected brackets. The result does not rule out different composition rules or smaller subsets.

The supplement says it constructs no propagator or momentum-transfer function (line 419).[1] This extension supplies no rule taking these channels to W and Z mass poles either. The target x=1−(M_W/M_Z)² remains unpredicted by this route. No empirical input, tuning, novelty claim or external validation enters this result.

## Reproduction

Use the five scripts in this directory, not earlier working copies. Python 3.13, standard library only. Run from inside the study directory with assertions enabled. Set PY to an absolute Python executable. On Linux:

```sh
set -eu
sha256sum -c SHA256SUMS
for f in sectors_test.py transfer_test.py closure_test.py selector_test.py detector_test.py; do
  "$PY" -I -B "$f"
done
```

`question.md` is the starting brief. `sources.json` records the source identifiers and URLs only; its quoted passages are not reproduced in this public copy. `verification.txt` gives the outputs and challenged cases. Algebraic identities for continuous laws are analytic arguments accompanied by finite exact checks, not formal proofs. The percentage labels use rational bounds. No upstream code is required.

Attribution: [A. D. Wissner-Gross](https://orcid.org/0000-0002-4818-7674) developed Chain Theory. Its paper and compendium are licensed CC BY 4.0. External literature cited in this study has separate authors and licenses. We restate selected arguments, change notation and add independent calculations; the analysis and extensions in this study are our own independent work. See [CREDITS.md](../../CREDITS.md) for full attribution and licensing.

## Sources

[1] https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/papers/alpha/supplement.tex
