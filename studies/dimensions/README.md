# Is the apparent memory a shadow of something larger?

**Yes, as a model. But the shadow does not establish an extra dimension of space.** When two observers keep viewing the same object, their answers can be correlated even though neither observer stores previous answers. In this example a four-coordinate object reproduces the full passive benchmark exactly. A painted cube tumbling into a random orientation and then held still reproduces even the changed-view predictions. A single unmarked arrow cannot reproduce all of those predictions by linear projections.

The distinction is the twist around the arrow. Imagine an arrow sticking straight out of the front face of a cube. Turn the cube about that arrow. The front still points the same way, but the top has moved. The extra information can live entirely in ordinary 3D.

There is a way to test what stays fixed. Eight different orientations of a marked cube can give exactly the same three standard readings. Comparing the top of the cube with the lab's sideways direction instead exposes a difference. Asked twice, this new question gives matching records **2/3 of the time for a fixed cube, versus 1/2 for a particular moving cube**. These are probabilities in a model. No experiment was performed.

## What the two observers read

Take fresh pairs of signs a,b. At each event we see a match or a mismatch, z = ab = +1 or −1. Conditional on the entire hidden path, the pairs are independent, with P(a,b | t) = (1 + ab t)/4. Here t is the view of the object, between −1 and 1. This is a new conditional sampling rule for a run, not a deduction from the published construction. For one view it can be implemented with a fresh maximally entangled pair of qubits each time: with conjugation of the second measurement basis the probability is half the trace overlap of the two rank-one projectors. For projectors (I + a u·σ)/2 and (I + b v·σ)/2 this gives the stated rule with t = u·v. A classical sampler also suffices for these statistics. They do not establish entanglement.

The stronger passive benchmark in question.md specifies all 64 three-event probabilities. For a fixed view with random t held for the run, expansion of the sign law shows that the necessary and sufficient moments are

    E[t] = 0,    E[t²] = 1/3,    E[t³] = 0.

For time-varying views the corresponding products are across distinct events, not powers of a single variable. For a fixed view the three moments do not specify the whole distribution. For example, a fair choice between t = ±1/√3 once per run matches all 64 words. Its fourth moment is 1/9, whereas a uniform bias on [−1,1] gives 1/5. Each event contributes one factor of 1/4 to the sign-word probability. Each three-record pattern combines eight sign words.

For the hypothetical two-path detector, each sign contributes (1+i s)/4 in its lane. Recombining equal coherent paths gives the plus rate in question.md. Each lane survives with probability 8⁻ⁿ. Given the path, the mean one-step normalized relative phase is (1+t)/2. For settings fixed in advance, Cₙ = E[∏ⱼ ((1+tⱼ)/2)]. Equivalently Cₙ is the probability all n records are matches. The absolute plus rate is (1+Cₙ)/(2·8ⁿ). The normalized determinant mean Dₙ uses (1−tⱼ)/2 at each step instead. Neither is a particle mass.

At three events the plus and minus rates are 5/4096 and 3/4096 per launch. The weighted histogram of A times the conjugate of B divided by 8 on (1,−1,i,−i) is (3/8,1/8,1/4,1/4). Counting all 64 words equally would instead give (5/16,3/16,1/4,1/4). Even the correct mean 1/4 would not prove the histogram: (1/2,1/4,1/8,1/8) has that same mean and all four bins wrong.

## How dimension enters, and how it can disappear

Let q be uniformly distributed on the real unit sphere in d coordinates. Use one draw per run.

* **Read one coordinate.** For t = q₁, symmetry and ∑ qᵢ² = 1 give E[t²] = 1/d. Only d = 3 works. A raw fourth coordinate reduces the probability that two records agree to 5/8 instead of 2/3. No rescaling was introduced.
* **Read the direction of a shadow.** Project onto the first three coordinates and divide by the projected length, nonzero almost surely. By rotational symmetry this is a uniform 3D direction for every d ≥ 3. No set of views of this normalized direction alone can recover how many other coordinates there were. The normalization is a different physical postulate from reading a component directly.
* **Read a split of squared lengths.** For two perpendicular complementary subspaces of dimensions r,s > 0 let p be the squared fraction on the first subspace and t = 2p−1. Normalizing a standard Gaussian vector gives a uniform q by rotational invariance. The two independent squared lengths before normalization have densities proportional to x^(r/2−1) exp(−x/2) and y^(s/2−1) exp(−y/2) by radial integration. Changing variables to p = x/(x+y) and x+y yields a density proportional to p^(r/2−1)(1−p)^(s/2−1). Zero mean for t forces r = s by symmetry of the coordinates. Integrating gives E[t²] = 1/(r+1) for equal halves. Only 2+2 works. It makes p uniform on [0,1], just like the proportion (1+t)/2 for a uniform 3D arrow, since area on a sphere is uniform in height.

Thus the 2+2 split and the 3D arrow agree for **every passive run length**, not just the first three. For any specified sign word with k agreements among n events, the probability is

    2⁻ⁿ ∫₀¹ pᵏ(1−p)ⁿ⁻ᵏ dp = 1 / [2ⁿ (n+1) binomial(n,k)].

Both yield Cₙ = Dₙ = 1/(n+1). The plus probabilities per launch at three and four events are 5/4096 and 3/20480. The first and fourth records agree with probability 2/3. Replacing the shared draw by a fresh independent one each step leaves no correlations and fails the passive benchmark.

### Is 2+2 a convenient pick?

Within a specific class it is forced. Consider **every bounded homogeneous quadratic view** t = qᵀM q with M real symmetric, |t| ≤ 1 and d ≥ 3. No other dependence on hidden variables or gains is allowed. Orthogonal diagonalization gives eigenvalues in [−1,1]. Zero mean gives tr M = 0. For a uniform unit vector the fourth moments satisfy E[q₁⁴] = 3 E[q₁² q₂²] by rotating the first axis to (e₁+e₂)/√2 and using sign symmetry. Squaring ∑ qᵢ² = 1 fixes the second expectation at 1/[d(d+2)]. Therefore

    E[t²] = 2 tr(M²) / [d(d+2)] ≤ 2/(d+2).

For d > 4 this is too small. For d = 3 the trace-zero condition improves tr(M²) to at most 2: two eigenvalues of one sign have absolute values adding to the absolute value of the opposite one, at most 1. That gives at most 4/15. For d = 4 equality forces all eigenvalues to have magnitude 1, two of each sign. Conversely every such matrix gives the split just derived. This is selection by a stipulated toy control, not an independent prediction of that control. Dropping d ≥ 3 matters: a scaled planar quadratic with eigenvalues ±√(2/3) matches the three moments but has fourth moment 1/6 instead of 1/5. This is a counterexample, not a proposed gain.

## A stronger rival: one rigid 3D frame simulates all the splits

Represent a unit four-coordinate q as a quaternion. Its action on a 3D vector b (a purely imaginary quaternion) is the proper rotation F(q)b = q b q̄. Multiplication by a unit quaternion preserves length. Conjugation by cos(θ/2)+n sin(θ/2) rotates by θ about the unit axis n, so all rotations occur. Left multiplication preserves the uniform law of q, so F is uniformly oriented. The signs q and −q give the very same frame. Four normalized real coordinates have three continuous degrees of freedom, not four independent spatial directions in this interpretation.

For **any** view meeting the quadratic conditions take an orthonormal basis u,v of the positive plane in quaternion coordinates. Set a = vū and b = ūv. They are unit imaginary vectors since u,v are perpendicular. The real-linear map L(q) = −a q b is an orthogonal involution. It fixes u and v; on writing q = u w it becomes u(−b w b), which negates the two imaginary directions perpendicular to b and fixes the span of 1,b in w. Thus L has exactly the required positive and negative planes. The quadratic response is

    qᵀM q = ⟨q,L(q)⟩ = a · F(q)b.

The simulator is **pointwise**, not just a match of moments. Every permitted split translates into a pair of 3D axes. Conversely any such unit axes a,b give a split: choose a rotation u taking b to a, represent it by a unit quaternion, and put v = ub. Then v is perpendicular to u and the axis formulas recover a,b. The same F works for every setting in one run, even if later settings depend on earlier recorded answers. The argument also transports a hidden path qⱼ to a frame path F(qⱼ), without claiming the latter by itself is Markov. It does not cover coherent probes of signed amplitudes or views outside the assumed family.

The inverse Fᵀ is still a proper rotation. To keep the same response when transposing it, exchange the two viewing axes: a · F b = b · Fᵀ a. For u = (3,0,−4,0)/5, v = (0,1,0,0), q = (1,1,1,1)/2 the split and the direct rotation give −12/25. Transposing without exchanging axes gives +12/25. This is a different response for that q, even though Fᵀ and F have the same uniform distribution. At the identity rotation neither reading changes. Swapping the plane basis reverses both axes and leaves the direct reading unchanged. A mirror, in contrast, changes the sign of the determinant.

For example, q = 1 and q = i send the first axis i to the same direction but send j to opposite directions. A single direction has two continuous degrees of freedom, while the marked frame has three.

## Change the view instead of just waiting

Label three settings X,Y,Z. For one uniform arrow read its three Cartesian components. For the split, form the three signed sums of (q₀²,q₁²,q₂²,q₃²) with signs (++−−), (+−+−), (+−−+). These are precisely the diagonal entries F₁₁,F₂₂,F₃₃ of the same rotation. That means comparing each labelled face normal to its corresponding lab axis, not just measuring one face from three directions. Both models give the same one-event and two-event laws for all these settings, and the same repeated single-setting laws at arbitrary length.

**Record test.** Ask X, then Y, then Z. Count a success if the number of mismatches is even, meaning zero or two. An arrow gives 1/2 by inversion symmetry. The split and the right-handed frame give 7/12. The two models predict the same statistics for each pair of these records: every pair is independent and fair. It is the relation among all three that differs.

| Fixed hidden object, XYZ protocol | Mean z₁z₂z₃ | Even mismatches | Expected plus clicks per 49,152 launches |
|---|---:|---:|---:|
| Uniform 3D arrow | 0 | 1/2 | 54 |
| Four-coordinate split | 1/6 | 7/12 | 55 |
| Uniform right-handed 3D frame | 1/6 | 7/12 | 55 |
| Mirrored frame with labels held fixed | −1/6 | 5/12 | 53 |

These are absolute expectations, not measurements or a sample-size claim. The passive XXX control gives 60 expected clicks on that scale. XYZ changes the viewing settings while keeping the hidden object fixed. It is not the passive benchmark. The mirrored frame is a sign control. Reversing the labelling of a single view also reverses the parity signal.

**Why 1/6?** For a uniform proper rotation, flipping two rows or two columns preserves its law. A nonzero third moment of entries must therefore use each row and column once. Signed permutations of rows show these six determinant terms have equal expected signed values. Their sum is 1, so each contributes 1/6. By multilinearity this gives

    E[∏ⱼ₌₁³ (aⱼ · F bⱼ)] = det(a₁,a₂,a₃) det(b₁,b₂,b₃) / 6.

Here aⱼ,bⱼ are unit viewing axes, not sign outcomes. Its absolute value is at most 1/6 since neither oriented unit parallelepiped has volume above one. The proposed settings attain this bound. If either observer has only one fixed axis, the determinant vanishes and the whole experiment reduces to viewing a single uniform arrow. Similarly, regarding q as only a qubit ray erases an overall complex phase: taking right multiplication by exp(iθ) as that phase leaves F(q)i unchanged but in general changes the other two axes. Reading all three axes requires a frame reference, not just the ray. Neither this access nor the relative orientation distribution is given by changing a common basis.

The third moment is not the only check. With two views repeated twice (XXYY), the mean product of records is 1/15 for the arrow and 2/15 for the frame. The first follows from the uniform sphere fourth moments. For the frame, given its first column u, its second column is uniform in the perpendicular plane, so the conditional mean of its squared y component is (1−uᵧ²)/2. Multiplying by uₓ² and averaging gives the second answer. This test remains different even if the two handednesses are equally likely.

## Does the geometry actually move?

This is the limit of the sphere-passing-through-a-plane analogy. Let each passive tⱼ have second moment 1/3, as for the matched uniform projections. Conditional independence gives E[zⱼzₖ] = E[tⱼtₖ] for distinct events. If every consecutive triple matches, adjacent products have mean 1/3, so

    E[(tⱼ₊₁−tⱼ)²] = 2/3 − 2 E[zⱼzⱼ₊₁] = 0.

Thus the visible bias cannot change along the run, even if hidden coordinates move. In these models the appearance of memory comes from a shared cause, not a signal travelling from the last event to the next. With adjacent record-match probabilities no more than δ below 2/3, the mean squared step is at most 4δ. The squared sum of three steps is at most three times the sum of their squares, so the first-to-fourth match cannot be below 2/3 − 9δ. If the two-step pairs also satisfy that tolerance one can use a two-step jump and a one-step jump instead, giving 2/3 − 4δ.

The previous stationary rival chooses the next z with conditional mean (zⱼ₋₁+zⱼ)/4 given the past. Start with P(x,y) = (1+xy/3)/4 for the two records and draw the first sign of each pair independently and fairly, with the second fixed by z. Multiplication gives exactly the target triple because (1+xy/3)(x+y)/4 = (x+y)/3. The last two records have the starting pair law again. The correlation at lag k satisfies cₖ = (cₖ₋₁+cₖ₋₂)/4 from k = 2 onward, starting at 1,1/3. At lag three c₃ = 1/6, giving first-to-fourth agreement 7/12. At large lag the recurrence tends to zero (the largest magnitude drops at least by half every two steps), giving agreement 1/2. Neither number is the XYZ parity test despite the coincident fraction. This rival is not an exogenous sequence of matched uniform shadows with conditionally independent emissions. Dropping the fixed second moment allows, for example, tⱼ = zⱼ drawn in advance by the rival itself, which carries the whole sequence by assumption.

Multiplying the two transitions by the starting pair law reproduces every one of the 64 sign probabilities in each consecutive window. It does not reproduce the full four-event law. All four records are +1 with probability (1/4)·(3/4) = 3/16 for the ordered rival, versus 1/5 for a fixed uniform bias. The corresponding plus rates per launch are 19/131072 and 3/20480. The four-record probability for the fixed uniform bias includes the term z₁z₂z₃z₄/80. Removing it leaves every pair and triple unchanged, but gives the wrong four-record distribution.

### A movement that all three standard views miss

Write X,Y,Z for the three diagonal readings of the frame. Together with the unit length, they recover the four squared coordinates: for example q₀² = (1+X+Y+Z)/4, q₁² = (1+X−Y−Z)/4, with the other two by cycling X,Y,Z. They say nothing about the signs. For nonzero coordinates there are 16 sign choices, with q and −q representing the same rotation. There are exactly eight frames: if two unit quaternions give the same rotation, their quotient commutes with i,j,k and is therefore real, hence ±1. The exceptional zero-coordinate cases have probability zero under the uniform draw.

**Moving rival, a new assumption.** Draw the squared coordinates once as before. At every event independently choose fresh fair signs for all four coordinates. Each event separately has the uniform orientation law, but the path need not be invariant under all changes of reference axes. This rule singles out the three standard settings. Every sequence of X,Y,Z views, including repeats, has exactly the same sign-word law as for a fixed frame. Even infinite access to those settings would miss this motion.

**Crossed view.** Compare the second body axis with the first lab axis, so t = F₁₂ = 2(q₁q₂−q₀q₃). With fresh signs its conditional mean at fixed squared coordinates is zero. At distinct events the conditional product mean is also zero. With a fixed orientation the product mean is E[F₁₂²] = 1/3. Therefore two records of this same crossed view agree with probabilities 1/2 and 2/3 respectively. This needs independent choice of both axes. It distinguishes these two motion rules, not 4D from 3D. A single crossed view need not reveal every possible motion. If the saturation test above holds for all nine matrix entries under a common undisturbed path law, the whole frame is fixed along that path.

The hypothetical two-event detector offers a separate readout of this contrast. For 1,536 launches, a fixed frame gives 16 expected plus clicks and 8 minus. Fresh signs give 15 plus and 9 minus. The same 24 expected detections split differently. The record probabilities above assume access to the individual records, not just the detector outputs.

## What the source supplies

The frozen supplement gives the common U ⊗ Ū matching, an isotropic average on a pair, a finite monomial subgroup and three Pauli letters for a qubit.[1] It says the joined reads have no time order and it constructs no propagator.[1] None of these statements supplies our choice of a shared random **relative** frame between separate trials. As a check, the 32 qubit monomial unitaries act by conjugation as eight rotations, all preserving the z axis as a line. The four global phases give the same rotation. For a uniform draw the z diagonal entry always has square one, while the x and y entries each have mean square 1/2 (the relative phase sends the x axis to ±x or ±y equally). Trying to use that group directly as the relative frame therefore fails the passive control on the named axes. These eight discrete rotations are not the eight orientations at fixed generic diagonal readings above.

The useful next question is whether the construction physically makes both sets of reference axes available and preserves their relative orientation. Without them the mixed test is not a prediction of the source. Even with them, the exact 3D simulator means the test diagnoses access to orientation, not a fourth spatial dimension. There is still no assignment of W and Z poles or derivation of x = 1 − (M_W/M_Z)². No measured input or fit was used. This is an analytic extension with finite checks, not a formal proof or a priority claim.

Attribution: [A. D. Wissner-Gross](https://orcid.org/0000-0002-4818-7674) developed Chain Theory. Its paper and compendium are licensed CC BY 4.0. External literature cited in this study has separate authors and licenses. We restate selected arguments, change notation and add independent calculations; the analysis and extensions in this study are our own independent work. See [CREDITS.md](../../CREDITS.md) for full attribution and licensing.

## Sources

[1] https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/papers/alpha/supplement.tex
