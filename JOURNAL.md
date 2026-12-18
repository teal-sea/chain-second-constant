# Research journal

## Why a second number matters

Wissner-Gross's [fine-structure paper and working compendium](CREDITS.md) motivated a check: if the starting construction explains more than one physical constant, can it predict how heavy the W is relative to the Z? The [test rule](studies/weak-mixing/first-stage/test-rule.md) fixes the target and forbids choosing the rule by its agreement with data. This is retrospective. The standard of success is a calculation that makes the answer inevitable under explicit assumptions.

## What the published rules give

**Count versus strength.** The [starting check](studies/weak-mixing/first-stage/README.md) reproduces 17 nonzero entries out of 36. The square of that fraction is close to the on-shell reference, but the specified two-channel calculation gives equal strengths. For the share U/(U+W) to equal that square, U would have to be 289/1007 as large as W. That requirement comes from working backwards from the proposed answer.

**A failed repair.** [Changing phases](studies/weak-mixing/README.md) creates many near matches. Among 83,174,400 independent assignments in the finite family tested, 24,448 land in the reference band. None gives the exact proposed square. The counts describe this search, not odds that a physical theory is correct.

**A sharper counterexample.** The [normalization study](studies/normalization/README.md) keeps the electric charge, photon residue, vacuum mass form and low-energy charged interaction fixed. At tree level, two ways of weighting the fields still yield different values of the target: 1/2 and 1/4. The example challenges uniqueness under those conditions. It does not claim both models satisfy every conjecture in the compendium.

## What happens when we add new rules

These are our extensions, not results attributed to the author.

- [Matter at the ends](studies/ontologies/README.md). Start with an oriented link, assume four-dimensional chiral matter and cancel the anomalies. The smallest family has 15 internal components if the mirror partner of the seed is forbidden. Allow the partner and the minimum drops to 12. A list of particles alone does not set their interaction strengths.
- [Whole groups of states](studies/roadmap/ROADMAP.md). In a second extension, consistency ties together three excesses of matter over conjugate matter but leaves the number of copies open. This changed the question from what can be counted to what moves.
- [Two routes](studies/two-routes/README.md). Two networks can transmit the same distribution of operations at every integer distance, up to overall phase, yet behave differently when compared to a reference. A test that sees only transmission misses the difference.
- [Collective consistency](studies/collective/README.md). Identical click probabilities allow different hidden responses. Requiring each triple to belong to arbitrarily large interchangeable sets fixes a response of 1/4, but adds a testable correlation between events.
- [Memory or geometry?](studies/dimensions/README.md) A fixed hidden orientation can make successive observations look as if the system remembered the previous one. A marked cube can reproduce the changed-view predictions. The observations do not establish another dimension of space.
- [Persistence](studies/persistence/README.md). Two rotation rules look identical in ordinary readings. On a specified input, a detector with all four parts guesses the rule correctly 68.9% of the time with equal prior odds. Lose any one part and the best guess falls to 50%. Those are model probabilities. Nothing was measured. The strength of the surviving signal is still free, even to vanish.

## 18 December 2026: testing the slowest signals

The [propagation test](studies/propagation/README.md) asks what happens if one turn is one tick of a common clock. A positive sum of nonnegative fading signals cannot vanish after one tick and then reappear at the next. Yet the sum over six active directions in one charged block does exactly that when the orientation rule retains a signal. The individual terms cancel at one tick. A neutral signal also changes sign on every tick, regardless of that rule.

Looking only at even ticks hides the sign changes. It does not fix a second problem. Compare the slowest decaying signal in each sector. One tick leaves 2/3 of the neutral amplitude. Even the strongest allowed charged signal retains less in one tick than the neutral signal retains in two. In terms of exponential decay rates, the charged rate is more than twice the neutral rate whenever it exists. Reading those rates as masses would put the charged particle above the neutral one. Picking a different pair after seeing the result would change the test.

**Follow-up checks on the same single-link transfer.** Two sharper tests closed two natural rescue routes inside this split model:

- [Neutral roots](studies/propagation/roots.md). On the 4 by 4 neutral block, the canonical fractional power S^(1/n) stays positive and trace-preserving on neutral density matrices for every n > 0, with a sharp lower bound attained at the Bell singlet. Complete positivity is a stricter cone: an inert two-level spectator qubit gives a joint expectation W = (1 - a - 2b)/8 that is +1/16 at n = 1, 0 at n = 2, and strictly negative for every n >= 3. Exact Choi matrices confirm complete positivity only at n = 1 and n = 2. So the blocked transfer cannot come from a continuous-time completely positive semigroup.
- [Graded algebra](studies/propagation/algebra.md). Restricting to a rotation-closed, charge-graded unital *-subalgebra on which one-step T has nonnegative spectrum cannot save a charged signal either. Cubic products couple the spin-3/2 quartet Q and spin-1/2 doublet D (<Q1 Q1* Q1, D1> = -1 and <D1 D1* D1, Q1> = -4), so spectral projection exposes whichever eigenvalue is negative (-t for C > 0, -2t for C < 0). Every charged element in such a subalgebra lies in ker T.

**Corrections.** An early calculation checked the sign problem at a shift of one tick and treated that shift as special. The determinant actually fails at every odd shift. A second draft compared the weaker charged signal rather than the slowest one. The bound above uses the stronger signal, which has twice the amplitude multiplier. An intermediate draft of the fractional-power proof misstated the spin-flip transpose; the published proof uses the exact involution Theta(X) = (sigma_2 (x) sigma_2) X^T (sigma_2 (x) sigma_2) and keeps state positivity separate from complete positivity.

## 18 December 2026 (later): three frontier escape routes tested

We tested three structurally different mechanisms outside single-link discrete transfers in the [frontier study](studies/frontier/README.md):

- **U(2) network distillation (`distillation.md`).** Starting from a bare one-parameter Wilson link `exp(beta Re tr U)` (where `x = 1/2` identically), parallel fusion `w -> w^b` is exactly `x`-neutral, while 4D Migdal-Kadanoff coarse-graining (`k = 4, b = 4`) drives `SU(2)` stiffness down faster than `U(1)`. That moves `x` strictly below `1/2` (the right physical direction, `M_W < M_Z`), sweeping smoothly from `0.500` through `0.298` and `0.194` down to `0` with no interior fixed point. Hitting `0.223` requires choosing how far to run (an external stopping scale).
- **Continuous-time Lindblad dynamics (`lindblad.md`).** Classifying all 14 irreducible `SU(2)`-covariant GKSL jump multiplets on `(plane + level) x qubit` clears the discrete `n = 2` CP cutoff and achieves `0 < gamma_ch < gamma_neu` (`M_W < M_Z`) on four single-multiplet rays with exact rigid ratios `3/8` and `1/2` (the remaining nine decaying rays give `1`). Once two multiplets are combined, the ratio sweeps every positive rational in `(0, infinity)` (exact witnesses `1/200` and `4`).
- **Quantum Fisher Information geometry (`qfi.md`).** Gauge-invariant states carry zero QFI; on bipartite entangled link states with `SU(2)` isotropy and photon orthogonality (`I_{T3,Y} = 0`), a maximally entangled 15- or 16-state SM family gives `x = 3/8`, but varying Schmidt block weights sweeps `[0, 1]` and `F(c G) = c^2 F(G)` maps U(1) generator rescaling bijectively onto `(0, 1)`.

## 18 December 2026 (evening): where would the running stop?

The frontier tests showed that running lowers `x` from its starting value without ever stopping. A prediction needs a starting value and a stopping rule. The [stopping-scale study](studies/scale/README.md) tested three stopping rules against the two starting values found without free parameters, 1/2 and 3/8:

- **Fixed electromagnetic strength (`lockcount.md`).** At one loop, `x(mu) = x_UV - alpha tau C(x_UV)` exactly, with `C(3/8) = 109/24` and `C(1/2) = 5`. Any fixed `alpha`, including the source's `1/137.036`, leaves a one-parameter family. Landing in the reference band would need the stopping scale to about 4%: near `1e13 GeV` from 3/8, beyond the Planck mass from 1/2. Stopping at the Planck mass gives 0.152 and 0.255. The value 137.036 cannot be a boundary value anywhere between M_Z and the Planck mass.
- **Third coupling (`triangle.md`).** Requiring the colour coupling to meet the others fixes everything (Georgi, Quinn and Weinberg, 1974). With the Standard Model content it gives `x = 23/134 + (109/201) alpha/alpha_s = 0.2076` from 3/8 and `23/106 + (30/53) alpha/alpha_s = 0.2545` from 1/2 at one loop, 0.2106 and 0.2578 at two loops, against `0.23129 ± 0.00004`. The misses lie on opposite sides.
- **The source's own ladder (`ladder.md`).** The source reads its constant at zero momentum transfer, leaves its map to a momentum scale open and places no rung at the Z. Its strong-coupling ladder falls geometrically, by 1/36 per rung, where running is affine in the logarithm of the energy, and one rung outweighs all the gauge running up to the Planck mass. With a new postulate of one factor of 36 in energy per rung, the rung fixed in advance (`n = 6`) gives 0.2535 and 0.3663, and no rung in the table lands within 0.002 of either reference.

**Corrections.** A draft of the electromagnetic-strength test claimed that every reading of 137.036 as a high-energy boundary value needs a negative running distance; reading it as the SU(2) coupling alone is the exception, at 213 units of `t` above M_Z, far past the Planck mass. A draft of the ladder test called `n = 6` the only exponent the source writes; the metric chapter also writes a depth of 14, whose row misses too. It also misquoted the line of the source's `36^-6`, and presented a linearized rate as the one-loop change over one rung. A draft of the third-coupling integrator dropped a substep index; its zero-two-loop cross-check caught the error.

## 18 December 2026 (night): audit closed

The [verdict](VERDICT.md) summarizes the eleven studies: no second independent constant follows from anything tested. This edition is tagged `v1.0.0`.

## What would reopen the question

Across eleven studies, every single-scale product-group model leaves the relative `SU(2)` and `U(1)` coupling free, and running lowers `x` from its starting value without stopping on its own. The one standard stopping rule that leaves nothing to choose fails for both starting values found without free parameters, and the source supplies no stopping rule of its own. Within this scope, no second independent constant follows. Three things would reopen the question: a starting value other than 1/2 or 3/8, derived from a rule stated before comparison with the target; a map from the source's passage count to a momentum scale, which the source lists as open; or new particles whose masses the source itself fixes.
