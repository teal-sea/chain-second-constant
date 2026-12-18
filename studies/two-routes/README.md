# Two routes: the phase exists in the extension, but the law is not unique

**Result.** Two toy networks give the same distribution of every transmitted operation up to an overall phase, at every integer distance. Their internal geometries give different probabilities on a single fixed test. The result is a finite counterexample to uniqueness from the stated data, not a prediction of the W and Z masses. Nothing was measured. No comparison to an experimental band was made.

## What the starting rules give

The frozen supplement uses one copy per link, contracts coefficient matrices at a join, and makes a read insensitive to a pair's global phase. It distinguishes its distillation rule from an ordinary quantum projection, and explicitly says it constructs no propagator.[1] The endpoints, ordinary Born probabilities, transport rule and additional detectors below are choices for this audit.

Use two independent paths A-C-B. Each path uses two 3 by 2 matrices with entries δ(s,S[x])/√2, where S injects the two labels into three. The central Bell bra gives T = E₁ᵀE₂/√3. For identical supports T = I/(2√3). Its squared norm is 1/6. Both centers succeed with probability 1/36. Closing A and B with two qubit Bell bras gives a bilinear amplitude Σ T₁ᵢⱼ T₂ᵢⱼ/2 = 1/12. The joint probability is 1/144, or 1/4 given the two centers. The endpoint outcomes are correlated: do not treat them as independent coin tosses.

Rephasing any whole pair only multiplies the amplitude. Moving one support from (0,1) to (0,2) gives 1/576; (1,2) gives zero with the other three fixed. Acting with diag(1,i) on both A copies while keeping a fixed detector gives zero. Transforming the detector too restores 1/144. Only the global phase blindness is general. A diagonal minus sign does not make a state odd under exchange. After both joins the two A labels are independent and uniform, so equality has probability 1/2. A fermionic exclusion rule or an antisymmetric projection would be extra. Binary paired filling preserves c−w, but that argument assumes binary occupancy and selects no handedness.

## A phase from moving planes

Add a rule: transmit by successive orthogonal projections between two-dimensional planes in a three-level system. Keep losses. In each triangle leave one axis alone. On the other axis a and the spare axis z, project from a onto x = a+z, then y = a−i s z, then a, where s is +1 or −1. Divide each outer product by its squared norm. The amplitude is λ = (1+i s)/4, from the overlap of the two intermediate lines. The complex orientations are specified physical inputs, not arbitrary phases of their kets. The construction uses no separately assigned edge phase. The choice of planes is not derived from the source.

Two triangles per axis give T = U/8 for these cases. The transmitted probability is 1/64 for every incident state in the base plane. Reversal takes the adjoint, and simultaneous changes of coordinates conjugate the return map. Equal loss follows from equal numbers of tilts of this particular size.

| signs on each axis | U | survival | common test | difference test |
|---|---|---:|---:|---:|
| +− / +− | I | 1/64 | 65/128 | 65/128 |
| ++ / ++ | iI | 1/64 | 63/128 | 65/128 |
| ++ / −− | diag(i,−i) | 1/64 | 65/128 | 63/128 |

**What the tests can access matters.** These are absolute click probabilities on separate preparations of the geometry, not clicks on the surviving output. For each triangle assume access to three normalized qutrits along the plane normals z, z−a, z−i s a. A left cyclic permutation of the three tensor factors has expectation equal to the product of consecutive inner products, λ. All individual ket phases cancel. Take V to be the product of these permutations, reversing the second axis cycles for the difference test. The binary effect (I + (V+V†)/2)/2 is between zero and identity because V is unitary. If the two return amplitudes are a₀ and a₁, it reads (1+Re(a₀a₁))/2 or (1+Re(a₀ conjugate(a₁)))/2. No hidden sign register or adjustable reference phase is read. Access to the normal states is an additional preparation, not inferred from one reduced density matrix. With only the outgoing state, I and iI are indistinguishable.

## The matched counterexample

Use three triangles per axis, six signs in all. One step transmits with probability 1/512 regardless of signs. Divide out that common loss in the following characters only, writing U = diag(A,B)/√8 with A and B the products of (1+i s) on their respective axes. Define C = mean(A conjugate(B))/8 and D = mean(AB)/8. Choose a subset of four signs uniformly among those allowed below, then choose the six signs fairly subject to its product. Resample independently at each step.

| law | subset and product | C | D | normal common test | plane swap test |
|---|---|---:|---:|---:|---:|
| E | two per axis, +1 | 1/4 | 1/4 | 2049/4096 | 329/576 |
| O | three on one axis, one on the other, −1 | 1/4 | 0 | 1/2 | 73/128 |
| control | six independent fair signs | 1/8 | 1/8 | 4097/8192 | 73/128 |

Fixing one four-sign product leaves every group of up to three signs uniform. For each subset only the constant term and its four-sign monomial survive expansion of AB. They contribute 1 and the imposed product. Conjugating B flips the latter exactly for an odd number from B, so the two C values coincide. Both laws preserve each axis distribution and mean U = I/√8. Their conditional single-system channels leave populations alone and multiply coherence by 1/4. Both are positive mixtures of unitary channels, with the same loss flag if failures are recorded without extra details.

Stronger: A conjugate(B)/8 takes values (1,−1,i,−i) with probabilities (3/8,1/8,1/4,1/4) in both laws. That ratio specifies the diagonal operation modulo global phase. Even multiple copies of the same output transformation, without a coherent bypass, cannot recover the missing distinction. The equality persists under independent composition. The mean determinant after k positive steps is (1/4)^k versus 0, and survival is (1/512)^k. A common unit-rate Poisson clock on the normalized maps gives coherence exp(−3t/4) in both, versus mean determinants exp(−3t/4) and exp(−t). Populations are stationary. These are decay modes, not particle poles.

The normal test reads (1+D/512)/2 for one six-triangle step. A separate test needs only the internal plane states P_y/2, not their normals. Swap the first two of these states within each axis, taking the product S of the two swaps. Its binary effect is (I+S)/2. Each swap has expectation (3+sᵢsⱼ)/8 from the trace overlap. The product detects a four-sign correlation, not the determinant itself. This is a second way to see the geometries differ, with no free phase. Neither test runs on the transmitted signal alone.

## What is missing

The two rules were constructed to test uniqueness. Neither was selected by physics. Mixing them preserves the same ordinary data and continuously varies D. Even a small-tilt cost depends on how tilts are drawn: for unit vectors u,v and generators I,X,Y,Z take the imaginary parts of v†gu. With squared overlap r and a uniform relative phase, the scalar variance is r/2; Pauli completeness gives sum of all variances 1, hence traceless total 1−r/2. Uniform rotation divides that total equally among three axes. A common rotation alone does not randomize the relative phase or fix r.

The next discriminating requirement is a microscopic composition rule that fixes joint orientations, including the first four-sign correlations, without looking at the target. Then one still needs dynamics identifying charged and neutral physical poles before computing x = 1−(M_W/M_Z)². No fitted weight, phase schedule selected by data, or novelty claim.

## Reproduction

Run `python -I -B acceptance.py` with Python 3.10+ and assertions enabled. It sums over all 64 words using symmetric polynomials rather than sampling masks, and checks permutation overlaps independently of the return projections. Small dyadic complex intermediates are exactly representable; non-dyadic probabilities use fractions. The proof of positivity and the all-distance extension above are analytic. See `verification.txt` for replay and negative controls. The two other scripts are independent component checks. In `support_check.py` the signs refer to excluded lines with the opposite orientation convention; in `response_check.py` support counts count labelled subset draws, not distinct sign words. Only the nonzero two-dimensional block of the channel matrix in its Choi representation is positive definite.

Attribution: [A. D. Wissner-Gross](https://orcid.org/0000-0002-4818-7674) developed Chain Theory. Its paper and compendium are licensed CC BY 4.0. External literature cited in this study has separate authors and licenses. We restate selected arguments, change notation and add independent calculations; the analysis and extensions in this study are our own independent work. See [CREDITS.md](../../CREDITS.md) for full attribution and licensing.

## Sources

[1] https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/papers/alpha/supplement.tex
