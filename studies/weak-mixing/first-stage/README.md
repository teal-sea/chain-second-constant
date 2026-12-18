# Chain Theory: does the 17/36 count predict weak mixing?

**The count is reproducible. The published W/Z calculation does not produce its square.** In that calculation the normalization derived from the 172 records cancels, leaving a result determined by the relative strengths of two channels.[2][11]

This is a retrospective audit of `physical-superintelligence/chain-theory` at `a28db8998bce5bd5ef11195c05f13c86cd9dac5c`. The scope is in `test-rule.md`. We treated the published sources as data and did not run upstream code. This is not a blind prediction, outside peer review or a proof checked in Lean.

## What the two routes compute

| Route | Result for comparison | What it measures |
|---|---:|---|
| Whole count squared | (17/36)² = 0.2229938272 | Fraction of operator labels with nonzero expectation, then squared.[2] |
| Restricted count squared | (14/36)² = 0.1512345679 | Same denominator, retaining only terms nonidentity at both ends.[2] |
| Equal-channel W/Z calculation | 1 − 784/1568 = 0.5 | Complement of the model's conditional rate ratio.[2][11] |
| CODATA 2022, on-shell | 0.22305 ± 0.00023 | 1 − (mass of W / mass of Z)², not a running or effective angle.[7] |

The first result differs from the last by 0.244 of the quoted standard uncertainty. That measures proximity, not the probability of a coincidence. The source distinguishes the count from the W calculation, reports no match across its 72 readings, and calls the physical correspondence an identification by name.[2][11]

## What is special about 17?

The specified pairing matches levels 0 and 1 while leaving the third qutrit level unused.[12] In that frame 17 of 36 labels contribute, including 14 for which neither side is the identity.[2] With the occupied qutrit coordinates fixed, rotating the qubit relative to the measuring operators allows just three whole counts: 17, 25 and 27. The corresponding restricted counts are 14, 22 and 24. Both 17 and 14 are minima, so minimality does not select which one to square.

The rotation with rows (3, −4)/5 and (4, 3)/5 preserves entanglement and the total squared weight in each of four sectors, but it raises the whole count from 17 to 25. Rotating the measuring operators with the state restores every amplitude. This tests what entanglement alone determines. It is not a counterexample to a model that fixes the relative orientation. The proof in `selection.md` concerns qubit rotations at fixed qutrit support, not all qutrit rotations.

If the 36 labels are drawn uniformly, 17/36 is already a probability of drawing a nonzero entry. Making it the sine of a physical angle and then squaring it requires a separate argument. Counting which terms are nonzero does not establish how much each contributes.

## The test that needs no measured angle

The conditional calculation uses a common normalization N, with N = 319 from the 172 records, or alternatives 201 and 67.[2] The W contribution is 784/N² and the Z contribution is 1568/N² because two equal, orthogonal contributions add.[2][11] Consequently **1 − (784/N²)/(1568/N²) = 1/2 for any nonzero N**. Changing the shared denominator cannot recover the whole-count square.

Assume the rate ratio W/Z represents the squared mass ratio, as proposed.[11] To get the candidate value x = 289/1296, the ratio Z/W would have to be 1/(1−x) = 1296/1007, about 1.287. The listed alternatives in the two-line calculation give Z/W multipliers 2, 4, 5, 7, 10, 17 and 37.[2][11]

**Bound.** Every listed pair obeys Zᵢ ≥ 2Wᵢ. Multiplying both sides by the same nonnegative coefficient for each pair and adding preserves the inequality. For positive total W, this gives 1 − W/Z ≥ 1/2. The bound also rules out all such mixtures, not just the individual cases. It does not cover different relative normalizations or a new interaction.

**Control that escapes the bound.** A separate reading gives equal W and Z values. Suppressing the extra channel also makes them equal.[2][11] Let f be the fraction of total W contribution from equal pairs in a mixture with the listed alternatives. Then Z/W ≥ f + 2(1−f). To reach 1296/1007 requires f ≥ 718/1007, about 71.30%. Mixing only the ratios 1 and 2 at exactly that fraction works. That fraction was solved for from the desired answer; it is not a prediction.

**If the outputs are actual masses instead**, exact equality would require their ratio to be √1007/36. It cannot be the ratio of two elements of the field generated over the rationals by √2 and √3, because 1007 = 19 × 53 represents none of its three quadratic subfields. This exact obstruction does not rule out approximations or taking square roots of field-valued rates. See `field.md`.

## What would change the verdict

For the proposed orthogonal sum Z = W + U, where U is the extra channel, the required **U/W = 289/1007**, about 28.70%, follows from the count square alone. The simple published calculation gives U/W = 1.[11] A derivation must independently fix the relative strength and explain why those rates represent the physical mass combination. The examined rules do not supply that link. This finding does not decide the separate conjecture about the fine-structure constant.

## Reproduction

Run `python3 -I -B whole_test.py` and `python3 -I -B second_check.py` in the extracted folder with assertions enabled. Both use only the standard library. The first checks exact rational coordinates, fixed and rotated counts, co-moving operators and selected ratio controls. The second independently checks the counts numerically and reproduces the normalization cancellation and mass comparisons. Its last illustrative measurements are rounded, not the CODATA reference used in the table. `Second-constant-check.md` gives the wider audit.

The expected whole/restricted pairs are (17,14), (25,22) and (17,14). The general rotation classification, field argument and mixture bound are written arguments, not exhaustive computer searches. The scripts do not reconstruct every closed expression in the source. The review notes come from separate AI sessions, not independent human reviewers.

Chain Theory texts: A. D. Wissner-Gross (CC BY 4.0). Analysis and notation are ours. [Credits and licenses](../../../CREDITS.md).

## Sources

[2] https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/parts/08-cell-4-2-weak.tex
[7] https://physics.nist.gov/cuu/pdf/all.pdf
[11] https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/instruments.tex
[12] https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/parts/01-framework.tex
