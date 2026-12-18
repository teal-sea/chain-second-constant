# Did the 172-record model get a second independent constant right?

**No such prediction was established in the tests below.** The original paper specifies one candidate electromagnetic coupling. The companion volume does contain an unusually good numerical match for a different quantity, but explicitly rules out the proposed identification under the rules it tries. Nothing here excludes future extensions.

## What was held fixed

This audit used [Wissner-Gross's published source at a28db899](https://github.com/physical-superintelligence/chain-theory/tree/a28db8998bce5bd5ef11195c05f13c86cd9dac5c), without searching for new combinations. This is a retrospective check, not a blind prediction. A success needs both a rule picking the physical quantity independent of the measurement and agreement in the same convention. A different measurement of alpha, or something obtained from alpha alone using standard physical relations, would not count.

The [Lean statement, lines 1021–1029](https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/papers/alpha/lean/ChainAlpha.lean#L1021-L1029) returns a weighted count with multiplicities 79, 48, 42, 3 and normalization 31,104. The inverse candidate is 137.035999189566. [Conjecture 1](https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/papers/alpha/alpha.tex#L155-L160) identifies it with the low-energy coupling. The calculation does not specify a second measured constant. We checked the arithmetic, not a new Lean build.

## The interesting near-match: weak mixing

The on-shell quantity compares two particle masses: sin²θW = 1 − (mW/mZ)². [CODATA 2022, p. 2](https://physics.nist.gov/cuu/pdf/all.pdf#page=2) gives 0.22305 ± 0.00023. This is a specific convention, not the effective angle or a running coupling.

We counted the nonzero amplitudes for the paired three-state and two-state systems. There are 17 nonzero combinations out of 36; excluding the identity on either side leaves 14. These counts can be checked without rounding: for shifts x, y and phases z, w at the two ends, sum exp(2πi·j·(z/3+w/2)) over j = 0,1 for which (j+x) mod 3 = (j+y) mod 2. Each term is a sixth root of unity. Reducing the sum in the basis 1, exp(πi/3) gives 14 nonzero traceless pairs, 3 other nonzero pairs and 19 zero pairs.

| Published calculation | Result | Interpretation |
|---|---:|---|
| Whole count squared, (17/36)² | 0.2229938272 | 0.244 measurement uncertainties below CODATA if identified with the on-shell quantity |
| Cut count squared, (14/36)² | 0.1512345679 | Same pair, different count |
| Complement of the W/Z ratio in conditional Theorem 164.5 | 0.5 | The common factor cancels: 1 − (784/R²)/(1568/R²) = 1/2, including R = 319 from the 172 records |

[Chapter 164](https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/parts/08-cell-4-2-weak.tex#L389-L431) prints the two count squares but distinguishes them from the required W calculation. [The next section, lines 459–464](https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/parts/08-cell-4-2-weak.tex#L459-L464), says none of the proposed identifications works. The value 0.5 is a conditional internal ratio, not a demonstrated on-shell prediction either. The small gap for 17/36 is descriptive, not a significance test over the choices.

## Independent checks

The [body calculations, lines 357–383](https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/parts/10-cell-4-3-yukawa.tex#L357-L383), use additional structures. These are diagnostics if the internal quantities are interpreted as masses. They are not three predictions from the original photon formula. The one-link electron has value 4489; the full electron calculation gives 4489.0547730374. Holding that latter denominator fixed across all three particles gives:

| Mass ratio to electron | Full-body ratio | [CODATA 2022, p. 3](https://physics.nist.gov/cuu/pdf/all.pdf#page=3) |
|---|---:|---:|
| Muon | 206.586431 | 206.7682827 ± 0.0000046 |
| Tau | 3509.219729 | 3477.23 ± 0.23 |
| Proton | 1836.164052 | 1836.152673426 ± 0.000000032 |

The closest of these is the proton, still high by 6.20 parts per million. The text also specifically prints 8,242,641/4489 = 1836.186456 for the one-link comparison. That is high by 18.40 parts per million. Neither agrees to measurement precision. In the [strong-coupling chapter](https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/parts/09-cell-3-3-strong.tex#L60-L76), the scale sequence does not reach the Z boson, so there is no justified comparison to the standard strong coupling at that scale.

**What would change the verdict:** a derivation connecting the whole count, rather than the cut count or a different W/Z ratio, to the measured mass combination without using the measured angle to choose the rule. More digits of the square alone do not help.
