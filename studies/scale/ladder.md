# The source's own scale ladder is not a stopping rule

Every number below is computed and asserted in `ladder.py` (standard library
only). Exact parts use `fractions.Fraction`; floats appear only for logarithms
and measured inputs.

## What the source supplies

The source reads its candidate as the fine-structure constant at zero momentum
transfer, and calls its order-two term "a term of the value itself and not
the first term of a running" (`07-cell-3-2-photon.tex`, lines 36 and 625).[1]
It states that the map from its passage count to a momentum scale is open
(same file, line 656).[1] Its strong-interaction part records as an open
result that "the running reaches the Z body at no rung of the register tower"
(`09-cell-3-3-strong.tex`, line 70).[2] Its instrument table lists the weak
mixing angle as silent and the strong coupling at the Z as derived
(`instruments.tex`, lines 564 and 566).[4] There is no anchor, no rung at the
Z and no stopping event.

## Does the ladder behave like running?

The strong-coupling ladder is `g_k = (268 + 200 sqrt 3)/(24 * 36^k)`, falling
by 1/36 per rung, with scale `mu_k = 96 k` (`09-cell-3-3-strong.tex`, lines
100 to 117);[2] an alternative reading in the same passage falls by 1/81.

**Form.** At one loop each inverse coupling is affine in `ln mu`, so its
second differences on a uniform grid are exactly zero. On the ladder `1/g_k`
grows as `36^k`, with second differences `36^k * 35^2` (`81^k * 80^2`), never
zero. An affine map `k = c t + d` with `c != 0` carries a uniform grid in `t`
to a uniform grid in `k`, so the sampled sequence stays geometric, and a
sequence that is both geometric and arithmetic is constant. Matching would
require a logarithmic map `k(t) = ln((a + m t)/A)/ln 36`, a new postulate.

**Size.** With `alpha-hat(M_Z)^-1 = 127.930` and
`sin^2 theta-hat(M_Z) = 0.23129` (used only to split `alpha_em`)[5] and
`alpha_s(M_Z) = 0.1180`,[6] one-loop running from M_Z to the Planck mass
(`t = 39.436`) changes `alpha_Y`, `alpha_2` and `alpha_3` by factors 1.773,
0.598 and 0.162 (1.332, 0.773 and 0.402 in `g`). Over the first `ln 36`
above M_Z, the fastest coupling, `alpha_3`, falls by a factor of 1.47 (`g_3`
by 1.21). One rung is a factor of 36. Read as `alpha`, that is 5.8 times the
whole change of the fastest-running coupling up to the Planck mass; read as
`g`, it is 14 times.

## A new postulate and every row it produces

P (ours, not the source's): one rung is one factor of 36 in energy, with rung
0 at M_Z, so `t = n ln 36`. The source names no electroweak rung, so `n` is
free. Before computing any `x` we fixed `n = 6`, the exponent of the source's
scale `36^-6` in electron units (`06-cell-2-2-metric-and-horizon.tex`, line
1310).[3] With `x(n) = x_UV - n alpha C(x_UV) ln 36/(2 pi)`, using the slopes
`C` from the [first test](lockcount.md), the step per rung is 0.020248 for
3/8 and 0.022291 for 1/2:

| `n` | from 3/8 | from 1/2 |
|---|---|---|
| 1 | 0.354752 | 0.477709 |
| 2 | 0.334505 | 0.455418 |
| 3 | 0.314257 | 0.433127 |
| 4 | 0.294010 | 0.410836 |
| 5 | 0.273762 | 0.388546 |
| 6 | 0.253515 | 0.366255 |
| 7 | 0.233267 | 0.343964 |
| 8 | 0.213020 | 0.321673 |
| 9 | 0.192772 | 0.299382 |
| 10 | 0.172524 | 0.277091 |
| 11 | 0.152277 | 0.254800 |
| 12 | 0.132029 | 0.232509 |
| 13 | 0.111782 | 0.210218 |
| 14 | 0.091534 | 0.187928 |
| 15 | 0.071287 | 0.165637 |

At `n = 6` the values 0.253515 (3/8) and 0.366255 (1/2) miss the frozen target
`0.22305 ± 0.00023`[7] by `+0.0305` and `+0.1432`, and the MSbar reference
0.23129[5] by `+0.0222` and `+0.1350`. No row lies within 0.002 of either
reference. The metric chapter also writes a depth of 14 (line 124);[3] row 14
misses as well.

**Anchor.** Rung 0 at M_Z is part of P. Putting rung 0 at the electron mass,
`0.51099895069 MeV`,[9] the source's unit, shifts every row by
`ln(M_Z/m_e)/ln 36 = 3.374` rungs. The script prints those rows too
(`n = 4` to 24); none lies within 0.002 of either reference.

Holding `1/alpha_em = 127.930` at the top of the run instead of at M_Z gives
0.264 and 0.378 at `n = 6`, again misses.

## Look elsewhere

With steps of 0.0202 and 0.0223, the `±0.00023` band covers 2.3% and 2.1% of
the axis, so fifteen rungs would cross it by chance about one time in three.
After the fact, the nearest rows to 0.22305 are `n = 8` from 3/8 (`-0.0100`,
44 band half-widths) and `n = 12` from 1/2 (`+0.0095`, 41). Choosing `n` after
seeing the target would be fitting. Even a hit would only show that a coarse
grid crossed a narrow window: the starting value, the anchor and the energy
step would all be free choices.

## Verdict

The source supplies no stopping rule. Its ladder fails as Standard Model
running both in form (geometric, where running is affine in `ln mu`) and in
size (one rung exceeds the entire gauge running up to the Planck mass). Using
it as a stopping rule requires a new, non-affine postulate with its own
anchor, which the source does not contain.

## Sources

[1] https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/parts/07-cell-3-2-photon.tex: Chain Theory compendium, electrodynamics part (07-cell-3-2-photon.tex)
[2] https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/parts/09-cell-3-3-strong.tex: Chain Theory compendium, strong interaction part (09-cell-3-3-strong.tex)
[3] https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/parts/06-cell-2-2-metric-and-horizon.tex: Chain Theory compendium, metric and horizon part (06-cell-2-2-metric-and-horizon.tex)
[4] https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/instruments.tex: Chain Theory compendium, instrument tables (instruments.tex)
[5] https://pdg.lbl.gov/2024/reviews/rpp2024-rev-standard-model.pdf: J. Erler and A. Freitas, Electroweak Model and Constraints on New Physics, Review of Particle Physics (PDG 2024)
[6] https://pdg.lbl.gov/2024/reviews/rpp2024-rev-phys-constants.pdf: Physical Constants, Review of Particle Physics (PDG 2024)
[7] https://physics.nist.gov/cuu/pdf/all.pdf: CODATA 2022 recommended values, NIST table
[9] https://physics.nist.gov/cgi-bin/cuu/Value?mec2mev: CODATA 2022: electron mass energy equivalent in MeV
