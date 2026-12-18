# A third coupling fixes the stopping point, and both starting values miss

Every number below is computed and asserted in `triangle.py` (standard library
only). The one-loop algebra is exact; the two-loop run is floating point.

## The stopping rule

Require the colour coupling to meet the other two at one scale:
`alpha_3 = alpha_2 = alpha_G` and `alpha_Y = alpha_G/k` at `Lambda`, so that
`x_UV = 1/(1 + k)`. `k = 5/3` gives 3/8 (a trace over one Standard Model
family, the SU(5) value) and `k = 1` gives 1/2 (a single-trace U(2) link).
This is the stopping rule of Georgi, Quinn and Weinberg:[10] two measured
couplings at M_Z fix both the scale and `x`, with nothing left to choose.

## One loop, exact

With `a = 1/alpha_em`, `a_s = 1/alpha_s` and `tau = t/(2 pi)`, the conditions
read `a = (1 + k) G + (b_2 + b_Y) tau` and `a_s = G + b_3 tau`. Eliminating
`G` and `tau`,

    x = P_k + Q_k (alpha/alpha_s),    P_k = s/D,    Q_k = 1 - (1 + k) s/D,

with `s = b_2 - b_3 = 23/6` and `D = b_2 + b_Y - (1 + k) b_3`, using the
coefficients derived in the [first test](lockcount.md).

- `k = 5/3`: `D = 67/3`, `P = 23/134`, `Q = 109/201`.
- `k = 1`: `D = 53/3`, `P = 23/106`, `Q = 30/53`.

At `k = 5/3` each family shifts `D` by `4/3 + 20/9 - (8/3)(4/3) = 0` and
leaves `s` unchanged, so the result does not depend on the number of families.
At `k = 1`, `D = 53/3 + (8/9)(n_g - 3)`.

Inputs, both measured, so every result below is conditional on them:
`1/alpha-hat(M_Z) = 127.930 ± 0.008`[5] and `alpha_s(M_Z) = 0.1180(9)`.[6]
`M_Z = 91.1880 GeV`[5] only sets the evaluation scale.

| Start | `x`, one loop | `t` | `Lambda` (GeV) | `1/alpha_G` |
|---|---|---|---|---|
| 3/8 | 0.207565 ± 0.000274 | 29.634 | 6.76e14 | 41.49 |
| 1/2 | 0.254478 ± 0.000286 | 39.471 | 1.26e19 | 52.45 |

The uncertainty comes almost entirely from `alpha_s`. Against the like-for-like
MSbar reference `0.23129 ± 0.00004`[5] the misses are `-0.0237` and
`+0.0232`, 593 and 580 times that uncertainty, on opposite sides. Against the
frozen on-shell target `0.22305 ± 0.00023`[7] they are `-0.0155` and
`+0.0314`. The difference between the two schemes, about 0.008, is smaller
than every miss.

## Two loops

RK4 upward from M_Z with step 0.01 in `ln mu`, two-loop coefficients
`b_ij = ((199/50, 27/10, 44/5), (9/10, 35/6, 12), (11/10, 9/2, -26))` in GUT
normalization, which follow from the general formulas of Machacek and
Vaughn,[12] and Yukawa terms neglected. Bisection on `x(M_Z)` finds the value
at which all three couplings meet.

- 3/8: `x = 0.210632` (`+0.003067`), `t = 29.150`, `Lambda = 4.17e14 GeV`.
- 1/2: `x = 0.257787` (`+0.003309`), `t = 38.873`, `Lambda = 6.95e18 GeV`.

The misses become `-0.0207` and `+0.0265` against 0.23129. With `b_ij = 0`
the same integrator reproduces the one-loop closed form to `1e-9` in `x`. An
earlier draft of the integrator dropped the substep index when refining the
crossing; that check caught it.

## Do the measured couplings meet?

Using `sin^2 theta-hat = 0.23129` at M_Z here only, the one-loop pairwise
crossings lie at `t = 25.43`, `28.60` and `34.61` for `k = 5/3`, and at
`43.20`, `40.82` and `34.61` for `k = 1`. They form triangles 9.2 and 8.6
units of `t` wide, not points.

## Observations, not results

- The `k = 1` triangle closes near the Planck mass,
  `1.220890e19 GeV`:[8] at 1.035 times it at one loop and 0.570 times it at
  two loops. The `x` at which it closes misses by more than 0.023 anyway.
- The minimal supersymmetric spectrum, placed at M_Z, changes the slopes to
  `b = (33/5, 1, -3)` in GUT normalization. Then `P = 1/5`, `Q = 7/15` and
  `x = 0.23091` for `k = 5/3`, while `k = 1` gives `P = 2/9`, `Q = 5/9` and
  `x = 0.25902`. Amaldi, de Boer and Fürstenau compared such unification
  conditions with the couplings measured at LEP.[11] These particles are not
  part of the source, have not been observed, and their mass scale is a
  further input. We show the comparison only to separate a failure of the
  stopping rule from a failure of the particle content.

## Verdict

The third coupling is a real stopping rule: with the Standard Model content it
leaves nothing to choose. Neither parameter-free starting value survives it.
The misses are hundreds of reference uncertainties wide and lie on opposite
sides, and two loops move them by only `+0.003`. A rescue needs new particles
between M_Z and `Lambda`, whose masses are further inputs. The stopping rule
and its failure for 3/8 with the Standard Model content are textbook
results;[10][11] the contribution here is only their application to the two
starting values this audit found.

## Sources

[5] https://pdg.lbl.gov/2024/reviews/rpp2024-rev-standard-model.pdf: J. Erler and A. Freitas, Electroweak Model and Constraints on New Physics, Review of Particle Physics (PDG 2024)
[6] https://pdg.lbl.gov/2024/reviews/rpp2024-rev-phys-constants.pdf: Physical Constants, Review of Particle Physics (PDG 2024)
[7] https://physics.nist.gov/cuu/pdf/all.pdf: CODATA 2022 recommended values, NIST table
[8] https://physics.nist.gov/cgi-bin/cuu/Value?plkmc2gev: CODATA 2022: Planck mass energy equivalent in GeV
[10] https://doi.org/10.1103/PhysRevLett.33.451: H. Georgi, H. R. Quinn and S. Weinberg, Hierarchy of Interactions in Unified Gauge Theories, Phys. Rev. Lett. 33, 451 (1974)
[11] https://doi.org/10.1016/0370-2693(91)91641-8: U. Amaldi, W. de Boer and H. Fürstenau, Comparison of grand unified theories with electroweak and strong coupling constants measured at LEP, Phys. Lett. B 260, 447 (1991)
[12] https://doi.org/10.1016/0550-3213(83)90610-7: M. E. Machacek and M. T. Vaughn, Two-loop renormalization group equations in a general quantum field theory (I), Nucl. Phys. B 222, 83 (1983)
