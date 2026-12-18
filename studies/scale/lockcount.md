# Holding the electromagnetic strength fixed does not stop the running

Every number below is computed and asserted in `lockcount.py` (standard
library only). Exact parts use `fractions.Fraction`; floats appear only for
logarithms, exponentials and pi.

## Setup

Named postulates: one-loop running with the Standard Model content, `n_g = 3`
families and `n_H = 1` Higgs doublet (inputs, not derived); a starting value
`x_UV` at an unknown scale `Lambda`; `t = ln(Lambda/mu) > 0` and
`tau = t/(2 pi)`. Write `A = 1/alpha_2` and `B = 1/alpha_Y` in the
normalization `Q = T3 + Y`, so `x = A/(A + B) = g'^2/(g^2 + g'^2)` and
`1/alpha_em = A + B`. Each inverse coupling runs as
`d(1/alpha_i)/d ln mu = -b_i/(2 pi)`.

## Coefficients

From `b = -(11/3) C2(adjoint) + (2/3) sum_Weyl T(R) + (1/3) sum_scalar T(R)`,
with `Y^2` summed over components for U(1):

- `b_Y = (20/9) n_g + (1/6) n_H`
- `b_2 = -22/3 + (4/3) n_g + (1/6) n_H`
- `b_3 = -11 + (4/3) n_g`

At `n_g = 3`, `n_H = 1`: `b_Y = 41/6`, `b_2 = -19/6`, `b_3 = -7`, and
`b_1 = 41/10` in the normalization `alpha_1 = (5/3) alpha_Y`.

## Theorem: a fixed electromagnetic strength selects no stopping point

If `x(Lambda) = x_UV` and `alpha_em` takes any fixed value `alpha` at the low
end of the run, then exactly

    x(mu) = x_UV - alpha tau C(x_UV),    C(x) = x b_Y - (1 - x) b_2.

The identity is checked in exact arithmetic at six rational points.
`C(3/8) = 109/24` and `C(1/2) = 5` are both positive, so `x` falls strictly
as the run lengthens. Fixing `alpha`, including the source's candidate
`1/137.036`, leaves a one-parameter family in `t`. Some further rule must fix
`t`.

The two slopes depend on different things. `C(3/8) = 55/12 - n_H/24` does not
depend on the number of families: a complete family adds `4/3` to `b_2` and
`20/9` to `b_Y`, and `(3/5)(20/9) = 4/3`, the same ratio `3/5` that makes
`3/8` the point where `alpha_1 = alpha_2`. `C(1/2) = 11/3 + (4/9) n_g` depends
on the number of families but not on the number of Higgs doublets.

## What a stopping rule would have to deliver

These are inverse computations: they run backwards from a measured value and
are not predictions. Inputs: `alpha-hat(M_Z)^-1 = 127.930 ± 0.008` in the
MSbar scheme, and the like-for-like reference
`sin^2 theta-hat(M_Z) = 0.23129 ± 0.00004`.[5] The frozen on-shell target of
this audit is `0.22305 ± 0.00023`.[7] The required log is
`t_req = 2 pi (x_UV - x_ref)/(alpha C)`.

| Start | Reference | `1/alpha` | `t_req` | `Lambda/M_Z` |
|---|---|---|---|---|
| 3/8 | 0.23129 (MSbar) | 127.930 | 25.435 | 1.11e11 |
| 3/8 | 0.22305 (on-shell) | 127.930 | 26.893 | 4.78e11 |
| 3/8 | 0.23129 (MSbar) | 137.036 | 27.245 | 6.80e11 |
| 1/2 | 0.23129 (MSbar) | 127.930 | 43.198 | 5.76e18 |
| 1/2 | 0.22305 (on-shell) | 127.930 | 44.523 | 2.17e19 |
| 1/2 | 0.23129 (MSbar) | 137.036 | 46.273 | 1.25e20 |

The third and sixth rows pair a zero-momentum coupling with an M_Z reference
and are an illustration only. With `M_Z = 91.1880 GeV`[5] and the Planck mass
`1.220890e19 GeV`,[8] `ln(M_Pl/M_Z) = 39.436`. Starting from 3/8 the run must
stop near `1e13 GeV`; starting from 1/2 it must continue past the Planck mass.
Either way the stopping log must be fixed to within `0.0407` (3/8) or `0.0370`
(1/2) to land inside the `±0.00023` band: `Lambda` to about 4%. The difference
between the two reference schemes alone moves the required stop by 1.46 (3/8)
or 1.32 (1/2) units of `t`.

## A natural single scale: the Planck mass

Fixed before computing: stop at `M_Pl`, and separately at the reduced Planck
mass `M_Pl/sqrt(8 pi)`.

| Start | Stop | `t` | `x` |
|---|---|---|---|
| 3/8 | `M_Pl` | 39.436 | 0.152180 |
| 3/8 | `M_Pl/sqrt(8 pi)` | 37.824 | 0.161289 |
| 1/2 | `M_Pl` | 39.436 | 0.254694 |
| 1/2 | `M_Pl/sqrt(8 pi)` | 37.824 | 0.264722 |

All four miss both references by more than 0.02.

## Can 1/137.036 serve as the boundary value?

No reading admits it between M_Z and the Planck mass. Above M_Z,
`d(1/alpha_em)/d ln mu = -(11/3)/(2 pi) < 0`, so `1/alpha_em < 127.930` at
every higher scale; reaching 137.036 needs `t = -15.60`, below M_Z. The same
holds for `alpha_Y` alone (`t = -35.58`). If 137.036 is the inverse unified
coupling, with `alpha_2 = alpha_G` and `alpha_Y = alpha_G/k` at `Lambda`,
then `1/alpha_em(Lambda) = (1 + k) 137.036`, which is 365.4 for `k = 5/3` and
274.1 for `k = 1`. That is already above 127.930 and can only grow on the way
down: exactly impossible. Read as `alpha_2` alone, the value is reached only
213.19 units of `t` above M_Z, 5.4 times the distance to the Planck mass.
An earlier draft of this test claimed that every reading needs `t < 0`; the
`alpha_2`-only reading is the exception.

The Particle Data Group describes `alpha^-1 ≈ 137.036` as appropriate at very
low energy, close to the Thomson limit,[5] and the source reads its candidate
as the fine-structure constant at zero momentum transfer.[1] Carrying it to M_Z
needs the measured hadronic vacuum polarization.

## Verdict

One-loop running takes `x_UV` as a boundary value and moves `x`
monotonically, with no interior fixed point. `SU(2) x U(1)` with a fixed
electromagnetic strength supplies no stopping scale. That scale, needed to
about 4%, is the missing input. The fine-structure candidate cannot supply it,
because it is a low-energy value.

## Sources

[1] https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/parts/07-cell-3-2-photon.tex: Chain Theory compendium, electrodynamics part (07-cell-3-2-photon.tex)
[5] https://pdg.lbl.gov/2024/reviews/rpp2024-rev-standard-model.pdf: J. Erler and A. Freitas, Electroweak Model and Constraints on New Physics, Review of Particle Physics (PDG 2024)
[7] https://physics.nist.gov/cuu/pdf/all.pdf: CODATA 2022 recommended values, NIST table
[8] https://physics.nist.gov/cgi-bin/cuu/Value?plkmc2gev: CODATA 2022: Planck mass energy equivalent in GeV
