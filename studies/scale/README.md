# Stopping scale: what fixes where the running stops?

**We tested three candidate stopping rules. None turns either parameter-free
starting value into the measured weak mixing.**

The [frontier study](../frontier/README.md) left one question open. Running
the couplings down from a fixed starting value `x_UV` lowers `x` continuously,
and nothing in those models stops it. A prediction therefore needs two things:
a starting value and a stopping rule. The audit found two parameter-free
starting values. One is 1/2, from a single-trace U(2) link and the source's
own conditional W/Z value. The other is 3/8, from a trace over one Standard
Model family, the SU(5) value. This study tests three stopping rules against
both, with no fitting.

| Stopping rule | Fixes the scale? | Result | Decisive point |
|---|---|---|---|
| [Hold the electromagnetic strength fixed](lockcount.md) (`lockcount.py`) | No | `x` falls strictly as the run lengthens | Any fixed `alpha`, including the source's `1/137.036`, leaves a one-parameter family; the stop must be known to about 4% in energy |
| [Make the colour coupling meet at the same scale](triangle.md) (`triangle.py`) | Yes | 0.2076 (3/8) and 0.2545 (1/2) at one loop; 0.2106 and 0.2578 at two loops | Against `0.23129 ± 0.00004`, misses of 500 to 660 uncertainties, on opposite sides |
| [Use the source's own scale ladder](ladder.md) (`ladder.py`) | No | The rung fixed in advance gives 0.2535 and 0.3663 | The ladder is not running: geometric where running is affine, and one rung outweighs all the running up to the Planck mass |

## Which reference

Running produces the MSbar value at M_Z, so the like-for-like reference is
`0.23129 ± 0.00004`.[5] The audit's frozen target is the on-shell quantity
`0.22305 ± 0.00023`.[7] Converting between them uses the measured top and
Higgs masses. The difference, about 0.008, is smaller than every miss reported
here.

## What the eleven studies now establish

Within everything tested, the W/Z mass ratio does not follow from Chain Theory.
A prediction needs a starting value and a stopping rule. Both parameter-free
starting values fail the one standard stopping rule that leaves nothing to
choose, and the source supplies no stopping rule of its own. Its
fine-structure value is read at zero momentum transfer, and its instrument
table lists the weak mixing angle as silent.[4] Reaching the reference from
either starting value requires choosing the stopping scale to about 4%, or
adding particles whose masses are further inputs.

## Reproduction

Python 3.13, standard library only. From this directory:

```sh
sha256sum -c SHA256SUMS
python3 -I -B lockcount.py
python3 -I -B triangle.py
python3 -I -B ladder.py
```

## Files, credit and licenses

`README.md` (this overview), `lockcount.md`, `lockcount.py`, `triangle.md`,
`triangle.py`, `ladder.md`, `ladder.py`, `sources.json`, `SHA256SUMS`.
Chain Theory is the work of A. D. Wissner-Gross; this audit is independent and
unaffiliated. See [the repository credits](../../CREDITS.md) for source
versions, scope and attribution. Original software is Apache-2.0; original
prose is CC BY 4.0.

## Sources

[4] https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/instruments.tex: Chain Theory compendium, instrument tables (instruments.tex)
[5] https://pdg.lbl.gov/2024/reviews/rpp2024-rev-standard-model.pdf: J. Erler and A. Freitas, Electroweak Model and Constraints on New Physics, Review of Particle Physics (PDG 2024)
[7] https://physics.nist.gov/cuu/pdf/all.pdf: CODATA 2022 recommended values, NIST table
