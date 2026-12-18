# Frontier mechanisms: distillation, continuous time and information geometry

**None of three distinct mechanisms outside single-link discrete steps predicts
a unique W/Z mass ratio, but together they pinpoint the exact two ingredients
missing from every construction tested so far.**

After the [propagation study](../propagation/README.md) ruled out single-link
discrete random-rotation steps (backwards W/Z ordering, complete-positivity
failure at n >= 3, and no surviving charged subalgebra), we tested three
structurally distinct escape routes in parallel, with no measured mass input
and no fitting:

| Mechanism | Escapes discrete obstructions? | Fixes `x`? | Decisive obstruction |
|---|---|---|---|
| [U(2) network distillation](distillation.md) (`distillation.py`) | Yes: 4D series+parallel coarse-graining drives `x` strictly below `1/2` (`g > g'`, so `M_W < M_Z`) | No | Parallel fusion is identically `x`-neutral (`ln(w^b) = b ln w`); series weakens SU(2) faster than U(1) at every step, driving `x` monotonically from `1/2` to `0` with no interior fixed point. Hitting any `x` in `(0, 1/2)` requires an external stopping scale. |
| [Continuous-time Lindblad](lindblad.md) (`lindblad.py`) | Yes: CPTP for all `t >= 0` and achieves `0 < gamma_ch < gamma_neu` (`M_W < M_Z`) on 4 of the 14 irreducible covariant jump rays | No | Single-multiplet rays are rigid (`gamma_ch / gamma_neu` in `{3/8, 1/2, 1}`), but the full multi-multiplet generator cone sweeps every positive rational in `(0, infinity)` (exact witnesses `1/200` and `4`). |
| [Quantum Fisher information](qfi.md) (`qfi.py`) | Produces a parameter-free stiffness metric from an entangled bipartite link (`x = 3/8` on a maximally entangled SM family) | No | Gauge-invariant states have zero QFI; on bipartite link states with SU(2) isotropy and photon orthogonality (`I_{T3,Y} = 0`), varying Schmidt weights sweeps `[0, 1]`, and `F(c G) = c^2 F(G)` maps U(1) generator rescaling bijectively onto `(0, 1)`. |

## What the ten studies together establish

Every tree-level, single-link, information-geometric or multi-multiplet
Lindblad model built on a product group `SU(2) x U(1)` leaves the relative
coupling free. Even when a UV bare value is fixed (`1/2` on the U(2) Wilson
line, or `3/8` from a maximally entangled SM family / SU(5) trace), 4D
coarse-graining runs `x` downward toward `0` without an interior attractor.
Predicting a specific low-energy value such as `0.223` therefore requires **two**
things that none of these constructions supplies: a rule locking the UV ratio,
and a physical mechanism fixing how far the couplings run before electroweak
symmetry breaking (the hierarchy scale `M_Z / Lambda_UV`).

## Reproduction

Python 3.13, standard library only. `lindblad.py` and `qfi.py` use exact
rational arithmetic (`fractions.Fraction`, no floats); `distillation.py` keeps
its exact rational character algebra separate from floating-point Bessel/Simpson
integration for the 4D Migdal-Kadanoff flow. From this directory:

```sh
sha256sum -c SHA256SUMS
python3 -I -B distillation.py
python3 -I -B lindblad.py
python3 -I -B qfi.py
```

## Files, credit and licenses

`README.md` (this overview), `distillation.md`, `distillation.py`,
`lindblad.md`, `lindblad.py`, `qfi.md`, `qfi.py`, `SHA256SUMS`.
Chain Theory is the work of A. D. Wissner-Gross; this audit is independent and
unaffiliated. See [the repository credits](../../CREDITS.md) for source
versions, scope and attribution. Original software is Apache-2.0; original
prose is CC BY 4.0.
