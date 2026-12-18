# Verdict: does Chain Theory predict the W/Z mass ratio?

**No, not from anything tested here.** A. D. Wissner-Gross's construction yields a striking count, but none of the rules we tested turns a count into the ratio of the W and Z masses. After eleven studies, no second independent constant has been derived. This page closes the audit as of 18 December 2026. It covers the frozen source revision [`a28db8998bce5bd5ef11195c05f13c86cd9dac5c`](https://github.com/physical-superintelligence/chain-theory/tree/a28db8998bce5bd5ef11195c05f13c86cd9dac5c) and the extensions described below.

## The short answer

- **The count is real.** 17 of 36 labels contribute, and (17/36)² = 0.222993827…, which is 0.244 of the quoted uncertainty away from the on-shell reference 0.22305 ± 0.00023.
- **The source does not make the claim.** Its own [conditional W/Z calculation](https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/parts/08-cell-4-2-weak.tex#L411-L464) uses two equal contributions and gives 1/2, and its [instrument table](https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/instruments.tex#L564) lists the weak mixing angle as silent.
- **No tested rule closes the gap.** No rule fixes the strength of the second channel. Different weightings that respect the same low-energy facts give different answers. Once the couplings change with energy, a prediction also needs a point where the running stops; the source supplies none, and the standard stopping rule misses from both starting values the audit found.

## What each study showed

| Study | Question | What it showed |
|---|---|---|
| [Weak mixing](studies/weak-mixing/README.md) | Does the 17/36 count fix the angle? | The count reproduces, but the extra channel has no independently derived strength. Changing phases gives 24,448 near matches among 83,174,400 assignments and no exact one. |
| [Normalization](studies/normalization/README.md) | Do the low-energy facts force one answer? | Keeping the electric charge, photon residue, vacuum mass form and low-energy charged interaction fixed, two weightings give 1/2 and 1/4. |
| [Matter at the ends](studies/ontologies/README.md) | Can the particle content come from the network? | Charges at the network's ends give at least 15 components for one family, or 12 if a mirror partner is allowed. A particle list does not set force strengths. |
| [Roadmap](studies/roadmap/ROADMAP.md) | What could make the ratio inevitable? | A law for how disturbances travel, not more number searches. |
| [Two routes](studies/two-routes/README.md) | Does transmitted data fix the law? | Two networks transmit the same operations at every distance yet differ on one fixed test. |
| [Collective consistency](studies/collective/README.md) | What fixes a hidden phase? | Equal click rates allow a hidden response anywhere from 0 to 1/2. Requiring interchangeable events fixes 1/4, at the price of a testable 2/3 correlation between records. |
| [Memory or geometry?](studies/dimensions/README.md) | Is apparent memory an extra dimension? | A marked cube in ordinary three-dimensional space reproduces the predictions. No extra dimension follows. |
| [Persistence](studies/persistence/README.md) | Can a joint measurement tell two rules apart? | A four-part detector guesses right 68.9% of the time, and 50% if any part is lost. The signal strength stays free. |
| [Propagation](studies/propagation/README.md) | Do decay rates order the W below the Z? | No. Read as masses, the slowest signals give the opposite order. Finer steps break complete positivity, and no charged mode survives in a rotation-closed algebra on which one step is nonnegative. |
| [Frontier](studies/frontier/README.md) | Do coarse-graining, continuous time or information geometry fix the ratio? | None does. Coarse-graining lowers `x` from 1/2 toward 0 without stopping. |
| [Stopping scale](studies/scale/README.md) | What stops the running? | Requiring the strong force to meet the other two gives 0.2076 or 0.2545 against 0.23129 ± 0.00004 in the same convention. The source's own scale ladder does not behave like running. |

## What this does not mean

- **It does not refute Chain Theory.** It shows that the published construction, together with the extensions tested here, does not fix the W/Z mass ratio.
- **It does not assess the fine-structure candidate.** We reproduce the count 137.035999189566. The source itself [labels its identification with α(0) a conjecture](https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/papers/alpha/supplement.tex#L40).
- **It is retrospective.** We knew the reference values. Closeness to a known number measures proximity, not significance.
- **The checks test calculations, not physical assumptions.** They use exact rational arithmetic, or floating point where labelled. None is a theorem-prover proof.
- **The extensions are ours.** The added rules and any errors in them are not claims of the source author.

## What would reopen the question

- A starting value other than 1/2 or 3/8, derived from a rule stated before any comparison with the target.
- A map from the source's passage count to a momentum scale, which the source lists as open.
- New particles whose masses the source itself fixes.

## Reproduce

From the repository root, with Python 3.13 and the standard library only:

```sh
python3 -I -B runner/verify.py
```

Expect `hashes: all eleven manifests exact` and `scripts: 44/44 passed`. The [journal](JOURNAL.md) records the order of the work, including failed hypotheses and corrections. Chain Theory is the work of A. D. Wissner-Gross; see the [credits](CREDITS.md).
