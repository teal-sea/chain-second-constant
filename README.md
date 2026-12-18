# Can Chain Theory predict the W/Z mass ratio?

**The count checks out. The mass prediction does not follow.** A. D. Wissner-Gross proposed a candidate for the fine-structure constant. This independent notebook asks whether the same starting rules also fix how heavy the W boson is relative to the Z, without using either mass as input.

The quantity to explain is $x = 1 - (M_W/M_Z)^2$. The [on-shell reference](https://physics.nist.gov/cuu/pdf/all.pdf#page=2) is **0.22305 ± 0.00023**. Squaring the fraction of labels that contribute gives **(17/36)² = 0.222993827…**. But the [source's conditional W/Z calculation](https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/parts/08-cell-4-2-weak.tex#L411-L464) uses two equal contributions and gives **1/2** for the analogous quantity. The source distinguishes the calculations too.

This is a retrospective audit. We knew the reference value. Agreement alone cannot tell us which rule to use, or why a count should determine a mass. **No second independent constant has been derived here.** Read the [verdict](VERDICT.md) for what eleven studies showed and what would reopen the question.

## What happens when the same rule repeats?

The W is lighter than the Z. In our extension, one tick leaves **2/3** of the slowest fading neutral signal. Even the strongest allowed charged signal retains less in one tick than that neutral signal retains in two. Its exponential decay rate is more than twice as high, unless the signal vanishes in a single tick.

If we read those decay rates as masses, the ordering comes out backwards. Trying to split two ticks into finer canonical steps (`n >= 3`) also breaks complete positivity when tested with an inert two-level spectator qubit, and any rotation-closed nonnegative observable algebra kills every charged mode. This rules out that identification in this single-link model. The labels are internal to the model, not established electric charges, and a fading signal is not itself a mass measurement.

## Where would the running stop?

Couplings change with the energy at which they are measured. Starting from either value the audit found without free parameters, 1/2 or 3/8, the weak mixing falls steadily as the energy drops, and nothing in the source says where to stop. The one standard rule that fixes the stopping point, requiring the strong force to meet the other two at the same energy, gives 0.2545 from 1/2 and 0.2076 from 3/8 at one loop. The measured value in the same convention is 0.23129. The source's own scale ladder does not behave like this running at all. See the [stopping-scale study](studies/scale/README.md).

Read the [propagation test](studies/propagation/README.md) (including [neutral roots](studies/propagation/roots.md) and [graded algebra](studies/propagation/algebra.md)) or the three follow-up [frontier tests](studies/frontier/README.md) (4D U(2) network distillation, continuous-time Lindblad dynamics and Quantum Fisher Information geometry), or the [research journal](JOURNAL.md) for the sequence of failed hypotheses, counterexamples and open questions. These extensions are ours, not claims by Wissner-Gross.

## Reproduce the checks

From the repository root, using Python 3.13 on Linux with the standard library only:

```sh
python3 -I -B runner/verify.py
```

The runner checks all eleven study manifests, runs 44 Python scripts and re-inventories the studies tree and manifest bytes afterwards. Expect `scripts: 44/44 passed` and exit status zero. The [roadmap](studies/roadmap/ROADMAP.md) is a written argument. The scripts check calculations, not the physical assumptions behind them. They run locally without downloading the source project. The checksums detect changes relative to the manifests, not the authenticity of the checkout.

For the original calculation, start with the [17/36 count](studies/weak-mixing/first-stage/README.md), the [fixed test](studies/weak-mixing/first-stage/test-rule.md) and the [comparison of other candidates](studies/weak-mixing/first-stage/Second-constant-check.md).

## Credit and reuse

[Chain Theory](https://github.com/physical-superintelligence/chain-theory/tree/a28db8998bce5bd5ef11195c05f13c86cd9dac5c) is the work of **A. D. Wissner-Gross**. Thomas Lince directs this independent, AI-assisted audit. See [credits, source versions and scope](CREDITS.md) and [citation metadata](CITATION.cff). Original software: [Apache-2.0](LICENSE). Original text: [CC BY 4.0](LICENSE-CC-BY-4.0). No upstream code is needed or included.
