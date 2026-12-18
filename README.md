# Can Chain Theory predict the W/Z mass ratio?

**The count checks out. The mass prediction does not follow.** A. D. Wissner-Gross proposed a candidate for the fine-structure constant. This independent notebook asks whether the same starting rules also fix how heavy the W boson is relative to the Z, without using either mass as input.

The quantity to explain is $x = 1 - (M_W/M_Z)^2$. The [on-shell reference](https://physics.nist.gov/cuu/pdf/all.pdf#page=2) is **0.22305 ± 0.00023**. Squaring the fraction of labels that contribute gives **(17/36)² = 0.222993827…**. But the [source's conditional W/Z calculation](https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/parts/08-cell-4-2-weak.tex#L411-L464) uses two equal contributions and gives **1/2** for the analogous quantity. The source distinguishes the calculations too.

This is a retrospective audit. We knew the reference value. Agreement alone cannot tell us which rule to use, or why a count should determine a mass. **No second independent constant has been derived here.**

## Check the starting result

Read the [audit](studies/weak-mixing/first-stage/README.md), [fixed test](studies/weak-mixing/first-stage/test-rule.md) and [other candidate ratios](studies/weak-mixing/first-stage/Second-constant-check.md). From a checkout, run these commands with Python 3.13, standard library only:

```sh
python3 -I -B studies/weak-mixing/first-stage/whole_test.py
python3 -I -B studies/weak-mixing/first-stage/second_check.py
```

The count is 17, or 14 if both factors must be nonidentity. A relative rotation raises the counts to 25 and 22. Moving the measuring axes together with the state restores 17 and 14. Even when the original orientation is fixed, the count does not explain the relative strength of the two channels. That is the next test.

## Credit and reuse

[Chain Theory](https://github.com/physical-superintelligence/chain-theory/tree/a28db8998bce5bd5ef11195c05f13c86cd9dac5c) is the work of **A. D. Wissner-Gross**. Thomas Lince directs this independent, AI-assisted audit. See [credits, source versions and scope](CREDITS.md) and [citation metadata](CITATION.cff). Original software: [Apache-2.0](LICENSE). Original text: [CC BY 4.0](LICENSE-CC-BY-4.0). No upstream code is needed or included.
