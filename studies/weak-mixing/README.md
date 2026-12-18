# What fixes the weak mixing angle in Chain Theory?

**The extra channel has no independently derived strength in the rules we tested.** The 17/36 count is reproducible. Its square is close to experiment, but the published calculation of the two channels uses different weights.[2] We found an exact obstruction even if the model is given extra phase choices. We also checked a separate route through the electric and charged weak couplings.

This is a retrospective audit of `physical-superintelligence/chain-theory` at `a28db8998bce5bd5ef11195c05f13c86cd9dac5c`. The protocol is in [test-rule.md](test-rule.md). This package contains our analysis and checks, not upstream executable code. The proofs are ordinary mathematical arguments, not proof-kernel results. The historical comparison is the on-shell quantity $x=1-(M_W/M_Z)^2$, tabulated as $0.22305\pm0.00023$ in CODATA 2022.[7]

## Why the original match is not enough

The weak chapter reports 17 of 36 nonzero labels for the whole read and 14 of 36 for a more restricted count. It also reports that none of its 72 tests equates the proposed count squares with the prescribed word calculation.[2] The whole square is $289/1296=0.2229938272$, just 0.244 reported standard uncertainties from the central value. That distance measures proximity, not significance after considering alternatives.

For this audit, $W$ and $U$ denote the **positive squared strengths**, not the amplitudes. The source gives the two channels equal count weights and adds their squares, so the common denominator from the record count drops out.[2] Grant the additional identification $x=U/(U+W)$. The whole square would then require

$$
\frac{U}{W}=\frac{289}{1007}\approx 0.28699106,\qquad \text{whereas the count rule gives}\quad \frac{784}{784}=1.
$$

Being perpendicular tells us why the two contributions add. It does not say how long they are. In [metric.md](metric.md), the same passed matrices give a ratio of 4 if squared operator length sets the rate, or 1 if their common support is counted. More generally the invariant quadratic form on the two separate algebra directions permits an independent positive scale. A relative weight chosen to reproduce 289/1007 would supply the missing input, not predict it.

## Exact obstruction, even with extra freedom

Start with the four link weights 8, 6, 6, 8.[2] As an extension, allow each term on each line **any 24th root of unity**. Even allow arbitrary groups of terms to interfere within groups, adding squared magnitudes across groups. Keep each term once, with the original integer weight and the same overall normalization on both lines. These are our extra freedoms, not an asserted physical rule.

Average a rate over the eight conjugate substitutions of the 24th root. The average is an integer: diagonal terms are integers and twice the average of each root in a cross term is in $\{-2,-1,0,1,2\}$. Every conjugate rate is nonnegative and at most $(8+6+6+8)^2=784$. A positive rate therefore has an integer average from 1 to 784. If $1007U=289W$, the same relation holds after averaging. Coprimality forces the average of $W$ to be a multiple of 1007. **No positive integer can satisfy both requirements.** See [norm.md](norm.md) for the calculation and its limits.

This is a restriction on the four weights, not a ban on complex numbers. For example, unrestricted amplitudes $17$ and $(1+3i\sqrt2)(2+7i)$ have squared magnitudes 289 and $19\cdot53=1007$. The missing step is a rule that produces those amplitudes without starting from the target.

## Could a near-match survive instead?

For this separate test, give the two lines independent choices of phases from the generated link groups of orders 8, 12, 12, 8.[12] We deliberately allow every power and sum all four terms coherently. The group orders alone do not prescribe this calculation. Exclude either zero rate, and use the inclusive comparison interval $[0.22282,0.22328]$ from the tabulated uncertainty.[7]

| Assumption | Positive ordered assignments | Distinct shares in range | Assignments in range |
|---|---:|---:|---:|
| Same phases on both lines | 9,120 | 0 | 0 |
| W fixed at the fully constructive reference | 9,120 | 0 | 0 |
| Both lines chosen independently | 83,174,400 | 35 | 24,448 |

There were zero exact matches to 289/1296. Seven distinct shares, representing 4,608 assignments, were strictly closer to the measured central value than 289/1296. None tied. We grouped 9,120 positive schedules per line by 310 distinct rates, compared all 96,100 ordered rate pairs exactly and restored multiplicities. These are counts, not a probability model. [phase.md](phase.md) gives the arithmetic; [crosscheck.md](crosscheck.md) lists the 35 pairs.

**A change of sign can destroy the apparent fit.** If the terms carry signs from the bases at their endpoints, a consistent change of basis at the first site flips the first term on both lines. In one fitted example the same operation takes

| Convention | U | W | U/(U+W) |
|---|---:|---:|---:|
| Original | $104+32\sqrt2$ | 520 | 0.22301645 |
| First sign reversed | $296+160\sqrt2$ | 72 | 0.87884380 |

Every one of the 24,448 in-range assignments has **some** shared sign change taking the share above 1/2 while both rates stay positive. It need not be the same change for every assignment. More generally, over the retained sign choices, the two rates either agree everywhere or the share takes values strictly on both sides of 1/2. [orbit.md](orbit.md) proves this including the zero cases; [invariant.md](invariant.md) explains the coordinate assumption. This does not change the original 17/36 count.

**If the phases are already invariant eigenvalues, that sign argument does not apply.** The reported four-step cycle supplies the primitive phases $i,-i$, with the matching to the hub still open.[14] For common powers and real weights the two responses are complex conjugates and have equal squared lengths. Even granting independent fourth-root choices on every link, the closest positive share in that smaller grid is $9/41=0.2195122$, outside the interval. Different projections onto other modes could split the rates but require a rule for those projections. See [loop.md](loop.md).

## A separate test using the charged weak interaction

The compendium explicitly compares the (2,3) and (2,4) dressing factors in that order. It describes the physical identification as a correspondence by name.[11] If, at a common scale, those factors meant $e^2/(4\pi)$ and $g^2/(4\pi)$, their ratio would give the tree-level candidate $e^2/g^2$. The ratio is **1.57651927**, impossible for a squared sine. Treating them both as amplitudes instead gives 2.48541302. An alternative (2,4) factor in the six-genre calculation gives a strength ratio of 2.29622659.[9] This rejects those interpretations, not a prediction the author established.

The alpha paper itself labels the passage to electric charge conjectural.[1] Even granting it, a normalized charged weak current is still needed. The weak chapter says the trace value 3/8 appears on none of its running rows.[2] [vertex.md](vertex.md) traces the separate mass, decay and coupling proposals. The live physical question is whether a single rule fixes the relative strengths in a common normalization and relates them to the on-shell mass ratio, without inserting that ratio. No such rule was established in this audit.

## Reproduce

From the study directory, use Python 3.10 or later, standard library only, assertions enabled:

```sh
python3 -I -B check_all.py
```

The runner executes seven checks. For the individual list of hits run `python3 -I -B crosscheck.py`. The numerical checks do not prove the physical interpretation, exhaust alternative theories, execute upstream code, or validate every claim in the compendium. The comparisons use fixed source numbers, not data fetched at runtime. The related first-stage count audit is in [first-stage/README.md](first-stage/README.md). File hashes are listed in `SHA256SUMS`.

Attribution: [A. D. Wissner-Gross](https://orcid.org/0000-0002-4818-7674) developed Chain Theory. Its paper and compendium are licensed CC BY 4.0. External literature cited in this study has separate authors and licenses. We restate selected arguments, change notation and add independent calculations; the analysis and extensions in this study are our own independent work. See [CREDITS.md](../../CREDITS.md) for full attribution and licensing.

## Sources

[1] https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/papers/alpha/alpha.tex
[2] https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/parts/08-cell-4-2-weak.tex
[7] https://physics.nist.gov/cuu/pdf/all.pdf
[9] https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/parts/10-cell-4-3-yukawa.tex
[11] https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/instruments.tex
[12] https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/parts/01-framework.tex
[14] https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/parts/15-quantum-information.tex
