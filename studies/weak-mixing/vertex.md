# Can an absolute charged vertex fix the angle?

Retrospective at `a28db8998bce5bd5ef11195c05f13c86cd9dac5c`. I denotes `compendium/tex/instruments.tex`, two digits denote the unique matching file under `compendium/tex/parts/`. Lines refer to the pinned sources.

**Verdict.** No closure by this route in the passages examined. The text actually computes an independent dressing ratio. The first missing step is identifying the denominator as the coefficient of a normalized charged weak current in the same convention as the electric vertex. Even granting tree matching, the literal common-strength interpretation would give a sine squared above one.

## The direct test

I:1119–1128,1131–1135 explicitly chooses the order of division. At the W-word pair ket the slot is the two-dimensional end. Weight the 519 records by exchange and divide by the cut register times the whole register squared. With the printed per-unit readings,
$$
D_{23}=\frac{79+48\sqrt2+42\sqrt3+3\sqrt6}{31104},\qquad
D_{24}=\frac{198+90(2)+126\sqrt2+105(2\sqrt2)}{45(64)^2}.
$$
Rationalizing gives exactly I:1135, $D_{23}/D_{24}=1.57651927\ldots$. If both dimensionless numbers were $e^2/(4\pi),g^2/(4\pi)$ at one scale, this quotient would already be $x=e^2/g^2$. Treating both as amplitudes instead would give $x\approx 2.48541302$. Neither is admissible. I:1136–1140 tests equality to an office ratio (one at either common unit), a different test from the sine relation. Its failure alone would not decide this question.

I:1128 calls the correspondence “by name.” I:1134 distinguishes central pair scalar one, functional $3/4$ and sector count two per record. I:1140 distinguishes the holding functional from the center under deletion and reports record-level sensitivity. These counts leave a specific ambiguity. With canonical fields and $T^a=\sigma^a/2$, the coefficient of $W^+T^+$ is $g/\sqrt2$ for $T^+=T^1+iT^2$, whereas the photon coefficient per unit charge is $e$. A central scalar on a pair does not evaluate that off-diagonal matrix element or specify which factors have been stripped. Even the squared coefficient and $g^2$ differ by two.

**A second explicit coupling.** 10:281,286–293,296–298 runs the alpha procedure at all six genres. Here the (2,4) traceless dimensions enter as 15 and 3, with qubit far end and closure three, versus 105 above. Both spellings here give $c_{24}=(450+96\sqrt2)/184320$, with pole order two versus one at (2,3). The text reports disagreement with established columns starting at (2,4). 12:424–428 actually uses this path coupling. The muon depth divided by it fails against the rate, and the only two agreements are zeros. The same conditional strength test gives $D_{23}/c_{24}\approx 2.29622659$. Neither orientation gets selected as a physical charged vertex by those tests.

There is a useful exact cross-check. 10:313,319–322 locates the W office discrepancy at the qubit slot versus the larger dimension. Its two closure terms are respectively
$$
128[(64/45)D_{24}]^2=10241/3645000+(98/50625)\sqrt2,
\quad
128[(64/45)c_{24}]^2=6137/3645000+(4/6075)\sqrt2 .
$$
This is an arithmetic rewriting of the printed cells. It explains why the W-specific dressing deserves priority and why a closure, even with the same sector numerator, cannot silently replace a dressing. The closure uses a different denominator and a square, then adds to 784.

## What the units establish

* In `papers/alpha/alpha.tex:115–128,151–159` the record weights are amplitudes $\sqrt{k}$, but their normalized sum is a dressed-over-bare **two-point** read conjectured to equal $\alpha(0)$ itself. The paper explicitly distinguishes $e^2$, calls the direction hypercharge and leaves the electric identification conjectural. `papers/alpha/supplement.tex:417–419` separates bare certainty one and trace normalization, supplies a unit residue and puts the vertex at zero transfer by conjecture, with no momentum propagator. Granting this entire identification fixes only the numerator.
* 05:286–290 quantizes weights in sixths yet even finds $6Q=0$ versus dart $-6$. The Ward vertex in 05:515–522 is a count plus end weights. 07:257,273–276 gets the identity for the unit functional and failure for the central and unbroken sums, with a different record-level dressing. I:1352–1359 tests two central actions on the vacuum, zero and $-2$. Rescaling the latter by any nonzero factor preserves the kernel. This test singles out a surviving direction without fixing a charged-current coefficient. 16:27 grades the photon conjectural and the weak interpretation by name.
* I:1224–1240 sums squared edge readouts divided by the sink first power squared. At the muon, 12:262–264 gives $2831598/963^2=34958/11449$ from 29 edges. That aggregate already contains transition and tick factors. A physical width has mass dimension one, $\Gamma/m^5$ dimension $-4$, hence the latter probes a squared contact strength with process factors. The low-transfer $G_F\propto g^2/M_W^2$ of I:1289 has dimension $-2$. Recovering dimensionless $g$ needs the rate conversion, current normalization and a matched mediator mass. I:1294–1308 finds unequal cells already at roster tau versus muon regardless of common office divisor. 12:251–258,262–265 calls the composite open and gives the exact muon discrepancy $\Omega_W/963^5$, despite the premise labels at 12:261.
* 11:60–66,90–103,383 gives attachment faces, mass-squared analogues and Higgs stiffness. Turning them into $g=2M_W/v$ would assume a canonically normalized vacuum and charged mass law. The office calculation instead evaluates the same word for W and Z. I:1320–1331 lists the electroweak table as awaiting its result.

## Does running supply the bridge?

I:584–588 credits conditional running. 07:649–656,664–674 gives a real prescription. Through the W body the whole-port sum is $28D_{23}/5308416$, still a (2,3) read. Passage one multiplies by a root of passed dimensions, with the momentum map explicitly open. Even the joined Z example (07:711,728–732) computes register growth and a body term $34^2$ plus closure. 08:396,428–431 says the matched trace $3/8$ stays unchanged under composition and occurs on **none** of the running rows. These operations supply neither relative evolution from that boundary nor conversion to $1-M_W^2/M_Z^2$ on shell.

The positive Z-body result at 08:437–441 divides Born squares. In `compendium/lean/ChainTheory/ChainTheory/`, `Data/D539022_WAZB.lean:5–49` checks eight string rows including COUNT and ZBODY. `Frame/P06/Ch6.lean:24–25` returns those checks ignoring its condition argument. Those propositions establish table contents, with no equation for a running vertex.
