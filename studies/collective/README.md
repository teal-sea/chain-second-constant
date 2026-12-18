# What fixes the hidden phase? It matters which events you can forget

**Result.** Send an equal mix of two coherent paths through three events and recombine them. The benchmark fixes the chance of a click at 5/4096 per launch. It leaves the hidden response anywhere from 0 to 1/2, even if every overlapping triple on a time line obeys the same rules. If the same triple can belong to arbitrarily large sets of interchangeable events, its entire distribution is fixed and its hidden response is 1/4. This is a distinction between physical assumptions in a toy model, not a second physical constant.

There is a price for the unique answer. At each event record whether the two signs agree. In one interchangeable sequence the records must match with probability **2/3** even arbitrarily far apart, rather than the independent value **1/2**. A rival that remembers just the last two events agrees on all 64 possible three-event words, but the first and fourth records match with probability **7/12**. This is the simplest test if the records are accessible. Nothing was measured.

## What the detector sees

Use one input, an equal coherent superposition of lanes a and b. A detector at the far end tests for that same superposition. Each paired event has signs aⱼ,bⱼ in {−1,+1}. In our preceding projection model, each lane passes through a triangle with amplitude (1+i s)/4, s its sign. For example, on a lane with basis vector e and spare direction f, the path e → (e+f)/√2 → (e−i s f)/√2 → e gives that product of overlaps. Both lanes get one triangle per event. Define A and B as the products of (1+i s) on the respective lanes over n events.

- The actual map is diag(A,B)/4ⁿ. Survival is 8⁻ⁿ for every sign word. The normalized map is diag(A,B)/√(2ⁿ).
- The relative phase is Rₙ = A conjugate(B)/2ⁿ. Its mean Cₙ sets the ordinary interference contrast. The detector clicks with probability |A+B|²/(4·16ⁿ) for a fixed word, or (1+Re Cₙ)/(2·8ⁿ) on average, per launch.
- The determinant of the normalized map is Hₙ = AB/2ⁿ. Its mean Dₙ depends on a phase that a detector on the transmitted system alone cannot read. D denotes D₃. An extra test with separate access to the prepared triangle rays measures (1+Re Dₙ/8ⁿ)/2. To see this, cyclically permute the three normalized input rays of each triangle in the overlap order, multiply these permutations to get V, and use the binary effect (I+(V+V†)/2)/2. Its expectation reads the real part of the product of overlaps. No freely chosen arm phase enters. This is a different preparation, not a way to recover the global phase of an output state.

**Benchmark, not data.** At n=3 every subset of up to three of the six signs is uniform. R₃ on (1,−1,i,−i) has probabilities (3/8,1/8,1/4,1/4), so C₃=1/4 and E[R₃²]=0. Reversing all six signs preserves the law and makes D real. The ordinary detector clicks with probability 5/4096 per launch. These are assumptions from a matched comparison, not experimental inputs.

## Six signs on their own

**Exact range: 0 ≤ D ≤ 1/2.** First average over independent permutations within each row and interchange of the two rows. This preserves the constraints and D, but need not preserve which signs were paired. Use it only to bound the six-sign problem. In the expansion of a probability in products of distinct signs, all odd terms vanish by reversal and degrees 1 through 3 vanish by uniformity. The products are orthogonal under the uniform law, so each coefficient is the expectation of the corresponding product.

Let X sum the nine four-sign products with two signs per row. Let Y sum the other six four-sign products. Let Z be the product of all signs. The averaged probability of a word is (1+uX+vY+wZ)/64. Expansion gives

    8C₃ = 1 + 9u − 6v + w,    8D = 1 + 9u + 6v − w,    E[R₃²] = w.

Thus w=0, v=(9u−1)/6 and D=9u/4. The possible pairs (X,Y) are (−3,±2), (1,±2), (9,±6). Nonnegativity gives exactly 0 ≤ u ≤ 2/9. Both endpoints work; mixing fills the interval. `bounds_test.py` reaches the same result by eliminating the triple-marginal equations directly. If only C₃=1/4 is kept, w=1−9u+6v is free subject to positivity. Substituting into the six inequalities gives vertices (u,v) = (−1/15,−1/6), (0,0), (1/18,−1/6), (1/3,1/4); the interval expands to −3/20 ≤ D ≤ 3/4.

Reversing one whole row instead of both interchanges R and H (up to conjugation). Imposing this as a symmetry would give D=1/4 immediately. It would be an extra assumption. Even matching this value does not determine the distribution of which events are paired.

## Local compatibility is not enough

A rectangle consists of two complete columns. Use the same yes/no rule on each, invariant under exchanging rows, exchanging columns and negating all four signs. The 16 patterns form five symmetry classes: four classes of size two with even product and one class of size eight with odd product. There are 32 rules. Enforce the rule on all three pairs (12,13,23) and give allowed words equal probability. Of the 27 nonempty cases, only two pass all small-marginal tests. Neither reproduces the benchmark R₃ law.

The reason is short. Each rectangle marginal has probabilities (1+q zᵢzⱼ)/16, where zⱼ=aⱼbⱼ. Unless |q|=1 every pattern occurs, so the rule must allow everything. That gives C₃=D=1/8. All three pair products cannot be negative because they multiply to +1. If all are positive, all z's agree; uniform sampling gives C₃=D=1/2 and the R₃ law (1/2,0,1/4,1/4).

Choosing **one** of the three rectangles uniformly and requiring its product to be positive works instead. Its word probability is

    P*(a,b) = (1 + (z₁z₂ + z₁z₃ + z₂z₃)/3)/64.

This is the only one-rectangle rule among the 32 meeting both controls. It specifies a three-event distribution, not how to extend it. Choosing a single pair uniformly anew in each larger set would change its smaller marginals.

## Why arbitrary deletion forces the answer

Assume the same triple is a marginal of a law on N paired columns invariant under **joint** permutations of columns, for arbitrarily large N. Neither independent shuffling of the two lanes nor independence of the columns is assumed. The proof does not need a representation theorem.

For any sign product with one unpaired a, hold the other k−1 columns fixed and average that a over the N−k+1 unused positions. By permutation symmetry its expectation against the other factors is unchanged. The mean of the unused a's has mean square 1/(N−k+1), since distinct a's have zero pair correlation. Cauchy-Schwarz drives the expectation of that product to zero as N grows. The same holds for b. Only products of whole pairs zⱼ survive.

For three columns this leaves just the constant, the common pair moment q=E[z₁z₂] and the triple moment E[z₁z₂z₃]. The single z moment is zero. Since R₃²=z₁z₂z₃, the triple moment vanishes. Hence C₃=D=(1+3q)/8, fixing q=1/3 and **all 64 probabilities** to P*. A single-row reversal symmetry follows for this triple. The benchmark does not require the entire infinite law to have that symmetry. The previous D=0 law fails; the previous D=1/4 law with independently chosen pairs of row indices also fails as a labelled law, since its aligned q is 1/9, not 1/3. If independent row permutations are required at every length, even the aligned correlations vanish and C₃ becomes 1/8.

**Finite size matters.** For a bound, let S be the sum of a₂ through a_N. Then E[z₁ S²]=(N−1)(N−2)E[z₁a₂a₃] and E[S²]=N−1. Thus each of the six 3+1 moments has magnitude at most 1/(N−2). Their sum divided by four equals D−C₃ when E[Z]=0, even before row averaging. Therefore |D−1/4| ≤ 3/(2(N−2)). This bound is not asserted sharp.

No finite N forces exact equality. For a constructive witness, start with the uniform-sphere law below. A word with k agreements has probability 1/(2ᴺ(N+1) binom(N,k)), by integrating pᵏ(1−p)ᴺ⁻ᵏ/2ᴺ on 0 ≤ p ≤ 1. This is at least 4⁻ᴺ/(N+1). For each triple T let J(T) sum its twelve four-sign products other than the three rectangles. Add to each word's probability

    ± 4⁻ᴺ ε Σ_T J(T),    ε = 1/(24(N+1) binom(N,3)).

The change has magnitude at most half the lower bound. Orthogonality preserves normalization and all low marginals. Each term in J uses all three positions, so a specified triple retains only its own perturbation. Its six off-diagonal 2+2 terms and six 3+1 terms cancel in C₃, add in D, and leave E[Z] zero. Both laws preserve reversal, the full R₃ law and every rectangle marginal. They give D=1/4 ± 3ε/2. The witnesses depend on N and cannot keep a fixed nonzero discrepancy for unbounded N.

The response of the **selected triple** must not be confused with the response of the **whole N-event run**. For N=3,4,5 the positive perturbation gives D₃=17/64, 81/320, 241/960 respectively, compared with the same baseline D₃=1/4. The corresponding unperturbed whole-run D_N=1/(N+1) does not concern the fixed-triple limit.

## Keeping time order restores the whole interval

The ordered alternative requires the controls on every consecutive triple, not on triples chosen at arbitrary distances. It is enough to use the same perturbation directly on a single triple, Pη = P* + η J/64. Write r = z₁z₂ + z₁z₃ + z₂z₃. The possible (r,J) are (−1,−4), (−1,0), (−1,4), (3,−4), (3,0), (3,12). Consequently −1/6 ≤ η ≤ 1/6 is exactly the allowed range. Every law matches all three rectangle distributions, the small sign marginals and the full relative phase law; D₃ = 1/4 + 3η/2. This parameter is a counterexample device, not a fitted physical input.

Here is how to join the windows without a shared orientation. Write x,y,w for complete sign pairs, and m(x,y) = (1 + z(x)z(y)/3)/16 for their common two-event distribution. Start with a pair of events drawn from m. After x,y draw w with probability Pη(x,y,w)/m(x,y), then keep y,w. The probabilities sum to one. Summing out x returns m(y,w), so this is stationary and every overlapping window has exactly Pη. The probability of a longer word is the product of its triple probabilities divided by the product of its interior two-event probabilities. Reading it backwards changes nothing. In the interior of the interval every two-event state reaches every other in two steps with positive probability. The resulting finite chain loses dependence on its starting state: each two-step row shares a strictly positive common uniform component. The endpoints need only stationarity.

For example, η=−1/12 and +1/12 give D₃=1/8 and 3/8, respectively. Their ordinary three-event click rates are identical. With access to the separately prepared rays, the extra binary test instead gives 4097/8192 and 4099/8192 per preparation. This explains why matching the ordinary output does not settle the hidden response.

**A comparison with no adjustable parameter.** Use η=0 so even the entire three-event word law is P*. Given the two latest records z₂,z₃, the mean next record is (z₂+z₃)/4. Thus E[z₁z₄]=1/6 and the probability the two records match is 7/12. Conditional on the z sequence, the a signs are independent fair signs, so C₄ is the probability all four z's are positive: (1/4)(3/4)=3/16. The ordinary plus detector clicks with probability **19/131072 per launch**, strictly below the whole interchangeable range derived next. No access to internal signs is needed for that detector. This contrast tests the specific two-event memory rule, not all ordered processes.

## A microscopic mechanism and its competitors

The frozen supplement describes a maximally entangled pair, common unitary matching and an isotropic average, a finite monomial subgroup, and the three Pauli axes as qubit letters.[1] It explicitly says it constructs no propagator.[1] A common basis change leaves relative angles alone. **Our added rule** is to hold one relative analyzer direction fixed for a run and use fresh pairs at every event, with their signs controlling the triangles. Neither the distribution of relative directions nor this persistence follows from the common basis change.

For directions whose cosine is t, take the pair (|00⟩+|11⟩)/√2 and conjugate the second measurement basis. The probability of signs a,b is half the trace overlap of the two rank-one projectors. With Pₐ=(I+a u·σ)/2, Pᵦ=(I+b v·σ)/2, the trace identities of the Pauli matrices give (1+tab)/4. Conditional on t the pairs are independent. Averaging the single-column factors gives (1+t)/2 for R and (1−t)/2 for H. Thus Cₙ=E[((1+t)/2)ⁿ], Dₙ=E[((1−t)/2)ⁿ]. The first three moments of t need to be 0,1/3,0. Each of the following geometric rules supplies them without fitting. Each generates P* rather than assuming it.

| Relative direction held for the run, reference axis z | C₄=D₄ | Plus given survival | Plus per launch | Expected plus clicks per 2,949,120 launches |
|---|---:|---:|---:|---:|
| Uniform cube corners, t=±1/√3 | 7/36 | 43/72 | 43/294912 | 430 |
| Uniform sphere, t uniform on [−1,1] | 1/5 | 3/5 | 3/20480 | 432 |
| Uniform six signed coordinate axes, t=±1 each with probability 1/6, otherwise 0 | 5/24 | 29/48 | 29/196608 | 435 |

These are exact expectations, not measured clicks or a claim that one batch can resolve the difference. All three give the same entire sign law through three events, including D=1/4. At four, a detector on the transmitted output alone can tell their probabilities apart. The finite six-axis choice is not identified with the source's monomial subgroup.

The endpoints are sharp for **every** arbitrarily extendible four-column law meeting the three-column controls. By the same averaging argument only whole pairs survive. Put T_N=Σ zⱼ/N. Expanding its powers, repeated indices have total fraction tending to zero. Hence E[T_N²] tends to 1/3 and E[T_N⁴] to m₄=E[z₁z₂z₃z₄]. Since E[T_N²]² ≤ E[T_N⁴] ≤ E[T_N²], we get 1/9 ≤ m₄ ≤ 1/3, and C₄=D₄=(3+m₄)/16. The cube and axis laws attain the limits. This proves an interval, not a preferred point.

**Propagation depends on what persists.** For uniform orientations p=(1+t)/2 is uniform on [0,1], giving Cₙ=Dₙ=1/(n+1). Redrawing the orientation at every column instead gives 2⁻ⁿ, which misses the benchmark at n=3. Resetting after each group of three preserves each such group's law but yields C₆=1/16 instead of 1/7. This reset breaks arbitrary deletion. The absolute survival 8⁻ⁿ is the same. A decay of interference does not identify a charged or neutral mass.

## Physical scope

This work is an extension and a retrospective consistency test. None of the probabilities was measured. No comparison to experimental numbers, choice of energy scale or fit enters. The physical target remains x = 1−(M_W/M_Z)². The model has no rule assigning the W and Z poles. The immediate physical question is whether a common reference can persist across separated events as part of the network, rather than as an assumption about preparation.

See `question.md` for the scope and `verification.txt` for reproduction and checks. The unbounded-size conclusions are analytic arguments, not extrapolations from enumeration or formal proof certificates.

Attribution: [A. D. Wissner-Gross](https://orcid.org/0000-0002-4818-7674) developed Chain Theory. Its paper and compendium are licensed CC BY 4.0. External literature cited in this study has separate authors and licenses. We restate selected arguments, change notation and add independent calculations; the analysis and extensions in this study are our own independent work. See [CREDITS.md](../../CREDITS.md) for full attribution and licensing.

## Sources

[1] https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/papers/alpha/supplement.tex
