# Channel norm on the frozen W word

**Verdict.** Both local phase rings already admit a pair of scalar amplitudes with the desired rate ratio. Even rational vectors suffice. Neither freedom supplies a source selection of the pair. Keeping the clock amplitude fixed at 28 imposes a stronger denominator test that survives arbitrarily many components.

References below use F = `compendium/tex/parts/01-framework.tex`, W = `compendium/tex/parts/08-cell-4-2-weak.tex`, I = `compendium/tex/instruments.tex`. Line numbers refer to the frozen text. All arithmetic here is conditional on the indicated read.

## What must be represented

Write A and B for centre U and clock W rates. The orthogonal model has Z rate A+B (I:1198–1207). Equating the centre share to the whole count square gives

    A/(A+B) = (17/36)^2,    A/B = 17²/(36²−17²) = 289/(19·53).

This is a proposed identification. W:411–421 counts 17 nonzero letters among 36, with sector weights 1/6, 1/12, 0, 3/4 summing to one. Counting nonzeros is different from summing those weights. W:461–464 reports zero matches in 72 readings of the office test. In particular 19 and 53 arise automatically as 36 minus and plus 17. Factoring this complement cannot independently explain the choice.

## What the read selects

W:125–145 gives the word measure 8+6+6+8 and passed matrices i diag(1,−1,0,0), i diag(2,2,0,0). Their Hermitian trace Gram matrix is diag(2,8). Complex coefficients preserve the zero cross term. In unit line coordinates use A/B = |u/w|². With raw coefficients use 4|u/w|² instead (halve u to translate a unit-line witness). A lone phase on either line changes neither. The trace alone with equal raw coefficients gives share 4/5. The printed count convention explicitly uses 28 on each line.

W:148–160,446–452 and I:1207–1209 give the following relative weights, in count, pair, sup-pair, sup-near, direct-sum and mixed order.

    k                 1  1  1   4   6   3
    A/B amplitude     1  1  1  16  36   9
    A/B Born          1  1  1   4   6   3

None works. The register cancels. Adding the two amplitudes coherently would change the model. The same six forms across whole sinks supply no additional ratio.

## Phase and weight arithmetic

F:496–518 gives generated phase orders 4,12,8 at ends 2,3,4 and 4,12,8,12,24,8 at links 22,23,24,33,34,44 respectively. In particular the dock joins i and a primitive cube root ω, while the junction has eighth roots. Per-vector rephasing acts by conjugation on the stated holonomies. F:691–695 gives multiplicity as the product of passed dimensions and coherent weight as its square root before register division. Thus the dock gains are 1,√2,√3,√6 and the leg gains 1,√2,2,2√2.

Let ζ_n = exp(2πi/n). The additive span of unrestricted phase copies is Z[ζ_n] (opposite phases supply negatives). Since i√3 = 1+2ω and √2 = ζ_8 + ζ_8⁻¹, the phase fields are

    K12 = Q(i,√3),    K8 = Q(i,√2),    K24 = Q(i,√2,√3).

Indeed ζ_8=(1+i)/√2, ω=(−1+i√3)/2 and 8 and 12 have lcm 24. With independent gain and phase products the dock span is Z[ζ_12]+√2 Z[ζ_12] before division, the leg span Z[ζ_8]. The former has field K24, the latter K8. The joint phase ring under multiplication and addition is Z[ζ_24]. These are envelopes for the stated operations. The census of phases gives no license to repeat arbitrary records, mix links coherently or feed an output norm back as a weight. W:189–192 separately places dock cells in Q and leg cells in Q(√2), with √3 entering the closed Z read via (3,4).

## Scalar proof and controls

Use N(x)=x conjugate(x), the Hermitian norm squared, with values in the real subfield. It is multiplicative. It suffices to represent 1007, since x ↦ 17/x interchanges the two norm problems. For a real scalar the equation would put √1007 in Q(√2,√3). Its three quadratic subfields have square classes 2,3,6 by the independent sign changes. None has class 19·53.

Put s=√2, t=√3. Each row gives two factors of a clock amplitude w. Multiply them and take u=17. The factors' norms are respectively 19 and 53, so N(w)=1007 and N(u)+N(w)=36². These constructions start from the target.

| Field | First factor | Second factor |
|---|---|---|
| K8 | 1+3is | 2+7i |
| K12 | 4+it | 2+7i |
| Q(t,is) | 1+3is | t+5is |
| Q(s,it) | 4+it | 5s+it |

In particular the first two pairs are integral phase sums even before register division. In K8 use i√2=ζ_8+ζ_8³ and in K12 use i√3=ω−ω² with ω=exp(2πi/3), then distribute products. The test verifies these expansions with 63 and 54 clock terms respectively before cancellations. These multiplicities are freely chosen. Even an optimal expansion needs at least 32 unit terms by |w|=√1007>31. The ratio itself cannot be an algebraic integer since its norm is rational nonintegral. K24 inherits both witnesses. A positive control already in Q(i) is 53=2²+7².

Here is the obstruction for the other complex proper subfields. In Q(√d,√(−e)) the norm is x²+e y² over Q(√d), with d=1 for the quadratic cases. At the indicated odd prime p, d is a nonzero square and −e a nonsquare modulo p.

| d | e | p |
|---|---|---|
| 1 | 1 | 19 |
| 1 | 2 | 53 |
| 1 | 3 | 53 |
| 1 | 6 | 19 |
| 6 | 1 | 19 |
| 6 | 2 | 53 |

Indeed a simple root of X²−d lifts to Q_p by correcting one digit at a time (2X invertible), so we can evaluate x,y there. Divide both by p to the power of their minimum valuation. At least one resulting coordinate is a unit and the reduced form cannot vanish modulo p. Thus the original norm has even valuation, whereas the required valuation is odd. This includes the Gaussian and cube-root-only failures at different primes. As a **negative control even in K24**, 23 cannot be a norm. Both 2 and 3 are squares mod 23 (5² and 7²), while −1 is not, so the same proof embeds the whole real field into Q_23.

This exhausts the subfields. Independent flips of s,t,i form the elementary abelian group of order eight (the real biquadratic field has degree four and i doubles it). Each subfield is spanned by the monomials fixed by its subgroup, since each monomial is a sign character. A nonreal quartic has one real quadratic direction d in {2,3,6} and one negative class −e up to multiplication by d and squares. This gives the six quartics above, four successes and two failures. The four imaginary quadratic fields correspond to e=1,2,3,6. All real subfields inherit the real obstruction.

## What survives when the source sizes are retained

* **Fixed clock.** If w=28, the required A is 28²·289/1007. For amplitudes built by sums and products of phase letters and gains with denominators prime to 19 and 53, every finite sum of Hermitian squares becomes an algebraic integer after clearing such denominators. A rational algebraic integer is integral (rational root test). The required reduced denominator still contains both primes. This also covers the displayed registers 36,67,201,319, the swapped leg coefficients and raw trace factors. A common normalization cancels. Arbitrary field division, or changing the clock norm, escapes this argument.
* **Even a variable clock with the same link budget.** As a relaxation, independently decorate each term 8,6,6,8 on each line by any 24th root. Allow any partition into coherent blocks whose squared moduli then add. For each rate take the mean over the eight field embeddings. It is a nonnegative integer. Diagonal terms are integers and each cross term uses twice the mean of a root, in {−2,−1,0,1,2}. To see this, average ζ_24^(kj) over j coprime to 24. By CRT the mean factors into averages over units modulo 8 and 3. The first is zero unless 4 divides k, then ±1, and the second is 1 or −1/2. Every conjugate rate is bounded by 28² by the triangle inequality and summing block squares. A rational A/B forces the same ratio of means. Thus the positive clock mean must be divisible by 1007 yet at most 784. This also rules out the raw factor 4 since 289 is coprime to 4·1007. This bound concerns integer link measures, not arbitrary gain-weighted records.

## Unresolved components and selection

For orthogonal records use sums of N, with no cross terms between records. Already over Q take U=(17), W=(31,6,3,1), since 961+36+9+1=1007. With this fixed U even three rational W coordinates fail. Clearing a common denominator D would give 1007D² as three integer squares. If D is even, reduction mod 4 forces all three even, so descend to D odd. Then the residue is 7 mod 8, impossible from 0,1,4. With both vectors free U=(17,17), W=(42,15,5) works at twice the rates. Two rational coordinates on each side would be a Gaussian scalar quotient, already excluded. Over Q(√2) two real W components suffice by taking the real and imaginary parts of the K8 product. Packing components into a complex number is a norm identity and does not establish a physical phase relation.

There is an independent rule for **which records add**. F:837–853 uses one-act pinching to sum squared readouts. At the dock the gain histogram (W:424–427) gives 79+48·2+42·3+3·6=319. Even a free partition of those washed records into complementary channels cannot give the proposed share. Its reduced denominator 1296 would have to divide 319 (or 638 for two copies). At the W word F:307–311,317–326 selects the washed dark legs under the key and slot reading. Using W:189–191, the two identical components each give

    L = 8(7/2400 + 7√2/2700),
    2L² = 10241/3645000 + (98/50625)√2.

This reproduces the printed closure. It corrects 28² equally at the library W and Z words. Assigning the correction alone to U against 28² would even give an irrational ratio. The different closed-genre comparison at W:191–193 also has nonzero irrational coordinates. Neither read supplies a centre/clock decomposition with the witness weights. The overlap in W:85–93 gives equal squared moduli 1/3 and no such prescription either.

**Conclusion.** The obstruction to a real square cannot be extended to arbitrary complex scalar norms or vector rates. The displayed source operations select other values. No independent rule was found generating the needed multiplicities, projected components or relative normalization. The certificates are representability tests only. The exclusions above are scoped to the specified reads and budgets.

Run `python3 -I -B norm_test.py`. The test uses exact rational coordinates in the monomial basis, checks local residues and all 24 phase traces, and recomputes the controls and source comparisons from constants. It reads no checkout data at runtime. The standalone norm check uses the conjugate quotient, which has the same norm. The combined checker additionally verifies the literal quotient by multiplication.
