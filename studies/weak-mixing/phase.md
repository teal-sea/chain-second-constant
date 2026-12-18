# Finite phase schedules and measurement precision

The link orders do **not** license free scheduling. In
[01-framework.tex, lines 496–518](https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/parts/01-framework.tex#L496-L518),
line 510 gives orders 8 and 12 for (2,4) and (2,3). Lines 498 and 512
describe per-vector rephasing as gauge acting by conjugation on holonomies.
Group membership alone supplies no rule for coherent link interference or
for separate choices on the two lines.

[08-cell-4-2-weak.tex, lines 133–150](https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/parts/08-cell-4-2-weak.tex#L133-L150)
gives the ordered rank contributions 8, 6, 6, 8 and adds orthogonal
line squares, both 784 at count weight. The separate whole count square
$(17/36)^2=289/1296$ appears in
[lines 410–422](https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/parts/08-cell-4-2-weak.tex#L410-L422),
with a limitation on the office derivation at line 431.

For this relaxation alone, a schedule is an ordered tuple of exponents
$0\le k_j<n_j$ for $n=(8,12,12,8)$, with $z_j=\exp(2\pi i k_j/n_j)$.
Each line has rate $|8z_1+6z_2+6z_3+8z_4|^2$. Both must be positive.

The observable $x=U/(U+W)$ complements the one-line share $W/(U+W)$
in [the weak chapter, lines 435–450](https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/parts/08-cell-4-2-weak.tex#L435-L450).
The supplied on-shell CODATA 2022 comparison band is
$0.22305\pm0.00023=[22282,22328]/100000$, inclusive.
The exact target is inside it since
$22282\cdot1296 < 289\cdot100000 < 22328\cdot1296$.

## Census

**No schedule pair gives the exact target. Independent schedules do reach
the band.** Each hit column gives ordered rate pairs followed by ordered
schedule pairs with multiplicity. A rate pair means a pair $(W,U)$, even
when several such pairs give the same share.

| Schedules | Positive rate pairs | Positive schedule pairs | Exact hits | Band hits |
|---|---:|---:|---:|---:|
| Shared | 310 | 9,120 | 0 / 0 | 0 / 0 |
| Fixed $W=28^2$, free $U$ | 310 | 9,120 | 0 / 0 | 0 / 0 |
| Independent | 96,100 | 83,174,400 | 0 / 0 | 35 / 24,448 |

One line has $8\cdot12\cdot12\cdot8=9,216$ schedules including identity,
with 311 distinct rates. Exactly 96 schedules give zero. The remaining
9,120 schedules have this distribution.

| Schedules per positive rate | 4 | 8 | 16 | 32 | 96 | 192 |
|---|---:|---:|---:|---:|---:|---:|
| Number of rates | 2 | 23 | 100 | 175 | 2 | 8 |

Write $m(r)$ for a rate's multiplicity. Shared schedules weight $(r,r)$
by $m(r)$ and give $x=1/2$ throughout. Fixed W takes one unphased
reference and weights $(784,r)$ by $m(r)$. Counting all four schedules
realizing 784 instead would multiply that row's schedule counts by four.
Independent schedules weight every ordered pair by $m(W)m(U)$.
Of $9,216^2=84,934,656$ raw pairs, 1,760,256 have at least one zero.
Testing positivity for every retained rate certifies $U+W>0$ for every
row. No rotations, conjugations or swaps are quotiented out.

## A fitted match

Take $k_W=(0,0,3,0)$ and $k_U=(0,3,6,3)$. Direct substitution gives
amplitudes $22+6i$ and $(2-4\sqrt2)+(6+4\sqrt2)i$. Thus
$W=520$, $U=104+32\sqrt2$, and
$x=(104+32\sqrt2)/(624+32\sqrt2)$. This rate pair accounts for
$16\cdot32=512$ ordered schedule pairs.

For a separate integer check, squaring gives
$141421<100000\sqrt2<141422$. Hence $14925472<100000U<14925504$.
The share increases with $U$ at fixed positive W, and

$$
\frac{22282}{100000} <
\frac{14925472}{52000000+14925472} <
x <
\frac{14925504}{52000000+14925504} <
\frac{22328}{100000}.
$$

The share is irrational since a rational share would make
$U=520x/(1-x)$ rational. The witness was selected for agreement within
the fixed grid. It is a fitted match with no predictive significance
established here. These are combinatorial counts. No probability law
on schedules is assumed and no parameters were adjusted.

## Reproduction and safeguards

Run from the study directory with assertions enabled.

```sh
python3 -I -B phase_test.py
```

Append `--rates` for the complete one-line ledger, including zero.
Each tuple represents $a+b\sqrt2+c\sqrt3+d\sqrt6$ in that order.
These coordinates are unique since $\sqrt3$ lies outside
$\mathbb Q(\sqrt2)$. The checker sums real and imaginary components
using twice-cosine tables and half weights, then adds their squares.
For every tuple of exponents it independently evaluates
$200+2\sum_{i<j} w_i w_j\cos(2\pi(k_i/n_i-k_j/n_j))$
using a table on the 24th roots, with $w=(8,6,6,8)$.

For each threshold $p/q$ the sign tested is that of $(q-p)U-pW$.
Write the result as $A+B\sqrt3$ with $A,B$ in $\mathbb Q(\sqrt2)$.
Agreeing signs or a zero settle the sign directly. For opposite signs use
$\operatorname{sgn}(A)\operatorname{sgn}(A^2-3B^2)$, applying the
same rule with 2 inside the quadratic field. Independently, integer
square roots bound each radical scaled by $10^{20}$ to within one unit.
For every nonzero vector the scaled estimate must clear the error bound
$|b|+|c|+|d|$ with the same sign. Zero uses coefficient equality.
All decisions use integers.

As a reachable control on the shared schedules, the checker sets both
endpoints and the equality target to $1/2$. All 310 rate pairs and
9,120 assignments must pass both tests, exercising equality and both
inclusive boundaries.
