# Can the two W lines read a relative phase?

**No unequal share follows from these phases alone.** If the four summands carry open endpoint indices, even shared changes of sign force any convention-independent share to be **1/2** wherever defined. Different schedules can pass that test. If the phases are already invariant scalars, the test has no force, but the source still owes a rule selecting the scalars and making the four terms interfere.

## What the frozen text supplies

Locators are under `compendium/tex/parts/` at commit `a28db8998bce5bd5ef11195c05f13c86cd9dac5c`.

* `08-cell-4-2-weak.tex` 100–108, 119–160 gives the five-site roster path, rank 28 from dimension products, and the clock and centre generators passed to common support. Trace orthogonality makes their squares add. At count weight each line reads 28. Other line weights are considered and the two routes remain an open issue. Lines 162–172 distinguish the seven-site passage web even at equal rank. The rank decomposition supplies no four complex matrix elements with a common final state. The order-two share is distinct from a centre-to-clock ratio.
* `01-framework.tex` 208–214, 239, 496–518 gives conjugation projected to common support, a rephasing check moving Gram entries while preserving moduli, and fourth-root monomial matchings. Matching and cap data **generate** groups of orders 4, 12, 8 at dimensions 2, 3, 4 and 8, 12 on the outer and inner link types respectively. Group membership bounds phases. It supplies neither independent draws from each group nor an action by every generated root on every amplitude.
* In that theorem the per-vector diagonal basis phases act by similarity on linear holonomies and on the **linear element** associated to an antilinear holonomy. Characteristic polynomials survive. Treating the raw antilinear matrix as linear fails the cited check on 23 of 102 cycles. Indeed for a map $M K$ with $K$ complex conjugation, a passive basis change gives $M'=D_{out}^* M \overline{D_{in}}$ (star denotes adjoint). On a loop, for example, $M\bar M$ transforms by similarity. This example illustrates the distinction without assigning every printed spectrum to that square.
* `07-cell-3-2-photon.tex` 92–105 explicitly compensates near Schmidt phases direction by direction at the far end, factors out global phase and distinguishes the convention from the Ward generator. That stabilizer calculation does **not** assert five independently acting physical symmetries of a fixed W ket. A passive change of coordinates transforms all components consistently. A compensated change leaving a pair coefficient fixed need not move any proposed scalar.
* `01-framework.tex` 783–800 reports trivial relative elements for its two-path test at identity matching, with free corner matchings capable of moving results. Lines 880–902 distinguish a single (3,3) pair phase lost in Born squares from a cycle-sensitive block insertion. Neither census is a theorem for this W sum. Crucially, `15-quantum-information.tex` 251–262, 278–288 distinguishes basis transport around closed paths from a **transport-generator four-cycle of the qutrit-qubit register**. The latter supplies primitive fourth roots $\{i,-i\}$ at W, Z and photon. See also the hub centre in `05-gauge-structure.tex` 60. The register cycle can exist on a tree. The carrier datum alone assigns no labelled eigenvalue to each edge and each line.

See [the strict-positive case](orbit.md) for a separate proof when either zero rate removes the setting.

## Conditional test for open coefficients

Write $w=(8,6,6,8)$ and let $x,y$ denote centre and clock schedules in
$\mu_8\times\mu_{12}\times\mu_{12}\times\mu_8$, with $\mu_n$ the nth roots of unity. Assume fixed equal line normalization and bare real weights. Define

$$
R_x(g)=\left|\sum_j w_j g_j x_j\right|^2,\quad
T=R_x+R_y,\qquad P=R_x/T\quad(T>0).
$$

**Extra hypothesis.** Each term is an open coefficient between successive site frames with the same endpoint transformation on both lines. Rephase the whole basis at site $j$ by $d_j$ independently, also at the two ends. For a forward linear map $g_j=\bar d_{j+1}d_j$, for conjugating transport $g_j=\bar d_{j+1}\bar d_j$. Sign changes give the same rule either way. These are coordinate laws conditional on the type of the terms. The source does not identify its rank summands this way.

For $d_j\in H=\mu_2$ or $\mu_4$ the image is **all** $H^4$. Choose the first frame freely and solve one successive frame per prescribed edge factor. There is no closing constraint. This also works with mixed conventions or reversed arrows. Both groups preserve the allowed alphabets. The same $g$ acts on $x,y$ throughout. A single global edge phase would leave every rate unchanged and would miss this test.

### Classification

Uniformly averaging over the image annihilates every off-diagonal term, so
$\langle R_x\rangle=\langle R_y\rangle=64+36+36+64=200$.
If $P=p$ everywhere defined, $R_x=pT$ holds even at simultaneous zeros by nonnegativity. Averaging gives $p=1/2$. Thus the exact remaining question is equality of rate functions.

1. **Signs.** The coefficient of the distinct sign character $g_jg_k$ for $j<k$ is $2w_jw_k\Re(x_j\bar x_k)$. Orthogonality recovers each coefficient separately. Equality therefore means equality of real Gram matrices of the four labelled unit vectors in the plane, diagonals included. Sending each vector to its partner preserves norms of all real combinations, hence is well defined on their span and extends to an orthogonal map even in rank one. Rotations and reflections give exactly
   $y=cx$ **or** $y=c\bar x$.
   Both suffice. For schedules themselves restricted to signs this reduces to equality up to global sign.
2. **Shared fourth-root frame changes.** Now $g_j\bar g_k$ and its inverse are distinct characters. Recovering the ordered coefficients gives $x_j\bar x_k=y_j\bar y_k$ for all pairs. Fixing one index shows exactly $y=cx$, which suffices. For either test $c\in\mu_8\cap\mu_{12}=\mu_4$ by the two alphabets. Conjugation survives this stronger test only when already proportional.

For example $x=(1,i,1,1)$ and $y=\bar x$ have equal positive rates at every sign choice. With $g=(1,i,1,1)$ they give $16^2$ and $28^2$. Even for the survivors the individual rates are generally frame dependent. Indeed constant rate under signs would require four pairwise perpendicular nonzero vectors in the plane. A share passing this test does not validate the underlying rates.

### Domain and averaging controls

One zero rate with the other positive gives 0 or 1 and rules out invariance. A double zero has no share. To demand a share on the **whole** orbit also exclude any surviving pair whose first schedule can cancel. There is an exact test. For transformed phases, cancellation requires equal squared lengths of the outer and inner pair sums,

$$
128(1+\cos(k\pi/4))=72(1+\cos(l\pi/6)).
$$

The rational possibilities on the left are 0, 128, 256 and on the right 0, 36, 72, 108, 144. The irrational possibilities lie in distinct quadratic fields with rational intersection. Only zero matches, so each pair must cancel separately. This is possible precisely when $x_1/x_4$ and $x_2/x_3$ both belong to $H$ because $-1\in H$ and the factors are independent. For survivors the zeros coincide. Flat shared schedules thus have $|H|^2$ undefined settings out of $|H|^4$. A constant extension is a convention, not a measured fraction at zero intensity.

Pooling rates gives $\langle R_x\rangle/\langle T\rangle=1/2$, equivalently the total-intensity-weighted mean of defined shares. Dropping double zeros from both rate averages changes nothing in the ratio. An equal-weight mean of defined shares is a different invariant of the orbit. For $x=(1,1,1,1)$ and $y=(1,1,1,e^{i\pi/4})$ there are no double zeros for either group. For signs the mean is exactly

$$
\frac{4120440783}{10234764932}-\frac{173056853}{5117382466}\sqrt2 .
$$

The checker finds a nonzero irrational coefficient for fourth roots too. In contrast, if $y_j/x_j\in H$ for every edge, multiplying by that relative schedule alone need not swap the lines for fourth roots. When $x,y\in H^4$, the involution $g\mapsto\bar g/(xy)$ conjugates and swaps the two transformed schedules, giving mean 1/2 after omitting double zeros. For signs a relative sign schedule alone suffices by multiplication. Uniform averaging over conventions is a mathematical projection. An experiment sampling equal trials per setting or pooling events requires its own sampling rule.

## What can survive physically?

The same-edge relative phases $x_j\bar y_j$ already survive shared frame changes. So do products comparing those ratios across edges. The proposed separate squares contain **within-line** cross terms between different endpoints instead. Orthogonal readout removes between-line interference. Even an invariant comparison of two open maps needs a prescription for which components to compare and how it enters a read. Transporting all terms into one frame with reference factors, projecting onto a mixed line, or using the other line as a phase reference would change the observable.

If the terms are intrinsically labelled spectral scalars of closed processes, no endpoint multiplier acts on them. Then unequal shares are algebraically possible. For example, with invariant outer entries 1, inner entries $(i,i)$ versus $(i,-i)$ give rates 400 versus 256. The same available spectrum permits both choices. One must derive the branch assignments (or use spectral functions independent of labelling), relative references, and a coherent common output with those weights. If the inputs are already rates, multiplying unit phases into amplitudes before separate local squares leaves them unchanged. Adding rates generates no cross terms. Neither scalar interpretation obtains a line split just from the group orders. Unequal line normalizations could also give a fixed split, already through their squared ratio.

Thus the obstruction concerns the **bare coherent sums under the stated action**. It leaves room for a different invariant observable or a source-derived selection and interference rule. A numerical near match supplies neither.

## Reproduction

Run `python3 -I -B invariant_test.py`. The stdlib checker verifies both vertex images, all 4,096 ordered pairs of fourth-root schedules modulo separate global phases per test, zero counts, the reflection control and the mixed eighth-root mean using rational coefficients of $1,\sqrt2$. The proof covers the full alphabets. The checker tests the conditional mathematics only.
