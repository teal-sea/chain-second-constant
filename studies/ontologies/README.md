# What if matter is what can live at the ends of the network?

**Three extensions of Chain Theory, not predictions of its published axiom.** Treating particles as charges at the ends of the network gives a conditional selection rule for one family. A loop with a second copy of the original link can detect whether the family and that link have the same orientation. The test survives averaging over every fourth-root matching. It cannot pick an absolute orientation.

The fixed source is `physical-superintelligence/chain-theory` at `a28db8998bce5bd5ef11195c05f13c86cd9dac5c`. The supplement gives the qubit-qutrit tensor link the representation of a left quark doublet. It counts 172 records and distinguishes its readout unit from a momentum propagator (lines 175, 281, 300, 419).[1] The compendium already discusses open ends, anomalies and holonomy. Its correspondence to physical fields is qualified, and the weak chapter leaves the whole-word identification open.[2][3][10] The new choices below concern what to keep as physical information, not adjustments to those records. The calculations are retrospective. None uses the measured angle as an input.

## 1. Particles as consistent boundary charges

Treat a particle species as a possible charge label at a boundary, not a little bundle of constituent particles. Label composition means tensor product. Write the group as $G=(SU(3)\times SU(2)\times U(1))/\mathbb Z_6$, let $n=6Y$, and use $V=(3,2)_1$ for the oriented link (subscripts here are **n**, not Y).[1] A word with $a$ copies of $V$ and $b$ duals has $n=a-b$, so at least $|n|$ factors are needed.

The five familiar representations, written as left-handed fields, occur already at that lower bound. Reading the right-handed singlets as left-handed charge conjugates changes their signs and conjugates their color representations.[2]

| Boundary label | Representation | Shortest word | Copies inside that word |
|---|---|---|---:|
| Quark doublet | $(3,2)_1$ | $V$ | 1 |
| Conjugate down | $(\bar 3,1)_2$ | $V^{\otimes 2}$ | 1 |
| Lepton doublet | $(1,2)_{-3}$ | $(V^*)^{\otimes 3}$ | 2 |
| Conjugate up | $(\bar 3,1)_{-4}$ | $(V^*)^{\otimes 4}$ | 6 |
| Conjugate charged lepton | $(1,1)_6$ | $V^{\otimes 6}$ | 25 |

These are representation multiplicities, not numbers of generations. Tensoring alone overproduces: at length six the pure forward word has 28 distinct representation types. A cutoff treating both orientations equally also includes the conjugate of each word. And if every link were a fermionic constituent with no extra degrees of freedom, word parity would be $a+b\equiv n\pmod 2$. The three weak singlets would be even. Endpoint labels avoid that false identification but do not derive spin or statistics.

### What selects a family? A conditional proof

**Added rules:** choose the orientation $V$ and a four-dimensional left-handed Weyl description. Require that $V$ occurs, forbid a representation together with its conjugate, cancel the local gauge and mixed gravitational anomalies and the ordinary global $SU(2)$ anomaly, and minimize total complex internal dimension D, counting multiplicities, not Weyl spin components. A neutral self-conjugate spectator cannot lower the minimum. These are assumptions, not outputs of the link. Frampton and Mohapatra already obtained a 15-fermion minimum with different starting assumptions. The anomaly strategy itself is old.[4][5]

1. The table gives a candidate at D = 15. To look for any rival with D at most 15, remove one $V$, leaving at most nine dimensions. The cubic color anomaly of $V$ is 2 in fundamental units. The nontrivial color representations that fit are $3,\bar3,6,\bar6,8$, with cubic coefficients $1,-1,7,-7,0$. This list follows from $\dim(p,q)=(p+1)(q+1)(p+q+2)/2$. Multiply each coefficient by its weak dimension. Exactly two colored contents yield the needed $-2$: an antitriplet doublet or two antitriplet singlets. Each costs six dimensions. A sextet cannot be compensated by the three remaining dimensions; an octet leaves no room for a compensating color charge.
2. With the antitriplet doublet of charge $m$, the mixed color anomaly is $1+m$. The quadratic color index is the same for conjugates. Hence $m=-1$, precisely the forbidden conjugate of $V$. If the ban is removed, this pair is the minimum, D = 12.
3. For two antitriplet singlets the mixed color condition gives $n_1+n_2=-2$. In the three remaining colorless dimensions the mixed weak anomaly needs $-3/2$. Singlets contribute zero, and a weak triplet would need noninteger $n=-3/4$. Thus a doublet of charge $-3$ is necessary. The mixed gravitational condition then needs one more singlet of charge 6. The abelian cubic condition becomes $n_1^3+n_2^3=-56$. Hence $n_1 n_2=-8$, so the unordered pair is exactly $\{-4,2\}$. This needs no hypercharge search bound. There are four weak doublets counting color, an even number. All five representations obey the quotient test below.

**What was selected:** one family of 15 internal Weyl components without a sterile neutrino, up to ordering, for the chosen seed. In fact, the proof uses the ban on conjugates only once: it suffices to exclude the partner of the original link. This specifies neither one of the repeated copies in the tensor words nor why the world chooses this chirality, minimality or three generations. Reversing the seed gives the conjugate solution. No claim of historical priority.

**A constructive cross-check.** Take the direct sum of the two ends, $H=(3,1)_{-2}\oplus(1,2)_3$, not the six-dimensional tensor link. Its determinant is one. An exterior product is antisymmetric: using the same basis direction twice gives zero. The nonempty even exterior powers $R=\Lambda^2 H\oplus\Lambda^4 H$ give $10+5=15$ states. Picking two color directions, one of each kind, or two weak directions gives respectively the conjugate up, the link itself and the conjugate charged lepton. Picking four means omitting one; since $\det H=1$, this gives the conjugate down and lepton doublet. Each appears once. This recovers the same representation by a separate rule, not a second prediction. Choosing the even sector and dropping the vacuum are extra assumptions if this is used as the construction. Exterior degree is not physical fermion parity here. The exterior-algebra description is established prior work.[6]

## 2. Interactions as oriented comparisons around loops

A frame carried around a closed path can come back changed. Multiply the transformations along the path in order; the resulting transformation is a holonomy. A change of starting frame conjugates the product, leaving its trace invariant. A projective intensity $|\mathrm{Tr}_V U|^2$ gives 36 at identity and zero for the weak rotation $\mathrm{diag}(i,-i)$ with color fixed. But a scalar phase gives 36 whatever its value. This is a reason to compare two paths coherently rather than just counting or squaring. Wilson-line references and chiral worldline constructions have precedents.[7][8]

**Quotient check.** For color triality $t=1,-1,0$ on $3,\bar3,1$ and weak parity $j=1,0$ on doublets and singlets, the kernel generator $(e^{2\pi i/3}I_3,-I_2,e^{i\pi/3})$ acts by $\exp[i\pi(2t+3j+n)/3]$. Every row gives one. Projecting onto color triality zero alone would wrongly delete all the quarks. Identifying all scalar phases would be a further quotient, not this one.

**A joint test.** Assign equal weight to each of the 15 internal states and let a central loop phase $z$ act by $z^n$. This is a proposed readout, not the paper's trace. Its unnormalized character is

$$\chi(z)=6z+3z^2+2z^{-3}+3z^{-4}+z^6.$$

A family and its conjugate have identical quadratic charge sums. Their difference in this oriented comparison is instead

$$\chi(z)-\chi(z^{-1})=(1-z^{-2})^3(1-z^3)^2.$$

This follows by expansion. It also displays the three color and two weak modes of the determinant-one five-dimensional end space. Alternating exterior powers give the determinant identity; the exterior-algebra description of matter is established prior work.[6] The virtual difference does not by itself specify a positive matter spectrum: adding conjugate pairs leaves it unchanged.

At $z=e^{i\phi}$ the first and third odd moments vanish, but $\sum d n^5=4320$, so $\operatorname{Im}\chi(e^{i\phi})=36\phi^5+O(\phi^7)$. At $z=i$ the traces are $-1+8i$ and $-1-8i$. Both have squared magnitude 65. In an ideal controlled-path thought experiment, prepare the internal state uniformly, the path in $|+\rangle$, and apply the holonomy only along path 1. Measuring path Pauli Y gives $P(+)=\tfrac12(1+\operatorname{Im}\chi/15)$, hence **23/30 versus 7/30**. The normalized mirror-paired spectrum gives **1/2**. Reversing the path also reverses the sign. This is not a claim about parity violation in nature or about a feasible particle detector. The path orientation, charge convention, branch coherence and reference must be specified independently. Averaging over both orientations erases the difference.

### Can the original link itself serve as the reference?

Yes, in an enlarged readout. Put a second copy of the six-dimensional link beside the family as a **probe**, not another matter field. Use the same matching $g$ on both blocks. Write $r=\mathrm{Tr}_R(g)$ and $v=\mathrm{Tr}_V(g)$. Prepare the normalized maximally entangled vector on $W\otimes W^*$, $W=R\oplus V$. Act with $g$ on the first half and project back onto the starting vector. The amplitude is $(r+v)/21$, the trace divided by the dimension. Compare with $W'=\bar R\oplus V$ using the same preparation rule. Only the family is conjugated, so the amplitude becomes $(\bar r+v)/21$.

The supplement's fourth-root monomial matching groups have orders 384 and 32.[1] Take a uniform draw from their determinant-one product subgroup, 3,072 elements. As a sensitivity check, extend the representations to the entire product of 12,288 elements by the indicated exterior and tensor powers, not by assuming every matching lies in $G$. Both finite averages give:

| Mean return probability | Same orientation | Opposite orientation |
|---|---:|---:|
| Family alone | $5/225$ | $5/225$ |
| Shared matching, coherent link reference | $8/441$ | $6/441$ |
| Independent matchings, or dephase between the two blocks | $6/441$ | $6/441$ |

Why the difference survives: each basis wedge has its own character under the diagonal fourth roots. At determinant one, weights differing by a constant vector modulo four coincide, but distinct nonempty proper subsets do not. Complementary subsets represent conjugates there. The permutations act transitively within each of the five color/weak occupancy types, so each type is irreducible and occurs once. The link is one of those types. Its conjugate is absent, since the complementary subsets have odd size. For the full product the diagonal weights are distinct without identifying complements and the conjugate link is again absent. Character orthogonality therefore gives means $\langle |r|^2\rangle=5$, $\langle |v|^2\rangle=1$, $\langle r\bar v\rangle=1$ and $\langle rv\rangle=0$. Expanding the two squared amplitudes gives the table. The test counts the presence of the link relative to its conjugate, not the other four multiplets individually.

This detects **relative orientation**, not an absolute arrow: reversing both gives the same intensity even before averaging. A common matching, uniform sampling, block coherence and a joint return projection are added physical resources. No phase schedule is chosen. The compared spectrum with the family reversed is a control, not a rival solution with the same oriented seed.

## 3. Physics as the process of joining links

Hold the measurement apparatus fixed and change only how two rank-two pairs occupy a three-level junction. Keep success and failure branches in ordinary quantum mechanics. This changes the source's conditioning rule: the supplement retains a normalized successful join, and explicitly states its ordinary quantum probability for aligned pairs (lines 294 and 494-496).[1]

Let $A,B$ be the two $3\times2$ isometries embedding the pairs. A projection onto the fixed qutrit Bell state leaves a two-qubit coefficient matrix $A^T B/(2\sqrt3)$ and retains the projected qutrit ket. Thus $p=\|A^T B\|_F^2/12$. With both supports on levels $(0,1)$, $p=1/6$ and the remote pair is maximally entangled. Move the second to $(1,2)$: $p=1/12$ and the remote pair is a product. Moving both by the same permutation leaves the result unchanged. Retaining the qutrit ket and the spectator gives the paper's full twelve terms in the aligned case, not four.[1]

**What a hidden matching costs.** Use the 96 fourth-root pair vectors of the source as possible preparations: six ordered choices of distinct qutrit levels and two independent fourth-root phases, giving $6\cdot4^2=96$.[1] Draw two independently and uniformly, an extra postulate. Across the 9,216 ordered pairs:

| Relation | Preparations | Join success | Remote state given the labels and success |
|---|---:|---:|---|
| Same plane | 3,072 | 1/6 | Maximally entangled |
| Different planes | 6,144 | 1/12 | Product |

Mean success is $1/9$. Exactly **half the successful events**, not half of all preparations, are identifiable Bell pairs when the labels are known. With all labels forgotten the success-weighted remote state is $I_4/4$. Independently, twirling each input over its phases and placements gives $I_6/6$, so projecting the two junction qutrits cannot correlate the remaining qubits. Mixing up a random physical preparation with an unknown choice of coordinates would invalidate this interpretation. This is a quantum-information contrast, not an electroweak mass or a new experimental measurement.

## What the three proposals leave open

The endpoint spectrum gives $\mathrm{Tr}\,T_3^2=2$ and $\mathrm{Tr}\,Y^2=10/3$. With a common trace per internal state the weak share is $2/(2+10/3)=3/8$. That number is **not** a prediction of the on-shell weak angle. It is an index ratio in an extra convention. No momentum dependence, independently normalized weak vertex or physical W and Z poles have been derived. Counting projections along a chain does not fix that gap either. A transfer operator can describe correlation decay under specified dynamics, not automatically a particle mass.[9]

**Remaining test:** can the network prepare and read the coherent sum of the family and the link without inserting a new operation? An apparatus restricted to measurements that are block diagonal in those two sectors cannot see their interference. The dephased row above is the control for that restriction. Showing how the off-diagonal comparison is generated, or proving that the proposed operations cannot generate it, would settle whether this test belongs to the network itself.

## Reproduction

Run in the unpacked directory using Python 3 with assertions enabled, no installed dependencies or access to upstream code:

```text
python3 -I -B sectors_test.py
python3 -I -B completion_test.py
python3 -I -B probe_test.py
python3 -I -B reference_test.py
```

The first test cross-checks the tensor candidates by decomposing all 28 pairs of nonnegative link and dual counts with total at most six. It does not derive the selection rule. The second checks the finite color elimination and rational identities used in the ordinary proof above. The third checks the Laurent coefficients, quotient action, reversal controls and every ordered preparation in the join example. The fourth computes signed traces from the action on basis subsets for every matching. The claims are conditional mathematical results, not formal proofs checked by a proof assistant or a blind test against new data.

Attribution: [A. D. Wissner-Gross](https://orcid.org/0000-0002-4818-7674) developed Chain Theory. Its paper and compendium are licensed CC BY 4.0. External literature cited in this study has separate authors and licenses. We restate selected arguments, change notation and add independent calculations; the analysis and extensions in this study are our own independent work. See [CREDITS.md](../../CREDITS.md) for full attribution and licensing.

## Sources

[1] https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/papers/alpha/supplement.tex
[2] https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/parts/05-gauge-structure.tex
[3] https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/parts/08-cell-4-2-weak.tex
[4] https://arxiv.org/pdf/hep-ph/9312230
[5] https://arxiv.org/pdf/hep-ph/0101329
[6] https://arxiv.org/pdf/0904.1556v2
[7] https://arxiv.org/pdf/1411.6540v3
[8] https://arxiv.org/pdf/2506.23459
[9] https://arxiv.org/pdf/1308.3318v2
[10] https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/parts/07-cell-3-2-photon.tex
