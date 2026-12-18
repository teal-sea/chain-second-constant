# Propagation: the slowest charged and neutral modes

**The W is lighter than the Z. The slowest signals in this model give the
opposite ordering if a faster decay means a heavier particle.** In the
audited split model the slowest charged magnitude is 2t with
t = 8|C|/(15 pi), and the slowest neutral magnitude is 2/3. Because
2t < (2/3)^2 for every |C| <= 1, the charged log gap is more than twice the
neutral log gap. The ratio is unchanged by two-step blocking, the scale |C| is
still free, and C = 0 leaves no charged survivor. The label is a block grading,
not electric charge, and no pole or mass is computed.

This study is part of a retrospective audit of Chain Theory. It adds rules; it
does not extract them from the source. The persistence background is in
[the persistence note](../persistence/README.md). Credits and licenses are in
[the repository credits](../../CREDITS.md).

## Scope and added assumptions

The audited construction is the split extension. The additions are a neutral
transfer, a neutral comparison rule, and a positive spectral hypothesis. None
of them is read off the source, and no measured input enters.

- Split action D(V) = V ⊕ 1 on a two-dimensional plane plus a reference level.
- Right turn U = V (eps = +1) or V^-1 (eps = -1), with b(c) odd, so the branches
  are equally likely given the ordinary rotation.
- V Haar on SU(2), independent successive steps, and one operator transfer
  T(X) = E[W X W*] with W = D(V) (x) U.
- On the traceless block, the Haar rotation has second moment
  E[R_ia R_jb] = δ_ij δ_ab / 3. We use the charged spectrum derived in the
  [persistence calculation](../persistence/README.md). There c = tr(V)/2,
  b(c) = E[eps | c] and C = (5 pi/4) E[b(c)c(1-c²)]. Every value of C from
  -1 to 1 is allowed. For example, take b(c) = C sign(c).
- The comparison rule below, and the positive spectral representation used for
  the moment test, are hypotheses. They are not consequences of the source.

## The two sectors

The 36 operator directions split into 20 neutral and 16 charged. Charge here is
the block grading G = Q - 2I/3, never an electromagnetic charge. All multipliers
are per-step amplitudes on one added lattice.

| Sector | Directions | Multipliers |
|---|---:|---|
| Neutral | 20 | 1 twice, 2/3 once, 1/6 five times, -1/6 three times, 0 nine times |
| Charged, one sign sector | 8 | -t four times, 2t twice, 0 twice for C > 0; global negation for C < 0 |

The two charged sign sectors are conjugate, so the full charged block has 16
directions. The neutral trace is 3 and the charged trace is 0, giving total
trace 3 for every rule. At C = 0 every charged multiplier vanishes. The neutral
spectrum is identical for every rule and every C, because no selector enters
that block.

Write Y for the 3 by 3 matrix of coefficients of the products of traceless
Pauli matrices on the plane and qubit. The forward and inverse branches send
Y to R Y Rᵀ and R Y R, respectively. Their separate rotation averages are
tr(Y) I / 3 and Yᵀ / 3. The equal mixture therefore acts as

    T(Y) = (tr(Y) I + Yᵀ) / 6.

The neutral 2/3 mode is X0 = sum_i sigma_i ⊗ sigma_i, the Y = I direction.
The five 1/6 modes are symmetric traceless, the three -1/6 modes are
antisymmetric, and the nine zeros are six single-vector and three
level-traceless directions. The charged 2t mode is the slowest surviving
charged amplitude; the four t modes are faster, and the two zero directions do
not survive.

## The comparison rule

Add, as a new conditional rule, the following reading: within each label sector
take the slowest surviving decaying mode, meaning the largest magnitude strictly
below 1, and compare the log gaps g(l) = -ln l. This uses no measured mass and
no hand-picked faster mode.

- Neutral: the decaying magnitudes are 2/3, and 1/6 (five positive and three
  negative). The slowest is 2/3.
- Charged: for C != 0 the nonzero magnitudes are t and 2t. The slowest is 2t;
  the largest charged magnitude is 2t, not t.

With t = 8|C|/(15 pi) and |C| <= 1,

    2t = 16|C|/(15 pi) <= 16/(15 pi) < 4/9 = (2/3)^2,

because pi > 12/5. Therefore 1/(2t) > (3/2)^2, so

    R = g(2t) / g(2/3) = ln(1/(2t)) / ln(3/2) > 2.

The inequality is strict for every C != 0.

Two-step blocking squares every multiplier. The slowest charged magnitude
becomes (2t)^2 and the neutral one becomes (2/3)^2. Both log gaps double, so R
is unchanged, and the strict bound survives as (2t)^2 < ((2/3)^2)^2.

The scale is not fixed. As |C| runs over (0, 1], R decreases from infinity to
R_min = ln(15 pi/16) / ln(3/2), which lies between 2 and 3: a target R = 2 would
need |C| > 1, while R = 3 needs |C| = 5 pi/18 < 1. A prescribed target above
or equal to R_min fixes one |C| = (15 pi/16)(2/3)^R, so the rule accommodates many
magnitudes and predicts none of them. At C = 0 the charged block vanishes,
so there is no charged survivor and no ratio. The attainable range for
nonzero C is [R_min, infinity), including the endpoint at |C| = 1.

## What the rule rejects

If the same strictly increasing mass function of the gap were added on top, R > 2 would place the charged
label above the neutral one. The natural ordering with the charged mode lighter
would require R < 1, so the added rule alone rejects that ordering. This is not
a mass prediction: no dispersion relation, lattice spacing, continuum limit or
pole enters, and the amplitude scale |C| remains free. Choosing the faster
neutral 1/6 mode instead of 2/3 would be a hand selection; it changes the
conclusion at large |C| and is not the rule.

## Positivity: map and operator

T(X) = E[W X W*] is a convex combination of unitary conjugations, hence
completely positive as a map. That is not the same as positive semidefinite as
an operator on the 36-dimensional operator space with the Hilbert-Schmidt inner
product. T is self-adjoint and has negative eigenvalues, so the two notions must
be kept apart.

One-step positivity already fails in the neutral sector: the antisymmetric
plane-qubit direction has multiplier -1/6 for every rule and every C, including
C = 0 where the charged block vanishes. That failure is unconditional and is
checked in `neutral.py`. It is not caused by the charged signs.

For the charged label, `positivity.py` tests a necessary condition for a
positive spectral representation

    m_k = sum_i w_i z_i^k,   w_i >= 0,   z_i >= 0.

Zero nodes are admitted; they contribute to m_0 only. The two-node identity and
its pair-sum form give, for every s >= 0,

    D_s = m_s m_{s+2} - m_{s+1}^2
        = sum_{i<j} w_i w_j (z_i z_j)^s (z_i - z_j)^2 >= 0.

For a continuous nonnegative measure with finite moments, the same inequality
follows by integrating half the pair expression over all ordered pairs.

Now take the trace of the k-th power on the six active directions in one
charged sign sector. For C > 0 its moments are m_k = 4(-t)^k + 2(2t)^k.
For C < 0 they gain a factor (-1)^k. In either case m_1 = 0 but m_2 = 12t²:
no positive measure on nonnegative nodes can do that, since a vanishing
first moment would concentrate it at zero. Substitution gives

    D_s = 72 (-2)^s t^(2s+2).

Every odd shift is negative, so no positive weights and nonnegative nodes
reproduce the charged moments. Zero nodes cannot repair this, because D_s for
s >= 1 does not see m_0. Two-step blocking squares the multipliers and makes all
of them nonnegative, so the blocked map passes the test. That erases the branch
sign; it is not evidence for a mass.

## Two sharper obstructions

Two follow-up checks inside the same split model sharpen the negative verdict:

- **Finer fractional steps break complete positivity ([neutral roots](roots.md)).**
  On the 4 by 4 neutral corner, the canonical spectral root
  S^(1/n) = b P + (a - b) H + (1 - a) D (with a = (4/9)^(1/n), b = (1/36)^(1/n))
  remains positive and trace-preserving on neutral density matrices for every
  n > 0, with sharp floor (m/4)(1 - a) I attained at the Bell singlet. Adding
  an inert two-level spectator qubit tests complete positivity instead: the
  joint witness is W = (1 - a - 2b)/8, which is +1/16 at n = 1, 0 at n = 2, and
  strictly negative for every n >= 3. Exact Choi matrices confirm complete
  positivity only at n = 1 and n = 2, so the two-step transfer cannot be
  embedded in a continuous-time completely positive semigroup.
- **Rotation-closed nonnegative subalgebras kill every charged mode ([graded algebra](algebra.md)).**
  Any unital *-subalgebra closed under products, rotations, charge grading and
  T, on which T has nonnegative spectrum, can contain no charged element with a
  nonzero multiplier for either sign of C != 0. Cubic products couple the
  spin-3/2 quartet Q and spin-1/2 doublet D (<Q1 Q1* Q1, D1> = -1 and
  <D1 D1* D1, Q1> = -4), so spectral projection exposes whichever eigenvalue is
  negative (-t for C > 0, -2t for C < 0). Every surviving charged element lies
  in ker T, and the level-coupled block A0 = End(C³) ⊗ I₂ realizes the bound
  with restricted spectrum 1 twice and 0 seven times.

## Reproduction

Python 3.13, standard library only, exact fractions throughout. From this
directory:

```sh
sha256sum -c SHA256SUMS
python3 -I -B neutral.py
python3 -I -B positivity.py
python3 -I -B roots.py
python3 -I -B algebra.py
```

`neutral.py` checks the full 20-direction neutral eigenbasis and its rank, the
unconditional -1/6, the blocked spectrum, and the slowest-mode bound
2t < (2/3)^2. `positivity.py` checks the two-node identity, the pair-sum form,
the closed form D_s = 72(-2)^s t^(2s+2) at shifts 0 through 11, the magnitude
control, the blocked moments and the C = 0 charged block. `roots.py` checks the
canonical neutral root decomposition, the sharp 4 by 4 state-positivity floor,
the two-level spectator witness and the exact Choi matrices at n = 1 and n = 2.
`algebra.py` checks the su(2) multiplets Q1, D1 and D2, the cubic overlaps and
doublet cubic form, and the restricted transfer on A0. The log statements are
analytic arguments supported by exact rational inequalities, not formal proofs.
The pi bounds are 333/106 < pi < 355/113.

## Files, credit and licenses

`README.md` (this note), `neutral.py`, `positivity.py`, `roots.md`, `roots.py`,
`algebra.md`, `algebra.py`, `SHA256SUMS`.
Chain Theory is the work of A. D. Wissner-Gross; this audit is independent and
unaffiliated. See [the repository credits](../../CREDITS.md) for source versions,
scope and attribution. Original software is Apache-2.0; original prose is
CC BY 4.0.
