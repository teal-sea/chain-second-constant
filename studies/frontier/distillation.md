# Distillation of U(2) links: why coarse-graining drives x below 1/2 without fixing it

**Series-plus-parallel coarse-graining of U(2) links breaks the bare x = 1/2
balance in the right physical direction (g > g', so M_W < M_Z), because SU(2)
weakens faster than U(1). It does not predict a unique x: parallel fusion is
identically x-neutral, and iterated 4D Migdal-Kadanoff distillation runs x
smoothly from 1/2 all the way to 0 with no interior fixed point.**

No measured W/Z mass enters and no parameter is fitted. Exact rational
character algebra is kept separate from floating-point integration in
`distillation.py`.

## Postulates (U(2) character ring)

Write U(2) = (SU(2) x U(1)) / Z_2, with link element U = e^{i alpha} V, V in
SU(2) having eigenvalue phases +-theta, and det U = e^{2 i alpha}. A symmetric
class-function link weight expands in U(2) characters as

    w(U) = sum_{j,q} c_{j,q} chi_{j,q}(U),   chi_{j,q}(U) = chi_j(theta) e^{i q alpha},

with 2j + q even and d_j = 2j + 1. From the quadratic expansion of ln w at the
identity (theta = alpha = 0),

    ln w ~ ln w(1) - (1/2) a theta^2 - (1/2) b alpha^2,
    a = (4/3) S2 / W0,   b = S1 / W0,
    S2 = sum c d j(j+1),   S1 = sum c d q^2,   W0 = sum c d.

Because a gauge connection on a doublet has theta ~ g W / 2 and alpha ~ g' B / 2,
the stiffnesses satisfy a proportional to 1/g^2 and b proportional to 1/g'^2, so

    x := g'^2 / (g^2 + g'^2) = a / (a + b) = (4/3) S2 / ((4/3) S2 + S1).

Here x = 1/2 is g = g', and x < 1/2 is g > g' (giving M_W / M_Z = sqrt(1 - x)
> 1 / sqrt(2) once coupled to a symmetry-breaking doublet). The two
coarse-graining moves are:

- **Series decimation** (Haar convolution of k links): c_{j,q} -> c_{j,q}^k / d_j^{k-1}.
- **Parallel fusion** (pointwise b-th power): w(U) -> w(U)^b.

A 4D gauge Migdal-Kadanoff step (length rescaling L = 2) uses k = 4 and b = 4,
keeping the marginal Abelian stiffness fixed at weak coupling.

## Exact character-algebra results

1. **Bare Wilson line (and even its k = 2 convolution) gives x = 1/2 identically.**
   For w_0(U) = exp(beta Re tr U), Re tr U = 2 cos(alpha) cos(theta), so
   ln w_0 = 2 beta cos(alpha) cos(theta) and a = b = 2 beta for every beta > 0.
   Exact rational expansion of w_0 at beta = 1/2 to order beta^8 confirms
   x = 1/2 exactly (the O(beta^2) channels (j=1, q=0) and (j=0, q=+-2) enter
   with equal weight 1/2). Even the two-bond convolution (w_0 * w_0)(U) =
   int dV exp(beta Re tr((I + U) V)) depends only on the singular values
   2|cos((alpha +- theta)/2)| of I + U, which swap under alpha <-> theta, so
   k = 2 still keeps x = 1/2; only k >= 3 (or repeated k = 2) breaks the balance.
2. **Parallel fusion is identically x-neutral.** For any positive weight w,
   ln(w^b) = b ln w scales both curvatures a and b by the same factor b, leaving
   x = a / (a + b) invariant. Tested non-trivially on C_4 w_0 (where x ~ 0.4826
   != 1/2), b = 2, 3 leaves x unchanged to better than 10^-5.
3. **Series decimation has only trivial fixed points.** The map
   c_{j,q} -> c_{j,q}^k / d_j^{k-1} is fixed only when c_{j,q} = d_j (ordered
   delta, repelling with slope k > 1) or c_{j,q} = 0 (Haar disorder, attracting).
   On the symmetric diamond truncation |q| <= 2j at c_{j,q} = d_j, both
   stiffness sums equal (4/3) sum_j d_j^3 j(j+1), giving x = 1/2 (on a square
   truncation |q| <= 2 J_max, the ratio is truncation-dependent).

## 4D weak-coupling flow (numeric)

In `distillation.py`, starting from the bare Wilson weight at beta_0 = 4.0
(a = b = 8.0, x = 0.500000) under 4D Migdal-Kadanoff steps (k = 4, b = 4,
j <= 8, |q| <= 16):

- step 1: x = 0.4826  (a = 5.86, b = 6.28)
- step 2: x = 0.4362  (a = 4.67, b = 6.04)
- step 3: x = 0.3753  (a = 3.59, b = 5.98)
- step 4: x = 0.2978  (a = 2.49, b = 5.87)
- step 5: x = 0.1936  (a = 1.34, b = 5.58)
- step 6: x = 0.0503  (a = 0.26, b = 4.82)
- step 7: x = 0.0001  (a = 0.0003, b = 3.45)

Non-Abelian SU(2) loses stiffness roughly linearly at every step (asymptotic
freedom: the d_j^{1-k} factor suppresses j = 1 relative to j = 0), while Abelian
U(1) stays nearly constant until SU(2) confines. Consequently x flows downward
in the right direction (g > g', M_W < M_Z) and sweeps continuously through all
of (0, 1/2) on its way to x = 0 (and at strong coupling, e.g. beta_0 = 0.75,
both sectors collapse rapidly to Haar where x is undefined).

## Verdict

Distillation produces the right direction (x < 1/2) from a single-parameter UV
link without fitting, **but predicts no specific value of x**. Because parallel
fusion cannot move x and series decimation has no interior fixed point, any
target in (0, 1/2) can be crossed only by choosing when to stop running (the
starting stiffness beta_0 or UV-to-IR scale ratio).

Chain Theory is the work of A. D. Wissner-Gross; this audit is independent and
unaffiliated. See [the repository credits](../../CREDITS.md) for source
versions, scope and attribution. Original software is Apache-2.0; original
prose is CC BY 4.0.
