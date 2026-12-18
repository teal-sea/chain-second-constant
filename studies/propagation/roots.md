# Neutral roots: state positivity is not complete positivity

**On the neutral block the canonical fractional powers of the two-step transfer
are positive, trace-preserving maps with an exact lower bound. They are
completely positive only for n = 1 and n = 2. For n >= 3 an inert spectator
qubit detects the failure.** State positivity lives on the cone of the 4 by 4
corner. Complete positivity needs the doubled cone, and there a single Bell
pair gives a negative expectation.

Scope: the audited split model, neutral (charge-zero) block only. No measured
input enters. The construction and the two-step transfer are those of
[the propagation note](README.md).

## The neutral block and its spectral root

The neutral block is a direct sum M4 (+) M2. On M4, in the Pauli basis
sigma_p (x) sigma_q, the two-step transfer S = T^2 has eigenvalues

- 1 on the identity I,
- 4/9 on X0 = sigma_1 (x) sigma_1 + sigma_2 (x) sigma_2 + sigma_3 (x) sigma_3,
- 1/36 on the eight correlations,
- 0 on the six single-traceless directions.

On M2 it fixes the identity and kills the traceless part. The canonical
spectral root is the positive semidefinite one: it keeps the kernel at zero and
sets a = (4/9)^(1/n) on X0, b = (1/36)^(1/n) on the eight correlations, and
fixes the identity.

## The decomposition of the root on M4

Let Theta be the double spin-flip transpose, the involution that is +1 on the
identity and on the nine double-traceless directions and -1 on the six single-
traceless directions, and let P = (id + Theta)/2. Let H be the singlet and
triplet twirl, the orthogonal projection onto span{I, X0}. Let D be complete
depolarization, D(X) = (tr X / 4) I.

Claim. On M4,

    S^(1/n) = b P + (a - b) H + (1 - a) D.

Proof. Both sides are diagonal on the same four invariant subspaces. The three
maps act as: P is 1 on I, on X0 and on the eight correlations, and 0 on the
kernel; H is 1 on I and X0 and 0 elsewhere; D is 1 on I and 0 elsewhere. The
coefficients satisfy b + (a - b) + (1 - a) = 1. So the right side is 1 on I,
b + (a - b) = a on X0, b on the eight correlations, and 0 on the six kernel
directions. That is exactly the spectral root. QED.

## Trace preservation and state positivity

P, H and D are self-adjoint projections, so the right side is self-adjoint, and
the coefficients summing to one give Phi(I) = I. Hence tr Phi(X) = <I, Phi(X)>
= <Phi(I), X> = tr X for every X: the root is trace-preserving. The M2 summand
is complete depolarization, also trace-preserving.

Theta is a spin-flip conjugation of the transpose,
Theta(X) = (sigma_2 (x) sigma_2) X^T (sigma_2 (x) sigma_2), hence a positive
map, so P is positive; H and D are positive twirls. For every n > 0,
4/9 > 1/36 > 0 implies 1 > a > b > 0, so the weights b, a - b and 1 - a are
strictly positive. For any positive semidefinite 4 by 4 operator rho of trace
m, P(rho) >= 0 and H(rho) >= 0, while D(rho) = (m/4) I. Therefore

    Phi(rho) = b P(rho) + (a - b) H(rho) + (1 - a)(m/4) I
             >= (m/4)(1 - a) I,

which is positive semidefinite. The constant is least possible: the real Bell
singlet u = (|01> - |10>)/sqrt2 satisfies P(uu*) = H(uu*) = uu*, so
Phi(uu*) = a uu* + ((1 - a)/4) I attains the lower bound on the triplet
subspace. This bound concerns the 4 by 4 corner only; on M2 the root is
complete depolarization.

## State positivity is not complete positivity

Positivity on the state cone of M4 is a different cone from complete
positivity. Complete positivity asks whether id (x) Phi is positive on the
doubled space built from an inert spectator. That is the cone complete
positivity actually needs. The transpose inside P is positive but not
completely positive, so the question is not automatic, and the coefficient b,
which weights P, grows with n. State positivity on M4 does not see this,
because it never entangles a spectator.

## The two-level spectator witness

Take the real Bell singlet u = (|01> - |10>)/sqrt2, which the spin flip fixes,
and the triplet v = (|00> + |11>)/sqrt2. On a two-level spectator with basis
|0>, |1>, form the input and the test

    |in>  = (|0> u + |1> v)/sqrt2,
    |tst> = (|0> v - |1> u)/sqrt2.

The joint matrix element

    W = <tst| (id (x) Phi) (|in><in|) |tst>

equals (1 - a - 2b)/8. Expanding the two spectator blocks and substituting
Phi = b P + (a - b) H + (1 - a) D gives the value exactly; the accompanying
program confirms that the affine form in (a, b) has coefficients 1/8, -1/8 and
-1/4, that is W = 1/8 - a/8 - b/4.

Now insert the roots. At n = 1, W = (1 - 4/9 - 2/36)/8 = 1/16 > 0. At n = 2,
W = (1 - 2/3 - 2/6)/8 = 0. For n >= 3, a > 2/3 and b > 1/6, because raising to
the n gives (2/3)^n <= 8/27 < 4/9 and 6^n >= 216 > 36. Hence a + 2b > 1 and
W < 0 for every n >= 3. A negative W makes (id (x) Phi)(|in><in|) indefinite,
so id (x) Phi is not positive and Phi is not completely positive.

## Complete positivity at n = 1 and n = 2

For n = 1 and n = 2 both a and b are rational. The Choi matrix of Phi on M4,
computed exactly, is positive semidefinite, so by Choi's theorem Phi is
completely positive. The coefficients are (1/36, 5/12, 5/9) at n = 1 and
(1/6, 1/2, 1/3) at n = 2, all nonnegative and summing to one. The boundary is
n = 2: the witness vanishes and the Choi matrix is singular there. The M2
summand is complete depolarization, completely positive for every n, so the
full neutral root is completely positive exactly at n = 1 and n = 2.

## What is not claimed

Only the canonical spectral root (Hilbert-Schmidt self-adjoint with nonnegative
spectrum) is discussed. Because T^2 is self-adjoint with orthogonal eigenspaces,
this root is unique in that class; roots outside that class are not claimed to
be completely positive here. The statement concerns the neutral block of one
audited model. Because T^2 preserves the neutral and charged blocks as direct
summands, any block-preserving root inherits the M4 obstruction. It is not a
physical sector, and it selects no scale or rate.

## Reproduction

`roots.py` reproduces every step in rational arithmetic with the Python
standard library only: the eigenvalue form of S, the decomposition of S^(1/n)
on M4, the spectator witness and its sign, the Choi matrices at n = 1 and
n = 2, and the sharp 4 by 4 bound attained at the singlet. It uses no floating-
point values.

Chain Theory is the work of A. D. Wissner-Gross; this audit is independent and
unaffiliated. See [the repository credits](../../CREDITS.md) for source
versions, scope and attribution. Original software is Apache-2.0; original
prose is CC BY 4.0.
