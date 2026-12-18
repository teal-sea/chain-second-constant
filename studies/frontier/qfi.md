# Quantum Fisher information of an entangled link does not fix x

Every number below is computed in exact rational arithmetic and asserted in
`qfi.py` (stdlib only, `fractions.Fraction`, no floats).

## Postulates (no masses, no fitting)

One end of the link carries one SM fermion family: 15 orthonormal states in a
basis diagonalizing T_3 and Y, with Y = 1/6 on the 6 quark-doublet states, 2/3
on 3 u_R, -1/3 on 3 d_R, -1/2 on the 2 lepton-doublet states, -1 on e_R, and
T_3 = +-1/2 on the 8 weak-doublet states, 0 on the 7 singlets. The link is
|Psi> = sum_i sqrt(p_i) |i>_A |i>_B with Schmidt weights p, and the gauge
twist acts on one end, G_A (x) I_B. For a pure state the SLD and Bures QFI
coincide: F = 4 Var_Psi(G_A (x) I_B) = 4 Var_p(g), g the diagonal entries of G.
Stiffness is set by information curvature, 1/g^2 proportional to I, hence
x = I_T / (I_T + I_Y).

## 1. Invariant states carry zero gauge QFI, so the link is mandatory

SLD QFI is F = 2 sum_ij (lam_i - lam_j)^2 / (lam_i + lam_j) |G_ij|^2. If
[rho, G] = 0 then G is block diagonal in the eigenbasis of rho, so G_ij is
nonzero only where lam_i = lam_j, where the weight vanishes. Therefore
F(rho, G) = 0. Checked exactly for three diagonal states, for a degenerate
two-level case with off-diagonal G, and for the family state I/15, where
I_T3 = I_Y = 0 and x is undefined (0/0). So a gauge-invariant state cannot
source stiffness for the symmetry it respects, and the reduced state of any
link has zero QFI. A nonzero metric needs a state that is not gauge invariant:
the twist must act on one end of a bipartite state.

## 2. Canonical maximally entangled values

For |Phi+> = d^(-1/2) sum_i |ii>, <G (x) I> = tr G/d and <G^2> = tr G^2/d, so
Var = tr(GG')/d - tr(G)tr(G')/d^2 (verified by an explicit Kronecker
construction at d = 2), and I = 4 Cov.

- d = 15, max entangled: I_T1 = I_T2 = I_T3 = 8/15 (isotropic), I_Y = 8/9,
  I_{T3,Y} = 0, so x = 3/8.
- d = 16 (plus nu_R with Y = 0): I_T = 1/2, I_Y = 5/6, again x = 3/8; a Y = 0
  singlet dilutes both variances by the same factor.
- Quark doublet alone (6 states, Y = (1/6) I on its support): I_Y = 0, x = 1.
  A generator proportional to the identity on the support is invisible to QFI,
  so a single multiplet yields no ratio at all.

The value 3/8 is one exact rational, not a derived prediction. It coincides
numerically with the classical SU(5) tree value, while nothing here embeds the
groups in a simple group.

## 3. Photon orthogonality bites, but still leaves x free

I_{T3,Y} is nonzero when up and down populations differ: 3 quark-up states at
1/12, 3 quark-down at 1/6, one lepton-up at 1/4 keeps isotropy
(I_T1 = I_T3 = 1) yet gives I_{T3,Y} = -1/3. So the condition is real: it
forces charge-symmetric Schmidt weights inside each doublet.

Under isotropy (mean T_3 = 0) and I_{T3,Y} = 0, block-uniform weights give
x = (W/4) / (W/4 + Var_p(Y)), with W the total doublet weight. A sweep of
denominators 12 produces 752 distinct exact values spanning 0 to 1, including
1/4, 1/3, 3/8, 1/2, 2/3, 3/4. Named cases: uniform over 15 gives 3/8, uniform
over the 8 doublets gives 3/4, lepton doublet alone gives 1 (Y constant on the
support), singlets alone give 0 (I_T = 0).

## 4. Normalization and noise

F(c G) = c^2 F(G). Rescaling Y to lam Y multiplies I_Y by lam^2 and leaves
isotropy, purity and I_{T3,Y} = 0 untouched, sending x to
I_T / (I_T + lam^2 I_Y): lam = 3/5, 1/2, 2, 3 give 5/8, 12/17, 3/23, 1/16 for
the same state. For real lam > 0 the map is a bijection onto (0, 1).

Isotropic (Werner-type) mixed links rho = (1-lam)|Phi+><Phi+| + lam I/d^2 give
F_T = q(lam) 4 Var with one common
q(lam) = (1-lam)^2 / ((1-lam) + 2 lam/d^2) for T and for Y, so x is unchanged
(4/5 in the two-qubit illustration at lam = 1/3, 1/2, 2/3). Depolarizing noise
moves both stiffnesses together and cannot move x. At lam = 1 both vanish and
x becomes undefined, consistent with Section 1.

## Verdict

x is not fixed. It sweeps the whole interval (0, 1) while SU(2) isotropy,
photon orthogonality, purity and the trace normalization fixed by the SU(2)
algebra all hold. Decisive obstruction: QFI is homogeneous of degree two in the
generator, so a product group with two independently normalizable factors
cannot have its relative stiffness fixed by any metric of this kind. The
surviving freedom is exactly the hypercharge normalization, plus a genuine
Schmidt-spectrum freedom.

Chain Theory is the work of A. D. Wissner-Gross; this audit is independent and
unaffiliated. See [the repository credits](../../CREDITS.md) for source
versions, scope and attribution. Original software is Apache-2.0; original
prose is CC BY 4.0.
