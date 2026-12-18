# Continuous-time Lindblad: exact SU(2)-covariant classification and the mass split

**Continuous-time GKSL dynamics clears both discrete propagation obstructions:
every generator is completely positive for all t >= 0, and four of the 14
irreducible SU(2)-covariant jump rays give a slower charged decay than neutral
decay (gamma_ch / gamma_neu = 1/2 or 3/8, i.e. M_W < M_Z under the decay-rate
reading). Across the full multi-multiplet cone, however, the ratio is not rigid:
it sweeps every positive rational in (0, infinity).**

Every number below is verified in exact rational arithmetic (`fractions.Fraction`,
no floats) in `lindblad.py`. No measured mass input enters and no parameter is
fitted.

## Postulates

Let H = (C^2_plane (+) C_level) (x) C^2_qubit (dimension 6), with SU(2) action
U(g) = (g (+) 1) (x) g and block charge grading G = diag(1, 1, 1, 1, -1, -1).
H decomposes into three irreducible SU(2) summands: V_0 (spin 0, dim 1,
charge +1), V_1 (spin 1, dim 3, charge +1) and V_h (spin 1/2, dim 2,
charge -1). Admitted generators are completely positive and trace-preserving
for all t >= 0 and commute with U(g) conjugation and G:

    L*(X) = i[H_0, X] + sum_k ( L_k^dag X L_k - (1/2){ L_k^dag L_k, X } ).

## Classification of all 14 covariant jump multiplets

Because Hom(V_s, V_t) is multiplicity-free for every pair (s, t) in {0, 1, h},
End(H) splits into exactly 14 irreducible SU(2)-covariant jump multiplets:

- **8 neutral** (operator dim 20): V_0<-V_0 (J=0), V_0<-V_1 (J=1),
  V_1<-V_0 (J=1), V_1<-V_1 (J=0, 1, 2), V_h<-V_h (J=0, 1).
- **6 charged** (operator dim 16): V_0<-V_h (J=1/2), V_1<-V_h (J=1/2, 3/2),
  V_h<-V_0 (J=1/2), V_h<-V_1 (J=1/2, 3/2).

Each multiplet of spin J mapping V_s -> V_t obeys the exact frame identities

    sum_m L_m^dag L_m = ((2J + 1) / dim V_s) P_s,
    sum_m L_m L_m^dag = ((2J + 1) / dim V_t) P_t.

## Exact spectra on all 14 single-multiplet rays

Across a charge step the recoil term L_m^dag X L_m vanishes identically on
inter-sector coherences, so charged coherences see only the anticommutator
-(1/2){A, X} while neutral populations see both terms (the T_2 = 2 T_1
amplitude-damping mechanism lifted to SU(2)). Checking all 14 single-multiplet
generators with zero free weights gives the exhaustive table of slowest nonzero
decay rates:

| Multiplet (target <- source) | J | Kind | gamma_neu | gamma_ch | gamma_ch / gamma_neu |
|---|---:|---|---:|---:|---:|
| V_h <- V_h | 1 | NEU | 2 | 3/4 | 3/8 |
| V_0 <- V_h | 1/2 | CH | 1 | 1/2 | 1/2 |
| V_1 <- V_h | 1/2 | CH | 1 | 1/2 | 1/2 |
| V_1 <- V_h | 3/2 | CH | 2 | 1 | 1/2 |
| V_0 <- V_0 | 0 | NEU | 1/2 | 1/2 | 1 |
| V_0 <- V_1 | 1 | NEU | 1/2 | 1/2 | 1 |
| V_1 <- V_0 | 1 | NEU | 3/2 | 3/2 | 1 |
| V_1 <- V_1 | 0 | NEU | 1/6 | 1/6 | 1 |
| V_1 <- V_1 | 1 | NEU | 1/2 | 1/2 | 1 |
| V_1 <- V_1 | 2 | NEU | 5/6 | 5/6 | 1 |
| V_h <- V_0 | 1/2 | CH | 1 | 1 | 1 |
| V_h <- V_1 | 1/2 | CH | 1/3 | 1/3 | 1 |
| V_h <- V_1 | 3/2 | CH | 2/3 | 2/3 | 1 |
| V_h <- V_h | 0 | NEU | none | 1/4 | undefined |

On every extreme ray with both sectors decaying, **gamma_ch <= gamma_neu holds
and the ratio is rigid in {3/8, 1/2, 1}**. Plane-to-level jumps leave a kernel
of conserved charged coherences (rate 0), so their slowest nonzero charged rate
ties the neutral one at 1.

## The general cone is not rigid

Adding two neutral singlets with a free positive weight t > 0,

    L*(t) = L*(V_0<-V_0, J=0) + t L*(V_h<-V_h, J=0),

gives exact neutral spectrum {0, -1/2} and charged spectrum {-t/4, -(1/2 + t/4)}.
Its slowest nonzero ratio is gamma_ch / gamma_neu = t/2. Setting t = 1/100 gives
1/200, and setting t = 8 gives **4 > 1**. Thus gamma_ch <= gamma_neu does **not**
extend to the full Lindblad cone, and the ratio sweeps every positive rational.

## Verdict

Switching to continuous time solves complete positivity and achieves M_W < M_Z
on four single-multiplet rays (exact ratios 3/8 and 1/2), but SU(2) covariance
alone does not lock the ratio once more than one jump multiplet is admitted.
Fixing a unique number would require an additional physical principle selecting
one generator or one weight ratio, plus a derivation connecting decay rates to
propagating particle masses.

Chain Theory is the work of A. D. Wissner-Gross; this audit is independent and
unaffiliated. See [the repository credits](../../CREDITS.md) for source
versions, scope and attribution. Original software is Apache-2.0; original
prose is CC BY 4.0.
