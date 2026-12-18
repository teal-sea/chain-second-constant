# Does the whole square follow?

At source revision a28db8998bce5bd5ef11195c05f13c86cd9dac5c, the fixed read gives an exact invariant count. We find **no unique selection of its square for on-shell mixing** in the examined rules. No measured input enters. References below are relative to compendium/tex, with W denoting parts/08-cell-4-2-weak.tex.

## Strongest inference

Choose the two central links by the end-product bound. In the complete 36-letter register put a projector on the labels with nonzero pair expectation. Its normalized trace gives 17/36 without discarding identity sectors. This gives the whole face a natural interpretation as a uniform probability of hitting support (compare the invariant trace in parts/03-quantum-mechanics.tex:178). If this fraction were a sine amplitude, its Born square would be 289/1296.

Two steps require justification. Restricting that projector to labels nonidentity at both ends, still dividing by 36, gives the equally matching-invariant 14/36. And even for the whole projector the trace already computes a probability. A square could describe two independent successes, but neither an amplitude nor a W/Z mass relation follows from that construction. W:408–421 lists both faces and refuses the count at the closed-read step. W:459–464 gives first powers 28, 6 and 12 for the word, one link and two links, with an additional irrational closure at the word. The count-square identification remains open there.

## Exact frame test

parts/01-framework.tex:208–214 transports conjugated qutrit coordinates 0,1 to the corresponding qubit coordinates and kills 2. Use the normalized sum of |00> and |11>. The standing monomial group has fourth-root phases (same file:508–514, parts/03-quantum-mechanics.tex:49). The broader unitary transport test in parts/03-quantum-mechanics.tex:173,204 concerns flatness and isometry. It supplies no instruction to rotate this ket alone against fixed W letters.

**Count theorem.** Keep the coordinate support and put U on the qubit. For each of the three Pauli axes B write z for the upper diagonal entry of U†BU. Replacing XZ by Y changes only a phase. For qutrit letters X^a Z^b with a=0, the expectation is z(1−ω^b)/2, ω a primitive cube root. For a=1,2 exactly one support transition survives per b, with magnitude √(1−z²)/2. Thus each axis contributes two labels if z is nonzero plus six if |z| differs from one. The three z's form a unit vector (the Bloch vector of U|0>). The qubit identity adds three whole labels and zero cut labels.

Consequently one, two or three nonzero components give respectively (17,14), (25,22) or (27,24). The fixed count is the minimum in this family, attained exactly at Pauli-axis alignment. Arbitrary relative phases and swaps preserve it. This covers independent monomials at both ends even if the two occupied qutrit indices move, since any distinct pair still has two opposite nonzero shifts and unequal clock phases for b=1,2. This proof includes complex phases. The program enumerates the real signed qubit subgroup.

**Countercheck.** The rotation with rows (3,−4)/5 and (4,3)/5 preserves both reduced states and Schmidt coefficients. Against fixed letters it changes X ⊗ Z from zero to −12/25 and gives (25,22). Even the four normalized sector weights stay fixed. This excludes a Schmidt-only derivation. It is an outside counterfactual for the specified pairing, not a failure of its matching invariance. Conjugating the operators along with the ket cancels U†U for every amplitude. whole_test.py:55–71 checks all 36 simultaneously and verifies the inverse operator-only change. Lines 23–52 use rational coordinates in 1,ω and sector weights |expectation|²/6.

## Independent on-shell test

The target definition requires M_W²/M_Z² = 1 − 289/1296 = **1007/1296**. W:183–193 calls the tree-level bridge a correspondence by name. Test both direct mass and squared-mass interpretations of offices.

* The library offices coincide including closure, giving ratio one either way.
* The conditional orthogonal two-line construction gives 1/2 as a candidate cosine squared, or 1/4 if its office ratio were a mass ratio. W:437–455 also shows dependence on weighting and summation. instruments.tex:1122–1123 distinguishes the dressing ratio; lines 1132–1139 give the calculation and report no equality across the grid.
* For the closed reads in W:191, W lies in Q(√2) while Z has a nonzero √3 coordinate. Write Z = A + B√3 with A,B in Q(√2). Both are nonzero from the positive first-power square and closure terms and the displayed (3,4) contribution. Then Z² has coefficient 2AB ≠ 0 over that field. Neither ratio can give the required rational. The script checks the displayed radical obstruction for the direct ratio, with the squared case proved here.

These checks concern the cited decompositions and the normalized Weyl support read. They neither identify offices with physical pole masses nor exclude an additional dynamical law. Run `python3 -I -B whole_test.py` with assertions enabled.
