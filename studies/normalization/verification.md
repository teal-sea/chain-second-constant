# What was verified

Source pin: `a28db8998bce5bd5ef11195c05f13c86cd9dac5c`. The 16 numbered compendium TeX parts, `instruments.tex`, `alpha.tex` and `supplement.tex` in the inspection tree were checked byte for byte against their Git blobs. Specific passages were read for their hypotheses and conclusions, not every line in every file. The upstream program was not run. The [summary](README.md) lists the key primary sources. The line references in the four reports refer to this pin.

## Arithmetic

The four standalone scripts are unchanged from the separate working copies. All returned exit 0 with assertions enabled under CPython 3.13.5 in isolated mode. This is a replay on one interpreter, not evidence from different interpreter implementations. The referee used a separate calculation, including different non-unit inputs, not an external peer review.

| Check | What it tests | Changes rejected in separate in-memory runs |
|---|---|---|
| `transport_test.py` | Diagonal Gram matrices, corners, tensors, positivity, splits | Double the trace-product coefficient; remove the tensor factor of two. Lines 28, 29. |
| `dynamics_test.py` | Pole equations, inverse propagator, photon and probe contacts | Double the neutral kinetic entry; change the Z pole; change the probe contact. Lines 47, 50, 70. |
| `joint_test.py` | Matrix units, vacuum kernels, poles, full Gram and diagnostic inversion | Alter the vacuum scalar; alter the shared qubit; replace the neutral denominator by the square of the charged one; shift the inverted coefficient; perturb the cross term. Lines 71, 73, 50, 81, 58. |
| `referee_test.py` | Invariant under independent rescaling, cubic, neutral inverse in another basis, tensor trace, exact dressing quotient | Reverse a sign; rescale the wrong axis; include 1/4 at the upper endpoint; swap the charged vertex; substitute the near-block hypercharge; change one quotient coefficient. Lines 34, 35, 31, 68, 83, 88. |

Each of the 16 modified copies exited 1 with an assertion failure at the intended check. These tests are evidence that the specified mistakes are detectable. They do not prove the assumptions of a physical model.

## Scope

- The continuum of allowed values, the strict bound for named axes and the count of cubic roots follow from the written arguments. The programs supply finite controls, not proofs by sampling.
- The first model pair uses only a neutral **coordinate** identification of the vacuum null line. The stricter named-axis metric test adds a full shared-qubit representation and an orthogonal sum over ends. It is not a further restriction silently assumed of that pair.
- A single charge unit is not interchangeable with fixing every weak vertex. For the test with a Z pole alone the two roots related by $x\leftrightarrow1-x$ both lie in the joint interval only if $1/3<x<2/3$, and coincide at $1/2$.
- The beta, tau and muon entries are not imposed as a universal measured input. The W and Z labels do not by themselves identify a count with a pole. The test did not model loop corrections, perform a fit, or validate the fine-structure conjecture as a physical theory.
