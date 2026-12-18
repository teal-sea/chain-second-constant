# Credits and reuse

## Chain Theory

[A. D. Wissner-Gross](https://orcid.org/0000-0002-4818-7674) developed the construction examined here. We used the versions listed in his [citation file](https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/CITATION.bib):

- [A Parameter-Free Candidate for the Fine-Structure Constant from Entangled Qudits](https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/papers/alpha/alpha.pdf), preprint, version 1.0.0 (2026), and its [supplement](https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/papers/alpha/supplement.tex).
- [Chain Theory: Toward Fundamental Physics from Distilling Networks of Entangled Qudits](https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/pdf/compendium.pdf), compendium of preliminary findings, version 0.1.0 (2026), including the [weak interaction chapter](https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/compendium/tex/parts/08-cell-4-2-weak.tex).

Source: [physical-superintelligence/chain-theory at `a28db8998bce5bd5ef11195c05f13c86cd9dac5c`](https://github.com/physical-superintelligence/chain-theory/tree/a28db8998bce5bd5ef11195c05f13c86cd9dac5c). The [upstream license statement](https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/README.md#license) assigns [CC BY 4.0](https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/LICENSE-CC-BY-4.0) to the texts and [Apache-2.0](https://github.com/physical-superintelligence/chain-theory/blob/a28db8998bce5bd5ef11195c05f13c86cd9dac5c/LICENSE) to its software. We restate selected arguments, change notation and add independent calculations and counterexamples. We do not distribute the upstream papers, figures or code. This audit is unaffiliated with the original project and implies no endorsement.

## Reference values

P. J. Mohr, D. B. Newell, B. N. Taylor and E. Tiesinga, [CODATA recommended values of the fundamental physical constants: 2022](https://doi.org/10.1103/revmodphys.97.025002), *Reviews of Modern Physics* **97**, 025002 (2025). The [NIST table](https://physics.nist.gov/cuu/pdf/all.pdf#page=2) gives the on-shell quantity defined from the W and Z masses. It is a reference for the retrospective comparison, not a result of this notebook.

S. Navas et al. (Particle Data Group), *Review of Particle Physics*, *Physical Review D* **110**, 030001 (2024): the [electroweak review](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-standard-model.pdf) by J. Erler and A. Freitas and the [physical constants table](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-phys-constants.pdf). The [stopping-scale study](studies/scale/README.md) takes the MSbar couplings at the Z mass from them as measured inputs and comparison values.

## Related research

The [matter and reference-frame study](studies/ontologies/README.md) and [roadmap](studies/roadmap/ROADMAP.md) use the following literature. These are references, not collaborators or endorsements.

- Paul H. Frampton and Rabindra N. Mohapatra, [Partial Derivation of Transformation Properties of Quarks and Leptons](https://arxiv.org/abs/hep-ph/9312230).
- C. Q. Geng, [Anomaly, Charge Quantization and Family](https://arxiv.org/abs/hep-ph/0101329).
- John C. Baez and John Huerta, [The Algebra of Grand Unified Theories](https://arxiv.org/abs/0904.1556v2).
- James P. Edwards, [Unified theory in the worldline approach](https://arxiv.org/abs/1411.6540v3).
- Gonçalo Araújo-Regado, Philipp A. Höhn and Francesco Sartini, [Relational entanglement entropies and quantum reference frames in gauge theories](https://arxiv.org/abs/2506.23459).
- Jens Eisert, [Entanglement and tensor network states](https://arxiv.org/abs/1308.3318v2).
- Michal Malinský, Carolina Arbeláez Rodríguez and Helena Kolešová, [Witten’s loop in the flipped SU(5) unification](https://arxiv.org/abs/1310.0914).
- Jérémie Quevillon and Christopher Smith, [Variations on the SU(5) axion](https://arxiv.org/abs/2010.13683).

The [stopping-scale study](studies/scale/README.md) applies these standard results:

- H. Georgi, H. R. Quinn and S. Weinberg, [Hierarchy of Interactions in Unified Gauge Theories](https://doi.org/10.1103/PhysRevLett.33.451), *Physical Review Letters* **33**, 451 (1974).
- U. Amaldi, W. de Boer and H. Fürstenau, [Comparison of grand unified theories with electroweak and strong coupling constants measured at LEP](https://doi.org/10.1016/0370-2693(91)91641-8), *Physics Letters B* **260**, 447 (1991).
- M. E. Machacek and M. T. Vaughn, [Two-loop renormalization group equations in a general quantum field theory (I). Wave function renormalization](https://doi.org/10.1016/0550-3213(83)90610-7), *Nuclear Physics B* **222**, 83 (1983).

Source numbers are local to each study. Where provided, `sources.json` is a public index of identifiers and URLs, not a collection of quotations. Study checksums cover the public edition, with source references, internal review labels and research questions edited for publication.

## This notebook

Thomas Lince ([teal-sea](https://github.com/teal-sea)) directs the research and maintains the repository. AI agents drafted the notes, wrote the checks and challenged one another's calculations. References to review or a referee in the studies mean internal AI checks, not independent human peer review. The added models and any errors in this audit are not attributable to the source authors.

The **chain-second-constant contributors** license their original contributions by file type:

- Python software (`*.py`): [Apache License 2.0](LICENSE).
- Notes, documentation and original explanatory material, including text records and citation metadata: [Creative Commons Attribution 4.0 International](LICENSE-CC-BY-4.0).

These are separate grants, not a choice between licenses for the same file. License texts retain their own terms. References and third-party material remain subject to their own rights. Where reuse requires attribution, credit the contributors, link to [the notebook](https://github.com/teal-sea/chain-second-constant) and the relevant license, and indicate changes. Cite the original works separately for their claims. See [CITATION.cff](CITATION.cff).
