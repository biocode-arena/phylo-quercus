# Design card: quercus (phylo)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| fasttree | 0.610 | 0.810 |
| raxml-ng-fast | 0.622 | 0.619 |
| veryfasttree | 0.610 | 0.810 |
| iqtree-fast | 0.771 | 0.810 |
| veryfasttree-cuda | 0.610 | 0.810 |

fasttree, veryfasttree, iqtree-fast and veryfasttree-cuda explain the largest share of this tool's components alone (0.810).

## Outside the library

RUS is 0.048: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 3 unmapped items as explained gives RUS 0.048; counting them as unexplained gives 0.155.

The reference tools score 0.000 to 0.139 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: fasttree 0.000, raxml-ng-fast 0.083, veryfasttree 0.000, iqtree-fast 0.139, veryfasttree-cuda 0.000. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.048, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| topology_search | `topology_search/stochastic_search/iterated_perturbation_search/random_nni_perturbation` | published_in_field | IQ-TREE perturbs a tree of its candidate set by 0.5(n-3) random NNIs, hill-climbs, and stops after 100 unsuccessful perturbations; its predecessor IQPNNI removed a random fraction of taxa and reinserted them by important quartet puzzling. | src/quercus.cpp:978-978; src/quercus.cpp:982-982; src/quercus.cpp:984-984; src/quercus.cpp:1289-1289; src/quercus.cpp:1290-1290; src/quercus.cpp:1284-1284; src/quercus.cpp:1297-1297 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| parameter_optimisation | Gamma shape is fitted once by comparing likelihoods over a finite preset candidate grid before topology search. | The univariate family fits, but no listed method describes finite-grid maximization; it is neither Brent nor Newton-Raphson, so no family/method combination fits. This estimates a parameter of one model rather than selecting among models. |
| parameter_optimisation | DNA exchangeabilities are fitted coordinate by coordinate by testing multiplicative candidates and retaining the best value over a limited number of passes. | The univariate family fits, but no listed method describes discrete multiplicative coordinate search; the executed code is not Brent, Newton-Raphson, quasi-Newton, or expectation-maximisation, so no family/method combination fits. |
| parameter_optimisation | A branch-only sweep precedes gamma-shape fitting and DNA-rate fitting, after which topology search optimizes branch lengths while holding model parameters fixed. | The schedule family fits this parameter-block ordering, but its only method requires repeated alternation of branch and model blocks until a score-gain threshold is reached; that repeated schedule is absent, so no family/method combination fits. |

Slots in which the mapping found no component: model_selection, branch_support.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 321 anchors checked against the source.
- Mapper: gpt-6, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 01774f69d309.
- Reference library: phylo_sota_v1 (fasttree, raxml-ng-fast, veryfasttree, iqtree-fast, veryfasttree-cuda).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
