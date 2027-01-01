# Scientific Limitations

**Status:** Phase 0 Baseline (`BIO-001`)

This document tracks known scientific, statistical, and data limitations throughout BioDiscovery's lifecycle.

---

## 1. Current Phase Limitations (`BIO-001`)

- **No analyses implemented or executed:** No transcriptomic, pathway, network, target-prioritisation, or drug-repurposing calculations exist yet.
- **Unverified candidate datasets:** Neither `GSE138614` (primary candidate) nor `GSE279181` (secondary candidate) has been assessed yet. Their sample sizes, metadata completeness, tissue classifications, assay types, and suitability remain unverified until `BIO-003` and `BIO-004`.

---

## 2. Foundational Methodological Boundaries

1. **No clinical or therapeutic claims:** Computational outputs—including differential expression, target rankings, and perturbation signature reversal—generate **research hypotheses only**. They do not establish safety, efficacy, or clinical utility in humans.
2. **Correlation vs. causation:** Transcriptomic differences and protein/gene interaction edges represent statistical or curated associations, not proof of causal disease mechanisms.
3. **Gene expression vs. biological activity:** mRNA abundance does not linearly reflect protein abundance, post-translational modifications, cellular localization, or functional pathway flux.
4. **Dataset and assay heterogeneity:** Bulk tissue RNA-seq mixes cell-type proportions with cell-intrinsic expression changes, whereas single-nucleus and spatial datasets have distinct capture biases and statistical dependence structures (multiple nuclei/spots per donor are not independent biological subjects).
5. **Confounding risks:** Post-mortem brain tissue studies are vulnerable to confounding by donor age, sex, post-mortem interval (PMI), tissue region, lesion stage, prior immunomodulatory treatments, RNA quality, and batch effects.
6. **Perturbation signature reversal limits:** Drug-repurposing reversal scores (e.g., LINCS cell-line perturbations) are measured in specific immortalized or non-CNS cell types at specific doses/times and do not guarantee blood-brain barrier penetration, CNS target engagement, or disease modification.
