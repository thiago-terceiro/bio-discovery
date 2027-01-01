# BioDiscovery Implementation Roadmap

**Master Plan Version:** 1.1 (Synced through `BIO-012`)  
**Last Synced:** 2026-12-21  
**Target Duration:** ~28–32 weeks (planning target, not guaranteed dates)  
**Weekly Capacity:** ~5 hours/week  
**Rule:** Execute tickets sequentially; review each ticket before starting its dependents.

---

## Executed Programme Ledger (`BIO-001` through `BIO-012`)

The executed programme adapted the original Master Plan Phases 0–2 sequence to reflect actual dataset discoveries (`GSE138614` count-matrix reconciliation and QC governance, `GSE279181` spatial corroboration, chip/niche confounding audit, and integrated evidence synthesis):

| ID | Title | Status | Key Deliverable(s) |
| :--- | :--- | :--- | :--- |
| `BIO-001` | Repository and project foundations | Completed | Repo skeleton, conventions, journals, [licence proposal](../conventions/licence-proposal.md) (binding `LICENSE` pending owner review) |
| `BIO-002` | Scientific scope and initial MS research question | Completed | [initial-ms-research-question.md](../scientific-methodology/initial-ms-research-question.md) |
| `BIO-003` + `BIO-003.1` | Primary dataset assessment & final audit (`GSE138614`) | Completed | [gse138614-assessment.md](../datasets/gse138614-assessment.md), [gse138614-sample-inventory.csv](../datasets/gse138614-sample-inventory.csv) |
| `BIO-004` | Secondary dataset assessment (`GSE279181`) | Completed | [gse279181-assessment.md](../datasets/gse279181-assessment.md), [gse279181-sample-inventory.csv](../datasets/gse279181-sample-inventory.csv) |
| `BIO-005` + `BIO-005.1` | Architecture, data model, SAP & adversarial audit | Completed | [biomedical-analysis-architecture.md](../architecture/biomedical-analysis-architecture.md), [data-model-and-provenance.md](../architecture/data-model-and-provenance.md), [statistical-analysis-plan.md](../analysis/statistical-analysis-plan.md) |
| `BIO-006` | Local scientific environment & reproducibility foundation | Completed | `pyproject.toml`, `uv.lock`, `analysis/renv.lock`, [environment-and-reproducibility.md](../engineering/environment-and-reproducibility.md) |
| `BIO-007` | Controlled acquisition & integrity assessment (`GSE138614`) | Completed | [gse138614-acquisition-report.md](../datasets/gse138614-acquisition-report.md), [acquisition-manifest.json](../../data/raw/geo/GSE138614/acquisition-manifest.json) |
| `BIO-008` + `BIO-008.1` | Count-matrix reconciliation & independent QC evidence audit | Completed | [gse138614-matrix-reconciliation-report.md](../datasets/gse138614-matrix-reconciliation-report.md), [gse138614-qc-governance-audit.md](../datasets/gse138614-qc-governance-audit.md) |
| `BIO-008.2` | Annotation audit, QC threshold robustness & final governance | Completed — Proposal Inactive | [gse138614-final-qc-governance-proposal.md](../datasets/gse138614-final-qc-governance-proposal.md) (YAML proposal remains `activated: false` pending owner approval) |
| `BIO-009` | Exploratory paired differential expression (`GSE138614`) | Completed | [bio-009-analysis-specification.yaml](../analysis/bio-009-analysis-specification.yaml), [gse138614-exploratory-de-analysis.md](../analysis/gse138614-exploratory-de-analysis.md) |
| `BIO-010` | Exploratory ranked pathway enrichment (`GSE138614`) | Completed | [bio-010-enrichment-specification.yaml](../analysis/bio-010-enrichment-specification.yaml), [gse138614-exploratory-pathway-enrichment.md](../analysis/gse138614-exploratory-pathway-enrichment.md), [geneset-manifest.json](../../data/external/genesets/msigdb/2026.2.Hs/geneset-manifest.json) |
| `BIO-011` + `BIO-011.1` | Spatial corroboration (`GSE279181`) & chip/niche confounding audit | Completed (`APPROVE WITH RESTRICTIONS`) | [bio-011-spatial-analysis-specification.yaml](../analysis/bio-011-spatial-analysis-specification.yaml), [gse279181-spatial-corroboration.md](../analysis/gse279181-spatial-corroboration.md), [bio-011.1-chip-niche-confounding-audit.md](../analysis/bio-011.1-chip-niche-confounding-audit.md), [acquisition-manifest.json](../../data/raw/geo/GSE279181/acquisition-manifest.json) |
| `BIO-012` + doc audit | Integrated MS transcriptomic evidence synthesis | Completed | [bio-012-integrated-evidence-synthesis.md](../analysis/bio-012-integrated-evidence-synthesis.md), [prioritized-limitations-and-next-steps.csv](../analysis/bio-012/prioritized-limitations-and-next-steps.csv) |

---

## Next Scientific Phase (`BIO-013+` — External Replication & Cell-Type Attribution)

Priorities defined in [prioritized-limitations-and-next-steps.csv](../analysis/bio-012/prioritized-limitations-and-next-steps.csv):

| Priority | Proposed Scope | Threat Addressed | Status |
| :--- | :--- | :--- | :--- |
| **Priority 1** (`BIO-013` recommended) | Acquire and formally assess an independent **non-UKMSTB** human MS white-matter cohort (`BIO-002` Module 6) | Zero external replication, shared UKMSTB provenance, small donor counts (`n = 7` bulk; `N = 6` spatial) | Pending owner confirmation |
| **Priority 2** | Cell-type-aware attribution using paired `GSE279180` snRNA-seq plus external non-UKMSTB snRNA-seq (accounting for microglial nuclear capture bias) | Bulk and 55-um Visium spot cellular-composition ambiguity | Not started |
| **Priority 3** | Resolve lesion-stage specificity (`AL`, `CA`, `CI/IL`, `RL`) on stage- and chip-balanced external cohorts | Bulk lesion-stage pooling and `MS-CI` chip confounding (`V10U24-086`) | Not started |
| **Priority 4** | Zero-download `SRP224883` FASTQ-header processing-wave audit (`Sample_1..63` vs `64..98`) and external check of bulk-only pre-mRNA splicing (`CL_004`) / `ncRNA` themes | Unverified processing-wave hypothesis and untested bulk-only pathways | Not started |

> **Scientific Gate:** **Phase 3 (Therapeutic Target Prioritisation) and Phase 4 (Drug Repurposing) remain blocked/deferred** until independent non-UKMSTB external replication (**Priority 1**) and cell-type attribution (**Priority 2**) are formally assessed.

---

## Master Plan v1.0 Reference — Deferred / Gated Phases

The original Master Plan tables below are retained verbatim for historical roadmap traceability. Phases 3–6 are **Deferred / Gated on `BIO-013+` External Validation**.

### Phase 3 — Therapeutic Target Prioritisation *(Deferred / Gated on `BIO-013+` External Validation)*

| ID | Title | Dependencies | Status |
| :--- | :--- | :--- | :--- |
| `BIO-017` | Open Targets integration | Phase 2 + `BIO-013+` gate | Deferred |
| `BIO-018` | Disease-target evidence integration | `BIO-017` | Deferred |
| `BIO-019` | Target prioritisation methodology | `BIO-018` | Deferred |
| `BIO-020` | Target ranking and evidence reports | `BIO-019` | Deferred |

**Exit Gate:** Traceable target evidence; documented ranking methodology; distinguished evidence types; visible limitations and contradictory evidence.

### Phase 4 — Drug Repurposing *(Deferred / Gated on `BIO-013+` External Validation)*

| ID | Title | Dependencies | Status |
| :--- | :--- | :--- | :--- |
| `BIO-021` | ChEMBL integration | Phase 3 | Deferred |
| `BIO-022` | LINCS data access and suitability assessment | `BIO-021` | Deferred |
| `BIO-023` | Disease-signature construction | `BIO-010`, `BIO-022` | Deferred |
| `BIO-024` | Perturbation signature analysis | `BIO-023` | Deferred |
| `BIO-025` | Drug repurposing candidate ranking | `BIO-021`, `BIO-024` | Deferred |
| `BIO-026` | Drug investigation report | `BIO-025` | Deferred |

**Exit Gate:** Traceable compound data; documented perturbation context; reproducible signature analysis; candidates clearly labelled as hypotheses.

### Phase 5 — Scientific Validation *(Deferred / Gated on `BIO-013+` External Validation)*

| ID | Title | Dependencies | Status |
| :--- | :--- | :--- | :--- |
| `BIO-027` | Independent dataset validation | Phase 1–4 (accelerated to `BIO-013+` Priority 1) | Deferred |
| `BIO-028` | Known-target and treatment evidence comparison | `BIO-020`, `BIO-025` | Deferred |
| `BIO-029` | Sensitivity and error analysis | `BIO-027`, `BIO-028` | Deferred |
| `BIO-030` | Scientific evaluation report | `BIO-029` | Deferred |

**Exit Gate:** Documented validation methodology; independent evaluation where possible; explicit limitations; unsupported claims removed.

### Phase 6 — Application and Publication *(Deferred / Gated on `BIO-013+` External Validation)*

| ID | Title | Dependencies | Status |
| :--- | :--- | :--- | :--- |
| `BIO-031` | Backend research API integration | Phase 5 | Deferred |
| `BIO-032` | Disease and dataset explorer | `BIO-031` | Deferred |
| `BIO-033` | Gene-expression dashboard | `BIO-031` | Deferred |
| `BIO-034` | Pathway and network visualisation | `BIO-031` | Deferred |
| `BIO-035` | Target discovery interface | `BIO-031` | Deferred |
| `BIO-036` | Compound investigation interface | `BIO-031` | Deferred |
| `BIO-037` | Scientific research reports | `BIO-031`..`BIO-036` | Deferred |
| `BIO-038` | End-to-end testing and reproducibility | `BIO-037` | Deferred |
| `BIO-039` | Documentation and open-source release | `BIO-038` | Deferred |

**Exit Gate:** Application runs locally; workflows accessible; evidence traceable; reproducible results; complete documentation; safe public release.
