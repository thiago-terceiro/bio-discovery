# BioDiscovery Implementation Roadmap

**Master Plan Version:** 1.0  
**Target Duration:** ~28–32 weeks (planning target, not guaranteed dates)  
**Weekly Capacity:** ~5 hours/week  
**Rule:** Execute tickets sequentially; review each ticket before starting its dependents.

---

## Phase 0 — Project Foundation (Weeks 1–2)

| ID | Title | Estimate | Dependencies | Status |
| :--- | :--- | :--- | :--- | :--- |
| `BIO-001` | Repository and project foundations | 2h | None | Implemented (pending review) |
| `BIO-002` | Scientific scope and initial MS research question | 2h | `BIO-001` | Pending |
| `BIO-003` | Primary dataset assessment (`GSE138614`) | 2h | `BIO-002` | Pending |
| `BIO-004` | Secondary dataset assessment (`GSE279181`) | 2h | `BIO-003` | Pending |
| `BIO-005` | Initial architecture and scientific pipeline specification | 2h | `BIO-001`..`BIO-004` | Pending |

**Exit Gate:** Project structure exists; scientific scope documented; dataset suitability assessed; initial architecture agreed; scientific limitations documented.

---

## Phase 1 — Biomedical Data Analysis (Weeks 3–7)

| ID | Title | Dependencies | Status |
| :--- | :--- | :--- | :--- |
| `BIO-006` | Dataset retrieval and provenance | `BIO-003` | Pending |
| `BIO-007` | Sample metadata validation | `BIO-006` | Pending |
| `BIO-008` | Data quality control | `BIO-007` | Pending |
| `BIO-009` | Expression data processing | `BIO-008` | Pending |
| `BIO-010` | Differential expression analysis | `BIO-009` | Pending |
| `BIO-011` | Statistical results and visualisation | `BIO-010` | Pending |

**Exit Gate:** Reproducible data retrieval; validated sample metadata; documented QC; appropriate statistical analysis; reproducible results.

---

## Phase 2 — Disease Mechanism Exploration (Weeks 8–11)

| ID | Title | Dependencies | Status |
| :--- | :--- | :--- | :--- |
| `BIO-012` | Gene annotation and identifier mapping | Phase 1 | Pending |
| `BIO-013` | Gene Ontology enrichment | `BIO-012` | Pending |
| `BIO-014` | Reactome pathway integration | `BIO-012` | Pending |
| `BIO-015` | Biological network exploration | `BIO-013`, `BIO-014` | Pending |
| `BIO-016` | Disease mechanism research report | `BIO-015` | Pending |

**Exit Gate:** Correct gene mapping; reproducible pathway analysis; traceable relationships; clear separation between observation and interpretation.

---

## Phase 3 — Therapeutic Target Prioritisation (Weeks 12–16)

| ID | Title | Dependencies | Status |
| :--- | :--- | :--- | :--- |
| `BIO-017` | Open Targets integration | Phase 2 | Pending |
| `BIO-018` | Disease-target evidence integration | `BIO-017` | Pending |
| `BIO-019` | Target prioritisation methodology | `BIO-018` | Pending |
| `BIO-020` | Target ranking and evidence reports | `BIO-019` | Pending |

**Exit Gate:** Traceable target evidence; documented ranking methodology; distinguished evidence types; visible limitations and contradictory evidence.

---

## Phase 4 — Drug Repurposing (Weeks 17–22)

| ID | Title | Dependencies | Status |
| :--- | :--- | :--- | :--- |
| `BIO-021` | ChEMBL integration | Phase 3 | Pending |
| `BIO-022` | LINCS data access and suitability assessment | `BIO-021` | Pending |
| `BIO-023` | Disease-signature construction | `BIO-010`, `BIO-022` | Pending |
| `BIO-024` | Perturbation signature analysis | `BIO-023` | Pending |
| `BIO-025` | Drug repurposing candidate ranking | `BIO-021`, `BIO-024` | Pending |
| `BIO-026` | Drug investigation report | `BIO-025` | Pending |

**Exit Gate:** Traceable compound data; documented perturbation context; reproducible signature analysis; candidates clearly labelled as hypotheses.

---

## Phase 5 — Scientific Validation (Weeks 23–27)

| ID | Title | Dependencies | Status |
| :--- | :--- | :--- | :--- |
| `BIO-027` | Independent dataset validation | Phase 1–4 | Pending |
| `BIO-028` | Known-target and treatment evidence comparison | `BIO-020`, `BIO-025` | Pending |
| `BIO-029` | Sensitivity and error analysis | `BIO-027`, `BIO-028` | Pending |
| `BIO-030` | Scientific evaluation report | `BIO-029` | Pending |

**Exit Gate:** Documented validation methodology; independent evaluation where possible; explicit limitations; unsupported claims removed.

---

## Phase 6 — Application and Publication (Weeks 28–32)

| ID | Title | Dependencies | Status |
| :--- | :--- | :--- | :--- |
| `BIO-031` | Backend research API integration | Phase 5 | Pending |
| `BIO-032` | Disease and dataset explorer | `BIO-031` | Pending |
| `BIO-033` | Gene-expression dashboard | `BIO-031` | Pending |
| `BIO-034` | Pathway and network visualisation | `BIO-031` | Pending |
| `BIO-035` | Target discovery interface | `BIO-031` | Pending |
| `BIO-036` | Compound investigation interface | `BIO-031` | Pending |
| `BIO-037` | Scientific research reports | `BIO-031`..`BIO-036` | Pending |
| `BIO-038` | End-to-end testing and reproducibility | `BIO-037` | Pending |
| `BIO-039` | Documentation and open-source release | `BIO-038` | Pending |

**Exit Gate:** Application runs locally; workflows accessible; evidence traceable; reproducible results; complete documentation; safe public release.
