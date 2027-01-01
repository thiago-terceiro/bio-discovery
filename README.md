# BioDiscovery

**An open-source, AI-assisted computational biology and bioinformatics research platform for investigating disease mechanisms, prioritising therapeutic targets, and evaluating drug-repurposing hypotheses.**

- **Current Stage:** Active development — Phases 0–2 complete (`BIO-001`–`BIO-012`); Phase 2B independent external cohort assessment in progress (`BIO-013`–`BIO-015.1` complete; next `BIO-016`–`BIO-020`).
- **Live Web UI / Deployed App:** **Not yet available.** The interactive web UI and API layer are intentionally gated behind independent scientific validation (planned for **Phase 6 / est. Q3 2027**, starting with a lightweight read-only local results explorer in `BIO-021`).
- **Initial Disease Focus:** Multiple Sclerosis (MS), focusing on inflammatory processes, glial dysregulation, and chronic active white-matter lesions.
- **Development Cadence:** ~5 hours/week, sequential single-ticket execution (~28–32 week target roadmap; planning targets, not fixed deadlines).

---

## Project Timeline & Roadmap

| Phase | Tickets | Status | Target Window | Key Deliverables & Gates |
| :--- | :--- | :--- | :--- | :--- |
| **Phase 0 — Foundations & Methodology** | `BIO-001`–`BIO-006` | **Completed** | Dec 2026 | Repository architecture, MS research scope, primary dataset audits (`GSE138614`, `GSE279181`), statistical analysis plan, locked dual Python (`uv`) + R/Bioconductor (`renv`) reproducibility foundation. |
| **Phase 1–2 — Exploratory Bulk & Spatial Transcriptomics** | `BIO-007`–`BIO-012` | **Completed** | Dec 2026 | Controlled acquisition & SHA-256 provenance manifests, count-matrix reconciliation & QC governance audits, paired bulk DE (`GSE138614`), ranked MSigDB `fgseaMultilevel` pathway enrichment, spatial corroboration & chip/niche confounding audit (`GSE279181`), and integrated MS evidence synthesis. |
| **Phase 2B — Independent External Cohort Assessment & Sensitivity Audits** | `BIO-013`–`BIO-020` | **In Progress** | Est. Q1 2027 *(Weeks 10–16)* | Independent non-UKMSTB cohort discovery & QC governance (`GSE279972`, Netherlands Brain Bank), executable horizontal slice with 4 Phase 1 verification gates (`BIO-015.1`, `EXPLORATORY_FLAG` disclosing within-donor RQN/batch confounding), upcoming `MT-%`/`RQN`/`3M` & leave-one-donor-out sensitivities (`BIO-016`–`BIO-018`), 3-cohort synthesis (`BIO-019`), and pipeline hardening (`BIO-020`). Cell-type snRNA-seq attribution follows before advancing. |
| **Phase 3 — Therapeutic Target Prioritisation** | `BIO-017`–`BIO-020` *(Master Plan)* | **Planned — Gated** | Est. Q2 2027 *(Weeks 17–20)* | Open Targets & multi-source target evidence integration, documented ranking methodology, and visible contradictory evidence. Gated on external validation. |
| **Phase 4 — Drug Repurposing** | `BIO-021`–`BIO-026` *(Master Plan)* | **Planned — Gated** | Est. Q2 2027 *(Weeks 21–24)* | ChEMBL & LINCS perturbation-reversal hypothesis scoring (strictly computational hypotheses, never clinical claims). |
| **Phase 5 — Scientific Validation** | `BIO-027`–`BIO-030` *(Master Plan)* | **Planned — Gated** | Est. Q2–Q3 2027 *(Weeks 25–27)* | Benchmarking against known targets and treatments, sensitivity & error analysis, and final scientific evaluation report. |
| **Phase 6 — Interactive Web UI, Backend API & Public Release** | `BIO-021` *(local explorer)*; `BIO-031`–`BIO-039` *(Master Plan)* | **Planned — Gated** | Est. Q3 2027 *(Weeks 28–32)* | Lightweight read-only local results explorer first, followed by FastAPI backend (`backend/`), React/TypeScript/Vite frontend (`frontend/`), WCAG AAA accessibility & i18n (`en`, `pt-BR`, `es`), Playwright/Axe/Storybook verification, and deployed live preview. |

*Timeline dates are planning estimates at ~5 hours/week; scientific validation gates take strict precedence over schedule.*

---

## Scientific Integrity & Epistemic Boundaries

BioDiscovery is engineered to produce reproducible, auditable computational research outputs—not unverified claims or chatbot summaries:

- **Hypotheses, not cures:** Computational predictions, pathway enrichments, target rankings, and perturbation-reversal scores are research hypotheses for human review. BioDiscovery never claims that any candidate compound treats or cures MS or any other disease.
- **Correlation vs. causation:** Gene-expression changes and network edges are observational associations unless supported by explicit experimental evidence.
- **Donor-level inference:** Statistical modeling treats biological donors as the independent experimental units rather than repeated biopsies or single spots/nuclei.
- **Reproducibility & provenance:** Every computational run records dataset accessions, retrieval dates, SHA-256 checksums, metadata, filtering criteria, parameters, software lockfiles, and timestamps.
- **UKMSTB shared provenance disclosure:** Both `GSE138614` (`n = 7` paired progressive-MS donors, `48` primary tissue samples) and `GSE279181` (`N = 6` non-overlapping spatial MS donors, `28,601` WM spots) derive from the UK Multiple Sclerosis Tissue Bank (`UKMSTB`). Cross-modality spatial corroboration is descriptive—not independent external validation.
- **`BIO-015` (`GSE279972`) exploratory status:** The Netherlands Brain Bank (`NBB`, Project `1327`) horizontal slice provides UKMSTB-independent provenance (`109` HTSeq samples; `26` paired Focal+PLWM donors / `52` donor-state profiles pooling `87` source samples), but executed under **`EXPLORATORY_FLAG` / `AUTHORIZED_EXPLORATORY_ONLY`** due to detected within-donor RQN imbalance (`22/26` donors) and within-donor batch confounding (`2` donors across disjoint inferred batches). Its outputs must not be presented as confirmatory results or validated external replication.
- **Inactive governance proposals:** Both `BIO-008.2` (`gse138614-preprocessing-policy-proposal.v0.1.yaml`) and `BIO-014` governance YAML policies remain strictly **inactive** (`activated: false`) pending owner approval.

---

## Technical Stack & Architecture

BioDiscovery separates data engineering and statistical inference into two isolated, lockfile-pinned runtimes communicating through versioned **Apache Parquet**, **CSV**, and **JSON** manifests (no `rpy2`):

| Layer | Technology | Status & Role |
| :--- | :--- | :--- |
| **Data & Provenance Pipeline (Python)** | Python `3.12`, `uv`, `pandas`, `pyarrow`, `numpy`, `scipy`, `httpx`, `pydantic`, `matplotlib`, `anndata`, `scanpy`, `pytest`, `ruff` | **Active (`pyproject.toml`, `uv.lock`)** — Controlled acquisition, SHA-256 manifests, schema validation, reconciliation, QC governance audits, and orchestration |
| **Statistical Inference (R / Bioconductor)** | R `4.6.2` / Bioconductor `3.23`, `renv`, `edgeR` (`voomLmFit`), `limma`, `fgsea`, `sva`, `arrow`, `jsonlite`, `testthat` | **Active (`analysis/renv.lock`)** — Donor-paired bulk & pseudobulk differential expression, ranked MSigDB enrichment, and sensitivity diagnostics |
| **Interchange & Storage** | Apache Parquet, CSV, JSON provenance manifests, HDF5 / `.h5ad` | **Active** — Typed intermediate artifacts; large raw/interim/processed matrices stay local (gitignored) |
| **Application Layer & Web UI** | FastAPI (`backend/`), React + TypeScript + Vite (`frontend/`), `pnpm`, Biome, WCAG AAA custom design system, Playwright + `@axe-core/playwright`, Storybook, Vitest | **Planned (Phase 6 / est. Q3 2027)** — Scaffolding only; intentionally gated behind scientific validation |

---

## Repository Structure

```text
bio-discovery/
  src/biodiscovery/           # Core Python modules (acquisition, gse138614, gse279972, reconciliation, qc_governance*, bio009_de, bio010_enrichment, bio011_spatial, environment)
  scripts/                    # Runnable CLI scripts for environment checks, acquisition, reconciliation, QC audits, and BIO-009–BIO-015 execution
  tests/                      # Pytest unit and integration suites
  analysis/                   # Isolated renv R/Bioconductor project (R/, scripts/, tests/testthat/, renv.lock)
  data/                       # Local-only datasets (gitignored); small SHA-256 JSON provenance manifests are tracked
    raw/geo/GSE138614/        # Tracked acquisition-manifest.json
    raw/geo/GSE279181/        # Tracked acquisition-manifest.json
    raw/geo/GSE279972/        # Tracked acquisition-manifest.json
    external/genesets/msigdb/ # Tracked geneset-manifest.json (2026.2.Hs)
  docs/
    analysis/                 # SAP, frozen YAML specs, DE/enrichment/spatial reports, BIO-012 synthesis & BIO-015 horizontal slice report
    architecture/             # System architecture & data model / provenance specifications
    conventions/              # Development conventions & licence proposal
    datasets/                 # Dataset assessments, inventories, acquisition, reconciliation & QC governance reports
    engineering/              # Dual-runtime environment & reproducibility guide
    engineering-decisions/    # Engineering Decision Journal (EDJ)
    journals/                 # Scientific Research Journal & Learning Journal
    limitations/              # Documented scientific & methodological limitations
    project-management/       # Roadmap, project status & BIO-015 follow-up backlog
    scientific-methodology/   # Initial MS research question & methodology
  research/                   # MS-specific research artifacts
  backend/                    # Planned FastAPI modular monolith (Phase 6 scaffolding only)
  frontend/                   # Planned React/TypeScript/Vite web UI (Phase 6 scaffolding only)
  .env.example                # Environment variable template (no secrets)
  llms.txt                    # Machine-readable repository guide for AI assistants
  pyproject.toml / uv.lock    # Locked Python environment specification
```

---

## Local Setup & Verification

See [docs/engineering/environment-and-reproducibility.md](docs/engineering/environment-and-reproducibility.md) for the full Python (`uv`) and R/Bioconductor (`renv`) setup guide.

### Quick Start (Python Environment)

```bash
uv sync
uv run ruff check
uv run pytest
```

To run only the `BIO-015` horizontal slice test suite:

```bash
uv run pytest tests/test_bio015_gse279972_slice.py -q
```

> **Note:** Raw genomic datasets (`*.tar`, `*.gz`, `*.h5ad`, `*.parquet`, `*.gmt`) are strictly excluded from Git and stored locally under `data/`. Only compact SHA-256 JSON provenance manifests are tracked.

---

## Key Documents & Governance

- **Project Status:** [docs/project-management/project-status.md](docs/project-management/project-status.md)
- **Full Roadmap:** [docs/project-management/roadmap.md](docs/project-management/roadmap.md)
- **BIO-015 Follow-Up Backlog (`BIO-016`–`BIO-021`):** [docs/project-management/bio-015-followup-backlog.md](docs/project-management/bio-015-followup-backlog.md)
- **Integrated Evidence Synthesis (`BIO-012`):** [docs/analysis/bio-012-integrated-evidence-synthesis.md](docs/analysis/bio-012-integrated-evidence-synthesis.md)
- **GSE279972 Horizontal Slice Report (`BIO-015.1`):** [docs/analysis/bio-015-gse279972-horizontal-slice-report.md](docs/analysis/bio-015-gse279972-horizontal-slice-report.md)
- **Development Conventions:** [docs/conventions/development-conventions.md](docs/conventions/development-conventions.md)
- **Scientific Limitations:** [docs/limitations/scientific-limitations.md](docs/limitations/scientific-limitations.md)
- **Journals:**
  - [Engineering Decision Journal](docs/engineering-decisions/engineering-decision-journal.md)
  - [Scientific Research Journal](docs/journals/scientific-research-journal.md)
  - [Learning Journal](docs/journals/learning-journal.md)

---

## Licence

**Pending owner review.** No binding `LICENSE` file has been committed yet. See [docs/conventions/licence-proposal.md](docs/conventions/licence-proposal.md) for the recommended Apache-2.0 (code) + CC-BY-4.0 (documentation) proposal and comparison.
