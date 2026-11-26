# BioDiscovery

**Open-source, AI-assisted biomedical research platform for investigating disease mechanisms, prioritising therapeutic targets, and evaluating drug-repurposing hypotheses.**

- **Status:** Phase 0 — Project Initialization (`BIO-001` complete on feature branch, awaiting review)
- **Initial Disease Focus:** Multiple Sclerosis (MS), particularly inflammatory processes and chronic active lesions
- **Development Cadence:** ~5 hours/week, sequential single-ticket execution (28–32 week target roadmap)

---

## Scientific Integrity & Scope Boundaries

BioDiscovery is built to produce reproducible computational research outputs—not unverified claims or chatbot summaries:

- **Hypotheses, not cures:** Computational predictions, target rankings, and perturbation-reversal scores are research hypotheses for human review. BioDiscovery never claims that any candidate compound treats or cures MS or any other disease.
- **Correlation vs. causation:** Gene-expression changes and network edges are observational associations unless supported by explicit experimental evidence.
- **Reproducibility & provenance:** Every computational run must record dataset identifiers, versions/retrieval dates, checksums where practical, metadata, parameters, software versions, and timestamps.
- **Current implementation status:** Only repository foundations (`BIO-001`) are in place. No scientific algorithms, dataset assessments, external API integrations, backend/frontend runtimes, or AI agents are implemented yet. Candidate datasets (`GSE138614`, `GSE279181`) have **not** yet been evaluated for suitability (scheduled for `BIO-003` and `BIO-004`).

---

## Repository Structure

```text
bio-discovery/
  backend/                    # Planned Python/FastAPI modular monolith (scaffolded after BIO-005)
    app/
      api/                    # HTTP endpoints
      core/                   # Configuration, logging, shared utilities
      datasets/               # External dataset ingestion and metadata
      analysis/               # Statistical and computational analysis
      pathways/               # Pathway enrichment and interpretation
      targets/                # Therapeutic target evidence and ranking
      compounds/              # Compound data and drug-repurposing analysis
      literature/             # Publication retrieval and evidence extraction
      reports/                # Reproducible scientific reports
      database/               # Persistence and migrations
      schemas/                # Shared API contracts
    tests/                    # Pytest unit and integration tests
  frontend/                   # Planned React/TypeScript/Vite application (Phase 6)
    src/
      app/
      components/
      features/               # diseases, datasets, expression, pathways, targets, compounds, reports
      services/
      hooks/
      types/
  docs/
    architecture/             # System & pipeline specifications (BIO-005)
    conventions/              # Development conventions & license proposal
    engineering-decisions/    # Engineering Decision Journal (EDJ)
    journals/                 # Scientific Research Journal & Learning Journal
    limitations/              # Documented scientific & methodological limitations
    project-management/       # Roadmap & live project status
    scientific-methodology/   # Research questions & statistical/ML methodology (BIO-002+)
  research/
    multiple-sclerosis/       # MS-specific datasets, questions, experiments, findings, reports
  data/                       # Local-only dataset storage (gitignored except README & .gitkeep)
    raw/
    interim/
    processed/
    external/
  .env.example                # Environment variable template (no secrets)
  .gitignore                  # Excludes secrets, large scientific datasets, and build artifacts
  llms.txt                    # Machine-readable repository guide for AI assistants
```

---

## Planned Technology Stack

The baseline stack reflects the Master Project Plan; specific developer tooling, linting, accessibility targets, localisation scope, and frontend testing defaults are **proposed** and remain **pending `BIO-005` review** (and Phase 6 confirmation for frontend):

| Layer | Baseline Stack & Proposed Defaults |
| :--- | :--- |
| **Backend** | **Baseline:** Python, FastAPI, Pydantic, SQLAlchemy, Pytest · **Proposed tooling (pending `BIO-005`):** `uv`, Ruff |
| **Scientific & Bioinformatics** | **Baseline:** NumPy, Pandas, SciPy, Statsmodels, Biopython, Scanpy, AnnData, GSEApy, R/DESeq2, RDKit, NetworkX |
| **ML (Baseline First)** | **Baseline:** Scikit-learn, classical statistics, clustering, similarity analysis (PyTorch only later if justified) |
| **Frontend** | **Baseline (Phase 6):** React, TypeScript, Vite, shadcn/ui, TanStack Query, Plotly · **Proposed defaults (pending `BIO-005` / Phase 6):** `pnpm`, Biome, custom WCAG AAA design system, Playwright + `@axe-core/playwright`, Storybook, Vitest |
| **Persistence & Infra** | **Baseline:** PostgreSQL, Parquet, HDF5, local filesystem/object storage, Docker & Docker Compose, GitHub Actions |

---

## Local Development Instructions

### Prerequisites (Local Baseline — Exact Minimums Pending `BIO-005`)

- **Git** (observed locally: `2.56`)
- **Python** (observed locally: `3.12`) and proposed package manager **`uv`** (pending `BIO-005`)
- **Node.js** (observed locally: `24`) and proposed package manager **`pnpm`** (planned for Phase 6 frontend work; pending `BIO-005`)
- *Windows PowerShell note:* If PowerShell execution policy blocks `pnpm.ps1`, `pnpm.cmd` may be used instead (present locally, not yet verified for package installs in Phase 0).

### Setup Steps (Phase 0)

1. Clone the repository and inspect the active branch:
   ```bash
   git status
   ```
2. Copy the environment template if preparing local configuration:
   ```bash
   cp .env.example .env
   ```
   *(On Windows PowerShell: `Copy-Item .env.example .env`)*
3. Verify `.gitignore` excludes `.env` and large data files before adding any local files:
   ```bash
   git check-ignore -v .env data/raw/example.fastq.gz
   ```

> **Note:** Backend Python packages (`pyproject.toml`) and frontend dependencies (`package.json`) will be initialized after the initial architecture and scientific pipeline specification (`BIO-005`) and Phase 6 UI tickets respectively.

---

## Governance & Roadmap

- **Project Status:** See [docs/project-management/project-status.md](docs/project-management/project-status.md)
- **Full Roadmap (BIO-001 to BIO-039):** See [docs/project-management/roadmap.md](docs/project-management/roadmap.md)
- **Development Conventions:** See [docs/conventions/development-conventions.md](docs/conventions/development-conventions.md)
- **Scientific Limitations:** See [docs/limitations/scientific-limitations.md](docs/limitations/scientific-limitations.md)
- **Journals:**
  - [Engineering Decision Journal](docs/engineering-decisions/engineering-decision-journal.md)
  - [Scientific Research Journal](docs/journals/scientific-research-journal.md)
  - [Learning Journal](docs/journals/learning-journal.md)

---

## Licence

**Pending owner review.** No binding `LICENSE` file has been committed yet. See [docs/conventions/licence-proposal.md](docs/conventions/licence-proposal.md) for the recommended Apache-2.0 (code) + CC-BY-4.0 (documentation) proposal and comparison.
