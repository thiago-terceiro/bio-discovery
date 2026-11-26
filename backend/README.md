# BioDiscovery Backend

**Status:** Phase 0 directory skeleton (`BIO-001`). Python packages (`pyproject.toml`) and executable modules will be initialized after `BIO-005` (Initial architecture and scientific pipeline specification).

## Planned Architecture

The backend is designed as a single **modular monolith** in Python + FastAPI—no microservices, Kubernetes, or premature distributed queues.

### Module Responsibilities

| Module | Responsibility |
| :--- | :--- |
| `app/api/` | HTTP endpoints, request validation, execution status exposure |
| `app/core/` | Configuration, structured logging, provenance helpers, shared utilities |
| `app/datasets/` | External dataset retrieval (e.g., NCBI GEO), checksums, metadata validation |
| `app/analysis/` | Quality control, normalisation, statistical/differential expression workflows |
| `app/pathways/` | Gene Ontology & Reactome enrichment and pathway interpretation |
| `app/targets/` | Disease-target evidence integration and transparent prioritisation |
| `app/compounds/` | ChEMBL/LINCS compound data and signature-reversal analysis |
| `app/literature/` | Scientific publication retrieval and evidence extraction |
| `app/reports/` | Reproducible scientific research reports |
| `app/database/` | SQLAlchemy models, persistence, migrations (PostgreSQL) |
| `app/schemas/` | Shared Pydantic API and domain contracts |
| `tests/` | Pytest unit, statistical, and integration tests |

## Proposed Tooling & Engineering Standards (Pending `BIO-005`)

Python, FastAPI, Pydantic, SQLAlchemy, and Pytest reflect the Master Project Plan direction; specific tooling choices below (`uv`, Ruff, type-checker setup) are **proposed defaults pending `BIO-005` review**.

- **Proposed package manager:** `uv` with `pyproject.toml`
- **Proposed linting & formatting:** Ruff
- **Proposed typing:** Strict Python type annotations (`mypy` / `pyright` compatible)
- **Testing (confirmed baseline):** `pytest` (scientific workflows must be independently testable without the frontend)
- **Scientific computing (confirmed baseline):** NumPy, Pandas, SciPy, Statsmodels, Biopython, Scanpy, AnnData, GSEApy, NetworkX, RDKit, and R/DESeq2 where appropriate
