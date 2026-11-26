# Development Conventions

This document defines the engineering, Git, scientific documentation, and quality conventions for **BioDiscovery**.

---

## 1. Execution Governance

- **Sequential single-ticket execution:** Implement one ticket at a time in roadmap order. Do not implement future tickets without completing and reviewing their dependencies.
- **Weekly capacity (~5 hours/week):** Keep tasks small, focused, and independently reviewable. Never trade away scientific validation to move faster.
- **Scope control:** If an implementation uncovers additional work, document it and propose a new or split ticket rather than silently expanding scope.
- **Failure handling:** If a scientific assumption fails, stop the affected work, document the evidence, and propose an alternative—never manipulate parameters or data to force an expected result.

---

## 2. Git Discipline

- **Branches:**
  - `main`: Clean integration branch.
  - Feature branches: `feat/bio-XXX-short-description` (or `docs/bio-XXX-...`, `fix/bio-XXX-...`).
- **Commits:** Small, scoped commits referencing the ticket ID (e.g., `chore(bio-001): initialize BioDiscovery repository and project foundations`).
- **Pre-commit checks:**
  - Review `git status` and `git diff --cached` before every commit.
  - Never commit `.env`, credentials, API keys, or private keys.
  - Never commit raw/large scientific datasets (`data/raw/*`, `*.h5ad`, `*.parquet`, `*.fastq*`, `*.soft.gz`, etc.).
  - Avoid unrelated formatting changes in untouched files.

---

## 3. Ticket Completion Reporting

After implementing any ticket, report:

1. What was implemented
2. Why it was implemented
3. Files changed
4. Tests / verification checks executed
5. Test / verification results
6. Scientific validation performed
7. Limitations
8. Remaining risks
9. Whether acceptance criteria were met
10. Recommended next ticket

---

## 4. Proposed Technology & Tooling Standards (Pending `BIO-005` Review)

The Master Project Plan sets the baseline stack direction, while specific tooling (`uv`, Ruff, `pnpm`, Biome), accessibility conformance target, localisation scope, and frontend testing tools (Playwright, Storybook, Vitest) are **proposed defaults to be confirmed in `BIO-005` / Phase 6**.

### Backend (Python)

- **Proposed package management:** `uv` with `pyproject.toml` (pending `BIO-005`).
- **Proposed linting & formatting:** Ruff (pending `BIO-005`).
- **Proposed typing:** Strict type annotations for function signatures, schemas, and domain boundaries.
- **Testing (confirmed baseline):** `pytest`. Scientific computation modules must be runnable and testable independently of HTTP endpoints and the frontend.
- **Statistics & Bioinformatics (confirmed baseline):** Prefer established, peer-reviewed libraries (Statsmodels, SciPy, Biopython, Scanpy/AnnData, GSEApy, R/DESeq2) over ad-hoc implementations.

### Frontend (TypeScript & React, Phase 6+)

- **Proposed package management:** `pnpm` (pending `BIO-005` / Phase 6).
  - *Windows PowerShell note:* On systems where PowerShell script execution policy blocks `pnpm.ps1`, check whether `pnpm.cmd` works in your environment (present locally, not yet verified for installs in Phase 0).
- **Language (baseline):** TypeScript (proposed strict `.ts` / `.tsx` only—no plain `.js`/`.jsx` application code).
- **Proposed linter & formatter:** Biome (`@biomejs/biome`, pending `BIO-005` / Phase 6).
- **Proposed accessibility target (pending confirmation):** WCAG 2.1/2.2 Level AAA (`>= 7.0:1` normal text contrast, `44x44px` minimum interactive targets, WCAG 2.5.3 Label in Name, full keyboard operability, 0 automated Axe violations).
- **Proposed localisation scope (pending confirmation):** `en`, `pt-BR`, and `es` without hardcoded UI strings.
- **Proposed testing tools (pending confirmation):** Playwright + `@axe-core/playwright`, Storybook + `@storybook/addon-a11y`, and Vitest.

---

## 5. Scientific & Learning Documentation Rules

### Six-Point Method Documentation

Every major scientific implementation must explain:

1. What the method does
2. Why it is appropriate for the data and question
3. Its underlying assumptions
4. Its limitations
5. How outputs should be interpreted
6. How it is validated

### Separate Journals

Maintain three distinct journals under `docs/`:

- **Engineering Decision Journal:** `docs/engineering-decisions/engineering-decision-journal.md` — architecture, tooling, and engineering trade-offs.
- **Scientific Research Journal:** `docs/journals/scientific-research-journal.md` — hypotheses, dataset evaluations, observations, findings, and contradictory evidence.
- **Learning Journal:** `docs/journals/learning-journal.md` — biomedical and ML concepts, worked explanations, and pitfalls.
