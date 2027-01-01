# Engineering Decision Journal

This journal records significant architectural, infrastructure, and engineering decisions and their rationale. Keep this separate from the Scientific Research Journal and Learning Journal.

---

## Entry Template

```markdown
## EDJ-XXX: <Title>
- **Date:** YYYY-MM-DD
- **Ticket:** BIO-XXX
- **Status:** Proposed | Accepted | Superseded
- **Context:** What problem or constraint prompted this decision?
- **Decision:** What was chosen?
- **Alternatives Considered:** What else was evaluated and why was it rejected/deferred?
- **Consequences:** Trade-offs, risks, and follow-up actions.
```

---

## EDJ-001: Repository Structure, Modular Monolith Layout, and Foundation Conventions

- **Date:** 2026-11-25
- **Ticket:** BIO-001
- **Status:** Proposed
- **Context:** BioDiscovery is an incremental (~5h/week) open-source biomedical research platform requiring clear separation of backend computation, frontend UI, documentation, MS research records, and local-only large datasets before scientific work begins.
- **Decision:**
  1. Initialize a single Git repository on `main` and perform ticket work on scoped feature branches (`feat/bio-XXX-...`).
  2. Establish the modular monolith directory skeleton (`backend/app/{api,core,datasets,analysis,pathways,targets,compounds,literature,reports,database,schemas}`, `backend/tests`, `frontend/src/...`, `docs/...`, `research/multiple-sclerosis/...`, `data/...`) using `.gitkeep` placeholders without prematurely creating `pyproject.toml`, `package.json`, or application code before `BIO-005`.
  3. Enforce strict `.gitignore` rules excluding `.env*`, credential files, `data/{raw,interim,processed,external}/*`, and common bioinformatics/binary formats (`*.fastq*`, `*.bam`, `*.h5ad`, `*.parquet`, `*.soft.gz`, etc.).
  4. Document standard modern toolchains (`uv` + Ruff + Pytest for Python; `pnpm` / `pnpm.cmd` + Biome + strict TypeScript for frontend) and include `llms.txt` for AI-assisted navigation.
  5. Defer committing a binding root `LICENSE` file until the owner reviews `docs/conventions/licence-proposal.md` (recommending Apache-2.0 for code and CC-BY-4.0 for docs/reports).
- **Alternatives Considered:**
  - *Immediate `pyproject.toml` / `package.json` scaffolding in BIO-001:* Rejected as premature before dataset assessment (`BIO-003`/`BIO-004`) and architecture lock (`BIO-005`), and out of scope for `BIO-001`.
  - *Microservice or monorepo workspace tooling:* Rejected per Section 2.4 / Section 5 to keep the initial platform simple and locally deployable.
  - *Committing a binding MIT or Apache-2.0 `LICENSE` without confirmation:* Rejected because BIO-001 specifies a license *proposal for review*.
- **Consequences:**
  - Clean, predictable structure ready for Phase 0 research and `BIO-005` architecture lock.
  - Owner must review and approve the license proposal before a binding `LICENSE` file is added.
