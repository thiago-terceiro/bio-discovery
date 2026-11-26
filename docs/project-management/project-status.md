# BioDiscovery Project Status

**Last Updated:** 2026-11-25  
**Current Phase:** Phase 0 — Project Foundation (Weeks 1–2)  
**Active / Completed Ticket:** `BIO-001` — Repository and project foundations (pending owner review)  
**Next Ticket:** `BIO-002` — Scientific scope and initial MS research question *(blocked on BIO-001 review & approval)*  
**Weekly Capacity Target:** ~5 hours/week

---

## Phase 0 Exit Gate Tracker

| Ticket | Title | Status | Deliverable |
| :--- | :--- | :--- | :--- |
| **BIO-001** | Repository and project foundations | Implemented on `feat/bio-001-project-foundations` (pending review) | Repo skeleton, `README.md`, `.gitignore`, `.env.example`, conventions, licence proposal, status, roadmap, journals |
| **BIO-002** | Scientific scope and initial MS research question | Not started (awaiting BIO-001 approval) | `docs/scientific-methodology/initial-ms-research-question.md` |
| **BIO-003** | Primary dataset assessment (`GSE138614`) | Not started | `research/multiple-sclerosis/datasets/GSE138614-assessment.md` |
| **BIO-004** | Secondary dataset assessment (`GSE279181`) | Not started | `research/multiple-sclerosis/datasets/GSE279181-assessment.md` |
| **BIO-005** | Initial architecture and scientific pipeline specification | Not started | `docs/architecture/initial-architecture.md` |

---

## Open Decisions & Current Risks

1. **Licence Approval (BIO-001):** Binding `LICENSE` file awaits owner review of `docs/conventions/licence-proposal.md` (proposed: Apache-2.0 + CC-BY-4.0).
2. **Dataset Suitability Unverified:** Neither `GSE138614` nor `GSE279181` has been inspected yet. Suitability, metadata completeness, sample counts, and confounders must be established in `BIO-003` and `BIO-004` before any pipeline coding.
3. **Environment Note:** On Windows PowerShell, `pnpm.ps1` is blocked by execution policy; `pnpm.cmd` is present locally, though package execution has not been verified in Phase 0.
4. **Tooling & Architecture Confirmation (`BIO-005`):** Proposed tooling defaults (`uv`, Ruff, `pnpm`, Biome, frontend testing/Storybook, accessibility conformance target, localisation scope) and `EDJ-001` remain `Proposed` pending review and `BIO-005` confirmation.
