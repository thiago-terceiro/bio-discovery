# Licence Proposal (For Owner Review)

> **Status:** PROPOSAL ONLY — No binding `LICENSE` file has been committed yet.
> The project owner must approve the licensing model before a `LICENSE` file is added to the repository root.

---

## 1. Recommended Licensing Model

Because BioDiscovery combines reusable scientific software with extensive methodology documentation and research reports, a **dual software + documentation** model is recommended:

1. **Source Code:** **Apache License 2.0 (`Apache-2.0`)**
2. **Documentation & Scientific Reports:** **Creative Commons Attribution 4.0 International (`CC-BY-4.0`)**

### Why Apache-2.0 + CC-BY-4.0?

- **Permissive & collaborative:** Allows academic labs, clinicians, open-source contributors, and biotech researchers to use, modify, and build upon BioDiscovery with minimal friction.
- **Explicit patent grant:** Unlike MIT, Apache-2.0 includes an express patent grant and retaliation clause, which provides stronger legal clarity for open biomedical and computational tooling.
- **Attribution & `NOTICE` support:** Preserves clear attribution and allows tracking third-party scientific notices cleanly.
- **CC-BY-4.0 for docs/reports:** Standard open-science license ensuring methodology notes and research reports can be cited and reused with attribution.

---

## 2. Option Comparison (Code Licenses)

| License | Type | Pros | Cons | Open-Science Fit |
| :--- | :--- | :--- | :--- | :--- |
| **Apache-2.0 (Recommended)** | Permissive + Patent Grant | Express patent grant; `NOTICE` file for attribution; widely accepted in academic & industry bioinformatics | Slightly longer license text than MIT | Strong |
| **MIT** | Permissive | Very short, simple, universally recognized | No explicit patent grant; weaker attribution tracking for multi-source tools | Good |
| **GPL-3.0 / AGPL-3.0** | Strong Copyleft | Requires derivative works (and network services for AGPL) to remain open source | Can block integration with permissively licensed pipelines or academic/industry collaborations | Situational |

---

## 3. Third-Party Data & Resource Licensing Reminder

Open-sourcing BioDiscovery's code does **not** grant redistribution rights over external biomedical datasets or knowledge bases. Before redistributing any data or derived exports (especially in `BIO-039`), each external resource's terms must be verified and respected:

- **NCBI GEO** (dataset-specific submitter terms and public availability)
- **Open Targets Platform**
- **Reactome**
- **ChEMBL**
- **LINCS**
- **ClinicalTrials.gov**
- **AlphaFold DB / RCSB PDB / STRING** (Priority P2)

Restricted or controlled-access datasets must never be committed or redistributed.

---

## 4. Owner Decision Checklist

- [ ] Approve **Apache-2.0** for code (or select MIT / GPL-3.0 / AGPL-3.0).
- [ ] Approve **CC-BY-4.0** for documentation and scientific reports.
- [ ] Authorize adding `LICENSE` (and `NOTICE` / `LICENSE-DOCS` if dual-licensed) in a follow-up commit.
