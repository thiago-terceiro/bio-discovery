# BioDiscovery Project Status

**Last Updated:** 2026-12-21  
**Current Phase:** Phase 1–2 Complete (Exploratory Transcriptomic Synthesis); Preparing `BIO-013`  
**Active / Completed Ticket:** `BIO-012` — Integrated MS Transcriptomic Evidence Synthesis (+ focused documentation audit)  
**Next Ticket:** `BIO-013` — Independent non-UKMSTB MS white-matter cohort discovery & dataset assessment *(recommended; pending owner confirmation)*  
**Weekly Capacity Target:** ~5 hours/week

---

## Completed Milestones Summary (`BIO-001`–`BIO-012`)

- **Foundations, Scope & Architecture (`BIO-001`–`BIO-005.1`):** Established repository foundations, [initial MS research question](../scientific-methodology/initial-ms-research-question.md), primary dataset assessments for `GSE138614` and `GSE279181`, [analysis architecture](../architecture/biomedical-analysis-architecture.md), [data model & provenance spec](../architecture/data-model-and-provenance.md), and [statistical analysis plan](../analysis/statistical-analysis-plan.md).
- **Reproducible Scientific Environment (`BIO-006`):** Verified native Windows toolchain (`uv` Python `3.12.7`, `renv` R `4.6.2` / Bioconductor `3.23`, `edgeR::voomLmFit`, `limma`, `fgsea`, `sva`, `arrow`, `anndata`/`scanpy`, `pyarrow`, `ruff`, `pytest`, `testthat`). Pre-checkpoint verification passed cleanly: `ruff check` (`0` errors), `pytest` (`36 passed`), R `testthat` (`64 passed, 0 failed`).
- **Acquisition, Reconciliation & Governance (`BIO-007`–`BIO-008.2`):** Controlled `GSE138614` acquisition (`5/5` raw files hashed in [acquisition-manifest.json](../../data/raw/geo/GSE138614/acquisition-manifest.json)), count-matrix reconciliation, rRNA/sex-marker/near-duplicate QC audits, and `BIO-008.2` governance proposal (kept **inactive**: `activated: false`).
- **Exploratory Bulk & Spatial Analyses (`BIO-009`–`BIO-011.1`):**
  - `GSE138614` (`n = 7` paired progressive-MS donors, `48` primary tissue samples, `df = 6`): exploratory paired differential expression (`4,124` genes at `BH FDR < 0.05` across `29,054` tested genes) and ranked `fgseaMultilevel` MSigDB `2026.2.Hs` enrichment.
  - `GSE279181` (`N = 6` non-overlapping MS donors — `5` `MS-CA`, `1` `MS-CI`; `7` blocks, `10` slides, `28,601` WM spots; `18/18` raw `.h5ad` hashed in [acquisition-manifest.json](../../data/raw/geo/GSE279181/acquisition-manifest.json)): spatial corroboration plus `BIO-011.1` chip/niche confounding and multiplicity audit (`APPROVE WITH RESTRICTIONS`).
- **Verified Integrated Synthesis (`BIO-012` + doc audit):** In [bio-012-integrated-evidence-synthesis.md](../analysis/bio-012-integrated-evidence-synthesis.md):
  - **`LC_vs_PPWM`** is the strongest spatial corroboration across all `8` tested domains (`6/6` donor-consistent, `fgsea BH FDR <= 4.99e-13`, paired `BH27 <= 0.0259` across primary and single-area sensitivities).
  - **`P01`/`P02` `LR > LC` rim predominance is withdrawn** per `BIO-011.1`; both remain pan-lesional (`LR` and `LC` elevated vs `PPWM`).
  - **`P06`/`P07`** are unified as **one** overlapping myelin/ensheathment signal (`Jaccard = 0.6122`).
  - **`P09` mitochondrial respiration** shows strong `LC_vs_PPWM` depletion (`6/6`) versus weaker, inconsistent `LR_vs_PPWM` rim evidence (`4/6`, nominal `p = 0.0899`).
  - **Bulk-only themes** (pre-mRNA splicing `CL_004`, autophagy `CL_023`, `LINC01094`/`IGHGP`/`NIPAL3`) were not tested spatially.

---

## Open Decisions & Current Risks

1. **Licence Approval (`BIO-001`):** Binding `LICENSE` file remains pending owner review of [licence-proposal.md](../conventions/licence-proposal.md) (proposed: Apache-2.0 + CC-BY-4.0).
2. **`BIO-008.2` Preprocessing Policy Proposal Inactive:** `gse138614-preprocessing-policy-proposal.v0.1.yaml` remains strictly **inactive** (`activated: false`) pending owner approval.
3. **Zero Independent External Replication Cohort (`BIO-012` Priority Limitations 1–3):** Both `GSE138614` and `GSE279181` derive from the UK Multiple Sclerosis Tissue Bank (`UKMSTB`) with confirmed donor overlap (`MS549`, `PDCO40`, excluded from primary `N = 6`). Lack of an independent non-UKMSTB cohort **blocks Phase 3 (target prioritization) and Phase 4 (drug repurposing)**.
4. **Bulk & Visium Spot Cellular-Composition Ambiguity (`BIO-012` Priority Limitation 4):** Neither bulk homogenates nor ~55-um Visium spots distinguish cell-intrinsic transcriptional regulation from cell-type proportion shifts.
5. **Unresolved `GSE138614` Sequencing-Wave Hypothesis (`BIO-012` Priority Limitation 8):** Sample ordering (`Sample_1..63` vs `Sample_64..98`) exhibits depth/stage clustering without flow-cell metadata in the count matrices; `SRP224883` FASTQ headers remain uninspected.
6. **Branch Synchronization:** `feat/bio-002-ms-research-question` holds local ticket-scoped commits through `BIO-012` and has not yet been pushed or merged with `origin/main` (`03e6a94`).
