# BIO-015 Follow-Up Vertical-Slice Backlog

- **Origin:** `BIO-015` — Executable Horizontal Slice (`GSE279972`)
- **Date:** `2026-12-21`
- **Prioritization Principle:** Ranked strictly by **scientific risk** and **user/decision value** uncovered during real `GSE279972` execution — no trivial documentation-polishing tickets.

---

## Prioritized Vertical Slices (`BIO-016`–`BIO-021`)

| Priority | Ticket | Title | Scientific Risk / User Value Grounded in `BIO-015` Real Data | Key Acceptance Criteria |
| :---: | :--- | :--- | :--- | :--- |
| **P0** | **`BIO-016`** | **Mitochondrial Burden (`MT-%`), `RQN` Confounding & `3M` Library-Floor Sensitivity** | `BIO-015` Phase 1 revealed **`MT-%` up to `63.86%`** (`GSM8584456` `ID-100`, `RQN 2.6`; `8` samples `> 25%` `MT-`), strong `RQN` correlation with **`PC1` (`r = -0.49, p = 1.35e-7`)** and **`PC2` (`r = -0.63, p = 9.59e-13`)**, and `3` borderline libraries between `2M` and `3M` (`GSM8584445` `2.008M`, `GSM8584459` `2.539M`, `GSM8584378` `2.749M`). | Add `MT <= 25%`, `MT-excluded`, `>= 3M` non-rRNA, and `RQN`-adjusted sensitivity arms; inspect which `1–2` donors disagree on `P01`–`P09` direction (`25/26` and `24/26` agreement); re-verify `BIO-012` concordance. |
| **P1** | **`BIO-017`** | **Inferred Batch (`105379-001` vs. `002`) & Per-Donor Block/Stage/LODO Audit** | `PC1` shows significant association with inferred GenomeScan batch (`MWU p = 4.49e-4`) alongside `5` cross-batch donors (`MS07`, `MS19`, `MS20`, `MS27`, `MS28`). Pooled `Focal vs PLWM` also blends `AL`/`ML`/`IL`/`RL` and `foamy`/`nonfoamy` lesions, while `MS19` contributes `4` focal & `3` `PLWM` samples. | Implement `26`-fold leave-one-donor-out (`LODO`), same-block-only paired sensitivity, explicit `Batch 002` donor-level outlier inspection, and stage-vs-stage (`AL` vs `RL`, `foamy` vs `nonfoamy`) donor-paired tests (controlling for `PLWM` microglia morphology spillover). |
| **P1** | **`BIO-018`** | **Sample Identity, Depletion Chemistry & `PRJNA1175643` Read-Header Audit (Targeted)** | While `109/109` sex markers passed and `0` pairs had `r >= 0.99`, exact upstream rRNA-depletion vs. poly-A module, `HTSeq -s` strandedness, flow-cell/lane batch structure (`138` `SRR` runs across `2` inferred prefixes), and lower-threshold (`r >= 0.95`) near-duplicate pairs remain unverified. | Inspect minimal SRA/FASTQ read headers or targeted subsample (zero full FASTQ download unless justified) to confirm flow-cell batching, strandedness, and rRNA depletion; run pairwise correlation audit at `r >= 0.95` and `r >= 0.97` + SNP-based check only if anomalies appear. |
| **P2** | **`BIO-019`** | **Formal External Replication Synthesis (`GSE138614` × `GSE279181` × `GSE279972`) & Bulk-Only Feature Audit** | `BIO-015` executes the horizontal slice and outputs `BIO-010`/`BIO-012` tables, including detection of `LINC01094` (`108/109`), `LINC01088` (`109/109`), `IGHGP` (`83/109`), `NIPAL3` (`109/109`), and splicing genes (`PRPF6`, `PUF60`, `SNRNP70`). Formal gene-level (`log2FC`/`t`) concordance, `P08` foamy-vs-nonfoamy cholesterol confounding check, and `BIO-012` status update remain to be synthesized. | Produce `BIO-019` synthesis report comparing effect sizes & directions across all 3 cohorts (preserving `P06`+`P07` as one signal, withdrawn `P01`/`P02` `LR > LC`, and `P09` core-vs-rim limits) plus owner sign-off packet on `BIO-014` YAML activation. |
| **P2** | **`BIO-020`** | **Performance, Memory & Regression Hardening for Multi-Cohort Pipeline** | Full `BIO-015` `fgseaMultilevel` across `5` scenarios × `GO_BP` (`6,905` sets) dominates wall-clock runtime (`> 5 min`), and `BIO-015` reuses `GSE138614`'s `Human.GRCh38.p13.annot.tsv.gz` locally. | Add cached parsed-count Parquet layer (avoid re-streaming `.tar` during iterative QC/DE runs), parallel-safe or selective `GO_BP` execution flag, golden regression tests on `Primary_Focal_vs_PLWM` summary stats, and CI-friendly fast vs. full test markers. |
| **P3** | **`BIO-021`** | **Lightweight Local Results Explorer UI (Read-Only Over Pipeline Bundles)** | Once `BIO-016`–`BIO-019` stabilize scientific verdicts, a lightweight read-only local explorer (consuming `run_manifest.json`, CSV/Parquet tables, and PNGs) enables interactive donor/stage/program inspection without touching raw notebooks. | UI strictly decoupled from analysis engine; meets accessibility, i18n (`en`/`pt-BR`/`es`), and read-only provenance standards. Keep deferred behind `BIO-016`–`BIO-019` scientific review. |

---

## Explicitly Deferred (Do Not Pull Ahead of Scientific Review)

- `GSE283092` co-replication claim (blocked on NBB donor crosswalk per `G6`).
- Phase 3 therapeutic target prioritization and Phase 4 drug repurposing.
- Full `PRJNA1175643` FASTQ download/realignment or cloud database infrastructure.
