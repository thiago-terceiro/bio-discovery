# BIO-005: Statistical Analysis Plan (SAP)

**Status:** Phase 0 Pre-Analysis Statistical Specification (`BIO-005`, adversarially audited in `BIO-005.1`; Pending Owner Review)  
**Ticket:** `BIO-005` / `BIO-005.1` — Scientific architecture and analysis pipeline specification  
**Applies To:** `GSE138614` (Bulk Total RNA-seq) and `GSE279181` (10x Genomics Visium Spatial Transcriptomics)  
**Date:** 2026-11-28  
**Companion Specifications:**
- [biomedical-analysis-architecture.md](../architecture/biomedical-analysis-architecture.md)
- [data-model-and-provenance.md](../architecture/data-model-and-provenance.md)

---

## 1. Governing Statistical Principles & Epistemic Boundaries

This Statistical Analysis Plan (SAP) locks the statistical modeling rules, tool selection, batch/confounding prohibitions, spatial aggregation strategy, pathway enrichment criteria, and cross-dataset classification rules **prior to inspecting expression counts or outcome statistics** (`BIO-002` Section 11).

1. **Experimental unit (`canonical_donor_id`):** The **unique human donor** is the independent unit of biological replication (`Lazic, 2010`; `Zimmerman et al., 2021`; `Squair et al., 2021`). Multiple tissue blocks, lesions, Visium slides, or spatial capture spots from the same donor are correlated repeated observations and must **never** be modeled as independent biological subjects.
2. **Model convergence ≠ inferential reliability:** A linear or negative-binomial model converging cleanly without warnings does **not** establish adequate statistical power, unconfoundedness, or external reproducibility. All contrasts in `GSE138614` and `GSE279181` are **exploratory, hypothesis-generating observational analyses**—never confirmatory.
3. **Screening feasibility ≠ statistical power:** Clearing `BIO-002`'s preliminary donor screening heuristics (`~5–6` paired donors or `~6` donors/arm) establishes **minimum structural feasibility only**. No universal donor thresholds or fabricated power calculations are assumed here; statistical adequacy depends on gene-level effect sizes, biological dispersion, intra-donor correlation, covariate degrees of freedom, and multiple-testing burden.
4. **No destructive batch pre-correction:** Pre-mutating expression matrices with `ComBat` or `removeBatchEffect` before DE testing is prohibited (`Nygaard et al., 2016`; see Section 5).
5. **Pre-registration of negative and fragile findings:** Null results, wide confidence intervals, and single-donor-fragile signals are reported with equal prominence alongside FDR-significant genes.

---

## 2. Independent Method Verification & Tool Evaluation

### 2.1 Verified Behavior and Limits of `edgeR::voomLmFit`

Verified against Bioconductor `edgeR` / `limma` documentation (`Law et al., 2014`; `Lun & Smyth, 2017`; Gordon Smyth Bioconductor guidance):

- **Exact functionality:** `edgeR::voomLmFit` wraps `limma::voom`, optional sample quality weights (`sample.weights`), optional `limma::duplicateCorrelation` (`block` argument), and `limma::lmFit` into a single consistent workflow returning an `MArrayLM` object ready for `limma::eBayes(..., robust = TRUE)` and `limma::topTable(..., confint = TRUE)`.
- **Structural zeros & residual df adjustment:** Unlike legacy `limma::voom` + `lmFit`, `voomLmFit` implements Lun & Smyth (2017)'s exact-zero adjustment—automatically reducing per-gene residual degrees of freedom (`df.residual`) when all observations in an experimental group or block have exact zero counts. This directly protects sparse spatial pseudobulk profiles (`GSE279181`) against false positives.
- **Iterative blocking (`block` / `duplicateCorrelation`):** When `block` is supplied, `voomLmFit` iteratively estimates `voom` precision weights and a single global intra-block **consensus correlation** across all genes **twice** via `duplicateCorrelation` (`statmod::mixedModel2Fit`), fitting generalized least squares (GLS).
- **Critical statistical limitations & non-negotiable guardrails:**
  1. **NEVER combine fixed and random effects for the same donor factor:** Including `donor_id` inside `design` **and** passing `block = donor_id` double-counts donor variance, degrades model identifiability, and collapses correlation estimation. Choose **either** donor fixed effects (`design = ~ 0 + state + donor_id`, `block = NULL`) **or** random blocking (`design = ~ 0 + state`, `block = donor_id`)—never both.
  2. **Single global consensus correlation assumption:** `duplicateCorrelation` forces one shared intra-donor correlation across all genes, even though true intra-donor variance varies dramatically across genes (e.g., sex-linked, germline eQTL, or age-driven genes vs. focal-lesion genes).
  3. **Residual df inflation on unaggregated repeated samples:** When fitting `voomLmFit(..., block = donor_id)` directly to repeated samples (`58–59` samples from `7` donors), `lmFit` computes `df.residual` on the **sample count** (~56 df) rather than the **independent donor count** (6 df), treating the estimated consensus correlation as known. Therefore, on balanced paired comparisons, **donor-level pseudobulk + donor fixed effects (`block = NULL`, true donor `df = N_donors - 1`) is strictly safer and more conservative as the primary model**, while sample-level `voomLmFit(..., block = donor_id)` is restricted to **secondary sensitivity** and **unbalanced inter-donor exploratory contrasts**!

### 2.2 Comparative Evaluation of DE Frameworks (Minimal Defensible MVP Stack)

Tools were selected strictly on statistical properties for small-donor ($N = 5$–$10$) bulk and spatial pseudobulk count data—and audited to eliminate unnecessary MVP duplication:

| Tool | Model & Moderation | Small-$N$ & Repeated-Measures Fit | MVP Status | Rationale |
| :--- | :--- | :--- | :---: | :--- |
| **`edgeR::voomLmFit` + `limma::eBayes(robust=TRUE)`** *(R/Bioconductor)* | Precision-weighted log-CPM linear models with exact-zero `df.residual` adjustment and robust empirical Bayes (`confint = TRUE` for 95% CIs) | **Primary** for donor-level paired fixed-effects (`~ 0 + state + donor_id`, `block = NULL`) AND for unbalanced inter-donor sensitivity/secondary contrasts (`block = donor_id`, with consensus-correlation/df caveats) | **Required (Primary)** | Single unified engine handling both exact-zero sparse Visium pseudobulk and bulk RNA-seq, with built-in 95% CIs and `TMM`/`TMMwsp`. |
| **`edgeR` Quasi-Likelihood F-test (`glmQLFit` / `glmQLFTest`, `robust=TRUE`)** *(R/Bioconductor)* | Exact negative-binomial GLM with quasi-likelihood dispersion moderation (`Lun et al., 2016`) | **Co-primary cross-check** on donor-level paired pseudobulk (`~ 0 + state + donor_id`); far better Type I error control at small $N$ than legacy `glmLRT` (used in Elkjær et al., 2019) | **Required (Single Cross-Check — Zero Extra Dependency)** | Already bundled inside `edgeR`; provides exact discrete NB count verification alongside `voomLmFit` without adding another Bioconductor stack. |
| **`DESeq2`** *(R/Bioconductor)* | NB GLM + empirical-Bayes dispersion & `apeglm`/`ashr` LFC shrinkage | Fixed-effects paired pseudobulk only; Wald tests can be slightly liberal at $N \le 6$ and Cook's distance flagging behaves conservatively at tiny $N$ | **Optional (Deferred)** | Removed from MVP to avoid redundant DE dependencies; invoke only if `voomLmFit` and `edgeR` QLF diverge materially. |
| **`PyDESeq2`** *(Python)* | Python port of core `DESeq2` Wald/LRT | Fixed-effects only; lacks `voomLmFit` structural-zero df tracking, `TMMwsp`, QL F-tests, and `duplicateCorrelation` blocking | **Not Justified for MVP** | Scientifically inferior for unbalanced repeated-measures small-$N$ designs; no value duplicating `edgeR`/`limma`. |

---

## 3. Small-$N$ Estimability & Donor-Aware Model Design

### 3.1 Explicit Small-$N$ Estimability Audit Across Actual Donor Counts

Rather than inventing universal donor cutoffs, every candidate comparison in `GSE138614` and `GSE279181` is classified explicitly by its **actual independent donor count**:

| Cohort & Comparison | Actual Independent Donors | Nominal Donor `df` | Status Classification | Statistical & Inferential Reality |
| :--- | :--- | :---: | :--- | :--- |
| **`GSE138614`: Paired Focal Lesion vs. `NAWM`** | **`7` paired PMS donors** (`MS1, MS3, MS4, MS5, MS6, MS8, MS9`; `38` focal + `21` NAWM samples) | `6` *(paired pseudobulk)* | **Technically estimable — Exploratory primary** | Small donor-level dataset; statistical power is **not established**; vulnerable to single-donor leverage (`MS8` PPMS age 75, `MS9` 7 IL) and stage-pooling heterogeneity; mandatory LODO & stage-sensitivity checks. |
| **`GSE138614`: `AL` vs. `NAWM` / `CA` vs. `NAWM` / `AL` vs. `CA`** | **`7` `AL`**, **`6` `CA`**, **`7` `NAWM`** (`4` shared in each paired pair) | `4–11` *(depending on paired vs. `voomLmFit`)* | **Technically estimable — Exploratory & unstable (gated on `QG-06`)** | Paired within-donor subsets (`N=4`, `df=3`) are too small for reliable standalone DE; all-MS `voomLmFit(block)` is strictly gated on ruling out `Sample_1..63` vs. `64..98` processing-wave confounding. |
| **`GSE138614`: `All MS` vs. Control `WM`** | **`10` MS vs. `5` Controls** | `11–13` *(donor-level)* | **Technically estimable — Confounded exploratory baseline only** | Small control $N=5$, unresolvable cancer vs. pneumonia/MS cause-of-death confounding, and missing PMI in 2/2 female controls (`C4`/`C5`). |
| **`GSE138614`: `IL` ($N=4$) & `RL` ($N=4$, 5 samples)** | **`4` donors each** (`MS2`+`MS9` = 85.7% of `IL`) | `<= 3` *(paired)* | **Scientifically unsuitable for standalone DE** | Extreme single-donor leverage and minimal replication; descriptive effect-size summaries only. |
| **`GSE279181`: All-MS Intra-Slide Niches (`LR`/`LC` vs. `PPWM`)** | **`7` MS donors** (`5 CA + 2 CI`; 8 blocks, 12 slides) | `6` *(paired donor × niche)* | **Technically estimable — Exploratory complementary** | Controls both donor constants and Visium chip batch; small donor $N$; requires `BIO-007`/`BIO-008` verification that every donor meets minimum WM niche spot/UMI floors after `GM`/`EP` removal. |
| **`GSE279181`: De-Duplicated MS Intra-Slide Niches** | **`6` non-overlapping MS donors** (`5 CA + 1 CI [MS497]`; excl. `MS549`) | `5` | **Technically estimable — Exploratory / sensitive to single donor** | Required subset for cross-modality corroboration against `GSE138614`; `MS-CA`-only sensitivity ($N=5$) mandatory. |
| **`GSE279181`: `MS-CA`-Only Intra-Slide Niches** | **`5` non-overlapping `CA` donors** (`MS94, MS197, MS229, MS377, MS411`) | `4` | **Technically estimable — Highly exploratory / unstable** | Very low `df = 4`; wide 95% CIs; useful primarily as sensitivity check confirming `MS497` (`CI`) does not distort `LR`/`LC` niche localization. |
| **`GSE279181`: `MS-CI` Standalone or `MS-CA` vs. `MS-CI`** | **`2` `MS-CI` donors** (**`1`** non-overlapping after excluding `MS549`) | `<= 1` *(CI)* | **Scientifically unsuitable (BLOCKED)** | Unestimable variance with $N=2$ ($1$ non-overlapping) AND **100% collinear** with single Visium chip `V10U24-086`. |
| **`GSE279181`: `MS` vs. Clean Non-Overlapping Controls** | **`6` MS vs. `4` clean non-overlapping Controls** (excl. `CO96` Parkinson's & `PDCO40`) | `6–8` | **Scientifically unsuitable for confirmatory DE (BLOCKED)** | Only 4 clean independent controls, compounded by ~19.4-year age gap (CTRL `72.0 y` vs. MS `52.6 y`), 7/8 single-condition Visium chips, and ~2× higher CTRL sequencing depth. |

### 3.2 `GSE138614` Donor-Aware Model Comparison & Selection

To avoid prescribing contradictory models simultaneously, the three candidate donor-aware frameworks for `GSE138614` are cleanly assigned distinct roles:

| Approach | Exact Specification | Assigned Role | Conditions Making It Invalid |
| :--- | :--- | :--- | :--- |
| **1. Donor-level pseudobulk + donor fixed effects (`PRIMARY`)** | Sum raw integer counts per `canonical_donor_id × tissue_state` across the 7 paired PMS donors (`14` donor-state profiles: `7` Focal Lesion, `7` NAWM; after evaluating/excluding low-depth outlier `GSM4114316` [341,959 spots] under `QG-04` and running an inclusion/exclusion sensitivity check); fit `edgeR::voomLmFit(design = ~ 0 + tissue_state + donor_id, block = NULL)` + `eBayes(robust = TRUE)` (`df = 6`), cross-checked with `edgeR::glmQLFit`/`glmQLFTest`. | **PRIMARY exploratory model** for paired Focal Lesion vs. `NAWM` | Invalid if (a) `QG-06` proves severe processing-wave confounding between `Sample_1..63` (`NAWM`) and `64..98` (`AL`/`IL`) that invalidates intra-donor pairing, or (b) donor count drops below feasibility after QC. |
| **2. Equal-sample-weighted donor profile (`SENSITIVITY A`)** | Average sample-level log-CPM (or down-weight to equal sample contribution per donor) prior to paired donor testing so donors with many focal samples (`MS6`=9, `MS4`=8) do not receive disproportionately higher `voom` precision weights than `MS5` (2 samples). | **Mandatory weighting sensitivity check** | Invalid as raw-count NB input (operates on log-CPM scale via `limma`); used strictly to verify unweighted pseudobulk stability. |
| **3. Sample-level `voomLmFit(..., block = donor_id)` (`SENSITIVITY B / UNBALANCED SECONDARY`)** | Fit `voomLmFit(design = ~ 0 + tissue_state, block = donor_id)` on individual QC-passed samples (`58`–`59` samples for paired set; all MS samples for `AL`/`CA` vs. `NAWM`). | **Secondary sensitivity** for paired contrast; **exploratory engine** for unbalanced inter-donor stage contrasts (`AL`/`CA` vs. `NAWM`, `AL` vs. `CA`) | Invalid if `donor_id` is also placed in `design` (double-counting); **liberal if sample-level `df.residual` (~56) is mistaken for donor-level `df` (6)** or if gene-wise intra-donor correlation diverges sharply from the global consensus correlation. |

### 3.3 Critical Evaluation of Pooling Lesion Stages in `GSE138614`

- **Exact biological estimand:** The pooled contrast (`Focal Lesion vs. NAWM` across $N = 7$ paired PMS donors) estimates the **donor-averaged transcriptional difference between focal demyelinated white-matter plaques (averaged over the heterogeneous stage mixture sampled per donor) and paired intra-donor normal-appearing white matter (`NAWM`)**.
- **Exact stage imbalance across the 7 paired donors (`38` focal samples):**
  - `MS1`: 3 `AL` · `MS5`: 2 `AL` (100% `AL` donors)
  - `MS8`: 5 `CA` (100% `CA` — sole PPMS, age 75)
  - `MS9`: 7 `IL` (100% `IL` — supplies 7 of 9 `IL` samples in the paired set!)
  - `MS3`: 3 `CA` + 1 `RL` · `MS4`: 2 `AL` + 5 `CA` + 1 `IL` · `MS6`: 4 `AL` + 2 `CA` + 1 `IL` + 2 `RL`
- **Honest assessment of pooling validity & limits:**
  - *Why pooling remains defensible as the primary exploratory contrast:* No individual lesion stage has $>4$ paired donors with `NAWM` (`AL`: 4, `CA`: 4, `IL`: 3, `RL`: 2). Pooling is therefore the **only** intra-donor paired comparison in `GSE138614` that reaches $N = 7$ paired donors and can test **pan-lesional focal white-matter pathology** (shared myelin/oligodendrocyte depletion, reactive gliosis, matrix remodeling, and pan-lesional immune transcripts relative to NAWM).
  - *Why leave-one-stage-out alone is NOT sufficient:* Because stages are unevenly distributed across donors, dropping `IL` removes donor `MS9` ($N = 7 \to 6$), dropping `CA` removes `MS8` (leaving `MS3` with only 1 `RL`), and dropping `AL` removes `MS1` and `MS5` ($N = 7 \to 5$). Thus, stage sensitivity and donor leverage are entangled, and **stage-opposed genes** (e.g., acutely elevated in `AL` but suppressed in `IL` or `RL`) can cancel out in the pooled estimand.
  - *Defensible operational decision (preserving `BIO-002` unchanged):* Retain **Pooled Focal Lesion vs. `NAWM`** as the primary exploratory contrast **strictly interpreted as a pan-lesional focal-WM estimand**, paired mandatorily with: **(1)** `excl. RL` sensitivity (retains all 7 donors), **(2)** inflammatory-lesions-only (`AL + CA` vs. `NAWM`, $N = 6$ paired donors excluding `MS9`), **(3)** full 7-donor LODO, **(4)** per-donor/per-stage effect-size heatmaps for top candidate genes, and **(5)** exploratory unpaired/mixed stage contrasts (`AL` [$N=7$], `CA` [$N=6$] vs. `NAWM` [$N=7$], gated on `QG-06`).

---

## 4. Spatial Transcriptomics Aggregation & Statistical Design (`GSE279181`)

### 4.1 Critical Audit of the `Donor → Block → Slide → Spot` Hierarchy

In `GSE279181`, the `67,851` spatial spots span `18` Visium slides (`6` CTRL + `12` MS); the 12 MS slides come from **8 tissue blocks** across **7 MS donors**:
- **Repeated slides within the SAME block (4 blocks):** `MS197 P2D3` (`D`/`U`), `MS377 A2D4` (`T`/`I`), `MS497 A3C2` (`I`/`T`), `MS549 P2D5` (`H`/`T`). These are adjacent sections from the exact same lesion block—treating them as separate biological replicates is block-level pseudoreplication.
- **Multiple distinct blocks within ONE donor (1 donor only):** **`MS377`** is the **sole donor** with 2 distinct blocks: `A2D2` (1 slide `MS377N`, Batch 3, RIN 8.9, 400.4M SRA spots) and `A2D4` (2 slides `MS377T`/`I`, Batch 1, RIN 6.5, ~107M spots each). All other 6 MS donors have **strictly 1 block = 1 donor**.
- **Consequence for hierarchical modeling:** A complex multi-level mixed model (`Donor / Block / Slide`) is **statistically unidentifiable / degenerate** here because 6 of 7 donors have zero inter-block replication!

### 4.2 Defensible Primary Spatial Aggregation & Sensitivity Strategy

1. **Step 1 — Mandatory WM Purity Filter (`BIO-008`–`BIO-009`):** Exclude all `GM` and `EP` spots from all 18 slides; audit exact per-slide and per-block spot/UMI counts in `PPWM`, `LR`, and `LC`.
2. **Step 2 — Canonical Intermediate Representation (`Block × Niche`, 8 MS Blocks):** **Always aggregate repeated slides within the same tissue block first** (`12 MS slides → 8 MS block × niche` raw UMI count sums). Retaining `Block × Niche` as the canonical intermediate artifact preserves block-level RIN, Visium batch, chip provenance, and the `MS377 A2D2` vs. `A2D4` distinction without losing information.
3. **Step 3 — Primary Donor-Level Inferential Model (`Donor × Niche` Paired Fixed Effects):** Collapse to **`Donor × Niche`** ($N = 7$ all-MS donors; **$N = 6$ de-duplicated MS donors** excluding `MS549`) and fit `edgeR::voomLmFit(design = ~ 0 + niche + donor_id, block = NULL)` + `eBayes(robust = TRUE)` (cross-checked with `edgeR` QLF) for intra-slide contrasts (`LR - PPWM`, `LC - PPWM`, `LR - LC`). Within-slide pairing automatically cancels additive donor constants AND physical Visium chip effects.
4. **Step 4 — Targeted `MS377` Multi-Block Sensitivity (Replacing Equal-Block Weighting Assumptions):** Rather than assuming equal-block weighting or fitting an unestimable 3-level mixed model, evaluate `MS377` explicitly via three clean sensitivity fits: **(a)** using `MS377 A2D2` alone, **(b)** using `MS377 A2D4` alone, and **(c)** LODO dropping `MS377` entirely—plus **`MS-CA`-only sensitivity** ($N = 5$ non-overlapping donors, excluding `MS497` and `MS549`).
5. **Step 5 — Non-Pseudoreplicated Spot-Level Secondary Analyses:** Spot-level data must **never** be tested with pooled spot-level $p$-values across slides. Valid spot-level secondary uses are strictly: **(a)** descriptive spatial expression maps and `cell2location` niche-composition summaries, and **(b)** **two-stage donor-level spatial gradient tests** (computing a continuous rim-to-PPWM spatial slope *within each donor/block* first, then testing whether the $N = 6$–$7$ independent donor-level slopes differ from zero via a donor-level one-sample test).
6. **Spatial localization ≠ cell-intrinsic expression:** Each 55-µm Visium spot captures ~5 cells (mini-bulk); niche enrichment demonstrates anatomical localization, not per-cell transcriptional regulation.

---

## 5. Batch Detection, Adjustment, Correction & Fail-Fast Confounding Policy

### 5.1 Strict Conceptual Separation

| Concept | Operational Definition | Allowed in BioDiscovery? |
| :--- | :--- | :---: |
| **Unsupervised exploratory diagnostics** | PCA, MDS, RLE, library-complexity, and variance-partitioning summaries run blind to DE outcomes. | **Mandatory (`BIO-008`)** |
| **Batch detection** | Testing statistical association between observed/reconstructed technical variables (`visium_slide_id`, `visium_batch`, `sample_index`, targeted SRA FASTQ flow-cell headers, sequencing depth) and global expression PCs. | **Mandatory (`BIO-008`, `QG-06`)** |
| **Statistical covariate modeling (batch adjustment)** | Including a *measured, non-collinear* batch factor directly inside the linear/NB design matrix (`design`) so degrees of freedom and variance are properly propagated. | **Allowed ONLY when batch is unconfounded with condition** |
| **Batch correction (matrix pre-mutation)** | Transforming/regressing out batch effects from counts/log-CPM (`ComBat`, `limma::removeBatchEffect`, Harmony) prior to DE testing. | **STRICTLY PROHIBITED for DE (`Nygaard et al., 2016`)** *(visualization-only if ever shown)* |
| **Latent surrogate variable diagnostics (`sva`)** | Estimating latent unmeasured variation (`svaseq`/`sva`) strictly as a **diagnostic sensitivity tool** when biological groups are identifiable. | **Diagnostic Sensitivity ONLY — Never to Manufacture Identifiability** |

### 5.2 Explicit Prohibitions & Fail-Fast Policy

BioDiscovery explicitly **PROHIBITS** any workflow that:
1. Removes biological variation via indiscriminate `sva` or matrix-level batch correction;
2. Uses `ComBat`, `removeBatchEffect`, or `sva` to manufacture identifiability when a technical factor is collinear with biological condition;
3. Treats PCA clustering by `sample_index` or lesion label **alone** as proof of a technical batch effect (true biological lesion differences also drive PC separation); or
4. Adjusts for an inseparable confounder and reports the resulting contrast as unbiased.

**Fail-Fast Policy (`QG-06`):**
- **Case A — Confirmed structural collinearity (e.g., `GSE279181` `MS-CI` 100% on chip `V10U24-086`):** Immediately **BLOCK** the confounded inter-group contrast (`MS-CI vs. MS-CA`) before DE code runs; retain only unconfounded intra-slide niche contrasts (`LR`/`LC` vs. `PPWM`).
- **Case B — `GSE138614` `Sample_1..63` vs. `Sample_64..98` audit:** Test whether `Sample_1..63` (`CA`/`NAWM`/`WM`) vs. `64..98` (`AL`/`IL`/`RL`) reflects a technical processing wave using unsupervised PCA/RLE, within-group consistency (`MS5_Sample_94` [the sole `NAWM` in `64..98`] and `MS10_Sample_7` [the sole `RL` in `1..63`] provide natural sentinel checks!), and—if indicated—targeted SRA FASTQ read-header flow-cell/lane inspection. If severe, inseparable processing-wave confounding is verified across the `63/64` boundary, **BLOCK** cross-boundary contrasts (`AL vs. CA`, `AL vs. NAWM`, `IL vs. NAWM`), test whether within-wave paired `CA vs. NAWM` ($N = 4$ donors in `1..63`) is descriptive-only, or halt `GSE138614` under `BIO-002` Fallback C rather than applying destructive batch correction.

---

## 6. Multiple Testing, Reporting & Pathway Enrichment

1. **Multiple Testing & Uncertainty Reporting (`QG-08`):** Apply Benjamini–Hochberg FDR (`Benjamini & Hochberg, 1995`) within each pre-specified contrast. Export complete unthresholded tables containing $\log_2\text{FC}$, $\text{SE}$, 95% CI, $\text{AveExpr}$, moderated $t$ (or QL $F$), nominal $p$, BH $q$, and LODO sign-stability flag.
2. **Primary Pathway Method — Ranked-List GSEA (`fgsea` multilevel):** Rank the complete expressed, HGNC-mapped gene list by **signed moderated $t$-statistic** (`limma-voom`). Ranked enrichment avoids arbitrary gene-level FDR cutoffs that fail under low donor $N$.
3. **Secondary Pathway Method — Directional ORA (exact hypergeometric / Fisher test in R):** Run only when a contrast yields enough directional genes to make ORA interpretable (exact minimum decided transparently in `BIO-012` without p-hacking; split strictly into up- and down-regulated sets).
4. **Gene-Set Sources & Background Universe:** Pinned snapshots of **GO:BP** (primary ontology), **Reactome** (primary pathways), and **MSigDB Hallmark** (low-redundancy sanity check). Restrict background universe strictly to **expressed, HGNC-mapped genes passing `filterByExpr`** in that specific dataset (excluding `GSE138614`'s ~25% unmapped total-RNA Ensembl IDs and reflecting `GSE279181`'s smaller sparse Visium universe). Provisional size filter (`15–500` after universe intersection) verified empirically in `BIO-012`.
5. **Redundancy & Epistemic Guardrail:** Group overlapping BH-significant terms via leading-edge Jaccard clustering; never interpret mRNA pathway enrichment as proof of causal mechanism, protein abundance, or cell-intrinsic signaling flux (`Buccitelli & Selbach, 2020`).

---

## 7. Cross-Dataset & Cross-Modality Evidence Classification Framework

Comparing **`GSE138614`** (bulk Ribo-Zero total RNA-seq, `AL`/`CA`/`IL`/`RL` vs. distant `NAWM`, 7 paired PMS donors) with **`GSE279181`** (sparse 3' poly-A 55-µm Visium, `LR`/`LC` vs. periplaque `PPWM`, 6 non-overlapping MS donors after removing `MS549` & `PDCO40`, plus excluding `CO96`) involves fundamentally different RNA capture biotypes, gene-detection sensitivities, and spatial reference tissues. **Therefore, BioDiscovery explicitly does NOT require matched $p$-values or identical `FDR < 0.05` cutoffs across modalities to establish biological concordance**, and **strictly prohibits labeling any `GSE138614` × `GSE279181` agreement as `Replicated`**.

### Evaluation Protocol (Locked Discovery -> De-Duplicated Spatial Evaluation)
1. Harmonize features 1:1 on **versionless Ensembl / HGNC protein-coding genes** expressed in **both** filtered universes (recording exact intersection size $G_{\text{shared}}$).
2. Lock `GSE138614` discovery rankings and candidate gene sets **before** touching `GSE279181` outcomes.
3. Evaluate `GSE279181` strictly on the **donor-de-duplicated MS subset (`N = 6`, excluding `MS549`)** for corroboration metrics (and $N = 7$ only for standalone spatial-atlas visualization).
4. Quantify concordance at **three levels**: (i) global rank/directional agreement (Spearman $\rho$ of moderated $t$-statistics and directional sign concordance across $G_{\text{shared}}$), (ii) gene-set/pathway agreement (GSEA enrichment of locked `GSE138614` up/down sets inside ranked `GSE279181` `LR - PPWM` and `LC - PPWM` statistics, plus Reactome/GO NES directional agreement), and (iii) gene-level directional + 95% CI compatibility + LODO stability.

### Six-Tier Evidence Classification

| Evidence Label | Operational Criteria | Available Between `GSE138614` & `GSE279181`? | Interpretation Boundary |
| :--- | :--- | :---: | :--- |
| **`Replicated`** | Directional sign match + pre-specified concordance in a **confirmed independent, donor- and biobank-disjoint external cohort** on a compatible WM contrast. | **NO (Locked Unavailable)** | Prohibited between `GSE138614` and `GSE279181` due to shared UKMSTB biobank, duplicate donors (`MS549`, `PDCO40`), and assay mismatch. Unlocked only after assessing an independent non-UKMSTB cohort (`BIO-027`). |
| **`Cross-Modality Corroborated`** | Locked `GSE138614` gene or pathway (LODO-stable) shows **consistent directional sign** in **donor-de-duplicated `GSE279181`** (`N = 6` MS donors, excl. `MS549`), supported by non-zero directional concordance (gene-level compatible CI / moderate effect size or pathway-level NES sign match / GSEA enrichment of locked discovery signatures)—without requiring identical FDR cutoffs across modalities. | **YES (Strictly De-Duplicated)** | Indicates directional consistency across bulk total RNA-seq and spatial Visium on non-overlapping UKMSTB donors; **not** independent replication. |
| **`Spatially Localized`** | Locked `GSE138614` bulk focal-lesion gene or pathway shows preferential elevation in a specific `GSE279181` WM niche (`LR > PPWM` & `LR > LC` -> **Rim-Localized**; `LC > PPWM` & `LC > LR` -> **Core-Localized**; both `LR` & `LC > PPWM` -> **Pan-Lesional WM**). | **YES (Primary Integration)** | Localizes bulk tissue signals to sub-lesional architecture; does not prove cell-intrinsic expression. |
| **`Dataset-Specific`** | LODO-stable in one dataset while either **(a) Modality-Absent** (undetected/unexpressed in the other assay's gene universe, e.g., lncRNAs or low-abundance transcripts missed by sparse Visium) or **(b) Null-Other** (expressed in both, near-zero effect with wide CI in the other dataset without opposing sign). | **YES** | Always sub-tag `Modality-Absent` vs. `Null-Other` so sparse Visium dropout is never mistaken for biological refutation. |
| **`Contradictory`** | LODO-stable directional effects with **opposite signs** and non-trivial magnitudes across `GSE138614` and donor-de-duplicated `GSE279181` (e.g., upregulated in bulk focal lesions vs. downregulated in both `LR` and `LC` relative to `PPWM`). | **YES** | Preserved prominently for scientific audit (may reflect `PPWM` vs. `NAWM` reference biology, pooled `AL`/`IL`/`RL` composition, or technical confounding). |
| **`Inconclusive`** | Fails LODO stability (flips sign or collapses when 1 donor—e.g., `MS8`, `MS9`, or `MS377`—is removed), diverges sharply across author vs. NCBI counts or `edgeR` QLF vs. `voomLmFit`, or has 95% CIs spanning large opposite effects. | **YES** | Excluded from downstream Phase 3 target prioritization (`BIO-017`–`BIO-020`). |

---

## 8. Key Methodological References

1. Benjamini Y, Hochberg Y (1995). *J R Stat Soc Ser B* 57:289–300 · DOI: `10.1111/j.2517-6161.1995.tb02031.x`
2. Buccitelli C, Selbach M (2020). *Nat Rev Genet* 21:630–644 · PMID: `32709985`
3. Button KS et al. (2013). *Nat Rev Neurosci* 14:365–376 · PMID: `23571845`
4. Law CW et al. (2014). *voom: precision weights unlock linear model analysis tools for RNA-seq read counts*. *Genome Biol* 15:R29 · PMID: `24485249`
5. Lazic SE (2010). *BMC Neurosci* 11:5 · PMID: `20074371`
6. Lun ATL, Chen Y, Smyth GK (2016). *Methods Mol Biol* 1418:391–416 · PMID: `27008025`
7. Lun ATL, Smyth GK (2017). *No counts, no variance: allowing for loss of degrees of freedom when assessing biological variability from RNA-seq data*. *Stat Appl Genet Mol Biol* 16:83–93 · PMID: `28301334`
8. Nygaard V, Rødland EA, Hovig E (2016). *Biostatistics* 17:29–39 · PMID: `26272994`
9. Squair JW et al. (2021). *Nat Commun* 12:5692 · PMID: `34584091`
10. Thrupp N et al. (2020). *Cell Reports* 32:108189 · PMID: `32997994`
11. Zimmerman KD, Espeland MA, Langefeld CD (2021). *Nat Commun* 12:815 · PMID: `33531494`
