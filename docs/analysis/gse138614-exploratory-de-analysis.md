# BIO-009 — GSE138614 Exploratory Paired Differential Expression Analysis

- **Ticket**: `BIO-009`
- **Dataset**: NCBI GEO `GSE138614` (`GRCh38.p13`, NCBI gene-level raw counts)
- **Primary Comparison**: `Focal_Lesion - NAWM` in progressive Multiple Sclerosis (`PMS`) donors (`n = 7` donors; exploratory donor-level pseudobulk)
- **Analysis Status**: **Exploratory / Frozen Proposal Specification Executed — Pending Owner Review**
- **Upstream Governance YAML Status**: `docs/datasets/gse138614-preprocessing-policy-proposal.v0.1.yaml` remains **unactivated** (`activated: false`)
- **Primary Frozen Specification**: [`docs/analysis/bio-009-analysis-specification.yaml`](./bio-009-analysis-specification.yaml) (SHA-256: `f6bb2b316bdf093481f5c1a52c3fb517f24c44020ca48d38c01c3172b6752fa5`)
- **Provenance Run Manifest**: `data/interim/geo/GSE138614/bio-009/run_manifest.json` (`generated_at_utc: 2026-12-17T14:23:49Z`)

---

## 1. Executive Summary & Scope Boundaries

This document reports the first reproducible **exploratory** paired differential expression (`DE`) analysis of `GSE138614`, contrasting pooled focal MS white-matter lesion profiles (`Focal_Lesion`) against paired normal-appearing white matter (`NAWM`) within progressive MS (`PMS`) donors using the NCBI-generated raw count matrix (`GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz`).

Key empirical findings:

1. **Full-Rank Donor-Level Estimation Achieved**: Under the primary governance candidate (`Set_5a_combined_conservative_rrna90`, `48` tissue samples across `7` paired donors collapsed into `14` donor-by-tissue-state raw-count pseudobulk profiles), the donor-aware design `~ 0 + tissue_state + donor_id` (`block = NULL`, avoiding fixed+random double-counting of donor) is full rank (`rank = 8`, `ncol = 8`, residual `df = 6`) and executed across all models (`edgeR::voomLmFit` + `limma::eBayes(robust = TRUE)`, `edgeR::glmQLFit/glmQLFTest`, equal-sample-weighted `limma`, `7` leave-one-donor-out folds, `7` governance sensitivity sets, and `2` lesion-stage pooling subsets) with **zero R warnings or errors** (`warnings: []`).
2. **Substantial Within-Donor Expression Signal in Exploratory Fit**: Out of `37,727` Strategy C active non-rRNA features, `29,054` passed `edgeR::filterByExpr(group = tissue_state)` and were tested in `Set_5a`. At `BH FDR < 0.05`, `4,124` genes showed exploratory differential expression (`2,482` positive `log2FC`, `1,642` negative `log2FC`; `5,765` at `FDR < 0.10`), paired with a smooth `voom` mean-variance trend and a right-skewed nominal p-value peak near zero with a flat upper tail.
3. **Strong Cross-Method Agreement with Exploratory Sensitivity to Sample Inclusion and Donor Leave-Out**:
   - `edgeR::glmQLFTest` (`Set_5a_edgeR_QLF`) reproduced `4,104 / 4,124` (`99.5%`) of primary `FDR < 0.05` calls and achieved `log2FC` Spearman `rho = 0.99531` (`Pearson r = 0.98870`) and `100.0%` sign agreement across primary `FDR < 0.05` genes.
   - Equal-sample-weighted donor-arm `log2-CPM` (`Set_5a_equal_sample_weighted`) maintained `100.0%` direction agreement on primary `FDR < 0.05` genes (`log2FC Spearman rho = 0.95001`, `3,457` `FDR < 0.05`).
   - Strict `>50%` rRNA sensitivity (`Set_5b_combined_conservative_rrna50`, `44` samples, `7` donors, where `MS1` drops to `1` focal lesion sample) preserved strong effect-size correlation (`Pearson r = 0.98183`, `Spearman rho = 0.97329`, `100.0%` sign agreement on primary `FDR < 0.05`) while reducing `FDR < 0.05` calls from `4,124` to `1,655` (`3,379` under `Set_5b_edgeR_QLF`).
   - Re-introducing flagged identity/near-duplicate samples (`Set_1`, `Set_2a`, `Set_2b`, `Set_4`) degraded global correlation (`r = 0.89601–0.96841`) and induced sign reversals in genes such as `SLC5A7` (`GeneID 60482`), demonstrating why conservative identity/duplicate filtering is necessary prior to exploratory inference.
   - Leave-one-donor-out (`LODO`, `6` donors, residual `df = 5`) kept consistent direction across all `7` folds for `4,105 / 4,124` (`99.5%`) primary `FDR < 0.05` genes, while `2,016 / 4,124` (`48.9%`) remained `FDR < 0.05` in every single fold (`2,181` to `5,259` significant genes depending on which donor is dropped).

> **Strict Scientific & Scope Guardrails**:
> - **Seven donors means seven donors**: `48` tissue samples in `Set_5a` are **not** `48` independent biological replicates. Residual error degrees of freedom in the paired donor model are `df = 6` (`df = 5` in `LODO` and `AL+CA`-only checks).
> - **Exploratory only**: Results in this report are **not** confirmatory evidence, independent replication, causal proof, or clinically actionable claims.
> - **No downstream interpretation performed here**: Gene-set/pathway enrichment (`fgsea`/ORA), drug-target prioritization, repurposing, and cross-dataset corroboration (`GSE279181`) are explicitly excluded from `BIO-009`.
> - **Author matrix excluded from rescue**: The author matrix (`GSE138614_countMatrix.txt.gz`) was **not** used to rescue missing `GSM4114316` (`MS4_Sample_21`) or replace NCBI counts.

---

## 2. Frozen Analysis Contract & Governance Provenance

Before statistical modeling, `BIO-009` froze a machine-readable contract in [`docs/analysis/bio-009-analysis-specification.yaml`](./bio-009-analysis-specification.yaml) linked against the verified `BIO-007` raw acquisition files, `BIO-008.2` governance tables, and `BIO-006` software lockfiles:

| Contract Component | Frozen Value / Verification |
|---|---|
| Source raw count matrix | `data/raw/geo/GSE138614/original/GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz` (`SHA-256: da4b4049...cc0e0`, `4,444,330` bytes) |
| Feature annotation table | `data/raw/geo/GSE138614/original/Human.GRCh38.p13.annot.tsv.gz` (`SHA-256: a0b6ff49...9efea`, `4,417,321` bytes) |
| Governance sample matrix | `data/interim/geo/GSE138614/qc-governance-final/full_sample_governance_matrix.csv` (`SHA-256: 955de2ab...1ec68`) |
| Sensitivity membership table | `data/interim/geo/GSE138614/qc-governance-final/paired_cohort_sensitivity_membership.csv` (`SHA-256: 95f82fba...795dd`) |
| `BIO-008.2` YAML proposal status | Unactivated (`bio008_2_yaml_activated: false`; `BIO-009` YAML status: `frozen_proposal_pending_owner_review`) |
| Runtime & lockfiles | Python `3.12.7` (`uv.lock` `SHA-256: 6a6a6f05...0ba8d`); `R 4.6.2` / `Bioconductor 3.23` (`edgeR 4.10.7`, `limma 3.68.5`, `statmod 1.5.2`, `arrow 26.0.1.1`; `renv.lock` `SHA-256: 86909718...16387`) |

### Threshold Provenance Classification

Per `BIO-008.2` and `BIO-009` rules, every preprocessing cutoff is classified explicitly by epistemic basis rather than treated as a universal rule:

- `Literature-supported`: `TMM` trimmed mean of M-values library-size normalization (`edgeR::calcNormFactors`), `filterByExpr` group-aware minimum count filtering (`edgeR::filterByExpr`), Benjamini–Hochberg (`BH`) false discovery rate (`FDR < 0.05` and `< 0.10`), and empirical Bayes robust moderation (`eBayes(robust = TRUE)`).
- `Dataset-derived descriptive flag`: Extreme nuclear `rRNA > 90%` burden (accompanied by `< 3M` active non-rRNA library collapse), `50%–90%` elevated `rRNA` (`Set_5b` sensitivity boundary), invariant `sex_marker_discordant` (`MS8_Sample_30`, `MS3_Sample_31`), and cross-donor expression triplicate (`r >= 0.998`, `MS1_Sample_76` / `MS10_Sample_73` / `MS2_Sample_78`).
- `Project-selected sensitivity threshold`: Retaining `Set_5a` (`<= 90%` `rRNA` and `>= 3M` active non-rRNA, plus identity/duplicate exclusions) as primary candidate vs `Set_5b` (`<= 50%` `rRNA` / `>= 5M`), `Set_1`, `Set_2a`, `Set_2b`, `Set_3`, `Set_4`, `Set_5a_excl_RL`, and `Set_5a_AL_CA_only`.
- `Unvalidated heuristic`: Multi-sample raw-count summation within donor × tissue state (`pseudobulk`) vs equal-sample-weighted donor-arm `log2-CPM` comparison, and `LODO` multi-fold stability summary.

---

## 3. Sample-to-Donor Structure, Inclusions, and Exclusions

### Cohort Overview

Across `GSE138614`, `59` GEO samples belong to the `7` candidate paired progressive-MS (`PMS`) donors (`MS1`, `MS3`, `MS4`, `MS5`, `MS6`, `MS8`, `MS9`), of which `58` are present in the NCBI matrix (`GSM4114316` / `MS4_Sample_21` is omitted by NCBI). All `98` GEO samples were verified in `data/interim/geo/GSE138614/bio-009/sample_to_donor_manifest.csv`. Non-paired samples (`25` control `C` samples, `8` `MS2` `NAWM`-only samples, `2` `MS7` `NAWM`-only samples, and `4` `MS10` `RL`-only samples = `39` non-paired samples) are retained in the manifest as excluded from paired modeling.

### Primary Set (`Set_5a_combined_conservative_rrna90`) vs Strict Sensitivity (`Set_5b_combined_conservative_rrna50`)

Both `Set_5a` and `Set_5b` retain all `7` paired `PMS` donors (`14` donor × tissue-state pseudobulk profiles), but they are **not** seven balanced pairs (`Set_5a`: `48` total samples = `17` `NAWM` + `31` `Focal_Lesion`; `Set_5b`: `44` total samples = `17` `NAWM` + `27` `Focal_Lesion`):

| Donor | `Set_5a` NAWM (`n`) | `Set_5a` Focal (`n`) | `Set_5a` Focal Stages | `Set_5a` Single-Sample Arm? | `Set_5a` Active Non-rRNA (`NAWM` / `Focal`) | `Set_5b` NAWM (`n`) | `Set_5b` Focal (`n`) | `Set_5b` Change vs `Set_5a` |
|---|---|---|---|---|---|---|---|---|
| `MS1` | 3 | 2 | `AL:2` | No | `52,380,797` / `33,743,747` | 3 | 1 | **Focal drops to 1 (`AL:1`)** (`-MS1_Sample_74`) |
| `MS3` | 3 | 3 | `CA:3` | No | `68,961,337` / `109,550,636` | 3 | 3 | Unchanged |
| `MS4` | 1 | 6 | `AL:2; CA:3; IL:1` | **Yes (`NAWM = 1`)** | `29,738,408` / `119,001,569` | 1 | 5 | Focal `-1` (`-MS4_Sample_90`, `AL:1;CA:3;IL:1`) |
| `MS5` | 4 | 2 | `AL:2` | No | `123,898,203` / `95,473,984` | 4 | 2 | Unchanged |
| `MS6` | 2 | 8 | `AL:4; CA:1; IL:1; RL:2` | No | `39,753,365` / `174,723,230` | 2 | 7 | Focal `-1` (`-MS6_Sample_97`, `RL:1`) |
| `MS8` | 3 | 4 | `CA:4` | No | `74,572,509` / `93,668,086` | 3 | 4 | Unchanged |
| `MS9` | 1 | 6 | `IL:6` | **Yes (`NAWM = 1`)** | `28,243,635` / `140,357,199` | 1 | 5 | Focal `-1` (`-MS9_Sample_93`, `IL:5`) |
| **Total** | **17** | **31** | **Pooled (`AL,CA,IL,RL`)** | **2 donors (`MS4, MS9`)** | **14 profiles (`7` donors)** | **17** | **27** | **`3` single-arm donors (`MS1, MS4, MS9`)** |

### Explicit Rationale for Excluded Paired-PMS Samples

Eleven paired-PMS GEO samples are excluded from `Set_5a_combined_conservative_rrna90`:

| GSM Accession | Sample Title | Donor | Tissue State (`Stage`) | NCBI Present? | NCBI rRNA % | NCBI Active Non-rRNA | Governance Status (`BIO-008.2`) | Explicit Exclusion Rationale |
|---|---|---|---|---:|---:|---:|---|---|
| `GSM4114316` | `MS4_Sample_21` | `MS4` | `Focal_Lesion` (`CA`) | No | — | — | `exclude_from_primary_pending_owner_approval` | Omitted in NCBI count matrix (`author_total = 25,138`); unresolved crosswalk |
| `GSM4114322` | `MS3_Sample_27` | `MS3` | `NAWM` | Yes | 97.80% | 691,270 | `exclude_from_primary_pending_owner_approval` | Extreme nuclear `rRNA > 90%` and library collapse (`< 3M` active non-rRNA) |
| `GSM4114324` | `MS4_Sample_29` | `MS4` | `Focal_Lesion` (`CA`) | Yes | 96.65% | 714,440 | `exclude_from_primary_pending_owner_approval` | Extreme nuclear `rRNA > 90%` and library collapse (`< 3M` active non-rRNA) |
| `GSM4114325` | `MS8_Sample_30` | `MS8` | `NAWM` | Yes | 9.10% | 25,164,832 | `exclude_from_primary_pending_owner_approval` | Invariant `sex_marker_discordant_vs_M` across tested thresholds |
| `GSM4114326` | `MS3_Sample_31` | `MS3` | `NAWM` | Yes | 1.06% | 37,502,756 | `exclude_from_primary_pending_owner_approval` | Invariant `sex_marker_discordant_vs_F` across tested thresholds |
| `GSM4114332` | `MS8_Sample_37` | `MS8` | `Focal_Lesion` (`CA`) | Yes | 95.06% | 2,524,453 | `exclude_from_primary_pending_owner_approval` | Extreme nuclear `rRNA > 90%` and `< 3M` active non-rRNA |
| `GSM4114333` | `MS6_Sample_38` | `MS6` | `Focal_Lesion` (`CA`) | Yes | 97.72% | 686,190 | `exclude_from_primary_pending_owner_approval` | Extreme nuclear `rRNA > 90%` and library collapse (`< 3M` active non-rRNA) |
| `GSM4114347` | `MS4_Sample_52` | `MS4` | `NAWM` | Yes | 62.70% | 3,033,152 | `identity_unresolved` | Elevated `rRNA` (`62.70%`) + invariant `sex_marker_inconclusive` |
| `GSM4114371` | `MS1_Sample_76` | `MS1` | `Focal_Lesion` (`AL`) | Yes | 6.51% | 139,187,536 | `possible_duplicate_pending_review` | Deep (`139.2M`) & sex-consistent, but member of cross-donor triplicate (`r = 0.998` with `MS10_Sample_73`/`MS2_Sample_78`) + ambiguous author crosswalk |
| `GSM4114376` | `MS3_Sample_81` | `MS3` | `Focal_Lesion` (`RL`) | Yes | 97.93% | 413,224 | `exclude_from_primary_pending_owner_approval` | Extreme nuclear `rRNA > 90%`, `< 3M` active non-rRNA, depth-sensitive sex-marker inconclusive |
| `GSM4114378` | `MS9_Sample_83` | `MS9` | `Focal_Lesion` (`IL`) | Yes | 98.53% | 319,150 | `exclude_from_primary_pending_owner_approval` | Extreme nuclear `rRNA > 90%`, `< 3M` active non-rRNA, depth-sensitive sex-marker inconclusive |

Four additional focal-lesion samples retained with QC flags in `Set_5a` are incrementally excluded in strict sensitivity **`Set_5b_combined_conservative_rrna50`** solely due to `50%–90%` `rRNA`: `GSM4114369` (`MS1_Sample_74`, `AL`, `61.58%` rRNA, `21.52M` non-rRNA), `GSM4114385` (`MS4_Sample_90`, `AL`, `58.47%` rRNA, `16.77M` non-rRNA), `GSM4114388` (`MS9_Sample_93`, `IL`, `50.51%` rRNA, `27.97M` non-rRNA), and `GSM4114392` (`MS6_Sample_97`, `RL`, `74.88%` rRNA, `7.92M` non-rRNA).

---

## 4. Feature Universe, Library Sizes, TMM Normalization & QC Diagnostics

1. **Strategy C Feature Universe**: Starting from `39,376` raw rows in `GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz`, BIO-008.2 Strategy C removes `39` annotated `rRNA` features and `1,610` non-`ACTIVE` annotation features (`Status != "ACTIVE"`), yielding **`37,727` active non-rRNA candidate genes** (of which `573` have zero counts across all `97` NCBI samples). No secondary/obsolete GeneIDs were merged or summed.
2. **Consistent Expression Filtering**: `edgeR::filterByExpr(y, design = design, group = tissue_state)` retained **`29,054`** genes in `Set_5a` (`29,117` in `Set_5b`; `28,984–29,747` across sensitivity and stage subsets). Filtering in `Set_5b` retains slightly more features (`+63`) because removing high-rRNA samples alters effective library sizes and minimum-count scaling slightly at the `filterByExpr` margin.
3. **Pseudobulk Library Sizes & TMM Normalization Factors (`Set_5a`)**: After `filterByExpr`, `Set_5a` pseudobulk raw library sizes spanned **`28,240,803`** (`MS9__NAWM`) to **`174,692,492`** (`MS6__Focal_Lesion`, `~6.19×` range). `edgeR::calcNormFactors(..., method = "TMM")` produced stable scaling factors from **`0.9020`** (`MS4__NAWM`, effective library size `26.82M`) to **`1.1575`** (`MS5__Focal_Lesion`, effective library size `110.49M`), with all `14` profiles well within standard RNA-seq composition ranges (`[0.9020, 1.1575]`). Full per-profile values are recorded in `tmm_normalization_factors.csv`.
4. **Mean-Variance Behavior & Unsupervised Paired Structure**:

![Sample library sizes and Set 5a TMM normalization factors](../../data/interim/geo/GSE138614/bio-009/figures/fig01_library_size_and_tmm_qc.png)

![Set 5a voom mean-variance trend and paired donor PCA](../../data/interim/geo/GSE138614/bio-009/figures/fig02_voom_mean_variance_and_donor_mds.png)

- `fig01` illustrates the clear separation in sample active non-rRNA library depth between `Set_5a`-retained samples (`~7.4M–81.2M` per sample, except excluded deep triplicate `MS1_Sample_76` at `139.2M` and identity-flagged `MS8_Sample_30`/`MS3_Sample_31`) and the collapsed `< 3M` high-rRNA exclusions, alongside tight `TMM` scaling (`0.902–1.158`) across the `14` donor-state profiles.
- `fig02` shows a smooth, monotonic `voom` `LOWESS` mean-variance trend (`sqrt(sd)` decreasing smoothly across `log2(count size + 0.5)` from `~1.15` to `~0.48`, flattening slightly near `0.55` at extreme abundance) with no anomalous outlier spike, and top-`2,000` HVG `PCA` demonstrating that **every single one of the `7` paired donors (`MS1`, `MS3`, `MS4`, `MS5`, `MS6`, `MS8`, `MS9`) shifts coherently leftward along `PC1` (`30.5%` variance explained)** from `NAWM` (blue circles) to `Focal_Lesion` (pink triangles), while inter-donor heterogeneity distributes donors along both `PC1` and `PC2` (`16.4%` variance explained).

---

## 5. Primary Statistical Model & Exploratory DE Findings (`Set_5a`)

### Model Specification & Convergence Verification

- **Engine**: `edgeR::voomLmFit(counts = y_filt, design = design, block = NULL, normalize.method = "none", sample.weights = FALSE)` followed by `limma::contrasts.fit` and `limma::eBayes(robust = TRUE)`.
- **Design Matrix**: `~ 0 + tissue_state + donor_id` (`NAWM` + `Focal_Lesion` + `6` donor indicator columns), yielding `ncol = 8`, `rank = 8` (`full rank`), and **`residual_df_median = 6`**.
- **Moderation Diagnostics**: `df_prior_median = 5.5211`, `s2_prior_median = 0.8861`, **`warnings = []`**.
- **Contrast**: `Focal_vs_NAWM = Focal_Lesion - NAWM`.

### Global DE Summary & Diagnostics

- **Tested genes**: `29,054`
- **`BH FDR < 0.05`**: **`4,124`** genes (`14.19%` of tested features): **`2,482` upregulated** (`log2FC > 0`) and **`1,642` downregulated** (`log2FC < 0`) in `Focal_Lesion` relative to `NAWM`.
- **`BH FDR < 0.10`**: **`5,765`** genes (`19.84%` of tested features).

![Set 5a exploratory volcano plot and nominal p-value distribution](../../data/interim/geo/GSE138614/bio-009/figures/fig03_primary_set5a_volcano_and_pvalues.png)

`fig03` shows the symmetric-to-upward-tilted volcano distribution (`BH FDR < 0.05` boundary around `-log10(p) ~ 2.15`) and a well-calibrated nominal p-value histogram with enrichment near `0` and an approximately uniform null baseline from `0.4` to `1.0` (~`430–550` genes per `0.025` bin), indicating neither extreme p-value deflation nor catastrophic anti-conservative inflation.

> **BH FDR Caveat under Small-N (`df = 6`)**: Empirical Bayes moderation (`df_prior = 5.52` added to `df = 6`) stabilizes per-gene variance estimates, but the contrast still relies on `7` paired donors. `BH FDR < 0.05` controls expected false-discovery proportion under model assumptions; it is **not** a substitute for independent-cohort replication, and observed `log2FC` magnitudes among significant hits are accompanied by nontrivial donor-to-donor interval widths (`~0.4–1.2` log2 units).

### Top Upregulated Exploratory Candidates (`Set_5a`, Ranked by `BH adj_p_value`, Then `|t|`)

| GeneID | Symbol | Type | `log2FC` (`95% CI`) | `AveExpr` | `t` | Nominal `p` | `BH FDR` | `LODO` Sign / `FDR<0.05` | `QLF FDR` (`log2FC`) | `EW FDR` | `Set_5b FDR` |
|---:|---|---|---|---:|---:|---:|---:|---|---|---:|---:|
| `4121` | `MAN1A1` | protein-coding | `+1.213` (`0.964, 1.463`) | `4.435` | `10.659` | `2.58e-7` | `0.00148` | Stable / `7/7` | `0.00140` (`+1.215`) | `0.01180` | `0.00772` |
| `100505702` | `LINC01094` | ncRNA | `+1.716` (`1.353, 2.079`) | `5.108` | `10.342` | `3.55e-7` | `0.00148` | Stable / `7/7` | `0.00140` (`+1.714`) | `0.01180` | `0.00772` |
| `8714` | `ABCC3` | protein-coding | `+1.950` (`1.529, 2.370`) | `1.914` | `10.155` | `4.30e-7` | `0.00148` | Stable / `7/7` | `0.00140` (`+2.000`) | `0.01184` | `0.01526` |
| `347902` | `AMIGO2` | protein-coding | `+1.650` (`1.295, 2.006`) | `1.628` | `10.151` | `4.31e-7` | `0.00148` | Stable / `7/7` | `0.00140` (`+1.670`) | `0.01180` | `0.00772` |
| `3117` | `HLA-DQA1` | protein-coding | `+1.322` (`1.034, 1.610`) | `2.004` | `10.060` | `4.74e-7` | `0.00148` | Stable / `7/7` | `0.00140` (`+1.356`) | `0.01180` | `0.01369` |
| `4853` | `NOTCH2` | protein-coding | `+0.931` (`0.728, 1.133`) | `7.080` | `10.047` | `4.80e-7` | `0.00148` | Stable / `7/7` | `0.00140` (`+0.932`) | `0.01184` | `0.01643` |
| `4973` | `OLR1` | protein-coding | `+1.160` (`0.901, 1.419`) | `4.716` | `9.805` | `6.19e-7` | `0.00148` | Stable / `7/7` | `0.00140` (`+1.138`) | `0.01184` | `0.00772` |
| `9244` | `CRLF1` | protein-coding | `+2.173` (`1.683, 2.663`) | `2.357` | `9.701` | `6.91e-7` | `0.00148` | Stable / `7/7` | `0.00140` (`+2.183`) | `0.01184` | **`0.06592`** |
| `3505` | `IGHGP` | pseudo | `+2.759` (`2.141, 3.378`) | `2.653` | `9.783` | `7.09e-7` | `0.00148` | Stable / `7/7` | `0.00140` (`+2.886`) | `0.01203` | `0.01065` |
| `101927414` | `LOC101927414` | ncRNA | `+1.436` (`1.100, 1.771`) | `-0.895` | `9.365` | `9.94e-7` | `0.00148` | Stable / `7/7` | `0.00140` (`+1.471`) | `0.01188` | `0.00772` |
| `100505875` | `LINC01088` | ncRNA | `+1.361` (`1.042, 1.680`) | `2.718` | `9.344` | `1.02e-6` | `0.00148` | Stable / `7/7` | `0.00140` (`+1.401`) | `0.01184` | `0.00772` |
| `8076` | `MFAP5` | protein-coding | `+1.815` (`1.389, 2.240`) | `-1.023` | `9.336` | `1.03e-6` | `0.00148` | Stable / `7/7` | `0.00140` (`+1.863`) | `0.01445` | `0.00929` |

### Top Downregulated Exploratory Candidates (`Set_5a`, Ranked by `BH adj_p_value`, Then `|t|`)

| GeneID | Symbol | Type | `log2FC` (`95% CI`) | `AveExpr` | `t` | Nominal `p` | `BH FDR` | `LODO` Sign / `FDR<0.05` | `QLF FDR` (`log2FC`) | `EW FDR` | `Set_5b FDR` |
|---:|---|---|---|---:|---:|---:|---:|---|---|---:|---:|
| `57185` | `NIPAL3` | protein-coding | `-1.088` (`-1.354, -0.821`) | `7.650` | `-8.939` | `1.52e-6` | `0.00148` | Stable / `7/7` | `0.00140` (`-1.085`) | `0.01184` | `0.00772` |
| `2065` | `ERBB3` | protein-coding | `-1.165` (`-1.451, -0.880`) | `7.331` | `-8.926` | `1.54e-6` | `0.00148` | Stable / `7/7` | `0.00140` (`-1.160`) | `0.01203` | `0.00772` |
| `4155` | `MBP` | protein-coding | `-1.219` (`-1.518, -0.920`) | `13.786` | `-8.919` | `1.56e-6` | `0.00148` | Stable / `7/7` | `0.00140` (`-1.214`) | `0.01184` | `0.00772` |
| `5158` | `PDE6B` | protein-coding | `-0.918` (`-1.149, -0.687`) | `5.407` | `-8.705` | `1.97e-6` | `0.00148` | Stable / `7/7` | `0.00140` (`-0.909`) | `0.01184` | `0.00808` |
| `9745` | `ZNF536` | protein-coding | `-1.134` (`-1.422, -0.846`) | `6.987` | `-8.619` | `2.18e-6` | `0.00148` | Stable / `7/7` | `0.00140` (`-1.130`) | `0.01203` | `0.00772` |
| `100507336` | `LOC100507336` | ncRNA | `-0.912` (`-1.144, -0.680`) | `4.098` | `-8.598` | `2.23e-6` | `0.00148` | Stable / `7/7` | `0.00140` (`-0.902`) | `0.01429` | `0.00806` |
| `54820` | `NDE1` | protein-coding | `-0.885` (`-1.115, -0.655`) | `5.909` | `-8.410` | `2.77e-6` | `0.00148` | Stable / `7/7` | `0.00140` (`-0.881`) | `0.01184` | `0.00921` |
| `10382` | `TUBB4A` | protein-coding | `-1.057` (`-1.332, -0.781`) | `8.146` | `-8.399` | `2.80e-6` | `0.00148` | Stable / `7/7` | `0.00140` (`-1.056`) | `0.01216` | `0.01091` |
| `107984874` | `LOC107984874` | ncRNA | `-1.278` (`-1.615, -0.941`) | `4.222` | `-8.298` | `3.15e-6` | `0.00148` | Stable / `7/7` | `0.00140` (`-1.263`) | `0.01184` | `0.01029` |
| `65108` | `MARCKSL1` | protein-coding | `-0.991` (`-1.254, -0.728`) | `7.028` | `-8.249` | `3.34e-6` | `0.00148` | Stable / `7/7` | `0.00140` (`-0.990`) | `0.01184` | `0.00790` |
| `1267` | `CNP` | protein-coding | `-1.223` (`-1.548, -0.898`) | `9.723` | `-8.228` | `3.42e-6` | `0.00148` | Stable / `7/7` | `0.00140` (`-1.212`) | `0.01583` | `0.00772` |
| `5414` | `SEPTIN4` | protein-coding | `-1.036` (`-1.313, -0.760`) | `8.957` | `-8.211` | `3.50e-6` | `0.00148` | Stable / `7/7` | `0.00140` (`-1.033`) | `0.01203` | `0.00772` |

*(Values above are quoted directly from `Set_5a_combined_conservative_rrna90_de.csv` and linked sensitivity/cross-check outputs; `QLF` and `EW` denote `Set_5a_edgeR_QLF` and `Set_5a_equal_sample_weighted`. Note tied `BH FDR` plateaus at `0.00148` reflect monotonic adjustment across the top nominal p-values in `df_total ~ 11.5`.)*

Descriptive observation only: downregulated candidates include established white-matter/oligodendrocyte-lineage transcripts (`MBP`, `CNP`, `ERBB3`, `TUBB4A`, `SEPTIN4`, `ZNF536`), while upregulated candidates include immune/antigen-presentation (`HLA-DQA1`), secretory/immunoglobulin (`IGHGP`), lipid/stress/signaling (`OLR1`, `ABCC3`, `NOTCH2`, `MAN1A1`, `CRLF1`, `AMIGO2`), and long non-coding transcripts (`LINC01094`, `LINC01088`). Formal gene-set testing is deferred to a later ticket.

---

## 6. Cross-Method Concordance, Governance Sensitivity, LODO & Stage Pooling

### Complete Model & Scenario Comparison Matrix

| Comparison ID | Donors / Samples | Design Rank / `df` | Tested Genes | `FDR<0.05` (`<0.10`) | Overlap w/ `Set_5a` `FDR<0.05` (Jaccard) | `log2FC` Pearson `r` (Spearman `rho`) vs `Set_5a` | Sign Concordance (`Set_5a` `FDR<0.05`) |
|---|---|---|---:|---:|---:|---:|---:|
| **`Set_5a_combined_conservative_rrna90` (Primary)** | `7` / `48` | `8` / `6` | `29,054` | **`4,124`** (`5,765`) | `4,124` (`1.0000`) | `1.00000` (`1.00000`) | `1.00000` |
| **`Set_5a_edgeR_QLF` (Cross-Check)** | `7` / `48` | `8` / NB QLF | `29,054` | `5,330` (`7,289`) | `4,104` (`0.7671`) | `0.98870` (`0.99531`) | `1.00000` |
| **`Set_5a_equal_sample_weighted` (Sensitivity A)** | `7` / `48` | `8` / `6` | `29,054` | `3,457` (`5,726`) | `2,872` (`0.6099`) | `0.94565` (`0.95001`) | `1.00000` |
| **`Set_5b_combined_conservative_rrna50` (Strict QC)** | `7` / `44` | `8` / `6` | `29,117` | `1,655` (`2,933`) | `1,646` (`0.3983`) | `0.98183` (`0.97329`) | `1.00000` |
| **`Set_5b_edgeR_QLF`** | `7` / `44` | `8` / NB QLF | `29,117` | `3,379` (`5,164`) | `2,896` (`0.6286`) | `0.96997` (`0.96253`) | `1.00000` |
| `Set_1_all_paired_flags_retained` | `7` / `58` | `8` / `6` | `29,747` | `3,564` (`5,054`) | `2,874` (`0.5970`) | `0.92215` (`0.91454`) | `0.99782` |
| `Set_2a_strict_tech_rrna90_or_lt3m` | `7` / `52` | `8` / `6` | `29,719` | `3,498` (`5,018`) | `2,856` (`0.5992`) | `0.92375` (`0.91649`) | `0.99758` |
| `Set_2b_strict_tech_rrna50_or_lt5m` | `7` / `47` | `8` / `6` | `29,720` | `2,961` (`4,348`) | `2,441` (`0.5256`) | `0.89601` (`0.88089`) | `0.99612` |
| `Set_3_identity_uncertainty_sensitivity` | `7` / `53` | `8` / `6` | `29,485` | `4,510` (`6,154`) | `3,416` (`0.6547`) | `0.95977` (`0.94369`) | `1.00000` |
| `Set_4_near_duplicate_sensitivity` | `7` / `57` | `8` / `6` | `29,566` | `3,051` (`4,473`) | `3,000` (`0.7186`) | `0.96841` (`0.97543`) | `0.99855` |
| `Set_5a_excl_RL` (Stage Subset) | `7` / `46` | `8` / `6` | `29,069` | `4,139` (`5,779`) | `4,084` (`0.9773`) | `0.99939` (`0.99933`) | `1.00000` |
| `Set_5a_AL_CA_only` (Stage Subset) | `6` (`-MS9`) / `37` | `7` / `5` | `28,984` | `2,445` (`3,960`) | `2,420` (`0.5833`) | `0.98207` (`0.97762`) | `1.00000` |

![Cross-method and cross-scenario concordance](../../data/interim/geo/GSE138614/bio-009/figures/fig04_sensitivity_and_method_concordance.png)

### Key Sensitivity Findings

1. **`voomLmFit` vs `edgeR` QLF**: In `Set_5a`, `edgeR::glmQLFit(robust = TRUE)` estimated `common_dispersion = 0.06980`, `tagwise_dispersion_median = 0.06331`, `ql_df_prior_median = 5.9009`, and identified `5,330` genes at `FDR < 0.05` (`Set_5b`: `common_dispersion = 0.08953`, `3,379` genes). Nearly every `voomLmFit` `FDR < 0.05` hit (`4,104 / 4,124 = 99.5%`) is also `FDR < 0.05` in `edgeR` QLF with `r = 0.9887` (`fig04` left panel), confirming that primary hits are not an artifact of voom vs negative-binomial dispersion parameterization.
2. **Strict Technical Threshold (`Set_5b`, `rRNA <= 50%`)**: Dropping the `4` samples with `50.5%–74.9%` `rRNA` keeps global effect sizes highly aligned (`r = 0.98183`, `100%` sign agreement on primary `FDR < 0.05`), but shrinks `FDR < 0.05` count by `60%` (`4,124 -> 1,655`), shifting borderline-power genes like `CRLF1` (`log2FC +2.173 -> +1.777`, `FDR 0.00148 -> 0.06592`) and `PLTP` (`log2FC +1.035 -> +0.850`, `FDR 0.00148 -> 0.08843`) just outside `0.05`. Notice that `MS1` drops from `2` focal samples to a single sample (`MS1_Sample_71`) in `Set_5b`, increasing within-donor variance and library-size imbalance (`MS1__Focal_Lesion` shrinks from `33.74M` to `12.22M`).
3. **Why Flagged Samples Cannot Simply Be Kept (`Set_1`, `Set_2a`, `Set_2b`, `Set_4`)**: Whenever `MS1_Sample_76` (`r = 0.998` triplicate with `MS10_Sample_73` & `MS2_Sample_78`) or sex-discordant `NAWM` samples (`MS8_Sample_30`, `MS3_Sample_31`) are retained, `log2FC` correlations drop to `0.896–0.968` and specific genes undergo dramatic **sign reversals**:
   - `SLC5A7` (`60482`): `Set_5a log2FC = +2.575 (FDR = 0.00148)` flips to **`-0.569` (`FDR = 0.6852`)** in `Set_1`, **`-0.571` (`FDR = 0.6769`)** in `Set_2a`, **`-0.764` (`FDR = 0.6511`)** in `Set_2b`, and **`-0.267` (`FDR = 0.8922`)** in `Set_4`.
   - `Set_4` also flips `PAX3` (`5077`: `+2.163 -> -0.490`) and `IRX2` (`153572`: `+2.027 -> -0.697`).
   By contrast, `Set_3` (excluding identity-uncertain samples while keeping high-rRNA samples) had `0` sign flips (`r = 0.9598`, `100%` sign agreement on primary `FDR < 0.05`), pinpointing **identity/triplicate anomalies** rather than `>90%` low-depth libraries alone as the primary source of sign inversion in raw pseudobulk sums.
4. **Equal-Sample-Weighting Sensitivity (`Set_5a_equal_sample_weighted`)**: Because raw-count pseudobulk implicitly weights donor arms roughly proportionally to summed sequencing depth / sample count (`MS6__Focal = 8` samples / `174.7M` vs `MS1__Focal = 2` samples / `33.7M`), equal-sample-weighted `log2-CPM` donor-arm averaging checks depth/sample-imbalance dominance. Direction agreement on all `4,124` primary `FDR < 0.05` genes is **`100.0%`** (`rho = 0.95001`), with `2,872 / 4,124` (`69.6%`) remaining `FDR < 0.05`, though noisy lower-count/donor-heterogeneous hits weaken (e.g., `SLC5A7`: `FDR 0.00148 -> 0.05957`, `TMEM176A`: `+1.119 -> +0.570`, `FDR 0.00262 -> 0.49416`).
5. **Lesion-Stage Pooling Checks (`Set_5a_excl_RL` & `Set_5a_AL_CA_only`)**:
   - Dropping the `2` remyelinating (`RL`) samples (`MS6` retains `6` other focal samples) leaves `7` paired donors intact and is nearly indistinguishable from `Set_5a` (`4,139` `FDR < 0.05`, `log2FC r = 0.99939`, Jaccard `0.9773`, `0` sign flips).
   - Restricting strictly to active (`AL`) and chronic active (`CA`) lesions drops inactive (`IL`) lesions, eliminating **`MS9` entirely** (`6` donors, `df = 5`, `37` samples). Global effect sizes remain tightly correlated (`r = 0.98207`, `100%` primary `FDR < 0.05` direction match), while `FDR < 0.05` drops to `2,445` (`TREM2`: `log2FC +0.832 -> +0.695`, `FDR 0.00534 -> 0.06401`), reflecting both reduced `df` (`6 -> 5`) and genuine stage-contribution differences between `IL` (`MS9`-dominated) vs `AL/CA`.

### 7-Fold Leave-One-Donor-Out (`LODO`) Robustness

| Dropped Donor | Remaining Donors | `df` | Tested Genes | `FDR < 0.05` | `FDR < 0.10` | R Warnings |
|---|---|---:|---:|---:|---:|---|
| `MS1` (`AL:2`) | `6` | `5` | `29,217` | `4,939` | `7,056` | `[]` |
| `MS3` (`CA:3`) | `6` | `5` | `28,848` | `3,490` | `5,236` | `[]` |
| `MS4` (`AL:2; CA:3; IL:1`, `NAWM:1`) | `6` | `5` | `28,829` | `2,923` | `4,368` | `[]` |
| `MS5` (`AL:2`) | `6` | `5` | `28,352` | **`5,259`** | `7,168` | `[]` |
| `MS6` (`AL:4; CA:1; IL:1; RL:2`) | `6` | `5` | `28,689` | `2,414` | `3,911` | `[]` |
| `MS8` (`CA:4`) | `6` | `5` | `28,877` | **`2,181`** | `3,643` | `[]` |
| `MS9` (`IL:6`, `NAWM:1`) | `6` | `5` | `28,905` | `2,747` | `4,186` | `[]` |

Across all `4,124` primary `Set_5a` `FDR < 0.05` genes:
- **`4,105 / 4,124` (`99.54%`)** maintain an identical `log2FC` sign across **all `7` LODO folds**.
- **`3,286 / 4,124` (`79.68%`)** maintain `LODO max(adj_p_value) < 0.10`.
- **`2,016 / 4,124` (`48.88%`)** maintain `BH FDR < 0.05` in **every single LODO fold** (`7/7`). Dropping `MS8` or `MS6` causes the steepest reduction (`2,181` and `2,414`), whereas dropping `MS5` or `MS1` increases discovered `FDR < 0.05` counts (`5,259` and `4,939`), underscoring donor-to-donor heterogeneity (`df = 5` to `6`) in lesion composition and effect strength.

---

## 7. Honest Limitations & Unresolved Risks

1. **Very Small Donor Sample Size (`n = 7`, `df = 6`)**: Only `7` progressive-MS donors form paired contrasts. Statistical power for moderate effects and gene-by-gene heterogeneity is severely constrained; negative results (`FDR >= 0.05`) do not imply absence of biological differences.
2. **Single-Sample Donor Arms & Sample-Count Imbalance**: In `Set_5a`, `MS4` (`NAWM = 1`) and `MS9` (`NAWM = 1`) have zero tissue-block replication in their reference state (`MS1` joins them at `Focal = 1` in `Set_5b`). Conversely, `MS6__Focal_Lesion` aggregates `8` samples (`174.7M` counts). Donor-level paired comparisons absorb baseline donor variation, but precision varies across donor arms.
3. **Pooled Lesion-Stage Heterogeneity (`Focal_Lesion`)**: Pooling `AL`, `CA`, `IL`, and `RL` yields a composite focal lesion estimand that differs across donors (`MS1`/`MS5` only `AL`, `MS3`/`MS8` only `CA`, `MS9` only `IL`, `MS4`/`MS6` mixed). Stage-specific pathways (`RL` vs `IL` vs `AL/CA`) cannot be cleanly unconfounded from donor identity here.
4. **Unmeasured Clinical/Pathological Covariates**: Disease duration, treatment history, `PMI`, `RIN`, exact white-matter sub-region, and histological macrophage/demyelination scoring are missing or unlinked at sample level in GEO metadata.
5. **Unresolved Sample-Ordering / Processing-Wave Hypothesis**: As documented in `BIO-003`/`BIO-008`, `Sample_1..63` vs `Sample_64..98` metadata/depth/sex-discordant patterns suggest potential processing waves, yet neither flow-cell/extraction batch covariates nor `FASTQ` read headers exist in the acquired count table; no `sva`/ComBat batch correction was applied in `BIO-009` to avoid distorting the `7`-donor paired contrast.
6. **No Independent Replication Cohort**: All discoveries come strictly from one UK MS Society Tissue Bank bulk cohort (`GSE138614`); `GSE279181` shares overlapping UKMSTB donors and uses a different spatial modality (`Visium`), so `BIO-009` provides zero independent replication.

---

## 8. Readiness Assessment for Downstream Work (`BIO-010` Go/No-Go)

**Assessment**: **`GO WITH EXPLICIT EXPLORATORY RESTRICTIONS`** for downstream ranked exploratory pathway enrichment (`BIO-010`).

Rationale supported by observed metrics:
- The primary `Set_5a` paired pseudobulk model is statistically clean (`rank = 8`, `df = 6`, `0` warnings, flat nominal null p-value tail, tight `TMM` scaling `0.902–1.158`, coherent `PC1` paired shift across all `7` donors) and yields a consistent genome-wide ranking statistic (`t` / signed `-log10(p)` / moderated `log2FC`) across `voomLmFit`, `edgeR::glmQLFTest` (`rho = 0.995`), `Set_5b` (`rho = 0.973`), and equal-sample weighting (`rho = 0.950`).
- **Mandatory Conditions for `BIO-010`**:
  1. Perform enrichment (`fgsea` ranked by moderated `t` or directional statistic; plus sensitivity overlap checks) **strictly as exploratory hypothesis generation** alongside `Set_5b` and `Set_5a_AL_CA_only` stability checks — never claiming confirmatory pathway proof.
  2. Restrict gene-universe mapping strictly to the `29,054` tested `Strategy C` features (not the whole genome).
  3. Require explicit owner review of `docs/datasets/gse138614-preprocessing-policy-proposal.v0.1.yaml` and `docs/analysis/bio-009-analysis-specification.yaml` prior to freezing a formal project-wide policy or making cross-modality claims with `GSE279181`.

---

## 9. Reproducible Execution Commands & Generated Artifacts

### Verification & Execution Commands

```powershell
# Verify immutable raw acquisitions (5/5 PASS)
uv run python scripts/acquire_gse138614.py --verify-only

# Lint & Python unit/contract tests
uv run ruff check src tests scripts
uv run pytest -v

# R / Bioconductor statistical unit tests
Rscript analysis/tests/testthat.R

# Reproduce full BIO-009 analysis pipeline
uv run python scripts/run_bio009_gse138614_de.py
```

### Artifact Inventory

- **Specification (frozen proposal)**: `docs/analysis/bio-009-analysis-specification.yaml`
- **Python modules & CLI**: `src/biodiscovery/bio009_de.py`, `scripts/run_bio09_gse138614_de.py`, `tests/test_bio009_de.py`
- **R modules, runner & tests**: `analysis/R/bio009_de_functions.R`, `analysis/scripts/run_bio09_paired_de.R`, `analysis/tests/testthat/test-bio009-de.R`
- **Exploratory analysis report**: `docs/analysis/gse138614-exploratory-de-analysis.md`
- **Machine-readable outputs & figures (`data/interim/geo/GSE138614/bio-009/`, gitignored, `60` files)**:
  - Provenance & session: `run_manifest.json`, `r_session_info.txt`, `r_model_diagnostics.json`, `cross_scenario_comparison.json`
  - Sample/feature/QC tables: `sample_to_donor_manifest.csv`, `feature_universe_manifest.csv`, `pseudobulk_donor_state_metadata.csv`, `tmm_normalization_factors.csv`, `voom_mean_variance_set5a.csv`
  - `19` DE result tables (`Parquet` + `CSV` under `de_results/`): `Set_5a_combined_conservative_rrna90`, `Set_5a_combined_conservative_rrna90_edger_qlf`, `Set_5a_equal_sample_weighted`, `Set_5a_lodo_drop_{MS1,MS3,MS4,MS5,MS6,MS8,MS9}`, `Set_5b_combined_conservative_rrna50`, `Set_5b_combined_conservative_rrna50_edger_qlf`, `Set_1_all_paired_flags_retained`, `Set_2a_strict_tech_rrna90_or_lt3m`, `Set_2b_strict_tech_rrna50_or_lt5m`, `Set_3_identity_uncertainty_sensitivity`, `Set_4_near_duplicate_sensitivity`, `Set_5a_excl_RL`, `Set_5a_AL_CA_only`
  - `4` diagnostic PNG plots (`figures/fig01..fig04.png`)
