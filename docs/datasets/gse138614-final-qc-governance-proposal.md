# BIO-008.2 — GSE138614 Annotation Audit, QC Threshold Robustness & Final Governance Specification

- **Ticket**: `BIO-008.2`
- **Dataset**: GEO `GSE138614` (`PRJNA576840`, Elkjaer et al., 2019, *Acta Neuropathologica Communications* 7:207)
- **Status**: Complete — **Proposed Specification Only (Awaiting Owner Review & Approval Before BIO-009)**
- **Proposed Policy File (INACTIVE)**: `data/interim/geo/GSE138614/qc-governance-final/gse138614-preprocessing-policy-proposal.v0.1.yaml` (`policy_version: 0.1.0-proposal`, `activated: false`, `consumable_by_pipeline: false`)
- **Strict Scope Boundaries**: Zero differential expression, pathway enrichment, batch correction, automatic sample exclusions, donor/sex/GSM reassignments, feature merging/summing, or FASTQ downloads were performed.

---

## Executive Summary & Owner Decision Checklist

This document resolves the remaining technical and governance decision gaps from [gse138614-qc-governance-audit.md](gse138614-qc-governance-audit.md) (`BIO-008.1`) so the project owner can approve or amend an explicit, auditable preprocessing specification prior to `BIO-009`:

1. **Full Audit of All `1,610` Non-Active (`Status != "active"`) NCBI Features**:
   - All `1,610` non-active features (`1,317` `discontinued`, `293` `secondary`) carry `100%` empty `GeneType`, `100%` empty `EnsemblGeneID`, `100%` empty `Synonyms`, and `100%` empty GO annotations (`GOFunctionID`, `GOProcessID`, `GOComponentID`), accounting for `60,810,012` raw counts (`1.6804%` of all `3,618,864,619` raw NCBI counts).
   - Over **`85.69%`** of non-active counts come from `secondary` features with an active replacement GeneID already present in NCBI (`274` features; `38,624,187` counts; **`63.52%`**) plus `1` discontinued locus physically overlapping nuclear rDNA (`LOC112268284`; `13,484,805` counts; **`22.18%`**), and **`1,060 / 1,610` (`65.8%`)** either replace or overlap an active NCBI gene.
   - **Independent check of the two BIO-008.1 examples confirms distinct mechanisms**: `LOC112268284` (`discontinued`, `NC_000021.9:8399188-8404720`) physically overlaps `RNA45SN3`/`RNA28SN3` (`3,156 bp`, `Spearman = 0.977–0.988`), acting as nuclear rRNA spillover; whereas `LOC107987206` (`secondary`, `"replaced by ID 6029"`) is an obsolete GeneID for active scRNA `RN7SL1` (`GeneID 6029`, **NOT** rRNA) exhibiting exact double-counting (`Pearson = 1.000000`, `Spearman = 1.000000`, `36,790,695` vs `36,790,103`).
   - **Policy decision**: **Strategy C** (`Status == "active"` AND `GeneType != "rRNA"` -> `37,727` features) is strongly preferable over a narrow selective rule (`Strategy C_narrow`, `39,062` features). Strategy C yields nearly identical TMM normalization factors (`Spearman = 0.999277`, `max/min = 1.702x` vs `1.697x`) while cleanly eliminating `785` unannotated discontinued loci overlapping active genes and removing `0.24%` of cohort counts that cannot enter pathway enrichment or Ensembl mapping. Zero features are summed or merged.

2. **Sex-Marker Threshold Robustness (`13` Perturbation Regimes Across `98` Samples)**:
   - Historical `BIO-008.1` outputs are preserved verbatim (`reproduced_P0_observation` matches `100%`, `98/98`).
   - **Explicit epistemic limit**: All baseline cutoffs (`XIST <= 4.5` vs `>= 8.0`, `Y6_mean >= 3.5` vs `<= 1.2`, `100k`/`500k` non-rRNA floor) are **Dataset-derived descriptive flags** anchored to the cohort's bimodal gap, **not** externally validated universal standards or proof of biological donor identity.
   - Across `13` threshold, depth, and dual-matrix perturbations: **`70`** samples are `invariant_consistent`, **`7`** are `invariant_discordant` (`5/5` `C5`, `MS8_Sample_30`, `MS3_Sample_31`), **`1`** is `invariant_inconclusive` (mixed `MS4_Sample_52` at `XIST = 6.11`, `Y6_mean = 5.33`), **`1`** is `invariant_insufficient` (`MS4_Sample_21`), **`7`** are `depth_sensitive` (`MS3_Sample_27, MS4_Sample_29, MS6_Sample_38, MS10_Sample_79, MS3_Sample_81, MS7_Sample_82, MS9_Sample_83` — all `>96.6%` rRNA collapse), and **`12`** are `threshold_sensitive` (`9` high-XIST males at `XIST = 3.18–4.21` flipping only when tightening `male_xist_max` from `4.5` to `3.0–3.5`, plus `C2_Sample_32` and `MS2_Sample_80`).

3. **Sample-Governance Decision Matrix (`36` Flagged Samples of `98`)**:
   - `retain_candidate`: **`62`** | `retain_with_qc_flag`: **`13`** (`4` `50%–75%` rRNA paired samples + `9` clean `C2`/`C3` control samples with order-inferred bank IDs) | `exclude_from_primary_pending_owner_approval`: **`20`** (`1` omitted NCBI, `10` `>90%` rRNA, `7` invariant sex-discordant, `2` dual triplicate + sex-discordant) | `identity_unresolved`: **`2`** (`MS4_Sample_52`, `C2_Sample_32`) | `possible_duplicate_pending_review`: **`1`** (`MS1_Sample_76`). Zero donor, sex, or GSM reassignments applied.

4. **Paired Cohort Sensitivity Sets & Author Concordance Design**:
   - Across `7` defined sensitivity sets (`Set_1`, `Set_2a`, `Set_2b`, `Set_3`, `Set_4`, `Set_5a`, `Set_5b`), all `7/7` progressive MS donors remain formally paired, **but without NAWM/focal redundancy** in `MS4` (`1` NAWM in `Set_2b/3/5a/5b`), `MS9` (`1` NAWM in all sets), and `MS1` (`1` focal in `Set_5b`). These are **exploratory sensitivity sets only** (`n = 7` donors), not confirmatory populations.
   - Author matrix technical concordance is restricted strictly to `strongly_supported` samples (`94/98` overall; `48/48` in `Set_5a`; `44/44` in `Set_5b`) across **`26,158`** 1:1 matched Strategy C active non-rRNA genes (`26,178` BIO-008 1:1 minus `17` 5S + `3` 5.8S nuclear rRNA), excluding the ambiguous `73/76/78` triplet and `G58-21` (`GSM4114316`). Author agreement tests **quantification-pipeline technical concordance only**, never independent validation.

---

## 1. Preconditions & Immutability Verification

- **Git state**: Branch `feat/bio-002-ms-research-question`, HEAD `e4a484193eca11161d5a2affb3110852e75193da`, `0` staged files, `origin` = `https://github.com/thiago-terceiro/bio-discovery.git`.
- **Raw data & gzip verification**: `acquire_gse138614.py --verify-only` passed `5/5`, and streaming `gzip.open` read verification succeeded cleanly on all five `.gz` files in `data/raw/geo/GSE138614/original/`.
- **Upstream preservation**: All `13` upstream BIO-002..BIO-008.1 docs and manifest, all `22` files in `data/interim/geo/GSE138614/reconciliation/`, and all `12` files in `data/interim/geo/GSE138614/qc-governance/` were verified unmodified by SHA-256 before and after execution.

---

## 2. Full Audit of All `1,610` Non-Active Annotation Features

Artifacts: `non_active_feature_audit.csv` (`1,610` rows), `non_active_overlap_and_replacement_evidence.csv` (`1,065` rows), `non_active_feature_audit_summary.json`.

### 2.1 Breakdown by Status, Annotation Completeness, and Overlap/Replacement Category

Every row in `Human.GRCh38.p13.annot.tsv.gz` (`39,376` features) matches `GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz` 1:1 (`37,766` `active`, `1,317` `discontinued`, `293` `secondary`). Across all **`1,610`** `Status != "active"` rows:
- **`1,610 / 1,610` (`100%`)** have empty `GeneType`, empty `EnsemblGeneID`, empty `Synonyms`, and empty `GOFunctionID` / `GOProcessID` / `GOComponentID`.
- **`1,605 / 1,610`** carry nonzero counts (`5` zero-count rows), totaling **`60,810,012` counts (`1.6804%` of all raw NCBI counts)**.
- **`1,060 / 1,610` (`65.8%`)** duplicate or physically overlap an active NCBI gene (`933` coordinate overlaps [`289` same-strand, `1` active rRNA overlap] and `274` with an active replacement GeneID in NCBI).

| Non-Active Category | Features | Raw Counts | % of Non-Active Counts | % of Raw NCBI Counts | Zero-Count Features | Features `>= 100k` Counts | Evidence Summary |
|---|---:|---:|---:|---:|---:|---:|---|
| `secondary_replacement_in_ncbi` | 274 | 38,624,187 | 63.5162% | 1.0673% | 1 | 3 | `Status=secondary`, `Description="replaced by ID <X>"` where active `<X>` is in NCBI matrix |
| `discontinued_overlaps_active_rrna` | 1 | 13,484,805 | 22.1753% | 0.3726% | 0 | 1 | `LOC112268284` (`112268284`) on `NC_000021.9` overlapping `RNA45SN3`/`RNA28SN3` |
| `discontinued_overlaps_active_non_rrna` | 777 | 6,382,786 | 10.4963% | 0.1764% | 2 | 9 | `Status=discontinued` physically overlapping active GRCh38.p13 gene coordinates |
| `discontinued_no_active_overlap` | 539 | 2,228,835 | 3.6652% | 0.0616% | 2 | 4 | `Status=discontinued`, isolated coordinates, 0 Ensembl/GO/GeneType annotation |
| `secondary_replacement_not_in_ncbi` | 19 | 89,399 | 0.1470% | 0.0025% | 0 | 0 | `Status=secondary`, replacement GeneID absent from the `39,376`-row NCBI matrix |
| **Total Non-Active (`Status != "active"`)** | **1,610** | **60,810,012** | **100.0000%** | **1.6804%** | **5** | **17** | `1,317` `discontinued` (`22.10M`) + `293` `secondary` (`38.71M`) |

### 2.2 Independent Investigation of the Two BIO-008.1 Examples

1. **`LOC112268284` (`GeneID 112268284`) vs. `RNA45SN3` (`109910379`) & `RNA28SN3` (`109910382`)**:
   - **Annotation & Coordinates**: `Status = discontinued`, `GeneType = NA`, `Orientation = negative`, `Length = 1,689 bp`, `NC_000021.9:8399188–8404720`. Physically overlaps active `RNA45SN3` (`8389035–8402343`, **`3,156 bp` / `57.04%` span overlap**, opposite strand) and `RNA28SN3` (`8396926–8401980`).
   - **Empirical Count Behavior**: `13,484,805` total counts (`max = 1,121,621`, `97/97` nonzero); correlates with `RNA45SN3` at `Pearson = 0.922767` / `Spearman = 0.977317` and with `RNA28SN3` at `Pearson = 0.915123` / `Spearman = 0.987929`.
   - **Distinct Exclusion Rationale**: `LOC112268284` is an obsolete discontinued gene model situated inside the chr21 nuclear rDNA repeat unit. In libraries with Ribo-Zero failure, nuclear rRNA fragments spill into its interval, causing Strategy B (rRNA-only removal) to retain `TMM max/min = 9.46x` distortion (`0.1373–1.2987`).

2. **`LOC107987206` (`GeneID 107987206`) vs. `RN7SL1` (`GeneID 6029`)**:
   - **Annotation & Coordinates**: `Status = secondary`, `Description = "replaced by ID 6029"`, `Orientation = positive`, `Length = 1,114 bp`, `NC_000014.9:49586552–49588254`. Overlaps active `RN7SL1` (`GeneType = scRNA`, signal-recognition particle 7SL RNA — **NOT ribosomal RNA**) on the same strand (`100%` of span) and `RPS29` (`6235`).
   - **Empirical Count Behavior**: `36,790,695` total counts vs `RN7SL1` `36,790,103` total counts (`Pearson = 1.000000`, `Spearman = 1.000000`, `max = 2,502,996`, `97/97` nonzero).
   - **Distinct Exclusion Rationale**: Unlike `LOC112268284` (rDNA spillover), `LOC107987206` is a literal double-counted obsolete GeneID for `RN7SL1` in NCBI's annotation release snapshot. It must be **excluded cleanly rather than summed/merged** onto `RN7SL1` (`6029` already carries the full active `RN7SL1` counts).

### 2.3 Quantitative Evaluation: Strategy C vs. Narrow Selective Policy (`Strategy C_narrow`)

| Filtering Policy | Retained Features | Excluded Features | Retained Raw Counts | TMM `min / max` | TMM `max/min` | MoR `max/min` | Unannotated Active-Overlaps Retained |
|---|---:|---:|---:|---|---:|---:|---:|
| **Strategy C (Primary Candidate)**: excl `39` rRNA + all `1,610` non-active | **37,727** | 1,649 | 2,512,975,344 | `0.7095 / 1.2079` | **1.702x** | 1034.41x | **0** |
| **Strategy C_narrow**: excl `39` rRNA + `LOC112268284` + `274` active secondary reps only | 39,062 | 314 | 2,521,676,364 | `0.7109 / 1.2067` | 1.697x | 1031.50x | **785** (`1,335` unannotated features, `8.70M` counts) |

- TMM scaling factors between Strategy C and `Strategy C_narrow` have **`Spearman = 0.999277`**.
- **Verdict**: **Strategy C (`37,727` active non-rRNA) is decisively preferable.** Retaining the `1,335` unannotated `discontinued`/unmapped `secondary` rows in `C_narrow` adds zero biological interpretability (`0%` `GeneType`, `EnsemblGeneID`, or GO metadata), keeps `785` obsolete models that physically overlap active genes, and leaves normalization virtually unchanged (`r = 0.9993`).

---

## 3. Sex-Marker Threshold Robustness Audit

Artifacts: `sex_marker_threshold_sensitivity.csv`, `sex_marker_sample_stability.csv`, `sex_marker_robustness_audit.json`.

### 3.1 Marker Panel, Dataset-Derived Thresholds & Cohort Distributions

All `10` markers map 1:1 across NCBI RefSeq and Author Ensembl (`NC_000023.11` chrX / non-PAR `NC_000024.10` chrY) with zero PAR_Y collision:
- **Primary diagnostic panel**: X-inactivation `XIST` (`7503` / `ENSG00000229807.10`) + `6` specific non-PAR chrY genes (`Y6`: `UTY` `7404`, `DDX3Y` `8653`, `KDM5D` `8284`, `RPS4Y1` `6192`, `ZFY` `7544`, `EIF1AY` `9086`).
- **Supporting markers (isolated from primary female Y-cap)**: `TSIX` (`9383`, antisense regulator) and `NLGN4Y` (`22829`) / `PCDH11Y` (`83259`), which exhibit `~1.7–1.8 log2-CPM` cross-mapping in unambiguous adult female brain from `NLGN4X` / `PCDH11X`.
- **Exact BIO-008.1 baseline cutoffs** *(Dataset-derived descriptive flags — NOT externally validated standards)*: `insufficient_data` if `ref_lib < 100,000` OR `(author_XIST_raw < 10 & author_Y6_sum < 15)`; `male_like` if `Y6_det >= 5/6`, `>= 4` after dropping top Y marker, `Y6_mean >= 3.5`, and `XIST <= 4.5`; `female_like` if `XIST >= 8.0`, `Y6_det <= 1/6`, and `Y6_mean <= 1.2`; opposite-sex `sex_marker_discordant` requires `ref_lib >= 500,000` plus raw support (`>= 4/6` Y markers `>= 10` reads or `XIST >= 100` reads).

| Published Sex Subset | `n` (NCBI) | `XIST log2-CPM` (Min / p05 / Med / p95 / Max) | `Y6_mean log2-CPM` (Min / p05 / Med / p95 / Max) |
|---|---:|---|---|
| **All Labeled `M`** (incl. discordant & mixed) | 54 | `0.222 / 0.510 / 1.480 / 4.879 / 10.720` | `0.009 / 4.107 / 5.433 / 5.972 / 6.174` |
| **Consistent `M` subset** | 50 | `0.222 / 0.479 / 1.453 / 3.752 / 4.214` | `4.508 / 4.961 / 5.467 / 5.983 / 6.174` |
| **All Labeled `F`** (incl. discordant & low-depth) | 43 | `0.496 / 0.835 / 10.383 / 10.801 / 10.976` | `0.000 / 0.020 / 0.222 / 5.900 / 6.118` |
| **Consistent `F` subset** | 32 | `9.873 / 10.204 / 10.567 / 10.819 / 10.976` | `0.000 / 0.019 / 0.159 / 0.716 / 1.193` |

*(Gap between consistent males and females: `XIST` `[4.214 .. 9.873]` = `5.66 log2-CPM` valley; `Y6_mean` `[1.193 .. 4.508]` = `3.32 log2-CPM` valley.)*

### 3.2 13-Regime Threshold & Depth Perturbation Table

| Regime | Perturbation Applied | Consistent | Discordant | Inconc. | Insuff. | Changed vs `P0` | Changed Samples |
|---|---|---:|---:|---:|---:|---:|---|
| `P0_baseline_bio008_1` | Exact BIO-008.1 baseline (`NCBI`) | 82 | 9 | 6 | 1 | 0 | *None (`100%` historical match)* |
| `P1_xist_male_tight_3_0` | `male_xist_max = 3.0` | 74 | 7 | 16 | 1 | **10** | `MS8_Sample_5, 9, 37, 49`, `MS6_Sample_47, 70, 72`, `MS1_Sample_76`, `MS10_Sample_73`, `MS2_Sample_78` (`XIST 3.18–4.21`) |
| `P2_xist_male_tight_3_5` | `male_xist_max = 3.5` | 76 | 9 | 12 | 1 | **6** | `MS8_Sample_5, 37, 49`, `MS6_Sample_47, 70, 72` (`XIST 3.69–4.21`) |
| `P3_xist_male_loose_5_5` | `male_xist_max = 5.5` | 82 | 9 | 6 | 1 | **0** | *None* |
| `P4_xist_female_tight_9_0` | `female_xist_min = 9.0` | 82 | 9 | 6 | 1 | **0** | *None* |
| `P5_xist_female_loose_7_0` | `female_xist_min = 7.0` | 82 | 9 | 6 | 1 | **0** | *None* |
| `P6_y6_mean_tight_4_0` | `male_y6_mean_min = 4.0`, `female_max = 1.0` | 81 | 9 | 7 | 1 | **1** | `MS2_Sample_80` (`Y6_mean = 1.193`, `97.2%` rRNA) |
| `P7_y6_mean_loose_3_0` | `male_y6_mean_min = 3.0`, `female_max = 1.8` | 83 | 9 | 5 | 1 | **1** | `C2_Sample_32` (`Y6_mean = 3.361`) |
| `P8_y6_det_relaxed_4of6` | `male_y6_det_min = 4`, `drop1 = 3` | 82 | 9 | 6 | 1 | **0** | *None* |
| `P9_depth_relaxed_200k` | `min_lib = 200k`, `raw_ge10 >= 2` | 82 | 11 | 4 | 1 | **2** | `MS10_Sample_79` (`211k`), `MS9_Sample_83` (`319k`) flip `inconclusive -> discordant` |
| `P10_depth_strict_1m` | `min_lib_insufficient = 1.0M`, `disc = 1.0M` | 79 | 9 | 2 | 8 | **7** | `MS3_Sample_27`, `MS4_Sample_29`, `MS6_Sample_38`, `MS10_Sample_79`, `MS3_Sample_81`, `MS7_Sample_82`, `MS9_Sample_83` (`<1M` non-rRNA) |
| `P11_depth_strict_2m` | `min_lib_insufficient = 1.0M`, `disc = 2.0M` | 79 | 9 | 2 | 8 | **7** | Same `7` `< 1M` samples |
| `P12_author_matrix_baseline` | Exact baseline evaluated on **Author** matrix | 82 | 9 | 5 | 2 | **3** | `C2_Sample_32` (`Y6_mean 3.79` vs `3.36`), `MS2_Sample_80` (`Y6_mean 1.44` vs `1.19`), `MS10_Sample_79` (`95,910 < 100k`) |

### 3.3 Sample-Level Stability & Depth Sensitivity Summary

- **Invariant across all `13` regimes (`79/98`)**:
  - `70` `invariant_consistent`
  - `7` **`invariant_discordant`** (`C5_Sample_8, 10, 13, 25, 33`, `MS8_Sample_30`, `MS3_Sample_31` — zero perturbation moves any of them)
  - `1` `invariant_inconclusive` (`MS4_Sample_52`: genuine mixed `XIST = 6.11` + `Y6_mean = 5.33`)
  - `1` `invariant_insufficient` (`MS4_Sample_21`: `25k` author counts)
- **Depth-sensitive (`7/98`)**: All `7` samples with `< 1,000,000` active non-rRNA counts (`MS3_Sample_27`, `MS4_Sample_29`, `MS6_Sample_38`, `MS10_Sample_79`, `MS3_Sample_81`, `MS7_Sample_82`, `MS9_Sample_83`), all already excluded by the `>90%` rRNA / `<3M` technical QC gate regardless of sex-marker thresholds.
- **Threshold-sensitive (`12/98`)**: `9` males (`XIST 3.18–4.21`) sensitive only when tightening `male_xist_max` below the observed consistent male upper bound (`4.214`) — including triplicate `MS10_Sample_73` & `MS2_Sample_78` (`discordant` across `12/13` regimes, `XIST = 3.18–3.21`) and `MS1_Sample_76` (`XIST = 3.18`) — plus `C2_Sample_32` (`Y6_mean = 3.36` NCBI / `3.79` Author) and `MS2_Sample_80` (`Y6_mean = 1.19` NCBI / `1.44` Author).
- **Epistemic boundary**: **Threshold invariance is NOT biological identity verification.** Even though `7` discordant samples are `invariant_discordant`, proving donor swaps or sample mislabeling requires SNP/genotype concordance from SRA reads.

---

## 4. Sample-Governance Decision Matrix & Specific Evidence Adjudications

Artifacts: `flagged_sample_governance_matrix.csv` (`36` flagged samples), `full_sample_governance_matrix.csv` (`98` samples), `sample_governance_adjudication.json`.

Cohort treatment distribution (`n = 98`):
- **`retain_candidate`**: **`62`** (`44` paired, `18` non-paired)
- **`retain_with_qc_flag`**: **`13`** (`4` `50%–75%` rRNA paired samples + `9` clean `C2`/`C3` control samples with order-inferred bank IDs)
- **`exclude_from_primary_pending_owner_approval`**: **`20`** (`1` omitted NCBI, `10` `>90%` rRNA, `7` invariant sex-discordant, `2` dual triplicate + sex-discordant)
- **`identity_unresolved`**: **`2`** (`MS4_Sample_52`, `C2_Sample_32`)
- **`possible_duplicate_pending_review`**: **`1`** (`MS1_Sample_76`)

### 4.1 Complete Decision Table for All `36` Flagged Samples (BIO-008 or BIO-008.1)

| Sample (`GSM`) | Donor (`Lesion`, Paired?) | Crosswalk | rRNA % (`Active Non-rRNA`) | Sex Obs (`Stability`) | Dup Signal | Proposed Treatment | Explore? | Sens Excl? | Explicit Reason (`Confidence`) |
|---|---|---|---:|---|---|---|---|---|---|
| `MS4_Sample_21` (`GSM4114316`) | `MS4` (`CA`, Yes) | `unresolved` | *N/A* (`25,138` Auth) | `insufficient` (`inv_insuff`) | none | `exclude_from_primary_pending_owner_approval` | No | Yes | Omitted in NCBI; `25k` Author counts; unresolved crosswalk (`high`) |
| `MS3_Sample_27` (`GSM4114322`) | `MS3` (`NAWM`, Yes) | `strong` | `97.80%` (`691k`) | `consistent` (`depth_sens`) | none | `exclude_from_primary_pending_owner_approval` | No | Yes | `>90%` rRNA collapse & `<3M` non-rRNA (`high`) |
| `MS4_Sample_29` (`GSM4114324`) | `MS4` (`CA`, Yes) | `strong` | `96.65%` (`714k`) | `consistent` (`depth_sens`) | none | `exclude_from_primary_pending_owner_approval` | No | Yes | `>90%` rRNA collapse & `<3M` non-rRNA (`high`) |
| `MS8_Sample_37` (`GSM4114332`) | `MS8` (`CA`, Yes) | `strong` | `95.06%` (`2.52M`) | `consistent` (`thresh_sens`) | none | `exclude_from_primary_pending_owner_approval` | No | Yes | `>90%` rRNA collapse & `<3M` non-rRNA (`high`) |
| `MS6_Sample_38` (`GSM4114333`) | `MS6` (`CA`, Yes) | `strong` | `97.72%` (`686k`) | `consistent` (`depth_sens`) | none | `exclude_from_primary_pending_owner_approval` | No | Yes | `>90%` rRNA collapse & `<3M` non-rRNA (`high`) |
| `MS2_Sample_77` (`GSM4114372`) | `MS2` (`AL`, No) | `strong` | `94.63%` (`2.93M`) | `consistent` (`inv_consist`) | none | `exclude_from_primary_pending_owner_approval` | No | Yes | `>90%` rRNA collapse & `<3M` non-rRNA (`high`) |
| `MS10_Sample_79` (`GSM4114374`) | `MS10` (`AL`, No) | `strong` | `98.30%` (`211k`) | `inconclusive` (`depth_sens`) | none | `exclude_from_primary_pending_owner_approval` | No | Yes | `>90%` rRNA (`211k` non-rRNA) + depth-limited sex (`high`) |
| `MS2_Sample_80` (`GSM4114375`) | `MS2` (`IL`, No) | `strong` | `97.22%` (`1.18M`) | `consistent` (`thresh_sens`) | none | `exclude_from_primary_pending_owner_approval` | No | Yes | `>90%` rRNA collapse & `<3M` non-rRNA (`high`) |
| `MS3_Sample_81` (`GSM4114376`) | `MS3` (`RL`, Yes) | `strong` | `97.93%` (`413k`) | `inconclusive` (`depth_sens`) | none | `exclude_from_primary_pending_owner_approval` | No | Yes | `>90%` rRNA (`413k` non-rRNA) + depth-limited sex (`high`) |
| `MS7_Sample_82` (`GSM4114377`) | `MS7` (`RL`, No) | `strong` | `97.95%` (`473k`) | `inconclusive` (`depth_sens`) | none | `exclude_from_primary_pending_owner_approval` | No | Yes | `>90%` rRNA (`473k`) + mixed `XIST+/Y+` (`high`) |
| `MS9_Sample_83` (`GSM4114378`) | `MS9` (`IL`, Yes) | `strong` | `98.53%` (`319k`) | `inconclusive` (`depth_sens`) | none | `exclude_from_primary_pending_owner_approval` | No | Yes | `>90%` rRNA (`319k` non-rRNA) + depth-limited sex (`high`) |
| `MS8_Sample_30` (`GSM4114325`) | `MS8` (`NAWM`, Yes) | `strong` | `9.10%` (`25.16M`) | `discordant` (`inv_disc`) | none | `exclude_from_primary_pending_owner_approval` | No | Yes | Invariant `XIST+/Y-` contradicts published `M` (`high`) |
| `MS3_Sample_31` (`GSM4114326`) | `MS3` (`NAWM`, Yes) | `strong` | `1.06%` (`37.50M`) | `discordant` (`inv_disc`) | none | `exclude_from_primary_pending_owner_approval` | No | Yes | Invariant `Y+/XIST-` contradicts published `F` (`high`) |
| `C5_Sample_8, 10, 13, 25, 33` (5) | `C5` (`WM`, No) | `strong` | `0.89–4.46%` (`12.9–38.3M`) | `discordant` (`inv_disc`) | none | `exclude_from_primary_pending_owner_approval` | No | Yes | `5/5` invariant `Y+/XIST-` contradicts published `F` (`high`) |
| `MS10_Sample_73` (`GSM4114368`) | `MS10` (`AL`, No) | `ambiguous` | `6.08%` (`57.33M`) | `discordant` (`thresh_sens`) | `near_dup` | `exclude_from_primary_pending_owner_approval` | No | Yes | Dual `near_duplicate` (`r=0.998`) + `Y+/XIST-` vs `F` (`high`) |
| `MS2_Sample_78` (`GSM4114373`) | `MS2` (`IL`, No) | `ambiguous` | `16.95%` (`129.17M`) | `discordant` (`thresh_sens`) | `near_dup` | `exclude_from_primary_pending_owner_approval` | No | Yes | Dual `near_duplicate` (`r=0.998`) + `Y+/XIST-` vs `F` (`high`) |
| `MS1_Sample_76` (`GSM4114371`) | `MS1` (`AL`, Yes) | `ambiguous` | `6.51%` (`139.19M`) | `consistent` (`thresh_sens`) | `near_dup` | **`possible_duplicate_pending_review`** | No | Yes | Sex-consistent & deep, but member of `r=0.998` triplicate (`high`) |
| `MS4_Sample_52` (`GSM4114347`) | `MS4` (`NAWM`, Yes) | `strong` | `62.70%` (`3.03M`) | `inconclusive` (`inv_inconc`) | none | **`identity_unresolved`** | No | Yes | Genuine mixed `XIST=6.11 / Y6=5.33` + `62.7%` rRNA (`mod`) |
| `C2_Sample_32` (`GSM4114327`) | `C2` (`WM`, No) | `strong` | `75.96%` (`15.98M`) | `inconclusive` (`thresh_sens`) | none | **`identity_unresolved`** | No | Yes | `76.0%` rRNA + attenuated `Y6_mean=3.36` + inferred `C2` ID (`mod`) |
| `MS1_Sample_74` (`GSM4114369`) | `MS1` (`AL`, Yes) | `strong` | `61.58%` (`21.52M`) | `consistent` (`inv_consist`) | none | **`retain_with_qc_flag`** | Yes | Yes | Elevated `61.6%` rRNA (`50–90%` band) with `21.5M` non-rRNA (`mod`) |
| `MS4_Sample_90` (`GSM4114385`) | `MS4` (`AL`, Yes) | `strong` | `58.47%` (`16.77M`) | `consistent` (`inv_consist`) | none | **`retain_with_qc_flag`** | Yes | Yes | Elevated `58.5%` rRNA (`50–90%` band) with `16.8M` non-rRNA (`mod`) |
| `MS9_Sample_93` (`GSM4114388`) | `MS9` (`IL`, Yes) | `strong` | `50.51%` (`27.97M`) | `consistent` (`inv_consist`) | none | **`retain_with_qc_flag`** | Yes | Yes | `50.51%` annot / `47.92%` nuc rRNA with `28.0M` non-rRNA (`mod`) |
| `MS6_Sample_97` (`GSM4114392`) | `MS6` (`RL`, Yes) | `strong` | `74.88%` (`7.92M`) | `consistent` (`inv_consist`) | none | **`retain_with_qc_flag`** | Yes | Yes | Elevated `74.9%` rRNA (`50–90%` band) with `7.9M` non-rRNA (`mod`) |
| `C2_Sample_18, 58, 61, 62`; `C3_Sample_1, 26, 53, 55, 63` (9) | `C2`/`C3` (`WM`, No) | `strong` | `1.47–9.72%` (`10.8–39.4M`) | `consistent` (`inv_consist`) | none | **`retain_with_qc_flag`** | Yes | No | Clean expression & sex QC; UKMSTB donor ID order-inferred only (`mod`) |

### 4.2 Specific Evidence Adjudications (Zero Donor, Sex, or GSM Reassignment)

- **Triplet `MS10_Sample_73` / `MS1_Sample_76` / `MS2_Sample_78` & `MS1_Sample_76` in Paired Cohort**: All three exhibit closed within-NCBI similarity (`z_r = 0.9759–0.9806`, surviving top-100 gene removal) and shared male-like sex expression (`XIST = 3.18–3.21`, `Y6_mean = 5.89–5.90`) despite different SRA spot totals (`122M`, `302M`, `297M`). `MS10_Sample_73` and `MS2_Sample_78` fail both triplicate and sex checks (`exclude_from_primary_pending_owner_approval`). Because expression correlation alone cannot prove which library originated from `MS1` vs cross-contamination without SNP genotyping, `MS1_Sample_76` is assigned `possible_duplicate_pending_review` and **conservatively excluded from primary paired `Set_5a` and `Set_5b`**.
- **Mixed-Marker `MS4_Sample_52` & `MS7_Sample_82`**: `MS4_Sample_52` (`3.03M` non-rRNA, `62.70%` rRNA) is `invariant_inconclusive` across `12/13` regimes (`XIST = 6.11`, `TSIX = 4.49`, `Y6_mean = 5.33`) — cannot rule out cross-sex RNA contamination (`identity_unresolved`, excluded in `Set_3/5a/5b`). `MS7_Sample_82` (`473k` non-rRNA, `97.95%` rRNA) combines mixed `XIST+/Y+` (`10.50` / `3.32`) with severe rRNA failure (`exclude_from_primary_pending_owner_approval`).
- **Low-Depth rRNA-Collapsed Samples (`11` total)**: All `10` `>90%` rRNA samples (`211k–2.93M` non-rRNA) plus `MS4_Sample_21` (`25k` author, omitted NCBI) are excluded primarily on technical failure (`exclude_from_primary_pending_owner_approval`).
- **Control Donor `C5` (`5/5` samples)**: Every sample (`C5_Sample_8, 10, 13, 25, 33`) expresses `invariant_discordant` high-depth `Y+/XIST-` (`12.9M–38.3M` non-rRNA, `Y6_mean = 5.56–6.12`, `XIST = 0.50–1.10`) contradicting published `F` -> `exclude_from_primary_pending_owner_approval` without sex reassignment.
- **Adjacent Pairs `MS8_Sample_30 / MS3_Sample_31` & `MS7_Sample_82 / MS9_Sample_83`**:
  - `MS8_Sample_30` (`25.2M` non-rRNA, published `M`, `XIST+/Y-`) shows `direct_zscore_r = 0.1860` with `MS3_Sample_31`, while its top-3 whole-cohort expression neighbors are `MS3` samples (`MS3_Sample_17` `z_r = 0.4923`, `MS3_Sample_11` `0.4801`, `MS3_Sample_12` `0.4514`) and `MS3_Sample_31`'s top-5 neighbors include `C5_Sample_25` (`0.7394`), `MS5_Sample_15` (`0.6952`), and `MS8_Sample_9` (`0.4373`). Although adjacent index + opposite-sex markers raise a swap hypothesis, **expression similarity does NOT justify reassigning donor IDs without SNP verification** — both are conservatively excluded.
  - `MS7_Sample_82` and `MS9_Sample_83` (`direct_zscore_r = 0.0706`) both collapse below `500k` active non-rRNA counts (`473k` and `319k`, `>97.9%` rRNA) and are excluded on technical library failure without inferring any swap.

---

## 5. Reproducible Paired Cohort Sensitivity Definitions

Artifacts: `paired_cohort_sensitivity_sets.json`, `paired_cohort_sensitivity_membership.csv`.

> [!NOTE]
> All sets below are **exploratory sensitivity sets only** across `n = 7` progressive MS donors — **NOT** validated external exclusion rules or confirmatory populations. Treated samples, lesions, or tissue blocks are never independent biological donors.

### 5.1 Summary Across All Seven Paired Sensitivity Scenarios

| Scenario | Description | Eligible Donors | Retained (`NAWM / Focal / Total`) | NAWM `Min / Max` | Focal `Min / Max` | Single-Sample-State Donors | Ineligible |
|---|---|---:|---:|---:|---:|---|---|
| `Set_1_all_paired_flags_retained` | All `59` GEO paired samples (`58` in NCBI + `MS4_Sample_21`) | `7/7` | `21 / 38 / 59` | `1 / 5` | `2 / 9` | `MS9` (`1` NAWM) | None |
| `Set_2a_strict_tech_rrna90_or_lt3m` | Excl missing NCBI + `>90%` rRNA OR `<3M` non-rRNA | `7/7` | `20 / 32 / 52` | `1 / 4` | `2 / 8` | `MS9` (`1` NAWM) | None |
| `Set_2b_strict_tech_rrna50_or_lt5m` | Excl missing NCBI + `>50%` rRNA OR `<5M` non-rRNA | `7/7` | `19 / 28 / 47` | `1 / 4` | `2 / 7` | `MS4` (`1` NAWM), `MS9` (`1` NAWM) | None |
| `Set_3_identity_uncertainty_sensitivity` | Excl missing NCBI + sex `discordant` + `inconclusive` | `7/7` | `18 / 35 / 53` | `1 / 4` | `2 / 9` | `MS4` (`1` NAWM), `MS9` (`1` NAWM) | None |
| `Set_4_near_duplicate_sensitivity` | Excl missing NCBI + `near_duplicate_signal` (`MS1_Sample_76`) | `7/7` | `21 / 36 / 57` | `1 / 5` | `2 / 8` | `MS9` (`1` NAWM) | None |
| **`Set_5a_combined_conservative_rrna90`** *(Primary Candidate)* | `Set_2a & Set_3 & Set_4` | `7/7` | **`17 / 31 / 48`** | `1 / 4` | `2 / 8` | **`MS4` (`1` NAWM), `MS9` (`1` NAWM)** | None |
| **`Set_5b_combined_conservative_rrna50`** *(Strict Sensitivity)* | `Set_2b & Set_3 & Set_4` | `7/7` | **`17 / 27 / 44`** | `1 / 4` | `1 / 7` | **`MS1` (`1` Focal), `MS4` (`1` NAWM), `MS9` (`1` NAWM)** | None |

### 5.2 Exact Donor-Level Retained GSMs for Primary (`Set_5a`) and Strict Sensitivity (`Set_5b`)

| Donor | `Set_5a` Retained NAWM GSMs (`Titles`) | `Set_5a` Retained Focal GSMs (`Titles`) | Additional Exclusions Moving `Set_5a -> Set_5b` | `Set_5b` Counts (`NAWM / Focal`) |
|---|---|---|---|---:|
| **`MS1`** | `GSM4114318, GSM4114338, GSM4114340` (`23, 43, 45`) | `GSM4114366, GSM4114369` (`71, 74`) | `GSM4114369` (`MS1_Sample_74`, `61.6%` rRNA) | `3 / 1` (`4`) |
| **`MS3`** | `GSM4114306, GSM4114336, GSM4114339` (`11, 41, 44`) | `GSM4114307, GSM4114312, GSM4114331` (`12, 17, 36`) | *None* | `3 / 3` (`6`) |
| **`MS4`** | `GSM4114337` (`42`) | `GSM4114299, GSM4114309, GSM4114317, GSM4114360, GSM4114380, GSM4114385` (`4, 14, 22, 65, 85, 90`) | `GSM4114385` (`MS4_Sample_90`, `58.5%` rRNA) | `1 / 5` (`6`) |
| **`MS5`** | `GSM4114310, GSM4114330, GSM4114345, GSM4114389` (`15, 35, 50, 94`) | `GSM4114359, GSM4114363` (`64, 68`) | *None* | `4 / 2` (`6`) |
| **`MS6`** | `GSM4114342, GSM4114346` (`47, 51`) | `GSM4114298, GSM4114361, GSM4114362, GSM4114365, GSM4114367, GSM4114384, GSM4114390, GSM4114392` (`3, 66, 67, 70, 72, 89, 95, 97`) | `GSM4114392` (`MS6_Sample_97`, `74.9%` rRNA) | `2 / 7` (`9`) |
| **`MS8`** | `GSM4114315, GSM4114341, GSM4114344` (`20, 46, 49`) | `GSM4114300, GSM4114301, GSM4114304, GSM4114335` (`5, 6, 9, 40`) | *None* | `3 / 4` (`7`) |
| **`MS9`** | `GSM4114343` (`48`) | `GSM4114379, GSM4114382, GSM4114387, GSM4114388, GSM4114391, GSM4114393` (`84, 87, 92, 93, 96, 98`) | `GSM4114388` (`MS9_Sample_93`, `50.5%` rRNA) | `1 / 5` (`6`) |

*(Full sample GSM lists for `Set_1`, `Set_2a`, `Set_2b`, `Set_3`, and `Set_4` are stored verbatim in `paired_cohort_sensitivity_sets.json` and `paired_cohort_sensitivity_membership.csv`.)*

---

## 6. Author Matrix Matched Concordance Design

Artifacts: `author_matrix_concordance_design.json`, `author_matrix_concordance_sample_map.csv`.

- **Exact shared gene universe**: **`26,158` 1:1 matched active non-rRNA genes** (`26,178` BIO-008 strict 1:1 genes minus the `20` annotated nuclear rRNA genes [`17` `nuclear_rrna_5s` + `3` `nuclear_rrna_5_8s`] excluded by Strategy C). All `45 *_PAR_Y` and `203` many-to-one rows remain excluded.
- **Mapping-confidence & exclusion rules**:
  - Require strictly **`strongly_supported`** crosswalk (`94/98` overall).
  - **Ambiguous triplet (`G58-73`, `G58-76`, `G58-78`)**: Excluded from matched concordance due to `ambiguous` crosswalk and `near_duplicate_signal`.
  - **`G58-21` (`GSM4114316`, `MS4_Sample_21`)**: Excluded (`unresolved` crosswalk, omitted from NCBI, `25,138` author counts). **Explicitly prohibited** from rescuing or substituting missing NCBI observations.
- **Concordance sample sets**: `all_strongly_supported_94` (`94` samples), `clean_cohort_non_excluded` (`75` samples), **`paired_Set_5a_concordance`** (`48` samples — `48/48` `strongly_supported`), and **`paired_Set_5b_concordance`** (`44` samples — `44/44` `strongly_supported`).
- **Independent consistent preprocessing**: Run `edgeR::filterByExpr` and `edgeR::calcNormFactors(method="TMM")` independently in each matrix (both on full universes [`37,727` vs `58,241`] and symmetrically restricted to the `26,158` 1:1 genes).
- **Technical concordance vs. biological robustness**: This comparison evaluates **quantification-pipeline sensitivity** (`HISAT2+featureCounts/RefSeq` vs `STAR+HTSeq/GENCODE` on identical underlying FASTQ/SRA reads). **It must NEVER be described as independent validation.**

---

## 7. Proposed Versioned YAML Policy (`v0.1.0-proposal` — INACTIVE)

The complete YAML specification is written at `data/interim/geo/GSE138614/qc-governance-final/gse138614-preprocessing-policy-proposal.v0.1.yaml` with `policy_version: "0.1.0-proposal"`, `status: "proposed_inactive_pending_owner_approval"`, `activated: false`, and `consumable_by_pipeline: false`. **Every threshold and rule carries an explicit evidence tier**:

| Policy Section | Parameter / Rule | Proposed Value | Epistemic Label |
|---|---|---|---|
| `source_matrix_and_annotation` | `primary_count_matrix` / `annotation` | `GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz` + `Human.GRCh38.p13.annot.tsv.gz` | `Literature-supported` |
| `source_matrix_and_annotation` | `secondary_concordance_matrix` | `GSE138614_countMatrix.txt.gz` (`strongly_supported` concordance only) | `Project-selected sensitivity threshold` |
| `feature_filtering` | `primary_universe_strategy` | `Strategy_C_active_non_rrna_37727` | `Dataset-derived descriptive flag` |
| `feature_filtering` | `low_expression_filter` | `edgeR::filterByExpr(..., design_aware=True)` after Strategy C | `Literature-supported` |
| `rrna_treatment` | `exclude_annotated_rrna` | `true` (`39` `GeneType == "rRNA"` features) | `Dataset-derived descriptive flag` |
| `rrna_treatment` | `extreme_rrna_primary_exclusion_pct` | `90.0%` (`10` catastrophic failures; NOT universal standard) | `Dataset-derived descriptive flag` |
| `rrna_treatment` | `elevated_rrna_sensitivity_exclusion_pct` | `50.0%` (`Set_5b` sensitivity; NOT universal standard) | `Project-selected sensitivity threshold` |
| `non_active_feature_treatment` | `exclude_status_not_active` | `true` (`1,610` `discontinued`/`secondary` features) | `Dataset-derived descriptive flag` |
| `non_active_feature_treatment` | `merge_or_sum_secondary_features` | `false` (prohibit artificial count summing) | `Literature-supported` |
| `minimum_library_quality_flags` | `insufficient_data_floor_counts` | `100,000` active non-rRNA counts | `Unvalidated heuristic` |
| `minimum_library_quality_flags` | `primary_minimum_active_non_rrna_counts` | `3,000,000` (coincides with `>90%` rRNA) | `Project-selected sensitivity threshold` |
| `minimum_library_quality_flags` | `strict_sensitivity_active_non_rrna_counts` | `5,000,000` (`Set_2b`/`Set_5b` sensitivity) | `Project-selected sensitivity threshold` |
| `minimum_library_quality_flags` | `require_ncbi_matrix_presence` | `true` (excludes `GSM4114316` / `MS4_Sample_21`) | `Dataset-derived descriptive flag` |
| `sample_identity_confidence` | `paired_arm_required_mapping` | `strongly_supported_or_confirmed_ncbi_gsm` | `Literature-supported` |
| `sample_identity_confidence` | `c2_c3_order_inferred_bank_id_policy` | `retain_with_qc_flag_outside_paired_arm` | `Unvalidated heuristic` |
| `duplicate_handling` | `near_duplicate_triplet_policy` & `ms1_76` | Exclude `73/76/78` conservatively; label `MS1_76` `possible_duplicate` | `Dataset-derived descriptive flag` |
| `sex_marker_qc_handling` | `diagnostic_panel` & `action` | `XIST/TSIX` + `Y6` (`NLGN4Y/PCDH11Y` isolated); never reassign | `Literature-supported` |
| `sex_marker_qc_handling` | `threshold_parameters` | `XIST<=4.5/>=8.0`, `Y6_mean>=3.5/<=1.2`, `min_lib=500k` | `Dataset-derived descriptive flag` |
| `primary_exploratory_sample_set` | `Set_5a_combined_conservative_rrna90` | `7/7` donors (`17` NAWM + `31` focal = `48` samples) | `Project-selected sensitivity threshold` |
| `sensitivity_sample_sets` | `Set_2a`, `Set_3`, `Set_4` | `52`, `53`, `57` samples respectively | `Dataset-derived descriptive flag` |
| `sensitivity_sample_sets` | `Set_1`, `Set_2b`, `Set_5b` | `59`, `47`, `44` (`17` NAWM + `27` focal) samples | `Project-selected sensitivity threshold` |
| `author_matrix_concordance_set` | `paired_Set_5a` / `Set_5b` / `94` cohort | `26,158` 1:1 genes, `strongly_supported` only | `Literature-supported` |

---

## 8. Machine-Readable Artifacts & PowerShell Verification Commands

All `15` generated files reside strictly in `data/interim/geo/GSE138614/qc-governance-final/` (gitignored; SHA-256 checksums, UTC timestamps, `Python 3.12.7`, `numpy 2.2.6`, `pandas 2.3.3`, `scipy 1.18.1`, `PyYAML 6.0.4` recorded in `final_qc_governance_summary.json`):
- `non_active_feature_audit.csv`, `non_active_overlap_and_replacement_evidence.csv`, `non_active_feature_audit_summary.json`
- `sex_marker_threshold_sensitivity.csv`, `sex_marker_sample_stability.csv`, `sex_marker_robustness_audit.json`
- `flagged_sample_governance_matrix.csv`, `full_sample_governance_matrix.csv`, `sample_governance_adjudication.json`
- `paired_cohort_sensitivity_membership.csv`, `paired_cohort_sensitivity_sets.json`
- `author_matrix_concordance_sample_map.csv`, `author_matrix_concordance_design.json`
- `gse138614-preprocessing-policy-proposal.v0.1.yaml`
- `final_qc_governance_summary.json`

```powershell
# 1. Verify raw BIO-007 integrity
uv run python scripts/acquire_gse138614.py --verify-only

# 2. Reproduce all BIO-008.2 machine-readable outputs and inactive YAML proposal
uv run python scripts/audit_gse138614_final_governance.py

# 3. Run full test suite and Ruff checks
uv run pytest -v
uv run ruff check src tests scripts
uv run ruff format --check src tests scripts
```
