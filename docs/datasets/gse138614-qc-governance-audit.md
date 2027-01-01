# BIO-008.1 — GSE138614 Independent QC Evidence Audit & Sample Governance

- **Ticket**: `BIO-008.1`
- **Dataset**: GEO `GSE138614` (Elkjaer et al., 2019, *Acta Neuropathologica Communications* 7:207)
- **Status**: Complete — **Provisional Decision Support Only (Awaiting Owner Review Before BIO-009)**
- **Scope Boundary**: Independent evidence audit of rRNA contamination, sex-marker discordance, near-duplicate expression profiles, donor-level paired cohort impact, matrix comparability, and provisional sample governance. **No differential expression, pathway enrichment, drug-target prioritization, batch correction, automatic sample removal, donor/sex reassignment, or FASTQ download was performed.**

---

## Executive Summary

Following the forensic reconciliation in [gse138614-matrix-reconciliation-report.md](gse138614-matrix-reconciliation-report.md) (BIO-008), this audit independently re-examined every material QC and sample-identity anomaly in `GSE138614` across all `98` GEO samples, both raw count matrices (`GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz` and `GSE138614_countMatrix.txt.gz`), and the full `39,376`-feature NCBI annotation table (`Human.GRCh38.p13.annot.tsv.gz`).

### Headline Findings

1. **Expanded rRNA & Non-Active Feature Discovery (Major New Finding Beyond BIO-008)**:
   - All `39` annotated `GeneType == "rRNA"` features account for `1,045,073,001` counts (`28.88%` of all `3,618,864,619` raw NCBI counts): `15` nuclear 45S/28S/18S features (`985,716,436`; `27.24%`), `2` mitochondrial rRNA features (`RNR2` `49,151,168` + `RNR1` `8,751,727`; `1.60%`), `5` nuclear 5.8S features (`1,453,056`; `0.04%`), and `17` nuclear 5S features (`614`; `0.00%`).
   - Crucially, **`1,610` non-active (`Status != "active"`) NCBI features** (`1,317` `discontinued` + `293` `secondary`, all with blank `GeneType`) contribute `60,810,012` counts (`1.68%`), including two major artifacts:
     - `LOC112268284` (`GeneID 112268284`, `Status = discontinued`, `NC_000021.9:8399188-8404720`, `13,484,805` counts) **physically overlaps `RNA45SN3`** (`NC_000021.9:8389035-8402343`) and tracks nuclear rRNA (`r = 0.9024` with `RNA45SN1`). Leaving it in after removing the `39` `GeneType == "rRNA"` rows still distorts TMM scaling factors (`max/min = 9.46x`).
     - `LOC107987206` (`GeneID 107987206`, `Status = secondary`, `Description = "replaced by ID 6029"`, `36,790,695` counts) is an exact double-count of `RN7SL1` (`GeneID 6029`, `scRNA`, `36,790,103` counts, `r = 1.000000`).
   - Removing both the `39` annotated `rRNA` features and the `1,610` non-active (`discontinued`/`secondary`) features (**Strategy C: `37,727` active non-rRNA features**) reduces TMM `max/min` distortion from `549.93x` (raw NCBI) and `9.46x` (rRNA-only removal) to **`1.70x`** (`0.7095`–`1.2079`), and raises NCBI-vs-Author library-size rank Spearman from `0.37798` to **`0.98582`**.
   - **Verified counts**: `10` samples exceed `90%` annotated rRNA (`10` nuclear-only), and `16` samples exceed `50%` annotated rRNA (`15` nuclear-only; `MS9_Sample_93` crosses `50%` only when MT rRNA is added, while retaining `27.97M` non-rRNA counts). **Crucial caveat**: `90%` and `50%` are empirical project-specific flags, not universal standards, and **filtering rRNA does not repair severely depleted non-rRNA libraries** (`7` NCBI samples retain `< 1M` active non-rRNA counts, plus `MS4_Sample_21` with `25,138` author counts).

2. **Multi-Marker Sex-Chromosome Audit (`10`-Marker Panel Across Both Matrices)**:
   - Separating the `6` specific non-PAR chrY diagnostic markers (`UTY, DDX3Y, KDM5D, RPS4Y1, ZFY, EIF1AY`) from `2` supporting X-gametolog-prone Y markers (`NLGN4Y, PCDH11Y`, which show `~1.7–1.8 log2-CPM` cross-mapping in clean females) alongside `XIST` and `TSIX` yields clean separation across `82` `metadata_consistent` samples (`50 M`, `32 F`).
   - **`9` high-depth (`12.9M–129.2M` non-rRNA), multi-marker `sex_marker_discordant` samples** are independently confirmed across both Author and NCBI matrices and remain discordant after dropping the highest-expressed Y marker: all `5/5` `C5` control samples (`C5_Sample_8, 10, 13, 25, 33`), `MS8_Sample_30`, `MS3_Sample_31`, `MS10_Sample_73`, and `MS2_Sample_78`.
   - **`6` samples classify as `inconclusive`** (an important scientific refinement over BIO-008's raw ratio check):
     - **`MS4_Sample_52`** (`NAWM`, published `M`, `3.03M` non-rRNA, `62.70%` rRNA) exhibits a **genuine mixed `XIST+/Y+` profile** (`XIST = 6.11`, `TSIX = 4.49`, and `6/6` Y markers `mean = 5.33`).
     - **`MS7_Sample_82`** (`RL`, published `M`, `473k` non-rRNA, `97.95%` rRNA) was flagged as female-like by BIO-008's crude raw `Y < XIST` check, but normalized multi-marker QC reveals a **mixed `XIST+/Y+` signal** (`XIST = 10.50`, `TSIX = 8.89`, AND `5/6` Y markers `>= 2.0 log2-CPM`, `mean = 3.32` NCBI / `3.76` Author).
     - **`MS10_Sample_79`** (`211k` non-rRNA), **`MS9_Sample_83`** (`319k` non-rRNA), and **`MS3_Sample_81`** (`413k` non-rRNA) are severely depth-limited (`>97.9%` rRNA).
     - **`C2_Sample_32`** (`15.98M` non-rRNA, `75.96%` rRNA, published `M`) shows male-like `XIST = 0.59` with attenuated Y expression (`Y6_mean = 3.36` NCBI / `3.79` Author, `5/6` markers `>= 2.0`).
   - **`1` sample (`MS4_Sample_21`) classifies as `insufficient_data`** (`25,138` author counts, omitted in NCBI).
   - **No sex reassignment, donor correction, or swap inference is claimed**; genotype/SNP concordance from sequencing reads would be required for identity proof.

3. **Near-Duplicate Investigation (`4,656` NCBI Pairs Across `3` Feature Sets)**:
   - Across all `4,656` NCBI sample pairs, **exactly `3` pairs classify as `near_duplicate_signal`** — forming the closed triplet **`GSM4114368` (`MS10_Sample_73`), `GSM4114371` (`MS1_Sample_76`), and `GSM4114373` (`MS2_Sample_78`)**.
   - On `21,601` expressed active non-rRNA genes, all three pairs exhibit `log2-CPM Pearson = 0.9981–0.9984`, `z-score Pearson = 0.9759–0.9806`, **`z-score Pearson excluding top-100 genes = 0.9758–0.9806`** (ruling out dominant-gene artifacts), `MAD = 0.060–0.069 log2-CPM`, and `Top-1000 Jaccard = 0.967–0.970`. The signal replicates identically on `19,398` active protein-coding genes (`z_r = 0.966–0.971`) and in the Author matrix (`z_r = 0.969–0.974`).
   - All `9` other cohort pairs with `z_r >= 0.80` are same-donor biopsies (`z_r = 0.801–0.879`, `MAD = 0.161–0.363`, `protein-coding z_r = 0.722–0.810`) and classify as `no_material_similarity_signal`.
   - `MS1_Sample_76` is sex-consistent with published `M` while `MS10_Sample_73` and `MS2_Sample_78` contradict published `F`, **but expression similarity alone cannot prove biological duplication or identify a source sample without SNP/genotype concordance**.

4. **Donor-by-Donor Paired Cohort Eligibility & Margin Fragility**:
   - Across all evaluated scenarios (`S1` no exclusions, `S2` `>90%` rRNA, `S3` `>50%` rRNA sensitivity, `S4` identity-uncertain, `S5a` combined conservative `>90%`, `S5b` combined conservative `>50%`), **all `7/7` candidate paired PMS donors (`MS1, MS3, MS4, MS5, MS6, MS8, MS9`) remain formally eligible** (`>= 1` NAWM and `>= 1` focal lesion), with retained paired samples declining from `59` (`S1`) to **`48` (`S5a`: `17` NAWM, `31` focal)** and **`44` (`S5b`: `17` NAWM, `27` focal)**.
   - **Critical fragility honestly reported**: under `S5a`/`S5b`, `MS4` drops to **`1` NAWM** (`MS4_Sample_42` only, after excluding mixed-sex/high-rRNA `MS4_Sample_52`), `MS9` starts and stays at **`1` NAWM** (`MS9_Sample_48` only), and `MS1` drops to **`2` focal** in `S5a` and **`1` focal** (`MS1_Sample_71` only) in `S5b`. Secondary MS-vs-Control arms lose all `5/5` `C5` samples (`5 -> 4` control donors, with `C2`/`C3` bank IDs order-inferred). Formal paired eligibility (`7/7`) does **not** imply statistical power or confirmatory inference.

5. **Provisional 98-Sample Governance Breakdown (Zero Automatic Exclusions Applied)**:
   - `eligible_candidate`: **`62`**
   - `excluded_pending_owner_approval`: **`20`** (`1` omitted/25k author depth + `10` `>90%` rRNA + `9` high-depth multi-marker `sex_marker_discordant`, including `2` that are also in the near-duplicate triplicate)
   - `identity_uncertain`: **`11`** (`1` mixed-sex `MS4_Sample_52` + `10` control `C2`/`C3` samples with order-inferred UK MS Tissue Bank IDs, of which `C2_Sample_32` also has `75.96%` rRNA and borderline reduced Y expression)
   - `technical_qc_flag`: **`4`** (`MS1_Sample_74`, `MS4_Sample_90`, `MS6_Sample_97`, `MS9_Sample_93` — `50%–75%` rRNA with `7.9M–28.0M` active non-rRNA counts and clean identity)
   - `possible_duplicate`: **`1`** (`MS1_Sample_76` — technically deep and sex-consistent with `MS1`, flagged solely by the `r = 0.998` cross-donor triplicate and `author_crosswalk_ambiguous`; conservatively excluded in `S4`/`S5a`/`S5b` pending owner decision)

---

## 0. Preconditions, Immutability, and Input Provenance

Prior to generating any BIO-008.1 artifact, the repository state and all five BIO-007 raw files were verified offline (`uv run python scripts/acquire_gse138614.py --verify-only` -> `5/5 PASS`):

| Input File | Role in BIO-008.1 | Verified SHA-256 |
|---|---|---|
| `data/raw/geo/GSE138614/original/GSE138614_countMatrix.txt.gz` | Author count matrix (`50,803 x 98`) | `30f430b7b4101dd6f363fd19f7d54835545cf1e67005e9a10a26453876e14095` |
| `data/raw/geo/GSE138614/original/GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz` | NCBI count matrix (`39,376 x 97`) | `da4b4049f5fb821c934dc2f11689d4f35c3763d4bcdf66c1f9ea764d6d2cc0e0` |
| `data/raw/geo/GSE138614/original/Human.GRCh38.p13.annot.tsv.gz` | NCBI GRCh38.p13 annotation (`39,376` rows) | `a0b6ff49b0851334c709edbd52ae9c80ae998d66d9a30185de364ffb4a59efea` |
| `data/raw/geo/GSE138614/original/GSE138614_series_matrix.txt.gz` | GEO series metadata | `03a462dcc10f8b8a4437b3751e094bf4334bc65cccc6ded4fe7630e954cf4fa5` |
| `data/raw/geo/GSE138614/original/GSE138614_family.soft.gz` | GEO SOFT metadata | `6759de97d11e24dc77addcd3b93d424a193226cf537abfd13c3551db0040050f` |

Read-only inputs consumed from prior approved deliverables (verified unchanged by SHA-256 before and after execution):
- [gse138614-sample-inventory.csv](gse138614-sample-inventory.csv) (BIO-003 authoritative 98-sample inventory)
- `data/interim/geo/GSE138614/reconciliation/gene_crosswalk_1to1.parquet` and `proposed_crosswalk.csv` (BIO-008 reconciliation outputs; untouched)

All new machine-readable outputs are isolated under `data/interim/geo/GSE138614/qc-governance/` (gitignored; zero writes to `data/raw/` or `data/interim/geo/GSE138614/reconciliation/`).

---

## 1. Expanded rRNA QC Evidence Audit & Descriptive Normalization Stability

### 1.1 Exhaustive Classification of All `39,376` NCBI Annotation Features

Every row in `Human.GRCh38.p13.annot.tsv.gz` was audited across `GeneType`, `Status`, `Symbol`, `Description`, `ChrAcc`, `ChrStart`/`ChrStop`, and `EnsemblGeneID` (full feature table in `data/interim/geo/GSE138614/qc-governance/expanded_rrna_feature_classification.csv`):

| Feature Audit Class | Feature Count | Cohort Raw Counts | % of Raw NCBI Counts | Ensembl Mapping / Technical Note |
|---|---:|---:|---:|---|
| `nuclear_rrna_45s_28s_18s` | 15 | 985,716,436 | 27.2383% | `GeneType=rRNA`, `Status=active`, `0/15` have `EnsemblGeneID` (`NC_000021.9`, `NT_187388.1`, `NT_167214.1`) |
| `mitochondrial_rrna` | 2 | 57,902,895 | 1.6000% | `RNR2` (`4550`, `49.15M`) & `RNR1` (`4549`, `8.75M`) on `NC_012920.1`; `0/2` have `EnsemblGeneID`; absent from Author matrix |
| `nuclear_rrna_5_8s` | 5 | 1,453,056 | 0.0402% | `RNA5-8SN1..5` (`3/5` have `EnsemblGeneID`) |
| `nuclear_rrna_5s` | 17 | 614 | 0.0000% | `RNA5S1..17` on `NC_000001.11` (`17/17` have `EnsemblGeneID`) |
| **Subtotal: Annotated `GeneType == "rRNA"`** | **39** | **1,045,073,001** | **28.8785%** | Verified exact match to BIO-008's `39` `rRNA` features |
| `discontinued_or_secondary_rdna_overlap` | 1 | 13,484,805 | 0.3726% | **`LOC112268284`** (`112268284`, `Status=discontinued`, `NC_000021.9:8399188-8404720`) overlaps `RNA45SN3` (`r = 0.9024` with `RNA45SN1`) |
| `discontinued_or_secondary_other` | 1,609 | 47,325,207 | 1.3077% | `1,316` discontinued + `293` secondary (`GeneType=NA`); dominated by **`LOC107987206`** (`36,790,695` counts, `replaced by ID 6029` = exact `r = 1.000000` duplicate of `RN7SL1`) |
| `active_small_ncrna_scRNA` | 4 | 104,264,568 | 2.8811% | `RN7SL1`, `RN7SL2`, `RN7SL3`, `RMRP` (`7SL` signal-recognition particle RNAs; active non-rRNA) |
| `active_small_ncrna_snRNA` | 63 | 59,313,843 | 1.6390% | Active spliceosomal snRNAs (`RNU*`) |
| `active_small_ncrna_snoRNA` | 541 | 2,530,388 | 0.0699% | Active snoRNAs |
| `active_small_ncrna_tRNA` | 437 | 2,501,022 | 0.0691% | Active tRNAs |
| `active_protein_coding` | 19,398 | 2,095,981,783 | 57.9183% | Active protein-coding genes (non-rRNA-description) |
| `active_rrna_processing_protein_or_pseudo` | 19 | 1,004,429 | 0.0278% | `18` active protein-coding rRNA-processing enzymes (e.g., rRNA methyltransferases; included in Strategy D `19,416` active protein-coding) + `1` pseudogene — **NOT ribosomal RNA** |
| `active_other_ncRNA` | 15,480 | 217,828,247 | 6.0193% | Active lncRNAs / misc ncRNAs |
| `active_other_pseudo` | 1,391 | 19,682,929 | 0.5439% | Active pseudogenes |
| `active_other_other` / `unknown` | 394 | 9,868,135 | 0.2727% | Active `other` (`388`) + `unknown` (`6`) |
| **Total NCBI Matrix** | **39,376** | **3,618,864,619** | **100.0000%** | Exact reconciliation of all `39,376` features |

### 1.2 Per-Sample rRNA Burden (`>90%` and `>50%` Verification)

- **Annotated rRNA (`39` features) `> 90%`**: **`10` samples** (exact same `10` samples under nuclear-only `37` features).
- **Annotated rRNA (`39` features) `> 50%`**: **`16` samples** (`15` samples under nuclear-only `37` features). The single boundary sample is **`MS9_Sample_93` (`GSM4114388`)**, which has `47.92%` nuclear rRNA + `2.59%` MT rRNA = `50.51%` total annotated rRNA while retaining **`27,966,792` active non-rRNA counts** and **`23,268` expressed genes** (`>= 10` counts).
- **Low active non-rRNA depth (`Strategy C`)**: `7` NCBI samples retain `< 1,000,000` active non-rRNA counts (`MS10_Sample_79`, `MS9_Sample_83`, `MS3_Sample_81`, `MS7_Sample_82`, `MS6_Sample_38`, `MS3_Sample_27`, `MS4_Sample_29`), `10` retain `< 3,000,000` (all `10` of the `>90%` rRNA failures), and `11` retain `< 5,000,000` (adding `MS4_Sample_52` at `3,033,152`), plus `MS4_Sample_21` omitted from NCBI (`25,138` author counts).

| Idx | GSM | Sample Title | Donor | Lesion | NCBI Raw Total | Annotated rRNA % | Nuclear rRNA % | MT rRNA % | Active Non-rRNA (Strat C) | Expressed Genes (`>=10`) | Author Total |
|---:|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| 83 | `GSM4114378` | `MS9_Sample_83` | `MS9` | `IL` | 72,054,296 | 98.53% | 97.69% | 0.84% | 319,150 | 4,077 | 156,084 |
| 79 | `GSM4114374` | `MS10_Sample_79` | `MS10` | `AL` | 71,471,519 | 98.30% | 98.06% | 0.24% | 211,314 | 2,200 | 95,910 |
| 82 | `GSM4114377` | `MS7_Sample_82` | `MS7` | `RL` | 38,919,083 | 97.95% | 97.04% | 0.91% | 473,066 | 7,293 | 324,339 |
| 81 | `GSM4114376` | `MS3_Sample_81` | `MS3` | `RL` | 38,036,072 | 97.93% | 96.79% | 1.14% | 413,224 | 6,220 | 257,355 |
| 27 | `GSM4114322` | `MS3_Sample_27` | `MS3` | `NAWM` | 58,080,716 | 97.80% | 96.74% | 1.07% | 691,270 | 8,817 | 447,700 |
| 38 | `GSM4114333` | `MS6_Sample_38` | `MS6` | `CA` | 73,925,164 | 97.72% | 96.90% | 0.82% | 686,190 | 7,873 | 417,778 |
| 80 | `GSM4114375` | `MS2_Sample_80` | `MS2` | `IL` | 65,713,614 | 97.22% | 95.47% | 1.74% | 1,180,651 | 11,444 | 788,780 |
| 29 | `GSM4114324` | `MS4_Sample_29` | `MS4` | `CA` | 40,483,087 | 96.65% | 92.86% | 3.79% | 714,440 | 7,077 | 335,656 |
| 37 | `GSM4114332` | `MS8_Sample_37` | `MS8` | `CA` | 62,037,032 | 95.06% | 91.75% | 3.31% | 2,524,453 | 14,291 | 1,795,195 |
| 77 | `GSM4114372` | `MS2_Sample_77` | `MS2` | `AL` | 64,550,723 | 94.63% | 91.89% | 2.73% | 2,933,549 | 15,888 | 2,211,546 |
| 32 | `GSM4114327` | `C2_Sample_32` | `C2` | `WM` | 74,551,259 | 75.96% | 75.54% | 0.42% | 15,982,591 | 18,605 | 10,945,183 |
| 97 | `GSM4114392` | `MS6_Sample_97` | `MS6` | `RL` | 33,535,070 | 74.88% | 73.82% | 1.07% | 7,919,536 | 18,774 | 4,392,796 |
| 52 | `GSM4114347` | `MS4_Sample_52` | `MS4` | `NAWM` | 8,440,271 | 62.70% | 56.10% | 6.60% | 3,033,152 | 15,225 | 1,958,600 |
| 74 | `GSM4114369` | `MS1_Sample_74` | `MS1` | `AL` | 58,111,330 | 61.58% | 58.40% | 3.18% | 21,524,485 | 22,000 | 16,321,663 |
| 90 | `GSM4114385` | `MS4_Sample_90` | `MS4` | `AL` | 42,799,069 | 58.47% | 53.00% | 5.47% | 16,765,161 | 20,388 | 10,449,542 |
| 93 | `GSM4114388` | `MS9_Sample_93` | `MS9` | `IL` | 57,934,374 | 50.51% | 47.92% | 2.59% | 27,966,792 | 23,268 | 18,630,727 |
| 21 | `GSM4114316` | `MS4_Sample_21` | `MS4` | `CA` | *Omitted* | *N/A* | *N/A* | *N/A* | *N/A* | *N/A* | 25,138 |

### 1.3 Descriptive Normalization-Factor Stability Across Four Candidate Filtering Strategies

To test how rRNA and discontinued/secondary features distort library scaling (strictly descriptive QC — no differential expression), TMM-like trimmed-M scaling factors and DESeq2-style median-of-ratios (`MoR`) size factors were computed across all `97` NCBI samples under four candidate feature sets (`data/interim/geo/GSE138614/qc-governance/rrna_qc_evidence_audit.json`):

| Strategy | Features | Library Size Min / Median / Max | Lib Max/Min | TMM Min / Median / Max | TMM Max/Min | MoR Min / Median / Max |
|---|---:|---|---:|---|---:|---|
| **A: Raw all NCBI** | 39,376 | 8.04M / 32.53M / 157.50M | 19.58x | 0.0038 / 1.6813 / 2.1146 | **549.93x** | 0.0076 / 1.3559 / 7.8212 |
| **B: Excl 39 annotated rRNA only** | 39,337 | 0.79M / 22.81M / 140.69M | 179.01x | 0.1373 / 1.0850 / 1.2987 | **9.46x** | 0.0076 / 1.3547 / 7.8294 |
| **C: Active non-rRNA (excl 39 rRNA + 1,610 non-active)** | 37,727 | 0.21M / 22.25M / 139.19M | 658.68x | 0.7095 / 1.0135 / 1.2079 | **1.70x** | 0.0076 / 1.3575 / 7.8360 |
| **D: Active protein-coding** | 19,416 | 0.19M / 18.15M / 121.09M | 647.16x | 0.6050 / 1.0080 / 1.2526 | **2.07x** | 0.0073 / 1.3746 / 7.9027 |

Pairwise Spearman rank correlations of TMM scaling factors across strategies:
- `A vs B`: `0.79466` | `A vs C`: `0.60908` | `A vs D`: `0.51036`
- `B vs C`: `0.88190` | `B vs D`: `0.78127` | `C vs D`: `0.80301`
- (By contrast, `MoR` size-factor ranks remain `>= 0.99959` across strategies because `MoR` scales directly with non-rRNA depth, exposing the `>1,000x` depth collapse in `MS10_Sample_79` through `MS4_Sample_29`.)

> [!IMPORTANT]
> **Two Explicit Epistemic Boundaries on rRNA QC**:
> 1. **`90%` and `50%` are empirical, project-specific QC flags**, not universal external bioinformatics standards. In this cohort, `>90%` coincides with catastrophic Ribo-Zero depletion failure leaving `< 3.0M` active non-rRNA counts (`211k–2.93M`), whereas the `50%–76%` band (`MS9_Sample_93` at `27.97M`, `MS1_Sample_74` at `21.52M`, `MS4_Sample_90` at `16.77M`, `C2_Sample_32` at `15.98M`, `MS6_Sample_97` at `7.92M`, `MS4_Sample_52` at `3.03M`) retains substantial non-rRNA depth in most samples and therefore belongs in a sensitivity threshold rather than unconditional exclusion.
> 2. **Removing rRNA features does NOT repair severely depleted libraries.** Under Strategy C, TMM factors stabilize across samples (`1.70x`), yet `MS10_Sample_79` (`211k` counts, `2,200` expressed genes) and `MS9_Sample_83` (`319k` counts, `4,077` expressed genes) still suffer extreme gene dropout and sampling variance that normalization cannot reverse.

---

## 2. Multi-Marker Sex-Chromosome Descriptive QC Audit

### 2.1 Complete 10-Marker Panel & Mapping Artifact Verification

All `10` sex-chromosome markers map 1:1 between NCBI (`Human.GRCh38.p13.annot.tsv.gz`) and Author (`GSE138614_countMatrix.txt.gz`) with exact chromosome assignment (`NC_000023.11` chrX or non-PAR `NC_000024.10` chrY) and zero PAR_Y identifier collisions:

| Symbol | Role in Audit | NCBI GeneID | Author Ensembl ID | ChrAcc | GeneType |
|---|---|---:|---|---|---|
| `XIST` | X-inactivation (primary female marker) | `7503` | `ENSG00000229807.10` | `NC_000023.11` | `ncRNA` |
| `TSIX` | X-inactivation antisense (supporting female marker) | `9383` | `ENSG00000270641.1` | `NC_000023.11` | `ncRNA` |
| `UTY` | Specific non-PAR chrY diagnostic (`Y6`) | `7404` | `ENSG00000183878.15` | `NC_000024.10` | `protein-coding` |
| `DDX3Y` | Specific non-PAR chrY diagnostic (`Y6`) | `8653` | `ENSG00000067048.16` | `NC_000024.10` | `protein-coding` |
| `KDM5D` | Specific non-PAR chrY diagnostic (`Y6`) | `8284` | `ENSG00000012817.15` | `NC_000024.10` | `protein-coding` |
| `RPS4Y1` | Specific non-PAR chrY diagnostic (`Y6`) | `6192` | `ENSG00000129824.15` | `NC_000024.10` | `protein-coding` |
| `ZFY` | Specific non-PAR chrY diagnostic (`Y6`) | `7544` | `ENSG00000067646.11` | `NC_000024.10` | `protein-coding` |
| `EIF1AY` | Specific non-PAR chrY diagnostic (`Y6`) | `9086` | `ENSG00000198692.9` | `NC_000024.10` | `protein-coding` |
| `NLGN4Y` | Supporting chrY (X-homolog `NLGN4X` cross-mapping prone) | `22829` | `ENSG00000165246.13` | `NC_000024.10` | `protein-coding` |
| `PCDH11Y` | Supporting chrY (X-homolog `PCDH11X` cross-mapping prone) | `83259` | `ENSG00000099715.14` | `NC_000024.10` | `protein-coding` |

**Annotation/cross-mapping audit finding**: In adult brain RNA-seq, `NLGN4Y` and `PCDH11Y` share high sequence homology with their brain-expressed chrX gametologs (`NLGN4X`, `PCDH11X`), yielding `~1.7–1.8 log2-CPM` background signal in unambiguous females. During the initial prototype run of BIO-008.1 (see Section 8 / failure audit), pooling `NLGN4Y` and `PCDH11Y` into the primary Y-marker count caused false `inconclusive` flags on clean female samples. Separating them as supporting markers and basing diagnostic scoring on the `6` specific non-PAR chrY genes (`Y6`) plus `XIST`/`TSIX` produced clean bimodal separation across all `82` `metadata_consistent` samples:
- **Consistent published `M` (`n = 50`)**: `NCBI XIST = 0.00–4.11 log2-CPM` (median `1.15`), `NCBI Y6_mean = 5.07–6.34` (median `5.82`).
- **Consistent published `F` (`n = 32`)**: `NCBI XIST = 9.44–10.72 log2-CPM` (median `10.19`), `NCBI Y6_mean = 0.01–1.24` (median `0.20`).

### 2.2 Complete Evidence Table for All `16` Non-Consistent Samples

| Idx | Sample Title | Donor | Lesion | Pub Sex | Active Non-rRNA | NCBI `XIST` raw (`log2CPM`) | NCBI `Y6` sum (`mean`) | `Y6 >=2` (`-top1`) | Author `XIST` (`Y6 mean`) | Classification | Evidence Rationale |
|---:|---|---|---|---|---:|---:|---:|---:|---:|---|---|
| 8 | `C5_Sample_8` | `C5` | `WM` | `F` | 17,063,444 | 7 (`0.50`) | 7,063 (`5.74`) | `6/6` (`5`) | `0.39` (`6.08`) | `sex_marker_discordant` | High-depth multi-marker `Y+/XIST-` contradicts published `F` |
| 10 | `C5_Sample_10` | `C5` | `WM` | `F` | 12,927,192 | 7 (`0.62`) | 7,050 (`6.07`) | `6/6` (`5`) | `0.25` (`6.29`) | `sex_marker_discordant` | High-depth multi-marker `Y+/XIST-` contradicts published `F` |
| 13 | `C5_Sample_13` | `C5` | `WM` | `F` | 20,477,011 | 16 (`0.83`) | 11,107 (`6.12`) | `6/6` (`5`) | `0.39` (`6.37`) | `sex_marker_discordant` | High-depth multi-marker `Y+/XIST-` contradicts published `F` |
| 25 | `C5_Sample_25` | `C5` | `WM` | `F` | 38,305,454 | 31 (`0.86`) | 12,594 (`5.56`) | `6/6` (`5`) | `0.59` (`5.93`) | `sex_marker_discordant` | High-depth multi-marker `Y+/XIST-` contradicts published `F` |
| 33 | `C5_Sample_33` | `C5` | `WM` | `F` | 26,319,780 | 30 (`1.10`) | 11,896 (`5.90`) | `6/6` (`5`) | `0.88` (`6.19`) | `sex_marker_discordant` | High-depth multi-marker `Y+/XIST-` contradicts published `F` |
| 30 | `MS8_Sample_30` | `MS8` | `NAWM` | `M` | 25,164,832 | 42,430 (`10.72`) | 1 (`0.01`) | `0/6` (`0`) | `10.43` (`0.01`) | `sex_marker_discordant` | High-depth multi-marker `XIST+/Y-` contradicts published `M` |
| 31 | `MS3_Sample_31` | `MS3` | `NAWM` | `F` | 37,502,756 | 47 (`1.17`) | 14,495 (`5.84`) | `6/6` (`5`) | `1.01` (`6.15`) | `sex_marker_discordant` | High-depth multi-marker `Y+/XIST-` contradicts published `F` |
| 73 | `MS10_Sample_73` | `MS10` | `AL` | `F` | 57,332,113 | 461 (`3.18`) | 25,394 (`5.90`) | `6/6` (`5`) | `1.64` (`6.13`) | `sex_marker_discordant` | High-depth `Y+/XIST-` contradicts `F`; also in `73/76/78` triplicate |
| 78 | `MS2_Sample_78` | `MS2` | `IL` | `F` | 129,173,493 | 1,064 (`3.21`) | 56,883 (`5.89`) | `6/6` (`5`) | `1.32` (`6.13`) | `sex_marker_discordant` | High-depth `Y+/XIST-` contradicts `F`; also in `73/76/78` triplicate |
| 52 | `MS4_Sample_52` | `MS4` | `NAWM` | `M` | 3,033,152 | 207 (`6.11`) | 949 (`5.33`) | `6/6` (`5`) | `5.91` (`5.75`) | **`inconclusive`** | **Genuine mixed `XIST+/Y+` signal** (`TSIX = 4.49`, `6/6` Y markers); `62.7%` rRNA |
| 32 | `C2_Sample_32` | `C2` | `WM` | `M` | 15,982,591 | 8 (`0.59`) | 1,987 (`3.36`) | `5/6` (`4`) | `0.45` (`3.79`) | **`inconclusive`** | Low `XIST` (`0.59`) but attenuated `Y6_mean` (`3.36` vs `5.07–6.34` clean `M`); `75.96%` rRNA |
| 82 | `MS7_Sample_82` | `MS7` | `RL` | `M` | 473,066 | 683 (`10.50`) | 32 (`3.32`) | `5/6` (`4`) | `10.29` (`3.76`) | **`inconclusive`** | **Mixed `XIST+/Y+`** (`TSIX = 8.89` + `5/6` Y markers) under `97.95%` rRNA collapse |
| 81 | `MS3_Sample_81` | `MS3` | `RL` | `F` | 413,224 | 550 (`10.38`) | 11 (`1.53`) | `2/6` (`1`) | `10.28` (`1.83`) | **`inconclusive`** | High `XIST` + trace Y (`11` reads) under `97.93%` rRNA collapse (`<500k`) |
| 79 | `MS10_Sample_79` | `MS10` | `AL` | `F` | 211,314 | 2 (`3.39`) | 46 (`4.79`) | `6/6` (`5`) | `4.45` (`5.82`) | **`inconclusive`** | Apparent `Y+` (`46` reads) under extreme `<500k` depth (`98.30%` rRNA) |
| 83 | `MS9_Sample_83` | `MS9` | `IL` | `F` | 319,150 | 5 (`4.06`) | 68 (`4.93`) | `6/6` (`5`) | `4.34` (`5.87`) | **`inconclusive`** | Apparent `Y+` (`68` reads) under extreme `<500k` depth (`98.53%` rRNA) |
| 21 | `MS4_Sample_21` | `MS4` | `CA` | `M` | *Omitted* | *N/A* | *N/A* | *N/A* | `5.35` (`3.39`) | **`insufficient_data`** | Omitted in NCBI; `25,138` author counts (`XIST = 1`, `Y6_sum = 9`) |

**Single-marker independence**: Every male-like `sex_marker_discordant` sample retains `5/6` specific Y markers `>= 2.0 log2-CPM` after dropping its highest-expressed Y marker, and `MS8_Sample_30` shows `42,430` `XIST` reads (`10.72 log2-CPM`), `TSIX = 8.76 log2-CPM`, and `1` total read across all `6` Y markers (`0/6`). None of the `9` discordances depends on a single gene or single matrix.

> [!CAUTION]
> **Strict Epistemic Rule**: Sex-marker discordance proves only that observed chrX/chrY transcript abundance contradicts published donor sex metadata. **This audit does NOT infer corrected biological sex, corrected donor labels, or specific swap pairs (e.g., `MS8_Sample_30 <-> MS3_Sample_31` or `C5` misannotation).** Resolving donor identity would require SNP/genotype verification from raw sequencing reads (`SRA`).

---

## 3. Near-Duplicate Expression Investigation (`4,656` NCBI Pairs)

All `4,656` pairwise sample comparisons in the `97`-sample NCBI matrix were evaluated across three distinct feature sets — all active non-rRNA (`37,727`), active protein-coding (`19,398`), and expressed active non-rRNA (`21,601`, `>= 10` counts in `>= 50%` of samples) — plus Author-matrix replication and a **top-100 dominant-gene leave-out test** (`data/interim/geo/GSE138614/qc-governance/near_duplicate_investigation.json` and `near_duplicate_pairs.csv`).

### 3.1 Cohort Background Distribution (`21,601` Expressed Non-rRNA Genes)

- **Same labeled donor**: median z-score Pearson `r = 0.2205`, maximum `r = 0.8786` (`C2_Sample_58` vs `C2_Sample_61`, same control donor `WM`).
- **Different labeled donor**: median z-score Pearson `r = -0.0435`, 99th percentile `r = 0.5714`, maximum `r = 0.9806` (triplicate pair `MS1_Sample_76` vs `MS2_Sample_78`).

### 3.2 Complete Table of All `12` Cohort Pairs with `z-score r >= 0.80`

| Pair (`Sample 1` vs `Sample 2`) | Donors / Lesions | SRA Runs (`Spots`) | rRNA % (`1` / `2`) | Expr `log2CPM r` | Expr `z-score r` | **Excl Top-100 `z r`** | Expr `MAD` (`p90`) | Top-1000 Jaccard | Protein-Coding `z r` | Author `z r` | Classification |
|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| `MS1_Sample_76` vs `MS2_Sample_78` | `MS1 (AL)` vs `MS2 (IL)` | `SRR10248479` (`301.5M`) vs `SRR10248481` (`297.1M`) | `6.51%` / `16.95%` | **0.99838** | **0.98063** | **0.98056** | **0.0599** (`0.201`) | **0.9685** | **0.97149** | **0.97422** | **`near_duplicate_signal`** |
| `MS10_Sample_73` vs `MS2_Sample_78` | `MS10 (AL)` vs `MS2 (IL)` | `SRR10248476` (`122.0M`) vs `SRR10248481` (`297.1M`) | `6.08%` / `16.95%` | **0.99814** | **0.97659** | **0.97650** | **0.0685** (`0.226`) | **0.9666** | **0.96622** | **0.97138** | **`near_duplicate_signal`** |
| `MS10_Sample_73` vs `MS1_Sample_76` | `MS10 (AL)` vs `MS1 (AL)` | `SRR10248476` (`122.0M`) vs `SRR10248479` (`301.5M`) | `6.08%` / `6.51%` | **0.99816** | **0.97590** | **0.97581** | **0.0688** (`0.226`) | **0.9704** | **0.96999** | **0.96943** | **`near_duplicate_signal`** |
| `C2_Sample_58` vs `C2_Sample_61` | `C2 (WM)` vs `C2 (WM)` | `SRR10248461` (`72.2M`) vs `SRR10248464` (`51.4M`) | `2.46%` / `5.19%` | 0.99265 | 0.87858 | 0.87815 | 0.1612 (`0.405`) | 0.8797 | 0.81047 | 0.87241 | `no_material_similarity_signal` |
| `C4_Sample_28` vs `C4_Sample_34` | `C4 (WM)` vs `C4 (WM)` | `SRR10248431` (`40.9M`) vs `SRR10248437` (`59.2M`) | `1.92%` / `3.98%` | 0.98979 | 0.87301 | 0.87274 | 0.1933 (`0.523`) | 0.8727 | 0.79993 | 0.84670 | `no_material_similarity_signal` |
| `MS6_Sample_47` vs `MS6_Sample_51` | `MS6 (NAWM)` vs `MS6 (NAWM)` | `SRR10248450` (`46.3M`) vs `SRR10248454` (`61.1M`) | `6.88%` / `9.20%` | 0.98995 | 0.85213 | 0.85224 | 0.1722 (`0.484`) | 0.8779 | 0.72890 | 0.82551 | `no_material_similarity_signal` |
| `MS4_Sample_85` vs `MS4_Sample_90` | `MS4 (IL)` vs `MS4 (AL)` | `SRR10248488` (`69.1M`) vs `SRR10248493` (`77.6M`) | `26.11%` / `58.47%` | 0.98420 | 0.84718 | 0.84691 | 0.2464 (`0.596`) | 0.7452 | 0.78501 | 0.83579 | `no_material_similarity_signal` |
| `C1_Sample_57` vs `C1_Sample_59` | `C1 (WM)` vs `C1 (WM)` | `SRR10248460` (`81.1M`) vs `SRR10248462` (`84.0M`) | `6.05%` / `2.57%` | 0.98741 | 0.83961 | 0.83955 | 0.1840 (`0.502`) | 0.8399 | 0.80354 | 0.82868 | `no_material_similarity_signal` |
| `MS6_Sample_66` vs `MS6_Sample_67` | `MS6 (AL)` vs `MS6 (AL)` | `SRR10248469` (`46.9M`) vs `SRR10248470` (`67.0M`) | `21.88%` / `39.27%` | 0.97585 | 0.83555 | 0.83495 | 0.3626 (`0.937`) | 0.6779 | 0.78585 | 0.82711 | `no_material_similarity_signal` |
| `MS6_Sample_70` vs `MS6_Sample_72` | `MS6 (IL)` vs `MS6 (AL)` | `SRR10248473` (`62.3M`) vs `SRR10248475` (`61.9M`) | `28.02%` / `28.00%` | 0.98270 | 0.83423 | 0.83428 | 0.2666 (`0.649`) | 0.7699 | 0.77330 | 0.81529 | `no_material_similarity_signal` |
| `C1_Sample_57` vs `C1_Sample_60` | `C1 (WM)` vs `C1 (WM)` | `SRR10248460` (`81.1M`) vs `SRR10248463` (`236.5M`) | `6.05%` / `11.73%` | 0.98624 | 0.83086 | 0.83047 | 0.1657 (`0.556`) | 0.7841 | 0.77455 | 0.82511 | `no_material_similarity_signal` |
| `MS2_Sample_75` vs `MS2_Sample_88` | `MS2 (IL)` vs `MS2 (IL)` | `SRR10248478` (`82.9M`) vs `SRR10248491` (`111.7M`) | `4.98%` / `4.75%` | 0.98921 | 0.80134 | 0.80037 | 0.1807 (`0.471`) | 0.8198 | 0.72183 | 0.77235 | `no_material_similarity_signal` |

### 3.3 Scientific Interpretation & Boundaries

- **Why the `73/76/78` signal is undeniably real at the expression level**: Removing the top-100 most abundant genes changes `z-score Pearson` by `< 0.0001` (`0.98063 -> 0.98056`); median absolute gene difference across `21,601` expressed genes is `0.060–0.069 log2-CPM` (roughly `3x` tighter than the closest legitimate same-donor biopsies `0.161–0.363`); and all three samples exhibit virtually identical sex-marker profiles (`XIST = 3.18–3.21`, `TSIX = 2.83–2.97`, `Y6_mean = 5.89–5.90`).
- **Why this is NOT an exact file copy**: The three SRA runs have distinct total spot counts (`122.0M`, `301.5M`, `297.1M`) and `MS2_Sample_78` has higher residual rRNA (`16.95%` vs `6.08%`/`6.51%`), consistent with separate sequencing runs or library preparations from highly similar or shared RNA/cDNA material — **not** literal file duplication.
- **What cannot be claimed**: Without SNP/genotype concordance from raw FASTQ/BAM reads, we **cannot prove** biological duplication, rule out unusual technical library pooling/cross-contamination, or prove that `MS1_Sample_76` (the only member matching its published donor sex `M`) is the true unmodified `MS1` biopsy. Therefore, `MS10_Sample_73` and `MS2_Sample_78` are classified `excluded_pending_owner_approval` (failing both near-duplicate and sex-marker QC), while `MS1_Sample_76` is classified `possible_duplicate` and conservatively excluded in `S4`/`S5a`/`S5b` pending owner sign-off.

---

## 4. Donor-by-Donor Paired PMS Cohort Audit (`MS1, MS3, MS4, MS5, MS6, MS8, MS9`)

To assess the concrete impact of candidate QC and governance rules on the BIO-003/BIO-005 primary paired design (`pooled focal MS white-matter lesion vs NAWM` within progressive MS donors), all `59` samples across the `7` candidate paired donors were evaluated under six explicit, reproducible scenarios (`data/interim/geo/GSE138614/qc-governance/scenario_paired_eligibility.json` and `paired_pms_donor_sample_audit.csv`):

- **`S1` (`S1_no_exclusions_flags_only`)**: No exclusions applied (flags only; baseline inventory `59` samples).
- **`S2` (`S2_exclude_rrna_gt_90pct`)**: Exclude `MS4_Sample_21` (omitted in NCBI) + `>90%` annotated rRNA failures.
- **`S3` (`S3_sensitivity_exclude_rrna_gt_50pct`)**: Exclude `MS4_Sample_21` + `>50%` annotated rRNA sensitivity threshold.
- **`S4` (`S4_exclude_identity_uncertain`)**: Exclude `MS4_Sample_21` + `sex_marker_discordant` + `sex_marker_inconclusive` + `near_duplicate_signal` + unresolved/ambiguous crosswalk.
- **`S5a` (`S5a_combined_conservative_rrna90`)**: Union of `S2` and `S4` (primary conservative governance candidate).
- **`S5b` (`S5b_combined_conservative_rrna50`)**: Union of `S3` and `S4` (strict sensitivity conservative candidate).

### 4.1 Donor-by-Donor Retained Sample Matrix (`NAWM / Focal`)

| Donor | Pub Sex | `S1` (None) | `S2` (`>90%` rRNA) | `S3` (`>50%` rRNA) | `S4` (Identity) | **`S5a` (Cons. 90%)** | **`S5b` (Cons. 50%)** | Samples Excluded in `S5a` (`+` Additional in `S5b`) |
|---|---|---:|---:|---:|---:|---:|---:|---|
| **`MS1`** | `M` | `3 / 3` | `3 / 3` | `3 / 2` | `3 / 2` | **`3 / 2`** | **`3 / 1`** | `MS1_Sample_76` (`possible_duplicate`) `+ MS1_Sample_74` (`61.6%` rRNA) |
| **`MS3`** | `F` | `5 / 4` | `4 / 3` | `4 / 3` | `4 / 3` | **`3 / 3`** | **`3 / 3`** | `MS3_Sample_27` (`97.8%`), `MS3_Sample_31` (`sex_disc`), `MS3_Sample_81` (`97.9%` + `inconc`) |
| **`MS4`** | `M` | `2 / 8` | `2 / 6` | `1 / 5` | `1 / 7` | **`1 / 6`** | **`1 / 5`** | `MS4_Sample_21` (`25k`), `MS4_Sample_29` (`96.7%`), `MS4_Sample_52` (`mixed sex` + `62.7%`) `+ MS4_Sample_90` (`58.5%`) |
| **`MS5`** | `F` | `4 / 2` | `4 / 2` | `4 / 2` | `4 / 2` | **`4 / 2`** | **`4 / 2`** | *None* |
| **`MS6`** | `M` | `2 / 9` | `2 / 8` | `2 / 7` | `2 / 9` | **`2 / 8`** | **`2 / 7`** | `MS6_Sample_38` (`97.7%`) `+ MS6_Sample_97` (`74.9%`) |
| **`MS8`** | `M` | `4 / 5` | `4 / 4` | `4 / 4` | `3 / 5` | **`3 / 4`** | **`3 / 4`** | `MS8_Sample_30` (`sex_disc`), `MS8_Sample_37` (`95.1%`) |
| **`MS9`** | `F` | `1 / 7` | `1 / 6` | `1 / 5` | `1 / 6` | **`1 / 6`** | **`1 / 5`** | `MS9_Sample_83` (`98.5%` + `inconc`) `+ MS9_Sample_93` (`50.5%` annot / `47.9%` nuc) |
| **Total Retained** | — | **`21 / 38` (`59`)** | **`20 / 32` (`52`)** | **`19 / 28` (`47`)** | **`18 / 34` (`52`)** | **`17 / 31` (`48`)** | **`17 / 27` (`44`)** | **Eligible paired donors: `7/7` across all scenarios (`ineligible = []`)** |

### 4.2 Honest Fragility, Non-Paired Arm Impact, and Inferential Limitations

- **Zero paired donors become ineligible under `S1`–`S5b`**, **but three donors operate at a single-sample margin**:
  1. **`MS4`** retains only **`1` NAWM** (`MS4_Sample_42`) under `S3`, `S4`, `S5a`, and `S5b` once mixed-sex/62.7%-rRNA `MS4_Sample_52` is excluded.
  2. **`MS9`** already had only **`1` NAWM** (`MS9_Sample_48`) at baseline (`S1`); it has zero NAWM redundancy.
  3. **`MS1`** drops to **`1` focal lesion** (`MS1_Sample_71`) under `S5b` (when both `MS1_Sample_76` and `MS1_Sample_74` are excluded).
- **Impact outside the 7-donor paired cohort (secondary MS-vs-Control and lesion-stage arms)**:
  - Control donor **`C5`** loses **`5/5` WM samples** (`sex_marker_discordant`), reducing clean control donors from `5` to `4` (`C1, C2, C3, C4`), and `C2`/`C3` carry unresolved UK MS Tissue Bank order-inference uncertainty (with `C2_Sample_32` also flagged for `75.96%` rRNA and attenuated Y markers).
  - Unpaired MS donor **`MS10`** loses both `AL` samples (`MS10_Sample_73` near-duplicate/sex-discordant and `MS10_Sample_79` `98.30%` rRNA), leaving only `CA` (`MS10_Sample_39`) and `RL` (`MS10_Sample_7`).
  - Unpaired MS donor **`MS2`** loses `3/6` samples (`MS2_Sample_77` `94.6%`, `MS2_Sample_80` `97.2%`, `MS2_Sample_78` near-duplicate/sex-discordant), leaving `3` `IL` samples (`MS2_Sample_69, 75, 88`).
  - Unpaired MS donor **`MS7`** loses `MS7_Sample_82` (`97.95%` rRNA + mixed sex), leaving `3` samples (`MS7_Sample_2, 86, 91`).
- **Distinction from BIO-003.1 reaffirmed**: Retaining `7/7` paired donors under `S5a` (`48` samples) and `S5b` (`44` samples) demonstrates **technical/exploratory feasibility only** — it remains a small post-mortem donor cohort (`n = 7` donors) and does **not** establish adequate statistical power or confirmatory inference.

---

## 5. Matrix Comparability & Preprocessing Sensitivity (NCBI vs. Author)

Quantitative comparison across the `97` shared samples and `26,178` BIO-008 1:1 matched genes (`data/interim/geo/GSE138614/qc-governance/matrix_comparability_audit.json`):

| Metric | Value | Interpretation |
|---|---:|---|
| Shared samples | `97` | `MS4_Sample_21` (`G58-21`, `25,138` author counts) omitted in NCBI |
| Shared 1:1 genes (`EnsemblGeneID` crosswalk) | `26,178` | Excludes NCBI nuclear 45S/28S/18S and MT `RNR1`/`RNR2` (`EnsemblGeneID = NA`) |
| Library-size rank Spearman (**raw NCBI** vs Author) | `0.37798` | Severely scrambled by nuclear/MT rRNA + discontinued rDNA features |
| Library-size rank Spearman (**NCBI Strategy C active non-rRNA** vs Author) | **`0.98582`** | Near-monotonic agreement once rRNA + non-active features are removed |
| Expressed-gene count (`>=10`) rank Spearman | **`0.98936`** | Almost identical library-complexity ranking across matrices |
| Shared-gene `log2(CPM+1)` Pearson (`min / median / max`) | `0.9198 / 0.9651 / 0.9696` | High sample-level concordance across the `26,178` matched genes |
| Shared-gene count ratio Author / NCBI (`min / median / max`) | `0.3497 / 0.8266 / 0.8973` | Expected quantification difference (`HISAT2+featureCounts` vs author `STAR/GRCh37` + GENCODE exon/strand rules) |
| TMM factor Spearman (NCBI Strategy C `37,727` vs Author `50,803`) | `0.50133` | Reflects non-overlapping ncRNA/lncRNA/snRNA/scRNA feature universes (`37,727` vs `50,803`) |
| TMM factor Spearman (**restricted to shared `26,178` genes**) | **`0.70170`** | Improves substantially on identical gene space; remaining spread reflects gene-length/exon-definition & alignment differences |
| TMM factor range across `97` samples (NCBI Strat C vs Author) | `0.7095–1.2079` vs `0.7670–1.2744` | Nearly identical tight spread (`1.70x` vs `1.66x`) |
| Low-depth (`< 1M`) sample agreement among `97` shared | `8` Author `<1M` vs `7` NCBI `<1M` (`8` NCBI `<2M`) | `MS2_Sample_80` sits at `788,780` Author / `1,180,651` NCBI (and fails `>90%` rRNA at `97.22%` regardless) |

**Preprocessing recommendation for owner review before BIO-009**:
- **Primary candidate matrix**: **NCBI `GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz` filtered to Strategy C (`37,727` active non-rRNA features — excluding all `39` `GeneType == "rRNA"` features AND all `1,610` `Status != "active"` `discontinued`/`secondary` features)**, because (1) sample column names are authoritative GEO `GSM` accessions (zero reliance on inferred `G58-*` mapping), (2) GRCh38.p13 RefSeq alignment is uniform, and (3) Strategy C removes both nuclear/MT rRNA and the `LOC112268284` / `LOC107987206` artifacts while aligning `0.98582` with Author library depth.
- **Secondary sensitivity matrix**: **Author `GSE138614_countMatrix.txt.gz`** (restricted to the `94` BIO-008 `strongly_supported` mapped samples) as a BIO-005 pipeline-concordance sensitivity check.
- **Do NOT use** raw unfiltered NCBI (`39,376`) or Strategy B (`39,337`, rRNA-only removal without excluding `Status != "active"`), as both retain severe normalization distortion (`549.93x` and `9.46x` TMM `max/min`).

---

## 6. Provisional Sample-Governance Framework (Pending Owner Sign-Off)

Every sample in the `98`-sample inventory has been assigned exactly one provisional governance label in `data/interim/geo/GSE138614/qc-governance/provisional_sample_governance.csv` (**zero automatic removals applied**):

| Provisional Governance Label | Total Samples (`n = 98`) | In 7-Donor Paired Cohort (`n = 59`) | Outside Paired Cohort (`n = 39`) | Operational Meaning |
|---|---:|---:|---:|---|
| `eligible_candidate` | **62** | **44** | **18** | Clean technical QC (`<=50%` rRNA), sex-marker consistent, unique crosswalk, no duplicate signal |
| `technical_qc_flag` | **4** | **4** | **0** | `50%–75%` annotated rRNA with healthy non-rRNA depth (`7.9M–28.0M`), clean identity; retain in `S5a`, exclude in `S5b` |
| `identity_uncertain` | **11** | **1** | **10** | `MS4_Sample_52` (mixed `XIST+/Y+` + `62.7%` rRNA; excluded in `S4`/`S5`) + `10` `C2`/`C3` control samples (`bank_id_order_inferred`; `C2_Sample_32` also `76.0%` rRNA + attenuated Y) |
| `possible_duplicate` | **1** | **1** | **0** | `MS1_Sample_76` (sex-consistent with `MS1` and technically deep, but part of `r = 0.998` cross-donor triplicate; conservatively excluded in `S4`/`S5a`/`S5b`) |
| `excluded_pending_owner_approval` | **20** | **9** | **11** | `1` omitted/25k (`MS4_Sample_21`), `10` `>90%` rRNA failures, `7` high-depth `sex_marker_discordant` (`C5` x5, `MS8_Sample_30`, `MS3_Sample_31`), `2` dual `near_duplicate` + `sex_marker_discordant` (`MS10_Sample_73`, `MS2_Sample_78`) |

### 6.1 Complete Decision Table for All `36` Non-`eligible_candidate` Samples

| Idx | GSM | Sample Title | Donor (Lesion) | Paired? | Provisional Label | Conf. | Primary Evidence / Reason | Donor-Pairing Consequence & Sensitivity Retention |
|---:|---|---|---|---|---|---|---|---|
| 21 | `GSM4114316` | `MS4_Sample_21` | `MS4` (`CA`) | Yes | `excluded_pending_owner_approval` | High | Omitted in NCBI; `25,138` author counts; `sex_marker_insufficient_data`; `crosswalk_unresolved` | `MS4` retains `1 NAWM + 6 focal` (`S5a`) / `1 + 5` (`S5b`). Cannot include in NCBI arm. |
| 27 | `GSM4114322` | `MS3_Sample_27` | `MS3` (`NAWM`) | Yes | `excluded_pending_owner_approval` | High | `97.80%` rRNA (`691k` active non-rRNA, `8,817` genes) | `MS3` retains `3 NAWM + 3 focal` (`S5a`/`S5b`). Low-depth sensitivity only. |
| 29 | `GSM4114324` | `MS4_Sample_29` | `MS4` (`CA`) | Yes | `excluded_pending_owner_approval` | High | `96.65%` rRNA (`714k` active non-rRNA, `7,077` genes) | `MS4` retains `1 NAWM + 6 focal` (`S5a`) / `1 + 5` (`S5b`). Low-depth sensitivity only. |
| 37 | `GSM4114332` | `MS8_Sample_37` | `MS8` (`CA`) | Yes | `excluded_pending_owner_approval` | High | `95.06%` rRNA (`2.52M` active non-rRNA, `14,291` genes) | `MS8` retains `3 NAWM + 4 focal` (`S5a`/`S5b`). Low-depth sensitivity only. |
| 38 | `GSM4114333` | `MS6_Sample_38` | `MS6` (`CA`) | Yes | `excluded_pending_owner_approval` | High | `97.72%` rRNA (`686k` active non-rRNA, `7,873` genes) | `MS6` retains `2 NAWM + 8 focal` (`S5a`) / `2 + 7` (`S5b`). Low-depth sensitivity only. |
| 77 | `GSM4114372` | `MS2_Sample_77` | `MS2` (`AL`) | No | `excluded_pending_owner_approval` | High | `94.63%` rRNA (`2.93M` active non-rRNA, `15,888` genes) | Outside 7-donor paired cohort. Low-depth sensitivity only. |
| 79 | `GSM4114374` | `MS10_Sample_79` | `MS10` (`AL`) | No | `excluded_pending_owner_approval` | High | `98.30%` rRNA (`211k` active non-rRNA, `2,200` genes) + `sex_marker_inconclusive` | Outside 7-donor paired cohort (`MS10` loses remaining `AL`). Low-depth sensitivity only. |
| 80 | `GSM4114375` | `MS2_Sample_80` | `MS2` (`IL`) | No | `excluded_pending_owner_approval` | High | `97.22%` rRNA (`1.18M` active non-rRNA, `11,444` genes) | Outside 7-donor paired cohort. Low-depth sensitivity only. |
| 81 | `GSM4114376` | `MS3_Sample_81` | `MS3` (`RL`) | Yes | `excluded_pending_owner_approval` | High | `97.93%` rRNA (`413k` active non-rRNA, `6,220` genes) + `sex_marker_inconclusive` | `MS3` retains `3 NAWM + 3 focal` (`S5a`/`S5b`). Low-depth sensitivity only. |
| 82 | `GSM4114377` | `MS7_Sample_82` | `MS7` (`RL`) | No | `excluded_pending_owner_approval` | High | `97.95%` rRNA (`473k` active non-rRNA, `7,293` genes) + mixed `XIST+/Y+` `inconclusive` | Outside 7-donor paired cohort. Low-depth sensitivity only. |
| 83 | `GSM4114378` | `MS9_Sample_83` | `MS9` (`IL`) | Yes | `excluded_pending_owner_approval` | High | `98.53%` rRNA (`319k` active non-rRNA, `4,077` genes) + `sex_marker_inconclusive` | `MS9` retains `1 NAWM + 6 focal` (`S5a`) / `1 + 5` (`S5b`). Low-depth sensitivity only. |
| 30 | `GSM4114325` | `MS8_Sample_30` | `MS8` (`NAWM`) | Yes | `excluded_pending_owner_approval` | High | High-depth `sex_marker_discordant` (`XIST = 10.72`, `Y6 = 0/6`, published `M`) | `MS8` retains `3 NAWM + 4 focal` (`S5a`/`S5b`). Exclude unless identity SNP-verified. |
| 31 | `GSM4114326` | `MS3_Sample_31` | `MS3` (`NAWM`) | Yes | `excluded_pending_owner_approval` | High | High-depth `sex_marker_discordant` (`XIST = 1.17`, `Y6 = 6/6`, published `F`) | `MS3` retains `3 NAWM + 3 focal` (`S5a`/`S5b`). Exclude unless identity SNP-verified. |
| 8, 10, 13, 25, 33 | `GSM4114303/05/08/20/28` | `C5_Sample_8, 10, 13, 25, 33` (5 samples) | `C5` (`WM`) | No | `excluded_pending_owner_approval` | High | All `5/5` high-depth `sex_marker_discordant` (`XIST = 0.50–1.10`, `Y6 = 6/6`, published `F`) | Outside paired cohort; reduces secondary control donors `5 -> 4`. Retain only if donor sex metadata is officially clarified. |
| 73 | `GSM4114368` | `MS10_Sample_73` | `MS10` (`AL`) | No | `excluded_pending_owner_approval` | High | `near_duplicate_signal` (`r = 0.998`) + `sex_marker_discordant` (published `F`) + `crosswalk_ambiguous` | Outside paired cohort. Exclude from primary and standard sensitivity. |
| 78 | `GSM4114373` | `MS2_Sample_78` | `MS2` (`IL`) | No | `excluded_pending_owner_approval` | High | `near_duplicate_signal` (`r = 0.998`) + `sex_marker_discordant` (published `F`) + `crosswalk_ambiguous` | Outside paired cohort. Exclude from primary and standard sensitivity. |
| 76 | `GSM4114371` | `MS1_Sample_76` | `MS1` (`AL`) | Yes | **`possible_duplicate`** | High | `near_duplicate_signal` (`r = 0.998` with `73` & `78`) + `crosswalk_ambiguous`; sex-consistent (`M`) & deep (`139.2M`) | `MS1` retains `3 NAWM + 2 focal` (`S5a`) / `3 + 1` (`S5b`). Conservatively excluded in `S4`/`S5a`/`S5b` pending owner sign-off; sensitivity-only retention if source hypothesis tested. |
| 52 | `GSM4114347` | `MS4_Sample_52` | `MS4` (`NAWM`) | Yes | **`identity_uncertain`** | Mod. | Genuine mixed `XIST+/Y+` (`XIST = 6.11`, `Y6 = 6/6`, `inconclusive`) + `62.70%` rRNA (`3.03M` non-rRNA) | Excluded in `S3`/`S4`/`S5a`/`S5b`; reduces `MS4` to `1` NAWM (`MS4_Sample_42`). Sensitivity check recommended. |
| 32 | `GSM4114327` | `C2_Sample_32` | `C2` (`WM`) | No | **`identity_uncertain`** | Mod. | `75.96%` rRNA + attenuated `Y6_mean = 3.36` (`inconclusive`) + `bank_id_order_inferred_C2_C3` | Outside paired cohort; excluded in `S3`/`S4`/`S5` for secondary control arms. |
| 1, 18, 26, 53, 55, 58, 61, 62, 63 | `9` `C2`/`C3` GSMs | `C2_Sample_18, 58, 61, 62`; `C3_Sample_1, 26, 53, 55, 63` | `C2`/`C3` (`WM`) | No | **`identity_uncertain`** | Mod. | Clean expression QC & sex-consistent, but UK MS Tissue Bank IDs (`PDC22`/`PDC29`) order-inferred in BIO-003 | Outside paired cohort; retain in secondary MS-vs-Control arms with explicit covariate-uncertainty disclosure (do not trust donor-specific age/PMI metadata for `C2` vs `C3`). |
| 74 | `GSM4114369` | `MS1_Sample_74` | `MS1` (`AL`) | Yes | **`technical_qc_flag`** | Mod. | `61.58%` rRNA, healthy `21.52M` non-rRNA (`22,000` genes), clean identity | Retain in `S5a` (`MS1` `3 + 2`), exclude in `S5b` (`MS1` `3 + 1`). |
| 90 | `GSM4114385` | `MS4_Sample_90` | `MS4` (`AL`) | Yes | **`technical_qc_flag`** | Mod. | `58.47%` rRNA, healthy `16.77M` non-rRNA (`20,388` genes), clean identity | Retain in `S5a` (`MS4` `1 + 6`), exclude in `S5b` (`MS4` `1 + 5`). |
| 93 | `GSM4114388` | `MS9_Sample_93` | `MS9` (`IL`) | Yes | **`technical_qc_flag`** | Mod. | `50.51%` annotated (`47.92%` nuclear) rRNA, healthy `27.97M` non-rRNA (`23,268` genes) | Retain in `S5a` (`MS9` `1 + 6`), exclude in `S5b` (`MS9` `1 + 5`). |
| 97 | `GSM4114392` | `MS6_Sample_97` | `MS6` (`RL`) | Yes | **`technical_qc_flag`** | Mod. | `74.88%` rRNA, `7.92M` non-rRNA (`18,774` genes), clean identity | Retain in `S5a` (`MS6` `2 + 8`), exclude in `S5b` (`MS6` `2 + 7`). |

### 6.2 Explicit Owner Decisions Required Before BIO-009

Before constructing analysis-ready count matrices in **BIO-009**, the project owner must review and approve:
1. **Primary count matrix & feature filter**: Approve **NCBI Strategy C (`37,727` active non-rRNA features — excluding all `39` `GeneType == "rRNA"` + `1,610` `Status != "active"` features)** as primary, with Author matrix (`94` strongly supported samples) as secondary concordance sensitivity.
2. **Primary sample-exclusion policy**: Approve **`S5a` (`48` paired samples across `7/7` donors; `>90%` rRNA + missing NCBI + identity/duplicate exclusions)** as primary and **`S5b` (`44` paired samples; `>50%` rRNA sensitivity)** as mandatory sensitivity — or specify overrides for `MS1_Sample_76` (`possible_duplicate`), `MS4_Sample_52` (mixed `XIST+/Y+`), or `C5` (`5/5` control discordance).
3. **Optional SRA genotyping decision**: Confirm whether to proceed directly to BIO-009 under conservative exclusion (`S5a`) without downloading raw FASTQs, or to open a separate genotype-verification ticket for the `16` sex-flagged / triplicate samples.

---

## 7. Machine-Readable Artifacts & Reproducibility Commands

All `12` machine-readable outputs under `data/interim/geo/GSE138614/qc-governance/` carry schema version `1.0.0`, UTC generation timestamps, exact tool versions (`Python 3.12.7`, `numpy 2.2.6`, `pandas 2.3.3`, `scipy 1.18.1`), and source SHA-256 checksums:

- `expanded_rrna_feature_classification.csv` — `41` rRNA / rDNA-overlap / secondary-duplicate features sorted by cohort counts
- `per_sample_rrna_qc.csv` — `98`-sample expanded nuclear/MT/discontinued rRNA metrics and TMM scaling factors (`Strategies A–C`)
- `rrna_qc_evidence_audit.json` — Feature-class summary, 4-strategy TMM/MoR stability, pairwise factor Spearman correlations, and epistemic caveats
- `sex_marker_evidence.csv` — `98`-sample raw and normalized `log2(CPM+1)` metrics for all `10` sex markers across both matrices
- `sex_marker_evidence_audit.json` — Panel annotations, `82`-sample consistent reference baselines, and all `16` non-consistent rationales
- `near_duplicate_pairs.csv` & `near_duplicate_investigation.json` — `4,656`-pair background stats + all `12` candidate pairs across `3` NCBI feature sets, Author replication, and top-100 leave-out
- `paired_pms_donor_sample_audit.csv` — `59`-sample donor-by-donor paired cohort audit across `S1`–`S5b`
- `scenario_paired_eligibility.json` — Complete `S1, S2, S3, S4, S5a, S5b` donor eligibility and exclusion lists
- `provisional_sample_governance.csv` — Complete `98`-sample governance decision table
- `matrix_comparability_audit.json` — NCBI vs Author library-size, expressed-gene, shared-gene Pearson, count-ratio, and TMM comparability
- `qc_governance_summary.json` — Consolidated master BIO-008.1 summary

### Exact Verification Commands (Windows PowerShell)

```powershell
# 1. Verify raw BIO-007 files against SHA-256 acquisition manifest
uv run python scripts/acquire_gse138614.py --verify-only

# 2. Re-run independent BIO-008.1 QC evidence & governance audit
uv run python scripts/audit_gse138614_qc_governance.py

# 3. Run offline synthetic unit tests and static analysis
uv run pytest -v
uv run ruff check src tests scripts
uv run ruff format --check src tests scripts
```
