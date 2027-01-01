# BIO-015 — GSE279972 Executable Horizontal Slice Report

> Generated programmatically together with `run_manifest.json` in one execution (same Run ID). Do not edit by hand; regenerate with the command in §11.

- **Run ID:** `bio015-20261230144329-b577db1a`
- **Generated (UTC):** `2026-12-30T14:43:29Z`
- **Revision:** `BIO-015.1` (gate authorization, warning visibility, and reporting corrections; no new scientific analyses)
- **Dataset:** `GSE279972` (Netherlands Brain Bank, Project `1327`; `UKMSTB`-independent provenance)
- **Overall Phase 1 Status:** **`EXPLORATORY_FLAG`**
- **Authorization Decision:** **`AUTHORIZED_EXPLORATORY_ONLY`** — Confounding aligned with the primary contrast was detected (e.g., within-donor RNA-quality imbalance or within-donor batch-contrast confounding). DE/enrichment authorized for exploratory use only; outputs must not be presented as confirmatory results or as validated external replication.
- **DE / Enrichment Executed:** **`True`** (`BIO-010 fgsea`: `True`, `BIO-012 programs`: `True`)
- **Warnings:** `13` total (blocking `0`, exploratory_flag `2`, warning `10`, info `1`); every warning is listed in §3.3 and in `run_manifest.json["warnings"]`.
- **BIO-014 YAML Policy:** Strictly **inactive** (`activated: false`, `consumable_by_pipeline: false`)
- **Epistemic Boundary:** Exploratory external-assessment horizontal slice. Do **not** interpret these outputs as confirmed causality, confirmatory results, or validated external replication.

## 1. Working Governance Decisions (`G1`–`G6`)

| Gate | BIO-015 Working Decision |
| :--- | :--- |
| `G1` | Acquire only the official 43.4 MB GSE279972_RAW.tar; defer FASTQs and Zenodo. |
| `G2` | Complete four mandatory Phase 1 verification gates before differential expression. |
| `G3` | No universal RQN hard cutoff; report sensitivity scenarios. |
| `G4` | Primary estimand: paired Focal Lesion vs PLWM; mandatory stage/morphology stratification; preserve six-donor Focal vs NAWM bridge. |
| `G5` | Retain IgV genes in primary analysis; IgV-excluded sensitivity; freeze BIO-010/012 programs before inspecting GSE279972 expression results. |
| `G6` | GSE283092 is not independent replication until NBB donor overlap is resolved. |

## 2. Archive Verification, Parsing & Reconciliation

- **HTSeq `.count.txt.gz` files parsed:** `109` (inventory samples: `109`)
- **Exact 1:1 reconciliation:** `True` (missing: `0`, extra: `0`, unexpected files: `0`)
- **Gene features parsed:** `61541` (HTSeq summary rows present: `0`)
- **GRCh38.p13 mapping:** `26526` unique 1:1 Entrez GeneIDs, `98` ambiguous multi-NCBI, `34917` unmapped Ensembl IDs.
- **Feature flags:** `rRNA=532`, `MT-=37`, `IgV=330`, `IgC=60`, `protein_coding=19208`, `ncRNA=6582`, `pseudo=441`.

## 3. Phase 1 Verification Gates & Authorization (`G2`)

### 3.1 Authorization Rules

| Status | DE / Enrichment | Decision | Rule |
| :--- | :--- | :--- | :--- |
| `PASS` | `allowed` | `AUTHORIZED` | No material warnings; DE/enrichment authorized. |
| `PASS_WITH_WARNINGS` | `allowed` | `AUTHORIZED_WITH_DISCLOSED_WARNINGS` | Legitimate technical or scientific warnings exist; DE/enrichment authorized provided every warning is disclosed in the run manifest, CLI output, and report. |
| `EXPLORATORY_FLAG` | `allowed` | `AUTHORIZED_EXPLORATORY_ONLY` | Confounding aligned with the primary contrast was detected (e.g., within-donor RNA-quality imbalance or within-donor batch-contrast confounding). DE/enrichment authorized for exploratory use only; outputs must not be presented as confirmatory results or as validated external replication. |
| `BLOCKED` | `not allowed` | `NOT_AUTHORIZED` | DE/enrichment not authorized. Triggered by inexact sample reconciliation, fewer than 2 complete paired donors, reported-vs-transcriptomic sex discordance, or cross-donor near-duplicate expression profiles (sample-identity integrity failures). |

- **Override policy:** No override mechanism is implemented in BIO-015.1. Sample-identity integrity failures (sex discordance, cross-donor near-duplicates) block DE/enrichment unconditionally and require sample-identity investigation plus an owner-approved code/governance change.
- The overall status is the most severe warning severity across all gates (`blocking` → `BLOCKED`, `exploratory_flag` → `EXPLORATORY_FLAG`, `warning` → `PASS_WITH_WARNINGS`). Post-gate pipeline warnings (§3.3, gates `model_inputs` / `modeling`) are disclosed but do not alter the Phase 1 decision.
- A technical gate `PASS` establishes only the specific integrity check it names; it does not establish statistical model validity or biological replication.

### 3.2 Gate Statuses

| Gate | Status | Key Evidence |
| :--- | :--- | :--- |
| Structural prerequisites | `PASS` | Exact 1:1 reconciliation `True`; complete Focal+PLWM donors `26` (minimum `2`). |
| Gate 1 — Library size & rRNA | `PASS_WITH_WARNINGS` | Assigned counts `295,306`–`39,647,461` (median `20,486,513`); `< 2M`: `4` (Table 1 `105 = 109 − 2 IL − 2 RL` reproduced: `True`); borderline `2M`–`3M`: `3`; rRNA median `0.0014%` (max `0.1431%`). |
| Gate 2 — Chemistry, biotypes & MT burden | `PASS_WITH_WARNINGS` | Median read shares: protein-coding `82.2939%`, ncRNA `3.8931%`, MT- `11.1785%` (max `63.8562%`), IgV `0.0026%`; MT- `> 25%`: `8/109` full cohort, `7/87` primary cohort. |
| Gate 3 — Sex concordance (identity) | `PASS` | `{'concordant': 109}` |
| Gate 4 — Duplicates, batch & confounding | `EXPLORATORY_FLAG` | Pairs `r >= 0.99`: `0` (cross-donor: `0`); PCA variance (PC1–PC3): `[32.01, 12.21, 8.44]`; ependymal composite Ventricle==1 vs 0: `4.446` vs `2.828` (MWU p=`1.47e-03`). |

### 3.3 All Warnings (most severe first)

| # | Severity | Gate | Code | Message |
| ---: | :--- | :--- | :--- | :--- |
| 1 | `exploratory_flag` | `gate4_duplicates_batch_ventricle` | `PRIMARY_WITHIN_DONOR_BATCH_CONFOUNDING` | 2 primary-cohort donors have Focal and PLWM samples in disjoint inferred batches (perfect within-donor batch-contrast confounding): MS07 (Focal: 105379-001; PLWM: 105379-002); MS20 (Focal: 105379-001; PLWM: 105379-002). Donor fixed effects cannot remove this; only Sens_Within_Batch_Dominant (exclusion) and Primary_dupcor_sensitivity (batch covariate without donor fixed effects) address it. |
| 2 | `exploratory_flag` | `gate4_duplicates_batch_ventricle` | `PRIMARY_WITHIN_DONOR_RQN_IMBALANCE` | Within-donor mean RQN is lower in Focal_Lesion than PLWM in 22/26 primary donors (3 opposite, 1 tied; mean diff -0.7978, median diff -0.35; paired t p=5.56e-04, Wilcoxon signed-rank p=4.59e-04). Donor fixed effects remove between-donor differences only; this within-donor imbalance is aligned with the contrast and is not adjusted in the primary model. |
| 3 | `warning` | `gate1_library_size_rrna` | `LIB_LT_2M` | 4 libraries have < 2,000,000 assigned gene counts and are objectively excluded from every modeled contrast except Sens_All_GEO_109_NoLibExclusion: GSM8584374 (ID - 010, MS06, class 6, 295,306), GSM8584422 (ID - 062, MS28, class 4, 885,349), GSM8584453 (ID - 097, MS12, class 4, 403,573), GSM8584454 (ID - 098, MS12, class 6, 1,106,923). |
| 4 | `warning` | `gate1_library_size_rrna` | `LIB_BORDERLINE_2M_3M` | 3 retained libraries have >= 2,000,000 assigned counts but < 3,000,000 active non-rRNA counts (borderline depth; retained in the primary analysis; no >= 3M sensitivity is run in BIO-015): GSM8584378 (MS10, Focal_Lesion, 2,749,071), GSM8584445 (MS05, Focal_Lesion, 2,007,675), GSM8584459 (MS01, Focal_Lesion, 2,538,908). |
| 5 | `warning` | `gate2_chemistry_biotype` | `CHEMISTRY_RRNA_DEPLETION_UNKNOWN` | Exact upstream rRNA-depletion vs poly-A selection kit module cannot be confirmed from HTSeq count tables alone (requires sequencing/protocol manifest or FASTQs). |
| 6 | `warning` | `gate2_chemistry_biotype` | `HTSEQ_STRANDEDNESS_UNKNOWN` | Exact HTSeq -s strandedness flag cannot be inferred from gene count totals; strand mis-specification would bias antisense/overlapping-locus counts. |
| 7 | `warning` | `gate2_chemistry_biotype` | `MT_PCT_GT_25` | 8/109 GEO samples (full cohort) have MT- read share > 25% (max 63.86% in GSM8584456); 7/87 source samples in the primary Focal-vs-PLWM cohort exceed the threshold. No MT% exclusion, adjustment, or sensitivity is performed in BIO-015. |
| 8 | `warning` | `gate4_duplicates_batch_ventricle` | `PCA_RQN_ASSOCIATION` | Leading expression principal components are associated with RQN: PC1 (32.01% var) r=-0.4873, p=1.35e-07; PC2 (12.21% var) r=-0.6257, p=9.59e-13. RNA quality is a major axis of expression variation. |
| 9 | `warning` | `gate4_duplicates_batch_ventricle` | `PCA_BATCH_ASSOCIATION` | Leading expression principal components are associated with inferred GenomeScan batch: PC1 MWU p=4.49e-04. |
| 10 | `warning` | `gate4_duplicates_batch_ventricle` | `CROSS_BATCH_DONORS` | 5 donors have samples in more than one inferred GenomeScan batch (all GEO samples): MS07, MS19, MS20, MS27, MS28. |
| 11 | `warning` | `gate4_duplicates_batch_ventricle` | `PRIMARY_WITHIN_DONOR_RNA_CONC_IMBALANCE` | Within-donor mean RNA concentration is lower in Focal_Lesion than PLWM in 17/26 primary donors (9 opposite, 0 tied; mean diff -11.2502 ng/uL, median diff -10.5015 ng/uL; paired t p=9.02e-03, Wilcoxon signed-rank p=1.30e-02). Donor fixed effects remove between-donor differences only; this within-donor imbalance is aligned with the contrast and is not adjusted in the primary model. |
| 12 | `warning` | `model_inputs` | `RRNA_FEATURES_NOT_PREFILTERED` | 532 rRNA-flagged features were not removed before filterByExpr/TMM (11 tested in the primary model, 1 at BH FDR < 0.05). This diverges from BIO-009 Strategy C non-rRNA filtering; alignment is deferred to BIO-016. |
| 13 | `info` | `model_inputs` | `UNMAPPED_ENSEMBL_FEATURES_TESTED` | 8215 of 26509 primary-model genes lack a GRCh38.p13 NCBI mapping (2326 at BH FDR < 0.05); they enter DE counts but not the Entrez-based BIO-010 fgsea universe. |

### 3.4 Libraries Below 2M Assigned Counts (Excluded From Modeling)

| GSM | Unifying Code | Donor | Class | Assigned Counts | Non-rRNA Counts | RQN | RNA Conc (ng/µL) |
| :--- | :--- | :--- | :--- | ---: | ---: | ---: | ---: |
| `GSM8584374` | `ID - 010` | `MS06` | `6` | `295,306` | `295,302` | `7.0` | `0.4114` |
| `GSM8584422` | `ID - 062` | `MS28` | `4` | `885,349` | `885,338` | `5.1` | `0.1507` |
| `GSM8584453` | `ID - 097` | `MS12` | `4` | `403,573` | `403,566` | `4.9` | `1.0758` |
| `GSM8584454` | `ID - 098` | `MS12` | `6` | `1,106,923` | `1,106,898` | `8.0` | `0.5686` |

### 3.5 Principal-Component Associations (samples with >= 2M assigned counts)

| PC | Variance % | RQN r (p) | RNA conc r (p) | Age r (p) | Batch MWU p | Sex MWU p | Focal vs PLWM MWU p |
| :--- | ---: | :--- | :--- | :--- | :--- | :--- | :--- |
| `PC1` | `32.01` | `-0.4873` (1.35e-07) | `0.1836` (6.08e-02) | `0.0647` (5.12e-01) | `4.49e-04` | `1.36e-01` | `1.68e-06` |
| `PC2` | `12.21` | `-0.6257` (9.59e-13) | `-0.1374` (1.62e-01) | `-0.1489` (1.29e-01) | `1.88e-01` | `3.33e-05` | `2.30e-04` |
| `PC3` | `8.44` | `-0.1011` (3.05e-01) | `-0.1266` (1.98e-01) | `0.1633` (9.59e-02) | `5.74e-01` | `3.44e-03` | `6.67e-01` |

## 4. Primary Cohort Accounting & Contrast Confounding

Counting units used throughout: **donors** are the independent experimental units; **donor-state profiles** are the model observations (one summed pseudobulk profile per donor and tissue state); **source samples** are the GEO libraries summed into those profiles. These counts are never interchangeable.

- **Primary paired cohort:** `26` donors → `52` donor-state profiles, pooling `87` source samples (`53` Focal_Lesion, `34` PLWM).
- **Within-donor RQN imbalance:** Focal mean RQN lower than PLWM in `22/26` donors (higher in `3`, tied in `1`); mean difference `-0.7978`, median `-0.35`; paired t p=`5.56e-04`, Wilcoxon signed-rank p=`4.59e-04`. Donor fixed effects absorb between-donor RNA-quality differences only; this within-donor imbalance is aligned with the contrast and is **not adjusted** in the primary model.
- **Within-donor RNA-concentration imbalance:** Focal lower in `17/26` donors; mean difference `-11.2502` ng/µL, median `-10.5015` ng/µL; Wilcoxon p=`1.30e-02`.
- **High mitochondrial burden (MT- `> 25%`):** `8/109` GEO samples (full cohort; max `63.86%`, `GSM8584456`) and `7/87` primary-cohort source samples: `GSM8584456` (MS12, Focal_Lesion, 63.86%), `GSM8584424` (MS28, Focal_Lesion, 42.72%), `GSM8584371` (MS04, PLWM, 40.99%), `GSM8584370` (MS04, Focal_Lesion, 36.31%), `GSM8584474` (MS27, Focal_Lesion, 31.83%), `GSM8584407` (MS19, PLWM, 30.36%), `GSM8584455` (MS12, PLWM, 25.22%). No MT% exclusion or adjustment is applied in BIO-015.
- **Inferred batch:** `5` donors span both inferred GenomeScan batches across all GEO samples (`MS07`, `MS19`, `MS20`, `MS27`, `MS28`); perfect within-donor batch-contrast confounding in the primary cohort: `MS07` (Focal 105379-001 vs PLWM 105379-002), `MS20` (Focal 105379-001 vs PLWM 105379-002); partial within-donor batch split: `MS27`.

## 5. Donor-Paired Differential Expression & Sensitivities

| Scenario | Tier | Paired Donors | Model Observations | Source Samples Pooled | Genes Tested | BH FDR < 0.05 (Up / Down) |
| :--- | :--- | ---: | :--- | ---: | ---: | ---: |
| `Primary_Focal_vs_PLWM` | `primary` | `26` | `52` donor-state profiles | `87` | `26509` | `12346` (`6916` / `5430`) |
| `Primary_Focal_vs_PLWM_edger_qlf` | `method_cross_check` | `26` | `52` donor-state profiles | `87` | `26509` | `13263` (`7513` / `5750`) |
| `Primary_equal_sample_weighted` | `weighting_sensitivity` | `26` | `52` donor-state mean profiles | `87` | `26509` | `10485` (`4918` / `5567`) |
| `Primary_dupcor_sensitivity` | `consensus_correlation_sensitivity` | `26` | `87` source samples | `87` | `26509` | `13650` (`6969` / `6681`) |
| `Sens_All_GEO_109_NoLibExclusion` | `sensitivity` | `26` | `52` donor-state profiles | `91` | `26555` | `12535` (`6623` / `5912`) |
| `Sens_RQN_ge_3_0` | `sensitivity` | `23` | `46` donor-state profiles | `76` | `26536` | `11466` (`6019` / `5447`) |
| `Sens_Within_Batch_Dominant` | `sensitivity` | `24` | `48` donor-state profiles | `81` | `26403` | `13401` (`7102` / `6299`) |
| `Sens_Non_Periventricular` | `sensitivity` | `26` | `52` donor-state profiles | `80` | `26624` | `11674` (`6393` / `5281`) |
| `Sens_IgV_Excluded` | `sensitivity` | `26` | `52` donor-state profiles | `87` | `26417` | `12378` (`6501` / `5877`) |
| `Stage_AL_vs_PLWM` | `stage` | `13` | `26` donor-state profiles | `35` | `25115` | `3453` (`1823` / `1630`) |
| `Stage_ML_vs_PLWM` | `stage` | `15` | `30` donor-state profiles | `40` | `25588` | `10257` (`5584` / `4673`) |
| `Stage_IL_vs_PLWM` | `stage` | `6` | `12` donor-state profiles | `16` | `23497` | `8332` (`4512` / `3820`) |
| `Stage_RL_vs_PLWM` | `stage` | `9` | `18` donor-state profiles | `25` | `23902` | `12` (`5` / `7`) |
| `Morph_Foamy_AL_ML_vs_PLWM` | `morphology` | `10` | `20` donor-state profiles | `31` | `25086` | `6219` (`3765` / `2454`) |
| `Morph_Nonfoamy_AL_ML_vs_PLWM` | `morphology` | `14` | `28` donor-state profiles | `37` | `25060` | `6295` (`3212` / `3083`) |
| `Bridge_Focal_vs_NAWM` | `bridge` | `6` | `12` donor-state profiles | `21` | `24503` | `4084` (`2606` / `1478`) |

> **Exploratory status of the primary DE result.** `12,346` of `26,509` tested genes (`46.6%`) pass BH FDR < 0.05. Among them, median |log2FC| is `0.560`; `2,228` (`18.0%`) have |log2FC| < 0.25, `5,509` (`44.6%`) < 0.5, and only `2,052` (`16.6%`) >= 1.0. `2,326` significant genes lack an NCBI mapping. The number of significant genes is **not** a measure of biological activity: with 26 paired donors many small shifts reach significance, bulk tissue changes mix cell-composition shifts (myelin/oligodendrocyte loss, immune and glial infiltration) with per-cell regulation, and the within-donor RQN imbalance (§4) is not adjusted. Effect size and composition must be considered before any gene-level interpretation.

> **Statistical safeguards.** `Primary_dupcor_sensitivity` is a sample-level `limma::duplicateCorrelation` model (`~ 0 + tissue_state + rqn + inferred_batch`) that estimates a single consensus within-donor correlation across genes; it is **not** a conventional random-intercept linear mixed model and has no donor fixed effects. Agreement among sensitivities that reuse the same donors is internal robustness evidence, **not** independent replication.

## 6. Stage, Morphology & Bridge Stratification

| Scenario | Paired Donors | Residual df | Median df_prior | Source Samples | Nominal p < 0.05 | BH FDR < 0.05 | Median abs log2FC (tested) | Min BH q |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `Stage_AL_vs_PLWM` | `13` | `12` | `6.73` | `35` | `6,706` | `3,453` | `0.245` | `2.92e-05` |
| `Stage_ML_vs_PLWM` | `15` | `14` | `6.25` | `40` | `12,208` | `10,257` | `0.319` | `1.49e-07` |
| `Stage_IL_vs_PLWM` | `6` | `5` | `5.15` | `16` | `10,842` | `8,332` | `0.514` | `5.77e-04` |
| `Stage_RL_vs_PLWM` | `9` | `8` | `4.64` | `25` | `3,936` | `12` | `0.225` | `4.87e-02` |
| `Morph_Foamy_AL_ML_vs_PLWM` | `10` | `9` | `6.22` | `31` | `8,791` | `6,219` | `0.274` | `1.46e-07` |
| `Morph_Nonfoamy_AL_ML_vs_PLWM` | `14` | `13` | `6.75` | `37` | `9,325` | `6,295` | `0.314` | `3.29e-07` |
| `Bridge_Focal_vs_NAWM` | `6` | `5` | `6.34` | `21` | `7,424` | `4,084` | `0.423` | `4.21e-04` |

Stage contrasts differ in donor count, residual df, and contributing-donor quality, so their significant-gene counts are not comparable measures of lesion-stage biological activity.

**Interpretation of `Stage_RL_vs_PLWM` (`12` genes at BH FDR < 0.05).** The contrast includes `9` paired donors (residual df `8`, median df_prior `4.64` (the lowest among stage contrasts)); `3,936` genes have nominal p < 0.05 but the minimum BH q is `4.87e-02`. `Stage_IL_vs_PLWM` reached `8,332` genes from `6` donors (residual df `5`), so donor count alone does not explain the small RL gene count. BIO-015 cannot distinguish among these non-exclusive candidate explanations:

1. **Smaller RL-vs-PLWM expression differences** — median |log2FC| across tested genes is `0.225` for RL versus `0.514` for IL. This is descriptive only; biological attenuation of remyelinated lesions has **not** been established.
2. **Technical heterogeneity among contributing donors** — Focal and PLWM in disjoint inferred batches: `MS07`; at least one sample with RQN < 3: `MS04 (1.9)`, `MS11 (2.6)`, `MS12 (2.8)`; at least one sample with MT- > 25%: `MS04 (41.0%)`, `MS12 (25.2%)`.
3. **Limited residual degrees of freedom and weak empirical-Bayes prior information**, which widen per-gene uncertainty.

In donor-level BIO-012 program tests for this contrast, donors disagreeing with the BIO-010 direction (programs out of `9`): `MS07` (9/9), `MS02` (4/9). RL-specific donor-exclusion and leave-one-donor-out sensitivities are deferred to BIO-017.

## 7. Frozen `BIO-012` Programs (`P01`–`P09`) — Primary `Focal vs PLWM`

| Program | BIO-010 Dir | Genes Tested | fgsea NES | BH padj | Dir Match | Donors Agreeing | Disagreeing Donors | Paired t BH p | Wilcoxon p |
| :--- | :--- | ---: | ---: | ---: | :--- | ---: | :--- | ---: | ---: |
| `P01_adaptive_immune` | `Up` | `330` | `3.693` | `1.80e-50` | `True` | `25/26` | `MS07` | `1.71e-10` | `1.11e-05` |
| `P02_innate_immune` | `Up` | `384` | `3.624` | `1.80e-50` | `True` | `25/26` | `MS07` | `4.65e-09` | `1.98e-05` |
| `P03_complement` | `Up` | `126` | `3.391` | `1.80e-50` | `True` | `25/26` | `MS07` | `1.24e-11` | `9.90e-06` |
| `P04_cytokine_signaling` | `Up` | `320` | `3.602` | `1.80e-50` | `True` | `25/26` | `MS07` | `4.65e-09` | `2.49e-05` |
| `P05_ecm_vascular` | `Up` | `243` | `3.531` | `1.80e-50` | `True` | `25/26` | `MS07` | `1.64e-10` | `1.11e-05` |
| `P06_oligodendrocyte_myelin` | `Down` | `39` | `-3.065` | `1.43e-19` | `True` | `25/26` | `MS07` | `2.68e-08` | `5.38e-05` |
| `P07_neuronal_ensheathment` | `Down` | `40` | `-3.152` | `2.14e-22` | `True` | `25/26` | `MS07` | `3.27e-08` | `7.43e-05` |
| `P08_cholesterol_sterol` | `Down` | `30` | `-2.701` | `7.38e-12` | `True` | `25/26` | `MS07` | `2.69e-07` | `9.18e-05` |
| `P09_mitochondrial_respiration` | `Down` | `151` | `-2.963` | `1.10e-24` | `True` | `24/26` | `MS07`, `MS17` | `2.69e-05` | `4.57e-04` |

- **Donor-level agreement:** per-donor differences of mean gene-wise z-scored TMM log2-CPM (Focal − PLWM) over each program's genes. Disagreeing donors across programs: `MS07` (9/9), `MS17` (1/9). Per-donor values are in `programs/bio012_programs_donor_diffs.csv`.
- `P06` and `P07` share `Jaccard = 0.6122` in `BIO-012` and must be interpreted as **one** overlapping myelin/ensheathment signal.
- Directional agreement with frozen BIO-012 programs within GSE279972 is exploratory external consistency, **not** independent validation; it inherits the RQN, batch, and MT caveats in §4.

## 8. Frozen `BIO-010` `fgseaMultilevel` Summary

- **Parameters (from the frozen BIO-010 specification):** `minSize=15`, `maxSize=500`, `scoreType=std`, `gseaParam=1`, `nPermSimple=1000`, `eps=1e-50`, `nproc=1`, `seed=20260401`; moderated-t ranking on unique 1:1 Entrez GeneIDs; BH FDR within each scenario × collection.
- **Seeded reproducibility check (`Primary × Hallmark`):** `{'checked': True, 'identical_across_seeded_runs': True, 'seed': 20260401}`

| Collection (Primary) | Retained Gene Sets | BH FDR < 0.05 (Up / Down) |
| :--- | ---: | ---: |
| `Hallmark` | `50` | `24` (`21` / `3`) |
| `Reactome` | `1132` | `209` (`113` / `96`) |
| `GO_BP` | `3538` | `1000` (`709` / `291`) |

- **Not run in BIO-015:** the BIO-010 secondary directional ORA (one-sided hypergeometric/Fisher on Up/Down lists) and the leading-edge Jaccard (>= 0.35) redundancy clustering. Pathway counts above are therefore not redundancy-collapsed and must not be read as independent findings.
- Full Hallmark, Reactome, and GO:BP tables are saved under `data/interim/geo/GSE279972/bio-015/fgsea_results`.

## 9. Key Limitations & Scientific Safeguards

- **Biobank & subtype scope:** 100% `SPMS` from `NBB`; `GSE283092` donor overlap remains unresolved (`G6`).
- **Reference tissue:** `PLWM` lies immediately adjacent to lesions; inflammatory spillover can attenuate fold-changes relative to distant `NAWM` (`Bridge_Focal_vs_NAWM`, 6 donors).
- **Lesion & morphology heterogeneity:** pooled `Focal vs PLWM` blends `AL`, `ML`, `IL`, and `RL`; the pooled estimate does not imply that all stages behave identically.
- **Within-donor RNA quality:** Focal RQN lower in `22/26` primary donors and not adjusted in the primary model; a donor-fixed-effects RQN sensitivity is deferred to BIO-016.
- **Mitochondrial burden:** `8` full-cohort / `7` primary-cohort samples exceed 25% MT- (max `63.86%`); no MT% sensitivity in BIO-015 (deferred to BIO-016).
- **Inferred batch:** `5` cross-batch donors; `2` primary donors with perfect within-donor batch-contrast confounding; batch is inferred from GenomeScan ID prefixes, not from flow-cell records.
- **Model input features:** `532` rRNA-flagged features were not removed before filtering/TMM (`11` tested in the primary model), diverging from BIO-009 Strategy C.
- **Chemistry:** exact rRNA-depletion module and `HTSeq -s` strandedness remain unverified without FASTQ/protocol records.
- **Age & control confounding:** controls are `18.55` years older than MS donors (secondary `MS vs CWM` intentionally excluded from primary inference).
- **No causal or therapeutic claim:** steady-state post-mortem bulk RNA mixes cellular-abundance shifts with per-cell regulation.

## 10. Deferred Beyond BIO-015.1

- BIO-016: donor-fixed-effects RQN sensitivity, MT% exclusion/adjustment, `>= 3M` depth floor, rRNA pre-filter alignment.
- BIO-017: leave-one-donor-out, stage-specific donor-exclusion, same-block and batch sensitivities.
- BIO-018: targeted sample-identity, strandedness, and depletion-chemistry audit.

## 11. Provenance & Reproduction

- **Run ID:** `bio015-20261230144329-b577db1a` (identical in `data/interim/geo/GSE279972/bio-015/run_manifest.json`).
- **Machine-readable manifest:** `data/interim/geo/GSE279972/bio-015/run_manifest.json` — complete warning list, authorization record, and SHA-256 hashes of `107` output artifacts; the SHA-256 of this report is recorded there (a file cannot embed its own hash).
- **Working specification:** `docs/analysis/bio-015-gse279972-slice-specification.yaml`
- **Reproduce:** `uv run python scripts/run_bio015_gse279972_slice.py --mode full --skip-acquire`
