# BIO-011 — GSE279181 Spatial Corroboration of GSE138614 Findings

- **Ticket**: `BIO-011`
- **Target Spatial Dataset**: NCBI GEO `GSE279181` (10x Genomics Visium, `GRCh38-2020-A`, `18` slides / `14` tissue blocks / `13` human donors / `67,851` raw spots; Lerma-Martín et al., *Nature Neuroscience* 2024)
- **Primary Discovery Anchor**: `BIO-009` / `BIO-010` (`GSE138614` `Set_5a_combined_conservative_rrna90`, `n = 7` paired PMS donors)
- **Frozen Spatial Specification**: [`docs/analysis/bio-011-spatial-analysis-specification.yaml`](./bio-011-spatial-analysis-specification.yaml) (`SHA-256: b891495c3734c2149966e5564d141fea6b53b6da04c52e39572e8162fb547e5e`)
- **Governance Status**: `BIO-008.2` preprocessing YAML proposal remains **unactivated** (`bio008_2_yaml_activated: false`)
- **Run Manifest**: `data/interim/geo/GSE279181/bio-011/run_manifest.json` (`n_output_artifacts: 54` hashed + manifest = `55` files)

---

## 1. Executive Summary & Epistemic Scope

This report evaluates whether **9 non-redundant biological gene programs** locked strictly from `BIO-010` (`GSE138614` bulk total RNA-seq) display spatially coherent expression gradients across white-matter lesion niches (`PPWM`, `Lesion Rim [LR]`, `Lesion Core [LC]`) in **donor-de-duplicated `GSE279181`** (`N = 6` non-overlapping progressive MS donors across `7` blocks / `10` slides / `28,601` WM-pure spots).

Key empirical findings:

1. **Consistent Intra-Donor Spatial Support Across All 9 Locked Programs (`N = 6` Non-Overlapping MS Donors)**:
   - Under `edgeR::voomLmFit` + `eBayes(robust = TRUE)` (`~ 0 + niche + donor_id`, `block = NULL`, `rank = 8`, `residual df = 10`, zero R warnings, `13,315` retained union features of `23,049`), all **5 upregulated `BIO-010` immune/ECM programs** (`P01_adaptive_immune`, `P02_innate_immune`, `P03_complement`, `P04_cytokine_signaling`, `P05_ecm_vascular`) showed positive `fgseaMultilevel` enrichment (`NES = +2.701` to `+3.494`, `BH FDR <= 3.51e-29`) in both `LR vs PPWM` and `LC vs PPWM`, with **`6/6` non-overlapping donor paired sign agreement** (`paired t p = 0.0016–0.0267`).
   - All **4 downregulated `BIO-010` myelin/metabolic programs** (`P06_oligodendrocyte_myelin`, `P07_neuronal_ensheathment`, `P08_cholesterol_sterol`, `P09_mitochondrial_respiration`) showed negative spatial enrichment in `LR vs PPWM` (`NES = -1.690` to `-2.624`, `BH FDR <= 1.29e-3`) and stronger depletion in `LC vs PPWM` (`NES = -2.521` to `-3.211`, `BH FDR <= 1.97e-8`, **`6/6` donor sign agreement**, `paired t p = 0.0015–0.0071`).
2. **Spatial Gradients (`PPWM -> LR -> LC`) Distinguish Rim-Enriched vs Core-Progressive Pathology**:
   - **Progressive core-directed depletion**: `P06_oligodendrocyte_myelin`, `P07_neuronal_ensheathment`, and `P08_cholesterol_sterol` dropped step-wise **`PPWM > LR > LC` in `6/6` donors** (`LR_vs_LC` `NES = +2.44` to `+3.17`, `paired t p = 0.0034–0.0173`). Notice **`P06` and `P07` share `Jaccard = 0.6122`** (`30` shared genes) and are explicitly treated as overlapping views of oligodendrocyte/myelin loss rather than two independent discoveries.
   - **Progressive core/stromal elevation vs rim immune localization**: `P05_ecm_vascular` (`-0.336 -> -0.078 -> +0.324 z`, `LR_vs_LC NES = -2.614`, `q = 2.41e-16`) and `P04_cytokine_signaling` (`-0.281 -> +0.031 -> +0.262 z`, `LR_vs_LC NES = -1.677`, `q = 3.39e-5`) peaked in mean donor pseudobulk score in **`LC`**, whereas `P01_adaptive_immune` (`+1.319`, `q = 0.028`) and `P02_innate_immune` (`+1.338`, `q = 0.017`) rank statistics showed modest positive `LR > LC` shift even as global immune/ECM z-scores stayed high in `LC`.
   - **Mitochondrial respiration (`P09`, `0` `MT-`-encoded genes; `150` nuclear-encoded OXPHOS genes)** showed **`4/6` donor sign consistency in `LR vs PPWM` (`paired t p = 0.0899`)** but **`6/6` depletion in `LC vs PPWM` (`p = 0.0071`, `NES = -2.556`, `q = 4.56e-15`)**.
3. **Robustness to `MS94` `69.4%` MT Outlier Removal, `MS377` Multi-Block Selection & `LODO`**:
   - Spot QC uncovered extreme mitochondrial RNA burden in `MS94` (sole `PPMS` donor; `median MT = 69.36%`, `TMM norm_factor = 0.455–0.515`). Aligning primary QC with the author `saezlab/VisiumMS` contract (`min_genes >= 200`, `min_umis >= 200`) retains all `6` non-overlapping donors, while **`strict_mt25_qc_N5`** (`MT <= 25%`, `UMI >= 500`, `genes >= 300`, dropping `MS94`) preserves identical `fgsea` directions and `BH FDR <= 2.97e-3` across every single program (`N = 5`). Results also hold across `MS377_A2D2_only`, `MS377_A2D4_only`, `msca_only_N5`, `shared_cohort_N7`, and `6/6` `LODO` folds (`5/6` for `P09 LR_vs_PPWM`).

> **Strict Epistemic Limits (Mandatory)**:
> - **NOT independent validation**: Both cohorts derive from the **UK Multiple Sclerosis Tissue Bank (UKMSTB, Imperial College London)** and share confirmed overlapping donors (`MS549`, `PDCO40`), which were excluded from all primary `N = 6` corroboration analyses.
> - **Mixed-cell spot measurements**: Each 55-µm Visium spot captures ~5 cells (~503–2,436 median genes/spot). Lower myelin or higher immune/ECM signals reflect **tissue cellular composition shifts** as much as—or more than—cell-intrinsic gene regulation, and are **neither causal proof nor therapeutic targets**.

---

## 2. Provenance, Baseline Verification & Locked Programs

### Input Verification

All upstream inputs passed exact SHA-256 verification before `BIO-011` execution:
- `GSE138614` raw acquisition manifest (`5/5 PASS`), `BIO-009` outputs (`59/59 PASS`, `spec SHA-256: f6bb2b31...52fa5`), `BIO-010` outputs (`84/84 PASS`, `spec SHA-256: fadb5fa6...c90f`), `BIO-008.2` YAML (`activated: false`), [`gse279181-assessment.md`](../datasets/gse279181-assessment.md) (`bd64c03c...53b1`), and [`gse279181-sample-inventory.csv`](../datasets/gse279181-sample-inventory.csv) (`75181b8b...a5d5`).
- All **`18` official per-GSM `visium_*.h5ad` files** (`3.69 GB` total) were streamed from NCBI GEO sample FTP directories into gitignored `data/raw/geo/GSE279181/original/`, matched exact GEO `filelist.txt` byte counts (`18/18`), and passed local SHA-256 manifest verification (`data/raw/geo/GSE279181/acquisition-manifest.json`).

### Nine Biological Programs Locked Strictly from `BIO-010` (`locked_programs_bio010.json`)

| Program ID | Label | `BIO-010` Dir | `BIO-010` Stability Summary | Locked Genes | Measured in `GSE279181` (`Frac`) | Missing | Governance-Sensitive / LODO-Unstable |
|---|---|---|---:|---:|---:|---:|---|
| `P01_adaptive_immune` | Adaptive Immune Response | Up | `sig_across` (`10/10`) | 339 | **288** (`0.8496`) | 51 | `59` FDR-sens, `1` LODO sign-unstable |
| `P02_innate_immune` | Innate Immune Response | Up | `sig_across` (`10/10`) | 392 | **382** (`0.9745`) | 10 | `71` FDR-sens, `0` LODO unstable |
| `P03_complement` | Complement Cascade | Up | `sig_across` (`10/10`) | 128 | **102** (`0.7969`) | 26 | `17` FDR-sens, `0` LODO unstable |
| `P04_cytokine_signaling` | Cytokine & Interferon Signaling | Up | `sig_across` (`10/10`) | 324 | **316** (`0.9753`) | 8 | `72` FDR-sens, `0` LODO unstable |
| `P05_ecm_vascular` | ECM & Vascular Remodeling | Up | `sig_across` (`10/10`) | 246 | **220** (`0.8943`) | 26 | `53` FDR-sens, `0` LODO unstable |
| `P06_oligodendrocyte_myelin` | Oligodendrocyte & Myelin Processes | Down | `sig_across` (`10/10`) | 39 | **38** (`0.9744`) | 1 | `8` FDR-sens, `0` LODO unstable |
| `P07_neuronal_ensheathment` | Neuronal Ensheathment | Down | `sig_across` (`10/10`) | 40 | **39** (`0.9750`) | 1 | `6` FDR-sens, `0` LODO unstable |
| `P08_cholesterol_sterol` | Cholesterol & Sterol Biosynthesis | Down | **`mixed (incl. gov-sens)`** | 31 | **30** (`0.9677`) | 1 | `10` FDR-sens (`SREBF/SREBP`), `0` LODO |
| `P09_mitochondrial_respiration` | Mitochondrial Respiration & OXPHOS | Down | `sig_across` (`9/10` / `10/10`) | 154 | **150** (`0.9740`, **`0` `MT-`**) | 4 | `63` FDR-sens, `0` LODO unstable |

Notable program overlaps (`locked_programs_jaccard_overlap.csv`): **`P06` and `P07` share `30` genes (`Jaccard = 0.6122`)**; upregulated immune programs share moderate subsets (`P02`–`P04` `0.2034`, `P03`–`P05` `0.1911`, `P01`–`P03` `0.1763`, `P01`–`P04` `0.1693`). Missing genes in `P01` (`51`) and `P03` (`26`) correspond largely to variable-region immunoglobulin loci (`IGHV*`/`IGKV*`) filtered out of the 10x Visium `23,049`-symbol expression tables.

---

## 3. Donor Overlap & Cohort Governance (`donor_reconciliation_table.csv`)

Every slide and donor from `GSE279181` was reconciled against `GSE138614` prior to spatial testing:

- **Confirmed Overlap Excluded from Primary Corroboration (`2` donors, `3` slides)**:
  - **`MS549`** (`MS549H`, `MS549T`; `GSM8563713`–`714`; `MS-CI`, Male, `50y`, PMI `8h`, `SPMS`) → exact match to `GSE138614` `MS7` (`MS549`). Removes `50%` (`1/2`) of `MS-CI` donors; retained **only** in `shared_cohort_N7` sensitivity.
  - **`PDCO40`** (`CO40`; `GSM8563698`; Control, Female, `61y`) → exact match to `GSE138614` `C5` (`PDC40`).
- **Control Neuropathology Exclusion**:
  - **`CO96`** (`GSM8563702`, Female, `68y`) → Parkinson's disease in cause of death; permanently excluded from non-neurological controls. Remaining `4` clean non-overlapping Controls (`CO37`, `CO41`, `CO74`, `CO85`, mean age `68.3y`) are **descriptive-only** due to ~19y Control–MS age gap, ~2× sequencing depth, and `7/8` single-condition Visium chips.
- **Primary Non-Overlapping MS Spatial Corroboration Cohort (`N = 6` Donors, `7` Blocks, `10` Slides)**:
  - **5 `Chronic Active` (`MS-CA`) donors**: `MS94` (1 slide, `PPMS`, flagged `69.4%` MT), `MS197` (`MS197D, MS197U` on 1 block `P2D3`), `MS229` (1 slide), `MS377` (`MS377N` on block `A2D2`; `MS377T, MS377I` on block `A2D4` = `3` slides across `2` blocks), `MS411` (1 slide).
  - **1 `Chronic Inactive` (`MS-CI`) donor**: `MS497` (`MS497I, MS497T` on 1 block `A3C2`).
- **Hard Confounding Gate (`chip_confounding_audit.json`)**: `7 / 8` physical Visium chips hold only one biological condition, and **`100%` (`4/4`) of `MS-CI` slides sit on chip `V10U24-086`** with zero `MS-CA` or Control slides. Inter-donor `MS-CA vs MS-CI` DE is therefore **blocked (`ca_vs_ci_interdonor_estimable = false`)**, leaving intra-donor spatial contrasts (`LR - PPWM`, `LC - PPWM`, `LR - LC`, where physical chip and donor effects cancel cleanly inside donor fixed effects) as the valid statistical comparisons.

---

## 4. Spatial QC, WM Purity Filtering & Hierarchical Aggregation

![Per-slide spot retention, WM purity exclusions, and QC metrics across 18 slides](../../data/interim/geo/GSE279181/bio-011/figures/fig01_spatial_qc_and_niche_composition.png)

- **Schema & Identifier Integrity**: All `18` `.h5ad` files contain non-negative integer UMI counts directly in `X`, finite `obsm["spatial"]` coordinates, `0` duplicate barcodes, `0` duplicate gene symbols (`duplicate_symbol_slides = 0` everywhere), explicit `niches` annotations (`WM`, `PPWM`, `LR`, `LC`, `VI`, `GM`, `Ependym`), and a **`23,049`-gene shared union** (`13,905`-gene strict intersection across slides).
- **Spot Auditing (`spot_qc_summary.csv`, `67,851` Total Raw Spots)**:
  - Retained **`59,030` WM-pure spots** (`min_umis >= 200`, `min_genes >= 200`, keeping `WM` on controls and `PPWM`/`LR`/`LC` on MS slides) and explicitly logged excluded spots: **`6,063` `GM`** (notably `1,960` in `MS377I`, `1,254` in `MS94`, `1,197` in `MS549H`, `699` in `MS197D`), **`170` `Ependym`** (`80` in `MS549H`, `90` in `MS549T`), and **`2,588` `VI` (vessel-immune/perivascular) or other excluded target-WM spots**. *(Note: `MS94` macro-`areas` additionally labels `448` spots as `Claustrum`; per `niches`, `1,254` grey-matter spots were filtered cleanly.)*
  - **Mitochondrial Discovery (`MS94`)**: All `17` other slides had median mitochondrial fraction `4.53%–24.04%`, whereas **`MS94` (`PPMS`) showed `median_mt_pct_all = 69.36%`** (`2,148 / 2,151` target WM spots `> 25%` MT), producing low `TMM` scaling (`0.455–0.515` vs `0.955–1.304` for `MS197–MS497`). Under **`strict_mt25_qc_N5`** (`MT <= 25%`, `UMI >= 500`, `genes >= 300`), `MS94` drops cleanly to `1` WM spot (`MS229 LC` trims `1,288 -> 710` spots; `MS377I` trims `2,102 -> 1,412` spots), providing a clean `N = 5` non-overlapping sensitivity test.
- **Canonical Hierarchical Sums (`Donor -> Block -> Slide -> Niche -> Spot`)**: Repeated slides within the same block (`MS197 D/U`, `MS377 T/I`, `MS497 I/T`, `MS549 H/T`) were summed first into canonical `Block × Niche` raw integer UMI profiles, and `MS377` blocks (`A2D2`, `A2D4`) were summed into `Donor × Niche` profiles (`18` profiles for `N = 6` non-overlapping MS donors, `4,653` max spots in `MS497__LC`, `113` min spots in `MS197__PPWM`) alongside isolated `MS377_A2D2_only` and `MS377_A2D4_only` matrices.

---

## 5. Spatial Donor × Niche Differential Model & Estimability (`r_spatial_model_diagnostics.json`)

| Model / Sensitivity Cohort | Donors (`Profiles`) | Rank (`df`) | Retained Genes (of `23,049`) | `FDR<0.05` (`LR_PPWM` / `LC_PPWM` / `LR_LC`) | R Warnings |
|---|---|---:|---:|---|---|
| **`primary_non_overlap_N6`** | `6` (`18`) | `8/8` (`10`) | `13,315` | `342` / `4,528` / `4,579` | `[]` |
| **`strict_mt25_qc_N5`** (`excl MS94`) | `5` (`15`) | `7/7` (`8`) | `14,043` | `303` / `5,152` / `4,462` | `[]` |
| `msca_only_N5` (`MS-CA` only) | `5` (`15`) | `7/7` (`8`) | `13,180` | `204` / `3,716` / `3,722` | `[]` |
| `MS377_A2D2_only` | `6` (`18`) | `8/8` (`10`) | `13,261` | `219` / `4,528` / `4,487` | `[]` |
| `MS377_A2D4_only` | `6` (`18`) | `8/8` (`10`) | `13,121` | `461` / `4,521` / `4,660` | `[]` |
| `shared_cohort_N7` (`incl MS549`) | `7` (`21`) | `9/9` (`12`) | `13,440` | `689` / `5,534` / `5,463` | `[]` |
| `6-fold LODO` (`N = 5` each) | `5` (`15`) | `7/7` (`8`) | `12,695–13,560` | Clean convergence (`6/6` folds) | `[]` |

Every single primary and sensitivity `voomLmFit` model converged at full rank with **zero R warnings**. Notice gene-level `FDR < 0.05` counts are ~10× higher in `LC vs PPWM` (`4,528`) than `LR vs PPWM` (`342`) because the gliotic/demyelinated lesion core exhibits larger compositional contrast relative to periplaque white matter than the transitional rim.

---

## 6. Cross-Modality Comparison, Spatial Localization & Donor Consistency

![Donor x Niche TMM log2-CPM program heatmap across MS donors](../../data/interim/geo/GSE279181/bio-011/figures/fig02_donor_niche_program_heatmap.png)

![Spatial coordinates and P03 Complement / P07 Ensheathment maps on MS377T and MS497T](../../data/interim/geo/GSE279181/bio-011/figures/fig03_spatial_tissue_maps.png)

![Spatial enrichment NES and PPWM-to-LR-to-LC trajectory across all 9 locked programs](../../data/interim/geo/GSE279181/bio-011/figures/fig04_cross_modality_corroboration.png)

### Master Cross-Modality Summary (`N = 6` Non-Overlapping MS Donors, `cross_modality_comparison.csv`)

| Program (`BIO-010` Dir) | Mean Z (`PPWM` / `LR` / `LC`) | `fgsea` `LR_vs_PPWM` (`BH FDR`) | `fgsea` `LC_vs_PPWM` (`BH FDR`) | `fgsea` `LR_vs_LC` (`BH FDR`) | Paired Donor Signs (`LR` / `LC` `t p`) | `strict_mt25_N5` `LR` / `LC` NES | `LODO` Sig (`LR` / `LC`) | Descriptive Classification |
|---|---|---|---|---|---|---|---|---|
| `P01_adaptive_immune` (`Up`) | `-0.29 / +0.06 / +0.22` | `+3.167` (`3.0e-50`) | `+3.128` (`3.2e-35`) | `+1.319` (`2.8e-2`) | **`6/6`** (`0.0079`) / **`6/6`** (`0.0077`) | `+3.20` / `+3.23` | `6/6` / `6/6` | `donor_consistent_spatial_support` |
| `P02_innate_immune` (`Up`) | `-0.27 / +0.11 / +0.17` | `+3.340` (`3.0e-50`) | `+3.357` (`4.5e-50`) | `+1.338` (`1.7e-2`) | **`6/6`** (`0.0042`) / **`6/6`** (`0.0074`) | `+3.29` / `+3.40` | `6/6` / `6/6` | `donor_consistent_spatial_support` |
| `P03_complement` (`Up`) | `-0.28 / +0.07 / +0.22` | `+2.910` (`4.8e-27`) | `+2.668` (`1.1e-13`) | `+0.950` (`5.4e-1`) | **`6/6`** (`0.0016`) / **`6/6`** (`0.0038`) | `+2.87` / `+2.72` | `6/6` / `6/6` | `donor_consistent_spatial_support` |
| `P04_cytokine_signaling` (`Up`) | `-0.28 / +0.03 / +0.26` | `+3.108` (`3.0e-50`) | `+3.384` (`4.5e-50`) | **`-1.677`** (`3.4e-5`) | **`6/6`** (`0.0125`) / **`6/6`** (`0.0023`) | `+3.08` / `+3.46` | `6/6` / `6/6` | `donor_consistent_spatial_support` |
| `P05_ecm_vascular` (`Up`) | `-0.34 / -0.08 / +0.32` | `+2.701` (`3.5e-29`) | `+3.494` (`1.4e-48`) | **`-2.614`** (`2.4e-16`) | **`6/6`** (`0.0267`) / **`6/6`** (`0.0035`) | `+2.66` / `+3.59` | `6/6` / `6/6` | `donor_consistent_spatial_support` |
| `P06_oligodendrocyte_myelin` (`Down`) | `+0.43 / +0.17 / -0.64` | `-2.578` (`2.2e-8`) | `-3.211` (`1.7e-23`) | **`+2.994`** (`1.2e-16`) | **`6/6`** (`0.0057`) / **`6/6`** (`0.0015`) | `-2.44` / `-3.17` | `6/6` / `6/6` | `donor_consistent_spatial_support` |
| `P07_neuronal_ensheathment` (`Down`) | `+0.46 / +0.18 / -0.64` | `-2.624` (`7.2e-9`) | `-3.185` (`1.2e-22`) | **`+3.165`** (`5.9e-21`) | **`6/6`** (`0.0050`) / **`6/6`** (`0.0028`) | `-2.53` / `-3.21` | `6/6` / `6/6` | `donor_consistent_spatial_support` |
| `P08_cholesterol_sterol` (`Down`) | `+0.26 / +0.05 / -0.43` | `-1.938` (`1.3e-3`) | `-2.521` (`2.0e-8`) | **`+2.440`** (`1.3e-7`) | **`6/6`** (`0.0196`) / **`6/6`** (`0.0019`) | `-1.89` / `-2.69` | `6/6` / `6/6` | `donor_consistent_spatial_support` |
| `P09_mitochondrial_respiration` (`Down`) | `+0.08 / -0.06 / -0.31` | `-1.690` (`3.6e-5`) | `-2.556` (`4.6e-15`) | **`+2.135`** (`4.9e-8`) | **`4/6`** (`0.0899`) / **`6/6`** (`0.0071`) | `-1.57` / `-2.55` | `5/6` / `6/6` | `donor_consistent_spatial_support` |

### Key Spatial & Quantitative Insights

1. **Broad Multi-Gene Coherence vs Gene Concentration (`spatial_gene_concentration.csv`)**: Immune/cytokine/ECM shifts were distributed broadly (`top3_spatial_lr_vs_ppwm_share` = **`0.0268–0.0904`**: led by `FCGR2B(+1.57)`, `CD7(+1.53)`, `LILRB2(+1.50)`, `CD48(+1.45)`, `GZMK(+1.74)`, `CCL5(+1.40)`, `C6(+1.20)`, `TGFBI(+1.24)`), whereas compact lipid/myelin programs showed moderate concentration (`P08 = 0.2062` led by `TM7SF2(-0.51)`, `DHCR7(-0.41)`, `EBP(-0.37)`; `P06`/`P07` = `0.1524`/`0.1432` led by `TNFRSF21(-0.64)`, `ZNF488(-0.52)`, `TMEM98(-0.48)`). Notably, `P09` showed opposite-sign rim dispersion (`NDUFAF1(-1.07)`, `UQCRHL(+0.81)`, `COX4I2(-0.64)`), explaining why its rim z-score (`4/6`) is weaker than its uniform lesion-core depletion (`6/6`).
2. **Chronic Active (`MS377T`) vs Sole Non-Overlapping Chronic Inactive (`MS497T`) (`fig02`, `fig03`)**: In `MS497` (`MS-CI`), `P06`/`P07` myelin/ensheathment depletion (`+0.69 -> +0.67 -> +0.07 z`) and `P05_ecm_vascular` core accumulation (`+0.02 -> +0.04 -> +0.57 z`) remain prominent, whereas `P01`–`P04` immune signals are muted (`z` <= `+0.17` in `LC`; minimal rim `Complement` enrichment on `fig03`) relative to inflammatory `MS-CA` donors (`MS197`, `MS377`, `MS411`). Because `MS497` is `N = 1` non-overlapping donor 100% collinear with chip `V10U24-086`, this contrast is **strictly descriptive**.
3. **Zero Dependence on Overlapping `MS549` (`depends_on_overlapping_donor = False` Everywhere)**: Including `MS549` (`shared_cohort_N7`) left every classification and significance call unchanged.

---

## 7. Honest Limitations & Mandatory Interpretation Caveats

1. **Not Independent External Validation**: Both datasets use **UKMSTB** tissue (`MS549` and `PDCO40` confirmed identical across cohorts); residual shared biobank procurement/preservation practices remain possible even after donor de-duplication.
2. **Small Spatial Donor Count (`N = 6`) & Chronic Inactive Scarcity (`N = 1`)**: Non-overlapping MS corroboration rests on `5` `MS-CA` and `1` `MS-CI` donor (`MS-CA vs MS-CI` blocked by complete `V10U24-086` chip collinearity; Control vs MS blocked by ~19y age gap, depth, chip layout, and `CO96` Parkinson's exclusion).
3. **Spot-Level Mixed-Cell Composition vs Cell-Intrinsic Flux**: 55-µm Visium spots mix ~5 cells. Decreased `P06`–`P08` scores and elevated `P01`–`P05` scores reflect **demyelinated core vs oligodendrocyte preservation in `PPWM` and immune/vascular/fibrotic infiltration**—they do **not** establish intracellular pathway regulation or causal drivers.
4. **Anatomical Heterogeneity & Adjacent Tissue Filtering**: Excluding `6,063` `GM` and `170` `Ependym` spots prevented cortical/ependymal contamination, while `MS94`'s `69.4%` MT outlier behavior is honestly bounded by `strict_mt25_qc_N5`. Also `PPWM` (adjacent periplaque WM on the same 6.5×6.5 mm capture area) is biologically distinct from distant `NAWM` in `GSE138614`.

---

## 8. Reproducible Commands & Artifacts

```powershell
# Offline hash verification of all 18 raw GSE279181 .h5ad files (3.69 GB)
uv run python scripts/run_bio011_gse279181_spatial.py --verify-only

# Unit, contract & statistical checks
uv run ruff check src tests scripts
uv run pytest tests/test_bio011_spatial.py -v
Rscript analysis/tests/testthat.R

# Reproduce full BIO-011 spatial corroboration workflow
uv run python scripts/run_bio011_gse279181_spatial.py
```

- **Specification & report**: [`bio-011-spatial-analysis-specification.yaml`](./bio-011-spatial-analysis-specification.yaml), [`gse279181-spatial-corroboration.md`](./gse279181-spatial-corroboration.md)
- **Code & tests**: [`bio011_spatial.py`](../../src/biodiscovery/bio011_spatial.py), [`run_bio011_gse279181_spatial.py`](../../scripts/run_bio011_gse279181_spatial.py), [`test_bio011_spatial.py`](../../tests/test_bio011_spatial.py), [`bio011_spatial_functions.R`](../../analysis/R/bio011_spatial_functions.R), [`run_bio011_spatial_de.R`](../../analysis/scripts/run_bio011_spatial_de.R), [`test-bio011-spatial.R`](../../analysis/tests/testthat/test-bio011-spatial.R)
- **Gitignored outputs**: `18` `.h5ad` files + `acquisition-manifest.json` under `data/raw/geo/GSE279181/`, plus `55` manifests, QC tables, pseudobulk Parquet/CSV matrices, R DE/fgsea/paired-test outputs, `cross_modality_comparison.{csv,parquet}`, and `4` diagnostic PNGs under `data/interim/geo/GSE279181/bio-011/`.
