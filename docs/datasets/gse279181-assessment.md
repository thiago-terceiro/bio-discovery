# BIO-004: Secondary Dataset Assessment — GSE279181

**Status:** Assessment Complete (Pending Owner Review)  
**Ticket:** `BIO-004` — Secondary dataset assessment (`GSE279181`)  
**Dependencies:** `BIO-001` (Repository foundations), `BIO-002` (Scientific scope and initial MS research question), `BIO-003` / `BIO-003.1` (`GSE138614` assessment)  
**Assessment Date:** 2026-11-28  
**Cohort Relationship to `GSE138614`:** **`Partially overlapping cohort`** *(Same UK Multiple Sclerosis Tissue Bank; **2 confirmed overlapping donors**: `MS549` and `PDCO40`/`PDC40`)*  
**Recommendation:** **ACCEPT WITH RESTRICTIONS** *(Complementary spatial-niche localization and restricted, donor-de-duplicated exploratory cross-modality corroboration dataset—**not** a fully independent replication cohort and **not** suitable for confirmatory inter-donor differential expression)*

> **Epistemic Labeling Convention:** Throughout this document, claims are explicitly labeled as **`[Verified Fact]`** (directly verified from official NCBI GEO/SRA/BioSample records, the peer-reviewed primary publication and supplementary tables, or the authors' official GitHub metadata), **`[Interpretation]`** (methodological, statistical, or biological inference drawn from verified facts), **`[Recommendation]`** (proposed project decision requiring owner approval), or **`[Unknown]`** (information absent from or unresolvable in inspected public records).

---

## 1. Executive Summary

**`GSE279181`** (`Lerma-Martín et al., 2024`, *Nature Neuroscience*, PMID `39501036`) is an open-access **10x Genomics Visium spatial transcriptomics** dataset (poly-A RNA capture on `6.5 × 6.5 mm` capture areas, Illumina NovaSeq 6000 `GPL24676`, `GRCh38-2020-A`) profiling **18 post-mortem human subcortical white matter (WM) tissue sections (`67,851` spots)** from **13 unique human donors** (**7 progressive MS donors** across `8` tissue blocks / `12` Visium slides and **6 control donors** across `6` blocks / `6` Visium slides) **`[Verified Fact]`**. It is the **spatial transcriptomics SubSeries** of SuperSeries **`GSE279183`** (paired with sibling snRNA-seq SubSeries **`GSE279180`**, 16 libraries / `103,794` nuclei) **`[Verified Fact]`**.

Rigorous primary-source auditing across GEO, SRA, Lerma-Martín et al. (2024) `Supplementary Tables 1–2`, and the authors' official `saezlab/VisiumMS` `config/meta.csv` uncovered **six critical findings** that fundamentally redefine `GSE279181`'s role in BioDiscovery **`[Verified Fact]`** **`[Interpretation]`**:

1. **Confirmed partial donor overlap with `GSE138614` (same UKMSTB biobank):** All donors originate from the **UK Multiple Sclerosis Tissue Bank at Imperial College London**. Two donors are **100% confirmed duplicates** of `GSE138614` donors across bank ID, sex, age, PMI/duration, and cause of death: **`MS549`** (`MS549H`/`MS549T` = `GSE138614` `MS7`/`MS549`, Male, 50y, 29y SPMS, PMI 8h) and **`PDCO40`** (`CO40` = `GSE138614` `C5`/`PDC40`, Female, 61y, Ovarian cancer). **`GSE279181` is therefore NOT an independent external validation cohort of `GSE138614` without explicit donor de-duplication** (and even after de-duplication, shares the same tissue bank and differs radically in assay modality).
2. **Control neuropathology violation (`CO96`):** Control slide `CO96` (`GSM8563702`, Female, 68y) lists **Parkinson's disease** in cause of death in `config/meta.csv` (`"Aspiration pneumonia;Parkinson's disease;Atherosclerosis"`), violating `BIO-002` control exclusion criteria. Excluding `CO96` and de-duplicating `PDCO40` leaves only **4 independent non-neurodegenerative control donors**.
3. **Severe donor scarcity and lesion-stage gaps:** `GSE279181` contains **5 `Chronic Active` (`MS-CA`) donors** (`8` slides), **only 2 `Chronic Inactive` (`MS-CI`) donors** (`4` slides — only **1** donor [`MS497`] after de-duplicating `MS549`!), **0 `Active` (`AL`)**, **0 `Remyelinating` (`RL`)**, **0 standalone `NAWM` slides**, and **0 donors contributing both `MS-CA` and `MS-CI`**. Multiple slides come from the exact same tissue block (`MS197D/U`, `MS377T/I`, `MS497I/T`, `MS549H/T`).
4. **Severe physical Visium slide collinearity and age confounding:** **100% (4/4)** of `MS-CI` slides sit on a single Visium chip (`V10U24-086-A1..D1`, with 3×–6× larger H&E TIFFs) with zero `MS-CA` or `Control` sections on that chip; overall, **7 of 8 physical Visium chips** contain only a single biological group. Furthermore, control donors are nearly **20 years older** on average than MS donors (`72.0` vs. `52.6` years) and have nearly **2× higher median SRA sequencing depth** (`193.5M` vs. `101.9M` spots in `MS-CA`).
5. **Metadata discrepancies across GEO, publication prose, and `meta.csv`:** GEO summary and Results prose report `n = 19` ST slides and `12 MS donors` (or `6 MS donors` in Methods), whereas GEO/SRA actually contain **18 ST slides from 7 MS and 6 control donors** (`CO45`/`CO4` is snRNA-seq-only in `GSE279180`), alongside minor age (`CO37`: 84 vs. 87) and RIN (`CO40`: 6.8 vs. 7.8) discrepancies and adjacent grey-matter (`GM`) / ependyma (`EP`) capture on some slides.
6. **Genuine, unique complementary value (spatial rim vs. core vs. periplaque WM resolution):** Unlike bulk `GSE138614` (which blends lesion rim and core), every MS Visium slide in `GSE279181` spans **`Periplaque WM (PPWM)` -> `Lesion Rim (LR)` -> `Lesion Core (LC)`** within the same section (`N = 7` MS donors; `N = 6` non-overlapping with `GSE138614`), enabling spatially localized intra-donor niche mapping (`LC` / `LR` vs. `PPWM`) and exploratory cross-modality corroboration of bulk `GSE138614` hypotheses.

**Final Recommendation:** **`ACCEPT WITH RESTRICTIONS`** **`[Recommendation]`** — strictly as a **complementary spatial-niche localization and restricted, donor-de-duplicated exploratory cross-modality corroboration dataset**, **not** as an independent bulk replication cohort or confirmatory differential expression dataset.

---

## 2. Dataset Identity and Verified Authoritative Sources

All records below were directly retrieved and verified on **2026-11-28** without downloading any raw sequencing files or expression matrices **`[Verified Fact]`**.

| Resource Type | Identifier / Citation | Direct URL | Access Date | Verification Scope |
| :--- | :--- | :--- | :--- | :--- |
| **NCBI GEO SubSeries (Target)** | `GSE279181` (*Spatial transcriptomics*) | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279181 | 2026-11-28 | Full SOFT header (`targ=self&view=full`), all 18 GSM metadata records (`GSM8563697`–`GSM8563714`), platform `GPL24676` |
| **NCBI GEO SuperSeries & Sibling** | `GSE279183` (SuperSeries) · `GSE279180` (snRNA-seq SubSeries, 16 GSMs) | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279183 | 2026-11-28 | Full SOFT headers of `GSE279183` & `GSE279180` + GSM summary of `GSE279180` to verify SuperSeries pairing and resolve 18 vs. 19 slide count |
| **NCBI GEO FTP Listing** | `GSE279181/suppl/` & `filelist.txt` (17 KB) | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE279nnn/GSE279181/suppl/ | 2026-11-28 | Verified `GSE279181_RAW.tar` (6.00 GiB) and exact per-sample file inventory/sizes (no expression files downloaded) |
| **NCBI BioProject & SRA** | `PRJNA1171322` (`SRR30942147`–`SRR30942164`; `SRX26344886`–`SRX26344903`) | https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1171322 | 2026-11-28 | All 18 SRA run XML records via NCBI E-utilities (`is_public`, layout, spots, archive size = 272.07 GB) |
| **NCBI BioSample** | `SAMN44240377`–`SAMN44240394` (18 records) | https://www.ncbi.nlm.nih.gov/biosample/SAMN44240394 | 2026-11-28 | Inspected BioSample XML confirming attributes match GEO GSM characteristics |
| **Original Publication** | Lerma-Martín C, Badia-i-Mompel P, Ramirez Flores RO, et al. (2024), *Nature Neuroscience* 27:2354–2365 (Dec 2024) · PMID `39501036` · PMCID `PMC11614744` · DOI `10.1038/s41593-024-01796-z` | https://pubmed.ncbi.nlm.nih.gov/39501036/ | 2026-11-28 | Full-text XML via Europe PMC (Methods, Results, Fig. 1, Fig. 3, Data/Code Availability, Acknowledgements) |
| **Publication Supplementary Tables** | `41593_2024_1796_MOESM2_ESM.xlsx` (`STable_1_Donor_metadata`, `STable_2_Samples_metadata`) | https://static-content.springer.com/esm/art%3A10.1038%2Fs41593-024-01796-z/MediaObjects/41593_2024_1796_MOESM2_ESM.xlsx | 2026-11-28 | Parsed Sheets 1–2 in memory (donor & sample metadata, RIN, duration, Visium/snRNA-seq batches) |
| **Official Author GitHub Repository** | `saezlab/VisiumMS` (`config/meta.csv`, 1.78 KB) | https://github.com/saezlab/VisiumMS | 2026-11-28 | Inspected repository structure and `config/meta.csv` (UKMSTB donor+block IDs, PMI, MS subtype, cause of death) |
| **Controlled-Access Mirror & Browser** | EGA `EGAC50000000231` · UCSC Cell Browser (`ms-subcortical-lesions`) | https://cells-test.gi.ucsc.edu/?ds=ms-subcortical-lesions | 2026-11-28 | Verified from Lerma-Martín et al. (2024) Data Availability Statement (raw FASTQs are openly public on NCBI SRA `PRJNA1171322`) |

### Core Dataset Identity Summary

| Attribute | Verified Record / Details | Epistemic Status |
| :--- | :--- | :--- |
| **Official GEO Title** | *Cell type mapping reveals tissue niches and interactions in subcortical multiple sclerosis lesions [spatial transcriptomics]* | `[Verified Fact]` (GEO `GSE279181`) |
| **GEO Hierarchy & Dates** | SubSeries `GSE279181` of SuperSeries `GSE279183` (sibling snRNA-seq SubSeries: `GSE279180`). Submitted: 2024-10-10 · Public: 2024-10-21 · Last updated: 2025-01-20 | `[Verified Fact]` (GEO SOFT) |
| **Model / Organism / Build** | Human (*Homo sapiens*, `taxid: 9606`), post-mortem brain tissue; aligned to `GRCh38-2020-A` (10x Genomics reference) | `[Verified Fact]` (GEO & Methods) |
| **Assay Technology & Modality** | **10x Genomics Visium Spatial Gene Expression** (`PN-1000185`, `6.5 × 6.5 mm` capture area, 55-µm multi-cellular spots; poly-A RNA capture; 18-min enzymatic permeabilization; H&E imaging at 10× on Leica DMi8) | `[Verified Fact]` (GEO & Methods) |
| **Sequencing Platform & Pipeline** | Illumina NovaSeq 6000 (`GPL24676`, IKMB Kiel); SpaceRanger `v2.0.0` (note: GEO `extract_protocol_ch1` also mentions `v1.2.2` in an apparent copy-paste sentence referencing "seven libraries"); `cell2location` (`v0.1.3`) deconvolution using paired snRNA-seq (`GSE279180`) | `[Verified Fact]` (GEO & Methods) |
| **Measured Signal** | Spatially barcoded, 3'-biased poly-A UMI counts per 55-µm tissue spot (`67,851` total spots across 18 slides; mean `3,769` spots/slide; mean `1,373` detected genes/spot). Each spot aggregates ~5 cells (multi-cellular mini-bulk), NOT single-cell resolution | `[Verified Fact]` + `[Interpretation]` |

---

## 3. Biological and Experimental Design Assessment

### 3.1 Hierarchical Unit Accounting (Donors, Blocks, Slides, and Spots Are Distinct Units)

| Hierarchical Unit | Verified Count in `GSE279181` | Notes & Discrepancy Resolution |
| :--- | :---: | :--- |
| **Unique human donors ($N_{\text{donors}}$)** | **13** (`7` MS, `6` Controls) | Verified from UKMSTB donor IDs embedded in GEO filenames and `saezlab/VisiumMS/config/meta.csv`. Corrects GEO `overall_design` ("12 MS donors" — conflated slides with donors) and Lerma-Martín Methods ("six people diagnosed with MS" — undercounted by 1; `CO45`/`CO4` is the 7th control in `GSE279180` snRNA-seq only) **`[Verified Fact]`** |
| **Snap-frozen tissue blocks ($N_{\text{blocks}}$)** | **14** (`8` MS, `6` Controls) | Reconstructed from `Patient id` block coordinates in `config/meta.csv` (`MS377` contributes 2 blocks: `A2D2` and `A2D4`; all other donors contribute 1 block each). The 15th block mentioned in Methods is `CO45 A1D4` (snRNA-seq only) **`[Verified Fact]`** |
| **Visium tissue sections / slides ($N_{\text{samples}}$)** | **18** (`12` MS, `6` Controls) | `GSM8563697`–`GSM8563714` (1:1 with 18 SRA runs). Corrects GEO summary & Results paragraph 1 ("ST `n = 19`"); Results paragraph 2 confirms `n = 18` ST slides (`67,851` spots) **`[Verified Fact]`** |
| **Physical 10x Visium glass chips** | **8 chips** (18 capture areas) | `V10S21-343`, `V10S21-344`, `V10S21-345`, `V10S21-349`, `V10U24-086`, `V11M15-328`, `V12M09-030`, `V12M09-031` **`[Verified Fact]`** |
| **Spatial capture spots ($N_{\text{spots}}$)** | **67,851** (mean 3,769/slide) | Individual spots are spatially autocorrelated within slides/blocks/donors and are **never** independent biological replicates **`[Verified Fact]`** |
| **Technical replicate slides** | **Repeated sections from same blocks** | 4 MS blocks yielded 2 Visium slides each (`MS197 P2D3`: `D`/`U`; `MS377 A2D4`: `T`/`I`; `MS497 A3C2`: `I`/`T`; `MS549 P2D5`: `H`/`T`); 15 of 18 ST slides have paired snRNA-seq from the same block in `GSE279180` (`CO96`, `MS94`, `MS197U` are ST-only) **`[Verified Fact]`** |

### 3.2 Complete Donor-by-Block-by-Slide Structure

Reconstructed by joining all 18 GEO `GSM` records (`GSM8563697`–`GSM8563714`), Lerma-Martín et al. (2024) `STable_1` & `STable_2`, and `saezlab/VisiumMS/config/meta.csv` (full 18-row per-slide provenance in [gse279181-sample-inventory.csv](./gse279181-sample-inventory.csv)) **`[Verified Fact]`**:

| UKMSTB Donor | Block(s) | ST Sample Code(s) (`Paper ID`) | Diagnosis / Subtype | Sex | Age (y) | PMI (h) | Dur. (y) | RIN (`STable_2`) | Visium Slide(s) & Batch | Paired snRNA-seq (`GSE279180`) | `GSE138614` Overlap & Control Audit |
| :--- | :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- | :---: | :--- |
| `CO37` | `P5B3` | `CO37` (`CO1`) | Control | M | 84 *(87†)* | 5 | — | 6.1 | `V12M09-030-D1` (B3) | Yes | No overlap (Bladder cancer; Pneumonia) |
| **`PDCO40`** | `A1B2` | `CO40` (`CO2`) | Control | F | 61 | 15 | — | 7.8 *(6.8†)* | `V10S21-343-B1` (B1) | Yes | **CONFIRMED OVERLAP (`GSE138614` `C5`/`PDC40`)** (Ovarian cancer) |
| `CO41` | `A1C4` | `CO41` (`CO3`) | Control | M | 54 | 20 | — | 7.2 | `V12M09-030-A1` (B3) | Yes | No overlap (Lung cancer) |
| `CO74` | `A1A2` | `CO74` (`CO5`) | Control | F | 84 | 22 | — | 7.0 | `V11M15-328-D1` (B2) | Yes | No overlap (Heart failure; Kidney impairment) |
| `CO85` | `A3C2` | `CO85` (`CO6`) | Control | F | 81 | 22 | — | 5.9 | `V10S21-344-C1` (B1) | Yes | No overlap (Cause of death `NA`) |
| **`CO96`** | `A3C3` | `CO96` (`CO7`) | Control *(flagged)* | F | 68 | Missing | — | 7.7 | `V10S21-344-A1` (B1) | No | **FLAGGED: Parkinson's disease in CoD** (`BIO-002` exclusion trigger) |
| `MS94` | `A1D9` | `MS94` (`MS1`) | `MS-CA` (`PPMS`) | F | 42 | 11 | 6 | 8.7 | `V10S21-349-D1` (B1) | No | No overlap (Sole PPMS donor) |
| `MS197` | `P2D3` | `MS197D`, `MS197U` (`MS2, MS3`) | `MS-CA` (`SPMS`) | F | 52 | 10 | Missing | 9.0 | `V10S21-349-B1, C1` (B1) | `D` only (1/2) | No overlap (2 slides, same block `P2D3`) |
| `MS229` | `P2C2` | `MS229` (`MS4`) | `MS-CA` (`SPMS`) | M | 53 | 13 | 16 | 7.0 | `V10S21-349-A1` (B1) | Yes | No overlap |
| `MS377` | `A2D2`; `A2D4` | `MS377N` (`MS6`); `MS377T`, `MS377I` (`MS5, MS7`) | `MS-CA` (`SPMS`) | F | 50 | 22 | 23 | 8.9; 6.5 | `V12M09-031-A1` (B3); `V10S21-345-C1, B1` (B1) | Yes (3/3) | No overlap (**3 slides across 2 blocks from 1 donor**) |
| `MS411` | `A2A2` | `MS411` (`MS8`) | `MS-CA` (`SPMS`) | M | 61 | 24 | 29 | 5.9 | `V10S21-343-D1` (B1) | Yes | No overlap |
| `MS497` | `A3C2` | `MS497I`, `MS497T` (`MS9, MS10`) | `MS-CI` (`SPMS`) | F | 60 | 26 | 29 | 6.1 | `V10U24-086-C1, D1` (B1) | Yes (2/2) | No overlap (2 slides, same block `A3C2`) |
| **`MS549`** | `P2D5` | `MS549H`, `MS549T` (`MS11, MS12`) | `MS-CI` (`SPMS`) | M | 50 | 8 | 29 | 8.0 | `V10U24-086-B1, A1` (B1) | Yes (2/2) | **CONFIRMED OVERLAP (`GSE138614` `MS7`/`MS549`)** (2 slides, same block) |

*†Verified source discrepancies:* `CO37` age is `84` in GEO and `STable_1`/`STable_2` vs. `87` in `config/meta.csv`; `CO40` RIN is `6.8` in `STable_1` vs. `7.8` in `STable_2` and `config/meta.csv`.

### 3.3 Group Totals, Anatomical Context, and Pairing Structure

- **Group counts (Unique Donors / Blocks / Slides):**
  - `Control`: **6 donors** (`5` non-neurodegenerative; `4` non-overlapping non-neurodegenerative) / `6` blocks / `6` slides.
  - `Chronic Active (MS-CA)`: **5 donors** (all non-overlapping with `GSE138614`) / `6` blocks / `8` slides.
  - `Chronic Inactive (MS-CI)`: **2 donors** (**only `1` non-overlapping** after removing `MS549`!) / `2` blocks / `4` slides.
  - `Active (AL)`, `Remyelinating (RL)`, standalone `NAWM`: **0 donors / 0 slides**.
- **Anatomical context & GM caveat:** All blocks are subcortical white matter from `"Cerebrum"` (exact lobe/hemisphere/tract unreported); however, Lerma-Martín et al. (2024) Methods explicitly state *"in certain cases, small adjacent GM areas have been captured during tissue sectioning"* (and neuronal clusters `NEU` and `GM`/`EP` spots were annotated). Strict filtering of `GM` and ependyma (`EP`) spots is mandatory for any WM-specific analysis **`[Verified Fact]`**.
- **Histopathological staging:** Performed by an MS neuropathologist using LFB-PAS (myelin), CD68 and CD163 (myeloid activation), and Turnbull blue (iron) per Kuhlmann et al. (2017) criteria (`MS-CA` vs. `MS-CI`; shadow plaques excluded) **`[Verified Fact]`**.
- **Within-donor pairing:**
  - **Inter-stage pairing (`MS-CA` vs. `MS-CI`):** **0 paired donors** (disjoint donor sets).
  - **Standalone `NAWM` block pairing:** **0 paired donors** (no separate `NAWM` slides exist).
  - **Intra-slide spatial niche pairing (`LC` / `LR` vs. `PPWM`):** **Yes — up to 7 MS donors** (`6` non-overlapping with `GSE138614`), because each MS slide was centered on the lesion border to capture `PPWM`, `LR`, and `LC` on the same section (exact per-slide spot counts per niche remain to be verified upon data inspection in `BIO-007`/`BIO-008`, since `EP`/`GM` presence varies by slide **`[Unknown]`**).

---

## 4. Scientific Suitability for the `BIO-002` Research Question

Evaluated against `BIO-002`'s core research question ([initial-ms-research-question.md](../scientific-methodology/initial-ms-research-question.md)):

> *In human MS white-matter transcriptomic datasets, which gene-expression patterns and biological pathways are associated with distinct lesion states compared with appropriate reference tissue, and which findings are reproducible across datasets?*

| Candidate Analysis / Comparison | Biological Question | Available Groups | Independent Donors / Slides | Pairing Structure | Main Confounders | Suitability Classification |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **1. Intra-slide focal lesion niches (`LC` / `LR`) vs. `PPWM`** | Which genes/pathways localize to lesion rim or core relative to periplaque WM within MS sections? | `LC`, `LR`, `PPWM` spots within MS slides (excluding `GM`/`EP`) | **7 MS donors** (`6` non-overlapping) / `12` slides (`5 CA` + `2 CI` donors) | **Intra-donor & intra-slide paired** (controls donor constants + slide chip) | Periplaque WM ≠ distant NAWM ≠ healthy WM; multi-cellular 55-µm spot mixing; unequal slides/donor; spot sparsity (~1,373 genes/spot); per-slide niche presence unverified until `BIO-007` | **Potentially feasible exploratory & unique complementary evidence** *(small donor $N$; power unestablished)* |
| **2. `MS-CA` vs. `MS-CI` (whole-WM or niche-matched)** | Which signatures distinguish chronic active from chronic inactive lesions? | `MS-CA` vs. `MS-CI` | **`5` vs. `2` donors** (`5` vs. **`1`** non-overlapping) / `8` vs. `4` slides | **Unpaired** (0 shared donors) | **Severe:** `N = 2` CI donors; **100% collinearity** of `MS-CI` with single chip `V10U24-086`; repeated same-block slides (`MS497`, `MS549`); `MS549` overlaps `GSE138614` | **Unsuitable** *(severely underpowered & slide-confounded; descriptive only)* |
| **3. `Active (AL)` / `Remyelinating (RL)` comparisons** | Signatures of active demyelination or remyelination | None (`0` AL, `0` RL) | `0` donors / `0` slides | None | Absent from dataset | **Unsuitable** |
| **4. `MS` (or `MS-CA`) WM vs. Control WM** | Which WM programs differ between MS lesions and non-neurological control WM? | `MS` (`7` donors; `5 CA`) vs. `Control` (`6` donors; `5` excl. `CO96`; `4` de-duplicated) | `7` vs. `5` donors (`6` vs. `4` de-duplicated) / `12` vs. `5` slides | **Unpaired** | **Severe:** ~19–20 y age gap (CTRL 72.0y vs. MS 52.6y); 7/8 Visium chips single-condition; ~2× higher CTRL sequencing depth; `CO96` Parkinson's pathology; cancer vs. pneumonia/MS CoD; GM contamination | **Unsuitable for confirmatory DE; heavily confounded exploratory only** |
| **5. Cell-type / cell-state expression & composition** | Which cell lineages and niches drive rim vs. core pathology? | Multi-cellular Visium spots + pre-computed `cell2location` deconvolution (`GSE279180` reference) | `13` donors / `18` slides | Intra-slide spatial niches | Visium spots mix ~5 cells/spot (cannot prove cell-intrinsic DE alone); `cell2location` depends on sibling snRNA-seq reference (`GSE279180`), which carries nuclear microglial-activation dropout (`Thrupp et al., 2020`) | **Complementary spatial-niche composition aid only** *(not standalone cell-intrinsic DE)* |
| **6. Independent replication of `GSE138614` findings** | Do `GSE138614` bulk lesion-vs-NAWM signatures replicate independently? | De-duplicated MS (`6` donors: `5 CA`, `1 CI`) vs. intra-slide `PPWM` or de-duplicated CTRL (`4` donors) | `6` non-overlapping MS donors (`4` non-overlapping clean CTRL) | Intra-slide (`LC`/`LR` vs `PPWM`) only | **Partial donor overlap (`MS549`, `PDCO40`)**, shared UKMSTB biobank, fundamental modality gap (sparse 3' poly-A Visium vs. bulk Ribo-Zero total RNA), `PPWM` ≠ distant `NAWM`, small $N$ | **NOT independent replication; restricted cross-modality exploratory corroboration only (after donor de-duplication)** |

---

## 5. Confounding and Methodological Limitations

### 5.1 Quantitative Covariate & Technical Summary by Group

Computed directly from GEO `GSE279181`, SRA `PRJNA1171322`, `STable_2`, and `config/meta.csv` **`[Verified Fact]`**:

| Group | $N_{\text{donors}}$ | $N_{\text{blocks}}$ | $N_{\text{slides}}$ | Male Donors / Slides | Donor Mean Age (Range) | PMI Avail. & Mean (Range) | Slide Mean RIN (Range) | SRA Spots Median (Range) | Visium Chips |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **Control (`CTRL`)** | 6 *(4 clean indep.)* | 6 | 6 | 2/6 · 2/6 | **72.0 y** (54–84) | 5/6 · 16.8 h (5–22 h) | 6.95 (5.9–7.8) | **193.5M** (166.4M–334.8M) | `V10S21-343`, `-344`, `V11M15-328`, `V12M09-030` |
| **Chronic Active (`MS-CA`)** | 5 | 6 | 8 | 2/5 · 2/8 | **51.6 y** (42–61) | 5/5 · 16.0 h (10–24 h) | 7.69 (5.9–9.0) | **101.9M** (81.0M–400.4M) | `V10S21-343`, `-345`, `-349`, `V12M09-031` |
| **Chronic Inactive (`MS-CI`)** | **2** *(1 indep.)* | 2 | 4 | 1/2 · 2/4 | **55.0 y** (50–60) | 2/2 · 17.0 h (8–26 h) | 7.05 (6.1–8.0) | **121.9M** (95.6M–172.3M) | **`V10U24-086` ONLY (4/4)** |

### 5.2 Evidence-Classified Limitations and Confounders

| Factor | 1. Directly Observed Evidence `[Verified Fact]` | 2. Plausible Unverified Hypotheses `[Interpretation]` | 3. Unknown / Unavailable `[Unknown]` | 4. Required Pre-Analysis Checks (`BIO-007`/`BIO-008`) |
| :--- | :--- | :--- | :--- | :--- |
| **Physical Visium slide & batch collinearity** | 7 of 8 Visium chips hold a single condition/lesion type; `V10U24-086` holds 4/4 `MS-CI` slides (with H&E TIFFs `297–336 MB` vs. `52–98 MB` on all other slides). `STable_2` `Batch Visium` places 14 slides in B1, 1 (`CO74`) in B2, and 3 (`CO37, CO41, MS377N`) in B3. | Technical chip-level capture efficiency, permeabilization, imaging, or Visium batch effects may confound `MS-CI vs. MS-CA` and `Control vs. MS` contrasts—**not** yet proven solely from chip layout or TIFF size, but cannot be statistically separated for `MS-CI` (`V10U24-086`). | Exact capture-date, library-prep pool, flow-cell ID, and why `V10U24-086` TIFFs are 3–6× larger; proportion of expression variance driven by chip/batch in WM-only pseudobulk. | Unsupervised PCA, RLE, spot UMI/gene distributions, and variance partitioning against `visium_slide_id`, `visium_batch_table_s2`, and lesion type (and check whether chip effects appear inside `Batch 1`). |
| **Sequencing depth imbalance** | Control SRA runs have median `193.5M` spots (`166–335M`) vs. `MS-CA` `101.9M` (`81–400M`; `MS377N` Batch 3 = `400.4M`) and `MS-CI` `121.9M` (`96–172M`). | Depth disparity may shift low-abundance gene detection and dropout rates between `CTRL` and `MS`, especially in sparse Visium spots; depth alone does not prove batch confounding after UMI deduplication/normalization. | Per-spot sequencing saturation, fraction reads in spots under tissue, and UMI-per-spot distributions across groups (requires inspecting processed SpaceRanger metrics in `BIO-007`/`BIO-008`). | Audit per-slide median UMIs/spot, detected genes/spot, mitochondrial fraction, and correlation of PCs with depth before any inter-group comparison. |
| **Age confounding (`CTRL` vs. `MS`)** | Control donor mean age = `72.0 y` (`54–84`; `CO37` = `87` in `meta.csv`) vs. MS donor mean age = `52.6 y` (`42–61`) — a ~19–20 year gap with minimal overlap (`54–61`). | Normal brain aging (myelin maintenance, microglial priming, vascular/senescence signatures) may systematically confound `MS vs. Control` differences and cannot be cleanly separated when donor $N$ is small. | Biological aging trajectories vs. MS pathology in non-overlapping age tails (`<54` MS-only; `>61` CTRL-only). | Restrict primary use to intra-donor niche comparisons (`LC`/`LR` vs. `PPWM`); if `MS vs. CTRL` is explored, evaluate age-restricted sensitivity checks (`50–68 y`) and disclose age confounding explicitly. |
| **Control neuropathology & CoD confounding** | `CO96` lists `"Parkinson's disease"` in `config/meta.csv` CoD (and lacks PMI); `CO37, PDCO40, CO41` died of cancer; `CO85` has `NA` CoD; 7/7 MS donors died of pneumonia or end-stage MS. | Including `CO96` introduces neurodegenerative confounding into the control baseline; cancer vs. terminal pneumonia/MS creates unresolvable agonal confounding in `MS vs. CTRL`. | Full neuropathological Braak/CERAD/α-synuclein staging and brain pH / agonal scores for all 13 donors. | Exclude `CO96` from any non-neurological control reference per `BIO-002`; disclose CoD confounding in any control-referenced analysis. |
| **Repeated slides / blocks & pseudoreplication** | 4 MS blocks have 2 slides each (`MS197`, `MS377 A2D4`, `MS497`, `MS549`), and `MS377` has 3 slides across 2 blocks. Lerma-Martín Methods ran `PyDESeq2` per slide (`~Lesion + Sex`) without `donor_id` or `block_id`. | Slide-level DE inflates effective sample size and Type I error; `MS377` (3/8 `CA` slides) and `MS549`/`MS497` (2/4 `CI` slides each) exert high donor leverage. | Spatial distance/overlap between paired sections cut from the same block (`D`/`U`, `T`/`I`, `H`/`T`). | Aggregate spots to **donor × niche** pseudobulk (or fit donor/block-aware hierarchical models); never reuse slide-level pseudoreplicated DEGs as donor-valid statistics. |
| **Clinical & anatomical metadata gaps** | `config/meta.csv` provides sex, age, RIN (`>=5.9`), PMI (12/13 donors), MS subtype (`6 SPMS`, `1 PPMS` [`MS94`]), duration (6/7 MS), CoD (12/13). Zero DMT/medication records; anatomy only `"Cerebrum"`; small adjacent `GM` captured on some slides. | Prior DMTs/steroids and unrecorded WM tract locations may drive inter-donor variance; retained `GM`/`EP` spots would severely confound WM lesion signatures. | Lifetime/terminal DMTs, exact brain lobe/WM tract, and exact proportion of `GM`/`EP`/`PPWM`/`LR`/`LC` spots on each slide. | Explicitly filter out pathologist/MOFA+ annotated `GM` and `EP` spots in `BIO-007`/`BIO-008`; document missing DMTs and WM sub-region as irreducible limitations. |
| **Modality & deconvolution limits** | 10x Visium 55-µm spots (~5 cells/spot, ~1,373 genes/spot, 3' poly-A); `cell2location` deconvolution relies on sibling snRNA-seq (`GSE279180`). | Multi-cellular spots mix cell abundance with per-cell regulation; sparse 3' poly-A capture misses low-expression and non-coding transcripts seen in `GSE138614`; snRNA-seq reference under-captures microglial activation (`Thrupp et al., 2020`). | Exact gene-universe overlap between SpaceRanger `GRCh38-2020-A` detected genes and `GSE138614` total-RNA counts. | Audit detected gene universe and spot-level sparsity in `BIO-008`; treat `cell2location` outputs as model-dependent niche composition estimates rather than cell-intrinsic DE. |

---

## 6. Independence and Overlap with `GSE138614`

### Classification: **`Partially overlapping cohort`** `[Verified Fact]`

Both `GSE138614` (`Elkjær et al., 2019`; `Frisch et al., 2020`; `Elkjær et al., 2024`) and `GSE279181` (`Lerma-Martín et al., 2024`) obtained 100% of their human post-mortem brain tissue from the **UK Multiple Sclerosis Society Tissue Bank (UKMSTB) at Imperial College London** (acknowledging D. Gveric / R. Reynolds at Imperial College London; UK ethics `MREC/02/2/39` and `08/MRE09/31`) **`[Verified Fact]`**.

Cross-auditing all 13 donors in `GSE279181` (`saezlab/VisiumMS/config/meta.csv` & GEO filenames) against all 15 donors in `GSE138614` (`Elkjær et al., 2019 Table S1`, [gse138614-sample-inventory.csv](./gse138614-sample-inventory.csv)) establishes:

| Overlapping Donor | `GSE138614` Record (`Elkjær et al., 2019`) | `GSE279181` Record (`Lerma-Martín et al., 2024`) | Verification Status | Impact on Validation |
| :--- | :--- | :--- | :--- | :--- |
| **`MS549`** | `MS7` / Bank ID `MS549` · Male · Age `50` · PMI `8 h` · `SPMS` (`29 y` duration) · CoD: `End stage of MS` (`2 AL, 1 CA, 1 RL`) | `MS11, MS12` (`GSM8563713` `MS549H`, `GSM8563714` `MS549T`) · Bank ID `MS549 P2D5` · Male · Age `50` · PMI `8 h` · `SPMS` (`29 y` duration) · CoD: `MS` (`2 MS-CI` slides) | **100% Confirmed Overlap** (exact match across bank ID, sex, age, PMI, subtype, duration, CoD) | Removes **50% (1/2) of all `MS-CI` donors** and **50% (2/4) of all `MS-CI` slides** from any de-duplicated validation |
| **`PDCO40` / `PDC40`** | `C5` / Bank ID `PDC40` · Female · Age `61` · PMI missing (`-`) · CoD: `Ovarian cancer` (`5 WM` samples) | `CO2` (`GSM8563698` `CO40`) · Bank ID `PDCO40 A1B2` · Female · Age `61` · PMI `15 h` · CoD: `Ovarian cancer` (`1 CTRL` slide) | **100% Confirmed Overlap** (exact match across Imperial/PDC bank ID `40`, sex, age, CoD; `meta.csv` also supplies the PMI `15 h` missing in Elkjær `Table S1`) | Removes **1/6 Control donors** (leaving only **4** non-overlapping, non-neurodegenerative controls after also excluding `CO96`) |
| **Remaining 11 donors** (`MS94, MS197, MS229, MS377, MS411, MS497`; `CO37, CO41, CO74, CO85, CO96`) | None match any of `MS408, MS423, MS506, MS513, MS528, MS530, MS576, MS585, MS403, C25, C36, C48, PDC39` | Present in `GSE279181` (UKMSTB) | **Confirmed Non-Overlapping Donors** (same UKMSTB biobank) | `6` non-overlapping MS donors (`5 CA`, `1 CI`) and `4` clean non-overlapping Controls remain |

- **Can `GSE279181` serve as independent validation of `GSE138614`?** **No — not as a whole dataset, and only very weakly even after donor de-duplication** **`[Interpretation]`**. Removing `MS549` and `PDCO40` eliminates donor circularity, but the remaining de-duplicated cohort is very small (`6` MS donors [`5 CA`, `1 CI`] and `4` non-neurodegenerative controls), still shares the same UKMSTB biobank (potential shared autopsy/preservation practices), and uses a fundamentally different modality (3' poly-A sparse spatial Visium vs. bulk Ribo-Zero total RNA-seq).
- **Can `GSE279181` still provide valuable complementary evidence despite partial overlap?** **Yes** **`[Interpretation]`**. Even without qualifying as independent bulk replication, `GSE279181` offers **orthogonal spatial resolution** (separating `LC`, `LR`, and `PPWM` niches on the same tissue section, linked to paired snRNA-seq `cell2location` deconvolution) that directly addresses `GSE138614`'s inability to distinguish chronic active rim biology from hypocellular core biology.

---

## 7. Data Availability and Practical Feasibility

All file structures and sizes below were verified from GEO FTP `filelist.txt` and SRA XML without downloading data **`[Verified Fact]`**:

| Data Layer | Accession / Artifact | Format & Size | Access & License | Practical Feasibility |
| :--- | :--- | :--- | :--- | :--- |
| **Processed per-slide AnnData & matrices** | `GSE279181_RAW.tar` (18 slides × 13 files/slide; `filelist.txt` verified) | **6.00 GiB** total TAR: SpaceRanger `matrix.mtx.gz`/`barcodes`/`features` (`353.7 MB` total across 18 slides) + curated `visium_*.h5ad` (`3.69 GB` total, `133–236 MB`/slide) + H&E `pic.tif.gz` (`2.21 GB` total) + `spatial_enrichment.csv.gz` + JSON/PNGs | **Public, open access** (direct GEO FTP; no dbGaP/EGA gate required for GEO files) | **High feasibility** if retrieving individual per-GSM SpaceRanger matrices (`~354 MB` total) or `.h5ad` files selectively via GEO individual file URLs rather than unpacking all 2.2 GB of raw TIFFs |
| **Raw sequencing reads (FASTQ/SRA)** | SRA `PRJNA1171322` (`SRR30942147`–`SRR30942164`, 18 paired-end runs) | **272.07 GB** total SRA archive (`7.05–51.31 GB`/run) | **Public, open access** (`is_public="true"` for 18/18 runs; mirrored under controlled-access EGA `EGAC50000000231`) | Unnecessary to download in full for Phase 1–5; SpaceRanger matrices and `.h5ad` objects suffice once verified in `BIO-007`/`BIO-008` |
| **Donor & sample clinical metadata** | Split across GEO GSM + `STable_1`/`STable_2` + `saezlab/VisiumMS/config/meta.csv` | `meta.csv` (`1.78 KB`), `STable_1`/`STable_2` (in `5.72 MB` `.xlsx`) | **Public, open access** (GitHub repo includes `LICENSE` [GPL-3.0 size 35 KB]; article CC-BY-4.0) | **Ready** — curated and reconciled in compact [gse279181-sample-inventory.csv](./gse279181-sample-inventory.csv) (`4.2 KB`, 18 rows) |
| **Sibling snRNA-seq reference** | `GSE279180` (`16` GSMs, `103,794` nuclei; `GSE279180_sn_atlas.h5ad`) | Open GEO supplementary `.h5ad` & `RAW.tar` | **Public, open access** | Out of scope for `BIO-004`, but available as an explicit future option if BioDiscovery later evaluates `GSE279180` under a separate dataset-assessment ticket |

---

## 8. Comparison with `GSE138614`

| Dimension | `GSE138614` (`Elkjær et al., 2019`) | `GSE279181` (`Lerma-Martín et al., 2024`) |
| :--- | :--- | :--- |
| **Cohort & donor independence** | 15 UKMSTB donors (`10 MS`, `5 CTRL`) | 13 UKMSTB donors (`7 MS`, `6 CTRL`); **partially overlapping** (**2 confirmed duplicates**: `MS549`, `PDCO40`/`PDC40`) |
| **Tissue & anatomical context** | Post-mortem brain WM only (`0` GM); lobe/tract unknown; `10–100 mg` microdissected blocks; **rim & core blended** | Post-mortem subcortical `"Cerebrum"` WM centered on lesion rim; **small adjacent `GM` / `EP` captured on some slides** (must be filtered); **rim (`LR`), core (`LC`), and `PPWM` spatially resolved** |
| **Disease subtype** | Progressive MS (`8 SPMS`, `1 PPMS`, `1 unspec. PMS`; `0 RRMS`) | Progressive MS (`6 SPMS`, `1 PPMS` [`MS94`]; `0 RRMS`) |
| **Assay modality** | Bulk **total RNA-seq** (Ribo-Zero rRNA-depleted, paired-end `2 × 80 bp`, ~17k–19.5k expressed genes) | **10x Genomics Visium spatial transcriptomics** (3' poly-A, 55-µm multi-cellular spots, `67,851` spots, mean `1,373` genes/spot) |
| **Sample & donor structure** | 98 samples / 15 donors (`4–11`/MS donor, `5`/CTRL donor) | 18 Visium slides / 14 blocks / 13 donors (`1–3` slides/MS donor; `1`/CTRL donor) |
| **Lesion-state coverage** | `NAWM` (7d/21s), `AL` (7d/16s), `CA` (6d/17s), `IL` (4d/14s), `RL` (4d/5s), `WM` (5d/25s) | `MS-CA` (5d/8s), `MS-CI` (2d/4s), `CTRL` (6d/6s); **0 `AL`, 0 `RL`, 0 standalone `NAWM`** |
| **Reference tissue** | Intra-donor `NAWM` (`7` MS donors) + Control `WM` (`5` donors) | Intra-slide `PPWM` (`7` MS donors) + Control `WM` (`6` donors; `5` excl. `CO96`; `4` de-duplicated) |
| **Pairing** | `7` paired MS donors (pooled focal lesions vs. `NAWM`); `2–4` for single stages | `0` paired across `CA` vs. `CI` or standalone `NAWM`; **`7` MS donors (`6` non-overlapping) paired intra-slide across `LC`/`LR`/`PPWM`** |
| **Major confounders** | Cancer CoD & missing PMI×female sex in controls; unverified `Sample_1..63` vs. `64..98` batch hypothesis; `341k`-spot outlier; unpublished RIN/DMTs/anatomy; bulk cell mixing | **~20-y age gap** (`CTRL` 72y vs. `MS` 53y); **100% chip collinearity for `MS-CI` (`V10U24-086`)**; `CO96` Parkinson's disease; ~2× CTRL depth; repeated same-block slides; `GM` capture; spot sparsity & unpublished DMTs |
| **Data availability** | Open raw counts (`5.0 MB` + `4.4 MB` NCBI) & `405 GB` SRA | Open SpaceRanger matrices (`~354 MB`), curated `.h5ad` (`3.69 GB`), `6.0 GB` TAR, & `272 GB` SRA |
| **Main scientific contribution** | Broad transcriptome-wide bulk progressive-MS WM discovery across 5 tissue states (`Fallback A` paired focal lesion vs. `NAWM`) | **Spatial-niche localization (`LC` vs. `LR` vs. `PPWM`)** resolving rim vs. core biology invisible in bulk `GSE138614`, plus limited de-duplicated cross-modality corroboration |

### Explicit Answer: Does `GSE279181` Strengthen the MS Research Programme, and If So, How?

**Yes — narrowly, as a *complementary spatial-localization dataset*, NOT as an independent replication cohort for `GSE138614`** **`[Interpretation]`**.

- **Where it genuinely strengthens BioDiscovery:** `GSE138614`'s single biggest biological blind spot is that bulk microdissection blends chronic active lesion rims, hypocellular cores, and periplaque tissue. `GSE279181` directly fills that gap by enabling **donor-aware, intra-slide spatial niche mapping (`LR` vs. `LC` vs. `PPWM`)** across 7 progressive MS donors (`6` non-overlapping with `GSE138614`), allowing BioDiscovery to ask whether candidate lesion-associated pathways discovered in `GSE138614` localize to inflammatory lesion rims versus gliotic lesion cores.
- **Where it does NOT strengthen BioDiscovery (and would mislead if misused):** Because `GSE279181` shares 2 confirmed donors (`MS549`, `PDCO40`) and the same UKMSTB biobank with `GSE138614`, has only 2 `MS-CI` donors (1 non-overlapping, 100% confounded with slide `V10U24-086`), lacks `AL`/`RL`/standalone `NAWM`, carries a ~20-year Control–MS age gap plus Parkinson's disease in `CO96`, and profiles sparse 3' poly-A spatial spots rather than bulk total RNA, **it cannot fulfill `BIO-002` Conditional Module 6 (genuinely independent external cohort replication)**. BioDiscovery will still need a truly independent, non-UKMSTB MS white-matter cohort (e.g., from the Netherlands Brain Bank or another independent brain bank, evaluated in a future ticket) if formal independent replication (`BIO-027`) is pursued.

---

## 9. Final Recommendation

### Outcome: **`ACCEPT WITH RESTRICTIONS`** `[Recommendation]`

This recommendation is grounded strictly in `GSE279181`'s verified scientific properties—**not** because `GSE279181` appeared as a secondary candidate in the project roadmap.

1. **Intended Role in BioDiscovery:** **Complementary spatial-niche localization and restricted, donor-de-duplicated exploratory cross-modality corroboration dataset** (activating a spatially scoped variant of `BIO-002` Module 2/5 strictly on WM niches, while keeping `BIO-002` Module 6 [Independent Cross-Cohort Replication] **DEFERRED** until a non-UKMSTB cohort is assessed).
2. **Comparisons `GSE279181` Can Support (Strictly Exploratory & Donor-Aware):**
   - *Primary complementary analysis:* Intra-donor, intra-slide **WM spatial niche contrasts (`Lesion Rim [LR]` and `Lesion Core [LC]` vs. `Periplaque WM [PPWM]`)** after removing `GM`/`EP` spots and aggregating to donor-level pseudobulk across **$N = 7$ MS donors** (or **$N = 6$ non-overlapping MS donors** when cross-checking `GSE138614` candidate pathways). Small donor $N$ means statistical power is unestablished and results remain strictly exploratory.
   - *Spatial-niche composition contextualization:* Mapping `GSE138614` bulk candidate gene sets onto `GSE279181` spatial niches and `cell2location` niche-composition profiles as a descriptive biological localization aid.
   - *Strictly restricted cross-modality directional check:* Comparing directional concordance of locked `GSE138614` focal-lesion-vs-NAWM signatures against donor-de-duplicated `GSE279181` (`LC`/`LR` vs. `PPWM` on the 6 non-overlapping MS donors) — explicitly labeled **exploratory cross-modality corroboration, NOT independent replication**.
3. **Comparisons `GSE279181` Cannot Support:**
   - Independent external validation of `GSE138614` without de-duplication (or claiming full biobank-independent replication even after removing `MS549` and `PDCO40`).
   - Confirmatory or standalone `MS-CI` differential expression or `MS-CA vs. MS-CI` contrasts (`N = 2` CI donors; `1` non-overlapping; 100% confounded with Visium chip `V10U24-086`).
   - Confirmatory `MS vs. Control WM` differential expression (~20-year age gap, `CO96` Parkinson's pathology, 7/8 single-condition chips, ~2× sequencing-depth disparity).
   - `Active (AL)`, `Remyelinating (RL)`, or standalone `NAWM` analyses (0 slides), cell-intrinsic DE from multi-cellular Visium spots alone, or slide-level pseudoreplicated DE (reusing Lerma-Martín `STable_7_Niche_DEG` as donor-valid statistics).
4. **Can It Serve as Independent Replication of `GSE138614`?** **No.** It is a **partially overlapping UKMSTB cohort** (`MS549` and `PDCO40` confirmed duplicates) on a different assay modality (`10x Visium` vs. bulk total RNA-seq).
5. **Main Limitations:** Partial donor overlap with `GSE138614`, very small donor counts (`5 CA`, `2 CI`, `4` clean non-overlapping controls), `CO96` Parkinson's disease pathology, ~20-year Control–MS age gap, 100% chip collinearity for `MS-CI` (`V10U24-086`), repeated same-block slides, adjacent `GM`/`EP` capture, sparse 55-µm multi-cellular poly-A spots (~1,373 genes/spot), missing DMT history and WM sub-region, and minor source metadata inconsistencies (`CO37` age, `CO40` RIN, 18 vs. 19 slide prose).
6. **Mandatory Prerequisites Before Future Analysis (`BIO-006`–`BIO-010`):**
   - **Prerequisite 1 (Donor De-Duplication & Control Exclusion):** Explicitly remove `CO96` (Parkinson's disease) from any non-neurological control arm, and explicitly exclude `MS549` (`MS549H`/`MS549T`) and `PDCO40` (`CO40`) from any cross-cohort corroboration against `GSE138614` (anchored on [gse279181-sample-inventory.csv](./gse279181-sample-inventory.csv)).
   - **Prerequisite 2 (Anatomical WM Filtering):** Inspect per-slide niche annotations inside the curated `.h5ad` objects in `BIO-007`/`BIO-008` and strictly filter out `GM` and `EP` spots so all analyses remain white-matter-specific, verifying exact per-donor spot counts in `PPWM`, `LR`, and `LC`.
   - **Prerequisite 3 (Strict Donor-Level Pseudobulk Aggregation):** Collapse repeated sections from the same tissue block/donor (`MS197D/U`, `MS377N/T/I`, `MS497I/T`, `MS549H/T`) to **donor × niche** pseudobulk (or donor/block hierarchical models) and run leave-one-donor-out checks (especially for `MS377` and `MS94` [sole PPMS]).
   - **Prerequisite 4 (Chip, Batch, Depth & Metadata Reconciliation):** Audit Visium chip (`visium_slide_id`), `Batch Visium`, sequencing saturation, and UMI/gene sparsity via unsupervised PCA/RLE in `BIO-008`, and reconcile the `CO37` age (`84` vs. `87`) and `CO40` RIN (`6.8` vs. `7.8`) discrepancies.
   - **Prerequisite 5 (Preserve Independent-Validation Gate):** Keep `BIO-002` Module 6 (Independent Cross-Cohort Replication) open for a genuinely independent, non-UKMSTB MS WM dataset in a future dataset-assessment ticket rather than overclaiming replication from `GSE279181`.

---

## 10. Explicit Unknowns

1. Exact per-slide spot counts within each annotated niche (`WM`, `PPWM`, `LR`, `LC`, `GM`, `EP`) across the 18 slides — and specifically whether all 12 MS slides contain sufficient `PPWM`, `LR`, and `LC` spots after `GM`/`EP` removal (intentionally deferred to `BIO-007`/`BIO-008` without downloading `.h5ad` files).
2. True gene-universe overlap and expression dynamic-range comparability between SpaceRanger `GRCh38-2020-A` sparse Visium UMI counts and `GSE138614` bulk Ribo-Zero total RNA-seq counts.
3. Exact fraction of WM-only expression variance attributable to physical Visium chip (`visium_slide_id`), `Batch Visium` (`1–3`), sequencing depth, or imaging differences (`V10U24-086` 300 MB TIFFs).
4. Exact resolution of `CO37` age (`84` in GEO/`STable_1`/`STable_2` vs. `87` in `config/meta.csv`) and `CO40` RIN (`6.8` in `STable_1` vs. `7.8` in `STable_2`/`config/meta.csv`).
5. Lifetime/pre-terminal DMT, corticosteroid, and immunosuppressant exposure, exact cerebral lobe/WM tract coordinates, brain pH, and agonal scores for all 13 donors, plus `CO85` cause of death, `CO96` PMI, and `MS197` disease duration.
6. Spatial proximity or histological overlap between paired sections taken from the same tissue block (`MS197D/U`, `MS377T/I`, `MS497I/T`, `MS549H/T`).

---

## 11. Minimal Reproducibility Inventory

Because GEO `GSE279181` GSM records use anonymous titles (`brain, ST multiple sclerosis, 1..12`) without explicit `donor_id`, `block_id`, `visium_batch`, or overlap fields, a compact 18-row metadata-only inventory was created to make every donor, block, slide, chip, depth, and overlap count independently reproducible: [gse279181-sample-inventory.csv](./gse279181-sample-inventory.csv) (`4.2 KB`, zero expression values, zero clinical free text).

- **Directly sourced columns:** `gsm_accession`, `geo_title`, `condition_geo`, `lesion_type_geo`, `sex_geo`, `age_geo`, `biosample_accession`, `sra_experiment` (NCBI GEO `GSE279181`); `sra_run`, `sra_total_spots` (NCBI SRA `PRJNA1171322`); `tiff_size_mb` (GEO `filelist.txt`); `paper_sample_id`, `rin_table_s2`, `visium_batch_table_s2` (Lerma-Martín `STable_2`); `ukmstb_donor_id`, `ukmstb_block_id`, `ms_subtype_meta_csv`, `pmi_hrs_meta_csv` (`saezlab/VisiumMS/config/meta.csv`).
- **Derived / parsed columns:** `sample_code`, `visium_slide_id`, `visium_capture_area` (parsed from GEO supplementary filenames); `paired_snrna_gse279180` (derived from `STable_2` & `GSE279180` GSM listing); `gse138614_overlap_status` and `audit_flag` (derived from `BIO-003`/`BIO-004` cross-audit).

---

## 12. References

| # | Identifier / Authors | Title / Resource | Source / Journal | Stable URL |
| :---: | :--- | :--- | :--- | :--- |
| 1 | NCBI GEO `GSE279181` (2024–2025) | Cell type mapping reveals tissue niches and interactions in subcortical multiple sclerosis lesions [spatial transcriptomics] (`GPL24676`; 18 GSMs `GSM8563697`–`GSM8563714`) | NCBI Gene Expression Omnibus (SubSeries of `GSE279183`) | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279181 |
| 2 | NCBI GEO `GSE279183` / `GSE279180` | SuperSeries `GSE279183` and paired snRNA-seq SubSeries `GSE279180` (16 GSMs `GSM8563681`–`GSM8563696`) | NCBI Gene Expression Omnibus | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279183 |
| 3 | NCBI BioProject `PRJNA1171322` | Raw 10x Visium sequencing runs (`SRR30942147`–`SRR30942164`, `SRX26344886`–`SRX26344903`) and BioSamples (`SAMN44240377`–`SAMN44240394`) | NCBI SRA / BioProject | https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1171322 |
| 4 | Lerma-Martín C, Badia-i-Mompel P, Ramirez Flores RO, et al. (2024) | Cell type mapping reveals tissue niches and interactions in subcortical multiple sclerosis lesions (incl. `MOESM2_ESM.xlsx` `STable_1`, `STable_2`) | *Nature Neuroscience* 27:2354–2365 · PMID `39501036` · PMCID `PMC11614744` · DOI `10.1038/s41593-024-01796-z` | https://pubmed.ncbi.nlm.nih.gov/39501036/ |
| 5 | Saez-Rodriguez Lab (`saezlab/VisiumMS`) | Official analysis repository and sample metadata (`config/meta.csv`) for Lerma-Martín et al. (2024) | GitHub | https://github.com/saezlab/VisiumMS |
| 6 | Elkjær ML, Frisch T, Reynolds R, et al. (2019) | Molecular signature of different lesion types in the brain white matter of patients with progressive multiple sclerosis (`GSE138614`; `Table S1` used for donor-overlap verification) | *Acta Neuropathologica Communications* 7:205 · PMID `31829262` · DOI `10.1186/s40478-019-0855-7` | https://pubmed.ncbi.nlm.nih.gov/31829262/ |
| 7 | Kuhlmann T, Ludwin S, Prat A, et al. (2017) | An updated histological classification system for multiple sclerosis lesions | *Acta Neuropathologica* 133:13–24 · PMID `27988845` · DOI `10.1007/s00401-016-1653-y` | https://pubmed.ncbi.nlm.nih.gov/27988845/ |
| 8 | Thrupp N, Sala Frigerio C, Wolfs L, et al. (2020) | Single-Nucleus RNA-Seq Is Not Suitable for Detection of Microglial Activation Genes in Humans | *Cell Reports* 32:108189 · PMID `32997994` · DOI `10.1016/j.celrep.2020.108189` | https://pubmed.ncbi.nlm.nih.gov/32997994/ |
| 9 | BioDiscovery `BIO-002` & `BIO-003` (2026) | Initial MS Research Question (`BIO-002`) and Primary Dataset Assessment of `GSE138614` (`BIO-003` / `BIO-003.1`) | Internal Project Specifications | [gse138614-assessment.md](./gse138614-assessment.md) |
