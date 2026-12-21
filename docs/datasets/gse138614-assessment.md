# BIO-003: Primary Dataset Assessment — GSE138614

**Status:** Assessment Complete (`BIO-003`, audited in `BIO-003.1`; Pending Owner Review)  
**Ticket:** `BIO-003` / `BIO-003.1` — Primary dataset assessment (`GSE138614`)  
**Dependencies:** `BIO-001` (Repository foundations), `BIO-002` (Scientific scope and initial MS research question)  
**Assessment Date:** 2026-11-28  
**Recommendation:** **ACCEPT WITH RESTRICTIONS** *(Exploratory, hypothesis-generating tissue-level bulk RNA-seq dataset for progressive MS white matter; candidate feasible exploratory paired comparison across $N = 7$ paired donors—not adequately powered or suitable for confirmatory inference—subject to pre-analysis technical/batch QC gates)*

> **Epistemic Labeling Convention:** Throughout this document, claims are explicitly labeled as **`[Verified Fact]`** (directly confirmed from official NCBI GEO/SRA/BioSample records or peer-reviewed primary publications), **`[Interpretation]`** (methodological or statistical inference drawn from verified facts), **`[Recommendation]`** (proposed project decision requiring owner review), or **`[Unknown]`** (information absent from or unresolvable in inspected public records).

---

## 1. Executive Summary

**`GSE138614`** (`Elkjær et al., 2019`, *Acta Neuropathologica Communications*; companion data descriptor `Frisch et al., 2020`, *Network and Systems Medicine*) is an open-access **bulk total RNA-seq** (rRNA-depleted, paired-end `2 × 80 bp`, Illumina NextSeq 550) dataset profiling **98 post-mortem human brain white matter (WM) tissue samples** derived from **15 unique human donors**: **10 progressive multiple sclerosis (PMS) donors** (`73` WM samples) and **5 non-neurological control donors** (`25` WM samples), sourced from the UK Multiple Sclerosis Society Tissue Bank (UKMSTB) at Imperial College London **`[Verified Fact]`**.

Every sample is explicitly linked to a unique donor identifier (`MS1`–`MS10`, `C1`–`C5`) and a histopathologically assigned WM tissue category (`WM`, `NAWM`, `AL`, `CA`, `IL`, `RL`) based on MOG, HLA-DR, and H&E staining (`Reynolds et al., 2011`), with zero grey matter (GM) mixing **`[Verified Fact]`**. Both raw FASTQ files (`SRP224883`, 98 public runs) and raw gene-count matrices (author `GSE138614_countMatrix.txt.gz` and NCBI-generated `GRCh38.p13` counts) are publicly downloadable without special access approval **`[Verified Fact]`**.

However, rigorous audit of the primary records reveals **seven substantive scientific and statistical restrictions** **`[Verified Fact]`** **`[Interpretation]`**:

1. **Severe donor vs. sample gap and extreme donor concentration:** The 98 samples represent only **15 independent human donors** (`5` controls, `10` PMS). Stage-specific donor counts are small (`7` NAWM, `7` AL, `6` CA, `4` IL, `4` RL), and individual donors dominate specific classes (e.g., `MS9` contributes **50.0%** [7/14] and `MS2`+`MS9` contribute **85.7%** [12/14] of all inactive lesion samples; `MS4`+`MS8` contribute **58.8%** [10/17] of all chronic active lesion samples).
2. **Pseudoreplication in the original published DE tables:** Inspection of the authors' R analysis script (`Additional file 2`) confirms that `patient_ID` was omitted from the `edgeR` design matrix (`~working_PCA+working_AGE+working_SEX+working_labeling`), treating multiple samples per donor as independent observations. The pre-computed `GSE138614_WM_vs_*.txt.gz` tables on GEO **cannot** be reused as donor-valid differential expression results.
3. **Control-group limitations and unresolvable confounding:** Only **5 control donors** are present (below `BIO-002`'s ~6-donor inter-donor screening heuristic); 4/5 controls died of cancer (vs. pneumonia/sepsis or end-stage MS in 10/10 MS donors), and the 2 female controls (`C4`/`PDC39`, `C5`/`PDC40`) have missing PMI—creating 100% collinearity between female control sex, `PDC` tissue-bank prefix, and missing PMI.
4. **Observed sample-index clustering and absent batch metadata (unverified batch hypothesis):** All `CA` (`Sample_2`–`40`), 20/21 `NAWM` (`Sample_11`–`52`), and all `WM` (`Sample_1`–`63`) samples fall in the first 63 sample indices (median SRA depth 54.46M read pairs), whereas all `AL` (`Sample_64`–`91`), all `IL` (`Sample_69`–`98`), and 4/5 `RL` (`Sample_81`–`97`) samples fall in indices 64–98 (median 76.58M read pairs). No flow-cell, extraction-batch, library-batch, or sample-level RIN metadata are published. While sample-index ordering alone does **not** establish a batch effect, potential processing-wave confounding cannot be ruled out and requires pre-analysis verification (Section 6.4).
5. **Severe sequencing-depth outlier:** `GSM4114316` (`MS4_Sample_21`, `CA`, `SRR10248424`) has only **341,959 read pairs** (182× below the 62.1M median across all 98 runs), across an 882× sequencing-depth range.
6. **Bulk tissue and blended rim/core modality limits:** Bulk total RNA-seq from 10–100 mg blocks mixes cellular abundance shifts with per-cell transcriptional regulation and does **not** separate the inflammatory rim from the hypocellular core in chronic active or inactive lesions.
7. **Clinical scope and metadata gaps:** All MS donors have late-stage progressive MS (8 SPMS, 1 PPMS, 1 unspecified PMS; 0 RRMS), and treatment/DMT history, anatomical WM sub-region, sample-level RIN, brain pH, and block/lesion IDs are completely absent.

**Final Recommendation:** **`ACCEPT WITH RESTRICTIONS`** **`[Recommendation]`**. `GSE138614` is **not** accepted merely because it appeared as a candidate in the master plan; rather, its open raw counts, explicit donor linkage, and WM-only histopathological labeling support a strictly **exploratory, hypothesis-generating** role. Its best-controlled candidate comparison is **`BIO-002` Fallback A — Paired Intra-Donor Focal MS WM Lesion vs. NAWM** ($N = 7$ paired PMS donors), which is a **potentially feasible exploratory comparison** on a small donor-level cohort—**not** an adequately powered or confirmatory design—with donor-aware stage-stratified and MS-vs-control comparisons restricted to secondary exploratory analyses pending pre-analysis batch, outlier, and donor-modeling gates.

---

## 2. Dataset Identification and Verified Authoritative Sources

All primary identifiers and records below were directly retrieved and verified on **2026-11-28** without downloading raw sequencing reads or expression matrices **`[Verified Fact]`**.

| Resource Type | Identifier / Citation | Direct URL | Access Date | Verification Scope |
| :--- | :--- | :--- | :--- | :--- |
| **NCBI GEO Series** | `GSE138614` | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138614 | 2026-11-28 | Full SOFT header (`targ=self&view=full`), all 98 GSM metadata records (`targ=gsm&view=quick`), platform `GPL21697` |
| **NCBI GEO FTP Listing** | `GSE138614/suppl/` | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE138nnn/GSE138614/suppl/ | 2026-11-28 | Supplementary file names, timestamps, and file sizes (listing only; no data downloaded) |
| **NCBI GEO RNA-seq Counts** | `GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz` | https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE138614&format=file&file=GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz | 2026-11-28 | Availability and byte length verified via HTTP `HEAD` only (`200 OK`, 4,444,330 bytes) |
| **NCBI BioProject** | `PRJNA576512` | https://www.ncbi.nlm.nih.gov/bioproject/PRJNA576512 | 2026-11-28 | Cross-referenced from GEO series relation and BioSample XML |
| **NCBI SRA Study** | `SRP224883` (`SRR10248404`–`SRR10248501`) | https://www.ncbi.nlm.nih.gov/sra?term=SRP224883 | 2026-11-28 | All 98 run XML records via NCBI E-utilities (`esearch`/`efetch`): layout, read lengths, spot counts, public status, archive sizes |
| **NCBI BioSample** | `SAMN12995606`–`SAMN12995703` (98 records) | https://www.ncbi.nlm.nih.gov/biosample/SAMN12995652 | 2026-11-28 | Inspected BioSample XML schema confirming identical 5 attributes to GEO GSM characteristics |
| **Original Publication** | Elkjær et al. (2019), *Acta Neuropathol Commun* 7:205 · PMID `31829262` · PMCID `PMC6907342` · DOI `10.1186/s40478-019-0855-7` | https://pubmed.ncbi.nlm.nih.gov/31829262/ | 2026-11-28 | Full-text XML via Europe PMC plus Additional files 1, 2, 4 (`Table S1`), and 5 (`Table S2`) |
| **Companion Data Descriptor** | Frisch et al. (2020), *Netw Syst Med* 3(1):122–129 · PMID `32954379` · PMCID `PMC7500075` · DOI `10.1089/nsm.2020.0006` | https://pubmed.ncbi.nlm.nih.gov/32954379/ | 2026-11-28 | Full-text XML and `Table 1` via Europe PMC (donor crosswalk, 15 flow cells, 2 QC exclusions, resequencing) |
| **Author Code Repository** | `frischt/supplementary_files` | https://github.com/frischt/supplementary_files | 2026-11-28 | GitHub API directory listing confirming `diff_expression_edgeR.R` (11.9 KB) and `edgeRScriptData.RData` (7.2 MB) |
| **Follow-up Reuse Verification** | Elkjær et al. (2024), *Neurol Neuroimmunol Neuroinflamm* · PMID `38564686` · PMCID `PMC11073880` | https://pubmed.ncbi.nlm.nih.gov/38564686/ | 2026-11-28 | Verified reuse of the same 10 PMS + 5 control UKMSTB cohort for multi-omics/snRNA-seq follow-up |

All records explicitly reference `GSE138614` / `PRJNA576512` / `SRP224883` and the exact 10-MS, 5-control, 98-sample UKMSTB cohort generated by the University of Southern Denmark / Odense University Hospital / Imperial College London team **`[Verified Fact]`**.

---

## 3. Dataset Overview

| Attribute | Verified Record / Details | Epistemic Status |
| :--- | :--- | :--- |
| **Dataset Title** | *Next-generation sequencing study in multiple sclerosis white matter brain lesions* | `[Verified Fact]` (GEO `GSE138614`) |
| **GEO Accession & Dates** | `GSE138614` · Submitted: 2019-10-08 · Public: 2020-01-21 · Last updated: 2021-04-19 (date `GSE138614_countMatrix.txt.gz` was added) | `[Verified Fact]` (GEO SOFT & FTP) |
| **Organism** | *Homo sapiens* (`taxid: 9606`) | `[Verified Fact]` (GEO `GSE138614`) |
| **Disease Context** | Progressive Multiple Sclerosis (PMS): 8 documented SPMS, 1 PPMS (`MS576`/`MS8`), 1 progressive MS without specified progressive duration (`MS585`/`MS9`); 0 RRMS donors; compared with 5 non-neurological disease controls | `[Verified Fact]` (Elkjær et al., 2019 `Table S1`) |
| **Study Objective** | Identify lesion-type-specific and shared molecular signatures, pathways, and protein-interaction subnetworks across five WM tissue states (`NAWM`, `AL`, `CA`, `IL`, `RL`) in progressive MS relative to non-neurological control WM | `[Verified Fact]` (Elkjær et al., 2019) |
| **Original Publication** | Elkjær ML et al. (2019), *Acta Neuropathol Commun* 7:205 · PMID `31829262` · DOI `10.1186/s40478-019-0855-7`; companion atlas paper: Frisch T et al. (2020), *Netw Syst Med* 3(1):122–129 · PMID `32954379` · DOI `10.1089/nsm.2020.0006` | `[Verified Fact]` (PubMed / Europe PMC) |
| **Experimental Technology** | High-throughput short-read RNA sequencing on Illumina NextSeq 500/550 (`GPL21697`, High Output v2 150-cycle kit) | `[Verified Fact]` (GEO `GPL21697`; Frisch et al., 2020) |
| **Assay Type & Modality** | **Bulk total RNA-seq** (rRNA-depleted, stranded, paired-end `2 × 80 bp` [80+7+80 indexed]). Not single-cell, not single-nucleus, not spatial, not poly-A-selected mRNA-seq | `[Verified Fact]` (GEO GSM protocols; SRA XML; Elkjær et al., 2019) |
| **Data-Generation Methodology** | Total RNA isolated with Qiagen miRNeasy Mini Kit + DNase I; 1 µg RNA input; rRNA depletion + stranded library prep via Illumina TruSeq Stranded Total RNA Library Prep Kit with Ribo-Zero Human/Mouse/Rat Set (fragmentation/cleanup adapted per sample based on RIN); sequenced across 15 flow cells with resequencing of low-read-count samples; Trimmomatic (`Q20`, `MIN:17`) -> STAR `2.5.3a` (`GRCh38/hg38`, downloaded May 8, 2017) -> `HTSeq-count` (strict mode) | `[Verified Fact]` (GEO GSM; Elkjær et al., 2019; Frisch et al., 2020) |
| **Tissue Source & Ethics** | Snap-frozen human post-mortem brain tissue supplied by the **UK Multiple Sclerosis Society Tissue Bank (UKMSTB)** at Imperial College London (UK Multicentre Research Ethics Committee `MREC/02/2/39`). Two controls (`PDC39`, `PDC40`) carry Parkinson's UK Tissue Bank (`PDC`) ID prefixes | `[Verified Fact]` (Elkjær et al., 2019 & `Table S1`; Frisch et al., 2020) |
| **Anatomical Regions** | Cerebral/brain **white matter (WM)** only; grey matter (GM) is not profiled. Specific brain lobes, hemispheres, or WM tracts (e.g., periventricular, frontal, corpus callosum, cerebellar, brainstem) are **not reported** | `[Verified Fact]` / `[Unknown]` (sub-region unavailable) |
| **Sample Acquisition Method** | Manual cryostat microdissection of histologically defined regions of interest under a magnifying glass (`10–100 mg` tissue per sample depending on lesion size and thickness) | `[Verified Fact]` (Elkjær et al., 2019) |
| **Post-Mortem Status** | **Yes** — 100% post-mortem autopsy tissue; reported death-to-tissue preservation interval (PMI) `8–30 h` among documented donors (`2` of `5` control donors have missing PMI) | `[Verified Fact]` (Elkjær et al., 2019 & `Table S1`) |
| **What the Measured Signal Represents** | Aggregate bulk steady-state total RNA (protein-coding mRNA, lncRNA, pseudogenes, antisense/non-coding transcripts; ~25% of Ensembl IDs unmapped to HGNC symbols per Frisch et al., 2020) pooled across all resident and infiltrating cell populations inside a 10–100 mg WM block, **without separating lesion rim from lesion core** in `CA`/`IL` plaques | `[Verified Fact]` + `[Interpretation]` |

---

## 4. Biological Sample Structure

### 4.1 Hierarchical Unit Accounting (Donors Are NOT Samples)

Following `BIO-002` Section 4.1, biological and technical units are reported strictly separately **`[Verified Fact]`**:

| Hierarchical Unit | Verified Count | Notes & Evidence |
| :--- | :---: | :--- |
| **Unique human donors ($N_{\text{donors}}$)** | **15** (`10` PMS, `5` Controls) | Independent unit of biological replication (`MS1`–`MS10`, `C1`–`C5` in GEO; `Table S1` & Frisch `Table 1`) |
| **Profiled RNA-seq samples ($N_{\text{samples}}$)** | **98** (`73` MS, `25` Control) | `GSM4114296`–`GSM4114393`; 1:1 mapping to 98 SRA runs (`SRR10248404`–`SRR10248501`) and 98 BioSamples |
| **Initial snap-frozen tissue blocks ($N_{\text{blocks}}$)** | **100** (`75` MS, `25` Control) -> **98** retained | Frisch et al. (2020) report 75 MS + 25 control blocks sequenced, with **2 MS samples excluded during QC** (`73 + 25 = 98`). GEO provides no block IDs |
| **Distinct anatomical lesions ($N_{\text{lesions}}$)** | **Unknown** (at most 52 focal lesion samples) | No unique `lesion_id` or `block_id` is published in GEO; it cannot be verified from GEO metadata alone whether multiple same-type samples from one donor derive from separate plaques or separate areas of one block `[Unknown]` |
| **Cells / nuclei ($N_{\text{cells/nuclei}}$)** | **N/A** | Bulk tissue RNA-seq modality |
| **Technical replicate libraries** | **0 separate GEO/SRA replicates** | Strictly 1 SRX and 1 SRR per GSM. Frisch et al. (2020) state some low-read-count libraries were resequenced across flow cells (presumably merged into the single deposited FASTQ/SRR per sample; unflagged in metadata) |

### 4.2 Complete Donor-by-Tissue Inventory and Crosswalk

By cross-referencing all 98 GEO `GSM` characteristics (`individual`, `lesion type`) with Elkjær et al. (2019) `Additional file 4: Table S1` and Frisch et al. (2020) `Table 1`, the donor-to-sample structure is reconstructed below **`[Verified Fact]`** (with the single `C2`/`C3` bank-ID ambiguity explicitly flagged):

| GEO Donor ID | UKMSTB Bank ID | Diagnosis / Subtype | Sex | Age (y) | PMI (h) | Disease Dur. (y) | Prog. Phase (y) | Cause of Death | WM | NAWM | AL | CA | IL | RL | Total Samples |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C1` | `C25` | Control | M | 35 | 22 | — | — | Carcinoma of the tongue | 5 | 0 | 0 | 0 | 0 | 0 | **5** |
| `C2` | `C36`* | Control | M | 68 | 30* | — | — | Cor pulmonale, heart failure* | 5 | 0 | 0 | 0 | 0 | 0 | **5** |
| `C3` | `C48`* | Control | M | 68 | 10* | — | — | Metastatic colon cancer* | 5 | 0 | 0 | 0 | 0 | 0 | **5** |
| `C4` | `PDC39` | Control | F | 50 | Missing (`-`) | — | — | Metastatic renal cancer | 5 | 0 | 0 | 0 | 0 | 0 | **5** |
| `C5` | `PDC40` | Control | F | 61 | Missing (`-`) | — | — | Ovarian cancer | 5 | 0 | 0 | 0 | 0 | 0 | **5** |
| `MS1` | `MS408` | SPMS | M | 39 | 21 | 10 | 2 | Pneumonia, sepsis | 0 | 3 | 3 | 0 | 0 | 0 | **6** |
| `MS2` | `MS423` | SPMS | F | 54 | 10 | 30 | 21 | Pneumonia | 0 | 0 | 1 | 0 | 5 | 0 | **6** |
| `MS3` | `MS506` | SPMS | F | 61/62 | 21 | 50 | 19 | Pneumonia | 0 | 5 | 0 | 3 | 0 | 1 | **9** |
| `MS4` | `MS513` | SPMS | M | 51 | 17 | 18 | 14 | MS, respiratory failure | 0 | 2 | 2 | 5 | 1 | 0 | **10** |
| `MS5` | `MS528` | SPMS | F | 45 | 17 | 25 | 3–11 | MS | 0 | 4 | 2 | 0 | 0 | 0 | **6** |
| `MS6` | `MS530` | SPMS | M | 42 | 15 | 21 | 15 | MS | 0 | 2 | 4 | 2 | 1 | 2 | **11** |
| `MS7` | `MS549` | SPMS | M | 50 | 8 | 29 | 20 | End stage of MS | 0 | 0 | 2 | 1 | 0 | 1 | **4** |
| `MS8` | `MS576` | **PPMS** | M | 75 | 25 | 31 | Primary prog. | Pneumonia | 0 | 4 | 0 | 5 | 0 | 0 | **9** |
| `MS9` | `MS585` | PMS (unspec.) | F | 53 | 27 | 27 | Missing (`-`) | Bronchopneumonia | 0 | 1 | 0 | 0 | 7 | 0 | **8** |
| `MS10` | `MS403` | SPMS | F | 54 | 11 | 26 | 15 | End stage of MS | 0 | 0 | 2 | 1 | 0 | 1 | **4** |
| **Total Samples** | — | — | — | — | — | — | — | — | **25** | **21** | **16** | **17** | **14** | **5** | **98** |
| **Unique Donors** | — | — | — | — | — | — | — | — | **5** | **7** | **7** | **6** | **4** | **4** | **15** |

*\*Crosswalk note `[Verified Fact]` / `[Unknown]`*: `MS1`–`MS10` map 1:1 unambiguously to `MS408`–`MS403` via the combination of lesion counts (`Table S1`) and sex/age (`Frisch et al., 2020 Table 1`), which also resolves `MS7` (`M, 50 -> MS549`) vs. `MS10` (`F, 54 -> MS403`). Among controls, `C1` (`M, 35 -> C25`), `C4` (`F, 50 -> PDC39`), and `C5` (`F, 61 -> PDC40`) map uniquely; however, **`C2` and `C3` are both Male, age 68, with 5 WM samples each**, so pairing `C2 -> C36` (PMI 30h) and `C3 -> C48` (PMI 10h) relies solely on matching row order between the two tables and remains unconfirmed without an author crosswalk key.

### 4.3 Source Discrepancy Audit (Sample Counts Across Publications vs. GEO)

An important documentation inconsistency exists across the project's primary sources **`[Verified Fact]`**:

| Source | WM | NAWM | AL | CA | IL | RL | Total | Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **GEO `GSE138614` (98 GSMs)** | 25 | 21 | 16 | 17 | 14 | 5 | **98** | Authoritative deposited sample records |
| **Elkjær et al. (2019) `Table S1` & `Table S2`** | 25 | 21 | 16 | 17 | 14 | 5 | **98** | 100% consistent with GEO GSM records |
| **Frisch et al. (2020) `Table 1`** | 25 | 21 | 16 | 17 | 14 | 5 | **98** | 100% consistent with GEO GSM records |
| **Elkjær et al. (2019) Main Text (Methods)** | 25 | *19* | *18* | 17 | *13* | *6* | 98 | Discrepant with its own `Table S1`/`Table S2` and GEO (`NAWM` -2, `AL` +2, `IL` -1, `RL` +1) |
| **Frisch et al. (2020) Main Text (Methods)** | 25 | *20* | *17* | 17 | 14 | *6* | *99* | Discrepant arithmetic (prose lists 74 MS + 25 WM = 99 after stating 75 blocks and 2 exclusions -> 73 MS) |

`[Interpretation]`: Because GEO GSM metadata, Elkjær et al. `Table S1`, Elkjær et al. `Table S2` (which reports exact DEG outputs matching GEO's supplementary files), and Frisch et al. `Table 1` are 100% mutually concordant, the GEO classification (`25 WM, 21 NAWM, 16 AL, 17 CA, 14 IL, 5 RL`) represents the final analyzed labeling, while the prose discrepancies likely reflect pre-reclassification or pre-QC manuscript drafts. Any downstream pipeline (`BIO-007`) must verify that column headers in `GSE138614_countMatrix.txt.gz` align 1:1 with the 98 GEO GSM labels.

### 4.4 Within-Donor Pairing and Overlap Structure

Multiple samples come from every single donor (4–11 samples/MS donor; 5 samples/control donor), so **samples are NOT independent biological subjects** **`[Verified Fact]`**. Within the 10 MS donors, exact within-donor pairing is incomplete and unbalanced **`[Verified Fact]`**:

- **Any focal WM lesion (`AL`/`CA`/`IL`/`RL`) + `NAWM`:** **7 paired MS donors** (`MS1, MS3, MS4, MS5, MS6, MS8, MS9`; contributing 38 focal lesion samples + 21 NAWM samples). Three MS donors (`MS2, MS7, MS10`; 14 focal lesion samples) have **0 NAWM samples**.
- **Stage-specific lesion + `NAWM` paired donors:**
  - `AL` + `NAWM`: **4 donors** (`MS1, MS4, MS5, MS6`)
  - `CA` + `NAWM`: **4 donors** (`MS3, MS4, MS6, MS8`)
  - `IL` + `NAWM`: **3 donors** (`MS4, MS6, MS9`)
  - `RL` + `NAWM`: **2 donors** (`MS3, MS6`)
- **Pairwise focal lesion overlap within MS donors:**
  - `AL` vs. `CA`: **4 shared donors** (`MS4, MS6, MS7, MS10`)
  - `CA` vs. `RL`: **4 shared donors** (`MS3, MS6, MS7, MS10`)
  - `AL` vs. `IL`: **3 shared donors** (`MS2, MS4, MS6`)
  - `AL` vs. `RL`: **3 shared donors** (`MS6, MS7, MS10`)
  - **`CA` vs. `IL`**: **2 shared donors** (`MS4, MS6`)
  - `IL` vs. `RL`: **1 shared donor** (`MS6`)

### 4.5 Minimal Source-Linked Reproducibility Inventory

To enable independent reproduction of every sample-to-donor count, tissue/lesion count, paired-donor membership, sample-index split, SRA sequencing-depth summary, and accession mapping without re-querying GEO/SRA or downloading expression data, a compact 98-row metadata-only inventory is provided alongside this document: [gse138614-sample-inventory.csv](./gse138614-sample-inventory.csv) **`[Verified Fact]`**.

- **Directly sourced columns** (retrieved 2026-11-28 from NCBI GEO `GSE138614` GSM SOFT metadata and NCBI SRA `SRP224883` XML): `gsm_accession`, `sample_title`, `geo_donor_id`, `diagnosis_geo`, `lesion_type_geo`, `biosample_accession`, `sra_experiment`, `sra_run`, `sra_total_spots`.
- **Derived / joined columns** (deterministically computed from sourced fields or joined from Elkjær et al., 2019 `Table S1` + Frisch et al., 2020 `Table 1`): `sample_index` (parsed from `sample_title`), `lesion_code` (`WM`/`NAWM`/`AL`/`CA`/`IL`/`RL`), `donor_paired_focal_and_nawm` (`true` for the 7 paired PMS donors `MS1, MS3, MS4, MS5, MS6, MS8, MS9`), `ukmstb_bank_id`, `bank_id_mapping_basis`, and `qc_flag` (`low_depth_outlier_341959_spots` on `GSM4114316`).
- **Explicit inference flag (`bank_id_mapping_basis`):** Distinguishes `unambiguous_table_join` (`MS1`–`MS10`, `C1`, `C4`, `C5`) from `order_inferred_ambiguous_with_C48` / `order_inferred_ambiguous_with_C36` (`C2`/`C3`).
- **Excluded blocks note:** The 2 MS tissue blocks reported as excluded during upstream QC by Frisch et al. (2020) (reducing 100 initial blocks to 98 deposited samples) have no deposited GEO/SRA accessions and therefore do not appear as rows in the 98-sample inventory. No sensitive clinical free text and no expression values are included.

---

## 5. Lesion Classification and Biological Context

- **Lesion categories available:** Five MS white matter states — `Normal appearing white matter (NAWM)`, `Active (AL)`, `Chronic active (CA)`, `Inactive (IL)`, and `Remyelinating (RL)` — plus non-neurological control `White matter (WM)` **`[Verified Fact]`**.
- **Histopathological basis and documentation:** Yes. 10-µm cryosections from snap-frozen blocks were fixed in 4% PFA and stained by immunohistochemistry for **myelin oligodendrocyte glycoprotein (MOG)** (myelin integrity), **HLA-DR** (MHC class II inflammatory/myeloid activity), and **H&E** (general morphology), with lesion definitions following **Reynolds et al. (2011)** (*Acta Neuropathol* 122:155–170; PMID `21626034`) **`[Verified Fact]`**.
- **Alignment with `BIO-002` Kuhlmann et al. (2017) taxonomy:** `[Interpretation]` Reynolds et al. (2011) is a peer-reviewed neuropathological staging scheme widely used by the UKMSTB that maps broadly to Kuhlmann et al. (2017) (`CA` <-> mixed active/inactive, `AL` <-> active, `IL` <-> inactive, `RL` <-> shadow/remyelinating plaque). However, **fine Kuhlmann sub-classifications** (actively demyelinating vs. post-demyelinating active plaques via intracellular myelin degradation products such as LFB/MOG/PLP+ macrophages, and quantitative rim-width or partial vs. complete remyelination scoring) are **not provided** in the dataset metadata.
- **Rim vs. core blending (major biological caveat):** Elkjær et al. (2019, Conclusion) explicitly acknowledge *"the lack of separation of rim and core in the chronic active and inactive lesions"* **`[Verified Fact]`**. Because chronic active lesions consist of a hypocellular, gliotic demyelinated core surrounded by a narrow rim of iron-laden/HLA-DR+ activated microglia and reactive astrocytes, bulk microdissection of whole `CA` blocks blends spatially distinct microenvironments in unmeasured proportions **`[Interpretation]`**.
- **NAWM, Control WM, and GM separation:** `NAWM` is explicitly labeled (`21 samples / 7 MS donors`), non-neurological Control `WM` is explicitly represented (`25 samples / 5 donors`), and **no grey matter (GM) or cortical lesion samples are included**, satisfying `BIO-002`'s strict WM/GM separation rule **`[Verified Fact]`**.
- **Anatomical region comparability:** `[Unknown]` Neither GEO nor either publication specifies the brain region/lobe or WM tract (e.g., periventricular, deep frontal/parietal, subcortical, corpus callosum, cerebellar, or brainstem WM) for any of the 98 blocks. Regional variation in baseline oligodendrocyte/astrocyte/vascular transcripts across WM tracts cannot be verified or controlled.
- **Supported biological comparisons from actual metadata:**
  1. **Pooled focal MS WM lesions vs. intra-donor `NAWM`** (7 paired PMS donors; strongest control of constant donor-level confounders, though pooling lesion stages averages inflammatory, smoldering, gliotic, and repair biology).
  2. **Exploratory stage-stratified contrasts** (`AL` [7 donors], `CA` [6 donors], `NAWM` [7 donors], `IL` [4 donors], `RL` [4 donors]) — strictly exploratory due to small donor counts, extreme donor imbalance in `IL`, rim/core blending in `CA`, and unresolved sample-order/batch questions.
  3. **Exploratory MS WM / lesion vs. non-neurological Control `WM`** (5 control donors; severely exposed to cause-of-death and missing-PMI confounding).

---

## 6. Metadata Quality and Potential Confounders

### 6.1 Metadata Availability Audit

| Variable | Available? | Source | Completeness | Limitations |
| :--- | :---: | :--- | :--- | :--- |
| **Donor identifier (`donor_id`)** | **Yes** | GEO GSM (`individual`), Elkjær 2019 `Table S1`, Frisch 2020 `Table 1` | 98/98 samples (100%) | GEO uses `MS1`–`MS10`, `C1`–`C5`; linking to UKMSTB IDs requires joining both papers, and `C2`/`C3` (`C36`/`C48`) match only by table row order |
| **Disease diagnosis** | **Yes** | GEO GSM (`diagnosis`), `Table S1` | 98/98 samples (100%) | Binary (`Multiple sclerosis` vs. `Control`); no other neurological disease (OND) controls |
| **Disease subtype** | **Partial** | Elkjær 2019 `Table S1` (not in GEO) | 9/10 MS donors (`8 SPMS`, `1 PPMS`, `1` missing progressive duration `MS585`/`MS9`) | 0 RRMS donors; `MS8` (`MS576`) is the sole PPMS donor (contributes 5/17 `CA` and 4/21 `NAWM` samples) |
| **Age at death** | **Yes** | Elkjær 2019 `Table S1` & Frisch 2020 `Table 1` (not in GEO) | 15/15 donors (100%) | `MS3` (`MS506`) reported ambiguously as `61/62`; absent from GEO SOFT/BioSample |
| **Biological sex** | **Yes** | Elkjær 2019 `Table S1` & Frisch 2020 `Table 1` (not in GEO) | 15/15 donors (100%) | Absent from GEO SOFT/BioSample; strong sample-level sex skew across stages (`IL` 86% female samples vs. `CA` 76% male samples) |
| **Treatment / DMT history** | **No** | — | 0/15 donors (0%) | Completely absent across GEO, BioSample, and both publications; uncorrectable in inter-donor models |
| **Anatomical location (WM sub-region)** | **No** *(compartment only)* | GEO (`tissue: Brain`), Methods ("white matter") | 0/98 sub-region (WM compartment 100%) | Confirmed WM-only (no GM), but lobe/hemisphere/tract coordinates are entirely absent |
| **Tissue state** | **Yes** | GEO GSM (`lesion type`) | 98/98 samples (100%) | Prose counts in Elkjær 2019 & Frisch 2020 Methods disagree slightly with GEO/`Table S1`/`Table S2`/`Table 1` |
| **Lesion classification** | **Yes** | GEO GSM (`lesion type`), Elkjær 2019 Methods | 98/98 samples (100%) | Reynolds et al. (2011) criteria; no rim/core separation in `CA`/`IL`; no Kuhlmann active sub-staging or quantitative cellularity |
| **Post-mortem interval (PMI)** | **Partial** | Elkjær 2019 `Table S1` (not in GEO) | 13/15 donors (`10/10` MS, **`3/5` controls**) | Missing (`-`) for both female controls (`C4`/`PDC39`, `C5`/`PDC40`); `C2`/`C3` (`30h` vs `10h`) ambiguous by bank ID; absent from GEO |
| **RNA quality metrics (RIN)** | **Cohort summary only** | Elkjær 2019 Methods (`RIN 6 ± 1.7`) | 0/98 sample-level (0%) | No per-sample RIN published despite wide variance (`SD 1.7` implies degraded samples ~RIN 3–4) and RIN-dependent library fragmentation modification |
| **Batch (flow cell / extraction / library)** | **No** | Frisch 2020 prose mentions 15 flow cells & resequencing | 0/98 samples (0%) | No flow-cell ID, lane, library-prep batch, dissection wave, or resequencing flag in GEO/SRA metadata; strong sample-index clumping by lesion type (`1..63` vs `64..98`) |
| **Processing protocol** | **Yes** | GEO GSM (`extract_protocol_ch1`, `data_processing`), Methods | 98/98 uniform summary | Individual per-sample RIN-adapted fragmentation times/cleanup parameters are not recorded |
| **Sequencing / library metadata** | **Partial** | GEO (`GPL21697`), SRA `SRP224883` XML | 98/98 SRA runs (100% for spots, bases, layout, instrument) | Paired-end `2 × 80 bp`, NextSeq 550 verified; extreme depth spread (`341,959` to `301,536,166` spots; 882×) |
| **Technical replicate info** | **No** | Frisch 2020 prose mentions resequencing low-depth libraries | 0/98 flags (0%) | Cannot identify which samples were resequenced/merged across flow cells without inspecting raw FASTQ headers |
| **Other clinical variables** | **Partial** | Elkjær 2019 `Table S1` (not in GEO) | Cause of death: 15/15; Disease duration: 10/10 MS; Prog. duration: 9/10 MS | Brain pH, agonal score, comorbidities, lesion burden, tissue block ID, and dissected mass (`10–100 mg`) are all absent |

### 6.2 Quantitative Covariate Balance Across Tissue Categories

Computed directly from GEO `GSE138614` + Elkjær et al. (2019) `Table S1` + Frisch et al. (2020) `Table 1` **`[Verified Fact]`**:

| Category | $N_{\text{donors}}$ | $N_{\text{samples}}$ | Male Donors (%) | Male Samples (%) | Donor Mean Age (Range) | Sample-Wt. Mean Age | PMI Avail. & Mean (Range) | Largest Single-Donor Share |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **Control `WM`** | 5 | 25 | 3/5 (60%) | 15/25 (60%) | 56.4 (35–68) | 56.4 | 3/5 · 20.7 h (10–30 h) | Balanced (5/25 = 20.0% each) |
| **`NAWM`** | 7 | 21 | 4/7 (57%) | 11/21 (52%) | 52.4 (39–75) | 54.5 | 7/7 · 20.4 h (15–27 h) | `MS3` (5/21 = 23.8%) |
| **`AL`** | 7 | 16 | 4/7 (57%) | 11/16 (69%) | 47.9 (39–54) | 46.2 | 7/7 · 14.1 h (8–21 h) | `MS6` (4/16 = 25.0%) |
| **`CA`** | 6 | 17 | 4/6 (67%) | 13/17 (76%) | 55.6 (42–75) | 59.0 | 6/6 · 16.2 h (8–25 h) | `MS4` & `MS8` (5/17 = 29.4% each; **58.8% combined**) |
| **`IL`** | 4 | 14 | 2/4 (50%) | **2/14 (14%)** | 50.0 (42–54) | 52.4 | 4/4 · 17.2 h (10–27 h) | **`MS9` (7/14 = 50.0%; `MS2`+`MS9` = 85.7%)** |
| **`RL`** | 4 | 5 | 2/4 (50%) | 3/5 (60%) | 51.9 (42–62) | 49.9 | 4/4 · 13.8 h (8–21 h) | `MS6` (2/5 = 40.0%) |

### 6.3 Confounding Analysis: Statistically Addressable vs. Unresolvable

**Confounding potentially addressable (or testable) statistically `[Interpretation]`:**
- **Within-donor sample correlation / pseudoreplication:** Fully addressable via donor-level aggregation (pseudobulk/mean per donor × tissue state) or donor-aware mixed-effects / within-donor fixed-effects models.
- **Measured age and sex imbalance (in MS-internal contrasts):** Partially adjustable as donor-level covariates (or eliminated for constant main effects in within-donor paired contrasts), though effective degrees of freedom are severely constrained when $N_{\text{donors}} \le 7$.
- **Library size / sequencing depth differences (including `GSM4114316`):** Addressable via pre-specified unsupervised depth QC filtering (likely excluding `GSM4114316` at 341,959 spots) and library-size normalization.
- **Latent batch / RNA degradation surrogates:** Partially diagnosable via unsupervised PCA, RLE, surrogate variable analysis (SVA), RNA-degradation surrogates (e.g., 3'-bias / transcript-integrity metrics from raw alignments if FASTQs are inspected), and FASTQ header flow-cell extraction in `BIO-007`/`BIO-008`.

**Confounding structurally unresolvable with the available study design `[Interpretation]`:**
1. **Cause of death / terminal cancer vs. pneumonia/end-stage MS (`MS vs. Control`):** 4/5 controls died of cancer (including metastatic colon and renal cancer) and 1/5 of heart failure, whereas 10/10 MS donors died of pneumonia/sepsis (5/10) or end-stage MS/respiratory failure (5/10). Systemic malignancy/cachexia/chemotherapy vs. terminal sepsis/neurological failure is completely confounded with disease diagnosis and **cannot** be separated statistically.
2. **Control PMI missingness × Female sex × Tissue-bank prefix (`MS vs. Control`):** Both female controls (`C4`/`PDC39`, `C5`/`PDC40`) lack PMI and carry `PDC` prefixes. Including PMI as a covariate in `MS vs. Control` models drops 100% of female controls and reduces control $N$ from 5 to 3 (all male).
3. **Unmeasured RIN-adaptive library fragmentation, anatomical WM sub-region, rim/core ratio, and lifetime DMT exposure:** Completely unrecorded per sample; intra-donor pairing absorbs shared donor-level systemic DMT exposure and constant donor genetics/age/sex/overall PMI, but **cannot** control block-level RIN, local anatomical tract, dissection composition, or any unmeasured sample-level processing variation (`BIO-002` Section 4.1).

*(Note: Potential technical processing-wave or batch confounding associated with sample-index ordering and sequencing depth is **not** classified as established unresolvable confounding; it is evaluated separately in Section 6.4 below.)*

### 6.4 Batch-Effect Evidence Classification

To avoid either overstating a technical batch effect from metadata patterns alone or prematurely dismissing potential batch confounding because batch identifiers are absent, the evidence is explicitly partitioned into four categories:

- **Observed evidence `[Verified Fact]`:**
  1. Across the 98 GEO GSM titles (`_Sample_1` through `_Sample_98`; full mapping in [gse138614-sample-inventory.csv](./gse138614-sample-inventory.csv)), tissue/lesion categories partition sharply across index ranges: `CA` (`Sample_2`–`40`, 17/17 in `1..63`), `NAWM` (`Sample_11`–`52`, 20/21 in `1..63`; only `MS5_Sample_94` in `64..98`), and Control `WM` (`Sample_1`–`63`, 25/25 in `1..63`) versus `AL` (`Sample_64`–`91`, 16/16 in `64..98`), `IL` (`Sample_69`–`98`, 14/14 in `64..98`), and `RL` (`Sample_7`, `81`, `82`, `95`, `97`; 4/5 in `64..98`).
  2. Across SRA `SRP224883` run metadata, median read-pair depth is **54,458,616** spots (`n = 63`, range `341,959`–`236,536,202`) for `Sample_1..63` versus **76,579,937** spots (`n = 35`, range `29,789,116`–`301,536,166`) for `Sample_64..98` (overall 98-run median: **62,119,469** spots).
  3. Frisch et al. (2020) report that sequencing and selective resequencing of low-read-count libraries spanned **15 flow cells** with randomized sample distribution across flow cells; however, no per-sample flow-cell ID, lane, extraction-wave, library-preparation batch, or resequencing flag is published in GEO, BioSample, SRA XML, or either publication.
- **Hypothesis `[Interpretation]`:**
  - The lesion-category clustering across `Sample_1..63` vs. `Sample_64..98`, together with the shift in median SRA read depth and selective resequencing across 15 flow cells, **may** indicate upstream processing waves (such as staged cryostat microdissection, RNA extraction batches, TruSeq library-preparation batches, or differential resequencing allocation) that could confound contrasts crossing that index boundary (e.g., `AL` or `IL` vs. `CA`, `NAWM`, or `WM`).
  - **Explicit guardrail:** A technical batch effect is **not established** by sample-index ordering or sequencing-depth differences alone; sequential numbering could alternatively reflect benign sample-sheet cataloging or submission ordering prior to randomized flow-cell sequencing. Conversely, batch confounding **cannot be dismissed** merely because batch identifiers are absent from public metadata.
- **Unknown `[Unknown]`:**
  - Whether `Sample_1..63` vs. `Sample_64..98` corresponds to actual technical processing batches (dissection, extraction, library prep, flow-cell waves, or resequencing) or solely administrative numbering, and—if technical batch variance is present—whether it is statistically separable from biological lesion differences.
- **Required follow-up (before inferential analysis):**
  1. Audit all legitimate public metadata and supplementary records (`Elkjær et al., 2019`, `Frisch et al., 2020`, `github.com/frischt/supplementary_files` script/metadata documentation, and author contact if needed) for any documented batch or `pcaVector` provenance, without downloading expression datasets during `BIO-003`.
  2. During `BIO-007`/`BIO-008`, inspect SRA FASTQ read-header metadata (instrument, run, flow-cell, and lane identifiers—accessible via targeted header inspection without downloading full sequencing archives) to determine flow-cell assignment and identify resequenced/merged runs.
  3. During `BIO-008`, execute unsupervised count-level QC diagnostics (PCA, relative log expression [RLE], library complexity, and variance partitioning against `sample_index`, sequencing depth, `donor_id`, and `lesion_code`) before finalizing which contrasts are scientifically defensible.

---

## 7. Data Availability and Access

All data artifacts below were verified via NCBI GEO/FTP listings, SRA E-utilities XML, and HTTP `HEAD` checks without downloading any raw or processed dataset files **`[Verified Fact]`**:

| Data Layer | File / Accession | Format & Size | Access & Permissions | Suitability Note |
| :--- | :--- | :--- | :--- | :--- |
| **Raw sequencing reads** | SRA `SRP224883` (`SRR10248404`–`SRR10248501`, 98 paired-end runs) | SRA / Paired-end FASTQ (`2 × 80 bp`); **405.23 GB** total SRA archive | **Public, open access** (`is_public="true"` for 98/98 runs; no dbGaP or special approval) | Heavy to download in full; useful selectively if FASTQ header flow-cell extraction or raw QC/re-quantification is later required |
| **Author raw gene count matrix** | `GSE138614_countMatrix.txt.gz` (GEO FTP, added 2021-04-19) | Gzipped tab-delimited text; **5.0 MB** | **Public, open access** (direct HTTPS/FTP download, no login) | Primary candidate input for future `BIO-006`–`BIO-010`: raw integer read counts (STAR `2.5.3a` + `HTSeq-count` strict on `GRCh38/hg38`, Ensembl IDs × 98 samples) |
| **NCBI-generated raw counts** | `GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz` (GEO RNA-seq counts) | Gzipped TSV; **4.44 MB** (`4,444,330` bytes verified via HTTP `HEAD`) | **Public, open access** | Standardized NCBI `GRCh38.p13` RefSeq/GeneID count matrix; high-value independent cross-check against the author count matrix |
| **Pre-computed author DE tables** | `GSE138614_WM_vs_{AL,CA,IL,NAWM,RL}.txt.gz` (5 files, 2019-10-08) | Gzipped tab-delimited `edgeR` outputs; **786 KB – 951 KB** each | **Public, open access** | **Do NOT use as primary BioDiscovery DE outputs**: generated without `patient_ID` in the `edgeR` GLM (`Additional file 2`), inflating Type I error via pseudoreplication |
| **Series matrix** | `GSE138614_series_matrix.txt.gz` | Gzipped SOFT matrix; **4.8 KB** | **Public, open access** | Metadata header only (standard for GEO RNA-seq; no expression matrix inside) |
| **Sample annotation / clinical metadata** | Split across GEO SOFT (`individual`, `lesion type`) + Elkjær 2019 `Table S1` (`.docx`) + Frisch 2020 `Table 1` | Fragmented across GEO + 2 publications | **Public, open access** | No single machine-readable clinical metadata table exists on GEO; requires curated, version-controlled assembly in `BIO-006`/`BIO-007` |
| **Author R objects / scripts** | `github.com/frischt/supplementary_files` (`diff_expression_edgeR.R`, `edgeRScriptData.RData`) & `msatlas.dk` | R script (`12 KB`) + `.RData` (`7.2 MB`) | Public GitHub / web portal | Useful strictly for provenance auditing of what `pcaVector` was in the published model; do not rely on opaque binary `.RData` as primary pipeline input |

---

## 8. Suitability for the BioDiscovery Research Question

Evaluated strictly against the dataset-agnostic Core Research Question and Conditional Analytical Modules established in `BIO-002` ([initial-ms-research-question.md](../scientific-methodology/initial-ms-research-question.md)):

> *In human post-mortem multiple sclerosis (MS) white matter, which gene-expression changes and biological pathways are associated with MS tissue pathology compared with appropriate reference tissue, after respecting donor-level biological replication and documented methodological limitations?*

### A. Core Research Question
- **Assessment:** **Conditionally Suitable (Restricted / Exploratory)** **`[Interpretation]`**.
- **Rationale:** `GSE138614` profiles genuine human post-mortem MS white matter (zero GM mixing) with explicit donor IDs (`MS1`–`MS10`, `C1`–`C5`), histopathological tissue labels (`NAWM`, `AL`, `CA`, `IL`, `RL`, `WM`), and open raw count matrices. It can support a scientifically meaningful, donor-respecting investigation of tissue-level transcriptional differences in **progressive MS white matter**, provided inferences remain scoped to observational bulk tissue associations and respect donor-level replication.
- **Candidate exploratory comparisons supported by available metadata:**
  1. **Candidate primary exploratory comparison (`BIO-002` Fallback A):** Paired intra-donor **Focal MS WM Lesion (pooled) vs. Intra-Donor `NAWM`** across **$N = 7$ paired PMS donors** (38 focal lesion + 21 NAWM samples). This represents a **potentially feasible exploratory comparison** on a small donor-level cohort—not an automatically adequately powered or confirmatory contrast (see Section 8E).
  2. **Secondary exploratory contrasts:** Donor-aware **`AL` vs. `NAWM`** / **`CA` vs. `NAWM`** (descriptive within-donor $N = 4$ each; mixed-effects using all donors $N = 7$ vs $7$ and $6$ vs $7$), **`AL` vs. `CA`** ($N = 7$ vs $6$; 4 shared donors), and **`All MS WM` / `Lesions` vs. Control `WM`** ($N = 10$ vs $5$ donors — strictly exploratory due to control $N = 5$ and unresolvable cause-of-death/PMI confounding), all contingent on the Section 6.4 batch follow-up.

### B. Differential Expression
- **Assessment:** **Suitable ONLY with Donor-Aware Re-Analysis from Raw Counts; Exploratory Framing Required** **`[Interpretation]`**.
- **Evaluation:**
  - *Modality & data type:* Bulk total RNA-seq integer gene counts (`GSE138614_countMatrix.txt.gz` and NCBI `GRCh38.p13` counts) are directly compatible with standard negative-binomial / linear-mixed-effects DE frameworks.
  - *Biological replication:* Only **15 donors total** (`10 MS`, `5 Control`), with multiple correlated samples per donor. Donor-level aggregation (pseudobulk) or hierarchical random-effects / within-donor paired modeling is mandatory. The published `edgeR` DE tables on GEO are invalid for BioDiscovery because `Additional file 2` confirms donor ID was excluded from the GLM (`~working_PCA+working_AGE+working_SEX+working_labeling`), causing severe pseudoreplication **`[Verified Fact]`**.
  - *Confounding & statistical limits:* Low donor $N$ (`4–7` per MS lesion class, `5` controls) yields low power for modest fold changes, heightened winner's curse, and vulnerability to single-donor leverage (especially `MS9` in `IL`, `MS8` [sole PPMS, age 75] in `CA`/`NAWM`, and the 341k-read outlier `GSM4114316`). Sample-index clumping (`Sample 1..63` vs `64..98`) must be audited before trusting any inter-group DE contrast.

### C. Pathway Analysis
- **Assessment:** **Suitable as Exploratory Tissue-Level Functional Enrichment** **`[Interpretation]`**.
- **Evaluation:**
  - *Identifiers & gene universe:* Author counts use **Ensembl IDs** (`GRCh38/hg38`, May 2017) with ~16,700–19,500 expressed genes (`CPM > 2` in $\ge 5$ samples per `Table S2`), while NCBI-generated counts provide standardized `GRCh38.p13` NCBI Gene IDs **`[Verified Fact]`**. Because Ribo-Zero total RNA-seq captures substantial non-coding RNA (~25% of Ensembl IDs lacked HGNC symbols per Frisch et al., 2020), pathway enrichment background universes must be explicitly restricted to expressed, annotated protein-coding/pathway-mapped genes to avoid background-size distortion.
  - *Statistical limits:* Because gene-level DE test statistics come from only 4–10 MS donors and bulk tissue mixtures, pathway enrichment outputs will be **exploratory** and will inevitably reflect both cellular abundance shifts (e.g., loss of myelin/oligodendrocyte transcripts and influx of immune/myeloid/B-cell transcripts) and cell-intrinsic signaling changes.

### D. Lesion-Stage Comparisons
- **Assessment:** **Restricted to Exploratory Comparisons Only; Incomplete Support Across Stages** **`[Interpretation]`**.
- **Exact status by stage/contrast:**
  - **`AL` ($N = 7$ donors, 16 samples) and `CA` ($N = 6$ donors, 17 samples):** Marginally meet `BIO-002`'s ~6-donor screening heuristic for *exploratory* mixed-effects/donor-level comparisons (`AL vs. CA` has 4 overlapping donors), **conditional** on ruling out `Sample_1..63` vs. `Sample_64..98` batch confounding (`CA` is 100% in `1..63`, `AL` is 100% in `64..98`!) and accounting for rim/core blending in `CA` and `MS8` (sole PPMS, age 75) leverage.
  - **`IL` ($N = 4$ donors, 14 samples):** **Unsuitable for confirmatory stage contrasts.** Below screening heuristic, 85.7% of samples come from just 2 female donors (`MS2`, `MS9`), and `CA vs. IL` shares only **2 donors** (`MS4`, `MS6`) while also crossing the `Sample 1..63` vs. `64..98` boundary.
  - **`RL` ($N = 4$ donors, 5 samples):** **Unsuitable for standalone differential expression** (descriptive/exploratory check only). Directly validates `BIO-002`'s pre-specified rejection of `RQ5` (remyelination vs. repair failure) as a primary question.

### E. Paired Comparisons
- **Assessment:** **Potentially Feasible Exploratory Comparison for Pooled Focal Lesion vs. NAWM ($N = 7$ Paired Donors); Statistical Adequacy and Confirmatory Power Not Established; Single-Stage Paired Contrasts Severely Limited ($N = 2$–$4$)** **`[Verified Fact]`** **`[Interpretation]`**.
- **Exact paired inventory `[Verified Fact]`:**
  - *Is pairing explicit in metadata?* **Yes** — every GSM carries explicit `individual` (`MS1`–`MS10`) and `lesion type` tags (reproducible from [gse138614-sample-inventory.csv](./gse138614-sample-inventory.csv)).
  - *How many donors are paired?* **7 of 10 MS donors** (`MS1, MS3, MS4, MS5, MS6, MS8, MS9`) contribute both at least one focal WM lesion and at least one `NAWM` block (38 focal lesion samples + 21 `NAWM` samples). Three MS donors (`MS2, MS7, MS10`) lack `NAWM`.
  - *By specific stage paired with `NAWM`:* `AL+NAWM` = **4 donors**; `CA+NAWM` = **4 donors**; `IL+NAWM` = **3 donors**; `RL+NAWM` = **2 donors** — all below `BIO-002`'s ~5–6 paired-donor screening heuristic.
- **Explicit separation of inferential dimensions for the 7-donor paired comparison `[Interpretation]`:**
  1. **Feasibility:** Structurally feasible with explicit sample-to-donor linkage across 7 paired PMS donors, meeting `BIO-002`'s preliminary screening heuristic (`~5–6` paired donors) solely as a minimum operational feasibility gate.
  2. **Scientific interpretability:** Within-donor pairing controls factors that are constant within an individual (germline genetics, age at death, biological sex, overall donor PMI, and systemic donor-level DMT history). However, interpretability remains strictly bounded because: (i) pooling focal lesions combines heterogeneous lesion stages (`AL`, `CA`, `IL`, `RL`) in unequal proportions across the 7 donors; (ii) bulk total RNA-seq mixes cellular abundance shifts with per-cell regulation and blends `CA`/`IL` rim and core; (iii) pairing does **not** control non-constant block-level factors (anatomical WM tract, block-level RIN/degradation, dissection boundaries, or any potential processing-wave difference across `Sample_1..63` vs. `Sample_64..98`; Section 6.4); and (iv) purely within-donor fixed-effects models cannot estimate main effects of constant donor-level covariates (`BIO-002` Section 4.1).
  3. **Statistical adequacy / power:** **Not established and cannot be assumed.** $N = 7$ paired donors constitutes a **small donor-level dataset**. True statistical power depends on unknown effect sizes, biological variance, within-donor correlation, count dispersion, covariate structure, and multiple-testing burden across ~17,000–19,500 expressed genes. No power calculation has been invented or assumed here, and meeting a preliminary screening heuristic does **not** establish adequate statistical power.
  4. **Confirmatory inference:** **Not suitable for confirmatory inference.** A 7-donor exploratory paired comparison cannot establish definitive biological mechanisms and provides no guarantee that statistically significant, stable, or externally reproducible gene-level findings can be demonstrated. All outputs must be framed strictly as **exploratory, hypothesis-generating observational associations**.

### F. Cell-Lineage Analysis
- **Assessment:** **Bulk RNA-seq Only — Cell-Intrinsic Expression Claims NOT Supported** **`[Verified Fact]`** **`[Interpretation]`**.
- **Modality boundary (`BIO-002` Section 4.3):**
  - *Bulk RNA-seq (this dataset):* Supports **aggregate tissue-level expression** only. Cannot separate oligodendrocyte loss / macrophage-lymphocyte infiltration from per-cell transcriptional regulation.
  - *Reference-based deconvolution (conditional sensitivity check only):* May be explored strictly as a **compositional sensitivity aid** in future phases (note that `PMID: 32862178` attempted bulk deconvolution on `GSE138614`), **never** as proof of cell-intrinsic expression changes—and with explicit caution regarding reference-profile mismatch between Ribo-Zero total bulk RNA-seq and poly-A/snRNA-seq CNS references, plus microglial nuclear dropout in snRNA-seq references (`Thrupp et al., 2020`).
  - *scRNA-seq / snRNA-seq / Spatial transcriptomics:* **Not present** in `GSE138614` (`BIO-002` Conditional Module 4 must remain **inactive**).

### G. Replication and Validation
- **Assessment:** **Suitable as a Discovery / Exploratory Dataset ONLY; NOT Independent of Overlapping UKMSTB Cohorts** **`[Interpretation]`**.
- **Rationale:**
  - *Discovery / Exploratory role:* Yes — well-suited as an exploratory discovery bulk WM cohort once donor-aware modeling and batch QC are applied.
  - *Validation role:* Can only validate an *external*, truly independent cohort whose donors do not overlap with `GSE138614`; it can **never** validate signatures derived from itself (including `msatlas.dk` or Elkjær et al., 2019 outputs).
  - *Mandatory donor-overlap warning:* All 15 donors originate from the **UK Multiple Sclerosis Society Tissue Bank (UKMSTB)** (`MS408, MS423, MS506, MS513, MS528, MS530, MS549, MS576, MS585, MS403, C25, C36, C48, PDC39, PDC40`). Literature verification confirms that **Elkjær et al. (2024)** (`PMID: 38564686`, `PMC11073880`) directly reuses tissue from the same 10 PMS + 5 control cohort, and several of these UKMSTB donor IDs appear across at least 17 published neuropathology/omics papers **`[Verified Fact]`**. Any candidate validation dataset evaluated in `BIO-004` (`GSE279181`) or `BIO-027` **must** undergo donor-ID and demographic-fingerprint de-duplication against these 15 UKMSTB donors before declaring independent replication.

---

## 9. Adversarial Assessment of Scientific and Statistical Limitations

Every limitation below is grounded in verified properties of `GSE138614` and linked to its specific inferential consequence **`[Verified Fact]`** **`[Interpretation]`**:

1. **Small Donor Sample Size & Severe Pseudoreplication Risk:** Although 98 samples appear large at first glance, they come from only **10 MS donors and 5 controls** (`4–7` donors per MS lesion class). Treating samples as independent—as occurred in the original published `edgeR` script—artificially inflates effective degrees of freedom by 3×–5× and generates massive false-positive DEG lists (e.g., 3,493 reported DEGs in `RL vs. WM` from just 4 MS vs. 5 control donors). Under valid donor-level modeling, statistical power is restricted to large, consistent transcriptional shifts, increasing false negatives and inflating effect-size estimates ("winner's curse"; `Button et al., 2013`).
2. **Extreme Single-Donor Leverage and Unbalanced Repeated Measures:** Donor contributions are highly skewed: `MS9` supplies **50.0%** (7/14) and `MS2`+`MS9` supply **85.7%** (12/14) of all `IL` samples; `MS4`+`MS8` supply **58.8%** (10/17) of `CA` samples; `MS6` supplies 40.0% (2/5) of `RL` samples. Without donor-aware weighting/aggregation, apparent "inactive" or "chronic active" lesion signatures can simply mirror idiosyncratic biology (age, sex, cause of death, genetics, or RNA quality) of 1–2 individuals.
3. **Potential Processing-Wave / Batch Confounding (Unverified Hypothesis; Section 6.4):** Observed metadata show lesion-category clustering across `Sample_1..63` (`CA`/`NAWM`/`WM`; median 54.46M spots) versus `Sample_64..98` (`AL`/`IL`/`RL`; median 76.58M spots) alongside zero published flow-cell, extraction, library-prep, or resequencing identifiers across 15 flow cells. While sample-index ordering alone does **not** prove a technical batch effect, if these index blocks reflect distinct processing waves then cross-boundary contrasts (`AL`/`IL` vs. `CA`/`NAWM`/`WM`) could be heavily confounded; this remains an open risk requiring pre-analysis follow-up (Section 6.4).
4. **Severe Sequencing-Depth Outlier and Extreme Depth Variance:** `GSM4114316` (`MS4_Sample_21`, `CA`, `SRR10248424`) has only **341,959 read pairs** (vs. 62.1M overall median and 301.5M max — an **882-fold** range). Retaining an ultra-low-depth library without QC filtering introduces extreme count sparsity and dispersion distortion; conversely, 200M–300M resequenced libraries (`Sample_76`, `Sample_78`, `Sample_60`, `Sample_12`) differ markedly in low-abundance transcript detection sensitivity.
5. **Bulk Tissue Cell-Composition Confounding & Unseparated Rim/Core:** Microdissected 10–100 mg WM blocks average oligodendrocyte loss, astrogliosis, vascular remodeling, and myeloid/lymphocyte infiltration, and **blend the active inflammatory rim with the hypocellular demyelinated core** in `CA` and `IL` lesions. Consequently, bulk DE cannot distinguish whether a gene is upregulated per cell or reflects expanded immune/astrocyte fractions, and rim-specific smoldering signals (e.g., MIMS/AIMS programs) are diluted by core tissue.
6. **Unresolvable Control-Group Confounding (Cancer Cause of Death & Missing PMI × Sex):** Four of five controls died of cancer (including metastatic disease) while MS donors died of pneumonia/sepsis or end-stage MS, and the only two female controls (`C4`/`PDC39`, `C5`/`PDC40`) lack PMI and come from the `PDC` collection. In any `MS vs. Control` comparison, systemic malignancy, agonal hypoxia/sepsis, tissue-bank handling, and PMI cannot be cleanly disentangled from MS pathology.
7. **Unreported Sample-Level RIN & RIN-Adaptive Library Prep:** Cohort RIN is `6 ± 1.7` (indicating substantial inter-block RNA degradation variability), and library fragmentation/cleanup steps were individually altered based on RIN, yet sample-level RIN is unpublished. Degradation-sensitive transcripts and transcript-length biases can generate systematic artifacts across lesions with differing tissue necrosis/cellularity.
8. **Disease-Subtype, Age, and Generalisability Bias:** All 10 MS donors represent end-stage progressive MS (`10–50 years` disease duration; 8 SPMS, 1 PPMS [`MS8`, age 75], 1 unspecified PMS; 0 RRMS). Findings **cannot** be generalized to early relapsing-remitting MS (RRMS), living clinical cohorts, or cortical/grey-matter MS pathology, and `MS8`'s age (75y) and PPMS status disproportionately influence `CA` (5/17 samples) and `NAWM` (4/21 samples).
9. **Absent Treatment History, Anatomical Coordinates, and Block/Lesion IDs:** Zero lifetime/terminal DMT, corticosteroid, or immunosuppressant records exist; brain lobe/WM tract location is unrecorded; and no block or lesion ID distinguishes distinct plaques from adjacent sub-dissections. Unmeasured regional WM variation and immunomodulatory drug effects remain residual confounders.
10. **Ribo-Zero Total RNA Biotype Complexity & Multiple-Testing Burden:** Testing ~17,000–19,500 expressed total-RNA Ensembl features (including ~25% unmapped non-coding/pseudogene features) across multiple lesion contrasts creates a high multiple-testing burden relative to 4–7 independent donors, requiring strict pre-specification of primary contrasts and Benjamini–Hochberg FDR control.
11. **Metadata Fragmentation & Publication Prose Inconsistencies:** Essential covariates (`age`, `sex`, `PMI`, `subtype`, `cause of death`) are absent from GEO and must be stitched from two publications whose prose sample counts disagree slightly with GEO/`Table S1`/`Table S2`/`Table 1`, while `C2`/`C3` bank-ID assignment (`C36` vs `C48`) remains order-inferred rather than explicitly keyed.

---

## 10. Structured Decision Matrix

Qualitative evidence-based assessment per `BIO-003` guidelines (no manufactured numerical scores):

| Criterion | Assessment | Verified Evidence | Analytical Consequence |
| :--- | :--- | :--- | :--- |
| **MS relevance** | **High (Progressive MS only)** | 10 neuropathologically confirmed progressive MS donors (8 SPMS, 1 PPMS, 1 unspec. PMS; 10–50 y duration) from UKMSTB (`Table S1`) | Strong relevance to progressive MS pathology; **zero** representation of early/RRMS |
| **White-matter relevance** | **High (compartment); Unknown (sub-region)** | 98/98 samples are microdissected brain WM; 0 GM samples; however, lobe/WM tract coordinates are absent | Satisfies `BIO-002` WM/GM separation; unmeasured regional WM heterogeneity remains a limitation |
| **Donor-level replication** | **Marginal to Poor (group-dependent)** | 15 donors total (`5 WM`, `7 NAWM`, `7 AL`, `6 CA`, `4 IL`, `4 RL`); heavy single-donor skew (`MS9` = 50% of `IL`; `MS4`+`MS8` = 59% of `CA`) | Mandatory donor-aware modeling; **exploratory** framing only; `IL` and `RL` underpowered for standalone DE |
| **Lesion classification** | **Moderate** | Histopathological MOG + HLA-DR + H&E staging per Reynolds et al. (2011) into 5 MS states (`NAWM, AL, CA, IL, RL`), but **no rim/core separation** in `CA`/`IL` and no Kuhlmann active sub-staging | Supports broad WM lesion-state stratification; `CA` reflects blended rim + core + periplaque biology |
| **Comparison groups** | **Moderate (intra-MS); Weak (external control)** | All 5 MS WM states + Control WM present, but Control `WM` has only 5 donors (4/5 cancer deaths; 2/5 missing PMI) | Prioritize intra-MS comparisons; treat `MS vs. Control WM` strictly as exploratory with explicit confounding caveats |
| **Paired design** | **Feasible (exploratory only; small donor $N$); Poor (single stage)** | **7 paired PMS donors** have focal lesion(s) + `NAWM` (`38` lesion + `21` NAWM samples); stage-specific pairing is only `4` (`AL`), `4` (`CA`), `3` (`IL`), `2` (`RL`) | Candidate feasible **exploratory** contrast under **`BIO-002` Fallback A** (pooled focal lesion vs. `NAWM`); adequate power and confirmatory suitability are **not** established; single-stage pairing is descriptive only |
| **Metadata completeness** | **Poor in GEO; Partial after literature curation** | GEO has only `individual`, `diagnosis`, `tissue`, `lesion type`. Literature adds donor sex/age/duration/CoD/MS-PMI, but RIN, batch, flow cell, DMTs, anatomical sub-region, block ID, and 2 control PMIs are missing | Requires curated metadata join in `BIO-006`/`BIO-007` (anchored on [gse138614-sample-inventory.csv](./gse138614-sample-inventory.csv)); several key covariates cannot be modeled |
| **Confounding** | **High Risk (partially unresolvable; batch unverified)** | Unresolvable CoD & PMI×sex confounding in controls; observed `Sample 1..63` vs `64..98` lesion clustering & depth shift without batch IDs (unverified batch hypothesis; Section 6.4); sex skew (`IL` 86% F vs `CA` 76% M); 1 PPMS outlier (`MS8`, 75y); 341k-spot outlier (`GSM4114316`) | Mandatory pre-analysis batch/FASTQ-header/PCA follow-up (`BIO-007`/`BIO-008`); evaluate/flag outlier; restrict causal and confirmatory claims |
| **Data availability** | **High (Open Access)** | Open public raw FASTQs (`SRP224883`, 98 runs), author raw counts (`GSE138614_countMatrix.txt.gz`, 5.0 MB), and NCBI `GRCh38.p13` raw counts (4.44 MB); no special permissions | Smooth reproducible retrieval in `BIO-006`; reject author pre-computed `edgeR` DE files |
| **Differential expression suitability** | **Restricted / Exploratory** | Raw integer bulk counts exist with explicit donor IDs, enabling valid donor-aware DE; however, low donor $N$, batch uncertainty, and bulk mixing cap inferential strength | Proceed only with donor-respecting models from raw counts and pre-specified exploratory framing |
| **Pathway analysis suitability** | **Restricted / Exploratory** | ~17k–19.5k expressed Ensembl/NCBI genes support GO/Reactome enrichment, but ~25% total-RNA Ensembl IDs lack HGNC symbols and signals reflect bulk tissue mixtures | Restrict background universe to annotated expressed genes; label enriched pathways as tissue-level exploratory hypotheses |
| **Cell-lineage analysis suitability** | **Unsuitable for cell-intrinsic DE; Sensitivity-only for deconvolution** | Bulk total RNA-seq only (no sc/snRNA-seq or spatial data); rim and core unseparated | Keep `BIO-002` Module 4 **inactive**; permit bulk deconvolution (Module 5) strictly as a composition-sensitivity check with explicit caveats |
| **Independent validation suitability** | **Unsuitable as self-validation; High UKMSTB overlap risk** | Cannot validate findings derived from itself; UKMSTB donor IDs are known to be reused (e.g., Elkjær et al., 2024 `PMC11073880`) | Use as exploratory discovery cohort; audit donor overlap strictly before pairing with `GSE279181` (`BIO-004`) or any external validation cohort |

---

## 11. Research Question Implications and `BIO-002` Module Alignment

> **Governance Note:** Per `BIO-003` strict scope boundaries, `docs/scientific-methodology/initial-ms-research-question.md` (`BIO-002`) has **not** been modified. The operational scoping below is presented strictly as a **`[Recommendation]`** for owner approval (to be finalised alongside `BIO-004`).

### 11.1 Proposed Dataset-Scoped Formulation for `GSE138614`

Because `GSE138614` lacks adequate paired or unpaired donor replication across all individual Kuhlmann/Reynolds lesion stages (`IL` $N=4$, `RL` $N=4$, stage-specific paired $N=2$–$4$), has only 5 heavily confounded control donors, and is bulk total RNA-seq, it triggers **`BIO-002` Fallback A** **`[Recommendation]`**:

> **Recommended Narrowed Scope for `GSE138614` (Exploratory Discovery — Fallback A):**  
> *In post-mortem brain white matter from progressive MS donors ($N = 7$ paired donors in `GSE138614`), which tissue-level gene-expression changes and biological pathways distinguish focal demyelinated white-matter lesions (pooled) from paired intra-donor normal-appearing white matter (`NAWM`) under donor-respecting statistical modeling, and how sensitive are these patterns to lesion-stage composition, batch/quality diagnostics, and exploratory comparisons against non-neurological control white matter ($N = 5$ donors)?*

### 11.2 What `GSE138614` Can Answer, Cannot Answer, and Overclaims to Avoid

- **Can legitimately answer (as observational, exploratory hypotheses):**
  - Tissue-level bulk transcriptomic and pathway differences between focal WM lesions and paired intra-donor `NAWM` in progressive MS (`N = 7` paired donors), controlling constant donor-level factors.
  - Exploratory donor-aware comparisons of `AL` ($N = 7$) and `CA` ($N = 6$) against `NAWM` ($N = 7$) and `Control WM` ($N = 5$), **provided** `Sample_1..63` vs. `Sample_64..98` batch integrity is verified first.
  - Sensitivity profiling of donor leverage (leave-one-donor-out, especially `MS8` and `MS9`), sequencing depth (`GSM4114316`), and exploratory bulk cell-composition shifts.
- **Cannot answer:**
  - Cell-intrinsic transcriptional regulation within microglia, astrocytes, oligodendrocytes, or lymphocytes.
  - Chronic active lesion **rim vs. core** molecular differences.
  - Statistically powered remyelination (`RL`, $N=4$ donors, 5 samples) or inactive-lesion (`IL`, $N=4$ donors, 86% from 2 donors) signatures.
  - Unconfounded causal effects of MS vs. healthy brain (given cancer vs. pneumonia/MS terminal confounding and missing control PMI).
  - Early or relapsing-remitting MS (RRMS) biology, grey matter / cortical pathology, DMT effects, protein activity, or therapeutic efficacy.
- **Overclaims that MUST be prevented:**
  - Claiming 73 MS and 25 control "biological replicates" (true donor counts are 10 MS and 5 controls).
  - Citing or reproducing the original published 3,493–6,713 DEG counts as donor-valid findings.
  - Claiming cell-type-specific regulation from bulk RNA-seq or from bulk deconvolution alone.
  - Claiming `CA` vs. `AL`/`IL` differences without first ruling out `Sample_1..63` vs. `Sample_64..98` batch confounding.

### 11.3 Recommended `BIO-002` Conditional Module Activation for `GSE138614`

| `BIO-002` Conditional Module | Recommended Status for `GSE138614` | Justification |
| :--- | :--- | :--- |
| **1. Lesion-stage comparisons** | **Restricted / Exploratory Secondary Only** (`AL`, `CA` only; `IL`, `RL` descriptive) | Donor counts are low (`4–7`), `IL` is dominated by 2 donors, `CA` blends rim/core, and `1..63` vs `64..98` batch confounding must be audited first |
| **2. Paired lesion–NAWM analysis** | **CANDIDATE EXPLORATORY PRIMARY (Fallback A, pooled focal lesions vs. NAWM)** | 7 paired PMS donors with explicit `donor_id` linkage meet `BIO-002`'s ~5–6 paired-donor **feasibility screening heuristic only**—not adequate power or confirmatory inference; stage-specific pairing ($N = 2$–$4$) stays descriptive |
| **3. Non-neurological control WM comparison** | **Restricted / Exploratory Secondary Only** | Only 5 control donors (< 6/arm heuristic) with severe cancer CoD confounding and missing PMI in 2/2 female controls |
| **4. Cell-type-specific expression analysis** | **INACTIVE** | Bulk total RNA-seq modality does not resolve individual cell lineages |
| **5. Cell-composition estimation / adjustment** | **Conditionally Eligible (Sensitivity Aid Only)** | May be tested strictly as a bulk compositional sensitivity check if external CNS reference QC passes, never as proof of cell-intrinsic DE |
| **6. Independent cross-cohort replication** | **DEFERRED (Pending `BIO-004`)** | Requires a second verified, donor-de-duplicated cohort (`GSE279181` or alternative) audited against UKMSTB donor IDs |
| **7. Cross-dataset synthesis** | **DEFERRED (Pending `BIO-004`)** | Depends on modality/assay compatibility with `GSE279181` (e.g., total RNA-seq vs. poly-A or snRNA-seq) |

---

## 12. Final Recommendation

### Outcome: **ACCEPT WITH RESTRICTIONS** `[Recommendation]`

1. **Evidence-Based Dataset Usefulness (Independent of Master-Plan Pre-Selection):** `GSE138614` is **not** accepted because it was pre-listed as a candidate in the master plan. On its verified merits, it provides genuinely useful open-access human post-mortem MS white-matter bulk total RNA-seq data (zero grey-matter mixing), explicit sample-to-donor linkage for all 98 samples, peer-reviewed histopathological lesion staging, and raw integer count matrices (`GSE138614_countMatrix.txt.gz` and NCBI `GRCh38.p13` counts). Conversely, its small donor count ($N = 15$ total; $4$–$7$ per tissue state), severe control-group confounding, bulk/unseparated rim-core modality, missing technical/RIN/anatomical/DMT covariates, and unverified batch structure prevent unrestricted acceptance or confirmatory use.
2. **Intended Exploratory Role:** Strictly an **exploratory, hypothesis-generating bulk white-matter discovery dataset** for progressive MS. It is **not** adequately powered for confirmatory inference and does not guarantee statistically significant or reproducible findings.
3. **Suitable Comparisons (Exploratory Only):**
   - *Candidate Primary Exploratory Comparison (`BIO-002` Fallback A):* Paired intra-donor **Focal MS WM Lesion (pooled) vs. `NAWM`** across **$N = 7$ paired PMS donors** using donor-aware models (within-donor fixed-effects / donor-level aggregation / mixed-effects) — explicitly recognized as a **potentially feasible exploratory comparison** on a small donor-level cohort whose statistical power is unestablished (Section 8E).
   - *Restricted Exploratory Secondary Contrasts (contingent on Section 6.4 batch follow-up):* Donor-aware `AL` ($N = 7$) and `CA` ($N = 6$) vs. `NAWM` ($N = 7$); `AL vs. CA`; and `All MS WM` / `Focal Lesions` vs. Control `WM` ($N = 10$ vs. $5$ donors) explicitly framed as confounded exploratory baselines.
4. **Unsuitable Comparisons:**
   - Any analysis treating the 98 samples as independent biological replicates (including reusing `GSE138614_WM_vs_*.txt.gz`).
   - Standalone confirmatory differential expression for `RL` ($N = 4$ donors, 5 samples) or `IL` ($N = 4$ donors, 85.7% from 2 donors), or within-donor `CA vs. IL` ($N = 2$ paired donors) and `RL vs. NAWM` ($N = 2$ paired donors).
   - Cell-type-specific / cell-intrinsic differential expression claims, rim-vs-core comparisons, RRMS or cortical/GM extrapolation, or circular self-validation against `msatlas.dk` or UKMSTB-overlapping cohorts (e.g., Elkjær et al., 2024 `PMC11073880`).
5. **Major Limitations & Required Reporting Disclosures:**
   - Small donor-level sample size ($N = 4$–$7$ per MS state; $5$ controls) with single-donor leverage (`MS8` sole PPMS age 75; `MS9` 50% of `IL`) and severe low-depth outlier (`GSM4114316`, 341,959 spots).
   - Unverified batch-confounding hypothesis across observed `Sample_1..63` (`CA`/`NAWM`/`WM`) vs. `Sample_64..98` (`AL`/`IL`/`RL`) clustering and depth differences without published batch IDs (Section 6.4).
   - Unresolvable control cause-of-death (cancer vs. pneumonia/MS) and missing-PMI × female-sex confounding.
   - Bulk cell-composition and rim/core blending artifacts plus missing sample-level RIN, anatomical coordinates, block/lesion IDs, and DMT history.
   - All future reporting must report $N_{\text{donors}}$ and $N_{\text{samples}}$ separately, frame all outputs as **observational, exploratory progressive-MS tissue-level hypotheses**, and document divergence from Elkjær et al. (2019)'s published DEG counts as the expected consequence of correcting pseudoreplication.
6. **Prerequisites Before Future Analysis (`BIO-006`–`BIO-010`) — Proceed Conditionally Only After Owner Review, `BIO-004`, and `BIO-005`:**
   - **Prerequisite 1 (Metadata Curation & Reconciliation):** Build on [gse138614-sample-inventory.csv](./gse138614-sample-inventory.csv) by verifying 1:1 sample alignment with `GSE138614_countMatrix.txt.gz` and NCBI `GRCh38.p13` counts, and preserving explicit flags for `C2`/`C3` (`C36`/`C48`) bank-ID ambiguity and missing `PDC39`/`PDC40` PMI.
   - **Prerequisite 2 (Batch / Sample-Order Follow-Up — Section 6.4):** Before inferential modeling (`BIO-007`/`BIO-008`), inspect legitimate source metadata, targeted SRA FASTQ read-header flow-cell/lane fields (without downloading full FASTQ archives), and unsupervised count-level QC diagnostics (PCA, RLE, library complexity, variance partitioning) to test whether `Sample_1..63` vs. `Sample_64..98` carries systematic technical batch variation. If severe, unresolvable batch-by-lesion confounding is confirmed, restrict contrasts accordingly or demote `GSE138614` under `BIO-002` Fallback C.
   - **Prerequisite 3 (Unsupervised Outlier & Depth QC):** Apply pre-specified unsupervised depth/alignment QC thresholds in `BIO-008`, explicitly auditing `GSM4114316` (341,959 spots) and high-depth resequenced libraries.
   - **Prerequisite 4 (Strict Donor-Aware Modeling & Influence Checks):** Enforce donor-level aggregation or hierarchical/within-donor statistical modeling, plus leave-one-donor-out sensitivity checks (specifically testing leverage of `MS8` and `MS9`).
   - **Prerequisite 5 (UKMSTB Donor De-Duplication):** Before activating any cross-cohort validation module (`BIO-027`), verify zero donor overlap against `MS408, MS423, MS506, MS513, MS528, MS530, MS549, MS576, MS585, MS403, C25, C36, C48, PDC39, PDC40`.

---

## 13. Explicit Unknowns

The following items could **not** be verified from public GEO, SRA, BioSample, or publication records as of 2026-11-28 and must remain explicitly documented as **`[Unknown]`** until resolved (if ever resolvable):

1. Whether the sharp `Sample_1..63` (`CA`/`NAWM`/`WM`) vs. `Sample_64..98` (`AL`/`IL`/`RL`) numbering boundary reflects distinct dissection, RNA extraction, or library-preparation batches, or purely sample-sheet ordering prior to 15-flow-cell pooling.
2. Exact flow-cell ID, lane assignment, and resequencing/merging status for each of the 98 samples.
3. Sample-level RNA integrity numbers (RIN) and per-sample modified fragmentation/cleanup parameters.
4. Exact anatomical brain lobe, hemisphere, and WM tract for each of the 98 microdissected blocks.
5. Whether multiple samples of the same lesion type from a single donor represent anatomically independent lesions/blocks or multiple regions of the same plaque/block.
6. Exact `C2` vs. `C3` correspondence to UKMSTB IDs `C36` (heart failure, PMI 30h) vs. `C48` (metastatic colon cancer, PMI 10h), and exact PMI for `C4`/`PDC39` and `C5`/`PDC40`.
7. Complete lifetime and pre-terminal disease-modifying therapy (DMT), corticosteroid, and immunosuppressant exposure history for all 10 MS donors, plus brain pH and agonal state scores for all 15 donors.
8. Exact definition of `pcaVector` used inside the authors' `edgeR` script (`Additional file 2`: `edgeRScriptData.RData`, not downloaded in `BIO-003`).
9. Exact column-header naming convention and gene-identifier overlap between `GSE138614_countMatrix.txt.gz` and NCBI's `GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz` (intentionally deferred to `BIO-006`/`BIO-007` per strict non-download scope boundaries).

---

## 14. References

| # | Identifier / Authors | Title / Resource | Source / Journal | Stable URL |
| :---: | :--- | :--- | :--- | :--- |
| 1 | NCBI GEO `GSE138614` (2019–2021) | Next-generation sequencing study in multiple sclerosis white matter brain lesions (`GPL21697`; 98 GSMs `GSM4114296`–`GSM4114393`) | NCBI Gene Expression Omnibus | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138614 |
| 2 | NCBI BioProject `PRJNA576512` / SRA `SRP224883` | Raw paired-end RNA-seq runs (`SRR10248404`–`SRR10248501`, `SRX6966457`–`SRX6966554`) and BioSamples (`SAMN12995606`–`SAMN12995703`) | NCBI SRA / BioProject | https://www.ncbi.nlm.nih.gov/sra?term=SRP224883 |
| 3 | Elkjær ML, Frisch T, Reynolds R, et al. (2019) | Molecular signature of different lesion types in the brain white matter of patients with progressive multiple sclerosis (incl. Additional files 1, 2, 4 `Table S1`, 5 `Table S2`) | *Acta Neuropathologica Communications* 7:205 · PMID `31829262` · PMCID `PMC6907342` · DOI `10.1186/s40478-019-0855-7` | https://pubmed.ncbi.nlm.nih.gov/31829262/ |
| 4 | Frisch T, Elkjaer ML, Reynolds R, et al. (2020) | Multiple Sclerosis Atlas: A Molecular Map of Brain Lesion Stages in Progressive Multiple Sclerosis (`Table 1`, sequencing & QC workflow) | *Network and Systems Medicine* 3(1):122–129 · PMID `32954379` · PMCID `PMC7500075` · DOI `10.1089/nsm.2020.0006` | https://pubmed.ncbi.nlm.nih.gov/32954379/ |
| 5 | Reynolds R, Roncaroli F, Nicholas R, et al. (2011) | The neuropathological basis of clinical progression in multiple sclerosis (lesion classification framework cited by Elkjær et al., 2019) | *Acta Neuropathologica* 122:155–170 · PMID `21626034` · DOI `10.1007/s00401-011-0840-0` | https://pubmed.ncbi.nlm.nih.gov/21626034/ |
| 6 | Elkjær ML, Hartebrodt A, Oubounyt M, et al. (2024) | Single-Cell Multi-Omics Map of Cell Type-Specific Mechanistic Drivers of Multiple Sclerosis Lesions (verified cohort donor reuse) | *Neurology Neuroimmunology & Neuroinflammation* 11(3):e200213 · PMID `38564686` · PMCID `PMC11073880` · DOI `10.1212/nxi.0000000000200213` | https://pubmed.ncbi.nlm.nih.gov/38564686/ |
| 7 | Kuhlmann T, Ludwin S, Prat A, et al. (2017) | An updated histological classification system for multiple sclerosis lesions | *Acta Neuropathologica* 133:13–24 · PMID `27988845` · DOI `10.1007/s00401-016-1653-y` | https://pubmed.ncbi.nlm.nih.gov/27988845/ |
| 8 | Button KS, Ioannidis JPA, Mokrysz C, et al. (2013) | Power failure: why small sample size undermines the reliability of neuroscience | *Nature Reviews Neuroscience* 14:365–376 · PMID `23571845` · DOI `10.1038/nrn3475` | https://pubmed.ncbi.nlm.nih.gov/23571845/ |
| 9 | Thrupp N, Sala Frigerio C, Wolfs L, et al. (2020) | Single-Nucleus RNA-Seq Is Not Suitable for Detection of Microglial Activation Genes in Humans | *Cell Reports* 32:108189 · PMID `32997994` · DOI `10.1016/j.celrep.2020.108189` | https://pubmed.ncbi.nlm.nih.gov/32997994/ |
| 10 | BioDiscovery `BIO-002` (2026) | Scientific Scope and Initial Multiple Sclerosis Research Question (`BIO-002`, refined in `BIO-002.1`) | Internal Project Specification | [initial-ms-research-question.md](../scientific-methodology/initial-ms-research-question.md) |
