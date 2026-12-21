# BIO-007: Controlled Acquisition & Integrity Assessment Report — GSE138614

**Ticket:** `BIO-007` — Controlled Acquisition and Integrity Assessment of `GSE138614`  
**Acquisition Date (UTC):** `2026-12-03T15:43:51Z`  
**Manifest:** `data/raw/geo/GSE138614/acquisition-manifest.json`  
**Verdict:** **ACQUIRED AND CRYPTOGRAPHICALLY VERIFIED — MATERIAL MATRIX DISCREPANCIES FLAGGED FOR BIO-008 & OWNER REVIEW**

> **Scientific Validity Boundary:** Passing download, byte-size, archive-decompression, SHA-256, and structural matrix checks establishes **file integrity and provenance only**. It does **not** establish that `GSE138614` is scientifically validated, free of technical/batch confounding, or adequately powered for confirmatory inference.

---

## 1. Sources Consulted

All source endpoints were re-verified live on **2026-12-03** via HTTP directory listings, `HEAD` checks, and E-utilities queries prior to downloading any files:

| Source | Official Endpoint | Verification Result (2026-12-03) |
| :--- | :--- | :--- |
| **NCBI GEO Series Page** | `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138614` | HTTP `200`; confirmed accession, supplementary file links, and platform `GPL21697` |
| **NCBI GEO FTP (`suppl/`)** | `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE138nnn/GSE138614/suppl/` | HTTP `200`; `GSE138614_countMatrix.txt.gz` (5,229,203 B, 2021-04-19) + 5 pre-computed DE tables; `filelist.txt` returns HTTP `404` |
| **NCBI GEO FTP (`matrix/`)** | `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE138nnn/GSE138614/matrix/` | HTTP `200`; `GSE138614_series_matrix.txt.gz` (4,847 B, 2026-10-09) |
| **NCBI GEO FTP (`soft/`)** | `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE138nnn/GSE138614/soft/` | HTTP `200`; `GSE138614_family.soft.gz` (6,342 B, 2026-10-09) |
| **NCBI GEO RNA-seq Counts** | `https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE138614&format=file&file=GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz` | HTTP `200`; `4,444,330` B (`Last-Modified: Fri, 13 Jan 2023 23:50:02 GMT`) |
| **NCBI GEO Gene Annotation** | `https://www.ncbi.nlm.nih.gov/geo/download/?format=file&type=rnaseq_counts&file=Human.GRCh38.p13.annot.tsv.gz` | HTTP `200`; `4,417,321` B (`Last-Modified: Tue, 08 Nov 2022 14:16:08 GMT`) |
| **NCBI SRA E-utilities (`SRP224883`)** | `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=sra&term=SRP224883[Accession]` | HTTP `200`; confirmed `98` SRA records (metadata verification only; no FASTQ downloaded) |
| **Author GitHub Script (Provenance Audit)** | `https://raw.githubusercontent.com/frischt/supplementary_files/master/diff_expression_edgeR.R` | HTTP `200`; inspected read-only to check whether `G58-*` headers were documented (absent from script text; script loads binary `edgeRScriptData.RData`) |

---

## 2. Files Selected for Acquisition (Smallest Defensible Set)

Five essential open-access files (`14,102,043` bytes compressed total; ~13.45 MiB) were selected to cover raw counts, independent NCBI count cross-check, GRCh38.p13 gene annotation, and authoritative GEO sample metadata:

1. `GSE138614_countMatrix.txt.gz` — Primary author-deposited raw gene count matrix (STAR `2.5.3a` + `HTSeq-count` strict, GRCh38/hg38).
2. `GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz` — Independent NCBI-standardized GRCh38.p13 raw gene count matrix (RefSeq/GeneID) for cross-check per BIO-005.
3. `Human.GRCh38.p13.annot.tsv.gz` — Official NCBI GEO GRCh38.p13 gene annotation table (`GeneID`, `Symbol`, `EnsemblGeneID`, `GeneType`, coordinates) for identifier interpretation.
4. `GSE138614_series_matrix.txt.gz` — Authoritative GEO series and sample metadata matrix in deposited order.
5. `GSE138614_family.soft.gz` — Complete GEO SOFT metadata (Series, `GPL21697` Platform, all 98 GSM records, BioSample and `SRX` links).

---

## 3. Files Deliberately Excluded

| Source / Files | Reason for Exclusion |
| :--- | :--- |
| `GSE138614_WM_vs_{AL,CA,IL,NAWM,RL}.txt.gz` (5 GEO `suppl/` files) | Pre-computed author `edgeR` DE tables generated without `patient_ID` in the GLM (pseudoreplicated per `BIO-003` & `BIO-005`); excluded to prevent accidental misuse. |
| `GSE138614_family.xml.tgz` (`miniml/`) | Redundant XML rendering of `GSE138614_family.soft.gz`. |
| SRA `SRP224883` raw FASTQ/SRA archives (98 runs, `405.23 GB`) | Explicitly out of scope for BIO-007 because both author and NCBI raw gene-level count matrices are publicly available. Targeted FASTQ header inspection (if required for flow-cell batch diagnostics) is deferred to `BIO-008` with explicit approval. |
| `frischt/supplementary_files/edgeRScriptData.RData` (`7.2 MB`) | Opaque binary `.RData` artifact; not an approved raw primary input per `BIO-003` / `BIO-005`. |
| `GSE279181` (all files) | Explicitly out of scope for `BIO-007`. |

---

## 4. Downloaded File Inventory & Source HTTP Metadata

All raw files are stored immutably under `data/raw/geo/GSE138614/original/` (gitignored) and recorded in `data/raw/geo/GSE138614/acquisition-manifest.json` (git-trackable):

| Original Filename | Repository | Role | HTTP Status | Content-Type | Source `Last-Modified` | `ETag` | Compressed Size (Bytes) | Size Matches HTTP `Content-Length` |
| :--- | :--- | :--- | :---: | :--- | :--- | :---: | :---: | :---: |
| `GSE138614_countMatrix.txt.gz` | NCBI GEO (`suppl/`) | Primary author raw counts | `200` | `application/x-gzip` | `Mon, 19 Apr 2021 16:04:21 GMT` | `null` | `5,229,203` | Yes |
| `GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz` | NCBI GEO (RNA-seq counts) | Independent NCBI raw counts | `200` | `application/x-gzip` | `Fri, 13 Jan 2023 23:50:02 GMT` | `null` | `4,444,330` | Yes |
| `Human.GRCh38.p13.annot.tsv.gz` | NCBI GEO (RNA-seq counts) | GRCh38.p13 gene annotation | `200` | `application/x-gzip` | `Tue, 08 Nov 2022 14:16:08 GMT` | `null` | `4,417,321` | Yes |
| `GSE138614_series_matrix.txt.gz` | NCBI GEO (`matrix/`) | Series matrix metadata | `200` | `application/x-gzip` | `Fri, 09 Oct 2026 05:09:08 GMT` | `null` | `4,847` | Yes |
| `GSE138614_family.soft.gz` | NCBI GEO (`soft/`) | Family SOFT metadata | `200` | `application/x-gzip` | `Fri, 09 Oct 2026 05:09:07 GMT` | `null` | `6,342` | Yes |

*Total compressed raw storage:* **`14,102,043` bytes (~13.45 MiB)**.

---

## 5. Local SHA-256 Checksums vs. Published Source Checksums

**Published source checksum verification:** **None published by NCBI GEO.** Specifically, `suppl/filelist.txt` returns HTTP `404`, no `.md5`/`.sha256` manifest file exists in the GEO FTP directories, and none of the five HTTP responses returned a `Content-MD5` header.

All SHA-256 digests below were **calculated locally after download** (`published_checksum_status = "not_published_by_source"`):

| Local Relative Path | Published Source Checksum | Locally Calculated SHA-256 |
| :--- | :---: | :--- |
| `data/raw/geo/GSE138614/original/GSE138614_countMatrix.txt.gz` | *Not published by source* | `30f430b7b4101dd6f363fd19f7d54835545cf1e67005e9a10a26453876e14095` |
| `data/raw/geo/GSE138614/original/GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz` | *Not published by source* | `da4b4049f5fb821c934dc2f11689d4f35c3763d4bcdf66c1f9ea764d6d2cc0e0` |
| `data/raw/geo/GSE138614/original/Human.GRCh38.p13.annot.tsv.gz` | *Not published by source* | `a0b6ff49b0851334c709edbd52ae9c80ae998d66d9a30185de364ffb4a59efea` |
| `data/raw/geo/GSE138614/original/GSE138614_series_matrix.txt.gz` | *Not published by source* | `03a462dcc10f8b8a4437b3751e094bf4334bc65cccc6ded4fe7630e954cf4fa5` |
| `data/raw/geo/GSE138614/original/GSE138614_family.soft.gz` | *Not published by source* | `6759de97d11e24dc77addcd3b93d424a193226cf537abfd13c3551db0040050f` |

---

## 6. Archive Integrity Results

All five `.gz` files were streamed through full gzip CRC32/ISIZE decompression without extracting to disk (`5/5 PASS`, zero truncation or corruption):

| Archive | Type | Internal Member Name | Compressed Bytes | Decompressed Bytes | Integrity Status |
| :--- | :---: | :--- | :---: | :---: | :---: |
| `GSE138614_countMatrix.txt.gz` | `gzip` | `GSE138614_countMatrix.txt` | `5,229,203` | `16,112,529` | **VALID** |
| `GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz` | `gzip` | `GSE138614_raw_counts_GRCh38.p13_NCBI.tsv` | `4,444,330` | `11,734,525` | **VALID** |
| `Human.GRCh38.p13.annot.tsv.gz` | `gzip` | `Human.GRCh38.p13.annot.tsv` | `4,417,321` | `18,384,289` | **VALID** |
| `GSE138614_series_matrix.txt.gz` | `gzip` | `GSE138614_series_matrix.txt` | `4,847` | `135,652` | **VALID** |
| `GSE138614_family.soft.gz` | `gzip` | `GSE138614_family.soft` | `6,342` | `242,803` | **VALID** |

---

## 7. Count Matrix Structural Findings

Read-only structural validation outputs were written outside raw storage under `data/interim/geo/GSE138614/validation/`. Neither raw file was modified, normalized, filtered, reordered, or aggregated.

| Structural Property | Author Matrix (`GSE138614_countMatrix.txt.gz`) | NCBI Matrix (`GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz`) |
| :--- | :--- | :--- |
| **Delimiter & Header Style** | Tab-delimited; standard header with blank first column (`""`), followed by 98 sample columns | Tab-delimited; standard header with `GeneID` first column, followed by 97 GSM columns |
| **Dimensions (Rows × Samples)** | **`58,241` × `98`** | **`39,376` × `97`** *(omits `GSM4114316`)* |
| **Row (Gene) Identifier Types** | `58,196` versioned Ensembl IDs (`ENSG*.<ver>`) + `45` pseudoautosomal Y IDs (`ENSG*.<ver>_PAR_Y`); `0` HTSeq `__` summary rows | `39,376` numeric NCBI `GeneID`s (exact 1:1 row-count match with `Human.GRCh38.p13.annot.tsv.gz`, `39,376` rows) |
| **Column (Sample) Identifiers** | `G58-1` through `G58-98` (strictly sequential `1..98`) | `GSM4114296` through `GSM4114393` minus `GSM4114316` (in deposited GEO order) |
| **Duplicate Gene / Sample IDs** | `0` duplicate genes / `0` duplicate samples | `0` duplicate genes / `0` duplicate samples |
| **Missing / Non-Numeric / Malformed** | `0` / `0` / `0` | `0` / `0` / `0` |
| **Negative / Non-Integer Values** | `0` / `0` | `0` / `0` |
| **Representation Assessment** | **Raw non-negative integer counts** (`min = 0`, `max = 7,192,799`) | **Raw non-negative integer counts** (`min = 0`, `max = 11,398,347`) |
| **All-Zero Rows / Columns** | `4,685` zero-count rows / `0` zero-count columns | `578` zero-count rows / `0` zero-count columns |
| **Lowest Total-Count Sample** | `G58-21` (`25,138` counts; `6,932` nonzero genes) | `GSM4114309` (`8,043,270` counts; `27,673` nonzero genes) |
| **Highest Total-Count Sample** | `G58-76` (`110,298,155` counts; `29,005` nonzero genes) | `GSM4114373` (`157,498,306` counts; `25,852` nonzero genes) |

---

## 8. Metadata Consistency Results (vs. `docs/datasets/gse138614-sample-inventory.csv`)

Comparing the newly acquired `GSE138614_family.soft.gz` and `GSE138614_series_matrix.txt.gz` against `docs/datasets/gse138614-sample-inventory.csv` (read-only; inventory untouched):

- **SOFT vs. Series Matrix internal agreement:** **100% exact match** across all 98 sample records (`98/98`).
- **GSM accessions (set & deposited order):** **98/98 exact match** (`GSM4114296`–`GSM4114393`).
- **`sample_title`, `geo_donor_id`, `diagnosis_geo`, `lesion_type_geo`, `biosample_accession`, `sra_experiment` (`SRX`):** **98/98 exact match** (`0` mismatches).
- **`sra_run` (`SRR10248404`–`SRR10248501`) and `sra_total_spots`:** Not stored inside GEO SOFT or series matrix files (GEO links to `SRX`; `SRR` run records reside in NCBI SRA `SRP224883`, separately verified live at `98` records via E-utilities).
- **Batch-concern preservation:** Original source naming and ordering are preserved unchanged:
  - `Sample_1..63`: `63` samples preserved verbatim.
  - `Sample_64..98`: `35` samples preserved verbatim.
  - `MS5_Sample_94`: present verbatim (`Normal appearing white matter (NAWM)`).
  - `MS10_Sample_7`: present verbatim (`Remyelinating (RL)`).
  - Zero renaming, reordering, PCA, or batch correction was performed.

---

## 9. Confirmed vs. Derived vs. Inferred vs. Unresolved Mappings

| Epistemic Category | Mappings & Provenance Basis |
| :--- | :--- |
| **Directly Confirmed** *(from acquired GEO files)* | `gsm_accession` (98/98), `sample_title` (98/98), `geo_donor_id` (98/98), `diagnosis_geo` (98/98), `lesion_type_geo` (98/98), `biosample_accession` (98/98), `sra_experiment` (`SRX`, 98/98), and `97/98` GSM column headers in `GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz`. |
| **Source-Derived** *(deterministically computed or joined from primary papers/SRA)* | `sample_index` (`1..98` parsed from `sample_title`), `lesion_code` (`WM`/`NAWM`/`AL`/`CA`/`IL`/`RL` from `lesion_type_geo`), `donor_paired_focal_and_nawm` (7 paired PMS donors), `ukmstb_bank_id` for `88/98` samples (`MS1`–`MS10`, `C1`, `C4`, `C5`; joined across Elkjær 2019 `Table S1` & Frisch 2020 `Table 1`), and `sra_run`/`sra_total_spots` (NCBI SRA `SRP224883` XML). |
| **Order-Inferred** *(NOT promoted to confirmed)* | 1. **`C2 -> C36` and `C3 -> C48` (`10/98` samples):** Both Male, age 68, 5 WM samples each; remains `order_inferred_ambiguous` without an author crosswalk key.<br>2. **Author count matrix columns `G58-1`..`G58-98` → `Sample_1`..`Sample_98` (`GSM4114296`..`GSM4114393`):** The prefix `G58-` does **not** appear anywhere in `GSE138614_family.soft.gz`, `GSE138614_series_matrix.txt.gz`, or `diff_expression_edgeR.R`. Although extreme depth anchors (`G58-21` = 25k, `G58-76` = 110M, `G58-78` = 104M) align with `Sample_21`, `Sample_76`, and `Sample_78`, this mapping remains **order/index-inferred** until mathematically verified by per-sample gene-count correlation against NCBI's `GSM`-labeled counts in `BIO-008`. |
| **Unresolved** | 1. Absent flow-cell ID, lane, extraction batch, library-prep batch, resequencing flag, and per-sample RIN.<br>2. Absent tissue block ID, lesion ID, and brain WM sub-region.<br>3. `C2`/`C3` (`C36` PMI 30h vs. `C48` PMI 10h) ambiguity.<br>4. Omission of `GSM4114316` from NCBI's GRCh38.p13 count matrix.<br>5. Root cause of 8 additional samples with `< 1M` total counts in `GSE138614_countMatrix.txt.gz` vs. `38M–74M` in NCBI's GRCh38.p13 matrix (Section 10). |

---

## 10. Material Discrepancies Discovered (Flagged for Owner Review & BIO-008)

Three concrete structural/metadata discrepancies were uncovered upon inspecting the actual acquired count matrices. Consistent with `BIO-007` governance, no `BIO-003` or `BIO-005` document was silently altered; these findings require explicit investigation in `BIO-008`:

1. **Author Count Matrix Column Names (`G58-1`..`G58-98`) Lack Explicit GEO Crosswalk:**
   - `GSE138614_countMatrix.txt.gz` labels columns `G58-1` through `G58-98`, not `GSM*` or `<donor>_Sample_<n>`. Neither GEO SOFT nor `series_matrix` mentions `G58`. In `BIO-008`, all 97 shared samples must be cross-correlated gene-by-gene against `GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz` to verify exact 1:1 sample identity before any analysis uses `G58-*` columns.
2. **NCBI GRCh38.p13 Count Matrix Contains `97/98` Samples (Omits `GSM4114316`):**
   - `GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz` excludes **`GSM4114316`** (`MS4_Sample_21`, `CA`, `SRR10248424`, `341,959` SRA spots) — the exact severe low-depth outlier previously flagged in `BIO-003`. All other 97 GSMs are present in exact deposited GEO order.
3. **Eight Additional Low-Count Samples (`< 1M` Assigned Counts) in Author `countMatrix.txt.gz` vs. `38M–74M` in NCBI `GRCh38.p13` Counts:**
   - Beyond `G58-21` (`25,138` counts), **8 additional samples** in `GSE138614_countMatrix.txt.gz` have `< 1,000,000` total assigned counts despite having `48M–90M` SRA read pairs and `38M–74M` counted reads in NCBI's `GRCh38.p13` matrix (`Author/NCBI` ratios `0.0013`–`0.0120`, i.e., **80×–750× lower** in the author matrix):

| Sample Index | `G58` Column | Inventory GSM & Title | Lesion | SRA Spots (`BIO-003`) | Author Matrix Total Counts | NCBI Matrix Total Counts | Author / NCBI Ratio |
| :---: | :---: | :--- | :---: | :---: | :---: | :---: | :---: |
| `21` | `G58-21` | `GSM4114316` (`MS4_Sample_21`) | `CA` | `341,959` | `25,138` | *Omitted by NCBI* | `N/A` |
| `79` | `G58-79` | `GSM4114374` (`MS10_Sample_79`) | `AL` | `84,826,755` | `95,910` | `71,471,519` | `0.0013` |
| `83` | `G58-83` | `GSM4114378` (`MS9_Sample_83`) | `IL` | `87,944,623` | `156,084` | `72,054,296` | `0.0022` |
| `81` | `G58-81` | `GSM4114376` (`MS3_Sample_81`) | `RL` | `48,317,412` | `257,355` | `38,036,072` | `0.0068` |
| `82` | `G58-82` | `GSM4114377` (`MS7_Sample_82`) | `RL` | `49,132,286` | `324,339` | `38,919,083` | `0.0083` |
| `29` | `G58-29` | `GSM4114324` (`MS4_Sample_29`) | `CA` | `55,253,760` | `335,656` | `40,483,087` | `0.0083` |
| `38` | `G58-38` | `GSM4114333` (`MS6_Sample_38`) | `CA` | `90,448,820` | `417,778` | `73,925,164` | `0.0057` |
| `27` | `G58-27` | `GSM4114322` (`MS3_Sample_27`) | `NAWM` | `69,996,266` | `447,700` | `58,080,716` | `0.0077` |
| `80` | `G58-80` | `GSM4114375` (`MS2_Sample_80`) | `IL` | `80,950,883` | `788,780` | `65,713,614` | `0.0120` |

   - **No biological conclusion is drawn here.** Potential technical explanations (such as strandedness mismatch/inversion during author `HTSeq-count` strict mode vs. NCBI quantification, pre-resequencing counts vs. merged SRA runs, or mapping/rRNA differences) **must be investigated empirically in `BIO-008`** before deciding whether the author matrix or NCBI `GRCh38.p13` matrix is the cleaner primary input! Notice that if `BIO-008` confirms a strandedness/quantification defect in those 8 author-matrix samples, the NCBI `GRCh38.p13` count matrix (`97` GSMs, minimum `8.04M` counts, direct `GSM` headers) may become the stronger primary matrix—a decision for `BIO-008` and owner review.

---

## 11. Storage Requirements & Git Hygiene

- **Raw storage (`data/raw/geo/GSE138614/original/`):** `14,102,043` bytes (`~13.45 MiB`) compressed across 5 immutable files; `~46.61 MB` uncompressed if ever expanded (not extracted on disk).
- **Manifest (`data/raw/geo/GSE138614/acquisition-manifest.json`):** `~8.4 KB` (JSON, trackable in Git via `.gitignore` negation).
- **Interim validation outputs (`data/interim/geo/GSE138614/validation/`):** 3 small JSON files (`~15 KB` total, gitignored under `data/interim/*`).
- **Raw dataset files tracked by Git:** `0`.

---

## 12. Known Limitations

1. **No Independently Published Source Checksums:** NCBI GEO publishes no MD5/SHA-256 checksums for these files; cryptographic verification therefore protects against post-acquisition local corruption and drift rather than end-to-end upstream signing.
2. **Unconfirmed `G58-k` Author Crosswalk & 8 Low-Count Author Matrix Samples:** Must be resolved in `BIO-008` via cross-matrix gene-level correlation and QC diagnostics before any differential expression modeling.
3. **Absent Technical & Clinical Covariates in GEO:** Flow-cell/batch IDs, per-sample RIN, block/lesion IDs, and clinical variables (age, sex, PMI, subtype, cause of death) remain absent from GEO files as documented in `BIO-003`.

---

## 13. Exact Commands to Repeat Integrity Verification (PowerShell)

Run from the repository root in PowerShell:

```powershell
# 1. Offline cryptographic & archive integrity verification against saved manifest
uv run python scripts/acquire_gse138614.py --verify-only

# 2. Re-run read-only structural count-matrix & metadata consistency checks
uv run python scripts/validate_gse138614.py

# 3. Independent Windows PowerShell SHA-256 verification of raw files
Get-FileHash -Algorithm SHA256 data/raw/geo/GSE138614/original/* | Format-Table Algorithm, Hash, Path -AutoSize

# 4. Run full offline synthetic acquisition + environment test suite and Ruff checks
uv run pytest -v
uv run ruff check src tests scripts
uv run ruff format --check src tests scripts
```
