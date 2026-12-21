# BIO-008: GSE138614 Count-Matrix Reconciliation, Sample Identity & QC Audit

**Ticket:** `BIO-008` — GSE138614 Count-Matrix Reconciliation, Sample Identity & QC Audit  
**Audit Date (UTC):** `2026-12-04`  
**Immutable Raw Inputs:** Verified against `data/raw/geo/GSE138614/acquisition-manifest.json` (`5/5 PASS`)  
**Generated Artifacts:** `data/interim/geo/GSE138614/reconciliation/`  
**Scope Boundary:** Forensic data validation and descriptive QC only. No differential expression, pathway enrichment, biological interpretation, batch correction, or automatic sample removal was performed.

---

## 1. Executive Summary & Verdicts

Forensic reconciliation of the author-provided count matrix (`GSE138614_countMatrix.txt.gz`) and the NCBI-generated raw count matrix (`GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz`) resolved the two central BIO-007 mysteries and uncovered two additional upstream GEO/SRA data-integrity anomalies shared identically by both matrices:

1. **Root Cause of the 8-Sample (80×–750×) Count Discrepancy — Solved (`[Verified Fact]`):** In all 8 low-count author columns (`G58-27, 29, 38, 79, 80, 81, 82, 83`), **`96.65%` to `98.53%` (median `97.87%`) of all NCBI-counted reads map to nuclear `45S/28S/18S` ribosomal RNA loci (`RNA45SN1/3/4/5`, `RNA28SN3/4`, `RNA18SN1/5`)** that carry empty `EnsemblGeneID` in NCBI RefSeq Annotation Release `109.20190905` and are excluded/unmapped in the author's Ensembl/HTSeq matrix. On the **`26,178`** strictly shared 1:1 non-rRNA genes, those 8 samples match their NCBI counterparts with median per-gene `Author/NCBI` ratios of **`0.85`–`0.93`** (identical to the 89-sample baseline `0.83`–`0.93`) and library-size-normalized `log2-CPM` correlations of **`0.920`–`0.957`**. Across the full cohort, **`10/97`** NCBI samples exceed `90%` rRNA and **`16/97`** exceed `50%` rRNA. Opposite-strand overlapping vs. isolated gene ratios (`0.82`–`0.90` vs. `0.85`–`0.93`) rule out strandedness inversion.
2. **Author `G58-1..98` → GEO `GSM4114296..GSM4114393` Crosswalk (`[Verified Fact]`):** Across all **`97/97`** shared samples, library-size-normalized `log2-CPM`, `spearman_raw`, `spearman_expressed`, gene-centered (`z`-scored) `log2-CPM`, and global 1:1 Hungarian assignment agree **100% (`97/97`)** with the positional mapping `G58-<k> -> Sample_<k>`. Under pre-specified separation and provenance gates:
   - **`94/98`** are classified **`strongly_supported`** (capped below `confirmed` because `G58-*` is undocumented in GEO metadata).
   - **`3/98`** (`G58-73`, `G58-76`, `G58-78`) are classified **`ambiguous`** because their underlying NCBI/SRA profiles (`GSM4114368`, `GSM4114371`, `GSM4114373`) are near-identical technical triplicates (`within-NCBI log2-CPM r = 0.998`, `z`-score `r = 0.980–0.983`).
   - **`1/98`** (`G58-21`) is classified **`unresolved`** because its candidate counterpart `GSM4114316` is absent from the NCBI matrix.
3. **Missing NCBI Sample (`GSM4114316` / `MS4_Sample_21`):** Present in GEO and public SRA (`SRR10248424`, `341,959` read pairs) with `25,138` nonzero counts (`6,932` genes) in `G58-21`; omitted from NCBI's matrix. Omission is consistent with NCBI's documented `> 50%` HISAT2 alignment threshold, though exact run-level alignment percentage is not published by NCBI (`[Unknown]`).
4. **Two Critical Upstream GEO/SRA Forensic QC Findings Present Identically in Both Matrices (`[Verified Fact]`):**
   - **`Sample_64..98` rRNA Wave:** `Sample_64..98` shows **6.25× higher median rRNA contamination** (`28.00%` vs. `4.48%` in `Sample_1..63`; Mann–Whitney `U = 506.0`, `p = 1.39e-5`), with sentinels tracking their index wave (`MS10_Sample_7` [`RL` in `1..63`]: `4.71%` rRNA vs. `MS5_Sample_94` [`NAWM` in `64..98`]: `28.09%` rRNA).
   - **12 Sex-Chromosome Expression Discordances & Cross-Donor Near-Duplicate Triplicate (Upstream SRA/GEO Integrity Issue):** Identical in both matrices (`12/98` author, `12/97` NCBI), including adjacent within-donor opposite-sex pairs (`MS8_Sample_30` [F] / `MS3_Sample_31` [M]; `MS7_Sample_82` [F] / `MS9_Sample_83` [M]), a cross-donor/cross-lesion Male near-duplicate triplicate (`MS10_Sample_73` [published F, `AL`], `MS1_Sample_76` [published M, `AL`], `MS2_Sample_78` [published F, `IL`], all `log2-CPM r = 0.998`), `MS10_Sample_79`, and all `5/5` samples of Control `C5` (`PDC40`, published Female) expressing 100% Male sex markers.

### Separate Matrix Suitability Verdicts
- **Author Count Matrix (`GSE138614_countMatrix.txt.gz`):** **`ACCEPT WITH RESTRICTIONS`**
- **NCBI GRCh38.p13 Count Matrix (`GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz`):** **`ACCEPT WITH RESTRICTIONS`** *(mandatory `GeneType != "rRNA"` removal prior to any normalization/QC/DE; preferred primary candidate once BIO-009 formalizes sample-level exclusion rules for the upstream rRNA-failed, sex-discordant, and near-duplicate libraries, with the author matrix retained as sensitivity cross-check).*

---

## 2. Count-Matrix Semantics & Provenance Audit

| Semantic Dimension | Author Matrix (`GSE138614_countMatrix.txt.gz`) | NCBI Matrix (`GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz`) | Epistemic Status |
| :--- | :--- | :--- | :---: |
| **Reference Genome & Annotation** | `GRCh38/hg38` (downloaded May 8, 2017 per Elkjær 2019); GENCODE/Ensembl versioned IDs (`58,196 ENSG*.v` + `45 *_PAR_Y`) | `GRCh38.p13`, **NCBI *Homo sapiens* Annotation Release `109.20190905`** (`Human.GRCh38.p13.annot.tsv.gz`, `39,376` RefSeq `GeneID`s) | `[Verified Fact]` |
| **Gene Identifier System** | Versioned Ensembl Gene IDs (e.g., `ENSG00000000003.14`), preserving 45 `*_PAR_Y` paralogs | Numeric NCBI RefSeq `GeneID` (`12,299` lack `EnsemblGeneID`, including nuclear 45S/28S/18S rRNA loci) | `[Verified Fact]` |
| **Alignment & Quantification Software** | Trimmomatic (`Q20`, `MIN:17`) → **STAR `2.5.3a`** → **`HTSeq-count` (strict mode)** (GEO SOFT `!Sample_data_processing`) | NCBI GEO automated pipeline: **HISAT2** → Subread **`featureCounts`** (GEO RNA-seq counts docs) | `[Verified Fact]` |
| **Counting Level** | Gene-level (`countMatrix.txt contains read counts for every gene (row) and every sample (column)`) | Gene-level (`featureCounts` exon-to-gene summarization) | `[Verified Fact]` |
| **Strandedness Setting** | Library kit is stranded (`TruSeq Stranded Total RNA` with Ribo-Zero); exact `HTSeq-count --stranded` flag (`yes` vs `reverse` vs `no`) is **not stated** in GEO SOFT or methods | Automated NCBI pipeline handles library layout/strandedness; exact per-run `featureCounts -s` flag is **not published** per sample | `[Unknown]` (exact CLI flags) |
| **Read vs. Fragment Semantics** | Paired-end `2 × 80 bp` libraries; `HTSeq-count` counts aligned read pairs (fragments) per gene by default, though exact invocation flags are unpublished | `featureCounts` on paired-end runs; exact `-p` / `--countReadPairs` / multi-mapping CLI flags are not published per run; empirically `Author/NCBI` median per-gene ratio on shared genes is `0.83–0.93` (consistent with same-order fragment counting, not a 2× read-vs-fragment factor) | `[Verified Fact]` + `[Hypothesis]` |
| **Multi-Mapping & Duplicates** | `HTSeq-count` discards non-unique multi-mapping reads (`NH > 1`) by default; PCR duplicate removal is not documented | `featureCounts` excludes multi-mapping reads by default; however RefSeq `rRNA` entries capture massive nuclear rRNA read totals absent from the author matrix; exact duplicate-handling flag unpublished | `[Verified Fact]` / `[Unknown]` |
| **Sample Completeness** | `98/98` GEO samples (`G58-1..G58-98`), including `G58-21` (`25,138` counts) | `97/98` GEO samples; omits **`GSM4114316`** (`MS4_Sample_21`) | `[Verified Fact]` |
| **Uniformity Across Samples** | All 98 columns are raw non-negative integers; `10` samples show severe depletion of non-rRNA counts due to Ribo-Zero failure, and `3` samples (`G58-73/76/78`) reflect upstream near-duplicate libraries | All 97 columns are raw non-negative integers; nuclear `rRNA` loci dominate `10` samples at `94.6%–98.5%` of total counts | `[Verified Fact]` |

---

## 3. Gene-Identifier Reconciliation Results

Artifact: `data/interim/geo/GSE138614/reconciliation/gene_identifier_reconciliation.json` and `gene_crosswalk_1to1.parquet`.

| Metric | Count | Rule / Provenance |
| :--- | :---: | :--- |
| Author matrix total rows | `58,241` | Verbatim raw index (`0` duplicate raw IDs) |
| Author standard versioned `ENSG*.<ver>` rows | `58,196` | Stripping `.version` yields `0` base-ID collisions |
| Author `*_PAR_Y` rows | `45` | **Excluded** from version-stripping so X and Y pseudoautosomal paralogs are never silently merged |
| NCBI count matrix & annotation rows | `39,376` | Exact 1:1 `GeneID` match with `Human.GRCh38.p13.annot.tsv.gz` |
| NCBI rows with empty `EnsemblGeneID` | `12,299` | Excluded from 1:1 intersection (includes the dominant nuclear `RNA45S/28S/18S` rRNA loci) |
| NCBI rows with duplicated/many-to-one `EnsemblGeneID` | `203` rows (`99` Ensembl IDs) | Excluded rather than silently summing or arbitrarily picking one `GeneID` |
| NCBI unique non-empty `EnsemblGeneID`s | `26,874` | Eligible 1:1 NCBI targets |
| **Strict 1:1 shared gene intersection** | **`26,178`** | Uniquely matched `author_gene_id_raw ↔ ensembl_base ↔ ncbi_gene_id` |
| Author-only non-`PAR_Y` Ensembl genes | `32,018` | Absent from NCBI Annotation Release `109.20190905` unique Ensembl map (lncRNAs, pseudogenes, GENCODE-only loci) |
| NCBI-only unique Ensembl genes | `696` | Absent from author 2017 `GRCh38` annotation |

*Note on multi-locus coordinates:* `Human.GRCh38.p13.annot.tsv.gz` contains semicolon-delimited multi-locus `ChrStart`/`ChrStop` strings (e.g., `'2691295;2691295'`); these are parsed safely as `null` rather than coerced or dropped.

---

## 4. Author `G58-*` to GEO `GSM` Sample-Identity Reconciliation

Artifacts: `candidate_sample_matching.json`, `proposed_crosswalk.csv`, and all six `98 × 97` similarity matrices (`similarity_<metric>.parquet`).

### Why Six Complementary Metrics Were Required
1. **`pearson_raw`** *(agreed on only `9/97`)*: Dominated by a handful of ultra-high-count transcripts; proves why raw linear Pearson alone fails on bulk brain RNA-seq.
2. **`spearman_raw`** *(agreed on `97/97`)*: Monotonic rank correlation invariant to high-count outliers, but inflated by shared zero ties across `26,178` genes.
3. **`pearson_log1p`** *(agreed on `95/97`)*: Compresses dynamic range while remaining sensitive to extreme library-size shifts.
4. **`pearson_log_cpm`** *(agreed on `97/97`; best `r = 0.9198–0.9696`, median `0.9651`)*: Removes library-size scaling (essential for the 8 low-count rRNA-failed libraries), but uncentered brain-tissue correlations stay compressed around `0.95–0.97` among same-donor white-matter samples (`median margin = 0.0122`).
5. **`spearman_expressed`** *(agreed on `97/97`; best `r = 0.9053–0.9430`, median `0.9370`)*: Removes zero-tie inflation by restricting to shared genes with count `>= 10` in `>= 50%` of NCBI samples (`18,223` expressed genes).
6. **`pearson_zscore_log_cpm`** *(agreed on `97/97`; best `r = 0.6887–0.9478`, median `0.9090`; **median margin `0.2956`**)*: Gene-wise `z`-scoring across samples within each matrix removes the shared human brain white-matter mean profile, isolating each sample's unique biological/individual fingerprint!

### Pre-Specified Classification Criteria & Global Assignment Outcome
- **`confirmed`**: Requires **both** direct source documentation of the column ID (`G58-*` is **not** documented in GEO SOFT/series matrix/`diff_expression_edgeR.R`) **and** unique multi-metric consensus → **`0/98`**.
- **`strongly_supported`**: Unique global 1:1 Hungarian assignment + `>= 4/6` metric consensus + `pearson_log_cpm >= 0.90` + `pearson_zscore_log_cpm >= 0.65` + `margin_zscore_log_cpm >= 0.05` → **`94/98`** (`z`-score margins `0.0899`–`0.5550`).
- **`ambiguous`**: Fails strict separation/uniqueness gates despite high correlation → **`3/98`** (`G58-73`, `G58-76`, `G58-78`, with `z`-score margins `0.0123`–`0.0140` caused by the underlying near-duplicate NCBI triplicate `GSM4114368`/`GSM4114371`/`GSM4114373` at within-NCBI `z_r = 0.980–0.983`).
- **`unresolved`**: Proposed counterpart absent from NCBI (`GSM4114316`) or correlation below floor → **`1/98`** (`G58-21`: best available NCBI match `GSM4114373` has `z_r = 0.2629`, `log2-CPM r = 0.7218`, unassigned by Hungarian 1:1 matching).
- **`contradicted`**: **`0/98`** (zero sample swaps between the author matrix and NCBI matrix relative to positional `1..98` order).

---

## 5. Forensic Audit of All Nine Anomalous Columns (and Full-Cohort rRNA Profile)

Artifacts: `nine_sample_anomaly_audit.json`, `nine_sample_anomaly_table.csv`, `rrna_contamination_audit.json`, `ncbi_rrna_profile.csv`.

| Author Col | Matched GSM (`Class`) | Donor / Lesion | SRA Spots | Author Total (All) | NCBI Total (All) | Ratio (All) | Ratio (Shared 1:1) | NCBI `% rRNA` | NCBI `% Coding` | `log2-CPM r` | `spExpr r` | Overlap vs. Isolated Med. Ratio |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `G58-21` | *Omitted* (`unresolved`) | `MS4` / `CA` | `341,959` | `25,138` | *None* | `N/A` | `N/A` | `N/A` | `N/A` | `N/A` | `N/A` | `N/A` |
| `G58-27` | `GSM4114322` (`strongly_supported`) | `MS3` / `NAWM` | `69,996,266` | `447,700` | `58,080,716` | `0.0077` | `0.6819` | **`97.80%`** | `1.01%` | `0.9525` | `0.9323` | `0.895` vs `0.933` |
| `G58-29` | `GSM4114324` (`strongly_supported`) | `MS4` / `CA` | `55,253,760` | `335,656` | `40,483,087` | `0.0083` | `0.6564` | **`96.65%`** | `1.60%` | `0.9430` | `0.9190` | `0.818` vs `0.852` |
| `G58-38` | `GSM4114333` (`strongly_supported`) | `MS6` / `CA` | `90,448,820` | `417,778` | `73,925,164` | `0.0057` | `0.5797` | **`97.72%`** | `0.79%` | `0.9424` | `0.9162` | `0.875` vs `0.909` |
| `G58-79` | `GSM4114374` (`strongly_supported`) | `MS10` / `AL` | `84,826,755` | `95,910` | `71,471,519` | `0.0013` | `0.3497` | **`98.30%`** | `0.26%` | `0.9198` | `0.9053` | `0.905` vs `0.929` |
| `G58-80` | `GSM4114375` (`strongly_supported`) | `MS2` / `IL` | `80,950,883` | `788,780` | `65,713,614` | `0.0120` | `0.7452` | **`97.22%`** | `1.56%` | `0.9571` | `0.9350` | `0.886` vs `0.929` |
| `G58-81` | `GSM4114376` (`strongly_supported`) | `MS3` / `RL` | `48,317,412` | `257,355` | `38,036,072` | `0.0068` | `0.6591` | **`97.93%`** | `0.92%` | `0.9418` | `0.9239` | `0.889` vs `0.923` |
| `G58-82` | `GSM4114377` (`strongly_supported`) | `MS7` / `RL` | `49,132,286` | `324,339` | `38,919,083` | `0.0083` | `0.6940` | **`97.95%`** | `1.00%` | `0.9420` | `0.9200` | `0.890` vs `0.929` |
| `G58-83` | `GSM4114378` (`strongly_supported`) | `MS9` / `IL` | `87,944,623` | `156,084` | `72,054,296` | `0.0022` | `0.4424` | **`98.53%`** | `0.37%` | `0.9292` | `0.9146` | `0.896` vs `0.919` |
| *Baseline (89 normal)* | *89 GSMs* | *Cohort* | *—* | *—* | *—* | *—* | *med `0.8292`* | *med `5.68%`* | *med `76.32%`* | *med `0.9653`* | *—* | *`0.868` vs `0.930`* |

### Hypothesis Elimination Summary
- **Confirmed mechanism (`[Verified Fact]`):** Severe Ribo-Zero rRNA depletion failure (`96.65%–98.53%` of NCBI counted reads on `RNA45SN1/3/4/5`, `RNA28SN3/4`, `RNA18SN1/5`, leaving `0.26%–1.60%` protein-coding reads) combined with RefSeq vs. Ensembl rRNA annotation inclusion. Two additional samples (`G58-37` / `GSM4114332` at `95.06%` rRNA and `G58-77` / `GSM4114372` at `94.63%` rRNA) also exceed `90%` rRNA (`10/97` total `> 90%`, `16/97` total `> 50%`).
- **Ruled out (`[Verified Fact]`):**
  - *Sample crosswalk error:* Ruled out (`log2-CPM r = 0.920–0.957`, `z`-score margins `0.15–0.44`, unique 1:1 match).
  - *Strandedness inversion:* Ruled out (opposite-strand overlapping gene median ratios `0.82–0.90` match isolated non-overlapping gene ratios `0.85–0.93`, identical to the 89-sample baseline `0.87` vs `0.93`).
  - *Truncated/corrupted author file:* Ruled out (author counts accurately mirror NCBI non-rRNA gene counts across all `26,178` shared loci).

---

## 6. Investigation of Missing NCBI Sample (`GSM4114316` / `MS4_Sample_21`)

Artifact: `missing_sample_investigation.json`.

- **GEO & SRA Presence (`[Verified Fact]`):** Present in GEO SOFT/series matrix (`MS4`, `Chronic active (CA)`) and public SRA (`SRX6966477` / `SRR10248424`, `341,959` paired-end `2 × 80 bp` spots — `182×` below the `62.1M` cohort median).
- **Author Matrix Presence (`[Verified Fact]`):** Candidate column `G58-21` contains nonzero integer counts (`25,138` total counts across `6,932` nonzero genes, max single-gene count `786`, representing `~7.4%` of SRA read pairs). Its crosswalk to `GSM4114316` remains **`unresolved`** because no NCBI counterpart exists to verify it.
- **NCBI Omission Rule (`[Verified Fact]` / `[Unknown]`):** Official NCBI GEO RNA-seq counts documentation specifies that SRA runs must achieve **`> 50%` genome alignment rate with HISAT2** to be carried forward into `featureCounts` matrices. Omission of `GSM4114316` is consistent with this alignment/QC gate, but NCBI does not publish per-run HISAT2 alignment percentages for omitted samples, so the exact exclusion reason remains `[Unknown]` without aligning raw FASTQs.
- **Analytical Disposition:** Even if retained in the author matrix, `25,138` total counts (`6,932` nonzero genes) with unresolved identity cannot support reliable gene-level inference. Excluding it removes 1 of 5 `CA` samples from donor `MS4` without losing donor `MS4` (`4` `CA` + `2` `AL` + `1` `IL` + `2` `NAWM` remain; though `MS4_Sample_29` is also `96.65%` rRNA). No automatic removal is performed in BIO-008.

---

## 7. Matrix-Level Structural Comparison

Artifact: `matrix_level_comparison.json`.

| Property | Author Matrix (`GSE138614_countMatrix.txt.gz`) | NCBI Matrix (`GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz`) |
| :--- | :--- | :--- |
| **Dimensions** | `58,241 × 98` | `39,376 × 97` |
| **Duplicates (Genes / Samples)** | `0` / `0` | `0` / `0` |
| **Non-Negative Integers** | Yes (`0` to `7,192,799`) | Yes (`0` to `11,398,347`) |
| **Zero Rows / Zero Cols** | `4,685` / `0` | `578` / `0` |
| **Library Size (Min / Med / Max)** | `25,138` / `19,359,011` / `110,298,155` | `8,043,270` / `33,535,070` / `157,498,306` *(raw incl. rRNA)* |
| **Nonzero Genes (Min / Med / Max)** | `6,932` / `32,124` / `44,779` | `22,202` / `30,305` / `34,727` |
| **Samples `< 1M` Total Counts** | `9` (`G58-21` + 8 rRNA-failed samples) | `0` raw (`4` samples `< 1M` non-rRNA; `10` samples `> 90%` rRNA) |
| **Sample Identity System** | Undocumented `G58-1..98` (`94` strongly supported, `3` ambiguous, `1` unresolved) | Direct GEO `GSM` accessions (`97/97` confirmed; `GSM4114316` omitted) |
| **Cross-Matrix Reconciliation** | Reconcilable across `26,178` 1:1 shared genes (`median log2-CPM r = 0.965`, `median ratio = 0.829`) | Exact numerical equality not expected due to `STAR+HTSeq` (GENCODE 2017) vs `HISAT2+featureCounts` (RefSeq 109.20190905) |

---

## 8. Descriptive Technical QC, Batch Evidence & Upstream Sample-Identity Flags

Artifacts: `descriptive_qc_summary.json`, `rrna_contamination_audit.json`, `sample_identity_qc_flags.json`, `ncbi_sample_qc.csv`, `ncbi_non_rrna_sample_qc.csv`, `author_sample_qc.csv`.

### 8.1 `Sample_1..63` vs. `Sample_64..98` Boundary & Sentinel Assessment
Original source ordering (`1..98`) was preserved verbatim; zero `sva`, batch correction, or sample removal was applied.

- **Observed Technical Wave in rRNA Contamination (`[Verified Fact]`):**
  - `Sample_1..63` (`n = 62` in NCBI): median **`4.48%`** rRNA (mean `13.69%`, range `0.89%–97.80%`).
  - `Sample_64..98` (`n = 35` in NCBI): median **`28.00%`** rRNA (mean `35.86%`, range `1.26%–98.53%`) — **6.25× higher median rRNA** (`Mann–Whitney U = 506.0`, `p = 1.39e-5`).
  - **Sentinels track their index wave:** `MS10_Sample_7` (`RL` in `1..63`) has **`4.71%`** rRNA (whereas the `4` `RL` samples in `64..98` have `26.5%–98.0%`, median `86.4%`!), and `MS5_Sample_94` (`NAWM` in `64..98`) has **`28.09%`** rRNA (vs. `NAWM` median `6.88%` overall).
- **Observed Clustering in Descriptive PCA (`log2(CPM + 1)`, top 2,000 HVGs):**
  - **Raw NCBI (97 GSMs, incl. rRNA):** `PC1` explains **`82.32%`** of all variance (driven by rRNA-inflated library-size denominator collapse; `spearman r` with `log10_libsize = 0.550`, `p = 5.27e-9`, `wave64_98 r = 0.301`, `p = 0.0028`).
  - **NCBI Excluding `GeneType == "rRNA"` (`39,337` genes):** `PC1` drops from `82.3%` to **`26.08%`** (matching Author 98-col `PC1 = 23.22%`!), still strongly anchored at the positive extreme by the ultra-low-non-rRNA rRNA-failed samples (`GSM4114374` [`G58-79`], `GSM4114378` [`G58-83`], `GSM4114333` [`G58-38`], `GSM4114376` [`G58-81`]; `wave64_98 r = 0.304`, `p = 0.0025`). `PC3` (`13.31%` var; Author `PC3 = 13.40%`) associates strongly with `wave64_98` (`r = 0.535`, `p = 1.60e-8`), `geo_donor_id` (`eta² = 0.659`), and `lesion_code` (`eta² = 0.513`).
- **Epistemic Classification:**
  - *Observed clustering:* Strong separation of `Sample_64..98` on `% rRNA` (`p = 1.39e-5`), non-rRNA `PC1` (`p = 0.0025`), and `PC3` (`p = 1.60e-8`).
  - *Hypothesized batch effect:* Elevated Ribo-Zero depletion failure in `Sample_64..98` (tracking sentinel index wave `MS10_Sample_7` = `4.71%` vs. `MS5_Sample_94` = `28.09%`) is strongly consistent with an upstream library-prep / Ribo-Zero batch wave across `1..63` vs. `64..98`.
  - *Confirmed technical batch:* **Not fully separable from lesion biology** on `PC3` without flow-cell/library-batch metadata because `AL`/`IL`/`RL` reside almost exclusively in `64..98` while `WM`/`NAWM`/`CA` reside in `1..63`.

### 8.2 Critical Upstream Sample-Identity Anomalies (Identical in Both Matrices)
Auditing `XIST` vs. Y-chromosome (`UTY`, `DDX3Y`, `KDM5D`, `RPS4Y1`) counts and within-NCBI sample correlations (`sample_identity_qc_flags.json`) uncovered **12 sex-discordant samples (`12/98` author, `12/97` NCBI — 100% identical across both matrices, proving upstream SRA/GEO origin)** and **1 cross-donor/cross-lesion near-duplicate Male triplicate**:

1. **Cross-Donor, Cross-Sex, Cross-Lesion Near-Duplicate Male Triplicate (`log2-CPM r = 0.998`, `z`-score `r = 0.980–0.983`):**
   - `GSM4114368` (`MS10_Sample_73`, published **Female**, `AL`, `122.0M` SRA spots) — `NCBI XIST = 461, Y = 21,378` (**Male**)
   - `GSM4114371` (`MS1_Sample_76`, published **Male**, `AL`, `301.5M` SRA spots) — `NCBI XIST = 1,118, Y = 52,810` (**Male**)
   - `GSM4114373` (`MS2_Sample_78`, published **Female**, `IL`, `297.1M` SRA spots) — `NCBI XIST = 1,064, Y = 47,804` (**Male**)
   - *Next closest sample in the entire 97-sample cohort to any of these three has `z_r = 0.53` (whereas genuine same-donor biopsies peak at `z_r = 0.85–0.89`).* This strongly indicates an upstream library duplication / cross-sample resequencing contamination error in the deposited SRA runs.
2. **Adjacent Opposite-Sex Within-Donor Pairs (Strong Swap Signatures):**
   - `GSM4114325` (`MS8_Sample_30`, `NAWM`, published **Male**, 8/9 `MS8` samples Male) expresses **Female** (`NCBI XIST = 42,430, Y = 1`) **immediately adjacent** to `GSM4114326` (`MS3_Sample_31`, `NAWM`, published **Female**, 8/9 `MS3` samples Female) which expresses **Male** (`NCBI XIST = 47, Y = 12,485`).
   - `GSM4114377` (`MS7_Sample_82`, `RL`, published **Male**, `97.95%` rRNA) expresses **Female** (`NCBI XIST = 683, Y = 26`) **immediately adjacent** to `GSM4114378` (`MS9_Sample_83`, `IL`, published **Female**, `98.53%` rRNA) which expresses **Male** (`NCBI XIST = 5, Y = 55`).
   - `GSM4114374` (`MS10_Sample_79`, `AL`, published **Female**, `98.30%` rRNA) also shows `NCBI XIST = 2, Y = 42` (ultra-low non-rRNA depth).
3. **Whole-Donor Sex Contradiction on Control `C5` (`PDC40`, All `5/5` Samples):**
   - `GSM4114303`, `GSM4114305`, `GSM4114308`, `GSM4114320`, `GSM4114328` (`C5_Sample_8, 10, 13, 25, 33`) are published as **Female (`PDC40`, ovarian cancer)**, yet **all `5/5` samples express 100% Male sex markers** (`NCBI Y = 6,270–10,915`, `XIST = 7–31`). This directly flags the `C5 -> PDC40` crosswalk (and its assumed overlap with `GSE279181:CO40`/`PDCO40`) for owner review!

### 8.3 Impact on the BIO-003 Paired Exploratory Comparison (`N = 7` Paired PMS Donors)
Without removing any sample in BIO-008, we audited how these flags intersect the `7` paired PMS donors (`MS1, MS3, MS4, MS5, MS6, MS8, MS9`): **all `7/7` paired PMS donors retain clean paired `NAWM` and focal lesion samples** (`18` clean `NAWM` + `31` clean focal lesion = `49/59` samples clean; `10` samples flagged across `6` donors, `0` donors lost).

---

## 9. Matrix Suitability Decisions

| Criterion | Author Matrix (`GSE138614_countMatrix.txt.gz`) | NCBI Matrix (`GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz`) |
| :--- | :--- | :--- |
| **Sample Identity Confidence** | Undocumented `G58-*` (`94` strongly supported, `3` ambiguous, `1` unresolved; `0` confirmed in GEO metadata) | Direct GEO `GSM` headers (`97/97` confirmed directly) |
| **Gene Identifier Integrity** | `58,241` Ensembl IDs (`45 *_PAR_Y` kept distinct, `0` duplicates); older 2017 GENCODE build | `39,376` RefSeq `GeneID`s matching `Human.GRCh38.p13.annot.tsv.gz` (`109.20190905`); requires explicit `rRNA` filtering |
| **Count Semantics** | Raw integer `STAR + HTSeq-count` (excludes unmapped nuclear rRNA loci; exact strand flag unpublished) | Raw integer `HISAT2 + featureCounts` (includes nuclear rRNA loci, enabling direct `% rRNA` QC) |
| **Sample Completeness** | `98/98` (retains 25k-count `G58-21`) | `97/98` (omits `GSM4114316`) |
| **Extreme Sample Anomalies** | Shares all 10 `>90%` rRNA failures + 12 sex-discordant / near-duplicate SRA samples | Shares all 10 `>90%` rRNA failures + 12 sex-discordant / near-duplicate SRA samples |
| **BIO-005 Compatibility** | Compatible as sensitivity cross-check once exclusion policy & `G58-*` provenance are governed | Compatible as primary candidate **only** after mandatory `GeneType != "rRNA"` removal + formal BIO-009 QC exclusion policy |
| **Decision** | **`ACCEPT WITH RESTRICTIONS`** | **`ACCEPT WITH RESTRICTIONS`** |

---

## 10. Generated Provenance Artifacts

All derived files reside strictly under `data/interim/geo/GSE138614/reconciliation/` (gitignored; zero changes under `data/raw/`):

- `reconciliation_summary.json` — Master machine-readable summary with full SHA-256 provenance
- `gene_identifier_reconciliation.json` & `gene_crosswalk_1to1.parquet` (`26,178` strict 1:1 genes)
- `candidate_sample_matching.json`, `proposed_crosswalk.csv`, and `similarity_{pearson_raw,spearman_raw,pearson_log1p,pearson_log_cpm,spearman_expressed,pearson_zscore_log_cpm}.parquet`
- `nine_sample_anomaly_audit.json` & `nine_sample_anomaly_table.csv`
- `missing_sample_investigation.json`
- `matrix_level_comparison.json`
- `rrna_contamination_audit.json` & `ncbi_rrna_profile.csv`
- `sample_identity_qc_flags.json`
- `descriptive_qc_summary.json`, `ncbi_sample_qc.csv`, `ncbi_non_rrna_sample_qc.csv`, `author_sample_qc.csv`

---

## 11. Exact Commands to Reproduce Reconciliation & Verify Integrity (PowerShell)

```powershell
# 1. Verify raw BIO-007 files remain unchanged
uv run python scripts/acquire_gse138614.py --verify-only

# 2. Re-run forensic matrix reconciliation, anomaly audit, and descriptive QC
uv run python scripts/reconcile_gse138614.py

# 3. Run full offline test suite (environment + acquisition + reconciliation) and Ruff checks
uv run pytest -v
uv run ruff check src tests scripts
uv run ruff format --check src tests scripts
```
