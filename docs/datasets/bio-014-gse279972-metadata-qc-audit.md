# BIO-014 — GSE279972 Acquisition-Readiness & Scientific-Governance Audit

- **Ticket**: `BIO-014` — `GSE279972` Acquisition-Readiness & Scientific-Governance Audit
- **Candidate Dataset**: **`GSE279972`** (*van der Vliet et al., 2026, Nature Neuroscience*; `DOI: 10.1038/s41593-026-02302-3`; `PMID: 42168651`; `PMCID: PMC13337515`)
- **Audit Date**: `2026-12-21`
- **Audit Scope**: **Read-only metadata and scientific-governance audit.** No expression matrices (`GSE279972_RAW.tar`, `*.count.txt.gz`), sequencing reads/FASTQs, `.h5ad`, `.rds`, or Zenodo archives were downloaded; no differential expression, enrichment, or biological scoring was run.
- **Companion Deliverables**:
  - Sample reconciliation CSV (`109` rows × `49` columns): [`docs/datasets/bio-014-gse279972-sample-reconciliation.csv`](./bio-014-gse279972-sample-reconciliation.csv)
  - Inactive QC policy proposal YAML (`activated: false`): [`docs/datasets/bio-014-gse279972-qc-policy-proposal.yaml`](./bio-014-gse279972-qc-policy-proposal.yaml)
- **Upstream Project Context**:
  - [`docs/datasets/bio-013-independent-cohort-assessment.md`](./bio-013-independent-cohort-assessment.md) · [`docs/datasets/bio-013-candidate-inventory.csv`](./bio-013-candidate-inventory.csv)
  - [`docs/analysis/bio-012-integrated-evidence-synthesis.md`](../analysis/bio-012-integrated-evidence-synthesis.md)
  - [`docs/analysis/statistical-analysis-plan.md`](../analysis/statistical-analysis-plan.md)
  - [`docs/architecture/data-model-and-provenance.md`](../architecture/data-model-and-provenance.md)
  - [`docs/datasets/gse138614-final-qc-governance-proposal.md`](./gse138614-final-qc-governance-proposal.md)

> **Epistemic Labeling Convention**: Claims are explicitly labeled **`[Verified Fact]`** (directly confirmed from official GEO/SRA/BioSample XML, PMC13337515, MOESM1/2/3/8), **`[Interpretation]`** (methodological, statistical, or inferred derivation from verified metadata), **`[Recommendation]`** (proposed governance decision awaiting owner review), or **`[Unknown]`** (unresolvable without direct expression/read inspection or an external biobank crosswalk).

> **Strict Independence Terminology**: This audit keeps four concepts distinct: (1) **UKMSTB-independent provenance** (`GSE279972` is `100%` Netherlands Brain Bank, `NBB`), (2) **donor-level independence** (`0` confirmed/probable/unresolved overlaps with all `27` unique UKMSTB project donors across `GSE138614 ∪ GSE279181 ∪ GSE279180`), (3) **within-cohort sensitivity analysis** (e.g., RQN tiers, batch/periventricular restrictions, equal-sample weighting), and (4) **external replication** (**none achieved yet** — `GSE279972` cannot be described as having replicated or validated any `BIO-012` finding prior to data acquisition and pre-specified testing).

---

## 1. Executive Summary & Acquisition-Readiness Verdict

**Verdict: `ACQUISITION-READY WITH GOVERNANCE CONDITIONS — PENDING OWNER APPROVAL` `[Recommendation]`**

`GSE279972` is sufficiently characterized at the metadata level to proceed to a narrowly scoped **count-matrix acquisition and Phase 1 QC ticket (`BIO-015`: `GSE279972_RAW.tar`, `43.4 MB`)** once the owner approves the inactive governance gates in Section 7. It is **not** ready for direct differential expression or replication claims without first resolving five post-acquisition checks on the actual count matrix (exact `4` `< 2M` dropped sample IDs, rRNA% / depletion-chemistry verification, `HTSeq -s` strandedness & `IGHV*`/`IGKV*` retention, `XIST`/chrY sex concordance, and `105379-001` vs. `105379-002` batch magnitude).

Key verified highlights:
- **True UKMSTB independence `[Verified Fact]`**: `38` unique `NBB` donors (`28` clinician-confirmed **`SPMS`**, `10` non-demented controls); `0` donor overlaps with `GSE138614`, `GSE279181`, or `GSE279180`. Overlap with fellow NBB cohort **`GSE283092`** remains **`Unresolved`**, so those two cohorts may **not** be treated as independent replications of one another.
- **Primary paired contrast verified `[Verified Fact]`**: **`26` paired MS donors** (`91` samples: `57` focal + `34` `PLWM`; **`26/26` have ≥1 same-block `Focal + PLWM` pair**). Note that `PLWM` is *adjacent* to lesions (`5/34` `foamy`, `14/34` `non_foamy`, `15/34` blank morphology), differing anatomically from distant `NAWM` (`8` samples, `6` paired `Focal + NAWM` donors).
- **Exact `110 → 109 → 105` reconciliation `[Verified Fact]` + `[Unknown]`**: `MOESM8_ESM.xlsx` has `110` rows (`ID - 106` omitted from GEO/SRA); GEO/SRA hold `109` paired-end libraries (`138` `SRR` runs); publication Table 1 retains `105` RNA-seq samples (`-2 IL`, `-2 RL`) after excluding **`4` samples with HTSeq library size `< 2 million`** (`MOESM1_ESM.pdf` p. 22; `MOESM2_ESM.pdf` p. 2). The **exact `4` sample IDs** are **`[Unknown]`** until count-matrix inspection.
- **Newly uncovered inferred batch split `[Verified Fact]` + `[Interpretation]`**: GEO titles (`GS_ID`) split into **`105379-001` (`99` samples, `36` donors)** and **`105379-002` (`10` samples, `7` donors)**, splitting **`5` MS donors** (`MS07`, `MS19`, `MS20`, `MS27`, `MS28`) across inferred sequencing batches — directly affecting `MS07`/`MS20` `Focal+PLWM` pairs and `MS19`/`MS28` `Focal+NAWM` pairs.
- **All `9` `RQN < 3.0` samples audited `[Verified Fact]`**: Every single one (`RQN 1.9–2.9`) belongs to the `26`-donor primary `Focal + PLWM` cohort and has deep raw SRA sequencing (`30.11M–46.25M` paired-end spots). Applying a blanket `RQN >= 3.0` cutoff drops `MS04` and `MS11` (`24` paired donors), and combining `RQN >= 3.0` with `RNA_conc >= 1.0 ng/µL` also drops `MS28` (`23` paired donors). **No universal RQN cutoff is recommended.**
- **Chemistry boundary `[Verified Fact]` + `[Unknown]`**: `NEBNext Ultra II Directional RNA Library Prep Kit for Illumina` (`GenomeScan`, Leiden), `NovaSeq 6000` `2 × 151 bp` paired-end, `HISAT2` (`GRCh38.p13`) + `HTSeq v2.0.2`. Described explicitly as **"total RNA-seq"** (`total RNA`), making rRNA depletion probable **`[Interpretation]`**, **but neither the specific depletion/poly-A module nor the `HTSeq -s` strandedness flag is documented** **`[Unknown]`**.
- **No external replication claimed**: Zero expression values have been inspected.

---

## 2. Authoritative Provenance & Sample/Donor Reconciliation

### 2.1 Primary Authoritative Sources Inspected (Metadata Only)

| Resource | Identifier / Reference | Direct URL | Verification Scope |
|---|---|---|---|
| **NCBI GEO Series** | `GSE279972` (`GPL24676`) | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279972 | Full series header + all `109` GSM SOFT full records (`view=full`); submitted `2024-10-21`, public `2026-04-01`, updated `2026-08-21` |
| **NCBI BioProject / SRA** | `PRJNA1175643` | https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1175643 | All `109` `SRX*` XML packages / `138` `SRR*` runs (`is_public="true"`, layout, spots, bases) |
| **NCBI Automated Counts Check** | `GSE279972_raw_counts_GRCh38.p13_NCBI.tsv.gz` | https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE279972&format=file&file=GSE279972_raw_counts_GRCh38.p13_NCBI.tsv.gz | HTTP `HEAD` only → **`404 Not Found`** (not yet generated by NCBI) |
| **Primary Publication** | `PMID: 42168651` / `PMCID: PMC13337515` | https://pmc.ncbi.nlm.nih.gov/articles/PMC13337515/ | Full XML Methods, Table 1, supplementary file index |
| **Supplementary Info PDF** | `41593_2026_2302_MOESM1_ESM.pdf` (`25` pp.) | https://static-content.springer.com/esm/art%3A10.1038%2Fs41593-026-02302-3/MediaObjects/41593_2026_2302_MOESM1_ESM.pdf | Read in memory; p. 22 RNA-seq `< 2M` exclusion & `61,541 → 16,652` IgV filtering |
| **Reporting Summary PDF** | `41593_2026_2302_MOESM2_ESM.pdf` (`4` pp.) | https://static-content.springer.com/esm/art%3A10.1038%2Fs41593-026-02302-3/MediaObjects/41593_2026_2302_MOESM2_ESM.pdf | Read in memory; p. 2 `28 SPMS / 10 CTRL`, `4` low-library-size exclusions, ethics/randomization |
| **Supplementary Tables** | `41593_2026_2302_MOESM3_ESM.xlsx` (`5` sheets) | https://static-content.springer.com/esm/art%3A10.1038%2Fs41593-026-02302-3/MediaObjects/41593_2026_2302_MOESM3_ESM.xlsx | Inspected in memory (`Table_S1_reported_lipids`..`Table_S4_GO_and_KEGG_enrichment`; confirms NO donor subtype/sample QC tables inside) |
| **Source Data Ext. Data Fig. 1** | `41593_2026_2302_MOESM8_ESM.xlsx` (`2` sheets) | https://static-content.springer.com/esm/art%3A10.1038%2Fs41593-026-02302-3/MediaObjects/41593_2026_2302_MOESM8_ESM.xlsx | Parsed in memory; `Extended Data Fig. 1a` (`110` sample rows, `37` cols) & `1d` (microglia histology) |
| **Companion Omics / Code** | `PXD056856`, `PXD056899`, Zenodo `10.5281/zenodo.17735822` | https://doi.org/10.5281/zenodo.17735822 | Recorded provenance only; **not downloaded** |

*(Note: `MOESM4–7` and `MOESM9` are small statistical source-data tables for Figs. 2/3/4/6 and Ext. Data Fig. 10, verified by caption/size metadata only; not required for RNA-seq sample reconciliation.)*

### 2.2 Hierarchical Unit Accounting & `38`-Donor Demographics `[Verified Fact]`

| Hierarchical Unit | Count | Verified Detail |
|---|---:|---|
| **Unique human donors** | **`38`** | **`28` clinician-confirmed SPMS** (`MS01`–`MS28`; `0` PPMS, `0` RRMS) + **`10` non-demented controls** (`CT01`–`CT10`). **`0` internal metadata inconsistencies** per donor ID; **`0` duplicate donor signatures** across distinct IDs (`diag, sex, age, pmd, pH, brain weight`). |
| **Unique tissue blocks** | **`52`** | `NHB01`–`NHB52` (incl. `NHB30.1`). **`0` blocks span `> 1` donor**. Among MS donors: `17` have `1` block, `9` have `2`, `1` (`MS15`) has `3`, `1` (`MS19`) has `4`. All `10` controls have `1` block. |
| **MOESM8 metadata rows** | **`110`** | `ID - 001` through `ID - 110`. Match to Publication Table 1 `"Total"` row (`110/38`). |
| **GEO GSMs / SRA Experiments (`SRX`)** | **`109`** | `GSM8584367`–`GSM8584475`. Exact **1:1** match to `MOESM8` via `Unifying_code` & `GS_ID` (`0` mismatches on `GS_ID`, `sample code`, `lesion type`). Sole missing row: **`ID - 106`**. |
| **SRA Sequencing Runs (`SRR`)** | **`138`** | All `is_public="true"`, `PAIRED`, `302.0` bases/spot (`2 × 151 bp`). Distribution: **`82` 1-run**, **`25` 2-run**, **`2` 3-run** (`GSM8584374`, `GSM8584389`). GSM summed depth: `30.04M–49.17M` raw pairs; individual run floor: `60,662` pairs (minor top-up lane `SRR31061047` on `GSM8584446`, paired with `29.98M` primary lane `SRR31061046`). |
| **Publication Table 1 RNA-seq** | **`105`** | `38` donors retained; `4` samples dropped for HTSeq assigned library size `< 2,000,000` (`MOESM1` p. 22). |

**Donor Demographics Summary (`MOESM8_ESM.xlsx`, unique donors) `[Verified Fact]`:**

| Group | `N` Donors | Sex (`F/M`) | Age, y: Mean (Med, Range) | PMD, h: Mean (Range) | CSF pH: Mean (`n`, Range) | Storage, y: Mean (Range) |
|---|---:|---:|---|---|---|---|
| **All MS (`SPMS`)** | `28` | `14 / 14` | `59.25` (`57.0`, `39–95`) | `8.79` (`6.42–10.83`) | `6.39` (`27`, `5.78–6.88`) | `9.18` (`5–21`) |
| **Paired `Focal+PLWM` MS** | `26` | `12 / 14` | `58.96` (`56.0`, `39–95`) | `8.83` (`6.58–10.83`) | `6.35` (`25`, `5.78–6.81`) | `9.35` (`5–21`) |
| **Controls (`CWM`)** | `10` | `5 / 5` | **`77.80`** (`79.0`, `71–87`) | `8.62` (`6.25–11.50`) | `6.47` (`8`, `6.30–6.81`) | **`16.50`** (`4–28`) |

*(Note: **3 donors have missing CSF pH**: `CT07`, `CT09`, `MS26`. Controls are **`18.55 years older`** and stored **`7.32 years longer`** on average than MS donors, confirming severe confounding for the secondary `MS vs. CWM` contrast. Note also the minor rounding discrepancy between `PMC13337515`/`MOESM2` text PMD [`6.5–11.5 h`] vs. `MOESM8` exact values [`6.25–11.50 h`].)*

### 2.3 Complete Tissue-Class Reconciliation (`110` vs. `109` vs. `105`) `[Verified Fact]`

| Tissue / Lesion Class (`Lesion_type_9`) | Canonical State / Stage | `MOESM8` (Samples / Donors) | GEO `GSE279972` (Samples / Donors) | Table 1 RNA-seq (Samples / Donors) | Δ (`GEO − Table 1`) | Periventricular (`Ventricle=1`) | `RQN < 3.0` | `RNA_conc < 1.0` |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **`CWM`** | `CWM` / `none_control` | `10 / 10` | `10 / 10` | `10 / 10` | `0 / 0` | `0` | `0` | `1` |
| **`NAWM`** | `NAWM` / `none_nawm` | `8 / 8` | `8 / 8` | `8 / 8` | `0 / 0` | `0` | `0` | `0` |
| **`PLWM`** | `PLWM` / `none_plwm` | `34 / 26` | `34 / 26` | `34 / 26` | `0 / 0` | `1` | `2` | `0` |
| **`2.1_2.2`** (`AL` nonfoamy) | `Focal_Lesion` / `AL_nonfoamy` | `8 / 7` | `8 / 7` | `8 / 7` | `0 / 0` | `1` | `0` | `0` |
| **`2.3`** (`AL` foamy) | `Focal_Lesion` / `AL_foamy` | `8 / 8` | **`7 / 7`** *(excl. `ID-106`)* | `7 / 7` | `0 / 0` | `0` | `1` | `0` |
| **`3.1_3.2`** (`ML` nonfoamy) | `Focal_Lesion` / `ML_nonfoamy` | `10 / 9` | `10 / 9` | `10 / 9` | `0 / 0` | `2` | `2` | `0` |
| **`3.3`** (`ML` foamy) | `Focal_Lesion` / `ML_foamy` | `10 / 7` | `10 / 7` | `10 / 7` | `0 / 0` | `0` | `1` | `0` |
| **`4`** (`IL` inactive) | `Focal_Lesion` / `IL` | `8 / 7` | **`8 / 7`** | **`6 / 6`** | **`−2 / −1`** | `1` | `1` | `2` |
| **`6`** (`RL` remyelinated) | `Focal_Lesion` / `RL` | `14 / 10` | **`14 / 10`** | **`12 / 9`** | **`−2 / −1`** | `3` | `2` | `3` |
| **Total** | — | **`110 / 38`** | **`109 / 38`** | **`105 / 38`** | **`−4 / 0`** | **`8`** | **`9`** | **`6`** |

#### Exact `110 → 109` Discrepancy (`ID - 106`) `[Verified Fact]`
- **`ID - 106`** (`sample_RNAseq = DV044 - 110`, donor `MS01`, block `NHB48`, `2.3` AL foamy) has blank `GS_ID`, `RQN`, `RNA_conc`, and `Sample_for_each_analysis = 0`, while proteomics (`DV040 - 111`) and ABPP (`DV039 - 111`) are populated. It was **never submitted to GEO/SRA** (likely RNA extraction/library failure before sequencing `[Interpretation]`).

#### Exact `109 → 105` Discrepancy (`−2 IL`, `−2 RL`) `[Verified Fact]` + `[Unknown]`
- **Documented cause `[Verified Fact]`**: Both `MOESM1_ESM.pdf` (p. 22) and `MOESM2_ESM.pdf` (p. 2) state explicitly: *"Samples with library sizes `< 2 million` were excluded. ... These criteria led to the exclusion of four samples, leaving 105 samples for subsequent analysis."*
- **Mathematical constraints & unverified suspects `[Unknown]`**: Because inspecting count files is prohibited in `BIO-014`, the **exact four dropped sample IDs cannot be confirmed pre-acquisition**. None of the `22` `IL`/`RL` rows are marked confirmed-excluded in [`bio-014-gse279972-sample-reconciliation.csv`](./bio-014-gse279972-sample-reconciliation.csv).
  - **`IL (4)` (`8/7 → 6/6`, `−2` samples, `−1` donor)**: `MS12` is the **only** donor with `2` `IL` samples (`ID - 097`, `ID - 100`). Therefore, **one** dropped `IL` **must** come from `MS12`, and **one** **must** be the sole `IL` of one donor in `{MS02, MS05, MS15, MS20, MS26, MS28}`. Unverified candidates with `S_each = 0` / low `RNA_conc`: `ID - 062` (`MS28`, `0.1507 ng/µL`), `ID - 089` (`MS05`, `0.7596 ng/µL`), `ID - 097` (`MS12`, `1.0758 ng/µL`), `ID - 100` (`MS12`, `RQN 2.6`, `3.4706 ng/µL`). *(Note: `ID - 062`, `ID - 089`, `ID - 097`, and `ID - 100` are also the exact four `IL` rows with `Sample_for_each_analysis = 0`.)*
  - **`RL (6)` (`14/10 → 12/9`, `−2` samples, `−1` donor)**: **One** dropped `RL` **must** come from a `2`-`RL` donor `{MS05, MS12, MS15, MS22}`, and **one** **must** come from a `1`-`RL` donor `{MS02, MS04, MS06, MS07, MS08, MS11}`. Unverified leading suspects with `S_each = 0` and `< 0.6 ng/µL`: **`ID - 010`** (`MS06`, `1`-`RL`, `0.4114 ng/µL`) and **`ID - 098`** (`MS12`, `2`-`RL`, `0.5686 ng/µL`). *(Important caveat: `MOESM8`'s `Sample_for_each_analysis` flag tracks multi-omics intersection [`93` rows = `1`], **NOT** RNA-seq `< 2M` exclusion — using `S_each = 1` as an RNA-seq filter wrongly drops `16` samples including high-concentration `PLWM` rows.)*

### 2.4 Inferred GenomeScan Sequencing Batch Split (`105379-001` vs. `105379-002`) `[Verified Fact]` + `[Interpretation]`

GEO sample titles (`GS_ID`) partition cleanly into two project-batch prefixes (inferred `[Interpretation]` pending confirmation from FASTQ headers/GenomeScan manifest):
- **`105379-001`**: `99` samples across `36` donors (`GSM8584367`–`GSM8584465`).
- **`105379-002`**: **`10` samples across `7` donors** (`GSM8584466`–`GSM8584475`): `CT01` (`CWM`), `CT02` (`CWM`), `MS07` (`ID-008 PLWM`), `MS20` (`ID-037 PLWM`), `MS19` (`ID-045 NAWM`), `MS28` (`ID-053 NAWM`), and `MS27` (`ID-065 3.3`, `ID-067 PLWM`, `ID-068 3.3`, `ID-069 PLWM`).

**Critical pairing implication**: **`5` MS donors span both inferred batches**:
- **`MS07` & `MS20`**: All focal lesions in `001`, sole `PLWM` in `002` (completely confounded `Focal` vs. `PLWM` batch split!).
- **`MS27`**: `ID-066` (`2.3`, `RQN 2.9`) in `001`; all other `4` samples (`3.3` + `PLWM`) in `002` (within-batch `002` pairing survives!).
- **`MS19` & `MS28`**: All focal lesions in `001`, sole `NAWM` in `002` (confounds `2/6` donors in the exploratory `Focal vs. NAWM` bridge!).

---

## 3. Library Chemistry & Comparability With `GSE138614`

### 3.1 Verified Protocol Details & Explicit Epistemic Boundaries

| Protocol Dimension | `GSE279972` (*van der Vliet et al., 2026*) | `GSE138614` (*Elkjær et al., 2019 / Frisch et al., 2020*) | Comparability Impact |
|---|---|---|---|
| **Biobank & Subtype** | `NBB` (Amsterdam, project `1327`); `28 SPMS` (`100%`), `10 CWM` | `UKMSTB` (London); `8 SPMS, 1 PPMS, 1 PMS`, `5 WM` | **Independent biobanks**; slightly narrower subtype spectrum (`SPMS` only) in `GSE279972`. |
| **Tissue Sampling** | `50 µm` cryosections, scalpel microdissection around H&E/Sudan Black borders | Manual cryostat macro/microdissection, `10–100 mg` blocks | Finer border control in `GSE279972`, plus histological `Ventricle` & microglia morphology flags. |
| **RNA Extraction** | `Trisure` (`BIO-38032`) + `CHCl3` + `Qiagen RNeasy` + on-column DNase I (`15 min`, RT); `DeNovix DS-11` | `Qiagen miRNeasy Mini` + DNase I | Both isolate total RNA (no small-RNA claim checked). |
| **Library Prep Kit** | **`NEBNext Ultra II Directional RNA Library Prep Kit for Illumina`** (`GenomeScan`, Leiden) | `Illumina TruSeq Stranded Total RNA` w/ `Ribo-Zero Human/Mouse/Rat` | Different vendors/kits; **must check technical biotype ratios** post-acquisition. |
| **Selection / Depletion Method** | **Exact reagent `[Unknown]`** (kit supports *either* rRNA depletion or poly-A selection). Described as **"total RNA-seq"** (`PMC13337515`), `molecule = total RNA`, `selection = cDNA`, `61,541` Ensembl features → **rRNA depletion probable `[Interpretation]`**, NOT confirmed until `rRNA%`/biotype audit. | **Confirmed rRNA-depleted** (`Ribo-Zero`) | **Do not assume identical ncRNA/intronic/rRNA capture** until Phase 1 `rRNA%` & biotype audit on `GSE279972_RAW.tar`. |
| **Strandedness** | Directional by kit design (`dUTP` typical); exact **`HTSeq -s` flag `[Unknown]`** | Stranded (`TruSeq` reverse) | Verify sense/antisense & gene-count integrity in Phase 1 (raw counts already aggregated). |
| **Sequencing & Read Layout** | `Illumina NovaSeq 6000` (`GPL24676`), **`PAIRED 2 × 151 bp`**, `30.04M–49.17M` raw pairs/GSM (`138` runs) | `Illumina NextSeq 500/550` (`GPL21697`), `PAIRED 2 × 80 bp`, median `62.1M` pairs (`98` runs) | Longer reads & tighter raw depth range (`1.64×` vs. `882×`) in `GSE279972`, though `4` HTSeq libraries dropped `< 2M`. |
| **Alignment & Quantification** | `FastQC`/`FastQA`/`fastp` → **`HISAT2 v2.2.0`/`v2-2.2` (`GRCh38.p13`)** → **`HTSeq v2.0.2`** (`61,541` Ensembl features). **NCBI automated counts HTTP `404`.** | Primary `NCBI`: `HISAT2 + featureCounts` (`RefSeq`, `39,376` rows); Author: `STAR + HTSeq` (`GENCODE`) | Cross-annotation gene ID mapping (`Ensembl GRCh38.p13` → `HGNC`/1:1 RefSeq) required; document dropped/unmapped genes explicitly. |
| **Published Analysis Filtering & Model** | `> 2 CPM` in ≥1 group, **Ig variable genes excluded** (`16,651`/`16,652` genes); `limma-voom`: `~0 + lesion_type + RQN + sex` (**no donor blocking!**) | Author `edgeR` omitted `patient_ID` (**pseudoreplicated**); BioDiscovery rebuilt donor-paired pseudobulk | **Must re-analyze raw `GSE279972_RAW.tar` counts with donor pairing**; retain `IgV` genes in primary replication check to test `P01`/`P03`. |
| **Reference Tissue** | Primary `PLWM` (adjacent, `5/34` foamy); small `NAWM` (`8` samples, `6` paired donors) | Paired distant `NAWM` (`21` samples, `7` paired donors) | **Major estimand difference**: `PLWM` can dilute focal-vs-reference logFCs via inflammatory spillover. |

---

## 4. Audit of the Nine Low-RQN (`RQN < 3.0`) Samples & Proposed QC Policy

Across all `109` GEO samples, `RQN` spans **`1.9` to `9.9`** (mean `6.71`, median `7.00`; **`9` `< 3.0`**, **`15` `< 4.0`**, **`25` `< 5.0`**). **Crucial finding**: ALL `9/9` samples with `RQN < 3.0` belong to the **`26`-donor primary `Focal vs. PLWM` contrast**, and **ALL `9/9` have `30.11M–46.25M` raw paired-end SRA read pairs** `[Verified Fact]`.

### 4.1 Complete Audit of All `9` Samples With `RQN < 3.0` `[Verified Fact]`

| GSM | `Unifying_code` | `GS_ID` (Batch) | Donor / Block | `Lesion_type_9` | `RQN` | `RNA_conc` (ng/µL) | SRA Spots | PMD (`h`) | pH CSF | Storage (`y`) | `Vent` | `S_each` | In `26`-Donor Primary? | Exact Donor-Pair Impact if Excluded |
|---|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| `GSM8584370` | `ID - 005` | `105379-001-005` | `MS04` / `NHB03` | `6` (`RL`) | **`1.9`** | `14.07` | `35.14M` | `10.25` | `5.92` | `12` | `0` | `1` | Yes | **Sole focal** of `MS04` → drops `MS04` from `Focal+PLWM` & `RL+PLWM`. |
| `GSM8584371` | `ID - 006` | `105379-001-006` | `MS04` / `NHB03` | `PLWM` | **`2.8`** | `9.17` | `34.41M` | `10.25` | `5.92` | `12` | `0` | `1` | Yes | **Sole `PLWM`** of `MS04` → removes `MS04` completely at `RQN >= 3.0`. |
| `GSM8584376` | `ID - 012` | `105379-001-012` | `MS11` / `NHB06` | `6` (`RL`) | **`2.6`** | `2.23` | `41.50M` | `10.00` | `6.40` | `10` | `0` | `1` | Yes | **Sole focal** of `MS11` → drops `MS11` from `Focal+PLWM` & `RL+PLWM`. |
| `GSM8584408` | `ID - 046` | `105379-001-046` | `MS21` / `NHB21` | `3.1_3.2` (`ML`) | **`2.3`** | `18.73` | `39.14M` | `8.58` | `5.78` | `7` | `1` | `1` | Yes | `MS21` retains `ID-048` (`3.1_3.2`, `RQN 3.7`) + `ID-047` (`PLWM`, `4.4`); drops only at `RQN >= 4.0`. |
| `GSM8584424` | `ID - 064` | `105379-001-064` | `MS28` / `NHB30.1` | `3.1_3.2` (`ML`) | **`2.1`** | `2.11` | `40.94M` | `8.83` | `6.20` | `5` | `0` | `1` | Yes | **Sole `ML`** of `MS28`; remaining focal `ID-062` (`IL`, `5.1`) has **`0.1507 ng/µL`** (high `< 2M` risk → compound drop in `S6`). |
| `GSM8584425` | `ID - 066` | `105379-001-066` | `MS27` / `NHB31` | `2.3` (`AL`) | **`2.9`** | `6.29` | `46.25M` | `9.33` | `6.08` | `5` | `0` | `1` | Yes | **Sole `AL`** of `MS27` (batch `001`); `MS27` keeps batch-`002` `ID-065/067/069`. |
| `GSM8584474` | `ID - 068` | `105379-002-009` | `MS27` / `NHB32` | `3.3` (`ML`) | **`2.1`** | `56.09` | `39.16M` | `9.33` | `6.08` | `5` | `0` | `1` | Yes | `MS27` retains `ID-065` (`3.3`, `RQN 3.3`) + `ID-067/069` (`PLWM`, `5.0/3.4`); drops only at `RQN >= 4.0`. |
| `GSM8584455` | `ID - 099` | `105379-001-099` | `MS12` / `NHB46` | `PLWM` | **`2.8`** | `1.88` | `30.11M` | `8.25` | `6.41` | `10` | `0` | `1` | Yes | `MS12` retains `ID-095` (`PLWM`, `RQN 4.2`, `Ventricle=1`); drops only at `RQN >= 5.0`. |
| `GSM8584456` | `ID - 100` | `105379-001-100` | `MS12` / `NHB46` | `4` (`IL`) | **`2.6`** | `3.47` | `41.15M` | `8.25` | `6.41` | `10` | `0` | `0` | Yes | `MS12` retains `ID-097` (`IL`, `4.9`) + `ID-096/098` (`RL`, `4.3/8.0`). |

### 4.2 Why No Universal RQN Exclusion Cutoff Is Imposed `[Recommendation]`

- **Post-mortem rRNA-fragmentation behavior**: Unlike poly-A selection, total RNA-seq workflows tolerate degraded RNA (`RQN/RIN < 3.0`) much better provided assigned non-rRNA library depth, biotype balance, and 3′/5′ transcript coverage are adequate.
- **No pre-acquisition failure signal**: All `9` low-RQN samples have `1.88–56.09 ng/µL` RNA concentration (none are among the `6` samples `< 1.0 ng/µL`!) and `30.11M–46.25M` raw SRA pairs. In fact, `Table 1` counts confirm **at most `1` of `ID-005`/`ID-012`/`ID-100`** could even theoretically be among the `< 2M` drops, while `0` `PLWM`/`AL`/`ML` samples dropped.
- **Proposed governance policy (inactive YAML: [`bio-014-gse279972-qc-policy-proposal.yaml`](./bio-014-gse279972-qc-policy-proposal.yaml))**:
  - **Primary rule**: Retain all libraries passing post-acquisition count/rRNA/sex/duplicate gates (`rqn_primary_hard_cutoff: null`), adjusting for `RQN` in the sample-level mixed model sensitivity.
  - **Mandatory RQN sensitivities**: `S1` (`>= 2.0`), `S2` (`>= 3.0`), `S3` (`>= 4.0`), `S4` (`>= 5.0`), plus `S5`/`S6` (`RNA_conc < 1.0 ng/µL`).
  - **Pair preservation**: Require `>= 1` QC-passing sample in **both** states per donor for every paired contrast; drop incomplete pairs cleanly with `EXCL_INCOMPLETE_DONOR_PAIR` (never impute).

### 4.3 Pre-Acquisition QC Scenario Accounting (`S0`–`S10`) `[Verified Fact]`

*(Exact counts computed programmatically from [`bio-014-gse279972-sample-reconciliation.csv`](./bio-014-gse279972-sample-reconciliation.csv); will update after `BIO-015` resolves the `4` `< 2M` HTSeq exclusions.)*

| Scenario ID | Rule / Filter | Total Samples (`Excl`) | Total Donors (`MS / CTRL`) | Primary Paired `Focal+PLWM` Donors (`Focal+PLWM=Total`) | Dropped Paired Donors | Stage-Paired w/ `PLWM` (`AL / ML / AL+ML / IL / RL`) | Bridge `Focal+NAWM` |
|---|---|---:|---:|---:|---|---|---:|
| **`S0_All_GEO_109`** | All `109` GEO GSMs (pre-acquisition baseline) | `109` (`0`) | `38` (`28 / 10`) | **`26`** (`57+34=91`) | *None* | `13 / 15 / 21 / 7 / 10` | `6` |
| **`S1_RQN_ge_2_0`** | `RQN >= 2.0` (drops `ID-005`) | `108` (`1`) | `38` (`28 / 10`) | `25` (`56+33=89`) | `MS04` | `13 / 15 / 21 / 7 / 9` | `6` |
| **`S2_RQN_ge_3_0`** | `RQN >= 3.0` (drops all `9` `< 3.0`) | `100` (`9`) | `37` (`27 / 10`) | `24` (`50+31=81`) | `MS04, MS11` | `12 / 14 / 20 / 7 / 8` | `6` |
| **`S3_RQN_ge_4_0`** | `RQN >= 4.0` | `94` (`15`) | `37` (`27 / 10`) | `22` (`46+28=74`) | `MS04, MS11, MS21, MS27` | `12 / 11 / 18 / 7 / 8` | `4` |
| **`S4_RQN_ge_5_0`** | `RQN >= 5.0` (stress test) | `84` (`25`) | `35` (`26 / 9`) | `19` (`39+25=64`) | `MS04, MS11, MS12, MS21, MS25, MS27, MS28` | `11 / 10 / 17 / 4 / 7` | `4` |
| **`S5_RNA_conc_ge_1_0`** | `RNA_conc >= 1.0 ng/µL` | `103` (`6`) | `37` (`28 / 9`) | `26` (`52+34=86`) | *None* | `13 / 15 / 21 / 5 / 8` | `6` |
| **`S6_RQN_ge_3_0_AND_conc_ge_1_0`** | `RQN >= 3.0` AND `conc >= 1.0` | `94` (`15`) | `36` (`27 / 9`) | `23` (`45+30=75`) | `MS04, MS11, MS28` | `12 / 14 / 20 / 5 / 6` | `5` |
| **`S7a_Within_Batch_Dominant_Per_Donor`** | `MS27→002`, all others `→001` *(drops `CT01/02`)* | `102` (`7`) | `36` (`28 / 8`) | `24` (`53+32=85`) | `MS07, MS20` | `11 / 15 / 20 / 6 / 9` | `4` |
| **`S7b_Drop_All_Cross_Batch_Donors`** | Single-batch donors only *(keeps `CT01/02`)* | `87` (`22`) | `33` (`23 / 10`) | `21` (`45+26=71`) | `MS07, MS19, MS20, MS27, MS28` | `10 / 12 / 17 / 5 / 9` | `4` |
| **`S8_Batch_001_Only`** | Inferred batch `105379-001` only | `99` (`10`) | `36` (`28 / 8`) | `23` (`51+30=81`) | `MS07, MS20, MS27` | `11 / 14 / 19 / 6 / 9` | `4` |
| **`S9_Non_Periventricular_Ventricle_0`** | Exclude `8` `Ventricle == 1` samples | `101` (`8`) | `38` (`28 / 10`) | `26` (`50+33=83`) | *None* | `13 / 15 / 21 / 6 / 9` | `6` |
| **`S10_Sample_For_Each_Analysis_1`** | *Audit ref only:* `MOESM8 S_each == 1` | `93` (`16`) | `37` (`27 / 10`) | `24` (`43+31=74`) | `MS09, MS10` | `9 / 14 / 19 / 4 / 9` | `6` |

---

## 5. Evaluation of the Proposed Primary Contrast (`Focal Lesion vs. PLWM`) & Modeling Plan

### 5.1 Verification of the `26`-Donor Paired Primary Contrast `[Verified Fact]`
- **`26` paired MS donors** (`MS01`–`MS13`, `MS15`–`MS23`, `MS25`–`MS28`) contribute **`91` samples** (`57` focal + `34` `PLWM`).
- **`26 / 26` paired donors have ≥1 same-block `Focal + PLWM` pair** (`0` cross-block-only pairs).
- Only `2` MS donors are excluded as incomplete pairs: **`MS14`** (`ID-016`, `NAWM` only) and **`MS24`** (`ID-107`, `NAWM` only).
- **Multiplicity**: `18/28` MS donors contribute `> 1` focal sample (`MS19` contributes `4`, `MS02`/`MS05`/`MS12`/`MS15`/`MS18` contribute `4` each); `7/28` contribute `> 1` `PLWM` (`MS19` contributes `3`).

### 5.2 Precise Proposed Primary Estimand `[Recommendation]`

| Estimand Component | Exact Specification |
|---|---|
| **Primary Contrast** | **`Focal_Lesion_Pooled − PLWM`** within MS donor (`SPMS`). |
| **Pooled Focal Categories** | `2.1_2.2` (`AL` nonfoamy, `8`), `2.3` (`AL` foamy, `7`), `3.1_3.2` (`ML` nonfoamy, `10`), `3.3` (`ML` foamy, `10`), `4` (`IL`, `8`), `6` (`RL`, `14`) — *note: exact `IL`/`RL` counts update after `< 2M` exclusion check*. |
| **Anatomical Meaning of `PLWM`** | Macroscopically non-demyelinated WM **immediately adjacent** to a demyelinated lesion inside the same tissue block. **Explicit caveat**: `MOESM8` records **`5/34` `foamy` and `14/34` `non_foamy` microglia** (`15/34` blank) inside `PLWM`, so `PLWM` can carry active border inflammation — potentially attenuating immune/cytokine fold-changes relative to distant `NAWM`. |
| **Independent Unit of Analysis** | **`donor_id`** (`N = 26` pre-acquisition, `df = 25` in paired fixed-effects pseudobulk model — **3.7×** the `N = 7, df = 6` residual df of `GSE138614`). |
| **Multiple Samples / Lesions per Donor** | **Primary**: donor-level pseudobulk sum per `(donor_id, condition)` (`26 × 2 = 52` profiles; `~ 0 + condition + donor_id`, `voomLmFit + eBayes(robust=TRUE)`). **Co-primary sensitivity**: equal-sample weighting (`EW`, averaging normalized `logCPM` within `donor_id × condition`) so high-multiplicity donors (`MS19`, `MS02`, `MS05`, `MS12`, `MS15`) do not dominate. |
| **Incomplete Pairs** | Excluded (`MS14`, `MS24`, or any donor losing its sole state post-QC); never imputed across donors. |
| **Stage Heterogeneity Rule** | **Mandatory companion stratification**: `AL vs. PLWM` (`13` donors), `ML vs. PLWM` (`15`), `AL+ML vs. PLWM` (`21`), `IL vs. PLWM` (`7`), `RL vs. PLWM` (`10`), plus `Foamy (2.3+3.3) vs. PLWM` (`10`) and `Nonfoamy (2.1_2.2+3.1_3.2) vs. PLWM` (`14`). A pooled pan-lesional result **must never** be reported as implying uniform behavior across lesion stages. |

### 5.3 Six Dataset-Specific Modeling Requirements (Do Not Copy `GSE138614` Blindly)

1. **Account for `PLWM` vs. `NAWM` attenuation**: Always report the `N = 6` (`N = 4` within-batch `001`) `Focal vs. NAWM` bridge alongside `Focal vs. PLWM` to check whether `PLWM` inflammation shrinks apparent effect sizes.
2. **Model within-donor `RQN` variation**: Unlike `GSE138614` (no sample-level RIN), `GSE279972` has `RQN` per sample that varies *within* donor (e.g., `MS12`: `2.6–8.0`). Run a sample-level mixed model (`~ 0 + condition + RQN + inferred_batch + (1 | donor_id)` via `duplicateCorrelation`) because raw donor pseudobulk discards sample-level `RQN`.
3. **Control `105379-001` vs. `105379-002` cross-batch splits**: Run `S7a` (`N = 24`), `S7b` (`N = 21`), and `S8` (`N = 23`) sensitivities alongside `S0` to rule out sequencing-batch leakage across `MS07`, `MS19`, `MS20`, `MS27`, and `MS28`.
4. **Screen `Ventricle == 1` (`8` samples)**: Run `S9` (`Ventricle == 0`, retains all `26` donors) and ependymal/choroid marker diagnostics (`FOXJ1`, `TTR`, `DNAH*`).
5. **Preserve block-level pairing sensitivity**: Because `26/26` donors have same-block pairs, add an optional `block_id`-blocked sensitivity to verify that cross-block pooling within multi-block donors (`MS02`, `MS05`, `MS12`, `MS15`, `MS18`, `MS19`, `MS21`, `MS23`, `MS27`, `MS28`) does not shift effects.
6. **Do not reuse authors' unblocked DE or IgV-stripped matrix**: Rebuild donor-paired DE from `GSE279972_RAW.tar`; keep `IgV` genes in the primary external test (with an `IgV`-excluded sensitivity matching *van der Vliet et al.*). Treat **`MS vs. CWM`** (`18.55`-year age gap, `7.32`-year storage gap) as strictly secondary exploratory.

---

## 6. Biological Comparability Mapping With All `8` `BIO-012` Domains

*(Zero replication claims are made here — all entries assess **pre-acquisition testability only**.)*

| `BIO-012` Domain (`Program IDs`) | Primary `BIO-012` Pattern | `GSE279972` Testability Classification | Rationale, Estimand Fit & Key Caveats |
|---|---|---|---|
| **1. Complement & immune response (`P03`)** | `10/10` bulk Up; spatially corroborated both niches (`LR` & `LC` vs. `PPWM`); `LR_vs_LC` NS | **`Directly testable`** *(for pan-lesional lesion-vs-reference)* | `Focal vs. PLWM` (`N=26`) tests whole-lesion elevation; **`IGHV*`/`IGKV*` check required** (`26/128` absent in Visium; verify raw HTSeq retains `IgV`, plus run `IgV`-excluded sensitivity). `PLWM` spillover (`5/34` foamy) may attenuate magnitude. |
| **2. Cytokine signaling (`P04`)** | `10/10` bulk Up; strongest in `LC > LR > PPWM` (`A2D2 LR 5/6`) | **`Directly testable`** *(whole-lesion)* / **`Requires a different estimand`** *(rim vs. core)* | Bulk `Focal vs. PLWM` tests pan-lesional upregulation (`IFNG`, `TNFA/NFKB`, `IL` signaling); cannot resolve `LC > LR` gradient without spatial/microdissected rim-core tissue. |
| **3. ECM & vascular remodeling (`P05`)** | `10/10` bulk Up; steepest `LC > LR > PPWM` core peak (`A2D2 LR p=0.125`) | **`Directly testable`** *(whole-lesion)* / **`Requires a different estimand`** *(rim vs. core)* | Whole-lesion `Focal vs. PLWM` tests aggregate scar/vascular remodeling (especially informative in `IL`/`ML` cores); cannot separate core-peaking scar from rim. |
| **4. Myelin & ensheathment (`P06` + `P07`, `Jaccard = 0.6122` — ONE unified signal)** | `10/10` bulk Down; monotonic `PPWM > LR > LC` loss | **`Directly testable`** *(ONE unified domain, not two)* | Demyelination is directly measurable in `Focal vs. PLWM` (`N=26`) and across stages (`AL`/`ML`/`IL` vs. partially remyelinated `RL` — stage stratification mandatory!). Must remain counted as **ONE** overlapping biological axis. |
| **5. Adaptive & innate immune programs (`P01`, `P02`)** | `10/10` bulk Up; pan-lesional (`LR ≈ LC > PPWM`); **`BIO-011.1` withdrew `LR > LC`** | **`Directly testable`** *(pan-lesional)* | `Focal vs. PLWM` tests pan-lesional immune elevation (`P01`/`P02`); **do NOT re-test withdrawn `LR > LC` rim-predominance** (impossible in bulk anyway). Must check `IGHV*`/`IGKV*` retention for `P01` (`51/339` absent in Visium). |
| **6. Cholesterol / sterol metabolism (`P08`)** | Mixed bulk (`10/10` Chol, `7/10` `SREBF`/Sterol); `LC` strong, `A2D4 LR p=0.090` | **`Partially testable`** *(confounded by foamy microglia recycling)* | Biosynthetic repression in oligodendrocytes (`DHCR24`, `TM7SF2`, `SCD`) competes in bulk with **foamy-microglia cholesterol recycling** (reported upregulated in *van der Vliet et al.* `2.3`/`3.3` foamy lesions!). Stage & morphology stratification (`nonfoamy` vs. `foamy`) is **essential** before interpreting direction. |
| **7. Mitochondrial respiration (`P09`, `0` `MT-` genes)** | `9–10/10` bulk (`EW q=0.071`); **`LC` robust (`6/6`), `LR` weak/inconsistent (`4/6`)** | **`Partially testable` / `Requires a different estimand`** | Whole-lesion `Focal vs. PLWM` blends rim and hypocellular core, so it **cannot isolate `LC`-restricted OXPHOS depletion from `LR`** (`Requires a different estimand` for niche divergence). Also sensitive to `RQN`/PMI/hypoxia and `EW` weighting. |
| **8. Bulk-only splicing (`CL_004`), autophagy (`CL_023`) & ncRNAs** | `10/10` bulk Down (`CL_004`, `CL_023`); `LINC01094`, `LINC01088`, `IGHGP`, `NIPAL3` untested spatially | **`Partially testable`** *(conditional on Phase 1 chemistry check)* | Testable in `GSE279972_RAW.tar` **only after** Phase 1 verifies (a) rRNA-depleted total RNA-seq vs. poly-A capture and (b) retention of `LINC01094`/`LINC01088`/`IGHGP`/`NIPAL3` and splicing/autophagy genes in the `HTSeq GRCh38.p13` count annotation. Alternative splicing isoform usage itself is **`Not testable with available metadata or assay`** from gene-level HTSeq counts alone (would require `PRJNA1175643` FASTQs). |

---

## 7. What Remains Unknown & Owner Approval Gates

### 7.1 Unresolved Items Requiring Direct Inspection (`BIO-015`) or External Crosswalk `[Unknown]`

1. **Exact identities of the `4` `< 2M` library-size excluded samples** (`2` `IL`, `2` `RL` between GEO `109` and Table 1 `105`).
2. **Exact upstream RNA enrichment/depletion kit** (specific rRNA-depletion vs. poly-A module) and empirical **`rRNA%` / biotype fractions** across all `109` libraries.
3. **Exact `HTSeq -s` strandedness flag** and whether raw `.count.txt.gz` files retain **`IGHV*`/`IGKV*`** and bulk-only lncRNAs (`LINC01094`, `LINC01088`, `IGHGP`, `NIPAL3`).
4. **Molecular sex concordance** (`XIST`/`TSIX` vs. non-PAR `Y6` panel) and **technical duplicate/swap screening** across all `109` libraries.
5. **Empirical batch-effect magnitude** between inferred GenomeScan batches `105379-001` (`99`) and `105379-002` (`10`) and ependymal marker levels in the `8` `Ventricle == 1` samples.
6. **Donor overlap between `GSE279972` and `GSE283092`** (both `NBB`; unresolved until an NBB donor crosswalk is obtained).

### 7.2 Decisions Requiring Owner Approval Before `BIO-015`

1. **`G1` — Acquisition scope**: Approve acquiring **`GSE279972_RAW.tar` (`43.4 MB`)** only in `BIO-015` (deferring `PRJNA1175643` FASTQs and Zenodo archives).
2. **`G2` — Phase 1 QC gates**: Confirm the 4 mandatory post-acquisition gates (count `< 2M`/`< 3M`/`rRNA%` audit, chemistry/biotype & `IgV`/lncRNA check, `XIST`/chrY sex check, duplicate/`001`-vs-`002` batch/`Ventricle` PCA) must pass before any DE/enrichment.
3. **`G3` — Low-RQN policy**: Confirm retaining low-RQN samples in primary eligibility (`rqn_primary_hard_cutoff: null`) with mandatory `S1`–`S4`/`S6` sensitivities — or specify a stricter cutoff.
4. **`G4` — Primary estimand & stratification**: Confirm `Focal_Lesion_Pooled vs. PLWM` (`N=26` pre-acquisition, donor pseudobulk + `EW` + sample-level `RQN`/batch sensitivity) with mandatory `AL`/`ML`/`IL`/`RL` and `foamy`/`nonfoamy` stratification, plus `N=6` `Focal vs. NAWM` bridge.
5. **`G5` — Frozen test definitions & `IgV` handling**: Confirm retaining `IgV` genes in primary external replication testing (with `IgV`-excluded sensitivity matching the publication) and locking `BIO-010`/`BIO-012` program definitions prior to viewing `GSE279972` expression.
6. **`G6` — `GSE283092` restriction**: Confirm `GSE283092` remains ineligible as an independent co-replication of `GSE279972` until an NBB donor crosswalk resolves overlap.
