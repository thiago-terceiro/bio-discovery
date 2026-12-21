# BIO-005: Scientific Data Model & Provenance Specification

**Status:** Phase 0 Data Architecture Specification (`BIO-005`, audited in `BIO-005.1`; Pending Owner Review)  
**Ticket:** `BIO-005` / `BIO-005.1` — Scientific architecture and analysis pipeline specification  
**Date:** 2026-11-28  
**Companion Specifications:**
- [biomedical-analysis-architecture.md](./biomedical-analysis-architecture.md)
- [statistical-analysis-plan.md](../analysis/statistical-analysis-plan.md)

---

## 1. Design Philosophy

BioDiscovery's Phase 1–5 data layer follows four strict principles:
1. **Minimum sufficient scientific schema:** Model only the 15 core biological, technical, and analytical entities required to guarantee donor-level integrity, cross-dataset de-duplication, and full result lineage—no speculative enterprise schemas.
2. **Immutable source vs. derived separation:** Raw source strings (`source_*`) from GEO, SRA, publications, or GitHub are **never overwritten** by harmonized, derived, or inferred values (`canonical_*`). Ambiguous or conflicting records carry explicit confidence flags and conflict notes.
3. **File-first, zero premature database infrastructure:** In Phases 1–5, every table is stored as strongly typed, schema-validated local files (`Parquet`, `CSV`, `JSON`/`YAML`, and `AnnData .h5ad`), verified by SHA-256 checksums and Pydantic models. PostgreSQL is deferred strictly to Phase 6 (`BIO-031`) as a read-only query index over finalized artifacts.
4. **End-to-end lineage:** Every gene statistic, pathway score, or future target rank must trace deterministically back to source accessions, original sample IDs, canonical donor IDs, raw file checksums, exclusions, model formula, software lockfiles, and run timestamp.

---

## 2. Conceptual Entity-Relationship Model

```mermaid
erDiagram
    DATASET ||--o{ SAMPLE : "contains"
    DATASET ||--o{ RAW_FILE : "provides"
    DONOR ||--o{ TISSUE : "donates"
    TISSUE ||--o{ BLOCK : "sectioned_into"
    BLOCK ||--o{ LESION : "contains"
    BLOCK ||--o{ SLIDE : "mounted_on"
    BLOCK ||--o{ SAMPLE : "yields"
    SLIDE ||--o| SAMPLE : "profiles_spatial"
    LESION ||--o{ SAMPLE : "characterizes"
    ASSAY ||--o{ SAMPLE : "measures"
    SAMPLE ||--o{ RUN : "sequenced_in"
    RUN ||--o{ RAW_FILE : "produces"
    RAW_FILE ||--o{ PROCESSED_ARTIFACT : "transformed_into"
    PROCESSED_ARTIFACT ||--o{ STATISTICAL_RESULT : "generates"
    GENE ||--o{ STATISTICAL_RESULT : "measured_in"
    PROCESSED_ARTIFACT ||--o{ PATHWAY_RESULT : "generates"
    STATISTICAL_RESULT }o--o{ PATHWAY_RESULT : "feeds"
    GENE ||--o{ PRIORITIZATION_RESULT : "scored_in"
    STATISTICAL_RESULT }o--o{ PRIORITIZATION_RESULT : "informs"
    PATHWAY_RESULT }o--o{ PRIORITIZATION_RESULT : "informs"
```

*Cardinality notes grounded in `BIO-003` & `BIO-004`:*
- One `Donor` can appear in **multiple `Dataset`s** (e.g., `UKMSTB:MS549` and `UKMSTB:PDC40` appear in both `GSE138614` and `GSE279181`).
- One `Block` can yield **multiple `Slide`s / `Sample`s** (e.g., `GSE279181` `MS549 P2D5` -> `MS549H` and `MS549T`; `MS197 P2D3` -> `MS197D` and `MS197U`), while in `GSE138614` where `block_id` is unpublished, `Block` is explicitly represented as an `unobserved_block` placeholder per sample rather than invented!
- One Visium `Slide` (`Sample`) contains multiple anatomical/spatial `Lesion` niches (`PPWM`, `LR`, `LC`, plus excluded `GM`/`EP`), whereas one bulk `GSE138614` `Sample` maps to one homogenized microdissected `Lesion`/tissue label.

---

## 3. Core Entity Schemas (All 15 Entities)

| # | Entity | Primary Key | Foreign Keys | Core Attributes (Original vs. Derived Preserved) | `GSE138614` & `GSE279181` Notes |
| :-: | :--- | :--- | :--- | :--- | :--- |
| **1** | **`Dataset`** | `dataset_id` (e.g., `GSE138614`) | — | `accession`, `superseries_id` (nullable), `bioproject_id`, `sra_study_id`, `title`, `organism`, `genome_build`, `primary_pmid`, `primary_doi`, `biobank_name`, `access_tier` (`open`/`controlled`), `assessment_status` (`ACCEPT_WITH_RESTRICTIONS`), `retrieved_at_utc` | Captures `GSE279181` -> `GSE279183` SuperSeries link and UKMSTB biobank provenance. |
| **2** | **`Donor`** | `canonical_donor_id` (e.g., `UKMSTB:MS549`) | — | `biobank_id`, `source_donor_ids` (JSON map `{dataset_id: source_id}`), `canonical_diagnosis` (`MS`/`Control`), `canonical_ms_subtype` (`SPMS`/`PPMS`/`PMS_unspec`/`NA`), `sex`, `age_years`, `age_conflict_note`, `pmi_hours` (nullable), `disease_duration_years` (nullable), `cause_of_death_category`, `neuropathology_exclusion_flag` (bool), `mapping_confidence` | Unifies `GSE138614:MS7` + `GSE279181:MS549` -> `UKMSTB:MS549`; `GSE138614:C5` + `GSE279181:CO40` -> `UKMSTB:PDC40`; flags `UKMSTB:CO96` Parkinson's exclusion. |
| **3** | **`Tissue`** | `tissue_id` | `canonical_donor_id` | `source_tissue_label` (e.g., `"Brain"`, `"Cerebrum"`), `canonical_compartment` (`WM`, `WM_with_adjacent_GM_EP`), `anatomical_subregion` (`unknown` when absent), `preservation_method` (`snap_frozen`), `post_mortem` (`true`) | Enforces `BIO-002` strict WM/GM separation and explicitly marks missing lobe/tract coordinates as `unknown`. |
| **4** | **`Block`** | `block_id` (e.g., `UKMSTB:MS377:A2D4` or `GSE138614:GSM4114297:UNOBSERVED`) | `tissue_id`, `canonical_donor_id` | `source_block_code` (nullable), `block_observed` (bool), `rin_value` (nullable), `rin_conflict_note`, `dissection_mass_mg` (nullable) | Explicitly observed for `GSE279181` (`14` blocks); marked `block_observed = false` for `GSE138614` so unobserved block boundaries are never hallucinated. |
| **5** | **`Lesion`** | `lesion_record_id` | `block_id`, `canonical_donor_id` | `source_lesion_label`, `canonical_lesion_code` (`WM`, `NAWM`, `PPWM`, `AL`, `CA`, `IL`, `CI`, `RL`, `LR`, `LC`, `GM`, `EP`), `staging_framework` (`Reynolds_2011` / `Kuhlmann_2017`), `rim_core_separated` (bool), `stain_markers` (e.g., `MOG;HLA-DR;H&E` or `LFB;CD68;CD163;Iron`) | Distinguishes `GSE138614` (`rim_core_separated = false`) from `GSE279181` (`rim_core_separated = true` via spatial niches). |
| **6** | **`Slide`** | `slide_id` (e.g., `GSE279181:V10U24-086:A1`) | `block_id`, `dataset_id` | `visium_chip_id` (e.g., `V10U24-086`), `capture_area` (`A1`–`D1`), `visium_batch` (`1`/`2`/`3`), `section_thickness_um`, `permeabilization_min`, `total_spots`, `wm_spots_retained`, `gm_ep_spots_excluded`, `tiff_size_mb` | Populated for spatial assays (`GSE279181`); null/unused for bulk RNA-seq (`GSE138614`). Captures `V10U24-086` collinearity explicitly. |
| **7** | **`Assay`** | `assay_id` | — | `modality` (`bulk_total_rna_seq`, `spatial_10x_visium`, `snrna_seq`), `rna_selection` (`ribo_zero_total`, `polyA_3prime`), `read_layout` (`paired_end_2x80`, `visium_paired`), `platform_gpl`, `instrument_model`, `library_kit`, `aligner_quantifier` | Prevents silent pooling of incompatible modalities (`ribo_zero_total` vs. `polyA_3prime`). |
| **8** | **`Sample`** | `sample_id` (e.g., `GSE138614:GSM4114316`) | `dataset_id`, `canonical_donor_id`, `block_id`, `slide_id` (nullable), `lesion_record_id`, `assay_id` | `source_gsm_accession`, `source_sample_title`, `source_sample_code`, `source_donor_label`, `biosample_accession`, `sample_index` (nullable), `eligibility_status` (`included`/`excluded_bio`/`excluded_qc`/`excluded_overlap_corrob`), `exclusion_reason_code`, `mapping_confidence` | Preserves 1:1 link to GEO GSM and separates biological eligibility from cross-cohort overlap flags. |
| **9** | **`Run`** | `run_id` (e.g., `SRR10248424`) | `sample_id` | `sra_experiment_id` (`SRX*`), `sra_run_id` (`SRR*`), `total_spots`, `total_bases`, `sra_size_bytes`, `is_public`, `flowcell_id` (nullable — populated only if FASTQ headers inspected), `resequenced_flag` (`unknown`/bool) | Preserves `GSM4114316`/`SRR10248424` (`341,959` spots) and `GSE279181` depth imbalance (`193.5M` vs. `101.9M`). |
| **10** | **`RawFile`** | `raw_file_id` | `dataset_id`, `run_id` (nullable) | `filename`, `source_url`, `file_role` (`author_count_matrix`, `ncbi_count_matrix`, `visium_h5ad`, `spaceranger_mtx`, `metadata_table`), `format`, `byte_size`, `sha256`, `retrieved_at_utc`, `local_rel_path` | Immutable anchor for all downstream checksum lineage. |
| **11** | **`ProcessedArtifact`** | `artifact_id` (`<stage>_<dataset>_<run_uid>`) | `dataset_id` (or `multi`), `parent_artifact_ids` (list) | `stage_number` (`1–20`), `artifact_type` (`qc_metrics`, `block_niche_pseudobulk`, `donor_niche_pseudobulk`, `donor_state_pseudobulk`, `de_table`, `pathway_table`, `report`), `aggregation_level` (`spot` / `slide` / `sample` / `block_x_niche` / `donor_x_niche` / `donor_x_state`), `source_sample_ids` (list), `source_block_ids` (list), `local_rel_path`, `format`, `sha256`, `pipeline_run_id`, `created_at_utc`, `gate_status` | Forms a directed acyclic lineage graph (DAG) explicitly tracking repeated-measurement aggregation (`Slide -> Block × Niche -> Donor × Niche` in `GSE279181`; `Sample -> Donor × State` in `GSE138614`). |
| **12** | **`Gene`** | `canonical_gene_id` (`ENSG*` versionless) | — | `ensembl_gene_id`, `ensembl_version`, `hgnc_symbol` (nullable), `ncbi_gene_id` (nullable), `gene_biotype` (`protein_coding`, `lncRNA`, `pseudogene`, etc.), `genome_build` (`GRCh38`), `annotation_release`, `mapping_confidence` | Explicit `gene_biotype` & nullable `hgnc_symbol` cleanly handle `GSE138614`'s ~25% unmapped total-RNA Ensembl IDs. |
| **13** | **`StatisticalResult`** | `stat_result_id` | `artifact_id`, `canonical_gene_id`, `dataset_id` | `contrast_id`, `analysis_tier` (`primary_exploratory`, `secondary_exploratory`, `sensitivity`, `descriptive`), `model_engine`, `model_formula`, `n_donors_arm1`, `n_donors_arm2`, `n_samples_arm1`, `n_samples_arm2`, `log2_fc`, `se`, `ci95_low`, `ci95_high`, `ave_expr`, `test_stat`, `p_value`, `fdr_q_value`, `lodo_sign_stable` (bool), `evidence_class` | Always embeds separate donor vs. sample counts and uncertainty intervals right inside every result row. |
| **14** | **`PathwayResult`** | `pathway_result_id` | `artifact_id`, `dataset_id` | `contrast_id`, `method` (`fgsea`/`ora_up`/`ora_down`), `collection` (`GO_BP`/`Reactome`/`Hallmark`), `collection_version`, `pathway_id`, `pathway_name`, `background_universe_size`, `set_size_overlap`, `nes_or_odds`, `p_value`, `fdr_q_value`, `leading_edge_genes`, `redundancy_cluster_id` | Prevents background-size drift and preserves leading-edge provenance. |
| **15** | **`PrioritizationResult`** *(Phase 3 Interface)* | `prioritization_id` | `canonical_gene_id`, `artifact_id` | `evidence_class_cross_dataset`, `transcriptomic_score`, `genetic_evidence_source` (`OpenTargets`), `genetic_score`, `tractability_flags`, `safety_flags`, `overall_rank`, `hypothesis_only_flag` (`true`), `scoring_config_hash` | Defined cleanly as a Phase 3 contract without premature implementation. |

### 3.1 Spatial `Spot` Observation Contract (`GSE279181` `AnnData.obs`)

Individual Visium capture spots (`67,851` across 18 slides) are **not** stored as relational rows in flat metadata tables; instead, they reside inside per-slide `AnnData (.h5ad)` files with a strictly validated `obs` contract so repeated-measurement aggregation (`Spot -> Slide -> Block × Niche -> Donor × Niche`) is 100% deterministic and auditable:

- **Required `AnnData.obs` columns:** `spot_barcode` (unique within slide), `slide_id` (FK to `Slide`), `sample_id` (FK to `Sample`), `block_id` (FK to `Block`), `canonical_donor_id` (FK to `Donor`), `array_row`, `array_col`, `source_niche_label` (verbatim pathologist/MOFA+ annotation), `canonical_niche_code` (`WM`, `PPWM`, `LR`, `LC`, `GM`, `EP`, `unassigned`), `n_genes_by_counts`, `total_counts`, `pct_counts_mt`, `wm_compartment_included` (bool: `false` for `GM`, `EP`, or failed QC), and `spot_exclusion_reason` (nullable).
- **Aggregation rule:** Pseudobulk summation sums **raw integer UMI counts** (`adata.layers["raw_counts"]` or verified raw `adata.X`) strictly over spots with `wm_compartment_included == true`, recording exact `n_spots_aggregated` and `total_umi_sum` inside the resulting `Block × Niche` and `Donor × Niche` `ProcessedArtifact` metadata.

---

## 4. Original vs. Derived Identifiers & Ambiguous Mapping Policy

BioDiscovery strictly enforces the **Zero Silent Overwrite Rule**:

1. **Dual-Column Convention:** Every harmonized metadata field keeps its verbatim source column (`source_*`) beside its standardized column (`canonical_*`), accompanied by three provenance columns:
   - `mapping_source` — exact file/table/URL supplying the value (e.g., `GEO:GSE138614`, `Elkjaer2019:TableS1`, `Frisch2020:Table1`, `saezlab/VisiumMS:config/meta.csv`).
   - `mapping_confidence` — controlled enum:
     - `verified_direct` (directly present in GEO/SRA primary record)
     - `unambiguous_join` (1:1 exact match across primary tables on ≥2 independent keys)
     - `order_inferred_ambiguous` (matches only by table row order; indistinguishable on shared keys)
     - `conflicting_sources` (two authoritative sources report different non-null values)
     - `unmapped` (absent in all public sources)
   - `conflict_note` — human-readable description preserving both conflicting values.

2. **Concrete Worked Examples from `BIO-003` & `BIO-004`:**

| Case | Source Value(s) | Canonical Representation | `mapping_confidence` | Operational Rule |
| :--- | :--- | :--- | :---: | :--- |
| **`GSE138614` `C2` & `C3` bank IDs** | GEO: `C2` (`M, 68`), `C3` (`M, 68`); Elkjær `Table S1`: `C36` (`M, 68, PMI 30h, Heart failure`), `C48` (`M, 68, PMI 10h, Metastatic colon cancer`) | `canonical_donor_id = UKMSTB:C36_OR_C48_C2` (keeping `source_donor_label = C2`, `inferred_bank_id = C36`), `pmi_hours = NA` for modeling | `order_inferred_ambiguous` | Never treat row-inferred `C2`/`C3` PMI or cause-of-death as verified covariates; `sex` and `age` (`M, 68`) remain `unambiguous_join`. |
| **`GSE279181` `CO37` age conflict** | GEO & `STable_1`/`STable_2`: `84`; `saezlab/VisiumMS/config/meta.csv`: `87` | `source_age_geo = 84`, `source_age_meta_csv = 87`, `canonical_age_years = 84` | `conflicting_sources` | Log `conflict_note = "GEO/STable1/STable2=84 vs meta.csv=87"`; test sensitivity if age enters any exploratory model. |
| **`GSE279181` `CO40` RIN conflict** | `STable_1`: `6.8`; `STable_2` & `meta.csv`: `7.8` | `source_rin_s1 = 6.8`, `source_rin_s2 = 7.8`, `canonical_rin = 7.8` | `conflicting_sources` | Log conflict; both values exceed the study's `RIN >= 5.9` threshold. |
| **Cross-dataset duplicate donors** | `GSE138614`: `MS7` (`MS549`), `C5` (`PDC40`); `GSE279181`: `MS549H`/`MS549T` (`MS549 P2D5`), `CO40` (`PDCO40 A1B2`) | `UKMSTB:MS549` and `UKMSTB:PDC40` | `unambiguous_join` | Automatically triggers `overlap_with_GSE138614 = true` and enforces exclusion from de-duplicated cross-modality corroboration (`QG-02`, `QG-03`). |

---

## 5. End-to-End Provenance & Run Manifest Specification

Every pipeline execution writes an immutable JSON manifest (`data/processed/manifests/<pipeline_run_id>.json`) validated by Pydantic before downstream stages or reports may consume its outputs (`QG-09`):

```json
{
  "schema_version": "1.0.0",
  "pipeline_run_id": "2026-12-01T10-15-00Z_bio010_gse138614_fallbackA_a1b2c3d",
  "ticket_id": "BIO-010",
  "stage": "14_differential_expression",
  "executed_at_utc": "2026-12-01T10:15:00Z",
  "git_commit_sha": "<40-char-sha>",
  "git_working_tree_clean": true,
  "datasets": ["GSE138614"],
  "inputs": [
    {
      "artifact_id": "preproc_gse138614_pseudobulk_v1",
      "path": "data/interim/gse138614/pseudobulk_focal_vs_nawm.parquet",
      "sha256": "<64-char-hex>"
    }
  ],
  "cohort_accounting": {
    "n_donors_included": 7,
    "n_samples_included": 58,
    "canonical_donor_ids": ["UKMSTB:MS408", "UKMSTB:MS506", "UKMSTB:MS513", "UKMSTB:MS528", "UKMSTB:MS530", "UKMSTB:MS576", "UKMSTB:MS585"],
    "source_sample_ids_excluded": [
      {"sample_id": "GSE138614:GSM4114316", "reason_code": "QG04_LOW_DEPTH_341959_SPOTS"}
    ]
  },
  "analysis_config": {
    "contrast_id": "GSE138614_paired_focal_vs_nawm",
    "analysis_tier": "primary_exploratory",
    "engine": "edgeR::voomLmFit",
    "model_formula": "~ 0 + tissue_state + canonical_donor_id",
    "normalization": "TMM",
    "multiple_testing": "BH_FDR",
    "parameters": {"filter_min_count": 10, "robust_eb": true}
  },
  "environment": {
    "python_version": "3.12.x",
    "uv_lock_sha256": "<64-char-hex>",
    "r_version": "4.4.x",
    "renv_lock_sha256": "<64-char-hex>",
    "r_session_info_path": "data/processed/manifests/<run_id>_r_sessionInfo.txt"
  },
  "quality_gates": {
    "QG-01": "PASS", "QG-02": "PASS", "QG-03": "PASS",
    "QG-04": "PASS", "QG-05": "PASS_EXPLORATORY", "QG-06": "PASS",
    "QG-07": "PASS", "QG-08": "PASS"
  },
  "outputs": [
    {
      "artifact_id": "de_gse138614_paired_focal_vs_nawm",
      "path": "data/processed/de/gse138614_paired_focal_vs_nawm.parquet",
      "sha256": "<64-char-hex>"
    }
  ]
}
```

---

## 6. Local-First Storage Formats & Directory Layout

All large data remain local-only under gitignored `data/`; small human-readable inventories, specs, and finalized scientific reports live under Git-tracked `docs/` and `research/`.

| Artifact Category | Primary Format | Secondary / Human View | Storage Location | Git Tracked? | Rationale |
| :--- | :--- | :--- | :--- | :---: | :--- |
| **Sample inventories & exclusion policies** | `CSV` / `YAML` | Same | `docs/datasets/`, `research/multiple-sclerosis/experiments/` | **Yes** | Tiny (`<20 KB`), diffable in code review, auditable provenance anchor. |
| **Raw downloaded counts & Visium files** | Original (`*.txt.gz`, `*.mtx.gz`, `*.h5ad`) | None (immutable) | `data/raw/<accession>/` | **No** (`.gitignore`) | Never mutate raw downloads; verified strictly by SHA-256. |
| **Validated metadata & hierarchy tables** | `Parquet` | `CSV` export | `data/interim/<accession>/metadata/` | **No** | Strict typed schema shared cleanly across Python (`Pandas`/`PyArrow`) and R (`arrow`). |
| **Count & pseudobulk matrices** | `Parquet` | `TSV.gz` if needed | `data/interim/<accession>/matrices/` | **No** | Fast columnar I/O, exact integer preservation, zero Python-R conversion loss. |
| **Spatial spot-level intermediate objects** | `AnnData (.h5ad)` / `HDF5` | Per-slide QC `CSV` | `data/interim/gse279181/spatial/` | **No** | Native sparse matrix + spatial coordinates + niche annotation container. |
| **DE, pathway & cross-dataset result tables** | `Parquet` | Summary `CSV` | `data/processed/{de,pathways,integration}/` | **No** *(summaries in `research/`)* | Preserves exact floats, unthresholded gene lists, and schema contracts for Phase 3–6. |
| **Run manifests & gate verdicts** | `JSON` | Rendered in report | `data/processed/manifests/` | **No** *(final run summary in `research/`)* | Machine-verifiable provenance DAG for `QG-09`. |
| **Scientific reports & publication figures** | `Markdown` + `SVG`/`PNG` | Optional `HTML` | `research/multiple-sclerosis/reports/` | **Yes** | Lightweight, reviewable, self-contained scientific record. |

*Database deferral boundary:* When Phase 6 (`BIO-031`) introduces FastAPI and PostgreSQL, PostgreSQL will act solely as a **reproducible read-model populated from `data/processed/` Parquet tables and `manifests/*.json`**—never as the primary source of truth during scientific discovery.
