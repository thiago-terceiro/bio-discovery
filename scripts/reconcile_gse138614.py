"""Forensic reconciliation, sample-identity matching, anomaly audit, and descriptive QC."""

from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from biodiscovery.acquisition import verify_manifest
from biodiscovery.environment import find_project_root
from biodiscovery.gse138614 import MANIFEST_RELATIVE_PATH, SAMPLE_INVENTORY_RELATIVE_PATH
from biodiscovery.reconciliation import (
    analyze_anomalous_columns,
    build_matrix_profile,
    build_provenance,
    compute_descriptive_pca_and_boundary_qc,
    compute_rrna_and_biotype_profile,
    compute_sex_and_duplicate_qc,
    load_count_matrix_tsv,
    load_manifest_sources,
    load_sample_inventory,
    match_author_to_ncbi_samples,
    reconcile_gene_identifiers,
)

RECONCILIATION_OUTPUT_DIR = "data/interim/geo/GSE138614/reconciliation"
PUBLISHED_DONOR_SEX: dict[str, str] = {
    "C1": "M",
    "C2": "M",
    "C3": "M",
    "C4": "F",
    "C5": "F",
    "MS1": "M",
    "MS2": "F",
    "MS3": "F",
    "MS4": "M",
    "MS5": "F",
    "MS6": "M",
    "MS7": "M",
    "MS8": "M",
    "MS9": "F",
    "MS10": "F",
}
ANOMALOUS_COLUMNS = [
    "G58-21",
    "G58-27",
    "G58-29",
    "G58-38",
    "G58-79",
    "G58-80",
    "G58-81",
    "G58-82",
    "G58-83",
]


def _write_json(path: Path, payload: dict[str, Any]) -> None:
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Reconcile GSE138614 author and NCBI count matrices, evaluate G58-* sample "
            "identity, audit anomalous depth columns, and run justified descriptive QC."
        )
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="Emit compact master summary JSON to stdout.",
    )
    args = parser.parse_args(argv)

    root = find_project_root()
    manifest_path = root / MANIFEST_RELATIVE_PATH

    # 1. Pre-flight immutability check on all raw files
    manifest_check = verify_manifest(MANIFEST_RELATIVE_PATH, project_root=root)
    if not manifest_check.valid:
        print("Error: Raw files failed manifest verification:", file=sys.stderr)
        for issue in manifest_check.issues:
            print(f"  - {issue.local_relative_path}: {issue.reason}", file=sys.stderr)
        return 1

    sources = load_manifest_sources(
        manifest_path,
        project_root=root,
        filenames=(
            "GSE138614_countMatrix.txt.gz",
            "GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz",
            "Human.GRCh38.p13.annot.tsv.gz",
            "GSE138614_family.soft.gz",
            "GSE138614_series_matrix.txt.gz",
        ),
    )

    raw_dir = root / "data/raw/geo/GSE138614/original"
    out_dir = root / RECONCILIATION_OUTPUT_DIR
    out_dir.mkdir(parents=True, exist_ok=True)

    author_df = load_count_matrix_tsv(raw_dir / "GSE138614_countMatrix.txt.gz")
    ncbi_df = load_count_matrix_tsv(raw_dir / "GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz")
    annot_df = pd.read_csv(
        raw_dir / "Human.GRCh38.p13.annot.tsv.gz",
        sep="\t",
        dtype={"GeneID": str, "EnsemblGeneID": str},
        low_memory=False,
    )
    inv_rows = load_sample_inventory(root / SAMPLE_INVENTORY_RELATIVE_PATH)
    inv_df = pd.DataFrame(inv_rows)
    inv_df["sample_index"] = inv_df["sample_index"].astype(int)

    # 2. Gene-identifier reconciliation
    gene_summary, crosswalk_df = reconcile_gene_identifiers(
        author_gene_ids=list(author_df.index),
        ncbi_gene_ids=list(ncbi_df.index),
        annot_df=annot_df,
    )
    crosswalk_df.to_parquet(out_dir / "gene_crosswalk_1to1.parquet", index=False)
    _write_json(
        out_dir / "gene_identifier_reconciliation.json",
        {
            "provenance": build_provenance(
                transformation=(
                    "Strict 1:1 gene identifier harmonization excluding PAR_Y and "
                    "ambiguous Ensembl mappings"
                ),
                sources=sources[:3],
                limitations=[
                    (
                        "45 author *_PAR_Y genes excluded from 1:1 version stripping to avoid "
                        "merging X/Y paralogs."
                    ),
                    (
                        "NCBI rows with empty or duplicated EnsemblGeneID excluded from "
                        "1:1 comparison."
                    ),
                ],
            ).model_dump(),
            "summary": gene_summary.model_dump(),
        },
    )

    # 3. Multi-metric candidate sample matching & global 1:1 assignment
    positional_map = {
        f"G58-{int(r['sample_index'])}": (r["gsm_accession"], r["sample_title"]) for r in inv_rows
    }
    match_records, sim_matrices, n_expressed = match_author_to_ncbi_samples(
        author_df=author_df,
        ncbi_df=ncbi_df,
        crosswalk_df=crosswalk_df,
        positional_map=positional_map,
        source_documented_columns=set(),  # G58-* is NOT documented in GEO metadata
    )

    for metric_name, mat_df in sim_matrices.items():
        mat_df.to_parquet(out_dir / f"similarity_{metric_name}.parquet")

    match_rows = [m.model_dump() for m in match_records]
    pd.DataFrame(match_rows).to_csv(out_dir / "proposed_crosswalk.csv", index=False)
    cls_counts = dict(Counter(m.mapping_classification for m in match_records))
    agrees_pos_counts = dict(
        Counter(
            "missing_in_ncbi"
            if m.proposed_positional_gsm not in ncbi_df.columns
            else ("agrees" if m.agrees_with_positional else "disagrees")
            for m in match_records
        )
    )
    _write_json(
        out_dir / "candidate_sample_matching.json",
        {
            "provenance": build_provenance(
                transformation=(
                    "Six-metric similarity scoring (98 x 97) and global 1:1 Hungarian assignment "
                    "on gene-centered log2-CPM Pearson correlation"
                ),
                sources=sources[:3],
                limitations=[
                    (
                        "Undocumented G58-* identifiers are capped at strongly_supported and "
                        "never promoted to confirmed without direct source documentation."
                    ),
                    (
                        "GSM4114316 is absent from the NCBI matrix; G58-21 cannot be verified "
                        "via direct NCBI counterpart matching."
                    ),
                ],
            ).model_dump(),
            "shared_genes_used": gene_summary.shared_strict_1to1_genes,
            "expressed_genes_used_for_spearman": n_expressed,
            "classification_counts": cls_counts,
            "positional_agreement_counts": agrees_pos_counts,
            "candidates": match_rows,
        },
    )

    # 4. Forensic audit of the 9 anomalous columns + reference baseline on the other 89 columns
    anomalies = analyze_anomalous_columns(
        target_columns=ANOMALOUS_COLUMNS,
        author_df=author_df,
        ncbi_df=ncbi_df,
        crosswalk_df=crosswalk_df,
        match_records=match_records,
        sim_matrices=sim_matrices,
        inventory_rows=inv_rows,
    )
    normal_cols = [c for c in author_df.columns if c not in set(ANOMALOUS_COLUMNS)]
    normal_audits = analyze_anomalous_columns(
        target_columns=normal_cols,
        author_df=author_df,
        ncbi_df=ncbi_df,
        crosswalk_df=crosswalk_df,
        match_records=match_records,
        sim_matrices=sim_matrices,
        inventory_rows=inv_rows,
    )

    normal_ratios = [
        x.ratio_shared_genes for x in normal_audits if x.ratio_shared_genes is not None
    ]
    normal_log_cpm_corrs = [
        x.corr_pearson_log_cpm for x in normal_audits if x.corr_pearson_log_cpm is not None
    ]
    normal_ov = [
        x.overlap_vs_isolated_median_ratio["opposite_strand_overlapping_genes_median_ratio"]
        for x in normal_audits
        if x.overlap_vs_isolated_median_ratio.get("opposite_strand_overlapping_genes_median_ratio")
        is not None
    ]
    normal_iso = [
        x.overlap_vs_isolated_median_ratio["isolated_non_overlapping_genes_median_ratio"]
        for x in normal_audits
        if x.overlap_vs_isolated_median_ratio.get("isolated_non_overlapping_genes_median_ratio")
        is not None
    ]
    normal_baseline = {
        "n_normal_columns": len(normal_audits),
        "ratio_shared_genes_min": round(float(np.min(normal_ratios)), 6),
        "ratio_shared_genes_median": round(float(np.median(normal_ratios)), 6),
        "ratio_shared_genes_max": round(float(np.max(normal_ratios)), 6),
        "corr_pearson_log_cpm_min": round(float(np.min(normal_log_cpm_corrs)), 6),
        "corr_pearson_log_cpm_median": round(float(np.median(normal_log_cpm_corrs)), 6),
        "median_overlap_gene_ratio": round(float(np.median(normal_ov)), 6),
        "median_isolated_gene_ratio": round(float(np.median(normal_iso)), 6),
    }

    anom_dicts = [a.model_dump() for a in anomalies]
    pd.DataFrame(
        [
            {
                "author_column": a.author_column,
                "sample_index": a.sample_index,
                "proposed_positional_gsm": a.proposed_positional_gsm,
                "matched_gsm": a.matched_gsm,
                "mapping_classification": a.mapping_classification,
                "lesion_code": a.lesion_code,
                "geo_donor_id": a.geo_donor_id,
                "sra_total_spots": a.sra_total_spots,
                "author_total_all": a.author_total_counts_all_genes,
                "ncbi_total_all": a.ncbi_total_counts_all_genes,
                "ratio_all_genes": a.ratio_all_genes,
                "ratio_shared_genes": a.ratio_shared_genes,
                "author_nonzero_all": a.author_nonzero_all_genes,
                "ncbi_nonzero_all": a.ncbi_nonzero_all_genes,
                "corr_pearson_log_cpm": a.corr_pearson_log_cpm,
                "corr_spearman_expressed": a.corr_spearman_expressed,
                "median_gene_ratio": a.gene_ratio_quantiles_ncbi_ge10.get("median"),
                "frac_ncbi_ge10_zero_in_author": a.frac_ncbi_ge10_zero_in_author,
                "overlap_median_ratio": a.overlap_vs_isolated_median_ratio.get(
                    "opposite_strand_overlapping_genes_median_ratio"
                ),
                "isolated_median_ratio": a.overlap_vs_isolated_median_ratio.get(
                    "isolated_non_overlapping_genes_median_ratio"
                ),
            }
            for a in anomalies
        ]
    ).to_csv(out_dir / "nine_sample_anomaly_table.csv", index=False)

    _write_json(
        out_dir / "nine_sample_anomaly_audit.json",
        {
            "provenance": build_provenance(
                transformation=(
                    "Per-sample count-ratio, zero-fraction, biotype, chromosome, and "
                    "opposite-strand overlap audit for 9 low-depth author columns vs 89 baseline"
                ),
                sources=sources[:3],
                limitations=[
                    (
                        "No SRA FASTQ reads were downloaded; strandedness and resequencing "
                        "hypotheses are evaluated via count-matrix and genomic-overlap signatures."
                    ),
                ],
            ).model_dump(),
            "normal_89_baseline": normal_baseline,
            "anomalous_columns": anom_dicts,
        },
    )

    # 5. Missing NCBI sample (GSM4114316) investigation
    g21_match = next(m for m in match_records if m.author_column == "G58-21")
    g21_inv = next(r for r in inv_rows if r["gsm_accession"] == "GSM4114316")
    g21_counts = author_df["G58-21"]
    missing_investigation = {
        "provenance": build_provenance(
            transformation=(
                "Forensic check of omitted NCBI sample GSM4114316 across GEO metadata, "
                "SRA metadata, and author matrix G58-21"
            ),
            sources=sources,
            limitations=[
                (
                    "NCBI does not publish a per-sample exclusion log for GSE138614; omission "
                    "is evaluated against documented NCBI GEO RNA-seq rules (>50% HISAT2 "
                    "alignment threshold) without asserting unproven run-level alignment."
                ),
            ],
        ).model_dump(),
        "gsm_accession": "GSM4114316",
        "sample_title": g21_inv["sample_title"],
        "geo_donor_id": g21_inv["geo_donor_id"],
        "lesion_code": g21_inv["lesion_code"],
        "sra_experiment": g21_inv["sra_experiment"],
        "sra_run": g21_inv["sra_run"],
        "sra_total_spots": int(g21_inv["sra_total_spots"]),
        "present_in_ncbi_matrix": "GSM4114316" in ncbi_df.columns,
        "candidate_author_column": "G58-21",
        "candidate_author_mapping_classification": g21_match.mapping_classification,
        "author_g58_21_total_counts": int(g21_counts.sum()),
        "author_g58_21_nonzero_genes": int((g21_counts > 0).sum()),
        "author_g58_21_max_gene_count": int(g21_counts.max()),
        "author_g58_21_best_ncbi_match": g21_match.best_gsm_log_cpm,
        "author_g58_21_best_ncbi_log_cpm_r": g21_match.best_score_log_cpm,
        "author_g58_21_best_ncbi_margin": g21_match.margin_log_cpm,
        "documented_ncbi_pipeline_rule": (
            "NCBI GEO automated RNA-seq counts pipeline (HISAT2 + featureCounts, GRCh38.p13 "
            "Annotation Release 109.20190905) requires runs to achieve >50% genome alignment rate "
            "to be included; runs failing alignment or pipeline QC thresholds are omitted."
        ),
        "exact_omission_cause_verified": False,
        "omission_assessment": (
            "GSM4114316 has a valid public SRA run (SRR10248424, 341,959 read pairs - 182x below "
            "the 62.1M cohort median) and nonzero counts in candidate column G58-21 (25,138 "
            "counts, 6,932 nonzero genes; ~7.4% of SRA read pairs). Omission from NCBI counts is "
            "consistent with NCBI's >50% HISAT2 alignment / run-QC gate, but exact HISAT2 "
            "alignment percentage is unpublished and unverified without aligning FASTQs."
        ),
    }
    _write_json(out_dir / "missing_sample_investigation.json", missing_investigation)

    # 6. Matrix-level structural comparison
    author_profile = build_matrix_profile(
        label="Author count matrix (GSE138614_countMatrix.txt.gz)",
        local_relative_path="data/raw/geo/GSE138614/original/GSE138614_countMatrix.txt.gz",
        df=author_df,
        gene_id_system="Versioned Ensembl (58,196 ENSG*.v + 45 *_PAR_Y)",
        sample_id_system="Undocumented lab IDs (G58-1..G58-98)",
        missing_inventory_samples=[],
    )
    ncbi_missing = [
        r["gsm_accession"] for r in inv_rows if r["gsm_accession"] not in ncbi_df.columns
    ]
    ncbi_profile = build_matrix_profile(
        label="NCBI GRCh38.p13 raw counts (GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz)",
        local_relative_path=(
            "data/raw/geo/GSE138614/original/GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz"
        ),
        df=ncbi_df,
        gene_id_system="NCBI RefSeq GeneID (Annotation Release 109.20190905)",
        sample_id_system="Direct GEO GSM accessions (GSM4114296..GSM4114393 minus GSM4114316)",
        missing_inventory_samples=ncbi_missing,
    )
    _write_json(
        out_dir / "matrix_level_comparison.json",
        {
            "provenance": build_provenance(
                transformation=(
                    "Side-by-side structural comparison of raw author and NCBI count matrices"
                ),
                sources=sources[:3],
            ).model_dump(),
            "author_matrix": author_profile.model_dump(),
            "ncbi_matrix": ncbi_profile.model_dump(),
            "shared_1to1_genes": gene_summary.shared_strict_1to1_genes,
        },
    )

    # 7. Justified descriptive QC: rRNA profile, sex/near-duplicate QC, and descriptive PCA
    rrna_summary, rrna_df = compute_rrna_and_biotype_profile(
        ncbi_df=ncbi_df,
        annot_df=annot_df,
        inv_df=inv_df,
    )
    rrna_df.to_csv(out_dir / "ncbi_rrna_profile.csv", index=False)
    _write_json(
        out_dir / "rrna_contamination_audit.json",
        {
            "provenance": build_provenance(
                transformation=(
                    "Per-sample RefSeq rRNA and protein-coding read fraction audit "
                    "across all 97 NCBI GSMs"
                ),
                sources=sources[:3],
                limitations=[
                    (
                        "rRNA percentages are measured against NCBI RefSeq Annotation Release "
                        "109.20190905 GeneType=='rRNA' loci; unaligned reads are excluded."
                    ),
                ],
            ).model_dump(),
            "summary": rrna_summary,
        },
    )

    sex_dup_qc = compute_sex_and_duplicate_qc(
        author_df=author_df,
        ncbi_df=ncbi_df,
        crosswalk_df=crosswalk_df,
        inv_df=inv_df,
        expected_donor_sex=PUBLISHED_DONOR_SEX,
    )
    _write_json(
        out_dir / "sample_identity_qc_flags.json",
        {
            "provenance": build_provenance(
                transformation=(
                    "Sex-chromosome marker audit (XIST vs UTY/DDX3Y/KDM5D/RPS4Y1) and "
                    "within-NCBI gene-centered near-duplicate detection (z_r >= 0.85)"
                ),
                sources=sources[:3],
                limitations=[
                    (
                        "Expression-based sex and correlation checks detect severe sample-identity "
                        "anomalies without proving which upstream step introduced them; genotype "
                        "concordance from raw reads would be required to resolve swaps."
                    ),
                ],
            ).model_dump(),
            "results": sex_dup_qc,
        },
    )

    ncbi_qc = compute_descriptive_pca_and_boundary_qc(
        counts_df=ncbi_df,
        sample_meta=inv_df,
        sample_id_col="gsm_accession",
    )
    pd.DataFrame(ncbi_qc["sample_qc_table"]).to_csv(out_dir / "ncbi_sample_qc.csv", index=False)

    annot_indexed = annot_df.set_index("GeneID")
    non_rrna_ids = annot_indexed.reindex(ncbi_df.index)["GeneType"].fillna("unknown")
    ncbi_non_rrna_df = ncbi_df.loc[non_rrna_ids[non_rrna_ids != "rRNA"].index]
    ncbi_non_rrna_qc = compute_descriptive_pca_and_boundary_qc(
        counts_df=ncbi_non_rrna_df,
        sample_meta=inv_df,
        sample_id_col="gsm_accession",
    )
    pd.DataFrame(ncbi_non_rrna_qc["sample_qc_table"]).to_csv(
        out_dir / "ncbi_non_rrna_sample_qc.csv", index=False
    )

    author_meta = inv_df.copy()
    author_meta["author_column"] = author_meta["sample_index"].map(lambda i: f"G58-{i}")
    author_qc = compute_descriptive_pca_and_boundary_qc(
        counts_df=author_df,
        sample_meta=author_meta,
        sample_id_col="author_column",
    )
    pd.DataFrame(author_qc["sample_qc_table"]).to_csv(out_dir / "author_sample_qc.csv", index=False)

    qc_summary = {
        "provenance": build_provenance(
            transformation=(
                "Descriptive log2(CPM+1) PCA (top 2000 HVGs) on NCBI raw (97), "
                "NCBI non-rRNA (97), and Author (98) matrices without batch correction"
            ),
            sources=sources[:3],
            limitations=[
                (
                    "PCA clustering alone does not prove technical batch effects; lesion "
                    "categories are partitioned across Sample_1..63 vs Sample_64..98."
                ),
                "No sva correction, batch regression, or sample filtering was applied.",
            ],
        ).model_dump(),
        "ncbi_97_raw_qc": {k: v for k, v in ncbi_qc.items() if k != "sample_qc_table"},
        "ncbi_97_non_rrna_qc": {
            k: v for k, v in ncbi_non_rrna_qc.items() if k != "sample_qc_table"
        },
        "author_98_qc": {k: v for k, v in author_qc.items() if k != "sample_qc_table"},
    }
    _write_json(out_dir / "descriptive_qc_summary.json", qc_summary)

    # 8. Master reconciliation summary
    master = {
        "provenance": build_provenance(
            transformation=(
                "Master BIO-008 GSE138614 matrix reconciliation, sample identity, "
                "anomaly, and QC summary"
            ),
            sources=sources,
        ).model_dump(),
        "gene_harmonization": gene_summary.model_dump(),
        "sample_matching_summary": {
            "total_author_columns": len(match_records),
            "total_ncbi_columns": len(ncbi_df.columns),
            "classification_counts": cls_counts,
            "positional_agreement_counts": agrees_pos_counts,
        },
        "normal_89_baseline": normal_baseline,
        "rrna_contamination_summary": rrna_summary,
        "sex_and_duplicate_qc_summary": {
            "author_sex_mismatches": sex_dup_qc["author_sex_mismatches"],
            "ncbi_sex_mismatches": sex_dup_qc["ncbi_sex_mismatches"],
            "n_cross_donor_near_duplicate_pairs": sum(
                1
                for p in sex_dup_qc["within_ncbi_pairs_zscore_ge_085"]
                if not p["same_labeled_donor"]
            ),
        },
        "anomalous_9_summary": [
            {
                "author_column": a.author_column,
                "matched_gsm": a.matched_gsm,
                "mapping_classification": a.mapping_classification,
                "ratio_shared_genes": a.ratio_shared_genes,
                "corr_pearson_log_cpm": a.corr_pearson_log_cpm,
                "corr_spearman_expressed": a.corr_spearman_expressed,
                "overlap_median_ratio": a.overlap_vs_isolated_median_ratio.get(
                    "opposite_strand_overlapping_genes_median_ratio"
                ),
                "isolated_median_ratio": a.overlap_vs_isolated_median_ratio.get(
                    "isolated_non_overlapping_genes_median_ratio"
                ),
            }
            for a in anomalies
        ],
        "missing_sample": {
            "gsm_accession": "GSM4114316",
            "present_in_ncbi": False,
            "author_g58_21_total_counts": int(g21_counts.sum()),
            "exact_omission_cause_verified": False,
        },
        "ncbi_raw_qc_pc_associations": ncbi_qc["pc_associations"],
        "ncbi_non_rrna_qc_pc_associations": ncbi_non_rrna_qc["pc_associations"],
        "author_qc_pc_associations": author_qc["pc_associations"],
    }
    _write_json(out_dir / "reconciliation_summary.json", master)

    if args.json:
        print(json.dumps(master, indent=2))
    else:
        print("=== BIO-008 GSE138614 Forensic Reconciliation Summary ===")
        print(
            f"1:1 Shared Genes      : {gene_summary.shared_strict_1to1_genes:,} "
            f"(author={gene_summary.author_total_rows:,}, ncbi={gene_summary.ncbi_total_rows:,}, "
            f"PAR_Y_excl={gene_summary.par_y_excluded_from_1to1}, "
            f"ncbi_empty_ens={gene_summary.ncbi_annot_empty_ensembl:,}, "
            f"ncbi_ambig_ens_rows={gene_summary.ncbi_annot_rows_with_ambiguous_ensembl})"
        )
        print(f"Matching Classes      : {cls_counts}")
        print(f"Positional Agreement  : {agrees_pos_counts}")
        print(f"Normal 89 Baseline    : {normal_baseline}")
        print("\n--- 9 Anomalous Author Columns ---")
        for a in anomalies:
            ov = a.overlap_vs_isolated_median_ratio.get(
                "opposite_strand_overlapping_genes_median_ratio"
            )
            iso = a.overlap_vs_isolated_median_ratio.get(
                "isolated_non_overlapping_genes_median_ratio"
            )
            print(
                f"  {a.author_column:6s} -> {str(a.matched_gsm):10s} "
                f"[{a.mapping_classification:18s}] "
                f"| ratio_sh={str(a.ratio_shared_genes):>8s} "
                f"| logCPM_r={str(a.corr_pearson_log_cpm):>8s} "
                f"| spExpr_r={str(a.corr_spearman_expressed):>8s} "
                f"| ov_med={str(ov):>8s} vs iso_med={str(iso):>8s}"
            )
        print("\n--- Descriptive QC (NCBI 97 GSMs) PC1-PC3 ---")
        for row in ncbi_qc["pc_associations"][:3]:
            print(" ", row)
        print("  Sentinels (NCBI):", ncbi_qc["sentinels"])
        print("\n--- Descriptive QC (Author 98 Cols) PC1-PC3 ---")
        for row in author_qc["pc_associations"][:3]:
            print(" ", row)
        print(f"\nArtifacts written to: {RECONCILIATION_OUTPUT_DIR}/")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
