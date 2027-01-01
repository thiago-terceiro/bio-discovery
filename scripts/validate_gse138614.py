"""Read-only structural count-matrix and metadata consistency validation for GSE138614."""

from __future__ import annotations

import argparse
import sys

from biodiscovery.acquisition import verify_manifest
from biodiscovery.environment import find_project_root
from biodiscovery.gse138614 import (
    MANIFEST_RELATIVE_PATH,
    SAMPLE_INVENTORY_RELATIVE_PATH,
    VALIDATION_OUTPUT_DIR,
    assess_metadata_consistency,
    parse_geo_family_soft,
    parse_geo_series_matrix,
    validate_count_matrix_file,
)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Validate acquired GSE138614 count matrices and compare GEO metadata "
            "against BIO-003 sample inventory without modifying raw files."
        )
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="Print combined JSON summary to stdout.",
    )
    args = parser.parse_args(argv)

    root = find_project_root()

    # Step 1: Confirm raw files match acquisition manifest before parsing
    manifest_check = verify_manifest(MANIFEST_RELATIVE_PATH, project_root=root)
    if not manifest_check.valid:
        print("Error: Raw files failed manifest verification before validation:", file=sys.stderr)
        for issue in manifest_check.issues:
            print(f"  - {issue.local_relative_path}: {issue.reason}", file=sys.stderr)
        return 1

    raw_dir = root / "data/raw/geo/GSE138614/original"
    author_rel = "data/raw/geo/GSE138614/original/GSE138614_countMatrix.txt.gz"
    ncbi_rel = "data/raw/geo/GSE138614/original/GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz"

    author_report = validate_count_matrix_file(
        raw_dir / "GSE138614_countMatrix.txt.gz",
        relative_path=author_rel,
    )
    ncbi_report = validate_count_matrix_file(
        raw_dir / "GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz",
        relative_path=ncbi_rel,
    )

    soft_records = parse_geo_family_soft(raw_dir / "GSE138614_family.soft.gz")
    series_records = parse_geo_series_matrix(raw_dir / "GSE138614_series_matrix.txt.gz")

    metadata_report = assess_metadata_consistency(
        inventory_path=root / SAMPLE_INVENTORY_RELATIVE_PATH,
        soft_records=soft_records,
        series_matrix_records=series_records,
        author_matrix_columns=author_report.sample_columns_in_source_order,
        ncbi_matrix_columns=ncbi_report.sample_columns_in_source_order,
        inventory_relative_path=SAMPLE_INVENTORY_RELATIVE_PATH,
    )

    out_dir = root / VALIDATION_OUTPUT_DIR
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "author_count_matrix_validation.json").write_text(
        author_report.model_dump_json(indent=2) + "\n", encoding="utf-8"
    )
    (out_dir / "ncbi_count_matrix_validation.json").write_text(
        ncbi_report.model_dump_json(indent=2) + "\n", encoding="utf-8"
    )
    (out_dir / "metadata_consistency_report.json").write_text(
        metadata_report.model_dump_json(indent=2) + "\n", encoding="utf-8"
    )

    if args.json:
        import json

        combined = {
            "manifest_verification": manifest_check.model_dump(),
            "author_count_matrix": author_report.model_dump(),
            "ncbi_count_matrix": ncbi_report.model_dump(),
            "metadata_consistency": metadata_report.model_dump(),
        }
        print(json.dumps(combined, indent=2))
    else:
        print("=== GSE138614 Structural & Metadata Validation ===")
        print(
            "Manifest verification : PASS "
            f"({manifest_check.files_passed}/{manifest_check.files_checked})"
        )
        for label, rep in [
            ("Author count matrix", author_report),
            ("NCBI GRCh38.p13 counts", ncbi_report),
        ]:
            print(f"\n--- {label} ({rep.file_relative_path}) ---")
            print(
                f"  Format / Header    : {rep.delimiter}-delimited | "
                f"{rep.header_style} (gene col={rep.gene_id_column_name})"
            )
            print(
                f"  Dimensions         : {rep.n_gene_rows:,} rows x {rep.n_sample_columns} samples"
            )
            print(f"  Gene ID patterns   : {rep.gene_id_pattern_summary}")
            print(
                f"  Duplicate IDs      : genes={rep.n_duplicate_gene_ids}, "
                f"samples={rep.n_duplicate_sample_ids}"
            )
            print(
                f"  Values check       : {rep.representation_assessment} "
                f"(min={rep.min_value}, max={rep.max_value})"
            )
            print(
                f"  Missing/Neg/NonInt : missing={rep.n_missing_values}, "
                f"neg={rep.n_negative_values}, non_int={rep.n_non_integer_values}, "
                f"malformed={rep.n_malformed_rows}"
            )
            print(
                f"  Zero rows / cols   : zero_rows={rep.n_zero_count_rows:,}, "
                f"zero_cols={rep.n_zero_count_columns}"
            )
            if rep.lowest_depth_samples:
                low = rep.lowest_depth_samples[0]
                high = rep.highest_depth_samples[0]
                print(
                    f"  Lowest total count : {low.sample_id} "
                    f"({int(low.total_counts):,}, {low.nonzero_genes:,} nonzero genes)"
                )
                print(
                    f"  Highest total count: {high.sample_id} "
                    f"({int(high.total_counts):,}, {high.nonzero_genes:,} nonzero genes)"
                )

        print("\n--- Metadata Consistency vs BIO-003 Inventory ---")
        print(f"  Inventory rows     : {metadata_report.inventory_row_count}")
        print(
            f"  GEO SOFT / Matrix  : {metadata_report.soft_gsm_count} / "
            f"{metadata_report.series_matrix_gsm_count} "
            f"(exact match={metadata_report.soft_vs_series_matrix_exact_match})"
        )
        print(
            f"  GSM set / order    : set={metadata_report.gsm_set_exact_match}, "
            f"order={metadata_report.gsm_order_exact_match}"
        )
        print(
            f"  Title/Donor/Diag   : {metadata_report.sample_title_exact_match} / "
            f"{metadata_report.geo_donor_id_exact_match} / {metadata_report.diagnosis_exact_match}"
        )
        print(
            f"  Lesion/BioS/SRX    : {metadata_report.lesion_type_exact_match} / "
            f"{metadata_report.biosample_exact_match} / "
            f"{metadata_report.sra_experiment_exact_match}"
        )
        print(f"  Author cols mode   : {metadata_report.author_matrix_column_match_mode}")
        print(f"  NCBI GSM match     : {metadata_report.ncbi_matrix_gsm_set_exact_match}")
        bp = metadata_report.batch_preservation
        print(
            f"  Batch preservation : Sample_1..63={bp.sample_1_to_63_count}, "
            f"Sample_64..98={bp.sample_64_to_98_count}, "
            f"MS5_Sample_94={bp.ms5_sample_94_present} ({bp.ms5_sample_94_lesion_geo}), "
            f"MS10_Sample_7={bp.ms10_sample_7_present} ({bp.ms10_sample_7_lesion_geo})"
        )
        print(f"  Discrepancies      : {len(metadata_report.discrepancies)}")
        for d in metadata_report.discrepancies:
            print(f"    * {d}")
        print(f"\nValidation artifacts written to: {VALIDATION_OUTPUT_DIR}/")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
