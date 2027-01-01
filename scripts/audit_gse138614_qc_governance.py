"""Independent BIO-008.1 QC evidence audit and provisional sample-governance CLI."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

import pandas as pd

from biodiscovery.acquisition import verify_manifest
from biodiscovery.environment import find_project_root
from biodiscovery.gse138614 import MANIFEST_RELATIVE_PATH, SAMPLE_INVENTORY_RELATIVE_PATH
from biodiscovery.qc_governance import (
    audit_sex_markers_multigene,
    build_donor_audit_and_governance,
    classify_rrna_and_related_features,
    compute_expanded_rrna_qc_and_norm_stability,
    compute_matrix_comparability,
    investigate_near_duplicates,
)
from biodiscovery.reconciliation import (
    build_provenance,
    load_count_matrix_tsv,
    load_manifest_sources,
    load_sample_inventory,
)

QC_GOVERNANCE_OUTPUT_DIR = "data/interim/geo/GSE138614/qc-governance"
BIO008_RECONCILIATION_DIR = "data/interim/geo/GSE138614/reconciliation"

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


def _write_json(path: Path, payload: dict[str, Any]) -> None:
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Run independent BIO-008.1 QC evidence audit (expanded rRNA, multi-marker sex QC, "
            "near-duplicate investigation, 5-scenario donor eligibility, matrix comparability, "
            "and provisional sample governance) without modifying raw or BIO-008 outputs."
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

    # 1. Pre-flight immutability verification of all 5 raw BIO-007 files
    manifest_check = verify_manifest(MANIFEST_RELATIVE_PATH, project_root=root)
    if not manifest_check.valid:
        print("Error: Raw files failed manifest verification:", file=sys.stderr)
        for issue in manifest_check.issues:
            print(f"  - {issue.local_relative_path}: {issue.reason}", file=sys.stderr)
        return 1

    sources = load_manifest_sources(manifest_path, project_root=root)

    raw_dir = root / "data/raw/geo/GSE138614/original"
    rec_dir = root / BIO008_RECONCILIATION_DIR
    out_dir = root / QC_GOVERNANCE_OUTPUT_DIR
    out_dir.mkdir(parents=True, exist_ok=True)

    author_df = load_count_matrix_tsv(raw_dir / "GSE138614_countMatrix.txt.gz")
    ncbi_df = load_count_matrix_tsv(raw_dir / "GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz")
    annot_df = pd.read_csv(
        raw_dir / "Human.GRCh38.p13.annot.tsv.gz",
        sep="\t",
        dtype={"GeneID": str, "EnsemblGeneID": str},
        low_memory=False,
    )
    inv_df = pd.DataFrame(load_sample_inventory(root / SAMPLE_INVENTORY_RELATIVE_PATH))
    inv_df["sample_index"] = inv_df["sample_index"].astype(int)

    # Read-only consumption of BIO-008 gene crosswalk and candidate sample matching table
    gene_cw = pd.read_parquet(rec_dir / "gene_crosswalk_1to1.parquet")
    sample_cw = pd.read_csv(rec_dir / "proposed_crosswalk.csv")

    # 2. Expanded rRNA feature classification & per-sample QC + normalization stability
    rrna_feat_df, rrna_feat_meta = classify_rrna_and_related_features(annot_df, ncbi_df)
    rrna_feat_df.to_csv(out_dir / "expanded_rrna_feature_classification.csv", index=False)

    rrna_qc_df, rrna_qc_summary = compute_expanded_rrna_qc_and_norm_stability(
        ncbi_df=ncbi_df,
        author_df=author_df,
        annot_df=annot_df,
        inv_df=inv_df,
        feature_class_map=rrna_feat_meta["feature_to_class"],
    )
    rrna_qc_df.to_csv(out_dir / "per_sample_rrna_qc.csv", index=False)
    _write_json(
        out_dir / "rrna_qc_evidence_audit.json",
        {
            "provenance": build_provenance(
                transformation=(
                    "Expanded rRNA feature audit (nuclear 45S/28S/18S/5.8S/5S, MT RNR1/RNR2, "
                    "discontinued/secondary rDNA overlap) and descriptive normalization stability"
                ),
                sources=sources[:3],
                limitations=[
                    "90% and 50% rRNA cutoffs are empirical project-specific flags, not universal.",
                    "rRNA removal does not recover depleted non-rRNA libraries.",
                ],
            ).model_dump(),
            "feature_class_summary": rrna_feat_meta["class_summary"],
            "sample_qc_summary": rrna_qc_summary,
        },
    )

    # 3. Multi-marker sex-chromosome descriptive QC audit
    sex_df, sex_summary = audit_sex_markers_multigene(
        author_df=author_df,
        ncbi_df=ncbi_df,
        crosswalk_df=gene_cw,
        inv_df=inv_df,
        rrna_qc_df=rrna_qc_df,
        published_donor_sex=PUBLISHED_DONOR_SEX,
    )
    sex_df.to_csv(out_dir / "sex_marker_evidence.csv", index=False)
    _write_json(
        out_dir / "sex_marker_evidence_audit.json",
        {
            "provenance": build_provenance(
                transformation=(
                    "10-marker sex-chromosome descriptive QC (XIST, TSIX, and 8 non-PAR chrY "
                    "genes) using raw counts and non-rRNA log2(CPM+1) across both matrices"
                ),
                sources=sources[:3],
                limitations=[
                    "Descriptive marker QC only; does not infer corrected sex, donor identity, "
                    "or sample swaps without genotype/SNP verification.",
                ],
            ).model_dump(),
            "summary": sex_summary,
        },
    )

    # 4. Near-duplicate expression investigation across 3 feature sets
    pairs_df, dup_summary = investigate_near_duplicates(
        ncbi_df=ncbi_df,
        author_df=author_df,
        feature_class_map=rrna_feat_meta["feature_to_class"],
        inv_df=inv_df,
        rrna_qc_df=rrna_qc_df,
    )
    pairs_df.to_csv(out_dir / "near_duplicate_pairs.csv", index=False)
    _write_json(
        out_dir / "near_duplicate_investigation.json",
        {
            "provenance": build_provenance(
                transformation=(
                    "Exhaustive 4,656-pair similarity audit across active non-rRNA, "
                    "protein-coding, and expressed non-rRNA genes with top-100 leave-out and MAD"
                ),
                sources=sources[:3],
                limitations=[
                    "Expression similarity cannot prove biological identity or sample duplication "
                    "without SNP/genotype concordance from sequencing reads.",
                ],
            ).model_dump(),
            "summary": dup_summary,
            "flagged_pairs": pairs_df.to_dict("records"),
        },
    )

    # 5. Donor-by-donor paired cohort audit, 5-scenario eligibility, and provisional governance
    paired_audit_df, gov_df, gov_summary = build_donor_audit_and_governance(
        inv_df=inv_df,
        rrna_qc_df=rrna_qc_df,
        sex_df=sex_df,
        pairs_df=pairs_df,
        crosswalk_df=sample_cw,
    )
    paired_audit_df.to_csv(out_dir / "paired_pms_donor_sample_audit.csv", index=False)
    gov_df.to_csv(out_dir / "provisional_sample_governance.csv", index=False)
    _write_json(
        out_dir / "scenario_paired_eligibility.json",
        {
            "provenance": build_provenance(
                transformation=(
                    "Donor-by-donor paired PMS cohort audit across 5+1 explicit exclusion "
                    "scenarios and provisional 98-sample governance classification"
                ),
                sources=sources,
                limitations=[
                    "Provisional governance labels only; zero automatic sample exclusions applied.",
                ],
            ).model_dump(),
            "governance_summary": gov_summary,
        },
    )

    # 6. Matrix comparability & preprocessing sensitivity
    comparability = compute_matrix_comparability(
        ncbi_df=ncbi_df,
        author_df=author_df,
        crosswalk_df=gene_cw,
        rrna_qc_df=rrna_qc_df,
        feature_class_map=rrna_feat_meta["feature_to_class"],
    )
    _write_json(
        out_dir / "matrix_comparability_audit.json",
        {
            "provenance": build_provenance(
                transformation=(
                    "Matrix-level measurement comparability, QC rank stability, and TMM "
                    "normalization sensitivity between NCBI (active non-rRNA) and Author counts"
                ),
                sources=sources[:3],
            ).model_dump(),
            "comparability": comparability,
        },
    )

    # 7. Master BIO-008.1 governance summary JSON
    master = {
        "provenance": build_provenance(
            transformation="Master BIO-008.1 GSE138614 independent QC evidence & governance audit",
            sources=sources,
        ).model_dump(),
        "rrna_audit": {
            "feature_class_summary": rrna_feat_meta["class_summary"],
            "samples_annotated_rrna_gt_90pct": rrna_qc_summary["samples_annotated_rrna_gt_90pct"],
            "samples_annotated_rrna_gt_50pct": rrna_qc_summary["samples_annotated_rrna_gt_50pct"],
            "samples_nuclear_rrna_gt_90pct": rrna_qc_summary["samples_nuclear_rrna_gt_90pct"],
            "samples_nuclear_rrna_gt_50pct": rrna_qc_summary["samples_nuclear_rrna_gt_50pct"],
            "strategy_normalization_stability": rrna_qc_summary["strategy_normalization_stability"],
            "tmm_factor_spearman_across_strategies": rrna_qc_summary[
                "tmm_factor_spearman_across_strategies"
            ],
        },
        "sex_marker_audit": {
            "observation_counts": sex_summary["observation_counts"],
            "n_non_consistent": len(sex_summary["non_consistent_samples"]),
        },
        "near_duplicate_audit": dup_summary,
        "governance_and_scenarios": gov_summary,
        "matrix_comparability": comparability,
    }
    _write_json(out_dir / "qc_governance_summary.json", master)

    if args.json:
        print(json.dumps(master, indent=2))
    else:
        print("=== BIO-008.1 Independent QC Evidence & Sample Governance Audit ===")
        print(
            f"rRNA (>90% / >50%): annotated={rrna_qc_summary['samples_annotated_rrna_gt_90pct']}/"
            f"{rrna_qc_summary['samples_annotated_rrna_gt_50pct']} | "
            f"nuclear_only={rrna_qc_summary['samples_nuclear_rrna_gt_90pct']}/"
            f"{rrna_qc_summary['samples_nuclear_rrna_gt_50pct']}"
        )
        print(f"Sex-marker obs    : {sex_summary['observation_counts']}")
        print(
            f"Near-dup classes  : {dup_summary['classification_counts']} "
            f"| samples={dup_summary['near_duplicate_samples']}"
        )
        print(f"Governance labels : {gov_summary['governance_label_counts']}")
        print("\n--- Paired PMS Donor Eligibility Across Scenarios ---")
        for s_name, s_data in gov_summary["scenario_paired_eligibility"].items():
            print(
                f"  {s_name:36s}: {s_data['eligible_paired_donors']}/7 eligible "
                f"(ineligible={s_data['ineligible_donors']}) | "
                f"NAWM={s_data['total_nawm_retained']}, Focal={s_data['total_focal_retained']}"
            )
        print("\n--- Matrix Comparability ---")
        print(
            f"  libsize Spearman (NCBI raw vs Author): "
            f"{comparability['library_size_rank_spearman_ncbi_raw_vs_author']}"
        )
        print(
            f"  libsize Spearman (NCBI active non-rRNA vs Author): "
            f"{comparability['library_size_rank_spearman_ncbi_active_non_rrna_vs_author']}"
        )
        print(
            f"  TMM Spearman (NCBI active non-rRNA vs Author): "
            f"{comparability['tmm_spearman_ncbi_active_non_rrna_vs_author_all']} | "
            f"shared 26,178: {comparability['tmm_spearman_shared_26178_genes_ncbi_vs_author']}"
        )
        print(f"\nOutputs written to: {QC_GOVERNANCE_OUTPUT_DIR}/")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
