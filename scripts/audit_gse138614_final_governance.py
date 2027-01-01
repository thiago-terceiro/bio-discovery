"""BIO-008.2 final annotation audit, QC threshold robustness, and governance specification CLI."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

import pandas as pd
import yaml

from biodiscovery.acquisition import compute_sha256, verify_manifest
from biodiscovery.environment import find_project_root
from biodiscovery.gse138614 import MANIFEST_RELATIVE_PATH, SAMPLE_INVENTORY_RELATIVE_PATH
from biodiscovery.qc_governance import classify_rrna_and_related_features
from biodiscovery.qc_governance_final import (
    audit_non_active_features,
    audit_sex_marker_threshold_robustness,
    build_author_concordance_design,
    build_paired_cohort_sensitivity_sets,
    build_proposed_yaml_policy,
    build_sample_governance_decision_matrix,
)
from biodiscovery.reconciliation import (
    build_provenance,
    load_count_matrix_tsv,
    load_manifest_sources,
    load_sample_inventory,
)

BIO008_RECONCILIATION_DIR = "data/interim/geo/GSE138614/reconciliation"
BIO008_1_GOVERNANCE_DIR = "data/interim/geo/GSE138614/qc-governance"
BIO008_2_FINAL_DIR = "data/interim/geo/GSE138614/qc-governance-final"


def _write_json(path: Path, payload: dict[str, Any]) -> None:
    path.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Run BIO-008.2 annotation audit (1,610 non-active features), sex-marker threshold "
            "robustness, governance decision matrix, paired sensitivity sets, author concordance "
            "design, and INACTIVE YAML policy proposal without modifying upstream outputs."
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

    # 1. Pre-flight immutability check on all 5 raw BIO-007 files
    manifest_check = verify_manifest(MANIFEST_RELATIVE_PATH, project_root=root)
    if not manifest_check.valid:
        print("Error: Raw files failed manifest verification:", file=sys.stderr)
        for issue in manifest_check.issues:
            print(f"  - {issue.local_relative_path}: {issue.reason}", file=sys.stderr)
        return 1

    sources = load_manifest_sources(manifest_path, project_root=root)
    raw_dir = root / "data/raw/geo/GSE138614/original"
    rec_dir = root / BIO008_RECONCILIATION_DIR
    gov1_dir = root / BIO008_1_GOVERNANCE_DIR
    out_dir = root / BIO008_2_FINAL_DIR
    out_dir.mkdir(parents=True, exist_ok=True)

    # Read-only load of immutable raw inputs and prior approved artifacts
    ncbi_df = load_count_matrix_tsv(raw_dir / "GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz")
    annot_df = pd.read_csv(
        raw_dir / "Human.GRCh38.p13.annot.tsv.gz",
        sep="\t",
        dtype={"GeneID": str, "EnsemblGeneID": str},
        low_memory=False,
    )
    inv_df = pd.DataFrame(load_sample_inventory(root / SAMPLE_INVENTORY_RELATIVE_PATH))
    inv_df["sample_index"] = inv_df["sample_index"].astype(int)

    gene_cw = pd.read_parquet(rec_dir / "gene_crosswalk_1to1.parquet")
    sample_cw = pd.read_csv(rec_dir / "proposed_crosswalk.csv")
    rrna_qc_df = pd.read_csv(gov1_dir / "per_sample_rrna_qc.csv")
    sex_df = pd.read_csv(gov1_dir / "sex_marker_evidence.csv")
    pairs_df = pd.read_csv(gov1_dir / "near_duplicate_pairs.csv")

    _, rrna_feat_meta = classify_rrna_and_related_features(annot_df, ncbi_df)
    feature_class_map = rrna_feat_meta["feature_to_class"]

    # 2. Full audit of the 1,610 non-active features
    na_full_df, na_ev_df, na_summary = audit_non_active_features(annot_df, ncbi_df)
    na_full_df.to_csv(out_dir / "non_active_feature_audit.csv", index=False)
    na_ev_df.to_csv(out_dir / "non_active_overlap_and_replacement_evidence.csv", index=False)
    _write_json(
        out_dir / "non_active_feature_audit_summary.json",
        {
            "provenance": build_provenance(
                transformation=(
                    "Exhaustive audit of all 1,610 Status!='active' NCBI annotation features, "
                    "coordinate overlaps, active replacement IDs, and Strategy C vs C_narrow"
                ),
                sources=sources[1:3],
                limitations=[
                    "No features are summed, merged, or remapped.",
                ],
            ).model_dump(),
            "pyyaml_version": yaml.__version__,
            "summary": na_summary,
        },
    )

    # 3. Sex-marker threshold robustness
    sens_df, stab_df, sens_summary = audit_sex_marker_threshold_robustness(sex_df, inv_df)
    sens_df.to_csv(out_dir / "sex_marker_threshold_sensitivity.csv", index=False)
    stab_df.to_csv(out_dir / "sex_marker_sample_stability.csv", index=False)
    _write_json(
        out_dir / "sex_marker_robustness_audit.json",
        {
            "provenance": build_provenance(
                transformation=(
                    "13-regime perturbation audit of 10-marker sex-chromosome descriptive QC "
                    "cutoffs and depth sensitivity across all 98 samples"
                ),
                sources=sources[:3],
                limitations=[
                    sens_summary["threshold_provenance_note"],
                    sens_summary["stability_vs_identity_note"],
                ],
            ).model_dump(),
            "pyyaml_version": yaml.__version__,
            "summary": sens_summary,
        },
    )

    # 4. Sample governance decision matrix & adjudications
    full_gov_df, flagged_gov_df, adjudication = build_sample_governance_decision_matrix(
        inv_df=inv_df,
        rrna_qc_df=rrna_qc_df,
        sex_df=sex_df,
        sample_stability_df=stab_df,
        pairs_df=pairs_df,
        crosswalk_df=sample_cw,
        ncbi_df=ncbi_df,
        feature_class_map=feature_class_map,
    )
    full_gov_df.to_csv(out_dir / "full_sample_governance_matrix.csv", index=False)
    flagged_gov_df.to_csv(out_dir / "flagged_sample_governance_matrix.csv", index=False)
    _write_json(
        out_dir / "sample_governance_adjudication.json",
        {
            "provenance": build_provenance(
                transformation=(
                    "Sample governance decision matrix (98 total, all flagged separated) and "
                    "evidence-based adjudication without automatic exclusions or reassignments"
                ),
                sources=sources,
                limitations=[
                    "No donor, sex, or GSM reassignments performed.",
                ],
            ).model_dump(),
            "pyyaml_version": yaml.__version__,
            "adjudication": adjudication,
        },
    )

    # 5. Reproducible paired cohort sensitivity sets
    paired_mem_df, paired_sets = build_paired_cohort_sensitivity_sets(full_gov_df)
    paired_mem_df.to_csv(out_dir / "paired_cohort_sensitivity_membership.csv", index=False)
    _write_json(
        out_dir / "paired_cohort_sensitivity_sets.json",
        {
            "provenance": build_provenance(
                transformation=(
                    "Reproducible exploratory sensitivity sample sets across 7 candidate paired "
                    "progressive MS donors"
                ),
                sources=sources,
                limitations=[
                    "Exploratory sensitivity sets only; small n=7 donor cohort cannot establish "
                    "confirmatory inference.",
                ],
            ).model_dump(),
            "pyyaml_version": yaml.__version__,
            "paired_cohort": paired_sets,
        },
    )

    # 6. Author matrix matched concordance design
    concord_map_df, concord_design = build_author_concordance_design(
        decision_df=full_gov_df,
        sensitivity_membership_df=paired_mem_df,
        gene_cw_df=gene_cw,
        feature_class_map=feature_class_map,
    )
    concord_map_df.to_csv(out_dir / "author_matrix_concordance_sample_map.csv", index=False)
    _write_json(
        out_dir / "author_matrix_concordance_design.json",
        {
            "provenance": build_provenance(
                transformation=(
                    "Matched technical quantification concordance design between NCBI Strategy C "
                    "and Author matrix (excluding ambiguous triplet and omitted G58-21)"
                ),
                sources=sources[:3],
                limitations=[
                    concord_design["epistemic_framing"],
                ],
            ).model_dump(),
            "pyyaml_version": yaml.__version__,
            "concordance_design": concord_design,
        },
    )

    # 7. Proposed versioned YAML policy (INACTIVE proposal only)
    policy_dict, policy_yaml = build_proposed_yaml_policy(
        non_active_summary=na_summary,
        sens_summary=sens_summary,
        paired_sets=paired_sets,
        concordance_design=concord_design,
        decision_df=full_gov_df,
    )
    yaml_path = out_dir / "gse138614-preprocessing-policy-proposal.v0.1.yaml"
    yaml_path.write_text(policy_yaml, encoding="utf-8")

    # 8. Master provenance index with SHA-256 of all generated artifacts
    artifact_hashes = {
        p.name: compute_sha256(p)
        for p in sorted(out_dir.iterdir())
        if p.is_file() and p.name != "final_qc_governance_summary.json"
    }
    master = {
        "provenance": build_provenance(
            transformation=(
                "Master BIO-008.2 annotation audit, threshold robustness & governance spec"
            ),
            sources=sources,
            limitations=[
                (
                    "Proposed YAML policy is INACTIVE "
                    "(status=proposed_inactive_pending_owner_approval)."
                ),
            ],
        ).model_dump(),
        "pyyaml_version": yaml.__version__,
        "non_active_feature_summary": {
            "total_non_active_features": na_summary["total_non_active_features"],
            "total_non_active_counts": na_summary["total_non_active_counts"],
            "category_summary": na_summary["category_summary"],
            "strategy_c_vs_narrow_comparison": na_summary["strategy_c_vs_narrow_comparison"],
        },
        "sex_marker_robustness_summary": {
            "historical_exact_match": sens_summary["historical_bio008_1_preserved_exact_match"],
            "stability_category_counts": sens_summary["stability_category_counts"],
            "changed_in_any_regime_count": len(sens_summary["changed_in_any_regime_samples"]),
        },
        "governance_treatments_98": adjudication["treatment_counts_all_98"],
        "flagged_samples_count": adjudication["flagged_count"],
        "paired_sensitivity_summary": {
            k: {
                "eligible_donors": v["eligible_donor_count"],
                "ineligible_donors": v["ineligible_donors"],
                "nawm": v["total_nawm_retained"],
                "focal": v["total_focal_retained"],
                "total": v["total_samples_retained"],
                "single_state_donors": v["donors_with_single_sample_in_either_state"],
            }
            for k, v in paired_sets["scenarios"].items()
        },
        "author_concordance_summary": {
            "matched_strategy_c_1to1_genes": concord_design["shared_gene_universe"][
                "matched_strategy_c_1to1_genes"
            ],
            "shared_sample_sets": concord_design["shared_sample_sets"],
        },
        "policy_proposal_status": {
            "policy_version": policy_dict["policy_version"],
            "status": policy_dict["status"],
            "activated": policy_dict["activated"],
            "consumable_by_pipeline": policy_dict["consumable_by_pipeline"],
        },
        "generated_artifact_sha256": artifact_hashes,
    }
    _write_json(out_dir / "final_qc_governance_summary.json", master)

    if args.json:
        print(json.dumps(master, indent=2))
    else:
        print("=== BIO-008.2 Final Annotation Audit, Threshold Robustness & Governance Spec ===")
        print(
            f"Non-active 1,610 : total={na_summary['total_non_active_counts']:,} counts | "
            f"overlaps_active={na_summary['overlap_summary']['overlaps_any_active_feature']} | "
            f"rep_in_ncbi={na_summary['overlap_summary']['has_active_replacement_in_ncbi']}"
        )
        print(
            f"Sex stability    : {sens_summary['stability_category_counts']} "
            f"(historical exact match={sens_summary['historical_bio008_1_preserved_exact_match']})"
        )
        print(
            f"Governance (98)  : {adjudication['treatment_counts_all_98']} "
            f"| flagged={adjudication['flagged_count']}"
        )
        print("--- Paired Sensitivity Sets ---")
        for k, v in paired_sets["scenarios"].items():
            singles = v["donors_with_single_sample_in_either_state"]
            print(
                f"  {k:40s}: {v['eligible_donor_count']}/7 donors "
                f"(NAWM={v['total_nawm_retained']}, Focal={v['total_focal_retained']}, "
                f"Total={v['total_samples_retained']}, 1-sample={singles})"
            )
        n_matched_genes = concord_design["shared_gene_universe"]["matched_strategy_c_1to1_genes"]
        sample_set_counts = {
            k: v["n_samples"] for k, v in concord_design["shared_sample_sets"].items()
        }
        print(
            f"Author Concordance: {n_matched_genes} 1:1 active non-rRNA genes | "
            f"sample_sets={sample_set_counts}"
        )
        print(
            f"YAML Proposal    : {yaml_path.name} (activated={policy_dict['activated']}, "
            f"status={policy_dict['status']})"
        )
        print(f"Outputs written  : {BIO008_2_FINAL_DIR}/ ({len(artifact_hashes) + 1} files)")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
