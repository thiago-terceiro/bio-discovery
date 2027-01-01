"""Offline synthetic and contract tests for BIO-009 paired differential expression."""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
import pytest
import yaml

from biodiscovery.bio009_de import (
    SCENARIO_SPECS,
    VALID_EVIDENCE_LABELS,
    aggregate_donor_state_pseudobulk,
    build_bio009_analysis_specification,
    build_strategy_c_feature_universe,
    summarize_cross_scenario_concordance,
    validate_and_build_sample_donor_manifest,
)


def _make_sample_fixture(
    include_gsm3_in_ncbi: bool = True,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, list[str]]:
    inv_rows = [
        (1, "GSM1", "MS1_Sample_1", "MS1", "NAWM"),
        (2, "GSM2", "MS1_Sample_2", "MS1", "AL"),
        (3, "GSM3", "MS1_Sample_76", "MS1", "AL"),
        (4, "GSM4", "MS3_Sample_4", "MS3", "NAWM"),
        (5, "GSM5", "MS3_Sample_5", "MS3", "CA"),
    ]
    inv_df = pd.DataFrame(
        inv_rows,
        columns=["sample_index", "gsm_accession", "sample_title", "geo_donor_id", "lesion_code"],
    )
    gov_df = pd.DataFrame(
        [
            {
                "gsm_accession": "GSM1",
                "author_column": "G58-1",
                "mapping_confidence": "strongly_supported",
                "ncbi_annotated_rrna_pct": 5.0,
                "ncbi_active_non_rrna_counts": 20_000_000.0,
                "proposed_governance_treatment": "retain_candidate",
                "explicit_reason": "Clean",
            },
            {
                "gsm_accession": "GSM2",
                "author_column": "G58-2",
                "mapping_confidence": "strongly_supported",
                "ncbi_annotated_rrna_pct": 8.0,
                "ncbi_active_non_rrna_counts": 18_000_000.0,
                "proposed_governance_treatment": "retain_candidate",
                "explicit_reason": "Clean",
            },
            {
                "gsm_accession": "GSM3",
                "author_column": "G58-3",
                "mapping_confidence": "ambiguous",
                "ncbi_annotated_rrna_pct": 6.5,
                "ncbi_active_non_rrna_counts": 139_000_000.0,
                "proposed_governance_treatment": "possible_duplicate_pending_review",
                "explicit_reason": "Near duplicate",
            },
            {
                "gsm_accession": "GSM4",
                "author_column": "G58-4",
                "mapping_confidence": "strongly_supported",
                "ncbi_annotated_rrna_pct": 4.0,
                "ncbi_active_non_rrna_counts": 22_000_000.0,
                "proposed_governance_treatment": "retain_candidate",
                "explicit_reason": "Clean",
            },
            {
                "gsm_accession": "GSM5",
                "author_column": "G58-5",
                "mapping_confidence": "strongly_supported",
                "ncbi_annotated_rrna_pct": 60.0,
                "ncbi_active_non_rrna_counts": 10_000_000.0,
                "proposed_governance_treatment": "retain_with_qc_flag",
                "explicit_reason": "50-90% rRNA",
            },
        ]
    )
    mem_rows: list[dict[str, Any]] = []
    for gsm in inv_df["gsm_accession"]:
        row: dict[str, Any] = {"gsm_accession": gsm}
        for _, col, _ in SCENARIO_SPECS:
            if col == "Set_1_all_paired_flags_retained":
                row[col] = True
            elif col in {
                "Set_5b_combined_conservative_rrna50",
                "Set_2b_strict_tech_rrna50_or_lt5m",
            }:
                row[col] = gsm not in {"GSM3", "GSM5"}
            else:
                row[col] = gsm != "GSM3"
        mem_rows.append(row)
    mem_df = pd.DataFrame(mem_rows)
    ncbi_cols = ["GSM1", "GSM2", "GSM4", "GSM5"] + (["GSM3"] if include_gsm3_in_ncbi else [])
    return inv_df, gov_df, mem_df, ncbi_cols


def test_sample_donor_manifest_and_duplicate_guards() -> None:
    """Validate GSM checks, duplicate prevention, and blocked-treatment guard in Set_5a."""
    inv_df, gov_df, mem_df, ncbi_cols = _make_sample_fixture(include_gsm3_in_ncbi=True)
    manifest_df, summary = validate_and_build_sample_donor_manifest(
        inv_df, gov_df, mem_df, ncbi_cols
    )
    assert len(manifest_df) == 5
    s5a = summary["scenario_counts"]["Set_5a_combined_conservative_rrna90"]
    assert s5a["n_donors"] == 2
    assert s5a["n_samples_ncbi_included"] == 4

    # Duplicate GSMs in inventory must raise
    dup_inv = pd.concat([inv_df, inv_df.iloc[[0]]], ignore_index=True)
    with pytest.raises(ValueError, match="Duplicate GSM"):
        validate_and_build_sample_donor_manifest(dup_inv, gov_df, mem_df, ncbi_cols)

    # Putting a possible_duplicate sample into Set_5a must raise
    bad_mem = mem_df.copy()
    bad_mem.loc[bad_mem["gsm_accession"] == "GSM3", "Set_5a_combined_conservative_rrna90"] = True
    with pytest.raises(ValueError, match="Blocked treatment"):
        validate_and_build_sample_donor_manifest(inv_df, gov_df, bad_mem, ncbi_cols)


def test_strategy_c_feature_universe_and_pseudobulk_aggregation() -> None:
    """Verify Strategy C filtering excludes rRNA/non-active and sums raw donor-state counts."""
    annot_df = pd.DataFrame(
        [
            ("1", "RNA45SN1", "rRNA", "active", "", "NC_000021.9"),
            ("2", "LOC_DISC", "", "discontinued", "", "NC_000001.11"),
            ("3", "LOC_SEC", "", "secondary", "", "NC_000014.9"),
            ("4", "RN7SL1", "scRNA", "active", "", "NC_000014.9"),
            ("5", "MBP", "protein-coding", "active", "ENSG00000197971", "NC_000018.10"),
        ],
        columns=["GeneID", "Symbol", "GeneType", "Status", "EnsemblGeneID", "ChrAcc"],
    )
    ncbi_df = pd.DataFrame(
        {
            "GSM1": [10000, 50, 200, 200, 500],
            "GSM2": [20000, 60, 300, 300, 900],
            "GSM3": [100, 10, 400, 400, 700],
            "GSM4": [12000, 20, 150, 150, 450],
            "GSM5": [30000, 30, 250, 250, 800],
        },
        index=["1", "2", "3", "4", "5"],
    )

    filt_df, feat_manifest, feat_summary = build_strategy_c_feature_universe(annot_df, ncbi_df)
    assert list(filt_df.index) == ["4", "5"]
    assert feat_summary["excluded_annotated_rrna"] == 1
    assert feat_summary["excluded_non_active_features"] == 2
    assert feat_summary["retained_features"] == 2
    # Must NOT sum secondary LOC_SEC (3) onto RN7SL1 (4)
    assert int(filt_df.loc["4", "GSM1"]) == 200

    # Negative count matrix must raise
    bad_ncbi = ncbi_df.copy()
    bad_ncbi.iloc[0, 0] = -1
    with pytest.raises(ValueError, match="negative"):
        build_strategy_c_feature_universe(annot_df, bad_ncbi)

    inv_df, gov_df, mem_df, ncbi_cols = _make_sample_fixture()
    manifest_df, _ = validate_and_build_sample_donor_manifest(inv_df, gov_df, mem_df, ncbi_cols)
    pb_df, pb_meta = aggregate_donor_state_pseudobulk(
        filt_df, manifest_df, "Set_5a_combined_conservative_rrna90"
    )
    assert list(pb_df.columns) == [
        "MS1__NAWM",
        "MS1__Focal_Lesion",
        "MS3__NAWM",
        "MS3__Focal_Lesion",
    ]
    assert int(pb_df.loc["5", "MS1__Focal_Lesion"]) == 900  # GSM2 only (GSM3 excluded)
    assert int(pb_df.loc["5", "MS3__Focal_Lesion"]) == 800

    # Incomplete pair (Set_5b drops MS3 Focal GSM5 -> MS3 has NAWM only) must raise when required
    with pytest.raises(ValueError, match="Incomplete donor pairs"):
        aggregate_donor_state_pseudobulk(
            filt_df,
            manifest_df,
            "Set_5b_combined_conservative_rrna50",
            require_complete_donors=True,
        )


def test_specification_contract_and_cross_scenario_concordance() -> None:
    """Verify frozen YAML contract labels and cross-scenario concordance calculations."""
    hashes = {
        "GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz": "a" * 64,
        "Human.GRCh38.p13.annot.tsv.gz": "b" * 64,
    }
    feat_sum = {
        "raw_ncbi_features": 39376,
        "excluded_annotated_rrna": 39,
        "excluded_non_active_features": 1610,
        "retained_features": 37727,
    }
    spec_dict, spec_yaml = build_bio009_analysis_specification(
        source_hashes=hashes,
        feature_summary=feat_sum,
        scenario_donor_sample_counts={"Set_5a": {"n_donors": 7, "n_samples_ncbi_included": 48}},
        software_versions={"python_version": "3.12.7"},
    )
    loaded = yaml.safe_load(spec_yaml)
    assert loaded["bio008_2_yaml_activated"] is False
    assert loaded["status"] == "frozen_proposal_pending_owner_review"
    assert spec_dict["gene_universe"]["retained_active_non_rrna_features"] == 37727

    labels: list[str] = []

    def _walk(obj: Any) -> None:
        if isinstance(obj, dict):
            if "evidence_label" in obj:
                labels.append(str(obj["evidence_label"]))
            for v in obj.values():
                _walk(v)
        elif isinstance(obj, list):
            for v in obj:
                _walk(v)

    _walk(loaded)
    assert len(labels) >= 12
    assert set(labels).issubset(VALID_EVIDENCE_LABELS)

    # Cross-scenario concordance check on synthetic DE tables with known flip & dropout
    gids = [f"G{i}" for i in range(20)]
    lfcs = np.array([2.5, -2.1, 1.8, -1.6, *np.linspace(-0.5, 0.5, 16)])
    adjp = np.array([0.001, 0.002, 0.01, 0.02, *[0.5] * 16])
    df_prim = pd.DataFrame(
        {
            "gene_id": gids,
            "symbol": gids,
            "log2_fc": lfcs,
            "test_stat": lfcs * 4.0,
            "adj_p_value": adjp,
        }
    )
    lfcs_alt = lfcs.copy()
    lfcs_alt[2] = -0.2  # Flip G2 in alternative scenario
    adjp_alt = adjp.copy()
    adjp_alt[2] = 0.70
    df_alt = pd.DataFrame(
        {
            "gene_id": gids,
            "symbol": gids,
            "log2_fc": lfcs_alt,
            "test_stat": lfcs_alt * 4.0,
            "adj_p_value": adjp_alt,
        }
    )
    comp_df, comp_sum = summarize_cross_scenario_concordance(
        {"Set_5a_combined_conservative_rrna90": df_prim, "Set_5b_alt": df_alt}
    )
    alt_row = comp_df.set_index("comparison_id").loc["Set_5b_alt"]
    assert alt_row["n_overlap_primary_fdr005"] == 3
    sensitive = comp_sum["top_qc_sensitive_genes_sample"]["Set_5b_alt"]
    assert sensitive[0]["gene_id"] == "G2"
    assert sensitive[0]["direction_flipped"] is True
