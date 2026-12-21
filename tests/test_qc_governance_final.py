"""Offline synthetic unit tests for BIO-008.2 final annotation, robustness, and governance."""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
import yaml

from biodiscovery.qc_governance import PAIRED_PMS_DONORS, SPECIFIC_Y_MARKERS
from biodiscovery.qc_governance_final import (
    audit_non_active_features,
    audit_sex_marker_threshold_robustness,
    build_author_concordance_design,
    build_paired_cohort_sensitivity_sets,
    build_proposed_yaml_policy,
    build_sample_governance_decision_matrix,
)

VALID_EVIDENCE_LABELS = {
    "Literature-supported",
    "Dataset-derived descriptive flag",
    "Project-selected sensitivity threshold",
    "Unvalidated heuristic",
}


def test_audit_non_active_features_synthetic() -> None:
    """Audit all 5 non-active categories, distinct examples, and Strategy C vs C_narrow."""
    rows = [
        # Active reference genes
        (
            "109910379",
            "RNA45SN3",
            "rRNA",
            "active",
            "NC_000021.9",
            "8389035",
            "8402343",
            "",
            "negative",
            13309,
            "45S rRNA",
        ),
        (
            "6029",
            "RN7SL1",
            "scRNA",
            "active",
            "NC_000014.9",
            "49586552",
            "49586851",
            "",
            "positive",
            300,
            "SRP scRNA",
        ),
        (
            "100",
            "ACT_OV",
            "protein-coding",
            "active",
            "NC_000001.11",
            "10000",
            "12000",
            "ENSG00000000100",
            "positive",
            2001,
            "Active protein",
        ),
        # 5 non-active categories
        (
            "112268284",
            "LOC112268284",
            "",
            "discontinued",
            "NC_000021.9",
            "8399188",
            "8404720",
            "",
            "negative",
            1689,
            "",
        ),
        (
            "107987206",
            "LOC107987206",
            "",
            "secondary",
            "NC_000014.9",
            "49586552",
            "49588254",
            "",
            "positive",
            1114,
            "replaced by ID 6029",
        ),
        (
            "9001",
            "DISC_OV",
            "",
            "discontinued",
            "NC_000001.11",
            "10500",
            "11500",
            "",
            "positive",
            1001,
            "",
        ),
        (
            "9002",
            "DISC_ISO",
            "",
            "discontinued",
            "NC_000002.12",
            "50000",
            "51000",
            "",
            "positive",
            1001,
            "",
        ),
        (
            "9003",
            "SEC_EXT",
            "",
            "secondary",
            "NC_000003.12",
            "80000",
            "81000",
            "",
            "positive",
            1001,
            "replaced by ID 999999",
        ),
    ]
    # Add 25 background active protein-coding genes so TMM trimming works cleanly
    for i in range(25):
        rows.append(
            (
                f"20{i:02d}",
                f"BG{i}",
                "protein-coding",
                "active",
                "NC_000005.10",
                str(1000 + i * 5000),
                str(2000 + i * 5000),
                f"ENSG0000010{i:04d}",
                "positive",
                1001,
                "Background active gene",
            )
        )
    annot_df = pd.DataFrame(
        rows,
        columns=[
            "GeneID",
            "Symbol",
            "GeneType",
            "Status",
            "ChrAcc",
            "ChrStart",
            "ChrStop",
            "EnsemblGeneID",
            "Orientation",
            "Length",
            "Description",
        ],
    )
    annot_df["Synonyms"] = None
    annot_df["GOFunctionID"] = None
    annot_df["GOProcessID"] = None
    annot_df["GOComponentID"] = None

    rng = np.random.default_rng(11)
    n_s = 6
    rrna_vec = np.array([10000, 15000, 20000, 500000, 1200000, 30000])
    sc_vec = np.array([5000, 6000, 4500, 7000, 5500, 8000])
    counts: dict[str, np.ndarray] = {
        "109910379": rrna_vec,
        "6029": sc_vec,
        "100": rng.integers(500, 1500, size=n_s),
        "112268284": (rrna_vec * 0.2).astype(int),
        "107987206": sc_vec.copy(),
        "9001": np.full(n_s, 120),
        "9002": np.full(n_s, 30),
        "9003": np.full(n_s, 5),
    }
    for i in range(25):
        counts[f"20{i:02d}"] = rng.integers(800, 2000, size=n_s)
    ncbi_df = pd.DataFrame(counts, index=[f"GSM{j + 1}" for j in range(n_s)]).T

    full_df, ev_df, summary = audit_non_active_features(annot_df, ncbi_df)

    assert len(full_df) == 5
    cats = dict(zip(full_df["GeneID"], full_df["non_active_category"], strict=True))
    assert cats["112268284"] == "discontinued_overlaps_active_rrna"
    assert cats["107987206"] == "secondary_replacement_in_ncbi"
    assert cats["9001"] == "discontinued_overlaps_active_non_rrna"
    assert cats["9002"] == "discontinued_no_active_overlap"
    assert cats["9003"] == "secondary_replacement_not_in_ncbi"
    # Active counts must remain untouched (no merging into 6029)
    assert int(ncbi_df.loc["6029"].sum()) == int(sc_vec.sum())
    ex = summary["example_investigation"]
    assert ex["LOC107987206_vs_RN7SL1"]["vs_RN7SL1_6029"]["pearson_r"] == 1.0
    assert ex["LOC112268284_vs_RNA45SN3"]["vs_RNA45SN3_109910379"]["spearman_r"] == 1.0
    assert (
        summary["strategy_c_vs_narrow_comparison"]["Strategy_C_active_non_rrna"]["n_features"] == 27
    )
    assert "112268284" in set(ev_df["GeneID"])


def test_audit_sex_marker_threshold_robustness_synthetic() -> None:
    """Perturbation grid must detect invariant, threshold-sensitive, and depth-sensitive rows."""
    base_cols: dict[str, Any] = {
        "UTY": [6.0, 0.1, 6.0, 6.0, 5.5, 4.9, 3.0],
        "DDX3Y": [6.0, 0.1, 6.0, 6.0, 5.2, 4.8, 2.0],
        "KDM5D": [5.8, 0.1, 5.8, 5.8, 5.0, 4.7, 1.5],
        "RPS4Y1": [5.7, 0.1, 5.7, 5.7, 4.9, 4.6, 1.0],
        "ZFY": [5.5, 0.1, 5.5, 5.5, 4.8, 4.5, 0.8],
        "EIF1AY": [5.4, 0.1, 5.4, 5.4, 4.7, 4.4, 0.5],
    }
    rows = []
    specs = [
        # 1: clean M (XIST=1.0) -> invariant_consistent
        (1, "GSM1", "S_M_clean", "D1", "M", 20_000_000, 1.0, 10, 6, 6, "metadata_consistent"),
        # 2: clean F (XIST=10.5) -> invariant_consistent
        (2, "GSM2", "S_F_clean", "D2", "F", 20_000_000, 10.5, 20000, 0, 0, "metadata_consistent"),
        # 3: invariant discordant (F labeled, high-depth Y+/XIST=1.0) -> invariant_discordant
        (3, "GSM3", "S_disc_inv", "D3", "F", 25_000_000, 1.0, 10, 6, 6, "sex_marker_discordant"),
        # 4: borderline XIST male (XIST=3.8) -> threshold_sensitive when male_xist_max=3.0/3.5
        (4, "GSM4", "S_M_xist38", "D4", "M", 20_000_000, 3.8, 200, 6, 6, "metadata_consistent"),
        # 5: low-depth F labeled with Y+ (300k non-rRNA) -> depth_sensitive under 200k vs 500k
        (5, "GSM5", "S_lowdepth", "D5", "F", 300_000, 2.0, 4, 3, 6, "inconclusive"),
        # 6: mixed XIST+/Y+ -> invariant_inconclusive
        (6, "GSM6", "S_mixed", "D6", "M", 3_000_000, 6.2, 200, 6, 6, "inconclusive"),
        # 7: tiny depth -> invariant_insufficient
        (7, "GSM7", "S_tiny", "D7", "M", 25_000, 1.0, 1, 0, 0, "insufficient_data"),
    ]
    for i, (idx, gsm, title, d, sex, lib, xist, xist_raw, det_raw, det_lcpm, hist) in enumerate(
        specs
    ):
        y6_vals = [base_cols[m][i] for m in SPECIFIC_Y_MARKERS]
        rec: dict[str, Any] = {
            "sample_index": idx,
            "gsm_accession": gsm,
            "sample_title": title,
            "geo_donor_id": d,
            "published_donor_sex": sex,
            "author_total_counts": lib,
            "ncbi_active_non_rrna_counts": float(lib) if idx != 7 else np.nan,
            "author_XIST_raw": xist_raw,
            "ncbi_XIST_raw": float(xist_raw) if idx != 7 else np.nan,
            "author_XIST_log2cpm": xist,
            "ncbi_XIST_log2cpm": xist if idx != 7 else np.nan,
            "author_y6_sum_raw": 1000 if idx != 7 else 5,
            "ncbi_y6_sum_raw": 1000.0 if idx != 7 else np.nan,
            "author_y6_mean_log2cpm": float(np.mean(y6_vals)),
            "ncbi_y6_mean_log2cpm": float(np.mean(y6_vals)) if idx != 7 else np.nan,
            "author_y6_detected_ge10": det_raw,
            "ncbi_y6_detected_ge10": float(det_raw) if idx != 7 else np.nan,
            "author_y6_detected_lcpm_ge2": det_lcpm,
            "ncbi_y6_detected_lcpm_ge2": float(det_lcpm) if idx != 7 else np.nan,
            "sex_marker_observation": hist,
        }
        for m, v in zip(SPECIFIC_Y_MARKERS, y6_vals, strict=True):
            rec[f"author_{m}_log2cpm"] = v
            rec[f"ncbi_{m}_log2cpm"] = v if idx != 7 else np.nan
        rows.append(rec)

    sex_df = pd.DataFrame(rows)
    orig_copy = sex_df.copy()
    sens_df, stab_df, summary = audit_sex_marker_threshold_robustness(sex_df)

    # Historical sex_df must never be mutated
    pd.testing.assert_frame_equal(sex_df, orig_copy)
    assert summary["historical_bio008_1_preserved_exact_match"] is True
    assert len(sens_df) == 13
    stab = dict(zip(stab_df["sample_title"], stab_df["stability_category"], strict=True))
    assert stab["S_M_clean"] == "invariant_consistent"
    assert stab["S_F_clean"] == "invariant_consistent"
    assert stab["S_disc_inv"] == "invariant_discordant"
    assert stab["S_M_xist38"] == "threshold_sensitive"
    assert stab["S_lowdepth"] == "depth_sensitive"
    assert stab["S_mixed"] == "invariant_inconclusive"
    assert stab["S_tiny"] == "invariant_insufficient"


def test_governance_paired_sets_concordance_and_yaml_policy_synthetic() -> None:
    """Verify all 5 treatments, honest donor loss, concordance gating, and inactive YAML."""
    # Construct paired cohort where MS9 loses its sole NAWM in Set_2a / Set_3 / Set_5a -> ineligible
    # Plus MS1_Sample_76 duplicate, MS4 mixed NAWM, MS6 elevated rRNA 65%, C2 bank-inferred
    inv_rows = [
        (1, "GSM1", "MS1_NAWM", "MS1", "NAWM", "exact"),
        (2, "GSM2", "MS1_AL", "MS1", "AL", "exact"),
        (3, "GSM3", "MS1_Sample_76", "MS1", "AL", "exact"),
        (4, "GSM4", "MS3_NAWM", "MS3", "NAWM", "exact"),
        (5, "GSM5", "MS3_CA", "MS3", "CA", "exact"),
        (6, "GSM6", "MS4_NAWM", "MS4", "NAWM", "exact"),
        (7, "GSM7", "MS4_Sample_52", "MS4", "NAWM", "exact"),
        (8, "GSM8", "MS4_CA", "MS4", "CA", "exact"),
        (9, "GSM9", "MS5_NAWM", "MS5", "NAWM", "exact"),
        (10, "GSM10", "MS5_AL", "MS5", "AL", "exact"),
        (11, "GSM11", "MS6_NAWM", "MS6", "NAWM", "exact"),
        (12, "GSM12", "MS6_RL_65pct", "MS6", "RL", "exact"),
        (13, "GSM13", "MS8_NAWM", "MS8", "NAWM", "exact"),
        (14, "GSM14", "MS8_CA", "MS8", "CA", "exact"),
        # MS9 has only 1 NAWM which has 96% rRNA (200k non-rRNA) -> becomes ineligible!
        (15, "GSM15", "MS9_NAWM_fail", "MS9", "NAWM", "exact"),
        (16, "GSM16", "MS9_IL", "MS9", "IL", "exact"),
        # Control with order-inferred bank ID -> retain_with_qc_flag
        (17, "GSM17", "C2_Sample_18", "C2", "WM", "order_inferred_positional"),
    ]
    inv_df = pd.DataFrame(
        inv_rows,
        columns=[
            "sample_index",
            "gsm_accession",
            "sample_title",
            "geo_donor_id",
            "lesion_code",
            "bank_id_mapping_basis",
        ],
    )
    rrna_qc_df = pd.DataFrame(
        [
            {
                "gsm_accession": gsm,
                "ncbi_raw_total_counts": 40_000_000.0,
                "ncbi_active_non_rrna_counts_stratC": (
                    400_000.0
                    if gsm == "GSM15"
                    else (3_030_000.0 if gsm == "GSM7" else 25_000_000.0)
                ),
                "ncbi_annotated_rrna_pct": (
                    96.0 if gsm == "GSM15" else (65.0 if gsm in {"GSM12", "GSM7"} else 5.0)
                ),
                "author_total_counts": 20_000_000,
            }
            for _, gsm, *_ in inv_rows
        ]
    )
    sex_df = pd.DataFrame(
        [
            {
                "gsm_accession": gsm,
                "published_donor_sex": "M",
                "sex_marker_observation": (
                    "inconclusive" if gsm == "GSM7" else "metadata_consistent"
                ),
            }
            for _, gsm, *_ in inv_rows
        ]
    )
    stab_df = pd.DataFrame(
        [
            {
                "gsm_accession": gsm,
                "stability_category": (
                    "invariant_inconclusive" if gsm == "GSM7" else "invariant_consistent"
                ),
            }
            for _, gsm, *_ in inv_rows
        ]
    )
    pairs_df = pd.DataFrame(
        [{"gsm_1": "GSM3", "gsm_2": "GSM99", "similarity_classification": "near_duplicate_signal"}]
    )
    crosswalk_df = pd.DataFrame(
        [
            {
                "author_column": f"G58-{idx}",
                "mapping_classification": "ambiguous" if gsm == "GSM3" else "strongly_supported",
            }
            for idx, gsm, *_ in inv_rows
        ]
    )
    rng = np.random.default_rng(19)
    gsms = [r[1] for r in inv_rows]
    gids = [f"G{i}" for i in range(40)]
    ncbi_df = pd.DataFrame(rng.integers(20, 500, size=(40, len(gsms))), index=gids, columns=gsms)
    fmap = {g: "active_protein_coding" for g in gids}
    fmap["G0"] = "nuclear_rrna_5s"

    full_gov_df, flagged_df, adj = build_sample_governance_decision_matrix(
        inv_df=inv_df,
        rrna_qc_df=rrna_qc_df,
        sex_df=sex_df,
        sample_stability_df=stab_df,
        pairs_df=pairs_df,
        crosswalk_df=crosswalk_df,
        ncbi_df=ncbi_df,
        feature_class_map=fmap,
    )
    treatments = set(full_gov_df["proposed_governance_treatment"])
    assert treatments == {
        "retain_candidate",
        "retain_with_qc_flag",
        "exclude_from_primary_pending_owner_approval",
        "identity_unresolved",
        "possible_duplicate_pending_review",
    }
    assert adj["flagged_count"] == len(flagged_df) == 5

    mem_df, paired_sets = build_paired_cohort_sensitivity_sets(full_gov_df)
    assert set(paired_sets["paired_pms_donors"]) == set(PAIRED_PMS_DONORS)
    s1 = paired_sets["scenarios"]["Set_1_all_paired_flags_retained"]
    s5a = paired_sets["scenarios"]["Set_5a_combined_conservative_rrna90"]
    assert s1["eligible_donor_count"] == 7
    assert s5a["eligible_donor_count"] == 6
    assert s5a["ineligible_donors"] == ["MS9"]

    gene_cw = pd.DataFrame(
        {"ncbi_gene_id": gids, "author_gene_id_raw": [f"E{i}.1" for i in range(40)]}
    )
    map_df, concord_design = build_author_concordance_design(full_gov_df, mem_df, gene_cw, fmap)
    assert concord_design["shared_gene_universe"]["matched_strategy_c_1to1_genes"] == 39
    assert not bool(
        map_df.loc[map_df["gsm_accession"] == "GSM3", "in_tech_concordance_all_94"].iloc[0]
    )

    # Build inactive YAML policy and validate schema + all evidence labels
    na_summary = {"total_non_active_features": 1610}
    sens_summary = {"threshold_provenance_note": "Dataset-derived descriptive flags."}
    policy_dict, yaml_text = build_proposed_yaml_policy(
        na_summary, sens_summary, paired_sets, concord_design, full_gov_df
    )
    loaded = yaml.safe_load(yaml_text)
    assert loaded["activated"] is False
    assert loaded["consumable_by_pipeline"] is False
    assert loaded["status"] == "proposed_inactive_pending_owner_approval"
    assert policy_dict["policy_version"] == "0.1.0-proposal"

    # Walk YAML and assert every evidence_label belongs to the 4 allowed tiers
    found_labels: list[str] = []

    def _walk(obj: Any) -> None:
        if isinstance(obj, dict):
            if "evidence_label" in obj:
                found_labels.append(str(obj["evidence_label"]))
            for v in obj.values():
                _walk(v)
        elif isinstance(obj, list):
            for v in obj:
                _walk(v)

    _walk(loaded)
    assert len(found_labels) >= 15
    assert set(found_labels).issubset(VALID_EVIDENCE_LABELS)
