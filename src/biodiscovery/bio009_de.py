"""BIO-009 exploratory paired differential-expression preparation, validation, and synthesis."""

from __future__ import annotations

import json
import os
import shutil
import subprocess
from pathlib import Path
from typing import Any

import matplotlib
import numpy as np
import pandas as pd
import yaml
from scipy import stats

from biodiscovery.acquisition import compute_sha256, utc_now_iso
from biodiscovery.qc_governance import PAIRED_PMS_DONORS

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

BIO009_SPEC_VERSION = "0.1.0-frozen-proposal"
BIO009_RELATIVE_DIR = "data/interim/geo/GSE138614/bio-009"
BIO009_SPEC_RELATIVE_PATH = "docs/analysis/bio-009-analysis-specification.yaml"

VALID_EVIDENCE_LABELS = {
    "Literature-supported",
    "Dataset-derived descriptive flag",
    "Project-selected sensitivity threshold",
    "Unvalidated heuristic",
}

BLOCKED_PRIMARY_TREATMENTS = {
    "exclude_from_primary_pending_owner_approval",
    "identity_unresolved",
    "possible_duplicate_pending_review",
}

SCENARIO_SPECS: list[tuple[str, str, str]] = [
    (
        "Set_5a_combined_conservative_rrna90",
        "Set_5a_combined_conservative_rrna90",
        "Primary candidate: excl missing NCBI, >90% rRNA/<3M, sex-flagged, and near-duplicate",
    ),
    (
        "Set_5b_combined_conservative_rrna50",
        "Set_5b_combined_conservative_rrna50",
        "Strict technical sensitivity: Set_5a plus >50% rRNA/<5M exclusions",
    ),
    (
        "Set_1_all_paired_flags_retained",
        "Set_1_all_paired_flags_retained",
        "All-flags-retained NCBI sensitivity (58 NCBI-present samples; GSM4114316 omitted)",
    ),
    (
        "Set_2a_strict_tech_rrna90_or_lt3m",
        "Set_2a_strict_tech_rrna90_or_lt3m",
        "Technical-only sensitivity: excl missing NCBI, >90% rRNA, or <3M active non-rRNA",
    ),
    (
        "Set_2b_strict_tech_rrna50_or_lt5m",
        "Set_2b_strict_tech_rrna50_or_lt5m",
        "Strict technical-only sensitivity: excl missing NCBI, >50% rRNA, or <5M active non-rRNA",
    ),
    (
        "Set_3_identity_uncertainty_sensitivity",
        "Set_3_identity_uncertainty_sensitivity",
        "Identity-only sensitivity: excl missing NCBI, sex_marker_discordant, and inconclusive",
    ),
    (
        "Set_4_near_duplicate_sensitivity",
        "Set_4_near_duplicate_sensitivity",
        "Near-duplicate-only sensitivity: excl missing NCBI and MS1_Sample_76 (triplicate)",
    ),
]


def _labeled(value: Any, label: str, rationale: str) -> dict[str, Any]:
    if label not in VALID_EVIDENCE_LABELS:
        raise ValueError(f"Invalid epistemic label: {label}")
    return {"value": value, "evidence_label": label, "rationale": rationale}


def build_bio009_analysis_specification(
    source_hashes: dict[str, str],
    feature_summary: dict[str, Any],
    scenario_donor_sample_counts: dict[str, dict[str, Any]],
    software_versions: dict[str, Any],
) -> tuple[dict[str, Any], str]:
    """Build and serialize the frozen BIO-009 exploratory analysis specification YAML."""
    spec: dict[str, Any] = {
        "spec_version": BIO009_SPEC_VERSION,
        "ticket_id": "BIO-009",
        "status": "frozen_proposal_pending_owner_review",
        "bio008_2_yaml_activated": False,
        "dataset_and_sources": {
            "dataset_accession": "GSE138614",
            "organism": "Homo sapiens",
            "genome_build": "GRCh38.p13",
            "primary_count_matrix": (
                "data/raw/geo/GSE138614/original/GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz"
            ),
            "primary_count_matrix_sha256": source_hashes[
                "GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz"
            ],
            "annotation_source": ("data/raw/geo/GSE138614/original/Human.GRCh38.p13.annot.tsv.gz"),
            "annotation_release": "NCBI Homo sapiens Annotation Release 109.20190905",
            "annotation_sha256": source_hashes["Human.GRCh38.p13.annot.tsv.gz"],
            "author_matrix_excluded_from_primary": True,
            "author_matrix_exclusion_note": (
                "Author count matrix is NOT used to rescue missing GSM4114316 or alter NCBI counts."
            ),
        },
        "gene_universe": {
            "strategy_name": "Strategy_C_active_non_rrna",
            "raw_ncbi_features": feature_summary["raw_ncbi_features"],
            "excluded_annotated_rrna": feature_summary["excluded_annotated_rrna"],
            "excluded_non_active_features": feature_summary["excluded_non_active_features"],
            "retained_active_non_rrna_features": feature_summary["retained_features"],
            "sum_or_merge_secondary_ids": _labeled(
                False,
                "Literature-supported",
                "Obsolete secondary/discontinued GeneIDs are excluded cleanly rather than summed.",
            ),
            "feature_universe_rule": _labeled(
                "Status == 'active' AND GeneType != 'rRNA'",
                "Dataset-derived descriptive flag",
                "Eliminates nuclear/MT rRNA and 1,610 unannotated obsolete features.",
            ),
        },
        "feature_filtering_and_normalization": {
            "filtering_method": _labeled(
                "edgeR::filterByExpr(y, design = design)",
                "Literature-supported",
                "Design-aware expression filter applied consistently across every scenario.",
            ),
            "filtering_defaults": {
                "min_count": _labeled(
                    10,
                    "Literature-supported",
                    "edgeR::filterByExpr default minimum count threshold.",
                ),
                "min_total_count": _labeled(
                    15,
                    "Literature-supported",
                    "edgeR::filterByExpr default minimum total count across profiles.",
                ),
                "min_prop": _labeled(
                    0.7,
                    "Literature-supported",
                    "edgeR::filterByExpr default minimum group proportion.",
                ),
            },
            "normalization_method": _labeled(
                "edgeR::calcNormFactors(y, method = 'TMM')",
                "Literature-supported",
                "Robinson & Oshlack (2010) trimmed mean of M-values on active non-rRNA counts.",
            ),
        },
        "experimental_design_and_primary_model": {
            "experimental_unit": "geo_donor_id (unique human donor; n=7 progressive MS donors)",
            "aggregation_method": (
                "Sum raw integer counts per (geo_donor_id, tissue_state) across QC-eligible "
                "samples to avoid sample-level pseudoreplication."
            ),
            "primary_comparison": "Focal_Lesion - NAWM",
            "estimand_definition": (
                "Pan-lesional donor-averaged log2 fold-change comparing pooled focal MS white-"
                "matter lesions (AL/CA/IL/RL) against paired intra-donor NAWM."
            ),
            "design_formula": "~ 0 + tissue_state + donor_id",
            "blocking_factor": None,
            "model_primary": _labeled(
                "edgeR::voomLmFit(..., block = NULL) + limma::eBayes(robust = TRUE)",
                "Literature-supported",
                "BIO-005 SAP primary engine with exact-zero df tracking and 95% CIs.",
            ),
            "model_crosscheck": _labeled(
                "edgeR::estimateDisp(robust = TRUE) + edgeR::glmQLFit(robust = TRUE) + glmQLFTest",
                "Literature-supported",
                "Co-primary discrete NB cross-check on identical pseudobulk counts & design.",
            ),
            "equal_sample_weighted_sensitivity": _labeled(
                "Per-sample TMM log2-CPM averaged with equal weight per sample within donor-state",
                "Project-selected sensitivity threshold",
                "BIO-005 Sensitivity A checking sensitivity to multi-sample donor weighting.",
            ),
            "leave_one_donor_out_lodo": True,
            "lesion_stage_pooling_sensitivities": [
                "Set_5a_excl_RL (removes RL samples while preserving 7/7 donors)",
                "Set_5a_AL_CA_only (retains AL+CA vs NAWM across 6/7 donors; MS9 IL-only omitted)",
            ],
        },
        "multiple_testing_and_missing_data": {
            "multiple_testing_procedure": _labeled(
                "Benjamini-Hochberg FDR (p.adjust / topTable adjust.method = 'BH')",
                "Literature-supported",
                "Controls expected false discovery proportion across retained genes.",
            ),
            "fdr_reporting_thresholds": {
                "primary_flag_fdr": _labeled(
                    0.05,
                    "Literature-supported",
                    "Standard descriptive BH FDR flag; NOT the probability a gene is truly DE.",
                ),
                "exploratory_secondary_fdr": _labeled(
                    0.10,
                    "Project-selected sensitivity threshold",
                    "Exploratory sensitivity reporting cutoff given n=7 small donor df=6.",
                ),
            },
            "missing_data_behavior": {
                "omitted_ncbi_sample_policy": _labeled(
                    "Exclude GSM4114316 (omitted in NCBI; 25,138 author counts) without rescue",
                    "Dataset-derived descriptive flag",
                    "Author matrix is prohibited from substituting missing NCBI samples.",
                ),
                "incomplete_donor_pair_behavior": (
                    "Fail fast with ValueError if a required paired scenario lacks NAWM or "
                    "Focal_Lesion for an expected donor; omit donor honestly in AL+CA stage subset."
                ),
            },
        },
        "sample_sets": {
            "primary_sample_set": _labeled(
                "Set_5a_combined_conservative_rrna90",
                "Project-selected sensitivity threshold",
                (
                    "BIO-008.2 primary candidate (48 samples, 7 donors; excl >90% rRNA & "
                    "identity flags)."
                ),
            ),
            "strict_sensitivity_set": _labeled(
                "Set_5b_combined_conservative_rrna50",
                "Project-selected sensitivity threshold",
                "BIO-008.2 strict sensitivity (44 samples, 7 donors; adds >50% rRNA exclusions).",
            ),
            "extreme_rrna_threshold_pct": _labeled(
                90.0,
                "Dataset-derived descriptive flag",
                "Empirical Ribo-Zero collapse flag (<3M active non-rRNA); not universal.",
            ),
            "elevated_rrna_sensitivity_pct": _labeled(
                50.0,
                "Project-selected sensitivity threshold",
                "Sensitivity flag for moderate/high rRNA burden (50.5%-76.0%).",
            ),
            "minimum_active_non_rrna_primary": _labeled(
                3_000_000,
                "Project-selected sensitivity threshold",
                "Coincides with >90% rRNA collapse exclusions in Set_2a/Set_5a.",
            ),
            "minimum_active_non_rrna_strict": _labeled(
                5_000_000,
                "Project-selected sensitivity threshold",
                "Coincides with Set_2b/Set_5b strict sensitivity.",
            ),
            "insufficient_data_floor": _labeled(
                100_000,
                "Unvalidated heuristic",
                "Empirical floor below which even marker QC cannot stabilize.",
            ),
            "scenario_counts": scenario_donor_sample_counts,
        },
        "minimum_reporting_requirements": [
            "gene_id",
            "symbol",
            "status",
            "gene_type",
            "ensembl_gene_id",
            "ave_expr",
            "log2_fc",
            "se",
            "ci95_low",
            "ci95_high",
            "test_stat",
            "p_value",
            "adj_p_value",
            "direction",
            "model_engine",
            "scenario_id",
        ],
        "known_limitations": [
            (
                "Small donor count (n=7 progressive MS donors, df=6) limits power and "
                "generalizability."
            ),
            (
                "MS4 (1 NAWM) and MS9 (1 NAWM) lack NAWM redundancy in Set_5a; MS1 has 1 focal "
                "in Set_5b."
            ),
            "Lesion-stage pooling combines AL/CA/IL/RL across unbalanced donor stage mixtures.",
            "Potential Sample_1..63 vs 64..98 processing wave coincides partly with NAWM vs AL/IL.",
            (
                "Postmortem delay, incomplete treatment/clinical covariates, and no independent "
                "cohort."
            ),
        ],
        "software_and_input_provenance": {
            "python_and_r_versions": software_versions,
            "source_sha256": source_hashes,
        },
    }
    yaml_text = yaml.safe_dump(spec, sort_keys=False, allow_unicode=False, width=100)
    # Verify lossless YAML round-trip
    loaded = yaml.safe_load(yaml_text)
    if loaded["bio008_2_yaml_activated"] is not False:
        raise ValueError("Specification must not activate BIO-008.2 YAML.")
    return spec, yaml_text


def validate_and_build_sample_donor_manifest(
    inv_df: pd.DataFrame,
    full_gov_df: pd.DataFrame,
    paired_mem_df: pd.DataFrame,
    ncbi_columns: list[str],
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Validate 1:1 sample/donor/tissue structure against NCBI columns and governance rules."""
    ncbi_col_set = set(ncbi_columns)
    gov_by_gsm = full_gov_df.set_index("gsm_accession")
    mem_by_gsm = paired_mem_df.set_index("gsm_accession")

    if len(inv_df) != len(inv_df["gsm_accession"].unique()):
        raise ValueError("Duplicate GSM accessions detected in sample inventory.")

    rows: list[dict[str, Any]] = []
    for r in inv_df.itertuples():
        gsm = str(r.gsm_accession)
        if gsm not in gov_by_gsm.index:
            raise ValueError(f"GSM {gsm} missing from BIO-008.2 full_sample_governance_matrix.")
        g = gov_by_gsm.loc[gsm]
        donor = str(r.geo_donor_id)
        lesion = str(r.lesion_code)
        in_paired = donor in PAIRED_PMS_DONORS

        if lesion == "NAWM":
            tissue_state = "NAWM"
        elif lesion in {"AL", "CA", "IL", "RL"}:
            tissue_state = "Focal_Lesion"
        else:
            tissue_state = f"Other_{lesion}"

        exists_ncbi = gsm in ncbi_col_set
        treat = str(g["proposed_governance_treatment"])
        map_conf = str(g["mapping_confidence"])
        rrna_pct = (
            float(g["ncbi_annotated_rrna_pct"]) if pd.notna(g["ncbi_annotated_rrna_pct"]) else None
        )
        non_rrna = (
            int(g["ncbi_active_non_rrna_counts"])
            if pd.notna(g["ncbi_active_non_rrna_counts"])
            else None
        )

        # Enforce zero blocked samples silently entering Set_5a or Set_5b
        rec: dict[str, Any] = {
            "sample_index": int(r.sample_index),
            "gsm_accession": gsm,
            "sample_title": str(r.sample_title),
            "author_column": str(g["author_column"]),
            "geo_donor_id": donor,
            "lesion_code": lesion,
            "tissue_state": tissue_state,
            "in_paired_pms_cohort": in_paired,
            "exists_in_ncbi_matrix": exists_ncbi,
            "mapping_confidence": map_conf,
            "qc_governance_status": treat,
            "ncbi_annotated_rrna_pct": rrna_pct,
            "ncbi_active_non_rrna_counts": non_rrna,
            "inclusion_exclusion_rationale": str(g["explicit_reason"]),
        }

        if gsm in mem_by_gsm.index:
            m = mem_by_gsm.loc[gsm]
            for _, mem_col, _ in SCENARIO_SPECS:
                raw_flag = bool(m[mem_col])
                # In NCBI analyses, Set_1 applies only to samples present in NCBI matrix
                eff_flag = raw_flag and exists_ncbi
                rec[f"geo_{mem_col}"] = raw_flag
                rec[mem_col] = eff_flag
        else:
            for _, mem_col, _ in SCENARIO_SPECS:
                rec[f"geo_{mem_col}"] = False
                rec[mem_col] = False

        if rec["Set_5a_combined_conservative_rrna90"] or rec["Set_5b_combined_conservative_rrna50"]:
            if not exists_ncbi:
                raise ValueError(f"Primary/Set_5b includes GSM absent from NCBI: {gsm}")
            if treat in BLOCKED_PRIMARY_TREATMENTS:
                raise ValueError(f"Blocked treatment {treat} entered primary set for {gsm}")
            if not in_paired or tissue_state not in {"NAWM", "Focal_Lesion"}:
                raise ValueError(f"Unexpected donor/state in primary set: {gsm} ({donor}/{lesion})")

        rows.append(rec)

    manifest_df = pd.DataFrame(rows)

    # Summarize per-scenario donor-level & sample-level counts
    scenario_counts: dict[str, dict[str, Any]] = {}
    for s_id, col, desc in SCENARIO_SPECS:
        sub = manifest_df[manifest_df[col]]
        by_donor: dict[str, dict[str, int]] = {}
        single_arms: list[str] = []
        incomplete: list[str] = []
        for d in PAIRED_PMS_DONORS:
            ds = sub[sub["geo_donor_id"] == d]
            n_nw = int((ds["tissue_state"] == "NAWM").sum())
            n_fc = int((ds["tissue_state"] == "Focal_Lesion").sum())
            by_donor[d] = {"NAWM": n_nw, "Focal_Lesion": n_fc, "total": n_nw + n_fc}
            if n_nw == 0 or n_fc == 0:
                incomplete.append(d)
            if n_nw == 1 or n_fc == 1:
                single_arms.append(d)
        scenario_counts[s_id] = {
            "description": desc,
            "n_donors": sum(
                1 for v in by_donor.values() if v["NAWM"] >= 1 and v["Focal_Lesion"] >= 1
            ),
            "n_samples_ncbi_included": int(len(sub)),
            "n_samples_geo_defined": int(manifest_df[f"geo_{col}"].sum()),
            "n_nawm_samples": int((sub["tissue_state"] == "NAWM").sum()),
            "n_focal_samples": int((sub["tissue_state"] == "Focal_Lesion").sum()),
            "single_sample_state_donors": single_arms,
            "incomplete_donors": incomplete,
            "by_donor": by_donor,
        }

    return manifest_df, {"scenario_counts": scenario_counts}


def build_strategy_c_feature_universe(
    annot_df: pd.DataFrame,
    ncbi_df: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """Apply BIO-008.2 Strategy C (Status=='active' & GeneType!='rRNA') without merging IDs."""
    annot = annot_df.copy()
    annot["GeneID"] = annot["GeneID"].astype(str).str.strip()
    annot["Symbol_clean"] = annot["Symbol"].fillna("").astype(str).str.strip()
    annot["GeneType_clean"] = annot["GeneType"].fillna("NA").astype(str).str.strip()
    annot["Status_clean"] = annot["Status"].fillna("").astype(str).str.strip()
    annot["Ensembl_clean"] = annot["EnsemblGeneID"].fillna("").astype(str).str.strip()

    if int(ncbi_df.index.duplicated().sum()) > 0:
        raise ValueError("Duplicate GeneIDs found in NCBI count matrix.")

    ncbi_ids = set(ncbi_df.index.astype(str))
    annot = annot[annot["GeneID"].isin(ncbi_ids)].drop_duplicates(subset=["GeneID"]).copy()
    if len(annot) != len(ncbi_df):
        raise ValueError(f"Annotation mismatch: {len(annot)} rows vs {len(ncbi_df)} count rows.")

    # Verify non-negative integer validity across entire raw matrix
    vals = ncbi_df.to_numpy()
    if np.isnan(vals).any() or (vals < 0).any() or not np.all(np.equal(np.mod(vals, 1), 0)):
        raise ValueError("Raw NCBI matrix contains invalid negative, NaN, or non-integer counts.")

    is_active = annot["Status_clean"] == "active"
    is_rrna = annot["GeneType_clean"] == "rRNA"
    keep_mask = is_active & (~is_rrna)

    annot["included_in_strategy_c"] = keep_mask.astype(bool)
    annot["exclusion_reason"] = np.where(
        keep_mask,
        "retained_active_non_rrna",
        np.where(~is_active, "excluded_status_not_active", "excluded_annotated_rrna"),
    )

    kept_ids = annot.loc[keep_mask, "GeneID"].tolist()
    filtered_df = ncbi_df.loc[kept_ids].copy()

    feat_manifest = annot[
        [
            "GeneID",
            "Symbol_clean",
            "Status_clean",
            "GeneType_clean",
            "Ensembl_clean",
            "ChrAcc",
            "included_in_strategy_c",
            "exclusion_reason",
        ]
    ].rename(
        columns={
            "Symbol_clean": "symbol",
            "Status_clean": "status",
            "GeneType_clean": "gene_type",
            "Ensembl_clean": "ensembl_gene_id",
            "ChrAcc": "chr_acc",
        }
    )

    summary = {
        "raw_ncbi_features": int(len(ncbi_df)),
        "excluded_annotated_rrna": int(is_rrna.sum()),
        "excluded_non_active_features": int((~is_active).sum()),
        "retained_features": int(len(filtered_df)),
        "n_samples": int(filtered_df.shape[1]),
        "zero_count_retained_features": int((filtered_df.sum(axis=1) == 0).sum()),
    }
    return filtered_df, feat_manifest, summary


def aggregate_donor_state_pseudobulk(
    counts_df: pd.DataFrame,
    sample_manifest_df: pd.DataFrame,
    scenario_col: str,
    allowed_focal_lesions: set[str] | None = None,
    require_complete_donors: bool = True,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Sum raw integer counts per (donor, tissue_state) while preserving full sample provenance."""
    sub = sample_manifest_df[sample_manifest_df[scenario_col]].copy()
    if allowed_focal_lesions is not None:
        keep_lesion = (sub["tissue_state"] == "NAWM") | (
            sub["lesion_code"].isin(allowed_focal_lesions)
        )
        sub = sub[keep_lesion].copy()

    if sub.empty:
        raise ValueError(f"No included samples for scenario {scenario_col}.")
    if sub["gsm_accession"].duplicated().any():
        raise ValueError("Duplicate GSM accessions in scenario subset.")

    missing_cols = [g for g in sub["gsm_accession"] if g not in counts_df.columns]
    if missing_cols:
        raise ValueError(f"Included GSMs absent from count matrix: {missing_cols}")

    pb_cols: dict[str, np.ndarray] = {}
    meta_rows: list[dict[str, Any]] = []

    donors_present = sorted(sub["geo_donor_id"].unique().tolist())
    complete_donors: list[str] = []
    incomplete_donors: list[str] = []

    for d in donors_present:
        ds = sub[sub["geo_donor_id"] == d]
        has_nw = (ds["tissue_state"] == "NAWM").any()
        has_fc = (ds["tissue_state"] == "Focal_Lesion").any()
        if has_nw and has_fc:
            complete_donors.append(d)
        else:
            incomplete_donors.append(d)

    if incomplete_donors and require_complete_donors:
        raise ValueError(f"Incomplete donor pairs in {scenario_col}: {incomplete_donors}")

    for d in complete_donors:
        for state in ("NAWM", "Focal_Lesion"):
            cell = sub[(sub["geo_donor_id"] == d) & (sub["tissue_state"] == state)].sort_values(
                "sample_index"
            )
            gsms = cell["gsm_accession"].tolist()
            mat = counts_df[gsms].to_numpy(dtype=np.int64)
            profile_id = f"{d}__{state}"
            pb_cols[profile_id] = mat.sum(axis=1)

            stage_counts = cell["lesion_code"].value_counts().to_dict()
            stage_str = ";".join(f"{k}:{v}" for k, v in sorted(stage_counts.items()))
            meta_rows.append(
                {
                    "profile_id": profile_id,
                    "donor_id": d,
                    "tissue_state": state,
                    "n_samples_aggregated": len(gsms),
                    "single_sample_arm": len(gsms) == 1,
                    "source_gsms": ";".join(gsms),
                    "source_titles": ";".join(cell["sample_title"].tolist()),
                    "lesion_stage_composition": stage_str,
                    "total_active_non_rrna_counts": int(pb_cols[profile_id].sum()),
                    "excluded_incomplete_donors": (
                        ";".join(incomplete_donors) if incomplete_donors else "none"
                    ),
                }
            )

    if len(complete_donors) < 2:
        raise ValueError(
            f"Insufficient complete paired donors ({len(complete_donors)}) for {scenario_col}."
        )

    pb_df = pd.DataFrame(pb_cols, index=counts_df.index)
    meta_df = pd.DataFrame(meta_rows)
    return pb_df, meta_df


def summarize_cross_scenario_concordance(
    de_tables: dict[str, pd.DataFrame],
    primary_key: str = "Set_5a_combined_conservative_rrna90",
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Compare log2FC, test statistic, direction agreement, and FDR sensitivity vs primary."""
    prim = de_tables[primary_key].set_index("gene_id")
    prim_sig_05 = set(prim.index[prim["adj_p_value"] < 0.05])
    prim_sig_10 = set(prim.index[prim["adj_p_value"] < 0.10])

    comp_rows: list[dict[str, Any]] = []
    qc_sensitive_records: dict[str, list[dict[str, Any]]] = {}

    for key, df in de_tables.items():
        cur = df.set_index("gene_id")
        shared = prim.index.intersection(cur.index)
        p_sub = prim.loc[shared]
        c_sub = cur.loc[shared]

        lfc_p = p_sub["log2_fc"].to_numpy(dtype=np.float64)
        lfc_c = c_sub["log2_fc"].to_numpy(dtype=np.float64)
        st_p = p_sub["test_stat"].to_numpy(dtype=np.float64)
        st_c = c_sub["test_stat"].to_numpy(dtype=np.float64)

        lfc_r = float(stats.pearsonr(lfc_p, lfc_c).statistic) if len(shared) >= 3 else np.nan
        lfc_rho = float(stats.spearmanr(lfc_p, lfc_c).statistic) if len(shared) >= 3 else np.nan
        stat_rho = float(stats.spearmanr(st_p, st_c).statistic) if len(shared) >= 3 else np.nan

        sign_match_all = float(np.mean(np.sign(lfc_p) == np.sign(lfc_c))) if len(shared) else 0.0
        big_mask = np.abs(lfc_p) >= 1.0
        sign_match_lfc1 = (
            float(np.mean(np.sign(lfc_p[big_mask]) == np.sign(lfc_c[big_mask])))
            if int(big_mask.sum()) > 0
            else np.nan
        )

        sig_shared_05 = [g for g in shared if g in prim_sig_05]
        sign_match_sig05 = (
            float(
                np.mean(
                    np.sign(p_sub.loc[sig_shared_05, "log2_fc"])
                    == np.sign(c_sub.loc[sig_shared_05, "log2_fc"])
                )
            )
            if sig_shared_05
            else np.nan
        )
        cur_sig_05 = set(cur.index[cur["adj_p_value"] < 0.05])
        cur_sig_10 = set(cur.index[cur["adj_p_value"] < 0.10])
        jaccard_05 = (
            len(prim_sig_05 & cur_sig_05) / len(prim_sig_05 | cur_sig_05)
            if (prim_sig_05 | cur_sig_05)
            else 1.0
        )

        comp_rows.append(
            {
                "comparison_id": key,
                "n_genes_retained": int(len(cur)),
                "n_shared_with_primary": int(len(shared)),
                "n_fdr_lt_005": int(len(cur_sig_05)),
                "n_fdr_lt_010": int(len(cur_sig_10)),
                "n_overlap_primary_fdr005": int(len(prim_sig_05 & cur_sig_05)),
                "fdr005_jaccard_vs_primary": round(float(jaccard_05), 4),
                "log2fc_pearson_vs_primary": round(lfc_r, 5) if np.isfinite(lfc_r) else None,
                "log2fc_spearman_vs_primary": round(lfc_rho, 5) if np.isfinite(lfc_rho) else None,
                "stat_spearman_vs_primary": round(stat_rho, 5) if np.isfinite(stat_rho) else None,
                "direction_agreement_all_shared": round(sign_match_all, 5),
                "direction_agreement_abs_lfc_ge1": (
                    round(sign_match_lfc1, 5) if np.isfinite(sign_match_lfc1) else None
                ),
                "direction_agreement_primary_fdr005": (
                    round(sign_match_sig05, 5) if np.isfinite(sign_match_sig05) else None
                ),
            }
        )

        # Track genes significant (FDR < 0.05) in primary that drop out or flip direction here
        if key != primary_key and sig_shared_05:
            lost_or_flipped: list[dict[str, Any]] = []
            for g in sig_shared_05:
                p_row = p_sub.loc[g]
                c_row = c_sub.loc[g]
                flipped = np.sign(p_row["log2_fc"]) != np.sign(c_row["log2_fc"])
                lost_sig = float(c_row["adj_p_value"]) >= 0.05
                if flipped or lost_sig:
                    lost_or_flipped.append(
                        {
                            "gene_id": g,
                            "symbol": str(p_row["symbol"]),
                            "primary_log2_fc": round(float(p_row["log2_fc"]), 4),
                            "primary_adj_p": float(p_row["adj_p_value"]),
                            "scenario_log2_fc": round(float(c_row["log2_fc"]), 4),
                            "scenario_adj_p": float(c_row["adj_p_value"]),
                            "direction_flipped": bool(flipped),
                        }
                    )
            lost_or_flipped.sort(key=lambda x: x["primary_adj_p"])
            qc_sensitive_records[key] = lost_or_flipped[:25]

    comp_df = pd.DataFrame(comp_rows)
    return comp_df, {
        "primary_key": primary_key,
        "primary_fdr_lt_005": int(len(prim_sig_05)),
        "primary_fdr_lt_010": int(len(prim_sig_10)),
        "comparisons": comp_rows,
        "top_qc_sensitive_genes_sample": qc_sensitive_records,
    }


def locate_rscript_executable() -> Path:
    """Locate Rscript portably via PATH or standard Windows installation locations."""
    in_path = shutil.which("Rscript")
    if in_path:
        return Path(in_path)

    candidates: list[Path] = []
    local_app = os.environ.get("LOCALAPPDATA")
    if local_app:
        candidates.extend(Path(local_app).glob("Programs/R/*/bin/x64/Rscript.exe"))
        candidates.extend(Path(local_app).glob("Programs/R/*/bin/Rscript.exe"))
    prog_files = os.environ.get("PROGRAMFILES")
    if prog_files:
        candidates.extend(Path(prog_files).glob("R/*/bin/x64/Rscript.exe"))
        candidates.extend(Path(prog_files).glob("R/*/bin/Rscript.exe"))

    existing = sorted((p for p in candidates if p.is_file()), reverse=True)
    if existing:
        return existing[0]
    raise FileNotFoundError("Could not locate Rscript executable on PATH or standard R dirs.")


def invoke_r_de_script(bio009_dir: Path, project_root: Path) -> subprocess.CompletedProcess[str]:
    """Run the R/Bioconductor BIO-009 paired DE script cleanly inside analysis/renv."""
    rscript = locate_rscript_executable()
    script_path = project_root / "analysis" / "scripts" / "run_bio009_paired_de.R"
    if not script_path.is_file():
        raise FileNotFoundError(f"Missing R DE script: {script_path}")

    cmd = [str(rscript), str(script_path), "--bio009-dir", str(bio009_dir)]
    proc = subprocess.run(cmd, cwd=project_root, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(
            f"R DE execution failed (exit {proc.returncode}):\n"
            f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )
    return proc


def generate_bio009_figures(
    sample_manifest_df: pd.DataFrame,
    tmm_df: pd.DataFrame,
    voom_mv_df: pd.DataFrame,
    logcpm_set5a_df: pd.DataFrame,
    de_set5a_df: pd.DataFrame,
    de_qlf_set5a_df: pd.DataFrame,
    cross_comp_df: pd.DataFrame,
    fig_dir: Path,
) -> list[dict[str, str]]:
    """Generate 4 reproducible diagnostic figures for BIO-009 into fig_dir."""
    fig_dir.mkdir(parents=True, exist_ok=True)
    outputs: list[dict[str, str]] = []

    # Figure 1: Sample non-rRNA library size across governance sets & Pseudobulk TMM factors
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), constrained_layout=True)
    paired_sub = sample_manifest_df[
        sample_manifest_df["in_paired_pms_cohort"] & sample_manifest_df["exists_in_ncbi_matrix"]
    ].copy()
    paired_sub["lib_m"] = paired_sub["ncbi_active_non_rrna_counts"] / 1e6
    colors = [
        "#1b9e77" if s5a else "#d95f02" for s5a in paired_sub["Set_5a_combined_conservative_rrna90"]
    ]
    axes[0].scatter(
        paired_sub["sample_index"],
        paired_sub["lib_m"],
        c=colors,
        alpha=0.85,
        edgecolors="black",
        linewidths=0.4,
    )
    axes[0].axhline(3.0, color="#b2182b", linestyle="--", linewidth=1.0, label="3M primary flag")
    axes[0].set_title("Paired Cohort Samples: Active Non-rRNA Library Size")
    axes[0].set_xlabel("GEO Sample Index (green=Set 5a retained, orange=excluded)")
    axes[0].set_ylabel("Active Non-rRNA Counts (Millions)")
    axes[0].set_yscale("log")
    axes[0].legend(frameon=False, fontsize=8)

    tmm_5a = tmm_df[tmm_df["scenario_id"] == "Set_5a_combined_conservative_rrna90"].sort_values(
        ["donor_id", "tissue_state"]
    )
    bar_colors = ["#386cb0" if s == "NAWM" else "#e7298a" for s in tmm_5a["tissue_state"]]
    axes[1].bar(range(len(tmm_5a)), tmm_5a["tmm_norm_factor"], color=bar_colors)
    axes[1].axhline(1.0, color="black", linestyle=":", linewidth=1.0)
    axes[1].set_xticks(range(len(tmm_5a)))
    axes[1].set_xticklabels(
        [f"{r.donor_id}\n{'N' if r.tissue_state == 'NAWM' else 'F'}" for r in tmm_5a.itertuples()],
        fontsize=7.5,
    )
    axes[1].set_title("Set 5a Donor-State Pseudobulk TMM Factors")
    axes[1].set_ylabel("TMM Normalization Factor (blue=NAWM, pink=Focal)")

    p1 = fig_dir / "fig01_library_size_and_tmm_qc.png"
    fig.savefig(p1, dpi=180)
    plt.close(fig)
    outputs.append({"filename": p1.name, "sha256": compute_sha256(p1)})

    # Figure 2: voom Mean-Variance Trend & Set 5a Pseudobulk PCA
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), constrained_layout=True)
    axes[0].scatter(voom_mv_df["x"], voom_mv_df["y"], s=2, alpha=0.25, color="#4d4d4d")
    order = np.argsort(voom_mv_df["line_x"].to_numpy())
    axes[0].plot(
        voom_mv_df["line_x"].to_numpy()[order],
        voom_mv_df["line_y"].to_numpy()[order],
        color="#d7191c",
        linewidth=1.8,
        label="voom LOWESS trend",
    )
    axes[0].set_title("Set 5a Pseudobulk: voom Mean-Variance Trend")
    axes[0].set_xlabel("log2(count size + 0.5)")
    axes[0].set_ylabel("Sqrt(standard deviation)")
    axes[0].legend(frameon=False, fontsize=8)

    mat = logcpm_set5a_df.set_index("gene_id")
    # Center genes for exploratory PCA across top 2,000 most variable retained genes
    vars_g = mat.var(axis=1)
    top_g = vars_g.nlargest(min(2000, len(vars_g))).index
    x_cent = (mat.loc[top_g] - mat.loc[top_g].mean(axis=1).to_numpy()[:, None]).to_numpy().T
    u, s_vals, _ = np.linalg.svd(x_cent, full_matrices=False)
    coords = u[:, :2] * s_vals[:2]
    var_exp = (s_vals[:2] ** 2) / np.sum(s_vals**2) * 100.0
    cols_list = list(mat.columns)
    for d in PAIRED_PMS_DONORS:
        n_idx = cols_list.index(f"{d}__NAWM")
        f_idx = cols_list.index(f"{d}__Focal_Lesion")
        axes[1].plot(
            [coords[n_idx, 0], coords[f_idx, 0]],
            [coords[n_idx, 1], coords[f_idx, 1]],
            color="#999999",
            linewidth=0.9,
            zorder=1,
        )
        axes[1].scatter(
            coords[n_idx, 0],
            coords[n_idx, 1],
            marker="o",
            s=65,
            color="#386cb0",
            edgecolors="black",
            zorder=3,
        )
        axes[1].scatter(
            coords[f_idx, 0],
            coords[f_idx, 1],
            marker="^",
            s=75,
            color="#e7298a",
            edgecolors="black",
            zorder=3,
        )
        axes[1].text(coords[f_idx, 0], coords[f_idx, 1] + 0.6, d, fontsize=8, ha="center")
    axes[1].set_title("Set 5a Pseudobulk PCA (Top 2,000 HVGs; Lines = Paired Donors)")
    axes[1].set_xlabel(f"PC1 ({var_exp[0]:.1f}% var)")
    axes[1].set_ylabel(f"PC2 ({var_exp[1]:.1f}% var)")

    p2 = fig_dir / "fig02_voom_mean_variance_and_donor_mds.png"
    fig.savefig(p2, dpi=180)
    plt.close(fig)
    outputs.append({"filename": p2.name, "sha256": compute_sha256(p2)})

    # Figure 3: Primary Set 5a Volcano & P-value Histogram
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), constrained_layout=True)
    neg_log10_p = -np.log10(np.maximum(de_set5a_df["p_value"].to_numpy(), 1e-300))
    sig = de_set5a_df["adj_p_value"] < 0.05
    v_colors = np.where(
        sig & (de_set5a_df["log2_fc"] > 0),
        "#d7191c",
        np.where(sig & (de_set5a_df["log2_fc"] < 0), "#2c7bb6", "#bdbdbd"),
    )
    axes[0].scatter(de_set5a_df["log2_fc"], neg_log10_p, c=v_colors, s=6, alpha=0.6)
    axes[0].axhline(
        -np.log10(float(de_set5a_df.loc[sig, "p_value"].max())) if sig.any() else 0.0,
        color="black",
        linestyle="--",
        linewidth=0.8,
        label=f"BH FDR < 0.05 (n={int(sig.sum())})",
    )
    axes[0].set_title("Set 5a Exploratory Volcano (Focal Lesion vs NAWM, df=6)")
    axes[0].set_xlabel("log2 Fold Change (Focal - NAWM)")
    axes[0].set_ylabel("-log10(Nominal p-value)")
    axes[0].legend(frameon=False, fontsize=8)

    axes[1].hist(de_set5a_df["p_value"], bins=40, color="#6baed6", edgecolor="black", linewidth=0.4)
    axes[1].set_title("Set 5a Nominal P-Value Distribution")
    axes[1].set_xlabel("Nominal p-value")
    axes[1].set_ylabel("Gene Count")

    p3 = fig_dir / "fig03_primary_set5a_volcano_and_pvalues.png"
    fig.savefig(p3, dpi=180)
    plt.close(fig)
    outputs.append({"filename": p3.name, "sha256": compute_sha256(p3)})

    # Figure 4: voomLmFit vs edgeR QLF log2FC & Cross-Scenario Correlations
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), constrained_layout=True)
    merged = de_set5a_df[["gene_id", "log2_fc"]].merge(
        de_qlf_set5a_df[["gene_id", "log2_fc"]],
        on="gene_id",
        suffixes=("_voom", "_qlf"),
    )
    axes[0].scatter(merged["log2_fc_voom"], merged["log2_fc_qlf"], s=4, alpha=0.35, color="#2b8cbe")
    lim = float(np.nanpercentile(np.abs(merged["log2_fc_voom"]), 99.8))
    axes[0].plot([-lim, lim], [-lim, lim], color="#e34a33", linestyle="--", linewidth=1.2)
    r_val = float(stats.pearsonr(merged["log2_fc_voom"], merged["log2_fc_qlf"]).statistic)
    axes[0].set_title(f"Set 5a: voomLmFit vs edgeR QLF log2FC (r={r_val:.4f})")
    axes[0].set_xlabel("voomLmFit log2FC")
    axes[0].set_ylabel("edgeR QLF log2FC")

    sub_c = cross_comp_df[cross_comp_df["comparison_id"] != "Set_5a_combined_conservative_rrna90"]
    y_pos = np.arange(len(sub_c))
    axes[1].barh(
        y_pos,
        sub_c["log2fc_spearman_vs_primary"].fillna(0.0),
        color="#31a354",
        alpha=0.85,
    )
    axes[1].set_yticks(y_pos)
    axes[1].set_yticklabels(sub_c["comparison_id"], fontsize=7.5)
    axes[1].set_xlim(0.75, 1.01)
    axes[1].set_xlabel("Spearman rho of log2FC vs Set 5a Primary")
    axes[1].set_title("Cross-Scenario & Method Effect-Size Concordance")

    p4 = fig_dir / "fig04_sensitivity_and_method_concordance.png"
    fig.savefig(p4, dpi=180)
    plt.close(fig)
    outputs.append({"filename": p4.name, "sha256": compute_sha256(p4)})

    return outputs


def json_safe_write(path: Path, payload: dict[str, Any]) -> None:
    """Write strict RFC 8259 JSON cleanly."""
    path.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def timestamp_utc() -> str:
    """Expose standard UTC timestamp string for provenance manifests."""
    return utc_now_iso()
