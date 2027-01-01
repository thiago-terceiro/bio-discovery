"""BIO-008.2 final annotation audit, QC threshold robustness, and governance specification."""

from __future__ import annotations

import re
from typing import Any, Literal

import numpy as np
import pandas as pd
import yaml
from scipy import stats

from biodiscovery.qc_governance import (
    CORE_X_MARKERS,
    PAIRED_PMS_DONORS,
    SPECIFIC_Y_MARKERS,
    SUPPORTING_Y_MARKERS,
    _median_of_ratios_size_factors,
    _tmm_like_factors,
)
from biodiscovery.reconciliation import _log2_cpm, _pearson_matrix

NonActiveCategory = Literal[
    "secondary_replacement_in_ncbi",
    "secondary_replacement_not_in_ncbi",
    "discontinued_overlaps_active_rrna",
    "discontinued_overlaps_active_non_rrna",
    "discontinued_no_active_overlap",
]

GovernanceTreatment = Literal[
    "retain_candidate",
    "retain_with_qc_flag",
    "exclude_from_primary_pending_owner_approval",
    "identity_unresolved",
    "possible_duplicate_pending_review",
]

EvidenceLabel = Literal[
    "Literature-supported",
    "Dataset-derived descriptive flag",
    "Project-selected sensitivity threshold",
    "Unvalidated heuristic",
]


def _parse_intervals(start_val: Any, stop_val: Any) -> list[tuple[int, int]]:
    """Parse semicolon-delimited multi-locus genomic intervals safely into (min, max) pairs."""
    s_parts = [int(x.strip()) for x in str(start_val).split(";") if x.strip().isdigit()]
    e_parts = [int(x.strip()) for x in str(stop_val).split(";") if x.strip().isdigit()]
    return [(min(a, b), max(a, b)) for a, b in zip(s_parts, e_parts, strict=False)]


def _safe_pearson_spearman(v1: np.ndarray, v2: np.ndarray) -> tuple[float | None, float | None]:
    """Compute finite Pearson and Spearman correlations or return None for constant inputs."""
    if len(v1) < 3 or np.std(v1) == 0 or np.std(v2) == 0:
        return None, None
    rp = float(stats.pearsonr(v1, v2).statistic)
    rs = float(stats.spearmanr(v1, v2).statistic)
    return (
        round(rp, 6) if np.isfinite(rp) else None,
        round(rs, 6) if np.isfinite(rs) else None,
    )


def audit_non_active_features(
    annot_df: pd.DataFrame,
    ncbi_df: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """Audit all Status != 'active' annotation features, overlaps, replacements, and Strategy C."""
    annot = annot_df.copy()
    annot["GeneID"] = annot["GeneID"].astype(str).str.strip()
    annot["Symbol_clean"] = annot["Symbol"].fillna("").astype(str).str.strip()
    annot["Status_clean"] = annot["Status"].fillna("").astype(str).str.strip()
    annot["GeneType_clean"] = annot["GeneType"].fillna("NA").astype(str).str.strip()
    annot["Ensembl_clean"] = annot["EnsemblGeneID"].fillna("").astype(str).str.strip()
    annot["ChrAcc_clean"] = annot["ChrAcc"].fillna("").astype(str).str.strip()
    annot["Orientation_clean"] = annot["Orientation"].fillna("").astype(str).str.strip()
    annot["Description_clean"] = annot["Description"].fillna("").astype(str).str.strip()

    ncbi_ids = set(ncbi_df.index.astype(str))
    annot = annot[annot["GeneID"].isin(ncbi_ids)].copy()

    raw_totals = ncbi_df.sum(axis=1).astype(np.int64)
    cohort_raw_total = int(raw_totals.sum())

    active_df = annot[annot["Status_clean"] == "active"].copy()
    non_active_df = annot[annot["Status_clean"] != "active"].copy()

    active_by_id = active_df.set_index("GeneID")
    active_ids = set(active_by_id.index)

    # Index active genomic intervals by chromosome accession for exact overlap evaluation
    active_by_chr: dict[str, list[tuple[int, int, str, str, str, str]]] = {}
    for row in active_df.itertuples():
        ch = str(row.ChrAcc_clean)
        if not ch:
            continue
        for st, en in _parse_intervals(row.ChrStart, row.ChrStop):
            active_by_chr.setdefault(ch, []).append(
                (
                    st,
                    en,
                    str(row.GeneID),
                    str(row.Symbol_clean),
                    str(row.GeneType_clean),
                    str(row.Orientation_clean),
                )
            )

    def _has_nonempty(col_name: str, val_row: Any) -> bool:
        val = getattr(val_row, col_name, None)
        return val is not None and pd.notna(val) and str(val).strip() != ""

    rep_pattern = re.compile(r"replaced by ID\s+(\d+)", re.I)
    rows: list[dict[str, Any]] = []
    evidence_rows: list[dict[str, Any]] = []

    for row in non_active_df.itertuples():
        gid = str(row.GeneID)
        vec = ncbi_df.loc[gid].to_numpy(dtype=np.float64)
        tot_cnt = int(vec.sum())
        max_cnt = int(vec.max()) if len(vec) else 0
        nz_samples = int((vec > 0).sum())
        pct_raw = round(100.0 * tot_cnt / cohort_raw_total, 6) if cohort_raw_total > 0 else 0.0

        # Genomic overlap check against active features
        ch = str(row.ChrAcc_clean)
        ori = str(row.Orientation_clean)
        ivs = _parse_intervals(row.ChrStart, row.ChrStop)
        feat_span = sum(en - st + 1 for st, en in ivs) if ivs else 0
        overlaps: list[tuple[int, str, str, str, str]] = []
        seen_ov_ids: set[str] = set()
        for st, en in ivs:
            for a_st, a_en, a_gid, a_sym, a_gt, a_ori in active_by_chr.get(ch, []):
                if st <= a_en and a_st <= en:
                    ov_bp = min(en, a_en) - max(st, a_st) + 1
                    overlaps.append((ov_bp, a_gid, a_sym, a_gt, a_ori))
                    seen_ov_ids.add(a_gid)

        overlaps.sort(key=lambda x: x[0], reverse=True)
        has_ov = len(overlaps) > 0
        ov_same_strand = any(o[4] == ori and ori != "" for o in overlaps)
        ov_rrna = any(o[3] == "rRNA" for o in overlaps)
        max_ov_bp = overlaps[0][0] if overlaps else 0
        max_ov_frac = round(min(1.0, max_ov_bp / max(feat_span, 1)), 4) if has_ov else 0.0
        top_ov_gid = overlaps[0][1] if overlaps else None
        top_ov_rp, top_ov_rs = (
            _safe_pearson_spearman(vec, ncbi_df.loc[top_ov_gid].to_numpy(dtype=np.float64))
            if top_ov_gid and top_ov_gid in ncbi_df.index
            else (None, None)
        )
        top_ov_label = "; ".join(f"{o[1]}:{o[2]}({o[3]})" for o in overlaps[:3])

        # Active replacement ID check
        desc = str(row.Description_clean)
        m_rep = rep_pattern.search(desc)
        rep_id = m_rep.group(1) if m_rep else None
        rep_in_active = bool(rep_id and rep_id in active_ids)
        rep_sym = (
            str(active_by_id.loc[rep_id, "Symbol_clean"]) if rep_in_active and rep_id else None
        )
        rep_gt = (
            str(active_by_id.loc[rep_id, "GeneType_clean"]) if rep_in_active and rep_id else None
        )
        rep_rp, rep_rs = (
            _safe_pearson_spearman(vec, ncbi_df.loc[rep_id].to_numpy(dtype=np.float64))
            if rep_in_active and rep_id and rep_id in ncbi_df.index
            else (None, None)
        )

        st_val = str(row.Status_clean)
        if st_val == "secondary":
            cat: NonActiveCategory = (
                "secondary_replacement_in_ncbi"
                if rep_in_active
                else "secondary_replacement_not_in_ncbi"
            )
            ev_src = "NCBI annot Description ('replaced by ID') + active NCBI GeneID lookup"
            conf = "high" if rep_id is not None else "moderate"
        elif ov_rrna:
            cat = "discontinued_overlaps_active_rrna"
            ev_src = (
                "NCBI annot Status=discontinued + GRCh38.p13 coordinate overlap with active rRNA"
            )
            conf = "high"
        elif has_ov:
            cat = "discontinued_overlaps_active_non_rrna"
            ev_src = (
                "NCBI annot Status=discontinued + GRCh38.p13 coordinate overlap with active gene"
            )
            conf = "high"
        else:
            cat = "discontinued_no_active_overlap"
            ev_src = "NCBI annot Status=discontinued; no GRCh38.p13 coordinate overlap in matrix"
            conf = "high"

        has_go = any(
            _has_nonempty(c, row) for c in ("GOFunctionID", "GOProcessID", "GOComponentID")
        )
        has_syn = _has_nonempty("Synonyms", row)
        dups_or_overlaps = bool(has_ov or rep_in_active)

        rec = {
            "GeneID": gid,
            "Symbol": str(row.Symbol_clean),
            "EnsemblGeneID": str(row.Ensembl_clean) if row.Ensembl_clean else None,
            "GeneType": None if row.GeneType_clean == "NA" else str(row.GeneType_clean),
            "Status": st_val,
            "Description": desc if desc else None,
            "has_synonyms": has_syn,
            "has_go_annotation": has_go,
            "Orientation": ori if ori else None,
            "Length": int(row.Length) if pd.notna(getattr(row, "Length", None)) else None,
            "ChrAcc": ch if ch else None,
            "ChrStart": str(row.ChrStart) if pd.notna(row.ChrStart) else None,
            "ChrStop": str(row.ChrStop) if pd.notna(row.ChrStop) else None,
            "total_counts": tot_cnt,
            "max_sample_count": max_cnt,
            "nonzero_samples": nz_samples,
            "pct_of_raw_ncbi_counts": pct_raw,
            "overlaps_active_feature": has_ov,
            "overlapping_active_count": len(seen_ov_ids),
            "overlapping_active_same_strand": ov_same_strand,
            "overlapping_active_rrna": ov_rrna,
            "overlapping_active_top3": top_ov_label if top_ov_label else None,
            "max_overlap_bp": max_ov_bp,
            "max_overlap_fraction": max_ov_frac,
            "replacement_gene_id": rep_id,
            "replacement_in_active_ncbi": rep_in_active,
            "replacement_symbol": rep_sym,
            "replacement_gene_type": rep_gt,
            "replacement_pearson_r": rep_rp,
            "replacement_spearman_r": rep_rs,
            "top_overlap_pearson_r": top_ov_rp,
            "top_overlap_spearman_r": top_ov_rs,
            "duplicates_or_overlaps_active": dups_or_overlaps,
            "non_active_category": cat,
            "evidence_source": ev_src,
            "classification_confidence": conf,
        }
        rows.append(rec)
        if dups_or_overlaps or rep_id is not None or tot_cnt >= 100_000:
            evidence_rows.append(rec)

    full_df = pd.DataFrame(rows).sort_values("total_counts", ascending=False).reset_index(drop=True)
    ev_df = (
        pd.DataFrame(evidence_rows)
        .sort_values("total_counts", ascending=False)
        .reset_index(drop=True)
    )

    # Category & status summaries
    cat_summary: dict[str, dict[str, Any]] = {}
    for cat_name, grp in full_df.groupby("non_active_category"):
        cat_summary[str(cat_name)] = {
            "n_features": int(len(grp)),
            "total_counts": int(grp["total_counts"].sum()),
            "pct_of_non_active_counts": round(
                100.0
                * float(grp["total_counts"].sum())
                / max(float(full_df["total_counts"].sum()), 1.0),
                4,
            ),
            "pct_of_raw_ncbi_counts": round(
                100.0 * float(grp["total_counts"].sum()) / max(float(cohort_raw_total), 1.0), 4
            ),
            "zero_count_features": int((grp["total_counts"] == 0).sum()),
            "ge_100k_count_features": int((grp["total_counts"] >= 100_000).sum()),
        }

    status_summary: dict[str, dict[str, Any]] = {}
    for st_name, grp in full_df.groupby("Status"):
        status_summary[str(st_name)] = {
            "n_features": int(len(grp)),
            "total_counts": int(grp["total_counts"].sum()),
            "empty_genetype": int(grp["GeneType"].isna().sum()),
            "empty_ensembl": int(grp["EnsemblGeneID"].isna().sum()),
            "empty_go": int((~grp["has_go_annotation"]).sum()),
            "empty_synonyms": int((~grp["has_synonyms"]).sum()),
        }

    # Independent investigation of the two canonical BIO-008.1 examples
    def _pair_stats(g1: str, g2: str) -> dict[str, Any]:
        if g1 not in ncbi_df.index or g2 not in ncbi_df.index:
            return {"present_in_ncbi": False}
        v1 = ncbi_df.loc[g1].to_numpy(dtype=np.float64)
        v2 = ncbi_df.loc[g2].to_numpy(dtype=np.float64)
        rp, rs = _safe_pearson_spearman(v1, v2)
        return {
            "present_in_ncbi": True,
            "counts_1": int(v1.sum()),
            "counts_2": int(v2.sum()),
            "pearson_r": rp,
            "spearman_r": rs,
        }

    def _clean_record(rec: dict[str, Any]) -> dict[str, Any]:
        return {k: (None if isinstance(v, float) and np.isnan(v) else v) for k, v in rec.items()}

    loc_rdna = (
        _clean_record(full_df[full_df["GeneID"] == "112268284"].iloc[0].to_dict())
        if "112268284" in set(full_df["GeneID"])
        else {}
    )
    loc_rep = (
        _clean_record(full_df[full_df["GeneID"] == "107987206"].iloc[0].to_dict())
        if "107987206" in set(full_df["GeneID"])
        else {}
    )
    example_investigation = {
        "LOC112268284_vs_RNA45SN3": {
            "record": loc_rdna,
            "vs_RNA45SN3_109910379": _pair_stats("112268284", "109910379"),
            "vs_RNA28SN3_109910382": _pair_stats("112268284", "109910382"),
            "vs_RNA45SN1_106631777": _pair_stats("112268284", "106631777"),
            "distinct_exclusion_rationale": (
                "Discontinued unannotated locus physically overlapping nuclear rDNA (RNA45SN3/"
                "RNA28SN3 on NC_000021.9); acts as rRNA spillover and inflates TMM spread if kept."
            ),
        },
        "LOC107987206_vs_RN7SL1": {
            "record": loc_rep,
            "vs_RN7SL1_6029": _pair_stats("107987206", "6029"),
            "distinct_exclusion_rationale": (
                "Secondary obsolete GeneID ('replaced by ID 6029') for active scRNA RN7SL1 "
                "(7SL SRP RNA, not rRNA). Tracks RN7SL1 almost identically (exact double-count "
                "artifact in featureCounts); exclude secondary ID rather than summing or keeping."
            ),
        },
    }

    # Quantitative comparison: Strategy C (excl 39 rRNA + all 1,610 non-active)
    # vs Strategy C_narrow (excl 39 rRNA + rDNA-overlap discontinued + active secondary reps only)
    rrna_ids = set(annot.loc[annot["GeneType_clean"] == "rRNA", "GeneID"])
    non_active_all_ids = set(full_df["GeneID"])
    narrow_excl_non_active = set(
        full_df.loc[
            full_df["non_active_category"].isin(
                ["secondary_replacement_in_ncbi", "discontinued_overlaps_active_rrna"]
            ),
            "GeneID",
        ]
    )
    strat_c_ids = [g for g in ncbi_df.index if g not in rrna_ids and g not in non_active_all_ids]
    strat_cnarrow_ids = [
        g for g in ncbi_df.index if g not in rrna_ids and g not in narrow_excl_non_active
    ]

    arr_c = ncbi_df.loc[strat_c_ids].to_numpy(dtype=np.float64)
    arr_cn = ncbi_df.loc[strat_cnarrow_ids].to_numpy(dtype=np.float64)
    tmm_c = _tmm_like_factors(arr_c)
    tmm_cn = _tmm_like_factors(arr_cn)
    mor_c = _median_of_ratios_size_factors(arr_c)
    mor_cn = _median_of_ratios_size_factors(arr_cn)
    _, tmm_c_vs_cn_spearman = _safe_pearson_spearman(tmm_c, tmm_cn)

    strategy_comparison = {
        "Strategy_C_active_non_rrna": {
            "n_features": len(strat_c_ids),
            "n_excluded_from_ncbi_39376": len(ncbi_df.index) - len(strat_c_ids),
            "total_counts_retained": int(arr_c.sum()),
            "tmm_min": round(float(tmm_c.min()), 4),
            "tmm_max": round(float(tmm_c.max()), 4),
            "tmm_max_over_min": round(float(tmm_c.max() / max(tmm_c.min(), 1e-12)), 3),
            "mor_max_over_min": round(float(mor_c.max() / max(mor_c.min(), 1e-12)), 2),
        },
        "Strategy_C_narrow_selective": {
            "n_features": len(strat_cnarrow_ids),
            "n_excluded_from_ncbi_39376": len(ncbi_df.index) - len(strat_cnarrow_ids),
            "total_counts_retained": int(arr_cn.sum()),
            "retains_unannotated_discontinued_features": int(
                len(non_active_all_ids - narrow_excl_non_active)
            ),
            "retains_unannotated_discontinued_counts": int(arr_cn.sum() - arr_c.sum()),
            "tmm_min": round(float(tmm_cn.min()), 4),
            "tmm_max": round(float(tmm_cn.max()), 4),
            "tmm_max_over_min": round(float(tmm_cn.max() / max(tmm_cn.min(), 1e-12)), 3),
            "mor_max_over_min": round(float(mor_cn.max() / max(mor_cn.min(), 1e-12)), 2),
        },
        "tmm_factor_spearman_C_vs_Cnarrow": tmm_c_vs_cn_spearman,
        "retained_only_in_Cnarrow_overlapping_active_features": int(
            full_df.loc[
                full_df["GeneID"].isin(non_active_all_ids - narrow_excl_non_active),
                "overlaps_active_feature",
            ].sum()
        ),
        "policy_conclusion": (
            "Strategy C (excluding all 1,610 Status != 'active' features) is strongly preferable: "
            "100% of non-active features lack GeneType, EnsemblGeneID, Synonyms, and GO metadata, "
            "cannot participate in pathway enrichment or GeneID-to-Ensembl concordance, and "
            "58% overlap active loci. Removing them leaves TMM scaling virtually unchanged."
        ),
    }

    summary = {
        "total_non_active_features": int(len(full_df)),
        "total_non_active_counts": int(full_df["total_counts"].sum()),
        "pct_of_raw_ncbi_counts": round(
            100.0 * float(full_df["total_counts"].sum()) / max(float(cohort_raw_total), 1.0), 4
        ),
        "status_summary": status_summary,
        "category_summary": cat_summary,
        "overlap_summary": {
            "overlaps_any_active_feature": int(full_df["overlaps_active_feature"].sum()),
            "overlaps_same_strand_active": int(full_df["overlapping_active_same_strand"].sum()),
            "overlaps_active_rrna": int(full_df["overlapping_active_rrna"].sum()),
            "has_active_replacement_in_ncbi": int(full_df["replacement_in_active_ncbi"].sum()),
            "total_duplicating_or_overlapping_active": int(
                full_df["duplicates_or_overlaps_active"].sum()
            ),
        },
        "example_investigation": example_investigation,
        "strategy_c_vs_narrow_comparison": strategy_comparison,
    }
    return full_df, ev_df, summary


def _classify_sex_row(
    row: pd.Series,
    pub_sex: str,
    use_author: bool,
    min_lib_insufficient: int,
    min_lib_discordant: int,
    male_xist_max: float,
    male_y6_mean_min: float,
    male_y6_det_min: int,
    male_y6_drop1_min: int,
    male_y6_raw_ge10_min: int,
    female_xist_min: float,
    female_y6_mean_max: float,
    female_y6_det_max: int,
    female_xist_raw_min: int,
) -> str:
    """Evaluate descriptive sex-marker classification under explicit threshold parameters."""
    prefix = "author" if use_author else "ncbi"
    lib_col = "author_total_counts" if use_author else "ncbi_active_non_rrna_counts"
    lib_val = row.get(lib_col)
    if not use_author and pd.isna(lib_val):
        prefix = "author"
        lib_val = row.get("author_total_counts")

    ref_lib = int(lib_val) if pd.notna(lib_val) else 0
    a_xist_raw = int(row["author_XIST_raw"])
    a_y_sum = int(row["author_y6_sum_raw"])

    if ref_lib < min_lib_insufficient or (a_xist_raw < 10 and a_y_sum < 15):
        return "insufficient_data"

    xist_lcpm = float(row[f"{prefix}_XIST_log2cpm"])
    y6_mean = float(row[f"{prefix}_y6_mean_log2cpm"])
    y6_det = int(row[f"{prefix}_y6_detected_lcpm_ge2"])
    y6_raw_det = int(row[f"{prefix}_y6_detected_ge10"])
    xist_raw = int(row[f"{prefix}_XIST_raw"])

    y6_lcpms = sorted(
        [float(row[f"{prefix}_{sym}_log2cpm"]) for sym in SPECIFIC_Y_MARKERS],
        reverse=True,
    )
    y_drop1 = sum(1 for v in y6_lcpms[1:] if v >= 2.0)

    male_like = (
        y6_det >= male_y6_det_min
        and y_drop1 >= male_y6_drop1_min
        and y6_mean >= male_y6_mean_min
        and xist_lcpm <= male_xist_max
    )
    female_like = (
        xist_lcpm >= female_xist_min
        and y6_det <= female_y6_det_max
        and y6_mean <= female_y6_mean_max
    )

    if male_like and pub_sex == "M":
        return "metadata_consistent"
    if female_like and pub_sex == "F":
        return "metadata_consistent"
    if (male_like and pub_sex == "F") or (female_like and pub_sex == "M"):
        low_depth = (
            ref_lib < min_lib_discordant
            or (male_like and y6_raw_det < male_y6_raw_ge10_min)
            or (female_like and xist_raw < female_xist_raw_min)
        )
        return "inconclusive" if low_depth else "sex_marker_discordant"
    return "inconclusive"


def audit_sex_marker_threshold_robustness(
    sex_df: pd.DataFrame,
    inv_df: pd.DataFrame | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """Evaluate sex-marker cutoff sensitivity, depth sensitivity, and marker distributions."""
    _ = inv_df  # accepted for API symmetry; all metadata is preserved in sex_df
    df = sex_df.copy()

    regimes: list[dict[str, Any]] = [
        {"regime": "P0_baseline_bio008_1"},
        {"regime": "P1_xist_male_tight_3_0", "male_xist_max": 3.0},
        {"regime": "P2_xist_male_tight_3_5", "male_xist_max": 3.5},
        {"regime": "P3_xist_male_loose_5_5", "male_xist_max": 5.5},
        {"regime": "P4_xist_female_tight_9_0", "female_xist_min": 9.0},
        {"regime": "P5_xist_female_loose_7_0", "female_xist_min": 7.0},
        {
            "regime": "P6_y6_mean_tight_4_0",
            "male_y6_mean_min": 4.0,
            "female_y6_mean_max": 1.0,
        },
        {
            "regime": "P7_y6_mean_loose_3_0",
            "male_y6_mean_min": 3.0,
            "female_y6_mean_max": 1.8,
        },
        {
            "regime": "P8_y6_det_relaxed_4of6",
            "male_y6_det_min": 4,
            "male_y6_drop1_min": 3,
        },
        {
            "regime": "P9_depth_relaxed_200k",
            "min_lib_insufficient": 50_000,
            "min_lib_discordant": 200_000,
            "male_y6_raw_ge10_min": 2,
        },
        {
            "regime": "P10_depth_strict_1m",
            "min_lib_insufficient": 1_000_000,
            "min_lib_discordant": 1_000_000,
        },
        {
            "regime": "P11_depth_strict_2m",
            "min_lib_insufficient": 1_000_000,
            "min_lib_discordant": 2_000_000,
        },
        {"regime": "P12_author_matrix_baseline", "use_author": True},
    ]

    defaults: dict[str, Any] = {
        "use_author": False,
        "min_lib_insufficient": 100_000,
        "min_lib_discordant": 500_000,
        "male_xist_max": 4.5,
        "male_y6_mean_min": 3.5,
        "male_y6_det_min": 5,
        "male_y6_drop1_min": 4,
        "male_y6_raw_ge10_min": 4,
        "female_xist_min": 8.0,
        "female_y6_mean_max": 1.2,
        "female_y6_det_max": 1,
        "female_xist_raw_min": 100,
    }

    regime_preds: dict[str, list[str]] = {}
    sens_rows: list[dict[str, Any]] = []

    for reg in regimes:
        params = {**defaults, **{k: v for k, v in reg.items() if k != "regime"}}
        preds = [
            _classify_sex_row(row, str(row["published_donor_sex"]), **params)
            for _, row in df.iterrows()
        ]
        rname = str(reg["regime"])
        regime_preds[rname] = preds

    p0_preds = regime_preds["P0_baseline_bio008_1"]
    titles = df["sample_title"].astype(str).tolist()

    for reg in regimes:
        rname = str(reg["regime"])
        params = {**defaults, **{k: v for k, v in reg.items() if k != "regime"}}
        preds = regime_preds[rname]
        counts = pd.Series(preds).value_counts().to_dict()
        changed = [t for t, a, b in zip(titles, p0_preds, preds, strict=True) if a != b]
        sens_rows.append(
            {
                "regime": rname,
                "matrix_source": "author" if params["use_author"] else "ncbi",
                "min_lib_insufficient": params["min_lib_insufficient"],
                "min_lib_discordant": params["min_lib_discordant"],
                "male_xist_max": params["male_xist_max"],
                "male_y6_mean_min": params["male_y6_mean_min"],
                "male_y6_det_min": params["male_y6_det_min"],
                "female_xist_min": params["female_xist_min"],
                "female_y6_mean_max": params["female_y6_mean_max"],
                "n_metadata_consistent": int(counts.get("metadata_consistent", 0)),
                "n_sex_marker_discordant": int(counts.get("sex_marker_discordant", 0)),
                "n_inconclusive": int(counts.get("inconclusive", 0)),
                "n_insufficient_data": int(counts.get("insufficient_data", 0)),
                "n_changed_vs_P0": len(changed),
                "changed_samples": "; ".join(changed) if changed else "none",
            }
        )

    sens_df = pd.DataFrame(sens_rows)

    # Sample-level stability across all 13 regimes
    depth_regimes = [
        "P0_baseline_bio008_1",
        "P9_depth_relaxed_200k",
        "P10_depth_strict_1m",
        "P11_depth_strict_2m",
    ]
    thresh_regimes = [
        r["regime"]
        for r in regimes
        if r["regime"] not in depth_regimes and r["regime"] != "P12_author_matrix_baseline"
    ]

    stab_rows: list[dict[str, Any]] = []
    for idx_i, (_, row) in enumerate(df.iterrows()):
        hist_obs = str(row["sex_marker_observation"])
        p0_obs = p0_preds[idx_i]
        all_obs = [regime_preds[r["regime"]][idx_i] for r in regimes]
        unique_obs = sorted(set(all_obs))
        depth_obs = {regime_preds[r][idx_i] for r in depth_regimes}
        thresh_obs = {regime_preds[r][idx_i] for r in [depth_regimes[0], *thresh_regimes]}

        is_depth_sens = len(depth_obs) > 1
        is_thresh_sens = len(thresh_obs) > 1
        is_mat_sens = regime_preds["P12_author_matrix_baseline"][idx_i] != p0_obs
        n_unchanged = sum(1 for v in all_obs if v == p0_obs)

        if len(unique_obs) == 1:
            short = {
                "metadata_consistent": "invariant_consistent",
                "sex_marker_discordant": "invariant_discordant",
                "inconclusive": "invariant_inconclusive",
                "insufficient_data": "invariant_insufficient",
            }[p0_obs]
        elif is_depth_sens and is_thresh_sens:
            short = "threshold_and_depth_sensitive"
        elif is_depth_sens:
            short = "depth_sensitive"
        elif is_thresh_sens:
            short = "threshold_sensitive"
        else:
            short = "matrix_sensitive"

        stab_rows.append(
            {
                "sample_index": int(row["sample_index"]),
                "gsm_accession": str(row["gsm_accession"]),
                "sample_title": str(row["sample_title"]),
                "geo_donor_id": str(row["geo_donor_id"]),
                "published_donor_sex": str(row["published_donor_sex"]),
                "ncbi_active_non_rrna_counts": (
                    int(row["ncbi_active_non_rrna_counts"])
                    if pd.notna(row["ncbi_active_non_rrna_counts"])
                    else None
                ),
                "historical_bio008_1_observation": hist_obs,
                "reproduced_P0_observation": p0_obs,
                "n_regimes_unchanged_of_13": n_unchanged,
                "observed_classifications": " | ".join(unique_obs),
                "is_threshold_sensitive": is_thresh_sens,
                "is_depth_sensitive": is_depth_sens,
                "is_matrix_sensitive": is_mat_sens,
                "stability_category": short,
            }
        )

    stab_df = pd.DataFrame(stab_rows)

    # Distributions among metadata-labelled M/F and consistent M/F
    def _dist_summary(sub: pd.DataFrame) -> dict[str, dict[str, float]]:
        out: dict[str, dict[str, float]] = {}
        for sex_val in ("M", "F"):
            grp = sub[sub["published_donor_sex"] == sex_val].dropna(subset=["ncbi_XIST_log2cpm"])
            if grp.empty:
                continue
            out[sex_val] = {
                "n_ncbi_samples": int(len(grp)),
                "xist_min": round(float(grp["ncbi_XIST_log2cpm"].min()), 3),
                "xist_p05": round(float(grp["ncbi_XIST_log2cpm"].quantile(0.05)), 3),
                "xist_median": round(float(grp["ncbi_XIST_log2cpm"].median()), 3),
                "xist_p95": round(float(grp["ncbi_XIST_log2cpm"].quantile(0.95)), 3),
                "xist_max": round(float(grp["ncbi_XIST_log2cpm"].max()), 3),
                "y6_mean_min": round(float(grp["ncbi_y6_mean_log2cpm"].min()), 3),
                "y6_mean_p05": round(float(grp["ncbi_y6_mean_log2cpm"].quantile(0.05)), 3),
                "y6_mean_median": round(float(grp["ncbi_y6_mean_log2cpm"].median()), 3),
                "y6_mean_p95": round(float(grp["ncbi_y6_mean_log2cpm"].quantile(0.95)), 3),
                "y6_mean_max": round(float(grp["ncbi_y6_mean_log2cpm"].max()), 3),
            }
        return out

    consistent_df = df[df["sex_marker_observation"] == "metadata_consistent"]
    summary = {
        "historical_bio008_1_preserved_exact_match": bool(
            p0_preds == df["sex_marker_observation"].tolist()
        ),
        "threshold_provenance_note": (
            "All cutoffs (e.g., XIST<=4.5 / >=8.0, Y6_mean>=3.5 / <=1.2, 100k / 500k non-rRNA "
            "depth) are Dataset-derived descriptive flags anchored on the observed bimodal cohort "
            "gap and X-gametolog separation; they are NOT externally validated universal standards."
        ),
        "stability_vs_identity_note": (
            "Threshold invariance across perturbations measures classification robustness of "
            "transcript patterns only; it does NOT establish donor identity without SNP genotyping."
        ),
        "all_labeled_distributions": _dist_summary(df),
        "consistent_subset_distributions": _dist_summary(consistent_df),
        "stability_category_counts": {
            str(k): int(v) for k, v in stab_df["stability_category"].value_counts().items()
        },
        "changed_in_any_regime_samples": stab_df.loc[
            stab_df["n_regimes_unchanged_of_13"] < len(regimes),
            [
                "sample_index",
                "sample_title",
                "geo_donor_id",
                "published_donor_sex",
                "historical_bio008_1_observation",
                "observed_classifications",
                "stability_category",
            ],
        ].to_dict("records"),
        "invariant_discordant_samples": stab_df.loc[
            stab_df["stability_category"] == "invariant_discordant", "sample_title"
        ].tolist(),
        "marker_roles": {
            "x_inactivation": list(CORE_X_MARKERS),
            "specific_non_par_y": list(SPECIFIC_Y_MARKERS),
            "supporting_x_homolog_y": list(SUPPORTING_Y_MARKERS),
        },
    }
    return sens_df, stab_df, summary


def build_sample_governance_decision_matrix(
    inv_df: pd.DataFrame,
    rrna_qc_df: pd.DataFrame,
    sex_df: pd.DataFrame,
    sample_stability_df: pd.DataFrame,
    pairs_df: pd.DataFrame,
    crosswalk_df: pd.DataFrame,
    ncbi_df: pd.DataFrame,
    feature_class_map: dict[str, str],
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """Build complete 98-sample governance matrix, flagged subset, and evidence adjudications."""
    dup_by_gsm: dict[str, str] = {}
    if not pairs_df.empty:
        prio = {
            "near_duplicate_signal": 3,
            "possible_technical_replicate": 2,
            "unresolved_similarity": 1,
            "no_material_similarity_signal": 0,
        }
        for r in pairs_df.itertuples():
            sig = str(r.similarity_classification)
            for gsm in (str(r.gsm_1), str(r.gsm_2)):
                prev = dup_by_gsm.get(gsm, "no_material_similarity_signal")
                if prio[sig] > prio[prev]:
                    dup_by_gsm[gsm] = sig

    cw_by_col = crosswalk_df.set_index("author_column")
    rrna_by_gsm = rrna_qc_df.set_index("gsm_accession")
    sex_by_gsm = sex_df.set_index("gsm_accession")
    stab_by_gsm = sample_stability_df.set_index("gsm_accession")

    rows: list[dict[str, Any]] = []
    for r in inv_df.itertuples():
        idx = int(r.sample_index)
        gsm = str(r.gsm_accession)
        g58 = f"G58-{idx}"
        donor = str(r.geo_donor_id)
        lesion = str(r.lesion_code)
        in_paired = donor in PAIRED_PMS_DONORS

        q = rrna_by_gsm.loc[gsm]
        sx = sex_by_gsm.loc[gsm]
        sb = stab_by_gsm.loc[gsm]
        cm = cw_by_col.loc[g58]

        rrna_pct = (
            float(q["ncbi_annotated_rrna_pct"]) if pd.notna(q["ncbi_annotated_rrna_pct"]) else None
        )
        non_rrna = (
            int(q["ncbi_active_non_rrna_counts_stratC"])
            if pd.notna(q["ncbi_active_non_rrna_counts_stratC"])
            else None
        )
        raw_tot = int(q["ncbi_raw_total_counts"]) if pd.notna(q["ncbi_raw_total_counts"]) else None
        map_conf = str(cm["mapping_classification"])
        sex_obs = str(sx["sex_marker_observation"])
        sex_stab = str(sb["stability_category"])
        dup_obs = dup_by_gsm.get(gsm, "no_material_similarity_signal")
        bank_basis = str(r.bank_id_mapping_basis)

        is_missing = raw_tot is None
        is_rrna_90 = rrna_pct is not None and rrna_pct > 90.0
        is_rrna_50 = rrna_pct is not None and rrna_pct > 50.0
        is_low_non_rrna = non_rrna is not None and non_rrna < 3_000_000
        is_sex_disc = sex_obs == "sex_marker_discordant"
        is_sex_unres = sex_obs in {"inconclusive", "insufficient_data"}
        is_dup = dup_obs == "near_duplicate_signal"
        is_map_unc = map_conf in {"unresolved", "ambiguous"}
        is_bank_inf = bank_basis.startswith("order_inferred")

        concerns: list[str] = []
        if is_missing:
            concerns.append(f"omitted_in_ncbi (author_total={int(q['author_total_counts']):,})")
        if is_rrna_90:
            concerns.append(f"extreme_rrna_{rrna_pct:.2f}pct_gt90")
        elif is_rrna_50:
            concerns.append(f"elevated_rrna_{rrna_pct:.2f}pct_50_to_90")
        if is_low_non_rrna and not is_missing:
            concerns.append(f"non_rrna_lt_3M ({non_rrna:,})")
        if is_sex_disc:
            concerns.append(f"sex_marker_discordant_vs_{sx['published_donor_sex']} ({sex_stab})")
        elif is_sex_unres:
            concerns.append(f"sex_marker_{sex_obs} ({sex_stab})")
        if is_dup:
            concerns.append("near_duplicate_triplicate_r_0998")
        if is_map_unc:
            concerns.append(f"author_crosswalk_{map_conf}")
        if is_bank_inf:
            concerns.append("c2_c3_bank_id_order_inferred")

        if is_missing or is_rrna_90 or is_sex_disc:
            treat: GovernanceTreatment = "exclude_from_primary_pending_owner_approval"
            can_exploratory = False
            req_sens_excl = True
            conf = "high"
            reason = "; ".join(concerns)
        elif is_dup:
            treat = "possible_duplicate_pending_review"
            can_exploratory = False
            req_sens_excl = True
            conf = "high"
            reason = (
                "Sex-consistent & deep (139.2M non-rRNA) but member of r=0.998 cross-donor "
                "triplicate with ambiguous Author crosswalk; exclude unless SNP-verified"
            )
        elif is_sex_unres:
            treat = "identity_unresolved"
            can_exploratory = False
            req_sens_excl = True
            conf = "moderate"
            reason = "; ".join(concerns)
        elif is_rrna_50 or is_bank_inf:
            treat = "retain_with_qc_flag"
            can_exploratory = True
            req_sens_excl = bool(is_rrna_50)
            conf = "moderate"
            reason = "; ".join(concerns)
        else:
            treat = "retain_candidate"
            can_exploratory = True
            req_sens_excl = False
            conf = "high"
            reason = "Passes technical rRNA/depth QC, sex-marker consistency, and unique crosswalk"

        rows.append(
            {
                "sample_index": idx,
                "gsm_accession": gsm,
                "sample_title": str(r.sample_title),
                "author_column": g58,
                "geo_donor_id": donor,
                "lesion_code": lesion,
                "in_paired_pms_cohort": in_paired,
                "published_donor_sex": str(sx["published_donor_sex"]),
                "mapping_confidence": map_conf,
                "ncbi_annotated_rrna_pct": rrna_pct,
                "ncbi_active_non_rrna_counts": non_rrna,
                "author_total_counts": int(q["author_total_counts"]),
                "sex_marker_observation": sex_obs,
                "sex_threshold_stability": sex_stab,
                "near_duplicate_observation": dup_obs,
                "technical_qc_concerns": "; ".join(concerns) if concerns else "none",
                "proposed_governance_treatment": treat,
                "can_remain_in_exploratory_analysis": can_exploratory,
                "requires_sensitivity_exclusion": req_sens_excl,
                "explicit_reason": reason,
                "evidence_confidence": conf,
            }
        )

    full_df = pd.DataFrame(rows)
    flagged_df = (
        full_df[full_df["proposed_governance_treatment"] != "retain_candidate"]
        .copy()
        .reset_index(drop=True)
    )

    # Descriptive similarity adjudication for MS8_Sample_30 / MS3_Sample_31 & MS7_82 / MS9_83
    cls_series = pd.Series(feature_class_map).reindex(ncbi_df.index).fillna("unknown")
    active_non_rrna_ids = cls_series[
        ~cls_series.isin(
            [
                "nuclear_rrna_45s_28s_18s",
                "nuclear_rrna_5_8s",
                "nuclear_rrna_5s",
                "mitochondrial_rrna",
                "other_annotated_rrna",
                "discontinued_or_secondary_rdna_overlap",
                "discontinued_or_secondary_other",
            ]
        )
    ].index
    non_rrna_df = ncbi_df.loc[active_non_rrna_ids]
    expr_mask = (non_rrna_df >= 10).sum(axis=1) >= max(1, int(np.ceil(non_rrna_df.shape[1] * 0.5)))
    if int(expr_mask.sum()) < 20:
        expr_mask = (non_rrna_df > 0).sum(axis=1) >= 1
    lc_expr = _log2_cpm(non_rrna_df.loc[expr_mask].to_numpy(dtype=np.float64))
    std_expr = lc_expr.std(axis=1, keepdims=True)
    z_expr = (lc_expr - lc_expr.mean(axis=1, keepdims=True)) / np.where(std_expr > 0, std_expr, 1.0)
    z_mat = _pearson_matrix(z_expr, z_expr)
    col_pos = {str(c): i for i, c in enumerate(ncbi_df.columns)}
    inv_by_gsm = inv_df.set_index("gsm_accession")

    def _top_z_matches(target_gsm: str, n: int = 5) -> list[dict[str, Any]]:
        if target_gsm not in col_pos:
            return []
        ti = col_pos[target_gsm]
        scored: list[tuple[float, str]] = []
        for c, j in col_pos.items():
            if c == target_gsm:
                continue
            scored.append((float(z_mat[ti, j]), c))
        scored.sort(key=lambda x: x[0], reverse=True)
        out: list[dict[str, Any]] = []
        for zr, ogsm in scored[:n]:
            orow = inv_by_gsm.loc[ogsm]
            out.append(
                {
                    "gsm": ogsm,
                    "sample_title": str(orow["sample_title"]),
                    "donor": str(orow["geo_donor_id"]),
                    "lesion": str(orow["lesion_code"]),
                    "expr_zscore_r": round(zr, 4),
                }
            )
        return out

    ms30_vs_ms31_z = (
        round(float(z_mat[col_pos["GSM4114325"], col_pos["GSM4114326"]]), 4)
        if "GSM4114325" in col_pos and "GSM4114326" in col_pos
        else None
    )
    ms82_vs_ms83_z = (
        round(float(z_mat[col_pos["GSM4114377"], col_pos["GSM4114378"]]), 4)
        if "GSM4114377" in col_pos and "GSM4114378" in col_pos
        else None
    )

    adjudication = {
        "treatment_counts_all_98": {
            str(k): int(v)
            for k, v in full_df["proposed_governance_treatment"].value_counts().items()
        },
        "flagged_count": int(len(flagged_df)),
        "near_duplicate_triplet_73_76_78": {
            "samples": ["MS10_Sample_73", "MS1_Sample_76", "MS2_Sample_78"],
            "evidence": (
                "Closed cross-donor/cross-lesion triplet with within-NCBI z_r=0.9759-0.9806 "
                "(surviving top-100 dominant-gene removal) and near-identical male-like sex "
                "markers (XIST=3.18-3.21, Y6_mean=5.89-5.90), despite distinct SRA spot counts "
                "(122M, 302M, 297M)."
            ),
            "adjudication": (
                "Exclude MS10_Sample_73 and MS2_Sample_78 (also sex-marker discordant); classify "
                "MS1_Sample_76 as possible_duplicate_pending_review and exclude conservatively "
                "from primary/sensitivity sets because expression similarity alone cannot prove "
                "source identity without SNP genotyping."
            ),
        },
        "mixed_marker_MS4_Sample_52_and_MS7_Sample_82": {
            "MS4_Sample_52": (
                "Published M (NAWM, 3.03M non-rRNA, 62.70% rRNA) with genuine mixed XIST+/Y+ "
                "(XIST=6.11, TSIX=4.49, 6/6 Y6_mean=5.33); invariant inconclusive across 12/13 "
                "regimes. Cannot exclude contamination/mixture -> identity_unresolved, exclude "
                "from primary."
            ),
            "MS7_Sample_82": (
                "Published M (RL, 473k non-rRNA, 97.95% rRNA) showing mixed XIST+/Y+ (XIST=10.50, "
                "5/6 Y6_mean=3.32) under severe rRNA failure -> exclude_from_primary_pending_owner_"
                "approval."
            ),
        },
        "low_depth_rrna_collapsed_samples": {
            "count": 11,
            "samples": flagged_df.loc[
                flagged_df["ncbi_annotated_rrna_pct"].fillna(0) > 90.0, "sample_title"
            ].tolist()
            + ["MS4_Sample_21"],
            "adjudication": (
                "All 10 >90% rRNA samples (211k-2.93M active non-rRNA) plus MS4_Sample_21 (25k "
                "author, omitted in NCBI) fail technical library quality regardless of rRNA "
                "filtering -> exclude_from_primary_pending_owner_approval."
            ),
        },
        "c5_control_donor": {
            "samples": [f"C5_Sample_{i}" for i in (8, 10, 13, 25, 33)],
            "adjudication": (
                "All 5/5 C5 WM samples (published F, PDC40) exhibit invariant high-depth multi-"
                "marker Y+/XIST- signal (Y6_mean=5.56-6.12, XIST=0.50-1.10) across both matrices "
                "-> exclude_from_primary_pending_owner_approval (zero sex reassignment)."
            ),
        },
        "adjacent_pairs_30_31_and_82_83": {
            "MS8_Sample_30_vs_MS3_Sample_31": {
                "direct_zscore_r": ms30_vs_ms31_z,
                "MS8_Sample_30_top5_z_matches": _top_z_matches("GSM4114325"),
                "MS3_Sample_31_top5_z_matches": _top_z_matches("GSM4114326"),
                "adjudication": (
                    "High-depth (25.2M & 37.5M non-rRNA) adjacent opposite-sex discordances "
                    "(MS8_Sample_30 published M is XIST+/Y-; MS3_Sample_31 published F is "
                    "Y+/XIST-), invariant across 13 regimes. Adjacent swap hypothesis cannot be "
                    "proven or reassigned without SNP verification -> exclude both."
                ),
            },
            "MS7_Sample_82_vs_MS9_Sample_83": {
                "direct_zscore_r": ms82_vs_ms83_z,
                "MS7_Sample_82_top5_z_matches": _top_z_matches("GSM4114377"),
                "MS9_Sample_83_top5_z_matches": _top_z_matches("GSM4114378"),
                "adjudication": (
                    "Both suffer >97.9% rRNA collapse (<500k non-rRNA counts) AND yield mixed/"
                    "inconclusive sex signals -> exclude both primarily on catastrophic technical "
                    "rRNA/depth failure without inferring any swap."
                ),
            },
        },
    }
    return full_df, flagged_df, adjudication


def build_paired_cohort_sensitivity_sets(
    decision_df: pd.DataFrame,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Define explicit, reproducible paired-cohort sensitivity sets across all 7 PMS donors."""
    paired = decision_df[decision_df["in_paired_pms_cohort"]].copy().reset_index(drop=True)

    # Compute boolean inclusion masks per sensitivity definition (no optimization to save donors!)
    in_ncbi = paired["ncbi_active_non_rrna_counts"].notna()
    rrna_pct = paired["ncbi_annotated_rrna_pct"].fillna(100.0)
    non_rrna = paired["ncbi_active_non_rrna_counts"].fillna(0)
    sex_obs = paired["sex_marker_observation"].astype(str)
    dup_obs = paired["near_duplicate_observation"].astype(str)

    scenarios: list[tuple[str, str, pd.Series]] = [
        (
            "Set_1_all_paired_flags_retained",
            "All 59 GEO paired-donor samples (58 present in NCBI + MS4_Sample_21 omitted in NCBI)",
            pd.Series(True, index=paired.index),
        ),
        (
            "Set_2a_strict_tech_rrna90_or_lt3m",
            "Exclude omitted NCBI sample + >90% annotated rRNA OR <3M active non-rRNA counts",
            in_ncbi & (rrna_pct <= 90.0) & (non_rrna >= 3_000_000),
        ),
        (
            "Set_2b_strict_tech_rrna50_or_lt5m",
            "Exclude omitted NCBI sample + >50% annotated rRNA OR <5M active non-rRNA counts",
            in_ncbi & (rrna_pct <= 50.0) & (non_rrna >= 5_000_000),
        ),
        (
            "Set_3_identity_uncertainty_sensitivity",
            "Exclude omitted NCBI + sex_marker_discordant + sex_marker_inconclusive",
            in_ncbi
            & (~sex_obs.isin(["sex_marker_discordant", "inconclusive", "insufficient_data"])),
        ),
        (
            "Set_4_near_duplicate_sensitivity",
            "Exclude omitted NCBI + near_duplicate_signal (MS1_Sample_76)",
            in_ncbi & (dup_obs != "near_duplicate_signal"),
        ),
        (
            "Set_5a_combined_conservative_rrna90",
            "Combined primary exploratory candidate: Set_2a & Set_3 & Set_4",
            in_ncbi
            & (rrna_pct <= 90.0)
            & (non_rrna >= 3_000_000)
            & (~sex_obs.isin(["sex_marker_discordant", "inconclusive", "insufficient_data"]))
            & (dup_obs != "near_duplicate_signal"),
        ),
        (
            "Set_5b_combined_conservative_rrna50",
            "Combined strict technical sensitivity: Set_2b & Set_3 & Set_4",
            in_ncbi
            & (rrna_pct <= 50.0)
            & (non_rrna >= 5_000_000)
            & (~sex_obs.isin(["sex_marker_discordant", "inconclusive", "insufficient_data"]))
            & (dup_obs != "near_duplicate_signal"),
        ),
    ]

    membership_df = paired[
        [
            "sample_index",
            "gsm_accession",
            "sample_title",
            "author_column",
            "geo_donor_id",
            "lesion_code",
            "proposed_governance_treatment",
            "explicit_reason",
        ]
    ].copy()

    scenario_details: dict[str, Any] = {}
    for s_name, desc, mask in scenarios:
        membership_df[s_name] = mask.astype(bool)
        retained = paired[mask]
        excluded = paired[~mask]

        donor_map: dict[str, Any] = {}
        nawm_counts: list[int] = []
        focal_counts: list[int] = []
        single_state_donors: list[str] = []
        ineligible_donors: list[str] = []

        for d in PAIRED_PMS_DONORS:
            d_sub = paired[paired["geo_donor_id"] == d]
            d_ret = retained[retained["geo_donor_id"] == d]
            d_exc = excluded[excluded["geo_donor_id"] == d]
            d_nawm = d_ret[d_ret["lesion_code"] == "NAWM"]
            d_focal = d_ret[d_ret["lesion_code"] != "NAWM"]

            n_nw = int(len(d_nawm))
            n_fc = int(len(d_focal))
            nawm_counts.append(n_nw)
            focal_counts.append(n_fc)
            paired_ok = n_nw >= 1 and n_fc >= 1
            if not paired_ok:
                ineligible_donors.append(d)
            if n_nw == 1 or n_fc == 1:
                single_state_donors.append(d)

            donor_map[d] = {
                "paired_eligible": paired_ok,
                "nawm_count": n_nw,
                "focal_count": n_fc,
                "nawm_gsms": d_nawm["gsm_accession"].tolist(),
                "nawm_titles": d_nawm["sample_title"].tolist(),
                "focal_gsms": d_focal["gsm_accession"].tolist(),
                "focal_titles": d_focal["sample_title"].tolist(),
                "excluded": [
                    {
                        "gsm_accession": str(er.gsm_accession),
                        "sample_title": str(er.sample_title),
                        "lesion_code": str(er.lesion_code),
                        "reason": str(er.explicit_reason),
                    }
                    for er in d_exc.itertuples()
                ],
                "total_baseline_samples": int(len(d_sub)),
            }

        scenario_details[s_name] = {
            "description": desc,
            "epistemic_status": (
                "Exploratory sensitivity set only; not an externally validated exclusion "
                "threshold or confirmatory population."
            ),
            "eligible_donor_count": len(PAIRED_PMS_DONORS) - len(ineligible_donors),
            "ineligible_donors": ineligible_donors,
            "donors_with_single_sample_in_either_state": single_state_donors,
            "total_nawm_retained": int(sum(nawm_counts)),
            "total_focal_retained": int(sum(focal_counts)),
            "total_samples_retained": int(len(retained)),
            "min_nawm_per_donor": int(min(nawm_counts)),
            "max_nawm_per_donor": int(max(nawm_counts)),
            "min_focal_per_donor": int(min(focal_counts)),
            "max_focal_per_donor": int(max(focal_counts)),
            "retained_gsms": retained["gsm_accession"].tolist(),
            "excluded_count": int(len(excluded)),
            "donors": donor_map,
        }

    return membership_df, {
        "paired_pms_donors": list(PAIRED_PMS_DONORS),
        "total_baseline_paired_samples": int(len(paired)),
        "scenarios": scenario_details,
    }


def build_author_concordance_design(
    decision_df: pd.DataFrame,
    sensitivity_membership_df: pd.DataFrame,
    gene_cw_df: pd.DataFrame,
    feature_class_map: dict[str, str],
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Define matched technical concordance design between NCBI Strategy C and Author matrix."""
    excl_classes = {
        "nuclear_rrna_45s_28s_18s",
        "nuclear_rrna_5_8s",
        "nuclear_rrna_5s",
        "mitochondrial_rrna",
        "other_annotated_rrna",
        "discontinued_or_secondary_rdna_overlap",
        "discontinued_or_secondary_other",
    }
    cw = gene_cw_df.copy()
    cw["ncbi_gene_id"] = cw["ncbi_gene_id"].astype(str)
    cw["ncbi_feature_class"] = cw["ncbi_gene_id"].map(feature_class_map).fillna("unknown")
    cw["in_strategy_c"] = ~cw["ncbi_feature_class"].isin(excl_classes)
    cw_shared_strat_c = cw[cw["in_strategy_c"]].copy()

    # Join Set_5a and Set_5b membership onto decision_df
    s_lookup = sensitivity_membership_df.set_index("gsm_accession")
    sample_rows: list[dict[str, Any]] = []
    for r in decision_df.itertuples():
        gsm = str(r.gsm_accession)
        map_conf = str(r.mapping_confidence)
        in_ncbi = pd.notna(r.ncbi_active_non_rrna_counts)
        is_strong = map_conf == "strongly_supported"
        in_s5a = (
            bool(s_lookup.loc[gsm, "Set_5a_combined_conservative_rrna90"])
            if gsm in s_lookup.index
            else False
        )
        in_s5b = (
            bool(s_lookup.loc[gsm, "Set_5b_combined_conservative_rrna50"])
            if gsm in s_lookup.index
            else False
        )
        # Full-cohort non-excluded concordance arm (all 98 samples passing primary governance)
        clean_cohort = str(r.proposed_governance_treatment) in {
            "retain_candidate",
            "retain_with_qc_flag",
        }
        if not in_ncbi:
            concordance_role = "excluded_omitted_from_ncbi_G58_21_prohibited_rescue"
        elif not is_strong:
            concordance_role = "excluded_ambiguous_triplet_crosswalk"
        elif in_s5b:
            concordance_role = "concordance_paired_S5a_and_S5b_and_cohort"
        elif in_s5a:
            concordance_role = "concordance_paired_S5a_and_cohort"
        elif clean_cohort:
            concordance_role = "concordance_unpaired_or_control_clean_cohort"
        else:
            concordance_role = "concordance_94_all_strongly_supported_tech_only"

        sample_rows.append(
            {
                "sample_index": int(r.sample_index),
                "gsm_accession": gsm,
                "author_column": str(r.author_column),
                "sample_title": str(r.sample_title),
                "geo_donor_id": str(r.geo_donor_id),
                "lesion_code": str(r.lesion_code),
                "mapping_confidence": map_conf,
                "in_ncbi": in_ncbi,
                "in_tech_concordance_all_94": bool(in_ncbi and is_strong),
                "in_clean_cohort_concordance": bool(in_ncbi and is_strong and clean_cohort),
                "in_paired_Set_5a_concordance": bool(in_ncbi and is_strong and in_s5a),
                "in_paired_Set_5b_concordance": bool(in_ncbi and is_strong and in_s5b),
                "concordance_role": concordance_role,
            }
        )

    map_df = pd.DataFrame(sample_rows)

    design = {
        "epistemic_framing": (
            "Technical quantification concordance ONLY (identical underlying GEO/SRA reads "
            "processed by HISAT2+featureCounts/RefSeq vs STAR+HTSeq/GENCODE). NOT independent "
            "biological validation."
        ),
        "sample_selection_rules": {
            "mapping_confidence_requirement": "strictly strongly_supported only",
            "g58_21_GSM4114316_handling": (
                "Explicitly excluded (unresolved crosswalk, absent from NCBI, 25,138 author "
                "counts). Prohibited from rescuing or substituting missing NCBI observations."
            ),
            "ambiguous_triplet_handling": (
                "G58-73 (MS10_Sample_73), G58-76 (MS1_Sample_76), and G58-78 (MS2_Sample_78) "
                "excluded due to ambiguous Author crosswalk (z-score margin 0.012-0.014) and "
                "near-duplicate expression profile."
            ),
        },
        "shared_sample_sets": {
            "all_strongly_supported_94": {
                "n_samples": int(map_df["in_tech_concordance_all_94"].sum()),
                "purpose": (
                    "Full-cohort technical library-size, complexity, and sample log2-CPM checks"
                ),
            },
            "clean_cohort_non_excluded": {
                "n_samples": int(map_df["in_clean_cohort_concordance"].sum()),
                "purpose": "Clean post-QC cohort concordance across MS and Control samples",
            },
            "paired_Set_5a_concordance": {
                "n_samples": int(map_df["in_paired_Set_5a_concordance"].sum()),
                "all_Set_5a_strongly_supported": bool(
                    int(map_df["in_paired_Set_5a_concordance"].sum())
                    == int(sensitivity_membership_df["Set_5a_combined_conservative_rrna90"].sum())
                ),
                "purpose": "Paired lesion-vs-NAWM pipeline concordance (primary sensitivity)",
            },
            "paired_Set_5b_concordance": {
                "n_samples": int(map_df["in_paired_Set_5b_concordance"].sum()),
                "all_Set_5b_strongly_supported": bool(
                    int(map_df["in_paired_Set_5b_concordance"].sum())
                    == int(sensitivity_membership_df["Set_5b_combined_conservative_rrna50"].sum())
                ),
                "purpose": "Strict <=50% rRNA paired pipeline-robustness concordance",
            },
        },
        "shared_gene_universe": {
            "bio008_1to1_genes": int(len(cw)),
            "excluded_from_1to1_by_strategy_c": int(len(cw) - len(cw_shared_strat_c)),
            "excluded_classes": {
                str(k): int(v)
                for k, v in cw.loc[~cw["in_strategy_c"], "ncbi_feature_class"]
                .value_counts()
                .items()
            },
            "matched_strategy_c_1to1_genes": int(len(cw_shared_strat_c)),
            "par_y_handling": "All 45 *_PAR_Y genes excluded rather than merged.",
        },
        "independent_consistent_preprocessing": {
            "feature_filtering": (
                "Apply edgeR::filterByExpr independently within each matrix (on Strategy C 37,727 "
                "for NCBI and 58,241 raw Ensembl for Author), and in a secondary matched run on "
                f"the exact {len(cw_shared_strat_c):,}-gene 1:1 universe."
            ),
            "normalization": (
                "Apply edgeR calcNormFactors(method='TMM') independently per matrix; compare "
                "rank agreement of TMM factors, sample-level log-CPM profiles, and downstream "
                "signed contrast statistics (BIO-009/BIO-010)."
            ),
            "what_each_comparison_tests": {
                "sample_logcpm_and_tmm_agreement": (
                    "Technical quantification concordance (aligner/annotation/counter sensitivity)"
                ),
                "paired_Set_5a_pathway_and_de_overlap": (
                    "Sensitivity of exploratory biological rankings to pipeline choice "
                    "(NOT independent cohort replication)"
                ),
            },
        },
    }
    return map_df, design


def _labeled_param(value: Any, label: EvidenceLabel, rationale: str) -> dict[str, Any]:
    """Attach a mandatory epistemic evidence tier to every policy parameter or cutoff."""
    return {"value": value, "evidence_label": label, "rationale": rationale}


def build_proposed_yaml_policy(
    non_active_summary: dict[str, Any],
    sens_summary: dict[str, Any],
    paired_sets: dict[str, Any],
    concordance_design: dict[str, Any],
    decision_df: pd.DataFrame,
) -> tuple[dict[str, Any], str]:
    """Construct an INACTIVE versioned YAML preprocessing policy proposal awaiting owner review."""
    s5a = paired_sets["scenarios"]["Set_5a_combined_conservative_rrna90"]
    s5b = paired_sets["scenarios"]["Set_5b_combined_conservative_rrna50"]
    s3 = paired_sets["scenarios"]["Set_3_identity_uncertainty_sensitivity"]
    s4 = paired_sets["scenarios"]["Set_4_near_duplicate_sensitivity"]

    unresolved = decision_df[
        decision_df["proposed_governance_treatment"].isin(
            [
                "exclude_from_primary_pending_owner_approval",
                "identity_unresolved",
                "possible_duplicate_pending_review",
            ]
        )
    ]

    policy: dict[str, Any] = {
        "policy_version": "0.1.0-proposal",
        "dataset_accession": "GSE138614",
        "status": "proposed_inactive_pending_owner_approval",
        "activated": False,
        "consumable_by_pipeline": False,
        "source_matrix_and_annotation": {
            "primary_count_matrix": _labeled_param(
                "data/raw/geo/GSE138614/original/GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz",
                "Literature-supported",
                "Official NCBI GRCh38.p13 RefSeq pipeline with direct GSM column accessions.",
            ),
            "primary_annotation": _labeled_param(
                "data/raw/geo/GSE138614/original/Human.GRCh38.p13.annot.tsv.gz",
                "Literature-supported",
                "NCBI Homo sapiens Annotation Release 109.20190905 (exact 39,376-row match).",
            ),
            "secondary_concordance_matrix": _labeled_param(
                "data/raw/geo/GSE138614/original/GSE138614_countMatrix.txt.gz",
                "Project-selected sensitivity threshold",
                "Author STAR+HTSeq GENCODE matrix used only for strongly_supported concordance.",
            ),
        },
        "feature_filtering": {
            "primary_universe_strategy": _labeled_param(
                "Strategy_C_active_non_rrna_37727",
                "Dataset-derived descriptive flag",
                (
                    "Retain Status=='active' and GeneType!='rRNA' (37,727 features); reduces TMM "
                    "max/min from 549.93x to 1.70x."
                ),
            ),
            "low_expression_filter": _labeled_param(
                "edgeR::filterByExpr(group=lesion_vs_NAWM, design_aware=True) after Strategy C",
                "Literature-supported",
                "Standard edgeR design-aware expression filtering applied per analysis arm.",
            ),
        },
        "rrna_treatment": {
            "exclude_annotated_rrna": _labeled_param(
                True,
                "Dataset-derived descriptive flag",
                (
                    "All 39 GeneType=='rRNA' features (nuclear 45S/28S/18S/5.8S/5S + MT "
                    "RNR1/RNR2) account for 28.88% of raw counts."
                ),
            ),
            "extreme_rrna_primary_exclusion_pct": _labeled_param(
                90.0,
                "Dataset-derived descriptive flag",
                (
                    "Project-specific empirical cutoff flagging 10 catastrophic Ribo-Zero failures "
                    "(<3M active non-rRNA); NOT a universal standard."
                ),
            ),
            "elevated_rrna_sensitivity_exclusion_pct": _labeled_param(
                50.0,
                "Project-selected sensitivity threshold",
                (
                    "Mandatory sensitivity cutoff excluding 6 additional samples (50.5%-76.0% "
                    "rRNA) in Set_5b; NOT a universal standard."
                ),
            ),
        },
        "non_active_feature_treatment": {
            "exclude_status_not_active": _labeled_param(
                True,
                "Dataset-derived descriptive flag",
                (
                    f"Excludes all {non_active_summary['total_non_active_features']:,} "
                    "Status!='active' rows (1,317 discontinued + 293 secondary); 0% have "
                    "GeneType/EnsemblGeneID/GO; removes LOC107987206 and LOC112268284."
                ),
            ),
            "merge_or_sum_secondary_features": _labeled_param(
                False,
                "Literature-supported",
                (
                    "Never sum secondary/replaced counts onto active features (prohibited to "
                    "avoid artificial count inflation)."
                ),
            ),
        },
        "minimum_library_quality_flags": {
            "insufficient_data_floor_counts": _labeled_param(
                100_000,
                "Unvalidated heuristic",
                (
                    "Minimum active non-rRNA counts below which even descriptive QC markers are "
                    "classified insufficient_data."
                ),
            ),
            "primary_minimum_active_non_rrna_counts": _labeled_param(
                3_000_000,
                "Project-selected sensitivity threshold",
                (
                    "Empirically coincides with the >90% rRNA cutoff (all 10 failures have "
                    "<=2.93M active non-rRNA counts)."
                ),
            ),
            "strict_sensitivity_active_non_rrna_counts": _labeled_param(
                5_000_000,
                "Project-selected sensitivity threshold",
                (
                    "Co-triggered in Set_2b/Set_5b sensitivity (adds MS4_Sample_52 at 3.03M, "
                    "already excluded for mixed sex markers)."
                ),
            ),
            "require_ncbi_matrix_presence": _labeled_param(
                True,
                "Dataset-derived descriptive flag",
                "Excludes GSM4114316 (MS4_Sample_21, omitted in NCBI, 25k author counts).",
            ),
        },
        "sample_identity_confidence": {
            "paired_arm_required_mapping": _labeled_param(
                "strongly_supported_or_confirmed_ncbi_gsm",
                "Literature-supported",
                (
                    "Paired PMS exploratory arms require unambiguous NCBI GSMs and "
                    "strongly_supported Author crosswalks."
                ),
            ),
            "c2_c3_order_inferred_bank_id_policy": _labeled_param(
                "retain_with_qc_flag_outside_paired_arm",
                "Unvalidated heuristic",
                (
                    "C2/C3 are control-only; retain with explicit covariate-uncertainty flag in "
                    "secondary control arms (no donor-specific metadata trust)."
                ),
            ),
        },
        "duplicate_handling": {
            "near_duplicate_triplet_policy": _labeled_param(
                "exclude_from_primary_conservatively_pending_snp",
                "Dataset-derived descriptive flag",
                (
                    "All 3 members (MS10_Sample_73, MS1_Sample_76, MS2_Sample_78; within-NCBI "
                    "z_r=0.976-0.981) excluded pending SNP verification."
                ),
            ),
            "ms1_sample_76_status": _labeled_param(
                "possible_duplicate_pending_review",
                "Dataset-derived descriptive flag",
                (
                    "Sex-consistent & deep, but cannot be authenticated as source copy without "
                    "genotyping reads; excluded in Set_4/Set_5a/Set_5b."
                ),
            ),
        },
        "sex_marker_qc_handling": {
            "diagnostic_panel": _labeled_param(
                {
                    "x_inactivation": ["XIST", "TSIX"],
                    "specific_non_par_y": list(SPECIFIC_Y_MARKERS),
                    "supporting_x_homolog_y": list(SUPPORTING_Y_MARKERS),
                },
                "Literature-supported",
                (
                    "Separates specific non-PAR chrY genes from X-gametolog cross-mapping "
                    "NLGN4Y/PCDH11Y."
                ),
            ),
            "threshold_parameters": _labeled_param(
                {
                    "male_xist_max_log2cpm": 4.5,
                    "male_y6_mean_min_log2cpm": 3.5,
                    "male_y6_det_min": 5,
                    "female_xist_min_log2cpm": 8.0,
                    "female_y6_mean_max_log2cpm": 1.2,
                    "female_y6_det_max": 1,
                    "min_lib_for_discordant_call": 500_000,
                },
                "Dataset-derived descriptive flag",
                sens_summary["threshold_provenance_note"],
            ),
            "action_on_discordant_or_inconclusive": _labeled_param(
                "exclude_without_donor_or_sex_reassignment",
                "Literature-supported",
                (
                    "Never reassign published sex, donor IDs, or GSM accessions without "
                    "external SNP/genotype proof."
                ),
            ),
        },
        "primary_exploratory_sample_set": {
            "set_id": "Set_5a_combined_conservative_rrna90",
            "eligible_paired_donors": s5a["eligible_donor_count"],
            "total_samples": s5a["total_samples_retained"],
            "nawm_samples": s5a["total_nawm_retained"],
            "focal_samples": s5a["total_focal_retained"],
            "evidence_label": "Project-selected sensitivity threshold",
            "donor_retention_gsms": {
                d: {"NAWM": v["nawm_gsms"], "Focal": v["focal_gsms"]}
                for d, v in s5a["donors"].items()
            },
        },
        "sensitivity_sample_sets": {
            "Set_1_all_paired_flags_retained": {
                "total_samples": paired_sets["scenarios"]["Set_1_all_paired_flags_retained"][
                    "total_samples_retained"
                ],
                "evidence_label": "Project-selected sensitivity threshold",
            },
            "Set_2a_strict_tech_rrna90_or_lt3m": {
                "total_samples": paired_sets["scenarios"]["Set_2a_strict_tech_rrna90_or_lt3m"][
                    "total_samples_retained"
                ],
                "evidence_label": "Dataset-derived descriptive flag",
            },
            "Set_2b_strict_tech_rrna50_or_lt5m": {
                "total_samples": paired_sets["scenarios"]["Set_2b_strict_tech_rrna50_or_lt5m"][
                    "total_samples_retained"
                ],
                "evidence_label": "Project-selected sensitivity threshold",
            },
            "Set_3_identity_uncertainty_sensitivity": {
                "total_samples": s3["total_samples_retained"],
                "evidence_label": "Dataset-derived descriptive flag",
            },
            "Set_4_near_duplicate_sensitivity": {
                "total_samples": s4["total_samples_retained"],
                "evidence_label": "Dataset-derived descriptive flag",
            },
            "Set_5b_combined_conservative_rrna50": {
                "total_samples": s5b["total_samples_retained"],
                "nawm_samples": s5b["total_nawm_retained"],
                "focal_samples": s5b["total_focal_retained"],
                "evidence_label": "Project-selected sensitivity threshold",
                "donor_retention_gsms": {
                    d: {"NAWM": v["nawm_gsms"], "Focal": v["focal_gsms"]}
                    for d, v in s5b["donors"].items()
                },
            },
        },
        "author_matrix_concordance_set": {
            "matched_gene_universe_size": concordance_design["shared_gene_universe"][
                "matched_strategy_c_1to1_genes"
            ],
            "sample_sets": concordance_design["shared_sample_sets"],
            "forbidden_claims": [
                "Do not claim Author-vs-NCBI concordance is independent biological validation.",
                "Do not rescue G58-21 / GSM4114316 from the Author matrix into NCBI analyses.",
            ],
            "evidence_label": "Literature-supported",
        },
        "unresolved_samples": [
            {
                "gsm_accession": str(r.gsm_accession),
                "sample_title": str(r.sample_title),
                "geo_donor_id": str(r.geo_donor_id),
                "lesion_code": str(r.lesion_code),
                "treatment": str(r.proposed_governance_treatment),
                "reason": str(r.explicit_reason),
            }
            for r in unresolved.itertuples()
        ],
        "rationale_and_limitations": [
            (
                "This YAML is a governance proposal ONLY and must remain inactive until "
                "owner sign-off."
            ),
            (
                "Primary exploratory cohort has n=7 progressive MS donors (underpowered for "
                "confirmatory use)."
            ),
            (
                "Donors MS4 (1 NAWM) and MS9 (1 NAWM) lack NAWM redundancy in Set_5a; "
                "MS1 has 1 focal in Set_5b."
            ),
            (
                "Published donor/sex/lesion metadata remain untouched; no identity "
                "reassignments permitted."
            ),
        ],
    }

    yaml_text = yaml.safe_dump(policy, sort_keys=False, allow_unicode=False, width=100)
    return policy, yaml_text
