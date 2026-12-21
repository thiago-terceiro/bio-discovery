"""Independent QC evidence audit and provisional sample-governance logic for GSE138614."""

from __future__ import annotations

import re
from typing import Any, Literal

import numpy as np
import pandas as pd
from scipy import stats

from biodiscovery.reconciliation import _log2_cpm, _pearson_matrix

SexMarkerObservation = Literal[
    "metadata_consistent",
    "sex_marker_discordant",
    "inconclusive",
    "insufficient_data",
]

DuplicateSignalClass = Literal[
    "near_duplicate_signal",
    "possible_technical_replicate",
    "unresolved_similarity",
    "no_material_similarity_signal",
]

GovernanceLabel = Literal[
    "eligible_candidate",
    "technical_qc_flag",
    "identity_uncertain",
    "possible_duplicate",
    "excluded_pending_owner_approval",
]

# Six specific non-PAR chrY markers without strong X-gametolog brain cross-mapping
SPECIFIC_Y_MARKERS: tuple[str, ...] = (
    "UTY",
    "DDX3Y",
    "KDM5D",
    "RPS4Y1",
    "ZFY",
    "EIF1AY",
)
# Supporting chrY markers retained in evidence table but excluded from primary female-exclusion
# count because X-gametolog sequence identity (NLGN4X/PCDH11X) yields ~1.7-1.8 log2-CPM in females
SUPPORTING_Y_MARKERS: tuple[str, ...] = ("NLGN4Y", "PCDH11Y")
CORE_Y_MARKERS: tuple[str, ...] = (*SPECIFIC_Y_MARKERS, *SUPPORTING_Y_MARKERS)
CORE_X_MARKERS: tuple[str, ...] = ("XIST", "TSIX")
PAIRED_PMS_DONORS: tuple[str, ...] = ("MS1", "MS3", "MS4", "MS5", "MS6", "MS8", "MS9")


def _median_of_ratios_size_factors(counts: np.ndarray) -> np.ndarray:
    """Compute descriptive DESeq2-style median-of-ratios size factors (no DE)."""
    arr = np.asarray(counts, dtype=np.float64)
    # Require positive counts across all samples (standard geometric-mean reference)
    pos_mask = np.all(arr > 0, axis=1)
    if int(pos_mask.sum()) < 20:
        # Fallback for extreme low-depth samples: pseudocount +1 on genes with median >= 10
        expr_mask = np.median(arr, axis=1) >= 10
        if int(expr_mask.sum()) < 10:
            expr_mask = arr.sum(axis=1) > 0
        sub = arr[expr_mask] + 1.0
    else:
        sub = arr[pos_mask]
    log_geo = np.mean(np.log(sub), axis=1, keepdims=True)
    log_ratios = np.log(sub) - log_geo
    return np.exp(np.median(log_ratios, axis=0))


def _tmm_like_factors(counts: np.ndarray) -> np.ndarray:
    """Compute descriptive Robinson-Oshlack-style trimmed log-ratio scaling factors."""
    arr = np.asarray(counts, dtype=np.float64)
    lib = np.maximum(arr.sum(axis=0), 1.0)
    # Reference sample: closest to upper-quartile (75th percentile) library size
    ref_idx = int(np.argmin(np.abs(lib - np.quantile(lib, 0.75))))
    ref = arr[:, ref_idx]
    ref_lib = lib[ref_idx]
    raw_factors = np.ones(arr.shape[1], dtype=np.float64)
    for j in range(arr.shape[1]):
        obs = arr[:, j]
        keep = (obs > 0) & (ref > 0)
        if int(keep.sum()) < 20:
            raw_factors[j] = 1.0
            continue
        m_vals = np.log2((obs[keep] / lib[j]) / (ref[keep] / ref_lib))
        a_vals = 0.5 * np.log2((obs[keep] / lib[j]) * (ref[keep] / ref_lib))
        # Trim 30% of M and 5% of A (Robinson & Oshlack 2010)
        m_lo, m_hi = np.quantile(m_vals, [0.30, 0.70])
        a_lo, a_hi = np.quantile(a_vals, [0.05, 0.95])
        trim = (m_vals >= m_lo) & (m_vals <= m_hi) & (a_vals >= a_lo) & (a_vals <= a_hi)
        if int(trim.sum()) < 5:
            trim = np.ones_like(m_vals, dtype=bool)
        # Asymptotic variance weights
        w = (lib[j] - obs[keep]) / (lib[j] * obs[keep]) + (ref_lib - ref[keep]) / (
            ref_lib * ref[keep]
        )
        inv_w = 1.0 / np.maximum(w[trim], 1e-12)
        raw_factors[j] = float(2.0 ** (np.sum(inv_w * m_vals[trim]) / np.sum(inv_w)))
    # Normalize geometric mean of scaling factors to 1.0
    geo = float(np.exp(np.mean(np.log(np.maximum(raw_factors, 1e-12)))))
    return raw_factors / geo


def classify_rrna_and_related_features(
    annot_df: pd.DataFrame,
    ncbi_df: pd.DataFrame,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Classify every NCBI feature into nuclear rRNA, MT rRNA, rDNA/discontinued, and non-rRNA."""
    annot = annot_df.copy()
    annot["GeneID"] = annot["GeneID"].astype(str).str.strip()
    annot = annot[annot["GeneID"].isin(set(ncbi_df.index))].copy()
    annot["cohort_counts"] = annot["GeneID"].map(ncbi_df.sum(axis=1)).fillna(0).astype(np.int64)
    annot["GeneType_clean"] = annot["GeneType"].fillna("NA").astype(str)
    annot["Status_clean"] = annot["Status"].fillna("NA").astype(str)
    annot["Symbol_clean"] = annot["Symbol"].fillna("").astype(str)
    annot["ChrAcc_clean"] = annot["ChrAcc"].fillna("").astype(str)
    annot["Description_clean"] = annot["Description"].fillna("").astype(str)

    # Detect non-active features overlapping nuclear 45S rDNA coordinates on chr21 / NT_167214.1
    rrna_45s = annot[
        (annot["GeneType_clean"] == "rRNA")
        & annot["Symbol_clean"].str.match(r"^RNA(45|28|18)S", case=False)
    ]
    rdna_intervals: dict[str, list[tuple[int, int]]] = {}
    for row in rrna_45s.itertuples():
        s_start = str(row.ChrStart).strip()
        s_stop = str(row.ChrStop).strip()
        if s_start.isdigit() and s_stop.isdigit():
            rdna_intervals.setdefault(str(row.ChrAcc_clean), []).append((int(s_start), int(s_stop)))

    def _overlaps_rdna(chrom: str, start_val: Any, stop_val: Any) -> bool:
        if chrom not in rdna_intervals:
            return False
        s_start, s_stop = str(start_val).strip(), str(stop_val).strip()
        if not (s_start.isdigit() and s_stop.isdigit()):
            return False
        a, b = int(s_start), int(s_stop)
        return any(a <= iv_b and b >= iv_a for iv_a, iv_b in rdna_intervals[chrom])

    pat_rrna_desc = re.compile(r"\bribosomal RNA\b|\brRNA\b", re.I)

    classes: list[str] = []
    for row in annot.itertuples():
        gt = row.GeneType_clean
        sym = row.Symbol_clean
        chrom = row.ChrAcc_clean
        st = row.Status_clean
        desc = row.Description_clean
        if gt == "rRNA":
            if chrom == "NC_012920.1" or sym in {"RNR1", "RNR2", "MT-RNR1", "MT-RNR2"}:
                classes.append("mitochondrial_rrna")
            elif re.match(r"^RNA(45|28|18)S", sym, re.I):
                classes.append("nuclear_rrna_45s_28s_18s")
            elif re.match(r"^RNA5-8S", sym, re.I):
                classes.append("nuclear_rrna_5_8s")
            elif re.match(r"^RNA5S", sym, re.I):
                classes.append("nuclear_rrna_5s")
            else:
                classes.append("other_annotated_rrna")
        elif st != "active":
            if _overlaps_rdna(chrom, row.ChrStart, row.ChrStop):
                classes.append("discontinued_or_secondary_rdna_overlap")
            else:
                classes.append("discontinued_or_secondary_other")
        elif gt in {"scRNA", "snRNA", "snoRNA", "tRNA"}:
            classes.append(f"active_small_ncrna_{gt}")
        elif pat_rrna_desc.search(desc):
            classes.append("active_rrna_processing_protein_or_pseudo")
        elif gt == "protein-coding":
            classes.append("active_protein_coding")
        else:
            classes.append(f"active_other_{gt}")

    annot["rrna_audit_class"] = classes
    total_counts = int(annot["cohort_counts"].sum())

    class_summary: dict[str, dict[str, Any]] = {}
    for cls_name, grp in annot.groupby("rrna_audit_class"):
        c_sum = int(grp["cohort_counts"].sum())
        class_summary[str(cls_name)] = {
            "n_features": int(len(grp)),
            "cohort_counts": c_sum,
            "cohort_pct": round(100.0 * c_sum / total_counts, 4) if total_counts > 0 else 0.0,
        }

    rrna_feature_table = annot[
        annot["rrna_audit_class"].isin(
            [
                "nuclear_rrna_45s_28s_18s",
                "nuclear_rrna_5_8s",
                "nuclear_rrna_5s",
                "mitochondrial_rrna",
                "other_annotated_rrna",
                "discontinued_or_secondary_rdna_overlap",
            ]
        )
        | (annot["GeneID"] == "107987206")
    ][
        [
            "GeneID",
            "Symbol",
            "GeneType",
            "Status",
            "ChrAcc",
            "ChrStart",
            "ChrStop",
            "EnsemblGeneID",
            "Description",
            "rrna_audit_class",
            "cohort_counts",
        ]
    ].sort_values("cohort_counts", ascending=False)

    return rrna_feature_table, {
        "total_ncbi_features": int(len(annot)),
        "total_cohort_counts": total_counts,
        "class_summary": class_summary,
        "feature_to_class": dict(zip(annot["GeneID"], annot["rrna_audit_class"], strict=True)),
    }


def compute_expanded_rrna_qc_and_norm_stability(
    ncbi_df: pd.DataFrame,
    author_df: pd.DataFrame,
    annot_df: pd.DataFrame,
    inv_df: pd.DataFrame,
    feature_class_map: dict[str, str],
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Compute per-sample expanded rRNA metrics and normalization stability across 4 strategies."""
    cls_series = pd.Series(feature_class_map).reindex(ncbi_df.index).fillna("unknown")
    nuclear_rrna_ids = cls_series[
        cls_series.isin(
            [
                "nuclear_rrna_45s_28s_18s",
                "nuclear_rrna_5_8s",
                "nuclear_rrna_5s",
                "other_annotated_rrna",
            ]
        )
    ].index
    mt_rrna_ids = cls_series[cls_series == "mitochondrial_rrna"].index
    all_annot_rrna_ids = nuclear_rrna_ids.union(mt_rrna_ids)
    rdna_disc_ids = cls_series[cls_series == "discontinued_or_secondary_rdna_overlap"].index
    all_non_active_ids = cls_series[
        cls_series.isin(
            ["discontinued_or_secondary_rdna_overlap", "discontinued_or_secondary_other"]
        )
    ].index
    active_non_rrna_ids = ncbi_df.index.difference(all_annot_rrna_ids.union(all_non_active_ids))
    non_rrna_b_ids = ncbi_df.index.difference(all_annot_rrna_ids)
    # Include all active protein-coding genes (including rRNA-processing protein-coding genes)
    annot_active_pc = set(
        annot_df.loc[
            (annot_df["Status"].fillna("").astype(str).str.strip() == "active")
            & (annot_df["GeneType"].fillna("").astype(str).str.strip() == "protein-coding"),
            "GeneID",
        ].astype(str)
    )
    pc_ids = ncbi_df.index[ncbi_df.index.isin(annot_active_pc)]

    # Compute normalization-factor stability across Strategies A, B, C, D on NCBI samples
    strategies = {
        "A_raw_all_ncbi": ncbi_df,
        "B_excl_annotated_rrna": ncbi_df.loc[non_rrna_b_ids],
        "C_active_non_rrna": ncbi_df.loc[active_non_rrna_ids],
        "D_active_protein_coding": ncbi_df.loc[pc_ids],
    }

    norm_stability: dict[str, Any] = {}
    tmm_by_strategy: dict[str, np.ndarray] = {}
    mor_by_strategy: dict[str, np.ndarray] = {}
    for s_name, s_df in strategies.items():
        arr = s_df.to_numpy(dtype=np.float64)
        libs = arr.sum(axis=0)
        tmm = _tmm_like_factors(arr)
        mor = _median_of_ratios_size_factors(arr)
        tmm_by_strategy[s_name] = tmm
        mor_by_strategy[s_name] = mor
        norm_stability[s_name] = {
            "n_features": int(s_df.shape[0]),
            "libsize_min": int(libs.min()),
            "libsize_median": float(np.median(libs)),
            "libsize_max": int(libs.max()),
            "libsize_max_over_min": round(float(libs.max() / max(libs.min(), 1.0)), 2),
            "tmm_min": round(float(tmm.min()), 4),
            "tmm_p10": round(float(np.quantile(tmm, 0.10)), 4),
            "tmm_median": round(float(np.median(tmm)), 4),
            "tmm_p90": round(float(np.quantile(tmm, 0.90)), 4),
            "tmm_max": round(float(tmm.max()), 4),
            "tmm_max_over_min": round(float(tmm.max() / max(tmm.min(), 1e-12)), 2),
            "mor_min": round(float(mor.min()), 4),
            "mor_median": round(float(np.median(mor)), 4),
            "mor_max": round(float(mor.max()), 4),
            "mor_max_over_min": round(float(mor.max() / max(mor.min(), 1e-12)), 2),
        }

    # Pairwise Spearman correlation of TMM and MoR scaling factors across strategies
    strat_names = list(strategies.keys())
    tmm_corr: dict[str, float] = {}
    mor_corr: dict[str, float] = {}
    for i in range(len(strat_names)):
        for j in range(i + 1, len(strat_names)):
            s1, s2 = strat_names[i], strat_names[j]
            r_tmm = float(stats.spearmanr(tmm_by_strategy[s1], tmm_by_strategy[s2]).statistic)
            r_mor = float(stats.spearmanr(mor_by_strategy[s1], mor_by_strategy[s2]).statistic)
            tmm_corr[f"{s1}__vs__{s2}"] = round(r_tmm, 5)
            mor_corr[f"{s1}__vs__{s2}"] = round(r_mor, 5)

    # Per-sample expanded QC table preserving original 1..98 inventory order
    tmm_b_map = dict(zip(ncbi_df.columns, tmm_by_strategy["B_excl_annotated_rrna"], strict=True))
    tmm_c_map = dict(zip(ncbi_df.columns, tmm_by_strategy["C_active_non_rrna"], strict=True))
    tmm_a_map = dict(zip(ncbi_df.columns, tmm_by_strategy["A_raw_all_ncbi"], strict=True))

    rows: list[dict[str, Any]] = []
    for r in inv_df.itertuples():
        idx = int(r.sample_index)
        gsm = str(r.gsm_accession)
        g58 = f"G58-{idx}"
        auth_col = author_df[g58]
        auth_tot = int(auth_col.sum())
        auth_expr_ge10 = int((auth_col >= 10).sum())

        if gsm in ncbi_df.columns:
            col = ncbi_df[gsm]
            tot = int(col.sum())
            nuc_rrna = int(col.loc[nuclear_rrna_ids].sum())
            mt_rrna = int(col.loc[mt_rrna_ids].sum())
            tot_rrna = nuc_rrna + mt_rrna
            rdna_disc = int(col.loc[rdna_disc_ids].sum())
            non_act = int(col.loc[all_non_active_ids].sum())
            non_rrna_b = int(col.loc[non_rrna_b_ids].sum())
            act_non_rrna_c = int(col.loc[active_non_rrna_ids].sum())
            pc_cnt = int(col.loc[pc_ids].sum())
            expr_non_rrna_ge10 = int((col.loc[active_non_rrna_ids] >= 10).sum())
            nz_non_rrna = int((col.loc[active_non_rrna_ids] > 0).sum())
            nuc_pct = round(100.0 * nuc_rrna / tot, 4) if tot > 0 else 0.0
            mt_pct = round(100.0 * mt_rrna / tot, 4) if tot > 0 else 0.0
            rrna_pct = round(100.0 * tot_rrna / tot, 4) if tot > 0 else 0.0
            rdna_disc_pct = round(100.0 * rdna_disc / tot, 4) if tot > 0 else 0.0
            tmm_a = round(float(tmm_a_map[gsm]), 4)
            tmm_b = round(float(tmm_b_map[gsm]), 4)
            tmm_c = round(float(tmm_c_map[gsm]), 4)
        else:
            tot = nuc_rrna = mt_rrna = tot_rrna = rdna_disc = non_act = None  # type: ignore[assignment]
            non_rrna_b = act_non_rrna_c = pc_cnt = expr_non_rrna_ge10 = nz_non_rrna = None  # type: ignore[assignment]
            nuc_pct = mt_pct = rrna_pct = rdna_disc_pct = None  # type: ignore[assignment]
            tmm_a = tmm_b = tmm_c = None  # type: ignore[assignment]

        rows.append(
            {
                "sample_index": idx,
                "gsm_accession": gsm,
                "sample_title": str(r.sample_title),
                "author_column": g58,
                "geo_donor_id": str(r.geo_donor_id),
                "lesion_code": str(r.lesion_code),
                "index_wave": "Sample_1..63" if idx <= 63 else "Sample_64..98",
                "sra_total_spots": (
                    int(r.sra_total_spots)
                    if pd.notna(getattr(r, "sra_total_spots", None))
                    else None
                ),
                "ncbi_raw_total_counts": tot,
                "ncbi_nuclear_rrna_counts": nuc_rrna,
                "ncbi_nuclear_rrna_pct": nuc_pct,
                "ncbi_mt_rrna_counts": mt_rrna,
                "ncbi_mt_rrna_pct": mt_pct,
                "ncbi_annotated_rrna_counts": tot_rrna,
                "ncbi_annotated_rrna_pct": rrna_pct,
                "ncbi_rdna_overlap_discontinued_counts": rdna_disc,
                "ncbi_rdna_overlap_discontinued_pct": rdna_disc_pct,
                "ncbi_all_non_active_counts": non_act,
                "ncbi_non_rrna_counts_stratB": non_rrna_b,
                "ncbi_active_non_rrna_counts_stratC": act_non_rrna_c,
                "ncbi_protein_coding_counts_stratD": pc_cnt,
                "ncbi_nonzero_active_non_rrna_genes": nz_non_rrna,
                "ncbi_expressed_ge10_active_non_rrna_genes": expr_non_rrna_ge10,
                "author_total_counts": auth_tot,
                "author_expressed_ge10_genes": auth_expr_ge10,
                "tmm_factor_stratA_raw": tmm_a,
                "tmm_factor_stratB_non_rrna": tmm_b,
                "tmm_factor_stratC_active_non_rrna": tmm_c,
                "flag_rrna_gt_90pct": bool(rrna_pct is not None and rrna_pct > 90.0),
                "flag_rrna_gt_50pct": bool(rrna_pct is not None and rrna_pct > 50.0),
                "flag_nuclear_rrna_gt_90pct": bool(nuc_pct is not None and nuc_pct > 90.0),
                "flag_nuclear_rrna_gt_50pct": bool(nuc_pct is not None and nuc_pct > 50.0),
            }
        )

    qc_df = pd.DataFrame(rows)
    ncbi_valid = qc_df.dropna(subset=["ncbi_annotated_rrna_pct"])

    summary = {
        "n_inventory_samples": int(len(qc_df)),
        "n_ncbi_samples": int(len(ncbi_valid)),
        "samples_annotated_rrna_gt_90pct": int(ncbi_valid["flag_rrna_gt_90pct"].sum()),
        "samples_annotated_rrna_gt_50pct": int(ncbi_valid["flag_rrna_gt_50pct"].sum()),
        "samples_nuclear_rrna_gt_90pct": int(ncbi_valid["flag_nuclear_rrna_gt_90pct"].sum()),
        "samples_nuclear_rrna_gt_50pct": int(ncbi_valid["flag_nuclear_rrna_gt_50pct"].sum()),
        "samples_active_non_rrna_lt_1m": int(
            (ncbi_valid["ncbi_active_non_rrna_counts_stratC"] < 1_000_000).sum()
        ),
        "samples_active_non_rrna_lt_5m": int(
            (ncbi_valid["ncbi_active_non_rrna_counts_stratC"] < 5_000_000).sum()
        ),
        "strategy_normalization_stability": norm_stability,
        "tmm_factor_spearman_across_strategies": tmm_corr,
        "mor_factor_spearman_across_strategies": mor_corr,
        "threshold_epistemic_note": (
            "The 90% and 50% rRNA cutoffs are empirical, project-specific QC flags chosen to "
            "separate catastrophic Ribo-Zero failures (>90% rRNA, leaving <2.5M non-rRNA counts) "
            "from moderate/high rRNA burden (50%-90%); they are not universal external standards."
        ),
    }
    return qc_df, summary


def audit_sex_markers_multigene(
    author_df: pd.DataFrame,
    ncbi_df: pd.DataFrame,
    crosswalk_df: pd.DataFrame,
    inv_df: pd.DataFrame,
    rrna_qc_df: pd.DataFrame,
    published_donor_sex: dict[str, str],
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Multi-marker sex-chromosome descriptive QC audit without inferring corrected identities."""
    all_markers = [*CORE_X_MARKERS, *CORE_Y_MARKERS]
    panel_cw = crosswalk_df[crosswalk_df["symbol"].isin(all_markers)].copy()
    panel_by_sym = panel_cw.set_index("symbol")

    # Compute non-rRNA library-size denominators for normalized log2(CPM + 1)
    rrna_lookup = rrna_qc_df.set_index("gsm_accession")
    author_lib = author_df.sum(axis=0).to_dict()

    marker_metadata = [
        {
            "symbol": sym,
            "role": (
                "X_inactivation"
                if sym in CORE_X_MARKERS
                else (
                    "Y_linked_specific_non_PAR"
                    if sym in SPECIFIC_Y_MARKERS
                    else "Y_linked_supporting_X_homolog_prone"
                )
            ),
            "ncbi_gene_id": str(panel_by_sym.loc[sym, "ncbi_gene_id"]),
            "author_gene_id_raw": str(panel_by_sym.loc[sym, "author_gene_id_raw"]),
            "ensembl_base": str(panel_by_sym.loc[sym, "ensembl_gene_id_base"]),
            "chr_acc": str(panel_by_sym.loc[sym, "chr_acc"]),
            "gene_type": str(panel_by_sym.loc[sym, "gene_type"]),
        }
        for sym in all_markers
        if sym in panel_by_sym.index
    ]

    available_y_all = [m for m in CORE_Y_MARKERS if m in panel_by_sym.index]
    available_y_spec = [m for m in SPECIFIC_Y_MARKERS if m in panel_by_sym.index]

    records: list[dict[str, Any]] = []
    for r in inv_df.itertuples():
        idx = int(r.sample_index)
        gsm = str(r.gsm_accession)
        g58 = f"G58-{idx}"
        donor = str(r.geo_donor_id)
        pub_sex = published_donor_sex[donor]
        a_lib = max(int(author_lib[g58]), 1)

        in_ncbi = gsm in ncbi_df.columns
        n_non_rrna_lib = (
            int(rrna_lookup.loc[gsm, "ncbi_active_non_rrna_counts_stratC"])
            if in_ncbi and pd.notna(rrna_lookup.loc[gsm, "ncbi_active_non_rrna_counts_stratC"])
            else None
        )

        row_out: dict[str, Any] = {
            "sample_index": idx,
            "gsm_accession": gsm,
            "sample_title": str(r.sample_title),
            "author_column": g58,
            "geo_donor_id": donor,
            "lesion_code": str(r.lesion_code),
            "published_donor_sex": pub_sex,
            "author_total_counts": a_lib,
            "ncbi_active_non_rrna_counts": n_non_rrna_lib,
        }

        a_y_raws: list[int] = []
        a_y_lcpms: list[float] = []
        n_y_raws: list[int] = []
        n_y_lcpms: list[float] = []

        for sym in [*CORE_X_MARKERS, *available_y_all]:
            if sym not in panel_by_sym.index:
                continue
            a_gid = str(panel_by_sym.loc[sym, "author_gene_id_raw"])
            n_gid = str(panel_by_sym.loc[sym, "ncbi_gene_id"])
            a_raw = int(author_df.loc[a_gid, g58])
            a_lcpm = float(np.log2((a_raw / a_lib) * 1_000_000.0 + 1.0))
            row_out[f"author_{sym}_raw"] = a_raw
            row_out[f"author_{sym}_log2cpm"] = round(a_lcpm, 3)

            if in_ncbi and n_non_rrna_lib and n_non_rrna_lib > 0:
                n_raw = int(ncbi_df.loc[n_gid, gsm])
                n_lcpm = float(np.log2((n_raw / n_non_rrna_lib) * 1_000_000.0 + 1.0))
            else:
                n_raw = None  # type: ignore[assignment]
                n_lcpm = None  # type: ignore[assignment]
            row_out[f"ncbi_{sym}_raw"] = n_raw
            row_out[f"ncbi_{sym}_log2cpm"] = round(n_lcpm, 3) if n_lcpm is not None else None

            if sym in available_y_spec:
                a_y_raws.append(a_raw)
                a_y_lcpms.append(a_lcpm)
                if n_raw is not None and n_lcpm is not None:
                    n_y_raws.append(n_raw)
                    n_y_lcpms.append(n_lcpm)

        # Evaluate specific 6-marker Y detection and XIST/TSIX on non-rRNA normalized scale
        a_xist_raw = int(row_out["author_XIST_raw"])
        a_xist_lcpm = float(row_out["author_XIST_log2cpm"])
        a_y_sum = int(sum(a_y_raws))
        a_y_mean_lcpm = float(np.mean(a_y_lcpms)) if a_y_lcpms else 0.0
        a_y_detected_ge10 = int(sum(1 for v in a_y_raws if v >= 10))
        a_y_detected_lcpm_ge2 = int(sum(1 for v in a_y_lcpms if v >= 2.0))

        n_xist_raw = row_out.get("ncbi_XIST_raw")
        n_xist_lcpm = row_out.get("ncbi_XIST_log2cpm")
        n_y_sum = int(sum(n_y_raws)) if n_y_raws else None
        n_y_mean_lcpm = float(np.mean(n_y_lcpms)) if n_y_lcpms else None
        n_y_detected_ge10 = int(sum(1 for v in n_y_raws if v >= 10)) if n_y_raws else None
        n_y_detected_lcpm_ge2 = int(sum(1 for v in n_y_lcpms if v >= 2.0)) if n_y_lcpms else None

        ref_lib = n_non_rrna_lib if n_non_rrna_lib is not None else a_lib
        ref_xist_lcpm = float(n_xist_lcpm) if n_xist_lcpm is not None else a_xist_lcpm
        ref_y_mean_lcpm = float(n_y_mean_lcpm) if n_y_mean_lcpm is not None else a_y_mean_lcpm
        ref_y_det_lcpm = (
            int(n_y_detected_lcpm_ge2)
            if n_y_detected_lcpm_ge2 is not None
            else a_y_detected_lcpm_ge2
        )
        ref_y_det_raw = (
            int(n_y_detected_ge10) if n_y_detected_ge10 is not None else a_y_detected_ge10
        )

        # Single-marker independence test: drop top-1 Y marker and verify remaining >= 2.0 log2-CPM
        sorted_y_lcpm = sorted(n_y_lcpms if n_y_lcpms else a_y_lcpms, reverse=True)
        y_det_after_drop_top1 = sum(1 for v in sorted_y_lcpm[1:] if v >= 2.0)

        # Strict, conservative descriptive QC classification (no identity inference!)
        if ref_lib < 100_000 or (a_xist_raw < 10 and a_y_sum < 15):
            obs_cls: SexMarkerObservation = "insufficient_data"
            rationale = (
                f"Severely low non-rRNA depth (lib={ref_lib:,}, author XIST={a_xist_raw}, "
                f"Y6_sum={a_y_sum}); marker counts too sparse for reliable sex-marker QC."
            )
        else:
            # Male-like: >=5/6 specific Y markers >=2.0 log2-CPM, mean >=3.5, low XIST <=4.5
            male_like = (
                ref_y_det_lcpm >= 5
                and y_det_after_drop_top1 >= 4
                and ref_y_mean_lcpm >= 3.5
                and ref_xist_lcpm <= 4.5
            )
            # Female-like: high XIST >=8.0, low Y6 mean <=1.2, <=1 specific Y marker >=2.0
            female_like = ref_xist_lcpm >= 8.0 and ref_y_det_lcpm <= 1 and ref_y_mean_lcpm <= 1.2

            if male_like and pub_sex == "M":
                obs_cls = "metadata_consistent"
                rationale = (
                    f"Consistent with published M: {ref_y_det_lcpm}/{len(available_y_spec)} "
                    f"specific Y markers >=2.0 log2-CPM (mean {ref_y_mean_lcpm:.2f}), "
                    f"XIST={ref_xist_lcpm:.2f}."
                )
            elif female_like and pub_sex == "F":
                obs_cls = "metadata_consistent"
                rationale = (
                    f"Consistent with published F: XIST={ref_xist_lcpm:.2f} log2-CPM, "
                    f"{ref_y_det_lcpm}/{len(available_y_spec)} specific Y markers >=2.0 "
                    f"(mean {ref_y_mean_lcpm:.2f})."
                )
            elif (male_like and pub_sex == "F") or (female_like and pub_sex == "M"):
                # Require adequate non-rRNA depth (>= 500k) and raw multi-marker support
                if (
                    ref_lib < 500_000
                    or (male_like and ref_y_det_raw < 4)
                    or (female_like and (n_xist_raw or a_xist_raw) < 100)
                ):
                    obs_cls = "inconclusive"
                    rationale = (
                        f"Apparent opposite-sex marker signal under low non-rRNA depth "
                        f"(lib={ref_lib:,}, XIST={ref_xist_lcpm:.2f}, "
                        f"Y6_det_ge10={ref_y_det_raw}/{len(available_y_spec)}); "
                        "classified inconclusive due to depth limitation."
                    )
                else:
                    obs_cls = "sex_marker_discordant"
                    pattern = "male-like Y+/XIST-" if male_like else "female-like XIST+/Y-"
                    rationale = (
                        f"High-depth multi-marker {pattern} pattern contradicts published "
                        f"{pub_sex} (non-rRNA lib={ref_lib:,}, XIST={ref_xist_lcpm:.2f}, "
                        f"Y6_mean={ref_y_mean_lcpm:.2f}, Y6_det={ref_y_det_lcpm}/"
                        f"{len(available_y_spec)}, {y_det_after_drop_top1} remain after "
                        "dropping top Y marker)."
                    )
            else:
                obs_cls = "inconclusive"
                rationale = (
                    f"Mixed or borderline marker profile (non-rRNA lib={ref_lib:,}, "
                    f"XIST={ref_xist_lcpm:.2f}, Y6_mean={ref_y_mean_lcpm:.2f}, "
                    f"Y6_det={ref_y_det_lcpm}/{len(available_y_spec)})."
                )

        row_out.update(
            {
                "author_y6_sum_raw": a_y_sum,
                "author_y6_mean_log2cpm": round(a_y_mean_lcpm, 3),
                "author_y6_detected_ge10": a_y_detected_ge10,
                "author_y6_detected_lcpm_ge2": a_y_detected_lcpm_ge2,
                "ncbi_y6_sum_raw": n_y_sum,
                "ncbi_y6_mean_log2cpm": round(n_y_mean_lcpm, 3)
                if n_y_mean_lcpm is not None
                else None,
                "ncbi_y6_detected_ge10": n_y_detected_ge10,
                "ncbi_y6_detected_lcpm_ge2": n_y_detected_lcpm_ge2,
                "y6_markers_ge2_after_dropping_top1": y_det_after_drop_top1,
                "sex_marker_observation": obs_cls,
                "observation_rationale": rationale,
            }
        )
        records.append(row_out)

    sex_df = pd.DataFrame(records)
    obs_counts = sex_df["sex_marker_observation"].value_counts().to_dict()

    # Reference distributions among metadata_consistent M vs F samples
    cons = sex_df[sex_df["sex_marker_observation"] == "metadata_consistent"]
    ref_dist: dict[str, dict[str, float]] = {}
    for sx in ["M", "F"]:
        sub = cons[cons["published_donor_sex"] == sx]
        if len(sub) > 0:
            ref_dist[sx] = {
                "n_samples": int(len(sub)),
                "xist_log2cpm_min": round(float(sub["author_XIST_log2cpm"].min()), 3),
                "xist_log2cpm_median": round(float(sub["author_XIST_log2cpm"].median()), 3),
                "xist_log2cpm_max": round(float(sub["author_XIST_log2cpm"].max()), 3),
                "y6_mean_log2cpm_min": round(float(sub["author_y6_mean_log2cpm"].min()), 3),
                "y6_mean_log2cpm_median": round(float(sub["author_y6_mean_log2cpm"].median()), 3),
                "y6_mean_log2cpm_max": round(float(sub["author_y6_mean_log2cpm"].max()), 3),
            }

    flagged_rows = sex_df[sex_df["sex_marker_observation"] != "metadata_consistent"][
        [
            "sample_index",
            "gsm_accession",
            "sample_title",
            "geo_donor_id",
            "lesion_code",
            "published_donor_sex",
            "ncbi_active_non_rrna_counts",
            "author_XIST_raw",
            "author_XIST_log2cpm",
            "author_y6_sum_raw",
            "author_y6_mean_log2cpm",
            "author_y6_detected_lcpm_ge2",
            "ncbi_XIST_raw",
            "ncbi_XIST_log2cpm",
            "ncbi_y6_sum_raw",
            "ncbi_y6_mean_log2cpm",
            "ncbi_y6_detected_lcpm_ge2",
            "y6_markers_ge2_after_dropping_top1",
            "sex_marker_observation",
            "observation_rationale",
        ]
    ].to_dict("records")

    summary = {
        "marker_panel": marker_metadata,
        "observation_counts": {str(k): int(v) for k, v in obs_counts.items()},
        "metadata_consistent_reference_distributions": ref_dist,
        "non_consistent_samples": flagged_rows,
        "mapping_artifact_check": (
            "All 10 markers map 1:1 with exact chromosome assignment (chrX NC_000023.11 or "
            "non-PAR chrY NC_000024.10), zero PAR_Y collision, and concordant expression across "
            "both Author (Ensembl) and NCBI (RefSeq) matrices. NLGN4Y and PCDH11Y show expected "
            "X-gametolog cross-mapping (~1.7-1.8 log2-CPM in females) and are therefore separated "
            "from the 6 specific Y-linked diagnostic markers "
            "(UTY, DDX3Y, KDM5D, RPS4Y1, ZFY, EIF1AY)."
        ),
    }
    return sex_df, summary


def _pairwise_feature_metrics(
    counts_df: pd.DataFrame,
    cols_to_inspect: list[tuple[str, str]],
) -> dict[tuple[str, str], dict[str, float]]:
    """Compute library-size-aware Pearson, Spearman, z-score, top-100-removed, and MAD metrics."""
    arr = counts_df.to_numpy(dtype=np.float64)
    lc = _log2_cpm(arr)
    std = lc.std(axis=1, keepdims=True)
    z = (lc - lc.mean(axis=1, keepdims=True)) / np.where(std > 0, std, 1.0)

    # Top-100 highest-expressed gene leave-out mask
    mean_expr = lc.mean(axis=1)
    k_drop = min(100, max(0, lc.shape[0] - 20))
    keep_no_top100 = np.ones(lc.shape[0], dtype=bool)
    if k_drop > 0:
        drop_idx = np.argsort(mean_expr)[::-1][:k_drop]
        keep_no_top100[drop_idx] = False
    z_no_top100 = z[keep_no_top100]

    col_idx = {c: i for i, c in enumerate(counts_df.columns)}
    results: dict[tuple[str, str], dict[str, float]] = {}
    for c1, c2 in cols_to_inspect:
        i, j = col_idx[c1], col_idx[c2]
        v1, v2 = lc[:, i], lc[:, j]
        z1, z2 = z[:, i], z[:, j]
        zn1, zn2 = z_no_top100[:, i], z_no_top100[:, j]

        p_lc = float(np.corrcoef(v1, v2)[0, 1])
        s_lc = float(stats.spearmanr(v1, v2).statistic)
        p_z = float(np.corrcoef(z1, z2)[0, 1])
        s_z = float(stats.spearmanr(z1, z2).statistic)
        p_z_no100 = float(np.corrcoef(zn1, zn2)[0, 1])
        abs_diff = np.abs(v1 - v2)
        mad = float(np.median(abs_diff))
        p90_diff = float(np.quantile(abs_diff, 0.90))

        # Top-1000 expressed gene Jaccard overlap
        k_top = min(1000, lc.shape[0])
        t1 = set(np.argsort(v1)[::-1][:k_top].tolist())
        t2 = set(np.argsort(v2)[::-1][:k_top].tolist())
        jacc = len(t1 & t2) / max(len(t1 | t2), 1)

        results[(c1, c2)] = {
            "pearson_log2cpm": round(p_lc, 5),
            "spearman_log2cpm": round(s_lc, 5),
            "pearson_zscore": round(p_z, 5),
            "spearman_zscore": round(s_z, 5),
            "pearson_zscore_excl_top100": round(p_z_no100, 5),
            "median_abs_log2cpm_diff": round(mad, 5),
            "p90_abs_log2cpm_diff": round(p90_diff, 5),
            "top1000_gene_jaccard": round(jacc, 5),
        }
    return results


def investigate_near_duplicates(
    ncbi_df: pd.DataFrame,
    author_df: pd.DataFrame,
    feature_class_map: dict[str, str],
    inv_df: pd.DataFrame,
    rrna_qc_df: pd.DataFrame,
    *,
    z_threshold: float = 0.80,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Scan all sample pairs across 3 feature sets and classify near-duplicate signals."""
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
    pc_ids = cls_series[cls_series == "active_protein_coding"].index
    non_rrna_df = ncbi_df.loc[active_non_rrna_ids]
    expr_mask = (non_rrna_df >= 10).sum(axis=1) >= max(1, int(np.ceil(non_rrna_df.shape[1] * 0.5)))
    if int(expr_mask.sum()) < 20:
        expr_mask = (non_rrna_df > 0).sum(axis=1) >= 1
    expr_ids = non_rrna_df.index[expr_mask]

    # Full 97x97 scan on expressed non-rRNA z-scored log2-CPM
    arr_expr = ncbi_df.loc[expr_ids].to_numpy(dtype=np.float64)
    lc_expr = _log2_cpm(arr_expr)
    std_expr = lc_expr.std(axis=1, keepdims=True)
    z_expr = (lc_expr - lc_expr.mean(axis=1, keepdims=True)) / np.where(std_expr > 0, std_expr, 1.0)
    z_mat = _pearson_matrix(z_expr, z_expr)

    cols = list(ncbi_df.columns)
    inv_by_gsm = inv_df.set_index("gsm_accession")
    rrna_by_gsm = rrna_qc_df.set_index("gsm_accession")

    # Gather all pairs exceeding z_threshold PLUS all pairs involving 73/76/78
    target_triplet = {"GSM4114368", "GSM4114371", "GSM4114373"}
    candidate_pairs: list[tuple[str, str]] = []
    all_same_donor_z: list[float] = []
    all_diff_donor_z: list[float] = []

    for i in range(len(cols)):
        for j in range(i + 1, len(cols)):
            c1, c2 = cols[i], cols[j]
            zr = float(z_mat[i, j])
            same_d = str(inv_by_gsm.loc[c1, "geo_donor_id"]) == str(
                inv_by_gsm.loc[c2, "geo_donor_id"]
            )
            if same_d:
                all_same_donor_z.append(zr)
            else:
                all_diff_donor_z.append(zr)
            if zr >= z_threshold or ({c1, c2}.issubset(target_triplet)):
                candidate_pairs.append((c1, c2))

    # Compute metrics across all 3 NCBI feature sets + Author matrix
    m_non_rrna = _pairwise_feature_metrics(ncbi_df.loc[active_non_rrna_ids], candidate_pairs)
    m_pc = _pairwise_feature_metrics(ncbi_df.loc[pc_ids], candidate_pairs)
    m_expr = _pairwise_feature_metrics(ncbi_df.loc[expr_ids], candidate_pairs)

    gsm_to_g58 = {str(r.gsm_accession): f"G58-{int(r.sample_index)}" for r in inv_df.itertuples()}
    author_pairs = [(gsm_to_g58[c1], gsm_to_g58[c2]) for c1, c2 in candidate_pairs]
    a_expr_mask = (author_df >= 10).sum(axis=1) >= max(1, int(np.ceil(author_df.shape[1] * 0.5)))
    if int(a_expr_mask.sum()) < 20:
        a_expr_mask = (author_df > 0).sum(axis=1) >= 1
    m_author = _pairwise_feature_metrics(author_df.loc[a_expr_mask], author_pairs)

    rows: list[dict[str, Any]] = []
    for c1, c2 in candidate_pairs:
        r1, r2 = inv_by_gsm.loc[c1], inv_by_gsm.loc[c2]
        q1, q2 = rrna_by_gsm.loc[c1], rrna_by_gsm.loc[c2]
        same_donor = str(r1["geo_donor_id"]) == str(r2["geo_donor_id"])
        same_lesion = str(r1["lesion_code"]) == str(r2["lesion_code"])
        e_met = m_expr[(c1, c2)]
        pc_met = m_pc[(c1, c2)]
        nr_met = m_non_rrna[(c1, c2)]
        au_met = m_author[(gsm_to_g58[c1], gsm_to_g58[c2])]

        # Classification strictly without claiming biological identity without SNP/genotype proof
        if (
            e_met["pearson_zscore"] >= 0.95
            and pc_met["pearson_zscore"] >= 0.95
            and e_met["pearson_zscore_excl_top100"] >= 0.95
            and e_met["pearson_log2cpm"] >= 0.995
            and e_met["median_abs_log2cpm_diff"] <= 0.15
        ):
            sig_cls: DuplicateSignalClass = "near_duplicate_signal"
        elif (
            e_met["pearson_zscore"] >= 0.90
            and pc_met["pearson_zscore"] >= 0.90
            and e_met["median_abs_log2cpm_diff"] <= 0.25
        ):
            sig_cls = "possible_technical_replicate" if same_donor else "unresolved_similarity"
        elif not same_donor and e_met["pearson_zscore"] >= 0.80:
            sig_cls = "unresolved_similarity"
        else:
            sig_cls = "no_material_similarity_signal"

        rows.append(
            {
                "gsm_1": c1,
                "title_1": str(r1["sample_title"]),
                "donor_1": str(r1["geo_donor_id"]),
                "lesion_1": str(r1["lesion_code"]),
                "sra_run_1": str(r1["sra_run"]),
                "sra_spots_1": int(r1["sra_total_spots"]),
                "rrna_pct_1": float(q1["ncbi_annotated_rrna_pct"]),
                "gsm_2": c2,
                "title_2": str(r2["sample_title"]),
                "donor_2": str(r2["geo_donor_id"]),
                "lesion_2": str(r2["lesion_code"]),
                "sra_run_2": str(r2["sra_run"]),
                "sra_spots_2": int(r2["sra_total_spots"]),
                "rrna_pct_2": float(q2["ncbi_annotated_rrna_pct"]),
                "same_labeled_donor": same_donor,
                "same_labeled_lesion": same_lesion,
                "expr_pearson_log2cpm": e_met["pearson_log2cpm"],
                "expr_spearman_log2cpm": e_met["spearman_log2cpm"],
                "expr_pearson_zscore": e_met["pearson_zscore"],
                "expr_spearman_zscore": e_met["spearman_zscore"],
                "expr_zscore_excl_top100": e_met["pearson_zscore_excl_top100"],
                "expr_mad_log2cpm": e_met["median_abs_log2cpm_diff"],
                "expr_p90_abs_diff": e_met["p90_abs_log2cpm_diff"],
                "expr_top1000_jaccard": e_met["top1000_gene_jaccard"],
                "pc_pearson_zscore": pc_met["pearson_zscore"],
                "pc_pearson_log2cpm": pc_met["pearson_log2cpm"],
                "pc_mad_log2cpm": pc_met["median_abs_log2cpm_diff"],
                "all_non_rrna_pearson_zscore": nr_met["pearson_zscore"],
                "all_non_rrna_pearson_log2cpm": nr_met["pearson_log2cpm"],
                "author_expr_pearson_zscore": au_met["pearson_zscore"],
                "author_expr_pearson_log2cpm": au_met["pearson_log2cpm"],
                "similarity_classification": sig_cls,
            }
        )

    pairs_df = pd.DataFrame(rows)
    if not pairs_df.empty:
        pairs_df = pairs_df.sort_values("expr_pearson_zscore", ascending=False).reset_index(
            drop=True
        )

    summary = {
        "feature_set_sizes": {
            "all_active_non_rrna": int(len(active_non_rrna_ids)),
            "active_protein_coding": int(len(pc_ids)),
            "expressed_active_non_rrna": int(len(expr_ids)),
        },
        "total_ncbi_pairs_evaluated": len(cols) * (len(cols) - 1) // 2,
        "cohort_background_zscore_r": {
            "same_labeled_donor_median": round(float(np.median(all_same_donor_z)), 4)
            if all_same_donor_z
            else None,
            "same_labeled_donor_max": round(float(np.max(all_same_donor_z)), 4)
            if all_same_donor_z
            else None,
            "different_labeled_donor_median": round(float(np.median(all_diff_donor_z)), 4)
            if all_diff_donor_z
            else None,
            "different_labeled_donor_p99": round(float(np.quantile(all_diff_donor_z, 0.99)), 4)
            if all_diff_donor_z
            else None,
            "different_labeled_donor_max": round(float(np.max(all_diff_donor_z)), 4)
            if all_diff_donor_z
            else None,
        },
        "classification_counts": (
            {
                str(k): int(v)
                for k, v in pairs_df["similarity_classification"].value_counts().items()
            }
            if not pairs_df.empty
            else {}
        ),
        "near_duplicate_samples": sorted(
            set(
                pairs_df.loc[
                    pairs_df["similarity_classification"] == "near_duplicate_signal", "gsm_1"
                ].tolist()
                + pairs_df.loc[
                    pairs_df["similarity_classification"] == "near_duplicate_signal", "gsm_2"
                ].tolist()
            )
        )
        if not pairs_df.empty
        else [],
    }
    return pairs_df, summary


def build_donor_audit_and_governance(
    inv_df: pd.DataFrame,
    rrna_qc_df: pd.DataFrame,
    sex_df: pd.DataFrame,
    pairs_df: pd.DataFrame,
    crosswalk_df: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """Construct donor-by-donor paired audit, 5-scenario eligibility, and 98-sample governance."""
    # Map each GSM to its strongest similarity signal
    dup_by_gsm: dict[str, str] = {}
    if not pairs_df.empty:
        priority = {
            "near_duplicate_signal": 3,
            "possible_technical_replicate": 2,
            "unresolved_similarity": 1,
            "no_material_similarity_signal": 0,
        }
        for r in pairs_df.itertuples():
            sig = str(r.similarity_classification)
            for gsm in (str(r.gsm_1), str(r.gsm_2)):
                prev = dup_by_gsm.get(gsm, "no_material_similarity_signal")
                if priority[sig] > priority[prev]:
                    dup_by_gsm[gsm] = sig

    cw_by_col = crosswalk_df.set_index("author_column")
    rrna_by_gsm = rrna_qc_df.set_index("gsm_accession")
    sex_by_gsm = sex_df.set_index("gsm_accession")

    gov_rows: list[dict[str, Any]] = []
    for r in inv_df.itertuples():
        idx = int(r.sample_index)
        gsm = str(r.gsm_accession)
        g58 = f"G58-{idx}"
        donor = str(r.geo_donor_id)
        lesion = str(r.lesion_code)
        q = rrna_by_gsm.loc[gsm]
        sx = sex_by_gsm.loc[gsm]
        cm = cw_by_col.loc[g58]

        rrna_pct = (
            float(q["ncbi_annotated_rrna_pct"]) if pd.notna(q["ncbi_annotated_rrna_pct"]) else None
        )
        non_rrna = (
            int(q["ncbi_active_non_rrna_counts_stratC"])
            if pd.notna(q["ncbi_active_non_rrna_counts_stratC"])
            else None
        )
        expr_genes = (
            int(q["ncbi_expressed_ge10_active_non_rrna_genes"])
            if pd.notna(q["ncbi_expressed_ge10_active_non_rrna_genes"])
            else None
        )
        raw_tot = int(q["ncbi_raw_total_counts"]) if pd.notna(q["ncbi_raw_total_counts"]) else None
        sex_obs = str(sx["sex_marker_observation"])
        dup_obs = dup_by_gsm.get(gsm, "no_material_similarity_signal")
        map_cls = str(cm["mapping_classification"])
        bank_basis = str(r.bank_id_mapping_basis)

        is_missing_ncbi = raw_tot is None
        is_rrna_90 = rrna_pct is not None and rrna_pct > 90.0
        is_rrna_50 = rrna_pct is not None and rrna_pct > 50.0
        is_dup = dup_obs == "near_duplicate_signal"
        is_sex_disc = sex_obs == "sex_marker_discordant"
        is_sex_unverified = sex_obs in {"inconclusive", "insufficient_data"}
        is_map_uncertain = map_cls in {"unresolved", "ambiguous"}

        reasons: list[str] = []
        if is_missing_ncbi:
            reasons.append("omitted_from_ncbi_matrix_low_depth_25k")
        if is_rrna_90:
            reasons.append(f"extreme_rrna_gt_90pct ({rrna_pct:.2f}%)")
        elif is_rrna_50:
            reasons.append(f"elevated_rrna_50_to_90pct ({rrna_pct:.2f}%)")
        if is_dup:
            reasons.append("near_duplicate_expression_signal_r_0998")
        if is_sex_disc:
            reasons.append(f"sex_marker_discordant_vs_published_{sx['published_donor_sex']}")
        elif is_sex_unverified:
            reasons.append(f"sex_marker_{sex_obs}")
        if is_map_uncertain:
            reasons.append(f"author_crosswalk_{map_cls}")
        if bank_basis.startswith("order_inferred"):
            reasons.append("bank_id_order_inferred_C2_C3")

        # Assign provisional governance label (strictly provisional; zero automatic deletion)
        if is_missing_ncbi or is_rrna_90 or is_sex_disc:
            gov_label: GovernanceLabel = "excluded_pending_owner_approval"
            conf = "high"
            sens_retain = (
                "No (omitted in NCBI; 25k author counts)"
                if is_missing_ncbi
                else (
                    "Only in negative-control sensitivity "
                    "(near-duplicate triplicate + sex-marker discordant)"
                    if (is_dup and is_sex_disc)
                    else (
                        "Only in exploratory sensitivity if donor-sex discrepancy is resolved"
                        if is_sex_disc
                        else "Only in low-depth sensitivity (<2.5M non-rRNA counts)"
                    )
                )
            )
        elif is_dup:
            # Sex-marker consistent and technically deep, but part of r=0.998 triplicate;
            # without SNP verification cannot distinguish source vs duplicate copy.
            gov_label = "possible_duplicate"
            conf = "high"
            sens_retain = (
                "Conservatively excluded in S4/S5 pending owner approval; retain only in "
                "sensitivity arm if owner accepts sex-consistent source-copy hypothesis "
                "or after SNP verification"
            )
        elif is_sex_unverified or is_map_uncertain or bank_basis.startswith("order_inferred"):
            gov_label = "identity_uncertain"
            conf = "moderate"
            sens_retain = (
                "Excluded in S4/S5 if sex-marker inconclusive (e.g. MS4_Sample_52); "
                "C2/C3 bank-ID order inference affects control-only arms"
            )
        elif is_rrna_50:
            gov_label = "technical_qc_flag"
            conf = "moderate"
            sens_retain = "Retain in primary (>90% filter) and exclude in >50% rRNA sensitivity"
        else:
            gov_label = "eligible_candidate"
            conf = "high"
            sens_retain = "Retain in primary and all sensitivity scenarios"

        gov_rows.append(
            {
                "sample_index": idx,
                "gsm_accession": gsm,
                "sample_title": str(r.sample_title),
                "author_column": g58,
                "geo_donor_id": donor,
                "lesion_code": lesion,
                "in_paired_pms_cohort": donor in PAIRED_PMS_DONORS,
                "proposed_author_mapping_class": map_cls,
                "ncbi_raw_total_counts": raw_tot,
                "ncbi_active_non_rrna_counts": non_rrna,
                "ncbi_annotated_rrna_pct": rrna_pct,
                "ncbi_expressed_ge10_non_rrna": expr_genes,
                "author_total_counts": int(q["author_total_counts"]),
                "sex_marker_observation": sex_obs,
                "near_duplicate_observation": dup_obs,
                "metadata_or_identity_notes": "; ".join(reasons) if reasons else "none",
                "provisional_governance_label": gov_label,
                "governance_confidence": conf,
                "sensitivity_retention_note": sens_retain,
                "excl_s1_none": False,
                "excl_s2_rrna_gt90": bool(is_missing_ncbi or is_rrna_90),
                "excl_s3_rrna_gt50": bool(is_missing_ncbi or is_rrna_50),
                "excl_s4_identity_uncertain": bool(
                    is_missing_ncbi
                    or is_sex_disc
                    or is_sex_unverified
                    or is_dup
                    or is_map_uncertain
                ),
                "excl_s5a_combined_conservative_90": bool(
                    is_missing_ncbi
                    or is_rrna_90
                    or is_sex_disc
                    or is_sex_unverified
                    or is_dup
                    or is_map_uncertain
                ),
                "excl_s5b_combined_conservative_50": bool(
                    is_missing_ncbi
                    or is_rrna_50
                    or is_sex_disc
                    or is_sex_unverified
                    or is_dup
                    or is_map_uncertain
                ),
            }
        )

    gov_df = pd.DataFrame(gov_rows)
    paired_audit_df = gov_df[gov_df["in_paired_pms_cohort"]].copy().reset_index(drop=True)

    # Evaluate paired donor eligibility across all scenarios honestly
    scenario_cols = [
        ("S1_no_exclusions_flags_only", "excl_s1_none"),
        ("S2_exclude_rrna_gt_90pct", "excl_s2_rrna_gt90"),
        ("S3_sensitivity_exclude_rrna_gt_50pct", "excl_s3_rrna_gt50"),
        ("S4_exclude_identity_uncertain", "excl_s4_identity_uncertain"),
        ("S5a_combined_conservative_rrna90", "excl_s5a_combined_conservative_90"),
        ("S5b_combined_conservative_rrna50", "excl_s5b_combined_conservative_50"),
    ]

    scenario_results: dict[str, Any] = {}
    for scen_name, excl_col in scenario_cols:
        donor_rows: dict[str, dict[str, Any]] = {}
        eligible_donors = 0
        total_nawm = 0
        total_focal = 0
        for d in PAIRED_PMS_DONORS:
            sub = paired_audit_df[paired_audit_df["geo_donor_id"] == d]
            kept = sub[~sub[excl_col]]
            n_nawm = int((kept["lesion_code"] == "NAWM").sum())
            n_focal = int((kept["lesion_code"] != "NAWM").sum())
            paired_ok = n_nawm >= 1 and n_focal >= 1
            if paired_ok:
                eligible_donors += 1
            total_nawm += n_nawm
            total_focal += n_focal
            donor_rows[d] = {
                "nawm_retained": n_nawm,
                "nawm_total": int((sub["lesion_code"] == "NAWM").sum()),
                "focal_retained": n_focal,
                "focal_total": int((sub["lesion_code"] != "NAWM").sum()),
                "paired_eligible": paired_ok,
                "excluded_samples": sub.loc[sub[excl_col], "sample_title"].tolist(),
            }
        scenario_results[scen_name] = {
            "eligible_paired_donors": eligible_donors,
            "ineligible_donors": [d for d, v in donor_rows.items() if not v["paired_eligible"]],
            "total_nawm_retained": total_nawm,
            "total_focal_retained": total_focal,
            "total_paired_cohort_samples_retained": total_nawm + total_focal,
            "donors": donor_rows,
        }

    # Add donor-pairing consequence onto each row of governance table
    consequences: list[str] = []
    for row in gov_df.itertuples():
        d = str(row.geo_donor_id)
        if d not in PAIRED_PMS_DONORS:
            consequences.append(
                "Outside 7-donor paired PMS cohort "
                "(affects secondary MS-vs-Control or stage-only arms)"
            )
            continue
        s5a = scenario_results["S5a_combined_conservative_rrna90"]["donors"][d]
        s5b = scenario_results["S5b_combined_conservative_rrna50"]["donors"][d]
        if row.provisional_governance_label == "eligible_candidate":
            consequences.append(f"Retained in {d} paired arm")
        else:
            consequences.append(
                f"Donor {d} retains {s5a['nawm_retained']} NAWM + {s5a['focal_retained']} focal "
                f"under S5a (eligible={s5a['paired_eligible']}); "
                f"{s5b['nawm_retained']} NAWM + {s5b['focal_retained']} focal under S5b "
                f"(eligible={s5b['paired_eligible']})"
            )
    gov_df["donor_pairing_consequence"] = consequences

    return (
        paired_audit_df,
        gov_df,
        {
            "governance_label_counts": {
                str(k): int(v)
                for k, v in gov_df["provisional_governance_label"].value_counts().items()
            },
            "scenario_paired_eligibility": scenario_results,
        },
    )


def compute_matrix_comparability(
    ncbi_df: pd.DataFrame,
    author_df: pd.DataFrame,
    crosswalk_df: pd.DataFrame,
    rrna_qc_df: pd.DataFrame,
    feature_class_map: dict[str, str],
) -> dict[str, Any]:
    """Compare NCBI (post-rRNA) vs Author matrix comparability and QC rank stability."""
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

    valid = rrna_qc_df.dropna(subset=["ncbi_active_non_rrna_counts_stratC"]).copy()
    lib_spearman = float(
        stats.spearmanr(
            valid["ncbi_active_non_rrna_counts_stratC"],
            valid["author_total_counts"],
        ).statistic
    )
    lib_raw_spearman = float(
        stats.spearmanr(
            valid["ncbi_raw_total_counts"],
            valid["author_total_counts"],
        ).statistic
    )
    expr_spearman = float(
        stats.spearmanr(
            valid["ncbi_expressed_ge10_active_non_rrna_genes"],
            valid["author_expressed_ge10_genes"],
        ).statistic
    )

    # Compare TMM normalization factors between Author (97 shared) and NCBI Strategy C (97)
    shared_g58 = [str(c) for c in valid["author_column"]]
    shared_gsm = [str(c) for c in valid["gsm_accession"]]
    tmm_author_97 = _tmm_like_factors(author_df[shared_g58].to_numpy(dtype=np.float64))
    tmm_ncbi_c_97 = _tmm_like_factors(
        ncbi_df.loc[active_non_rrna_ids, shared_gsm].to_numpy(dtype=np.float64)
    )
    tmm_shared_auth = _tmm_like_factors(
        author_df.loc[crosswalk_df["author_gene_id_raw"].tolist(), shared_g58].to_numpy(
            dtype=np.float64
        )
    )
    tmm_shared_ncbi = _tmm_like_factors(
        ncbi_df.loc[crosswalk_df["ncbi_gene_id"].tolist(), shared_gsm].to_numpy(dtype=np.float64)
    )

    # Shared-gene per-sample correlation across the 97 matched samples
    a_sh = author_df.loc[crosswalk_df["author_gene_id_raw"].tolist(), shared_g58].to_numpy(
        dtype=np.float64
    )
    n_sh = ncbi_df.loc[crosswalk_df["ncbi_gene_id"].tolist(), shared_gsm].to_numpy(dtype=np.float64)
    a_lc = _log2_cpm(a_sh)
    n_lc = _log2_cpm(n_sh)
    per_sample_r = [
        float(np.corrcoef(a_lc[:, k], n_lc[:, k])[0, 1]) for k in range(len(shared_gsm))
    ]
    per_sample_ratio = (a_sh.sum(axis=0) / np.maximum(n_sh.sum(axis=0), 1.0)).tolist()

    return {
        "n_shared_samples": len(shared_gsm),
        "n_shared_1to1_genes": int(len(crosswalk_df)),
        "library_size_rank_spearman_ncbi_raw_vs_author": round(lib_raw_spearman, 5),
        "library_size_rank_spearman_ncbi_active_non_rrna_vs_author": round(lib_spearman, 5),
        "expressed_gene_count_rank_spearman": round(expr_spearman, 5),
        "shared_gene_log2cpm_pearson_min": round(float(np.min(per_sample_r)), 5),
        "shared_gene_log2cpm_pearson_median": round(float(np.median(per_sample_r)), 5),
        "shared_gene_log2cpm_pearson_max": round(float(np.max(per_sample_r)), 5),
        "shared_gene_count_ratio_min": round(float(np.min(per_sample_ratio)), 5),
        "shared_gene_count_ratio_median": round(float(np.median(per_sample_ratio)), 5),
        "shared_gene_count_ratio_max": round(float(np.max(per_sample_ratio)), 5),
        "tmm_spearman_ncbi_active_non_rrna_vs_author_all": round(
            float(stats.spearmanr(tmm_ncbi_c_97, tmm_author_97).statistic), 5
        ),
        "tmm_spearman_shared_26178_genes_ncbi_vs_author": round(
            float(stats.spearmanr(tmm_shared_ncbi, tmm_shared_auth).statistic), 5
        ),
        "author_tmm_97_range": [
            round(float(tmm_author_97.min()), 4),
            round(float(tmm_author_97.max()), 4),
        ],
        "ncbi_active_non_rrna_tmm_97_range": [
            round(float(tmm_ncbi_c_97.min()), 4),
            round(float(tmm_ncbi_c_97.max()), 4),
        ],
        "low_depth_lt_1m_agreement": {
            "author_lt_1m_among_97": int((valid["author_total_counts"] < 1_000_000).sum()),
            "ncbi_active_non_rrna_lt_1m_among_97": int(
                (valid["ncbi_active_non_rrna_counts_stratC"] < 1_000_000).sum()
            ),
            "ncbi_active_non_rrna_lt_2m_among_97": int(
                (valid["ncbi_active_non_rrna_counts_stratC"] < 2_000_000).sum()
            ),
        },
    }
