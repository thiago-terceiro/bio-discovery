"""Forensic gene reconciliation, sample-identity matching, anomaly auditing, and descriptive QC."""

from __future__ import annotations

import csv
import gzip
import platform
import re
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Literal

import numpy as np
import pandas as pd
from pydantic import BaseModel, Field
from scipy import optimize, stats

from biodiscovery import __version__
from biodiscovery.acquisition import AcquisitionManifest, compute_sha256, utc_now_iso

RECONCILIATION_SCHEMA_VERSION = "1.0.0"

MappingConfidence = Literal[
    "confirmed",
    "strongly_supported",
    "ambiguous",
    "unresolved",
    "contradicted",
]


class SourceFileProvenance(BaseModel):
    """Immutable raw input file reference embedded in every reconciliation artifact."""

    filename: str
    local_relative_path: str
    sha256: str


class ArtifactProvenance(BaseModel):
    """Standard provenance header embedded in every BIO-008 output artifact."""

    schema_version: str = RECONCILIATION_SCHEMA_VERSION
    generated_at_utc: str
    software_version: str
    python_version: str
    numpy_version: str
    pandas_version: str
    scipy_version: str
    transformation: str
    sources: list[SourceFileProvenance] = Field(default_factory=list)
    limitations: list[str] = Field(default_factory=list)


class GeneHarmonizationSummary(BaseModel):
    """Quantitative audit of gene-identifier harmonization between author and NCBI matrices."""

    author_total_rows: int
    author_versioned_ensg_rows: int
    author_par_y_rows: int
    author_other_rows: int
    author_duplicate_raw_ids: int
    author_duplicate_base_ensg_excluding_par_y: int
    ncbi_total_rows: int
    ncbi_annot_rows: int
    ncbi_annot_empty_ensembl: int
    ncbi_annot_duplicate_ensembl_values: int
    ncbi_annot_rows_with_ambiguous_ensembl: int
    ncbi_annot_unique_ensembl_values: int
    shared_strict_1to1_genes: int
    author_only_non_par_y_genes: int
    ncbi_only_unique_ensembl_genes: int
    par_y_excluded_from_1to1: int
    shared_gene_biotype_counts: dict[str, int] = Field(default_factory=dict)
    harmonization_rules: list[str] = Field(default_factory=list)


class CandidateMatchRecord(BaseModel):
    """Per-author-column multi-metric matching summary against all eligible NCBI GSM columns."""

    author_column: str
    author_column_index: int
    proposed_positional_gsm: str | None = None
    proposed_positional_sample_title: str | None = None
    best_gsm_log_cpm: str
    best_score_log_cpm: float
    second_best_gsm_log_cpm: str
    second_best_score_log_cpm: float
    margin_log_cpm: float
    best_gsm_pearson_raw: str
    best_score_pearson_raw: float
    best_gsm_spearman_raw: str
    best_score_spearman_raw: float
    best_gsm_pearson_log1p: str
    best_score_pearson_log1p: float
    best_gsm_spearman_expressed: str
    best_score_spearman_expressed: float
    second_best_score_spearman_expressed: float
    margin_spearman_expressed: float
    best_gsm_zscore_log_cpm: str
    best_score_zscore_log_cpm: float
    second_best_gsm_zscore_log_cpm: str
    second_best_score_zscore_log_cpm: float
    margin_zscore_log_cpm: float
    positional_score_log_cpm: float | None = None
    positional_score_spearman_expressed: float | None = None
    positional_score_zscore_log_cpm: float | None = None
    metrics_agreeing_with_best: int
    total_metrics_evaluated: int = 6
    is_best_unique_across_author_cols: bool
    conflicts_with_author_cols: list[str] = Field(default_factory=list)
    global_assignment_gsm: str | None = None
    global_assignment_score_log_cpm: float | None = None
    agrees_with_positional: bool | None = None
    agrees_with_global_assignment: bool | None = None
    author_total_counts: int
    matched_ncbi_total_counts: int | None = None
    count_depth_anomaly_flag: bool = False
    mapping_classification: MappingConfidence
    classification_rationale: str


class AnomalousColumnReport(BaseModel):
    """Detailed forensic profile of a single anomalous author-matrix column."""

    author_column: str
    sample_index: int
    proposed_positional_gsm: str
    proposed_sample_title: str
    lesion_code: str
    geo_donor_id: str
    sra_run: str | None = None
    sra_total_spots: int | None = None
    matched_gsm: str | None = None
    mapping_classification: MappingConfidence
    author_total_counts_all_genes: int
    author_total_counts_shared_genes: int
    ncbi_total_counts_all_genes: int | None = None
    ncbi_total_counts_shared_genes: int | None = None
    ratio_all_genes: float | None = None
    ratio_shared_genes: float | None = None
    author_nonzero_all_genes: int
    author_nonzero_shared_genes: int
    ncbi_nonzero_all_genes: int | None = None
    ncbi_nonzero_shared_genes: int | None = None
    corr_pearson_raw: float | None = None
    corr_spearman_raw: float | None = None
    corr_pearson_log1p: float | None = None
    corr_pearson_log_cpm: float | None = None
    corr_spearman_expressed: float | None = None
    gene_ratio_quantiles_ncbi_ge10: dict[str, float] = Field(default_factory=dict)
    frac_shared_zero_in_author: float | None = None
    frac_shared_zero_in_ncbi: float | None = None
    frac_shared_zero_in_either: float | None = None
    frac_ncbi_ge10_zero_in_author: float | None = None
    biotype_median_ratios: dict[str, float | None] = Field(default_factory=dict)
    chromosome_group_median_ratios: dict[str, float | None] = Field(default_factory=dict)
    overlap_vs_isolated_median_ratio: dict[str, float | None] = Field(default_factory=dict)
    notes: list[str] = Field(default_factory=list)


class MatrixStructuralProfile(BaseModel):
    """Summary profile for side-by-side matrix-level structural comparison."""

    label: str
    local_relative_path: str
    n_genes: int
    n_samples: int
    gene_id_system: str
    sample_id_system: str
    duplicate_gene_ids: int
    duplicate_sample_ids: int
    all_non_negative_integers: bool
    min_value: int
    max_value: int
    zero_count_rows: int
    zero_count_columns: int
    library_size_min: int
    library_size_median: float
    library_size_max: int
    nonzero_genes_min: int
    nonzero_genes_median: float
    nonzero_genes_max: int
    samples_under_1m_counts: int
    missing_inventory_samples: list[str] = Field(default_factory=list)


def build_provenance(
    transformation: str,
    sources: list[SourceFileProvenance],
    limitations: list[str] | None = None,
) -> ArtifactProvenance:
    """Create standardized provenance metadata without personal machine paths."""
    import scipy

    return ArtifactProvenance(
        generated_at_utc=utc_now_iso(),
        software_version=f"biodiscovery/{__version__}",
        python_version=platform.python_version(),
        numpy_version=np.__version__,
        pandas_version=pd.__version__,
        scipy_version=scipy.__version__,
        transformation=transformation,
        sources=sources,
        limitations=limitations or [],
    )


def load_manifest_sources(
    manifest_path: Path,
    project_root: Path,
    filenames: tuple[str, ...] | None = None,
) -> list[SourceFileProvenance]:
    """Load and live-verify SHA-256 hashes of raw source files referenced in the manifest."""
    manifest = AcquisitionManifest.model_validate_json(manifest_path.read_text(encoding="utf-8"))
    sources: list[SourceFileProvenance] = []
    for entry in manifest.files:
        if filenames is not None and entry.original_filename not in filenames:
            continue
        raw_path = (project_root / entry.local_relative_path).resolve()
        actual_sha = compute_sha256(raw_path)
        if entry.sha256 is not None and actual_sha != entry.sha256:
            raise ValueError(
                f"Raw file SHA-256 drift detected for {entry.original_filename}: "
                f"manifest={entry.sha256}, disk={actual_sha}"
            )
        sources.append(
            SourceFileProvenance(
                filename=entry.original_filename,
                local_relative_path=entry.local_relative_path,
                sha256=actual_sha,
            )
        )
    return sources


def load_count_matrix_tsv(path: Path) -> pd.DataFrame:
    """Load a raw gzipped or plain TSV count matrix preserving verbatim gene/sample IDs."""
    opener = gzip.open if path.name.lower().endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as fh:  # type: ignore[call-overload]
        raw_header = fh.readline().rstrip("\r\n").split("\t")
        header = [tok.strip().strip('"') for tok in raw_header]
        first_data = fh.readline().rstrip("\r\n").split("\t")

    if len(first_data) == len(header) + 1:
        # R write.table style: header has sample names only, body col 0 is rowname
        df = pd.read_csv(
            path,
            sep="\t",
            header=0,
            index_col=0,
            dtype={0: str},
        )
        df.index = df.index.astype(str).str.strip().str.strip('"')
        df.columns = [str(c).strip().strip('"') for c in df.columns]
    else:
        df = pd.read_csv(
            path,
            sep="\t",
            header=0,
            index_col=0,
            dtype={0: str},
        )
        df.index = df.index.astype(str).str.strip().str.strip('"')
        df.columns = [str(c).strip().strip('"') for c in df.columns]
    return df


def reconcile_gene_identifiers(
    author_gene_ids: list[str],
    ncbi_gene_ids: list[str],
    annot_df: pd.DataFrame,
) -> tuple[GeneHarmonizationSummary, pd.DataFrame]:
    """Build a strict 1:1 gene crosswalk without silently merging versioned or PAR_Y genes."""
    author_raw_counts = Counter(author_gene_ids)
    dup_author_raw = sum(1 for c in author_raw_counts.values() if c > 1)

    versioned_ensg = 0
    par_y_rows = 0
    other_rows = 0
    author_base_to_raw: dict[str, list[str]] = defaultdict(list)

    for gid in author_gene_ids:
        if re.match(r"^ENSG\d+(\.\d+)?_PAR_Y$", gid):
            par_y_rows += 1
        elif re.match(r"^ENSG\d+(\.\d+)?$", gid):
            versioned_ensg += 1
            base = gid.split(".", 1)[0]
            author_base_to_raw[base].append(gid)
        else:
            other_rows += 1

    dup_author_base = {b: raw for b, raw in author_base_to_raw.items() if len(raw) > 1}
    unique_author_base = {b: raw[0] for b, raw in author_base_to_raw.items() if len(raw) == 1}

    ncbi_id_set = set(ncbi_gene_ids)
    annot = annot_df.copy()
    annot["GeneID"] = annot["GeneID"].astype(str).str.strip()
    annot["EnsemblGeneID"] = annot["EnsemblGeneID"].fillna("").astype(str).str.strip()

    # Restrict annotation check to GeneIDs present in NCBI count matrix (expected 1:1)
    annot_in_ncbi = annot[annot["GeneID"].isin(ncbi_id_set)].copy()
    empty_ens = int((annot_in_ncbi["EnsemblGeneID"] == "").sum())
    non_empty = annot_in_ncbi[annot_in_ncbi["EnsemblGeneID"] != ""]
    ens_counts = Counter(non_empty["EnsemblGeneID"].tolist())
    dup_ens_vals = {e for e, c in ens_counts.items() if c > 1}
    ambig_ncbi_rows = int(non_empty["EnsemblGeneID"].isin(dup_ens_vals).sum())
    unique_ncbi = non_empty[~non_empty["EnsemblGeneID"].isin(dup_ens_vals)].copy()
    unique_ncbi_ens_set = set(unique_ncbi["EnsemblGeneID"].tolist())

    shared_bases = sorted(set(unique_author_base.keys()) & unique_ncbi_ens_set)
    ncbi_lookup = unique_ncbi.set_index("EnsemblGeneID")

    def _parse_single_int(val: Any) -> int | None:
        if pd.isna(val):
            return None
        s = str(val).strip()
        return int(s) if s.isdigit() else None

    crosswalk_rows: list[dict[str, Any]] = []
    biotype_counter: Counter[str] = Counter()
    for base in shared_bases:
        row = ncbi_lookup.loc[base]
        gene_type = str(row.get("GeneType", "") or "")
        biotype_counter[gene_type] += 1
        crosswalk_rows.append(
            {
                "author_gene_id_raw": unique_author_base[base],
                "ensembl_gene_id_base": base,
                "ncbi_gene_id": str(row["GeneID"]),
                "symbol": str(row.get("Symbol", "") or ""),
                "gene_type": gene_type,
                "chr_acc": str(row.get("ChrAcc", "") or ""),
                "chr_start": _parse_single_int(row.get("ChrStart")),
                "chr_stop": _parse_single_int(row.get("ChrStop")),
                "orientation": str(row.get("Orientation", "") or ""),
            }
        )

    crosswalk_df = pd.DataFrame(crosswalk_rows)

    summary = GeneHarmonizationSummary(
        author_total_rows=len(author_gene_ids),
        author_versioned_ensg_rows=versioned_ensg,
        author_par_y_rows=par_y_rows,
        author_other_rows=other_rows,
        author_duplicate_raw_ids=dup_author_raw,
        author_duplicate_base_ensg_excluding_par_y=len(dup_author_base),
        ncbi_total_rows=len(ncbi_gene_ids),
        ncbi_annot_rows=len(annot_in_ncbi),
        ncbi_annot_empty_ensembl=empty_ens,
        ncbi_annot_duplicate_ensembl_values=len(dup_ens_vals),
        ncbi_annot_rows_with_ambiguous_ensembl=ambig_ncbi_rows,
        ncbi_annot_unique_ensembl_values=len(unique_ncbi_ens_set),
        shared_strict_1to1_genes=len(shared_bases),
        author_only_non_par_y_genes=len(set(unique_author_base.keys()) - unique_ncbi_ens_set),
        ncbi_only_unique_ensembl_genes=len(unique_ncbi_ens_set - set(unique_author_base.keys())),
        par_y_excluded_from_1to1=par_y_rows,
        shared_gene_biotype_counts=dict(biotype_counter.most_common()),
        harmonization_rules=[
            "Preserve raw author Ensembl IDs (including .version) and raw NCBI GeneIDs verbatim.",
            "Exclude all 45 *_PAR_Y author rows from version-stripping so X and Y pseudoautosomal "
            "loci are never silently merged.",
            "Strip .version suffix only on standard ENSG*.<ver> IDs after verifying 0 duplicate "
            "base Ensembl IDs are created.",
            "Exclude NCBI annotation rows with missing EnsemblGeneID or many-to-one duplicate "
            "EnsemblGeneID mappings rather than summing or arbitrarily dropping genes.",
        ],
    )
    return summary, crosswalk_df


def _pearson_matrix(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Compute column-by-column Pearson correlation matrix between a (G, N) and b (G, M)."""
    a_centered = a - a.mean(axis=0, keepdims=True)
    b_centered = b - b.mean(axis=0, keepdims=True)
    a_norm = np.linalg.norm(a_centered, axis=0, keepdims=True)
    b_norm = np.linalg.norm(b_centered, axis=0, keepdims=True)
    denom = a_norm.T @ b_norm
    with np.errstate(divide="ignore", invalid="ignore"):
        corr = (a_centered.T @ b_centered) / denom
    return np.nan_to_num(corr, nan=0.0)


def _spearman_matrix(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Compute column-by-column Spearman rank correlation matrix between a (G, N) and b (G, M)."""
    a_ranks = np.apply_along_axis(stats.rankdata, 0, a)
    b_ranks = np.apply_along_axis(stats.rankdata, 0, b)
    return _pearson_matrix(a_ranks, b_ranks)


def _log2_cpm(counts: np.ndarray) -> np.ndarray:
    """Compute library-size-normalized log2(CPM + 1) per column."""
    totals = counts.sum(axis=0, keepdims=True)
    safe_totals = np.where(totals > 0, totals, 1.0)
    cpm = (counts / safe_totals) * 1_000_000.0
    return np.log2(cpm + 1.0)


def compute_similarity_matrices(
    author_shared: pd.DataFrame,
    ncbi_shared: pd.DataFrame,
    *,
    expressed_min_count: int = 10,
    expressed_min_frac: float = 0.5,
) -> tuple[dict[str, pd.DataFrame], int]:
    """Compute five complementary similarity matrices (author_cols x ncbi_cols)."""
    a_arr = author_shared.to_numpy(dtype=np.float64)
    b_arr = ncbi_shared.to_numpy(dtype=np.float64)

    pearson_raw = _pearson_matrix(a_arr, b_arr)
    spearman_raw = _spearman_matrix(a_arr, b_arr)
    pearson_log1p = _pearson_matrix(np.log1p(a_arr), np.log1p(b_arr))
    pearson_log_cpm = _pearson_matrix(_log2_cpm(a_arr), _log2_cpm(b_arr))

    # Expressed-gene subset defined solely from NCBI matrix to avoid zero-tie inflation
    min_samples = max(1, int(np.ceil(b_arr.shape[1] * expressed_min_frac)))
    expressed_mask = (b_arr >= expressed_min_count).sum(axis=1) >= min_samples
    if int(expressed_mask.sum()) < 10:
        # Fallback for tiny synthetic matrices: genes nonzero in at least one NCBI sample
        expressed_mask = (b_arr > 0).sum(axis=1) >= 1
    n_expressed = int(expressed_mask.sum())
    spearman_expressed = _spearman_matrix(a_arr[expressed_mask], b_arr[expressed_mask])

    # Gene-centered (z-scored across samples within each matrix) log2-CPM Pearson correlation:
    # removes shared tissue baseline expression to isolate sample-specific fingerprints.
    a_lc_expr = _log2_cpm(a_arr)[expressed_mask]
    b_lc_expr = _log2_cpm(b_arr)[expressed_mask]
    a_std = a_lc_expr.std(axis=1, keepdims=True)
    b_std = b_lc_expr.std(axis=1, keepdims=True)
    a_z = (a_lc_expr - a_lc_expr.mean(axis=1, keepdims=True)) / np.where(a_std > 0, a_std, 1.0)
    b_z = (b_lc_expr - b_lc_expr.mean(axis=1, keepdims=True)) / np.where(b_std > 0, b_std, 1.0)
    pearson_zscore_log_cpm = _pearson_matrix(a_z, b_z)

    a_cols = list(author_shared.columns)
    b_cols = list(ncbi_shared.columns)
    return (
        {
            "pearson_raw": pd.DataFrame(pearson_raw, index=a_cols, columns=b_cols),
            "spearman_raw": pd.DataFrame(spearman_raw, index=a_cols, columns=b_cols),
            "pearson_log1p": pd.DataFrame(pearson_log1p, index=a_cols, columns=b_cols),
            "pearson_log_cpm": pd.DataFrame(pearson_log_cpm, index=a_cols, columns=b_cols),
            "spearman_expressed": pd.DataFrame(spearman_expressed, index=a_cols, columns=b_cols),
            "pearson_zscore_log_cpm": pd.DataFrame(
                pearson_zscore_log_cpm, index=a_cols, columns=b_cols
            ),
        },
        n_expressed,
    )


def match_author_to_ncbi_samples(
    author_df: pd.DataFrame,
    ncbi_df: pd.DataFrame,
    crosswalk_df: pd.DataFrame,
    positional_map: dict[str, tuple[str, str]] | None = None,
    *,
    source_documented_columns: set[str] | None = None,
    low_depth_threshold: int = 1_000_000,
) -> tuple[list[CandidateMatchRecord], dict[str, pd.DataFrame], int]:
    """Match author columns to NCBI GSM columns with global 1:1 assignment and evidence classes."""
    author_shared = author_df.loc[crosswalk_df["author_gene_id_raw"].tolist()]
    ncbi_shared = ncbi_df.loc[crosswalk_df["ncbi_gene_id"].tolist()]

    sim_matrices, n_expressed = compute_similarity_matrices(author_shared, ncbi_shared)

    log_cpm_df = sim_matrices["pearson_log_cpm"]
    spear_expr_df = sim_matrices["spearman_expressed"]
    zscore_df = sim_matrices["pearson_zscore_log_cpm"]
    author_cols = list(author_df.columns)
    ncbi_cols = list(ncbi_df.columns)

    # Global 1:1 assignment maximizing total gene-centered log2-CPM similarity (Hungarian algorithm)
    cost_matrix = -zscore_df.to_numpy(dtype=np.float64)
    row_ind, col_ind = optimize.linear_sum_assignment(cost_matrix)
    global_assign: dict[str, tuple[str, float]] = {}
    for r_i, c_i in zip(row_ind, col_ind, strict=True):
        a_col = author_cols[r_i]
        n_col = ncbi_cols[c_i]
        global_assign[a_col] = (n_col, float(log_cpm_df.iloc[r_i, c_i]))

    # Track per-column plausible best zscore_log_cpm claims to detect genuine greedy conflicts
    # (noise-level unmatched columns with z<0.50 & log_cpm<0.80 do not block valid matches)
    gsm_to_claiming_authors: dict[str, list[str]] = defaultdict(list)
    for a_col in author_cols:
        best_gsm = str(zscore_df.loc[a_col].idxmax())
        best_z = float(zscore_df.loc[a_col, best_gsm])
        best_lc = float(log_cpm_df.loc[a_col, best_gsm])
        if best_z >= 0.50 or best_lc >= 0.80:
            gsm_to_claiming_authors[best_gsm].append(a_col)

    author_totals = author_df.sum(axis=0).to_dict()
    ncbi_totals = ncbi_df.sum(axis=0).to_dict()
    pos_map = positional_map or {}
    documented = source_documented_columns or set()

    records: list[CandidateMatchRecord] = []
    for idx, a_col in enumerate(author_cols):
        pos_gsm, pos_title = pos_map.get(a_col, (None, None))

        row_cpm = log_cpm_df.loc[a_col].sort_values(ascending=False)
        best_gsm_cpm = str(row_cpm.index[0])
        best_score_cpm = float(row_cpm.iloc[0])
        second_gsm_cpm = str(row_cpm.index[1]) if len(row_cpm) > 1 else ""
        second_score_cpm = float(row_cpm.iloc[1]) if len(row_cpm) > 1 else float("nan")
        margin_cpm = best_score_cpm - second_score_cpm if len(row_cpm) > 1 else 0.0

        row_pr = sim_matrices["pearson_raw"].loc[a_col]
        best_gsm_pr = str(row_pr.idxmax())
        best_score_pr = float(row_pr.max())

        row_sr = sim_matrices["spearman_raw"].loc[a_col]
        best_gsm_sr = str(row_sr.idxmax())
        best_score_sr = float(row_sr.max())

        row_l1p = sim_matrices["pearson_log1p"].loc[a_col]
        best_gsm_l1p = str(row_l1p.idxmax())
        best_score_l1p = float(row_l1p.max())

        row_se = spear_expr_df.loc[a_col].sort_values(ascending=False)
        best_gsm_se = str(row_se.index[0])
        best_score_se = float(row_se.iloc[0])
        second_score_se = float(row_se.iloc[1]) if len(row_se) > 1 else float("nan")
        margin_se = best_score_se - second_score_se if len(row_se) > 1 else 0.0

        row_z = zscore_df.loc[a_col].sort_values(ascending=False)
        best_gsm_z = str(row_z.index[0])
        best_score_z = float(row_z.iloc[0])
        second_gsm_z = str(row_z.index[1]) if len(row_z) > 1 else ""
        second_score_z = float(row_z.iloc[1]) if len(row_z) > 1 else float("nan")
        margin_z = best_score_z - second_score_z if len(row_z) > 1 else 0.0

        metric_bests = [
            best_gsm_cpm,
            best_gsm_pr,
            best_gsm_sr,
            best_gsm_l1p,
            best_gsm_se,
            best_gsm_z,
        ]
        metrics_agreeing = sum(1 for g in metric_bests if g == best_gsm_z)

        conflicts = [c for c in gsm_to_claiming_authors[best_gsm_z] if c != a_col]
        is_unique = len(conflicts) == 0

        glob_entry = global_assign.get(a_col)
        glob_gsm = glob_entry[0] if glob_entry else None
        glob_score = glob_entry[1] if glob_entry else None
        agrees_glob = (glob_gsm == best_gsm_z) if glob_gsm is not None else False

        pos_in_ncbi = pos_gsm is not None and pos_gsm in ncbi_totals
        pos_score_cpm = float(log_cpm_df.loc[a_col, pos_gsm]) if pos_in_ncbi else None
        pos_score_se = float(spear_expr_df.loc[a_col, pos_gsm]) if pos_in_ncbi else None
        pos_score_z = float(zscore_df.loc[a_col, pos_gsm]) if pos_in_ncbi else None
        agrees_pos = (best_gsm_z == pos_gsm) if pos_gsm is not None else None

        auth_tot = int(author_totals[a_col])
        matched_ncbi_tot = int(ncbi_totals[best_gsm_z]) if best_gsm_z in ncbi_totals else None
        depth_anomaly = auth_tot < low_depth_threshold

        # Explicit evidence-based classification rules:
        # - Never promote undocumented author columns to "confirmed"
        # - Require clear sample-specific z-score separation (margin_z >= 0.05) AND
        #   multi-metric consensus (>= 4/6 including log_cpm >= 0.90 & zscore >= 0.65)
        if pos_gsm is not None and not pos_in_ncbi:
            if glob_gsm is None or not is_unique or best_score_z < 0.65 or margin_z < 0.05:
                cls: MappingConfidence = "unresolved"
                rationale = (
                    f"Proposed positional counterpart {pos_gsm} is absent from the NCBI matrix; "
                    f"best available NCBI column ({best_gsm_z}, zscore r={best_score_z:.4f}, "
                    f"log_cpm r={best_score_cpm:.4f}, margin_z={margin_z:.4f}) "
                    "cannot confirm identity."
                )
            else:
                cls = "ambiguous"
                rationale = (
                    f"Proposed positional counterpart {pos_gsm} is absent from NCBI, yet column "
                    f"shows separated similarity to {best_gsm_z} (zscore r={best_score_z:.4f})."
                )
        elif (
            best_score_cpm >= 0.90
            and best_score_z >= 0.65
            and margin_z >= 0.05
            and metrics_agreeing >= 4
            and is_unique
            and agrees_glob
        ):
            if pos_gsm is not None and not agrees_pos:
                cls = "contradicted"
                rationale = (
                    f"Multi-metric unique match ({metrics_agreeing}/6 metrics, "
                    f"zscore r={best_score_z:.4f}, margin_z={margin_z:.4f}) points to "
                    f"{best_gsm_z}, contradicting proposed positional GSM {pos_gsm}."
                )
            elif a_col in documented:
                cls = "confirmed"
                rationale = (
                    f"Directly documented in source metadata AND uniquely supported by "
                    f"{metrics_agreeing}/6 expression metrics (zscore r={best_score_z:.4f}, "
                    f"margin_z={margin_z:.4f})."
                )
            else:
                cls = "strongly_supported"
                rationale = (
                    f"Unique global 1:1 match ({metrics_agreeing}/6 metrics, "
                    f"log_cpm r={best_score_cpm:.4f}, zscore r={best_score_z:.4f}, "
                    f"margin_z={margin_z:.4f}); capped at strongly_supported because "
                    "author column ID is undocumented in GEO metadata."
                )
        elif best_score_cpm >= 0.80 or best_score_z >= 0.50:
            cls = "ambiguous"
            rationale = (
                f"Best candidate {best_gsm_z} (log_cpm r={best_score_cpm:.4f}, "
                f"zscore r={best_score_z:.4f}) fails strict separation/uniqueness/consensus gates "
                f"(margin_z={margin_z:.4f}, metrics_agree={metrics_agreeing}/6, "
                f"unique={is_unique}, global_match={agrees_glob})."
            )
        else:
            cls = "unresolved"
            rationale = (
                f"Best correlation (log_cpm r={best_score_cpm:.4f}, zscore r={best_score_z:.4f} "
                f"to {best_gsm_z}) below minimum threshold; sample identity cannot be established."
            )

        records.append(
            CandidateMatchRecord(
                author_column=a_col,
                author_column_index=idx + 1,
                proposed_positional_gsm=pos_gsm,
                proposed_positional_sample_title=pos_title,
                best_gsm_log_cpm=best_gsm_cpm,
                best_score_log_cpm=round(best_score_cpm, 6),
                second_best_gsm_log_cpm=second_gsm_cpm,
                second_best_score_log_cpm=round(second_score_cpm, 6)
                if not np.isnan(second_score_cpm)
                else 0.0,
                margin_log_cpm=round(margin_cpm, 6),
                best_gsm_pearson_raw=best_gsm_pr,
                best_score_pearson_raw=round(best_score_pr, 6),
                best_gsm_spearman_raw=best_gsm_sr,
                best_score_spearman_raw=round(best_score_sr, 6),
                best_gsm_pearson_log1p=best_gsm_l1p,
                best_score_pearson_log1p=round(best_score_l1p, 6),
                best_gsm_spearman_expressed=best_gsm_se,
                best_score_spearman_expressed=round(best_score_se, 6),
                second_best_score_spearman_expressed=round(second_score_se, 6)
                if not np.isnan(second_score_se)
                else 0.0,
                margin_spearman_expressed=round(margin_se, 6),
                best_gsm_zscore_log_cpm=best_gsm_z,
                best_score_zscore_log_cpm=round(best_score_z, 6),
                second_best_gsm_zscore_log_cpm=second_gsm_z,
                second_best_score_zscore_log_cpm=round(second_score_z, 6)
                if not np.isnan(second_score_z)
                else 0.0,
                margin_zscore_log_cpm=round(margin_z, 6),
                positional_score_log_cpm=round(pos_score_cpm, 6)
                if pos_score_cpm is not None
                else None,
                positional_score_spearman_expressed=round(pos_score_se, 6)
                if pos_score_se is not None
                else None,
                positional_score_zscore_log_cpm=round(pos_score_z, 6)
                if pos_score_z is not None
                else None,
                metrics_agreeing_with_best=metrics_agreeing,
                total_metrics_evaluated=6,
                is_best_unique_across_author_cols=is_unique,
                conflicts_with_author_cols=conflicts,
                global_assignment_gsm=glob_gsm,
                global_assignment_score_log_cpm=round(glob_score, 6)
                if glob_score is not None
                else None,
                agrees_with_positional=agrees_pos,
                agrees_with_global_assignment=agrees_glob,
                author_total_counts=auth_tot,
                matched_ncbi_total_counts=matched_ncbi_tot,
                count_depth_anomaly_flag=depth_anomaly,
                mapping_classification=cls,
                classification_rationale=rationale,
            )
        )

    return records, sim_matrices, n_expressed


def _annotate_opposite_strand_overlap(crosswalk_df: pd.DataFrame) -> pd.Series:
    """Flag genes whose genomic span overlaps at least one opposite-strand gene in annot."""
    flags = pd.Series(False, index=crosswalk_df.index)
    valid = crosswalk_df.dropna(subset=["chr_acc", "chr_start", "chr_stop"]).copy()
    for _chrom, grp in valid.groupby("chr_acc"):
        pos = grp[grp["orientation"] == "positive"]
        neg = grp[grp["orientation"] == "negative"]
        if pos.empty or neg.empty:
            continue
        pos_starts = pos["chr_start"].to_numpy(dtype=np.int64)
        pos_stops = pos["chr_stop"].to_numpy(dtype=np.int64)
        neg_starts = neg["chr_start"].to_numpy(dtype=np.int64)
        neg_stops = neg["chr_stop"].to_numpy(dtype=np.int64)

        # Broadcast interval overlap per chromosome (fast: <= ~2000 genes per chrom)
        overlap = (pos_starts[:, None] <= neg_stops[None, :]) & (
            pos_stops[:, None] >= neg_starts[None, :]
        )
        pos_has = overlap.any(axis=1)
        neg_has = overlap.any(axis=0)
        flags.loc[pos.index[pos_has]] = True
        flags.loc[neg.index[neg_has]] = True
    return flags


def _classify_chr_group(chr_acc: str) -> str:
    if chr_acc == "NC_012920.1":
        return "MT"
    if chr_acc.startswith("NC_000023"):
        return "chrX"
    if chr_acc.startswith("NC_000024"):
        return "chrY"
    if chr_acc.startswith("NC_"):
        return "autosome"
    return "unplaced_or_other"


def analyze_anomalous_columns(
    target_columns: list[str],
    author_df: pd.DataFrame,
    ncbi_df: pd.DataFrame,
    crosswalk_df: pd.DataFrame,
    match_records: list[CandidateMatchRecord],
    sim_matrices: dict[str, pd.DataFrame],
    inventory_rows: list[dict[str, str]],
) -> list[AnomalousColumnReport]:
    """Perform forensic per-sample ratio, zero-fraction, biotype, and strand-overlap audit."""
    inv_by_idx = {int(r["sample_index"]): r for r in inventory_rows}
    match_by_col = {m.author_column: m for m in match_records}

    cw = crosswalk_df.reset_index(drop=True).copy()
    cw["has_opposite_strand_overlap"] = _annotate_opposite_strand_overlap(cw)
    cw["chr_group"] = cw["chr_acc"].map(_classify_chr_group)

    author_shared_ids = cw["author_gene_id_raw"].tolist()
    ncbi_shared_ids = cw["ncbi_gene_id"].tolist()

    reports: list[AnomalousColumnReport] = []
    for col in target_columns:
        match = match_by_col[col]
        sample_idx = match.author_column_index
        inv = inv_by_idx[sample_idx]
        pos_gsm = inv["gsm_accession"]
        sra_spots = int(inv["sra_total_spots"]) if inv.get("sra_total_spots") else None

        a_all = author_df[col].to_numpy(dtype=np.int64)
        a_sh = author_df.loc[author_shared_ids, col].to_numpy(dtype=np.int64)
        a_tot_all = int(a_all.sum())
        a_tot_sh = int(a_sh.sum())
        a_nz_all = int((a_all > 0).sum())
        a_nz_sh = int((a_sh > 0).sum())

        # Choose NCBI column to compare against: matched if supported, else positional if present
        target_gsm: str | None = None
        if match.mapping_classification in {"confirmed", "strongly_supported", "contradicted"}:
            target_gsm = match.best_gsm_log_cpm
        elif pos_gsm in ncbi_df.columns:
            target_gsm = pos_gsm

        notes: list[str] = []
        if target_gsm is None or target_gsm not in ncbi_df.columns:
            notes.append(
                f"No corresponding NCBI GSM column exists ({pos_gsm} is omitted from NCBI "
                "GRCh38.p13 count matrix)."
            )
            reports.append(
                AnomalousColumnReport(
                    author_column=col,
                    sample_index=sample_idx,
                    proposed_positional_gsm=pos_gsm,
                    proposed_sample_title=inv["sample_title"],
                    lesion_code=inv["lesion_code"],
                    geo_donor_id=inv["geo_donor_id"],
                    sra_run=inv.get("sra_run"),
                    sra_total_spots=sra_spots,
                    matched_gsm=None,
                    mapping_classification=match.mapping_classification,
                    author_total_counts_all_genes=a_tot_all,
                    author_total_counts_shared_genes=a_tot_sh,
                    author_nonzero_all_genes=a_nz_all,
                    author_nonzero_shared_genes=a_nz_sh,
                    notes=notes,
                )
            )
            continue

        n_all = ncbi_df[target_gsm].to_numpy(dtype=np.int64)
        n_sh = ncbi_df.loc[ncbi_shared_ids, target_gsm].to_numpy(dtype=np.int64)
        n_tot_all = int(n_all.sum())
        n_tot_sh = int(n_sh.sum())
        n_nz_all = int((n_all > 0).sum())
        n_nz_sh = int((n_sh > 0).sum())

        ratio_all = a_tot_all / n_tot_all if n_tot_all > 0 else None
        ratio_sh = a_tot_sh / n_tot_sh if n_tot_sh > 0 else None

        mask_ge10 = n_sh >= 10
        ratios_ge10 = a_sh[mask_ge10] / n_sh[mask_ge10]
        quantiles = {
            "p10": round(float(np.quantile(ratios_ge10, 0.10)), 6),
            "p25": round(float(np.quantile(ratios_ge10, 0.25)), 6),
            "median": round(float(np.quantile(ratios_ge10, 0.50)), 6),
            "p75": round(float(np.quantile(ratios_ge10, 0.75)), 6),
            "p90": round(float(np.quantile(ratios_ge10, 0.90)), 6),
            "frac_author_gt_ncbi": round(float((a_sh[mask_ge10] > n_sh[mask_ge10]).mean()), 6),
        }

        biotype_medians: dict[str, float | None] = {}
        for bt in ["protein-coding", "ncRNA", "pseudo", "snoRNA", "snRNA", "rRNA", "tRNA"]:
            bt_mask = mask_ge10 & (cw["gene_type"].to_numpy() == bt)
            if int(bt_mask.sum()) >= 5:
                biotype_medians[bt] = round(float(np.median(a_sh[bt_mask] / n_sh[bt_mask])), 6)

        chr_medians: dict[str, float | None] = {}
        for cg in ["autosome", "chrX", "chrY", "MT"]:
            cg_mask = mask_ge10 & (cw["chr_group"].to_numpy() == cg)
            if int(cg_mask.sum()) >= 5:
                chr_medians[cg] = round(float(np.median(a_sh[cg_mask] / n_sh[cg_mask])), 6)

        ov_arr = cw["has_opposite_strand_overlap"].to_numpy()
        ov_mask = mask_ge10 & ov_arr
        iso_mask = mask_ge10 & (~ov_arr)
        ov_ratios: dict[str, float | None] = {
            "opposite_strand_overlapping_genes_median_ratio": round(
                float(np.median(a_sh[ov_mask] / n_sh[ov_mask])), 6
            )
            if int(ov_mask.sum()) >= 10
            else None,
            "isolated_non_overlapping_genes_median_ratio": round(
                float(np.median(a_sh[iso_mask] / n_sh[iso_mask])), 6
            )
            if int(iso_mask.sum()) >= 10
            else None,
            "n_overlapping_ncbi_ge10": float(int(ov_mask.sum())),
            "n_isolated_ncbi_ge10": float(int(iso_mask.sum())),
        }

        reports.append(
            AnomalousColumnReport(
                author_column=col,
                sample_index=sample_idx,
                proposed_positional_gsm=pos_gsm,
                proposed_sample_title=inv["sample_title"],
                lesion_code=inv["lesion_code"],
                geo_donor_id=inv["geo_donor_id"],
                sra_run=inv.get("sra_run"),
                sra_total_spots=sra_spots,
                matched_gsm=target_gsm,
                mapping_classification=match.mapping_classification,
                author_total_counts_all_genes=a_tot_all,
                author_total_counts_shared_genes=a_tot_sh,
                ncbi_total_counts_all_genes=n_tot_all,
                ncbi_total_counts_shared_genes=n_tot_sh,
                ratio_all_genes=round(ratio_all, 6) if ratio_all is not None else None,
                ratio_shared_genes=round(ratio_sh, 6) if ratio_sh is not None else None,
                author_nonzero_all_genes=a_nz_all,
                author_nonzero_shared_genes=a_nz_sh,
                ncbi_nonzero_all_genes=n_nz_all,
                ncbi_nonzero_shared_genes=n_nz_sh,
                corr_pearson_raw=round(float(sim_matrices["pearson_raw"].loc[col, target_gsm]), 6),
                corr_spearman_raw=round(
                    float(sim_matrices["spearman_raw"].loc[col, target_gsm]), 6
                ),
                corr_pearson_log1p=round(
                    float(sim_matrices["pearson_log1p"].loc[col, target_gsm]), 6
                ),
                corr_pearson_log_cpm=round(
                    float(sim_matrices["pearson_log_cpm"].loc[col, target_gsm]), 6
                ),
                corr_spearman_expressed=round(
                    float(sim_matrices["spearman_expressed"].loc[col, target_gsm]), 6
                ),
                gene_ratio_quantiles_ncbi_ge10=quantiles,
                frac_shared_zero_in_author=round(float((a_sh == 0).mean()), 6),
                frac_shared_zero_in_ncbi=round(float((n_sh == 0).mean()), 6),
                frac_shared_zero_in_either=round(float(((a_sh == 0) | (n_sh == 0)).mean()), 6),
                frac_ncbi_ge10_zero_in_author=round(float((a_sh[mask_ge10] == 0).mean()), 6),
                biotype_median_ratios=biotype_medians,
                chromosome_group_median_ratios=chr_medians,
                overlap_vs_isolated_median_ratio=ov_ratios,
                notes=notes,
            )
        )

    return reports


def build_matrix_profile(
    label: str,
    local_relative_path: str,
    df: pd.DataFrame,
    *,
    gene_id_system: str,
    sample_id_system: str,
    missing_inventory_samples: list[str],
) -> MatrixStructuralProfile:
    """Compute standardized structural summary metrics for a count matrix."""
    arr = df.to_numpy()
    lib_sizes = arr.sum(axis=0)
    nz_per_sample = (arr > 0).sum(axis=0)
    zero_rows = int((arr.sum(axis=1) == 0).sum())
    zero_cols = int((lib_sizes == 0).sum())
    is_int_non_neg = bool(np.issubdtype(arr.dtype, np.integer) and int(arr.min()) >= 0) or bool(
        np.all(arr >= 0) and np.all(np.floor(arr) == arr)
    )

    return MatrixStructuralProfile(
        label=label,
        local_relative_path=local_relative_path,
        n_genes=int(df.shape[0]),
        n_samples=int(df.shape[1]),
        gene_id_system=gene_id_system,
        sample_id_system=sample_id_system,
        duplicate_gene_ids=int(df.index.duplicated().sum()),
        duplicate_sample_ids=int(df.columns.duplicated().sum()),
        all_non_negative_integers=is_int_non_neg,
        min_value=int(arr.min()),
        max_value=int(arr.max()),
        zero_count_rows=zero_rows,
        zero_count_columns=zero_cols,
        library_size_min=int(lib_sizes.min()),
        library_size_median=float(np.median(lib_sizes)),
        library_size_max=int(lib_sizes.max()),
        nonzero_genes_min=int(nz_per_sample.min()),
        nonzero_genes_median=float(np.median(nz_per_sample)),
        nonzero_genes_max=int(nz_per_sample.max()),
        samples_under_1m_counts=int((lib_sizes < 1_000_000).sum()),
        missing_inventory_samples=missing_inventory_samples,
    )


def compute_descriptive_pca_and_boundary_qc(
    counts_df: pd.DataFrame,
    sample_meta: pd.DataFrame,
    *,
    sample_id_col: str,
    top_n_hvgs: int = 2000,
) -> dict[str, Any]:
    """Compute strictly descriptive log2-CPM PCA and Sample_1..63 vs 64..98 boundary metrics.

    Preserves original source sample ordering; applies zero batch correction or filtering.
    """
    ordered_ids = list(counts_df.columns)
    meta = sample_meta.set_index(sample_id_col).loc[ordered_ids].reset_index()

    arr = counts_df.to_numpy(dtype=np.float64)
    lib_sizes = arr.sum(axis=0)
    nz_genes = (arr > 0).sum(axis=0)

    log_cpm = _log2_cpm(arr)
    # Keep expressed genes (nonzero in >=20% of samples) and pick top variable genes for PCA
    expr_mask = (arr >= 10).sum(axis=1) >= max(2, int(np.ceil(arr.shape[1] * 0.2)))
    if int(expr_mask.sum()) < 20:
        expr_mask = arr.var(axis=1) > 0
    sub = log_cpm[expr_mask]
    gene_vars = sub.var(axis=1)
    k = min(top_n_hvgs, sub.shape[0])
    top_idx = np.argsort(gene_vars)[::-1][:k]
    x = sub[top_idx].T  # shape: (n_samples, k)
    x_centered = x - x.mean(axis=0, keepdims=True)
    u, s, _vt = np.linalg.svd(x_centered, full_matrices=False)
    total_var = float(np.sum(s**2))
    n_pcs = min(5, len(s))
    pc_scores = u[:, :n_pcs] * s[:n_pcs]
    var_explained = [round(float((s[i] ** 2) / total_var), 6) for i in range(n_pcs)]

    sample_indices = meta["sample_index"].astype(int).to_numpy()
    is_wave2 = (sample_indices >= 64).astype(int)
    log_lib = np.log10(np.maximum(lib_sizes, 1.0))

    pc_associations: list[dict[str, Any]] = []
    for i in range(n_pcs):
        pc = pc_scores[:, i]
        if np.std(is_wave2) > 0 and np.std(pc) > 0:
            r_wave, p_wave = stats.pointbiserialr(is_wave2, pc)
        else:
            r_wave, p_wave = 0.0, 1.0
        if np.std(log_lib) > 0 and np.std(pc) > 0:
            r_lib, p_lib = stats.spearmanr(log_lib, pc)
        else:
            r_lib, p_lib = 0.0, 1.0
        if np.std(nz_genes) > 0 and np.std(pc) > 0:
            r_nz, _p_nz = stats.spearmanr(nz_genes, pc)
        else:
            r_nz = 0.0
        # Descriptive eta-squared (variance fraction explained by donor or lesion_code)
        ss_tot = float(np.sum((pc - pc.mean()) ** 2))
        eta_donor = 0.0
        eta_lesion = 0.0
        if ss_tot > 0:
            for _d, grp in pd.Series(pc).groupby(meta["geo_donor_id"]):
                eta_donor += len(grp) * float((grp.mean() - pc.mean()) ** 2) / ss_tot
            for _l, grp in pd.Series(pc).groupby(meta["lesion_code"]):
                eta_lesion += len(grp) * float((grp.mean() - pc.mean()) ** 2) / ss_tot
        pc_associations.append(
            {
                "pc": f"PC{i + 1}",
                "variance_explained": var_explained[i],
                "pointbiserial_r_wave64_98": round(float(r_wave), 4),
                "pointbiserial_p_wave64_98": float(f"{p_wave:.3e}"),
                "spearman_r_log10_libsize": round(float(r_lib), 4),
                "spearman_p_log10_libsize": float(f"{p_lib:.3e}"),
                "spearman_r_nonzero_genes": round(float(r_nz), 4),
                "eta2_geo_donor_id": round(float(eta_donor), 4),
                "eta2_lesion_code": round(float(eta_lesion), 4),
            }
        )

    # Sentinel coordinates (MS5_Sample_94, MS10_Sample_7) & wave summaries
    sample_table: list[dict[str, Any]] = []
    sentinels: dict[str, dict[str, Any]] = {}
    for row_i, sid in enumerate(ordered_ids):
        rec = {
            "sample_id": sid,
            "sample_index": int(meta.loc[row_i, "sample_index"]),
            "sample_title": str(meta.loc[row_i, "sample_title"]),
            "geo_donor_id": str(meta.loc[row_i, "geo_donor_id"]),
            "lesion_code": str(meta.loc[row_i, "lesion_code"]),
            "index_wave": "Sample_1..63"
            if int(meta.loc[row_i, "sample_index"]) <= 63
            else "Sample_64..98",
            "library_size": int(lib_sizes[row_i]),
            "nonzero_genes": int(nz_genes[row_i]),
            **{f"PC{j + 1}": round(float(pc_scores[row_i, j]), 4) for j in range(n_pcs)},
        }
        sample_table.append(rec)
        if rec["sample_title"] in {"MS5_Sample_94", "MS10_Sample_7"}:
            sentinels[rec["sample_title"]] = rec

    # Compare wave 1..63 vs 64..98 library sizes and PC1 medians
    w1_mask = sample_indices <= 63
    w2_mask = sample_indices >= 64
    wave_summary = {
        "Sample_1..63": {
            "n_samples": int(w1_mask.sum()),
            "median_library_size": float(np.median(lib_sizes[w1_mask])) if w1_mask.any() else None,
            "median_nonzero_genes": float(np.median(nz_genes[w1_mask])) if w1_mask.any() else None,
            "median_PC1": round(float(np.median(pc_scores[w1_mask, 0])), 4)
            if w1_mask.any()
            else None,
            "median_PC2": round(float(np.median(pc_scores[w1_mask, 1])), 4)
            if w1_mask.any() and n_pcs > 1
            else None,
        },
        "Sample_64..98": {
            "n_samples": int(w2_mask.sum()),
            "median_library_size": float(np.median(lib_sizes[w2_mask])) if w2_mask.any() else None,
            "median_nonzero_genes": float(np.median(nz_genes[w2_mask])) if w2_mask.any() else None,
            "median_PC1": round(float(np.median(pc_scores[w2_mask, 0])), 4)
            if w2_mask.any()
            else None,
            "median_PC2": round(float(np.median(pc_scores[w2_mask, 1])), 4)
            if w2_mask.any() and n_pcs > 1
            else None,
        },
    }

    return {
        "n_samples": len(ordered_ids),
        "n_expressed_genes": int(expr_mask.sum()),
        "n_hvgs_used": k,
        "pc_associations": pc_associations,
        "wave_summary": wave_summary,
        "sentinels": sentinels,
        "sample_qc_table": sample_table,
    }


def load_sample_inventory(path: Path) -> list[dict[str, str]]:
    """Read BIO-003 sample inventory CSV without altering it."""
    with path.open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def compute_rrna_and_biotype_profile(
    ncbi_df: pd.DataFrame,
    annot_df: pd.DataFrame,
    inv_df: pd.DataFrame,
) -> tuple[dict[str, Any], pd.DataFrame]:
    """Quantify per-sample NCBI rRNA and protein-coding read fractions and wave distributions."""
    annot = annot_df.copy()
    annot["GeneID"] = annot["GeneID"].astype(str).str.strip()
    annot = annot.set_index("GeneID")
    gt = annot.reindex(ncbi_df.index)["GeneType"].fillna("unknown")

    rrna_ids = gt[gt == "rRNA"].index
    pc_ids = gt[gt == "protein-coding"].index
    nc_ids = gt[gt == "ncRNA"].index

    totals = ncbi_df.sum(axis=0)
    rrna_counts = ncbi_df.loc[rrna_ids].sum(axis=0)
    pc_counts = ncbi_df.loc[pc_ids].sum(axis=0)
    nc_counts = ncbi_df.loc[nc_ids].sum(axis=0)

    rows: list[dict[str, Any]] = []
    for r in inv_df.itertuples():
        gsm = str(r.gsm_accession)
        if gsm not in ncbi_df.columns:
            continue
        tot = int(totals[gsm])
        rrna_c = int(rrna_counts[gsm])
        pc_c = int(pc_counts[gsm])
        nc_c = int(nc_counts[gsm])
        idx = int(r.sample_index)
        rows.append(
            {
                "sample_index": idx,
                "gsm_accession": gsm,
                "sample_title": str(r.sample_title),
                "geo_donor_id": str(r.geo_donor_id),
                "lesion_code": str(r.lesion_code),
                "index_wave": "Sample_1..63" if idx <= 63 else "Sample_64..98",
                "ncbi_total_counts": tot,
                "ncbi_rrna_counts": rrna_c,
                "ncbi_non_rrna_counts": tot - rrna_c,
                "ncbi_protein_coding_counts": pc_c,
                "ncbi_ncrna_counts": nc_c,
                "rrna_pct": round(100.0 * rrna_c / tot, 4) if tot > 0 else 0.0,
                "protein_coding_pct": round(100.0 * pc_c / tot, 4) if tot > 0 else 0.0,
            }
        )

    profile_df = pd.DataFrame(rows)
    w1 = profile_df[profile_df["index_wave"] == "Sample_1..63"]["rrna_pct"]
    w2 = profile_df[profile_df["index_wave"] == "Sample_64..98"]["rrna_pct"]
    u_stat, u_p = stats.mannwhitneyu(w1, w2, alternative="two-sided")

    lesion_summary: dict[str, dict[str, float | int]] = {}
    for lesion, grp in profile_df.groupby("lesion_code"):
        lesion_summary[str(lesion)] = {
            "n_samples": int(len(grp)),
            "median_rrna_pct": round(float(grp["rrna_pct"].median()), 2),
            "mean_rrna_pct": round(float(grp["rrna_pct"].mean()), 2),
            "max_rrna_pct": round(float(grp["rrna_pct"].max()), 2),
            "n_over_50pct_rrna": int((grp["rrna_pct"] > 50.0).sum()),
            "n_over_90pct_rrna": int((grp["rrna_pct"] > 90.0).sum()),
        }

    summary = {
        "n_ncbi_samples": int(len(profile_df)),
        "n_rrna_gene_ids": int(len(rrna_ids)),
        "samples_over_50pct_rrna": int((profile_df["rrna_pct"] > 50.0).sum()),
        "samples_over_80pct_rrna": int((profile_df["rrna_pct"] > 80.0).sum()),
        "samples_over_90pct_rrna": int((profile_df["rrna_pct"] > 90.0).sum()),
        "wave_1_63_median_rrna_pct": round(float(w1.median()), 2),
        "wave_64_98_median_rrna_pct": round(float(w2.median()), 2),
        "wave_mannwhitney_u": round(float(u_stat), 2),
        "wave_mannwhitney_p": float(f"{u_p:.3e}"),
        "lesion_rrna_summary": lesion_summary,
    }
    return summary, profile_df


def compute_sex_and_duplicate_qc(
    author_df: pd.DataFrame,
    ncbi_df: pd.DataFrame,
    crosswalk_df: pd.DataFrame,
    inv_df: pd.DataFrame,
    expected_donor_sex: dict[str, str],
) -> dict[str, Any]:
    """Audit sex-chromosome marker expression consistency and within-NCBI near-duplicate pairs."""
    sex_symbols = ["XIST", "UTY", "DDX3Y", "KDM5D", "RPS4Y1"]
    sex_cw = crosswalk_df[crosswalk_df["symbol"].isin(sex_symbols)].set_index("symbol")

    discordant_records: list[dict[str, Any]] = []
    donor_sex_counts: dict[str, dict[str, int]] = defaultdict(lambda: {"M": 0, "F": 0})
    author_mismatches = 0
    ncbi_mismatches = 0

    for r in inv_df.itertuples():
        idx = int(r.sample_index)
        g58 = f"G58-{idx}"
        gsm = str(r.gsm_accession)
        donor = str(r.geo_donor_id)
        exp_sex = expected_donor_sex[donor]

        a_xist = int(author_df.loc[sex_cw.loc["XIST", "author_gene_id_raw"], g58])
        a_y = sum(
            int(author_df.loc[sex_cw.loc[g, "author_gene_id_raw"], g58])
            for g in ["UTY", "DDX3Y", "KDM5D", "RPS4Y1"]
        )
        a_sex = "M" if a_y > a_xist else "F"
        donor_sex_counts[donor][a_sex] += 1

        n_xist: int | None = None
        n_y: int | None = None
        n_sex: str | None = None
        if gsm in ncbi_df.columns:
            n_xist = int(ncbi_df.loc[sex_cw.loc["XIST", "ncbi_gene_id"], gsm])
            n_y = sum(
                int(ncbi_df.loc[sex_cw.loc[g, "ncbi_gene_id"], gsm])
                for g in ["UTY", "DDX3Y", "KDM5D", "RPS4Y1"]
            )
            n_sex = "M" if n_y > n_xist else "F"
            if n_sex != exp_sex:
                ncbi_mismatches += 1

        if a_sex != exp_sex:
            author_mismatches += 1
            discordant_records.append(
                {
                    "sample_index": idx,
                    "author_column": g58,
                    "gsm_accession": gsm,
                    "sample_title": str(r.sample_title),
                    "geo_donor_id": donor,
                    "lesion_code": str(r.lesion_code),
                    "published_donor_sex": exp_sex,
                    "author_xist": a_xist,
                    "author_y_sum": a_y,
                    "author_inferred_sex": a_sex,
                    "ncbi_xist": n_xist,
                    "ncbi_y_sum": n_y,
                    "ncbi_inferred_sex": n_sex,
                }
            )

    # Within-NCBI near-duplicate detection on gene-centered log2-CPM across expressed shared genes
    n_sh = ncbi_df.loc[crosswalk_df["ncbi_gene_id"].tolist()].to_numpy(dtype=np.float64)
    expr_mask = (n_sh >= 10).sum(axis=1) >= max(1, int(np.ceil(n_sh.shape[1] * 0.5)))
    n_lc = _log2_cpm(n_sh)[expr_mask]
    n_std = n_lc.std(axis=1, keepdims=True)
    n_z = (n_lc - n_lc.mean(axis=1, keepdims=True)) / np.where(n_std > 0, n_std, 1.0)
    z_mat = _pearson_matrix(n_z, n_z)
    lc_mat = _pearson_matrix(n_lc, n_lc)

    inv_by_gsm = inv_df.set_index("gsm_accession")
    cols = list(ncbi_df.columns)
    high_sim_pairs: list[dict[str, Any]] = []
    for i in range(len(cols)):
        for j in range(i + 1, len(cols)):
            zr = float(z_mat[i, j])
            if zr >= 0.85:
                c1, c2 = cols[i], cols[j]
                r1, r2 = inv_by_gsm.loc[c1], inv_by_gsm.loc[c2]
                high_sim_pairs.append(
                    {
                        "gsm_1": c1,
                        "title_1": str(r1["sample_title"]),
                        "donor_1": str(r1["geo_donor_id"]),
                        "lesion_1": str(r1["lesion_code"]),
                        "gsm_2": c2,
                        "title_2": str(r2["sample_title"]),
                        "donor_2": str(r2["geo_donor_id"]),
                        "lesion_2": str(r2["lesion_code"]),
                        "same_labeled_donor": str(r1["geo_donor_id"]) == str(r2["geo_donor_id"]),
                        "zscore_log_cpm_r": round(zr, 5),
                        "uncentered_log_cpm_r": round(float(lc_mat[i, j]), 5),
                    }
                )
    high_sim_pairs.sort(key=lambda x: x["zscore_log_cpm_r"], reverse=True)

    return {
        "author_sex_mismatches": author_mismatches,
        "ncbi_sex_mismatches": ncbi_mismatches,
        "donor_inferred_sex_counts": dict(donor_sex_counts),
        "discordant_samples": discordant_records,
        "within_ncbi_pairs_zscore_ge_085": high_sim_pairs,
    }
