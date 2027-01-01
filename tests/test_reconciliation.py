"""Offline synthetic unit tests for BIO-008 forensic count-matrix reconciliation."""

from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

from biodiscovery.acquisition import AcquiredFileRecord, AcquisitionManifest, compute_sha256
from biodiscovery.reconciliation import (
    SourceFileProvenance,
    analyze_anomalous_columns,
    build_matrix_profile,
    build_provenance,
    compute_descriptive_pca_and_boundary_qc,
    compute_rrna_and_biotype_profile,
    compute_sex_and_duplicate_qc,
    compute_similarity_matrices,
    load_manifest_sources,
    match_author_to_ncbi_samples,
    reconcile_gene_identifiers,
)


def _synthetic_gene_fixture() -> tuple[list[str], list[str], pd.DataFrame]:
    """Create synthetic gene universe testing versions, PAR_Y, duplicates, and multi-locus rows."""
    author_ids = [
        "ENSG00000000001.4",  # clean 1:1
        "ENSG00000000002.9",  # clean 1:1
        "ENSG00000000002.9_PAR_Y",  # PAR_Y -> must NEVER merge with ENSG00000000002
        "ENSG00000000003.1",  # duplicate base in author -> must be excluded
        "ENSG00000000003.2",  # duplicate base in author -> must be excluded
        "ENSG00000000004.5",  # maps to ambiguous many-to-one NCBI Ensembl -> excluded
        "ENSG00000000005.1",  # author-only
    ]
    ncbi_ids = ["101", "102", "103", "104", "105", "106", "107"]
    annot_df = pd.DataFrame(
        {
            "GeneID": ncbi_ids,
            "Symbol": ["G1", "G2", "G3", "G4A", "G4B", "RRNA1", "NCBI_ONLY"],
            "GeneType": [
                "protein-coding",
                "ncRNA",
                "protein-coding",
                "protein-coding",
                "protein-coding",
                "rRNA",
                "protein-coding",
            ],
            "EnsemblGeneID": [
                "ENSG00000000001",
                "ENSG00000000002",
                "ENSG00000000003",
                "ENSG00000000004",
                "ENSG00000000004",  # many-to-one duplicate Ensembl in NCBI
                "",  # empty Ensembl (e.g. nuclear rRNA)
                "ENSG00000000099",  # ncbi-only
            ],
            "ChrAcc": ["NC_000001.11"] * 7,
            "ChrStart": ["100", "200;250", "300", "400", "500", "600", "700"],
            "ChrStop": ["190", "240;290", "390", "490", "590", "690", "790"],
            "Orientation": [
                "positive",
                "negative",
                "positive",
                "positive",
                "negative",
                "positive",
                "positive",
            ],
        }
    )
    return author_ids, ncbi_ids, annot_df


def test_gene_harmonization_versions_par_y_and_duplicates() -> None:
    """Verify strict 1:1 harmonization without merging PAR_Y or duplicate identifiers."""
    author_ids, ncbi_ids, annot_df = _synthetic_gene_fixture()
    summary, cw = reconcile_gene_identifiers(author_ids, ncbi_ids, annot_df)

    assert summary.author_total_rows == 7
    assert summary.author_par_y_rows == 1
    assert summary.author_duplicate_base_ensg_excluding_par_y == 1
    assert summary.ncbi_annot_empty_ensembl == 1
    assert summary.ncbi_annot_duplicate_ensembl_values == 1
    assert summary.ncbi_annot_rows_with_ambiguous_ensembl == 2
    assert summary.shared_strict_1to1_genes == 2
    assert summary.par_y_excluded_from_1to1 == 1
    assert set(cw["ensembl_gene_id_base"]) == {"ENSG00000000001", "ENSG00000000002"}
    # Multi-locus semicolon coordinate must parse as None rather than crashing or truncating
    g2_row = cw[cw["ensembl_gene_id_base"] == "ENSG00000000002"].iloc[0]
    assert pd.isna(g2_row["chr_start"])


def _synthetic_expression_pair(
    n_genes: int = 80,
    seed: int = 7,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Create paired synthetic author/NCBI matrices with distinct sample profiles."""
    rng = np.random.default_rng(seed)
    base_profile = rng.gamma(shape=2.0, scale=150.0, size=(n_genes, 1))
    # Five distinct samples with unique per-sample multipliers
    sample_factors = rng.lognormal(mean=0.0, sigma=0.7, size=(n_genes, 5))
    ncbi_counts = np.round(base_profile * sample_factors).astype(np.int64) + 5

    # Author counts mirror samples 0..4 with mild ~0.85 scaling + small Poisson-like noise,
    # EXCEPT sample 4 is missing from NCBI and sample 0/1/2/3 are present in NCBI.
    author_counts = np.round(
        ncbi_counts * 0.85 + rng.integers(0, 8, size=ncbi_counts.shape)
    ).astype(np.int64)
    # Add a 6th author column that is an extreme low-count profile for the missing GSM5
    missing_col = rng.integers(0, 5, size=(n_genes, 1), dtype=np.int64)
    author_mat = np.hstack([author_counts[:, :4], missing_col])
    ncbi_mat = ncbi_counts[:, :4]

    a_gene_ids = [f"ENSG{i:011d}.1" for i in range(1, n_genes + 1)]
    n_gene_ids = [str(1000 + i) for i in range(1, n_genes + 1)]

    author_df = pd.DataFrame(
        author_mat,
        index=a_gene_ids,
        columns=["G58-1", "G58-2", "G58-3", "G58-4", "G58-5"],
    )
    ncbi_df = pd.DataFrame(
        ncbi_mat,
        index=n_gene_ids,
        columns=["GSM1", "GSM2", "GSM3", "GSM4"],
    )
    cw = pd.DataFrame(
        {
            "author_gene_id_raw": a_gene_ids,
            "ensembl_gene_id_base": [g.split(".")[0] for g in a_gene_ids],
            "ncbi_gene_id": n_gene_ids,
            "symbol": [f"SYM{i}" for i in range(1, n_genes + 1)],
            "gene_type": ["protein-coding"] * (n_genes - 10) + ["ncRNA"] * 10,
            "chr_acc": ["NC_000001.11"] * n_genes,
            "chr_start": [i * 1000 for i in range(n_genes)],
            "chr_stop": [i * 1000 + 800 for i in range(n_genes)],
            "orientation": ["positive" if i % 2 == 0 else "negative" for i in range(n_genes)],
        }
    )
    return author_df, ncbi_df, cw


def test_matching_global_assignment_missing_sample_and_order_preservation() -> None:
    """Verify multi-metric matching, undocumented cap, missing-sample handling, and order."""
    author_df, ncbi_df, cw = _synthetic_expression_pair()
    pos_map = {
        "G58-1": ("GSM1", "D1_Sample_1"),
        "G58-2": ("GSM2", "D2_Sample_2"),
        "G58-3": ("GSM3", "D3_Sample_3"),
        "G58-4": ("GSM4", "D4_Sample_4"),
        "G58-5": ("GSM5", "D5_Sample_5"),
    }

    records, sim_mats, n_expr = match_author_to_ncbi_samples(
        author_df=author_df,
        ncbi_df=ncbi_df,
        crosswalk_df=cw,
        positional_map=pos_map,
        source_documented_columns={"G58-1"},  # Only G58-1 is documented
        low_depth_threshold=100,
    )

    assert n_expr == 80
    assert set(sim_mats.keys()) == {
        "pearson_raw",
        "spearman_raw",
        "pearson_log1p",
        "pearson_log_cpm",
        "spearman_expressed",
        "pearson_zscore_log_cpm",
    }
    # Original source column order must be preserved verbatim
    assert [r.author_column for r in records] == ["G58-1", "G58-2", "G58-3", "G58-4", "G58-5"]

    by_col = {r.author_column: r for r in records}
    # Documented column can reach confirmed; undocumented columns cap at strongly_supported
    assert by_col["G58-1"].mapping_classification == "confirmed"
    assert by_col["G58-2"].mapping_classification == "strongly_supported"
    assert by_col["G58-3"].mapping_classification == "strongly_supported"
    assert by_col["G58-4"].mapping_classification == "strongly_supported"
    # Missing GSM5 -> unresolved
    assert by_col["G58-5"].mapping_classification == "unresolved"
    assert by_col["G58-5"].global_assignment_gsm is None


def test_contradicted_swap_and_ambiguous_non_unique_matching() -> None:
    """Detect swapped columns as contradicted and near-duplicates as ambiguous/conflicted."""
    author_df, ncbi_df, cw = _synthetic_expression_pair()
    # Swap G58-1 and G58-2 expression profiles -> positional expectation contradicted!
    swapped = author_df.iloc[:, :4].copy()
    swapped["G58-1"] = author_df["G58-2"]
    swapped["G58-2"] = author_df["G58-1"]
    pos_map = {f"G58-{i}": (f"GSM{i}", f"D{i}_Sample_{i}") for i in range(1, 5)}

    swap_recs, _, _ = match_author_to_ncbi_samples(
        author_df=swapped,
        ncbi_df=ncbi_df,
        crosswalk_df=cw,
        positional_map=pos_map,
    )
    swap_by_col = {r.author_column: r for r in swap_recs}
    assert swap_by_col["G58-1"].best_gsm_zscore_log_cpm == "GSM2"
    assert swap_by_col["G58-1"].mapping_classification == "contradicted"
    assert swap_by_col["G58-2"].best_gsm_zscore_log_cpm == "GSM1"
    assert swap_by_col["G58-2"].mapping_classification == "contradicted"

    # Duplicate GSM1 into both G58-1 and G58-2 -> non-unique conflict & ambiguous classification
    dup_auth = author_df.iloc[:, :4].copy()
    dup_auth["G58-2"] = dup_auth["G58-1"].copy()
    dup_recs, _, _ = match_author_to_ncbi_samples(
        author_df=dup_auth,
        ncbi_df=ncbi_df,
        crosswalk_df=cw,
        positional_map=pos_map,
    )
    dup_by_col = {r.author_column: r for r in dup_recs}
    assert dup_by_col["G58-1"].is_best_unique_across_author_cols is False
    assert "G58-2" in dup_by_col["G58-1"].conflicts_with_author_cols
    assert dup_by_col["G58-1"].mapping_classification == "ambiguous"
    assert dup_by_col["G58-2"].mapping_classification == "ambiguous"


def test_anomaly_count_ratios_overlap_and_rrna_profile() -> None:
    """Verify per-sample ratio quantiles, strand-overlap comparison, and rRNA percentage audit."""
    author_df, ncbi_df, cw = _synthetic_expression_pair()
    # Create an overlapping opposite-strand gene pair on genes 0 and 1
    cw.loc[1, "chr_start"] = 200
    cw.loc[1, "chr_stop"] = 900
    cw.loc[1, "orientation"] = "negative"

    # Add synthetic rRNA rows to NCBI matrix to simulate 95% rRNA dominance in GSM1
    rrna_row = pd.DataFrame(
        [[500_000, 100, 100, 100]],
        index=["99999"],
        columns=ncbi_df.columns,
    )
    ncbi_with_rrna = pd.concat([ncbi_df, rrna_row])
    annot_df = pd.concat(
        [
            cw[["ncbi_gene_id", "symbol", "gene_type"]].rename(
                columns={"ncbi_gene_id": "GeneID", "symbol": "Symbol", "gene_type": "GeneType"}
            ),
            pd.DataFrame([{"GeneID": "99999", "Symbol": "RNA45SN5", "GeneType": "rRNA"}]),
        ],
        ignore_index=True,
    )
    inv_rows = [
        {
            "sample_index": str(i),
            "gsm_accession": f"GSM{i}",
            "sample_title": f"D{i}_Sample_{i}",
            "geo_donor_id": f"D{i}",
            "lesion_code": "WM" if i <= 2 else "AL",
            "sra_run": f"SRR{i}",
            "sra_total_spots": "1000000",
        }
        for i in range(1, 6)
    ]
    inv_df = pd.DataFrame(inv_rows)
    inv_df["sample_index"] = inv_df["sample_index"].astype(int)
    # Set indices 1..2 as wave1 and 64..65 as wave2 for Mann-Whitney wave test
    inv_wave = inv_df.iloc[:4].copy()
    inv_wave.loc[2, "sample_index"] = 64
    inv_wave.loc[3, "sample_index"] = 65

    rrna_summary, rrna_profile = compute_rrna_and_biotype_profile(
        ncbi_df=ncbi_with_rrna,
        annot_df=annot_df,
        inv_df=inv_wave,
    )
    assert rrna_summary["samples_over_90pct_rrna"] == 1
    assert rrna_profile.loc[rrna_profile["gsm_accession"] == "GSM1", "rrna_pct"].iloc[0] > 90.0

    pos_map = {f"G58-{i}": (f"GSM{i}", f"D{i}_Sample_{i}") for i in range(1, 6)}
    recs, sim_mats, _ = match_author_to_ncbi_samples(
        author_df=author_df,
        ncbi_df=ncbi_with_rrna,
        crosswalk_df=cw,
        positional_map=pos_map,
    )
    anom = analyze_anomalous_columns(
        target_columns=["G58-1", "G58-5"],
        author_df=author_df,
        ncbi_df=ncbi_with_rrna,
        crosswalk_df=cw,
        match_records=recs,
        sim_matrices=sim_mats,
        inventory_rows=inv_rows,
    )
    assert len(anom) == 2
    a1, a5 = anom[0], anom[1]
    assert a1.ratio_all_genes is not None and a1.ratio_all_genes < 0.1
    assert a1.ratio_shared_genes is not None and 0.75 <= a1.ratio_shared_genes <= 1.0
    assert a1.gene_ratio_quantiles_ncbi_ge10["median"] > 0.75
    assert a5.matched_gsm is None
    assert a5.mapping_classification == "unresolved"


def test_descriptive_pca_preserves_order_and_provenance_has_no_personal_paths(
    tmp_path: Path,
) -> None:
    """Verify descriptive QC order preservation, sex/duplicate audit, and clean provenance."""
    author_df, ncbi_df, cw = _synthetic_expression_pair()
    # Set first 5 symbols to sex markers and make GSM2 a near-duplicate of GSM1
    cw.loc[:4, "symbol"] = ["XIST", "UTY", "DDX3Y", "KDM5D", "RPS4Y1"]
    # GSM1 = Male (high Y, low XIST), GSM2 = Female labeled but expresses Male -> discordance!
    for df_obj, col_map in [(author_df, ["G58-1", "G58-2"]), (ncbi_df, ["GSM1", "GSM2"])]:
        id_col = "author_gene_id_raw" if df_obj is author_df else "ncbi_gene_id"
        df_obj.loc[cw.loc[0, id_col], col_map[0]] = 2
        df_obj.loc[cw.loc[1:4, id_col], col_map[0]] = 500
        df_obj.loc[cw.loc[0, id_col], col_map[1]] = 2
        df_obj.loc[cw.loc[1:4, id_col], col_map[1]] = 500
        # GSM3/GSM4 = Female
        for c in df_obj.columns[2:4]:
            df_obj.loc[cw.loc[0, id_col], c] = 500
            df_obj.loc[cw.loc[1:4, id_col], c] = 1

    inv_df = pd.DataFrame(
        [
            {
                "sample_index": 1,
                "gsm_accession": "GSM1",
                "sample_title": "MS1_Sample_1",
                "geo_donor_id": "MS1",
                "lesion_code": "WM",
            },
            {
                "sample_index": 2,
                "gsm_accession": "GSM2",
                "sample_title": "MS2_Sample_2",
                "geo_donor_id": "MS2",
                "lesion_code": "AL",
            },
            {
                "sample_index": 7,
                "gsm_accession": "GSM3",
                "sample_title": "MS10_Sample_7",
                "geo_donor_id": "MS10",
                "lesion_code": "RL",
            },
            {
                "sample_index": 94,
                "gsm_accession": "GSM4",
                "sample_title": "MS5_Sample_94",
                "geo_donor_id": "MS5",
                "lesion_code": "NAWM",
            },
        ]
    )
    sex_qc = compute_sex_and_duplicate_qc(
        author_df=author_df.iloc[:, :4],
        ncbi_df=ncbi_df,
        crosswalk_df=cw,
        inv_df=inv_df.assign(sample_index=[1, 2, 3, 4]),
        expected_donor_sex={"MS1": "M", "MS2": "F", "MS10": "F", "MS5": "F"},
    )
    assert sex_qc["author_sex_mismatches"] == 1
    assert sex_qc["ncbi_sex_mismatches"] == 1

    qc = compute_descriptive_pca_and_boundary_qc(
        counts_df=ncbi_df,
        sample_meta=inv_df,
        sample_id_col="gsm_accession",
        top_n_hvgs=40,
    )
    assert [row["sample_id"] for row in qc["sample_qc_table"]] == list(ncbi_df.columns)
    assert "MS10_Sample_7" in qc["sentinels"]
    assert "MS5_Sample_94" in qc["sentinels"]

    # Provenance & manifest loading check
    raw_file = tmp_path / "data/raw/synth.tsv"
    raw_file.parent.mkdir(parents=True, exist_ok=True)
    raw_file.write_text("GeneID\tGSM1\n1\t10\n", encoding="utf-8")
    digest = compute_sha256(raw_file)
    assert digest == hashlib.sha256(raw_file.read_bytes()).hexdigest()

    manifest = AcquisitionManifest(
        dataset_accession="GSE000001",
        generated_at_utc="2026-12-04T00:00:00Z",
        acquisition_software_version="biodiscovery/0.1.0",
        python_version="3.12.7",
        httpx_version="0.29.0",
        files=[
            AcquiredFileRecord(
                dataset_accession="GSE000001",
                source_repository="Synthetic",
                original_filename="synth.tsv",
                description="test",
                file_format="tsv",
                expected_role="test",
                essential=True,
                source_url="https://example.test/synth.tsv",
                local_relative_path="data/raw/synth.tsv",
                file_size_bytes=raw_file.stat().st_size,
                sha256=digest,
                published_checksum_status="not_published_by_source",
                acquisition_status="acquired",
            )
        ],
    )
    m_path = tmp_path / "manifest.json"
    m_path.write_text(manifest.model_dump_json(indent=2), encoding="utf-8")
    sources = load_manifest_sources(m_path, project_root=tmp_path)
    assert sources == [
        SourceFileProvenance(
            filename="synth.tsv",
            local_relative_path="data/raw/synth.tsv",
            sha256=digest,
        )
    ]
    prov = build_provenance("synthetic test", sources, limitations=["synthetic only"])
    assert prov.sources[0].sha256 == digest
    assert "C:\\Users" not in prov.model_dump_json()

    # Matrix structural profile & similarity helper smoke check
    prof = build_matrix_profile(
        label="Synthetic",
        local_relative_path="data/raw/synth.tsv",
        df=ncbi_df,
        gene_id_system="NCBI",
        sample_id_system="GSM",
        missing_inventory_samples=["GSM5"],
    )
    assert prof.n_genes == 80
    assert prof.n_samples == 4
    assert prof.missing_inventory_samples == ["GSM5"]
    sims, _ = compute_similarity_matrices(author_df.iloc[:, :4], ncbi_df)
    assert sims["pearson_log_cpm"].shape == (4, 4)
