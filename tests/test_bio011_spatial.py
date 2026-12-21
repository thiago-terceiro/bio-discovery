"""Offline synthetic unit and contract tests for BIO-011 spatial corroboration."""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from biodiscovery.bio011_spatial import (
    audit_and_aggregate_visium_slides,
    audit_program_gene_mapping,
    build_donor_reconciliation_table,
    build_ms377_block_sensitivity_matrices,
    classify_cross_modality_program,
    detect_chip_condition_confounding,
    extract_visium_raw_matrix_and_obs,
)


def _make_synthetic_visium_h5ad(
    path: Path,
    *,
    donor_seed: int,
    include_gm_ep: bool = True,
    duplicate_barcode: bool = False,
) -> None:
    rng = np.random.default_rng(donor_seed)
    niches = ["PPWM"] * 12 + ["LR"] * 12 + ["LC"] * 12
    if include_gm_ep:
        niches += ["GM"] * 6 + ["EP"] * 4
    n_obs = len(niches)
    genes = ["HLA-DQA1", "C1S", "C1R", "MBP", "CNP", "ERBB3", "MT-CO1", "RPLP0"]
    n_vars = len(genes)

    counts = rng.integers(80, 140, size=(n_obs, n_vars), dtype=np.int64)
    # Enrich immune genes in LR and deplete myelin genes in LC
    for idx, n in enumerate(niches):
        if n == "LR":
            counts[idx, 0:3] += 300
        elif n == "LC":
            counts[idx, 3:6] = np.maximum(5, counts[idx, 3:6] - 60)

    barcodes = [f"BARCODE_{i:03d}" for i in range(n_obs)]
    if duplicate_barcode:
        barcodes[1] = barcodes[0]

    obs = pd.DataFrame({"niches": niches}, index=barcodes)
    var = pd.DataFrame(
        {"gene_ids": [f"ENSG{i:011d}" for i in range(n_vars)]},
        index=genes,
    )
    coords = np.column_stack(
        [np.arange(n_obs, dtype=float) * 10.0, np.arange(n_obs, dtype=float) * 5.0]
    )
    adata = ad.AnnData(
        X=sparse.csr_matrix(counts),
        obs=obs,
        var=var,
        obsm={"spatial": coords},
    )
    adata.write_h5ad(path)


def test_donor_overlap_co96_exclusion_and_chip_confounding() -> None:
    g279 = pd.DataFrame(
        [
            {
                "gsm_accession": "GSM1",
                "sample_code": "CO40",
                "paper_sample_id": "CO2",
                "ukmstb_donor_id": "PDCO40",
                "ukmstb_block_id": "A1B2",
                "visium_slide_id": "V10S21-343",
                "visium_capture_area": "B1",
                "visium_batch_table_s2": 1,
                "condition_geo": "Control",
                "lesion_type_geo": "Control",
                "sex_geo": "Female",
                "age_geo": 61,
                "rin_table_s2": 7.8,
                "pmi_hrs_meta_csv": 15.0,
                "gse138614_overlap_status": "confirmed_overlap_GSE138614_C5_PDC40",
            },
            {
                "gsm_accession": "GSM2",
                "sample_code": "CO96",
                "paper_sample_id": "CO7",
                "ukmstb_donor_id": "CO96",
                "ukmstb_block_id": "A3C3",
                "visium_slide_id": "V10S21-344",
                "visium_capture_area": "A1",
                "visium_batch_table_s2": 1,
                "condition_geo": "Control",
                "lesion_type_geo": "Control",
                "sex_geo": "Female",
                "age_geo": 68,
                "rin_table_s2": 7.7,
                "pmi_hrs_meta_csv": np.nan,
                "gse138614_overlap_status": "no_overlap",
            },
            {
                "gsm_accession": "GSM3",
                "sample_code": "MS377T",
                "paper_sample_id": "MS5",
                "ukmstb_donor_id": "MS377",
                "ukmstb_block_id": "A2D4",
                "visium_slide_id": "V10S21-345",
                "visium_capture_area": "C1",
                "visium_batch_table_s2": 1,
                "condition_geo": "MS",
                "lesion_type_geo": "Chronic Active",
                "sex_geo": "Female",
                "age_geo": 50,
                "rin_table_s2": 6.5,
                "pmi_hrs_meta_csv": 22.0,
                "gse138614_overlap_status": "no_overlap",
            },
            {
                "gsm_accession": "GSM4",
                "sample_code": "MS497I",
                "paper_sample_id": "MS9",
                "ukmstb_donor_id": "MS497",
                "ukmstb_block_id": "A3C2",
                "visium_slide_id": "V10U24-086",
                "visium_capture_area": "C1",
                "visium_batch_table_s2": 1,
                "condition_geo": "MS",
                "lesion_type_geo": "Chronic Inactive",
                "sex_geo": "Female",
                "age_geo": 60,
                "rin_table_s2": 6.1,
                "pmi_hrs_meta_csv": 26.0,
                "gse138614_overlap_status": "no_overlap",
            },
            {
                "gsm_accession": "GSM5",
                "sample_code": "MS549H",
                "paper_sample_id": "MS11",
                "ukmstb_donor_id": "MS549",
                "ukmstb_block_id": "P2D5",
                "visium_slide_id": "V10U24-086",
                "visium_capture_area": "B1",
                "visium_batch_table_s2": 1,
                "condition_geo": "MS",
                "lesion_type_geo": "Chronic Inactive",
                "sex_geo": "Male",
                "age_geo": 50,
                "rin_table_s2": 8.0,
                "pmi_hrs_meta_csv": 8.0,
                "gse138614_overlap_status": "confirmed_overlap_GSE138614_MS7_MS549",
            },
        ]
    )
    g138 = pd.DataFrame(
        [
            {"donor_id": "C5", "bank_donor_id": "PDC40"},
            {"donor_id": "MS7", "bank_donor_id": "MS549"},
        ]
    )
    rec = build_donor_reconciliation_table(g279, g138)
    idx = rec.set_index("sample_code")
    assert bool(idx.loc["CO40", "overlaps_gse138614"]) is True
    assert bool(idx.loc["CO40", "eligible_primary_spatial_corroboration"]) is False
    assert idx.loc["CO96", "cohort_governance_role"] == "excluded_parkinsons_control_violation"
    assert bool(idx.loc["MS549H", "eligible_primary_spatial_corroboration"]) is False
    assert bool(idx.loc["MS377T", "eligible_primary_spatial_corroboration"]) is True

    conf = detect_chip_condition_confounding(rec)
    assert conf["msci_complete_chip_collinearity"] is True
    assert conf["ca_vs_ci_interdonor_estimable"] is False
    assert conf["msci_non_overlapping_donors"] == ["MS497"]


def test_hierarchical_aggregation_gm_ep_filtering_and_duplicate_guard(tmp_path: Path) -> None:
    # Build two slides for MS377 across two blocks (A2D2 + A2D4) and two slides for MS497 same block
    s_paths = {
        "MS377N": tmp_path / "MS377N.h5ad",
        "MS377T": tmp_path / "MS377T.h5ad",
        "MS497I": tmp_path / "MS497I.h5ad",
        "MS497T": tmp_path / "MS497T.h5ad",
        "BAD": tmp_path / "BAD.h5ad",
    }
    _make_synthetic_visium_h5ad(s_paths["MS377N"], donor_seed=1)
    _make_synthetic_visium_h5ad(s_paths["MS377T"], donor_seed=2)
    _make_synthetic_visium_h5ad(s_paths["MS497I"], donor_seed=3)
    _make_synthetic_visium_h5ad(s_paths["MS497T"], donor_seed=4)
    _make_synthetic_visium_h5ad(s_paths["BAD"], donor_seed=5, duplicate_barcode=True)

    with pytest.raises(ValueError, match="Duplicate spot barcodes"):
        extract_visium_raw_matrix_and_obs(ad.read_h5ad(s_paths["BAD"]), "BAD")

    rec_df = pd.DataFrame(
        [
            {
                "sample_code": "MS377N",
                "gsm_accession": "GSM1",
                "spatial_donor_id": "MS377",
                "block_id": "A2D2",
                "visium_slide_id": "C1",
                "visium_batch_table_s2": 3,
                "condition": "MS",
                "lesion_classification": "Chronic Active",
                "overlaps_gse138614": False,
                "eligible_primary_spatial_corroboration": True,
            },
            {
                "sample_code": "MS377T",
                "gsm_accession": "GSM2",
                "spatial_donor_id": "MS377",
                "block_id": "A2D4",
                "visium_slide_id": "C2",
                "visium_batch_table_s2": 1,
                "condition": "MS",
                "lesion_classification": "Chronic Active",
                "overlaps_gse138614": False,
                "eligible_primary_spatial_corroboration": True,
            },
            {
                "sample_code": "MS497I",
                "gsm_accession": "GSM3",
                "spatial_donor_id": "MS497",
                "block_id": "A3C2",
                "visium_slide_id": "C3",
                "visium_batch_table_s2": 1,
                "condition": "MS",
                "lesion_classification": "Chronic Inactive",
                "overlaps_gse138614": False,
                "eligible_primary_spatial_corroboration": True,
            },
            {
                "sample_code": "MS497T",
                "gsm_accession": "GSM4",
                "spatial_donor_id": "MS497",
                "block_id": "A3C2",
                "visium_slide_id": "C3",
                "visium_batch_table_s2": 1,
                "condition": "MS",
                "lesion_classification": "Chronic Inactive",
                "overlaps_gse138614": False,
                "eligible_primary_spatial_corroboration": True,
            },
        ]
    )
    agg = audit_and_aggregate_visium_slides(
        rec_df,
        s_paths,
        min_umis_per_spot=50,
        min_genes_per_spot=5,
        max_mt_pct=50.0,
    )
    sm = agg["slide_manifest_df"]
    assert (sm["excluded_gm_spots"] == 6).all()
    assert (sm["excluded_ep_spots"] == 4).all()
    assert (sm["kept_wm_spots"] == 36).all()

    # Block x Niche collapses MS497I + MS497T into 1 block (3 niches) -> 9 rows
    assert len(agg["block_meta_df"]) == 9
    # Donor x Niche collapses MS377 A2D2 + A2D4 into 1 donor (3 niches) -> 6 rows
    assert len(agg["donor_meta_df"]) == 6

    sens = build_ms377_block_sensitivity_matrices(agg["block_counts_df"], agg["block_meta_df"])
    _, m_a2d2 = sens["MS377_A2D2_only"]
    assert set(m_a2d2[m_a2d2["donor_id"] == "MS377"]["block_ids"].tolist()) == {"A2D2"}


def test_gene_mapping_audit_and_cross_modality_classification() -> None:
    programs = {
        "P01_test": {
            "program_label": "Test",
            "bio010_direction": "Up",
            "genes": [
                {"symbol": "HLA-DQA1", "ensembl_gene_id": "ENSG00000196735"},
                {"symbol": "MISSING_NCRNA", "ensembl_gene_id": ""},
            ],
        }
    }
    audit_df, mapped = audit_program_gene_mapping(
        programs,
        spatial_symbols={"HLA-DQA1", "C1S"},
        spatial_ensembl={"HLA-DQA1": "ENSG00000196735", "C1S": "ENSG00000182326"},
    )
    assert audit_df.iloc[0]["n_measured_in_gse279181"] == 1
    assert audit_df.iloc[0]["n_missing"] == 1
    assert mapped["P01_test"] == ["HLA-DQA1"]

    tier1, _ = classify_cross_modality_program(
        "Up",
        {"NES": 2.1, "padj": 0.001},
        {"NES": 1.9, "padj": 0.01},
        {"n_donors": 6, "n_donors_expected_sign": 6},
        {"n_donors": 6, "n_donors_expected_sign": 5},
        6,
    )
    assert tier1 == "donor_consistent_spatial_support"

    tier2, _ = classify_cross_modality_program(
        "Up",
        {"NES": 2.1, "padj": 0.002},
        {"NES": -0.8, "padj": 0.60},
        {"n_donors": 6, "n_donors_expected_sign": 5},
        {"n_donors": 6, "n_donors_expected_sign": 2},
        6,
    )
    assert tier2 == "niche_specific_support"
