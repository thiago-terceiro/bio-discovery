"""Offline synthetic unit tests for BIO-008.1 independent QC evidence & governance."""

from __future__ import annotations

import numpy as np
import pandas as pd

from biodiscovery.qc_governance import (
    audit_sex_markers_multigene,
    build_donor_audit_and_governance,
    classify_rrna_and_related_features,
    compute_expanded_rrna_qc_and_norm_stability,
    compute_matrix_comparability,
    investigate_near_duplicates,
)


def _make_synthetic_annotation_and_counts() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Build synthetic NCBI annotation, NCBI counts, and Author counts with known properties."""
    rows = [
        # Nuclear 45S/28S/18S, 5.8S, 5S, MT rRNA
        (
            "1001",
            "RNA45SN1",
            "rRNA",
            "active",
            "NC_000021.9",
            "8433222",
            "8446572",
            "",
            "RNA, 45S pre-ribosomal N1",
        ),
        (
            "1002",
            "RNA5-8SN1",
            "rRNA",
            "active",
            "NC_000021.9",
            "8439822",
            "8439978",
            "ENSG00000278189",
            "RNA, 5.8S ribosomal N1",
        ),
        (
            "1003",
            "RNA5S9",
            "rRNA",
            "active",
            "NC_000001.11",
            "228628146",
            "228628266",
            "ENSG00000201321",
            "RNA, 5S ribosomal 9",
        ),
        ("4550", "RNR2", "rRNA", "active", "NC_012920.1", "1671", "3229", "", "l-rRNA"),
        ("4549", "RNR1", "rRNA", "active", "NC_012920.1", "648", "1601", "", "s-rRNA"),
        # Discontinued overlapping chr21 rDNA + secondary non-rDNA duplicate
        (
            "112268284",
            "LOC112268284",
            "",
            "discontinued",
            "NC_000021.9",
            "8435000",
            "8440000",
            "",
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
            "replaced by ID 6029",
        ),
        # Active rRNA-processing protein-coding gene (still protein-coding, not rRNA)
        (
            "2001",
            "DIMT1",
            "protein-coding",
            "active",
            "NC_000005.10",
            "62300000",
            "62320000",
            "ENSG00000086189",
            "rRNA dimethyltransferase",
        ),
    ]
    # Add 30 active protein-coding genes
    for k in range(30):
        rows.append(
            (
                f"30{k:02d}",
                f"GENE{k}",
                "protein-coding",
                "active",
                "NC_000001.11",
                str(100000 + k * 5000),
                str(102000 + k * 5000),
                f"ENSG000001000{k:02d}",
                f"Synthetic gene {k}",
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
            "Description",
        ],
    )

    rng = np.random.default_rng(42)
    base_pc = rng.integers(800, 3000, size=31)  # DIMT1 + 30 GENE*

    # 5 samples in inventory; S5 is omitted from NCBI (simulating MS4_Sample_21)
    # S1: clean (~5% rRNA)
    # S2: catastrophic >90% rRNA + discontinued rDNA spillover
    # S3: 48% nuclear rRNA + 5% MT rRNA -> 53% annotated rRNA (>50% only when MT included)
    # S4: moderate clean (~10% rRNA)
    ncbi_data: dict[str, list[int]] = {}
    s1_pc = (base_pc * 20).astype(int)
    s2_pc = np.maximum(1, (base_pc * 1)).astype(int)  # severely depleted non-rRNA
    s3_pc = (base_pc * 15).astype(int)
    s4_pc = (base_pc * 25).astype(int)

    ncbi_data["GSM1"] = [40_000, 1_000, 10, 10_000, 2_000, 5_000, 10_000, *s1_pc.tolist()]
    ncbi_data["GSM2"] = [1_900_000, 10_000, 5, 20_000, 5_000, 100_000, 20_000, *s2_pc.tolist()]
    s3_non_rrna = int(s3_pc.sum()) + 5_000
    # Make nuclear ~48% and MT ~5% -> total annotated rRNA ~53%
    s3_nuc = int(s3_non_rrna * 1.02)
    s3_mt = int(s3_non_rrna * 0.11)
    ncbi_data["GSM3"] = [s3_nuc, 500, 5, s3_mt, 1_000, 1_000, 4_000, *s3_pc.tolist()]
    ncbi_data["GSM4"] = [120_000, 1_000, 10, 25_000, 5_000, 2_000, 15_000, *s4_pc.tolist()]

    ncbi_df = pd.DataFrame(ncbi_data, index=annot_df["GeneID"])

    # Author matrix has active protein-coding genes only (Ensembl versioned IDs) + S5 low-depth
    pc_annot = annot_df[annot_df["GeneType"] == "protein-coding"]
    author_idx = [f"{e}.1" for e in pc_annot["EnsemblGeneID"]]
    author_df = pd.DataFrame(
        {
            "G58-1": (s1_pc * 0.8).astype(int),
            "G58-2": (s2_pc * 0.7).astype(int),
            "G58-3": (s3_pc * 0.8).astype(int),
            "G58-4": (s4_pc * 0.8).astype(int),
            "G58-5": np.full(len(author_idx), 5, dtype=int),
        },
        index=author_idx,
    )
    return annot_df, ncbi_df, author_df


def test_classify_rrna_and_norm_stability_synthetic() -> None:
    """Expanded rRNA classification must separate nuclear/MT/rDNA-overlap and stabilize TMM."""
    annot_df, ncbi_df, author_df = _make_synthetic_annotation_and_counts()
    feat_df, meta = classify_rrna_and_related_features(annot_df, ncbi_df)

    cls_map = meta["feature_to_class"]
    assert cls_map["1001"] == "nuclear_rrna_45s_28s_18s"
    assert cls_map["1002"] == "nuclear_rrna_5_8s"
    assert cls_map["1003"] == "nuclear_rrna_5s"
    assert cls_map["4550"] == "mitochondrial_rrna"
    assert cls_map["4549"] == "mitochondrial_rrna"
    assert cls_map["112268284"] == "discontinued_or_secondary_rdna_overlap"
    assert cls_map["107987206"] == "discontinued_or_secondary_other"
    assert cls_map["2001"] == "active_rrna_processing_protein_or_pseudo"
    assert "112268284" in set(feat_df["GeneID"])
    assert "107987206" in set(feat_df["GeneID"])

    inv_df = pd.DataFrame(
        [
            {
                "sample_index": 1,
                "gsm_accession": "GSM1",
                "sample_title": "MS1_Sample_1",
                "geo_donor_id": "MS1",
                "lesion_code": "NAWM",
            },
            {
                "sample_index": 2,
                "gsm_accession": "GSM2",
                "sample_title": "MS1_Sample_2",
                "geo_donor_id": "MS1",
                "lesion_code": "AL",
            },
            {
                "sample_index": 3,
                "gsm_accession": "GSM3",
                "sample_title": "MS3_Sample_3",
                "geo_donor_id": "MS3",
                "lesion_code": "CA",
            },
            {
                "sample_index": 4,
                "gsm_accession": "GSM4",
                "sample_title": "MS3_Sample_4",
                "geo_donor_id": "MS3",
                "lesion_code": "NAWM",
            },
            {
                "sample_index": 5,
                "gsm_accession": "GSM5",
                "sample_title": "MS4_Sample_5",
                "geo_donor_id": "MS4",
                "lesion_code": "CA",
            },
        ]
    )

    qc_df, summary = compute_expanded_rrna_qc_and_norm_stability(
        ncbi_df=ncbi_df,
        author_df=author_df,
        annot_df=annot_df,
        inv_df=inv_df,
        feature_class_map=cls_map,
    )

    assert len(qc_df) == 5
    assert pd.isna(qc_df.loc[qc_df["gsm_accession"] == "GSM5", "ncbi_raw_total_counts"].iloc[0])
    assert summary["samples_annotated_rrna_gt_90pct"] == 1
    assert summary["samples_annotated_rrna_gt_50pct"] == 2
    assert summary["samples_nuclear_rrna_gt_50pct"] == 1  # GSM3 crosses 50% only with MT rRNA

    # Strategy C (active non-rRNA) must drastically reduce TMM max/min distortion vs Strategy A
    tmm_ratio_a = summary["strategy_normalization_stability"]["A_raw_all_ncbi"]["tmm_max_over_min"]
    tmm_ratio_c = summary["strategy_normalization_stability"]["C_active_non_rrna"][
        "tmm_max_over_min"
    ]
    assert tmm_ratio_c < tmm_ratio_a
    # Strategy D must include all 31 active protein-coding genes (including DIMT1)
    assert (
        summary["strategy_normalization_stability"]["D_active_protein_coding"]["n_features"] == 31
    )


def test_audit_sex_markers_multigene_classifications_and_xhomolog_isolation() -> None:
    """Multi-marker sex QC must separate clean, discordant, mixed, low-depth, and X-homologs."""
    # Build 10-marker crosswalk + 100 autosomal background genes
    markers = [
        ("7503", "XIST", "ENSG00000229807.10", "ENSG00000229807", "NC_000023.11", "ncRNA"),
        ("9383", "TSIX", "ENSG00000270641.1", "ENSG00000270641", "NC_000023.11", "ncRNA"),
        ("7404", "UTY", "ENSG00000183878.15", "ENSG00000183878", "NC_000024.10", "protein-coding"),
        (
            "8653",
            "DDX3Y",
            "ENSG00000067048.16",
            "ENSG00000067048",
            "NC_000024.10",
            "protein-coding",
        ),
        (
            "8284",
            "KDM5D",
            "ENSG00000012817.15",
            "ENSG00000012817",
            "NC_000024.10",
            "protein-coding",
        ),
        (
            "6192",
            "RPS4Y1",
            "ENSG00000129824.15",
            "ENSG00000129824",
            "NC_000024.10",
            "protein-coding",
        ),
        ("7544", "ZFY", "ENSG00000067646.11", "ENSG00000067646", "NC_000024.10", "protein-coding"),
        (
            "9086",
            "EIF1AY",
            "ENSG00000198692.9",
            "ENSG00000198692",
            "NC_000024.10",
            "protein-coding",
        ),
        (
            "22829",
            "NLGN4Y",
            "ENSG00000165246.13",
            "ENSG00000165246",
            "NC_000024.10",
            "protein-coding",
        ),
        (
            "83259",
            "PCDH11Y",
            "ENSG00000099715.14",
            "ENSG00000099715",
            "NC_000024.10",
            "protein-coding",
        ),
    ]
    cw_rows = [
        {
            "ncbi_gene_id": gid,
            "symbol": sym,
            "author_gene_id_raw": aid,
            "ensembl_gene_id_base": ebase,
            "chr_acc": ch,
            "gene_type": gt,
        }
        for gid, sym, aid, ebase, ch, gt in markers
    ]
    for i in range(100):
        cw_rows.append(
            {
                "ncbi_gene_id": f"900{i}",
                "symbol": f"AUTO{i}",
                "author_gene_id_raw": f"ENSG90000{i:04d}.1",
                "ensembl_gene_id_base": f"ENSG90000{i:04d}",
                "chr_acc": "NC_000001.11",
                "gene_type": "protein-coding",
            }
        )
    cw_df = pd.DataFrame(cw_rows)

    # 6 samples:
    # 1: clean F (with X-homolog NLGN4Y/PCDH11Y ~100 reads -> ~2.5 log2-CPM) -> consistent
    # 2: clean M -> metadata_consistent
    # 3: discordant F labeled as M (XIST+, Y-) -> sex_marker_discordant
    # 4: mixed XIST+/Y+ -> inconclusive
    # 5: low-depth apparent swap (<500k non-rRNA) -> inconclusive
    # 6: omitted from NCBI, 25k author depth -> insufficient_data
    bg_high = [200_000] * 100  # 20M total background
    bg_low = [3_000] * 100  # 300k total background
    bg_tiny = [250] * 100  # 25k total background

    ncbi_cols = {
        "GSM1": [25_000, 8_000, 0, 0, 1, 0, 0, 0, 120, 90, *bg_high],
        "GSM2": [20, 10, 1500, 1400, 1300, 1100, 1000, 900, 800, 400, *bg_high],
        "GSM3": [28_000, 9_000, 0, 0, 0, 0, 0, 0, 50, 40, *bg_high],
        "GSM4": [2_000, 800, 1200, 1100, 900, 800, 700, 600, 400, 200, *bg_high],
        "GSM5": [2, 1, 20, 18, 15, 12, 10, 8, 5, 2, *bg_low],
    }
    ncbi_df = pd.DataFrame(ncbi_cols, index=cw_df["ncbi_gene_id"])

    author_cols = {
        "G58-1": ncbi_cols["GSM1"],
        "G58-2": ncbi_cols["GSM2"],
        "G58-3": ncbi_cols["GSM3"],
        "G58-4": ncbi_cols["GSM4"],
        "G58-5": ncbi_cols["GSM5"],
        "G58-6": [1, 0, 2, 1, 1, 0, 0, 0, 0, 0, *bg_tiny],
    }
    author_df = pd.DataFrame(author_cols, index=cw_df["author_gene_id_raw"])

    inv_df = pd.DataFrame(
        [
            {
                "sample_index": 1,
                "gsm_accession": "GSM1",
                "sample_title": "S1",
                "geo_donor_id": "D_F",
                "lesion_code": "WM",
            },
            {
                "sample_index": 2,
                "gsm_accession": "GSM2",
                "sample_title": "S2",
                "geo_donor_id": "D_M",
                "lesion_code": "WM",
            },
            {
                "sample_index": 3,
                "gsm_accession": "GSM3",
                "sample_title": "S3",
                "geo_donor_id": "D_M",
                "lesion_code": "NAWM",
            },
            {
                "sample_index": 4,
                "gsm_accession": "GSM4",
                "sample_title": "S4",
                "geo_donor_id": "D_M",
                "lesion_code": "NAWM",
            },
            {
                "sample_index": 5,
                "gsm_accession": "GSM5",
                "sample_title": "S5",
                "geo_donor_id": "D_F",
                "lesion_code": "IL",
            },
            {
                "sample_index": 6,
                "gsm_accession": "GSM6",
                "sample_title": "S6",
                "geo_donor_id": "D_M",
                "lesion_code": "CA",
            },
        ]
    )
    rrna_qc_df = pd.DataFrame(
        [
            {"gsm_accession": "GSM1", "ncbi_active_non_rrna_counts_stratC": sum(ncbi_cols["GSM1"])},
            {"gsm_accession": "GSM2", "ncbi_active_non_rrna_counts_stratC": sum(ncbi_cols["GSM2"])},
            {"gsm_accession": "GSM3", "ncbi_active_non_rrna_counts_stratC": sum(ncbi_cols["GSM3"])},
            {"gsm_accession": "GSM4", "ncbi_active_non_rrna_counts_stratC": sum(ncbi_cols["GSM4"])},
            {"gsm_accession": "GSM5", "ncbi_active_non_rrna_counts_stratC": sum(ncbi_cols["GSM5"])},
            {"gsm_accession": "GSM6", "ncbi_active_non_rrna_counts_stratC": np.nan},
        ]
    )

    sex_df, summary = audit_sex_markers_multigene(
        author_df=author_df,
        ncbi_df=ncbi_df,
        crosswalk_df=cw_df,
        inv_df=inv_df,
        rrna_qc_df=rrna_qc_df,
        published_donor_sex={"D_F": "F", "D_M": "M"},
    )
    obs = dict(zip(sex_df["gsm_accession"], sex_df["sex_marker_observation"], strict=True))
    assert obs["GSM1"] == "metadata_consistent"  # X-homolog cross-mapping must not break female QC
    assert obs["GSM2"] == "metadata_consistent"
    assert obs["GSM3"] == "sex_marker_discordant"
    assert obs["GSM4"] == "inconclusive"
    assert obs["GSM5"] == "inconclusive"
    assert obs["GSM6"] == "insufficient_data"
    assert summary["observation_counts"] == {
        "metadata_consistent": 2,
        "sex_marker_discordant": 1,
        "inconclusive": 2,
        "insufficient_data": 1,
    }


def test_investigate_near_duplicates_survives_top100_removal() -> None:
    """True transcriptome-wide near duplicates must be flagged even after removing top-100 genes."""
    rng = np.random.default_rng(7)
    n_genes = 250
    gene_ids = [f"G{i}" for i in range(n_genes)]
    feature_map = {gid: "active_protein_coding" for gid in gene_ids}

    # Generate 6 distinct donor profiles; make GSM2 a near-duplicate copy of GSM1
    base = rng.lognormal(mean=5.0, sigma=1.5, size=(n_genes, 5))
    dup = base[:, 0] * 1.8 * rng.normal(1.0, 0.02, size=n_genes)
    mat = np.column_stack([base[:, 0], dup, base[:, 1:]])
    counts = np.maximum(10, np.round(mat)).astype(int)

    cols = [f"GSM{i + 1}" for i in range(6)]
    ncbi_df = pd.DataFrame(counts, index=gene_ids, columns=cols)
    author_df = pd.DataFrame(
        (counts * 0.85).astype(int),
        index=gene_ids,
        columns=[f"G58-{i + 1}" for i in range(6)],
    )
    inv_df = pd.DataFrame(
        [
            {
                "sample_index": i + 1,
                "gsm_accession": f"GSM{i + 1}",
                "sample_title": f"D{i + 1}_S{i + 1}",
                "geo_donor_id": f"D{i + 1}",
                "lesion_code": "AL",
                "sra_run": f"SRR{i + 1}",
                "sra_total_spots": 10_000_000,
            }
            for i in range(6)
        ]
    )
    rrna_qc_df = pd.DataFrame([{"gsm_accession": c, "ncbi_annotated_rrna_pct": 5.0} for c in cols])

    pairs_df, summary = investigate_near_duplicates(
        ncbi_df=ncbi_df,
        author_df=author_df,
        feature_class_map=feature_map,
        inv_df=inv_df,
        rrna_qc_df=rrna_qc_df,
    )

    assert summary["near_duplicate_samples"] == ["GSM1", "GSM2"]
    top = pairs_df.iloc[0]
    assert top["similarity_classification"] == "near_duplicate_signal"
    assert top["expr_zscore_excl_top100"] >= 0.95
    assert top["expr_mad_log2cpm"] <= 0.15


def test_donor_audit_honestly_reports_ineligible_donor_and_all_governance_labels() -> None:
    """Scenario engine must honestly mark a donor ineligible when its only NAWM is excluded."""
    # Minimal 7-donor cohort: MS9's only NAWM has >90% rRNA -> ineligible in S2/S3/S5!
    # MS1 has possible_duplicate AL; MS4 has inconclusive NAWM; MS6 has >50% technical flag
    inv_rows = [
        # MS1: 1 clean NAWM, 1 clean AL, 1 possible_duplicate AL (sex-consistent)
        (1, "GSM1", "MS1_NAWM", "MS1", "NAWM", "exact"),
        (2, "GSM2", "MS1_AL_clean", "MS1", "AL", "exact"),
        (3, "GSM3", "MS1_AL_dup", "MS1", "AL", "exact"),
        # MS3: 1 clean NAWM, 1 clean CA
        (4, "GSM4", "MS3_NAWM", "MS3", "NAWM", "exact"),
        (5, "GSM5", "MS3_CA", "MS3", "CA", "exact"),
        # MS4: 1 clean NAWM, 1 inconclusive NAWM, 1 clean CA
        (6, "GSM6", "MS4_NAWM_clean", "MS4", "NAWM", "exact"),
        (7, "GSM7", "MS4_NAWM_mixed", "MS4", "NAWM", "exact"),
        (8, "GSM8", "MS4_CA", "MS4", "CA", "exact"),
        # MS5: 1 clean NAWM, 1 clean AL
        (9, "GSM9", "MS5_NAWM", "MS5", "NAWM", "exact"),
        (10, "GSM10", "MS5_AL", "MS5", "AL", "exact"),
        # MS6: 1 clean NAWM, 1 elevated-rRNA (65%) RL, 1 clean CA
        (11, "GSM11", "MS6_NAWM", "MS6", "NAWM", "exact"),
        (12, "GSM12", "MS6_RL_65pct", "MS6", "RL", "exact"),
        (13, "GSM13", "MS6_CA", "MS6", "CA", "exact"),
        # MS8: 1 clean NAWM, 1 clean CA
        (14, "GSM14", "MS8_NAWM", "MS8", "NAWM", "exact"),
        (15, "GSM15", "MS8_CA", "MS8", "CA", "exact"),
        # MS9: ONLY 1 NAWM and it has 96% rRNA -> MUST become ineligible under S2/S3/S5a/S5b!
        (16, "GSM16", "MS9_NAWM_fail", "MS9", "NAWM", "exact"),
        (17, "GSM17", "MS9_IL", "MS9", "IL", "exact"),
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
                "gsm_accession": r[1],
                "ncbi_raw_total_counts": 30_000_000.0,
                "ncbi_active_non_rrna_counts_stratC": 25_000_000.0
                if r[1] != "GSM16"
                else 500_000.0,
                "ncbi_annotated_rrna_pct": 96.0
                if r[1] == "GSM16"
                else (65.0 if r[1] == "GSM12" else 5.0),
                "ncbi_expressed_ge10_active_non_rrna_genes": 20_000.0,
                "author_total_counts": 20_000_000,
            }
            for r in inv_rows
        ]
    )
    sex_df = pd.DataFrame(
        [
            {
                "gsm_accession": r[1],
                "published_donor_sex": "M",
                "sex_marker_observation": "inconclusive"
                if r[1] == "GSM7"
                else "metadata_consistent",
            }
            for r in inv_rows
        ]
    )
    pairs_df = pd.DataFrame(
        [
            {
                "gsm_1": "GSM3",
                "gsm_2": "GSM99",
                "similarity_classification": "near_duplicate_signal",
            }
        ]
    )
    crosswalk_df = pd.DataFrame(
        [
            {
                "author_column": f"G58-{r[0]}",
                "mapping_classification": "ambiguous" if r[1] == "GSM3" else "strongly_supported",
            }
            for r in inv_rows
        ]
    )

    _, gov_df, summary = build_donor_audit_and_governance(
        inv_df=inv_df,
        rrna_qc_df=rrna_qc_df,
        sex_df=sex_df,
        pairs_df=pairs_df,
        crosswalk_df=crosswalk_df,
    )

    # All 5 required governance labels must be cleanly populated
    labels = set(gov_df["provisional_governance_label"])
    assert labels == {
        "eligible_candidate",
        "technical_qc_flag",
        "identity_uncertain",
        "possible_duplicate",
        "excluded_pending_owner_approval",
    }

    # MS9 must be reported ineligible under S2, S3, S5a, S5b, while eligible under S1 and S4
    scen = summary["scenario_paired_eligibility"]
    assert scen["S1_no_exclusions_flags_only"]["eligible_paired_donors"] == 7
    assert scen["S2_exclude_rrna_gt_90pct"]["eligible_paired_donors"] == 6
    assert scen["S2_exclude_rrna_gt_90pct"]["ineligible_donors"] == ["MS9"]
    assert scen["S4_exclude_identity_uncertain"]["eligible_paired_donors"] == 7
    assert scen["S5a_combined_conservative_rrna90"]["ineligible_donors"] == ["MS9"]


def test_matrix_comparability_improves_after_rrna_removal() -> None:
    """NCBI active non-rRNA library sizes must align far better with Author than raw NCBI."""
    annot_df, ncbi_df, author_df = _make_synthetic_annotation_and_counts()
    _, meta = classify_rrna_and_related_features(annot_df, ncbi_df)
    inv_df = pd.DataFrame(
        [
            {
                "sample_index": 1,
                "gsm_accession": "GSM1",
                "sample_title": "S1",
                "geo_donor_id": "MS1",
                "lesion_code": "NAWM",
            },
            {
                "sample_index": 2,
                "gsm_accession": "GSM2",
                "sample_title": "S2",
                "geo_donor_id": "MS1",
                "lesion_code": "AL",
            },
            {
                "sample_index": 3,
                "gsm_accession": "GSM3",
                "sample_title": "S3",
                "geo_donor_id": "MS3",
                "lesion_code": "CA",
            },
            {
                "sample_index": 4,
                "gsm_accession": "GSM4",
                "sample_title": "S4",
                "geo_donor_id": "MS3",
                "lesion_code": "NAWM",
            },
            {
                "sample_index": 5,
                "gsm_accession": "GSM5",
                "sample_title": "S5",
                "geo_donor_id": "MS4",
                "lesion_code": "CA",
            },
        ]
    )
    rrna_qc_df, _ = compute_expanded_rrna_qc_and_norm_stability(
        ncbi_df=ncbi_df,
        author_df=author_df,
        annot_df=annot_df,
        inv_df=inv_df,
        feature_class_map=meta["feature_to_class"],
    )
    pc_annot = annot_df[annot_df["GeneType"] == "protein-coding"]
    gene_cw = pd.DataFrame(
        {
            "ncbi_gene_id": pc_annot["GeneID"].tolist(),
            "author_gene_id_raw": [f"{e}.1" for e in pc_annot["EnsemblGeneID"]],
        }
    )

    comp = compute_matrix_comparability(
        ncbi_df=ncbi_df,
        author_df=author_df,
        crosswalk_df=gene_cw,
        rrna_qc_df=rrna_qc_df,
        feature_class_map=meta["feature_to_class"],
    )
    assert comp["n_shared_samples"] == 4
    assert comp["n_shared_1to1_genes"] == 31
    assert (
        comp["library_size_rank_spearman_ncbi_active_non_rrna_vs_author"]
        > comp["library_size_rank_spearman_ncbi_raw_vs_author"]
    )
    assert comp["shared_gene_log2cpm_pearson_median"] > 0.99
