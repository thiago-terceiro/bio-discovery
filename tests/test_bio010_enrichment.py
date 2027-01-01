"""Offline synthetic unit and contract tests for BIO-010 pathway enrichment."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from biodiscovery.bio010_enrichment import (
    audit_identifiers_and_ties,
    cluster_redundant_pathways,
    filter_genesets_to_universe,
    parse_gmt_file,
    run_directional_ora,
    summarize_pathway_stability_and_redundancy,
)


def _make_synthetic_de(n_genes: int = 300, *, flip_top: bool = False) -> pd.DataFrame:
    gene_ids = [str(10000 + i) for i in range(n_genes)]
    symbols = [f"GENE{i}" for i in range(n_genes)]
    t_vals = np.linspace(8.0, -8.0, n_genes)
    # Introduce one intentional exact tie
    t_vals[101] = t_vals[100]
    if flip_top:
        t_vals[:20] = -np.abs(t_vals[:20])
    logfc = t_vals / 3.0
    p_vals = np.where(np.abs(t_vals) > 3.5, 1e-4, 0.5)
    adj_p = np.where(np.abs(t_vals) > 3.5, 0.005, 0.65)
    return pd.DataFrame(
        {
            "gene_id": gene_ids,
            "symbol": symbols,
            "gene_type": ["protein-coding"] * n_genes,
            "ensembl_gene_id": [f"ENSG{i:011d}" for i in range(n_genes)],
            "log2_fc": logfc,
            "test_stat": t_vals,
            "p_value": p_vals,
            "adj_p_value": adj_p,
            "lodo_sign_stable": [True] * n_genes,
        }
    )


def test_gmt_parsing_universe_filter_and_identifier_tie_audit(tmp_path: Path) -> None:
    gmt = tmp_path / "test.entrez.gmt"
    members_up = [str(10000 + i) for i in range(18)] + ["10000", "9999999"]
    members_small = [str(10000 + i) for i in range(5)]
    gmt.write_text(
        "PW_VALID_UP\tdesc\t" + "\t".join(members_up) + "\n"
        "PW_TOO_SMALL\tdesc\t" + "\t".join(members_small) + "\n",
        encoding="utf-8",
    )
    parsed = parse_gmt_file(gmt)
    # Duplicate inside PW_VALID_UP must be deduplicated cleanly
    assert len(parsed["PW_VALID_UP"]) == 19

    de_df = _make_synthetic_de(300)
    universe = set(de_df["gene_id"].tolist())
    filtered, summary = filter_genesets_to_universe(parsed, universe, min_size=15, max_size=500)
    assert list(filtered.keys()) == ["PW_VALID_UP"]
    assert len(filtered["PW_VALID_UP"]) == 18  # 9999999 dropped outside universe
    assert summary["dropped_below_min_size"] == 1

    # Inject duplicate symbol & run identifier audit
    de_df.loc[de_df.index[-1], "symbol"] = "GENE0"
    audit = audit_identifiers_and_ties(
        de_df,
        entrez_collections={"Hallmark": parsed},
        symbol_collections={"Hallmark": {"PW_VALID_UP": [f"GENE{i}" for i in range(18)]}},
        min_size=15,
        max_size=500,
    )
    assert audit["n_tested_genes"] == 300
    assert audit["n_duplicate_symbol_rows"] == 2
    assert audit["duplicate_symbol_names"] == ["GENE0"]
    assert audit["n_exact_test_stat_ties"] == 1
    assert audit["collections"]["Hallmark"]["n_tested_genes_in_size_filtered_collection"] == 18


def test_directional_ora_and_redundancy_clustering() -> None:
    de_df = _make_synthetic_de(300)
    pathways = {
        "PW_UP": [str(10000 + i) for i in range(25)],
        "PW_DN": [str(10000 + i) for i in range(275, 300)],
        "PW_BG": [str(10000 + i) for i in range(120, 145)],
    }
    ora = run_directional_ora(
        de_df,
        pathways_entrez=pathways,
        collection_id="Hallmark",
        min_size=15,
        max_size=500,
        fdr_cutoff=0.05,
    )
    up_row = ora[(ora["direction"] == "Up") & (ora["pathway"] == "PW_UP")].iloc[0]
    dn_row = ora[(ora["direction"] == "Down") & (ora["pathway"] == "PW_DN")].iloc[0]
    assert up_row["overlap_count"] == 25
    assert up_row["adj_p_value"] < 1e-5
    assert dn_row["overlap_count"] == 25
    assert dn_row["adj_p_value"] < 1e-5

    # Redundancy clustering on identical leading-edge sets should merge into 1 cluster
    fg_df = pd.DataFrame(
        [
            {
                "pathway": "PW_A",
                "NES": 2.4,
                "padj": 1e-4,
                "leading_edge_gene_ids": ";".join(str(10000 + i) for i in range(15)),
            },
            {
                "pathway": "PW_B",
                "NES": 2.1,
                "padj": 2e-4,
                "leading_edge_gene_ids": ";".join(str(10000 + i) for i in range(14)),
            },
            {
                "pathway": "PW_C",
                "NES": -2.0,
                "padj": 5e-4,
                "leading_edge_gene_ids": ";".join(str(10000 + i) for i in range(280, 295)),
            },
        ]
    )
    clustered, clusters = cluster_redundant_pathways(fg_df, fdr_cutoff=0.05, jaccard_threshold=0.35)
    assert len(clusters) == 2
    assert len(clustered) == 3


def test_cross_scenario_stability_classification() -> None:
    de_df = _make_synthetic_de(300)
    scenarios = [
        "Set_5a_combined_conservative_rrna90",
        "Set_5b_combined_conservative_rrna50",
        "Set_1_all_paired_flags_retained",
        "Set_3_identity_uncertainty_sensitivity",
        "Set_4_near_duplicate_sensitivity",
        "Set_5a_equal_sample_weighted",
        "Set_5a_edgeR_QLF",
        "Set_2a_strict_tech_rrna90_or_lt3m",
        "Set_5a_excl_RL",
        "Set_5a_AL_CA_only",
    ]
    le_up = ";".join(str(10000 + i) for i in range(15))
    le_dn = ";".join(str(10000 + i) for i in range(285, 300))

    fgsea_tables: dict[tuple[str, str], pd.DataFrame] = {}
    for sc in scenarios:
        for cid in ("Hallmark", "Reactome", "GO_BP"):
            rows = [
                # Always significant -> statistically_significant_across_scenarios
                {
                    "scenario_id": sc,
                    "collection_id": cid,
                    "pathway": f"{cid}_STABLE_UP",
                    "pval": 1e-4,
                    "padj": 0.002,
                    "log2err": 0.2,
                    "ES": 0.7,
                    "NES": 2.3,
                    "size": 25,
                    "leading_edge_size": 15,
                    "leading_edge_fraction": 0.6,
                    "leading_edge_gene_ids": le_up,
                },
                # Primary significant, weakens & flips in Set_1 -> sensitive_to_sample_governance
                {
                    "scenario_id": sc,
                    "collection_id": cid,
                    "pathway": f"{cid}_FLAG_SENS",
                    "pval": 0.002 if sc == "Set_5a_combined_conservative_rrna90" else 0.4,
                    "padj": 0.01 if sc == "Set_5a_combined_conservative_rrna90" else 0.6,
                    "log2err": 0.2,
                    "ES": -0.5 if sc == "Set_1_all_paired_flags_retained" else 0.5,
                    "NES": -1.4 if sc == "Set_1_all_paired_flags_retained" else 1.8,
                    "size": 20,
                    "leading_edge_size": 15,
                    "leading_edge_fraction": 0.75,
                    "leading_edge_gene_ids": le_dn,
                },
            ]
            fgsea_tables[(sc, cid)] = pd.DataFrame(rows)

    res = summarize_pathway_stability_and_redundancy(fgsea_tables, primary_de_df=de_df)
    hm = res["stability_df"][res["stability_df"]["collection_id"] == "Hallmark"].set_index(
        "pathway"
    )
    assert hm.loc["Hallmark_STABLE_UP", "stability_tier"] == (
        "statistically_significant_across_scenarios"
    )
    assert hm.loc["Hallmark_FLAG_SENS", "stability_tier"] == "sensitive_to_sample_governance"
    assert bool(hm.loc["Hallmark_FLAG_SENS", "direction_flipped_in_core"]) is True
