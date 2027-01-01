"""CLI runner for BIO-010 exploratory pathway enrichment of GSE138614 BIO-009 outputs."""

from __future__ import annotations

import json
import platform
import shutil
import sys
from pathlib import Path
from typing import Any

import pandas as pd
import scipy

from biodiscovery import __version__ as BIODISCOVERY_VERSION
from biodiscovery.acquisition import compute_sha256, utc_now_iso
from biodiscovery.bio009_de import json_safe_write, locate_rscript_executable
from biodiscovery.bio010_enrichment import (
    BIO010_RELATIVE_DIR,
    BIO010_SCENARIOS,
    BIO010_SPEC_RELATIVE_PATH,
    MSIGDB_RELEASE,
    acquire_msigdb_genesets,
    audit_identifiers_and_ties,
    build_bio010_enrichment_specification,
    generate_bio010_figures,
    invoke_r_fgsea_script,
    parse_gmt_file,
    run_directional_ora,
    summarize_pathway_stability_and_redundancy,
    write_bio010_specification_yaml,
)


def _git_info() -> dict[str, str]:
    import subprocess

    branch = subprocess.check_output(
        ["git", "rev-parse", "--abbrev-ref", "HEAD"], text=True
    ).strip()
    head = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    return {"branch": branch, "head": head}


def _verify_bio009_inputs(repo_root: Path) -> dict[str, Any]:
    manifest_path = repo_root / "data/interim/geo/GSE138614/bio-009/run_manifest.json"
    if not manifest_path.exists():
        raise FileNotFoundError(f"Missing BIO-009 run manifest: {manifest_path}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if manifest.get("bio008_2_yaml_activated") is not False:
        raise RuntimeError("Unexpected BIO-008.2 YAML activation state in BIO-009 manifest.")
    spec_path = repo_root / manifest["spec_relpath"]
    if compute_sha256(spec_path) != manifest["spec_sha256"]:
        raise ValueError("BIO-009 specification SHA-256 mismatch against run_manifest.json.")
    for rel, expected_sha in manifest["output_artifacts_sha256"].items():
        p = repo_root / rel
        if not p.exists():
            raise FileNotFoundError(f"Missing BIO-009 output artifact: {rel}")
        actual_sha = compute_sha256(p)
        if actual_sha != expected_sha:
            raise ValueError(f"BIO-009 output SHA-256 mismatch for {rel}: {actual_sha}")
    return manifest


def main() -> int:
    repo_root = Path(__file__).resolve().parents[1]
    bio009_de_dir = repo_root / "data/interim/geo/GSE138614/bio-009/de_results"
    bio010_dir = repo_root / BIO010_RELATIVE_DIR
    bio010_dir.mkdir(parents=True, exist_ok=True)
    ora_dir = bio010_dir / "ora_results"
    ora_dir.mkdir(parents=True, exist_ok=True)

    # 1. Preconditions: verify BIO-009 artifacts and raw hashes
    bio009_manifest = _verify_bio009_inputs(repo_root)

    # 2. Acquire/verify official Broad MSigDB 2026.2.Hs GMT files
    geneset_manifest = acquire_msigdb_genesets(repo_root, release=MSIGDB_RELEASE)
    shutil.copyfile(
        repo_root / f"data/external/genesets/msigdb/{MSIGDB_RELEASE}/geneset-manifest.json",
        bio010_dir / "geneset_provenance_manifest.json",
    )

    entrez_gmt_relpaths = {
        entry["collection_id"]: entry["local_relative_path"]
        for entry in geneset_manifest["files"]
        if entry["id_format"] == "entrez"
    }
    symbol_gmt_relpaths = {
        entry["collection_id"]: entry["local_relative_path"]
        for entry in geneset_manifest["files"]
        if entry["id_format"] == "symbol"
    }
    entrez_collections = {
        cid: parse_gmt_file(repo_root / rel) for cid, rel in entrez_gmt_relpaths.items()
    }
    symbol_collections = {
        cid: parse_gmt_file(repo_root / rel) for cid, rel in symbol_gmt_relpaths.items()
    }

    # 3. Verify all 10 BIO-009 scenarios and audit identifiers/ties
    scenario_dfs: dict[str, pd.DataFrame] = {}
    scenario_universes: dict[str, int] = {}
    scenario_config_rows: list[dict[str, str]] = []
    for sc_id, filename, _, _ in BIO010_SCENARIOS:
        csv_rel = Path("data/interim/geo/GSE138614/bio-009/de_results") / filename
        df = pd.read_csv(repo_root / csv_rel)
        scenario_dfs[sc_id] = df
        scenario_universes[sc_id] = int(df["gene_id"].nunique())
        scenario_config_rows.append({"scenario_id": sc_id, "de_csv_path": csv_rel.as_posix()})

    primary_id = "Set_5a_combined_conservative_rrna90"
    primary_df = scenario_dfs[primary_id]
    primary_audit = audit_identifiers_and_ties(
        primary_df,
        entrez_collections=entrez_collections,
        symbol_collections=symbol_collections,
        min_size=15,
        max_size=500,
    )
    scenario_audits = {
        sc_id: audit_identifiers_and_ties(
            df,
            entrez_collections=entrez_collections,
            symbol_collections=symbol_collections,
            min_size=15,
            max_size=500,
        )
        for sc_id, df in scenario_dfs.items()
    }
    json_safe_write(bio010_dir / "identifier_audit.json", scenario_audits)

    # 4. Freeze BIO-010 enrichment specification BEFORE running fgsea
    software_versions = {
        "biodiscovery_version": BIODISCOVERY_VERSION,
        "python_version": platform.python_version(),
        "pandas_version": pd.__version__,
        "scipy_version": scipy.__version__,
        "uv_lock_sha256": compute_sha256(repo_root / "uv.lock"),
        "renv_lock_sha256": compute_sha256(repo_root / "analysis/renv.lock"),
    }
    spec_dict = build_bio010_enrichment_specification(
        bio009_manifest=bio009_manifest,
        geneset_manifest=geneset_manifest,
        primary_audit=primary_audit,
        scenario_universes=scenario_universes,
        software_versions=software_versions,
    )
    spec_path = repo_root / BIO010_SPEC_RELATIVE_PATH
    spec_sha256 = write_bio010_specification_yaml(spec_dict, spec_path)

    # 5. Execute R fgseaMultilevel across all 10 scenarios x 3 collections
    r_cfg_path = bio010_dir / "r_fgsea_config.json"
    json_safe_write(
        r_cfg_path,
        {
            "entrez_gmt_paths": entrez_gmt_relpaths,
            "scenarios": scenario_config_rows,
            "min_size": 15,
            "max_size": 500,
            "n_perm_simple": 1000,
            "eps": 1e-50,
            "seed": 20260401,
        },
    )
    rscript_exe = locate_rscript_executable()
    r_stdout = invoke_r_fgsea_script(rscript_exe, repo_root, bio010_dir, r_cfg_path)
    r_diag = json.loads((bio010_dir / "r_fgsea_diagnostics.json").read_text(encoding="utf-8"))

    # 6. Load all fgsea results
    fgsea_tables: dict[tuple[str, str], pd.DataFrame] = {}
    for sc_id, _, _, _ in BIO010_SCENARIOS:
        for cid in ("Hallmark", "Reactome", "GO_BP"):
            p = bio010_dir / "fgsea_results" / f"{sc_id}__{cid}_fgsea.csv"
            fgsea_tables[(sc_id, cid)] = pd.read_csv(p)

    # 7. Secondary directional ORA on primary Set 5a (FDR < 0.05 and strict |log2FC| >= 1.0 check)
    gene_symbol_map = dict(
        zip(
            primary_df["gene_id"].astype(str),
            primary_df["symbol"].fillna("").astype(str),
            strict=True,
        )
    )
    ora_tables_primary: dict[str, pd.DataFrame] = {}
    ora_strict_counts: dict[str, dict[str, int]] = {}
    for cid in ("Hallmark", "Reactome", "GO_BP"):
        ora_df = run_directional_ora(
            primary_df,
            entrez_collections[cid],
            collection_id=cid,
            min_size=15,
            max_size=500,
            fdr_cutoff=0.05,
            min_abs_log2fc=0.0,
            gene_symbol_map=gene_symbol_map,
        )
        ora_tables_primary[cid] = ora_df
        ora_df.to_csv(ora_dir / f"{cid}_ora_fdr005.csv", index=False)
        ora_df.to_parquet(ora_dir / f"{cid}_ora_fdr005.parquet", index=False)

        ora_strict = run_directional_ora(
            primary_df,
            entrez_collections[cid],
            collection_id=cid,
            min_size=15,
            max_size=500,
            fdr_cutoff=0.05,
            min_abs_log2fc=1.0,
            gene_symbol_map=gene_symbol_map,
        )
        ora_strict.to_csv(ora_dir / f"{cid}_ora_fdr005_lfc1.csv", index=False)
        ora_strict_counts[cid] = {
            "up_fdr005": int(
                ((ora_strict["direction"] == "Up") & (ora_strict["adj_p_value"] < 0.05)).sum()
            ),
            "down_fdr005": int(
                ((ora_strict["direction"] == "Down") & (ora_strict["adj_p_value"] < 0.05)).sum()
            ),
        }

    # 8. Cross-scenario stability, leading-edge synthesis, and redundancy clustering
    synthesis = summarize_pathway_stability_and_redundancy(
        fgsea_tables=fgsea_tables,
        primary_de_df=primary_df,
        ora_tables=ora_tables_primary,
    )
    stability_df: pd.DataFrame = synthesis["stability_df"]
    leading_edge_df: pd.DataFrame = synthesis["leading_edge_df"]

    stability_df.to_csv(bio010_dir / "cross_scenario_pathway_stability.csv", index=False)
    stability_df.to_parquet(bio010_dir / "cross_scenario_pathway_stability.parquet", index=False)
    leading_edge_df.to_csv(bio010_dir / "leading_edge_genes_set5a.csv", index=False)
    leading_edge_df.to_parquet(bio010_dir / "leading_edge_genes_set5a.parquet", index=False)
    json_safe_write(
        bio010_dir / "pathway_redundancy_clusters.json", synthesis["redundancy_by_collection"]
    )

    # 9. Diagnostic figures
    figures = generate_bio010_figures(
        bio010_dir=bio010_dir,
        stability_df=stability_df,
        ora_tables=ora_tables_primary,
        redundancy_by_collection=synthesis["redundancy_by_collection"],
    )

    # 10. Summary JSON & complete run manifest (SHA-256 of every output, zero personal paths)
    primary_counts = {
        cid: {
            "tested_sets": len(fgsea_tables[(primary_id, cid)]),
            "fdr005_total": int((fgsea_tables[(primary_id, cid)]["padj"] < 0.05).sum()),
            "fdr005_up": int(
                (
                    (fgsea_tables[(primary_id, cid)]["padj"] < 0.05)
                    & (fgsea_tables[(primary_id, cid)]["NES"] > 0)
                ).sum()
            ),
            "fdr005_down": int(
                (
                    (fgsea_tables[(primary_id, cid)]["padj"] < 0.05)
                    & (fgsea_tables[(primary_id, cid)]["NES"] < 0)
                ).sum()
            ),
            "fdr010_total": int((fgsea_tables[(primary_id, cid)]["padj"] < 0.10).sum()),
        }
        for cid in ("Hallmark", "Reactome", "GO_BP")
    }
    summary_doc = {
        "primary_counts": primary_counts,
        "stability_tier_counts_primary_sig": synthesis["stability_tier_counts_primary_sig"],
        "ora_vs_fgsea_summary": synthesis["ora_vs_fgsea_summary"],
        "ora_strict_lfc1_counts": ora_strict_counts,
        "redundancy_clusters": {
            cid: {
                "n_sig_fdr005": val["n_sig_fdr005"],
                "n_clusters": val["n_redundancy_clusters_jaccard035"],
            }
            for cid, val in synthesis["redundancy_by_collection"].items()
        },
        "reproducibility_check": r_diag["reproducibility_check_Set5a_Hallmark"],
    }
    json_safe_write(bio010_dir / "bio010_summary.json", summary_doc)

    # Hash all generated artifacts except run_manifest.json itself
    output_hashes: dict[str, str] = {}
    for p in sorted(bio010_dir.rglob("*"), key=lambda x: x.as_posix()):
        if p.is_file() and p.name != "run_manifest.json":
            output_hashes[p.relative_to(repo_root).as_posix()] = compute_sha256(p)

    bio009_input_hashes = {
        f"data/interim/geo/GSE138614/bio-009/de_results/{fname}": compute_sha256(
            bio009_de_dir / fname
        )
        for _, fname, _, _ in BIO010_SCENARIOS
    }
    geneset_hashes = {
        entry["local_relative_path"]: entry["sha256"] for entry in geneset_manifest["files"]
    }

    run_manifest = {
        "schema_version": "1.0.0",
        "ticket_id": "BIO-010",
        "generated_at_utc": utc_now_iso(),
        "git": _git_info(),
        "spec_relpath": BIO010_SPEC_RELATIVE_PATH,
        "spec_sha256": spec_sha256,
        "bio008_2_yaml_activated": False,
        "bio009_spec_sha256": bio009_manifest["spec_sha256"],
        "bio009_input_de_sha256": bio009_input_hashes,
        "geneset_files_sha256": geneset_hashes,
        "software_and_lockfiles": {
            **software_versions,
            "r_session_info_relpath": f"{BIO010_RELATIVE_DIR}/r_session_info.txt",
        },
        "r_stdout": r_stdout.strip(),
        "figures": [f"{BIO010_RELATIVE_DIR}/figures/{f}" for f in figures],
        "n_output_artifacts": len(output_hashes),
        "output_artifacts_sha256": output_hashes,
    }
    json_safe_write(bio010_dir / "run_manifest.json", run_manifest)

    print("=== BIO-010 GSE138614 Exploratory Pathway Enrichment Complete ===")
    print(f"MSigDB release     : {MSIGDB_RELEASE} (6 GMT files verified)")
    print(f"Primary gene univ  : {scenario_universes[primary_id]} Entrez genes")
    for cid in ("Hallmark", "Reactome", "GO_BP"):
        pc = primary_counts[cid]
        rc = synthesis["redundancy_by_collection"][cid]["n_redundancy_clusters_jaccard035"]
        print(
            f"Primary {cid:<8}   : {pc['tested_sets']} sets | FDR<0.05={pc['fdr005_total']} "
            f"(up={pc['fdr005_up']}, down={pc['fdr005_down']}) | clusters={rc}"
        )
    print(f"Repro check (Set5a x Hallmark): {r_diag['reproducibility_check_Set5a_Hallmark']}")
    print(f"Artifacts written  : {len(output_hashes) + 1} files in {BIO010_RELATIVE_DIR}/")
    print(f"Frozen spec written: {BIO010_SPEC_RELATIVE_PATH}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
