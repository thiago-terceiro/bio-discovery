"""CLI orchestrator for BIO-011 GSE279181 spatial corroboration of GSE138614."""

from __future__ import annotations

import argparse
import importlib.metadata
import json
import platform
import subprocess
import sys
from pathlib import Path
from typing import Any

import anndata as ad
import pandas as pd
import scipy

from biodiscovery import __version__ as BIODISCOVERY_VERSION
from biodiscovery.acquisition import compute_sha256, utc_now_iso
from biodiscovery.bio009_de import json_safe_write, locate_rscript_executable
from biodiscovery.bio011_spatial import (
    BIO011_RAW_RELATIVE_DIR,
    BIO011_RELATIVE_DIR,
    BIO011_SPEC_RELATIVE_PATH,
    acquire_gse279181_h5ads,
    audit_and_aggregate_visium_slides,
    audit_program_gene_mapping,
    build_bio011_spatial_specification,
    build_cross_modality_comparison,
    build_donor_reconciliation_table,
    build_locked_biological_programs_from_bio010,
    build_ms377_block_sensitivity_matrices,
    classify_spot_niche,
    detect_chip_condition_confounding,
    extract_visium_raw_matrix_and_obs,
    generate_bio011_figures,
    invoke_r_spatial_script,
    score_spots_and_donors,
    write_bio011_specification_yaml,
)


def _git_info() -> dict[str, str]:
    branch = subprocess.check_output(
        ["git", "rev-parse", "--abbrev-ref", "HEAD"], text=True
    ).strip()
    head = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    return {"branch": branch, "head": head}


def _verify_upstream_manifests(repo_root: Path) -> tuple[dict[str, Any], dict[str, Any]]:
    m9 = json.loads(
        (repo_root / "data/interim/geo/GSE138614/bio-009/run_manifest.json").read_text(
            encoding="utf-8"
        )
    )
    m10 = json.loads(
        (repo_root / "data/interim/geo/GSE138614/bio-010/run_manifest.json").read_text(
            encoding="utf-8"
        )
    )
    if (
        m9.get("bio008_2_yaml_activated") is not False
        or m10.get("bio008_2_yaml_activated") is not False
    ):
        raise RuntimeError("BIO-008.2 YAML must remain unactivated.")
    for label, man in (("BIO-009", m9), ("BIO-010", m10)):
        if compute_sha256(repo_root / man["spec_relpath"]) != man["spec_sha256"]:
            raise ValueError(f"{label} specification hash mismatch.")
        for rel, exp in man["output_artifacts_sha256"].items():
            if compute_sha256(repo_root / rel) != exp:
                raise ValueError(f"{label} output mismatch: {rel}")
    return m9, m10


def _probe_h5ad_schemas(h5ad_paths: dict[str, Path]) -> dict[str, Any]:
    """Quickly validate raw integer UMI source, niche column, and spatial coordinates."""
    schema_report: dict[str, Any] = {}
    for sample_code, p in h5ad_paths.items():
        adata = ad.read_h5ad(p)
        raw_X, var_names, var_df, obs_df, coords, raw_src = extract_visium_raw_matrix_and_obs(
            adata, sample_code
        )
        niches = classify_spot_niche(obs_df)
        schema_report[sample_code] = {
            "n_obs": int(adata.n_obs),
            "n_vars": int(len(var_names)),
            "raw_source": raw_src,
            "obs_cols": [str(c) for c in obs_df.columns],
            "niche_counts": {str(k): int(v) for k, v in niches.value_counts().items()},
            "coords_shape": [int(coords.shape[0]), int(coords.shape[1])],
        }
    return schema_report


def main() -> int:
    parser = argparse.ArgumentParser(description="BIO-011 GSE279181 spatial corroboration runner")
    parser.add_argument(
        "--acquire-only",
        action="store_true",
        help="Acquire/verify all 18 GSE279181 h5ad files and inspect schema only.",
    )
    parser.add_argument(
        "--verify-only",
        action="store_true",
        help="Offline SHA-256 verification of raw GSE279181 h5ad manifest only.",
    )
    args = parser.parse_args()

    repo_root = Path(__file__).resolve().parents[1]
    gse279181_inv = pd.read_csv(repo_root / "docs/datasets/gse279181-sample-inventory.csv")
    gse138614_inv = pd.read_csv(repo_root / "docs/datasets/gse138614-sample-inventory.csv")

    if args.verify_only:
        manifest = acquire_gse279181_h5ads(repo_root, gse279181_inv, verify_only=True)
        print(f"=== GSE279181 Raw Manifest PASS ({len(manifest['files'])}/18 files) ===")
        return 0

    bio009_manifest, bio010_manifest = _verify_upstream_manifests(repo_root)
    bio011_dir = repo_root / BIO011_RELATIVE_DIR
    bio011_dir.mkdir(parents=True, exist_ok=True)

    # Acquire / verify all 18 Visium .h5ad files
    raw_manifest = acquire_gse279181_h5ads(repo_root, gse279181_inv, verify_only=False)
    h5ad_paths = {
        str(e["sample_code"]): repo_root / e["local_relative_path"] for e in raw_manifest["files"]
    }

    if args.acquire_only:
        schema_report = _probe_h5ad_schemas(h5ad_paths)
        json_safe_write(bio011_dir / "h5ad_schema_probe.json", schema_report)
        print(f"Acquired & verified {len(h5ad_paths)}/18 GSE279181 h5ad files.")
        for sc, info in list(schema_report.items())[:5]:
            print(
                f"  {sc}: obs={info['n_obs']}, vars={info['n_vars']}, "
                f"raw={info['raw_source']}, niches={info['niche_counts']}"
            )
        return 0

    # 1. Lock the 9 nonredundant biological programs strictly from BIO-010/BIO-009 BEFORE spatial DE
    le_df = pd.read_csv(
        repo_root / "data/interim/geo/GSE138614/bio-010/leading_edge_genes_set5a.csv"
    )
    stab_df = pd.read_csv(
        repo_root / "data/interim/geo/GSE138614/bio-010/cross_scenario_pathway_stability.csv"
    )
    de5a_df = pd.read_csv(
        repo_root
        / "data/interim/geo/GSE138614/bio-009/de_results/Set_5a_combined_conservative_rrna90_de.csv"
    )
    de1_df = pd.read_csv(
        repo_root
        / "data/interim/geo/GSE138614/bio-009/de_results/Set_1_all_paired_flags_retained_de.csv"
    )
    programs, program_overlap_df = build_locked_biological_programs_from_bio010(
        le_df=le_df, stab_df=stab_df, de5a_df=de5a_df, de1_df=de1_df
    )
    json_safe_write(bio011_dir / "locked_programs_bio010.json", programs)
    program_overlap_df.to_csv(bio011_dir / "locked_programs_jaccard_overlap.csv", index=False)

    # 2. Initial donor reconciliation & chip confounding audit
    reconcil_init = build_donor_reconciliation_table(gse279181_inv, gse138614_inv)
    confound_audit = detect_chip_condition_confounding(reconcil_init)
    json_safe_write(bio011_dir / "chip_confounding_audit.json", confound_audit)

    # 3. Audit all 18 Visium slides, enforce author-aligned WM QC (min_genes/UMIs>=200, no MT% drop)
    agg = audit_and_aggregate_visium_slides(
        reconciliation_df=reconcil_init,
        h5ad_paths=h5ad_paths,
        min_umis_per_spot=200,
        min_genes_per_spot=200,
        max_mt_pct=None,
    )
    slide_manifest_df: pd.DataFrame = agg["slide_manifest_df"]
    spot_qc_df: pd.DataFrame = agg["spot_qc_df"]
    block_counts_df: pd.DataFrame = agg["block_counts_df"]
    block_meta_df: pd.DataFrame = agg["block_meta_df"]
    donor_counts_df: pd.DataFrame = agg["donor_counts_df"]
    donor_meta_df: pd.DataFrame = agg["donor_meta_df"]

    reconcil_final = build_donor_reconciliation_table(
        gse279181_inv, gse138614_inv, slide_niche_summary=slide_manifest_df
    )
    reconcil_final.to_csv(bio011_dir / "donor_reconciliation_table.csv", index=False)
    slide_manifest_df.to_csv(bio011_dir / "spatial_sample_niche_manifest.csv", index=False)
    spot_qc_df.to_csv(bio011_dir / "spot_qc_summary.csv", index=False)

    block_meta_df.to_csv(bio011_dir / "block_niche_metadata.csv", index=False)
    block_counts_out = block_counts_df.copy()
    block_counts_out.insert(0, "gene_symbol", block_counts_out.index)
    block_counts_out.to_parquet(bio011_dir / "block_niche_pseudobulk_counts.parquet", index=False)

    donor_meta_df.to_csv(bio011_dir / "donor_niche_metadata.csv", index=False)
    donor_counts_out = donor_counts_df.copy()
    donor_counts_out.insert(0, "gene_symbol", donor_counts_out.index)
    donor_counts_out.to_parquet(bio011_dir / "donor_niche_pseudobulk_counts.parquet", index=False)

    # Strict MT<=25% / UMI>=500 / genes>=300 sensitivity (N=5 non-overlapping donors)
    strict_agg = audit_and_aggregate_visium_slides(
        reconciliation_df=reconcil_init,
        h5ad_paths=h5ad_paths,
        min_umis_per_spot=500,
        min_genes_per_spot=300,
        max_mt_pct=25.0,
    )
    st_meta_all = strict_agg["donor_meta_df"]
    st_valid_donors = [
        d
        for d, grp in st_meta_all[
            st_meta_all["eligible_primary_ms"] & st_meta_all["niche"].isin(["PPWM", "LR", "LC"])
        ].groupby("donor_id")
        if {"PPWM", "LR", "LC"}.issubset(set(grp["niche"]))
    ]
    st_meta_keep = st_meta_all[
        st_meta_all["donor_id"].isin(st_valid_donors)
        & st_meta_all["niche"].isin(["PPWM", "LR", "LC"])
    ].copy()
    st_counts_keep = strict_agg["donor_counts_df"][st_meta_keep["donor_niche_id"].tolist()].copy()
    st_counts_keep.insert(0, "gene_symbol", st_counts_keep.index)
    st_c_parq = bio011_dir / "strict_mt25_qc_N5_donor_niche_counts.parquet"
    st_m_csv = bio011_dir / "strict_mt25_qc_N5_donor_niche_meta.csv"
    st_counts_keep.to_parquet(st_c_parq, index=False)
    st_meta_keep.to_csv(st_m_csv, index=False)
    strict_mt25_cfg = {
        "counts_parquet": st_c_parq.relative_to(repo_root).as_posix(),
        "meta_csv": st_m_csv.relative_to(repo_root).as_posix(),
        "complete_donors": sorted(st_valid_donors),
    }

    # MS377 block sensitivity matrices
    ms377_sens = build_ms377_block_sensitivity_matrices(block_counts_df, block_meta_df)
    ms377_cfg_paths: dict[str, dict[str, str]] = {}
    for s_key, (sc_df, sm_df) in ms377_sens.items():
        c_out = sc_df.copy()
        c_out.insert(0, "gene_symbol", c_out.index)
        c_parq = bio011_dir / f"{s_key}_donor_niche_counts.parquet"
        m_csv = bio011_dir / f"{s_key}_donor_niche_meta.csv"
        c_out.to_parquet(c_parq, index=False)
        sm_df.to_csv(m_csv, index=False)
        ms377_cfg_paths[s_key] = {
            "counts_parquet": c_parq.relative_to(repo_root).as_posix(),
            "meta_csv": m_csv.relative_to(repo_root).as_posix(),
        }

    # 4. Gene-set mapping audit & spot / donor program scores
    spatial_symbols = set(donor_counts_df.index.astype(str).tolist())
    mapping_audit_df, mapped_sets = audit_program_gene_mapping(
        programs=programs,
        spatial_symbols=spatial_symbols,
        spatial_ensembl=agg["shared_var_ensembl"],
    )
    mapping_audit_df.to_csv(bio011_dir / "geneset_mapping_audit.csv", index=False)

    score_res = score_spots_and_donors(
        reconciliation_df=reconcil_final,
        h5ad_paths=h5ad_paths,
        donor_counts_df=donor_counts_df,
        donor_meta_df=donor_meta_df,
        mapped_sets=mapped_sets,
        programs=programs,
    )
    spot_prog_df: pd.DataFrame = score_res["spot_niche_program_summary_df"]
    rep_coords_df: pd.DataFrame = score_res["representative_spot_coords_df"]
    donor_scores_df: pd.DataFrame = score_res["donor_niche_program_scores_df"]
    conc_df: pd.DataFrame = score_res["spatial_gene_concentration_df"]

    spot_prog_df.to_csv(bio011_dir / "spot_niche_program_summary.csv", index=False)
    rep_coords_df.to_parquet(bio011_dir / "representative_slide_spot_scores.parquet", index=False)
    donor_scores_df.to_csv(bio011_dir / "donor_niche_program_scores.csv", index=False)
    conc_df.to_csv(bio011_dir / "spatial_gene_concentration.csv", index=False)

    # 5. Freeze BIO-011 YAML specification BEFORE R statistical inference
    software_versions = {
        "biodiscovery_version": BIODISCOVERY_VERSION,
        "python_version": platform.python_version(),
        "anndata_version": importlib.metadata.version("anndata"),
        "pandas_version": pd.__version__,
        "scipy_version": scipy.__version__,
        "uv_lock_sha256": compute_sha256(repo_root / "uv.lock"),
        "renv_lock_sha256": compute_sha256(repo_root / "analysis/renv.lock"),
    }
    spec_dict = build_bio011_spatial_specification(
        raw_manifest=raw_manifest,
        bio009_manifest=bio009_manifest,
        bio010_manifest=bio010_manifest,
        programs=programs,
        reconciliation_df=reconcil_final,
        confounding_audit=confound_audit,
        software_versions=software_versions,
    )
    spec_sha256 = write_bio011_specification_yaml(spec_dict, repo_root / BIO011_SPEC_RELATIVE_PATH)

    # 6. Execute R Donor x Niche voomLmFit + fgseaMultilevel + paired donor tests
    ms_donors_no = sorted(
        reconcil_final[reconcil_final["eligible_primary_spatial_corroboration"]]["spatial_donor_id"]
        .unique()
        .tolist()
    )
    msca_donors = sorted(
        reconcil_final[
            reconcil_final["eligible_primary_spatial_corroboration"]
            & (reconcil_final["lesion_classification"] == "Chronic Active")
        ]["spatial_donor_id"]
        .unique()
        .tolist()
    )
    shared_donors = sorted(
        reconcil_final[reconcil_final["condition"] == "MS"]["spatial_donor_id"].unique().tolist()
    )
    r_cfg_path = bio011_dir / "r_spatial_config.json"
    json_safe_write(
        r_cfg_path,
        {
            "donor_counts_parquet": f"{BIO011_RELATIVE_DIR}/donor_niche_pseudobulk_counts.parquet",
            "donor_meta_csv": f"{BIO011_RELATIVE_DIR}/donor_niche_metadata.csv",
            "block_counts_parquet": f"{BIO011_RELATIVE_DIR}/block_niche_pseudobulk_counts.parquet",
            "block_meta_csv": f"{BIO011_RELATIVE_DIR}/block_niche_metadata.csv",
            "donor_program_scores_csv": f"{BIO011_RELATIVE_DIR}/donor_niche_program_scores.csv",
            "primary_non_overlap_donors": ms_donors_no,
            "msca_only_donors": msca_donors,
            "shared_cohort_donors": shared_donors,
            "ms377_sensitivity_files": ms377_cfg_paths,
            "strict_mt25_sensitivity_file": strict_mt25_cfg,
            "locked_program_gene_lists": mapped_sets,
        },
    )
    rscript_exe = locate_rscript_executable()
    r_stdout = invoke_r_spatial_script(rscript_exe, repo_root, bio011_dir, r_cfg_path)

    r_fgsea_df = pd.read_csv(bio011_dir / "r_spatial_fgsea_programs.csv")
    paired_tests_df = pd.read_csv(bio011_dir / "r_donor_paired_program_tests.csv")
    r_diag = json.loads(
        (bio011_dir / "r_spatial_model_diagnostics.json").read_text(encoding="utf-8")
    )

    # 7. Cross-modality comparison & diagnostic figures
    cross_mod_df = build_cross_modality_comparison(
        programs=programs,
        mapping_audit_df=mapping_audit_df,
        concentration_df=conc_df,
        r_fgsea_df=r_fgsea_df,
        paired_tests_df=paired_tests_df,
        donor_scores_df=donor_scores_df,
    )
    cross_mod_df.to_csv(bio011_dir / "cross_modality_comparison.csv", index=False)
    cross_mod_df.to_parquet(bio011_dir / "cross_modality_comparison.parquet", index=False)

    figures = generate_bio011_figures(
        bio011_dir=bio011_dir,
        slide_manifest_df=slide_manifest_df,
        donor_scores_df=donor_scores_df,
        rep_spot_coords_df=rep_coords_df,
        cross_modality_df=cross_mod_df,
    )

    summary_doc = {
        "primary_non_overlap_donors": ms_donors_no,
        "msca_only_donors": msca_donors,
        "shared_cohort_donors": shared_donors,
        "total_raw_spots": int(spot_qc_df["raw_spots"].sum()),
        "total_retained_wm_spots": int(spot_qc_df["retained_wm_qc_pass"].sum()),
        "total_excluded_gm_spots": int(spot_qc_df["excluded_gm"].sum()),
        "total_excluded_ep_spots": int(spot_qc_df["excluded_ep"].sum()),
        "n_spatial_features": int(len(donor_counts_df)),
        "duplicate_symbol_slides": agg["duplicate_symbol_slides"],
        "chip_confounding_audit": confound_audit,
        "primary_n6_diagnostics": r_diag.get("primary_non_overlap_N6", {}),
        "cross_modality_counts": cross_mod_df["cross_modality_classification"]
        .value_counts()
        .to_dict(),
    }
    json_safe_write(bio011_dir / "bio011_summary.json", summary_doc)

    # 8. Cryptographic run manifest
    output_hashes: dict[str, str] = {}
    for p in sorted(bio011_dir.rglob("*"), key=lambda x: x.as_posix()):
        if p.is_file() and p.name != "run_manifest.json":
            output_hashes[p.relative_to(repo_root).as_posix()] = compute_sha256(p)

    run_manifest = {
        "schema_version": "1.0.0",
        "ticket_id": "BIO-011",
        "generated_at_utc": utc_now_iso(),
        "git": _git_info(),
        "spec_relpath": BIO011_SPEC_RELATIVE_PATH,
        "spec_sha256": spec_sha256,
        "bio008_2_yaml_activated": False,
        "bio009_spec_sha256": bio009_manifest["spec_sha256"],
        "bio010_spec_sha256": bio010_manifest["spec_sha256"],
        "gse279181_raw_manifest_sha256": compute_sha256(
            repo_root / f"{BIO011_RAW_RELATIVE_DIR}/acquisition-manifest.json"
        ),
        "raw_h5ad_sha256": {e["local_relative_path"]: e["sha256"] for e in raw_manifest["files"]},
        "software_and_lockfiles": {
            **software_versions,
            "r_session_info_relpath": f"{BIO011_RELATIVE_DIR}/r_session_info.txt",
        },
        "r_stdout": r_stdout.strip(),
        "figures": [f"{BIO011_RELATIVE_DIR}/figures/{f}" for f in figures],
        "n_output_artifacts": len(output_hashes),
        "output_artifacts_sha256": output_hashes,
    }
    json_safe_write(bio011_dir / "run_manifest.json", run_manifest)

    print("=== BIO-011 GSE279181 Spatial Corroboration Complete ===")
    print(f"Primary MS donors  : {len(ms_donors_no)} non-overlapping ({ms_donors_no})")
    print(
        f"Spots audited      : {summary_doc['total_raw_spots']} raw -> "
        f"{summary_doc['total_retained_wm_spots']} WM kept"
    )
    print(f"Cross-modality     : {summary_doc['cross_modality_counts']}")
    print(f"Artifacts written  : {len(output_hashes) + 1} files in {BIO011_RELATIVE_DIR}/")
    print(f"Frozen spec written: {BIO011_SPEC_RELATIVE_PATH}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
