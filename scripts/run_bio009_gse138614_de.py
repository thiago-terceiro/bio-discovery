"""Reproducible end-to-end entry point for BIO-009 exploratory paired DE on GSE138614."""

from __future__ import annotations

import argparse
import json
import platform
import subprocess
import sys
from pathlib import Path
from typing import Any

import pandas as pd
import scipy

from biodiscovery import __version__
from biodiscovery.acquisition import compute_sha256, verify_manifest
from biodiscovery.bio009_de import (
    BIO009_RELATIVE_DIR,
    BIO009_SPEC_RELATIVE_PATH,
    SCENARIO_SPECS,
    aggregate_donor_state_pseudobulk,
    build_bio009_analysis_specification,
    build_strategy_c_feature_universe,
    generate_bio009_figures,
    invoke_r_de_script,
    json_safe_write,
    summarize_cross_scenario_concordance,
    timestamp_utc,
    validate_and_build_sample_donor_manifest,
)
from biodiscovery.environment import find_project_root
from biodiscovery.gse138614 import MANIFEST_RELATIVE_PATH, SAMPLE_INVENTORY_RELATIVE_PATH
from biodiscovery.reconciliation import (
    load_count_matrix_tsv,
    load_manifest_sources,
    load_sample_inventory,
)

BIO008_2_FINAL_DIR = "data/interim/geo/GSE138614/qc-governance-final"


def _git_info(root: Path) -> dict[str, str]:
    def _run(args: list[str]) -> str:
        p = subprocess.run(["git", *args], cwd=root, capture_output=True, text=True, check=False)
        return p.stdout.strip() if p.returncode == 0 else "unknown"

    return {
        "branch": _run(["rev-parse", "--abbrev-ref", "HEAD"]),
        "head": _run(["rev-parse", "HEAD"]),
    }


def _export_parquet_with_gene_id(df: pd.DataFrame, path: Path) -> None:
    out = df.copy()
    out.insert(0, "gene_id", out.index.astype(str))
    out.reset_index(drop=True).to_parquet(path, index=False)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Run BIO-009 exploratory donor-level paired differential expression on GSE138614 "
            "using edgeR::voomLmFit and edgeR QLF cross-check across BIO-008.2 sensitivity sets."
        )
    )
    parser.add_argument("--json", action="store_true", help="Print compact run_manifest JSON.")
    args = parser.parse_args(argv)

    root = find_project_root()

    # 1. Pre-flight immutability check on all 5 raw BIO-007 files
    manifest_check = verify_manifest(MANIFEST_RELATIVE_PATH, project_root=root)
    if not manifest_check.valid:
        print("Error: Raw files failed manifest verification:", file=sys.stderr)
        for issue in manifest_check.issues:
            print(f"  - {issue.local_relative_path}: {issue.reason}", file=sys.stderr)
        return 1

    sources = load_manifest_sources(root / MANIFEST_RELATIVE_PATH, project_root=root)
    source_hashes = {s.filename: s.sha256 for s in sources}

    raw_dir = root / "data/raw/geo/GSE138614/original"
    gov2_dir = root / BIO008_2_FINAL_DIR
    bio009_dir = root / BIO009_RELATIVE_DIR
    r_inputs_dir = bio009_dir / "r_inputs"
    de_results_dir = bio009_dir / "de_results"
    fig_dir = bio009_dir / "figures"
    for d in (bio009_dir, r_inputs_dir, de_results_dir, fig_dir):
        d.mkdir(parents=True, exist_ok=True)

    # 2. Load raw NCBI matrix, annotation, sample inventory, and BIO-008.2 governance outputs
    ncbi_df = load_count_matrix_tsv(raw_dir / "GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz")
    annot_df = pd.read_csv(
        raw_dir / "Human.GRCh38.p13.annot.tsv.gz",
        sep="\t",
        dtype={"GeneID": str, "EnsemblGeneID": str},
        low_memory=False,
    )
    inv_df = pd.DataFrame(load_sample_inventory(root / SAMPLE_INVENTORY_RELATIVE_PATH))
    inv_df["sample_index"] = inv_df["sample_index"].astype(int)
    full_gov_df = pd.read_csv(gov2_dir / "full_sample_governance_matrix.csv")
    paired_mem_df = pd.read_csv(gov2_dir / "paired_cohort_sensitivity_membership.csv")

    # 3. Validate sample-to-donor-to-tissue-state manifest & Strategy C feature universe
    sample_manifest_df, sample_summary = validate_and_build_sample_donor_manifest(
        inv_df=inv_df,
        full_gov_df=full_gov_df,
        paired_mem_df=paired_mem_df,
        ncbi_columns=list(ncbi_df.columns),
    )
    sample_manifest_df.to_csv(bio009_dir / "sample_to_donor_manifest.csv", index=False)

    strat_c_df, feat_manifest_df, feat_summary = build_strategy_c_feature_universe(
        annot_df=annot_df,
        ncbi_df=ncbi_df,
    )
    feat_manifest_df.to_parquet(r_inputs_dir / "feature_universe_manifest.parquet", index=False)
    feat_manifest_df.to_csv(bio009_dir / "feature_universe_manifest.csv", index=False)

    # 4. Aggregate raw counts to donor x tissue_state pseudobulk for all valid paired scenarios
    pseudobulk_meta_all: list[pd.DataFrame] = []
    for s_id, s_col, _ in SCENARIO_SPECS:
        pb_counts, pb_meta = aggregate_donor_state_pseudobulk(
            counts_df=strat_c_df,
            sample_manifest_df=sample_manifest_df,
            scenario_col=s_col,
            require_complete_donors=True,
        )
        pb_meta.insert(0, "scenario_id", s_id)
        pseudobulk_meta_all.append(pb_meta)
        _export_parquet_with_gene_id(pb_counts, r_inputs_dir / f"{s_id}_pseudobulk_counts.parquet")
        pb_meta.to_csv(r_inputs_dir / f"{s_id}_pseudobulk_meta.csv", index=False)

    # Lesion-stage pooling sensitivities strictly within Set 5a
    stage_configs = [
        ("Set_5a_excl_RL", {"AL", "CA", "IL"}, True),
        ("Set_5a_AL_CA_only", {"AL", "CA"}, False),
    ]
    stage_counts_summary: dict[str, Any] = {}
    for st_id, allowed_stages, req_comp in stage_configs:
        pb_counts, pb_meta = aggregate_donor_state_pseudobulk(
            counts_df=strat_c_df,
            sample_manifest_df=sample_manifest_df,
            scenario_col="Set_5a_combined_conservative_rrna90",
            allowed_focal_lesions=allowed_stages,
            require_complete_donors=req_comp,
        )
        pb_meta.insert(0, "scenario_id", st_id)
        pseudobulk_meta_all.append(pb_meta)
        _export_parquet_with_gene_id(pb_counts, r_inputs_dir / f"{st_id}_pseudobulk_counts.parquet")
        pb_meta.to_csv(r_inputs_dir / f"{st_id}_pseudobulk_meta.csv", index=False)
        stage_counts_summary[st_id] = {
            "n_donors": int(pb_meta["donor_id"].nunique()),
            "n_profiles": int(len(pb_meta)),
            "n_samples_aggregated": int(pb_meta["n_samples_aggregated"].sum()),
            "excluded_incomplete_donors": str(pb_meta["excluded_incomplete_donors"].iloc[0]),
        }

    # Export individual Set 5a sample counts for equal-sample-weighted log2-CPM sensitivity
    s5a_samples = sample_manifest_df[
        sample_manifest_df["Set_5a_combined_conservative_rrna90"]
    ].copy()
    s5a_gsms = s5a_samples["gsm_accession"].tolist()
    _export_parquet_with_gene_id(
        strat_c_df[s5a_gsms], r_inputs_dir / "Set_5a_sample_counts.parquet"
    )
    s5a_meta = s5a_samples[
        ["gsm_accession", "sample_title", "geo_donor_id", "tissue_state", "lesion_code"]
    ].rename(columns={"geo_donor_id": "donor_id"})
    s5a_meta.to_csv(r_inputs_dir / "Set_5a_sample_meta.csv", index=False)

    pd.concat(pseudobulk_meta_all, ignore_index=True).to_csv(
        bio009_dir / "pseudobulk_donor_state_metadata.csv",
        index=False,
    )

    # 5. Invoke R/Bioconductor DE engine
    r_proc = invoke_r_de_script(bio009_dir=bio009_dir, project_root=root)

    # 6. Load R outputs, parse diagnostics, compute cross-scenario concordance, & render figures
    r_diag = json.loads((bio009_dir / "r_model_diagnostics.json").read_text(encoding="utf-8"))
    tmm_df = pd.read_csv(bio009_dir / "tmm_normalization_factors.csv")
    voom_mv_df = pd.read_csv(bio009_dir / "voom_mean_variance_set5a.csv")
    logcpm_5a_df = pd.read_parquet(bio009_dir / "pseudobulk_logcpm_set5a.parquet")

    table_map: dict[str, pd.DataFrame] = {}
    all_de_ids = [
        *[s[0] for s in SCENARIO_SPECS],
        "Set_5a_excl_RL",
        "Set_5a_AL_CA_only",
    ]
    for tid in all_de_ids:
        table_map[tid] = pd.read_parquet(de_results_dir / f"{tid}_de.parquet")

    table_map["Set_5a_edgeR_QLF"] = pd.read_parquet(
        de_results_dir / "Set_5a_combined_conservative_rrna90_edger_qlf_de.parquet"
    )
    table_map["Set_5b_edgeR_QLF"] = pd.read_parquet(
        de_results_dir / "Set_5b_combined_conservative_rrna50_edger_qlf_de.parquet"
    )
    table_map["Set_5a_equal_sample_weighted"] = pd.read_parquet(
        de_results_dir / "Set_5a_equal_sample_weighted_de.parquet"
    )

    cross_comp_df, cross_comp_summary = summarize_cross_scenario_concordance(table_map)
    cross_comp_df.to_csv(bio009_dir / "cross_scenario_gene_concordance.csv", index=False)
    json_safe_write(bio009_dir / "cross_scenario_comparison.json", cross_comp_summary)

    fig_records = generate_bio009_figures(
        sample_manifest_df=sample_manifest_df,
        tmm_df=tmm_df,
        voom_mv_df=voom_mv_df,
        logcpm_set5a_df=logcpm_5a_df,
        de_set5a_df=table_map["Set_5a_combined_conservative_rrna90"],
        de_qlf_set5a_df=table_map["Set_5a_edgeR_QLF"],
        cross_comp_df=cross_comp_df,
        fig_dir=fig_dir,
    )

    # 7. Write frozen BIO-009 analysis specification YAML
    sw_versions: dict[str, Any] = {
        "biodiscovery_version": __version__,
        "python_version": platform.python_version(),
        "pandas_version": pd.__version__,
        "scipy_version": scipy.__version__,
        "uv_lock_sha256": compute_sha256(root / "uv.lock"),
        "renv_lock_sha256": compute_sha256(root / "analysis/renv.lock"),
        "r_session_info_relpath": f"{BIO009_RELATIVE_DIR}/r_session_info.txt",
    }
    _, spec_yaml = build_bio009_analysis_specification(
        source_hashes=source_hashes,
        feature_summary=feat_summary,
        scenario_donor_sample_counts={
            **sample_summary["scenario_counts"],
            "lesion_stage_subsets": stage_counts_summary,
        },
        software_versions=sw_versions,
    )
    spec_path = root / BIO009_SPEC_RELATIVE_PATH
    spec_path.parent.mkdir(parents=True, exist_ok=True)
    spec_path.write_text(spec_yaml, encoding="utf-8")

    # 8. Record final run_manifest.json with all input/output SHA-256 checksums
    output_hashes: dict[str, str] = {}
    for p in sorted(bio009_dir.rglob("*")):
        if p.is_file() and p.name != "run_manifest.json":
            rel = str(p.relative_to(root)).replace("\\", "/")
            output_hashes[rel] = compute_sha256(p)

    run_manifest = {
        "schema_version": "1.0.0",
        "ticket_id": "BIO-009",
        "generated_at_utc": timestamp_utc(),
        "git": _git_info(root),
        "spec_relpath": BIO009_SPEC_RELATIVE_PATH,
        "spec_sha256": compute_sha256(spec_path),
        "bio008_2_yaml_activated": False,
        "input_files": {
            s.local_relative_path: {
                "sha256": s.sha256,
                "bytes": (root / s.local_relative_path).stat().st_size,
            }
            for s in sources
        },
        "governance_inputs_sha256": {
            f"{BIO008_2_FINAL_DIR}/full_sample_governance_matrix.csv": compute_sha256(
                gov2_dir / "full_sample_governance_matrix.csv"
            ),
            f"{BIO008_2_FINAL_DIR}/paired_cohort_sensitivity_membership.csv": compute_sha256(
                gov2_dir / "paired_cohort_sensitivity_membership.csv"
            ),
        },
        "software_and_lockfiles": sw_versions,
        "feature_universe_summary": feat_summary,
        "scenario_sample_donor_counts": sample_summary["scenario_counts"],
        "stage_subset_counts": stage_counts_summary,
        "r_model_diagnostics": r_diag,
        "cross_scenario_summary": cross_comp_summary["comparisons"],
        "figures": fig_records,
        "r_stdout": r_proc.stdout.strip(),
        "output_artifacts_sha256": output_hashes,
    }
    json_safe_write(bio009_dir / "run_manifest.json", run_manifest)

    if args.json:
        print(json.dumps(run_manifest, indent=2))
    else:
        p5a = r_diag["Set_5a_combined_conservative_rrna90"]
        p5b = r_diag["Set_5b_combined_conservative_rrna50"]
        q5a = r_diag["Set_5a_combined_conservative_rrna90_edger_qlf"]
        print("=== BIO-009 GSE138614 Exploratory Paired DE Complete ===")
        print(f"Strategy C universe  : {feat_summary['retained_features']:,} active non-rRNA genes")
        print(
            f"Primary Set 5a (voom): {p5a['n_donors']} donors | "
            f"{p5a['n_genes_retained']:,} genes | "
            f"FDR<0.05={p5a['n_fdr_lt_005']:,} (up={p5a['n_up_fdr_lt_005']:,}, "
            f"down={p5a['n_down_fdr_lt_005']:,}) | FDR<0.10={p5a['n_fdr_lt_010']:,}"
        )
        print(
            f"Set 5a edgeR QLF     : {q5a['n_genes_retained']:,} genes | "
            f"FDR<0.05={q5a['n_fdr_lt_005']:,} | FDR<0.10={q5a['n_fdr_lt_010']:,}"
        )
        print(
            f"Strict Set 5b (voom) : {p5b['n_donors']} donors | "
            f"{p5b['n_genes_retained']:,} genes | "
            f"FDR<0.05={p5b['n_fdr_lt_005']:,} | FDR<0.10={p5b['n_fdr_lt_010']:,}"
        )
        print(f"Artifacts generated  : {len(output_hashes) + 1} files in {BIO009_RELATIVE_DIR}/")
        print(f"Frozen spec written  : {BIO009_SPEC_RELATIVE_PATH}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
