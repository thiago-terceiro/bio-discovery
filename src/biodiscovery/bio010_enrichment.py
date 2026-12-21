"""BIO-010 exploratory pathway enrichment for GSE138614 BIO-009 outputs."""

from __future__ import annotations

import json
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import httpx
import matplotlib
import numpy as np
import pandas as pd
import yaml
from scipy import stats

from biodiscovery.acquisition import compute_sha256, utc_now_iso
from biodiscovery.bio009_de import json_safe_write

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

BIO010_SPEC_VERSION = "0.1.0-frozen-proposal"
BIO010_RELATIVE_DIR = "data/interim/geo/GSE138614/bio-010"
BIO010_SPEC_RELATIVE_PATH = "docs/analysis/bio-010-enrichment-specification.yaml"
MSIGDB_RELEASE = "2026.2.Hs"
MSIGDB_BASE_URL = f"https://data.broadinstitute.org/gsea-msigdb/msigdb/release/{MSIGDB_RELEASE}"
MSIGDB_LICENSE_URL = "https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp"
MSIGDB_LICENSE_SUMMARY = (
    "CC BY 4.0 (Broad Institute MSigDB v2026.2.Hs; verify source sub-collection terms for reuse)"
)

VALID_BIO010_LABELS = {
    "Literature-supported",
    "Database-defined",
    "Project-selected",
    "Exploratory heuristic",
}

STABILITY_TIERS = (
    "statistically_significant_across_scenarios",
    "directionally_consistent",
    "sensitive_to_sample_governance",
    "primary_only",
    "not_reproducible_across_sensitivities",
)


@dataclass(frozen=True)
class GeneSetSourceSpec:
    """Authoritative MSigDB gene-set source entry."""

    collection_id: str
    collection_label: str
    tier: str
    id_format: str
    filename: str
    url: str


def build_msigdb_source_specs(release: str = MSIGDB_RELEASE) -> list[GeneSetSourceSpec]:
    """Return pinned Broad Institute MSigDB GMT files for Hallmark, Reactome, and GO:BP."""
    base = f"https://data.broadinstitute.org/gsea-msigdb/msigdb/release/{release}"
    entries = [
        ("Hallmark", "MSigDB Hallmark (H)", "primary", "entrez", f"h.all.v{release}.entrez.gmt"),
        ("Hallmark", "MSigDB Hallmark (H)", "primary", "symbol", f"h.all.v{release}.symbols.gmt"),
        (
            "Reactome",
            "MSigDB Canonical Pathways Reactome (C2:CP:REACTOME)",
            "primary",
            "entrez",
            f"c2.cp.reactome.v{release}.entrez.gmt",
        ),
        (
            "Reactome",
            "MSigDB Canonical Pathways Reactome (C2:CP:REACTOME)",
            "primary",
            "symbol",
            f"c2.cp.reactome.v{release}.symbols.gmt",
        ),
        (
            "GO_BP",
            "MSigDB Gene Ontology Biological Process (C5:GO:BP)",
            "secondary_exploratory",
            "entrez",
            f"c5.go.bp.v{release}.entrez.gmt",
        ),
        (
            "GO_BP",
            "MSigDB Gene Ontology Biological Process (C5:GO:BP)",
            "secondary_exploratory",
            "symbol",
            f"c5.go.bp.v{release}.symbols.gmt",
        ),
    ]
    return [
        GeneSetSourceSpec(
            collection_id=cid,
            collection_label=label,
            tier=tier,
            id_format=id_fmt,
            filename=fname,
            url=f"{base}/{fname}",
        )
        for cid, label, tier, id_fmt, fname in entries
    ]


BIO010_SCENARIOS: list[tuple[str, str, str, str]] = [
    (
        "Set_5a_combined_conservative_rrna90",
        "Set_5a_combined_conservative_rrna90_de.csv",
        "primary",
        "Primary Set 5a (7 donors, 48 samples, voomLmFit)",
    ),
    (
        "Set_5b_combined_conservative_rrna50",
        "Set_5b_combined_conservative_rrna50_de.csv",
        "core_sensitivity",
        "Strict QC Set 5b (>50% rRNA excluded; 7 donors, 44 samples, voomLmFit)",
    ),
    (
        "Set_1_all_paired_flags_retained",
        "Set_1_all_paired_flags_retained_de.csv",
        "core_sensitivity",
        "All-flags-retained Set 1 (58 NCBI samples, voomLmFit)",
    ),
    (
        "Set_3_identity_uncertainty_sensitivity",
        "Set_3_identity_uncertainty_sensitivity_de.csv",
        "core_sensitivity",
        "Identity-uncertainty Set 3 (53 samples, voomLmFit)",
    ),
    (
        "Set_4_near_duplicate_sensitivity",
        "Set_4_near_duplicate_sensitivity_de.csv",
        "core_sensitivity",
        "Near-duplicate-only exclusion Set 4 (57 samples, voomLmFit)",
    ),
    (
        "Set_5a_equal_sample_weighted",
        "Set_5a_equal_sample_weighted_de.csv",
        "core_sensitivity",
        "Equal-sample-weighted donor-arm log2-CPM sensitivity (7 donors, 48 samples)",
    ),
    (
        "Set_5a_edgeR_QLF",
        "Set_5a_combined_conservative_rrna90_edger_qlf_de.csv",
        "method_cross_check",
        "edgeR glmQLFit/glmQLFTest cross-check on Set 5a (signed LR/z-like stat)",
    ),
    (
        "Set_2a_strict_tech_rrna90_or_lt3m",
        "Set_2a_strict_tech_rrna90_or_lt3m_de.csv",
        "technical_sensitivity",
        "Technical-only QC Set 2a (52 samples, voomLmFit)",
    ),
    (
        "Set_5a_excl_RL",
        "Set_5a_excl_RL_de.csv",
        "stage_sensitivity",
        "Lesion-stage sensitivity excluding RL (7 donors, 46 samples, voomLmFit)",
    ),
    (
        "Set_5a_AL_CA_only",
        "Set_5a_AL_CA_only_de.csv",
        "stage_sensitivity",
        "Lesion-stage sensitivity restricted to AL+CA (6 donors, 37 samples, voomLmFit)",
    ),
]

CORE_GOVERNANCE_SCENARIOS = (
    "Set_5b_combined_conservative_rrna50",
    "Set_1_all_paired_flags_retained",
    "Set_3_identity_uncertainty_sensitivity",
    "Set_4_near_duplicate_sensitivity",
    "Set_5a_equal_sample_weighted",
)

FLAGGED_SAMPLE_SCENARIOS = (
    "Set_1_all_paired_flags_retained",
    "Set_4_near_duplicate_sensitivity",
)


def _labeled_param(value: Any, label: str, rationale: str) -> dict[str, Any]:
    if label not in VALID_BIO010_LABELS:
        raise ValueError(f"Invalid BIO-010 epistemic label: {label}")
    return {"value": value, "epistemic_label": label, "rationale": rationale}


def parse_gmt_file(gmt_path: Path) -> dict[str, list[str]]:
    """Parse a GMT file into an ordered dictionary of {pathway_name: deduplicated member IDs}."""
    pathways: dict[str, list[str]] = {}
    with gmt_path.open("r", encoding="utf-8") as handle:
        for line_num, raw_line in enumerate(handle, start=1):
            stripped = raw_line.rstrip("\r\n")
            if not stripped:
                continue
            parts = stripped.split("\t")
            if len(parts) < 3:
                raise ValueError(
                    f"Malformed GMT line {line_num} in {gmt_path.name}: expected >= 3 fields."
                )
            name = parts[0].strip()
            if not name:
                raise ValueError(f"Empty gene-set name on line {line_num} of {gmt_path.name}.")
            seen: set[str] = set()
            members: list[str] = []
            for token in parts[2:]:
                cleaned = token.strip()
                if cleaned and cleaned not in seen:
                    seen.add(cleaned)
                    members.append(cleaned)
            if name in pathways:
                raise ValueError(f"Duplicate gene-set name '{name}' in {gmt_path.name}.")
            pathways[name] = members
    if not pathways:
        raise ValueError(f"No gene sets parsed from GMT file {gmt_path.name}.")
    return pathways


def filter_genesets_to_universe(
    pathways: dict[str, list[str]],
    universe_ids: set[str],
    min_size: int = 15,
    max_size: int = 500,
) -> tuple[dict[str, list[str]], dict[str, int]]:
    """Intersect pathways strictly with universe_ids and filter to [min_size, max_size]."""
    filtered: dict[str, list[str]] = {}
    dropped_too_small = 0
    dropped_too_large = 0
    for name, members in pathways.items():
        in_univ = [m for m in members if m in universe_ids]
        n = len(in_univ)
        if n < min_size:
            dropped_too_small += 1
        elif n > max_size:
            dropped_too_large += 1
        else:
            filtered[name] = in_univ
    summary = {
        "raw_gene_sets": len(pathways),
        "retained_gene_sets": len(filtered),
        "dropped_below_min_size": dropped_too_small,
        "dropped_above_max_size": dropped_too_large,
    }
    return filtered, summary


def acquire_msigdb_genesets(
    repo_root: Path,
    external_rel_dir: str = f"data/external/genesets/msigdb/{MSIGDB_RELEASE}",
    release: str = MSIGDB_RELEASE,
    verify_only: bool = False,
) -> dict[str, Any]:
    """Stream official MSigDB GMT files into external_rel_dir and write cryptographic manifest."""
    dest_dir = repo_root / external_rel_dir
    dest_dir.mkdir(parents=True, exist_ok=True)
    manifest_path = dest_dir / "geneset-manifest.json"
    specs = build_msigdb_source_specs(release=release)

    if verify_only:
        if not manifest_path.exists():
            raise FileNotFoundError(f"Missing gene-set manifest: {manifest_path}")
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        for entry in manifest["files"]:
            target = repo_root / entry["local_relative_path"]
            if not target.exists():
                raise FileNotFoundError(f"Missing GMT file: {target}")
            actual_sha = compute_sha256(target)
            if actual_sha != entry["sha256"]:
                raise ValueError(
                    f"SHA-256 mismatch for {target.name}: {actual_sha} != {entry['sha256']}"
                )
            parse_gmt_file(target)
        return manifest

    if manifest_path.exists():
        existing = json.loads(manifest_path.read_text(encoding="utf-8"))
        all_ok = len(existing.get("files", [])) == len(specs)
        if all_ok:
            for entry in existing["files"]:
                target = repo_root / entry["local_relative_path"]
                if not target.exists() or compute_sha256(target) != entry["sha256"]:
                    all_ok = False
                    break
            if all_ok:
                return existing

    manifest_entries: list[dict[str, Any]] = []
    with httpx.Client(timeout=60.0, follow_redirects=True) as client:
        for spec in specs:
            target = dest_dir / spec.filename
            tmp_path = dest_dir / f".{spec.filename}.tmp"
            if tmp_path.exists():
                tmp_path.unlink()
            with client.stream("GET", spec.url) as response:
                response.raise_for_status()
                http_status = response.status_code
                content_type = response.headers.get("content-type", "unknown")
                content_len = response.headers.get("content-length")
                with tmp_path.open("wb") as handle:
                    for chunk in response.iter_bytes(chunk_size=65536):
                        if chunk:
                            handle.write(chunk)
            if tmp_path.stat().st_size == 0:
                tmp_path.unlink(missing_ok=True)
                raise RuntimeError(f"Downloaded empty GMT file from {spec.url}")
            parsed = parse_gmt_file(tmp_path)
            if target.exists() and target.read_bytes() != tmp_path.read_bytes():
                tmp_path.unlink(missing_ok=True)
                raise RuntimeError(f"Refusing to silently overwrite modified {target}")
            os.replace(tmp_path, target)
            n_unique_ids = len({g for members in parsed.values() for g in members})
            manifest_entries.append(
                {
                    "collection_id": spec.collection_id,
                    "collection_label": spec.collection_label,
                    "tier": spec.tier,
                    "id_format": spec.id_format,
                    "original_filename": spec.filename,
                    "source_url": spec.url,
                    "release_version": release,
                    "license_url": MSIGDB_LICENSE_URL,
                    "license_summary": MSIGDB_LICENSE_SUMMARY,
                    "acquired_at_utc": utc_now_iso(),
                    "local_relative_path": (Path(external_rel_dir) / spec.filename).as_posix(),
                    "http_status": http_status,
                    "content_type": content_type,
                    "http_content_length_bytes": (
                        int(content_len) if content_len is not None else None
                    ),
                    "file_size_bytes": int(target.stat().st_size),
                    "sha256": compute_sha256(target),
                    "published_source_checksum": None,
                    "published_checksum_note": (
                        "Broad MSigDB HTTPS directory does not publish standalone checksum files; "
                        "SHA-256 is computed locally at acquisition time."
                    ),
                    "raw_gene_sets": len(parsed),
                    "unique_member_ids": n_unique_ids,
                }
            )

    manifest_doc = {
        "schema_version": "1.0.0",
        "ticket_id": "BIO-010",
        "source_repository": "Broad Institute MSigDB",
        "release_version": release,
        "generated_at_utc": utc_now_iso(),
        "files": manifest_entries,
    }
    json_safe_write(manifest_path, manifest_doc)
    return manifest_doc


def audit_identifiers_and_ties(
    de_df: pd.DataFrame,
    entrez_collections: dict[str, dict[str, list[str]]],
    symbol_collections: dict[str, dict[str, list[str]]],
    min_size: int = 15,
    max_size: int = 500,
) -> dict[str, Any]:
    """Audit tested gene identifiers, duplicate mappings, ties, and collection overlaps."""
    if de_df["gene_id"].isna().any():
        raise ValueError("Tested DE table contains null gene_id entries.")
    if de_df["test_stat"].isna().any() or not np.isfinite(de_df["test_stat"]).all():
        raise ValueError("Tested DE table contains NaN or non-finite test_stat values.")

    gene_id_strs = de_df["gene_id"].astype(str)
    dup_gene_ids = int(gene_id_strs.duplicated().sum())
    if dup_gene_ids > 0:
        raise ValueError(f"Duplicate gene_id rows detected: {dup_gene_ids}")

    symbols = de_df["symbol"]
    null_symbols = int(symbols.isna().sum())
    non_null_syms = symbols.dropna().astype(str)
    dup_sym_mask = non_null_syms.duplicated(keep=False)
    dup_symbol_rows = int(dup_sym_mask.sum())
    dup_symbol_names = sorted(non_null_syms[dup_sym_mask].unique().tolist())

    ensembl_col = de_df.get("ensembl_gene_id")
    non_null_ens = int(ensembl_col.notna().sum()) if ensembl_col is not None else 0

    tie_mask = de_df["test_stat"].duplicated(keep=False)
    tie_df = de_df.loc[tie_mask, ["gene_id", "symbol", "log2_fc", "test_stat"]].sort_values(
        ["test_stat", "gene_id"], ascending=[False, True]
    )
    tie_groups = []
    for stat_val, grp in tie_df.groupby("test_stat", sort=False):
        tie_groups.append(
            {
                "test_stat": float(stat_val),
                "n_genes": int(len(grp)),
                "gene_ids": [str(g) for g in grp["gene_id"].tolist()],
                "symbols": [str(s) for s in grp["symbol"].tolist()],
            }
        )

    entrez_universe = set(gene_id_strs.tolist())
    symbol_universe = set(non_null_syms.tolist())

    collection_audits: dict[str, Any] = {}
    for cid, entrez_sets in entrez_collections.items():
        all_gmt_entrez = {g for members in entrez_sets.values() for g in members}
        mapped_entrez = entrez_universe & all_gmt_entrez
        unmapped_tested_entrez = entrez_universe - all_gmt_entrez
        gmt_entrez_outside_universe = all_gmt_entrez - entrez_universe

        filtered_entrez, filt_summary = filter_genesets_to_universe(
            entrez_sets, entrez_universe, min_size=min_size, max_size=max_size
        )
        covered_after_size_filter = {g for members in filtered_entrez.values() for g in members}

        sym_sets = symbol_collections.get(cid, {})
        all_gmt_symbols = {s for members in sym_sets.values() for s in members}
        mapped_symbols = symbol_universe & all_gmt_symbols
        filtered_sym, sym_filt_summary = filter_genesets_to_universe(
            sym_sets, symbol_universe, min_size=min_size, max_size=max_size
        )
        collection_audits[cid] = {
            "primary_key_type": "NCBI_Entrez_GeneID",
            "n_tested_genes": len(entrez_universe),
            "n_tested_genes_in_raw_collection": len(mapped_entrez),
            "n_tested_genes_not_in_collection": len(unmapped_tested_entrez),
            "n_tested_genes_in_size_filtered_collection": len(covered_after_size_filter),
            "n_collection_entrez_ids_outside_tested_universe": len(gmt_entrez_outside_universe),
            "raw_gene_sets": filt_summary["raw_gene_sets"],
            "retained_gene_sets": filt_summary["retained_gene_sets"],
            "dropped_below_min_size": filt_summary["dropped_below_min_size"],
            "dropped_above_max_size": filt_summary["dropped_above_max_size"],
            "symbol_gmt_comparison": {
                "n_tested_symbols_in_raw_collection": len(mapped_symbols),
                "retained_gene_sets_symbol": sym_filt_summary["retained_gene_sets"],
                "retained_set_count_delta_entrez_minus_symbol": (
                    filt_summary["retained_gene_sets"] - sym_filt_summary["retained_gene_sets"]
                ),
                "note": (
                    "Entrez GeneID is strictly used for primary enrichment because BIO-009 "
                    "rows are natively keyed 1:1 by NCBI GeneID; symbol GMT is audited only."
                ),
            },
        }

    return {
        "n_tested_genes": len(de_df),
        "n_unique_gene_id": int(gene_id_strs.nunique()),
        "n_duplicate_gene_id": dup_gene_ids,
        "n_unique_symbol": int(non_null_syms.nunique()),
        "n_null_symbol": null_symbols,
        "n_duplicate_symbol_rows": dup_symbol_rows,
        "duplicate_symbol_names": dup_symbol_names,
        "n_non_null_ensembl": non_null_ens,
        "n_exact_test_stat_ties": int(de_df["test_stat"].duplicated().sum()),
        "tie_groups": tie_groups,
        "deterministic_tie_breaker": "order(-test_stat, as.integer(gene_id))",
        "collections": collection_audits,
    }


def build_bio010_enrichment_specification(
    bio009_manifest: dict[str, Any],
    geneset_manifest: dict[str, Any],
    primary_audit: dict[str, Any],
    scenario_universes: dict[str, int],
    software_versions: dict[str, Any],
) -> dict[str, Any]:
    """Build the frozen BIO-010 enrichment specification dictionary."""
    return {
        "schema_version": "1.0.0",
        "ticket_id": "BIO-010",
        "specification_version": BIO010_SPEC_VERSION,
        "status": "frozen_proposal_pending_owner_review",
        "bio008_2_yaml_activated": False,
        "dataset": "GSE138614",
        "primary_contrast": "Focal_Lesion - NAWM",
        "upstream_bio009_provenance": {
            "bio009_spec_relpath": bio009_manifest["spec_relpath"],
            "bio009_spec_sha256": bio009_manifest["spec_sha256"],
            "bio009_primary_de_relpath": (
                "data/interim/geo/GSE138614/bio-009/de_results/"
                "Set_5a_combined_conservative_rrna90_de.csv"
            ),
            "bio009_primary_de_sha256": bio009_manifest["output_artifacts_sha256"][
                "data/interim/geo/GSE138614/bio-009/de_results/"
                "Set_5a_combined_conservative_rrna90_de.csv"
            ],
        },
        "ranking_and_identifiers": {
            "primary_ranking_metric": _labeled_param(
                "test_stat (signed limma moderated t-statistic; edgeR signed LR stat for QLF)",
                "Literature-supported",
                "Preserves effect direction and donor-level uncertainty without hard FDR cutoff.",
            ),
            "tie_handling": _labeled_param(
                "Deterministic secondary sort by ascending integer NCBI gene_id",
                "Project-selected",
                f"Detected {primary_audit['n_exact_test_stat_ties']} exact ties in Set_5a; "
                "sorted via (-test_stat, gene_id_asc) before fgseaMultilevel.",
            ),
            "gene_identifier_primary": _labeled_param(
                "NCBI Entrez GeneID (integer key from Human.GRCh38.p13.annot.tsv.gz)",
                "Database-defined",
                "1:1 unique across all tested BIO-009 rows; eliminates symbol alias collisions.",
            ),
            "gene_universe_policy": _labeled_param(
                "Scenario-specific BIO-009 tested gene universe after filterByExpr",
                "Literature-supported",
                "Set_5a background = "
                f"{scenario_universes['Set_5a_combined_conservative_rrna90']} tested genes; "
                "never expanded to unexpressed whole-genome background.",
            ),
        },
        "gene_set_databases": {
            "release": MSIGDB_RELEASE,
            "source_repository": "Broad Institute MSigDB",
            "license_summary": MSIGDB_LICENSE_SUMMARY,
            "collections": [
                {
                    "collection_id": entry["collection_id"],
                    "tier": entry["tier"],
                    "id_format": entry["id_format"],
                    "filename": entry["original_filename"],
                    "source_url": entry["source_url"],
                    "sha256": entry["sha256"],
                    "raw_gene_sets": entry["raw_gene_sets"],
                    "epistemic_label": "Database-defined",
                }
                for entry in geneset_manifest["files"]
            ],
            "min_gene_set_size": _labeled_param(
                15,
                "Project-selected",
                "BIO-005 SAP default after scenario universe intersection.",
            ),
            "max_gene_set_size": _labeled_param(
                500,
                "Project-selected",
                "BIO-005 SAP default after scenario universe intersection.",
            ),
        },
        "enrichment_methods": {
            "primary_method": _labeled_param(
                "fgsea::fgseaMultilevel",
                "Literature-supported",
                "Korotkevich et al. 2021 multilevel adaptive GSEA algorithm.",
            ),
            "fgsea_parameters": {
                "scoreType": "std",
                "gseaParam": 1,
                "nPermSimple": 1000,
                "eps": 1e-50,
                "nproc": 1,
                "seed": 20260401,
            },
            "multiple_testing": _labeled_param(
                "Benjamini-Hochberg FDR within each scenario x collection",
                "Literature-supported",
                "Controls expected false-discovery proportion per pre-specified collection.",
            ),
            "secondary_ora": _labeled_param(
                "Directional one-sided hypergeometric / Fisher test on Set_5a Up & Down lists",
                "Project-selected",
                "Primary list: BH FDR < 0.05; strict threshold: FDR < 0.05 & |log2FC| >= 1.0.",
            ),
            "redundancy_clustering": _labeled_param(
                "Leading-edge Jaccard similarity >= 0.35 connected components",
                "Exploratory heuristic",
                "Groups overlapping pathways so shared leading edges are not double-counted.",
            ),
        },
        "sensitivity_scenarios_and_universes": {
            sid: {
                "tier": tier,
                "description": desc,
                "tested_gene_universe": scenario_universes[sid],
            }
            for sid, _, tier, desc in BIO010_SCENARIOS
        },
        "pathway_stability_criteria": {
            "classes": list(STABILITY_TIERS),
            "rule_epistemic_label": "Exploratory heuristic",
            "definition": (
                "Assessed across core governance/method sensitivities (Set_5b, Set_1, Set_3, "
                "Set_4, Set_5a_equal_sample_weighted) relative to Set_5a: "
                "statistically_significant_across_scenarios requires same NES sign across all 5 "
                "and padj < 0.05 in >=4/5 including Set_5b; directionally_consistent requires same "
                "NES sign across >=4/5 (incl. Set_5b) without flagged-sample reversal; "
                "sensitive_to_sample_governance covers pathways significant in Set_5a that weaken "
                "or flip under flagged-sample Sets 1/4 or Set_5b; primary_only loses significance "
                "across most sensitivities."
            ),
        },
        "software_versions": software_versions,
    }


def write_bio010_specification_yaml(spec: dict[str, Any], out_path: Path) -> str:
    """Serialize frozen BIO-010 specification YAML cleanly and return SHA-256."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    rendered = yaml.safe_dump(spec, sort_keys=False, allow_unicode=True)
    out_path.write_text(rendered, encoding="utf-8")
    return compute_sha256(out_path)


def run_directional_ora(
    de_df: pd.DataFrame,
    pathways_entrez: dict[str, list[str]],
    collection_id: str,
    min_size: int = 15,
    max_size: int = 500,
    fdr_cutoff: float = 0.05,
    min_abs_log2fc: float = 0.0,
    gene_symbol_map: dict[str, str] | None = None,
) -> pd.DataFrame:
    """Run exact one-sided hypergeometric ORA separately for upregulated and downregulated sets."""
    universe_ids = set(de_df["gene_id"].astype(str).tolist())
    m_universe = len(universe_ids)
    filtered_sets, _ = filter_genesets_to_universe(
        pathways_entrez, universe_ids, min_size=min_size, max_size=max_size
    )
    if gene_symbol_map is None:
        gene_symbol_map = dict(
            zip(de_df["gene_id"].astype(str), de_df["symbol"].fillna("").astype(str), strict=True)
        )

    up_mask = (
        (de_df["adj_p_value"] < fdr_cutoff)
        & (de_df["log2_fc"] > 0)
        & (de_df["log2_fc"].abs() >= min_abs_log2fc)
    )
    dn_mask = (
        (de_df["adj_p_value"] < fdr_cutoff)
        & (de_df["log2_fc"] < 0)
        & (de_df["log2_fc"].abs() >= min_abs_log2fc)
    )
    directional_lists = {
        "Up": set(de_df.loc[up_mask, "gene_id"].astype(str).tolist()),
        "Down": set(de_df.loc[dn_mask, "gene_id"].astype(str).tolist()),
    }

    rows: list[dict[str, Any]] = []
    for direction, query_ids in directional_lists.items():
        n_query = len(query_ids)
        dir_rows: list[dict[str, Any]] = []
        p_values: list[float] = []
        for pathway_name, members in filtered_sets.items():
            member_set = set(members)
            k_pathway = len(member_set)
            overlap_ids = sorted(query_ids & member_set, key=int)
            k_overlap = len(overlap_ids)
            if n_query == 0 or k_overlap == 0:
                p_val = 1.0
            else:
                p_val = float(stats.hypergeom.sf(k_overlap - 1, m_universe, k_pathway, n_query))
            expected = (n_query * k_pathway / m_universe) if m_universe > 0 else 0.0
            fold_enrichment = (k_overlap / expected) if expected > 0 else 0.0
            p_values.append(p_val)
            dir_rows.append(
                {
                    "collection_id": collection_id,
                    "direction": direction,
                    "pathway": pathway_name,
                    "universe_size": m_universe,
                    "pathway_size": k_pathway,
                    "query_size": n_query,
                    "overlap_count": k_overlap,
                    "expected_overlap": round(expected, 3),
                    "fold_enrichment": round(fold_enrichment, 4),
                    "p_value": p_val,
                    "overlap_gene_ids": ";".join(overlap_ids),
                    "overlap_symbols": ";".join(gene_symbol_map.get(g, g) for g in overlap_ids),
                }
            )
        if p_values:
            adj = stats.false_discovery_control(np.asarray(p_values, dtype=float), method="bh")
            for row, q in zip(dir_rows, adj.tolist(), strict=True):
                row["adj_p_value"] = float(q)
        rows.extend(dir_rows)

    out = pd.DataFrame(rows)
    if not out.empty:
        out = out.sort_values(
            ["direction", "adj_p_value", "p_value", "pathway"],
            ascending=[True, True, True, True],
        ).reset_index(drop=True)
    return out


def _resolve_renv_libpaths(rscript_exe: Path, repo_root: Path) -> str:
    """Resolve active renv library paths once sequentially to avoid parallel lock races."""
    probe = subprocess.run(
        [
            str(rscript_exe),
            "-e",
            (
                "old <- setwd('analysis'); "
                "invisible(capture.output(suppressMessages(source('renv/activate.R')))); "
                "setwd(old); cat(paste(.libPaths(), collapse=.Platform$path.sep))"
            ),
        ],
        cwd=str(repo_root),
        capture_output=True,
        text=True,
        check=False,
    )
    if probe.returncode != 0 or not probe.stdout.strip():
        raise RuntimeError(f"Failed to resolve R renv libPaths:\n{probe.stderr}")
    return probe.stdout.strip()


def invoke_r_fgsea_script(
    rscript_exe: Path,
    repo_root: Path,
    bio010_dir: Path,
    config_path: Path,
    max_workers: int = 5,
) -> str:
    """Execute run_bio010_fgsea.R concurrently per scenario while preserving nproc=1 determinism."""
    cfg = json.loads(config_path.read_text(encoding="utf-8"))
    scenarios = [row["scenario_id"] for row in cfg["scenarios"]]
    r_script_rel = Path("analysis") / "scripts" / "run_bio010_fgsea.R"
    bio010_rel = str(bio010_dir.relative_to(repo_root))
    cfg_rel = str(config_path.relative_to(repo_root))
    libpaths = _resolve_renv_libpaths(rscript_exe, repo_root)
    worker_env = dict(os.environ)
    worker_env["R_LIBS"] = libpaths
    worker_env["R_LIBS_USER"] = libpaths

    def _run_one(sc_id: str) -> tuple[str, str]:
        cmd = [
            str(rscript_exe),
            str(r_script_rel),
            "--bio010-dir",
            bio010_rel,
            "--config-json",
            cfg_rel,
            "--scenario-id",
            sc_id,
        ]
        if sc_id == "Set_5a_combined_conservative_rrna90":
            cmd.append("--repro-check")
        res = subprocess.run(
            cmd,
            cwd=str(repo_root),
            env=worker_env,
            capture_output=True,
            text=True,
            check=False,
        )
        if res.returncode != 0:
            raise RuntimeError(
                f"R fgsea worker failed for {sc_id} (exit={res.returncode}):\n"
                f"STDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
            )
        return sc_id, res.stdout.strip()

    stdout_lines: list[str] = []
    with ThreadPoolExecutor(max_workers=max_workers) as pool:
        futures = {pool.submit(_run_one, sc_id): sc_id for sc_id in scenarios}
        for fut in as_completed(futures):
            sc_id, line = fut.result()
            stdout_lines.append(f"[{sc_id}] {line}")

    fgsea_dir = bio010_dir / "fgsea_results"
    diagnostics: dict[str, Any] = {}
    for sc_id in scenarios:
        diag_frag = fgsea_dir / f"{sc_id}__diag.json"
        diagnostics[sc_id] = json.loads(diag_frag.read_text(encoding="utf-8"))
        diag_frag.unlink()

    repro_frag = fgsea_dir / "reproducibility_check__diag.json"
    diagnostics["reproducibility_check_Set5a_Hallmark"] = json.loads(
        repro_frag.read_text(encoding="utf-8")
    )
    repro_frag.unlink()
    json_safe_write(bio010_dir / "r_fgsea_diagnostics.json", diagnostics)
    return "\n".join(sorted(stdout_lines))


def _jaccard(a: set[str], b: set[str]) -> float:
    if not a and not b:
        return 0.0
    union = a | b
    return len(a & b) / len(union) if union else 0.0


def cluster_redundant_pathways(
    fgsea_df: pd.DataFrame,
    fdr_cutoff: float = 0.05,
    jaccard_threshold: float = 0.35,
) -> tuple[pd.DataFrame, list[dict[str, Any]]]:
    """Cluster BH-significant pathways in one collection by leading-edge Jaccard similarity."""
    sig = fgsea_df[fgsea_df["padj"] < fdr_cutoff].copy()
    if sig.empty:
        return pd.DataFrame(), []
    sig["abs_nes"] = sig["NES"].abs()
    sig = sig.sort_values(["padj", "abs_nes"], ascending=[True, False]).reset_index(drop=True)

    le_sets = {
        row["pathway"]: set(str(row["leading_edge_gene_ids"]).split(";")) - {""}
        for _, row in sig.iterrows()
    }
    names = sig["pathway"].tolist()
    adj: dict[str, set[str]] = {n: set() for n in names}
    max_jacc: dict[str, float] = {n: 0.0 for n in names}
    max_partner: dict[str, str] = {n: "" for n in names}

    for i, p1 in enumerate(names):
        for p2 in names[i + 1 :]:
            j = _jaccard(le_sets[p1], le_sets[p2])
            if j > max_jacc[p1]:
                max_jacc[p1] = j
                max_partner[p1] = p2
            if j > max_jacc[p2]:
                max_jacc[p2] = j
                max_partner[p2] = p1
            if j >= jaccard_threshold:
                adj[p1].add(p2)
                adj[p2].add(p1)

    visited: set[str] = set()
    clusters: list[dict[str, Any]] = []
    pathway_to_cluster: dict[str, str] = {}
    cluster_idx = 0
    for n in names:
        if n in visited:
            continue
        cluster_idx += 1
        cid = f"CL_{cluster_idx:03d}"
        stack = [n]
        members: list[str] = []
        while stack:
            curr = stack.pop()
            if curr in visited:
                continue
            visited.add(curr)
            members.append(curr)
            stack.extend(sorted(adj[curr] - visited))
        members_df = sig[sig["pathway"].isin(members)].sort_values(
            ["padj", "abs_nes"], ascending=[True, False]
        )
        rep = str(members_df.iloc[0]["pathway"])
        union_le = set().union(*(le_sets[m] for m in members))
        for m in members_df["pathway"].tolist():
            pathway_to_cluster[m] = cid
        clusters.append(
            {
                "cluster_id": cid,
                "representative_pathway": rep,
                "representative_direction": "Up" if members_df.iloc[0]["NES"] > 0 else "Down",
                "representative_nes": round(float(members_df.iloc[0]["NES"]), 4),
                "representative_padj": float(members_df.iloc[0]["padj"]),
                "n_member_pathways": len(members),
                "union_leading_edge_genes": len(union_le),
                "member_pathways": members_df["pathway"].tolist(),
            }
        )

    sig["redundancy_cluster_id"] = sig["pathway"].map(pathway_to_cluster)
    sig["max_leading_edge_jaccard_other_sig"] = [round(max_jacc[p], 4) for p in names]
    sig["most_overlapping_sig_pathway"] = [max_partner[p] for p in names]
    return sig, clusters


def classify_pathway_stability_tier(
    primary_nes: float,
    primary_padj: float,
    core_rows: dict[str, dict[str, Any]],
) -> tuple[str, bool, bool]:
    """Classify a pathway into one of the 5 BIO-010 stability tiers."""
    primary_sign = primary_nes > 0
    same_sign_flags: list[bool] = []
    sig_flags: list[bool] = []
    direction_flipped = False
    flagged_sensitive = False

    for sc_id in CORE_GOVERNANCE_SCENARIOS:
        row = core_rows.get(sc_id)
        if row is None or pd.isna(row.get("NES")) or pd.isna(row.get("padj")):
            same_sign_flags.append(False)
            sig_flags.append(False)
            continue
        sc_sign = float(row["NES"]) > 0
        sc_sig = float(row["padj"]) < 0.05
        is_same = sc_sign == primary_sign
        same_sign_flags.append(is_same)
        sig_flags.append(is_same and sc_sig)
        if not is_same:
            direction_flipped = True
        if sc_id in FLAGGED_SAMPLE_SCENARIOS and ((not is_same) or (not sc_sig)):
            flagged_sensitive = True

    set5b_row = core_rows.get("Set_5b_combined_conservative_rrna50")
    set5b_same = bool(
        set5b_row is not None
        and not pd.isna(set5b_row.get("NES"))
        and ((float(set5b_row["NES"]) > 0) == primary_sign)
    )
    set5b_sig = bool(set5b_same and set5b_row is not None and float(set5b_row["padj"]) < 0.05)

    n_same = sum(same_sign_flags)
    n_sig = sum(sig_flags)

    if primary_padj >= 0.05:
        tier = (
            "directionally_consistent"
            if (n_same >= 4 and set5b_same and not direction_flipped)
            else "not_reproducible_across_sensitivities"
        )
    elif n_same == len(CORE_GOVERNANCE_SCENARIOS) and n_sig >= 4 and set5b_sig:
        tier = "statistically_significant_across_scenarios"
    elif direction_flipped or flagged_sensitive or not set5b_same:
        tier = "sensitive_to_sample_governance"
    elif n_same >= 4 and set5b_same and n_sig >= 1:
        tier = "directionally_consistent"
    elif n_sig == 0:
        tier = "primary_only"
    else:
        tier = "not_reproducible_across_sensitivities"

    return tier, direction_flipped, flagged_sensitive


def summarize_pathway_stability_and_redundancy(
    fgsea_tables: dict[tuple[str, str], pd.DataFrame],
    primary_de_df: pd.DataFrame,
    ora_tables: dict[str, pd.DataFrame] | None = None,
) -> dict[str, Any]:
    """Synthesize cross-scenario pathway stability, leading-edge genes, and redundancy clusters."""
    primary_id = "Set_5a_combined_conservative_rrna90"
    de_lookup = primary_de_df.copy()
    de_lookup["gene_id_str"] = de_lookup["gene_id"].astype(str)
    de_lookup = de_lookup.set_index("gene_id_str")

    all_stability_rows: list[dict[str, Any]] = []
    all_le_rows: list[dict[str, Any]] = []
    redundancy_by_collection: dict[str, Any] = {}
    ora_concordance_summary: dict[str, Any] = {}

    for collection_id in ("Hallmark", "Reactome", "GO_BP"):
        primary_df = fgsea_tables[(primary_id, collection_id)].copy()
        primary_df["abs_nes"] = primary_df["NES"].abs()
        primary_df = primary_df.sort_values(["padj", "abs_nes"], ascending=[True, False])

        # Redundancy clustering on Set_5a FDR < 0.05 pathways
        sig_clustered, clusters = cluster_redundant_pathways(primary_df)
        redundancy_by_collection[collection_id] = {
            "n_sig_fdr005": int((primary_df["padj"] < 0.05).sum()),
            "n_redundancy_clusters_jaccard035": len(clusters),
            "clusters": clusters,
        }
        cluster_map = (
            dict(zip(sig_clustered["pathway"], sig_clustered["redundancy_cluster_id"], strict=True))
            if not sig_clustered.empty
            else {}
        )

        # Index each scenario result for fast lookup
        scenario_maps: dict[str, dict[str, dict[str, Any]]] = {}
        for sc_id, _, _, _ in BIO010_SCENARIOS:
            df = fgsea_tables[(sc_id, collection_id)]
            scenario_maps[sc_id] = {str(r["pathway"]): r for r in df.to_dict(orient="records")}

        # ORA lookup if provided
        ora_up_map: dict[str, dict[str, Any]] = {}
        ora_dn_map: dict[str, dict[str, Any]] = {}
        if ora_tables and collection_id in ora_tables:
            odf = ora_tables[collection_id]
            ora_up_map = {
                str(r["pathway"]): r
                for r in odf[odf["direction"] == "Up"].to_dict(orient="records")
            }
            ora_dn_map = {
                str(r["pathway"]): r
                for r in odf[odf["direction"] == "Down"].to_dict(orient="records")
            }

        for _, prow in primary_df.iterrows():
            pw = str(prow["pathway"])
            p_nes = float(prow["NES"])
            p_padj = float(prow["padj"])
            p_le = set(str(prow["leading_edge_gene_ids"]).split(";")) - {""}
            direction = "Up" if p_nes > 0 else "Down"
            core_rows = {sc_id: scenario_maps[sc_id].get(pw) for sc_id in CORE_GOVERNANCE_SCENARIOS}
            tier, dir_flip, flag_sens = classify_pathway_stability_tier(p_nes, p_padj, core_rows)

            rec: dict[str, Any] = {
                "collection_id": collection_id,
                "pathway": pw,
                "primary_direction": direction,
                "primary_size": int(prow["size"]),
                "primary_NES": round(p_nes, 4),
                "primary_pval": float(prow["pval"]),
                "primary_padj": p_padj,
                "primary_leading_edge_size": int(prow["leading_edge_size"]),
                "primary_leading_edge_fraction": round(float(prow["leading_edge_fraction"]), 4),
                "stability_tier": tier,
                "direction_flipped_in_core": dir_flip,
                "sensitive_to_flagged_samples": flag_sens,
                "redundancy_cluster_id": cluster_map.get(pw, ""),
            }

            n_sig_10 = 0
            n_same_10 = 0
            for sc_id, _, _, _ in BIO010_SCENARIOS:
                srow = scenario_maps[sc_id].get(pw)
                short = sc_id.split("_")[0] + "_" + sc_id.split("_")[1] if "_" in sc_id else sc_id
                if sc_id == "Set_5a_equal_sample_weighted":
                    short = "Set5a_EW"
                elif sc_id == "Set_5a_edgeR_QLF":
                    short = "Set5a_QLF"
                elif sc_id == "Set_5a_excl_RL":
                    short = "Set5a_noRL"
                elif sc_id == "Set_5a_AL_CA_only":
                    short = "Set5a_ALCA"
                if srow is not None:
                    sc_nes = float(srow["NES"])
                    sc_padj = float(srow["padj"])
                    sc_le = set(str(srow["leading_edge_gene_ids"]).split(";")) - {""}
                    rec[f"{short}_NES"] = round(sc_nes, 4)
                    rec[f"{short}_padj"] = sc_padj
                    rec[f"{short}_le_jaccard"] = round(_jaccard(p_le, sc_le), 4)
                    if (sc_nes > 0) == (p_nes > 0):
                        n_same_10 += 1
                        if sc_padj < 0.05:
                            n_sig_10 += 1
                else:
                    rec[f"{short}_NES"] = None
                    rec[f"{short}_padj"] = None
                    rec[f"{short}_le_jaccard"] = None

            rec["n_scenarios_same_sign_of_10"] = n_same_10
            rec["n_scenarios_fdr005_same_sign_of_10"] = n_sig_10

            # Leading-edge summary statistics on primary enriched pathways (padj < 0.05)
            ora_map = ora_up_map if direction == "Up" else ora_dn_map
            orow = ora_map.get(pw)
            rec["ora_fdr005_adj_p"] = float(orow["adj_p_value"]) if orow is not None else None
            rec["ora_overlap_count"] = int(orow["overlap_count"]) if orow is not None else 0
            all_stability_rows.append(rec)

            if p_padj < 0.05:
                le_ordered = [g for g in str(prow["leading_edge_gene_ids"]).split(";") if g]
                top_syms: list[str] = []
                lodo_stable_cnt = 0
                fdr05_cnt = 0
                same_dir_cnt = 0
                abs_t_sum = 0.0
                abs_t_top3 = 0.0
                for idx_g, gid in enumerate(le_ordered):
                    if gid in de_lookup.index:
                        grow = de_lookup.loc[gid]
                        tval = float(grow["test_stat"])
                        abs_t_sum += abs(tval)
                        if idx_g < 3:
                            abs_t_top3 += abs(tval)
                            top_syms.append(f"{grow['symbol']}({tval:+.2f})")
                        if bool(grow.get("lodo_sign_stable", False)):
                            lodo_stable_cnt += 1
                        if float(grow["adj_p_value"]) < 0.05:
                            fdr05_cnt += 1
                        if (tval > 0) == (p_nes > 0):
                            same_dir_cnt += 1
                top3_share = (abs_t_top3 / abs_t_sum) if abs_t_sum > 0 else 0.0
                all_le_rows.append(
                    {
                        "collection_id": collection_id,
                        "pathway": pw,
                        "direction": direction,
                        "stability_tier": tier,
                        "redundancy_cluster_id": cluster_map.get(pw, ""),
                        "primary_NES": round(p_nes, 4),
                        "primary_padj": p_padj,
                        "pathway_size": int(prow["size"]),
                        "leading_edge_size": len(le_ordered),
                        "leading_edge_fraction": round(float(prow["leading_edge_fraction"]), 4),
                        "le_n_primary_fdr005": fdr05_cnt,
                        "le_n_lodo_sign_stable": lodo_stable_cnt,
                        "le_n_same_direction": same_dir_cnt,
                        "top3_abs_t_concentration": round(top3_share, 4),
                        "top3_genes_tstat": "; ".join(top_syms),
                        "all_leading_edge_symbols": ";".join(
                            str(de_lookup.loc[g, "symbol"]) if g in de_lookup.index else g
                            for g in le_ordered
                        ),
                    }
                )

        if ora_tables and collection_id in ora_tables:
            odf = ora_tables[collection_id]
            fg_sig = set(primary_df[primary_df["padj"] < 0.05]["pathway"].astype(str))
            ora_sig = set(odf[odf["adj_p_value"] < 0.05]["pathway"].astype(str))
            ora_concordance_summary[collection_id] = {
                "fgsea_fdr005_count": len(fg_sig),
                "ora_fdr005_count": len(ora_sig),
                "both_fdr005_count": len(fg_sig & ora_sig),
                "fgsea_only_fdr005_count": len(fg_sig - ora_sig),
                "ora_only_fdr005_count": len(ora_sig - fg_sig),
            }

    stability_df = pd.DataFrame(all_stability_rows)
    le_df = pd.DataFrame(all_le_rows)
    tier_counts = (
        stability_df[stability_df["primary_padj"] < 0.05]
        .groupby(["collection_id", "stability_tier"])
        .size()
        .unstack(fill_value=0)
        .to_dict(orient="index")
        if not stability_df.empty
        else {}
    )
    return {
        "stability_df": stability_df,
        "leading_edge_df": le_df,
        "redundancy_by_collection": redundancy_by_collection,
        "stability_tier_counts_primary_sig": tier_counts,
        "ora_vs_fgsea_summary": ora_concordance_summary,
    }


def generate_bio010_figures(
    bio010_dir: Path,
    stability_df: pd.DataFrame,
    ora_tables: dict[str, pd.DataFrame],
    redundancy_by_collection: dict[str, Any],
) -> list[str]:
    """Generate 4 publication-grade diagnostic PNG figures under bio010_dir/figures."""
    fig_dir = bio010_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    generated: list[str] = []

    # Figure 1: Hallmark NES heatmap across all 10 scenarios
    hm = stability_df[stability_df["collection_id"] == "Hallmark"].copy()
    hm = hm[
        (hm["primary_padj"] < 0.10)
        | (hm["Set_5b_padj"].fillna(1.0) < 0.10)
        | (hm["Set_1_padj"].fillna(1.0) < 0.10)
    ].copy()
    hm = hm.sort_values("primary_NES", ascending=True)
    sc_prefixes = [
        ("Set_5a", "Set 5a\nPrimary"),
        ("Set_5b", "Set 5b\nrRNA<=50%"),
        ("Set_1", "Set 1\nAll Flags"),
        ("Set_3", "Set 3\nID Filter"),
        ("Set_4", "Set 4\nNo Dup"),
        ("Set5a_EW", "Set 5a\nEq Weight"),
        ("Set5a_QLF", "Set 5a\nedgeR QLF"),
        ("Set_2a", "Set 2a\nTech Only"),
        ("Set5a_noRL", "Set 5a\nexcl RL"),
        ("Set5a_ALCA", "Set 5a\nAL+CA"),
    ]
    if not hm.empty:
        mat = hm[[f"{p}_NES" for p, _ in sc_prefixes]].to_numpy(dtype=float)
        padj_mat = hm[[f"{p}_padj" for p, _ in sc_prefixes]].to_numpy(dtype=float)
        labels = [pw.removeprefix("HALLMARK_").replace("_", " ") for pw in hm["pathway"]]
        fig, ax = plt.subplots(figsize=(13.5, max(5.5, 0.36 * len(labels) + 1.5)), dpi=200)
        im = ax.imshow(mat, cmap="RdBu_r", vmin=-3.0, vmax=3.0, aspect="auto")
        ax.set_xticks(range(len(sc_prefixes)))
        ax.set_xticklabels([lbl for _, lbl in sc_prefixes], fontsize=8.5)
        ax.set_yticks(range(len(labels)))
        ax.set_yticklabels(labels, fontsize=8.5)
        for i in range(mat.shape[0]):
            for j in range(mat.shape[1]):
                val = mat[i, j]
                pv = padj_mat[i, j]
                star = "**" if pv < 0.01 else ("*" if pv < 0.05 else "")
                txt_col = "white" if abs(val) >= 1.5 else "black"
                ax.text(
                    j,
                    i,
                    f"{val:+.2f}{star}",
                    ha="center",
                    va="center",
                    fontsize=7.0,
                    color=txt_col,
                )
        cbar = fig.colorbar(im, ax=ax, shrink=0.8)
        cbar.set_label("Normalized Enrichment Score (NES)", fontsize=9)
        ax.set_title(
            "MSigDB Hallmark Enrichment (NES) Across Sensitivities (* FDR<0.05, ** <0.01)",
            fontsize=11,
            pad=10,
        )
        fig.tight_layout()
        p1 = fig_dir / "fig01_hallmark_sensitivity_heatmap.png"
        fig.savefig(p1, dpi=200)
        plt.close(fig)
        generated.append(p1.name)

    # Figure 2: Top Reactome Up & Down Pathways by primary padj & stability tier
    rc = stability_df[stability_df["collection_id"] == "Reactome"].copy()
    rc_up = rc[(rc["primary_NES"] > 0) & (rc["primary_padj"] < 0.05)].nsmallest(
        15, ["primary_padj", "primary_NES"]
    )
    rc_dn = rc[(rc["primary_NES"] < 0) & (rc["primary_padj"] < 0.05)].nsmallest(
        15, ["primary_padj", "primary_NES"]
    )
    rc_sub = pd.concat([rc_dn.sort_values("primary_NES"), rc_up.sort_values("primary_NES")])
    tier_colors = {
        "statistically_significant_across_scenarios": "#1b7837",
        "directionally_consistent": "#2166ac",
        "sensitive_to_sample_governance": "#d95f02",
        "primary_only": "#7570b3",
        "not_reproducible_across_sensitivities": "#666666",
    }
    if not rc_sub.empty:
        fig, ax = plt.subplots(figsize=(12.5, max(6.5, 0.32 * len(rc_sub) + 1.5)), dpi=200)
        y_pos = np.arange(len(rc_sub))
        cols = [tier_colors.get(t, "#666666") for t in rc_sub["stability_tier"]]
        ax.barh(y_pos, rc_sub["primary_NES"], color=cols, edgecolor="black", linewidth=0.4)
        ax.axvline(0.0, color="black", linewidth=0.8)
        rc_labels = [
            pw.removeprefix("REACTOME_").replace("_", " ")[:62] for pw in rc_sub["pathway"]
        ]
        ax.set_yticks(y_pos)
        ax.set_yticklabels(rc_labels, fontsize=8)
        ax.set_xlabel("Set 5a fgseaMultilevel Normalized Enrichment Score (NES)", fontsize=9.5)
        ax.set_title(
            "Top Enriched MSigDB Reactome Pathways (Set 5a FDR < 0.05, Colored by Stability Tier)",
            fontsize=11,
        )
        handles = [
            plt.Line2D([0], [0], color=col, lw=6, label=tier.replace("_", " "))
            for tier, col in tier_colors.items()
            if tier in set(rc_sub["stability_tier"])
        ]
        ax.legend(handles=handles, loc="lower right", fontsize=8, frameon=True)
        fig.tight_layout()
        p2 = fig_dir / "fig02_reactome_top_pathways_and_stability.png"
        fig.savefig(p2, dpi=200)
        plt.close(fig)
        generated.append(p2.name)

    # Figure 3: fgsea vs Directional ORA -log10(padj) & Redundancy Cluster Summary
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.5), dpi=200)
    rc_all = stability_df[stability_df["collection_id"] == "Reactome"].copy()
    rc_all["fgsea_mlog10"] = -np.log10(np.clip(rc_all["primary_padj"], 1e-12, 1.0))
    ora_vals = rc_all["ora_fdr005_adj_p"].fillna(1.0).astype(float)
    rc_all["ora_mlog10"] = -np.log10(np.clip(ora_vals, 1e-12, 1.0))
    colors_p3 = ["#b2182b" if n > 0 else "#2166ac" for n in rc_all["primary_NES"]]
    axes[0].scatter(rc_all["fgsea_mlog10"], rc_all["ora_mlog10"], c=colors_p3, alpha=0.55, s=18)
    thresh = -np.log10(0.05)
    axes[0].axvline(thresh, color="black", linestyle="--", linewidth=0.9, label="FDR = 0.05")
    axes[0].axhline(thresh, color="black", linestyle="--", linewidth=0.9)
    axes[0].set_xlabel("fgseaMultilevel -log10(BH FDR)", fontsize=9.5)
    axes[0].set_ylabel("Directional Hypergeometric ORA -log10(BH FDR)", fontsize=9.5)
    axes[0].set_title("Reactome: Ranked fgsea vs Directional ORA (Red=Up, Blue=Down)", fontsize=10)
    axes[0].legend(fontsize=8)

    # Panel B: Redundancy compression (Total FDR<0.05 vs Jaccard>=0.35 clusters)
    col_names = ["Hallmark", "Reactome", "GO_BP"]
    sig_cnts = [redundancy_by_collection[c]["n_sig_fdr005"] for c in col_names]
    cl_cnts = [redundancy_by_collection[c]["n_redundancy_clusters_jaccard035"] for c in col_names]
    x = np.arange(len(col_names))
    w = 0.35
    b1 = axes[1].bar(x - w / 2, sig_cnts, w, label="Raw FDR < 0.05 Pathways", color="#4575b4")
    b2 = axes[1].bar(
        x + w / 2, cl_cnts, w, label="Leading-Edge Clusters (Jaccard >= 0.35)", color="#1b7837"
    )
    for bars in (b1, b2):
        for bar in bars:
            h = bar.get_height()
            axes[1].text(
                bar.get_x() + bar.get_width() / 2,
                h + max(sig_cnts) * 0.015,
                f"{int(h)}",
                ha="center",
                va="bottom",
                fontsize=8.5,
            )
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(["MSigDB Hallmark", "Reactome", "GO:BP (Secondary)"], fontsize=9)
    axes[1].set_ylabel("Count of Pathways / Clusters", fontsize=9.5)
    axes[1].set_title("Leading-Edge Redundancy Compression (Set 5a FDR < 0.05)", fontsize=10)
    axes[1].legend(fontsize=8)
    fig.tight_layout()
    p3 = fig_dir / "fig03_fgsea_vs_ora_and_redundancy.png"
    fig.savefig(p3, dpi=200)
    plt.close(fig)
    generated.append(p3.name)

    # Figure 4: Stage pooling (Set 5a vs Set 5b vs AL+CA) NES concordance + top GO:BP clusters
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.5), dpi=200)
    rc_valid = rc_all.dropna(subset=["Set_5b_NES", "Set5a_ALCA_NES"]).copy()
    axes[0].scatter(
        rc_valid["primary_NES"],
        rc_valid["Set_5b_NES"],
        alpha=0.45,
        s=14,
        color="#2166ac",
        label="Set 5b (rRNA <= 50%, 7 donors)",
    )
    axes[0].scatter(
        rc_valid["primary_NES"],
        rc_valid["Set5a_ALCA_NES"],
        alpha=0.40,
        s=14,
        color="#d95f02",
        label="Set 5a AL+CA only (6 donors)",
    )
    lim = max(3.2, float(rc_valid["primary_NES"].abs().max()) + 0.2)
    axes[0].plot([-lim, lim], [-lim, lim], "k--", linewidth=0.9)
    axes[0].axhline(0, color="gray", linewidth=0.6)
    axes[0].axvline(0, color="gray", linewidth=0.6)
    axes[0].set_xlabel("Set 5a Primary NES (Reactome)", fontsize=9.5)
    axes[0].set_ylabel("Sensitivity NES (Reactome)", fontsize=9.5)
    axes[0].set_title("Reactome NES Stability: Strict QC (Set 5b) & AL+CA Pooling", fontsize=10)
    axes[0].legend(fontsize=8)

    # Panel B: Top 12 GO:BP redundancy cluster representatives by |NES| (FDR < 0.05)
    gobp = stability_df[
        (stability_df["collection_id"] == "GO_BP") & (stability_df["primary_padj"] < 0.05)
    ].copy()
    rep_names = {c["representative_pathway"] for c in redundancy_by_collection["GO_BP"]["clusters"]}
    gobp_reps = gobp[gobp["pathway"].isin(rep_names)].copy()
    gobp_reps["abs_nes"] = gobp_reps["primary_NES"].abs()
    gobp_up = gobp_reps[gobp_reps["primary_NES"] > 0].nlargest(7, "abs_nes")
    gobp_dn = gobp_reps[gobp_reps["primary_NES"] < 0].nlargest(7, "abs_nes")
    gobp_show = pd.concat([gobp_dn.sort_values("primary_NES"), gobp_up.sort_values("primary_NES")])
    if not gobp_show.empty:
        yp = np.arange(len(gobp_show))
        c4 = ["#b2182b" if n > 0 else "#2166ac" for n in gobp_show["primary_NES"]]
        axes[1].barh(yp, gobp_show["primary_NES"], color=c4, edgecolor="black", linewidth=0.4)
        axes[1].axvline(0, color="black", linewidth=0.8)
        axes[1].set_yticks(yp)
        axes[1].set_yticklabels(
            [p.removeprefix("GOBP_").replace("_", " ")[:48] for p in gobp_show["pathway"]],
            fontsize=7.8,
        )
        axes[1].set_xlabel("Set 5a NES", fontsize=9.5)
        axes[1].set_title(
            "Secondary GO:BP Representative Cluster Leaders (FDR < 0.05)", fontsize=10
        )
    fig.tight_layout()
    p4 = fig_dir / "fig04_stage_pooling_and_gobp_summary.png"
    fig.savefig(p4, dpi=200)
    plt.close(fig)
    generated.append(p4.name)

    return generated
