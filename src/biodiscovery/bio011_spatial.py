"""BIO-011 GSE279181 spatial acquisition, QC, donor governance, and cross-modality scoring."""

from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path
from typing import Any

import anndata as ad
import httpx
import matplotlib
import numpy as np
import pandas as pd
import yaml
from scipy import sparse

from biodiscovery.acquisition import compute_sha256, utc_now_iso
from biodiscovery.bio009_de import json_safe_write

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

BIO011_SPEC_VERSION = "0.1.0-frozen-proposal"
BIO011_RELATIVE_DIR = "data/interim/geo/GSE279181/bio-011"
BIO011_RAW_RELATIVE_DIR = "data/raw/geo/GSE279181"
BIO011_SPEC_RELATIVE_PATH = "docs/analysis/bio-011-spatial-analysis-specification.yaml"
GEO_FILELIST_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE279nnn/GSE279181/suppl/filelist.txt"

CONFIRMED_GSE138614_OVERLAP_DONORS = {"MS549", "PDCO40"}
EXCLUDED_CONTROL_DONORS = {"CO96"}
WM_LESION_NICHES = ("PPWM", "LR", "LC")
CONTAMINANT_OR_NON_LESION_NICHES = ("GM", "EP", "Ependym")
PRIMARY_CONTRASTS = ("LR_vs_PPWM", "LC_vs_PPWM", "LR_vs_LC")

CROSS_MODALITY_TIERS = (
    "spatially_coherent_descriptive_support",
    "donor_consistent_spatial_support",
    "niche_specific_support",
    "inconclusive",
    "contradictory",
    "not_assessable",
)

# Strictly locked from BIO-010 pathways BEFORE any spatial evaluation
LOCKED_PROGRAM_DEFINITIONS: list[dict[str, Any]] = [
    {
        "program_id": "P01_adaptive_immune",
        "program_label": "Adaptive Immune Response",
        "bio010_direction": "Up",
        "bio010_pathways": [
            ("Hallmark", "HALLMARK_ALLOGRAFT_REJECTION"),
            (
                "Reactome",
                "REACTOME_IMMUNOREGULATORY_INTERACTIONS_BETWEEN_A_LYMPHOID_AND_A_NON_LYMPHOID_CELL",
            ),
            ("GO_BP", "GOBP_ADAPTIVE_IMMUNE_RESPONSE"),
        ],
    },
    {
        "program_id": "P02_innate_immune",
        "program_label": "Innate Immune Response",
        "bio010_direction": "Up",
        "bio010_pathways": [
            ("Reactome", "REACTOME_NEUTROPHIL_DEGRANULATION"),
            ("Hallmark", "HALLMARK_INFLAMMATORY_RESPONSE"),
            ("GO_BP", "GOBP_REGULATION_OF_INNATE_IMMUNE_RESPONSE"),
        ],
    },
    {
        "program_id": "P03_complement",
        "program_label": "Complement Cascade",
        "bio010_direction": "Up",
        "bio010_pathways": [
            ("Hallmark", "HALLMARK_COMPLEMENT"),
            ("Reactome", "REACTOME_COMPLEMENT_CASCADE"),
            ("Reactome", "REACTOME_INITIAL_TRIGGERING_OF_COMPLEMENT"),
        ],
    },
    {
        "program_id": "P04_cytokine_signaling",
        "program_label": "Cytokine & Interferon Signaling",
        "bio010_direction": "Up",
        "bio010_pathways": [
            ("Hallmark", "HALLMARK_INTERFERON_GAMMA_RESPONSE"),
            ("Hallmark", "HALLMARK_TNFA_SIGNALING_VIA_NFKB"),
            ("Reactome", "REACTOME_SIGNALING_BY_INTERLEUKINS"),
            ("Hallmark", "HALLMARK_INTERFERON_ALPHA_RESPONSE"),
        ],
    },
    {
        "program_id": "P05_ecm_vascular",
        "program_label": "Extracellular Matrix & Vascular Remodeling",
        "bio010_direction": "Up",
        "bio010_pathways": [
            ("Hallmark", "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"),
            ("Reactome", "REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION"),
            ("Reactome", "REACTOME_CELL_SURFACE_INTERACTIONS_AT_THE_VASCULAR_WALL"),
            ("Hallmark", "HALLMARK_ANGIOGENESIS"),
        ],
    },
    {
        "program_id": "P06_oligodendrocyte_myelin",
        "program_label": "Oligodendrocyte & Myelin Processes",
        "bio010_direction": "Down",
        "bio010_pathways": [
            ("GO_BP", "GOBP_MYELIN_ASSEMBLY"),
            ("GO_BP", "GOBP_OLIGODENDROCYTE_DIFFERENTIATION"),
            ("GO_BP", "GOBP_REGULATION_OF_MYELINATION"),
        ],
    },
    {
        "program_id": "P07_neuronal_ensheathment",
        "program_label": "Neuronal Ensheathment",
        "bio010_direction": "Down",
        "bio010_pathways": [
            ("GO_BP", "GOBP_ENSHEATHMENT_OF_NEURONS"),
        ],
    },
    {
        "program_id": "P08_cholesterol_sterol",
        "program_label": "Cholesterol & Sterol Biosynthesis",
        "bio010_direction": "Down",
        "bio010_pathways": [
            ("Reactome", "REACTOME_CHOLESTEROL_BIOSYNTHESIS"),
            ("Reactome", "REACTOME_ACTIVATION_OF_GENE_EXPRESSION_BY_SREBF_SREBP"),
            ("GO_BP", "GOBP_STEROL_BIOSYNTHETIC_PROCESS"),
        ],
    },
    {
        "program_id": "P09_mitochondrial_respiration",
        "program_label": "Mitochondrial Respiration & OXPHOS",
        "bio010_direction": "Down",
        "bio010_pathways": [
            ("Hallmark", "HALLMARK_OXIDATIVE_PHOSPHORYLATION"),
            ("Reactome", "REACTOME_RESPIRATORY_ELECTRON_TRANSPORT"),
            ("Reactome", "REACTOME_AEROBIC_RESPIRATION_AND_RESPIRATORY_ELECTRON_TRANSPORT"),
        ],
    },
]


def _jaccard(a: set[str], b: set[str]) -> float:
    if not a and not b:
        return 0.0
    union = a | b
    return len(a & b) / len(union) if union else 0.0


def build_locked_biological_programs_from_bio010(
    le_df: pd.DataFrame,
    stab_df: pd.DataFrame,
    de5a_df: pd.DataFrame,
    de1_df: pd.DataFrame | None = None,
) -> tuple[dict[str, dict[str, Any]], pd.DataFrame]:
    """Lock the 9 nonredundant BIO-010 leading-edge gene sets before touching spatial data."""
    le_idx = le_df.set_index(["collection_id", "pathway"])
    stab_idx = stab_df.set_index(["collection_id", "pathway"])

    sym_to_de: dict[str, dict[str, Any]] = {}
    for row in de5a_df.to_dict(orient="records"):
        sym = str(row["symbol"])
        sym_to_de[sym] = row

    set1_lfc_map: dict[str, float] = {}
    if de1_df is not None:
        for row in de1_df.to_dict(orient="records"):
            set1_lfc_map[str(row["symbol"])] = float(row["log2_fc"])

    programs: dict[str, dict[str, Any]] = {}
    program_gene_sets: dict[str, set[str]] = {}

    for pdef in LOCKED_PROGRAM_DEFINITIONS:
        pid = pdef["program_id"]
        expected_sign = 1.0 if pdef["bio010_direction"] == "Up" else -1.0
        source_records: list[dict[str, Any]] = []
        ordered_syms: list[str] = []
        seen_syms: set[str] = set()

        for cid, pw in pdef["bio010_pathways"]:
            if (cid, pw) not in le_idx.index or (cid, pw) not in stab_idx.index:
                raise KeyError(f"Missing BIO-010 pathway ({cid}, {pw}) required for {pid}.")
            lrow = le_idx.loc[(cid, pw)]
            srow = stab_idx.loc[(cid, pw)]
            syms = [
                s.strip() for s in str(lrow["all_leading_edge_symbols"]).split(";") if s.strip()
            ]
            for s in syms:
                if s not in seen_syms:
                    de_info = sym_to_de.get(s)
                    # Retain only genes concordant with the pathway's BIO-010 direction
                    if de_info is not None and (float(de_info["test_stat"]) * expected_sign) > 0:
                        seen_syms.add(s)
                        ordered_syms.append(s)
            source_records.append(
                {
                    "collection_id": cid,
                    "pathway": pw,
                    "primary_NES": round(float(srow["primary_NES"]), 4),
                    "primary_padj": float(srow["primary_padj"]),
                    "stability_tier": str(srow["stability_tier"]),
                    "n_scenarios_fdr005": int(srow["n_scenarios_fdr005_same_sign_of_10"]),
                    "redundancy_cluster_id": str(srow["redundancy_cluster_id"]),
                    "leading_edge_size": int(lrow["leading_edge_size"]),
                }
            )

        # Sort genes deterministically by primary |test_stat| descending
        ordered_syms.sort(
            key=lambda s: abs(float(sym_to_de[s]["test_stat"])),
            reverse=True,
        )

        # Tag governance-sensitive / LODO-unstable genes and Ensembl IDs
        gene_records: list[dict[str, Any]] = []
        gov_sensitive_syms: list[str] = []
        lodo_unstable_syms: list[str] = []
        for s in ordered_syms:
            drow = sym_to_de[s]
            lodo_ok = bool(drow.get("lodo_sign_stable", False))
            s1_lfc = set1_lfc_map.get(s)
            s1_flipped = s1_lfc is not None and ((s1_lfc > 0) != (float(drow["log2_fc"]) > 0))
            if not lodo_ok:
                lodo_unstable_syms.append(s)
            if s1_flipped or (not bool(drow.get("lodo_n_folds_fdr_lt_005", 0) >= 5)):
                gov_sensitive_syms.append(s)
            ens_raw = drow.get("ensembl_gene_id")
            ens_id = str(ens_raw) if pd.notna(ens_raw) and str(ens_raw) else ""
            gene_records.append(
                {
                    "symbol": s,
                    "entrez_gene_id": str(drow["gene_id"]),
                    "ensembl_gene_id": ens_id,
                    "bio009_log2_fc": round(float(drow["log2_fc"]), 4),
                    "bio009_test_stat": round(float(drow["test_stat"]), 4),
                    "bio009_adj_p_value": float(drow["adj_p_value"]),
                    "lodo_sign_stable": lodo_ok,
                    "set1_sign_flipped": s1_flipped,
                }
            )

        tiers = {sr["stability_tier"] for sr in source_records}
        if tiers == {"statistically_significant_across_scenarios"}:
            prog_tier = "statistically_significant_across_scenarios"
        elif "sensitive_to_sample_governance" in tiers:
            prog_tier = "mixed_incl_sensitive_to_sample_governance"
        else:
            prog_tier = "directionally_consistent"

        program_gene_sets[pid] = seen_syms
        programs[pid] = {
            "program_id": pid,
            "program_label": pdef["program_label"],
            "bio010_direction": pdef["bio010_direction"],
            "bio010_stability_summary": prog_tier,
            "source_pathways": source_records,
            "n_nonredundant_genes": len(ordered_syms),
            "n_lodo_sign_unstable_genes": len(lodo_unstable_syms),
            "lodo_sign_unstable_genes": lodo_unstable_syms,
            "n_governance_or_fdr_sensitive_genes": len(gov_sensitive_syms),
            "governance_sensitive_sample_genes": gov_sensitive_syms[:12],
            "genes": gene_records,
        }

    # Compute pairwise Jaccard overlap across the 9 locked programs
    overlap_rows: list[dict[str, Any]] = []
    pids = list(programs.keys())
    for i, p1 in enumerate(pids):
        for p2 in pids[i:]:
            s1 = program_gene_sets[p1]
            s2 = program_gene_sets[p2]
            overlap_rows.append(
                {
                    "program_a": p1,
                    "program_b": p2,
                    "n_a": len(s1),
                    "n_b": len(s2),
                    "n_intersection": len(s1 & s2),
                    "jaccard_similarity": round(_jaccard(s1, s2), 4),
                }
            )
    return programs, pd.DataFrame(overlap_rows)


def build_donor_reconciliation_table(
    gse279181_inv: pd.DataFrame,
    gse138614_inv: pd.DataFrame,
    slide_niche_summary: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Reconcile all 18 GSE279181 slides and 13 donors with GSE138614 overlap governance."""
    # Map bank donor IDs present in GSE138614
    gse138614_bank_ids: dict[str, str] = {}
    if "bank_donor_id" in gse138614_inv.columns and "donor_id" in gse138614_inv.columns:
        for _, r in gse138614_inv.iterrows():
            bid = str(r.get("bank_donor_id", "")).strip()
            did = str(r.get("donor_id", "")).strip()
            if bid and bid != "nan":
                gse138614_bank_ids[bid] = did

    niche_lookup: dict[str, dict[str, Any]] = {}
    if slide_niche_summary is not None and not slide_niche_summary.empty:
        for row in slide_niche_summary.to_dict(orient="records"):
            niche_lookup[str(row["sample_code"])] = row

    rows: list[dict[str, Any]] = []
    for rec in gse279181_inv.to_dict(orient="records"):
        donor = str(rec["ukmstb_donor_id"]).strip()
        sample_code = str(rec["sample_code"]).strip()
        condition = str(rec["condition_geo"]).strip()
        lesion = str(rec["lesion_type_geo"]).strip()
        overlap_status = str(rec["gse138614_overlap_status"]).strip()
        overlaps = donor in CONFIRMED_GSE138614_OVERLAP_DONORS

        if donor == "MS549":
            g13_map = gse138614_bank_ids.get("MS549", "MS7")
            map_conf = "confirmed_exact_bank_sex_age_pmi_duration"
        elif donor == "PDCO40":
            g13_map = gse138614_bank_ids.get("PDC40", "C5")
            map_conf = "confirmed_exact_bank_sex_age_cod"
        else:
            g13_map = "none"
            map_conf = "confirmed_non_overlapping_ukmstb"

        if overlaps:
            eligible_primary = False
            eligibility_role = "excluded_overlap_shared_cohort_sensitivity_only"
        elif donor in EXCLUDED_CONTROL_DONORS:
            eligible_primary = False
            eligibility_role = "excluded_parkinsons_control_violation"
        elif condition == "MS":
            eligible_primary = True
            eligibility_role = "primary_non_overlapping_ms_spatial"
        else:
            eligible_primary = False
            eligibility_role = "clean_non_overlapping_control_descriptive_only"

        nrow = niche_lookup.get(sample_code, {})
        avail_niches = str(nrow.get("available_wm_niches", "pending_h5ad_audit"))
        rows.append(
            {
                "spatial_donor_id": donor,
                "gsm_accession": str(rec["gsm_accession"]),
                "sample_code": sample_code,
                "paper_sample_id": str(rec["paper_sample_id"]),
                "block_id": str(rec["ukmstb_block_id"]),
                "visium_slide_id": str(rec["visium_slide_id"]),
                "visium_capture_area": str(rec["visium_capture_area"]),
                "visium_chip_slot": f"{rec['visium_slide_id']}-{rec['visium_capture_area']}",
                "visium_batch_table_s2": int(rec["visium_batch_table_s2"]),
                "condition": condition,
                "lesion_classification": lesion,
                "ms_subtype": str(rec.get("ms_subtype_meta_csv", "NA")),
                "sex": str(rec["sex_geo"]),
                "age": int(rec["age_geo"]),
                "rin_table_s2": float(rec["rin_table_s2"]),
                "pmi_hrs": (
                    float(rec["pmi_hrs_meta_csv"])
                    if pd.notna(rec.get("pmi_hrs_meta_csv"))
                    else None
                ),
                "available_niches": avail_niches,
                "gse138614_donor_mapping": g13_map,
                "mapping_confidence": map_conf,
                "overlaps_gse138614": overlaps,
                "overlap_evidence": overlap_status,
                "eligible_primary_spatial_corroboration": eligible_primary,
                "cohort_governance_role": eligibility_role,
                "audit_flag": str(rec.get("audit_flag", "")),
            }
        )
    return pd.DataFrame(rows)


def detect_chip_condition_confounding(reconciliation_df: pd.DataFrame) -> dict[str, Any]:
    """Audit physical Visium chip vs biological group / lesion-class confounding."""
    chip_summary: list[dict[str, Any]] = []
    for chip_id, grp in reconciliation_df.groupby("visium_slide_id"):
        lesions = sorted(grp["lesion_classification"].unique().tolist())
        donors = sorted(grp["spatial_donor_id"].unique().tolist())
        chip_summary.append(
            {
                "visium_slide_id": str(chip_id),
                "n_capture_areas": int(len(grp)),
                "lesion_classes": lesions,
                "single_condition_chip": len(lesions) == 1,
                "donors": donors,
            }
        )

    ci_rows = reconciliation_df[reconciliation_df["lesion_classification"] == "Chronic Active"]
    ca_chips = set(ci_rows["visium_slide_id"].tolist())
    msci_rows = reconciliation_df[reconciliation_df["lesion_classification"] == "Chronic Inactive"]
    msci_chips = set(msci_rows["visium_slide_id"].tolist())
    msci_non_overlap_donors = sorted(
        msci_rows[~msci_rows["overlaps_gse138614"]]["spatial_donor_id"].unique().tolist()
    )
    msci_complete_collinearity = len(msci_chips & ca_chips) == 0 and len(msci_chips) == 1

    return {
        "n_physical_chips": len(chip_summary),
        "n_single_condition_chips": sum(1 for c in chip_summary if c["single_condition_chip"]),
        "msci_chips": sorted(msci_chips),
        "msci_complete_chip_collinearity": msci_complete_collinearity,
        "msci_total_donors": int(msci_rows["spatial_donor_id"].nunique()),
        "msci_non_overlapping_donors": msci_non_overlap_donors,
        "ca_vs_ci_interdonor_estimable": False,
        "ca_vs_ci_block_reason": (
            "Blocked for confirmatory DE: Chronic Inactive (n=2 total, n=1 non-overlapping "
            f"{msci_non_overlap_donors}) sits 100% on physical chip {sorted(msci_chips)} "
            "with zero Chronic Active or Control sections."
        ),
        "chips": chip_summary,
    }


def _fetch_geo_h5ad_sizes() -> dict[str, int]:
    with httpx.Client(timeout=30.0, follow_redirects=True) as client:
        resp = client.get(GEO_FILELIST_URL)
        resp.raise_for_status()
    sizes: dict[str, int] = {}
    for ln in resp.text.splitlines()[1:]:
        parts = ln.split("\t")
        if len(parts) >= 4 and parts[1].endswith(".h5ad") and parts[2].isdigit():
            # filelist columns: Type, Name, Time, Size, Type
            pass
        if len(parts) >= 4 and parts[1].endswith(".h5ad"):
            try:
                sizes[parts[1].strip()] = int(parts[3].strip())
            except ValueError:
                continue
    return sizes


def acquire_gse279181_h5ads(
    repo_root: Path,
    inventory_df: pd.DataFrame,
    raw_rel_dir: str = BIO011_RAW_RELATIVE_DIR,
    verify_only: bool = False,
) -> dict[str, Any]:
    """Stream official per-GSM Visium .h5ad files into raw_rel_dir/original with SHA-256."""
    raw_dir = repo_root / raw_rel_dir
    orig_dir = raw_dir / "original"
    orig_dir.mkdir(parents=True, exist_ok=True)
    manifest_path = raw_dir / "acquisition-manifest.json"

    expected_files: list[dict[str, Any]] = []
    for rec in inventory_df.to_dict(orient="records"):
        gsm = str(rec["gsm_accession"]).strip()
        code = str(rec["sample_code"]).strip()
        prefix = f"{gsm[:7]}nnn"
        fname = f"{gsm}_visium_{code}.h5ad"
        url = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{prefix}/{gsm}/suppl/{fname}"
        expected_files.append(
            {
                "gsm_accession": gsm,
                "sample_code": code,
                "donor_id": str(rec["ukmstb_donor_id"]),
                "filename": fname,
                "url": url,
                "local_relative_path": (Path(raw_rel_dir) / "original" / fname).as_posix(),
            }
        )

    if verify_only:
        if not manifest_path.exists():
            raise FileNotFoundError(f"Missing GSE279181 acquisition manifest: {manifest_path}")
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        for entry in manifest["files"]:
            target = repo_root / entry["local_relative_path"]
            if not target.exists():
                raise FileNotFoundError(f"Missing raw h5ad file: {target}")
            if int(target.stat().st_size) != int(entry["file_size_bytes"]):
                raise ValueError(f"Byte-size mismatch for {target.name}")
            if compute_sha256(target) != entry["sha256"]:
                raise ValueError(f"SHA-256 mismatch for {target.name}")
        return manifest

    if manifest_path.exists():
        existing = json.loads(manifest_path.read_text(encoding="utf-8"))
        if len(existing.get("files", [])) == len(expected_files):
            all_ok = True
            for entry in existing["files"]:
                t = repo_root / entry["local_relative_path"]
                if not t.exists() or int(t.stat().st_size) != int(entry["file_size_bytes"]):
                    all_ok = False
                    break
                if compute_sha256(t) != entry["sha256"]:
                    all_ok = False
                    break
            if all_ok:
                return existing

    geo_sizes = _fetch_geo_h5ad_sizes()
    manifest_entries: list[dict[str, Any]] = []

    with httpx.Client(timeout=180.0, follow_redirects=True) as client:
        for spec in expected_files:
            fname = spec["filename"]
            target = orig_dir / fname
            expected_bytes = geo_sizes.get(fname)
            if target.exists() and target.stat().st_size > 0:
                if expected_bytes is not None and int(target.stat().st_size) != expected_bytes:
                    sz_got = target.stat().st_size
                    raise RuntimeError(
                        f"Existing file {fname} size {sz_got} != GEO {expected_bytes}"
                    )
                manifest_entries.append(
                    {
                        **spec,
                        "acquired_at_utc": utc_now_iso(),
                        "http_status": 200,
                        "geo_filelist_bytes": expected_bytes,
                        "file_size_bytes": int(target.stat().st_size),
                        "sha256": compute_sha256(target),
                        "published_source_checksum": None,
                        "status": "verified_existing",
                    }
                )
                continue

            tmp_path = orig_dir / f".{fname}.tmp"
            if tmp_path.exists():
                tmp_path.unlink()
            with client.stream("GET", spec["url"]) as resp:
                resp.raise_for_status()
                status_code = resp.status_code
                with tmp_path.open("wb") as handle:
                    for chunk in resp.iter_bytes(chunk_size=1048576):
                        if chunk:
                            handle.write(chunk)
            actual_bytes = int(tmp_path.stat().st_size)
            if actual_bytes == 0:
                tmp_path.unlink(missing_ok=True)
                raise RuntimeError(f"Empty download from {spec['url']}")
            if expected_bytes is not None and actual_bytes != expected_bytes:
                tmp_path.unlink(missing_ok=True)
                raise RuntimeError(
                    f"Incomplete download {fname}: {actual_bytes} != {expected_bytes}"
                )
            os.replace(tmp_path, target)
            manifest_entries.append(
                {
                    **spec,
                    "acquired_at_utc": utc_now_iso(),
                    "http_status": status_code,
                    "geo_filelist_bytes": expected_bytes,
                    "file_size_bytes": actual_bytes,
                    "sha256": compute_sha256(target),
                    "published_source_checksum": None,
                    "status": "downloaded_verified",
                }
            )

    manifest_doc = {
        "schema_version": "1.0.0",
        "ticket_id": "BIO-011",
        "dataset": "GSE279181",
        "source_repository": "NCBI GEO",
        "generated_at_utc": utc_now_iso(),
        "files": manifest_entries,
    }
    json_safe_write(manifest_path, manifest_doc)
    return manifest_doc


def extract_visium_raw_matrix_and_obs(
    adata: ad.AnnData,
    sample_code: str,
) -> tuple[sparse.csr_matrix, pd.Index, pd.DataFrame, pd.DataFrame, np.ndarray, str]:
    """Validate Visium AnnData schema and return integer raw UMI counts + cleaned metadata."""
    if adata.obs_names.duplicated().any():
        raise ValueError(f"Duplicate spot barcodes detected in {sample_code}.")
    if "spatial" not in adata.obsm:
        raise ValueError(f"Missing obsm['spatial'] coordinates in {sample_code}.")
    coords = np.asarray(adata.obsm["spatial"], dtype=float)
    if coords.ndim != 2 or coords.shape != (adata.n_obs, 2) or not np.isfinite(coords).all():
        raise ValueError(f"Invalid spatial coordinates in {sample_code}: shape={coords.shape}.")

    # Locate integer raw counts
    raw_source = ""
    raw_X: Any = None
    var_df: pd.DataFrame | None = None
    var_names: pd.Index | None = None

    candidates: list[tuple[str, Any, pd.Index, pd.DataFrame]] = []
    if "counts" in adata.layers:
        candidates.append(("layers['counts']", adata.layers["counts"], adata.var_names, adata.var))
    candidates.append(("X", adata.X, adata.var_names, adata.var))
    if adata.raw is not None:
        candidates.append(("raw.X", adata.raw.X, adata.raw.var_names, adata.raw.var))

    for label, mat, vnames, vdf in candidates:
        csr = mat.tocsr() if sparse.issparse(mat) else sparse.csr_matrix(mat)
        data_arr = csr.data
        if data_arr.size == 0:
            continue
        sample_vals = data_arr[: min(10000, data_arr.size)]
        is_nonneg = bool(np.all(sample_vals >= 0))
        is_int = bool(np.all(np.isclose(sample_vals, np.round(sample_vals), atol=1e-6)))
        if is_nonneg and is_int:
            raw_source = label
            raw_X = csr
            var_names = vnames
            var_df = vdf.copy()
            break

    if raw_X is None or var_names is None or var_df is None:
        raise RuntimeError(
            f"Could not verify integer non-negative raw UMI counts in {sample_code} h5ad."
        )

    obs_df = adata.obs.copy()
    # Clean gene annotation index (1:1 deduplication if needed)
    var_df["feature_symbol"] = var_names.astype(str)
    if "gene_ids" in var_df.columns:
        var_df["ensembl_gene_id"] = var_df["gene_ids"].astype(str)
    elif "ENSEMBL" in var_df.columns:
        var_df["ensembl_gene_id"] = var_df["ENSEMBL"].astype(str)
    else:
        var_df["ensembl_gene_id"] = ""

    return raw_X, var_names, var_df, obs_df, coords, raw_source


def classify_spot_niche(obs_df: pd.DataFrame) -> pd.Series:
    """Resolve spot pathology niche annotations cleanly into standard BIO-004/005 categories."""
    candidate_cols = [
        c for c in ("niches", "niche", "Pathology_annotation", "areas") if c in obs_df
    ]
    if not candidate_cols:
        raise ValueError(f"No spot niche column found in obs columns: {list(obs_df.columns)}")
    col = candidate_cols[0]
    raw_vals = obs_df[col].astype("object").where(obs_df[col].notna(), "Unassigned")
    cleaned = pd.Series([str(v).strip() for v in raw_vals], index=obs_df.index)
    cleaned = cleaned.replace({"": "Unassigned", "nan": "Unassigned", "None": "Unassigned"})
    return cleaned


def audit_and_aggregate_visium_slides(
    reconciliation_df: pd.DataFrame,
    h5ad_paths: dict[str, Path],
    min_umis_per_spot: int = 200,
    min_genes_per_spot: int = 200,
    max_mt_pct: float | None = None,
) -> dict[str, Any]:
    """Audit all 18 Visium slides, enforce WM purity & spot QC, and aggregate hierarchies."""
    spot_qc_rows: list[dict[str, Any]] = []
    slide_manifest_rows: list[dict[str, Any]] = []
    block_count_parts: list[pd.Series] = []
    block_meta_rows: list[dict[str, Any]] = []
    shared_var_ensembl: dict[str, str] = {}
    slide_raw_sources: dict[str, str] = {}
    duplicate_symbol_slides: dict[str, int] = {}

    # Pre-scan all slides (backed='r') to establish the deterministic UNION gene universe
    union_sym_set: set[str] = set()
    for rec in reconciliation_df.to_dict(orient="records"):
        sc_code = str(rec["sample_code"])
        a_ro = ad.read_h5ad(h5ad_paths[sc_code], backed="r")
        union_sym_set.update(a_ro.var_names.astype(str).tolist())
        if "gene_ids" in a_ro.var.columns:
            for sym_k, ens_v in zip(
                a_ro.var_names.astype(str), a_ro.var["gene_ids"].astype(str), strict=True
            ):
                shared_var_ensembl.setdefault(sym_k, ens_v)
        elif "ENSEMBL" in a_ro.var.columns:
            for sym_k, ens_v in zip(
                a_ro.var_names.astype(str), a_ro.var["ENSEMBL"].astype(str), strict=True
            ):
                shared_var_ensembl.setdefault(sym_k, ens_v)
    shared_var_symbols = sorted(union_sym_set)
    union_index_map = {s: idx for idx, s in enumerate(shared_var_symbols)}

    for rec in reconciliation_df.to_dict(orient="records"):
        sample_code = str(rec["sample_code"])
        donor = str(rec["spatial_donor_id"])
        block = str(rec["block_id"])
        condition = str(rec["condition"])
        lesion = str(rec["lesion_classification"])
        chip = str(rec["visium_slide_id"])
        overlaps = bool(rec["overlaps_gse138614"])
        eligible_ms = bool(rec["eligible_primary_spatial_corroboration"])

        adata = ad.read_h5ad(h5ad_paths[sample_code])
        raw_X, var_names, var_df, obs_df, coords, raw_src = extract_visium_raw_matrix_and_obs(
            adata, sample_code
        )
        slide_raw_sources[sample_code] = raw_src

        # Verify 1:1 unique feature symbols (never silently sum/collide ambiguous symbols)
        sym_list = var_df["feature_symbol"].tolist()
        dup_cnt = int(pd.Series(sym_list).duplicated().sum())
        duplicate_symbol_slides[sample_code] = dup_cnt
        if dup_cnt > 0:
            keep_mask = ~pd.Series(sym_list).duplicated(keep="first").to_numpy()
            raw_X = raw_X[:, keep_mask]
            var_df = var_df.iloc[keep_mask].copy()
            sym_list = var_df["feature_symbol"].tolist()

        for sym_k, ens_v in zip(var_df["feature_symbol"], var_df["ensembl_gene_id"], strict=True):
            if ens_v and sym_k not in shared_var_ensembl:
                shared_var_ensembl[sym_k] = ens_v

        niches = classify_spot_niche(obs_df)
        total_umis = np.asarray(raw_X.sum(axis=1)).ravel().astype(float)
        detected_genes = np.asarray((raw_X > 0).sum(axis=1)).ravel().astype(int)

        sym_upper = pd.Series(sym_list).str.upper()
        mt_mask = sym_upper.str.startswith("MT-").to_numpy()
        ribo_mask = (sym_upper.str.startswith("RPS") | sym_upper.str.startswith("RPL")).to_numpy()

        mt_umis = (
            np.asarray(raw_X[:, mt_mask].sum(axis=1)).ravel().astype(float)
            if mt_mask.any()
            else np.zeros_like(total_umis)
        )
        ribo_umis = (
            np.asarray(raw_X[:, ribo_mask].sum(axis=1)).ravel().astype(float)
            if ribo_mask.any()
            else np.zeros_like(total_umis)
        )
        denom = np.where(total_umis > 0, total_umis, 1.0)
        mt_pct = 100.0 * mt_umis / denom
        ribo_pct = 100.0 * ribo_umis / denom

        valid_niche_set = set(WM_LESION_NICHES) if condition == "MS" else {"WM"}
        is_unassigned = (niches == "Unassigned").to_numpy()
        is_other_niche = (
            ~niches.isin(valid_niche_set | set(CONTAMINANT_OR_NON_LESION_NICHES) | {"Unassigned"})
        ).to_numpy()
        low_umi = total_umis < min_umis_per_spot
        low_genes = detected_genes < min_genes_per_spot
        gt25_mt = mt_pct > 25.0
        high_mt = (
            (mt_pct > max_mt_pct) if max_mt_pct is not None else np.zeros_like(mt_pct, dtype=bool)
        )

        keep_spot = niches.isin(valid_niche_set).to_numpy() & (~low_umi) & (~low_genes) & (~high_mt)

        # Record counts across raw niches and explicit exclusions
        niche_counts_raw = niches.value_counts().to_dict()
        niche_counts_kept = pd.Series(niches[keep_spot]).value_counts().to_dict()
        avail_niches = sorted([k for k in valid_niche_set if niche_counts_kept.get(k, 0) >= 10])

        slide_manifest_rows.append(
            {
                "sample_code": sample_code,
                "gsm_accession": str(rec["gsm_accession"]),
                "donor_id": donor,
                "block_id": block,
                "visium_slide_id": chip,
                "condition": condition,
                "lesion_classification": lesion,
                "overlaps_gse138614": overlaps,
                "eligible_primary_ms": eligible_ms,
                "raw_spots": int(adata.n_obs),
                "kept_wm_spots": int(keep_spot.sum()),
                "excluded_gm_spots": int((niches == "GM").sum()),
                "excluded_ep_spots": int(niches.isin(["EP", "Ependym"]).sum()),
                "excluded_unassigned_spots": int(is_unassigned.sum()),
                "excluded_other_niche_spots": int(is_other_niche.sum()),
                "excluded_tech_qc_in_target_wm": int(
                    (niches.isin(valid_niche_set).to_numpy() & (~keep_spot)).sum()
                ),
                "n_ppwm_kept": int(niche_counts_kept.get("PPWM", 0)),
                "n_lr_kept": int(niche_counts_kept.get("LR", 0)),
                "n_lc_kept": int(niche_counts_kept.get("LC", 0)),
                "n_wm_kept": int(niche_counts_kept.get("WM", 0)),
                "n_vi_raw": int(niche_counts_raw.get("VI", 0)),
                "available_wm_niches": ";".join(avail_niches) if avail_niches else "none",
                "median_umi_kept": (
                    round(float(np.median(total_umis[keep_spot])), 1) if keep_spot.any() else 0.0
                ),
                "median_genes_kept": (
                    round(float(np.median(detected_genes[keep_spot])), 1)
                    if keep_spot.any()
                    else 0.0
                ),
                "median_mt_pct_kept": (
                    round(float(np.median(mt_pct[keep_spot])), 2) if keep_spot.any() else 0.0
                ),
                "raw_matrix_source": raw_src,
            }
        )

        spot_qc_rows.append(
            {
                "sample_code": sample_code,
                "donor_id": donor,
                "condition": condition,
                "lesion_classification": lesion,
                "raw_spots": int(adata.n_obs),
                "retained_wm_qc_pass": int(keep_spot.sum()),
                "excluded_gm": int((niches == "GM").sum()),
                "excluded_ep": int(niches.isin(["EP", "Ependym"]).sum()),
                "excluded_unassigned": int(is_unassigned.sum()),
                "excluded_vi_or_other": int(is_other_niche.sum()),
                "excluded_low_umi_or_genes_or_mt_wm": int(
                    (
                        niches.isin(valid_niche_set).to_numpy() & (low_umi | low_genes | high_mt)
                    ).sum()
                ),
                "median_umis_all": round(float(np.median(total_umis)), 1),
                "median_genes_all": round(float(np.median(detected_genes)), 1),
                "median_mt_pct_all": round(float(np.median(mt_pct)), 2),
                "n_spots_gt25pct_mt_target_wm": int(
                    (niches.isin(valid_niche_set).to_numpy() & gt25_mt).sum()
                ),
                "median_ribo_pct_all": round(float(np.median(ribo_pct)), 2),
                "coords_finite_and_unique": True,
            }
        )

        # Map slide features into deterministic shared UNION vector
        target_positions = np.array([union_index_map[s] for s in sym_list], dtype=np.int64)

        for niche_name in sorted(set(niches[keep_spot].tolist())):
            n_mask = keep_spot & (niches.to_numpy() == niche_name)
            if not n_mask.any():
                continue
            summed = np.asarray(raw_X[n_mask, :].sum(axis=0)).ravel().astype(np.int64)
            union_vec = np.zeros(len(shared_var_symbols), dtype=np.int64)
            union_vec[target_positions] = summed
            s_vec = pd.Series(union_vec, index=shared_var_symbols, dtype=np.int64)
            block_niche_id = f"{donor}__{block}__{niche_name}"
            block_count_parts.append((block_niche_id, s_vec))
            block_meta_rows.append(
                {
                    "block_niche_id": block_niche_id,
                    "sample_code": sample_code,
                    "donor_id": donor,
                    "block_id": block,
                    "visium_slide_id": chip,
                    "visium_batch_table_s2": int(rec["visium_batch_table_s2"]),
                    "condition": condition,
                    "lesion_classification": lesion,
                    "niche": niche_name,
                    "overlaps_gse138614": overlaps,
                    "eligible_primary_ms": eligible_ms,
                    "n_spots": int(n_mask.sum()),
                    "total_umis": int(s_vec.sum()),
                }
            )

    if not block_meta_rows:
        raise RuntimeError(
            "No spots passed WM niche and technical QC filtering across any Visium slide."
        )

    # Collapse slides within identical (donor, block, niche) FIRST (canonical Block x Niche)
    block_meta_df = pd.DataFrame(block_meta_rows)
    grouped_block_counts: dict[str, np.ndarray] = {}
    grouped_block_meta: list[dict[str, Any]] = []
    for bn_id, grp in block_meta_df.groupby("block_niche_id", sort=False):
        idxs = grp.index.tolist()
        mat_sum = np.sum([block_count_parts[i][1].to_numpy(dtype=np.int64) for i in idxs], axis=0)
        grouped_block_counts[str(bn_id)] = mat_sum
        first = grp.iloc[0]
        grouped_block_meta.append(
            {
                "block_niche_id": str(bn_id),
                "donor_id": str(first["donor_id"]),
                "block_id": str(first["block_id"]),
                "n_slides_aggregated": int(len(grp)),
                "sample_codes": ";".join(grp["sample_code"].tolist()),
                "visium_chips": ";".join(sorted(set(grp["visium_slide_id"].tolist()))),
                "condition": str(first["condition"]),
                "lesion_classification": str(first["lesion_classification"]),
                "niche": str(first["niche"]),
                "overlaps_gse138614": bool(first["overlaps_gse138614"]),
                "eligible_primary_ms": bool(first["eligible_primary_ms"]),
                "n_spots_total": int(grp["n_spots"].sum()),
                "total_umis": int(mat_sum.sum()),
            }
        )
    block_counts_df = pd.DataFrame(grouped_block_counts, index=shared_var_symbols)
    canonical_block_meta_df = pd.DataFrame(grouped_block_meta)

    # Collapse Block x Niche -> Donor x Niche (preserving donor as biological unit)
    donor_counts: dict[str, np.ndarray] = {}
    donor_meta_rows: list[dict[str, Any]] = []
    for (donor, niche_name), grp in canonical_block_meta_df.groupby(
        ["donor_id", "niche"], sort=False
    ):
        dn_id = f"{donor}__{niche_name}"
        arr = np.sum(
            [block_counts_df[bid].to_numpy(dtype=np.int64) for bid in grp["block_niche_id"]],
            axis=0,
        )
        donor_counts[dn_id] = arr
        first = grp.iloc[0]
        donor_meta_rows.append(
            {
                "donor_niche_id": dn_id,
                "donor_id": str(donor),
                "niche": str(niche_name),
                "n_blocks_aggregated": int(len(grp)),
                "n_slides_aggregated": int(grp["n_slides_aggregated"].sum()),
                "block_ids": ";".join(grp["block_id"].tolist()),
                "sample_codes": ";".join(grp["sample_codes"].tolist()),
                "visium_chips": ";".join(sorted(set(";".join(grp["visium_chips"]).split(";")))),
                "condition": str(first["condition"]),
                "lesion_classification": str(first["lesion_classification"]),
                "overlaps_gse138614": bool(first["overlaps_gse138614"]),
                "eligible_primary_ms": bool(first["eligible_primary_ms"]),
                "n_spots_total": int(grp["n_spots_total"].sum()),
                "total_umis": int(arr.sum()),
            }
        )
    donor_counts_df = pd.DataFrame(donor_counts, index=shared_var_symbols)
    donor_meta_df = pd.DataFrame(donor_meta_rows)

    return {
        "slide_manifest_df": pd.DataFrame(slide_manifest_rows),
        "spot_qc_df": pd.DataFrame(spot_qc_rows),
        "block_counts_df": block_counts_df,
        "block_meta_df": canonical_block_meta_df,
        "donor_counts_df": donor_counts_df,
        "donor_meta_df": donor_meta_df,
        "shared_var_ensembl": shared_var_ensembl,
        "slide_raw_sources": slide_raw_sources,
        "duplicate_symbol_slides": duplicate_symbol_slides,
    }


def build_ms377_block_sensitivity_matrices(
    block_counts_df: pd.DataFrame,
    block_meta_df: pd.DataFrame,
) -> dict[str, tuple[pd.DataFrame, pd.DataFrame]]:
    """Construct Donor x Niche sensitivity matrices using MS377 block A2D2 or A2D4 alone."""
    out: dict[str, tuple[pd.DataFrame, pd.DataFrame]] = {}
    ms_only = block_meta_df[block_meta_df["eligible_primary_ms"]].copy()
    for keep_blk in ("A2D2", "A2D4"):
        drop_blk = "A2D4" if keep_blk == "A2D2" else "A2D2"
        sub_meta = ms_only[
            ~((ms_only["donor_id"] == "MS377") & (ms_only["block_id"] == drop_blk))
        ].copy()
        d_counts: dict[str, np.ndarray] = {}
        d_rows: list[dict[str, Any]] = []
        for (donor, niche_name), grp in sub_meta.groupby(["donor_id", "niche"], sort=False):
            dn_id = f"{donor}__{niche_name}"
            arr = np.sum(
                [block_counts_df[bid].to_numpy(dtype=np.int64) for bid in grp["block_niche_id"]],
                axis=0,
            )
            d_counts[dn_id] = arr
            first = grp.iloc[0]
            d_rows.append(
                {
                    "donor_niche_id": dn_id,
                    "donor_id": str(donor),
                    "niche": str(niche_name),
                    "block_ids": ";".join(grp["block_id"].tolist()),
                    "n_spots_total": int(grp["n_spots_total"].sum()),
                    "total_umis": int(arr.sum()),
                    "lesion_classification": str(first["lesion_classification"]),
                }
            )
        out[f"MS377_{keep_blk}_only"] = (
            pd.DataFrame(d_counts, index=block_counts_df.index),
            pd.DataFrame(d_rows),
        )
    return out


def audit_program_gene_mapping(
    programs: dict[str, dict[str, Any]],
    spatial_symbols: set[str],
    spatial_ensembl: dict[str, str],
) -> tuple[pd.DataFrame, dict[str, list[str]]]:
    """Audit mapping of the 9 locked BIO-010 programs to GSE279181 spatial features."""
    ensembl_to_sym: dict[str, str] = {}
    for sym, ens in spatial_ensembl.items():
        clean_ens = ens.split(".")[0].strip()
        if clean_ens and clean_ens not in ensembl_to_sym:
            ensembl_to_sym[clean_ens] = sym

    audit_rows: list[dict[str, Any]] = []
    mapped_sets: dict[str, list[str]] = {}
    for pid, pinfo in programs.items():
        matched: list[str] = []
        missing: list[str] = []
        mapped_via_ensembl = 0
        seen_spatial: set[str] = set()
        for g in pinfo["genes"]:
            sym = str(g["symbol"])
            ens = str(g.get("ensembl_gene_id", "")).split(".")[0].strip()
            target_spatial_sym = ""
            if sym in spatial_symbols:
                target_spatial_sym = sym
            elif ens and ens in ensembl_to_sym:
                target_spatial_sym = ensembl_to_sym[ens]
                mapped_via_ensembl += 1

            if target_spatial_sym:
                if target_spatial_sym not in seen_spatial:
                    seen_spatial.add(target_spatial_sym)
                    matched.append(target_spatial_sym)
            else:
                missing.append(sym)

        n_locked = len(pinfo["genes"])
        n_meas = len(matched)
        audit_rows.append(
            {
                "program_id": pid,
                "program_label": pinfo["program_label"],
                "bio010_direction": pinfo["bio010_direction"],
                "n_locked_bio010_genes": n_locked,
                "n_measured_in_gse279181": n_meas,
                "fraction_measured": round(n_meas / n_locked, 4) if n_locked else 0.0,
                "n_mapped_via_ensembl_fallback": mapped_via_ensembl,
                "n_missing": len(missing),
                "missing_genes_sample": ";".join(missing[:15]),
                "measured_genes_sample": ";".join(matched[:15]),
            }
        )
        mapped_sets[pid] = matched
    return pd.DataFrame(audit_rows), mapped_sets


def score_spots_and_donors(
    reconciliation_df: pd.DataFrame,
    h5ad_paths: dict[str, Path],
    donor_counts_df: pd.DataFrame,
    donor_meta_df: pd.DataFrame,
    mapped_sets: dict[str, list[str]],
    programs: dict[str, dict[str, Any]],
    representative_slides: tuple[str, ...] = ("MS377T", "MS497T"),
    min_umis_per_spot: int = 200,
    min_genes_per_spot: int = 200,
    max_mt_pct: float | None = None,
) -> dict[str, Any]:
    """Compute descriptive spot-level and TMM donor-niche-level program expression scores."""
    # 1. Spot-level descriptive scores (log1p CP10K z-scored within slide over WM-pure spots)
    spot_summary_rows: list[dict[str, Any]] = []
    rep_spot_coords_rows: list[dict[str, Any]] = []

    for rec in reconciliation_df.to_dict(orient="records"):
        sample_code = str(rec["sample_code"])
        condition = str(rec["condition"])
        donor = str(rec["spatial_donor_id"])
        adata = ad.read_h5ad(h5ad_paths[sample_code])
        raw_X, _, var_df, obs_df, coords, _ = extract_visium_raw_matrix_and_obs(adata, sample_code)

        # Deduplicate symbol order identically to aggregation
        sym_list = var_df["feature_symbol"].tolist()
        keep_mask = ~pd.Series(sym_list).duplicated(keep="first").to_numpy()
        raw_X = raw_X[:, keep_mask]
        sym_clean = pd.Series(sym_list)[keep_mask].tolist()
        sym_to_col = {s: idx for idx, s in enumerate(sym_clean)}

        niches = classify_spot_niche(obs_df)
        total_umis = np.asarray(raw_X.sum(axis=1)).ravel().astype(float)
        detected_genes = np.asarray((raw_X > 0).sum(axis=1)).ravel().astype(int)
        sym_upper = pd.Series(sym_clean).str.upper()
        mt_mask = sym_upper.str.startswith("MT-").to_numpy()
        mt_umis = (
            np.asarray(raw_X[:, mt_mask].sum(axis=1)).ravel().astype(float)
            if mt_mask.any()
            else np.zeros_like(total_umis)
        )
        mt_pct = 100.0 * mt_umis / np.where(total_umis > 0, total_umis, 1.0)
        valid_niche_set = set(WM_LESION_NICHES) if condition == "MS" else {"WM"}
        high_mt = (
            (mt_pct > max_mt_pct) if max_mt_pct is not None else np.zeros_like(mt_pct, dtype=bool)
        )
        keep_spot = (
            niches.isin(valid_niche_set).to_numpy()
            & (total_umis >= min_umis_per_spot)
            & (detected_genes >= min_genes_per_spot)
            & (~high_mt)
        )
        if not keep_spot.any():
            continue

        kept_indices = np.where(keep_spot)[0]
        kept_X = raw_X[kept_indices, :].astype(float)
        kept_totals = total_umis[kept_indices]
        scale = 1e4 / np.where(kept_totals > 0, kept_totals, 1.0)
        # Compute normalized matrix on kept spots only for memory efficiency
        kept_niches = niches.iloc[kept_indices].tolist()

        spot_scores_for_rep: dict[str, np.ndarray] = {}
        for pid, gene_syms in mapped_sets.items():
            cols = [sym_to_col[g] for g in gene_syms if g in sym_to_col]
            if not cols:
                continue
            sub_dense = kept_X[:, cols].toarray()
            log_norm = np.log1p(sub_dense * scale[:, None])
            # Z-score each gene across kept WM spots so high-abundance genes do not dominate
            g_mean = log_norm.mean(axis=0, keepdims=True)
            g_std = log_norm.std(axis=0, ddof=0, keepdims=True)
            diff_mat = log_norm - g_mean
            z_mat = np.divide(diff_mat, g_std, out=np.zeros_like(diff_mat), where=g_std > 1e-8)
            spot_score = z_mat.mean(axis=1)
            spot_scores_for_rep[pid] = spot_score

            tmp_df = pd.DataFrame({"niche": kept_niches, "score": spot_score})
            for niche_val, grp in tmp_df.groupby("niche"):
                spot_summary_rows.append(
                    {
                        "sample_code": sample_code,
                        "donor_id": donor,
                        "condition": condition,
                        "lesion_classification": str(rec["lesion_classification"]),
                        "overlaps_gse138614": bool(rec["overlaps_gse138614"]),
                        "eligible_primary_ms": bool(rec["eligible_primary_spatial_corroboration"]),
                        "niche": str(niche_val),
                        "n_spots": int(len(grp)),
                        "program_id": pid,
                        "mean_spot_zscore": round(float(grp["score"].mean()), 4),
                        "median_spot_zscore": round(float(grp["score"].median()), 4),
                    }
                )

        if sample_code in representative_slides:
            kept_coords = coords[kept_indices, :]
            for local_i in range(len(kept_indices)):
                row_d: dict[str, Any] = {
                    "sample_code": sample_code,
                    "donor_id": donor,
                    "lesion_classification": str(rec["lesion_classification"]),
                    "barcode": str(adata.obs_names[kept_indices[local_i]]),
                    "x": float(kept_coords[local_i, 0]),
                    "y": float(kept_coords[local_i, 1]),
                    "niche": kept_niches[local_i],
                }
                for pid, arr in spot_scores_for_rep.items():
                    row_d[pid] = round(float(arr[local_i]), 4)
                rep_spot_coords_rows.append(row_d)

    # 2. Donor x Niche pseudobulk program scores (log2-CPM z-scored across Donor x Niche profiles)
    ms_meta = donor_meta_df[donor_meta_df["condition"] == "MS"].copy()
    ms_cols = ms_meta["donor_niche_id"].tolist()
    ms_mat = donor_counts_df[ms_cols].to_numpy(dtype=float)
    lib_sizes = np.where(
        ms_mat.sum(axis=0, keepdims=True) > 0, ms_mat.sum(axis=0, keepdims=True), 1.0
    )
    log2_cpm = np.log2((ms_mat * 1e6 / lib_sizes) + 0.5)
    ms_sym_to_row = {s: i for i, s in enumerate(donor_counts_df.index.tolist())}

    donor_prog_rows: list[dict[str, Any]] = []
    concentration_rows: list[dict[str, Any]] = []

    for pid, gene_syms in mapped_sets.items():
        r_idxs = [ms_sym_to_row[g] for g in gene_syms if g in ms_sym_to_row]
        if not r_idxs:
            continue
        sub = log2_cpm[r_idxs, :]
        g_mean = sub.mean(axis=1, keepdims=True)
        g_std = sub.std(axis=1, ddof=0, keepdims=True)
        sub_diff = sub - g_mean
        z_sub = np.divide(sub_diff, g_std, out=np.zeros_like(sub_diff), where=g_std > 1e-8)
        prog_vec = z_sub.mean(axis=0)
        for col_i, dn_id in enumerate(ms_cols):
            mrow = ms_meta.iloc[col_i]
            donor_prog_rows.append(
                {
                    "program_id": pid,
                    "program_label": programs[pid]["program_label"],
                    "bio010_direction": programs[pid]["bio010_direction"],
                    "donor_niche_id": dn_id,
                    "donor_id": str(mrow["donor_id"]),
                    "niche": str(mrow["niche"]),
                    "lesion_classification": str(mrow["lesion_classification"]),
                    "overlaps_gse138614": bool(mrow["overlaps_gse138614"]),
                    "eligible_primary_ms": bool(mrow["eligible_primary_ms"]),
                    "n_spots_total": int(mrow["n_spots_total"]),
                    "donor_niche_zscore": round(float(prog_vec[col_i]), 4),
                }
            )

        # Gene concentration check across non-overlapping MS donors (LR - PPWM)
        non_ov = ms_meta[ms_meta["eligible_primary_ms"]]
        donors_non_ov = sorted(non_ov["donor_id"].unique().tolist())
        gene_diffs: list[tuple[str, float]] = []
        for g_row_i in r_idxs:
            g_sym = donor_counts_df.index[g_row_i]
            diffs = []
            for d in donors_non_ov:
                lr_id = f"{d}__LR"
                pp_id = f"{d}__PPWM"
                if lr_id in ms_cols and pp_id in ms_cols:
                    lr_c = ms_cols.index(lr_id)
                    pp_c = ms_cols.index(pp_id)
                    diffs.append(float(log2_cpm[g_row_i, lr_c] - log2_cpm[g_row_i, pp_c]))
            if diffs:
                gene_diffs.append((str(g_sym), float(np.mean(diffs))))
        abs_sum = sum(abs(v) for _, v in gene_diffs)
        gene_diffs_sorted = sorted(gene_diffs, key=lambda x: abs(x[1]), reverse=True)
        top3_share = sum(abs(v) for _, v in gene_diffs_sorted[:3]) / abs_sum if abs_sum > 0 else 0.0
        concentration_rows.append(
            {
                "program_id": pid,
                "n_measured_genes": len(r_idxs),
                "top3_spatial_lr_vs_ppwm_share": round(top3_share, 4),
                "top3_spatial_genes": "; ".join(f"{s}({v:+.2f})" for s, v in gene_diffs_sorted[:3]),
            }
        )

    return {
        "spot_niche_program_summary_df": pd.DataFrame(spot_summary_rows),
        "representative_spot_coords_df": pd.DataFrame(rep_spot_coords_rows),
        "donor_niche_program_scores_df": pd.DataFrame(donor_prog_rows),
        "spatial_gene_concentration_df": pd.DataFrame(concentration_rows),
    }


def classify_cross_modality_program(
    bio010_dir: str,
    fgsea_lr_ppwm: dict[str, Any] | None,
    fgsea_lc_ppwm: dict[str, Any] | None,
    paired_lr_ppwm: dict[str, Any] | None,
    paired_lc_ppwm: dict[str, Any] | None,
    n_non_overlap_donors: int,
) -> tuple[str, str]:
    """Assign exact BIO-011 descriptive cross-modality support category."""
    if n_non_overlap_donors < 3 or (fgsea_lr_ppwm is None and fgsea_lc_ppwm is None):
        return "not_assessable", "none"

    exp_sign = 1.0 if bio010_dir == "Up" else -1.0
    lr_nes = float(fgsea_lr_ppwm["NES"]) if fgsea_lr_ppwm else 0.0
    lr_padj = float(fgsea_lr_ppwm["padj"]) if fgsea_lr_ppwm else 1.0
    lc_nes = float(fgsea_lc_ppwm["NES"]) if fgsea_lc_ppwm else 0.0
    lc_padj = float(fgsea_lc_ppwm["padj"]) if fgsea_lc_ppwm else 1.0

    lr_match = bool(fgsea_lr_ppwm and (lr_nes * exp_sign > 0) and lr_padj < 0.05)
    lc_match = bool(fgsea_lc_ppwm and (lc_nes * exp_sign > 0) and lc_padj < 0.05)
    lr_opp = bool(fgsea_lr_ppwm and (lr_nes * exp_sign < 0) and lr_padj < 0.05)
    lc_opp = bool(fgsea_lc_ppwm and (lc_nes * exp_sign < 0) and lc_padj < 0.05)

    lr_agree = int(paired_lr_ppwm.get("n_donors_expected_sign", 0)) if paired_lr_ppwm else 0
    lr_n = int(paired_lr_ppwm.get("n_donors", 0)) if paired_lr_ppwm else 0
    lc_agree = int(paired_lc_ppwm.get("n_donors_expected_sign", 0)) if paired_lc_ppwm else 0
    lc_n = int(paired_lc_ppwm.get("n_donors", 0)) if paired_lc_ppwm else 0

    strong_donor_lr = lr_n >= 5 and lr_agree >= (lr_n - 1)
    strong_donor_lc = lc_n >= 5 and lc_agree >= (lc_n - 1)

    if lr_opp and lc_opp:
        return "contradictory", "LR_and_LC_opposite_to_BIO010"
    if lr_match and lc_match and (strong_donor_lr or strong_donor_lc):
        return "donor_consistent_spatial_support", "LR_and_LC_concordant_pan_lesional"
    if lr_match and lc_match:
        return "spatially_coherent_descriptive_support", "LR_and_LC_fgsea_concordant"
    if (lr_match and not lc_match) or (lc_match and not lr_match):
        niche_tag = "LR_localized_predominantly" if lr_match else "LC_localized_predominantly"
        return "niche_specific_support", niche_tag
    if strong_donor_lr or strong_donor_lc:
        niche_tag = "LR_donor_trend_only" if strong_donor_lr else "LC_donor_trend_only"
        return "spatially_coherent_descriptive_support", niche_tag
    return "inconclusive", "weak_or_heterogeneous_across_donors"


def build_bio011_spatial_specification(
    raw_manifest: dict[str, Any],
    bio009_manifest: dict[str, Any],
    bio010_manifest: dict[str, Any],
    programs: dict[str, dict[str, Any]],
    reconciliation_df: pd.DataFrame,
    confounding_audit: dict[str, Any],
    software_versions: dict[str, Any],
) -> dict[str, Any]:
    """Build frozen BIO-011 YAML specification before inferential modeling."""
    eligible_donors = sorted(
        reconciliation_df[reconciliation_df["eligible_primary_spatial_corroboration"]][
            "spatial_donor_id"
        ]
        .unique()
        .tolist()
    )
    return {
        "schema_version": "1.0.0",
        "ticket_id": "BIO-011",
        "specification_version": BIO011_SPEC_VERSION,
        "status": "frozen_proposal_pending_owner_review",
        "bio008_2_yaml_activated": False,
        "epistemic_scope": (
            "Donor-de-duplicated cross-modality spatial corroboration and localization; "
            "NOT independent replication, causal mechanism proof, or therapeutic interpretation."
        ),
        "upstream_provenance": {
            "bio009_spec_sha256": bio009_manifest["spec_sha256"],
            "bio010_spec_sha256": bio010_manifest["spec_sha256"],
            "gse279181_raw_h5ad_count": len(raw_manifest["files"]),
            "gse279181_manifest_relpath": f"{BIO011_RAW_RELATIVE_DIR}/acquisition-manifest.json",
        },
        "cohort_governance": {
            "shared_biobank": "UK Multiple Sclerosis Tissue Bank (Imperial College London)",
            "confirmed_overlapping_donors_excluded_from_primary": sorted(
                CONFIRMED_GSE138614_OVERLAP_DONORS
            ),
            "excluded_control_donors": sorted(EXCLUDED_CONTROL_DONORS),
            "primary_non_overlapping_ms_donors": eligible_donors,
            "n_primary_non_overlapping_ms_donors": len(eligible_donors),
            "confounding_blocks": confounding_audit["ca_vs_ci_block_reason"],
        },
        "hierarchy_and_qc": {
            "hierarchy": "Donor -> Block -> Slide -> Niche -> Spot",
            "retained_ms_wm_niches": list(WM_LESION_NICHES),
            "excluded_contaminant_niches": list(CONTAMINANT_OR_NON_LESION_NICHES),
            "spot_qc_primary_author_aligned": {
                "min_umis_per_spot": 200,
                "min_genes_per_spot": 200,
                "max_mt_pct": None,
                "rationale": (
                    "Matches saezlab/VisiumMS vs.py (min_genes=200, no Visium MT% cutoff); "
                    "retains all N=6 non-overlapping MS donors while flagging MS94 69.4% MT."
                ),
            },
            "spot_qc_strict_sensitivity": {
                "name": "strict_mt25_qc_N5",
                "min_umis_per_spot": 500,
                "min_genes_per_spot": 300,
                "max_mt_pct": 25.0,
                "rationale": (
                    "Excludes MS94 (69.4% median MT) and high-MT spots in MS229/MS377I, "
                    "leaving N=5 non-overlapping MS donors."
                ),
            },
            "aggregation_rule": "Raw integer UMI sums: Slide -> Block x Niche -> Donor x Niche",
        },
        "statistical_models": {
            "primary_donor_niche_de": (
                "edgeR::voomLmFit(~ 0 + niche + donor_id, block = NULL) + "
                "eBayes(robust = TRUE) on non-overlapping MS donors (N = 6)"
            ),
            "primary_contrasts": list(PRIMARY_CONTRASTS),
            "program_enrichment_on_spatial_ranks": (
                "fgsea::fgseaMultilevel on signed moderated t-stats (minSize = 5, "
                "maxSize = 500, nPermSimple = 1000, eps = 1e-50, seed = 20260401)"
            ),
            "donor_level_program_tests": (
                "Paired donor t-test & Wilcoxon signed-rank on TMM log2-CPM z-scores + "
                "exact donor sign agreement counts"
            ),
            "sensitivities": [
                "Strict spot QC strict_mt25_qc_N5 (MT<=25%, UMI>=500, genes>=300; N=5)",
                "MS-CA only (N = 5 donors)",
                "MS377 single-block A2D2-only vs A2D4-only (N = 6 donors)",
                "Shared-cohort MS sensitivity including overlapping MS549 (N = 7 donors)",
                "Leave-one-donor-out (LODO) on N = 6 non-overlapping MS donors",
            ],
        },
        "locked_biological_programs": {
            pid: {
                "label": pinfo["program_label"],
                "bio010_direction": pinfo["bio010_direction"],
                "n_nonredundant_genes": pinfo["n_nonredundant_genes"],
                "source_pathways": [sp["pathway"] for sp in pinfo["source_pathways"]],
            }
            for pid, pinfo in programs.items()
        },
        "software_versions": software_versions,
    }


def write_bio011_specification_yaml(spec: dict[str, Any], out_path: Path) -> str:
    """Write frozen BIO-011 YAML specification and return SHA-256."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(yaml.safe_dump(spec, sort_keys=False, allow_unicode=True), encoding="utf-8")
    return compute_sha256(out_path)


def invoke_r_spatial_script(
    rscript_exe: Path,
    repo_root: Path,
    bio011_dir: Path,
    config_path: Path,
) -> str:
    """Run analysis/scripts/run_bio011_spatial_de.R cleanly using renv inside analysis/."""
    r_script_rel = Path("analysis") / "scripts" / "run_bio011_spatial_de.R"
    cmd = [
        str(rscript_exe),
        str(r_script_rel),
        "--bio011-dir",
        str(bio011_dir.relative_to(repo_root)),
        "--config-json",
        str(config_path.relative_to(repo_root)),
    ]
    res = subprocess.run(cmd, cwd=str(repo_root), capture_output=True, text=True, check=False)
    if res.returncode != 0:
        raise RuntimeError(
            f"R spatial runner failed (exit={res.returncode}):\n"
            f"STDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
        )
    return res.stdout


def build_cross_modality_comparison(
    programs: dict[str, dict[str, Any]],
    mapping_audit_df: pd.DataFrame,
    concentration_df: pd.DataFrame,
    r_fgsea_df: pd.DataFrame,
    paired_tests_df: pd.DataFrame,
    donor_scores_df: pd.DataFrame,
) -> pd.DataFrame:
    """Synthesize cross-modality comparison across all 9 locked biological programs."""
    map_idx = mapping_audit_df.set_index("program_id")
    conc_idx = concentration_df.set_index("program_id")

    # Index R fgsea rows by (dataset_tag, contrast, pathway)
    fg_map: dict[tuple[str, str, str], dict[str, Any]] = {}
    for row in r_fgsea_df.to_dict(orient="records"):
        fg_map[(str(row["cohort_set"]), str(row["contrast"]), str(row["pathway"]))] = row

    pt_map: dict[tuple[str, str, str], dict[str, Any]] = {}
    for row in paired_tests_df.to_dict(orient="records"):
        pt_map[(str(row["cohort_set"]), str(row["contrast"]), str(row["program_id"]))] = row

    rows: list[dict[str, Any]] = []
    for pid, pinfo in programs.items():
        b_dir = pinfo["bio010_direction"]
        lr_fg = fg_map.get(("primary_non_overlap_N6", "LR_vs_PPWM", pid))
        lc_fg = fg_map.get(("primary_non_overlap_N6", "LC_vs_PPWM", pid))
        rl_fg = fg_map.get(("primary_non_overlap_N6", "LR_vs_LC", pid))
        ca_lr_fg = fg_map.get(("msca_only_N5", "LR_vs_PPWM", pid))
        ca_lc_fg = fg_map.get(("msca_only_N5", "LC_vs_PPWM", pid))
        sh_lr_fg = fg_map.get(("shared_cohort_N7", "LR_vs_PPWM", pid))
        sh_lc_fg = fg_map.get(("shared_cohort_N7", "LC_vs_PPWM", pid))

        lr_pt = pt_map.get(("primary_non_overlap_N6", "LR_vs_PPWM", pid))
        lc_pt = pt_map.get(("primary_non_overlap_N6", "LC_vs_PPWM", pid))
        rl_pt = pt_map.get(("primary_non_overlap_N6", "LR_vs_LC", pid))

        n_donors_no = int(lr_pt["n_donors"]) if lr_pt else 0
        tier, niche_loc = classify_cross_modality_program(
            b_dir, lr_fg, lc_fg, lr_pt, lc_pt, n_donors_no
        )

        # Check whether MS549 (overlapping MS-CI donor) materially changes direction/significance
        depends_on_overlap = bool(
            (
                sh_lr_fg
                and lr_fg
                and (float(sh_lr_fg["padj"]) < 0.05) != (float(lr_fg["padj"]) < 0.05)
            )
            or (
                sh_lc_fg
                and lc_fg
                and (float(sh_lc_fg["padj"]) < 0.05) != (float(lc_fg["padj"]) < 0.05)
            )
        )

        # Mean z-scores across niches in N=6 non-overlapping vs MS497 CI
        dsub = donor_scores_df[
            (donor_scores_df["program_id"] == pid) & (donor_scores_df["eligible_primary_ms"])
        ]
        niche_means = dsub.groupby("niche")["donor_niche_zscore"].mean().to_dict()
        ci_sub = donor_scores_df[
            (donor_scores_df["program_id"] == pid) & (donor_scores_df["donor_id"] == "MS497")
        ]
        ci_means = ci_sub.groupby("niche")["donor_niche_zscore"].mean().to_dict()

        alt_expl = (
            "Multi-cellular 55-um spot abundance shift (leukocyte/microglial/vascular expansion vs "
            "oligodendrocyte depletion); LR vs PPWM compares rim border vs adjacent periplaque WM."
            if b_dir == "Up"
            else "Reduced oligodendrocyte/myelin cellular fraction or tissue rarefaction in lesion "
            "niches vs preserved periplaque WM; not proof of per-cell transcriptional repression."
        )

        rows.append(
            {
                "program_id": pid,
                "program_label": pinfo["program_label"],
                "bio010_direction": b_dir,
                "bio010_stability": pinfo["bio010_stability_summary"],
                "n_locked_genes": int(map_idx.loc[pid, "n_locked_bio010_genes"]),
                "n_measured_spatial": int(map_idx.loc[pid, "n_measured_in_gse279181"]),
                "fraction_measured": float(map_idx.loc[pid, "fraction_measured"]),
                "top3_spatial_lr_ppwm_share": float(
                    conc_idx.loc[pid, "top3_spatial_lr_vs_ppwm_share"]
                ),
                "top3_spatial_genes": str(conc_idx.loc[pid, "top3_spatial_genes"]),
                "n6_ppwm_mean_z": round(float(niche_means.get("PPWM", 0.0)), 4),
                "n6_lr_mean_z": round(float(niche_means.get("LR", 0.0)), 4),
                "n6_lc_mean_z": round(float(niche_means.get("LC", 0.0)), 4),
                "ms497_ci_ppwm_z": round(float(ci_means.get("PPWM", 0.0)), 4),
                "ms497_ci_lr_z": round(float(ci_means.get("LR", 0.0)), 4),
                "ms497_ci_lc_z": round(float(ci_means.get("LC", 0.0)), 4),
                "fgsea_lr_vs_ppwm_nes": round(float(lr_fg["NES"]), 4) if lr_fg else None,
                "fgsea_lr_vs_ppwm_padj": float(lr_fg["padj"]) if lr_fg else None,
                "fgsea_lc_vs_ppwm_nes": round(float(lc_fg["NES"]), 4) if lc_fg else None,
                "fgsea_lc_vs_ppwm_padj": float(lc_fg["padj"]) if lc_fg else None,
                "fgsea_lr_vs_lc_nes": round(float(rl_fg["NES"]), 4) if rl_fg else None,
                "fgsea_lr_vs_lc_padj": float(rl_fg["padj"]) if rl_fg else None,
                "lr_ppwm_donor_sign_match": (
                    f"{lr_pt['n_donors_expected_sign']}/{lr_pt['n_donors']}" if lr_pt else "0/0"
                ),
                "lr_ppwm_paired_t_p": float(lr_pt["paired_t_p"]) if lr_pt else None,
                "lc_ppwm_donor_sign_match": (
                    f"{lc_pt['n_donors_expected_sign']}/{lc_pt['n_donors']}" if lc_pt else "0/0"
                ),
                "lc_ppwm_paired_t_p": float(lc_pt["paired_t_p"]) if lc_pt else None,
                "lr_lc_paired_t_p": float(rl_pt["paired_t_p"]) if rl_pt else None,
                "msca_n5_lr_nes": round(float(ca_lr_fg["NES"]), 4) if ca_lr_fg else None,
                "msca_n5_lc_nes": round(float(ca_lc_fg["NES"]), 4) if ca_lc_fg else None,
                "shared_n7_lr_padj": float(sh_lr_fg["padj"]) if sh_lr_fg else None,
                "depends_on_overlapping_donor": depends_on_overlap,
                "cross_modality_classification": tier,
                "spatial_localization_note": niche_loc,
                "alternative_explanations": alt_expl,
            }
        )
    return pd.DataFrame(rows)


def generate_bio011_figures(
    bio011_dir: Path,
    slide_manifest_df: pd.DataFrame,
    donor_scores_df: pd.DataFrame,
    rep_spot_coords_df: pd.DataFrame,
    cross_modality_df: pd.DataFrame,
) -> list[str]:
    """Generate 4 publication-grade PNG figures under bio011_dir/figures."""
    fig_dir = bio011_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    generated: list[str] = []

    # Figure 1: Spatial QC & Niche Composition across all 18 Visium slides
    fig, axes = plt.subplots(1, 2, figsize=(14.5, 6.0), dpi=200)
    sm = slide_manifest_df.copy()
    labels = [
        (
            f"{r['sample_code']} "
            f"({'OVL' if r['overlaps_gse138614'] else r['lesion_classification'][:4]})"
        )
        for _, r in sm.iterrows()
    ]
    y = np.arange(len(sm))
    pp = sm["n_ppwm_kept"].to_numpy()
    lr = sm["n_lr_kept"].to_numpy()
    lc = sm["n_lc_kept"].to_numpy()
    wm = sm["n_wm_kept"].to_numpy()
    gm_ep = (sm["excluded_gm_spots"] + sm["excluded_ep_spots"]).to_numpy()
    other_ex = (
        sm["excluded_unassigned_spots"]
        + sm["excluded_other_niche_spots"]
        + sm["excluded_tech_qc_in_target_wm"]
    ).to_numpy()

    axes[0].barh(y, pp, label="PPWM (kept)", color="#4393c3")
    axes[0].barh(y, lr, left=pp, label="LR (kept)", color="#d6604d")
    axes[0].barh(y, lc, left=pp + lr, label="LC (kept)", color="#b2182b")
    axes[0].barh(y, wm, left=pp + lr + lc, label="CTRL WM (kept)", color="#74add1")
    axes[0].barh(y, gm_ep, left=pp + lr + lc + wm, label="GM/EP (excl)", color="#fdae61")
    axes[0].barh(
        y, other_ex, left=pp + lr + lc + wm + gm_ep, label="Other/QC excl", color="#bdbdbd"
    )
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(labels, fontsize=8)
    axes[0].invert_yaxis()
    axes[0].set_xlabel("Visium Spots per Slide", fontsize=9.5)
    axes[0].set_title(
        "GSE279181 Per-Slide Spot Retention & WM Purity Audit (18 Slides)", fontsize=10
    )
    axes[0].legend(loc="lower right", fontsize=7.5)

    axes[1].scatter(
        sm["median_umi_kept"],
        sm["median_genes_kept"],
        c=[
            "#d95f02" if o else ("#2166ac" if c == "Control" else "#1b7837")
            for o, c in zip(sm["overlaps_gse138614"], sm["condition"], strict=True)
        ],
        s=55,
        edgecolors="black",
        linewidth=0.6,
    )
    for _, r in sm.iterrows():
        axes[1].text(
            r["median_umi_kept"],
            r["median_genes_kept"] + 25,
            str(r["sample_code"]),
            fontsize=7.2,
            ha="center",
        )
    axes[1].set_xlabel("Median UMIs / Kept WM Spot", fontsize=9.5)
    axes[1].set_ylabel("Median Detected Genes / Kept WM Spot", fontsize=9.5)
    axes[1].set_title(
        "Slide Depth vs Genes (Green=Non-Ovl MS, Blue=CTRL, Orange=Overlap)", fontsize=9.5
    )
    fig.tight_layout()
    p1 = fig_dir / "fig01_spatial_qc_and_niche_composition.png"
    fig.savefig(p1, dpi=200)
    plt.close(fig)
    generated.append(p1.name)

    # Figure 2: Donor x Niche Program Score Heatmap (Non-overlapping N=6 MS + MS549 sensitivity)
    prog_order = [p["program_id"] for p in LOCKED_PROGRAM_DEFINITIONS]
    ms_sub = donor_scores_df[donor_scores_df["niche"].isin(WM_LESION_NICHES)].copy()
    donor_order = [
        ("MS94", "CA"),
        ("MS197", "CA"),
        ("MS229", "CA"),
        ("MS377", "CA"),
        ("MS411", "CA"),
        ("MS497", "CI"),
        ("MS549", "CI-OVL"),
    ]
    col_keys: list[tuple[str, str, str]] = []
    for niche_v in ("PPWM", "LR", "LC"):
        for d_id, tag in donor_order:
            if not ms_sub[(ms_sub["donor_id"] == d_id) & (ms_sub["niche"] == niche_v)].empty:
                col_keys.append((d_id, niche_v, tag))

    piv = ms_sub.pivot_table(
        index="program_id", columns=["donor_id", "niche"], values="donor_niche_zscore"
    )
    mat = np.zeros((len(prog_order), len(col_keys)))
    for i, pid in enumerate(prog_order):
        for j, (d_id, n_v, _) in enumerate(col_keys):
            mat[i, j] = float(piv.loc[pid, (d_id, n_v)])

    fig, ax = plt.subplots(figsize=(14.0, 5.8), dpi=200)
    im = ax.imshow(mat, cmap="RdBu_r", vmin=-1.8, vmax=1.8, aspect="auto")
    ax.set_yticks(range(len(prog_order)))
    ax.set_yticklabels(prog_order, fontsize=8.5)
    ax.set_xticks(range(len(col_keys)))
    ax.set_xticklabels([f"{d}\n{n}\n({t})" for d, n, t in col_keys], fontsize=7.2)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            ax.text(
                j,
                i,
                f"{v:+.2f}",
                ha="center",
                va="center",
                fontsize=6.3,
                color="white" if abs(v) >= 1.1 else "black",
            )
    cbar = fig.colorbar(im, ax=ax, shrink=0.82)
    cbar.set_label("Donor x Niche TMM log2-CPM Program Z-Score", fontsize=9)
    ax.set_title(
        "9 Locked Programs Across MS Donor x Niche Profiles (N=6 Primary + MS549 Overlap)",
        fontsize=10.5,
    )
    fig.tight_layout()
    p2 = fig_dir / "fig02_donor_niche_program_heatmap.png"
    fig.savefig(p2, dpi=200)
    plt.close(fig)
    generated.append(p2.name)

    # Figure 3: Spatial Tissue Coordinate Maps for representative MS-CA (MS377T) & MS-CI (MS497T)
    if not rep_spot_coords_df.empty:
        slides_avail = sorted(rep_spot_coords_df["sample_code"].unique().tolist())[:2]
        n_rows = len(slides_avail)
        fig, axes = plt.subplots(n_rows, 3, figsize=(14.0, 4.4 * n_rows), dpi=200)
        if n_rows == 1:
            axes = np.expand_dims(axes, axis=0)
        niche_palette = {"PPWM": "#4393c3", "LR": "#d6604d", "LC": "#67001f"}
        for r_i, sc in enumerate(slides_avail):
            sdf = rep_spot_coords_df[rep_spot_coords_df["sample_code"] == sc]
            les_lbl = str(sdf["lesion_classification"].iloc[0])
            for nv, col_hex in niche_palette.items():
                nsub = sdf[sdf["niche"] == nv]
                if not nsub.empty:
                    axes[r_i, 0].scatter(nsub["x"], nsub["y"], s=10, color=col_hex, label=nv)
            axes[r_i, 0].invert_yaxis()
            axes[r_i, 0].set_title(f"{sc} ({les_lbl}): WM Niches", fontsize=9.5)
            axes[r_i, 0].legend(loc="best", fontsize=7.5)
            axes[r_i, 0].set_aspect("equal")

            for c_i, (pid, title_txt) in enumerate(
                [
                    ("P03_complement", f"{sc}: Complement Score"),
                    ("P07_neuronal_ensheathment", f"{sc}: Neuronal Ensheathment Score"),
                ],
                start=1,
            ):
                if pid in sdf.columns:
                    sc_plot = axes[r_i, c_i].scatter(
                        sdf["x"],
                        sdf["y"],
                        c=sdf[pid],
                        cmap="RdBu_r",
                        vmin=-1.5,
                        vmax=1.5,
                        s=10,
                    )
                    fig.colorbar(sc_plot, ax=axes[r_i, c_i], shrink=0.75)
                axes[r_i, c_i].invert_yaxis()
                axes[r_i, c_i].set_title(title_txt, fontsize=9.5)
                axes[r_i, c_i].set_aspect("equal")
        fig.tight_layout()
        p3 = fig_dir / "fig03_spatial_tissue_maps.png"
        fig.savefig(p3, dpi=200)
        plt.close(fig)
        generated.append(p3.name)

    # Figure 4: Cross-Modality Summary (GSE279181 LR/LC vs PPWM NES + Donor Mean Shifts)
    cm = cross_modality_df.copy()
    fig, axes = plt.subplots(1, 2, figsize=(14.0, 5.5), dpi=200)
    y4 = np.arange(len(cm))
    lr_nes = cm["fgsea_lr_vs_ppwm_nes"].fillna(0.0).to_numpy()
    lc_nes = cm["fgsea_lc_vs_ppwm_nes"].fillna(0.0).to_numpy()
    h = 0.36
    axes[0].barh(y4 - h / 2, lr_nes, h, label="LR vs PPWM (N=6 Non-Overlap)", color="#d6604d")
    axes[0].barh(y4 + h / 2, lc_nes, h, label="LC vs PPWM (N=6 Non-Overlap)", color="#4393c3")
    axes[0].axvline(0.0, color="black", linewidth=0.8)
    axes[0].set_yticks(y4)
    axes[0].set_yticklabels(
        [f"{r['program_id']} ({r['bio010_direction']})" for _, r in cm.iterrows()], fontsize=8
    )
    axes[0].invert_yaxis()
    axes[0].set_xlabel("GSE279181 fgseaMultilevel NES", fontsize=9.5)
    axes[0].set_title("Spatial Niche Enrichment of BIO-010 Locked Programs (N=6 MS)", fontsize=10)
    axes[0].legend(fontsize=8)

    axes[1].plot(
        [0, 1, 2],
        [cm["n6_ppwm_mean_z"], cm["n6_lr_mean_z"], cm["n6_lc_mean_z"]],
        alpha=0.25,
        color="gray",
    )
    for _, r in cm.iterrows():
        col = "#b2182b" if r["bio010_direction"] == "Up" else "#2166ac"
        axes[1].plot(
            [0, 1, 2],
            [r["n6_ppwm_mean_z"], r["n6_lr_mean_z"], r["n6_lc_mean_z"]],
            marker="o",
            linewidth=2.0,
            color=col,
            label=r["program_id"],
        )
    axes[1].axhline(0.0, color="black", linestyle="--", linewidth=0.7)
    axes[1].set_xticks([0, 1, 2])
    axes[1].set_xticklabels(["PPWM", "Lesion Rim (LR)", "Lesion Core (LC)"], fontsize=9)
    axes[1].set_ylabel("Mean Non-Overlapping Donor Program Z-Score", fontsize=9.5)
    axes[1].set_title(
        "Niche Trajectory Across PPWM -> LR -> LC (Red=BIO-010 Up, Blue=Down)", fontsize=9.5
    )
    axes[1].legend(loc="best", fontsize=6.5, ncol=2)
    fig.tight_layout()
    p4 = fig_dir / "fig04_cross_modality_corroboration.png"
    fig.savefig(p4, dpi=200)
    plt.close(fig)
    generated.append(p4.name)

    return generated
