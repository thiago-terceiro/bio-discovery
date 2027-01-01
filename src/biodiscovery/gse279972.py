"""BIO-015 executable horizontal slice engine for independent cohort GSE279972.

UI-independent acquisition, archive validation, HTSeq count parsing, Phase 1 QC gates,
donor-paired pseudobulk preparation, R DE/fgsea/BIO-012 program orchestration, plotting,
and reproducible report/manifest generation.

Governance note: Does NOT activate docs/datasets/bio-014-gse279972-qc-policy-proposal.yaml.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import os
import platform
import re
import subprocess
import tarfile
import uuid
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import httpx
import matplotlib
import numpy as np
import pandas as pd
import yaml
from scipy import stats

from biodiscovery import __version__
from biodiscovery.acquisition import (
    AcquisitionManifest,
    SourceFileSpec,
    compute_sha256,
    download_file_streamed,
    inspect_archive_integrity,
    utc_now_iso,
)
from biodiscovery.bio009_de import json_safe_write, locate_rscript_executable

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

GSE279972_RAW_TAR_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE279nnn/GSE279972/suppl/GSE279972_RAW.tar"
)
GSE279972_RAW_TAR_EXPECTED_BYTES = 43_356_160
GSE279972_RAW_REL_PATH = "data/raw/geo/GSE279972/original/GSE279972_RAW.tar"
GSE279972_MANIFEST_REL_PATH = "data/raw/geo/GSE279972/acquisition-manifest.json"
BIO015_INTERIM_REL_DIR = "data/interim/geo/GSE279972/bio-015"
BIO015_SPEC_REL_PATH = "docs/analysis/bio-015-gse279972-slice-specification.yaml"
BIO015_REPORT_REL_PATH = "docs/analysis/bio-015-gse279972-horizontal-slice-report.md"

BIO010_SPEC_REL_PATH = "docs/analysis/bio-010-enrichment-specification.yaml"
BIO011_SPEC_REL_PATH = "docs/analysis/bio-011-spatial-analysis-specification.yaml"
BIO014_YAML_REL_PATH = "docs/datasets/bio-014-gse279972-qc-policy-proposal.yaml"
BIO014_INVENTORY_REL_PATH = "docs/datasets/bio-014-gse279972-sample-reconciliation.csv"
LOCKED_PROGRAMS_REL_PATH = "data/interim/geo/GSE279181/bio-011/locked_programs_bio010.json"
NCBI_ANNOT_REL_PATH = "data/raw/geo/GSE138614/original/Human.GRCh38.p13.annot.tsv.gz"
MSIGDB_REL_DIR = "data/external/genesets/msigdb/2026.2.Hs"

HTSEQ_FILENAME_RE = re.compile(r"^(GSM\d+)_(.+?)\.count\.txt\.gz$")
IGV_RE = re.compile(r"^(IGHV|IGKV|IGLV)", re.IGNORECASE)
IGC_RE = re.compile(r"^(IGHG|IGHA|IGHM|IGHD|IGHE|IGKC|IGLC)", re.IGNORECASE)
FOCAL_LESION_TYPES = {"2.1_2.2", "2.3", "3.1_3.2", "3.3", "4", "6"}
AL_TYPES = {"2.1_2.2", "2.3"}
ML_TYPES = {"3.1_3.2", "3.3"}
IL_TYPES = {"4"}
RL_TYPES = {"6"}
FOAMY_TYPES = {"2.3", "3.3"}
NONFOAMY_TYPES = {"2.1_2.2", "3.1_3.2"}

SEX_X_PANEL = ("XIST", "TSIX")
SEX_Y6_PANEL = ("DDX3Y", "KDM5D", "RPS4Y1", "USP9Y", "UTY", "ZFY")
SEX_Y_HOMOLOGS = ("NLGN4Y", "PCDH11Y")
EPENDYMAL_MARKERS = ("FOXJ1", "TTR", "DNAH5", "DNAH9", "DNAH11")
BIO012_BULK_ONLY_MARKERS = (
    "LINC01094",
    "LINC01088",
    "IGHGP",
    "NIPAL3",
    "PRPF6",
    "PUF60",
    "SNRNP70",
)

OWNER_WORKING_DECISIONS: list[dict[str, str]] = [
    {
        "gate": "G1",
        "working_decision": (
            "Acquire only the official 43.4 MB GSE279972_RAW.tar; defer FASTQs and Zenodo."
        ),
        "status": "adopted_as_bio015_working_default",
    },
    {
        "gate": "G2",
        "working_decision": (
            "Complete four mandatory Phase 1 verification gates before differential expression."
        ),
        "status": "adopted_as_bio015_working_default",
    },
    {
        "gate": "G3",
        "working_decision": "No universal RQN hard cutoff; report sensitivity scenarios.",
        "status": "adopted_as_bio015_working_default",
    },
    {
        "gate": "G4",
        "working_decision": (
            "Primary estimand: paired Focal Lesion vs PLWM; mandatory stage/morphology "
            "stratification; preserve six-donor Focal vs NAWM bridge."
        ),
        "status": "adopted_as_bio015_working_default",
    },
    {
        "gate": "G5",
        "working_decision": (
            "Retain IgV genes in primary analysis; IgV-excluded sensitivity; freeze "
            "BIO-010/012 programs before inspecting GSE279972 expression results."
        ),
        "status": "adopted_as_bio015_working_default",
    },
    {
        "gate": "G6",
        "working_decision": (
            "GSE283092 is not independent replication until NBB donor overlap is resolved."
        ),
        "status": "adopted_as_bio015_working_default",
    },
]


@dataclass(frozen=True)
class ParsedHTSeqData:
    """Validated parsed gene count matrix, HTSeq summary rows, and archive member metadata."""

    counts_df: pd.DataFrame
    footer_df: pd.DataFrame
    member_integrity_df: pd.DataFrame
    reconciliation_df: pd.DataFrame
    reconciliation_summary: dict[str, Any]
    author_symbols: dict[str, str]


def _assert_bio014_yaml_inactive(project_root: Path) -> str:
    yaml_path = project_root / BIO014_YAML_REL_PATH
    if not yaml_path.is_file():
        raise FileNotFoundError(f"Missing BIO-014 governance YAML: {yaml_path}")
    data = yaml.safe_load(yaml_path.read_text(encoding="utf-8"))
    if data.get("activated") is not False or data.get("consumable_by_pipeline") is not False:
        raise RuntimeError(
            "BIO-014 QC proposal YAML must remain strictly inactive "
            "(activated: false, consumable_by_pipeline: false)."
        )
    return compute_sha256(yaml_path)


def build_bio015_specification(
    project_root: Path,
    spec_path: Path | None = None,
) -> tuple[dict[str, Any], Path]:
    """Write the BIO-015 working-decision specification YAML without activating BIO-014."""
    bio014_yaml_sha = _assert_bio014_yaml_inactive(project_root)
    frozen_refs = {
        "bio010_spec": BIO010_SPEC_REL_PATH,
        "bio011_spec": BIO011_SPEC_REL_PATH,
        "bio014_inventory": BIO014_INVENTORY_REL_PATH,
        "bio014_qc_proposal_inactive": BIO014_YAML_REL_PATH,
        "locked_programs_bio010": LOCKED_PROGRAMS_REL_PATH,
    }
    hashes: dict[str, str | None] = {}
    for key, rel in frozen_refs.items():
        fpath = project_root / rel
        hashes[key] = compute_sha256(fpath) if fpath.is_file() else None

    spec: dict[str, Any] = {
        "schema_version": "1.1.0",
        "ticket_id": "BIO-015",
        "revision": "BIO-015.1",
        "status": "working_slice_specification",
        "dataset_accession": "GSE279972",
        "biobank": "Netherlands Brain Bank (NBB), Project 1327",
        "ukmstb_independent_provenance": True,
        "bio014_yaml_activated": False,
        "bio014_yaml_sha256": bio014_yaml_sha,
        "generated_at_utc": utc_now_iso(),
        "working_decisions_g1_to_g6": OWNER_WORKING_DECISIONS,
        "governance_conflict_check": (
            "No conflicts identified with approved BIO-002/BIO-005/BIO-010/BIO-012 governance; "
            "BIO-014 YAML remains inactive and Phase 3-4 remain deferred."
        ),
        "frozen_upstream_hashes": hashes,
        "phase1_authorization_policy": {
            "rules": PHASE1_AUTHORIZATION_RULES,
            "override_mechanism": "none_implemented",
            "override_policy": PHASE1_OVERRIDE_POLICY,
        },
        "scientific_safeguards": {
            "experimental_unit": "donor_id (never treat multiple samples per donor as independent)",
            "pairing_policy": (
                "Require >= 1 retained sample in both contrasted states; exclude incomplete pairs."
            ),
            "rqn_policy": "No universal hard RQN cutoff; report RQN >= 3.0 sensitivity.",
            "batch_policy": (
                "Track inferred GenomeScan prefix batch (105379-001 vs 105379-002); report "
                "within-batch dominant sensitivity."
            ),
            "chemistry_uncertainty": (
                "Exact upstream rRNA depletion module and HTSeq -s strandedness flag remain "
                "unconfirmed from gene counts alone."
            ),
            "igv_policy": "Retain IgV in primary; run IgV-excluded sensitivity per G5.",
            "dupcor_caveat": (
                "limma::duplicateCorrelation assumes a single consensus within-donor correlation "
                "across genes; it is NOT a conventional random-intercept linear mixed model and is "
                "restricted strictly to a sensitivity role."
            ),
            "replication_claim_boundary": (
                "All BIO-015 results are exploratory external-assessment outputs; do not claim "
                "validated replication or causality without further checks and owner review."
            ),
        },
        "software_versions": {
            "biodiscovery_version": __version__,
            "python_version": platform.python_version(),
            "numpy_version": np.__version__,
            "pandas_version": pd.__version__,
            "httpx_version": httpx.__version__,
        },
    }
    target = spec_path or (project_root / BIO015_SPEC_REL_PATH)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(yaml.safe_dump(spec, sort_keys=False), encoding="utf-8")
    return spec, target


def build_gse279972_source_spec(
    expected_size_bytes: int | None = GSE279972_RAW_TAR_EXPECTED_BYTES,
) -> SourceFileSpec:
    """Construct the official NCBI GEO source file spec for GSE279972_RAW.tar."""
    return SourceFileSpec(
        accession="GSE279972",
        source_repository="NCBI GEO (FTP suppl)",
        original_filename="GSE279972_RAW.tar",
        description=(
            "Author-deposited per-sample HTSeq v2.0.2 count archive "
            "(109 GRCh38.p13 *.count.txt.gz files; van der Vliet et al., 2026)."
        ),
        file_format="tar archive of gzipped HTSeq count tables",
        source_url=GSE279972_RAW_TAR_URL,
        intended_relative_path=GSE279972_RAW_REL_PATH,
        expected_role="primary_author_htseq_count_archive",
        essential=True,
        expected_size_bytes=expected_size_bytes,
    )


def acquire_gse279972_raw_tar(
    project_root: Path,
    *,
    skip_existing: bool = True,
    manifest_rel_path: str = GSE279972_MANIFEST_REL_PATH,
) -> AcquisitionManifest:
    """Stream and verify official GSE279972_RAW.tar into immutable raw storage."""
    spec = build_gse279972_source_spec()
    with httpx.Client(follow_redirects=True, timeout=180.0) as client:
        record = download_file_streamed(
            spec,
            project_root=project_root,
            client=client,
            skip_existing=skip_existing,
        )
    if record.archive_integrity is None or not record.archive_integrity.valid:
        raise RuntimeError(
            f"GSE279972_RAW.tar failed archive integrity check: {record.archive_integrity}"
        )
    manifest = AcquisitionManifest(
        dataset_accession="GSE279972",
        generated_at_utc=utc_now_iso(),
        acquisition_software_version=f"biodiscovery/{__version__}",
        python_version=platform.python_version(),
        httpx_version=httpx.__version__,
        dry_run=False,
        files=[record],
        notes=[
            "BIO-015 working decision G1: acquired only official GSE279972_RAW.tar; "
            "SRA FASTQs (PRJNA1175643) and Zenodo archives intentionally deferred.",
            "Per-member nested gzip decompression integrity verified without extracting raw files.",
        ],
    )
    manifest_path = project_root / manifest_rel_path
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    json_safe_write(manifest_path, manifest.model_dump(mode="json"))
    return manifest


def verify_gse279972_acquisition(
    project_root: Path,
    manifest_rel_path: str = GSE279972_MANIFEST_REL_PATH,
) -> dict[str, Any]:
    """Offline SHA-256, byte-size, and TAR+nested-gzip verification against manifest."""
    manifest_path = project_root / manifest_rel_path
    if not manifest_path.is_file():
        return {"valid": False, "error": f"Manifest not found: {manifest_rel_path}"}
    data = json.loads(manifest_path.read_text(encoding="utf-8"))
    issues: list[str] = []
    checked = 0
    for fobj in data.get("files", []):
        checked += 1
        fpath = project_root / fobj["local_relative_path"]
        if not fpath.is_file():
            issues.append(f"Missing raw file: {fobj['local_relative_path']}")
            continue
        actual_size = fpath.stat().st_size
        if actual_size != fobj.get("file_size_bytes"):
            issues.append(
                f"Size mismatch for {fobj['local_relative_path']}: "
                f"expected {fobj.get('file_size_bytes')}, got {actual_size}"
            )
        actual_sha = compute_sha256(fpath)
        if actual_sha != fobj.get("sha256"):
            issues.append(
                f"SHA-256 mismatch for {fobj['local_relative_path']}: "
                f"expected {fobj.get('sha256')}, got {actual_sha}"
            )
        arch = inspect_archive_integrity(fpath, expected_filename=fobj.get("original_filename"))
        if not arch.valid:
            issues.append(f"Archive invalid: {arch.error}")
    return {
        "valid": len(issues) == 0 and checked > 0,
        "manifest_relative_path": manifest_rel_path,
        "verified_at_utc": utc_now_iso(),
        "files_checked": checked,
        "issues": issues,
    }


def _strip_ensembl_version(gene_id: str) -> str:
    return gene_id.split(".", 1)[0] if gene_id.startswith("ENS") else gene_id


def parse_htseq_tar_and_reconcile(
    tar_path: Path,
    inventory_df: pd.DataFrame,
) -> ParsedHTSeqData:
    """Stream all *.count.txt.gz HTSeq tables from TAR, validate integers, and reconcile."""
    if not tar_path.is_file():
        raise FileNotFoundError(f"Count archive not found: {tar_path}")

    inv = inventory_df.copy()
    inv["gsm_accession"] = inv["gsm_accession"].astype(str).str.strip()
    inv["source_gs_id"] = inv["source_gs_id"].astype(str).str.strip()
    inv_by_gsm = inv.set_index("gsm_accession", drop=False)

    member_rows: list[dict[str, Any]] = []
    unexpected_files: list[str] = []
    gene_series: dict[str, pd.Series] = {}
    footer_dict: dict[str, dict[str, int]] = {}
    author_symbols: dict[str, str] = {}
    detected_column_counts: set[int] = set()
    reference_gene_index: list[str] | None = None
    mismatched_gs_ids: list[dict[str, str]] = []
    duplicate_features_detected: dict[str, int] = {}

    with tarfile.open(tar_path, mode="r:") as tf:
        for member in sorted(tf.getmembers(), key=lambda m: m.name):
            if not member.isfile():
                continue
            basename = Path(member.name).name
            match = HTSEQ_FILENAME_RE.match(basename)
            if match is None:
                unexpected_files.append(member.name)
                member_rows.append(
                    {
                        "member_name": member.name,
                        "gsm_accession": "",
                        "parsed_gs_id": "",
                        "compressed_size_bytes": member.size,
                        "decompressed_size_bytes": 0,
                        "compressed_sha256": "",
                        "gzip_valid": False,
                        "status": "unexpected_filename",
                    }
                )
                continue

            gsm_id, parsed_gs_id = match.group(1), match.group(2)
            extracted = tf.extractfile(member)
            if extracted is None:
                raise ValueError(f"Unable to read TAR member: {member.name}")
            raw_gz_bytes = extracted.read()
            gz_sha = hashlib.sha256(raw_gz_bytes).hexdigest()
            decompressed_bytes = gzip.decompress(raw_gz_bytes)
            text = decompressed_bytes.decode("utf-8")

            genes: list[str] = []
            counts: list[int] = []
            footers: dict[str, int] = {}
            seen_genes: set[str] = set()
            dup_count = 0

            for line_num, raw_line in enumerate(text.splitlines(), start=1):
                line = raw_line.strip()
                if not line:
                    continue
                parts = line.split("\t")
                if len(parts) == 2:
                    detected_column_counts.add(2)
                    feat, sym_tok, count_str = parts[0].strip(), "", parts[1].strip()
                elif len(parts) == 3:
                    detected_column_counts.add(3)
                    feat, sym_tok, count_str = (
                        parts[0].strip(),
                        parts[1].strip(),
                        parts[2].strip(),
                    )
                else:
                    raise ValueError(
                        f"Malformed HTSeq row in {member.name} line {line_num}: {line!r}"
                    )
                try:
                    c_val = int(count_str)
                except ValueError as exc:
                    raise ValueError(
                        f"Non-integer count in {member.name} line {line_num}: {feat}={count_str!r}"
                    ) from exc
                if c_val < 0:
                    raise ValueError(
                        f"Negative count in {member.name} line {line_num}: {feat}={c_val}"
                    )
                if feat.startswith("__"):
                    footers[feat] = c_val
                else:
                    if feat in seen_genes:
                        dup_count += 1
                    seen_genes.add(feat)
                    genes.append(feat)
                    counts.append(c_val)
                    if sym_tok and feat not in author_symbols:
                        author_symbols[feat] = sym_tok

            if dup_count > 0:
                duplicate_features_detected[gsm_id] = dup_count
                raise ValueError(f"Duplicate gene IDs ({dup_count}) detected in {member.name}")
            if not genes:
                raise ValueError(f"No gene count rows parsed from {member.name}")

            if reference_gene_index is None:
                reference_gene_index = genes
            elif genes != reference_gene_index:
                raise ValueError(f"Gene ID order/set mismatch in {member.name}")

            if gsm_id in gene_series:
                raise ValueError(f"Duplicate GSM sample file detected in TAR: {gsm_id}")
            gene_series[gsm_id] = pd.Series(counts, index=genes, dtype=np.int64)
            footer_dict[gsm_id] = footers

            if gsm_id in inv_by_gsm.index:
                exp_gs = str(inv_by_gsm.loc[gsm_id, "source_gs_id"])
                if exp_gs != parsed_gs_id:
                    mismatched_gs_ids.append(
                        {
                            "gsm_accession": gsm_id,
                            "expected_gs_id": exp_gs,
                            "tar_gs_id": parsed_gs_id,
                        }
                    )
                status = "matched_inventory" if exp_gs == parsed_gs_id else "gs_id_mismatch"
            else:
                status = "unmatched_in_inventory"

            member_rows.append(
                {
                    "member_name": member.name,
                    "gsm_accession": gsm_id,
                    "parsed_gs_id": parsed_gs_id,
                    "compressed_size_bytes": len(raw_gz_bytes),
                    "decompressed_size_bytes": len(decompressed_bytes),
                    "compressed_sha256": gz_sha,
                    "gzip_valid": True,
                    "status": status,
                }
            )

    if not gene_series or reference_gene_index is None:
        raise ValueError(f"No valid *.count.txt.gz HTSeq files found in {tar_path}")

    tar_gsms = set(gene_series.keys())
    inv_gsms = set(inv["gsm_accession"].tolist())
    missing_from_tar = sorted(inv_gsms - tar_gsms)
    extra_in_tar = sorted(tar_gsms - inv_gsms)

    counts_df = pd.DataFrame(gene_series, index=reference_gene_index)
    counts_df = counts_df[sorted(counts_df.columns)]
    counts_df.index.name = "ensembl_gene_id"

    footer_df = pd.DataFrame.from_dict(footer_dict, orient="index").fillna(0).astype(np.int64)
    footer_df.index.name = "gsm_accession"
    footer_df = footer_df.sort_index()

    member_integrity_df = pd.DataFrame(member_rows)

    # Reconciliation merged row per inventory sample (plus any extra TAR sample)
    recon_df = inv.copy()
    recon_df["present_in_tar"] = recon_df["gsm_accession"].isin(tar_gsms)
    recon_df["total_gene_counts"] = (
        recon_df["gsm_accession"].map(counts_df.sum(axis=0).to_dict()).fillna(0).astype(np.int64)
    )
    if "__no_feature" in footer_df.columns:
        recon_df["htseq_no_feature"] = (
            recon_df["gsm_accession"].map(footer_df["__no_feature"].to_dict()).fillna(0).astype(int)
        )
    else:
        recon_df["htseq_no_feature"] = 0
    recon_df["htseq_footer_total"] = (
        recon_df["gsm_accession"].map(footer_df.sum(axis=1).to_dict()).fillna(0).astype(np.int64)
    )
    recon_df["total_all_htseq_rows"] = (
        recon_df["total_gene_counts"] + recon_df["htseq_footer_total"]
    )
    recon_df = recon_df.sort_values("gsm_accession").reset_index(drop=True)

    summary = {
        "n_tar_count_files": int(len(gene_series)),
        "n_inventory_samples": int(len(inv)),
        "n_genes": int(counts_df.shape[0]),
        "htseq_column_counts_observed": sorted(detected_column_counts),
        "n_author_symbols_present": int(len(author_symbols)),
        "n_footer_categories": int(footer_df.shape[1]),
        "footer_categories": sorted(footer_df.columns.tolist()),
        "missing_from_tar": missing_from_tar,
        "extra_in_tar": extra_in_tar,
        "unexpected_files": unexpected_files,
        "mismatched_gs_ids": mismatched_gs_ids,
        "duplicate_features_detected": duplicate_features_detected,
        "all_counts_non_negative_integers": True,
        "exact_1to1_reconciliation": (
            len(missing_from_tar) == 0
            and len(extra_in_tar) == 0
            and len(unexpected_files) == 0
            and len(mismatched_gs_ids) == 0
        ),
    }
    return ParsedHTSeqData(
        counts_df=counts_df,
        footer_df=footer_df,
        member_integrity_df=member_integrity_df,
        reconciliation_df=recon_df,
        reconciliation_summary=summary,
        author_symbols=author_symbols,
    )


def build_feature_annotation_table(
    ensembl_ids: list[str],
    ncbi_annot_path: Path,
    author_symbols: dict[str, str] | None = None,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Map raw Ensembl IDs against GRCh38.p13 NCBI annotation with cardinality tracking."""
    auth_map = author_symbols or {}
    annot = pd.read_csv(
        ncbi_annot_path,
        sep="\t",
        compression="gzip",
        dtype=str,
        keep_default_na=False,
    )
    required_cols = {"GeneID", "Symbol", "GeneType", "EnsemblGeneID", "Status", "ChrAcc"}
    missing = required_cols - set(annot.columns)
    if missing:
        raise ValueError(f"NCBI annotation missing columns: {sorted(missing)}")

    # Keep rows with non-empty EnsemblGeneID
    mapped_src = annot[annot["EnsemblGeneID"].str.strip() != ""].copy()
    mapped_src["ens_clean"] = mapped_src["EnsemblGeneID"].str.strip().map(_strip_ensembl_version)
    # Count how many active (or total) GeneIDs map per Ensembl ID, and vice versa
    ens_to_rows: dict[str, list[dict[str, str]]] = {}
    for row in mapped_src.to_dict(orient="records"):
        ens_to_rows.setdefault(row["ens_clean"], []).append(row)

    # First pass: determine Ensembl -> Entrez mapping
    records: list[dict[str, Any]] = []
    entrez_counts: dict[str, int] = {}
    for raw_ens in ensembl_ids:
        ens_clean = _strip_ensembl_version(raw_ens)
        hits = ens_to_rows.get(ens_clean, [])
        active_hits = [h for h in hits if h["Status"] == "active"]
        chosen_pool = active_hits if active_hits else hits
        if len(chosen_pool) == 1:
            h = chosen_pool[0]
            gid = h["GeneID"].strip()
            entrez_counts[gid] = entrez_counts.get(gid, 0) + 1
            records.append(
                {
                    "ensembl_gene_id": raw_ens,
                    "ensembl_id_stripped": ens_clean,
                    "gene_id": gid,
                    "symbol": h["Symbol"].strip(),
                    "symbol_source": "ncbi_grch38_p13",
                    "author_symbol": auth_map.get(raw_ens, ""),
                    "gene_type": h["GeneType"].strip(),
                    "status": h["Status"].strip(),
                    "chr_acc": h["ChrAcc"].strip(),
                    "ens_to_ncbi_cardinality": "1to1_ens",
                }
            )
        elif len(chosen_pool) > 1:
            h = chosen_pool[0]
            records.append(
                {
                    "ensembl_gene_id": raw_ens,
                    "ensembl_id_stripped": ens_clean,
                    "gene_id": "",
                    "symbol": h["Symbol"].strip(),
                    "symbol_source": "ncbi_grch38_p13",
                    "author_symbol": auth_map.get(raw_ens, ""),
                    "gene_type": h["GeneType"].strip(),
                    "status": h["Status"].strip(),
                    "chr_acc": h["ChrAcc"].strip(),
                    "ens_to_ncbi_cardinality": f"ambiguous_{len(chosen_pool)}",
                }
            )
        else:
            fallback_sym = auth_map.get(raw_ens, "")
            records.append(
                {
                    "ensembl_gene_id": raw_ens,
                    "ensembl_id_stripped": ens_clean,
                    "gene_id": "",
                    "symbol": fallback_sym,
                    "symbol_source": "author_htseq_fallback" if fallback_sym else "unmapped",
                    "author_symbol": fallback_sym,
                    "gene_type": "unmapped_ensembl",
                    "status": "unmapped",
                    "chr_acc": "",
                    "ens_to_ncbi_cardinality": "unmapped",
                }
            )

    feat_df = pd.DataFrame(records)
    # Mark strictly unique 1:1 Ensembl <-> Entrez GeneIDs for frozen BIO-010 fgsea
    feat_df["entrez_1to1"] = feat_df.apply(
        lambda r: (
            r["ens_to_ncbi_cardinality"] == "1to1_ens"
            and bool(r["gene_id"])
            and entrez_counts.get(str(r["gene_id"]), 0) == 1
        ),
        axis=1,
    )
    sym_upper = feat_df["symbol"].str.upper()
    gtype = feat_df["gene_type"].str.strip()
    feat_df["is_rrna"] = (
        (gtype == "rRNA")
        | sym_upper.str.startswith("MT-RNR")
        | sym_upper.str.match(r"^RNA(5S|5-8S|18S|28S|45S)", na=False)
    )
    feat_df["is_mt"] = (feat_df["chr_acc"] == "NC_012920.1") | sym_upper.str.startswith("MT-")
    feat_df["is_igv"] = sym_upper.str.match(IGV_RE, na=False)
    feat_df["is_igc"] = sym_upper.str.match(IGC_RE, na=False)
    feat_df["is_protein_coding"] = gtype.isin({"protein-coding", "protein_coding"})
    feat_df["is_ncrna"] = gtype.isin({"ncRNA", "lncRNA", "miRNA", "snRNA", "snoRNA", "miscRNA"})
    feat_df["is_pseudo"] = gtype == "pseudo"

    summary = {
        "n_total_features": int(len(feat_df)),
        "n_mapped_entrez_1to1": int(feat_df["entrez_1to1"].sum()),
        "n_ens_ambiguous_multi_ncbi": int(
            feat_df["ens_to_ncbi_cardinality"].str.startswith("ambiguous_").sum()
        ),
        "n_unmapped_ensembl": int((feat_df["ens_to_ncbi_cardinality"] == "unmapped").sum()),
        "n_rrna": int(feat_df["is_rrna"].sum()),
        "n_mt": int(feat_df["is_mt"].sum()),
        "n_igv": int(feat_df["is_igv"].sum()),
        "n_igc": int(feat_df["is_igc"].sum()),
        "n_protein_coding": int(feat_df["is_protein_coding"].sum()),
        "n_ncrna": int(feat_df["is_ncrna"].sum()),
        "n_pseudo": int(feat_df["is_pseudo"].sum()),
    }
    return feat_df, summary


def _safe_pearson(x: np.ndarray, y: np.ndarray) -> tuple[float | None, float | None]:
    if len(x) < 3 or np.std(x) < 1e-12 or np.std(y) < 1e-12:
        return None, None
    res = stats.pearsonr(x, y)
    return float(res.statistic), float(res.pvalue)


def _safe_mannwhitney(a: np.ndarray, b: np.ndarray) -> float | None:
    if len(a) < 2 or len(b) < 2:
        return None
    if np.std(np.concatenate([a, b])) < 1e-12:
        return None
    return float(stats.mannwhitneyu(a, b, alternative="two-sided").pvalue)


PHASE1_STATUS_ORDER: tuple[str, ...] = (
    "PASS",
    "PASS_WITH_WARNINGS",
    "EXPLORATORY_FLAG",
    "BLOCKED",
)
WARNING_SEVERITY_TO_STATUS: dict[str, str] = {
    "info": "PASS",
    "warning": "PASS_WITH_WARNINGS",
    "exploratory_flag": "EXPLORATORY_FLAG",
    "blocking": "BLOCKED",
}
WARNING_SEVERITY_ORDER: tuple[str, ...] = ("blocking", "exploratory_flag", "warning", "info")
PHASE1_AUTHORIZATION_RULES: dict[str, dict[str, Any]] = {
    "PASS": {
        "de_enrichment_allowed": True,
        "decision": "AUTHORIZED",
        "rule": "No material warnings; DE/enrichment authorized.",
    },
    "PASS_WITH_WARNINGS": {
        "de_enrichment_allowed": True,
        "decision": "AUTHORIZED_WITH_DISCLOSED_WARNINGS",
        "rule": (
            "Legitimate technical or scientific warnings exist; DE/enrichment authorized "
            "provided every warning is disclosed in the run manifest, CLI output, and report."
        ),
    },
    "EXPLORATORY_FLAG": {
        "de_enrichment_allowed": True,
        "decision": "AUTHORIZED_EXPLORATORY_ONLY",
        "rule": (
            "Confounding aligned with the primary contrast was detected (e.g., within-donor "
            "RNA-quality imbalance or within-donor batch-contrast confounding). DE/enrichment "
            "authorized for exploratory use only; outputs must not be presented as confirmatory "
            "results or as validated external replication."
        ),
    },
    "BLOCKED": {
        "de_enrichment_allowed": False,
        "decision": "NOT_AUTHORIZED",
        "rule": (
            "DE/enrichment not authorized. Triggered by inexact sample reconciliation, fewer "
            "than 2 complete paired donors, reported-vs-transcriptomic sex discordance, or "
            "cross-donor near-duplicate expression profiles (sample-identity integrity failures)."
        ),
    },
}
PHASE1_OVERRIDE_POLICY = (
    "No override mechanism is implemented in BIO-015.1. Sample-identity integrity failures "
    "(sex discordance, cross-donor near-duplicates) block DE/enrichment unconditionally and "
    "require sample-identity investigation plus an owner-approved code/governance change."
)
MIN_PRIMARY_PAIRED_DONORS = 2
HIGH_MT_PCT = 25.0
BORDERLINE_NON_RRNA_COUNTS = 3_000_000
NEAR_DUPLICATE_PEARSON_R = 0.99
QC_ASSOCIATION_ALPHA = 0.05
MIN_DONORS_FOR_IMBALANCE_TEST = 6


def _fmt_p(p: float | None) -> str:
    if p is None or not np.isfinite(p):
        return "n/a"
    return f"{p:.2e}"


def _make_warning(
    code: str,
    gate: str,
    severity: str,
    message: str,
    evidence: dict[str, Any] | None = None,
) -> dict[str, Any]:
    if severity not in WARNING_SEVERITY_TO_STATUS:
        raise ValueError(f"Unknown warning severity: {severity}")
    return {
        "code": code,
        "gate": gate,
        "severity": severity,
        "message": message,
        "evidence": evidence or {},
    }


def _status_from_warnings(warnings: list[dict[str, Any]]) -> str:
    status = "PASS"
    for w in warnings:
        cand = WARNING_SEVERITY_TO_STATUS[w["severity"]]
        if PHASE1_STATUS_ORDER.index(cand) > PHASE1_STATUS_ORDER.index(status):
            status = cand
    return status


def sort_warnings_by_severity(warnings: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Stable sort: blocking, exploratory_flag, warning, info."""
    return sorted(warnings, key=lambda w: WARNING_SEVERITY_ORDER.index(w["severity"]))


def resolve_phase1_authorization(warnings: list[dict[str, Any]]) -> dict[str, Any]:
    """Derive overall Phase 1 status and DE/enrichment authorization from gate warnings.

    The overall status is the most severe warning status. Only ``BLOCKED`` withholds
    authorization; ``EXPLORATORY_FLAG`` authorizes exploratory use only.
    """
    status = _status_from_warnings(warnings)
    rule = PHASE1_AUTHORIZATION_RULES[status]

    def _codes(sev: str) -> list[str]:
        return [w["code"] for w in warnings if w["severity"] == sev]

    return {
        "overall_phase1_status": status,
        "de_enrichment_allowed": bool(rule["de_enrichment_allowed"]),
        "decision": rule["decision"],
        "rule_applied": rule["rule"],
        "blocking_reason_codes": _codes("blocking"),
        "exploratory_reason_codes": _codes("exploratory_flag"),
        "warning_reason_codes": _codes("warning"),
        "reasons": [
            f"{w['severity']}: {w['code']} ({w['gate']})"
            for w in sort_warnings_by_severity(warnings)
            if w["severity"] != "info"
        ],
        "override_mechanism": "none_implemented",
        "override_policy": PHASE1_OVERRIDE_POLICY,
        "authorization_rules": {
            k: {"de_enrichment_allowed": v["de_enrichment_allowed"], "decision": v["decision"]}
            for k, v in PHASE1_AUTHORIZATION_RULES.items()
        },
    }


def _within_donor_paired_imbalance(df: pd.DataFrame, col: str) -> dict[str, Any]:
    """Within-donor (Focal mean - PLWM mean) differences of a sample-level covariate."""
    per_donor: list[dict[str, Any]] = []
    for donor_id, grp in df.groupby("source_donor_id"):
        f_vals = grp.loc[grp["canonical_tissue_state"] == "Focal_Lesion", col].astype(float)
        p_vals = grp.loc[grp["canonical_tissue_state"] == "PLWM", col].astype(float)
        if f_vals.notna().any() and p_vals.notna().any():
            f_m, p_m = float(f_vals.mean()), float(p_vals.mean())
            per_donor.append(
                {
                    "donor_id": str(donor_id),
                    "focal_mean": round(f_m, 4),
                    "plwm_mean": round(p_m, 4),
                    "focal_minus_plwm": round(f_m - p_m, 4),
                }
            )
    diffs = np.array([r["focal_minus_plwm"] for r in per_donor], dtype=float)
    n = int(len(diffs))
    t_p: float | None = None
    w_p: float | None = None
    if n >= 3 and float(np.std(diffs)) > 1e-12:
        t_p = float(stats.ttest_1samp(diffs, 0.0).pvalue)
    nonzero = diffs[diffs != 0]
    if len(nonzero) >= MIN_DONORS_FOR_IMBALANCE_TEST:
        w_p = float(stats.wilcoxon(nonzero).pvalue)
    return {
        "covariate": col,
        "n_donors_evaluated": n,
        "n_focal_lower": int((diffs < 0).sum()),
        "n_focal_higher": int((diffs > 0).sum()),
        "n_tied": int((diffs == 0).sum()),
        "mean_diff": round(float(diffs.mean()), 4) if n else None,
        "median_diff": round(float(np.median(diffs)), 4) if n else None,
        "paired_t_p": t_p,
        "wilcoxon_signed_rank_p": w_p,
        "per_donor": per_donor,
    }


def _sample_brief_records(df: pd.DataFrame) -> list[dict[str, Any]]:
    return [
        {
            "gsm_accession": str(r["gsm_accession"]),
            "source_unifying_code": str(r["source_unifying_code"]),
            "source_donor_id": str(r["source_donor_id"]),
            "canonical_tissue_state": str(r["canonical_tissue_state"]),
            "mt_pct": round(float(r["mt_pct"]), 2),
            "source_rqn": float(r["source_rqn"]) if pd.notna(r["source_rqn"]) else None,
        }
        for _, r in df.sort_values("mt_pct", ascending=False).iterrows()
    ]


def _summarize_primary_cohort(primary_df: pd.DataFrame, qc_df: pd.DataFrame) -> dict[str, Any]:
    """Descriptive accounting and confounding diagnostics for the primary paired cohort."""
    donors = sorted(primary_df["source_donor_id"].astype(str).unique().tolist())

    batches_all = qc_df.groupby(qc_df["source_donor_id"].astype(str))[
        "inferred_genomescan_batch"
    ].apply(lambda s: sorted({str(x) for x in s}))
    cross_batch_all = sorted(d for d, b in batches_all.items() if len(b) > 1)

    perfect: list[dict[str, Any]] = []
    partial: list[dict[str, Any]] = []
    for donor_id, grp in primary_df.groupby(primary_df["source_donor_id"].astype(str)):
        fb = set(
            grp.loc[grp["canonical_tissue_state"] == "Focal_Lesion", "inferred_genomescan_batch"]
            .astype(str)
            .tolist()
        )
        pb = set(
            grp.loc[grp["canonical_tissue_state"] == "PLWM", "inferred_genomescan_batch"]
            .astype(str)
            .tolist()
        )
        rec = {"donor_id": donor_id, "focal_batches": sorted(fb), "plwm_batches": sorted(pb)}
        if fb and pb and fb.isdisjoint(pb):
            perfect.append(rec)
        elif fb != pb:
            partial.append(rec)

    mt_full = qc_df[qc_df["mt_pct"] > HIGH_MT_PCT]
    mt_prim = primary_df[primary_df["mt_pct"] > HIGH_MT_PCT]
    max_idx = qc_df["mt_pct"].idxmax() if len(qc_df) else None
    return {
        "definition": (
            "Source samples passing objective exclusions (>= 2M assigned counts, <= 90% rRNA, "
            "no sex discordance) from donors with >= 1 Focal_Lesion and >= 1 PLWM sample; "
            "restricted to Focal_Lesion and PLWM states. Modeled as one summed donor-state "
            "pseudobulk profile per donor and state."
        ),
        "n_donors": len(donors),
        "donors": donors,
        "n_donor_state_profiles": 2 * len(donors),
        "n_source_samples": int(len(primary_df)),
        "n_focal_samples": int((primary_df["canonical_tissue_state"] == "Focal_Lesion").sum()),
        "n_plwm_samples": int((primary_df["canonical_tissue_state"] == "PLWM").sum()),
        "within_donor_rqn_focal_minus_plwm": _within_donor_paired_imbalance(
            primary_df, "source_rqn"
        ),
        "within_donor_rna_conc_focal_minus_plwm": _within_donor_paired_imbalance(
            primary_df, "source_rna_conc_ng_ul"
        ),
        "high_mt": {
            "threshold_pct": HIGH_MT_PCT,
            "n_full_cohort": int(len(mt_full)),
            "n_full_cohort_total": int(len(qc_df)),
            "full_cohort_samples": _sample_brief_records(mt_full),
            "n_primary_cohort": int(len(mt_prim)),
            "n_primary_cohort_total": int(len(primary_df)),
            "primary_cohort_samples": _sample_brief_records(mt_prim),
            "max_mt_pct": round(float(qc_df["mt_pct"].max()), 2) if len(qc_df) else None,
            "max_mt_gsm": str(qc_df.loc[max_idx, "gsm_accession"]) if max_idx is not None else None,
        },
        "batch": {
            "cross_batch_donors_all_samples": cross_batch_all,
            "primary_perfect_within_donor_batch_confounded": perfect,
            "primary_partial_within_donor_batch_split": partial,
        },
    }


def run_phase1_verification_gates(
    parsed: ParsedHTSeqData,
    feat_df: pd.DataFrame,
    *,
    min_assigned_libsize: int = 2_000_000,
    extreme_rrna_pct: float = 90.0,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Execute the four mandatory Phase 1 verification gates without hard-coding PASS."""
    counts_df = parsed.counts_df
    sample_cols = list(counts_df.columns)
    counts_mat = counts_df.to_numpy(dtype=np.float64)
    feat_idx = feat_df.set_index("ensembl_gene_id").loc[counts_df.index]

    total_gene_counts = counts_mat.sum(axis=0)
    rrna_mask = feat_idx["is_rrna"].to_numpy()
    mt_mask = feat_idx["is_mt"].to_numpy()
    igv_mask = feat_idx["is_igv"].to_numpy()
    igc_mask = feat_idx["is_igc"].to_numpy()
    pc_mask = feat_idx["is_protein_coding"].to_numpy()
    nc_mask = feat_idx["is_ncrna"].to_numpy()
    ps_mask = feat_idx["is_pseudo"].to_numpy()
    active_non_rrna_mask = (~rrna_mask) & (feat_idx["status"].to_numpy() != "discontinued")

    rrna_counts = (
        counts_mat[rrna_mask].sum(axis=0) if rrna_mask.any() else np.zeros(len(sample_cols))
    )
    mt_counts = counts_mat[mt_mask].sum(axis=0) if mt_mask.any() else np.zeros(len(sample_cols))
    igv_counts = counts_mat[igv_mask].sum(axis=0) if igv_mask.any() else np.zeros(len(sample_cols))
    igc_counts = counts_mat[igc_mask].sum(axis=0) if igc_mask.any() else np.zeros(len(sample_cols))
    pc_counts = counts_mat[pc_mask].sum(axis=0) if pc_mask.any() else np.zeros(len(sample_cols))
    nc_counts = counts_mat[nc_mask].sum(axis=0) if nc_mask.any() else np.zeros(len(sample_cols))
    ps_counts = counts_mat[ps_mask].sum(axis=0) if ps_mask.any() else np.zeros(len(sample_cols))
    non_rrna_counts = counts_mat[active_non_rrna_mask].sum(axis=0)
    detected_genes = (counts_mat > 0).sum(axis=0)

    denom = np.maximum(total_gene_counts, 1.0)
    # Library-size-normalized log2(CPM + 0.5) on active non-rRNA counts for descriptive QC
    nr_denom = np.maximum(non_rrna_counts, 1.0)
    log2_cpm = np.log2(counts_mat / nr_denom[None, :] * 1e6 + 0.5)
    sym_to_pos: dict[str, list[int]] = {}
    for pos, sym in enumerate(feat_idx["symbol"].astype(str).str.upper()):
        if sym:
            sym_to_pos.setdefault(sym, []).append(pos)

    def _marker_vec(sym: str) -> np.ndarray | None:
        ps = sym_to_pos.get(sym.upper())
        if not ps:
            return None
        return log2_cpm[ps].mean(axis=0)

    xist_v = _marker_vec("XIST")
    tsix_v = _marker_vec("TSIX")
    y6_vecs = [v for s in SEX_Y6_PANEL if (v := _marker_vec(s)) is not None]
    yhom_vecs = [v for s in SEX_Y_HOMOLOGS if (v := _marker_vec(s)) is not None]
    has_sex_panel = xist_v is not None and len(y6_vecs) >= 2
    y6_mean = np.mean(y6_vecs, axis=0) if y6_vecs else np.full(len(sample_cols), np.nan)
    y6_det = (
        np.sum([np.array(v) > np.log2(1.0 + 0.5) for v in y6_vecs], axis=0)
        if y6_vecs
        else np.zeros(len(sample_cols), dtype=int)
    )
    yhom_mean = np.mean(yhom_vecs, axis=0) if yhom_vecs else np.full(len(sample_cols), np.nan)

    # Ependymal marker composite
    ep_vecs = [v for s in EPENDYMAL_MARKERS if (v := _marker_vec(s)) is not None]
    ep_mean = np.mean(ep_vecs, axis=0) if ep_vecs else np.full(len(sample_cols), np.nan)

    # Per-sample QC table merged with inventory metadata
    qc_rows: list[dict[str, Any]] = []
    meta_map = parsed.reconciliation_df.set_index("gsm_accession").to_dict(orient="index")
    for j, gsm in enumerate(sample_cols):
        m = meta_map[gsm]
        tot = float(total_gene_counts[j])
        nr = float(non_rrna_counts[j])
        rrna_p = 100.0 * float(rrna_counts[j]) / denom[j]
        sex_rep = str(m.get("source_sex", "")).strip().lower()
        xist_val = float(xist_v[j]) if xist_v is not None else np.nan
        tsix_val = float(tsix_v[j]) if tsix_v is not None else np.nan
        y6_val = float(y6_mean[j])
        y6_d = int(y6_det[j])

        if not has_sex_panel:
            sex_status = "not_assessable_missing_markers"
        elif nr < 100_000:
            sex_status = "inconclusive_low_depth"
        elif sex_rep in ("m", "male"):
            if xist_val <= 4.5 and y6_val >= 3.5:
                sex_status = "concordant"
            elif xist_val >= 8.0 and y6_val <= 1.2:
                sex_status = "discordant"
            else:
                sex_status = "inconclusive"
        elif sex_rep in ("f", "female"):
            if xist_val >= 8.0 and y6_val <= 1.2:
                sex_status = "concordant"
            elif xist_val <= 4.5 and y6_val >= 3.5:
                sex_status = "discordant"
            else:
                sex_status = "inconclusive"
        else:
            sex_status = "unknown_reported_sex"

        qc_rows.append(
            {
                "gsm_accession": gsm,
                "source_gs_id": m.get("source_gs_id", ""),
                "inferred_genomescan_batch": m.get("inferred_genomescan_batch", ""),
                "source_unifying_code": m.get("source_unifying_code", ""),
                "source_donor_id": m.get("source_donor_id", ""),
                "source_tissue_block_id": m.get("source_tissue_block_id", ""),
                "canonical_diagnosis": m.get("canonical_diagnosis", ""),
                "canonical_tissue_state": m.get("canonical_tissue_state", ""),
                "canonical_lesion_stage": m.get("canonical_lesion_stage", ""),
                "source_lesion_type_9": m.get("source_lesion_type_9", ""),
                "source_microglia_morphology": m.get("source_microglia_morphology", ""),
                "source_ventricle_flag": int(m.get("source_ventricle_flag", 0)),
                "source_sex": sex_rep,
                "source_age_years": float(m["source_age_years"])
                if str(m.get("source_age_years", "")).strip()
                else np.nan,
                "source_rqn": float(m["source_rqn"])
                if str(m.get("source_rqn", "")).strip()
                else np.nan,
                "source_rna_conc_ng_ul": float(m["source_rna_conc_ng_ul"])
                if str(m.get("source_rna_conc_ng_ul", "")).strip()
                else np.nan,
                "sra_total_spots": int(m.get("sra_total_spots", 0)),
                "total_gene_counts": int(tot),
                "active_non_rrna_counts": int(nr),
                "htseq_footer_total": int(m.get("htseq_footer_total", 0)),
                "detected_genes": int(detected_genes[j]),
                "rrna_pct": round(rrna_p, 4),
                "mt_pct": round(100.0 * float(mt_counts[j]) / denom[j], 4),
                "protein_coding_pct": round(100.0 * float(pc_counts[j]) / denom[j], 4),
                "ncrna_pct": round(100.0 * float(nc_counts[j]) / denom[j], 4),
                "pseudo_pct": round(100.0 * float(ps_counts[j]) / denom[j], 4),
                "igv_pct": round(100.0 * float(igv_counts[j]) / denom[j], 4),
                "igc_pct": round(100.0 * float(igc_counts[j]) / denom[j], 4),
                "flag_libsize_lt_2m": bool(tot < min_assigned_libsize),
                "flag_non_rrna_lt_3m": bool(nr < 3_000_000),
                "flag_rrna_gt_90": bool(rrna_p > extreme_rrna_pct),
                "flag_rqn_lt_3": bool(
                    pd.notna(m.get("source_rqn")) and float(m["source_rqn"]) < 3.0
                ),
                "flag_rna_conc_lt_1": bool(
                    pd.notna(m.get("source_rna_conc_ng_ul"))
                    and float(m["source_rna_conc_ng_ul"]) < 1.0
                ),
                "xist_log2cpm": round(xist_val, 3) if np.isfinite(xist_val) else np.nan,
                "tsix_log2cpm": round(tsix_val, 3) if np.isfinite(tsix_val) else np.nan,
                "y6_mean_log2cpm": round(y6_val, 3) if np.isfinite(y6_val) else np.nan,
                "y6_detected_count": y6_d,
                "y_homolog_mean_log2cpm": round(float(yhom_mean[j]), 3)
                if np.isfinite(yhom_mean[j])
                else np.nan,
                "sex_qc_status": sex_status,
                "ependymal_marker_mean_log2cpm": round(float(ep_mean[j]), 3)
                if np.isfinite(ep_mean[j])
                else np.nan,
                "donor_cross_batch_split_flag": str(
                    m.get("donor_cross_batch_split_flag", "")
                ).lower()
                == "true",
            }
        )
    qc_df = pd.DataFrame(qc_rows)

    # Primary paired Focal-vs-PLWM cohort (objective exclusions: <2M, >90% rRNA, sex discordance)
    elig_mask = (
        (~qc_df["flag_libsize_lt_2m"])
        & (~qc_df["flag_rrna_gt_90"])
        & (qc_df["sex_qc_status"] != "discordant")
    )
    elig_df = qc_df[elig_mask]
    paired_donors = sorted(
        str(d)
        for d, grp in elig_df.groupby("source_donor_id")
        if {"Focal_Lesion", "PLWM"} <= set(grp["canonical_tissue_state"].tolist())
    )
    paired_ok = len(paired_donors)
    primary_df = elig_df[
        elig_df["source_donor_id"].astype(str).isin(paired_donors)
        & elig_df["canonical_tissue_state"].isin({"Focal_Lesion", "PLWM"})
    ]
    primary_summary = _summarize_primary_cohort(primary_df, qc_df)

    # Gate 1: Library size & Table 1 (-2 IL, -2 RL) reconciliation
    g1_key = "gate1_library_size_rrna"
    g1_warn: list[dict[str, Any]] = []
    lt2m_df = qc_df[qc_df["flag_libsize_lt_2m"]].copy()
    lt2m_class_counts = lt2m_df["source_lesion_type_9"].value_counts().to_dict()
    reconciles_table1_105 = (
        len(qc_df) - len(lt2m_df) == 105
        and lt2m_class_counts.get("4", 0) == 2
        and lt2m_class_counts.get("6", 0) == 2
    )
    if len(lt2m_df) > 0:
        detail = ", ".join(
            f"{r.gsm_accession} ({r.source_unifying_code}, {r.source_donor_id}, "
            f"class {r.source_lesion_type_9}, {int(r.total_gene_counts):,})"
            for r in lt2m_df.itertuples()
        )
        g1_warn.append(
            _make_warning(
                "LIB_LT_2M",
                g1_key,
                "warning",
                f"{len(lt2m_df)} libraries have < {min_assigned_libsize:,} assigned gene counts "
                "and are objectively excluded from every modeled contrast except "
                f"Sens_All_GEO_109_NoLibExclusion: {detail}.",
                {"gsm_accessions": lt2m_df["gsm_accession"].tolist()},
            )
        )
    borderline_df = qc_df[(~qc_df["flag_libsize_lt_2m"]) & qc_df["flag_non_rrna_lt_3m"]]
    if len(borderline_df) > 0:
        detail = ", ".join(
            f"{r.gsm_accession} ({r.source_donor_id}, {r.canonical_tissue_state}, "
            f"{int(r.active_non_rrna_counts):,})"
            for r in borderline_df.itertuples()
        )
        g1_warn.append(
            _make_warning(
                "LIB_BORDERLINE_2M_3M",
                g1_key,
                "warning",
                f"{len(borderline_df)} retained libraries have >= {min_assigned_libsize:,} "
                f"assigned counts but < {BORDERLINE_NON_RRNA_COUNTS:,} active non-rRNA counts "
                f"(borderline depth; retained in the primary analysis; no >= 3M sensitivity "
                f"is run in BIO-015): {detail}.",
                {"gsm_accessions": borderline_df["gsm_accession"].tolist()},
            )
        )
    n_rrna_gt_90 = int(qc_df["flag_rrna_gt_90"].sum())
    if n_rrna_gt_90 > 0:
        g1_warn.append(
            _make_warning(
                "RRNA_GT_90_PCT",
                g1_key,
                "warning",
                f"{n_rrna_gt_90} libraries exceed {extreme_rrna_pct}% rRNA and are excluded.",
            )
        )
    if len(qc_df) == 109 and not reconciles_table1_105:
        g1_warn.append(
            _make_warning(
                "TABLE1_RECONCILIATION_MISMATCH",
                g1_key,
                "warning",
                "The < 2M exclusion does not reproduce the publication Table 1 accounting "
                "(109 GEO samples - 2 IL - 2 RL = 105).",
                {"lt_2m_class_counts": lt2m_class_counts},
            )
        )
    gate1 = {
        "gate_id": "G2_1_library_size_and_rrna",
        "status": _status_from_warnings(g1_warn),
        "n_samples_total": int(len(qc_df)),
        "n_libsize_lt_2m": int(len(lt2m_df)),
        "samples_libsize_lt_2m": lt2m_df[
            [
                "gsm_accession",
                "source_unifying_code",
                "source_donor_id",
                "source_lesion_type_9",
                "total_gene_counts",
                "active_non_rrna_counts",
                "source_rqn",
                "source_rna_conc_ng_ul",
            ]
        ].to_dict(orient="records"),
        "lt_2m_class_counts": lt2m_class_counts,
        "exact_match_to_table1_105_minus2IL_minus2RL": bool(reconciles_table1_105),
        "n_non_rrna_lt_3m": int(qc_df["flag_non_rrna_lt_3m"].sum()),
        "n_borderline_2m_3m": int(len(borderline_df)),
        "samples_borderline_2m_3m": borderline_df["gsm_accession"].tolist(),
        "n_rrna_gt_90": n_rrna_gt_90,
        "assigned_counts_min": int(qc_df["total_gene_counts"].min()),
        "assigned_counts_median": int(qc_df["total_gene_counts"].median()),
        "assigned_counts_max": int(qc_df["total_gene_counts"].max()),
        "rrna_pct_median": round(float(qc_df["rrna_pct"].median()), 4),
        "rrna_pct_max": round(float(qc_df["rrna_pct"].max()), 4),
        "warnings": g1_warn,
    }

    # Gate 2: Chemistry, biotypes, MT burden, IgV & BIO-012 bulk-only marker detection
    g2_key = "gate2_chemistry_biotype"
    g2_warn: list[dict[str, Any]] = [
        _make_warning(
            "CHEMISTRY_RRNA_DEPLETION_UNKNOWN",
            g2_key,
            "warning",
            "Exact upstream rRNA-depletion vs poly-A selection kit module cannot be confirmed "
            "from HTSeq count tables alone (requires sequencing/protocol manifest or FASTQs).",
        ),
        _make_warning(
            "HTSEQ_STRANDEDNESS_UNKNOWN",
            g2_key,
            "warning",
            "Exact HTSeq -s strandedness flag cannot be inferred from gene count totals; "
            "strand mis-specification would bias antisense/overlapping-locus counts.",
        ),
    ]
    marker_det: dict[str, dict[str, Any]] = {}
    for sym in BIO012_BULK_ONLY_MARKERS:
        ps = sym_to_pos.get(sym.upper(), [])
        if ps:
            c_sum = counts_mat[ps].sum(axis=0)
            marker_det[sym] = {
                "present_in_annotation": True,
                "n_features": len(ps),
                "samples_ge_1_count": int((c_sum >= 1).sum()),
                "samples_ge_10_counts": int((c_sum >= 10).sum()),
                "median_counts": float(np.median(c_sum)),
            }
        else:
            marker_det[sym] = {"present_in_annotation": False, "n_features": 0}
    absent_markers = [s for s, v in marker_det.items() if not v["present_in_annotation"]]
    if absent_markers:
        g2_warn.append(
            _make_warning(
                "BIO012_BULK_MARKERS_ABSENT",
                g2_key,
                "warning",
                f"BIO-012 bulk-only markers absent from annotation: {', '.join(absent_markers)}.",
            )
        )
    hm = primary_summary["high_mt"]
    if hm["n_full_cohort"] > 0:
        g2_warn.append(
            _make_warning(
                "MT_PCT_GT_25",
                g2_key,
                "warning",
                f"{hm['n_full_cohort']}/{hm['n_full_cohort_total']} GEO samples (full cohort) "
                f"have MT- read share > {HIGH_MT_PCT:.0f}% (max {hm['max_mt_pct']}% in "
                f"{hm['max_mt_gsm']}); {hm['n_primary_cohort']}/{hm['n_primary_cohort_total']} "
                "source samples in the primary Focal-vs-PLWM cohort exceed the threshold. "
                "No MT% exclusion, adjustment, or sensitivity is performed in BIO-015.",
                {
                    "full_cohort_gsm": [r["gsm_accession"] for r in hm["full_cohort_samples"]],
                    "primary_cohort_gsm": [
                        r["gsm_accession"] for r in hm["primary_cohort_samples"]
                    ],
                },
            )
        )

    biotype_medians = {
        col: {
            "median_pct": round(float(qc_df[col].median()), 4),
            "min_pct": round(float(qc_df[col].min()), 4),
            "max_pct": round(float(qc_df[col].max()), 4),
        }
        for col in (
            "protein_coding_pct",
            "rrna_pct",
            "ncrna_pct",
            "pseudo_pct",
            "mt_pct",
            "igv_pct",
            "igc_pct",
        )
    }
    igv_nonzero = int((counts_mat[igv_mask].sum(axis=0) > 0).sum()) if igv_mask.any() else 0
    gate2 = {
        "gate_id": "G2_2_chemistry_and_biotype",
        "status": _status_from_warnings(g2_warn),
        "biotype_read_fractions": biotype_medians,
        "igv_features_in_matrix": int(igv_mask.sum()),
        "igv_samples_with_nonzero_counts": igv_nonzero,
        "bio012_bulk_only_markers": marker_det,
        "mt_pct_gt_25": hm,
        "unknowns": [
            w["message"]
            for w in g2_warn
            if w["code"] in {"CHEMISTRY_RRNA_DEPLETION_UNKNOWN", "HTSEQ_STRANDEDNESS_UNKNOWN"}
        ],
        "warnings": g2_warn,
    }

    # Gate 3: Sex concordance (sample-identity integrity)
    g3_key = "gate3_sex_concordance"
    g3_warn: list[dict[str, Any]] = []
    sex_counts = qc_df["sex_qc_status"].value_counts().to_dict()
    discordant_df = qc_df[qc_df["sex_qc_status"] == "discordant"]
    if len(discordant_df) > 0:
        detail = ", ".join(
            f"{r.gsm_accession} ({r.source_donor_id}, reported {r.source_sex}, "
            f"XIST={r.xist_log2cpm}, Y6={r.y6_mean_log2cpm})"
            for r in discordant_df.itertuples()
        )
        g3_warn.append(
            _make_warning(
                "SEX_DISCORDANCE",
                g3_key,
                "blocking",
                f"{len(discordant_df)} samples show reported-vs-transcriptomic sex discordance "
                f"(possible sample swap or metadata error): {detail}. Labels are never "
                "silently reassigned.",
                {"gsm_accessions": discordant_df["gsm_accession"].tolist()},
            )
        )
    n_non_concordant = int(len(qc_df) - sex_counts.get("concordant", 0) - len(discordant_df))
    if n_non_concordant > 0:
        g3_warn.append(
            _make_warning(
                "SEX_NOT_FULLY_ASSESSABLE",
                g3_key,
                "warning",
                f"{n_non_concordant} samples could not be confirmed sex-concordant "
                f"(status counts: {sex_counts}).",
            )
        )
    gate3 = {
        "gate_id": "G2_3_sex_concordance",
        "status": _status_from_warnings(g3_warn),
        "status_counts": sex_counts,
        "discordant_samples": discordant_df[
            [
                "gsm_accession",
                "source_donor_id",
                "source_sex",
                "xist_log2cpm",
                "y6_mean_log2cpm",
                "total_gene_counts",
            ]
        ].to_dict(orient="records"),
        "note": "Never silently reassign discordant sex labels.",
        "warnings": g3_warn,
    }

    # Gate 4: Duplicate screening, PCA/batch associations, contrast confounding, Ventricle==1
    g4_key = "gate4_duplicates_batch_ventricle"
    g4_warn: list[dict[str, Any]] = []
    keep_pca_mask = ~qc_df["flag_libsize_lt_2m"].to_numpy()
    if keep_pca_mask.sum() < 3:
        keep_pca_mask = np.ones(len(qc_df), dtype=bool)
    lcpm_sub = log2_cpm[active_non_rrna_mask][:, keep_pca_mask]
    gene_vars = np.var(lcpm_sub, axis=1)
    top_k = min(2000, len(gene_vars))
    top_idx = np.argsort(gene_vars)[::-1][:top_k]
    x_hvg = lcpm_sub[top_idx].T  # samples x genes
    x_cent = x_hvg - x_hvg.mean(axis=0, keepdims=True)
    # Pairwise correlation across retained samples
    corr_mat = np.corrcoef(x_hvg)
    sub_qc = qc_df.loc[keep_pca_mask].reset_index(drop=True)
    high_corr_pairs: list[dict[str, Any]] = []
    for i in range(len(sub_qc)):
        for j in range(i + 1, len(sub_qc)):
            rval = float(corr_mat[i, j])
            if np.isfinite(rval) and rval >= NEAR_DUPLICATE_PEARSON_R:
                high_corr_pairs.append(
                    {
                        "gsm_a": sub_qc.loc[i, "gsm_accession"],
                        "donor_a": sub_qc.loc[i, "source_donor_id"],
                        "gsm_b": sub_qc.loc[j, "gsm_accession"],
                        "donor_b": sub_qc.loc[j, "source_donor_id"],
                        "same_donor": bool(
                            sub_qc.loc[i, "source_donor_id"] == sub_qc.loc[j, "source_donor_id"]
                        ),
                        "pearson_r": round(rval, 5),
                    }
                )
    cross_donor_dups = [p for p in high_corr_pairs if not p["same_donor"]]
    same_donor_dups = [p for p in high_corr_pairs if p["same_donor"]]
    if cross_donor_dups:
        detail = ", ".join(
            f"{p['gsm_a']} ({p['donor_a']}) ~ {p['gsm_b']} ({p['donor_b']}) r={p['pearson_r']}"
            for p in cross_donor_dups[:10]
        )
        g4_warn.append(
            _make_warning(
                "CROSS_DONOR_NEAR_DUPLICATE",
                g4_key,
                "blocking",
                f"{len(cross_donor_dups)} cross-donor sample pairs have HVG log2-CPM Pearson "
                f"r >= {NEAR_DUPLICATE_PEARSON_R} (possible duplicated library or sample swap): "
                f"{detail}.",
                {"pairs": cross_donor_dups[:25]},
            )
        )
    if same_donor_dups:
        g4_warn.append(
            _make_warning(
                "SAME_DONOR_NEAR_DUPLICATE",
                g4_key,
                "warning",
                f"{len(same_donor_dups)} same-donor sample pairs have Pearson "
                f"r >= {NEAR_DUPLICATE_PEARSON_R}; verify these are distinct tissue samples.",
                {"pairs": same_donor_dups[:25]},
            )
        )

    u, svals, _ = np.linalg.svd(x_cent, full_matrices=False)
    n_pcs = min(3, len(svals))
    tot_var = float(np.sum(svals**2)) or 1.0
    pc_coords = u[:, :n_pcs] * svals[:n_pcs]
    pc_var_pct = [round(100.0 * float(svals[k] ** 2) / tot_var, 2) for k in range(n_pcs)]

    pca_df = sub_qc[
        [
            "gsm_accession",
            "source_donor_id",
            "canonical_tissue_state",
            "canonical_lesion_stage",
            "inferred_genomescan_batch",
            "source_rqn",
            "source_sex",
            "source_ventricle_flag",
        ]
    ].copy()
    for k in range(n_pcs):
        pca_df[f"PC{k + 1}"] = pc_coords[:, k]

    pca_assoc: dict[str, dict[str, Any]] = {}
    for k in range(n_pcs):
        pk = f"PC{k + 1}"
        vec = pc_coords[:, k]
        row_assoc: dict[str, Any] = {"variance_pct": pc_var_pct[k]}
        for cont in ("source_rqn", "source_rna_conc_ng_ul", "source_age_years"):
            vals = sub_qc[cont].to_numpy(dtype=float)
            fin = np.isfinite(vals)
            r, p = _safe_pearson(vec[fin], vals[fin]) if fin.sum() >= 3 else (None, None)
            row_assoc[cont] = {"r": round(r, 4) if r is not None else None, "p": p}
        batches = sorted(sub_qc["inferred_genomescan_batch"].unique().tolist())
        if len(batches) == 2:
            a = vec[sub_qc["inferred_genomescan_batch"].to_numpy() == batches[0]]
            b = vec[sub_qc["inferred_genomescan_batch"].to_numpy() == batches[1]]
            row_assoc["inferred_batch_mwu_p"] = _safe_mannwhitney(a, b)
        sexes = sorted(sub_qc["source_sex"].unique().tolist())
        if len(sexes) == 2:
            a = vec[sub_qc["source_sex"].to_numpy() == sexes[0]]
            b = vec[sub_qc["source_sex"].to_numpy() == sexes[1]]
            row_assoc["sex_mwu_p"] = _safe_mannwhitney(a, b)
        t_foc = vec[sub_qc["canonical_tissue_state"].to_numpy() == "Focal_Lesion"]
        t_plw = vec[sub_qc["canonical_tissue_state"].to_numpy() == "PLWM"]
        row_assoc["focal_vs_plwm_mwu_p"] = _safe_mannwhitney(t_foc, t_plw)
        pca_assoc[pk] = row_assoc

    rqn_assoc = [
        (pk, a["source_rqn"]["r"], a["source_rqn"]["p"])
        for pk, a in pca_assoc.items()
        if pk in ("PC1", "PC2")
        and a["source_rqn"]["p"] is not None
        and a["source_rqn"]["p"] < QC_ASSOCIATION_ALPHA
    ]
    if rqn_assoc:
        g4_warn.append(
            _make_warning(
                "PCA_RQN_ASSOCIATION",
                g4_key,
                "warning",
                "Leading expression principal components are associated with RQN: "
                + "; ".join(
                    f"{pk} ({pca_assoc[pk]['variance_pct']}% var) r={r}, p={_fmt_p(p)}"
                    for pk, r, p in rqn_assoc
                )
                + ". RNA quality is a major axis of expression variation.",
            )
        )
    batch_assoc = [
        (pk, a.get("inferred_batch_mwu_p"))
        for pk, a in pca_assoc.items()
        if pk in ("PC1", "PC2")
        and a.get("inferred_batch_mwu_p") is not None
        and a["inferred_batch_mwu_p"] < QC_ASSOCIATION_ALPHA
    ]
    if batch_assoc:
        g4_warn.append(
            _make_warning(
                "PCA_BATCH_ASSOCIATION",
                g4_key,
                "warning",
                "Leading expression principal components are associated with inferred "
                "GenomeScan batch: "
                + "; ".join(f"{pk} MWU p={_fmt_p(p)}" for pk, p in batch_assoc)
                + ".",
            )
        )
    bt = primary_summary["batch"]
    if bt["cross_batch_donors_all_samples"]:
        g4_warn.append(
            _make_warning(
                "CROSS_BATCH_DONORS",
                g4_key,
                "warning",
                f"{len(bt['cross_batch_donors_all_samples'])} donors have samples in more than "
                "one inferred GenomeScan batch (all GEO samples): "
                f"{', '.join(bt['cross_batch_donors_all_samples'])}.",
                {"donors": bt["cross_batch_donors_all_samples"]},
            )
        )
    if bt["primary_perfect_within_donor_batch_confounded"]:
        detail = "; ".join(
            f"{r['donor_id']} (Focal: {'/'.join(r['focal_batches'])}; "
            f"PLWM: {'/'.join(r['plwm_batches'])})"
            for r in bt["primary_perfect_within_donor_batch_confounded"]
        )
        g4_warn.append(
            _make_warning(
                "PRIMARY_WITHIN_DONOR_BATCH_CONFOUNDING",
                g4_key,
                "exploratory_flag",
                f"{len(bt['primary_perfect_within_donor_batch_confounded'])} primary-cohort "
                "donors have Focal and PLWM samples in disjoint inferred batches (perfect "
                f"within-donor batch-contrast confounding): {detail}. Donor fixed effects "
                "cannot remove this; only Sens_Within_Batch_Dominant (exclusion) and "
                "Primary_dupcor_sensitivity (batch covariate without donor fixed effects) "
                "address it.",
                {
                    "donors": [
                        r["donor_id"] for r in bt["primary_perfect_within_donor_batch_confounded"]
                    ]
                },
            )
        )
    for cov_key, code, label, unit in (
        ("within_donor_rqn_focal_minus_plwm", "PRIMARY_WITHIN_DONOR_RQN_IMBALANCE", "RQN", ""),
        (
            "within_donor_rna_conc_focal_minus_plwm",
            "PRIMARY_WITHIN_DONOR_RNA_CONC_IMBALANCE",
            "RNA concentration",
            " ng/uL",
        ),
    ):
        imb = primary_summary[cov_key]
        w_p = imb["wilcoxon_signed_rank_p"]
        if (
            imb["n_donors_evaluated"] >= MIN_DONORS_FOR_IMBALANCE_TEST
            and w_p is not None
            and w_p < QC_ASSOCIATION_ALPHA
        ):
            direction = "lower" if (imb["median_diff"] or 0.0) < 0 else "higher"
            n_dir = imb["n_focal_lower"] if direction == "lower" else imb["n_focal_higher"]
            n_opp = imb["n_focal_higher"] if direction == "lower" else imb["n_focal_lower"]
            g4_warn.append(
                _make_warning(
                    code,
                    g4_key,
                    "exploratory_flag" if label == "RQN" else "warning",
                    f"Within-donor mean {label} is {direction} in Focal_Lesion than PLWM in "
                    f"{n_dir}/{imb['n_donors_evaluated']} primary donors ({n_opp} opposite, "
                    f"{imb['n_tied']} tied; mean diff {imb['mean_diff']}{unit}, median diff "
                    f"{imb['median_diff']}{unit}; paired t p={_fmt_p(imb['paired_t_p'])}, "
                    f"Wilcoxon signed-rank p={_fmt_p(w_p)}). Donor fixed effects remove "
                    "between-donor differences only; this within-donor imbalance is aligned "
                    "with the contrast and is not adjusted in the primary model.",
                    {k: v for k, v in imb.items() if k != "per_donor"},
                )
            )

    v1 = qc_df[qc_df["source_ventricle_flag"] == 1]["ependymal_marker_mean_log2cpm"].dropna()
    v0 = qc_df[qc_df["source_ventricle_flag"] == 0]["ependymal_marker_mean_log2cpm"].dropna()
    vent_p = _safe_mannwhitney(v1.to_numpy(), v0.to_numpy()) if len(v1) and len(v0) else None

    gate4 = {
        "gate_id": "G2_4_duplicates_batch_and_ventricle",
        "status": _status_from_warnings(g4_warn),
        "n_pairs_r_ge_099": len(high_corr_pairs),
        "n_cross_donor_pairs_r_ge_099": len(cross_donor_dups),
        "high_corr_pairs_sample": high_corr_pairs[:25],
        "pca_variance_pct": pc_var_pct,
        "pca_associations": pca_assoc,
        "pca_coords_records": pca_df.to_dict(orient="records"),
        "ventricle_ependymal_check": {
            "n_vent1": int(len(v1)),
            "n_vent0": int(len(v0)),
            "vent1_median_log2cpm": round(float(v1.median()), 3) if len(v1) else None,
            "vent0_median_log2cpm": round(float(v0.median()), 3) if len(v0) else None,
            "mannwhitney_p": vent_p,
        },
        "warnings": g4_warn,
    }

    # Structural prerequisites (reconciliation and pairing)
    struct_warn: list[dict[str, Any]] = []
    reconciliation_ok = bool(parsed.reconciliation_summary["exact_1to1_reconciliation"])
    if not reconciliation_ok:
        struct_warn.append(
            _make_warning(
                "RECONCILIATION_NOT_EXACT",
                "structural_prerequisites",
                "blocking",
                "Count files do not reconcile exactly 1:1 with the BIO-014 sample inventory.",
                {
                    k: parsed.reconciliation_summary.get(k)
                    for k in (
                        "missing_from_tar",
                        "extra_in_tar",
                        "unexpected_files",
                        "mismatched_gs_ids",
                    )
                },
            )
        )
    if paired_ok < MIN_PRIMARY_PAIRED_DONORS:
        struct_warn.append(
            _make_warning(
                "INSUFFICIENT_PAIRED_DONORS",
                "structural_prerequisites",
                "blocking",
                f"Only {paired_ok} donors have both Focal_Lesion and PLWM samples after "
                f"objective exclusions (< {MIN_PRIMARY_PAIRED_DONORS} required).",
            )
        )

    warnings_all = struct_warn + g1_warn + g2_warn + g3_warn + g4_warn
    authorization = resolve_phase1_authorization(warnings_all)
    gates_report = {
        "overall_phase1_status": authorization["overall_phase1_status"],
        "de_enrichment_allowed": authorization["de_enrichment_allowed"],
        "primary_eligible_paired_donors": int(paired_ok),
        "authorization": authorization,
        "primary_cohort": primary_summary,
        "warnings": warnings_all,
        "gates": {
            "gate1_library_size_rrna": gate1,
            "gate2_chemistry_biotype": gate2,
            "gate3_sex_concordance": gate3,
            "gate4_duplicates_batch_ventricle": gate4,
        },
    }
    return qc_df, gates_report


def _build_paired_pseudobulk(
    counts_df: pd.DataFrame,
    qc_sub: pd.DataFrame,
    ref_state: str,
    alt_state: str,
    alt_filter_types: set[str] | None = None,
    feature_mask: np.ndarray | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, list[str]]:
    """Aggregate raw integer counts strictly to (donor_id, state) for complete paired donors."""
    sub = qc_sub.copy()
    if alt_filter_types is not None:
        sub = sub[
            (sub["canonical_tissue_state"] == ref_state)
            | (sub["source_lesion_type_9"].isin(alt_filter_types))
        ]
    else:
        sub = sub[sub["canonical_tissue_state"].isin({ref_state, alt_state})]

    dropped_incomplete: list[str] = []
    valid_donors: list[str] = []
    for donor_id, grp in sorted(sub.groupby("source_donor_id")):
        sts = set(grp["canonical_tissue_state"].tolist())
        if ref_state in sts and alt_state in sts:
            valid_donors.append(str(donor_id))
        else:
            dropped_incomplete.append(str(donor_id))

    use_counts = counts_df if feature_mask is None else counts_df.loc[feature_mask]
    pb_cols: dict[str, np.ndarray] = {}
    meta_rows: list[dict[str, Any]] = []
    for d in valid_donors:
        d_df = sub[sub["source_donor_id"] == d]
        for st in (ref_state, alt_state):
            gsms = sorted(d_df[d_df["canonical_tissue_state"] == st]["gsm_accession"].tolist())
            pid = f"{d}__{st}"
            pb_cols[pid] = use_counts[gsms].sum(axis=1).to_numpy(dtype=np.int64)
            st_df = d_df[d_df["canonical_tissue_state"] == st]
            meta_rows.append(
                {
                    "profile_id": pid,
                    "donor_id": d,
                    "tissue_state": st,
                    "n_samples_pooled": int(len(gsms)),
                    "gsm_list": ";".join(gsms),
                    "mean_rqn": float(st_df["source_rqn"].mean())
                    if st_df["source_rqn"].notna().any()
                    else np.nan,
                }
            )
    pb_df = pd.DataFrame(pb_cols, index=use_counts.index)
    pb_df.insert(0, "ensembl_gene_id", pb_df.index.astype(str))
    pb_df = pb_df.reset_index(drop=True)
    meta_df = pd.DataFrame(meta_rows)
    return pb_df, meta_df, dropped_incomplete


def prepare_r_analysis_inputs(
    parsed: ParsedHTSeqData,
    feat_df: pd.DataFrame,
    qc_df: pd.DataFrame,
    locked_programs_path: Path,
    msigdb_dir: Path,
    work_dir: Path,
    *,
    fgsea_min_size: int = 15,
    fgsea_max_size: int = 500,
    program_min_size: int = 5,
    program_max_size: int = 500,
    n_perm_simple: int = 1000,
) -> dict[str, Any]:
    """Export Parquet/CSV inputs, frozen BIO-012 programs, and r_config.json for R."""
    r_in = work_dir / "r_inputs"
    r_in.mkdir(parents=True, exist_ok=True)
    counts_df = parsed.counts_df

    # Align feature table with counts_df order
    feat_aligned = feat_df.set_index("ensembl_gene_id").loc[counts_df.index].reset_index()
    feat_aligned.to_parquet(r_in / "feature_annotation.parquet", index=False)

    # Objective QC base (no universal RQN cutoff per G3, retains IgV per G5)
    base_ok = (
        (~qc_df["flag_libsize_lt_2m"])
        & (~qc_df["flag_rrna_gt_90"])
        & (qc_df["sex_qc_status"] != "discordant")
    )
    qc_base = qc_df[base_ok].copy()

    # Dominant batch per donor rule (MS27 -> 105379-002, others -> 105379-001)
    qc_batch_dom = qc_base[
        qc_base.apply(
            lambda r: (
                r["inferred_genomescan_batch"]
                == ("105379-002" if r["source_donor_id"] == "MS27" else "105379-001")
            ),
            axis=1,
        )
    ].copy()

    non_igv_mask = ~feat_aligned["is_igv"].to_numpy()

    scenario_defs: list[
        tuple[str, pd.DataFrame, str, str, set[str] | None, np.ndarray | None, str]
    ] = [
        ("Primary_Focal_vs_PLWM", qc_base, "PLWM", "Focal_Lesion", None, None, "primary"),
        (
            "Sens_All_GEO_109_NoLibExclusion",
            qc_df[qc_df["total_gene_counts"] > 0],
            "PLWM",
            "Focal_Lesion",
            None,
            None,
            "sensitivity",
        ),
        (
            "Sens_RQN_ge_3_0",
            qc_base[qc_base["source_rqn"].fillna(-1.0) >= 3.0],
            "PLWM",
            "Focal_Lesion",
            None,
            None,
            "sensitivity",
        ),
        (
            "Sens_Within_Batch_Dominant",
            qc_batch_dom,
            "PLWM",
            "Focal_Lesion",
            None,
            None,
            "sensitivity",
        ),
        (
            "Sens_Non_Periventricular",
            qc_base[qc_base["source_ventricle_flag"] == 0],
            "PLWM",
            "Focal_Lesion",
            None,
            None,
            "sensitivity",
        ),
        (
            "Sens_IgV_Excluded",
            qc_base,
            "PLWM",
            "Focal_Lesion",
            None,
            non_igv_mask,
            "sensitivity",
        ),
        ("Stage_AL_vs_PLWM", qc_base, "PLWM", "Focal_Lesion", AL_TYPES, None, "stage"),
        ("Stage_ML_vs_PLWM", qc_base, "PLWM", "Focal_Lesion", ML_TYPES, None, "stage"),
        ("Stage_IL_vs_PLWM", qc_base, "PLWM", "Focal_Lesion", IL_TYPES, None, "stage"),
        ("Stage_RL_vs_PLWM", qc_base, "PLWM", "Focal_Lesion", RL_TYPES, None, "stage"),
        (
            "Morph_Foamy_AL_ML_vs_PLWM",
            qc_base,
            "PLWM",
            "Focal_Lesion",
            FOAMY_TYPES,
            None,
            "morphology",
        ),
        (
            "Morph_Nonfoamy_AL_ML_vs_PLWM",
            qc_base,
            "PLWM",
            "Focal_Lesion",
            NONFOAMY_TYPES,
            None,
            "morphology",
        ),
        ("Bridge_Focal_vs_NAWM", qc_base, "NAWM", "Focal_Lesion", None, None, "bridge"),
    ]

    r_scenarios: list[dict[str, Any]] = []
    skipped_scenarios: list[dict[str, Any]] = []

    for sid, df_sub, ref_st, alt_st, alt_types, fmask, tier in scenario_defs:
        pb_df, meta_df, dropped_d = _build_paired_pseudobulk(
            counts_df, df_sub, ref_st, alt_st, alt_types, fmask
        )
        n_donors = int(meta_df["donor_id"].nunique()) if not meta_df.empty else 0
        if n_donors < 2:
            skipped_scenarios.append(
                {
                    "scenario_id": sid,
                    "tier": tier,
                    "reason": f"insufficient_complete_paired_donors ({n_donors} < 2)",
                    "dropped_incomplete_donors": dropped_d,
                }
            )
            continue
        cpath = r_in / f"{sid}_pseudobulk_counts.parquet"
        mpath = r_in / f"{sid}_pseudobulk_meta.csv"
        pb_df.to_parquet(cpath, index=False)
        meta_df.to_csv(mpath, index=False)
        n_samples_pooled = int(meta_df["n_samples_pooled"].sum())
        r_scenarios.append(
            {
                "scenario_id": sid,
                "tier": tier,
                "ref_state": ref_st,
                "alt_state": alt_st,
                "n_paired_donors": n_donors,
                "n_profiles": int(len(meta_df)),
                "n_samples_pooled": n_samples_pooled,
                "n_genes_input": int(len(pb_df)),
                "dropped_incomplete_donors": dropped_d,
                "counts_parquet": str(cpath.resolve()),
                "meta_csv": str(mpath.resolve()),
            }
        )

    # Sample-level matrix for Primary_Focal_vs_PLWM (EW + dupCor sensitivity)
    prim_entry = next((s for s in r_scenarios if s["scenario_id"] == "Primary_Focal_vs_PLWM"), None)
    sample_counts_path = None
    sample_meta_path = None
    if prim_entry is not None:
        prim_meta = pd.read_csv(prim_entry["meta_csv"])
        prim_donors = set(prim_meta["donor_id"].astype(str).tolist())
        samp_sub = qc_base[
            qc_base["source_donor_id"].isin(prim_donors)
            & qc_base["canonical_tissue_state"].isin({"PLWM", "Focal_Lesion"})
        ].copy()
        samp_gsms = sorted(samp_sub["gsm_accession"].tolist())
        samp_sub = samp_sub.set_index("gsm_accession").loc[samp_gsms].reset_index()
        s_counts = counts_df[samp_gsms].copy()
        s_counts.insert(0, "ensembl_gene_id", s_counts.index.astype(str))
        s_counts = s_counts.reset_index(drop=True)
        sc_p = r_in / "Primary_sample_counts.parquet"
        sm_p = r_in / "Primary_sample_meta.csv"
        s_counts.to_parquet(sc_p, index=False)
        samp_sub[
            [
                "gsm_accession",
                "source_donor_id",
                "source_tissue_block_id",
                "canonical_tissue_state",
                "source_rqn",
                "inferred_genomescan_batch",
                "source_ventricle_flag",
            ]
        ].rename(
            columns={
                "source_donor_id": "donor_id",
                "source_tissue_block_id": "block_id",
                "canonical_tissue_state": "tissue_state",
                "source_rqn": "rqn",
                "inferred_genomescan_batch": "inferred_batch",
                "source_ventricle_flag": "ventricle_flag",
            }
        ).to_csv(sm_p, index=False)
        sample_counts_path = str(sc_p.resolve())
        sample_meta_path = str(sm_p.resolve())

    # Map frozen BIO-012 programs (from BIO-010/BIO-011 locked JSON) onto GSE279972 Ensembl IDs
    raw_programs = json.loads(locked_programs_path.read_text(encoding="utf-8"))
    ens_strip_to_raw = dict(
        zip(
            feat_aligned["ensembl_id_stripped"].astype(str),
            feat_aligned["ensembl_gene_id"].astype(str),
            strict=False,
        )
    )
    sym_to_raw = {}
    for row in feat_aligned.to_dict(orient="records"):
        s = str(row["symbol"]).strip().upper()
        if s and s not in sym_to_raw:
            sym_to_raw[s] = str(row["ensembl_gene_id"])

    mapped_programs: dict[str, dict[str, Any]] = {}
    for pid, pinfo in raw_programs.items():
        mapped_ids: list[str] = []
        seen_ids: set[str] = set()
        for g in pinfo.get("genes", []):
            g_ens = _strip_ensembl_version(str(g.get("ensembl_gene_id", "")).strip())
            g_sym = str(g.get("symbol", "")).strip().upper()
            target_id = ens_strip_to_raw.get(g_ens) or sym_to_raw.get(g_sym)
            if target_id and target_id not in seen_ids:
                seen_ids.add(target_id)
                mapped_ids.append(target_id)
        mapped_programs[pid] = {
            "program_id": pid,
            "program_label": pinfo.get("program_label", pid),
            "bio010_direction": pinfo.get("bio010_direction", ""),
            "n_locked_genes": len(pinfo.get("genes", [])),
            "n_mapped_genes": len(mapped_ids),
            "ensembl_gene_ids": mapped_ids,
        }
    prog_out_path = r_in / "locked_programs_bio012_mapped.json"
    json_safe_write(prog_out_path, mapped_programs)

    # Locate pinned MSigDB Entrez GMTs
    gmt_map: dict[str, str] = {}
    for cid, prefix in (
        ("Hallmark", "h.all"),
        ("Reactome", "c2.cp.reactome"),
        ("GO_BP", "c5.go.bp"),
    ):
        matches = sorted(msigdb_dir.glob(f"{prefix}*.entrez.gmt"))
        if matches:
            gmt_map[cid] = str(matches[0].resolve())

    r_config = {
        "feature_annotation_parquet": str((r_in / "feature_annotation.parquet").resolve()),
        "scenarios": r_scenarios,
        "skipped_scenarios": skipped_scenarios,
        "primary_sample_counts_parquet": sample_counts_path,
        "primary_sample_meta_csv": sample_meta_path,
        "entrez_gmt_paths": gmt_map,
        "locked_programs_json": str(prog_out_path.resolve()),
        "fgsea_min_size": fgsea_min_size,
        "fgsea_max_size": fgsea_max_size,
        "program_min_size": program_min_size,
        "program_max_size": program_max_size,
        "n_perm_simple": n_perm_simple,
        "eps": 1e-50,
        "seed": 20260401,
    }
    cfg_path = r_in / "r_config.json"
    json_safe_write(cfg_path, r_config)
    return r_config


def invoke_r_bio015_script(
    project_root: Path,
    work_dir: Path,
    config_json_path: Path,
) -> subprocess.CompletedProcess[str]:
    """Run isolated R/Bioconductor DE + fgsea + BIO-012 program evaluation script."""
    rscript = locate_rscript_executable()
    script_path = project_root / "analysis" / "scripts" / "run_bio015_gse279972.R"
    if not script_path.is_file():
        raise FileNotFoundError(f"Missing R script: {script_path}")
    cmd = [
        str(rscript),
        str(script_path),
        "--work-dir",
        str(work_dir.resolve()),
        "--config-json",
        str(config_json_path.resolve()),
    ]
    env = os.environ.copy()
    env["BIODISCOVERY_ANALYSIS_DIR"] = str((project_root / "analysis").resolve())
    proc = subprocess.run(
        cmd, cwd=project_root, capture_output=True, text=True, check=False, env=env
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"R BIO-015 execution failed (exit {proc.returncode}):\n"
            f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )
    return proc


def generate_bio015_figures(
    qc_df: pd.DataFrame,
    gates_report: dict[str, Any],
    work_dir: Path,
) -> list[dict[str, str]]:
    """Generate reproducible QC, PCA/batch, DE volcano, and BIO-012 program comparison plots."""
    fig_dir = work_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    outputs: list[dict[str, str]] = []

    # Figure 1: Library size vs RQN + Biotype read fractions
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.8), constrained_layout=True)
    lib_m = qc_df["total_gene_counts"] / 1e6
    colors = np.where(
        qc_df["flag_libsize_lt_2m"],
        "#d7191c",
        np.where(qc_df["flag_rqn_lt_3"], "#fdae61", "#2c7bb6"),
    )
    axes[0].scatter(
        qc_df["source_rqn"].fillna(0.0),
        np.maximum(lib_m, 1e-3),
        c=colors,
        alpha=0.85,
        edgecolors="black",
        linewidths=0.4,
    )
    axes[0].axhline(2.0, color="#d7191c", linestyle="--", linewidth=1.1, label="< 2M HTSeq floor")
    axes[0].axvline(3.0, color="#e66101", linestyle=":", linewidth=1.1, label="RQN 3.0 marker")
    axes[0].set_yscale("log")
    axes[0].set_xlabel("RQN (red=<2M assigned, orange=RQN<3 retained, blue=other)")
    axes[0].set_ylabel("Assigned Gene Counts (Millions)")
    axes[0].set_title("GSE279972 Phase 1 QC: Library Size vs. RQN")
    axes[0].legend(frameon=False, fontsize=8)

    bcols = [
        "protein_coding_pct",
        "ncrna_pct",
        "pseudo_pct",
        "mt_pct",
        "rrna_pct",
        "igv_pct",
        "igc_pct",
    ]
    meds = [float(qc_df[c].median()) for c in bcols]
    labels = ["Protein\nCoding", "ncRNA", "Pseudo", "MT-", "rRNA", "IgV", "IgC"]
    axes[1].bar(labels, meds, color="#4575b4", edgecolor="black", linewidth=0.5)
    axes[1].set_ylabel("Median % of Assigned Gene Counts")
    axes[1].set_title("Median Biotype Read Fractions Across Samples")
    axes[1].grid(axis="y", alpha=0.3)

    p1 = fig_dir / "fig01_phase1_qc_libsize_rqn_biotypes.png"
    fig.savefig(p1, dpi=160)
    plt.close(fig)
    outputs.append({"filename": p1.name, "sha256": compute_sha256(p1)})

    # Figure 2: Sex concordance + PCA colored by inferred batch
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.8), constrained_layout=True)
    if qc_df["xist_log2cpm"].notna().any() and qc_df["y6_mean_log2cpm"].notna().any():
        sc = np.where(qc_df["source_sex"].isin(["m", "male"]), "#2b83ba", "#d7191c")
        axes[0].scatter(
            qc_df["y6_mean_log2cpm"],
            qc_df["xist_log2cpm"],
            c=sc,
            alpha=0.85,
            edgecolors="black",
            linewidths=0.4,
        )
        axes[0].set_xlabel("Mean non-PAR Y6 log2(CPM+0.5)")
        axes[0].set_ylabel("XIST log2(CPM+0.5)")
        axes[0].set_title("Sex Marker Audit (blue=reported M, red=reported F)")
    else:
        axes[0].text(0.5, 0.5, "Sex markers absent", ha="center", va="center")
        axes[0].set_title("Sex Marker Audit (N/A)")

    g4 = gates_report["gates"]["gate4_duplicates_batch_ventricle"]
    pca_recs = g4.get("pca_coords_records", [])
    if pca_recs and "PC1" in pca_recs[0] and "PC2" in pca_recs[0]:
        pdf = pd.DataFrame(pca_recs)
        for batch_val, marker, col in (
            ("105379-001", "o", "#1b9e77"),
            ("105379-002", "^", "#d95f02"),
        ):
            sub = pdf[pdf["inferred_genomescan_batch"] == batch_val]
            if not sub.empty:
                axes[1].scatter(
                    sub["PC1"],
                    sub["PC2"],
                    c=col,
                    marker=marker,
                    alpha=0.85,
                    edgecolors="black",
                    linewidths=0.4,
                    label=f"Batch {batch_val} (n={len(sub)})",
                )
        vpct = g4.get("pca_variance_pct", [0.0, 0.0])
        axes[1].set_xlabel(f"PC1 ({vpct[0]:.1f}% var)")
        axes[1].set_ylabel(f"PC2 ({vpct[1] if len(vpct) > 1 else 0.0:.1f}% var)")
        axes[1].set_title("Sample PCA by Inferred GenomeScan Batch")
        axes[1].legend(frameon=False, fontsize=8)
    else:
        axes[1].text(0.5, 0.5, "PCA unavailable", ha="center", va="center")

    p2 = fig_dir / "fig02_phase1_sex_and_pca_batch_audit.png"
    fig.savefig(p2, dpi=160)
    plt.close(fig)
    outputs.append({"filename": p2.name, "sha256": compute_sha256(p2)})

    # Figure 3: Primary DE Volcano & Scenario Concordance (if R DE ran)
    prim_de_path = work_dir / "de_results" / "Primary_Focal_vs_PLWM_de.csv"
    if prim_de_path.is_file():
        de_df = pd.read_csv(prim_de_path)
        fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.8), constrained_layout=True)
        negp = -np.log10(np.maximum(de_df["p_value"].to_numpy(), 1e-300))
        sig = de_df["adj_p_value"] < 0.05
        vc = np.where(
            sig & (de_df["log2_fc"] > 0),
            "#d7191c",
            np.where(sig & (de_df["log2_fc"] < 0), "#2c7bb6", "#bdbdbd"),
        )
        axes[0].scatter(de_df["log2_fc"], negp, c=vc, s=6, alpha=0.6)
        axes[0].set_title(f"Primary Focal vs PLWM Volcano (BH FDR<0.05: {int(sig.sum())})")
        axes[0].set_xlabel("log2FC (Focal Lesion - PLWM)")
        axes[0].set_ylabel("-log10(nominal p)")

        # Compare Primary log2FC vs key sensitivities
        comp_labels: list[str] = []
        comp_rhos: list[float] = []
        for sid in (
            "Primary_Focal_vs_PLWM_edger_qlf",
            "Primary_equal_sample_weighted",
            "Primary_dupcor_sensitivity",
            "Sens_All_GEO_109_NoLibExclusion",
            "Sens_RQN_ge_3_0",
            "Sens_Within_Batch_Dominant",
            "Sens_Non_Periventricular",
            "Sens_IgV_Excluded",
            "Bridge_Focal_vs_NAWM",
        ):
            sp = work_dir / "de_results" / f"{sid}_de.csv"
            if sp.is_file():
                sdf = pd.read_csv(sp)[["ensembl_gene_id", "log2_fc"]]
                mg = de_df[["ensembl_gene_id", "log2_fc"]].merge(
                    sdf, on="ensembl_gene_id", suffixes=("_p", "_s")
                )
                if len(mg) >= 10:
                    rho = float(stats.spearmanr(mg["log2_fc_p"], mg["log2_fc_s"]).statistic)
                    comp_labels.append(sid.replace("Primary_", "P:").replace("Sens_", "S:"))
                    comp_rhos.append(rho)
        if comp_labels:
            axes[1].barh(comp_labels, comp_rhos, color="#31a354", alpha=0.85)
            axes[1].set_xlim(min(0.0, min(comp_rhos) - 0.05), 1.03)
            axes[1].set_xlabel("Spearman rho of log2FC vs Primary")
            axes[1].set_title("Effect-Size Concordance Across Sensitivities")
            axes[1].tick_params(axis="y", labelsize=8)
        else:
            axes[1].text(0.5, 0.5, "No sensitivity tables available", ha="center", va="center")

        p3 = fig_dir / "fig03_primary_de_volcano_and_sensitivities.png"
        fig.savefig(p3, dpi=160)
        plt.close(fig)
        outputs.append({"filename": p3.name, "sha256": compute_sha256(p3)})

    # Figure 4: Frozen BIO-012 9-Program NES Heatmap across contrasts
    prog_fgsea_path = work_dir / "programs" / "bio012_programs_fgsea.csv"
    if prog_fgsea_path.is_file():
        pdf = pd.read_csv(prog_fgsea_path)
        if not pdf.empty:
            piv = pdf.pivot_table(
                index="program_id", columns="scenario_id", values="NES", aggfunc="first"
            )
            order_cols = [
                c
                for c in (
                    "Primary_Focal_vs_PLWM",
                    "Sens_RQN_ge_3_0",
                    "Sens_Within_Batch_Dominant",
                    "Sens_IgV_Excluded",
                    "Stage_AL_vs_PLWM",
                    "Stage_ML_vs_PLWM",
                    "Stage_IL_vs_PLWM",
                    "Stage_RL_vs_PLWM",
                    "Morph_Foamy_AL_ML_vs_PLWM",
                    "Morph_Nonfoamy_AL_ML_vs_PLWM",
                    "Bridge_Focal_vs_NAWM",
                )
                if c in piv.columns
            ]
            if order_cols:
                piv = piv[order_cols]
            fig, ax = plt.subplots(
                figsize=(max(9.0, 0.9 * len(piv.columns) + 4.0), 5.6), constrained_layout=True
            )
            vmax = max(2.5, float(np.nanmax(np.abs(piv.to_numpy()))))
            im = ax.imshow(piv.to_numpy(), cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
            ax.set_xticks(range(len(piv.columns)))
            ax.set_xticklabels(
                [c.replace("_vs_PLWM", "").replace("_vs_NAWM", " (NAWM)") for c in piv.columns],
                rotation=35,
                ha="right",
                fontsize=8,
            )
            ax.set_yticks(range(len(piv.index)))
            ax.set_yticklabels(piv.index, fontsize=8.5)
            for i in range(piv.shape[0]):
                for j in range(piv.shape[1]):
                    val = piv.iloc[i, j]
                    if pd.notna(val):
                        ax.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=7.2)
            fig.colorbar(im, ax=ax, shrink=0.85, label="fgsea NES (red=Up, blue=Down)")
            ax.set_title("Frozen BIO-012 Programs (P01-P09) in GSE279972 (Exploratory)")
            p4 = fig_dir / "fig04_bio012_programs_external_comparison.png"
            fig.savefig(p4, dpi=160)
            plt.close(fig)
            outputs.append({"filename": p4.name, "sha256": compute_sha256(p4)})

    return outputs


_OBS_UNIT_LABELS: dict[str, str] = {
    "donor_state_pseudobulk_profile": "donor-state profiles",
    "donor_state_mean_of_sample_log2cpm": "donor-state mean profiles",
    "sample": "source samples",
}
BIO015_REPRO_COMMAND = (
    "uv run python scripts/run_bio015_gse279972_slice.py --mode full --skip-acquire"
)


def _md_cell(value: Any) -> str:
    return str(value).replace("|", "\\|").replace("\n", " ")


def _display_path(path: Path, project_root: Path) -> str:
    """Project-relative POSIX path, or the bare filename when outside the project."""
    try:
        return path.resolve().relative_to(project_root.resolve()).as_posix()
    except ValueError:
        return path.name


def _sanitize_local_paths(obj: Any, project_root: Path) -> Any:
    """Recursively rewrite absolute project paths in strings to project-relative POSIX paths."""
    root = str(project_root.resolve())
    variants = sorted({root, root.replace("\\", "/")}, key=len, reverse=True)
    patterns = [re.compile(re.escape(v) + r"[\\/]?", re.IGNORECASE) for v in variants]

    def _fix(text: str) -> str:
        for pat in patterns:
            m = pat.match(text)
            if m:
                return text[m.end() :].replace("\\", "/") or "."
        for pat in patterns:
            text = pat.sub("<project_root>/", text)
        return text

    def _walk(o: Any) -> Any:
        if isinstance(o, dict):
            return {k: _walk(v) for k, v in o.items()}
        if isinstance(o, list):
            return [_walk(v) for v in o]
        if isinstance(o, str):
            return _fix(o)
        return o

    return _walk(obj)


def _collect_output_artifacts(
    work_dir: Path, project_root: Path, exclude: list[Path]
) -> list[dict[str, Any]]:
    excluded = {p.resolve() for p in exclude}
    records: list[dict[str, Any]] = []
    for p in sorted(work_dir.rglob("*")):
        if not p.is_file() or p.resolve() in excluded:
            continue
        try:
            rel = p.resolve().relative_to(project_root.resolve()).as_posix()
        except ValueError:
            rel = p.resolve().relative_to(work_dir.resolve()).as_posix()
        records.append({"path": rel, "bytes": p.stat().st_size, "sha256": compute_sha256(p)})
    return records


def _read_csv_if_exists(path: Path) -> pd.DataFrame | None:
    return pd.read_csv(path) if path.is_file() else None


def _as_list(value: Any) -> list[Any]:
    if value is None:
        return []
    if isinstance(value, list):
        return value
    return [value]


def _de_table_stats(df: pd.DataFrame) -> dict[str, Any]:
    sig = df[df["adj_p_value"] < 0.05]
    abs_sig = sig["log2_fc"].abs()
    n_sig = int(len(sig))
    has_type = "gene_type" in df.columns
    return {
        "n_tested": int(len(df)),
        "n_fdr_lt_005": n_sig,
        "n_nominal_p_lt_005": int((df["p_value"] < 0.05).sum()),
        "min_adj_p": float(df["adj_p_value"].min()) if len(df) else None,
        "median_abs_lfc_all": float(df["log2_fc"].abs().median()) if len(df) else None,
        "median_abs_lfc_sig": float(abs_sig.median()) if n_sig else None,
        "n_sig_abs_lfc_lt_025": int((abs_sig < 0.25).sum()),
        "n_sig_abs_lfc_lt_050": int((abs_sig < 0.5).sum()),
        "n_sig_abs_lfc_lt_100": int((abs_sig < 1.0).sum()),
        "n_sig_abs_lfc_ge_100": int((abs_sig >= 1.0).sum()),
        "n_tested_unmapped_ensembl": (
            int((df["gene_type"] == "unmapped_ensembl").sum()) if has_type else None
        ),
        "n_sig_unmapped_ensembl": (
            int((sig["gene_type"] == "unmapped_ensembl").sum()) if has_type else None
        ),
    }


def _summarize_model_input_features(feat_df: pd.DataFrame, work_dir: Path) -> dict[str, Any] | None:
    """Count rRNA-flagged and unmapped features that entered the primary DE model."""
    prim = _read_csv_if_exists(work_dir / "de_results" / "Primary_Focal_vs_PLWM_de.csv")
    if prim is None:
        return None
    rrna_ids = set(feat_df.loc[feat_df["is_rrna"], "ensembl_gene_id"].astype(str))
    tested = prim["ensembl_gene_id"].astype(str)
    sig_mask = prim["adj_p_value"] < 0.05
    unm = prim["gene_type"] == "unmapped_ensembl"
    return {
        "n_features_parsed": int(len(feat_df)),
        "n_rrna_flagged_total": int(len(rrna_ids)),
        "n_rrna_flagged_tested_primary": int(tested.isin(rrna_ids).sum()),
        "n_rrna_flagged_fdr_lt_005_primary": int((tested.isin(rrna_ids) & sig_mask).sum()),
        "n_unmapped_ensembl_total": int((feat_df["gene_type"] == "unmapped_ensembl").sum()),
        "n_unmapped_ensembl_tested_primary": int(unm.sum()),
        "n_unmapped_ensembl_fdr_lt_005_primary": int((unm & sig_mask).sum()),
        "n_tested_primary": int(len(prim)),
    }


def _model_input_feature_warnings(fs: dict[str, Any]) -> list[dict[str, Any]]:
    return [
        _make_warning(
            "RRNA_FEATURES_NOT_PREFILTERED",
            "model_inputs",
            "warning",
            f"{fs['n_rrna_flagged_total']} rRNA-flagged features were not removed before "
            f"filterByExpr/TMM ({fs['n_rrna_flagged_tested_primary']} tested in the primary "
            f"model, {fs['n_rrna_flagged_fdr_lt_005_primary']} at BH FDR < 0.05). This "
            "diverges from BIO-009 Strategy C non-rRNA filtering; alignment is deferred to "
            "BIO-016.",
            fs,
        ),
        _make_warning(
            "UNMAPPED_ENSEMBL_FEATURES_TESTED",
            "model_inputs",
            "info",
            f"{fs['n_unmapped_ensembl_tested_primary']} of {fs['n_tested_primary']} primary-"
            "model genes lack a GRCh38.p13 NCBI mapping "
            f"({fs['n_unmapped_ensembl_fdr_lt_005_primary']} at BH FDR < 0.05); they enter DE "
            "counts but not the Entrez-based BIO-010 fgsea universe.",
        ),
    ]


def _r_model_warnings(r_diag: dict[str, Any] | None) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    for sid, d in ((r_diag or {}).get("de_scenarios") or {}).items():
        msgs = [str(m) for m in _as_list(d.get("warnings")) if str(m).strip()]
        if msgs:
            out.append(
                _make_warning(
                    "R_MODEL_WARNING",
                    "modeling",
                    "warning",
                    f"{sid}: " + "; ".join(msgs),
                )
            )
    return out


def _stage_donor_technical_caveats(
    meta_df: pd.DataFrame, qc_df: pd.DataFrame, ref_state: str, alt_state: str
) -> list[dict[str, Any]]:
    qc_idx = qc_df.set_index("gsm_accession")
    recs: list[dict[str, Any]] = []
    for donor_id, grp in meta_df.groupby("donor_id"):

        def _gsms(state: str, g: pd.DataFrame = grp) -> list[str]:
            vals = g.loc[g["tissue_state"] == state, "gsm_list"].astype(str).tolist()
            return [x for v in vals for x in v.split(";") if x]

        ga, gr = _gsms(alt_state), _gsms(ref_state)
        sub_a, sub_r = qc_idx.loc[ga], qc_idx.loc[gr]
        ba = set(sub_a["inferred_genomescan_batch"].astype(str))
        br = set(sub_r["inferred_genomescan_batch"].astype(str))
        both = pd.concat([sub_a, sub_r])
        recs.append(
            {
                "donor_id": str(donor_id),
                "cross_batch_pair": bool(ba and br and ba.isdisjoint(br)),
                "min_rqn": float(both["source_rqn"].min()),
                "max_mt_pct": float(both["mt_pct"].max()),
            }
        )
    return recs


def _program_disagreement_counts(donor_df: pd.DataFrame | None, sid: str) -> list[tuple[str, int]]:
    if donor_df is None or "donors_disagree_bio010_dir" not in donor_df.columns:
        return []
    sub = donor_df[donor_df["scenario_id"] == sid]
    counter: dict[str, int] = {}
    for val in sub["donors_disagree_bio010_dir"].fillna("").astype(str):
        for d in (x for x in val.split(";") if x):
            counter[d] = counter.get(d, 0) + 1
    return sorted(counter.items(), key=lambda kv: (-kv[1], kv[0]))


def _build_bio015_report_lines(
    *,
    run_id: str,
    generated_at: str,
    project_root: Path,
    work_dir: Path,
    manifest_rel: str,
    spec_rel: str | None,
    parsed: ParsedHTSeqData,
    feat_summary: dict[str, Any],
    gates_report: dict[str, Any],
    r_diag: dict[str, Any] | None,
    de_ran: bool,
    enr_ran: bool,
    prog_ran: bool,
    warnings_all: list[dict[str, Any]],
    warning_counts: dict[str, int],
    feature_input_summary: dict[str, Any] | None,
    qc_df: pd.DataFrame,
    n_artifacts: int,
) -> list[str]:
    auth = gates_report["authorization"]
    pc = gates_report["primary_cohort"]
    g1 = gates_report["gates"]["gate1_library_size_rrna"]
    g2 = gates_report["gates"]["gate2_chemistry_biotype"]
    g3 = gates_report["gates"]["gate3_sex_concordance"]
    g4 = gates_report["gates"]["gate4_duplicates_batch_ventricle"]
    rs = parsed.reconciliation_summary
    de_scen = (r_diag or {}).get("de_scenarios") or {}
    rqn_imb = pc["within_donor_rqn_focal_minus_plwm"]
    conc_imb = pc["within_donor_rna_conc_focal_minus_plwm"]
    hm = pc["high_mt"]
    bt = pc["batch"]

    lines: list[str] = [
        "# BIO-015 — GSE279972 Executable Horizontal Slice Report",
        "",
        "> Generated programmatically together with `run_manifest.json` in one execution "
        "(same Run ID). Do not edit by hand; regenerate with the command in §11.",
        "",
        f"- **Run ID:** `{run_id}`",
        f"- **Generated (UTC):** `{generated_at}`",
        "- **Revision:** `BIO-015.1` (gate authorization, warning visibility, and reporting "
        "corrections; no new scientific analyses)",
        "- **Dataset:** `GSE279972` (Netherlands Brain Bank, Project `1327`; "
        "`UKMSTB`-independent provenance)",
        f"- **Overall Phase 1 Status:** **`{gates_report['overall_phase1_status']}`**",
        f"- **Authorization Decision:** **`{auth['decision']}`** — {auth['rule_applied']}",
        f"- **DE / Enrichment Executed:** **`{de_ran}`** (`BIO-010 fgsea`: `{enr_ran}`, "
        f"`BIO-012 programs`: `{prog_ran}`)",
        f"- **Warnings:** `{len(warnings_all)}` total (blocking `{warning_counts['blocking']}`, "
        f"exploratory_flag `{warning_counts['exploratory_flag']}`, warning "
        f"`{warning_counts['warning']}`, info `{warning_counts['info']}`); every warning is "
        'listed in §3.3 and in `run_manifest.json["warnings"]`.',
        "- **BIO-014 YAML Policy:** Strictly **inactive** (`activated: false`, "
        "`consumable_by_pipeline: false`)",
        "- **Epistemic Boundary:** Exploratory external-assessment horizontal slice. Do **not** "
        "interpret these outputs as confirmed causality, confirmatory results, or validated "
        "external replication.",
        "",
        "## 1. Working Governance Decisions (`G1`–`G6`)",
        "",
        "| Gate | BIO-015 Working Decision |",
        "| :--- | :--- |",
    ]
    for wd in OWNER_WORKING_DECISIONS:
        lines.append(f"| `{wd['gate']}` | {wd['working_decision']} |")

    lines.extend(
        [
            "",
            "## 2. Archive Verification, Parsing & Reconciliation",
            "",
            f"- **HTSeq `.count.txt.gz` files parsed:** `{rs['n_tar_count_files']}` "
            f"(inventory samples: `{rs['n_inventory_samples']}`)",
            f"- **Exact 1:1 reconciliation:** `{rs['exact_1to1_reconciliation']}` "
            f"(missing: `{len(rs['missing_from_tar'])}`, extra: `{len(rs['extra_in_tar'])}`, "
            f"unexpected files: `{len(rs['unexpected_files'])}`)",
            f"- **Gene features parsed:** `{rs['n_genes']}` (HTSeq summary rows present: "
            f"`{rs['n_footer_categories']}`)",
            f"- **GRCh38.p13 mapping:** `{feat_summary['n_mapped_entrez_1to1']}` unique 1:1 "
            f"Entrez GeneIDs, `{feat_summary['n_ens_ambiguous_multi_ncbi']}` ambiguous "
            f"multi-NCBI, `{feat_summary['n_unmapped_ensembl']}` unmapped Ensembl IDs.",
            f"- **Feature flags:** `rRNA={feat_summary['n_rrna']}`, "
            f"`MT-={feat_summary['n_mt']}`, `IgV={feat_summary['n_igv']}`, "
            f"`IgC={feat_summary['n_igc']}`, `protein_coding={feat_summary['n_protein_coding']}`, "
            f"`ncRNA={feat_summary['n_ncrna']}`, `pseudo={feat_summary['n_pseudo']}`.",
            "",
            "## 3. Phase 1 Verification Gates & Authorization (`G2`)",
            "",
            "### 3.1 Authorization Rules",
            "",
            "| Status | DE / Enrichment | Decision | Rule |",
            "| :--- | :--- | :--- | :--- |",
        ]
    )
    for status in PHASE1_STATUS_ORDER:
        rule = PHASE1_AUTHORIZATION_RULES[status]
        lines.append(
            f"| `{status}` | `{'allowed' if rule['de_enrichment_allowed'] else 'not allowed'}` | "
            f"`{rule['decision']}` | {_md_cell(rule['rule'])} |"
        )
    struct_ok = (
        bool(rs["exact_1to1_reconciliation"])
        and gates_report["primary_eligible_paired_donors"] >= MIN_PRIMARY_PAIRED_DONORS
    )
    struct_status = "PASS" if struct_ok else "BLOCKED"
    lines.extend(
        [
            "",
            f"- **Override policy:** {PHASE1_OVERRIDE_POLICY}",
            "- The overall status is the most severe warning severity across all gates "
            "(`blocking` → `BLOCKED`, `exploratory_flag` → `EXPLORATORY_FLAG`, `warning` → "
            "`PASS_WITH_WARNINGS`). Post-gate pipeline warnings (§3.3, gates `model_inputs` / "
            "`modeling`) are disclosed but do not alter the Phase 1 decision.",
            "- A technical gate `PASS` establishes only the specific integrity check it names; "
            "it does not establish statistical model validity or biological replication.",
            "",
            "### 3.2 Gate Statuses",
            "",
            "| Gate | Status | Key Evidence |",
            "| :--- | :--- | :--- |",
            f"| Structural prerequisites | `{struct_status}` | "
            f"Exact 1:1 reconciliation `{rs['exact_1to1_reconciliation']}`; complete Focal+PLWM "
            f"donors `{gates_report['primary_eligible_paired_donors']}` (minimum "
            f"`{MIN_PRIMARY_PAIRED_DONORS}`). |",
            f"| Gate 1 — Library size & rRNA | `{g1['status']}` | Assigned counts "
            f"`{g1['assigned_counts_min']:,}`–`{g1['assigned_counts_max']:,}` (median "
            f"`{g1['assigned_counts_median']:,}`); `< 2M`: `{g1['n_libsize_lt_2m']}` (Table 1 "
            f"`105 = 109 − 2 IL − 2 RL` reproduced: "
            f"`{g1['exact_match_to_table1_105_minus2IL_minus2RL']}`); borderline `2M`–`3M`: "
            f"`{g1['n_borderline_2m_3m']}`; rRNA median `{g1['rrna_pct_median']}%` (max "
            f"`{g1['rrna_pct_max']}%`). |",
            f"| Gate 2 — Chemistry, biotypes & MT burden | `{g2['status']}` | Median read "
            f"shares: protein-coding "
            f"`{g2['biotype_read_fractions']['protein_coding_pct']['median_pct']}%`, ncRNA "
            f"`{g2['biotype_read_fractions']['ncrna_pct']['median_pct']}%`, MT- "
            f"`{g2['biotype_read_fractions']['mt_pct']['median_pct']}%` (max "
            f"`{g2['biotype_read_fractions']['mt_pct']['max_pct']}%`), IgV "
            f"`{g2['biotype_read_fractions']['igv_pct']['median_pct']}%`; MT- `> 25%`: "
            f"`{hm['n_full_cohort']}/{hm['n_full_cohort_total']}` full cohort, "
            f"`{hm['n_primary_cohort']}/{hm['n_primary_cohort_total']}` primary cohort. |",
            f"| Gate 3 — Sex concordance (identity) | `{g3['status']}` | "
            f"`{_md_cell(g3['status_counts'])}` |",
            f"| Gate 4 — Duplicates, batch & confounding | `{g4['status']}` | Pairs `r >= "
            f"{NEAR_DUPLICATE_PEARSON_R}`: `{g4['n_pairs_r_ge_099']}` (cross-donor: "
            f"`{g4['n_cross_donor_pairs_r_ge_099']}`); PCA variance (PC1–PC3): "
            f"`{g4['pca_variance_pct']}`; ependymal composite Ventricle==1 vs 0: "
            f"`{g4['ventricle_ependymal_check']['vent1_median_log2cpm']}` vs "
            f"`{g4['ventricle_ependymal_check']['vent0_median_log2cpm']}` (MWU p="
            f"`{_fmt_p(g4['ventricle_ependymal_check']['mannwhitney_p'])}`). |",
            "",
            "### 3.3 All Warnings (most severe first)",
            "",
        ]
    )
    if warnings_all:
        lines.extend(
            ["| # | Severity | Gate | Code | Message |", "| ---: | :--- | :--- | :--- | :--- |"]
        )
        for i, w in enumerate(warnings_all, start=1):
            lines.append(
                f"| {i} | `{w['severity']}` | `{w['gate']}` | `{w['code']}` | "
                f"{_md_cell(w['message'])} |"
            )
    else:
        lines.append("- No warnings were raised.")

    if g1["samples_libsize_lt_2m"]:
        lines.extend(
            [
                "",
                "### 3.4 Libraries Below 2M Assigned Counts (Excluded From Modeling)",
                "",
                "| GSM | Unifying Code | Donor | Class | Assigned Counts | Non-rRNA Counts | "
                "RQN | RNA Conc (ng/µL) |",
                "| :--- | :--- | :--- | :--- | ---: | ---: | ---: | ---: |",
            ]
        )
        for s in g1["samples_libsize_lt_2m"]:
            lines.append(
                f"| `{s['gsm_accession']}` | `{s['source_unifying_code']}` | "
                f"`{s['source_donor_id']}` | `{s['source_lesion_type_9']}` | "
                f"`{s['total_gene_counts']:,}` | `{s['active_non_rrna_counts']:,}` | "
                f"`{s['source_rqn']}` | `{s['source_rna_conc_ng_ul']}` |"
            )

    lines.extend(
        [
            "",
            "### 3.5 Principal-Component Associations (samples with >= 2M assigned counts)",
            "",
            "| PC | Variance % | RQN r (p) | RNA conc r (p) | Age r (p) | Batch MWU p | "
            "Sex MWU p | Focal vs PLWM MWU p |",
            "| :--- | ---: | :--- | :--- | :--- | :--- | :--- | :--- |",
        ]
    )
    for pk, a in g4["pca_associations"].items():

        def _rp(key: str, a_: dict[str, Any] = a) -> str:
            v = a_.get(key) or {}
            return f"`{v.get('r')}` ({_fmt_p(v.get('p'))})"

        lines.append(
            f"| `{pk}` | `{a['variance_pct']}` | {_rp('source_rqn')} | "
            f"{_rp('source_rna_conc_ng_ul')} | {_rp('source_age_years')} | "
            f"`{_fmt_p(a.get('inferred_batch_mwu_p'))}` | `{_fmt_p(a.get('sex_mwu_p'))}` | "
            f"`{_fmt_p(a.get('focal_vs_plwm_mwu_p'))}` |"
        )

    lines.extend(
        [
            "",
            "## 4. Primary Cohort Accounting & Contrast Confounding",
            "",
            "Counting units used throughout: **donors** are the independent experimental units; "
            "**donor-state profiles** are the model observations (one summed pseudobulk profile "
            "per donor and tissue state); **source samples** are the GEO libraries summed into "
            "those profiles. These counts are never interchangeable.",
            "",
            f"- **Primary paired cohort:** `{pc['n_donors']}` donors → "
            f"`{pc['n_donor_state_profiles']}` donor-state profiles, pooling "
            f"`{pc['n_source_samples']}` source samples (`{pc['n_focal_samples']}` Focal_Lesion, "
            f"`{pc['n_plwm_samples']}` PLWM).",
            f"- **Within-donor RQN imbalance:** Focal mean RQN lower than PLWM in "
            f"`{rqn_imb['n_focal_lower']}/{rqn_imb['n_donors_evaluated']}` donors (higher in "
            f"`{rqn_imb['n_focal_higher']}`, tied in `{rqn_imb['n_tied']}`); mean difference "
            f"`{rqn_imb['mean_diff']}`, median `{rqn_imb['median_diff']}`; paired t "
            f"p=`{_fmt_p(rqn_imb['paired_t_p'])}`, Wilcoxon signed-rank "
            f"p=`{_fmt_p(rqn_imb['wilcoxon_signed_rank_p'])}`. Donor fixed effects absorb "
            "between-donor RNA-quality differences only; this within-donor imbalance is aligned "
            "with the contrast and is **not adjusted** in the primary model.",
            f"- **Within-donor RNA-concentration imbalance:** Focal lower in "
            f"`{conc_imb['n_focal_lower']}/{conc_imb['n_donors_evaluated']}` donors; mean "
            f"difference `{conc_imb['mean_diff']}` ng/µL, median `{conc_imb['median_diff']}` "
            f"ng/µL; Wilcoxon p=`{_fmt_p(conc_imb['wilcoxon_signed_rank_p'])}`.",
            f"- **High mitochondrial burden (MT- `> {HIGH_MT_PCT:.0f}%`):** "
            f"`{hm['n_full_cohort']}/{hm['n_full_cohort_total']}` GEO samples (full cohort; max "
            f"`{hm['max_mt_pct']}%`, `{hm['max_mt_gsm']}`) and "
            f"`{hm['n_primary_cohort']}/{hm['n_primary_cohort_total']}` primary-cohort source "
            "samples: "
            + (
                ", ".join(
                    f"`{r['gsm_accession']}` ({r['source_donor_id']}, "
                    f"{r['canonical_tissue_state']}, {r['mt_pct']}%)"
                    for r in hm["primary_cohort_samples"]
                )
                or "none"
            )
            + ". No MT% exclusion or adjustment is applied in BIO-015.",
            f"- **Inferred batch:** `{len(bt['cross_batch_donors_all_samples'])}` donors span "
            "both inferred GenomeScan batches across all GEO samples ("
            + (", ".join(f"`{d}`" for d in bt["cross_batch_donors_all_samples"]) or "none")
            + "); perfect within-donor batch-contrast confounding in the primary cohort: "
            + (
                ", ".join(
                    f"`{r['donor_id']}` (Focal {'/'.join(r['focal_batches'])} vs PLWM "
                    f"{'/'.join(r['plwm_batches'])})"
                    for r in bt["primary_perfect_within_donor_batch_confounded"]
                )
                or "none"
            )
            + "; partial within-donor batch split: "
            + (
                ", ".join(
                    f"`{r['donor_id']}`" for r in bt["primary_partial_within_donor_batch_split"]
                )
                or "none"
            )
            + ".",
        ]
    )

    if de_ran:
        lines.extend(
            [
                "",
                "## 5. Donor-Paired Differential Expression & Sensitivities",
                "",
                "| Scenario | Tier | Paired Donors | Model Observations | Source Samples "
                "Pooled | Genes Tested | BH FDR < 0.05 (Up / Down) |",
                "| :--- | :--- | ---: | :--- | ---: | ---: | ---: |",
            ]
        )
        for sid, d in de_scen.items():
            n_obs = d.get("n_observations", d.get("n_profiles", "n/a"))
            unit = _OBS_UNIT_LABELS.get(str(d.get("observation_unit", "")), "donor-state profiles")
            lines.append(
                f"| `{sid}` | `{d.get('tier', '')}` | `{d.get('n_donors', 'n/a')}` | "
                f"`{n_obs}` {unit} | `{d.get('n_samples_pooled', 'n/a')}` | "
                f"`{d.get('n_genes_retained', 'n/a')}` | `{d.get('n_fdr_lt_005', 'n/a')}` "
                f"(`{d.get('n_up_fdr_lt_005', '')}` / `{d.get('n_down_fdr_lt_005', '')}`) |"
            )
        prim_df = _read_csv_if_exists(work_dir / "de_results" / "Primary_Focal_vs_PLWM_de.csv")
        if prim_df is not None and len(prim_df):
            st = _de_table_stats(prim_df)
            n_sig = max(st["n_fdr_lt_005"], 1)
            lines.extend(
                [
                    "",
                    f"> **Exploratory status of the primary DE result.** "
                    f"`{st['n_fdr_lt_005']:,}` of `{st['n_tested']:,}` tested genes "
                    f"(`{100.0 * st['n_fdr_lt_005'] / max(st['n_tested'], 1):.1f}%`) pass BH "
                    "FDR < 0.05. Among them, median |log2FC| is "
                    f"`{st['median_abs_lfc_sig']:.3f}`; `{st['n_sig_abs_lfc_lt_025']:,}` "
                    f"(`{100.0 * st['n_sig_abs_lfc_lt_025'] / n_sig:.1f}%`) have |log2FC| < 0.25, "
                    f"`{st['n_sig_abs_lfc_lt_050']:,}` "
                    f"(`{100.0 * st['n_sig_abs_lfc_lt_050'] / n_sig:.1f}%`) < 0.5, and only "
                    f"`{st['n_sig_abs_lfc_ge_100']:,}` "
                    f"(`{100.0 * st['n_sig_abs_lfc_ge_100'] / n_sig:.1f}%`) >= 1.0. "
                    f"`{st['n_sig_unmapped_ensembl']:,}` significant genes lack an NCBI "
                    "mapping. The number of significant genes is **not** a measure of "
                    "biological activity: with 26 paired donors many small shifts reach "
                    "significance, bulk tissue changes mix cell-composition shifts (myelin/"
                    "oligodendrocyte loss, immune and glial infiltration) with per-cell "
                    "regulation, and the within-donor RQN imbalance (§4) is not adjusted. "
                    "Effect size and composition must be considered before any gene-level "
                    "interpretation.",
                ]
            )
        lines.extend(
            [
                "",
                "> **Statistical safeguards.** `Primary_dupcor_sensitivity` is a sample-level "
                "`limma::duplicateCorrelation` model (`~ 0 + tissue_state + rqn + "
                "inferred_batch`) that estimates a single consensus within-donor correlation "
                "across genes; it is **not** a conventional random-intercept linear mixed model "
                "and has no donor fixed effects. Agreement among sensitivities that reuse the "
                "same donors is internal robustness evidence, **not** independent replication.",
            ]
        )

        stage_ids = [s for s in de_scen if s.startswith(("Stage_", "Morph_", "Bridge_"))]
        if stage_ids:
            lines.extend(
                [
                    "",
                    "## 6. Stage, Morphology & Bridge Stratification",
                    "",
                    "| Scenario | Paired Donors | Residual df | Median df_prior | Source "
                    "Samples | Nominal p < 0.05 | BH FDR < 0.05 | Median abs log2FC (tested) | "
                    "Min BH q |",
                    "| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
                ]
            )
            stage_stats: dict[str, dict[str, Any]] = {}
            for sid in stage_ids:
                d = de_scen[sid]
                sdf = _read_csv_if_exists(work_dir / "de_results" / f"{sid}_de.csv")
                if sdf is None:
                    continue
                st = _de_table_stats(sdf)
                stage_stats[sid] = {**st, **d}
                lines.append(
                    f"| `{sid}` | `{d.get('n_donors')}` | `{d.get('residual_df_median')}` | "
                    f"`{float(d.get('df_prior_median', float('nan'))):.2f}` | "
                    f"`{d.get('n_samples_pooled')}` | `{st['n_nominal_p_lt_005']:,}` | "
                    f"`{st['n_fdr_lt_005']:,}` | `{st['median_abs_lfc_all']:.3f}` | "
                    f"`{_fmt_p(st['min_adj_p'])}` |"
                )
            lines.append("")
            lines.append(
                "Stage contrasts differ in donor count, residual df, and contributing-donor "
                "quality, so their significant-gene counts are not comparable measures of "
                "lesion-stage biological activity."
            )
            rl, il = stage_stats.get("Stage_RL_vs_PLWM"), stage_stats.get("Stage_IL_vs_PLWM")
            rl_meta = _read_csv_if_exists(
                work_dir / "r_inputs" / "Stage_RL_vs_PLWM_pseudobulk_meta.csv"
            )
            if rl is not None and rl_meta is not None:
                cav = _stage_donor_technical_caveats(rl_meta, qc_df, "PLWM", "Focal_Lesion")
                cross = [c["donor_id"] for c in cav if c["cross_batch_pair"]]
                low_rqn = [
                    f"{c['donor_id']} ({c['min_rqn']:.1f})" for c in cav if c["min_rqn"] < 3.0
                ]
                hi_mt = [
                    f"{c['donor_id']} ({c['max_mt_pct']:.1f}%)"
                    for c in cav
                    if c["max_mt_pct"] > HIGH_MT_PCT
                ]
                dfp_all = [
                    float(v.get("df_prior_median"))
                    for k, v in stage_stats.items()
                    if k.startswith("Stage_") and v.get("df_prior_median") is not None
                ]
                rl_dfp = float(rl.get("df_prior_median"))
                dfp_note = (
                    " (the lowest among stage contrasts)"
                    if dfp_all and rl_dfp <= min(dfp_all)
                    else ""
                )
                donor_df = _read_csv_if_exists(
                    work_dir / "programs" / "bio012_programs_donor_tests.csv"
                )
                rl_dis = _program_disagreement_counts(donor_df, "Stage_RL_vs_PLWM")
                n_prog = (
                    int((donor_df["scenario_id"] == "Stage_RL_vs_PLWM").sum())
                    if donor_df is not None
                    else 0
                )
                il_clause = (
                    f" `Stage_IL_vs_PLWM` reached `{il['n_fdr_lt_005']:,}` genes from "
                    f"`{il.get('n_donors')}` donors (residual df "
                    f"`{il.get('residual_df_median')}`), "
                    "so donor count alone does not explain the small RL gene count."
                    if il is not None
                    else ""
                )
                lines.extend(
                    [
                        "",
                        f"**Interpretation of `Stage_RL_vs_PLWM` (`{rl['n_fdr_lt_005']}` genes at "
                        f"BH FDR < 0.05).** The contrast includes `{rl.get('n_donors')}` paired "
                        f"donors (residual df `{rl.get('residual_df_median')}`, median df_prior "
                        f"`{rl_dfp:.2f}`{dfp_note}); `{rl['n_nominal_p_lt_005']:,}` genes have "
                        f"nominal p < 0.05 but the minimum BH q is `{_fmt_p(rl['min_adj_p'])}`."
                        f"{il_clause} BIO-015 cannot distinguish among these non-exclusive "
                        "candidate explanations:",
                        "",
                        f"1. **Smaller RL-vs-PLWM expression differences** — median |log2FC| "
                        f"across tested genes is `{rl['median_abs_lfc_all']:.3f}` for RL"
                        + (f" versus `{il['median_abs_lfc_all']:.3f}` for IL" if il else "")
                        + ". This is descriptive only; biological attenuation of remyelinated "
                        "lesions has **not** been established.",
                        "2. **Technical heterogeneity among contributing donors** — Focal and "
                        "PLWM in disjoint inferred batches: "
                        + (", ".join(f"`{d}`" for d in cross) or "none")
                        + "; at least one sample with RQN < 3: "
                        + (", ".join(f"`{x}`" for x in low_rqn) or "none")
                        + "; at least one sample with MT- > 25%: "
                        + (", ".join(f"`{x}`" for x in hi_mt) or "none")
                        + ".",
                        "3. **Limited residual degrees of freedom and weak empirical-Bayes "
                        "prior information**, which widen per-gene uncertainty.",
                        "",
                        "In donor-level BIO-012 program tests for this contrast, donors "
                        "disagreeing with the BIO-010 direction (programs out of "
                        f"`{n_prog}`): "
                        + (", ".join(f"`{d}` ({n}/{n_prog})" for d, n in rl_dis) or "none")
                        + ". RL-specific donor-exclusion and leave-one-donor-out sensitivities "
                        "are deferred to BIO-017.",
                    ]
                )

    if prog_ran:
        fg_df = _read_csv_if_exists(work_dir / "programs" / "bio012_programs_fgsea.csv")
        donor_df = _read_csv_if_exists(work_dir / "programs" / "bio012_programs_donor_tests.csv")
        if fg_df is not None:
            prim_p = fg_df[fg_df["scenario_id"] == "Primary_Focal_vs_PLWM"].sort_values(
                "program_id"
            )
            dn_p = (
                donor_df[donor_df["scenario_id"] == "Primary_Focal_vs_PLWM"].set_index("program_id")
                if donor_df is not None
                else pd.DataFrame()
            )
            if not prim_p.empty:
                lines.extend(
                    [
                        "",
                        "## 7. Frozen `BIO-012` Programs (`P01`–`P09`) — Primary `Focal vs PLWM`",
                        "",
                        "| Program | BIO-010 Dir | Genes Tested | fgsea NES | BH padj | Dir Match "
                        "| Donors Agreeing | Disagreeing Donors | Paired t BH p | Wilcoxon p |",
                        "| :--- | :--- | ---: | ---: | ---: | :--- | ---: | :--- | ---: | ---: |",
                    ]
                )
                for row in prim_p.itertuples():
                    if row.program_id in dn_p.index:
                        dr = dn_p.loc[row.program_id]
                        dis = str(dr.get("donors_disagree_bio010_dir", "") or "")
                        dis = "" if dis == "nan" else dis
                        agree = f"`{int(dr['n_donors_agree_bio010_dir'])}/{int(dr['n_donors'])}`"
                        dis_txt = ", ".join(f"`{x}`" for x in dis.split(";") if x) or "none"
                        tbh = f"`{_fmt_p(float(dr['paired_t_bh']))}`"
                        wp = f"`{_fmt_p(float(dr['wilcoxon_p']))}`"
                    else:
                        agree, dis_txt, tbh, wp = "n/a", "n/a", "n/a", "n/a"
                    lines.append(
                        f"| `{row.program_id}` | `{row.bio010_direction}` | `{row.size}` | "
                        f"`{row.NES:.3f}` | `{row.padj:.2e}` | `{row.direction_match_bio010}` | "
                        f"{agree} | {dis_txt} | {tbh} | {wp} |"
                    )
                dis_prim = _program_disagreement_counts(donor_df, "Primary_Focal_vs_PLWM")
                n_prog = len(prim_p)
                lines.extend(
                    [
                        "",
                        "- **Donor-level agreement:** per-donor differences of mean gene-wise "
                        "z-scored TMM log2-CPM (Focal − PLWM) over each program's genes. "
                        "Disagreeing donors across programs: "
                        + (", ".join(f"`{d}` ({n}/{n_prog})" for d, n in dis_prim) or "none")
                        + ". Per-donor values are in `programs/bio012_programs_donor_diffs.csv`.",
                        "- `P06` and `P07` share `Jaccard = 0.6122` in `BIO-012` and must be "
                        "interpreted as **one** overlapping myelin/ensheathment signal.",
                        "- Directional agreement with frozen BIO-012 programs within GSE279972 is "
                        "exploratory external consistency, **not** independent validation; it "
                        "inherits the RQN, batch, and MT caveats in §4.",
                    ]
                )

    if enr_ran:
        repro = (r_diag or {}).get("fgsea_reproducibility_primary_hallmark", {})
        fsum = ((r_diag or {}).get("fgsea_summary") or {}).get("Primary_Focal_vs_PLWM", {})
        lines.extend(
            [
                "",
                "## 8. Frozen `BIO-010` `fgseaMultilevel` Summary",
                "",
                "- **Parameters (from the frozen BIO-010 specification):** `minSize=15`, "
                "`maxSize=500`, `scoreType=std`, `gseaParam=1`, `nPermSimple=1000`, "
                "`eps=1e-50`, `nproc=1`, `seed=20260401`; moderated-t ranking on unique 1:1 "
                "Entrez GeneIDs; BH FDR within each scenario × collection.",
                f"- **Seeded reproducibility check (`Primary × Hallmark`):** `{_md_cell(repro)}`",
            ]
        )
        if fsum:
            lines.extend(
                [
                    "",
                    "| Collection (Primary) | Retained Gene Sets | BH FDR < 0.05 (Up / Down) |",
                    "| :--- | ---: | ---: |",
                ]
            )
            for cid, cs in fsum.items():
                lines.append(
                    f"| `{cid}` | `{cs.get('retained_gene_sets')}` | `{cs.get('n_fdr_lt_005')}` "
                    f"(`{cs.get('n_up_fdr_lt_005')}` / `{cs.get('n_down_fdr_lt_005')}`) |"
                )
        lines.extend(
            [
                "",
                "- **Not run in BIO-015:** the BIO-010 secondary directional ORA (one-sided "
                "hypergeometric/Fisher on Up/Down lists) and the leading-edge Jaccard (>= 0.35) "
                "redundancy clustering. Pathway counts above are therefore not redundancy-"
                "collapsed and must not be read as independent findings.",
                "- Full Hallmark, Reactome, and GO:BP tables are saved under "
                f"`{_display_path(work_dir / 'fgsea_results', project_root)}`.",
            ]
        )

    limitations = [
        "- **Biobank & subtype scope:** 100% `SPMS` from `NBB`; `GSE283092` donor overlap "
        "remains unresolved (`G6`).",
        "- **Reference tissue:** `PLWM` lies immediately adjacent to lesions; inflammatory "
        "spillover can attenuate fold-changes relative to distant `NAWM` "
        "(`Bridge_Focal_vs_NAWM`, 6 donors).",
        "- **Lesion & morphology heterogeneity:** pooled `Focal vs PLWM` blends `AL`, `ML`, "
        "`IL`, and `RL`; the pooled estimate does not imply that all stages behave identically.",
        f"- **Within-donor RNA quality:** Focal RQN lower in `{rqn_imb['n_focal_lower']}/"
        f"{rqn_imb['n_donors_evaluated']}` primary donors and not adjusted in the primary model; "
        "a donor-fixed-effects RQN sensitivity is deferred to BIO-016.",
        f"- **Mitochondrial burden:** `{hm['n_full_cohort']}` full-cohort / "
        f"`{hm['n_primary_cohort']}` primary-cohort samples exceed 25% MT- (max "
        f"`{hm['max_mt_pct']}%`); no MT% sensitivity in BIO-015 (deferred to BIO-016).",
        f"- **Inferred batch:** `{len(bt['cross_batch_donors_all_samples'])}` cross-batch donors; "
        f"`{len(bt['primary_perfect_within_donor_batch_confounded'])}` primary donors with "
        "perfect within-donor batch-contrast confounding; batch is inferred from GenomeScan "
        "ID prefixes, not from flow-cell records.",
        "- **Chemistry:** exact rRNA-depletion module and `HTSeq -s` strandedness remain "
        "unverified without FASTQ/protocol records.",
        "- **Age & control confounding:** controls are `18.55` years older than MS donors "
        "(secondary `MS vs CWM` intentionally excluded from primary inference).",
        "- **No causal or therapeutic claim:** steady-state post-mortem bulk RNA mixes "
        "cellular-abundance shifts with per-cell regulation.",
    ]
    if feature_input_summary:
        limitations.insert(
            6,
            f"- **Model input features:** `{feature_input_summary['n_rrna_flagged_total']}` "
            "rRNA-flagged features were not removed before filtering/TMM "
            f"(`{feature_input_summary['n_rrna_flagged_tested_primary']}` tested in the primary "
            "model), diverging from BIO-009 Strategy C.",
        )
    lines.extend(["", "## 9. Key Limitations & Scientific Safeguards", "", *limitations])

    lines.extend(
        [
            "",
            "## 10. Deferred Beyond BIO-015.1",
            "",
            "- BIO-016: donor-fixed-effects RQN sensitivity, MT% exclusion/adjustment, `>= 3M` "
            "depth floor, rRNA pre-filter alignment.",
            "- BIO-017: leave-one-donor-out, stage-specific donor-exclusion, same-block and "
            "batch sensitivities.",
            "- BIO-018: targeted sample-identity, strandedness, and depletion-chemistry audit.",
            "",
            "## 11. Provenance & Reproduction",
            "",
            f"- **Run ID:** `{run_id}` (identical in `{manifest_rel}`).",
            f"- **Machine-readable manifest:** `{manifest_rel}` — complete warning list, "
            f"authorization record, and SHA-256 hashes of `{n_artifacts}` output artifacts; the "
            "SHA-256 of this report is recorded there (a file cannot embed its own hash).",
            f"- **Working specification:** `{spec_rel or 'not written in this execution'}`",
            f"- **Reproduce:** `{BIO015_REPRO_COMMAND}`",
        ]
    )
    return lines


def write_bio015_report_and_manifest(
    *,
    project_root: Path,
    work_dir: Path,
    report_path: Path,
    acquisition_manifest: dict[str, Any] | None,
    parsed: ParsedHTSeqData,
    feat_summary: dict[str, Any],
    gates_report: dict[str, Any],
    r_config: dict[str, Any] | None,
    r_diag: dict[str, Any] | None,
    figures: list[dict[str, str]],
    warnings_list: list[dict[str, Any]],
    qc_df: pd.DataFrame,
    feature_input_summary: dict[str, Any] | None = None,
    spec_path: Path | None = None,
) -> tuple[dict[str, Any], Path, Path]:
    """Write the Markdown report and run_manifest.json together in one execution."""
    de_ran = bool(r_diag is not None and r_diag.get("de_scenarios"))
    enr_ran = bool(r_diag is not None and r_diag.get("fgsea_summary"))
    prog_ran = bool(r_diag is not None and r_diag.get("program_summary"))
    generated_at = utc_now_iso()
    run_id = f"bio015-{re.sub(r'[^0-9]', '', generated_at)[:14]}-{uuid.uuid4().hex[:8]}"
    manifest_path = work_dir / "run_manifest.json"
    manifest_rel = _display_path(manifest_path, project_root)
    spec_rel = _display_path(spec_path, project_root) if spec_path is not None else None

    warnings_sorted = sort_warnings_by_severity(warnings_list)
    warning_counts = {
        sev: sum(1 for w in warnings_sorted if w["severity"] == sev)
        for sev in WARNING_SEVERITY_ORDER
    }
    artifacts = _collect_output_artifacts(
        work_dir, project_root, exclude=[manifest_path, report_path]
    )

    lines = _build_bio015_report_lines(
        run_id=run_id,
        generated_at=generated_at,
        project_root=project_root,
        work_dir=work_dir,
        manifest_rel=manifest_rel,
        spec_rel=spec_rel,
        parsed=parsed,
        feat_summary=feat_summary,
        gates_report=gates_report,
        r_diag=r_diag,
        de_ran=de_ran,
        enr_ran=enr_ran,
        prog_ran=prog_ran,
        warnings_all=warnings_sorted,
        warning_counts=warning_counts,
        feature_input_summary=feature_input_summary,
        qc_df=qc_df,
        n_artifacts=len(artifacts),
    )
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    manifest: dict[str, Any] = {
        "schema_version": "1.1.0",
        "ticket_id": "BIO-015",
        "revision": "BIO-015.1",
        "run_id": run_id,
        "dataset_accession": "GSE279972",
        "generated_at_utc": generated_at,
        "bio014_yaml_activated": False,
        "working_decisions": OWNER_WORKING_DECISIONS,
        "acquisition_manifest": acquisition_manifest,
        "reconciliation_summary": parsed.reconciliation_summary,
        "feature_mapping_summary": feat_summary,
        "model_input_feature_summary": feature_input_summary,
        "phase1_gates": {
            "overall_phase1_status": gates_report["overall_phase1_status"],
            "de_enrichment_allowed": gates_report["de_enrichment_allowed"],
            "primary_eligible_paired_donors": gates_report["primary_eligible_paired_donors"],
            "gate_statuses": {k: v["status"] for k, v in gates_report["gates"].items()},
        },
        "authorization": gates_report["authorization"],
        "primary_cohort": {
            k: v for k, v in gates_report["primary_cohort"].items() if k != "definition"
        }
        | {"definition": gates_report["primary_cohort"]["definition"]},
        "stages_executed": {
            "acquisition_and_archive_verification": acquisition_manifest is not None,
            "htseq_parsing_and_reconciliation": True,
            "phase1_qc_gates": True,
            "differential_expression": de_ran,
            "bio010_frozen_fgsea": enr_ran,
            "bio012_frozen_programs": prog_ran,
            "bio010_secondary_ora": False,
            "bio010_leading_edge_redundancy_clustering": False,
        },
        "configured_scenarios": r_config.get("scenarios", []) if r_config else [],
        "skipped_scenarios": r_config.get("skipped_scenarios", []) if r_config else [],
        "r_diagnostics_summary": r_diag,
        "figures": figures,
        "warnings": warnings_sorted,
        "warning_counts_by_severity": warning_counts,
        "warning_policy": (
            "Gate warnings determine the Phase 1 status; post-gate warnings (gates "
            "'model_inputs', 'modeling', 'pipeline') are disclosed but do not alter it."
        ),
        "report": {
            "path": _display_path(report_path, project_root),
            "sha256": compute_sha256(report_path),
            "generated_in_same_execution": True,
        },
        "specification": (
            {"path": spec_rel, "sha256": compute_sha256(spec_path)}
            if spec_path is not None and spec_path.is_file()
            else None
        ),
        "output_artifacts": artifacts,
        "reproduction_command": BIO015_REPRO_COMMAND,
        "software_versions": {
            "biodiscovery_version": __version__,
            "python_version": platform.python_version(),
            "numpy_version": np.__version__,
            "pandas_version": pd.__version__,
            "httpx_version": httpx.__version__,
        },
    }
    manifest = _sanitize_local_paths(manifest, project_root)
    json_safe_write(manifest_path, manifest)
    return manifest, manifest_path, report_path


def run_bio015_pipeline(
    project_root: Path,
    *,
    mode: str = "full",
    input_tar: Path | None = None,
    inventory_csv: Path | None = None,
    annot_path: Path | None = None,
    msigdb_dir: Path | None = None,
    locked_programs_json: Path | None = None,
    output_dir: Path | None = None,
    report_md: Path | None = None,
    skip_acquire: bool = False,
    fgsea_min_size: int = 15,
    fgsea_max_size: int = 500,
    program_min_size: int = 5,
    program_max_size: int = 500,
    n_perm_simple: int = 1000,
    write_project_spec: bool = True,
) -> dict[str, Any]:
    """Run the BIO-015 CLI-first horizontal slice workflow cleanly."""
    work_dir = output_dir or (project_root / BIO015_INTERIM_REL_DIR)
    work_dir.mkdir(parents=True, exist_ok=True)
    warnings_list: list[dict[str, Any]] = []
    spec_path: Path | None = None

    if write_project_spec:
        _, spec_path = build_bio015_specification(project_root)

    if mode == "verify-only":
        return verify_gse279972_acquisition(project_root)

    acq_manifest_obj: dict[str, Any] | None = None
    if input_tar is not None:
        tar_path = input_tar
    elif skip_acquire:
        tar_path = project_root / GSE279972_RAW_REL_PATH
        mp = project_root / GSE279972_MANIFEST_REL_PATH
        if mp.is_file():
            acq_manifest_obj = json.loads(mp.read_text(encoding="utf-8"))
    else:
        acq_m = acquire_gse279972_raw_tar(project_root, skip_existing=True)
        acq_manifest_obj = acq_m.model_dump(mode="json")
        tar_path = project_root / GSE279972_RAW_REL_PATH

    if mode == "acquire-only":
        return {
            "mode": mode,
            "tar_path": str(tar_path),
            "acquisition_manifest": acq_manifest_obj,
        }

    inv_p = inventory_csv or (project_root / BIO014_INVENTORY_REL_PATH)
    ann_p = annot_path or (project_root / NCBI_ANNOT_REL_PATH)
    msig_p = msigdb_dir or (project_root / MSIGDB_REL_DIR)
    prog_p = locked_programs_json or (project_root / LOCKED_PROGRAMS_REL_PATH)
    rep_p = report_md or (
        (project_root / BIO015_REPORT_REL_PATH)
        if output_dir is None
        else (work_dir / "bio-015-report.md")
    )

    inventory_df = pd.read_csv(inv_p)
    parsed = parse_htseq_tar_and_reconcile(tar_path, inventory_df)
    parsed.member_integrity_df.to_csv(work_dir / "member_integrity.csv", index=False)
    parsed.reconciliation_df.to_csv(work_dir / "sample_reconciliation_qc.csv", index=False)
    parsed.footer_df.to_csv(work_dir / "htseq_footer_counts.csv")

    feat_df, feat_summary = build_feature_annotation_table(
        parsed.counts_df.index.tolist(), ann_p, author_symbols=parsed.author_symbols
    )
    feat_df.to_csv(work_dir / "feature_annotation_summary.csv", index=False)

    qc_df, gates_report = run_phase1_verification_gates(parsed, feat_df)
    qc_df.to_csv(work_dir / "phase1_sample_qc.csv", index=False)
    json_safe_write(work_dir / "phase1_gates_report.json", gates_report)
    warnings_list.extend(gates_report["warnings"])

    r_config: dict[str, Any] | None = None
    r_diag: dict[str, Any] | None = None
    feature_input_summary: dict[str, Any] | None = None
    if mode == "full" and gates_report["de_enrichment_allowed"]:
        r_config = prepare_r_analysis_inputs(
            parsed,
            feat_df,
            qc_df,
            prog_p,
            msig_p,
            work_dir,
            fgsea_min_size=fgsea_min_size,
            fgsea_max_size=fgsea_max_size,
            program_min_size=program_min_size,
            program_max_size=program_max_size,
            n_perm_simple=n_perm_simple,
        )
        invoke_r_bio015_script(project_root, work_dir, work_dir / "r_inputs" / "r_config.json")
        r_diag_path = work_dir / "r_diagnostics.json"
        if r_diag_path.is_file():
            r_diag = json.loads(r_diag_path.read_text(encoding="utf-8"))
        feature_input_summary = _summarize_model_input_features(feat_df, work_dir)
        if feature_input_summary is not None:
            warnings_list.extend(_model_input_feature_warnings(feature_input_summary))
        warnings_list.extend(_r_model_warnings(r_diag))
    elif mode == "full":
        auth = gates_report["authorization"]
        warnings_list.append(
            _make_warning(
                "DE_ENRICHMENT_SKIPPED",
                "pipeline",
                "info",
                "DE and enrichment skipped because Phase 1 authorization was "
                f"{auth['decision']} ({', '.join(auth['blocking_reason_codes']) or 'see gates'}).",
            )
        )

    figures = generate_bio015_figures(qc_df, gates_report, work_dir)
    manifest, manifest_path, report_path = write_bio015_report_and_manifest(
        project_root=project_root,
        work_dir=work_dir,
        report_path=rep_p,
        acquisition_manifest=acq_manifest_obj,
        parsed=parsed,
        feat_summary=feat_summary,
        gates_report=gates_report,
        r_config=r_config,
        r_diag=r_diag,
        figures=figures,
        warnings_list=warnings_list,
        qc_df=qc_df,
        feature_input_summary=feature_input_summary,
        spec_path=spec_path,
    )
    return {
        "mode": mode,
        "manifest": manifest,
        "manifest_path": str(manifest_path),
        "report_path": str(report_path),
        "work_dir": str(work_dir),
    }
