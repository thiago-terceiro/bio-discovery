"""Unit and end-to-end tests for the BIO-015 GSE279972 horizontal slice."""

from __future__ import annotations

import gzip
import io
import json
import subprocess
import sys
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from biodiscovery.acquisition import compute_sha256, inspect_archive_integrity
from biodiscovery.gse279972 import (
    _assert_bio014_yaml_inactive,
    _make_warning,
    build_feature_annotation_table,
    parse_htseq_tar_and_reconcile,
    resolve_phase1_authorization,
    run_bio015_pipeline,
    run_phase1_verification_gates,
)


def _write_tar_with_gz(tar_path: Path, files: dict[str, bytes]) -> None:
    with tarfile.open(tar_path, mode="w") as tf:
        for name, raw_payload in files.items():
            gz_bytes = gzip.compress(raw_payload)
            info = tarfile.TarInfo(name=name)
            info.size = len(gz_bytes)
            tf.addfile(info, io.BytesIO(gz_bytes))


def test_tar_nested_gzip_integrity_valid_and_corrupt(tmp_path: Path) -> None:
    good_tar = tmp_path / "good.tar"
    _write_tar_with_gz(good_tar, {"GSM1_s1.count.txt.gz": b"ENSG1\tG1\t10\n"})
    res_ok = inspect_archive_integrity(good_tar)
    assert res_ok.archive_type == "tar"
    assert res_ok.valid is True
    assert res_ok.member_count == 1
    assert res_ok.members[0].size_bytes == len(b"ENSG1\tG1\t10\n")

    bad_tar = tmp_path / "bad.tar"
    with tarfile.open(bad_tar, mode="w") as tf:
        corrupt = b"\x1f\x8b\x08\x00corrupt-gzip-payload"
        info = tarfile.TarInfo(name="GSM1_s1.count.txt.gz")
        info.size = len(corrupt)
        tf.addfile(info, io.BytesIO(corrupt))
    res_bad = inspect_archive_integrity(bad_tar)
    assert res_bad.archive_type == "tar"
    assert res_bad.valid is False
    assert res_bad.error is not None


def test_parse_htseq_supports_2col_and_3col_and_rejects_bad_rows(tmp_path: Path) -> None:
    inv = pd.DataFrame(
        [
            {
                "gsm_accession": "GSM1",
                "source_gs_id": "105379-001-001",
                "source_donor_id": "MS01",
            }
        ]
    )
    tar_3col = tmp_path / "three_col.tar"
    _write_tar_with_gz(
        tar_3col,
        {
            "GSM1_105379-001-001.count.txt.gz": (
                b"ENSG00000000003\tTSPAN6\t42\nENSG00000000005\t\t7\n"
            )
        },
    )
    parsed3 = parse_htseq_tar_and_reconcile(tar_3col, inv)
    assert parsed3.counts_df.shape == (2, 1)
    assert parsed3.author_symbols == {"ENSG00000000003": "TSPAN6"}
    assert parsed3.reconciliation_summary["htseq_column_counts_observed"] == [3]
    assert parsed3.reconciliation_summary["exact_1to1_reconciliation"] is True

    tar_2col = tmp_path / "two_col.tar"
    _write_tar_with_gz(
        tar_2col,
        {
            "GSM1_105379-001-001.count.txt.gz": (
                b"ENSG00000000003\t42\n__no_feature\t10\n__ambiguous\t2\n"
            )
        },
    )
    parsed2 = parse_htseq_tar_and_reconcile(tar_2col, inv)
    assert parsed2.counts_df.shape == (1, 1)
    assert int(parsed2.footer_df.loc["GSM1", "__no_feature"]) == 10

    tar_dup = tmp_path / "dup.tar"
    _write_tar_with_gz(
        tar_dup,
        {"GSM1_105379-001-001.count.txt.gz": b"ENSG1\t10\nENSG1\t12\n"},
    )
    with pytest.raises(ValueError, match="Duplicate gene IDs"):
        parse_htseq_tar_and_reconcile(tar_dup, inv)

    tar_neg = tmp_path / "neg.tar"
    _write_tar_with_gz(
        tar_neg,
        {"GSM1_105379-001-001.count.txt.gz": b"ENSG1\t-1\n"},
    )
    with pytest.raises(ValueError, match="Negative count"):
        parse_htseq_tar_and_reconcile(tar_neg, inv)


def test_bio014_yaml_inactive_guard_rejects_activated(tmp_path: Path) -> None:
    yp = tmp_path / "docs" / "datasets" / "bio-014-gse279972-qc-policy-proposal.yaml"
    yp.parent.mkdir(parents=True)
    yp.write_text("activated: true\nconsumable_by_pipeline: false\n", encoding="utf-8")
    with pytest.raises(RuntimeError, match="strictly inactive"):
        _assert_bio014_yaml_inactive(tmp_path)


def test_phase1_blocks_when_insufficient_paired_donors(tmp_path: Path) -> None:
    inv = pd.DataFrame(
        [
            {
                "gsm_accession": "GSM1",
                "source_gs_id": "B1-1",
                "inferred_genomescan_batch": "B1",
                "source_unifying_code": "ID-1",
                "source_donor_id": "MS01",
                "source_tissue_block_id": "NHB1",
                "canonical_diagnosis": "MS",
                "canonical_tissue_state": "Focal_Lesion",
                "canonical_lesion_stage": "AL_foamy",
                "source_lesion_type_9": "2.3",
                "source_microglia_morphology": "foamy",
                "source_ventricle_flag": 0,
                "source_sex": "m",
                "source_age_years": 50,
                "source_rqn": 6.0,
                "source_rna_conc_ng_ul": 10.0,
                "sra_total_spots": 100000,
                "donor_cross_batch_split_flag": "false",
            },
            {
                "gsm_accession": "GSM2",
                "source_gs_id": "B1-2",
                "inferred_genomescan_batch": "B1",
                "source_unifying_code": "ID-2",
                "source_donor_id": "MS01",
                "source_tissue_block_id": "NHB1",
                "canonical_diagnosis": "MS",
                "canonical_tissue_state": "PLWM",
                "canonical_lesion_stage": "none_plwm",
                "source_lesion_type_9": "PLWM",
                "source_microglia_morphology": "",
                "source_ventricle_flag": 0,
                "source_sex": "m",
                "source_age_years": 50,
                "source_rqn": 6.0,
                "source_rna_conc_ng_ul": 10.0,
                "sra_total_spots": 100000,
                "donor_cross_batch_split_flag": "false",
            },
        ]
    )
    tar_p = tmp_path / "one_donor.tar"
    payload = "\n".join(f"ENSG{i:011d}\tG{i}\t{300000 + i}" for i in range(1, 16)).encode() + b"\n"
    _write_tar_with_gz(
        tar_p,
        {
            "GSM1_B1-1.count.txt.gz": payload,
            "GSM2_B1-2.count.txt.gz": payload,
        },
    )
    annot_p = tmp_path / "annot.tsv.gz"
    annot_df = pd.DataFrame(
        [
            {
                "GeneID": str(i),
                "Symbol": f"G{i}",
                "GeneType": "protein-coding",
                "EnsemblGeneID": f"ENSG{i:011d}",
                "Status": "active",
                "ChrAcc": "NC_000001.11",
            }
            for i in range(1, 16)
        ]
    )
    annot_df.to_csv(annot_p, sep="\t", index=False, compression="gzip")

    parsed = parse_htseq_tar_and_reconcile(tar_p, inv)
    feat_df, _ = build_feature_annotation_table(
        parsed.counts_df.index.tolist(), annot_p, author_symbols=parsed.author_symbols
    )
    _, gates = run_phase1_verification_gates(parsed, feat_df)
    assert gates["overall_phase1_status"] == "BLOCKED"
    assert gates["de_enrichment_allowed"] is False


def test_bio015_end_to_end_cli_pipeline(tmp_path: Path) -> None:
    """Full Python -> R -> Figures -> Manifest/Report E2E test on a realistic mini TAR."""
    rng = np.random.default_rng(42)
    repo_root = Path(__file__).resolve().parents[1]

    # 80 synthetic genes (with sex markers, IgV, ependymal, and BIO-012 program subsets)
    n_genes = 80
    ens_ids = [f"ENSG{i:011d}" for i in range(1, n_genes + 1)]
    symbols = [f"GENE{i}" for i in range(1, n_genes + 1)]
    symbols[0] = "XIST"
    symbols[1] = "DDX3Y"
    symbols[2] = "KDM5D"
    symbols[3] = "IGHV3-23"
    symbols[4] = "FOXJ1"
    symbols[5] = "LINC01094"

    annot_df = pd.DataFrame(
        [
            {
                "GeneID": str(1000 + i),
                "Symbol": symbols[i],
                "GeneType": "ncRNA" if symbols[i] in ("XIST", "LINC01094") else "protein-coding",
                "EnsemblGeneID": ens_ids[i],
                "Status": "active",
                "ChrAcc": "NC_000024.10" if symbols[i] in ("DDX3Y", "KDM5D") else "NC_000001.11",
            }
            for i in range(n_genes)
        ]
    )
    annot_p = tmp_path / "mini_annot.tsv.gz"
    annot_df.to_csv(annot_p, sep="\t", index=False, compression="gzip")

    # 6 paired MS donors (12 samples, 2 batches, mixed sex/RQN) + 1 low-depth <2M + 1 NAWM-only
    samples_meta = []
    tar_files: dict[str, bytes] = {}
    gsm_idx = 1

    def _make_counts(is_focal: bool, sex: str, scale: float) -> bytes:
        base = rng.integers(30_000, 60_000, size=n_genes).astype(float) * scale
        if is_focal:
            base[10:25] *= 2.8  # up program P01
            base[25:40] *= 0.35  # down program P06
        if sex == "f":
            base[0] = 900_000 * scale  # XIST high
            base[1] = 2 * scale
            base[2] = 2 * scale
        else:
            base[0] = 10 * scale
            base[1] = 350_000 * scale
            base[2] = 350_000 * scale
        ints = np.maximum(np.round(base).astype(int), 0)
        return "\n".join(f"{ens_ids[i]}\t{symbols[i]}\t{ints[i]}" for i in range(n_genes)).encode()

    for d_i in range(1, 7):
        donor = f"MS{d_i:02d}"
        sex = "f" if d_i % 2 == 0 else "m"
        batch = "105379-002" if d_i == 6 else "105379-001"
        rqn = 2.5 if d_i == 1 else 7.2
        ltype = "2.3" if d_i <= 3 else "3.3"
        stage = "AL_foamy" if d_i <= 3 else "ML_foamy"
        for state, lt in (("PLWM", "PLWM"), ("Focal_Lesion", ltype)):
            gsm = f"GSM90000{gsm_idx:02d}"
            gs_id = f"{batch}-{gsm_idx:03d}"
            gsm_idx += 1
            tar_files[f"{gsm}_{gs_id}.count.txt.gz"] = _make_counts(
                state == "Focal_Lesion", sex, scale=1.0
            )
            samples_meta.append(
                {
                    "gsm_accession": gsm,
                    "source_gs_id": gs_id,
                    "inferred_genomescan_batch": batch,
                    "source_unifying_code": f"ID - {gsm_idx:03d}",
                    "source_donor_id": donor,
                    "source_tissue_block_id": f"NHB{d_i:02d}",
                    "canonical_diagnosis": "MS",
                    "canonical_tissue_state": state,
                    "canonical_lesion_stage": stage if state == "Focal_Lesion" else "none_plwm",
                    "source_lesion_type_9": lt,
                    "source_microglia_morphology": "foamy" if state == "Focal_Lesion" else "",
                    "source_ventricle_flag": 1 if d_i == 2 else 0,
                    "source_sex": sex,
                    "source_age_years": 50 + d_i,
                    "source_rqn": rqn,
                    "source_rna_conc_ng_ul": 12.0,
                    "sra_total_spots": 32_000_000,
                    "donor_cross_batch_split_flag": "false",
                }
            )

    # Add 1 low-depth (<2M) IL sample on MS01 (excluded from Primary, tested in Sens_All_GEO)
    gsm_low = f"GSM90000{gsm_idx:02d}"
    gs_low = f"105379-001-{gsm_idx:03d}"
    gsm_idx += 1
    tar_files[f"{gsm_low}_{gs_low}.count.txt.gz"] = _make_counts(True, "m", scale=0.005)
    samples_meta.append(
        {
            "gsm_accession": gsm_low,
            "source_gs_id": gs_low,
            "inferred_genomescan_batch": "105379-001",
            "source_unifying_code": f"ID - {gsm_idx:03d}",
            "source_donor_id": "MS01",
            "source_tissue_block_id": "NHB01",
            "canonical_diagnosis": "MS",
            "canonical_tissue_state": "Focal_Lesion",
            "canonical_lesion_stage": "IL",
            "source_lesion_type_9": "4",
            "source_microglia_morphology": "",
            "source_ventricle_flag": 0,
            "source_sex": "m",
            "source_age_years": 51,
            "source_rqn": 5.0,
            "source_rna_conc_ng_ul": 0.4,
            "sra_total_spots": 31_000_000,
            "donor_cross_batch_split_flag": "false",
        }
    )

    # Add 1 incomplete NAWM-only donor (MS99)
    gsm_inc = f"GSM90000{gsm_idx:02d}"
    gs_inc = f"105379-001-{gsm_idx:03d}"
    tar_files[f"{gsm_inc}_{gs_inc}.count.txt.gz"] = _make_counts(False, "f", scale=1.0)
    samples_meta.append(
        {
            "gsm_accession": gsm_inc,
            "source_gs_id": gs_inc,
            "inferred_genomescan_batch": "105379-001",
            "source_unifying_code": "ID - 999",
            "source_donor_id": "MS99",
            "source_tissue_block_id": "NHB99",
            "canonical_diagnosis": "MS",
            "canonical_tissue_state": "NAWM",
            "canonical_lesion_stage": "none_nawm",
            "source_lesion_type_9": "NAWM",
            "source_microglia_morphology": "",
            "source_ventricle_flag": 0,
            "source_sex": "f",
            "source_age_years": 60,
            "source_rqn": 8.0,
            "source_rna_conc_ng_ul": 20.0,
            "sra_total_spots": 33_000_000,
            "donor_cross_batch_split_flag": "false",
        }
    )

    tar_p = tmp_path / "mini_gse279972.tar"
    _write_tar_with_gz(tar_p, tar_files)
    inv_p = tmp_path / "mini_inv.csv"
    pd.DataFrame(samples_meta).to_csv(inv_p, index=False)

    msig_dir = tmp_path / "msigdb"
    msig_dir.mkdir()
    up_entrez = "\t".join(str(1000 + i) for i in range(11, 26))
    dn_entrez = "\t".join(str(1000 + i) for i in range(26, 41))
    (msig_dir / "h.all.v2026.2.Hs.entrez.gmt").write_text(
        f"MINI_UP\tdesc\t{up_entrez}\nMINI_DN\tdesc\t{dn_entrez}\n", encoding="utf-8"
    )

    prog_p = tmp_path / "mini_programs.json"
    prog_p.write_text(
        json.dumps(
            {
                "P01_adaptive_immune": {
                    "program_label": "Mini Up",
                    "bio010_direction": "Up",
                    "genes": [
                        {"symbol": symbols[i], "ensembl_gene_id": ens_ids[i]} for i in range(10, 25)
                    ],
                },
                "P06_oligodendrocyte_myelin": {
                    "program_label": "Mini Down",
                    "bio010_direction": "Down",
                    "genes": [
                        {"symbol": symbols[i], "ensembl_gene_id": ens_ids[i]} for i in range(25, 40)
                    ],
                },
            }
        ),
        encoding="utf-8",
    )

    out_dir = tmp_path / "out"
    cmd = [
        sys.executable,
        str(repo_root / "scripts" / "run_bio015_gse279972_slice.py"),
        "--mode",
        "full",
        "--project-root",
        str(repo_root),
        "--input-tar",
        str(tar_p),
        "--inventory-csv",
        str(inv_p),
        "--annot-path",
        str(annot_p),
        "--msigdb-dir",
        str(msig_dir),
        "--locked-programs-json",
        str(prog_p),
        "--output-dir",
        str(out_dir),
        "--fgsea-min-size",
        "5",
        "--program-min-size",
        "5",
        "--n-perm-simple",
        "200",
        "--no-write-spec",
    ]
    proc = subprocess.run(cmd, cwd=repo_root, capture_output=True, text=True, check=False)
    assert proc.returncode == 0, f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"

    manifest = json.loads((out_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["bio014_yaml_activated"] is False
    assert manifest["stages_executed"]["differential_expression"] is True
    assert manifest["stages_executed"]["bio010_frozen_fgsea"] is True
    assert manifest["stages_executed"]["bio012_frozen_programs"] is True
    assert manifest["phase1_gates"]["primary_eligible_paired_donors"] == 6

    g1 = json.loads((out_dir / "phase1_gates_report.json").read_text(encoding="utf-8"))["gates"][
        "gate1_library_size_rrna"
    ]
    assert g1["n_libsize_lt_2m"] == 1
    assert (out_dir / "de_results" / "Primary_Focal_vs_PLWM_de.csv").is_file()
    assert (out_dir / "de_results" / "Primary_dupcor_sensitivity_de.csv").is_file()
    assert (out_dir / "fgsea_results" / "Primary_Focal_vs_PLWM__Hallmark_fgsea.csv").is_file()
    prog_df = pd.read_csv(out_dir / "programs" / "bio012_programs_fgsea.csv")
    prim_prog = prog_df[prog_df["scenario_id"] == "Primary_Focal_vs_PLWM"].set_index("program_id")
    assert bool(prim_prog.loc["P01_adaptive_immune", "direction_match_bio010"]) is True
    assert bool(prim_prog.loc["P06_oligodendrocyte_myelin", "direction_match_bio010"]) is True
    assert (out_dir / "programs" / "bio012_programs_donor_diffs.csv").is_file()
    donor_tests = pd.read_csv(out_dir / "programs" / "bio012_programs_donor_tests.csv")
    assert "donors_disagree_bio010_dir" in donor_tests.columns

    # BIO-015.1 provenance, warning visibility, and reporting assertions
    assert manifest["revision"] == "BIO-015.1"
    assert manifest["warnings"], "manifest warnings must not be empty when gates warn"
    assert manifest["stages_executed"]["bio010_secondary_ora"] is False
    assert manifest["stages_executed"]["bio010_leading_edge_redundancy_clustering"] is False
    qlf_diag = manifest["r_diagnostics_summary"]["de_scenarios"]["Primary_Focal_vs_PLWM_edger_qlf"]
    assert qlf_diag["n_samples_pooled"] == 12
    assert qlf_diag["n_profiles"] == 12

    report_path = out_dir / "bio-015-report.md"
    assert report_path.is_file()
    report_text = report_path.read_text(encoding="utf-8")
    assert manifest["run_id"] in report_text
    assert manifest["report"]["sha256"] == compute_sha256(report_path)
    assert manifest["report"]["generated_in_same_execution"] is True
    assert str(repo_root) not in report_text
    assert str(repo_root).replace("\\", "/") not in report_text
    assert str(tmp_path) not in report_text
    assert str(tmp_path).replace("\\", "/") not in report_text
    for w in manifest["warnings"]:
        assert w["code"] in proc.stdout, f"CLI stdout missing warning code {w['code']}"
        assert w["code"] in report_text, f"Report missing warning code {w['code']}"
    assert "secondary directional ORA" in report_text
    assert "redundancy clustering" in report_text

    assert (out_dir / "figures" / "fig01_phase1_qc_libsize_rqn_biotypes.png").is_file()
    assert (out_dir / "figures" / "fig04_bio012_programs_external_comparison.png").is_file()


def _build_synthetic_cohort(
    tmp_path: Path,
    *,
    n_donors: int = 6,
    sex_swap_donor: str | None = None,
    duplicate_pair: tuple[str, str] | None = None,
    rqn_drop_in_focal: float = 0.0,
    include_low_depth_sample: bool = False,
    include_borderline_2m_3m: bool = False,
    include_high_mt_sample: bool = False,
    cross_batch_donor: str | None = None,
) -> tuple[Path, Path, Path, Path, Path]:
    """Create a deterministic synthetic TAR + inventory + annotation + minimal GMT/programs."""
    rng = np.random.default_rng(7)
    n_genes = 60
    ens_ids = [f"ENSG{i:011d}" for i in range(1, n_genes + 1)]
    symbols = [f"SYN{i}" for i in range(1, n_genes + 1)]
    symbols[0] = "XIST"
    symbols[1] = "DDX3Y"
    symbols[2] = "KDM5D"
    symbols[3] = "MT-CO1"
    symbols[4] = "IGHV3-23"
    symbols[5] = "FOXJ1"
    for idx, bm in enumerate(
        ("LINC01094", "LINC01088", "IGHGP", "NIPAL3", "PRPF6", "PUF60", "SNRNP70"), start=6
    ):
        symbols[idx] = bm

    annot_df = pd.DataFrame(
        [
            {
                "GeneID": str(2000 + i),
                "Symbol": symbols[i],
                "GeneType": (
                    "ncRNA"
                    if symbols[i] in ("XIST", "LINC01094", "LINC01088")
                    else "protein-coding"
                ),
                "EnsemblGeneID": ens_ids[i],
                "Status": "active",
                "ChrAcc": (
                    "NC_012920.1"
                    if symbols[i] == "MT-CO1"
                    else ("NC_000024.10" if symbols[i] in ("DDX3Y", "KDM5D") else "NC_000001.11")
                ),
            }
            for i in range(n_genes)
        ]
    )
    annot_p = tmp_path / "annot.tsv.gz"
    annot_df.to_csv(annot_p, sep="\t", index=False, compression="gzip")

    def _encode(vec: np.ndarray) -> bytes:
        ints = np.maximum(np.round(vec).astype(int), 0)
        return "\n".join(f"{ens_ids[i]}\t{symbols[i]}\t{ints[i]}" for i in range(n_genes)).encode()

    def _counts(
        donor_idx: int,
        is_focal: bool,
        expr_sex: str,
        total_scale: float = 1.0,
        mt_high: bool = False,
    ) -> np.ndarray:
        # Distinct per-donor expression profile so unrelated donors do not exceed r >= 0.99
        donor_rng = np.random.default_rng(1000 + donor_idx)
        vec = donor_rng.uniform(10_000, 140_000, size=n_genes)
        vec *= rng.uniform(0.65, 1.35, size=n_genes)
        if is_focal:
            vec[15:25] *= 1.4
        if expr_sex == "f":
            vec[0] = 900_000.0
            vec[1] = 2.0
            vec[2] = 2.0
        else:
            vec[0] = 10.0
            vec[1] = 400_000.0
            vec[2] = 400_000.0
        vec[3] = 2_400_000.0 if mt_high else 40_000.0
        return vec * total_scale

    tar_files: dict[str, bytes] = {}
    samples_meta: list[dict[str, object]] = []
    saved_vec: dict[str, np.ndarray] = {}
    gsm_idx = 1

    for d_i in range(1, n_donors + 1):
        donor = f"MS{d_i:02d}"
        reported_sex = "f" if d_i % 2 == 0 else "m"
        expr_sex = (
            ("f" if reported_sex == "m" else "m") if donor == sex_swap_donor else reported_sex
        )
        for state, ltype in (("PLWM", "PLWM"), ("Focal_Lesion", "2.3")):
            gsm = f"GSM9100{gsm_idx:02d}"
            batch = (
                "105379-002" if (donor == cross_batch_donor and state == "PLWM") else "105379-001"
            )
            gs_id = f"{batch}-{gsm_idx:03d}"
            gsm_idx += 1
            total_scale = (
                0.52 if (include_borderline_2m_3m and d_i == 1 and state == "PLWM") else 1.0
            )
            mt_high = include_high_mt_sample and d_i == 2 and state == "Focal_Lesion"
            vec = _counts(
                d_i, state == "Focal_Lesion", expr_sex, total_scale=total_scale, mt_high=mt_high
            )
            if duplicate_pair and (donor, state) == (duplicate_pair[0], "PLWM"):
                saved_vec["dup_src"] = vec.copy()
            if duplicate_pair and (donor, state) == (duplicate_pair[1], "PLWM"):
                vec = saved_vec["dup_src"].copy()
            tar_files[f"{gsm}_{gs_id}.count.txt.gz"] = _encode(vec)
            rqn = 7.5 - (rqn_drop_in_focal if state == "Focal_Lesion" else 0.0)
            samples_meta.append(
                {
                    "gsm_accession": gsm,
                    "source_gs_id": gs_id,
                    "inferred_genomescan_batch": batch,
                    "source_unifying_code": f"ID - {gsm_idx:03d}",
                    "source_donor_id": donor,
                    "source_tissue_block_id": f"NHB{d_i:02d}",
                    "canonical_diagnosis": "MS",
                    "canonical_tissue_state": state,
                    "canonical_lesion_stage": "AL_foamy"
                    if state == "Focal_Lesion"
                    else "none_plwm",
                    "source_lesion_type_9": ltype,
                    "source_microglia_morphology": "foamy" if state == "Focal_Lesion" else "",
                    "source_ventricle_flag": 0,
                    "source_sex": reported_sex,
                    "source_age_years": 50 + d_i,
                    "source_rqn": rqn,
                    "source_rna_conc_ng_ul": 15.0,
                    "sra_total_spots": 30_000_000,
                    "donor_cross_batch_split_flag": str(donor == cross_batch_donor).lower(),
                }
            )

    if include_low_depth_sample:
        gsm = f"GSM9100{gsm_idx:02d}"
        gs_id = f"105379-001-{gsm_idx:03d}"
        tar_files[f"{gsm}_{gs_id}.count.txt.gz"] = _encode(_counts(1, True, "m", total_scale=0.1))
        samples_meta.append(
            {
                "gsm_accession": gsm,
                "source_gs_id": gs_id,
                "inferred_genomescan_batch": "105379-001",
                "source_unifying_code": "ID - 901",
                "source_donor_id": "MS01",
                "source_tissue_block_id": "NHB01",
                "canonical_diagnosis": "MS",
                "canonical_tissue_state": "Focal_Lesion",
                "canonical_lesion_stage": "IL",
                "source_lesion_type_9": "4",
                "source_microglia_morphology": "",
                "source_ventricle_flag": 0,
                "source_sex": "m",
                "source_age_years": 51,
                "source_rqn": 6.0,
                "source_rna_conc_ng_ul": 0.4,
                "sra_total_spots": 30_000_000,
                "donor_cross_batch_split_flag": "false",
            }
        )

    tar_p = tmp_path / "cohort.tar"
    _write_tar_with_gz(tar_p, tar_files)
    inv_p = tmp_path / "inv.csv"
    pd.DataFrame(samples_meta).to_csv(inv_p, index=False)

    msig_dir = tmp_path / "msigdb"
    msig_dir.mkdir()
    (msig_dir / "h.all.v2026.2.Hs.entrez.gmt").write_text(
        "SYN_SET\tdesc\t" + "\t".join(str(2000 + i) for i in range(15, 25)) + "\n", encoding="utf-8"
    )
    prog_p = tmp_path / "programs.json"
    prog_p.write_text(
        json.dumps(
            {
                "P01_test": {
                    "program_label": "Test",
                    "bio010_direction": "Up",
                    "genes": [
                        {"symbol": symbols[i], "ensembl_gene_id": ens_ids[i]} for i in range(15, 25)
                    ],
                }
            }
        ),
        encoding="utf-8",
    )
    return tar_p, inv_p, annot_p, msig_dir, prog_p


def test_resolve_phase1_authorization_all_statuses() -> None:
    p_pass = resolve_phase1_authorization([])
    assert p_pass["overall_phase1_status"] == "PASS"
    assert p_pass["de_enrichment_allowed"] is True
    assert p_pass["decision"] == "AUTHORIZED"
    assert p_pass["override_mechanism"] == "none_implemented"

    p_warn = resolve_phase1_authorization([_make_warning("W1", "gate2", "warning", "minor")])
    assert p_warn["overall_phase1_status"] == "PASS_WITH_WARNINGS"
    assert p_warn["de_enrichment_allowed"] is True
    assert p_warn["decision"] == "AUTHORIZED_WITH_DISCLOSED_WARNINGS"

    p_exp = resolve_phase1_authorization(
        [
            _make_warning("W1", "gate2", "warning", "minor"),
            _make_warning("E1", "gate4", "exploratory_flag", "rqn imbalance"),
        ]
    )
    assert p_exp["overall_phase1_status"] == "EXPLORATORY_FLAG"
    assert p_exp["de_enrichment_allowed"] is True
    assert p_exp["decision"] == "AUTHORIZED_EXPLORATORY_ONLY"

    p_blk = resolve_phase1_authorization(
        [
            _make_warning("E1", "gate4", "exploratory_flag", "rqn imbalance"),
            _make_warning("B1", "gate3", "blocking", "sex swap"),
        ]
    )
    assert p_blk["overall_phase1_status"] == "BLOCKED"
    assert p_blk["de_enrichment_allowed"] is False
    assert p_blk["decision"] == "NOT_AUTHORIZED"
    assert p_blk["blocking_reason_codes"] == ["B1"]


def test_phase1_normal_passing_data(tmp_path: Path) -> None:
    tar_p, inv_p, annot_p, _, _ = _build_synthetic_cohort(tmp_path)
    parsed = parse_htseq_tar_and_reconcile(tar_p, pd.read_csv(inv_p))
    feat_df, _ = build_feature_annotation_table(
        parsed.counts_df.index.tolist(), annot_p, author_symbols=parsed.author_symbols
    )
    _, gates = run_phase1_verification_gates(parsed, feat_df)
    assert gates["gates"]["gate1_library_size_rrna"]["status"] == "PASS"
    assert gates["gates"]["gate2_chemistry_biotype"]["status"] == "PASS_WITH_WARNINGS"
    assert gates["gates"]["gate3_sex_concordance"]["status"] == "PASS"
    assert gates["gates"]["gate4_duplicates_batch_ventricle"]["status"] == "PASS"
    assert gates["overall_phase1_status"] == "PASS_WITH_WARNINGS"
    assert gates["de_enrichment_allowed"] is True
    g2_codes = {w["code"] for w in gates["gates"]["gate2_chemistry_biotype"]["warnings"]}
    assert g2_codes == {"CHEMISTRY_RRNA_DEPLETION_UNKNOWN", "HTSEQ_STRANDEDNESS_UNKNOWN"}


def test_phase1_blocks_on_sex_discordance(tmp_path: Path) -> None:
    tar_p, inv_p, annot_p, msig_dir, prog_p = _build_synthetic_cohort(
        tmp_path, sex_swap_donor="MS01"
    )
    parsed = parse_htseq_tar_and_reconcile(tar_p, pd.read_csv(inv_p))
    feat_df, _ = build_feature_annotation_table(
        parsed.counts_df.index.tolist(), annot_p, author_symbols=parsed.author_symbols
    )
    _, gates = run_phase1_verification_gates(parsed, feat_df)
    assert gates["gates"]["gate3_sex_concordance"]["status"] == "BLOCKED"
    assert gates["overall_phase1_status"] == "BLOCKED"
    assert gates["de_enrichment_allowed"] is False
    assert "SEX_DISCORDANCE" in gates["authorization"]["blocking_reason_codes"]

    out_dir = tmp_path / "out_sex_block"
    res = run_bio015_pipeline(
        project_root=Path(__file__).resolve().parents[1],
        mode="full",
        input_tar=tar_p,
        inventory_csv=inv_p,
        annot_path=annot_p,
        msigdb_dir=msig_dir,
        locked_programs_json=prog_p,
        output_dir=out_dir,
        write_project_spec=False,
    )
    m = res["manifest"]
    assert m["stages_executed"]["differential_expression"] is False
    assert m["phase1_gates"]["overall_phase1_status"] == "BLOCKED"
    assert any(w["code"] == "SEX_DISCORDANCE" for w in m["warnings"])
    assert "SEX_DISCORDANCE" in Path(res["report_path"]).read_text(encoding="utf-8")


def test_phase1_blocks_on_cross_donor_near_duplicate(tmp_path: Path) -> None:
    tar_p, inv_p, annot_p, _, _ = _build_synthetic_cohort(tmp_path, duplicate_pair=("MS01", "MS03"))
    parsed = parse_htseq_tar_and_reconcile(tar_p, pd.read_csv(inv_p))
    feat_df, _ = build_feature_annotation_table(
        parsed.counts_df.index.tolist(), annot_p, author_symbols=parsed.author_symbols
    )
    _, gates = run_phase1_verification_gates(parsed, feat_df)
    assert gates["gates"]["gate4_duplicates_batch_ventricle"]["status"] == "BLOCKED"
    assert gates["overall_phase1_status"] == "BLOCKED"
    assert gates["de_enrichment_allowed"] is False
    assert "CROSS_DONOR_NEAR_DUPLICATE" in gates["authorization"]["blocking_reason_codes"]


def test_phase1_scientific_warnings_do_not_block_exploratory(tmp_path: Path) -> None:
    tar_p, inv_p, annot_p, _, _ = _build_synthetic_cohort(
        tmp_path,
        n_donors=8,
        rqn_drop_in_focal=1.2,
        include_low_depth_sample=True,
        include_borderline_2m_3m=True,
        include_high_mt_sample=True,
        cross_batch_donor="MS05",
    )
    parsed = parse_htseq_tar_and_reconcile(tar_p, pd.read_csv(inv_p))
    feat_df, _ = build_feature_annotation_table(
        parsed.counts_df.index.tolist(), annot_p, author_symbols=parsed.author_symbols
    )
    _, gates = run_phase1_verification_gates(parsed, feat_df)
    assert gates["overall_phase1_status"] == "EXPLORATORY_FLAG"
    assert gates["de_enrichment_allowed"] is True
    assert gates["authorization"]["decision"] == "AUTHORIZED_EXPLORATORY_ONLY"
    codes = {w["code"] for w in gates["warnings"]}
    for expected in (
        "LIB_LT_2M",
        "LIB_BORDERLINE_2M_3M",
        "CHEMISTRY_RRNA_DEPLETION_UNKNOWN",
        "HTSEQ_STRANDEDNESS_UNKNOWN",
        "MT_PCT_GT_25",
        "CROSS_BATCH_DONORS",
        "PRIMARY_WITHIN_DONOR_BATCH_CONFOUNDING",
        "PRIMARY_WITHIN_DONOR_RQN_IMBALANCE",
    ):
        assert expected in codes, f"Missing expected warning code: {expected}"
