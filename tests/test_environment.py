"""Automated environment integrity and synthetic smoke tests for BioDiscovery."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import anndata as ad
import matplotlib
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import scanpy as sc
from pydantic import BaseModel, Field
from scipy import stats

from biodiscovery.environment import (
    REQUIRED_PACKAGES,
    find_project_root,
    find_rscript,
    format_report,
    inspect_python_environment,
)

matplotlib.use("Agg")
import matplotlib.pyplot as plt


class SyntheticManifest(BaseModel):
    """Minimal synthetic manifest schema to verify Pydantic v2 validation."""

    run_id: str
    n_samples: int = Field(gt=0)
    tags: list[str]


def test_python_environment_report_healthy() -> None:
    """Verify execution inside project .venv and all required packages isolated to .venv."""
    report = inspect_python_environment()
    assert report.in_expected_venv, format_report(report)
    assert report.python_version.startswith("3.12."), report.python_version
    assert report.healthy, format_report(report)

    found_names = {pkg.name for pkg in report.packages}
    assert found_names == set(REQUIRED_PACKAGES)
    for pkg in report.packages:
        assert pkg.imported, f"Failed to import {pkg.name}: {pkg.error}"
        assert pkg.in_project_venv, f"{pkg.name} resolved outside .venv: {pkg.origin}"
        assert pkg.version is not None


def test_environment_report_fails_on_missing_package() -> None:
    """Verify diagnostic check flags missing required dependencies as unhealthy."""
    report = inspect_python_environment(required_packages=("nonexistent_biodiscovery_pkg_xyz",))
    assert not report.healthy
    assert len(report.packages) == 1
    assert not report.packages[0].imported


def test_pydantic_and_json_manifest_roundtrip(tmp_path: Path) -> None:
    """Verify Pydantic v2 serialization and JSON metadata round-trip."""
    manifest = SyntheticManifest(
        run_id="synthetic_env_check_001",
        n_samples=6,
        tags=["synthetic", "env_test"],
    )
    out_file = tmp_path / "manifest.json"
    out_file.write_text(manifest.model_dump_json(indent=2), encoding="utf-8")

    reloaded_raw = json.loads(out_file.read_text(encoding="utf-8"))
    reloaded = SyntheticManifest.model_validate(reloaded_raw)
    assert reloaded == manifest


def test_parquet_roundtrip_types(tmp_path: Path) -> None:
    """Verify Parquet round-trip preserves core tabular types used in metadata/count interchange."""
    df = pd.DataFrame(
        {
            "feature_id": ["SYNTH_G1", "SYNTH_G2", "SYNTH_G3"],
            "donor_id": ["SYNTH_D1", "SYNTH_D1", "SYNTH_D2"],
            "raw_count": pd.Series([12, 0, 450], dtype="int64"),
            "metric_value": pd.Series([1.25, np.nan, -0.5], dtype="float64"),
            "included": pd.Series([True, False, True], dtype="bool"),
        }
    )
    parquet_path = tmp_path / "synthetic_counts.parquet"
    table = pa.Table.from_pandas(df, preserve_index=False)
    pq.write_table(table, parquet_path)

    reloaded = pq.read_table(parquet_path).to_pandas()
    pd.testing.assert_frame_equal(df, reloaded)


def test_scientific_libraries_smoke(tmp_path: Path) -> None:
    """Minimal smoke test across NumPy, SciPy, AnnData, Scanpy, and headless Matplotlib."""
    rng = np.random.default_rng(42)
    counts = rng.poisson(lam=5.0, size=(12, 8)).astype(np.float32)

    # SciPy smoke check on synthetic arrays
    stat_res = stats.mannwhitneyu(counts[:6, 0], counts[6:, 0])
    assert np.isfinite(stat_res.statistic)
    assert 0.0 <= stat_res.pvalue <= 1.0

    # AnnData + Scanpy smoke check on synthetic matrix
    adata = ad.AnnData(
        X=counts,
        obs=pd.DataFrame(
            {"synthetic_group": ["A"] * 6 + ["B"] * 6},
            index=[f"S{i}" for i in range(12)],
        ),
        var=pd.DataFrame(index=[f"G{j}" for j in range(8)]),
    )
    sc.pp.calculate_qc_metrics(adata, percent_top=None, inplace=True)
    assert "total_counts" in adata.obs.columns
    h5ad_path = tmp_path / "synthetic.h5ad"
    adata.write_h5ad(h5ad_path)
    reloaded = ad.read_h5ad(h5ad_path)
    assert reloaded.shape == (12, 8)

    # Headless Matplotlib smoke check
    fig, ax = plt.subplots()
    ax.plot([0, 1], [0, 1])
    png_path = tmp_path / "synthetic_plot.png"
    fig.savefig(png_path)
    plt.close(fig)
    assert png_path.is_file() and png_path.stat().st_size > 0


def test_python_r_parquet_interoperability(tmp_path: Path) -> None:
    """Verify bidirectional Python -> R (arrow) -> Python Parquet round-trip on synthetic data."""
    rscript = find_rscript()
    assert rscript is not None, (
        "Rscript executable not found on PATH or standard install locations."
    )

    project_root = find_project_root()
    analysis_dir = project_root / "analysis"
    interop_script = analysis_dir / "scripts" / "parquet_interop.R"
    assert interop_script.is_file()

    input_df = pd.DataFrame(
        {
            "feature_id": ["SYNTH_G1", "SYNTH_G2", "SYNTH_G3"],
            "donor_id": ["SYNTH_D1", "SYNTH_D1", "SYNTH_D2"],
            "raw_count": pd.Series([12, 0, 450], dtype="int64"),
            "metric_value": pd.Series([1.25, np.nan, -0.5], dtype="float64"),
            "included": pd.Series([True, False, True], dtype="bool"),
        }
    )
    in_parquet = tmp_path / "py_to_r.parquet"
    out_parquet = tmp_path / "r_to_py.parquet"
    pq.write_table(pa.Table.from_pandas(input_df, preserve_index=False), in_parquet)

    proc = subprocess.run(
        [str(rscript), str(interop_script), str(in_parquet), str(out_parquet)],
        cwd=analysis_dir,
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, (
        f"R interop failed:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
    )
    assert out_parquet.is_file()

    out_table = pq.read_table(out_parquet)
    out_df = out_table.to_pandas()

    assert list(out_df.columns) == [*input_df.columns, "r_verified_row"]
    assert out_df["feature_id"].tolist() == input_df["feature_id"].tolist()
    assert out_df["donor_id"].tolist() == input_df["donor_id"].tolist()
    assert out_df["raw_count"].astype("int64").tolist() == input_df["raw_count"].tolist()
    assert out_df["included"].tolist() == input_df["included"].tolist()
    assert np.isnan(out_df.loc[1, "metric_value"])
    assert np.allclose(
        out_df.loc[[0, 2], "metric_value"].to_numpy(),
        input_df.loc[[0, 2], "metric_value"].to_numpy(),
    )
    assert out_df["r_verified_row"].tolist() == [1, 2, 3]
    # Documented type detail: R arrow reads small int64 columns into 32-bit R integer by default.
    assert pa.types.is_integer(out_table.schema.field("raw_count").type)
    assert pa.types.is_floating(out_table.schema.field("metric_value").type)
    assert pa.types.is_boolean(out_table.schema.field("included").type)
