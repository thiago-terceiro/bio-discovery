"""Offline synthetic tests for controlled dataset acquisition, integrity, and validation."""

from __future__ import annotations

import gzip
import hashlib
import io
import tarfile
import zipfile
from pathlib import Path

import httpx
import pytest

from biodiscovery.acquisition import (
    AcquisitionError,
    AcquisitionManifest,
    ExistingRawFileError,
    IncompleteDownloadError,
    SourceFileSpec,
    acquire_dataset,
    compute_sha256,
    download_file_streamed,
    inspect_archive_integrity,
    verify_manifest,
)
from biodiscovery.gse138614 import (
    assess_metadata_consistency,
    parse_geo_family_soft,
    parse_geo_series_matrix,
    validate_count_matrix_file,
)


def _gzip_bytes(payload: bytes, filename: str = "synthetic.tsv") -> bytes:
    buf = io.BytesIO()
    with gzip.GzipFile(filename=filename, mode="wb", fileobj=buf, mtime=0) as gz:
        gz.write(payload)
    return buf.getvalue()


def _make_spec(
    filename: str = "synth_counts.tsv.gz",
    *,
    url: str = "https://example.test/files/synth_counts.tsv.gz",
    expected_size: int | None = None,
    published_checksum: str | None = None,
    published_alg: str | None = None,
) -> SourceFileSpec:
    return SourceFileSpec(
        accession="GSE000001",
        source_repository="Synthetic Test Mirror",
        original_filename=filename,
        description="Synthetic count matrix fixture",
        file_format="gzipped TSV",
        source_url=url,
        intended_relative_path=f"data/raw/geo/GSE000001/original/{filename}",
        expected_role="synthetic_fixture",
        essential=True,
        expected_size_bytes=expected_size,
        published_checksum=published_checksum,
        published_checksum_algorithm=published_alg,  # type: ignore[arg-type]
    )


def test_streamed_download_manifest_and_offline_verification(tmp_path: Path) -> None:
    """Verify streamed download, SHA-256, gzip integrity, manifest JSON, and re-verification."""
    raw_text = b"GeneID\tGSM1\tGSM2\n101\t10\t20\n102\t0\t5\n"
    gz_payload = _gzip_bytes(raw_text, filename="synth_counts.tsv")
    expected_sha = hashlib.sha256(gz_payload).hexdigest()

    def handler(request: httpx.Request) -> httpx.Response:
        return httpx.Response(
            200,
            content=gz_payload,
            headers={
                "Content-Length": str(len(gz_payload)),
                "Content-Type": "application/x-gzip",
                "Last-Modified": "Mon, 01 Jan 2024 00:00:00 GMT",
                "ETag": '"synth-etag-001"',
            },
        )

    spec = _make_spec(
        expected_size=len(gz_payload),
        published_checksum=expected_sha,
        published_alg="sha256",
    )
    manifest_rel = "data/raw/geo/GSE000001/acquisition-manifest.json"
    with httpx.Client(transport=httpx.MockTransport(handler)) as client:
        manifest = acquire_dataset(
            dataset_accession="GSE000001",
            specs=[spec],
            project_root=tmp_path,
            manifest_relative_path=manifest_rel,
            client=client,
        )

    assert not manifest.dry_run
    assert len(manifest.files) == 1
    rec = manifest.files[0]
    assert rec.acquisition_status == "acquired"
    assert rec.http_status == 200
    assert rec.file_size_bytes == len(gz_payload)
    assert rec.size_matches_source is True
    assert rec.sha256 == expected_sha
    assert rec.published_checksum_status == "verified"
    assert rec.archive_integrity is not None
    assert rec.archive_integrity.archive_type == "gzip"
    assert rec.archive_integrity.valid is True
    assert rec.archive_integrity.decompressed_size_bytes == len(raw_text)
    assert rec.archive_integrity.members[0].name == "synth_counts.tsv"
    assert rec.local_relative_path == "data/raw/geo/GSE000001/original/synth_counts.tsv.gz"

    # Verify manifest JSON round-trip and offline verification
    manifest_file = tmp_path / manifest_rel
    assert manifest_file.is_file()
    reloaded = AcquisitionManifest.model_validate_json(manifest_file.read_text(encoding="utf-8"))
    assert reloaded == manifest

    verify_ok = verify_manifest(manifest_rel, project_root=tmp_path)
    assert verify_ok.valid is True
    assert verify_ok.files_passed == 1

    # Tamper with raw file -> offline verification must fail
    raw_file = tmp_path / rec.local_relative_path
    raw_file.write_bytes(gz_payload[:-1] + bytes([gz_payload[-1] ^ 0xFF]))
    verify_bad = verify_manifest(manifest_rel, project_root=tmp_path)
    assert verify_bad.valid is False
    assert any("SHA-256 mismatch" in issue.reason for issue in verify_bad.issues)


def test_interrupted_and_truncated_download_rejected(tmp_path: Path) -> None:
    """Interrupted or Content-Length-mismatched downloads must fail cleanly without finalizing."""
    partial = _gzip_bytes(b"GeneID\tS1\n1\t5\n")[:15]

    def truncated_handler(request: httpx.Request) -> httpx.Response:
        return httpx.Response(
            200,
            content=partial,
            headers={"Content-Length": str(len(partial) + 100)},
        )

    spec = _make_spec(expected_size=None)
    with (
        httpx.Client(transport=httpx.MockTransport(truncated_handler)) as client,
        pytest.raises(IncompleteDownloadError, match="Incomplete download"),
    ):
        download_file_streamed(spec, project_root=tmp_path, client=client)

    assert not (tmp_path / spec.intended_relative_path).exists()
    staging_dir = tmp_path / "data/raw/geo/GSE000001/.tmp_downloads"
    assert not list(staging_dir.glob("*.part")) if staging_dir.exists() else True

    class FailingStream(httpx.SyncByteStream):
        def __iter__(self):
            yield b"partial-bytes"
            raise httpx.ReadError("simulated mid-stream disconnect")

    def disconnect_handler(request: httpx.Request) -> httpx.Response:
        return httpx.Response(200, stream=FailingStream())

    with (
        httpx.Client(transport=httpx.MockTransport(disconnect_handler)) as client,
        pytest.raises(httpx.ReadError),
    ):
        download_file_streamed(spec, project_root=tmp_path, client=client)

    assert not (tmp_path / spec.intended_relative_path).exists()
    assert not list(staging_dir.glob("*.part")) if staging_dir.exists() else True


def test_existing_raw_file_protection_and_skip_existing(tmp_path: Path) -> None:
    """Existing raw files must never be overwritten; skip_existing verifies them read-only."""
    gz_payload = _gzip_bytes(b"GeneID\tS1\n1\t42\n")
    spec = _make_spec(expected_size=len(gz_payload))
    dest = tmp_path / spec.intended_relative_path
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_bytes(gz_payload)

    calls = 0

    def handler(request: httpx.Request) -> httpx.Response:
        nonlocal calls
        calls += 1
        return httpx.Response(200, content=b"should-never-be-downloaded")

    with (
        httpx.Client(transport=httpx.MockTransport(handler)) as client,
        pytest.raises(ExistingRawFileError, match="Refusing to overwrite"),
    ):
        download_file_streamed(spec, project_root=tmp_path, client=client, skip_existing=False)

    assert calls == 0
    assert dest.read_bytes() == gz_payload

    with httpx.Client(transport=httpx.MockTransport(handler)) as client:
        rec = download_file_streamed(spec, project_root=tmp_path, client=client, skip_existing=True)
    assert calls == 0
    assert rec.acquisition_status == "existing_verified"
    assert rec.sha256 == compute_sha256(dest)


def test_missing_source_metadata_handled_without_fabrication(tmp_path: Path) -> None:
    """Absent HTTP headers and absent published checksums must stay null/not_published."""
    gz_payload = _gzip_bytes(b"col1\tcol2\na\t1\n")

    class NoLengthStream(httpx.SyncByteStream):
        def __iter__(self):
            yield gz_payload

    def minimal_handler(request: httpx.Request) -> httpx.Response:
        return httpx.Response(200, stream=NoLengthStream(), headers={})

    spec = _make_spec(expected_size=None, published_checksum=None, published_alg=None)
    with httpx.Client(transport=httpx.MockTransport(minimal_handler)) as client:
        rec = download_file_streamed(spec, project_root=tmp_path, client=client)

    assert rec.content_length_bytes is None
    assert rec.last_modified is None
    assert rec.etag is None
    assert rec.published_source_checksum is None
    assert rec.published_checksum_status == "not_published_by_source"
    assert rec.size_matches_source is None
    assert len(rec.warnings) >= 2


def test_corrupt_archive_detection(tmp_path: Path) -> None:
    """Corrupt or truncated gzip, tar.gz, and zip archives must be detected."""
    # Corrupt gzip
    bad_gz = tmp_path / "corrupt.tsv.gz"
    bad_gz.write_bytes(b"\x1f\x8b\x08\x00not-valid-deflate-payload")
    gz_res = inspect_archive_integrity(bad_gz)
    assert gz_res.archive_type == "gzip"
    assert gz_res.valid is False
    assert gz_res.error is not None

    # Corrupt zip
    bad_zip = tmp_path / "corrupt.zip"
    with zipfile.ZipFile(bad_zip, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("a.txt", "hello world" * 100)
    raw_zip = bytearray(bad_zip.read_bytes())
    raw_zip[40] ^= 0xFF
    bad_zip.write_bytes(bytes(raw_zip))
    zip_res = inspect_archive_integrity(bad_zip)
    assert zip_res.archive_type == "zip"
    assert zip_res.valid is False

    # Valid tar.gz vs truncated tar.gz
    good_tgz = tmp_path / "good.tar.gz"
    with tarfile.open(good_tgz, "w:gz") as tf:
        data = b"member-content"
        info = tarfile.TarInfo(name="inner.txt")
        info.size = len(data)
        tf.addfile(info, io.BytesIO(data))
    good_res = inspect_archive_integrity(good_tgz)
    assert good_res.valid is True
    assert good_res.member_count == 1
    assert good_res.members[0].name == "inner.txt"

    trunc_tgz = tmp_path / "trunc.tar.gz"
    trunc_tgz.write_bytes(good_tgz.read_bytes()[:20])
    trunc_res = inspect_archive_integrity(trunc_tgz)
    assert trunc_res.valid is False

    # Download of corrupt gzip must fail and not finalize
    def corrupt_handler(request: httpx.Request) -> httpx.Response:
        payload = bad_gz.read_bytes()
        return httpx.Response(200, content=payload, headers={"Content-Length": str(len(payload))})

    spec = _make_spec(filename="bad.tsv.gz")
    with (
        httpx.Client(transport=httpx.MockTransport(corrupt_handler)) as client,
        pytest.raises(AcquisitionError, match="Archive integrity check failed"),
    ):
        download_file_streamed(spec, project_root=tmp_path, client=client)
    assert not (tmp_path / spec.intended_relative_path).exists()


def test_dry_run_writes_nothing_to_disk(tmp_path: Path) -> None:
    """Dry-run mode must inspect HEAD metadata without creating raw files or manifests."""

    def handler(request: httpx.Request) -> httpx.Response:
        assert request.method == "HEAD"
        return httpx.Response(
            200,
            headers={"Content-Length": "1234", "Content-Type": "application/x-gzip"},
        )

    spec = _make_spec(expected_size=1234, published_checksum="abc", published_alg="sha256")
    manifest_rel = "data/raw/geo/GSE000001/acquisition-manifest.json"
    with httpx.Client(transport=httpx.MockTransport(handler)) as client:
        manifest = acquire_dataset(
            dataset_accession="GSE000001",
            specs=[spec],
            project_root=tmp_path,
            manifest_relative_path=manifest_rel,
            dry_run=True,
            client=client,
        )

    assert manifest.dry_run is True
    assert manifest.files[0].acquisition_status == "dry_run"
    assert manifest.files[0].http_status == 200
    assert manifest.files[0].content_length_bytes == 1234
    assert manifest.files[0].published_checksum_status == "not_checked_dry_run"
    assert not (tmp_path / manifest_rel).exists()
    assert not (tmp_path / spec.intended_relative_path).exists()


def test_count_matrix_structural_validation_cases(tmp_path: Path) -> None:
    """Validate integer counts, normalized floats, duplicates, zero rows/cols, and R headers."""
    # Case 1: Clean raw integer count matrix with PAR_Y ID and 1 zero row + 1 zero col
    clean_gz = tmp_path / "clean_counts.txt.gz"
    clean_text = (
        "\tG58-1\tG58-2\tG58-3\n"
        "ENSG00000000003.14\t10\t0\t5\n"
        "ENSG00000182378.13_PAR_Y\t0\t0\t0\n"
        "ENSG00000000005.5\t4\t0\t9\n"
    )
    clean_gz.write_bytes(_gzip_bytes(clean_text.encode("utf-8")))
    rep = validate_count_matrix_file(clean_gz, relative_path="synthetic/clean_counts.txt.gz")
    assert rep.header_style == "standard_with_gene_header"
    assert rep.n_gene_rows == 3
    assert rep.n_sample_columns == 3
    assert rep.gene_id_pattern_summary == {
        "ensembl_human_ENSG": 2,
        "ensembl_human_ENSG_PAR_Y": 1,
    }
    assert rep.all_non_negative_integers is True
    assert rep.representation_assessment == "raw_non_negative_integer_counts"
    assert rep.n_zero_count_rows == 1
    assert rep.n_zero_count_columns == 1
    assert rep.lowest_depth_samples[0].sample_id == "G58-2"

    # Case 2: R write.table implicit-rowname header with normalized floats, NA, duplicates
    messy = tmp_path / "messy.tsv"
    messy.write_text(
        "S1\tS1\nG1\t1.5\tNA\nG1\t-2.0\t3.0\n",
        encoding="utf-8",
    )
    messy_rep = validate_count_matrix_file(messy)
    assert messy_rep.header_style == "r_write_table_implicit_rowname"
    assert messy_rep.n_duplicate_gene_ids == 1
    assert messy_rep.n_duplicate_sample_ids == 1
    assert messy_rep.n_missing_values == 1
    assert messy_rep.n_negative_values == 1
    assert messy_rep.n_non_integer_values == 1
    assert messy_rep.all_non_negative_integers is False
    assert messy_rep.representation_assessment == "contains_negative_values"


def test_metadata_consistency_preserves_inferred_vs_confirmed_status(tmp_path: Path) -> None:
    """Verify GEO SOFT/series_matrix parsing and strict separation of inferred vs confirmed maps."""
    soft_text = (
        "^SAMPLE = GSM1\n"
        "!Sample_title = C2_Sample_1\n"
        "!Sample_characteristics_ch1 = individual: C2\n"
        "!Sample_characteristics_ch1 = diagnosis: Control\n"
        "!Sample_characteristics_ch1 = lesion type: White matter (WM)\n"
        "!Sample_relation = BioSample: https://www.ncbi.nlm.nih.gov/biosample/SAMN1\n"
        "!Sample_relation = SRA: https://www.ncbi.nlm.nih.gov/sra?term=SRX1\n"
        "^SAMPLE = GSM2\n"
        "!Sample_title = MS5_Sample_94\n"
        "!Sample_characteristics_ch1 = individual: MS5\n"
        "!Sample_characteristics_ch1 = diagnosis: Multiple sclerosis\n"
        "!Sample_characteristics_ch1 = lesion type: Normal appearing white matter (NAWM)\n"
        "!Sample_relation = BioSample: https://www.ncbi.nlm.nih.gov/biosample/SAMN2\n"
        "!Sample_relation = SRA: https://www.ncbi.nlm.nih.gov/sra?term=SRX2\n"
    )
    series_text = (
        '!Sample_geo_accession\t"GSM1"\t"GSM2"\n'
        '!Sample_title\t"C2_Sample_1"\t"MS5_Sample_94"\n'
        '!Sample_characteristics_ch1\t"individual: C2"\t"individual: MS5"\n'
        '!Sample_characteristics_ch1\t"diagnosis: Control"\t"diagnosis: Multiple sclerosis"\n'
        '!Sample_characteristics_ch1\t"lesion type: White matter (WM)"\t'
        '"lesion type: Normal appearing white matter (NAWM)"\n'
        '!Sample_relation\t"BioSample: https://www.ncbi.nlm.nih.gov/biosample/SAMN1"\t'
        '"BioSample: https://www.ncbi.nlm.nih.gov/biosample/SAMN2"\n'
        '!Sample_relation\t"SRA: https://www.ncbi.nlm.nih.gov/sra?term=SRX1"\t'
        '"SRA: https://www.ncbi.nlm.nih.gov/sra?term=SRX2"\n'
    )
    inv_csv = (
        "sample_index,gsm_accession,sample_title,geo_donor_id,diagnosis_geo,lesion_type_geo,"
        "lesion_code,biosample_accession,sra_experiment,sra_run,sra_total_spots,"
        "donor_paired_focal_and_nawm,ukmstb_bank_id,bank_id_mapping_basis,qc_flag\n"
        "1,GSM1,C2_Sample_1,C2,Control,White matter (WM),WM,SAMN1,SRX1,SRR1,1000,false,"
        "C36,order_inferred_ambiguous_with_C48,\n"
        "94,GSM2,MS5_Sample_94,MS5,Multiple sclerosis,Normal appearing white matter (NAWM),"
        "NAWM,SAMN2,SRX2,SRR2,2000,true,MS528,unambiguous_table_join,\n"
    )
    soft_path = tmp_path / "synth_family.soft.gz"
    series_path = tmp_path / "synth_series_matrix.txt.gz"
    inv_path = tmp_path / "synth_inventory.csv"
    soft_path.write_bytes(_gzip_bytes(soft_text.encode("utf-8")))
    series_path.write_bytes(_gzip_bytes(series_text.encode("utf-8")))
    inv_path.write_text(inv_csv, encoding="utf-8")

    soft_recs = parse_geo_family_soft(soft_path)
    series_recs = parse_geo_series_matrix(series_path)
    assert soft_recs == series_recs

    report = assess_metadata_consistency(
        inventory_path=inv_path,
        soft_records=soft_recs,
        series_matrix_records=series_recs,
        author_matrix_columns=["G58-1", "G58-94"],
        ncbi_matrix_columns=["GSM1"],
        inventory_relative_path="synthetic/synth_inventory.csv",
    )

    assert report.soft_vs_series_matrix_exact_match is True
    assert report.gsm_set_exact_match is True
    assert report.sample_title_exact_match is True
    assert report.author_matrix_column_match_mode == "order_inferred_g58_index_1_to_98"
    assert report.ncbi_matrix_gsm_set_exact_match is False
    assert report.ncbi_matrix_missing_inventory_gsms == ["GSM2"]
    assert report.batch_preservation.sample_1_to_63_count == 1
    assert report.batch_preservation.sample_64_to_98_count == 1
    assert report.batch_preservation.ms5_sample_94_present is True
    assert any("C2->C36" in item for item in report.mapping_classification.order_inferred)
    assert any("G58-1..G58-98" in item for item in report.mapping_classification.order_inferred)
    assert len(report.discrepancies) == 2
