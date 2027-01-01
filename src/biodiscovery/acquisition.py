"""Controlled, auditable raw-data acquisition and cryptographic integrity verification."""

from __future__ import annotations

import gzip
import hashlib
import os
import platform
import struct
import tarfile
import zipfile
from datetime import UTC, datetime
from pathlib import Path
from typing import Literal

import httpx
from pydantic import BaseModel, Field

from biodiscovery import __version__

CHUNK_SIZE_BYTES = 65_536
MANIFEST_SCHEMA_VERSION = "1.0.0"


class AcquisitionError(RuntimeError):
    """Base error for controlled dataset acquisition failures."""


class ExistingRawFileError(AcquisitionError):
    """Raised when an acquisition target already exists and overwriting is forbidden."""


class IncompleteDownloadError(AcquisitionError):
    """Raised when a streamed download is empty, truncated, or mismatched in byte length."""


class SourceFileSpec(BaseModel):
    """Specification of a single official source file selected for acquisition."""

    accession: str
    source_repository: str
    original_filename: str
    description: str
    file_format: str
    source_url: str
    intended_relative_path: str
    expected_role: str
    essential: bool = True
    expected_size_bytes: int | None = None
    published_checksum: str | None = None
    published_checksum_algorithm: Literal["sha256", "md5"] | None = None


class ArchiveMemberInfo(BaseModel):
    """Metadata for a single member inside a compressed archive."""

    name: str
    size_bytes: int | None = None
    compressed_size_bytes: int | None = None


class ArchiveIntegrityResult(BaseModel):
    """Archive inspection and decompression integrity check result."""

    archive_type: Literal["gzip", "tar", "tar.gz", "zip", "uncompressed"]
    valid: bool
    decompressed_size_bytes: int | None = None
    member_count: int = 0
    members: list[ArchiveMemberInfo] = Field(default_factory=list)
    error: str | None = None


class AcquiredFileRecord(BaseModel):
    """Complete provenance and integrity record for one acquired or planned file."""

    dataset_accession: str
    source_repository: str
    original_filename: str
    description: str
    file_format: str
    expected_role: str
    essential: bool
    source_url: str
    acquired_at_utc: str | None = None
    local_relative_path: str
    file_size_bytes: int | None = None
    expected_size_bytes: int | None = None
    content_length_bytes: int | None = None
    size_matches_source: bool | None = None
    sha256: str | None = None
    published_source_checksum: str | None = None
    published_checksum_algorithm: Literal["sha256", "md5"] | None = None
    published_checksum_status: Literal[
        "verified",
        "mismatch",
        "not_published_by_source",
        "not_checked_dry_run",
    ]
    http_status: int | None = None
    content_type: str | None = None
    last_modified: str | None = None
    etag: str | None = None
    archive_integrity: ArchiveIntegrityResult | None = None
    acquisition_status: Literal["acquired", "existing_verified", "dry_run", "failed"]
    warnings: list[str] = Field(default_factory=list)


class AcquisitionManifest(BaseModel):
    """Machine-readable dataset acquisition manifest suitable for downstream provenance."""

    schema_version: str = MANIFEST_SCHEMA_VERSION
    dataset_accession: str
    generated_at_utc: str
    acquisition_software_version: str
    python_version: str
    httpx_version: str
    dry_run: bool = False
    files: list[AcquiredFileRecord] = Field(default_factory=list)
    notes: list[str] = Field(default_factory=list)


class ManifestVerificationIssue(BaseModel):
    """A single verification failure detected when re-checking a manifest on disk."""

    local_relative_path: str
    reason: str


class ManifestVerificationReport(BaseModel):
    """Summary of offline cryptographic and archive re-verification against a manifest."""

    manifest_relative_path: str
    dataset_accession: str
    verified_at_utc: str
    files_checked: int
    files_passed: int
    valid: bool
    issues: list[ManifestVerificationIssue] = Field(default_factory=list)


def utc_now_iso() -> str:
    """Return current UTC timestamp formatted as ISO-8601 with trailing Z."""
    return datetime.now(UTC).replace(microsecond=0).isoformat().replace("+00:00", "Z")


def compute_hash(path: Path, algorithm: Literal["sha256", "md5"] = "sha256") -> str:
    """Compute a lowercase hexadecimal digest by streaming a file in chunks."""
    hasher = hashlib.new(algorithm)
    with path.open("rb") as fh:
        while chunk := fh.read(CHUNK_SIZE_BYTES):
            hasher.update(chunk)
    return hasher.hexdigest()


def compute_sha256(path: Path) -> str:
    """Compute SHA-256 hex digest of a file via streaming reads."""
    return compute_hash(path, algorithm="sha256")


def _read_gzip_header_filename(path: Path) -> str | None:
    """Parse optional FNAME field from a standard RFC 1952 gzip header."""
    with path.open("rb") as fh:
        header = fh.read(10)
        if len(header) < 10 or header[0:2] != b"\x1f\x8b":
            return None
        flags = header[3]
        if flags & 0x04:  # FEXTRA
            xlen_bytes = fh.read(2)
            if len(xlen_bytes) < 2:
                return None
            xlen = struct.unpack("<H", xlen_bytes)[0]
            fh.seek(xlen, os.SEEK_CUR)
        if flags & 0x08:  # FNAME (zero-terminated Latin-1 string)
            name_bytes = bytearray()
            while True:
                byte = fh.read(1)
                if not byte or byte == b"\x00":
                    break
                name_bytes.extend(byte)
                if len(name_bytes) > 1024:
                    break
            return name_bytes.decode("latin-1", errors="replace") or None
    return None


def inspect_archive_integrity(
    path: Path,
    expected_filename: str | None = None,
) -> ArchiveIntegrityResult:
    """Verify compressed archive integrity and record member metadata without extracting."""
    effective_name = expected_filename or path.name
    lower_name = effective_name.lower()

    if lower_name.endswith(".tar") and not lower_name.endswith(".tar.gz"):
        try:
            members: list[ArchiveMemberInfo] = []
            total_decompressed = 0
            with tarfile.open(path, mode="r:") as tf:
                for member in tf.getmembers():
                    if not member.isfile():
                        continue
                    extracted = tf.extractfile(member)
                    if extracted is None:
                        raise ValueError(f"Unreadable TAR member: {member.name}")
                    if member.name.lower().endswith(".gz"):
                        member_decompressed = 0
                        with gzip.GzipFile(fileobj=extracted, mode="rb") as gz:
                            while chunk := gz.read(CHUNK_SIZE_BYTES):
                                member_decompressed += len(chunk)
                        members.append(
                            ArchiveMemberInfo(
                                name=member.name,
                                size_bytes=member_decompressed,
                                compressed_size_bytes=member.size,
                            )
                        )
                        total_decompressed += member_decompressed
                    else:
                        member_bytes = 0
                        while chunk := extracted.read(CHUNK_SIZE_BYTES):
                            member_bytes += len(chunk)
                        members.append(
                            ArchiveMemberInfo(
                                name=member.name,
                                size_bytes=member_bytes,
                                compressed_size_bytes=None,
                            )
                        )
                        total_decompressed += member_bytes
            return ArchiveIntegrityResult(
                archive_type="tar",
                valid=True,
                decompressed_size_bytes=total_decompressed,
                member_count=len(members),
                members=members,
            )
        except Exception as exc:
            return ArchiveIntegrityResult(
                archive_type="tar",
                valid=False,
                error=f"{type(exc).__name__}: {exc}",
            )

    if lower_name.endswith((".tar.gz", ".tgz")):
        try:
            members: list[ArchiveMemberInfo] = []
            total_size = 0
            with tarfile.open(path, mode="r:gz") as tf:
                for member in tf.getmembers():
                    if member.isfile():
                        members.append(
                            ArchiveMemberInfo(
                                name=member.name,
                                size_bytes=member.size,
                                compressed_size_bytes=None,
                            )
                        )
                        total_size += member.size
                        extracted = tf.extractfile(member)
                        if extracted is not None:
                            while extracted.read(CHUNK_SIZE_BYTES):
                                pass
            return ArchiveIntegrityResult(
                archive_type="tar.gz",
                valid=True,
                decompressed_size_bytes=total_size,
                member_count=len(members),
                members=members,
            )
        except Exception as exc:
            return ArchiveIntegrityResult(
                archive_type="tar.gz",
                valid=False,
                error=f"{type(exc).__name__}: {exc}",
            )

    if lower_name.endswith(".zip"):
        try:
            members = []
            total_size = 0
            with zipfile.ZipFile(path, mode="r") as zf:
                bad_member = zf.testzip()
                if bad_member is not None:
                    return ArchiveIntegrityResult(
                        archive_type="zip",
                        valid=False,
                        error=f"Corrupt ZIP member detected: {bad_member}",
                    )
                for info in zf.infolist():
                    if not info.is_dir():
                        members.append(
                            ArchiveMemberInfo(
                                name=info.filename,
                                size_bytes=info.file_size,
                                compressed_size_bytes=info.compress_size,
                            )
                        )
                        total_size += info.file_size
            return ArchiveIntegrityResult(
                archive_type="zip",
                valid=True,
                decompressed_size_bytes=total_size,
                member_count=len(members),
                members=members,
            )
        except Exception as exc:
            return ArchiveIntegrityResult(
                archive_type="zip",
                valid=False,
                error=f"{type(exc).__name__}: {exc}",
            )

    if lower_name.endswith(".gz"):
        try:
            embedded_name = _read_gzip_header_filename(path)
            inferred_name = effective_name[:-3] if lower_name.endswith(".gz") else effective_name
            member_name = embedded_name or inferred_name
            decompressed_bytes = 0
            with gzip.open(path, mode="rb") as gz:
                while chunk := gz.read(CHUNK_SIZE_BYTES):
                    decompressed_bytes += len(chunk)
            return ArchiveIntegrityResult(
                archive_type="gzip",
                valid=True,
                decompressed_size_bytes=decompressed_bytes,
                member_count=1,
                members=[
                    ArchiveMemberInfo(
                        name=member_name,
                        size_bytes=decompressed_bytes,
                        compressed_size_bytes=path.stat().st_size,
                    )
                ],
            )
        except Exception as exc:
            return ArchiveIntegrityResult(
                archive_type="gzip",
                valid=False,
                error=f"{type(exc).__name__}: {exc}",
            )

    return ArchiveIntegrityResult(
        archive_type="uncompressed",
        valid=True,
        decompressed_size_bytes=path.stat().st_size,
        member_count=1,
        members=[
            ArchiveMemberInfo(
                name=effective_name,
                size_bytes=path.stat().st_size,
                compressed_size_bytes=None,
            )
        ],
    )


def _parse_content_length(header_value: str | None) -> int | None:
    if header_value is None:
        return None
    stripped = header_value.strip()
    if not stripped.isdigit():
        return None
    return int(stripped)


def _verify_published_checksum(
    path: Path,
    spec: SourceFileSpec,
    computed_sha256: str,
) -> tuple[Literal["verified", "mismatch", "not_published_by_source"], str | None]:
    if not spec.published_checksum or not spec.published_checksum_algorithm:
        return "not_published_by_source", None
    expected = spec.published_checksum.strip().lower()
    actual = (
        computed_sha256
        if spec.published_checksum_algorithm == "sha256"
        else compute_hash(path, algorithm=spec.published_checksum_algorithm)
    )
    if actual == expected:
        return "verified", None
    return (
        "mismatch",
        f"Published {spec.published_checksum_algorithm.upper()} mismatch: "
        f"expected {expected}, got {actual}",
    )


def download_file_streamed(
    spec: SourceFileSpec,
    project_root: Path,
    client: httpx.Client,
    *,
    skip_existing: bool = False,
    temp_dir: Path | None = None,
) -> AcquiredFileRecord:
    """Stream one source file into a temp path, verify completeness/integrity, then finalize."""
    dest_path = (project_root / spec.intended_relative_path).resolve()
    dest_path.parent.mkdir(parents=True, exist_ok=True)
    rel_posix = Path(spec.intended_relative_path).as_posix()

    if dest_path.exists():
        if not skip_existing:
            raise ExistingRawFileError(
                f"Refusing to overwrite existing raw file: {rel_posix}. "
                "Existing raw files are immutable; inspect or verify instead."
            )
        size_bytes = dest_path.stat().st_size
        if size_bytes <= 0:
            raise IncompleteDownloadError(f"Existing raw file is empty (0 bytes): {rel_posix}")
        sha256 = compute_sha256(dest_path)
        archive_res = inspect_archive_integrity(dest_path)
        if not archive_res.valid:
            raise AcquisitionError(
                f"Existing archive failed integrity check ({rel_posix}): {archive_res.error}"
            )
        pub_status, pub_err = _verify_published_checksum(dest_path, spec, sha256)
        if pub_status == "mismatch":
            raise AcquisitionError(pub_err or "Published checksum mismatch.")
        warnings: list[str] = []
        size_matches: bool | None = None
        if spec.expected_size_bytes is not None:
            size_matches = size_bytes == spec.expected_size_bytes
            if not size_matches:
                raise IncompleteDownloadError(
                    f"Existing file size mismatch for {rel_posix}: "
                    f"expected {spec.expected_size_bytes}, found {size_bytes}"
                )
        if pub_status == "not_published_by_source":
            warnings.append(
                "No published cryptographic checksum available from source; "
                "SHA-256 was calculated locally after download."
            )
        return AcquiredFileRecord(
            dataset_accession=spec.accession,
            source_repository=spec.source_repository,
            original_filename=spec.original_filename,
            description=spec.description,
            file_format=spec.file_format,
            expected_role=spec.expected_role,
            essential=spec.essential,
            source_url=spec.source_url,
            acquired_at_utc=None,
            local_relative_path=rel_posix,
            file_size_bytes=size_bytes,
            expected_size_bytes=spec.expected_size_bytes,
            content_length_bytes=None,
            size_matches_source=size_matches,
            sha256=sha256,
            published_source_checksum=spec.published_checksum,
            published_checksum_algorithm=spec.published_checksum_algorithm,
            published_checksum_status=pub_status,
            http_status=None,
            content_type=None,
            last_modified=None,
            etag=None,
            archive_integrity=archive_res,
            acquisition_status="existing_verified",
            warnings=warnings,
        )

    staging_dir = temp_dir or (dest_path.parent.parent / ".tmp_downloads")
    staging_dir.mkdir(parents=True, exist_ok=True)
    part_path = staging_dir / f"{spec.original_filename}.part"
    if part_path.exists():
        part_path.unlink()

    warnings = []
    try:
        with client.stream("GET", spec.source_url) as response:
            http_status = response.status_code
            if http_status != 200:
                raise AcquisitionError(
                    f"HTTP {http_status} while fetching {spec.original_filename} "
                    f"from {spec.source_url}"
                )
            content_length = _parse_content_length(response.headers.get("content-length"))
            content_type = response.headers.get("content-type")
            last_modified = response.headers.get("last-modified")
            etag = response.headers.get("etag")

            bytes_written = 0
            with part_path.open("wb") as out_fh:
                for chunk in response.iter_bytes(chunk_size=CHUNK_SIZE_BYTES):
                    if chunk:
                        out_fh.write(chunk)
                        bytes_written += len(chunk)

        if bytes_written <= 0:
            raise IncompleteDownloadError(
                f"Downloaded 0 bytes for {spec.original_filename} from {spec.source_url}"
            )

        if content_length is not None and bytes_written != content_length:
            raise IncompleteDownloadError(
                f"Incomplete download for {spec.original_filename}: "
                f"HTTP Content-Length={content_length}, received={bytes_written}"
            )

        if spec.expected_size_bytes is not None and bytes_written != spec.expected_size_bytes:
            raise IncompleteDownloadError(
                f"Downloaded byte size mismatch for {spec.original_filename}: "
                f"expected={spec.expected_size_bytes}, received={bytes_written}"
            )

        size_matches: bool | None = None
        if content_length is not None:
            size_matches = bytes_written == content_length
        elif spec.expected_size_bytes is not None:
            size_matches = bytes_written == spec.expected_size_bytes
        else:
            warnings.append(
                "Source HTTP response did not include Content-Length and no expected byte size "
                "was pre-recorded."
            )

        archive_res = inspect_archive_integrity(
            part_path,
            expected_filename=spec.original_filename,
        )
        if not archive_res.valid:
            raise AcquisitionError(
                f"Archive integrity check failed for {spec.original_filename}: {archive_res.error}"
            )

        sha256 = compute_sha256(part_path)
        pub_status, pub_err = _verify_published_checksum(part_path, spec, sha256)
        if pub_status == "mismatch":
            raise AcquisitionError(pub_err or "Published checksum mismatch.")
        if pub_status == "not_published_by_source":
            warnings.append(
                "No published cryptographic checksum available from source; "
                "SHA-256 was calculated locally after download."
            )

        os.replace(part_path, dest_path)
        acquired_at = utc_now_iso()
        if staging_dir.exists() and not any(staging_dir.iterdir()):
            staging_dir.rmdir()
    except Exception:
        if part_path.exists():
            part_path.unlink()
        raise

    return AcquiredFileRecord(
        dataset_accession=spec.accession,
        source_repository=spec.source_repository,
        original_filename=spec.original_filename,
        description=spec.description,
        file_format=spec.file_format,
        expected_role=spec.expected_role,
        essential=spec.essential,
        source_url=spec.source_url,
        acquired_at_utc=acquired_at,
        local_relative_path=rel_posix,
        file_size_bytes=bytes_written,
        expected_size_bytes=spec.expected_size_bytes,
        content_length_bytes=content_length,
        size_matches_source=size_matches,
        sha256=sha256,
        published_source_checksum=spec.published_checksum,
        published_checksum_algorithm=spec.published_checksum_algorithm,
        published_checksum_status=pub_status,
        http_status=http_status,
        content_type=content_type,
        last_modified=last_modified,
        etag=etag,
        archive_integrity=archive_res,
        acquisition_status="acquired",
        warnings=warnings,
    )


def acquire_dataset(
    dataset_accession: str,
    specs: tuple[SourceFileSpec, ...] | list[SourceFileSpec],
    project_root: Path,
    manifest_relative_path: str,
    *,
    dry_run: bool = False,
    skip_existing: bool = False,
    client: httpx.Client | None = None,
    notes: list[str] | None = None,
) -> AcquisitionManifest:
    """Execute controlled acquisition (or dry-run inspection) and write a provenance manifest."""
    owns_client = client is None
    active_client = client or httpx.Client(follow_redirects=True, timeout=60.0)
    records: list[AcquiredFileRecord] = []

    try:
        for spec in specs:
            rel_posix = Path(spec.intended_relative_path).as_posix()
            if dry_run:
                head_status: int | None = None
                content_length: int | None = None
                content_type: str | None = None
                last_modified: str | None = None
                etag: str | None = None
                warnings: list[str] = ["Dry-run mode: no file downloaded or written to disk."]
                try:
                    head_resp = active_client.head(spec.source_url)
                    head_status = head_resp.status_code
                    content_length = _parse_content_length(head_resp.headers.get("content-length"))
                    content_type = head_resp.headers.get("content-type")
                    last_modified = head_resp.headers.get("last-modified")
                    etag = head_resp.headers.get("etag")
                    if head_status != 200:
                        warnings.append(f"HTTP HEAD returned status {head_status}.")
                except Exception as exc:
                    warnings.append(f"HTTP HEAD unavailable during dry-run: {exc}")

                records.append(
                    AcquiredFileRecord(
                        dataset_accession=spec.accession,
                        source_repository=spec.source_repository,
                        original_filename=spec.original_filename,
                        description=spec.description,
                        file_format=spec.file_format,
                        expected_role=spec.expected_role,
                        essential=spec.essential,
                        source_url=spec.source_url,
                        acquired_at_utc=None,
                        local_relative_path=rel_posix,
                        file_size_bytes=None,
                        expected_size_bytes=spec.expected_size_bytes,
                        content_length_bytes=content_length,
                        size_matches_source=None,
                        sha256=None,
                        published_source_checksum=spec.published_checksum,
                        published_checksum_algorithm=spec.published_checksum_algorithm,
                        published_checksum_status=(
                            "not_published_by_source"
                            if not spec.published_checksum
                            else "not_checked_dry_run"
                        ),
                        http_status=head_status,
                        content_type=content_type,
                        last_modified=last_modified,
                        etag=etag,
                        archive_integrity=None,
                        acquisition_status="dry_run",
                        warnings=warnings,
                    )
                )
            else:
                records.append(
                    download_file_streamed(
                        spec,
                        project_root=project_root,
                        client=active_client,
                        skip_existing=skip_existing,
                    )
                )
    finally:
        if owns_client:
            active_client.close()

    manifest = AcquisitionManifest(
        dataset_accession=dataset_accession,
        generated_at_utc=utc_now_iso(),
        acquisition_software_version=f"biodiscovery/{__version__}",
        python_version=platform.python_version(),
        httpx_version=httpx.__version__,
        dry_run=dry_run,
        files=records,
        notes=notes or [],
    )

    if not dry_run:
        manifest_path = (project_root / manifest_relative_path).resolve()
        manifest_path.parent.mkdir(parents=True, exist_ok=True)
        manifest_path.write_text(manifest.model_dump_json(indent=2) + "\n", encoding="utf-8")

    return manifest


def verify_manifest(
    manifest_relative_path: str,
    project_root: Path,
) -> ManifestVerificationReport:
    """Re-verify every acquired file listed in a saved manifest against disk without network."""
    manifest_path = (project_root / manifest_relative_path).resolve()
    manifest = AcquisitionManifest.model_validate_json(manifest_path.read_text(encoding="utf-8"))

    issues: list[ManifestVerificationIssue] = []
    passed = 0

    for entry in manifest.files:
        file_path = (project_root / entry.local_relative_path).resolve()
        file_issues: list[str] = []

        if not file_path.is_file():
            file_issues.append("File does not exist on disk.")
        else:
            actual_size = file_path.stat().st_size
            if actual_size <= 0:
                file_issues.append("File is empty (0 bytes).")
            if entry.file_size_bytes is not None and actual_size != entry.file_size_bytes:
                file_issues.append(
                    f"Byte size mismatch: manifest={entry.file_size_bytes}, disk={actual_size}"
                )
            actual_sha256 = compute_sha256(file_path)
            if entry.sha256 is not None and actual_sha256 != entry.sha256:
                file_issues.append(
                    f"SHA-256 mismatch: manifest={entry.sha256}, disk={actual_sha256}"
                )
            archive_res = inspect_archive_integrity(file_path)
            if not archive_res.valid:
                file_issues.append(f"Archive integrity failure: {archive_res.error}")

        if file_issues:
            for msg in file_issues:
                issues.append(
                    ManifestVerificationIssue(
                        local_relative_path=entry.local_relative_path,
                        reason=msg,
                    )
                )
        else:
            passed += 1

    return ManifestVerificationReport(
        manifest_relative_path=Path(manifest_relative_path).as_posix(),
        dataset_accession=manifest.dataset_accession,
        verified_at_utc=utc_now_iso(),
        files_checked=len(manifest.files),
        files_passed=passed,
        valid=len(issues) == 0 and passed == len(manifest.files),
        issues=issues,
    )
