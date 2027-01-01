"""Controlled acquisition and integrity verification CLI for GSE138614."""

from __future__ import annotations

import argparse
import sys

from biodiscovery.acquisition import AcquisitionError, acquire_dataset, verify_manifest
from biodiscovery.environment import find_project_root
from biodiscovery.gse138614 import (
    DATASET_ACCESSION,
    GSE138614_ACQUISITION_NOTES,
    GSE138614_FILES,
    MANIFEST_RELATIVE_PATH,
)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Acquire approved GSE138614 raw count and GEO metadata files with "
            "streamed downloads, archive checks, SHA-256 hashing, and manifest recording."
        )
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Inspect source URLs via HTTP HEAD without downloading or writing files.",
    )
    parser.add_argument(
        "--verify-only",
        action="store_true",
        help="Offline verification of acquired files against acquisition-manifest.json.",
    )
    parser.add_argument(
        "--skip-existing",
        action="store_true",
        help="Verify existing immutable raw files instead of failing if already present.",
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="Emit machine-readable JSON output.",
    )
    args = parser.parse_args(argv)

    if args.dry_run and args.verify_only:
        print("Error: --dry-run and --verify-only are mutually exclusive.", file=sys.stderr)
        return 2

    root = find_project_root()

    if args.verify_only:
        manifest_file = root / MANIFEST_RELATIVE_PATH
        if not manifest_file.is_file():
            print(f"Error: Manifest not found at {MANIFEST_RELATIVE_PATH}", file=sys.stderr)
            return 1
        report = verify_manifest(MANIFEST_RELATIVE_PATH, project_root=root)
        if args.json:
            print(report.model_dump_json(indent=2))
        else:
            print("=== GSE138614 Offline Integrity Verification ===")
            print(f"Manifest      : {report.manifest_relative_path}")
            print(f"Verified (UTC): {report.verified_at_utc}")
            print(f"Files passed  : {report.files_passed}/{report.files_checked}")
            for issue in report.issues:
                print(f"  [FAIL] {issue.local_relative_path}: {issue.reason}")
            print(f"Overall status: {'PASS' if report.valid else 'FAIL'}")
        return 0 if report.valid else 1

    try:
        manifest = acquire_dataset(
            dataset_accession=DATASET_ACCESSION,
            specs=GSE138614_FILES,
            project_root=root,
            manifest_relative_path=MANIFEST_RELATIVE_PATH,
            dry_run=args.dry_run,
            skip_existing=args.skip_existing,
            notes=GSE138614_ACQUISITION_NOTES,
        )
    except AcquisitionError as exc:
        print(f"Acquisition failed: {exc}", file=sys.stderr)
        return 1
    except Exception as exc:
        print(f"Unexpected acquisition error: {type(exc).__name__}: {exc}", file=sys.stderr)
        return 1

    if args.json:
        print(manifest.model_dump_json(indent=2))
    else:
        mode = "DRY-RUN" if manifest.dry_run else "ACQUIRED"
        print(f"=== GSE138614 Acquisition ({mode}) ===")
        print(f"Generated (UTC): {manifest.generated_at_utc}")
        if not manifest.dry_run:
            print(f"Manifest saved : {MANIFEST_RELATIVE_PATH}")
        for entry in manifest.files:
            size_str = (
                f"{entry.file_size_bytes:,} B"
                if entry.file_size_bytes is not None
                else (
                    f"HEAD {entry.content_length_bytes:,} B"
                    if entry.content_length_bytes is not None
                    else "size unknown"
                )
            )
            sha_short = entry.sha256[:16] + "..." if entry.sha256 else "not computed"
            print(
                f"  [{entry.acquisition_status.upper()}] {entry.original_filename} | "
                f"{size_str} | sha256={sha_short} | pub_chk={entry.published_checksum_status}"
            )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
