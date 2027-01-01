#!/usr/bin/env python3
"""CLI entrypoint for BIO-015 GSE279972 end-to-end horizontal slice."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from biodiscovery.gse279972 import run_bio015_pipeline


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Execute the BIO-015 horizontal slice for independent cohort GSE279972 "
            "(acquisition, archive verification, HTSeq parsing, Phase 1 QC, paired DE, "
            "frozen BIO-010 fgsea, BIO-012 program comparison, plots, and manifest)."
        )
    )
    parser.add_argument(
        "--mode",
        choices=("full", "acquire-only", "verify-only", "qc-only"),
        default="full",
        help="Execution mode (default: full).",
    )
    parser.add_argument("--project-root", type=Path, default=Path("."))
    parser.add_argument("--input-tar", type=Path, default=None)
    parser.add_argument("--inventory-csv", type=Path, default=None)
    parser.add_argument("--annot-path", type=Path, default=None)
    parser.add_argument("--msigdb-dir", type=Path, default=None)
    parser.add_argument("--locked-programs-json", type=Path, default=None)
    parser.add_argument("--output-dir", type=Path, default=None)
    parser.add_argument("--report-md", type=Path, default=None)
    parser.add_argument("--skip-acquire", action="store_true")
    parser.add_argument("--fgsea-min-size", type=int, default=15)
    parser.add_argument("--fgsea-max-size", type=int, default=500)
    parser.add_argument("--program-min-size", type=int, default=5)
    parser.add_argument("--program-max-size", type=int, default=500)
    parser.add_argument("--n-perm-simple", type=int, default=1000)
    parser.add_argument("--no-write-spec", action="store_true")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    result = run_bio015_pipeline(
        project_root=args.project_root.resolve(),
        mode=args.mode,
        input_tar=args.input_tar.resolve() if args.input_tar else None,
        inventory_csv=args.inventory_csv.resolve() if args.inventory_csv else None,
        annot_path=args.annot_path.resolve() if args.annot_path else None,
        msigdb_dir=args.msigdb_dir.resolve() if args.msigdb_dir else None,
        locked_programs_json=(
            args.locked_programs_json.resolve() if args.locked_programs_json else None
        ),
        output_dir=args.output_dir.resolve() if args.output_dir else None,
        report_md=args.report_md.resolve() if args.report_md else None,
        skip_acquire=args.skip_acquire,
        fgsea_min_size=args.fgsea_min_size,
        fgsea_max_size=args.fgsea_max_size,
        program_min_size=args.program_min_size,
        program_max_size=args.program_max_size,
        n_perm_simple=args.n_perm_simple,
        write_project_spec=not args.no_write_spec,
    )
    if args.mode == "verify-only":
        print(json.dumps(result, indent=2))
        return 0 if result.get("valid") else 1
    if args.mode == "acquire-only":
        print(f"BIO-015 acquire-only complete: {result['tar_path']}")
        return 0

    m = result["manifest"]
    auth = m.get("authorization", {})
    pc = m.get("primary_cohort", {})
    warnings = m.get("warnings", [])
    w_counts = m.get("warning_counts_by_severity", {})
    print("=== BIO-015.1 GSE279972 Horizontal Slice Summary ===")
    print(f"Run ID             : {m.get('run_id', 'n/a')}")
    print(f"Phase 1 status     : {m['phase1_gates']['overall_phase1_status']}")
    print(
        f"Authorization      : {auth.get('decision', 'n/a')} "
        f"(de_enrichment_allowed={m['phase1_gates']['de_enrichment_allowed']})"
    )
    print(f"Gate statuses      : {m['phase1_gates'].get('gate_statuses', {})}")
    if pc:
        print(
            f"Primary cohort     : {pc.get('n_donors')} donors -> "
            f"{pc.get('n_donor_state_profiles')} donor-state profiles "
            f"(pooling {pc.get('n_source_samples')} source samples: "
            f"{pc.get('n_focal_samples')} Focal, {pc.get('n_plwm_samples')} PLWM)"
        )
    print(f"Stages executed    : {m['stages_executed']}")
    print(f"Manifest           : {result['manifest_path']}")
    print(f"Report             : {result['report_path']}")
    print(
        f"Warnings ({len(warnings)} total) : "
        f"blocking={w_counts.get('blocking', 0)}, "
        f"exploratory_flag={w_counts.get('exploratory_flag', 0)}, "
        f"warning={w_counts.get('warning', 0)}, "
        f"info={w_counts.get('info', 0)}"
    )
    for w in warnings:
        if isinstance(w, dict):
            print(
                f"  - [{w.get('severity')}] [{w.get('gate')}] {w.get('code')}: {w.get('message')}"
            )
        else:
            print(f"  - {w}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
