"""CLI diagnostic check for the BioDiscovery Python environment."""

from __future__ import annotations

import argparse
import sys

from biodiscovery.environment import format_report, inspect_python_environment


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify BioDiscovery Python environment.")
    parser.add_argument(
        "--json",
        action="store_true",
        help="Emit machine-readable JSON output.",
    )
    args = parser.parse_args()

    report = inspect_python_environment()
    if args.json:
        print(report.model_dump_json(indent=2))
    else:
        print(format_report(report))

    return 0 if report.healthy else 1


if __name__ == "__main__":
    sys.exit(main())
