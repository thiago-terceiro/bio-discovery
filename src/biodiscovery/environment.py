"""Environment diagnostics for the BioDiscovery local Python runtime."""

from __future__ import annotations

import importlib
import importlib.metadata
import os
import platform
import shutil
import sys
from pathlib import Path

from pydantic import BaseModel, Field

REQUIRED_PACKAGES: tuple[str, ...] = (
    "pandas",
    "pyarrow",
    "numpy",
    "scipy",
    "httpx",
    "pydantic",
    "matplotlib",
    "anndata",
    "scanpy",
)

DEV_PACKAGES: tuple[str, ...] = (
    "pytest",
    "ruff",
)


class PackageStatus(BaseModel):
    """Import and isolation status for a single Python package."""

    name: str
    version: str | None = None
    imported: bool
    origin: str | None = None
    in_project_venv: bool
    error: str | None = None


class PythonEnvironmentReport(BaseModel):
    """Structured diagnostic report for the active Python environment."""

    python_executable: str
    python_version: str
    operating_system: str
    project_root: str
    expected_venv: str
    active_prefix: str
    in_expected_venv: bool
    packages: list[PackageStatus] = Field(default_factory=list)
    dev_packages: list[PackageStatus] = Field(default_factory=list)
    healthy: bool


def _is_within(path: Path, parent: Path) -> bool:
    try:
        path.resolve().relative_to(parent.resolve())
        return True
    except ValueError:
        return False


def _inspect_package(name: str, expected_venv: Path, cli_only: bool = False) -> PackageStatus:
    try:
        version = importlib.metadata.version(name)
        if cli_only:
            exe_candidates = [
                expected_venv / "Scripts" / f"{name}.exe",
                expected_venv / "Scripts" / name,
                expected_venv / "bin" / name,
            ]
            found = next((p for p in exe_candidates if p.is_file()), None)
            return PackageStatus(
                name=name,
                version=version,
                imported=found is not None,
                origin=str(found.resolve()) if found else None,
                in_project_venv=found is not None,
                error=None if found else f"Executable for '{name}' not found in {expected_venv}",
            )
        module = importlib.import_module(name)
        origin_raw = getattr(module, "__file__", None)
        origin = str(Path(origin_raw).resolve()) if origin_raw else None
        in_venv = bool(origin_raw and _is_within(Path(origin_raw), expected_venv))
        return PackageStatus(
            name=name,
            version=version,
            imported=True,
            origin=origin,
            in_project_venv=in_venv,
        )
    except Exception as exc:  # pragma: no cover - error path verified by tests
        return PackageStatus(
            name=name,
            version=None,
            imported=False,
            origin=None,
            in_project_venv=False,
            error=f"{type(exc).__name__}: {exc}",
        )


def find_project_root(start: Path | None = None) -> Path:
    """Locate the repository root containing pyproject.toml."""
    current = (start or Path(__file__)).resolve()
    for candidate in (current, *current.parents):
        if (candidate / "pyproject.toml").is_file():
            return candidate
    raise FileNotFoundError("Could not locate pyproject.toml in parent directories.")


def find_rscript() -> Path | None:
    """Locate Rscript via BIODISCOVERY_RSCRIPT, PATH, or standard Windows R install directories."""
    env_override = os.environ.get("BIODISCOVERY_RSCRIPT")
    if env_override:
        candidate = Path(env_override)
        if candidate.is_file():
            return candidate.resolve()

    on_path = shutil.which("Rscript")
    if on_path:
        return Path(on_path).resolve()

    if platform.system() == "Windows":
        search_roots: list[Path] = []
        local_app_data = os.environ.get("LOCALAPPDATA")
        if local_app_data:
            search_roots.append(Path(local_app_data) / "Programs" / "R")
        program_files = os.environ.get("PROGRAMFILES")
        if program_files:
            search_roots.append(Path(program_files) / "R")

        candidates: list[Path] = []
        for root in search_roots:
            if root.is_dir():
                for r_dir in sorted(root.glob("R-*"), reverse=True):
                    for rel in (Path("bin") / "x64" / "Rscript.exe", Path("bin") / "Rscript.exe"):
                        exe = r_dir / rel
                        if exe.is_file():
                            candidates.append(exe.resolve())
                            break
        if candidates:
            return candidates[0]

    return None


def inspect_python_environment(
    project_root: Path | None = None,
    required_packages: tuple[str, ...] = REQUIRED_PACKAGES,
) -> PythonEnvironmentReport:
    """Inspect active Python runtime, project .venv isolation, and required packages."""
    root = (project_root or find_project_root()).resolve()
    expected_venv = (root / ".venv").resolve()
    active_prefix = Path(sys.prefix).resolve()
    in_expected_venv = active_prefix == expected_venv and _is_within(
        Path(sys.executable), expected_venv
    )

    major, minor = sys.version_info.major, sys.version_info.minor
    version_ok = (major, minor) == (3, 12)

    req_statuses = [_inspect_package(pkg, expected_venv) for pkg in required_packages]
    dev_statuses = [
        _inspect_package(pkg, expected_venv, cli_only=(pkg == "ruff")) for pkg in DEV_PACKAGES
    ]

    healthy = (
        in_expected_venv
        and version_ok
        and all(pkg.imported and pkg.in_project_venv for pkg in req_statuses)
    )

    return PythonEnvironmentReport(
        python_executable=str(Path(sys.executable).resolve()),
        python_version=platform.python_version(),
        operating_system=f"{platform.system()} {platform.release()} ({platform.machine()})",
        project_root=str(root),
        expected_venv=str(expected_venv),
        active_prefix=str(active_prefix),
        in_expected_venv=in_expected_venv,
        packages=req_statuses,
        dev_packages=dev_statuses,
        healthy=healthy,
    )


def format_report(report: PythonEnvironmentReport) -> str:
    """Render a concise human-readable diagnostic summary."""
    lines = [
        "=== BioDiscovery Python Environment Diagnostics ===",
        f"Python executable : {report.python_executable}",
        f"Python version    : {report.python_version}",
        f"Operating system  : {report.operating_system}",
        f"Project root      : {report.project_root}",
        f"Expected .venv    : {report.expected_venv}",
        f"Active prefix     : {report.active_prefix}",
        f"In project .venv  : {report.in_expected_venv}",
        "",
        "Required packages:",
    ]
    for pkg in report.packages:
        status = "OK" if (pkg.imported and pkg.in_project_venv) else "FAIL"
        ver = pkg.version or "missing"
        loc = "project .venv" if pkg.in_project_venv else f"OUTSIDE .venv ({pkg.origin})"
        extra = f" | {pkg.error}" if pkg.error else ""
        lines.append(f"  [{status}] {pkg.name:<12} {ver:<12} ({loc}){extra}")

    lines.append("")
    lines.append("Development packages (informational):")
    for pkg in report.dev_packages:
        status = "OK" if (pkg.imported and pkg.in_project_venv) else "WARN"
        ver = pkg.version or "missing"
        lines.append(f"  [{status}] {pkg.name:<12} {ver:<12}")

    lines.append("")
    lines.append(f"Overall status    : {'PASS' if report.healthy else 'FAIL'}")
    return "\n".join(lines)
