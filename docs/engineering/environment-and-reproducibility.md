# BioDiscovery Local Scientific Environment & Reproducibility Guide

**Ticket:** BIO-006 — Local Scientific Environment & Reproducibility Foundation  
**Target Platform:** Windows 11 (x86_64 / AMD64), PowerShell, VS Code  
**Scope:** Reproducible local Python (`uv`) and R/Bioconductor (`renv`) computing foundation supporting the approved BIO-005 / BIO-005.1 analysis architecture.

---

## 1. Purpose and Architectural Alignment

This document defines how BioDiscovery's local scientific computing environments are configured, verified, restored, and maintained on Windows 11. It implements the computational runtime layer specified in:

- `docs/architecture/biomedical-analysis-architecture.md`
- `docs/analysis/statistical-analysis-plan.md`
- `docs/architecture/data-model-and-provenance.md`

The architecture deliberately separates responsibilities across two isolated language runtimes communicating strictly through versioned files on disk (Parquet and JSON), with **no in-process cross-language bridge** (no `rpy2`):

- **Python (`uv` + `.venv`)**: data acquisition, metadata/schema validation, file integrity and provenance manifests, tabular harmonization, `AnnData`/`Scanpy` single-nucleus/pseudobulk preparation, QC visualization, and Parquet/JSON interchange.
- **R / Bioconductor (`renv` inside `analysis/`)**: primary bulk and pseudobulk differential expression (`edgeR::voomLmFit`, `limma::eBayes(robust = TRUE)`, and bundled `edgeR` quasi-likelihood cross-checks), rank-based gene set enrichment (`fgsea`), diagnostic latent-variation inspection (`sva`), and Parquet/JSON interchange (`arrow`, `jsonlite`).

---

## 2. Supported OS and System Prerequisites

### Target Operating System
- **Windows 11 (x86_64 / AMD64)** using Windows PowerShell / PowerShell 7 and VS Code.
- Native Windows execution is the primary baseline (no Docker, WSL, or Conda required for MVP).

### Required Host Prerequisites

| Prerequisite | Verified Version on Reference Machine | Notes |
| --- | --- | --- |
| **Git** | Standard Windows Git | Version control and commit SHA provenance |
| **`uv`** | `0.11.29` | Manages Python virtual environment and `uv.lock` |
| **Python** | `3.12.7` (project constraint `>=3.12,<3.13`) | Pinned via `.python-version`; `uv` can provision Python 3.12 if absent |
| **R (Windows UCRT)** | `4.6.2` (`2026-10-29 ucrt`) | Installed via `winget` (`RProject.R`) or CRAN Windows installer |
| **Rtools** | *Not required for MVP* | Only needed if a future package lacks a prebuilt Windows binary and requires C/C++/Fortran compilation |

> **PowerShell Note:** In Windows PowerShell, `r` is a built-in alias for `Invoke-History`. Always invoke `Rscript` (or the full path to `Rscript.exe`), never bare `r`.

---

## 3. Verified Runtime & Package Versions

### Python Environment (`pyproject.toml` + `uv.lock`)
- **Python:** `3.12.7` (`>=3.12,<3.13`, `.python-version` = `3.12`)
- **Resolved runtime packages (9 required):**
  - `pandas == 2.3.3`
  - `pyarrow == 20.0.0`
  - `numpy == 2.2.6`
  - `scipy == 1.18.1`
  - `httpx == 0.29.0`
  - `pydantic == 2.14.4`
  - `matplotlib == 3.11.2`
  - `anndata == 0.12.19`
  - `scanpy == 1.11.5`
- **Development packages (`[dependency-groups].dev`):**
  - `pytest == 8.4.2`
  - `ruff == 0.17.6`
- **Total locked packages in `uv.lock`:** 64 (including transitive dependencies + editable `biodiscovery`).

### R / Bioconductor Environment (`analysis/renv.lock`)
- **R:** `4.6.2 (2026-10-29 ucrt)`
- **Bioconductor:** `3.23` (`BiocVersion 3.23.1`, `BiocManager 1.30.27`)
- **renv:** `1.3.1`
- **Verified core packages (7 required + `BiocManager`):**
  - `edgeR == 4.10.7`
  - `limma == 3.68.5`
  - `fgsea == 1.38.0`
  - `sva == 3.60.0`
  - `arrow == 26.0.1.1`
  - `jsonlite == 2.0.0`
  - `testthat == 3.3.2`
  - `BiocManager == 1.30.27`
- **Total locked packages in `analysis/renv.lock`:** 90+ (including Bioconductor/CRAN transitive dependencies).

#### Bioconductor Version Selection Rationale (`3.23` vs `3.24`)
During BIO-006 verification with R `4.6.2` on Windows 11, empirical package index inspection (`available.packages`) showed:
- **Bioconductor `3.24`** did not provide a Windows binary for `sva` (exposing only devel source `3.59.0` with `NeedsCompilation = yes`, requiring Rtools).
- **Bioconductor `3.23`** provided stable, even-minor release Windows binaries for all four required Bioconductor packages (`limma 3.68.5`, `edgeR 4.10.7`, `fgsea 1.38.0`, `sva 3.60.0`), requiring zero C/C++ compilation.
- One transitive Bioconductor dependency (`KEGGREST`) had a stale `1.51.1` Windows binary index entry while the Bioconductor `3.23` release was pure-R `1.52.2` (`NeedsCompilation = no`); `KEGGREST 1.52.2` was installed cleanly from pure-R source so `renv::snapshot()` and `renv::status()` pass pre-flight validation with zero inconsistencies.

---

## 4. Why `uv` and `renv` Are Used

1. **Isolation from Global Toolchains:** Neither Python packages nor R/Bioconductor packages are installed into system-wide directories. Python lives strictly inside `.venv/`; R packages live strictly inside `analysis/renv/library/` (linked via `renv`'s content-addressed local cache).
2. **Lockfile Determinism:** `uv.lock` and `analysis/renv.lock` pin exact resolved versions and provenance metadata for both direct and transitive dependencies.
3. **Fast, Auditable Restores:** On Windows 11, `uv` resolves wheels in seconds and `renv` restores prebuilt CRAN/Bioconductor Windows binaries cleanly without heavyweight container or Conda layers.
4. **Clean Git Hygiene:** Lockfiles (`uv.lock`, `analysis/renv.lock`), `pyproject.toml`, `.python-version`, `analysis/.Rprofile`, `analysis/renv/activate.R`, and `analysis/renv/settings.json` are committed; local binaries/caches (`.venv/`, `analysis/renv/library/`, `analysis/renv/staging/`, etc.) are gitignored.

---

## 5. Fresh-Clone Setup Instructions

Run all commands from the repository root in PowerShell unless noted otherwise.

### Step 1: Verify Prerequisites
```powershell
uv --version
git --version
```

If R `4.6.2` is not yet installed on Windows 11, install it (user-scope example without admin elevation, or standard CRAN installer):
```powershell
winget install --id RProject.R --exact --accept-package-agreements --accept-source-agreements --override "/VERYSILENT /CURRENTUSER /SUPPRESSMSGBOXES /NORESTART"
```

Verify `Rscript.exe` is reachable (R's Windows installer does not automatically add R to `PATH`):
```powershell
$Rscript = (Get-Command Rscript -ErrorAction SilentlyContinue).Source
if (-not $Rscript) {
  $Rscript = "$env:LOCALAPPDATA\Programs\R\R-4.6.2\bin\x64\Rscript.exe"
}
& $Rscript --version
```
*(Optional: add `%LOCALAPPDATA%\Programs\R\R-4.6.2\bin\x64` — or `C:\Program Files\R\R-4.6.2\bin\x64` for machine-wide installs — to your User `PATH`, or set `$env:BIODISCOVERY_RSCRIPT`.)*

### Step 2: Restore the Python Environment
```powershell
uv sync --frozen
```
This creates `.venv/` using Python 3.12 and installs the exact locked versions from `uv.lock`.

### Step 3: Restore the R / Bioconductor Environment
```powershell
Push-Location analysis
try {
  & $Rscript -e "options(pkgType = 'binary'); renv::restore(prompt = FALSE); renv::status()"
} finally {
  Pop-Location
}
```
Running from `analysis/` automatically executes `analysis/.Rprofile`, which loads `analysis/renv/activate.R`, bootstraps `renv` if absent, and restores all locked packages into `analysis/renv/library/`.

---

## 6. Daily Usage: Python, R, and VS Code

### Activating and Running Python
Preferred (no manual activation required):
```powershell
uv run python scripts/verify_python_environment.py
uv run pytest -v
uv run ruff check src tests scripts
uv run ruff format --check src tests scripts
```

Optional shell activation:
```powershell
.\.venv\Scripts\Activate.ps1
```

### Running R Scripts Inside the `renv` Project
- **From `analysis/` (recommended for interactive work):** `analysis/.Rprofile` automatically activates the project `renv` library.
  ```powershell
  Push-Location analysis
  & $Rscript scripts/verify_r_environment.R
  Pop-Location
  ```
- **From the repository root:** BioDiscovery's project R entrypoints (`verify_r_environment.R`, `parquet_interop.R`, `testthat.R`) detect when `renv` is not yet active and safely activate `analysis/renv/activate.R` with `analysis/` as the project root.
  ```powershell
  & $Rscript analysis/scripts/verify_r_environment.R
  ```
- **Overriding `Rscript` location for Python-triggered R subprocesses:** Set `BIODISCOVERY_RSCRIPT` to a specific `Rscript.exe` path if multiple R versions exist on the machine. Otherwise `biodiscovery.environment.find_rscript()` checks `BIODISCOVERY_RSCRIPT`, then `PATH`, then standard Windows R installation directories (`%LOCALAPPDATA%\Programs\R\R-*`, `%PROGRAMFILES%\R\R-*`).

### VS Code Workspace Configuration
`.vscode/settings.json` uses strictly repository-relative `${workspaceFolder}` paths (zero machine-specific or personal paths):
- Python interpreter: `${workspaceFolder}/.venv/Scripts/python.exe`
- Auto-activation of `.venv` in integrated terminals
- `pytest` discovery enabled for `tests/`
- Ruff formatting/linting integration enabled
- Excluded noisy environment caches (`.venv/`, `analysis/renv/library/`) from file watchers and search

Open the repository root folder in VS Code (`code .`). For RStudio users, open `analysis/biodiscovery.Rproj` directly to activate the `analysis/` `renv` project automatically.

---

## 7. Running Diagnostics and Automated Tests

### Environment Diagnostics

Python diagnostics (text and machine-readable JSON):
```powershell
uv run python scripts/verify_python_environment.py
uv run python scripts/verify_python_environment.py --json
```
Exit code `0` confirms Python 3.12, `.venv` isolation, and all 9 required packages loaded from `.venv`. Non-zero exit code indicates a misconfigured or incomplete environment.

R diagnostics (text and machine-readable JSON):
```powershell
& $Rscript analysis/scripts/verify_r_environment.R
& $Rscript analysis/scripts/verify_r_environment.R --json
```
Exit code `0` confirms R `>= 4.4.0`, Bioconductor availability (`3.23`), active `renv` library, `renv.lock` presence, and all 7 required packages loaded from the project `renv` library.

### Automated Test Suites (Synthetic Data Only)

Python unit, isolation, smoke, and bidirectional Python ↔ R Parquet interoperability tests:
```powershell
uv run pytest -v
```
Code quality checks:
```powershell
uv run ruff check src tests scripts
uv run ruff format --check src tests scripts
```

R/Bioconductor `testthat` environment tests (exercises `edgeR::voomLmFit`, `limma::eBayes(robust = TRUE)`, `edgeR::glmQLFit`/`glmQLFTest`, `fgsea::fgsea`, `sva::num.sv`, `arrow` Parquet, and `jsonlite` on synthetic data):
```powershell
& $Rscript analysis/tests/testthat.R
```

### Verified Python ↔ R Parquet Interoperability Behavior
`tests/test_environment.py::test_python_r_parquet_interoperability` writes a synthetic Parquet file from Python (`pyarrow`), passes it to `analysis/scripts/parquet_interop.R` (`arrow`), writes a new Parquet file from R with an added verification column, and reads it back in Python.

Observed type-mapping behavior across `pyarrow 20.0.0` ↔ R `arrow 26.0.1.1`:
- `string` → `string` (exact)
- `double` (`float64`) including `NaN` / `NA_real_` → `double` with missing values preserved
- `bool` → `bool` (exact)
- **`int64` → `int32` downcast caveat:** By default, R `arrow::read_parquet()` converts 64-bit integers whose values fit within signed 32-bit range (`±2^31 - 1`) into native 32-bit R `integer` vectors (and uses `bit64::integer64` only when values exceed 32-bit range). Writing that R `data.frame` back to Parquet therefore produces Arrow `int32` for small integer columns unless an Arrow `Table`/schema is explicitly preserved. Downstream BIO-007+ readers must treat integer count/index columns width-agnostically (`pa.types.is_integer`) or cast explicitly at schema validation boundaries.

---

## 8. Updating and Restoring Dependencies Safely

### Updating Python Dependencies
1. Add or update only approved dependencies:
   ```powershell
   uv add <package>
   ```
   (Or edit `pyproject.toml` and run `uv lock && uv sync`.)
2. Re-run full verification:
   ```powershell
   uv run python scripts/verify_python_environment.py
   uv run pytest -v
   uv run ruff check src tests scripts
   ```
3. Commit both `pyproject.toml` and `uv.lock` together.

### Updating R / Bioconductor Dependencies
1. From `analysis/`, install preferring Windows binaries:
   ```powershell
   Push-Location analysis
   & $Rscript -e "options(pkgType = 'binary'); renv::install('bioc::<pkg>', type = 'binary', prompt = FALSE)"
   ```
2. Update the lockfile and verify consistency:
   ```powershell
   & $Rscript -e "renv::snapshot(prompt = FALSE); renv::status()"
   & $Rscript scripts/verify_r_environment.R
   & $Rscript tests/testthat.R
   Pop-Location
   ```
3. Commit `analysis/renv.lock` (never `analysis/renv/library/`).

### Restoring After Switching Branches or Pulling Updates
```powershell
uv sync --frozen
Push-Location analysis
& $Rscript -e "options(pkgType = 'binary'); renv::restore(prompt = FALSE); renv::status()"
Pop-Location
```

---

## 9. Windows-Specific Limitations and Known Caveats

1. **`Rscript.exe` Not Added to `PATH` by Default:** The Windows R installer does not modify `PATH`. Use `find_rscript()` in Python, set `BIODISCOVERY_RSCRIPT`, or add `...\R\R-4.6.2\bin\x64` to your User `PATH`.
2. **PowerShell `r` Alias:** Typing `r` in PowerShell runs `Invoke-History`, not R. Always call `Rscript` or `Rterm`.
3. **`renv` Directory Junctions on Windows:** `renv` links packages inside `analysis/renv/library/...` to the user-level content-addressed cache (`%LOCALAPPDATA%\R\cache\R\renv\cache\v5\...`) via directory junctions. `find.package()` resolves the junction target into the cache path; isolation verification therefore checks membership in `.libPaths()[1]` (`analysis/renv/library/...`).
4. **R `arrow` `tzdb` Advisory Message:** Loading R `arrow` prints an informational stderr note (`The tzdb package is not installed. Timezones will not be available to Arrow compute functions.`). BioDiscovery's tabular expression/metadata schemas store dates as ISO-8601 strings and do not require Arrow timezone compute functions, so `tzdb` is intentionally omitted from the minimal MVP set.
5. **No Rtools Installed by Default:** All MVP R/Bioconductor packages install via prebuilt Windows binaries (plus pure-R `KEGGREST`). If a future ticket introduces an R package without a Windows binary that compiles C/C++/Fortran code, matching Rtools must be installed explicitly with owner approval.
6. **Windows Path Length (`MAX_PATH`):** Keep the repository clone path reasonably short (e.g., under `Documents/projects/...`) to avoid deep nested paths inside `analysis/renv/library/`.
7. **Floating-Point / BLAS Determinism Across OSes:** Minor last-bit numerical differences can occur between Windows UCRT BLAS/LAPACK and Linux/macOS builds. Cross-OS replication should compare statistical results within documented numerical tolerances, not raw byte-identical floating-point outputs.

---

## 10. Intentionally Excluded Packages (MVP Scope Discipline)

To keep the environment lean, auditable, and strictly aligned with BIO-005 / BIO-005.1, the following are **intentionally excluded** in BIO-006:

- **Python:** `polars`, `gseapy`, `pydeseq2`, `rpy2`, `torch`/`scikit-learn`/ML libraries, web frameworks (`fastapi`, `flask`), database ORMs, cloud SDKs.
- **R:** `DESeq2` (excluded by BIO-005.1; `edgeR::voomLmFit` + `edgeR` QLF is the approved framework), `Seurat` (single-nucleus QC/aggregation uses Python `anndata`/`scanpy`), `tidyverse` meta-package (avoids unnecessary dependency bloat).
- **Infrastructure:** Docker, WSL, Conda/Mamba, workflow managers (Snakemake/Nextflow).

Adding any excluded tool requires explicit ticket justification and lockfile review.

---

## 11. Capturing Environment Versions in Future Pipeline Manifests

Per `docs/architecture/data-model-and-provenance.md`, every future analysis run (`BIO-007+`) must record exact runtime provenance inside its run manifest JSON:

1. **Git state:** `git rev-parse HEAD` and working-tree dirty flag.
2. **Lockfile integrity:** SHA-256 digests of `uv.lock` and `analysis/renv.lock`.
3. **Runtime snapshots:** Machine-readable JSON output from:
   - `uv run python scripts/verify_python_environment.py --json`
   - `Rscript analysis/scripts/verify_r_environment.R --json`
4. **R session metadata (in R analysis steps):** R version, Bioconductor version, platform, and loaded package versions (`sessionInfo()` / `packageVersion()`).
5. **Random seeds:** Explicit RNG seeds recorded for any stochastic step (such as `fgsea` permutations or diagnostic resampling).

---

## 12. Reproducible Environment vs. Reproducible Scientific Analysis

A verified, locked software environment (`uv.lock` + `analysis/renv.lock`) is **necessary but not sufficient** for reproducible science:

| Dimension | Guaranteed by BIO-006 Environment Foundation? | Additional Requirements (BIO-007+) |
| --- | --- | --- |
| Exact Python/R/Bioconductor package versions | **Yes** (within target OS/architecture) | Periodic lockfile audits; OS-specific numerical tolerance checks |
| Immutable raw data provenance | **No** | SHA-256 checksums, accession/file version pinning, read-only `data/raw/` |
| Valid statistical inference | **No** | Pre-specified models (`statistical-analysis-plan.md`), donor-level design fidelity, negative controls, sensitivity analyses |
| Deterministic stochastic algorithms | **No** | Explicit RNG seeds (`set.seed` / `np.random.default_rng`) logged in run manifests |
| Scientific validity and generalizability | **No** | Independent replication, biological coherence checks, and explicit limitation reporting |

Having passing environment diagnostics and synthetic smoke tests proves **only** that the local software stack is installed, isolated, interoperable, and capable of executing the approved computational primitives—never that any biomedical hypothesis is supported.
