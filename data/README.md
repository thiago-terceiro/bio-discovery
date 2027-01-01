# Local Scientific Data Directory

This directory stores local biomedical datasets and derived computational artifacts. **Large files and downloaded datasets are excluded from Git via `.gitignore`.**

## Subdirectories

| Directory | Purpose |
| :--- | :--- |
| `raw/` | Immutable original files downloaded from official sources (e.g., NCBI GEO) |
| `interim/` | Intermediate cleaned, validated, or QC-annotated artifacts |
| `processed/` | Analysis-ready matrices (e.g., Parquet, HDF5 / `.h5ad`) |
| `external/` | Reference annotations, pathway gene sets, identifier mappings, and external knowledge bases |

## Provenance Rules (Enforced from Phase 1 / `BIO-006`)

Every dataset stored locally must have a corresponding provenance record documenting:

1. Dataset identifier (e.g., GEO accession)
2. Official source URL and access/licensing conditions
3. Version or retrieval timestamp
4. Cryptographic checksum (e.g., SHA-256) where practical
5. Sample metadata and processing configuration
