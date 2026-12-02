# BioDiscovery

**An open-source computational biology and bioinformatics research platform for investigating disease mechanisms, prioritizing therapeutic targets, and evaluating drug-repurposing hypotheses.**

> **Status:** Active early-stage development. Core scientific methodology, public cohort evaluations, statistical pipeline architecture, and reproducible dual-runtime environments are currently being built and audited on development branches before the first public pipeline release.

---

## Vision & Purpose

Modern transcriptomic and multi-omic datasets contain deep signals about disease biology, yet turning raw public sequencing studies into trustworthy therapeutic hypotheses requires strict statistical discipline, transparent data provenance, and reproducible software engineering.

**BioDiscovery** is being built as an end-to-end research workbench that bridges rigorous bioinformatics analysis with clean software architecture:

- **Cohort & Dataset Assessment:** Structured evaluation of public transcriptomic studies (experimental design, donor pairing, batch structure, power boundaries, and replication suitability) before running a single statistical test.
- **Reproducible Expression & Pathway Analysis:** Donor-level differential expression, cell-type-resolved pseudobulk aggregation, rank-based pathway enrichment, and sensitivity/latent-variation diagnostics across independent cohorts.
- **Target & Drug-Repurposing Hypothesis Generation:** Evidence-backed prioritization of candidate molecular targets and perturbation-reversal hypotheses designed for transparent human review.
- **Interactive Exploration & Reporting (Planned):** A clean web interface and API layer for inspecting datasets, expression signatures, enriched pathways, target evidence, and reproducible run reports.

---

## Initial Research Focus: Multiple Sclerosis (MS)

The first research track focuses on **Multiple Sclerosis (MS)**—specifically investigating inflammatory processes, glial dysregulation, and transcriptional programs associated with focal white-matter and chronic active lesions.

The initial analysis program pairs complementary public human CNS datasets:
- **Bulk RNA-seq** across paired focal white-matter lesion states and normal-appearing white matter (NAWM) to characterize donor-controlled lesion transcriptional signatures.
- **Single-nucleus RNA-seq (snRNA-seq)** aggregated to donor-level pseudobulk profiles across CNS cell types to assess cellular specificity and cross-cohort consistency.

---

## Scientific Integrity Principles

BioDiscovery is engineered around explicit methodological guardrails:

- **Hypotheses, not clinical claims:** Target rankings, pathway enrichments, and repurposing candidates are computational hypotheses for further experimental validation—never clinical or therapeutic claims.
- **Observational rigor:** Differential expression and co-expression associations are clearly distinguished from causal mechanisms, and sample-size/confounding limitations are documented upfront.
- **Donor-level inference:** Statistical modeling respects biological replicates (donors) rather than treating repeated tissue biopsies or single nuclei as independent observations.
- **End-to-end provenance:** Every pipeline execution will record exact dataset accessions, checksums, filtering criteria, model specifications, random seeds, Git revisions, and locked package manifests.

---

## Planned Architecture & Technical Stack

BioDiscovery separates data engineering and statistical inference into two isolated, lockfile-pinned runtimes communicating through versioned **Apache Parquet** and **JSON** artifacts:

| Layer | Planned Technology | Role |
| :--- | :--- | :--- |
| **Data & Single-Cell Pipeline (Python)** | Python 3.12, `uv`, Pandas, PyArrow, NumPy, SciPy, Pydantic, AnnData, Scanpy, Matplotlib | Data acquisition, schema validation, provenance manifests, snRNA-seq QC & pseudobulk aggregation, QC visualization |
| **Statistical Inference (R / Bioconductor)** | R, `renv`, Bioconductor, `edgeR`, `limma`, `fgsea`, `sva`, `arrow`, `testthat` | Bulk & pseudobulk differential expression (`voomLmFit` + quasi-likelihood cross-checks), rank-based pathway enrichment, latent-variation diagnostics |
| **Interchange & Storage** | Apache Parquet, JSON manifests, HDF5 / `.h5ad` | Language-agnostic, typed intermediate artifacts with explicit provenance |
| **Application Layer (Planned)** | FastAPI, TypeScript, React | Modular API and interactive research interface for exploring cohorts, results, and reports |

---

## Roadmap Snapshot

1. **Foundation & Methodology** *(in progress)* — Initial MS research scope, rigorous dataset suitability audits, statistical analysis specification, and locked Python/R reproducibility foundation.
2. **Core Bioinformatics Pipelines** *(next)* — Automated data ingestion, checksum verification, QC & exploratory diagnostics, paired bulk DE, snRNA-seq pseudobulk DE, and pathway enrichment.
3. **Target & Repurposing Evidence** *(planned)* — Multi-source target prioritization, compound signature evaluation, and structured evidence synthesis.
4. **Research Platform & UI** *(planned)* — Backend API, interactive visualization workflows, and reproducible report generation.

---

## Follow Along

Public code, methodology specifications, and reproducible analysis releases will be published incrementally to `main` as each milestone passes scientific and engineering verification.
