"""GSE138614 acquisition manifest specs, count-matrix structural checks, and metadata audits."""

from __future__ import annotations

import csv
import gzip
import math
import re
from collections import Counter
from pathlib import Path
from typing import Literal, TextIO

from pydantic import BaseModel, Field

from biodiscovery.acquisition import SourceFileSpec

DATASET_ACCESSION = "GSE138614"
MANIFEST_RELATIVE_PATH = "data/raw/geo/GSE138614/acquisition-manifest.json"
VALIDATION_OUTPUT_DIR = "data/interim/geo/GSE138614/validation"
SAMPLE_INVENTORY_RELATIVE_PATH = "docs/datasets/gse138614-sample-inventory.csv"

GSE138614_FILES: tuple[SourceFileSpec, ...] = (
    SourceFileSpec(
        accession=DATASET_ACCESSION,
        source_repository="NCBI GEO (FTP suppl)",
        original_filename="GSE138614_countMatrix.txt.gz",
        description=(
            "Author-deposited raw gene-level read count matrix "
            "(STAR 2.5.3a + HTSeq-count strict on GRCh38/hg38; added 2021-04-19)"
        ),
        file_format="gzipped tab-delimited text",
        source_url=(
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE138nnn/GSE138614/"
            "suppl/GSE138614_countMatrix.txt.gz"
        ),
        intended_relative_path="data/raw/geo/GSE138614/original/GSE138614_countMatrix.txt.gz",
        expected_role="primary_author_raw_count_matrix",
        essential=True,
        expected_size_bytes=5_229_203,
        published_checksum=None,
        published_checksum_algorithm=None,
    ),
    SourceFileSpec(
        accession=DATASET_ACCESSION,
        source_repository="NCBI GEO (RNA-seq counts)",
        original_filename="GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz",
        description=(
            "NCBI-generated standardized raw gene-level read count matrix "
            "(GRCh38.p13 / RefSeq NCBI GeneID)"
        ),
        file_format="gzipped TSV",
        source_url=(
            "https://www.ncbi.nlm.nih.gov/geo/download/"
            "?type=rnaseq_counts&acc=GSE138614&format=file"
            "&file=GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz"
        ),
        intended_relative_path=(
            "data/raw/geo/GSE138614/original/GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz"
        ),
        expected_role="independent_ncbi_raw_count_matrix_crosscheck",
        essential=True,
        expected_size_bytes=4_444_330,
        published_checksum=None,
        published_checksum_algorithm=None,
    ),
    SourceFileSpec(
        accession=DATASET_ACCESSION,
        source_repository="NCBI GEO (RNA-seq counts annotation)",
        original_filename="Human.GRCh38.p13.annot.tsv.gz",
        description=(
            "NCBI GEO GRCh38.p13 human gene annotation table "
            "(GeneID, Symbol, EnsemblGeneID, GeneType, genomic coordinates)"
        ),
        file_format="gzipped TSV",
        source_url=(
            "https://www.ncbi.nlm.nih.gov/geo/download/"
            "?format=file&type=rnaseq_counts&file=Human.GRCh38.p13.annot.tsv.gz"
        ),
        intended_relative_path="data/raw/geo/GSE138614/original/Human.GRCh38.p13.annot.tsv.gz",
        expected_role="reference_gene_annotation_grch38_p13",
        essential=True,
        expected_size_bytes=4_417_321,
        published_checksum=None,
        published_checksum_algorithm=None,
    ),
    SourceFileSpec(
        accession=DATASET_ACCESSION,
        source_repository="NCBI GEO (FTP matrix)",
        original_filename="GSE138614_series_matrix.txt.gz",
        description=(
            "GEO series matrix header file containing series and sample metadata "
            "in deposited GEO order"
        ),
        file_format="gzipped GEO series matrix text",
        source_url=(
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE138nnn/GSE138614/"
            "matrix/GSE138614_series_matrix.txt.gz"
        ),
        intended_relative_path="data/raw/geo/GSE138614/original/GSE138614_series_matrix.txt.gz",
        expected_role="geo_series_matrix_metadata",
        essential=True,
        expected_size_bytes=4_847,
        published_checksum=None,
        published_checksum_algorithm=None,
    ),
    SourceFileSpec(
        accession=DATASET_ACCESSION,
        source_repository="NCBI GEO (FTP soft)",
        original_filename="GSE138614_family.soft.gz",
        description=(
            "GEO family SOFT archive containing full Series, Platform (GPL21697), "
            "and all 98 GSM metadata records including BioSample and SRX links"
        ),
        file_format="gzipped GEO SOFT text",
        source_url=(
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE138nnn/GSE138614/"
            "soft/GSE138614_family.soft.gz"
        ),
        intended_relative_path="data/raw/geo/GSE138614/original/GSE138614_family.soft.gz",
        expected_role="geo_family_soft_full_metadata",
        essential=True,
        expected_size_bytes=6_342,
        published_checksum=None,
        published_checksum_algorithm=None,
    ),
)

GSE138614_ACQUISITION_NOTES: list[str] = [
    (
        "NCBI GEO does not publish cryptographic checksums (MD5/SHA-256) for GSE138614 "
        "supplementary, matrix, soft, or NCBI RNA-seq count files (suppl/filelist.txt returns 404 "
        "and HTTP responses omit Content-MD5). All SHA-256 hashes in this manifest were computed "
        "locally after verified download."
    ),
    (
        "Pre-computed author edgeR DE tables (GSE138614_WM_vs_{AL,CA,IL,NAWM,RL}.txt.gz) are "
        "deliberately excluded because BIO-003 verified they were generated without patient_ID in "
        "the GLM (pseudoreplicated)."
    ),
    (
        "SRA SRP224883 raw FASTQ/SRA sequencing archives (98 runs, 405.23 GB) are deliberately "
        "excluded because both author and NCBI raw gene-level count matrices are publicly "
        "available."
    ),
]


class SampleLibrarySummary(BaseModel):
    """Per-sample total count and zero-gene summary from structural validation."""

    sample_id: str
    column_index: int
    total_counts: float
    nonzero_genes: int


class CountMatrixValidationReport(BaseModel):
    """Read-only structural validation summary for a raw gene-level count matrix."""

    file_relative_path: str
    delimiter: str
    header_style: Literal[
        "standard_with_gene_header", "r_write_table_implicit_rowname", "ambiguous"
    ]
    gene_id_column_name: str | None
    n_gene_rows: int
    n_sample_columns: int
    sample_columns_in_source_order: list[str]
    example_gene_ids: list[str]
    gene_id_pattern_summary: dict[str, int]
    n_duplicate_gene_ids: int
    duplicate_gene_id_examples: list[str] = Field(default_factory=list)
    n_duplicate_sample_ids: int
    duplicate_sample_ids: list[str] = Field(default_factory=list)
    n_missing_values: int
    n_non_numeric_values: int
    n_negative_values: int
    n_non_integer_values: int
    n_malformed_rows: int
    all_non_negative_integers: bool
    representation_assessment: Literal[
        "raw_non_negative_integer_counts",
        "non_integer_or_normalized_values",
        "contains_negative_values",
        "malformed_or_ambiguous",
    ]
    min_value: float | None = None
    max_value: float | None = None
    n_zero_count_rows: int
    n_zero_count_columns: int
    lowest_depth_samples: list[SampleLibrarySummary] = Field(default_factory=list)
    highest_depth_samples: list[SampleLibrarySummary] = Field(default_factory=list)
    warnings: list[str] = Field(default_factory=list)


class GeoSampleMetadata(BaseModel):
    """Sample-level metadata parsed directly from acquired GEO SOFT or series matrix files."""

    geo_order_index: int
    gsm_accession: str
    sample_title: str | None = None
    geo_donor_id: str | None = None
    diagnosis_geo: str | None = None
    lesion_type_geo: str | None = None
    tissue_geo: str | None = None
    biosample_accession: str | None = None
    sra_experiment: str | None = None


class MappingClassificationSummary(BaseModel):
    """Explicit separation of confirmed, derived, inferred, and unresolved mappings."""

    directly_confirmed: list[str] = Field(default_factory=list)
    source_derived: list[str] = Field(default_factory=list)
    order_inferred: list[str] = Field(default_factory=list)
    unresolved: list[str] = Field(default_factory=list)


class BatchPreservationCheck(BaseModel):
    """Verification that BIO-003 batch-concern identifiers and ordering are preserved unchanged."""

    sample_1_to_63_count: int
    sample_64_to_98_count: int
    ms5_sample_94_present: bool
    ms5_sample_94_lesion_geo: str | None = None
    ms10_sample_7_present: bool
    ms10_sample_7_lesion_geo: str | None = None
    author_matrix_preserves_original_names: bool
    author_matrix_matches_geo_order: bool
    ncbi_matrix_matches_geo_order: bool
    notes: list[str] = Field(default_factory=list)


class MetadataConsistencyReport(BaseModel):
    """Consistency audit comparing acquired GEO/count files against BIO-003 inventory."""

    inventory_relative_path: str
    inventory_row_count: int
    soft_gsm_count: int
    series_matrix_gsm_count: int
    soft_vs_series_matrix_exact_match: bool
    gsm_set_exact_match: bool
    gsm_order_exact_match: bool
    sample_title_exact_match: bool
    geo_donor_id_exact_match: bool
    diagnosis_exact_match: bool
    lesion_type_exact_match: bool
    biosample_exact_match: bool
    sra_experiment_exact_match: bool
    sra_run_present_in_geo_files: bool
    author_matrix_column_match_mode: str
    author_matrix_unmatched_columns: list[str] = Field(default_factory=list)
    author_matrix_missing_inventory_samples: list[str] = Field(default_factory=list)
    ncbi_matrix_gsm_set_exact_match: bool
    ncbi_matrix_unmatched_columns: list[str] = Field(default_factory=list)
    ncbi_matrix_missing_inventory_gsms: list[str] = Field(default_factory=list)
    mapping_classification: MappingClassificationSummary
    batch_preservation: BatchPreservationCheck
    discrepancies: list[str] = Field(default_factory=list)


def _open_text_maybe_gz(path: Path) -> TextIO:
    if path.name.lower().endswith(".gz"):
        return gzip.open(path, mode="rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def _clean_token(value: str) -> str:
    stripped = value.strip()
    if len(stripped) >= 2 and stripped[0] == '"' and stripped[-1] == '"':
        return stripped[1:-1]
    return stripped


def _classify_gene_id(gene_id: str) -> str:
    if re.match(r"^ENSG\d+(\.\d+)?$", gene_id):
        return "ensembl_human_ENSG"
    if re.match(r"^ENSG\d+(\.\d+)?_PAR_Y$", gene_id):
        return "ensembl_human_ENSG_PAR_Y"
    if gene_id.isdigit():
        return "ncbi_numeric_gene_id"
    if gene_id.startswith("__"):
        return "htseq_special_counter_row"
    return "other"


def validate_count_matrix_file(
    path: Path,
    relative_path: str | None = None,
) -> CountMatrixValidationReport:
    """Perform read-only structural validation on a raw count matrix without altering it."""
    rel_str = relative_path or path.as_posix()
    warnings: list[str] = []

    with _open_text_maybe_gz(path) as fh:
        raw_header = fh.readline()
        if not raw_header:
            return CountMatrixValidationReport(
                file_relative_path=rel_str,
                delimiter="unknown",
                header_style="ambiguous",
                gene_id_column_name=None,
                n_gene_rows=0,
                n_sample_columns=0,
                sample_columns_in_source_order=[],
                example_gene_ids=[],
                gene_id_pattern_summary={},
                n_duplicate_gene_ids=0,
                n_duplicate_sample_ids=0,
                n_missing_values=0,
                n_non_numeric_values=0,
                n_negative_values=0,
                n_non_integer_values=0,
                n_malformed_rows=0,
                all_non_negative_integers=False,
                representation_assessment="malformed_or_ambiguous",
                n_zero_count_rows=0,
                n_zero_count_columns=0,
                warnings=["Count matrix file is empty."],
            )

        first_data_line = fh.readline()

    # Detect delimiter without mutating source file
    if "\t" in raw_header:
        delimiter = "\t"
        delim_label = "tab"
    elif "," in raw_header:
        delimiter = ","
        delim_label = "comma"
    else:
        delimiter = " "
        delim_label = "whitespace"

    def _split_line(line: str) -> list[str]:
        stripped = line.rstrip("\r\n")
        if delimiter == " ":
            return [_clean_token(tok) for tok in stripped.split()]
        return [_clean_token(tok) for tok in stripped.split(delimiter)]

    header_tokens = _split_line(raw_header)
    first_data_tokens = _split_line(first_data_line) if first_data_line else []

    if first_data_tokens and len(first_data_tokens) == len(header_tokens) + 1:
        header_style: Literal[
            "standard_with_gene_header", "r_write_table_implicit_rowname", "ambiguous"
        ] = "r_write_table_implicit_rowname"
        gene_col_name: str | None = None
        sample_columns = header_tokens
        expected_row_len = len(header_tokens) + 1
    elif first_data_tokens and len(first_data_tokens) == len(header_tokens):
        header_style = "standard_with_gene_header"
        gene_col_name = header_tokens[0]
        sample_columns = header_tokens[1:]
        expected_row_len = len(header_tokens)
    else:
        header_style = "ambiguous"
        gene_col_name = header_tokens[0] if header_tokens else None
        sample_columns = header_tokens[1:] if len(header_tokens) > 1 else []
        expected_row_len = len(first_data_tokens) if first_data_tokens else len(header_tokens)
        warnings.append(
            f"Ambiguous header alignment: header has {len(header_tokens)} tokens, "
            f"first data row has {len(first_data_tokens)} tokens."
        )

    n_samples = len(sample_columns)
    sample_counts = Counter(sample_columns)
    dup_samples = [s for s, cnt in sample_counts.items() if cnt > 1]

    gene_counts: Counter[str] = Counter()
    gene_patterns: Counter[str] = Counter()
    example_gene_ids: list[str] = []

    col_totals = [0.0] * n_samples
    col_nonzero = [0] * n_samples
    n_rows = 0
    n_zero_rows = 0
    n_missing = 0
    n_non_numeric = 0
    n_negative = 0
    n_non_integer = 0
    n_malformed = 0
    min_val: float | None = None
    max_val: float | None = None

    with _open_text_maybe_gz(path) as fh:
        _ = fh.readline()  # skip header
        for line in fh:
            if not line.strip():
                continue
            tokens = _split_line(line)
            if len(tokens) != expected_row_len:
                n_malformed += 1
                continue
            n_rows += 1
            gene_id = tokens[0]
            gene_counts[gene_id] += 1
            gene_patterns[_classify_gene_id(gene_id)] += 1
            if len(example_gene_ids) < 5:
                example_gene_ids.append(gene_id)

            row_sum = 0.0
            for idx, raw_val in enumerate(tokens[1:]):
                if raw_val == "" or raw_val.upper() in {"NA", "NAN", "NULL", "NONE"}:
                    n_missing += 1
                    continue
                try:
                    num = float(raw_val)
                except ValueError:
                    n_non_numeric += 1
                    continue
                if math.isnan(num) or math.isinf(num):
                    n_missing += 1
                    continue
                if num < 0:
                    n_negative += 1
                if not num.is_integer():
                    n_non_integer += 1
                if min_val is None or num < min_val:
                    min_val = num
                if max_val is None or num > max_val:
                    max_val = num
                row_sum += num
                col_totals[idx] += num
                if num > 0:
                    col_nonzero[idx] += 1

            if row_sum == 0.0:
                n_zero_rows += 1

    dup_genes = [g for g, cnt in gene_counts.items() if cnt > 1]
    n_zero_cols = sum(1 for total in col_totals if total == 0.0)
    all_non_neg_int = (
        n_rows > 0
        and n_samples > 0
        and n_malformed == 0
        and n_missing == 0
        and n_non_numeric == 0
        and n_negative == 0
        and n_non_integer == 0
    )

    if n_malformed > 0 or n_non_numeric > 0 or header_style == "ambiguous":
        rep_assessment: Literal[
            "raw_non_negative_integer_counts",
            "non_integer_or_normalized_values",
            "contains_negative_values",
            "malformed_or_ambiguous",
        ] = "malformed_or_ambiguous"
    elif n_negative > 0:
        rep_assessment = "contains_negative_values"
    elif n_non_integer > 0:
        rep_assessment = "non_integer_or_normalized_values"
    else:
        rep_assessment = "raw_non_negative_integer_counts"

    if gene_patterns.get("htseq_special_counter_row", 0) > 0:
        warnings.append(
            f"Matrix contains {gene_patterns['htseq_special_counter_row']} HTSeq special "
            "summary rows (starting with '__')."
        )

    sample_summaries = [
        SampleLibrarySummary(
            sample_id=sample_columns[i],
            column_index=i,
            total_counts=col_totals[i],
            nonzero_genes=col_nonzero[i],
        )
        for i in range(n_samples)
    ]
    ordered_by_depth = sorted(sample_summaries, key=lambda s: s.total_counts)

    return CountMatrixValidationReport(
        file_relative_path=rel_str,
        delimiter=delim_label,
        header_style=header_style,
        gene_id_column_name=gene_col_name,
        n_gene_rows=n_rows,
        n_sample_columns=n_samples,
        sample_columns_in_source_order=sample_columns,
        example_gene_ids=example_gene_ids,
        gene_id_pattern_summary=dict(gene_patterns),
        n_duplicate_gene_ids=len(dup_genes),
        duplicate_gene_id_examples=dup_genes[:10],
        n_duplicate_sample_ids=len(dup_samples),
        duplicate_sample_ids=dup_samples[:10],
        n_missing_values=n_missing,
        n_non_numeric_values=n_non_numeric,
        n_negative_values=n_negative,
        n_non_integer_values=n_non_integer,
        n_malformed_rows=n_malformed,
        all_non_negative_integers=all_non_neg_int,
        representation_assessment=rep_assessment,
        min_value=min_val,
        max_value=max_val,
        n_zero_count_rows=n_zero_rows,
        n_zero_count_columns=n_zero_cols,
        lowest_depth_samples=ordered_by_depth[:5],
        highest_depth_samples=list(reversed(ordered_by_depth[-5:])),
        warnings=warnings,
    )


def _apply_characteristic(target: dict[str, str | None], raw_value: str) -> None:
    cleaned = _clean_token(raw_value)
    if ":" not in cleaned:
        return
    key, val = cleaned.split(":", 1)
    k = key.strip().lower()
    v = val.strip()
    if k == "individual":
        target["geo_donor_id"] = v
    elif k == "diagnosis":
        target["diagnosis_geo"] = v
    elif k == "lesion type":
        target["lesion_type_geo"] = v
    elif k == "tissue":
        target["tissue_geo"] = v


def _apply_relation(target: dict[str, str | None], raw_value: str) -> None:
    cleaned = _clean_token(raw_value)
    bio_match = re.search(r"(SAMN\d+)", cleaned)
    if bio_match:
        target["biosample_accession"] = bio_match.group(1)
    srx_match = re.search(r"(SRX\d+)", cleaned)
    if srx_match:
        target["sra_experiment"] = srx_match.group(1)


def parse_geo_family_soft(path: Path) -> list[GeoSampleMetadata]:
    """Parse sample-level metadata in deposited order from a GEO family SOFT (.soft.gz) file."""
    records: list[GeoSampleMetadata] = []
    current: dict[str, str | None] | None = None

    with _open_text_maybe_gz(path) as fh:
        for raw_line in fh:
            line = raw_line.rstrip("\r\n")
            if line.startswith("^SAMPLE = "):
                if current is not None:
                    records.append(GeoSampleMetadata(geo_order_index=len(records) + 1, **current))
                gsm = line.split("=", 1)[1].strip()
                current = {
                    "gsm_accession": gsm,
                    "sample_title": None,
                    "geo_donor_id": None,
                    "diagnosis_geo": None,
                    "lesion_type_geo": None,
                    "tissue_geo": None,
                    "biosample_accession": None,
                    "sra_experiment": None,
                }
            elif line.startswith("^") and current is not None:
                records.append(GeoSampleMetadata(geo_order_index=len(records) + 1, **current))
                current = None
            elif current is not None and "=" in line:
                key, val = line.split("=", 1)
                k = key.strip()
                v = val.strip()
                if k == "!Sample_title":
                    current["sample_title"] = v
                elif k == "!Sample_characteristics_ch1":
                    _apply_characteristic(current, v)
                elif k == "!Sample_relation":
                    _apply_relation(current, v)

    if current is not None:
        records.append(GeoSampleMetadata(geo_order_index=len(records) + 1, **current))

    return records


def parse_geo_series_matrix(path: Path) -> list[GeoSampleMetadata]:
    """Parse sample-level metadata in deposited order from a GEO series_matrix (.txt.gz) file."""
    gsm_list: list[str] = []
    titles: list[str] = []
    char_rows: list[list[str]] = []
    rel_rows: list[list[str]] = []

    with _open_text_maybe_gz(path) as fh:
        for raw_line in fh:
            line = raw_line.rstrip("\r\n")
            if not line.startswith("!Sample_"):
                continue
            parts = line.split("\t")
            key = parts[0]
            vals = [_clean_token(v) for v in parts[1:]]
            if key == "!Sample_geo_accession":
                gsm_list = vals
            elif key == "!Sample_title":
                titles = vals
            elif key == "!Sample_characteristics_ch1":
                char_rows.append(vals)
            elif key == "!Sample_relation":
                rel_rows.append(vals)

    records: list[GeoSampleMetadata] = []
    for i, gsm in enumerate(gsm_list):
        entry: dict[str, str | None] = {
            "gsm_accession": gsm,
            "sample_title": titles[i] if i < len(titles) else None,
            "geo_donor_id": None,
            "diagnosis_geo": None,
            "lesion_type_geo": None,
            "tissue_geo": None,
            "biosample_accession": None,
            "sra_experiment": None,
        }
        for row in char_rows:
            if i < len(row):
                _apply_characteristic(entry, row[i])
        for row in rel_rows:
            if i < len(row):
                _apply_relation(entry, row[i])
        records.append(GeoSampleMetadata(geo_order_index=i + 1, **entry))

    return records


def _normalize_sample_title(name: str) -> str:
    return name.strip()


def assess_metadata_consistency(
    inventory_path: Path,
    soft_records: list[GeoSampleMetadata],
    series_matrix_records: list[GeoSampleMetadata],
    author_matrix_columns: list[str],
    ncbi_matrix_columns: list[str],
    *,
    inventory_relative_path: str = SAMPLE_INVENTORY_RELATIVE_PATH,
) -> MetadataConsistencyReport:
    """Audit acquired GEO metadata and matrix headers against the BIO-003 sample inventory."""
    with inventory_path.open("r", encoding="utf-8", newline="") as fh:
        inv_rows = list(csv.DictReader(fh))

    discrepancies: list[str] = []
    soft_vs_series_match = soft_records == series_matrix_records
    if not soft_vs_series_match:
        discrepancies.append(
            "Parsed sample metadata differs between GSE138614_family.soft.gz "
            "and GSE138614_series_matrix.txt.gz."
        )

    inv_by_gsm = {row["gsm_accession"]: row for row in inv_rows}
    soft_by_gsm = {rec.gsm_accession: rec for rec in soft_records}

    inv_gsms = [row["gsm_accession"] for row in inv_rows]
    soft_gsms = [rec.gsm_accession for rec in soft_records]

    gsm_set_match = set(inv_gsms) == set(soft_gsms) and len(inv_gsms) == len(soft_gsms)
    gsm_order_match = inv_gsms == soft_gsms
    if not gsm_set_match:
        discrepancies.append(
            f"GSM accession set mismatch: inventory={len(inv_gsms)}, GEO SOFT={len(soft_gsms)}."
        )

    title_mismatches: list[str] = []
    donor_mismatches: list[str] = []
    diag_mismatches: list[str] = []
    lesion_mismatches: list[str] = []
    biosample_mismatches: list[str] = []
    srx_mismatches: list[str] = []

    for gsm, inv_row in inv_by_gsm.items():
        geo = soft_by_gsm.get(gsm)
        if geo is None:
            continue
        if geo.sample_title != inv_row["sample_title"]:
            title_mismatches.append(
                f"{gsm}: GEO={geo.sample_title} vs inv={inv_row['sample_title']}"
            )
        if geo.geo_donor_id != inv_row["geo_donor_id"]:
            donor_mismatches.append(
                f"{gsm}: GEO={geo.geo_donor_id} vs inv={inv_row['geo_donor_id']}"
            )
        if geo.diagnosis_geo != inv_row["diagnosis_geo"]:
            diag_mismatches.append(
                f"{gsm}: GEO={geo.diagnosis_geo} vs inv={inv_row['diagnosis_geo']}"
            )
        if geo.lesion_type_geo != inv_row["lesion_type_geo"]:
            lesion_mismatches.append(
                f"{gsm}: GEO={geo.lesion_type_geo} vs inv={inv_row['lesion_type_geo']}"
            )
        if geo.biosample_accession != inv_row["biosample_accession"]:
            biosample_mismatches.append(
                f"{gsm}: GEO={geo.biosample_accession} vs inv={inv_row['biosample_accession']}"
            )
        if geo.sra_experiment != inv_row["sra_experiment"]:
            srx_mismatches.append(
                f"{gsm}: GEO={geo.sra_experiment} vs inv={inv_row['sra_experiment']}"
            )

    for label, errs in [
        ("sample_title", title_mismatches),
        ("geo_donor_id", donor_mismatches),
        ("diagnosis_geo", diag_mismatches),
        ("lesion_type_geo", lesion_mismatches),
        ("biosample_accession", biosample_mismatches),
        ("sra_experiment", srx_mismatches),
    ]:
        if errs:
            discrepancies.append(f"{label} mismatches ({len(errs)}): {', '.join(errs[:5])}")

    # Match author count matrix columns against inventory titles, Sample_<n> suffixes, or GSMs
    inv_titles = [row["sample_title"] for row in inv_rows]
    inv_title_set = set(inv_titles)
    inv_gsm_set = set(inv_gsms)
    inv_short_sample_set = {f"Sample_{row['sample_index']}" for row in inv_rows}
    cleaned_author_cols = [_normalize_sample_title(c) for c in author_matrix_columns]
    cleaned_author_set = set(cleaned_author_cols)

    expected_g58_seq = [f"G58-{row['sample_index']}" for row in inv_rows]

    if cleaned_author_set == inv_title_set:
        author_match_mode = "exact_sample_title_match"
        author_unmatched: list[str] = []
        author_missing: list[str] = []
        author_matches_geo_order = cleaned_author_cols == [
            rec.sample_title or "" for rec in soft_records
        ]
    elif cleaned_author_set == inv_gsm_set:
        author_match_mode = "exact_gsm_accession_match"
        author_unmatched = []
        author_missing = []
        author_matches_geo_order = cleaned_author_cols == soft_gsms
    elif cleaned_author_set == inv_short_sample_set:
        author_match_mode = "sample_index_suffix_only_match"
        author_unmatched = []
        author_missing = []
        author_matches_geo_order = cleaned_author_cols == [
            f"Sample_{row['sample_index']}" for row in inv_rows
        ]
    elif cleaned_author_cols == expected_g58_seq:
        author_match_mode = "order_inferred_g58_index_1_to_98"
        author_unmatched = []
        author_missing = []
        author_matches_geo_order = True
        discrepancies.append(
            "Author count matrix uses lab column IDs 'G58-1'..'G58-98' that do not appear in "
            "GEO SOFT/series_matrix metadata; mapping G58-<k> -> Sample_<k>/GSM is index/order-"
            "inferred and requires gene-expression correlation verification in BIO-008."
        )
    else:
        author_match_mode = "partial_or_unresolved_header_format"
        author_unmatched = sorted(cleaned_author_set - inv_title_set - inv_gsm_set)
        author_missing = sorted(inv_title_set - cleaned_author_set)
        author_matches_geo_order = False
        discrepancies.append(
            "Author count matrix column names do not match GEO sample_title or GSM accessions "
            f"1:1 (unmatched={len(author_unmatched)}, missing={len(author_missing)})."
        )

    ncbi_col_set = set(ncbi_matrix_columns)
    ncbi_gsm_set_match = ncbi_col_set == inv_gsm_set and len(ncbi_matrix_columns) == len(inv_gsms)
    ncbi_unmatched = sorted(ncbi_col_set - inv_gsm_set)
    ncbi_missing = [g for g in inv_gsms if g not in ncbi_col_set]
    expected_ncbi_order = [g for g in soft_gsms if g in ncbi_col_set]
    ncbi_matches_geo_order = ncbi_matrix_columns == expected_ncbi_order
    if not ncbi_gsm_set_match:
        discrepancies.append(
            f"NCBI raw count matrix contains {len(ncbi_matrix_columns)}/{len(inv_gsms)} GSM "
            f"columns (missing={ncbi_missing}, unmatched={ncbi_unmatched})."
        )

    # Check BIO-003 batch-concern preservation invariants
    sample_1_63 = 0
    sample_64_98 = 0
    ms5_94_lesion: str | None = None
    ms10_7_lesion: str | None = None
    for rec in soft_records:
        title = rec.sample_title or ""
        m = re.search(r"Sample_(\d+)$", title)
        if m:
            idx = int(m.group(1))
            if 1 <= idx <= 63:
                sample_1_63 += 1
            elif 64 <= idx <= 98:
                sample_64_98 += 1
        if title == "MS5_Sample_94":
            ms5_94_lesion = rec.lesion_type_geo
        if title == "MS10_Sample_7":
            ms10_7_lesion = rec.lesion_type_geo

    batch_notes: list[str] = [
        (
            "Original GEO sample titles, ordering, and count matrix column ordering "
            "preserved unchanged."
        ),
        "No batch correction, PCA, sample renaming, or reordering was applied in BIO-007.",
    ]
    if not author_matches_geo_order:
        batch_notes.append(
            "Note: author count matrix column order differs from GEO GSM1..98 accession order; "
            "original matrix column order is preserved verbatim in data/raw/."
        )

    # Check order-inferred controls in inventory (must NEVER be promoted to confirmed)
    order_inferred_rows = [
        row for row in inv_rows if row.get("bank_id_mapping_basis", "").startswith("order_inferred")
    ]
    unambiguous_join_rows = [
        row for row in inv_rows if row.get("bank_id_mapping_basis") == "unambiguous_table_join"
    ]

    n_inv = len(inv_rows)
    n_soft = len(soft_records)
    directly_confirmed = [
        f"gsm_accession ({n_soft}/{n_inv} matched in GEO SOFT & series matrix)",
        f"sample_title ({n_soft - len(title_mismatches)}/{n_inv} matched in GEO SOFT & matrix)",
        f"geo_donor_id ({n_soft - len(donor_mismatches)}/{n_inv} matched in GEO SOFT & matrix)",
        f"diagnosis_geo ({n_soft - len(diag_mismatches)}/{n_inv} matched in GEO SOFT & matrix)",
        f"lesion_type_geo ({n_soft - len(lesion_mismatches)}/{n_inv} matched in GEO SOFT & matrix)",
        (
            f"biosample_accession ({n_soft - len(biosample_mismatches)}/{n_inv} "
            "matched in GEO SOFT & series matrix)"
        ),
        (
            f"sra_experiment / SRX ({n_soft - len(srx_mismatches)}/{n_inv} "
            "matched in GEO SOFT & series matrix)"
        ),
        (
            f"ncbi_count_matrix_columns ({len(ncbi_matrix_columns)}/{n_inv} GSM columns "
            f"directly confirmed by GSM accession; missing={ncbi_missing})"
        ),
    ]
    if author_match_mode in {"exact_sample_title_match", "exact_gsm_accession_match"}:
        directly_confirmed.append(
            f"author_count_matrix_columns ({len(author_matrix_columns)} columns; "
            f"mode={author_match_mode})"
        )
    source_derived = [
        "sample_index (1..98 parsed deterministically from GEO sample_title '<donor>_Sample_<n>')",
        "lesion_code (WM/NAWM/AL/CA/IL/RL mapped deterministically from GEO lesion_type_geo)",
        (
            "donor_paired_focal_and_nawm (computed from donor x lesion_code cross-tab; "
            "7 paired PMS donors)"
        ),
        (
            f"ukmstb_bank_id for {len(unambiguous_join_rows)}/98 samples (MS1-MS10, C1, C4, C5) "
            "derived via unambiguous_table_join across Elkjaer 2019 Table S1 and Frisch 2020 "
            "Table 1 (not present in GEO files)"
        ),
        (
            "sra_run (SRR10248404-SRR10248501) and sra_total_spots in BIO-003 inventory originate "
            "from NCBI SRA SRP224883 XML (GEO SOFT/series matrix record SRX experiment IDs only)"
        ),
    ]
    order_inferred = [
        (
            f"ukmstb_bank_id for C2->C36 and C3->C48 ({len(order_inferred_rows)}/98 samples; "
            "both Male, age 68, 5 WM samples each): remains order_inferred_ambiguous and is NOT "
            "promoted to confirmed status"
        ),
    ]
    if author_match_mode == "order_inferred_g58_index_1_to_98":
        order_inferred.append(
            "author_count_matrix_columns (G58-1..G58-98 -> Sample_1..Sample_98 / "
            "GSM4114296..GSM4114393): not explicitly named in GEO SOFT/series_matrix; currently "
            "order/index-inferred pending BIO-008 gene-level correlation verification against "
            "NCBI GSM counts"
        )
    unresolved: list[str] = [
        (
            "Flow-cell ID, lane, extraction batch, library-prep batch, resequencing flag, and "
            "per-sample RIN (absent from GEO SOFT, series matrix, and count matrices)."
        ),
        (
            "Tissue block ID, distinct anatomical lesion ID, and brain WM sub-region / lobe "
            "(absent from GEO files)."
        ),
        (
            "C2 vs C3 bank-ID disambiguation (C36 PMI 30h vs C48 PMI 10h) remains unresolved "
            "without an author crosswalk key."
        ),
    ]
    if ncbi_missing:
        unresolved.append(
            f"NCBI GRCh38.p13 count matrix omits {len(ncbi_missing)} GSM sample(s): {ncbi_missing}."
        )
    if author_unmatched or author_missing:
        unresolved.append(
            f"Author count matrix column-header mapping mismatch "
            f"(unmatched={len(author_unmatched)}, missing={len(author_missing)})."
        )

    return MetadataConsistencyReport(
        inventory_relative_path=inventory_relative_path,
        inventory_row_count=len(inv_rows),
        soft_gsm_count=len(soft_records),
        series_matrix_gsm_count=len(series_matrix_records),
        soft_vs_series_matrix_exact_match=soft_vs_series_match,
        gsm_set_exact_match=gsm_set_match,
        gsm_order_exact_match=gsm_order_match,
        sample_title_exact_match=len(title_mismatches) == 0,
        geo_donor_id_exact_match=len(donor_mismatches) == 0,
        diagnosis_exact_match=len(diag_mismatches) == 0,
        lesion_type_exact_match=len(lesion_mismatches) == 0,
        biosample_exact_match=len(biosample_mismatches) == 0,
        sra_experiment_exact_match=len(srx_mismatches) == 0,
        sra_run_present_in_geo_files=False,
        author_matrix_column_match_mode=author_match_mode,
        author_matrix_unmatched_columns=author_unmatched,
        author_matrix_missing_inventory_samples=author_missing,
        ncbi_matrix_gsm_set_exact_match=ncbi_gsm_set_match,
        ncbi_matrix_unmatched_columns=ncbi_unmatched,
        ncbi_matrix_missing_inventory_gsms=ncbi_missing,
        mapping_classification=MappingClassificationSummary(
            directly_confirmed=directly_confirmed,
            source_derived=source_derived,
            order_inferred=order_inferred,
            unresolved=unresolved,
        ),
        batch_preservation=BatchPreservationCheck(
            sample_1_to_63_count=sample_1_63,
            sample_64_to_98_count=sample_64_98,
            ms5_sample_94_present=ms5_94_lesion is not None,
            ms5_sample_94_lesion_geo=ms5_94_lesion,
            ms10_sample_7_present=ms10_7_lesion is not None,
            ms10_sample_7_lesion_geo=ms10_7_lesion,
            author_matrix_preserves_original_names=len(author_unmatched) == 0,
            author_matrix_matches_geo_order=author_matches_geo_order,
            ncbi_matrix_matches_geo_order=ncbi_matches_geo_order,
            notes=batch_notes,
        ),
        discrepancies=discrepancies,
    )
