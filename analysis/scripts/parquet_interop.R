#!/usr/bin/env Rscript
# Minimal synthetic Python <-> R Parquet round-trip verification script.

if (!any(grepl("renv/library", gsub("\\\\", "/", .libPaths()), fixed = TRUE))) {
  if (file.exists(file.path("analysis", "renv", "activate.R"))) {
    local({
      old_wd <- setwd("analysis")
      on.exit(setwd(old_wd), add = TRUE)
      invisible(capture.output(suppressMessages(source(file.path("renv", "activate.R")))))
    })
  }
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript parquet_interop.R <input_parquet> <output_parquet>")
}

input_path <- args[[1]]
output_path <- args[[2]]

suppressPackageStartupMessages(library(arrow))

df <- arrow::read_parquet(input_path)
if (!is.data.frame(df) || nrow(df) == 0) {
  stop("Failed to read non-empty data frame from input Parquet file.")
}

expected_cols <- c("feature_id", "donor_id", "raw_count", "metric_value", "included")
missing_cols <- setdiff(expected_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing expected columns:", paste(missing_cols, collapse = ", ")))
}

# Preserve exact columns and add one deterministic integer verification column from R
df$r_verified_row <- seq_len(nrow(df))
arrow::write_parquet(df, output_path)
cat(sprintf("Parquet interop OK: read %d rows, wrote %s\n", nrow(df), output_path))
