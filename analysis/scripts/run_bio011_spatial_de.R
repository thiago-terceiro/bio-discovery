#!/usr/bin/env Rscript
# BIO-011 R runner: Donor x Niche voomLmFit spatial DE + locked program fgsea & paired tests.

args <- commandArgs(trailingOnly = TRUE)
bio011_dir <- NULL
config_json <- NULL
i <- 1L
while (i <= length(args)) {
  if (args[i] == "--bio011-dir" && i < length(args)) {
    bio011_dir <- args[i + 1L]
    i <- i + 2L
  } else if (args[i] == "--config-json" && i < length(args)) {
    config_json <- args[i + 1L]
    i <- i + 2L
  } else {
    i <- i + 1L
  }
}
if (is.null(bio011_dir) || !dir.exists(bio011_dir)) {
  stop("Must supply a valid --bio011-dir directory.")
}
if (is.null(config_json) || !file.exists(config_json)) {
  stop("Must supply a valid --config-json file.")
}

if (!any(grepl("renv/library", gsub("\\\\", "/", .libPaths()), fixed = TRUE))) {
  if (file.exists(file.path("analysis", "renv", "activate.R"))) {
    local({
      old_wd <- setwd("analysis")
      on.exit(setwd(old_wd), add = TRUE)
      invisible(capture.output(suppressMessages(source(file.path("renv", "activate.R")))))
    })
  }
}

suppressPackageStartupMessages({
  library(arrow)
  library(edgeR)
  library(fgsea)
  library(jsonlite)
  library(limma)
})

source(file.path("analysis", "R", "bio011_spatial_functions.R"))

cfg <- jsonlite::fromJSON(config_json, simplifyVector = TRUE)
de_out_dir <- file.path(bio011_dir, "spatial_de_results")
dir.create(de_out_dir, recursive = TRUE, showWarnings = FALSE)

# Helper to read Parquet count matrix with first column `gene_symbol`
read_counts_mat <- function(parquet_path) {
  df <- as.data.frame(arrow::read_parquet(parquet_path))
  genes <- as.character(df$gene_symbol)
  mat <- as.matrix(df[, setdiff(colnames(df), "gene_symbol"), drop = FALSE])
  rownames(mat) <- genes
  mat
}

full_counts <- read_counts_mat(cfg$donor_counts_parquet)
full_meta <- utils::read.csv(cfg$donor_meta_csv, stringsAsFactors = FALSE)
block_counts <- read_counts_mat(cfg$block_counts_parquet)
block_meta <- utils::read.csv(cfg$block_meta_csv, stringsAsFactors = FALSE)

# Run chip-by-lesion confounding guard on MS Donor x Niche metadata
ms_meta <- full_meta[full_meta$condition == "MS", , drop = FALSE]
chip_check <- detect_r_chip_confounding(ms_meta)

program_list <- cfg$locked_program_gene_lists
all_fgsea <- list()
all_diag <- list(chip_confounding_audit = chip_check)

run_subset <- function(cohort_set, donor_subset, meta_src, counts_src, export_de = TRUE) {
  sub_meta <- meta_src[
    meta_src$donor_id %in% donor_subset & meta_src$niche %in% c("PPWM", "LR", "LC"),
    ,
    drop = FALSE
  ]
  sub_meta <- sub_meta[order(sub_meta$donor_id, factor(sub_meta$niche, levels = c("PPWM", "LR", "LC"))), ]
  sub_counts <- counts_src[, as.character(sub_meta$donor_niche_id), drop = FALSE]
  res <- run_spatial_donor_niche_voom(
    counts_mat = sub_counts,
    meta_df = sub_meta,
    cohort_set = cohort_set,
    program_list = program_list,
    run_fgsea = TRUE
  )
  if (isTRUE(export_de)) {
    for (cname in names(res$de_tables)) {
      stem <- sprintf("%s__%s_de", cohort_set, cname)
      utils::write.csv(
        res$de_tables[[cname]],
        file.path(de_out_dir, paste0(stem, ".csv")),
        row.names = FALSE
      )
      arrow::write_parquet(
        res$de_tables[[cname]],
        file.path(de_out_dir, paste0(stem, ".parquet"))
      )
    }
  }
  all_fgsea[[cohort_set]] <<- res$fgsea_table
  all_diag[[cohort_set]] <<- res$diagnostics
  res
}

primary_donors <- as.character(cfg$primary_non_overlap_donors)
msca_donors <- as.character(cfg$msca_only_donors)
shared_donors <- as.character(cfg$shared_cohort_donors)

run_subset("primary_non_overlap_N6", primary_donors, full_meta, full_counts, export_de = TRUE)
run_subset("msca_only_N5", msca_donors, full_meta, full_counts, export_de = TRUE)
run_subset("shared_cohort_N7", shared_donors, full_meta, full_counts, export_de = TRUE)

# MS377 block sensitivity matrices (A2D2-only and A2D4-only, N=6 non-overlapping)
for (blk_key in names(cfg$ms377_sensitivity_files)) {
  info <- cfg$ms377_sensitivity_files[[blk_key]]
  b_counts <- read_counts_mat(info$counts_parquet)
  b_meta <- utils::read.csv(info$meta_csv, stringsAsFactors = FALSE)
  b_meta <- b_meta[order(b_meta$donor_id, factor(b_meta$niche, levels = c("PPWM", "LR", "LC"))), ]
  b_counts <- b_counts[, as.character(b_meta$donor_niche_id), drop = FALSE]
  res_b <- run_spatial_donor_niche_voom(
    counts_mat = b_counts,
    meta_df = b_meta,
    cohort_set = blk_key,
    program_list = program_list,
    run_fgsea = TRUE
  )
  all_fgsea[[blk_key]] <- res_b$fgsea_table
  all_diag[[blk_key]] <- res_b$diagnostics
}

# Strict MT <= 25% sensitivity (N=5 non-overlapping donors excluding MS94)
if (!is.null(cfg$strict_mt25_sensitivity_file)) {
  st_info <- cfg$strict_mt25_sensitivity_file
  st_counts <- read_counts_mat(st_info$counts_parquet)
  st_meta <- utils::read.csv(st_info$meta_csv, stringsAsFactors = FALSE)
  st_meta <- st_meta[order(st_meta$donor_id, factor(st_meta$niche, levels = c("PPWM", "LR", "LC"))), ]
  st_counts <- st_counts[, as.character(st_meta$donor_niche_id), drop = FALSE]
  res_st <- run_spatial_donor_niche_voom(
    counts_mat = st_counts,
    meta_df = st_meta,
    cohort_set = "strict_mt25_qc_N5",
    program_list = program_list,
    run_fgsea = TRUE
  )
  all_fgsea[["strict_mt25_qc_N5"]] <- res_st$fgsea_table
  all_diag[["strict_mt25_qc_N5"]] <- res_st$diagnostics
}

# LODO sensitivity across the 6 non-overlapping MS donors (df = 8 instead of 10)
for (drop_d in primary_donors) {
  keep_d <- setdiff(primary_donors, drop_d)
  run_subset(
    sprintf("lodo_drop_%s", drop_d),
    keep_d,
    full_meta,
    full_counts,
    export_de = FALSE
  )
}

fgsea_combined <- do.call(rbind, all_fgsea)
utils::write.csv(fgsea_combined, file.path(bio011_dir, "r_spatial_fgsea_programs.csv"), row.names = FALSE)
arrow::write_parquet(fgsea_combined, file.path(bio011_dir, "r_spatial_fgsea_programs.parquet"))

# Donor-level paired t-tests & Wilcoxon tests on precomputed TMM log2-CPM z-scores
scores_df <- utils::read.csv(cfg$donor_program_scores_csv, stringsAsFactors = FALSE)
pt_list <- list(
  run_donor_program_paired_tests(scores_df, "primary_non_overlap_N6", primary_donors),
  run_donor_program_paired_tests(scores_df, "msca_only_N5", msca_donors),
  run_donor_program_paired_tests(scores_df, "shared_cohort_N7", shared_donors)
)
for (drop_d in primary_donors) {
  pt_list[[length(pt_list) + 1L]] <- run_donor_program_paired_tests(
    scores_df,
    sprintf("lodo_drop_%s", drop_d),
    setdiff(primary_donors, drop_d)
  )
}
paired_df <- do.call(rbind, pt_list)
utils::write.csv(paired_df, file.path(bio011_dir, "r_donor_paired_program_tests.csv"), row.names = FALSE)
arrow::write_parquet(paired_df, file.path(bio011_dir, "r_donor_paired_program_tests.parquet"))

jsonlite::write_json(
  all_diag,
  path = file.path(bio011_dir, "r_spatial_model_diagnostics.json"),
  auto_unbox = TRUE,
  pretty = TRUE,
  digits = 6
)

si_lines <- utils::capture.output(utils::sessionInfo())
writeLines(si_lines, con = file.path(bio011_dir, "r_session_info.txt"))
cat(sprintf(
  "BIO-011 R spatial analysis complete: %d cohort/sensitivity runs, %d fgsea rows\n",
  length(all_fgsea),
  nrow(fgsea_combined)
))
