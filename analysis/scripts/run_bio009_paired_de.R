#!/usr/bin/env Rscript
# BIO-009 CLI runner for GSE138614 paired donor-level differential expression.

args <- commandArgs(trailingOnly = TRUE)
bio009_dir <- NULL
i <- 1L
while (i <= length(args)) {
  if (args[i] == "--bio009-dir" && i < length(args)) {
    bio009_dir <- args[i + 1L]
    i <- i + 2L
  } else {
    i <- i + 1L
  }
}
if (is.null(bio009_dir) || !dir.exists(bio009_dir)) {
  stop("Must supply a valid --bio009-dir directory.")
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
  library(jsonlite)
  library(limma)
})

source(file.path("analysis", "R", "bio009_de_functions.R"))

prep_dir <- file.path(bio009_dir, "r_inputs")
de_dir <- file.path(bio009_dir, "de_results")
dir.create(de_dir, recursive = TRUE, showWarnings = FALSE)

feature_annot <- as.data.frame(arrow::read_parquet(file.path(prep_dir, "feature_universe_manifest.parquet")))
feature_annot <- feature_annot[feature_annot$included_in_strategy_c, , drop = FALSE]

read_count_matrix <- function(parquet_path, id_col) {
  df <- as.data.frame(arrow::read_parquet(parquet_path))
  ids <- as.character(df[[id_col]])
  mat <- as.matrix(df[, setdiff(colnames(df), id_col), drop = FALSE])
  storage.mode(mat) <- "numeric"
  rownames(mat) <- ids
  mat
}

scenario_ids <- c(
  "Set_5a_combined_conservative_rrna90",
  "Set_5b_combined_conservative_rrna50",
  "Set_1_all_paired_flags_retained",
  "Set_2a_strict_tech_rrna90_or_lt3m",
  "Set_2b_strict_tech_rrna50_or_lt5m",
  "Set_3_identity_uncertainty_sensitivity",
  "Set_4_near_duplicate_sensitivity",
  "Set_5a_excl_RL",
  "Set_5a_AL_CA_only"
)

all_tmm <- list()
all_diag <- list()
primary_voom_res <- NULL

for (sid in scenario_ids) {
  cpath <- file.path(prep_dir, paste0(sid, "_pseudobulk_counts.parquet"))
  mpath <- file.path(prep_dir, paste0(sid, "_pseudobulk_meta.csv"))
  counts_mat <- read_count_matrix(cpath, "gene_id")
  meta_df <- utils::read.csv(mpath, stringsAsFactors = FALSE)

  voom_res <- run_paired_voom_lmfit(counts_mat, meta_df, feature_annot, sid)
  all_tmm[[sid]] <- voom_res$tmm_factors
  all_diag[[sid]] <- voom_res$diagnostics

  if (sid == "Set_5a_combined_conservative_rrna90") {
    primary_voom_res <- voom_res
    utils::write.csv(
      voom_res$voom_mv,
      file.path(bio009_dir, "voom_mean_variance_set5a.csv"),
      row.names = FALSE
    )
    arrow::write_parquet(
      voom_res$logcpm_df,
      file.path(bio009_dir, "pseudobulk_logcpm_set5a.parquet")
    )

    # 7-fold LODO stability merged directly onto primary Set 5a DE table
    lodo_res <- run_paired_lodo_voom(counts_mat, meta_df, feature_annot, voom_res$de_table)
    merged_5a <- merge(
      voom_res$de_table,
      lodo_res$lodo_summary,
      by = "gene_id",
      all.x = TRUE,
      sort = FALSE
    )
    merged_5a <- merged_5a[order(merged_5a$p_value, -abs(merged_5a$test_stat)), , drop = FALSE]
    arrow::write_parquet(merged_5a, file.path(de_dir, paste0(sid, "_de.parquet")))
    utils::write.csv(merged_5a, file.path(de_dir, paste0(sid, "_de.csv")), row.names = FALSE)
    all_diag[["Set_5a_LODO_folds"]] <- lodo_res$fold_diagnostics

    # Equal-sample-weighted log2-CPM sensitivity on Set 5a QC-passed individual samples
    s_counts <- read_count_matrix(file.path(prep_dir, "Set_5a_sample_counts.parquet"), "gene_id")
    s_meta <- utils::read.csv(file.path(prep_dir, "Set_5a_sample_meta.csv"), stringsAsFactors = FALSE)
    eq_res <- run_equal_sample_weighted_limma(s_counts, s_meta, feature_annot, voom_res$de_table)
    arrow::write_parquet(eq_res$de_table, file.path(de_dir, "Set_5a_equal_sample_weighted_de.parquet"))
    utils::write.csv(
      eq_res$de_table,
      file.path(de_dir, "Set_5a_equal_sample_weighted_de.csv"),
      row.names = FALSE
    )
    all_diag[["Set_5a_equal_sample_weighted"]] <- eq_res$diagnostics
  } else {
    arrow::write_parquet(voom_res$de_table, file.path(de_dir, paste0(sid, "_de.parquet")))
    utils::write.csv(voom_res$de_table, file.path(de_dir, paste0(sid, "_de.csv")), row.names = FALSE)
  }

  # Co-primary edgeR QLF cross-check on Set_5a and Set_5b
  if (sid %in% c("Set_5a_combined_conservative_rrna90", "Set_5b_combined_conservative_rrna50")) {
    qlf_res <- run_paired_edger_qlf(counts_mat, meta_df, feature_annot, sid)
    arrow::write_parquet(qlf_res$de_table, file.path(de_dir, paste0(sid, "_edger_qlf_de.parquet")))
    utils::write.csv(
      qlf_res$de_table,
      file.path(de_dir, paste0(sid, "_edger_qlf_de.csv")),
      row.names = FALSE
    )
    all_diag[[paste0(sid, "_edger_qlf")]] <- qlf_res$diagnostics
  }
}

tmm_all_df <- do.call(rbind, all_tmm)
rownames(tmm_all_df) <- NULL
utils::write.csv(tmm_all_df, file.path(bio009_dir, "tmm_normalization_factors.csv"), row.names = FALSE)

json_txt <- jsonlite::toJSON(all_diag, auto_unbox = TRUE, pretty = TRUE, digits = 8)
writeLines(json_txt, file.path(bio009_dir, "r_model_diagnostics.json"))
writeLines(utils::capture.output(utils::sessionInfo()), file.path(bio009_dir, "r_session_info.txt"))
cat("BIO-009 R DE execution complete.\n")
