#!/usr/bin/env Rscript
# BIO-015 CLI runner for GSE279972 paired DE, frozen BIO-010 fgseaMultilevel,
# and frozen BIO-012 9-program comparison.

args <- commandArgs(trailingOnly = TRUE)
work_dir <- NULL
config_json <- NULL
i <- 1L
while (i <= length(args)) {
  if (args[i] == "--work-dir" && i < length(args)) {
    work_dir <- args[i + 1L]
    i <- i + 2L
  } else if (args[i] == "--config-json" && i < length(args)) {
    config_json <- args[i + 1L]
    i <- i + 2L
  } else {
    i <- i + 1L
  }
}
if (is.null(work_dir) || !dir.exists(work_dir)) {
  stop("Must supply a valid --work-dir directory.")
}
if (is.null(config_json) || !file.exists(config_json)) {
  stop("Must supply a valid --config-json file.")
}

analysis_dir <- Sys.getenv("BIODISCOVERY_ANALYSIS_DIR", unset = "analysis")
if (!any(grepl("renv/library", gsub("\\\\", "/", .libPaths()), fixed = TRUE))) {
  act_path <- file.path(analysis_dir, "renv", "activate.R")
  if (file.exists(act_path)) {
    local({
      old_wd <- setwd(analysis_dir)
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

source(file.path(analysis_dir, "R", "bio010_enrichment_functions.R"))
source(file.path(analysis_dir, "R", "bio015_gse279972_functions.R"))

cfg <- jsonlite::fromJSON(config_json, simplifyVector = FALSE)
de_dir <- file.path(work_dir, "de_results")
fgsea_dir <- file.path(work_dir, "fgsea_results")
prog_dir <- file.path(work_dir, "programs")
dir.create(de_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fgsea_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(prog_dir, recursive = TRUE, showWarnings = FALSE)

feature_annot <- as.data.frame(arrow::read_parquet(cfg$feature_annotation_parquet))
programs_list <- jsonlite::fromJSON(cfg$locked_programs_json, simplifyVector = FALSE)

read_mat <- function(p_path, id_col) {
  df <- as.data.frame(arrow::read_parquet(p_path))
  ids <- as.character(df[[id_col]])
  m <- as.matrix(df[, setdiff(colnames(df), id_col), drop = FALSE])
  storage.mode(m) <- "numeric"
  rownames(m) <- ids
  m
}

de_diags <- list()
primary_de_df <- NULL
all_prog_fgsea <- list()
all_prog_donor <- list()
all_prog_donor_diffs <- list()
de_cache_for_fgsea <- list()

for (sc in cfg$scenarios) {
  sid <- sc$scenario_id
  counts_mat <- read_mat(sc$counts_parquet, "ensembl_gene_id")
  meta_df <- utils::read.csv(sc$meta_csv, stringsAsFactors = FALSE)
  v_res <- run_gse279972_voom_lmfit(
    counts_mat, meta_df, feature_annot, sid, sc$ref_state, sc$alt_state, sc$tier
  )
  arrow::write_parquet(v_res$de_table, file.path(de_dir, paste0(sid, "_de.parquet")))
  utils::write.csv(v_res$de_table, file.path(de_dir, paste0(sid, "_de.csv")), row.names = FALSE)
  de_diags[[sid]] <- v_res$diagnostics

  # BIO-012 9 locked programs across every DE scenario
  pr <- run_bio012_programs_on_de(
    de_df = v_res$de_table,
    logcpm_mat = v_res$logcpm,
    pb_meta_df = v_res$meta,
    programs_list = programs_list,
    scenario_id = sid,
    ref_state = sc$ref_state,
    alt_state = sc$alt_state,
    min_size = as.integer(cfg$program_min_size),
    max_size = as.integer(cfg$program_max_size),
    n_perm_simple = as.integer(cfg$n_perm_simple),
    eps = as.numeric(cfg$eps),
    seed = as.integer(cfg$seed)
  )
  if (nrow(pr$fgsea) > 0L) all_prog_fgsea[[sid]] <- pr$fgsea
  if (nrow(pr$donor_tests) > 0L) all_prog_donor[[sid]] <- pr$donor_tests
  if (nrow(pr$donor_diffs) > 0L) all_prog_donor_diffs[[sid]] <- pr$donor_diffs

  if (sid %in% c("Primary_Focal_vs_PLWM", "Sens_RQN_ge_3_0", "Sens_Within_Batch_Dominant", "Sens_IgV_Excluded", "Bridge_Focal_vs_NAWM")) {
    de_cache_for_fgsea[[sid]] <- v_res$de_table
  }

  if (sid == "Primary_Focal_vs_PLWM") {
    primary_de_df <- v_res$de_table
    # Co-primary edgeR QLF cross-check
    q_res <- run_gse279972_edger_qlf(counts_mat, meta_df, feature_annot, sid, sc$ref_state, sc$alt_state)
    utils::write.csv(q_res$de_table, file.path(de_dir, paste0(sid, "_edger_qlf_de.csv")), row.names = FALSE)
    de_diags[[paste0(sid, "_edger_qlf")]] <- q_res$diagnostics

    # Sample-level EW + duplicateCorrelation consensus-correlation sensitivity
    if (!is.null(cfg$primary_sample_counts_parquet) && !is.null(cfg$primary_sample_meta_csv)) {
      s_counts <- read_mat(cfg$primary_sample_counts_parquet, "ensembl_gene_id")
      s_meta <- utils::read.csv(cfg$primary_sample_meta_csv, stringsAsFactors = FALSE)
      ew_res <- run_gse279972_equal_sample_weighted(
        s_counts, s_meta, feature_annot, primary_de_df, sc$ref_state, sc$alt_state
      )
      utils::write.csv(ew_res$de_table, file.path(de_dir, "Primary_equal_sample_weighted_de.csv"), row.names = FALSE)
      de_diags[["Primary_equal_sample_weighted"]] <- ew_res$diagnostics

      dc_res <- run_gse279972_dupcor_sensitivity(
        s_counts, s_meta, feature_annot, primary_de_df, sc$ref_state, sc$alt_state
      )
      utils::write.csv(dc_res$de_table, file.path(de_dir, "Primary_dupcor_sensitivity_de.csv"), row.names = FALSE)
      de_diags[["Primary_dupcor_sensitivity"]] <- dc_res$diagnostics
    }
  }
}

# Save combined BIO-012 program tables
prog_fg_df <- if (length(all_prog_fgsea) > 0L) do.call(rbind, all_prog_fgsea) else data.frame()
prog_dn_df <- if (length(all_prog_donor) > 0L) do.call(rbind, all_prog_donor) else data.frame()
prog_dd_df <- if (length(all_prog_donor_diffs) > 0L) do.call(rbind, all_prog_donor_diffs) else data.frame()
if (nrow(prog_dd_df) > 0L) {
  rownames(prog_dd_df) <- NULL
  utils::write.csv(prog_dd_df, file.path(prog_dir, "bio012_programs_donor_diffs.csv"), row.names = FALSE)
}
if (nrow(prog_fg_df) > 0L) {
  rownames(prog_fg_df) <- NULL
  utils::write.csv(prog_fg_df, file.path(prog_dir, "bio012_programs_fgsea.csv"), row.names = FALSE)
  arrow::write_parquet(prog_fg_df, file.path(prog_dir, "bio012_programs_fgsea.parquet"))
}
if (nrow(prog_dn_df) > 0L) {
  rownames(prog_dn_df) <- NULL
  utils::write.csv(prog_dn_df, file.path(prog_dir, "bio012_programs_donor_tests.csv"), row.names = FALSE)
  arrow::write_parquet(prog_dn_df, file.path(prog_dir, "bio012_programs_donor_tests.parquet"))
}

# Frozen BIO-010 fgseaMultilevel on unique 1:1 mapped Entrez GeneIDs
fgsea_summary <- list()
repro_info <- list(checked = FALSE)
if (length(cfg$entrez_gmt_paths) > 0L && length(de_cache_for_fgsea) > 0L) {
  gmts <- list()
  for (cid in names(cfg$entrez_gmt_paths)) {
    gmts[[cid]] <- parse_gmt_entrez(cfg$entrez_gmt_paths[[cid]])
  }
  for (sid in names(de_cache_for_fgsea)) {
    sub_de <- de_cache_for_fgsea[[sid]]
    sub_1to1 <- sub_de[sub_de$entrez_1to1 & nzchar(sub_de$gene_id), , drop = FALSE]
    if (nrow(sub_1to1) < as.integer(cfg$fgsea_min_size)) next
    ranked <- prepare_ranked_stats(sub_1to1)
    sc_fg <- list()
    for (cid in names(gmts)) {
      out <- run_fgsea_collection(
        stats_vec = ranked$stats,
        pathways_list = gmts[[cid]],
        scenario_id = sid,
        collection_id = cid,
        min_size = as.integer(cfg$fgsea_min_size),
        max_size = as.integer(cfg$fgsea_max_size),
        n_perm_simple = as.integer(cfg$n_perm_simple),
        eps = as.numeric(cfg$eps),
        seed = as.integer(cfg$seed)
      )
      stem <- sprintf("%s__%s_fgsea", sid, cid)
      utils::write.csv(out$table, file.path(fgsea_dir, paste0(stem, ".csv")), row.names = FALSE)
      arrow::write_parquet(out$table, file.path(fgsea_dir, paste0(stem, ".parquet")))
      sc_fg[[cid]] <- list(
        retained_gene_sets = out$filtering$retained_count,
        n_fdr_lt_005 = sum(out$table$padj < 0.05, na.rm = TRUE),
        n_up_fdr_lt_005 = sum(out$table$padj < 0.05 & out$table$NES > 0, na.rm = TRUE),
        n_down_fdr_lt_005 = sum(out$table$padj < 0.05 & out$table$NES < 0, na.rm = TRUE)
      )
    }
    fgsea_summary[[sid]] <- sc_fg
  }

  if ("Primary_Focal_vs_PLWM" %in% names(de_cache_for_fgsea) && "Hallmark" %in% names(gmts)) {
    p_1to1 <- de_cache_for_fgsea[["Primary_Focal_vs_PLWM"]]
    p_1to1 <- p_1to1[p_1to1$entrez_1to1 & nzchar(p_1to1$gene_id), , drop = FALSE]
    p_rank <- prepare_ranked_stats(p_1to1)
    rep_tbl <- run_fgsea_collection(
      stats_vec = p_rank$stats,
      pathways_list = gmts[["Hallmark"]],
      scenario_id = "Primary_Focal_vs_PLWM",
      collection_id = "Hallmark",
      min_size = as.integer(cfg$fgsea_min_size),
      max_size = as.integer(cfg$fgsea_max_size),
      n_perm_simple = as.integer(cfg$n_perm_simple),
      eps = as.numeric(cfg$eps),
      seed = as.integer(cfg$seed)
    )$table
    first_path <- file.path(fgsea_dir, "Primary_Focal_vs_PLWM__Hallmark_fgsea.csv")
    if (file.exists(first_path) && nrow(rep_tbl) > 0L) {
      first_tbl <- utils::read.csv(first_path, stringsAsFactors = FALSE)
      repro_ok <- isTRUE(all.equal(
        rep_tbl[, c("pathway", "NES", "pval", "padj")],
        first_tbl[, c("pathway", "NES", "pval", "padj")],
        tolerance = 1e-12
      ))
      repro_info <- list(checked = TRUE, identical_across_seeded_runs = repro_ok, seed = as.integer(cfg$seed))
    }
  }
}

diag_all <- list(
  de_scenarios = de_diags,
  fgsea_summary = fgsea_summary,
  fgsea_reproducibility_primary_hallmark = repro_info,
  program_summary = list(
    n_fgsea_rows = nrow(prog_fg_df),
    n_donor_test_rows = nrow(prog_dn_df)
  )
)
jsonlite::write_json(
  diag_all,
  path = file.path(work_dir, "r_diagnostics.json"),
  auto_unbox = TRUE,
  pretty = TRUE,
  digits = 8
)
writeLines(utils::capture.output(utils::sessionInfo()), file.path(work_dir, "r_session_info.txt"))
cat("BIO-015 R analysis complete.\n")
