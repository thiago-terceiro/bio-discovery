#!/usr/bin/env Rscript
# BIO-010 CLI runner for reproducible fgseaMultilevel pathway enrichment across BIO-009 scenarios.

args <- commandArgs(trailingOnly = TRUE)
bio010_dir <- NULL
config_json <- NULL
scenario_filter <- NULL
repro_check <- FALSE
i <- 1L
while (i <= length(args)) {
  if (args[i] == "--bio010-dir" && i < length(args)) {
    bio010_dir <- args[i + 1L]
    i <- i + 2L
  } else if (args[i] == "--config-json" && i < length(args)) {
    config_json <- args[i + 1L]
    i <- i + 2L
  } else if (args[i] == "--scenario-id" && i < length(args)) {
    scenario_filter <- args[i + 1L]
    i <- i + 2L
  } else if (args[i] == "--repro-check") {
    repro_check <- TRUE
    i <- i + 1L
  } else {
    i <- i + 1L
  }
}
if (is.null(bio010_dir) || !dir.exists(bio010_dir)) {
  stop("Must supply a valid --bio010-dir directory.")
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
  library(fgsea)
  library(jsonlite)
})

source(file.path("analysis", "R", "bio010_enrichment_functions.R"))

cfg <- jsonlite::fromJSON(config_json, simplifyVector = TRUE)
fgsea_dir <- file.path(bio010_dir, "fgsea_results")
dir.create(fgsea_dir, recursive = TRUE, showWarnings = FALSE)

# Load all 3 Entrez GMT collections once
gmt_collections <- list()
for (col_id in names(cfg$entrez_gmt_paths)) {
  gmt_collections[[col_id]] <- parse_gmt_entrez(cfg$entrez_gmt_paths[[col_id]])
}

min_size <- as.integer(cfg$min_size)
max_size <- as.integer(cfg$max_size)
n_perm <- as.integer(cfg$n_perm_simple)
eps_val <- as.numeric(cfg$eps)
seed_val <- as.integer(cfg$seed)

diagnostics <- list()
target_indices <- seq_len(nrow(cfg$scenarios))
if (!is.null(scenario_filter)) {
  target_indices <- which(cfg$scenarios$scenario_id == scenario_filter)
  if (length(target_indices) == 0L) {
    stop(sprintf("Unknown --scenario-id: %s", scenario_filter))
  }
}

for (idx in target_indices) {
  sc_id <- cfg$scenarios$scenario_id[[idx]]
  de_csv <- cfg$scenarios$de_csv_path[[idx]]
  de_df <- utils::read.csv(de_csv, stringsAsFactors = FALSE)
  ranked <- prepare_ranked_stats(de_df)

  sc_diag <- list(
    scenario_id = sc_id,
    n_tested_genes = ranked$n_genes,
    n_exact_ties = ranked$n_ties,
    tie_pct = ranked$tie_pct,
    collections = list()
  )

  for (col_id in names(gmt_collections)) {
    out <- run_fgsea_collection(
      stats_vec = ranked$stats,
      pathways_list = gmt_collections[[col_id]],
      scenario_id = sc_id,
      collection_id = col_id,
      min_size = min_size,
      max_size = max_size,
      n_perm_simple = n_perm,
      eps = eps_val,
      seed = seed_val
    )
    stem <- sprintf("%s__%s_fgsea", sc_id, col_id)
    utils::write.csv(out$table, file.path(fgsea_dir, paste0(stem, ".csv")), row.names = FALSE)
    arrow::write_parquet(out$table, file.path(fgsea_dir, paste0(stem, ".parquet")))

    sc_diag$collections[[col_id]] <- list(
      raw_gene_sets = out$filtering$raw_count,
      retained_gene_sets = out$filtering$retained_count,
      dropped_below_min = out$filtering$dropped_below_min,
      dropped_above_max = out$filtering$dropped_above_max,
      n_fdr_lt_005 = out$n_fdr_lt_005,
      n_fdr_lt_010 = out$n_fdr_lt_010,
      n_up_fdr_lt_005 = out$n_up_fdr_lt_005,
      n_dn_fdr_lt_005 = out$n_dn_fdr_lt_005,
      warnings = out$warnings
    )
  }
  diagnostics[[sc_id]] <- sc_diag
  if (!is.null(scenario_filter)) {
    jsonlite::write_json(
      sc_diag,
      path = file.path(fgsea_dir, sprintf("%s__diag.json", sc_id)),
      auto_unbox = TRUE,
      pretty = TRUE,
      digits = 8
    )
  }
}

run_repro <- is.null(scenario_filter) || isTRUE(repro_check)
repro_identical <- NA
if (run_repro) {
  # Reproducibility double-run check on Set_5a x Hallmark
  primary_id <- "Set_5a_combined_conservative_rrna90"
  p_de <- utils::read.csv(
    cfg$scenarios$de_csv_path[[which(cfg$scenarios$scenario_id == primary_id)]],
    stringsAsFactors = FALSE
  )
  p_ranked <- prepare_ranked_stats(p_de)
  repeat_hm <- run_fgsea_collection(
    stats_vec = p_ranked$stats,
    pathways_list = gmt_collections[["Hallmark"]],
    scenario_id = primary_id,
    collection_id = "Hallmark",
    min_size = min_size,
    max_size = max_size,
    n_perm_simple = n_perm,
    eps = eps_val,
    seed = seed_val
  )$table
  first_hm <- utils::read.csv(
    file.path(fgsea_dir, sprintf("%s__Hallmark_fgsea.csv", primary_id)),
    stringsAsFactors = FALSE
  )
  repro_identical <- isTRUE(all.equal(
    repeat_hm[, c("pathway", "NES", "pval", "padj", "leading_edge_gene_ids")],
    first_hm[, c("pathway", "NES", "pval", "padj", "leading_edge_gene_ids")],
    tolerance = 1e-12
  ))
  repro_obj <- list(
    identical_across_seeded_runs = repro_identical,
    seed = seed_val
  )
  diagnostics[["reproducibility_check_Set5a_Hallmark"]] <- repro_obj
  if (!is.null(scenario_filter)) {
    jsonlite::write_json(
      repro_obj,
      path = file.path(fgsea_dir, "reproducibility_check__diag.json"),
      auto_unbox = TRUE,
      pretty = TRUE,
      digits = 8
    )
    si_lines <- utils::capture.output(utils::sessionInfo())
    writeLines(si_lines, con = file.path(bio010_dir, "r_session_info.txt"))
  }
}

if (is.null(scenario_filter)) {
  jsonlite::write_json(
    diagnostics,
    path = file.path(bio010_dir, "r_fgsea_diagnostics.json"),
    auto_unbox = TRUE,
    pretty = TRUE,
    digits = 8
  )
  si_lines <- utils::capture.output(utils::sessionInfo())
  writeLines(si_lines, con = file.path(bio010_dir, "r_session_info.txt"))
}

cat(sprintf(
  "BIO-010 R fgsea complete: %d scenario(s) x %d collections (repro=%s)\n",
  length(target_indices),
  length(gmt_collections),
  as.character(repro_identical)
))
