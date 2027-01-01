# BIO-010 R helper functions for deterministic ranked fgsea enrichment.

parse_gmt_entrez <- function(gmt_path) {
  if (!file.exists(gmt_path)) {
    stop(sprintf("GMT file does not exist: %s", gmt_path))
  }
  lines <- readLines(gmt_path, warn = FALSE, encoding = "UTF-8")
  pathways <- list()
  for (ln in lines) {
    if (!nzchar(trimws(ln))) next
    parts <- strsplit(ln, "\t", fixed = TRUE)[[1L]]
    if (length(parts) < 3L) {
      stop(sprintf("Malformed GMT row in %s", basename(gmt_path)))
    }
    pw_name <- trimws(parts[[1L]])
    members <- unique(trimws(parts[3L:length(parts)]))
    members <- members[nzchar(members)]
    pathways[[pw_name]] <- members
  }
  if (length(pathways) == 0L) {
    stop(sprintf("No pathways parsed from %s", gmt_path))
  }
  pathways
}

prepare_ranked_stats <- function(de_df) {
  required <- c("gene_id", "test_stat")
  missing_cols <- setdiff(required, colnames(de_df))
  if (length(missing_cols) > 0L) {
    stop(sprintf("Missing required DE columns: %s", paste(missing_cols, collapse = ", ")))
  }
  gids <- as.character(de_df$gene_id)
  if (anyNA(gids) || any(!nzchar(gids))) {
    stop("Found missing/empty gene_id in DE table.")
  }
  if (anyDuplicated(gids) > 0L) {
    stop("Found duplicated gene_id values in DE table.")
  }
  tvals <- as.numeric(de_df$test_stat)
  if (anyNA(tvals) || any(!is.finite(tvals))) {
    stop("Found NA or non-finite test_stat values in DE table.")
  }

  ord <- order(-tvals, suppressWarnings(as.integer(gids)), gids)
  sorted_gids <- gids[ord]
  sorted_tvals <- tvals[ord]
  names(sorted_tvals) <- sorted_gids

  n_ties <- sum(duplicated(sorted_tvals))
  list(
    stats = sorted_tvals,
    n_genes = length(sorted_tvals),
    n_ties = as.integer(n_ties),
    tie_pct = round(100.0 * n_ties / length(sorted_tvals), 4)
  )
}

filter_pathways_to_stats <- function(pathways, universe_ids, min_size = 15L, max_size = 500L) {
  universe_chr <- unique(as.character(universe_ids))
  filtered <- list()
  dropped_small <- 0L
  dropped_large <- 0L
  for (pw_name in names(pathways)) {
    in_u <- unique(intersect(as.character(pathways[[pw_name]]), universe_chr))
    n <- length(in_u)
    if (n < min_size) {
      dropped_small <- dropped_small + 1L
    } else if (n > max_size) {
      dropped_large <- dropped_large + 1L
    } else {
      filtered[[pw_name]] <- in_u
    }
  }
  list(
    pathways = filtered,
    raw_count = length(pathways),
    retained_count = length(filtered),
    dropped_below_min = dropped_small,
    dropped_above_max = dropped_large
  )
}

run_fgsea_collection <- function(
    stats_vec,
    pathways_list,
    scenario_id,
    collection_id,
    min_size = 15L,
    max_size = 500L,
    n_perm_simple = 1000L,
    eps = 1e-50,
    seed = 20260401L
) {
  filt <- filter_pathways_to_stats(
    pathways = pathways_list,
    universe_ids = names(stats_vec),
    min_size = as.integer(min_size),
    max_size = as.integer(max_size)
  )
  warns <- character(0)
  if (length(filt$pathways) == 0L) {
    empty_df <- data.frame(
      scenario_id = character(0),
      collection_id = character(0),
      pathway = character(0),
      pval = numeric(0),
      padj = numeric(0),
      log2err = numeric(0),
      ES = numeric(0),
      NES = numeric(0),
      size = integer(0),
      leading_edge_size = integer(0),
      leading_edge_fraction = numeric(0),
      leading_edge_gene_ids = character(0),
      stringsAsFactors = FALSE
    )
    return(list(table = empty_df, filtering = filt, warnings = warns))
  }

  res <- withCallingHandlers(
    {
      set.seed(as.integer(seed))
      fgsea::fgseaMultilevel(
        pathways = filt$pathways,
        stats = stats_vec,
        minSize = as.integer(min_size),
        maxSize = as.integer(max_size),
        eps = as.numeric(eps),
        scoreType = "std",
        gseaParam = 1,
        nPermSimple = as.integer(n_perm_simple),
        nproc = 1
      )
    },
    warning = function(w) {
      warns <<- unique(c(warns, conditionMessage(w)))
      invokeRestart("muffleWarning")
    }
  )

  df <- as.data.frame(res, stringsAsFactors = FALSE)
  df$padj <- stats::p.adjust(df$pval, method = "BH")
  le_vec <- vapply(
    df$leadingEdge,
    function(x) paste(as.character(x), collapse = ";"),
    character(1)
  )
  le_len <- vapply(df$leadingEdge, length, integer(1))

  out_df <- data.frame(
    scenario_id = rep(as.character(scenario_id), nrow(df)),
    collection_id = rep(as.character(collection_id), nrow(df)),
    pathway = as.character(df$pathway),
    pval = as.numeric(df$pval),
    padj = as.numeric(df$padj),
    log2err = as.numeric(df$log2err),
    ES = as.numeric(df$ES),
    NES = as.numeric(df$NES),
    size = as.integer(df$size),
    leading_edge_size = as.integer(le_len),
    leading_edge_fraction = round(as.numeric(le_len) / as.numeric(df$size), 4),
    leading_edge_gene_ids = le_vec,
    stringsAsFactors = FALSE
  )
  ord <- order(out_df$padj, -abs(out_df$NES), out_df$pathway)
  out_df <- out_df[ord, , drop = FALSE]
  rownames(out_df) <- NULL

  list(
    table = out_df,
    filtering = filt,
    warnings = warns,
    n_fdr_lt_005 = as.integer(sum(out_df$padj < 0.05, na.rm = TRUE)),
    n_fdr_lt_010 = as.integer(sum(out_df$padj < 0.10, na.rm = TRUE)),
    n_up_fdr_lt_005 = as.integer(sum(out_df$padj < 0.05 & out_df$NES > 0, na.rm = TRUE)),
    n_dn_fdr_lt_005 = as.integer(sum(out_df$padj < 0.05 & out_df$NES < 0, na.rm = TRUE))
  )
}
