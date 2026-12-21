test_that("BIO-010 fgsea ranking, size filtering, tie ordering, and reproducibility work", {
  fn_path <- if (file.exists(file.path("R", "bio010_enrichment_functions.R"))) {
    file.path("R", "bio010_enrichment_functions.R")
  } else {
    file.path("analysis", "R", "bio010_enrichment_functions.R")
  }
  if (!file.exists(fn_path)) {
    fn_path <- normalizePath(file.path("..", "..", "R", "bio010_enrichment_functions.R"), mustWork = TRUE)
  }
  source(fn_path)

  # Build synthetic ranked DE table of 600 genes with an exact test_stat tie
  n_genes <- 600L
  t_vals <- seq(8.0, -8.0, length.out = n_genes)
  t_vals[201L] <- t_vals[200L]  # Introduce explicit exact tie
  de_df <- data.frame(
    gene_id = as.character(1000L + seq_len(n_genes)),
    test_stat = t_vals,
    stringsAsFactors = FALSE
  )
  # Shuffle input order to test deterministic (-test_stat, gene_id) sorting
  set.seed(99)
  shuffled <- de_df[sample(nrow(de_df)), , drop = FALSE]
  ranked <- prepare_ranked_stats(shuffled)
  expect_equal(ranked$n_genes, n_genes)
  expect_equal(ranked$n_ties, 1L)
  expect_true(all(diff(ranked$stats) <= 0))

  # Synthetic pathways: positive top-25, negative bottom-25, too small (<15), too large (>500)
  pathways <- list(
    SYNTH_UP_PATHWAY = as.character(1000L + 1:25),
    SYNTH_DN_PATHWAY = as.character(1000L + (n_genes - 24L):n_genes),
    SYNTH_NULL_PATHWAY = as.character(1000L + seq(40L, 520L, by = 18L)),
    SYNTH_TOO_SMALL = as.character(1000L + 1:10),
    SYNTH_TOO_LARGE = as.character(1000L + seq_len(550L))
  )

  run1 <- run_fgsea_collection(
    stats_vec = ranked$stats,
    pathways_list = pathways,
    scenario_id = "SYNTH_SC",
    collection_id = "SYNTH_COL",
    min_size = 15L,
    max_size = 500L,
    n_perm_simple = 2000L,
    seed = 20260401L
  )
  expect_equal(run1$filtering$raw_count, 5L)
  expect_equal(run1$filtering$retained_count, 3L)
  expect_equal(run1$filtering$dropped_below_min, 1L)
  expect_equal(run1$filtering$dropped_above_max, 1L)

  tbl <- run1$table
  up_row <- tbl[tbl$pathway == "SYNTH_UP_PATHWAY", ]
  dn_row <- tbl[tbl$pathway == "SYNTH_DN_PATHWAY", ]
  expect_gt(up_row$NES, 1.5)
  expect_lt(up_row$padj, 0.01)
  expect_lt(dn_row$NES, -1.5)
  expect_lt(dn_row$padj, 0.01)

  # Determinism across repeated runs
  run2 <- run_fgsea_collection(
    stats_vec = ranked$stats,
    pathways_list = pathways,
    scenario_id = "SYNTH_SC",
    collection_id = "SYNTH_COL",
    min_size = 15L,
    max_size = 500L,
    n_perm_simple = 2000L,
    seed = 20260401L
  )
  expect_equal(run1$table$NES, run2$table$NES)
  expect_equal(run1$table$pval, run2$table$pval)
  expect_equal(run1$table$leading_edge_gene_ids, run2$table$leading_edge_gene_ids)

  # Structural guard: NA test_stat fails fast
  bad_df <- de_df
  bad_df$test_stat[1L] <- NA_real_
  expect_error(prepare_ranked_stats(bad_df), "NA or non-finite")
})
