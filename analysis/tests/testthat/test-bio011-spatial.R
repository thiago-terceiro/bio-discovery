test_that("BIO-011 spatial pseudobulk validation, chip confounding, and voomLmFit work", {
  fn_path <- if (file.exists(file.path("R", "bio011_spatial_functions.R"))) {
    file.path("R", "bio011_spatial_functions.R")
  } else {
    file.path("analysis", "R", "bio011_spatial_functions.R")
  }
  if (!file.exists(fn_path)) {
    fn_path <- normalizePath(file.path("..", "..", "R", "bio011_spatial_functions.R"), mustWork = TRUE)
  }
  source(fn_path)

  set.seed(2026)
  donors <- paste0("SD", seq_len(6L))
  niches <- c("PPWM", "LR", "LC")
  meta_rows <- list()
  for (d in donors) {
    les <- if (d == "SD6") "Chronic Inactive" else "Chronic Active"
    chip <- if (d == "SD6") "V10U24-086" else "V10S21-349"
    for (n in niches) {
      meta_rows[[paste0(d, "_", n)]] <- data.frame(
        donor_niche_id = paste0(d, "__", n),
        donor_id = d,
        niche = n,
        lesion_classification = les,
        visium_chips = chip,
        stringsAsFactors = FALSE
      )
    }
  }
  meta_df <- do.call(rbind, meta_rows)
  rownames(meta_df) <- NULL

  # Verify chip-by-lesion confounding detector blocks Chronic Active vs Chronic Inactive
  cc <- detect_r_chip_confounding(meta_df)
  expect_true(cc$confounded)

  # Build synthetic UMI counts: 200 genes, first 20 enriched in LR & LC relative to PPWM
  n_genes <- 200L
  gnames <- paste0("SYM", seq_len(n_genes))
  mat <- matrix(0, nrow = n_genes, ncol = nrow(meta_df))
  d_mult <- rep(seq(0.8, 1.3, length.out = 6L), each = 3L)
  for (g in seq_len(n_genes)) {
    mu <- 250 * d_mult
    if (g <= 20L) {
      mu[meta_df$niche == "LR"] <- mu[meta_df$niche == "LR"] * 6.0
      mu[meta_df$niche == "LC"] <- mu[meta_df$niche == "LC"] * 3.0
    } else if (g >= 21L && g <= 40L) {
      mu[meta_df$niche == "LC"] <- mu[meta_df$niche == "LC"] * 0.2
    }
    mat[g, ] <- stats::rnbinom(nrow(meta_df), mu = mu, size = 25)
  }
  rownames(mat) <- gnames
  colnames(mat) <- meta_df$donor_niche_id

  progs <- list(
    P01_SYNTH_UP = paste0("SYM", 1:20),
    P02_SYNTH_DN = paste0("SYM", 21:40)
  )
  res <- run_spatial_donor_niche_voom(mat, meta_df, "SYNTH_N6", progs, run_fgsea = TRUE)
  expect_equal(res$diagnostics$design_rank, 8L)
  expect_equal(res$diagnostics$residual_df_median, 10)
  expect_equal(length(res$diagnostics$warnings), 0L)

  lr_ppwm <- res$de_tables$LR_vs_PPWM
  expect_true(all(lr_ppwm$log2_fc[1:20] > 1.5))
  expect_true(all(lr_ppwm$adj_p_value[1:20] < 0.05))

  fg_up <- res$fgsea_table[
    res$fgsea_table$contrast == "LR_vs_PPWM" & res$fgsea_table$pathway == "P01_SYNTH_UP",
  ]
  expect_gt(fg_up$NES, 1.5)
  expect_lt(fg_up$padj, 0.05)

  # Guard: incomplete donor missing LC must raise error
  bad_meta <- meta_df[-nrow(meta_df), , drop = FALSE]
  bad_mat <- mat[, bad_meta$donor_niche_id, drop = FALSE]
  expect_error(validate_spatial_pseudobulk_design(bad_mat, bad_meta), "missing one or more")
})
