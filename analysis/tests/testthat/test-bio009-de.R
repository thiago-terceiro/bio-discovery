test_that("BIO-009 paired voomLmFit & edgeR QLF detect known effects and enforce structural guards", {
  # Locate R functions robustly whether testthat runs from analysis/ or repo root
  fn_path <- if (file.exists(file.path("R", "bio009_de_functions.R"))) {
    file.path("R", "bio009_de_functions.R")
  } else {
    file.path("analysis", "R", "bio009_de_functions.R")
  }
  if (!file.exists(fn_path)) {
    fn_path <- normalizePath(file.path("..", "..", "R", "bio009_de_functions.R"), mustWork = TRUE)
  }
  source(fn_path)

  set.seed(2026)
  n_genes <- 250L
  donors <- paste0("D", seq_len(7L))
  meta_rows <- list()
  for (d in donors) {
    for (st in c("NAWM", "Focal_Lesion")) {
      meta_rows[[paste0(d, "_", st)]] <- data.frame(
        profile_id = paste0(d, "__", st),
        donor_id = d,
        tissue_state = st,
        stringsAsFactors = FALSE
      )
    }
  }
  meta_df <- do.call(rbind, meta_rows)
  rownames(meta_df) <- NULL

  base_expr <- rep(300, n_genes)
  donor_shift <- rep(seq(0.7, 1.3, length.out = length(donors)), each = 2L)
  mat <- matrix(0, nrow = n_genes, ncol = nrow(meta_df))
  for (g in seq_len(n_genes)) {
    mu <- base_expr[g] * donor_shift
    is_focal <- meta_df$tissue_state == "Focal_Lesion"
    if (g <= 15L) {
      # Known strongly upregulated genes in Focal_Lesion vs NAWM (~8x)
      mu[is_focal] <- mu[is_focal] * 8.0
    } else if (g >= 16L && g <= 30L) {
      # Known strongly downregulated genes in Focal_Lesion vs NAWM (~0.125x)
      mu[is_focal] <- mu[is_focal] * 0.125
    }
    mat[g, ] <- stats::rnbinom(nrow(meta_df), mu = mu, size = 25)
  }
  gene_ids <- paste0("G", seq_len(n_genes))
  rownames(mat) <- gene_ids
  colnames(mat) <- meta_df$profile_id

  annot_df <- data.frame(
    GeneID = gene_ids,
    symbol = paste0("SYM", seq_len(n_genes)),
    status = "active",
    gene_type = "protein-coding",
    ensembl_gene_id = paste0("ENSG", sprintf("%011d", seq_len(n_genes))),
    stringsAsFactors = FALSE
  )

  voom_res <- run_paired_voom_lmfit(mat, meta_df, annot_df, "SYNTH_TEST")
  de <- voom_res$de_table
  expect_true(all(c("gene_id", "log2_fc", "se", "test_stat", "p_value", "adj_p_value") %in% colnames(de)))
  expect_equal(voom_res$diagnostics$design_rank, 8L)
  expect_equal(voom_res$diagnostics$residual_df_median, 6)

  # Known effect direction & FDR detection check
  up_sub <- de[de$gene_id %in% paste0("G", 1:15), ]
  dn_sub <- de[de$gene_id %in% paste0("G", 16:30), ]
  expect_true(all(up_sub$log2_fc > 2.0))
  expect_true(all(dn_sub$log2_fc < -2.0))
  expect_true(all(up_sub$adj_p_value < 0.05))
  expect_true(all(dn_sub$adj_p_value < 0.05))

  # QLF cross-check must agree on effect direction and correlate strongly
  qlf_res <- run_paired_edger_qlf(mat, meta_df, annot_df, "SYNTH_TEST")
  merged <- merge(de[, c("gene_id", "log2_fc")], qlf_res$de_table[, c("gene_id", "log2_fc")], by = "gene_id")
  expect_gt(stats::cor(merged$log2_fc.x, merged$log2_fc.y), 0.98)

  # LODO stability check on synthetic known-direction signals
  lodo_res <- run_paired_lodo_voom(mat, meta_df, annot_df, de)
  true_lodo <- lodo_res$lodo_summary[lodo_res$lodo_summary$gene_id %in% paste0("G", 1:30), ]
  expect_true(all(true_lodo$lodo_sign_stable))

  # Structural guards: incomplete donor pair MUST throw an error
  bad_meta <- meta_df[-nrow(meta_df), , drop = FALSE]
  bad_mat <- mat[, bad_meta$profile_id, drop = FALSE]
  expect_error(validate_pseudobulk_inputs(bad_mat, bad_meta), "NAWM and 1 Focal_Lesion")
})
