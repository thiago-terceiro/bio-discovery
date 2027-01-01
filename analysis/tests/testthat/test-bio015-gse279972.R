# BIO-015 testthat suite for GSE279972 paired DE, QLF, EW, dupCor, and programs.

source(file.path("..", "..", "R", "bio015_gse279972_functions.R"))

make_synth_gse279972 <- function(n_donors = 6L, n_genes = 60L, seed = 123L) {
  set.seed(seed)
  ens <- sprintf("ENSG%011d", seq_len(n_genes))
  donors <- sprintf("MS%02d", seq_len(n_donors))
  prof_ids <- character(0)
  d_col <- character(0)
  st_col <- character(0)
  cols <- list()
  for (d in donors) {
    for (st in c("PLWM", "Focal_Lesion")) {
      pid <- paste0(d, "__", st)
      prof_ids <- c(prof_ids, pid)
      d_col <- c(d_col, d)
      st_col <- c(st_col, st)
      mu <- rep(200, n_genes)
      if (st == "Focal_Lesion") {
        mu[1:12] <- 650
        mu[13:24] <- 60
      }
      cols[[pid]] <- as.numeric(stats::rpois(n_genes, lambda = mu))
    }
  }
  mat <- do.call(cbind, cols)
  rownames(mat) <- ens
  meta <- data.frame(
    profile_id = prof_ids,
    donor_id = d_col,
    tissue_state = st_col,
    n_samples_pooled = c(2L, rep(1L, length(prof_ids) - 1L)),
    stringsAsFactors = FALSE
  )
  annot <- data.frame(
    ensembl_gene_id = ens,
    gene_id = as.character(1000L + seq_len(n_genes)),
    entrez_1to1 = TRUE,
    symbol = paste0("G", seq_len(n_genes)),
    gene_type = "protein-coding",
    is_igv = FALSE,
    stringsAsFactors = FALSE
  )
  list(counts = mat, meta = meta, annot = annot)
}

test_that("validate_gse279972_pseudobulk rejects incomplete pairs and non-integers", {
  sx <- make_synth_gse279972()
  expect_no_error(validate_gse279972_pseudobulk(sx$counts, sx$meta, "PLWM", "Focal_Lesion"))

  bad_meta <- sx$meta[-1, , drop = FALSE]
  bad_mat <- sx$counts[, -1, drop = FALSE]
  expect_error(validate_gse279972_pseudobulk(bad_mat, bad_meta, "PLWM", "Focal_Lesion"))

  frac_mat <- sx$counts
  frac_mat[1, 1] <- 12.5
  expect_error(validate_gse279972_pseudobulk(frac_mat, sx$meta, "PLWM", "Focal_Lesion"))
})

test_that("voomLmFit, edgeR QLF, EW, and dupCor sensitivity recover planted direction", {
  sx <- make_synth_gse279972()
  v <- run_gse279972_voom_lmfit(sx$counts, sx$meta, sx$annot, "Primary_Focal_vs_PLWM")
  expect_equal(v$diagnostics$n_donors, 6L)
  expect_true(all(v$de_table$log2_fc[match(rownames(sx$counts)[1:12], v$de_table$ensembl_gene_id)] > 0))
  expect_true(all(v$de_table$log2_fc[match(rownames(sx$counts)[13:24], v$de_table$ensembl_gene_id)] < 0))

  q <- run_gse279972_edger_qlf(sx$counts, sx$meta, sx$annot, "Primary_Focal_vs_PLWM")
  expect_equal(q$diagnostics$n_genes_retained, v$diagnostics$n_genes_retained)
  expect_equal(q$diagnostics$n_profiles, nrow(sx$meta))
  expect_equal(q$diagnostics$n_samples_pooled, sum(sx$meta$n_samples_pooled))
  expect_true(q$diagnostics$n_samples_pooled > q$diagnostics$n_profiles)
  expect_equal(q$diagnostics$observation_unit, "donor_state_pseudobulk_profile")

  # Sample-level matrix with 2 hyphenated batches & varying RQN
  s_counts <- sx$counts
  colnames(s_counts) <- sprintf("GSM%02d", seq_len(ncol(s_counts)))
  s_meta <- data.frame(
    gsm_accession = colnames(s_counts),
    donor_id = sx$meta$donor_id,
    tissue_state = sx$meta$tissue_state,
    rqn = seq(3.0, 8.5, length.out = ncol(s_counts)),
    inferred_batch = ifelse(seq_len(ncol(s_counts)) %% 2L == 0L, "105379-002", "105379-001"),
    stringsAsFactors = FALSE
  )
  ew <- run_gse279972_equal_sample_weighted(s_counts, s_meta, sx$annot, v$de_table)
  expect_true(ew$diagnostics$n_fdr_lt_005 >= 20L)

  dc <- run_gse279972_dupcor_sensitivity(s_counts, s_meta, sx$annot, v$de_table)
  expect_match(dc$diagnostics$model_engine, "NOT_lmm")
  expect_true(is.finite(dc$diagnostics$consensus_within_donor_correlation))
  expect_equal(dc$diagnostics$observation_unit, "sample")
})

test_that("BIO-012 program evaluation is reproducible under fixed seed", {
  sx <- make_synth_gse279972()
  v <- run_gse279972_voom_lmfit(sx$counts, sx$meta, sx$annot, "Primary_Focal_vs_PLWM")
  progs <- list(
    P01_up = list(bio010_direction = "Up", ensembl_gene_ids = rownames(sx$counts)[1:12]),
    P06_dn = list(bio010_direction = "Down", ensembl_gene_ids = rownames(sx$counts)[13:24])
  )
  r1 <- run_bio012_programs_on_de(v$de_table, v$logcpm, v$meta, progs, "Primary_Focal_vs_PLWM", seed = 20260401L)
  r2 <- run_bio012_programs_on_de(v$de_table, v$logcpm, v$meta, progs, "Primary_Focal_vs_PLWM", seed = 20260401L)
  expect_equal(r1$fgsea, r2$fgsea)
  expect_true(all(r1$fgsea$direction_match_bio010))
  expect_true(all(r1$donor_tests$n_donors_agree_bio010_dir == 6L))
  expect_true("donors_disagree_bio010_dir" %in% colnames(r1$donor_tests))
  expect_true(all(r1$donor_tests$donors_disagree_bio010_dir == ""))
  expect_true(all(c("scenario_id", "program_id", "donor_id", "mean_z_diff_alt_minus_ref", "agrees_bio010_dir") %in% colnames(r1$donor_diffs)))
  expect_equal(nrow(r1$donor_diffs), 12L)
})
