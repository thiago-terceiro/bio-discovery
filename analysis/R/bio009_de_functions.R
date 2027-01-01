# BIO-009 paired donor-level differential-expression functions (edgeR + limma)
# No differential pathway analysis, no batch pre-correction, no pseudoreplication.

validate_pseudobulk_inputs <- function(counts_mat, meta_df) {
  if (is.null(rownames(counts_mat)) || is.null(colnames(counts_mat))) {
    stop("counts_mat must have non-null gene rownames and profile colnames.")
  }
  if (anyDuplicated(rownames(counts_mat)) > 0) {
    stop("Duplicate gene identifiers detected in counts_mat.")
  }
  if (anyDuplicated(colnames(counts_mat)) > 0) {
    stop("Duplicate profile identifiers detected in counts_mat.")
  }
  if (any(!is.finite(counts_mat)) || any(counts_mat < 0) || any(counts_mat != floor(counts_mat))) {
    stop("counts_mat must contain finite non-negative integer counts.")
  }
  if (!all(c("profile_id", "donor_id", "tissue_state") %in% colnames(meta_df))) {
    stop("meta_df must include profile_id, donor_id, and tissue_state columns.")
  }
  if (!identical(as.character(meta_df$profile_id), colnames(counts_mat))) {
    stop("meta_df$profile_id does not align identically with colnames(counts_mat).")
  }

  tab <- table(meta_df$donor_id, meta_df$tissue_state)
  if (!all(c("NAWM", "Focal_Lesion") %in% colnames(tab))) {
    stop("Both NAWM and Focal_Lesion tissue states must be present in meta_df.")
  }
  if (nrow(tab) < 2L) {
    stop("At least 2 independent paired donors are required.")
  }
  if (any(tab[, "NAWM"] != 1L) || any(tab[, "Focal_Lesion"] != 1L)) {
    stop("Every donor in pseudobulk meta_df must have exactly 1 NAWM and 1 Focal_Lesion profile.")
  }

  meta_df$tissue_state <- factor(meta_df$tissue_state, levels = c("NAWM", "Focal_Lesion"))
  meta_df$donor_id <- factor(meta_df$donor_id)
  design <- stats::model.matrix(~ 0 + tissue_state + donor_id, data = meta_df)
  qr_res <- qr(design)
  if (qr_res$rank < ncol(design)) {
    stop(sprintf("Design matrix is rank deficient (rank=%d < ncol=%d).", qr_res$rank, ncol(design)))
  }

  contrast_mat <- limma::makeContrasts(
    Focal_vs_NAWM = tissue_stateFocal_Lesion - tissue_stateNAWM,
    levels = design
  )
  list(meta = meta_df, design = design, contrast = contrast_mat)
}

attach_gene_annotations <- function(res_df, feature_annot_df, gene_ids) {
  idx <- match(gene_ids, as.character(feature_annot_df$GeneID))
  if (anyNA(idx)) {
    stop("Some model gene IDs could not be matched to feature_annot_df$GeneID.")
  }
  ann <- feature_annot_df[idx, , drop = FALSE]
  res_df$gene_id <- as.character(gene_ids)
  res_df$symbol <- as.character(ann$symbol)
  res_df$status <- as.character(ann$status)
  res_df$gene_type <- as.character(ann$gene_type)
  res_df$ensembl_gene_id <- as.character(ann$ensembl_gene_id)
  res_df
}

run_paired_voom_lmfit <- function(counts_mat, meta_df, feature_annot_df, scenario_id) {
  checked <- validate_pseudobulk_inputs(counts_mat, meta_df)
  design <- checked$design
  contrast_mat <- checked$contrast
  meta_f <- checked$meta

  captured_warnings <- character(0)
  result <- withCallingHandlers(
    {
      y <- edgeR::DGEList(counts = counts_mat, group = meta_f$tissue_state)
      keep <- edgeR::filterByExpr(y, design = design)
      if (sum(keep) < 10L) {
        stop(sprintf("Too few genes retained after filterByExpr (%d) in %s.", sum(keep), scenario_id))
      }
      y_filt <- y[keep, , keep.lib.sizes = FALSE]
      y_norm <- edgeR::calcNormFactors(y_filt, method = "TMM")

      fit <- edgeR::voomLmFit(
        y_norm,
        design = design,
        block = NULL,
        plot = FALSE,
        save.plot = TRUE
      )
      fit_c <- limma::contrasts.fit(fit, contrasts = contrast_mat)
      fit_eb <- limma::eBayes(fit_c, robust = TRUE)

      tt <- limma::topTable(
        fit_eb,
        coef = "Focal_vs_NAWM",
        number = Inf,
        sort.by = "none",
        confint = TRUE,
        adjust.method = "BH"
      )
      se_vec <- as.numeric(sqrt(fit_eb$s2.post) * fit_eb$stdev.unscaled[, "Focal_vs_NAWM"])
      logcpm_mat <- edgeR::cpm(y_norm, log = TRUE, prior.count = 0.5)

      list(
        y_norm = y_norm,
        fit = fit,
        fit_eb = fit_eb,
        tt = tt,
        se = se_vec,
        logcpm = logcpm_mat
      )
    },
    warning = function(w) {
      captured_warnings <<- c(captured_warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )

  tt <- result$tt
  se_vec <- result$se
  num_cols <- c("AveExpr", "logFC", "CI.L", "CI.R", "t", "P.Value", "adj.P.Val")
  for (cc in num_cols) {
    if (any(!is.finite(tt[[cc]]))) {
      stop(sprintf("Non-finite %s values detected in voomLmFit for %s.", cc, scenario_id))
    }
  }
  if (any(!is.finite(se_vec))) {
    stop(sprintf("Non-finite SE values detected in voomLmFit for %s.", scenario_id))
  }

  direction <- ifelse(tt$logFC > 0, "up_in_focal", ifelse(tt$logFC < 0, "down_in_focal", "zero"))
  out_df <- data.frame(
    ave_expr = as.numeric(tt$AveExpr),
    log2_fc = as.numeric(tt$logFC),
    se = se_vec,
    ci95_low = as.numeric(tt$CI.L),
    ci95_high = as.numeric(tt$CI.R),
    test_stat = as.numeric(tt$t),
    p_value = as.numeric(tt$P.Value),
    adj_p_value = as.numeric(tt$adj.P.Val),
    direction = as.character(direction),
    model_engine = "edgeR::voomLmFit+limma::eBayes(robust=TRUE)",
    scenario_id = scenario_id,
    stringsAsFactors = FALSE
  )
  out_df <- attach_gene_annotations(out_df, feature_annot_df, rownames(tt))
  out_df <- out_df[order(out_df$p_value, -abs(out_df$test_stat)), , drop = FALSE]
  rownames(out_df) <- NULL

  tmm_df <- data.frame(
    scenario_id = scenario_id,
    profile_id = colnames(result$y_norm),
    donor_id = as.character(meta_f$donor_id),
    tissue_state = as.character(meta_f$tissue_state),
    raw_libsize = as.numeric(result$y_norm$samples$lib.size),
    tmm_norm_factor = as.numeric(result$y_norm$samples$norm.factors),
    effective_libsize = as.numeric(result$y_norm$samples$lib.size * result$y_norm$samples$norm.factors),
    stringsAsFactors = FALSE
  )

  voom_mv_df <- NULL
  if (!is.null(result$fit$voom.xy) && !is.null(result$fit$voom.line)) {
    n_pts <- length(result$fit$voom.xy$x)
    lx <- result$fit$voom.line$x
    ly <- result$fit$voom.line$y
    # Broadcast short LOWESS line vector safely by repeating last point to match CSV table
    lx_pad <- rep(lx, length.out = n_pts)
    ly_pad <- rep(ly, length.out = n_pts)
    voom_mv_df <- data.frame(
      x = as.numeric(result$fit$voom.xy$x),
      y = as.numeric(result$fit$voom.xy$y),
      line_x = as.numeric(lx_pad),
      line_y = as.numeric(ly_pad),
      stringsAsFactors = FALSE
    )
  }

  diagnostics <- list(
    scenario_id = scenario_id,
    model_engine = "edgeR::voomLmFit+limma::eBayes(robust=TRUE)",
    design_formula = "~ 0 + tissue_state + donor_id",
    contrast = "tissue_stateFocal_Lesion - tissue_stateNAWM",
    n_donors = length(unique(meta_f$donor_id)),
    n_profiles = nrow(meta_f),
    design_rank = as.integer(qr(design)$rank),
    design_ncol = as.integer(ncol(design)),
    residual_df_median = stats::median(result$fit_eb$df.residual),
    df_prior_median = stats::median(result$fit_eb$df.prior),
    s2_prior_median = stats::median(result$fit_eb$s2.prior),
    n_genes_input = nrow(counts_mat),
    n_genes_retained = nrow(out_df),
    n_fdr_lt_005 = sum(out_df$adj_p_value < 0.05),
    n_fdr_lt_010 = sum(out_df$adj_p_value < 0.10),
    n_up_fdr_lt_005 = sum(out_df$adj_p_value < 0.05 & out_df$log2_fc > 0),
    n_down_fdr_lt_005 = sum(out_df$adj_p_value < 0.05 & out_df$log2_fc < 0),
    warnings = if (length(captured_warnings) == 0L) list() else as.list(unique(captured_warnings))
  )

  logcpm_df <- as.data.frame(result$logcpm, stringsAsFactors = FALSE)
  logcpm_df$gene_id <- rownames(result$logcpm)
  logcpm_df <- logcpm_df[, c("gene_id", colnames(result$logcpm)), drop = FALSE]

  list(
    de_table = out_df,
    tmm_factors = tmm_df,
    voom_mv = voom_mv_df,
    logcpm_df = logcpm_df,
    diagnostics = diagnostics
  )
}

run_paired_edger_qlf <- function(counts_mat, meta_df, feature_annot_df, scenario_id) {
  checked <- validate_pseudobulk_inputs(counts_mat, meta_df)
  design <- checked$design
  contrast_vec <- as.numeric(checked$contrast[, "Focal_vs_NAWM"])
  meta_f <- checked$meta

  captured_warnings <- character(0)
  result <- withCallingHandlers(
    {
      y <- edgeR::DGEList(counts = counts_mat, group = meta_f$tissue_state)
      keep <- edgeR::filterByExpr(y, design = design)
      y_filt <- y[keep, , keep.lib.sizes = FALSE]
      y_norm <- edgeR::calcNormFactors(y_filt, method = "TMM")
      y_disp <- edgeR::estimateDisp(y_norm, design = design, robust = TRUE)
      qlfit <- edgeR::glmQLFit(y_disp, design = design, robust = TRUE)
      qltest <- edgeR::glmQLFTest(qlfit, contrast = contrast_vec)
      tab <- qltest$table
      tab$FDR <- stats::p.adjust(tab$PValue, method = "BH")
      list(y_disp = y_disp, qlfit = qlfit, tab = tab)
    },
    warning = function(w) {
      captured_warnings <<- c(captured_warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )

  tab <- result$tab
  for (cc in c("logFC", "logCPM", "F", "PValue", "FDR")) {
    if (any(!is.finite(tab[[cc]]))) {
      stop(sprintf("Non-finite %s values in edgeR QLF for %s.", cc, scenario_id))
    }
  }

  signed_z_proxy <- sign(tab$logFC) * sqrt(pmax(tab$F, 0))
  se_approx <- ifelse(abs(signed_z_proxy) > 1e-8, abs(tab$logFC / signed_z_proxy), NA_real_)
  direction <- ifelse(tab$logFC > 0, "up_in_focal", ifelse(tab$logFC < 0, "down_in_focal", "zero"))

  out_df <- data.frame(
    ave_expr = as.numeric(tab$logCPM),
    log2_fc = as.numeric(tab$logFC),
    se = as.numeric(se_approx),
    ci95_low = as.numeric(tab$logFC - 1.96 * se_approx),
    ci95_high = as.numeric(tab$logFC + 1.96 * se_approx),
    test_stat = as.numeric(signed_z_proxy),
    f_stat = as.numeric(tab$F),
    p_value = as.numeric(tab$PValue),
    adj_p_value = as.numeric(tab$FDR),
    direction = as.character(direction),
    model_engine = "edgeR::glmQLFit(robust=TRUE)+glmQLFTest",
    scenario_id = paste0(scenario_id, "__edgeR_QLF"),
    stringsAsFactors = FALSE
  )
  out_df <- attach_gene_annotations(out_df, feature_annot_df, rownames(tab))
  out_df <- out_df[order(out_df$p_value, -abs(out_df$f_stat)), , drop = FALSE]
  rownames(out_df) <- NULL

  diagnostics <- list(
    scenario_id = paste0(scenario_id, "__edgeR_QLF"),
    model_engine = "edgeR::glmQLFit(robust=TRUE)+glmQLFTest",
    common_dispersion = as.numeric(result$y_disp$common.dispersion),
    tagwise_dispersion_median = stats::median(result$y_disp$tagwise.dispersion),
    ql_df_prior_median = stats::median(result$qlfit$df.prior),
    n_genes_retained = nrow(out_df),
    n_fdr_lt_005 = sum(out_df$adj_p_value < 0.05),
    n_fdr_lt_010 = sum(out_df$adj_p_value < 0.10),
    warnings = if (length(captured_warnings) == 0L) list() else as.list(unique(captured_warnings))
  )

  list(de_table = out_df, diagnostics = diagnostics)
}

run_paired_lodo_voom <- function(counts_mat, meta_df, feature_annot_df, primary_de_df) {
  donors <- sort(unique(as.character(meta_df$donor_id)))
  if (length(donors) < 3L) {
    stop("At least 3 donors required for LODO stability evaluation.")
  }

  fold_results <- list()
  fold_diag <- list()
  for (d_drop in donors) {
    keep_idx <- as.character(meta_df$donor_id) != d_drop
    sub_meta <- meta_df[keep_idx, , drop = FALSE]
    sub_counts <- counts_mat[, as.character(sub_meta$profile_id), drop = FALSE]
    res <- run_paired_voom_lmfit(
      sub_counts,
      sub_meta,
      feature_annot_df,
      paste0("LODO_drop_", d_drop)
    )
    fold_results[[d_drop]] <- res$de_table
    fold_diag[[d_drop]] <- res$diagnostics
  }

  base_genes <- as.character(primary_de_df$gene_id)
  base_sign <- sign(primary_de_df$log2_fc)
  lfc_mat <- matrix(NA_real_, nrow = length(base_genes), ncol = length(donors))
  adjp_mat <- matrix(NA_real_, nrow = length(base_genes), ncol = length(donors))
  colnames(lfc_mat) <- donors
  colnames(adjp_mat) <- donors

  for (j in seq_along(donors)) {
    fd <- fold_results[[donors[j]]]
    m_idx <- match(base_genes, fd$gene_id)
    lfc_mat[, j] <- fd$log2_fc[m_idx]
    adjp_mat[, j] <- fd$adj_p_value[m_idx]
  }

  all_present <- apply(lfc_mat, 1, function(r) all(is.finite(r)))
  sign_match_mat <- sweep(sign(lfc_mat), 1, base_sign, `==`)
  lodo_sign_stable <- ifelse(all_present, apply(sign_match_mat, 1, all), FALSE)
  n_folds_fdr05 <- apply(adjp_mat, 1, function(r) sum(r < 0.05, na.rm = TRUE))

  lodo_summary_df <- data.frame(
    gene_id = base_genes,
    lodo_sign_stable = as.logical(lodo_sign_stable),
    lodo_n_folds_retained = apply(lfc_mat, 1, function(r) sum(is.finite(r))),
    lodo_n_folds_fdr_lt_005 = as.integer(n_folds_fdr05),
    lodo_min_log2_fc = apply(lfc_mat, 1, function(r) if (all(is.na(r))) NA_real_ else min(r, na.rm = TRUE)),
    lodo_max_log2_fc = apply(lfc_mat, 1, function(r) if (all(is.na(r))) NA_real_ else max(r, na.rm = TRUE)),
    lodo_max_adj_p_value = apply(adjp_mat, 1, function(r) if (all(is.na(r))) NA_real_ else max(r, na.rm = TRUE)),
    stringsAsFactors = FALSE
  )

  list(lodo_summary = lodo_summary_df, fold_diagnostics = fold_diag)
}

run_equal_sample_weighted_limma <- function(sample_counts_mat, sample_meta_df, feature_annot_df, primary_de_df) {
  y_samp <- edgeR::DGEList(counts = sample_counts_mat)
  y_samp <- edgeR::calcNormFactors(y_samp, method = "TMM")
  lcpm_samp <- edgeR::cpm(y_samp, log = TRUE, prior.count = 0.5)

  donors <- sort(unique(as.character(sample_meta_df$donor_id)))
  states <- c("NAWM", "Focal_Lesion")
  pb_cols <- list()
  pb_meta_rows <- list()
  for (d in donors) {
    for (st in states) {
      gs <- as.character(sample_meta_df$gsm_accession[
        sample_meta_df$donor_id == d & sample_meta_df$tissue_state == st
      ])
      pid <- paste0(d, "__", st)
      pb_cols[[pid]] <- rowMeans(lcpm_samp[, gs, drop = FALSE])
      pb_meta_rows[[pid]] <- data.frame(
        profile_id = pid,
        donor_id = d,
        tissue_state = st,
        stringsAsFactors = FALSE
      )
    }
  }
  avg_mat <- do.call(cbind, pb_cols)
  pb_meta <- do.call(rbind, pb_meta_rows)
  rownames(pb_meta) <- NULL

  # Filter strictly to identical primary gene universe so comparison isolates weighting alone
  keep_genes <- as.character(primary_de_df$gene_id)
  avg_mat <- avg_mat[keep_genes, , drop = FALSE]

  pb_meta$tissue_state <- factor(pb_meta$tissue_state, levels = c("NAWM", "Focal_Lesion"))
  pb_meta$donor_id <- factor(pb_meta$donor_id)
  design <- stats::model.matrix(~ 0 + tissue_state + donor_id, data = pb_meta)
  contrast_mat <- limma::makeContrasts(
    Focal_vs_NAWM = tissue_stateFocal_Lesion - tissue_stateNAWM,
    levels = design
  )

  fit <- limma::lmFit(avg_mat, design = design)
  fit_c <- limma::contrasts.fit(fit, contrasts = contrast_mat)
  fit_eb <- limma::eBayes(fit_c, robust = TRUE)
  tt <- limma::topTable(
    fit_eb,
    coef = "Focal_vs_NAWM",
    number = Inf,
    sort.by = "none",
    confint = TRUE,
    adjust.method = "BH"
  )
  se_vec <- as.numeric(sqrt(fit_eb$s2.post) * fit_eb$stdev.unscaled[, "Focal_vs_NAWM"])
  direction <- ifelse(tt$logFC > 0, "up_in_focal", ifelse(tt$logFC < 0, "down_in_focal", "zero"))

  out_df <- data.frame(
    ave_expr = as.numeric(tt$AveExpr),
    log2_fc = as.numeric(tt$logFC),
    se = se_vec,
    ci95_low = as.numeric(tt$CI.L),
    ci95_high = as.numeric(tt$CI.R),
    test_stat = as.numeric(tt$t),
    p_value = as.numeric(tt$P.Value),
    adj_p_value = as.numeric(tt$adj.P.Val),
    direction = as.character(direction),
    model_engine = "limma::lmFit(equal_sample_weight_log2CPM)+eBayes(robust=TRUE)",
    scenario_id = "Set_5a__equal_sample_weighted_log2CPM",
    stringsAsFactors = FALSE
  )
  out_df <- attach_gene_annotations(out_df, feature_annot_df, rownames(tt))
  out_df <- out_df[order(out_df$p_value, -abs(out_df$test_stat)), , drop = FALSE]
  rownames(out_df) <- NULL
  list(
    de_table = out_df,
    diagnostics = list(
      scenario_id = "Set_5a__equal_sample_weighted_log2CPM",
      model_engine = "limma::lmFit(equal_sample_weight_log2CPM)+eBayes(robust=TRUE)",
      n_genes_retained = nrow(out_df),
      n_fdr_lt_005 = sum(out_df$adj_p_value < 0.05),
      n_fdr_lt_010 = sum(out_df$adj_p_value < 0.10)
    )
  )
}
