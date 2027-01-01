# BIO-015 reusable R/Bioconductor functions for GSE279972 paired DE,
# frozen BIO-010 fgseaMultilevel enrichment, and frozen BIO-012 program evaluation.
#
# Statistical safeguard:
# limma::duplicateCorrelation estimates a single consensus within-donor correlation
# across genes; it is NOT a conventional random-intercept linear mixed model and is
# used strictly in a sensitivity role.

validate_gse279972_pseudobulk <- function(counts_mat, meta_df, ref_state, alt_state) {
  if (is.null(rownames(counts_mat)) || is.null(colnames(counts_mat))) {
    stop("counts_mat must have non-null gene rownames and profile colnames.")
  }
  if (anyDuplicated(rownames(counts_mat)) > 0L) {
    stop("Duplicate gene identifiers detected in counts_mat.")
  }
  if (anyDuplicated(colnames(counts_mat)) > 0L) {
    stop("Duplicate profile identifiers detected in counts_mat.")
  }
  if (any(!is.finite(counts_mat)) || any(counts_mat < 0) || any(counts_mat != floor(counts_mat))) {
    stop("counts_mat must contain finite non-negative integer counts.")
  }
  req_cols <- c("profile_id", "donor_id", "tissue_state")
  if (!all(req_cols %in% colnames(meta_df))) {
    stop("meta_df must include profile_id, donor_id, and tissue_state columns.")
  }
  if (!identical(as.character(meta_df$profile_id), colnames(counts_mat))) {
    stop("meta_df$profile_id does not align identically with colnames(counts_mat).")
  }
  tab <- table(meta_df$donor_id, meta_df$tissue_state)
  if (!all(c(ref_state, alt_state) %in% colnames(tab))) {
    stop(sprintf("Both %s and %s states must be present in meta_df.", ref_state, alt_state))
  }
  if (nrow(tab) < 2L) {
    stop("At least 2 independent paired donors are required.")
  }
  if (any(tab[, ref_state] != 1L) || any(tab[, alt_state] != 1L)) {
    stop(sprintf("Every donor must have exactly 1 %s and 1 %s profile.", ref_state, alt_state))
  }

  meta_df$tissue_state <- factor(meta_df$tissue_state, levels = c(ref_state, alt_state))
  meta_df$donor_id <- factor(meta_df$donor_id)
  design <- stats::model.matrix(~ 0 + tissue_state + donor_id, data = meta_df)
  qr_res <- qr(design)
  if (qr_res$rank < ncol(design)) {
    stop(sprintf("Design matrix is rank deficient (rank=%d < ncol=%d).", qr_res$rank, ncol(design)))
  }
  c_expr <- sprintf("tissue_state%s - tissue_state%s", alt_state, ref_state)
  contrast_mat <- limma::makeContrasts(contrasts = c_expr, levels = design)
  colnames(contrast_mat) <- "Target_Contrast"
  list(meta = meta_df, design = design, contrast = contrast_mat, contrast_expr = c_expr)
}

attach_gse279972_annotations <- function(res_df, feature_annot_df, ens_ids) {
  idx <- match(ens_ids, as.character(feature_annot_df$ensembl_gene_id))
  if (anyNA(idx)) {
    stop("Some model Ensembl IDs could not be matched to feature_annot_df.")
  }
  ann <- feature_annot_df[idx, , drop = FALSE]
  res_df$ensembl_gene_id <- as.character(ens_ids)
  res_df$gene_id <- as.character(ann$gene_id)
  res_df$entrez_1to1 <- as.logical(ann$entrez_1to1)
  res_df$symbol <- as.character(ann$symbol)
  res_df$gene_type <- as.character(ann$gene_type)
  res_df$is_igv <- as.logical(ann$is_igv)
  res_df
}

run_gse279972_voom_lmfit <- function(
    counts_mat,
    meta_df,
    feature_annot_df,
    scenario_id,
    ref_state = "PLWM",
    alt_state = "Focal_Lesion",
    tier = "primary"
) {
  checked <- validate_gse279972_pseudobulk(counts_mat, meta_df, ref_state, alt_state)
  design <- checked$design
  contrast_mat <- checked$contrast
  meta_f <- checked$meta

  warns <- character(0)
  res <- withCallingHandlers(
    {
      y <- edgeR::DGEList(counts = counts_mat, group = meta_f$tissue_state)
      keep <- edgeR::filterByExpr(y, design = design)
      if (sum(keep) < 10L) {
        stop(sprintf("Too few genes retained (%d) after filterByExpr in %s.", sum(keep), scenario_id))
      }
      y_filt <- y[keep, , keep.lib.sizes = FALSE]
      y_norm <- edgeR::calcNormFactors(y_filt, method = "TMM")
      fit <- edgeR::voomLmFit(y_norm, design = design, block = NULL, plot = FALSE)
      fit_c <- limma::contrasts.fit(fit, contrasts = contrast_mat)
      fit_eb <- limma::eBayes(fit_c, robust = TRUE)
      tt <- limma::topTable(
        fit_eb,
        coef = "Target_Contrast",
        number = Inf,
        sort.by = "none",
        confint = TRUE,
        adjust.method = "BH"
      )
      se_vec <- as.numeric(sqrt(fit_eb$s2.post) * fit_eb$stdev.unscaled[, "Target_Contrast"])
      logcpm_mat <- edgeR::cpm(y_norm, log = TRUE, prior.count = 0.5)
      list(y_norm = y_norm, fit_eb = fit_eb, tt = tt, se = se_vec, logcpm = logcpm_mat)
    },
    warning = function(w) {
      warns <<- unique(c(warns, conditionMessage(w)))
      invokeRestart("muffleWarning")
    }
  )

  tt <- res$tt
  out_df <- data.frame(
    ave_expr = as.numeric(tt$AveExpr),
    log2_fc = as.numeric(tt$logFC),
    se = res$se,
    ci95_low = as.numeric(tt$CI.L),
    ci95_high = as.numeric(tt$CI.R),
    test_stat = as.numeric(tt$t),
    p_value = as.numeric(tt$P.Value),
    adj_p_value = as.numeric(tt$adj.P.Val),
    direction = ifelse(tt$logFC > 0, "up_in_focal", ifelse(tt$logFC < 0, "down_in_focal", "zero")),
    model_engine = "edgeR::voomLmFit+limma::eBayes(robust=TRUE)",
    scenario_id = scenario_id,
    stringsAsFactors = FALSE
  )
  out_df <- attach_gse279972_annotations(out_df, feature_annot_df, rownames(tt))
  out_df <- out_df[order(out_df$p_value, -abs(out_df$test_stat)), , drop = FALSE]
  rownames(out_df) <- NULL

  n_pooled <- if ("n_samples_pooled" %in% colnames(meta_f)) sum(meta_f$n_samples_pooled) else nrow(meta_f)
  diag <- list(
    scenario_id = scenario_id,
    tier = tier,
    ref_state = ref_state,
    alt_state = alt_state,
    model_engine = "edgeR::voomLmFit+limma::eBayes(robust=TRUE)",
    contrast = checked$contrast_expr,
    observation_unit = "donor_state_pseudobulk_profile",
    n_observations = nrow(meta_f),
    n_donors = length(unique(meta_f$donor_id)),
    n_profiles = nrow(meta_f),
    n_samples_pooled = as.integer(n_pooled),
    residual_df_median = stats::median(res$fit_eb$df.residual),
    df_prior_median = stats::median(res$fit_eb$df.prior),
    n_genes_input = nrow(counts_mat),
    n_genes_retained = nrow(out_df),
    n_fdr_lt_005 = sum(out_df$adj_p_value < 0.05),
    n_fdr_lt_010 = sum(out_df$adj_p_value < 0.10),
    n_up_fdr_lt_005 = sum(out_df$adj_p_value < 0.05 & out_df$log2_fc > 0),
    n_down_fdr_lt_005 = sum(out_df$adj_p_value < 0.05 & out_df$log2_fc < 0),
    warnings = if (length(warns) == 0L) list() else as.list(warns)
  )
  list(de_table = out_df, logcpm = res$logcpm, meta = meta_f, diagnostics = diag)
}

run_gse279972_edger_qlf <- function(
    counts_mat,
    meta_df,
    feature_annot_df,
    scenario_id,
    ref_state = "PLWM",
    alt_state = "Focal_Lesion"
) {
  checked <- validate_gse279972_pseudobulk(counts_mat, meta_df, ref_state, alt_state)
  design <- checked$design
  c_vec <- as.numeric(checked$contrast[, "Target_Contrast"])
  meta_f <- checked$meta
  warns <- character(0)
  res <- withCallingHandlers(
    {
      y <- edgeR::DGEList(counts = counts_mat, group = meta_f$tissue_state)
      keep <- edgeR::filterByExpr(y, design = design)
      y_norm <- edgeR::calcNormFactors(y[keep, , keep.lib.sizes = FALSE], method = "TMM")
      y_disp <- edgeR::estimateDisp(y_norm, design = design, robust = TRUE)
      qlfit <- edgeR::glmQLFit(y_disp, design = design, robust = TRUE)
      qltest <- edgeR::glmQLFTest(qlfit, contrast = c_vec)
      tab <- qltest$table
      tab$FDR <- stats::p.adjust(tab$PValue, method = "BH")
      list(y_disp = y_disp, qlfit = qlfit, tab = tab)
    },
    warning = function(w) {
      warns <<- unique(c(warns, conditionMessage(w)))
      invokeRestart("muffleWarning")
    }
  )
  tab <- res$tab
  signed_z <- sign(tab$logFC) * sqrt(pmax(tab$F, 0))
  out_df <- data.frame(
    ave_expr = as.numeric(tab$logCPM),
    log2_fc = as.numeric(tab$logFC),
    test_stat = as.numeric(signed_z),
    f_stat = as.numeric(tab$F),
    p_value = as.numeric(tab$PValue),
    adj_p_value = as.numeric(tab$FDR),
    direction = ifelse(tab$logFC > 0, "up_in_focal", ifelse(tab$logFC < 0, "down_in_focal", "zero")),
    model_engine = "edgeR::glmQLFit(robust=TRUE)+glmQLFTest",
    scenario_id = paste0(scenario_id, "_edger_qlf"),
    stringsAsFactors = FALSE
  )
  out_df <- attach_gse279972_annotations(out_df, feature_annot_df, rownames(tab))
  out_df <- out_df[order(out_df$p_value, -abs(out_df$f_stat)), , drop = FALSE]
  rownames(out_df) <- NULL
  n_pooled <- if ("n_samples_pooled" %in% colnames(meta_f)) sum(meta_f$n_samples_pooled) else NA_integer_
  diag <- list(
    scenario_id = paste0(scenario_id, "_edger_qlf"),
    tier = "method_cross_check",
    model_engine = "edgeR::glmQLFit(robust=TRUE)+glmQLFTest",
    observation_unit = "donor_state_pseudobulk_profile",
    n_observations = nrow(meta_f),
    n_donors = length(unique(meta_f$donor_id)),
    n_profiles = nrow(meta_f),
    n_samples_pooled = as.integer(n_pooled),
    residual_df_median = stats::median(res$qlfit$df.residual),
    n_genes_retained = nrow(out_df),
    n_fdr_lt_005 = sum(out_df$adj_p_value < 0.05),
    n_up_fdr_lt_005 = sum(out_df$adj_p_value < 0.05 & out_df$log2_fc > 0),
    n_down_fdr_lt_005 = sum(out_df$adj_p_value < 0.05 & out_df$log2_fc < 0),
    warnings = if (length(warns) == 0L) list() else as.list(warns)
  )
  list(de_table = out_df, diagnostics = diag)
}

run_gse279972_equal_sample_weighted <- function(
    sample_counts_mat,
    sample_meta_df,
    feature_annot_df,
    primary_de_df,
    ref_state = "PLWM",
    alt_state = "Focal_Lesion"
) {
  y_s <- edgeR::calcNormFactors(edgeR::DGEList(counts = sample_counts_mat), method = "TMM")
  lcpm_s <- edgeR::cpm(y_s, log = TRUE, prior.count = 0.5)
  donors <- sort(unique(as.character(sample_meta_df$donor_id)))
  pb_cols <- list()
  pb_meta_rows <- list()
  for (d in donors) {
    for (st in c(ref_state, alt_state)) {
      gs <- as.character(sample_meta_df$gsm_accession[
        sample_meta_df$donor_id == d & sample_meta_df$tissue_state == st
      ])
      pid <- paste0(d, "__", st)
      pb_cols[[pid]] <- rowMeans(lcpm_s[, gs, drop = FALSE])
      pb_meta_rows[[pid]] <- data.frame(
        profile_id = pid, donor_id = d, tissue_state = st, stringsAsFactors = FALSE
      )
    }
  }
  avg_mat <- do.call(cbind, pb_cols)
  pb_meta <- do.call(rbind, pb_meta_rows)
  rownames(pb_meta) <- NULL
  keep_genes <- as.character(primary_de_df$ensembl_gene_id)
  avg_mat <- avg_mat[keep_genes, , drop = FALSE]

  pb_meta$tissue_state <- factor(pb_meta$tissue_state, levels = c(ref_state, alt_state))
  pb_meta$donor_id <- factor(pb_meta$donor_id)
  design <- stats::model.matrix(~ 0 + tissue_state + donor_id, data = pb_meta)
  c_expr <- sprintf("tissue_state%s - tissue_state%s", alt_state, ref_state)
  cm <- limma::makeContrasts(contrasts = c_expr, levels = design)
  colnames(cm) <- "Target_Contrast"
  fit_eb <- limma::eBayes(limma::contrasts.fit(limma::lmFit(avg_mat, design = design), cm), robust = TRUE)
  tt <- limma::topTable(fit_eb, coef = "Target_Contrast", number = Inf, sort.by = "none", adjust.method = "BH")
  out_df <- data.frame(
    ave_expr = as.numeric(tt$AveExpr),
    log2_fc = as.numeric(tt$logFC),
    test_stat = as.numeric(tt$t),
    p_value = as.numeric(tt$P.Value),
    adj_p_value = as.numeric(tt$adj.P.Val),
    direction = ifelse(tt$logFC > 0, "up_in_focal", ifelse(tt$logFC < 0, "down_in_focal", "zero")),
    model_engine = "limma::lmFit(equal_sample_weight_log2CPM)+eBayes(robust=TRUE)",
    scenario_id = "Primary_equal_sample_weighted",
    stringsAsFactors = FALSE
  )
  out_df <- attach_gse279972_annotations(out_df, feature_annot_df, rownames(tt))
  out_df <- out_df[order(out_df$p_value, -abs(out_df$test_stat)), , drop = FALSE]
  rownames(out_df) <- NULL
  list(
    de_table = out_df,
    diagnostics = list(
      scenario_id = "Primary_equal_sample_weighted",
      tier = "weighting_sensitivity",
      model_engine = "limma::lmFit(equal_sample_weight_log2CPM)+eBayes(robust=TRUE)",
      observation_unit = "donor_state_mean_of_sample_log2cpm",
      n_observations = nrow(pb_meta),
      n_donors = length(donors),
      n_profiles = nrow(pb_meta),
      n_samples_pooled = nrow(sample_meta_df),
      n_genes_retained = nrow(out_df),
      n_fdr_lt_005 = sum(out_df$adj_p_value < 0.05),
      n_up_fdr_lt_005 = sum(out_df$adj_p_value < 0.05 & out_df$log2_fc > 0),
      n_down_fdr_lt_005 = sum(out_df$adj_p_value < 0.05 & out_df$log2_fc < 0)
    )
  )
}

run_gse279972_dupcor_sensitivity <- function(
    sample_counts_mat,
    sample_meta_df,
    feature_annot_df,
    primary_de_df,
    ref_state = "PLWM",
    alt_state = "Focal_Lesion"
) {
  # Explicit safeguard: duplicateCorrelation estimates a single consensus within-donor
  # correlation across genes; it is NOT a conventional random-intercept LMM.
  smeta <- sample_meta_df
  smeta$tissue_state <- factor(smeta$tissue_state, levels = c(ref_state, alt_state))
  smeta$donor_id <- factor(smeta$donor_id)
  smeta$rqn <- as.numeric(smeta$rqn)
  smeta$inferred_batch <- factor(make.names(as.character(smeta$inferred_batch)))

  has_rqn <- all(is.finite(smeta$rqn)) && stats::sd(smeta$rqn) > 1e-8
  has_batch <- nlevels(smeta$inferred_batch) >= 2L
  if (has_rqn && has_batch) {
    formula_str <- "~ 0 + tissue_state + rqn + inferred_batch"
  } else if (has_rqn) {
    formula_str <- "~ 0 + tissue_state + rqn"
  } else if (has_batch) {
    formula_str <- "~ 0 + tissue_state + inferred_batch"
  } else {
    formula_str <- "~ 0 + tissue_state"
  }
  design <- stats::model.matrix(stats::as.formula(formula_str), data = smeta)
  c_expr <- sprintf("tissue_state%s - tissue_state%s", alt_state, ref_state)
  cm <- limma::makeContrasts(contrasts = c_expr, levels = design)
  colnames(cm) <- "Target_Contrast"

  keep_genes <- as.character(primary_de_df$ensembl_gene_id)
  y <- edgeR::calcNormFactors(
    edgeR::DGEList(counts = sample_counts_mat[keep_genes, , drop = FALSE]),
    method = "TMM"
  )
  warns <- character(0)
  res <- withCallingHandlers(
    {
      v <- limma::voom(y, design = design, plot = FALSE)
      dc <- limma::duplicateCorrelation(v, design = design, block = smeta$donor_id)
      fit <- limma::lmFit(
        v,
        design = design,
        block = smeta$donor_id,
        correlation = dc$consensus.correlation
      )
      fit_eb <- limma::eBayes(limma::contrasts.fit(fit, contrasts = cm), robust = TRUE)
      tt <- limma::topTable(
        fit_eb,
        coef = "Target_Contrast",
        number = Inf,
        sort.by = "none",
        adjust.method = "BH"
      )
      list(tt = tt, consensus_corr = dc$consensus.correlation)
    },
    warning = function(w) {
      warns <<- unique(c(warns, conditionMessage(w)))
      invokeRestart("muffleWarning")
    }
  )
  tt <- res$tt
  out_df <- data.frame(
    ave_expr = as.numeric(tt$AveExpr),
    log2_fc = as.numeric(tt$logFC),
    test_stat = as.numeric(tt$t),
    p_value = as.numeric(tt$P.Value),
    adj_p_value = as.numeric(tt$adj.P.Val),
    direction = ifelse(tt$logFC > 0, "up_in_focal", ifelse(tt$logFC < 0, "down_in_focal", "zero")),
    model_engine = "limma::voom+duplicateCorrelation(consensus_within_donor_corr_sensitivity_NOT_lmm)",
    scenario_id = "Primary_dupcor_sensitivity",
    stringsAsFactors = FALSE
  )
  out_df <- attach_gse279972_annotations(out_df, feature_annot_df, rownames(tt))
  out_df <- out_df[order(out_df$p_value, -abs(out_df$test_stat)), , drop = FALSE]
  rownames(out_df) <- NULL
  list(
    de_table = out_df,
    diagnostics = list(
      scenario_id = "Primary_dupcor_sensitivity",
      tier = "consensus_correlation_sensitivity",
      model_engine = "limma::voom+duplicateCorrelation(consensus_within_donor_corr_sensitivity_NOT_lmm)",
      formula = formula_str,
      consensus_within_donor_correlation = as.numeric(res$consensus_corr),
      statistical_note = paste(
        "Assumes a single consensus within-donor correlation across all genes;",
        "NOT a conventional random-intercept linear mixed model."
      ),
      observation_unit = "sample",
      n_observations = nrow(smeta),
      n_donors = nlevels(smeta$donor_id),
      n_samples_pooled = nrow(smeta),
      n_genes_retained = nrow(out_df),
      n_fdr_lt_005 = sum(out_df$adj_p_value < 0.05),
      n_up_fdr_lt_005 = sum(out_df$adj_p_value < 0.05 & out_df$log2_fc > 0),
      n_down_fdr_lt_005 = sum(out_df$adj_p_value < 0.05 & out_df$log2_fc < 0),
      warnings = if (length(warns) == 0L) list() else as.list(warns)
    )
  )
}

run_bio012_programs_on_de <- function(
    de_df,
    logcpm_mat,
    pb_meta_df,
    programs_list,
    scenario_id,
    ref_state = "PLWM",
    alt_state = "Focal_Lesion",
    min_size = 5L,
    max_size = 500L,
    n_perm_simple = 1000L,
    eps = 1e-50,
    seed = 20260401L
) {
  ens_ids <- as.character(de_df$ensembl_gene_id)
  tvals <- as.numeric(de_df$test_stat)
  ord <- order(-tvals, ens_ids)
  stats_vec <- tvals[ord]
  names(stats_vec) <- ens_ids[ord]

  pw_map <- lapply(programs_list, function(p) unique(intersect(as.character(p$ensembl_gene_ids), names(stats_vec))))
  pw_sizes <- vapply(pw_map, length, integer(1))
  pw_keep <- pw_map[pw_sizes >= min_size & pw_sizes <= max_size]

  fgsea_rows <- data.frame()
  if (length(pw_keep) > 0L) {
    set.seed(as.integer(seed))
    fg <- fgsea::fgseaMultilevel(
      pathways = pw_keep,
      stats = stats_vec,
      minSize = as.integer(min_size),
      maxSize = as.integer(max_size),
      eps = as.numeric(eps),
      scoreType = "std",
      gseaParam = 1,
      nPermSimple = as.integer(n_perm_simple),
      nproc = 1
    )
    fg_df <- as.data.frame(fg, stringsAsFactors = FALSE)
    fg_df$padj <- stats::p.adjust(fg_df$pval, method = "BH")
    dir_expected <- vapply(fg_df$pathway, function(pid) as.character(programs_list[[pid]]$bio010_direction), character(1))
    dir_match <- ifelse(
      dir_expected == "Up", fg_df$NES > 0, ifelse(dir_expected == "Down", fg_df$NES < 0, NA)
    )
    fgsea_rows <- data.frame(
      scenario_id = scenario_id,
      program_id = as.character(fg_df$pathway),
      bio010_direction = dir_expected,
      size = as.integer(fg_df$size),
      ES = as.numeric(fg_df$ES),
      NES = as.numeric(fg_df$NES),
      pval = as.numeric(fg_df$pval),
      padj = as.numeric(fg_df$padj),
      direction_match_bio010 = as.logical(dir_match),
      stringsAsFactors = FALSE
    )
  }

  # Paired donor-level z-score tests on TMM log2-CPM
  donor_rows <- list()
  donor_diff_rows <- list()
  if (!is.null(logcpm_mat) && !is.null(pb_meta_df)) {
    z_mat <- t(scale(t(logcpm_mat)))
    z_mat[!is.finite(z_mat)] <- 0
    donors <- sort(unique(as.character(pb_meta_df$donor_id)))
    for (pid in names(programs_list)) {
      g_in <- intersect(as.character(programs_list[[pid]]$ensembl_gene_ids), rownames(z_mat))
      if (length(g_in) < min_size) next
      diffs <- numeric(length(donors))
      for (k in seq_along(donors)) {
        d <- donors[k]
        p_ref <- as.character(pb_meta_df$profile_id[pb_meta_df$donor_id == d & pb_meta_df$tissue_state == ref_state])
        p_alt <- as.character(pb_meta_df$profile_id[pb_meta_df$donor_id == d & pb_meta_df$tissue_state == alt_state])
        diffs[k] <- mean(z_mat[g_in, p_alt]) - mean(z_mat[g_in, p_ref])
      }
      exp_dir <- as.character(programs_list[[pid]]$bio010_direction)
      exp_sign <- if (exp_dir == "Up") 1 else -1
      n_agree <- sum(sign(diffs) == exp_sign)
      agrees <- sign(diffs) == exp_sign
      donor_diff_rows[[pid]] <- data.frame(
        scenario_id = scenario_id,
        program_id = pid,
        bio010_direction = exp_dir,
        donor_id = donors,
        mean_z_diff_alt_minus_ref = as.numeric(diffs),
        agrees_bio010_dir = as.logical(agrees),
        stringsAsFactors = FALSE
      )
      tp <- if (length(diffs) >= 2L && stats::sd(diffs) > 0) stats::t.test(diffs, mu = 0)$p.value else NA_real_
      wp <- if (length(diffs) >= 2L && any(diffs != 0)) {
        suppressWarnings(stats::wilcox.test(diffs, mu = 0, exact = FALSE)$p.value)
      } else {
        NA_real_
      }
      donor_rows[[pid]] <- data.frame(
        scenario_id = scenario_id,
        program_id = pid,
        bio010_direction = exp_dir,
        n_genes_measured = length(g_in),
        n_donors = length(donors),
        n_donors_agree_bio010_dir = as.integer(n_agree),
        donors_disagree_bio010_dir = paste(donors[!agrees], collapse = ";"),
        mean_z_diff = mean(diffs),
        paired_t_p = as.numeric(tp),
        wilcoxon_p = as.numeric(wp),
        stringsAsFactors = FALSE
      )
    }
  }
  donor_df <- if (length(donor_rows) > 0L) do.call(rbind, donor_rows) else data.frame()
  if (nrow(donor_df) > 0L) {
    rownames(donor_df) <- NULL
    donor_df$paired_t_bh <- stats::p.adjust(donor_df$paired_t_p, method = "BH")
  }
  donor_diff_df <- if (length(donor_diff_rows) > 0L) do.call(rbind, donor_diff_rows) else data.frame()
  if (nrow(donor_diff_df) > 0L) rownames(donor_diff_df) <- NULL
  list(fgsea = fgsea_rows, donor_tests = donor_df, donor_diffs = donor_diff_df)
}
