# BIO-011 R statistical functions for Donor x Niche spatial pseudobulk & program testing.

detect_r_chip_confounding <- function(meta_df) {
  lesion_classes <- sort(unique(as.character(meta_df$lesion_classification)))
  if (length(lesion_classes) < 2L) {
    return(list(confounded = FALSE, reason = "single_lesion_class"))
  }
  ci_rows <- meta_df[meta_df$lesion_classification == "Chronic Inactive", , drop = FALSE]
  ca_rows <- meta_df[meta_df$lesion_classification == "Chronic Active", , drop = FALSE]
  ci_chips <- unique(unlist(strsplit(as.character(ci_rows$visium_chips), ";")))
  ca_chips <- unique(unlist(strsplit(as.character(ca_rows$visium_chips), ";")))
  ci_donors <- unique(as.character(ci_rows$donor_id))
  shared_chips <- intersect(ci_chips, ca_chips)
  if (length(shared_chips) == 0L || length(ci_donors) < 2L) {
    return(list(
      confounded = TRUE,
      reason = sprintf(
        "Blocked inter-class model: Chronic Inactive (n_donors=%d, chips=%s) shares 0 chips with Chronic Active (%s).",
        length(ci_donors),
        paste(ci_chips, collapse = ","),
        paste(ca_chips, collapse = ",")
      )
    ))
  }
  list(confounded = FALSE, reason = "not_completely_collinear")
}

validate_spatial_pseudobulk_design <- function(counts_mat, meta_df) {
  req_cols <- c("donor_niche_id", "donor_id", "niche")
  missing <- setdiff(req_cols, colnames(meta_df))
  if (length(missing) > 0L) {
    stop(sprintf("Missing metadata columns: %s", paste(missing, collapse = ", ")))
  }
  if (!identical(colnames(counts_mat), as.character(meta_df$donor_niche_id))) {
    stop("Column names of counts_mat do not match meta_df$donor_niche_id.")
  }
  if (any(is.na(counts_mat)) || any(counts_mat < 0)) {
    stop("Counts matrix contains NA or negative values.")
  }

  # Verify each included donor has all 3 niches (PPWM, LR, LC) cleanly
  donors <- sort(unique(as.character(meta_df$donor_id)))
  expected_niches <- c("PPWM", "LR", "LC")
  for (d in donors) {
    sub <- meta_df[meta_df$donor_id == d, , drop = FALSE]
    if (anyDuplicated(sub$niche) > 0L) {
      stop(sprintf("Duplicate niche rows found for donor %s.", d))
    }
    if (!all(expected_niches %in% sub$niche)) {
      stop(sprintf("Donor %s is missing one or more required WM niches (PPWM, LR, LC).", d))
    }
  }

  niche_f <- factor(as.character(meta_df$niche), levels = c("PPWM", "LR", "LC"))
  donor_f <- factor(as.character(meta_df$donor_id))
  design <- stats::model.matrix(~ 0 + niche_f + donor_f)
  colnames(design) <- sub("^niche_f", "", colnames(design))
  design_rank <- qr(design)$rank
  if (design_rank < ncol(design)) {
    stop(sprintf("Design matrix is rank-deficient (%d < %d).", design_rank, ncol(design)))
  }

  contrasts <- limma::makeContrasts(
    LR_vs_PPWM = LR - PPWM,
    LC_vs_PPWM = LC - PPWM,
    LR_vs_LC = LR - LC,
    levels = design
  )

  list(
    n_donors = length(donors),
    n_profiles = nrow(meta_df),
    design = design,
    design_rank = as.integer(design_rank),
    design_ncol = as.integer(ncol(design)),
    residual_df_expected = as.integer(nrow(meta_df) - design_rank),
    contrasts = contrasts,
    niche_factor = niche_f
  )
}

run_fgsea_on_spatial_t <- function(
    t_vec,
    program_list,
    cohort_set,
    contrast_name,
    min_size = 5L,
    max_size = 500L,
    n_perm_simple = 1000L,
    eps = 1e-50,
    seed = 20260401L
) {
  gids <- names(t_vec)
  ord <- order(-as.numeric(t_vec), gids)
  ranked <- as.numeric(t_vec)[ord]
  names(ranked) <- gids[ord]

  filtered <- list()
  for (pid in names(program_list)) {
    in_u <- unique(intersect(as.character(program_list[[pid]]), names(ranked)))
    if (length(in_u) >= min_size && length(in_u) <= max_size) {
      filtered[[pid]] <- in_u
    }
  }
  if (length(filtered) == 0L) {
    return(data.frame())
  }

  warns <- character(0)
  res <- withCallingHandlers(
    {
      set.seed(as.integer(seed))
      fgsea::fgseaMultilevel(
        pathways = filtered,
        stats = ranked,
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
  le_str <- vapply(df$leadingEdge, function(x) paste(as.character(x), collapse = ";"), character(1))
  le_cnt <- vapply(df$leadingEdge, length, integer(1))

  data.frame(
    cohort_set = rep(cohort_set, nrow(df)),
    contrast = rep(contrast_name, nrow(df)),
    pathway = as.character(df$pathway),
    pval = as.numeric(df$pval),
    padj = as.numeric(df$padj),
    ES = as.numeric(df$ES),
    NES = as.numeric(df$NES),
    size = as.integer(df$size),
    leading_edge_size = as.integer(le_cnt),
    leading_edge_genes = le_str,
    warnings = rep(paste(warns, collapse = " | "), nrow(df)),
    stringsAsFactors = FALSE
  )
}

run_spatial_donor_niche_voom <- function(
    counts_mat,
    meta_df,
    cohort_set,
    program_list,
    run_fgsea = TRUE
) {
  val <- validate_spatial_pseudobulk_design(counts_mat, meta_df)
  y <- edgeR::DGEList(counts = counts_mat)
  keep <- edgeR::filterByExpr(y, design = val$design, group = val$niche_factor)
  y_filt <- y[keep, , keep.lib.sizes = FALSE]
  y_filt <- edgeR::calcNormFactors(y_filt, method = "TMM")

  warns <- character(0)
  fit_c <- withCallingHandlers(
    {
      fit <- edgeR::voomLmFit(
        counts = y_filt,
        design = val$design,
        block = NULL,
        normalize.method = "none",
        sample.weights = FALSE
      )
      fit2 <- limma::contrasts.fit(fit, val$contrasts)
      limma::eBayes(fit2, robust = TRUE)
    },
    warning = function(w) {
      warns <<- unique(c(warns, conditionMessage(w)))
      invokeRestart("muffleWarning")
    }
  )

  de_tables <- list()
  fgsea_rows <- list()
  contrast_names <- colnames(val$contrasts)
  for (cname in contrast_names) {
    tt <- limma::topTable(fit_c, coef = cname, number = Inf, sort.by = "none", confint = TRUE)
    de_df <- data.frame(
      gene_symbol = rownames(tt),
      cohort_set = rep(cohort_set, nrow(tt)),
      contrast = rep(cname, nrow(tt)),
      log2_fc = as.numeric(tt$logFC),
      ci95_low = as.numeric(tt$CI.L),
      ci95_high = as.numeric(tt$CI.R),
      ave_expr = as.numeric(tt$AveExpr),
      test_stat = as.numeric(tt$t),
      p_value = as.numeric(tt$P.Value),
      adj_p_value = as.numeric(tt$adj.P.Val),
      stringsAsFactors = FALSE
    )
    de_tables[[cname]] <- de_df

    if (isTRUE(run_fgsea)) {
      t_vec <- de_df$test_stat
      names(t_vec) <- de_df$gene_symbol
      fg_df <- run_fgsea_on_spatial_t(
        t_vec = t_vec,
        program_list = program_list,
        cohort_set = cohort_set,
        contrast_name = cname
      )
      fgsea_rows[[cname]] <- fg_df
    }
  }

  diag <- list(
    cohort_set = cohort_set,
    n_donors = val$n_donors,
    n_profiles = val$n_profiles,
    design_rank = val$design_rank,
    design_ncol = val$design_ncol,
    residual_df_median = stats::median(fit_c$df.residual),
    df_prior_median = round(stats::median(fit_c$df.prior), 6),
    n_input_genes = nrow(counts_mat),
    n_genes_retained = nrow(y_filt),
    tmm_norm_factors = as.list(stats::setNames(
      round(y_filt$samples$norm.factors, 5),
      colnames(y_filt)
    )),
    contrasts_fdr_lt_005 = stats::setNames(
      lapply(de_tables, function(df) as.integer(sum(df$adj_p_value < 0.05, na.rm = TRUE))),
      contrast_names
    ),
    contrasts_fdr_lt_010 = stats::setNames(
      lapply(de_tables, function(df) as.integer(sum(df$adj_p_value < 0.10, na.rm = TRUE))),
      contrast_names
    ),
    warnings = warns
  )

  list(
    de_tables = de_tables,
    fgsea_table = if (length(fgsea_rows) > 0L) do.call(rbind, fgsea_rows) else data.frame(),
    diagnostics = diag
  )
}

run_donor_program_paired_tests <- function(scores_df, cohort_set, donor_subset) {
  sub <- scores_df[scores_df$donor_id %in% donor_subset, , drop = FALSE]
  programs <- sort(unique(as.character(sub$program_id)))
  contrasts <- list(
    LR_vs_PPWM = c("LR", "PPWM"),
    LC_vs_PPWM = c("LC", "PPWM"),
    LR_vs_LC = c("LR", "LC")
  )

  rows <- list()
  for (pid in programs) {
    psub <- sub[sub$program_id == pid, , drop = FALSE]
    bdir <- as.character(psub$bio010_direction[[1L]])
    exp_sign <- if (bdir == "Up") 1.0 else -1.0
    for (cname in names(contrasts)) {
      n_hi <- contrasts[[cname]][[1L]]
      n_lo <- contrasts[[cname]][[2L]]
      a_df <- psub[psub$niche == n_hi, c("donor_id", "donor_niche_zscore")]
      b_df <- psub[psub$niche == n_lo, c("donor_id", "donor_niche_zscore")]
      m <- merge(a_df, b_df, by = "donor_id", suffixes = c("_hi", "_lo"))
      diffs <- m$donor_niche_zscore_hi - m$donor_niche_zscore_lo
      n_d <- length(diffs)
      if (n_d < 2L) next

      tt <- stats::t.test(diffs, mu = 0.0)
      wt <- suppressWarnings(stats::wilcox.test(diffs, mu = 0.0, exact = FALSE))
      n_pos <- sum(diffs > 0)
      n_neg <- sum(diffs < 0)
      n_exp <- sum((diffs * exp_sign) > 0)
      rows[[length(rows) + 1L]] <- data.frame(
        cohort_set = cohort_set,
        contrast = cname,
        program_id = pid,
        bio010_direction = bdir,
        n_donors = as.integer(n_d),
        mean_paired_diff = round(mean(diffs), 4),
        median_paired_diff = round(stats::median(diffs), 4),
        sd_paired_diff = round(stats::sd(diffs), 4),
        n_donors_positive = as.integer(n_pos),
        n_donors_negative = as.integer(n_neg),
        n_donors_expected_sign = as.integer(n_exp),
        paired_t_stat = round(as.numeric(tt$statistic), 4),
        paired_t_p = as.numeric(tt$p.value),
        wilcoxon_p = as.numeric(wt$p.value),
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, rows)
}
