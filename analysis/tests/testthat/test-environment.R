test_that("all required R and Bioconductor packages load cleanly", {
  required <- c("edgeR", "limma", "fgsea", "sva", "arrow", "jsonlite", "testthat")
  for (pkg in required) {
    expect_true(requireNamespace(pkg, quietly = TRUE), info = paste("Missing:", pkg))
    expect_true(nzchar(as.character(utils::packageVersion(pkg))))
  }
})

test_that("edgeR::voomLmFit, limma::eBayes, and edgeR QLF execute on synthetic paired counts", {
  set.seed(42)
  n_genes <- 60
  n_donors <- 4
  donor <- factor(rep(paste0("SYNTH_D", seq_len(n_donors)), each = 2))
  state <- factor(rep(c("REF", "ALT"), times = n_donors), levels = c("REF", "ALT"))

  counts <- matrix(
    stats::rpois(n_genes * length(donor), lambda = 40),
    nrow = n_genes,
    ncol = length(donor),
    dimnames = list(paste0("SYNTH_G", seq_len(n_genes)), paste0("S", seq_along(donor)))
  )
  # Inject synthetic exact-zero row to exercise structural-zero df tracking
  counts[1, state == "REF"] <- 0L

  y <- edgeR::DGEList(counts = counts)
  y <- edgeR::calcNormFactors(y, method = "TMM")
  design <- stats::model.matrix(~ 0 + state + donor)

  # Primary framework: voomLmFit with donor fixed effects (block = NULL)
  fit <- edgeR::voomLmFit(y, design = design, block = NULL)
  contr <- limma::makeContrasts(ALT_vs_REF = stateALT - stateREF, levels = design)
  fit2 <- limma::contrasts.fit(fit, contr)
  fit2 <- limma::eBayes(fit2, robust = TRUE)
  tt <- limma::topTable(fit2, coef = "ALT_vs_REF", number = Inf, confint = TRUE)

  expect_equal(nrow(tt), n_genes)
  expect_true(all(c("logFC", "CI.L", "CI.R", "t", "P.Value", "adj.P.Val") %in% names(tt)))
  expect_true(all(is.finite(tt$logFC)))

  # Bundled cross-check: edgeR Quasi-Likelihood F-test
  y_disp <- edgeR::estimateDisp(y, design = design, robust = TRUE)
  qlfit <- edgeR::glmQLFit(y_disp, design = design, robust = TRUE)
  qlf <- edgeR::glmQLFTest(qlfit, contrast = contr[, "ALT_vs_REF"])
  expect_equal(nrow(qlf$table), n_genes)
})

test_that("fgsea executes cleanly on a small synthetic ranked vector", {
  set.seed(42)
  genes <- paste0("SYNTH_G", seq_len(60))
  ranks <- stats::setNames(stats::rnorm(60), genes)
  ranks <- sort(ranks, decreasing = TRUE)
  pathways <- list(
    SYNTH_PATHWAY_A = genes[1:15],
    SYNTH_PATHWAY_B = genes[21:35]
  )
  res <- suppressWarnings(fgsea::fgsea(pathways = pathways, stats = ranks, minSize = 5, maxSize = 50))
  expect_equal(nrow(res), 2L)
  expect_true(all(c("pathway", "NES", "pval", "padj") %in% names(res)))
})

test_that("diagnostic sva runs on a synthetic expression matrix", {
  set.seed(42)
  expr <- matrix(stats::rnorm(50 * 8), nrow = 50, ncol = 8)
  grp <- factor(rep(c("A", "B"), each = 4))
  mod <- stats::model.matrix(~ grp)
  mod0 <- stats::model.matrix(~ 1, data = data.frame(grp = grp))
  n_sv <- sva::num.sv(expr, mod, method = "be")
  expect_true(is.numeric(n_sv) && length(n_sv) == 1L && n_sv >= 0)
  expect_equal(ncol(mod0), 1L)
})

test_that("arrow Parquet and jsonlite JSON round-trips preserve core types", {
  tmp_dir <- tempdir()
  pq_file <- file.path(tmp_dir, "r_synth_roundtrip.parquet")
  js_file <- file.path(tmp_dir, "r_synth_manifest.json")

  df <- data.frame(
    feature_id = c("SYNTH_G1", "SYNTH_G2", "SYNTH_G3"),
    raw_count = c(10L, 0L, 250L),
    metric_value = c(1.5, NA_real_, -0.25),
    included = c(TRUE, FALSE, TRUE),
    stringsAsFactors = FALSE
  )
  arrow::write_parquet(df, pq_file)
  reloaded <- as.data.frame(arrow::read_parquet(pq_file))
  expect_equal(reloaded$feature_id, df$feature_id)
  expect_equal(reloaded$raw_count, df$raw_count)
  expect_equal(reloaded$included, df$included)
  expect_true(is.na(reloaded$metric_value[2]))
  expect_equal(reloaded$metric_value[c(1, 3)], df$metric_value[c(1, 3)])

  meta <- list(run_id = "synth_r_001", n_donors = 4L, ok = TRUE)
  jsonlite::write_json(meta, js_file, auto_unbox = TRUE, pretty = TRUE)
  meta_back <- jsonlite::read_json(js_file)
  expect_equal(meta_back$run_id, "synth_r_001")
  expect_equal(meta_back$n_donors, 4L)
  expect_true(meta_back$ok)
})
