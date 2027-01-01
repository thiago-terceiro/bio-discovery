#!/usr/bin/env Rscript
# Runner for BioDiscovery R environment integrity tests.

if (!any(grepl("renv/library", gsub("\\\\", "/", .libPaths()), fixed = TRUE))) {
  if (file.exists(file.path("analysis", "renv", "activate.R"))) {
    local({
      old_wd <- setwd("analysis")
      on.exit(setwd(old_wd), add = TRUE)
      invisible(capture.output(suppressMessages(source(file.path("renv", "activate.R")))))
    })
  }
}

suppressPackageStartupMessages(library(testthat))

test_path <- if (dir.exists(file.path("tests", "testthat"))) {
  file.path("tests", "testthat")
} else {
  file.path("analysis", "tests", "testthat")
}

res <- testthat::test_dir(test_path, stop_on_failure = TRUE)
invisible(res)
