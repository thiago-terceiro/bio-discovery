#!/usr/bin/env Rscript
# Diagnostic verification script for the BioDiscovery R/Bioconductor environment.

args <- commandArgs(trailingOnly = TRUE)
emit_json <- "--json" %in% args

# Support running either from analysis/ (auto-activated via .Rprofile) or repo root.
if (!any(grepl("renv/library", gsub("\\\\", "/", .libPaths()), fixed = TRUE))) {
  if (file.exists(file.path("analysis", "renv", "activate.R"))) {
    local({
      old_wd <- setwd("analysis")
      on.exit(setwd(old_wd), add = TRUE)
      invisible(capture.output(suppressMessages(source(file.path("renv", "activate.R")))))
    })
  } else if (file.exists(file.path("renv", "activate.R"))) {
    invisible(capture.output(suppressMessages(source(file.path("renv", "activate.R")))))
  }
}

required_packages <- c(
  "edgeR",
  "limma",
  "fgsea",
  "sva",
  "arrow",
  "jsonlite",
  "testthat"
)

r_exe <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
r_version <- paste(R.version$major, R.version$minor, sep = ".")
r_version_full <- R.version.string
os_info <- paste(Sys.info()[["sysname"]], Sys.info()[["release"]], Sys.info()[["machine"]])
lib_paths <- .libPaths()

bioc_version <- NA_character_
bioc_ok <- FALSE
if (requireNamespace("BiocManager", quietly = TRUE)) {
  bioc_version <- as.character(BiocManager::version())
  bioc_ok <- TRUE
}

renv_active <- FALSE
renv_lock_exists <- file.exists("renv.lock") || file.exists(file.path("analysis", "renv.lock"))
renv_status_summary <- "renv not installed"
if (requireNamespace("renv", quietly = TRUE)) {
  renv_active <- any(grepl("renv/library", gsub("\\\\", "/", lib_paths), fixed = TRUE))
  renv_status_summary <- tryCatch({
    st <- capture.output(renv::status())
    paste(st, collapse = "\n")
  }, error = function(e) paste("renv::status error:", conditionMessage(e)))
}

renv_lib_candidates <- lib_paths[grepl("renv/library", gsub("\\\\", "/", lib_paths), fixed = TRUE)]
renv_lib_dir <- if (length(renv_lib_candidates) > 0) renv_lib_candidates[[1]] else NA_character_

pkg_results <- lapply(required_packages, function(pkg) {
  installed <- requireNamespace(pkg, quietly = TRUE)
  ver <- if (installed) as.character(utils::packageVersion(pkg)) else NA_character_
  loaded <- FALSE
  lib_loc <- NA_character_
  err <- NA_character_
  if (installed) {
    lib_loc <- tryCatch(find.package(pkg), error = function(e) NA_character_)
    loaded <- tryCatch({
      invisible(capture.output(suppressMessages(suppressPackageStartupMessages(
        library(pkg, character.only = TRUE)
      ))))
      TRUE
    }, error = function(e) {
      err <<- conditionMessage(e)
      FALSE
    })
  } else {
    err <- "Package not installed"
  }
  in_renv_lib <- !is.na(renv_lib_dir) && dir.exists(file.path(renv_lib_dir, pkg))
  list(
    name = pkg,
    installed = installed,
    loaded = loaded,
    in_renv_library = in_renv_lib,
    version = ver,
    location = lib_loc,
    error = err
  )
})

all_pkgs_ok <- all(vapply(
  pkg_results,
  function(x) isTRUE(x$installed) && isTRUE(x$loaded) && isTRUE(x$in_renv_library),
  logical(1)
))
r_ver_ok <- utils::compareVersion(r_version, "4.4.0") >= 0
healthy <- isTRUE(r_ver_ok) && isTRUE(bioc_ok) && isTRUE(renv_active) && isTRUE(renv_lock_exists) && isTRUE(all_pkgs_ok)

if (emit_json) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop("jsonlite is required for --json output.")
  }
  payload <- list(
    r_executable = r_exe,
    r_version = r_version,
    r_version_full = r_version_full,
    operating_system = os_info,
    bioconductor_version = bioc_version,
    lib_paths = lib_paths,
    renv_active = renv_active,
    renv_lock_exists = renv_lock_exists,
    packages = pkg_results,
    healthy = healthy
  )
  cat(jsonlite::toJSON(payload, auto_unbox = TRUE, pretty = TRUE), "\n")
} else {
  cat("=== BioDiscovery R Environment Diagnostics ===\n")
  cat(sprintf("R executable      : %s\n", r_exe))
  cat(sprintf("R version         : %s\n", r_version_full))
  cat(sprintf("Operating system  : %s\n", os_info))
  cat(sprintf("Bioconductor      : %s\n", if (is.na(bioc_version)) "NOT INSTALLED" else bioc_version))
  cat(sprintf("renv library active: %s\n", renv_active))
  cat(sprintf("renv.lock present : %s\n", renv_lock_exists))
  cat(sprintf("Active .libPaths  : %s\n", paste(lib_paths, collapse = " ; ")))
  cat("\nRequired packages:\n")
  for (p in pkg_results) {
    tag <- if (isTRUE(p$installed) && isTRUE(p$loaded) && isTRUE(p$in_renv_library)) "OK" else "FAIL"
    ver <- if (is.na(p$version)) "missing" else p$version
    loc_label <- if (isTRUE(p$in_renv_library)) "renv library" else if (is.na(p$location)) "none" else p$location
    extra <- if (!is.na(p$error)) paste0(" | ", p$error) else ""
    cat(sprintf("  [%s] %-10s %-10s (%s)%s\n", tag, p$name, ver, loc_label, extra))
  }
  cat(sprintf("\nOverall status    : %s\n", if (healthy) "PASS" else "FAIL"))
}

if (!healthy) {
  quit(status = 1)
}
