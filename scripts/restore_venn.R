#!/usr/bin/env Rscript
# Add the optional Venn renderer to the restored core library.
EXPECTED_R_VERSION <- "4.5.2"

require_r_version <- function(
    expected = EXPECTED_R_VERSION,
    actual = as.character(getRversion())) {
  if (!identical(actual, expected)) {
    found <- if (length(actual) == 1L) actual else "<missing>"
    stop("R ", expected, " is required; found ", found, call. = FALSE)
  }
  invisible(actual)
}

verify_installed_package <- function(
    lib, name, version, load_namespace = TRUE) {
  lib <- normalizePath(lib, mustWork = TRUE)
  entry <- file.path(lib, name)
  description <- file.path(entry, "DESCRIPTION")
  if (!dir.exists(entry) || !file.exists(description)) {
    stop("missing main-library package: ", name, " in ", lib, call. = FALSE)
  }

  fields <- tryCatch(
    read.dcf(description, fields = c("Package", "Version")),
    error = function(error) NULL
  )
  if (is.null(fields) || nrow(fields) != 1L ||
      is.na(fields[1L, "Package"]) || is.na(fields[1L, "Version"])) {
    stop("unreadable DESCRIPTION for ", name, " in ", entry, call. = FALSE)
  }
  installed_name <- unname(fields[1L, "Package"])
  installed_version <- unname(fields[1L, "Version"])
  if (!identical(installed_name, name)) {
    stop(
      "expected package ", name, " in ", lib, "; found ", installed_name,
      call. = FALSE
    )
  }
  if (!identical(installed_version, version)) {
    stop(
      "expected ", name, " ", version, " in ", lib, "; found ",
      installed_version, call. = FALSE
    )
  }

  found <- suppressWarnings(find.package(name, lib.loc = lib, quiet = TRUE))
  if (length(found) != 1L ||
      !identical(
        normalizePath(found, mustWork = TRUE),
        normalizePath(entry, mustWork = TRUE)
      )) {
    stop("unexpected package location for ", name, ": ", found, call. = FALSE)
  }

  if (load_namespace) {
    # A library entry can be a symlink into the renv cache.
    resolved <- getNamespaceInfo(loadNamespace(name, lib.loc = lib), "path")
    if (!identical(
      normalizePath(resolved, mustWork = TRUE),
      normalizePath(entry, mustWork = TRUE)
    )) {
      stop("unexpected package location for ", name, ": ", resolved, call. = FALSE)
    }
  }
  invisible(entry)
}

main <- function(
    args = commandArgs(trailingOnly = TRUE),
    invocation = commandArgs(FALSE)) {
  if (length(args) != 1L || !nzchar(args[[1L]])) {
    stop("usage: Rscript scripts/restore_venn.R <absolute-main-library-path>")
  }
  lib <- args[[1L]]
  absolute <- if (.Platform$OS.type == "windows") {
    grepl("^([A-Za-z]:[/\\\\]|[/\\\\]{2})", lib)
  } else {
    startsWith(lib, "/")
  }
  if (!absolute) stop("main library must be an absolute path: ", lib)
  if (!dir.exists(lib)) stop("main library does not exist: ", lib)

  require_r_version()
  lib <- normalizePath(lib, mustWork = TRUE)
  .libPaths(c(lib, .libPaths()))

  scripts <- sub("^--file=", "", grep("^--file=", invocation, value = TRUE))
  if (length(scripts) != 1L) {
    stop("cannot determine restore_venn.R path", call. = FALSE)
  }
  root <- dirname(dirname(normalizePath(scripts, mustWork = TRUE)))
  lockfile <- file.path(root, "renv.venn.lock")
  if (!requireNamespace("renv", quietly = TRUE)) {
    stop("restore the core R library first", call. = FALSE)
  }

  venn_lock <- renv::lockfile_read(lockfile)
  venn_r <- venn_lock$R$Version
  if (length(venn_r) != 1L || !identical(as.character(venn_r), EXPECTED_R_VERSION)) {
    stop("renv.venn.lock must require R ", EXPECTED_R_VERSION, call. = FALSE)
  }
  records <- venn_lock$Packages
  if (!identical(names(records), "VennDiagram") ||
      !identical(records$VennDiagram$Version, "1.8.2")) {
    stop("renv.venn.lock must pin only VennDiagram 1.8.2", call. = FALSE)
  }

  # VennDiagram's non-base dependencies must already match the core lock.
  core_lock <- renv::lockfile_read(file.path(root, "renv.lock"))
  core_r <- core_lock$R$Version
  if (length(core_r) != 1L || !identical(as.character(core_r), EXPECTED_R_VERSION)) {
    stop("renv.lock must require R ", EXPECTED_R_VERSION, call. = FALSE)
  }
  core <- core_lock$Packages
  for (name in c("formatR", "lambda.r", "futile.options", "futile.logger")) {
    version <- core[[name]]$Version
    if (!is.character(version) || length(version) != 1L) {
      stop("renv.lock is missing ", name, call. = FALSE)
    }
    verify_installed_package(lib, name, version)
  }
  renv::restore(
    project = root,
    library = lib,
    lockfile = lockfile,
    packages = "VennDiagram",
    clean = FALSE,
    prompt = FALSE
  )
  verify_installed_package(lib, "VennDiagram", records$VennDiagram$Version)
  cat("VennDiagram 1.8.2 loaded from", file.path(lib, "VennDiagram"), "\n")
}

if (sys.nframe() == 0L) main()
