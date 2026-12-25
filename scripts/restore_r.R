#!/usr/bin/env Rscript
# Restore the pinned R library and verify every package in the target library.
EXPECTED_R_VERSION <- "4.5.2"

library_issues <- function(lib, expected) {
  if (!is.character(lib) || length(lib) != 1L || !nzchar(lib)) {
    stop("invalid main library path", call. = FALSE)
  }
  lib <- normalizePath(lib, mustWork = TRUE)
  if (!is.list(expected) || is.null(names(expected)) ||
      any(!nzchar(names(expected)))) {
    stop("expected package records must be named", call. = FALSE)
  }

  issues <- character()
  for (name in sort(names(expected))) {
    record <- expected[[name]]
    if (!is.list(record)) {
      issues[[name]] <- paste0(name, ": expected record is not a list")
      next
    }
    version <- record$Version
    if (!is.character(version) || length(version) != 1L || !nzchar(version)) {
      issues[[name]] <- paste0(name, ": invalid expected version")
      next
    }

    entry <- file.path(lib, name)
    description <- file.path(entry, "DESCRIPTION")
    if (!dir.exists(entry) || !file.exists(description)) {
      issues[[name]] <- paste0(name, " ", version, ": missing from ", lib)
      next
    }

    fields <- tryCatch(
      read.dcf(description, fields = c("Package", "Version")),
      error = function(error) NULL
    )
    if (is.null(fields) || nrow(fields) != 1L ||
        is.na(fields[1L, "Package"]) || is.na(fields[1L, "Version"])) {
      issues[[name]] <- paste0(
        name, " ", version, ": unreadable DESCRIPTION in ", entry
      )
      next
    }

    installed_name <- unname(fields[1L, "Package"])
    installed_version <- unname(fields[1L, "Version"])
    if (!identical(installed_name, name)) {
      issues[[name]] <- paste0(
        name, " ", version, ": DESCRIPTION Package is ", installed_name
      )
      next
    }
    if (!identical(installed_version, version)) {
      issues[[name]] <- paste0(
        name, " expected ", version, "; found ", installed_version,
        " in ", lib
      )
      next
    }

    found <- suppressWarnings(find.package(name, lib.loc = lib, quiet = TRUE))
    if (length(found) != 1L ||
        !identical(
          normalizePath(found, mustWork = TRUE),
          normalizePath(entry, mustWork = TRUE)
        )) {
      issues[[name]] <- paste0(
        name, " ", version, ": not resolved from ", entry
      )
    }
  }
  if (length(issues) == 0L) {
    return(character())
  }
  issues[order(names(issues))]
}

verify_library <- function(lib, expected) {
  if (!is.character(lib) || length(lib) != 1L || !nzchar(lib)) {
    stop("invalid main library path", call. = FALSE)
  }
  lib <- normalizePath(lib, mustWork = TRUE)
  issues <- library_issues(lib, expected)
  if (length(issues) > 0L) {
    stop(
      "main-library verification failed:\n",
      paste0(" - ", unname(issues), collapse = "\n"),
      call. = FALSE
    )
  }
  cat("verified ", length(expected), " packages in ", lib, "\n", sep = "")
  invisible(expected)
}

read_expected <- function(lockfiles, expected_r) {
  expected <- list()
  repositories <- character()
  bioconductor_version <- NULL
  for (lockfile in lockfiles) {
    lock <- renv::lockfile_read(lockfile)
    lock_r <- lock$R$Version
    if (length(lock_r) != 1L || !identical(as.character(lock_r), expected_r)) {
      found_r <- if (length(lock_r) == 1L) as.character(lock_r) else "<missing>"
      stop(
        lockfile, " requires R ", found_r, "; expected ", expected_r,
        call. = FALSE
      )
    }

    lock_repositories <- lock$R$Repositories
    if (length(lock_repositories) > 0L) {
      if (!is.list(lock_repositories) || is.null(names(lock_repositories)) ||
          any(!nzchar(names(lock_repositories)))) {
        stop(lockfile, " has invalid repository metadata", call. = FALSE)
      }
      for (repository_name in names(lock_repositories)) {
        repository_url <- lock_repositories[[repository_name]]
        if (!is.character(repository_url) || length(repository_url) != 1L ||
            !nzchar(repository_url)) {
          stop(
            lockfile, " has an invalid URL for repository ", repository_name,
            call. = FALSE
          )
        }
        previous_url <- if (repository_name %in% names(repositories)) {
          repositories[[repository_name]]
        } else {
          NULL
        }
        if (!is.null(previous_url) && !identical(previous_url, repository_url)) {
          stop(
            "conflicting URLs for repository ", repository_name, ": ",
            previous_url, " and ", repository_url, call. = FALSE
          )
        }
        repositories[[repository_name]] <- repository_url
      }
    }

    lock_bioconductor <- lock$Bioconductor$Version
    if (!is.null(lock_bioconductor)) {
      if (!is.character(lock_bioconductor) ||
          length(lock_bioconductor) != 1L || !nzchar(lock_bioconductor)) {
        stop(lockfile, " has an invalid Bioconductor version", call. = FALSE)
      }
      if (!is.null(bioconductor_version) &&
          !identical(bioconductor_version, lock_bioconductor)) {
        stop(
          "conflicting Bioconductor versions: ", bioconductor_version,
          " and ", lock_bioconductor, call. = FALSE
        )
      }
      bioconductor_version <- lock_bioconductor
    }

    packages <- lock$Packages
    if (!is.list(packages) || length(packages) == 0L ||
        is.null(names(packages)) || any(!nzchar(names(packages)))) {
      stop(lockfile, " has no valid package records", call. = FALSE)
    }
    for (name in names(packages)) {
      record <- packages[[name]]
      version <- record$Version
      if (!is.character(version) || length(version) != 1L || !nzchar(version)) {
        stop(lockfile, " has an invalid Version for ", name, call. = FALSE)
      }
      record_name <- record$Package
      if (!is.null(record_name) &&
          (!is.character(record_name) || length(record_name) != 1L ||
           !identical(record_name, name))) {
        stop(lockfile, " Package field mismatch for ", name, call. = FALSE)
      }
      source <- record$Source
      if (is.null(source)) source <- ""
      if (!is.character(source) || length(source) != 1L || is.na(source)) {
        stop(lockfile, " has an invalid Source for ", name, call. = FALSE)
      }
      repository <- record$Repository
      if (is.null(repository)) repository <- ""
      if (!is.character(repository) || length(repository) != 1L ||
          is.na(repository)) {
        stop(
          lockfile, " has an invalid Repository for ", name,
          call. = FALSE
        )
      }
      previous <- expected[[name]]
      if (!is.null(previous) && !identical(previous$Version, version)) {
        stop(
          "conflicting versions for ", name, ": ", previous$Version,
          " and ", version,
          call. = FALSE
        )
      }
      if (!is.null(previous) &&
          (!identical(previous$Source, source) ||
           !identical(previous$Repository, repository))) {
        stop("conflicting records for ", name, call. = FALSE)
      }
      expected[[name]] <- list(
        Package = name,
        Version = version,
        Source = source,
        Repository = repository
      )
    }
  }
  expected <- expected[order(names(expected))]
  attr(expected, "repositories") <- repositories
  attr(expected, "bioconductor_version") <- bioconductor_version
  expected
}

repositories_for_package <- function(
    name, record, repositories, bioconductor_version) {
  if (!is.list(record)) {
    stop("invalid lock record for ", name, call. = FALSE)
  }
  if (is.null(repositories)) repositories <- character()
  if (!is.character(repositories)) {
    stop("repository map must be a character vector", call. = FALSE)
  }
  if (!("CRAN" %in% names(repositories))) {
    repositories[["CRAN"]] <- "https://cloud.r-project.org"
  }

  source <- record$Source
  if (is.null(source)) source <- ""
  source <- tolower(source)
  repository <- record$Repository
  if (is.null(repository)) repository <- ""

  if (identical(source, "bioconductor")) {
    if (is.null(bioconductor_version) ||
        !is.character(bioconductor_version) ||
        length(bioconductor_version) != 1L ||
        !nzchar(bioconductor_version)) {
      stop(
        "locked Bioconductor version is required to repair ", name,
        call. = FALSE
      )
    }
    official_root <- paste0(
      "https://bioconductor.org/packages/", bioconductor_version
    )
    locked <- if (nzchar(repository) &&
                  grepl("://", repository, fixed = TRUE)) {
      c(Locked = repository)
    } else {
      character()
    }
    candidates <- c(
      locked,
      BioCsoft = paste0(official_root, "/bioc"),
      BioCann = paste0(official_root, "/data/annotation"),
      repositories
    )
    return(candidates[!duplicated(unname(candidates))])
  }

  if (identical(source, "repository") || !nzchar(source)) {
    if (nzchar(repository) && grepl("://", repository, fixed = TRUE)) {
      candidates <- c(Locked = repository, repositories)
      return(candidates[!duplicated(unname(candidates))])
    }
    if (nzchar(repository) && repository %in% names(repositories)) {
      return(repositories[repository])
    }
    if (!nzchar(repository)) {
      return(repositories)
    }
    stop(
      "no locked repository URL for ", name, ": ", repository,
      call. = FALSE
    )
  }

  stop(
    "cannot repair ", name, " from unsupported Source: ", record$Source,
    call. = FALSE
  )
}

repair_library <- function(
    lib, expected, issues = library_issues(lib, expected)) {
  if (!is.character(lib) || length(lib) != 1L || !nzchar(lib)) {
    stop("invalid main library path", call. = FALSE)
  }
  lib <- normalizePath(lib, mustWork = TRUE)
  if (!is.character(issues) ||
      (length(issues) > 0L && is.null(names(issues)))) {
    stop("library issues must be a named character vector", call. = FALSE)
  }
  if (length(issues) == 0L) {
    return(invisible(character()))
  }

  repositories <- attr(expected, "repositories", exact = TRUE)
  bioconductor_version <- attr(
    expected, "bioconductor_version", exact = TRUE
  )
  installed <- character()
  for (name in sort(names(issues))) {
    record <- expected[[name]]
    if (is.null(record)) {
      stop("no lock record for package needing repair: ", name, call. = FALSE)
    }
    version <- record$Version
    repos <- repositories_for_package(
      name, record, repositories, bioconductor_version
    )
    cat("repairing ", name, " ", version, " into ", lib, "\n", sep = "")
    tryCatch(
      renv::install(
        packages = paste0(name, "@", version),
        library = lib,
        rebuild = TRUE,
        dependencies = FALSE,
        prompt = FALSE,
        repos = repos,
        project = getwd()
      ),
      error = function(error) {
        stop(
          "repair installation failed for ", name, "@", version, ": ",
          conditionMessage(error),
          call. = FALSE
        )
      }
    )
    installed <- c(installed, name)
  }
  invisible(installed)
}

main <- function(expected_r = EXPECTED_R_VERSION) {
  actual <- as.character(getRversion())
  if (!identical(actual, expected_r)) {
    stop("R ", expected_r, " is required; found ", actual, call. = FALSE)
  }
  lib <- Sys.getenv("RENV_LIBRARY")
  args <- list(prompt = FALSE, clean = FALSE)
  if (nzchar(lib)) args$library <- lib

  # 1. Pin and verify the build-only headers in the target library before any
  #    package from renv.lock can compile against them.
  # The core lock omits LinkingTo-only headers. BiocParallel 1.44.0 uses
  # a Boost 1.87 patch that cannot compile against newer system BH headers.
  build_expected <- read_expected("renv.build.lock", expected_r)
  do.call(renv::restore, c(args, list(lockfile = "renv.build.lock")))
  resolved <- if (nzchar(lib)) {
    normalizePath(lib, mustWork = TRUE)
  } else {
    normalizePath(renv::paths$library(project = getwd()), mustWork = TRUE)
  }
  build_issues <- library_issues(resolved, build_expected)
  if (length(build_issues) > 0L) {
    repair_library(resolved, build_expected, build_issues)
  }
  verify_library(resolved, build_expected)

  # 2. Restore the main lock only after the build headers are present.
  do.call(renv::restore, c(args, list(lockfile = "renv.lock")))

  # 3. Repair and strictly verify the build plus main pins together.
  expected <- read_expected(c("renv.build.lock", "renv.lock"), expected_r)
  issues <- library_issues(resolved, expected)
  if (length(issues) > 0L) {
    repair_library(resolved, expected, issues)
  }
  verify_library(resolved, expected)
  cat("R_LIBRARY=", resolved, "\n", sep = "")
  invisible(resolved)
}

if (sys.nframe() == 0L) main()
