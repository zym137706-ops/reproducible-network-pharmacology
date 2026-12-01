if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  suppressWarnings(Sys.setlocale("LC_CTYPE", "Chinese_China.utf8"))
}

args <- commandArgs(TRUE)
port <- if (length(args) == 0L) 1234L else suppressWarnings(as.integer(args[1]))
if (length(args) > 1L || is.na(port) || port < 1L || port > 65535L) {
  stop("Usage: Rscript preflight.R [CyREST_PORT]")
}
api <- sprintf("http://127.0.0.1:%d/v1", port)

cat("R:", R.version.string, "\n")
for (package in c("RCy3", "xml2", "digest")) {
  if (!requireNamespace(package, quietly = TRUE)) {
    cat("PREFLIGHT_BLOCKED: missing R package:", package, "\n")
    quit(save = "no", status = 5L)
  }
  cat(package, ":", as.character(packageVersion(package)), "\n")
}

suppressPackageStartupMessages(library(RCy3))
version <- tryCatch(
  cyrestGET("version", base.url = api),
  error = function(error) {
    cat(
      "PREFLIGHT_BLOCKED: Cytoscape is not running or CyREST is unreachable at",
      api,
      "(start Cytoscape with CyREST enabled)\n"
    )
    cat(conditionMessage(error), "\n")
    quit(save = "no", status = 2L)
  }
)
cat("CyREST:", api, "\n")
cat("Cytoscape:", version[["cytoscapeVersion"]], "\n")

status <- 0L
if (!identical(as.character(version[["cytoscapeVersion"]]), "3.10.5")) {
  cat("PREFLIGHT_BLOCKED: expected Cytoscape 3.10.5; record the actual version\n")
  status <- 4L
}
if (!identical(as.character(packageVersion("RCy3")), "2.32.0")) {
  cat("PREFLIGHT_BLOCKED: expected RCy3 2.32.0\n")
  status <- 4L
}
if (!identical(as.character(getRversion()), "4.5.2")) {
  cat("PREFLIGHT_BLOCKED: expected R 4.5.2\n")
  status <- 4L
}
if (status != 0L) quit(save = "no", status = status)

networks <- tryCatch(
  getNetworkList(getSUIDs = TRUE, base.url = api),
  error = function(error) {
    cat("PREFLIGHT_BLOCKED: cannot list Cytoscape networks\n")
    cat(conditionMessage(error), "\n")
    quit(save = "no", status = 2L)
  }
)
cat("Open networks:", length(networks), "\n")
if (length(networks)) {
  cat("PREFLIGHT_BLOCKED: save your work and use a blank Cytoscape session\n")
  quit(save = "no", status = 3L)
}

cat("PREFLIGHT_OK: blank Cytoscape session, expected R/RCy3/Cytoscape versions\n")
quit(save = "no", status = 0L)
