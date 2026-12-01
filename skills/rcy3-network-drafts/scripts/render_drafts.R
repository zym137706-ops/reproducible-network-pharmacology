if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  suppressWarnings(Sys.setlocale("LC_CTYPE", "Chinese_China.utf8"))
}

for (package in c("RCy3", "xml2", "digest")) {
  if (!requireNamespace(package, quietly = TRUE)) {
    cat(
      "RENDER_REFUSED: missing optional R package '", package,
      "'. Restore the separate optional renv.rcy3.lock library before rendering; ",
      "no output directory was created.\n",
      sep = "",
      file = stderr()
    )
    quit(save = "no", status = 5L)
  }
}

suppressPackageStartupMessages({
  library(RCy3)
  library(xml2)
  library(digest)
})

args <- commandArgs(TRUE)
if (length(args) != 2L) stop("Usage: Rscript render_drafts.R MANIFEST.tsv NEW_OUTPUT")
manifest_path <- normalizePath(args[1], winslash = "/", mustWork = TRUE)
out <- args[2]
sha <- function(file) digest(file, algo = "sha256", file = TRUE)
read_tsv <- function(path) {
  read.delim(path, colClasses = "character", fileEncoding = "UTF-8-BOM",
             check.names = FALSE, comment.char = "", na.strings = "", quote = '"')
}
write_tsv <- function(table, path) {
  write.table(table, path, row.names = FALSE, sep = "\t", na = "", fileEncoding = "UTF-8")
}

parse_type_map <- function(value, key) {
  if (is.na(value) || !nzchar(value)) stop(key, ": empty type_map")
  entries <- strsplit(value, ";", fixed = TRUE)[[1]]
  parsed <- lapply(entries, function(entry) {
    pair <- strsplit(entry, "=", fixed = TRUE)[[1]]
    if (length(pair) != 2L) stop(key, ": invalid type_map entry: ", entry)
    fields <- trimws(strsplit(pair[2], ",", fixed = TRUE)[[1]])
    if (length(fields) != 5L) stop(key, ": type_map needs shape,color,width,height,font")
    data.frame(
      Type = trimws(pair[1]),
      shape = fields[1],
      fill = fields[2],
      width = suppressWarnings(as.numeric(fields[3])),
      height = suppressWarnings(as.numeric(fields[4])),
      font = suppressWarnings(as.numeric(fields[5])),
      stringsAsFactors = FALSE
    )
  })
  map <- do.call(rbind, parsed)
  roles <- c("Compound", "Target", "Disease")
  if (anyDuplicated(map$Type)) stop(key, ": duplicate type_map Type")
  if (!setequal(map$Type, roles)) stop(key, ": type_map must cover Compound, Target, Disease")
  if (any(!nzchar(map$shape)) || any(!grepl("^#[0-9A-Fa-f]{6}$", map$fill))) {
    stop(key, ": invalid type_map shape or fill")
  }
  if (any(!is.finite(c(map$width, map$height, map$font))) ||
      any(c(map$width, map$height, map$font) <= 0)) {
    stop(key, ": type_map dimensions and font must be positive")
  }
  map[match(roles, map$Type), , drop = FALSE]
}

row_api <- function(row) {
  host <- trimws(row$cyrest_host)
  port <- suppressWarnings(as.integer(row$cyrest_port))
  if (!nzchar(host) || !grepl("^[A-Za-z0-9][A-Za-z0-9.-]*$", host) ||
      is.na(port) || port < 1L || port > 65535L) {
    stop(row$key, ": invalid CyREST host/port")
  }
  paste0("http://", host, ":", port, "/v1")
}

manifest <- read_tsv(manifest_path)
required <- c(
  "key", "kind", "nodes", "edges", "reference_cys", "reference_view",
  "type_map", "cyrest_host", "cyrest_port"
)
stopifnot(all(required %in% names(manifest)), nrow(manifest) > 0L,
          all(grepl("^[A-Za-z0-9][A-Za-z0-9_-]*$", manifest$key)),
          all(manifest$kind %in% c("CTD", "PPI")),
          !anyNA(manifest$type_map), all(nzchar(manifest$type_map)),
          !anyNA(manifest$cyrest_host), all(nzchar(manifest$cyrest_host)),
          !anyNA(manifest$cyrest_port),
          !anyDuplicated(tolower(paste(manifest$key, manifest$kind))))
ports <- suppressWarnings(as.integer(manifest$cyrest_port))
stopifnot(!anyNA(ports), all(ports >= 1L & ports <= 65535L),
          all(grepl("^[A-Za-z0-9][A-Za-z0-9.-]*$", manifest$cyrest_host)))
for (column in c("nodes", "edges", "reference_cys")) {
  manifest[[column]] <- vapply(manifest[[column]], function(path) {
    stopifnot(!is.na(path), nzchar(path))
    if (!grepl("^([A-Za-z]:[/\\\\]|[/\\\\])", path)) path <- file.path(dirname(manifest_path), path)
    normalizePath(path, winslash = "/", mustWork = TRUE)
  }, character(1))
}
sources <- unique(c(manifest_path, manifest$nodes, manifest$edges, manifest$reference_cys))
hashes <- vapply(sources, sha, character(1), USE.NAMES = FALSE)

session_xml <- function(path, member) {
  connection <- unz(path, member, open = "rb")
  on.exit(close(connection))
  read_xml(connection)
}

reference_style <- function(row, name) {
  members <- unzip(row$reference_cys, list = TRUE)$Name
  views <- members[grepl("/views/[^/]*[.]xgmml$", members)]
  view_option <- row$reference_view
  if (!is.na(view_option)) views <- views[basename(views) == view_option]
  if (length(views) != 1L) stop(row$key, ": select one reference_view by its ZIP member basename")
  view <- session_xml(row$reference_cys, views)
  style_name <- xml_find_chr(view, "string(/*/@*[local-name()='visualStyle'])")
  xml_file <- members[grepl("/session_vizmap[.]xml$", members)]
  stopifnot(length(xml_file) == 1L)
  source <- session_xml(row$reference_cys, xml_file)
  styles <- xml_find_all(source, "./visualStyle")
  keep <- which(xml_attr(styles, "name") == style_name)
  stopifnot(length(keep) == 1L)
  document <- read_xml(paste0('<vizmap documentVersion="3.1">', as.character(styles[[keep]]), '</vizmap>'))
  style <- xml_find_first(document, "./visualStyle")
  xml_set_attr(style, "name", name)
  label <- xml_find_first(style, ".//visualProperty[@name='NODE_LABEL']")
  stopifnot(!inherits(label, "xml_missing"))
  label_column <- if (row$kind == "PPI") "name" else "Display_label"
  label_mapping <- xml_find_first(label, "./passthroughMapping")
  stopifnot(!inherits(label_mapping, "xml_missing"))
  xml_set_attr(label_mapping, "attributeName", label_column)

  if (row$kind == "PPI") {
    degree <- xml_find_all(style, ".//visualProperty[continuousMapping[@attributeName='Degree']]")
    stopifnot(all(c("NODE_SIZE", "NODE_FILL_COLOR", "NODE_LABEL_FONT_SIZE") %in% xml_attr(degree, "name")))
    return(as.character(document))
  }

  style_map <- parse_type_map(row$type_map, row$key)
  properties <- c(
    NODE_SHAPE = "shape",
    NODE_FILL_COLOR = "fill",
    NODE_WIDTH = "width",
    NODE_HEIGHT = "height",
    NODE_LABEL_FONT_SIZE = "font"
  )
  for (property in names(properties)) {
    item <- xml_find_first(style, paste0(".//visualProperty[@name='", property, "']"))
    stopifnot(!inherits(item, "xml_missing"))
    children <- xml_children(item)
    if (length(children)) xml_remove(children)
    xml_add_child(item, "discreteMapping", attributeName = "Type", attributeType = "string")
    rule <- xml_find_first(item, "./discreteMapping")
    column <- properties[[property]]
    for (i in seq_len(nrow(style_map))) {
      xml_add_child(
        rule,
        "discreteMappingEntry",
        attributeValue = style_map$Type[i],
        value = as.character(style_map[[column]][i])
      )
    }
  }
  as.character(document)
}

ring <- function(ids, radius, phase = -pi / 2) {
  angle <- phase + 2 * pi * (seq_along(ids) - 1L) / length(ids)
  data.frame(id = ids, x = radius * cos(angle), y = radius * sin(angle))
}

ctd_layout <- function(nodes) {
  stopifnot(all(c("Type", "Display_label") %in% names(nodes)), !anyNA(nodes$Display_label),
            !anyNA(nodes$Type), setequal(nodes$Type, c("Compound", "Target", "Disease")),
            sum(nodes$Type == "Disease") == 1L)
  genes <- sort(nodes$id[nodes$Type == "Target"], method = "radix")
  compounds <- sort(nodes$id[nodes$Type == "Compound"], method = "radix")
  columns <- ceiling(sqrt(length(genes)))
  rows <- ceiling(length(genes) / columns)
  cells <- seq_along(genes) - 1L
  grid <- data.frame(id = genes, x = (cells %% columns - (columns - 1) / 2) * 160,
                     y = (cells %/% columns - (rows - 1) / 2) * 80)
  radius <- max(sqrt(max(abs(grid$x))^2 + max(abs(grid$y))^2) + 190, length(compounds) * 156 / (2 * pi))
  disease <- data.frame(id = nodes$id[nodes$Type == "Disease"], x = radius + 950, y = 0)
  rbind(grid, ring(compounds, radius), disease)
}

ppi_layout <- function(nodes) {
  ids <- nodes$id[order(-nodes$Degree, nodes$id, method = "radix")]
  total <- length(ids)
  if (total < 9L) return(ring(ids, 300))
  inner <- max(3L, round(total * .11))
  middle <- max(inner + 1L, round(total * .35))
  radius <- max(1030, (total - middle) * 82 / (2 * pi))
  rbind(ring(ids[seq_len(inner)], radius * .34, -pi * .57),
        ring(ids[seq.int(inner + 1L, middle)], radius * .67, -pi * .52),
        ring(ids[seq.int(middle + 1L, total)], radius))
}

prepare <- function(row) {
  nodes <- read_tsv(row$nodes)
  edges <- read_tsv(row$edges)
  columns <- c("source", "target", "interaction")
  stopifnot("id" %in% names(nodes), all(columns %in% names(edges)), nrow(edges) > 0L,
            !anyNA(nodes$id), !anyDuplicated(nodes$id), !anyNA(edges[columns]),
            all(c(edges$source, edges$target) %in% nodes$id), !anyDuplicated(edges[columns]))
  if (row$kind == "PPI") {
    endpoints <- data.frame(a = pmin(edges$source, edges$target), b = pmax(edges$source, edges$target))
    stopifnot(all(endpoints$a != endpoints$b), !anyDuplicated(endpoints))
    degree <- as.integer(table(c(edges$source, edges$target))[nodes$id])
    stopifnot(!anyNA(degree))
    if ("Degree" %in% names(nodes)) stopifnot(all(as.numeric(nodes$Degree) == degree))
    nodes$Degree <- degree
    if ("combined_score" %in% names(edges)) {
      score <- as.numeric(edges$combined_score)
      stopifnot(all(is.finite(score) & score >= 0 & score <= 1))
      edges$combined_score <- score
    }
  }
  positions <- if (row$kind == "PPI") ppi_layout(nodes) else ctd_layout(nodes)
  stem <- paste(row$key, row$kind, "draft", sep = "_")
  style_name <- paste(stem, basename(out), sep = "_")
  list(nodes = nodes, edges = edges, positions = positions, stem = stem,
       style_name = style_name, style = reference_style(row, style_name),
       api = row_api(row))
}

require_cytoscape <- function(api) {
  tryCatch(
    cyrestGET("version", base.url = api),
    error = function(error) {
      cat(
        "RENDER_REFUSED: Cytoscape/CyREST is not reachable at ", api,
        ". Start Cytoscape with CyREST enabled and run preflight.R first; ",
        "no output directory was created.\n",
        "Details: ", conditionMessage(error), "\n",
        sep = "",
        file = stderr()
      )
      quit(save = "no", status = 2L)
    }
  )
}

blank_session <- function(api) {
  networks <- tryCatch(
    getNetworkList(getSUIDs = TRUE, base.url = api),
    error = function(error) {
      cat(
        "RENDER_REFUSED: cannot query Cytoscape/CyREST networks at ", api,
        ". Ensure Cytoscape is running with CyREST enabled.\n",
        "Details: ", conditionMessage(error), "\n",
        sep = "",
        file = stderr()
      )
      quit(save = "no", status = 2L)
    }
  )
  if (length(networks)) {
    stop("Save your work and open a blank Cytoscape session before running this script.")
  }
}

set_position <- function(ids, values, property, network, api) {
  setNodePropertyBypass(ids, values, property, bypass = FALSE, network = network, base.url = api)
}

check_positions <- function(positions, network, api) {
  actual <- getNodePosition(positions$id, network = network, base.url = api)
  actual <- actual[match(positions$id, rownames(actual)), , drop = FALSE]
  stopifnot(all(abs(actual$x_location - positions$x) < .01),
            all(abs(actual$y_location - positions$y) < .01))
}

draw <- function(item) {
  api <- item$api
  blank_session(api)
  stem <- file.path(out, item$stem)
  style_file <- paste0(stem, "_style.xml")
  write_xml(read_xml(item$style), style_file)
  write_tsv(item$nodes, paste0(stem, "_nodes.tsv"))
  write_tsv(item$edges, paste0(stem, "_edges.tsv"))
  write_tsv(item$positions, paste0(stem, "_layout.tsv"))
  network <- createNetworkFromDataFrames(item$nodes, item$edges, title = item$stem,
                                         collection = item$stem, base.url = api)
  on.exit({
    deleteNetwork(network, base.url = api)
    if (item$style_name %in% getVisualStyleNames(base.url = api)) {
      deleteVisualStyle(item$style_name, base.url = api)
    }
  })
  importVisualStyles(style_file, base.url = api)
  setVisualStyle(item$style_name, network = network, base.url = api)
  set_position(item$positions$id, item$positions$x, "NODE_X_LOCATION", network, api)
  set_position(item$positions$id, item$positions$y, "NODE_Y_LOCATION", network, api)
  check_positions(item$positions, network, api)
  fitContent(network = network, base.url = api)
  saveSession(paste0(stem, ".cys"), base.url = api, overwriteFile = FALSE)
  exportImage(stem, type = "PNG", network = network, base.url = api, overwriteFile = FALSE)
  exportSVG(stem, network = network, base.url = api, overwriteFile = FALSE)
  stopifnot(all(file.info(paste0(stem, c(".cys", ".png", ".svg")))$size > 100))
}

verify <- function(item) {
  api <- item$api
  blank_session(api)
  filename <- paste0(item$stem, ".cys")
  path <- file.path(out, filename)
  hash <- sha(path)
  openSession(path, base.url = api)
  network <- getNetworkList(getSUIDs = TRUE, base.url = api)
  stopifnot(length(network) == 1L, getNetworkName(network, base.url = api) == item$stem)
  on.exit(closeSession(save.before.closing = FALSE, base.url = api))
  stopifnot(getCurrentStyle(network, base.url = api) == item$style_name,
            getNodeCount(network, base.url = api) == nrow(item$nodes),
            getEdgeCount(network, base.url = api) == nrow(item$edges))
  check_positions(item$positions, network, api)
  first <- item$positions[1L, ]
  new_x <- first$x + 30
  set_position(first$id, new_x, "NODE_X_LOCATION", network, api)
  stopifnot(abs(getNodePosition(first$id, network = network, base.url = api)$x_location - new_x) < .01,
            identical(sha(path), hash))
  message("Reopened and moved a node: ", filename)
  data.frame(Session = filename, Nodes = nrow(item$nodes), Edges = nrow(item$edges),
             Style = item$style_name, Reopened = TRUE, Node_position_editable = TRUE, SHA256 = hash)
}

if (file.exists(out)) stop("Choose a new output directory.")
out <- file.path(normalizePath(dirname(out), winslash = "/", mustWork = TRUE), basename(out))
items <- lapply(seq_len(nrow(manifest)), function(i) prepare(manifest[i, ]))
apis <- unique(vapply(items, function(item) item$api, character(1)))
versions <- lapply(apis, function(api) {
  ver <- require_cytoscape(api)
  blank_session(api)
  ver
})
version <- versions[[1]]
stopifnot(dir.create(out))
invisible(lapply(items, draw))
audit <- do.call(rbind, lapply(items, verify))
stopifnot(identical(hashes, vapply(sources, sha, character(1), USE.NAMES = FALSE)),
          identical(audit$SHA256, vapply(file.path(out, audit$Session), sha, character(1), USE.NAMES = FALSE)))
write_tsv(audit, file.path(out, "session_audit.tsv"))
write_tsv(data.frame(Input = sources, SHA256 = hashes), file.path(out, "input_sha256.tsv"))
write_tsv(manifest, file.path(out, "resolved_manifest.tsv"))
writeLines(c(paste("Cytoscape:", paste(unlist(version), collapse = " ")), capture.output(sessionInfo())),
           file.path(out, "R_sessionInfo.txt"))
message("Verified ", nrow(audit), " session(s): ", out)
