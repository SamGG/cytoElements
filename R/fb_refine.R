# Exchange with cluster_refine, the program that browses and refines a
# clustering (a separate Python program; its formats are in its FORMAT.md):
# fb_refine_export() writes its input folder, fb_refine_result() reads what it
# returns, and fb_add_clustering() adds the refined clustering to the flowBunch.

.refine_format <- 1L
.refine_max_code <- 32767L


# the transformed values of some channels of the cells, as a matrix
.refine_values <- function(
    fb,
    channels
) {
  x <- as.data.frame(fb@exprs[, channels, drop = FALSE])
  if (!isTRUE(fb@options$transformed)) {
    transforms <- fb@options$transforms
    if (is.null(transforms) && "transf_method" %in% colnames(fb@panel))
      transforms <- fb_tr_update_from_panel(fb)@options$transforms
    if (is.null(transforms))
      stop("The cells are not transformed and the flowBunch has no ",
           "transformation: set one first.", call. = FALSE)
    x <- .fb_apply_funs(x, transforms)
  }
  x <- as.matrix(x)
  storage.mode(x) <- "double"
  x
}


# the limits of the plots of a channel: the display limits of the panel when
# they are set, else the 0.1 % and 99.9 % quantiles widened by 5 %
.refine_limits <- function(
    x,
    panel_row
) {
  lims <- c(NA_real_, NA_real_)
  if (all(c("x_min", "x_max") %in% names(panel_row)))
    lims <- suppressWarnings(as.numeric(c(panel_row$x_min, panel_row$x_max)))
  if (all(is.finite(lims)) && lims[2] > lims[1]) return(lims)
  q <- stats::quantile(x, c(0.001, 0.999), names = FALSE)
  pad <- if (q[2] > q[1]) 0.05 * (q[2] - q[1]) else 0.5
  c(q[1] - pad, q[2] + pad)
}


# labels of the codes of a clustering channel: the first annotation of the
# dictionary, as a named list (names = codes)
.refine_labels <- function(
    fb,
    channel
) {
  lab <- .label_table(fb)
  lab <- lab[lab$fcs_colname == channel, , drop = FALSE]
  if (!nrow(lab)) return(structure(list(), names = character(0)))
  first <- lab$pheno_col %in% lab$pheno_col[1]
  lab <- lab[first, , drop = FALSE]
  stats::setNames(as.list(lab$label), as.character(lab$level))
}


#' @title fb_refine_export
#'
#' @description Write the input folder of cluster_refine: the transformed
#'   values of the markers, the clusterings and the dimension reductions of a
#'   flowBunch that holds its cells (such as the result of
#'   \code{\link{fb_import_analysis}}).
#'
#' @details The markers are the channels of the panel told by
#'   \code{\link{which_is_marker}} that the cells hold, named by their antigen.
#'   Their limits are the display limits of the panel (\code{x_min},
#'   \code{x_max}) when set. The clusterings and the dimension reductions are
#'   those described in \code{fb@procs$analysis}; the labels of a clustering
#'   are those of its first annotation. Cells without cluster have the code 0.
#'
#' @param fb a flowBunch with its cells (slot exprs).
#' @param dir string, the folder to write (created if needed).
#' @param markers character, channels (fcs_colname) to export instead of the
#'   markers of the panel, or NULL.
#' @param title string, shown in the window of cluster_refine.
#'
#' @return invisibly, the list written in meta.json.
#' @importFrom checkmate assertClass assertString assertCharacter
#' @export

fb_refine_export <- function(
    fb,
    dir,
    markers = NULL,
    title = ""
) {
  assertClass(fb, "flowBunch")
  assertString(dir)
  assertCharacter(markers, null.ok = TRUE, any.missing = FALSE)
  assertString(title)
  cells <- fb@exprs
  if (is.null(cells) || !nrow(cells))
    stop("The flowBunch holds no cells: open one saved with its cells, such ",
         "as the result of an import of analysis results.", call. = FALSE)
  analysis <- fb@procs$analysis
  if (is.null(analysis) || !any(analysis$type == "cluster"))
    stop("The flowBunch has no clustering.", call. = FALSE)
  clusters <- analysis[analysis$type == "cluster", , drop = FALSE]
  reductions <- analysis[analysis$type == "dr", , drop = FALSE]

  panel <- fb@panel
  if (is.null(markers)) {
    antigen <- as.character(panel$antigen)
    antigen[is.na(antigen) | !nzchar(antigen)] <-
      panel$fcs_colname[is.na(antigen) | !nzchar(antigen)]
    rows <- which_is_marker(antigen)
    markers <- panel$fcs_colname[rows]
  }
  markers <- setdiff(intersect(markers, colnames(cells)), analysis$fcs_colname)
  if (!length(markers))
    stop("No marker of the panel among the channels of the cells.",
         call. = FALSE)
  prow <- match(markers, panel$fcs_colname)
  names_shown <- ifelse(
    is.na(prow) | is.na(panel$antigen[prow]) | !nzchar(panel$antigen[prow]),
    markers, as.character(panel$antigen[prow])
  )
  names_shown <- make.unique(names_shown, sep = "_")

  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  n <- nrow(cells)
  x <- .refine_values(fb, markers)
  bad <- colnames(x)[colSums(!is.finite(x)) > 0]
  if (length(bad))
    stop("Missing or infinite values in: ", fb_first(bad, n = 10),
         call. = FALSE)
  meta_markers <- vector("list", length(markers))
  con <- file(file.path(dir, "intensities.f32"), "wb")
  tryCatch({
    for (j in seq_along(markers)) {
      lims <- .refine_limits(x[, j], if (is.na(prow[j])) list() else
        panel[prow[j], , drop = FALSE])
      meta_markers[[j]] <- list(
        name = names_shown[j], channel = markers[j],
        min = lims[1], max = lims[2]
      )
      writeBin(x[, j], con, size = 4, endian = "little")
    }
  }, finally = close(con))
  rm(x)

  meta_clusterings <- lapply(seq_len(nrow(clusters)), function(k) {
    ch <- clusters$fcs_colname[k]
    codes <- cells[[ch]]
    codes[!is.finite(codes)] <- 0
    codes <- as.integer(round(codes))
    if (any(codes < 0L | codes > .refine_max_code))
      stop("Clustering '", clusters$name[k], "': codes must be between 0 and ",
           .refine_max_code, ".", call. = FALSE)
    file <- sprintf("clustering_%d.i16", k)
    writeBin(codes, file.path(dir, file), size = 2, endian = "little")
    list(name = clusters$name[k], channel = ch, file = file,
         labels = .refine_labels(fb, ch))
  })

  dr_names <- unique(reductions$name)
  meta_embeddings <- lapply(seq_along(dr_names), function(k) {
    one <- reductions[reductions$name == dr_names[k], , drop = FALSE]
    one <- one[order(one$axis), , drop = FALSE]
    if (nrow(one) != 2)
      stop("Dimension reduction '", dr_names[k], "' needs two channels.",
           call. = FALSE)
    xy <- c(as.numeric(cells[[one$fcs_colname[1]]]),
            as.numeric(cells[[one$fcs_colname[2]]]))
    xy[!is.finite(xy)] <- NA_real_
    file <- sprintf("embedding_%d.f32", k)
    writeBin(xy, file.path(dir, file), size = 4, endian = "little")
    list(name = dr_names[k], file = file, axes = one$fcs_colname)
  })

  meta <- list(
    format = .refine_format, title = title, n_cells = n,
    markers = meta_markers, intensities = "intensities.f32",
    clusterings = meta_clusterings, embeddings = meta_embeddings
  )
  # written last: a complete meta.json describes complete files
  tmp <- file.path(dir, "meta.json.tmp")
  jsonlite::write_json(meta, tmp, auto_unbox = TRUE, digits = NA,
                       pretty = TRUE)
  file.rename(tmp, file.path(dir, "meta.json"))
  invisible(meta)
}


#' @title fb_refine_result
#'
#' @description Read the result written by cluster_refine.
#'
#' @param file string, the result file (JSON).
#'
#' @return a list: status ("applied" or "cancelled") and, when applied, codes
#'   (integer, one per cell), source (the clustering it started from), labels
#'   (named character, names = codes), history (character) and settings.
#' @importFrom checkmate assertFileExists
#' @export

fb_refine_result <- function(
    file
) {
  assertFileExists(file)
  doc <- jsonlite::read_json(file, simplifyVector = TRUE)
  if (!identical(as.integer(doc$format), .refine_format))
    stop("Unsupported result format: ", format(doc$format), call. = FALSE)
  if (!identical(doc$status, "applied"))
    return(list(status = as.character(doc$status)))
  codes_file <- file.path(dirname(file), doc$codes_file)
  if (basename(doc$codes_file) != doc$codes_file)
    stop("Invalid codes file name: ", doc$codes_file, call. = FALSE)
  n <- as.integer(doc$n_cells)
  if (!file.exists(codes_file) || file.size(codes_file) != 2 * n)
    stop("The codes file is missing or incomplete: ", codes_file,
         call. = FALSE)
  codes <- readBin(codes_file, "integer", n = n, size = 2, signed = TRUE,
                   endian = "little")
  labels <- unlist(doc$labels)
  if (is.null(labels)) labels <- stats::setNames(character(0), character(0))
  list(
    status = "applied", codes = codes, source = as.character(doc$source),
    labels = labels, history = as.character(unlist(doc$history)),
    settings = doc$settings
  )
}


#' @title fb_add_clustering
#'
#' @description Add a clustering to the cells of a flowBunch, as
#'   \code{\link{fb_import_analysis}} does: a channel of the cells, a row of
#'   \code{fb@procs$analysis} and the labels in the dictionary.
#'
#' @param fb a flowBunch with its cells.
#' @param codes integer, the cluster of each cell (0 = no cluster).
#' @param name string, the name of the clustering (unique among the analyses).
#' @param labels named character, labels of the codes (names = codes); a
#'   cluster without label is named by its number, the code 0 "unassigned".
#' @param channel string, the channel to create; by default made from the name.
#'
#' @return the flowBunch (not saved: use fb_write with write_exprs = TRUE).
#' @importFrom checkmate assertClass assertIntegerish assertString
#' @export

fb_add_clustering <- function(
    fb,
    codes,
    name,
    labels = character(0),
    channel = NULL
) {
  assertClass(fb, "flowBunch")
  assertString(name, min.chars = 1)
  if (is.null(fb@exprs) || !nrow(fb@exprs))
    stop("The flowBunch holds no cells.", call. = FALSE)
  assertIntegerish(codes, lower = 0, any.missing = FALSE,
                   len = nrow(fb@exprs))
  analysis <- fb@procs$analysis
  if (is.null(analysis))
    analysis <- data.frame(fcs_colname = character(0), name = character(0),
                           type = character(0), axis = integer(0),
                           stringsAsFactors = FALSE)
  if (name %in% analysis$name)
    stop("An analysis is already named '", name, "'.", call. = FALSE)
  if (is.null(channel))
    channel <- make.unique(c(colnames(fb@exprs), name), sep = "_")[
      ncol(fb@exprs) + 1]
  assertString(channel, min.chars = 1)
  if (channel %in% colnames(fb@exprs))
    stop("The cells already have a channel '", channel, "'.", call. = FALSE)

  codes <- as.integer(codes)
  fb@exprs[[channel]] <- codes
  analysis <- rbind(analysis, data.frame(
    fcs_colname = channel, name = name, type = "cluster", axis = NA_integer_,
    stringsAsFactors = FALSE
  ))
  levels <- sort(unique(codes))
  label <- unname(as.character(labels[as.character(levels)]))
  missing_label <- is.na(label) | !nzchar(label)
  label[missing_label] <- as.character(levels[missing_label])
  label[levels == 0L] <- "unassigned"
  fb@label <- rbind(.label_table(fb), data.frame(
    pheno_col = NA_character_, fcs_colname = channel, level = levels,
    label = label, stringsAsFactors = FALSE
  ))
  procs <- if (is.null(fb@procs)) list() else fb@procs
  procs$analysis <- analysis
  fb@procs <- procs
  fb@histo <- c(fb@histo, list("add_clustering", name, channel,
                               sum(levels > 0L)))
  fb
}
