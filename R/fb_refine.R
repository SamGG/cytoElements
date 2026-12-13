# Exchange with cluster_refine, the program that browses and refines a
# clustering (a separate Python program; its formats are in its FORMAT.md):
# fb_refine_export() writes its input folder, fb_refine_result() reads what it
# returns, and fb_add_clustering() adds the refined clustering to the flowBunch.

.refine_format <- 1L
.refine_max_code <- 32767L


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
#'   those described in the slot analysis; the labels of a clustering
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
  analysis <- fb_analysis(fb)
  if (!any(analysis$type == "cluster"))
    stop("The flowBunch has no clustering.", call. = FALSE)
  clusters <- analysis[analysis$type == "cluster", , drop = FALSE]
  reductions <- analysis[analysis$type == "dr", , drop = FALSE]

  panel <- fb@panel
  if (is.null(markers)) markers <- fb_default_markers(fb)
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
  x <- fb_marker_values(fb, markers)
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
#'   (named character, names = codes), history (character), settings, colours
#'   (named character "#rrggbb", names = codes, code 0 included; NULL when the
#'   browser did not give them) and tree (the minimum spanning tree of the
#'   clusters: a list of markers, scaling, nodes (data frame code, n_cells, x,
#'   y) and edges (data frame from, to, length); NULL when not given).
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
  colours <- unlist(doc$colours)
  list(
    status = "applied", codes = codes, source = as.character(doc$source),
    labels = labels, history = as.character(unlist(doc$history)),
    settings = doc$settings,
    colours = if (length(colours)) colours else NULL,
    tree = .tree_from_json(doc$tree)
  )
}


# the tree of a result or of saved params as list(markers, scaling, nodes,
# edges); nodes and edges as data frames (from rows of objects or from columns)
.tree_from_json <- function(
    tree
) {
  if (is.null(tree) || !length(tree$nodes)) return(NULL)
  # read with simplifyVector = TRUE: rows of objects give a data frame,
  # columns a named list of vectors (null read as NA), no row an empty list
  as_df <- function(x, cols, types) {
    n <- if (is.data.frame(x)) nrow(x) else if (length(x)) length(x[[1]]) else 0L
    out <- lapply(seq_along(cols), function(i) {
      v <- if (length(x)) x[[cols[i]]] else NULL
      types[[i]](if (is.null(v)) rep(NA, n) else v)
    })
    names(out) <- cols
    as.data.frame(out, stringsAsFactors = FALSE)
  }
  nodes <- as_df(tree$nodes, c("code", "n_cells", "x", "y"),
                 list(as.integer, as.numeric, as.numeric, as.numeric))
  edges <- as_df(tree$edges, c("from", "to", "length"),
                 list(as.integer, as.integer, as.numeric))
  list(markers = as.character(unlist(tree$markers)),
       scaling = if (length(tree$scaling)) as.character(tree$scaling) else
         NA_character_,
       nodes = nodes, edges = edges)
}


#' @title fb_add_clustering
#'
#' @description Add a clustering to the cells of a flowBunch, as
#'   \code{\link{fb_import_analysis}} does: a channel of the cells, a row of
#'   the slot analysis (\code{\link{fb_analysis}}), a row of the slot
#'   analysis_info (\code{\link{fb_analysis_info}}) and the labels in the
#'   dictionary.
#'
#' @param fb a flowBunch with its cells.
#' @param codes integer, the cluster of each cell (0 = no cluster).
#' @param name string, the name of the clustering (unique among the analyses).
#' @param labels named character, labels of the codes (names = codes); a
#'   cluster without label is named by its number, the code 0 "unassigned".
#' @param channel string, the channel to create; by default made from the name.
#' @param step_id,source,method strings, where the clustering comes from (see
#'   \code{\link{fb_analysis_info}}); NULL for NA.
#' @param params list (saved as JSON) or string, the parameters of the method.
#' @param markers character, the channels the clustering was computed on.
#' @param colours named character, a colour of each cluster ("#rrggbb", names =
#'   codes, code 0 for the unassigned cells), e.g. those of
#'   \code{\link{fb_refine_result}}; kept in the params, read back with
#'   \code{\link{fb_cluster_colours}}.
#' @param tree list, the minimum spanning tree of the clusters as
#'   \code{\link{fb_refine_result}} returns it; kept in the params, read back
#'   with \code{\link{fb_cluster_tree}}.
#'
#' @return the flowBunch (not saved: use fb_write with write_exprs = TRUE).
#' @importFrom checkmate assertClass assertIntegerish assertString
#'   assertCharacter assertList
#' @export

fb_add_clustering <- function(
    fb,
    codes,
    name,
    labels = character(0),
    channel = NULL,
    step_id = NULL,
    source = NULL,
    method = NULL,
    params = NULL,
    markers = NULL,
    colours = NULL,
    tree = NULL
) {
  assertClass(fb, "flowBunch")
  assertString(name, min.chars = 1)
  .check_new_analysis(fb, name)
  assertIntegerish(codes, lower = 0, any.missing = FALSE,
                   len = nrow(fb@exprs))
  assertCharacter(colours, pattern = "^#[0-9A-Fa-f]{6}$", any.missing = FALSE,
                  names = "unique", null.ok = TRUE)
  assertList(tree, null.ok = TRUE)
  params <- .cluster_params(params, colours, tree)
  if (is.null(channel))
    channel <- make.unique(c(colnames(fb@exprs), name), sep = "_")[
      ncol(fb@exprs) + 1]
  assertString(channel, min.chars = 1)
  .check_new_channels(fb, channel)

  codes <- as.integer(codes)
  fb@exprs[[channel]] <- codes
  fb <- .add_analysis(
    fb, .analysis_rows(channel, name, "cluster", NA_integer_),
    .analysis_info_row(name, "cluster", step_id, source, method, params,
                       markers)
  )
  levels <- sort(unique(codes))
  label <- unname(as.character(labels[as.character(levels)]))
  missing_label <- is.na(label) | !nzchar(label)
  label[missing_label] <- as.character(levels[missing_label])
  label[levels == 0L] <- "unassigned"
  fb@label <- rbind(.label_table(fb), data.frame(
    pheno_col = NA_character_, fcs_colname = channel, level = levels,
    label = label, stringsAsFactors = FALSE
  ))
  fb@histo <- c(fb@histo, list("add_clustering", name, channel,
                               sum(levels > 0L)))
  fb
}


# The params of a clustering with its colours and its tree. They are stored by
# columns, with the positions rounded, so that the text stays short (the sheet
# analysis_info of the xlsx holds at most 32767 characters in a cell).
.cluster_params <- function(
    params,
    colours,
    tree
) {
  if (is.null(colours) && is.null(tree)) return(params)
  if (is.character(params) && length(params) == 1 && !is.na(params))
    params <- jsonlite::fromJSON(params, simplifyVector = FALSE)
  if (is.null(params) || (length(params) == 1 && is.na(params[[1]])))
    params <- list()
  if (!is.null(colours)) params$colours <- as.list(colours)
  if (!is.null(tree)) {
    n <- tree$nodes
    e <- tree$edges
    if (is.null(e)) e <- data.frame(from = integer(0), to = integer(0),
                                    length = numeric(0))
    params$tree <- list(
      markers = I(as.character(tree$markers)),
      scaling = if (is.null(tree$scaling)) NA_character_ else
        as.character(tree$scaling),
      nodes = list(code = I(as.integer(n$code)),
                   n_cells = I(as.numeric(n$n_cells)),
                   x = I(round(as.numeric(n$x), 4)),
                   y = I(round(as.numeric(n$y), 4))),
      edges = list(from = I(as.integer(e$from)), to = I(as.integer(e$to)),
                   length = I(signif(as.numeric(e$length), 6)))
    )
  }
  # as text here, so that a position not known (no marker in use) is null
  as.character(jsonlite::toJSON(params, auto_unbox = TRUE, digits = NA,
                                null = "null", na = "null"))
}

# the params of a clustering as a list, NULL when it has none
.cluster_params_list <- function(
    fb,
    name
) {
  info <- fb_analysis_info(fb, name)
  if (!nrow(info)) stop("No analysis named '", name, "'.", call. = FALSE)
  p <- info$params[1]
  if (is.na(p) || !nzchar(p)) return(NULL)
  tryCatch(jsonlite::fromJSON(p, simplifyVector = TRUE),
           error = function(e) NULL)
}


#' @title fb_cluster_colours
#'
#' @description The colours given to the clusters of a clustering, e.g. by
#'   cluster_refine (see \code{\link{fb_add_clustering}}).
#'
#' @param fb flowBunch
#' @param name string, the name of the clustering.
#' @param fallback logical: when the clustering has no colours, give the
#'   palette "Dark 3" of \code{grDevices::hcl.colors} by code (code 0 in grey)
#'   for the codes of the cells, instead of NULL.
#'
#' @return a named character ("#rrggbb", names = codes, "0" for the unassigned
#'   cells), or NULL when the clustering has no colours (and no fallback).
#' @importFrom checkmate assertClass assertString assertFlag
#' @export

fb_cluster_colours <- function(
    fb,
    name,
    fallback = FALSE
) {
  assertClass(fb, "flowBunch")
  assertString(name)
  assertFlag(fallback)
  colours <- unlist(.cluster_params_list(fb, name)$colours)
  if (length(colours)) return(colours)
  if (!fallback) return(NULL)
  codes <- sort(unique(.clustering_codes(fb, name)$codes))
  pal <- grDevices::hcl.colors(max(c(codes, 1L)), "Dark 3")
  out <- ifelse(codes == 0L, "#969696", pal[pmax(codes, 1L)])
  out <- vapply(out, function(x) substr(x, 1, 7), "")
  stats::setNames(out, as.character(codes))
}


#' @title fb_cluster_tree
#'
#' @description The minimum spanning tree of the clusters of a clustering, as
#'   cluster_refine drew it (see \code{\link{fb_add_clustering}}): it joins the
#'   cluster medians on the markers in use, each divided by its spread, with
#'   the shortest total length.
#'
#' @param fb flowBunch
#' @param name string, the name of the clustering.
#'
#' @return NULL when the clustering has no tree, else a list: markers (the
#'   markers of the medians), scaling (text), nodes (data frame: code, n_cells,
#'   x, y, colour; x and y in arbitrary units, NA when no marker was in use,
#'   colour NA when unknown) and edges (data frame: from, to, the codes they
#'   join, and length, in the scaled space).
#' @importFrom checkmate assertClass assertString
#' @export

fb_cluster_tree <- function(
    fb,
    name
) {
  assertClass(fb, "flowBunch")
  assertString(name)
  p <- .cluster_params_list(fb, name)
  tree <- .tree_from_json(p$tree)
  if (is.null(tree)) return(NULL)
  colours <- unlist(p$colours)
  tree$nodes$colour <- if (length(colours))
    unname(colours[as.character(tree$nodes$code)]) else NA_character_
  tree
}
