# Figures of a clustering of the cells held by a flowBunch, shared by the
# reports of the plugins: the markers and their transformed values, the colour
# scales and limits, the medians of each cluster, the sizes of the clusters, a
# heatmap of the medians and the clusters on a dimension reduction.

# ---- markers ------------------------------------------------------------------

#' @title fb_default_markers
#'
#' @description The markers of the panel: the channels (fcs_colname) whose
#'   antigen (the channel name when the antigen is empty) is told a marker by
#'   \code{\link{which_is_marker}}.
#'
#' @param fb flowBunch
#'
#' @return character, channels (fcs_colname), in the order of the panel.
#' @importFrom checkmate assertClass
#' @export

fb_default_markers <- function(
    fb
) {
  assertClass(fb, "flowBunch")
  panel <- fb@panel
  antigen <- as.character(panel$antigen)
  empty <- is.na(antigen) | !nzchar(antigen)
  antigen[empty] <- panel$fcs_colname[empty]
  panel$fcs_colname[which_is_marker(antigen)]
}


#' @title fb_marker_values
#'
#' @description The values of some channels of the cells held by a flowBunch,
#'   on the transformed scale: the transformations of the flowBunch (rebuilt
#'   from the panel when needed) are applied, unless the cells are transformed
#'   already.
#'
#' @param fb flowBunch with its cells.
#' @param markers character, channels (fcs_colname) of the cells; NULL for
#'   \code{\link{fb_default_markers}} held by the cells.
#' @param rows integer, the cells to keep (all when NULL).
#'
#' @return a numeric matrix, one column per channel (named by fcs_colname).
#' @importFrom checkmate assertClass assertCharacter assertIntegerish
#' @export

fb_marker_values <- function(
    fb,
    markers = NULL,
    rows = NULL
) {
  assertClass(fb, "flowBunch")
  assertCharacter(markers, any.missing = FALSE, null.ok = TRUE)
  assertIntegerish(rows, lower = 1, any.missing = FALSE, null.ok = TRUE)
  if (is.null(fb@exprs) || !nrow(fb@exprs))
    stop("The flowBunch holds no cells.", call. = FALSE)
  if (is.null(markers))
    markers <- intersect(fb_default_markers(fb), colnames(fb@exprs))
  absent <- setdiff(markers, colnames(fb@exprs))
  if (length(absent))
    stop("Channel(s) not in the cells: ", fb_first(absent, n = 8),
         call. = FALSE)
  x <- as.data.frame(fb@exprs)[, markers, drop = FALSE]
  if (!is.null(rows)) x <- x[rows, , drop = FALSE]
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
  rownames(x) <- NULL
  x
}


#' @title fb_marker_labels
#'
#' @description The names to show for some channels: the antigen of the
#'   panel, else the channel name; repeated names are numbered.
#'
#' @param fb flowBunch
#' @param markers character, channels (fcs_colname).
#'
#' @return character, one name per channel.
#' @importFrom checkmate assertClass assertCharacter
#' @export

fb_marker_labels <- function(
    fb,
    markers
) {
  assertClass(fb, "flowBunch")
  assertCharacter(markers, any.missing = FALSE)
  panel <- fb@panel
  row <- match(markers, panel$fcs_colname)
  antigen <- if ("antigen" %in% colnames(panel))
    as.character(panel$antigen[row]) else rep(NA_character_, length(markers))
  empty <- is.na(antigen) | !nzchar(antigen)
  antigen[empty] <- markers[empty]
  make.unique(antigen, sep = "_")
}


# the markers of a clustering: those it was computed on (slot analysis_info)
# that the cells hold, else the markers of the panel held by the cells
.clustering_markers <- function(
    fb,
    name
) {
  m <- fb_analysis_info(fb, name)$markers
  used <- if (length(m) && !is.na(m[1]) && nzchar(m[1]))
    strsplit(m[1], ";", fixed = TRUE)[[1]] else character(0)
  used <- intersect(used, colnames(fb@exprs))
  if (length(used)) return(used)
  setdiff(intersect(fb_default_markers(fb), colnames(fb@exprs)),
          fb_analysis(fb)$fcs_colname)
}


# ---- colour scales and limits -----------------------------------------------------

# palettes whose dark end is the low end: reversed, so that low is light
.palettes_reversed <- c("RdBu", "RdYlBu", "Spectral", "YlOrRd", "Blues 3",
                        "Heat", "Grays")

#' @title fb_palette
#'
#' @description A colour scale from low to high values: a palette of
#'   \code{grDevices::hcl.colors} (the names of the workspace options of
#'   cytoflowgui: Viridis, Cividis, Inferno, Plasma, Rocket, Mako, Blue-Red 3,
#'   RdBu, RdYlBu, Spectral, YlOrRd, Blues 3, Heat, Grays...). The palettes
#'   that are dark at their start are reversed, so that low values are light.
#'
#' @param name string, the name of the palette; an unknown name gives Viridis
#'   with a warning.
#' @param n integer, the number of colours.
#'
#' @return character, n colours.
#' @importFrom checkmate assertString assertCount
#' @export

fb_palette <- function(
    name = "Viridis",
    n = 100L
) {
  assertString(name)
  assertCount(n, positive = TRUE)
  if (!name %in% grDevices::hcl.pals()) {
    warning("The color scale '", name, "' is not known by this R: Viridis is ",
            "used.", call. = FALSE)
    name <- "Viridis"
  }
  grDevices::hcl.colors(n, name, rev = name %in% .palettes_reversed)
}


#' @title fb_color_limits
#'
#' @description What gets the first and the last colour of a scale, for each
#'   marker.
#'
#' @details \code{scaling}:
#'   \itemize{
#'     \item "c_values": the columns c_min and c_max of the panel (transformed
#'       units); a marker without them, or with c_max <= c_min, gets its 1 %
#'       and 99 % quantiles.
#'     \item "1-99\%": the 1 % and 99 % quantiles of the values of the cells.
#'     \item "min-max": the lowest and the highest median of the clusters, so
#'       that each marker spans the whole scale (needs \code{medians}).
#'   }
#'
#' @param fb flowBunch (its panel).
#' @param values numeric matrix, the transformed values of the cells, one
#'   column per channel (named by fcs_colname).
#' @param scaling "c_values", "1-99\%" or "min-max".
#' @param medians numeric matrix, the medians of the clusters (rows) for the
#'   same channels (columns); needed by "min-max".
#'
#' @return a 2 x markers matrix (low, high), columns named by channel, with the
#'   attribute "description", a sentence for a report.
#' @importFrom checkmate assertClass assertMatrix
#' @export

fb_color_limits <- function(
    fb,
    values,
    scaling = c("c_values", "1-99%", "min-max"),
    medians = NULL
) {
  assertClass(fb, "flowBunch")
  assertMatrix(values, mode = "numeric", col.names = "unique")
  scaling <- match.arg(scaling)
  markers <- colnames(values)
  quantiles <- function() {
    lim <- vapply(markers, function(m) {
      stats::quantile(values[, m], c(0.01, 0.99), na.rm = TRUE, names = FALSE)
    }, numeric(2))
    matrix(lim, 2, dimnames = list(c("low", "high"), markers))
  }
  if (scaling == "min-max") {
    if (is.null(medians))
      stop("The scaling 'min-max' needs the medians of the clusters.",
           call. = FALSE)
    assertMatrix(medians, mode = "numeric", ncols = length(markers))
    lim <- apply(medians, 2, function(v) {
      if (any(is.finite(v))) range(v, na.rm = TRUE) else c(NA_real_, NA_real_)
    })
    lim <- matrix(lim, 2, dimnames = list(c("low", "high"), markers))
    attr(lim, "description") <-
      "from the lowest to the highest median of the clusters"
    return(lim)
  }
  lim <- quantiles()
  if (scaling == "1-99%") {
    attr(lim, "description") <- "from the 1 % to the 99 % quantile of the cells"
    return(lim)
  }
  panel <- fb@panel
  given <- rep(FALSE, length(markers))
  if (all(c("c_min", "c_max") %in% colnames(panel))) {
    row <- match(markers, panel$fcs_colname)
    c_lim <- rbind(suppressWarnings(as.numeric(panel$c_min[row])),
                   suppressWarnings(as.numeric(panel$c_max[row])))
    given <- is.finite(c_lim[1, ]) & is.finite(c_lim[2, ]) &
      c_lim[2, ] > c_lim[1, ]
    lim[, given] <- c_lim[, given]
  }
  attr(lim, "description") <- if (all(given)) {
    "from c_min to c_max of the panel"
  } else {
    sprintf(paste("from c_min to c_max of the panel (%d of %d markers), else",
                  "from the 1 %% to the 99 %% quantile of the cells"),
            sum(given), length(markers))
  }
  lim
}


# ---- clusters -----------------------------------------------------------------------

# the channel, codes (0 = unassigned) and labels of a clustering
.clustering_codes <- function(
    fb,
    name
) {
  a <- fb_analysis(fb, name)
  a <- a[a$type == "cluster", , drop = FALSE]
  if (!nrow(a)) stop("No clustering named '", name, "'.", call. = FALSE)
  channel <- a$fcs_colname[1]
  if (is.null(fb@exprs) || !channel %in% colnames(fb@exprs))
    stop("The cells do not hold the clustering '", name, "'.", call. = FALSE)
  codes <- fb@exprs[[channel]]
  codes[!is.finite(codes)] <- 0
  codes <- as.integer(round(codes))
  labels <- unlist(.refine_labels(fb, channel))
  list(channel = channel, codes = codes, labels = labels)
}

# "code" or "code label" when the label differs from the code
.code_names <- function(
    codes,
    labels
) {
  lab <- unname(labels[as.character(codes)])
  ifelse(is.na(lab) | lab == as.character(codes), as.character(codes),
         paste(codes, lab))
}


#' @title fb_cluster_medians
#'
#' @description The size and the median of some markers (transformed values) of
#'   each cluster of a clustering.
#'
#' @param fb flowBunch with its cells.
#' @param clustering string, the name of the clustering (\code{\link{fb_analysis}}).
#' @param markers character, channels (fcs_colname); NULL for the markers the
#'   clustering was computed on (\code{\link{fb_analysis_info}}), else the
#'   markers of the panel held by the cells.
#' @param values numeric matrix, the transformed values of these channels for
#'   all the cells (\code{\link{fb_marker_values}}), when already computed.
#'
#' @return a data frame, one row per cluster (unassigned cells excluded): code,
#'   label, cells, percent (of all the cells), then one column per marker
#'   named by \code{\link{fb_marker_labels}}; the attribute "channels" gives
#'   the channel of these columns.
#' @importFrom checkmate assertClass assertString assertCharacter
#' @export

fb_cluster_medians <- function(
    fb,
    clustering,
    markers = NULL,
    values = NULL
) {
  assertClass(fb, "flowBunch")
  assertString(clustering)
  assertCharacter(markers, any.missing = FALSE, min.len = 1, null.ok = TRUE)
  cl <- .clustering_codes(fb, clustering)
  if (is.null(markers)) markers <- .clustering_markers(fb, clustering)
  if (is.null(values)) values <- fb_marker_values(fb, markers)
  values <- values[, markers, drop = FALSE]
  levels <- sort(unique(cl$codes[cl$codes > 0L]))
  f <- factor(cl$codes, levels)
  med <- vapply(markers, function(m) {
    as.numeric(tapply(values[, m], f, stats::median, na.rm = TRUE))
  }, numeric(length(levels)))
  med <- matrix(med, length(levels), length(markers))
  counts <- as.integer(table(f))
  lab <- unname(cl$labels[as.character(levels)])
  lab[is.na(lab)] <- as.character(levels[is.na(lab)])
  out <- data.frame(code = levels, label = lab, cells = counts,
                    percent = 100 * counts / length(cl$codes),
                    stringsAsFactors = FALSE)
  med <- as.data.frame(med)
  names(med) <- fb_marker_labels(fb, markers)
  out <- cbind(out, med)
  attr(out, "channels") <- markers
  out
}


# ---- figures ---------------------------------------------------------------------------

# draw into a PNG file when one is given
.png_open <- function(
    file,
    width,
    height
) {
  if (is.null(file)) return(invisible(FALSE))
  grDevices::png(file, width = width, height = height, units = "in", res = 150)
  invisible(TRUE)
}


#' @title fb_plot_cluster_sizes
#'
#' @description The share of the cells in each cluster of a clustering, as
#'   horizontal bars in the order of the codes; the unassigned cells, if any,
#'   in a last grey bar. Draws on the current device (several can share it
#'   with \code{par(mfrow)}), or in a PNG file.
#'
#' @param fb flowBunch with its cells.
#' @param clustering string, the name of the clustering.
#' @param colours named character, colours by code; NULL for
#'   \code{\link{fb_cluster_colours}} (with its fallback); NA for grey bars.
#' @param main string, the title.
#' @param file string, a PNG file to write instead of drawing; its height
#'   follows the number of clusters.
#'
#' @return invisibly, a data frame: code (NA for the unassigned cells), label,
#'   cells, percent.
#' @importFrom checkmate assertClass assertString
#' @export

fb_plot_cluster_sizes <- function(
    fb,
    clustering,
    colours = NULL,
    main = clustering,
    file = NULL
) {
  assertClass(fb, "flowBunch")
  assertString(clustering)
  cl <- .clustering_codes(fb, clustering)
  levels <- sort(unique(cl$codes[cl$codes > 0L]))
  counts <- as.integer(table(factor(cl$codes, levels)))
  n0 <- sum(cl$codes == 0L)
  if (is.null(colours)) colours <- fb_cluster_colours(fb, clustering,
                                                      fallback = TRUE)
  fill <- if (length(colours) == 1 && is.na(colours)) {
    rep("grey55", length(levels))
  } else {
    f <- unname(colours[as.character(levels)])
    f[is.na(f)] <- "grey55"
    f
  }
  tab <- data.frame(code = levels, label = .code_names(levels, cl$labels),
                    cells = counts, stringsAsFactors = FALSE)
  if (n0 > 0) {
    tab <- rbind(tab, data.frame(code = NA_integer_, label = "unassigned",
                                 cells = n0))
    fill <- c(fill, "grey80")
  }
  tab$percent <- 100 * tab$cells / length(cl$codes)
  if (.png_open(file, 7, 1 + 0.16 * nrow(tab))) on.exit(grDevices::dev.off())
  small <- nrow(tab) > 60
  op <- graphics::par(mar = c(4, if (small) 7 else 9, 2, 1))
  on.exit(graphics::par(op), add = TRUE, after = FALSE)
  graphics::barplot(
    rev(tab$percent), names.arg = rev(tab$label), horiz = TRUE, las = 1,
    col = rev(fill), border = NA, xlab = "% of the cells", main = main,
    cex.names = if (small) 0.5 else 0.75)
  invisible(tab)
}


#' @title fb_plot_cluster_heatmap
#'
#' @description A heatmap of the median of each marker in each cluster
#'   (transformed values), each marker coloured from its low to its high limit
#'   (\code{\link{fb_color_limits}}); rows named "code label (percent)", with
#'   the colour of each cluster on the left. Needs the package pheatmap.
#'
#' @param fb flowBunch with its cells.
#' @param clustering string, the name of the clustering.
#' @param markers character, channels; NULL for the markers the clustering was
#'   computed on, else the markers of the panel (see
#'   \code{\link{fb_cluster_medians}}).
#' @param scaling "c_values", "1-99\%" or "min-max", see
#'   \code{\link{fb_color_limits}}.
#' @param palette string, the colour scale (\code{\link{fb_palette}}).
#' @param markers_order character, names of markers (antigens) in the order to
#'   show; the other markers follow in the order of the panel. When it names
#'   any of the markers, the columns are not clustered.
#' @param highlight character, channels whose name is marked with a dot.
#' @param colours named character, colours of the clusters by code; NULL for
#'   \code{\link{fb_cluster_colours}} (with its fallback); NA for none.
#' @param row_order integer, codes in the order of the rows (the rows are then
#'   not clustered), e.g. the row_order returned by another heatmap.
#' @param values numeric matrix, the transformed values of the markers for all
#'   the cells, when already computed.
#' @param main string, the title (NA for none).
#' @param file string, a PNG file to write instead of drawing.
#'
#' @return invisibly, a list: medians (\code{\link{fb_cluster_medians}}),
#'   limits (\code{\link{fb_color_limits}}), description (of the limits) and
#'   row_order (the codes of the rows, from top to bottom).
#' @importFrom checkmate assertClass assertString assertCharacter
#'   assertIntegerish
#' @export

fb_plot_cluster_heatmap <- function(
    fb,
    clustering,
    markers = NULL,
    scaling = c("c_values", "1-99%", "min-max"),
    palette = "Viridis",
    markers_order = NULL,
    highlight = NULL,
    colours = NULL,
    row_order = NULL,
    values = NULL,
    main = NA,
    file = NULL
) {
  assertClass(fb, "flowBunch")
  assertString(clustering)
  scaling <- match.arg(scaling)
  assertCharacter(markers_order, null.ok = TRUE)
  assertCharacter(highlight, null.ok = TRUE)
  assertIntegerish(row_order, null.ok = TRUE)
  if (!requireNamespace("pheatmap", quietly = TRUE))
    stop("The heatmap needs the R package pheatmap.", call. = FALSE)
  if (is.null(markers)) markers <- .clustering_markers(fb, clustering)
  if (is.null(values)) values <- fb_marker_values(fb, markers)
  values <- values[, markers, drop = FALSE]
  tab <- fb_cluster_medians(fb, clustering, markers, values)
  if (!nrow(tab)) stop("The clustering has no cluster.", call. = FALSE)
  med <- as.matrix(tab[, -(1:4), drop = FALSE])
  colnames(med) <- markers
  limits <- fb_color_limits(fb, values, scaling, medians = med)

  # columns: the order of the workspace first, then the order of the panel
  labels <- fb_marker_labels(fb, markers)
  in_order <- match(tolower(labels), tolower(markers_order))
  in_panel <- match(markers, fb@panel$fcs_colname)
  cols <- order(is.na(in_order), in_order, in_panel)
  fixed_cols <- any(!is.na(in_order))
  # rows: the order given, else clustered
  rows <- seq_len(nrow(tab))
  if (!is.null(row_order)) {
    rows <- c(match(row_order, tab$code), rows)
    rows <- unique(rows[!is.na(rows)])
  }

  scaled <- vapply(seq_along(markers), function(j) {
    span <- limits[2, j] - limits[1, j]
    if (!is.finite(span) || span <= 0) return(rep(0.5, nrow(med)))
    pmin(pmax((med[, j] - limits[1, j]) / span, 0), 1)
  }, numeric(nrow(med)))
  scaled <- matrix(scaled, nrow(med))
  row_names <- sprintf("%s (%.1f%%)", .code_names(tab$code, stats::setNames(
    tab$label, tab$code)), tab$percent)
  col_names <- ifelse(markers %in% highlight, paste("•", labels), labels)
  scaled <- scaled[rows, cols, drop = FALSE]
  dimnames(scaled) <- list(row_names[rows], col_names[cols])

  if (is.null(colours)) colours <- fb_cluster_colours(fb, clustering,
                                                      fallback = TRUE)
  annotation <- NA
  annotation_colors <- NA
  if (!(length(colours) == 1 && is.na(colours))) {
    codes <- as.character(tab$code[rows])
    fill <- unname(colours[codes])
    fill[is.na(fill)] <- "grey55"
    annotation <- data.frame(cluster = factor(codes, levels = codes),
                             row.names = rownames(scaled))
    annotation_colors <- list(cluster = stats::setNames(fill, codes))
  }
  many <- nrow(scaled) > 60
  ph <- pheatmap::pheatmap(
    scaled,
    cluster_rows = is.null(row_order) && nrow(scaled) > 2,
    cluster_cols = !fixed_cols && ncol(scaled) > 2,
    color = fb_palette(palette, 100), breaks = seq(0, 1, length.out = 101),
    annotation_row = annotation, annotation_colors = annotation_colors,
    annotation_legend = FALSE, annotation_names_row = FALSE,
    cellwidth = 14, cellheight = if (many) 8 else 14,
    fontsize = if (many) 7 else 10, border_color = NA, main = main,
    filename = if (is.null(file)) NA else file, silent = !is.null(file)
  )
  drawn <- if (inherits(ph$tree_row, "hclust")) rows[ph$tree_row$order] else rows
  invisible(list(medians = tab, limits = limits,
                 description = attr(limits, "description"),
                 row_order = tab$code[drawn]))
}


# draw a sample of rows with a seed, leaving the random numbers of the session
# as they were
.sample_rows <- function(
    n,
    max_rows,
    seed
) {
  if (n <= max_rows) return(seq_len(n))
  withr::with_seed(seed, sample.int(n, max_rows))
}


#' @title fb_plot_cluster_map
#'
#' @description The cells on a dimension reduction, coloured by cluster
#'   (unassigned cells in light grey, under the others), with the number of
#'   each cluster at the median of its cells. Draws on the current device
#'   (several can share it with \code{par(mfrow)}), or in a PNG file.
#'
#' @param fb flowBunch with its cells.
#' @param clustering string, the name of the clustering.
#' @param reduction string, the name of a dimension reduction
#'   (\code{\link{fb_analysis}}, type "dr").
#' @param colours named character, colours of the clusters by code; NULL for
#'   \code{\link{fb_cluster_colours}} (with its fallback).
#' @param max_cells integer, at most this number of cells is drawn (a sample
#'   drawn with \code{seed}).
#' @param seed integer, the seed of the sample.
#' @param main string, the title.
#' @param file string, a PNG file to write instead of drawing.
#'
#' @return invisibly, a data frame of the cluster centers drawn: code, x, y.
#' @importFrom checkmate assertClass assertString assertCount
#' @export

fb_plot_cluster_map <- function(
    fb,
    clustering,
    reduction,
    colours = NULL,
    max_cells = 50000L,
    seed = 1L,
    main = reduction,
    file = NULL
) {
  assertClass(fb, "flowBunch")
  assertString(clustering)
  assertString(reduction)
  assertCount(max_cells, positive = TRUE)
  dr <- fb_analysis(fb, reduction)
  dr <- dr[dr$type == "dr", , drop = FALSE]
  if (nrow(dr) < 2)
    stop("No dimension reduction named '", reduction, "'.", call. = FALSE)
  axes <- dr$fcs_colname[order(dr$axis)][1:2]
  cl <- .clustering_codes(fb, clustering)
  if (is.null(colours)) colours <- fb_cluster_colours(fb, clustering,
                                                      fallback = TRUE)
  show <- .sample_rows(length(cl$codes), max_cells, seed)
  xy <- as.matrix(as.data.frame(fb@exprs)[show, axes])
  v <- cl$codes[show]
  col <- unname(colours[as.character(v)])
  col[is.na(col)] <- "grey55"
  col[v == 0L] <- "#D9D9D9"
  drawn <- c(which(v == 0L), which(v != 0L))
  if (.png_open(file, 6, 6)) on.exit(grDevices::dev.off())
  op <- graphics::par(mar = c(0.5, 0.5, 1.5, 0.5))
  on.exit(graphics::par(op), add = TRUE, after = FALSE)
  plot(xy[drawn, , drop = FALSE], col = col[drawn], pch = 16, cex = 0.25,
       axes = FALSE, xlab = "", ylab = "", main = main, asp = 1)
  codes <- sort(unique(v[v > 0L]))
  centers <- t(vapply(codes, function(cc) {
    apply(xy[v == cc, , drop = FALSE], 2, stats::median)
  }, numeric(2)))
  if (length(codes)) {
    graphics::text(centers[, 1], centers[, 2], codes, cex = 0.7, font = 2)
  }
  graphics::box(col = "grey70")
  invisible(data.frame(code = codes, x = centers[, 1], y = centers[, 2]))
}
