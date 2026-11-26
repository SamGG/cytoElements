densityHeatmap2 <- function (
    data,
    density_param = list(na.rm = TRUE),
    n_bins = 99,
    density_scaling_fun = function(mat) {
      apply(mat, 2, function(x) { x / max(x) })
    },
    col = rev(RColorBrewer::brewer.pal(11, "Spectral")),
    color_space = "LAB",

    ylab = deparse(substitute(data)),
    column_title = paste0("Density heatmap of ", deparse(substitute(data))),
    title = column_title,
    ylim = NULL,
    range = ylim,
    y_breaks = NULL,
    mode = c("density", "histogram"),
    title_gp = gpar(fontsize = 14),
    ylab_gp = gpar(fontsize = 12),
    tick_label_gp = gpar(fontsize = 10),

    quantile_gp = gpar(fontsize = 10),
    show_quantiles = TRUE,
    quantile_probs = c(0.25, 0.50, 0.75),

    column_order = NULL, column_names_side = "bottom", show_column_names = TRUE,
    column_names_max_height = unit(6, "cm"), column_names_gp = gpar(fontsize = 12),
    column_names_rot = 90,

    cluster_columns = FALSE, clustering_distance_columns = "ks",
    clustering_method_columns = "complete", mc.cores = 1, cores = mc.cores,
    ...
) {
  arg_list = list(...)
  if (length(arg_list)) {
    if (any(c("row_km", "row_split", "split", "km") %in%
            names(arg_list))) {
      stop_wrap("density heatmaps do not allow row splitting.")
    }
    if (any(grepl("row", names(arg_list)))) {
      stop_wrap("density heatmaps do not allow to set rows.")
    }
    if ("anno" %in% names(arg_list)) {
      stop_wrap("`anno` is removed from the argument. Please directly construct a `HeatmapAnnotation` object and set to `top_annotation` or `bottom_annotation`.")
    }
  }
  ylab = ylab
  column_title = column_title
  if (!is.matrix(data) && !is.data.frame(data) && !is.list(data)) {
    stop_wrap("only matrix and list are allowed.")
  }
  if (is.matrix(data)) {
    data2 = as.list(as.data.frame(data))
    names(data2) = colnames(data)
    data = data2
  }
  # reduce data list to filled elements
  data_len = sapply(data, length)
  data_full = data
  data = data_full[data_len > 0]
  # statistics on unlimited data
  if (show_quantiles) {
    mean_value = sapply(data, mean, na.rm = TRUE)
    quantile_list = sapply(data, quantile, na.rm = TRUE, quantile_probs)
  }
  # Compute range, breaks, min, max
  x_breaks <- y_breaks
  if (is.numeric(x_breaks)) {
    range <- range(x_breaks)
    min_x = range[1]
    max_x = range[2]
    # x_breaks is already given
  } else {
    # if range is missing, compute range
    if (is.null(range)) {
      range <- range( unlist(lapply(data, range)) )
    }
    min_x = range[1]
    max_x = range[2]
    x_breaks <- seq(min_x, max_x, length.out = n_bins)
  }
  x_mids <- x_breaks[-1] - (x_breaks[2] - x_breaks[1]) / 2
  # Limit the data
  data <- lapply(data, function(x) {
    x[ x < min_x ] <- min_x
    x[ x > max_x ] <- max_x
    x
  })
  # Compute histogram to retrieve raw density
  mode <- match.arg(mode)
  if (mode == "histogram") {
    hist_param <- list(breaks = x_breaks, plot = FALSE)
    hist_list = lapply(
      data, function(x) do.call(hist, c(list(x = x), hist_param)))
    mat <- lapply(hist_list, function(r) {
      rev( r$density )
    })
  }

  # Compute smoothed density
  if (mode == "density") {
    density_param$na.rm = TRUE
    density_list = lapply(
      data, function(x) do.call(density, c(list(x = x), density_param))
    )
    mat = lapply(density_list, function(r) {
      f = approxfun(r$x, r$y)
      res = f( x_mids )
      res[is.na(res)] = 0
      rev(res)
    })
  }

  # DONE
  mat = as.matrix(as.data.frame(mat))
  colnames(mat) = names(data)
  # rescale density matrix
  if (inherits(density_scaling_fun, "function")) {
    mat = density_scaling_fun(mat)
  }
  # build full matrix
  mat_full = matrix(0, nrow = nrow(mat), ncol = length(data_full))
  mat_full[, data_len > 0] = mat
  colnames(mat_full) = names(data_full)
  rownames(mat_full) = rownames(data)
  mat = mat_full
  # clustering
  if (cluster_columns) {
    if (clustering_distance_columns == "ks") {
      d = ks_dist(mat, cores = cores)
      dend = as.dendrogram(hclust(d, clustering_method_columns))
      dend = reorder(dend, colMeans(mat))
      cluster_columns = dend
    }
  }
  #
  if (inherits(col, "function")) {
    col = col(mat)
  }
  else {
    col = circlize::colorRamp2(seq(0, quantile(mat, 0.99, na.rm = TRUE),
                                   length.out = length(col)), col, space = color_space)
  }
  bb = grid::grid.pretty(c(min_x, max_x))
  ht = Heatmap(width = unit(0.8, "npc"),
    mat, col = col, name = "density", column_title = title,
    column_title_gp = title_gp, cluster_rows = FALSE, cluster_columns = cluster_columns,
    clustering_distance_columns = clustering_distance_columns,
    clustering_method_columns = clustering_method_columns,
    column_dend_reorder = FALSE, column_names_side = column_names_side,
    show_column_names = show_column_names, column_names_max_height = column_names_max_height,
    column_names_gp = column_names_gp, column_names_rot = column_names_rot,
    column_order = column_order,
    left_annotation =
      rowAnnotation(
        axis = anno_empty(
          border = FALSE,
          width = grobHeight(textGrob(ylab, gp = ylab_gp)) *
            2 + max_text_width(bb, gp = tick_label_gp) +
            unit(4, "mm")), show_annotation_name = FALSE),
    right_annotation = {
      if (show_quantiles) {
        rowAnnotation(
          quantile = anno_empty(
            border = FALSE,
            width = grobWidth(textGrob("100%", gp = quantile_gp)) +
              unit(6, "mm")), show_annotation_name = FALSE)
      }
      else NULL
    }, ...)
  random_str = paste(sample(c(letters, LETTERS, 0:9), 8), collapse = "")
  ht@name = paste0(ht@name, "_", random_str)
  names(ht@left_annotation) =
    paste0(names(ht@left_annotation), "_", random_str)
  if (show_quantiles) {
    names(ht@right_annotation) =
      paste0(names(ht@right_annotation), "_", random_str)
  }
  post_fun = function(ht) {
    column_order = column_order(ht)
    if (!is.list(column_order)) {
      column_order = list(column_order)
    }
    n_slice = length(column_order)
    decorate_annotation(paste0("axis_", random_str), {
      grid.text(ylab, x = grobHeight(textGrob(ylab, gp = ylab_gp)), rot = 90)
    }, slice = 1)
    if (!is.null(ht@right_annotation)) {
      for (i_slice in 1:n_slice) {
        decorate_heatmap_body(
          paste0("density_", random_str),
          {
            n = length(column_order[[i_slice]])
            pushViewport(viewport(xscale = c(0.5, n +
                                               0.5), yscale = c(min_x, max_x), clip = TRUE))
            for (i in seq_along(quantile_probs)) {
              yy = quantile_list[i, column_order[[i_slice]]]
              grid.lines((1:n)[ !is.na(yy) ], yy[ !is.na(yy) ],
                         default.units = "native", gp = gpar(lty = 2))
            }
            yy = mean_value[column_order[[i_slice]]]
            grid.lines((1:n)[ !is.na(yy) ], yy[ !is.na(yy) ],
                       default.units = "native", gp = gpar(lty = 2,
                                                           col = "red3"))
            upViewport()
          }, column_slice = i_slice)
      }
    }
    decorate_heatmap_body(
      paste0("density_", random_str),
      {
        pushViewport(viewport(yscale = c(min_x, max_x),
                              clip = FALSE))
        grid.rect(gp = gpar(fill = NA))
        grid.yaxis(gp = tick_label_gp)
        upViewport()
      }, column_slice = 1)
    if (!is.null(ht@right_annotation)) {
      decorate_heatmap_body(
        paste0("density_", random_str),
        {
          n = length(column_order[[n_slice]])
          lq = !apply(quantile_list, 1, function(x) all(x >
                                                          max_x) || all(x < min_x))
          lq = c(lq, !(all(mean_value > max_x) || all(mean_value <
                                                        min_x)))
          if (sum(lq) == 0) {
            return(NULL)
          }
          labels = c(rownames(quantile_list), "mean")
          # identify last not NA value
          jj = column_order[[n_slice]][n]
          jj = max(which(!is.na(quantile_list[1,])))
          y = c(quantile_list[, jj],
                mean_value[jj])
          labels = labels[lq]
          y = y[lq]
          od = order(y)
          y = y[od]
          labels = labels[od]
          pushViewport(viewport(
            xscale = c(0.5, n + 0.5), yscale = c(min_x, max_x), clip = FALSE))
          text_height = convertHeight(
            grobHeight(textGrob(labels[1])) * 2, "native", valueOnly = TRUE)
          h1 = y - text_height * 0.5
          h2 = y + text_height * 0.5
          pos = rev(circlize::smartAlign(h1, h2, c(min_x, max_x)))
          h = (pos[, 1] + pos[, 2])/2
          link_width = unit(6, "mm")
          n2 = length(labels)
          grid.text(labels, unit(1, "npc") + rep(link_width, n2), h, default.units = "native", just = "left", gp = quantile_gp)
          link_width = link_width - unit(1, "mm")
          ly = y <= max_x & y >= min_x
          if (sum(ly)) {
            grid.segments(unit(rep(1, n2), "npc")[ly],
                          y[ly], unit(1, "npc") + rep(link_width *
                                                        (1/3), n2)[ly], y[ly], default.units = "native")
            grid.segments(unit(1, "npc") + rep(link_width *
                                                 (1/3), n2)[ly], y[ly], unit(1, "npc") +
                            rep(link_width * (2/3), n2)[ly], h[ly],
                          default.units = "native")
            grid.segments(unit(1, "npc") + rep(link_width *
                                                 (2/3), n2)[ly], h[ly], unit(1, "npc") +
                            rep(link_width, n2)[ly], h[ly], default.units = "native")
          }
          upViewport()
        }, column_slice = n_slice)
    }
  }
  ht@heatmap_param$post_fun = post_fun
  ht@heatmap_param$type = "densityHeatmap"
  ht_list = ht
  return(ht_list)
}

ch_DensityHeatmap  <- function(chn, lane, annot_cols) {

  dt_list <- split( dt[[chn]], dt[[lane]])
  col_annot <- unique(dt[, c(lane, annot_cols)])
  rownames(col_annot) <- col_annot[,1]
  col_annot <- col_annot[names(dt_list),-1, drop = FALSE]
  colnames(col_annot) <- annot_cols
  rownames(col_annot) <- names(dt_list)
  cols = RColorBrewer::brewer.pal(8, "Set2")
  cols <- c(
    "#a04e64", "#4dbb6d", "#ad47ad", "#73ae3c", "#7352b7", "#b8ad3c",
    "#5378dc", "#dc9a40", "#aa7de6", "#4e7739", "#e07dd9", "#9bb170",
    "#d0488d", "#4ab29c", "#d14461", "#4bb2d5", "#c44738", "#3c7db5",
    "#c9692f", "#91a0e3", "#8f6f31", "#955799", "#d98b76", "#68649f",
    "#d690bc")
  col_list <- NULL
  for (cc in colnames(col_annot)) {
    nn <- sort(na.omit(unique(col_annot[,cc])))
    col_list[[cc]] <- cols[seq_along(nn)]
    col_list[[cc]] <- cols[seq_along(nn) * length(cols) / length(nn)]
    names(col_list[[cc]]) <- nn
  }

  # TODO : define colors for annotation

  densityHeatmap2(
    title = lane,
    dt_list, density_param = list(bw = 0.2),
    y_breaks = y_breaks_cut,
    mode = "histogram",
    ylab = chn,
    show_quantiles = FALSE,
    quantile_probs = c(0.1, 0.25, 0.75, 0.9, 0.99),
    col = my_pal,
    bottom_annotation = HeatmapAnnotation(
      df = col_annot, col = col_list,
      annotation_name_gp = grid::gpar(fontsize = 7),
      show_legend = FALSE),
    column_names_gp = grid::gpar(fontsize = 6))

}

gg_densityHeatmap <- function(dt, chn, lane) {
  heatmap_data <- dt |>
    dplyr::mutate(
      # Get the index
      idx = cut(.data[[chn]], breaks = y_breaks_cut, include.lowest = TRUE, labels = FALSE),
      # Calculate the midpoint of that bin for the Y coordinate
      y_mid = y_breaks_cut[idx] + (diff(y_breaks_cut)[idx] / 2)
    ) |>
    # Filter out data that fell outside your breaks
    dplyr::filter(!is.na(y_mid)) %>%
    dplyr::count(.data[[lane]], y_mid) |>
    dplyr::group_by(.data[[lane]]) |>
    dplyr::mutate(
      # normalize count to the second highest count in that lane
      y_density = n / sort(n, decreasing = TRUE)[2]
    ) |>
    dplyr::ungroup()
  ggplot(heatmap_data, aes(x = .data[[lane]], y = y_mid, fill = y_density)) +
    geom_tile() +
    # scale_fill_viridis_c(option = "magma") +
    scale_fill_gradientn(
      limits = c(0, 1), oob = scales::squish,
      colors = my_pal, trans = "sqrt") +
    scale_x_discrete(expand = c(0, 0), drop = FALSE) +
    scale_y_continuous(expand = c(0, 0), breaks = y_breaks) +
    ylab(chn) +
    my_theme + theme(axis.text.x = element_text(size = rel(0.6)))
}





mat_gelview_options <- function() {
  # my_pal = rev(rainbow(101))[c(31:61, 71:101)]
  my_pal = rev(RColorBrewer::brewer.pal(11, "Spectral"))
  my_bgd = my_pal[1]
  list(
    my_pal = my_pal,
    my_bgd = my_bgd,
    my_theme = theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      #        plot.background = element_rect(colour = "red2"),
      panel.background = element_rect(fill = my_bgd),
      panel.border = element_rect(colour = "black", fill = NA),
      axis.text.x=element_text(angle = 90, vjust = 0.5))
  )
}

#' mat_gelview creates a PDF graphical report of the density distributions.
#'
#' mat_gelview creates a PDF graphical report of the density distribution of
#' each column of the given matrix. Each page of the report consists in 3
#' graphics. The 1st graphics represents the density distribution (Y axis)
#' computed for each sample (X axis) ordered by the time variable. The 2nd
#' graphics aggregates the distribution by the date and the group variables. The
#' 3rd graphics aggregates the distribution by the time and the group variables
#' but each group is presented on a separated graphics.
#'
#' For cytometry, data points are cells.
#'
#' @param mat data is a matrix of points. Each row represents a point, and
#'   columns are the dimensions of the space. One column must contain a numeric
#'   key to establish a link with the annotation table.
#' @param ann annotation is a data.frame that holds information.
#' @param cols name of columns of the data matrix to report.
#' @param time column name in the annotation table representing the ordering of
#'   points or files (aka block of points) over the entire experiment. time
#'   should be encoded as date and time such as YYMMDD_HHMMSS.
#' @param date column name in the annotation table representing batches. date
#'   should be encoded as date YYMMDD without time.
#' @param group column name in the annotation table grouping the samples as
#'   homogeneous.
#' @param by name of the column shared between data and annotation.
#' @param by_mat name of the shared column in the data matrix.
#' @param by_ann name of the shared column in the annotation table.
#' @param filename file name of the PDF containing all graphics
#' @param width page width of the PDF file
#' @param height page height of the PDF file
#' @param title title at the top of each page
#' @param footer text at the footer of each page
#' @param verbose logical to print information
#'
#' @details In cytometry, the points are cells and columns are the markers. Each
#'   cell belongs to a FCS file that is encoded by a numeric identifier in a
#'   column of data. These identifiers are also stored in the annotation table.
#'   Each row of the annotation table reports information about a unique FCS
#'   file (typically a sample). So, these identifiers establish a link between
#'   the data points and the annotation table. The default shared column between
#'   data and annotation is called "fcs_id" but it could be specified either
#'   commonly (by) or specifically (by_mat and by_ann).
#'
#' @export
#' @examples
#' # example code
#'
mat_gelview <- function(
    mat,
    ann,
    cols,
    time,
    date,
    group,
    by,
    by_mat = NULL,
    by_ann = NULL,
    filename,
    width = 7,
    height = 10,
    title = "",
    footer = "",
    verbose = TRUE
) {
  # check mat is a matrix or a data.frame
  # check ann is a data.frame or a data.table
  # check cols are column names of mat
  # check time and group are column names of mat
  # check shared are column names of mat and ann
  # TODO: order fcs_id by time, then set as factor for ggplot (to be checked)
  # TODO: time and group must be a factor
  # TODO: check mat$fcs_id match ann$fcs_id
  # TODO: compute a width 80 distinct time = 6 inches, 1 inch for margins

  # checks
  if (missing(mat) || missing(ann))
    stop("check syntax")
  if (!inherits(mat, c("flowFrame", "matrix"))) {
    stop("mat is a \'", class(mat), "\'. Not yet implemented.")
  }
  if (missing(cols)) {
    cols = colnames(mat)
  } else {
    cols = intersect(cols, colnames(mat))
    if (length(cols) == 0)
      stop("none of cols are found in the column names of mat.")
  }
  if (missing(by)) {
    by = intersect(colnames(mat), colnames(ann))
    if (length(by) == 0)
      stop("no common column name for merging.")
  }
  if (!by %in% colnames(mat))
    stop("shared column is not found in mat.")
  if (!by %in% colnames(ann))
    stop("shared column is not found in ann.")
  if (any(!is.null(c(by_mat, by_ann)))) {
    stop("by_mat, by_ann not yet implemented.")
  }
  cols = setdiff(cols, c(by, "cell_id", "cell_no"))
  if (!length(cols))
    stop("no remaining cols is found in the column names of mat.")
  # time variable
  if (length(time) > 1) {
    time_id = paste(time, collapse = ",")
    ann[,time_id] = do.call(paste, c(as.list(ann[time]), sep = ","))
    ann = ann[order(ann[,time_id]),]
    time = time_id
  }
  # merge
  if (inherits(mat, "flowFrame")) {
    dt = merge(flowCore::exprs(mat)[, c(by, cols)], ann, by = by)
  } else {
    # dt = merge(mat[, c(by, cols)], ann, by = by)
    dt = merge(ann, mat[, c(by, cols)], by = by, sort = FALSE)
  }
  # graphics
  gv_opt = mat_gelview_options()
  my_pal = gv_opt$my_pal
  my_bgd = gv_opt$my_bgd
  my_theme = gv_opt$my_theme
  # factors
  date_group = paste(date, group, sep = " x ")
  dt[, time] = factor(dt[, time], levels = unique(dt[, time]))
  # dt[, date] = factor(dt[, date], levels = unique(dt[, date]))
  # dt[, group] = factor(dt[, group], levels = unique(dt[, group]))
  dt[, date] = factor(dt[, date], levels = sort(unique(dt[, date])))
  dt[, group] = factor(dt[, group], levels = sort(unique(dt[, group])))
  if (any(is.na(dt[[group]]))) {
    levels(dt[[group]]) = c(levels(dt[[group]]), "NA")
    dt[[group]][is.na(dt[[group]])] = "NA"
  }
  dt[, date_group] = factor(
    paste(dt[[date]], dt[[group]]),
    levels = Reduce(paste, expand.grid(levels(dt[[group]]), levels(dt[[date]]))[,2:1]))
  # title & footer
  if (missing(title)) {
    title = "%s"
  } else if (!grepl("%s", title)) {
    title = paste0(title, " - %s")
  }

  if (missing(filename)) {
    # no filename given; build one in the current directory
    filename = sprintf("data_gelview_%s.pdf", format(Sys.time(), "%Y%m%d_%H%M%S"))
  } else if (grepl("\\.pdf$",filename)) {
    # a PDF file name is given
  } else if (dir.exists(filename)) {
    # given filename is an existing directory
    dirname = filename
    suffix = paste(time, date, group, sep = "=")
    filename = file.path(dirname, sprintf("%s_%s.pdf", basename(dirname), suffix))
  } else {
    stop("specify a correct filename.")
  }

  pdf(filename, width = width, height = height)
  for (chn in cols) {
    if (verbose) message(chn)
    y_range = c(floor(min(dt[[chn]])), ceiling(max(dt[[chn]])))
    # if (diff(y_range) < 2) y_breaks = seq(y_range[1], y_range[2], 1) else
    #   if (diff(y_range) < 8) y_breaks = seq(y_range[1], y_range[2], 2) else
    y_breaks = pretty(y_range)
    y_breaks_cut <- seq(y_range[1], y_range[2], len = (diff(y_range))*20+1)

    # browser()
    gg_fun <- ch_DensityHeatmap
    environment( gg_fun ) <- environment()  # pass global variables

    # g0 <- gg_fun( chn, time )
    # g1 <- gg_fun( chn, date_group )
    # g2 <- gg_fun( chn, date )
    g0 <- grid.grabExpr(draw( gg_fun( chn, time, c(date, group) ) ))
    g1 <- grid.grabExpr(draw( gg_fun( chn, date_group, c(date, group) ) ))
    g2 <- grid.grabExpr(draw( gg_fun( chn, date, c(date) ) ))

    # fig <- annotate_figure(
    #   ggarrange(g0, g1, g2, ncol = 1),
    #   top = text_grob(sprintf(title, chn), size = 16, x = 0, hjust = -.1),
    #   bottom = text_grob(footer, color = "grey20",
    #                      hjust = -.1, x = 0, face = "italic", size = 10)
    # )
    # print(fig)

    title_grob  <- text_grob(
      sprintf(title, chn), size = 16, x = 0, hjust = -.1)
    footer_grob <- text_grob(
      footer, color = "grey20",
      hjust = -.1, x = 0, face = "italic", size = 10)

    fig <- plot_grid(
      title_grob,
      plot_grid(g0, g1, g2, ncol = 1, align = "v", axis = "l"),
      footer_grob, greedy = FALSE,
      ncol         = 1,
      rel_heights  = c(0.05, 0.9, 0.05)
    )
    print(fig)
  }
  dev.off()
}

