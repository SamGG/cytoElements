#' Prepare intensities at the margins
#'
#' @description Randomize the intensities of the negative margin, then clip or
#'   stack the intensities that are out of the limits.
#'
#' @param z intensity vector.
#' @param z_min minimal intensity; clipping keeps intensities strictly greater
#'   than z_min.
#' @param z_max maximal intensity; clipping keeps intensities strictly lower
#'   than z_max.
#' @param process processing applied to the intensities after randomization:
#'   \code{"nop"} (none), \code{"clip"} (the intensities out of the limits
#'   become NA) or \code{"stack"} (they are set to the limit).
#' @param neg_rand width of the band under z_min where the lowest intensities
#'   are spread, which is typically useful for mass cytometry; 0 or negative. If
#'   NA, no randomization takes place. The randomization takes place before any
#'   margin processing: the intensities lower or equal than z_min are reassigned
#'   a random intensity between z_min + neg_rand and z_min. z_min is changed to
#'   z_min + neg_rand before processing margins.
#' @param z_bins number of bins used when binning the intensities later. If NA,
#'   z_min defines the upper bound of intensities subjected to randomization.
#'   Otherwise, the upper bound is the break greater than z_min.
#' @param seed seed for randomization. If NA, no seed is set. The random number
#'   generator of the session is left as it was.
#'
#' @return the intensities, as a numeric vector of the same length.
#' @importFrom checkmate assertNumber
#' @export
process_margin_values <- function(
    z,
    z_min = 0,
    z_max = 8,
    process = c("nop", "clip", "stack"),
    neg_rand = NA,
    z_bins = NA,
    seed = NA
) {
  process <- match.arg(process)
  assertNumber(z_min)
  assertNumber(z_max)
  if (!(z_min < z_max)) stop("z_min must be below z_max.", call. = FALSE)
  if (!is.na(neg_rand)) {
    assertNumber(neg_rand, upper = 0)
    if (is.na(z_bins)) {
      # upper bound is z_min
      z_neg <- z_min
    } else {
      # bound correction to avoid a step effect when binning
      # TODO: undefined min or max is not advised for binning
      if (z_max == Inf) z_max <- max(z, na.rm = TRUE)
      if (z_min == -Inf) z_min <- min(z, na.rm = TRUE)
      z_breaks <- seq(z_min + neg_rand, z_max, length.out = z_bins + 1)
      # upper bound is the lowest break greater than z_min
      z_neg <- z_breaks[ which.max(z_breaks >= z_min) ]
    }
    # randomize the lowest intensities in the negative band
    negs <- which(z <= z_neg)
    draw <- function() stats::runif(length(negs), z_min + neg_rand, z_neg)
    z[negs] <- if (is.na(seed)) draw() else withr::with_seed(seed, draw())
    z_min <- z_min + neg_rand
  }
  # clip or stack
  if (process == "clip") {
    ok <- z > z_min & z < z_max
    z[is.na(ok) | !ok] <- NA
  }
  if (process == "stack") {
    z[which(z < z_min)] <- z_min
    z[which(z > z_max)] <- z_max
  }
  z
}

# the transformation of the density axis: asinh(x / cof)
.transform_asinh_cof <- function(cof) {
  scales::new_transform(
    paste0("cof=", format(cof)),
    function(x) asinh(x / cof),
    function(x) sinh(x) * cof,
    domain = c(0, Inf)
  )
}

# The limits of a channel from the panel (two columns); NA, or a column that is
# not there, is taken from `fallback` (a pair)
.bi_limits <- function(panel, channel, cols, fallback) {
  row <- match(channel, panel$fcs_colname)
  if (is.na(row)) stop("Channel not in the panel: ", channel, call. = FALSE)
  lim <- vapply(cols, function(col) {
    if (col %in% colnames(panel))
      suppressWarnings(as.numeric(panel[[col]][row])) else NA_real_
  }, 0)
  lim[is.na(lim)] <- fallback[is.na(lim)]
  unname(lim)
}


#' Bi-channel view of transformed cells
#'
#' @description The view used to tune a transformation: the density of the X
#'   channel for each group of cells, a heat strip of the intensity, a lane view
#'   (one lane per group, the cells spread vertically at random), and the 2D
#'   density of the X and Y channels.
#'
#' @param cells3 data frame of the transformed cells, as made by
#'   \code{\link{fb_bi_cells}}: the X channel, the Y channel, then \code{rand}
#'   (a random value between -0.5 and 0.5, for the lane view) and \code{combo}
#'   (the group of each cell).
#' @param panel the panel of the flowBunch. For the X channel the columns
#'   \code{x_min} and \code{x_max} give the limits of the view (transformed
#'   units), \code{c_min} and \code{c_max} the limits of the color of the
#'   intensity; for the Y channel \code{x_min} and \code{x_max}. A missing
#'   limit is the range of the cells.
#' @param margin_process how the cells out of the limits are processed, for the
#'   X axis and for the Y axis (one value is used for both): \code{"nop"},
#'   \code{"clip"}, \code{"stack"} or \code{"cliplo_stackhi"}. See
#'   \code{\link{process_margin_values}}.
#' @param neg_rand width of the band under the lower limits where the lowest
#'   intensities are spread (0 or negative), or NA for none.
#' @param x_bins,y_bins number of bins of the 2D views.
#' @param opt_dens_colormap,opt_inty_colormap viridis palettes of the density
#'   and of the intensity.
#' @param color_by_x color the lanes with the intensity of the X channel (the
#'   scale of the heat strip) instead of the density.
#'
#' @return a patchwork of ggplots.
#' @importFrom patchwork plot_layout
#' @export
fb_bi_plot <- function(
    cells3,
    panel,
    margin_process = c("nop", "clip", "stack", "cliplo_stackhi"),
    neg_rand = -0.3,
    x_bins = 200,
    y_bins = 200,
    opt_dens_colormap = "viridis",
    opt_inty_colormap = "magma",
    color_by_x = FALSE
) {
  if (missing(margin_process)) margin_process <- "nop"
  margin_process <- match.arg(margin_process, several.ok = TRUE)
  if (length(margin_process) == 1) margin_process <- rep(margin_process, 2)
  if (length(margin_process) != 2)
    stop("margin_process: give one value, or one for each axis.", call. = FALSE)
  if (!is.data.frame(cells3) || ncol(cells3) < 4 ||
        !all(c("rand", "combo") %in% colnames(cells3)))
    stop("cells3 must be a data frame: the X channel, the Y channel, rand and combo.",
         call. = FALSE)

  x_channel <- colnames(cells3)[1]
  y_channel <- colnames(cells3)[2]
  x_range <- range(cells3[[1]][is.finite(cells3[[1]])])
  y_range <- range(cells3[[2]][is.finite(cells3[[2]])])
  x_lims <- .bi_limits(panel, x_channel, c("x_min", "x_max"), x_range)
  y_lims <- .bi_limits(panel, y_channel, c("x_min", "x_max"), y_range)
  c_lims <- .bi_limits(panel, x_channel, c("c_min", "c_max"), x_lims)

  colnames(cells3)[1:2] <- c("value", "value2")

  ## Prepare data ====
  cells4 <- cells3
  for (ax in 1:2) {
    ax_pm <- margin_process[ax]
    if (ax == 1) {
      ax_lims <- x_lims ; ax_bins <- x_bins ; ax_labl <- "value"
    } else {
      ax_lims <- y_lims ; ax_bins <- y_bins ; ax_labl <- "value2"
    }
    if (ax_pm %in% c("nop", "clip", "stack")) {
      # No-Operation or Clip or Stack
      cells4[, ax_labl] <- process_margin_values(
        cells4[, ax_labl], ax_lims[1], ax_lims[2],
        z_bins = ax_bins, process = ax_pm, neg_rand = neg_rand)
      cells4 <- cells4[ !is.na(cells4[, ax_labl]), ]
      if (!is.na(neg_rand)) {
        if (ax == 1) x_lims[1] <- x_lims[1] + neg_rand
        if (ax == 2) y_lims[1] <- y_lims[1] + neg_rand
      }
    } else if (ax_pm == "cliplo_stackhi") {
      if (!is.na(neg_rand))
        warning("neg_rand is ignored for 'cliplo_stackhi'")
      # stack first
      cells4[, ax_labl] <- process_margin_values(
        cells4[, ax_labl], ax_lims[1], ax_lims[2],
        z_bins = ax_bins, process = "stack", neg_rand = NA)
      cells4 <- cells4[ !is.na(cells4[, ax_labl]), ]
      # clip then; the upper limit is increased to avoid clipping
      cells4[, ax_labl] <- process_margin_values(
        cells4[, ax_labl], ax_lims[1], ax_lims[2] + 1,
        z_bins = ax_bins, process = "clip", neg_rand = NA)
      cells4 <- cells4[ !is.na(cells4[, ax_labl]), ]
    }
  }
  if (nrow(cells4) == 0)
    stop("No cell left within the limits of the channels.", call. = FALSE)

  x_breaks <- seq(x_lims[1], x_lims[2], len = x_bins + 1)
  y_breaks <- seq(y_lims[1], y_lims[2], len = y_bins + 1)

  ## Density plot ====
  p_density <- ggplot(cells4, aes(x = value, color = combo)) +
    geom_density(bw = 0.1, aes(y = after_stat(density)), key_glyph = "path",
                 linewidth = 1) +
    scale_y_continuous(n.breaks = 3, transform = .transform_asinh_cof(cof = .3)) +
    coord_cartesian(xlim = x_lims) +
    theme_minimal() +
    theme(
      axis.ticks.x = element_blank(),
      axis.ticks.y = element_blank(),
      strip.text.y = element_text(angle = 0),
      legend.position = "right",
      legend.text = element_text(size = 7),
      legend.title = element_text(size = 8, face = "bold"),
      legend.key.size = unit(0.3, "cm"),
      legend.spacing.y = unit(0.05, "cm")
    ) +
    labs(x = x_channel) +
    guides(color = guide_legend(override.aes = list(linewidth = 1.5), ncol = 1))

  ## Lane view ====
  r_breaks <- seq(-0.5, 0.5, length.out = 21)
  if (color_by_x) {
    p_lane <- ggplot(cells4, aes(x = value, y = rand)) +
      scale_y_continuous(limits = c(-0.5, 0.5), breaks = 0) +
      stat_summary_2d(
        aes(z = value), fun = mean,
        breaks = list(x = x_breaks, y = r_breaks)
      ) +
      scale_fill_viridis_c(
        option = opt_inty_colormap, limits = c_lims, oob = scales::squish)
  } else {
    p_lane <- ggplot(cells4, aes(x = value, y = rand)) +
      scale_y_continuous(limits = c(-0.5, 0.5), breaks = 0) +
      geom_bin_2d(
        aes(fill = after_stat(ndensity)),
        breaks = list(x = x_breaks, y = r_breaks)
      ) +
      scale_fill_viridis_c(option = opt_dens_colormap)
  }
  p_lane <- p_lane +
    coord_cartesian(xlim = x_lims) +
    facet_grid(combo ~ ., switch = "y") +
    theme_minimal() +
    labs(x = x_channel) +
    theme(
      axis.title.y = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      strip.placement = "outside",
      strip.background = element_blank(),
      strip.text.y.left = element_text(angle = 0))
  n_lanes <- length(unique(cells4$combo))
  p_lane <- p_lane + if (n_lanes > 15) {
    theme(
      legend.position = "none",
      plot.margin = margin(t = 5.5, r = 120, b = 5.5, l = 5.5, unit = "pt")
    )
  } else {
    theme(
      legend.position = "right",
      plot.margin = margin(t = 5.5, r = 5.5, b = 5.5, l = 5.5, unit = "pt")
    )
  }

  ## Heat strip ====
  strip_df <- data.frame(x = seq(x_lims[1], x_lims[2], length.out = 200))
  strip_width <- (x_lims[2] - x_lims[1]) / (nrow(strip_df) - 1)
  p_strip <- ggplot(strip_df, aes(x = x, y = 0, width = strip_width, fill = x)) +
    geom_tile() +
    scale_fill_viridis_c(
      option = opt_inty_colormap, limits = c_lims,
      oob = scales::squish  # out-of-bounds values get the min/max colors
    ) +
    theme_minimal() +
    labs(x = x_channel) +
    theme(
      legend.position = "none",
      axis.title.y = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      panel.grid.major.y = element_blank(),
      panel.grid.minor.y = element_blank()
    )

  ## 2D plot ====
  # TODO: apply intensity color scale to 2D plot
  p_main <- ggplot(cells4, aes(x = value, y = value2)) +
    geom_bin2d(
      mapping = aes(fill = after_stat(ndensity)),
      breaks = list(x = x_breaks, y = y_breaks)) +
    scale_fill_viridis_c(option = opt_dens_colormap) +
    theme_minimal() +
    labs(x = x_channel, y = y_channel)

  ## Combine ====
  # heights in inches, relative to the total: density, strip, lanes
  h_total <- 4.4 + 0.4 + 0.4 * n_lanes
  h_density <- 4.4 / h_total
  h_strip <- 0.4 / h_total
  h_lane <- 0.4 * n_lanes / h_total
  h_spc <- max(0, 1 - (h_density + h_strip + h_lane))

  # Column 1: shared intensity x-axis
  col1 <- (p_density / p_strip / p_lane / NULL) +
    plot_layout(heights = c(h_density, h_strip, h_lane, h_spc))
  # Column 2: the 2D view over its heat strip
  col2 <- (p_main / p_strip / NULL / NULL) +
    plot_layout(heights = c(h_density, h_strip, 0, 1 - (h_density + h_strip)))
  (col1 | col2) +
    plot_layout(widths = c(1, 1)) &
    scale_x_continuous(limits = x_lims, expand = c(0, 0))
}
