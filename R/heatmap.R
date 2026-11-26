#' Quick heatmap
#'
#' Quick heatmap
#'
#' @param mat numeric matrix of the values to be plotted.
# @param Rowv determines if and how the row dendrogram should be computed and reordered. See
#   \link[stats]{heatmap}.
# @param Colv determines if and how the column dendrogram should be computed and reordered. See
#   \link[stats]{heatmap}.
#' @param scale character indicating if the values should be processed in either the row direction
#'   or the column direction, or globally, or none. The default is "col".
#' @param scaling character indicating the scaling strategy. Rather than classical "centered and
#'   scaled", here you could select "qminmax" in which the value at the lower quantile is scaled to
#'   0 and the value at the upper quantile is scaled to 1. The "qmax" strategy considers zero as a
#'   pivot and only scales the upper quantile to 1. Both quantile strategies are followed by a
#'   scaling such that 0 is scaled to the lower zlim, and 1 to the upper zlim. Finally, whatever
#'   the scaling is (even "none"), a clipping is applied.
#' @param qlim vector of two quantiles
#' @param zlim the minimum and maximum z values for which colors should be plotted. See
#'   \link[graphics]{image}.
#' @param cexRow \link[stats]{heatmap}
#' @param cexCol \link[stats]{heatmap}
#' @param col \link[stats]{heatmap}
#' @param revC \link[stats]{heatmap}
#' @param ... other arguments for \link[stats]{heatmap} or \link[graphics]{image}.
#'
#' @examples
#' data("iris")
#' vis_heatmap(iris[,-5], RowSideColors = palette()[iris[,5]])
#'
#' @export
#' @importFrom stats quantile
vis_heatmap <- function(
  mat,
  scale = c("none", "col", "row", "global"),
  scaling = c("none", "qmax", "qminmax"),
  qlim = c(0.40, 0.99),
  zlim = c(-1 ,6),
  cexRow, cexCol,
  col,
  revC = TRUE,
  ...)
{
  if (missing(mat)) stop("A matrix is needed.")
  if (is.data.frame(mat)) mat <- as.matrix(mat)
  scale <- match.arg(scale)
  scaling <- match.arg(scaling)
  if (scaling == "none") {
    post_fun <- scaling_fun <- function(x) { x }
  } else if (scaling == "qmax") {
    scaling_fun <- function(x) {
      min_max <- quantile(x, probs = qlim)
      (x - 0) / (min_max[2] - 0)  # zero stays 0, quantile max goes at 1
    }
    post_fun <- function(x) {
      x * (zlim[2] - 0) + 0  # zero stays 0, quantile max goes at zlim max
    }
  } else if (scaling == "qminmax") {
    scaling_fun <- function(x) {
      min_max <- quantile(x, probs = qlim)
      (x - min_max[1]) / (min_max[2] - min_max[1])  # qmin at 0, qmax at 1
    }
    post_fun <- function(x) {
      x * (zlim[2] - zlim[1]) + zlim[1]  # 0 at zlimt_min, 1 at zlim_max
    }
  }
  # scaling
  if (scale == "global") {
    mat <- scaling_fun(mat)
  } else if (scale == "col") {
    mat <- apply(mat, 2, scaling_fun)
  } else if (scale == "row") {
    mat <- apply(mat, 1, scaling_fun)
  }
  # assign zlim to limits
  mat <- post_fun(mat)
  # clip below and above zlim
  if (!any(is.na(zlim))) {
    mat[ mat < zlim[1] ] <- zlim[1]
    mat[ mat > zlim[2] ] <- zlim[2]
  }
  if (missing(cexCol)) cexCol <- min(0.2 + 1/log10(ncol(mat)), 1)
  if (missing(cexRow)) cexRow <- min(0.2 + 1/log10(nrow(mat)), 1)
  if (missing(col)) {
    col <- getOption("cytoElements.color_palette_gradient")
    if (is.null(col)) col <- color_palette("BuYlRd2")
    if (length(col) < 16) col <- grDevices::colorRampPalette(col)(32)
  }
  stats::heatmap(mat, scale = "none", zlim = zlim,
                 cexRow = cexRow, cexCol = cexCol, revC = revC,
                 col = col, ...)
}


#' Quick heatmap
#'
#' Quick heatmap
#'
#' @param mat numeric matrix of the values to be plotted.
#' @param ... other arguments for \link{vis_heatmap}.
#'
#' @export
vis_heatmap_nodendro <- function(mat, ...)
{
  vis_heatmap(mat, Rowv = NA, Colv = NA, ...)
}

