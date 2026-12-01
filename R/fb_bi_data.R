#' Add a group to the pheno table, and filter it
#'
#' @description Build a \code{combo} column that tells the group of each file,
#'   from one or two pheno columns, and keep the files whose value of a column
#'   is in a list.
#'
#' @param x a flowBunch, or its pheno table.
#' @param group1_col,group2_col names of the pheno columns that make the group
#'   (empty or NULL: not used). With none, the group is \code{"All"}.
#' @param filter_col name of the pheno column used to filter the files (empty
#'   or NULL: no filter).
#' @param filter_vals the values of \code{filter_col} to keep (NULL: all).
#' @param interaction logical, with two columns: all the combinations
#'   (\code{interaction}), or only the ones that exist, joined with "_".
#'
#' @return the pheno table of the files kept, with the factor \code{combo}.
#' @importFrom checkmate assertFlag
#' @export
fb_filter_pheno <- function(
    x,
    group1_col = "",
    group2_col = "",
    filter_col = "",
    filter_vals = NULL,
    interaction = FALSE
) {
  pheno <- if (inherits(x, "flowBunch")) x@pheno else x
  if (!is.data.frame(pheno))
    stop("x must be a flowBunch or a pheno table.", call. = FALSE)
  assertFlag(interaction)
  or_empty <- function(v) if (is.null(v) || length(v) == 0 || is.na(v[[1]])) "" else v[[1]]
  g1 <- or_empty(group1_col)
  g2 <- or_empty(group2_col)
  fc <- or_empty(filter_col)
  absent <- setdiff(c(g1, g2, fc)[nzchar(c(g1, g2, fc))], colnames(pheno))
  if (length(absent))
    stop("Not in the pheno table: ", paste(absent, collapse = ", "), call. = FALSE)

  # the group of each file, as a factor (numbers keep their order)
  as_group <- function(v) {
    if (is.factor(v)) return(droplevels(v))
    if (is.numeric(v)) return(factor(v, levels = sort(unique(v))))
    factor(as.character(v))
  }
  pheno$combo <-
    if (nzchar(g1) && nzchar(g2) && interaction) {
      base::interaction(as_group(pheno[[g1]]), as_group(pheno[[g2]]), drop = TRUE)
    } else if (nzchar(g1) && nzchar(g2)) {
      factor(paste(pheno[[g1]], pheno[[g2]], sep = "_"))
    } else if (nzchar(g1)) {
      as_group(pheno[[g1]])
    } else if (nzchar(g2)) {
      as_group(pheno[[g2]])
    } else {
      factor(rep("All", nrow(pheno)))
    }

  keep <- seq_len(nrow(pheno))
  if (nzchar(fc) && length(filter_vals) > 0L)
    keep <- which(as.character(pheno[[fc]]) %in% as.character(filter_vals))
  out <- pheno[keep, , drop = FALSE]
  out$combo <- droplevels(out$combo)
  out
}


# the transformation of one row of fb_tr_get_table(), applied to values
.tr_apply_row <- function(x, row) {
  entry <- .tr_method(row$method)
  extras <- lapply(stats::setNames(names(entry$extras), names(entry$extras)),
                   function(nm) row[[nm]])
  do.call(tr_apply, c(list(x, row$method, row$params), extras))
}


#' Transformed cells of two channels, with their group
#'
#' @description The data of \code{\link{fb_bi_plot}}: the cells loaded in a
#'   flowBunch, restricted to the files of a pheno table, with the two channels
#'   transformed as set in the panel, a random value for the lane view, and the
#'   group of each cell.
#'
#' @param fb a flowBunch with loaded, not transformed cells
#'   (\code{\link{fb_load_cells}}).
#' @param pheno a pheno table with \code{file_no} and \code{combo}, as made by
#'   \code{\link{fb_filter_pheno}}. The cells of the other files are dropped.
#' @param x_channel,y_channel FCS column names of two different channels.
#' @param seed seed for the random value. If NA, no seed is set.
#'
#' @return a data frame with the columns \code{x_channel}, \code{y_channel}
#'   (transformed values), \code{rand} (between -0.5 and 0.5), \code{combo} and
#'   \code{file_no}.
#' @importFrom checkmate assertClass assertString
#' @export
fb_bi_cells <- function(
    fb,
    pheno,
    x_channel,
    y_channel,
    seed = NA
) {
  assertClass(fb, "flowBunch")
  assertString(x_channel)
  assertString(y_channel)
  if (identical(x_channel, y_channel))
    stop("The X and Y channels must be different.", call. = FALSE)
  if (is.null(fb@exprs) || nrow(fb@exprs) == 0)
    stop("No cells loaded in the flowBunch: use fb_load_cells first.", call. = FALSE)
  if (isTRUE(fb@options$transformed))
    stop("The cells are already transformed.", call. = FALSE)
  absent <- setdiff(c(x_channel, y_channel, "file_no"), colnames(fb@exprs))
  if (length(absent))
    stop("Not in the loaded cells: ", paste(absent, collapse = ", "), call. = FALSE)
  if (!all(c("file_no", "combo") %in% colnames(pheno)))
    stop("pheno needs the columns file_no and combo (see fb_filter_pheno).",
         call. = FALSE)

  # the transformation of each channel, as set in the panel
  tab <- fb_tr_get_table(fb, markers_only = FALSE)
  value <- function(ch) {
    row <- tab[match(ch, tab$channel), ]
    if (nrow(row) == 0 || is.na(row$channel))
      stop("Channel not in the panel: ", ch, call. = FALSE)
    .tr_apply_row(fb@exprs[[ch]], row)
  }
  at <- match(fb@exprs$file_no, pheno$file_no)
  keep <- which(!is.na(at))
  if (length(keep) == 0)
    stop("None of the loaded cells is in the files of pheno.", call. = FALSE)

  out <- data.frame(value(x_channel)[keep], value(y_channel)[keep])
  colnames(out) <- c(x_channel, y_channel)
  draw <- function() asin(stats::runif(length(keep), -1, 1)) / pi
  out$rand <- if (is.na(seed)) draw() else withr::with_seed(seed, draw())
  out$combo <- pheno$combo[at[keep]]
  out$file_no <- fb@exprs$file_no[keep]
  out
}
