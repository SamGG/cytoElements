# Transformations of the channels as a table: what an interactive editor shows,
# changes and gives back. One row per channel: method and parameters.
#
# The methods are listed once, in .tr_methods. To add a method (logicle is
# planned), add an entry: `params` checks and cleans the parameters, `make`
# returns the direct and reverse functions. Nothing else changes.

.tr_methods <- list(
  none = list(
    params = function(params) NA_real_,
    make = function(params) list(direct = function(x) x, reverse = function(x) x)
  ),
  asinh = list(
    params = function(params) {
      p <- suppressWarnings(as.numeric(params))
      if (length(p) != 1 || !is.finite(p) || p <= 0)
        stop("the cofactor of asinh must be a number above 0", call. = FALSE)
      p
    },
    make = function(params) {
      cofactor <- as.numeric(params)
      list(
        direct = function(x) asinh(x / cofactor),
        reverse = function(x) sinh(x) * cofactor
      )
    }
  )
)

#' @title fb_tr_methods
#'
#' @description The names of the transformation methods that can be set in the
#'   panel of a flowBunch.
#'
#' @return a character vector.
#' @export
fb_tr_methods <- function() names(.tr_methods)

# the entry of a method, or an error that lists the methods
.tr_method <- function(method) {
  if (!is.character(method) || length(method) != 1 || is.na(method) ||
        is.null(.tr_methods[[method]]))
    stop("Transformation method '", paste(method, collapse = ", "),
         "' is not implemented. Available: ",
         paste(names(.tr_methods), collapse = ", "), call. = FALSE)
  .tr_methods[[method]]
}


#' @title tr_apply
#'
#' @description Transform (or back-transform) values with a method of the
#'   panel, for instance to preview a cofactor.
#'
#' @param x numeric vector.
#' @param method string, see \code{\link{fb_tr_methods}}.
#' @param params the parameters of the method: the cofactor for
#'   \code{"asinh"}, ignored for \code{"none"}.
#' @param reverse logical, apply the reverse transformation.
#'
#' @return a numeric vector of the same length.
#' @export
tr_apply <- function(
    x,
    method,
    params = NA,
    reverse = FALSE
) {
  entry <- .tr_method(method)
  funcs <- entry$make(entry$params(params))
  if (isTRUE(reverse)) funcs$reverse(x) else funcs$direct(x)
}


#' @title fb_tr_get_table
#'
#' @description The transformation of each channel of the panel, as a table.
#'
#' @param fb a flowBunch.
#' @param markers_only logical, keep only the channels that are markers (no
#'   scatter, time...). Otherwise all the channels of the panel.
#'
#' @return a data frame with the columns \code{channel} (FCS column name),
#'   \code{antigen}, \code{method} (\code{"none"} when no transformation is set)
#'   and \code{params} (numeric: the cofactor, \code{NA} for \code{"none"}).
#' @importFrom checkmate assertClass assertFlag
#' @export
fb_tr_get_table <- function(
    fb,
    markers_only = TRUE
) {
  assertClass(fb, "flowBunch")
  assertFlag(markers_only)
  panel <- fb@panel
  rows <- if (markers_only) which_is_marker(as.character(panel$antigen)) else
    seq_len(nrow(panel))
  method <- if ("transf_method" %in% colnames(panel))
    as.character(panel$transf_method) else rep(NA_character_, nrow(panel))
  params <- if ("transf_params" %in% colnames(panel))
    suppressWarnings(as.numeric(panel$transf_params)) else
      rep(NA_real_, nrow(panel))
  method[is.na(method)] <- "none"
  params[method == "none"] <- NA_real_
  data.frame(
    channel = as.character(panel$fcs_colname)[rows],
    antigen = as.character(panel$antigen)[rows],
    method = method[rows], params = params[rows],
    stringsAsFactors = FALSE
  )
}


#' @title fb_tr_set_table
#'
#' @description Set the transformation of the listed channels of the panel and
#'   build their functions. The other channels are left as they are. The
#'   channels are matched by their exact FCS column name.
#'
#' @param fb a flowBunch.
#' @param table a data frame with the columns \code{channel}, \code{method}
#'   and \code{params} (see \code{\link{fb_tr_get_table}}). A cofactor must be a
#'   number above 0.
#'
#' @return the flowBunch, with a line added to its history.
#' @importFrom checkmate assertClass assertDataFrame
#' @export
fb_tr_set_table <- function(
    fb,
    table
) {
  assertClass(fb, "flowBunch")
  assertDataFrame(table)
  absent <- setdiff(c("channel", "method", "params"), colnames(table))
  if (length(absent))
    stop("The table lacks the column(s): ", paste(absent, collapse = ", "),
         call. = FALSE)
  channel <- as.character(table$channel)
  if (anyNA(channel) || anyDuplicated(channel))
    stop("Each channel must be given once: ",
         paste(unique(channel[duplicated(channel)]), collapse = ", "),
         call. = FALSE)
  unknown <- setdiff(channel, fb@panel$fcs_colname)
  if (length(unknown))
    stop("Not in the panel (FCS column names): ",
         paste(unknown, collapse = ", "), call. = FALSE)
  # check everything before changing anything
  clean <- lapply(seq_along(channel), function(i) {
    method <- as.character(table$method[i])
    tryCatch(
      list(method = method, params = .tr_method(method)$params(table$params[i])),
      error = function(e)
        stop(channel[i], ": ", conditionMessage(e), call. = FALSE)
    )
  })
  if (!all(c("transf_method", "transf_params") %in% colnames(fb@panel))) {
    fb@panel$transf_method <- NA_character_
    fb@panel$transf_params <- NA_real_
  }
  fb@panel$transf_method <- as.character(fb@panel$transf_method)
  fb@panel$transf_params <- suppressWarnings(as.numeric(fb@panel$transf_params))
  rows <- match(channel, fb@panel$fcs_colname)
  fb@panel$transf_method[rows] <- vapply(clean, `[[`, "", "method")
  fb@panel$transf_params[rows] <- vapply(clean, `[[`, 0, "params")
  fb <- fb_tr_update_from_panel(fb, channel)
  fb@histo[[length(fb@histo) + 1]] <- paste0(
    Sys.time(), " Transformations set for ", length(channel), " channel(s): ",
    paste0(channel, " ", vapply(clean, `[[`, "", "method"),
           ifelse(is.na(vapply(clean, `[[`, 0, "params")), "",
                  paste0(" ", vapply(clean, `[[`, 0, "params"))),
           collapse = ", ")
  )
  fb
}


#' @title tr_suggest_cofactor
#'
#' @description A starting point for the cofactor of an asinh transformation,
#'   from the negative values of a channel. A negative value comes from the
#'   spread of the population that does not carry the marker, around 0: the
#'   cofactor is \code{width} times the root mean square of the negative
#'   values, rounded to 3 significant digits. It is only a suggestion: look at
#'   the transformed channel and adjust.
#'
#' @param x numeric vector, the compensated (not transformed) values of a
#'   channel.
#' @param width number above 0, the multiple of the spread of the negatives.
#' @param min_negative integer, the least number of negative values needed.
#' @param default value returned when there are not enough negative values.
#'
#' @return a number, or \code{default}.
#' @export
tr_suggest_cofactor <- function(
    x,
    width = 2,
    min_negative = 50L,
    default = NA_real_
) {
  stopifnot(is.numeric(x), is.numeric(width), length(width) == 1, width > 0)
  negatives <- x[is.finite(x) & x < 0]
  if (length(negatives) < min_negative) return(default)
  spread <- sqrt(mean(negatives^2))
  if (!is.finite(spread) || spread <= 0) return(default)
  signif(width * spread, 3)
}


#' @title fb_tr_suggest_cofactors
#'
#' @description Suggest a cofactor for each marker channel, from the cells
#'   loaded in the flowBunch (see \code{\link{tr_suggest_cofactor}}).
#'
#' @param fb a flowBunch with loaded cells (\code{\link{fb_load_cells}}).
#' @param channels FCS column names. By default the marker channels.
#' @param ... passed to \code{\link{tr_suggest_cofactor}}.
#'
#' @return a named numeric vector (names: the channels), \code{NA} where there
#'   was nothing to suggest.
#' @importFrom checkmate assertClass
#' @export
fb_tr_suggest_cofactors <- function(
    fb,
    channels = NULL,
    ...
) {
  assertClass(fb, "flowBunch")
  if (is.null(fb@exprs) || nrow(fb@exprs) == 0)
    stop("No cells loaded in the flowBunch: use fb_load_cells first.",
         call. = FALSE)
  if (is.null(channels)) channels <- fb_tr_get_table(fb)$channel
  absent <- setdiff(channels, colnames(fb@exprs))
  if (length(absent))
    stop("Channel(s) not in the loaded cells: ",
         paste(absent, collapse = ", "), call. = FALSE)
  vapply(stats::setNames(channels, channels),
         function(ch) tr_suggest_cofactor(fb@exprs[[ch]], ...), 0)
}
