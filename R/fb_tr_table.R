# Transformations of the channels as a table: what an interactive editor shows,
# changes and gives back. One row per channel: method and parameters.
#
# The methods are listed once, in .tr_methods. To add a method (logicle is
# planned), add an entry:
#   params  checks and cleans the main parameter (stored in `transf_params`);
#   extras  the other parameters, named, with their default value (stored in the
#           panel column `transf_<name>`, for instance `transf_offset`);
#   make    returns the direct and reverse functions.
# Nothing else changes.
#
# The display limits of a channel (x_min, x_max, c_min, c_max, in transformed
# units) are not part of the transformation: they are kept in the same panel,
# in columns of the same names, for the plots and the displays that follow.

.tr_methods <- list(
  none = list(
    params = function(params) NA_real_,
    extras = list(),
    make = function(params, extras) {
      list(direct = function(x) x, reverse = function(x) x)
    }
  ),
  asinh = list(
    params = function(params) {
      p <- suppressWarnings(as.numeric(params))
      if (length(p) != 1 || !is.finite(p) || p <= 0)
        stop("the cofactor of asinh must be a number above 0", call. = FALSE)
      p
    },
    # asinh((x - offset) / cofactor): the offset moves a negative peak to 0
    extras = list(offset = 0),
    make = function(params, extras) {
      cofactor <- as.numeric(params)
      offset <- extras$offset
      list(
        direct = function(x) asinh((x - offset) / cofactor),
        reverse = function(x) sinh(x) * cofactor + offset
      )
    }
  )
)

# the display limits kept in the panel
.tr_limit_cols <- c("x_min", "x_max", "c_min", "c_max")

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

# The extra parameters of a method: the default for what is not given (or NA),
# an error for a name the method does not have or a value that is not a finite
# number.
.tr_extras <- function(entry, given = list()) {
  unknown <- setdiff(names(given), names(entry$extras))
  if (length(unknown))
    stop("unknown parameter(s) for this method: ",
         paste(unknown, collapse = ", "), call. = FALSE)
  out <- entry$extras
  for (nm in names(given)) {
    v <- suppressWarnings(as.numeric(given[[nm]]))
    if (length(v) != 1 || is.na(v)) next
    if (!is.finite(v))
      stop("the ", nm, " must be a finite number", call. = FALSE)
    out[[nm]] <- v
  }
  out
}

# the value of an extra parameter in the panel, for a row (NA when not set)
.tr_panel_extra <- function(panel, name, row) {
  col <- paste0("transf_", name)
  if (col %in% colnames(panel))
    suppressWarnings(as.numeric(panel[[col]][row])) else NA_real_
}


#' @title tr_apply
#'
#' @description Transform (or back-transform) values with a method of the
#'   panel, for instance to preview a cofactor.
#'
#' @param x numeric vector.
#' @param method string, see \code{\link{fb_tr_methods}}.
#' @param params the main parameter of the method: the cofactor for
#'   \code{"asinh"}, ignored for \code{"none"}.
#' @param reverse logical, apply the reverse transformation.
#' @param ... the other parameters of the method, named: \code{offset} for
#'   \code{"asinh"} (default 0), which gives \code{asinh((x - offset) /
#'   cofactor)}.
#'
#' @return a numeric vector of the same length.
#' @export
tr_apply <- function(
    x,
    method,
    params = NA,
    reverse = FALSE,
    ...
) {
  entry <- .tr_method(method)
  funcs <- entry$make(entry$params(params), .tr_extras(entry, list(...)))
  if (isTRUE(reverse)) funcs$reverse(x) else funcs$direct(x)
}


#' @title fb_tr_get_table
#'
#' @description The transformation of each channel of the panel, as a table.
#'
#' @param fb a flowBunch.
#' @param markers_only logical, keep only the channels that are markers (no
#'   scatter, time...). Otherwise all the channels of the panel.
#' @param limits logical, add the display limits (\code{x_min}, \code{x_max},
#'   \code{c_min}, \code{c_max}, in transformed units; \code{NA}: no limit).
#'
#' @return a data frame with the columns \code{channel} (FCS column name),
#'   \code{antigen}, \code{method} (\code{"none"} when no transformation is set),
#'   \code{params} (numeric: the cofactor, \code{NA} for \code{"none"}) and
#'   \code{offset} (numeric: 0 when not set, \code{NA} for \code{"none"}).
#' @importFrom checkmate assertClass assertFlag
#' @export
fb_tr_get_table <- function(
    fb,
    markers_only = TRUE,
    limits = FALSE
) {
  assertClass(fb, "flowBunch")
  assertFlag(markers_only)
  assertFlag(limits)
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
  out <- data.frame(
    channel = as.character(panel$fcs_colname)[rows],
    antigen = as.character(panel$antigen)[rows],
    method = method[rows], params = params[rows],
    stringsAsFactors = FALSE
  )
  # the other parameters: the value of the panel, else the default of the
  # method, NA for a method that does not have it
  extra_names <- unique(unlist(lapply(.tr_methods, function(m) names(m$extras))))
  for (nm in extra_names) {
    out[[nm]] <- vapply(seq_along(rows), function(k) {
      defaults <- .tr_methods[[out$method[k]]]$extras
      if (!nm %in% names(defaults)) return(NA_real_)
      v <- .tr_panel_extra(panel, nm, rows[k])
      if (is.na(v)) defaults[[nm]] else v
    }, 0)
  }
  if (limits) {
    for (col in .tr_limit_cols) {
      out[[col]] <- if (col %in% colnames(panel))
        suppressWarnings(as.numeric(panel[[col]]))[rows] else NA_real_
    }
  }
  out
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
#'   number above 0. Optional columns:
#'   \itemize{
#'     \item \code{offset}: the offset of \code{"asinh"}. \code{NA} is 0. When
#'       the column is not given, the offset the channel has is kept.
#'     \item \code{x_min}, \code{x_max}, \code{c_min}, \code{c_max}: the display
#'       limits, in transformed units (\code{NA}: no limit). When a column is
#'       not given, the limits of the panel are not touched. A minimum must be
#'       below its maximum.
#'   }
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
  rows <- match(channel, fb@panel$fcs_colname)

  # check everything before changing anything
  clean <- lapply(seq_along(channel), function(i) {
    tryCatch({
      method <- as.character(table$method[i])
      entry <- .tr_method(method)
      given <- list()
      for (nm in names(entry$extras)) {
        given[[nm]] <- if (nm %in% colnames(table)) table[[nm]][i] else
          .tr_panel_extra(fb@panel, nm, rows[i])          # keep what it has
      }
      list(method = method, params = entry$params(table$params[i]),
           extras = .tr_extras(entry, given))
    }, error = function(e) stop(channel[i], ": ", conditionMessage(e), call. = FALSE))
  })
  limit_cols <- intersect(.tr_limit_cols, colnames(table))
  limits <- lapply(stats::setNames(limit_cols, limit_cols), function(col) {
    v <- suppressWarnings(as.numeric(table[[col]]))
    bad <- is.na(v) & !is.na(table[[col]])
    if (any(bad) || any(is.infinite(v)))
      stop(col, ": a limit must be a finite number, or NA for none (",
           paste(channel[bad | is.infinite(v)], collapse = ", "), ")", call. = FALSE)
    v
  })
  for (pair in list(c("x_min", "x_max"), c("c_min", "c_max"))) {
    lo <- if (pair[1] %in% limit_cols) limits[[pair[1]]] else
      suppressWarnings(as.numeric(fb@panel[[pair[1]]]))[rows]
    hi <- if (pair[2] %in% limit_cols) limits[[pair[2]]] else
      suppressWarnings(as.numeric(fb@panel[[pair[2]]]))[rows]
    if (length(lo) == length(rows) && length(hi) == length(rows)) {
      wrong <- which(!is.na(lo) & !is.na(hi) & lo >= hi)
      if (length(wrong))
        stop(pair[1], " must be below ", pair[2], ": ",
             paste(channel[wrong], collapse = ", "), call. = FALSE)
    }
  }

  # write
  if (!all(c("transf_method", "transf_params") %in% colnames(fb@panel))) {
    fb@panel$transf_method <- NA_character_
    fb@panel$transf_params <- NA_real_
  }
  fb@panel$transf_method <- as.character(fb@panel$transf_method)
  fb@panel$transf_params <- suppressWarnings(as.numeric(fb@panel$transf_params))
  fb@panel$transf_method[rows] <- vapply(clean, `[[`, "", "method")
  fb@panel$transf_params[rows] <- vapply(clean, `[[`, 0, "params")
  extra_names <- unique(unlist(lapply(.tr_methods, function(m) names(m$extras))))
  for (nm in extra_names) {
    col <- paste0("transf_", nm)
    if (!col %in% colnames(fb@panel)) fb@panel[[col]] <- NA_real_
    fb@panel[[col]] <- suppressWarnings(as.numeric(fb@panel[[col]]))
    fb@panel[[col]][rows] <- vapply(clean, function(cl) {
      if (nm %in% names(cl$extras)) cl$extras[[nm]] else NA_real_
    }, 0)
  }
  for (col in limit_cols) {
    if (!col %in% colnames(fb@panel)) fb@panel[[col]] <- NA_real_
    fb@panel[[col]] <- suppressWarnings(as.numeric(fb@panel[[col]]))
    fb@panel[[col]][rows] <- limits[[col]]
  }
  fb <- fb_tr_update_from_panel(fb, channel)

  describe <- vapply(clean, function(cl) {
    text <- cl$method
    if (!is.na(cl$params)) text <- paste(text, cl$params)
    off <- cl$extras$offset
    if (!is.null(off) && off != 0) text <- paste0(text, " offset ", off)
    text
  }, "")
  fb@histo[[length(fb@histo) + 1]] <- paste0(
    Sys.time(), " Transformations set for ", length(channel), " channel(s): ",
    paste(channel, describe, collapse = ", "),
    if (length(limit_cols)) paste0("; limits: ", paste(limit_cols, collapse = ", "))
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
