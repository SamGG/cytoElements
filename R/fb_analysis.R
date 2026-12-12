# The results of an analysis held by the cells of a flowBunch: dimension
# reductions and clusterings. Their values are channels of the cells (slot
# exprs); the slot analysis describes them, one row per channel, with where
# they come from; the labels of the clusters are in the dictionary (slot label).

# the columns of the slot analysis (one row per channel) and of the slot
# analysis_info (one row per analysis), in their order
.analysis_columns <- c("fcs_colname", "name", "type", "axis")
.analysis_info_columns <- c(
  "name", "type", "step_id", "source", "method", "params", "markers",
  "created_at", "model", "nn"
)

# the folder of the files of the analyses (models, neighbors), beside the
# cells: <name>-models/
FB_MODELS_FMT <- "%s-models"

# the empty descriptions (the prototypes of the slots)
.analysis_empty <- function() {
  data.frame(
    fcs_colname = character(0), name = character(0), type = character(0),
    axis = integer(0), stringsAsFactors = FALSE
  )
}

.analysis_info_empty <- function() {
  data.frame(
    name = character(0), type = character(0), step_id = character(0),
    source = character(0), method = character(0), params = character(0),
    markers = character(0), created_at = character(0), model = character(0),
    nn = character(0), stringsAsFactors = FALSE
  )
}

# a table with the given columns, in their order, typed (missing columns are
# NA; other columns are dropped)
.normalize_table <- function(
    a,
    columns,
    empty,
    integers = character(0)
) {
  if (is.null(a) || !is.data.frame(a)) return(empty)
  a <- as.data.frame(a, stringsAsFactors = FALSE)
  n <- nrow(a)
  for (col in columns) {
    v <- if (col %in% colnames(a)) a[[col]] else rep(NA, n)
    a[[col]] <- if (col %in% integers) as.integer(v) else as.character(v)
  }
  a <- a[columns]
  rownames(a) <- NULL
  a
}

.analysis_normalize <- function(a) {
  .normalize_table(a, .analysis_columns, .analysis_empty(), "axis")
}

.analysis_info_normalize <- function(a) {
  .normalize_table(a, .analysis_info_columns, .analysis_info_empty())
}

# one value of text, or NA
.one_text <- function(x) {
  if (is.null(x) || !length(x) || is.na(x[1])) NA_character_ else
    as.character(x[1])
}

# the parameters of a method as text: a string as given, a list as JSON
.params_text <- function(params) {
  if (is.null(params) || !length(params)) return(NA_character_)
  if (is.character(params) && length(params) == 1) return(params)
  as.character(jsonlite::toJSON(params, auto_unbox = TRUE, digits = NA,
                                null = "null"))
}

# the rows describing the channels of new analyses
.analysis_rows <- function(
    fcs_colname,
    name,
    type,
    axis
) {
  .analysis_normalize(data.frame(
    fcs_colname = as.character(fcs_colname), name = as.character(name),
    type = as.character(type), axis = as.integer(axis),
    stringsAsFactors = FALSE
  ))
}

# the row describing a new analysis, with its provenance
.analysis_info_row <- function(
    name,
    type,
    step_id = NULL,
    source = NULL,
    method = NULL,
    params = NULL,
    markers = NULL
) {
  .analysis_info_normalize(data.frame(
    name = as.character(name), type = as.character(type),
    step_id = .one_text(step_id), source = .one_text(source),
    method = .one_text(method), params = .params_text(params),
    markers = if (length(markers)) paste(markers, collapse = ";") else
      NA_character_,
    created_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    stringsAsFactors = FALSE
  ))
}

# add an analysis: its channels and its row of information
.add_analysis <- function(
    fb,
    channels,
    info
) {
  fb@analysis <- rbind(fb_analysis(fb), channels)
  fb@analysis_info <- rbind(
    fb_analysis_info(fb)[!fb_analysis_info(fb)$name %in% info$name, ,
                         drop = FALSE],
    info
  )
  rownames(fb@analysis_info) <- NULL
  fb
}


#' @title fb_analysis
#'
#' @description The channels of the cells that are results of an analysis
#'   (slot analysis): one row per channel.
#'
#' @details The columns are fcs_colname (the channel of the cells, slot
#'   exprs), name (of the analysis, unique), type ("dr" for a dimension
#'   reduction, "cluster" for a clustering) and axis (1 or 2 for the two
#'   channels of a dimension reduction, NA for a clustering). Where each
#'   analysis comes from is in \code{\link{fb_analysis_info}}; the labels of
#'   the clusters are in the dictionary (slot label). Older flowBunches kept
#'   this table in \code{procs$analysis}: it is moved here when the flowBunch
#'   is read.
#'
#' @param fb flowBunch
#' @param name character, names of the analyses to keep; NULL for all.
#'
#' @return a data.frame with the columns above.
#' @importFrom checkmate assertClass assertCharacter
#' @export

fb_analysis <- function(
    fb,
    name = NULL
) {
  assertClass(fb, "flowBunch")
  assertCharacter(name, null.ok = TRUE)
  a <- .analysis_normalize(fb@analysis)
  if (!is.null(name)) a <- a[a$name %in% name, , drop = FALSE]
  rownames(a) <- NULL
  a
}


#' @title fb_analysis_info
#'
#' @description Where each analysis of a flowBunch comes from (slot
#'   analysis_info): one row per analysis of \code{\link{fb_analysis}}.
#'
#' @details The columns are:
#'   \itemize{
#'     \item name, type: as in \code{\link{fb_analysis}}.
#'     \item step_id: the ID of the step that made the analysis.
#'     \item source: "import" (\code{\link{fb_import_analysis}}), "refine"
#'       (cluster_refine), "computed" (computed in R).
#'     \item method: the method or the software.
#'     \item params: the parameters of the method, as JSON text.
#'     \item markers: the channels the analysis was computed on, separated by
#'       ";".
#'     \item created_at: when the analysis was added (ISO 8601, UTC).
#'     \item model: the file of the model (e.g. a UMAP model to project other
#'       cells), relative to the folder of the flowBunch, or NA.
#'     \item nn: the files of the nearest neighbors of the cells (indices and
#'       distances, .npy), relative to the folder, separated by ";", or NA.
#'   }
#'   The files are in the folder \code{<name>-models/} beside the cells; they
#'   are written, copied with the flowBunch, and removed with their analysis by
#'   \code{\link{fb_write}}.
#'   A value not known is NA; an analysis without information (older
#'   flowBunches) gets a row of NA.
#'
#' @param fb flowBunch
#' @param name character, names of the analyses to keep; NULL for all.
#'
#' @return a data.frame with the columns above, in the order of the analyses.
#' @importFrom checkmate assertClass assertCharacter
#' @export

fb_analysis_info <- function(
    fb,
    name = NULL
) {
  assertClass(fb, "flowBunch")
  assertCharacter(name, null.ok = TRUE)
  a <- fb_analysis(fb)
  info <- .analysis_info_normalize(fb@analysis_info)
  names <- unique(a$name)
  out <- info[match(names, info$name), , drop = FALSE]
  out$name <- names
  out$type <- a$type[match(names, a$name)]
  if (!is.null(name)) out <- out[out$name %in% name, , drop = FALSE]
  rownames(out) <- NULL
  out
}


#' @title fb_add_reduction
#'
#' @description Add a dimension reduction to the cells of a flowBunch: two
#'   channels of the cells and their rows in the slot analysis.
#'
#' @param fb a flowBunch with its cells.
#' @param coords numeric matrix or data.frame, n x 2: the coordinates of each
#'   cell (NA allowed).
#' @param name string, the name of the reduction (unique among the analyses).
#' @param channels character(2), the channels to create; by default made from
#'   the name (\code{<name>_1}, \code{<name>_2}).
#' @param step_id,source,method strings, where the reduction comes from (see
#'   \code{\link{fb_analysis_info}}); NULL for NA.
#' @param params list (saved as JSON) or string, the parameters of the method.
#' @param markers character, the channels the reduction was computed on.
#'
#' @return the flowBunch (not saved: use fb_write with write_exprs = TRUE).
#' @importFrom checkmate assertClass assertString assertCharacter
#' @export

fb_add_reduction <- function(
    fb,
    coords,
    name,
    channels = NULL,
    step_id = NULL,
    source = "computed",
    method = NULL,
    params = NULL,
    markers = NULL
) {
  assertClass(fb, "flowBunch")
  assertString(name, min.chars = 1)
  .check_new_analysis(fb, name)
  coords <- as.matrix(coords)
  if (!is.numeric(coords) || ncol(coords) != 2 ||
      nrow(coords) != nrow(fb@exprs))
    stop("The coordinates must be numbers, one row per cell (",
         nrow(fb@exprs), ") and two columns.", call. = FALSE)
  if (is.null(channels))
    channels <- make.unique(c(colnames(fb@exprs), paste0(name, "_", 1:2)),
                            sep = "_")[ncol(fb@exprs) + 1:2]
  assertCharacter(channels, len = 2, min.chars = 1, any.missing = FALSE,
                  unique = TRUE)
  .check_new_channels(fb, channels)
  for (k in 1:2) {
    v <- as.double(coords[, k])
    v[!is.finite(v)] <- NA_real_
    fb@exprs[[channels[k]]] <- v
  }
  fb <- .add_analysis(
    fb, .analysis_rows(channels, name, "dr", 1:2),
    .analysis_info_row(name, "dr", step_id, source, method, params, markers)
  )
  fb@histo <- c(fb@histo, list("add_reduction", name, channels))
  fb
}


#' @title fb_drop_analysis
#'
#' @description Remove analyses from a flowBunch: their channels of the cells,
#'   their rows in the slots analysis and analysis_info and the labels of
#'   their clusters.
#'
#' @param fb flowBunch
#' @param name character, the names of the analyses to remove.
#'
#' @return the flowBunch (not saved).
#' @importFrom checkmate assertClass assertCharacter
#' @export

fb_drop_analysis <- function(
    fb,
    name
) {
  assertClass(fb, "flowBunch")
  assertCharacter(name, min.len = 1, any.missing = FALSE)
  a <- fb_analysis(fb)
  unknown <- setdiff(name, a$name)
  if (length(unknown))
    stop("No analysis named: ", paste(unknown, collapse = ", "), ". ",
         "Analyses: ", paste(unique(a$name), collapse = ", "), call. = FALSE)
  channels <- a$fcs_colname[a$name %in% name]
  x <- fb@exprs
  if (!is.null(x)) {
    keep <- setdiff(colnames(x), channels)
    fb@exprs <- if (data.table::is.data.table(x)) x[, keep, with = FALSE] else
      if (is.matrix(x)) x[, keep, drop = FALSE] else x[keep]
  }
  info <- fb_analysis_info(fb)
  fb@analysis <- a[!a$name %in% name, , drop = FALSE]
  rownames(fb@analysis) <- NULL
  fb@analysis_info <- info[!info$name %in% name, , drop = FALSE]
  rownames(fb@analysis_info) <- NULL
  lab <- fb@label
  if (is.data.frame(lab) && nrow(lab) && "fcs_colname" %in% colnames(lab)) {
    lab <- lab[!lab$fcs_colname %in% channels, , drop = FALSE]
    rownames(lab) <- NULL
    fb@label <- lab
  }
  fb@histo <- c(fb@histo, list("drop_analysis", name))
  fb
}


# a new analysis needs cells and a name not used yet
.check_new_analysis <- function(
    fb,
    name
) {
  if (is.null(fb@exprs) || !nrow(fb@exprs))
    stop("The flowBunch holds no cells.", call. = FALSE)
  if (name %in% fb_analysis(fb)$name)
    stop("An analysis is already named '", name, "'.", call. = FALSE)
}

# new channels must not be in the cells already
.check_new_channels <- function(
    fb,
    channels
) {
  used <- intersect(channels, colnames(fb@exprs))
  if (length(used))
    stop("The cells already have a channel '", used[1], "'.", call. = FALSE)
}


# A flowBunch read from a file of an older version: an object saved before
# the slots analysis and analysis_info is rebuilt with them, procs$analysis is
# moved into the slot analysis, and provenance columns found in the slot
# analysis (development versions) are moved to analysis_info.
.fb_upgrade <- function(
    fb
) {
  new_slots <- c("analysis", "analysis_info")
  if (!all(vapply(new_slots, methods::.hasSlot, logical(1), object = fb))) {
    upgraded <- methods::new("flowBunch")
    for (s in methods::slotNames("flowBunch")) {
      if (methods::.hasSlot(fb, s))
        methods::slot(upgraded, s, check = FALSE) <- methods::slot(fb, s)
    }
    fb <- upgraded
  }
  old <- if (is.list(fb@procs)) fb@procs$analysis
  if (!is.null(old)) {
    if (!nrow(fb@analysis)) fb@analysis <- as.data.frame(old)
    fb@procs$analysis <- NULL
  }
  a <- fb@analysis
  extra <- intersect(setdiff(.analysis_info_columns, c("name", "type")),
                     colnames(a))
  if (length(extra) && !nrow(fb@analysis_info)) {
    first <- a[!duplicated(a$name), , drop = FALSE]
    fb@analysis_info <- .analysis_info_normalize(first)
  }
  fb@analysis <- .analysis_normalize(a)
  fb@analysis_info <- fb_analysis_info(fb)
  fb
}
