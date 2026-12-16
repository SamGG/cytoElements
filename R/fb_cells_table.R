# the name of a channel in the header of the table: the channel, the antigen,
# or both as FlowJo writes them ("channel :: antigen")
.cells_header <- function(
    channels,
    antigens,
    header
) {
  empty <- is.na(antigens) | !nzchar(antigens) | antigens == channels
  switch(header,
    channel = channels,
    antigen = ifelse(empty, channels, antigens),
    both = ifelse(empty, channels, paste(channels, "::", antigens))
  )
}


# the values written: whole numbers as they are, the others with `digits`
# significant digits (the cells are stored as float32: without it, 1.23 would
# be written 1.2300000190734863)
.cells_round <- function(
    x,
    digits
) {
  if (!is.double(x)) return(x)
  whole <- is.finite(x) & x == round(x)
  if (all(whole | !is.finite(x))) return(x)
  signif(x, digits)
}


#' @title fb_cells_table
#'
#' @description The cells held by a flowBunch (slot exprs) as one table, with
#'   chosen columns: keys, pheno columns, channels, dimension reductions,
#'   clusterings and the labels of their clusters. Used to export the cells as
#'   a CSV file.
#'
#' @details The rows are the cells, in the order of the slot exprs. The columns
#'   come in this order:
#'   \itemize{
#'   \item the keys file_no and cell_no;
#'   \item the pheno columns, joined to each cell by its file_no (the current
#'     pheno table, not values frozen in the cells);
#'   \item the channels of the panel held by the cells, named by
#'     \code{header}: "channel" (the fcs_colname), "antigen", or "both"
#'     ("channel :: antigen", as FlowJo writes them, read back by
#'     \code{\link{fb_from_csv}} with the antigen);
#'   \item the channels of the analyses (\code{\link{fb_analysis}}): the two
#'     axes of a dimension reduction, the codes of a clustering (whole numbers,
#'     0 = unassigned);
#'   \item the labels of the clusters, one column per clustering and
#'     annotation, from the dictionary (slot label): "<clustering>_label", or
#'     "<clustering>_<annotation>" for a named annotation.
#'   }
#'   With \code{transform = TRUE} and cells that are not transformed, the
#'   channels get the transformation of the panel (see
#'   \code{\link{fb_marker_values}}); the cells of a transformed flowBunch are
#'   written as they are. Non-whole values keep \code{digits} significant
#'   digits.
#'
#' @param fb a flowBunch with its cells.
#' @param keys character, among file_no and cell_no.
#' @param pheno character, pheno columns.
#' @param channels character, channels (fcs_colname) of the panel held by the
#'   cells; NULL for all of them.
#' @param analyses character, names of analyses (\code{\link{fb_analysis}});
#'   NULL for all of them.
#' @param labels data.frame with the columns name (a clustering) and
#'   annotation (NA or "" for the only one without a name), or NULL for none.
#' @param transform logical, apply the transformation of the panel to the
#'   channels of cells that are not transformed.
#' @param header string, how to name the channels: "channel", "antigen" or
#'   "both".
#' @param digits integer, the significant digits of the values that are not
#'   whole numbers.
#'
#' @return a list: table (data.frame, one row per cell), columns (one row per
#'   column of the table: column, kind key|pheno|channel|dr|cluster|label,
#'   source the channel or pheno column, analysis the name of its analysis,
#'   step_id the step that made the analysis).
#'
#' @importFrom checkmate assertClass assertCharacter assertFlag assertInt
#' @export
fb_cells_table <- function(
    fb,
    keys = c("file_no", "cell_no"),
    pheno = character(0),
    channels = NULL,
    analyses = NULL,
    labels = NULL,
    transform = FALSE,
    header = c("channel", "antigen", "both"),
    digits = 7L
) {
  assertClass(fb, "flowBunch")
  assertCharacter(keys, any.missing = FALSE)
  assertCharacter(pheno, any.missing = FALSE)
  assertCharacter(channels, any.missing = FALSE, null.ok = TRUE)
  assertCharacter(analyses, any.missing = FALSE, null.ok = TRUE)
  assertFlag(transform)
  header <- match.arg(header)
  assertInt(digits, lower = 1, upper = 15)
  exprs <- fb@exprs
  if (is.null(exprs) || !nrow(exprs))
    stop("The flowBunch holds no cells.", call. = FALSE)
  exprs <- as.data.frame(exprs)
  cols <- colnames(exprs)

  bad <- setdiff(keys, c("file_no", "cell_no"))
  if (length(bad))
    stop("Unknown key(s): ", fb_first(bad), " (file_no or cell_no).",
         call. = FALSE)
  keys <- intersect(c("file_no", "cell_no"), keys)
  absent <- setdiff(keys, cols)
  if (length(absent))
    stop("Key(s) not in the cells: ", fb_first(absent), call. = FALSE)
  absent <- setdiff(pheno, colnames(fb@pheno))
  if (length(absent))
    stop("Column(s) not in pheno: ", fb_first(absent), call. = FALSE)
  if (length(pheno) && !"file_no" %in% cols)
    stop("The cells have no file_no: the pheno columns cannot be joined.",
         call. = FALSE)

  panel <- fb@panel
  held <- intersect(as.character(panel$fcs_colname), cols)
  if (is.null(channels)) channels <- held
  absent <- setdiff(channels, held)
  if (length(absent))
    stop("Channel(s) not in the panel or not in the cells: ",
         fb_first(absent), call. = FALSE)
  channels <- held[held %in% channels]          # the order of the panel

  analysis <- fb_analysis(fb)
  info <- fb_analysis_info(fb)
  if (is.null(analyses)) analyses <- unique(analysis$name)
  absent <- setdiff(analyses, analysis$name)
  if (length(absent))
    stop("Analysis(es) not in the flowBunch: ", fb_first(absent),
         call. = FALSE)
  analysis <- analysis[analysis$name %in% analyses, , drop = FALSE]
  analysis <- analysis[order(match(analysis$name, analyses), analysis$axis,
                             na.last = TRUE), , drop = FALSE]
  absent <- setdiff(analysis$fcs_colname, cols)
  if (length(absent))
    stop("Analysis channel(s) not in the cells: ", fb_first(absent),
         call. = FALSE)

  if (is.null(labels))
    labels <- data.frame(name = character(0), annotation = character(0))
  labels <- as.data.frame(labels, stringsAsFactors = FALSE)
  if (!all(c("name", "annotation") %in% colnames(labels)))
    stop("labels needs the columns name and annotation.", call. = FALSE)
  clusterings <- fb_analysis(fb)
  clusterings <- clusterings[clusterings$type == "cluster", , drop = FALSE]
  absent <- setdiff(labels$name, clusterings$name)
  if (length(absent))
    stop("Labels of what is not a clustering: ", fb_first(absent),
         call. = FALSE)

  step_of <- function(name) info$step_id[match(name, info$name)]
  out <- list()
  named <- character(0)
  described <- list()
  add <- function(column, values, kind, source, analysis = NA_character_) {
    out[[length(out) + 1]] <<- values
    named <<- c(named, column)
    described[[length(described) + 1]] <<- data.frame(
      column = column, kind = kind, source = source, analysis = analysis,
      step_id = if (is.na(analysis)) NA_character_ else
        as.character(step_of(analysis)),
      stringsAsFactors = FALSE
    )
  }

  for (k in keys) add(k, as.integer(exprs[[k]]), "key", k)
  if (length(pheno)) {
    row <- match(exprs$file_no, fb@pheno$file_no)
    if (anyNA(row))
      stop("Cells of files that are not in pheno, file_no: ",
           fb_first(unique(exprs$file_no[is.na(row)])), call. = FALSE)
    for (p in pheno) add(p, fb@pheno[[p]][row], "pheno", p)
  }
  if (length(channels)) {
    values <- if (transform && !isTRUE(fb@options$transformed))
      as.data.frame(fb_marker_values(fb, channels), check.names = FALSE) else
      exprs[channels]
    antigen <- if ("antigen" %in% colnames(panel))
      as.character(panel$antigen[match(channels, panel$fcs_colname)]) else
        rep(NA_character_, length(channels))
    heads <- .cells_header(channels, antigen, header)
    for (i in seq_along(channels))
      add(heads[i], .cells_round(as.double(values[[channels[i]]]), digits),
          "channel", channels[i])
  }
  for (i in seq_len(nrow(analysis))) {
    ch <- analysis$fcs_colname[i]
    x <- exprs[[ch]]
    if (analysis$type[i] == "cluster") {
      x <- .cluster_codes(x, ch, .label_table(fb))$codes
    } else {
      x <- .cells_round(as.double(x), digits)
    }
    add(ch, x, analysis$type[i], ch, analysis$name[i])
  }
  dictionary <- .label_table(fb)
  for (i in seq_len(nrow(labels))) {
    name <- labels$name[i]
    a <- labels$annotation[i]
    if (!is.na(a) && !nzchar(a)) a <- NA_character_
    ch <- clusterings$fcs_colname[match(name, clusterings$name)]
    cc <- .cluster_codes(exprs[[ch]], ch, dictionary)
    one <- cc$dictionary
    one <- if (is.na(a)) one[is.na(one$pheno_col), , drop = FALSE] else
      one[one$pheno_col %in% a, , drop = FALSE]
    if (!nrow(one)) {
      have <- unique(cc$dictionary$pheno_col)
      stop("Clustering '", name, "' has no annotation ",
           if (is.na(a)) "without a name" else paste0("'", a, "'"),
           " (it has: ", paste(ifelse(is.na(have), "(no name)", have),
                               collapse = ", "), ").", call. = FALSE)
    }
    column <- paste0(name, "_", if (is.na(a)) "label" else a)
    add(column, one$label[match(cc$codes, one$level)], "label", ch, name)
  }

  twice <- unique(named[duplicated(named)])
  if (length(twice))
    stop("Column name(s) given twice: ", fb_first(twice),
         ". Choose other columns or another header.", call. = FALSE)
  if (!length(out)) stop("No column chosen.", call. = FALSE)
  names(out) <- named
  table <- as.data.frame(out, check.names = FALSE, stringsAsFactors = FALSE)
  columns <- do.call(rbind, described)
  rownames(columns) <- NULL
  list(table = table, columns = columns)
}
