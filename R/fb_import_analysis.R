# Import of the results of an analysis made by another software on cells exported
# with fb_export_fcs: coordinates of dimension reductions and clusterings. The
# cells are told by file_no and cell_no.


# a file_no and a cell_no as one number (cell_no <= 2^24, see fb_export_fcs)
.cell_key <- function(
    file_no,
    cell_no
) {
  file_no * 2^25 + cell_no
}


# the events of an FCS file, as they are written (no transformation)
.read_events <- function(
    path
) {
  ff <- flowCore::read.FCS(
    path, transformation = FALSE, truncate_max_range = FALSE,
    emptyValue = TRUE
  )
  desc <- flowCore::keyword(ff)
  list(
    exprs = flowCore::exprs(ff),
    transformed = identical(
      toupper(trimws(as.character(desc[["CYTOELEMENTS_TRANSFORMED"]]))), "TRUE"
    )
  )
}


# the column of a matrix of events, as whole numbers
.key_column <- function(
    mat,
    channel,
    what
) {
  if (!channel %in% colnames(mat))
    stop(what, ": no channel '", channel, "'. Channels: ",
         fb_first(colnames(mat), n = 40), call. = FALSE)
  x <- mat[, channel]
  bad <- !is.finite(x) | abs(x - round(x)) > 0.01 | x < 0.5
  if (any(bad))
    stop(what, ": channel '", channel, "' must hold the whole numbers written ",
         "by the export; ", sum(bad), " value(s) are not, e.g. ",
         fb_first(signif(x[bad], 6)), call. = FALSE)
  round(x)
}


# the description of the analysis channels, checked: one row per channel
.analysis_table <- function(
    dr,
    clusters
) {
  out <- data.frame(
    fcs_colname = character(0), name = character(0), type = character(0),
    axis = integer(0), stringsAsFactors = FALSE
  )
  for (k in seq_along(dr)) {
    if (length(dr[[k]]) != 2)
      stop("A dimension reduction needs two channels: '", names(dr)[k], "'.",
           call. = FALSE)
    out <- rbind(out, data.frame(
      fcs_colname = as.character(dr[[k]]), name = names(dr)[k], type = "dr",
      axis = 1:2, stringsAsFactors = FALSE
    ))
  }
  if (length(clusters)) {
    name <- names(clusters)
    if (is.null(name)) name <- as.character(clusters)
    name[!nzchar(name)] <- as.character(clusters)[!nzchar(name)]
    out <- rbind(out, data.frame(
      fcs_colname = as.character(unname(clusters)), name = name,
      type = "cluster", axis = NA_integer_, stringsAsFactors = FALSE
    ))
  }
  if (!nrow(out))
    stop("Give at least one dimension reduction or clustering.", call. = FALSE)
  if (length(dr) && (is.null(names(dr)) || any(!nzchar(names(dr)))))
    stop("Each dimension reduction needs a name.", call. = FALSE)
  if (anyDuplicated(out$fcs_colname))
    stop("Channel(s) used twice: ",
         fb_first(out$fcs_colname[duplicated(out$fcs_colname)]), call. = FALSE)
  names_all <- c(names(dr), out$name[out$type == "cluster"])
  if (anyDuplicated(names_all))
    stop("Name(s) used twice: ",
         fb_first(unique(names_all[duplicated(names_all)])), call. = FALSE)
  out
}


#' @title fb_read_labels
#'
#' @description Read the labels of integer codes, such as cluster numbers, from
#'   a dictionary file with the columns pheno_col, fcs_colname, level and label
#'   (the format of the dictionary of a flowBunch), or from Astrolabe files: a
#'   folder holding one <channel>.csv per channel with the columns value and
#'   label, or one such file.
#'
#' @details A channel may have several annotations, for instance a cell type and
#'   a lineage for each cluster: pheno_col is then the name of the annotation.
#'   It may be left out or empty when there is only one.
#'
#' @param path string, a file (csv, tsv, txt or xlsx; the separator of a text
#'   file is found from its first line) or a folder of Astrolabe CSV files.
#'
#' @return a data.frame with the columns pheno_col (the annotation, NA when it
#'   has no name), fcs_colname, level (integer) and label.
#'
#' @importFrom checkmate assertString
#' @importFrom utils read.table
#' @export

fb_read_labels <- function(
    path
) {
  assertString(path, min.chars = 1)
  if (dir.exists(path)) {
    files <- list.files(path, pattern = "\\.csv$", ignore.case = TRUE,
                        full.names = TRUE)
    if (!length(files))
      stop("No CSV file in the folder of labels: ", path, call. = FALSE)
    parts <- lapply(files, .read_one_label_file)
    out <- do.call(rbind, parts)
  } else {
    if (!file.exists(path))
      stop("File of labels not found: ", path, call. = FALSE)
    out <- .read_one_label_file(path)
  }
  rownames(out) <- NULL
  twice <- duplicated(out[c("pheno_col", "fcs_colname", "level")])
  if (any(twice))
    stop("Level(s) with two labels in the same annotation (column pheno_col): ",
         fb_first(paste(out$fcs_colname[twice], out$level[twice])),
         call. = FALSE)
  out
}


.read_one_label_file <- function(
    path
) {
  what <- basename(path)
  if (grepl("\\.xlsx$", path, ignore.case = TRUE)) {
    tab <- as.data.frame(readxl::read_xlsx(path, col_types = "text"))
  } else {
    first <- readLines(path, n = 1, warn = FALSE, encoding = "UTF-8")
    if (!length(first)) stop(what, " is empty.", call. = FALSE)
    sep <- if (grepl("\t", first)) "\t" else if (grepl(";", first)) ";" else ","
    # "NA" is a label, not a missing value
    tab <- utils::read.table(
      path, header = TRUE, sep = sep, quote = "\"", comment.char = "",
      colClasses = "character", na.strings = character(0), check.names = FALSE,
      fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE
    )
  }
  cols <- tolower(trimws(colnames(tab)))
  colnames(tab) <- cols
  annotation <- rep(NA_character_, nrow(tab))
  if (all(c("fcs_colname", "level", "label") %in% cols)) {
    channel <- trimws(tab$fcs_colname)
    level <- tab$level
    if ("pheno_col" %in% cols) annotation <- .annotation_name(tab$pheno_col)
  } else if (all(c("value", "label") %in% cols)) {
    channel <- rep(tools::file_path_sans_ext(what), nrow(tab))
    level <- tab$value
  } else {
    stop(what, " needs the columns fcs_colname, level and label, or value and ",
         "label (Astrolabe).", call. = FALSE)
  }
  number <- suppressWarnings(as.numeric(level))
  bad <- is.na(number) | number != round(number)
  if (any(bad))
    stop(what, ": the levels must be whole numbers, found ",
         fb_first(level[bad]), call. = FALSE)
  data.frame(
    pheno_col = annotation, fcs_colname = channel, level = as.integer(number),
    label = as.character(tab$label), stringsAsFactors = FALSE
  )
}


# the names of the annotations; an empty one, or "NA", is no name
.annotation_name <- function(
    x
) {
  x <- trimws(as.character(x))
  x[!nzchar(x) | x %in% "NA"] <- NA_character_
  x
}


# the codes of a clustering channel, and its rows of the dictionary
.cluster_codes <- function(
    x,
    channel,
    labels
) {
  empty <- !is.finite(x)
  bad <- !empty & abs(x - round(x)) > 0.01
  if (any(bad))
    stop("Clustering channel '", channel, "' must hold whole numbers; ",
         sum(bad), " value(s) are not, e.g. ", fb_first(signif(x[bad], 6)),
         call. = FALSE)
  codes <- as.integer(round(ifelse(empty, 0, x)))
  if (any(empty) && any(codes[!empty] == 0L))
    stop("Clustering channel '", channel, "' holds both empty values and the ",
         "cluster 0, which is the code of the empty values.", call. = FALSE)
  levels <- sort(unique(codes))
  given <- labels[labels$fcs_colname == channel, , drop = FALSE]
  # one set of rows for each annotation, in the order of the labels
  annotations <- if (nrow(given)) unique(given$pheno_col) else NA_character_
  dictionary <- do.call(rbind, lapply(annotations, function(a) {
    one <- given[given$pheno_col %in% a, , drop = FALSE]
    label <- one$label[match(levels, one$level)]
    if (any(empty)) label[levels == 0L] <- "NA"
    unlabelled <- is.na(label) | !nzchar(label)
    label[unlabelled] <- as.character(levels[unlabelled])
    if (nrow(one) && any(unlabelled))
      warning("Clustering '", channel, "'",
              if (!is.na(a)) paste0(", annotation '", a, "'"), ": ",
              sum(unlabelled), " cluster(s) without a label, named by their ",
              "number: ", fb_first(levels[unlabelled]), call. = FALSE)
    data.frame(
      pheno_col = a, fcs_colname = channel, level = levels,
      label = label, stringsAsFactors = FALSE
    )
  }))
  list(codes = codes, n_empty = sum(empty), dictionary = dictionary)
}


#' @title fb_import_analysis
#'
#' @description Import in a flowBunch the coordinates of dimension reductions
#'   and the clusterings computed by another software on cells exported with
#'   \code{\link{fb_export_fcs}}.
#'
#' @details Each cell is told by its file_no and cell_no, so the analyzed file
#'   may have its events in another order, or hold only part of them. The cells
#'   of the result are the exported cells found in the analyzed file, in the
#'   order of the export. Their values are those of the exported files; the
#'   analyzed file gives only the channels of the analysis. A channel of the
#'   panel whose values differ in the analyzed file gives a warning.
#'
#'   It is an error when a cell appears twice, or when a cell of the analyzed
#'   file was not exported. A cluster number that is empty (not finite) gets the
#'   code 0 and the label "NA". A cluster without label is named by its number.
#'
#'   The analysis channels are added to the cells (slot exprs), not to the
#'   panel, which keeps describing the channels of the original FCS files. They
#'   are described in the slot analysis (\code{\link{fb_analysis}}), where
#'   they come from in the slot analysis_info (\code{\link{fb_analysis_info}};
#'   source "import"), and the labels of the clusters are added to the
#'   dictionary (slot label). Save with \code{fb_write(fb, write_exprs = TRUE)}
#'   to keep the cells.
#'
#' @param fb the flowBunch saved by the export.
#' @param analyzed_file string, the FCS file returned by the analysis.
#' @param export_files character, the FCS files written by the export.
#' @param dr named list of the dimension reductions: two channels of the
#'   analyzed file for each.
#' @param clusters character, the clustering channels of the analyzed file;
#'   their names, if any, are the names of the clusterings.
#' @param labels data.frame with the columns fcs_colname, level, label and,
#'   for several annotations of a clustering, pheno_col (see
#'   \code{\link{fb_read_labels}}), or NULL.
#' @param file_no_channel,cell_no_channel strings, the channels of the analyzed
#'   file that hold file_no and cell_no.
#' @param step_id string, the ID of the step that imports, saved with the
#'   analyses; NULL for NA.
#' @param method string, the software or method of the analysis; NULL for NA.
#' @param verbose integer, verbosity level.
#'
#' @return a list: fb (the flowBunch with the cells, not saved), counts (one row
#'   per file with exported cells: file_no, sample_id, exported, matched,
#'   unmatched), n_unmatched (exported cells absent from the analyzed file),
#'   analysis (the table of the analysis channels), dictionary, changed (panel
#'   channels whose values differ in the analyzed file).
#' @importFrom checkmate assertClass assertFileExists assertCharacter assertList
#' @importFrom checkmate assertDataFrame assertString
#' @export

fb_import_analysis <- function(
    fb,
    analyzed_file,
    export_files,
    dr = list(),
    clusters = character(0),
    labels = NULL,
    file_no_channel = "file_no",
    cell_no_channel = "cell_no",
    step_id = NULL,
    method = NULL,
    verbose = 1
) {
  assertClass(fb, "flowBunch")
  assertFileExists(analyzed_file)
  assertCharacter(export_files, min.len = 1)
  assertFileExists(export_files)
  assertList(dr)
  assertCharacter(clusters)
  assertDataFrame(labels, null.ok = TRUE)
  assertString(file_no_channel)
  assertString(cell_no_channel)
  analysis <- .analysis_table(dr, clusters)
  if (!"file_no" %in% colnames(fb@pheno))
    stop("The pheno table has no file_no: this is not the flowBunch of an ",
         "export.", call. = FALSE)
  if (is.null(labels))
    labels <- data.frame(fcs_colname = character(0), level = integer(0),
                         label = character(0))
  labels$pheno_col <- if ("pheno_col" %in% colnames(labels))
    .annotation_name(labels$pheno_col) else rep(NA_character_, nrow(labels))

  # the analyzed file first: it is checked before the export is read
  if (verbose) message("reading the analyzed file")
  got <- .read_events(analyzed_file)$exprs
  absent <- setdiff(analysis$fcs_colname, colnames(got))
  if (length(absent))
    stop("Channel(s) not in the analyzed file: ", fb_first(absent, n = 20),
         call. = FALSE)
  got_key <- .cell_key(
    .key_column(got, file_no_channel, "Analyzed file"),
    .key_column(got, cell_no_channel, "Analyzed file")
  )
  if (anyDuplicated(got_key))
    stop("Analyzed file: ", sum(duplicated(got_key)), " cell(s) appear twice ",
         "(same file_no and cell_no).", call. = FALSE)

  # the exported cells
  if (verbose) message("reading the exported files")
  parts <- lapply(export_files, .read_events)
  transformed <- unique(vapply(parts, `[[`, logical(1), "transformed"))
  if (length(transformed) > 1)
    stop("The exported files mix transformed and not transformed values.",
         call. = FALSE)
  columns <- colnames(parts[[1]]$exprs)
  same <- vapply(parts, function(p) setequal(colnames(p$exprs), columns),
                 logical(1))
  if (!all(same))
    stop("The exported files do not have the same channels.", call. = FALSE)
  sent <- do.call(rbind, lapply(parts, function(p) {
    p$exprs[, columns, drop = FALSE]
  }))
  rm(parts)
  sent_file_no <- .key_column(sent, "file_no", "Exported files")
  sent_key <- .cell_key(
    sent_file_no, .key_column(sent, "cell_no", "Exported files")
  )
  if (anyDuplicated(sent_key))
    stop("The exported files hold a cell twice: do they come from one export?",
         call. = FALSE)
  if (any(!sent_file_no %in% fb@pheno$file_no))
    stop("The exported files hold a file_no that is not in the pheno table.",
         call. = FALSE)
  used <- intersect(analysis$fcs_colname, columns)
  if (length(used))
    stop("Channel(s) already in the export, they cannot be analysis results: ",
         fb_first(used, n = 20), call. = FALSE)

  # the match
  unknown <- sum(!got_key %in% sent_key)
  if (unknown)
    stop(unknown, " of the ", length(got_key), " cells of the analyzed file ",
         "were not exported: is it the folder of the right export?",
         call. = FALSE)
  row <- match(sent_key, got_key)   # row in the analyzed file of each sent cell
  kept <- !is.na(row)
  if (!any(kept)) stop("No cell of the export in the analyzed file.",
                       call. = FALSE)
  row <- row[kept]

  # values of the panel channels that the software may have rewritten
  shared <- intersect(
    intersect(fb@panel$fcs_colname, columns), colnames(got)
  )
  changed <- shared[vapply(shared, function(ch) {
    a <- sent[kept, ch]
    b <- got[row, ch]
    off <- abs(a - b) > 1e-3 * pmax(1, abs(a))
    mean(off %in% TRUE) > 0.01
  }, logical(1))]
  if (length(changed))
    warning(length(changed), " channel(s) have other values in the analyzed ",
            "file (rescaled or transformed?); the exported values are kept: ",
            fb_first(changed, n = 8), call. = FALSE)

  # the cells: the exported values, then the results of the analysis
  cells <- as.data.frame(sent[kept, , drop = FALSE], optional = TRUE)
  cells$file_no <- as.integer(round(cells$file_no))
  cells$cell_no <- as.integer(round(cells$cell_no))
  dictionary <- .label_table(fb)
  dictionary <- dictionary[
    !dictionary$fcs_colname %in% analysis$fcs_colname, , drop = FALSE]
  for (k in seq_len(nrow(analysis))) {
    ch <- analysis$fcs_colname[k]
    x <- unname(got[row, ch])
    if (analysis$type[k] == "cluster") {
      one <- .cluster_codes(x, ch, labels)
      cells[[ch]] <- one$codes
      dictionary <- rbind(dictionary, one$dictionary)
      if (one$n_empty)
        warning("Clustering '", ch, "': ", one$n_empty, " cell(s) without ",
                "cluster, coded 0.", call. = FALSE)
    } else {
      lost <- !is.finite(x)
      x[lost] <- NA_real_
      cells[[ch]] <- x
      if (any(lost))
        warning("Channel '", ch, "': ", sum(lost), " empty coordinate(s).",
                call. = FALSE)
    }
  }
  rownames(dictionary) <- NULL
  unused <- setdiff(clusters, labels$fcs_colname)
  if (nrow(labels) && length(unused))
    warning("No label given for the clustering(s): ", fb_first(unused),
            call. = FALSE)

  # exported and matched cells, file by file
  file_no <- sort(unique(sent_file_no))
  pheno_row <- match(file_no, fb@pheno$file_no)
  name_col <- if ("sample_id" %in% colnames(fb@pheno)) "sample_id" else
    "file_name"
  exported <- tabulate(match(sent_file_no, file_no), length(file_no))
  matched <- tabulate(match(sent_file_no[kept], file_no), length(file_no))
  counts <- data.frame(
    file_no = as.integer(file_no),
    sample_id = as.character(fb@pheno[[name_col]][pheno_row]),
    exported = exported, matched = matched, unmatched = exported - matched,
    stringsAsFactors = FALSE
  )
  n_unmatched <- sum(counts$unmatched)
  if (verbose)
    message(sprintf("%d of %d exported cells matched, %d unmatched",
                    sum(matched), sum(exported), n_unmatched))

  rownames(cells) <- NULL
  fb@exprs <- cells
  fb@options$transformed <- transformed
  fb@label <- dictionary
  analysis <- .analysis_normalize(analysis)
  fb@analysis <- analysis
  first <- !duplicated(analysis$name)
  fb@analysis_info <- do.call(rbind, c(
    list(.analysis_info_empty()),
    Map(function(nm, ty) {
      .analysis_info_row(nm, ty, step_id = step_id, source = "import",
                         method = method)
    }, analysis$name[first], analysis$type[first])
  ))
  rownames(fb@analysis_info) <- NULL
  if (is.list(fb@procs)) fb@procs$analysis <- NULL
  fb@histo <- c(fb@histo, list(
    "import_analysis", basename(analyzed_file), analysis$fcs_colname,
    sum(matched), n_unmatched
  ))
  list(
    fb = fb, counts = counts, n_unmatched = n_unmatched, analysis = analysis,
    dictionary = dictionary, changed = changed
  )
}
