# A flowBunch created from one CSV file of cells, such as the concatenation of
# several FCS files exported by FlowJo: the cells are kept in exprs, there is
# no FCS file behind them.


# the key columns that a CSV file may give, in the order of the arguments
.csv_keys <- c("file_no", "cell_no", "batch_no", "condition_no")


# a key column as whole numbers >= 1 (cell_no and file_no) or >= 0 (codes)
.csv_whole <- function(
    x,
    column,
    lower
) {
  if (!is.numeric(x))
    stop("Column '", column, "' must hold whole numbers, found text, e.g. ",
         fb_first(unique(utils::head(x[!is.na(x)], 5))), call. = FALSE)
  bad <- !is.finite(x) | abs(x - round(x)) > 0.01 | x < lower
  if (any(bad))
    stop("Column '", column, "' must hold whole numbers >= ", lower, "; ",
         sum(bad), " value(s) are not, e.g. ", fb_first(signif(x[bad], 6)),
         call. = FALSE)
  as.integer(round(x))
}


# the labels given for the codes of a key: rows of the dictionary whose
# fcs_colname is the key or the column of the CSV file (first annotation)
.csv_key_labels <- function(
    labels,
    key,
    column
) {
  rows <- labels[labels$fcs_colname %in% c(key, column), , drop = FALSE]
  if (!nrow(rows)) return(NULL)
  rows <- rows[rows$pheno_col %in% rows$pheno_col[1], , drop = FALSE]
  stats::setNames(as.character(rows$label), rows$level)
}


# Check that the transformed values y are those of the linear values x of the
# same cells: a display transformation keeps the order, so y sorted by x must
# be sorted too (ties of x broken by y; small steps back are rounding)
.csv_aligned <- function(
    x,
    y
) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]
  y <- y[ok]
  if (length(x) < 2) return(TRUE)
  y <- y[order(x, y, method = "radix")]
  tol <- 1e-4 * diff(range(y))
  mean(diff(y) < -tol) <= 0.001
}


# The transformed value of the linear zero: the median transformed value of
# the cells at 0, else interpolated between the nearest cells on both sides of
# 0 when they are close to it, else none
.csv_zero_offset <- function(
    x,
    y
) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]
  y <- y[ok]
  zero <- x == 0
  if (any(zero))
    return(list(offset = stats::median(y[zero]), method = "zeros",
                n = sum(zero)))
  none <- list(offset = 0, method = "none", n = 0L)
  if (!any(x < 0) || !any(x > 0)) return(none)
  near <- 0.01 * diff(stats::quantile(x, c(0.01, 0.99), names = FALSE))
  xn <- max(x[x < 0])
  xp <- min(x[x > 0])
  if (!is.finite(near) || near <= 0 || -xn > near || xp > near) return(none)
  yn <- stats::median(y[x == xn])
  yp <- stats::median(y[x == xp])
  list(offset = yn + (0 - xn) * (yp - yn) / (xp - xn),
       method = "interpolated", n = sum(x == xn) + sum(x == xp))
}


# The asinh cofactor that best imitates the display transformation of a
# marker: transformed y ~ intercept + slope * asinh(x / cofactor), x linear.
# For a cofactor, intercept and slope are a linear regression; the cofactor is
# searched on a log scale (grid, then optimize). NA when the cells are too few
# or too alike, when the slope is not positive, or when the best cofactor is
# at an end of the range searched (the values look linear or logarithmic).
.csv_asinh_fit <- function(
    x,
    y,
    max_cells = 20000L,
    range_log10 = c(-2, 6)
) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]
  y <- y[ok]
  if (length(y)) {
    # cells at the floor or the ceiling of the display scale are clipped
    clip <- y <= min(y) | y >= max(y)
    if (mean(clip) < 0.5) {
      x <- x[!clip]
      y <- y[!clip]
    }
  }
  if (length(x) > max_cells) {
    keep <- withr::with_seed(1, sample.int(length(x), max_cells))
    x <- x[keep]
    y <- y[keep]
  }
  n <- length(x)
  na <- list(cofactor = NA_real_, slope = NA_real_, intercept = NA_real_,
             r2 = NA_real_, n = n)
  if (n < 100 || length(unique(x)) < 20 || stats::var(y) == 0) return(na)
  fit <- function(lc) {
    a <- asinh(x / 10^lc)
    v <- stats::var(a)
    if (!is.finite(v) || v == 0) return(list(rss = Inf))
    slope <- stats::cov(a, y) / v
    intercept <- mean(y) - slope * mean(a)
    list(rss = sum((y - intercept - slope * a)^2), slope = slope,
         intercept = intercept)
  }
  rss <- function(lc) fit(lc)$rss
  grid <- seq(range_log10[1], range_log10[2], by = 0.2)
  values <- vapply(grid, rss, numeric(1))
  if (!any(is.finite(values))) return(na)
  i <- which.min(values)
  if (i == 1 || i == length(grid)) return(na)
  lc <- stats::optimize(rss, grid[c(i - 1, i + 1)])$minimum
  best <- fit(lc)
  if (!is.finite(best$rss) || best$slope <= 0) return(na)
  list(cofactor = 10^lc, slope = best$slope, intercept = best$intercept,
       r2 = 1 - best$rss / sum((y - mean(y))^2), n = n)
}


#' @title fb_from_csv
#'
#' @description Create a flowBunch from one CSV file of cells, for instance the
#'   concatenation of several FCS files exported by FlowJo. The cells are kept
#'   in the flowBunch (slot exprs); there is no FCS file behind them.
#'
#' @details The key columns are optional and are renamed in the cells:
#'   \itemize{
#'   \item file_no: the number of the file of each cell, a whole number >= 1.
#'     Without it, all the cells come from one file, numbered 1.
#'   \item cell_no: the number of the cell in its file, >= 1. Without it, the
#'     cells of each file are numbered in the order of the CSV file. A cell
#'     given twice (same file_no and cell_no) is an error.
#'   \item batch_no and condition_no: whole numbers >= 0, the same for all the
#'     cells of a file (an error otherwise). They fill the pheno columns batch
#'     and condition.
#'   }
#'   The pheno table has one row per file: file_no, file_name and sample_id
#'   (the label of the file in \code{labels}, else file_<number>), TOT (its
#'   cells), batch, condition, file_is_ref and batch_is_ref. Without a
#'   batch or a condition column, they hold "batch01" and "group_A", as in
#'   \code{\link{fb_initiate}}. The labels of the codes of file_no, batch_no and
#'   condition_no are looked for in \code{labels} under the name of the key or
#'   of the column of the CSV file; a code without label is named by its
#'   number.
#'
#'   The panel has one row per marker column (channel name and antigen).
#'   With \code{transformed = TRUE} the values of the markers are taken as
#'   transformed: the transformation method is "none". Otherwise the markers
#'   get the asinh transformation, with the cofactor of the cytometer (5 for
#'   mass, 500 for flow, 6000 for spectral) unless one is given. Scatter and
#'   time channels are never transformed.
#'
#'   The dimension reductions and clusterings are described as those of
#'   \code{\link{fb_import_analysis}}: the slots analysis and analysis_info
#'   (source "import") and the labels of the clusters in the dictionary.
#'   An empty cluster number gets the code 0 and the label "NA".
#'
#'   Two files of the same cells can be given, as FlowJo exports them: the
#'   linear values (\code{file}, "scale values") and the values on the scale of
#'   the display (\code{transformed_file}, "channel values"). They must have the
#'   same columns and the same rows in the same order: for each marker, the
#'   order of the cells by their linear value must be that of their transformed
#'   value (an error otherwise). The markers then take the transformed values
#'   and are marked as transformed; every other column (keys, scatter and time,
#'   dimension reductions, clusterings) comes from \code{file}. With
#'   \code{zero_offset}, the transformed value of the linear zero of each
#'   marker is subtracted, so that 0 stays 0: the median transformed value of
#'   the cells at 0, else the value interpolated between the nearest cells
#'   below and above 0 when they are close to it, else no correction.
#'   For each marker, the asinh cofactor that best imitates the display
#'   transformation is also estimated (transformed ~ intercept + slope *
#'   asinh(linear / cofactor), up to 20000 cells, the clipped ones left out):
#'   a suggestion for a transformation of the linear values; the cells keep the
#'   transformed values. It is NA when the cells are too few or too alike, or
#'   when the best cofactor is at an end of the range searched (0.01 to 1e6).
#'
#'   Save with \code{fb_write(fb, write_exprs = TRUE)}.
#'
#' @param file string, the CSV file (the separator and the decimal mark are
#'   found by \code{data.table::fread}).
#' @param transformed_file string, a second CSV file with the transformed
#'   values of the same cells, or NULL.
#' @param zero_offset logical, with \code{transformed_file}: subtract the
#'   transformed value of the linear zero of each marker.
#' @param project_name string, the name of the flowBunch.
#' @param project_dir string, the existing folder of the flowBunch, or NULL.
#' @param markers data.frame, one row per marker column: column (in the CSV
#'   file), fcs_colname (the name of the channel; the column when missing) and
#'   antigen (the channel when missing or empty).
#' @param keys named character, the columns of the CSV file that hold file_no,
#'   cell_no, batch_no and condition_no; a missing or empty one is not given.
#' @param dr named list of the dimension reductions: two columns for each.
#' @param clusters character, the clustering columns; their names, if any, are
#'   the names of the clusterings.
#' @param labels data.frame with the columns fcs_colname, level, label and
#'   optionally pheno_col (see \code{\link{fb_read_labels}}), or NULL.
#' @param transformed logical, whether the values of the markers are
#'   transformed.
#' @param cytometer string, mass, flow or spectral: the default cofactor when
#'   the values are not transformed.
#' @param cofactor numeric, the cofactor of the asinh transformation, NA for
#'   the default of the cytometer.
#' @param step_id string, the ID of the step, saved with the analyses; NULL for
#'   NA.
#' @param method string, the software of the analyses; NULL for NA.
#' @param verbose integer, verbosity level.
#'
#' @return a list: fb (the flowBunch with its cells, not saved), counts (one row
#'   per file: file_no, sample_id, cells, and batch and condition when given),
#'   analysis (the table of the analysis channels), dictionary, channels (one
#'   row per channel: fcs_colname, antigen, marker, source file, offset,
#'   offset_method, offset_n the cells used, distinct the number of distinct
#'   values, asinh_cofactor, asinh_r2, asinh_slope and asinh_intercept the
#'   asinh fit, NA without \code{transformed_file}), pairs (with \code{transformed_file}: fcs_colname, linear and
#'   transformed value before the offset of the same 3000 cells drawn for
#'   each marker, to check the correction; else NULL).
#'
#' @importFrom checkmate assertFileExists assertString assertDataFrame
#' @importFrom checkmate assertCharacter assertList assertFlag assertNumber
#' @export

fb_from_csv <- function(
    file,
    project_name,
    project_dir = NULL,
    markers,
    keys = character(0),
    dr = list(),
    clusters = character(0),
    labels = NULL,
    transformed = TRUE,
    cytometer = c("flow", "spectral", "mass"),
    cofactor = NA,
    transformed_file = NULL,
    zero_offset = TRUE,
    step_id = NULL,
    method = NULL,
    verbose = 1
) {
  assertFileExists(file)
  if (!is.null(transformed_file)) {
    assertFileExists(transformed_file)
    transformed <- TRUE
  }
  assertFlag(zero_offset)
  assertString(project_name, min.chars = 1)
  if (!is.null(project_dir)) assertDirectoryExists(project_dir)
  assertDataFrame(markers, min.rows = 1)
  if (!"column" %in% colnames(markers))
    stop("markers needs a column 'column'.", call. = FALSE)
  assertList(dr)
  assertCharacter(clusters)
  assertDataFrame(labels, null.ok = TRUE)
  assertFlag(transformed)
  cytometer <- match.arg(cytometer)
  assertNumber(cofactor, na.ok = TRUE, lower = 0)

  # ---- what is read, and under which name
  keys <- unlist(keys)
  if (is.null(keys)) keys <- character(0)
  unknown <- setdiff(names(keys), .csv_keys)
  if (length(unknown))
    stop("Unknown key(s): ", fb_first(unknown), ". Keys: ",
         paste(.csv_keys, collapse = ", "), call. = FALSE)
  keys <- keys[!is.na(keys) & nzchar(keys)]
  column <- as.character(markers$column)
  channel <- if ("fcs_colname" %in% colnames(markers))
    as.character(markers$fcs_colname) else column
  channel[is.na(channel) | !nzchar(channel)] <- column[is.na(channel) |
                                                         !nzchar(channel)]
  antigen <- if ("antigen" %in% colnames(markers))
    as.character(markers$antigen) else channel
  antigen[is.na(antigen) | !nzchar(antigen)] <- channel[is.na(antigen) |
                                                          !nzchar(antigen)]
  analysis <- if (length(dr) || length(clusters))
    .analysis_table(dr, clusters) else .analysis_empty()
  used <- c(unname(keys), column, analysis$fcs_colname)
  if (anyDuplicated(used))
    stop("Column(s) used twice: ", fb_first(unique(used[duplicated(used)])),
         call. = FALSE)
  # the names of the columns of the cells
  cell_names <- c(names(keys), channel, analysis$fcs_colname)
  if (anyDuplicated(cell_names))
    stop("Name(s) used twice in the cells: ",
         fb_first(unique(cell_names[duplicated(cell_names)])), call. = FALSE)
  if (is.null(labels))
    labels <- data.frame(fcs_colname = character(0), level = integer(0),
                         label = character(0))
  labels$pheno_col <- if ("pheno_col" %in% colnames(labels))
    .annotation_name(labels$pheno_col) else rep(NA_character_, nrow(labels))

  # ---- the cells
  if (verbose) message("reading ", basename(file))
  header <- names(data.table::fread(file, nrows = 0))
  absent <- setdiff(used, header)
  if (length(absent))
    stop("Column(s) not in the CSV file: ", fb_first(absent, n = 20),
         call. = FALSE)
  tab <- data.table::fread(file, select = used, showProgress = FALSE,
                           data.table = FALSE, check.names = FALSE)
  n <- nrow(tab)
  if (!n) stop("The CSV file holds no cell.", call. = FALSE)
  text <- names(tab)[!vapply(tab, is.numeric, logical(1))]
  text <- setdiff(text, analysis$fcs_colname[analysis$type == "cluster"])
  if (length(text))
    stop("Column(s) that do not hold numbers: ", fb_first(text, n = 20),
         call. = FALSE)

  # ---- the transformed values of the markers, from the second file
  is_marker <- seq_along(channel) %in% which_is_marker(antigen)
  source_file <- rep(basename(file), length(channel))
  offsets <- data.frame(offset = rep(NA_real_, length(channel)),
                        method = NA_character_, n = NA_integer_)
  asinh_fit <- data.frame(cofactor = rep(NA_real_, length(channel)),
                          r2 = NA_real_, slope = NA_real_,
                          intercept = NA_real_)
  pairs <- NULL
  if (!is.null(transformed_file)) {
    # the cells shown by the report: the same for every marker
    shown <- if (n > 3000)
      sort(withr::with_seed(1, sample.int(n, 3000))) else seq_len(n)
    if (verbose) message("reading ", basename(transformed_file))
    header2 <- names(data.table::fread(transformed_file, nrows = 0))
    if (!setequal(header, header2))
      stop("The two CSV files do not have the same columns: ",
           fb_first(c(setdiff(header, header2), setdiff(header2, header))),
           call. = FALSE)
    tab2 <- data.table::fread(
      transformed_file, select = column[is_marker], showProgress = FALSE,
      data.table = FALSE, check.names = FALSE
    )
    if (nrow(tab2) != n)
      stop("The two CSV files do not have the same number of cells: ", n,
           " and ", nrow(tab2), ".", call. = FALSE)
    text <- names(tab2)[!vapply(tab2, is.numeric, logical(1))]
    if (length(text))
      stop("Column(s) of the transformed file that do not hold numbers: ",
           fb_first(text, n = 20), call. = FALSE)
    for (k in which(is_marker)) {
      x <- tab[[column[k]]]
      y <- tab2[[column[k]]]
      if (!.csv_aligned(x, y))
        stop("Column '", column[k], "': the cells of the two CSV files are ",
             "not in the same order (or they are not the same cells).",
             call. = FALSE)
      off <- if (zero_offset) .csv_zero_offset(x, y) else
        list(offset = 0, method = "not asked", n = 0L)
      offsets[k, ] <- list(off$offset, off$method, as.integer(off$n))
      af <- .csv_asinh_fit(x, y)
      asinh_fit[k, ] <- list(af$cofactor, af$r2, af$slope, af$intercept)
      pairs <- rbind(pairs, data.frame(
        fcs_colname = channel[k], linear = x[shown], transformed = y[shown],
        stringsAsFactors = FALSE
      ))
      tab[[column[k]]] <- y - off$offset
      source_file[k] <- basename(transformed_file)
    }
    rm(tab2)
  }

  file_no <- if ("file_no" %in% names(keys))
    .csv_whole(tab[[keys[["file_no"]]]], keys[["file_no"]], 1) else
      rep(1L, n)
  if ("cell_no" %in% names(keys)) {
    cell_no <- .csv_whole(tab[[keys[["cell_no"]]]], keys[["cell_no"]], 1)
    twice <- duplicated(data.frame(file_no, cell_no))
    if (any(twice))
      stop(sum(twice), " cell(s) appear twice (same file_no and cell_no).",
           call. = FALSE)
  } else {
    cell_no <- stats::ave(integer(n), file_no, FUN = seq_along)
  }
  # the cells in the order of the files, the order of the CSV file in a file
  ord <- order(file_no, method = "radix")
  files <- sort(unique(file_no))
  first <- match(files, file_no)

  # ---- one row per file
  name_labels <- .csv_key_labels(labels, "file_no", keys["file_no"])
  sample_id <- if (!is.null(name_labels))
    unname(name_labels[as.character(files)]) else rep(NA_character_,
                                                     length(files))
  unnamed <- is.na(sample_id) | !nzchar(sample_id)
  sample_id[unnamed] <- sprintf(
    paste0("file_%0", nchar(max(files)), "d"), files[unnamed])
  if (anyDuplicated(sample_id))
    stop("Two files have the same name: ",
         fb_first(unique(sample_id[duplicated(sample_id)])), call. = FALSE)
  pheno <- data.frame(
    file_name = sample_id, sample_id = sample_id,
    TOT = tabulate(match(file_no, files), length(files)),
    stringsAsFactors = FALSE
  )
  codes <- list()
  dictionary <- .label_table(flowBunch())
  for (key in c("batch_no", "condition_no")) {
    col <- sub("_no$", "", key)
    if (!key %in% names(keys)) {
      pheno[[col]] <- if (col == "batch") "batch01" else "group_A"
      next
    }
    x <- .csv_whole(tab[[keys[[key]]]], keys[[key]], 0)
    mixed <- vapply(split(x, factor(file_no, files)),
                    function(v) length(unique(v)) > 1, logical(1))
    if (any(mixed))
      stop("Column '", keys[[key]], "' (", key, ") changes within file(s) ",
           fb_first(files[mixed]), ": it must be the same for all the cells ",
           "of a file.", call. = FALSE)
    codes[[key]] <- x
    given <- .csv_key_labels(labels, key, keys[[key]])
    levels <- sort(unique(x))
    text <- if (is.null(given)) rep(NA_character_, length(levels)) else
      unname(given[as.character(levels)])
    no_text <- is.na(text) | !nzchar(text)
    text[no_text] <- as.character(levels[no_text])
    if (anyDuplicated(text))
      stop("Two codes of ", key, " have the same label: ",
           fb_first(unique(text[duplicated(text)])), call. = FALSE)
    pheno[[col]] <- text[match(x[first], levels)]
    dictionary <- rbind(dictionary, data.frame(
      pheno_col = col, fcs_colname = key, level = levels, label = text,
      stringsAsFactors = FALSE
    ))
  }
  pheno$file_is_ref <- ""
  pheno$batch_is_ref <- ""
  pheno$file_no <- as.integer(files)
  dictionary <- rbind(dictionary, data.frame(
    pheno_col = "sample_id", fcs_colname = "file_no", level = as.integer(files),
    label = sample_id, stringsAsFactors = FALSE
  ))

  # ---- the values of the cells
  cells <- data.frame(file_no = file_no[ord], cell_no = cell_no[ord])
  for (key in names(codes)) cells[[key]] <- codes[[key]][ord]
  for (k in seq_along(column)) {
    cells[[channel[k]]] <- as.numeric(tab[[column[k]]])[ord]
  }
  for (k in seq_len(nrow(analysis))) {
    ch <- analysis$fcs_colname[k]
    x <- tab[[ch]]
    if (analysis$type[k] == "cluster") {
      if (!is.numeric(x)) {
        number <- suppressWarnings(as.numeric(x))
        bad <- is.na(number) & !is.na(x) & nzchar(trimws(x))
        if (any(bad))
          stop("Clustering column '", ch, "' must hold whole numbers, found ",
               fb_first(unique(x[bad])), call. = FALSE)
        x <- number
      }
      one <- .cluster_codes(x[ord], ch, labels)
      cells[[ch]] <- one$codes
      dictionary <- rbind(dictionary, one$dictionary)
      if (one$n_empty)
        warning("Clustering '", ch, "': ", one$n_empty, " cell(s) without ",
                "cluster, coded 0.", call. = FALSE)
    } else {
      x <- as.numeric(x)[ord]
      lost <- !is.finite(x)
      x[lost] <- NA_real_
      cells[[ch]] <- x
      if (any(lost))
        warning("Column '", ch, "': ", sum(lost), " empty coordinate(s).",
                call. = FALSE)
    }
  }
  empty <- vapply(channel, function(ch) sum(!is.finite(cells[[ch]])),
                  numeric(1))
  if (any(empty > 0))
    warning("Empty value(s) in the marker column(s): ",
            fb_first(paste0(channel[empty > 0], " (", empty[empty > 0], ")")),
            call. = FALSE)
  rm(tab)
  unused <- setdiff(clusters, labels$fcs_colname)
  if (nrow(labels) && length(unused))
    warning("No label given for the clustering(s): ", fb_first(unused),
            call. = FALSE)

  # ---- the flowBunch
  fb <- flowBunch()
  fb@storage$basen <- project_name
  fb@storage$dirn <- project_dir
  fb@panel <- data.frame(
    fcs_colname = channel, antigen = antigen,
    guess_antigen = guess_antigen(antigen), comment = "",
    stringsAsFactors = FALSE
  )
  fb@pheno <- pheno[c("file_no", setdiff(names(pheno), "file_no"))]
  fb@input$source <- "csv"
  fb@input$files <- normalizePath(file, winslash = "/", mustWork = TRUE)
  if (!is.null(transformed_file))
    fb@input$transformed_file <- normalizePath(transformed_file, winslash = "/",
                                               mustWork = TRUE)
  fb@input$dirn <- project_dir
  tr_method <- if (transformed) "none" else "asinh"
  if (is.na(cofactor))
    cofactor <- switch(cytometer, mass = 5, flow = 500, spectral = 6000)
  fb <- suppressMessages(fb_tr_set_params(
    fb, transf_method = tr_method,
    transf_params = if (transformed) NA else cofactor
  ))
  rownames(cells) <- NULL
  fb@exprs <- cells
  fb@options$transformed <- transformed
  rownames(dictionary) <- NULL
  fb@label <- dictionary
  analysis <- .analysis_normalize(analysis)
  fb@analysis <- analysis
  once <- !duplicated(analysis$name)
  fb@analysis_info <- do.call(rbind, c(
    list(.analysis_info_empty()),
    Map(function(nm, ty) {
      .analysis_info_row(nm, ty, step_id = step_id, source = "import",
                         method = method)
    }, analysis$name[once], analysis$type[once])
  ))
  rownames(fb@analysis_info) <- NULL
  fb@histo <- c(fb@histo, list(
    "from_csv", basename(file), nrow(cells), length(files), names(keys)
  ))

  counts <- data.frame(
    file_no = fb@pheno$file_no, sample_id = fb@pheno$sample_id,
    cells = fb@pheno$TOT, stringsAsFactors = FALSE
  )
  if ("batch_no" %in% names(codes)) counts$batch <- fb@pheno$batch
  if ("condition_no" %in% names(codes)) counts$condition <- fb@pheno$condition
  if (verbose)
    message(sprintf("%d cells of %d file(s), %d marker(s)", nrow(cells),
                    length(files), length(channel)))
  channels <- data.frame(
    fcs_colname = channel, antigen = antigen, marker = is_marker,
    source = source_file, offset = offsets$offset,
    offset_method = offsets$method, offset_n = offsets$n,
    distinct = vapply(channel, function(ch) length(unique(cells[[ch]])),
                      integer(1), USE.NAMES = FALSE),
    asinh_cofactor = asinh_fit$cofactor, asinh_r2 = asinh_fit$r2,
    asinh_slope = asinh_fit$slope, asinh_intercept = asinh_fit$intercept,
    stringsAsFactors = FALSE
  )
  list(fb = fb, counts = counts, analysis = analysis, dictionary = dictionary,
       channels = channels, pairs = pairs)
}
