# Export of the sampled cells to FCS files, with the information of pheno
# appended as integer channels and a dictionary to read them back.


# ---- dictionary ------------------------------------------------------------

# the name of the channel that holds the integer code of a pheno column:
# <pheno column>_no (a column already ending in _no keeps its name)
.no_channel <- function(
    pheno_col
) {
  ifelse(grepl("_no$", pheno_col), pheno_col, paste0(pheno_col, "_no"))
}


# the dictionary of the flowBunch, with the four columns pheno_col, fcs_colname,
# level (integer >= 1) and label (text); older flowBunches have no pheno_col
.label_table <- function(
    fb
) {
  lab <- fb@label
  if (is.null(lab) || !nrow(lab)) {
    return(data.frame(
      pheno_col = character(0), fcs_colname = character(0),
      level = integer(0), label = character(0), stringsAsFactors = FALSE
    ))
  }
  if (!"pheno_col" %in% colnames(lab)) lab$pheno_col <- NA_character_
  lab <- lab[c("pheno_col", "fcs_colname", "level", "label")]
  lab$pheno_col <- as.character(lab$pheno_col)
  lab$fcs_colname <- as.character(lab$fcs_colname)
  lab$level <- as.integer(lab$level)
  lab$label <- as.character(lab$label)
  rownames(lab) <- NULL
  lab
}


# the text of a pheno column, NA when the value is empty: NA, blank, or the text
# "NA"
.value_or_na <- function(
    x
) {
  value <- fb_text(x)
  value[!is.na(value) & value == "NA"] <- NA_character_
  value
}


# Add to the dictionary the values of the pheno columns `cols` (all the files,
# not only the sampled ones) and of file_no. A level given once is never
# changed: a value met later gets the next integer. Values are numbered from 1
# in alphabetical order the first time; a column with an empty value gets the
# level 0, label "NA".
.update_dictionary <- function(
    fb,
    cols
) {
  lab <- .label_table(fb)
  pheno <- fb@pheno
  for (col in cols) {
    channel <- .no_channel(col)
    old <- lab[lab$fcs_colname == channel, , drop = FALSE]
    if (nrow(old) && any(is.na(old$pheno_col) | old$pheno_col != col)) {
      stop("The channel '", channel, "' already holds labels of another ",
           "source (", paste(unique(old$pheno_col), collapse = ", "),
           "), not of pheno column '", col, "'.", call. = FALSE)
    }
    value <- .value_or_na(pheno[[col]])
    if (anyNA(value) && !"NA" %in% old$label) {
      lab <- rbind(lab, data.frame(
        pheno_col = col, fcs_colname = channel, level = 0L, label = "NA",
        stringsAsFactors = FALSE
      ))
    }
    new <- setdiff(sort(unique(value[!is.na(value)])), old$label)
    if (length(new)) {
      lab <- rbind(lab, data.frame(
        pheno_col = col, fcs_colname = channel,
        level = max(c(0L, old$level)) + seq_along(new), label = new,
        stringsAsFactors = FALSE
      ))
    }
  }
  # file_no: the label is the name of the sample, always up to date
  name_col <- if ("sample_id" %in% colnames(pheno)) "sample_id" else "file_name"
  lab <- lab[lab$fcs_colname != "file_no", , drop = FALSE]
  lab <- rbind(lab, data.frame(
    pheno_col = name_col, fcs_colname = "file_no",
    level = as.integer(pheno$file_no),
    label = as.character(pheno[[name_col]]), stringsAsFactors = FALSE
  )[order(pheno$file_no), ])
  rownames(lab) <- NULL
  lab
}


#' @title fb_astrolabe_export
#'
#' @description Write the dictionary of the appended channels in the format
#'   asked by Astrolabe: one CSV file per channel, named <channel>.csv, with the
#'   columns value (the integer code) and label (the text), UTF-8, without
#'   byte order mark. When a channel has several annotations (several pheno_col
#'   in the dictionary), <channel>.csv holds the first one and each of the
#'   others is written to <annotation>/<channel>.csv.
#'
#' @param fb a flowBunch.
#' @param dir string, output folder (created if needed).
#' @param fcs_colnames character, the channels to write. All the channels of
#'   the dictionary by default.
#'
#' @return the paths of the files written.
#' @importFrom checkmate assertClass assertString assertCharacter
#' @importFrom utils write.csv
#' @export

fb_astrolabe_export <- function(
    fb,
    dir,
    fcs_colnames = NULL
) {
  assertClass(fb, "flowBunch")
  assertString(dir)
  assertCharacter(fcs_colnames, null.ok = TRUE)
  lab <- .label_table(fb)
  if (is.null(fcs_colnames)) fcs_colnames <- unique(lab$fcs_colname)
  unknown <- setdiff(fcs_colnames, lab$fcs_colname)
  if (length(unknown))
    stop("No labels for channel(s): ", paste(unknown, collapse = ", "),
         call. = FALSE)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  paths <- character(0)
  for (channel in fcs_colnames) {
    rows <- lab[lab$fcs_colname == channel, , drop = FALSE]
    annotations <- unique(rows$pheno_col)
    for (k in seq_along(annotations)) {
      one <- rows[rows$pheno_col %in% annotations[k], , drop = FALSE]
      one <- one[order(one$level), ]
      folder <- if (k == 1) dir else
        file.path(dir, .safe_label(paste(annotations[k])))
      dir.create(folder, recursive = TRUE, showWarnings = FALSE)
      path <- file.path(folder, paste0(channel, ".csv"))
      out <- data.frame(value = one$level, label = one$label,
                        stringsAsFactors = FALSE)
      write.csv(out, path, row.names = FALSE, fileEncoding = "UTF-8")
      paths <- c(paths, path)
    }
  }
  paths
}


# ---- export ----------------------------------------------------------------

# a name that can be part of a file name
.safe_label <- function(
    x
) {
  gsub("[^A-Za-z0-9._-]+", "_", x)
}


# compensate a flowFrame with its own matrix; the status says what happened
.compensate_own <- function(
    ff,
    requested
) {
  if (!requested) return(list(ff = ff, status = "not requested"))
  spill <- suppressWarnings(ff_get_compensation(ff))
  if (is.matrix(spill))
    return(list(ff = flowCore::compensate(ff, spill), status = "applied"))
  list(ff = ff, status = if (is.null(spill)) "no matrix" else "not a matrix")
}


#' @title fb_export_fcs
#'
#' @description Draw in each FCS file of a flowBunch the number of cells planned
#'   in a pheno column (for instance made by \code{\link{fb_alloc_files}}),
#'   compensate each file with its own matrix, keep the cells in the flowBunch
#'   and write them to FCS files: a single file for all the cells, one file per
#'   batch, per condition, per condition and batch, or one file per FCS file.
#'   With \code{outdir = NULL}, no FCS file is written: the cells are only kept
#'   in the flowBunch.
#'
#' @details The cells kept in the flowBunch (slot exprs) are the channels of the
#'   panel, file_no and cell_no, in the order of the files of pheno, whatever
#'   the grouping: the same seed gives the same cells. They are transformed when
#'   \code{transform} is TRUE (and \code{options$transformed} says so). The
#'   pheno columns are not appended to them: each cell is linked to its row of
#'   pheno by file_no. The analyses of the flowBunch (slots analysis and
#'   analysis_info) are dropped, as they describe other cells.
#'
#'   The files hold the channels of the panel, then file_no (the number
#'   of the file in pheno, see \code{\link{fb_freeze_file_no}}), cell_no (the
#'   row of the event in its original FCS file) and, for each pheno column of
#'   \code{annotate}, a channel \code{<column>_no} with an integer code >= 0.
#'   The codes are kept in the dictionary of the flowBunch (slot label): a code
#'   is given once and never changes, and a new value gets the next one, from 1.
#'   An empty value (NA, blank or the text "NA") has the code 0 and the label
#'   "NA"; it never leaves a file out.
#'
#'   The events drawn for a file depend on the seed and its file_no only (same
#'   draws as \code{\link{fb_load_cells}}), so they are the same whatever the
#'   grouping. A file without compensation matrix is exported as it is, with a
#'   warning. The SPILL keyword is not kept: the values are compensated. The
#'   files get the cytometer model ($CYT) of the flowBunch when it has one
#'   (\code{\link{fb_cytometer_model}}); with \code{by = "file"}, each file
#'   also gets the $TIMESTEP of its source FCS file, to read the Time channel.
#'   Nothing is left on disk when an error stops the export.
#'
#'   The files are named \code{<name>_<batch>.fcs}, \code{<name>_<condition>.fcs}
#'   or \code{<name>_<condition>_<batch>.fcs}; \code{<name>_all.fcs} for "all"
#'   and \code{<file>_sampled.fcs} for "file". Characters other than letters,
#'   digits, ".", "_" and "-" become "_". Two groups that would get the same
#'   name, ignoring the case, stop the export.
#'
#'   Files with an empty value in a column used by the grouping (the condition
#'   for "condition", the batch for "batch", both for "condition_batch") form the
#'   group "NA". With \code{exclude_empty}, they are left out instead, with a
#'   warning: they are not read, and the manifest says why. "all" and "file" use
#'   no column. To leave out chosen files, give them a count of 0.
#'
#' @param fb a flowBunch.
#' @param counts_col string, the pheno column holding the number of cells to
#'   draw in each file (whole numbers >= 0).
#' @param outdir string, output folder for the FCS files, or NULL to write no
#'   FCS file (by, the columns of the grouping, exclude_empty, annotate and
#'   astrolabe_dir are then not used).
#' @param by string, how the cells are grouped in files: "all", "batch",
#'   "condition", "condition_batch" (one file for each condition and batch that
#'   have cells) or "file".
#' @param batch_col,condition_col strings, pheno columns of the batch and of the
#'   condition (needed by \code{by} and used by default in \code{annotate}).
#' @param exclude_empty logical, leave out the files with an empty value in a
#'   column of the grouping.
#' @param annotate character, pheno columns appended as integer channels. By
#'   default batch_col and condition_col, when they are in pheno.
#' @param seed integer, master random seed. One is drawn when missing, and
#'   returned.
#' @param fcs_colnames character, the channels to export (the panel by default).
#' @param transform logical, apply the transformations of the flowBunch.
#' @param astrolabe_dir string, folder for the dictionary as one CSV file per
#'   channel (see \code{\link{fb_astrolabe_export}}), or NULL for none.
#' @param name string, start of the names of the files.
#' @param overwrite logical, replace files that exist.
#' @param verbose integer, verbosity level.
#'
#' @return a list: fb (the flowBunch with file_no, the cells, the dictionary
#'   and the history updated: it is not saved; write it with
#'   \code{fb_write(write_exprs = TRUE)} to keep the cells), files (paths
#'   written), manifest (one row
#'   per file of pheno; excluded says why a file with cells planned was left
#'   out, and its planned count is then 0), dictionary, seed, astrolabe (paths
#'   written).
#' @importFrom checkmate assertClass assertString assertFlag assertCharacter
#' @importFrom flowCore read.FCS write.FCS flowFrame
#' @export

fb_export_fcs <- function(
    fb,
    counts_col,
    outdir,
    by = c("all", "batch", "condition", "condition_batch", "file"),
    batch_col = "batch",
    condition_col = "condition",
    annotate = NULL,
    seed,
    fcs_colnames,
    transform = FALSE,
    astrolabe_dir = NULL,
    name = fb@storage$basen,
    overwrite = FALSE,
    verbose = 1,
    exclude_empty = FALSE
) {
  assertClass(fb, "flowBunch")
  assertFlag(exclude_empty)
  assertString(counts_col)
  assertString(outdir, null.ok = TRUE)
  assertString(batch_col, null.ok = TRUE)
  assertString(condition_col, null.ok = TRUE)
  assertCharacter(annotate, null.ok = TRUE)
  assertFlag(transform)
  assertString(astrolabe_dir, null.ok = TRUE)
  assertString(name, min.chars = 1)
  assertFlag(overwrite)
  by <- match.arg(by)
  write_fcs <- !is.null(outdir)
  if (!write_fcs) {
    # the cells are only kept: no grouping, no channel appended
    by <- "all"
    exclude_empty <- FALSE
    annotate <- character(0)
    astrolabe_dir <- NULL
  }
  if (missing(fcs_colnames)) fcs_colnames <- fb@panel$fcs_colname
  if (missing(seed)) {
    seed <- sample.int(2^15, 1)
  } else {
    checkmate::assertIntegerish(seed, len = 1)
  }

  # numbers of the files, and what to draw
  fb <- fb_freeze_file_no(fb, verbose = 0)
  # the analyses describe the cells held before: they are dropped with them
  dropped <- unique(fb_analysis(fb)$name)
  if (length(dropped)) fb <- fb_drop_analysis(fb, dropped)
  pheno <- fb@pheno
  n_files <- nrow(pheno)
  counts <- .counts_from_pheno(fb, counts_col)
  planned <- counts > 0
  if (!any(planned)) stop("No cell planned in '", counts_col, "'.", call. = FALSE)

  # the columns of the grouping, and their values
  group_cols <- switch(
    by,
    batch = list(batch = batch_col),
    condition = list(condition = condition_col),
    condition_batch = list(condition = condition_col, batch = batch_col),
    list()
  )
  reason <- rep(NA_character_, n_files)
  values <- list()
  for (what in names(group_cols)) {
    col <- group_cols[[what]]
    if (is.null(col) || !col %in% colnames(pheno))
      stop("Grouping by ", by, " needs a column of pheno: '",
           if (is.null(col)) "" else col, "' not found.", call. = FALSE)
    value <- .value_or_na(pheno[[col]])
    empty <- is.na(value)
    value[empty] <- "NA"
    values[[what]] <- value
    if (!exclude_empty) next
    reason[empty] <- ifelse(
      is.na(reason[empty]), paste("empty", what),
      paste(reason[empty], "and", what)
    )
  }
  excluded <- planned & !is.na(reason)
  reason[!excluded] <- NA_character_
  excluded_cells <- sum(counts[excluded])
  planned[excluded] <- FALSE
  counts[excluded] <- 0L
  if (!any(planned))
    stop("No file left to export: every file with cells planned has an ",
         paste(unique(reason[excluded]), collapse = " or an "), ".",
         call. = FALSE)

  # the columns appended
  if (is.null(annotate)) {
    annotate <- intersect(c(batch_col, condition_col), colnames(pheno))
  }
  annotate <- setdiff(unique(annotate), "file_no")
  if (any(annotate == "cell_no"))
    stop("cell_no is added by the export: remove it from annotate.",
         call. = FALSE)
  if (any(!annotate %in% colnames(pheno)))
    stop("Not in pheno: ", paste(setdiff(annotate, colnames(pheno)),
                                 collapse = ", "), call. = FALSE)
  channels <- .no_channel(annotate)
  all_names <- c(fcs_colnames, "file_no", "cell_no", channels)
  if (anyDuplicated(all_names))
    stop("Channel name(s) used twice: ",
         paste(unique(all_names[duplicated(all_names)]), collapse = ", "),
         call. = FALSE)

  # the dictionary is made first: a problem stops before any file is read
  dictionary <- .update_dictionary(fb, annotate)
  if (!length(values)) {
    values <- list(if (by == "all") {
      rep("all", n_files)
    } else {
      tools::file_path_sans_ext(basename(pheno$file_name))
    })
  }
  # a group is told by its values, never by the text of its name: with "_"
  # between them, a_b + c and a + b_c would be mixed
  group_key <- do.call(paste, c(unname(values), sep = "\r"))
  group_label <- do.call(paste, c(unname(values), sep = " / "))
  stem <- do.call(paste, c(lapply(unname(values), .safe_label), sep = "_"))
  group_key[!planned] <- NA_character_
  group_label[!planned] <- NA_character_
  if (by == "file" && anyDuplicated(group_key[planned]))
    stop("Two files have the same name: ",
         fb_first(group_key[planned][duplicated(group_key[planned])]),
         call. = FALSE)
  groups <- sort(unique(group_key[!is.na(group_key)]))
  first <- match(groups, group_key)
  # the case is ignored: Windows does not tell the files apart
  twice <- tolower(stem[first])
  if (anyDuplicated(twice))
    stop("Two groups give the same file name: ",
         paste(group_label[first][twice %in% twice[duplicated(twice)]],
               collapse = ", "),
         call. = FALSE)
  out_names <- if (!write_fcs) {
    rep(NA_character_, length(groups))
  } else if (by == "file") {
    paste0(stem[first], "_sampled.fcs")
  } else {
    paste0(name, "_", stem[first], ".fcs")
  }
  out_paths <- if (write_fcs) file.path(outdir, out_names) else out_names
  exist <- write_fcs & file.exists(out_paths)
  if (!overwrite && any(exist))
    stop("File(s) exist: ", fb_first(basename(out_paths[exist])),
         call. = FALSE)

  # every planned file is found, and has the channels (nothing is written yet)
  read_options <- fb@options$read_fcs
  paths <- rep(NA_character_, n_files)
  paths[planned] <- fb_resolve_fcs(fb, pheno$file_name[planned])
  if (anyNA(paths[planned]))
    stop("FCS file(s) not found: ",
         fb_first(pheno$file_name[planned][is.na(paths[planned])]),
         call. = FALSE)
  for (i in which(planned)) {
    head1 <- do.call("read.FCS", c(
      paths[i], utils::modifyList(as.list(read_options), list(which.lines = 1))
    ))
    missing_chn <- is.na(get_channel_idx(fcs_colnames, head1))
    if (any(missing_chn))
      stop(sprintf("file %s: some channels are not found: %s",
                   basename(pheno$file_name[i]),
                   paste(fcs_colnames[missing_chn], collapse = ",")),
           call. = FALSE)
  }

  # export, group by group
  if (write_fcs) dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  file_seeds <- .file_seeds(seed, max(pheno$file_no))
  manifest <- data.frame(
    file_no = pheno$file_no, file_name = pheno$file_name, group = group_label,
    output = NA_character_, planned = counts, obtained = 0L,
    events = NA_integer_, seed = file_seeds[pheno$file_no],
    compensation = ifelse(planned, NA_character_, "not read"),
    excluded = reason, stringsAsFactors = FALSE
  )
  codes <- lapply(stats::setNames(annotate, channels), function(col) {
    lab <- dictionary[dictionary$fcs_colname == .no_channel(col), ]
    value <- .value_or_na(pheno[[col]])
    value[is.na(value)] <- "NA"
    lab$level[match(value, lab$label)]
  })
  written <- character(0)
  done <- FALSE
  on.exit(if (!done) unlink(written), add = TRUE)
  kept <- vector("list", n_files)        # the cells of each file, for exprs
  model <- fb_cytometer_model(fb)
  for (g in seq_along(groups)) {
    rows <- which(group_key == groups[g])
    timestep <- NULL
    parts <- vector("list", length(rows))
    for (k in seq_along(rows)) {
      i <- rows[k]
      if (verbose)
        message(sprintf("reading FCS %s", basename(pheno$file_name[i])))
      ff <- do.call("read.FCS", c(paths[i], read_options))
      manifest$events[i] <- nrow(ff)
      # one file per FCS file: its time step, to read the Time channel
      if (by == "file") timestep <- flowCore::keyword(ff)[["$TIMESTEP"]]
      cell_idx <- .draw_events(
        nrow(ff), counts[i], file_seeds[pheno$file_no[i]], strict = TRUE,
        what = basename(pheno$file_name[i])
      )
      if (length(cell_idx) < nrow(ff)) ff <- ff[cell_idx, ]
      comp <- .compensate_own(ff, isTRUE(fb@options$do_compensate))
      manifest$compensation[i] <- comp$status
      mat <- flowCore::exprs(comp$ff)[
        , get_channel_idx(fcs_colnames, comp$ff), drop = FALSE]
      colnames(mat) <- fcs_colnames
      # the transformations work value by value: per file as on the whole
      if (transform) mat <- .transform_columns(fb, mat, fcs_colnames)
      kept[[i]] <- cbind(mat, file_no = pheno$file_no[i], cell_no = cell_idx)
      manifest$obtained[i] <- length(cell_idx)
      manifest$output[i] <- out_names[g]
      if (!write_fcs) next
      parts[[k]] <- cbind(kept[[i]], do.call(
        cbind, lapply(codes, function(v) rep(v[i], length(cell_idx)))
      ))
    }
    if (!write_fcs) next
    mat <- do.call(rbind, parts)
    rm(parts)
    if (max(mat[, "cell_no"]) > 2^24)
      stop("An FCS file holds floating point numbers: the row of an event ",
           "cannot be written exactly beyond 16,777,216.", call. = FALSE)
    keywords <- list()
    if (!is.na(model)) keywords[["$CYT"]] <- model
    if (length(timestep) == 1 && !is.na(timestep) && nzchar(timestep))
      keywords[["$TIMESTEP"]] <- as.character(timestep)
    .write_fcs_export(fb, mat, out_paths[g], fcs_colnames, seed, transform,
                     manifest$compensation[rows], keywords)
    written <- c(written, out_paths[g])
    if (verbose)
      message(sprintf("wrote %s (%d cells)", out_names[g], nrow(mat)))
  }

  # the flowBunch with its cells (in the order of pheno, whatever the
  # grouping), and the dictionary for Astrolabe
  cells <- as.data.frame(do.call(rbind, kept))
  cells$file_no <- as.integer(cells$file_no)
  cells$cell_no <- as.integer(cells$cell_no)
  rownames(cells) <- NULL
  fb@exprs <- cells
  fb@options$transformed <- transform
  fb@label <- dictionary
  fb@histo <- c(fb@histo, list(
    if (write_fcs) "export_fcs" else "sample_cells",
    by, counts_col, seed, length(written), annotate
  ))
  astrolabe <- character(0)
  if (!is.null(astrolabe_dir))
    astrolabe <- fb_astrolabe_export(fb, astrolabe_dir)
  unc <- manifest$compensation %in% c("no matrix", "not a matrix")
  if (any(unc))
    warning(sum(unc), " file(s) exported without compensation (no usable ",
            "matrix): ", fb_first(basename(manifest$file_name[unc])),
            call. = FALSE)
  if (any(excluded))
    warning(sum(excluded), " file(s) left out of the export (",
            excluded_cells, " planned cells), empty value in a column of the ",
            "grouping: ", fb_first(basename(pheno$file_name[excluded])),
            call. = FALSE)
  done <- TRUE
  list(
    fb = fb, files = written, manifest = manifest, dictionary = dictionary,
    seed = seed, astrolabe = astrolabe
  )
}


# apply the transformations of the flowBunch to the channels of a matrix
.transform_columns <- function(
    fb,
    mat,
    fcs_colnames
) {
  if (is.null(fb@options$transforms))
    stop("Please define direct transformations.", call. = FALSE)
  for (j in fcs_colnames) {
    fun_id <- match(j, names(fb@options$transforms))
    if (!is.na(fun_id)) mat[, j] <- (fb@options$transforms[[fun_id]])(mat[, j])
  }
  mat
}


# write a matrix of cells as an FCS file: description of the channels from the
# panel, and keywords that say what the values are
.write_fcs_export <- function(
    fb,
    mat,
    path,
    fcs_colnames,
    seed,
    transform,
    compensation,
    keywords = list()
) {
  ff <- flowFrame(mat)
  antigen <- fcs_colnames
  if ("antigen" %in% colnames(fb@panel)) {
    a <- as.character(fb@panel$antigen)[match(fcs_colnames, fb@panel$fcs_colname)]
    antigen <- ifelse(is.na(a) | !nzchar(a), fcs_colnames, a)
  }
  ff@parameters@data$desc <- c(antigen, setdiff(colnames(mat), fcs_colnames))
  desc <- ff@description
  # cytoElements keywords
  desc[["CYTOELEMENTS_FLOWBUNCH"]] <- as.character(fb@storage$basen)
  desc[["CYTOELEMENTS_SEED"]] <- as.character(seed)
  desc[["CYTOELEMENTS_COMPENSATED"]] <-
    if (all(compensation == "applied")) "TRUE" else "FALSE"
  desc[["CYTOELEMENTS_TRANSFORMED"]] <- if (transform) "TRUE" else "FALSE"
  # Remove flowCore keywords
  kept <- !grepl("^flowCore_\\$", names(desc))
  kept <- kept & !grepl("(transformation|FILENAME)", names(desc))
  desc <- desc[kept]
  # the cytometer model and the time step of the source files
  for (k in names(keywords)) desc[[k]] <- keywords[[k]]
  ff@description <- desc
  # Write
  write.FCS(ff, path, delimiter = "\f")
  invisible(path)
}
