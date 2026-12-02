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


# Add to the dictionary the values of the pheno columns `cols` (all the files,
# not only the sampled ones) and of file_no. A level given once is never
# changed: a value met later gets the next integer. Values are numbered in
# alphabetical order the first time. A value is empty only for files in
# `planned` = FALSE.
.update_dictionary <- function(
    fb,
    cols,
    planned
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
    value <- fb_text(pheno[[col]])
    if (any(is.na(value) & planned)) {
      stop("Column '", col, "' is empty for file(s) to export: ",
           fb_first(pheno$file_name[is.na(value) & planned]), call. = FALSE)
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
#'   byte order mark.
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
  paths <- file.path(dir, paste0(fcs_colnames, ".csv"))
  for (k in seq_along(fcs_colnames)) {
    one <- lab[lab$fcs_colname == fcs_colnames[k], , drop = FALSE]
    one <- one[order(one$level), ]
    out <- data.frame(value = one$level, label = one$label,
                      stringsAsFactors = FALSE)
    write.csv(out, paths[k], row.names = FALSE, fileEncoding = "UTF-8")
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
#'   compensate each file with its own matrix, and write the cells to FCS files:
#'   a single file for all the cells, one file per batch, per condition, or one
#'   file per FCS file.
#'
#' @details The files hold the channels of the panel, then file_no (the number
#'   of the file in pheno, see \code{\link{fb_freeze_file_no}}), cell_no (the
#'   row of the event in its original FCS file) and, for each pheno column of
#'   \code{annotate}, a channel \code{<column>_no} with an integer code >= 1.
#'   The codes are kept in the dictionary of the flowBunch (slot label): a code
#'   is given once and never changes, and a new value gets the next one.
#'
#'   The events drawn for a file depend on the seed and its file_no only (same
#'   draws as \code{\link{fb_load_cells}}), so they are the same whatever the
#'   grouping. A file without compensation matrix is exported as it is, with a
#'   warning. The SPILL keyword is not kept: the values are compensated.
#'   Nothing is left on disk when an error stops the export.
#'
#' @param fb a flowBunch.
#' @param counts_col string, the pheno column holding the number of cells to
#'   draw in each file (whole numbers >= 0).
#' @param outdir string, output folder for the FCS files.
#' @param by string, how the cells are grouped in files: "all", "batch",
#'   "condition" or "file".
#' @param batch_col,condition_col strings, pheno columns of the batch and of the
#'   condition (needed by \code{by} and used by default in \code{annotate}).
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
#' @return a list: fb (the flowBunch with file_no, the dictionary and the
#'   history updated: it is not saved), files (paths written), manifest (one row
#'   per file of pheno), dictionary, seed, astrolabe (paths written).
#' @importFrom checkmate assertClass assertString assertFlag assertCharacter
#' @importFrom flowCore read.FCS write.FCS flowFrame
#' @export

fb_export_fcs <- function(
    fb,
    counts_col,
    outdir,
    by = c("all", "batch", "condition", "file"),
    batch_col = "batch",
    condition_col = "condition",
    annotate = NULL,
    seed,
    fcs_colnames,
    transform = FALSE,
    astrolabe_dir = NULL,
    name = fb@storage$basen,
    overwrite = FALSE,
    verbose = 1
) {
  assertClass(fb, "flowBunch")
  assertString(counts_col)
  assertString(outdir)
  assertString(batch_col, null.ok = TRUE)
  assertString(condition_col, null.ok = TRUE)
  assertCharacter(annotate, null.ok = TRUE)
  assertFlag(transform)
  assertString(astrolabe_dir, null.ok = TRUE)
  assertString(name, min.chars = 1)
  assertFlag(overwrite)
  by <- match.arg(by)
  if (missing(fcs_colnames)) fcs_colnames <- fb@panel$fcs_colname
  if (missing(seed)) {
    seed <- sample.int(2^15, 1)
  } else {
    checkmate::assertIntegerish(seed, len = 1)
  }

  # numbers of the files, and what to draw
  fb <- fb_freeze_file_no(fb, verbose = 0)
  pheno <- fb@pheno
  n_files <- nrow(pheno)
  counts <- .counts_from_pheno(fb, counts_col)
  planned <- counts > 0
  if (!any(planned)) stop("No cell planned in '", counts_col, "'.", call. = FALSE)

  # the grouping, and the columns appended
  group_col <- switch(by, batch = batch_col, condition = condition_col)
  if (by %in% c("batch", "condition") &&
      (is.null(group_col) || !group_col %in% colnames(pheno))) {
    stop("Grouping by ", by, " needs a column of pheno: '",
         if (is.null(group_col)) "" else group_col, "' not found.",
         call. = FALSE)
  }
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
  dictionary <- .update_dictionary(fb, annotate, planned)
  group_value <- switch(
    by,
    all = rep("all", n_files),
    batch = fb_text(pheno[[batch_col]]),
    condition = fb_text(pheno[[condition_col]]),
    file = tools::file_path_sans_ext(basename(pheno$file_name))
  )
  if (any(is.na(group_value) & planned))
    stop("Empty ", by, " for file(s) to export: ",
         fb_first(pheno$file_name[is.na(group_value) & planned]), call. = FALSE)
  group_value[!planned] <- NA_character_
  if (by == "file" && anyDuplicated(group_value[planned]))
    stop("Two files have the same name: ",
         fb_first(group_value[planned][duplicated(group_value[planned])]),
         call. = FALSE)
  groups <- sort(unique(group_value[!is.na(group_value)]))
  safe <- .safe_label(groups)
  if (anyDuplicated(safe))
    stop("Two groups give the same file name: ",
         paste(groups[safe %in% safe[duplicated(safe)]], collapse = ", "),
         call. = FALSE)
  out_names <- switch(
    by,
    all = paste0(name, "_all.fcs"),
    batch = paste0(name, "_batch_", safe, ".fcs"),
    condition = paste0(name, "_condition_", safe, ".fcs"),
    file = paste0(safe, "_sampled.fcs")
  )
  out_paths <- file.path(outdir, out_names)
  if (!overwrite && any(file.exists(out_paths)))
    stop("File(s) exist: ", fb_first(basename(out_paths[file.exists(out_paths)])),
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
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  file_seeds <- .file_seeds(seed, max(pheno$file_no))
  manifest <- data.frame(
    file_no = pheno$file_no, file_name = pheno$file_name, group = group_value,
    output = NA_character_, planned = counts, obtained = 0L,
    events = NA_integer_, seed = file_seeds[pheno$file_no],
    compensation = ifelse(planned, NA_character_, "not read"),
    stringsAsFactors = FALSE
  )
  codes <- lapply(stats::setNames(annotate, channels), function(col) {
    lab <- dictionary[dictionary$fcs_colname == .no_channel(col), ]
    lab$level[match(fb_text(pheno[[col]]), lab$label)]
  })
  written <- character(0)
  done <- FALSE
  on.exit(if (!done) unlink(written), add = TRUE)
  for (g in seq_along(groups)) {
    rows <- which(group_value == groups[g])
    parts <- vector("list", length(rows))
    for (k in seq_along(rows)) {
      i <- rows[k]
      if (verbose) message(sprintf("reading FCS %s", basename(pheno$file_name[i])))
      ff <- do.call("read.FCS", c(paths[i], read_options))
      manifest$events[i] <- nrow(ff)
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
      extra <- cbind(
        file_no = pheno$file_no[i], cell_no = cell_idx,
        do.call(cbind, lapply(codes, function(v) rep(v[i], length(cell_idx))))
      )
      parts[[k]] <- cbind(mat, extra)
      manifest$obtained[i] <- length(cell_idx)
      manifest$output[i] <- out_names[g]
    }
    mat <- do.call(rbind, parts)
    rm(parts)
    if (transform) mat <- .transform_columns(fb, mat, fcs_colnames)
    if (max(mat[, "cell_no"]) > 2^24)
      stop("An FCS file holds floating point numbers: the row of an event ",
           "cannot be written exactly beyond 16,777,216.", call. = FALSE)
    .write_fcs_export(fb, mat, out_paths[g], fcs_colnames, seed, transform,
                     manifest$compensation[rows])
    written <- c(written, out_paths[g])
    if (verbose)
      message(sprintf("wrote %s (%d cells)", out_names[g], nrow(mat)))
  }

  # the flowBunch, and the dictionary for Astrolabe
  fb@label <- dictionary
  fb@histo <- c(fb@histo, list(
    "export_fcs", by, counts_col, seed, length(written), annotate
  ))
  astrolabe <- character(0)
  if (!is.null(astrolabe_dir))
    astrolabe <- fb_astrolabe_export(fb, astrolabe_dir)
  unc <- manifest$compensation %in% c("no matrix", "not a matrix")
  if (any(unc))
    warning(sum(unc), " file(s) exported without compensation (no usable ",
            "matrix): ", fb_first(basename(manifest$file_name[unc])),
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
    compensation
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
  ff@description <- desc[kept]
  # Write
  write.FCS(ff, path, delimiter = "\f")
  invisible(path)
}
