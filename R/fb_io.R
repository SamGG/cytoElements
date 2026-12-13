# Layout of a flowBunch on disk. A flowBunch is a folder (fb@storage$dirn); the
# files carry the name of the flowBunch (fb@storage$basen) as prefix:
#
#   <dirn>/<name>-meta.json        the flowBunch: every slot but exprs and
#                                  storage (typed JSON, fb_json.R), the list of
#                                  the blocks of the cells and the md5 of the
#                                  xlsx; written last
#   <dirn>/<name>-cells/           the cells (exprs), when written, as .npy
#                                  blocks (fb_cells_store.R)
#   <dirn>/<name>-meta.xlsx        a copy to edit: sheets "pheno" and "panel";
#                                  and, when there are some, "dictionary" and
#                                  "analysis" (see fb_write_meta)
#   <dirn>/backup/                 previous versions of the xlsx and the json
#
# The transformations (functions) are not saved: they are rebuilt from the
# panel when the flowBunch is read. Snapshots written by older versions are
# still read: <name>-flowBunch.rds, and <dirn>/<name>/ holding <name>-meta.xlsx
# and <name>-fcsBunch.RData (see fb_open).

# file name patterns, %s is the name of the flowBunch
FB_META_FMT <- "%s-meta.xlsx"
FB_JSON_FMT <- "%s-meta.json"
FB_RDS_FMT <- "%s-flowBunch.rds"     # older snapshot, read only
FB_RDATA_FMT <- "%s-fcsBunch.RData"  # legacy snapshot, read only
FB_JSON_FORMAT <- "cytoElements flowBunch"
FB_JSON_VERSION <- 2L   # 2: slots analysis, analysis_info (1: procs$analysis)


#' @title fb_file_path
#'
#' @description Give the storage path of the given flowBunch, which is its
#'   folder (the storage dirname). Extra arguments are appended to the path.
#'
#' @param fb flowBunch
#' @param ... string, folders to append to the path.
#'
#' @importFrom checkmate assertClass assertDirectory
#' @export

fb_file_path <- function(
    fb,
    ...
) {
  assertClass(fb, "flowBunch")
  proj_dirname <- fb@storage$dirn
  if (is.null(proj_dirname))
    stop("This flowBunch has no folder yet. Give project_dir to fb_initiate(), ",
         "or set fb@storage$dirn.", call. = FALSE)
  assertDirectory(proj_dirname)
  file.path(proj_dirname, ...)
}


#' @title fb_file_name
#'
#' @description Build a file name from the given flowBunch within the storage
#'   folder. The format string is used to build the file name.
#'
#' @param fb flowBunch
#' @param s_format string, the format used in a sprintf. It eases to build
#'   standardized file names.
#'
#' @importFrom checkmate assertClass assertString
#' @export

fb_file_name <- function(
    fb,
    s_format = NULL
) {
  assertClass(fb, "flowBunch")
  assertString(s_format, null.ok = TRUE)
  if (is.null(s_format)) return(NULL)
  proj_name <- fb@storage$basen
  assertString(proj_name)
  if (!grepl("%s", s_format, fixed = TRUE))
    s_format <- paste0("%s", s_format)
  fb_file_path(fb, sprintf(s_format, proj_name))
}


# Move a file over another one. An existing target is replaced; the move fails
# when the target is open in another program (Excel locks its files).
fb_replace_file <- function(
    tmp,
    file
) {
  ok <- suppressWarnings(file.rename(tmp, file))
  if (!ok)
    stop("Cannot write '", file, "'. Is it open in another program (Excel)? ",
         "Close it and try again.", call. = FALSE)
  invisible(file)
}


# Copy a file to the backup folder beside it, with a time tag in its name, then
# keep the most recent backups of this file only. A previous backup is never
# overwritten (a counter is added when the time tag is the same). The number of
# backups to keep is the option "cytoElements.backups", 5 by default; 0 means
# no backup at all.
fb_backup_file <- function(
    file,
    keep = ce_get_option("backups", 5)
) {
  assertString(file)
  assertFileExists(file)
  assertCount(keep)
  if (keep == 0) return(invisible(NULL))
  backup_dir <- file.path(dirname(file), "backup")
  dir.create(backup_dir, showWarnings = FALSE)
  base <- timetag(basename(file))
  ext <- regmatches(base, regexpr("\\.[^.]*$", base))
  if (length(ext) == 0) ext <- ""
  stem <- sub("\\.[^.]*$", "", base)
  target <- file.path(backup_dir, base)
  k <- 1L
  while (file.exists(target)) {
    k <- k + 1L
    target <- file.path(backup_dir, sprintf("%s-%d%s", stem, k, ext))
  }
  if (!file.copy(file, target))
    stop("Cannot back up '", file, "' to '", target, "'.", call. = FALSE)
  # prune the oldest backups of this file (same stem and same extension: the
  # json and the xlsx of a flowBunch share their stem)
  own_stem <- sub("\\.[^.]*$", "", basename(file))
  files <- list.files(backup_dir, full.names = TRUE)
  files <- files[startsWith(basename(files), paste0(own_stem, "-")) &
                   endsWith(basename(files), ext)]
  if (length(files) > keep) {
    ordered <- files[order(file.info(files)$mtime, files)]
    old <- setdiff(ordered[seq_len(length(files) - keep)], target)
    unlink(old)
  }
  invisible(target)
}


# The sheets of the xlsx that are copies of other slots, those that have rows:
# the dictionary of the codes and the description of the analysis channels.
.meta_extra_sheets <- function(
    fb
) {
  sheets <- list()
  dictionary <- .label_table(fb)
  if (nrow(dictionary)) sheets$dictionary <- dictionary
  analysis <- fb_analysis(fb)
  if (nrow(analysis)) {
    sheets$analysis <- analysis
    sheets$analysis_info <- .xlsx_cell_texts(fb_analysis_info(fb))
  }
  sheets
}

# Excel holds at most 32767 characters in a cell: a longer text (the params of
# a large analysis) is cut, with a note; the json keeps the whole text.
XLSX_MAX_CHARS <- 32767L
.xlsx_cell_texts <- function(
    df
) {
  note <- " ... [cut: the whole text is in the json of the flowBunch]"
  for (col in names(df)) {
    v <- df[[col]]
    if (!is.character(v)) next
    long <- !is.na(v) & nchar(v) > XLSX_MAX_CHARS
    if (any(long))
      df[[col]][long] <- paste0(
        substr(v[long], 1, XLSX_MAX_CHARS - nchar(note)), note)
  }
  df
}


#' @title fb_write_meta
#'
#' @description Write pheno and panel slots to a combined Excel file with the
#'   sheets "pheno" and "panel". The file is written aside then moved in
#'   place, so a failure never leaves a half-written file. When Excel (or
#'   another program) holds the existing file, the function stops and the
#'   existing file is untouched.
#'
#' @details Other sheets are written when they have rows, so that programs
#'   that cannot read the snapshot can tell the codes of the cells:
#'   \itemize{
#'     \item "dictionary": the dictionary of the flowBunch (slot label), with the
#'       columns pheno_col, fcs_colname, level and label. For a clustering,
#'       pheno_col is the name of the annotation (empty when it has none); for
#'       the codes of a pheno column, the column.
#'     \item "analysis": the results of an analysis (slot analysis, see
#'       \code{\link{fb_analysis}}), with the columns fcs_colname (the channel
#'       of the cells), name (of the analysis, unique), type ("dr" for a
#'       dimension reduction, "cluster"), axis (1 or 2 for the two channels of
#'       a dimension reduction, empty for a clustering).
#'     \item "analysis_info": where each analysis comes from (slot
#'       analysis_info, see \code{\link{fb_analysis_info}}): name, type,
#'       step_id, source, method, params, markers, created_at.
#'   }
#'   They are copies: the snapshot stays the source of truth, they are
#'   rewritten at each write and never read back by
#'   \code{\link{fb_read_meta}}.
#'
#' @param fb flowBunch
#' @param file string, output file path.
#' @param backup logical, whether to back up the existing file (in the
#'   "backup" folder beside it) before replacing it. The number of backups kept
#'   is the option "cytoElements.backups" (5 by default).
#'
#' @return the file path, invisibly.
#'
#' @importFrom writexl write_xlsx
#' @importFrom checkmate assertClass assertString assertFlag assertDirectory
#'   assertFileExists assertCount
#' @export

fb_write_meta <- function(
    fb,
    file,
    backup = TRUE
) {
  assertClass(fb, "flowBunch")
  assertString(file)
  assertFlag(backup)
  assertDirectory(dirname(file))
  tmp <- tempfile(pattern = ".fb-meta-", tmpdir = dirname(file),
                  fileext = ".xlsx")
  on.exit(unlink(tmp), add = TRUE)
  writexl::write_xlsx(c(
    list(pheno = fb@pheno, panel = fb@panel),
    .meta_extra_sheets(fb)
  ), path = tmp)
  if (backup && file.exists(file))
    fb_backup_file(file)
  fb_replace_file(tmp, file)
  invisible(file)
}


#' @title fb_write
#'
#' @description Write the given flowBunch in its folder: the xlsx to edit
#'   (pheno and panel sheets, previous version backed up), the cells when
#'   asked (blocks in \code{<name>-cells/}), then \code{<name>-meta.json},
#'   which holds the flowBunch and is written last (previous version backed
#'   up).
#'
#' @details \code{<name>-meta.json} holds every slot but the cells and the
#'   storage, with their types, so that they read back as they were. The
#'   transformations (functions) are not saved: they are rebuilt from the panel
#'   when the flowBunch is read. A value that cannot be saved (a function in
#'   \code{procs}, an object of another class) stops the write and is named.
#'   The cells are saved in blocks: file_no and cell_no in int32, each analysis
#'   of the slot analysis in its own block, the other channels in float32;
#'   the code of a pheno column (\code{<column>_no}, written by the export) is
#'   not saved when it can be derived exactly from the pheno table and the
#'   dictionary, and is derived again on reading. The files of the analyses
#'   (models, nearest neighbors; see \code{\link{fb_analysis_info}}) are
#'   written in \code{<name>-models/}, copied from the folder the flowBunch was
#'   read from when needed; the files no analysis lists are removed. A snapshot
#'   \code{<name>-flowBunch.rds} left by an older version is removed.
#'
#' @param fb flowBunch
#' @param write_exprs logical, write expressions; default to FALSE.
#' @param overwrite logical, whether to replace a flowBunch already written in
#'   the folder; default to TRUE. When FALSE and files exist, nothing is
#'   written and a message tells it.
#'
#' @return the paths of the written files (meta: the xlsx, snapshot: the json),
#'   invisibly, or NULL when nothing was written.
#'
#' @importFrom checkmate assertClass assertFlag
#' @export

fb_write <- function(
    fb,
    write_exprs = FALSE,
    overwrite = TRUE
) {
  assertClass(fb, "flowBunch")
  assertFlag(write_exprs)
  assertFlag(overwrite)
  meta <- fb_file_name(fb, FB_META_FMT)
  snapshot <- fb_file_name(fb, FB_JSON_FMT)
  rds <- fb_file_name(fb, FB_RDS_FMT)
  if (!overwrite && any(file.exists(c(meta, snapshot, rds)))) {
    message("flowBunch already on disk, not overwritten: ", fb_file_path(fb))
    return(invisible(NULL))
  }
  # encode first: a value that cannot be saved stops before anything is written
  slots <- .fb_encode_slots(fb)
  layout <- if (write_exprs && !is.null(fb@exprs)) .cells_blocks(fb)
  models <- .models_plan(fb)
  fb_write_meta(fb, file = meta, backup = TRUE)
  cells_dir <- fb_file_name(fb, FB_CELLS_FMT)
  cells <- if (!is.null(layout)) .cells_write(layout, cells_dir)
  .models_write(fb, models)
  doc <- list(
    format = FB_JSON_FORMAT, version = FB_JSON_VERSION,
    written_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    cytoElements = tryCatch(
      as.character(utils::packageVersion("cytoElements")),
      error = function(e) NA_character_),
    name = fb@storage$basen,
    slots = slots,
    cells = cells,
    xlsx = list(file = basename(meta), md5 = unname(tools::md5sum(meta)))
  )
  if (file.exists(snapshot)) fb_backup_file(snapshot)
  .json_write_file(doc, snapshot)
  .cells_prune(cells_dir, cells)
  .models_prune(fb, models)
  if (file.exists(rds)) unlink(rds)
  invisible(c(meta = meta, snapshot = snapshot))
}


# the slots saved in <name>-meta.json: all but exprs (blocks) and storage (the
# location); the transformations are rebuilt from the panel
.fb_saved_slots <- c("pheno", "panel", "label", "histo", "options", "procs",
                     "analysis", "analysis_info", "input", "output")

.fb_encode_slots <- function(
    fb
) {
  out <- list()
  for (s in .fb_saved_slots) {
    v <- methods::slot(fb, s)
    if (s == "options") v[c("transforms", "revtransforms")] <- NULL
    out[s] <- list(.json_encode(v, s))
  }
  out
}


# Read <name>-meta.json into the given (empty) flowBunch, which gives the
# location. The transformations are rebuilt from the panel.
.fb_read_json <- function(
    fb,
    file
) {
  doc <- .json_read_file(file)
  if (!identical(doc$format, FB_JSON_FORMAT))
    stop("'", file, "' is not the metadata of a flowBunch.", call. = FALSE)
  if (as.integer(doc$version) > FB_JSON_VERSION)
    stop("'", file, "' was written by a newer cytoElements (",
         doc$cytoElements, "): update cytoElements.", call. = FALSE)
  for (s in intersect(names(doc$slots), .fb_saved_slots)) {
    v <- .json_decode(doc$slots[[s]])
    if (!is.null(v)) methods::slot(fb, s) <- v
  }
  fb@options[c("transforms", "revtransforms")] <- list(NULL)
  if (!is.null(doc$cells))
    fb@exprs <- .cells_read(fb_file_path(fb, doc$cells$folder), doc$cells)
  if (all(c("transf_method", "transf_params") %in% colnames(fb@panel)))
    fb <- fb_tr_update_from_panel(fb)
  xlsx <- doc$xlsx
  if (!is.null(xlsx$md5)) {
    path <- fb_file_path(fb, xlsx$file)
    if (file.exists(path) && !identical(unname(tools::md5sum(path)), xlsx$md5))
      warning("'", xlsx$file, "' was changed after the flowBunch was written: ",
              "its edits are not in the flowBunch until they are imported ",
              "(Edit flowBunch metadata).", call. = FALSE)
  }
  fb
}


#' @title fb_read_meta
#'
#' @description Read pheno and panel sheets from a combined Excel file and
#'   replace in flowBunch. The other sheets (dictionary, analysis, see
#'   \code{\link{fb_write_meta}}) are copies and are ignored.
#'
#' @param fb flowBunch
#' @param file string, path to the combined Excel file.
#'
#' @importFrom readxl read_xlsx excel_sheets
#' @importFrom checkmate assertClass assertString assertFileExists
#' @export

fb_read_meta <- function(
    fb,
    file
) {
  assertClass(fb, "flowBunch")
  if (missing(file))
    file <- fb_file_name(fb, FB_META_FMT)
  assertString(file)
  assertFileExists(file)
  sheets <- readxl::excel_sheets(file)
  if (!"pheno" %in% sheets && !"panel" %in% sheets)
    stop("Excel file must contain 'pheno' and/or 'panel' sheets.")
  if ("pheno" %in% sheets) {
    pheno <- as.data.frame(readxl::read_xlsx(file, sheet = "pheno"))
    # files written on Windows by older versions may hold "\"
    if ("file_name" %in% colnames(pheno))
      pheno$file_name <- fb_slash(pheno$file_name)
    fb@pheno <- pheno
  }
  if ("panel" %in% sheets)
    fb@panel <- as.data.frame(readxl::read_xlsx(file, sheet = "panel"))
  fb
}


# Names of the flowBunches found in a folder, from the names of their files.
# Temporary files (".fb-...") and Excel lock files ("~$...") are ignored.
fb_find_names <- function(
    dir
) {
  suffix <- "-(meta\\.xlsx|meta\\.json|flowBunch\\.rds|fcsBunch\\.RData)$"
  files <- list.files(dir, pattern = suffix)
  files <- files[!grepl("^(~\\$|\\.)", files)]
  unique(sub(suffix, "", files))
}


# TRUE when the folder holds a snapshot of the flowBunch called name (json, or
# the rds / RData of older versions).
fb_has_snapshot <- function(
    dir,
    name
) {
  fmts <- c(FB_JSON_FMT, FB_RDS_FMT, FB_RDATA_FMT)
  any(file.exists(file.path(dir, sprintf(fmts, name))))
}


# TRUE when the folder holds at least one file of the flowBunch called name.
fb_has_files <- function(
    dir,
    name
) {
  fmts <- c(FB_META_FMT, FB_JSON_FMT, FB_RDS_FMT, FB_RDATA_FMT)
  any(file.exists(file.path(dir, sprintf(fmts, name))))
}


# Where is a flowBunch: the folder holding its files and its name.
# - the folder itself, when project_dir holds the files (current layout, and
#   any older folder given directly);
# - project_dir/project_name, an older layout.
# Without a name, the folder must hold exactly one flowBunch.
fb_locate <- function(
    project_dir,
    project_name = NULL
) {
  if (is.null(project_name)) {
    names <- fb_find_names(project_dir)
    if (length(names) == 0)
      stop("No flowBunch found in ", project_dir)
    if (length(names) > 1)
      stop("Several flowBunches in ", project_dir, ": ",
           paste(names, collapse = ", "), ". Give project_name.")
    return(list(dir = project_dir, name = names))
  }
  if (fb_has_files(project_dir, project_name))
    return(list(dir = project_dir, name = project_name))
  older <- file.path(project_dir, project_name)
  if (dir.exists(older) && fb_has_files(older, project_name))
    return(list(dir = older, name = project_name))
  stop("No flowBunch '", project_name, "' in ", project_dir)
}


# Read the snapshot of a flowBunch: <name>-meta.json, or the rds or the .RData
# of older versions. The location (storage) is the one of the given flowBunch,
# whatever it was when the snapshot was written, so a moved folder is found
# again.
fb_read_snapshot <- function(
    fb
) {
  json <- fb_file_name(fb, FB_JSON_FMT)
  rds <- fb_file_name(fb, FB_RDS_FMT)
  rdata <- fb_file_name(fb, FB_RDATA_FMT)
  if (file.exists(json)) {
    snapshot <- .fb_read_json(fb, json)
  } else if (file.exists(rds)) {
    snapshot <- readRDS(rds)
  } else if (file.exists(rdata)) {
    tmp_env <- new.env()
    load(rdata, envir = tmp_env)
    snapshot <- get("fb", envir = tmp_env)
  } else {
    stop("No flowBunch snapshot ('", basename(json), "') in ",
         fb_file_path(fb))
  }
  assertClass(snapshot, "flowBunch")
  snapshot <- .fb_upgrade(snapshot)
  snapshot@storage$basen <- fb@storage$basen
  snapshot@storage$dirn <- fb@storage$dirn
  # the folder read: the files of the analyses are copied from there when the
  # flowBunch is written elsewhere
  snapshot@storage$read_dirn <- normalizePath(fb_file_path(fb), "/")
  snapshot
}


#' @title fb_open
#'
#' @description Create a flowBunch from one previously saved to disk. This
#'   function reads the pheno and panel sheets by default. Alternatively, the
#'   whole flowBunch (\code{<name>-meta.json} and its cells; or the rds, or the
#'   RData, of older versions) could be used instead: this is what the plugins
#'   do.
#'
#' @param project_name string, name of the flowBunch, the prefix of its files.
#'   It can be omitted when the folder holds only one flowBunch.
#' @param project_dir string, the folder of the flowBunch. For folders written
#'   by older versions, the folder holding the "<name>" folder is accepted too.
#' @param from string, either 'phenopanel' or 'rdata' (the whole flowBunch, see
#'   \code{\link{fb_write}}; the name is kept from the rds snapshots).
#' @param check_fcs logical, whether to warn about the FCS files of the pheno
#'   table that cannot be found (see \code{\link{fb_resolve_fcs}}). Missing
#'   files are not an error: the flowBunch may have been moved from the machine
#'   where the FCS files are.
#'
#' @return a flowBunch object.
#'
#' @importFrom checkmate assertString assertDirectory assertClass assertFlag
#' @export

fb_open <- function(
    project_name = NULL,
    project_dir,
    from = c('phenopanel', 'rdata'),
    check_fcs = TRUE
) {
  assertString(project_name, null.ok = TRUE)
  assertDirectory(project_dir)
  assertFlag(check_fcs)
  from <- match.arg(from)
  project_dir <- normalizePath(project_dir, winslash = "/")
  where <- fb_locate(project_dir, project_name)
  # Empty init
  my_fb <- flowBunch()
  # Set storage params
  my_fb@storage$basen <- where$name
  my_fb@storage$dirn <- where$dir
  if (from == 'phenopanel') {
    # Default FCS location if relative paths in pheno
    my_fb@input$dirn <- fb_file_path(my_fb)
    # TODO: check FCS exist or guess new location
    # Read from combined file and update
    my_fb <- fb_read_meta(my_fb)
    my_fb <- fb_tr_update_from_panel(my_fb)
  } else {
    my_fb <- fb_read_snapshot(my_fb)
  }
  if (check_fcs && nrow(my_fb@pheno) > 0) {
    not_found <- is.na(fb_resolve_fcs(my_fb))
    if (any(not_found))
      warning(
        sum(not_found), " of ", length(not_found), " FCS file(s) not found, ",
        "e.g. ", paste(utils::head(my_fb@pheno$file_name[not_found], 3),
                       collapse = ", "), call. = FALSE)
  }
  my_fb
}


#' @title fb_reload
#'
#' @description Reload the panel and pheno sheets of the flowBunch.
#'
#' @param fb flowBunch
#'
#' @importFrom checkmate assertClass
#' @export

fb_reload <- function(
    fb
) {
  assertClass(fb, "flowBunch")
  fb <- fb_read_meta(fb)
  fb <- fb_tr_update_from_panel(fb)
  fb
}

#' @title fb_copy
#'
#' @description Copy a flowBunch to another folder: the whole flowBunch
#'   (dictionary, analyses, history, options, and its cells when it holds
#'   them), read from its snapshot (see \code{\link{fb_write}}); the folder of
#'   the source is never written. The FCS files stay where they are by default,
#'   and the file names of the copy become relative to its folder. With
#'   \code{copy_fcs}, the FCS files are copied too, so that the copy is
#'   self-contained. A folder holding an xlsx only (no snapshot) gives a copy
#'   of its pheno and panel, with a warning.
#'
#' @param from string, folder of the flowBunch to copy.
#' @param to string, folder of the copy. It is created when needed. It must not
#'   be the folder of the flowBunch to copy.
#' @param copy_fcs \code{FALSE} (default) to leave the FCS files where they are,
#'   \code{TRUE} to copy them into the folder "input_fcs" of the copy, or a
#'   string, the name of the folder of the copy in which to copy them. The FCS
#'   files must have different names.
#' @param overwrite logical, whether to replace a flowBunch of the same name
#'   already in \code{to} (and the FCS files already in the folder of the
#'   copies). The xlsx and json replaced are backed up.
#'
#' @details The FCS files are found as in \code{\link{fb_resolve_fcs}}. The file
#'   names of the copy are relative paths, except for files on another drive
#'   than the copy, which keep their absolute path.
#'
#' @return the paths of the written files, invisibly (see \code{fb_write}).
#'
#' @importFrom checkmate assert assertString assertDirectory assertFlag
#'   checkFlag checkString
#' @importFrom fs path_real path_rel is_absolute_path
#' @export

fb_copy <- function(
    from,
    to,
    copy_fcs = FALSE,
    overwrite = FALSE
) {
  assertString(from)
  assertDirectory(from)
  assertString(to)
  assertFlag(overwrite)
  copy_dir <- fcs_copy_dir(copy_fcs)
  # the whole flowBunch (json, or the rds / RData of older versions); a folder
  # with an xlsx only gives pheno and panel
  where <- fb_locate(normalizePath(from, winslash = "/"))
  if (fb_has_snapshot(where$dir, where$name)) {
    fb <- fb_open(project_dir = from, from = "rdata", check_fcs = FALSE)
  } else {
    warning("No snapshot of the flowBunch in ", from, ": the copy has its ",
            "pheno and panel only (no dictionary, analysis, history or ",
            "cells).", call. = FALSE)
    fb <- fb_open(project_dir = from, check_fcs = FALSE)
  }
  name <- fb@storage$basen
  if (same_folder(from, to))
    stop("'to' is the folder of the flowBunch to copy: ", from, call. = FALSE)
  if (!overwrite && dir.exists(to) && fb_has_files(to, name))
    stop("A flowBunch '", name, "' is already in ", to,
         ". Use overwrite = TRUE to replace it.", call. = FALSE)
  # find the FCS files before touching the disk
  file_paths <- fb_resolve_fcs(fb)
  if (anyNA(file_paths))
    stop("file not found: ",
         paste(utils::head(fb@pheno$file_name[is.na(file_paths)], 5),
               collapse = ", "), call. = FALSE)
  if (!is.null(copy_dir) && anyDuplicated(basename(file_paths)))
    stop("Cannot copy the FCS files into one folder, several are called ",
         paste(unique(basename(file_paths)[duplicated(basename(file_paths))]),
               collapse = ", "), call. = FALSE)
  # destination; removed again if it was created here and the copy fails
  created <- !dir.exists(to)
  if (created && !dir.create(to, recursive = TRUE))
    stop("Cannot create ", to, call. = FALSE)
  done <- FALSE
  on.exit(if (created && !done) unlink(to, recursive = TRUE), add = TRUE)
  to_real <- as.character(fs::path_real(to))
  if (!is.null(copy_dir)) {
    fcs_dir <- file.path(to_real, copy_dir)
    if (!dir.exists(fcs_dir) && !dir.create(fcs_dir, recursive = TRUE))
      stop("Cannot create ", fcs_dir, call. = FALSE)
    new_paths <- file.path(fcs_dir, basename(file_paths))
    copied <- file.copy(file_paths, new_paths, overwrite = overwrite)
    if (!all(copied))
      stop("Cannot copy ", sum(!copied), " FCS file(s) to ", fcs_dir, ": ",
           paste(utils::head(basename(file_paths)[!copied], 5),
                 collapse = ", "), call. = FALSE)
    message("Copied ", length(new_paths), " FCS file(s) to ", fcs_dir)
    file_paths <- new_paths
  }
  fb@pheno$file_name <- vapply(
    file_paths, fcs_rel_path, character(1), start = to_real, USE.NAMES = FALSE
  )
  fb@storage$dirn <- to_real
  fb@input$dirn <- to_real
  written <- fb_write(fb, write_exprs = !is.null(fb@exprs), overwrite = TRUE)
  done <- TRUE
  invisible(written)
}


# The folder (relative to the copy) for the FCS files: NULL for no copy.
fcs_copy_dir <- function(
    copy_fcs
) {
  assert(checkFlag(copy_fcs), checkString(copy_fcs, min.chars = 1),
         combine = "or", .var.name = "copy_fcs")
  if (isFALSE(copy_fcs)) return(NULL)
  if (isTRUE(copy_fcs)) return("input_fcs")
  if (fs::is_absolute_path(copy_fcs) ||
      grepl("(^|[/\\\\])\\.\\.([/\\\\]|$)", copy_fcs))
    stop("copy_fcs must be a folder name inside the copy, not '", copy_fcs,
         "'", call. = FALSE)
  copy_fcs
}


# TRUE when both existing folders are the same one.
same_folder <- function(
    a,
    b
) {
  if (!dir.exists(a) || !dir.exists(b)) return(FALSE)
  a <- as.character(fs::path_real(a))
  b <- as.character(fs::path_real(b))
  if (.Platform$OS.type == "windows") {
    a <- tolower(a)
    b <- tolower(b)
  }
  identical(a, b)
}


# Path of a file relative to a folder, or the path itself when there is no
# relative path (another drive on Windows).
fcs_rel_path <- function(
    path,
    start
) {
  drive <- function(p) {
    if (grepl("^[A-Za-z]:", p)) toupper(substr(p, 1, 2)) else ""
  }
  if (!identical(drive(path), drive(start))) return(path)
  tryCatch(
    as.character(fs::path_rel(path, start)),
    error = function(e) path
  )
}
