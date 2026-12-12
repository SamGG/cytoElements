# The files of the analyses (models, nearest neighbors) in <name>-models/,
# beside the cells. The columns model and nn of the slot analysis_info list
# them, relative to the folder of the flowBunch ("<name>-models/<file>").
#
# A file made in this session waits in fb@storage$pending (a writer function;
# the slot storage is never saved) until fb_write writes it. A file of a
# flowBunch read from another folder (fb@storage$read_dirn, set on reading) is
# copied from there, so a plugin that writes the flowBunch to its own folder
# carries the files of the earlier steps.

# the files listed by the slot analysis_info
.analysis_files <- function(
    fb
) {
  info <- fb_analysis_info(fb)
  nn <- info$nn[!is.na(info$nn)]
  files <- c(info$model, unlist(strsplit(nn, ";", fixed = TRUE)))
  unique(files[!is.na(files) & nzchar(files)])
}

# the path of a file of the analyses, relative to the folder of the flowBunch
.models_rel <- function(
    fb,
    file
) {
  paste0(sprintf(FB_MODELS_FMT, fb@storage$basen), "/", file)
}

# a safe file name made from the name of an analysis
.models_file_name <- function(
    name
) {
  gsub("[^A-Za-z0-9._-]", "_", name)
}

# Register a file to write with the flowBunch: writer(path) writes it.
.pend_file <- function(
    fb,
    rel,
    writer
) {
  pending <- fb@storage$pending
  if (is.null(pending)) pending <- list()
  pending[[rel]] <- writer
  fb@storage$pending <- pending
  fb
}

.same_dir <- function(a, b) {
  !is.null(a) && !is.null(b) &&
    identical(normalizePath(a, "/", mustWork = FALSE),
              normalizePath(b, "/", mustWork = FALSE))
}

# Where each listed file comes from: written now (pending), copied from the
# folder the flowBunch was read from, or kept. Checked before anything is
# written: a listed file found nowhere stops the write.
.models_plan <- function(
    fb
) {
  files <- .analysis_files(fb)
  if (!length(files)) return(list())
  dest <- fb_file_path(fb)
  from <- fb@storage$read_dirn
  pending <- fb@storage$pending
  missing <- character(0)
  plan <- lapply(files, function(f) {
    if (!is.null(pending[[f]]))
      return(list(file = f, how = "write", writer = pending[[f]]))
    if (!is.null(from) && !.same_dir(from, dest) &&
        file.exists(file.path(from, f)))
      return(list(file = f, how = "copy", src = file.path(from, f)))
    if (file.exists(file.path(dest, f)))
      return(list(file = f, how = "keep"))
    missing <<- c(missing, f)
    NULL
  })
  if (length(missing))
    stop("Files of the analyses not found: ", paste(missing, collapse = ", "),
         " (in ", dest, if (!is.null(from)) paste0(" or ", from), ").",
         call. = FALSE)
  plan
}

# write the planned files (each to a temporary file, then moved in place)
.models_write <- function(
    fb,
    plan
) {
  if (!length(plan)) return(invisible(NULL))
  dir <- fb_file_name(fb, FB_MODELS_FMT)
  dir.create(dir, showWarnings = FALSE)
  for (p in plan) {
    if (p$how == "keep") next
    target <- fb_file_path(fb, p$file)
    tmp <- tempfile(pattern = ".fb-model-", tmpdir = dir)
    ok <- if (p$how == "write") {
      p$writer(tmp)
      file.exists(tmp)
    } else {
      file.copy(p$src, tmp)
    }
    if (!ok)
      stop("Cannot write '", target, "'.", call. = FALSE)
    fb_replace_file(tmp, target)
  }
  invisible(NULL)
}

# delete the files of <name>-models/ that the metadata does not list; the
# folder when nothing is listed
.models_prune <- function(
    fb,
    plan
) {
  dir <- fb_file_name(fb, FB_MODELS_FMT)
  if (!dir.exists(dir)) return(invisible(NULL))
  keep <- basename(vapply(plan, `[[`, "", "file"))
  old <- setdiff(list.files(dir, all.files = TRUE, no.. = TRUE), keep)
  unlink(file.path(dir, old), recursive = TRUE)
  if (!length(list.files(dir, all.files = TRUE, no.. = TRUE)))
    unlink(dir, recursive = TRUE)
  invisible(NULL)
}


#' @title fb_analysis_file
#'
#' @description The paths of the files of an analysis (its model or its nearest
#'   neighbors), see \code{\link{fb_analysis_info}}.
#'
#' @param fb flowBunch
#' @param name string, the name of the analysis.
#' @param what "model" or "nn" (the indices then the distances).
#'
#' @return the absolute paths (character(0) when the analysis has no such file):
#'   in the folder of the flowBunch, or in the folder it was read from when not
#'   written yet.
#' @importFrom checkmate assertClass assertString
#' @export

fb_analysis_file <- function(
    fb,
    name,
    what = c("model", "nn")
) {
  assertClass(fb, "flowBunch")
  assertString(name)
  what <- match.arg(what)
  info <- fb_analysis_info(fb, name)
  if (!nrow(info)) stop("No analysis named '", name, "'.", call. = FALSE)
  v <- info[[what]][1]
  if (is.na(v) || !nzchar(v)) return(character(0))
  files <- strsplit(v, ";", fixed = TRUE)[[1]]
  vapply(files, function(f) {
    here <- fb_file_path(fb, f)
    from <- fb@storage$read_dirn
    if (!file.exists(here) && !is.null(from) && file.exists(file.path(from, f)))
      here <- file.path(from, f)
    here
  }, "", USE.NAMES = FALSE)
}
