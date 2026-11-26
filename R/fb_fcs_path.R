#' @title fb_resolve_fcs
#'
#' @description Find the FCS files of a flowBunch on disk. The file names of
#'   the pheno table are absolute or relative paths; they are looked for, in
#'   this order:
#'   1. as given, when absolute;
#'   2. relative to the folder of the flowBunch, then to the input folder
#'      (\code{fb@input$dirn});
#'   3. the base name only, in the folder of the flowBunch, then in the input
#'      folder.
#'   The working directory of R is never used, so the result does not depend on
#'   where R was started.
#'
#' @param fb flowBunch
#' @param file_name strings, the file names to look for. By default the file
#'   names of the pheno table.
#'
#' @return a character vector of the same length as \code{file_name}, with the
#'   full path of each file found (using "/") and NA for the files not found.
#'
#' @importFrom checkmate assertClass assertCharacter
#' @export

fb_resolve_fcs <- function(
    fb,
    file_name = fb@pheno$file_name
) {
  assertClass(fb, "flowBunch")
  assertCharacter(file_name, null.ok = TRUE)
  dirs <- c(fb@storage$dirn, fb@input$dirn)
  fcs_resolve_paths(file_name, dirs)
}


# Paths are stored with "/", whatever the system, so that the tables are the
# same everywhere (on Windows, normalizePath() and dir() give "\" or both).
fb_slash <- function(
    x
) {
  if (is.null(x)) return(x)
  chartr("\\", "/", x)
}


# The search itself, without the flowBunch, so that workers of a parallel
# loop can use it. `dirs` are the folders in which relative names are looked
# for, in order; missing folders are ignored.
fcs_resolve_paths <- function(
    file_name,
    dirs
) {
  dirs <- unique(as.character(unlist(dirs)))
  dirs <- dirs[!is.na(dirs) & dir.exists(dirs)]
  find_one <- function(f) {
    if (is.na(f) || !nzchar(f)) return(NA_character_)
    if (fs::is_absolute_path(f) && file.exists(f)) return(f)
    candidates <- c(
      if (!fs::is_absolute_path(f)) file.path(dirs, f),
      file.path(dirs, basename(f))
    )
    found <- candidates[file.exists(candidates)]
    if (length(found)) found[1] else NA_character_
  }
  paths <- vapply(file_name, find_one, character(1), USE.NAMES = FALSE)
  ok <- !is.na(paths)
  paths[ok] <- normalizePath(paths[ok], winslash = "/")
  paths
}
