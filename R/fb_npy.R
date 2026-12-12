# Arrays as .npy files (the array format of numpy, version 1.0), read in Python
# with numpy.load: the blocks of the cells of a flowBunch (fb_cells_store.R).
# Each file holds one array of one type.

.npy_magic <- as.raw(c(0x93, charToRaw("NUMPY")))

#' Write a vector or a matrix to a .npy file
#'
#' Doubles are written as float32 (little-endian; float64 with f8 = TRUE),
#' integers as int32. A matrix
#' is written in column order (fortran_order), as R holds it. The file is
#' written aside then moved in place.
#'
#' @param x a double or integer vector, or a matrix of them. An integer NA is
#'   refused (it would be read as -2147483648).
#' @param file string, the path of the .npy file.
#' @param f8 logical, write doubles as float64 (exact) rather than float32.
#' @return file, invisibly.
#' @noRd
.npy_write <- function(
    x,
    file,
    f8 = FALSE
) {
  checkmate::assertString(file)
  if (!is.integer(x) && !is.double(x))
    stop("Only double or integer values can be written to a .npy file.",
         call. = FALSE)
  if (is.integer(x) && anyNA(x))
    stop("An integer array cannot hold NA in a .npy file: code it (0 for ",
         "no cluster).", call. = FALSE)
  dims <- if (is.matrix(x)) dim(x) else length(x)
  shape <- if (length(dims) == 1) sprintf("(%d,)", dims) else
    sprintf("(%s)", paste(dims, collapse = ", "))
  header <- sprintf("{'descr': '%s', 'fortran_order': True, 'shape': %s, }",
                    if (is.integer(x)) "<i4" else if (f8) "<f8" else "<f4",
                    shape)
  # the magic, the version and the length take 10 bytes; the data starts at a
  # multiple of 64 and the header ends with a newline
  pad <- (64 - (10 + nchar(header) + 1) %% 64) %% 64
  header <- paste0(header, strrep(" ", pad), "\n")
  tmp <- paste0(file, ".tmp")
  con <- file(tmp, "wb")
  ok <- FALSE
  on.exit({
    close(con)
    if (!ok) unlink(tmp)
  })
  writeBin(c(.npy_magic, as.raw(c(1, 0))), con)
  writeBin(nchar(header), con, size = 2, endian = "little")
  writeBin(charToRaw(header), con)
  writeBin(as.vector(x), con, size = if (is.double(x) && f8) 8 else 4,
           endian = "little")
  close(con)
  on.exit()
  if (!file.rename(tmp, file)) {
    unlink(tmp)
    stop("Cannot write '", file, "': is it open in another program?",
         call. = FALSE)
  }
  ok <- TRUE
  invisible(file)
}

#' Read a .npy file
#'
#' Reads the arrays of one or two dimensions of float32, float64 or int32
#' (little-endian), in column or row order, as written by \code{.npy_write}
#' or by numpy. A truncated file, or one with extra bytes, is refused.
#'
#' @param file string, the path of the .npy file.
#' @return a double vector or matrix (float32 and float64), or an integer
#'   vector or matrix (int32).
#' @noRd
.npy_read <- function(
    file
) {
  checkmate::assertFileExists(file)
  con <- file(file, "rb")
  on.exit(close(con))
  bad <- function(why) {
    stop("'", file, "' is not a .npy file that can be read: ", why, ".",
         call. = FALSE)
  }
  start <- readBin(con, "raw", 8)
  if (length(start) < 8 || !identical(start[1:6], .npy_magic))
    bad("no .npy signature")
  major <- as.integer(start[7])
  hlen <- switch(
    as.character(major),
    "1" = readBin(con, "integer", 1, size = 2, signed = FALSE,
                  endian = "little"),
    "2" = , "3" = readBin(con, "integer", 1, size = 4, endian = "little"),
    bad(paste("version", major))
  )
  header <- rawToChar(readBin(con, "raw", hlen))
  field <- function(re) {
    m <- regmatches(header, regexec(re, header))[[1]]
    if (length(m) < 2) bad("incomplete header")
    m[2]
  }
  descr <- field("'descr':\\s*'([^']*)'")
  fortran <- field("'fortran_order':\\s*(True|False)") == "True"
  shape <- trimws(strsplit(field("'shape':\\s*\\(([^)]*)\\)"), ",")[[1]])
  shape <- as.integer(shape[nzchar(shape)])
  if (length(shape) > 2) bad("more than two dimensions")
  type <- switch(
    descr,
    "<f4" = list(what = "double", size = 4),
    "<f8" = list(what = "double", size = 8),
    "<i4" = list(what = "integer", size = 4),
    bad(paste0("type '", descr, "' (expected <f4, <f8 or <i4)"))
  )
  n <- prod(shape)
  x <- readBin(con, type$what, n, size = type$size, endian = "little")
  if (length(x) < n) bad(sprintf("truncated (%d of %d values)", length(x), n))
  if (length(readBin(con, "raw", 1))) bad("extra bytes after the values")
  if (length(shape) == 2)
    x <- matrix(x, shape[1], shape[2], byrow = !fortran)
  x
}
