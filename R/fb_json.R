# Typed JSON for the slots of a flowBunch (<name>-meta.json). Every value keeps
# its R type, so that it reads back as it was written, in R or in Python:
#
#   NULL                     null
#   atomic vector            {"type": "character" | "double" | "integer" |
#                             "logical", "values": [...], "names"?: [...],
#                             "dim"?: [...], "dimnames"?: <list>}
#                            NA is null; a double NaN, Inf, -Inf is the string
#                            "NaN", "Inf", "-Inf"
#   factor                   {"type": "factor", "levels": [...], "codes": [...]}
#                            (codes from 1, NA is null)
#   Date                     {"type": "Date", "values": ["2026-12-11", ...]}
#   POSIXct                  {"type": "POSIXct", "tz": "...", "values":
#                             ["2026-12-11T09:30:00.000000Z", ...]} (in UTC)
#   data.frame, data.table   {"type": "data.frame", "class": "data.frame" |
#                             "data.table", "nrow": n, "row_names"?: <vector>,
#                             "columns": [{"name": "...", <a column>}, ...]}
#   list                     {"type": "list", "values": [...], "names"?: [...]}
#
# Anything else (functions, other classes or attributes) stops the encoding
# with its path in the flowBunch, so nothing is lost silently.

.json_atomic_types <- c("character", "double", "integer", "logical")

.json_class <- function(x) paste0("class '", paste(class(x), collapse = "/"), "'")

# a value that cannot be saved: say where it is
.json_refuse <- function(path, what) {
  stop(path, ": ", what, " cannot be saved in the metadata of a flowBunch.",
       call. = FALSE)
}

# the values of an atomic vector as a list (NA -> NULL), so that a vector of
# length 1 stays an array and NA, NaN and Inf are told apart
.json_values <- function(x) {
  out <- as.list(unname(x))
  if (is.double(x)) {
    special <- which(!is.finite(x))
    for (i in special) {
      v <- x[[i]]
      out[i] <- list(
        if (is.nan(v)) "NaN" else if (is.na(v)) NULL else if (v > 0) "Inf"
        else "-Inf"
      )
    }
  } else {
    out[is.na(x)] <- list(NULL)
  }
  out
}

.json_encode_atomic <- function(x, path) {
  type <- typeof(x)
  if (!type %in% .json_atomic_types) .json_refuse(path, paste("type", type))
  extra <- setdiff(names(attributes(x)), c("names", "dim", "dimnames"))
  if (length(extra))
    .json_refuse(path, paste0("attribute '", extra[1], "'"))
  node <- list(type = type, values = .json_values(x))
  if (!is.null(names(x))) node$names <- I(names(x))
  if (!is.null(dim(x))) {
    node$dim <- I(dim(x))
    if (!is.null(dimnames(x)))
      node$dimnames <- .json_encode(dimnames(x), paste0(path, " (dimnames)"))
  }
  node
}

# one column of a data.frame, or a vector
.json_encode_vector <- function(x, path) {
  if (is.factor(x)) {
    extra <- setdiff(names(attributes(x)), c("levels", "class"))
    if (!identical(class(x), "factor") || length(extra))
      .json_refuse(path, .json_class(x))
    return(list(type = "factor", levels = I(levels(x)),
                codes = .json_values(as.integer(x))))
  }
  if (identical(class(x), "Date")) {
    v <- format(x, "%Y-%m-%d")
    return(list(type = "Date", values = .json_values(v)))
  }
  if (inherits(x, "POSIXct") && identical(class(x), c("POSIXct", "POSIXt"))) {
    tz <- attr(x, "tzone")
    v <- format(x, "%Y-%m-%dT%H:%M:%OS6Z", tz = "UTC")
    return(list(type = "POSIXct", tz = if (is.null(tz)) "" else tz[1],
                values = .json_values(v)))
  }
  if (!is.null(attr(x, "class")))
    .json_refuse(path, .json_class(x))
  .json_encode_atomic(x, path)
}

.json_encode_df <- function(x, path) {
  cls <- if (inherits(x, "data.table")) "data.table" else "data.frame"
  cols <- names(x)
  if (anyNA(cols) || anyDuplicated(cols))
    .json_refuse(path, "a table with empty or duplicated column names")
  columns <- lapply(seq_along(cols), function(j) {
    col <- x[[j]]
    where <- paste0(path, "$", cols[j])
    if (is.list(col)) .json_refuse(where, "a list column")
    c(list(name = cols[j]), .json_encode_vector(col, where))
  })
  node <- list(type = "data.frame", class = cls, nrow = nrow(x),
               columns = columns)
  # row names other than the automatic 1..n, with their type
  rn <- attr(x, "row.names")
  if (.row_names_info(x) > 0 || is.character(rn))
    node$row_names <- .json_encode_atomic(rn, paste0(path, " (row names)"))
  node
}

#' Encode a value for <name>-meta.json
#'
#' @param x the value.
#' @param path string, where the value is in the flowBunch, for the messages.
#' @return a list for \code{jsonlite::toJSON(auto_unbox = TRUE)}, or NULL.
#' @noRd
.json_encode <- function(
    x,
    path
) {
  if (is.null(x)) return(NULL)
  if (is.data.frame(x)) return(.json_encode_df(x, path))
  if (is.list(x)) {
    if (!is.null(attr(x, "class")) && !identical(class(x), "list"))
      .json_refuse(path, .json_class(x))
    extra <- setdiff(names(attributes(x)), "names")
    if (length(extra))
      .json_refuse(path, paste0("attribute '", extra[1], "'"))
    nms <- names(x)
    # a NULL element stays in the list (lapply keeps it)
    values <- lapply(seq_along(x), function(i) {
      where <- if (!is.null(nms) && !is.na(nms[i]) && nzchar(nms[i]))
        paste0(path, "$", nms[i]) else paste0(path, "[[", i, "]]")
      .json_encode(x[[i]], where)
    })
    node <- list(type = "list", values = values)
    if (!is.null(nms)) node$names <- I(nms)
    return(node)
  }
  if (is.function(x)) .json_refuse(path, "a function")
  if (is.atomic(x)) return(.json_encode_vector(x, path))
  .json_refuse(path, paste0("type '", typeof(x), "'"))
}


# ---- decoding ---------------------------------------------------------------

.json_vector <- function(values, type) {
  n <- length(values)
  if (n == 0)
    return(switch(type, character = character(0), double = numeric(0),
                  integer = integer(0), logical = logical(0)))
  missing <- vapply(values, is.null, logical(1))
  values[missing] <- list(NA)
  switch(
    type,
    character = vapply(values, function(v) as.character(v), character(1)),
    integer = vapply(values, function(v) as.integer(v), integer(1)),
    logical = vapply(values, function(v) as.logical(v), logical(1)),
    double = vapply(values, function(v) {
      if (is.character(v))
        switch(v, "NaN" = NaN, "Inf" = Inf, "-Inf" = -Inf,
               stop("Unknown number '", v, "' in the metadata.", call. = FALSE))
      else as.double(v)
    }, numeric(1)),
    stop("Unknown type '", type, "' in the metadata.", call. = FALSE)
  )
}

.json_decode_vector <- function(node) {
  type <- node$type
  if (type == "factor") {
    lev <- .json_vector(node$levels, "character")
    return(factor(lev[.json_vector(node$codes, "integer")], levels = lev))
  }
  if (type == "Date")
    return(as.Date(.json_vector(node$values, "character")))
  if (type == "POSIXct") {
    v <- as.POSIXct(.json_vector(node$values, "character"),
                    format = "%Y-%m-%dT%H:%M:%OSZ", tz = "UTC")
    attr(v, "tzone") <- node$tz
    return(v)
  }
  x <- .json_vector(node$values, type)
  if (!is.null(node$dim)) {
    dim(x) <- as.integer(unlist(node$dim))
    if (!is.null(node$dimnames)) dimnames(x) <- .json_decode(node$dimnames)
  }
  if (!is.null(node$names)) names(x) <- .json_vector(node$names, "character")
  x
}

#' Decode a value of <name>-meta.json
#'
#' @param node the parsed JSON (\code{jsonlite::parse_json(simplifyVector =
#'   FALSE)}) of a value written by \code{.json_encode}.
#' @return the R value.
#' @noRd
.json_decode <- function(
    node
) {
  if (is.null(node)) return(NULL)
  type <- node$type
  if (is.null(type)) stop("A value of the metadata has no type.", call. = FALSE)
  if (type == "list") {
    x <- lapply(node$values, .json_decode)
    if (!is.null(node$names)) names(x) <- .json_vector(node$names, "character")
    return(x)
  }
  if (type == "data.frame") {
    cols <- lapply(node$columns, .json_decode_vector)
    names(cols) <- vapply(node$columns, function(c) c$name, character(1))
    if (is.null(names(cols))) names(cols) <- character(0)
    x <- structure(cols, class = "data.frame",
                   row.names = .set_row_names(as.integer(node$nrow)))
    if (!is.null(node$row_names))
      attr(x, "row.names") <- .json_decode_vector(node$row_names)
    if (identical(node$class, "data.table")) x <- data.table::as.data.table(x)
    return(x)
  }
  .json_decode_vector(node)
}

# write a JSON document (a list) to a file, UTF-8, atomically. Doubles get 17
# significant digits, so they read back identical (0.1 is written
# 0.10000000000000001).
.json_write_file <- function(doc, file) {
  txt <- jsonlite::toJSON(doc, auto_unbox = TRUE, digits = I(17),
                          null = "null", na = "null", pretty = TRUE)
  tmp <- tempfile(pattern = ".fb-json-", tmpdir = dirname(file),
                  fileext = ".json")
  on.exit(unlink(tmp), add = TRUE)
  writeBin(charToRaw(enc2utf8(as.character(txt))), tmp)
  fb_replace_file(tmp, file)
}

# read a JSON document written by .json_write_file
.json_read_file <- function(file) {
  txt <- rawToChar(readBin(file, "raw", file.size(file)))
  Encoding(txt) <- "UTF-8"
  jsonlite::parse_json(txt, simplifyVector = FALSE)
}
