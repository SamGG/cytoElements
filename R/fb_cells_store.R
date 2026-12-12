# The cells of a flowBunch (slot exprs) on disk: blocks by origin, one .npy
# file each, in the folder <name>-cells/ beside <name>-meta.json, which lists
# them (see docs/flowbunch_cells_format.md of cytoflowgui):
#
#   key.npy              int32 n x k: file_no, cell_no (those present)
#   integers.npy         int32: the other integer columns, when whole
#   channels.npy         float32 n x p: the other columns (NaN for NA)
#   analysis-<name>.npy  one per analysis of the slot analysis: a dimension
#                        reduction (float32 n x 2, by axis) or a clustering
#                        (int32 n x 1; float32 when its codes are not whole)
#
# Every block is n x k, in column order, with the n rows of the key. The code
# of a pheno column (<column>_no, written by fb_export_fcs) is not stored when
# it can be derived exactly from file_no, the pheno table and the dictionary:
# the json then gives its code for each file (file_no -> code), and the column
# is rebuilt from file_no when the cells are read, in R and in Python.

FB_CELLS_FMT <- "%s-cells"

.int32_max <- 2147483647

# TRUE when the values can be stored as int32 exactly
.cells_whole <- function(v) {
  v <- as.double(v)
  all(is.finite(v)) && all(v == round(v)) && all(abs(v) <= .int32_max)
}

# The code of a pheno column for each cell, as fb_export_fcs writes it: the
# level of the value of the file of the cell in the dictionary, the level of
# "NA" for an empty value; NA when a value has no level.
.pheno_codes <- function(
    pheno,
    lab,
    pheno_col,
    file_no
) {
  lab <- lab[lab$fcs_colname == .no_channel(pheno_col), , drop = FALSE]
  value <- .value_or_na(pheno[[pheno_col]])
  value[is.na(value)] <- "NA"
  by_file <- lab$level[match(value, lab$label)]
  by_file[match(file_no, pheno$file_no)]
}

# The columns of the cells that are codes of pheno columns and can be derived
# exactly: list(column, pheno_col, type, file_no, codes), the code of each
# file of the cells. A column is a candidate when the
# dictionary links it to a pheno column (the channel name of fb_export_fcs,
# .no_channel) and nothing else; it is derivable when every cell holds the
# derived code.
.cells_derivable <- function(
    fb,
    x,
    exclude
) {
  if (!"file_no" %in% names(x) || is.null(fb@pheno) ||
      !"file_no" %in% colnames(fb@pheno))
    return(list())
  lab <- .label_table(fb)
  out <- list()
  for (p in unique(stats::na.omit(lab$pheno_col))) {
    ch <- .no_channel(p)
    if (!p %in% colnames(fb@pheno) || !ch %in% names(x) || ch %in% exclude)
      next
    if (!all(lab$pheno_col[lab$fcs_colname == ch] %in% p)) next
    v <- as.double(x[[ch]])
    codes <- .pheno_codes(fb@pheno, lab, p, x$file_no)
    if (anyNA(codes) || anyNA(v) || any(v != codes)) next
    files <- sort(unique(as.integer(x$file_no)))
    out[[length(out) + 1]] <- list(
      column = ch, pheno_col = p, type = typeof(x[[ch]]),
      file_no = I(files), codes = I(as.integer(codes[match(files, x$file_no)]))
    )
  }
  out
}

# the blocks of the cells: a list of list(name, kind, columns, types, dtype,
# data), data being an n x k matrix (integer for int32, double for float32)
.cells_blocks <- function(
    fb
) {
  x <- fb@exprs
  cls <- if (inherits(x, "data.table")) "data.table" else
    if (is.matrix(x)) "matrix" else "data.frame"
  if (is.matrix(x)) {
    if (is.null(colnames(x)))
      stop("The cells (exprs) have no column names: they cannot be saved.",
           call. = FALSE)
    x <- as.data.frame(x, optional = TRUE)
  }
  cols <- names(x)
  if (anyNA(cols) || any(!nzchar(cols)) || anyDuplicated(cols))
    stop("The cells (exprs) have empty or duplicated column names: they ",
         "cannot be saved.", call. = FALSE)
  types <- vapply(x, typeof, character(1))
  bad <- !types %in% c("double", "integer", "logical")
  if (any(bad))
    stop("Only numbers can be saved in the cells (exprs); not: ",
         paste(cols[bad], collapse = ", "), call. = FALSE)
  n <- nrow(x)
  mat <- function(cc, int) {
    v <- unlist(lapply(cc, function(j) {
      if (int) as.integer(x[[j]]) else as.double(x[[j]])
    }), use.names = FALSE)
    if (is.null(v)) v <- if (int) integer(0) else numeric(0)
    matrix(v, n, length(cc))
  }
  block <- function(name, kind, cc, int) {
    list(name = name, kind = kind, columns = cc, types = unname(types[cc]),
         dtype = if (int) "<i4" else "<f4", data = mat(cc, int))
  }
  blocks <- list()
  used <- character(0)

  key <- intersect(c("file_no", "cell_no"), cols)
  if (length(key)) {
    for (j in key) {
      if (!.cells_whole(x[[j]]))
        stop("The column ", j, " of the cells must hold whole numbers, ",
             "without NA.", call. = FALSE)
    }
    blocks[[length(blocks) + 1]] <- block("key", "key", key, TRUE)
    used <- key
  }

  analysis <- fb_analysis(fb)
  if (is.data.frame(analysis) && nrow(analysis) &&
      all(c("fcs_colname", "name", "type") %in% colnames(analysis))) {
    for (nm in unique(as.character(analysis$name))) {
      rows <- analysis[analysis$name %in% nm, , drop = FALSE]
      if ("axis" %in% colnames(rows))
        rows <- rows[order(rows$axis), , drop = FALSE]
      cc <- setdiff(intersect(as.character(rows$fcs_colname), cols), used)
      if (!length(cc)) next
      int <- all(rows$type %in% "cluster") &&
        all(vapply(cc, function(j) .cells_whole(x[[j]]), logical(1)))
      blocks[[length(blocks) + 1]] <- block(nm, "analysis", cc, int)
      used <- c(used, cc)
    }
  }

  derived <- .cells_derivable(
    fb, x, c(used, as.character(fb@panel$fcs_colname))
  )
  dropped <- vapply(derived, `[[`, "", "column")
  rest <- setdiff(cols, c(used, dropped))
  integers <- rest[types[rest] == "integer" &
                     vapply(rest, function(j) .cells_whole(x[[j]]), logical(1))]
  if (length(integers))
    blocks[[length(blocks) + 1]] <- block("integers", "integers", integers,
                                          TRUE)
  channels <- setdiff(rest, integers)
  if (length(channels))
    blocks[[length(blocks) + 1]] <- block("channels", "channels", channels,
                                          FALSE)
  list(n = n, class = cls, columns = cols, derived = derived, blocks = blocks)
}

# file names of the blocks: key.npy, channels.npy, analysis-<name>.npy
.cells_file_names <- function(blocks) {
  files <- vapply(blocks, function(b) {
    if (b$kind == "analysis")
      paste0("analysis-", gsub("[^A-Za-z0-9._-]", "_", b$name)) else b$kind
  }, character(1))
  paste0(make.unique(files, sep = "_"), ".npy")
}

#' Write the cells of a flowBunch as blocks
#'
#' @param layout the blocks of the cells, from \code{.cells_blocks(fb)} (made
#'   before writing anything, since it checks the cells).
#' @param dir string, the folder of the blocks (<name>-cells), created when
#'   needed.
#' @return the description of the cells for <name>-meta.json.
#' @noRd
.cells_write <- function(
    layout,
    dir
) {
  dir.create(dir, showWarnings = FALSE)
  files <- .cells_file_names(layout$blocks)
  md5 <- character(length(files))
  for (i in seq_along(files)) {
    path <- file.path(dir, files[i])
    .npy_write(layout$blocks[[i]]$data, path)
    md5[i] <- unname(tools::md5sum(path))
  }
  key_md5 <- md5[vapply(layout$blocks, `[[`, "", "kind") == "key"]
  blocks <- lapply(seq_along(files), function(i) {
    b <- layout$blocks[[i]]
    list(
      name = b$name, kind = b$kind, file = files[i], dtype = b$dtype,
      shape = I(c(layout$n, length(b$columns))), columns = I(b$columns),
      types = I(b$types), md5 = md5[i],
      key_md5 = if (b$kind != "key" && length(key_md5)) key_md5 else NULL
    )
  })
  list(
    folder = basename(dir), n = layout$n, class = layout$class,
    columns = I(layout$columns), derived = layout$derived, blocks = blocks
  )
}

#' Read the cells of a flowBunch from their blocks
#'
#' @param dir string, the folder of the blocks.
#' @param cells the description of the cells in <name>-meta.json (parsed).
#' @return the cells (data.frame, matrix or data.table, as written).
#' @noRd
.cells_read <- function(
    dir,
    cells
) {
  n <- as.integer(cells$n)
  key_md5 <- NULL
  values <- list()
  for (b in cells$blocks) {
    path <- file.path(dir, b$file)
    if (!file.exists(path))
      stop("A block of the cells is missing: ", path, call. = FALSE)
    if (!identical(unname(tools::md5sum(path)), b$md5))
      stop("A block of the cells does not match the metadata (changed, or ",
           "written in part): ", path, call. = FALSE)
    if (b$kind == "key") key_md5 <- b$md5
    if (!is.null(b$key_md5) && !identical(b$key_md5, key_md5))
      stop("A block of the cells was written for other cells: ", path,
           call. = FALSE)
    a <- .npy_read(path)
    cols <- unlist(b$columns)
    types <- unlist(b$types)
    if (!is.matrix(a) || !identical(dim(a), c(n, length(cols))))
      stop("A block of the cells does not have the expected size: ", path,
           call. = FALSE)
    for (j in seq_along(cols)) {
      v <- a[, j]
      values[[cols[j]]] <- switch(types[j], integer = as.integer(v),
                                  logical = as.logical(v), as.double(v))
    }
  }
  # the codes of pheno columns: the code of the file of each cell
  for (d in cells$derived) {
    codes <- if (!is.null(values$file_no))
      unlist(d$codes)[match(values$file_no, unlist(d$file_no))]
    if (is.null(codes) || anyNA(codes))
      stop("The codes of the pheno column '", d$pheno_col, "' cannot be ",
           "rebuilt: a file of the cells has no code.", call. = FALSE)
    values[[d$column]] <- if (identical(d$type, "integer"))
      as.integer(codes) else as.double(codes)
  }
  order <- unlist(cells$columns)
  absent <- setdiff(order, names(values))
  if (length(absent))
    stop("Columns of the cells without block: ", paste(absent, collapse = ", "),
         call. = FALSE)
  x <- structure(values[order], class = "data.frame",
                 row.names = .set_row_names(n))
  switch(cells$class,
         matrix = as.matrix(x),
         data.table = data.table::as.data.table(x),
         x)
}

# delete the files of the folder of blocks that the metadata does not list;
# the folder itself when there are no cells
.cells_prune <- function(dir, cells) {
  if (!dir.exists(dir)) return(invisible(NULL))
  if (is.null(cells)) return(invisible(unlink(dir, recursive = TRUE)))
  keep <- vapply(cells$blocks, `[[`, "", "file")
  old <- setdiff(list.files(dir, all.files = TRUE, no.. = TRUE), keep)
  unlink(file.path(dir, old), recursive = TRUE)
  invisible(NULL)
}
