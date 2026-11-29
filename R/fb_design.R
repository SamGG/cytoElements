# Checks of the experimental design written in the pheno table (batch,
# conditions, reference files and batches) and comparison of two versions of
# a table, used to report what a user changed in the metadata file.

# ---- values read from a spreadsheet ------------------------------------

# The values as trimmed text; empty text becomes NA. Dates are written the
# same way whatever their type, so that a date read back from Excel equals the
# one of the flowBunch.
fb_text <- function(
    x
) {
  if (inherits(x, c("POSIXct", "Date"))) {
    out <- format(x, "%Y-%m-%d %H:%M:%S")
    out <- sub(" 00:00:00$", "", out)
    out[is.na(x)] <- NA_character_
  } else {
    out <- as.character(x)
  }
  out <- trimws(out)
  out[!is.na(out) & !nzchar(out)] <- NA_character_
  out
}


# TRUE where a cell of a "is reference" column is filled in with a mark.
fb_is_marked <- function(
    x
) {
  tolower(fb_text(x)) %in% c("1", "true", "yes", "y", "x", "ref")
}


# Element by element equality, for two vectors of the same length. Empty and
# NA are the same; numbers are equal within the precision of a spreadsheet.
fb_same_value <- function(
    a,
    b
) {
  ta <- fb_text(a)
  tb <- fb_text(b)
  same <- (is.na(ta) & is.na(tb)) | (!is.na(ta) & !is.na(tb) & ta == tb)
  todo <- which(!same & !is.na(ta) & !is.na(tb))
  if (length(todo)) {
    na <- suppressWarnings(as.numeric(ta[todo]))
    nb <- suppressWarnings(as.numeric(tb[todo]))
    close <- !is.na(na) & !is.na(nb) &
      abs(na - nb) <= 1e-9 * pmax(1, abs(na), abs(nb))
    same[todo[close]] <- TRUE
  }
  same
}


#' @title fb_diff_table
#'
#' @description Compare two versions of a table (for instance the pheno table
#'   of a flowBunch and the one read back from the metadata file edited by a
#'   user). The rows are matched by a key column, so a different order of the
#'   rows is not a change. Empty cells and `NA` are the same, and numbers or
#'   dates that went through a spreadsheet are compared as such.
#'
#' @param old,new data.frames to compare.
#' @param key Character. Name of the column that identifies a row (for
#'   instance `file_name` for the pheno table, `fcs_colname` for the panel
#'   table). It must be in both tables.
#'
#' @return A list with:
#'   * `changes`: a data.frame with one row per changed cell (`key`, `column`,
#'     `old`, `new`), for the rows and columns found in both tables;
#'   * `added`, `removed`: keys only found in `new`, or only in `old`;
#'   * `columns_added`, `columns_removed`: columns only found in `new`, or only
#'     in `old`;
#'   * `duplicated`: keys found several times in `new` (only the first one is
#'     compared).
#'
#' @importFrom checkmate assertDataFrame assertString
#' @export
fb_diff_table <- function(
    old,
    new,
    key
) {
  assertDataFrame(old)
  assertDataFrame(new)
  assertString(key)
  if (!key %in% colnames(old) || !key %in% colnames(new))
    stop("The key column '", key, "' must be in both tables.", call. = FALSE)
  old_keys <- fb_text(old[[key]])
  new_keys <- fb_text(new[[key]])
  common <- intersect(old_keys, new_keys)
  in_old <- match(common, old_keys)
  in_new <- match(common, new_keys)
  cols <- setdiff(intersect(colnames(old), colnames(new)), key)
  rows <- lapply(cols, function(col) {
    a <- old[[col]][in_old]
    b <- new[[col]][in_new]
    differs <- !fb_same_value(a, b)
    if (!any(differs)) return(NULL)
    data.frame(
      key = common[differs], column = col,
      old = fb_text(a[differs]), new = fb_text(b[differs]),
      stringsAsFactors = FALSE
    )
  })
  changes <- do.call(rbind, rows)
  if (is.null(changes))
    changes <- data.frame(
      key = character(0), column = character(0),
      old = character(0), new = character(0), stringsAsFactors = FALSE
    )
  list(
    changes = changes,
    added = setdiff(new_keys, old_keys),
    removed = setdiff(old_keys, new_keys),
    columns_added = setdiff(colnames(new), colnames(old)),
    columns_removed = setdiff(colnames(old), colnames(new)),
    duplicated = unique(new_keys[duplicated(new_keys)])
  )
}


# ---- design --------------------------------------------------------------

# "a, b, c" or "a, b, c, ... (+4 more)"
fb_first <- function(
    x,
    n = 5
) {
  x <- unique(as.character(x))
  if (length(x) <= n) return(paste(x, collapse = ", "))
  paste0(paste(x[seq_len(n)], collapse = ", "), ", ... (+", length(x) - n,
         " more)")
}


#' @title fb_design_check
#'
#' @description Check the experimental design written in the pheno table: which
#'   batch and condition each file belongs to, and which files and batches are
#'   references. The checks that can make the design unusable are reported as
#'   errors, the others as warnings.
#'
#' @param obj A flowBunch object or the pheno data.frame.
#' @param batch_col,condition_col Character. Columns holding the batch and the
#'   condition of each file.
#' @param file_ref_col,batch_ref_col Character. Columns marking the reference
#'   files and the reference batches. A cell is marked with 1, TRUE, yes, y, x
#'   or ref (any case); empty means not a reference.
#' @param count_col Character. Column holding the number of cells of each file.
#' @param require_batch,require_condition Logical. Every file must have a batch
#'   (a condition).
#' @param require_ref_file Logical. Every batch must hold at least one
#'   reference file.
#' @param require_ref_batch Logical. One batch must be marked as the reference
#'   batch. The batch is flagged in `batch_ref_col` on a row where `file_ref_col`
#'   is flagged too (flagging a file that is not a reference file is an error).
#' @param min_files Integer. Warn about the batches and conditions that hold
#'   fewer files.
#' @param count_ratio Numeric. Warn when the mean number of cells of the
#'   batches differs by more than this factor.
#'
#' @return A list with `issues` (a data.frame: `level` = "error" or "warning",
#'   `check`, `message`), `ok` (no error), `design` (the table of the number of
#'   files by batch and condition) and `batches` (a data.frame with one row per
#'   batch: files, conditions, reference files, cells).
#'
#' @importFrom checkmate assertFlag assertString assertNumber
#' @export
fb_design_check <- function(
    obj,
    batch_col = "batch",
    condition_col = "condition",
    file_ref_col = "file_is_ref",
    batch_ref_col = "batch_is_ref",
    count_col = "TOT",
    require_batch = TRUE,
    require_condition = TRUE,
    require_ref_file = FALSE,
    require_ref_batch = FALSE,
    min_files = 2,
    count_ratio = 3
) {
  if (inherits(obj, "flowBunch")) {
    pheno <- obj@pheno
  } else {
    assertDataFrame(obj)
    pheno <- obj
  }
  for (a in c(batch_col, condition_col, file_ref_col, batch_ref_col,
              count_col))
    assertString(a)
  for (a in list(require_batch, require_condition, require_ref_file,
                 require_ref_batch))
    assertFlag(a)
  assertNumber(min_files, lower = 0)
  assertNumber(count_ratio, lower = 1)

  issues <- data.frame(
    level = character(0), check = character(0), message = character(0),
    stringsAsFactors = FALSE
  )
  add <- function(level, check, message) {
    issues[nrow(issues) + 1, ] <<- list(level, check, message)
  }
  n <- nrow(pheno)
  files <- if ("file_name" %in% colnames(pheno)) {
    fb_text(pheno$file_name)
  } else {
    as.character(seq_len(n))
  }
  # a column the design cannot do without is an error when it is missing
  column <- function(col, required, check) {
    if (col %in% colnames(pheno)) return(pheno[[col]])
    if (required)
      add("error", check, paste0("The column '", col, "' is missing."))
    NULL
  }
  batch_raw <- column(batch_col, require_batch, "batch")
  cond_raw <- column(condition_col, require_condition, "condition")
  file_ref_raw <- column(file_ref_col, require_ref_file, "reference file")
  batch_ref_raw <- column(batch_ref_col, require_ref_batch, "reference batch")
  batch <- if (is.null(batch_raw)) rep(NA_character_, n) else fb_text(batch_raw)
  cond <- if (is.null(cond_raw)) rep(NA_character_, n) else fb_text(cond_raw)

  if (anyDuplicated(files[!is.na(files)]))
    add("error", "files", paste0(
      "Files listed several times: ",
      fb_first(files[duplicated(files) & !is.na(files)])))

  if (require_batch && !is.null(batch_raw) && anyNA(batch))
    add("error", "batch", paste0(
      sum(is.na(batch)), " file(s) without a batch: ",
      fb_first(files[is.na(batch)])))
  if (require_condition && !is.null(cond_raw) && anyNA(cond))
    add("error", "condition", paste0(
      sum(is.na(cond)), " file(s) without a condition: ",
      fb_first(files[is.na(cond)])))

  # reference files
  file_ref <- if (is.null(file_ref_raw)) {
    rep(FALSE, n)
  } else {
    fb_is_marked(file_ref_raw)
  }
  batches <- sort(unique(batch[!is.na(batch)]))
  if (require_ref_file && !is.null(file_ref_raw)) {
    no_ref <- batches[!vapply(
      batches, function(b) any(file_ref[which(batch == b)]), logical(1)
    )]
    if (length(no_ref))
      add("error", "reference file", paste0(
        "Batch(es) without a reference file: ", fb_first(no_ref)))
  }
  # reference batches
  batch_ref <- if (is.null(batch_ref_raw)) {
    rep(FALSE, n)
  } else {
    fb_is_marked(batch_ref_raw)
  }
  # only checked when required: a column left as it is must not make errors
  if (require_ref_batch && !is.null(batch_ref_raw)) {
    # the reference batch is flagged on a reference file of that batch
    misplaced <- batch_ref & !file_ref
    if (any(misplaced))
      add("error", "reference batch", paste0(
        "The reference batch is flagged on ", sum(misplaced),
        " file(s) that are not flagged as reference files: ",
        fb_first(files[misplaced])))
    ref_batches <- batches[vapply(
      batches, function(b) any(batch_ref[which(batch == b)]), logical(1)
    )]
    if (length(ref_batches) == 0)
      add("error", "reference batch", "No batch is marked as the reference.")
    if (length(ref_batches) > 1)
      add("error", "reference batch",
          paste0("Several reference batches: ", fb_first(ref_batches)))
  }

  # design: files by batch and condition
  both <- !is.na(batch) & !is.na(cond)
  design <- if (any(both)) table(batch[both], cond[both]) else NULL
  if (!is.null(design)) {
    names(dimnames(design)) <- c("batch", "condition")
    small_b <- rownames(design)[rowSums(design) < min_files]
    small_c <- colnames(design)[colSums(design) < min_files]
    if (length(small_b))
      add("warning", "group size", paste0(
        "Batch(es) with fewer than ", min_files, " file(s): ",
        fb_first(small_b)))
    if (length(small_c))
      add("warning", "group size", paste0(
        "Condition(s) with fewer than ", min_files, " file(s): ",
        fb_first(small_c)))
    if (nrow(design) > 1 && ncol(design) > 1) {
      if (all(rowSums(design > 0) == 1))
        add("warning", "confounding",
            "Each batch holds a single condition: batch and condition cannot be separated.")
      else if (all(colSums(design > 0) == 1))
        add("warning", "confounding",
            "Each condition is in a single batch: batch and condition cannot be separated.")
      absent <- which(design == 0, arr.ind = TRUE)
      if (nrow(absent))
        add("warning", "balance", paste0(
          "Conditions absent from a batch: ",
          fb_first(paste0(rownames(design)[absent[, 1]], " / ",
                          colnames(design)[absent[, 2]]))))
      else if (length(unique(as.vector(design))) > 1)
        add("warning", "balance",
            "The numbers of files differ between the batch and condition groups.")
    }
  }

  # cells per batch
  cells <- if (count_col %in% colnames(pheno)) {
    suppressWarnings(as.numeric(pheno[[count_col]]))
  } else {
    rep(NA_real_, n)
  }
  summary <- data.frame(
    batch = batches,
    files = vapply(batches, function(b) sum(batch == b, na.rm = TRUE),
                   numeric(1)),
    conditions = vapply(batches, function(b) {
      paste(sort(unique(cond[which(batch == b)])), collapse = ", ")
    }, character(1)),
    ref_files = vapply(batches, function(b) {
      sum(file_ref[which(batch == b)])
    }, numeric(1)),
    cells = vapply(batches, function(b) {
      sum(cells[which(batch == b)], na.rm = TRUE)
    }, numeric(1)),
    stringsAsFactors = FALSE
  )
  rownames(summary) <- NULL
  if (length(batches) > 1 && any(!is.na(cells))) {
    mean_cells <- vapply(batches, function(b) {
      mean(cells[which(batch == b)], na.rm = TRUE)
    }, numeric(1))
    mean_cells <- mean_cells[is.finite(mean_cells) & mean_cells > 0]
    if (length(mean_cells) > 1 && max(mean_cells) / min(mean_cells) > count_ratio)
      add("warning", "cells", paste0(
        "The mean number of cells per file differs by more than ", count_ratio,
        " between batches (", fb_first(names(mean_cells)[
          c(which.min(mean_cells), which.max(mean_cells))]), ")."))
  }

  list(
    issues = issues, ok = !any(issues$level == "error"),
    design = design, batches = summary
  )
}
