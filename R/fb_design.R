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


# max / min of the sizes of the groups; 0 in a group (absent) is Inf, and NA
# when no ratio can be given (fewer than 2 groups, unknown size, all empty)
fb_group_ratio <- function(
    x
) {
  if (length(x) < 2 || anyNA(x)) return(NA_real_)
  if (min(x) == 0) return(if (max(x) == 0) NA_real_ else Inf)
  max(x) / min(x)
}


#' @title fb_group_balance
#'
#' @description Judge how balanced the conditions are, in each batch and over
#'   all the files. The groups are the files of a condition in a batch; a
#'   condition without file in a batch counts for 0 (ratio `Inf`). The status
#'   relies on the number of files, both the ratio of the largest to the
#'   smallest group and the size of the smallest one, because a ratio alone
#'   cannot tell 2 vs 1 file (too few) from 200 vs 100 (fine). The cells are
#'   reported next to it, as a diagnostic.
#'
#' @param design A table (or matrix) of the number of files, batches in rows
#'   and conditions in columns, as given by `fb_design_check()`.
#' @param cells `NULL`, or a table of the same shape with the number of cells
#'   of each group (`NA` when unknown).
#' @param max_ratio Numeric. Largest accepted ratio of the numbers of files
#'   between the conditions.
#' @param min_group Numeric. Smallest accepted number of files in a group.
#' @param max_cells_ratio Numeric. Same as `max_ratio`, for the numbers of
#'   cells of the conditions that have files.
#'
#' @return A data.frame with one row per batch and, when there are several
#'   batches, a last row for all of them (`kind` is "batch" or "overall"):
#'   `scope`, `files`, `n_min`, `n_max`, `n_missing` (conditions without file),
#'   `ratio`, `status`, `reason`, `cells_min`, `cells_max`, `cells_ratio`,
#'   `cells_flag`. The status is, in this order:
#'   * "missing": a condition has no file;
#'   * "fragile": the smallest group has fewer than `min_group` files;
#'   * "unbalanced": the ratio is above `max_ratio`, with groups that are large
#'     enough (weighting or subsampling may be needed);
#'   * "ok".
#'
#'   `cells_flag` is TRUE when the status is "ok" but the cells are unbalanced:
#'   the numbers of files hide the problem.
#'
#' @importFrom checkmate assertNumber
#' @export
fb_group_balance <- function(
    design,
    cells = NULL,
    max_ratio = 3,
    min_group = 2,
    max_cells_ratio = 3
) {
  assertNumber(max_ratio, lower = 1)
  assertNumber(min_group, lower = 0)
  assertNumber(max_cells_ratio, lower = 1)
  as_matrix <- function(x) {
    if (length(dim(x)) != 2)
      stop("design and cells must have two dimensions.", call. = FALSE)
    m <- matrix(as.numeric(x), nrow = nrow(x))
    dimnames(m) <- unname(dimnames(x))
    m
  }
  d <- as_matrix(design)
  if (!is.null(cells)) {
    cells <- as_matrix(cells)
    if (!identical(dim(cells), dim(d)))
      stop("design and cells must have the same dimensions.", call. = FALSE)
    cells[d == 0] <- 0                 # no file, no cell
  }
  conds <- colnames(d)
  if (is.null(conds)) conds <- as.character(seq_len(ncol(d)))
  batches <- rownames(d)
  if (is.null(batches)) batches <- as.character(seq_len(nrow(d)))

  one <- function(scope, kind, n, cl) {
    ratio <- fb_group_ratio(n)
    status <- if (length(n) >= 2 && min(n) == 0) {
      "missing"
    } else if (min(n) < min_group) {
      "fragile"
    } else if (!is.na(ratio) && ratio > max_ratio) {
      "unbalanced"
    } else {
      "ok"
    }
    reason <- switch(
      status,
      missing = paste0("no file for ", fb_first(conds[n == 0])),
      fragile = paste0(
        "only ", min(n), " file(s) for ", fb_first(conds[n == min(n)]),
        " (minimum ", min_group, ")"),
      unbalanced = sprintf(
        "%g files for %s, %g for %s (ratio %.1f)", max(n),
        fb_first(conds[n == max(n)]), min(n), fb_first(conds[n == min(n)]),
        ratio),
      ""
    )
    # cells: the conditions that have files only (an absent one is "missing")
    has <- n > 0
    cl_ratio <- NA_real_
    cl_min <- cl_max <- NA_real_
    if (!is.null(cl) && any(has) && !anyNA(cl[has])) {
      cl_min <- min(cl[has])
      cl_max <- max(cl[has])
      cl_ratio <- fb_group_ratio(cl[has])
    }
    data.frame(
      scope = scope, kind = kind, files = sum(n), n_min = min(n),
      n_max = max(n), n_missing = sum(n == 0), ratio = ratio,
      status = status, reason = reason, cells_min = cl_min, cells_max = cl_max,
      cells_ratio = cl_ratio,
      cells_flag = status == "ok" && !is.na(cl_ratio) &&
        cl_ratio > max_cells_ratio,
      stringsAsFactors = FALSE
    )
  }
  rows <- lapply(seq_len(nrow(d)), function(i) {
    one(batches[i], "batch", d[i, ], if (is.null(cells)) NULL else cells[i, ])
  })
  if (nrow(d) > 1) {
    rows[[length(rows) + 1]] <- one(
      "(all)", "overall", colSums(d),
      if (is.null(cells)) NULL else colSums(cells)
    )
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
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
#'   batches differs by more than this factor, and when the number of cells of
#'   the conditions differs by more than this factor while the numbers of files
#'   look fine.
#' @param max_group_ratio Numeric. Warn when the number of files of the
#'   conditions differs by more than this factor, in a batch or overall.
#' @param min_group Numeric. Warn when the smallest group (the files of a
#'   condition in a batch) holds fewer files. See `fb_group_balance()`.
#'
#' @return A list with `issues` (a data.frame: `level` = "error" or "warning",
#'   `check`, `message`), `ok` (no error), `design` (the table of the number of
#'   files by batch and condition), `balance` (see `fb_group_balance()`, `NULL`
#'   without design) and `batches` (a data.frame with one row per batch: files,
#'   conditions, reference files, cells, `max_group_ratio`).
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
    count_ratio = 3,
    max_group_ratio = 3,
    min_group = 2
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
  assertNumber(max_group_ratio, lower = 1)
  assertNumber(min_group, lower = 0)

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

  # cells of each file
  cells <- if (count_col %in% colnames(pheno)) {
    suppressWarnings(as.numeric(pheno[[count_col]]))
  } else {
    rep(NA_real_, n)
  }

  # design: files by batch and condition
  both <- !is.na(batch) & !is.na(cond)
  design <- if (any(both)) table(batch[both], cond[both]) else NULL
  balance <- NULL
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
    }
    # balance of the conditions: ratio and size of the groups
    cells_tab <- NULL
    if (any(!is.na(cells[both]))) {
      cells_tab <- tapply(
        cells[both],
        list(factor(batch[both], rownames(design)),
             factor(cond[both], colnames(design))),
        function(x) if (anyNA(x)) NA_real_ else sum(x)
      )
    }
    balance <- fb_group_balance(
      design, cells_tab, max_ratio = max_group_ratio, min_group = min_group,
      max_cells_ratio = count_ratio
    )
    absent <- which(design == 0, arr.ind = TRUE)
    if (nrow(absent))
      add("warning", "balance", paste0(
        "Conditions absent from a batch: ",
        fb_first(paste0(rownames(design)[absent[, 1]], " / ",
                        colnames(design)[absent[, 2]]))))
    scopes <- function(rows, value, fmt) {
      fb_first(paste0(rows$scope, " (", sprintf(fmt, rows[[value]]), ")"),
               n = 8)
    }
    fragile <- balance[balance$status == "fragile", ]
    if (nrow(fragile))
      add("warning", "balance", paste0(
        "Smallest group of files (batch and condition) has fewer than ",
        min_group, " file(s) in: ", scopes(fragile, "n_min", "%g")))
    unbalanced <- balance[balance$status == "unbalanced", ]
    if (nrow(unbalanced))
      add("warning", "balance", paste0(
        "The numbers of files of the conditions differ by more than ",
        max_group_ratio, " times in: ", scopes(unbalanced, "ratio", "%.1f")))
    cells_flag <- balance[balance$cells_flag, ]
    if (nrow(cells_flag))
      add("warning", "group cells", paste0(
        "The numbers of cells of the conditions differ by more than ",
        count_ratio, " times in: ", scopes(cells_flag, "cells_ratio", "%.1f")))
  }

  # cells per batch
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
  summary$max_group_ratio <- rep(NA_real_, length(batches))
  if (!is.null(balance)) {
    per_batch <- balance[balance$kind == "batch", ]
    summary$max_group_ratio <- per_batch$ratio[match(batches, per_batch$scope)]
  }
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
    design = design, balance = balance, batches = summary
  )
}
