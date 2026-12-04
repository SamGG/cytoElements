# Rules applied when the metadata file of a flowBunch is read back after a user
# edited it: what is accepted, what is taken back from the flowBunch, what is
# refused, and the checks that tell whether a flowBunch is consistent.

# columns of pheno taken back from the flowBunch when removed or changed
.meta_pheno_fixed <- c("file_no", "TOT", "acq_datetime", "acq_date")
# columns of the FCS files that may be removed, but not changed
.meta_pheno_removable <- c("PAR", "DATE", "BTIM", "ETIM")
# columns that belong to the FCS files section of the report
.meta_fcs_cols <- c("TOT", "acq_datetime", "acq_date", .meta_pheno_removable)

# a table of problems, one row each
.meta_issues <- function(
    level = character(0),
    section = character(0),
    message = character(0)
) {
  data.frame(
    level = level, section = section, message = message,
    stringsAsFactors = FALSE
  )
}


# the names of the extra transformation columns of the panel
.meta_extra_cols <- function() {
  extras <- unique(unlist(lapply(.tr_methods, function(m) names(m$extras))))
  paste0("transf_", extras)
}


# TRUE when the flowBunch holds cells
.meta_has_cells <- function(
    fb
) {
  !is.null(fb@exprs) && nrow(fb@exprs) > 0
}


# the keys of the rows of a table, as text; file names are written with "/"
.meta_keys <- function(
    x,
    key
) {
  out <- fb_text(x[[key]])
  if (key == "file_name") fb_slash(out) else out
}


# why the rows of the edited table cannot be matched with the original ones
.meta_key_errors <- function(
    old_keys,
    new_keys,
    what
) {
  out <- character(0)
  added <- setdiff(new_keys, old_keys)
  if (length(added))
    out <- c(out, sprintf(
      "%d %s(s) are not in the flowBunch (added or renamed): %s",
      length(added), what, fb_first(added)))
  twice <- unique(new_keys[duplicated(new_keys)])
  if (length(twice))
    out <- c(out, paste0("Listed several times: ", fb_first(twice)))
  out
}


# fill the blank cells of a column that the original has filled
.meta_fill_blank <- function(
    new,
    old,
    idx,
    col
) {
  blank <- which(!is.na(idx) & is.na(fb_text(new[[col]])))
  blank <- blank[!is.na(fb_text(old[[col]][idx[blank]]))]
  if (length(blank)) {
    value <- old[[col]][idx[blank]]
    if (is.factor(value)) value <- as.character(value)
    new[[col]][blank] <- value
  }
  list(table = new, rows = blank)
}


# ---- pheno and FCS columns -----------------------------------------------

.meta_restore_pheno <- function(
    fb,
    new
) {
  old <- as.data.frame(fb@pheno)
  issues <- .meta_issues()
  add <- function(level, section, message) {
    issues <<- rbind(issues, .meta_issues(level, section, message))
  }
  if (!"file_name" %in% colnames(new)) {
    add("error", "pheno",
        "The column 'file_name' was removed: the files cannot be matched.")
    return(list(table = new, issues = issues, matched = FALSE))
  }
  new$file_name <- fb_slash(as.character(new$file_name))
  old_keys <- .meta_keys(old, "file_name")
  new_keys <- .meta_keys(new, "file_name")
  wrong <- .meta_key_errors(old_keys, new_keys, "file")
  for (m in wrong) add("error", "pheno", m)
  removed <- setdiff(old_keys, new_keys)
  if (length(removed) && !length(wrong)) {
    if (.meta_has_cells(fb))
      add("error", "pheno", sprintf(
        "%d file(s) cannot be removed because the flowBunch holds cells: %s",
        length(removed), fb_first(basename(removed))))
    else
      add("warning", "pheno", sprintf(
        "%d file(s) removed, left out of further analysis: %s",
        length(removed), fb_first(basename(removed))))
  }
  idx <- match(new_keys, old_keys)
  known <- which(!is.na(idx))

  for (col in c("sample_id", .meta_pheno_fixed, .meta_pheno_removable)) {
    if (!col %in% colnames(old)) next
    section <- if (col %in% .meta_fcs_cols) "FCS files" else "pheno"
    if (!col %in% colnames(new)) {
      if (col %in% .meta_pheno_removable) next
      new[[col]] <- old[[col]][idx]
      add("warning", section,
          paste0("The column '", col, "' was removed: restored."))
    } else if (col == "sample_id") {
      filled <- .meta_fill_blank(new, old, idx, col)
      new <- filled$table
      if (length(filled$rows))
        add("warning", section, sprintf(
          "%d blank cell(s) of 'sample_id' restored.", length(filled$rows)))
    } else {
      differs <- !fb_same_value(old[[col]][idx[known]], new[[col]][known])
      # the whole column is taken back, so that its type is the original one
      new[[col]] <- old[[col]][idx]
      if (any(differs))
        add("warning", section, sprintf(
          "%d changed value(s) of '%s' restored.", sum(differs), col))
    }
  }
  list(table = new, issues = issues, matched = !length(wrong))
}


# ---- panel ---------------------------------------------------------------

# put the removed channels back, each one after the channel that preceded it
.meta_insert_rows <- function(
    new,
    old,
    old_keys,
    removed
) {
  common <- intersect(colnames(old), colnames(new))
  for (key in removed) {
    at <- match(key, old_keys)
    keys <- .meta_keys(new, "fcs_colname")
    before <- old_keys[seq_len(at - 1)]
    prev <- before[before %in% keys]
    pos <- if (length(prev)) match(prev[length(prev)], keys) else 0
    n <- nrow(new)
    new[n + 1, common] <- old[at, common, drop = FALSE]
    order <- append(seq_len(n), n + 1, after = pos)
    new <- new[order, , drop = FALSE]
    row.names(new) <- NULL
  }
  new
}


.meta_restore_panel <- function(
    fb,
    new
) {
  old <- as.data.frame(fb@panel)
  issues <- .meta_issues()
  add <- function(level, section, message) {
    issues <<- rbind(issues, .meta_issues(level, section, message))
  }
  if (!"fcs_colname" %in% colnames(new)) {
    add("error", "panel",
        "The column 'fcs_colname' was removed: the channels cannot be matched.")
    return(list(table = new, issues = issues, matched = FALSE))
  }
  old_keys <- .meta_keys(old, "fcs_colname")
  new_keys <- .meta_keys(new, "fcs_colname")
  wrong <- .meta_key_errors(old_keys, new_keys, "channel")
  for (m in wrong) add("error", "panel", m)
  removed <- setdiff(old_keys, new_keys)
  if (length(removed) && !length(wrong)) {
    new <- .meta_insert_rows(new, old, old_keys, removed)
    add("warning", "panel", sprintf(
      "%d removed channel(s) restored: %s", length(removed), fb_first(removed)))
  }
  idx <- match(.meta_keys(new, "fcs_colname"), old_keys)

  required <- c("antigen", "transf_method", "transf_params",
                .meta_extra_cols(), .tr_limit_cols)
  for (col in intersect(required, colnames(old))) {
    if (col %in% colnames(new)) next
    new[[col]] <- old[[col]][idx]
    add("warning", if (col == "antigen") "panel" else "transformation",
        paste0("The column '", col, "' was removed: restored."))
  }
  if ("antigen" %in% colnames(old)) {
    filled <- .meta_fill_blank(new, old, idx, "antigen")
    new <- filled$table
    if (length(filled$rows))
      add("warning", "panel", sprintf(
        "%d blank cell(s) of 'antigen' restored.", length(filled$rows)))
  }
  list(table = new, issues = issues, matched = !length(wrong), idx = idx)
}


# ---- transformations -----------------------------------------------------

# the values of a transformation column as they act: no method is "none", and
# an extra parameter not set has its default value
.meta_effective <- function(
    x,
    col
) {
  out <- fb_text(x)
  if (col == "transf_method") out[is.na(out)] <- "none"
  if (col == "transf_offset") out[is.na(out)] <- "0"
  out
}


.meta_restore_transforms <- function(
    fb,
    new,
    idx
) {
  old <- as.data.frame(fb@panel)
  issues <- .meta_issues()
  add <- function(message) {
    issues <<- rbind(issues, .meta_issues("warning", "transformation", message))
  }
  locked <- .meta_has_cells(fb) && isTRUE(fb@options$transformed)
  cols <- c("transf_method", "transf_params", .meta_extra_cols())
  if (locked) {
    # the cells are transformed: their transformations cannot change
    known <- which(!is.na(idx))
    for (col in cols) {
      if (col %in% colnames(old)) {
        differs <- !fb_same_value(
          .meta_effective(old[[col]][idx[known]], col),
          .meta_effective(new[[col]][known], col)
        )
        new[[col]] <- old[[col]][idx]
        if (any(differs))
          add(sprintf(
            "%d change(s) of '%s' undone: the cells are already transformed.",
            sum(differs), col))
      } else if (col %in% colnames(new)) {
        if (any(!is.na(fb_text(new[[col]]))))
          add(paste0("The new column '", col, "' was dropped: the cells are ",
                     "already transformed."))
        new[[col]] <- NULL
      }
    }
  } else if (all(c("transf_method", "transf_params") %in% colnames(old))) {
    method <- fb_text(new$transf_method)
    lost <- which(
      !is.na(idx) & !is.na(method) & method != "none" &
        method == fb_text(old$transf_method)[idx] &
        is.na(fb_text(new$transf_params)) &
        !is.na(fb_text(old$transf_params)[idx])
    )
    if (length(lost)) {
      new$transf_params[lost] <- old$transf_params[idx[lost]]
      add(sprintf("%d blank cell(s) of 'transf_params' restored.",
                  length(lost)))
    }
  }
  list(table = new, issues = issues, locked = locked)
}


# the channels of the panel whose transformation cannot be built, as messages
.meta_transform_errors <- function(
    panel
) {
  if (!all(c("fcs_colname", "transf_method", "transf_params") %in%
             colnames(panel)))
    return(character(0))
  method <- fb_text(panel$transf_method)
  out <- character(0)
  for (i in which(!is.na(method))) {
    problem <- tryCatch(
      {
        entry <- .tr_method(method[i])
        entry$params(panel$transf_params[i])
        for (nm in names(entry$extras)) {
          col <- paste0("transf_", nm)
          if (!col %in% colnames(panel)) next
          raw <- fb_text(panel[[col]][i])
          if (!is.na(raw) && !is.finite(suppressWarnings(as.numeric(raw))))
            stop("the ", nm, " must be a finite number", call. = FALSE)
        }
        NULL
      },
      error = function(e) conditionMessage(e)
    )
    if (!is.null(problem))
      out <- c(out, paste0(panel$fcs_colname[i], ": ", problem))
  }
  out
}


# the channels that have a transformation method
.meta_transformed_channels <- function(
    panel
) {
  as.character(panel$fcs_colname)[!is.na(fb_text(panel$transf_method))]
}


# build the functions of the panel and drop those of channels without method
.meta_rebuild_transforms <- function(
    fb
) {
  channels <- .meta_transformed_channels(fb@panel)
  for (slot in c("transforms", "revtransforms")) {
    funs <- fb@options[[slot]]
    if (length(funs))
      fb@options[[slot]] <- funs[names(funs) %in% channels]
  }
  if (length(channels)) fb <- fb_tr_update_from_panel(fb)
  fb
}


# ---- consistency ---------------------------------------------------------

#' @title fb_check_consistency
#'
#' @description Check that a flowBunch is consistent: its pheno and panel
#'   tables, its transformations, its FCS files and its cells. The FCS files are
#'   only looked for, not opened. The experimental design is not checked, see
#'   \code{\link{fb_design_check}}.
#'
#' @param fb a flowBunch.
#'
#' @return a data.frame with one row per problem: `level` ("error" or
#'   "warning"), `section` ("pheno", "panel", "transformation", "FCS files" or
#'   "other") and `message`. No row when nothing is wrong.
#'
#' @importFrom checkmate assertClass
#' @export
fb_check_consistency <- function(
    fb
) {
  assertClass(fb, "flowBunch")
  pheno <- as.data.frame(fb@pheno)
  panel <- as.data.frame(fb@panel)
  issues <- .meta_issues()
  add <- function(section, message, level = "error") {
    issues <<- rbind(issues, .meta_issues(level, section, message))
  }

  # pheno
  if (!nrow(pheno)) add("pheno", "There is no file.")
  for (col in c("file_name", "sample_id")) {
    if (!col %in% colnames(pheno))
      add("pheno", paste0("The column '", col, "' is missing."))
    else if (anyNA(fb_text(pheno[[col]])))
      add("pheno", paste0("The column '", col, "' has blank cells."))
  }
  if ("file_name" %in% colnames(pheno)) {
    names <- .meta_keys(pheno, "file_name")
    twice <- unique(names[duplicated(names) & !is.na(names)])
    if (length(twice))
      add("pheno", paste0("Files listed several times: ", fb_first(twice)))
  }
  if ("sample_id" %in% colnames(pheno)) {
    ids <- fb_text(pheno$sample_id)
    twice <- unique(ids[duplicated(ids) & !is.na(ids)])
    if (length(twice))
      add("pheno", paste0("'sample_id' is not unique: ", fb_first(twice)),
          "warning")
  }
  if ("file_no" %in% colnames(pheno)) {
    no <- suppressWarnings(as.numeric(fb_text(pheno$file_no)))
    if (anyNA(no) || any(no < 1 | no != round(no)) || anyDuplicated(no))
      add("pheno", "'file_no' must hold unique whole numbers of at least 1.")
  }

  # panel
  if (!nrow(panel)) add("panel", "There is no channel.")
  for (col in c("fcs_colname", "antigen")) {
    if (!col %in% colnames(panel))
      add("panel", paste0("The column '", col, "' is missing."))
  }
  if ("fcs_colname" %in% colnames(panel)) {
    channels <- fb_text(panel$fcs_colname)
    if (anyNA(channels)) add("panel", "'fcs_colname' has blank cells.")
    twice <- unique(channels[duplicated(channels) & !is.na(channels)])
    if (length(twice))
      add("panel", paste0("Channels listed several times: ", fb_first(twice)))
  }

  # transformations
  has <- c("transf_method", "transf_params") %in% colnames(panel)
  if (xor(has[1], has[2]))
    add("transformation",
        "'transf_method' and 'transf_params' must be both present or absent.")
  if (all(has) && "fcs_colname" %in% colnames(panel)) {
    wrong <- .meta_transform_errors(panel)
    for (m in wrong) add("transformation", m)
    if (!length(wrong)) {
      expected <- .meta_transformed_channels(panel)
      for (slot in c("transforms", "revtransforms")) {
        found <- names(fb@options[[slot]])
        missing <- setdiff(expected, found)
        extra <- setdiff(found, expected)
        if (length(missing))
          add("transformation", paste0(
            "No function in '", slot, "' for: ", fb_first(missing)))
        if (length(extra))
          add("transformation", paste0(
            "Left over function in '", slot, "' for: ", fb_first(extra)))
      }
    }
  }

  # FCS files
  if ("file_name" %in% colnames(pheno) && nrow(pheno)) {
    files <- as.character(pheno$file_name)
    lost <- is.na(fb_resolve_fcs(fb, files))
    if (any(lost))
      add("FCS files", sprintf(
        "%d of %d FCS file(s) not found, e.g. %s", sum(lost), length(lost),
        fb_first(files[lost], n = 3)))
  }

  # cells
  if (.meta_has_cells(fb)) {
    cells <- fb@exprs
    if (!"file_no" %in% colnames(cells) || !"file_no" %in% colnames(pheno)) {
      add("other", "The cells need a 'file_no' column, in them and in pheno.")
    } else {
      lost <- setdiff(unique(cells[["file_no", exact = TRUE]]), pheno$file_no)
      if (length(lost))
        add("other", paste0(
          "Cells of files that are not in pheno, file_no: ", fb_first(lost)))
    }
    technical <- c("file_no", "cell_no",
                   if ("fcs_colname" %in% colnames(fb@label))
                     fb@label$fcs_colname,
                   # results of an analysis, see fb_import_analysis
                   fb@procs$analysis$fcs_colname)
    unknown <- setdiff(colnames(cells), c(technical, panel$fcs_colname))
    if (length(unknown))
      add("other", paste0(
        "Channels of the cells that are not in the panel: ", fb_first(unknown)))
  }
  issues
}


# ---- reading the edited file ---------------------------------------------

#' @title fb_meta_restore
#'
#' @description Read the metadata file of a flowBunch edited by a user, take
#'   back from the flowBunch what must not be lost or changed, and check the
#'   result with \code{\link{fb_check_consistency}}. Nothing is written.
#'
#' @details The rules are:
#'   * pheno: `file_name` identifies a file; files cannot be added or renamed,
#'     and cannot be removed when the flowBunch holds cells. `sample_id`
#'     (removed or blank) and `file_no` (removed or changed) are restored.
#'   * panel: `fcs_colname` identifies a channel; channels cannot be added or
#'     renamed, removed ones are restored. `antigen` is restored when removed or
#'     blank.
#'   * transformations: their columns and the display limits are restored when
#'     removed, and a blank cofactor when the method needs it. When the cells
#'     are already transformed, method, cofactor and offset cannot change.
#'   * FCS files: `TOT`, `acq_datetime` and `acq_date` are restored when removed
#'     or changed; `PAR`, `DATE`, `BTIM` and `ETIM` may be removed, but changed
#'     values are restored.
#'   * a missing sheet is taken from the flowBunch.
#'
#' @param fb the flowBunch as it was before the edits.
#' @param file string, path of the edited metadata file.
#'
#' @return a list with:
#'   * `fb`: the flowBunch with the edited and restored tables (`NULL` when the
#'     file cannot be read);
#'   * `issues`: see \code{\link{fb_check_consistency}}; a restored value is a
#'     warning;
#'   * `diff_pheno`, `diff_panel`: the accepted changes, see
#'     \code{\link{fb_diff_table}} (`NULL` when the rows cannot be matched);
#'   * `ok`: `TRUE` when there is no error, so that `fb` can be written.
#'
#' @importFrom checkmate assertClass assertString
#' @importFrom readxl excel_sheets
#' @export
fb_meta_restore <- function(
    fb,
    file
) {
  assertClass(fb, "flowBunch")
  assertString(file)
  result <- function(new, issues, diff_pheno = NULL, diff_panel = NULL) {
    row.names(issues) <- NULL
    list(
      fb = new, issues = issues,
      diff_pheno = diff_pheno, diff_panel = diff_panel,
      ok = !is.null(new) && !any(issues$level == "error")
    )
  }
  failed <- function(message) {
    result(NULL, .meta_issues("error", "other", message))
  }
  if (!file.exists(file))
    return(failed(paste0("The metadata file does not exist: ", file)))
  read <- tryCatch(
    list(sheets = readxl::excel_sheets(file), fb = fb_read_meta(fb, file)),
    error = function(e) list(error = conditionMessage(e))
  )
  if (!is.null(read$error))
    return(failed(paste0("The metadata file cannot be read: ", read$error)))

  new <- read$fb
  issues <- .meta_issues()
  for (sheet in setdiff(c("pheno", "panel"), read$sheets)) {
    issues <- rbind(issues, .meta_issues(
      "warning", "other",
      paste0("The sheet '", sheet, "' is missing: restored.")))
  }

  pheno <- .meta_restore_pheno(fb, as.data.frame(new@pheno))
  row.names(pheno$table) <- NULL
  new@pheno <- pheno$table
  issues <- rbind(issues, pheno$issues)

  panel <- .meta_restore_panel(fb, as.data.frame(new@panel))
  issues <- rbind(issues, panel$issues)
  new@panel <- panel$table
  locked <- FALSE
  if (panel$matched) {
    transf <- .meta_restore_transforms(fb, panel$table, panel$idx)
    new@panel <- transf$table
    locked <- transf$locked
    issues <- rbind(issues, transf$issues)
  }

  diff_pheno <- diff_panel <- NULL
  if ("file_name" %in% colnames(new@pheno)) {
    old <- as.data.frame(fb@pheno)
    old$file_name <- fb_slash(as.character(old$file_name))
    diff_pheno <- fb_diff_table(old, new@pheno, "file_name")
  }
  if ("fcs_colname" %in% colnames(new@panel))
    diff_panel <- fb_diff_table(
      as.data.frame(fb@panel), new@panel, "fcs_colname")

  # the checks need rows that match; their problems are listed first otherwise
  if (pheno$matched && panel$matched) {
    failure <- NULL
    rebuild <- !locked &&
      all(c("transf_method", "transf_params") %in% colnames(new@panel)) &&
      !length(.meta_transform_errors(new@panel))
    if (rebuild) {
      built <- tryCatch(
        list(fb = .meta_rebuild_transforms(new)),
        error = function(e) list(error = conditionMessage(e))
      )
      if (is.null(built$fb)) failure <- built$error else new <- built$fb
    }
    checks <- fb_check_consistency(new)
    # a refused removal is reported once, not again through its cells
    if (.meta_has_cells(fb) && length(diff_pheno$removed))
      checks <- checks[!startsWith(checks$message, "Cells of files"), ]
    if (!is.null(failure)) {
      checks <- rbind(
        checks[checks$section != "transformation", ],
        .meta_issues("error", "transformation", paste0(
          "The transformations cannot be built: ", failure)))
    }
    issues <- rbind(issues, checks)
  }
  result(new, issues, diff_pheno, diff_panel)
}
