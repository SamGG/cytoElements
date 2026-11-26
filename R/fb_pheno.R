#' fb_read_pheno
#'
#' Read pheno sheet from the combined meta Excel file and replace in flowBunch.
#'
#' @param fb flowBunch
#' @param file string, path to the combined meta Excel file.
#'
#' @importFrom readxl read_xlsx
#' @importFrom checkmate assertClass assertString assertFileExists testClass
#' @export

fb_read_pheno <- function(
  fb,
  file
) {
  assertClass(fb, "flowBunch")
  if (missing(file))
    file <- fb_file_name(fb, "%s-meta.xlsx")
  assertString(file)
  assertFileExists(file)
  pheno <- readxl::read_xlsx(file, sheet = "pheno")
  if (any(colnames(pheno) == "batch_id"))
    pheno$batch_id <- as.character(pheno$batch_id)
  pheno <- as.data.frame(pheno)
  if ("file_name" %in% colnames(pheno))
    pheno$file_name <- fb_slash(pheno$file_name)
  if (testClass(pheno, "data.frame")) {
    # TODO: check that it is a pheno file
  }
  # TODO: check same number of lines
  # TODO: check lines are matching
  # check sample_id is included in file_name
  # (as plain text: a sample_id may hold characters such as "(", "+" or ".")
  test <- vapply(seq_len(nrow(pheno)), function(i) {
    grepl(pheno$sample_id[i], basename(pheno$file_name[i]), fixed = TRUE)
  }, logical(1))
  if (!all(test)) {
    stop("sample_id is not part of file_name in the meta Excel: ",
         paste(pheno$sample_id[!test], collapse = ", "))
  }
  # skip test comparing in-memory to disk
  if (!is.null(fb@pheno)) {
    # check files are the same
    # test_filepath = c(
    #   setdiff(pheno$file_name, fb@pheno$file_name),
    #   setdiff(fb@pheno$file_name, pheno$file_name))
    test_filename = c(
      setdiff(basename(pheno$file_name), basename(fb@pheno$file_name)),
      setdiff(basename(fb@pheno$file_name), basename(pheno$file_name)))
    if (length(test_filename) > 0) {
      stop("file names of meta Excel do not match the fb object: ",
           paste(test_filename, collapse = ", "))
    }
  }
  # ready
  fb@pheno <- pheno
  fb
}


#' @title fb_write_pheno
#'
#' @description Write pheno slot to the combined meta Excel file on disk.
#'
#' @param fb flowBunch
#' @param mini logical. Currently unused; kept for API compatibility.
#'
#' @importFrom checkmate assertClass assertPathForOutput
#' @export

fb_write_pheno <- function(
  fb,
  mini = FALSE
) {
  assertClass(fb, "flowBunch")
  file <- fb_file_name(fb, "%s-meta.xlsx")
  assertPathForOutput(file, overwrite = TRUE)
  fb_write_meta(fb, file, backup = TRUE)
  invisible(file)
}

#' @title fb_check_pheno
#'
#' @description Carry out sanity checks on the pheno slot.
#'
#' @param fb flowBunch
#'
#' @importFrom checkmate assertClass
#' @export

fb_check_pheno <- function(
    fb
) {
  assertClass(fb, "flowBunch")
  pheno <- fb@pheno

  errors <- list()
  # check required columns
  required_cols <- c("file_name", "sample_id")
  unmatched <- is.na(match(required_cols, colnames(pheno)))
  if (any(unmatched))
    errors <- c(errors, paste0(
      "Pheno must have columns called '",
      paste0(required_cols[unmatched], collapse = "', '"), "'"))
  # TODO: check file_name is a file on disk
  # TODO: check duplicated file_name
  # TODO: check duplicated sample_id
  # done
  errors
}


#' @title fb_assert_pheno
#'
#' @description Carry out sanity checks on the pheno slot and throws errors.
#'
#' @param fb flowBunch
#'
#' @export

fb_assert_pheno <- function(
    fb
) {
  errors <- fb_check_pheno(fb)
  if (length(errors)) {
    stop(errors)
  }
  invisible(fb)
}


#' Transfer a pheno information
#'
#' Columns already present are not transferred as well as columns specified as
#' skipped. The matching column ("by" argument) is matched using pmatch, i.e. a
#' partial match.
#'
#' @param from a pheno data.frame or a flowBunch
#' @param to a pheno data.frame or a flowBunch
#' @param xfer_cols columns to transfer. If not specified, all columns are
#'   transfered except those excluded.
#' @param by name of the column to match sample/row between both pheno
#' @param skip_cols columns that are not transferred
#'
#' @returns an augmented version of the "to" object
#' @export
#'
fb_transfer_pheno <- function(
    from,
    to,
    xfer_cols,
    by = "sample_id",
    skip_cols = c("TOT", "PAR", "DATE", "BTIM", "ETIM", "short_file_name")
) {
  # Init
  from_pheno <- if (inherits(from, "flowBunch")) from@pheno else from
  to_pheno <- if (inherits(to, "flowBunch")) to@pheno else to
  # Check
  stopifnot(
    inherits(from_pheno, "data.frame"), inherits(to_pheno, "data.frame"),
    by %in% colnames(from_pheno), by %in% colnames(to_pheno))
  # Matching
  matched <- pmatch(from_pheno[ , by], to_pheno[ , by], duplicates.ok = TRUE)
  stopifnot(duplicated_matching = all(duplicated(matched) == FALSE))
  matched <- order(matched)
  # Columns to transfer
  if (missing(xfer_cols)) xfer_cols <- colnames(from_pheno)
  xfer_cols <- setdiff(xfer_cols, skip_cols)
  xfer_cols <- setdiff(xfer_cols, colnames(to_pheno))
  # Transfer
  res_pheno <- cbind(to_pheno, from_pheno[matched, xfer_cols])
  if (inherits(to, "flowBunch")) {
    to@pheno <- res_pheno
  } else {
    to <- res_pheno
  }
  return( to )
}


#' @title fb_update_pheno_dates
#'
#' @description Standardise the acquisition date and time of the pheno slot
#'   of a flowBunch, or of a data.frame. Two columns are added (or
#'   overwritten):
#'   * `acq_date`: `Date`;
#'   * `acq_datetime`: character, ISO 8601 `"YYYY-MM-DDTHH:MM"`, local
#'     acquisition time (no timezone conversion).
#'
#' @details Dates are parsed once with [to_date()] and then combined with
#'   times by [to_iso_datetime()], so a date problem produces a single
#'   warning or error. FCS keywords are handled with the defaults: `$DATE`
#'   is `dd-mmm-yyyy` (English month abbreviation) and `$BTIM` is
#'   `hh:mm:ss[.cc]`. For instruments writing numeric dates, set `order`
#'   when the convention is known (e.g. `"dmy"` for a French instrument);
#'   with `"auto"`, an ambiguous column stops with an error.
#'
#' @param obj A flowBunch object or a data.frame.
#' @param date_col Name of the date column. Default `"DATE"`.
#' @param time_col Name of the time column, or `NULL` if there is none (then
#'   `acq_datetime` follows `missing_time`). Default `"BTIM"`.
#' @param order,lang,ambiguous,year2_pivot Passed to [to_date()].
#' @param missing_time,seconds Passed to [to_iso_datetime()].
#' @param strict If `TRUE`, unparseable dates or times raise an error.
#' @param date_out,datetime_out Names of the output columns.
#'
#' @return The input object with an updated pheno slot (flowBunch) or the
#'   modified data.frame.
#'
#' @family date functions
#' @examples
#' df <- data.frame(
#'   DATE = c("25-Aug-2025", "15-Feb-2025", NA),
#'   BTIM = c("11:53:20.33", NA, "09:00"),
#'   sample_id = c("S1", "S2", "S3")
#' )
#' fb_update_pheno_dates(df)
#' fb_update_pheno_dates(df, missing_time = "midnight", seconds = TRUE)
#'
#' # Numeric dates from an instrument with a known day-first convention
#' df2 <- data.frame(acq = c("03/02/2025", "04/05/2025"), tm = c("10:00", "11h30"))
#' fb_update_pheno_dates(df2, date_col = "acq", time_col = "tm", order = "dmy")
#'
#' \dontrun{
#' my_fb <- fb_update_pheno_dates(my_fb)
#' }
#' @export
fb_update_pheno_dates <- function(
    obj,
    date_col = "DATE",
    time_col = "BTIM",
    order = c("auto", "dmy", "mdy", "ymd"),
    lang = "en",
    ambiguous = c("error", "na"),
    year2_pivot = NULL,
    missing_time = c("truncate", "midnight", "na"),
    seconds = FALSE,
    strict = FALSE,
    date_out = "acq_date",
    datetime_out = "acq_datetime"
) {
  obj_is_fb <- inherits(obj, "flowBunch")
  if (obj_is_fb) {
    pheno <- obj@pheno
  } else {
    checkmate::assertDataFrame(obj)
    pheno <- obj
  }

  checkmate::assertString(date_col)
  checkmate::assertString(time_col, null.ok = TRUE)
  checkmate::assertString(date_out)
  checkmate::assertString(datetime_out)
  order <- match.arg(order)
  ambiguous <- match.arg(ambiguous)
  missing_time <- match.arg(missing_time)

  absent <- setdiff(c(date_col, time_col), colnames(pheno))
  if (length(absent) > 0L) {
    stop("Column(s) not found in pheno: ", paste(absent, collapse = ", "),
         call. = FALSE)
  }

  acq_date <- to_date(
    pheno[[date_col]], order = order, lang = lang,
    ambiguous = ambiguous, year2_pivot = year2_pivot,
    strict = strict)
  times <- if (is.null(time_col)) {
    rep(NA_character_, nrow(pheno))
  } else {
    pheno[[time_col]]
  }

  pheno[[datetime_out]] <- to_iso_datetime(
    acq_date, times,
    missing_time = missing_time,
    seconds = seconds,
    strict = strict)
  pheno[[date_out]] <- acq_date

  if (obj_is_fb) {
    obj@pheno <- pheno
  } else {
    obj <- pheno
  }
  obj
}

#' @title fb_add_pheno_col
#'
#' @description Add a new column to the pheno slot of a flowBunch or directly
#'   to a data.frame.
#'
#' @param obj A flowBunch object or a data.frame.
#' @param name Character. Name of the column to add.
#' @param values Optional character vector of values to populate the column. If
#'   not provided, the column is filled with `NA`. Must be of length 1 (recycled
#'   to all rows) or equal to the number of rows in the pheno data.
#'
#' @return The input object with the new column added to the pheno slot (if a
#'   flowBunch) or the modified data.frame.
#'
#' @export
fb_add_pheno_col <- function(
    obj,
    name,
    values = NA
) {
  if (inherits(obj, "flowBunch")) {
    pheno <- obj@pheno
    obj_is_fb <- TRUE
  } else {
    stopifnot(is.data.frame(obj))
    pheno <- obj
    obj_is_fb <- FALSE
  }

  stopifnot(is.character(name) && length(name) == 1)
  stopifnot(name %in% colnames(pheno) == FALSE)

  n <- nrow(pheno)
  if (length(values) == 1) {
    values <- rep(values, n)
  } else {
    stopifnot(length(values) == n)
  }

  pheno[[name]] <- values

  if (obj_is_fb) {
    obj@pheno <- pheno
  }
  return(obj)
}


#' @title fb_replace_pheno_col
#'
#' @description Search for a pattern in a given column and replace the
#'   corresponding row in another column. If the pattern is not found, the
#'   target row is left unchanged. If the pattern is an empty string, all rows
#'   are replaced unconditionally.
#'
#' @param obj A flowBunch object or a data.frame.
#' @param search_col Character. Name of the column to search for the pattern.
#' @param pattern Character. Regex pattern to search for in `search_col`.
#' @param target_col Character. Name of the column whose values are replaced
#'   when the pattern is found.
#' @param replacement Character. Value to replace the target column with when
#'   the pattern is found.
#'
#' @return The input object with the target column updated where the pattern
#'   matched.
#'
#' @export
fb_replace_pheno_col <- function(
    obj,
    search_col,
    pattern,
    target_col,
    replacement
) {
  if (inherits(obj, "flowBunch")) {
    pheno <- obj@pheno
    obj_is_fb <- TRUE
  } else {
    stopifnot(is.data.frame(obj))
    pheno <- obj
    obj_is_fb <- FALSE
  }

  stopifnot(
    is.character(search_col) && length(search_col) == 1,
    is.character(pattern) && length(pattern) == 1,
    is.character(target_col) && length(target_col) == 1,
    is.character(replacement) && length(replacement) == 1,
    search_col %in% colnames(pheno),
    target_col %in% colnames(pheno)
  )

  search_vec <- pheno[[search_col]]
  n <- length(search_vec)

  if (pattern == "") {
    # Empty pattern: replace all rows unconditionally
    pheno[[target_col]] <- rep(replacement, n)
  } else {
    # Find rows matching the pattern
    if (grepl("\\(", pattern)) {
      regex <- paste0("^.*?", pattern, ".*")
    } else {
      regex <- paste0("^.*?(", pattern, ").*")
    }
    matched <- which(grepl(regex, search_vec, perl = TRUE))
    if (length(matched) > 0) {
      if (replacement == "") {
        # Empty replacement: extract the matched pattern from the source column
        pheno[[target_col]][matched] <- sub(
          regex, "\\1", search_vec[matched], perl = TRUE
        )
      } else {
        pheno[[target_col]][matched] <- replacement
      }
    }
  }

  if (obj_is_fb) {
    obj@pheno <- pheno
  }
  return(obj)
}


#' @title fb_remove_pheno_col
#'
#' @description Remove a column from the pheno slot of a flowBunch or directly
#'   from a data.frame.
#'
#' @param obj A flowBunch object or a data.frame.
#' @param name Character. Name of the column to remove.
#'
#' @return The input object with the specified column removed from the pheno
#'   slot (if a flowBunch) or the modified data.frame.
#'
#' @export
fb_remove_pheno_col <- function(
    obj,
    name
) {
  if (inherits(obj, "flowBunch")) {
    pheno <- obj@pheno
    obj_is_fb <- TRUE
  } else {
    stopifnot(is.data.frame(obj))
    pheno <- obj
    obj_is_fb <- FALSE
  }

  stopifnot(is.character(name) && length(name) == 1)
  stopifnot(name %in% colnames(pheno))

  pheno <- pheno[, setdiff(colnames(pheno), name), drop = FALSE]

  if (obj_is_fb) {
    obj@pheno <- pheno
  }
  return(obj)
}


#' @title fb_sort_pheno
#'
#' @description Sort the pheno slot of a flowBunch or data.frame by one or more
#'   columns in ascending order. Factors and characters are sorted using
#'   standard lexicographic order; dates and numerics are sorted by their
#'   underlying values.
#'
#' @param obj A flowBunch object or a data.frame.
#' @param by Character vector of column names to sort by, in priority order.
#'
#' @return The input object with rows reordered according to the sort order of
#'   the specified columns.
#'
#' @export
fb_sort_pheno <- function(
    obj,
    by
) {
  if (inherits(obj, "flowBunch")) {
    pheno <- obj@pheno
    obj_is_fb <- TRUE
  } else {
    stopifnot(is.data.frame(obj))
    pheno <- obj
    obj_is_fb <- FALSE
  }

  stopifnot(is.character(by) && length(by) >= 1)
  stopifnot(all(by %in% colnames(pheno)))

  ord <- do.call(order, lapply(pheno[ , by, drop = FALSE], function(x) {
    # Sort numerically if the column is numeric or Date; otherwise lexicographically
    if (is.numeric(x)) return(x)
    if (inherits(x, "Date")) return(as.numeric(x))
    if (is.factor(x)) return(as.integer(x))
    return(as.character(x))
  }))

  pheno <- pheno[ord, , drop = FALSE]

  if (obj_is_fb) {
    obj@pheno <- pheno
  }
  return(obj)
}

