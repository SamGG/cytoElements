# Date and datetime standardisation
#
# Exported:
#   to_date()          text -> Date
#   to_iso_datetime()  date + time -> "YYYY-MM-DDTHH:MM" (character)
#   diagnose_dates()   column report before conversion
#
# Dependencies: base R + checkmate (no lubridate, no OS locales).
# Non-ASCII characters are written as \u escapes for R CMD check.


# ---- Internal: month names ------------------------------------------------

# Keys are lowercase and accent-free: input is folded the same way before
# lookup (see .fold()), so "Août", "AOUT" and "aou." all match "aout"/"aou".
.month_dict <- list(
  en = list(c("january", "jan"), c("february", "feb"), c("march", "mar"),
            c("april", "apr"), "may", c("june", "jun"), c("july", "jul"),
            c("august", "aug"), c("september", "sept", "sep"),
            c("october", "oct"), c("november", "nov"), c("december", "dec")),
  fr = list(c("janvier", "janv", "jan"), c("fevrier", "fevr", "fev"),
            c("mars", "mar"), c("avril", "avr"), "mai", "juin",
            c("juillet", "juil"), c("aout", "aou"),
            c("septembre", "sept", "sep"), c("octobre", "oct"),
            c("novembre", "nov"), c("decembre", "dec")),
  de = list(c("januar", "janner", "jan"), c("februar", "feb"),
            c("marz", "maerz", "mrz", "mar"), c("april", "apr"), "mai",
            c("juni", "jun"), c("juli", "jul"), c("august", "aug"),
            c("september", "sept", "sep"), c("oktober", "okt"),
            c("november", "nov"), c("dezember", "dez")),
  es = list(c("enero", "ene"), c("febrero", "feb"), c("marzo", "mar"),
            c("abril", "abr"), c("mayo", "may"), c("junio", "jun"),
            c("julio", "jul"), c("agosto", "ago"),
            c("septiembre", "setiembre", "sept", "sep", "set"),
            c("octubre", "oct"), c("noviembre", "nov"),
            c("diciembre", "dic")),
  it = list(c("gennaio", "gen"), c("febbraio", "feb"), c("marzo", "mar"),
            c("aprile", "apr"), c("maggio", "mag"), c("giugno", "giu"),
            c("luglio", "lug"), c("agosto", "ago"), c("settembre", "set"),
            c("ottobre", "ott"), c("novembre", "nov"), c("dicembre", "dic")),
  pt = list(c("janeiro", "jan"), c("fevereiro", "fev"), c("marco", "mar"),
            c("abril", "abr"), c("maio", "mai"), c("junho", "jun"),
            c("julho", "jul"), c("agosto", "ago"), c("setembro", "set"),
            c("outubro", "out"), c("novembro", "nov"), c("dezembro", "dez")),
  nl = list(c("januari", "jan"), c("februari", "feb"),
            c("maart", "mrt", "mar"), c("april", "apr"), "mei",
            c("juni", "jun"), c("juli", "jul"), c("augustus", "aug"),
            c("september", "sept", "sep"), c("oktober", "okt"),
            c("november", "nov"), c("december", "dec"))
)

# Words ignored between date parts: ordinals ("25th", "1er") and
# connectors ("25 de agosto de 2025", "25th of August").
.filler_tokens <- c("st", "nd", "rd", "th", "er", "de", "del", "of")

# Named integer vector: folded month name -> month number (1-12).
# English is always included. Stops if two languages disagree on a key.
.month_lookup <- function(lang) {
  langs <- unique(c("en", lang))
  keys <- unlist(lapply(langs, function(l) unlist(.month_dict[[l]])))
  vals <- unlist(lapply(langs, function(l) {
    rep(1:12, lengths(.month_dict[[l]]))
  }))
  clash <- tapply(vals, keys, function(v) length(unique(v)) > 1)
  if (any(clash)) {
    stop("Month name(s) with conflicting meanings across languages: ",
         paste(names(clash)[clash], collapse = ", "), call. = FALSE)
  }
  keep <- !duplicated(keys)
  stats::setNames(vals[keep], keys[keep])
}


# ---- Internal: string helpers ---------------------------------------------

# Lowercase and remove accents, independently of the OS locale
# (works the same in a C, latin1 or UTF-8 session).
.accent_map <- c(
  a = "[\u00e0-\u00e5\u00c0-\u00c5]", c = "[\u00e7\u00c7]",
  e = "[\u00e8-\u00eb\u00c8-\u00cb]", i = "[\u00ec-\u00ef\u00cc-\u00cf]",
  n = "[\u00f1\u00d1]",                 o = "[\u00f2-\u00f6\u00d2-\u00d6]",
  u = "[\u00f9-\u00fc\u00d9-\u00dc]", y = "[\u00fd\u00ff\u00dd]"
)

.fold <- function(x) {
  x <- enc2utf8(x)
  x <- gsub("\\p{Mn}", "", x, perl = TRUE)  # decomposed (NFD) accents
  for (k in names(.accent_map)) x <- gsub(.accent_map[[k]], k, x, perl = TRUE)
  tolower(x)
}

# Trailing time part in a date column: "25/08/2025 11:53",
# "2025-08-25T11:53:20.5+01:00", "08/25/2025 11:53 pm".
.time_suffix_re <- paste0("(t|\\s+)\\d{1,2}:\\d{2}(:\\d{2}([.,:]\\d+)?)?",
                          "\\s*(am|pm)?\\s*(z|[+-]\\d{2}:?\\d{2})?\\s*$")

# Build a Date from integer parts; NA if the date does not exist
# (e.g. 30 February). Never wraps around to the next month.
.make_date <- function(y, m, d) {
  out <- rep(as.Date(NA), length(y))
  ok <- !is.na(y) & !is.na(m) & !is.na(d) &
    y >= 1 & y <= 9999 & m >= 1 & m <= 12 & d >= 1 & d <= 31
  if (any(ok)) {
    iso <- sprintf("%04d-%02d-%02d", as.integer(y[ok]), as.integer(m[ok]),
                   as.integer(d[ok]))
    parsed <- as.Date(iso, format = "%Y-%m-%d")
    parsed[!is.na(parsed) & format(parsed, "%Y-%m-%d") != iso] <- NA
    out[ok] <- parsed
  }
  out
}

# 4-digit years as is; 2-digit years only with a pivot; anything else NA.
.resolve_year <- function(raw, ylen, pivot) {
  y <- rep(NA_integer_, length(raw))
  four <- !is.na(ylen) & ylen == 4
  y[four] <- raw[four]
  if (!is.null(pivot)) {
    two <- !is.na(ylen) & ylen == 2
    y[two] <- ifelse(raw[two] <= pivot, 2000L, 1900L) + raw[two]
  }
  y
}

# Classify one tokenised string.
# Returns c(kind, a, b, c, ylen):
#   kind 1 named month   : a = day, b = month, c = year, ylen
#   kind 2 year first    : a = year, b = month, c = day (4-digit year)
#   kind 3 year last     : a, b = first two numbers, c = year (4 digits)
#   kind 4 all short     : a, b, c = three numbers of <= 2 digits
#   kind 9 invalid
.classify_tokens <- function(tok, lookup) {
  bad <- c(9L, NA, NA, NA, NA)
  tok <- tok[!tok %in% .filler_tokens]
  is_num <- grepl("^[0-9]+$", tok)
  nc <- nchar(tok)

  if (length(tok) == 1L && is_num && nc == 8L) {
    return(c(2L, as.integer(substr(tok, 1, 4)), as.integer(substr(tok, 5, 6)),
             as.integer(substr(tok, 7, 8)), 4L))
  }
  if (length(tok) != 3L) return(bad)

  n_alpha <- sum(!is_num)
  if (n_alpha == 1L) {
    pos <- which(!is_num)
    month <- unname(lookup[tok[pos]])
    if (is.na(month)) return(bad)
    nums <- tok[is_num]
    nn <- nchar(nums)
    if (any(nn > 4L) || all(nn >= 3L)) return(bad)
    if (any(nn >= 3L)) {
      yi <- which(nn >= 3L)
      di <- 3L - yi
    } else if (pos == 3L) {
      yi <- 1L; di <- 2L          # "25 25 aug" style: year first
    } else {
      yi <- 2L; di <- 1L          # "25 aug 25", "aug 25 25": year last
    }
    if (nn[di] > 2L) return(bad)
    return(c(1L, as.integer(nums[di]), month, as.integer(nums[yi]), nn[yi]))
  }
  if (n_alpha > 0L) return(bad)

  v <- as.integer(tok)
  if (nc[1] == 4L && all(nc[2:3] <= 2L)) return(c(2L, v, 4L))
  if (nc[3] == 4L && all(nc[1:2] <= 2L)) return(c(3L, v, 4L))
  if (all(nc <= 2L)) return(c(4L, v, 2L))
  bad
}

# Core parser shared by to_date() and diagnose_dates(). Emits no warning;
# returns the dates, a status per element and column-level information.
.parse_dates <- function(x, order, lang, ambiguous, year2_pivot) {
  n <- length(x)
  lookup <- .month_lookup(lang)

  folded <- trimws(.fold(x))
  missing <- is.na(folded) | folded == "" | folded == "na"

  # Classify unique values only (date columns are highly repetitive).
  ux <- unique(folded[!missing])
  ux_clean <- sub(.time_suffix_re, "", ux, perl = TRUE)
  toks <- regmatches(ux_clean, gregexpr("[0-9]+|[a-z]+", ux_clean))
  cls <- vapply(toks, .classify_tokens, integer(5), lookup = lookup)
  cls <- matrix(cls, nrow = 5L)

  idx <- match(folded, ux)
  kind <- ifelse(missing, 0L, cls[1, idx])
  a <- cls[2, idx]; b <- cls[3, idx]; cc <- cls[4, idx]; ylen <- cls[5, idx]

  date <- rep(as.Date(NA), n)
  status <- ifelse(missing, "missing", "invalid")

  # Month written in letters: position of the month is known.
  k1 <- which(kind == 1L)
  date[k1] <- .make_date(.resolve_year(cc[k1], ylen[k1], year2_pivot),
                         b[k1], a[k1])

  # Year first with 4 digits (ISO, CJK, compact 20250825).
  k2 <- which(kind == 2L)
  date[k2] <- .make_date(a[k2], b[k2], cc[k2])

  # All-short numbers: yy-mm-dd only when declared.
  if (order == "ymd") {
    k4 <- which(kind == 4L)
    date[k4] <- .make_date(.resolve_year(a[k4], ylen[k4], year2_pivot),
                           b[k4], cc[k4])
    year_last <- integer(0)
    status[kind == 3L] <- "mismatch"
  } else {
    year_last <- which(kind %in% c(3L, 4L))
  }

  # Year last: day-first or month-first?
  y <- .resolve_year(cc[year_last], ylen[year_last], year2_pivot)
  d_dmy <- .make_date(y, b[year_last], a[year_last])
  d_mdy <- .make_date(y, a[year_last], b[year_last])
  dmy_only <- !is.na(d_dmy) & is.na(d_mdy)
  mdy_only <- is.na(d_dmy) & !is.na(d_mdy)
  both <- !is.na(d_dmy) & !is.na(d_mdy)
  same <- both & a[year_last] == b[year_last]
  amb <- both & !same

  n_dmy <- sum(dmy_only); n_mdy <- sum(mdy_only); n_amb <- sum(amb)

  if (order %in% c("dmy", "mdy")) {
    decision <- order
  } else if (length(year_last) == 0L) {
    decision <- "not needed"
  } else if (n_dmy > 0L && n_mdy == 0L) {
    decision <- "dmy"
  } else if (n_mdy > 0L && n_dmy == 0L) {
    decision <- "mdy"
  } else if (n_dmy > 0L && n_mdy > 0L) {
    decision <- "conflict"
  } else {
    decision <- "undetermined"
  }
  if (order == "ymd") decision <- "ymd"

  if (decision == "dmy") {
    date[year_last] <- d_dmy
  } else if (decision == "mdy") {
    date[year_last] <- d_mdy
  } else if (length(year_last) > 0L) {
    # Order unknown: values with a single possible reading are certain;
    # ambiguous ones (e.g. 03/02/2025) are left NA or stop.
    single <- dmy_only | same
    date[year_last[single]] <- d_dmy[single]
    date[year_last[mdy_only]] <- d_mdy[mdy_only]
    status[year_last[amb]] <- "ambiguous"
    if (n_amb > 0L && ambiguous == "error") {
      ex <- unique(x[year_last[amb]])
      stop(
        "Cannot tell whether dates are day-first or month-first",
        if (decision == "conflict") {
          sprintf(" (the column mixes %d day-first and %d month-first values)",
                  n_dmy, n_mdy)
        },
        ".\n", n_amb, " ambiguous value(s), e.g. ",
        paste0('"', utils::head(ex, 5), '"', collapse = ", "),
        ".\nSet `order = \"dmy\"` or `order = \"mdy\"` if you know the ",
        "source convention, or `ambiguous = \"na\"`.",
        call. = FALSE
      )
    }
  }

  status[!is.na(date)] <- "ok"

  list(
    date = date,
    status = status,
    decision = decision,
    two_digit_year = !is.na(ylen) & ylen == 2L & is.null(year2_pivot),
    counts = c(
      n           = n,
      n_missing   = sum(kind == 0L),
      n_named     = length(k1),
      n_ymd       = length(k2),
      n_day_first = n_dmy,
      n_month_first = n_mdy,
      n_same      = sum(same),
      n_ambiguous = n_amb
    ),
    n_conflict = c(n_dmy, n_mdy)
  )
}

# Format up to 5 examples for messages.
.examples <- function(x) {
  ex <- utils::head(unique(x), 5)
  paste0('"', ex, '"', collapse = ", ")
}

# Turn the core result into warnings / errors for the user.
.report_dates <- function(p, x, strict, what = "date") {
  if (p$decision == "conflict") {
    warning(sprintf(paste0(
      "The %s column mixes day-first (%d) and month-first (%d) values; ",
      "each was parsed with its only possible reading. Check the source."),
      what, p$n_conflict[1], p$n_conflict[2]), call. = FALSE)
  }
  amb <- p$status == "ambiguous"
  if (any(amb)) {
    warning(sprintf("%d ambiguous %s value(s) set to NA, e.g. %s.",
                    sum(amb), what, .examples(x[amb])), call. = FALSE)
  }
  bad <- p$status %in% c("invalid", "mismatch")
  if (any(bad)) {
    msg <- sprintf("%d %s value(s) could not be parsed, e.g. %s.",
                   sum(bad), what, .examples(x[bad]))
    if (any(bad & p$two_digit_year)) {
      msg <- paste(msg, "Two-digit years need `year2_pivot`.")
    }
    if (any(p$status == "mismatch")) {
      msg <- paste(msg, "Some values do not match `order = \"ymd\"`.")
    }
    if (strict) stop(msg, call. = FALSE)
    warning(paste(msg, "They were set to NA."), call. = FALSE)
  }
  invisible(NULL)
}

# Coerce the date input accepted by to_date() to character, or return a Date.
.as_date_input <- function(x) {
  if (inherits(x, "Date")) return(x)
  if (inherits(x, "POSIXt")) {
    # Keep the wall-clock date as stored (readxl returns UTC POSIXct).
    return(as.Date(format(x, "%Y-%m-%d")))
  }
  if (is.factor(x)) x <- as.character(x)
  if (is.logical(x) && all(is.na(x))) x <- as.character(x)
  checkmate::assertCharacter(x, .var.name = "x")
  x
}


# ---- Internal: time helper ------------------------------------------------

# Normalise time strings to "HH:MM" (or "HH:MM:SS").
# Returns list(value, status) with status "missing", "ok" or "invalid".
.normalize_time <- function(x, seconds = FALSE) {
  if (inherits(x, "difftime")) {          # hms from readr, difftime
    s <- as.numeric(x, units = "secs")
    x <- ifelse(is.na(s), NA_character_,
                sprintf("%02d:%02d:%02d", as.integer(s %/% 3600),
                        as.integer(s %% 3600 %/% 60), as.integer(s %% 60)))
  } else if (inherits(x, "POSIXt")) {     # readxl time cells
    x <- format(x, "%H:%M:%S")
  } else if (is.factor(x)) {
    x <- as.character(x)
  } else if (is.logical(x) && all(is.na(x))) {
    x <- as.character(x)
  }
  checkmate::assertCharacter(x, .var.name = "time")

  s <- gsub("\\s+", " ", trimws(tolower(x)))
  s <- gsub("a\\.m\\.?", "am", s)
  s <- gsub("p\\.m\\.?", "pm", s)
  missing <- is.na(s) | s == "" | s == "na"
  s[missing] <- ""

  re <- paste0("^(\\d{1,2})(?:([:h.])(\\d{2})?",
               "(?:[:.](\\d{2})(?:[.,:]\\d+)?)?)?\\s*(am|pm)?$")
  m <- regmatches(s, regexec(re, s, perl = TRUE))
  parts <- t(vapply(m, function(z) if (length(z) == 6L) z else rep(NA_character_, 6L),
                    character(6)))

  h <- suppressWarnings(as.integer(parts[, 2]))
  sep <- parts[, 3]; mi <- parts[, 4]; se <- parts[, 5]; ap <- parts[, 6]
  ok <- !missing & !is.na(h)
  # Minutes may be omitted only in "11h" or "11 pm".
  ok <- ok & (mi != "" | (sep == "h") | (sep == "" & ap != ""))
  ok <- ok & !(se != "" & mi == "")
  mi_i <- ifelse(mi == "", 0L, suppressWarnings(as.integer(mi)))
  se_i <- ifelse(is.na(se) | se == "", 0L, suppressWarnings(as.integer(se)))

  has_ap <- ok & ap != ""
  ok <- ok & ifelse(has_ap, h >= 1L & h <= 12L, h >= 0L & h <= 23L)
  h <- ifelse(has_ap & ap == "am" & h == 12L, 0L, h)
  h <- ifelse(has_ap & ap == "pm" & h != 12L, h + 12L, h)
  ok <- ok & mi_i >= 0L & mi_i <= 59L & se_i >= 0L & se_i <= 59L
  ok[is.na(ok)] <- FALSE

  value <- rep(NA_character_, length(s))
  value[ok] <- if (seconds) {
    sprintf("%02d:%02d:%02d", h[ok], mi_i[ok], se_i[ok])
  } else {
    sprintf("%02d:%02d", h[ok], mi_i[ok])
  }
  status <- ifelse(missing, "missing", ifelse(ok, "ok", "invalid"))
  list(value = value, status = status)
}


# ---- Exported -------------------------------------------------------------

#' Convert date strings to `Date`
#'
#' @description Parse a column of dates written in any common national
#'   convention and return a `Date` vector. The day/month order is either
#'   declared with `order` or detected from the column as a whole, never
#'   guessed value by value: an ambiguous column stops with an error by
#'   default instead of producing silently wrong dates.
#'
#' @details
#' **Recognised forms** (separators `/`, `-`, `.`, space, or none):
#' * year first: `2025-08-25`, `2025/08/25`, `2025.08.25`, `20250825`,
#'   and East Asian forms such as `2025年8月25日`. Always read as
#'   year-month-day, whatever `order` is.
#' * year last: `25/08/2025`, `25.08.2025`, `08/25/2025`. The order is
#'   given by `order`, or detected (see below).
#' * month in letters, in any position: `25-Aug-2025`, `Aug 25, 2025`,
#'   `25 août 2025`, `25th of August 2025`, `25 de agosto de 2025`.
#' * a trailing time is ignored: `25/08/2025 11:53`, `2025-08-25T11:53:00Z`.
#'
#' **Detection** (`order = "auto"`): each year-last value is checked
#' against both readings. A value that is only valid day-first
#' (`25/08/2025`) or only month-first (`08/25/2025`) is a vote. If all votes
#' agree, that order is applied to the whole column, including ambiguous
#' values such as `03/02/2025`. Values whose day and month are equal
#' (`05/05/2025`) are never ambiguous. Unparseable values do not take
#' part, so a single typo cannot cancel the column. If no vote exists, or
#' the votes conflict, ambiguous values cause an error (or `NA` with
#' `ambiguous = "na"`), while values with only one possible reading are
#' still converted.
#'
#' **Month names** are matched after lowercasing and removing accents, from
#' a built-in dictionary: no OS locale is used, so results are the same on
#' Windows, macOS and Linux. English is always accepted.
#'
#' **Two-digit years** are rejected unless `year2_pivot` is set: years
#' `00` to `year2_pivot` become 20xx, the others 19xx. With all-numeric
#' two-digit values (`25/08/25`), the year is assumed last unless
#' `order = "ymd"`.
#'
#' Empty strings and `"NA"` are treated as missing. Values that cannot be
#' parsed become `NA` with one warning listing examples (an error if
#' `strict = TRUE`).
#'
#' @param x Character vector of dates. Factors, all-`NA` logical vectors,
#'   `Date` (returned unchanged) and `POSIXct` (wall-clock date kept) are
#'   also accepted.
#' @param order Day/month order of year-last numeric dates: `"auto"`
#'   (detect from the column), `"dmy"`, `"mdy"`, or `"ymd"` (for two-digit
#'   `yy-mm-dd` data). Year-first dates with a 4-digit year are always
#'   accepted.
#' @param lang Language(s) of month names in addition to English, among
#'   `"en"`, `"fr"`, `"de"`, `"es"`, `"it"`, `"pt"`, `"nl"`. Several can be
#'   given, e.g. `c("fr", "de")`.
#' @param ambiguous What to do when the order cannot be determined and
#'   ambiguous values exist: `"error"` (default) or `"na"`.
#' @param year2_pivot `NULL` (default, two-digit years rejected) or an
#'   integer 0-99.
#' @param strict If `TRUE`, unparseable values raise an error instead of a
#'   warning.
#'
#' @return A `Date` vector of the same length as `x`.
#'
#' @family date functions
#' @examples
#' # Day-first detected from "15/02/2025"
#' to_date(c("03/02/2025", "15/02/2025", NA))
#'
#' # Month-first detected from "02/15/2025"
#' to_date(c("03/02/2025", "02/15/2025"))
#'
#' # Ambiguous column: declare the source convention
#' try(to_date(c("03/02/2025", "04/05/2025")))
#' to_date(c("03/02/2025", "04/05/2025"), order = "dmy")
#'
#' # ISO, dots, month names in any position
#' to_date(c("2025-08-25", "25.08.2025", "25-Aug-2025", "Aug 25, 2025"))
#'
#' # Month names in French and German
#' # (\u escapes keep the examples runnable in any locale;
#' # in your scripts simply write "25 août 2025")
#' to_date(c("25 ao\u00fbt 2025", "1er f\u00e9vr. 2024"), lang = "fr")
#' to_date("25-M\u00e4r-2025", lang = "de")
#'
#' # Two-digit years
#' to_date(c("25/08/45", "25/08/25"), order = "dmy", year2_pivot = 30)
#' @export
to_date <- function(
    x,
    order = c("auto", "dmy", "mdy", "ymd"),
    lang = "en",
    ambiguous = c("error", "na"),
    year2_pivot = NULL,
    strict = FALSE
) {
  order <- match.arg(order)
  ambiguous <- match.arg(ambiguous)
  checkmate::assertCharacter(lang, min.len = 1L, any.missing = FALSE)
  checkmate::assertSubset(lang, names(.month_dict))
  checkmate::assertInt(year2_pivot, lower = 0, upper = 99, null.ok = TRUE)
  checkmate::assertFlag(strict)

  x <- .as_date_input(x)
  if (inherits(x, "Date")) return(x)

  p <- .parse_dates(x, order, lang, ambiguous, year2_pivot)
  .report_dates(p, x, strict)
  p$date
}


#' Combine dates and times into ISO 8601 strings
#'
#' @description Build local datetimes as `"YYYY-MM-DDTHH:MM"` strings. No
#'   timezone is involved: times are kept as wall-clock times of the
#'   acquisition. Dates are parsed with [to_date()]; times are normalised
#'   from common notations.
#'
#' @details
#' **Accepted times**: `9:05`, `09:05`, `11:53:20`, `11:53:20.33`
#' (fraction truncated), `11h53`, `11h`, `11.53`, `11:53 PM`, `11 pm`,
#' `11:53 a.m.`, `11:53:20:30` (FCS 3.0, ticks dropped), plus `hms`/`difftime`
#' (readr) and `POSIXct` (readxl) objects. Hours must be 0-23 (1-12 with AM/PM).
#'
#' **Missing or unparseable time** (the latter with a warning):
#' * `"truncate"` (default): date only, `"2025-08-25"`. ISO 8601 allows
#'   this, and it keeps "time unknown" distinct from a real midnight.
#' * `"midnight"`: `"2025-08-25T00:00"`.
#' * `"na"`: `NA`.
#'
#' A missing date always gives `NA`.
#'
#' **Reading back**: `as.Date()` reads the date part of every value. For
#' datetimes, read with `tz = "UTC"` as a neutral label (no conversion is
#' made, and UTC has no daylight-saving gaps), e.g.
#' `as.POSIXct(x, format = "%Y-%m-%dT%H:%M", tz = "UTC")` or
#' `lubridate::ymd_hm(x, tz = "UTC", truncated = 2)`.
#'
#' @param date Dates: anything accepted by [to_date()], including `Date`.
#' @param time Times: character, factor, `hms`/`difftime` or `POSIXct`, same
#'   length as `date`.
#' @inheritParams to_date
#' @param missing_time `"truncate"`, `"midnight"` or `"na"`; see Details.
#' @param seconds If `TRUE`, output `"YYYY-MM-DDTHH:MM:SS"`.
#'
#' @return A character vector of the same length as `date`.
#'
#' @family date functions
#' @examples
#' to_iso_datetime(c("25/08/2025", "15/02/2025"), c("11:53", "9:05"))
#'
#' # Missing time: truncated by default, or midnight
#' to_iso_datetime(c("2025-08-25", "2025-08-26", NA),
#'                 c("11:53", NA, "10:00"))
#' to_iso_datetime("2025-08-26", NA, missing_time = "midnight")
#'
#' # Mixed time notations
#' to_iso_datetime(rep("2025-08-25", 4),
#'                 c("11h53", "11:53 PM", "12:05 am", "11:53:20.33"))
#' to_iso_datetime("2025-08-25", "11:53:20", seconds = TRUE)
#' @export
to_iso_datetime <- function(
    date, time,
    order = c("auto", "dmy", "mdy", "ymd"),
    lang = "en",
    ambiguous = c("error", "na"),
    missing_time = c("truncate", "midnight", "na"),
    seconds = FALSE,
    year2_pivot = NULL,
    strict = FALSE
) {
  order <- match.arg(order)
  ambiguous <- match.arg(ambiguous)
  missing_time <- match.arg(missing_time)
  checkmate::assertFlag(seconds)
  checkmate::assertFlag(strict)
  if (length(date) != length(time)) {
    stop(sprintf("`date` (%d) and `time` (%d) must have the same length.",
                 length(date), length(time)), call. = FALSE)
  }

  d <- to_date(date, order = order, lang = lang, ambiguous = ambiguous,
               year2_pivot = year2_pivot, strict = strict)
  tm <- .normalize_time(time, seconds = seconds)

  bad <- tm$status == "invalid"
  if (any(bad)) {
    msg <- sprintf("%d time value(s) could not be parsed, e.g. %s.",
                   sum(bad), .examples(as.character(time)[bad]))
    if (strict) stop(msg, call. = FALSE)
    warning(paste0(msg, " Treated as missing time (missing_time = \"",
                   missing_time, "\")."), call. = FALSE)
  }

  out <- format(d, "%Y-%m-%d")
  has_time <- !is.na(tm$value)
  out[has_time] <- paste0(out[has_time], "T", tm$value[has_time])
  no_time <- !has_time
  if (missing_time == "midnight") {
    out[no_time] <- paste0(out[no_time], if (seconds) "T00:00:00" else "T00:00")
  } else if (missing_time == "na") {
    out[no_time] <- NA_character_
  }
  out[is.na(d)] <- NA_character_
  out
}


#' Diagnose a date column before conversion
#'
#' @description Count how the values of a date column can be read and
#'   report the order [to_date()] would choose. Use it to check a source
#'   before conversion, in QC reports, or to build a table of conventions
#'   per data source.
#'
#' @inheritParams to_date
#'
#' @return A one-row `data.frame` with columns:
#' * `n`, `n_missing`;
#' * `n_named` (month in letters), `n_ymd` (year first);
#' * `n_day_first`, `n_month_first`: values readable only one way;
#' * `n_same`: day equals month (`05/05/2025`), unambiguous;
#' * `n_ambiguous`: readable both ways;
#' * `n_invalid`: unparseable with these settings;
#' * `order`: `"dmy"`, `"mdy"`, `"undetermined"`, `"conflict"` or
#'   `"not needed"` (no year-last numeric value);
#' * `invalid_examples`: up to 5 unparseable values.
#'
#' @family date functions
#' @examples
#' diagnose_dates(c("03/02/2025", "15/02/2025", "2025-01-01", "bad", NA))
#' diagnose_dates(c("03/02/2025", "04/05/2025"))
#' @export
diagnose_dates <- function(
    x, lang = "en", year2_pivot = NULL
) {
  checkmate::assertCharacter(lang, min.len = 1L, any.missing = FALSE)
  checkmate::assertSubset(lang, names(.month_dict))
  checkmate::assertInt(year2_pivot, lower = 0, upper = 99, null.ok = TRUE)
  x <- .as_date_input(x)
  if (inherits(x, "Date")) x <- format(x, "%Y-%m-%d")

  p <- .parse_dates(x, "auto", lang, "na", year2_pivot)
  bad <- p$status == "invalid"
  out <- as.data.frame(as.list(p$counts))
  out$n_invalid <- sum(bad)
  out$order <- p$decision
  out$invalid_examples <- if (any(bad)) .examples(x[bad]) else NA_character_
  out
}
