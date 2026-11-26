# Tests for to_date(), to_iso_datetime(), diagnose_dates()
# Non-ASCII inputs are written as \u escapes so the file is portable.

d <- function(...) as.Date(c(...))

# ---- FCS 3.0 time with 1/60 s ticks ---------------------------------------

test_that("FCS 3.0 time with 1/60 s ticks is accepted", {
  expect_equal(to_iso_datetime("2025-08-25", "11:53:20:30"),
               "2025-08-25T11:53")
  expect_equal(to_iso_datetime("2025-08-25", "11:53:20:30", seconds = TRUE),
               "2025-08-25T11:53:20")
  expect_equal(to_date("25-Aug-2025 11:53:20:30"), as.Date("2025-08-25"))
})

# ---- to_date: numeric conventions -----------------------------------------

test_that("ISO and other year-first forms are always accepted", {
  expect_equal(to_date(c("2025-08-25", "2025/08/25", "2025.08.25", "20250825")),
               d(rep("2025-08-25", 4)))
  # even when another order is declared
  expect_equal(to_date("2025-08-25", order = "dmy"), d("2025-08-25"))
  expect_equal(to_date("2025-08-25", order = "mdy"), d("2025-08-25"))
})

test_that("East Asian year-month-day form is accepted", {
  expect_equal(to_date("2025年8月25日"), d("2025-08-25"))
})

test_that("day-first is detected from a value with day > 12", {
  expect_equal(to_date(c("03/02/2025", "15/02/2025")),
               d("2025-02-03", "2025-02-15"))
})

test_that("month-first is detected from a value with second number > 12", {
  expect_equal(to_date(c("03/02/2025", "02/15/2025")),
               d("2025-03-02", "2025-02-15"))
})

test_that("dots, dashes and spaces are accepted as separators", {
  expect_equal(to_date(c("25.08.2025", "25-08-2025", "25 08 2025", "3.2.2025")),
               d("2025-08-25", "2025-08-25", "2025-08-25", "2025-02-03"))
})

test_that("ambiguous column stops by default with a helpful message", {
  expect_error(to_date(c("03/02/2025", "04/05/2025")), "order = \"dmy\"")
})

test_that("ambiguous = 'na' leaves only ambiguous values NA", {
  expect_warning(
    res <- to_date(c("03/02/2025", "05/05/2025", NA), ambiguous = "na"),
    "1 ambiguous"
  )
  expect_equal(res, d(NA, "2025-05-05", NA))
})

test_that("equal day and month is never ambiguous", {
  expect_equal(to_date(c("05/05/2025", "12/12/2024")),
               d("2025-05-05", "2024-12-12"))
})

test_that("declared order resolves an ambiguous column", {
  x <- c("03/02/2025", "04/05/2025")
  expect_equal(to_date(x, order = "dmy"), d("2025-02-03", "2025-05-04"))
  expect_equal(to_date(x, order = "mdy"), d("2025-03-02", "2025-04-05"))
})

test_that("values contradicting a declared order are flagged", {
  expect_warning(res <- to_date(c("25/08/2025", "08/25/2025"), order = "dmy"),
                 "1 date value\\(s\\) could not be parsed")
  expect_equal(res, d("2025-08-25", NA))
})

test_that("conflicting column: certain values kept, warning issued", {
  expect_warning(res <- to_date(c("25/08/2025", "08/26/2025")), "mixes")
  expect_equal(res, d("2025-08-25", "2025-08-26"))
  expect_error(
    suppressWarnings(to_date(c("25/08/2025", "08/26/2025", "03/02/2025"))),
    "mixes 1 day-first and 1 month-first"
  )
})

test_that("a typo does not cancel the whole column", {
  expect_warning(res <- to_date(c("25/08/2025", "13/25/2025", "03/02/2025")),
                 "1 date value")
  expect_equal(res, d("2025-08-25", NA, "2025-02-03"))
})

test_that("dates that do not exist are rejected, not rolled over", {
  expect_warning(res <- to_date(c("30/02/2025", "29/02/2024", "31/04/2025"),
                                order = "dmy"), "2 date value")
  expect_equal(res, d(NA, "2024-02-29", NA))
  expect_warning(to_date("2025-02-30"), "could not be parsed")
})

# ---- to_date: month names -------------------------------------------------

test_that("English month names are read in any position", {
  x <- c("25-Aug-2025", "Aug 25, 2025", "25 August 2025", "2025 Aug 25",
         "August 25th, 2025", "25th of August 2025", "25-AUG-2025",
         "25 Sept 2025")
  expect_equal(to_date(x),
               d(rep("2025-08-25", 7), "2025-09-25"))
})

test_that("month names do not depend on the numeric convention", {
  # Numeric values are month-first; named values must still be read.
  expect_equal(to_date(c("25-Aug-2025", "02/15/2025")),
               d("2025-08-25", "2025-02-15"))
})

test_that("French month names, with and without accents", {
  x <- c("25 août 2025", "25-Aout-2025", "1er févr. 2024",
         "3 déc 2023", "15 juil. 2022")
  expect_equal(to_date(x, lang = "fr"),
               d("2025-08-25", "2025-08-25", "2024-02-01", "2023-12-03",
                 "2022-07-15"))
})

test_that("decomposed (NFD) accents are handled", {
  expect_equal(to_date("25 août 2025", lang = "fr"), d("2025-08-25"))
})

test_that("German, Spanish, Italian, Portuguese, Dutch month names", {
  expect_equal(to_date(c("25-Mär-2025", "1. Dezember 2024"), lang = "de"),
               d("2025-03-25", "2024-12-01"))
  expect_equal(to_date("25 de agosto de 2025", lang = "es"), d("2025-08-25"))
  expect_equal(to_date("25 settembre 2025", lang = "it"), d("2025-09-25"))
  expect_equal(to_date("25 de março de 2025", lang = "pt"), d("2025-03-25"))
  expect_equal(to_date("25 mrt 2025", lang = "nl"), d("2025-03-25"))
})

test_that("several languages can be combined", {
  expect_equal(to_date(c("25 août 2025", "25 Dez 2025"),
                       lang = c("fr", "de")),
               d("2025-08-25", "2025-12-25"))
})

test_that("foreign month names need lang", {
  expect_warning(res <- to_date("25 août 2025"), "could not be parsed")
  expect_equal(res, d(NA))
})

test_that("results do not depend on the OS time locale", {
  old <- Sys.getlocale("LC_TIME")
  on.exit(Sys.setlocale("LC_TIME", old))
  suppressWarnings(Sys.setlocale("LC_TIME", "C"))
  expect_equal(to_date("25 août 2025", lang = "fr"), d("2025-08-25"))
})

test_that("no month name has two meanings across languages", {
  expect_silent(.month_lookup(names(.month_dict)))
})

test_that("unknown language is rejected", {
  expect_error(to_date("25/08/2025", lang = "xx"))
})

# ---- to_date: two-digit years ---------------------------------------------

test_that("two-digit years are rejected without a pivot, with a hint", {
  expect_warning(res <- to_date(c("25/08/25", "26/08/25")), "year2_pivot")
  expect_equal(res, d(NA, NA))
})

test_that("year2_pivot maps two-digit years", {
  expect_equal(to_date(c("25/08/45", "25/08/25", "25-Aug-30"),
                       order = "dmy", year2_pivot = 30),
               d("1945-08-25", "2025-08-25", "2030-08-25"))
  expect_equal(to_date("25/08/25", year2_pivot = 30), d("2025-08-25"))
})

test_that("order = 'ymd' reads yy-mm-dd", {
  expect_equal(to_date("25-08-31", order = "ymd", year2_pivot = 30),
               d("2025-08-31"))
})

# ---- to_date: inputs, missing values, strictness --------------------------

test_that("NA, empty strings and 'NA' are missing, not invalid", {
  expect_silent(res <- to_date(c(NA, "", "  ", "NA", "25/08/2025")))
  expect_equal(res, d(NA, NA, NA, NA, "2025-08-25"))
})

test_that("all-NA input returns NA Dates", {
  expect_equal(to_date(c(NA_character_, NA_character_)), d(NA, NA))
  expect_equal(to_date(c(NA, NA)), d(NA, NA))       # logical NA column
  expect_equal(to_date(character(0)), as.Date(character(0)))
})

test_that("trailing times are ignored in a date column", {
  expect_equal(to_date(c("25/08/2025 11:53", "2025-08-25T11:53:20.5+01:00",
                         "2025-08-25T00:00:00Z")),
               d(rep("2025-08-25", 3)))
  expect_equal(to_date("08/25/2025 11:53 PM"), d("2025-08-25"))
})

test_that("Date, POSIXct and factor inputs are accepted", {
  expect_equal(to_date(d("2025-08-25")), d("2025-08-25"))
  px <- as.POSIXct("2025-08-25 23:30:00", tz = "UTC")
  expect_equal(to_date(px), d("2025-08-25"))
  expect_equal(to_date(factor(c("25/08/2025", "03/02/2025"))),
               d("2025-08-25", "2025-02-03"))
})

test_that("strict = TRUE turns unparseable values into an error", {
  expect_error(to_date(c("25/08/2025", "garbage"), strict = TRUE),
               "could not be parsed")
})

test_that("partial dates are reported as unparseable", {
  expect_warning(res <- to_date(c("08/2025", "UN-UNK-2025")),
                 "2 date value")
  expect_equal(res, d(NA, NA))
})

test_that("output can be read back (idempotence)", {
  x <- c("03/02/2025", "15/02/2025", "25-Aug-2025")
  once <- to_date(x)
  expect_equal(to_date(format(once)), once)
  expect_equal(to_date(once), once)
})

test_that("length and order of the input are preserved with duplicates", {
  x <- rep(c("25/08/2025", NA, "03/02/2025"), 1000)
  res <- to_date(x)
  expect_length(res, 3000)
  expect_equal(res[1:3], d("2025-08-25", NA, "2025-02-03"))
})

# ---- to_iso_datetime --------------------------------------------------------

test_that("dates and times are combined in ISO 8601", {
  expect_equal(to_iso_datetime(c("25/08/2025", "15/02/2025"),
                               c("11:53", "9:05")),
               c("2025-08-25T11:53", "2025-02-15T09:05"))
})

test_that("missing time: truncate, midnight or NA", {
  dd <- c("2025-08-25", "2025-08-26")
  tt <- c("11:53", NA)
  expect_equal(to_iso_datetime(dd, tt),
               c("2025-08-25T11:53", "2025-08-26"))
  expect_equal(to_iso_datetime(dd, tt, missing_time = "midnight"),
               c("2025-08-25T11:53", "2025-08-26T00:00"))
  expect_equal(to_iso_datetime(dd, tt, missing_time = "na"),
               c("2025-08-25T11:53", NA))
  expect_equal(to_iso_datetime(dd, c("", "NA")), dd)
})

test_that("missing date always gives NA", {
  expect_equal(to_iso_datetime(c(NA, "2025-08-25"), c("11:53", "11:53")),
               c(NA, "2025-08-25T11:53"))
})

test_that("time notations are normalised", {
  tt <- c("9:05", "09:05", "11h53", "11h", "11.53", "11:53:20.99",
          "11:53 PM", "11 pm", "12:05 am", "12:30 PM", "11:53 a.m.",
          " 11:53 ")
  expect_equal(
    to_iso_datetime(rep("2025-08-25", length(tt)), tt),
    paste0("2025-08-25T",
           c("09:05", "09:05", "11:53", "11:00", "11:53", "11:53",
             "23:53", "23:00", "00:05", "12:30", "11:53", "11:53"))
  )
})

test_that("seconds are kept on request, fraction truncated", {
  expect_equal(to_iso_datetime("2025-08-25", "11:53:20.99", seconds = TRUE),
               "2025-08-25T11:53:20")
  expect_equal(to_iso_datetime("2025-08-25", "11:53", seconds = TRUE),
               "2025-08-25T11:53:00")
  expect_equal(to_iso_datetime("2025-08-25", NA, seconds = TRUE,
                               missing_time = "midnight"),
               "2025-08-25T00:00:00")
})

test_that("invalid times warn and are treated as missing", {
  tt <- c("25:00", "11:60", "13:00 pm", "11", "noon")
  expect_warning(res <- to_iso_datetime(rep("2025-08-25", 5), tt),
                 "5 time value")
  expect_equal(res, rep("2025-08-25", 5))
  expect_error(to_iso_datetime("2025-08-25", "25:00", strict = TRUE),
               "time value")
})

test_that("hms/difftime and POSIXct times are accepted", {
  hm <- as.difftime(c(11 * 3600 + 53 * 60, NA), units = "secs")
  expect_equal(to_iso_datetime(c("2025-08-25", "2025-08-26"), hm),
               c("2025-08-25T11:53", "2025-08-26"))
  px <- as.POSIXct("1899-12-31 11:53:00", tz = "UTC")
  expect_equal(to_iso_datetime("2025-08-25", px), "2025-08-25T11:53")
})

test_that("Date input skips date parsing", {
  expect_equal(to_iso_datetime(d("2025-02-03"), "08:00"), "2025-02-03T08:00")
})

test_that("date arguments are passed to to_date()", {
  expect_equal(to_iso_datetime(c("03/02/2025", "04/05/2025"),
                               c("10:00", "11:00"), order = "mdy"),
               c("2025-03-02T10:00", "2025-04-05T11:00"))
  expect_error(to_iso_datetime(c("03/02/2025", "04/05/2025"),
                               c("10:00", "11:00")), "order")
})

test_that("lengths must match", {
  expect_error(to_iso_datetime(c("2025-08-25", "2025-08-26"), "11:53"),
               "same length")
})

test_that("output reads back with base R and no DST artefact", {
  x <- to_iso_datetime(c("2026-03-29", "2026-03-29"), c("02:30", "03:30"))
  expect_equal(as.Date(x), d("2026-03-29", "2026-03-29"))
  p <- as.POSIXct(x, format = "%Y-%m-%dT%H:%M", tz = "UTC")
  expect_false(anyNA(p))   # 02:30 does not exist in Europe/Paris that day
  expect_equal(as.numeric(diff(p), units = "mins"), 60)
})

# ---- diagnose_dates ---------------------------------------------------------

test_that("diagnose_dates counts each category", {
  res <- diagnose_dates(c("03/02/2025", "15/02/2025", "05/05/2025",
                          "2025-01-01", "25-Aug-2025", "bad", NA))
  expect_s3_class(res, "data.frame")
  expect_equal(nrow(res), 1)
  expect_equal(res$n, 7)
  expect_equal(res$n_missing, 1)
  expect_equal(res$n_named, 1)
  expect_equal(res$n_ymd, 1)
  expect_equal(res$n_day_first, 1)
  expect_equal(res$n_month_first, 0)
  expect_equal(res$n_same, 1)
  expect_equal(res$n_ambiguous, 1)
  expect_equal(res$n_invalid, 1)
  expect_equal(res$order, "dmy")
  expect_equal(res$invalid_examples, "\"bad\"")
})

test_that("diagnose_dates reports undetermined and conflict without error", {
  expect_equal(diagnose_dates(c("03/02/2025", "04/05/2025"))$order,
               "undetermined")
  expect_equal(diagnose_dates(c("25/08/2025", "08/26/2025"))$order, "conflict")
  expect_equal(diagnose_dates(c("2025-08-25"))$order, "not needed")
})

test_that("diagnose_dates is silent", {
  expect_silent(diagnose_dates(c("garbage", "03/02/2025", "04/05/2025")))
})
