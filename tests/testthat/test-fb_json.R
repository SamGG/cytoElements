# Typed JSON of the slots of a flowBunch (R/fb_json.R): every value reads back
# as it was written.

round_trip <- function(x) {
  f <- file.path(withr::local_tempdir(.local_envir = parent.frame()), "x.json")
  .json_write_file(list(v = .json_encode(x, "x")), f)
  .json_decode(.json_read_file(f)$v)
}

test_that("atomic vectors keep their type, names, NA, NaN and Inf", {
  x <- list(
    one = 1, int = 7L, chr = c("a", NA, "é"), lgl = c(x = TRUE, y = NA),
    dbl = c(1.5, NA, NaN, Inf, -Inf, 1 / 3, 0.1, 1e-310),
    empty = character(0), mat = matrix(1:4, 2, dimnames = list(NULL, c("p", "q")))
  )
  y <- round_trip(x)
  expect_identical(y, x)
  expect_true(is.na(y$dbl[2]) && !is.nan(y$dbl[2]))
  expect_true(is.nan(y$dbl[3]))
})

test_that("factors, dates and date-times read back", {
  x <- list(
    f = factor(c("u", NA, "v"), levels = c("v", "u", "w")),
    d = as.Date(c("2026-01-02", NA)),
    t = as.POSIXct("2026-03-04 05:06:07.25", tz = "Europe/Paris")
  )
  y <- round_trip(x)
  expect_identical(y$f, x$f)
  expect_identical(y$d, x$d)
  expect_equal(y$t, x$t)
  expect_identical(attr(y$t, "tzone"), "Europe/Paris")
})

test_that("tables keep their columns, order, row names and class", {
  x <- data.frame(`b col` = c("a", NA), a = c(2.5, NA), n = 1:2,
                  check.names = FALSE, stringsAsFactors = FALSE)
  expect_identical(round_trip(x), x)
  rownames(x) <- c("r1", "r2")
  expect_identical(round_trip(x), x)
  expect_identical(round_trip(x[0, ]), x[0, ])
  expect_identical(round_trip(data.frame(row.names = 1:3)), data.frame(row.names = 1:3))
  dt <- data.table::data.table(a = 1:2)
  expect_true(data.table::is.data.table(round_trip(dt)))
})

test_that("lists keep NULL elements, empty names and length-1 vectors", {
  x <- list("read_fcs", c("sa", "sb"), NULL, 1000, list(), c(1, 2),
            list(a = NULL, b = list(c = "x")))
  expect_identical(round_trip(x), x)
  y <- list(a = 1, 2)
  expect_identical(round_trip(y), y)
})

test_that("values that cannot be saved are refused with their path", {
  expect_error(.json_encode(list(o = list(f = mean)), "options"),
               "options\\$o\\$f: a function")
  expect_error(.json_encode(list(as.difftime(1, units = "secs")), "histo"),
               "histo\\[\\[1\\]\\]: class 'difftime'")
  expect_error(.json_encode(structure(1, unit = "s"), "procs"),
               "attribute 'unit'")
  expect_error(.json_encode(data.frame(a = I(list(1, 2))), "pheno"),
               "pheno\\$a")
})
