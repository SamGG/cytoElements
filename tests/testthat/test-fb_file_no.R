# fb_freeze_file_no(): numbers given once, kept when the rows are sorted, checked.
# Synthetic pheno only.

fb_pheno <- function(...) {
  fb <- flowBunch()
  fb@pheno <- data.frame(file_name = c("a.fcs", "b.fcs", "c.fcs"),
                         stringsAsFactors = FALSE, ...)
  fb
}

test_that("the numbers follow the row order the first time, and stay with their file", {
  fb <- fb_freeze_file_no(fb_pheno())
  expect_identical(fb@pheno$file_no, 1:3)
  expect_equal(tail(fb@histo, 2), list("freeze_file_no", 3L))

  sorted <- fb
  sorted@pheno <- sorted@pheno[3:1, ]
  again <- fb_freeze_file_no(sorted)
  expect_identical(again@pheno$file_no, 3:1)
  expect_identical(again@pheno$file_name, c("c.fcs", "b.fcs", "a.fcs"))
  expect_length(again@histo, length(fb@histo))                   # nothing new to record
})

test_that("a file without number gets the next free one", {
  fb <- fb_pheno(file_no = c(4, NA, 2))
  expect_message(fb <- fb_freeze_file_no(fb), "numbered 5 to 5")
  expect_identical(fb@pheno$file_no, c(4L, 5L, 2L))
  expect_silent(fb_freeze_file_no(fb))
  expect_silent(fb_freeze_file_no(fb_pheno(file_no = c(NA, NA, NA)), verbose = 0))
})

test_that("a column edited by hand is checked", {
  expect_error(fb_freeze_file_no(fb_pheno(file_no = c(1, 2, 2))), "duplicates: 2")
  expect_error(fb_freeze_file_no(fb_pheno(file_no = c(1, 2, 0))), "whole numbers >= 1")
  expect_error(fb_freeze_file_no(fb_pheno(file_no = c(1, 2, 2.5))), "whole numbers >= 1")
  expect_error(fb_freeze_file_no(fb_pheno(file_no = c("1", "2", "x"))), "found text")
})

test_that("an empty pheno gets an empty column", {
  fb <- flowBunch()
  fb@pheno <- data.frame(file_name = character())
  expect_identical(fb_freeze_file_no(fb)@pheno$file_no, integer())
})
