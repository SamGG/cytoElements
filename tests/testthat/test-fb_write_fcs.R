# Writing the loaded cells back to one FCS file per source file. Synthetic files.

fb_loaded <- function(env = parent.frame()) {
  fb <- fb_two_files(new_dir(env))
  fb@pheno$plan <- c(300L, 500L)
  load_serial(fb, sampling = "counts", counts_col = "plan")
}

read_back <- function(path) {
  flowCore::exprs(flowCore::read.FCS(path, transformation = FALSE))
}

test_that("each file gets its own cells, from the header of its source", {
  fb <- fb_loaded()
  out <- suppressMessages(fb_write_fcs(fb, verbose = 0))
  expect_length(out, 2)
  a <- read_back(out[1])
  b <- read_back(out[2])
  expect_equal(nrow(a), 300)
  expect_equal(nrow(b), 500)
  expect_equal(unname(colnames(a)), c("FSC-A", "CD3"))
  # CD3 is the event row (+ 10000 for the second file)
  expect_true(all(a[, "CD3"] <= 2000))
  expect_true(all(b[, "CD3"] > 10000))
  expect_equal(sort(unname(a[, "CD3"])), sort(unname(fb@exprs$CD3[fb@exprs$file_no == 1])))
})

test_that("one file at a time gives the same file as when both are loaded", {
  fb <- fb_loaded()
  both <- suppressMessages(fb_write_fcs(fb, verbose = 0))
  one <- suppressMessages(fb_write_fcs(fb, file_ids = 2L, verbose = 0))
  expect_length(one, 1)
  expect_equal(read_back(one), read_back(both[2]))
})

test_that("a file without loaded cells is skipped by default, and warned about when asked", {
  fb <- fb_loaded()
  fb@exprs <- fb@exprs[fb@exprs$file_no == 1, ]
  out <- suppressMessages(fb_write_fcs(fb, verbose = 0))
  expect_length(out, 1)
  expect_warning(
    suppressMessages(fb_write_fcs(fb, file_ids = 2L, verbose = 0)),
    "No cells loaded for file 2"
  )
})

test_that("other columns of the cells are never written", {
  fb <- fb_loaded()
  fb@exprs$batch_no <- 1L
  out <- suppressMessages(fb_write_fcs(fb, verbose = 0))
  expect_equal(unname(colnames(read_back(out[1]))), c("FSC-A", "CD3"))
  out <- suppressMessages(fb_write_fcs(fb, fcs_colnames = "CD3", verbose = 0))
  expect_equal(unname(colnames(read_back(out[1]))), "CD3")
})

test_that("the errors are clear", {
  fb <- fb_loaded()
  expect_error(fb_write_fcs(fb, file_ids = 9L), "Number|upper|<= 2", ignore.case = TRUE)
  expect_error(fb_write_fcs(fb, fcs_colnames = "nope", verbose = 0), "nope")
  empty <- fb
  empty@exprs <- NULL
  expect_error(fb_write_fcs(empty, verbose = 0), "No cells loaded")
})
