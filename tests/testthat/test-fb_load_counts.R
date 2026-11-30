# Loading the number of cells planned for each file (sampling = "counts"), and
# cell_no as the row of the event in its FCS file. Synthetic FCS files.

# (the folder lives until the end of the calling test)
fb_counts <- function(counts = c(600L, 800L), env = parent.frame()) {
  fb <- fb_two_files(new_dir(env))
  fb@pheno$plan <- counts
  fb
}

test_that("each file gives the planned number of cells, the same in both loaders", {
  skip_if_not_installed("BiocParallel")
  fb <- fb_counts()
  s <- load_serial(fb, sampling = "counts", counts_col = "plan")
  p <- load_parallel(fb, sampling = "counts", counts_col = "plan")
  expect_equal(as.vector(table(s@exprs$file_no)), c(600L, 800L))
  expect_equal(s@exprs, p@exprs)
})

test_that("cell_no is the row of the event in its FCS file", {
  fb <- fb_counts()
  for (mode in list(list(sampling = "counts", counts_col = "plan"),
                    list(sampling = "ceil", n_cells = 500),
                    list(sampling = "none"))) {
    out <- do.call(load_serial, c(list(fb), mode))
    x <- out@exprs
    expect_equal(x$cell_no, x$CD3 - 10000 * (x$file_no - 1))
    expect_false(is.unsorted(x$cell_no[x$file_no == 1]))
  }
  expect_equal(nrow(load_serial(fb, sampling = "none")@exprs), 4000)
})

test_that("a file planned with no cell is not read", {
  fb <- fb_counts(c(600L, 0L))
  unlink(fb@pheno$file_name[2])
  out <- load_serial(fb, sampling = "counts", counts_col = "plan")
  expect_equal(unique(out@exprs$file_no), 1L)
  expect_equal(nrow(out@exprs), 600)
  skip_if_not_installed("BiocParallel")
  expect_equal(nrow(load_parallel(fb, sampling = "counts",
                                  counts_col = "plan")@exprs), 600)
})

test_that("a plan that cannot be followed is an error", {
  too_many <- fb_counts(c(600L, 2500L))
  expect_error(load_serial(too_many, sampling = "counts", counts_col = "plan"),
               "b.fcs holds 2000 events, fewer than the 2500 planned")
  gone <- fb_counts()
  unlink(gone@pheno$file_name[1])
  expect_error(load_serial(gone, sampling = "counts", counts_col = "plan"),
               "file not found")
  expect_error(load_parallel(gone, sampling = "counts", counts_col = "plan"),
               "not found")
  nochan <- fb_counts()
  nochan@panel <- rbind(nochan@panel, data.frame(fcs_colname = "XYZ",
                                                 antigen = "XYZ"))
  expect_error(load_serial(nochan, sampling = "counts", counts_col = "plan"),
               "channels are not found: XYZ")
  expect_error(load_parallel(nochan, sampling = "counts", counts_col = "plan"),
               "channels were not found: XYZ")
  # without a plan, such a file is skipped with a warning, as before
  expect_error(suppressWarnings(
    load_serial(nochan, sampling = "ceil", n_cells = 500)), "No cells")
})

test_that("the column of counts is checked", {
  fb <- fb_counts()
  expect_error(load_serial(fb, sampling = "counts"), "needs counts_col")
  expect_error(load_serial(fb, sampling = "counts", counts_col = "nope"),
               "not in pheno")
  fb@pheno$plan <- c(600, NA)
  expect_error(load_serial(fb, sampling = "counts", counts_col = "plan"),
               "whole numbers >= 0")
  fb@pheno$plan <- c(600, 1.5)
  expect_error(load_serial(fb, sampling = "counts", counts_col = "plan"),
               "whole numbers >= 0")
})
