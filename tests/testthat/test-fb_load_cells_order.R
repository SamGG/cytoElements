# A file draws the same events whatever the order of the rows of pheno, and
# whichever loader runs. Synthetic FCS files, see helper-fcs.R.

test_that("the events drawn for a file do not depend on the row order of pheno", {
  fb <- fb_two_files(new_dir())
  before <- load_serial(fb, n_cells = 500)
  expect_equal(before@pheno$file_no, 1:2)

  sorted <- fb_order_by(before, "sample_id")
  sorted@pheno <- sorted@pheno[2:1, ]  # rows reversed, file_no travels with them
  after <- load_serial(sorted, n_cells = 500)
  expect_equal(events_by_file(after), events_by_file(before))
  expect_false(isTRUE(all.equal(
    events_by_file(before)[["1"]], events_by_file(before)[["2"]] - 10000
  )))

  # another master seed draws other events
  other <- suppressMessages(
    fb_load_cells(fb, n_cells = 500, seed = 12L, verbose = 0)
  )
  expect_false(isTRUE(all.equal(
    events_by_file(other)[["1"]], events_by_file(before)[["1"]]
  )))
})

test_that("the parallel loader draws the same events as the serial one", {
  skip_if_not_installed("BiocParallel")
  fb <- fb_two_files(new_dir())
  serial <- load_serial(fb, n_cells = 500)
  par <- load_parallel(fb, n_cells = 500)
  expect_equal(events_by_file(par), events_by_file(serial))
  expect_equal(par@exprs$cell_no, serial@exprs$cell_no)
  # and after a sort
  fb@pheno <- serial@pheno[2:1, ]
  expect_equal(events_by_file(load_parallel(fb, n_cells = 500)),
               events_by_file(serial))
})

test_that("the draws leave the random numbers of the session alone", {
  fb <- fb_two_files(new_dir())
  set.seed(5)
  state <- .Random.seed
  load_serial(fb, n_cells = 500)
  expect_identical(.Random.seed, state)
})

test_that("the history names the files by their file_no, not by their row", {
  fb <- fb_two_files(new_dir())
  fb <- load_serial(fb, n_cells = 500)
  fb@pheno <- fb@pheno[2:1, ]
  out <- load_serial(fb, file_ids = 1L, n_cells = 500)
  expect_equal(out@histo[[length(out@histo) - 4]], "sa")
})
