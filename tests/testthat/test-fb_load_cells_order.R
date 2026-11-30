# A file draws the same events whatever the order of the rows of pheno.
# Tiny synthetic FCS files in a temporary folder.

# two FCS files of 2000 events; the CD3 value is the event number (+ 10000 for the second file)
make_event_files <- function(dir) {
  paths <- file.path(dir, c("a.fcs", "b.fcs"))
  for (k in seq_along(paths)) {
    m <- cbind(`FSC-A` = runif(2000), CD3 = seq_len(2000) + 10000 * (k - 1))
    flowCore::write.FCS(flowCore::flowFrame(m), paths[k])
  }
  npath(paths)
}

events_by_file <- function(fb) split(fb@exprs$CD3, fb@exprs$file_no)

fb_two_files <- function(dir) {
  fb <- fb_for(dir, dir, make_event_files(dir))
  fb@panel <- data.frame(fcs_colname = c("FSC-A", "CD3"), antigen = c("FSC-A", "CD3"))
  fb@pheno$sample_id <- c("sa", "sb")
  fb@options$do_compensate <- FALSE                        # the synthetic files have no matrix
  fb
}

test_that("the events drawn for a file do not depend on the row order of pheno", {
  fb <- fb_two_files(new_dir())
  before <- suppressMessages(fb_load_cells(fb, n_cells = 500, seed = 11L, verbose = 0))
  expect_equal(before@pheno$file_no, 1:2)

  sorted <- fb_order_by(before, "sample_id")
  sorted@pheno <- sorted@pheno[2:1, ]                      # rows reversed, file_no travels with them
  after <- suppressMessages(fb_load_cells(sorted, n_cells = 500, seed = 11L, verbose = 0))
  expect_equal(events_by_file(after)[c("1", "2")], events_by_file(before)[c("1", "2")])
  expect_false(isTRUE(all.equal(events_by_file(before)[["1"]], events_by_file(before)[["2"]] - 10000)))

  # another master seed draws other events
  other <- suppressMessages(fb_load_cells(fb, n_cells = 500, seed = 12L, verbose = 0))
  expect_false(isTRUE(all.equal(events_by_file(other)[["1"]], events_by_file(before)[["1"]])))
})

# The parallel loader does not draw the same events as the serial one for a given seed
# (BiocParallel changes the kind of random numbers inside its tasks): only its own
# stability is checked.
test_that("the parallel loader keeps the same events after a sort", {
  skip_if_not_installed("BiocParallel")
  load_par <- function(fb) suppressMessages(fb_load_cells_parallel(
    fb, n_cells = 500, seed = 11L, BPPARAM = BiocParallel::SerialParam(), verbose = 0))
  fb <- fb_two_files(new_dir())
  before <- load_par(fb)
  fb@pheno <- before@pheno[2:1, ]
  after <- load_par(fb)
  expect_equal(events_by_file(after)[c("1", "2")], events_by_file(before)[c("1", "2")])
})

test_that("the history names the files by their file_no, not by their row", {
  fb <- fb_two_files(new_dir())
  fb <- suppressMessages(fb_load_cells(fb, n_cells = 500, seed = 11L, verbose = 0))
  fb@pheno <- fb@pheno[2:1, ]
  out <- suppressMessages(fb_load_cells(fb, file_ids = 1L, n_cells = 500, seed = 11L, verbose = 0))
  expect_equal(out@histo[[length(out@histo) - 4]], "sa")
})
