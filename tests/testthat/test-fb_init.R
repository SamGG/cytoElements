# Tests for fb_initiate() and fb_read_pheno(). Helpers: helper-fb.R.
# The scan of real FCS files is replaced by a synthetic flowBunch.

# run a call, hiding its messages and what fb_print() writes
quiet <- function(expr) {
  utils::capture.output(res <- suppressMessages(expr))
  res
}

# what fb_init_from_files() would return, keeping the storage of its input
fake_scan <- function(fb, ...) {
  synthetic <- make_fb(tempdir())
  fb@pheno <- synthetic@pheno
  fb@panel <- synthetic@panel[, c("fcs_colname", "antigen", "guess_antigen",
                                  "comment")]
  fb
}

test_that("fb_initiate stops with a clear message when the files differ", {
  fcs_dir <- new_dir()
  testthat::local_mocked_bindings(fb_init_from_files = function(...) NULL)
  expect_error(
    quiet(fb_initiate("x", project_dir = fcs_dir, fcs_dir = fcs_dir,
                      cytometer = "flow")),
    "not homogeneous"
  )
})

test_that("a flowBunch without folder says so when a path is asked", {
  fcs_dir <- new_dir()
  testthat::local_mocked_bindings(fb_init_from_files = fake_scan)
  fb <- quiet(fb_initiate("x", fcs_dir = fcs_dir, cytometer = "flow"))
  expect_s4_class(fb, "flowBunch")
  expect_null(fb@storage$dirn)
  expect_error(fb_file_path(fb), "no folder yet")
  expect_error(fb_write(fb), "no folder yet")
  fb@storage$dirn <- fcs_dir
  expect_equal(fb_file_path(fb), fcs_dir)
})

test_that("cytometer 'transformed' sets no transformation", {
  fcs_dir <- new_dir()
  testthat::local_mocked_bindings(fb_init_from_files = fake_scan)
  fb <- quiet(fb_initiate("x", project_dir = fcs_dir, fcs_dir = fcs_dir,
                          cytometer = "transformed"))
  expect_true(all(fb@panel$transf_method %in% c("none", NA)))
  # "none" is not a cytometer of fb_initiate (the message depends on the locale)
  expect_error(
    quiet(fb_initiate("x", fcs_dir = fcs_dir, cytometer = "none")),
    "transformed"
  )
})

test_that("fb_read_pheno accepts sample ids with special characters", {
  dir <- new_dir()
  files <- file.path(dir, c("s(1).fcs", "s+2.fcs", "s.3.fcs"))
  fb <- make_fb(dir, files = files)
  fb@pheno$sample_id <- c("s(1)", "s+2", "s.3")
  fb_write_meta(fb, file.path(dir, "demo-meta.xlsx"))
  expect_no_error(read <- fb_read_pheno(fb))
  expect_equal(read@pheno$sample_id, c("s(1)", "s+2", "s.3"))
})

test_that("fb_read_pheno names the sample ids that do not match their file", {
  dir <- new_dir()
  fb <- make_fb(dir, files = c("a.fcs", "b.fcs", "c.fcs"))
  fb@pheno$sample_id <- c("a", "zzz", "yyy")
  fb_write_meta(fb, file.path(dir, "demo-meta.xlsx"))
  expect_error(fb_read_pheno(fb), "part of file_name .*: zzz, yyy$")
})
