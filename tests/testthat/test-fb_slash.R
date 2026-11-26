# Paths of the pheno table are stored with "/", whatever the system.
# Helpers: helper-fb.R.

test_that("fb_slash turns backslashes into slashes and keeps the rest", {
  expect_equal(fb_slash("C:\\data\\x/a.fcs"), "C:/data/x/a.fcs")
  expect_equal(fb_slash(c("a/b.fcs", "\\\\server\\share\\c.fcs")),
               c("a/b.fcs", "//server/share/c.fcs"))
  expect_equal(fb_slash(character(0)), character(0))
  expect_null(fb_slash(NULL))
})

test_that("the scan gives file names with slashes only", {
  scan <- data.frame(
    file_fullname = c("C:\\data\\x/a.fcs", "C:\\data\\x/b.fcs"),
    TOT = c("10", "20"), PAR = "2", DATE = "01-JAN-2025",
    BTIM = "10:00:00", ETIM = "10:05:00",
    P01N = "FSC-A", P01S = NA_character_, P02N = "CD3", P02S = "CD3",
    stringsAsFactors = FALSE
  )
  attr(scan, "is_compliant") <- TRUE
  testthat::local_mocked_bindings(fb_scan_files = function(...) scan)
  fb <- suppressMessages(fb_init_from_files(
    flowBunch(), dirname = "C:\\data\\x", pattern = "\\.fcs$", verbose = 0
  ))
  expect_equal(fb@pheno$file_name, c("C:/data/x/a.fcs", "C:/data/x/b.fcs"))
  expect_equal(fb@pheno$sample_id, c("a", "b"))
  expect_equal(fb@input$dirn, "C:/data/x")
})

test_that("a meta file written with backslashes is read with slashes", {
  dir <- new_dir()
  fb <- make_fb(dir, files = c("C:\\data\\x/a.fcs", "C:\\data\\x\\b.fcs"))
  expect_true(any(grepl("\\", fb@pheno$file_name, fixed = TRUE)))
  fb_write_meta(fb, file.path(dir, "demo-meta.xlsx"))
  expect_equal(
    fb_read_meta(fb)@pheno$file_name, c("C:/data/x/a.fcs", "C:/data/x/b.fcs")
  )
  expect_equal(
    fb_read_pheno(fb)@pheno$file_name, c("C:/data/x/a.fcs", "C:/data/x/b.fcs")
  )
  # and a flowBunch opened from it keeps slashes when written again
  fb_write(fb)
  expect_equal(
    fb_open("demo", dir, check_fcs = FALSE)@pheno$file_name,
    c("C:/data/x/a.fcs", "C:/data/x/b.fcs")
  )
})
