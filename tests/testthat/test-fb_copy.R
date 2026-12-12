# Tests for fb_copy(). Helpers: helper-fb.R. Empty placeholder FCS files.

# a source flowBunch with two placeholder FCS files, written to disk
make_source <- function(env = parent.frame()) {
  fcs_dir <- new_dir(env)
  files <- file.path(fcs_dir, c("a.fcs", "b.fcs"))
  file.create(files)
  src <- new_dir(env)
  suppressMessages(fb_write(make_fb(src, files = files)))
  list(src = src, fcs_dir = fcs_dir, files = files)
}

test_that("the copy has relative file names that lead to the same FCS files", {
  s <- make_source()
  dst <- file.path(new_dir(), "copy")
  fb_copy(s$src, dst)
  expect_setequal(list.files(dst), c("demo-meta.xlsx", "demo-meta.json"))
  copy <- fb_open(project_dir = dst)
  expect_false(any(fs::is_absolute_path(copy@pheno$file_name)))
  expect_equal(fb_resolve_fcs(copy), npath(s$files))
  expect_equal(copy@storage$dirn, npath(dst))
  # the source is untouched
  expect_equal(fb_open(project_dir = s$src)@pheno$file_name, fb_slash(s$files))
})

test_that("copy_fcs = TRUE copies the FCS files into input_fcs", {
  s <- make_source()
  dst <- file.path(new_dir(), "copy")
  expect_message(fb_copy(s$src, dst, copy_fcs = TRUE), "Copied 2 FCS")
  expect_setequal(list.files(file.path(dst, "input_fcs")), c("a.fcs", "b.fcs"))
  copy <- fb_open(project_dir = dst)
  expect_equal(copy@pheno$file_name, c("input_fcs/a.fcs", "input_fcs/b.fcs"))
  expect_equal(
    fb_resolve_fcs(copy), npath(file.path(dst, "input_fcs", c("a.fcs", "b.fcs")))
  )
  expect_true(all(file.exists(s$files)))
})

test_that("copy_fcs can be the name of the folder", {
  s <- make_source()
  dst <- file.path(new_dir(), "copy")
  suppressMessages(fb_copy(s$src, dst, copy_fcs = "raw/fcs"))
  expect_setequal(list.files(file.path(dst, "raw", "fcs")), c("a.fcs", "b.fcs"))
  expect_equal(
    fb_open(project_dir = dst)@pheno$file_name,
    c("raw/fcs/a.fcs", "raw/fcs/b.fcs")
  )
})

test_that("copy_fcs must be a flag or a folder inside the copy", {
  s <- make_source()
  dst <- file.path(new_dir(), "copy")
  expect_error(fb_copy(s$src, dst, copy_fcs = "../outside"), "inside the copy")
  expect_error(fb_copy(s$src, dst, copy_fcs = s$fcs_dir), "inside the copy")
  expect_error(fb_copy(s$src, dst, copy_fcs = 3), "copy_fcs")
  expect_error(fb_copy(s$src, dst, copy_fcs = ""), "copy_fcs")
  expect_false(dir.exists(dst))
})

test_that("FCS files with the same name cannot go into one folder", {
  d1 <- new_dir()
  d2 <- new_dir()
  files <- file.path(c(d1, d2), "same.fcs")
  file.create(files)
  src <- new_dir()
  suppressMessages(fb_write(make_fb(src, files = files)))
  dst <- file.path(new_dir(), "copy")
  expect_error(fb_copy(src, dst, copy_fcs = TRUE), "same.fcs")
  expect_false(dir.exists(dst))
  # without copying the files, nothing prevents the copy
  expect_no_error(fb_copy(src, dst))
})

test_that("the folder of the flowBunch cannot be its own destination", {
  s <- make_source()
  expect_error(fb_copy(s$src, s$src, overwrite = TRUE), "is the folder")
  expect_error(fb_copy(s$src, paste0(s$src, "/"), overwrite = TRUE), "is the folder")
  expect_setequal(list.files(s$src), c("demo-meta.json", "demo-meta.xlsx"))
})

test_that("an existing flowBunch is replaced only with overwrite = TRUE", {
  s <- make_source()
  dst <- file.path(new_dir(), "copy")
  fb_copy(s$src, dst)
  before <- unname(tools::md5sum(file.path(dst, "demo-meta.xlsx")))
  expect_error(fb_copy(s$src, dst), "already in .*overwrite = TRUE")
  expect_equal(unname(tools::md5sum(file.path(dst, "demo-meta.xlsx"))), before)
  expect_no_error(fb_copy(s$src, dst, overwrite = TRUE))
  expect_length(list.files(file.path(dst, "backup")), 2)   # xlsx and json
})

test_that("FCS files already in the copy are kept unless overwrite = TRUE", {
  s <- make_source()
  dst <- file.path(new_dir(), "copy")
  dir.create(file.path(dst, "input_fcs"), recursive = TRUE)
  file.create(file.path(dst, "input_fcs", "a.fcs"))
  expect_error(suppressWarnings(fb_copy(s$src, dst, copy_fcs = TRUE)), "Cannot copy")
  expect_no_error(suppressMessages(fb_copy(s$src, dst, copy_fcs = TRUE, overwrite = TRUE)))
})

test_that("a missing FCS file stops the copy before anything is written", {
  src <- new_dir()
  suppressMessages(fb_write(make_fb(src, files = c("gone_a.fcs", "gone_b.fcs"))))
  dst <- file.path(new_dir(), "copy")
  expect_error(fb_copy(src, dst), "file not found: gone_a.fcs, gone_b.fcs")
  expect_false(dir.exists(dst))
})

test_that("a destination created here is removed when the copy fails", {
  skip_if_not(.Platform$OS.type == "windows")      # ':' is not a valid name there
  s <- make_source()
  dst <- file.path(new_dir(), "copy")
  expect_error(suppressWarnings(fb_copy(s$src, dst, copy_fcs = "bad:name")), "Cannot")
  expect_false(dir.exists(dst))
})

test_that("an existing destination folder is not removed when the copy fails", {
  skip_if_not(.Platform$OS.type == "windows")
  s <- make_source()
  dst <- new_dir()
  expect_error(suppressWarnings(fb_copy(s$src, dst, copy_fcs = "bad:name")), "Cannot")
  expect_true(dir.exists(dst))
})

test_that("a relative path needs both paths on the same drive", {
  expect_equal(fcs_rel_path("C:/data/a.fcs", "C:/work/copy"), "../../data/a.fcs")
  expect_equal(fcs_rel_path("C:/data/a.fcs", "D:/work/copy"), "C:/data/a.fcs")
  expect_equal(fcs_rel_path("c:/data/a.fcs", "C:/data"), "a.fcs")
  expect_equal(fcs_rel_path("/data/a.fcs", "/work/copy"), "../../data/a.fcs")
})

# a source flowBunch with a dictionary, analyses, history and cells
make_full_source <- function(env = parent.frame()) {
  s <- make_source(env)
  fb <- with_analysis(make_fb(s$src, files = s$files))
  fb@histo <- c(fb@histo, list("read_fcs", c("a", "b")))
  fb@options$note <- "kept"
  fb@exprs <- data.frame(
    CD3 = c(0.5, 1.5, 2.5), file_no = c(1L, 2L, 1L), cell_no = 1:3,
    UMAP_1 = c(1, 2, 3), UMAP_2 = c(3, 2, 1), FlowSOM = c(1L, 2L, 0L)
  )
  suppressMessages(fb_write(fb, write_exprs = TRUE, overwrite = TRUE))
  c(s, list(fb = fb))
}

test_that("the copy keeps the dictionary, analyses, history and cells", {
  s <- make_full_source()
  dst <- file.path(new_dir(), "copy")
  fb_copy(s$src, dst)
  expect_true(dir.exists(file.path(dst, "demo-cells")))
  copy <- suppressMessages(
    fb_open(project_dir = dst, from = "rdata", check_fcs = FALSE))
  for (sl in c("label", "procs", "analysis", "analysis_info", "histo"))
    expect_identical(methods::slot(copy, sl), methods::slot(s$fb, sl),
                     label = sl)
  expect_identical(copy@options$note, "kept")
  expect_equal(copy@exprs, s$fb@exprs, tolerance = 1e-6)
  expect_setequal(
    readxl::excel_sheets(file.path(dst, "demo-meta.xlsx")),
    c("pheno", "panel", "dictionary", "analysis", "analysis_info"))
})

test_that("a source saved as rds is copied as json and left untouched", {
  s <- make_full_source()
  fb <- suppressMessages(
    fb_open(project_dir = s$src, from = "rdata", check_fcs = FALSE))
  unlink(file.path(s$src, c("demo-meta.json", "demo-cells")), recursive = TRUE)
  saveRDS(fb, file.path(s$src, "demo-flowBunch.rds"))
  dst <- file.path(new_dir(), "copy")
  fb_copy(s$src, dst)
  expect_true(file.exists(file.path(s$src, "demo-flowBunch.rds")))
  expect_false(file.exists(file.path(s$src, "demo-meta.json")))
  expect_true(file.exists(file.path(dst, "demo-meta.json")))
  copy <- suppressMessages(
    fb_open(project_dir = dst, from = "rdata", check_fcs = FALSE))
  expect_identical(copy@label, s$fb@label)
  expect_equal(copy@exprs, s$fb@exprs, tolerance = 1e-6)
})

test_that("a source without snapshot is copied from its xlsx, with a warning", {
  s <- make_full_source()
  unlink(file.path(s$src, c("demo-meta.json", "demo-cells")), recursive = TRUE)
  dst <- file.path(new_dir(), "copy")
  expect_warning(fb_copy(s$src, dst), "pheno and panel only")
  copy <- suppressMessages(
    fb_open(project_dir = dst, from = "rdata", check_fcs = FALSE))
  expect_equal(copy@pheno$sample_id, s$fb@pheno$sample_id)
  expect_null(copy@exprs)
})
