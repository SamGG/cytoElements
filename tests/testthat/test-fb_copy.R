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
  expect_setequal(list.files(dst), c("demo-meta.xlsx", "demo-flowBunch.rds"))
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
  expect_equal(list.files(s$src), c("demo-flowBunch.rds", "demo-meta.xlsx"))
})

test_that("an existing flowBunch is replaced only with overwrite = TRUE", {
  s <- make_source()
  dst <- file.path(new_dir(), "copy")
  fb_copy(s$src, dst)
  before <- unname(tools::md5sum(file.path(dst, "demo-meta.xlsx")))
  expect_error(fb_copy(s$src, dst), "already in .*overwrite = TRUE")
  expect_equal(unname(tools::md5sum(file.path(dst, "demo-meta.xlsx"))), before)
  expect_no_error(fb_copy(s$src, dst, overwrite = TRUE))
  expect_length(list.files(file.path(dst, "backup")), 1)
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
