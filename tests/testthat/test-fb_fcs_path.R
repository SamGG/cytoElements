# Tests for fb_resolve_fcs() and its users. Helpers: helper-fb.R.

test_that("an absolute path is used as it is", {
  dir <- new_dir()
  input <- new_dir()
  f <- file.path(input, "a.fcs")
  file.create(f)
  fb <- fb_for(dir, NULL, f)
  expect_equal(fb_resolve_fcs(fb), npath(f))
})

test_that("relative names are looked for in the folder, then in the input folder", {
  dir <- new_dir()
  input <- new_dir()
  file.create(file.path(dir, "in_folder.fcs"))
  file.create(file.path(input, "in_input.fcs"))
  dir.create(file.path(input, "sub"))
  file.create(file.path(input, "sub", "deep.fcs"))
  fb <- fb_for(dir, input, c("in_folder.fcs", "in_input.fcs", "sub/deep.fcs"))
  expect_equal(
    fb_resolve_fcs(fb),
    npath(c(file.path(dir, "in_folder.fcs"), file.path(input, "in_input.fcs"),
           file.path(input, "sub", "deep.fcs")))
  )
})

test_that("the base name is the last resort, whatever the stored folder", {
  dir <- new_dir()
  input <- new_dir()
  file.create(file.path(input, "moved.fcs"))
  fb <- fb_for(dir, input, c("D:/old/place/moved.fcs", "../elsewhere/moved.fcs"))
  expect_equal(
    fb_resolve_fcs(fb), rep(npath(file.path(input, "moved.fcs")), 2)
  )
})

test_that("files that cannot be found give NA, the others are still found", {
  dir <- new_dir()
  file.create(file.path(dir, "here.fcs"))
  fb <- fb_for(dir, NULL, c("here.fcs", "gone.fcs", NA, ""))
  got <- fb_resolve_fcs(fb)
  expect_equal(got, c(npath(file.path(dir, "here.fcs")), NA, NA, NA))
})

test_that("the working directory of R is not searched", {
  dir <- new_dir()
  elsewhere <- new_dir()
  file.create(file.path(elsewhere, "only_here.fcs"))
  withr::local_dir(elsewhere)
  fb <- fb_for(dir, NULL, "only_here.fcs")
  expect_true(is.na(fb_resolve_fcs(fb)))
})

test_that("file names can be given, and no folder is not an error", {
  dir <- new_dir()
  file.create(file.path(dir, "x.fcs"))
  fb <- fb_for(dir, NULL, "x.fcs")
  fb@storage$dirn <- NULL
  expect_equal(fb_resolve_fcs(fb, "x.fcs"), NA_character_)
  fb@storage$dirn <- dir
  expect_equal(fb_resolve_fcs(fb, c("x.fcs", "y.fcs")),
               c(npath(file.path(dir, "x.fcs")), NA))
})

test_that("fb_open warns about missing FCS files, unless told not to", {
  dir <- new_dir()
  input <- new_dir()
  file.create(file.path(input, "a.fcs"))
  fb <- fb_for(dir, input, c(file.path(input, "a.fcs"), "gone.fcs"))
  suppressMessages(fb <- fb_tr_update_from_panel(fb))
  suppressMessages(fb_write(fb))
  expect_warning(fb_open("demo", dir), "1 of 2 FCS file\\(s\\) not found, e.g. gone.fcs")
  expect_warning(fb_open("demo", dir, from = "rdata"), "not found")
  expect_no_warning(fb_open("demo", dir, check_fcs = FALSE))
})

test_that("fb_load_cells names the file it cannot find", {
  dir <- new_dir()
  fb <- fb_for(dir, NULL, "gone.fcs")
  expect_error(fb_load_cells(fb, verbose = 0), "file not found: gone.fcs")
})

test_that("the parallel worker skips a file that was not found", {
  expect_null(.process_single_fcs_file(
    f_no = 1L, f_name = "gone.fcs", f_path = NA_character_, f_seed = 1L,
    fcs_colnames = "CD3", sampling = "none", n_cells = 500,
    read_options = list(), do_compensate = FALSE
  ))
})

test_that("fb_copy stops when an FCS file is missing, before writing anything", {
  src <- new_dir()
  fb <- fb_for(src, NULL, "gone.fcs")
  suppressMessages(fb <- fb_tr_update_from_panel(fb))
  suppressMessages(fb_write(fb))
  dst <- file.path(new_dir(), "copy")
  expect_error(fb_copy(src, dst), "file not found: gone.fcs")
  expect_false(dir.exists(dst))
})
