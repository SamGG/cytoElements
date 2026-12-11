# Tests for the storage of a flowBunch (R/fb_io.R). Helpers: helper-fb.R.

# the placeholder files of these tests do not exist: no warning wanted
open_fb <- function(...) fb_open(..., check_fcs = FALSE)

# ---- layout -----------------------------------------------------------------

test_that("the files sit directly in the folder, without a name subfolder", {
  dir <- new_dir()
  fb <- make_fb(dir)
  written <- fb_write(fb)
  expect_setequal(
    list.files(dir),
    c("demo-meta.xlsx", "demo-meta.json")
  )
  expect_named(written, c("meta", "snapshot"))
  expect_equal(npath(unname(written)), npath(file.path(
    dir, c("demo-meta.xlsx", "demo-meta.json")
  )))
  expect_equal(fb_file_path(fb), dir)
  expect_equal(fb_file_path(fb, "fcs"), file.path(dir, "fcs"))
  expect_equal(fb_file_name(fb, "%s-meta.xlsx"), file.path(dir, "demo-meta.xlsx"))
  expect_error(fb_file_path(make_fb(file.path(dir, "missing"))))
})

test_that("a flowBunch is read back from the xlsx and from the snapshot", {
  dir <- new_dir()
  fb_write(make_fb(dir))
  from_xlsx <- open_fb("demo", dir)
  expect_s4_class(from_xlsx, "flowBunch")
  expect_equal(from_xlsx@pheno$sample_id, c("a", "b"))
  expect_equal(from_xlsx@panel$antigen, c("FSC-A", "CD3"))
  expect_equal(from_xlsx@storage$dirn, npath(dir))
  expect_equal(from_xlsx@input$dirn, npath(dir))
  from_rds <- open_fb("demo", dir, from = "rdata")
  expect_s4_class(from_rds, "flowBunch")
  expect_equal(from_rds@pheno$sample_id, c("a", "b"))
  expect_equal(from_rds@storage$basen, "demo")
})

test_that("the snapshot of a moved folder takes the new location", {
  dir <- new_dir()
  fb_write(make_fb(dir))
  moved <- new_dir()
  file.copy(list.files(dir, full.names = TRUE), moved)
  fb <- open_fb("demo", moved, from = "rdata")
  expect_equal(fb@storage$dirn, npath(moved))
  expect_equal(fb_file_path(fb), npath(moved))
})

test_that("the name is found when the folder holds one flowBunch only", {
  dir <- new_dir()
  fb_write(make_fb(dir))
  expect_equal(open_fb(project_dir = dir)@storage$basen, "demo")
  fb_write(make_fb(dir, name = "other"))
  expect_error(open_fb(project_dir = dir), "demo, other")
  expect_equal(open_fb("other", dir)@storage$basen, "other")
  expect_error(open_fb("nope", dir), "No flowBunch 'nope'")
  expect_error(open_fb(project_dir = new_dir()), "No flowBunch found")
})

test_that("Excel lock files and temporary files are not flowBunches", {
  dir <- new_dir()
  fb_write(make_fb(dir))
  file.create(file.path(dir, c("~$demo-meta.xlsx", ".fb-meta-1234.xlsx")))
  expect_equal(fb_find_names(dir), "demo")
})

# ---- older layout --------------------------------------------------------------

test_that("the older layout (name subfolder, RData) is still read", {
  parent <- new_dir()
  older <- file.path(parent, "demo")
  dir.create(older)
  fb <- make_fb(older)
  fb_write_meta(fb, file.path(older, "demo-meta.xlsx"))
  save(fb, file = file.path(older, "demo-fcsBunch.RData"))
  # by the parent folder and the name
  a <- open_fb("demo", parent)
  expect_equal(a@storage$dirn, npath(older))
  expect_equal(a@pheno$sample_id, c("a", "b"))
  b <- open_fb("demo", parent, from = "rdata")
  expect_equal(b@pheno$sample_id, c("a", "b"))
  expect_equal(b@storage$dirn, npath(older))
  # by the folder itself
  expect_equal(open_fb(project_dir = older)@storage$basen, "demo")
  # writing again upgrades the folder in place
  fb_write(b)
  expect_true(file.exists(file.path(older, "demo-meta.json")))
})

# ---- overwrite and backups -------------------------------------------------------

test_that("overwrite = FALSE leaves the files alone and says so", {
  dir <- new_dir()
  fb <- make_fb(dir)
  fb_write(fb)
  fb@pheno$TOT <- c(1L, 2L)
  expect_message(res <- fb_write(fb, overwrite = FALSE), "not overwritten")
  expect_null(res)
  expect_equal(open_fb("demo", dir)@pheno$TOT, c(10L, 20L))
  fb_write(fb)
  expect_equal(open_fb("demo", dir)@pheno$TOT, c(1L, 2L))
})

test_that("each write backs up the previous xlsx, even in the same second", {
  dir <- new_dir()
  withr::local_options(cytoElements.backups = 50)
  fb <- make_fb(dir)
  for (i in 1:5) fb_write(fb)
  backups <- list.files(file.path(dir, "backup"))
  # the first write had nothing to back up; the xlsx and the json each
  expect_length(backups, 8)
  expect_length(unique(backups), 8)
  expect_true(all(startsWith(backups, "demo-meta-")))
  expect_equal(sum(endsWith(backups, ".xlsx")), 4)
  expect_equal(sum(endsWith(backups, ".json")), 4)
})

test_that("only the last backups are kept", {
  dir <- new_dir()
  withr::local_options(cytoElements.backups = 3)
  fb <- make_fb(dir)
  for (i in 1:8) fb_write(fb)
  backups <- list.files(file.path(dir, "backup"))
  expect_equal(sum(endsWith(backups, ".xlsx")), 3)   # kept for each file
  expect_equal(sum(endsWith(backups, ".json")), 3)
})

test_that("backups can be switched off", {
  dir <- new_dir()
  fb <- make_fb(dir)
  withr::local_options(cytoElements.backups = 0)
  fb_write(fb)
  fb_write(fb)
  expect_false(dir.exists(file.path(dir, "backup")))
  fb_write_meta(fb, file.path(dir, "demo-meta.xlsx"), backup = FALSE)
  expect_false(dir.exists(file.path(dir, "backup")))
})

test_that("a file held open (Excel) stops the write and stays untouched", {
  skip_if_not(.Platform$OS.type == "windows")
  dir <- new_dir()
  fb <- make_fb(dir)
  fb_write(fb)
  meta <- file.path(dir, "demo-meta.xlsx")
  before <- unname(tools::md5sum(meta))
  con <- file(meta, "rb")
  withr::defer(close(con))
  fb@pheno$TOT <- c(1L, 2L)
  expect_error(fb_write(fb), "Cannot write")
  close(con)
  withr::deferred_clear()
  expect_equal(unname(tools::md5sum(meta)), before)
  expect_length(list.files(dir, all.files = TRUE, pattern = "^\\.fb-"), 0)
})

# ---- copy ------------------------------------------------------------------------

test_that("a copy keeps working with file names relative to its folder", {
  fcs_dir <- new_dir()
  files <- file.path(fcs_dir, c("a.fcs", "b.fcs"))
  file.create(files)
  src <- new_dir()
  fb_write(make_fb(src, files = files))
  dst <- file.path(new_dir(), "copy")
  fb_copy(src, dst)
  expect_true(file.exists(file.path(dst, "demo-meta.xlsx")))
  expect_true(file.exists(file.path(dst, "demo-meta.json")))
  copy <- open_fb(project_dir = dst)
  expect_false(any(grepl("^([A-Za-z]:|/)", copy@pheno$file_name)))
  expect_equal(
    npath(file.path(dst, copy@pheno$file_name)),
    npath(files)
  )
})

# ---- sheets that copy the dictionary and the analysis ------------------------

test_that("the xlsx has the pheno and panel sheets only, without dictionary", {
  dir <- new_dir()
  fb_write(make_fb(dir))
  expect_equal(
    readxl::excel_sheets(file.path(dir, "demo-meta.xlsx")),
    c("pheno", "panel")
  )
})

test_that("the dictionary and the analysis are copied to their sheets", {
  dir <- new_dir()
  fb <- with_analysis(make_fb(dir))
  fb_write(fb)
  file <- file.path(dir, "demo-meta.xlsx")
  expect_equal(
    readxl::excel_sheets(file), c("pheno", "panel", "dictionary", "analysis")
  )
  dictionary <- as.data.frame(readxl::read_xlsx(file, sheet = "dictionary"))
  expect_equal(colnames(dictionary), c("pheno_col", "fcs_colname", "level", "label"))
  expect_equal(dictionary$label, fb@label$label)
  expect_equal(dictionary$pheno_col, fb@label$pheno_col)
  analysis <- as.data.frame(readxl::read_xlsx(file, sheet = "analysis"))
  expect_equal(colnames(analysis), c("fcs_colname", "name", "type", "axis"))
  expect_equal(analysis$fcs_colname, fb@procs$analysis$fcs_colname)
  expect_equal(analysis$type, c("dr", "dr", "cluster"))
  expect_equal(analysis$axis, c(1, 2, NA))
})

test_that("an annotation without name leaves its cell empty in the dictionary", {
  dir <- new_dir()
  fb <- with_analysis(make_fb(dir))
  fb@label <- data.frame(
    pheno_col = NA_character_, fcs_colname = "FlowSOM", level = 1:2,
    label = c("T cells", "B cells"), stringsAsFactors = FALSE
  )
  fb_write(fb)
  dictionary <- as.data.frame(readxl::read_xlsx(
    file.path(dir, "demo-meta.xlsx"), sheet = "dictionary"))
  expect_true(all(is.na(dictionary$pheno_col)))
  expect_equal(dictionary$level, 1:2)
})

test_that("the copies are never read back, and are rewritten at each write", {
  dir <- new_dir()
  fb <- with_analysis(make_fb(dir))
  fb_write(fb)
  file <- file.path(dir, "demo-meta.xlsx")
  back <- open_fb("demo", dir)
  expect_equal(back@pheno$sample_id, c("a", "b"))
  expect_null(back@label)                    # not read from the xlsx
  expect_null(back@procs$analysis)
  fb_write(back)                             # a read-back flowBunch, no analysis
  expect_equal(readxl::excel_sheets(file), c("pheno", "panel"))
})

test_that("the dictionary and analysis of the snapshot are kept", {
  dir <- new_dir()
  fb <- with_analysis(make_fb(dir))
  fb_write(fb)
  # the snapshot written before the second write is still the source
  back <- open_fb("demo", dir, from = "rdata")
  expect_equal(back@label, fb@label)
  expect_equal(back@procs$analysis, fb@procs$analysis)
})
