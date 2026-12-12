# The rules applied to an edited metadata file. Synthetic objects and empty
# placeholder files only, see helper-fb.R.

# a consistent flowBunch of two files and two channels, in a temporary folder
meta_fb <- function(env = parent.frame()) {
  dir <- new_dir(env)
  files <- npath(file.path(dir, c("a.fcs", "b.fcs")))
  file.create(files)
  fb <- make_fb(dir, files = files)
  fb@pheno$file_no <- 1:2
  fb@pheno$PAR <- 2L
  fb@pheno$DATE <- c("01-JAN-2026", "02-JAN-2026")
  fb@pheno$acq_date <- c("2026-01-01", "2026-01-02")
  fb@panel$x_max <- c(NA, 8)
  fb
}

# write the (edited) tables to a metadata file and apply the rules
edit_meta <- function(fb, pheno = fb@pheno, panel = fb@panel,
                      env = parent.frame()) {
  file <- file.path(new_dir(env), "edited.xlsx")
  writexl::write_xlsx(list(pheno = pheno, panel = panel), file)
  suppressMessages(fb_meta_restore(fb, file))
}

messages_of <- function(res, level, section) {
  i <- res$issues$level == level & res$issues$section == section
  res$issues$message[i]
}

with_cells <- function(fb, transformed) {
  fb@exprs <- data.frame(CD3 = 1:4, file_no = c(1, 1, 2, 2), cell_no = 1:4)
  fb@options$transformed <- transformed
  fb
}


# ---- consistency ---------------------------------------------------------
test_that("a consistent flowBunch has no issue, edited or not", {
  fb <- meta_fb()
  expect_equal(nrow(fb_check_consistency(fb)), 0)
  res <- edit_meta(fb)
  expect_true(res$ok)
  expect_equal(nrow(res$issues), 0)
  expect_equal(nrow(res$diff_pheno$changes), 0)
})

test_that("inconsistencies are reported by section", {
  fb <- meta_fb()
  fb@pheno$file_no <- c(1, 1)
  fb@pheno$sample_id <- c("s", "s")
  fb@panel$antigen <- NULL
  fb@options$transforms <- NULL
  found <- fb_check_consistency(fb)
  expect_setequal(found$section, c("pheno", "panel", "transformation"))
  expect_equal(sum(found$level == "warning"), 1)
})

test_that("cells must belong to files and channels of the flowBunch", {
  fb <- with_cells(meta_fb(), FALSE)
  expect_equal(nrow(fb_check_consistency(fb)), 0)
  fb@exprs$file_no <- 7
  fb@exprs$CD99 <- 1
  expect_equal(sum(fb_check_consistency(fb)$section == "other"), 2)
})


# ---- pheno ---------------------------------------------------------------
test_that("sample_id and file_no come back", {
  fb <- meta_fb()
  p <- fb@pheno
  p$sample_id <- NULL
  p$file_no <- c(2, 1)
  res <- edit_meta(fb, pheno = p)
  expect_true(res$ok)
  expect_equal(res$fb@pheno$sample_id, fb@pheno$sample_id)
  expect_equal(res$fb@pheno$file_no, 1:2)
  expect_length(messages_of(res, "warning", "pheno"), 2)
  p <- fb@pheno
  p$sample_id[2] <- NA
  expect_equal(edit_meta(fb, pheno = p)$fb@pheno$sample_id, c("a", "b"))
})

test_that("a removed file is accepted, unless the flowBunch holds cells", {
  fb <- meta_fb()
  res <- edit_meta(fb, pheno = fb@pheno[2, ])
  expect_true(res$ok)
  expect_equal(res$fb@pheno$file_no, 2L)
  expect_match(messages_of(res, "warning", "pheno"), "left out")
  full <- with_cells(fb, FALSE)
  res <- edit_meta(full, pheno = full@pheno[2, ])
  expect_false(res$ok)
  expect_match(messages_of(res, "error", "pheno"), "holds cells")
  expect_length(messages_of(res, "error", "other"), 0)    # reported once
})

test_that("added or renamed files and a lost file_name are refused", {
  fb <- meta_fb()
  p <- fb@pheno
  p$file_name[1] <- "other.fcs"
  expect_false(edit_meta(fb, pheno = p)$ok)
  expect_false(edit_meta(fb, pheno = rbind(fb@pheno, fb@pheno[1, ]))$ok)
  p <- fb@pheno
  p$file_name <- NULL
  expect_false(edit_meta(fb, pheno = p)$ok)
})

test_that("other columns and sorted rows are accepted and listed", {
  fb <- meta_fb()
  p <- fb@pheno[2:1, ]
  p$batch <- c("x", "y")
  res <- edit_meta(fb, pheno = p)
  expect_true(res$ok)
  expect_equal(res$fb@pheno$file_no, 2:1)
  expect_equal(res$diff_pheno$columns_added, "batch")
})


# ---- FCS files -----------------------------------------------------------
test_that("PAR and DATE may be removed but not changed", {
  fb <- meta_fb()
  p <- fb@pheno
  p$PAR <- NULL
  p$DATE[1] <- "changed"
  res <- edit_meta(fb, pheno = p)
  expect_true(res$ok)
  expect_false("PAR" %in% colnames(res$fb@pheno))
  expect_equal(res$fb@pheno$DATE, fb@pheno$DATE)
  expect_length(messages_of(res, "warning", "FCS files"), 1)
})

test_that("TOT and acq_date can be neither removed nor changed", {
  fb <- meta_fb()
  p <- fb@pheno
  p$TOT <- c(1, 1)
  p$acq_date <- NULL
  res <- edit_meta(fb, pheno = p)
  expect_true(res$ok)
  expect_equal(res$fb@pheno$TOT, fb@pheno$TOT)
  expect_equal(res$fb@pheno$acq_date, fb@pheno$acq_date)
  expect_length(messages_of(res, "warning", "FCS files"), 2)
})

test_that("a missing FCS file is refused", {
  fb <- meta_fb()
  unlink(fb@pheno$file_name[1])
  res <- edit_meta(fb)
  expect_false(res$ok)
  expect_match(messages_of(res, "error", "FCS files"), "not found")
})


# ---- panel ---------------------------------------------------------------
test_that("channels and antigen come back", {
  fb <- meta_fb()
  res <- edit_meta(fb, panel = fb@panel[2, ])
  expect_true(res$ok)
  expect_equal(res$fb@panel$fcs_colname, c("FSC-A", "CD3"))
  p <- fb@panel
  p$antigen <- NULL
  expect_equal(edit_meta(fb, panel = p)$fb@panel$antigen, fb@panel$antigen)
})

test_that("added channels and a lost fcs_colname are refused", {
  fb <- meta_fb()
  p <- fb@panel
  p$fcs_colname[2] <- "CD4"
  expect_false(edit_meta(fb, panel = p)$ok)
  p$fcs_colname <- NULL
  expect_false(edit_meta(fb, panel = p)$ok)
})


# ---- transformations -----------------------------------------------------
test_that("transformation columns and a blank cofactor come back", {
  fb <- meta_fb()
  p <- fb@panel
  p$x_max <- NULL
  p$transf_params[!is.na(p$transf_method)] <- NA
  res <- edit_meta(fb, panel = p)
  expect_true(res$ok)
  expect_equal(res$fb@panel$x_max, c(NA, 8))
  expect_equal(res$fb@panel$transf_params[2], 5)
})

test_that("a removed method drops its function, a wrong one is refused", {
  fb <- meta_fb()
  p <- fb@panel
  p$transf_method <- NA_character_
  res <- edit_meta(fb, panel = p)
  expect_true(res$ok)
  expect_length(res$fb@options$transforms, 0)
  p <- fb@panel
  p$transf_params[2] <- -1
  res <- edit_meta(fb, panel = p)
  expect_false(res$ok)
  expect_match(messages_of(res, "error", "transformation"), "cofactor")
})

test_that("transformations are fixed once the cells are transformed", {
  fb <- with_cells(meta_fb(), TRUE)
  p <- fb@panel
  p$transf_params[2] <- 150
  p$x_max <- c(NA, 9)
  res <- edit_meta(fb, panel = p)
  expect_true(res$ok)
  expect_equal(res$fb@panel$transf_params[2], 5)
  expect_equal(res$fb@panel$x_max[2], 9)
  expect_equal(nrow(res$fb@exprs), 4)
  expect_match(messages_of(res, "warning", "transformation"), "undone")
  # not transformed cells: the cofactor may change
  free <- with_cells(meta_fb(), FALSE)
  p <- free@panel
  p$transf_params[2] <- 150
  expect_equal(edit_meta(free, panel = p)$fb@panel$transf_params[2], 150)
})


# ---- other ---------------------------------------------------------------
test_that("a missing sheet is restored, a missing file is refused", {
  fb <- meta_fb()
  file <- file.path(new_dir(), "pheno-only.xlsx")
  writexl::write_xlsx(list(pheno = fb@pheno), file)
  res <- suppressMessages(fb_meta_restore(fb, file))
  expect_true(res$ok)
  expect_match(messages_of(res, "warning", "other"), "panel")
  res <- fb_meta_restore(fb, "nowhere.xlsx")
  expect_false(res$ok)
  expect_null(res$fb)
})

test_that("an edited xlsx with the copies is restored without issue", {
  fb <- with_analysis(meta_fb())
  suppressMessages(fb_write(fb))
  r <- suppressMessages(
    fb_meta_restore(fb, fb_file_name(fb, FB_META_FMT)))
  expect_equal(readxl::excel_sheets(fb_file_name(fb, FB_META_FMT)),
               c("pheno", "panel", "dictionary", "analysis", "analysis_info"))
  expect_true(r$ok)
  expect_equal(nrow(r$issues), 0)
  expect_equal(r$fb@label, fb@label)
  expect_equal(fb_analysis(r$fb), fb_analysis(fb))
})
