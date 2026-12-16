# The cytometer model ($CYT) recorded at the creation of a flowBunch, and the
# keywords $CYT / $TIMESTEP written by fb_export_fcs. Synthetic FCS files and a
# mocked scan, in temporary folders.

scan_with <- function(cyt) {
  n <- length(cyt)
  scan <- data.frame(
    file_fullname = sprintf("C:/data/x/f%d.fcs", seq_len(n)),
    TOT = "10", PAR = "2", CYT = cyt, DATE = "01-JAN-2025",
    BTIM = "10:00:00", ETIM = "10:05:00",
    P01N = "FSC-A", P01S = NA_character_, P02N = "CD3", P02S = "CD3",
    stringsAsFactors = FALSE
  )
  attr(scan, "is_compliant") <- TRUE
  scan
}

init_with <- function(cyt) {
  scan <- scan_with(cyt)
  testthat::local_mocked_bindings(fb_scan_files = function(...) scan)
  fb_init_from_files(flowBunch(), dirname = "C:/data/x", verbose = 0)
}

test_that("the model shared by all the files is recorded, not in pheno", {
  fb <- suppressMessages(init_with(c("Aurora", "Aurora")))
  expect_identical(fb@input$cytometer_model, "Aurora")
  expect_identical(fb_cytometer_model(fb), "Aurora")
  expect_false("CYT" %in% colnames(fb@pheno))
})

test_that("several models, or files without one, record none", {
  expect_message(fb <- init_with(c("Aurora", "Fortessa", "Aurora")),
                 "several cytometers: Aurora \\(2 files\\), Fortessa \\(1 file\\)")
  expect_true(is.na(fb_cytometer_model(fb)))
  expect_message(fb <- init_with(c("Aurora", NA)), "\\(none\\) \\(1 file\\)")
  expect_true(is.na(fb_cytometer_model(fb)))
  fb <- suppressMessages(init_with(c(NA, " ")))
  expect_true(is.na(fb_cytometer_model(fb)))
  # an older flowBunch, or one made from a CSV file
  expect_true(is.na(fb_cytometer_model(flowBunch())))
})

# four FCS files of 500 events with their keywords; CD3 = row of the event
cyt_files <- function(dir, timesteps = c("0.01", "0.02", "0.01", "0.05")) {
  paths <- file.path(dir, paste0("f", 1:4, ".fcs"))
  for (k in seq_along(paths)) {
    m <- cbind(`FSC-A` = runif(500), CD3 = seq_len(500), Time = seq_len(500))
    ff <- flowCore::flowFrame(m)
    flowCore::keyword(ff) <- list(`$CYT` = "Aurora", `$TIMESTEP` = timesteps[k])
    flowCore::write.FCS(ff, paths[k])
  }
  npath(paths)
}

cyt_fb <- function(env = parent.frame()) {
  dir <- new_dir(env)
  fb <- fb_for(dir, dir, cyt_files(dir))
  fb@panel <- data.frame(fcs_colname = c("FSC-A", "CD3", "Time"),
                         antigen = c("FSC-A", "CD3", "Time"))
  fb@pheno$sample_id <- paste0("s", 1:4)
  fb@pheno$batch <- c("b1", "b1", "b2", "b2")
  fb@pheno$plan <- c(50L, 60L, 70L, 80L)
  fb@options$do_compensate <- FALSE
  fb@storage$basen <- "demo"
  fb@input$cytometer_model <- "Aurora"
  list(fb = fb, out = file.path(dir, "out"))
}

keywords_of <- function(files) {
  lapply(stats::setNames(files, basename(files)), function(f) {
    flowCore::keyword(flowCore::read.FCS(f, transformation = FALSE))
  })
}

export_cyt <- function(x, ...) {
  suppressMessages(fb_export_fcs(x$fb, "plan", x$out, seed = 3L, verbose = 0,
                                 annotate = character(0), ...))
}

test_that("one file per FCS file keeps its time step and the model", {
  x <- cyt_fb()
  res <- export_cyt(x, by = "file")
  kw <- keywords_of(res$files)
  expect_identical(unname(vapply(kw, function(k) k[["$TIMESTEP"]], "")),
                   c("0.01", "0.02", "0.01", "0.05"))
  expect_true(all(vapply(kw, function(k) identical(k[["$CYT"]], "Aurora"),
                         logical(1))))
})

test_that("grouped files get the model only; no model, no $CYT", {
  x <- cyt_fb()
  kw <- keywords_of(export_cyt(x, by = "batch")$files)
  expect_true(all(vapply(kw, function(k) identical(k[["$CYT"]], "Aurora"),
                         logical(1))))
  expect_true(all(vapply(kw, function(k) is.null(k[["$TIMESTEP"]]),
                         logical(1))))
  x <- cyt_fb()
  x$fb@input$cytometer_model <- NA_character_
  kw <- keywords_of(export_cyt(x, by = "all")$files)
  expect_null(kw[[1]][["$CYT"]])
})
