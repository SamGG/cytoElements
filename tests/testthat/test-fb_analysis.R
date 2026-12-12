# The slot analysis (R/fb_analysis.R): description, provenance, add and drop,
# and the upgrade of flowBunches saved with procs$analysis. Synthetic objects.

open_snapshot <- function(dir) {
  suppressMessages(fb_open(project_dir = dir, from = "rdata", check_fcs = FALSE))
}

# a flowBunch with cells, a reduction and a clustering (helper with_analysis)
cells_fb <- function(dir, n = 12) {
  fb <- with_analysis(make_fb(dir))
  set.seed(5)
  fb@exprs <- data.frame(
    CD3 = rnorm(n), file_no = rep(1:2, length.out = n), cell_no = seq_len(n),
    UMAP_1 = rnorm(n), UMAP_2 = rnorm(n),
    FlowSOM = rep(1:2, length.out = n)
  )
  fb
}

test_that("an empty flowBunch has empty descriptions with every column", {
  a <- fb_analysis(flowBunch())
  expect_identical(colnames(a), .analysis_columns)
  expect_equal(nrow(a), 0)
  expect_identical(flowBunch()@analysis, .analysis_empty())
  expect_identical(flowBunch()@analysis_info, .analysis_info_empty())
  expect_identical(fb_analysis_info(flowBunch()), .analysis_info_empty())
})

test_that("the description is completed and can be filtered by name", {
  fb <- with_analysis(make_fb(new_dir()))
  a <- fb_analysis(fb)
  expect_identical(colnames(a), .analysis_columns)
  expect_identical(fb_analysis(fb, "UMAP")$axis, 1:2)
  # without information: one row of NA per analysis
  info <- fb_analysis_info(fb)
  expect_identical(info$name, c("UMAP", "FlowSOM"))
  expect_identical(info$type, c("dr", "cluster"))
  expect_true(all(is.na(info$step_id)))
})

test_that("a clustering is added with its provenance", {
  fb <- cells_fb(new_dir())
  fb2 <- fb_add_clustering(
    fb, rep(0:1, 6), "Leiden", step_id = "AAAABCD", source = "computed",
    method = "leiden", params = list(k = 15L, resolution = 0.8),
    markers = c("CD3", "CD4"))
  a <- fb_analysis_info(fb2, "Leiden")
  expect_identical(a$step_id, "AAAABCD")
  expect_identical(a$source, "computed")
  expect_identical(a$method, "leiden")
  expect_identical(jsonlite::fromJSON(a$params), list(k = 15L, resolution = 0.8))
  expect_identical(a$markers, "CD3;CD4")
  expect_match(a$created_at, "^\\d{4}-\\d\\d-\\d\\dT\\d\\d:\\d\\d:\\d\\dZ$")
})

test_that("a reduction is added as two channels", {
  fb <- cells_fb(new_dir())
  xy <- cbind(seq_len(12), c(NA, Inf, 3:12))
  fb2 <- fb_add_reduction(fb, xy, "tSNE", method = "Rtsne",
                          markers = "CD3")
  expect_identical(fb2@exprs$tSNE_1, as.double(1:12))
  expect_identical(fb2@exprs$tSNE_2, c(NA, NA, as.double(3:12)))
  a <- fb_analysis(fb2, "tSNE")
  expect_identical(a$fcs_colname, c("tSNE_1", "tSNE_2"))
  expect_identical(a$type, c("dr", "dr"))
  expect_identical(a$axis, 1:2)
  info <- fb_analysis_info(fb2, "tSNE")              # one row for the two axes
  expect_equal(nrow(info), 1)
  expect_identical(info$source, "computed")
  expect_identical(info$method, "Rtsne")
  expect_error(fb_add_reduction(fb2, xy, "tSNE"), "already named")
  expect_error(fb_add_reduction(fb, xy[, 1, drop = FALSE], "x"), "two columns")
  expect_error(fb_add_reduction(fb, xy, "x", channels = c("CD3", "y")),
               "already have a channel 'CD3'")
  expect_error(fb_add_reduction(make_fb(new_dir()), xy, "x"), "no cells")
})

test_that("an analysis is dropped with its channels and labels", {
  fb <- cells_fb(new_dir())
  fb2 <- fb_drop_analysis(fb, "FlowSOM")
  expect_false("FlowSOM" %in% colnames(fb2@exprs))
  expect_identical(unique(fb_analysis(fb2)$name), "UMAP")
  expect_false("FlowSOM" %in% fb2@label$fcs_colname)
  expect_identical(fb2@analysis_info$name, "UMAP")
  fb3 <- fb_drop_analysis(fb, c("UMAP", "FlowSOM"))
  expect_identical(colnames(fb3@exprs), c("CD3", "file_no", "cell_no"))
  expect_error(fb_drop_analysis(fb, "nope"), "No analysis named: nope")
  # a matrix of cells
  fb@exprs <- as.matrix(fb@exprs)
  expect_identical(colnames(fb_drop_analysis(fb, "UMAP")@exprs),
                   c("CD3", "file_no", "cell_no", "FlowSOM"))
})

test_that("the description and its provenance read back from the json", {
  dir <- new_dir()
  fb <- fb_add_reduction(cells_fb(dir), cbind(1:12, 12:1), "PCA",
                         step_id = "AAAABCD", params = list(center = TRUE))
  fb_write(fb, write_exprs = TRUE)
  back <- open_snapshot(dir)
  expect_identical(back@analysis, fb_analysis(fb))
  expect_identical(back@analysis_info, fb_analysis_info(fb))
  expect_equal(back@exprs, fb@exprs, tolerance = 1e-6)
  file <- file.path(dir, "demo-meta.xlsx")
  sheet <- as.data.frame(readxl::read_xlsx(file, sheet = "analysis"))
  expect_identical(colnames(sheet), .analysis_columns)
  info <- as.data.frame(readxl::read_xlsx(file, sheet = "analysis_info"))
  expect_identical(colnames(info), .analysis_info_columns)
  expect_identical(info$step_id, c(NA, NA, "AAAABCD"))
})

test_that("an rds saved before the slot is read with procs$analysis moved", {
  dir <- new_dir()
  fb <- cells_fb(dir)
  old <- fb
  old@procs <- list(analysis = fb_analysis(fb)[c("fcs_colname", "name", "type",
                                                 "axis")], note = "x")
  attr(old, "analysis") <- NULL               # an object of an older version
  attr(old, "analysis_info") <- NULL
  expect_false(methods::.hasSlot(old, "analysis"))
  fb_write_meta(fb, file.path(dir, "demo-meta.xlsx"))
  saveRDS(old, file.path(dir, "demo-flowBunch.rds"))
  back <- open_snapshot(dir)
  expect_identical(back@procs, list(note = "x"))
  expect_identical(back@analysis$fcs_colname, fb_analysis(fb)$fcs_colname)
  expect_identical(back@analysis_info$name, c("UMAP", "FlowSOM"))
  expect_true(all(is.na(back@analysis_info$step_id)))
  expect_identical(back@label, fb@label)
})

test_that("a json of version 1 is read with procs$analysis moved", {
  dir <- new_dir()
  fb <- cells_fb(dir)
  fb_write(fb, write_exprs = TRUE)
  f <- file.path(dir, "demo-meta.json")
  doc <- .json_read_file(f)
  doc$version <- 1L
  doc$slots$analysis <- NULL
  doc$slots$analysis_info <- NULL
  doc$slots$procs <- .json_encode(list(
    analysis = fb_analysis(fb)[c("fcs_colname", "name", "type", "axis")]
  ), "procs")
  .json_write_file(doc, f)
  back <- open_snapshot(dir)
  expect_identical(back@analysis$name, fb_analysis(fb)$name)
  expect_null(back@procs$analysis)
  expect_equal(back@exprs, fb@exprs, tolerance = 1e-6)
})

test_that("provenance columns in the slot analysis are moved to analysis_info", {
  fb <- cells_fb(new_dir())
  wide <- fb_analysis(fb)
  wide$step_id <- c("S1", "S1", "S2")
  wide$method <- c("umap", "umap", NA)
  old <- fb
  old@analysis <- wide
  old@analysis_info <- .analysis_info_empty()
  up <- .fb_upgrade(old)
  expect_identical(colnames(up@analysis), .analysis_columns)
  expect_identical(up@analysis_info$step_id, c("S1", "S2"))
  expect_identical(up@analysis_info$method, c("umap", NA))
})
