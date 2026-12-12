# The flowBunch in <name>-meta.json and its cells in blocks (R/fb_cells_store.R,
# fb_write and fb_open in R/fb_io.R). Synthetic objects in temporary folders.

open_snapshot <- function(dir) {
  suppressMessages(fb_open(project_dir = dir, from = "rdata", check_fcs = FALSE))
}

# a flowBunch with cells: key, panel channels, an integer column, a reduction,
# a clustering and the code of a pheno column (written by the export)
fb_with_cells <- function(dir, n = 30) {
  fb <- with_analysis(make_fb(dir))
  fb@pheno$condition <- c("ctrl", "stim")
  set.seed(3)
  fb@exprs <- data.frame(
    `FSC-A` = runif(n, 0, 1e5), CD3 = c(NA, rnorm(n - 1)),
    file_no = rep(1:2, length.out = n), cell_no = seq_len(n) + 1e6,
    count = seq_len(n), UMAP_2 = rnorm(n), UMAP_1 = rnorm(n),
    FlowSOM = rep(c(0L, 1L, 2L), length.out = n),
    condition_no = rep(1:2, length.out = n), check.names = FALSE
  )
  fb
}

test_that("the cells are written in blocks and read back", {
  dir <- new_dir()
  fb <- fb_with_cells(dir)
  fb_write(fb, write_exprs = TRUE)
  expect_setequal(list.files(file.path(dir, "demo-cells")), c(
    "key.npy", "analysis-UMAP.npy", "analysis-FlowSOM.npy", "integers.npy",
    "channels.npy"
  ))
  back <- open_snapshot(dir)
  expect_identical(colnames(back@exprs), colnames(fb@exprs))
  expect_equal(back@exprs, fb@exprs, tolerance = 1e-6)
  for (j in c("file_no", "count", "FlowSOM", "condition_no"))
    expect_identical(back@exprs[[j]], fb@exprs[[j]])
  expect_identical(back@exprs$cell_no, fb@exprs$cell_no)   # double kept double
  expect_true(is.na(back@exprs$CD3[1]))
  # the reduction is stored by axis
  dr <- .npy_read(file.path(dir, "demo-cells", "analysis-UMAP.npy"))
  expect_equal(dr[, 1], fb@exprs$UMAP_1, tolerance = 1e-6)
})

test_that("the json lists the blocks for Python", {
  dir <- new_dir()
  fb_write(fb_with_cells(dir), write_exprs = TRUE)
  doc <- jsonlite::read_json(file.path(dir, "demo-meta.json"))
  expect_equal(doc$format, "cytoElements flowBunch")
  expect_equal(doc$cells$n, 30)
  expect_length(doc$cells$derived, 0)     # no dictionary of condition: stored
  expect_true("condition_no" %in% unlist(doc$cells$columns))
  blocks <- doc$cells$blocks
  kinds <- vapply(blocks, `[[`, "", "kind")
  expect_equal(kinds[1], "key")
  fs <- blocks[[which(vapply(blocks, `[[`, "", "name") == "FlowSOM")]]
  expect_equal(fs$dtype, "<i4")
  expect_equal(unlist(fs$shape), c(30, 1))
  expect_equal(fs$key_md5, blocks[[1]]$md5)
})

test_that("every slot but the transformations reads back as written", {
  dir <- new_dir()
  fb <- fb_with_cells(dir)
  fb@histo <- c(fb@histo, list("read_fcs", c("a", "b"), "ceil", 1000, c(5, 9),
                               NULL, "end"))
  fb@procs$note <- list(when = as.Date("2026-12-11"), k = 15L)
  fb_write(fb, write_exprs = TRUE)
  back <- open_snapshot(dir)
  for (s in c("pheno", "panel", "label", "histo", "procs", "analysis",
             "analysis_info", "input",
             "output"))
    expect_identical(methods::slot(back, s), methods::slot(fb, s), label = s)
  strip <- function(o) o[setdiff(names(o), c("transforms", "revtransforms"))]
  expect_identical(strip(back@options), strip(fb@options))
  expect_identical(.fb_last_load(back@histo), .fb_last_load(fb@histo))
})

test_that("cells loaded from FCS files read back with their history", {
  dir <- new_dir()
  fb <- load_serial(fb_two_files(dir), sampling = "ceil", n_cells = 500)
  fb_write(fb, write_exprs = TRUE)
  back <- open_snapshot(dir)
  expect_equal(back@exprs, fb@exprs, tolerance = 1e-6)
  expect_identical(back@histo, fb@histo)
  expect_identical(.fb_last_load(back@histo), .fb_last_load(fb@histo))
  expect_identical(back@options$transformed, fb@options$transformed)
})

test_that("the transformations are rebuilt from the panel", {
  dir <- new_dir()
  fb <- make_fb(dir)
  fb_write(fb)
  back <- open_snapshot(dir)
  expect_setequal(names(back@options$transforms), names(fb@options$transforms))
  v <- c(-10, 0, 3, 1000)
  for (ch in names(fb@options$transforms)) {
    expect_equal(back@options$transforms[[ch]](v),
                 fb@options$transforms[[ch]](v))
    expect_equal(back@options$revtransforms[[ch]](v),
                 fb@options$revtransforms[[ch]](v))
  }
})

test_that("matrix and data.table cells keep their class", {
  dir <- new_dir()
  fb <- make_fb(dir)
  fb@exprs <- cbind(`FSC-A` = c(1.5, 2), CD3 = c(3, 4))
  fb_write(fb, write_exprs = TRUE)
  expect_identical(open_snapshot(dir)@exprs, fb@exprs)
  fb@exprs <- data.table::data.table(CD3 = c(3, 4), file_no = 1:2)
  fb_write(fb, write_exprs = TRUE)
  expect_true(data.table::is.data.table(open_snapshot(dir)@exprs))
})

test_that("without cells, no block folder; stale blocks are removed", {
  dir <- new_dir()
  fb <- fb_with_cells(dir)
  fb_write(fb, write_exprs = TRUE)
  fb@analysis <- fb_analysis(fb, "UMAP")
  fb@exprs$FlowSOM <- NULL
  fb_write(fb, write_exprs = TRUE)
  blocks <- file.path(dir, "demo-cells")
  expect_false(file.exists(file.path(blocks, "analysis-FlowSOM.npy")))
  expect_null(open_snapshot(dir)@exprs$FlowSOM)
  fb_write(fb)                                   # without the cells
  expect_false(dir.exists(file.path(dir, "demo-cells")))
  expect_null(open_snapshot(dir)@exprs)
})

test_that("a changed, truncated or missing block is refused", {
  dir <- new_dir()
  fb_write(fb_with_cells(dir), write_exprs = TRUE)
  f <- file.path(dir, "demo-cells", "channels.npy")
  bytes <- readBin(f, "raw", file.size(f))
  writeBin(bytes[-length(bytes)], f)
  expect_error(open_snapshot(dir), "does not match the metadata")
  unlink(f)
  expect_error(open_snapshot(dir), "missing")
})

test_that("cells that cannot be saved stop before anything is written", {
  dir <- new_dir()
  fb <- fb_with_cells(dir)
  fb@exprs$file_no[2] <- NA
  expect_error(fb_write(fb, write_exprs = TRUE), "file_no .*whole numbers")
  fb <- fb_with_cells(dir)
  fb@exprs$sample <- "x"
  expect_error(fb_write(fb, write_exprs = TRUE), "Only numbers")
  fb <- make_fb(dir)
  fb@procs$f <- mean
  expect_error(fb_write(fb), "procs\\$f: a function")
  expect_length(list.files(dir), 0)
})

test_that("an older rds snapshot is read, and replaced by the next write", {
  dir <- new_dir()
  fb <- with_analysis(make_fb(dir))
  fb_write_meta(fb, file.path(dir, "demo-meta.xlsx"))
  saveRDS(fb, file.path(dir, "demo-flowBunch.rds"))
  back <- open_snapshot(dir)
  expect_identical(back@label, fb@label)
  fb_write(back)
  expect_false(file.exists(file.path(dir, "demo-flowBunch.rds")))
  expect_true(file.exists(file.path(dir, "demo-meta.json")))
  expect_identical(open_snapshot(dir)@label, fb@label)
})

test_that("the json is read rather than an rds beside it", {
  dir <- new_dir()
  fb <- make_fb(dir)
  fb_write(fb)
  other <- fb
  other@pheno$TOT <- c(1L, 2L)
  saveRDS(other, file.path(dir, "demo-flowBunch.rds"))
  expect_equal(open_snapshot(dir)@pheno$TOT, c(10L, 20L))
})

test_that("an xlsx edited after the write gives a warning", {
  dir <- new_dir()
  fb <- make_fb(dir)
  fb_write(fb)
  expect_no_warning(open_snapshot(dir))
  edited <- fb
  edited@pheno$TOT <- c(1L, 2L)
  fb_write_meta(edited, file.path(dir, "demo-meta.xlsx"), backup = FALSE)
  expect_warning(back <- open_snapshot(dir), "changed after the flowBunch")
  expect_equal(back@pheno$TOT, c(10L, 20L))      # the json is the flowBunch
})

test_that("a json written by a newer version is refused", {
  dir <- new_dir()
  fb_write(make_fb(dir))
  f <- file.path(dir, "demo-meta.json")
  doc <- jsonlite::read_json(f)
  doc$version <- 99L
  jsonlite::write_json(doc, f, auto_unbox = TRUE, null = "null")
  expect_error(open_snapshot(dir), "newer cytoElements")
})

# fb_with_cells, with the file numbers in pheno and the dictionary of condition
# (as fb_export_fcs leaves them)
fb_with_codes <- function(dir) {
  fb <- fb_with_cells(dir)
  fb@pheno$file_no <- 1:2
  fb@label <- rbind(fb@label, data.frame(
    pheno_col = "condition", fcs_colname = "condition_no", level = 1:2,
    label = c("ctrl", "stim"), stringsAsFactors = FALSE
  ))
  fb
}

test_that("the code of a pheno column is derived when exact, and rebuilt", {
  dir <- new_dir()
  fb <- fb_with_codes(dir)
  fb_write(fb, write_exprs = TRUE)
  doc <- jsonlite::read_json(file.path(dir, "demo-meta.json"))
  expect_length(doc$cells$derived, 1)
  d <- doc$cells$derived[[1]]
  expect_equal(d$column, "condition_no")
  expect_equal(d$pheno_col, "condition")
  expect_equal(unlist(d$file_no), 1:2)
  expect_equal(unlist(d$codes), 1:2)
  stored <- unlist(lapply(doc$cells$blocks, function(b) unlist(b$columns)))
  expect_false("condition_no" %in% stored)
  back <- open_snapshot(dir)
  expect_identical(colnames(back@exprs), colnames(fb@exprs))
  expect_identical(back@exprs$condition_no, fb@exprs$condition_no)
  # the pheno edited after the write does not change the codes read back
  fb2 <- back
  fb2@pheno$condition <- c("stim", "ctrl")
  fb_write(fb2, write_exprs = TRUE)              # no longer derivable: stored
  doc <- jsonlite::read_json(file.path(dir, "demo-meta.json"))
  expect_length(doc$cells$derived, 0)
  expect_identical(open_snapshot(dir)@exprs$condition_no,
                   fb@exprs$condition_no)
})

test_that("a column that is not exactly a code is stored", {
  dir <- new_dir()
  fb <- fb_with_codes(dir)
  fb@exprs$condition_no[1] <- 2L                 # differs from its file
  fb_write(fb, write_exprs = TRUE)
  doc <- jsonlite::read_json(file.path(dir, "demo-meta.json"))
  expect_length(doc$cells$derived, 0)
  expect_identical(open_snapshot(dir)@exprs$condition_no,
                   fb@exprs$condition_no)
  # a value without level in the dictionary
  fb <- fb_with_codes(dir)
  fb@pheno$condition[2] <- "other"
  fb_write(fb, write_exprs = TRUE)
  doc <- jsonlite::read_json(file.path(dir, "demo-meta.json"))
  expect_length(doc$cells$derived, 0)
  # a channel cluster_no beside a pheno column cluster, not in the dictionary
  fb <- fb_with_codes(dir)
  fb@pheno$cluster <- c("x", "y")
  fb@exprs$cluster_no <- rep(5L, 30)
  fb_write(fb, write_exprs = TRUE)
  expect_identical(open_snapshot(dir)@exprs$cluster_no, rep(5L, 30))
})

test_that("a pheno column ending in _no keeps its name as code", {
  dir <- new_dir()
  fb <- fb_with_codes(dir)
  fb@pheno$patient_no <- c("P1", "P2")
  fb@label <- rbind(fb@label, data.frame(
    pheno_col = "patient_no", fcs_colname = "patient_no", level = 1:2,
    label = c("P1", "P2"), stringsAsFactors = FALSE
  ))
  fb@exprs$patient_no <- as.double(fb@exprs$file_no)   # a double column
  fb_write(fb, write_exprs = TRUE)
  doc <- jsonlite::read_json(file.path(dir, "demo-meta.json"))
  expect_setequal(vapply(doc$cells$derived, `[[`, "", "column"),
                  c("condition_no", "patient_no"))
  back <- open_snapshot(dir)
  expect_identical(colnames(back@exprs), colnames(fb@exprs))
  expect_identical(back@exprs$patient_no, fb@exprs$patient_no)
})
