# fb_as_fcd: synthetic flowBunch only (see helper-cells.R), no file and no
# cyCONDOR needed.

test_that("the object has the layout of cyCONDOR::prep_fcd", {
  fb <- sce_fb()
  fcd <- fb_as_fcd(fb, verbose = FALSE)
  expect_s3_class(fcd, "flow_cytometry_dataframe")
  expect_equal(names(fcd), c("expr", "anno", "extras"))
  expr <- fcd$expr$orig
  anno <- fcd$anno$cell_anno
  expect_s3_class(expr, "data.frame")
  expect_equal(colnames(expr), c("CD3", "CD4", "CD8"))   # no scatter
  expect_equal(dim(expr), c(12L, 3L))
  expect_identical(rownames(expr), rownames(anno))
  expect_equal(rownames(expr)[c(1, 5, 8)], c("sA_1", "sB_1", "sC_1"))
  expect_false(anyDuplicated(rownames(expr)) > 0)
  raw <- raw_of(fb)
  expect_equal(expr$CD3, asinh(raw$`B1-A` / 5), ignore_attr = TRUE)
  expect_equal(expr$CD8, asinh(raw$`B3-A` / 150), ignore_attr = TRUE)
  expect_s3_class(anno$expfcs_filename, "factor")
  expect_equal(levels(anno$expfcs_filename), c("a.fcs", "b.fcs", "c.fcs"))
  expect_equal(colnames(anno), c("expfcs_filename", "sample_ID", "condition",
                                 "group", "file_no", "cell_no"))
  expect_equal(anno$group, anno$condition)
  expect_equal(as.character(anno$sample_ID[c(1, 5, 8)]), c("sA", "sB", "sC"))
  expect_equal(anno$cell_no, raw$cell_no)
})

test_that("cells transformed at loading are used as they are", {
  fb <- sce_fb(transformed = TRUE)
  fcd <- fb_as_fcd(fb, markers = c("CD3", "CD8"), verbose = FALSE)
  expect_equal(fcd$expr$orig$CD8, fb@exprs$`B3-A`, ignore_attr = TRUE)
})

test_that("the markers are chosen as in fb_as_sce", {
  fb <- sce_fb()
  cols <- function(...) {
    colnames(fb_as_fcd(fb, ..., verbose = FALSE)$expr$orig)
  }
  expect_equal(cols(markers = c("CD8", "CD3")), c("CD3", "CD8"))
  expect_equal(cols(marker_col = "is_type"), c("CD3", "CD4"))
  expect_equal(
    colnames(fb_as_fcd(fb, markers = "CD3", marker_names = "fcs_colname",
                       verbose = FALSE)$expr$orig),
    "B1-A")
  expect_error(fb_as_fcd(fb, markers = "CD99"), "not in the panel")
})

test_that("scatter channels: dropped, kept as they are, or rescaled", {
  fb <- sce_fb()
  raw <- raw_of(fb)
  kept <- fb_as_fcd(fb, scatter = "keep", verbose = FALSE)$expr$orig
  expect_equal(colnames(kept), c("FSC-A", "CD3", "CD4", "CD8"))
  expect_equal(kept$`FSC-A`, raw$`FSC-A`, ignore_attr = TRUE)
  scaled <- fb_as_fcd(fb, scatter = "scale", verbose = FALSE)$expr$orig
  markers <- unlist(scaled[, c("CD3", "CD4", "CD8")], use.names = FALSE)
  expect_equal(unname(quantile(scaled$`FSC-A`, 0.005)), 0)
  expect_equal(unname(quantile(scaled$`FSC-A`, 0.995)),
               unname(quantile(markers, 0.995)))
  expect_equal(scaled$CD3, kept$CD3)
  # a scatter channel given as a marker is kept whatever scatter says
  expect_equal(colnames(fb_as_fcd(fb, markers = c("FSC-A", "CD3"),
                                  verbose = FALSE)$expr$orig),
               c("FSC-A", "CD3"))
  # no warning for a linear scatter channel
  expect_no_warning(fb_as_fcd(fb, scatter = "keep", verbose = FALSE))
})

test_that("a marker without transformation is reported", {
  fb <- sce_fb()
  fb@panel$transf_method[4] <- NA
  fb@options$transforms[["B3-A"]] <- NULL
  fb@options$revtransforms[["B3-A"]] <- NULL
  expect_warning(fcd <- fb_as_fcd(fb, verbose = FALSE), "linear scale.*B3-A")
  expect_equal(fcd$expr$orig$CD8, raw_of(fb)$`B3-A`, ignore_attr = TRUE)
})

test_that("design columns, patient and group", {
  fb <- sce_fb()
  fcd <- fb_as_fcd(fb, patient_col = "batch", design_cols = "batch",
                   verbose = FALSE)
  anno <- fcd$anno$cell_anno
  expect_true(all(c("patient_id", "batch") %in% colnames(anno)))
  expect_equal(levels(anno$batch), c("2", "1"))       # order of the pheno table
  expect_equal(levels(anno$sample_ID), c("sA", "sB", "sC"))
  no_cond <- fb_as_fcd(fb, condition_col = NULL, verbose = FALSE)$anno$cell_anno
  expect_false(any(c("condition", "group") %in% colnames(no_cond)))
  expect_error(fb_as_fcd(fb, design_cols = "condition"), "given twice")
  # a file without cells does not leave a level, nor a count
  fb@exprs <- fb@exprs[fb@exprs$file_no != 2, ]
  fcd2 <- fb_as_fcd(fb, verbose = TRUE) |> suppressMessages()
  expect_equal(levels(fcd2$anno$cell_anno$expfcs_filename), c("a.fcs", "c.fcs"))
  expect_message(fb_as_fcd(fb), "2 files")
})

test_that("files with the same name in different folders are refused", {
  fb <- sce_fb()
  fb@pheno$file_name <- c("x/a.fcs", "y/a.fcs", "c.fcs")
  expect_error(fb_as_fcd(fb), "same name.*a.fcs")
  # the folder does not matter otherwise
  fb@pheno$file_name <- c("x/a.fcs", "x/b.fcs", "y/c.fcs")
  fcd <- fb_as_fcd(fb, verbose = FALSE)
  expect_equal(levels(fcd$anno$cell_anno$expfcs_filename),
               c("a.fcs", "b.fcs", "c.fcs"))
  expect_true(is.na(fcd$extras$prep_param$data_path))
})

test_that("the provenance has the fields of prep_fcd and the loading options", {
  fb <- sce_fb()
  fb@histo <- c(fb@histo, list(
    "read_fcs", c("sA", "sB", "sC"), "random", 100, c(11, 12, 13), "B1-A"))
  pp <- fb_as_fcd(fb, verbose = FALSE)$extras$prep_param
  expect_true(all(c("prep_function", "data_path", "max_cell", "anno_table",
                    "filename_col", "transformation", "remove_param", "seed",
                    "version") %in% names(pp)))
  expect_equal(pp$prep_function, "fb_as_fcd")
  expect_equal(pp$max_cell, 100)
  expect_equal(pp$sampling, "random")
  expect_equal(pp$file_seeds, c(11, 12, 13))
  expect_equal(pp$remove_param, "FSC-A")
  expect_equal(pp$channel_map$marker, c("CD3", "CD4", "CD8"))
  expect_equal(pp$transform_table$method, rep("asinh", 3))
  expect_equal(pp$data_path, ".")
  # the last loading counts
  fb@histo <- c(fb@histo,
                list("read_fcs_parallel", "sA", "counts", NA, 1, "B1-A"))
  pp <- fb_as_fcd(fb, verbose = FALSE)$extras$prep_param
  expect_equal(pp$sampling, "counts")
  # no loading in the history
  fb@histo <- list("Initialized")
  pp <- fb_as_fcd(fb, verbose = FALSE)$extras$prep_param
  expect_true(is.na(pp$max_cell))
})

test_that("bad input is reported", {
  fb <- sce_fb()
  fb@exprs <- NULL
  expect_error(fb_as_fcd(fb), "No cells")
  fb <- sce_fb()
  fb@options$transforms <- NULL
  expect_error(fb_as_fcd(fb), "no transformations")
  fb <- sce_fb()
  fb@pheno$sample_id[2] <- "sA"
  expect_error(fb_as_fcd(fb), "one file")
  expect_error(fb_as_fcd("x"), "flowBunch")
})
