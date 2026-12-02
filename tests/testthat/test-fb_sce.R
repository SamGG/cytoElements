# fb_as_sce / sce_as_fb: synthetic flowBunch only, no file.

# 3 files (4, 3 and 5 cells), a scatter channel and three markers
sce_fb <- function(transformed = FALSE, extra_panel = NULL) {
  fb <- flowBunch()
  fb@pheno <- data.frame(
    file_no = 1:3, file_name = c("a.fcs", "b.fcs", "c.fcs"),
    sample_id = c("sA", "sB", "sC"),
    condition = c("ctrl", "treated", "ctrl"),
    batch = c(2, 1, 2), stringsAsFactors = FALSE
  )
  fb@panel <- data.frame(
    fcs_colname = c("FSC-A", "B1-A", "B2-A", "B3-A"),
    antigen = c("FSC-A", "CD3", "CD4", "CD8"), guess_antigen = NA,
    transf_method = c(NA, "asinh", "asinh", "asinh"),
    transf_params = c(NA, 5, 5, 150),
    is_type = c(NA, "1", "1", NA), stringsAsFactors = FALSE
  )
  if (!is.null(extra_panel)) fb@panel <- cbind(fb@panel, extra_panel)
  fb <- fb_tr_update_from_panel(fb)
  set.seed(1)
  n <- c(4, 3, 5)
  raw <- data.frame(
    `FSC-A` = runif(sum(n), 1e4, 2e5), `B1-A` = rexp(sum(n), 0.01),
    `B2-A` = rexp(sum(n), 0.02), `B3-A` = rexp(sum(n), 0.005),
    file_no = rep(1:3, n), cell_no = unlist(lapply(n, seq_len)),
    check.names = FALSE
  )
  fb@exprs <- if (transformed) .fb_apply_funs(raw, fb@options$transforms) else raw
  fb@options$transformed <- transformed
  attr(fb, "raw") <- raw
  fb
}

raw_of <- function(fb) attr(fb, "raw")

test_that("the layout is the one of CATALYST::prepData", {
  skip_if_not_installed("SingleCellExperiment")
  fb <- sce_fb()
  sce <- fb_as_sce(fb, markers = c("CD3", "CD4"))
  expect_equal(dim(sce), c(2L, 12L))
  expect_equal(rownames(sce), c("CD3", "CD4"))
  expect_equal(SummarizedExperiment::assayNames(sce), c("counts", "exprs"))
  rd <- SummarizedExperiment::rowData(sce)
  expect_equal(rd$channel_name, c("B1-A", "B2-A"))
  expect_equal(rd$marker_name, c("CD3", "CD4"))
  expect_s3_class(rd$marker_class, "factor")
  expect_equal(levels(rd$marker_class), c("type", "state", "none"))
  expect_equal(as.character(rd$marker_class), c("type", "type"))
  expect_equal(colnames(sce)[1:2], c("sA_1", "sA_2"))
  cd <- SummarizedExperiment::colData(sce)
  expect_equal(levels(cd$sample_id), c("sA", "sB", "sC"))
  expect_equal(levels(cd$condition), c("ctrl", "treated"))
  expect_equal(as.character(cd$patient_id), as.character(cd$sample_id))
  expect_equal(cd$cell_no, raw_of(fb)$cell_no)
  expect_equal(cd$file_no, raw_of(fb)$file_no)
})

test_that("counts are the cells as loaded and exprs are transformed", {
  skip_if_not_installed("SingleCellExperiment")
  fb <- sce_fb(transformed = FALSE)
  sce <- fb_as_sce(fb, markers = c("CD3", "CD8"))
  raw <- raw_of(fb)
  counts <- SummarizedExperiment::assay(sce, "counts")
  exprs <- SummarizedExperiment::assay(sce, "exprs")
  expect_equal(unname(counts["CD3", ]), raw$`B1-A`)
  expect_equal(unname(exprs["CD3", ]), asinh(raw$`B1-A` / 5))
  expect_equal(unname(exprs["CD8", ]), asinh(raw$`B3-A` / 150))
})

test_that("counts are recovered from cells transformed at loading", {
  skip_if_not_installed("SingleCellExperiment")
  fb <- sce_fb(transformed = TRUE)
  sce <- fb_as_sce(fb, markers = c("CD3", "CD8"))
  raw <- raw_of(fb)
  counts <- SummarizedExperiment::assay(sce, "counts")
  exprs <- SummarizedExperiment::assay(sce, "exprs")
  expect_equal(unname(counts["CD3", ]), raw$`B1-A`)
  expect_equal(unname(counts["CD8", ]), raw$`B3-A`)
  expect_equal(unname(exprs["CD8", ]), fb@exprs$`B3-A`)
  # no reverse functions: a warning and no counts
  fb@options$revtransforms <- NULL
  expect_warning(sce2 <- fb_as_sce(fb, markers = "CD3"), "counts")
  expect_equal(SummarizedExperiment::assayNames(sce2), "exprs")
  # counts = FALSE: no warning, no counts
  expect_equal(
    SummarizedExperiment::assayNames(fb_as_sce(fb, markers = "CD3", counts = FALSE)),
    "exprs")
})

test_that("the markers are given by name, by a panel column, or guessed", {
  skip_if_not_installed("SingleCellExperiment")
  fb <- sce_fb()
  # by antigen or by channel
  expect_equal(rownames(fb_as_sce(fb, markers = c("CD8", "B1-A"))), c("CD3", "CD8"))
  # a mark in a column: the type markers
  expect_equal(rownames(fb_as_sce(fb, marker_col = "is_type")), c("CD3", "CD4"))
  # classes in a column
  fb@panel$cls <- c("none", "type", "state", "state")
  sce <- fb_as_sce(fb, marker_col = "cls")
  expect_equal(rownames(sce), c("CD3", "CD4", "CD8"))
  expect_equal(as.character(SummarizedExperiment::rowData(sce)$marker_class),
               c("type", "state", "state"))
  # the other channels, as class none
  sce <- fb_as_sce(fb, marker_col = "is_type", keep_other = TRUE)
  expect_equal(rownames(sce), c("FSC-A", "CD3", "CD4", "CD8"))
  expect_equal(as.character(SummarizedExperiment::rowData(sce)$marker_class),
               c("none", "type", "type", "none"))
  # guessed from the panel: no scatter
  expect_equal(rownames(fb_as_sce(fb)), c("CD3", "CD4", "CD8"))
  # names from another column
  expect_equal(rownames(fb_as_sce(fb, markers = "CD3", marker_names = "fcs_colname")),
               "B1-A")
})

test_that("duplicated marker names are numbered", {
  skip_if_not_installed("SingleCellExperiment")
  fb <- sce_fb()
  fb@panel$antigen[3] <- "CD3"
  expect_warning(sce <- fb_as_sce(fb, marker_col = "is_type"), "numbered")
  expect_equal(rownames(sce), c("CD3.1", "CD3.2"))
})

test_that("design columns are factors in the order of the pheno table", {
  skip_if_not_installed("SingleCellExperiment")
  fb <- sce_fb()
  sce <- fb_as_sce(fb, markers = "CD3", patient_col = "batch",
                   design_cols = "batch")
  cd <- SummarizedExperiment::colData(sce)
  expect_equal(levels(cd$patient_id), c("2", "1"))     # order of appearance
  expect_equal(levels(cd$batch), c("2", "1"))
  ei <- S4Vectors::metadata(sce)$experiment_info
  expect_equal(colnames(ei), c("sample_id", "condition", "patient_id", "batch",
                               "n_cells"))
  expect_equal(as.character(ei$sample_id), c("sA", "sB", "sC"))
  expect_equal(ei$n_cells, c(4L, 3L, 5L))
  expect_type(ei$n_cells, "integer")
  expect_s3_class(ei$condition, "factor")
  # no condition
  noc <- fb_as_sce(fb, markers = "CD3", condition_col = NULL)
  expect_false("condition" %in% colnames(SummarizedExperiment::colData(noc)))
  # a file without cells does not leave a level
  fb2 <- fb
  fb2@exprs <- fb2@exprs[fb2@exprs$file_no != 2, ]
  s2 <- fb_as_sce(fb2, markers = "CD3")
  expect_equal(levels(SummarizedExperiment::colData(s2)$sample_id), c("sA", "sC"))
  expect_equal(S4Vectors::metadata(s2)$experiment_info$n_cells, c(4L, 5L))
})

test_that("the transformation of each row is kept", {
  skip_if_not_installed("SingleCellExperiment")
  tr <- S4Vectors::metadata(fb_as_sce(sce_fb(), markers = c("CD4", "CD8")))$transform_table
  expect_equal(tr$channel, c("B2-A", "B3-A"))
  expect_equal(tr$method, c("asinh", "asinh"))
  expect_equal(tr$params, c(5, 150))
})

test_that("bad input is reported", {
  skip_if_not_installed("SingleCellExperiment")
  fb <- sce_fb()
  expect_error(fb_as_sce(fb, markers = "CD99"), "not in the panel")
  expect_error(fb_as_sce(fb, markers = "CD3", marker_col = "is_type"), "not both")
  expect_error(fb_as_sce(fb, marker_col = "nope"), "no column")
  expect_error(fb_as_sce(fb, markers = "CD3", sample_col = "nope"), "not in the pheno")
  fb@pheno$sample_id[2] <- "sA"
  expect_error(fb_as_sce(fb, markers = "CD3"), "one file")
  fb <- sce_fb()
  fb@pheno$condition <- NULL
  expect_error(fb_as_sce(fb, markers = "CD3"), "condition_col = NULL")
  fb <- sce_fb()
  fb@exprs <- NULL
  expect_error(fb_as_sce(fb, markers = "CD3"), "No cells")
  fb <- sce_fb()
  fb@options$transforms <- NULL
  expect_error(fb_as_sce(fb, markers = "CD3"), "no transformations")
})

test_that("sce_as_fb puts the cells back in a flowBunch", {
  skip_if_not_installed("SingleCellExperiment")
  fb <- sce_fb(transformed = TRUE)
  sce <- fb_as_sce(fb, markers = c("CD3", "CD4"))
  back <- sce_as_fb(sce, fb)
  expect_equal(back@exprs[, c("B1-A", "B2-A")], fb@exprs[, c("B1-A", "B2-A")],
               ignore_attr = TRUE)
  expect_equal(back@exprs$file_no, fb@exprs$file_no)
  expect_equal(back@exprs$cell_no, fb@exprs$cell_no)
  expect_true(back@options$transformed)
  expect_equal(back@pheno, fb@pheno)
  # the counts: not transformed
  cnt <- sce_as_fb(sce, fb, assay_name = "counts")
  expect_false(cnt@options$transformed)
  expect_equal(cnt@exprs$`B1-A`, raw_of(fb)$`B1-A`)
  # a new flowBunch: pheno and panel made from the object
  new <- sce_as_fb(sce)
  expect_equal(nrow(new@pheno), 3)
  expect_equal(new@pheno$sample_id, c("sA", "sB", "sC"))
  expect_equal(new@pheno$condition, c("ctrl", "treated", "ctrl"))
  expect_equal(new@pheno$file_no, 1:3)
  expect_equal(new@panel$fcs_colname, c("B1-A", "B2-A"))
  expect_equal(new@panel$antigen, c("CD3", "CD4"))
  expect_equal(new@exprs$file_no, fb@exprs$file_no)
  expect_error(sce_as_fb(sce, assay_name = "nope"), "No assay")
})
