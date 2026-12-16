# fb_from_csv: a flowBunch from one CSV file of cells (synthetic files only)

csv_cells <- function(dir, n_files = 2, n = 30, sep = ",", extra = NULL) {
  set.seed(3)
  file_no <- rep(seq_len(n_files), each = n)
  tab <- data.frame(
    SampleID = file_no,
    EventNumber = rep(seq_len(n), n_files),
    batch_code = rep(c(1, 2), length.out = n_files)[file_no],
    cond = c(1, 1, 2, 2)[file_no],
    `FSC-A` = runif(n * n_files, 1e4, 2e5),
    `Comp-BV421-A :: CD3` = rnorm(n * n_files, 2, 1),
    `Comp-PE-A :: CD19` = rnorm(n * n_files, 1, 1),
    UMAP_1 = rnorm(n * n_files), UMAP_2 = rnorm(n * n_files),
    FlowSOM = sample(1:4, n * n_files, replace = TRUE),
    check.names = FALSE
  )
  if (!is.null(extra)) tab <- extra(tab)
  path <- file.path(dir, "concat.csv")
  utils::write.table(tab, path, sep = sep, row.names = FALSE, quote = TRUE)
  list(path = path, tab = tab)
}

markers_of <- function() {
  data.frame(
    column = c("FSC-A", "Comp-BV421-A :: CD3", "Comp-PE-A :: CD19"),
    fcs_colname = c("FSC-A", "Comp-BV421-A", "Comp-PE-A"),
    antigen = c("FSC-A", "CD3", "CD19")
  )
}

test_that("the cells, keys, panel and pheno are built from the CSV file", {
  dir <- withr::local_tempdir()
  src <- csv_cells(dir, n_files = 3)
  res <- fb_from_csv(
    src$path, "fj", dir, markers = markers_of(),
    keys = c(file_no = "SampleID", cell_no = "EventNumber",
             batch_no = "batch_code", condition_no = "cond"),
    dr = list(UMAP = c("UMAP_1", "UMAP_2")), clusters = c(SOM = "FlowSOM"),
    method = "FlowJo", verbose = 0
  )
  fb <- res$fb
  expect_s4_class(fb, "flowBunch")
  expect_equal(nrow(fb@exprs), 90)
  expect_equal(
    colnames(fb@exprs),
    c("file_no", "cell_no", "batch_no", "condition_no", "FSC-A",
      "Comp-BV421-A", "Comp-PE-A", "UMAP_1", "UMAP_2", "FlowSOM")
  )
  expect_equal(fb@exprs[["Comp-BV421-A"]], src$tab[["Comp-BV421-A :: CD3"]])
  expect_equal(fb@panel$antigen, c("FSC-A", "CD3", "CD19"))
  expect_true(isTRUE(fb@options$transformed))
  expect_equal(fb@pheno$file_no, 1:3)
  expect_equal(fb@pheno$sample_id, c("file_1", "file_2", "file_3"))
  expect_equal(fb@pheno$TOT, c(30L, 30L, 30L))
  expect_equal(fb@pheno$batch, c("1", "2", "1"))
  expect_equal(fb@pheno$condition, c("1", "1", "2"))
  expect_equal(res$counts$cells, c(30L, 30L, 30L))
  # markers transformed: method none; FSC is not a marker
  expect_equal(fb@panel$transf_method, c(NA, "none", "none"))
  a <- fb_analysis(fb)
  expect_setequal(a$name, c("UMAP", "SOM"))
  info <- fb_analysis_info(fb)
  expect_equal(unique(info$source), "import")
  expect_equal(unique(info$method), "FlowJo")
  d <- fb@label
  expect_equal(sort(unique(d$fcs_colname)),
               sort(c("batch_no", "condition_no", "file_no", "FlowSOM")))
  expect_equal(d$pheno_col[d$fcs_colname == "batch_no"][1], "batch")
})

test_that("the labels name the files, the batches and the clusters", {
  dir <- withr::local_tempdir()
  src <- csv_cells(dir)
  labels <- data.frame(
    pheno_col = c("sample_id", "sample_id", "batch", "batch", NA, NA),
    fcs_colname = c("SampleID", "SampleID", "batch_no", "batch_no", "FlowSOM",
                    "FlowSOM"),
    level = c(1L, 2L, 1L, 2L, 1L, 2L),
    label = c("donor A", "donor B", "day 1", "day 2", "T cells", "B cells")
  )
  res <- suppressWarnings(fb_from_csv(
    src$path, "fj", dir, markers = markers_of(),
    keys = c(file_no = "SampleID", batch_no = "batch_code"),
    clusters = "FlowSOM", labels = labels, verbose = 0
  ))
  fb <- res$fb
  expect_equal(fb@pheno$sample_id, c("donor A", "donor B"))
  expect_equal(fb@pheno$batch, c("day 1", "day 2"))
  expect_equal(fb@pheno$condition, c("group_A", "group_A"))
  d <- fb@label
  som <- d[d$fcs_colname == "FlowSOM", ]
  expect_equal(som$label[som$level == 1], "T cells")
  # clusters 3 and 4 have no label: named by their number, with a warning
  expect_equal(som$label[som$level == 4], "4")
  expect_warning(
    fb_from_csv(src$path, "fj", dir, markers = markers_of(),
                keys = c(file_no = "SampleID"), clusters = "FlowSOM",
                labels = labels, verbose = 0),
    "without a label"
  )
})

test_that("without keys: one file, cells numbered; not transformed: asinh", {
  dir <- withr::local_tempdir()
  src <- csv_cells(dir, sep = ";")
  res <- fb_from_csv(
    src$path, "fj", NULL, markers = markers_of()[2:3, ],
    transformed = FALSE, cytometer = "spectral", verbose = 0
  )
  fb <- res$fb
  expect_equal(nrow(fb@pheno), 1)
  expect_equal(fb@exprs$file_no, rep(1L, 60))
  expect_equal(fb@exprs$cell_no, 1:60)
  expect_false(isTRUE(fb@options$transformed))
  expect_equal(fb@panel$transf_method, c("asinh", "asinh"))
  expect_equal(as.numeric(fb@panel$transf_params), c(6000, 6000))
  expect_equal(nrow(fb_analysis(fb)), 0)
})

test_that("the cells are sorted by file, in the order of the CSV file", {
  dir <- withr::local_tempdir()
  src <- csv_cells(dir, extra = function(tab) tab[nrow(tab):1, ])
  res <- fb_from_csv(src$path, "fj", dir, markers = markers_of(),
                     keys = c(file_no = "SampleID"), verbose = 0)
  e <- res$fb@exprs
  expect_equal(e$file_no, rep(1:2, each = 30))
  expect_equal(e$cell_no, rep(1:30, 2))
  expect_equal(e[["FSC-A"]][1], src$tab[["FSC-A"]][31])
})

test_that("wrong inputs are refused with a clear message", {
  dir <- withr::local_tempdir()
  src <- csv_cells(dir, n_files = 2)
  m <- markers_of()
  expect_error(
    fb_from_csv(src$path, "fj", dir, markers = m,
                keys = c(file_no = "SampleID", batch_no = "cond"),
                verbose = 0),
    NA
  )
  # a batch code that changes within a file
  bad <- csv_cells(dir, extra = function(tab) {
    tab$batch_code[1] <- 9
    tab
  })
  expect_error(
    fb_from_csv(bad$path, "fj", dir, markers = m,
                keys = c(file_no = "SampleID", batch_no = "batch_code"),
                verbose = 0),
    "changes within file"
  )
  # a cell given twice
  expect_error(
    fb_from_csv(src$path, "fj", dir, markers = m,
                keys = c(cell_no = "EventNumber"), verbose = 0),
    "appear twice"
  )
  expect_error(
    fb_from_csv(src$path, "fj", dir, markers = m,
                keys = c(file_no = "FSC-A"), verbose = 0),
    "used twice"
  )
  expect_error(
    fb_from_csv(src$path, "fj", dir,
                markers = data.frame(column = "nothing"), verbose = 0),
    "not in the CSV file"
  )
  expect_error(
    fb_from_csv(src$path, "fj", dir, markers = m,
                keys = c(file_no = "UMAP_1"), verbose = 0),
    "whole numbers"
  )
  txt <- csv_cells(dir, extra = function(tab) {
    tab[["Comp-PE-A :: CD19"]] <- "x"
    tab
  })
  expect_error(
    fb_from_csv(txt$path, "fj", dir, markers = m, verbose = 0),
    "do not hold numbers"
  )
})

# a pair of files of the same cells: linear values, and values on a display
# scale whose linear zero is at 200
csv_pair <- function(dir, n = 400) {
  set.seed(5)
  lin <- data.frame(
    SampleID = rep(1:2, each = n / 2), `FSC-A` = runif(n, 1e4, 2e5),
    Ch_A = c(rep(0, 20), rnorm(n - 20, 300, 200)),     # exact zeros
    Ch_B = rnorm(n, 0, 100),                          # around 0, no zero
    Ch_C = runif(n, 100, 1e4),                        # all positive
    UMAP_1 = rnorm(n), UMAP_2 = rnorm(n), som = sample(1:3, n, TRUE),
    check.names = FALSE
  )
  display <- function(x) 200 + 100 * asinh(x / 150)
  tr <- lin
  for (m in c("Ch_A", "Ch_B", "Ch_C")) tr[[m]] <- display(lin[[m]])
  tr[["FSC-A"]] <- lin[["FSC-A"]] / 256                   # rescaled
  tr$som <- tr$som * 300                                  # not usable
  files <- file.path(dir, c("scale.csv", "channel.csv"))
  utils::write.csv(lin, files[1], row.names = FALSE)
  utils::write.csv(tr, files[2], row.names = FALSE)
  list(linear = files[1], transformed = files[2], lin = lin, tr = tr)
}

pair_markers <- function() {
  data.frame(column = c("FSC-A", "Ch_A", "Ch_B", "Ch_C"),
             antigen = c("FSC-A", "CD3", "CD4", "CD8"))
}

test_that("two files: transformed markers, offset of zero, the rest linear", {
  dir <- withr::local_tempdir()
  p <- csv_pair(dir)
  res <- fb_from_csv(
    p$linear, "fj", dir, markers = pair_markers(),
    keys = c(file_no = "SampleID"), dr = list(UMAP = c("UMAP_1", "UMAP_2")),
    clusters = c(SOM = "som"), transformed = FALSE,
    transformed_file = p$transformed, verbose = 0
  )
  fb <- res$fb
  e <- fb@exprs
  expect_true(isTRUE(fb@options$transformed))
  expect_equal(fb@panel$transf_method, c(NA, "none", "none", "none"))
  # scatter, keys, reductions and clusterings from the linear file
  expect_equal(e[["FSC-A"]], p$lin[["FSC-A"]])
  expect_equal(e$UMAP_1, p$lin$UMAP_1)
  expect_equal(e$som, p$lin$som)
  ch <- res$channels
  expect_equal(ch$offset_method, c(NA, "zeros", "interpolated", "none"))
  expect_equal(ch$offset[2], 200)
  expect_equal(ch$offset[3], 200, tolerance = 1e-3)
  expect_equal(ch$offset[4], 0)
  expect_equal(ch$source, c("scale.csv", "channel.csv", "channel.csv",
                            "channel.csv"))
  expect_equal(e$Ch_A, p$tr$Ch_A - 200)
  expect_equal(e$Ch_A[1:20], rep(0, 20))
  expect_equal(e$Ch_C, p$tr$Ch_C)
  expect_equal(sort(unique(res$pairs$fcs_colname)), c("Ch_A", "Ch_B", "Ch_C"))
  # the cofactor of the display is found for each marker, not for the scatter
  expect_true(is.na(ch$asinh_cofactor[1]) && is.na(ch$asinh_r2[1]))
  expect_equal(ch$asinh_cofactor[2:4], rep(150, 3), tolerance = 0.02)
  expect_true(all(ch$asinh_r2[2:4] > 0.999))
  expect_equal(ch$asinh_slope[2:4], rep(100, 3), tolerance = 0.02)
  expect_equal(ch$asinh_intercept[2:4], rep(200, 3), tolerance = 0.02)
  expect_equal(fb@input$transformed_file,
               normalizePath(p$transformed, winslash = "/"))
  # without the correction
  res <- fb_from_csv(p$linear, "fj", dir, markers = pair_markers(),
                     transformed_file = p$transformed, zero_offset = FALSE,
                     verbose = 0)
  expect_equal(res$fb@exprs$Ch_A, p$tr$Ch_A)
  expect_equal(unique(res$channels$offset_method[-1]), "not asked")
})

test_that("the asinh fit finds the cofactor, or says it cannot", {
  set.seed(3)
  x <- c(rnorm(3000, 0, 80), rlnorm(3000, 7, 1.2))
  fit <- cytoElements:::.csv_asinh_fit(x, 10 + 120 * asinh(x / 50))
  expect_equal(fit$cofactor, 50, tolerance = 0.02)
  expect_gt(fit$r2, 0.999)
  # clipped cells (floor of the display) are left out of the fit
  y <- pmax(10 + 120 * asinh(x / 50), 0)
  expect_equal(cytoElements:::.csv_asinh_fit(x, y)$cofactor, 50,
               tolerance = 0.02)
  # a display that is not asinh: a cofactor still, with a lower R2
  other <- ifelse(x < 0, 300 + x / 2, 300 + 60 * log1p(pmax(x, 0) / 20))
  fit <- cytoElements:::.csv_asinh_fit(x, other)
  expect_true(is.finite(fit$cofactor) && fit$r2 < 0.999)
  # linear values: the best cofactor is at the end of the range
  expect_true(is.na(cytoElements:::.csv_asinh_fit(x, 3 * x + 1)$cofactor))
  # too few cells, or too alike
  expect_true(is.na(cytoElements:::.csv_asinh_fit(x[1:50], x[1:50])$cofactor))
  few <- rep(c(0, 100), 500)
  expect_true(is.na(cytoElements:::.csv_asinh_fit(few, asinh(few))$r2))
})

test_that("one file: no asinh fit", {
  dir <- withr::local_tempdir()
  p <- csv_pair(dir)
  res <- fb_from_csv(p$linear, "fj", dir, markers = pair_markers(),
                     transformed = FALSE, verbose = 0)
  expect_true(all(is.na(res$channels$asinh_cofactor)))
  expect_true(all(c("asinh_r2", "asinh_slope", "asinh_intercept") %in%
                    names(res$channels)))
})

test_that("two files that are not of the same cells are refused", {
  dir <- withr::local_tempdir()
  p <- csv_pair(dir)
  shuffled <- p$tr[sample(nrow(p$tr)), ]
  utils::write.csv(shuffled, file.path(dir, "shuffled.csv"), row.names = FALSE)
  expect_error(
    fb_from_csv(p$linear, "fj", dir, markers = pair_markers(),
                transformed_file = file.path(dir, "shuffled.csv"),
                verbose = 0),
    "not in the same order"
  )
  utils::write.csv(p$tr[-1, ], file.path(dir, "short.csv"), row.names = FALSE)
  expect_error(
    fb_from_csv(p$linear, "fj", dir, markers = pair_markers(),
                transformed_file = file.path(dir, "short.csv"), verbose = 0),
    "same number of cells"
  )
  utils::write.csv(p$tr[, -2], file.path(dir, "fewer.csv"), row.names = FALSE)
  expect_error(
    fb_from_csv(p$linear, "fj", dir, markers = pair_markers(),
                transformed_file = file.path(dir, "fewer.csv"), verbose = 0),
    "same columns"
  )
})

test_that("the flowBunch is written and read back with its cells", {
  dir <- withr::local_tempdir()
  src <- csv_cells(dir)
  out <- file.path(dir, "data")
  dir.create(out)
  res <- fb_from_csv(
    src$path, "fj", out, markers = markers_of(),
    keys = c(file_no = "SampleID", cell_no = "EventNumber",
             condition_no = "cond"),
    dr = list(UMAP = c("UMAP_1", "UMAP_2")), clusters = "FlowSOM", verbose = 0
  )
  suppressMessages(fb_write(res$fb, write_exprs = TRUE))
  fb2 <- suppressMessages(fb_open("fj", out, from = "rdata", check_fcs = FALSE))
  expect_equal(nrow(fb2@exprs), 60)
  expect_equal(fb2@exprs$FlowSOM, res$fb@exprs$FlowSOM)
  expect_equal(fb2@exprs[["Comp-PE-A"]], res$fb@exprs[["Comp-PE-A"]],
               tolerance = 1e-6)
  expect_equal(fb2@exprs$condition_no, res$fb@exprs$condition_no)
  expect_equal(fb2@pheno$condition, res$fb@pheno$condition)
  expect_equal(nrow(fb_analysis(fb2)), 3)
})
