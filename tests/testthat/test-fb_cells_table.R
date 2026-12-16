# a flowBunch with its cells, made from a small synthetic CSV file: two files,
# two markers, a scatter channel, a reduction and two clusterings (SOM with
# two annotations, Leiden without labels)
cells_fb <- function(dir, transformed = FALSE) {
  set.seed(4)
  n <- 60
  tab <- data.frame(
    SampleID = rep(1:2, each = n / 2), `FSC-A` = round(runif(n, 1e4, 2e5)),
    `Comp-BV421-A` = rnorm(n, 300, 200) + 0.123, `Comp-PE-A` = rnorm(n, 50, 30),
    UMAP_1 = rnorm(n), UMAP_2 = rnorm(n), som = rep(1:3, length.out = n),
    leiden = rep(c(2, 1), length.out = n), check.names = FALSE
  )
  file <- file.path(dir, "cells.csv")
  utils::write.csv(tab, file, row.names = FALSE)
  labels <- data.frame(
    pheno_col = c("major", "major", "major", "fine", "fine", "fine",
                  "sample_id", "sample_id"),
    fcs_colname = c(rep("som", 6), "file_no", "file_no"),
    level = c(1:3, 1:3, 1:2),
    label = c("T", "B", "NK", "CD4", "CD8", "NK56", "donor A", "donor B")
  )
  res <- suppressWarnings(fb_from_csv(
    file, "cells", dir,
    markers = data.frame(column = c("FSC-A", "Comp-BV421-A", "Comp-PE-A"),
                         antigen = c("FSC-A", "CD3", "CD19")),
    keys = c(file_no = "SampleID"), dr = list(UMAP = c("UMAP_1", "UMAP_2")),
    clusters = c(SOM = "som", Leiden = "leiden"), labels = labels,
    transformed = transformed, cytometer = "flow", step_id = "BBBBBBB",
    verbose = 0
  ))                                   # Leiden has no label: a warning
  list(fb = res$fb, tab = tab)
}

test_that("all the columns, in their order, with their description", {
  dir <- withr::local_tempdir()
  x <- cells_fb(dir)
  res <- fb_cells_table(x$fb, pheno = c("sample_id", "condition"))
  t <- res$table
  expect_equal(colnames(t), c(
    "file_no", "cell_no", "sample_id", "condition", "FSC-A", "Comp-BV421-A",
    "Comp-PE-A", "UMAP_1", "UMAP_2", "som", "leiden"
  ))
  expect_equal(nrow(t), 60)
  expect_equal(t$sample_id, rep(c("donor A", "donor B"), each = 30))
  expect_equal(t$som, as.integer(x$tab$som))
  expect_true(is.integer(t$leiden))
  expect_equal(t[["Comp-BV421-A"]], signif(x$tab[["Comp-BV421-A"]], 7),
               tolerance = 1e-6)
  expect_equal(t[["FSC-A"]], x$tab[["FSC-A"]])          # whole numbers kept
  cols <- res$columns
  expect_equal(cols$kind, c("key", "key", "pheno", "pheno", rep("channel", 3),
                            "dr", "dr", "cluster", "cluster"))
  expect_equal(cols$analysis[8:11], c("UMAP", "UMAP", "SOM", "Leiden"))
  expect_equal(unique(cols$step_id[8:11]), "BBBBBBB")
  expect_true(all(is.na(cols$step_id[1:7])))
})

test_that("a choice of columns, the header styles and the digits", {
  dir <- withr::local_tempdir()
  x <- cells_fb(dir)
  res <- fb_cells_table(x$fb, keys = "cell_no", channels = "Comp-PE-A",
                        analyses = "SOM", header = "both", digits = 3)
  expect_equal(colnames(res$table), c("cell_no", "Comp-PE-A :: CD19", "som"))
  expect_equal(res$table[[2]], signif(x$tab[["Comp-PE-A"]], 3),
               tolerance = 1e-6)
  res <- fb_cells_table(x$fb, keys = character(0), channels = c("FSC-A",
                        "Comp-BV421-A"), analyses = character(0),
                        header = "antigen")
  expect_equal(colnames(res$table), c("FSC-A", "CD3"))
  # the reduction alone: its two axes
  res <- fb_cells_table(x$fb, keys = character(0), channels = character(0),
                        analyses = "UMAP")
  expect_equal(colnames(res$table), c("UMAP_1", "UMAP_2"))
})

test_that("the labels of the clusters, by annotation", {
  dir <- withr::local_tempdir()
  x <- cells_fb(dir)
  labels <- data.frame(name = c("SOM", "SOM"), annotation = c("major", "fine"))
  res <- fb_cells_table(x$fb, keys = character(0), channels = character(0),
                        analyses = "SOM", labels = labels)
  t <- res$table
  expect_equal(colnames(t), c("som", "SOM_major", "SOM_fine"))
  expect_equal(t$SOM_major, c("T", "B", "NK")[x$tab$som])
  expect_equal(t$SOM_fine, c("CD4", "CD8", "NK56")[x$tab$som])
  expect_equal(res$columns$kind, c("cluster", "label", "label"))
  # a clustering without labels gets its numbers; no such annotation
  res <- fb_cells_table(x$fb, keys = character(0), channels = character(0),
                        analyses = character(0),
                        labels = data.frame(name = "Leiden", annotation = NA))
  expect_equal(res$table$Leiden_label, as.character(x$tab$leiden))
  expect_error(
    fb_cells_table(x$fb, labels = data.frame(name = "SOM", annotation = NA)),
    "no annotation without a name"
  )
  expect_error(
    fb_cells_table(x$fb, labels = data.frame(name = "UMAP", annotation = NA)),
    "not a clustering"
  )
})

test_that("transform applies the panel to cells that are not transformed", {
  dir <- withr::local_tempdir()
  x <- cells_fb(dir)
  raw <- fb_cells_table(x$fb, keys = character(0), channels = "Comp-PE-A",
                        analyses = character(0))$table[[1]]
  tr <- fb_cells_table(x$fb, keys = character(0), channels = "Comp-PE-A",
                       analyses = character(0), transform = TRUE)$table[[1]]
  expect_equal(tr, signif(asinh(raw / 500), 7), tolerance = 1e-5)
  # transformed cells are written as they are
  dir2 <- withr::local_tempdir()
  y <- cells_fb(dir2, transformed = TRUE)
  a <- fb_cells_table(y$fb, channels = "Comp-PE-A", transform = TRUE)$table
  b <- fb_cells_table(y$fb, channels = "Comp-PE-A")$table
  expect_identical(a, b)
})

test_that("wrong choices are refused with a clear message", {
  dir <- withr::local_tempdir()
  x <- cells_fb(dir)
  expect_error(fb_cells_table(x$fb, keys = "batch_no"), "Unknown key")
  expect_error(fb_cells_table(x$fb, pheno = "nope"), "not in pheno")
  expect_error(fb_cells_table(x$fb, channels = "nope"), "not in the panel")
  expect_error(fb_cells_table(x$fb, analyses = "nope"), "not in the flowBunch")
  expect_error(
    fb_cells_table(x$fb, keys = character(0), channels = character(0),
                   analyses = character(0)),
    "No column chosen"
  )
  # the antigen header gives FSC-A twice when a pheno column has that name
  fb <- x$fb
  fb@pheno$CD3 <- "x"
  expect_error(fb_cells_table(fb, pheno = "CD3", header = "antigen"),
               "given twice")
  fb@exprs <- NULL
  expect_error(fb_cells_table(fb), "holds no cells")
})

test_that("the table is read back by fb_from_csv with its antigens", {
  dir <- withr::local_tempdir()
  x <- cells_fb(dir)
  t <- fb_cells_table(x$fb, channels = c("Comp-BV421-A", "Comp-PE-A"),
                      analyses = character(0), header = "both")$table
  file <- file.path(dir, "back.csv")
  data.table::fwrite(t, file)
  back <- fb_from_csv(
    file, "back", withr::local_tempdir(),
    markers = data.frame(column = c("Comp-BV421-A :: CD3",
                                    "Comp-PE-A :: CD19"),
                         fcs_colname = c("Comp-BV421-A", "Comp-PE-A"),
                         antigen = c("CD3", "CD19")),
    keys = c(file_no = "file_no", cell_no = "cell_no"), transformed = FALSE,
    verbose = 0
  )$fb
  expect_equal(back@panel$antigen, c("CD3", "CD19"))
  expect_equal(back@exprs[["Comp-PE-A"]], t[["Comp-PE-A :: CD19"]],
               tolerance = 1e-6)
  expect_equal(back@exprs$cell_no, t$cell_no)
})
