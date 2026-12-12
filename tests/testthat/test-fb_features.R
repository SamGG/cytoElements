# Features of the clusters (R/fb_features.R). Synthetic cells.

# three files of 12, 12 and 6 cells; the clustering Clus has the clusters 0
# (unassigned), 1 and 2; the cluster 1 has 3 cells in the file b and none in c;
# CD3 is 1..30, CD4 is 101..130
feat_fb <- function(dir = new_dir(env), env = parent.frame()) {
  fb <- flowBunch()
  fb@pheno <- data.frame(
    file_no = 1:3, file_name = c("a.fcs", "b.fcs", "c.fcs"),
    sample_id = c("sA", "sB", "sC"), stringsAsFactors = FALSE
  )
  fb@panel <- data.frame(
    fcs_colname = c("B1-A", "R1-A"), antigen = c("CD3", "CD4"),
    stringsAsFactors = FALSE
  )
  fb@exprs <- data.frame(
    `B1-A` = 1:30, `R1-A` = 101:130,
    file_no = rep(1:3, c(12, 12, 6)),
    cell_no = c(1:12, 1:12, 1:6),
    Clus = c(rep(1, 6), rep(2, 4), 0, 0, rep(1, 3), rep(2, 9), rep(2, 6)),
    check.names = FALSE
  )
  fb@label <- data.frame(
    pheno_col = "type", fcs_colname = "Clus", level = 0:2,
    label = c("unassigned", "T cells", "B cells"), stringsAsFactors = FALSE
  )
  fb@analysis <- .analysis_normalize(data.frame(
    fcs_colname = "Clus", name = "Clus", type = "cluster", axis = NA_integer_,
    stringsAsFactors = FALSE
  ))
  fb@storage$basen <- "demo"
  fb@storage$dirn <- dir
  fb
}

test_that("counts and frequencies, in percent, by cluster and file", {
  fb <- feat_fb()
  r <- fb_features(fb, lineage = "B1-A")
  expect_equal(r$count$cluster, 0:2)
  expect_equal(r$count$cluster_name, c("unassigned", "T cells", "B cells"))
  expect_equal(colnames(r$count), c("cluster", "cluster_name", "a", "b", "c"))
  expect_equal(unname(as.matrix(r$count[, c("a", "b", "c")])),
               matrix(c(2, 6, 4, 0, 3, 9, 0, 0, 6), 3))
  expect_equal(unname(colSums(r$freq[, c("a", "b", "c")])), c(100, 100, 100))
  expect_equal(r$freq$a, c(2, 6, 4) / 12 * 100)
  expect_equal(r$freq$c, c(0, 0, 100))
  expect_equal(r$pheno, fb@pheno)
  expect_equal(r$info$n_cells, 30)
  expect_equal(r$info$n_unassigned, 2)
  expect_equal(r$info$n_clusters, 3)
})

test_that("the MFI of the lineage markers pools all the cells of a cluster", {
  fb <- feat_fb()
  r <- fb_features(fb, lineage = c("B1-A", "R1-A"))
  x <- fb@exprs
  expect_equal(colnames(r$mfi_lineage),
               c("cluster", "cluster_name", "n_cells", "CD3", "CD4"))
  expect_equal(r$mfi_lineage$n_cells, c(2, 9, 19))
  expect_equal(r$mfi_lineage$CD3,
               as.vector(tapply(x[["B1-A"]], x$Clus, median)))
  expect_equal(r$mfi_lineage$CD4,
               as.vector(tapply(x[["R1-A"]], x$Clus, median)))
  expect_equal(r$mfi_lineage$CD3[2], 5)           # not a median of the medians
  expect_null(r$mfi_file)                         # no functional marker
})

test_that("the functional markers: median and quantiles by cluster and file", {
  fb <- feat_fb()
  r <- fb_features(fb, lineage = "B1-A", functional = "R1-A", min_cells = 4)
  expect_equal(colnames(r$mfi_file), c("cluster", "cluster_name", "marker", "a", "b", "c"))
  expect_equal(r$mfi_file$marker, rep("CD4", 3))
  # cluster 1 in a: cells 1..6 -> CD4 101..106; in b it has 3 cells (< 4)
  expect_equal(r$mfi_file$a, c(NA, 103.5, 108.5))
  expect_equal(r$mfi_file$b[2], NA_real_)
  expect_true(is.na(r$mfi_file$c[2]) && is.na(r$mfi_file$c[1]))
  expect_equal(r$info$below_min_cells, 2)           # (0, a) and (1, b)
  q <- r$long[r$long$measure %in% names(.feature_probs), ]
  one <- q[q$cluster == 1 & q$file == "a", ]
  expect_equal(one$value[order(one$measure)],
               unname(quantile(101:106, .feature_probs)[order(names(.feature_probs))]))
  # q50 of the long table is the per-file MFI of the wide table
  m <- r$long[r$long$measure == "q50" & r$long$cluster == 2, ]
  expect_equal(m$value[order(m$file)], c(108.5, 120, 127.5))
  expect_equal(unlist(r$mfi_file[r$mfi_file$cluster == 2, c("a", "b", "c")],
                      use.names = FALSE), c(108.5, 120, 127.5))
})

test_that("the long table", {
  fb <- feat_fb()
  r <- fb_features(fb, lineage = "B1-A", functional = "R1-A", min_cells = 4)
  l <- r$long
  expect_equal(colnames(l), c("cluster", "cluster_name", "marker", "file",
                              "measure", "value"))
  expect_false(anyNA(l$value))
  expect_equal(unique(l$measure),
               c("mfi", "count", "freq", "q05", "q10", "q25", "q50", "q75",
                 "q90", "q95"))
  expect_true(all(is.na(l$file[l$measure == "mfi"])))
  expect_true(all(is.na(l$marker[l$measure %in% c("count", "freq")])))
  expect_true(all(!is.na(l$file[l$measure != "mfi"])))
  expect_setequal(l$marker[l$measure == "mfi"], c("CD3", "CD4"))
  expect_setequal(l$marker[grepl("^q", l$measure)], "CD4")
  # 6 mfi + 9 count + 9 freq + 7 quantiles in the 4 groups of 4 cells or more
  expect_equal(nrow(l), 6 + 9 + 9 + 7 * 4)
  cnt <- l[l$measure == "count" & l$cluster == 2, ]
  expect_equal(cnt$value[order(cnt$file)], c(4, 9, 6))
})

test_that("without functional marker there is no quantile", {
  r <- fb_features(feat_fb(), lineage = "B1-A")
  expect_null(r$mfi_file)
  expect_setequal(unique(r$long$measure), c("mfi", "count", "freq"))
  expect_equal(nrow(r$long), 3 + 9 + 9)
})

test_that("a marker in both lists is listed once among the pooled MFI", {
  r <- fb_features(feat_fb(), lineage = "B1-A", functional = c("B1-A", "R1-A"),
                   min_cells = 4)
  expect_equal(sum(r$long$measure == "mfi"), 6)
})

test_that("include_unassigned = FALSE leaves the cluster 0 out of everything", {
  r <- fb_features(feat_fb(), lineage = "B1-A", include_unassigned = FALSE)
  expect_equal(r$count$cluster, 1:2)
  expect_equal(r$freq$a, c(60, 40))
  expect_equal(r$info$n_cells, 28)
  expect_equal(r$info$n_unassigned, 2)
})

test_that("an empty clustering value is the unassigned cluster", {
  fb <- feat_fb()
  fb@exprs$Clus[fb@exprs$Clus == 0] <- NA
  fb@label <- fb@label[fb@label$level > 0, ]
  r <- fb_features(fb, lineage = "B1-A")
  expect_equal(r$count$cluster, 0:2)
  expect_equal(r$count$cluster_name[1], "NA")
})

test_that("several annotations: one is chosen", {
  fb <- feat_fb()
  fb@label <- rbind(
    fb@label,
    data.frame(pheno_col = "lineage", fcs_colname = "Clus", level = 0:2,
               label = c("unassigned", "lymphoid", "lymphoid"),
               stringsAsFactors = FALSE)
  )
  expect_error(fb_features(fb, lineage = "B1-A"), "several annotations")
  r <- fb_features(fb, lineage = "B1-A", annotation = "lineage")
  expect_equal(r$count$cluster_name, c("unassigned", "lymphoid", "lymphoid"))
  expect_error(fb_features(fb, lineage = "B1-A", annotation = "nope"),
               "no annotation")
})

test_that("names of files", {
  fb <- feat_fb()
  r <- fb_features(fb, lineage = "B1-A", file_name_col = "sample_id")
  expect_equal(colnames(r$count)[-(1:2)], c("sA", "sB", "sC"))
  fb@pheno$sample_id <- c("x", "X", "z")                 # twice, ignoring case
  r <- fb_features(fb, lineage = "B1-A", file_name_col = "sample_id")
  expect_equal(colnames(r$count)[-(1:2)], c("x_1", "X_2", "z"))
  expect_error(fb_features(fb, lineage = "B1-A", file_name_col = "nope"),
               "not in pheno")
})

test_that("only the files that hold cells are listed, in the order of pheno", {
  fb <- feat_fb()
  fb@exprs <- fb@exprs[fb@exprs$file_no != 2, ]
  fb@pheno <- fb@pheno[c(3, 2, 1), ]
  r <- fb_features(fb, lineage = "B1-A")
  expect_equal(colnames(r$count)[-(1:2)], c("c", "a"))
  expect_equal(nrow(r$pheno), 3)
})

test_that("two markers with the same name get their channel", {
  fb <- feat_fb()
  fb@panel$antigen <- c("CD3", "CD3")
  r <- fb_features(fb, lineage = c("B1-A", "R1-A"))
  expect_equal(colnames(r$mfi_lineage)[4:5], c("CD3 (B1-A)", "CD3 (R1-A)"))
})

test_that("the clustering is found when it is the only one", {
  fb <- feat_fb()
  expect_equal(fb_features(fb, lineage = "B1-A")$count$cluster, 0:2)
  fb@analysis <- rbind(
    fb_analysis(fb),
    .analysis_normalize(data.frame(fcs_colname = "R1-A", name = "other",
                                   type = "cluster", axis = NA_integer_))
  )
  expect_error(fb_features(fb, lineage = "B1-A"), "Give the clustering channel")
  expect_equal(fb_features(fb, "Clus", lineage = "B1-A")$count$cluster, 0:2)
})

test_that("bad arguments", {
  fb <- feat_fb()
  expect_error(fb_features(fb, lineage = character(0)), "at least one lineage")
  expect_error(fb_features(fb, lineage = "nope"), "not in the cells")
  expect_error(fb_features(fb, lineage = "B1-A", functional = "zzz"),
               "not in the cells")
  expect_error(fb_features(fb, "nope", lineage = "B1-A"), "not found")
  expect_error(fb_features(fb, "Clus", lineage = "Clus"), "cannot be a marker")
  expect_error(fb_features(fb, lineage = "B1-A", min_cells = 0))
  fb@exprs <- fb@exprs[0, ]
  expect_error(fb_features(fb, lineage = "B1-A"), "holds no cells")
  fb <- feat_fb()
  fb@exprs <- NULL
  expect_error(fb_features(fb, lineage = "B1-A"), "holds no cells")
})
