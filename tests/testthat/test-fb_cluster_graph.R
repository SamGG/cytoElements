# fb_cluster_graph (R/fb_cluster_graph.R). Synthetic cells in temporary folders.

skip_if_not_installed("igraph")
skip_if_not_installed("bluster")
skip_if_not_installed("BiocNeighbors", minimum_version = "2.0.0")

open_snapshot <- function(dir) {
  suppressMessages(fb_open(project_dir = dir, from = "rdata", check_fcs = FALSE))
}

# a flowBunch with three well separated groups of cells, transformed values
cluster_fb <- function(dir, n = 300) {
  fb <- make_fb(dir)
  fb@panel <- data.frame(
    fcs_colname = c("FSC-A", "CD3", "CD4", "CD8"),
    antigen = c("FSC-A", "CD3", "CD4", "CD8"), stringsAsFactors = FALSE
  )
  fb <- suppressMessages(fb_tr_set_params(fb, "asinh", 5))
  set.seed(7)
  g <- rep(1:3, length.out = n)
  fb@exprs <- data.frame(
    `FSC-A` = runif(n), CD3 = rnorm(n, 6 * g, 0.5), CD4 = rnorm(n, -6 * g, 0.5),
    CD8 = rnorm(n, 6 * (g == 2), 0.5), file_no = rep(1:2, length.out = n),
    cell_no = seq_len(n), check.names = FALSE
  )
  fb@options$transformed <- TRUE
  fb
}

groups <- function(n = 300) rep(1:3, length.out = n)
markers3 <- c("CD3", "CD4", "CD8")

# the same partition up to the numbering
same_partition <- function(a, b) {
  t <- table(a, b)
  all(rowSums(t > 0) == 1) && all(colSums(t > 0) == 1)
}

test_that("each resolution adds a clustering with its parameters", {
  dir <- new_dir()
  r <- fb_cluster_graph(cluster_fb(dir), markers = markers3, k = 15L,
                        resolutions = c(0.2, 0.5), step_id = "AAAABCD")
  fb <- r$fb
  expect_identical(r$names, c("Leiden res 0.2", "Leiden res 0.5"))
  expect_identical(r$channels, c("Leiden_res_0.2", "Leiden_res_0.5"))
  expect_identical(r$summary$resolution, c(0.2, 0.5))
  expect_true(same_partition(fb@exprs[["Leiden_res_0.2"]], groups()))
  info <- fb_analysis_info(fb, "Leiden res 0.2")
  expect_identical(info$method, "igraph::cluster_leiden")
  expect_identical(info$source, "computed")
  expect_identical(info$step_id, "AAAABCD")
  expect_identical(info$markers, "CD3;CD4;CD8")
  p <- jsonlite::fromJSON(info$params)
  expect_identical(p$k, 15L)
  expect_identical(p$nn_k, 16L)
  expect_identical(p$graph, "bluster")
  expect_identical(p$resolution, 0.2)
  expect_identical(p$clusters, 3L)
  expect_identical(p$transform, "transformed")
  # both clusterings list the same neighbor files
  expect_identical(fb_analysis_file(fb, "Leiden res 0.2", "nn"),
                   fb_analysis_file(fb, "Leiden res 0.5", "nn"))
  fb_write(fb, write_exprs = TRUE)
  expect_setequal(list.files(file.path(dir, "demo-models")),
                  c("Leiden_res_0.2-nn-idx.npy", "Leiden_res_0.2-nn-dist.npy"))
  back <- open_snapshot(dir)
  idx <- .npy_read(fb_analysis_file(back, "Leiden res 0.5", "nn")[1])
  expect_identical(dim(idx), c(300L, 16L))
  expect_identical(idx[, 1], seq_len(300L))      # each cell first, as uwot
  expect_identical(back@exprs[["Leiden_res_0.5"]], fb@exprs[["Leiden_res_0.5"]])
})

test_that("clusters are numbered by size, Louvain works, a seed repeats", {
  fb <- cluster_fb(new_dir(), n = 301)          # the first group is the largest
  r <- fb_cluster_graph(fb, markers = markers3, k = 15L, algorithm = "louvain",
                        resolutions = 0.2)
  codes <- r$fb@exprs[[r$channels]]
  expect_identical(r$names, "Louvain res 0.2")
  expect_identical(as.vector(table(codes)), c(101L, 100L, 100L))
  expect_identical(codes[1], 1L)
  again <- fb_cluster_graph(fb, markers = markers3, k = 15L,
                            algorithm = "louvain", resolutions = 0.2)
  expect_identical(again$fb@exprs[[again$channels]], codes)
  labels <- r$fb@label[r$fb@label$fcs_colname == r$channels, ]
  expect_identical(labels$label, c("1", "2", "3"))
})

test_that("a higher resolution gives more clusters, names stay unique", {
  fb <- cluster_fb(new_dir())
  r <- fb_cluster_graph(fb, markers = markers3, k = 15L,
                        resolutions = c(0.1, 3))
  expect_gt(r$summary$clusters[2], r$summary$clusters[1])
  r2 <- fb_cluster_graph(r$fb, markers = markers3, k = 15L, resolutions = 0.1)
  expect_identical(r2$names, "Leiden res 0.1 2")
  expect_identical(r2$channels, "Leiden_res_0.1_2")
})

test_that("the neighbors are shared with UMAP both ways", {
  skip_if_not_installed("uwot")
  dir <- new_dir()
  fb_write(cluster_fb(dir), write_exprs = TRUE)
  cl <- fb_cluster_graph(open_snapshot(dir), markers = markers3, k = 20L,
                         knn_method = "exact", resolutions = 0.2)
  fb_write(cl$fb, write_exprs = TRUE)           # the neighbors are on disk
  # a UMAP with up to 21 neighbors (the cell included) reuses them
  um <- fb_umap(open_snapshot(dir), markers = markers3, n_neighbors = 15L,
                n_epochs = 30L, ret_model = FALSE, nn_from = cl$names)
  expect_true(um$nn_reused)
  # a clustering reuses the neighbors of a UMAP: same result as searching
  dir2 <- new_dir()
  fb_write(cluster_fb(dir2), write_exprs = TRUE)
  um2 <- fb_umap(open_snapshot(dir2), markers = markers3, n_neighbors = 31L,
                 n_epochs = 30L, ret_model = FALSE)
  fb_write(um2$fb, write_exprs = TRUE)
  um2$fb <- open_snapshot(dir2)
  reused <- fb_cluster_graph(um2$fb, markers = markers3, k = 20L,
                             resolutions = 0.2, nn_from = um2$name)
  expect_true(reused$nn_reused)
  expect_true(same_partition(reused$fb@exprs[[reused$channels]], groups()))
  p <- jsonlite::fromJSON(fb_analysis_info(reused$fb, reused$names)$params)
  expect_identical(p$nn_from, "UMAP")
  # not reused: too few neighbors saved
  more <- fb_cluster_graph(um2$fb, markers = markers3, k = 40L,
                           resolutions = 0.2, nn_from = um2$name)
  expect_false(more$nn_reused)
  expect_match(more$nn_note, "fewer than 41")
})

test_that("the cell is removed from reused neighbors, wherever it is", {
  nn <- list(idx = rbind(c(1L, 2L, 3L), c(1L, 2L, 3L), c(1L, 2L, 4L)),
             dist = rbind(c(0, 1, 2), c(1, 0, 2), c(1, 2, 3)))
  out <- .knn_drop_self(nn, 2L)
  expect_identical(out$index, rbind(c(2L, 3L), c(1L, 3L), c(1L, 2L)))
  expect_identical(out$distance, rbind(c(1, 2), c(1, 2), c(1, 2)))
})

test_that("graph FastPG, when installed", {
  skip_if_not_installed("FastPG")
  r <- fb_cluster_graph(cluster_fb(new_dir()), markers = markers3, k = 15L,
                        graph = "fastpg", resolutions = 0.2)
  expect_true(same_partition(r$fb@exprs[[r$channels]], groups()))
  r2 <- fb_cluster_graph(cluster_fb(new_dir()), markers = markers3, k = 15L,
                         graph = "fastpg", include_self = TRUE,
                         resolutions = 0.2)
  expect_true(jsonlite::fromJSON(
    fb_analysis_info(r2$fb, r2$names)$params)$include_self)
})

test_that("arguments, cells and the strict graph are checked", {
  fb <- cluster_fb(new_dir())
  expect_error(fb_cluster_graph(make_fb(new_dir())), "holds no cells")
  expect_error(fb_cluster_graph(fb, markers = markers3, k = 400L),
               "Too few cells")
  expect_error(fb_cluster_graph(fb, markers = markers3,
                                resolutions = c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6)),
               "length <= 5")
  expect_error(fb_cluster_graph(fb, markers = markers3, resolutions = c(1, 1)),
               "duplicated")
  expect_error(fb_cluster_graph(fb, markers = markers3, resolutions = 0),
               "positive")
  expect_error(fb_cluster_graph(fb, markers = c("CD3", "nope")),
               "not in the cells")
  expect_error(fb_cluster_graph(fb, markers = markers3, graph = "strict"),
               "not available yet")
  fb@exprs$CD4[3] <- NA
  expect_error(fb_cluster_graph(fb, markers = markers3), "1 cell\\(s\\)")
})
