# fb_cluster_som (R/fb_cluster_som.R). Synthetic cells in temporary folders.

skip_if_not_installed("FlowSOM")
skip_if_not_installed("ConsensusClusterPlus")
skip_if_not_installed("igraph")

open_som <- function(dir) {
  suppressMessages(fb_open(project_dir = dir, from = "rdata", check_fcs = FALSE))
}

# three well separated groups of cells, transformed values
som_fb <- function(dir, n = 600) {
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

som_groups <- function(n = 600) rep(1:3, length.out = n)
som_markers <- c("CD3", "CD4", "CD8")

same_groups <- function(a, b) {
  t <- table(a, b)
  all(rowSums(t > 0) == 1) && all(colSums(t > 0) == 1)
}

test_that("the SOM, the consensus and the elbow add their clusterings", {
  dir <- new_dir()
  r <- fb_cluster_som(som_fb(dir), markers = som_markers, xdim = 4L, ydim = 4L,
                      consensus_k = c(3L, 5L), elbow = TRUE, elbow_max = 8L,
                      step_id = "AAAABCD")
  fb <- r$fb
  expect_identical(r$names[1:3], c("SOM 4x4", "SOM 4x4 consensus k3",
                                   "SOM 4x4 consensus k5"))
  expect_match(r$names[4], "^SOM 4x4 elbow k[0-9]+$")
  expect_identical(r$summary$kind, c("som", "consensus", "consensus", "elbow"))
  nodes <- fb@exprs[[r$channels[1]]]
  expect_true(all(nodes >= 1 & nodes <= 16))
  expect_identical(sum(r$counts), 600L)
  # three well separated groups: the consensus at k = 3 finds them, numbered
  # by size
  k3 <- fb@exprs[[r$channels[2]]]
  expect_true(same_groups(k3, som_groups()))
  expect_identical(sort(unique(k3)), 1:3)
  expect_identical(length(unique(fb@exprs[[r$channels[3]]])), 5L)
  expect_identical(r$elbow_k, length(unique(fb@exprs[[r$channels[4]]])))
  # each node belongs to one metacluster
  expect_true(all(rowSums(table(nodes, k3) > 0) == 1))
  # provenance
  info <- fb_analysis_info(fb, "SOM 4x4")
  expect_identical(info$method, "FlowSOM::SOM")
  expect_identical(info$step_id, "AAAABCD")
  expect_identical(info$markers, paste(som_markers, collapse = ";"))
  p <- jsonlite::fromJSON(fb_analysis_info(fb, "SOM 4x4 consensus k3")$params)
  expect_identical(p$k, 3L)
  expect_identical(p$reps, 100L)
  expect_identical(p$som, "SOM 4x4")
  expect_identical(names(r$consensus), as.character(2:5))
  expect_identical(dim(r$consensus[["3"]]), rep(sum(r$counts > 0), 2))
})

test_that("the same seed gives the same clusterings", {
  dir <- new_dir()
  a <- fb_cluster_som(som_fb(dir), markers = som_markers, xdim = 3L,
                      ydim = 3L, consensus_k = 3L, seed = 5L)
  b <- fb_cluster_som(som_fb(dir), markers = som_markers, xdim = 3L,
                      ydim = 3L, consensus_k = 3L, seed = 5L)
  expect_identical(a$fb@exprs, b$fb@exprs)
})

test_that("the tree and the codes of the nodes are saved", {
  dir <- new_dir()
  r <- fb_cluster_som(som_fb(dir), markers = som_markers, xdim = 3L,
                      ydim = 3L, cc_distance = "largest5_l1",
                      consensus_k = 3L)
  expect_true(same_groups(r$fb@exprs[[r$channels[2]]], som_groups()))
  out <- new_dir()
  fb <- r$fb
  fb@storage$dirn <- out
  suppressMessages(fb_write(fb, write_exprs = TRUE))
  back <- open_som(out)
  tree <- fb_cluster_tree(back, "SOM 3x3")
  expect_identical(tree$markers, som_markers)
  expect_identical(sum(tree$nodes$n_cells), 600)
  expect_identical(nrow(tree$edges), nrow(tree$nodes) - 1L)
  file <- fb_analysis_file(back, "SOM 3x3", "model")
  expect_true(file.exists(file))
  codes <- cytoElements:::.npy_read(file)
  expect_identical(dim(codes), c(9L, 3L))
})

test_that("the L1 of the 5 largest differences", {
  d <- cbind(a = c(0, 0, 0, 0, 0, 0, 0), b = c(1, -2, 3, 0, 0.5, 4, -1),
             c = c(0, 0, 0, 0, 0, 0, 10))
  m <- as.matrix(cytoElements:::.dist_largest5_l1(d))
  expect_equal(m["a", "b"], 4 + 3 + 2 + 1 + 1)        # 0.5 and 0 left out
  expect_equal(m["a", "c"], 10)
  expect_equal(m["b", "c"], 11 + 4 + 3 + 2 + 1)
  expect_equal(m, t(m))
  # fewer than 5 markers: all of them
  m2 <- as.matrix(cytoElements:::.dist_largest5_l1(d[1:3, ]))
  expect_equal(m2["a", "b"], 1 + 2 + 3)
})

test_that("wrong values are refused with a clear message", {
  dir <- new_dir()
  fb <- som_fb(dir)
  expect_error(fb_cluster_som(fb, markers = som_markers, xdim = 2L, ydim = 2L,
                              consensus_k = 5L), "more than the")
  expect_error(fb_cluster_som(fb, markers = som_markers, consensus_k = 2:7),
               "At most 5")
  expect_error(fb_cluster_som(fb, markers = som_markers, consensus_k = 1L),
               "2 or more")
  expect_error(fb_cluster_som(fb, markers = som_markers, consensus_k = c(3, 3)),
               "twice")
  expect_error(fb_cluster_som(fb, markers = som_markers, cc_pitem = 0),
               "above 0")
  expect_error(fb_cluster_som(fb, markers = "CD3"), "two markers")
  fb@exprs <- NULL
  expect_error(fb_cluster_som(fb), "no cells")
})
