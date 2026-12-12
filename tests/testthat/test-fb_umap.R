# fb_umap / fb_umap_nn (R/fb_umap.R) and the files of the analyses
# (R/fb_models.R). Synthetic cells in temporary folders.

skip_if_not_installed("uwot")

open_snapshot <- function(dir) {
  suppressMessages(fb_open(project_dir = dir, from = "rdata", check_fcs = FALSE))
}

# a flowBunch with 300 synthetic cells in three groups, transformed values
umap_fb <- function(dir, n = 300) {
  fb <- make_fb(dir)
  fb@panel <- data.frame(
    fcs_colname = c("FSC-A", "CD3", "CD4", "CD8"),
    antigen = c("FSC-A", "CD3", "CD4", "CD8"), stringsAsFactors = FALSE
  )
  fb <- suppressMessages(fb_tr_set_params(fb, "asinh", 5))
  set.seed(11)
  g <- rep(1:3, length.out = n)
  fb@exprs <- data.frame(
    `FSC-A` = runif(n), CD3 = rnorm(n, g), CD4 = rnorm(n, 2 * g),
    CD8 = rnorm(n, -g), file_no = rep(1:2, length.out = n),
    cell_no = seq_len(n), check.names = FALSE
  )
  fb@options$transformed <- TRUE
  fb
}

fast <- function(fb, ...) {
  fb_umap(fb, markers = c("CD3", "CD4", "CD8"), n_epochs = 30L, ...)
}

test_that("a UMAP is added with its parameters and files", {
  dir <- new_dir()
  r <- fast(umap_fb(dir), step_id = "AAAABCD")
  fb <- r$fb
  expect_identical(r$name, "UMAP")
  expect_identical(r$channels, c("UMAP_1", "UMAP_2"))
  expect_true(all(is.finite(fb@exprs$UMAP_1)))
  info <- fb_analysis_info(fb, "UMAP")
  expect_identical(info$method, "uwot::umap")
  expect_identical(info$markers, "CD3;CD4;CD8")
  p <- jsonlite::fromJSON(info$params)
  expect_identical(p$k, 15L)
  expect_identical(p$init, "spca")
  expect_identical(p$transform, "transformed")
  expect_identical(info$model, "demo-models/UMAP.uwot")
  fb_write(fb, write_exprs = TRUE)
  expect_setequal(list.files(file.path(dir, "demo-models")),
                  c("UMAP.uwot", "UMAP-nn-idx.npy", "UMAP-nn-dist.npy"))
  back <- open_snapshot(dir)
  expect_identical(fb_analysis_info(back), fb_analysis_info(fb))
  idx <- .npy_read(fb_analysis_file(back, "UMAP", "nn")[1])
  expect_identical(dim(idx), c(300L, 15L))
  # the model projects the training cells near their coordinates
  model <- uwot::load_uwot(fb_analysis_file(back, "UMAP", "model"))
  on.exit(uwot::unload_uwot(model), add = TRUE)
  x <- as.matrix(back@exprs[c("CD3", "CD4", "CD8")])
  p <- uwot::umap_transform(x[1:30, ], model, seed = 1)
  span <- diff(range(back@exprs$UMAP_1))
  expect_lt(mean(abs(p[, 1] - back@exprs$UMAP_1[1:30])), span / 4)
})

test_that("a seed gives the same result with several cores", {
  fb <- umap_fb(new_dir())
  a <- fast(fb, cores = 2L, ret_model = FALSE)$fb@exprs$UMAP_1
  b <- fast(fb, cores = 2L, ret_model = FALSE)$fb@exprs$UMAP_1
  expect_identical(a, b)
})

test_that("t-UMAP has no min_dist, and names are made unique", {
  fb <- umap_fb(new_dir())
  r <- fast(fb, method = "tumap", bandwidth = 2, ret_model = FALSE)
  p <- jsonlite::fromJSON(fb_analysis_info(r$fb, "tUMAP")$params)
  expect_null(p$min_dist)
  expect_identical(p$bandwidth, 2L)
  r2 <- fast(r$fb, method = "tumap", ret_model = FALSE)
  expect_identical(r2$name, "tUMAP 2")
  expect_identical(r2$channels, c("tUMAP_2_1", "tUMAP_2_2"))
})

test_that("the neighbors of a UMAP are reused by the next one when they fit", {
  dir <- new_dir()
  fb_write(umap_fb(dir), write_exprs = TRUE)    # the cells as stored (float32)
  r1 <- fast(open_snapshot(dir), ret_model = FALSE)
  fb_write(r1$fb, write_exprs = TRUE)
  fb <- open_snapshot(dir)
  # written to another folder, as a plugin does: the files follow
  out <- new_dir()
  fb@storage$dirn <- out
  r2 <- fast(fb, ret_model = FALSE, nn_from = "UMAP")
  expect_true(r2$nn_reused)
  expect_null(r2$nn_note)
  expect_identical(jsonlite::fromJSON(
    fb_analysis_info(r2$fb, "UMAP 2")$params)$nn_from, "UMAP")
  # the same as searching them again (same k)
  r3 <- fast(fb, ret_model = FALSE)
  expect_equal(r2$fb@exprs[["UMAP_2_1"]], r3$fb@exprs[["UMAP_2_1"]])
  fb_write(r2$fb, write_exprs = TRUE)
  expect_setequal(list.files(file.path(out, "demo-models")), c(
    "UMAP-nn-idx.npy", "UMAP-nn-dist.npy",
    "UMAP_2-nn-idx.npy", "UMAP_2-nn-dist.npy"
  ))
  # not reused: more neighbors, other markers, a model to keep
  more <- fast(fb, ret_model = FALSE, nn_from = "UMAP", n_neighbors = 25L)
  expect_false(more$nn_reused)
  expect_match(more$nn_note, "fewer than 25")
  fewer <- fast(fb, ret_model = FALSE, nn_from = "UMAP", n_neighbors = 10L)
  expect_true(fewer$nn_reused)                   # the first 10 of 15
  other <- fb_umap(fb, markers = c("CD3", "CD4"), n_epochs = 30L,
                   ret_model = FALSE, nn_from = "UMAP")
  expect_match(other$nn_note, "other markers")
  model <- fast(fb, nn_from = "UMAP")
  expect_match(model$nn_note, "needs its own index")
})

test_that("untransformed cells are transformed for uwot only", {
  fb <- umap_fb(new_dir())
  fb@options$transformed <- FALSE
  fb@exprs[c("CD3", "CD4", "CD8")] <- sinh(fb@exprs[c("CD3", "CD4", "CD8")]) * 5
  r <- fast(fb, ret_model = FALSE)
  expect_identical(r$fb@exprs$CD3, fb@exprs$CD3)
  p <- jsonlite::fromJSON(fb_analysis_info(r$fb, "UMAP")$params)
  expect_match(p$transform, "^CD3=asinh\\(5\\)")
})

test_that("cells, markers and values are checked", {
  fb <- umap_fb(new_dir())
  expect_error(fb_umap(make_fb(new_dir())), "holds no cells")
  expect_error(fast(fb, n_neighbors = 400L), "Too few cells")
  expect_error(fb_umap(fb, markers = c("CD3", "nope")), "not in the cells")
  fb@exprs$CD4[3] <- NA
  expect_error(fast(fb), "1 cell\\(s\\) without a value")
})

test_that("dropping an analysis removes its files at the next write", {
  dir <- new_dir()
  fb <- fast(umap_fb(dir), ret_model = FALSE)$fb
  fb_write(fb, write_exprs = TRUE)
  fb_write(fb_drop_analysis(fb, "UMAP"), write_exprs = TRUE)
  expect_false(dir.exists(file.path(dir, "demo-models")))
})

test_that("fb_copy carries the files of the analyses", {
  dir <- new_dir()
  file.create(file.path(dir, c("a.fcs", "b.fcs")))      # placeholders
  fb_write(fast(umap_fb(dir), ret_model = FALSE)$fb, write_exprs = TRUE)
  dst <- file.path(new_dir(), "copy")
  fb_copy(dir, dst)
  expect_length(list.files(file.path(dst, "demo-models")), 2)
})

test_that("a listed file found nowhere stops the write", {
  dir <- new_dir()
  fb <- fast(umap_fb(dir), ret_model = FALSE)$fb
  fb@storage$pending <- NULL
  expect_error(fb_write(fb, write_exprs = TRUE), "not found")
  expect_false(file.exists(file.path(dir, "demo-meta.json")))
})
